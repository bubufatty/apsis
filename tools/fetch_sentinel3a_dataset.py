#!/usr/bin/env python3
"""Sentinel-3A/3B POD dataset acquisition for baseline and blind transfer tests.

Builds one machine-checkable dataset directory per analysis day:

    <out>/
      gnss/raw/<*.TGZ>        immutable Copernicus AUX_GNSSRD archive
      gnss/<*.DBL>            onboard GNSS RINEX observation payload
      gnss/<*.HDR>            Copernicus Earth Explorer product header
      truth/poe/<*.EOF>       AUX_POEORB state vectors (Earth-fixed, CoM)
      attitude/raw/<*.TGZ>    immutable Copernicus AUX_PROQUA archive
      attitude/<*.DBL/HDR>    real one-second GPS-time attitude quaternions
      platform/<*.EOF>        Copernicus AUX_PRCPTF platform records
      platform/raw/s3a.mhf    FOS mass/CoG history registered separately
      slr/*.np                ILRS SLR normal points (external check)
      manifests/<name>.manifest   provenance per file (schema v1)

Every downloaded or manually registered file gets a key=value manifest with
SHA-256 and byte size, using the same fail-closed schema consumed by the
Fortran validator (utopia_ng_gnss_product_manifest).  The script never
fabricates metadata it does not know: unknown provenance fields abort the run.

Standard library only.  No credentials are embedded.  Product discovery uses
the public Copernicus Data Space OData catalogue; downloads use a short-lived
bearer token supplied through the CDSE_ACCESS_TOKEN environment variable.
"""

import argparse
import datetime as dt
import gzip
import hashlib
import http.client
import json
import math
import os
import shutil
import ssl
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

SCHEMA = "utopia-gnss-product-manifest-v1"

# Evidence level fixed at diagnostic_only until the WP6 validation matrix
# upgrades specific products with independent verification evidence.
EVIDENCE_LEVEL = "diagnostic_only"
SUPPORTED_EVIDENCE_LEVELS = {"synthetic", "diagnostic_only", "validated", "production_safe"}

# product_type -> (subdir, units, time_scale default, reference_frame default,
#                  conventions).  'N/A' frames are literal strings accepted by
#                  the Fortran validator only where physically meaningless.
PRODUCT_RULES = {
    "rinex_obs": ("gnss",
                  "pseudorange:meter;carrier_phase:cycles;doppler:hertz;"
                  "signal_strength:dbhz", "GPS", "CRF_receiver_local"),
    "sentinel_poe_eof": ("truth/poe",
                         "position:meter;velocity:meter_per_second", "UTC",
                         "EARTH_FIXED"),
    # Retained for independently supplied CNES/combined SP3 products.  The
    # official CDSE AUX_POEORB product is EOF/XML, not SP3.
    "sentinel_poe_sp3": ("truth/poe",
                         "position:kilometer;clock_bias:microsecond", "GPS",
                         "ITRF2020"),
    "quaternion_table": ("attitude",
                         "q0,q1,q2,q3:dimensionless", "UTC", "N/A"),
    "sentinel_proqua": ("attitude",
                         "q0,q1,q2,q3:dimensionless;attitude_mode:integer", "GPS",
                         "SRF_to_GCRF"),
    "sentinel_prcptf": ("platform",
                         "platform_pitch,platform_roll,platform_yaw:degree;"
                         "sral_pitch,sral_roll,sral_yaw:degree;"
                         "sral_apc_to_cog_nadir:meter", "UTC",
                         "SATELLITE_REFERENCE_FRAME"),
    "sentinel_mass_history": ("platform",
                               "mass:kilogram;cog_x,cog_y,cog_z:meter", "UTC",
                               "SATELLITE_REFERENCE_FRAME"),
    "platform_mass": ("platform", "mass:kilogram", "UTC", "N/A"),
    "slr_normal_point": ("slr", "round_trip_time:picosecond", "UTC", "N/A"),
}

REQUIRED_PRODUCT_TYPES = [
    "rinex_obs", "sentinel_poe_eof", "sentinel_proqua", "sentinel_prcptf",
]

REQUIRED_MANIFEST_KEYS = {
    "schema",
    "product_type",
    "source_filename",
    "provider",
    "model",
    "release",
    "created_utc",
    "source_uri",
    "byte_size",
    "sha256",
    "conventions",
    "time_scale",
    "reference_frame",
    "units",
    "valid_from_mjd",
    "valid_until_mjd",
    "evidence_level",
}

CDSE_CATALOGUE_URL = "https://catalogue.dataspace.copernicus.eu/odata/v1/Products"
CDSE_DOWNLOAD_URL = "https://download.dataspace.copernicus.eu/odata/v1/Products"
CDSE_TOKEN_URL = (
    "https://identity.dataspace.copernicus.eu/auth/realms/CDSE/"
    "protocol/openid-connect/token")

SPACECRAFT = {
    "S3A": {
        "mission": "Sentinel-3A",
        "proqua_satellites": {"SEN-3A", "Sentinel-3A"},
        "dataset_name": "sentinel3a",
    },
    "S3B": {
        "mission": "Sentinel-3B",
        "proqua_satellites": {"SEN-3B", "Sentinel-3B"},
        "dataset_name": "sentinel3b",
    },
}


def cdse_products(spacecraft="S3A"):
    if spacecraft not in SPACECRAFT:
        raise ValueError(f"unsupported spacecraft: {spacecraft}")
    return {
        "rinex_obs": f"{spacecraft}_OPER_AUX_GNSSRD",
        "sentinel_poe_eof": f"{spacecraft}_OPER_AUX_POEORB",
        "sentinel_proqua": f"{spacecraft}_OPER_AUX_PROQUA",
        "sentinel_prcptf": f"{spacecraft}_OPER_AUX_PRCPTF",
    }


# Backward-compatible default used by existing frozen S3A tests and scripts.
CDSE_PRODUCTS = cdse_products("S3A")


def sha256_and_size(path):
    digest = hashlib.sha256()
    size = 0
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
            size += len(chunk)
    return digest.hexdigest(), size


def _digest(path, algorithm):
    digest = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def mjd(day):
    epoch = dt.date(1858, 11, 17)
    return float((day - epoch).days)


def datetime_to_mjd(value):
    epoch = dt.datetime(1858, 11, 17, tzinfo=dt.timezone.utc)
    return (value - epoch).total_seconds() / 86400.0


def write_manifest(out_dir, product_path, product_type, provider, model,
                   release, source_uri, day, upstream_sha256=None,
                   valid_from=None, valid_until=None):
    rules = PRODUCT_RULES[product_type]
    digest, size = sha256_and_size(product_path)
    manifest_dir = out_dir / "manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = manifest_dir / (product_path.name + ".manifest")
    conventions_map = {
        "rinex_obs": "IGS RINEX observation data / Copernicus AUX_GNSSRD",
        "sentinel_poe_eof": "Copernicus Earth Explorer XML AUX_POEORB",
        "sentinel_poe_sp3": "SP3-c / Sentinel POD ORBRES",
        "quaternion_table": "Sentinel POD quaternion table",
        "sentinel_proqua": (
            "Copernicus POD Service AUX_PROQUA v3.0; quaternion rotates "
            "Sentinel satellite reference frame to GCRF"),
        "sentinel_prcptf": "Copernicus Earth Explorer XML AUX_PRCPTF",
        "sentinel_mass_history": "Sentinel-3 FOS mass and CoG history",
        "platform_mass": "Sentinel platform record",
        "slr_normal_point": "ILRS normal point",
    }
    lines = [
        f"schema = {SCHEMA}",
        f"product_type = {product_type}",
        f"source_filename = {product_path.name}",
        f"provider = {provider}",
        f"model = {model}",
        f"release = {release}",
        f"created_utc = {dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ}",
        f"source_uri = {source_uri}",
        f"byte_size = {size}",
        f"sha256 = {digest}",
        f"conventions = {conventions_map[product_type]}",
        f"time_scale = {rules[2]}",
        f"reference_frame = {rules[3]}",
        f"units = {rules[1]}",
        f"valid_from_mjd = {datetime_to_mjd(valid_from):.9f}" if valid_from else
        f"valid_from_mjd = {mjd(day):.1f}",
        f"valid_until_mjd = {datetime_to_mjd(valid_until):.9f}" if valid_until else
        f"valid_until_mjd = {mjd(day) + 1:.1f}",
        f"evidence_level = {EVIDENCE_LEVEL}",
    ]
    if upstream_sha256:
        lines.append(f"upstream_sha256 = {upstream_sha256}")
    payload = "\n".join(lines) + "\n"
    if manifest_path.exists():
        existing = _parse_manifest(manifest_path)
        expected = {}
        for line in lines:
            key, _, value = line.partition("=")
            expected[key.strip()] = value.strip()
        stable_keys = set(expected).difference({"created_utc"})
        mismatched = sorted(
            key for key in stable_keys if existing.get(key) != expected[key])
        unexpected_upstream = (
            "upstream_sha256" in existing and
            "upstream_sha256" not in expected)
        if mismatched or unexpected_upstream:
            details = mismatched + (
                ["upstream_sha256"] if unexpected_upstream else [])
            raise FileExistsError(
                "existing manifest differs; refusing overwrite: " +
                ", ".join(details))
        return manifest_path
    manifest_path.write_text(payload, encoding="ascii")
    return manifest_path


def decompress_if_needed(path):
    """Return an uncompressed product without deleting the source archive.

    The archive is retained as operator-supplied provenance.  Callers only
    manifest the returned product, so a failed/partial extraction cannot be
    mistaken for a verified input file.
    """
    if path.suffix == ".gz":
        extracted = path.with_suffix("")
        with gzip.open(path, "rb") as src, open(extracted, "wb") as dst:
            shutil.copyfileobj(src, dst)
        return extracted
    return path


def _utc(text):
    return dt.datetime.fromisoformat(text.replace("Z", "+00:00")).astimezone(dt.timezone.utc)


def _day_bounds(day):
    start = dt.datetime.combine(day, dt.time.min, tzinfo=dt.timezone.utc)
    return start, start + dt.timedelta(days=1)


def _catalogue_query(day, name_fragment):
    start, stop = _day_bounds(day)
    start_text = start.strftime("%Y-%m-%dT%H:%M:%S.000Z")
    stop_text = stop.strftime("%Y-%m-%dT%H:%M:%S.000Z")
    filter_text = (
        "Collection/Name eq 'SENTINEL-3' and "
        f"contains(Name,'{name_fragment}') and "
        f"ContentDate/Start lt {stop_text} and ContentDate/End gt {start_text}"
    )
    query = urllib.parse.urlencode({
        "$filter": filter_text,
        "$orderby": "ContentDate/Start",
        "$top": "20",
    })
    return f"{CDSE_CATALOGUE_URL}?{query}"


def _catalogue_get(url):
    request = urllib.request.Request(url, headers={"User-Agent": "utopia-ng-wp1"})
    payload = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                payload = json.load(response)
            break
        except urllib.error.HTTPError:
            raise
        except (urllib.error.URLError, TimeoutError, ConnectionError,
                ssl.SSLError, http.client.IncompleteRead):
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    products = payload.get("value")
    if not isinstance(products, list):
        raise ValueError("CDSE catalogue response has no product list")
    return products


def _select_best_covering_product(day, products):
    day_start, day_stop = _day_bounds(day)
    ranked = []
    for product in products:
        content_date = product.get("ContentDate") or {}
        try:
            start = _utc(content_date["Start"])
            stop = _utc(content_date["End"])
        except (KeyError, TypeError, ValueError):
            continue
        overlap = max(0.0, (min(stop, day_stop) - max(start, day_start)).total_seconds())
        if overlap > 0.0:
            ranked.append((overlap, stop - start, product))
    if not ranked:
        raise ValueError(f"no CDSE product overlaps {day.isoformat()}")
    ranked.sort(key=lambda item: (item[0], item[1]), reverse=True)
    return ranked[0][2]


def discover_cdse_products(day, spacecraft="S3A"):
    selected = {}
    query_urls = {}
    for product_type, name_fragment in cdse_products(spacecraft).items():
        query_url = _catalogue_query(day, name_fragment)
        query_urls[product_type] = query_url
        selected[product_type] = _select_best_covering_product(
            day, _catalogue_get(query_url))
    return selected, query_urls


def write_catalog_snapshot(out_dir, day, products, query_urls, spacecraft="S3A"):
    manifest_dir = out_dir / "manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    snapshot_path = manifest_dir / "cdse_catalog.json"
    snapshot = {
        "schema": "utopia-cdse-catalog-snapshot-v1",
        "mission": SPACECRAFT[spacecraft]["mission"],
        "analysis_day_utc": day.isoformat(),
        "queried_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "catalogue": CDSE_CATALOGUE_URL,
        "queries": query_urls,
        "selected_products": products,
    }
    snapshot_path.write_text(
        json.dumps(snapshot, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return snapshot_path


def load_catalog_snapshot(path, day, spacecraft="S3A"):
    """Load a frozen official catalogue selection without a network query."""
    with open(path, "rt", encoding="utf-8") as handle:
        snapshot = json.load(handle)
    if snapshot.get("schema") != "utopia-cdse-catalog-snapshot-v1":
        raise ValueError("unsupported CDSE catalogue snapshot schema")
    expected_mission = SPACECRAFT[spacecraft]["mission"]
    if snapshot.get("mission") != expected_mission:
        raise ValueError(
            f"CDSE catalogue snapshot mission is not {expected_mission}")
    if snapshot.get("analysis_day_utc") != day.isoformat():
        raise ValueError("CDSE catalogue snapshot day does not match --day")
    if snapshot.get("catalogue") != CDSE_CATALOGUE_URL:
        raise ValueError("CDSE catalogue snapshot has an unexpected source")
    products = snapshot.get("selected_products")
    queries = snapshot.get("queries")
    if not isinstance(products, dict) or not isinstance(queries, dict):
        raise ValueError("CDSE catalogue snapshot product/query maps are missing")
    required_products = cdse_products(spacecraft)
    missing = sorted(set(required_products).difference(products))
    if missing:
        raise ValueError(
            "CDSE catalogue snapshot lacks required products: " +
            ", ".join(missing))
    selected = {}
    for product_type, name_fragment in required_products.items():
        product = products[product_type]
        if not isinstance(product, dict):
            raise ValueError(f"invalid snapshot record for {product_type}")
        if not str(product.get("Name", "")).startswith(name_fragment):
            raise ValueError(f"snapshot product name mismatch for {product_type}")
        if not str(product.get("Id", "")):
            raise ValueError(f"snapshot product id missing for {product_type}")
        if int(product.get("ContentLength", 0)) <= 0:
            raise ValueError(f"snapshot product size invalid for {product_type}")
        s3_path = str(product.get("S3Path", ""))
        if not s3_path.startswith("/eodata/Sentinel-3/AUX/"):
            raise ValueError(f"snapshot S3 path invalid for {product_type}")
        covering = _select_best_covering_product(day, [product])
        selected[product_type] = covering
    return selected, {key: str(value) for key, value in queries.items()}


def download(url, destination, bearer_token=None, expected_size=None):
    headers = {"User-Agent": "utopia-ng-wp1"}
    if bearer_token:
        headers["Authorization"] = f"Bearer {bearer_token}"
    request = urllib.request.Request(url, headers=headers)
    partial = destination.with_name(destination.name + ".part")
    for attempt in range(4):
        if partial.exists():
            partial.unlink()
        try:
            with urllib.request.urlopen(request, timeout=300) as response, \
                    open(partial, "wb") as handle:
                shutil.copyfileobj(response, handle)
            if (expected_size is not None and
                    partial.stat().st_size != int(expected_size)):
                if attempt < 3:
                    time.sleep(2**attempt)
                    continue
                raise ValueError(
                    f"download size mismatch for {destination.name}: "
                    f"expected {expected_size}, got {partial.stat().st_size}")
            partial.replace(destination)
            return
        except urllib.error.HTTPError:
            if partial.exists():
                partial.unlink()
            raise
        except (urllib.error.URLError, TimeoutError, ConnectionError,
                ssl.SSLError, http.client.IncompleteRead):
            if partial.exists():
                partial.unlink()
            if attempt == 3:
                raise
            time.sleep(2**attempt)
        except Exception:
            if partial.exists():
                partial.unlink()
            raise


def _read_cdse_credentials(path):
    """Read a repository-external key=value credential file without logging it."""
    credential_path = path.resolve(strict=True)
    repository_root = Path(__file__).resolve().parents[2]
    try:
        credential_path.relative_to(repository_root)
    except ValueError:
        pass
    else:
        raise ValueError("refusing a plaintext credential file inside the repository")
    entries = {}
    with open(credential_path, "rt", encoding="utf-8-sig") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            key, separator, value = line.partition("=")
            key = key.strip().lower()
            if not separator or not key:
                raise ValueError(
                    f"credential file line {line_number} must use key=value syntax")
            if key in entries:
                raise ValueError(f"duplicate credential file key: {key}")
            entries[key] = value
    username = entries.get("username", "")
    password = entries.get("password", "")
    totp = entries.get("totp", "")
    if not username.strip() or not password:
        raise ValueError(
            "credential file must contain non-empty username and password")
    if totp and (len(totp) != 6 or not totp.isdigit()):
        raise ValueError("credential file totp must contain exactly six digits")
    return username, password, totp


def request_cdse_access_token(credential_file):
    """Exchange operator credentials for an in-process, short-lived token."""
    username, password, totp = _read_cdse_credentials(credential_file)
    form = {
        "client_id": "cdse-public",
        "grant_type": "password",
        "username": username,
        "password": password,
    }
    if totp:
        form["totp"] = totp
    payload = urllib.parse.urlencode(form).encode("utf-8")
    request = urllib.request.Request(
        CDSE_TOKEN_URL, data=payload,
        headers={
            "Content-Type": "application/x-www-form-urlencoded",
            "User-Agent": "utopia-ng-wp1",
        }, method="POST")
    try:
        with urllib.request.urlopen(request, timeout=90) as response:
            result = json.load(response)
    except urllib.error.HTTPError as error:
        description = ""
        try:
            failure = json.loads(error.read().decode("utf-8", errors="replace"))
            description = str(failure.get("error_description", "")).strip()
        except (ValueError, OSError):
            pass
        detail = f": {description}" if description else ""
        raise ValueError(
            f"CDSE credential exchange failed with HTTP {error.code}{detail}") from error
    token = str(result.get("access_token", "")).strip()
    if not token:
        raise ValueError("CDSE credential exchange returned no access token")
    return token


def _safe_extract_tgz(archive_path, destination):
    extracted = []
    destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive.getmembers():
            member_path = Path(member.name)
            if member.isdir():
                continue
            if not member.isfile() or member_path.is_absolute() or ".." in member_path.parts:
                raise ValueError(f"unsafe TGZ archive member: {member.name}")
            target = destination / member_path.name
            source = archive.extractfile(member)
            if source is None:
                raise ValueError(f"cannot read AUX_GNSSRD member: {member.name}")
            partial = target.with_name(target.name + ".part")
            with source, open(partial, "wb") as handle:
                shutil.copyfileobj(source, handle)
            if target.exists():
                old_digest, old_size = sha256_and_size(target)
                new_digest, new_size = sha256_and_size(partial)
                if (old_digest, old_size) != (new_digest, new_size):
                    partial.unlink()
                    raise FileExistsError(f"archive member would overwrite different file: {target}")
                partial.unlink()
            else:
                partial.replace(target)
            extracted.append(target)
    return extracted


def _validate_rinex_observation(path):
    with open(path, "rt", encoding="ascii", errors="replace") as handle:
        first = handle.readline()
        # RINEX 3 encodes the file type as the single character in column 21
        # ("O" for observation data).  Some older writers spell out
        # "OBSERVATION DATA" instead, so accept both representations while
        # still rejecting navigation and other RINEX payloads.
        rinex_type = first[20:21] if len(first) >= 21 else ""
        if "RINEX VERSION / TYPE" not in first or not (
                rinex_type == "O" or "OBSERVATION DATA" in first[:60]):
            raise ValueError(f"not a RINEX observation payload: {path.name}")
        version = first[:9].strip()
        for line_number, line in enumerate(handle, start=2):
            if "END OF HEADER" in line:
                return version
            if line_number > 500:
                break
    raise ValueError(f"RINEX header is incomplete: {path.name}")


def _xml_text(root, tag):
    node = root.find(f".//{tag}")
    return "" if node is None or node.text is None else node.text.strip()


def _validate_poe_eof(path, spacecraft="S3A"):
    root = ET.parse(path).getroot()
    expected = {
        "Mission": SPACECRAFT[spacecraft]["mission"],
        "File_Type": "AUX_POEORB",
        "Ref_Frame": "EARTH_FIXED",
        "Time_Reference": "UTC",
    }
    for tag, value in expected.items():
        actual = _xml_text(root, tag)
        if actual != value:
            raise ValueError(f"unexpected {tag} in {path.name}: {actual!r}")
    osv_list = root.find(".//List_of_OSVs")
    if osv_list is None or len(osv_list.findall("OSV")) == 0:
        raise ValueError(f"no orbit state vectors in {path.name}")
    first = osv_list.find("OSV")
    for tag, unit in (("X", "m"), ("Y", "m"), ("Z", "m"),
                      ("VX", "m/s"), ("VY", "m/s"), ("VZ", "m/s")):
        node = first.find(tag)
        if node is None or node.get("unit") != unit:
            raise ValueError(f"unexpected {tag} unit in {path.name}")
        float(node.text)
    return len(osv_list.findall("OSV"))


def _validate_proqua_header(path, spacecraft="S3A"):
    root = ET.parse(path).getroot()
    expected = {
        "Mission": SPACECRAFT[spacecraft]["mission"],
        "File_Type": "AUX_PROQUA",
    }
    for tag, value in expected.items():
        actual = _xml_text(root, tag)
        if actual != value:
            raise ValueError(f"unexpected {tag} in {path.name}: {actual!r}")
    if "Quaternions" not in _xml_text(root, "File_Description"):
        raise ValueError(f"unexpected File_Description in {path.name}")


def _parse_proqua_epoch(date_text, time_text):
    value = f"{date_text} {time_text}"
    for format_text in ("%Y/%m/%d %H:%M:%S.%f", "%Y/%m/%d %H:%M:%S"):
        try:
            return dt.datetime.strptime(value, format_text).replace(
                tzinfo=dt.timezone.utc)
        except ValueError:
            continue
    raise ValueError(
        f"invalid AUX_PROQUA GPS epoch: {date_text} {time_text}")


def _validate_proqua_dbl(path, spacecraft="S3A"):
    header = {}
    count = 0
    first_epoch = None
    previous_epoch = None
    last_epoch = None
    sources = set()
    modes = set()
    with open(path, "rt", encoding="ascii", errors="strict") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#"):
                key, separator, value = line[1:].partition(":")
                if separator:
                    normalized_key = " ".join(key.strip().lower().split())
                    header[normalized_key] = value.strip()
                continue
            fields = line.split()
            if len(fields) != 8:
                raise ValueError(
                    f"invalid AUX_PROQUA body at line {line_number}")
            epoch = _parse_proqua_epoch(fields[0], fields[1])
            try:
                quaternion = tuple(float(value) for value in fields[2:6])
                mode = int(fields[6])
            except ValueError as error:
                raise ValueError(
                    f"invalid AUX_PROQUA values at line {line_number}") from error
            source = fields[7]
            if source not in {"r", "i", "s"}:
                raise ValueError(
                    f"invalid AUX_PROQUA source flag at line {line_number}")
            norm_squared = sum(value * value for value in quaternion)
            if not math.isfinite(norm_squared) or abs(norm_squared - 1.0) > 5.0e-3:
                raise ValueError(
                    f"non-unit AUX_PROQUA quaternion at line {line_number}")
            if previous_epoch is not None and epoch <= previous_epoch:
                raise ValueError("AUX_PROQUA epochs are not strictly increasing")
            if first_epoch is None:
                first_epoch = epoch
            previous_epoch = epoch
            last_epoch = epoch
            sources.add(source)
            modes.add(mode)
            count += 1
    if count == 0:
        raise ValueError(f"no AUX_PROQUA records in {path.name}")
    expected_parameters = [
        "Q_COMPR", "Q_COMP1", "Q_COMP2", "Q_COMP3", "ATT_MODE", "SOURCE"
    ]
    if header.get("parameter list", "").split() != expected_parameters:
        raise ValueError("unexpected AUX_PROQUA parameter list")
    if header.get("satellite") not in SPACECRAFT[spacecraft]["proqua_satellites"]:
        raise ValueError(
            f"AUX_PROQUA satellite is not {SPACECRAFT[spacecraft]['mission']}")
    try:
        declared_count = int(header["nr. records"])
    except (KeyError, ValueError) as error:
        raise ValueError("AUX_PROQUA record count header is missing") from error
    if declared_count != count:
        raise ValueError(
            f"AUX_PROQUA record count mismatch: {declared_count} != {count}")
    try:
        declared_start = _parse_proqua_epoch(*header["start date (gps)"].split())
        declared_end = _parse_proqua_epoch(*header["end date (gps)"].split())
        declared_step = float(header["step (sec)"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("AUX_PROQUA epoch/step header is invalid") from error
    if declared_start != first_epoch or declared_end != last_epoch:
        raise ValueError("AUX_PROQUA declared epoch bounds do not match body")
    if abs(declared_step - 1.0) > 1.0e-12:
        raise ValueError("AUX_PROQUA step is not one GPS second")
    return {
        "record_count": count,
        "first_epoch_gps": first_epoch,
        "last_epoch_gps": last_epoch,
        "source_flags": sorted(sources),
        "attitude_modes": sorted(modes),
    }


def _validate_prcptf_eof(path, spacecraft="S3A"):
    root = ET.parse(path).getroot()
    expected = {
        "Mission": SPACECRAFT[spacecraft]["mission"],
        "File_Type": "AUX_PRCPTF",
    }
    for tag, value in expected.items():
        actual = _xml_text(root, tag)
        if actual != value:
            raise ValueError(f"unexpected {tag} in {path.name}: {actual!r}")
    entry_list = root.find(".//List_of_PTFs")
    entries = [] if entry_list is None else entry_list.findall("PTF")
    if not entries:
        raise ValueError(f"no platform records in {path.name}")
    try:
        declared_count = int(entry_list.get("count", ""))
    except ValueError as error:
        raise ValueError("invalid AUX_PRCPTF record count") from error
    if declared_count != len(entries):
        raise ValueError("AUX_PRCPTF record count does not match body")
    angle_tags = (
        "Platform_Off_Nadir_Pitch_Angle",
        "Platform_Off_Nadir_Roll_Angle",
        "Platform_Off_Nadir_Yaw_Angle",
        "SRAL_Off_Nadir_Pitch_Angle",
        "SRAL_Off_Nadir_Roll_Angle",
        "SRAL_Off_Nadir_Yaw_Angle",
    )
    allowed_quality = {"NOMINAL", "DEGRADED-MODELLED"}
    previous_utc = None
    for row, entry in enumerate(entries, start=1):
        utc = entry.findtext("UTC", default="").strip()
        if not utc.startswith("UTC="):
            raise ValueError(f"invalid AUX_PRCPTF UTC at row {row}")
        try:
            utc_epoch = dt.datetime.fromisoformat(utc[4:]).replace(
                tzinfo=dt.timezone.utc)
        except ValueError as error:
            raise ValueError(f"invalid AUX_PRCPTF UTC at row {row}") from error
        if previous_utc is not None and utc_epoch - previous_utc != dt.timedelta(seconds=10):
            raise ValueError(f"AUX_PRCPTF cadence is not 10 seconds at row {row}")
        previous_utc = utc_epoch
        for tag in angle_tags:
            node = entry.find(tag)
            if node is None:
                raise ValueError(f"missing {tag} at AUX_PRCPTF row {row}")
            declared_unit = node.get("unit")
            if (declared_unit is not None and
                    declared_unit.lower() not in {"deg", "degree"}):
                raise ValueError(f"invalid {tag} unit at AUX_PRCPTF row {row}")
            value = float(node.text)
            if not math.isfinite(value) or abs(value) > 90.0:
                raise ValueError(f"invalid {tag} value at AUX_PRCPTF row {row}")
        distance = entry.find("Dist_Ant_COG")
        if distance is None:
            raise ValueError(f"missing Dist_Ant_COG at AUX_PRCPTF row {row}")
        declared_unit = distance.get("unit")
        if (declared_unit is not None and
                declared_unit.lower() not in {"m", "meter"}):
            raise ValueError(f"invalid Dist_Ant_COG unit at AUX_PRCPTF row {row}")
        distance_m = float(distance.text)
        if not math.isfinite(distance_m) or not 0.0 < distance_m < 10.0:
            raise ValueError(f"invalid Dist_Ant_COG value at AUX_PRCPTF row {row}")
        quality = entry.findtext("Quality", default="").strip()
        if quality not in allowed_quality:
            raise ValueError(f"invalid AUX_PRCPTF quality at row {row}: {quality!r}")
    return len(entries)


def _product_dates(product):
    content_date = product["ContentDate"]
    return _utc(content_date["Start"]), _utc(content_date["End"])


def _validate_catalog_integrity(product, path):
    expected_size = product.get("ContentLength")
    if expected_size is None or path.stat().st_size != int(expected_size):
        raise ValueError(f"CDSE catalogue size mismatch: {path.name}")
    checksums = product.get("Checksum") or []
    expected_md5 = next(
        (entry.get("Value", "").lower() for entry in checksums
         if entry.get("Algorithm", "").upper() == "MD5"), "")
    if not expected_md5:
        raise ValueError(f"CDSE catalogue has no usable MD5 checksum: {path.name}")
    actual_md5 = _digest(path, "md5")
    if actual_md5 != expected_md5:
        raise ValueError(f"CDSE catalogue MD5 mismatch: {path.name}")


def fetch_cdse_product(out_dir, day, product_type, product, bearer_token,
                       spacecraft="S3A"):
    product_id = product["Id"]
    name = Path(product["S3Path"]).name
    download_url = f"{CDSE_DOWNLOAD_URL}({product_id})/$value"
    valid_from, valid_until = _product_dates(product)
    if product_type == "rinex_obs":
        raw_dir = out_dir / "gnss" / "raw"
        raw_dir.mkdir(parents=True, exist_ok=True)
        archive_path = raw_dir / name
        if not archive_path.exists():
            download(download_url, archive_path, bearer_token, product.get("ContentLength"))
        _validate_catalog_integrity(product, archive_path)
        archive_sha256, archive_size = sha256_and_size(archive_path)
        expected_size = product.get("ContentLength")
        if expected_size is not None and archive_size != int(expected_size):
            raise ValueError(f"cached archive size mismatch: {archive_path.name}")
        extracted = _safe_extract_tgz(archive_path, out_dir / "gnss")
        rinex_files = [path for path in extracted if path.suffix.upper() == ".DBL"]
        header_files = [path for path in extracted if path.suffix.upper() == ".HDR"]
        if len(rinex_files) != 1 or len(header_files) != 1:
            raise ValueError("AUX_GNSSRD must contain exactly one DBL and one HDR")
        version = _validate_rinex_observation(rinex_files[0])
        write_manifest(
            out_dir, rinex_files[0], product_type, "Copernicus POD Service",
            f"{SPACECRAFT[spacecraft]['mission']} GNSS L1B RINEX {version}",
            "AUX_GNSSRD",
            download_url, day, upstream_sha256=archive_sha256,
            valid_from=valid_from, valid_until=valid_until)
        print(f"downloaded and validated RINEX {version}: {rinex_files[0].name}")
        return
    if product_type == "sentinel_proqua":
        raw_dir = out_dir / "attitude" / "raw"
        raw_dir.mkdir(parents=True, exist_ok=True)
        archive_path = raw_dir / name
        if not archive_path.exists():
            download(download_url, archive_path, bearer_token, product.get("ContentLength"))
        _validate_catalog_integrity(product, archive_path)
        archive_sha256, _ = sha256_and_size(archive_path)
        extracted = _safe_extract_tgz(archive_path, out_dir / "attitude")
        data_files = [path for path in extracted if path.suffix.upper() == ".DBL"]
        header_files = [path for path in extracted if path.suffix.upper() == ".HDR"]
        if len(data_files) != 1 or len(header_files) != 1:
            raise ValueError("AUX_PROQUA must contain exactly one DBL and one HDR")
        _validate_proqua_header(header_files[0], spacecraft)
        details = _validate_proqua_dbl(data_files[0], spacecraft)
        write_manifest(
            out_dir, data_files[0], product_type, "Copernicus POD Service",
            f"{SPACECRAFT[spacecraft]['mission']} processed one-second attitude quaternions",
            "AUX_PROQUA v3.0", download_url, day,
            upstream_sha256=archive_sha256,
            valid_from=details["first_epoch_gps"],
            valid_until=details["last_epoch_gps"])
        print(
            "downloaded and validated AUX_PROQUA "
            f"({details['record_count']} records; sources="
            f"{','.join(details['source_flags'])}): {data_files[0].name}")
        return
    if product_type == "sentinel_poe_eof":
        target_dir = out_dir / PRODUCT_RULES[product_type][0]
        target_dir.mkdir(parents=True, exist_ok=True)
        target = target_dir / name
        if not target.exists():
            download(download_url, target, bearer_token, product.get("ContentLength"))
        _validate_catalog_integrity(product, target)
        osv_count = _validate_poe_eof(target, spacecraft)
        write_manifest(
            out_dir, target, product_type, "Copernicus POD Service",
            f"{SPACECRAFT[spacecraft]['mission']} ambiguity-fixed NTC precise orbit",
            "AUX_POEORB",
            download_url, day, valid_from=valid_from, valid_until=valid_until)
        print(f"downloaded and validated AUX_POEORB ({osv_count} OSVs): {target.name}")
        return
    if product_type == "sentinel_prcptf":
        target_dir = out_dir / PRODUCT_RULES[product_type][0]
        target_dir.mkdir(parents=True, exist_ok=True)
        target = target_dir / name
        if not target.exists():
            download(download_url, target, bearer_token, product.get("ContentLength"))
        _validate_catalog_integrity(product, target)
        record_count = _validate_prcptf_eof(target, spacecraft)
        write_manifest(
            out_dir, target, product_type, "Copernicus POD Service",
            f"{SPACECRAFT[spacecraft]['mission']} NTC precise platform data",
            "AUX_PRCPTF v3.0",
            download_url, day, valid_from=valid_from, valid_until=valid_until)
        print(
            f"downloaded and validated AUX_PRCPTF ({record_count} PTFs): "
            f"{target.name}")
        return
    raise ValueError(f"no CDSE fetch rule for {product_type}")


def cached_cdse_payload_path(out_dir, product_type, product):
    name = Path(product["S3Path"]).name
    if product_type == "rinex_obs":
        return out_dir / "gnss" / "raw" / name
    if product_type == "sentinel_proqua":
        return out_dir / "attitude" / "raw" / name
    if product_type in {"sentinel_poe_eof", "sentinel_prcptf"}:
        return out_dir / PRODUCT_RULES[product_type][0] / name
    raise ValueError(f"no cached CDSE path rule for {product_type}")


def register(out_dir, day, product_type, path, provider, model, release, uri):
    rules = PRODUCT_RULES.get(product_type)
    if rules is None:
        print(f"ABORT: unsupported product type '{product_type}'", file=sys.stderr)
        return 2
    source = Path(path)
    if not source.is_file():
        print(f"ABORT: registered file missing: {source}", file=sys.stderr)
        return 2
    target_dir = out_dir / rules[0]
    target_dir.mkdir(parents=True, exist_ok=True)
    moved = decompress_if_needed(source)
    if moved.parent.resolve() != target_dir.resolve():
        destination = target_dir / moved.name
        if destination.exists():
            raise FileExistsError(f"registration target already exists: {destination}")
        shutil.move(str(moved), str(destination))
        moved = destination
    write_manifest(out_dir, moved, product_type, provider, model, release, uri, day)
    print(f"registered {product_type}: {moved.name}")
    return 0


def _parse_manifest(manifest_path):
    """Parse one key/value manifest and reject structural ambiguity."""
    entries = {}
    try:
        lines = manifest_path.read_text(encoding="ascii").splitlines()
    except (OSError, UnicodeError) as error:
        raise ValueError(f"cannot read manifest: {error}") from error
    for line_number, line in enumerate(lines, start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        key, separator, value = line.partition("=")
        key = key.strip()
        value = value.strip()
        if not separator or not key or not value:
            raise ValueError(f"malformed entry at line {line_number}")
        if key in entries:
            raise ValueError(f"duplicate key '{key}'")
        entries[key] = value
    missing = sorted(REQUIRED_MANIFEST_KEYS.difference(entries))
    if missing:
        raise ValueError("missing keys: " + ", ".join(missing))
    unknown = sorted(set(entries).difference(REQUIRED_MANIFEST_KEYS, {"upstream_sha256"}))
    if unknown:
        raise ValueError("unknown keys: " + ", ".join(unknown))
    return entries


def _safe_manifest_filename(value):
    return bool(value) and value not in {".", ".."} and ".." not in value and \
        "/" not in value and "\\" not in value and ":" not in value


def _path_is_within(root, path):
    try:
        Path(path).resolve().relative_to(Path(root).resolve())
    except ValueError:
        return False
    return True


def _validate_manifest_metadata(entries, rules):
    if any(not entries[key] for key in ("provider", "model", "release", "created_utc",
                                        "source_uri", "conventions", "time_scale",
                                        "reference_frame", "units", "evidence_level")):
        raise ValueError("manifest metadata contains an empty field")
    if entries["evidence_level"] not in SUPPORTED_EVIDENCE_LEVELS:
        raise ValueError("unsupported evidence level")
    if entries["units"] != rules[1] or entries["time_scale"] != rules[2]:
        raise ValueError("product units or time scale do not match product type")
    try:
        valid_from = float(entries["valid_from_mjd"])
        valid_until = float(entries["valid_until_mjd"])
    except ValueError as error:
        raise ValueError("validity interval is not numeric") from error
    if not math.isfinite(valid_from) or not math.isfinite(valid_until) or valid_until < valid_from:
        raise ValueError("validity interval is invalid")


def verify(out_dir, strict_required=True):
    failures = []
    seen_types = set()
    seen_files = set()
    for manifest_path in sorted((out_dir / "manifests").glob("*.manifest")):
        try:
            entries = _parse_manifest(manifest_path)
            if entries["schema"] != SCHEMA:
                raise ValueError("unsupported schema")
            product_type = entries["product_type"]
            if product_type not in PRODUCT_RULES:
                raise ValueError(f"unsupported product type '{product_type}'")
            rules = PRODUCT_RULES[product_type]
            _validate_manifest_metadata(entries, rules)
            source_filename = entries["source_filename"]
            if not _safe_manifest_filename(source_filename):
                raise ValueError("unsafe source filename")
            digest_text = entries["sha256"].lower()
            if len(digest_text) != 64 or any(c not in "0123456789abcdef" for c in digest_text):
                raise ValueError("malformed SHA-256")
            declared_size = int(entries["byte_size"])
            if declared_size <= 0:
                raise ValueError("byte_size must be positive")
            product_file = out_dir / PRODUCT_RULES[product_type][0] / source_filename
            if not _path_is_within(out_dir, product_file):
                raise ValueError("product path escapes dataset directory")
            product_key = product_file.resolve()
            if product_key in seen_files:
                raise ValueError("the same product file is registered more than once")
            seen_files.add(product_key)
        except (OSError, TypeError, ValueError) as error:
            failures.append(f"invalid manifest {manifest_path.name}: {error}")
            continue
        try:
            if not product_file.is_file():
                failures.append(f"missing data file for {manifest_path.name}")
                continue
            digest, size = sha256_and_size(product_file)
        except OSError as error:
            failures.append(f"cannot read data file for {manifest_path.name}: {error}")
            continue
        if digest != digest_text or declared_size != size:
            failures.append(f"digest/size mismatch: {entries['source_filename']}")
            continue
        seen_types.add(product_type)
    if strict_required:
        for required in REQUIRED_PRODUCT_TYPES:
            if required not in seen_types:
                failures.append(f"required product type absent: {required}")
    if failures:
        for failure in failures:
            print(f"FAIL-CLOSED: {failure}", file=sys.stderr)
        return 1
    print(f"dataset complete and hash-verified: {out_dir}")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacecraft", choices=sorted(SPACECRAFT), default="S3A",
        help="Sentinel-3 spacecraft (default: S3A)")
    parser.add_argument("--day", type=dt.date.fromisoformat, required=True)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--catalog-only", action="store_true",
        help="resolve and snapshot official CDSE products without downloading")
    parser.add_argument("--catalog-snapshot", type=Path, default=None,
        help=("reuse a frozen, validated CDSE catalogue snapshot instead of "
              "querying the network"))
    parser.add_argument("--cached-only", action="store_true",
        help=("validate and manifest already-downloaded CDSE payloads without "
              "requiring a bearer token or making payload requests"))
    parser.add_argument("--access-token-env", default="CDSE_ACCESS_TOKEN",
        help="environment variable containing a short-lived CDSE bearer token")
    parser.add_argument("--credential-file", type=Path, default=None,
        help=("repository-external key=value file containing username, password "
              "and optional totp; exchanged for an in-process short-lived token"))
    parser.add_argument("--register", nargs="+", metavar="VALUE",
        action="append", default=[],
        help=("register an operator-fetched file: PRODUCT_TYPE FILE PROVIDER "
              "MODEL RELEASE SOURCE_URI (legacy five-value form also accepted)"))
    args = parser.parse_args(argv)

    out_dir = args.out or (
        Path("test/data") / SPACECRAFT[args.spacecraft]["dataset_name"] /
        args.day.isoformat())
    out_dir.mkdir(parents=True, exist_ok=True)

    for registration in args.register:
        if len(registration) == 5:
            product_type, file_path, provider, model_release, uri = registration
            model = model_release
            release = model_release
        elif len(registration) == 6:
            product_type, file_path, provider, model, release, uri = registration
        else:
            parser.error("--register expects 5 (legacy) or 6 values")
        try:
            status = register(out_dir, args.day, product_type, file_path,
                              provider, model, release, uri)
        except (OSError, ValueError, gzip.BadGzipFile) as error:
            print(f"ABORT: registration failed: {error}", file=sys.stderr)
            return 2
        if status != 0:
            return status

    if args.verify_only:
        return verify(out_dir)

    try:
        if args.catalog_snapshot is not None:
            products, query_urls = load_catalog_snapshot(
                args.catalog_snapshot, args.day, args.spacecraft)
            snapshot_path = args.catalog_snapshot
        else:
            products, query_urls = discover_cdse_products(
                args.day, args.spacecraft)
            snapshot_path = write_catalog_snapshot(
                out_dir, args.day, products, query_urls, args.spacecraft)
    except (OSError, ValueError, urllib.error.URLError) as error:
        print(f"ABORT: CDSE catalogue discovery failed: {error}", file=sys.stderr)
        return 2

    print(f"official CDSE catalogue snapshot: {snapshot_path}")
    for product_type, product in products.items():
        coverage = product.get("ContentDate", {})
        print(f"selected {product_type}: {product.get('Name')} "
              f"[{coverage.get('Start')} .. {coverage.get('End')}] "
              f"bytes={product.get('ContentLength')}")

    if args.catalog_only:
        print("catalogue resolved; payload download intentionally skipped")
        return 0

    bearer_token = os.environ.get(args.access_token_env, "").strip()
    if args.cached_only:
        missing_payloads = [
            str(cached_cdse_payload_path(out_dir, product_type, product))
            for product_type, product in products.items()
            if not cached_cdse_payload_path(
                out_dir, product_type, product).is_file()
        ]
        if missing_payloads:
            print(
                "ABORT: cached-only intake is missing payloads: " +
                ", ".join(missing_payloads), file=sys.stderr)
            return 2
        bearer_token = ""
    elif args.credential_file is not None:
        try:
            bearer_token = request_cdse_access_token(args.credential_file)
        except (OSError, ValueError, urllib.error.URLError) as error:
            print(f"ABORT: CDSE authentication failed: {error}", file=sys.stderr)
            return 2
        print("CDSE short-lived access token acquired in-process; secrets are not logged")
    elif not bearer_token:
        print(
            f"AUTH-REQUIRED: set a short-lived CDSE token in "
            f"{args.access_token_env}; no payload was downloaded. "
            "The public catalogue snapshot is retained.", file=sys.stderr)
        return verify(out_dir)

    try:
        for product_type, product in products.items():
            fetch_cdse_product(
                out_dir, args.day, product_type, product, bearer_token,
                args.spacecraft)
    except urllib.error.HTTPError as error:
        if error.code in (401, 403):
            print("ABORT: CDSE rejected the bearer token; obtain a fresh token.",
                  file=sys.stderr)
        else:
            print(f"ABORT: CDSE download failed with HTTP {error.code}",
                  file=sys.stderr)
        return 2
    except (OSError, ValueError, tarfile.TarError, ET.ParseError,
            urllib.error.URLError) as error:
        print(f"ABORT: CDSE payload validation failed: {error}", file=sys.stderr)
        return 2

    return verify(out_dir)


if __name__ == "__main__":
    sys.exit(main())
