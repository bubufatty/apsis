#!/usr/bin/env python3
"""Extract POE states aligned with a real Sentinel-3 GNSS RINEX arc."""

import argparse
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _timestamp(text, prefix):
    if text is None or not text.startswith(prefix):
        raise ValueError(f"missing {prefix.rstrip('=')} timestamp")
    return dt.datetime.fromisoformat(text[len(prefix):])


def extract_poe_arc(source, output, receipt, start_gps, duration_s,
                    cadence_s, gps_minus_utc_s, spacecraft="S3A"):
    missions = {"S3A": "Sentinel-3A", "S3B": "Sentinel-3B"}
    if spacecraft not in missions:
        raise ValueError(f"unsupported spacecraft: {spacecraft}")
    if duration_s <= 0 or cadence_s <= 0 or gps_minus_utc_s < 0:
        raise ValueError("duration/cadence must be positive and GPS-UTC nonnegative")
    start_gps_epoch = dt.datetime.fromisoformat(start_gps)
    start_utc = start_gps_epoch - dt.timedelta(seconds=gps_minus_utc_s)
    end_utc = start_utc + dt.timedelta(seconds=duration_s)

    root = ET.parse(source).getroot()
    mission = root.findtext(".//Mission")
    file_type = root.findtext(".//File_Type")
    frame = root.findtext(".//Ref_Frame")
    time_reference = root.findtext(".//Time_Reference")
    if (mission, file_type, frame, time_reference) != (
            missions[spacecraft], "AUX_POEORB", "EARTH_FIXED", "UTC"):
        raise ValueError("unexpected Sentinel POE identity/frame/time metadata")
    osv_list = root.find(".//List_of_OSVs")
    if osv_list is None:
        raise ValueError("POE has no List_of_OSVs")

    selected = []
    for osv in osv_list.findall("OSV"):
        epoch = _timestamp(osv.findtext("UTC"), "UTC=")
        offset = (epoch - start_utc).total_seconds()
        cadence_index = round(offset / cadence_s)
        on_cadence = abs(offset - cadence_index * cadence_s) <= 1.0e-7
        if not (start_utc <= epoch < end_utc and on_cadence):
            continue
        quality = (osv.findtext("Quality") or "").strip()
        if quality != "NOMINAL":
            raise ValueError(f"non-NOMINAL POE state at {epoch.isoformat()}")
        values = [float(osv.findtext(name)) for name in
                  ("X", "Y", "Z", "VX", "VY", "VZ")]
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"non-finite POE state at {epoch.isoformat()}")
        selected.append((epoch, values, quality))

    expected = int(math.ceil(duration_s / cadence_s - 1.0e-12))
    if len(selected) != expected:
        raise ValueError(f"selected {len(selected)} POE states; expected {expected}")

    output.parent.mkdir(parents=True, exist_ok=True)
    output_part = output.with_name(output.name + ".part")
    with open(output_part, "w", encoding="ascii", newline="\n") as handle:
        handle.write(f"# UTOPIA {missions[spacecraft]} AUX_POEORB subset v1\n")
        handle.write("# UTC EARTH_FIXED CoM; position m; velocity m/s; quality\n")
        for epoch, values, quality in selected:
            handle.write(
                f"{epoch.year:04d} {epoch.month:02d} {epoch.day:02d} "
                f"{epoch.hour:02d} {epoch.minute:02d} "
                f"{epoch.second + epoch.microsecond / 1.0e6:.6f} "
                + " ".join(f"{value:.6f}" for value in values)
                + f" {quality}\n")
    output_part.replace(output)

    evidence = {
        "schema": f"utopia-sentinel3{spacecraft[-1].lower()}-poe-subset-v1",
        "spacecraft": spacecraft,
        "evidence_level": "diagnostic_only",
        "source_filename": source.name,
        "source_byte_size": source.stat().st_size,
        "source_sha256": _sha256(source),
        "output_filename": output.name,
        "output_byte_size": output.stat().st_size,
        "output_sha256": _sha256(output),
        "source_time_scale": "UTC",
        "observation_time_scale": "GPS",
        "gps_minus_utc_seconds": gps_minus_utc_s,
        "start_gps": start_gps_epoch.isoformat(timespec="seconds"),
        "start_utc": selected[0][0].isoformat(timespec="seconds"),
        "end_utc": selected[-1][0].isoformat(timespec="seconds"),
        "cadence_seconds": cadence_s,
        "state_count": len(selected),
        "reference_frame": frame,
        "reference_point": f"{missions[spacecraft]} center of mass",
        "position_unit": "m",
        "velocity_unit": "m/s",
        "quality": "NOMINAL",
        "transformation": "XML numeric extraction; no interpolation or synthesis",
    }
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt_part = receipt.with_name(receipt.name + ".part")
    receipt_part.write_text(
        json.dumps(evidence, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    receipt_part.replace(receipt)
    return evidence


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spacecraft", choices=("S3A", "S3B"), default="S3A")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--start-gps", default="2024-12-05T00:00:00")
    parser.add_argument("--duration-s", type=float, default=600.0)
    parser.add_argument("--cadence-s", type=float, default=30.0)
    parser.add_argument("--gps-minus-utc-s", type=float, default=18.0)
    args = parser.parse_args(argv)
    if not args.source.is_file():
        parser.error(f"source POE is missing: {args.source}")
    try:
        evidence = extract_poe_arc(
            args.source, args.output, args.receipt, args.start_gps,
            args.duration_s, args.cadence_s, args.gps_minus_utc_s,
            args.spacecraft)
    except (ET.ParseError, OSError, UnicodeError, ValueError) as error:
        parser.exit(2, f"ABORT: {error}\n")
    print(json.dumps(evidence, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
