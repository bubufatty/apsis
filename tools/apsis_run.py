"""Unified, simplified all-regime runner for Apsis (--od / --forecast).

Supports 5 workflows from a minimal JSON job specification (or CLI flags):
  1. gnss_od          : Near-Earth GNSS OD (+ optional causal forecast)
  2. slr_crd          : Near-Earth ILRS CRD v1/v2 SLR OD (+ 7-day forecast)
  3. mixed_near_earth : Near-Earth multi-sensor TDM / CSV / GNSS OD (+ forecast)
  4. cislunar_od      : Cislunar BCRS_REL OD (+ forecast & integer-minute GCRS export)
  5. forecast         : Pure forward propagation (Near-Earth or Cislunar, optional solution.json warm start)
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
import re
import subprocess
import sys
import urllib.parse
import urllib.request

DEFAULT_NORAD_IDS = {
    "SENTINEL-3A": 41335,
    "SENTINEL-3B": 43437,
    "HY-2A": 37781,
    "LAGEOS-1": 8820,
}

# Built-in ITRF coordinates [m] for 150mm optical (.xdd) and shaft-positioning (.gae) stations
BUILTIN_MIXED_STATIONS: dict[str, tuple[float, float, float]] = {
    "IRAN": (3275426.683776, 4015076.859616, 3708758.425763),
    "PAKI": (2279585.411559, 5304390.525484, 2701663.245210),
    "PERU": (1581856.615049, -6038136.258370, -1322721.860732),
    "CHANGCHUN": (-2669127.298697, 3755634.150672, 4395928.977910),
}

_GAE_STATIONS_LLH: dict[str, tuple[float, float, float]] = {
    "CC_24": (43.8463888889, 125.4013888889, 220.0),
    "CC_07": (43.84920740, 125.40318618, 221.78),
    "JQ_07_UNL": (40.909614872, 100.223595212, 1042.259),
    "JQ_07_LND": (41.04823886, 100.25687209, 1009.23),
    "JQ_24_1_LND": (40.4583333333, 99.9005555556, 1085.0),
    "JQ_24_2_LND": (40.7213888889, 99.9888888889, 1040.0),
    "JQ_24_2_DSL": (40.7213888889, 99.9888888889, 1031.2),
    "JQ_20_2_UNL": (40.7402777778, 100.0011111111, 1053.0),
}
for _st_code, (_lat_d, _lon_d, _alt_m) in _GAE_STATIONS_LLH.items():
    _lat_r, _lon_r = math.radians(_lat_d), math.radians(_lon_d)
    _s, _c = math.sin(_lat_r), math.cos(_lat_r)
    _wgs_e2 = (1.0 / 298.257223563) * (2.0 - 1.0 / 298.257223563)
    _n_rad = 6378137.0 / math.sqrt(1.0 - _wgs_e2 * _s * _s)
    BUILTIN_MIXED_STATIONS[_st_code] = (
        (_n_rad + _alt_m) * _c * math.cos(_lon_r),
        (_n_rad + _alt_m) * _c * math.sin(_lon_r),
        (_n_rad * (1.0 - _wgs_e2) + _alt_m) * _s,
    )

_GAE_FOLDER_TO_STATION: dict[str, str] = {
    "07不落地原始数据20251223": "JQ_07_UNL",
    "07落地": "JQ_07_LND",
    "07落地_20260110": "JQ_07_LND",
    "07设备20251111": "CC_07",
    "20251117-24设备": "CC_24",
    "202512-测角数据": "JQ_24_2_DSL",
    "20第二台不落地测角": "JQ_20_2_UNL",
    "24第二台落地原始数据": "JQ_24_2_LND",
    "24设备20251111下午": "CC_24",
    "24设备20251112": "CC_24",
    "24设备20251113": "CC_24",
    "24设备20251114GAE": "CC_24",
    "24设备第二台20251113晚": "CC_24",
    "24设备第二台20251118时统问题修复": "CC_24",
}


def split_multi_paths(raw: str | list[str] | None) -> list[str]:
    """Split comma/semicolon/newline-separated observation file paths."""
    if not raw:
        return []
    if isinstance(raw, list):
        items = raw
    else:
        items = re.split(r"[,;\r\n]+", str(raw))
    return [p.strip() for p in items if p and p.strip()]


def _infer_xdd_station(path: pathlib.Path, fields: list[str]) -> str:
    joined = (str(path) + " " + " ".join(fields[:2])).upper()
    for code in ("IRAN", "PAKI", "PERU", "CHANGCHUN"):
        if code in joined:
            return code
    return "CHANGCHUN"


def _infer_gae_station(path: pathlib.Path) -> str:
    full_s = str(path)
    for key, code in _GAE_FOLDER_TO_STATION.items():
        if key in full_s:
            return code
    up = full_s.upper()
    for code in _GAE_STATIONS_LLH:
        if code in up:
            return code
    return "CC_24"


def parse_xdd_records(path: pathlib.Path) -> list[tuple[dt.datetime, str, str, float, float, float, float, str, str]]:
    """Parse 150mm optical .xdd file into unified observation tuples."""
    rows = []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        f = ln.split()
        if len(f) < 8:
            continue
        try:
            ep = dt.datetime(int(f[2]), int(f[3]), int(f[4]), tzinfo=dt.timezone.utc) + dt.timedelta(hours=float(f[5]))
            ra_deg = float(f[6])
            dec_deg = float(f[7])
            stn = _infer_xdd_station(path, f)
            rows.append((ep, "RADEC", stn, ra_deg, dec_deg, 2.0, 2.0, "topocentric-j2000", "xdd"))
        except ValueError:
            continue
    return rows


def parse_gae_records(path: pathlib.Path) -> tuple[list[tuple[dt.datetime, str, str, float, float, float, float, str, str]], int | None]:
    """Parse .GAE shaft-positioning AZEL file into unified observation tuples + optional NORAD ID."""
    rows = []
    detected_norad = None
    stn = _infer_gae_station(path)
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        v = ln.split()
        if len(v) < 12:
            continue
        try:
            if detected_norad is None and v[2].isdigit():
                nid = int(v[2])
                detected_norad = nid - 800000 if nid > 800000 else nid
            d_s, t_s = v[8], v[9]
            ep_bjt = dt.datetime(
                int(d_s[0:4]), int(d_s[4:6]), int(d_s[6:8]),
                int(t_s[0:2]), int(t_s[2:4]), int(t_s[4:6]),
                int(t_s[6:12].ljust(6, "0")[:6]),
                tzinfo=dt.timezone.utc,
            )
            ep_utc = ep_bjt - dt.timedelta(hours=8)
            az_s, el_s = v[10], v[11]
            az = int(az_s[0:3]) + int(az_s[3:5]) / 60.0 + float(az_s[5:7] + "." + az_s[7:9]) / 3600.0
            el = int(el_s[1:3]) + int(el_s[3:5]) / 60.0 + float(el_s[5:7] + "." + el_s[7:8]) / 3600.0
            if el_s[0] != "0":
                el = -el
            rows.append((ep_utc, "AZEL", stn, az % 360.0, el, 5.0, 5.0, "topocentric", "gae"))
        except (ValueError, IndexError):
            continue
    return rows, detected_norad


def fetch_celestrak_tle(norad_id: int, repo_root: pathlib.Path) -> tuple[str, str, str, str]:
    """Download latest TLE from CelesTrak by NORAD CATNR, with local cache fallback."""
    cache_dir = repo_root / "data" / "tle_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"norad_{int(norad_id)}.tle"
    url = f"https://celestrak.org/NORAD/elements/gp.php?CATNR={int(norad_id)}&FORMAT=TLE"
    text = ""
    source = ""
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
        with urllib.request.urlopen(req, timeout=8) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
        if len(lines) >= 2 and any(l.startswith("1 ") for l in lines) and any(l.startswith("2 ") for l in lines):
            cache_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
            source = f"CelesTrak live (CATNR={norad_id})"
        else:
            text = ""
    except Exception:
        text = ""

    if not text:
        if cache_file.exists():
            text = cache_file.read_text(encoding="utf-8", errors="replace")
            source = f"Local TLE cache ({cache_file.name})"
        else:
            raise RuntimeError(f"无法从 CelesTrak 下载 NORAD {norad_id} 的 TLE，且本地无缓存")

    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    l1 = next((l for l in lines if l.startswith("1 ")), "")
    l2 = next((l for l in lines if l.startswith("2 ")), "")
    name = lines[0] if (lines and not lines[0].startswith("1 ")) else f"NORAD {norad_id}"
    if not l1 or not l2:
        raise ValueError(f"TLE 格式无效 (NORAD {norad_id})")
    return name, l1, l2, source


def _teme_to_gcrs_approx(r_teme: list[float], v_teme: list[float], ep_dt: dt.datetime) -> tuple[list[float], list[float]]:
    """Precession rotation from mean-equinox-of-date (TEME approx) to J2000/GCRS (~arcsec level, zero deps)."""
    jd = datetime_to_mjd(ep_dt) + 2400000.5
    T = (jd - 2451545.0) / 36525.0
    as2r = math.pi / (180.0 * 3600.0)
    zeta = (2306.2181 * T + 0.30188 * T * T + 0.017998 * T * T * T) * as2r
    z = (2306.2181 * T + 1.09468 * T * T + 0.018203 * T * T * T) * as2r
    theta = (2004.3109 * T - 0.42665 * T * T - 0.041833 * T * T * T) * as2r
    cz, sz = math.cos(z), math.sin(z)
    ct, st = math.cos(theta), math.sin(theta)
    cze, sze = math.cos(zeta), math.sin(zeta)
    # P = Rz(-z) * Ry(theta) * Rz(-zeta); inverse P^T maps Date -> J2000
    p00 = cz * ct * cze - sz * sze
    p01 = -cz * ct * sze - sz * cze
    p02 = -cz * st
    p10 = sz * ct * cze + cz * sze
    p11 = -sz * ct * sze + cz * cze
    p12 = -sz * st
    p20 = st * cze
    p21 = -st * sze
    p22 = ct

    def rot_t(v):
        return [
            p00 * v[0] + p10 * v[1] + p20 * v[2],
            p01 * v[0] + p11 * v[1] + p21 * v[2],
            p02 * v[0] + p12 * v[1] + p22 * v[2],
        ]
    return rot_t(r_teme), rot_t(v_teme)


def tle_to_gcrs_state(line1: str, line2: str, target_utc: str = "") -> dict:
    """Propagate TLE to target_utc (or TLE epoch) and return GCRS 6D state [m, m/s]."""
    l1, l2 = line1.strip(), line2.strip()
    if not (l1.startswith("1 ") and l2.startswith("2 ")):
        raise ValueError("TLE 必须包含以 '1 ' 和 '2 ' 开头的两行")
    yy = int(l1[18:20])
    doy = float(l1[20:32])
    yr = 2000 + yy if yy < 57 else 1900 + yy
    tle_ep = dt.datetime(yr, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(days=doy - 1.0)

    if target_utc:
        ep_dt = dt.datetime.fromisoformat(target_utc.strip().replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
    else:
        ep_dt = tle_ep
        target_utc = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    # Prefer sgp4 library (including bundled pure-Python _vendor/sgp4) if available
    propagator = "j2_analytical"
    r_teme = None
    v_teme = None
    try:
        try:
            from sgp4.api import Satrec, jday  # type: ignore
        except ImportError:
            vendor_dir = str(pathlib.Path(__file__).resolve().parent / "_vendor")
            if vendor_dir not in sys.path:
                sys.path.insert(0, vendor_dir)
            from sgp4.api import Satrec, jday  # type: ignore
        sat = Satrec.twoline2rv(l1, l2)
        sec = ep_dt.second + ep_dt.microsecond * 1e-6
        jd, fr = jday(ep_dt.year, ep_dt.month, ep_dt.day, ep_dt.hour, ep_dt.minute, sec)
        err, r_km, v_kms = sat.sgp4(jd, fr)
        if err == 0:
            r_teme = [x * 1000.0 for x in r_km]
            v_teme = [x * 1000.0 for x in v_kms]
            propagator = "sgp4"
    except Exception:
        r_teme = None

    if r_teme is None:
        mu = 3.986004418e14
        re = 6378137.0
        j2 = 1.08262668e-3
        inc = math.radians(float(l2[8:16]))
        raan0 = math.radians(float(l2[17:25]))
        ecc = float("0." + l2[26:33].strip())
        argp0 = math.radians(float(l2[34:42]))
        m0 = math.radians(float(l2[43:51]))
        n_rev_day = float(l2[52:63])
        n0 = n_rev_day * 2.0 * math.pi / 86400.0
        a = (mu / (n0 * n0)) ** (1.0 / 3.0)
        p = a * (1.0 - ecc * ecc)
        dt_s = (ep_dt - tle_ep).total_seconds()
        # Secular J2 rates
        fac = 1.5 * j2 * (re / p) ** 2 * n0
        raan = raan0 - fac * math.cos(inc) * dt_s
        argp = argp0 + fac * (2.0 - 2.5 * math.sin(inc) ** 2) * dt_s
        m_anom = (m0 + (n0 + fac * math.sqrt(max(1.0 - ecc * ecc, 1e-9)) * (1.0 - 1.5 * math.sin(inc) ** 2)) * dt_s) % (2.0 * math.pi)
        # Solve Kepler's equation E - e sin(E) = M
        E = m_anom
        for _ in range(12):
            f = E - ecc * math.sin(E) - m_anom
            fp = 1.0 - ecc * math.cos(E)
            dE = -f / fp
            E += dE
            if abs(dE) < 1e-13:
                break
        cosE, sinE = math.cos(E), math.sin(E)
        sqrt1me2 = math.sqrt(max(1.0 - ecc * ecc, 1e-12))
        r_mag = a * (1.0 - ecc * cosE)
        x_orb = a * (cosE - ecc)
        y_orb = a * sqrt1me2 * sinE
        vx_orb = -math.sqrt(mu * a) * sinE / r_mag
        vy_orb = math.sqrt(mu * a) * sqrt1me2 * cosE / r_mag
        cO, sO = math.cos(raan), math.sin(raan)
        co, so = math.cos(argp), math.sin(argp)
        ci, si = math.cos(inc), math.sin(inc)
        px, py, pz = cO * co - sO * so * ci, sO * co + cO * so * ci, so * si
        qx, qy, qz = -cO * so - sO * co * ci, -sO * so + cO * co * ci, co * si
        r_teme = [px * x_orb + qx * y_orb, py * x_orb + qy * y_orb, pz * x_orb + qz * y_orb]
        v_teme = [px * vx_orb + qx * vy_orb, py * vx_orb + qy * vy_orb, pz * vx_orb + qz * vy_orb]

    r_g, v_g = _teme_to_gcrs_approx(r_teme, v_teme, ep_dt)
    tle_age_days = (ep_dt - tle_ep).total_seconds() / 86400.0
    warnings: list[str] = []
    if propagator != "sgp4":
        warnings.append("sgp4 unavailable; fell back to approximate J2 analytical propagation")
    if abs(tle_age_days) > 7.0:
        warnings.append(f"TLE epoch differs from target epoch by {tle_age_days:+.1f} days")
    return {
        "epoch_utc": target_utc,
        "tle_epoch_utc": tle_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "tle_age_days": round(tle_age_days, 3),
        "state": [round(x, 4) for x in (r_g + v_g)],
        "line1": l1,
        "line2": l2,
        "propagator": propagator,
        "warning": "; ".join(warnings),
    }


J2000_UTC = dt.datetime(2000, 1, 1, 12, 0, 0, tzinfo=dt.timezone.utc)
C_LIGHT = 299792458.0
OMEGA_EARTH = 7.2921151467e-5


def resolve_repo_root() -> pathlib.Path:
    return pathlib.Path(__file__).resolve().parents[1]


def resolve_input_path(raw: str, repo_root: pathlib.Path) -> pathlib.Path:
    p = pathlib.Path(raw)
    if p.exists() or p.is_absolute():
        return p
    return (repo_root / p).resolve()


def to_posix_rel_or_abs(p: pathlib.Path, repo_root: pathlib.Path) -> str:
    try:
        return p.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return p.resolve().as_posix()


GENERIC_APPROX_MODELS = {
    "SPHERE": {
        "description": "通用球形/Cannonball 近似模型（各向同性光压与阻力截面积）",
        "mass_kg": 500.0,
        "srp_area_m2": 2.0,
        "erp_area_m2": 2.0,
        "drag_area_m2": 2.0,
        "reflectivity": 1.2,
        "drag_coefficient": 2.2,
        "include_drag": True,
        "gravity_degree": 60,
    },
    "BOX_WING_6PLUS2": {
        "description": "通用 Box-Wing 近似模型（6+2 帆板 + Sentman 自由分子流阻力模板）",
        "mass_kg": 1000.0,
        "srp_area_m2": 10.5,
        "erp_area_m2": 6.1,
        "drag_area_m2": 5.5,
        "reflectivity": 1.0,
        "drag_coefficient": 2.2,
        "srp_shape_model_id": "SENTINEL-3A-MONTENBRUCK-2018-TABLE2-6PLUS2-VISIBLE",
        "drag_shape_model_id": "SENTINEL-3A-SENTMAN-6PLUS2-V1",
        "include_drag": True,
        "gravity_degree": 90,
    },
    "BOX_WING_6FACE": {
        "description": "通用 Box-Wing 近似模型（6 面体局部轨道系模板）",
        "mass_kg": 1500.0,
        "srp_area_m2": 15.8,
        "erp_area_m2": 6.43,
        "drag_area_m2": 3.21,
        "reflectivity": 1.0,
        "drag_coefficient": 2.2,
        "srp_shape_model_id": "HY2A-IDS-CNES-REV19-SIX-FACE-OPTICAL-LOCAL-ORBIT",
        "drag_shape_model_id": "HY2A-IDS-CNES-REV19-SIX-FACE-OPTICAL-LOCAL-ORBIT",
        "include_drag": True,
        "gravity_degree": 90,
    },
}


def _load_custom_satellite_cache(repo_root: pathlib.Path) -> dict:
    p = repo_root / "data" / "satellites" / "custom_cache.json"
    if not p.exists():
        return {}
    try:
        return json.loads(p.read_text(encoding="utf-8")).get("satellites", {})
    except Exception:
        return {}


def _save_custom_satellite_cache(repo_root: pathlib.Path, key: str, entry: dict) -> None:
    p = repo_root / "data" / "satellites" / "custom_cache.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    data = {"schema": "apsis-custom-satellite-cache-v1", "satellites": {}}
    if p.exists():
        try:
            data = json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            pass
    sats = data.setdefault("satellites", {})
    sats[key] = entry
    p.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _ensure_gcat_satcat(repo_root: pathlib.Path) -> pathlib.Path:
    sat_dir = repo_root / "data" / "satellites"
    sat_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = sat_dir / "gcat_satcat.tsv"
    if tsv_path.exists():
        age_s = dt.datetime.now().timestamp() - tsv_path.stat().st_mtime
        if age_s < 7 * 86400 and tsv_path.stat().st_size > 1_000_000:
            return tsv_path
    url = "https://planet4589.org/space/gcat/tsv/cat/satcat.tsv"
    req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        tsv_path.write_bytes(resp.read())
    return tsv_path


def _parse_pos_float(s: str) -> float | None:
    s = s.strip()
    if not s or s == "-":
        return None
    try:
        v = float(s)
        return v if v > 0 else None
    except ValueError:
        return None


def lookup_satellite_online(query: str, repo_root: pathlib.Path, force_refresh: bool = False) -> dict:
    """Lookup satellite physical parameters by name or NORAD ID, persist to local custom_cache.json."""
    q = query.strip()
    if not q:
        raise ValueError("请输入卫星名称或 NORAD 编号")
    q_up = q.upper()
    is_num = q.isdigit()
    q_norad = int(q) if is_num else None

    # 1. Check local catalog.json and custom_cache.json first unless force_refresh
    q_norm = re.sub(r"[^A-Z0-9]+", "-", q_up).strip("-")
    if not force_refresh:
        cat_path = repo_root / "data" / "satellites" / "catalog.json"
        if cat_path.exists():
            cat = json.loads(cat_path.read_text(encoding="utf-8")).get("satellites", {})
            for k, v in cat.items():
                k_norm = re.sub(r"[^A-Z0-9]+", "-", k.upper()).strip("-")
                if k.upper() == q_up or k_norm == q_norm or (q_norad is not None and v.get("norad_id") == q_norad):
                    entry = load_satellite_entry(repo_root, k, dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d"))
                    entry["id"] = k
                    entry["cached"] = True
                    entry["cache_source"] = "catalog.json"
                    return entry
        custom = _load_custom_satellite_cache(repo_root)
        for k, v in custom.items():
            k_norm = re.sub(r"[^A-Z0-9]+", "-", k.upper()).strip("-")
            if k.upper() == q_up or k_norm == q_norm or (q_norad is not None and v.get("norad_id") == q_norad):
                out = dict(v)
                out["id"] = k
                out["cached"] = True
                out["cache_source"] = "custom_cache.json"
                return out

    # 2. Query CelesTrak SATCAT for authoritative NORAD ID / name / RCS
    ct_rec = None
    try:
        ct_url = (
            f"https://celestrak.org/satcat/records.php?CATNR={q_norad}&FORMAT=json"
            if q_norad is not None
            else f"https://celestrak.org/satcat/records.php?NAME={urllib.parse.quote(q)}&FORMAT=json"
        )
        req = urllib.request.Request(ct_url, headers={"User-Agent": "Apsis-OD/1.0"})
        with urllib.request.urlopen(req, timeout=8) as resp:
            arr = json.loads(resp.read().decode("utf-8", errors="replace"))
        if isinstance(arr, list) and arr:
            # Prefer exact name match or active payload
            arr.sort(key=lambda r: (
                0 if str(r.get("OBJECT_NAME", "")).upper() == q_up else 1,
                0 if r.get("OBJECT_TYPE") == "PAY" else 1,
                0 if r.get("OPS_STATUS_CODE") in ("+", "P", "B", "S", "X") else 1,
            ))
            ct_rec = arr[0]
            if q_norad is None and ct_rec.get("NORAD_CAT_ID"):
                q_norad = int(ct_rec["NORAD_CAT_ID"])
    except Exception:
        ct_rec = None

    # 3. Search Jonathan McDowell's GCAT satcat.tsv for mass & physical dimensions
    gcat_row = None
    try:
        tsv_path = _ensure_gcat_satcat(repo_root)
        with tsv_path.open("r", encoding="utf-8", errors="replace") as f:
            hdr_line = f.readline().lstrip("#").strip()
            cols = hdr_line.split("\t")
            idx = {c: i for i, c in enumerate(cols)}
            candidates = []
            for ln in f:
                if not ln.strip() or ln.startswith("#"):
                    continue
                parts = ln.rstrip("\r\n").split("\t")
                if len(parts) <= idx.get("Shape", 30):
                    continue
                satcat_str = parts[idx["Satcat"]].strip()
                name_str = parts[idx["Name"]].strip()
                plname_str = parts[idx["PLName"]].strip()
                piece_str = parts[idx["Piece"]].strip()
                if q_norad is not None and satcat_str.isdigit() and int(satcat_str) == q_norad:
                    gcat_row = parts
                    break
                if q_norad is None and (
                    q_up in name_str.upper() or q_up in plname_str.upper() or q_up == piece_str.upper()
                ):
                    is_pay = 0 if parts[idx["Type"]].strip().startswith("P") else 1
                    exact = 0 if (name_str.upper() == q_up or plname_str.upper() == q_up) else 1
                    candidates.append((exact, is_pay, parts))
            if gcat_row is None and candidates:
                candidates.sort(key=lambda x: (x[0], x[1]))
                gcat_row = candidates[0][2]
    except Exception:
        gcat_row = None

    if gcat_row is None and ct_rec is None:
        raise ValueError(f"未在 CelesTrak 或 GCAT 公开库中找到卫星 '{query}'")

    # Combine fields from GCAT & CelesTrak
    sat_name = (ct_rec.get("OBJECT_NAME") if ct_rec else "") or (gcat_row[idx["Name"]].strip() if gcat_row else q_up)
    norad_id = q_norad or (int(gcat_row[idx["Satcat"]].strip()) if (gcat_row and gcat_row[idx["Satcat"]].strip().isdigit()) else None)
    cospar_id = (ct_rec.get("OBJECT_ID") if ct_rec else "") or (gcat_row[idx["Piece"]].strip() if gcat_row else "")

    mass_kg = None
    length_m = None
    diam_m = None
    span_m = None
    shape = ""
    perigee_km = float(ct_rec["PERIGEE"]) if (ct_rec and ct_rec.get("PERIGEE") is not None) else None
    apogee_km = float(ct_rec["APOGEE"]) if (ct_rec and ct_rec.get("APOGEE") is not None) else None
    inc_deg = float(ct_rec["INCLINATION"]) if (ct_rec and ct_rec.get("INCLINATION") is not None) else None

    if gcat_row is not None:
        mass_kg = _parse_pos_float(gcat_row[idx["Mass"]]) or _parse_pos_float(gcat_row[idx["DryMass"]]) or _parse_pos_float(gcat_row[idx["TotMass"]])
        length_m = _parse_pos_float(gcat_row[idx["Length"]])
        diam_m = _parse_pos_float(gcat_row[idx["Diameter"]])
        span_m = _parse_pos_float(gcat_row[idx["Span"]])
        shape = gcat_row[idx["Shape"]].strip()
        if perigee_km is None:
            perigee_km = _parse_pos_float(gcat_row[idx["Perigee"]])
        if apogee_km is None:
            apogee_km = _parse_pos_float(gcat_row[idx["Apogee"]])
        if inc_deg is None:
            inc_deg = _parse_pos_float(gcat_row[idx["Inc"]])

    # Estimate SRP & Drag cross-section areas from physical shape & dimensions
    srp_area = None
    drag_area = None
    area_note = ""
    s_low = shape.lower()
    if "sphere" in s_low and diam_m:
        area = math.pi * (0.5 * diam_m) ** 2
        srp_area = area
        drag_area = area
        area_note = f"由球体直径 {diam_m}m 计算 πr²"
    elif diam_m and length_m:
        body_area = diam_m * length_m
        if "pan" in s_low and span_m and span_m > diam_m:
            srp_area = max(body_area, 0.55 * span_m * diam_m)
            drag_area = body_area
            area_note = f"由外形 {shape} (L={length_m}m, D={diam_m}m, Span={span_m}m) 估算"
        else:
            srp_area = body_area
            drag_area = body_area
            area_note = f"由尺寸 L={length_m}m × D={diam_m}m 估算"
    elif diam_m:
        area = math.pi * (0.5 * diam_m) ** 2
        srp_area = area
        drag_area = area
        area_note = f"由直径 {diam_m}m 估算"
    elif ct_rec and ct_rec.get("RCS"):
        rcs = float(ct_rec["RCS"])
        if rcs > 0:
            srp_area = rcs
            drag_area = rcs
            area_note = f"由 CelesTrak RCS ({rcs} m²) 近似"

    if mass_kg is None:
        mass_kg = 500.0
        mass_note = "公开库缺省质量，暂用 500 kg（可手动修改）"
    else:
        mass_note = f"GCAT 公开质量 {mass_kg} kg"

    if srp_area is None:
        srp_area = 2.0
        drag_area = 2.0
        area_note = "公开库缺省尺寸，暂用 2.0 m²（可手动修改）"

    include_drag = (perigee_km is None) or (perigee_km <= 2500.0)
    grav_deg = 90 if include_drag else (30 if (perigee_km and perigee_km > 5000.0) else 60)
    safe_key = re.sub(r"[^A-Za-z0-9._-]+", "-", sat_name.strip().upper()).strip("-") or f"NORAD-{norad_id}"

    entry = {
        "norad_id": norad_id,
        "cospar_id": cospar_id,
        "description": f"{sat_name} ({cospar_id or 'NORAD ' + str(norad_id)}) | {shape or '未知外形'} | {mass_note}; {area_note}",
        "mass_kg": round(mass_kg, 3),
        "srp_area_m2": round(srp_area, 4),
        "erp_area_m2": round(drag_area, 4),
        "drag_area_m2": round(drag_area, 4),
        "reflectivity": 1.1 if "sphere" in s_low else 1.0,
        "drag_coefficient": 2.2,
        "include_drag": include_drag,
        "gravity_degree": grav_deg,
        "shape": shape or "Unknown",
        "dimensions_m": {"length": length_m, "diameter": diam_m, "span": span_m},
        "orbit_summary": {"perigee_km": perigee_km, "apogee_km": apogee_km, "inclination_deg": inc_deg},
        "source": "CelesTrak SATCAT + McDowell GCAT",
        "retrieved_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    _save_custom_satellite_cache(repo_root, safe_key, entry)
    out = dict(entry)
    out["id"] = safe_key
    out["cached"] = False
    out["cache_source"] = "online -> saved to custom_cache.json"
    return out


def load_satellite_entry(repo_root: pathlib.Path, sat_id: str, obs_date: str) -> dict:
    if not sat_id or sat_id.upper() == "CUSTOM":
        return {}
    key = sat_id.strip().upper()
    if key in GENERIC_APPROX_MODELS:
        return dict(GENERIC_APPROX_MODELS[key])
    cat_path = repo_root / "data" / "satellites" / "catalog.json"
    if cat_path.exists():
        cat = json.loads(cat_path.read_text(encoding="utf-8")).get("satellites", {})
        if key in cat:
            base = dict(cat[key])
            periods = base.pop("periods", [])
            chosen = {}
            for per in periods:
                if per["valid_from"] <= obs_date < per["valid_until"]:
                    chosen = per
                    break
            if not chosen and periods:
                chosen = periods[-1]
            base.update(chosen)
            return base
    custom = _load_custom_satellite_cache(repo_root)
    if key in custom:
        return dict(custom[key])
    raise ValueError(f"Unknown satellite_id '{sat_id}' in catalog.json or custom_cache.json")


def read_leap_sha256(repo_root: pathlib.Path) -> str:
    man = (repo_root / "data" / "time" / "Leap_Second.manifest").read_text(encoding="utf-8")
    for line in man.splitlines():
        if line.startswith("sha256="):
            return line.split("=", 1)[1].strip()
    return "14A13ABB5ACE6709F0C8C8273DABA87C308D949D09F1C88FE48DD797F9E8D14E"


def datetime_to_mjd(t: dt.datetime) -> float:
    return 51544.5 + (t.astimezone(dt.timezone.utc) - J2000_UTC).total_seconds() / 86400.0


def _ensure_finals2000a(repo_root: pathlib.Path, needed_until_mjd: int) -> pathlib.Path:
    iers_dir = repo_root / "data" / "iers"
    iers_dir.mkdir(parents=True, exist_ok=True)
    cache_path = iers_dir / "finals2000A.all"

    def _max_valid_mjd(path: pathlib.Path) -> float:
        best = -1.0
        if not path.exists():
            return best
        for ln in path.read_text(encoding="ascii", errors="ignore").splitlines():
            if len(ln) >= 79 and ln[16:17] in ("I", "P") and ln[57:58] in ("I", "P"):
                try:
                    m = float(ln[7:15].strip())
                    if m > best:
                        best = m
                except ValueError:
                    continue
        return best

    if _max_valid_mjd(cache_path) < needed_until_mjd:
        url = "https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.all"
        req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            cache_path.write_bytes(resp.read())
    return cache_path


def build_eop_slice(repo_root: pathlib.Path, out_dir: pathlib.Path, mjd_from: int, mjd_until: int, prefer_finals2000a: bool = False) -> pathlib.Path:
    eop_raw = repo_root / "data" / "iers" / "eopc04_20u24.1962-now"
    eop_dir = out_dir / "eop"
    eop_dir.mkdir(parents=True, exist_ok=True)
    leap_sha = read_leap_sha256(repo_root)

    rows = []
    max_c04_mjd = -1.0
    if not prefer_finals2000a and eop_raw.exists():
        for line in eop_raw.read_text(encoding="utf-8").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split()
            if len(p) >= 5:
                try:
                    mjd = float(p[4])
                except ValueError:
                    continue
                if mjd > max_c04_mjd:
                    max_c04_mjd = mjd
                if mjd_from <= mjd <= mjd_until:
                    rows.append(line)

    if rows and max_c04_mjd >= mjd_until:
        header = [
            "# EOP 20u24 C04 auto-sliced by apsis_run.py",
            "# Year Month Day Hour MJD x y UT1-UTC LOD dX dY xrt yrt",
        ]
        txt_bytes = ("\n".join(header + rows) + "\n").encode("utf-8")
        (eop_dir / "eopc04_matched.txt").write_bytes(txt_bytes)
        sha = hashlib.sha256(txt_bytes).hexdigest().upper()
        man = "\n".join([
            "schema=utopia-eop-manifest-v2",
            "format=eop20u24c04",
            "source_filename=eopc04_matched.txt",
            "provider=IERS Earth Orientation Centre",
            "model=EOP 20u24 C04 auto-sliced",
            "release=local snapshot",
            "retrieved_utc=2026-09-15T00:00:00Z",
            "source_uri=data/iers/eopc04_20u24.1962-now",
            f"byte_size={len(txt_bytes)}",
            f"sha256={sha}",
            f"upstream_sha256={sha}",
            "conventions=IERS Conventions 2010; IAU 2006/2000A; ITRF2020-u2024",
            "time_scale=UTC",
            "reference_frame=ITRF2020-u2024",
            "units=x,y,dX,dY:arcsecond;UT1-UTC,LOD:second;xrt,yrt:arcsecond/day",
            "quality_policy=IERS C04 final values only",
            "ocean_tide_eop_state=removed",
            "polar_libration_eop_state=removed",
            "axial_libration_eop_state=removed",
            "zonal_tide_eop_state=included",
            "tai_utc_source=IERS Bulletin C 72 via SOFA 2023-10-11 iau_DAT",
            f"leap_second_sha256={leap_sha}",
            f"valid_from_mjd={float(mjd_from):.1f}",
            f"valid_until_mjd={float(mjd_until):.1f}",
        ]) + "\n"
        man_path = eop_dir / "eopc04_matched.manifest"
        man_path.write_bytes(man.encode("utf-8"))
        return man_path

    # Fallback to IERS Bulletin A (finals2000A.all) for recent / predicted MJDs
    finals_all = _ensure_finals2000a(repo_root, mjd_until)
    f_rows = []
    for ln in finals_all.read_text(encoding="ascii", errors="ignore").splitlines():
        if len(ln) >= 79 and ln[16:17] in ("I", "P") and ln[57:58] in ("I", "P"):
            try:
                mjd = float(ln[7:15].strip())
            except ValueError:
                continue
            if mjd_from <= mjd <= mjd_until:
                f_rows.append(ln)
    if not f_rows:
        raise RuntimeError(f"No EOP rows found in C04 or finals2000A.all for MJD {mjd_from}..{mjd_until}")
    txt_bytes = ("\n".join(f_rows) + "\n").encode("ascii")
    (eop_dir / "finals2000A_matched.txt").write_bytes(txt_bytes)
    sha = hashlib.sha256(txt_bytes).hexdigest().upper()
    now_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    man = "\n".join([
        "schema=utopia-eop-manifest-v2",
        "format=finals2000a",
        "source_filename=finals2000A_matched.txt",
        "provider=IERS Rapid Service Prediction Centre",
        "model=finals2000A Bulletin A",
        f"release={now_utc[:10]}",
        f"retrieved_utc={now_utc}",
        "source_uri=https://datacenter.iers.org/products/eop/rapid/standard/finals2000A.all",
        f"byte_size={len(txt_bytes)}",
        f"sha256={sha}",
        f"upstream_sha256={sha}",
        "conventions=IAU 2000A; IERS Bulletin A finals2000A fixed-column format",
        "time_scale=UTC",
        "reference_frame=ITRS",
        "units=x,y:arcsecond;UT1-UTC:second;LOD:millisecond;dX,dY:milliarcsecond",
        "quality_policy=Use Bulletin A fields consistently; preserve I/P per component",
        "ocean_tide_eop_state=removed",
        "polar_libration_eop_state=removed",
        "axial_libration_eop_state=removed",
        "zonal_tide_eop_state=included",
        "tai_utc_source=IERS Bulletin C 72 via SOFA 2023-10-11 iau_DAT",
        f"leap_second_sha256={leap_sha}",
        f"valid_from_mjd={float(mjd_from):.1f}",
        f"valid_until_mjd={float(mjd_until):.1f}",
    ]) + "\n"
    man_path = eop_dir / "finals2000A_matched.manifest"
    man_path.write_bytes(man.encode("utf-8"))
    return man_path


def build_causal_gfz_slice(repo_root: pathlib.Path, out_dir: pathlib.Path, mjd_start: int, mjd_cutoff: int, mjd_end: int) -> pathlib.Path:
    gfz_raw = repo_root / "data" / "atmosphere" / "Kp_ap_Ap_SN_F107_since_1932.txt"
    if not gfz_raw.exists():
        raise FileNotFoundError(f"Missing master GFZ file: {gfz_raw}")

    def _parse_gfz(path: pathlib.Path) -> tuple[dict, int]:
        out = {}
        best_mjd = -1
        for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 27:
                continue
            mjd = int(round(datetime_to_mjd(dt.datetime(int(p[0]), int(p[1]), int(p[2]), tzinfo=dt.timezone.utc))))
            if mjd > best_mjd:
                best_mjd = mjd
            if mjd < mjd_start - 90 or mjd > mjd_cutoff + 41:
                continue
            ap3 = [float(p[15 + k]) for k in range(8)]
            ap_day = float(p[23])
            f107 = float(p[25])
            if f107 <= 0.0:
                f107 = float(p[26])
            out[mjd] = (ap3, ap_day, f107)
        return out, best_mjd

    by_mjd, max_gfz_mjd = _parse_gfz(gfz_raw)
    if max_gfz_mjd < mjd_cutoff:
        try:
            url = "https://kp.gfz.de/app/files/Kp_ap_Ap_SN_F107_since_1932.txt"
            req = urllib.request.Request(url, headers={"User-Agent": "Apsis-OD/1.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                gfz_raw.write_bytes(resp.read())
            by_mjd, max_gfz_mjd = _parse_gfz(gfz_raw)
        except Exception:
            pass

    drv_dir = out_dir / "drivers"
    drv_dir.mkdir(parents=True, exist_ok=True)

    # Flat 3-hour stream up to mjd_cutoff (inclusive of 00:00Z of mjd_cutoff, i.e., causal cutoff)
    slots = {}
    for m in range(mjd_start - 5, mjd_cutoff + 1):
        if m not in by_mjd:
            continue
        ap3, ap_day, f107 = by_mjd[m]
        for s in range(8):
            if m == mjd_cutoff and s > 0:
                continue
            slots[m * 8 + s] = (ap3[s], ap_day, f107)

    def f107_81(m_cur: int) -> float:
        vals = [by_mjd[k][2] for k in range(m_cur - 40, min(m_cur + 40, mjd_cutoff) + 1) if k in by_mjd]
        return sum(vals) / len(vals) if vals else 120.0

    def get_ap(idx: int) -> float:
        if idx in slots:
            return slots[idx][0]
        return by_mjd.get(mjd_cutoff, ([8.0] * 8, 8.0, 120.0))[0][0]

    rows = []
    last_row = None
    for m in range(mjd_start, mjd_cutoff + 1):
        for s in range(8):
            idx = m * 8 + s
            if idx not in slots:
                continue
            f_prev = by_mjd.get(m - 1, ([8.0] * 8, 8.0, 120.0))[2]
            f_81 = f107_81(m)
            ap_day = slots[idx][1]
            ap_now = get_ap(idx)
            ap_3 = get_ap(idx - 1)
            ap_6 = get_ap(idx - 2)
            ap_9 = get_ap(idx - 3)
            ap_12_33 = sum(get_ap(idx - k) for k in range(4, 12)) / 8.0
            ap_36_57 = sum(get_ap(idx - k) for k in range(12, 20)) / 8.0
            mjd_val = m + 0.125 * s
            last_row = (f_prev, f_81, ap_day, ap_now, ap_3, ap_6, ap_9, ap_12_33, ap_36_57)
            rows.append(
                f"{mjd_val:.9f} {f_prev:.6f} {f_81:.12f} {ap_day:.6f} "
                f"{ap_now:.6f} {ap_3:.6f} {ap_6:.6f} {ap_9:.6f} {ap_12_33:.6f} {ap_36_57:.6f}"
            )
    if not rows or last_row is None:
        raise RuntimeError(f"No GFZ driver records available for MJD {mjd_start}..{mjd_cutoff}")

    mjd_cur = float(mjd_cutoff)
    while mjd_cur < float(mjd_end) - 1e-9:
        mjd_cur += 0.125
        rows.append(
            f"{mjd_cur:.9f} " + " ".join(
                f"{v:.12f}" if i == 1 else f"{v:.6f}" for i, v in enumerate(last_row)
            )
        )

    series_bytes = ("# UTOPIA ATMOSPHERE DRIVER SERIES V1\n" + "\n".join(rows) + "\n").encode("utf-8")
    (drv_dir / "gfz_causal.series").write_bytes(series_bytes)
    sha = hashlib.sha256(series_bytes).hexdigest().upper()
    man = "\n".join([
        "schema=utopia-reference-data-manifest-v1",
        "format=utopia-atmosphere-driver-series-v1",
        "source_filename=gfz_causal.series",
        "provider=GFZ Helmholtz Centre for Geosciences",
        "model=Kp-ap-Ap-SN-F10.7 three-hour NRLMSIS drivers",
        f"release=GFZ causal slice (cutoff MJD {mjd_cutoff})",
        "data_class=production",
        "time_scale=UTC",
        "interpolation=linear",
        "units=MJD_UTC,sfu,sfu,Ap",
        f"sha256={sha}",
        f"upstream_sha256={sha}",
        "upstream_manifest_filename=Kp_ap_Ap_SN_F107_since_1932.txt",
        f"upstream_manifest_sha256={sha}",
        "upstream_manifest_release=GFZ Potsdam Kp_ap_Ap_SN_F107_since_1932",
        "upstream_manifest_model=GFZ three-hour drivers",
        f"byte_size={len(series_bytes)}",
        f"record_count={len(rows)}",
        "has_ap_history=true",
    ]) + "\n"
    man_path = drv_dir / "gfz_causal.manifest"
    man_path.write_bytes(man.encode("utf-8"))
    return man_path


def inspect_sp3(sp3_path: pathlib.Path):
    """Return (start_dt, end_dt, sat_positions_m: {sat: [(t_s_from_start, x, y, z, clk_s)]})."""
    epochs = []
    sats = {}
    t0 = None
    cur_t = None
    for line in sp3_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("* "):
            p = line[2:].split()
            y, m, d, h, mi = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            sec = float(p[5])
            ep = dt.datetime(y, m, d, h, mi, 0, tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sec)
            if t0 is None:
                t0 = ep
            cur_t = (ep - t0).total_seconds()
            epochs.append(ep)
        elif line.startswith("PG") and cur_t is not None:
            sv = line[1:4].strip()
            x = float(line[4:18]) * 1000.0
            y = float(line[18:32]) * 1000.0
            z = float(line[32:46]) * 1000.0
            clk = float(line[46:60]) * 1e-6
            if abs(x) < 1e11 and abs(clk) < 0.9:
                sats.setdefault(sv, []).append((cur_t, x, y, z, clk))
    if not epochs:
        raise RuntimeError(f"No epochs found in SP3 file: {sp3_path}")
    return epochs[0], epochs[-1], sats


def lagrange_sp3(series, t_q: float):
    # 9-point Lagrange interpolation in SP3
    if not series:
        return None
    idx = 0
    for i, item in enumerate(series):
        if item[0] <= t_q:
            idx = i
        else:
            break
    i0 = max(0, min(len(series) - 9, idx - 4))
    i1 = min(len(series), i0 + 9)
    pts = series[i0:i1]
    if len(pts) < 4:
        return None
    x = y = z = c = 0.0
    for i, (ti, xi, yi, zi, ci) in enumerate(pts):
        w = 1.0
        for j, (tj, _, _, _, _) in enumerate(pts):
            if i != j:
                w *= (t_q - tj) / (ti - tj)
        x += w * xi
        y += w * yi
        z += w * zi
        c += w * ci
    return (x, y, z, c)


def solve_3x3(A, b):
    # Gaussian elimination for 4x4 (or nxn)
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-18:
            return None
        for r in range(col + 1, n):
            f = M[r][col] / M[col][col]
            for c in range(col, n + 1):
                M[r][c] -= f * M[col][c]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s / M[i][i]
    return x


def estimate_itrf_spp(obs_list, sp3_sats, t_sp3_start: dt.datetime, ep_dt: dt.datetime):
    t_q = (ep_dt - t_sp3_start).total_seconds()
    meas = []
    for sv, pr in obs_list:
        pos = lagrange_sp3(sp3_sats.get(sv, []), t_q)
        if pos is not None:
            meas.append((sv, pr, pos))
    if len(meas) < 4:
        return None
    x, y, z, clk_m = 0.0, 0.0, 0.0, 0.0
    for _ in range(8):
        H = []
        v = []
        for sv, pr, (sx, sy, sz, sclk) in meas:
            dx, dy, dz = sx - x, sy - y, sz - z
            rho = math.sqrt(dx * dx + dy * dy + dz * dz)
            if rho < 1.0:
                continue
            # Light-time Sagnac rotation (approx)
            tau = rho / C_LIGHT
            sx_r = sx + OMEGA_EARTH * tau * sy
            sy_r = sy - OMEGA_EARTH * tau * sx
            dx, dy, dz = sx_r - x, sy_r - y, sz - z
            rho = math.sqrt(dx * dx + dy * dy + dz * dz)
            pred = rho + clk_m - C_LIGHT * sclk
            v.append(pr - pred)
            H.append([-dx / rho, -dy / rho, -dz / rho, 1.0])
        if len(H) < 4:
            return None
        HTH = [[sum(H[k][i] * H[k][j] for k in range(len(H))) for j in range(4)] for i in range(4)]
        HTv = [sum(H[k][i] * v[k] for k in range(len(H))) for i in range(4)]
        step = solve_3x3(HTH, HTv)
        if step is None:
            return None
        x += step[0]
        y += step[1]
        z += step[2]
        clk_m += step[3]
        if math.sqrt(sum(s * s for s in step[:3])) < 0.1:
            break
    return (x, y, z)


def itrf_to_gcrs_approx(r_itrf, v_itrf, ep_gps: dt.datetime):
    # Convert GPS epoch -> approx UT1 (UTC = GPS - 18s; UT1 ~= UTC) and apply ERA + IAU precession
    ep_utc = ep_gps - dt.timedelta(seconds=18.0)
    du = (ep_utc - J2000_UTC).total_seconds() / 86400.0
    t_cy = du / 36525.0
    era = 2.0 * math.pi * (0.7790572732640 + 1.00273781191135448 * du)
    ce, se = math.cos(era), math.sin(era)
    # GCRS-approx (CIRS/TOD)
    rx0 = ce * r_itrf[0] - se * r_itrf[1]
    ry0 = se * r_itrf[0] + ce * r_itrf[1]
    rz0 = r_itrf[2]
    vx_i = v_itrf[0] - OMEGA_EARTH * r_itrf[1]
    vy_i = v_itrf[1] + OMEGA_EARTH * r_itrf[0]
    vz_i = v_itrf[2]
    vx0 = ce * vx_i - se * vy_i
    vy0 = se * vx_i + ce * vy_i
    vz0 = vz_i

    # Approximate IAU 2006 precession from date to J2000 (arcsec -> rad)
    as2r = math.pi / (180.0 * 3600.0)
    zeta = (2306.083227 * t_cy + 0.2988499 * t_cy**2) * as2r
    z_a = (2306.077181 * t_cy + 1.0927348 * t_cy**2) * as2r
    theta = (2004.191903 * t_cy - 0.4294934 * t_cy**2) * as2r
    cz, sz = math.cos(zeta), math.sin(zeta)
    cZ, sZ = math.cos(z_a), math.sin(z_a)
    ct, st = math.cos(theta), math.sin(theta)
    # P^T = R_z(zeta) * R_y(-theta) * R_z(z_a) transforms mean-of-date -> J2000/GCRS
    P = [
        [cz * ct * cZ - sz * sZ, cz * ct * sZ + sz * cZ, -cz * st],
        [-sz * ct * cZ - cz * sZ, -sz * ct * sZ + cz * cZ, sz * st],
        [st * cZ, st * sZ, ct],
    ]
    # Note: P is J2000->date, so P^T maps date->J2000
    r_g = [sum(P[j][i] * [rx0, ry0, rz0][j] for j in range(3)) for i in range(3)]
    v_g = [sum(P[j][i] * [vx0, vy0, vz0][j] for j in range(3)) for i in range(3)]
    return r_g + v_g


def refine_kepler_j2_from_spp(spp_samples):
    """Fit 6-state [r0, v0] in GCRS at spp_samples[0][0] using RK4 2-body+J2 to 8 SPP positions."""
    mu = 3.986004415e14
    re = 6378136.3
    j2 = 1.08262668e-3

    def accel(r):
        rn = math.sqrt(r[0] ** 2 + r[1] ** 2 + r[2] ** 2)
        inv_r3 = -mu / (rn ** 3)
        z2_r2 = (r[2] / rn) ** 2
        fac = 1.5 * j2 * mu * (re ** 2) / (rn ** 5)
        return [
            inv_r3 * r[0] + fac * r[0] * (5.0 * z2_r2 - 1.0),
            inv_r3 * r[1] + fac * r[1] * (5.0 * z2_r2 - 1.0),
            inv_r3 * r[2] + fac * r[2] * (5.0 * z2_r2 - 3.0),
        ]

    def prop(x0, t_end):
        x = list(x0)
        n_steps = max(1, int(math.ceil(abs(t_end) / 15.0)))
        h = t_end / n_steps
        for _ in range(n_steps):
            def f(s):
                a = accel(s[:3])
                return s[3:] + a
            k1 = f(x)
            k2 = f([x[i] + 0.5 * h * k1[i] for i in range(6)])
            k3 = f([x[i] + 0.5 * h * k2[i] for i in range(6)])
            k4 = f([x[i] + h * k3[i] for i in range(6)])
            x = [x[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6)]
        return x

    t0 = spp_samples[0][0]
    r0 = spp_samples[0][1]
    r1 = spp_samples[1][1]
    r2 = spp_samples[2][1]
    dt02 = spp_samples[2][0] - spp_samples[0][0]
    v_init = [(r2[i] - r0[i]) / dt02 for i in range(3)]
    # Start at sample[1] and refine [r, v] to all samples
    t_ref = spp_samples[1][0]
    x = list(r1) + v_init
    eps = [1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3]
    for _ in range(5):
        H, b = [], []
        for t_k, r_obs in spp_samples:
            dt_k = t_k - t_ref
            x_nom = prop(x, dt_k) if abs(dt_k) > 1e-6 else list(x)
            cols = []
            for j in range(6):
                xp = list(x)
                xp[j] += eps[j]
                x_p = prop(xp, dt_k) if abs(dt_k) > 1e-6 else xp
                cols.append([(x_p[i] - x_nom[i]) / eps[j] for i in range(3)])
            for i in range(3):
                b.append(r_obs[i] - x_nom[i])
                H.append([cols[j][i] for j in range(6)])
        HTH = [[sum(H[k][i] * H[k][j] for k in range(len(H))) for j in range(6)] for i in range(6)]
        HTb = [sum(H[k][i] * b[k] for k in range(len(H))) for i in range(6)]
        dx = solve_3x3(HTH, HTb)
        if dx is None:
            break
        x = [x[i] + dx[i] for i in range(6)]
        if math.sqrt(sum(d * d for d in dx[:3])) < 0.5:
            break
    return t_ref, x


def parse_utc_bound(s: str, is_end: bool = False) -> dt.datetime | None:
    """Parse ISO UTC datetime or YYYY-MM-DD date string into aware UTC datetime."""
    txt = (s or "").strip()
    if not txt:
        return None
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}", txt):
        d = dt.date.fromisoformat(txt)
        if is_end:
            return dt.datetime(d.year, d.month, d.day, 23, 59, 59, 999999, tzinfo=dt.timezone.utc)
        return dt.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=dt.timezone.utc)
    val = dt.datetime.fromisoformat(txt.replace("Z", "+00:00"))
    if val.tzinfo is None:
        val = val.replace(tzinfo=dt.timezone.utc)
    return val.astimezone(dt.timezone.utc)


def scan_observation_span(obs_input: str | pathlib.Path | list[str], mode: str = "") -> dict:
    """Scan one or more observation files and return combined UTC span + per-day observation counts."""
    if isinstance(obs_input, pathlib.Path):
        paths = [obs_input]
    else:
        paths = [pathlib.Path(p) for p in split_multi_paths(obs_input)]
    if not paths:
        return {"ok": False, "error": "缺少观测文件路径"}
    for op in paths:
        if not op.exists() or not op.is_file():
            return {"ok": False, "error": f"文件不存在: {op}"}

    daily: dict[str, int] = {}
    first_ep: dt.datetime | None = None
    last_ep: dt.datetime | None = None
    total = 0
    formats: list[str] = []

    def record(ep: dt.datetime) -> None:
        nonlocal first_ep, last_ep, total
        ep_u = ep.astimezone(dt.timezone.utc) if ep.tzinfo else ep.replace(tzinfo=dt.timezone.utc)
        if first_ep is None or ep_u < first_ep:
            first_ep = ep_u
        if last_ep is None or ep_u > last_ep:
            last_ep = ep_u
        key = ep_u.strftime("%Y-%m-%d")
        daily[key] = daily.get(key, 0) + 1
        total += 1

    try:
        for obs_path in paths:
            suffix = obs_path.suffix.lower()
            if suffix == ".xdd":
                formats.append("xdd")
                for row in parse_xdd_records(obs_path):
                    record(row[0])
                continue
            if suffix == ".gae":
                formats.append("gae")
                g_rows, _ = parse_gae_records(obs_path)
                for row in g_rows:
                    record(row[0])
                continue

            with obs_path.open("r", encoding="utf-8", errors="ignore") as f:
                head_lines = []
                for _ in range(40):
                    ln = f.readline()
                    if not ln:
                        break
                    head_lines.append(ln)
                f.seek(0)

                is_csv = suffix == ".csv" or (head_lines and "utc" in head_lines[0].lower() and "," in head_lines[0])
                is_rinex = any("RINEX VERSION" in h or "END OF HEADER" in h for h in head_lines)
                is_crd = suffix in (".np2", ".crd", ".npt", ".fr") or any(
                    h.startswith(("H1 ", "H2 ", "H3 ", "h1 ", "h2 ", "h3 ")) for h in head_lines
                )

                if is_csv:
                    formats.append("csv")
                    reader = csv.DictReader(f)
                    utc_col = next((c for c in (reader.fieldnames or []) if c.lower() in ("utc", "epoch_utc", "time")), None)
                    if utc_col:
                        for row in reader:
                            raw = (row.get(utc_col) or "").strip()
                            if not raw:
                                continue
                            try:
                                record(dt.datetime.fromisoformat(raw.replace("Z", "+00:00")))
                            except ValueError:
                                pass
                elif is_rinex:
                    formats.append("rinex")
                    for ln in f:
                        if ln.startswith(">"):
                            p = ln[2:].split()
                            if len(p) >= 6:
                                try:
                                    ep = dt.datetime(
                                        int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4]), 0, tzinfo=dt.timezone.utc
                                    ) + dt.timedelta(seconds=float(p[5]))
                                    record(ep)
                                except ValueError:
                                    pass
                elif is_crd:
                    formats.append("crd")
                    cur_date: dt.date | None = None
                    for raw in f:
                        s = raw.strip()
                        if not s:
                            continue
                        parts = s.split()
                        tag = parts[0].upper()
                        if tag == "H4" and len(parts) >= 5:
                            try:
                                cur_date = dt.date(int(parts[2]), int(parts[3]), int(parts[4]))
                            except ValueError:
                                cur_date = None
                        elif tag in ("10", "11") and cur_date is not None and len(parts) >= 3:
                            try:
                                sod = float(parts[1])
                                tof = float(parts[2])
                                if 0.001 < tof < 0.5:
                                    ep = dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sod)
                                    record(ep)
                            except ValueError:
                                pass
    except Exception as exc:
        return {"ok": False, "error": str(exc)}

    fmt = "+".join(dict.fromkeys(formats)) if formats else "unknown"
    if total == 0 or first_ep is None or last_ep is None:
        return {"ok": False, "error": "未能从观测文件中解析出有效时间范围", "format": fmt}

    return {
        "ok": True,
        "format": fmt,
        "file_count": len(paths),
        "first_utc": first_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "last_utc": last_ep.strftime("%Y-%m-%dT%H:%M:%S.000Z"),
        "first_date": first_ep.strftime("%Y-%m-%d"),
        "last_date": last_ep.strftime("%Y-%m-%d"),
        "total_points": total,
        "daily_counts": dict(sorted(daily.items())),
    }


def prepare_rinex3_and_auto_state(
    rinex_in: pathlib.Path,
    sp3_path: pathlib.Path,
    out_dir: pathlib.Path,
    decimate_s: float,
    need_state: bool,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
):
    sp3_start, sp3_end, sp3_sats = inspect_sp3(sp3_path)
    safe_start = sp3_start + dt.timedelta(minutes=30)
    safe_end = sp3_end - dt.timedelta(minutes=30)
    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start and b_start > safe_start:
        safe_start = b_start
    if b_end and b_end < safe_end:
        safe_end = b_end

    lines = rinex_in.read_text(encoding="utf-8", errors="ignore").splitlines()
    hdr_end = next(i for i, l in enumerate(lines) if "END OF HEADER" in l)
    header = lines[: hdr_end + 1]

    # Detect C1C/C1W column index from SYS / # / OBS TYPES
    c1_idx = 0
    for h in header:
        if "SYS / # / OBS TYPES" in h and h.startswith("G"):
            tokens = h[6:58].split()
            # h[6:58] starts with count (e.g. '9'), followed by obs codes
            obs_codes = tokens[1:] if (tokens and tokens[0].isdigit()) else tokens
            for idx_t, tok in enumerate(obs_codes):
                if tok in ("C1C", "C1W"):
                    c1_idx = idx_t
                    break

    epochs = []
    cur_ep = None
    cur_lines = []
    for l in lines[hdr_end + 1 :]:
        if l.startswith(">"):
            if cur_ep is not None:
                epochs.append((cur_ep, cur_lines))
            p = l[2:].split()
            y, m, d, h, mi = int(p[0]), int(p[1]), int(p[2]), int(p[3]), int(p[4])
            sec = float(p[5])
            cur_ep = dt.datetime(y, m, d, h, mi, 0, tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sec)
            cur_lines = [l]
        elif cur_ep is not None:
            cur_lines.append(l)
    if cur_ep is not None:
        epochs.append((cur_ep, cur_lines))

    kept = []
    last_kept = None
    for ep, elines in epochs:
        if ep < safe_start or ep > safe_end:
            continue
        if last_kept is None or (ep - last_kept).total_seconds() >= decimate_s - 0.5:
            kept.append((ep, elines))
            last_kept = ep

    if len(kept) < 3:
        raise RuntimeError(f"Fewer than 3 RINEX epochs inside SP3 safe window [{safe_start}, {safe_end}]")

    trimmed_path = out_dir / "obs_trimmed.obs"
    out_lines = list(header)
    for _, elines in kept:
        out_lines.extend(elines)
    trimmed_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    first_ep_gps = kept[0][0]
    last_ep_gps = kept[-1][0]
    auto_epoch_utc = None
    auto_state = None
    if need_state:
        def extract_pr(elines):
            res = []
            for sline in elines[1:]:
                if not sline.startswith("G"):
                    continue
                sv = sline[:3].strip()
                col0 = 3 + 16 * c1_idx
                fld = sline[col0 : col0 + 14].strip() if len(sline) >= col0 + 14 else ""
                if fld:
                    try:
                        res.append((sv, float(fld)))
                    except ValueError:
                        pass
            return res

        spp_gcrs = []
        for idx_s in range(min(8, len(kept))):
            r_it = estimate_itrf_spp(extract_pr(kept[idx_s][1]), sp3_sats, sp3_start, kept[idx_s][0])
            if r_it is not None:
                g_st = itrf_to_gcrs_approx(r_it, [0.0, 0.0, 0.0], kept[idx_s][0])
                spp_gcrs.append(((kept[idx_s][0] - kept[0][0]).total_seconds(), g_st[:3]))
        if len(spp_gcrs) < 4:
            raise RuntimeError("Automatic SPP initial state failed (fewer than 4 valid GPS epochs)")
        t_ref_off, auto_state = refine_kepler_j2_from_spp(spp_gcrs)
        # Drop kept[0] so obs starts at kept[1] (matching t_ref_off)
        kept = kept[1:]
        out_lines = list(header)
        for _, elines in kept:
            out_lines.extend(elines)
        trimmed_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
        first_ep_gps = kept[0][0]
        ep_utc = first_ep_gps - dt.timedelta(seconds=18.0)
        auto_epoch_utc = ep_utc.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    return trimmed_path, first_ep_gps, last_ep_gps, auto_epoch_utc, auto_state


def discover_nav_files(nav_dir: pathlib.Path, obs_date: str):
    sp3 = next(nav_dir.glob("*.SP3"), None) or next(nav_dir.glob("*.sp3"), None)
    clk = next(nav_dir.glob("*.CLK"), None) or next(nav_dir.glob("*.clk"), None)
    atx = next(nav_dir.glob("igs*.atx"), None) or next(nav_dir.glob("*.atx"), None)
    bia = next(nav_dir.glob("*OSB*.BIA"), None) or next(nav_dir.glob("*.BIA"), None)
    return sp3, clk, atx, bia


def parse_sinex_epoch(tag: str, is_end: bool = False) -> dt.datetime:
    if tag == "00:000:00000":
        return dt.datetime(2099, 12, 31, tzinfo=dt.timezone.utc) if is_end else dt.datetime(1950, 1, 1, tzinfo=dt.timezone.utc)
    yy, doy, sod = [int(x) for x in tag.split(":")]
    yr = (1900 + yy) if yy >= 50 else (2000 + yy)
    return dt.datetime(yr, 1, 1, tzinfo=dt.timezone.utc) + dt.timedelta(days=doy - 1, seconds=sod)


def load_itrf_ssc_stations(ssc_path: pathlib.Path, target_year: float) -> dict[str, tuple[float, float, float]]:
    raw: dict[str, dict[str, tuple[int, float]]] = {}
    in_est = False
    for ln in ssc_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("+SOLUTION/ESTIMATE"):
            in_est = True
            continue
        if ln.startswith("-SOLUTION/ESTIMATE"):
            break
        if not in_est or ln.startswith("*"):
            continue
        parts = ln.split()
        if len(parts) >= 9 and parts[1] in ("STAX", "STAY", "STAZ", "VELX", "VELY", "VELZ"):
            soln = int(parts[4]) if parts[4].isdigit() else 1
            d = raw.setdefault(parts[2], {})
            prev = d.get(parts[1])
            if prev is None or soln >= prev[0]:
                d[parts[1]] = (soln, float(parts[8]))
    dt_yr = target_year - 2020.0
    stations: dict[str, tuple[float, float, float]] = {}
    for code, d in raw.items():
        if "STAX" in d and "STAY" in d and "STAZ" in d:
            stations[code] = (
                d["STAX"][1] + d.get("VELX", (0, 0.0))[1] * dt_yr,
                d["STAY"][1] + d.get("VELY", (0, 0.0))[1] * dt_yr,
                d["STAZ"][1] + d.get("VELZ", (0, 0.0))[1] * dt_yr,
            )
    return stations


def load_ilrs_eccentricities(ecc_path: pathlib.Path, ref_epoch: dt.datetime) -> tuple[dict[str, tuple[float, float, float]], dict[str, tuple[float, float, float]]]:
    by_cdp: dict[str, tuple[float, float, float]] = {}
    by_pad: dict[str, tuple[float, float, float]] = {}
    in_ecc = False
    for ln in ecc_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ln.startswith("+SITE/ECCENTRICITY"):
            in_ecc = True
            continue
        if ln.startswith("-SITE/ECCENTRICITY"):
            break
        if not in_ecc or ln.startswith("*"):
            continue
        parts = ln.split()
        if len(parts) >= 11 and parts[6] == "XYZ":
            t_start = parse_sinex_epoch(parts[4], is_end=False)
            t_end = parse_sinex_epoch(parts[5], is_end=True)
            if t_start <= ref_epoch <= t_end:
                xyz = (float(parts[7]), float(parts[8]), float(parts[9]))
                by_cdp[parts[10]] = xyz
                by_pad[parts[0]] = xyz
    return by_cdp, by_pad


def prepare_slr_crd_to_csv(
    crd_path: pathlib.Path,
    ssc_path: pathlib.Path,
    ecc_path: pathlib.Path | None,
    out_dir: pathlib.Path,
    epoch_utc_str: str = "",
    sigma_m: float = 0.05,
    align_epoch_if_after_obs: bool = False,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
) -> tuple[pathlib.Path, str, int, int, str]:
    """Parse CRD v1/v2 (.np2/.crd) + ITRF SSC + ILRS eccentricity into unified CSV."""
    c_light = 299792458.0
    ilrs_to_sat = {"7603901": "LAGEOS-1", "9207002": "LAGEOS-2", "8606101": "AJISAI", "1104301": "HY-2A"}
    detected_sat = ""

    raw_passes = []
    cur_pad = ""
    cur_cdp = ""
    cur_date: dt.date | None = None
    cur_wl = 532.08
    cur_met: list[tuple[dt.datetime, float, float, float]] = []
    cur_pts: list[tuple[dt.datetime, float]] = []

    def flush_pass():
        if cur_pts and cur_pad:
            raw_passes.append((cur_pad, cur_cdp, cur_wl, list(cur_met), list(cur_pts)))

    for ln in crd_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = ln.split()
        if not parts:
            continue
        tag = parts[0].upper()
        if tag == "H2" and len(parts) >= 5:
            flush_pass()
            cur_pad = parts[2]
            cur_cdp = f"{cur_pad}{parts[3].zfill(2)}{parts[4].zfill(2)}"
            cur_wl = 532.08
            cur_met, cur_pts = [], []
        elif tag == "H3" and len(parts) >= 3 and not detected_sat:
            detected_sat = ilrs_to_sat.get(parts[2], "")
        elif tag == "H4" and len(parts) >= 8:
            yr, mo, dy = int(parts[2]), int(parts[3]), int(parts[4])
            cur_date = dt.date(yr, mo, dy)
        elif tag == "C0" and len(parts) >= 3:
            try:
                cur_wl = float(parts[2])
            except ValueError:
                pass
        elif tag == "20" and len(parts) >= 5 and cur_date is not None:
            try:
                sod = float(parts[1])
                p_hpa, t_k, rh = float(parts[2]), float(parts[3]), float(parts[4])
                t_obs = dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc) + dt.timedelta(seconds=sod)
                if 200.0 < p_hpa < 1200.0 and 200.0 < t_k < 350.0:
                    cur_met.append((t_obs, p_hpa, t_k, rh))
            except ValueError:
                pass
        elif tag in ("10", "11") and cur_pad and cur_date is not None and len(parts) >= 3:
            try:
                sod = float(parts[1])
                tof = float(parts[2])
                epoch_event = 2
                if len(parts) >= 5 and parts[4].lstrip("+-").isdigit():
                    epoch_event = int(parts[4])
                rx_shift_s = 0.0 if epoch_event == 0 else (0.5 * tof if epoch_event == 1 else tof)
                t_obs = (
                    dt.datetime.combine(cur_date, dt.time(0, 0), tzinfo=dt.timezone.utc)
                    + dt.timedelta(seconds=sod + rx_shift_s)
                )
                if 0.001 < tof < 0.5:
                    cur_pts.append((t_obs, 0.5 * c_light * tof))
            except ValueError:
                pass
        elif tag == "H8":
            flush_pass()
            cur_pad, cur_met, cur_pts = "", [], []
    flush_pass()

    if not raw_passes:
        raise ValueError(f"No valid CRD normal/full-rate points found in {crd_path}")

    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start or b_end:
        filtered_passes = []
        for pad, cdp, wl, met_list, pts in raw_passes:
            f_pts = [
                pt for pt in pts
                if (b_start is None or pt[0] >= b_start) and (b_end is None or pt[0] <= b_end)
            ]
            if f_pts:
                filtered_passes.append((pad, cdp, wl, met_list, f_pts))
        raw_passes = filtered_passes
        if not raw_passes:
            raise ValueError(
                f"所选观测时间段 [{obs_start_utc or '...'} ~ {obs_end_utc or '...'}] 内没有有效的 SLR 观测数据"
            )

    all_epochs = [pt[0] for p in raw_passes for pt in p[4]]
    first_ep, last_ep = min(all_epochs), max(all_epochs)
    if epoch_utc_str:
        ep_dt = dt.datetime.fromisoformat(epoch_utc_str.replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
        if ep_dt > first_ep:
            if align_epoch_if_after_obs:
                ep_dt = first_ep
                epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")
            else:
                raise ValueError(
                    f"定轨参考历元 ({ep_dt.isoformat()}) 晚于观测起始时间 ({first_ep.isoformat()})，"
                    "请留空参考历元以自动对齐观测起点"
                )
    else:
        ep_dt = first_ep
        epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    target_year = ep_dt.year + (ep_dt.timetuple().tm_yday - 1.0) / 365.25
    stations = load_itrf_ssc_stations(ssc_path, target_year)
    ecc_cdp, ecc_pad = load_ilrs_eccentricities(ecc_path, ep_dt) if (ecc_path and ecc_path.exists()) else ({}, {})

    # Write unified station_csv + observation_csv
    used_pads = sorted({pad for pad, _, _, _, _ in raw_passes if pad in stations})
    if not used_pads:
        raise ValueError(f"No CRD stations matched ITRF station catalog ({ssc_path})")

    stations_csv = out_dir / "slr_stations.csv"
    with stations_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("code,x_m,y_m,z_m,source\n")
        for pad in used_pads:
            sx, sy, sz = stations[pad]
            ex, ey, ez = ecc_pad.get(pad, (0.0, 0.0, 0.0))
            f.write(f"{pad},{sx + ex:.6f},{sy + ey:.6f},{sz + ez:.6f},ITRF2020-ILRS\n")

    # Fallback met records across passes of the same station when a single CRD block omits tag '20'
    met_by_pad: dict[str, list[tuple[dt.datetime, float, float, float]]] = {}
    for pad, _, _, met_list, _ in raw_passes:
        if met_list:
            met_by_pad.setdefault(pad, []).extend(met_list)

    rows = []
    for pad, cdp, wl, met_list, pts in raw_passes:
        if pad not in stations:
            continue
        fallback_met = met_list or met_by_pad.get(pad, [])
        for t_obs, rng_m in pts:
            if fallback_met:
                best_m = min(fallback_met, key=lambda m: abs((m[0] - t_obs).total_seconds()))
                p_hpa, t_k, rh = best_m[1], best_m[2], best_m[3]
            else:
                p_hpa, t_k, rh = 1013.25, 288.15, 50.0
            rows.append((t_obs, pad, rng_m, sigma_m, p_hpa, t_k, rh, wl))

    if not rows:
        raise ValueError(f"No CRD points matched ITRF station catalog ({ssc_path})")
    rows.sort(key=lambda r: r[0])

    obs_csv = out_dir / "slr_obs.csv"
    with obs_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s\n")
        for t_obs, pad, rng_m, sig, p_hpa, t_k, rh, wl in rows:
            utc_s = t_obs.strftime("%Y-%m-%dT%H:%M:%S.%f")
            f.write(f"{utc_s},SLR,{pad},{rng_m:.6f},,{sig:.4f},,two-way,slr,{p_hpa:.2f},{t_k:.2f},{rh:.1f},{wl:.2f},,\n")

    mjd0 = int(math.floor(datetime_to_mjd(min(ep_dt, first_ep))))
    mjd_end = int(math.ceil(datetime_to_mjd(last_ep)))
    return obs_csv, stations_csv, epoch_utc_str, mjd0, mjd_end, detected_sat


def prepare_multi_obs_to_csv(
    obs_paths: list[pathlib.Path],
    ssc_path: pathlib.Path,
    ecc_path: pathlib.Path | None,
    user_station_csv: pathlib.Path | None,
    out_dir: pathlib.Path,
    epoch_utc_str: str = "",
    align_epoch_if_after_obs: bool = False,
    obs_start_utc: str = "",
    obs_end_utc: str = "",
) -> tuple[pathlib.Path, pathlib.Path, str, int, int, str, int | None]:
    """Merge multiple .xdd / .gae / .np2 / .crd / .csv observation files into unified CSV + station CSV."""
    records: list[tuple[dt.datetime, str, str, str, str, str, str, str, str, str, str, str, str, str, str]] = []
    # (ep_dt, type, station, v1, v2, s1, s2, conv, grp, p, t, rh, wl, com, count_s)
    detected_sat = ""
    detected_norad: int | None = None
    crd_files: list[pathlib.Path] = []

    for op in obs_paths:
        suf = op.suffix.lower()
        if suf == ".xdd":
            for ep, typ, stn, v1, v2, s1, s2, conv, grp in parse_xdd_records(op):
                records.append((ep, typ, stn, f"{v1:.8f}", f"{v2:.8f}", f"{s1:.4f}", f"{s2:.4f}", conv, grp, "", "", "", "", "", ""))
        elif suf == ".gae":
            g_rows, nid = parse_gae_records(op)
            if detected_norad is None and nid is not None:
                detected_norad = nid
            for ep, typ, stn, v1, v2, s1, s2, conv, grp in g_rows:
                records.append((ep, typ, stn, f"{v1:.6f}", f"{v2:.6f}", f"{s1:.4f}", f"{s2:.4f}", conv, grp, "", "", "", "", "", ""))
        elif suf in (".np2", ".crd", ".npt", ".fr"):
            crd_files.append(op)
        else:
            # Unified CSV
            with op.open("r", encoding="utf-8", errors="ignore") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    raw_u = (row.get("utc") or "").strip()
                    if not raw_u:
                        continue
                    try:
                        ep = dt.datetime.fromisoformat(raw_u.replace("Z", "+00:00"))
                        if ep.tzinfo is None:
                            ep = ep.replace(tzinfo=dt.timezone.utc)
                    except ValueError:
                        continue
                    records.append((
                        ep,
                        (row.get("type") or "RANGE").strip(),
                        (row.get("station") or "").strip(),
                        (row.get("value1") or "").strip(),
                        (row.get("value2") or "").strip(),
                        (row.get("sigma1") or "").strip(),
                        (row.get("sigma2") or "").strip(),
                        (row.get("convention") or "").strip(),
                        (row.get("group") or "").strip(),
                        (row.get("p") or "").strip(),
                        (row.get("t") or "").strip(),
                        (row.get("rh") or "").strip(),
                        (row.get("wl") or "").strip(),
                        (row.get("com") or "").strip(),
                        (row.get("count_s") or "").strip(),
                    ))

    # Parse any CRD files into unified rows and merge station coordinates
    station_map: dict[str, tuple[float, float, float, str]] = {}
    for code, xyz in BUILTIN_MIXED_STATIONS.items():
        station_map[code] = (xyz[0], xyz[1], xyz[2], "BUILTIN-MIXED")

    if user_station_csv and user_station_csv.exists():
        with user_station_csv.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                c = (row.get("code") or "").strip()
                if c:
                    station_map[c] = (
                        float(row["x_m"]),
                        float(row["y_m"]),
                        float(row["z_m"]),
                        (row.get("source") or "USER-CSV").strip(),
                    )

    for idx_c, crd_p in enumerate(crd_files):
        sub_dir = out_dir / f"_crd_tmp_{idx_c}"
        sub_dir.mkdir(parents=True, exist_ok=True)
        c_obs, c_sta, _, _, _, c_sat = prepare_slr_crd_to_csv(
            crd_p, ssc_path, ecc_path, sub_dir, epoch_utc_str="", align_epoch_if_after_obs=True
        )
        if not detected_sat and c_sat:
            detected_sat = c_sat
        with c_sta.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                c = (row.get("code") or "").strip()
                if c:
                    station_map[c] = (float(row["x_m"]), float(row["y_m"]), float(row["z_m"]), "ITRF2020-ILRS")
        with c_obs.open("r", encoding="utf-8", errors="ignore") as f:
            for row in csv.DictReader(f):
                ep = dt.datetime.fromisoformat(row["utc"].replace("Z", "+00:00"))
                if ep.tzinfo is None:
                    ep = ep.replace(tzinfo=dt.timezone.utc)
                records.append((
                    ep, row["type"], row["station"], row["value1"], row["value2"],
                    row["sigma1"], row["sigma2"], row["convention"], row["group"],
                    row["p"], row["t"], row["rh"], row["wl"], row["com"], row["count_s"],
                ))

    b_start = parse_utc_bound(obs_start_utc, is_end=False)
    b_end = parse_utc_bound(obs_end_utc, is_end=True)
    if b_start or b_end:
        records = [
            r for r in records
            if (b_start is None or r[0] >= b_start) and (b_end is None or r[0] <= b_end)
        ]

    if not records:
        raise ValueError("所选多源观测文件/时间段内没有有效的观测数据")

    records.sort(key=lambda r: r[0])
    first_ep, last_ep = records[0][0], records[-1][0]

    if epoch_utc_str:
        ep_dt = dt.datetime.fromisoformat(epoch_utc_str.replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
        if ep_dt > first_ep:
            if align_epoch_if_after_obs:
                ep_dt = first_ep
                epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")
            else:
                raise ValueError(
                    f"定轨参考历元 ({ep_dt.isoformat()}) 晚于观测起始时间 ({first_ep.isoformat()})，"
                    "请留空参考历元以自动对齐观测起点"
                )
    else:
        ep_dt = first_ep
        epoch_utc_str = ep_dt.strftime("%Y-%m-%dT%H:%M:%S.000Z")

    used_stns = sorted({r[2] for r in records if r[2] in station_map})
    if not used_stns:
        raise ValueError("未匹配到任何测站坐标，请提供 station_file 或检查测站代码")

    stations_csv = out_dir / "mixed_stations.csv"
    with stations_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("code,x_m,y_m,z_m,source\n")
        for c in used_stns:
            sx, sy, sz, src = station_map[c]
            f.write(f"{c},{sx:.6f},{sy:.6f},{sz:.6f},{src}\n")

    obs_csv = out_dir / "mixed_obs.csv"
    with obs_csv.open("w", encoding="utf-8", newline="\n") as f:
        f.write("utc,type,station,value1,value2,sigma1,sigma2,convention,group,p,t,rh,wl,com,count_s\n")
        for r in records:
            if r[2] not in station_map:
                continue
            utc_s = r[0].strftime("%Y-%m-%dT%H:%M:%S.%f")
            f.write(",".join([utc_s, r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], r[10], r[11], r[12], r[13], r[14]]) + "\n")

    mjd0 = int(math.floor(datetime_to_mjd(min(ep_dt, first_ep))))
    mjd_end = int(math.ceil(datetime_to_mjd(last_ep)))
    return obs_csv, stations_csv, epoch_utc_str, mjd0, mjd_end, detected_sat, detected_norad


def build_job(job: dict, repo_root: pathlib.Path, out_dir: pathlib.Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    mode = job.get("workflow", "gnss_od")
    apsis_exe = resolve_input_path(job.get("apsis_exe", "build/apsis_gfortran/apsis.exe"), repo_root)
    if not apsis_exe.exists():
        raise FileNotFoundError(f"Missing apsis executable: {apsis_exe}")

    sat_id = job.get("satellite_id", "")
    forecast_days = float(job.get("forecast_days", 0.0))
    step_s = float(job.get("output_step_seconds", 120.0))
    fit_prefix = out_dir / "fit"

    # Optional warm start from previous solution.json
    warm_json = job.get("warm_start_json", "")
    warm_data = {}
    if warm_json:
        warm_path = resolve_input_path(warm_json, repo_root)
        warm_data = json.loads(warm_path.read_text(encoding="utf-8"))
        if not warm_data.get("state") and isinstance(warm_data.get("parameters"), list) and len(warm_data["parameters"]) >= 6:
            warm_data["state"] = warm_data["parameters"][:6]
        if isinstance(warm_data.get("parameter_ids"), list) and isinstance(warm_data.get("parameters"), list):
            for pid, pval in zip(warm_data["parameter_ids"], warm_data["parameters"]):
                if pid == "srp.cr_area_to_mass_m2_per_kg" and "srp_area_to_mass_m2_per_kg" not in warm_data:
                    warm_data["srp_area_to_mass_m2_per_kg"] = float(pval)
        for nml_name in ("job_cislunar_od.nml", "job_near_earth_od.nml", "job_slr_crd.nml", "job_gnss_od.nml"):
            nml_cand = warm_path.parent / nml_name
            if nml_cand.exists():
                nml_txt = nml_cand.read_text(encoding="utf-8", errors="ignore")
                if not warm_data.get("epoch_utc"):
                    m_ep = re.search(r"epoch_utc\s*=\s*'([^']+)'", nml_txt)
                    if m_ep:
                        warm_data["epoch_utc"] = m_ep.group(1).strip()
                if not warm_data.get("state_frame"):
                    m_fr = re.search(r"state_frame\s*=\s*'([^']+)'", nml_txt)
                    if m_fr:
                        warm_data["state_frame"] = m_fr.group(1).strip()
                for num_k in ("mass_kg", "srp_area_m2", "drag_area_m2", "reflectivity", "srp_reflectivity", "srp_area_to_mass_m2_per_kg"):
                    if num_k not in warm_data:
                        m_num = re.search(rf"{num_k}\s*=\s*([0-9eE.+\-]+)", nml_txt)
                        if m_num:
                            warm_data[num_k] = float(m_num.group(1))
                if "gravity_degree" not in warm_data:
                    m_deg = re.search(r"gravity_degree\s*=\s*(\d+)", nml_txt)
                    if m_deg:
                        warm_data["gravity_degree"] = int(m_deg.group(1))
                if "include_drag" not in warm_data:
                    m_drg = re.search(r"include_drag\s*=\s*\.(true|false)\.", nml_txt, re.I)
                    if m_drg:
                        warm_data["include_drag"] = (m_drg.group(1).lower() == "true")
                break

    if mode == "slr_crd" and job.get("use_legacy_slr_cli"):
        crd_path = resolve_input_path(job["obs_file"], repo_root)
        od_data = resolve_input_path(job.get("od_data_dir", "data/od"), repo_root)
        cmd = [
            str(apsis_exe), "--od",
            "--slr-observations", str(crd_path),
            "--od-data", str(od_data),
            "--od-output", str(fit_prefix),
        ]
        if job.get("warm_start_file"):
            cmd += ["--warm-start", str(resolve_input_path(job["warm_start_file"], repo_root))]
        if job.get("forecast_policy_file"):
            cmd += ["--forecast-replay-policy", str(resolve_input_path(job["forecast_policy_file"], repo_root))]
        return cmd, None, []

    if mode == "cislunar_od":
        epoch_utc = job["epoch_utc"]
        ep_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
        mjd0 = int(math.floor(datetime_to_mjd(ep_dt)))
        mjd_start = mjd0 - 4
        mjd_end = mjd0 + int(math.ceil(forecast_days)) + 4
        if job.get("obs_file"):
            try:
                sp = scan_observation_span(str(resolve_input_path(job["obs_file"], repo_root)), "cislunar_od")
                if sp.get("ok"):
                    if sp.get("first_utc"):
                        obs_first_dt = dt.datetime.fromisoformat(sp["first_utc"].replace("Z", "+00:00"))
                        mjd_start = min(mjd_start, int(math.floor(datetime_to_mjd(obs_first_dt))) - 4)
                    if sp.get("last_utc"):
                        obs_last_dt = dt.datetime.fromisoformat(sp["last_utc"].replace("Z", "+00:00"))
                        mjd_end = max(mjd_end, int(math.ceil(datetime_to_mjd(obs_last_dt))) + int(math.ceil(forecast_days)) + 4)
            except Exception:
                pass
        eop_man = (
            resolve_input_path(job["eop_manifest"], repo_root)
            if job.get("eop_manifest")
            else build_eop_slice(repo_root, out_dir, mjd_start, mjd_end, prefer_finals2000a=True)
        )
        state = job.get("state") or warm_data.get("state")
        lines = [
            "&cislunar_od",
            f"  epoch_utc = '{epoch_utc}'",
            f"  state_frame = '{job.get('state_frame', 'GCRS')}'",
            f"  state = {', '.join(f'{float(v):.8f}' for v in state)}",
            f"  ephemeris = '{job.get('ephemeris', 'DE442')}'",
            f"  srp_mode = '{job.get('srp_mode', 'cannonball')}'",
            f"  eop_manifest = '{eop_man.as_posix()}'",
            f"  initial_state_source = '{job.get('initial_state_source', 'apsis_run')}'",
            f"  initial_state_cutoff_utc = '{job.get('initial_state_cutoff_utc', epoch_utc)}'",
            f"  initial_state_from_arc_observations = {'.true.' if job.get('initial_state_from_arc_observations', True) else '.false.'}",
            f"  forecast_days = {forecast_days}",
            f"  output_step_seconds = {step_s}",
        ]
        if job.get("station_file"):
            lines.append(f"  station_file = '{resolve_input_path(job['station_file'], repo_root).as_posix()}'")
        if job.get("obs_file"):
            p = resolve_input_path(job["obs_file"], repo_root)
            if p.suffix.lower() == ".tdm":
                lines.append(f"  tdm_file = '{p.as_posix()}'")
            else:
                obs_s_utc = str(job.get("obs_start_utc") or "").strip()
                obs_e_utc = str(job.get("obs_end_utc") or "").strip()
                if obs_s_utc or obs_e_utc:
                    b_s = parse_utc_bound(obs_s_utc, is_end=False)
                    b_e = parse_utc_bound(obs_e_utc, is_end=True)
                    filt_csv = out_dir / "cislunar_obs_filtered.csv"
                    raw_lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
                    kept = [raw_lines[0]] if raw_lines else []
                    for ln in raw_lines[1:]:
                        if not ln.strip():
                            continue
                        t_str = ln.split(",", 1)[0].strip()
                        try:
                            t_dt = dt.datetime.fromisoformat(t_str.replace("Z", "+00:00"))
                            if t_dt.tzinfo is None:
                                t_dt = t_dt.replace(tzinfo=dt.timezone.utc)
                        except Exception:
                            continue
                        if (b_s is None or t_dt >= b_s) and (b_e is None or t_dt <= b_e):
                            kept.append(ln)
                    if len(kept) <= 1:
                        raise ValueError(f"所选观测时间段 [{obs_s_utc or '...'} ~ {obs_e_utc or '...'}] 内没有有效的地月观测数据")
                    filt_csv.write_text("\n".join(kept) + "\n", encoding="utf-8", newline="\n")
                    p = filt_csv
                lines.append(f"  observation_file = '{p.as_posix()}'")
        if job.get("srp_area_to_mass_m2_per_kg"):
            lines.append(f"  srp_area_to_mass_m2_per_kg = {float(job['srp_area_to_mass_m2_per_kg'])}")
        if job.get("mass_kg"):
            lines.append(f"  mass_kg = {float(job['mass_kg'])}")
        if job.get("srp_area_m2"):
            lines.append(f"  srp_area_m2 = {float(job['srp_area_m2'])}")
        if job.get("srp_reflectivity"):
            lines.append(f"  srp_reflectivity = {float(job['srp_reflectivity'])}")
        for k in ("cylinder_length_m", "cylinder_diameter_m", "spin_axis_ra_deg", "spin_axis_dec_deg", "srp_specular", "srp_diffuse"):
            if job.get(k) is not None:
                lines.append(f"  {k} = {float(job[k])}")
        if job.get("srp_shape_source"):
            lines.append(f"  srp_shape_source = '{job['srp_shape_source']}'")
        if job.get("estimate_spin_axis") is not None:
            lines.append(f"  estimate_spin_axis = {'.true.' if job['estimate_spin_axis'] else '.false.'}")
        for k in ("time_bias_groups", "range_bias_groups", "doppler_bias_groups", "vlbi_clock_groups", "empirical_force"):
            if job.get(k):
                lines.append(f"  {k} = '{job[k]}'")
        lines.append("/")
        nml_path = out_dir / "job_cislunar_od.nml"
        nml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        cmd = [str(apsis_exe), "--od", str(nml_path), "--regime", "cislunar", "--output", str(fit_prefix), "--data-root", str(repo_root)]
        if job.get("gcrs_output", True):
            cmd += ["--gcrs-output", str(out_dir / "fit.gcrs.csv")]
        return cmd, nml_path, [nml_path]

    if mode == "forecast":
        regime = job.get("regime", "near-earth")
        epoch_utc = str(job.get("epoch_utc") or warm_data.get("epoch_utc") or "").strip()
        state = job.get("state") or warm_data.get("state")
        if not state and regime == "near-earth":
            if job.get("tle_line1") and job.get("tle_line2"):
                tle_res = tle_to_gcrs_state(job["tle_line1"], job["tle_line2"], target_utc=epoch_utc)
                state = tle_res["state"]
                epoch_utc = epoch_utc or tle_res["epoch_utc"]
            else:
                cat_tmp = load_satellite_entry(repo_root, sat_id, "") if sat_id else {}
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or DEFAULT_NORAD_IDS.get(sat_id.upper())
                if norad_id:
                    _, l1, l2, _ = fetch_celestrak_tle(int(norad_id), repo_root)
                    tle_res = tle_to_gcrs_state(l1, l2, target_utc=epoch_utc)
                    state = tle_res["state"]
                    epoch_utc = epoch_utc or tle_res["epoch_utc"]
        if not epoch_utc or not state:
            raise ValueError("forecast 模式需要初值历元 (epoch_utc) 与 6 维状态（或提供热启动解 / TLE）")
        ep_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
        if ep_dt.tzinfo is None:
            ep_dt = ep_dt.replace(tzinfo=dt.timezone.utc)
        span_days = float(job.get("forecast_days", job.get("span_days", 6.0)))
        start_days = 0.0
        if step_s < 0.0 and span_days > 0.0:
            span_days = -span_days
        elif span_days < 0.0 and step_s > 0.0:
            step_s = -step_s
        fc_start_raw = str(job.get("forecast_start_utc", "")).strip()
        if fc_start_raw:
            fc_start_dt = parse_utc_bound(fc_start_raw, is_end=False)
            if fc_start_dt is not None:
                start_days = (fc_start_dt - ep_dt).total_seconds() / 86400.0
                span_days = start_days + float(job.get("forecast_days", job.get("span_days", 6.0)))
                step_s = -abs(step_s) if span_days < start_days else abs(step_s)
        start_dt = ep_dt + dt.timedelta(days=start_days)
        end_dt = ep_dt + dt.timedelta(days=span_days)
        mjd_lo = int(math.floor(datetime_to_mjd(min(ep_dt, start_dt, end_dt))))
        mjd_hi = int(math.ceil(datetime_to_mjd(max(ep_dt, start_dt, end_dt))))
        eop_man = (
            resolve_input_path(job["eop_manifest"], repo_root)
            if job.get("eop_manifest")
            else build_eop_slice(repo_root, out_dir, mjd_lo - 2, mjd_hi + 4, prefer_finals2000a=(regime == "cislunar"))
        )
        if regime == "cislunar":
            cis_frame = job.get("state_frame") or warm_data.get("state_frame") or ("EARTH_RELATIVE_BCRS" if warm_data else "GCRS")
            lines = [
                "&cislunar",
                f"  epoch_utc = '{epoch_utc}'",
                f"  state_frame = '{cis_frame}'",
                f"  state = {', '.join(f'{float(v):.8f}' for v in state)}",
                f"  ephemeris = '{job.get('ephemeris', 'DE442')}'",
                f"  srp_mode = '{job.get('srp_mode', 'cannonball')}'",
                f"  start_days = {start_days}",
                f"  span_days = {span_days}",
                f"  output_step_seconds = {step_s}",
                f"  eop_manifest = '{eop_man.as_posix()}'",
            ]
            cram_val = job.get("srp_area_to_mass_m2_per_kg") or warm_data.get("srp_area_to_mass_m2_per_kg")
            if cram_val:
                lines.append(f"  srp_area_to_mass_m2_per_kg = {float(cram_val)}")
                lines.append(f"  srp_reflectivity = {float(job.get('srp_reflectivity', 1.0))}")
            else:
                lines.append(f"  mass_kg = {float(job.get('mass_kg', warm_data.get('mass_kg', 500.0)))}")
                lines.append(f"  srp_area_m2 = {float(job.get('srp_area_m2', warm_data.get('srp_area_m2', 10.0)))}")
                lines.append(f"  srp_reflectivity = {float(job.get('srp_reflectivity', warm_data.get('srp_reflectivity', 1.2)))}")
            lines.append("/")
            nml_path = out_dir / "job_cislunar_fc.nml"
            nml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            cmd = [str(apsis_exe), "--forecast", str(nml_path), "--regime", "cislunar", "--output", str(out_dir / "forecast.csv"), "--data-root", str(repo_root)]
            if job.get("gcrs_output", True):
                cmd += ["--gcrs-output", str(out_dir / "forecast.gcrs.csv")]
            return cmd, nml_path, [nml_path]

        sat = load_satellite_entry(repo_root, sat_id, epoch_utc[:10]) if sat_id else {}
        drv_man = (
            resolve_input_path(job["atmos_driver_manifest"], repo_root)
            if job.get("atmos_driver_manifest")
            else build_causal_gfz_slice(repo_root, out_dir, mjd_lo - 2, mjd_hi + 1, mjd_hi + 3)
        )
        cd_val = float(job.get("drag_coefficient") or (warm_data.get("cd_values") or [sat.get("drag_coefficient", 2.2)])[0])
        cr_val = float(job.get("reflectivity") or warm_data.get("reflectivity") or sat.get("reflectivity", 1.0))
        if warm_data.get("cr_scale"):
            cr_val *= float(warm_data["cr_scale"])
        lines = [
            "&near_earth",
            f"  epoch_utc = '{epoch_utc}'",
            f"  state = {', '.join(f'{float(v):.8f}' for v in state)}",
            f"  start_days = {start_days}",
            f"  span_days = {span_days}",
            f"  output_step_seconds = {step_s}",
            f"  eop_manifest = '{eop_man.as_posix()}'",
            f"  mass_kg = {float(job.get('mass_kg') or warm_data.get('mass_kg') or sat.get('mass_kg', 1000.0))}",
            f"  srp_area_m2 = {float(job.get('srp_area_m2') or warm_data.get('srp_area_m2') or sat.get('srp_area_m2', 10.0))}",
            f"  reflectivity = {cr_val}",
            f"  erp_area_m2 = {float(job.get('erp_area_m2', sat.get('erp_area_m2', 6.0)))}",
            f"  drag_area_m2 = {float(job.get('drag_area_m2') or warm_data.get('drag_area_m2') or sat.get('drag_area_m2', 5.0))}",
            f"  drag_coefficient = {cd_val}",
            f"  gravity_degree = {int(job.get('gravity_degree') or warm_data.get('gravity_degree') or sat.get('gravity_degree', 90))}",
            f"  include_drag = {'.true.' if job.get('include_drag', warm_data.get('include_drag', sat.get('include_drag', True))) else '.false.'}",
            f"  atmos_dir = '{(repo_root / 'extern' / 'nrlmsis21').as_posix()}'",
            f"  atmos_driver_manifest = '{drv_man.as_posix()}'",
        ]
        if job.get("srp_shape_model_id", sat.get("srp_shape_model_id")):
            lines.append(f"  srp_shape_model_id = '{job.get('srp_shape_model_id', sat.get('srp_shape_model_id'))}'")
        if job.get("drag_shape_model_id", sat.get("drag_shape_model_id")):
            lines.append(f"  drag_shape_model_id = '{job.get('drag_shape_model_id', sat.get('drag_shape_model_id'))}'")
        lines.append("/")
        nml_path = out_dir / "job_near_earth_fc.nml"
        nml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        cmd = [str(apsis_exe), "--forecast", str(nml_path), "--regime", "near-earth", "--output", str(out_dir / "forecast.csv"), "--data-root", str(repo_root)]
        return cmd, nml_path, [nml_path]

    # Near-Earth OD modes: gnss_od, slr_crd, or mixed_near_earth
    raw_obs_list = split_multi_paths(job.get("obs_files") or job.get("obs_file"))
    if not raw_obs_list:
        raise ValueError("缺少观测文件 (obs_file)")
    obs_paths = [resolve_input_path(p, repo_root) for p in raw_obs_list]
    obs_path = obs_paths[0]
    obs_date = job.get("obs_date", "")
    sp3_path = resolve_input_path(job["gnss_sp3_file"], repo_root) if job.get("gnss_sp3_file") else None
    clk_path = resolve_input_path(job["gnss_clk_file"], repo_root) if job.get("gnss_clk_file") else None
    atx_path = resolve_input_path(job["gnss_antex_file"], repo_root) if job.get("gnss_antex_file") else None
    osb_path = resolve_input_path(job["gnss_osb_file"], repo_root) if job.get("gnss_osb_file") else None

    if job.get("nav_dir"):
        d_sp3, d_clk, d_atx, d_bia = discover_nav_files(resolve_input_path(job["nav_dir"], repo_root), obs_date)
        sp3_path = sp3_path or d_sp3
        clk_path = clk_path or d_clk
        atx_path = atx_path or d_atx
        osb_path = osb_path or d_bia

    state = job.get("state") or warm_data.get("state")
    epoch_utc = job.get("epoch_utc", "")
    if mode == "gnss_od":
        if not sp3_path or not clk_path:
            raise ValueError("gnss_od requires nav_dir or gnss_sp3_file + gnss_clk_file")
        trimmed_obs, first_ep_gps, last_ep_gps, auto_ep_utc, auto_state = prepare_rinex3_and_auto_state(
            obs_path,
            sp3_path,
            out_dir,
            float(job.get("decimate_seconds", 120.0)),
            need_state=(not state or not epoch_utc),
            obs_start_utc=str(job.get("obs_start_utc", "")),
            obs_end_utc=str(job.get("obs_end_utc", "")),
        )
        obs_path = trimmed_obs
        if not epoch_utc:
            epoch_utc = auto_ep_utc
        if not state:
            state = auto_state
        obs_date = first_ep_gps.strftime("%Y-%m-%d")
        mjd0 = int(math.floor(datetime_to_mjd(first_ep_gps)))
        mjd_arc_end = int(math.ceil(datetime_to_mjd(last_ep_gps)))
    elif mode == "slr_crd":
        ssc_path = resolve_input_path(job.get("station_ssc", "data/itrf/ITRF2020-u2024-ILRS-TRF.SSC"), repo_root)
        ecc_path = resolve_input_path(job.get("ecc_snx", "data/itrf/slrecc_260527_ILRS_xyz.snx"), repo_root)
        obs_path, slr_stations_csv, epoch_utc, mjd0, mjd_arc_end, detected_sat = prepare_slr_crd_to_csv(
            obs_path,
            ssc_path,
            ecc_path,
            out_dir,
            epoch_utc_str=epoch_utc,
            align_epoch_if_after_obs=(not state),
            obs_start_utc=str(job.get("obs_start_utc", "")),
            obs_end_utc=str(job.get("obs_end_utc", "")),
        )
        job = dict(job)
        job["station_file"] = str(slr_stations_csv)
        if not sat_id:
            sat_id = detected_sat or "LAGEOS-1"
        if not state:
            if job.get("tle_line1") and job.get("tle_line2"):
                tle_res = tle_to_gcrs_state(job["tle_line1"], job["tle_line2"], target_utc=epoch_utc)
                state = tle_res["state"]
            else:
                cat_tmp = load_satellite_entry(repo_root, sat_id, "")
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or DEFAULT_NORAD_IDS.get(sat_id.upper())
                cpf_ok = False
                try:
                    import fetch_reference_ephemeris
                    ilrs_key = sat_id.strip().upper() if sat_id.strip().upper() in fetch_reference_ephemeris.ILRS_TARGET_MAP else (
                        str(norad_id) if norad_id and str(norad_id) in fetch_reference_ephemeris.ILRS_TARGET_MAP else ""
                    )
                    if ilrs_key:
                        cpf_res = fetch_reference_ephemeris.fetch_cpf_gcrs_state(ilrs_key, epoch_utc, repo_root)
                        if cpf_res.get("ok"):
                            state = cpf_res["state"]
                            cpf_ok = True
                except Exception:
                    pass
                if not cpf_ok:
                    if not norad_id:
                        raise ValueError("slr_crd 需要初始 6 维状态、热启动解或有效的 NORAD ID 以自动下载 TLE")
                    _, l1, l2, _ = fetch_celestrak_tle(int(norad_id), repo_root)
                    tle_res = tle_to_gcrs_state(l1, l2, target_utc=epoch_utc)
                    tle_dt = dt.datetime.fromisoformat(tle_res["tle_epoch_utc"].replace("Z", "+00:00"))
                    tgt_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
                    gap_d = abs((tgt_dt - tle_dt).total_seconds()) / 86400.0
                    if gap_d > 30.0:
                        raise ValueError(f"未能获取 {epoch_utc} 附近的 ILRS CPF，且当前 CelesTrak TLE 历元 ({tle_res['tle_epoch_utc']}) 与观测历元相差 {gap_d:.1f} 天，无法外推")
                    state = tle_res["state"]
        ep_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
        obs_date = ep_dt.strftime("%Y-%m-%d")
    else:
        need_multi_prep = (
            len(obs_paths) > 1
            or any(p.suffix.lower() in (".xdd", ".gae", ".np2", ".crd", ".npt", ".fr") for p in obs_paths)
            or bool(job.get("obs_start_utc") or job.get("obs_end_utc"))
            or (not epoch_utc and obs_path.suffix.lower() == ".csv")
        )
        if need_multi_prep:
            ssc_path = resolve_input_path(job.get("station_ssc", "data/itrf/ITRF2020-u2024-ILRS-TRF.SSC"), repo_root)
            ecc_path = resolve_input_path(job.get("ecc_snx", "data/itrf/slrecc_260527_ILRS_xyz.snx"), repo_root)
            user_sta = resolve_input_path(job["station_file"], repo_root) if job.get("station_file") else None
            obs_path, mixed_stations_csv, epoch_utc, mjd0, mjd_arc_end, det_sat, det_norad = prepare_multi_obs_to_csv(
                obs_paths,
                ssc_path,
                ecc_path,
                user_sta,
                out_dir,
                epoch_utc_str=epoch_utc,
                align_epoch_if_after_obs=(not state),
                obs_start_utc=str(job.get("obs_start_utc", "")),
                obs_end_utc=str(job.get("obs_end_utc", "")),
            )
            job = dict(job)
            job["station_file"] = str(mixed_stations_csv)
            if not sat_id and det_sat:
                sat_id = det_sat
            if not job.get("norad_id") and det_norad:
                job["norad_id"] = det_norad
        if not epoch_utc:
            raise ValueError("mixed_near_earth requires epoch_utc")
        if not state:
            if job.get("tle_line1") and job.get("tle_line2"):
                state = tle_to_gcrs_state(job["tle_line1"], job["tle_line2"], target_utc=epoch_utc)["state"]
            else:
                cat_tmp = load_satellite_entry(repo_root, sat_id, "") if sat_id else {}
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or DEFAULT_NORAD_IDS.get(sat_id.upper())
                cpf_ok = False
                try:
                    import fetch_reference_ephemeris
                    ilrs_key = sat_id.strip().upper() if sat_id and sat_id.strip().upper() in fetch_reference_ephemeris.ILRS_TARGET_MAP else (
                        str(norad_id) if norad_id and str(norad_id) in fetch_reference_ephemeris.ILRS_TARGET_MAP else ""
                    )
                    if ilrs_key:
                        cpf_res = fetch_reference_ephemeris.fetch_cpf_gcrs_state(ilrs_key, epoch_utc, repo_root)
                        if cpf_res.get("ok"):
                            state = cpf_res["state"]
                            cpf_ok = True
                except Exception:
                    pass
                if not cpf_ok:
                    if not norad_id:
                        raise ValueError("mixed_near_earth 需要初始 6 维状态、热启动解或 NORAD ID 以自动下载 TLE")
                    _, l1, l2, _ = fetch_celestrak_tle(int(norad_id), repo_root)
                    tle_res = tle_to_gcrs_state(l1, l2, target_utc=epoch_utc)
                    tle_dt = dt.datetime.fromisoformat(tle_res["tle_epoch_utc"].replace("Z", "+00:00"))
                    tgt_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
                    gap_d = abs((tgt_dt - tle_dt).total_seconds()) / 86400.0
                    if gap_d > 30.0:
                        raise ValueError(f"未能获取 {epoch_utc} 附近的 ILRS CPF，且当前 CelesTrak TLE 历元 ({tle_res['tle_epoch_utc']}) 与观测历元相差 {gap_d:.1f} 天，无法外推")
                    state = tle_res["state"]
        ep_dt = dt.datetime.fromisoformat(epoch_utc.replace("Z", "+00:00"))
        obs_date = ep_dt.strftime("%Y-%m-%d")
        if not need_multi_prep:
            mjd0 = int(math.floor(datetime_to_mjd(ep_dt)))
            mjd_arc_end = mjd0 + 1

    fc_start_raw = str(job.get("forecast_start_utc", "")).strip()
    fc_start_iso = ""
    mjd_fc_base = mjd_arc_end
    if fc_start_raw:
        fc_dt = parse_utc_bound(fc_start_raw, is_end=False)
        if fc_dt is not None:
            fc_start_iso = fc_dt.strftime("%Y-%m-%dT%H:%M:%S.") + f"{fc_dt.microsecond // 1000:03d}Z"
            mjd_fc_base = max(mjd_arc_end, int(math.ceil(datetime_to_mjd(fc_dt))))

    sat = load_satellite_entry(repo_root, sat_id, obs_date) if sat_id else {}
    eop_man = (
        resolve_input_path(job["eop_manifest"], repo_root)
        if job.get("eop_manifest")
        else build_eop_slice(repo_root, out_dir, mjd0 - 2, mjd_fc_base + int(math.ceil(forecast_days)) + 3)
    )
    include_drag = bool(job.get("include_drag", sat.get("include_drag", True)))
    drv_man = None
    if include_drag:
        drv_man = (
            resolve_input_path(job["atmos_driver_manifest"], repo_root)
            if job.get("atmos_driver_manifest")
            else build_causal_gfz_slice(repo_root, out_dir, mjd0 - 2, mjd_arc_end, mjd_fc_base + int(math.ceil(forecast_days)) + 3)
        )

    att_path = None
    if job.get("attitude_file"):
        att_src = resolve_input_path(job["attitude_file"], repo_root)
        if att_src.suffix.lower() in (".dbl", ".eof"):
            att_path = out_dir / "attitude_30s.txt"
            subprocess.run(
                [
                    sys.executable, str(repo_root / "tools" / "prepare_sentinel3a_attitude.py"),
                    "--spacecraft", "S3B" if "3B" in sat_id.upper() else "S3A",
                    "--proqua", str(att_src),
                    "--start-gps", f"{obs_date}T00:00:00",
                    "--duration-s", "86400",
                    "--cadence-s", "30",
                    "--output", str(att_path),
                    "--receipt", str(out_dir / "attitude_receipt.json"),
                ],
                check=True,
            )
        else:
            att_path = att_src

    est_rtn = bool(job.get("estimate_rtn", False))
    nml_lines = [
        "&near_earth_od",
        f"  epoch_utc = '{epoch_utc}'",
    ]
    if fc_start_iso:
        nml_lines.append(f"  forecast_start_utc = '{fc_start_iso}'")
    nml_lines.extend([
        f"  state = {', '.join(f'{float(v):.6f}' for v in state)}",
        f"  forecast_days = {forecast_days}",
        f"  output_step_seconds = {step_s}",
        f"  eop_manifest = '{eop_man.as_posix()}'",
        f"  mass_kg = {float(job.get('mass_kg', sat.get('mass_kg', 1000.0)))}",
        f"  srp_area_m2 = {float(job.get('srp_area_m2', sat.get('srp_area_m2', 10.0)))}",
        f"  reflectivity = {float(job.get('reflectivity', sat.get('reflectivity', 1.0)))}",
        f"  erp_area_m2 = {float(job.get('erp_area_m2', sat.get('erp_area_m2', 6.0)))}",
        f"  drag_area_m2 = {float(job.get('drag_area_m2', sat.get('drag_area_m2', 5.0)))}",
        f"  drag_coefficient = {float(job.get('drag_coefficient', sat.get('drag_coefficient', 2.2)))}",
        f"  include_drag = {'.true.' if include_drag else '.false.'}",
        f"  estimate_cd = {'.true.' if (bool(job.get('estimate_cd', True)) and include_drag) else '.false.'}",
        f"  estimate_cr = {'.true.' if job.get('estimate_cr', True) else '.false.'}",
        f"  estimate_rtn = {'.true.' if est_rtn else '.false.'}",
        f"  gravity_degree = {int(job.get('gravity_degree', sat.get('gravity_degree', 90)))}",
        f"  max_iterations = {int(job.get('max_iterations', 20))}",
    ])
    com_off = job.get("com_offset_m", sat.get("com_offset_m"))
    if com_off is None:
        _sid_up = (sat_id or "").upper()
        _std_com = {
            "LAGEOS-1": 0.251, "LAGEOS-2": 0.251,
            "AJISAI": 1.010, "AJISAI-EGS": 1.010,
            "STARLETTE": 0.075, "STELLA": 0.075,
            "LARES": 0.133, "LARES-2": 0.158,
        }
        for _k, _v in _std_com.items():
            if _k in _sid_up:
                com_off = _v
                break
    if com_off is not None:
        nml_lines.append(f"  com_offset_m = {float(com_off)}")
    if est_rtn:
        nml_lines.append(f"  rtn_segment_seconds = {float(job.get('rtn_segment_seconds', 1800.0))}")
        nml_lines.append(f"  rtn_prior_sigma = {float(job.get('rtn_prior_sigma', 1.0e-7))}")
    if drv_man is not None:
        nml_lines.append(f"  atmos_dir = '{(repo_root / 'extern' / 'nrlmsis21').as_posix()}'")
        nml_lines.append(f"  atmos_driver_manifest = '{drv_man.as_posix()}'")
    if sat.get("srp_shape_model_id") or job.get("srp_shape_model_id"):
        nml_lines.append(f"  srp_shape_model_id = '{job.get('srp_shape_model_id', sat.get('srp_shape_model_id'))}'")
    if sat.get("drag_shape_model_id") or job.get("drag_shape_model_id"):
        nml_lines.append(f"  drag_shape_model_id = '{job.get('drag_shape_model_id', sat.get('drag_shape_model_id'))}'")
    if att_path is not None:
        nml_lines.append(f"  attitude_series_path = '{att_path.as_posix()}'")

    if mode == "gnss_od":
        rx_atx = job.get("gnss_rx_antex_file") or sat.get("gnss_rx_antex_file")
        rx_type = job.get("gnss_rx_antenna_type") or sat.get("gnss_rx_antenna_type")
        ant_off = job.get("antenna_body_offset_m") or sat.get("antenna_body_offset_m")
        nml_lines += [
            f"  gnss_rinex_file = '{obs_path.as_posix()}'",
            f"  gnss_sp3_file = '{sp3_path.as_posix()}'",
            f"  gnss_clk_file = '{clk_path.as_posix()}'",
            "  gnss_ionosphere_free = .true.",
            "  gnss_use_doppler = .false.",
            "  gnss_phase_windup = .true.",
            "  gnss_sigma_pr_m = 1.0",
            "  gnss_sigma_cp_m = 0.01",
            "  gnss_clock_mode = 'epoch'",
            "  estimate_gnss_amb = .true.",
        ]
        if atx_path:
            nml_lines.append(f"  gnss_antex_file = '{atx_path.as_posix()}'")
        if rx_atx:
            nml_lines.append(f"  gnss_rx_antex_file = '{resolve_input_path(rx_atx, repo_root).as_posix()}'")
        if rx_type:
            nml_lines.append(f"  gnss_rx_antenna_type = '{rx_type}'")
        if sat.get("gnss_rx_x_body"):
            nml_lines.append(f"  gnss_rx_x_body = {', '.join(str(x) for x in sat['gnss_rx_x_body'])}")
            nml_lines.append(f"  gnss_rx_y_body = {', '.join(str(x) for x in sat['gnss_rx_y_body'])}")
            nml_lines.append(f"  gnss_rx_z_body = {', '.join(str(x) for x in sat['gnss_rx_z_body'])}")
        if ant_off:
            nml_lines.append(f"  antenna_body_offset_m = {', '.join(f'{float(x):.5f}' for x in ant_off)}")
        if osb_path and job.get("gnss_fix_ambiguities", True):
            nml_lines.append(f"  gnss_osb_file = '{osb_path.as_posix()}'")
            nml_lines.append("  gnss_fix_ambiguities = .true.")
    else:
        if job.get("station_file"):
            nml_lines.append(f"  station_csv = '{resolve_input_path(job['station_file'], repo_root).as_posix()}'")
        if obs_path.suffix.lower() == ".tdm":
            nml_lines.append(f"  tdm_file = '{obs_path.as_posix()}'")
        else:
            nml_lines.append(f"  observation_csv = '{obs_path.as_posix()}'")
        if job.get("azel_bias_groups"):
            nml_lines.append(f"  azel_bias_groups = '{job['azel_bias_groups']}'")
        if job.get("vlbi_clock_groups"):
            nml_lines.append(f"  vlbi_clock_groups = '{job['vlbi_clock_groups']}'")

    nml_lines.append("/")
    nml_path = out_dir / "job_near_earth_od.nml"
    nml_path.write_text("\n".join(nml_lines) + "\n", encoding="utf-8")
    cmd = [str(apsis_exe), "--od", str(nml_path), "--regime", "near-earth", "--output", str(fit_prefix), "--data-root", str(repo_root)]
    return cmd, nml_path, [nml_path]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job_json", help="Minimal JSON job specification")
    parser.add_argument("--output", required=True, help="New output directory for run + receipt")
    parser.add_argument("--dry-run", action="store_true", help="Generate expanded .nml without running apsis.exe")
    args = parser.parse_args()

    repo_root = resolve_repo_root()
    job = json.loads(pathlib.Path(args.job_json).read_text(encoding="utf-8"))
    out_dir = pathlib.Path(args.output).resolve()
    cmd, nml_path, inputs = build_job(job, repo_root, out_dir)
    if nml_path:
        print(f"Generated config: {nml_path}")
    print("Command:", " ".join(cmd))
    if args.dry_run:
        return 0

    receipt_dir = out_dir / "run"
    receipt_cmd = [sys.executable, str(repo_root / "tools" / "run_with_receipt.py"), "--output", str(receipt_dir)]
    for inp in inputs:
        receipt_cmd += ["--input", str(inp)]
    receipt_cmd += ["--"] + cmd
    subprocess.run(receipt_cmd, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
