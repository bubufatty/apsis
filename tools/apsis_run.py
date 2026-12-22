"""Unified, thin CLI/job orchestrator for the Apsis executable.

Frame transformations & SGP4 live in tools/apsis_frames.py (astropy + sgp4).
EOP & space-weather slicing live in tools/env_prep.py.
Observation parsing & arc prep live in tools/obs_prep.py.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import urllib.parse
import urllib.request

_TOOLS_DIR = str(pathlib.Path(__file__).resolve().parent)
if _TOOLS_DIR not in sys.path:
    sys.path.insert(0, _TOOLS_DIR)

from apsis_frames import (
    J2000_UTC,
    datetime_to_mjd,
    fetch_celestrak_tle,
    itrf_to_gcrs,
    teme_to_gcrs,
    tle_to_gcrs_state,
)
from env_prep import build_causal_gfz_slice, build_eop_slice, read_leap_sha256
from obs_prep import (
    C_LIGHT,
    OMEGA_EARTH,
    discover_nav_files,
    estimate_itrf_spp,
    inspect_sp3,
    lagrange_sp3,
    load_ilrs_eccentricities,
    load_itrf_ssc_stations,
    load_mixed_stations,
    parse_sinex_epoch,
    parse_utc_bound,
    parse_xdd_records,
    prepare_multi_obs_to_csv,
    prepare_rinex3_and_auto_state,
    prepare_slr_crd_to_csv,
    refine_kepler_j2_from_spp,
    scan_observation_span,
    solve_3x3,
    split_multi_paths,
)

def load_default_norad_ids(repo_root: pathlib.Path | None = None) -> dict[str, int]:
    """Load satellite-ID -> NORAD catalog number mappings from data/satellites/norad_ids.csv."""
    root = repo_root if repo_root is not None else resolve_repo_root()
    path = root / "data" / "satellites" / "norad_ids.csv"
    out: dict[str, int] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for row in csv.DictReader(f):
            sat = (row.get("satellite_id") or "").strip().upper()
            nid = (row.get("norad_id") or "").strip()
            if sat and nid.isdigit():
                out[sat] = int(nid)
    return out


def load_generic_approx_models(repo_root: pathlib.Path | None = None) -> dict[str, dict]:
    """Load generic spacecraft approximation templates from data/satellites/generic_approx_models.json."""
    root = repo_root if repo_root is not None else resolve_repo_root()
    path = root / "data" / "satellites" / "generic_approx_models.json"
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        models = data.get("models", {})
        return models if isinstance(models, dict) else {}
    except Exception:
        return {}


def load_mixed_stations(repo_root: pathlib.Path | None = None) -> dict[str, tuple[float, float, float, str]]:
    """Load station ITRF XYZ coordinates [m] from data/stations/mixed_stations.csv."""
    root = repo_root if repo_root is not None else resolve_repo_root()
    path = root / "data" / "stations" / "mixed_stations.csv"
    out: dict[str, tuple[float, float, float, str]] = {}
    if not path.exists():
        return out
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        for row in csv.DictReader(f):
            code = (row.get("code") or "").strip().upper()
            if not code:
                continue
            try:
                out[code] = (
                    float(row["x_m"]),
                    float(row["y_m"]),
                    float(row["z_m"]),
                    (row.get("source") or "MIXED-STATIONS-CSV").strip(),
                )
            except (KeyError, ValueError):
                continue
    return out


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
    generic_models = load_generic_approx_models(repo_root)
    if key in generic_models:
        return dict(generic_models[key])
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


def build_job(job: dict, repo_root: pathlib.Path, out_dir: pathlib.Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    mode = job.get("workflow", "gnss_od")
    default_exe = "build/apsis_gfortran/apsis.exe" if os.name == "nt" else "build/apsis_gfortran/apsis"
    apsis_exe = resolve_input_path(job.get("apsis_exe") or default_exe, repo_root)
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
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or load_default_norad_ids(repo_root).get(sat_id.upper())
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
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or load_default_norad_ids(repo_root).get(sat_id.upper())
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
            or any(p.suffix.lower() in (".xdd", ".np2", ".crd", ".npt", ".fr") for p in obs_paths)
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
                norad_id = job.get("norad_id") or cat_tmp.get("norad_id") or load_default_norad_ids(repo_root).get(sat_id.upper())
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
    parser.add_argument("--dry-run", action="store_true", help="Generate expanded .nml without running apsis")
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
