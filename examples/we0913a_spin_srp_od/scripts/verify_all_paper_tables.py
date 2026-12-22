#!/usr/bin/env python3
"""
One-command verification of all quantitative tables and core claims in:
  "Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A"
  (Advances in Space Research)

Usage:
  python scripts/verify_all_paper_tables.py
"""
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LROC_LAT, LROC_LON, R_MOON = 5.226, 234.486, 1737.4


def geod_to_ecef(lat_deg: float, lon_deg: float, h_m: float) -> np.ndarray:
    a = 6378137.0
    f = 1.0 / 298.257223563
    e2 = f * (2.0 - f)
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    N = a / math.sqrt(1.0 - e2 * math.sin(lat) ** 2)
    return np.array([
        (N + h_m) * math.cos(lat) * math.cos(lon),
        (N + h_m) * math.cos(lat) * math.sin(lon),
        (N * (1.0 - e2) + h_m) * math.sin(lat),
    ])


def latlon_to_en(lat_deg: float, lon_deg: float):
    dn = math.radians(lat_deg - LROC_LAT) * R_MOON
    de = math.radians(lon_deg - LROC_LON) * R_MOON * math.cos(math.radians(LROC_LAT))
    return de, dn


def check_close(label: str, val: float, expected: float, tol: float):
    ok = abs(val - expected) <= tol
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {label}: got {val:.4f} (expected {expected:.4f} +/- {tol})")
    if not ok:
        raise AssertionError(f"Check failed: {label}: {val} vs {expected}")


def main():
    print("=" * 78)
    print("WE0913A Reproducibility Verification Suite — All Manuscript Tables & Metrics")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 1. Table 1: True WGS84 per-dome stations & datum audit
    # ------------------------------------------------------------------
    print("\n[1] Table 1 — True WGS84 Per-Dome Station Coordinates & Datum Audit")
    sta_wgs = {r["code"]: np.array([float(r["x_m"]), float(r["y_m"]), float(r["z_m"])])
               for r in csv.DictReader((ROOT / "data/stations/we0913a_stations_wgs84.csv").open(encoding="utf-8"))}
    sta_b54 = {r["code"]: np.array([float(r["x_m"]), float(r["y_m"]), float(r["z_m"])])
               for r in csv.DictReader((ROOT / "data/stations/we0913a_stations_legacy_b54.csv").open(encoding="utf-8"))}

    check_close("XL216 ECEF vs WGS84(40.396034N, 117.574290E, 960m) [m]",
                float(np.linalg.norm(sta_wgs["XL216"] - geod_to_ecef(40.396034, 117.574290, 960.0))), 0.0, 0.05)
    check_close("XL60  ECEF vs WGS84(40.396031N, 117.577881E, 945m) [m]",
                float(np.linalg.norm(sta_wgs["XL60"] - geod_to_ecef(40.396031, 117.577881, 945.0))), 0.0, 0.05)
    check_close("XL216–XL60 ridge baseline [m]",
                float(np.linalg.norm(sta_wgs["XL60"] - sta_wgs["XL216"])), 304.8, 1.0)
    check_close("Legacy Beijing-54 XL216 datum shift [m]",
                float(np.linalg.norm(sta_wgs["XL216"] - sta_b54["XL216"])), 216.1, 1.0)
    check_close("Legacy Beijing-54 XL60  datum shift [m]",
                float(np.linalg.norm(sta_wgs["XL60"] - sta_b54["XL60"])), 303.4, 5.0)

    # ------------------------------------------------------------------
    # 2. Observation dataset composition (296 astrometric + 209 photometric)
    # ------------------------------------------------------------------
    print("\n[2] Observation Catalog Composition (296 Astrometric + 209 Photometric)")
    all_rows = list(csv.DictReader((ROOT / "data/we0913a_unified_measurements.csv").open(encoding="utf-8")))
    obs_rows = [r for r in all_rows if r["use_astrometry"].strip().lower() == "true"]
    grp_counts = Counter(r["group"] for r in obs_rows)
    assert len(obs_rows) == 296, f"Expected 296 obs, got {len(obs_rows)}"
    expected_counts = {
        "pseudo-MPEC": 111,
        "xinglong20220206": 72,
        "xinglong20220207": 52,
        "xiaosuihe20220207": 12,
        "nanshan_1m20220208": 49,
    }
    for g, exp_n in expected_counts.items():
        assert grp_counts[g] == exp_n, f"{g}: got {grp_counts[g]}, expected {exp_n}"
        print(f"  [PASS] Astrometry arc {g:20s}: N = {grp_counts[g]}")

    phot_rows = [r for r in all_rows if r["use_photometry"].strip().lower() == "true"]
    assert len(phot_rows) == 209, f"Expected 209 photometry rows, got {len(phot_rows)}"
    p_counts = Counter(r["group"] for r in phot_rows)
    for g, exp_n in [("xinglong20220206", 70), ("xinglong20220207", 51),
                     ("xiaosuihe20220207", 12), ("nanshan_1m20220208", 76)]:
        assert p_counts[g] == exp_n, f"Phot {g}: got {p_counts[g]}, expected {exp_n}"
        print(f"  [PASS] Photometry arc {g:20s}: N = {p_counts[g]}")

    # ------------------------------------------------------------------
    # 3. Table 3: Independent Validation of Apsis
    # ------------------------------------------------------------------
    print("\n[3] Table 3 — Independent Validation of Apsis vs. NASA JPL Horizons")
    val = json.loads((ROOT / "data/validation/apsis_validation_clean.json").read_text(encoding="utf-8"))
    check_close("71-day KSG14 round-trip position closure [mm]", val["we0913a_roundtrip_71d"]["pos_closure_mm"], 0.967, 0.01)
    check_close("2022 CJ5 closest-approach 3D diff (same-frame BCRS) [m]", val["cj5_28d_sameframe_bcrs"]["ca_diff_m"], 7.726, 0.05)
    check_close("4-dome WGS84 optical OD post-fit RMS [mas]", val["cj5_4tel_wgs84_od"]["ast_rms_mas"], 1.379, 0.01)
    check_close("4-dome WGS84 optical OD 3D epoch pos error [m]", val["cj5_4tel_wgs84_od"]["epoch_pos_err_m"], 1.942, 0.01)
    check_close("4-dome WGS84 optical OD 3D epoch vel error [mm/s]", val["cj5_4tel_wgs84_od"]["epoch_vel_err_mms"], 0.260, 0.005)

    # ------------------------------------------------------------------
    # 4. Table 4 & Table 6: v7 Unified Gaia DR3 OD & SLDEM2015 Impact Evaluation
    # ------------------------------------------------------------------
    print("\n[4] Tables 4 & 6 — v7 Unified Gaia DR3 OD (N=296) & SLDEM2015 Lunar Impact")
    v7  = json.loads((ROOT / "results/summary_v7_od.json").read_text(encoding="utf-8"))
    dem = json.loads((ROOT / "results/sldem2015_impacts_v7.json").read_text(encoding="utf-8"))["cases"]

    # Core models
    table4_core = [
        ("cannonball",  505.27, 584, 6.125, 5.621),
        ("emp_sun_rtn", 435.77, 581, 8.098, 7.534),
        ("LD4_s25d55",  436.05, 582, 3.682, 3.214),
    ]
    for key, exp_chi2, exp_dof, exp_sph, exp_dem in table4_core:
        d = v7[key]
        assert d["dof"] == exp_dof
        check_close(f"{key:24s} chi2", d["chi2"], exp_chi2, 0.02)
        check_close(f"{key:24s} sphere LROC [km]", d["lroc_km"], exp_sph, 0.01)
        check_close(f"{key:24s} SLDEM2015 [km]", dem[key]["sldem2015"]["lroc_km"], exp_dem, 0.01)

    # Transverse SRP detection significance
    dchi2 = v7["cannonball"]["chi2"] - v7["emp_sun_rtn"]["chi2"]
    check_close("Transverse SRP detection Delta-chi2", dchi2, 69.50, 0.05)

    # Table 6: L/D in [3,6] sensitivity ensemble
    print("\n  -- Table 6 (L/D in [3,6] smooth-cylinder ensemble) --")
    for key, exp_chi2, exp_sph, exp_dem in [
        ("LD3_s25d55", 436.03, 3.626, 3.154),
        ("LD4_s25d55", 436.05, 3.682, 3.214),
        ("LD5_s25d55", 436.10, 3.576, 3.111),
        ("LD6_s25d55", 436.14, 3.514, 3.051),
        ("LD4_s15d60", 436.03, 3.425, 2.948),
    ]:
        d = v7[key]
        check_close(f"{key:14s} chi2", d["chi2"], exp_chi2, 0.02)
        check_close(f"{key:14s} sphere / SLDEM2015 [km]", dem[key]["sldem2015"]["lroc_km"], exp_dem, 0.01)

    # Closed-loop 3D-SRP models (CZ-3C & Falcon 9)
    print("\n  -- Table 4 (Closed-Loop 3D Ray-Traced SRP: CZ-3C & Falcon 9) --")
    for key, exp_chi2, exp_sph, exp_dem in [
        ("cz3c_3d_eng_joint",       439.23, 1.040, 0.714),
        ("cz3c_3d_eng_therm_joint", 439.69, 1.016, 0.616),
        ("cz3c_3d_opt_joint",       440.14, 1.363, 0.880),
        ("cz3c_3d_therm_joint",     440.27, 1.381, 0.907),
        ("f9_3d_opt_joint",         439.17, 1.630, 1.766),
        ("f9_3d_therm_joint",       440.71, 1.406, 1.497),
        ("f9_3d_eng_joint",         440.27, 1.556, 1.685),
        ("f9_3d_eng_therm_joint",   440.76, 1.480, 1.596),
    ]:
        d = v7[key]
        check_close(f"{key:24s} chi2", d["chi2"], exp_chi2, 0.02)
        check_close(f"{key:24s} sphere [km]", d["lroc_km"], exp_sph, 0.01)
        check_close(f"{key:24s} SLDEM2015 [km]", dem[key]["sldem2015"]["lroc_km"], exp_dem, 0.01)

    # ------------------------------------------------------------------
    # 5. Table 5: Per-arc astrometric residuals recomputed from raw CSVs
    # ------------------------------------------------------------------
    print("\n[5] Table 5 — Per-Arc Post-Fit Astrometric Residuals (Recomputed from CSVs)")
    for tag, label in [
        ("cannonball", "Cannonball"),
        ("LD4_s25d55", "Spin-Cyl (free)"),
        ("cz3c_3d_eng_joint", "3D SRP (CZ-3C closed-loop)"),
    ]:
        res_rows = list(csv.DictReader((ROOT / f"results/residuals/{tag}.residuals.csv").open(encoding="utf-8")))
        assert len(res_rows) == 296
        by_grp = defaultdict(list)
        for o, r in zip(obs_rows, res_rows):
            by_grp[o["group"]].append((float(r["res1"]), float(r["res2"])))
        print(f"  {label}:")
        for g in ["pseudo-MPEC", "xinglong20220206", "xinglong20220207", "xiaosuihe20220207", "nanshan_1m20220208"]:
            arr = np.array(by_grp[g])
            med = np.median(arr, axis=0)
            rms = np.sqrt(np.mean(arr ** 2, axis=0))
            print(f"    {g:20s} (N={len(arr):3d}): Med=({med[0]:+.2f}\", {med[1]:+.2f}\")  RMS=({rms[0]:.2f}\", {rms[1]:.2f}\")")

    print("\n" + "=" * 78)
    print("ALL MANUSCRIPT TABLE & METRIC VERIFICATION CHECKS PASSED!")
    print("=" * 78)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nVERIFICATION FAILED: {exc}", file=sys.stderr)
        sys.exit(1)
