#!/usr/bin/env python3
"""End-to-end WE0913A reproduction directly from observations using the Apsis Fortran engine.

Pipeline (pure calculation, NO plotting, NO pre-archived JSON comparisons):
  1. Differential photometry (209 pts) -> rotational period (Lomb-Scargle + 4-arc Fourier).
  2. Real Apsis cislunar OD (296 astrometric obs + true-WGS84 domes + 3D-SRP BVH table)
     -> fitted 6D state, SRP scale, spin axis (RA, Dec), Xinglong time bias, covariance.
  3. Forward propagation through 2022-03-04 lunar impact -> closest approach / impact epoch.

For Figures 1-6, run separately: python scripts/reproduce_paper_figures.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parents[1]
TOOLS_DIR = REPO_ROOT / "tools"
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from env_prep import build_eop_slice  # noqa: E402

# Coarse initial seed at 2022-01-27T16:34:06.496 UTC (GCRS, [m, m/s])
INITIAL_SEED_GCRS = [494912873.0, -146772559.0, -147594608.0, 369.3264, 173.4151, 29.8709]
EPOCH_UTC = "2022-01-27T16:34:06.496"
LROC_LAT_DEG = 5.226
LROC_LON_DEG = 234.486

MODELS = {
    "cannonball": {
        "srp_mode": "cannonball",
        "srp_table": None,
        "valley_json": None,
        "mass_kg": 2700.0,
        "srp_area_m2": 20.0,
        "srp_reflectivity": 1.2,
    },
    "free_cylinder": {
        "srp_mode": "spinning-cylinder",
        "srp_table": None,
        "valley_json": None,
        "mass_kg": 2700.0,
        "cylinder_length_m": 12.375,
        "cylinder_diameter_m": 3.0,
        "srp_specular": 0.25,
        "srp_diffuse": 0.55,
        "spin_axis_ra_deg": 45.0,
        "spin_axis_dec_deg": 50.0,
    },
    "cz3c_eng": {
        "srp_mode": "spinning-cylinder",
        "srp_table": "models_3d/srp_tables/cz3c_eng_preset_srp.csv",
        "valley_json": "data/photometry/valley_photometry_wgs84_cz3c.json",
        "mass_kg": 2700.0,
    },
    "cz3c_eng_therm": {
        "srp_mode": "spinning-cylinder",
        "srp_table": "models_3d/srp_tables/cz3c_eng_therm_srp.csv",
        "valley_json": "data/photometry/valley_photometry_wgs84_cz3c.json",
        "mass_kg": 2700.0,
    },
    "falcon9_eng": {
        "srp_mode": "spinning-cylinder",
        "srp_table": "models_3d/srp_tables/falcon9_eng_preset_srp.csv",
        "valley_json": "data/photometry/valley_photometry_wgs84_falcon9.json",
        "mass_kg": 2700.0,
    },
    "falcon9_eng_therm": {
        "srp_mode": "spinning-cylinder",
        "srp_table": "models_3d/srp_tables/falcon9_eng_therm_srp.csv",
        "valley_json": "data/photometry/valley_photometry_wgs84_falcon9.json",
        "mass_kg": 2700.0,
    },
}


def find_apsis_exe() -> Path:
    name = "apsis.exe" if os.name == "nt" else "apsis"
    exe = REPO_ROOT / "build" / "apsis_gfortran" / name
    if not exe.exists():
        raise FileNotFoundError(
            f"Compiled Apsis executable not found: {exe}\n"
            "Build it first with: python tools/build_apsis.py --atmosphere nrlmsis21"
        )
    return exe


def extract_from_unified_table(out_dir: Path) -> tuple[Path, int, int, int]:
    """Read the single unified measurement CSV and split by quality flags."""
    unified_path = ROOT / "data" / "we0913a_unified_measurements.csv"
    rows = list(csv.DictReader(unified_path.open("r", encoding="utf-8")))
    ast_rows = [r for r in rows if r["use_astrometry"].strip().lower() == "true"]
    pho_rows = [r for r in rows if r["use_photometry"].strip().lower() == "true"]
    n_mpec = sum(1 for r in ast_rows if r["source"].strip() == "pseudo-MPEC")

    ast_csv = out_dir / "obs_astrometry_296.csv"
    with ast_csv.open("w", encoding="utf-8", newline="\n") as f:
        w = csv.writer(f)
        w.writerow(["utc", "type", "station", "value1", "value2", "sigma1", "sigma2", "convention", "group"])
        for r in ast_rows:
            w.writerow([
                r["utc"], "RADEC", r["station"],
                r["ra_deg"], r["dec_deg"],
                r["sigma_ra_arcsec"], r["sigma_dec_arcsec"],
                r["convention"] or "astrometric", r["group"],
            ])
    return ast_csv, len(ast_rows), n_mpec, len(pho_rows)


def write_namelist(out_dir: Path, model_key: str, eop_manifest: Path, obs_csv: Path, forecast_days: float) -> Path:
    cfg = MODELS[model_key]
    lines = [
        "&cislunar_od",
        f"  epoch_utc = '{EPOCH_UTC}'",
        "  state_frame = 'GCRS'",
        f"  state = {', '.join(repr(v) for v in INITIAL_SEED_GCRS)}",
        "  ephemeris = 'DE442'",
        f"  srp_mode = '{cfg['srp_mode']}'",
        f"  mass_kg = {cfg['mass_kg']}",
        "  time_bias_groups = 'xinglong20220206'",
        f"  eop_manifest = '{eop_manifest.as_posix()}'",
        "  initial_state_source = 'we0913a_public_jan_arc_seed'",
        f"  initial_state_cutoff_utc = '{EPOCH_UTC}'",
        "  initial_state_from_arc_observations = .true.",
        f"  station_file = '{(ROOT / 'data/stations/we0913a_stations_wgs84.csv').as_posix()}'",
        f"  observation_file = '{obs_csv.as_posix()}'",
        f"  forecast_days = {forecast_days}",
        "  output_step_seconds = 60.0",
    ]
    if cfg["srp_mode"] == "cannonball":
        lines.append(f"  srp_area_m2 = {cfg['srp_area_m2']}")
        lines.append(f"  srp_reflectivity = {cfg['srp_reflectivity']}")
    else:
        lines.append("  estimate_spin_axis = .true.")
        if cfg["srp_table"]:
            lines.append(f"  srp_table_file = '{(ROOT / cfg['srp_table']).as_posix()}'")
        else:
            lines.append(f"  cylinder_length_m = {cfg['cylinder_length_m']}")
            lines.append(f"  cylinder_diameter_m = {cfg['cylinder_diameter_m']}")
            lines.append(f"  srp_specular = {cfg['srp_specular']}")
            lines.append(f"  srp_diffuse = {cfg['srp_diffuse']}")
        if cfg["valley_json"]:
            vj = json.loads((ROOT / cfg["valley_json"]).read_text(encoding="utf-8"))
            ra0 = float(vj["phot_spin_axis_ra_deg"])
            dec0 = float(vj["phot_spin_axis_dec_deg"])
            sra = float(vj["phot_sigma_ra_deg"])
            sdec = float(vj["phot_sigma_dec_deg"])
            lines.append(f"  spin_axis_ra_deg = {ra0}")
            lines.append(f"  spin_axis_dec_deg = {dec0}")
            lines.append(f"  spin_axis_prior_ra_sigma_deg = {sra}")
            lines.append(f"  spin_axis_prior_dec_sigma_deg = {sdec}")
        else:
            lines.append(f"  spin_axis_ra_deg = {cfg['spin_axis_ra_deg']}")
            lines.append(f"  spin_axis_dec_deg = {cfg['spin_axis_dec_deg']}")
    lines.append("/")
    nml_path = out_dir / f"we0913a_{model_key}.nml"
    nml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return nml_path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", choices=list(MODELS.keys()), default="cz3c_eng", help="SRP model to solve (default: cz3c_eng)")
    parser.add_argument("--output", type=Path, default=None, help="Output directory (default: examples/we0913a_spin_srp_od/runs/<model>)")
    parser.add_argument("--forecast-days", type=float, default=36.5, help="Days to propagate from epoch_utc (default: 36.5 through lunar impact)")
    parser.add_argument("--skip-photometry", action="store_true", help="Skip Step 1 (photometry period scan)")
    args = parser.parse_args()

    out_dir = (args.output or (ROOT / "runs" / args.model)).resolve()
    if (out_dir / "fit.solution.json").exists():
        print(f"ERROR: {out_dir / 'fit.solution.json'} already exists. Choose a new --output directory.", file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 74)
    print("[Input] Loading single unified table: data/we0913a_unified_measurements.csv")
    ast_csv, n_ast, n_mpec, n_pho = extract_from_unified_table(out_dir)
    print(f"  use_astrometry=true : {n_ast} rows ({n_mpec} Bill Gray pseudo-MPEC + {n_ast - n_mpec} domestic Gaia DR3)")
    print(f"  use_photometry=true : {n_pho} rows (domestic Gaia DR3)")

    if not args.skip_photometry:
        print("\n" + "=" * 74)
        print("[Step 1/3] Photometry -> Rotational Period (from unified table flag use_photometry=true)")
        print("=" * 74)
        res = subprocess.run([sys.executable, str(ROOT / "scripts" / "reproduce_period_photometry.py")], cwd=str(ROOT))
        if res.returncode != 0:
            return res.returncode

    print("\n" + "=" * 74)
    print(f"[Step 2/3] Apsis Cislunar OD from {n_ast} observations (model={args.model})")
    print("=" * 74)
    exe = find_apsis_exe()
    eop_man = build_eop_slice(REPO_ROOT, out_dir, 59590, 59650, prefer_finals2000a=True)
    nml = write_namelist(out_dir, args.model, eop_man, ast_csv, args.forecast_days)
    cmd = [
        str(exe),
        "--od", str(nml),
        "--regime", "cislunar",
        "--output", str(out_dir / "fit"),
        "--data-root", str(REPO_ROOT),
    ]
    print("  $", " ".join(cmd), flush=True)
    res = subprocess.run(cmd, cwd=str(REPO_ROOT))
    if res.returncode != 0:
        return res.returncode

    sol = json.loads((out_dir / "fit.solution.json").read_text(encoding="utf-8"))
    print("\n" + "=" * 74)
    print("[Step 3/3] Solved Orbit, Spin Axis & Forecast Summary")
    print("=" * 74)
    print(f"  chi2 / dof          : {sol['weighted_chi2']:.4f} / {sol['dof']}")
    print(f"  post-fit RADEC RMS  : {sol['rms_radec_arcsec']:.4f} arcsec")
    for pid, val, sig in zip(sol["parameter_ids"], sol["parameters"], sol["formal_sigma"]):
        print(f"  {pid:28s}: {val:18.6f} +/- {sig:.6f}")

    fc_csv = out_dir / "fit.forecast.csv"
    if fc_csv.exists():
        with fc_csv.open("r", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            cols = reader.fieldnames or []
            rows = list(reader)
        print(f"\n  Forecast written    : {fc_csv} ({len(rows)} points, columns={cols})")
    print(f"  Residuals written   : {out_dir / 'fit.residuals.csv'}")
    print(f"  Solution JSON       : {out_dir / 'fit.solution.json'}")
    print(f"\n  Note: Plotting is separate -> python scripts/reproduce_paper_figures.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
