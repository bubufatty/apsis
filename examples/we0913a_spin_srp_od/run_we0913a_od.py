#!/usr/bin/env python3
"""Minimal end-to-end WE0913A reproduction using Apsis native Fortran auto-IOD.

Python does NO initial orbit determination, NO coordinate transforms, and passes NO initial state.
  1. Differential photometry (use_photometry=true, 209 pts) -> rotational period.
  2. Stage-1 Apsis OD (111 Jan pseudo-MPEC obs, Cannonball, NO state -> native Fortran Gauss IOD).
  3. Stage-2 Apsis OD (all 296 obs, selected SRP model, initialized from Stage-1 solution)
     -> fitted 6D state, SRP scale, spin axis (RA, Dec), Xinglong time bias, covariance, forecast.

For Figures 1-6, run separately: python scripts/reproduce_paper_figures.py
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parents[1]
TOOLS_DIR = REPO_ROOT / "tools"
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from env_prep import build_eop_slice  # noqa: E402

EPOCH_UTC = "2022-01-18T17:59:46.003"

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


def write_obs_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as f:
        w = csv.writer(f)
        w.writerow(["utc", "type", "station", "value1", "value2", "sigma1", "sigma2", "convention", "group"])
        for r in rows:
            w.writerow([
                r["utc"], "RADEC", r["station"],
                r["ra_deg"], r["dec_deg"],
                r["sigma_ra_arcsec"], r["sigma_dec_arcsec"],
                r["convention"] or "astrometric", r["group"],
            ])


def extract_from_unified_table(out_dir: Path) -> tuple[Path, Path, int, int, int]:
    """Read data/we0913a_unified_measurements.csv and select by quality flags."""
    unified_path = ROOT / "data" / "we0913a_unified_measurements.csv"
    rows = list(csv.DictReader(unified_path.open("r", encoding="utf-8")))
    ast_rows = [r for r in rows if r["use_astrometry"].strip().lower() == "true"]
    pho_rows = [r for r in rows if r["use_photometry"].strip().lower() == "true"]
    mpec_rows = [r for r in ast_rows if r["source"].strip() == "pseudo-MPEC"]

    jan_csv = out_dir / "obs_jan_pseudo_mpec.csv"
    all_csv = out_dir / "obs_astrometry_296.csv"
    write_obs_csv(jan_csv, mpec_rows)
    write_obs_csv(all_csv, ast_rows)
    return jan_csv, all_csv, len(ast_rows), len(mpec_rows), len(pho_rows)


def write_namelist(
    path: Path,
    epoch_utc: str,
    state_gcrs: list[float] | None,
    init_source: str | None,
    model_key: str,
    eop_manifest: Path,
    obs_csv: Path,
    forecast_days: float,
    use_time_bias: bool,
) -> None:
    """Write &cislunar_od namelist. If state_gcrs is None, omit state to trigger native Fortran IOD."""
    cfg = MODELS[model_key]
    sta_file = ROOT / "data" / "stations" / "we0913a_stations_wgs84.csv"
    lines = [
        "&cislunar_od",
        f"  epoch_utc = '{epoch_utc}'",
        "  state_frame = 'GCRS'",
    ]
    if state_gcrs is not None:
        lines.append(f"  state = {', '.join(repr(float(v)) for v in state_gcrs)}")
    if init_source:
        lines.append(f"  initial_state_source = '{init_source}'")
    lines.extend([
        "  ephemeris = 'DE442'",
        f"  srp_mode = '{cfg['srp_mode']}'",
        f"  mass_kg = {cfg['mass_kg']}",
        f"  eop_manifest = '{eop_manifest.as_posix()}'",
        f"  initial_state_cutoff_utc = '{epoch_utc}'",
        "  initial_state_from_arc_observations = .true.",
        f"  station_file = '{sta_file.as_posix()}'",
        f"  observation_file = '{obs_csv.as_posix()}'",
        f"  forecast_days = {forecast_days}",
        "  output_step_seconds = 60.0",
    ])
    if use_time_bias:
        lines.append("  time_bias_groups = 'xinglong20220206'")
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
            lines.append(f"  spin_axis_ra_deg = {float(vj['phot_spin_axis_ra_deg'])}")
            lines.append(f"  spin_axis_dec_deg = {float(vj['phot_spin_axis_dec_deg'])}")
            lines.append(f"  spin_axis_prior_ra_sigma_deg = {float(vj['phot_sigma_ra_deg'])}")
            lines.append(f"  spin_axis_prior_dec_sigma_deg = {float(vj['phot_sigma_dec_deg'])}")
        else:
            lines.append(f"  spin_axis_ra_deg = {cfg['spin_axis_ra_deg']}")
            lines.append(f"  spin_axis_dec_deg = {cfg['spin_axis_dec_deg']}")
    lines.append("/")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", choices=list(MODELS.keys()), default="cz3c_eng", help="SRP model to solve (default: cz3c_eng)")
    parser.add_argument("--output", type=Path, default=None, help="Output directory (default: examples/we0913a_spin_srp_od/runs/<model>)")
    parser.add_argument("--forecast-days", type=float, default=45.5, help="Days to propagate from epoch_utc (default: 45.5 through lunar impact)")
    parser.add_argument("--skip-photometry", action="store_true", help="Skip photometry period scan")
    args = parser.parse_args()

    out_dir = (args.output or (ROOT / "runs" / args.model)).resolve()
    if (out_dir / "fit.solution.json").exists():
        print(f"ERROR: {out_dir / 'fit.solution.json'} already exists. Choose a new --output directory.", file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 74)
    print("[Input] Loading single unified table: data/we0913a_unified_measurements.csv")
    jan_csv, all_csv, n_ast, n_mpec, n_pho = extract_from_unified_table(out_dir)
    print(f"  use_astrometry=true : {n_ast} rows ({n_mpec} Bill Gray pseudo-MPEC + {n_ast - n_mpec} domestic Gaia DR3)")
    print(f"  use_photometry=true : {n_pho} rows (domestic Gaia DR3)")

    exe = find_apsis_exe()
    eop_man = build_eop_slice(REPO_ROOT, out_dir, 59590, 59650, prefer_finals2000a=True)

    print("\n" + "=" * 74)
    print(f"[Step 1/3] Stage-1 Apsis OD (Cannonball, {n_mpec} Jan pseudo-MPEC obs, NO state -> native Gauss IOD)")
    print("=" * 74)
    nml1 = out_dir / "stage1_jan_cannonball.nml"
    write_namelist(nml1, EPOCH_UTC, None, None, "cannonball", eop_man, jan_csv, 0.0, False)
    r1 = subprocess.run([str(exe), "--od", str(nml1), "--regime", "cislunar", "--output", str(out_dir / "stage1"), "--data-root", str(REPO_ROOT)], cwd=str(REPO_ROOT))
    if r1.returncode != 0:
        return r1.returncode
    s1 = json.loads((out_dir / "stage1.solution.json").read_text(encoding="utf-8"))
    print(f"  Stage-1 source   : {s1.get('initial_state_source', '')}")
    print(f"  Stage-1 chi2/dof : {s1['weighted_chi2']:.3f} / {s1['dof']}, RMS = {s1['rms_radec_arcsec']:.4f} arcsec")

    print("\n" + "=" * 74)
    print(f"[Step 3/3] Stage-2 Apsis OD ({args.model}, all {n_ast} obs, from Stage-1 solution)")
    print("=" * 74)
    nml2 = out_dir / f"stage2_{args.model}.nml"
    write_namelist(
        nml2, s1["epoch_utc"], s1["parameters"][:6],
        "stage1_auto_gauss_iod_jan_pseudo_mpec", args.model,
        eop_man, all_csv, args.forecast_days, True,
    )
    r2 = subprocess.run([str(exe), "--od", str(nml2), "--regime", "cislunar", "--output", str(out_dir / "fit"), "--data-root", str(REPO_ROOT)], cwd=str(REPO_ROOT))
    if r2.returncode != 0:
        return r2.returncode

    sol = json.loads((out_dir / "fit.solution.json").read_text(encoding="utf-8"))
    print("\n" + "=" * 74)
    print("Solved Orbit & Spin Axis Summary (native Fortran auto-IOD, no Python IOD)")
    print("=" * 74)
    print(f"  epoch_utc           : {sol['epoch_utc']}")
    print(f"  chi2 / dof          : {sol['weighted_chi2']:.4f} / {sol['dof']}")
    print(f"  post-fit RADEC RMS  : {sol['rms_radec_arcsec']:.4f} arcsec")
    for pid, val, sig in zip(sol["parameter_ids"], sol["parameters"], sol["formal_sigma"]):
        print(f"  {pid:28s}: {val:18.6f} +/- {sig:.6f}")
    print(f"\n  Forecast written    : {out_dir / 'fit.forecast.csv'}")
    print(f"  Residuals written   : {out_dir / 'fit.residuals.csv'}")
    print(f"  Solution JSON       : {out_dir / 'fit.solution.json'}")
    if not args.skip_photometry:
        print("\n" + "=" * 74)
        print("[Step 3/3] Live Photometry Reduction & Spin Period (back-computed from Apsis orbit)")
        print("=" * 74)
        # Export a 22-day ephemeris starting at epoch_utc (2022-01-18..2022-02-09) to cover all Feb 6-8 photometry frames
        ephem_nml = out_dir / "phot_ephem.nml"
        ephem_csv = out_dir / "phot_ephem.csv"
        ephem_gcrs = out_dir / "phot_ephem.gcrs.csv"
        cfg = MODELS[args.model]
        ephem_lines = [
            "&cislunar",
            f"  epoch_utc = '{sol['epoch_utc']}'",
            "  state_frame = 'GCRS'",
            f"  state = {', '.join(repr(float(v)) for v in sol['parameters'][:6])}",
            "  ephemeris = 'DE442'",
            f"  srp_mode = '{cfg['srp_mode']}'",
            f"  mass_kg = {cfg['mass_kg']}",
            f"  eop_manifest = '{eop_man.as_posix()}'",
            "  span_days = 22.0",
            "  output_step_seconds = 60.0",
        ]
        if cfg["srp_mode"] == "cannonball":
            ephem_lines.append(f"  srp_area_m2 = {cfg['srp_area_m2']}")
            ephem_lines.append(f"  srp_reflectivity = {cfg['srp_reflectivity']}")
        else:
            if cfg["srp_table"]:
                ephem_lines.append(f"  srp_table_file = '{(ROOT / cfg['srp_table']).as_posix()}'")
            for pid, val in zip(sol["parameter_ids"], sol["parameters"]):
                if pid == "srp.cylinder_scale":
                    ephem_lines.append(f"  srp_cylinder_scale = {float(val)}")
                elif pid == "srp.spin_axis_ra_deg":
                    ephem_lines.append(f"  spin_axis_ra_deg = {float(val)}")
                elif pid == "srp.spin_axis_dec_deg":
                    ephem_lines.append(f"  spin_axis_dec_deg = {float(val)}")
        ephem_lines.append("/")
        ephem_nml.write_text("\n".join(ephem_lines) + "\n", encoding="utf-8")
        rf = subprocess.run(
            [
                str(exe), "--forecast", str(ephem_nml), "--regime", "cislunar",
                "--output", str(ephem_csv), "--gcrs-output", str(ephem_gcrs),
                "--data-root", str(REPO_ROOT),
            ],
            cwd=str(REPO_ROOT),
        )
        if rf.returncode != 0:
            return rf.returncode
        cmd_ph = [sys.executable, str(ROOT / "scripts" / "reproduce_period_photometry.py"), "--ephemeris", str(ephem_gcrs)]
        res = subprocess.run(cmd_ph, cwd=str(ROOT))
        if res.returncode != 0:
            return res.returncode

    print("\n  Note: Plotting is separate -> python scripts/reproduce_paper_figures.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
