#!/usr/bin/env python3
"""Zero-prior end-to-end WE0913A reproduction directly from raw observations.

Pipeline (pure calculation, NO hardcoded state vector, NO plotting):
  0. Pure angles-only Gauss IOD + 2-body fit on Jan 15-20 Bill Gray pseudo-MPEC obs ONLY.
  1. Differential photometry (use_photometry=true, 209 pts) -> spin period.
  2. Stage 1 Apsis cislunar OD (Cannonball) on the 111 Jan pseudo-MPEC obs from the IOD seed.
  3. Stage 2 Apsis cislunar OD (chosen SRP model) on all 296 obs (use_astrometry=true)
     -> fitted 6D state, SRP scale, spin axis (RA, Dec), Xinglong time bias, covariance, forecast.

For Figures 1-6, run separately: python scripts/reproduce_paper_figures.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import CartesianRepresentation, GCRS, ITRS
from astropy.time import Time
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parents[1]
TOOLS_DIR = REPO_ROOT / "tools"
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

from env_prep import build_eop_slice  # noqa: E402

MU_EARTH = 3.986004418e14  # m^3/s^2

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


def extract_from_unified_table(out_dir: Path) -> tuple[Path, Path, list[dict], int, int]:
    """Read the single unified measurement CSV and split by quality flags."""
    unified_path = ROOT / "data" / "we0913a_unified_measurements.csv"
    rows = list(csv.DictReader(unified_path.open("r", encoding="utf-8")))
    ast_rows = [r for r in rows if r["use_astrometry"].strip().lower() == "true"]
    pho_rows = [r for r in rows if r["use_photometry"].strip().lower() == "true"]
    mpec_rows = sorted([r for r in ast_rows if r["source"].strip() == "pseudo-MPEC"], key=lambda r: r["utc"])

    jan_csv = out_dir / "obs_jan_pseudo_mpec.csv"
    all_csv = out_dir / "obs_astrometry_296.csv"
    write_obs_csv(jan_csv, mpec_rows)
    write_obs_csv(all_csv, ast_rows)
    return jan_csv, all_csv, mpec_rows, len(ast_rows), len(pho_rows)


def compute_gauss_iod_from_mpec(mpec_rows: list[dict], sta_file: Path) -> tuple[str, list[float], float]:
    """Pure angles-only Gauss IOD + 2-body nonlinear LS strictly from Jan pseudo-MPEC obs."""
    sta_map = {
        r["code"]: np.array([float(r["x_m"]), float(r["y_m"]), float(r["z_m"])])
        for r in csv.DictReader(sta_file.open(encoding="utf-8"))
    }
    t0 = Time(mpec_rows[len(mpec_rows) // 2]["utc"], scale="utc")
    obs = []
    for r in mpec_rows:
        t = Time(r["utc"], scale="utc")
        p = sta_map[r["station"]]
        rep = CartesianRepresentation(p[0] * u.m, p[1] * u.m, p[2] * u.m)
        R = ITRS(rep, obstime=t).transform_to(GCRS(obstime=t)).cartesian.xyz.to_value(u.m)
        ra, dec = math.radians(float(r["ra_deg"])), math.radians(float(r["dec_deg"]))
        L = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
        obs.append(((t - t0).to_value(u.s), R, ra, dec, L))

    def gauss_triple(o1, o2, o3):
        t1, R1, _, _, L1 = o1
        t2, R2, _, _, L2 = o2
        t3, R3, _, _, L3 = o3
        tau1, tau3 = t1 - t2, t3 - t2
        tau = tau3 - tau1
        p1, p2, p3 = np.cross(L2, L3), np.cross(L1, L3), np.cross(L1, L2)
        D0 = float(np.dot(L1, p1))
        if abs(D0) < 1e-12:
            return None
        D = np.array([[np.dot(R, p) for p in (p1, p2, p3)] for R in (R1, R2, R3)])
        A = (1.0 / D0) * (-D[0, 1] * (tau3 / tau) + D[1, 1] + D[2, 1] * (-tau1 / tau))
        B = (1.0 / (6.0 * D0)) * (D[0, 1] * (tau3**2 - tau**2) * (tau3 / tau) + D[2, 1] * (tau**2 - tau1**2) * (-tau1 / tau))
        E = float(np.dot(R2, L2))
        roots = np.roots([1.0, 0.0, -(A**2 + 2 * A * E + float(np.dot(R2, R2))), 0.0, 0.0, -2 * MU_EARTH * B * (A + E), 0.0, 0.0, -(MU_EARTH**2) * (B**2)])
        cands = [float(rt.real) for rt in roots if abs(rt.imag) < 1e-5 * abs(rt.real) and rt.real > 2e7]
        if not cands:
            return None
        r2_m = max(cands)
        u_ = MU_EARTH / (r2_m**3)
        c1 = (tau3 / tau) * (1.0 + u_ * (tau**2 - tau3**2) / 6.0)
        c3 = (-tau1 / tau) * (1.0 + u_ * (tau**2 - tau1**2) / 6.0)
        rho1 = (-D[0, 0] + D[1, 0] / c1 - D[2, 0] * (c3 / c1)) / D0
        rho2 = (-c1 * D[0, 1] + D[1, 1] - c3 * D[2, 1]) / D0
        rho3 = (-D[0, 2] * (c1 / c3) + D[1, 2] / c3 - D[2, 2]) / D0
        if min(rho1, rho2, rho3) <= 0:
            return None
        r1, r2, r3 = R1 + rho1 * L1, R2 + rho2 * L2, R3 + rho3 * L3
        f1, g1 = 1.0 - 0.5 * u_ * tau1**2, tau1 - u_ * tau1**3 / 6.0
        f3, g3 = 1.0 - 0.5 * u_ * tau3**2, tau3 - u_ * tau3**3 / 6.0
        v2 = (-f3 * r1 + f1 * r3) / (f1 * g3 - f3 * g1)
        return t2, r2, v2

    i2 = len(obs) // 2
    seed = None
    for d in (20, 30, 15, 40):
        res = gauss_triple(obs[max(0, i2 - d)], obs[i2], obs[min(len(obs) - 1, i2 + d)])
        if res is not None:
            seed = res
            break
    if seed is None:
        raise RuntimeError("Gauss angles-only IOD failed to find a valid root from Jan pseudo-MPEC observations.")

    t_mid, r_init, v_init = seed
    ts = np.array([o[0] - t_mid for o in obs])
    scale = np.array([1e6, 1e6, 1e6, 100.0, 100.0, 100.0])

    def rhs(_t, y):
        r = y[:3]
        return np.concatenate([y[3:], -MU_EARTH * r / (np.linalg.norm(r) ** 3)])

    def resid(u_vec):
        y0 = u_vec * scale
        sb = solve_ivp(rhs, (0.0, float(ts.min())), y0, dense_output=True, rtol=1e-9, atol=1e-9)
        sf = solve_ivp(rhs, (0.0, float(ts.max())), y0, dense_output=True, rtol=1e-9, atol=1e-9)
        out_r = []
        for tk, R, ra, dec, _ in obs:
            y = sb.sol(tk - t_mid) if tk < t_mid else sf.sol(tk - t_mid)
            rho = y[:3] - R
            rn = float(np.linalg.norm(rho))
            ra_c, dec_c = math.atan2(rho[1], rho[0]), math.asin(np.clip(rho[2] / rn, -1.0, 1.0))
            out_r.append((((ra_c - ra + math.pi) % (2.0 * math.pi)) - math.pi) * math.cos(dec) * 206265.0)
            out_r.append((dec_c - dec) * 206265.0)
        return np.array(out_r)

    ls = least_squares(resid, np.concatenate([r_init, v_init]) / scale, method="trf")
    y_fit = [float(x) for x in (ls.x * scale)]
    rms_arcsec = float(np.sqrt(np.mean(ls.fun**2)))
    ep_iod = (t0 + t_mid * u.s).isot
    return ep_iod, y_fit, rms_arcsec


def write_namelist(
    path: Path,
    epoch_utc: str,
    state_gcrs: list[float],
    init_source: str,
    model_key: str,
    eop_manifest: Path,
    sta_file: Path,
    obs_csv: Path,
    forecast_days: float,
    use_time_bias: bool,
) -> None:
    cfg = MODELS[model_key]
    lines = [
        "&cislunar_od",
        f"  epoch_utc = '{epoch_utc}'",
        "  state_frame = 'GCRS'",
        f"  state = {', '.join(repr(float(v)) for v in state_gcrs)}",
        "  ephemeris = 'DE442'",
        f"  srp_mode = '{cfg['srp_mode']}'",
        f"  mass_kg = {cfg['mass_kg']}",
        f"  eop_manifest = '{eop_manifest.as_posix()}'",
        f"  initial_state_source = '{init_source}'",
        f"  initial_state_cutoff_utc = '{epoch_utc}'",
        "  initial_state_from_arc_observations = .true.",
        f"  station_file = '{sta_file.as_posix()}'",
        f"  observation_file = '{obs_csv.as_posix()}'",
        f"  forecast_days = {forecast_days}",
        "  output_step_seconds = 60.0",
    ]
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
    parser.add_argument("--forecast-days", type=float, default=45.5, help="Days to propagate from IOD epoch (default: 45.5 through 2022-03-04 lunar impact)")
    parser.add_argument("--skip-photometry", action="store_true", help="Skip photometry period scan")
    args = parser.parse_args()

    out_dir = (args.output or (ROOT / "runs" / args.model)).resolve()
    if (out_dir / "fit.solution.json").exists():
        print(f"ERROR: {out_dir / 'fit.solution.json'} already exists. Choose a new --output directory.", file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)
    sta_file = ROOT / "data" / "stations" / "we0913a_stations_wgs84.csv"

    print("=" * 74)
    print("[Input] Loading single unified table: data/we0913a_unified_measurements.csv")
    jan_csv, all_csv, mpec_rows, n_ast, n_pho = extract_from_unified_table(out_dir)
    print(f"  use_astrometry=true : {n_ast} rows ({len(mpec_rows)} Bill Gray pseudo-MPEC + {n_ast - len(mpec_rows)} domestic Gaia DR3)")
    print(f"  use_photometry=true : {n_pho} rows (domestic Gaia DR3)")

    if not args.skip_photometry:
        print("\n" + "=" * 74)
        print("[Step 1/4] Photometry -> Rotational Period (from unified table flag use_photometry=true)")
        print("=" * 74)
        res = subprocess.run([sys.executable, str(ROOT / "scripts" / "reproduce_period_photometry.py")], cwd=str(ROOT))
        if res.returncode != 0:
            return res.returncode

    print("\n" + "=" * 74)
    print("[Step 2/4] Zero-prior Gauss angles-only IOD (Jan 15-20 pseudo-MPEC ONLY)")
    print("=" * 74)
    ep_iod, state_iod, rms_iod = compute_gauss_iod_from_mpec(mpec_rows, sta_file)
    print(f"  IOD epoch   : {ep_iod}")
    print(f"  2-body RMS  : {rms_iod:.2f} arcsec  (|r| = {np.linalg.norm(state_iod[:3]) / 1e3:.1f} km)")

    exe = find_apsis_exe()
    eop_man = build_eop_slice(REPO_ROOT, out_dir, 59590, 59650, prefer_finals2000a=True)

    print("\n" + "=" * 74)
    print("[Step 3/4] Stage-1 Apsis OD (Cannonball, 111 Jan pseudo-MPEC obs)")
    print("=" * 74)
    nml1 = out_dir / "stage1_jan_cannonball.nml"
    write_namelist(nml1, ep_iod, state_iod, "gauss_angles_only_iod_jan_pseudo_mpec", "cannonball", eop_man, sta_file, jan_csv, 0.0, False)
    r1 = subprocess.run([str(exe), "--od", str(nml1), "--regime", "cislunar", "--output", str(out_dir / "stage1"), "--data-root", str(REPO_ROOT)], cwd=str(REPO_ROOT))
    if r1.returncode != 0:
        return r1.returncode
    s1 = json.loads((out_dir / "stage1.solution.json").read_text(encoding="utf-8"))
    print(f"  Stage-1 chi2/dof = {s1['weighted_chi2']:.3f} / {s1['dof']}, RMS = {s1['rms_radec_arcsec']:.4f} arcsec")

    print("\n" + "=" * 74)
    print(f"[Step 4/4] Stage-2 Apsis OD ({args.model}, all {n_ast} obs)")
    print("=" * 74)
    nml2 = out_dir / f"stage2_{args.model}.nml"
    write_namelist(
        nml2, s1["epoch_utc"], s1["parameters"][:6],
        "stage1_jan_pseudo_mpec_cannonball_od", args.model,
        eop_man, sta_file, all_csv, args.forecast_days, True,
    )
    r2 = subprocess.run([str(exe), "--od", str(nml2), "--regime", "cislunar", "--output", str(out_dir / "fit"), "--data-root", str(REPO_ROOT)], cwd=str(REPO_ROOT))
    if r2.returncode != 0:
        return r2.returncode

    sol = json.loads((out_dir / "fit.solution.json").read_text(encoding="utf-8"))
    print("\n" + "=" * 74)
    print("Solved Orbit & Spin Axis Summary (zero hardcoded state prior)")
    print("=" * 74)
    print(f"  epoch_utc           : {sol['epoch_utc']}")
    print(f"  chi2 / dof          : {sol['weighted_chi2']:.4f} / {sol['dof']}")
    print(f"  post-fit RADEC RMS  : {sol['rms_radec_arcsec']:.4f} arcsec")
    for pid, val, sig in zip(sol["parameter_ids"], sol["parameters"], sol["formal_sigma"]):
        print(f"  {pid:28s}: {val:18.6f} +/- {sig:.6f}")
    print(f"\n  Forecast written    : {out_dir / 'fit.forecast.csv'}")
    print(f"  Residuals written   : {out_dir / 'fit.residuals.csv'}")
    print(f"  Solution JSON       : {out_dir / 'fit.solution.json'}")
    print("\n  Note: Plotting is separate -> python scripts/reproduce_paper_figures.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
