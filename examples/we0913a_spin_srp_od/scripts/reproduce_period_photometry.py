#!/usr/bin/env python3
"""
Independently reproduce WE0913A rotational period analysis and phase-folded
differential photometry from the 209 Gaia DR3 photometric points:
  - Live Eq. 1 reduction: clock correction, one-way light-time, range scaling, Lambert phase function
  - When --ephemeris <fit.forecast.csv> is given, range_km, light_time_s, and phase_deg are
    back-computed live from the solved Apsis trajectory + station WGS84 coords + astropy Sun
  - Unaliased Lomb-Scargle periodogram on dense Xinglong 2.16 m (Feb 6) arc
  - Global 4-arc harmonic Fourier period scan (P_full = 179.804 s, P/2 = 89.902 s, R^2 = 0.890)
  - Per-station intrinsic phase-folded repeatability (sigma_fold)
  - Full-period fore-aft trough asymmetry on Xinglong 2.16 m (odd vs even half-cycles)

Usage:
  python scripts/reproduce_period_photometry.py
  python scripts/reproduce_period_photometry.py --ephemeris runs/cz3c_eng/fit.forecast.csv
"""
import argparse
import csv
import datetime as dt
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.signal import lombscargle

ROOT = Path(__file__).resolve().parents[1]
C_LIGHT_M_S = 299792458.0
RANGE_REF_KM = 1.0e5


def lambert_phase_function(phase_rad: float) -> float:
    return (math.sin(phase_rad) + (math.pi - phase_rad) * math.cos(phase_rad)) / math.pi


def load_ephemeris_interpolator(ephem_csv: Path):
    """Build a CubicHermiteSpline for geocentric (x, y, z) [m] from Apsis forecast/GCRS CSV."""
    ts, pos, vel = [], [], []
    with ephem_csv.open("r", encoding="utf-8") as f:
        lines = (ln for ln in f if ln.strip() and not ln.lstrip().startswith("#"))
        reader = csv.DictReader(lines)
        cols = set(reader.fieldnames or [])
        if {"rx_m", "ry_m", "rz_m", "ux_m_s", "uy_m_s", "uz_m_s"} <= cols:
            pkeys, vkeys = ("rx_m", "ry_m", "rz_m"), ("ux_m_s", "uy_m_s", "uz_m_s")
        elif {"x_gcrs_m", "y_gcrs_m", "z_gcrs_m", "vx_gcrs_m_s", "vy_gcrs_m_s", "vz_gcrs_m_s"} <= cols:
            pkeys, vkeys = ("x_gcrs_m", "y_gcrs_m", "z_gcrs_m"), ("vx_gcrs_m_s", "vy_gcrs_m_s", "vz_gcrs_m_s")
        elif {"x_m", "y_m", "z_m", "vx_m_s", "vy_m_s", "vz_m_s"} <= cols:
            pkeys, vkeys = ("x_m", "y_m", "z_m"), ("vx_m_s", "vy_m_s", "vz_m_s")
        else:
            raise KeyError(f"Unrecognized ephemeris CSV columns: {sorted(cols)}")
        for r in reader:
            ep = dt.datetime.fromisoformat(r["utc"].strip().replace("Z", "+00:00"))
            if ep.tzinfo is None:
                ep = ep.replace(tzinfo=dt.timezone.utc)
            ts.append(ep.timestamp())
            pos.append([float(r[pkeys[0]]), float(r[pkeys[1]]), float(r[pkeys[2]])])
            vel.append([float(r[vkeys[0]]), float(r[vkeys[1]]), float(r[vkeys[2]])])
    t_arr = np.array(ts, dtype=float)
    order = np.argsort(t_arr)
    t_arr = t_arr[order]
    p_arr = np.array(pos, dtype=float)[order]
    v_arr = np.array(vel, dtype=float)[order]
    t0 = t_arr[0]
    spline = CubicHermiteSpline(t_arr - t0, p_arr, v_arr, axis=0)
    return t0, float(t_arr[0]), float(t_arr[-1]), spline


def backcompute_geometry(rows: list[dict], ephem_csv: Path) -> dict[int, tuple[float, float, float]]:
    """Compute (range_km, light_time_s, phase_deg) live from Apsis orbit + WGS84 stations + Sun."""
    from astropy import units as u
    from astropy.coordinates import CartesianRepresentation, GCRS, ITRS, get_sun
    from astropy.time import Time

    t0, t_min, t_max, spline = load_ephemeris_interpolator(ephem_csv)
    sta_map = {
        r["code"]: np.array([float(r["x_m"]), float(r["y_m"]), float(r["z_m"])])
        for r in csv.DictReader((ROOT / "data/stations/we0913a_stations_wgs84.csv").open(encoding="utf-8"))
    }
    geom: dict[int, tuple[float, float, float]] = {}
    for idx, row in enumerate(rows):
        ep = dt.datetime.fromisoformat(row["utc"].strip()).replace(tzinfo=dt.timezone.utc)
        t_rx = ep.timestamp() + float(row["clock_corr_s"])
        if not (t_min <= t_rx <= t_max):
            raise ValueError(
                f"Photometry epoch {row['utc']} is outside ephemeris span "
                f"[{dt.datetime.fromtimestamp(t_min, dt.timezone.utc).isoformat()} .. "
                f"{dt.datetime.fromtimestamp(t_max, dt.timezone.utc).isoformat()}]"
            )
        t_ast = Time(t_rx, format="unix", scale="utc")
        p_itrf = sta_map[row["station"].strip().upper()]
        r_sta = (
            ITRS(CartesianRepresentation(p_itrf[0] * u.m, p_itrf[1] * u.m, p_itrf[2] * u.m), obstime=t_ast)
            .transform_to(GCRS(obstime=t_ast))
            .cartesian.xyz.to_value(u.m)
        )
        # Iterate one-way light time
        lt = 0.0
        for _ in range(4):
            r_sc = np.asarray(spline((t_rx - lt) - t0), dtype=float)
            rho = r_sc - r_sta
            range_m = float(np.linalg.norm(rho))
            lt = range_m / C_LIGHT_M_S

        # Solar phase angle: angle at spacecraft between Sun and observer
        t_em = Time(t_rx - lt, format="unix", scale="utc")
        r_sun = get_sun(t_em).transform_to(GCRS(obstime=t_em)).cartesian.xyz.to_value(u.m)
        u_sc_to_sun = r_sun - r_sc
        u_sc_to_obs = r_sta - r_sc
        cos_ph = float(
            np.clip(
                np.dot(u_sc_to_sun, u_sc_to_obs) / (np.linalg.norm(u_sc_to_sun) * np.linalg.norm(u_sc_to_obs)),
                -1.0,
                1.0,
            )
        )
        phase_deg = math.degrees(math.acos(cos_ph))
        geom[idx] = (range_m / 1000.0, lt, phase_deg)
    return geom


def reduce_photometry_row(row: dict, override_geom: tuple[float, float, float] | None = None):
    """Compute emission time (clock + light-time) and distance+phase reduced magnitude live."""
    ep = dt.datetime.fromisoformat(row["utc"].strip()).replace(tzinfo=dt.timezone.utc)
    if override_geom is not None:
        range_km, light_time_s, phase_deg = override_geom
    else:
        range_km = float(row["range_km"])
        light_time_s = (range_km * 1000.0) / C_LIGHT_M_S
        phase_deg = float(row["phase_deg"])
    t_em_unix = ep.timestamp() + float(row["clock_corr_s"]) - light_time_s
    phi = lambert_phase_function(math.radians(phase_deg))
    mag_reduced = (
        float(row["mag_raw"])
        - 5.0 * math.log10(range_km / RANGE_REF_KM)
        + 2.5 * math.log10(phi)
    )
    return t_em_unix, mag_reduced, float(row["exposure_s"]), range_km, light_time_s, phase_deg


def fit_fourier(t: np.ndarray, y: np.ndarray, period: float, n_harm: int):
    w = 2.0 * math.pi / period
    cols = [np.ones_like(t)]
    for k in range(1, n_harm + 1):
        cols.append(np.cos(k * w * t))
        cols.append(np.sin(k * w * t))
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ beta
    res = y - pred
    return beta, pred, res


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--ephemeris",
        type=Path,
        default=None,
        help="Optional Apsis forecast CSV (e.g. runs/cz3c_eng/fit.forecast.csv) to back-compute range_km, light_time_s, and phase_deg live",
    )
    args = parser.parse_args()

    all_rows = list(csv.DictReader((ROOT / "data/we0913a_unified_measurements.csv").open(encoding="utf-8")))
    rows = [r for r in all_rows if r["use_photometry"].strip().lower() == "true"]
    assert len(rows) == 209, f"Expected 209 photometry rows, got {len(rows)}"

    geom_map = None
    if args.ephemeris is not None:
        geom_map = backcompute_geometry(rows, args.ephemeris.resolve())

    by_grp = defaultdict(list)
    reduced_pts = []
    max_dr = max_dlt = max_dph = max_dt = max_dm = 0.0
    for idx, r in enumerate(rows):
        ov = geom_map[idx] if geom_map is not None else None
        t_em, mag_red, exp_s, r_km, lt_s, ph_deg = reduce_photometry_row(r, ov)
        if r.get("range_km"):
            max_dr = max(max_dr, abs(r_km - float(r["range_km"])))
        if r.get("light_time_s"):
            max_dlt = max(max_dlt, abs(lt_s - float(r["light_time_s"])))
        if r.get("phase_deg"):
            max_dph = max(max_dph, abs(ph_deg - float(r["phase_deg"])))
        if r.get("t_em_unix"):
            max_dt = max(max_dt, abs(t_em - float(r["t_em_unix"])))
        if r.get("mag_reduced"):
            max_dm = max(max_dm, abs(mag_red - float(r["mag_reduced"])))
        by_grp[r["group"]].append((t_em, mag_red, exp_s))
        reduced_pts.append(t_em)

    src_label = f"LIVE from Apsis orbit ({args.ephemeris.name})" if geom_map is not None else "Eq. 1 from table range/phase"
    print(f"[0] Photometry Reduction [{src_label}]:")
    if geom_map is not None:
        print(f"    max |range_km - archived|   = {max_dr:.4f} km")
        print(f"    max |light_time - archived| = {max_dlt:.6f} s")
        print(f"    max |phase_deg - archived|  = {max_dph:.4f} deg")
    print(f"    max |t_em - archived|       = {max_dt:.6f} s")
    print(f"    max |mag_red - archived|    = {max_dm:.6f} mag\n")

    t0 = min(reduced_pts)
    data = {}
    for g, pts in by_grp.items():
        pts.sort(key=lambda x: x[0])
        t = np.array([p[0] - t0 for p in pts])
        m = np.array([p[1] for p in pts])
        e = np.array([p[2] for p in pts])
        data[g] = (t, m, e)

    print("=" * 72)
    print("WE0913A Differential Photometry & Rotational Period Verification (N=209)")
    print("=" * 72)

    # 1. Lomb-Scargle periodogram on dense Xinglong 2.16 m arc
    t_xl, m_xl, _ = data["xinglong20220206"]
    periods_ls = np.linspace(30.0, 220.0, 4000)
    ang_freqs = 2.0 * math.pi / periods_ls
    power = lombscargle(t_xl, m_xl - np.mean(m_xl), ang_freqs, normalize=True)
    mask_half = (periods_ls >= 75.0) & (periods_ls <= 110.0)
    p_ls_half = float(periods_ls[mask_half][np.argmax(power[mask_half])])
    mask_qtr = (periods_ls >= 38.0) & (periods_ls <= 55.0)
    p_ls_qtr = float(periods_ls[mask_qtr][np.argmax(power[mask_qtr])])
    print(f"\n[1] Xinglong 2.16 m Lomb-Scargle Periodogram (N={len(t_xl)}):")
    print(f"    Dominant half-period peak P/2 = {p_ls_half:.2f} s (power={power[mask_half].max():.3f})")
    print(f"    Second harmonic peak      P/4 = {p_ls_qtr:.2f} s (power={power[mask_qtr].max():.3f})")
    assert abs(p_ls_half - 89.4) < 2.0, f"Unexpected LS P/2: {p_ls_half}"

    # 2. Global 4-arc harmonic Fourier period scan around P_full ~ 179.8 s
    grid = np.linspace(179.4, 180.2, 801)
    best_p, best_rss = None, 1e30
    total_ss = sum(float(np.sum((m - np.mean(m)) ** 2)) for _, m, _ in data.values())
    for p in grid:
        rss = 0.0
        for g, (t, m, _) in data.items():
            nh = 6 if len(t) >= 20 else 3
            _, _, res = fit_fourier(t, m, float(p), nh)
            rss += float(np.sum(res ** 2))
        if rss < best_rss:
            best_rss, best_p = rss, float(p)
    r2 = 1.0 - best_rss / total_ss
    print(f"\n[2] Global 4-Arc Harmonic Fourier Period Scan (N=209):")
    print(f"    Best full spin period P_full = {best_p:.3f} s  (P/2 = {best_p / 2.0:.3f} s)")
    print(f"    Global R^2                   = {r2:.4f}")
    assert abs(best_p - 179.805) < 0.05, f"Unexpected global P_full: {best_p}"
    assert r2 > 0.88, f"Unexpected R^2: {r2}"

    # 3. Per-arc phase-folded repeatability (sigma_fold)
    print(f"\n[3] Intrinsic Full-Period Repeatability (sigma_fold, 6 harmonics of P={best_p:.3f} s):")
    for g in ["xinglong20220206", "xinglong20220207", "xiaosuihe20220207", "nanshan_1m20220208"]:
        t, m, _ = data[g]
        nh = 6 if len(t) >= 20 else 3
        _, _, res = fit_fourier(t, m, best_p, nh)
        sigma = float(np.sqrt(np.mean(res ** 2)))
        amp = float(np.max(m) - np.min(m))
        print(f"    {g:20s} (N={len(t):2d}): sigma_fold = {sigma:.3f} mag, observed range = {amp:.2f} mag")

    # 4. Odd vs even trough asymmetry on Xinglong 2.16 m
    _, pred_half, res_half = fit_fourier(t_xl, m_xl, best_p / 2.0, 6)
    _, pred_full, res_full = fit_fourier(t_xl, m_xl, best_p, 6)
    rms_half = float(np.sqrt(np.mean(res_half ** 2)))
    rms_full = float(np.sqrt(np.mean(res_full ** 2)))
    phase_xl = ((t_xl / best_p) % 1.0)
    h1 = m_xl[phase_xl < 0.5]
    h2 = m_xl[phase_xl >= 0.5]
    print(f"\n[4] Xinglong 2.16 m Fore-Aft Asymmetry Check:")
    print(f"    Symmetric P/2 folding RMS  = {rms_half:.3f} mag")
    print(f"    Full-period P folding RMS  = {rms_full:.3f} mag")
    print(f"    Odd vs. even trough depth  = {np.max(h1)-np.min(h1):.2f} vs. {np.max(h2)-np.min(h2):.2f} mag")
    assert rms_full < rms_half, "Full period P must beat half-period P/2"

    print("\nALL PHOTOMETRY & ROTATIONAL PERIOD CHECKS PASSED!")


if __name__ == "__main__":
    main()
