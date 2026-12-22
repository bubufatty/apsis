#!/usr/bin/env python3
"""
Independently reproduce WE0913A rotational period analysis and phase-folded
differential photometry from the 209 Gaia DR3 photometric points:
  - Unaliased Lomb-Scargle periodogram on dense Xinglong 2.16 m (Feb 6) arc
  - Global 4-arc harmonic Fourier period scan (P_full = 179.805 s, P/2 = 89.903 s, R^2 = 0.890)
  - Per-station intrinsic phase-folded repeatability (sigma_fold)
  - Full-period fore-aft trough asymmetry on Xinglong 2.16 m (odd vs even half-cycles)

Usage:
  python scripts/reproduce_period_photometry.py
"""
import csv
import datetime as dt
import math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.signal import lombscargle

ROOT = Path(__file__).resolve().parents[1]
C_LIGHT_M_S = 299792458.0
RANGE_REF_KM = 1.0e5


def lambert_phase_function(phase_rad: float) -> float:
    return (math.sin(phase_rad) + (math.pi - phase_rad) * math.cos(phase_rad)) / math.pi


def reduce_photometry_row(row: dict) -> tuple[float, float, float]:
    """Compute emission time (clock + light-time) and distance+phase reduced magnitude live."""
    ep = dt.datetime.fromisoformat(row["utc"].strip()).replace(tzinfo=dt.timezone.utc)
    range_km = float(row["range_km"])
    light_time_s = (range_km * 1000.0) / C_LIGHT_M_S
    t_em_unix = ep.timestamp() + float(row["clock_corr_s"]) - light_time_s
    phi = lambert_phase_function(math.radians(float(row["phase_deg"])))
    mag_reduced = (
        float(row["mag_raw"])
        - 5.0 * math.log10(range_km / RANGE_REF_KM)
        + 2.5 * math.log10(phi)
    )
    return t_em_unix, mag_reduced, float(row["exposure_s"])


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
    all_rows = list(csv.DictReader((ROOT / "data/we0913a_unified_measurements.csv").open(encoding="utf-8")))
    rows = [r for r in all_rows if r["use_photometry"].strip().lower() == "true"]
    assert len(rows) == 209, f"Expected 209 photometry rows, got {len(rows)}"

    by_grp = defaultdict(list)
    reduced_pts = []
    max_dt_diff = 0.0
    max_dm_diff = 0.0
    for r in rows:
        t_em, mag_red, exp_s = reduce_photometry_row(r)
        if r.get("t_em_unix"):
            max_dt_diff = max(max_dt_diff, abs(t_em - float(r["t_em_unix"])))
        if r.get("mag_reduced"):
            max_dm_diff = max(max_dm_diff, abs(mag_red - float(r["mag_reduced"])))
        by_grp[r["group"]].append((t_em, mag_red, exp_s))
        reduced_pts.append(t_em)

    print(f"[0] Live Eq. 1 Photometry Reduction (clock + one-way light-time + range + Lambert phase):")
    print(f"    max |t_em - archived|   = {max_dt_diff:.6f} s")
    print(f"    max |mag_red - archived|= {max_dm_diff:.6f} mag\n")

    t0 = min(reduced_pts)
    data = {}
    for g, lst in by_grp.items():
        lst.sort(key=lambda x: x[0])
        data[g] = (
            np.array([x[0] - t0 for x in lst]),
            np.array([x[1] for x in lst]),
            np.array([x[2] for x in lst]),
        )

    print("=" * 72)
    print("WE0913A Differential Photometry & Rotational Period Verification (N=209)")
    print("=" * 72)

    # 1. Unaliased Lomb-Scargle on Xinglong 2.16 m (Feb 6)
    t_xl, m_xl, _ = data["xinglong20220206"]
    periods = np.linspace(20.0, 220.0, 4000)
    freqs = 2.0 * math.pi / periods
    pgram = lombscargle(t_xl, m_xl - m_xl.mean(), freqs, normalize=True)
    # Find dominant peak in [70, 110] s (P/2) and [35, 55] s (P/4)
    m_half = (periods >= 70.0) & (periods <= 110.0)
    m_qtr  = (periods >= 35.0) & (periods <= 55.0)
    p_half_ls = float(periods[m_half][np.argmax(pgram[m_half])])
    p_qtr_ls  = float(periods[m_qtr][np.argmax(pgram[m_qtr])])
    print(f"\n[1] Xinglong 2.16 m Lomb-Scargle Periodogram (N={len(t_xl)}):")
    print(f"    Dominant half-period peak P/2 = {p_half_ls:.2f} s (power={pgram[m_half].max():.3f})")
    print(f"    Second harmonic peak      P/4 = {p_qtr_ls:.2f} s (power={pgram[m_qtr].max():.3f})")

    # 2. Global 4-arc Fourier scan over P in [176, 184] s (Eq. 2 of manuscript)
    p_grid = np.linspace(176.0, 184.0, 8001)
    best_r2, best_p = -1.0, 0.0
    tss_total = sum(float(np.sum((m - m.mean()) ** 2)) for _, (_, m, _) in data.items())
    for p_try in p_grid:
        rss = 0.0
        for g, (t, m, _) in data.items():
            # Eq. (2): 2 harmonics of P/2 (i.e. k=1,2 at 4*pi*k/P)
            _, _, res = fit_fourier(t, m, p_try / 2.0, n_harm=2)
            rss += float(np.sum(res ** 2))
        r2 = 1.0 - rss / tss_total
        if r2 > best_r2:
            best_r2, best_p = r2, float(p_try)

    print(f"\n[2] Global 4-Arc Harmonic Fourier Period Scan (N=209):")
    print(f"    Best full spin period P_full = {best_p:.3f} s  (P/2 = {best_p/2.0:.3f} s)")
    print(f"    Global R^2                   = {best_r2:.4f}")
    assert abs(best_p - 179.805) < 0.05, f"Unexpected P_full={best_p}"
    assert abs(best_r2 - 0.890) < 0.01, f"Unexpected R^2={best_r2}"

    # 3. Intrinsic phase-folded repeatability (6-harmonic full-period Fourier residual)
    print(f"\n[3] Intrinsic Full-Period Repeatability (sigma_fold, 6 harmonics of P={best_p:.3f} s):")
    for g in ["xinglong20220206", "xinglong20220207", "xiaosuihe20220207", "nanshan_1m20220208"]:
        t, m, _ = data[g]
        nh = 4 if len(t) < 20 else 6
        _, _, res = fit_fourier(t, m, best_p, n_harm=nh)
        sig_fold = float(np.sqrt(np.mean(res ** 2)))
        amp = float(m.max() - m.min())
        print(f"    {g:20s} (N={len(t):2d}): sigma_fold = {sig_fold:.3f} mag, observed range = {amp:.2f} mag")

    # 4. Compare P/2 vs P_full folding on Xinglong 2.16 m (fore-aft asymmetry)
    _, _, res_half = fit_fourier(t_xl, m_xl, best_p / 2.0, n_harm=4)
    _, _, res_full = fit_fourier(t_xl, m_xl, best_p, n_harm=6)
    ph_grid = np.linspace(0.0, best_p, 1000)
    beta_f, _, _ = fit_fourier(t_xl, m_xl, best_p, n_harm=6)
    w = 2.0 * math.pi / best_p
    X_g = np.column_stack([np.ones_like(ph_grid)] +
                          [fn(k * w * ph_grid) for k in range(1, 7) for fn in (np.cos, np.sin)])
    curve = X_g @ beta_f
    m_min = curve.min()
    # Two half-cycle troughs (bright = low mag, faint trough = high mag)
    half1 = curve[:500].max() - m_min
    half2 = curve[500:].max() - m_min
    t1, t2 = sorted([float(half1), float(half2)])
    print(f"\n[4] Xinglong 2.16 m Fore-Aft Asymmetry Check:")
    print(f"    Symmetric P/2 folding RMS  = {float(np.sqrt(np.mean(res_half**2))):.3f} mag")
    print(f"    Full-period P folding RMS  = {float(np.sqrt(np.mean(res_full**2))):.3f} mag")
    print(f"    Odd vs. even trough depth  = {t1:.2f} vs. {t2:.2f} mag")
    print("\nALL PHOTOMETRY & ROTATIONAL PERIOD CHECKS PASSED!")


if __name__ == "__main__":
    main()
