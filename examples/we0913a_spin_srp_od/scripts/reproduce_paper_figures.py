#!/usr/bin/env python3
"""
Reproduce publication-quality Figures 1, 2, 3, 4, 5, and 6 of:
  "Spin-Axis-Resolved Solar Radiation Pressure Orbit Determination of Lunar Impactor WE0913A"
directly from the archived CSV/JSON datasets in this repository.

Usage:
  python scripts/reproduce_paper_figures.py
Outputs are written to ./reproduced_figures/
"""
import csv
import json
import math
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
import numpy as np
from scipy.signal import lombscargle

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "reproduced_figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "axes.titlesize": 8.8,
    "axes.labelsize": 8.2,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 6.4,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.3,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.05,
    "pdf.fonttype": 42,
})

C_BLUE, C_VERM, C_GREEN, C_PURP = "#0072B2", "#D55E00", "#009E73", "#CC79A7"
C_AMBER, C_SKY, C_DARK, C_GRAY = "#E69F00", "#56B4E9", "#222222", "#777777"
LROC_LAT, LROC_LON, R_MOON = 5.226, 234.486, 1737.4
P_FULL = 179.805


def parse_utc(s: str) -> float:
    s = s.strip().replace("Z", "")
    if "." in s:
        a, b = s.split(".")
        s = a + "." + (b + "000000")[:6]
    return datetime.fromisoformat(s).replace(tzinfo=timezone.utc).timestamp()


def sun_unit_vec(jd: float) -> np.ndarray:
    n = jd - 2451545.0
    L = math.radians((280.460 + 0.9856474 * n) % 360.0)
    g = math.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + math.radians(1.915 * math.sin(g) + 0.020 * math.sin(2.0 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    v = np.array([math.cos(lam), math.cos(eps) * math.sin(lam), math.sin(eps) * math.sin(lam)])
    return v / np.linalg.norm(v)


def radec_to_vec(ra_deg: float, dec_deg: float) -> np.ndarray:
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])


def lamb_phi(a: float) -> float:
    return (math.sin(a) + (math.pi - a) * math.cos(a)) / math.pi


def latlon_to_en(lat: float, lon: float):
    dn = math.radians(lat - LROC_LAT) * R_MOON
    de = math.radians(lon - LROC_LON) * R_MOON * math.cos(math.radians(LROC_LAT))
    return de, dn


def load_srp(fn: str):
    d = np.loadtxt(ROOT / "models_3d/srp_tables" / fn, delimiter=",", skiprows=2)
    return d[:, 0], d[:, 1], d[:, 2]


def main():
    t_ref0 = parse_utc("2022-01-15T00:00:00")
    sol_cb   = json.loads((ROOT / "results/solutions/cannonball.solution.json").read_text())
    sol_emp  = json.loads((ROOT / "results/solutions/constant_rtn.solution.json").read_text())
    sol_ld4  = json.loads((ROOT / "results/solutions/LD4_s25d55.solution.json").read_text())
    sol_cz_j = json.loads((ROOT / "results/solutions/cz3c_3d_eng_joint.solution.json").read_text())
    sol_f9_j = json.loads((ROOT / "results/solutions/f9_3d_opt_joint.solution.json").read_text())
    v7       = json.loads((ROOT / "results/summary_v7_od.json").read_text())
    dem      = json.loads((ROOT / "results/sldem2015_impacts_v7.json").read_text())["cases"]
    covs     = json.loads((ROOT / "results/covariance_ellipses.json").read_text())
    tb_xl06  = float(sol_ld4["parameters"][9])

    # ------------------------------------------------------------------
    # FIG 1: 48-Day Cislunar Trajectory & Observability
    # ------------------------------------------------------------------
    traj_rows = list(csv.DictReader([l for l in (ROOT / "results/forecasts/we0913a_48d_gcrs.csv").read_text().splitlines() if l.strip() and not l.startswith("#")]))
    t_tr = np.array([parse_utc(r["utc"]) for r in traj_rows])
    d_tr = (t_tr - t_ref0) / 86400.0
    xyz_tr = np.array([[float(list(r.values())[2]), float(list(r.values())[3]), float(list(r.values())[4])] for r in traj_rows]) / 1e3
    r_tr = np.linalg.norm(xyz_tr, axis=1)

    elongs, phases, mags = [], [], []
    for ti, pos in zip(t_tr, xyz_tr):
        jd = ti / 86400.0 + 2440587.5
        s_u = sun_unit_vec(jd); o_u = pos / np.linalg.norm(pos)
        el = math.degrees(math.acos(np.clip(float(np.dot(s_u, o_u)), -1.0, 1.0)))
        ph = math.degrees(math.acos(np.clip(float(np.dot(s_u, -o_u)), -1.0, 1.0)))
        elongs.append(el); phases.append(ph)
        phi0 = lamb_phi(math.radians(129.3))
        mags.append(15.8 + 5.0 * math.log10(np.linalg.norm(pos) / 3.24e5) - 2.5 * math.log10(max(lamb_phi(math.radians(ph)) / phi0, 1e-6)))
    elongs, phases, mags = np.array(elongs), np.array(phases), np.array(mags)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.9))
    ax = axes[0, 0]
    ax.plot(xyz_tr[:, 0] / 1e5, xyz_tr[:, 1] / 1e5, color=C_BLUE, lw=1.35, label="WE0913A trajectory")
    ax.scatter([0], [0], s=42, color=C_GREEN, edgecolor="k", zorder=8, label="Earth")
    m_jan = (d_tr >= 0.75) & (d_tr <= 5.78); m_feb = (d_tr >= 22.45) & (d_tr <= 24.62)
    ax.plot(xyz_tr[m_jan, 0] / 1e5, xyz_tr[m_jan, 1] / 1e5, color=C_SKY, lw=2.8, label="Jan 15–20 (public)")
    ax.plot(xyz_tr[m_feb, 0] / 1e5, xyz_tr[m_feb, 1] / 1e5, color=C_AMBER, lw=3.0, label="Feb 6–8 (China)")
    ax.scatter([xyz_tr[-1, 0] / 1e5], [xyz_tr[-1, 1] / 1e5], s=58, marker="*", color=C_VERM, edgecolor="k", zorder=9, label="Lunar impact (Mar 4)")
    ax.set_xlabel(r"$X_{\mathrm{GCRS}}$ ($10^5$ km)"); ax.set_ylabel(r"$Y_{\mathrm{GCRS}}$ ($10^5$ km)")
    ax.set_title("(a) 48-Day Geocentric GCRS Trajectory")
    ax.set_aspect("equal", "datalim"); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower left", fontsize=6.1, framealpha=0.9)

    ax = axes[0, 1]
    ax.axvspan(0.75, 5.78, color=C_SKY, alpha=0.22, label="Public Jan arc")
    ax.axvspan(22.45, 24.62, color=C_AMBER, alpha=0.28, label="Chinese Feb 6–8")
    ax.plot(d_tr, r_tr / 1e5, color=C_BLUE, lw=1.45)
    ax.axvline(d_tr[-1], color=C_VERM, ls="--", lw=0.9, label="Lunar impact")
    ax.set_xlabel("Days since 2022-01-15 00:00 UTC"); ax.set_ylabel(r"Geocentric range $r_\oplus$ ($10^5$ km)")
    ax.set_title(f"(b) Geocentric Distance (Apogee {r_tr.max()/1e5:.2f}" + r"$\times 10^5$ km)")
    ax.set_xlim(0, 50); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper left", fontsize=6.2, framealpha=0.9)

    ax = axes[1, 0]
    ax.axvspan(0.75, 5.78, color=C_SKY, alpha=0.22); ax.axvspan(22.45, 24.62, color=C_AMBER, alpha=0.28)
    ax.axhspan(0, 35, color=C_VERM, alpha=0.12, label="Daytime/twilight blind zone (<35°)")
    ax.plot(d_tr, elongs, color=C_DARK, lw=1.4); ax.axvline(d_tr[-1], color=C_VERM, ls="--", lw=0.9)
    ax.set_xlabel("Days since 2022-01-15 00:00 UTC"); ax.set_ylabel("Solar Elongation (deg)")
    ax.set_title(f"(c) Solar Elongation (Minimum {elongs.min():.1f}°)")
    ax.set_xlim(0, 50); ax.set_ylim(0, 185); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper right", fontsize=6.2, framealpha=0.9)

    ax = axes[1, 1]
    ax.axvspan(0.75, 5.78, color=C_SKY, alpha=0.22); ax.axvspan(22.45, 24.62, color=C_AMBER, alpha=0.28)
    l1, = ax.plot(d_tr, mags, color=C_BLUE, lw=1.4, label="Est. apparent G mag")
    ax.invert_yaxis(); ax.set_ylim(23.5, 11.5)
    ax.set_xlabel("Days since 2022-01-15 00:00 UTC"); ax.set_ylabel("Estimated G Magnitude (inv.)", color=C_BLUE)
    ax2 = ax.twinx()
    l2, = ax2.plot(d_tr, phases, color=C_VERM, ls="--", lw=1.1, alpha=0.85, label="Solar phase angle")
    ax2.set_ylabel("Solar Phase Angle (deg)", color=C_VERM); ax2.set_ylim(0, 185)
    ax.set_title("(d) Apparent Brightness & Phase Angle")
    ax.set_xlim(0, 50); ax.grid(True, ls=":", alpha=0.4)
    ax.legend(handles=[l1, l2], loc="lower left", fontsize=6.2, framealpha=0.9)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig1_cislunar_trajectory.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIG 2: Astrometry Residuals (296 obs)
    # ------------------------------------------------------------------
    all_rows = list(csv.DictReader((ROOT / "data/we0913a_unified_measurements.csv").open(encoding="utf-8")))
    obs_rows = [r for r in all_rows if r["use_astrometry"].strip().lower() == "true"]
    res_cb   = list(csv.DictReader((ROOT / "results/residuals/cannonball.residuals.csv").open(encoding="utf-8")))
    res_sc   = list(csv.DictReader((ROOT / "results/residuals/cz3c_3d_eng_joint.residuals.csv").open(encoding="utf-8")))
    g_cb, g_sc = defaultdict(list), defaultdict(list)
    for o, rc, rs in zip(obs_rows, res_cb, res_sc):
        g_cb[o["group"]].append((float(rc["res1"]), float(rc["res2"])))
        g_sc[o["group"]].append((float(rs["res1"]), float(rs["res2"])))

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.1))
    for (ax, grp, title, xlim, ylim, col, mk) in [
        (axes[0, 0], "pseudo-MPEC", "(a) Public Optical Archive (Jan 15–20, N=111)", (-3.5, 3.5), (-3.8, 3.5), C_BLUE, "x"),
        (axes[0, 1], "xinglong20220206", "(b) Xinglong 2.16 m, Feb 6 (N=72, bias solved)", (-0.85, 0.85), (-0.92, 0.92), C_GREEN, "o"),
        (axes[1, 1], "nanshan_1m20220208", r"(d) Nanshan 1 m, Feb 8 ($N=49$, $\mathrm{DR3\_TMPL1D}$)", (-4.5, 4.5), (-4.8, 4.5), C_PURP, "D"),
    ]:
        ac, as_ = np.array(g_cb[grp]), np.array(g_sc[grp])
        ax.scatter(ac[:, 0], ac[:, 1], s=14, alpha=0.50, color=C_GRAY,
                   label=f"Cannonball (RMS {np.sqrt(np.mean(ac[:,0]**2)):.2f}\", {np.sqrt(np.mean(ac[:,1]**2)):.2f}\")")
        ax.scatter(as_[:, 0], as_[:, 1], s=15, alpha=0.85, color=col, marker=mk,
                   label=f"3D SRP closed-loop (RMS {np.sqrt(np.mean(as_[:,0]**2)):.2f}\", {np.sqrt(np.mean(as_[:,1]**2)):.2f}\")")
        ax.axhline(0, color="k", lw=0.5, ls=":"); ax.axvline(0, color="k", lw=0.5, ls=":")
        ax.set_xlabel(r"$\Delta\alpha\cos\delta$ (arcsec)"); ax.set_ylabel(r"$\Delta\delta$ (arcsec)")
        ax.set_title(title); ax.set_xlim(*xlim); ax.set_ylim(*ylim)
        ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower right", fontsize=6.1, framealpha=0.92)
    axes[0, 1].text(-0.79, 0.54, f"Clock bias solved:\n$\\Delta t = {tb_xl06:+.2f}$ s (WGS84)",
                    fontsize=6.2, bbox=dict(boxstyle="round,pad=0.22", fc="#fff8e7", ec=C_AMBER, lw=0.7))

    ax = axes[1, 0]
    x7, c7 = np.array(g_sc["xinglong20220207"]), np.array(g_sc["xiaosuihe20220207"])
    ax.scatter(x7[:, 0], x7[:, 1], s=18, alpha=0.75, color=C_BLUE,
               label=f"Xinglong 60 cm, Feb 7 (N=51, med {np.median(x7[:,0]):+.2f}\",{np.median(x7[:,1]):+.2f}\")")
    ax.scatter(c7[:, 0], c7[:, 1], s=28, alpha=0.90, color=C_VERM, marker="^",
               label=f"Xiaosuihe 1.2 m, Feb 7 (N=12, RMS {np.sqrt(np.mean(c7[:,0]**2)):.2f}\",{np.sqrt(np.mean(c7[:,1]**2)):.2f}\")")
    ax.axhline(0, color="k", lw=0.5, ls=":"); ax.axvline(0, color="k", lw=0.5, ls=":")
    ax.set_xlabel(r"$\Delta\alpha\cos\delta$ (arcsec)"); ax.set_ylabel(r"$\Delta\delta$ (arcsec)")
    ax.set_title("(c) Xinglong 60 cm (WGS84 dome) & Xiaosuihe 1.2 m")
    ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.8, 1.7); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower right", fontsize=5.8, framealpha=0.92)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig2_astrometry_residuals.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIG 3: Periodogram & Phase-Folded Photometry (N=209)
    # ------------------------------------------------------------------
    phot_rows = [r for r in all_rows if r["use_photometry"].strip().lower() == "true"]
    p_by_g = defaultdict(list)
    for r in phot_rows:
        p_by_g[r["group"]].append((float(r["t_em_unix"]), float(r["mag_reduced"])))
    t0_p = min(float(r["t_em_unix"]) for r in phot_rows)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.9))
    ax = axes[0, 0]
    tx = np.array([x[0] - t0_p for x in p_by_g["xinglong20220206"]])
    mx = np.array([x[1] for x in p_by_g["xinglong20220206"]])
    per = np.linspace(20.0, 220.0, 3000)
    pg = lombscargle(tx, mx - mx.mean(), 2.0 * math.pi / per, normalize=True)
    ax.plot(per, pg, color=C_BLUE, lw=1.2)
    ax.axvline(P_FULL / 2.0, color=C_VERM, ls="--", lw=0.9, label=f"$P/2 = {P_FULL/2:.2f}$ s")
    ax.axvline(P_FULL / 4.0, color=C_GREEN, ls=":", lw=0.9, label=f"$P/4 = {P_FULL/4:.2f}$ s")
    ax.set_xlabel("Trial Period (s)"); ax.set_ylabel("Normalized Lomb–Scargle Power")
    ax.set_title("(a) Xinglong 2.16 m Periodogram (Feb 6, N=70)")
    ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper right", fontsize=6.4)

    for ax, grp, title, col in [
        (axes[0, 1], "xinglong20220206", "(b) Xinglong 2.16 m (Feb 6, N=70)", C_BLUE),
        (axes[1, 0], "xinglong20220207", "(c) Xinglong 60 cm (Feb 7, N=51) & Changchun (N=12)", C_GREEN),
        (axes[1, 1], "nanshan_1m20220208", "(d) Nanshan 1 m (Feb 8, N=76)", C_PURP),
    ]:
        ts = np.array([x[0] - t0_p for x in p_by_g[grp]])
        ms = np.array([x[1] for x in p_by_g[grp]])
        ph = (ts % P_FULL) / P_FULL
        ax.scatter(ph, ms - np.median(ms), s=16, color=col, alpha=0.85, label=grp)
        if grp == "xinglong20220207":
            tc = np.array([x[0] - t0_p for x in p_by_g["xiaosuihe20220207"]])
            mc = np.array([x[1] for x in p_by_g["xiaosuihe20220207"]])
            ax.scatter((tc % P_FULL) / P_FULL, mc - np.median(mc), s=24, marker="^", color=C_VERM, label="xiaosuihe20220207")
        ax.invert_yaxis()
        ax.set_xlabel(f"Rotational Phase ($P_{{\\mathrm{{full}}}}={P_FULL:.2f}$ s)")
        ax.set_ylabel("Reduced Relative Mag (inv.)")
        ax.set_title(title); ax.set_xlim(0, 1); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower right", fontsize=6.0)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig3_photometry_lightcurve.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIG 4: Spin-Axis Inversion
    # ------------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.3))
    psis = np.arange(0, 180, 15)
    gc_295 = json.loads((ROOT / "results/spin_scan/gc_scan_295.json").read_text())
    chi2_1d = [gc_295[str(int(psi))]["chi2"] for psi in psis]
    ax1.plot(psis, chi2_1d, "o-", color=C_BLUE, lw=1.4, ms=4.5, label=r"Spinning cylinder $\chi^2(\psi)$")
    ax1.axhline(sol_cb["weighted_chi2"], color=C_GRAY, ls="--", lw=1.0, label=rf"Cannonball ($\chi^2 = {sol_cb['weighted_chi2']:.1f}$)")
    ax1.axhline(sol_emp["weighted_chi2"], color=C_GREEN, ls=":", lw=1.0, label=rf"Constant Sun-RTN ($\chi^2 = {sol_emp['weighted_chi2']:.1f}$)")
    ax1.scatter([15], [gc_295["15"]["chi2"]], s=65, facecolors="none", edgecolors=C_VERM, lw=1.5, zorder=6)
    ax1.scatter([75], [gc_295["75"]["chi2"]], s=65, facecolors="none", edgecolors=C_GREEN, lw=1.5, zorder=6)
    ax1.set_xlabel(r"Angle $\psi$ along Empirical-SRP Great Circle (deg)"); ax1.set_ylabel(r"Weighted Astrometric $\chi^2$")
    ax1.set_title("(a) 1D Great-Circle Blind Scan (295 obs, WGS84)"); ax1.set_xlim(-5, 170); ax1.set_ylim(430, 965)
    ax1.grid(True, ls=":", alpha=0.4); ax1.legend(loc="upper left", fontsize=6.0)

    ra0, dec0 = sol_ld4["parameters"][7], sol_ld4["parameters"][8]
    covX = np.array(sol_ld4["formal_covariance"])[7:9, 7:9]
    evals, evecs = np.linalg.eigh(covX); ang_e = math.degrees(math.atan2(evecs[1, 1], evecs[0, 1]))
    corrX = covX[0, 1] / math.sqrt(covX[0, 0] * covX[1, 1])
    for mult, ls, lbl in [(1.0, "--", rf"Astrometry $1\sigma$ ($\rho={corrX:.2f}$)"), (2.0, ":", r"Astrometry $2\sigma$")]:
        ax2.add_patch(Ellipse((ra0, dec0), width=2*mult*math.sqrt(evals[1]), height=2*mult*math.sqrt(evals[0]),
                              angle=ang_e, edgecolor=C_GRAY, facecolor="none", lw=1.1 if mult==1 else 0.85, ls=ls, label=lbl))
    ax2.scatter([ra0], [dec0], s=68, marker="*", color=C_GRAY, edgecolor="k", lw=0.5, zorder=7,
                label=f"Free spin-cyl ({ra0:.1f}°, +{dec0:.1f}°)")

    v_cz = json.loads((ROOT / "data/photometry/valley_photometry_wgs84_cz3c.json").read_text())
    v_f9 = json.loads((ROOT / "data/photometry/valley_photometry_wgs84_falcon9.json").read_text())
    ax2.errorbar([v_cz["phot_spin_axis_ra_deg"]], [v_cz["phot_spin_axis_dec_deg"]],
                 xerr=v_cz["phot_sigma_ra_deg"], yerr=v_cz["phot_sigma_dec_deg"],
                 fmt="o", ms=4.5, mfc="none", mec=C_BLUE, ecolor=C_BLUE, elinewidth=0.9, capsize=2.2, zorder=8,
                 label=f"CZ-3C phot ({v_cz['phot_spin_axis_ra_deg']:.1f}°, +{v_cz['phot_spin_axis_dec_deg']:.0f}°)")
    ax2.errorbar([v_f9["phot_spin_axis_ra_deg"]], [v_f9["phot_spin_axis_dec_deg"]],
                 xerr=v_f9["phot_sigma_ra_deg"], yerr=v_f9["phot_sigma_dec_deg"],
                 fmt="s", ms=4.5, mfc="none", mec=C_VERM, ecolor=C_VERM, elinewidth=0.9, capsize=2.2, zorder=8,
                 label=f"Falcon 9 phot ({v_f9['phot_spin_axis_ra_deg']:.1f}°, +{v_f9['phot_spin_axis_dec_deg']:.0f}°)")
    for sol_j, col, mk, lbl in [
        (sol_cz_j, C_BLUE, "D", f"CZ-3C 3D closed-loop ({sol_cz_j['parameters'][7]:.1f}°, +{sol_cz_j['parameters'][8]:.1f}°)"),
        (sol_f9_j, C_VERM, "^", f"Falcon 9 3D closed-loop ({sol_f9_j['parameters'][7]:.1f}°, +{sol_f9_j['parameters'][8]:.1f}°)"),
    ]:
        rj, dj = sol_j["parameters"][7], sol_j["parameters"][8]
        cj = np.array(sol_j["formal_covariance"])[7:9, 7:9]
        evj, ecj = np.linalg.eigh(cj); aj = math.degrees(math.atan2(ecj[1, 1], ecj[0, 1]))
        ax2.add_patch(Ellipse((rj, dj), width=2*math.sqrt(evj[1]), height=2*math.sqrt(evj[0]),
                              angle=aj, edgecolor=col, facecolor=col, alpha=0.22, lw=1.2, zorder=9))
        ax2.scatter([rj], [dj], s=42, marker=mk, color=col, edgecolor="k", lw=0.5, zorder=10, label=lbl)
    ax2.set_xlabel("Spin-Axis Right Ascension (deg)"); ax2.set_ylabel("Spin-Axis Declination (deg)")
    ax2.set_title("(b) Astrometric Valley & Closed-Loop Convergence")
    ax2.set_xlim(4, 76); ax2.set_ylim(18, 98); ax2.grid(True, ls=":", alpha=0.4)
    ax2.legend(loc="lower left", fontsize=5.1, framealpha=0.93)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig4_spin_axis_inversion.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIG 5: 3D SRP Force Tables, Valley Photometry, 48-Day Evolution
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.2))
    ax = axes[0, 0]
    c_g, al_cy, be_cy = load_srp("cylinder_ctrl_srp.csv")
    _, al_cze, be_cze = load_srp("cz3c_eng_preset_srp.csv")
    _, al_czt, be_czt = load_srp("cz3c_phot_therm_srp.csv")
    _, al_f9o, be_f9o = load_srp("falcon9_phot_opt_srp.csv")
    m_pos = c_g >= 0.0; cp = c_g[m_pos]
    ax.plot(cp, np.abs(be_cy[m_pos]) / al_cy[m_pos], ":", color=C_GRAY, lw=1.4, label=r"Smooth cylinder ($|\beta|/\alpha \leq 0.24$)")
    ax.plot(cp, np.abs(be_cze[m_pos]) / al_cze[m_pos], "-", color=C_BLUE, lw=1.5, label=r"CZ-3C 3D eng. preset ($\leq 0.26$)")
    ax.plot(cp, np.abs(be_czt[m_pos]) / al_czt[m_pos], "--", color=C_SKY, lw=1.45, label=r"CZ-3C 3D phot+therm ($\leq 0.49$)")
    ax.plot(cp, np.abs(be_f9o[m_pos]) / al_f9o[m_pos], "-.", color=C_VERM, lw=1.45, label=r"Falcon 9 3D phot opt. ($\leq 0.25$)")
    ax.axvspan(0.10, 0.72, color=C_AMBER, alpha=0.14, label="WE0913A 48-day solar $|c|$ span")
    ax.set_xlabel(r"Solar–Spin-Axis Cosine $|c| = |\cos\theta|$"); ax.set_ylabel(r"Transverse / Radial Ratio $|\beta(c)|/\alpha(c)$")
    ax.set_title("(a) 3D Ray-Traced Self-Shadowed SRP Force Ratio")
    ax.set_xlim(0.0, 1.0); ax.set_ylim(0.0, 0.56); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper left", fontsize=5.6, framealpha=0.92)

    ax = axes[0, 1]
    decs_v = [p["dec_deg"] for p in v_cz["points"]]
    ax.plot(decs_v, [p["rms_protoB"] for p in v_cz["points"]], "o-", color=C_BLUE, lw=1.55, ms=4.2, label="CZ-3C 3D (calibrated, min 0.368m)")
    ax.plot(decs_v, [p["rms_protoB"] for p in v_f9["points"]], "s--", color=C_VERM, lw=1.45, ms=4.0, label="Falcon 9 3D (calibrated, min 0.391m)")
    ax.plot(decs_v, [p["rms_protoA"] for p in v_cz["points"]], ":", color=C_SKY, lw=1.15, alpha=0.9, label="CZ-3C 3D (zero-fit preset)")
    ax.plot(decs_v, [p["rms_protoA"] for p in v_f9["points"]], ":", color=C_AMBER, lw=1.15, alpha=0.9, label="Falcon 9 3D (zero-fit preset)")
    ax.axvline(dec0, color=C_GRAY, ls="-.", lw=0.9, label=f"Astrometry center (+{dec0:.1f}°)")
    ax.set_xlabel(r"Spin-Axis Declination $\delta_s$ Along WGS84 Valley (deg)"); ax.set_ylabel("4-Night Joint Photometric RMS (mag)")
    ax.set_title("(b) Pure Observation-Domain Valley Photometry Scan")
    ax.set_xlim(34, 83); ax.set_ylim(0.33, 0.73); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper left", fontsize=5.3, framealpha=0.92)

    P_SUN, jd0 = 4.56e-6, 2459594.5
    days_48 = np.linspace(0.0, 48.5, 200)
    def eval_48d_srp(sol_use, srp_fn, mass_kg):
        cs_t, al_t, be_t = load_srp(srp_fn)
        sc = sol_use["parameters"][6]; u_sp = radec_to_vec(sol_use["parameters"][7], sol_use["parameters"][8])
        ths, aTs, aNs = [], [], []
        for d in days_48:
            jd = jd0 + d; R_hat = -sun_unit_vec(jd); R_p = -sun_unit_vec(jd + 0.5)
            N_hat = np.cross(R_hat, R_p - R_hat); N_hat /= np.linalg.norm(N_hat)
            T_hat = np.cross(N_hat, R_hat); T_hat /= np.linalg.norm(T_hat)
            r_au = 1.0 - 0.0167 * math.cos(math.radians(0.9856 * (jd - 2459583.0)))
            a0 = P_SUN / (r_au ** 2); cv = -float(np.dot(R_hat, u_sp))
            ths.append(math.degrees(math.acos(np.clip(abs(cv), 0.0, 1.0))))
            al = float(np.interp(cv, cs_t, al_t)); be = float(np.interp(cv, cs_t, be_t))
            av = (sc / mass_kg) * a0 * (al * R_hat - be * u_sp)
            aTs.append(float(np.dot(av, T_hat)) * 1e9); aNs.append(float(np.dot(av, N_hat)) * 1e9)
        return np.array(ths), np.array(aTs), np.array(aNs)

    th_cz, aT_cz, aN_cz = eval_48d_srp(sol_cz_j, "cz3c_eng_preset_srp.csv", 2800.0)
    th_f9, aT_f9, aN_f9 = eval_48d_srp(sol_f9_j, "falcon9_phot_opt_srp.csv", 4000.0)
    th_fr, _, _         = eval_48d_srp(sol_ld4,  "cylinder_ctrl_srp.csv", 2800.0)
    emp_t, emp_n = sol_emp["parameters"][8] * 1e9, sol_emp["parameters"][9] * 1e9

    ax = axes[1, 0]
    ax.axvspan(0.75, 5.78, color=C_SKY, alpha=0.22); ax.axvspan(22.45, 24.62, color=C_AMBER, alpha=0.28)
    ax.plot(days_48, th_cz, "-", color=C_BLUE, lw=1.5, label="CZ-3C 3D closed-loop")
    ax.plot(days_48, th_f9, "--", color=C_VERM, lw=1.4, label="Falcon 9 3D closed-loop")
    ax.plot(days_48, th_fr, ":", color=C_GRAY, lw=1.25, label="Free-axis smooth cylinder")
    ax.set_xlabel("Days since 2022-01-15 00:00 UTC"); ax.set_ylabel(r"Sun–Spin-Axis Angle $\theta$ (deg)")
    ax.set_title("(c) 48-Day Sun–Spin-Axis Geometry Evolution")
    ax.set_xlim(0, 50); ax.set_ylim(38, 94); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower right", fontsize=5.8, framealpha=0.92)

    ax = axes[1, 1]
    ax.axvspan(0.75, 5.78, color=C_SKY, alpha=0.22); ax.axvspan(22.45, 24.62, color=C_AMBER, alpha=0.28)
    ax.plot(days_48, aT_cz, "-", color=C_BLUE, lw=1.5, label=r"CZ-3C 3D $a_T(t)$")
    ax.plot(days_48, aN_cz, "-", color=C_GREEN, lw=1.5, label=r"CZ-3C 3D $a_N(t)$")
    ax.plot(days_48, aT_f9, "--", color=C_SKY, lw=1.25, label=r"Falcon 9 3D $a_T(t)$")
    ax.plot(days_48, aN_f9, "--", color=C_VERM, lw=1.25, label=r"Falcon 9 3D $a_N(t)$")
    ax.axhline(emp_t, color=C_BLUE, ls=":", lw=0.9, alpha=0.8)
    ax.axhline(emp_n, color=C_GREEN, ls=":", lw=0.9, alpha=0.8, label=rf"Const-RTN ($a_N={emp_n:+.2f}$)")
    ax.axhline(0.0, color="k", lw=0.5, ls=":")
    ax.set_xlabel("Days since 2022-01-15 00:00 UTC"); ax.set_ylabel(r"Transverse SRP (nm s$^{-2}$)")
    ax.set_title("(d) Evolving 3D Transverse SRP vs. Constant Force")
    ax.set_xlim(0, 50); ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="lower left", ncol=2, fontsize=5.2, framealpha=0.92)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig5_srp_evolution.pdf")
    plt.close(fig)

    # ------------------------------------------------------------------
    # FIG 6: Offline Lunar Impact Comparison
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6.8, 4.1))
    ax.add_patch(Circle((0, 0), 0.8, facecolor=C_VERM, edgecolor=C_VERM, alpha=0.07, lw=0.8, ls=":", zorder=2))
    ax.add_patch(Circle((0, 0), 0.8, facecolor="none", edgecolor=C_VERM, alpha=0.55, lw=0.8, ls=":", zorder=3,
                        label=r"Hertzsprung topography budget ($\sim 0.8$ km)"))
    ax.scatter([0], [0], s=135, marker="*", color=C_VERM, edgecolor="k", lw=0.6, zorder=12,
               label="NASA LROC crater (5.226°N, 234.486°E)")

    def plot_ellipse(center, cov_dict, col, ls, lbl=None, alpha_fill=0.0):
        C = np.array(cov_dict["C_imp"]); C_en = np.array([[C[1, 1], C[1, 0]], [C[0, 1], C[0, 0]]])
        ev, ec = np.linalg.eigh(C_en); ang = math.degrees(math.atan2(ec[1, 1], ec[0, 1]))
        if alpha_fill > 0:
            ax.add_patch(Ellipse(center, width=2*math.sqrt(ev[1]), height=2*math.sqrt(ev[0]),
                                 angle=ang, edgecolor=col, facecolor=col, alpha=alpha_fill, lw=1.0, ls=ls, zorder=6))
        ax.add_patch(Ellipse(center, width=2*math.sqrt(ev[1]), height=2*math.sqrt(ev[0]),
                             angle=ang, edgecolor=col, facecolor="none", lw=1.0, ls=ls, zorder=7, label=lbl))

    cb_e, cb_n = dem["cannonball"]["sldem2015"]["de_km"], dem["cannonball"]["sldem2015"]["dn_km"]
    ax.scatter([cb_e], [cb_n], s=46, marker="o", color=C_GRAY, edgecolor="k", lw=0.6, zorder=8,
               label=f"Cannonball ({math.hypot(cb_e, cb_n):.2f} km, SLDEM2015)")
    plot_ellipse((cb_e, cb_n), covs["cov_impact_cb7"], C_GRAY, "-")

    emp_e, emp_n = dem["emp_sun_rtn"]["sldem2015"]["de_km"], dem["emp_sun_rtn"]["sldem2015"]["dn_km"]
    ax.scatter([emp_e], [emp_n], s=44, marker="s", color=C_AMBER, edgecolor="k", lw=0.6, zorder=8,
               label=f"Constant Sun-RTN ({math.hypot(emp_e, emp_n):.2f} km)")

    b54 = covs["legacy_b54_xl60_impact"]
    v4_e, v4_n = latlon_to_en(b54["lat_deg"], b54["lon_deg"])
    ax.scatter([v4_e], [v4_n], s=44, marker="D", facecolors="none", edgecolors=C_GRAY, lw=1.1, zorder=7,
               label=f"Legacy Beijing-54 XL60 ref ({math.hypot(v4_e, v4_n):.2f} km)")

    ld_pts = [(dem[k]["sldem2015"]["de_km"], dem[k]["sldem2015"]["dn_km"])
              for k in ["LD3_s25d55", "LD4_s25d55", "LD5_s25d55", "LD6_s25d55", "LD4_s15d60"]]
    ax.scatter([p[0] for p in ld_pts], [p[1] for p in ld_pts], s=26, marker="^", color=C_SKY, edgecolor="k", lw=0.45, zorder=9,
               label=f"Free spin-cyl $L/D\\in[3,6]$ ({min(math.hypot(*p) for p in ld_pts):.2f}–{max(math.hypot(*p) for p in ld_pts):.2f} km)")
    plot_ellipse(ld_pts[1], covs["cov_impact_spin9"], C_SKY, "--",
                 rf"Free spin-cyl $9\times9$ $1\sigma$ ({covs['cov_impact_spin9']['a_1sigma_km']:.2f}$\times${covs['cov_impact_spin9']['b_1sigma_km']:.2f} km)", 0.10)

    cz_pts = [(dem[k]["sldem2015"]["de_km"], dem[k]["sldem2015"]["dn_km"])
              for k in ["cz3c_3d_eng_joint", "cz3c_3d_eng_therm_joint", "cz3c_3d_opt_joint", "cz3c_3d_therm_joint"]]
    ax.scatter([p[0] for p in cz_pts], [p[1] for p in cz_pts], s=48, marker="D", color=C_BLUE, edgecolor="k", lw=0.6, zorder=11,
               label=f"CZ-3C 3D closed-loop ({min(math.hypot(*p) for p in cz_pts):.2f}–{max(math.hypot(*p) for p in cz_pts):.2f} km)")
    plot_ellipse(cz_pts[0], covs["cov9_cz3c_3d_eng_joint"], C_BLUE, "-",
                 rf"CZ-3C closed-loop $1\sigma$ ({covs['cov9_cz3c_3d_eng_joint']['a_1sigma_km']:.2f}$\times${covs['cov9_cz3c_3d_eng_joint']['b_1sigma_km']:.2f} km)", 0.16)

    f9_pts = [(dem[k]["sldem2015"]["de_km"], dem[k]["sldem2015"]["dn_km"])
              for k in ["f9_3d_opt_joint", "f9_3d_therm_joint", "f9_3d_eng_joint", "f9_3d_eng_therm_joint"]]
    ax.scatter([p[0] for p in f9_pts], [p[1] for p in f9_pts], s=50, marker="v", color=C_GREEN, edgecolor="k", lw=0.6, zorder=11,
               label=f"Falcon 9 3D closed-loop ({min(math.hypot(*p) for p in f9_pts):.2f}–{max(math.hypot(*p) for p in f9_pts):.2f} km)")
    plot_ellipse(f9_pts[0], covs["cov9_f9_3d_opt_joint"], C_GREEN, "-",
                 rf"Falcon 9 closed-loop $1\sigma$ ({covs['cov9_f9_3d_opt_joint']['a_1sigma_km']:.2f}$\times${covs['cov9_f9_3d_opt_joint']['b_1sigma_km']:.2f} km)", 0.14)

    ax.axhline(0, color="k", lw=0.5, ls=":"); ax.axvline(0, color="k", lw=0.5, ls=":")
    ax.set_xlabel("East Offset from LROC Crater (km)"); ax.set_ylabel("North Offset from LROC Crater (km)")
    ax.set_title("Offline Lunar Impact Evaluation (v7 296 obs, SLDEM2015 DEM, DE421 ME)")
    ax.set_xlim(-2.6, 9.2); ax.set_ylim(-1.1, 4.9); ax.set_aspect("equal", "box")
    ax.grid(True, ls=":", alpha=0.4); ax.legend(loc="upper left", fontsize=5.3, ncol=2, framealpha=0.94)
    plt.tight_layout()
    fig.savefig(OUT_DIR / "fig6_lunar_impact_comparison.pdf")
    plt.close(fig)

    print(f"Reproduced 6 publication figures in {OUT_DIR}:")
    for p in sorted(OUT_DIR.glob("*.pdf")):
        print(f"  - {p.name} ({p.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
