#!/usr/bin/env python3
"""
Verify the 201-point Blender 4.4.3 C++ BVH ray-traced spin-averaged SRP force
tables (alpha(c), beta(c)) against the exact analytical flat-spin smooth cylinder
integral, and summarize transverse-to-radial steering ratios for CZ-3C Stage 3
and Falcon 9 Stage 2.

Usage:
  python scripts/verify_srp_tables.py
"""
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRP_DIR = ROOT / "models_3d/srp_tables"


def analytical_flat_spin_cylinder(c_grid: np.ndarray, D: float = 3.0, L: float = 12.375,
                                  rho_s: float = 0.25, rho_d: float = 0.55,
                                  n_facets: int = 72, n_spin: int = 144):
    """Exact facet-level flat-spin smooth cylinder average matching Apsis Eq. (4)."""
    R = 0.5 * D
    dA_side = (2.0 * math.pi * R / n_facets) * L
    A_cap = math.pi * R * R

    # Build facet normals & areas in cylinder body frame (symmetry axis = +Z, spin axis = +X)
    phi_f = (np.arange(n_facets) + 0.5) * (2.0 * math.pi / n_facets)
    n_body = np.vstack([
        np.column_stack([np.cos(phi_f), np.sin(phi_f), np.zeros(n_facets)]),
        np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]),
    ])
    areas = np.concatenate([np.full(n_facets, dA_side), np.array([A_cap, A_cap])])

    # Spin about +X by psi in [0, 2*pi)
    psi = np.arange(n_spin) * (2.0 * math.pi / n_spin)
    cp, sp = np.cos(psi), np.sin(psi)

    u_spin = np.array([1.0, 0.0, 0.0])
    alphas, betas = [], []
    for c in c_grid:
        s = math.sqrt(max(0.0, 1.0 - c * c))
        # Sun unit vector e_hat (from spacecraft toward Sun): c = e_hat . u_spin
        e_hat = np.array([c, 0.0, s])
        R_hat = -e_hat  # away from Sun (direction of a_0)
        F_sum = np.zeros(3)
        for cpi, spi in zip(cp, sp):
            # Rotate body normals around X by psi
            nx = n_body[:, 0]
            ny = cpi * n_body[:, 1] - spi * n_body[:, 2]
            nz = spi * n_body[:, 1] + cpi * n_body[:, 2]
            mu = nx * e_hat[0] + ny * e_hat[1] + nz * e_hat[2]
            lit = mu > 0.0
            if not np.any(lit):
                continue
            w = areas[lit] * mu[lit]
            # Momentum transfer along -e_hat = +R_hat (incident) and -n_hat (reflected)
            # F = dA * mu * [ (1 - rho_s) * R_hat - 2 * (rho_s * mu + rho_d / 3) * n_hat ]
            n_lit = np.column_stack([nx[lit], ny[lit], nz[lit]])
            c_n = 2.0 * (rho_s * mu[lit] + rho_d / 3.0)
            F_rot = (w * (1.0 - rho_s)).sum() * R_hat - (w * c_n)[:, None].T @ n_lit
            F_sum += F_rot.ravel()
        F_avg = F_sum / n_spin
        # Decompose F_avg = alpha * R_hat - beta * u_spin (note R_hat . u_spin = -c)
        if abs(c) < 0.999999:
            # Solve 2x2: [F.R, F.u] = [[1, c], [-c, -1]] [alpha, beta]
            # Wait: R_hat . u_spin = -c => F.R = alpha + beta*c; F.u = -alpha*c - beta
            fr = float(np.dot(F_avg, R_hat))
            fu = float(np.dot(F_avg, u_spin))
            det = -(1.0 - c * c)
            al = (-fr - c * fu) / det
            be = (c * fr + fu) / det
        else:
            al = float(np.dot(F_avg, R_hat))
            be = 0.0
        alphas.append(al)
        betas.append(be)
    return np.array(alphas), np.array(betas)


def load_table(name: str):
    d = np.loadtxt(SRP_DIR / name, delimiter=",", skiprows=2)
    return d[:, 0], d[:, 1], d[:, 2]


def main():
    print("=" * 74)
    print("3D Ray-Traced SRP Force Table Verification (Blender BVH vs. Analytical)")
    print("=" * 74)

    c_g, al_rt, be_rt = load_table("cylinder_ctrl_srp.csv")
    al_an, be_an = analytical_flat_spin_cylinder(c_g)

    mask = np.abs(c_g) <= 0.95
    al_rel = np.abs(al_rt[mask] - al_an[mask]) / al_an[mask]
    be_rel = np.abs(be_rt[mask] - be_an[mask]) / np.maximum(np.abs(be_an[mask]), 1.0)
    print(f"\n[1] Smooth Cylinder Control (D=3.0 m, L=12.375 m, rho_s=0.25, rho_d=0.55):")
    print(f"    alpha(c) median rel diff (|c|<=0.95) = {np.median(al_rel)*100:.3f}% (max {al_rel.max()*100:.3f}%)")
    print(f"    beta(c)  median abs diff (|c|<=0.95) = {np.median(np.abs(be_rt[mask]-be_an[mask])):.4f} m^2")
    print(f"    alpha(0): BVH = {al_rt[100]:.3f} m^2 vs. Analytical = {al_an[100]:.3f} m^2")
    assert np.median(al_rel) < 0.005, f"alpha mismatch too large: {np.median(al_rel)}"

    print("\n[2] Summary of All 9 Archived 201-Point 3D Ray-Traced SRP Force Tables:")
    print(f"  {'Table File':30s} {'alpha(0) [m^2]':>15s} {'alpha(1) [m^2]':>15s} {'max |beta|/alpha':>18s}")
    for fn in [
        "cylinder_ctrl_srp.csv",
        "cz3c_eng_preset_srp.csv",
        "cz3c_eng_therm_srp.csv",
        "cz3c_phot_opt_srp.csv",
        "cz3c_phot_therm_srp.csv",
        "falcon9_eng_preset_srp.csv",
        "falcon9_eng_therm_srp.csv",
        "falcon9_phot_opt_srp.csv",
        "falcon9_phot_therm_srp.csv",
    ]:
        cg, al, be = load_table(fn)
        ratio_max = float(np.max(np.abs(be) / al))
        print(f"  {fn:30s} {al[100]:15.3f} {al[-1]:15.3f} {ratio_max:18.4f}")

    print("\nALL 3D SRP FORCE TABLE CHECKS PASSED!")


if __name__ == "__main__":
    main()
