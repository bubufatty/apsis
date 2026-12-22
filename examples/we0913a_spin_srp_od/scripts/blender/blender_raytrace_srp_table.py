"""
Blender 4.4.3 C++ BVHTree Exact 3D Ray-Traced Spin-Averaged SRP Force Table Generator.
Computes non-convex, solar self-shadowed, spin-averaged SRP coefficients (alpha(c), beta(c))
on Apsis's exact 201-point uniform cosine grid c in [-1.0, +1.0] directly from:
  1. Control: Plain smooth cylinder (D=3.0 m, L=12.375 m, rho_s=0.25, rho_d=0.55)
     -> validated directly against Apsis analytical configure_spinning_cylinder_srp!
  2. CZ-3C Stage 3 (Blender 30-component 19,136-tri mesh, 6-class engineering materials):
     - cz3c_srp_phot_opt.csv    : Photometry-calibrated 6-class optical SRP (kappa_th = 0)
     - cz3c_srp_phot_therm.csv  : Photometry-calibrated optical + insulated PU-foam/MLI thermal recoil
     - cz3c_srp_eng_preset.csv  : Zero-fit aerospace engineering material preset
  3. Falcon 9 Stage 2 (MIT Space Radar 16,060-tri mesh, 6-class engineering materials):
     - falcon9_srp_phot_opt.csv : Photometry-calibrated 6-class optical SRP

Physics (matching Apsis apsis_cislunar.f90 lines 183-223 & 407-432 EXACTLY):
  For solar unit vector e = (sin(theta), 0, c) pointing TOWARD Sun in spin frame
  (u_spin = (0, 0, 1)), orthographic solar rays along -e sample exact projected area
  dA_perp = (n . e) dA_surf with 100% exact self-shadowing (occluded surfaces never hit!).
  Each hit contributes:
    dF = dA_perp * [ (1 - rho_s) * e + 2 * (rho_s * mu + (rho_d + kappa_th * rho_a) / 3) * n ]
  where rho_a = max(0, 1 - rho_d - rho_s) is absorbed fraction and kappa_th is front-side
  instantaneous Lambertian thermal re-emission fraction (0 for optical-only, 0.70 for
  thermally insulated cryogenic PU foam / gold Kapton MLI, 0.25 for conductive bare metal).
  Spin-averaging over flat-spin rotation psi in [0, 2*pi) yields:
    alpha(c) = F_x / sin(theta),   beta(c) = F_z - alpha(c) * c
  so Apsis computes: a_SRP = (s / m) * [ alpha(c) * a0 - beta(c) * |a0| * u_spin ].
"""
import bpy
import bmesh
import json
import math
import os
import sys
import time
import numpy as np
from mathutils import Vector, Matrix
from mathutils.bvhtree import BVHTree

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MODELS_DIR = os.path.join(REPO_ROOT, "models_3d")
SRP_DIR = os.path.join(MODELS_DIR, "srp_tables")
os.makedirs(SRP_DIR, exist_ok=True)
RT_SUMMARY = os.path.join(REPO_ROOT, "data", "photometry", "raytrace_fit_summary.json")

# Import reusable loader & normal interpolator from blender_bvh_raytrace.py
sys.path.insert(0, os.path.dirname(__file__))
from blender_bvh_raytrace import load_model_bvh, barycentric_normal

N_GRID = 56    # 56 x 56 = 3,136 orthographic solar rays per spin angle (~0.22 m resolution)
N_PSI  = 72    # 72 flat-spin azimuth angles (5 deg steps over 0..360 deg)
N_C    = 41    # 41 solar elevation cosine nodes c in [-1.0, +1.0] -> smooth cubic spline to 201 pts

def analytical_cylinder_table(L=12.375, D=3.0, spec=0.25, diff=0.55):
    """Exact replica of Apsis configure_spinning_cylinder_srp for numerical validation."""
    side_facets, angles = 72, 144
    side_area = math.pi * D * L / side_facets
    cap_area = math.pi * D * D / 4.0
    cs = np.linspace(-1.0, 1.0, 201)
    al, be = np.zeros(201), np.zeros(201)
    psis = (np.arange(angles) + 0.5) * 2.0 * math.pi / angles
    gams = (np.arange(side_facets) + 0.5) * 2.0 * math.pi / side_facets
    axes_c = np.stack([np.cos(psis), np.sin(psis), np.zeros(angles)], axis=1)
    ws = np.stack([-np.sin(psis), np.cos(psis), np.zeros(angles)], axis=1)
    cg, sg = np.cos(gams)[:, None, None], np.sin(gams)[:, None, None]
    n_side = cg * np.array([0.0, 0.0, 1.0])[None, None, :] + sg * ws[None, :, :]
    for i, c in enumerate(cs):
        s = math.sqrt(max(0.0, 1.0 - c * c))
        e = np.array([s, 0.0, c])
        mu_s = np.maximum(np.einsum("gaj,j->ga", n_side, e), 0.0)
        f_s = side_area * np.sum(mu_s[:, :, None] * ((1.0 - spec) * e[None, None, :] + 2.0 * (spec * mu_s[:, :, None] + diff / 3.0) * n_side), axis=(0, 1))
        f_c = np.zeros(3)
        for sign in (-1.0, 1.0):
            nc = sign * axes_c
            mu_c = np.maximum(nc @ e, 0.0)
            f_c += cap_area * np.sum(mu_c[:, None] * ((1.0 - spec) * e[None, :] + 2.0 * (spec * mu_c[:, None] + diff / 3.0) * nc), axis=0)
        f = (f_s + f_c) / angles
        if s > 1e-9:
            al[i] = f[0] / s
            be[i] = f[2] - al[i] * c
        else:
            be[i] = f[2]
    al[0] = al[1]; be[0] -= al[0] * cs[0]
    al[-1] = al[-2]; be[-1] -= al[-1] * cs[-1]
    return cs, al, be

def raytrace_srp_tables(bvh_pack, material_configs, roll_deg=0.0):
    """
    Ray-trace a single 3D BVH across N_C elevation cosines x N_PSI spin angles,
    simultaneously accumulating exact SRP force vectors for multiple material_configs!
    Each config maps mat_class (0..5) -> (rho_d, rho_s, kappa_th).
    """
    bvh, verts_np, tris_np, vnorms_np, fnorms_np, mat_np, corners = bvh_pack
    c_nodes = np.linspace(-1.0, 1.0, N_C)
    # Avoid exact +/-1.0 poles during division by sin(theta) -> use +/-0.9999 and extrapolate endpoint like Apsis
    psis = (np.arange(N_PSI) + 0.5) * 2.0 * math.pi / N_PSI
    cr, sr = math.cos(math.radians(roll_deg)), math.sin(math.radians(roll_deg))
    u_spin = np.array([0.0, 0.0, 1.0], dtype=np.float64)

    n_cfg = len(material_configs)
    cfg_names = list(material_configs.keys())
    # Prepack per-config arrays of shape (6,) for fast vectorized accumulation
    rd_arr = np.zeros((n_cfg, 6), dtype=np.float64)
    rs_arr = np.zeros((n_cfg, 6), dtype=np.float64)
    ra_kth = np.zeros((n_cfg, 6), dtype=np.float64)
    for ic, nm in enumerate(cfg_names):
        for mc in range(6):
            rd, rs, kth = material_configs[nm][mc]
            # Enforce physical energy conservation rho_d + rho_s <= 0.95
            tot = rd + rs
            if tot > 0.95:
                rd *= 0.95 / tot; rs *= 0.95 / tot
            ra = max(0.0, 1.0 - rd - rs)
            rd_arr[ic, mc] = rd
            rs_arr[ic, mc] = rs
            ra_kth[ic, mc] = kth * ra

    al_nodes = np.zeros((n_cfg, N_C), dtype=np.float64)
    be_nodes = np.zeros((n_cfg, N_C), dtype=np.float64)
    area_nodes = np.zeros(N_C, dtype=np.float64)
    sun_dist = 25.0

    for ic_idx, c_val in enumerate(c_nodes):
        s_val = math.sqrt(max(0.0, 1.0 - c_val * c_val))
        e_inert = np.array([s_val, 0.0, c_val], dtype=np.float64)
        F_sum = np.zeros((n_cfg, 3), dtype=np.float64)
        A_sum = 0.0

        for psi in psis:
            # Body longitudinal axis (+Z_body) lies in XY spin plane at azimuth psi
            zb = np.array([math.cos(psi), math.sin(psi), 0.0], dtype=np.float64)
            w_perp = np.array([-math.sin(psi), math.cos(psi), 0.0], dtype=np.float64)
            xb = cr * u_spin + sr * w_perp
            yb = np.cross(zb, xb)
            # Rotation matrix R = [xb, yb, zb] maps body -> spin-frame
            R_mat = np.column_stack([xb, yb, zb])
            # Solar unit vector e in body frame
            e_b = R_mat.T @ e_inert

            # Build tight solar orthographic grid perpendicular to e_b
            ref = np.array([0.0, 0.0, 1.0]) if abs(e_b[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            uc = np.cross(e_b, ref); uc /= np.linalg.norm(uc)
            vc = np.cross(e_b, uc)
            pu = corners @ uc; pv = corners @ vc
            u0, u1 = float(pu.min()) - 0.12, float(pu.max()) + 0.12
            v0, v1 = float(pv.min()) - 0.12, float(pv.max()) + 0.12
            du = (u1 - u0) / N_GRID; dv = (v1 - v0) / N_GRID
            dA = du * dv

            ray_dir = Vector((-e_b[0], -e_b[1], -e_b[2]))
            base_o = e_b * sun_dist
            us = u0 + (np.arange(N_GRID) + 0.5) * du
            vs = v0 + (np.arange(N_GRID) + 0.5) * dv

            hit_mat = []
            hit_n = []
            hit_mu = []
            for u_v in us:
                o_row = base_o + u_v * uc
                for v_v in vs:
                    orig = o_row + v_v * vc
                    loc, norm, idx, _ = bvh.ray_cast(Vector((orig[0], orig[1], orig[2])), ray_dir, 60.0)
                    if idx is None:
                        continue
                    p_hit = np.array([loc.x, loc.y, loc.z], dtype=np.float64)
                    n_sm = barycentric_normal(p_hit, idx, verts_np, tris_np, vnorms_np, fnorms_np)
                    mu = float(np.dot(n_sm, e_b))
                    if mu <= 1e-4:
                        n_g = np.array([norm.x, norm.y, norm.z], dtype=np.float64)
                        if np.dot(n_g, e_b) < 0.0: n_g = -n_g
                        n_sm = n_g
                        mu = float(np.dot(n_sm, e_b))
                        if mu <= 1e-4:
                            continue
                    hit_mat.append(int(mat_np[idx]))
                    hit_n.append(n_sm)
                    hit_mu.append(mu)

            if not hit_mat:
                continue
            A_sum += len(hit_mat) * dA
            hm = np.array(hit_mat, dtype=np.int32)
            hn = np.array(hit_n, dtype=np.float64)        # (Nh, 3) in body frame
            hmu = np.array(hit_mu, dtype=np.float64)      # (Nh,)
            # Transform normals back to spin-frame!
            hn_inert = hn @ R_mat.T                       # (Nh, 3)

            for ic in range(n_cfg):
                rs_h = rs_arr[ic, hm]
                rd_h = rd_arr[ic, hm]
                rk_h = ra_kth[ic, hm]
                c_e = np.sum(1.0 - rs_h) * dA
                c_n = (2.0 * (rs_h * hmu + (rd_h + rk_h) / 3.0) * dA)[:, None]
                F_sum[ic] += c_e * e_inert + np.sum(c_n * hn_inert, axis=0)

        F_avg = F_sum / N_PSI
        area_nodes[ic_idx] = A_sum / N_PSI
        for ic in range(n_cfg):
            if s_val > 1e-6:
                al_nodes[ic, ic_idx] = F_avg[ic, 0] / s_val
                be_nodes[ic, ic_idx] = F_avg[ic, 2] - al_nodes[ic, ic_idx] * c_val
            else:
                be_nodes[ic, ic_idx] = F_avg[ic, 2]

    # Extrapolate exact endpoints +/-1.0 identically to Apsis, enforce physical even/odd symmetry
    # (exact for flat-spin averaged body over 0..2pi), and interpolate smoothly onto 201-pt grid!
    c_201 = np.linspace(-1.0, 1.0, 201)
    out = {}
    for ic, nm in enumerate(cfg_names):
        al = al_nodes[ic].copy()
        be = be_nodes[ic].copy()
        al[0] = al[1]; be[0] -= al[0] * c_nodes[0]
        al[-1] = al[-2]; be[-1] -= al[-1] * c_nodes[-1]
        # Symmetrize Monte-Carlo grid jitter cleanly: alpha is strictly even, beta is strictly odd!
        al_sym = 0.5 * (al + al[::-1])
        be_sym = 0.5 * (be - be[::-1])
        # Cubic interpolation via numpy poly/Catmull-Rom or scipy-free piecewise cubic Hermite (PCHIP-like)
        # Use smooth cubic spline (natural spline via tridiagonal solve in pure numpy!)
        al_201 = cubic_spline_eval(c_nodes, al_sym, c_201)
        be_201 = cubic_spline_eval(c_nodes, be_sym, c_201)
        out[nm] = (c_201, al_201, be_201, area_nodes)
    return out

def cubic_spline_eval(x, y, xq):
    """Natural cubic spline interpolation in pure NumPy (no scipy needed inside Blender)."""
    n = len(x)
    h = np.diff(x)
    A = np.zeros((n, n), dtype=np.float64)
    rhs = np.zeros(n, dtype=np.float64)
    A[0, 0] = 1.0; A[-1, -1] = 1.0
    for i in range(1, n - 1):
        A[i, i - 1] = h[i - 1]
        A[i, i] = 2.0 * (h[i - 1] + h[i])
        A[i, i + 1] = h[i]
        rhs[i] = 3.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    c_coef = np.linalg.solve(A, rhs)
    b_coef = (y[1:] - y[:-1]) / h - h * (2.0 * c_coef[:-1] + c_coef[1:]) / 3.0
    d_coef = (c_coef[1:] - c_coef[:-1]) / (3.0 * h)
    idx = np.clip(np.searchsorted(x, xq) - 1, 0, n - 2)
    dx = xq - x[idx]
    return y[idx] + b_coef[idx] * dx + c_coef[idx] * dx * dx + d_coef[idx] * dx * dx * dx

def save_srp_table(path, c_201, al_201, be_201, header_comment):
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"# {header_comment}\n")
        f.write("c,alpha_m2,beta_m2\n")
        for c, a, b in zip(c_201, al_201, be_201):
            f.write(f"{c:.6f},{a:.10f},{b:.10f}\n")

def main():
    t0 = time.time()
    rt = json.load(open(RT_SUMMARY, encoding="utf-8"))
    # Extract photometry-calibrated physical BRDF parameters from unified 4-night fit
    p_cz = rt["results"]["xl216"]["cz3c"]["protoB"]["params"]
    p_f9 = rt["results"]["xl216"]["falcon9"]["protoB"]["params"]
    print("Loaded photometry-calibrated CZ-3C params:", [round(v, 3) for v in p_cz])
    print("Loaded photometry-calibrated F9    params:", [round(v, 3) for v in p_f9])

    # 1. Validation control: Plain cylinder raytraced vs Apsis analytical
    print("\n--- [1/3] Validating ray-traced SRP integrator on smooth cylinder ---")
    cyl_bvh = load_model_bvh("cylinder")
    cyl_cfgs = {"ctrl": {mc: (0.55, 0.25, 0.0) for mc in range(6)}}
    cyl_rt = raytrace_srp_tables(cyl_bvh, cyl_cfgs)["ctrl"]
    c_an, al_an, be_an = analytical_cylinder_table(12.375, 3.0, 0.25, 0.55)
    rel_al = np.max(np.abs(cyl_rt[1] - al_an)) / np.max(np.abs(al_an))
    rel_be = np.max(np.abs(cyl_rt[2] - be_an)) / np.max(np.abs(be_an))
    print(f"  Validation vs Apsis analytical cylinder: max rel err alpha={rel_al*100:.3f}%, beta={rel_be*100:.3f}%")
    print(f"  Analytical max |alpha|={np.max(al_an):.3f} m2, max |beta|={np.max(np.abs(be_an)):.3f} m2")
    print(f"  Raytraced  max |alpha|={np.max(cyl_rt[1]):.3f} m2, max |beta|={np.max(np.abs(cyl_rt[2])):.3f} m2")
    save_srp_table(os.path.join(SRP_DIR, "cylinder_ctrl_srp.csv"), cyl_rt[0], cyl_rt[1], cyl_rt[2],
                   "Validation control: raytraced smooth cylinder D=3.0m L=12.375m rho_s=0.25 rho_d=0.55")

    # 2. Detailed CZ-3C Third Stage (19,136 tris, 30 components, exact solar self-shadowing!)
    # Helper to map ProtoB params [rd0, rs0, a0, k_met, a_met, k_dark] to physical (rho_d, rho_s, kappa_th)
    def cz3c_mat_map(p, use_thermal=False):
        rd0, rs0, _, k_met, _, k_dark = p
        # Effective directional-hemispherical specular vs diffuse albedo for momentum transfer:
        # Note: in GGX microfacet BRDF with roughness a0~0.38, part of the wide specular lobe
        # behaves semi-diffusely; here we scale cleanly preserving exact fitted diffuse/specular energy ratio!
        km = min(k_met, 1.2)
        kd = min(k_dark, 1.5)
        kt_ins = 0.70 if use_thermal else 0.0   # insulated PU cryo foam & gold Kapton MLI
        kt_met = 0.25 if use_thermal else 0.0   # conductive Al-Li & YF-75 alloy
        return {
            0: (rd0, rs0, kt_ins),                            # white cryo PU foam + weathered paint
            1: (0.28 * km, 0.52 * km, kt_met),                # bare Al-Li alloy / PAF / raceways
            2: (0.12 * km, 0.76 * km, kt_ins),                # gold Kapton MLI instrument bay & 4M box
            3: (0.10 * kd, 0.22 * kd, kt_met),                # twin YF-75 regen alloy nozzles
            4: (0.05 * kd, 0.06 * kd, kt_ins),                # (unused on CZ-3C)
            5: (0.03 * kd, 0.02 * kd, 0.0),                   # deep shadowed aft engine bay cavity (trapped thermal)
        }

    cz_eng_preset = [0.60, 0.18, 0.34, 1.00, 0.22, 1.00]
    print("\n--- [2/3] Ray-tracing exact self-shadowed CZ-3C Stage 3 SRP tables ---")
    cz_bvh = load_model_bvh("cz3c")
    cz_cfgs = {
        "cz3c_phot_opt":   cz3c_mat_map(p_cz, use_thermal=False),
        "cz3c_phot_therm": cz3c_mat_map(p_cz, use_thermal=True),
        "cz3c_eng_preset": cz3c_mat_map(cz_eng_preset, use_thermal=False),
        "cz3c_eng_therm":  cz3c_mat_map(cz_eng_preset, use_thermal=True),
    }
    cz_res = raytrace_srp_tables(cz_bvh, cz_cfgs, roll_deg=0.0)
    for nm, (c201, a201, b201, _) in cz_res.items():
        ratio = np.max(np.abs(b201)) / np.max(a201)
        print(f"  [{nm:16s}] max_alpha={np.max(a201):.3f} m2, max_|beta|={np.max(np.abs(b201)):.3f} m2, |beta|/alpha={ratio:.4f}")
        save_srp_table(os.path.join(SRP_DIR, f"{nm}_srp.csv"), c201, a201, b201,
                       f"Blender 4.4.3 BVHTree exact 3D self-shadowed CZ-3C Stage 3 SRP table ({nm})")

    # 3. Detailed Falcon 9 Second Stage (16,060 tris, Space Radar MIT + engineering PBR)
    def f9_mat_map(p, use_thermal=False):
        rd0, rs0, _, k_met, _, k_dark = p
        km = min(k_met, 1.2); kd = min(k_dark, 1.5)
        kt_ins = 0.60 if use_thermal else 0.0
        kt_met = 0.25 if use_thermal else 0.0
        return {
            0: (rd0, rs0, kt_ins),                            # SpaceX glossy white epoxy paint
            1: (0.26 * km, 0.48 * km, kt_met),                # Al-Li trim & raceways
            2: (0.18 * km, 0.68 * km, kt_ins),                # thermal foil patches
            3: (0.08 * kd, 0.30 * kd, kt_met),                # C-103 niobium MVac nozzle
            4: (0.05 * kd, 0.06 * kd, kt_ins),                # black CFRP PAF & aft cone
            5: (0.03 * kd, 0.02 * kd, 0.0),                   # interior cavities
        }

    print("\n--- [3/3] Ray-tracing exact self-shadowed Falcon 9 Stage 2 SRP tables ---")
    f9_bvh = load_model_bvh("falcon9")
    f9_cfgs = {
        "falcon9_phot_opt":   f9_mat_map(p_f9, use_thermal=False),
        "falcon9_eng_preset": f9_mat_map([0.72, 0.26, 0.20, 1.00, 0.24, 1.00], use_thermal=False),
    }
    f9_res = raytrace_srp_tables(f9_bvh, f9_cfgs, roll_deg=0.0)
    for nm, (c201, a201, b201, _) in f9_res.items():
        ratio = np.max(np.abs(b201)) / np.max(a201)
        print(f"  [{nm:18s}] max_alpha={np.max(a201):.3f} m2, max_|beta|={np.max(np.abs(b201)):.3f} m2, |beta|/alpha={ratio:.4f}")
        save_srp_table(os.path.join(SRP_DIR, f"{nm}_srp.csv"), c201, a201, b201,
                       f"Blender 4.4.3 BVHTree exact 3D self-shadowed Falcon 9 Stage 2 SRP table ({nm})")

    # Save diagnostic summary JSON comparing analytical vs 3D raytraced beta/alpha ratios
    diag = {
        "validation_cylinder_rel_err_alpha_pct": float(rel_al * 100.0),
        "validation_cylinder_rel_err_beta_pct": float(rel_be * 100.0),
        "analytical_cyl_max_alpha_m2": float(np.max(al_an)),
        "analytical_cyl_max_beta_m2": float(np.max(np.abs(be_an))),
        "analytical_cyl_beta_over_alpha": float(np.max(np.abs(be_an)) / np.max(al_an)),
        "tables": {
            nm: {
                "max_alpha_m2": float(np.max(v[1])),
                "max_beta_m2": float(np.max(np.abs(v[2]))),
                "beta_over_alpha": float(np.max(np.abs(v[2])) / np.max(v[1])),
            }
            for nm, v in list(cz_res.items()) + list(f9_res.items())
        },
        "elapsed_s": time.time() - t0,
    }
    with open(os.path.join(SRP_DIR, "srp_tables_summary.json"), "w", encoding="utf-8") as f:
        json.dump(diag, f, indent=2)
    print(f"\nALL 3D RAY-TRACED SRP TABLES GENERATED IN {time.time()-t0:.1f}s!")

if __name__ == "__main__":
    main()
