"""
Blender 4.4.3 C++ BVHTree Exact Orthographic 3D Ray-Tracing Engine for WE0913A Light Curves.
Runs inside `blender --background --python blender_bvh_raytrace.py`.

Features:
  - Uses Blender's compiled C++ mathutils.bvhtree.BVHTree for exact primary visibility
    rays + exact secondary Sun shadow rays (full self-shadowing & occlusion).
  - Exact barycentric smooth normal interpolation per triangle (eliminates mesh faceting).
  - Material-class decomposition:
      0 = white_tank / painted skin
      1 = bare_metal / forward adapter / raceways / flanges
      2 = gold_mli / foil thermal blanket
      3 = dark_nozzle / recessed engine bay / dark interstage / cavity
  - Pre-integrates exact orthographic flux basis tables over 180 full-spin phases (0..360 deg):
      * Diffuse Lambertian basis D[mat, phi] = sum(dA * mu_s / pi)
      * Cook-Torrance GGX specular basis S[mat, k_rough, phi] = sum(dA * mu_s * f_GGX(mu_s, mu_o, mu_h, mu_d; alpha_k))
    Because orthographic rays uniformly sample projected observer area dA = dA_surf * (n.o),
    observer foreshortening is exact by construction!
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
CACHE_DIR = os.path.join(MODELS_DIR, "raytrace_cache")
os.makedirs(CACHE_DIR, exist_ok=True)

# Roughness grid for exact Cook-Torrance GGX basis (isotropic microfacet alpha)
ALPHA_GRID = np.array([0.05, 0.08, 0.12, 0.17, 0.24, 0.34, 0.48], dtype=np.float64)
# 6 physically differentiated engineering material classes:
#   0 = white_tank     (CZ-3C cryo PU foam+white paint / F9 glossy white epoxy paint)
#   1 = bare_metal     (Al-Li structural rings, fwd PAF, raceways, helium spheres, ACS pods)
#   2 = mli_foil       (CZ-3C gold Kapton MLI / F9 thermal foil patches)
#   3 = nozzle_alloy   (CZ-3C twin YF-75 regen alloy bells / F9 MVac C-103 niobium alloy bell)
#   4 = cfrp_dark      (F9 black CFRP PAF & aft interstage cone)
#   5 = dark_cavity    (Deep shadowed interior cavities: aft engine bay, hollow nozzle interiors)
N_MAT = 6
M_PHI = 120
N_GRID = 64  # 64 x 64 = 4,096 rays per pose (~0.19 m resolution across 12.4 m stage)

def classify_material(mat_name, model_key, base_color=None):
    nm = (mat_name or "").lower()
    if model_key == "cz3c":
        if "cryo_foam" in nm or "white_tank" in nm or "aft_skirt" in nm or "interstage" in nm:
            return 0  # white painted cryo tank & skirt
        if "kapton_mli" in nm or "gold_mli" in nm:
            return 2  # gold Kapton MLI
        if "yf75_nozzle" in nm or "nozzle_dark" in nm:
            return 3  # twin YF-75 regen alloy nozzles
        if "dark_cavity" in nm:
            return 5  # deep recessed engine bay & interior cavities
        return 1      # anodized Al-Li alloy rings, fwd adapter, raceways
    elif model_key == "falcon9":
        if "white_paint" in nm:
            return 0  # SpaceX glossy white thermal paint
        if "metal_trim" in nm:
            return 1  # aluminum brackets/raceway/collar
        if "thermal_foil" in nm:
            return 2  # thermal foil patches
        if "niobium" in nm or "mvac" in nm:
            return 3  # C-103 niobium radiation-cooled MVac nozzle
        if "cfrp" in nm:
            return 4  # black CFRP PAF & aft cone
        if "dark_cavity" in nm:
            return 5  # deep internal cavities
        return 0
    else:
        return 0

def load_model_bvh(model_key):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    if model_key == "cz3c":
        bpy.ops.wm.obj_import(filepath=os.path.join(MODELS_DIR, "cz3c_stage3", "cz3c_stage3_detailed.obj"), forward_axis='Y', up_axis='Z')
        meta_mats = {}
    elif model_key == "falcon9":
        bpy.ops.wm.obj_import(filepath=os.path.join(MODELS_DIR, "falcon9_stage2", "falcon9_stage2.obj"), forward_axis='Y', up_axis='Z')
        meta = json.load(open(os.path.join(MODELS_DIR, "falcon9_stage2", "falcon9_stage2_meta.json"), encoding="utf-8"))
        meta_mats = meta.get("materials", {})
    elif model_key == "cylinder":
        # Smooth control cylinder matching CZ-3C dimensions (D=3.0 m, L=12.375 m)
        bm = bmesh.new()
        bmesh.ops.create_cone(bm, cap_ends=True, cap_tris=True, segments=72, radius1=1.50, radius2=1.50, depth=12.375)
        bmesh.ops.triangulate(bm, faces=bm.faces)
        me = bpy.data.meshes.new("PlainCylinder")
        bm.to_mesh(me); bm.free()
        obj = bpy.data.objects.new("PlainCylinder", me)
        bpy.context.collection.objects.link(obj)
        meta_mats = {}
    else:
        raise ValueError(model_key)

    # Merge all mesh objects into one unified triangle soup + per-triangle vertex normals & material class
    verts = []
    tris = []
    tri_vnorms = []  # (N_tri, 3, 3) vertex normals for barycentric smooth interpolation
    tri_fnorms = []  # (N_tri, 3) flat geometric face normals
    tri_mat = []

    mesh_objs = [o for o in bpy.context.scene.objects if o.type == "MESH"]
    v_offset = 0
    for obj in mesh_objs:
        mw = obj.matrix_world
        me = obj.data
        me.transform(mw)
        obj.matrix_world = Matrix.Identity(4)
        # Ensure triangulated
        bm = bmesh.new()
        bm.from_mesh(me)
        bmesh.ops.triangulate(bm, faces=bm.faces)
        bm.to_mesh(me)
        bm.free()

        for v in me.vertices:
            verts.append(v.co.copy())
        mats = list(me.materials)
        for poly in me.polygons:
            if len(poly.vertices) != 3:
                continue
            i0, i1, i2 = poly.vertices[0], poly.vertices[1], poly.vertices[2]
            tris.append((i0 + v_offset, i1 + v_offset, i2 + v_offset))
            # Corner normals: use smooth vertex normal if polygon is smooth, else polygon flat normal
            if poly.use_smooth and model_key != "cylinder":
                n0 = np.array(me.vertices[i0].normal, dtype=np.float64)
                n1 = np.array(me.vertices[i1].normal, dtype=np.float64)
                n2 = np.array(me.vertices[i2].normal, dtype=np.float64)
                # Guard against corrupted normal vs face normal
                fn = np.array(poly.normal, dtype=np.float64)
                if np.dot(n0, fn) < 0.2: n0 = fn
                if np.dot(n1, fn) < 0.2: n1 = fn
                if np.dot(n2, fn) < 0.2: n2 = fn
            else:
                fn = np.array(poly.normal, dtype=np.float64)
                # For smooth cylinder sides, use exact radial normal!
                if model_key == "cylinder" and abs(fn[2]) < 0.5:
                    def cyl_n(idx):
                        co = me.vertices[idx].co
                        r = math.hypot(co.x, co.y)
                        return np.array([co.x / r, co.y / r, 0.0], dtype=np.float64) if r > 1e-6 else fn
                    n0, n1, n2 = cyl_n(i0), cyl_n(i1), cyl_n(i2)
                else:
                    n0 = n1 = n2 = fn
            tri_vnorms.append((n0, n1, n2))
            tri_fnorms.append(np.array(poly.normal, dtype=np.float64))

            mname = mats[poly.material_index].name if (0 <= poly.material_index < len(mats) and mats[poly.material_index]) else ""
            # Handle Blender .001 suffixes when matching meta_mats
            base_c = None
            if mname in meta_mats:
                base_c = meta_mats[mname].get("base_color")
            elif mname.split(".")[0] in meta_mats:
                base_c = meta_mats[mname.split(".")[0]].get("base_color")
            elif 0 <= poly.material_index < len(mats) and mats[poly.material_index] and mats[poly.material_index].use_nodes:
                for nd in mats[poly.material_index].node_tree.nodes:
                    if nd.type == "BSDF_PRINCIPLED":
                        bc = nd.inputs["Base Color"].default_value
                        base_c = [float(bc[0]), float(bc[1]), float(bc[2]), float(bc[3])]
                        break
            tri_mat.append(classify_material(mname, model_key, base_c))
        v_offset += len(me.vertices)

    bvh = BVHTree.FromPolygons(verts, tris)
    verts_np = np.array([[v.x, v.y, v.z] for v in verts], dtype=np.float64)
    tris_np = np.array(tris, dtype=np.int32)
    vnorms_np = np.array(tri_vnorms, dtype=np.float64)
    fnorms_np = np.array(tri_fnorms, dtype=np.float64)
    mat_np = np.array(tri_mat, dtype=np.int32)

    bmin = verts_np.min(axis=0)
    bmax = verts_np.max(axis=0)
    corners = np.array([[x, y, z] for x in (bmin[0], bmax[0]) for y in (bmin[1], bmax[1]) for z in (bmin[2], bmax[2])], dtype=np.float64)
    counts = [int(np.sum(mat_np == c)) for c in range(N_MAT)]
    print(f"[{model_key}] Loaded BVH: {len(tris)} tris, dims={bmax-bmin}, mat_counts={counts}")
    return bvh, verts_np, tris_np, vnorms_np, fnorms_np, mat_np, corners

def barycentric_normal(p, tri_idx, verts_np, tris_np, vnorms_np, fnorms_np):
    i0, i1, i2 = tris_np[tri_idx]
    a, b, c = verts_np[i0], verts_np[i1], verts_np[i2]
    v0 = b - a; v1 = c - a; v2 = p - a
    d00 = np.dot(v0, v0); d01 = np.dot(v0, v1); d11 = np.dot(v1, v1)
    d20 = np.dot(v2, v0); d21 = np.dot(v2, v1)
    denom = d00 * d11 - d01 * d01
    if abs(denom) < 1e-14:
        return fnorms_np[tri_idx]
    v = (d11 * d20 - d01 * d21) / denom
    w = (d00 * d21 - d01 * d20) / denom
    u = 1.0 - v - w
    n = u * vnorms_np[tri_idx, 0] + v * vnorms_np[tri_idx, 1] + w * vnorms_np[tri_idx, 2]
    nl = np.linalg.norm(n)
    return n / nl if nl > 1e-12 else fnorms_np[tri_idx]

def ggx_kernel(mu_s, mu_o, mu_h, mu_d, alpha, F0=0.25):
    # Normalized physical Cook-Torrance GGX microfacet BRDF kernel (multiplied by mu_s):
    #   mu_s * f_GGX = D * F_norm * G / (4 * mu_o)
    # where F_norm(mu_d) = [F0 + (1 - F0)*(1 - mu_d)^5] / max(F0, 0.04) is bounded and
    # scaled so that the user-specified specular reflectance rho_s directly represents
    # the normal-incidence specular albedo (no 0.04 double-attenuation!).
    a2 = alpha * alpha
    denom_d = mu_h * mu_h * (a2 - 1.0) + 1.0
    D = a2 / (math.pi * denom_d * denom_d + 1e-15)
    G_s = 2.0 * mu_s / (mu_s + np.sqrt(a2 + (1.0 - a2) * mu_s * mu_s) + 1e-15)
    G_o = 2.0 * mu_o / (mu_o + np.sqrt(a2 + (1.0 - a2) * mu_o * mu_o) + 1e-15)
    # Mild Schlick grazing boost (physical Fresnel rise at high phase angles, capped cleanly)
    F_boost = 1.0 + (1.0 - F0) * np.power(np.clip(1.0 - mu_d, 0.0, 1.0), 5.0)
    return D * F_boost * G_s * G_o / (4.0 * np.maximum(mu_o, 1e-3))

def raytrace_spin_curve(bvh_pack, u_spin, s_hat, o_hat, roll_deg=0.0, n_grid=N_GRID, m_phi=M_PHI):
    bvh, verts_np, tris_np, vnorms_np, fnorms_np, mat_np, corners = bvh_pack
    u_spin = u_spin / np.linalg.norm(u_spin)
    ref = np.array([0.0, 0.0, 1.0]) if abs(u_spin[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(u_spin, ref); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u_spin, e1)

    phis = np.linspace(0.0, 2.0 * math.pi, m_phi, endpoint=False)
    cr, sr = math.cos(math.radians(roll_deg)), math.sin(math.radians(roll_deg))

    D_tab = np.zeros((N_MAT, m_phi), dtype=np.float64)
    S_tab = np.zeros((N_MAT, len(ALPHA_GRID), m_phi), dtype=np.float64)
    vis_area = np.zeros(m_phi, dtype=np.float64)
    lit_area = np.zeros(m_phi, dtype=np.float64)

    cam_dist = 25.0
    eps_shadow = 2e-3

    for ip, phi in enumerate(phis):
        # Body longitudinal axis (+Z_body) sweeps in flat-spin plane perpendicular to u_spin
        zb = math.cos(phi) * e1 + math.sin(phi) * e2
        w_perp = np.cross(u_spin, zb)
        xb = cr * u_spin + sr * w_perp
        yb = np.cross(zb, xb)
        # Rotation matrix R maps body -> inertial: columns are (xb, yb, zb)
        # Transform inertial s_hat, o_hat into body frame: v_body = R^T v_inert
        s_b = np.array([np.dot(xb, s_hat), np.dot(yb, s_hat), np.dot(zb, s_hat)], dtype=np.float64)
        o_b = np.array([np.dot(xb, o_hat), np.dot(yb, o_hat), np.dot(zb, o_hat)], dtype=np.float64)
        h_b = s_b + o_b
        h_norm = np.linalg.norm(h_b)
        h_b = h_b / h_norm if h_norm > 1e-12 else o_b

        # Camera orthonormal basis in body frame
        cref = np.array([0.0, 0.0, 1.0]) if abs(o_b[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        uc = np.cross(o_b, cref); uc /= np.linalg.norm(uc)
        vc = np.cross(o_b, uc)

        # Tight bounding box of projected 3D corners onto camera plane
        pu = corners @ uc
        pv = corners @ vc
        u0, u1 = float(pu.min()) - 0.15, float(pu.max()) + 0.15
        v0, v1 = float(pv.min()) - 0.15, float(pv.max()) + 0.15
        du = (u1 - u0) / n_grid
        dv = (v1 - v0) / n_grid
        dA = du * dv

        ray_dir = Vector((-o_b[0], -o_b[1], -o_b[2]))
        sun_dir = Vector((s_b[0], s_b[1], s_b[2]))
        base_o = o_b * cam_dist

        # Collect lit pixel hits in lists for fast vectorized BRDF evaluation
        hit_mat = []
        hit_ms = []
        hit_mo = []
        hit_mh = []
        hit_md = []
        n_vis = 0

        us = u0 + (np.arange(n_grid) + 0.5) * du
        vs = v0 + (np.arange(n_grid) + 0.5) * dv

        for u_val in us:
            o_row = base_o + u_val * uc
            for v_val in vs:
                orig = o_row + v_val * vc
                loc, norm, idx, dist = bvh.ray_cast(Vector((orig[0], orig[1], orig[2])), ray_dir, 60.0)
                if idx is None:
                    continue
                n_vis += 1
                p_hit = np.array([loc.x, loc.y, loc.z], dtype=np.float64)
                n_sm = barycentric_normal(p_hit, idx, verts_np, tris_np, vnorms_np, fnorms_np)
                mo = float(np.dot(n_sm, o_b))
                if mo <= 1e-4:
                    # Try geometric face normal (in case thin shell or back side)
                    n_g = np.array([norm.x, norm.y, norm.z], dtype=np.float64)
                    if np.dot(n_g, o_b) < 0.0:
                        n_g = -n_g
                    n_sm = n_g
                    mo = float(np.dot(n_sm, o_b))
                    if mo <= 1e-4:
                        continue
                ms = float(np.dot(n_sm, s_b))
                if ms <= 1e-4:
                    continue
                # Exact secondary Sun shadow ray!
                sh_orig = Vector((p_hit[0] + eps_shadow * n_sm[0],
                                  p_hit[1] + eps_shadow * n_sm[1],
                                  p_hit[2] + eps_shadow * n_sm[2]))
                sh_loc, _, sh_idx, _ = bvh.ray_cast(sh_orig, sun_dir, 30.0)
                if sh_idx is not None:
                    continue  # Occluded from Sun (exact self-shadowing!)

                mh = max(0.0, float(np.dot(n_sm, h_b)))
                md = max(0.0, float(np.dot(o_b, h_b)))
                hit_mat.append(int(mat_np[idx]))
                hit_ms.append(ms)
                hit_mo.append(mo)
                hit_mh.append(mh)
                hit_md.append(md)

        vis_area[ip] = n_vis * dA
        lit_area[ip] = len(hit_mat) * dA
        if not hit_mat:
            continue
        hm = np.array(hit_mat, dtype=np.int32)
        ms_a = np.array(hit_ms, dtype=np.float64)
        mo_a = np.array(hit_mo, dtype=np.float64)
        mh_a = np.array(hit_mh, dtype=np.float64)
        md_a = np.array(hit_md, dtype=np.float64)

        for mc in range(N_MAT):
            mask = (hm == mc)
            if not np.any(mask):
                continue
            D_tab[mc, ip] = dA * np.sum(ms_a[mask]) / math.pi
            # Physical Fresnel F0 per engineering material class:
            # (0=white_tank, 1=bare_metal, 2=mli_foil, 3=nozzle_alloy, 4=cfrp_dark, 5=dark_cavity)
            F0_val = (0.12, 0.68, 0.82, 0.45, 0.08, 0.05)[mc]
            for ka, alp in enumerate(ALPHA_GRID):
                S_tab[mc, ka, ip] = dA * np.sum(ggx_kernel(ms_a[mask], mo_a[mask], mh_a[mask], md_a[mask], alp, F0=F0_val))

    return D_tab, S_tab, vis_area, lit_area

def main():
    # Optional CLI filter: blender --background --python blender_bvh_raytrace.py -- cz3c
    only_model = None
    if "--" in sys.argv:
        extra = sys.argv[sys.argv.index("--") + 1:]
        if extra:
            only_model = extra[0]
    cfg_path = os.path.join(CACHE_DIR, "raytrace_jobs.json")
    jobs = json.load(open(cfg_path, encoding="utf-8"))
    t_start = time.time()

    models_to_run = [only_model] if only_model else jobs["models"]
    for model_key in models_to_run:
        bvh_pack = load_model_bvh(model_key)
        for job in jobs["geometries"]:
            tag = job["tag"]
            # Cylinder is strictly axisymmetric -> skip non-zero roll angles
            if model_key == "cylinder" and float(job.get("roll_deg", 0.0)) != 0.0:
                continue
            out_npz = os.path.join(CACHE_DIR, f"{model_key}__{tag}.npz")
            u_spin = np.array(job["u_spin"], dtype=np.float64)
            s_hat = np.array(job["s_hat"], dtype=np.float64)
            o_hat = np.array(job["o_hat"], dtype=np.float64)
            roll_deg = float(job.get("roll_deg", 0.0))
            t0 = time.time()
            D_tab, S_tab, vis_a, lit_a = raytrace_spin_curve(bvh_pack, u_spin, s_hat, o_hat, roll_deg=roll_deg)
            np.savez_compressed(out_npz, D_tab=D_tab, S_tab=S_tab, vis_area=vis_a, lit_area=lit_a, alpha_grid=ALPHA_GRID)
            print(f"  Raytraced {model_key:8s} x {tag:22s} in {time.time()-t0:.2f}s  max_vis={vis_a.max():.1f} m2  max_lit={lit_a.max():.1f} m2", flush=True)
    print(f"BLENDER BVH RAYTRACING ({models_to_run}) DONE in {time.time()-t_start:.1f}s", flush=True)

if __name__ == "__main__":
    main()
