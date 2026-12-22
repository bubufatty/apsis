"""
Blender CLI script: Procedurally construct a detailed, multi-component 3D CAD-grade mesh
of the Long March 3C (CZ-3C) Third Stage (Chang'e 5-T1 / WE0913A / 2014-065B) based on
the LM-3A Series Launch Vehicle User's Manual (D = 3.00 m, L = 12.375 m, twin YF-75
cryogenic engines) plus Chang'e 5-T1 forward payload adapter/4M ballast structure.

Also imports the Space Radar Falcon 9 Stage 2 .obj to render a side-by-side 3D studio
comparison figure at identical physical scale!

Outputs (in models_3d/):
  - cz3c_stage3_detailed.blend
  - cz3c_stage3_detailed.obj (+ .mtl with named physical material groups)
  - cz3c_stage3_detailed.stl
  - cz3c_stage3_detailed.glb
  - cz3c_stage3_meta.json
  - rocket_models_3d_comparison.png (rendered comparison of CZ-3C vs Falcon 9)
"""
import bpy
import bmesh
import json
import math
import os
from mathutils import Vector, Matrix

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MODELS_DIR = os.path.join(REPO_ROOT, "models_3d", "cz3c_stage3")
BLEND_OUT = os.path.join(MODELS_DIR, "cz3c_stage3_detailed.blend")
OBJ_OUT = os.path.join(MODELS_DIR, "cz3c_stage3_detailed.obj")
STL_OUT = os.path.join(MODELS_DIR, "cz3c_stage3_detailed.stl")
GLB_OUT = os.path.join(MODELS_DIR, "cz3c_stage3_detailed.glb")
META_OUT = os.path.join(MODELS_DIR, "cz3c_stage3_meta.json")
RENDER_OUT = os.path.join(MODELS_DIR, "rocket_models_3d_comparison.png")
F9_OBJ = os.path.join(REPO_ROOT, "models_3d", "falcon9_stage2", "falcon9_stage2.obj")

bpy.ops.wm.read_factory_settings(use_empty=True)

# ---------------------------------------------------------------------------
# Material library (physically motivated PBR & optical reflectance classes)
# ---------------------------------------------------------------------------
def make_mat(name, color, metallic=0.0, roughness=0.4, coat=0.0, coat_rough=0.25):
    mat = bpy.data.materials.new(name=name)
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    bsdf.inputs["Base Color"].default_value = (*color, 1.0)
    bsdf.inputs["Metallic"].default_value = metallic
    bsdf.inputs["Roughness"].default_value = roughness
    if "Coat Weight" in bsdf.inputs:
        bsdf.inputs["Coat Weight"].default_value = coat
        bsdf.inputs["Coat Roughness"].default_value = coat_rough
    return mat

# Realistic CZ-3C Stage 3 (Chang'e 5-T1 / WE0913A, 7.3 yr space-weathered) engineering PBR materials:
# - Cryogenic LH2/LOx tanks: rigid PU insulation foam + white TiO2/ZnO thermal-control paint
#   (slightly UV-yellowed/off-white & slightly rougher micro-texture than Falcon 9 glossy epoxy paint)
MAT_WHITE_TANK   = make_mat("mat_cz3c_cryo_foam_paint", (0.83, 0.80, 0.75), metallic=0.04, roughness=0.46, coat=0.12, coat_rough=0.35)
# - Exposed machined Al-Li / 2219 aluminum intertank collar, raceways, helium spheres, ACS pods
MAT_BARE_METAL   = make_mat("mat_cz3c_al_alloy",        (0.71, 0.73, 0.75), metallic=0.86, roughness=0.28)
# - Gold Kapton / aluminized polyimide MLI on forward instrument bay, 4M experiment unit & aft heat shield
MAT_GOLD_MLI     = make_mat("mat_cz3c_kapton_mli",      (0.89, 0.64, 0.13), metallic=0.92, roughness=0.20)
# - Anodized aluminum conical payload adapter (PAF)
MAT_FWD_ADAPTER  = make_mat("mat_cz3c_fwd_adapter",     (0.76, 0.77, 0.78), metallic=0.52, roughness=0.33)
# - Deep shadowed optical cavities (recessed aft thrust bay, hollow YF-75 interiors, PAF cavity)
MAT_DARK_CAVITY  = make_mat("mat_dark_cavity",          (0.035, 0.035, 0.040), metallic=0.08, roughness=0.88)
# - Twin YF-75 regeneratively cooled nickel-alloy / stainless tubular nozzles (dark oxidized steel-gray)
MAT_NOZZLE_DARK  = make_mat("mat_yf75_nozzle",          (0.24, 0.23, 0.25), metallic=0.78, roughness=0.35)
# - Painted aluminum aft interstage skirt (slightly cooler white aluminum paint, no thick cryo foam)
MAT_INTERSTAGE   = make_mat("mat_cz3c_aft_skirt",       (0.82, 0.83, 0.84), metallic=0.14, roughness=0.38)

# Helper to create revolved lathe surface around Z (or offset axis)
def add_lathe(name, profile_rz, mat, segs=64, offset=(0.0, 0.0, 0.0), close_bottom=False, close_top=False, double_sided_thickness=0.0):
    bm = bmesh.new()
    rings = []
    for r, z in profile_rz:
        if r < 1e-5:
            v = bm.verts.new((offset[0], offset[1], z + offset[2]))
            rings.append([v])
        else:
            ring = []
            for i in range(segs):
                th = 2.0 * math.pi * i / segs
                ring.append(bm.verts.new((offset[0] + r * math.cos(th), offset[1] + r * math.sin(th), z + offset[2])))
            rings.append(ring)

    for k in range(len(rings) - 1):
        r0, r1 = rings[k], rings[k + 1]
        if len(r0) == 1 and len(r1) > 1:
            for i in range(segs):
                bm.faces.new((r0[0], r1[(i + 1) % segs], r1[i]))
        elif len(r0) > 1 and len(r1) == 1:
            for i in range(segs):
                bm.faces.new((r0[i], r0[(i + 1) % segs], r1[0]))
        elif len(r0) > 1 and len(r1) > 1:
            for i in range(segs):
                bm.faces.new((r0[i], r0[(i + 1) % segs], r1[(i + 1) % segs], r1[i]))

    if close_bottom and len(rings[0]) > 1:
        bm.faces.new(list(reversed(rings[0])))
    if close_top and len(rings[-1]) > 1:
        bm.faces.new(rings[-1])

    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    bmesh.ops.triangulate(bm, faces=bm.faces)

    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    obj = bpy.data.objects.new(name, me)
    for p in me.polygons:
        p.use_smooth = True
    mod = obj.modifiers.new(name="EdgeSplit", type='EDGE_SPLIT')
    mod.split_angle = math.radians(18.0)
    mod.use_edge_angle = True
    obj.data.materials.append(mat)
    bpy.context.collection.objects.link(obj)
    return obj

def add_box(name, size_xyz, center_xyz, mat, rot_z=0.0):
    bm = bmesh.new()
    bmesh.ops.create_cube(bm, size=1.0)
    bmesh.ops.scale(bm, vec=size_xyz, verts=bm.verts)
    if abs(rot_z) > 1e-6:
        bmesh.ops.rotate(bm, matrix=Matrix.Rotation(rot_z, 3, 'Z'), verts=bm.verts)
    bmesh.ops.translate(bm, vec=center_xyz, verts=bm.verts)
    bmesh.ops.triangulate(bm, faces=bm.faces)
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    obj = bpy.data.objects.new(name, me)
    for p in me.polygons:
        p.use_smooth = True
    mod = obj.modifiers.new(name="EdgeSplit", type='EDGE_SPLIT')
    mod.split_angle = math.radians(18.0)
    mod.use_edge_angle = True
    obj.data.materials.append(mat)
    bpy.context.collection.objects.link(obj)
    return obj

def add_uv_sphere(name, radius, center_xyz, mat, segs=24, rings=16):
    bm = bmesh.new()
    bmesh.ops.create_uvsphere(bm, u_segments=segs, v_segments=rings, radius=radius)
    bmesh.ops.translate(bm, vec=center_xyz, verts=bm.verts)
    bmesh.ops.triangulate(bm, faces=bm.faces)
    me = bpy.data.meshes.new(name)
    bm.to_mesh(me)
    bm.free()
    obj = bpy.data.objects.new(name, me)
    for p in me.polygons:
        p.use_smooth = True
    mod = obj.modifiers.new(name="EdgeSplit", type='EDGE_SPLIT')
    mod.split_angle = math.radians(18.0)
    mod.use_edge_angle = True
    obj.data.materials.append(mat)
    bpy.context.collection.objects.link(obj)
    return obj

# ---------------------------------------------------------------------------
# Coordinate Convention: Z along longitudinal symmetry axis
# Total CZ-3C Third Stage length = 12.375 m (from aft nozzle exit plane z=-6.1875 m
# to forward Chang'e 5-T1 payload separation plane z=+6.1875 m), Diameter D = 3.00 m (R = 1.50 m).
#
# Longitudinal breakdown (bottom-up from z = -6.1875 m to +6.1875 m):
#   [-6.1875, -4.55] : Twin YF-75 gimbaled cryogenic engine nozzles protruding from aft thrust bay
#   [-4.95,  -3.65]  : Aft cylindrical skirt / interstage ring (D=3.00 m, open recessed engine bay!)
#   [-3.65,  -1.15]  : Lower LOx tank section (D=3.00 m, white painted with circumferential weld rings)
#   [-1.15,  -0.75]  : Common bulkhead / intertank structural ring + flanged collar (bare metal)
#   [-0.75,  +3.95]  : Upper LH2 cryogenic main tank (D=3.00 m, white painted thermal-control skin)
#   [+3.95,  +4.65]  : Forward avionics / instrument bay cylinder (D=3.00 m, gold MLI thermal wrap + white band)
#   [+4.65,  +5.95]  : Forward conical payload adapter (D=3.00 m -> 1.50 m) + open separation cavity
#   [+5.45,  +6.1875]: Chang'e 5-T1 4M lunar-flyby experiment/ballast ring & forward clampband flange
# ---------------------------------------------------------------------------
R = 1.50

# 1. Main white propellant tanks (LOx + LH2 cylindrical skin with subtle weld steps)
add_lathe("CZ3C_LOx_Tank", [
    (1.48, -3.65), (1.50, -3.60), (1.50, -2.40), (1.512, -2.38), (1.512, -2.32),
    (1.50, -2.30), (1.50, -1.15)
], MAT_WHITE_TANK, segs=72)

add_lathe("CZ3C_LH2_Tank", [
    (1.50, -0.75), (1.50, 0.80), (1.512, 0.82), (1.512, 0.88), (1.50, 0.90),
    (1.50, 2.45), (1.512, 2.47), (1.512, 2.53), (1.50, 2.55), (1.50, 3.95)
], MAT_WHITE_TANK, segs=72)

# 2. Intertank structural collar (bare aluminum alloy with stiffening ribs)
add_lathe("CZ3C_Intertank_Ring", [
    (1.50, -1.15), (1.525, -1.12), (1.525, -1.04), (1.505, -1.02),
    (1.505, -0.88), (1.525, -0.86), (1.525, -0.78), (1.50, -0.75)
], MAT_BARE_METAL, segs=72)

# 3. Forward instrument unit / equipment bay (wrapped in reflective gold MLI + metallic structural rings)
add_lathe("CZ3C_Instrument_Bay_MLI", [
    (1.50, 3.95), (1.51, 3.98), (1.51, 4.58), (1.50, 4.65)
], MAT_GOLD_MLI, segs=72)
add_lathe("CZ3C_Instrument_Bay_Flanges", [
    (1.50, 3.93), (1.53, 3.95), (1.53, 4.02), (1.50, 4.04)
], MAT_BARE_METAL, segs=72)
add_lathe("CZ3C_Fwd_Shoulder_Flange", [
    (1.50, 4.60), (1.53, 4.62), (1.53, 4.70), (1.49, 4.72)
], MAT_BARE_METAL, segs=72)

# 4. Forward conical payload adapter (outer metallic frustum + recessed inner dark cavity + clampband ring)
add_lathe("CZ3C_Fwd_Adapter_Cone", [
    (1.50, 4.65), (1.35, 5.00), (1.12, 5.45), (0.88, 5.95), (0.82, 5.95),
    (0.82, 5.88), (0.98, 5.45), (1.18, 5.00), (1.28, 4.72)
], MAT_FWD_ADAPTER, segs=64)

# Inner dark recessed bulkhead floor inside forward payload adapter
add_lathe("CZ3C_Fwd_Adapter_Cavity", [
    (0.0, 4.70), (1.26, 4.70), (0.84, 5.86), (0.81, 5.86), (1.23, 4.68), (0.0, 4.68)
], MAT_DARK_CAVITY, segs=48)

# Forward separation clampband ring + Chang'e 5-T1 4M experiment / ballast assembly
add_lathe("CZ3C_Clampband_Ring", [
    (0.84, 5.90), (0.91, 5.92), (0.91, 6.06), (0.86, 6.08), (0.86, 6.1875), (0.76, 6.1875), (0.76, 5.95)
], MAT_BARE_METAL, segs=64)

# Chang'e 5-T1 4M/DFH-3A forward ballast & experiment box (asymmetric forward bright metallic/MLI unit)
add_box("CZ3C_4M_Experiment_Box", (0.52, 0.42, 0.34), (0.62, 0.0, 5.96), MAT_GOLD_MLI, rot_z=0.15)
add_box("CZ3C_4M_Avionics_Bracket", (0.38, 0.36, 0.26), (-0.56, 0.12, 5.92), MAT_BARE_METAL, rot_z=-0.2)

# 5. Aft interstage skirt & DEEP recessed dark engine thrust bay (crucial for asymmetric optical trough!)
# Outer white/metallic cylindrical skirt with thick wall turning inward into deep dark bay
add_lathe("CZ3C_Aft_Skirt_Outer", [
    (1.48, -3.65), (1.50, -3.65), (1.50, -4.62), (1.46, -4.65), (1.40, -4.65), (1.40, -4.58)
], MAT_INTERSTAGE, segs=72)

# Inner recessed dark aft thrust bay walls & curved aft tank dome (deep optical cavity)
add_lathe("CZ3C_Aft_Engine_Bay_Cavity", [
    (1.40, -4.58), (1.38, -3.62), (1.05, -3.35), (0.55, -3.22), (0.0, -3.18)
], MAT_DARK_CAVITY, segs=64)

# Aft skirt gold thermal blanket lip ring around engine bay rim
add_lathe("CZ3C_Aft_Thermal_Shield", [
    (1.38, -3.80), (1.10, -3.88), (0.82, -4.22), (0.80, -4.22), (1.08, -3.85), (1.36, -3.78)
], MAT_GOLD_MLI, segs=48)

# 6. Twin YF-75 liquid hydrogen-oxygen gimbaled cryogenic rocket engine nozzles!
# Parabolic Rao bell profile: throat r=0.14 m at z=-4.20 m -> exit r=0.52 m (D=1.04 m) at z=-6.1875 m
def make_yf75_nozzle(idx, x_off):
    # Outer bell wall + inner dark bell wall (creates realistic hollow nozzle shadows!)
    z_throat = -4.28
    z_exit = -6.1875
    n_pts = 18
    outer_prof = []
    inner_prof = []
    for i in range(n_pts + 1):
        t = i / n_pts
        z = z_throat + t * (z_exit - z_throat)
        # Parabolic Rao bell curve
        r_out = 0.14 + 0.38 * (1.0 - (1.0 - t) ** 1.65)
        # Add subtle cooling stiffening rings at t=0.45 and t=0.78
        if abs(t - 0.45) < 0.035 or abs(t - 0.78) < 0.035:
            r_out += 0.022
        outer_prof.append((r_out, z))
        inner_prof.append((max(0.05, r_out - 0.028), z))
    # Build outer nozzle shell (dark metallic carbon/alloy)
    prof_closed = [(0.18, -3.85), (0.14, z_throat)] + outer_prof + [(0.50, z_exit)]
    add_lathe(f"CZ3C_YF75_Nozzle_{idx}_Outer", prof_closed, MAT_NOZZLE_DARK, segs=48, offset=(x_off, 0.0, 0.0))
    # Inner hollow cavity of nozzle bell (very dark carbon)
    prof_inner = list(reversed(inner_prof)) + [(0.0, z_throat + 0.08)]
    add_lathe(f"CZ3C_YF75_Nozzle_{idx}_Inner", prof_inner, MAT_DARK_CAVITY, segs=48, offset=(x_off, 0.0, 0.0))
    # Engine turbopump / gimbal housing above throat
    add_lathe(f"CZ3C_YF75_Gimbal_{idx}", [
        (0.0, -3.45), (0.28, -3.48), (0.30, -3.90), (0.19, -4.18), (0.0, -4.18)
    ], MAT_BARE_METAL, segs=24, offset=(x_off, 0.0, 0.0))

make_yf75_nozzle(1, +0.62)
make_yf75_nozzle(2, -0.62)

# 7. External structural details (propellant feedlines, cable raceways, helium spheres, ACS thruster pods)
# Two opposing longitudinal external cable/feedline raceways along tank exterior (real CZ-3C feature!)
add_box("CZ3C_Raceway_PlusY",  (0.14, 0.11, 7.80), (0.0, +1.535, +0.25), MAT_BARE_METAL)
add_box("CZ3C_Raceway_MinusY", (0.11, 0.09, 7.20), (0.0, -1.525, +0.15), MAT_BARE_METAL)

# Four helium pressurization spheres tucked inside the aft thrust bay perimeter
for k in range(4):
    ang = math.radians(45.0 + 90.0 * k)
    add_uv_sphere(f"CZ3C_Helium_Sphere_{k+1}", 0.24, (1.02 * math.cos(ang), 1.02 * math.sin(ang), -4.18), MAT_BARE_METAL)

# Four attitude control system (ACS) thruster pods on the aft skirt exterior
for k in range(4):
    ang = math.radians(90.0 * k + 22.5)
    cx, cy = 1.54 * math.cos(ang), 1.54 * math.sin(ang)
    add_box(f"CZ3C_ACS_Pod_{k+1}", (0.14, 0.18, 0.44), (cx, cy, -4.32), MAT_BARE_METAL, rot_z=ang)

# Apply EdgeSplit modifiers cleanly before export so OBJ/STL/GLB get crisp split normals
bpy.context.view_layer.update()
for o in [o for o in bpy.context.scene.objects if o.type == "MESH"]:
    if o.modifiers:
        bpy.context.view_layer.objects.active = o
        for m in list(o.modifiers):
            bpy.ops.object.modifier_apply(modifier=m.name)

# 8. Export CZ-3C Third Stage in all formats (.blend, .obj, .stl, .glb)
cz_objs = [o for o in bpy.context.scene.objects if o.type == "MESH"]
total_tris = sum(len(o.data.polygons) for o in cz_objs)
all_pts = [v.co.copy() for o in cz_objs for v in o.data.vertices]
bbox_min = [min(p.x for p in all_pts), min(p.y for p in all_pts), min(p.z for p in all_pts)]
bbox_max = [max(p.x for p in all_pts), max(p.y for p in all_pts), max(p.z for p in all_pts)]
dims = [bbox_max[i] - bbox_min[i] for i in range(3)]

bpy.ops.object.select_all(action='SELECT')
bpy.ops.wm.save_as_mainfile(filepath=BLEND_OUT)
bpy.ops.wm.obj_export(
    filepath=OBJ_OUT,
    export_selected_objects=True,
    export_materials=True,
    export_triangulated_mesh=True,
    forward_axis='Y',
    up_axis='Z',
)
bpy.ops.wm.stl_export(
    filepath=STL_OUT,
    export_selected_objects=True,
    forward_axis='Y',
    up_axis='Z',
)
bpy.ops.export_scene.gltf(filepath=GLB_OUT, export_format='GLB')

meta = {
    "model": "Long March 3C (CZ-3C) Third Stage (Chang'e 5-T1 / WE0913A)",
    "reference": "LM-3A Series Launch Vehicle User's Manual (D=3.00 m, L=12.375 m, 2x YF-75)",
    "components": len(cz_objs),
    "triangles": total_tris,
    "bbox_min_m": bbox_min,
    "bbox_max_m": bbox_max,
    "dimensions_m": dims,
    "aspect_ratio_L_over_D": dims[2] / 3.0,
    "materials": sorted(list({m.name for o in cz_objs for m in o.data.materials if m})),
}
with open(META_OUT, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=2)
print("Exported CZ-3C Stage 3 detailed model:", json.dumps(meta, indent=2))

# ---------------------------------------------------------------------------
# 9. Render high-res side-by-side studio comparison: CZ-3C Stage 3 vs Falcon 9 Stage 2
# ---------------------------------------------------------------------------
# Shift CZ-3C to X = -3.4 m and tilt slightly to show twin nozzles + forward adapter
for o in cz_objs:
    o.location.x = -3.2
    o.rotation_euler = (math.radians(14.0), math.radians(-8.0), math.radians(28.0))

if os.path.exists(F9_OBJ):
    before = set(bpy.context.scene.objects)
    bpy.ops.wm.obj_import(filepath=F9_OBJ, forward_axis='Y', up_axis='Z')
    f9_objs = [o for o in bpy.context.scene.objects if o not in before and o.type == "MESH"]
    for o in f9_objs:
        o.location.x = +3.2
        o.rotation_euler = (math.radians(14.0), math.radians(-8.0), math.radians(28.0))

# Studio lighting & camera (Cycles CPU for crisp physical shadows!)
scene = bpy.context.scene
scene.render.engine = 'CYCLES'
scene.cycles.device = 'CPU'
scene.cycles.samples = 48
scene.cycles.use_denoising = True
scene.render.resolution_x = 1600
scene.render.resolution_y = 1000
scene.render.film_transparent = False

world = bpy.data.worlds.new("StudioWorld")
scene.world = world
world.use_nodes = True
bg = world.node_tree.nodes.get("Background")
bg.inputs["Color"].default_value = (0.04, 0.05, 0.08, 1.0)
bg.inputs["Strength"].default_value = 0.6

def add_light(name, ltype, loc, rot_deg, energy, color=(1, 1, 1)):
    ld = bpy.data.lights.new(name=name, type=ltype)
    ld.energy = energy
    ld.color = color
    lo = bpy.data.objects.new(name=name, object_data=ld)
    lo.location = loc
    lo.rotation_euler = tuple(math.radians(a) for a in rot_deg)
    bpy.context.collection.objects.link(lo)

add_light("SunKey", 'SUN', (12, -14, 10), (55, 0, 38), 4.2, (1.0, 0.98, 0.94))
add_light("RimFill", 'SUN', (-14, 10, -4), (115, 0, -135), 1.0, (0.75, 0.85, 1.0))

cam_data = bpy.data.cameras.new("StudioCam")
cam_data.lens = 50.0
cam = bpy.data.objects.new("StudioCam", cam_data)
cam.location = (0.0, -35.5, -2.5)
direction = Vector((0.0, 0.0, -0.3)) - cam.location
cam.rotation_euler = direction.to_track_quat('-Z', 'Y').to_euler()
bpy.context.collection.objects.link(cam)
scene.camera = cam

scene.render.filepath = RENDER_OUT
bpy.ops.render.render(write_still=True)
print("Rendered side-by-side 3D comparison to:", RENDER_OUT)
