"""
Blender CLI script: Import Space Radar MIT falcon9-stage2-uncompressed.glb,
orient longitudinally along +Z (MVac nozzle at -Z, PAF at +Z), AND upgrade its
placeholder matte PBR materials (originally metallic=0, roughness=1) to realistic
aerospace engineering PBR materials for the Falcon 9 Second Stage (DSCOVR/FT):
  - mat_f9_white_paint    : Glossy white epoxy/polyurethane thermal paint on Al-Li 2195 tanks
  - mat_f9_metal_trim     : Anodized aluminum raceway clips, feedlines, separation hardware
  - mat_f9_thermal_foil   : Silver/warm metallic thermal control foil patches
  - mat_f9_cfrp_black     : Matte black carbon-fiber composite (CFRP) PAF & aft interstage cone
  - mat_mvac_niobium_c103 : Silicide-coated C-103 niobium-alloy radiation-cooled MVac nozzle bell
  - mat_dark_cavity       : Deep interior dark cavity of MVac bell & forward adapter

Exports falcon9_stage2.obj (+ .mtl), .stl, .glb, .blend, and falcon9_stage2_meta.json.
"""
import bpy
import bmesh
import json
import math
import os
from mathutils import Vector, Matrix

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MODELS_DIR = os.path.join(REPO_ROOT, "models_3d", "falcon9_stage2")
GLB_IN = os.path.join(MODELS_DIR, "falcon9-stage2.glb")
OBJ_OUT = os.path.join(MODELS_DIR, "falcon9_stage2.obj")
STL_OUT = os.path.join(MODELS_DIR, "falcon9_stage2.stl")
GLB_OUT = os.path.join(MODELS_DIR, "falcon9_stage2_engineering.glb")
BLEND_OUT = os.path.join(MODELS_DIR, "falcon9_stage2_engineering.blend")
META_OUT = os.path.join(MODELS_DIR, "falcon9_stage2_meta.json")

bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=GLB_IN)

def make_eng_mat(name, color, metallic, roughness, coat=0.0, coat_rough=0.2):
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

# Realistic SpaceX Falcon 9 Stage 2 engineering PBR material library
M_WHITE  = make_eng_mat("mat_f9_white_paint",    (0.90, 0.91, 0.92), metallic=0.06, roughness=0.26, coat=0.35, coat_rough=0.18)
M_METAL  = make_eng_mat("mat_f9_metal_trim",     (0.64, 0.66, 0.69), metallic=0.80, roughness=0.30)
M_FOIL   = make_eng_mat("mat_f9_thermal_foil",   (0.80, 0.76, 0.68), metallic=0.88, roughness=0.22)
M_CFRP   = make_eng_mat("mat_f9_cfrp_black",     (0.065, 0.068, 0.075), metallic=0.12, roughness=0.50)
M_NIOB   = make_eng_mat("mat_mvac_niobium_c103", (0.19, 0.18, 0.21), metallic=0.84, roughness=0.36)
M_CAVITY = make_eng_mat("mat_dark_cavity",       (0.035, 0.035, 0.040), metallic=0.08, roughness=0.88)

ENG_MATS = [M_WHITE, M_METAL, M_FOIL, M_CFRP, M_NIOB, M_CAVITY]

mesh_objs = [o for o in bpy.context.scene.objects if o.type == "MESH"]

# Bake transforms & triangulate
all_pts = []
for obj in mesh_objs:
    mw = obj.matrix_world.copy()
    me = obj.data
    me.transform(mw)
    obj.parent = None
    obj.matrix_world = Matrix.Identity(4)
    bm = bmesh.new()
    bm.from_mesh(me)
    bmesh.ops.triangulate(bm, faces=bm.faces)
    bm.to_mesh(me)
    bm.free()
    for v in me.vertices:
        all_pts.append(v.co.copy())

xs = [p.x for p in all_pts]; ys = [p.y for p in all_pts]; zs = [p.z for p in all_pts]
ext = [max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs)]
longest_axis = int(max(range(3), key=lambda i: ext[i]))
rot = Matrix.Identity(4)
if longest_axis == 0:
    rot = Matrix.Rotation(math.radians(90.0), 4, 'Y')
elif longest_axis == 1:
    rot = Matrix.Rotation(math.radians(90.0), 4, 'X')
for obj in mesh_objs:
    if longest_axis != 2:
        obj.data.transform(rot)

all_pts2 = [v.co.copy() for obj in mesh_objs for v in obj.data.vertices]
min_v = Vector((min(p.x for p in all_pts2), min(p.y for p in all_pts2), min(p.z for p in all_pts2)))
max_v = Vector((max(p.x for p in all_pts2), max(p.y for p in all_pts2), max(p.z for p in all_pts2)))
center = 0.5 * (min_v + max_v)
dims = max_v - min_v
scale_factor = 13.8 / dims.z if dims.z < 5.0 else 1.0
trans = Matrix.Scale(scale_factor, 4) @ Matrix.Translation(-center)
for obj in mesh_objs:
    obj.data.transform(trans)

# Reassign every polygon from placeholder Space Radar hex materials to engineering PBR materials
# using BOTH original linear luminance/chroma AND Z-location (MVac C-103 nozzle at z < -4.2 m,
# dark CFRP aft cone at -4.2 <= z < -2.3 m, dark CFRP PAF at z > +5.4 m!)
eng_counts = {m.name: 0 for m in ENG_MATS}
total_tris = 0

for obj in mesh_objs:
    me = obj.data
    orig_mats = list(me.materials)
    orig_colors = []
    for om in orig_mats:
        bc = [0.7, 0.7, 0.7, 1.0]
        if om and om.use_nodes and om.node_tree:
            for nd in om.node_tree.nodes:
                if nd.type == "BSDF_PRINCIPLED":
                    v = nd.inputs["Base Color"].default_value
                    bc = [float(v[0]), float(v[1]), float(v[2]), float(v[3])]
                    break
        orig_colors.append((om.name if om else "", bc))

    # Save original material indices BEFORE clearing material slots (clearing resets all indices to 0!)
    old_mat_indices = [p.material_index for p in me.polygons]
    me.materials.clear()
    for em in ENG_MATS:
        me.materials.append(em)

    is_foil_obj = ("foil" in obj.name.lower())
    for poly, old_idx in zip(me.polygons, old_mat_indices):
        total_tris += 1
        oname, bc = orig_colors[old_idx] if 0 <= old_idx < len(orig_colors) else ("", [0.7, 0.7, 0.7, 1.0])
        lum = 0.2126 * bc[0] + 0.7152 * bc[1] + 0.0722 * bc[2]
        zc = poly.center.z
        rc = math.hypot(poly.center.x, poly.center.y)
        # Check inward-facing nozzle/PAF cavity normals
        radial_dot = (poly.center.x * poly.normal.x + poly.center.y * poly.normal.y) / max(rc, 1e-6)

        if is_foil_obj or (bc[0] - bc[2] > 0.05 and lum > 0.35):
            new_idx = 2  # mat_f9_thermal_foil
        elif zc < -4.15:
            # Merlin Vacuum engine region!
            if radial_dot < -0.15 or (zc < -4.3 and lum < 0.03):
                new_idx = 5  # mat_dark_cavity (inside MVac bell)
            elif lum > 0.30:
                new_idx = 1  # mat_f9_metal_trim (turbopump/manifold collar)
            else:
                new_idx = 4  # mat_mvac_niobium_c103 (C-103 niobium radiative nozzle extension!)
        elif lum < 0.14:
            # Dark CFRP aft thrust cone (-4.15..-2.3 m) or dark CFRP forward PAF (> +5.3 m)
            if zc > 5.4 and radial_dot < -0.15:
                new_idx = 5  # mat_dark_cavity (open PAF cavity)
            else:
                new_idx = 3  # mat_f9_cfrp_black
        elif lum < 0.45:
            new_idx = 1      # mat_f9_metal_trim
        else:
            new_idx = 0      # mat_f9_white_paint

        poly.material_index = new_idx
        eng_counts[ENG_MATS[new_idx].name] += 1

# Export updated engineering Falcon 9 Stage 2 (.blend, .obj/.mtl, .stl, .glb)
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

all_pts4 = [v.co.copy() for obj in mesh_objs for v in obj.data.vertices]
bbox_min = [min(p.x for p in all_pts4), min(p.y for p in all_pts4), min(p.z for p in all_pts4)]
bbox_max = [max(p.x for p in all_pts4), max(p.y for p in all_pts4), max(p.z for p in all_pts4)]
final_dims = [bbox_max[i] - bbox_min[i] for i in range(3)]

meta = {
    "source": "Space Radar (MIT License) falcon9-stage2.glb + Engineering PBR Material Refinement",
    "objects": [o.name for o in mesh_objs],
    "triangles": total_tris,
    "dimensions_m": final_dims,
    "aspect_ratio_L_over_D": final_dims[2] / max(final_dims[0], final_dims[1]),
    "engineering_material_triangles": eng_counts,
    "engineering_materials": {
        "mat_f9_white_paint": "SpaceX white epoxy/polyurethane thermal-control paint on Al-Li 2195 tanks (glossy, low roughness)",
        "mat_f9_metal_trim": "Anodized aluminum alloy raceway brackets, feedlines, and separation ring",
        "mat_f9_thermal_foil": "Metallic thermal control foil patches",
        "mat_f9_cfrp_black": "Matte black carbon-fiber composite (CFRP) PAF and aft interstage cone",
        "mat_mvac_niobium_c103": "Silicide-coated C-103 niobium alloy radiation-cooled Merlin Vacuum nozzle extension",
        "mat_dark_cavity": "Deep internal cavity of MVac nozzle bell and forward payload adapter",
    },
}
with open(META_OUT, "w", encoding="utf-8") as f:
    json.dump(meta, f, indent=2)
print("Exported engineering-refined Falcon 9 Stage 2:", json.dumps(meta, indent=2))
