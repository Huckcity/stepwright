"""Headless Blender test: import STEP/IGES through the add-on operator and check the result.

blender -b --factory-startup --python blender/tests/headless_import.py -- FILE [FILE...]
"""
import sys
import bpy
import bmesh

files = sys.argv[sys.argv.index("--") + 1:]
bpy.ops.preferences.addon_enable(module="bl_ext.user_default.stepwright_importer")
ok = True
for f in files:
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.preferences.addon_enable(module="bl_ext.user_default.stepwright_importer")
    r = bpy.ops.import_scene.stepwright(filepath=f, units="MM")
    meshes = [o for o in bpy.data.objects if o.type == "MESH"]
    vol = 0.0
    open_count = 0
    for o in meshes:
        bm = bmesh.new()
        bm.from_mesh(o.data)
        bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=0.0)
        bm.transform(o.matrix_world)
        vol += bm.calc_volume(signed=True)
        if any(not e.is_manifold for e in bm.edges):
            open_count += 1
        bm.free()
    print(f"RESULT {f}: op={r} objects={len(meshes)} empties={sum(o.type=='EMPTY' for o in bpy.data.objects)} materials={len(bpy.data.materials)} volume_mm3={vol:.3f} non_manifold_objects={open_count}")
    ok = ok and r == {"FINISHED"} and len(meshes) > 0
print("ALL_OK" if ok else "FAILED")
