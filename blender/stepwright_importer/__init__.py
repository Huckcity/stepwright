# SPDX-License-Identifier: GPL-3.0-or-later
# The Blender add-on is GPL-3.0-or-later (required for Blender add-ons); the bundled stepwright
# library and wheels are MIT.
"""Stepwright importer: STEP (AP203/214/242) and IGES into Blender, no OpenCascade needed."""
import os
import time

import bpy
from bpy.props import BoolProperty, EnumProperty, FloatProperty, StringProperty
from bpy_extras.io_utils import ImportHelper
from mathutils import Matrix


def _matrix(m16):
    # column-major 4x4 -> mathutils.Matrix (row-major)
    return Matrix([[m16[c * 4 + r] for c in range(4)] for r in range(4)])


def _material(color, cache):
    key = tuple(round(c, 4) for c in color) if color else None
    if key in cache:
        return cache[key]
    name = "CAD Default" if key is None else "CAD %.2f %.2f %.2f" % key[:3]
    mat = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    rgba = list(color) if color else [0.62, 0.66, 0.72, 1.0]
    mat.diffuse_color = rgba
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    if bsdf:
        bsdf.inputs["Base Color"].default_value = rgba
        bsdf.inputs["Roughness"].default_value = 0.45
        bsdf.inputs["Metallic"].default_value = 0.1
        if rgba[3] < 0.999:
            bsdf.inputs["Alpha"].default_value = rgba[3]
    cache[key] = mat
    return mat


def build_mesh(name, body, mat_cache, smooth_normals):
    import array
    pos = array.array("f")
    pos.frombytes(body["positions"])
    idx = array.array("I")
    idx.frombytes(body["indices"])
    nv, nt = len(pos) // 3, len(idx) // 3
    me = bpy.data.meshes.new(name or "body")
    me.vertices.add(nv)
    me.vertices.foreach_set("co", pos)
    me.loops.add(nt * 3)
    me.loops.foreach_set("vertex_index", idx)
    me.polygons.add(nt)
    me.polygons.foreach_set("loop_start", array.array("i", range(0, nt * 3, 3)))
    me.polygons.foreach_set("loop_total", array.array("i", [3]) * nt)
    # materials per colour group
    groups = body["groups"]
    mats = []
    poly_mat = array.array("i", [0]) * nt
    for first, count, col in groups:
        m = _material(col or body["color"], mat_cache)
        if m not in mats:
            mats.append(m)
        k = mats.index(m)
        for t in range(first, first + count):
            poly_mat[t] = k
    if not mats:
        mats.append(_material(body["color"], mat_cache))
    for m in mats:
        me.materials.append(m)
    me.polygons.foreach_set("material_index", poly_mat)
    me.update(calc_edges=True)
    me.validate(clean_customdata=False)
    me.polygons.foreach_set("use_smooth", array.array("b", [1]) * len(me.polygons))
    if smooth_normals:
        nrm = array.array("f")
        nrm.frombytes(body["normals"])
        # per-vertex normals from the exact surfaces (faces are split, so edges stay sharp)
        if len(nrm) == len(pos):
            me.normals_split_custom_set_from_vertices([tuple(nrm[i * 3:i * 3 + 3]) for i in range(nv)])
    return me


def import_file(context, filepath, tolerance_mm, angle, scale, hierarchy, smooth_normals):
    import stepwright
    t0 = time.time()
    model = stepwright.load(filepath, tolerance=tolerance_mm if tolerance_mm > 0 else None, angle=angle)
    bodies = model.bodies()
    nodes, roots = model.tree()
    mat_cache = {}
    meshes = {}
    base = os.path.splitext(os.path.basename(filepath))[0]
    coll = bpy.data.collections.new(base)
    context.scene.collection.children.link(coll)

    def mesh_for(bi):
        if bi not in meshes:
            meshes[bi] = build_mesh(bodies[bi]["name"] or "%s_%d" % (base, bi), bodies[bi], mat_cache, smooth_normals)
        return meshes[bi]

    unit = Matrix.Scale(scale, 4)  # millimetres -> Blender units
    created = []
    if hierarchy:
        def walk(ni, parent_obj, depth=0):
            n = nodes[ni]
            empty = bpy.data.objects.new(n["name"] or base, None)
            empty.empty_display_size = 0.01
            coll.objects.link(empty)
            empty.parent = parent_obj
            empty.matrix_parent_inverse = Matrix.Identity(4)
            empty.matrix_basis = _matrix(n["matrix"])
            for bi in n["bodies"]:
                ob = bpy.data.objects.new(bodies[bi]["name"] or n["name"] or base, mesh_for(bi))
                coll.objects.link(ob)
                ob.parent = empty
                created.append(ob)
            for c in n["children"]:
                if depth < 64:
                    walk(c, empty, depth + 1)
            return empty
        top = bpy.data.objects.new(base, None)
        coll.objects.link(top)
        top.matrix_basis = unit
        for r in roots:
            walk(r, top)
    else:
        for inst in model.instances():
            bi = inst["body"]
            ob = bpy.data.objects.new(bodies[bi]["name"] or base, mesh_for(bi))
            coll.objects.link(ob)
            ob.matrix_world = unit @ _matrix(inst["matrix"])
            created.append(ob)
    return created, model, time.time() - t0


class IMPORT_OT_stepwright(bpy.types.Operator, ImportHelper):
    """Import a STEP or IGES CAD file"""
    bl_idname = "import_scene.stepwright"
    bl_label = "Import STEP/IGES"
    bl_options = {"REGISTER", "UNDO", "PRESET"}

    filename_ext = ".step"
    filter_glob: StringProperty(default="*.step;*.stp;*.STEP;*.STP;*.igs;*.iges;*.IGS;*.IGES", options={"HIDDEN"})
    tolerance: FloatProperty(name="Chordal tolerance (mm)", description="Maximum distance between mesh and true surface; 0 = 0.1% of the model size", default=0.0, min=0.0, soft_max=1.0, precision=4)
    angle: FloatProperty(name="Angular tolerance (°)", default=20.0, min=2.0, max=60.0)
    units: EnumProperty(name="Scale", items=[("M", "Metres (Blender default)", "1 mm = 0.001 units"), ("MM", "Millimetres", "1 mm = 1 unit")], default="M")
    hierarchy: BoolProperty(name="Keep assembly hierarchy", description="Create empties for assemblies and share meshes between instances", default=True)
    smooth: BoolProperty(name="Exact normals", description="Use surface normals from the CAD geometry", default=True)

    def execute(self, context):
        scale = 0.001 if self.units == "M" else 1.0
        try:
            created, model, dt = import_file(context, self.filepath, self.tolerance, self.angle, scale, self.hierarchy, self.smooth)
        except Exception as e:  # noqa: BLE001
            self.report({"ERROR"}, "Stepwright: %s" % e)
            return {"CANCELLED"}
        self.report({"INFO"}, "Imported %d objects (%d faces) in %.2fs" % (len(created), model.face_count, dt))
        return {"FINISHED"}


def menu_func_import(self, context):
    self.layout.operator(IMPORT_OT_stepwright.bl_idname, text="STEP / IGES (.step, .stp, .igs)")


class STEPWRIGHT_FH_import(bpy.types.FileHandler):
    bl_idname = "STEPWRIGHT_FH_import"
    bl_label = "STEP/IGES"
    bl_import_operator = "import_scene.stepwright"
    bl_file_extensions = ".step;.stp;.igs;.iges"

    @classmethod
    def poll_drop(cls, context):
        return context.area is not None and context.area.type == "VIEW_3D"


classes = (IMPORT_OT_stepwright, STEPWRIGHT_FH_import)


def register():
    for c in classes:
        bpy.utils.register_class(c)
    bpy.types.TOPBAR_MT_file_import.append(menu_func_import)


def unregister():
    bpy.types.TOPBAR_MT_file_import.remove(menu_func_import)
    for c in reversed(classes):
        bpy.utils.unregister_class(c)
