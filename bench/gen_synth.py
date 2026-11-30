#!/usr/bin/env python3
"""Generate a synthetic STEP/IGES corpus with OpenCascade (MIT, part of stepwright's bench).

Families exercise surface types the KiCad library rarely uses: B-spline lofts and sweeps,
revolved and extruded splines, offsets, fillets (tori, spheres, rolling-ball B-splines), shells,
boolean intersection curves, sphere caps and cone apexes, inch units, AP203/AP214/AP242
schemas, and coloured, instanced XCAF assemblies.

usage: gen_synth.py OUTDIR [--count-scale 1.0]
"""
import math, os, random, sys
import OCP.OCP.collections as C
from OCP.gp import gp_Pnt, gp_Vec, gp_Dir, gp_Ax1, gp_Ax2, gp_Trsf, gp_GTrsf, gp_Circ, gp_Elips, gp_Pln, gp_Mat
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeRevol, BRepPrimAPI_MakePrism)
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse, BRepAlgoAPI_Common
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet, BRepFilletAPI_MakeChamfer
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections, BRepOffsetAPI_MakeThickSolid, BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_MakeOffsetShape
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_Transform, BRepBuilderAPI_GTransform, BRepBuilderAPI_MakePolygon)
from OCP.GeomAPI import GeomAPI_PointsToBSpline, GeomAPI_Interpolate
from OCP.Geom import Geom_CylindricalSurface
from OCP.Geom2d import Geom2d_Line
from OCP.gp import gp_Pnt2d, gp_Dir2d
from OCP.GC import GC_MakeArcOfCircle
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopoDS import TopoDS, TopoDS_Compound
TopTools_ListOfShape = C.List_TopoDS_Shape
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
from OCP.IGESControl import IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.BRep import BRep_Builder
from OCP.BRepLib import BRepLib


R = random.Random(20261130)

def arr(pts):
    a = C.Array1_gp_Pnt(1, len(pts))
    for i, p in enumerate(pts):
        a.SetValue(i + 1, gp_Pnt(*p))
    return a

def spline(pts, closed=False):
    if closed:
        h = C.HArray1_gp_Pnt(1, len(pts))
        for i, p in enumerate(pts): h.SetValue(i + 1, gp_Pnt(*p))
        it = GeomAPI_Interpolate(h, True, 1e-6); it.Perform(); return it.Curve()
    return GeomAPI_PointsToBSpline(arr(pts)).Curve()

def edges(shape):
    ex = TopExp_Explorer(shape, TopAbs_EDGE); out = []
    while ex.More(): out.append(TopoDS.Edge(ex.Current())); ex.Next()
    return out

def fillet_all(shape, r):
    mk = BRepFilletAPI_MakeFillet(shape)
    for e in edges(shape): mk.Add(r, e)
    mk.Build()
    return mk.Shape() if mk.IsDone() else shape

def fillet_some(shape, r, frac):
    mk = BRepFilletAPI_MakeFillet(shape)
    es = edges(shape); n = 0
    for e in es:
        if R.random() < frac: mk.Add(r, e); n += 1
    if n == 0: return shape
    mk.Build()
    return mk.Shape() if mk.IsDone() else shape

def wire_of(curves):
    mw = BRepBuilderAPI_MakeWire()
    for c in curves: mw.Add(BRepBuilderAPI_MakeEdge(c).Edge())
    return mw.Wire()

def u(a, b): return R.uniform(a, b)

# ---------------------------------------------------------------- families
def f_fillet_box():
    a, b, c = u(10, 60), u(10, 60), u(5, 40)
    s = BRepPrimAPI_MakeBox(a, b, c).Shape()
    return fillet_all(s, min(a, b, c) * u(0.05, 0.3))

def f_holes_chamfer():
    a, b, c = u(30, 80), u(20, 60), u(5, 20)
    s = BRepPrimAPI_MakeBox(a, b, c).Shape()
    for _ in range(R.randint(1, 6)):
        r = u(1, min(a, b) / 8); x, y = u(r + 1, a - r - 1), u(r + 1, b - r - 1)
        through = R.random() < 0.6
        h = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(x, y, -1 if through else c * u(0.3, 0.8)), gp_Dir(0, 0, 1)), r, c + 2).Shape()
        s = BRepAlgoAPI_Cut(s, h).Shape()
    mk = BRepFilletAPI_MakeChamfer(s)
    for e in edges(s)[:8]:
        if R.random() < 0.5: mk.Add(min(a, b, c) * 0.05, e)
    try:
        mk.Build()
        if mk.IsDone(): s = mk.Shape()
    except Exception: pass
    return s

def f_revolve_spline():
    n = R.randint(4, 8); h = u(10, 60)
    pts = [(u(3, 20), 0, h * i / (n - 1)) for i in range(n)]
    prof = spline(pts)
    e = BRepBuilderAPI_MakeEdge(prof).Edge()
    p0, p1 = gp_Pnt(*pts[0]), gp_Pnt(*pts[-1])
    a0, a1 = gp_Pnt(0, 0, pts[0][2]), gp_Pnt(0, 0, pts[-1][2])
    w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(a0, p0).Edge(), e, BRepBuilderAPI_MakeEdge(p1, a1).Edge(), BRepBuilderAPI_MakeEdge(a1, a0).Edge()).Wire()
    f = BRepBuilderAPI_MakeFace(w).Face()
    ang = 2 * math.pi if R.random() < 0.6 else u(1.0, 5.5)
    return BRepPrimAPI_MakeRevol(f, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), ang).Shape()

def f_loft():
    secs = []
    n = R.randint(2, 4); h = u(10, 50)
    ts = BRepOffsetAPI_ThruSections(True, R.random() < 0.5)
    for i in range(n):
        z = h * i / (n - 1)
        kind = R.choice(["circ", "ell", "poly", "spl"])
        if kind == "circ":
            w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), u(4, 15))).Edge()).Wire()
        elif kind == "ell":
            A, B = sorted([u(4, 15), u(4, 15)], reverse=True)
            w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Elips(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), A, B)).Edge()).Wire()
        elif kind == "poly":
            k = R.randint(3, 6); r = u(5, 15)
            pg = BRepBuilderAPI_MakePolygon()
            for j in range(k): pg.Add(gp_Pnt(r * math.cos(2 * math.pi * j / k), r * math.sin(2 * math.pi * j / k), z))
            pg.Close(); w = pg.Wire()
        else:
            k = R.randint(5, 8)
            pts = [((u(5, 12)) * math.cos(2 * math.pi * j / k), (u(5, 12)) * math.sin(2 * math.pi * j / k), z) for j in range(k)]
            w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(spline(pts, True)).Edge()).Wire()
        ts.AddWire(w)
    ts.CheckCompatibility(False)
    ts.Build()
    return ts.Shape()

def f_sweep_helix():
    r, pitch, turns, rr = u(5, 15), u(3, 8), u(1, 3), u(0.6, 1.5)
    from OCP.gp import gp_Ax3
    surf = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), r)
    line = Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(2 * math.pi, pitch))
    L = turns * math.sqrt((2 * math.pi) ** 2 + pitch ** 2)
    e = BRepBuilderAPI_MakeEdge(line, surf, 0.0, L).Edge()
    BRepLib.BuildCurves3d_s(e)
    spine = BRepBuilderAPI_MakeWire(e).Wire()
    prof = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(r, 0, 0), gp_Dir(0, 1, pitch / (2 * math.pi * r))), rr)).Edge()).Wire()
    ps = BRepOffsetAPI_MakePipeShell(spine)
    ps.SetMode(gp_Dir(0, 0, 1))
    ps.Add(prof); ps.Build(); ps.MakeSolid()
    return ps.Shape()

def f_spline_prism():
    k = R.randint(5, 9)
    pts = [(u(8, 20) * math.cos(2 * math.pi * j / k), u(8, 20) * math.sin(2 * math.pi * j / k), 0) for j in range(k)]
    w = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(spline(pts, True)).Edge()).Wire()
    f = BRepBuilderAPI_MakeFace(w).Face()
    s = BRepPrimAPI_MakePrism(f, gp_Vec(u(-3, 3), u(-3, 3), u(5, 30))).Shape()
    if R.random() < 0.6:
        s = BRepAlgoAPI_Cut(s, BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -1), gp_Dir(0, 0, 1)), u(1, 4), 60).Shape()).Shape()
    return s

def f_sphere_cuts():
    r = u(5, 25)
    s = BRepPrimAPI_MakeSphere(r).Shape()
    for _ in range(R.randint(1, 3)):
        d = gp_Dir(u(-1, 1), u(-1, 1), u(-1, 1))
        off = u(-0.7, 0.7) * r
        big = 4 * r
        b = BRepPrimAPI_MakeBox(gp_Ax2(gp_Pnt(d.X() * off - big / 2, d.Y() * off - big / 2, d.Z() * off), gp_Dir(0, 0, 1)), big, big, big).Shape()
        t = gp_Trsf(); t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(u(-1, 1), u(-1, 1), 1)), u(0, 3))
        b = BRepBuilderAPI_Transform(b, t).Shape()
        s = BRepAlgoAPI_Cut(s, b).Shape()
    return s

def f_cone_torus():
    kind = R.choice(["cone", "frustum", "torus", "torus_part"])
    if kind == "cone":
        return BRepPrimAPI_MakeCone(u(3, 15), 0.0, u(5, 30)).Shape()
    if kind == "frustum":
        s = BRepPrimAPI_MakeCone(u(5, 15), u(1, 5), u(5, 30)).Shape()
        return fillet_some(s, 0.5, 0.5)
    if kind == "torus":
        R1 = u(8, 25); return BRepPrimAPI_MakeTorus(R1, R1 * u(0.1, 0.45)).Shape()
    R1 = u(8, 25)
    return BRepPrimAPI_MakeTorus(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), R1, R1 * u(0.1, 0.45), u(1, 5)).Shape()

def f_shell():
    a, b, c = u(20, 60), u(20, 60), u(10, 40)
    s = BRepPrimAPI_MakeBox(a, b, c).Shape()
    s = fillet_all(s, min(a, b, c) * 0.15)
    # remove the top face
    ex = TopExp_Explorer(s, TopAbs_FACE); top = None; best = -1e9
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    while ex.More():
        f = TopoDS.Face(ex.Current()); g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g)
        z = g.CentreOfMass().Z()
        if z > best: best = z; top = f
        ex.Next()
    lst = TopTools_ListOfShape(); lst.Append(top)
    mk = BRepOffsetAPI_MakeThickSolid(); mk.MakeThickSolidByJoin(s, lst, -min(a, b, c) * 0.06, 1e-3)
    mk.Build()
    return mk.Shape()

def f_offset():
    s = f_fillet_box() if R.random() < 0.5 else BRepPrimAPI_MakeCylinder(u(5, 15), u(5, 30)).Shape()
    mk = BRepOffsetAPI_MakeOffsetShape(); mk.PerformByJoin(s, u(0.5, 2.0), 1e-3)
    return mk.Shape()

def f_cyl_union():
    r1, r2 = u(4, 12), u(2, 10)
    a = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, -20), gp_Dir(0, 0, 1)), r1, 40).Shape()
    b = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-20, u(-2, 2), u(-5, 5)), gp_Dir(1, 0, u(-0.3, 0.3))), r2, 40).Shape()
    s = BRepAlgoAPI_Fuse(a, b).Shape()
    if R.random() < 0.5: s = fillet_some(s, min(r1, r2) * 0.2, 0.4)
    return s

def f_ellipsoid():
    s = BRepPrimAPI_MakeSphere(u(5, 15)).Shape()
    g = gp_GTrsf(); g.SetValue(1, 1, u(0.5, 2)); g.SetValue(2, 2, u(0.5, 2)); g.SetValue(3, 3, u(0.5, 2))
    return BRepBuilderAPI_GTransform(s, g, True).Shape()

def f_bracket():
    a, b, c = u(40, 90), u(20, 40), u(4, 10)
    base = BRepPrimAPI_MakeBox(a, b, c).Shape()
    wall = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), c, b, u(20, 50)).Shape()
    s = BRepAlgoAPI_Fuse(base, wall).Shape()
    for _ in range(R.randint(1, 3)):
        x = u(c + 6, a - 6)
        slot = BRepPrimAPI_MakeBox(gp_Pnt(x, b * 0.3, -1), u(2, 5), b * 0.4, c + 2).Shape()
        s = BRepAlgoAPI_Cut(s, slot).Shape()
    boss = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(a * 0.7, b / 2, c), gp_Dir(0, 0, 1)), u(3, 8), u(3, 10)).Shape()
    s = BRepAlgoAPI_Fuse(s, boss).Shape()
    return fillet_some(s, 1.0, 0.3)

FAMILIES = [f_fillet_box, f_holes_chamfer, f_revolve_spline, f_loft, f_sweep_helix, f_spline_prism, f_sphere_cuts,
            f_cone_torus, f_shell, f_offset, f_cyl_union, f_ellipsoid, f_bracket]

def write_step(shape, path, schema="AP214", unit="MM"):
    Interface_Static.SetCVal_s("write.step.schema", schema)
    Interface_Static.SetCVal_s("write.step.unit", unit)
    w = STEPControl_Writer(); w.Transfer(shape, STEPControl_AsIs); return w.Write(path)

def write_iges(shape, path, brep):
    Interface_Static.SetIVal_s("write.iges.brep.mode", 1 if brep else 0)
    w = IGESControl_Writer("MM", 1 if brep else 0); w.AddShape(shape); w.ComputeModel(); return w.Write(path)

def assembly(path, parts):
    """Coloured assembly with instancing via XCAF."""
    from OCP.TDocStd import TDocStd_Document
    from OCP.TCollection import TCollection_ExtendedString, TCollection_AsciiString
    from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ColorType
    from OCP.Quantity import Quantity_Color, Quantity_TOC_RGB
    from OCP.TDataStd import TDataStd_Name
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.TopLoc import TopLoc_Location
    doc = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main()); ct = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
    asm = st.NewShape(); TDataStd_Name.Set_s(asm, TCollection_ExtendedString("assembly"))
    for i, (shape, n) in enumerate(parts):
        lab = st.AddShape(shape, False)
        TDataStd_Name.Set_s(lab, TCollection_ExtendedString(f"part_{i}"))
        ct.SetColor(lab, Quantity_Color(R.random(), R.random(), R.random(), Quantity_TOC_RGB), XCAFDoc_ColorType.XCAFDoc_ColorSurf)
        for k in range(n):
            t = gp_Trsf(); t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), u(0, 6.28))
            t2 = gp_Trsf(); t2.SetTranslation(gp_Vec(u(-100, 100), u(-100, 100), u(-50, 50)))
            st.AddComponent(asm, lab, TopLoc_Location(t2.Multiplied(t)))
    st.UpdateAssemblies()
    Interface_Static.SetCVal_s("write.step.schema", "AP214")
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    w = STEPCAFControl_Writer(); w.SetColorMode(True); w.SetNameMode(True)
    w.Transfer(doc, STEPControl_AsIs); return w.Write(path)

def one(out, fam_name, k):
    """Generate item k of a family (separate process per item: OCCT can crash on odd input)."""
    global R
    R = random.Random(f"{fam_name}-{k}")
    fam = dict((f.__name__[2:], f) for f in FAMILIES)[fam_name]
    name = f"{fam_name}_{k:02d}"
    s = fam()
    if s is None or s.IsNull() or not BRepCheck_Analyzer(s).IsValid():
        print("skip invalid", name, flush=True); return
    schema = R.choice(["AP214", "AP214", "AP203", "AP242DIS"])
    unit = "IN" if R.random() < 0.2 else "MM"
    write_step(s, os.path.join(out, f"{name}.step"), schema, unit)
    os.makedirs(os.path.join(out, "iges"), exist_ok=True)
    write_iges(s, os.path.join(out, "iges", f"{name}.igs"), brep=(k % 2 == 0))

def assemblies(out, n):
    global R
    R = random.Random("assemblies")
    shapes = []
    for fam in [f_fillet_box, f_holes_chamfer, f_cone_torus, f_bracket, f_spline_prism, f_cyl_union]:
        for _ in range(3):
            try:
                s = fam()
                if BRepCheck_Analyzer(s).IsValid(): shapes.append(s)
            except Exception: pass
    for a in range(n):
        parts = [(R.choice(shapes), R.randint(1, 4)) for _ in range(R.randint(2, 5))]
        assembly(os.path.join(out, f"assembly_{a:02d}.step"), parts)

def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    if sys.argv[2] == "assemblies":
        assemblies(out, int(sys.argv[3]))
    else:
        one(out, sys.argv[2], int(sys.argv[3]))

if __name__ == "__main__":
    main()
