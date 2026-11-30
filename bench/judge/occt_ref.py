#!/usr/bin/env python3
"""Reference data from OpenCascade (the judge).  For each STEP/IGES file, compute EXACT B-rep
properties with OCCT (BRepGProp integrates the analytic/NURBS geometry; no tessellation):
per-solid volume, area, centroid, tight bbox, face count; free-face area; totals.

usage: occt_ref.py OUTDIR file...      (writes OUTDIR/<basename>.json, skips existing)
"""
import json, os, sys, time, signal
from OCP.STEPControl import STEPControl_Reader
from OCP.IGESControl import IGESControl_Reader
from OCP.IFSelect import IFSelect_RetDone
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE, TopAbs_SHELL
from OCP.TopoDS import TopoDS
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as TopTools_IndexedMapOfShape
from OCP.TopExp import TopExp

def read(path):
    ext = path.lower().rsplit(".", 1)[-1]
    r = IGESControl_Reader() if ext in ("igs", "iges") else STEPControl_Reader()
    st = r.ReadFile(path)
    if st != IFSelect_RetDone:
        raise RuntimeError(f"read status {st}")
    r.TransferRoots()
    return r.OneShape()

def bbox(shape):
    b = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, b, False, False)
    if b.IsVoid(): return None
    a, c = b.CornerMin(), b.CornerMax()
    return [a.X(), a.Y(), a.Z(), c.X(), c.Y(), c.Z()]

def props(shape, vol=True):
    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(shape, g)
    area = g.Mass()
    out = {"area": area}
    if vol:
        gv = GProp_GProps(); BRepGProp.VolumeProperties_s(shape, gv)
        c = gv.CentreOfMass()
        out["volume"] = gv.Mass(); out["centroid"] = [c.X(), c.Y(), c.Z()]
    return out

def count(shape, kind):
    m = TopTools_IndexedMapOfShape(); TopExp.MapShapes_s(shape, kind, m); return m.Extent()

def main():
    outdir = sys.argv[1]; os.makedirs(outdir, exist_ok=True)
    for path in sys.argv[2:]:
        name = os.path.basename(path)
        dst = os.path.join(outdir, name + ".json")
        if os.path.exists(dst): continue
        t0 = time.time()
        rec = {"file": name}
        try:
            shape = read(path)
            rec["read_s"] = time.time() - t0
            solids = []
            ex = TopExp_Explorer(shape, TopAbs_SOLID)
            in_solid = TopTools_IndexedMapOfShape()
            while ex.More():
                s = TopoDS.Solid(ex.Current())
                p = props(s); p["bbox"] = bbox(s); p["faces"] = count(s, TopAbs_FACE)
                solids.append(p)
                TopExp.MapShapes_s(s, TopAbs_FACE, in_solid)
                ex.Next()
            # faces that do not belong to any solid (surface models)
            free_area = 0.0; free_faces = 0
            ex = TopExp_Explorer(shape, TopAbs_FACE)
            seen = TopTools_IndexedMapOfShape()
            while ex.More():
                f = ex.Current()
                if not in_solid.Contains(f) and not seen.Contains(f):
                    seen.Add(f)
                    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g); free_area += g.Mass(); free_faces += 1
                ex.Next()
            from OCP.TopoDS import TopoDS_Compound
            from OCP.BRep import BRep_Builder
            comp = TopoDS_Compound(); bb = BRep_Builder(); bb.MakeCompound(comp)
            ex = TopExp_Explorer(shape, TopAbs_FACE)
            while ex.More(): bb.Add(comp, ex.Current()); ex.Next()
            rec.update({
                "face_bbox": bbox(comp),
                "solids": solids,
                "n_solids": len(solids),
                "volume": sum(s["volume"] for s in solids),
                "solid_area": sum(s["area"] for s in solids),
                "free_area": free_area, "free_faces": free_faces,
                "bbox": bbox(shape),
                "n_faces": count(shape, TopAbs_FACE),
            })
        except Exception as e:
            rec["error"] = str(e)
        rec["time_s"] = time.time() - t0
        with open(dst, "w") as f: json.dump(rec, f)
        print(name, rec.get("n_solids"), round(rec["time_s"], 2), rec.get("error", ""), flush=True)

if __name__ == "__main__":
    main()
