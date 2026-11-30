#!/usr/bin/env python3
"""Head-to-head: stepwright vs OpenCascade (STEPControl_Reader + BRepMesh_IncrementalMesh).

Both single-threaded, same absolute chordal tolerance and angular tolerance. Accuracy is
measured against the exact B-rep values (occt_ref.py): solid volume and total area error, plus
triangle counts and wall-clock time for reading and meshing.

usage: incumbent.py --bin BIN --ref REFDIR --out OUT.json [-j 8] [--rel 0.0005] files|lists...
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed

def occt_run(path, tol, ang):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IGESControl import IGESControl_Reader
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID, TopAbs_REVERSED
    from OCP.BRep import BRep_Tool
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS
    t0 = time.perf_counter()
    ext = path.lower().rsplit(".", 1)[-1]
    r = IGESControl_Reader() if ext in ("igs", "iges") else STEPControl_Reader()
    r.ReadFile(path); r.TransferRoots(); shape = r.OneShape()
    t1 = time.perf_counter()
    BRepMesh_IncrementalMesh(shape, tol, False, ang, False)
    t2 = time.perf_counter()
    tris = 0; vol = 0.0; area = 0.0
    def accumulate(sub, solid):
        nonlocal tris, vol, area
        ex = TopExp_Explorer(sub, TopAbs_FACE)
        while ex.More():
            f = TopoDS.Face(ex.Current()); loc = TopLoc_Location()
            t = BRep_Tool.Triangulation_s(f, loc)
            if t is not None:
                tr = loc.Transformation(); rev = f.Orientation() == TopAbs_REVERSED
                pts = [t.Node(i).Transformed(tr) for i in range(1, t.NbNodes() + 1)]
                P = [(p.X(), p.Y(), p.Z()) for p in pts]
                for i in range(1, t.NbTriangles() + 1):
                    a, b, c = t.Triangle(i).Get()
                    if rev: b, c = c, b
                    A, B, C = P[a - 1], P[b - 1], P[c - 1]
                    ab = (B[0]-A[0], B[1]-A[1], B[2]-A[2]); ac = (C[0]-A[0], C[1]-A[1], C[2]-A[2])
                    cr = (ab[1]*ac[2]-ab[2]*ac[1], ab[2]*ac[0]-ab[0]*ac[2], ab[0]*ac[1]-ab[1]*ac[0])
                    if not solid:
                        area += 0.5 * (cr[0]**2 + cr[1]**2 + cr[2]**2) ** 0.5
                        tris += 1
                    else:
                        vol += (A[0]*(B[1]*C[2]-B[2]*C[1]) - A[1]*(B[0]*C[2]-B[2]*C[0]) + A[2]*(B[0]*C[1]-B[1]*C[0])) / 6.0
            ex.Next()
    accumulate(shape, False)
    ex = TopExp_Explorer(shape, TopAbs_SOLID)
    while ex.More():
        accumulate(ex.Current(), True); ex.Next()
    return {"read_s": t1 - t0, "mesh_s": t2 - t1, "triangles": tris, "volume": vol, "area": area}

def one(path, args):
    name = os.path.basename(path)
    ref = json.load(open(os.path.join(args.ref, name + ".json")))
    if ref.get("error"): return None
    env = dict(os.environ, RAYON_NUM_THREADS="1")
    rep = "/tmp/inc_%d.json" % os.getpid()
    t0 = time.perf_counter()
    p = subprocess.run([args.bin, path, "-q", "--rel", str(args.rel * args.mine_scale), "--report", rep], env=env, capture_output=True, timeout=600)
    wall = time.perf_counter() - t0
    if p.returncode != 0: return {"file": name, "error": "stepwright failed"}
    r = json.load(open(rep))
    mine = {"read_s": r["read_s"], "mesh_s": r["tess_s"], "wall_s": wall, "triangles": r["triangles"],
            "volume": sum(i["volume"] for i in r["instances"] if i["kind"] == "solid"),
            "area": sum(i["area"] for i in r["instances"])}
    tol = r["tolerance_mm"] / args.mine_scale
    try:
        occ = occt_run(path, tol, 0.5)
    except Exception as e:
        return {"file": name, "error": "occt: " + str(e)[:100]}
    ra = ref["solid_area"] + ref["free_area"]; rv = sum(abs(s["volume"]) for s in ref["solids"])
    out = {"file": name, "tol_mm": tol, "ref_volume": rv, "ref_area": ra, "mine": mine, "occt": occ}
    for k, m in (("mine", mine), ("occt", occ)):
        m["dv"] = abs(m["volume"] - rv) / rv if rv > 0 else 0.0
        m["da"] = abs(m["area"] - ra) / ra if ra > 0 else 0.0
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True); ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--rel", type=float, default=0.0005); ap.add_argument("--mine-scale", type=float, default=1.0); ap.add_argument("-j", type=int, default=8); ap.add_argument("files", nargs="+")
    args = ap.parse_args()
    files = []
    for f in args.files:
        files += [l.strip() for l in open(f) if l.strip()] if f.endswith(".txt") else [f]
    res = []
    with ProcessPoolExecutor(args.j) as ex:
        futs = [ex.submit(one, f, args) for f in files]
        for k, fu in enumerate(as_completed(futs)):
            try:
                r = fu.result()
                if r: res.append(r)
            except Exception as e:
                print("fail", e, flush=True)
            if (k + 1) % 100 == 0: print(f"{k+1}/{len(files)}", flush=True)
    json.dump(res, open(args.out, "w"), indent=1)
    ok = [r for r in res if "error" not in r]
    def tot(k, f): return sum(r[k][f] for r in ok)
    def med(k, f):
        v = sorted(r[k][f] for r in ok); return v[len(v) // 2]
    print(f"files compared: {len(ok)} (errors {len(res) - len(ok)})")
    for k in ("mine", "occt"):
        print(f"{k:5s} read {tot(k,'read_s'):8.1f}s  mesh {tot(k,'mesh_s'):8.1f}s  triangles {tot(k,'triangles'):10d}  median|dV| {med(k,'dv'):.2e}  median|dA| {med(k,'da'):.2e}")
    better_v = sum(r["mine"]["dv"] < r["occt"]["dv"] for r in ok)
    print(f"stepwright closer to exact volume on {better_v}/{len(ok)} files")

if __name__ == "__main__":
    main()
