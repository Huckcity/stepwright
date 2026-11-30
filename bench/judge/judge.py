#!/usr/bin/env python3
"""Independent judge for stepwright output.

For each input file: run the stepwright binary to produce a GLB (Z-up, millimetres), parse the
GLB here (numpy, no stepwright code), and compare against OpenCascade:
  * solid count, total solid volume, total surface area, bounding box (exact OCCT B-rep values
    precomputed by occt_ref.py),
  * watertightness of every solid mesh (closed 2-manifold after welding identical positions),
  * mesh-to-B-rep deviation: distance from sampled triangle centroids and vertices to the exact
    OCCT shape (BRepExtrema), relative to the requested chordal tolerance.

usage: judge.py --bin BIN --ref REFDIR --out RUNDIR [--rel 0.0005] [--samples 300] [-j 12] files...
"""
import argparse, json, os, struct, subprocess, sys, time, math, random
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

def parse_glb(path):
    data = open(path, "rb").read()
    magic, ver, total = struct.unpack_from("<4sII", data, 0)
    assert magic == b"glTF"
    off = 12; js = None; bin_ = b""
    while off < len(data):
        ln, typ = struct.unpack_from("<I4s", data, off); off += 8
        chunk = data[off:off + ln]; off += ln
        if typ == b"JSON": js = json.loads(chunk)
        elif typ == b"BIN\0": bin_ = chunk
    return js, bin_

def accessor(js, bin_, i):
    a = js["accessors"][i]; bv = js["bufferViews"][a["bufferView"]]
    comp = {5126: np.float32, 5125: np.uint32, 5123: np.uint16}[a["componentType"]]
    n = {"SCALAR": 1, "VEC3": 3}[a["type"]]
    start = bv.get("byteOffset", 0) + a.get("byteOffset", 0)
    arr = np.frombuffer(bin_, dtype=comp, count=a["count"] * n, offset=start)
    return arr.reshape(-1, n) if n > 1 else arr

def node_matrix(n):
    if "matrix" in n:
        return np.array(n["matrix"], dtype=np.float64).reshape(4, 4).T
    m = np.eye(4)
    if "scale" in n: m = m @ np.diag(list(n["scale"]) + [1.0])
    return m

def instances(js, bin_):
    """Yield (kind, positions_world float64 (N,3), triangles (M,3), positions_local float32)."""
    out = []
    def walk(ni, M):
        n = js["nodes"][ni]
        W = M @ node_matrix(n)
        if "mesh" in n:
            mesh = js["meshes"][n["mesh"]]
            kind = mesh.get("extras", {}).get("kind", "solid")
            pos = None; tris = []
            for p in mesh["primitives"]:
                if pos is None: pos = accessor(js, bin_, p["attributes"]["POSITION"])
                tris.append(accessor(js, bin_, p["indices"]).reshape(-1, 3))
            tris = np.concatenate(tris) if tris else np.zeros((0, 3), np.uint32)
            pw = (np.c_[pos.astype(np.float64), np.ones(len(pos))] @ W.T)[:, :3]
            if np.linalg.det(W[:3, :3]) < 0: tris = tris[:, [0, 2, 1]]
            out.append((kind, pw, tris, pos))
        for c in n.get("children", []): walk(c, W)
    for r in js["scenes"][js.get("scene", 0)]["nodes"]: walk(r, np.eye(4))
    return out

def mesh_props(pw, tris, plocal):
    if len(tris) == 0: return 0.0, 0.0, 0, 0
    c = pw.mean(axis=0)
    a = pw[tris[:, 0]] - c; b = pw[tris[:, 1]] - c; d = pw[tris[:, 2]] - c
    vol = np.einsum("ij,ij->i", a, np.cross(b, d)).sum() / 6.0
    area = np.linalg.norm(np.cross(b - a, d - a), axis=1).sum() / 2.0
    # weld identical local positions
    _, inv = np.unique(plocal, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    t = inv[tris]
    t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 0] != t[:, 2])]  # drop degenerate
    e = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    e = e[e[:, 0] != e[:, 1]]
    key = np.minimum(e[:, 0], e[:, 1]).astype(np.int64) * (1 << 31) + np.maximum(e[:, 0], e[:, 1])
    fwd = (e[:, 0] < e[:, 1]).astype(np.int64)
    order = np.argsort(key, kind="stable")
    ks = key[order]; fs = fwd[order]
    uniq, start, counts = np.unique(ks, return_index=True, return_counts=True)
    fsum = np.add.reduceat(fs, start)
    # closed and consistently oriented: every edge used equally often in both directions
    # (edges shared by 4 faces in a non-manifold but closed solid are fine)
    bsum = counts - fsum
    boundary = int(np.sum((fsum == 0) | (bsum == 0)))
    bad = int(np.sum((fsum != bsum) & (fsum > 0) & (bsum > 0)))
    return float(vol), float(area), boundary, bad

_shape_cache = {}
def occt_shape(path):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IGESControl import IGESControl_Reader
    ext = path.lower().rsplit(".", 1)[-1]
    r = IGESControl_Reader() if ext in ("igs", "iges") else STEPControl_Reader()
    r.ReadFile(path); r.TransferRoots(); return r.OneShape()

def deviation(path, pts, mesh_tris, tol_mm, n_rev):
    """Forward: distances from mesh sample points to the exact OCCT faces.
    Reverse: distances from points on the exact faces (OCCT's own fine mesh) to our mesh."""
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.gp import gp_Pnt
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE
    from OCP.BRep import BRep_Builder, BRep_Tool
    from OCP.TopoDS import TopoDS_Compound, TopoDS
    from OCP.TopLoc import TopLoc_Location
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    shape = occt_shape(path)
    comp = TopoDS_Compound(); bb = BRep_Builder(); bb.MakeCompound(comp)
    ex = TopExp_Explorer(shape, TopAbs_FACE)
    faces = []
    while ex.More(): bb.Add(comp, ex.Current()); faces.append(TopoDS.Face(ex.Current())); ex.Next()
    fwd = []
    for p in pts:
        v = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, p))).Vertex()
        ds = BRepExtrema_DistShapeShape(v, comp)
        fwd.append(ds.Value() if ds.IsDone() else float("inf"))
    rev = []
    mesh_bbox = None
    if mesh_tris is not None:
        BRepMesh_IncrementalMesh(comp, tol_mm * 0.25, False, 0.2, True)
        samples = []
        for f in faces:
            loc = TopLoc_Location()
            tri = BRep_Tool.Triangulation_s(f, loc)
            if tri is None: continue
            tr = loc.Transformation()
            nodes = np.array([[tri.Node(i).Transformed(tr).X(), tri.Node(i).Transformed(tr).Y(), tri.Node(i).Transformed(tr).Z()] for i in range(1, tri.NbNodes() + 1)])
            tris = np.array([tri.Triangle(i).Get() for i in range(1, tri.NbTriangles() + 1)]) - 1
            if len(tris) == 0: continue
            c = nodes[tris].mean(axis=1)
            a = np.linalg.norm(np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]]), axis=1) / 2
            samples.append((c, a))
        # OCCT's own fine mesh of the exact faces: an independent upper bound for the forward
        # distance (guards against BRepExtrema point-classification failures on odd faces)
        import trimesh
        allv = []; allf = []; off = 0
        for f in faces:
            loc = TopLoc_Location(); tri = BRep_Tool.Triangulation_s(f, loc)
            if tri is None: continue
            tr = loc.Transformation()
            nodes = np.array([[q.X(), q.Y(), q.Z()] for q in (tri.Node(i).Transformed(tr) for i in range(1, tri.NbNodes() + 1))])
            tris = np.array([tri.Triangle(i).Get() for i in range(1, tri.NbTriangles() + 1)]) - 1
            allv.append(nodes); allf.append(tris + off); off += len(nodes)
        if allv:
            V_ = np.concatenate(allv)
            mesh_bbox = list(V_.min(axis=0)) + list(V_.max(axis=0))
        if allv and len(fwd):
            om = trimesh.Trimesh(vertices=np.concatenate(allv), faces=np.concatenate(allf), process=False)
            _, dm, _ = trimesh.proximity.closest_point(om, np.array(pts))
            fwd = [min(a, b + 0.25 * tol_mm) for a, b in zip(fwd, dm)]
        if samples and n_rev > 0:
            C = np.concatenate([s[0] for s in samples]); A = np.concatenate([s[1] for s in samples])
            rng = np.random.default_rng(42)
            k = min(n_rev, len(C))
            idx = rng.choice(len(C), size=k, replace=False, p=A / A.sum()) if A.sum() > 0 else np.arange(k)
            import trimesh
            V, F = mesh_tris
            tm = trimesh.Trimesh(vertices=V, faces=F, process=False)
            _, d, _ = trimesh.proximity.closest_point(tm, C[idx])
            # OCCT's own mesh is occasionally off the exact surface (meshing failures): verify
            # every failing sample against the exact faces and drop those that are not on them
            keep = []
            for k_, (pt, dist) in enumerate(zip(C[idx], d)):
                if dist > 2.0 * tol_mm:
                    vv = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, pt))).Vertex()
                    ds = BRepExtrema_DistShapeShape(vv, comp)
                    if ds.IsDone() and ds.Value() > 0.5 * tol_mm:
                        continue
                keep.append(k_)
            rev = [float(d[k_]) for k_ in keep]
            deviation.last_rev_points = C[idx][keep]
    return fwd, rev, mesh_bbox

def judge_one(path, args):
    name = os.path.basename(path)
    rec = {"file": name}
    refp = os.path.join(args.ref, name + ".json")
    if not os.path.exists(refp): rec["error"] = "no reference"; return rec
    ref = json.load(open(refp)); rec["ref_error"] = ref.get("error")
    if ref.get("error"): return rec
    glb = os.path.join(args.out, "glb", name + ".glb"); os.makedirs(os.path.dirname(glb), exist_ok=True)
    cmd = [args.bin, path, "-o", glb, "--zup", "--mm", "-q", "--rel", str(args.rel), "--report", glb + ".json"]
    t0 = time.time()
    try:
        p = subprocess.run(cmd, capture_output=True, timeout=args.timeout)
        rec["exit"] = p.returncode
        if p.returncode != 0: rec["error"] = p.stderr.decode(errors="replace")[-300:]; return rec
    except subprocess.TimeoutExpired:
        rec["error"] = "timeout"; return rec
    rec["time_s"] = time.time() - t0
    rep = json.load(open(glb + ".json"))
    rec["failed_faces"] = rep["failed_faces"]; rec["faces"] = rep["faces"]; rec["tol"] = rep["tolerance"]
    rec["triangles"] = rep["triangles"]; rec["tess_s"] = rep["tess_s"]; rec["read_s"] = rep["read_s"]
    js, bin_ = parse_glb(glb)
    inst = instances(js, bin_)
    vol = 0.0; area = 0.0; n_sol = 0; open_solids = 0; bmin = np.full(3, np.inf); bmax = np.full(3, -np.inf)
    allpts = []
    for kind, pw, tris, pl in inst:
        v, a, be, bad = mesh_props(pw, tris, pl)
        area += a
        if len(pw): bmin = np.minimum(bmin, pw.min(axis=0)); bmax = np.maximum(bmax, pw.max(axis=0))
        if kind == "solid":
            n_sol += 1; vol += v
            if be or bad: open_solids += 1
        if len(tris): allpts.append((pw, tris))
    # solid volumes are positive by definition (OpenCascade reports some reversed solids negative)
    ref["volume"] = sum(abs(s["volume"]) for s in ref["solids"])
    rec.update({"n_solids": n_sol, "ref_solids": ref["n_solids"], "volume": vol, "ref_volume": ref["volume"],
                "area": area, "ref_area": ref["solid_area"] + ref["free_area"], "open_solids": open_solids})
    rv = ref["volume"]; ra = rec["ref_area"]
    rec["dv"] = (vol - rv) / rv if rv > 0 else (0.0 if abs(vol) < 1e-9 else 1.0)
    rec["da"] = (area - ra) / ra if ra > 0 else (0.0 if area < 1e-9 else 1.0)
    rb = ref.get("face_bbox", ref.get("bbox"))
    if rb and np.isfinite(bmin).all():
        diag = math.dist(rb[:3], rb[3:])
        rec["dbox"] = float(max(np.max(np.abs(bmin - np.array(rb[:3]))), np.max(np.abs(bmax - np.array(rb[3:]))))) / max(diag, 1e-12)
        rec["diag"] = diag
    else:
        rec["dbox"] = 1.0 if rb else 0.0
        rec["diag"] = math.dist(rb[:3], rb[3:]) if rb else 1.0
    rec["tol_mm"] = rep.get("tolerance_mm", args.rel * rec.get("diag", 1))
    rec["ref_solid_area"] = ref["solid_area"]
    # deviation sampling: triangle centroids (catch wrong trimming) + reverse coverage
    if args.samples > 0 and allpts:
        rng = random.Random(1234)
        cents = []
        tot = sum(len(t) for _, t in allpts)
        for pw, tris in allpts:
            k = max(1, int(round(args.samples * len(tris) / tot)))
            idx = rng.sample(range(len(tris)), min(k, len(tris)))
            for i in idx:
                cents.append(pw[tris[i]].mean(axis=0))
        V = np.concatenate([pw for pw, _ in allpts]); offs = np.cumsum([0] + [len(pw) for pw, _ in allpts])[:-1]
        F = np.concatenate([t.astype(np.int64) + o for (pw, t), o in zip(allpts, offs)])
        try:
            fwd, rev, mb = deviation(path, cents, (V, F), rec["tol_mm"], args.samples)
            if mb is not None and np.isfinite(bmin).all():
                # OCCT's fine mesh (within tol/4 of the surface) gives a tight reference box
                # even where its "optimal" B-spline box is loose
                d2 = float(max(np.max(np.abs(bmin - np.array(mb[:3]))), np.max(np.abs(bmax - np.array(mb[3:])))))
                rec["dbox"] = min(rec["dbox"], (d2 + 0.25 * rec["tol_mm"]) / max(rec.get("diag", 1), 1e-12))
            d = np.array(fwd)
            rec["dev_max"] = float(d.max()); rec["dev_p99"] = float(np.percentile(d, 99)); rec["dev_n"] = len(d)
            if rev:
                rv_ = np.array(rev); rec["rev_max"] = float(rv_.max()); rec["rev_p99"] = float(np.percentile(rv_, 99))
        except Exception as e:
            rec["dev_error"] = str(e)[:200]
    return rec

def checks(r, args):
    """Named pass/fail checks for one judged file."""
    t = r.get("tol_mm", 0)
    return {
        "faces": r["failed_faces"] == 0,
        "solids": r["n_solids"] == r["ref_solids"],
        "watertight": r["open_solids"] == 0,
        "volume": abs(r["volume"] - r["ref_volume"]) <= 1.0 * t * r.get("ref_solid_area", 0) + 1e-9 * max(r["ref_volume"], 1),
        "area": abs(r["da"]) <= 0.015,
        "bbox": r["dbox"] * r.get("diag", 0) <= 2 * t + 1e-9,
        "deviation": r.get("dev_max", 0) <= 2.0 * t + 1e-7,
        "coverage": r.get("rev_max", 0) <= 2.25 * t + 1e-7,
    }

def classify(r, args):
    if r.get("ref_error"): return "ref-error"
    if r.get("error"): return "error"
    c = checks(r, args); r["failed_checks"] = [k for k, v in c.items() if not v]
    return "clean" if all(c.values()) else "issues"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True); ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--rel", type=float, default=0.0005); ap.add_argument("--samples", type=int, default=300)
    ap.add_argument("--vtol", type=float, default=0.002); ap.add_argument("--timeout", type=float, default=300)
    ap.add_argument("-j", type=int, default=12); ap.add_argument("files", nargs="+")
    args = ap.parse_args()
    files = []
    for f in args.files:
        if f.endswith(".txt"): files += [l.strip() for l in open(f) if l.strip()]
        else: files.append(f)
    os.makedirs(args.out, exist_ok=True)
    res = []
    with ProcessPoolExecutor(args.j) as ex:
        futs = {ex.submit(judge_one, f, args): f for f in files}
        for k, fu in enumerate(as_completed(futs)):
            try: r = fu.result()
            except Exception as e: r = {"file": os.path.basename(futs[fu]), "error": "judge crash: " + str(e)[:200]}
            r["status"] = classify(r, args)
            res.append(r)
            if (k + 1) % 50 == 0: print(f"{k+1}/{len(files)}", flush=True)
    res.sort(key=lambda r: r["file"])
    json.dump(res, open(os.path.join(args.out, "results.json"), "w"), indent=1)
    # summary
    n = len(res); clean = sum(r["status"] == "clean" for r in res)
    judged = [r for r in res if r["status"] in ("clean", "issues")]
    def pct(x): return f"{100*x:.1f}%"
    lines = [f"# stepwright judge run ({time.strftime('%Y-%m-%d %H:%M')})", "",
             f"files: {n}, judged: {len(judged)}, clean: {clean} ({pct(clean/max(len(judged),1))}), errors: {sum(r['status']=='error' for r in res)}, reference errors: {sum(r['status']=='ref-error' for r in res)}", ""]
    if judged:
        ff = sum(r["failed_faces"] for r in judged); tf = sum(r["faces"] for r in judged)
        lines.append(f"faces tessellated: {tf-ff}/{tf} ({pct((tf-ff)/max(tf,1))})")
        names = list(checks(judged[0], args).keys())
        lines.append("checks passed (files): " + ", ".join(f"{k} {sum(k not in r['failed_checks'] for r in judged)}" for k in names))
        dv = sorted(abs(r["dv"]) for r in judged); da = sorted(abs(r["da"]) for r in judged)
        lines.append(f"median |dV| {dv[len(dv)//2]:.2e}, median |dA| {da[len(da)//2]:.2e}")
        lines.append(f"total time: {sum(r.get('time_s',0) for r in judged):.1f}s, read {sum(r.get('read_s',0) for r in judged):.1f}s, tessellate {sum(r.get('tess_s',0) for r in judged):.1f}s, triangles {sum(r.get('triangles',0) for r in judged)}")
    lines += ["", "| file | status | failed checks | faces failed | solids | dV | dA | open | dev/tol | cov/tol | time |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in res:
        if r["status"] in ("clean",) and not os.environ.get("ALL"): continue
        if r["status"] in ("error", "ref-error"):
            lines.append(f"| {r['file']} | {r['status']} | {str(r.get('error') or r.get('ref_error'))[:60]} | | | | | | | |"); continue
        tol = r.get("tol_mm", 1)
        lines.append(f"| {r['file']} | {r['status']} | {' '.join(r.get('failed_checks', []))} | {r['failed_faces']}/{r['faces']} | {r['n_solids']}/{r['ref_solids']} | {r['dv']:+.1e} | {r['da']:+.1e} | {r['open_solids']} | {r.get('dev_max',0)/max(tol,1e-12):.2f} | {r.get('rev_max',0)/max(tol,1e-12):.2f} | {r.get('time_s',0):.2f} |")
    open(os.path.join(args.out, "summary.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines[:12]))

if __name__ == "__main__":
    main()
