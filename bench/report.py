#!/usr/bin/env python3
"""Markdown results tables from a judge run (per corpus) and an incumbent comparison."""
import json, sys, os, collections
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "judge"))
run = sys.argv[1]
res = json.load(open(os.path.join(run, "results.json")))
sets = collections.OrderedDict()
def which(name):
    if name.endswith(".igs"): return "Synthetic IGES"
    if name.startswith("nist_") or name.startswith("827-"): return "NIST (CATIA/NX/Creo/SolidWorks)"
    base = name.split("_")[0]
    if base in ("fillet","holes","revolve","loft","sweep","spline","sphere","cone","shell","offset","cyl","ellipsoid","bracket","assembly"): return "Synthetic STEP"
    return "KiCad 3D library"
for r in res:
    sets.setdefault(which(r["file"]), []).append(r)
checks = ["faces", "solids", "watertight", "volume", "area", "bbox", "deviation", "coverage"]
print("| corpus | files | clean (all 8 checks) | faces tessellated | watertight | deviation ≤ 2 tol | coverage ≤ 2.25 tol | median \\|ΔV\\| | triangles | read + mesh |")
print("|---|---|---|---|---|---|---|---|---|---|")
tot = collections.Counter()
for name in ["KiCad 3D library", "NIST (CATIA/NX/Creo/SolidWorks)", "Synthetic STEP", "Synthetic IGES"]:
    rs = sets.get(name, [])
    if not rs: continue
    j = [r for r in rs if r["status"] in ("clean", "issues")]
    n = len(rs); clean = sum(r["status"] == "clean" for r in rs)
    tf = sum(r["faces"] for r in j); ff = sum(r["failed_faces"] for r in j)
    ok = lambda c: sum(c not in r.get("failed_checks", []) for r in j)
    dv = sorted(abs(r["dv"]) for r in j if r["ref_volume"] > 0)
    tris = sum(r.get("triangles", 0) for r in j); t = sum(r.get("read_s", 0) + r.get("tess_s", 0) for r in j)
    print(f"| {name} | {n} | **{clean} ({100*clean/n:.1f} %)** | {100*(tf-ff)/max(tf,1):.2f} % | {ok('watertight')} | {ok('deviation')} | {ok('coverage')} | {dv[len(dv)//2]:.1e} | {tris/1e6:.1f} M | {t:.0f} s |")
    for k, v in (("n", n), ("clean", clean), ("tf", tf), ("ff", ff), ("tris", tris)): tot[k] += v
    tot["t"] += t
print(f"| **all** | {tot['n']} | **{tot['clean']} ({100*tot['clean']/tot['n']:.1f} %)** | {100*(tot['tf']-tot['ff'])/tot['tf']:.2f} % | | | | | {tot['tris']/1e6:.1f} M | {tot['t']:.0f} s |")
print()
fails = collections.Counter(c for r in res for c in r.get("failed_checks", []))
errs = sum(r["status"] == "error" for r in res)
print("Failed checks across all files: " + ", ".join(f"{k} {v}" for k, v in fails.most_common()) + (f"; errors {errs}" if errs else ""))
if len(sys.argv) > 2:
    inc = [r for r in json.load(open(sys.argv[2])) if "error" not in r]
    def tot2(k, f): return sum(r[k][f] for r in inc)
    def med(k, f):
        v = sorted(r[k][f] for r in inc); return v[len(v)//2]
    print()
    print(f"{len(inc)} files, both single-threaded, same chordal tolerance (0.05 % of size) and angular tolerance (0.5 rad):")
    print()
    print("| | read (parse + build B-rep) | tessellate | triangles | median \\|ΔV\\| | median \\|ΔA\\| |")
    print("|---|---|---|---|---|---|")
    for k, lab in (("mine", "Stepwright"), ("occt", "OpenCascade 8.0 (STEPControl + BRepMesh)")):
        print(f"| {lab} | {tot2(k,'read_s'):.1f} s | {tot2(k,'mesh_s'):.1f} s | {tot2(k,'triangles')/1e6:.2f} M | {med(k,'dv'):.1e} | {med(k,'da'):.1e} |")
