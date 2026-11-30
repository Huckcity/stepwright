#!/usr/bin/env python3
"""Print the mesh triangles of a file that deviate most from the exact OCCT B-rep."""
import sys, json, subprocess, numpy as np
sys.path.insert(0, "bench/judge")
import judge
path = sys.argv[1]; rel = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0005
subprocess.run(["./target/release/stepwright", path, "-o", "/tmp/w.glb", "--zup", "--mm", "-q", "--rel", str(rel), "--report", "/tmp/w.json"])
js, b = judge.parse_glb("/tmp/w.glb"); rep = json.load(open("/tmp/w.json"))
inst = judge.instances(js, b)
cents = []
for k, pw, tris, pl in inst:
    c = pw[tris].mean(axis=1)
    idx = np.random.default_rng(0).choice(len(c), size=min(int(sys.argv[3]) if len(sys.argv)>3 else 4000, len(c)), replace=False)
    cents += [tuple(c[i]) for i in idx]
fwd, _, _ = judge.deviation(path, cents, None, rep["tolerance_mm"], 0)
order = np.argsort(fwd)[::-1]
print("tol_mm", rep["tolerance_mm"])
for i in order[:8]:
    print("dev %.4f at (%.4f, %.4f, %.4f)" % (fwd[i], *cents[i]))
