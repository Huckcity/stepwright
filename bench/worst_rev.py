#!/usr/bin/env python3
"""Print points of the exact (OCCT) surface that are farthest from stepwright's mesh."""
import sys, json, subprocess, numpy as np
sys.path.insert(0, "bench/judge")
import judge
path = sys.argv[1]; rel = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0005
subprocess.run(["./target/release/stepwright", path, "-o", "/tmp/wr.glb", "--zup", "--mm", "-q", "--rel", str(rel), "--report", "/tmp/wr.json"])
js, b = judge.parse_glb("/tmp/wr.glb"); rep = json.load(open("/tmp/wr.json"))
inst = judge.instances(js, b)
V = np.concatenate([pw for _, pw, t, _ in inst]); offs = np.cumsum([0] + [len(pw) for _, pw, t, _ in inst])[:-1]
F = np.concatenate([t.astype(np.int64) + o for (_, pw, t, _), o in zip(inst, offs)])
_, rev, _ = judge.deviation(path, [], (V, F), rep["tolerance_mm"], 3000)
pts = judge.deviation.last_rev_points
order = np.argsort(rev)[::-1]
print("tol_mm", rep["tolerance_mm"])
for i in order[:6]:
    print("rev %.4f at (%.4f, %.4f, %.4f)" % (rev[i], *pts[i]))
