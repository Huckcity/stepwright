#!/usr/bin/env python3
"""Run examples/facecheck on files that failed given checks in a judge run; tally leaking faces."""
import json, subprocess, collections, re, sys
run, checks = sys.argv[1], sys.argv[2].split(",")
res = json.load(open(f"bench/runs/{run}/results.json"))
paths = {}
for lst in ["bench/corpus/nist.txt", "bench/corpus/kicad.txt", "bench/corpus/synth.txt", "bench/corpus/extra.txt"]:
    try:
        for l in open(lst).read().split("\n"):
            if l.strip(): paths[l.strip().split("/")[-1]] = l.strip()
    except FileNotFoundError: pass
bad = [r["file"] for r in res if set(checks) & set(r.get("failed_checks", []))]
kinds = collections.Counter(); ex = {}
for f in bad:
    out = subprocess.run(["./target/release/examples/facecheck", paths[f]], capture_output=True, text=True, timeout=300).stdout
    for line in out.splitlines():
        m = re.match(r"face #(\d+) (\w+)[ :](.*)", line)
        if m:
            k = m.group(2) + (" FAILED " + line.split("FAILED")[1][:50] if "FAILED" in line else "")
            kinds[k] += 1; ex.setdefault(k, []).append((f, m.group(1)))
for k, v in kinds.most_common(): print(v, k, ex[k][:3])
print(len(bad), "files")
