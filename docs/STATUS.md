# Stepwright status

Pure-Rust STEP (ISO 10303-21: AP203/AP214/AP242) and IGES 5.3 B-rep reader and tessellator.
Five delivery surfaces share one library: CLI, Rust crate, WebAssembly browser viewer
(`site/`), Python wheel (`bindings/python`), Blender 4.2+ extension (`blender/`).

## Layout

| path | what |
|---|---|
| `src/p21.rs` | Part 21 lexer/parser (complex entities, string escapes, edition 3 sections) |
| `src/step.rs` | STEP schema mapping: geometry, topology, assemblies (NAUO/CDSR/RRWT, MAPPED_ITEM), units, colours, AP242 tessellated solids |
| `src/iges.rs` | IGES reader: 186/514/510/508/504/502 B-rep, 144/142/143 trimmed surfaces, 100–198 geometry, 124 transforms, 314 colours |
| `src/geom.rs`, `src/nurbs.rs` | curves/surfaces (analytic, NURBS, revolution, extrusion, offset, ruled), derivatives, point inversion, periodicity, singularities |
| `src/tess.rs` | edge discretisation, UV loop construction (seams, poles, bands, cuts), CDT (spade) in an affine metric, deviation refinement, solid orientation repair |
| `src/export.rs` | GLB, STL (bin/ascii), OBJ, PLY, 3MF writers |
| `src/stats.rs` | volume, area, bbox, watertightness |
| `bench/` | judge rig (OpenCascade via OCP), corpus scripts, synthetic generator, incumbent comparison |
| `tests/fixtures/` | 16 synthetic parts (MIT) with OCCT exact values for CI |

## Judge

`bench/judge/occt_ref.py` computes exact B-rep properties with OpenCascade (BRepGProp),
`bench/judge/judge.py` runs the binary, parses the GLB independently and checks, per file:
faces tessellated, solid count, watertight solids, |dV| ≤ tol·area, |dA| ≤ 1.5 %, bbox ≤ 2 tol,
forward deviation (mesh → exact faces) ≤ 2 tol, reverse coverage (exact faces → mesh) ≤ 2.25 tol.

Corpus (not redistributed): KiCad packages3D library (7,256 STEP), NIST MBE PMI test models
(38 STEP from CATIA/NX/Creo/SolidWorks), 162 synthetic STEP + 154 synthetic IGES
(`bench/gen_synth.py`). Rebuild with `bench/make_corpus.py`.

## Numbers

Final run (commit 74d4ff0): 7,505 / 7,610 files clean (98.6 %); KiCad 7,199 / 7,256 (99.2 %), NIST 34 / 38, synthetic STEP 145 / 162, synthetic IGES 127 / 154. Head-to-head vs OpenCascade: README. Regenerate tables with `bench/report.py bench/runs/final`.

## Known gaps / next steps

- Closed periodic B-spline extrusions: refinement converges slowly near the seam (a few synthetic files exceed 2 tol).
- IGES 144 faces on analytic surfaces (written as 120 revolutions): band-side choice can be wrong; IGES parameter-space curves on 120 surfaces are not used yet.
- Sphere/torus faces whose single loop violates the ISO loop-orientation convention (one NIST file) take the other cap; OpenCascade repairs these heuristically.
- Self-overlapping sliver faces in a few KiCad models leak.
- Not implemented: STEP AP242 PMI/annotations, IGES 114 bicubic patches, IGES 308/408 subfigure instancing.

## Community & Directory Listings (2026-12-02)

- `mlightcad/awesome-cad` PR #39 (open): https://github.com/mlightcad/awesome-cad/pull/39
