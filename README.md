# Stepwright

**Open STEP and IGES CAD files without OpenCascade.** Stepwright is a pure-Rust reader and
tessellator for STEP (ISO 10303-21: AP203, AP214, AP242) and IGES 5.3 boundary-representation
models. It reads the exact geometry (planes, quadrics, tori, NURBS, surfaces of revolution and
extrusion, offsets, ruled surfaces), the assembly structure, units and colours, and produces
**watertight** triangle meshes as glTF/GLB, STL, OBJ, PLY or 3MF.

One library, five ways to use it:

| surface | what you get |
|---|---|
| **Command line** | `stepwright part.step -o part.stl`: static binaries for Linux, macOS, Windows |
| **Browser** | drag-and-drop viewer and converter, WebAssembly (700 KB), files never leave your machine: <https://huckcity.github.io/stepwright/> |
| **Python** | wheel → `stepwright.convert("a.step", "a.3mf")` |
| **Blender** | extension for Blender 4.2+: *File → Import → STEP / IGES*, with assembly hierarchy, instancing and colours |
| **Rust** | `stepwright::read(&bytes)` → B-rep model → `tessellate` → exporters |

Every number below comes from an independent judge: [OpenCascade](https://dev.opencascade.org/),
the reference open-source CAD kernel, computing exact B-rep properties of the same files.

## Results

| corpus | files | clean (all 8 checks) | faces tessellated | watertight | deviation ≤ 2 tol | coverage ≤ 2.25 tol | median \|ΔV\| | triangles | read + mesh |
|---|---|---|---|---|---|---|---|---|---|
| KiCad 3D library | 7256 | **7199 (99.2 %)** | 100.00 % | 7209 | 7248 | 7244 | 2.5e-04 | 28.6 M | 413 s |
| NIST (CATIA/NX/Creo/SolidWorks) | 38 | **34 (89.5 %)** | 100.00 % | 37 | 37 | 35 | 6.8e-04 | 0.5 M | 3 s |
| Synthetic STEP | 162 | **145 (89.5 %)** | 100.00 % | 159 | 150 | 151 | 1.3e-03 | 1.1 M | 22 s |
| Synthetic IGES | 154 | **127 (82.5 %)** | 99.57 % | 149 | 135 | 137 | 1.0e-03 | 1.6 M | 26 s |
| **all** | 7610 | **7505 (98.6 %)** | 100.00 % | | | | | 31.8 M | 463 s |

Failed checks across all files: watertight 56, coverage 43, deviation 40, area 8, bbox 7, faces 6, volume 5

All 7,610 files judged with the v0.1.0 release binary in one run; "clean" means a file passed every one of the eight checks below. Read + mesh is wall time with all cores (median file: a few milliseconds).

### Head-to-head with OpenCascade

958 files (NIST, the 605-file KiCad sample, synthetic STEP and IGES), each tool single-threaded, same machine,
chordal tolerance T = 0.05 % of the model size, angular tolerance 0.5 rad. Errors are against the exact B-rep values.

| | read | tessellate | read + tessellate | triangles | median \|ΔV\| | median \|ΔA\| |
|---|---|---|---|---|---|---|
| OpenCascade 8.0 (STEPControl_Reader + BRepMesh), tol T | 139 s | 77 s | **217 s** | 5.09 M | 1.1e-04 | 2.4e-04 |
| Stepwright, tol T | 7.7 s | 44 s | **51 s** | 5.51 M | 3.2e-04 | 5.0e-04 |
| Stepwright, tol 0.4 T (similar accuracy) | 7.9 s | 104 s | **112 s** | 11.05 M | 1.5e-04 | 2.7e-04 |

* **Reading is about 18× faster** (Part 21 parsing and B-rep construction), which dominates on large files.
* At the same requested tolerance Stepwright meshes 1.8× faster and finishes end to end about 4× faster,
  but OpenCascade's meshes are about 2.5× more accurate: it samples more densely than the tolerance it is
  given, while Stepwright places points at the tolerance.
* At similar accuracy (Stepwright at 0.4 T) Stepwright is still about 2× faster end to end, but uses about
  2× the triangles: OpenCascade's triangle placement is more economical. Closing that gap is the main
  open engineering item.
* Size: the Stepwright WebAssembly module is 0.7 MB (0.24 MB gzipped); the stripped CLI is 1.3 MB.

## Install

**CLI**: download a binary from [Releases](https://github.com/Huckcity/stepwright/releases)
(Linux x86-64/aarch64 static, macOS arm64/x86-64, Windows), or build with `cargo build --release`.

```
stepwright part.step -o part.stl                  # mesh at 0.1 % of model size
stepwright part.step -o part.glb --tol 0.01       # absolute chordal tolerance in mm
stepwright asm.stp -o asm.3mf --report r.json     # per-part volume, area, watertightness
stepwright *.step --out-dir meshes --format stl   # batch
stepwright part.igs --info                        # summary, warnings
```

Options: `--tol <mm>`, `--rel <fraction>` (default 0.001), `--angle <deg>`, `--ascii` (STL),
`--zup` / `--mm` (GLB axes/units; default glTF Y-up metres).

**Python**: abi3 wheels for CPython ≥ 3.9 on Linux, macOS and Windows are attached to each release
(`pip install stepwright-0.1.0-*.whl`):

```python
import stepwright
stepwright.convert("part.step", "part.stl", tolerance=0.01)
m = stepwright.load("assembly.step", relative=0.001)
for inst in m.instances():          # world-placed bodies, millimetres
    print(inst["body"], inst["volume"], inst["watertight"])
bodies = m.bodies()                 # meshes as packed float32 / uint32 buffers
nodes, roots = m.tree()             # assembly structure with matrices
```

**Blender**: download `stepwright_importer-<version>.zip` from Releases and install it via
*Edit → Preferences → Get Extensions → Install from Disk*. Imports keep the assembly as empties,
share meshes between instances, turn STEP/IGES colours into materials, and use the exact surface
normals.

**Rust**:

```rust
let model = stepwright::read(&std::fs::read("part.step")?)?;
let t = stepwright::tessellate(&model, &stepwright::TessOptions { relative: 0.001, ..Default::default() });
let mut stl = Vec::new();
stepwright::export::write_stl_binary(&t.export(), &mut stl)?;
```

## How it works

1. **Parse.** A streaming ISO 10303-21 parser (complex entities, `\X2\` string escapes) or an
   IGES fixed-column parser builds the entity table.
2. **Map.** Entities become a format-neutral B-rep: faces bounded by loops of *shared* edges,
   bodies, and an assembly tree. STEP product structure (NAUO, context-dependent shape
   representations, item-defined transformations, mapped items), length and plane-angle units
   and styled-item colours are resolved; AP242 tessellated solids are read when a part has no
   exact B-rep.
3. **Discretise edges once.** Each edge is sampled to the chordal and angular tolerance and the
   same points are used by both adjacent faces, so meshes are watertight by construction.
4. **Triangulate each face in parameter space.** Boundary points are inverted onto the surface
   (closed forms for analytic surfaces, Newton iteration for NURBS and swept surfaces); seams,
   poles and loops that wrap around periodic surfaces without a seam edge are resolved into
   closed UV polygons; a constrained Delaunay triangulation in a metric-corrected UV space is
   refined at triangle centroids and edge midpoints until every triangle is within tolerance of
   the true surface.
5. **Check.** Solids are re-oriented from their topology (writers disagree on orientation flags)
   and every mesh can be measured for volume, area and watertightness.

## Benchmark and judge

The judge never trusts Stepwright's own measurements. For every file it:

* computes exact reference values with OpenCascade (`BRepGProp` volume and area integrated on the
  exact geometry, faces-only bounding box), `bench/judge/occt_ref.py`;
* runs the release binary, parses the GLB independently (numpy) and checks:
  all faces tessellated · solid count equals OpenCascade's · every solid watertight (closed and
  consistently oriented) · |ΔV| ≤ tolerance × area · |ΔA| ≤ 1.5 % · bounding box within 2 tol ·
  **deviation**: sampled triangle centroids within 2 tol of the exact faces · **coverage**:
  sampled points of the exact faces within 2.25 tol of the mesh,
  `bench/judge/judge.py`.

Tolerance for the judged runs: 0.05 % of the model's bounding-box diagonal, angular 28.6°.

Corpus (rebuilt locally by `bench/make_corpus.py`; files not redistributed):

* **KiCad packages3D**: all 7,256 STEP models of KiCad's 3D library (CC-BY-SA), written by
  KiCad StepUp, FreeCAD, OpenCascade and vendor CAD tools;
* **NIST MBE PMI test models**: 38 STEP files exported from CATIA, NX, Creo and SolidWorks
  (AP203 and AP242, public domain);
* **Synthetic**: 162 STEP and 154 IGES parts from `bench/gen_synth.py` (MIT): NURBS lofts,
  helical sweeps, revolved and extruded splines, offsets, rolling-ball fillets, shells, inch units,
  coloured instanced assemblies.

Reproduce: `bench/.venv/bin/python bench/judge/judge.py --bin target/release/stepwright --ref bench/ref --out bench/runs/x bench/corpus/*.txt`.

## Limitations

Of 7,610 judged files, 105 fail at least one check (all files are read; 7 of 2.6 million faces fail to tessellate). The causes found:

* **Self-overlapping sliver faces** in a few vendor models (e.g. Coilcraft inductors), where a face's two boundary curves
  nearly coincide and cross: the face triangulation leaks.
* **Closed periodic B-spline extrusions**: refinement converges slowly near the seam, leaving deviations of 2–20× the tolerance
  on some synthetic parts.
* **IGES trimmed faces on surfaces of revolution (120)**: Stepwright inverts 3D trimming curves instead of using the IGES
  parameter-space curves, and occasionally picks the wrong side of a closed surface.
* **Loop orientation**: a sphere face whose only loop violates the ISO loop-orientation convention (one NIST AP203 file)
  becomes the opposite cap. OpenCascade repairs such faces heuristically; Stepwright follows the standard.
* **Triangle economy**: see the head-to-head; meshes are within tolerance but larger than OpenCascade's at equal accuracy.
* Not implemented: AP242 PMI and annotation display, IGES 114 bicubic patches and 308/408 subfigure instancing,
  STEP writing.

The judge itself had to work around OpenCascade in places, all documented in `bench/judge/judge.py`: some reference
solids come back inside-out (negative volume), its "optimal" NURBS bounding boxes can be loose, and its point
classification and own meshes are occasionally wrong on odd faces. Each case is cross-checked against a second
OpenCascade computation rather than trusted to Stepwright.

## License

MIT, except the Blender add-on in `blender/stepwright_importer`, which is GPL-3.0-or-later as the
Blender Extensions platform requires (it bundles the MIT library). The benchmark corpora keep their own licences and are not part of this repository; the
synthetic fixtures in `tests/fixtures` are MIT.
