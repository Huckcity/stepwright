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
| **Python** | `pip install stepwright` → `stepwright.convert("a.step", "a.3mf")` |
| **Blender** | extension for Blender 4.2+: *File → Import → STEP / IGES*, with assembly hierarchy, instancing and colours |
| **Rust** | `stepwright::read(&bytes)` → B-rep model → `tessellate` → exporters |

Every number below comes from an independent judge: [OpenCascade](https://dev.opencascade.org/),
the reference open-source CAD kernel, computing exact B-rep properties of the same files.

## Results

RESULTS_TABLE

### Head-to-head with OpenCascade

INCUMBENT_TABLE

## Install

**CLI**: download a binary from [Releases](https://github.com/Huckcity/stepwright/releases), or
`cargo install stepwright`.

```
stepwright part.step -o part.stl                  # mesh at 0.1 % of model size
stepwright part.step -o part.glb --tol 0.01       # absolute chordal tolerance in mm
stepwright asm.stp -o asm.3mf --report r.json     # per-part volume, area, watertightness
stepwright *.step --out-dir meshes --format stl   # batch
stepwright part.igs --info                        # summary, warnings
```

Options: `--tol <mm>`, `--rel <fraction>` (default 0.001), `--angle <deg>`, `--ascii` (STL),
`--zup` / `--mm` (GLB axes/units; default glTF Y-up metres).

**Python** (abi3 wheels for CPython ≥ 3.9 on Linux, macOS, Windows):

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

LIMITATIONS

## License

MIT. The benchmark corpora keep their own licences and are not part of this repository; the
synthetic fixtures in `tests/fixtures` are MIT.
