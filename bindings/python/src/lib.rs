//! Python bindings for stepwright.
//!
//! ```python
//! import stepwright
//! m = stepwright.load("part.step", relative=0.001)
//! m.save("part.stl")
//! for inst in m.instances():   # world-placed bodies (millimetres)
//!     inst["name"], inst["matrix"], inst["mesh"]
//! ```
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;

type Group = (u32, u32, Option<(f32, f32, f32, f32)>);
use pyo3::types::{PyBytes, PyDict, PyList};
use sw::{export, stats, TessOptions};

#[pyclass(module = "stepwright", unsendable)]
struct Model {
    model: sw::Model,
    meshes: Vec<sw::BodyMesh>,
    tolerance: f64,
}

fn tessellate(model: sw::Model, tolerance: Option<f64>, relative: f64, angle: f64) -> Model {
    let mut opts = TessOptions {
        relative,
        angular: angle.to_radians(),
        ..Default::default()
    };
    if let Some(t) = tolerance {
        opts.linear = Some(t / sw::native_to_mm(&model));
    }
    let (meshes, tol) = sw::tess::tessellate_model(&model, &opts);
    Model {
        model,
        meshes,
        tolerance: tol,
    }
}

/// Load a STEP or IGES file and tessellate it.
///
/// tolerance: absolute chordal tolerance in millimetres (overrides `relative`)
/// relative: chordal tolerance as a fraction of the model size
/// angle: angular tolerance in degrees
#[pyfunction]
#[pyo3(signature = (path, tolerance=None, relative=0.001, angle=28.6))]
fn load(
    py: Python<'_>,
    path: &str,
    tolerance: Option<f64>,
    relative: f64,
    angle: f64,
) -> PyResult<Model> {
    let bytes = std::fs::read(path).map_err(|e| PyIOError::new_err(format!("{path}: {e}")))?;
    py.detach(|| {
        let model = sw::read(&bytes).map_err(|e| e.to_string())?;
        Ok::<_, String>(tessellate(model, tolerance, relative, angle))
    })
    .map_err(PyValueError::new_err)
}

/// Load from bytes (STEP or IGES content).
#[pyfunction]
#[pyo3(signature = (data, tolerance=None, relative=0.001, angle=28.6))]
fn loads(
    py: Python<'_>,
    data: &[u8],
    tolerance: Option<f64>,
    relative: f64,
    angle: f64,
) -> PyResult<Model> {
    let data = data.to_vec();
    py.detach(|| {
        let model = sw::read(&data).map_err(|e| e.to_string())?;
        Ok::<_, String>(tessellate(model, tolerance, relative, angle))
    })
    .map_err(PyValueError::new_err)
}

/// Convert a file in one call; the output format follows the extension.
#[pyfunction]
#[pyo3(signature = (src, dst, tolerance=None, relative=0.001, angle=28.6))]
fn convert(
    py: Python<'_>,
    src: &str,
    dst: &str,
    tolerance: Option<f64>,
    relative: f64,
    angle: f64,
) -> PyResult<()> {
    let m = load(py, src, tolerance, relative, angle)?;
    m.save(dst)
}

fn color_tuple(c: Option<[f32; 4]>) -> Option<(f32, f32, f32, f32)> {
    c.map(|c| (c[0], c[1], c[2], c[3]))
}

#[pymethods]
impl Model {
    /// Chordal tolerance used, in the file's units.
    #[getter]
    fn tolerance(&self) -> f64 {
        self.tolerance
    }
    /// Millimetres per file unit.
    #[getter]
    fn mm_per_unit(&self) -> f64 {
        sw::native_to_mm(&self.model)
    }
    #[getter]
    fn source(&self) -> String {
        self.model.source_system.clone()
    }
    #[getter]
    fn warnings(&self) -> Vec<String> {
        self.model.warnings.clone()
    }
    #[getter]
    fn face_count(&self) -> usize {
        self.model.faces.len()
    }
    #[getter]
    fn failed_faces(&self) -> usize {
        self.meshes.iter().map(|m| m.failed_faces.len()).sum()
    }

    /// Write the tessellation: .glb .stl .obj .ply .3mf
    fn save(&self, path: &str) -> PyResult<()> {
        let ext = path.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
        let mut out = Vec::new();
        let s = export::Scene {
            model: &self.model,
            meshes: &self.meshes,
        };
        let r = match ext.as_str() {
            "glb" => export::write_glb(&s, export::GltfOptions::default(), &mut out),
            "stl" => export::write_stl_binary(&s, &mut out),
            "obj" => export::write_obj(&s, &mut out),
            "ply" => export::write_ply(&s, &mut out),
            "3mf" => export::write_3mf(&s, &mut out),
            _ => {
                return Err(PyValueError::new_err(format!(
                    "unknown output format .{ext}"
                )))
            }
        };
        r.and_then(|_| std::fs::write(path, &out))
            .map_err(|e| PyIOError::new_err(e.to_string()))
    }

    /// Bodies with their meshes in file units: list of dicts with keys
    /// name, kind ("solid"/"shell"), color, positions (bytes, float32 xyz), normals (bytes),
    /// indices (bytes, uint32), groups (list of (first_triangle, count, color)).
    fn bodies<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let out = PyList::empty(py);
        for (b, m) in self.model.bodies.iter().zip(&self.meshes) {
            let d = PyDict::new(py);
            d.set_item("name", &b.name)?;
            d.set_item(
                "kind",
                if b.kind == sw::model::BodyKind::Solid {
                    "solid"
                } else {
                    "shell"
                },
            )?;
            d.set_item("color", color_tuple(b.color))?;
            let mut pos = Vec::with_capacity(m.mesh.positions.len() * 12);
            for p in &m.mesh.positions {
                for c in [p.x as f32, p.y as f32, p.z as f32] {
                    pos.extend_from_slice(&c.to_le_bytes());
                }
            }
            let mut nrm = Vec::with_capacity(m.mesh.normals.len() * 12);
            for n in &m.mesh.normals {
                let n = n.normalized();
                for c in [n.x as f32, n.y as f32, n.z as f32] {
                    nrm.extend_from_slice(&c.to_le_bytes());
                }
            }
            let mut idx = Vec::with_capacity(m.mesh.indices.len() * 12);
            for t in &m.mesh.indices {
                for i in t {
                    idx.extend_from_slice(&i.to_le_bytes());
                }
            }
            d.set_item("positions", PyBytes::new(py, &pos))?;
            d.set_item("normals", PyBytes::new(py, &nrm))?;
            d.set_item("indices", PyBytes::new(py, &idx))?;
            let groups: Vec<Group> = m
                .mesh
                .groups
                .iter()
                .map(|g| (g.0, g.1, color_tuple(g.2)))
                .collect();
            d.set_item("groups", groups)?;
            out.append(d)?;
        }
        Ok(out)
    }

    /// Assembly tree: list of nodes (name, matrix as 16 floats column-major, bodies, children,
    /// color) and the root indices. Root matrices include the unit scale to millimetres.
    fn tree<'py>(&self, py: Python<'py>) -> PyResult<(Bound<'py, PyList>, Vec<usize>)> {
        let out = PyList::empty(py);
        for n in &self.model.nodes {
            let d = PyDict::new(py);
            d.set_item("name", &n.name)?;
            d.set_item("matrix", n.xform.to_gltf().to_vec())?;
            d.set_item("bodies", n.bodies.clone())?;
            d.set_item("children", n.children.clone())?;
            d.set_item("color", color_tuple(n.color))?;
            out.append(d)?;
        }
        Ok((out, self.model.roots.clone()))
    }

    /// World-placed body instances (millimetres): list of dicts with body index, matrix
    /// (16 floats column-major), color, and measured volume/area/watertightness.
    fn instances<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let out = PyList::empty(py);
        for inst in self.model.instances() {
            let d = PyDict::new(py);
            let st = stats::measure(&self.meshes[inst.body].mesh, &inst.xform);
            d.set_item("body", inst.body)?;
            d.set_item("matrix", inst.xform.to_gltf().to_vec())?;
            d.set_item("color", color_tuple(inst.color))?;
            d.set_item("triangles", st.triangles)?;
            d.set_item("volume", st.volume)?;
            d.set_item("area", st.area)?;
            d.set_item("watertight", st.watertight())?;
            out.append(d)?;
        }
        Ok(out)
    }

    fn __repr__(&self) -> String {
        format!(
            "<stepwright.Model faces={} bodies={} instances={} triangles={}>",
            self.model.faces.len(),
            self.model.bodies.len(),
            self.model.instances().len(),
            self.meshes
                .iter()
                .map(|m| m.mesh.indices.len())
                .sum::<usize>()
        )
    }
}

#[pymodule]
fn stepwright(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Model>()?;
    m.add_function(wrap_pyfunction!(load, m)?)?;
    m.add_function(wrap_pyfunction!(loads, m)?)?;
    m.add_function(wrap_pyfunction!(convert, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
