//! # stepwright
//!
//! Pure-Rust reader and tessellator for STEP (ISO 10303-21; AP203, AP214, AP242) and IGES
//! boundary-representation CAD files. Reads the exact B-rep geometry (planes, quadrics, tori,
//! NURBS, surfaces of revolution/extrusion, offsets), the assembly structure, units and colours,
//! and turns it into watertight triangle meshes written as glTF/GLB, STL, OBJ, PLY or 3MF.
//!
//! ```no_run
//! let bytes = std::fs::read("part.step").unwrap();
//! let model = stepwright::read(&bytes).unwrap();
//! let scene = stepwright::tessellate(&model, &stepwright::TessOptions::default());
//! let mut glb = Vec::new();
//! stepwright::export::write_glb(&scene.export(), Default::default(), &mut glb).unwrap();
//! ```

#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::too_many_arguments
)]

pub mod export;
pub mod geom;
pub mod iges;
pub mod math;
pub mod model;
pub mod nurbs;
pub mod p21;
pub mod stats;
pub mod step;
pub mod tess;

pub use model::Model;
pub use tess::{BodyMesh, Mesh, TessOptions};

use std::fmt;

#[derive(Debug)]
pub enum Error {
    Parse(String),
    Empty(String),
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Parse(s) => write!(f, "parse error: {s}"),
            Error::Empty(s) => write!(f, "{s}"),
        }
    }
}
impl std::error::Error for Error {}

/// File format detected from content.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Step,
    Iges,
}

pub fn detect(bytes: &[u8]) -> Option<Format> {
    let head = &bytes[..bytes.len().min(4096)];
    let s = String::from_utf8_lossy(head);
    let t = s.trim_start_matches('\u{feff}').trim_start();
    if t.to_ascii_uppercase().starts_with("ISO-10303-21") {
        return Some(Format::Step);
    }
    // IGES: 80-column records with section letter in column 73
    let first = s.lines().next().unwrap_or("");
    if first.len() >= 73 && matches!(first.as_bytes()[72], b'S' | b'G') {
        return Some(Format::Iges);
    }
    None
}

/// Read a STEP or IGES file from memory.
pub fn read(bytes: &[u8]) -> Result<Model, Error> {
    match detect(bytes) {
        Some(Format::Iges) => iges::read(bytes),
        _ => {
            let f = p21::parse(bytes).map_err(|e| Error::Parse(e.to_string()))?;
            Ok(step::decode(&f))
        }
    }
}

/// A tessellated model.
pub struct Tessellation<'a> {
    pub model: &'a Model,
    pub meshes: Vec<BodyMesh>,
    /// Chordal tolerance actually used (native units).
    pub tolerance: f64,
}

impl<'a> Tessellation<'a> {
    pub fn export(&self) -> export::Scene<'_> {
        export::Scene {
            model: self.model,
            meshes: &self.meshes,
        }
    }
}

pub fn tessellate<'a>(model: &'a Model, opts: &TessOptions) -> Tessellation<'a> {
    let (meshes, tolerance) = tess::tessellate_model(model, opts);
    Tessellation {
        model,
        meshes,
        tolerance,
    }
}

/// Millimetres per native unit of the first root (1.0 for mm files).
pub fn native_to_mm(model: &Model) -> f64 {
    model
        .roots
        .first()
        .map(|&r| model.nodes[r].xform.det3().abs().cbrt())
        .filter(|s| *s > 0.0)
        .unwrap_or(1.0)
}
