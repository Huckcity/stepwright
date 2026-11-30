//! Format-independent B-rep model: bodies made of faces bounded by loops of shared edges, plus
//! the assembly tree that places them.

use crate::geom::{Curve, Surface};
use crate::math::*;
use std::collections::HashMap;
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct Edge {
    /// None for degenerate (zero-length) edges.
    pub curve: Option<Arc<Curve>>,
    pub start: V3,
    pub end: V3,
    pub same_sense: bool,
}

#[derive(Clone, Debug)]
pub enum Bound {
    /// Oriented edges: (edge id, orientation).
    Edges(Vec<(u64, bool)>),
    Vertex(V3),
    Poly(Vec<V3>),
    /// A trimming loop given directly in the surface's parameter space (x = u, y = v):
    /// segments (2D curve, t0, t1).
    Uv(Vec<(Curve, f64, f64)>),
}

#[derive(Clone, Debug)]
pub struct Loop {
    pub outer: bool,
    /// Bound orientation flag (false reverses the loop).
    pub orientation: bool,
    pub bound: Bound,
}

#[derive(Clone, Debug)]
pub struct Face {
    pub id: u64,
    pub surface: Option<Arc<Surface>>,
    pub same_sense: bool,
    pub loops: Vec<Loop>,
    pub color: Option<[f32; 4]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BodyKind {
    Solid,
    Shell,
}

#[derive(Clone, Debug)]
pub struct Body {
    pub id: u64,
    pub name: String,
    pub kind: BodyKind,
    /// (face index into Model::faces, orientation flag)
    pub faces: Vec<(usize, bool)>,
    pub color: Option<[f32; 4]>,
}

#[derive(Clone, Debug, Default)]
pub struct Node {
    pub name: String,
    /// Transform from this node's native coordinates to its parent's (or, for roots, to mm).
    pub xform: Xform,
    pub bodies: Vec<usize>,
    pub children: Vec<usize>,
    pub color: Option<[f32; 4]>,
}

#[derive(Clone, Debug, Default)]
pub struct Model {
    pub faces: Vec<Face>,
    pub edges: HashMap<u64, Edge>,
    pub bodies: Vec<Body>,
    pub nodes: Vec<Node>,
    pub roots: Vec<usize>,
    pub warnings: Vec<String>,
    pub source_system: String,
    pub schema: String,
    /// Modelling tolerance from the file (in native units), if declared.
    pub uncertainty: Option<f64>,
    /// Bodies that arrive already triangulated (AP242 tessellated geometry), by body index:
    /// (positions, triangles) in native units.
    pub pretessellated: HashMap<usize, (Vec<V3>, Vec<[u32; 3]>)>,
}

/// A body placed in the world (millimetres).
#[derive(Clone, Debug)]
pub struct Instance {
    pub body: usize,
    pub xform: Xform,
    pub path: Vec<usize>,
    pub color: Option<[f32; 4]>,
}

impl Model {
    /// Flatten the assembly tree into world-placed body instances.
    pub fn instances(&self) -> Vec<Instance> {
        let mut out = Vec::new();
        for &r in &self.roots {
            self.walk(r, Xform::IDENTITY, &mut vec![], None, &mut out, 0);
        }
        out
    }
    fn walk(
        &self,
        n: usize,
        parent: Xform,
        path: &mut Vec<usize>,
        col: Option<[f32; 4]>,
        out: &mut Vec<Instance>,
        depth: usize,
    ) {
        if depth > 64 {
            return;
        }
        let node = &self.nodes[n];
        let x = parent.then_after(&node.xform);
        let col = node.color.or(col);
        path.push(n);
        for &b in &node.bodies {
            out.push(Instance {
                body: b,
                xform: x,
                path: path.clone(),
                color: self.bodies[b].color.or(col),
            });
        }
        for &c in &node.children {
            self.walk(c, x, path, col, out, depth + 1);
        }
        path.pop();
    }
}
