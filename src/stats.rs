//! Mesh measurements: volume, area, bounding box and watertightness.

use crate::math::*;
use crate::tess::Mesh;
use std::collections::HashMap;

#[derive(Clone, Debug, Default)]
pub struct MeshStats {
    pub triangles: usize,
    pub volume: f64,
    pub area: f64,
    pub bbox: Aabb,
    /// Edges used in one direction only (holes).
    pub boundary_edges: usize,
    /// Edges used unequally in the two directions (orientation conflicts).
    pub bad_edges: usize,
    /// Closed edges shared by more than two triangles (non-manifold but watertight).
    pub nonmanifold_edges: usize,
}

impl MeshStats {
    pub fn watertight(&self) -> bool {
        self.boundary_edges == 0 && self.bad_edges == 0 && self.triangles > 0
    }
}

/// Measure a mesh after applying `xf`.
pub fn measure(m: &Mesh, xf: &Xform) -> MeshStats {
    let pts: Vec<V3> = m.positions.iter().map(|p| xf.point(*p)).collect();
    let mut st = MeshStats {
        triangles: m.indices.len(),
        ..Default::default()
    };
    for p in &pts {
        st.bbox.add(*p);
    }
    let c = if st.bbox.is_empty() {
        V3::ZERO
    } else {
        (st.bbox.min + st.bbox.max) * 0.5
    };
    let mut vol = 0.0;
    let mut area = 0.0;
    for t in &m.indices {
        let a = pts[t[0] as usize] - c;
        let b = pts[t[1] as usize] - c;
        let d = pts[t[2] as usize] - c;
        vol += a.dot(b.cross(d));
        area += (b - a).cross(d - a).norm();
    }
    st.volume = vol / 6.0;
    st.area = area / 2.0;
    // weld identical positions (bitwise) and count directed edges
    let mut weld: HashMap<[u64; 3], u32> = HashMap::with_capacity(m.positions.len());
    let ids: Vec<u32> = m
        .positions
        .iter()
        .map(|p| {
            let k = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
            let n = weld.len() as u32;
            *weld.entry(k).or_insert(n)
        })
        .collect();
    let mut edges: HashMap<(u32, u32), (u32, u32)> =
        HashMap::with_capacity(m.indices.len() * 3 / 2);
    for t in &m.indices {
        for k in 0..3 {
            let a = ids[t[k] as usize];
            let b = ids[t[(k + 1) % 3] as usize];
            if a == b {
                continue;
            }
            let key = (a.min(b), a.max(b));
            let e = edges.entry(key).or_insert((0, 0));
            if a < b {
                e.0 += 1;
            } else {
                e.1 += 1;
            }
        }
    }
    for (_, (f, r)) in edges {
        if f == r {
            if f > 1 {
                st.nonmanifold_edges += 1;
            }
        } else if f == 0 || r == 0 {
            st.boundary_edges += 1;
        } else {
            st.bad_edges += 1;
        }
    }
    st
}
