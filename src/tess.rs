//! Tessellation of B-rep faces into watertight triangle meshes.
//!
//! Edges are discretised once (shared by both adjacent faces, so meshes are watertight by
//! construction). Each face is triangulated in its surface's parameter space: boundary loops are
//! mapped to (u, v) by point inversion, seams and poles are resolved, the trimmed domain is
//! triangulated with a constrained Delaunay triangulation, and interior points are added until
//! every triangle is within the chordal tolerance of the true surface.

use crate::geom::{Curve, Surface};
use crate::math::*;
use crate::model::*;
use spade::handles::FixedVertexHandle;
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
use std::collections::HashMap;
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct TessOptions {
    /// Absolute chordal tolerance in model (native) units; overrides `relative`.
    pub linear: Option<f64>,
    /// Chordal tolerance as a fraction of the model's bounding-box diagonal.
    pub relative: f64,
    /// Maximum angle (radians) between adjacent segment/triangle normals.
    pub angular: f64,
    /// Safety cap on vertices per face.
    pub max_face_vertices: usize,
}

impl Default for TessOptions {
    fn default() -> Self {
        TessOptions {
            linear: None,
            relative: 0.001,
            angular: 0.5,
            max_face_vertices: 400_000,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Mesh {
    pub positions: Vec<V3>,
    pub normals: Vec<V3>,
    pub indices: Vec<[u32; 3]>,
    /// Per face: (first triangle, triangle count, colour)
    pub groups: Vec<(u32, u32, Option<[f32; 4]>)>,
}

impl Mesh {
    pub fn append(&mut self, o: &Mesh) {
        let base = self.positions.len() as u32;
        let tbase = self.indices.len() as u32;
        self.positions.extend_from_slice(&o.positions);
        self.normals.extend_from_slice(&o.normals);
        self.indices.extend(
            o.indices
                .iter()
                .map(|t| [t[0] + base, t[1] + base, t[2] + base]),
        );
        self.groups
            .extend(o.groups.iter().map(|g| (g.0 + tbase, g.1, g.2)));
    }
    pub fn triangle_count(&self) -> usize {
        self.indices.len()
    }
}

/// Statistics/diagnostics from a tessellation run.
#[derive(Clone, Debug, Default)]
pub struct TessReport {
    pub faces: usize,
    pub faces_failed: usize,
    pub messages: Vec<String>,
}

/// A discretised edge, from its start vertex to its end vertex.
#[derive(Clone, Debug)]
pub struct EdgePoly {
    pub pts: Vec<V3>,
}

pub fn model_scale(model: &Model) -> f64 {
    let mut bb = Aabb::EMPTY;
    for e in model.edges.values() {
        bb.add(e.start);
        bb.add(e.end);
        // closed edges (one vertex) need samples along the curve to measure their extent
        if e.curve.is_some() && e.start.dist(e.end) < 1e-9 * (1.0 + e.start.norm()) {
            for p in discretize_edge(e, f64::INFINITY, 0.8).pts {
                bb.add(p);
            }
        }
    }
    // faces bounded only by vertex loops (full spheres, closed B-spline bodies): sample the
    // surface over its domain
    for f in &model.faces {
        if f.loops
            .iter()
            .any(|l| matches!(l.bound, Bound::Edges(_) | Bound::Poly(_)))
        {
            continue;
        }
        if let Some(sf) = &f.surface {
            let (u0, u1, v0, v1) = sf.domain();
            let (u0, u1) = if u0.is_finite() {
                (u0, u1)
            } else {
                (0.0, sf.period_u().unwrap_or(1.0))
            };
            let (v0, v1) = if v0.is_finite() {
                (v0, v1)
            } else {
                (0.0, sf.period_v().unwrap_or(1.0))
            };
            for i in 0..=8 {
                for j in 0..=8 {
                    bb.add(sf.eval(
                        u0 + (u1 - u0) * i as f64 / 8.0,
                        v0 + (v1 - v0) * j as f64 / 8.0,
                    ));
                }
            }
        }
    }
    if bb.is_empty() {
        for f in &model.faces {
            for l in &f.loops {
                match &l.bound {
                    Bound::Poly(p) => p.iter().for_each(|q| bb.add(*q)),
                    Bound::Vertex(p) => bb.add(*p),
                    _ => {}
                }
            }
        }
    }
    bb.diag()
}

/// Discretise an edge curve between its vertices.
pub fn discretize_edge(e: &Edge, tol: f64, ang: f64) -> EdgePoly {
    let c = match &e.curve {
        Some(c) => c,
        None => {
            return EdgePoly {
                pts: vec![e.start, e.end],
            }
        }
    };
    if c.is_straight() {
        return EdgePoly {
            pts: vec![e.start, e.end],
        };
    }
    let closed = e.start.dist(e.end) <= 1e-9 * (1.0 + e.start.norm());
    let t0 = c.invert(e.start, None);
    let mut t1 = c.invert(e.end, Some(t0));
    if let Some(per) = c.period() {
        let eps = per * 1e-9;
        if closed {
            t1 = if e.same_sense { t0 + per } else { t0 - per };
        } else if e.same_sense {
            while t1 <= t0 + eps {
                t1 += per;
            }
            while t1 > t0 + per + eps {
                t1 -= per;
            }
        } else {
            while t1 >= t0 - eps {
                t1 -= per;
            }
            while t1 < t0 - per - eps {
                t1 += per;
            }
        }
    } else if closed && (t1 - t0).abs() < 1e-12 {
        // closed but non-periodic curve: traverse its whole range
        let (a, b) = c.range();
        if a.is_finite() && b.is_finite() {
            let (ta, tb) = if e.same_sense { (a, b) } else { (b, a) };
            let ts = sample_params(c, ta, tb, tol, ang);
            let mut pts: Vec<V3> = ts.iter().map(|&t| c.eval(t)).collect();
            *pts.first_mut().unwrap() = e.start;
            *pts.last_mut().unwrap() = e.end;
            return EdgePoly { pts };
        }
    }
    let ts = sample_params(c, t0, t1, tol, ang);
    let mut pts: Vec<V3> = ts.iter().map(|&t| c.eval(t)).collect();
    if pts.len() < 2 {
        pts = vec![e.start, e.end];
    }
    *pts.first_mut().unwrap() = e.start;
    *pts.last_mut().unwrap() = e.end;
    EdgePoly { pts }
}

/// Parameters along a curve from t0 to t1 meeting chordal and angular tolerances.
pub fn sample_params(c: &Curve, t0: f64, t1: f64, tol: f64, ang: f64) -> Vec<f64> {
    let mut seeds: Vec<f64> = match c {
        Curve::Circle { r, .. } => {
            let n = arc_segments(*r, (t1 - t0).abs(), tol, ang);
            return (0..=n)
                .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
                .collect();
        }
        Curve::Ellipse { a, b, .. } => {
            // conservative: use the curvature radius at the major vertex a^2/b... and min/max
            let rmax = a.max(*b);
            let rmin = a.min(*b);
            let rc = (rmin * rmin / rmax).max(1e-12);
            let n_t = arc_segments(rc, (t1 - t0).abs(), tol, ang);
            let n_a = arc_segments(rmax, (t1 - t0).abs(), tol, ang);
            let n = n_t.max(n_a).max(4);
            (0..=n.min(16))
                .map(|i| t0 + (t1 - t0) * i as f64 / n.min(16) as f64)
                .collect()
        }
        Curve::BSpline(b) => {
            let (lo, hi) = (t0.min(t1), t0.max(t1));
            let mut v: Vec<f64> = vec![t0];
            let bp: Vec<f64> = b
                .breakpoints()
                .into_iter()
                .filter(|&k| k > lo + 1e-12 && k < hi - 1e-12)
                .collect();
            let sub = b.p.max(2);
            let mut knots: Vec<f64> = if t1 >= t0 {
                bp
            } else {
                bp.into_iter().rev().collect()
            };
            knots.push(t1);
            let mut prev = t0;
            for k in knots {
                for i in 1..=sub {
                    v.push(prev + (k - prev) * i as f64 / sub as f64);
                }
                prev = k;
            }
            v
        }
        Curve::Polyline(p) => {
            let mut v = vec![t0];
            let (lo, hi) = (t0.min(t1), t0.max(t1));
            let mut inner: Vec<f64> = (1..p.len())
                .map(|i| i as f64)
                .filter(|&k| k > lo + 1e-12 && k < hi - 1e-12)
                .collect();
            if t1 < t0 {
                inner.reverse();
            }
            v.extend(inner);
            v.push(t1);
            return v;
        }
        Curve::Composite(s) => {
            let mut v = vec![t0];
            let (lo, hi) = (t0.min(t1), t0.max(t1));
            let n = s.len();
            for i in 0..(n * 8) {
                let k = i as f64 / 8.0;
                if k > lo + 1e-12 && k < hi - 1e-12 {
                    v.push(k);
                }
            }
            if t1 < t0 {
                v[1..].reverse();
            }
            v.push(t1);
            v
        }
        _ => (0..=8).map(|i| t0 + (t1 - t0) * i as f64 / 8.0).collect(),
    };
    seeds.dedup_by(|a, b| (*a - *b).abs() < 1e-15);
    // adaptive refinement
    let mut out = vec![seeds[0]];
    let mut stack: Vec<(f64, f64, usize)> = Vec::new();
    for w in seeds.windows(2) {
        stack.clear();
        stack.push((w[1], w[0], 0));
        let mut a = w[0];
        // depth-first: process segments left to right
        let mut todo = vec![(w[0], w[1], 0usize)];
        while let Some((x, y, d)) = todo.pop() {
            if d < 14 && out.len() < 200_000 && needs_split(c, x, y, tol, ang) {
                let m = 0.5 * (x + y);
                todo.push((m, y, d + 1));
                todo.push((x, m, d + 1));
            } else {
                out.push(y);
                a = y;
            }
        }
        let _ = a;
    }
    out
}

fn needs_split(c: &Curve, a: f64, b: f64, tol: f64, ang: f64) -> bool {
    let pa = c.eval(a);
    let pb = c.eval(b);
    let chord = pb - pa;
    let cl2 = chord.norm2();
    for f in [0.5, 0.25, 0.75] {
        let pm = c.eval(a + (b - a) * f);
        let dev = if cl2 > 1e-300 {
            let s = ((pm - pa).dot(chord) / cl2).clamp(0.0, 1.0);
            (pa + chord * s).dist(pm)
        } else {
            pm.dist(pa)
        };
        if dev > tol {
            return true;
        }
    }
    let (_, da, _) = c.eval_d(a);
    let (_, db, _) = c.eval_d(b);
    if da.norm2() > 1e-300 && db.norm2() > 1e-300 {
        let cosang = da.normalized().dot(db.normalized()).clamp(-1.0, 1.0);
        if cosang.acos() > ang && cl2.sqrt() > tol * 0.5 {
            return true;
        }
    }
    false
}

fn arc_segments(r: f64, sweep: f64, tol: f64, ang: f64) -> usize {
    let r = r.abs().max(1e-300);
    let step_dev = if tol < r {
        2.0 * (1.0 - tol / r).acos()
    } else {
        PI
    };
    let step = step_dev.min(ang).max(1e-4);
    ((sweep / step).ceil() as usize).clamp(1, 100_000)
}

// ---------------------------------------------------------------------------- face tessellation

#[derive(Clone, Copy, Debug)]
struct LPt {
    p: V3,
    uv: V2,
    /// index of the oriented edge within its loop (for seam detection); usize::MAX = none
    edge: usize,
    pole: bool,
}

struct FaceCtx<'a> {
    s: &'a Surface,
    tol: f64,
    ang: f64,
    scale: f64,
    pu: Option<f64>,
    pv: Option<f64>,
    same_sense: bool,
    debug: bool,
}

/// Build 3D loops (point lists with per-point edge tags) for a face.
fn face_loops(
    face: &Face,
    edges: &HashMap<u64, Arc<EdgePoly>>,
) -> Vec<(Vec<LPt>, Vec<(u64, bool)>, bool)> {
    let mut out = Vec::new();
    for l in &face.loops {
        match &l.bound {
            Bound::Edges(es) => {
                let mut pts: Vec<LPt> = Vec::new();
                let mut seq: Vec<(u64, bool)> = es.clone();
                if !l.orientation {
                    seq.reverse();
                    for s in seq.iter_mut() {
                        s.1 = !s.1;
                    }
                }
                for (k, &(eid, ori)) in seq.iter().enumerate() {
                    let poly = match edges.get(&eid) {
                        Some(p) => p,
                        None => continue,
                    };
                    let n = poly.pts.len();
                    for j in 0..n {
                        let p = if ori {
                            poly.pts[j]
                        } else {
                            poly.pts[n - 1 - j]
                        };
                        if j == 0 {
                            if let Some(last) = pts.last() {
                                if last.p == p {
                                    continue;
                                }
                            }
                        }
                        pts.push(LPt {
                            p,
                            uv: v2(0.0, 0.0),
                            edge: k,
                            pole: false,
                        });
                    }
                }
                if pts.len() > 1 && pts.first().unwrap().p == pts.last().unwrap().p {
                    pts.pop();
                }
                if !pts.is_empty() {
                    out.push((pts, seq, l.outer));
                }
            }
            Bound::Poly(p) => {
                let mut pts: Vec<LPt> = p
                    .iter()
                    .map(|&q| LPt {
                        p: q,
                        uv: v2(0.0, 0.0),
                        edge: usize::MAX,
                        pole: false,
                    })
                    .collect();
                if !l.orientation {
                    pts.reverse();
                }
                if pts.len() > 1 && pts.first().unwrap().p == pts.last().unwrap().p {
                    pts.pop();
                }
                out.push((pts, vec![], l.outer));
            }
            Bound::Vertex(_) | Bound::Uv(_) => {}
        }
    }
    out
}

/// Signed area of a uv polygon.
fn signed_area(r: &[V2]) -> f64 {
    let mut a = 0.0;
    for i in 0..r.len() {
        let p = r[i];
        let q = r[(i + 1) % r.len()];
        a += p.u * q.v - q.u * p.v;
    }
    0.5 * a
}

/// Map loop points to the surface parameter space, resolving seams, poles and periodicity.
/// Returns uv rings (closed polygons, possibly with "cut" segments) and the 3D point of each
/// ring vertex.
fn param_loops(
    ctx: &FaceCtx,
    loops: &mut [(Vec<LPt>, Vec<(u64, bool)>, bool)],
    vertex_pts: &[V3],
) -> Result<Vec<Vec<(V2, V3)>>, String> {
    let s = ctx.s;
    // 1. raw inversion with hint chaining
    for (pts, _, _) in loops.iter_mut() {
        let mut prev: Option<V2> = None;
        for lp in pts.iter_mut() {
            let uv = s.invert(lp.p, prev);
            lp.uv = uv;
            let (du, dv) = s.singular_at(uv, ctx.scale);
            lp.pole = du || dv;
            if !lp.pole {
                prev = Some(uv);
            }
        }
    }
    if ctx.debug {
        for (pts, _, _) in loops.iter() {
            for p in pts.iter() {
                eprintln!("raw e{} ({:.5},{:.5})", p.edge, p.uv.u, p.uv.v);
            }
        }
    }
    // 2. resolve periodicity per direction
    if let Some(pu) = ctx.pu {
        resolve_periodic(ctx, loops, pu, true);
    }
    if let Some(pv) = ctx.pv {
        resolve_periodic(ctx, loops, pv, false);
    }
    // 3. poles: replace each pole point by points carrying neighbours' free parameter
    let mut rings: Vec<(Vec<(V2, V3)>, bool)> = Vec::new();
    for (pts, _, outer) in loops.iter() {
        let n = pts.len();
        let mut ring: Vec<(V2, V3)> = Vec::with_capacity(n + 4);
        if pts.iter().all(|p| p.pole) {
            continue;
        }
        for i in 0..n {
            let lp = pts[i];
            if !lp.pole {
                ring.push((lp.uv, lp.p));
                continue;
            }
            let (du, dv) = s.singular_at(lp.uv, ctx.scale);
            // previous and next non-pole neighbours
            let mut a = (i + n - 1) % n;
            while pts[a].pole && a != i {
                a = (a + n - 1) % n;
            }
            let mut b = (i + 1) % n;
            while pts[b].pole && b != i {
                b = (b + 1) % n;
            }
            let (ua, ub) = (pts[a].uv, pts[b].uv);
            if du {
                ring.push((v2(ua.u, lp.uv.v), lp.p));
                if (ub.u - ua.u).abs() > 1e-12 {
                    ring.push((v2(ub.u, lp.uv.v), lp.p));
                }
            } else if dv {
                ring.push((v2(lp.uv.u, ua.v), lp.p));
                if (ub.v - ua.v).abs() > 1e-12 {
                    ring.push((v2(lp.uv.u, ub.v), lp.p));
                }
            } else {
                ring.push((lp.uv, lp.p));
            }
        }
        rings.push((ring, *outer));
    }
    if rings.is_empty() {
        return Err("no usable loops".into());
    }
    // 4. wrapping loops (closed around a periodic direction without a seam edge)
    let mut wrap_u = vec![0i64; rings.len()];
    let mut wrap_v = vec![0i64; rings.len()];
    for (k, (r, _)) in rings.iter().enumerate() {
        // count parameter jumps of about one period between distinct 3D points
        let n = r.len();
        for i in 0..n {
            let (a, b) = (r[i], r[(i + 1) % n]);
            if a.1 == b.1 {
                continue;
            }
            if let Some(pu) = ctx.pu {
                let d = b.0.u - a.0.u;
                if d.abs() > 0.5 * pu {
                    wrap_u[k] -= (d / pu).round() as i64;
                }
            }
            if let Some(pv) = ctx.pv {
                let d = b.0.v - a.0.v;
                if d.abs() > 0.5 * pv {
                    wrap_v[k] -= (d / pv).round() as i64;
                }
            }
        }
    }
    let any_u = wrap_u.iter().any(|&w| w != 0);
    let any_v = wrap_v.iter().any(|&w| w != 0);
    if any_u && any_v {
        return Err("loops wrap in both periodic directions".into());
    }
    let mut out: Vec<Vec<(V2, V3)>> = Vec::new();
    if any_u || any_v {
        let swap = any_v;
        let per = if swap {
            ctx.pv.unwrap()
        } else {
            ctx.pu.unwrap()
        };
        let wraps = if swap { &wrap_v } else { &wrap_u };
        let sw = |p: V2| if swap { v2(p.v, p.u) } else { p };
        // work in swapped coordinates so the wrapping direction is "u"
        let mut band_loops: Vec<Vec<(V2, V3)>> = Vec::new();
        let mut plain: Vec<Vec<(V2, V3)>> = Vec::new();
        for (k, (r, _)) in rings.iter().enumerate() {
            let rr: Vec<(V2, V3)> = r.iter().map(|&(uv, p)| (sw(uv), p)).collect();
            if wraps[k] != 0 {
                band_loops.push(rr);
            } else {
                plain.push(rr);
            }
        }
        // limits in the non-wrapping direction for bands that reach a pole: vertex loops,
        // surface singularities, then the parameter domain
        let (d0, d1, d2, d3) = s.domain();
        let (dlo, dhi) = if swap { (d0, d1) } else { (d2, d3) };
        let mut sing: Vec<f64> = s.singular_params(!swap);
        for v in vertex_pts {
            let q = s.invert(*v, None);
            sing.push(if swap { q.u } else { q.v });
        }
        let vmin_b = band_loops
            .iter()
            .flat_map(|r| r.iter().map(|x| x.0.v))
            .fold(f64::INFINITY, f64::min);
        let vmax_b = band_loops
            .iter()
            .flat_map(|r| r.iter().map(|x| x.0.v))
            .fold(f64::NEG_INFINITY, f64::max);
        let vlo = sing
            .iter()
            .copied()
            .filter(|&v| v <= vmin_b + 1e-9)
            .fold(f64::NEG_INFINITY, f64::max);
        let vhi = sing
            .iter()
            .copied()
            .filter(|&v| v >= vmax_b - 1e-9)
            .fold(f64::INFINITY, f64::min);
        let vlo = if vlo.is_finite() { vlo } else { dlo };
        let vhi = if vhi.is_finite() { vhi } else { dhi };
        let interior_left = ctx.same_sense != swap; // swapping coordinates mirrors orientation
        let vper = if swap { ctx.pu } else { ctx.pv };
        // place the cut between bands where it has the most clearance from holes
        let holes: Vec<(f64, f64)> = plain
            .iter()
            .map(|r| {
                let lo = r.iter().map(|x| x.0.u).fold(f64::INFINITY, f64::min);
                let hi = r.iter().map(|x| x.0.u).fold(f64::NEG_INFINITY, f64::max);
                (lo, hi)
            })
            .collect();
        let cut = if holes.is_empty() {
            None
        } else {
            let clearance = |u: f64| -> f64 {
                holes
                    .iter()
                    .map(|&(lo, hi)| {
                        let mid = 0.5 * (lo + hi);
                        let half = 0.5 * (hi - lo);
                        let d = (wrap_into(u - mid + per / 2.0, 0.0, per) - per / 2.0).abs();
                        d - half
                    })
                    .fold(f64::INFINITY, f64::min)
            };
            band_loops
                .iter()
                .flat_map(|r| r.iter().map(|x| x.0.u))
                .map(|u| (clearance(u), u))
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1)
        };
        let bands = build_bands(
            &band_loops,
            per,
            vlo,
            vhi,
            interior_left,
            vper,
            cut,
            ctx.tol,
            |uv| {
                let q = sw(uv);
                s.eval(q.u, q.v)
            },
        )?;
        // window for plain loops: [c, c+per) where c = where the band rings start (the cut)
        let c = bands.first().map(|b| b[0].0.u).unwrap_or(0.0);
        for mut r in plain {
            let cu = r.iter().map(|x| x.0.u).sum::<f64>() / r.len() as f64;
            let shift = wrap_into(cu, c, per) - cu;
            for x in r.iter_mut() {
                x.0.u += shift;
            }
            out.push(r);
        }
        out.extend(bands);
        // swap back
        if swap {
            for r in out.iter_mut() {
                for x in r.iter_mut() {
                    x.0 = v2(x.0.v, x.0.u);
                }
            }
        }
    } else {
        // shift non-outer loops into the outer loop's periodic window
        let oi = rings
            .iter()
            .enumerate()
            .max_by(|a, b| {
                let ea = uv_extent(&a.1 .0);
                let eb = uv_extent(&b.1 .0);
                ea.total_cmp(&eb)
            })
            .map(|x| x.0)
            .unwrap();
        let obox = uv_box(&rings[oi].0);
        for (k, (mut r, _)) in rings.into_iter().enumerate() {
            if k != oi {
                let c = r
                    .iter()
                    .fold(v2(0.0, 0.0), |a, x| v2(a.u + x.0.u, a.v + x.0.v));
                let c = v2(c.u / r.len() as f64, c.v / r.len() as f64);
                let su = ctx
                    .pu
                    .map(|p| wrap_into(c.u, obox.0.u, p) - c.u)
                    .unwrap_or(0.0);
                let sv = ctx
                    .pv
                    .map(|p| wrap_into(c.v, obox.0.v, p) - c.v)
                    .unwrap_or(0.0);
                if su != 0.0 || sv != 0.0 {
                    for x in r.iter_mut() {
                        x.0.u += su;
                        x.0.v += sv;
                    }
                }
            }
            out.push(r);
        }
    }
    Ok(out)
}

fn uv_extent(r: &[(V2, V3)]) -> f64 {
    let b = uv_box(r);
    (b.1.u - b.0.u).abs()
        + (b.1.v - b.0.v).abs()
        + signed_area(&r.iter().map(|x| x.0).collect::<Vec<_>>()).abs()
}

fn uv_box(r: &[(V2, V3)]) -> (V2, V2) {
    let mut lo = v2(f64::INFINITY, f64::INFINITY);
    let mut hi = v2(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for x in r {
        lo.u = lo.u.min(x.0.u);
        lo.v = lo.v.min(x.0.v);
        hi.u = hi.u.max(x.0.u);
        hi.v = hi.v.max(x.0.v);
    }
    (lo, hi)
}

/// Resolve one periodic direction: seam edges are pinned to the window boundaries using the
/// loop orientation; other points are unwrapped by continuity.
fn resolve_periodic(
    ctx: &FaceCtx,
    loops: &mut [(Vec<LPt>, Vec<(u64, bool)>, bool)],
    per: f64,
    in_u: bool,
) {
    let get = |uv: V2| if in_u { uv.u } else { uv.v };
    let set = |uv: &mut V2, x: f64| {
        if in_u {
            uv.u = x
        } else {
            uv.v = x
        }
    };
    let other = |uv: V2| if in_u { uv.v } else { uv.u };
    // seam edges: edge ids that appear twice in the face, with constant parameter along them
    let mut count: HashMap<u64, usize> = HashMap::new();
    for (_, seq, _) in loops.iter() {
        for (eid, _) in seq {
            *count.entry(*eid).or_insert(0) += 1;
        }
    }
    // gather the periodic parameter of every sample of every multiply-used edge, over all its
    // occurrences in the face (an occurrence may contribute a single point after de-duplication)
    let mut samples: HashMap<u64, Vec<f64>> = HashMap::new();
    for (pts, seq, _) in loops.iter() {
        for p in pts.iter() {
            if p.pole || p.edge >= seq.len() {
                continue;
            }
            let eid = seq[p.edge].0;
            if count.get(&eid).copied().unwrap_or(0) >= 2 {
                samples.entry(eid).or_default().push(get(p.uv));
            }
        }
    }
    let seam_ids: HashMap<u64, f64> = samples
        .into_iter()
        .filter_map(|(eid, v)| {
            if v.len() < 2 {
                return None;
            }
            let r = v[0];
            let constant = v.iter().all(|x| {
                let d = (x - r).rem_euclid(per);
                d.min(per - d) < 1e-6 * per
            });
            if constant {
                Some((eid, r))
            } else {
                None
            }
        })
        .collect();
    let mut seam_val: Option<f64> = None;
    let mut is_seam_edge: Vec<Vec<bool>> = Vec::new();
    for (_, seq, _) in loops.iter() {
        let mut flags = vec![false; seq.len()];
        for (k, (eid, _)) in seq.iter().enumerate() {
            if let Some(&r) = seam_ids.get(eid) {
                flags[k] = true;
                if seam_val.is_none() {
                    seam_val = Some(r);
                }
            }
        }
        is_seam_edge.push(flags);
    }
    if let Some(s0) = seam_val {
        // window [s0, s0 + per]
        let interior_left = ctx.same_sense;
        let on_lo = |x: f64| (x - s0).abs() < 1e-7 * per;
        let on_hi = |x: f64| (x - s0 - per).abs() < 1e-7 * per;
        for (li, (pts, seq, _)) in loops.iter_mut().enumerate() {
            let n = pts.len();
            let is_seam_pt = |p: &LPt| p.edge < is_seam_edge[li].len() && is_seam_edge[li][p.edge];
            // 1. wrap every non-seam point into the window
            for i in 0..n {
                if pts[i].pole || is_seam_pt(&pts[i]) {
                    continue;
                }
                let x = wrap_into(get(pts[i].uv), s0, per);
                set(&mut pts[i].uv, x);
            }
            // 2. decide the side of each seam occurrence from unambiguous neighbours, falling
            //    back to the loop-orientation convention
            let mut side: Vec<Option<f64>> = vec![None; seq.len()];
            for k in 0..seq.len() {
                if !is_seam_edge[li][k] {
                    continue;
                }
                let idx: Vec<usize> = (0..n).filter(|&i| pts[i].edge == k).collect();
                if idx.is_empty() {
                    continue;
                }
                let mut votes = 0i32;
                // walk backwards from the first point and forwards from the last
                for dir in [-1isize, 1] {
                    let from = if dir < 0 {
                        idx[0]
                    } else {
                        *idx.last().unwrap()
                    };
                    for step in 1..n {
                        let j =
                            ((from as isize + dir * step as isize).rem_euclid(n as isize)) as usize;
                        let pj = &pts[j];
                        if pj.pole || is_seam_pt(pj) {
                            continue;
                        }
                        let y = get(pj.uv);
                        if on_lo(y) || on_hi(y) {
                            continue;
                        }
                        votes += if y - s0 > per / 2.0 { 1 } else { -1 };
                        break;
                    }
                }
                let hi = if votes != 0 {
                    votes > 0
                } else {
                    let ps: Vec<V2> = idx.iter().map(|&i| pts[i].uv).collect();
                    let d = if ps.len() >= 2 {
                        other(*ps.last().unwrap()) - other(ps[0])
                    } else {
                        0.0
                    };
                    // in_u: travelling +v with interior on the left => right boundary (s0+per)
                    let up = d > 0.0;
                    if in_u {
                        up == interior_left
                    } else {
                        up != interior_left
                    }
                };
                side[k] = Some(if hi { s0 + per } else { s0 });
            }
            for i in 0..n {
                if pts[i].pole {
                    continue;
                }
                let k = pts[i].edge;
                if k < side.len() {
                    if let Some(x) = side[k] {
                        set(&mut pts[i].uv, x);
                    }
                }
            }
            // 3. ambiguous points sitting on the window boundary: choose by continuity
            for pass in 0..2 {
                for i in 0..n {
                    let k = pts[i].edge;
                    let pinned = k < side.len() && side[k].is_some();
                    if pts[i].pole || pinned {
                        continue;
                    }
                    let x = get(pts[i].uv);
                    if !(on_lo(x) || on_hi(x)) {
                        continue;
                    }
                    let mut best = None;
                    for step in 1..n {
                        let j = if pass == 0 {
                            (i + n - step) % n
                        } else {
                            (i + step) % n
                        };
                        if pts[j].pole {
                            continue;
                        }
                        let y = get(pts[j].uv);
                        if on_lo(y) || on_hi(y) {
                            let kj = pts[j].edge;
                            let pj = kj < side.len() && side[kj].is_some();
                            if !pj {
                                continue;
                            }
                        }
                        best = Some(y);
                        break;
                    }
                    if let Some(y) = best {
                        let c = if (y - s0).abs() < (y - s0 - per).abs() {
                            s0
                        } else {
                            s0 + per
                        };
                        set(&mut pts[i].uv, c);
                    }
                }
            }
        }
        return;
    }
    // no seam: continuity unwrapping. The free parameter may jump arbitrarily across a pole,
    // so start each loop right after a pole.
    let nloops = loops.len();
    for (pts, _, outer) in loops.iter_mut() {
        let n = pts.len();
        let start = pts
            .iter()
            .position(|p| p.pole)
            .map(|i| (i + 1) % n)
            .unwrap_or(0);
        let mut prev: Option<f64> = None;
        // run index of each point (runs are separated by poles)
        let mut run_of = vec![usize::MAX; n];
        let mut run = 0usize;
        let mut last_pole = false;
        for k in 0..n {
            let i = (start + k) % n;
            if pts[i].pole {
                last_pole = true;
                continue;
            }
            if last_pole && prev.is_some() {
                run += 1;
            }
            last_pole = false;
            run_of[i] = run;
            let x = get(pts[i].uv);
            let y = match prev {
                Some(p) => unwrap_near(x, p, per),
                None => x,
            };
            set(&mut pts[i].uv, y);
            prev = Some(y);
        }
        // Several runs: the shift between runs across a pole is ambiguous. Choose the shifts
        // that give the loop the orientation the face sense implies (outer loops CCW in uv
        // when the face agrees with the surface normal).
        let nruns = run + 1;
        if (2..=4).contains(&nruns) && (*outer || nloops == 1) {
            let want = if ctx.same_sense { 1.0 } else { -1.0 };
            let base: Vec<V2> = pts.iter().map(|p| p.uv).collect();
            let mut best: Option<(f64, Vec<i32>)> = None;
            let combos = 3usize.pow((nruns - 1) as u32);
            for c in 0..combos {
                let mut shifts = vec![0i32; nruns];
                let mut cc = c;
                for r in 1..nruns {
                    shifts[r] = (cc % 3) as i32 - 1;
                    cc /= 3;
                }
                let ring: Vec<V2> = (0..n)
                    .filter(|&i| !pts[i].pole)
                    .map(|i| {
                        let mut q = base[i];
                        let sh = shifts[run_of[i]] as f64 * per;
                        if in_u {
                            q.u += sh
                        } else {
                            q.v += sh
                        }
                        q
                    })
                    .collect();
                let a = signed_area(&ring);
                if a * want > 0.0 {
                    let score = a.abs();
                    if best.as_ref().map(|b| score < b.0).unwrap_or(true) {
                        best = Some((score, shifts));
                    }
                }
            }
            if let Some((_, shifts)) = best {
                for i in 0..n {
                    if pts[i].pole {
                        continue;
                    }
                    let sh = shifts[run_of[i]] as f64 * per;
                    let x = get(pts[i].uv) + sh;
                    set(&mut pts[i].uv, x);
                }
            }
        }
    }
}

/// Build closed rings for loops that wrap once around the periodic direction (in "u" after any
/// coordinate swap). Pairs of bands become one ring joined by two cut segments; a lone band
/// extends to the domain limit (a pole) in the direction of the face interior.
fn build_bands(
    loops: &[Vec<(V2, V3)>],
    per: f64,
    vlo: f64,
    vhi: f64,
    interior_left: bool,
    vper: Option<f64>,
    cut: Option<f64>,
    tol: f64,
    eval: impl Fn(V2) -> V3,
) -> Result<Vec<Vec<(V2, V3)>>, String> {
    // each band: direction (+u or -u), mean v
    struct B {
        pts: Vec<(V2, V3)>,
        up: bool,
        vmean: f64,
    }
    let mut bands: Vec<B> = loops
        .iter()
        .map(|r| {
            let n = r.len();
            let mut w = 0i64;
            for i in 0..n {
                let (a, b) = (r[i], r[(i + 1) % n]);
                let d = b.0.u - a.0.u;
                if a.1 != b.1 && d.abs() > 0.5 * per {
                    w -= (d / per).round() as i64;
                }
            }
            let up = w > 0;
            let vmean = r.iter().map(|x| x.0.v).sum::<f64>() / r.len() as f64;
            B {
                pts: r.clone(),
                up,
                vmean,
            }
        })
        .collect();
    bands.sort_by(|a, b| a.vmean.total_cmp(&b.vmean));
    // interior above a band if (up && interior_left) || (!up && !interior_left)
    let mut above: Vec<bool> = bands.iter().map(|b| b.up == interior_left).collect();
    // When the other direction is periodic too, a band with the interior below it may really
    // bound a region that continues past the period: lift it by one period.
    if let Some(vp) = vper {
        let mut guard = 0;
        while !above.is_empty() && !above[0] && guard < bands.len() {
            let mut b = bands.remove(0);
            for x in b.pts.iter_mut() {
                x.0.v += vp;
            }
            b.vmean += vp;
            bands.push(b);
            let a = above.remove(0);
            above.push(a);
            guard += 1;
        }
    }
    // Normalise each band so that its first point is at the band's minimum u and it is listed
    // in increasing-u order as a polyline from u0 to u0+per (points carry their own 3D).
    let unroll = |b: &B| -> Vec<(V2, V3)> {
        let mut pts = b.pts.clone();
        if !b.up {
            pts.reverse();
        }
        // rotate to start at the vertex nearest the cut (or at min u)
        let mut start = 0;
        let mut best = f64::INFINITY;
        for (i, x) in pts.iter().enumerate() {
            let score = match cut {
                Some(c) => (wrap_into(x.0.u - c + per / 2.0, 0.0, per) - per / 2.0).abs(),
                None => wrap_into(x.0.u, 0.0, per),
            };
            if score < best {
                best = score;
                start = i;
            }
        }
        pts.rotate_left(start);
        // unwrap monotonically
        let mut out: Vec<(V2, V3)> = Vec::with_capacity(pts.len() + 1);
        let mut prev = match cut {
            Some(c) => unwrap_near(pts[0].0.u, c, per),
            None => wrap_into(pts[0].0.u, 0.0, per),
        };
        for (i, x) in pts.iter().enumerate() {
            let u = if i == 0 {
                prev
            } else {
                unwrap_near(x.0.u, prev, per)
            };
            out.push((v2(u, x.0.v), x.1));
            prev = u;
        }
        // closing point = first + per
        let f = out[0];
        out.push((v2(f.0.u + per, f.0.v), f.1));
        out
    };
    let unrolled: Vec<Vec<(V2, V3)>> = bands.iter().map(unroll).collect();
    // shift all to a common window start u0 = min first u
    let mut rings = Vec::new();
    let mut i = 0;
    let n = bands.len();
    let pole_line = |u_a: f64, u_b: f64, v: f64, steps: usize| -> Vec<(V2, V3)> {
        // from u_a to u_b along constant v (exclusive of endpoints handled by caller)
        let p = eval(v2(0.5 * (u_a + u_b), v));
        (0..=steps)
            .map(|k| (v2(u_a + (u_b - u_a) * k as f64 / steps as f64, v), p))
            .collect()
    };
    let steps = 48;
    // interior points of a cut (a straight uv segment that is not a model edge), subdivided
    // until the surface stays within tolerance of the chords
    let cut_pts = |a: (V2, V3), b: (V2, V3)| -> Vec<(V2, V3)> {
        let lerp = |t: f64| v2(a.0.u + (b.0.u - a.0.u) * t, a.0.v + (b.0.v - a.0.v) * t);
        let mut out: Vec<(V2, V3)> = Vec::new();
        let mut stack = vec![(0.0f64, a.1, 1.0f64, b.1, 0usize)];
        let mut done: Vec<(f64, V2, V3)> = Vec::new();
        while let Some((t0, p0, t1, p1, d)) = stack.pop() {
            let tm = 0.5 * (t0 + t1);
            let um = lerp(tm);
            let pm = eval(um);
            let dev = pm.dist((p0 + p1) * 0.5);
            if d < 10 && (dev > tol || d < 1) {
                stack.push((tm, pm, t1, p1, d + 1));
                stack.push((t0, p0, tm, pm, d + 1));
                done.push((tm, um, pm));
            }
        }
        done.sort_by(|x, y| x.0.total_cmp(&y.0));
        for (_, uv, p) in done {
            out.push((uv, p));
        }
        out
    };
    let shifted = |pts: &[(V2, V3)]| -> Vec<(V2, V3)> {
        pts.iter()
            .rev()
            .map(|x| (v2(x.0.u + per, x.0.v), x.1))
            .collect()
    };
    while i < n {
        if !above[i] {
            // interior below this band: region from the lower domain limit up to it
            if !vlo.is_finite() {
                return Err("band without partner on an unbounded surface".into());
            }
            let top = &unrolled[i];
            let u0 = top[0].0.u;
            let pl = pole_line(u0, u0 + per, vlo, steps);
            let trev: Vec<(V2, V3)> = top.iter().rev().cloned().collect();
            let left = cut_pts(*trev.last().unwrap(), pl[0]);
            let mut ring: Vec<(V2, V3)> = Vec::new();
            ring.extend(pl);
            ring.extend(shifted(&left));
            ring.extend(trev);
            ring.extend(left);
            rings.push(ring);
            i += 1;
            continue;
        }
        // interior above band i: partner is the next band (interior below)
        if i + 1 < n && !above[i + 1] {
            let bot = &unrolled[i];
            let top = &unrolled[i + 1];
            let shift = (bot[0].0.u - top[0].0.u) / per;
            let k = shift.round();
            // top band shifted into the same window, traversed right-to-left
            let off = k * per;
            let mut t: Vec<(V2, V3)> = top.iter().map(|x| (v2(x.0.u + off, x.0.v), x.1)).collect();
            t.reverse();
            let left = cut_pts(*t.last().unwrap(), bot[0]);
            let mut ring: Vec<(V2, V3)> = bot.clone();
            ring.extend(shifted(&left));
            ring.extend(t);
            ring.extend(left);
            rings.push(ring);
            i += 2;
        } else {
            // interior above, nothing above: extends to the upper limit
            if !vhi.is_finite() {
                return Err("band without partner on an unbounded surface".into());
            }
            let bot = &unrolled[i];
            let u0 = bot[0].0.u;
            let mut pl = pole_line(u0, u0 + per, vhi, steps);
            pl.reverse();
            let left = cut_pts(*pl.last().unwrap(), bot[0]);
            let mut ring: Vec<(V2, V3)> = bot.clone();
            ring.extend(shifted(&left));
            ring.extend(pl);
            ring.extend(left);
            rings.push(ring);
            i += 1;
        }
    }
    Ok(rings)
}

// ---------------------------------------------------------------------------- segment index

struct SegIndex {
    segs: Vec<(Point2<f64>, Point2<f64>)>,
    x0: f64,
    y0: f64,
    cell: f64,
    nx: usize,
    ny: usize,
    cells: Vec<Vec<u32>>,
    strips: Vec<Vec<u32>>,
}

impl SegIndex {
    fn new(segs: Vec<(Point2<f64>, Point2<f64>)>) -> SegIndex {
        let mut lo = (f64::INFINITY, f64::INFINITY);
        let mut hi = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for (a, b) in &segs {
            for p in [a, b] {
                lo.0 = lo.0.min(p.x);
                lo.1 = lo.1.min(p.y);
                hi.0 = hi.0.max(p.x);
                hi.1 = hi.1.max(p.y);
            }
        }
        let w = (hi.0 - lo.0).max(1e-300);
        let h = (hi.1 - lo.1).max(1e-300);
        let target = (segs.len() as f64).sqrt().clamp(1.0, 512.0);
        let cell = (w.max(h) / target).max(w.max(h) * 1e-6);
        let nx = ((w / cell).ceil() as usize).clamp(1, 1024);
        let ny = ((h / cell).ceil() as usize).clamp(1, 1024);
        let mut idx = SegIndex {
            segs,
            x0: lo.0,
            y0: lo.1,
            cell,
            nx,
            ny,
            cells: vec![vec![]; nx * ny],
            strips: vec![vec![]; ny],
        };
        for (k, (a, b)) in idx.segs.iter().enumerate() {
            let (cx0, cy0) = idx.cell_of(a.x.min(b.x), a.y.min(b.y));
            let (cx1, cy1) = idx.cell_of(a.x.max(b.x), a.y.max(b.y));
            for cy in cy0..=cy1 {
                idx.strips[cy].push(k as u32);
                if (cx1 - cx0 + 1) * (cy1 - cy0 + 1) <= 4096 {
                    for cx in cx0..=cx1 {
                        idx.cells[cy * nx + cx].push(k as u32);
                    }
                }
            }
        }
        idx
    }
    fn cell_of(&self, x: f64, y: f64) -> (usize, usize) {
        let cx = (((x - self.x0) / self.cell).floor().max(0.0) as usize).min(self.nx - 1);
        let cy = (((y - self.y0) / self.cell).floor().max(0.0) as usize).min(self.ny - 1);
        (cx, cy)
    }
    /// Even-odd point-in-polygon test against all rings.
    fn inside(&self, x: f64, y: f64) -> bool {
        if y < self.y0 || y > self.y0 + self.cell * self.ny as f64 {
            return false;
        }
        let (_, cy) = self.cell_of(x, y);
        let mut c = false;
        for &k in &self.strips[cy] {
            let (a, b) = self.segs[k as usize];
            if (a.y > y) != (b.y > y) {
                let xi = a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y);
                if xi > x {
                    c = !c;
                }
            }
        }
        c
    }
    /// Distance from a point to the nearest segment, searching up to `r` away.
    fn near(&self, x: f64, y: f64, r: f64) -> bool {
        let (cx0, cy0) = self.cell_of(x - r, y - r);
        let (cx1, cy1) = self.cell_of(x + r, y + r);
        if (cx1 - cx0 + 1) * (cy1 - cy0 + 1) > 4096 {
            // big radius: brute force
            return self.segs.iter().any(|&(a, b)| seg_dist(a, b, x, y) < r);
        }
        for cy in cy0..=cy1 {
            for cx in cx0..=cx1 {
                for &k in &self.cells[cy * self.nx + cx] {
                    let (a, b) = self.segs[k as usize];
                    if seg_dist(a, b, x, y) < r {
                        return true;
                    }
                }
            }
        }
        false
    }
}

fn seg_dist(a: Point2<f64>, b: Point2<f64>, x: f64, y: f64) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((x - a.x) * dx + (y - a.y) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (px, py) = (a.x + dx * t - x, a.y + dy * t - y);
    (px * px + py * py).sqrt()
}

// ---------------------------------------------------------------------------- triangulation

/// Parameter step lengths (in scaled-uv units, ~ model units) needed by the surface.
fn surface_steps(ctx: &FaceCtx, lo: V2, hi: V2, su: f64, sv: f64) -> (f64, f64) {
    let tol = ctx.tol;
    let ang = ctx.ang;
    let step_for_radius = |r: f64| -> f64 {
        if !r.is_finite() || r <= 0.0 {
            return f64::INFINITY;
        }
        let dev = if tol < r {
            (8.0 * r * tol - 4.0 * tol * tol).max(0.0).sqrt()
        } else {
            2.0 * r
        };
        dev.min(r * ang)
    };
    match ctx.s {
        Surface::Plane { .. } => (f64::INFINITY, f64::INFINITY),
        Surface::Cylinder { r, .. } => (step_for_radius(*r), f64::INFINITY),
        Surface::Cone { r, tan_a, .. } => {
            let rr = (r + lo.v * tan_a).abs().max((r + hi.v * tan_a).abs());
            (step_for_radius(rr) * su / (rr.max(1e-300)), f64::INFINITY)
        }
        Surface::Sphere { r, .. } => (
            step_for_radius(*r) * su / r.abs().max(1e-300),
            step_for_radius(*r),
        ),
        Surface::Torus { major, minor, .. } => (
            step_for_radius(major + minor) * su / (major + minor).abs().max(1e-300),
            step_for_radius(*minor),
        ),
        _ => {
            // numeric curvature estimate on a grid
            let n = 9;
            let mut ru = f64::INFINITY;
            let mut rv = f64::INFINITY;
            let hu = (hi.u - lo.u) / (n - 1) as f64;
            let hv = (hi.v - lo.v) / (n - 1) as f64;
            for i in 0..n {
                for j in 0..n {
                    let u = lo.u + hu * i as f64;
                    let v = lo.v + hv * j as f64;
                    let e = 1e-4;
                    let du = (hi.u - lo.u).max(1e-12) * e;
                    let dv = (hi.v - lo.v).max(1e-12) * e;
                    let p = ctx.s.eval(u, v);
                    let pu0 = ctx.s.eval(u - du, v);
                    let pu1 = ctx.s.eval(u + du, v);
                    let pv0 = ctx.s.eval(u, v - dv);
                    let pv1 = ctx.s.eval(u, v + dv);
                    let d1u = (pu1 - pu0) / (2.0 * du);
                    let d2u = (pu1 - p * 2.0 + pu0) / (du * du);
                    let d1v = (pv1 - pv0) / (2.0 * dv);
                    let d2v = (pv1 - p * 2.0 + pv0) / (dv * dv);
                    let k = |d1: V3, d2: V3| -> f64 {
                        let s2 = d1.norm2();
                        // skip degenerate parameter lines (poles): curvature is meaningless there
                        if s2 < 1e-300 || s2.sqrt() < 1e-3 * (su.max(sv)) {
                            return f64::INFINITY;
                        }
                        let kk = d1.cross(d2).norm() / (s2 * s2.sqrt());
                        if kk > 1e-300 {
                            1.0 / kk
                        } else {
                            f64::INFINITY
                        }
                    };
                    ru = ru.min(k(d1u, d2u));
                    rv = rv.min(k(d1v, d2v));
                }
            }
            // never ask for steps below the tolerance itself
            (step_for_radius(ru).max(tol), step_for_radius(rv).max(tol))
        }
    }
}

/// Tessellate one face. Returns a mesh in native coordinates, oriented per `flip`.
pub fn tessellate_face(
    face: &Face,
    flip: bool,
    edges: &HashMap<u64, Arc<EdgePoly>>,
    opt_tol: f64,
    opt_ang: f64,
    max_v: usize,
) -> Result<Mesh, String> {
    let s = match &face.surface {
        Some(s) => s.as_ref(),
        None => return Err("face has no surface".into()),
    };
    let mut loops = face_loops(face, edges);
    // characteristic scale of the face for singularity tests
    let mut bb = Aabb::EMPTY;
    for (pts, _, _) in &loops {
        for p in pts {
            bb.add(p.p);
        }
    }
    let ctx = FaceCtx {
        s,
        tol: opt_tol,
        ang: opt_ang,
        scale: bb.diag().max(opt_tol),
        pu: s.period_u(),
        pv: s.period_v(),
        same_sense: face.same_sense,
        debug: std::env::var("STEPWRIGHT_DEBUG_FACE")
            .ok()
            .and_then(|v| v.parse::<u64>().ok())
            == Some(face.id),
    };
    let uv_loops: Vec<&Vec<(Curve, f64, f64)>> = face
        .loops
        .iter()
        .filter_map(|l| {
            if let Bound::Uv(v) = &l.bound {
                Some(v)
            } else {
                None
            }
        })
        .collect();
    let rings: Vec<Vec<(V2, V3)>> = if !uv_loops.is_empty() {
        // parameter-space trimming loops: sample through the surface, no inversion needed
        let sa = Arc::new(s.clone());
        let mut rings = vec![];
        for segs in uv_loops {
            let mut ring: Vec<(V2, V3)> = vec![];
            for (c2, t0, t1) in segs.iter() {
                let on = Curve::OnSurface {
                    s: sa.clone(),
                    c: Box::new(c2.clone()),
                };
                let ts = sample_params(&on, *t0, *t1, opt_tol, opt_ang);
                for (k, &t) in ts.iter().enumerate() {
                    if k == 0 && !ring.is_empty() {
                        continue;
                    }
                    let q = c2.eval(t);
                    let uv = v2(q.x, q.y);
                    ring.push((uv, s.eval(uv.u, uv.v)));
                }
            }
            if ring.len() > 1 && ring.first().unwrap().0.dist(ring.last().unwrap().0) < 1e-12 {
                ring.pop();
            }
            if ring.len() >= 3 {
                rings.push(ring);
            }
        }
        // points of a degenerate (pole) row map to one 3D point: share it exactly
        for r in rings.iter_mut() {
            let n = r.len();
            for i in 0..n {
                let j = (i + 1) % n;
                if r[i].1.dist(r[j].1) < 1e-9 * ctx.scale {
                    r[j].1 = r[i].1;
                }
            }
        }
        rings
    } else if loops.is_empty() {
        // unbounded face (e.g. full sphere with a vertex loop): the whole domain
        let (u0, u1, v0, v1) = s.domain();
        let (u0, u1) = if u0.is_finite() {
            (u0, u1)
        } else {
            (0.0, ctx.pu.unwrap_or(1.0))
        };
        let (v0, v1) = if v0.is_finite() {
            (v0, v1)
        } else {
            (0.0, ctx.pv.unwrap_or(1.0))
        };
        let n = 32;
        let pu = ctx.pu.is_some();
        let pv = ctx.pv.is_some();
        // rows/columns: share 3D points across periodic seams and collapse degenerate rows
        let row = |v: f64| -> Vec<V3> {
            let pts: Vec<V3> = (0..=n)
                .map(|k| s.eval(u0 + (u1 - u0) * k as f64 / n as f64, v))
                .collect();
            let spread = pts.iter().map(|p| p.dist(pts[0])).fold(0.0, f64::max);
            if spread < 1e-9 * ctx.scale.max(1e-9) {
                vec![pts[0]; n + 1]
            } else {
                pts
            }
        };
        let bottom = row(v0);
        let top = if pv { bottom.clone() } else { row(v1) };
        let left: Vec<V3> = (0..=n)
            .map(|k| {
                if k == 0 {
                    bottom[0]
                } else if k == n {
                    top[0]
                } else {
                    s.eval(u0, v0 + (v1 - v0) * k as f64 / n as f64)
                }
            })
            .collect();
        let right: Vec<V3> = if pu {
            left.clone()
        } else {
            (0..=n)
                .map(|k| {
                    if k == 0 {
                        bottom[n]
                    } else if k == n {
                        top[n]
                    } else {
                        s.eval(u1, v0 + (v1 - v0) * k as f64 / n as f64)
                    }
                })
                .collect()
        };
        let mut bottom = bottom;
        let mut top = top;
        if pu {
            bottom[n] = bottom[0];
            top[n] = top[0];
        }
        let mut r = vec![];
        for k in 0..n {
            r.push((v2(u0 + (u1 - u0) * k as f64 / n as f64, v0), bottom[k]));
        }
        for k in 0..n {
            r.push((v2(u1, v0 + (v1 - v0) * k as f64 / n as f64), right[k]));
        }
        for k in 0..n {
            r.push((v2(u1 - (u1 - u0) * k as f64 / n as f64, v1), top[n - k]));
        }
        for k in 0..n {
            r.push((v2(u0, v1 - (v1 - v0) * k as f64 / n as f64), left[n - k]));
        }
        vec![r]
    } else {
        let vpts: Vec<V3> = face
            .loops
            .iter()
            .filter_map(|l| {
                if let Bound::Vertex(p) = &l.bound {
                    Some(*p)
                } else {
                    None
                }
            })
            .collect();
        let r = param_loops(&ctx, &mut loops, &vpts);
        if std::env::var("STEPWRIGHT_DEBUG_FACE")
            .ok()
            .and_then(|v| v.parse::<u64>().ok())
            == Some(face.id)
        {
            eprintln!(
                "face #{} surface {} same_sense {} pu {:?} pv {:?}",
                face.id,
                s.kind(),
                face.same_sense,
                ctx.pu,
                ctx.pv
            );
            for (k, (pts, seq, outer)) in loops.iter().enumerate() {
                eprintln!(" loop {k} outer {outer} edges {:?}", seq);
                for p in pts.iter() {
                    let res = s.eval(p.uv.u, p.uv.v).dist(p.p);
                    eprintln!(
                        "   e{} uv ({:.5},{:.5}) pole {} p ({:.4},{:.4},{:.4}) res {:.2e}",
                        p.edge, p.uv.u, p.uv.v, p.pole, p.p.x, p.p.y, p.p.z, res
                    );
                }
            }
            if let Ok(rr) = &r {
                for (k, ring) in rr.iter().enumerate() {
                    eprintln!(" ring {k}: {} pts", ring.len());
                    for x in ring.iter() {
                        eprintln!("   ({:.5},{:.5})", x.0.u, x.0.v);
                    }
                }
            }
        }
        r?
    };
    triangulate_rings(&ctx, &rings, face.color, flip, max_v)
}

fn triangulate_rings(
    ctx: &FaceCtx,
    rings: &[Vec<(V2, V3)>],
    color: Option<[f32; 4]>,
    flip: bool,
    max_v: usize,
) -> Result<Mesh, String> {
    let s = ctx.s;
    let mut lo = v2(f64::INFINITY, f64::INFINITY);
    let mut hi = v2(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for r in rings {
        for x in r {
            lo.u = lo.u.min(x.0.u);
            lo.v = lo.v.min(x.0.v);
            hi.u = hi.u.max(x.0.u);
            hi.v = hi.v.max(x.0.v);
        }
    }
    if !(lo.u.is_finite() && lo.v.is_finite() && hi.u.is_finite() && hi.v.is_finite()) {
        return Err("non-finite parameters".into());
    }
    // Affine metric so that Delaunay in (x, y) approximates 3D: x = l11 u + l21 v, y = l22 v
    // with L L^T = the averaged first fundamental form [[E, F], [F, G]] (handles scale and shear).
    let (mut e_, mut f_, mut g_) = (0.0, 0.0, 0.0);
    let (mut su, mut sv) = (0.0, 0.0);
    let mut cnt = 0.0;
    for i in 0..5 {
        for j in 0..5 {
            let u = lo.u + (hi.u - lo.u) * (i as f64 + 0.5) / 5.0;
            let v = lo.v + (hi.v - lo.v) * (j as f64 + 0.5) / 5.0;
            let (_, a, b) = s.eval_d1(u, v);
            e_ += a.norm2();
            f_ += a.dot(b);
            g_ += b.norm2();
            su += a.norm();
            sv += b.norm();
            cnt += 1.0;
        }
    }
    su = (su / cnt).max(1e-12);
    sv = (sv / cnt).max(1e-12);
    if !su.is_finite() || !sv.is_finite() {
        return Err("bad surface derivatives".into());
    }
    let (e_, f_, g_) = (e_ / cnt, f_ / cnt, g_ / cnt);
    let mut l11 = e_.sqrt().max(1e-12);
    let mut l21 = f_ / l11;
    let mut l22 = (g_ - l21 * l21).max(0.0).sqrt();
    // fall back to plain scaling when the shear is negligible or the metric degenerate
    if l22.is_nan() || l22 <= 1e-6 * sv || (l21.abs() < 0.05 * sv) {
        l11 = su;
        l21 = 0.0;
        l22 = sv;
    }
    // spade rejects |x| < 2^-142; flush such values (they are numerical zeros)
    let flush = |x: f64| if x.abs() < 1e-30 { 0.0 } else { x };
    let to_xy = |uv: V2| Point2::new(flush(l11 * uv.u + l21 * uv.v), flush(l22 * uv.v));
    let to_uv = |p: Point2<f64>| {
        let v = p.y / l22;
        v2((p.x - l21 * v) / l11, v)
    };

    // subdivide ring segments that collapse to a single 3D point (pole lines) and build the
    // segment index
    let mut rings2: Vec<Vec<(V2, V3)>> = Vec::with_capacity(rings.len());
    for r in rings {
        let n = r.len();
        if n < 2 {
            continue;
        }
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = r[i];
            let b = r[(i + 1) % n];
            out.push(a);
            if a.1 == b.1 && a.0 != b.0 {
                let len = to_xy(a.0).sub_len(to_xy(b.0));
                let k = ((len / (ctx.tol * 50.0).max(1e-12)).ceil() as usize).clamp(1, 24);
                for j in 1..k {
                    let t = j as f64 / k as f64;
                    out.push((
                        v2(a.0.u + (b.0.u - a.0.u) * t, a.0.v + (b.0.v - a.0.v) * t),
                        a.1,
                    ));
                }
            }
        }
        rings2.push(out);
    }
    let mut segs = Vec::new();
    for r in &rings2 {
        let n = r.len();
        for i in 0..n {
            let a = to_xy(r[i].0);
            let b = to_xy(r[(i + 1) % n].0);
            if a != b {
                segs.push((a, b));
            }
        }
    }
    if segs.is_empty() {
        return Err("empty boundary".into());
    }
    let index = SegIndex::new(segs);

    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> =
        ConstrainedDelaunayTriangulation::new();
    let mut p3: Vec<V3> = Vec::new();
    let mut uvs: Vec<V2> = Vec::new();
    let mut is_boundary: Vec<bool> = Vec::new();
    let insert = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>,
                  p3: &mut Vec<V3>,
                  uvs: &mut Vec<V2>,
                  isb: &mut Vec<bool>,
                  xy: Point2<f64>,
                  q: V3,
                  b: bool|
     -> Option<FixedVertexHandle> {
        let h = cdt.insert(xy).ok()?;
        let i = h.index();
        if i >= p3.len() {
            p3.resize(i + 1, q);
            uvs.resize(i + 1, v2(0.0, 0.0));
            isb.resize(i + 1, false);
            p3[i] = q;
            uvs[i] = to_uv(xy);
            isb[i] = b;
        }
        Some(h)
    };
    let mut ring_handles: Vec<Vec<FixedVertexHandle>> = Vec::new();
    for r in &rings2 {
        let mut hs = Vec::with_capacity(r.len());
        for x in r {
            let xy = to_xy(x.0);
            if !(xy.x.is_finite() && xy.y.is_finite()) {
                return Err("non-finite uv".into());
            }
            match insert(&mut cdt, &mut p3, &mut uvs, &mut is_boundary, xy, x.1, true) {
                Some(h) => hs.push(h),
                None => return Err(format!("boundary point rejected by triangulator: {xy:?}")),
            }
        }
        ring_handles.push(hs);
    }
    let mut failed_constraints = 0usize;
    for hs in &ring_handles {
        let n = hs.len();
        for i in 0..n {
            let (a, b) = (hs[i], hs[(i + 1) % n]);
            if a == b {
                continue;
            }
            if cdt.try_add_constraint(a, b).is_empty() && !cdt.exists_constraint(a, b) {
                failed_constraints += 1;
            }
        }
    }

    // interior grid
    let (step_u, step_v) = surface_steps(ctx, lo, hi, su, sv);
    // grid over the bounding box of the rings in (x, y)
    let mut xlo = f64::INFINITY;
    let mut xhi = f64::NEG_INFINITY;
    let mut ylo = f64::INFINITY;
    let mut yhi = f64::NEG_INFINITY;
    for r in &rings2 {
        for x in r {
            let q = to_xy(x.0);
            xlo = xlo.min(q.x);
            xhi = xhi.max(q.x);
            ylo = ylo.min(q.y);
            yhi = yhi.max(q.y);
        }
    }
    let w = xhi - xlo;
    let h = yhi - ylo;
    let mut nu = if step_u.is_finite() {
        (w / step_u).ceil() as usize
    } else {
        1
    };
    let mut nv = if step_v.is_finite() {
        (h / step_v).ceil() as usize
    } else {
        1
    };
    let cap = (max_v / 2).max(16);
    while nu * nv > cap {
        nu = (nu * 3 / 4).max(1);
        nv = (nv * 3 / 4).max(1);
    }
    let min_step = (w / nu as f64).min(h / nv as f64).max(1e-300);
    if ctx.debug {
        eprintln!("grid: steps ({step_u}, {step_v}) w {w} h {h} nu {nu} nv {nv} su {su} sv {sv}");
    }
    if nu > 1 || nv > 1 {
        let gx: Vec<f64> = if nu > 1 {
            (1..nu).map(|i| xlo + w * i as f64 / nu as f64).collect()
        } else {
            vec![]
        };
        let gy: Vec<f64> = if nv > 1 {
            (1..nv).map(|j| ylo + h * j as f64 / nv as f64).collect()
        } else {
            vec![]
        };
        // with steps only in one direction, put grid lines at the middle of the other
        let xs: Vec<f64> = if gx.is_empty() { vec![] } else { gx };
        let ys: Vec<f64> = if gy.is_empty() { vec![] } else { gy };
        if !xs.is_empty() && !ys.is_empty() {
            for &x in &xs {
                for &y in &ys {
                    if index.inside(x, y) && !index.near(x, y, 0.35 * min_step) {
                        let uv = to_uv(Point2::new(x, y));
                        insert(
                            &mut cdt,
                            &mut p3,
                            &mut uvs,
                            &mut is_boundary,
                            Point2::new(x, y),
                            s.eval(uv.u, uv.v),
                            false,
                        );
                    }
                }
            }
        }
    }

    // refinement: split triangles that deviate from the surface, at the worst of the centroid
    // and the midpoints of non-boundary edges (centroids alone never shorten long edges)
    let tol = ctx.tol;
    let mut passes = 0;
    loop {
        passes += 1;
        let mut adds: Vec<Point2<f64>> = Vec::new();
        let mut seen_edges: std::collections::HashSet<(usize, usize)> =
            std::collections::HashSet::new();
        let inside = if failed_constraints == 0 {
            classify_faces(&cdt)
        } else {
            vec![]
        };
        for f in cdt.inner_faces() {
            let vs = f.vertices();
            let ids = [
                vs[0].fix().index(),
                vs[1].fix().index(),
                vs[2].fix().index(),
            ];
            let pos = [vs[0].position(), vs[1].position(), vs[2].position()];
            let c = Point2::new(
                (pos[0].x + pos[1].x + pos[2].x) / 3.0,
                (pos[0].y + pos[1].y + pos[2].y) / 3.0,
            );
            let ins = if failed_constraints == 0 {
                inside[f.fix().index()]
            } else {
                index.inside(c.x, c.y)
            };
            if !ins {
                continue;
            }
            let (a, b, cc) = (p3[ids[0]], p3[ids[1]], p3[ids[2]]);
            let span = a.dist(b).max(b.dist(cc)).max(cc.dist(a));
            if span <= tol * 0.5 {
                continue;
            }
            // centroid
            let uv = to_uv(c);
            let q = s.eval(uv.u, uv.v);
            let mut best_dev = q.dist((a + b + cc) / 3.0);
            let mut best_pt = c;
            let mut best_edge: Option<(usize, usize)> = None;
            // edge midpoints (skip constraint edges: they are model edges or exact cuts)
            let edges = f.adjacent_edges();
            for e in edges.iter() {
                if cdt.is_constraint_edge(e.fix().as_undirected()) {
                    continue;
                }
                let (i0, i1) = (e.from().fix().index(), e.to().fix().index());
                let m = Point2::new(
                    0.5 * (e.from().position().x + e.to().position().x),
                    0.5 * (e.from().position().y + e.to().position().y),
                );
                let muv = to_uv(m);
                let dev = s.eval(muv.u, muv.v).dist((p3[i0] + p3[i1]) * 0.5);
                if dev > tol {
                    // split every deviating edge once per pass
                    let key = (i0.min(i1), i0.max(i1));
                    if seen_edges.insert(key) {
                        adds.push(m);
                    }
                }
                if dev > best_dev {
                    best_dev = dev;
                    best_pt = m;
                    best_edge = Some((i0.min(i1), i0.max(i1)));
                }
            }
            let mut bad = best_dev > tol;
            if !bad && ctx.ang < PI {
                // normal deviation check
                let n_t = (b - a).cross(cc - a);
                if n_t.norm2() > 1e-300 {
                    let n_s = s.normal(uv.u, uv.v);
                    let cosang = n_t.normalized().dot(n_s).abs();
                    if cosang < ctx.ang.cos() {
                        bad = true;
                        best_pt = c;
                        best_edge = None;
                    }
                }
            }
            if bad && best_edge.is_none() && !index.near(best_pt.x, best_pt.y, 1e-9 * (w + h)) {
                adds.push(best_pt);
            }
        }
        if ctx.debug {
            eprintln!(
                "refine pass {passes}: {} vertices, {} additions",
                p3.len(),
                adds.len()
            );
        }
        if adds.is_empty() || passes > 16 || p3.len() + adds.len() > max_v {
            break;
        }
        for c in adds {
            let uv = to_uv(c);
            insert(
                &mut cdt,
                &mut p3,
                &mut uvs,
                &mut is_boundary,
                c,
                s.eval(uv.u, uv.v),
                false,
            );
        }
    }

    if ctx.debug {
        let inside = if failed_constraints == 0 {
            classify_faces(&cdt)
        } else {
            vec![]
        };
        let mut worst = (0.0f64, Point2::new(0.0, 0.0), 0usize);
        for f in cdt.inner_faces() {
            if failed_constraints == 0 && !inside[f.fix().index()] {
                continue;
            }
            let vs = f.vertices();
            for e in f.adjacent_edges() {
                let m = Point2::new(
                    0.5 * (e.from().position().x + e.to().position().x),
                    0.5 * (e.from().position().y + e.to().position().y),
                );
                let muv = to_uv(m);
                let dev = s
                    .eval(muv.u, muv.v)
                    .dist((p3[e.from().fix().index()] + p3[e.to().fix().index()]) * 0.5);
                if dev > worst.0 {
                    worst = (
                        dev,
                        m,
                        if cdt.is_constraint_edge(e.fix().as_undirected()) {
                            1
                        } else {
                            0
                        },
                    );
                    eprintln!(
                        "  worse edge dev {dev:.4}: {:?} -> {:?}",
                        uvs[e.from().fix().index()],
                        uvs[e.to().fix().index()]
                    );
                }
            }
            let _ = vs;
        }
        eprintln!(
            "final worst edge-midpoint deviation {:.4} at uv {:?} constraint {}",
            worst.0,
            to_uv(worst.1),
            worst.2
        );
    }
    // emit
    let mut mesh = Mesh::default();
    let mut remap: Vec<u32> = vec![u32::MAX; p3.len()];
    let sign = if flip { -1.0 } else { 1.0 };
    let inside = if failed_constraints == 0 {
        classify_faces(&cdt)
    } else {
        vec![]
    };
    if ctx.debug {
        eprintln!("triangulate: {} vertices, {} inner faces, failed constraints {failed_constraints}, su {su} sv {sv} lo {lo:?} hi {hi:?}", cdt.num_vertices(), cdt.num_inner_faces());
        for (i, uv) in uvs.iter().enumerate() {
            if uv.u < lo.u - 1e-9 || uv.u > hi.u + 1e-9 || uv.v < lo.v - 1e-9 || uv.v > hi.v + 1e-9
            {
                eprintln!(
                    "  vertex {i} outside box: uv {uv:?} boundary {}",
                    is_boundary[i]
                );
            }
        }
    }
    for f in cdt.inner_faces() {
        let vs = f.vertices();
        let c = Point2::new(
            (vs[0].position().x + vs[1].position().x + vs[2].position().x) / 3.0,
            (vs[0].position().y + vs[1].position().y + vs[2].position().y) / 3.0,
        );
        let ins = if failed_constraints == 0 {
            inside[f.fix().index()]
        } else {
            index.inside(c.x, c.y)
        };
        if !ins {
            continue;
        }
        let ids = [
            vs[0].fix().index(),
            vs[1].fix().index(),
            vs[2].fix().index(),
        ];
        let (a, b, cc) = (p3[ids[0]], p3[ids[1]], p3[ids[2]]);
        if a == b || b == cc || a == cc {
            continue;
        }
        let mut tri = [0u32; 3];
        for k in 0..3 {
            let i = ids[k];
            if remap[i] == u32::MAX {
                remap[i] = mesh.positions.len() as u32;
                mesh.positions.push(p3[i]);
                let uv = uvs[i];
                mesh.normals.push(s.normal(uv.u, uv.v) * sign);
            }
            tri[k] = remap[i];
        }
        if flip {
            tri.swap(1, 2);
        }
        mesh.indices.push(tri);
    }
    if failed_constraints > 0 && mesh.indices.is_empty() {
        return Err(format!("{failed_constraints} boundary constraints failed"));
    }
    mesh.groups.push((0, mesh.indices.len() as u32, color));
    Ok(mesh)
}

/// Classify inner faces of the CDT as inside/outside the trimmed domain by flood fill: the
/// parity flips each time a constraint (boundary) edge is crossed. Indexed by face index.
fn classify_faces(cdt: &ConstrainedDelaunayTriangulation<Point2<f64>>) -> Vec<bool> {
    let n = cdt.num_all_faces();
    let mut state: Vec<i8> = vec![-1; n];
    let mut queue: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    for face in cdt.inner_faces() {
        for e in face.adjacent_edges() {
            if e.rev().face().is_outer() {
                let fi = face.fix().index();
                if state[fi] == -1 {
                    state[fi] = if cdt.is_constraint_edge(e.fix().as_undirected()) {
                        1
                    } else {
                        0
                    };
                    queue.push_back(fi);
                }
            }
        }
    }
    let handles: Vec<_> = cdt.inner_faces().map(|f| f.fix()).collect();
    let mut by_index: Vec<Option<spade::handles::FixedFaceHandle<spade::handles::InnerTag>>> =
        vec![None; n];
    for h in handles {
        by_index[h.index()] = Some(h);
    }
    while let Some(fi) = queue.pop_front() {
        let s = state[fi];
        let f = cdt.face(by_index[fi].unwrap());
        for e in f.adjacent_edges() {
            if let Some(g) = e.rev().face().as_inner() {
                let gi = g.fix().index();
                if state[gi] != -1 {
                    continue;
                }
                state[gi] = if cdt.is_constraint_edge(e.fix().as_undirected()) {
                    1 - s
                } else {
                    s
                };
                queue.push_back(gi);
            }
        }
    }
    state.into_iter().map(|x| x == 1).collect()
}

trait SubLen {
    fn sub_len(self, o: Self) -> f64;
}
impl SubLen for Point2<f64> {
    fn sub_len(self, o: Self) -> f64 {
        ((self.x - o.x).powi(2) + (self.y - o.y).powi(2)).sqrt()
    }
}

// ---------------------------------------------------------------------------- bodies

/// Tessellated body in native coordinates.
#[derive(Clone, Debug, Default)]
pub struct BodyMesh {
    pub mesh: Mesh,
    pub failed_faces: Vec<(u64, String)>,
}

/// Tessellate every body of the model. Returns one mesh per body (native units).
pub fn tessellate_model(model: &Model, opts: &TessOptions) -> (Vec<BodyMesh>, f64) {
    let scale = model_scale(model).max(1e-9);
    let tol = opts
        .linear
        .unwrap_or(opts.relative * scale)
        .max(scale * 1e-7);
    let ang = opts.angular;
    // 1. edges (shared)
    let ids: Vec<u64> = model.edges.keys().copied().collect();
    let polys: Vec<(u64, Arc<EdgePoly>)> = map_maybe_par(&ids, |&id| {
        (id, Arc::new(discretize_edge(&model.edges[&id], tol, ang)))
    });
    let edges: HashMap<u64, Arc<EdgePoly>> = polys.into_iter().collect();
    // 2. faces (each face once, even if shared by several bodies)
    let face_ids: Vec<usize> = (0..model.faces.len()).collect();
    let face_meshes: Vec<Result<Mesh, String>> = map_maybe_par(&face_ids, |&fi| {
        let f = &model.faces[fi];
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            tessellate_face(f, false, &edges, tol, ang, opts.max_face_vertices)
        }));
        match r {
            Ok(x) => x,
            Err(_) => Err("internal panic".into()),
        }
    });
    let mut out = Vec::with_capacity(model.bodies.len());
    for b in &model.bodies {
        let mut bm = BodyMesh::default();
        let mut parts: Vec<Mesh> = Vec::with_capacity(b.faces.len());
        for &(fi, ori) in &b.faces {
            match &face_meshes[fi] {
                Ok(m) => {
                    let mut m2 = m.clone();
                    if ori != model.faces[fi].same_sense {
                        flip_mesh(&mut m2);
                    }
                    parts.push(m2);
                }
                Err(e) => bm.failed_faces.push((model.faces[fi].id, e.clone())),
            }
        }
        if let Some((pos, tris)) = model.pretessellated.get(&out.len()) {
            // already triangulated: flat normals, vertices split per triangle
            let mut m = Mesh::default();
            for t in tris {
                let (a, b, c) = (pos[t[0] as usize], pos[t[1] as usize], pos[t[2] as usize]);
                let n = (b - a).cross(c - a).normalized();
                let k = m.positions.len() as u32;
                m.positions.extend([a, b, c]);
                m.normals.extend([n, n, n]);
                m.indices.push([k, k + 1, k + 2]);
            }
            m.groups.push((0, m.indices.len() as u32, b.color));
            parts.push(m);
        }
        if b.kind == BodyKind::Solid {
            orient_solid(&mut parts);
        }
        for m in &parts {
            bm.mesh.append(m);
        }
        out.push(bm);
    }
    (out, tol)
}

/// Make the faces of a solid consistently oriented (each shared edge used in opposite
/// directions by its two faces) and outward (positive volume). File orientation flags are not
/// always reliable; the topology and the enclosed volume are.
fn orient_solid(parts: &mut [Mesh]) {
    let key = |p: V3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    // boundary edges of each face mesh (used once inside the face)
    let mut users: HashMap<([u64; 3], [u64; 3]), Vec<(usize, bool)>> = HashMap::new();
    for (fi, m) in parts.iter().enumerate() {
        let mut cnt: HashMap<([u64; 3], [u64; 3]), (i32, bool)> = HashMap::new();
        for t in &m.indices {
            for k in 0..3 {
                let a = key(m.positions[t[k] as usize]);
                let b = key(m.positions[t[(k + 1) % 3] as usize]);
                if a == b {
                    continue;
                }
                let (lo, hi, fwd) = if a < b { (a, b, true) } else { (b, a, false) };
                let e = cnt.entry((lo, hi)).or_insert((0, fwd));
                e.0 += 1;
                e.1 = fwd;
            }
        }
        for (k, (c, fwd)) in cnt {
            if c == 1 {
                users.entry(k).or_default().push((fi, fwd));
            }
        }
    }
    let n = parts.len();
    let mut adj: Vec<Vec<(usize, bool)>> = vec![vec![]; n]; // (other face, same direction?)
    for us in users.values() {
        if us.len() == 2 && us[0].0 != us[1].0 {
            let same = us[0].1 == us[1].1;
            adj[us[0].0].push((us[1].0, same));
            adj[us[1].0].push((us[0].0, same));
        }
    }
    let mut orient = vec![0i8; n];
    for seed in 0..n {
        if orient[seed] != 0 {
            continue;
        }
        // within each component, keep the orientation of the majority of faces
        let mut comp = vec![seed];
        orient[seed] = 1;
        let mut q = std::collections::VecDeque::from([seed]);
        while let Some(f) = q.pop_front() {
            for &(g, same) in &adj[f] {
                if orient[g] == 0 {
                    orient[g] = if same { -orient[f] } else { orient[f] };
                    comp.push(g);
                    q.push_back(g);
                }
            }
        }
        let flips = comp.iter().filter(|&&f| orient[f] < 0).count();
        if flips * 2 > comp.len() {
            for &f in &comp {
                orient[f] = -orient[f];
            }
        }
    }
    for (f, m) in parts.iter_mut().enumerate() {
        if orient[f] < 0 {
            flip_mesh(m);
        }
    }
    // outward: positive enclosed volume
    let mut vol = 0.0;
    for m in parts.iter() {
        for t in &m.indices {
            let (a, b, c) = (
                m.positions[t[0] as usize],
                m.positions[t[1] as usize],
                m.positions[t[2] as usize],
            );
            vol += a.dot(b.cross(c));
        }
    }
    if vol < 0.0 {
        for m in parts.iter_mut() {
            flip_mesh(m);
        }
    }
}

fn flip_mesh(m: &mut Mesh) {
    for t in m.indices.iter_mut() {
        t.swap(1, 2);
    }
    for n in m.normals.iter_mut() {
        *n = -*n;
    }
}

#[cfg(feature = "parallel")]
fn map_maybe_par<T: Sync, R: Send>(v: &[T], f: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
    use rayon::prelude::*;
    v.par_iter().map(f).collect()
}
#[cfg(not(feature = "parallel"))]
fn map_maybe_par<T: Sync, R: Send>(v: &[T], f: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
    v.iter().map(f).collect()
}
