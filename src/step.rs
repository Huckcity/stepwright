//! STEP AP203 / AP214 / AP242 schema mapping: entities -> geometry, topology, assembly, units,
//! colours.

use crate::geom::{Curve, Surface};
use crate::math::*;
use crate::model::*;
use crate::nurbs::{expand_knots, BCurve, BSurf};
use crate::p21::{Entity, Record, StepFile, Value};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

pub struct Decoder<'a> {
    f: &'a StepFile,
    curves: HashMap<u64, Option<Curve>>,
    surfaces: HashMap<u64, Option<Arc<Surface>>>,
    pub warnings: Vec<String>,
    unsupported: HashMap<String, usize>,
    /// radians per file plane-angle unit
    angle_unit: f64,
}

fn rec_of<'e>(f: &StepFile, e: &'e Entity, name: &str) -> Option<&'e Record> {
    match e {
        Entity::Simple(r) => {
            if f.type_name(r.ty) == name {
                Some(r)
            } else {
                None
            }
        }
        Entity::Complex(rs) => rs.iter().find(|r| f.type_name(r.ty) == name),
    }
}

fn has_type(f: &StepFile, e: &Entity, name: &str) -> bool {
    rec_of(f, e, name).is_some()
}

impl<'a> Decoder<'a> {
    pub fn new(f: &'a StepFile) -> Self {
        let mut d = Decoder {
            f,
            curves: HashMap::new(),
            surfaces: HashMap::new(),
            warnings: vec![],
            unsupported: HashMap::new(),
            angle_unit: 1.0,
        };
        d.angle_unit = d.detect_angle_unit();
        d
    }

    fn ent(&self, id: u64) -> Option<&'a Entity> {
        self.f.get(id)
    }
    fn tname(&self, id: u64) -> &'a str {
        match self.f.get(id) {
            Some(e) => self.f.entity_type(e),
            None => "",
        }
    }
    /// Arguments of a simple entity (or the named record of a complex one).
    fn args(&self, id: u64) -> Option<&'a [Value]> {
        match self.f.get(id)? {
            Entity::Simple(r) => Some(&r.args),
            Entity::Complex(_) => None,
        }
    }
    fn note_unsupported(&mut self, what: &str) {
        *self.unsupported.entry(what.to_string()).or_insert(0) += 1;
    }

    fn detect_angle_unit(&self) -> f64 {
        // The plane-angle unit assigned by the geometric representation contexts (the ones that
        // carry GLOBAL_UNIT_ASSIGNED_CONTEXT); other angle units in the file (e.g. for PMI) don't
        // apply to geometry. Majority vote over contexts.
        let mut votes: HashMap<u64, usize> = HashMap::new();
        for (_, e) in self.f.iter() {
            let Entity::Complex(_) = e else { continue };
            if !has_type(self.f, e, "GEOMETRIC_REPRESENTATION_CONTEXT") {
                continue;
            }
            let Some(g) = rec_of(self.f, e, "GLOBAL_UNIT_ASSIGNED_CONTEXT") else {
                continue;
            };
            for u in g.args.first().and_then(|v| v.as_list()).unwrap_or(&[]) {
                let Some(uid) = u.as_ref() else { continue };
                if let Some(ue) = self.ent(uid) {
                    if has_type(self.f, ue, "PLANE_ANGLE_UNIT") {
                        *votes.entry(uid).or_insert(0) += 1;
                    }
                }
            }
        }
        let Some((&uid, _)) = votes
            .iter()
            .max_by_key(|(id, n)| (**n, std::cmp::Reverse(**id)))
        else {
            return 1.0;
        };
        let Some(ue) = self.ent(uid) else { return 1.0 };
        if let Some(cb) = rec_of(self.f, ue, "CONVERSION_BASED_UNIT") {
            if let Some(mwu) = cb.args.get(1).and_then(|v| v.as_ref()) {
                if let Some(x) = self
                    .args(mwu)
                    .and_then(|a| a.first())
                    .and_then(|v| v.as_f64())
                {
                    if x > 0.0 && x < 1.0 {
                        return x;
                    }
                }
            }
            return PI / 180.0;
        }
        1.0
    }

    // ---------------------------------------------------------------- primitives

    pub fn point(&self, id: u64) -> Option<V3> {
        let e = self.ent(id)?;
        let r = match e {
            Entity::Simple(r) => r,
            Entity::Complex(rs) => rs
                .iter()
                .find(|r| self.f.type_name(r.ty) == "CARTESIAN_POINT")?,
        };
        let name = self.f.type_name(r.ty);
        if name == "CARTESIAN_POINT" {
            let c = r.args.get(1)?.as_list()?;
            let x = c.first().and_then(|v| v.as_f64()).unwrap_or(0.0);
            let y = c.get(1).and_then(|v| v.as_f64()).unwrap_or(0.0);
            let z = c.get(2).and_then(|v| v.as_f64()).unwrap_or(0.0);
            return Some(v3(x, y, z));
        }
        if name == "VERTEX_POINT" {
            return self.point(r.args.get(1)?.as_ref()?);
        }
        None
    }
    fn direction(&self, id: u64) -> Option<V3> {
        let a = self.args(id)?;
        let c = a.get(1)?.as_list()?;
        let x = c.first().and_then(|v| v.as_f64()).unwrap_or(0.0);
        let y = c.get(1).and_then(|v| v.as_f64()).unwrap_or(0.0);
        let z = c.get(2).and_then(|v| v.as_f64()).unwrap_or(0.0);
        Some(v3(x, y, z))
    }
    fn vector(&self, id: u64) -> Option<V3> {
        match self.tname(id) {
            "VECTOR" => {
                let a = self.args(id)?;
                let d = self.direction(a.get(1)?.as_ref()?)?.normalized();
                let m = a.get(2)?.as_f64().unwrap_or(1.0);
                Some(d * m)
            }
            "DIRECTION" => self.direction(id),
            _ => None,
        }
    }
    /// AXIS2_PLACEMENT_3D / AXIS2_PLACEMENT_2D / AXIS1_PLACEMENT as a frame.
    pub fn frame(&self, id: u64) -> Option<Frame> {
        let t = self.tname(id);
        let a = self.args(id)?;
        let o = self.point(a.get(1)?.as_ref()?)?;
        match t {
            "AXIS2_PLACEMENT_3D" => {
                let z = a
                    .get(2)
                    .and_then(|v| v.as_ref())
                    .and_then(|r| self.direction(r));
                let x = a
                    .get(3)
                    .and_then(|v| v.as_ref())
                    .and_then(|r| self.direction(r));
                Some(Frame::new(o, z, x))
            }
            "AXIS2_PLACEMENT_2D" => {
                let x = a
                    .get(2)
                    .and_then(|v| v.as_ref())
                    .and_then(|r| self.direction(r));
                Some(Frame::new(o, Some(V3::Z), x))
            }
            "AXIS1_PLACEMENT" => {
                let z = a
                    .get(2)
                    .and_then(|v| v.as_ref())
                    .and_then(|r| self.direction(r));
                Some(Frame::new(o, z, None))
            }
            _ => None,
        }
    }
    /// CARTESIAN_TRANSFORMATION_OPERATOR_3D as an affine map.
    fn cto(&self, id: u64) -> Option<Xform> {
        let e = self.ent(id)?;
        let r = rec_of(self.f, e, "CARTESIAN_TRANSFORMATION_OPERATOR_3D")
            .or_else(|| rec_of(self.f, e, "CARTESIAN_TRANSFORMATION_OPERATOR"))?;
        // simple form: (name, description, axis1, axis2, local_origin, scale, axis3)
        let a = &r.args;
        let get_dir = |k: usize| {
            a.get(k)
                .and_then(|v| v.as_ref())
                .and_then(|r| self.direction(r))
        };
        let o = a
            .get(4)
            .and_then(|v| v.as_ref())
            .and_then(|r| self.point(r))
            .unwrap_or(V3::ZERO);
        let s = a.get(5).and_then(|v| v.as_f64()).unwrap_or(1.0);
        let z = get_dir(6);
        let x = get_dir(2);
        let fr = Frame::new(o, z, x);
        Some(fr.as_xform().then_after(&Xform::scale(s)))
    }

    // ---------------------------------------------------------------- curves

    pub fn curve(&mut self, id: u64) -> Option<Curve> {
        if let Some(c) = self.curves.get(&id) {
            return c.clone();
        }
        let c = self.curve_uncached(id, 0);
        self.curves.insert(id, c.clone());
        c
    }

    fn curve_uncached(&mut self, id: u64, depth: usize) -> Option<Curve> {
        if depth > 16 {
            return None;
        }
        let e = self.ent(id)?;
        if let Entity::Complex(_) = e {
            if has_type(self.f, e, "B_SPLINE_CURVE") {
                return self.bspline_curve(id);
            }
            self.note_unsupported("complex curve");
            return None;
        }
        let t = self.tname(id);
        let a = self.args(id)?;
        let rf = |k: usize| a.get(k).and_then(|v| v.as_ref());
        match t {
            "LINE" => {
                let p = self.point(rf(1)?)?;
                let d = self.vector(rf(2)?)?;
                Some(Curve::Line { p, d })
            }
            "CIRCLE" => {
                let f = self.frame(rf(1)?)?;
                let r = a.get(2)?.as_f64()?;
                Some(Curve::Circle { f, r })
            }
            "ELLIPSE" => {
                let f = self.frame(rf(1)?)?;
                Some(Curve::Ellipse {
                    f,
                    a: a.get(2)?.as_f64()?,
                    b: a.get(3)?.as_f64()?,
                })
            }
            "HYPERBOLA" => {
                let f = self.frame(rf(1)?)?;
                Some(Curve::Hyperbola {
                    f,
                    a: a.get(2)?.as_f64()?,
                    b: a.get(3)?.as_f64()?,
                })
            }
            "PARABOLA" => {
                let f = self.frame(rf(1)?)?;
                Some(Curve::Parabola {
                    f,
                    focal: a.get(2)?.as_f64()?,
                })
            }
            "B_SPLINE_CURVE_WITH_KNOTS"
            | "BEZIER_CURVE"
            | "UNIFORM_CURVE"
            | "QUASI_UNIFORM_CURVE" => self.bspline_curve(id),
            "POLYLINE" => {
                let pts: Vec<V3> = a
                    .get(1)?
                    .as_list()?
                    .iter()
                    .filter_map(|v| v.as_ref())
                    .filter_map(|r| self.point(r))
                    .collect();
                if pts.len() < 2 {
                    return None;
                }
                Some(Curve::Polyline(Arc::new(pts)))
            }
            "TRIMMED_CURVE" => self.curve_uncached(rf(1)?, depth + 1),
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" | "BOUNDED_SURFACE_CURVE" => {
                if let Some(c) = rf(1).and_then(|r| self.curve_uncached(r, depth + 1)) {
                    return Some(c);
                }
                // fall back to the first pcurve
                for g in a.get(2)?.as_list()? {
                    if let Some(r) = g.as_ref() {
                        if let Some(c) = self.curve_uncached(r, depth + 1) {
                            return Some(c);
                        }
                    }
                }
                None
            }
            "PCURVE" => {
                let s = self.surface(rf(1)?)?;
                let dr = self.args(rf(2)?)?;
                let item = dr.get(1)?.as_list()?.first()?.as_ref()?;
                let c2 = self.curve_uncached(item, depth + 1)?;
                Some(Curve::OnSurface { s, c: Box::new(c2) })
            }
            "COMPOSITE_CURVE" | "COMPOSITE_CURVE_ON_SURFACE" => {
                let mut segs = Vec::new();
                for s in a.get(1)?.as_list()? {
                    let sid = s.as_ref()?;
                    let sa = self.args(sid)?;
                    let same = sa.get(1).and_then(|v| v.as_bool()).unwrap_or(true);
                    let pc = sa.get(2)?.as_ref()?;
                    let (c, t0, t1) = self.trimmed(pc, depth + 1)?;
                    segs.push(if same { (c, t0, t1) } else { (c, t1, t0) });
                }
                if segs.is_empty() {
                    return None;
                }
                Some(Curve::Composite(Arc::new(segs)))
            }
            "OFFSET_CURVE_3D" => {
                let basis = self.curve_uncached(rf(1)?, depth + 1)?;
                let dist = a.get(2)?.as_f64()?;
                let refdir = self.direction(rf(4)?)?;
                Some(Curve::Offset3d {
                    basis: Box::new(basis),
                    dist,
                    refdir,
                })
            }
            other => {
                self.note_unsupported(other);
                None
            }
        }
    }

    /// A curve with an explicit parameter range (for composite segments).
    fn trimmed(&mut self, id: u64, depth: usize) -> Option<(Curve, f64, f64)> {
        if self.tname(id) == "TRIMMED_CURVE" {
            let a = self.args(id)?;
            let basis = self.curve_uncached(a.get(1)?.as_ref()?, depth + 1)?;
            let sense = a.get(4).and_then(|v| v.as_bool()).unwrap_or(true);
            let trim = |v: &Value, d: &mut Self| -> Option<f64> {
                let l = v.as_list()?;
                // prefer parameter values; else invert the point
                for x in l {
                    if let Value::Typed(_, inner) = x {
                        if let Some(t) = inner.first().and_then(|v| v.as_f64()) {
                            return Some(t);
                        }
                    }
                    if let Some(t) = x.as_f64() {
                        return Some(t);
                    }
                }
                for x in l {
                    if let Some(r) = x.as_ref() {
                        let p = d.point(r)?;
                        return Some(basis.invert(p, None));
                    }
                }
                None
            };
            let mut t0 = trim(a.get(2)?, self)?;
            let mut t1 = trim(a.get(3)?, self)?;
            if matches!(basis, Curve::Circle { .. } | Curve::Ellipse { .. }) {
                t0 *= self.angle_unit;
                t1 *= self.angle_unit;
                if sense && t1 < t0 {
                    t1 += TAU;
                }
                if !sense && t1 > t0 {
                    t1 -= TAU;
                }
            }
            return Some((basis, t0, t1));
        }
        let c = self.curve_uncached(id, depth + 1)?;
        let (a, b) = c.range();
        if !a.is_finite() {
            return None;
        }
        Some((c, a, b))
    }

    fn bspline_curve(&mut self, id: u64) -> Option<Curve> {
        let e = self.ent(id)?;
        // gather (degree, ctrl, mults, knots, weights, kind) from simple or complex form
        let (deg, ctrl_v, mults, knots, weights, kind): (
            i64,
            &Value,
            Option<&Value>,
            Option<&Value>,
            Option<&Value>,
            &str,
        );
        match e {
            Entity::Simple(r) => {
                let a = &r.args;
                kind = self.f.type_name(r.ty);
                deg = a.get(1)?.as_i64()?;
                ctrl_v = a.get(2)?;
                if kind == "B_SPLINE_CURVE_WITH_KNOTS" {
                    mults = a.get(6);
                    knots = a.get(7);
                } else {
                    mults = None;
                    knots = None;
                }
                weights = None;
            }
            Entity::Complex(_) => {
                let b = rec_of(self.f, e, "B_SPLINE_CURVE")?;
                deg = b.args.first()?.as_i64()?;
                ctrl_v = b.args.get(1)?;
                if let Some(k) = rec_of(self.f, e, "B_SPLINE_CURVE_WITH_KNOTS") {
                    mults = k.args.first();
                    knots = k.args.get(1);
                    kind = "B_SPLINE_CURVE_WITH_KNOTS";
                } else if rec_of(self.f, e, "BEZIER_CURVE").is_some() {
                    mults = None;
                    knots = None;
                    kind = "BEZIER_CURVE";
                } else if rec_of(self.f, e, "QUASI_UNIFORM_CURVE").is_some() {
                    mults = None;
                    knots = None;
                    kind = "QUASI_UNIFORM_CURVE";
                } else {
                    mults = None;
                    knots = None;
                    kind = "UNIFORM_CURVE";
                }
                weights = rec_of(self.f, e, "RATIONAL_B_SPLINE_CURVE").and_then(|r| r.args.first());
            }
        }
        let ctrl: Vec<V3> = ctrl_v
            .as_list()?
            .iter()
            .filter_map(|v| v.as_ref())
            .filter_map(|r| self.point(r))
            .collect();
        let p = deg.max(1) as usize;
        let n = ctrl.len();
        let kv = match (mults, knots) {
            (Some(m), Some(k)) => {
                let m: Vec<i64> = m.as_list()?.iter().filter_map(|v| v.as_i64()).collect();
                let k: Vec<f64> = k.as_list()?.iter().filter_map(|v| v.as_f64()).collect();
                expand_knots(&m, &k)
            }
            _ => implied_knots(kind, n, p),
        };
        let w: Option<Vec<f64>> = weights
            .and_then(|w| w.as_list())
            .map(|l| l.iter().filter_map(|v| v.as_f64()).collect());
        BCurve::new(p, ctrl, w, kv).map(|b| Curve::BSpline(Arc::new(b)))
    }

    // ---------------------------------------------------------------- surfaces

    pub fn surface(&mut self, id: u64) -> Option<Arc<Surface>> {
        if let Some(s) = self.surfaces.get(&id) {
            return s.clone();
        }
        let s = self.surface_uncached(id, 0).map(Arc::new);
        self.surfaces.insert(id, s.clone());
        s
    }

    fn surface_uncached(&mut self, id: u64, depth: usize) -> Option<Surface> {
        if depth > 8 {
            return None;
        }
        let e = self.ent(id)?;
        if let Entity::Complex(_) = e {
            if has_type(self.f, e, "B_SPLINE_SURFACE") {
                return self.bspline_surface(id);
            }
            self.note_unsupported("complex surface");
            return None;
        }
        let t = self.tname(id);
        let a = self.args(id)?;
        let rf = |k: usize| a.get(k).and_then(|v| v.as_ref());
        match t {
            "PLANE" => Some(Surface::Plane {
                f: self.frame(rf(1)?)?,
            }),
            "CYLINDRICAL_SURFACE" => Some(Surface::Cylinder {
                f: self.frame(rf(1)?)?,
                r: a.get(2)?.as_f64()?,
            }),
            "CONICAL_SURFACE" => {
                let f = self.frame(rf(1)?)?;
                let r = a.get(2)?.as_f64()?;
                let mut ang = a.get(3)?.as_f64()? * self.angle_unit;
                if ang.abs() >= PI / 2.0 {
                    // clearly degrees despite the declared unit
                    ang = a.get(3)?.as_f64()?.to_radians();
                }
                Some(Surface::Cone {
                    f,
                    r,
                    tan_a: ang.tan(),
                })
            }
            "SPHERICAL_SURFACE" => Some(Surface::Sphere {
                f: self.frame(rf(1)?)?,
                r: a.get(2)?.as_f64()?,
            }),
            "TOROIDAL_SURFACE" | "DEGENERATE_TOROIDAL_SURFACE" => Some(Surface::Torus {
                f: self.frame(rf(1)?)?,
                major: a.get(2)?.as_f64()?,
                minor: a.get(3)?.as_f64()?,
            }),
            "B_SPLINE_SURFACE_WITH_KNOTS"
            | "BEZIER_SURFACE"
            | "UNIFORM_SURFACE"
            | "QUASI_UNIFORM_SURFACE" => self.bspline_surface(id),
            "SURFACE_OF_REVOLUTION" => {
                let c = self.curve(rf(1)?)?;
                let ax = self.frame(rf(2)?)?;
                Some(Surface::Revolution {
                    c,
                    o: ax.o,
                    axis: ax.z,
                })
            }
            "SURFACE_OF_LINEAR_EXTRUSION" => {
                let c = self.curve(rf(1)?)?;
                let dir = self.vector(rf(2)?)?;
                Some(Surface::Extrusion { c, dir })
            }
            "OFFSET_SURFACE" => {
                let b = self.surface(rf(1)?)?;
                Some(Surface::Offset {
                    basis: b,
                    d: a.get(2)?.as_f64()?,
                })
            }
            "RECTANGULAR_TRIMMED_SURFACE" | "CURVE_BOUNDED_SURFACE" => {
                let b = self.surface(rf(1)?)?;
                Some((*b).clone())
            }
            other => {
                self.note_unsupported(other);
                None
            }
        }
    }

    fn bspline_surface(&mut self, id: u64) -> Option<Surface> {
        let e = self.ent(id)?;
        let (du, dv, ctrl_v, um, vm, uk, vk, weights, kind);
        match e {
            Entity::Simple(r) => {
                let a = &r.args;
                kind = self.f.type_name(r.ty);
                du = a.get(1)?.as_i64()?;
                dv = a.get(2)?.as_i64()?;
                ctrl_v = a.get(3)?;
                if kind == "B_SPLINE_SURFACE_WITH_KNOTS" {
                    um = a.get(8);
                    vm = a.get(9);
                    uk = a.get(10);
                    vk = a.get(11);
                } else {
                    um = None;
                    vm = None;
                    uk = None;
                    vk = None;
                }
                weights = None;
            }
            Entity::Complex(_) => {
                let b = rec_of(self.f, e, "B_SPLINE_SURFACE")?;
                du = b.args.first()?.as_i64()?;
                dv = b.args.get(1)?.as_i64()?;
                ctrl_v = b.args.get(2)?;
                if let Some(k) = rec_of(self.f, e, "B_SPLINE_SURFACE_WITH_KNOTS") {
                    um = k.args.first();
                    vm = k.args.get(1);
                    uk = k.args.get(2);
                    vk = k.args.get(3);
                    kind = "B_SPLINE_SURFACE_WITH_KNOTS";
                } else {
                    um = None;
                    vm = None;
                    uk = None;
                    vk = None;
                    kind = if rec_of(self.f, e, "BEZIER_SURFACE").is_some() {
                        "BEZIER_SURFACE"
                    } else if rec_of(self.f, e, "QUASI_UNIFORM_SURFACE").is_some() {
                        "QUASI_UNIFORM_SURFACE"
                    } else {
                        "UNIFORM_SURFACE"
                    };
                }
                weights =
                    rec_of(self.f, e, "RATIONAL_B_SPLINE_SURFACE").and_then(|r| r.args.first());
            }
        }
        let mut ctrl: Vec<Vec<V3>> = Vec::new();
        for row in ctrl_v.as_list()? {
            let r: Vec<V3> = row
                .as_list()?
                .iter()
                .filter_map(|v| v.as_ref())
                .filter_map(|r| self.point(r))
                .collect();
            ctrl.push(r);
        }
        let (pu, pv) = (du.max(1) as usize, dv.max(1) as usize);
        let nu = ctrl.len();
        let nv = ctrl.first().map(|r| r.len()).unwrap_or(0);
        let parse_k =
            |m: Option<&Value>, k: Option<&Value>, n: usize, p: usize| -> Option<Vec<f64>> {
                match (m, k) {
                    (Some(m), Some(k)) => {
                        let m: Vec<i64> = m.as_list()?.iter().filter_map(|v| v.as_i64()).collect();
                        let k: Vec<f64> = k.as_list()?.iter().filter_map(|v| v.as_f64()).collect();
                        Some(expand_knots(&m, &k))
                    }
                    _ => Some(implied_knots(kind, n, p)),
                }
            };
        let ku = parse_k(um, uk, nu, pu)?;
        let kv = parse_k(vm, vk, nv, pv)?;
        let w: Option<Vec<Vec<f64>>> = weights.and_then(|w| w.as_list()).map(|rows| {
            rows.iter()
                .map(|r| {
                    r.as_list()
                        .map(|l| l.iter().filter_map(|v| v.as_f64()).collect())
                        .unwrap_or_default()
                })
                .collect()
        });
        BSurf::new(pu, pv, ctrl, w, ku, kv).map(|mut b| {
            crate::geom::init_bspline_periods(&mut b);
            Surface::BSpline(Arc::new(b))
        })
    }

    // ---------------------------------------------------------------- topology

    fn edge(&mut self, id: u64, model: &mut Model) -> Option<()> {
        if model.edges.contains_key(&id) {
            return Some(());
        }
        let t = self.tname(id);
        if t != "EDGE_CURVE" {
            self.note_unsupported(t);
            return None;
        }
        let a = self.args(id)?;
        let start = self.point(a.get(1)?.as_ref()?)?;
        let end = self.point(a.get(2)?.as_ref()?)?;
        let cid = a.get(3)?.as_ref()?;
        let same = a.get(4).and_then(|v| v.as_bool()).unwrap_or(true);
        let curve = self.curve(cid).map(Arc::new);
        if curve.is_none() {
            self.warnings
                .push(format!("edge #{id}: unsupported curve {}", self.tname(cid)));
        }
        model.edges.insert(
            id,
            Edge {
                curve,
                start,
                end,
                same_sense: same,
            },
        );
        Some(())
    }

    fn face(
        &mut self,
        id: u64,
        model: &mut Model,
        face_index: &mut HashMap<u64, usize>,
    ) -> Option<usize> {
        if let Some(&i) = face_index.get(&id) {
            return Some(i);
        }
        let t = self.tname(id);
        let a = self.args(id)?;
        let (bounds_v, geom, same) = match t {
            "ADVANCED_FACE" | "FACE_SURFACE" => (
                a.get(1)?,
                a.get(2).and_then(|v| v.as_ref()),
                a.get(3).and_then(|v| v.as_bool()).unwrap_or(true),
            ),
            "FACE" => (a.get(1)?, None, true),
            _ => {
                self.note_unsupported(t);
                return None;
            }
        };
        let surface = geom.and_then(|g| self.surface(g));
        let mut loops = Vec::new();
        for b in bounds_v.as_list()? {
            let bid = b.as_ref()?;
            let bt = self.tname(bid);
            let ba = self.args(bid)?;
            let outer = bt == "FACE_OUTER_BOUND";
            let lid = ba.get(1)?.as_ref()?;
            let orientation = ba.get(2).and_then(|v| v.as_bool()).unwrap_or(true);
            let lt = self.tname(lid);
            let la = self.args(lid)?;
            let bound = match lt {
                "EDGE_LOOP" => {
                    let mut es = Vec::new();
                    for oe in la.get(1)?.as_list()? {
                        let oid = oe.as_ref()?;
                        let oa = self.args(oid)?;
                        let (eid, ori) = if self.tname(oid) == "ORIENTED_EDGE" {
                            (
                                oa.get(3)?.as_ref()?,
                                oa.get(4).and_then(|v| v.as_bool()).unwrap_or(true),
                            )
                        } else {
                            (oid, true)
                        };
                        if self.edge(eid, model).is_some() {
                            es.push((eid, ori));
                        }
                    }
                    Bound::Edges(es)
                }
                "VERTEX_LOOP" => Bound::Vertex(self.point(la.get(1)?.as_ref()?)?),
                "POLY_LOOP" => {
                    let pts: Vec<V3> = la
                        .get(1)?
                        .as_list()?
                        .iter()
                        .filter_map(|v| v.as_ref())
                        .filter_map(|r| self.point(r))
                        .collect();
                    Bound::Poly(pts)
                }
                other => {
                    self.note_unsupported(other);
                    continue;
                }
            };
            loops.push(Loop {
                outer,
                orientation,
                bound,
            });
        }
        let surface = match surface {
            Some(s) => Some(s),
            None => {
                // faceted faces may omit geometry: derive a plane from the first polygon
                let poly_plane = loops.iter().find_map(|l| match &l.bound {
                    Bound::Poly(p) => plane_from_points(p),
                    _ => None,
                });
                if poly_plane.is_none() {
                    self.warnings.push(format!(
                        "face #{id}: unsupported surface {}",
                        geom.map(|g| self.tname(g)).unwrap_or("none")
                    ));
                }
                poly_plane.map(|f| Arc::new(Surface::Plane { f }))
            }
        };
        let i = model.faces.len();
        model.faces.push(Face {
            id,
            surface,
            same_sense: same,
            loops,
            color: None,
        });
        face_index.insert(id, i);
        Some(i)
    }

    fn shell_faces(
        &mut self,
        id: u64,
        model: &mut Model,
        fi: &mut HashMap<u64, usize>,
        flip: bool,
        out: &mut Vec<(usize, bool)>,
    ) -> Option<()> {
        let t = self.tname(id);
        let a = self.args(id)?;
        match t {
            "CLOSED_SHELL" | "OPEN_SHELL" | "CONNECTED_FACE_SET" => {
                for fv in a.get(1)?.as_list()? {
                    let mut fid = fv.as_ref()?;
                    let mut ori = true;
                    if self.tname(fid) == "ORIENTED_FACE" {
                        let oa = self.args(fid)?;
                        ori = oa.get(3).and_then(|v| v.as_bool()).unwrap_or(true);
                        fid = oa.get(2)?.as_ref()?;
                    }
                    if let Some(i) = self.face(fid, model, fi) {
                        out.push((i, ori != flip));
                    }
                }
            }
            "ORIENTED_CLOSED_SHELL" | "ORIENTED_OPEN_SHELL" => {
                let inner = a.get(2)?.as_ref()?;
                let ori = a.get(3).and_then(|v| v.as_bool()).unwrap_or(true);
                self.shell_faces(inner, model, fi, flip != !ori, out)?;
            }
            other => self.note_unsupported(other),
        }
        Some(())
    }

    /// Decode a B-rep item (solid / surface model) into bodies; returns body indices.
    fn body_item(
        &mut self,
        id: u64,
        model: &mut Model,
        fi: &mut HashMap<u64, usize>,
        cache: &mut HashMap<u64, Vec<usize>>,
    ) -> Vec<usize> {
        if let Some(v) = cache.get(&id) {
            return v.clone();
        }
        let t = self.tname(id);
        let mut out = vec![];
        let name = self
            .args(id)
            .and_then(|a| a.first())
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string();
        match t {
            "MANIFOLD_SOLID_BREP" | "FACETED_BREP" | "BREP_WITH_VOIDS" => {
                let a = self.args(id).unwrap_or(&[]);
                let mut faces = vec![];
                if let Some(s) = a.get(1).and_then(|v| v.as_ref()) {
                    self.shell_faces(s, model, fi, false, &mut faces);
                }
                if t == "BREP_WITH_VOIDS" {
                    if let Some(vs) = a.get(2).and_then(|v| v.as_list()) {
                        for v in vs {
                            if let Some(r) = v.as_ref() {
                                // voids are ORIENTED_CLOSED_SHELL with orientation .F.
                                self.shell_faces(r, model, fi, false, &mut faces);
                            }
                        }
                    }
                }
                out.push(model.bodies.len());
                model.bodies.push(Body {
                    id,
                    name,
                    kind: BodyKind::Solid,
                    faces,
                    color: None,
                });
            }
            "SHELL_BASED_SURFACE_MODEL" => {
                if let Some(l) = self
                    .args(id)
                    .and_then(|a| a.get(1))
                    .and_then(|v| v.as_list())
                {
                    for s in l {
                        if let Some(r) = s.as_ref() {
                            let mut faces = vec![];
                            self.shell_faces(r, model, fi, false, &mut faces);
                            out.push(model.bodies.len());
                            model.bodies.push(Body {
                                id: r,
                                name: name.clone(),
                                kind: BodyKind::Shell,
                                faces,
                                color: None,
                            });
                        }
                    }
                }
            }
            "CLOSED_SHELL" | "OPEN_SHELL" => {
                let mut faces = vec![];
                self.shell_faces(id, model, fi, false, &mut faces);
                out.push(model.bodies.len());
                model.bodies.push(Body {
                    id,
                    name,
                    kind: BodyKind::Shell,
                    faces,
                    color: None,
                });
            }
            "ADVANCED_FACE" | "FACE_SURFACE" => {
                if let Some(i) = self.face(id, model, fi) {
                    out.push(model.bodies.len());
                    model.bodies.push(Body {
                        id,
                        name,
                        kind: BodyKind::Shell,
                        faces: vec![(i, true)],
                        color: None,
                    });
                }
            }
            _ => {}
        }
        cache.insert(id, out.clone());
        out
    }

    // ---------------------------------------------------------------- tessellated geometry

    /// AP242 TESSELLATED_SOLID / TESSELLATED_SHELL made of (COMPLEX_)TRIANGULATED_FACEs.
    fn tessellated_item(&mut self, id: u64, model: &mut Model) -> Vec<usize> {
        let t = self.tname(id);
        let Some(a) = self.args(id) else {
            return vec![];
        };
        let name = a.first().and_then(|v| v.as_str()).unwrap_or("").to_string();
        let mut pos: Vec<V3> = vec![];
        let mut tris: Vec<[u32; 3]> = vec![];
        for item in a.get(1).and_then(|v| v.as_list()).unwrap_or(&[]) {
            let Some(fid) = item.as_ref() else { continue };
            let ft = self.tname(fid);
            let Some(fa) = self.args(fid) else { continue };
            let Some(coords) = fa
                .get(1)
                .and_then(|v| v.as_ref())
                .and_then(|c| self.args(c))
                .and_then(|c| c.get(2))
                .and_then(|v| v.as_list())
            else {
                continue;
            };
            let pts: Vec<V3> = coords
                .iter()
                .map(|p| {
                    let l = p.as_list().unwrap_or(&[]);
                    let g = |k: usize| l.get(k).and_then(|v| v.as_f64()).unwrap_or(0.0);
                    v3(g(0), g(1), g(2))
                })
                .collect();
            let pn: Vec<usize> = fa
                .get(5)
                .and_then(|v| v.as_list())
                .map(|l| {
                    l.iter()
                        .filter_map(|v| v.as_i64())
                        .map(|x| x as usize)
                        .collect()
                })
                .unwrap_or_default();
            // map face-local vertex numbers (1-based) to global positions, deduplicating
            let base = pos.len() as u32;
            let nloc = if pn.is_empty() { pts.len() } else { pn.len() };
            for k in 0..nloc {
                let ci = if pn.is_empty() {
                    k
                } else {
                    pn[k].saturating_sub(1)
                };
                pos.push(pts.get(ci).copied().unwrap_or(V3::ZERO));
            }
            let vid = |k: i64| -> Option<u32> {
                if k >= 1 && (k as usize) <= nloc {
                    Some(base + k as u32 - 1)
                } else {
                    None
                }
            };
            let mut push = |a: Option<u32>, b: Option<u32>, c: Option<u32>| {
                if let (Some(a), Some(b), Some(c)) = (a, b, c) {
                    if a != b && b != c && a != c {
                        tris.push([a, b, c]);
                    }
                }
            };
            let ints = |v: &Value| -> Vec<i64> {
                v.as_list()
                    .map(|l| l.iter().filter_map(|x| x.as_i64()).collect())
                    .unwrap_or_default()
            };
            if ft == "TRIANGULATED_FACE" {
                for tri in fa.get(6).and_then(|v| v.as_list()).unwrap_or(&[]) {
                    let q = ints(tri);
                    if q.len() == 3 {
                        push(vid(q[0]), vid(q[1]), vid(q[2]));
                    }
                }
            } else if ft == "COMPLEX_TRIANGULATED_FACE" {
                for strip in fa.get(6).and_then(|v| v.as_list()).unwrap_or(&[]) {
                    let q = ints(strip);
                    for k in 2..q.len() {
                        if k % 2 == 0 {
                            push(vid(q[k - 2]), vid(q[k - 1]), vid(q[k]));
                        } else {
                            push(vid(q[k - 1]), vid(q[k - 2]), vid(q[k]));
                        }
                    }
                }
                for fan in fa.get(7).and_then(|v| v.as_list()).unwrap_or(&[]) {
                    let q = ints(fan);
                    for k in 2..q.len() {
                        push(vid(q[0]), vid(q[k - 1]), vid(q[k]));
                    }
                }
            } else {
                self.note_unsupported(ft);
            }
        }
        if tris.is_empty() {
            return vec![];
        }
        let bi = model.bodies.len();
        let kind = if t == "TESSELLATED_SOLID" {
            BodyKind::Solid
        } else {
            BodyKind::Shell
        };
        model.bodies.push(Body {
            id,
            name,
            kind,
            faces: vec![],
            color: None,
        });
        model.pretessellated.insert(bi, (pos, tris));
        vec![bi]
    }

    // ---------------------------------------------------------------- units

    /// Length unit of a representation context, in millimetres per unit, and uncertainty.
    fn context_units(&self, ctx: u64) -> (f64, Option<f64>) {
        let mut mm = 1.0;
        let mut unc = None;
        let e = match self.ent(ctx) {
            Some(e) => e,
            None => return (mm, unc),
        };
        if let Some(r) = rec_of(self.f, e, "GLOBAL_UNIT_ASSIGNED_CONTEXT") {
            if let Some(units) = r.args.first().and_then(|v| v.as_list()) {
                for u in units {
                    if let Some(uid) = u.as_ref() {
                        if let Some(f) = self.length_unit_mm(uid, 0) {
                            mm = f;
                        }
                    }
                }
            }
        }
        if let Some(r) = rec_of(self.f, e, "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
            if let Some(us) = r.args.first().and_then(|v| v.as_list()) {
                for u in us {
                    if let Some(a) = u.as_ref().and_then(|id| self.args(id)) {
                        if let Some(v) = a.first().and_then(|v| v.as_f64()) {
                            unc = Some(v);
                        }
                    }
                }
            }
        }
        (mm, unc)
    }

    fn length_unit_mm(&self, uid: u64, depth: usize) -> Option<f64> {
        if depth > 4 {
            return None;
        }
        let e = self.ent(uid)?;
        let is_len = has_type(self.f, e, "LENGTH_UNIT");
        if !is_len {
            return None;
        }
        if let Some(si) = rec_of(self.f, e, "SI_UNIT") {
            let prefix = si.args.first().and_then(|v| v.as_enum()).unwrap_or("");
            let name = si.args.get(1).and_then(|v| v.as_enum()).unwrap_or("METRE");
            if name != "METRE" {
                return None;
            }
            let f = match prefix {
                "EXA" => 1e21,
                "PETA" => 1e18,
                "TERA" => 1e15,
                "GIGA" => 1e12,
                "MEGA" => 1e9,
                "KILO" => 1e6,
                "HECTO" => 1e5,
                "DECA" => 1e4,
                "DECI" => 100.0,
                "CENTI" => 10.0,
                "MILLI" => 1.0,
                "MICRO" => 1e-3,
                "NANO" => 1e-6,
                "PICO" => 1e-9,
                _ => 1000.0,
            };
            return Some(f);
        }
        if let Some(cb) = rec_of(self.f, e, "CONVERSION_BASED_UNIT") {
            let mwu = cb.args.get(1)?.as_ref()?;
            let ma = self.args(mwu)?;
            let val = ma.first()?.as_f64()?;
            let base = ma.get(1)?.as_ref()?;
            let bf = self.length_unit_mm(base, depth + 1).unwrap_or(1.0);
            // A few writers put 1.0 with an inch name; trust the name if the value is 1 and the base is mm
            let name = cb
                .args
                .first()
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .to_ascii_uppercase();
            if (val - 1.0).abs() < 1e-12 && (bf - 1.0).abs() < 1e-12 {
                match name.as_str() {
                    "INCH" => return Some(25.4),
                    "FOOT" => return Some(304.8),
                    _ => {}
                }
            }
            return Some(val * bf);
        }
        None
    }

    // ---------------------------------------------------------------- styles

    fn colour_of(&self, id: u64, depth: usize) -> Option<[f32; 4]> {
        if depth > 12 {
            return None;
        }
        let e = self.ent(id)?;
        let t = self.f.entity_type(e);
        match t {
            "CURVE_STYLE" | "POINT_STYLE" | "TEXT_STYLE" => return None,
            "COLOUR_RGB" => {
                let a = self.args(id)?;
                let c = |k: usize| a.get(k).and_then(|v| v.as_f64()).unwrap_or(0.5) as f32;
                return Some([c(1), c(2), c(3), 1.0]);
            }
            "DRAUGHTING_PRE_DEFINED_COLOUR" => {
                let n = self.args(id)?.first()?.as_str()?.to_ascii_lowercase();
                let c = match n.as_str() {
                    "red" => [1.0, 0.0, 0.0],
                    "green" => [0.0, 1.0, 0.0],
                    "blue" => [0.0, 0.0, 1.0],
                    "yellow" => [1.0, 1.0, 0.0],
                    "magenta" => [1.0, 0.0, 1.0],
                    "cyan" => [0.0, 1.0, 1.0],
                    "black" => [0.0, 0.0, 0.0],
                    "white" => [1.0, 1.0, 1.0],
                    _ => return None,
                };
                return Some([c[0], c[1], c[2], 1.0]);
            }
            _ => {}
        }
        // Walk references inside this entity (styles graph), surface branches first.
        let mut transparency: Option<f32> = None;
        let mut found = None;
        let recs: Vec<&Record> = match e {
            Entity::Simple(r) => vec![r],
            Entity::Complex(rs) => rs.iter().collect(),
        };
        if t == "SURFACE_STYLE_TRANSPARENT" {
            return None;
        }
        for r in recs {
            let mut stack: Vec<&Value> = r.args.iter().collect();
            while let Some(v) = stack.pop() {
                match v {
                    Value::Ref(rid) => {
                        if self.tname(*rid) == "SURFACE_STYLE_TRANSPARENT" {
                            if let Some(tv) = self
                                .args(*rid)
                                .and_then(|a| a.first())
                                .and_then(|v| v.as_f64())
                            {
                                transparency = Some(tv as f32);
                            }
                            continue;
                        }
                        if found.is_none() {
                            if let Some(c) = self.colour_of(*rid, depth + 1) {
                                found = Some(c);
                            }
                        }
                    }
                    Value::List(l) => stack.extend(l.iter().rev()),
                    _ => {}
                }
            }
        }
        found.map(|mut c| {
            if let Some(t) = transparency {
                c[3] = (1.0 - t).clamp(0.0, 1.0);
            }
            c
        })
    }
}

fn implied_knots(kind: &str, n: usize, p: usize) -> Vec<f64> {
    match kind {
        "BEZIER_CURVE" | "BEZIER_SURFACE" | "QUASI_UNIFORM_CURVE" | "QUASI_UNIFORM_SURFACE" => {
            // clamped uniform
            let inner = n.saturating_sub(p + 1);
            let mut k = vec![0.0; p + 1];
            for i in 1..=inner {
                k.push(i as f64);
            }
            k.extend(std::iter::repeat_n((inner + 1) as f64, p + 1));
            k
        }
        _ => (0..(n + p + 1)).map(|i| i as f64 - p as f64).collect(),
    }
}

fn plane_from_points(p: &[V3]) -> Option<Frame> {
    if p.len() < 3 {
        return None;
    }
    // Newell normal
    let mut n = V3::ZERO;
    let mut c = V3::ZERO;
    for i in 0..p.len() {
        let a = p[i];
        let b = p[(i + 1) % p.len()];
        n += v3(
            (a.y - b.y) * (a.z + b.z),
            (a.z - b.z) * (a.x + b.x),
            (a.x - b.x) * (a.y + b.y),
        );
        c += a;
    }
    if n.norm2() < 1e-300 {
        return None;
    }
    let c = c / p.len() as f64;
    Some(Frame::new(c, Some(n), Some(p[1] - p[0])))
}

const BODY_TYPES: &[&str] = &[
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
    "FACETED_BREP",
    "SHELL_BASED_SURFACE_MODEL",
];

struct Uf(Vec<usize>);
impl Uf {
    fn find(&mut self, x: usize) -> usize {
        let mut r = x;
        while self.0[r] != r {
            r = self.0[r];
        }
        let mut y = x;
        while self.0[y] != r {
            let n = self.0[y];
            self.0[y] = r;
            y = n;
        }
        r
    }
    fn union(&mut self, a: usize, b: usize) {
        let (a, b) = (self.find(a), self.find(b));
        if a != b {
            self.0[b] = a;
        }
    }
}

/// Build the model from a parsed STEP file.
pub fn decode(f: &StepFile) -> Model {
    let mut d = Decoder::new(f);
    let mut model = Model {
        source_system: f.header.originating_system.clone(),
        schema: f.header.schema.join(","),
        ..Default::default()
    };
    let mut fi: HashMap<u64, usize> = HashMap::new();
    let mut body_cache: HashMap<u64, Vec<usize>> = HashMap::new();

    // ---- representations
    let is_shape_rep = |name: &str| {
        name.contains("SHAPE_REPRESENTATION") && name != "SHAPE_REPRESENTATION_RELATIONSHIP"
    };
    let mut reps: Vec<u64> = vec![];
    let mut rep_idx: HashMap<u64, usize> = HashMap::new();
    for (id, e) in f.iter() {
        let main = match e {
            Entity::Simple(r) => f.type_name(r.ty).to_string(),
            Entity::Complex(rs) => rs
                .iter()
                .map(|r| f.type_name(r.ty))
                .find(|n| is_shape_rep(n))
                .unwrap_or("")
                .to_string(),
        };
        if is_shape_rep(&main) {
            rep_idx.insert(id, reps.len());
            reps.push(id);
        }
    }
    let rep_args = |id: u64| -> Option<&[Value]> {
        match f.get(id)? {
            Entity::Simple(r) => Some(&r.args),
            Entity::Complex(rs) => rs
                .iter()
                .find(|r| f.type_name(r.ty) == "REPRESENTATION")
                .map(|r| r.args.as_slice()),
        }
    };
    let rep_items = |id: u64| -> Vec<u64> {
        rep_args(id)
            .and_then(|a| a.get(1))
            .and_then(|v| v.as_list())
            .map(|l| l.iter().filter_map(|v| v.as_ref()).collect())
            .unwrap_or_default()
    };
    let mut rep_unit: Vec<f64> = vec![1.0; reps.len()];
    for (i, &r) in reps.iter().enumerate() {
        if let Some(ctx) = rep_args(r).and_then(|a| a.get(2)).and_then(|v| v.as_ref()) {
            let (u, unc) = d.context_units(ctx);
            rep_unit[i] = u;
            if model.uncertainty.is_none() {
                model.uncertainty = unc;
            }
        }
    }

    // ---- product structure: PD -> rep, NAUO info
    let mut pd_rep: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut pds_def: HashMap<u64, u64> = HashMap::new(); // PRODUCT_DEFINITION_SHAPE -> definition
    for (id, e) in f.iter() {
        if let Entity::Simple(r) = e {
            if f.type_name(r.ty) == "PRODUCT_DEFINITION_SHAPE" {
                if let Some(def) = r.args.get(2).and_then(|v| v.as_ref()) {
                    pds_def.insert(id, def);
                }
            }
        }
    }
    let mut rep_name: HashMap<u64, String> = HashMap::new();
    for (_, e) in f.iter() {
        if let Entity::Simple(r) = e {
            if f.type_name(r.ty) == "SHAPE_DEFINITION_REPRESENTATION" {
                let pds = r.args.first().and_then(|v| v.as_ref());
                let rep = r.args.get(1).and_then(|v| v.as_ref());
                if let (Some(pds), Some(rep)) = (pds, rep) {
                    if let Some(&pd) = pds_def.get(&pds) {
                        pd_rep.entry(pd).or_default().push(rep);
                        if let Some(n) = product_name(f, pd) {
                            rep_name.entry(rep).or_insert(n);
                        }
                    }
                }
            }
        }
    }

    // ---- union "same placement" reps; collect transform edges parent->child
    let mut uf = Uf((0..reps.len()).collect());
    struct Link {
        parent: usize,
        child: usize,
        xf: Xform,
        name: String,
    }
    let mut links: Vec<Link> = vec![];
    let mut rrwt: Vec<(u64, u64, u64, u64)> = vec![]; // (relationship id, rep1, rep2, idt)
    for (id, e) in f.iter() {
        let rr = rec_of(f, e, "REPRESENTATION_RELATIONSHIP").or_else(|| match e {
            Entity::Simple(r) if f.type_name(r.ty) == "SHAPE_REPRESENTATION_RELATIONSHIP" => {
                Some(r)
            }
            _ => None,
        });
        let rr = match rr {
            Some(r) => r,
            None => continue,
        };
        let r1 = rr.args.get(2).and_then(|v| v.as_ref());
        let r2 = rr.args.get(3).and_then(|v| v.as_ref());
        let (r1, r2) = match (r1, r2) {
            (Some(a), Some(b)) => (a, b),
            _ => continue,
        };
        if let Some(t) = rec_of(f, e, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION") {
            if let Some(idt) = t.args.first().and_then(|v| v.as_ref()) {
                rrwt.push((id, r1, r2, idt));
            }
        } else if let (Some(&a), Some(&b)) = (rep_idx.get(&r1), rep_idx.get(&r2)) {
            uf.union(a, b);
        }
    }
    // CDSR: relationship -> NAUO
    let mut rel_nauo: HashMap<u64, u64> = HashMap::new();
    for (_, e) in f.iter() {
        if let Entity::Simple(r) = e {
            if f.type_name(r.ty) == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" {
                let rel = r.args.first().and_then(|v| v.as_ref());
                let pds = r.args.get(1).and_then(|v| v.as_ref());
                if let (Some(rel), Some(pds)) = (rel, pds) {
                    if let Some(&nauo) = pds_def.get(&pds) {
                        rel_nauo.insert(rel, nauo);
                    }
                }
            }
        }
    }
    for &(rel, r1, r2, idt) in &rrwt {
        let (Some(&i1), Some(&i2)) = (rep_idx.get(&r1), rep_idx.get(&r2)) else {
            continue;
        };
        // which rep is the child? Use the NAUO's related product definition when present.
        let mut child_is_1 = true;
        let mut name = String::new();
        if let Some(&nauo) = rel_nauo.get(&rel) {
            if let Some(Entity::Simple(nr)) = f.get(nauo) {
                name = nr
                    .args
                    .get(1)
                    .and_then(|v| v.as_str())
                    .unwrap_or("")
                    .to_string();
                if name.is_empty() {
                    name = nr
                        .args
                        .first()
                        .and_then(|v| v.as_str())
                        .unwrap_or("")
                        .to_string();
                }
                let parent_pd = nr.args.get(3).and_then(|v| v.as_ref());
                let child_pd = nr.args.get(4).and_then(|v| v.as_ref());
                let g = |uf: &mut Uf, r: u64| rep_idx.get(&r).map(|&i| uf.find(i));
                let g1 = g(&mut uf, r1);
                let g2 = g(&mut uf, r2);
                let in_pd = |uf: &mut Uf, pd: Option<u64>, grp: Option<usize>| -> bool {
                    pd.and_then(|pd| pd_rep.get(&pd))
                        .map(|rs| rs.iter().any(|&r| g(uf, r) == grp && grp.is_some()))
                        .unwrap_or(false)
                };
                if in_pd(&mut uf, child_pd, g2) || in_pd(&mut uf, parent_pd, g1) {
                    child_is_1 = false;
                } else if in_pd(&mut uf, child_pd, g1) || in_pd(&mut uf, parent_pd, g2) {
                    child_is_1 = true;
                }
            }
        }
        // transformation
        let xf_items = d.args(idt).and_then(|a| {
            let i1 = a.get(2)?.as_ref()?;
            let i2 = a.get(3)?.as_ref()?;
            Some((i1, i2))
        });
        let (child, parent) = if child_is_1 { (i1, i2) } else { (i2, i1) };
        let xf = if let Some((it1, it2)) = xf_items {
            // item1 belongs to rep_1, item2 to rep_2
            let (ic, ip) = if child_is_1 { (it1, it2) } else { (it2, it1) };
            let fc = d.frame(ic).unwrap_or_default();
            let fp = d.frame(ip).unwrap_or_default();
            let s = rep_unit[child] / rep_unit[parent];
            let inv_c = fc.as_xform().inverse().unwrap_or_default();
            fp.as_xform()
                .then_after(&Xform::scale(s))
                .then_after(&inv_c)
        } else if let Some(x) = d.cto(idt) {
            x
        } else {
            Xform::IDENTITY
        };
        links.push(Link {
            parent,
            child,
            xf,
            name,
        });
    }
    // MAPPED_ITEMs inside reps
    let mut rep_bodies: Vec<Vec<u64>> = vec![vec![]; reps.len()];
    for (ri, &r) in reps.iter().enumerate() {
        for it in rep_items(r) {
            let t = d.tname(it);
            if BODY_TYPES.contains(&t)
                || t == "ADVANCED_FACE"
                || t == "CLOSED_SHELL"
                || t == "OPEN_SHELL"
                || t == "TESSELLATED_SOLID"
                || t == "TESSELLATED_SHELL"
            {
                rep_bodies[ri].push(it);
            } else if t == "MAPPED_ITEM" {
                let ma = match d.args(it) {
                    Some(a) => a,
                    None => continue,
                };
                let src = ma.get(1).and_then(|v| v.as_ref());
                let target = ma.get(2).and_then(|v| v.as_ref());
                if let Some(src) = src {
                    if let Some(sa) = d.args(src) {
                        let origin = sa.first().and_then(|v| v.as_ref());
                        let mrep = sa.get(1).and_then(|v| v.as_ref());
                        if let Some(&ci) = mrep.and_then(|m| rep_idx.get(&m)) {
                            let fo = origin.and_then(|o| d.frame(o)).unwrap_or_default();
                            let xf = match target.map(|t| d.tname(t)) {
                                Some("AXIS2_PLACEMENT_3D") => {
                                    let ft = d.frame(target.unwrap()).unwrap_or_default();
                                    ft.as_xform()
                                        .then_after(&Xform::scale(rep_unit[ci] / rep_unit[ri]))
                                        .then_after(&fo.as_xform().inverse().unwrap_or_default())
                                }
                                Some(_) => {
                                    let x = d.cto(target.unwrap()).unwrap_or_default();
                                    x.then_after(&fo.as_xform().inverse().unwrap_or_default())
                                }
                                None => Xform::IDENTITY,
                            };
                            let name = ma
                                .first()
                                .and_then(|v| v.as_str())
                                .unwrap_or("")
                                .to_string();
                            links.push(Link {
                                parent: ri,
                                child: ci,
                                xf,
                                name,
                            });
                        }
                    }
                }
            }
        }
    }

    // ---- groups
    let mut group_of: Vec<usize> = (0..reps.len()).map(|i| uf.find(i)).collect();
    let mut group_ids: HashMap<usize, usize> = HashMap::new();
    for g in group_of.iter_mut() {
        let n = group_ids.len();
        *g = *group_ids.entry(*g).or_insert(n);
    }
    let ng = group_ids.len();
    let mut g_reps: Vec<Vec<usize>> = vec![vec![]; ng];
    for (i, &g) in group_of.iter().enumerate() {
        g_reps[g].push(i);
    }
    // Normalise each group to one coordinate frame/unit: use the first rep's unit; items from reps
    // with different units get scaled (rare).
    let mut has_parent = vec![false; ng];
    let mut g_children: Vec<Vec<(usize, Xform, String)>> = vec![vec![]; ng];
    for l in &links {
        let (gp, gc) = (group_of[l.parent], group_of[l.child]);
        if gp == gc {
            continue;
        }
        // express link in group units: parent rep unit vs group unit
        let up = rep_unit[g_reps[gp][0]] / rep_unit[l.parent];
        let uc = rep_unit[l.child] / rep_unit[g_reps[gc][0]];
        let xf = Xform::scale(1.0 / up)
            .then_after(&l.xf)
            .then_after(&Xform::scale(uc));
        g_children[gp].push((gc, xf, l.name.clone()));
        has_parent[gc] = true;
    }

    // ---- nodes (one per group instance is shared: nodes are per group; instances via children)
    let mut node_of_group: Vec<Option<usize>> = vec![None; ng];
    // first build a node per group (bodies attached), then child-link nodes per link
    let mut decoded_any = false;
    for g in 0..ng {
        let mut bodies = vec![];
        let mut seen = HashSet::new();
        // tessellated items are used only when the group carries no exact B-rep
        let has_brep = g_reps[g].iter().any(|&ri| {
            rep_bodies[ri]
                .iter()
                .any(|&it| !d.tname(it).starts_with("TESSELLATED"))
        });
        for &ri in &g_reps[g] {
            for &it in &rep_bodies[ri] {
                let tess = d.tname(it).starts_with("TESSELLATED");
                if tess && has_brep {
                    continue;
                }
                if seen.insert(it) {
                    let bs = if tess {
                        d.tessellated_item(it, &mut model)
                    } else {
                        d.body_item(it, &mut model, &mut fi, &mut body_cache)
                    };
                    bodies.extend(bs);
                }
            }
        }
        let has_geom_below = !bodies.is_empty() || !g_children[g].is_empty();
        if !has_geom_below {
            continue;
        }
        decoded_any |= !bodies.is_empty();
        let name = g_reps[g]
            .iter()
            .find_map(|&ri| rep_name.get(&reps[ri]).cloned())
            .unwrap_or_default();
        let idx = model.nodes.len();
        model.nodes.push(Node {
            name,
            xform: Xform::IDENTITY,
            bodies,
            children: vec![],
            color: None,
        });
        node_of_group[g] = Some(idx);
    }
    // instance nodes for links: parent node -> (instance node with xform) -> child group node
    for g in 0..ng {
        let Some(pn) = node_of_group[g] else { continue };
        for (gc, xf, name) in g_children[g].clone() {
            let Some(cn) = node_of_group[gc] else {
                continue;
            };
            let inst = model.nodes.len();
            let nm = if name.is_empty() {
                model.nodes[cn].name.clone()
            } else {
                name
            };
            model.nodes.push(Node {
                name: nm,
                xform: xf,
                bodies: vec![],
                children: vec![cn],
                color: None,
            });
            model.nodes[pn].children.push(inst);
        }
    }
    // Roots: groups of top-level product definitions (those that are nobody's component). If
    // the file has no product structure, any group without a parent.
    let mut child_pds: HashSet<u64> = HashSet::new();
    for (_, e) in f.iter() {
        if let Entity::Simple(r) = e {
            let t = f.type_name(r.ty);
            if t == "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                || t == "ASSEMBLY_COMPONENT_USAGE"
                || t == "PRODUCT_DEFINITION_USAGE"
            {
                if let Some(c) = r.args.get(4).and_then(|v| v.as_ref()) {
                    child_pds.insert(c);
                }
            }
        }
    }
    let mut root_groups: Vec<usize> = vec![];
    for (pd, rs) in pd_rep.iter() {
        if child_pds.contains(pd) {
            continue;
        }
        for r in rs {
            if let Some(&ri) = rep_idx.get(r) {
                let g = group_of[ri];
                if !root_groups.contains(&g) {
                    root_groups.push(g);
                }
            }
        }
    }
    root_groups.sort();
    let product_rooted = !root_groups.is_empty();
    for g in 0..ng {
        let is_root = if product_rooted {
            root_groups.contains(&g)
        } else {
            !has_parent[g]
        };
        if !is_root {
            continue;
        }
        if let Some(n) = node_of_group[g] {
            // root: wrap with unit scale to millimetres
            let u = rep_unit[g_reps[g][0]];
            if (u - 1.0).abs() > 1e-15 {
                let w = model.nodes.len();
                let nm = model.nodes[n].name.clone();
                model.nodes.push(Node {
                    name: nm,
                    xform: Xform::scale(u),
                    bodies: vec![],
                    children: vec![n],
                    color: None,
                });
                model.roots.push(w);
            } else {
                model.roots.push(n);
            }
        }
    }
    // Remove roots that are pure empty assemblies of nothing (no bodies reachable) - keep simple.

    // ---- orphan bodies (not in any representation): add as roots
    if !decoded_any || model.bodies.is_empty() {
        let mut orphan_bodies = vec![];
        for (id, e) in f.iter() {
            let t = f.entity_type(e);
            if BODY_TYPES.contains(&t) && !body_cache.contains_key(&id) {
                orphan_bodies.extend(d.body_item(id, &mut model, &mut fi, &mut body_cache));
            }
        }
        if !orphan_bodies.is_empty() {
            let idx = model.nodes.len();
            model.nodes.push(Node {
                name: String::new(),
                xform: Xform::IDENTITY,
                bodies: orphan_bodies,
                children: vec![],
                color: None,
            });
            model.roots.push(idx);
        }
    }

    // ---- colours from STYLED_ITEMs
    let mut item_colour: HashMap<u64, [f32; 4]> = HashMap::new();
    for (_, e) in f.iter() {
        let r = match e {
            Entity::Simple(r) => r,
            _ => continue,
        };
        let t = f.type_name(r.ty);
        if t != "STYLED_ITEM" && t != "OVER_RIDING_STYLED_ITEM" {
            continue;
        }
        let item = match r.args.get(2).and_then(|v| v.as_ref()) {
            Some(i) => i,
            None => continue,
        };
        let mut col = None;
        if let Some(styles) = r.args.get(1).and_then(|v| v.as_list()) {
            for s in styles {
                if let Some(sid) = s.as_ref() {
                    if let Some(c) = d.colour_of(sid, 0) {
                        col = Some(c);
                        break;
                    }
                }
            }
        }
        if let Some(c) = col {
            if t == "OVER_RIDING_STYLED_ITEM" || !item_colour.contains_key(&item) {
                item_colour.insert(item, c);
            }
        }
    }
    if !item_colour.is_empty() {
        for face in model.faces.iter_mut() {
            face.color = item_colour.get(&face.id).copied();
        }
        for b in model.bodies.iter_mut() {
            b.color = item_colour.get(&b.id).copied();
            if b.color.is_none() {
                // colour may sit on the shell of the solid
                if let Some(Entity::Simple(r)) = f.get(b.id) {
                    if let Some(s) = r.args.get(1).and_then(|v| v.as_ref()) {
                        b.color = item_colour.get(&s).copied();
                    }
                }
            }
        }
    }

    for (k, n) in d.unsupported.iter() {
        d.warnings.push(format!("unsupported entity {k} x{n}"));
    }
    model.warnings.append(&mut d.warnings);
    model
}

fn product_name(f: &StepFile, pd: u64) -> Option<String> {
    // PRODUCT_DEFINITION(id, description, formation, frame_of_reference)
    let Entity::Simple(r) = f.get(pd)? else {
        return None;
    };
    let form = r.args.get(2)?.as_ref()?;
    let Entity::Simple(fr) = f.get(form)? else {
        return None;
    };
    let prod = fr.args.get(2)?.as_ref()?;
    let Entity::Simple(pr) = f.get(prod)? else {
        return None;
    };
    let name = pr.args.get(1).and_then(|v| v.as_str()).unwrap_or("");
    let id = pr.args.first().and_then(|v| v.as_str()).unwrap_or("");
    Some(if name.is_empty() {
        id.to_string()
    } else {
        name.to_string()
    })
}
