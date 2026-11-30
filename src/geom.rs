//! Curve and surface geometry (ISO 10303-42 parameterisations): evaluation, derivatives,
//! periodicity and point inversion.

use crate::math::*;
use crate::nurbs::{BCurve, BSurf};
use std::sync::Arc;

#[derive(Clone, Debug)]
pub enum Curve {
    /// p + t*d
    Line {
        p: V3,
        d: V3,
    },
    /// o + r(cos t x + sin t y)
    Circle {
        f: Frame,
        r: f64,
    },
    Ellipse {
        f: Frame,
        a: f64,
        b: f64,
    },
    /// o + a cosh t x + b sinh t y
    Hyperbola {
        f: Frame,
        a: f64,
        b: f64,
    },
    /// o + f t^2 x + 2 f t y
    Parabola {
        f: Frame,
        focal: f64,
    },
    BSpline(Arc<BCurve>),
    /// Vertices; parameter i at vertex i.
    Polyline(Arc<Vec<V3>>),
    /// Segment k covers [k, k+1] and maps linearly onto (curve, t0, t1).
    Composite(Arc<Vec<(Curve, f64, f64)>>),
    /// A 2D curve (x=u, y=v) on a surface.
    OnSurface {
        s: Arc<Surface>,
        c: Box<Curve>,
    },
    /// basis + distance * normalize(T x ref)
    Offset3d {
        basis: Box<Curve>,
        dist: f64,
        refdir: V3,
    },
}

impl Curve {
    pub fn eval(&self, t: f64) -> V3 {
        match self {
            Curve::Line { p, d } => *p + *d * t,
            Curve::Circle { f, r } => f.o + f.x * (r * t.cos()) + f.y * (r * t.sin()),
            Curve::Ellipse { f, a, b } => f.o + f.x * (a * t.cos()) + f.y * (b * t.sin()),
            Curve::Hyperbola { f, a, b } => f.o + f.x * (a * t.cosh()) + f.y * (b * t.sinh()),
            Curve::Parabola { f, focal } => f.o + f.x * (focal * t * t) + f.y * (2.0 * focal * t),
            Curve::BSpline(b) => b.eval(t),
            Curve::Polyline(p) => {
                let n = p.len();
                if n == 1 {
                    return p[0];
                }
                let i = (t.floor().max(0.0) as usize).min(n - 2);
                let s = t - i as f64;
                p[i] + (p[i + 1] - p[i]) * s
            }
            Curve::Composite(segs) => {
                let (k, s) = comp_index(segs.len(), t);
                let (c, a, b) = &segs[k];
                c.eval(a + (b - a) * s)
            }
            Curve::OnSurface { s, c } => {
                let q = c.eval(t);
                s.eval(q.x, q.y)
            }
            Curve::Offset3d { .. } => self.eval_d(t).0,
        }
    }

    /// Point, first and second derivative.
    pub fn eval_d(&self, t: f64) -> (V3, V3, V3) {
        match self {
            Curve::Line { p, d } => (*p + *d * t, *d, V3::ZERO),
            Curve::Circle { f, r } => {
                let (s, c) = t.sin_cos();
                (
                    f.o + f.x * (r * c) + f.y * (r * s),
                    f.x * (-r * s) + f.y * (r * c),
                    f.x * (-r * c) + f.y * (-r * s),
                )
            }
            Curve::Ellipse { f, a, b } => {
                let (s, c) = t.sin_cos();
                (
                    f.o + f.x * (a * c) + f.y * (b * s),
                    f.x * (-a * s) + f.y * (b * c),
                    f.x * (-a * c) + f.y * (-b * s),
                )
            }
            Curve::Hyperbola { f, a, b } => {
                let (ch, sh) = (t.cosh(), t.sinh());
                (
                    f.o + f.x * (a * ch) + f.y * (b * sh),
                    f.x * (a * sh) + f.y * (b * ch),
                    f.x * (a * ch) + f.y * (b * sh),
                )
            }
            Curve::Parabola { f, focal } => (
                f.o + f.x * (focal * t * t) + f.y * (2.0 * focal * t),
                f.x * (2.0 * focal * t) + f.y * (2.0 * focal),
                f.x * (2.0 * focal),
            ),
            Curve::BSpline(b) => b.eval_d(t),
            Curve::Polyline(p) => {
                let n = p.len();
                if n == 1 {
                    return (p[0], V3::ZERO, V3::ZERO);
                }
                let i = (t.floor().max(0.0) as usize).min(n - 2);
                let s = t - i as f64;
                (p[i] + (p[i + 1] - p[i]) * s, p[i + 1] - p[i], V3::ZERO)
            }
            Curve::Composite(segs) => {
                let (k, s) = comp_index(segs.len(), t);
                let (c, a, b) = &segs[k];
                let (p, d1, d2) = c.eval_d(a + (b - a) * s);
                (p, d1 * (b - a), d2 * ((b - a) * (b - a)))
            }
            Curve::OnSurface { s, c } => {
                let (q, dq, _) = c.eval_d(t);
                let (p, su, sv) = s.eval_d1(q.x, q.y);
                let d1 = su * dq.x + sv * dq.y;
                // second derivative by central difference on d1
                let h = 1e-6 * (1.0 + t.abs());
                let (q2, dq2, _) = c.eval_d(t + h);
                let (_, su2, sv2) = s.eval_d1(q2.x, q2.y);
                let d1b = su2 * dq2.x + sv2 * dq2.y;
                (p, d1, (d1b - d1) / h)
            }
            Curve::Offset3d {
                basis,
                dist,
                refdir,
            } => {
                let f = |t: f64| {
                    let (p, d1, _) = basis.eval_d(t);
                    p + d1.cross(*refdir).normalized() * *dist
                };
                let h = 1e-6 * (1.0 + t.abs());
                let p = f(t);
                let a = f(t - h);
                let b = f(t + h);
                (p, (b - a) / (2.0 * h), (b - p * 2.0 + a) / (h * h))
            }
        }
    }

    pub fn period(&self) -> Option<f64> {
        match self {
            Curve::Circle { .. } | Curve::Ellipse { .. } => Some(TAU),
            Curve::BSpline(b) => b.period,
            _ => None,
        }
    }

    /// Natural parameter range (may be infinite).
    pub fn range(&self) -> (f64, f64) {
        match self {
            Curve::Line { .. } | Curve::Hyperbola { .. } | Curve::Parabola { .. } => {
                (f64::NEG_INFINITY, f64::INFINITY)
            }
            Curve::Circle { .. } | Curve::Ellipse { .. } => (0.0, TAU),
            Curve::BSpline(b) => b.range(),
            Curve::Polyline(p) => (0.0, (p.len().max(2) - 1) as f64),
            Curve::Composite(s) => (0.0, s.len() as f64),
            Curve::OnSurface { c, .. } => c.range(),
            Curve::Offset3d { basis, .. } => basis.range(),
        }
    }

    /// Characteristic radius for chord-deflection sampling (None = straight).
    pub fn is_straight(&self) -> bool {
        match self {
            Curve::Line { .. } => true,
            Curve::BSpline(b) => b.p == 1 && b.cw.len() == 2,
            Curve::Polyline(p) => p.len() == 2,
            _ => false,
        }
    }

    /// Closest parameter to `p`. `hint` is a parameter near the expected answer.
    pub fn invert(&self, p: V3, hint: Option<f64>) -> f64 {
        match self {
            Curve::Line { p: o, d } => (p - *o).dot(*d) / d.norm2().max(1e-300),
            Curve::Circle { f, .. } => {
                let l = f.to_local(p);
                wrap_into(l.y.atan2(l.x), 0.0, TAU)
            }
            Curve::Ellipse { f, a, b } => {
                let l = f.to_local(p);
                let t0 = wrap_into((l.y / b).atan2(l.x / a), 0.0, TAU);
                let t = newton_curve(self, p, t0, None, Some(TAU));
                wrap_into(t, 0.0, TAU)
            }
            Curve::Hyperbola { f, b, .. } => {
                let l = f.to_local(p);
                newton_curve(self, p, (l.y / b).asinh(), None, None)
            }
            Curve::Parabola { f, focal } => {
                let l = f.to_local(p);
                newton_curve(self, p, l.y / (2.0 * focal), None, None)
            }
            Curve::Polyline(pts) => {
                let mut best = (f64::INFINITY, 0.0);
                for i in 0..pts.len().saturating_sub(1) {
                    let a = pts[i];
                    let d = pts[i + 1] - a;
                    let s = ((p - a).dot(d) / d.norm2().max(1e-300)).clamp(0.0, 1.0);
                    let dd = (a + d * s).dist(p);
                    if dd < best.0 {
                        best = (dd, i as f64 + s);
                    }
                }
                best.1
            }
            _ => {
                let (a, b) = self.range();
                let per = self.period();
                if let Some(h) = hint {
                    let t = newton_curve(self, p, h, Some((a, b)), per);
                    let d = self.eval(t).dist(p);
                    // accept when the hint led to a near-exact foot point
                    if d < 1e-7 * (1.0 + p.norm()) {
                        return t;
                    }
                    let t2 = self.invert_global(p, a, b, per);
                    if self.eval(t2).dist(p) < d - 1e-12 {
                        return t2;
                    }
                    return t;
                }
                self.invert_global(p, a, b, per)
            }
        }
    }

    fn invert_global(&self, p: V3, a: f64, b: f64, per: Option<f64>) -> f64 {
        let samples: Vec<f64> = match self {
            Curve::BSpline(bc) => {
                let bp = bc.breakpoints();
                let k = (bc.p * 2).max(4);
                let mut v = Vec::new();
                for w in bp.windows(2) {
                    for i in 0..k {
                        v.push(w[0] + (w[1] - w[0]) * i as f64 / k as f64);
                    }
                }
                v.push(*bp.last().unwrap());
                v
            }
            Curve::Composite(s) => (0..=(s.len() * 16)).map(|i| i as f64 / 16.0).collect(),
            _ => {
                let (a, b) = if a.is_finite() && b.is_finite() {
                    (a, b)
                } else {
                    (-1e3, 1e3)
                };
                (0..=64).map(|i| a + (b - a) * i as f64 / 64.0).collect()
            }
        };
        let mut best = (f64::INFINITY, samples[0]);
        for &t in &samples {
            let d = self.eval(t).dist(p);
            if d < best.0 {
                best = (d, t);
            }
        }
        newton_curve(self, p, best.1, Some((a, b)), per)
    }
}

fn comp_index(n: usize, t: f64) -> (usize, f64) {
    let k = (t.floor().max(0.0) as usize).min(n - 1);
    (k, t - k as f64)
}

fn newton_curve(c: &Curve, p: V3, t0: f64, range: Option<(f64, f64)>, per: Option<f64>) -> f64 {
    let mut t = t0;
    let (lo, hi) = range.unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
    for _ in 0..30 {
        let (q, d1, d2) = c.eval_d(t);
        let r = q - p;
        let f = r.dot(d1);
        let fp = d1.norm2() + r.dot(d2);
        if fp.abs() < 1e-300 {
            break;
        }
        let mut dt = -f / fp;
        if fp <= 0.0 {
            dt = -f / d1.norm2().max(1e-300);
        }
        // limit the step to a fraction of the range to avoid flying off
        if lo.is_finite() && hi.is_finite() {
            let lim = (hi - lo) * 0.25;
            dt = dt.clamp(-lim, lim);
        }
        let mut nt = t + dt;
        if per.is_none() {
            nt = nt.clamp(lo, hi);
        }
        if (nt - t).abs() < 1e-14 * (1.0 + t.abs()) {
            t = nt;
            break;
        }
        t = nt;
    }
    t
}

#[derive(Clone, Debug)]
pub enum Surface {
    /// o + u x + v y
    Plane {
        f: Frame,
    },
    /// o + r(cos u x + sin u y) + v z
    Cylinder {
        f: Frame,
        r: f64,
    },
    /// o + (r + v tan a)(cos u x + sin u y) + v z
    Cone {
        f: Frame,
        r: f64,
        tan_a: f64,
    },
    /// o + r cos v (cos u x + sin u y) + r sin v z
    Sphere {
        f: Frame,
        r: f64,
    },
    /// o + (R + r cos v)(cos u x + sin u y) + r sin v z
    Torus {
        f: Frame,
        major: f64,
        minor: f64,
    },
    BSpline(Arc<BSurf>),
    /// Rotate curve(v) about the axis by angle u.
    Revolution {
        c: Curve,
        o: V3,
        axis: V3,
    },
    /// curve(u) + v * dir
    Extrusion {
        c: Curve,
        dir: V3,
    },
    /// basis + d * n
    Offset {
        basis: Arc<Surface>,
        d: f64,
    },
    /// (1-v) a(lerp(ra, u)) + v b(lerp(rb, u)), u, v in [0, 1] (IGES ruled surface)
    Ruled {
        a: Curve,
        b: Curve,
        ra: (f64, f64),
        rb: (f64, f64),
    },
}

#[inline]
fn rodrigues(w: V3, axis: V3, c: f64, s: f64) -> V3 {
    w * c + axis.cross(w) * s + axis * (axis.dot(w) * (1.0 - c))
}

impl Surface {
    pub fn eval(&self, u: f64, v: f64) -> V3 {
        match self {
            Surface::Plane { f } => f.o + f.x * u + f.y * v,
            Surface::Cylinder { f, r } => f.o + f.x * (r * u.cos()) + f.y * (r * u.sin()) + f.z * v,
            Surface::Cone { f, r, tan_a } => {
                let rr = r + v * tan_a;
                f.o + f.x * (rr * u.cos()) + f.y * (rr * u.sin()) + f.z * v
            }
            Surface::Sphere { f, r } => {
                let cv = v.cos();
                f.o + f.x * (r * cv * u.cos()) + f.y * (r * cv * u.sin()) + f.z * (r * v.sin())
            }
            Surface::Torus { f, major, minor } => {
                let rr = major + minor * v.cos();
                f.o + f.x * (rr * u.cos()) + f.y * (rr * u.sin()) + f.z * (minor * v.sin())
            }
            Surface::BSpline(b) => b.eval(u, v),
            Surface::Revolution { c, o, axis } => {
                let w = c.eval(v) - *o;
                *o + rodrigues(w, *axis, u.cos(), u.sin())
            }
            Surface::Extrusion { c, dir } => c.eval(u) + *dir * v,
            Surface::Ruled { a, b, ra, rb } => {
                let pa = a.eval(ra.0 + (ra.1 - ra.0) * u);
                let pb = b.eval(rb.0 + (rb.1 - rb.0) * u);
                pa * (1.0 - v) + pb * v
            }
            Surface::Offset { basis, d } => {
                let (p, su, sv) = basis.eval_d1(u, v);
                let n = su.cross(sv);
                if n.norm2() > 1e-300 {
                    p + n.normalized() * *d
                } else {
                    p + offset_normal_fallback(basis, u, v) * *d
                }
            }
        }
    }

    /// Point and first partial derivatives.
    pub fn eval_d1(&self, u: f64, v: f64) -> (V3, V3, V3) {
        match self {
            Surface::Plane { f } => (f.o + f.x * u + f.y * v, f.x, f.y),
            Surface::Cylinder { f, r } => {
                let (s, c) = u.sin_cos();
                let radial = f.x * c + f.y * s;
                (f.o + radial * *r + f.z * v, (f.y * c - f.x * s) * *r, f.z)
            }
            Surface::Cone { f, r, tan_a } => {
                let (s, c) = u.sin_cos();
                let radial = f.x * c + f.y * s;
                let rr = r + v * tan_a;
                (
                    f.o + radial * rr + f.z * v,
                    (f.y * c - f.x * s) * rr,
                    radial * *tan_a + f.z,
                )
            }
            Surface::Sphere { f, r } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let radial = f.x * cu + f.y * su;
                (
                    f.o + radial * (r * cv) + f.z * (r * sv),
                    (f.y * cu - f.x * su) * (r * cv),
                    radial * (-r * sv) + f.z * (r * cv),
                )
            }
            Surface::Torus { f, major, minor } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let radial = f.x * cu + f.y * su;
                let rr = major + minor * cv;
                (
                    f.o + radial * rr + f.z * (minor * sv),
                    (f.y * cu - f.x * su) * rr,
                    radial * (-minor * sv) + f.z * (minor * cv),
                )
            }
            Surface::BSpline(b) => b.eval_d1(u, v),
            Surface::Revolution { c, o, axis } => {
                let (q, dq, _) = c.eval_d(v);
                let (s, cs) = u.sin_cos();
                let p = *o + rodrigues(q - *o, *axis, cs, s);
                (p, axis.cross(p - *o), rodrigues(dq, *axis, cs, s))
            }
            Surface::Extrusion { c, dir } => {
                let (q, dq, _) = c.eval_d(u);
                (q + *dir * v, dq, *dir)
            }
            Surface::Ruled { a, b, ra, rb } => {
                let (pa, da, _) = a.eval_d(ra.0 + (ra.1 - ra.0) * u);
                let (pb, db, _) = b.eval_d(rb.0 + (rb.1 - rb.0) * u);
                (
                    pa * (1.0 - v) + pb * v,
                    da * ((ra.1 - ra.0) * (1.0 - v)) + db * ((rb.1 - rb.0) * v),
                    pb - pa,
                )
            }
            Surface::Offset { .. } => {
                let p = self.eval(u, v);
                let h = 1e-6;
                let pu = (self.eval(u + h, v) - self.eval(u - h, v)) / (2.0 * h);
                let pv = (self.eval(u, v + h) - self.eval(u, v - h)) / (2.0 * h);
                (p, pu, pv)
            }
        }
    }

    /// Unit normal (du x dv), falling back to a nearby point at singularities.
    pub fn normal(&self, u: f64, v: f64) -> V3 {
        let (_, su, sv) = self.eval_d1(u, v);
        let n = su.cross(sv);
        if n.norm2() > 1e-24 * (su.norm2() + sv.norm2() + 1e-300).powi(2) && n.norm2() > 1e-300 {
            return n.normalized();
        }
        // singular point: sample a small step inside
        for (du, dv) in [
            (1e-5, 0.0),
            (0.0, 1e-5),
            (0.0, -1e-5),
            (-1e-5, 0.0),
            (1e-5, 1e-5),
            (-1e-5, -1e-5),
        ] {
            let (_, a, b) = self.eval_d1(u + du, v + dv);
            let n = a.cross(b);
            if n.norm2() > 1e-300 {
                return n.normalized();
            }
        }
        V3::Z
    }

    pub fn period_u(&self) -> Option<f64> {
        match self {
            Surface::Cylinder { .. }
            | Surface::Cone { .. }
            | Surface::Sphere { .. }
            | Surface::Torus { .. }
            | Surface::Revolution { .. } => Some(TAU),
            Surface::BSpline(b) => b.per_u,
            Surface::Extrusion { c, .. } => c.period(),
            Surface::Offset { basis, .. } => basis.period_u(),
            Surface::Plane { .. } => None,
            Surface::Ruled { a, b, ra, rb } => {
                let pa = a.eval(ra.0);
                let pa1 = a.eval(ra.1);
                let pb = b.eval(rb.0);
                let pb1 = b.eval(rb.1);
                let size = pa.dist(pb).max(pa.dist(pa1)).max(1e-9);
                if pa.dist(pa1) < 1e-9 * size && pb.dist(pb1) < 1e-9 * size {
                    Some(1.0)
                } else {
                    None
                }
            }
        }
    }
    pub fn period_v(&self) -> Option<f64> {
        match self {
            Surface::Torus { .. } => Some(TAU),
            Surface::BSpline(b) => b.per_v,
            Surface::Revolution { c, .. } => c.period(),
            Surface::Offset { basis, .. } => basis.period_v(),
            _ => None,
        }
    }

    /// Parameter domain (possibly infinite) used to clamp inversions.
    pub fn domain(&self) -> (f64, f64, f64, f64) {
        let inf = f64::INFINITY;
        match self {
            Surface::Plane { .. } => (-inf, inf, -inf, inf),
            Surface::Cylinder { .. } | Surface::Cone { .. } => (-inf, inf, -inf, inf),
            Surface::Sphere { .. } => (-inf, inf, -PI / 2.0, PI / 2.0),
            Surface::Torus { .. } => (-inf, inf, -inf, inf),
            Surface::BSpline(b) => {
                let (a, c) = b.range_u();
                let (d, e) = b.range_v();
                (a, c, d, e)
            }
            Surface::Revolution { c, .. } => {
                let (a, b) = c.range();
                (-inf, inf, a, b)
            }
            Surface::Extrusion { c, .. } => {
                let (a, b) = c.range();
                (a, b, -inf, inf)
            }
            Surface::Offset { basis, .. } => basis.domain(),
            Surface::Ruled { .. } => (0.0, 1.0, 0.0, 1.0),
        }
    }

    /// Closest (u, v) to `p`. Analytic surfaces use closed forms; others Newton iteration seeded
    /// by `hint` and/or a sampled grid. Periodic parameters are returned unwrapped near the hint.
    pub fn invert(&self, p: V3, hint: Option<V2>) -> V2 {
        let r = match self {
            Surface::Plane { f } => {
                let l = f.to_local(p);
                v2(l.x, l.y)
            }
            Surface::Cylinder { f, .. } => {
                let l = f.to_local(p);
                v2(l.y.atan2(l.x), l.z)
            }
            Surface::Cone { f, r, tan_a } => {
                let l = f.to_local(p);
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                let v = ((rho - r) * tan_a + l.z) / (1.0 + tan_a * tan_a);
                // the point might be on the far nappe; check the sign of the radius
                let rr = r + v * tan_a;
                let u = if rr >= 0.0 {
                    l.y.atan2(l.x)
                } else {
                    (-l.y).atan2(-l.x)
                };
                v2(u, v)
            }
            Surface::Sphere { f, .. } => {
                let l = f.to_local(p);
                v2(l.y.atan2(l.x), l.z.atan2((l.x * l.x + l.y * l.y).sqrt()))
            }
            Surface::Torus { f, major, .. } => {
                let l = f.to_local(p);
                let rho = (l.x * l.x + l.y * l.y).sqrt();
                v2(l.y.atan2(l.x), l.z.atan2(rho - major))
            }
            Surface::Offset { basis, .. } => basis.invert(p, hint),
            _ => self.invert_numeric(p, hint),
        };
        // Bring periodic parameters near the hint.
        let mut r = r;
        if let Some(h) = hint {
            if let Some(pu) = self.period_u() {
                r.u = unwrap_near(r.u, h.u, pu);
            }
            if let Some(pv) = self.period_v() {
                r.v = unwrap_near(r.v, h.v, pv);
            }
        }
        r
    }

    fn invert_numeric(&self, p: V3, hint: Option<V2>) -> V2 {
        let tol = 1e-7 * (1.0 + p.norm());
        let mut best: Option<(f64, V2)> = None;
        if let Some(h) = hint {
            let uv = self.newton(p, h);
            let d = self.eval(uv.u, uv.v).dist(p);
            if d < tol {
                return uv;
            }
            best = Some((d, uv));
        }
        for seed in self.seeds(p) {
            let uv = self.newton(p, seed);
            let d = self.eval(uv.u, uv.v).dist(p);
            if best.map(|b| d < b.0).unwrap_or(true) {
                best = Some((d, uv));
            }
            if d < tol {
                break;
            }
        }
        best.map(|b| b.1).unwrap_or_default()
    }

    /// Candidate starting points for Newton inversion, best first.
    fn seeds(&self, p: V3) -> Vec<V2> {
        match self {
            Surface::Extrusion { c, dir } => {
                // project out the extrusion direction, invert on the curve
                let dn = dir.normalized();
                let proj = |q: V3| q - dn * q.dot(dn);
                let (a, b) = c.range();
                let (a, b) = if a.is_finite() { (a, b) } else { (-1e3, 1e3) };
                let n = 64;
                let pp = proj(p);
                let mut cands: Vec<(f64, f64)> = (0..=n)
                    .map(|i| {
                        let t = a + (b - a) * i as f64 / n as f64;
                        (proj(c.eval(t)).dist(pp), t)
                    })
                    .collect();
                cands.sort_by(|x, y| x.0.total_cmp(&y.0));
                cands
                    .iter()
                    .take(3)
                    .map(|&(_, t)| {
                        let v = (p - c.eval(t)).dot(*dir) / dir.norm2();
                        v2(t, v)
                    })
                    .collect()
            }
            Surface::Revolution { c, o, axis } => {
                let (a, b) = c.range();
                let (a, b) = if a.is_finite() { (a, b) } else { (-1e3, 1e3) };
                // meridian coordinates (radius, height)
                let mer = |q: V3| {
                    let w = q - *o;
                    let h = w.dot(*axis);
                    ((w - *axis * h).norm(), h)
                };
                let (pr, ph) = mer(p);
                let n = 96;
                let mut cands: Vec<(f64, f64)> = (0..=n)
                    .map(|i| {
                        let t = a + (b - a) * i as f64 / n as f64;
                        let (r, h) = mer(c.eval(t));
                        (((r - pr).powi(2) + (h - ph).powi(2)).sqrt(), t)
                    })
                    .collect();
                cands.sort_by(|x, y| x.0.total_cmp(&y.0));
                cands
                    .iter()
                    .take(3)
                    .map(|&(_, t)| {
                        let q = c.eval(t) - *o;
                        let qr = q - *axis * q.dot(*axis);
                        let w = p - *o;
                        let wr = w - *axis * w.dot(*axis);
                        let ang = if qr.norm2() > 1e-300 && wr.norm2() > 1e-300 {
                            qr.cross(wr).dot(*axis).atan2(qr.dot(wr))
                        } else {
                            0.0
                        };
                        v2(ang, t)
                    })
                    .collect()
            }
            Surface::BSpline(bs) => {
                let bu = bs.breakpoints_u();
                let bv = bs.breakpoints_v();
                let su = sample_params(&bu, bs.pu, 48);
                let sv = sample_params(&bv, bs.pv, 48);
                let mut cands: Vec<(f64, V2)> = Vec::with_capacity(su.len() * sv.len());
                for &u in &su {
                    for &v in &sv {
                        cands.push((bs.eval(u, v).dist(p), v2(u, v)));
                    }
                }
                cands.sort_by(|x, y| x.0.total_cmp(&y.0));
                cands.iter().take(4).map(|c| c.1).collect()
            }
            Surface::Ruled { .. } => {
                let mut cands: Vec<(f64, V2)> = Vec::new();
                for i in 0..=32 {
                    for j in 0..=8 {
                        let uv = v2(i as f64 / 32.0, j as f64 / 8.0);
                        cands.push((self.eval(uv.u, uv.v).dist(p), uv));
                    }
                }
                cands.sort_by(|x, y| x.0.total_cmp(&y.0));
                cands.iter().take(3).map(|c| c.1).collect()
            }
            _ => vec![v2(0.0, 0.0)],
        }
    }

    fn newton(&self, p: V3, start: V2) -> V2 {
        let (u0, u1, v0, v1) = self.domain();
        let pu = self.period_u();
        let pv = self.period_v();
        let mut uv = start;
        let mut last_d = f64::INFINITY;
        for _ in 0..40 {
            let (q, su, sv) = self.eval_d1(uv.u, uv.v);
            let r = q - p;
            let d = r.norm();
            let a = su.norm2();
            let b = su.dot(sv);
            let c = sv.norm2();
            let g0 = -r.dot(su);
            let g1 = -r.dot(sv);
            let det = a * c - b * b;
            let (mut du, mut dv) = if det.abs() > 1e-30 * (a * c).max(1e-300) {
                ((g0 * c - g1 * b) / det, (a * g1 - b * g0) / det)
            } else if a > c {
                (g0 / a.max(1e-300), 0.0)
            } else {
                (0.0, g1 / c.max(1e-300))
            };
            // damping for robustness
            if d > last_d * 1.5 {
                du *= 0.5;
                dv *= 0.5;
            }
            last_d = last_d.min(d);
            let lim_u = if u0.is_finite() && u1.is_finite() {
                (u1 - u0) * 0.3
            } else {
                f64::INFINITY
            };
            let lim_v = if v0.is_finite() && v1.is_finite() {
                (v1 - v0) * 0.3
            } else {
                f64::INFINITY
            };
            du = du.clamp(-lim_u, lim_u);
            dv = dv.clamp(-lim_v, lim_v);
            let mut nu = uv.u + du;
            let mut nv = uv.v + dv;
            if pu.is_none() && u0.is_finite() {
                nu = nu.clamp(u0, u1);
            }
            if pv.is_none() && v0.is_finite() {
                nv = nv.clamp(v0, v1);
            }
            let moved = (nu - uv.u).abs() + (nv - uv.v).abs();
            uv = v2(nu, nv);
            if moved < 1e-15 * (1.0 + uv.u.abs() + uv.v.abs()) {
                break;
            }
        }
        uv
    }

    /// Is the surface singular (a pole) at this point, and in which parameter?
    /// Returns (u_degenerate, v_degenerate): u_degenerate means moving in u doesn't move the point.
    pub fn singular_at(&self, uv: V2, scale: f64) -> (bool, bool) {
        let (_, su, sv) = self.eval_d1(uv.u, uv.v);
        let eps = 1e-7 * scale.max(1e-9);
        (su.norm() < eps, sv.norm() < eps)
    }

    /// Parameter values (of v when `of_v`, else of u) where the surface collapses to a point
    /// along the other direction (poles, apexes, collapsed boundary rows).
    pub fn singular_params(&self, of_v: bool) -> Vec<f64> {
        match self {
            Surface::Sphere { .. } if of_v => vec![-PI / 2.0, PI / 2.0],
            Surface::Cone { r, tan_a, .. } if of_v && tan_a.abs() > 1e-12 => vec![-r / tan_a],
            Surface::Offset { basis, .. } => basis.singular_params(of_v),
            Surface::BSpline(_)
            | Surface::Revolution { .. }
            | Surface::Extrusion { .. }
            | Surface::Ruled { .. } => {
                let (u0, u1, v0, v1) = self.domain();
                let (a, b, c, d) = if of_v {
                    (v0, v1, u0, u1)
                } else {
                    (u0, u1, v0, v1)
                };
                if !(a.is_finite() && b.is_finite()) {
                    return vec![];
                }
                let (c, d) = if c.is_finite() && d.is_finite() {
                    (c, d)
                } else {
                    (0.0, TAU)
                };
                let mut out = vec![];
                for t in [a, b] {
                    let pts: Vec<V3> = (0..=8)
                        .map(|k| {
                            let w = c + (d - c) * k as f64 / 8.0;
                            if of_v {
                                self.eval(w, t)
                            } else {
                                self.eval(t, w)
                            }
                        })
                        .collect();
                    let len: f64 = pts.windows(2).map(|x| x[0].dist(x[1])).sum();
                    let mid = if of_v {
                        self.eval(0.5 * (c + d), 0.5 * (a + b))
                    } else {
                        self.eval(0.5 * (a + b), 0.5 * (c + d))
                    };
                    let size = pts[0].dist(mid).max(1e-12);
                    if len < 1e-9 * size {
                        out.push(t);
                    }
                }
                out
            }
            _ => vec![],
        }
    }

    pub fn kind(&self) -> &'static str {
        match self {
            Surface::Plane { .. } => "plane",
            Surface::Cylinder { .. } => "cylinder",
            Surface::Cone { .. } => "cone",
            Surface::Sphere { .. } => "sphere",
            Surface::Torus { .. } => "torus",
            Surface::BSpline(_) => "bspline",
            Surface::Revolution { .. } => "revolution",
            Surface::Extrusion { .. } => "extrusion",
            Surface::Offset { .. } => "offset",
            Surface::Ruled { .. } => "ruled",
        }
    }
}

fn offset_normal_fallback(basis: &Surface, u: f64, v: f64) -> V3 {
    basis.normal(u, v)
}

fn sample_params(bp: &[f64], p: usize, cap: usize) -> Vec<f64> {
    let spans = bp.len() - 1;
    let per = ((cap / spans.max(1)).max(2)).min(p * 3 + 2);
    let mut v = Vec::new();
    for w in bp.windows(2) {
        for i in 0..per {
            v.push(w[0] + (w[1] - w[0]) * i as f64 / per as f64);
        }
    }
    v.push(*bp.last().unwrap());
    if v.len() > cap * 2 {
        let step = v.len() as f64 / (cap * 2) as f64;
        v = (0..cap * 2)
            .map(|i| v[(i as f64 * step) as usize])
            .chain(std::iter::once(*bp.last().unwrap()))
            .collect();
    }
    v
}

/// A B-spline surface is treated as periodic in a direction when its two boundary iso-curves
/// in that direction coincide (closed surface).
/// Mark the closed directions of a B-spline surface (call once after construction).
pub fn init_bspline_periods(b: &mut BSurf) {
    b.per_u = bspline_closed(b, true);
    b.per_v = bspline_closed(b, false);
}

fn bspline_closed(b: &BSurf, in_u: bool) -> Option<f64> {
    let (n_a, n_b) = if in_u { (b.nu, b.nv) } else { (b.nv, b.nu) };
    let bb = b.cw.iter().fold(Aabb::EMPTY, |mut bb, c| {
        bb.add(v3(c[0], c[1], c[2]) / c[3]);
        bb
    });
    let tol = 1e-7 * (1.0 + bb.diag());
    for k in 0..n_b {
        let (first, last) = if in_u {
            (b.ctrl(0, k), b.ctrl(n_a - 1, k))
        } else {
            (b.ctrl(k, 0), b.ctrl(k, n_a - 1))
        };
        if first.dist(last) > tol {
            return None;
        }
    }
    // also require the end knots to be clamped (so the boundary is the end control row)
    let (a, e) = if in_u { b.range_u() } else { b.range_v() };
    // verify by sampling the boundary iso-curves
    for i in 0..=8 {
        let t = i as f64 / 8.0;
        let (p0, p1) = if in_u {
            let (v0, v1) = b.range_v();
            let v = v0 + (v1 - v0) * t;
            (b.eval(a, v), b.eval(e, v))
        } else {
            let (u0, u1) = b.range_u();
            let u = u0 + (u1 - u0) * t;
            (b.eval(u, a), b.eval(u, e))
        };
        if p0.dist(p1) > tol * 10.0 {
            return None;
        }
    }
    Some(e - a)
}

fn xf_frame(x: &Xform, f: &Frame) -> Frame {
    let o = x.point(f.o);
    let z = x.vector(f.z);
    let xd = x.vector(f.x);
    Frame::new(o, Some(z), Some(xd))
}

impl Curve {
    /// Apply an affine transform (rigid motions and uniform scale are exact).
    pub fn transformed(&self, x: &Xform) -> Curve {
        let s = x.det3().abs().cbrt();
        match self {
            Curve::Line { p, d } => Curve::Line {
                p: x.point(*p),
                d: x.vector(*d),
            },
            Curve::Circle { f, r } => Curve::Circle {
                f: xf_frame(x, f),
                r: r * s,
            },
            Curve::Ellipse { f, a, b } => Curve::Ellipse {
                f: xf_frame(x, f),
                a: a * s,
                b: b * s,
            },
            Curve::Hyperbola { f, a, b } => Curve::Hyperbola {
                f: xf_frame(x, f),
                a: a * s,
                b: b * s,
            },
            Curve::Parabola { f, focal } => Curve::Parabola {
                f: xf_frame(x, f),
                focal: focal * s,
            },
            Curve::BSpline(b) => {
                let mut nb = (**b).clone();
                for c in nb.cw.iter_mut() {
                    let w = c[3];
                    let p = x.point(v3(c[0], c[1], c[2]) / w);
                    *c = [p.x * w, p.y * w, p.z * w, w];
                }
                Curve::BSpline(Arc::new(nb))
            }
            Curve::Polyline(p) => {
                Curve::Polyline(Arc::new(p.iter().map(|q| x.point(*q)).collect()))
            }
            Curve::Composite(segs) => Curve::Composite(Arc::new(
                segs.iter()
                    .map(|(c, a, b)| (c.transformed(x), *a, *b))
                    .collect(),
            )),
            Curve::OnSurface { s: srf, c } => Curve::OnSurface {
                s: Arc::new(srf.transformed(x)),
                c: c.clone(),
            },
            Curve::Offset3d {
                basis,
                dist,
                refdir,
            } => Curve::Offset3d {
                basis: Box::new(basis.transformed(x)),
                dist: dist * s,
                refdir: x.vector(*refdir).normalized(),
            },
        }
    }
}

impl Surface {
    pub fn transformed(&self, x: &Xform) -> Surface {
        let s = x.det3().abs().cbrt();
        match self {
            Surface::Plane { f } => Surface::Plane { f: xf_frame(x, f) },
            Surface::Cylinder { f, r } => Surface::Cylinder {
                f: xf_frame(x, f),
                r: r * s,
            },
            Surface::Cone { f, r, tan_a } => Surface::Cone {
                f: xf_frame(x, f),
                r: r * s,
                tan_a: *tan_a,
            },
            Surface::Sphere { f, r } => Surface::Sphere {
                f: xf_frame(x, f),
                r: r * s,
            },
            Surface::Torus { f, major, minor } => Surface::Torus {
                f: xf_frame(x, f),
                major: major * s,
                minor: minor * s,
            },
            Surface::BSpline(b) => {
                let mut nb = (**b).clone();
                for c in nb.cw.iter_mut() {
                    let w = c[3];
                    let p = x.point(v3(c[0], c[1], c[2]) / w);
                    *c = [p.x * w, p.y * w, p.z * w, w];
                }
                Surface::BSpline(Arc::new(nb))
            }
            Surface::Revolution { c, o, axis } => Surface::Revolution {
                c: c.transformed(x),
                o: x.point(*o),
                axis: x.vector(*axis).normalized(),
            },
            Surface::Extrusion { c, dir } => Surface::Extrusion {
                c: c.transformed(x),
                dir: x.vector(*dir),
            },
            Surface::Offset { basis, d } => Surface::Offset {
                basis: Arc::new(basis.transformed(x)),
                d: d * s,
            },
            Surface::Ruled { a, b, ra, rb } => Surface::Ruled {
                a: a.transformed(x),
                b: b.transformed(x),
                ra: *ra,
                rb: *rb,
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn analytic_inversions_round_trip() {
        let f = Frame::new(
            v3(1.0, 2.0, 3.0),
            Some(v3(0.3, 0.2, 1.0)),
            Some(v3(1.0, 0.0, 0.0)),
        );
        let surfs = vec![
            Surface::Plane { f },
            Surface::Cylinder { f, r: 2.5 },
            Surface::Cone {
                f,
                r: 2.0,
                tan_a: 0.4,
            },
            Surface::Sphere { f, r: 3.0 },
            Surface::Torus {
                f,
                major: 5.0,
                minor: 1.5,
            },
        ];
        for s in &surfs {
            for &(u, v) in &[(0.3, 0.2), (2.0, -0.5), (-1.0, 1.1)] {
                let p = s.eval(u, v);
                let uv = s.invert(p, Some(v2(u, v)));
                assert!(
                    s.eval(uv.u, uv.v).dist(p) < 1e-9,
                    "{} {u} {v} -> {:?}",
                    s.kind(),
                    uv
                );
                let (_, su, sv) = s.eval_d1(u, v);
                let h = 1e-6;
                let fu = (s.eval(u + h, v) - s.eval(u - h, v)) / (2.0 * h);
                let fv = (s.eval(u, v + h) - s.eval(u, v - h)) / (2.0 * h);
                assert!(
                    (fu - su).norm() < 1e-5 && (fv - sv).norm() < 1e-5,
                    "{}",
                    s.kind()
                );
            }
        }
    }
    #[test]
    fn revolution_inversion() {
        let c = Curve::Line {
            p: v3(2.0, 0.0, 0.0),
            d: v3(0.5, 0.0, 1.0),
        };
        let s = Surface::Revolution {
            c,
            o: V3::ZERO,
            axis: V3::Z,
        };
        for &(u, v) in &[(0.3, 0.2), (2.0, 1.5), (-2.5, 0.7)] {
            let p = s.eval(u, v);
            let uv = s.invert(p, None);
            assert!(s.eval(uv.u, uv.v).dist(p) < 1e-8, "{u} {v} -> {uv:?}");
        }
    }
}
