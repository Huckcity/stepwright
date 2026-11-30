//! IGES 5.3 reader: manifold solid B-reps (186/514/510/508/504/502), trimmed surfaces
//! (144/142/143) and untrimmed surfaces, with their curve and surface geometry, transformation
//! matrices (124), units and colours (314).

use crate::geom::{Curve, Surface};
use crate::math::*;
use crate::model::*;
use crate::nurbs::{BCurve, BSurf};
use crate::Error;
use std::collections::HashMap;
use std::sync::Arc;

#[derive(Clone, Debug)]
struct De {
    ty: i32,
    xform: i64,
    status: String,
    color: i64,
    form: i32,
}

#[derive(Clone, Debug)]
enum P {
    Num(f64),
    Str(String),
}

impl P {
    fn f(&self) -> f64 {
        match self {
            P::Num(x) => *x,
            P::Str(_) => 0.0,
        }
    }
    fn i(&self) -> i64 {
        self.f().round() as i64
    }
}

struct Iges {
    des: HashMap<i64, De>,
    params: HashMap<i64, Vec<P>>,
    order: Vec<i64>,
    mm_per_unit: f64,
}

fn split_sections(bytes: &[u8]) -> (String, String, String) {
    let text = String::from_utf8_lossy(bytes);
    let mut g = String::new();
    let mut d = String::new();
    let mut p = String::new();
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.len() < 73 {
            continue;
        }
        let b = line.as_bytes();
        let sec = b[72];
        match sec {
            b'G' => g.push_str(&line[..72]),
            b'D' => {
                d.push_str(&line[..72.min(line.len())]);
                d.push('\n');
            }
            b'P' => {
                // data in columns 1-64, DE back-pointer in 66-72
                p.push_str(&line[..64.min(line.len())]);
                p.push('\u{1}');
                p.push_str(line[64..72.min(line.len())].trim());
                p.push('\n');
            }
            _ => {}
        }
    }
    (g, d, p)
}

/// Tokenise free-format parameter data with Hollerith strings.
fn tokenize(s: &str, delim: char, rec: char) -> Vec<P> {
    let mut out = Vec::new();
    let chars: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut cur = String::new();
    let push = |cur: &mut String, out: &mut Vec<P>| {
        let t = cur.trim();
        if t.is_empty() {
            out.push(P::Num(0.0));
        } else {
            let t2 = t.replace(['D', 'd'], "E");
            out.push(match t2.parse::<f64>() {
                Ok(v) => P::Num(v),
                Err(_) => P::Str(t.to_string()),
            });
        }
        cur.clear();
    };
    while i < chars.len() {
        let c = chars[i];
        if c == delim {
            push(&mut cur, &mut out);
            i += 1;
            continue;
        }
        if c == rec {
            push(&mut cur, &mut out);
            break;
        }
        if c == 'H' && !cur.trim().is_empty() && cur.trim().chars().all(|x| x.is_ascii_digit()) {
            let n: usize = cur.trim().parse().unwrap_or(0);
            let st = i + 1;
            let en = (st + n).min(chars.len());
            let sv: String = chars[st..en].iter().collect();
            out.push(P::Str(sv));
            cur.clear();
            i = en;
            // skip to the next delimiter
            while i < chars.len() && chars[i] != delim && chars[i] != rec {
                i += 1;
            }
            if i < chars.len() && chars[i] == rec {
                break;
            }
            i += 1;
            continue;
        }
        cur.push(c);
        i += 1;
    }
    out
}

fn parse(bytes: &[u8]) -> Result<Iges, Error> {
    let (g, d, p) = split_sections(bytes);
    if d.is_empty() {
        return Err(Error::Parse("IGES: no directory entries".into()));
    }
    // global section: delimiters may be redefined in the first two fields
    let gb: Vec<char> = g.chars().collect();
    let mut delim = ',';
    let mut rec = ';';
    if gb.len() >= 3 && gb[0] == '1' && gb[1] == 'H' {
        delim = gb[2];
        if gb.len() >= 7 && gb[4] == '1' && gb[5] == 'H' {
            rec = gb[6];
        }
    }
    let gp = tokenize(&g, delim, rec);
    let unit_flag = gp.get(13).map(|x| x.i()).unwrap_or(2);
    let scale = gp
        .get(12)
        .map(|x| x.f())
        .filter(|x| *x > 0.0)
        .unwrap_or(1.0);
    let unit_name = match gp.get(14) {
        Some(P::Str(s)) => s.to_ascii_uppercase(),
        _ => String::new(),
    };
    let mm = match unit_flag {
        1 => 25.4,
        2 => 1.0,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1_000_000.0,
        8 => 0.0254,
        9 => 0.001,
        10 => 10.0,
        11 => 0.0000254,
        _ => match unit_name.as_str() {
            "IN" | "INCH" => 25.4,
            "FT" => 304.8,
            "M" => 1000.0,
            "CM" => 10.0,
            _ => 1.0,
        },
    } / scale;
    // directory entries: pairs of lines
    let lines: Vec<&str> = d.lines().collect();
    let mut des = HashMap::new();
    let mut order = Vec::new();
    let fld = |l: &str, k: usize| -> String {
        l.get(k * 8..(k * 8 + 8).min(l.len()))
            .unwrap_or("")
            .trim()
            .to_string()
    };
    let mut i = 0;
    while i + 1 < lines.len() {
        let (a, b) = (lines[i], lines[i + 1]);
        let de_num = (i + 1) as i64;
        let ty: i32 = fld(a, 0).parse().unwrap_or(0);
        let pstart: usize = fld(a, 1).parse().unwrap_or(0);
        let xform: i64 = fld(a, 6).parse().unwrap_or(0);
        let status = fld(a, 8);
        let color: i64 = fld(b, 2).parse().unwrap_or(0);
        let form: i32 = fld(b, 4).parse().unwrap_or(0);
        let _ = pstart;
        des.insert(
            de_num,
            De {
                ty,
                xform,
                status,
                color,
                form,
            },
        );
        order.push(de_num);
        i += 2;
    }
    // parameter data grouped by DE back-pointer
    let mut chunks: HashMap<i64, String> = HashMap::new();
    for line in p.lines() {
        let mut it = line.splitn(2, '\u{1}');
        let data = it.next().unwrap_or("");
        let de: i64 = it.next().unwrap_or("").trim().parse().unwrap_or(0);
        chunks.entry(de).or_default().push_str(data);
    }
    let mut params = HashMap::new();
    for (de, s) in chunks {
        let toks = tokenize(&s, delim, rec);
        params.insert(de, toks);
    }
    Ok(Iges {
        des,
        params,
        order,
        mm_per_unit: mm,
    })
}

struct Dec<'a> {
    ig: &'a Iges,
    curves: HashMap<i64, Option<Curve>>,
    surfaces: HashMap<i64, Option<Arc<Surface>>>,
    xforms: HashMap<i64, Xform>,
    warnings: Vec<String>,
}

impl<'a> Dec<'a> {
    fn p(&self, de: i64) -> &'a [P] {
        self.ig.params.get(&de).map(|v| &v[..]).unwrap_or(&[])
    }
    fn ty(&self, de: i64) -> i32 {
        self.ig.des.get(&de).map(|d| d.ty).unwrap_or(0)
    }
    fn form(&self, de: i64) -> i32 {
        self.ig.des.get(&de).map(|d| d.form).unwrap_or(0)
    }
    /// Transformation of an entity (124 chains).
    fn xform_of(&mut self, de: i64) -> Xform {
        let t = self.ig.des.get(&de).map(|d| d.xform).unwrap_or(0);
        if t <= 0 {
            return Xform::IDENTITY;
        }
        self.matrix(t, 0)
    }
    fn matrix(&mut self, de: i64, depth: usize) -> Xform {
        if let Some(x) = self.xforms.get(&de) {
            return *x;
        }
        let q = self.p(de);
        let g = |k: usize| q.get(k).map(|x| x.f()).unwrap_or(0.0);
        let x = Xform {
            m: [
                [g(1), g(2), g(3), g(4)],
                [g(5), g(6), g(7), g(8)],
                [g(9), g(10), g(11), g(12)],
            ],
        };
        let x = if x.det3().abs() < 1e-30 {
            Xform::IDENTITY
        } else {
            x
        };
        let parent = self.ig.des.get(&de).map(|d| d.xform).unwrap_or(0);
        let x = if parent > 0 && parent != de && depth < 16 {
            self.matrix(parent, depth + 1).then_after(&x)
        } else {
            x
        };
        self.xforms.insert(de, x);
        x
    }
    fn point(&self, de: i64) -> Option<V3> {
        let q = self.p(de);
        if q.len() < 4 {
            return None;
        }
        Some(v3(q[1].f(), q[2].f(), q[3].f()))
    }
    fn dir(&self, de: i64) -> Option<V3> {
        let q = self.p(de);
        if q.len() < 4 {
            return None;
        }
        Some(v3(q[1].f(), q[2].f(), q[3].f()))
    }

    // ------------------------------------------------------------ curves

    fn curve(&mut self, de: i64) -> Option<Curve> {
        if de <= 0 {
            return None;
        }
        if let Some(c) = self.curves.get(&de) {
            return c.clone();
        }
        let c = self.curve_raw(de, 0).map(|c| {
            let x = self.xform_of(de);
            if x.is_identity() {
                c
            } else {
                c.transformed(&x)
            }
        });
        self.curves.insert(de, c.clone());
        c
    }

    fn curve_raw(&mut self, de: i64, depth: usize) -> Option<Curve> {
        if depth > 8 {
            return None;
        }
        let q = self.p(de).to_vec();
        let g = |k: usize| q.get(k).map(|x| x.f()).unwrap_or(0.0);
        match self.ty(de) {
            110 => {
                let a = v3(g(1), g(2), g(3));
                let b = v3(g(4), g(5), g(6));
                Some(Curve::Line { p: a, d: b - a })
            }
            100 => {
                let zt = g(1);
                let c = v3(g(2), g(3), zt);
                let s = v3(g(4), g(5), zt);
                let r = c.dist(s);
                let f = Frame::new(c, Some(V3::Z), Some(V3::X));
                Some(Curve::Circle { f, r })
            }
            104 => {
                // conic in standard position: A x^2 + B xy + C y^2 + D x + E y + F = 0
                let (a, b, c, f) = (g(1), g(2), g(3), g(6));
                let zt = g(7);
                let fr = Frame::new(v3(0.0, 0.0, zt), Some(V3::Z), Some(V3::X));
                match self.form(de) {
                    1 if a * f < 0.0 && c * f < 0.0 && b.abs() < 1e-12 => {
                        let ra = (-f / a).sqrt();
                        let rb = (-f / c).sqrt();
                        Some(Curve::Ellipse {
                            f: fr,
                            a: ra,
                            b: rb,
                        })
                    }
                    2 if b.abs() < 1e-12 => {
                        let (ra, rb) = if -f / a > 0.0 {
                            ((-f / a).sqrt(), (f / c).abs().sqrt())
                        } else {
                            ((f / c).abs().sqrt(), (-f / a).abs().sqrt())
                        };
                        Some(Curve::Hyperbola {
                            f: fr,
                            a: ra,
                            b: rb,
                        })
                    }
                    3 => {
                        // y^2 = 4 p x form: A=0, C=1, D=-4p
                        let d = g(4);
                        if c.abs() > 1e-12 {
                            Some(Curve::Parabola {
                                f: fr,
                                focal: (-d / (4.0 * c)).abs(),
                            })
                        } else {
                            None
                        }
                    }
                    _ => {
                        self.warnings
                            .push(format!("IGES 104 form {} unsupported", self.form(de)));
                        None
                    }
                }
            }
            102 => {
                let n = g(1) as usize;
                let mut segs = Vec::new();
                for k in 0..n {
                    let sub = q.get(2 + k).map(|x| x.i()).unwrap_or(0);
                    if let Some(c) = self.curve(sub) {
                        let (a, b) = self.natural_range(sub, &c);
                        segs.push((c, a, b));
                    }
                }
                if segs.is_empty() {
                    None
                } else {
                    Some(Curve::Composite(Arc::new(segs)))
                }
            }
            106 => {
                let ip = g(1) as i64;
                let n = g(2) as usize;
                let mut pts = Vec::with_capacity(n);
                match ip {
                    1 => {
                        let zt = g(3);
                        for k in 0..n {
                            pts.push(v3(g(4 + 2 * k), g(5 + 2 * k), zt));
                        }
                    }
                    2 => {
                        for k in 0..n {
                            pts.push(v3(g(3 + 3 * k), g(4 + 3 * k), g(5 + 3 * k)));
                        }
                    }
                    3 => {
                        for k in 0..n {
                            pts.push(v3(g(3 + 6 * k), g(4 + 6 * k), g(5 + 6 * k)));
                        }
                    }
                    _ => return None,
                }
                if pts.len() < 2 {
                    return None;
                }
                Some(Curve::Polyline(Arc::new(pts)))
            }
            126 => {
                let k = g(1) as usize;
                let m = g(2) as usize;
                let n = k + 1;
                let nk = k + m + 2;
                let base = 7;
                let knots: Vec<f64> = (0..nk).map(|i| g(base + i)).collect();
                let w: Vec<f64> = (0..n).map(|i| g(base + nk + i)).collect();
                let cp: Vec<V3> = (0..n)
                    .map(|i| {
                        v3(
                            g(base + nk + n + 3 * i),
                            g(base + nk + n + 3 * i + 1),
                            g(base + nk + n + 3 * i + 2),
                        )
                    })
                    .collect();
                let v0 = g(base + nk + 4 * n);
                let v1 = g(base + nk + 4 * n + 1);
                let b = BCurve::new(m.max(1), cp, Some(w), knots)?;
                let c = Curve::BSpline(Arc::new(b));
                let (a, e) = c.range();
                // restrict to [v0, v1] when it is a proper sub-range
                if v1 > v0 && (v0 > a + 1e-12 || v1 < e - 1e-12) && v0 >= a - 1e-9 && v1 <= e + 1e-9
                {
                    return Some(Curve::Composite(Arc::new(vec![(c, v0, v1)])));
                }
                Some(c)
            }
            112 => {
                // parametric cubic spline: convert each segment to a Bezier, join as B-spline
                let n = g(4) as usize;
                let t: Vec<f64> = (0..=n).map(|i| g(5 + i)).collect();
                let base = 5 + n + 1;
                let mut ctrl: Vec<V3> = Vec::new();
                let mut knots: Vec<f64> = vec![t[0]; 4];
                for sgi in 0..n {
                    let o = base + sgi * 12;
                    let c = |k: usize| g(o + k);
                    let h = t[sgi + 1] - t[sgi];
                    // x(s) = a + b s + c s^2 + d s^3, s in [0, h]
                    let mono = |a: f64, b: f64, cc: f64, d: f64| {
                        let (b, cc, d) = (b * h, cc * h * h, d * h * h * h);
                        [a, a + b / 3.0, a + 2.0 * b / 3.0 + cc / 3.0, a + b + cc + d]
                    };
                    let x = mono(c(0), c(1), c(2), c(3));
                    let y = mono(c(4), c(5), c(6), c(7));
                    let z = mono(c(8), c(9), c(10), c(11));
                    let start = if sgi == 0 { 0 } else { 1 };
                    for j in start..4 {
                        ctrl.push(v3(x[j], y[j], z[j]));
                    }
                    if sgi + 1 < n {
                        knots.extend([t[sgi + 1]; 3]);
                    }
                }
                knots.extend([t[n]; 4]);
                BCurve::new(3, ctrl, None, knots).map(|b| Curve::BSpline(Arc::new(b)))
            }
            142 => {
                // curve on a parametric surface: prefer the 3D curve
                let sptr = g(2) as i64;
                let bptr = g(3) as i64;
                let cptr = g(4) as i64;
                if cptr > 0 {
                    if let Some(c) = self.curve(cptr) {
                        return Some(c);
                    }
                }
                let s = self.surface(sptr)?;
                let c2 = self.curve(bptr)?;
                Some(Curve::OnSurface { s, c: Box::new(c2) })
            }
            130 => {
                let base = self.curve(g(1) as i64)?;
                let d = g(4);
                let n = v3(g(8), g(9), g(10));
                Some(Curve::Offset3d {
                    basis: Box::new(base),
                    dist: d,
                    refdir: n,
                })
            }
            other => {
                self.warnings
                    .push(format!("IGES curve entity {other} unsupported"));
                None
            }
        }
    }

    /// Parameter range of a curve as used in composites and edges (arcs: start..end angle).
    fn natural_range(&mut self, de: i64, c: &Curve) -> (f64, f64) {
        let q = self.p(de).to_vec();
        let g = |k: usize| q.get(k).map(|x| x.f()).unwrap_or(0.0);
        match self.ty(de) {
            100 => {
                let (cx, cy) = (g(2), g(3));
                let a0 = (g(5) - cy).atan2(g(4) - cx);
                let mut a1 = (g(7) - cy).atan2(g(6) - cx);
                while a1 <= a0 + 1e-12 {
                    a1 += TAU;
                }
                (a0, a1)
            }
            104 => {
                // start/end points in definition space
                let s = v3(g(8), g(9), g(7));
                let e = v3(g(10), g(11), g(7));
                let raw = self.curve_raw(de, 1);
                if let Some(rc) = raw {
                    let a0 = rc.invert(s, None);
                    let mut a1 = rc.invert(e, Some(a0));
                    if matches!(rc, Curve::Ellipse { .. }) {
                        while a1 <= a0 + 1e-12 {
                            a1 += TAU;
                        }
                    }
                    (a0, a1)
                } else {
                    c.range()
                }
            }
            110 => (0.0, 1.0),
            _ => {
                let (a, b) = c.range();
                if a.is_finite() {
                    (a, b)
                } else {
                    (0.0, 1.0)
                }
            }
        }
    }

    // ------------------------------------------------------------ surfaces

    fn surface(&mut self, de: i64) -> Option<Arc<Surface>> {
        if de <= 0 {
            return None;
        }
        if let Some(s) = self.surfaces.get(&de) {
            return s.clone();
        }
        let s = self.surface_raw(de).map(|s| {
            let x = self.xform_of(de);
            Arc::new(if x.is_identity() {
                s
            } else {
                s.transformed(&x)
            })
        });
        self.surfaces.insert(de, s.clone());
        s
    }

    fn frame_from(&self, loc: i64, axis: i64, refd: i64) -> Option<Frame> {
        let o = self.point(loc)?;
        let z = if axis > 0 { self.dir(axis) } else { None };
        let x = if refd > 0 { self.dir(refd) } else { None };
        Some(Frame::new(o, z, x))
    }

    fn surface_raw(&mut self, de: i64) -> Option<Surface> {
        let q = self.p(de).to_vec();
        let g = |k: usize| q.get(k).map(|x| x.f()).unwrap_or(0.0);
        let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
        match self.ty(de) {
            128 => {
                let k1 = gi(1) as usize;
                let k2 = gi(2) as usize;
                let m1 = gi(3) as usize;
                let m2 = gi(4) as usize;
                let (n1, n2) = (k1 + 1, k2 + 1);
                let (a1, a2) = (k1 + m1 + 2, k2 + m2 + 2);
                let mut o = 10;
                let ks: Vec<f64> = (0..a1).map(|i| g(o + i)).collect();
                o += a1;
                let kt: Vec<f64> = (0..a2).map(|i| g(o + i)).collect();
                o += a2;
                let mut w = vec![vec![1.0; n2]; n1];
                for j in 0..n2 {
                    for i in 0..n1 {
                        w[i][j] = g(o + j * n1 + i);
                    }
                }
                o += n1 * n2;
                let mut c = vec![vec![V3::ZERO; n2]; n1];
                for j in 0..n2 {
                    for i in 0..n1 {
                        let b = o + 3 * (j * n1 + i);
                        c[i][j] = v3(g(b), g(b + 1), g(b + 2));
                    }
                }
                let mut b = BSurf::new(m1.max(1), m2.max(1), c, Some(w), ks, kt)?;
                crate::geom::init_bspline_periods(&mut b);
                Some(Surface::BSpline(Arc::new(b)))
            }
            190 => {
                let f =
                    self.frame_from(gi(1), gi(2), if self.form(de) == 1 { gi(3) } else { 0 })?;
                Some(Surface::Plane { f })
            }
            108 => {
                // unbounded plane A x + B y + C z = D
                let n = v3(g(1), g(2), g(3));
                if n.norm2() < 1e-30 {
                    return None;
                }
                let o = n * (g(4) / n.norm2());
                Some(Surface::Plane {
                    f: Frame::new(o, Some(n), None),
                })
            }
            192 => {
                let f =
                    self.frame_from(gi(1), gi(2), if self.form(de) == 1 { gi(4) } else { 0 })?;
                Some(Surface::Cylinder { f, r: g(3) })
            }
            194 => {
                let f =
                    self.frame_from(gi(1), gi(2), if self.form(de) == 1 { gi(5) } else { 0 })?;
                Some(Surface::Cone {
                    f,
                    r: g(3),
                    tan_a: g(4).to_radians().tan(),
                })
            }
            196 => {
                let f =
                    self.frame_from(gi(1), gi(3), if self.form(de) == 1 { gi(4) } else { 0 })?;
                Some(Surface::Sphere { f, r: g(2) })
            }
            198 => {
                let f =
                    self.frame_from(gi(1), gi(2), if self.form(de) == 1 { gi(5) } else { 0 })?;
                Some(Surface::Torus {
                    f,
                    major: g(3),
                    minor: g(4),
                })
            }
            120 => {
                // axis line, generatrix, start/end angle: u = angle, v = curve parameter
                let line = self.curve(gi(1))?;
                let c = self.curve(gi(2))?;
                let Curve::Line { p, d } = line else {
                    return None;
                };
                Some(Surface::Revolution {
                    c,
                    o: p,
                    axis: d.normalized(),
                })
            }
            122 => {
                let c = self.curve(gi(1))?;
                let (a, _) = self.natural_range(gi(1), &c);
                let start = c.eval(a);
                let end = v3(g(2), g(3), g(4));
                Some(Surface::Extrusion {
                    c,
                    dir: end - start,
                })
            }
            118 => {
                let a = self.curve(gi(1))?;
                let mut b = self.curve(gi(2))?;
                let ra = self.natural_range(gi(1), &a);
                let mut rb = self.natural_range(gi(2), &b);
                if gi(3) == 1 {
                    rb = (rb.1, rb.0);
                }
                let _ = &mut b;
                Some(Surface::Ruled { a, b, ra, rb })
            }
            140 => {
                let base = self.surface(gi(5))?;
                Some(Surface::Offset {
                    basis: base,
                    d: g(4),
                })
            }
            other => {
                self.warnings
                    .push(format!("IGES surface entity {other} unsupported"));
                None
            }
        }
    }

    fn colour(&self, de: i64) -> Option<[f32; 4]> {
        let c = self.ig.des.get(&de)?.color;
        if c < 0 {
            let q = self.p(-c);
            let g = |k: usize| q.get(k).map(|x| x.f()).unwrap_or(0.0);
            return Some([
                (g(1) / 100.0) as f32,
                (g(2) / 100.0) as f32,
                (g(3) / 100.0) as f32,
                1.0,
            ]);
        }
        let rgb = match c {
            1 => [0.0, 0.0, 0.0],
            2 => [1.0, 0.0, 0.0],
            3 => [0.0, 1.0, 0.0],
            4 => [0.0, 0.0, 1.0],
            5 => [1.0, 1.0, 0.0],
            6 => [1.0, 0.0, 1.0],
            7 => [0.0, 1.0, 1.0],
            8 => [1.0, 1.0, 1.0],
            _ => return None,
        };
        Some([rgb[0], rgb[1], rgb[2], 1.0])
    }
}

/// Read an IGES file into the B-rep model.
pub fn read(bytes: &[u8]) -> Result<Model, Error> {
    let ig = parse(bytes)?;
    let mut d = Dec {
        ig: &ig,
        curves: HashMap::new(),
        surfaces: HashMap::new(),
        xforms: HashMap::new(),
        warnings: vec![],
    };
    let mut model = Model {
        source_system: "IGES".into(),
        schema: "IGES".into(),
        ..Default::default()
    };
    // vertex lists (502)
    let mut vlists: HashMap<i64, Vec<V3>> = HashMap::new();
    for &de in &ig.order {
        if d.ty(de) == 502 {
            let q = d.p(de);
            let n = q.get(1).map(|x| x.i()).unwrap_or(0) as usize;
            let x = d.xform_of(de);
            let pts = (0..n)
                .map(|k| {
                    let g = |j: usize| q.get(j).map(|x| x.f()).unwrap_or(0.0);
                    x.point(v3(g(2 + 3 * k), g(3 + 3 * k), g(4 + 3 * k)))
                })
                .collect();
            vlists.insert(de, pts);
        }
    }
    let edge_id = |list: i64, idx: i64| -> u64 { ((list as u64) << 24) | (idx as u64 & 0xFF_FFFF) };
    let mut bodies_root: Vec<usize> = vec![];
    let mut face_index: HashMap<i64, usize> = HashMap::new();
    let mut next_synth: u64 = 1 << 50;

    // ---- B-rep topology (186)
    let mut face_from_510 = |d: &mut Dec, model: &mut Model, fde: i64| -> Option<usize> {
        if let Some(&i) = face_index.get(&fde) {
            return Some(i);
        }
        let q = d.p(fde).to_vec();
        let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
        let surface = d.surface(gi(1));
        let n = gi(2) as usize;
        let outer_first = gi(3) == 1;
        let mut loops = vec![];
        for li in 0..n {
            let lde = gi(4 + li);
            let lq = d.p(lde).to_vec();
            let lgi = |k: usize| lq.get(k).map(|x| x.i()).unwrap_or(0);
            let ne = lgi(1) as usize;
            let mut es = vec![];
            let mut o = 2;
            for _ in 0..ne {
                let typ = lgi(o);
                let list = lgi(o + 1);
                let idx = lgi(o + 2);
                let of = lgi(o + 3) == 1;
                let k = lgi(o + 4) as usize;
                o += 5 + 2 * k;
                if typ != 0 {
                    continue; // vertex-type entry
                }
                let eid = edge_id(list, idx);
                if let std::collections::hash_map::Entry::Vacant(e) = model.edges.entry(eid) {
                    let eq = d.p(list).to_vec();
                    let egi = |k: usize| eq.get(k).map(|x| x.i()).unwrap_or(0);
                    let b = 2 + 5 * (idx as usize - 1);
                    let cde = egi(b);
                    let (sv, si, tv, ti) = (egi(b + 1), egi(b + 2), egi(b + 3), egi(b + 4));
                    let vs = vlists
                        .get(&sv)
                        .and_then(|l| l.get(si as usize - 1))
                        .copied();
                    let ve = vlists
                        .get(&tv)
                        .and_then(|l| l.get(ti as usize - 1))
                        .copied();
                    let curve = d.curve(cde);
                    if let (Some(a), Some(bp)) = (vs, ve) {
                        // IGES edges follow their curve's direction from start to terminate vertex
                        e.insert(Edge {
                            curve: curve.map(Arc::new),
                            start: a,
                            end: bp,
                            same_sense: true,
                        });
                    } else {
                        continue;
                    }
                }
                es.push((eid, of));
            }
            loops.push(Loop {
                outer: outer_first && li == 0,
                orientation: true,
                bound: Bound::Edges(es),
            });
        }
        let i = model.faces.len();
        // IGES 120 is parameterised (t, theta); ours is (theta, t), so its normal is reversed
        let same_sense = d.ty(gi(1)) != 120;
        model.faces.push(Face {
            id: fde as u64,
            surface,
            same_sense,
            loops,
            color: d.colour(fde),
        });
        face_index.insert(fde, i);
        Some(i)
    };
    let mut shell_faces =
        |d: &mut Dec, model: &mut Model, sde: i64, flip: bool| -> Vec<(usize, bool)> {
            let q = d.p(sde).to_vec();
            let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
            let n = gi(1) as usize;
            let mut out = vec![];
            for k in 0..n {
                let fde = gi(2 + 2 * k);
                let of = gi(3 + 2 * k) == 1;
                if let Some(fi) = face_from_510(d, model, fde) {
                    out.push((fi, of != flip));
                }
            }
            out
        };
    let independent = |de: i64| -> bool {
        let st = format!("{:0>8}", ig.des[&de].status);
        // status: 8 digits, subordinate switch in digits 3-4; 01 = physically dependent
        &st[2..4] != "01"
    };
    // shells referenced by a solid; the rest are roots even if flagged dependent
    let mut used_shells: std::collections::HashSet<i64> = std::collections::HashSet::new();
    for &de in &ig.order {
        if d.ty(de) == 186 {
            let q = d.p(de);
            let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
            used_shells.insert(gi(1));
            for k in 0..gi(3) as usize {
                used_shells.insert(gi(4 + 2 * k));
            }
        }
    }
    for &de in &ig.order {
        match d.ty(de) {
            514 if !used_shells.contains(&de) => {
                let faces = shell_faces(&mut d, &mut model, de, false);
                bodies_root.push(model.bodies.len());
                // a closed shell that bounds a volume is reported as a solid
                model.bodies.push(Body {
                    id: de as u64,
                    name: format!("shell {de}"),
                    kind: BodyKind::Shell,
                    faces,
                    color: d.colour(de),
                });
            }
            186 => {
                let q = d.p(de).to_vec();
                let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
                // orientation flags are applied per spec; solids are re-oriented from their
                // topology after tessellation anyway (writers disagree on these flags)
                let mut faces = shell_faces(&mut d, &mut model, gi(1), gi(2) != 1);
                let nv = gi(3) as usize;
                for k in 0..nv {
                    faces.extend(shell_faces(
                        &mut d,
                        &mut model,
                        gi(4 + 2 * k),
                        gi(5 + 2 * k) != 1,
                    ));
                }
                bodies_root.push(model.bodies.len());
                let color = d.colour(de);
                model.bodies.push(Body {
                    id: de as u64,
                    name: format!("solid {de}"),
                    kind: BodyKind::Solid,
                    faces,
                    color,
                });
            }
            144 | 143 if independent(de) => {
                // trimmed (bounded) surface: each boundary curve becomes a closed single-edge loop
                let q = d.p(de).to_vec();
                let gi = |k: usize| q.get(k).map(|x| x.i()).unwrap_or(0);
                let (sde, bounds): (i64, Vec<(i64, bool)>) = if d.ty(de) == 144 {
                    let n1 = gi(2);
                    let n2 = gi(3) as usize;
                    let mut b = vec![];
                    if n1 != 0 && gi(4) > 0 {
                        b.push((gi(4), true));
                    }
                    for k in 0..n2 {
                        b.push((gi(5 + k), false));
                    }
                    (gi(1), b)
                } else {
                    let n = gi(3) as usize;
                    ((gi(2)), (0..n).map(|k| (gi(4 + k), k == 0)).collect())
                };
                let surface = d.surface(sde);
                let mut loops = vec![];
                let uv_ok = matches!(d.ty(sde), 128 | 192 | 194 | 196 | 198)
                    && std::env::var("STEPWRIGHT_IGES_UV_ANALYTIC")
                        .map(|v| v != "0")
                        .unwrap_or(true);
                for (bde, outer) in bounds {
                    // parameter-space trimming curve (exact for B-spline surfaces)
                    if uv_ok && d.ty(bde) == 142 {
                        let bq = d.p(bde).to_vec();
                        let bptr = bq.get(3).map(|x| x.i()).unwrap_or(0);
                        if bptr > 0 {
                            let raw = d.curve_raw(bptr, 0);
                            if let Some(c2) = raw {
                                let segs: Vec<(Curve, f64, f64)> = match &c2 {
                                    Curve::Composite(s) => s.iter().cloned().collect(),
                                    other => {
                                        let (a, b) = d.natural_range(bptr, other);
                                        vec![(other.clone(), a, b)]
                                    }
                                };
                                if !segs.is_empty() {
                                    loops.push(Loop {
                                        outer,
                                        orientation: true,
                                        bound: Bound::Uv(segs),
                                    });
                                    continue;
                                }
                            }
                        }
                    }
                    let c = if d.ty(bde) == 141 {
                        // boundary entity: model-space curves list
                        let bq = d.p(bde).to_vec();
                        let bgi = |k: usize| bq.get(k).map(|x| x.i()).unwrap_or(0);
                        let n = bgi(4) as usize;
                        let mut segs = vec![];
                        let mut o = 5;
                        for _ in 0..n {
                            let cde = bgi(o);
                            let sense = bgi(o + 1);
                            let k = bgi(o + 2) as usize;
                            o += 3 + k;
                            if let Some(c) = d.curve(cde) {
                                let (a, b) = d.natural_range(cde, &c);
                                segs.push(if sense == 2 { (c, b, a) } else { (c, a, b) });
                            }
                        }
                        if segs.is_empty() {
                            None
                        } else {
                            Some(Curve::Composite(Arc::new(segs)))
                        }
                    } else {
                        d.curve(bde)
                    };
                    let Some(c) = c else { continue };
                    let (a, b) = match &c {
                        Curve::Composite(s) => (0.0, s.len() as f64),
                        _ => d.natural_range(bde, &c),
                    };
                    let p0 = c.eval(a);
                    let p1 = c.eval(b);
                    let eid = next_synth;
                    next_synth += 1;
                    // represent the closed boundary as one edge running over its full range
                    let seg = Curve::Composite(Arc::new(vec![(c, a, b)]));
                    model.edges.insert(
                        eid,
                        Edge {
                            curve: Some(Arc::new(seg)),
                            start: p0,
                            end: if p0.dist(p1) < 1e-7 * (1.0 + p0.norm()) {
                                p0
                            } else {
                                p1
                            },
                            same_sense: true,
                        },
                    );
                    loops.push(Loop {
                        outer,
                        orientation: true,
                        bound: Bound::Edges(vec![(eid, true)]),
                    });
                }
                let fi = model.faces.len();
                let same_sense = d.ty(sde) != 120;
                model.faces.push(Face {
                    id: de as u64,
                    surface,
                    same_sense,
                    loops,
                    color: d.colour(de),
                });
                bodies_root.push(model.bodies.len());
                model.bodies.push(Body {
                    id: de as u64,
                    name: format!("face {de}"),
                    kind: BodyKind::Shell,
                    faces: vec![(fi, true)],
                    color: d.colour(de),
                });
            }
            128 | 190 | 192 | 194 | 196 | 198 | 120 | 122 | 118
                if independent(de)
                    && format!("{:0>8}", ig.des[&de].status)[2..4] == *"00"
                    && format!("{:0>8}", ig.des[&de].status)[4..6] == *"00" =>
            {
                // untrimmed surface used as geometry: natural bounds (only when finite)
                if let Some(s) = d.surface(de) {
                    let (u0, _, v0, _) = s.domain();
                    if u0.is_finite() && v0.is_finite() {
                        let fi = model.faces.len();
                        model.faces.push(Face {
                            id: de as u64,
                            surface: Some(s),
                            same_sense: true,
                            loops: vec![],
                            color: d.colour(de),
                        });
                        bodies_root.push(model.bodies.len());
                        model.bodies.push(Body {
                            id: de as u64,
                            name: format!("surface {de}"),
                            kind: BodyKind::Shell,
                            faces: vec![(fi, true)],
                            color: d.colour(de),
                        });
                    }
                }
            }
            _ => {}
        }
    }
    if model.bodies.is_empty() {
        return Err(Error::Empty(
            "IGES: no solids, shells or surfaces found".into(),
        ));
    }
    let root = Node {
        name: "IGES".into(),
        xform: Xform::scale(ig.mm_per_unit),
        bodies: bodies_root,
        children: vec![],
        color: None,
    };
    model.nodes.push(root);
    model.roots.push(0);
    model.warnings = d.warnings;
    model.warnings.dedup();
    Ok(model)
}
