//! Small linear-algebra kit: 2D/3D vectors, orthonormal frames and affine transforms.

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct V3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

#[inline]
pub const fn v3(x: f64, y: f64, z: f64) -> V3 {
    V3 { x, y, z }
}

impl V3 {
    pub const ZERO: V3 = v3(0.0, 0.0, 0.0);
    pub const X: V3 = v3(1.0, 0.0, 0.0);
    pub const Y: V3 = v3(0.0, 1.0, 0.0);
    pub const Z: V3 = v3(0.0, 0.0, 1.0);
    #[inline]
    pub fn dot(self, o: V3) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }
    #[inline]
    pub fn cross(self, o: V3) -> V3 {
        v3(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }
    #[inline]
    pub fn norm2(self) -> f64 {
        self.dot(self)
    }
    #[inline]
    pub fn norm(self) -> f64 {
        self.norm2().sqrt()
    }
    #[inline]
    pub fn dist(self, o: V3) -> f64 {
        (self - o).norm()
    }
    #[inline]
    pub fn normalized(self) -> V3 {
        let n = self.norm();
        if n > 0.0 {
            self * (1.0 / n)
        } else {
            self
        }
    }
    pub fn min(self, o: V3) -> V3 {
        v3(self.x.min(o.x), self.y.min(o.y), self.z.min(o.z))
    }
    pub fn max(self, o: V3) -> V3 {
        v3(self.x.max(o.x), self.y.max(o.y), self.z.max(o.z))
    }
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
    /// Any unit vector perpendicular to self (self must be non-zero).
    pub fn any_perp(self) -> V3 {
        let a = if self.x.abs() < 0.9 { V3::X } else { V3::Y };
        self.cross(a).normalized()
    }
}

impl Add for V3 {
    type Output = V3;
    #[inline]
    fn add(self, o: V3) -> V3 {
        v3(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}
impl AddAssign for V3 {
    #[inline]
    fn add_assign(&mut self, o: V3) {
        *self = *self + o;
    }
}
impl Sub for V3 {
    type Output = V3;
    #[inline]
    fn sub(self, o: V3) -> V3 {
        v3(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}
impl SubAssign for V3 {
    #[inline]
    fn sub_assign(&mut self, o: V3) {
        *self = *self - o;
    }
}
impl Mul<f64> for V3 {
    type Output = V3;
    #[inline]
    fn mul(self, s: f64) -> V3 {
        v3(self.x * s, self.y * s, self.z * s)
    }
}
impl Div<f64> for V3 {
    type Output = V3;
    #[inline]
    fn div(self, s: f64) -> V3 {
        v3(self.x / s, self.y / s, self.z / s)
    }
}
impl Neg for V3 {
    type Output = V3;
    #[inline]
    fn neg(self) -> V3 {
        v3(-self.x, -self.y, -self.z)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct V2 {
    pub u: f64,
    pub v: f64,
}
#[inline]
pub const fn v2(u: f64, v: f64) -> V2 {
    V2 { u, v }
}
impl V2 {
    pub fn dist(self, o: V2) -> f64 {
        ((self.u - o.u).powi(2) + (self.v - o.v).powi(2)).sqrt()
    }
}

/// Right-handed orthonormal frame (origin + axes).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub o: V3,
    pub x: V3,
    pub y: V3,
    pub z: V3,
}

impl Default for Frame {
    fn default() -> Self {
        Frame {
            o: V3::ZERO,
            x: V3::X,
            y: V3::Y,
            z: V3::Z,
        }
    }
}

impl Frame {
    /// Build a frame from an origin, a main axis (z) and a reference direction (x), following the
    /// STEP AXIS2_PLACEMENT_3D rules (x is projected to be perpendicular to z).
    pub fn new(o: V3, z: Option<V3>, xref: Option<V3>) -> Frame {
        let z = z
            .map(|z| z.normalized())
            .filter(|z| z.norm2() > 0.5)
            .unwrap_or(V3::Z);
        let mut x = match xref {
            Some(r) => r - z * r.dot(z),
            None => V3::ZERO,
        };
        if x.norm2() < 1e-20 {
            // default reference direction per ISO 10303-42 first_proj_axis
            x = V3::X - z * V3::X.dot(z);
            if x.norm2() < 1e-20 {
                x = z.any_perp();
            }
        }
        let x = x.normalized();
        let y = z.cross(x).normalized();
        Frame { o, x, y, z }
    }
    #[inline]
    pub fn to_world(&self, l: V3) -> V3 {
        self.o + self.x * l.x + self.y * l.y + self.z * l.z
    }
    #[inline]
    pub fn to_local(&self, p: V3) -> V3 {
        let d = p - self.o;
        v3(d.dot(self.x), d.dot(self.y), d.dot(self.z))
    }
    #[inline]
    pub fn dir_to_world(&self, l: V3) -> V3 {
        self.x * l.x + self.y * l.y + self.z * l.z
    }
    pub fn as_xform(&self) -> Xform {
        Xform {
            m: [
                [self.x.x, self.y.x, self.z.x, self.o.x],
                [self.x.y, self.y.y, self.z.y, self.o.y],
                [self.x.z, self.y.z, self.z.z, self.o.z],
            ],
        }
    }
}

/// Affine transform as a 3x4 row-major matrix (rotation/scale part plus translation column).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Xform {
    pub m: [[f64; 4]; 3],
}

impl Default for Xform {
    fn default() -> Self {
        Xform::IDENTITY
    }
}

impl Xform {
    pub const IDENTITY: Xform = Xform {
        m: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };
    pub fn scale(s: f64) -> Xform {
        Xform {
            m: [[s, 0.0, 0.0, 0.0], [0.0, s, 0.0, 0.0], [0.0, 0.0, s, 0.0]],
        }
    }
    pub fn translate(t: V3) -> Xform {
        Xform {
            m: [
                [1.0, 0.0, 0.0, t.x],
                [0.0, 1.0, 0.0, t.y],
                [0.0, 0.0, 1.0, t.z],
            ],
        }
    }
    #[inline]
    pub fn point(&self, p: V3) -> V3 {
        let m = &self.m;
        v3(
            m[0][0] * p.x + m[0][1] * p.y + m[0][2] * p.z + m[0][3],
            m[1][0] * p.x + m[1][1] * p.y + m[1][2] * p.z + m[1][3],
            m[2][0] * p.x + m[2][1] * p.y + m[2][2] * p.z + m[2][3],
        )
    }
    #[inline]
    pub fn vector(&self, p: V3) -> V3 {
        let m = &self.m;
        v3(
            m[0][0] * p.x + m[0][1] * p.y + m[0][2] * p.z,
            m[1][0] * p.x + m[1][1] * p.y + m[1][2] * p.z,
            m[2][0] * p.x + m[2][1] * p.y + m[2][2] * p.z,
        )
    }
    /// self ∘ o  (apply o first, then self)
    pub fn then_after(&self, o: &Xform) -> Xform {
        let a = &self.m;
        let b = &o.m;
        let mut r = [[0.0; 4]; 3];
        for i in 0..3 {
            for j in 0..4 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += a[i][k] * b[k][j];
                }
                if j == 3 {
                    s += a[i][3];
                }
                r[i][j] = s;
            }
        }
        Xform { m: r }
    }
    pub fn det3(&self) -> f64 {
        let m = &self.m;
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }
    pub fn inverse(&self) -> Option<Xform> {
        let m = &self.m;
        let d = self.det3();
        if d.abs() < 1e-300 {
            return None;
        }
        let id = 1.0 / d;
        let mut r = [[0.0; 4]; 3];
        r[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * id;
        r[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * id;
        r[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * id;
        r[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * id;
        r[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * id;
        r[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * id;
        r[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * id;
        r[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * id;
        r[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * id;
        for i in 0..3 {
            r[i][3] = -(r[i][0] * m[0][3] + r[i][1] * m[1][3] + r[i][2] * m[2][3]);
        }
        Some(Xform { m: r })
    }
    pub fn is_identity(&self) -> bool {
        let i = Xform::IDENTITY;
        (0..3).all(|r| (0..4).all(|c| (self.m[r][c] - i.m[r][c]).abs() < 1e-12))
    }
    /// Column-major 4x4 (glTF order).
    pub fn to_gltf(&self) -> [f64; 16] {
        let m = &self.m;
        [
            m[0][0], m[1][0], m[2][0], 0.0, m[0][1], m[1][1], m[2][1], 0.0, m[0][2], m[1][2],
            m[2][2], 0.0, m[0][3], m[1][3], m[2][3], 1.0,
        ]
    }
}

/// Axis-aligned bounding box.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aabb {
    pub min: V3,
    pub max: V3,
}
impl Default for Aabb {
    fn default() -> Self {
        Aabb::EMPTY
    }
}
impl Aabb {
    pub const EMPTY: Aabb = Aabb {
        min: v3(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        max: v3(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    };
    pub fn add(&mut self, p: V3) {
        self.min = self.min.min(p);
        self.max = self.max.max(p);
    }
    pub fn merge(&mut self, o: &Aabb) {
        if !o.is_empty() {
            self.add(o.min);
            self.add(o.max);
        }
    }
    pub fn is_empty(&self) -> bool {
        self.min.x > self.max.x
    }
    pub fn diag(&self) -> f64 {
        if self.is_empty() {
            0.0
        } else {
            (self.max - self.min).norm()
        }
    }
}

pub const TAU: f64 = std::f64::consts::TAU;
pub const PI: f64 = std::f64::consts::PI;

/// Bring `a` into the half-open window [lo, lo+period).
#[inline]
pub fn wrap_into(a: f64, lo: f64, period: f64) -> f64 {
    let mut r = (a - lo) % period;
    if r < 0.0 {
        r += period;
    }
    lo + r
}

/// Shift `a` by a multiple of `period` so that it is as close as possible to `reference`.
#[inline]
pub fn unwrap_near(a: f64, reference: f64, period: f64) -> f64 {
    a + ((reference - a) / period).round() * period
}
