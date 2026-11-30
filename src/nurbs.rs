//! Non-uniform rational B-spline curves and surfaces (The NURBS Book, Piegl & Tiller, A2.1–A4.4).

use crate::math::{v3, V3};

/// Find the knot span index for parameter `u` (A2.1). `n` = number of control points - 1.
pub fn find_span(n: usize, p: usize, u: f64, knots: &[f64]) -> usize {
    if u >= knots[n + 1] {
        // last non-degenerate span
        let mut s = n;
        while s > p && knots[s] >= knots[n + 1] {
            s -= 1;
        }
        return s;
    }
    if u <= knots[p] {
        let mut s = p;
        while s < n && knots[s + 1] <= knots[p] {
            s += 1;
        }
        return s;
    }
    let (mut lo, mut hi) = (p, n + 1);
    let mut mid = (lo + hi) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
        mid = (lo + hi) / 2;
    }
    mid
}

/// Basis function values and derivatives up to order `nd` (A2.3). Output ders[k][j], k<=nd, j<=p.
pub fn ders_basis(
    span: usize,
    u: f64,
    p: usize,
    nd: usize,
    knots: &[f64],
    ders: &mut [[f64; 16]; 3],
) {
    let mut ndu = [[0.0f64; 16]; 16];
    let mut left = [0.0f64; 16];
    let mut right = [0.0f64; 16];
    ndu[0][0] = 1.0;
    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = if ndu[j][r] != 0.0 {
                ndu[r][j - 1] / ndu[j][r]
            } else {
                0.0
            };
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }
    for j in 0..=p {
        ders[0][j] = ndu[j][p];
    }
    let nd = nd.min(p).min(2);
    for k in 1..3 {
        for j in 0..=p {
            ders[k][j] = 0.0;
        }
    }
    let mut a = [[0.0f64; 16]; 2];
    for r in 0..=p {
        let (mut s1, mut s2) = (0usize, 1usize);
        a[0][0] = 1.0;
        for k in 1..=nd {
            let mut d = 0.0;
            let rk = r as isize - k as isize;
            let pk = p - k;
            if r >= k {
                let rk = rk as usize;
                a[s2][0] = if ndu[pk + 1][rk] != 0.0 {
                    a[s1][0] / ndu[pk + 1][rk]
                } else {
                    0.0
                };
                d = a[s2][0] * ndu[rk][pk];
            }
            let j1 = if rk >= -1 { 1 } else { (-rk) as usize };
            let j2 = if (r as isize - 1) <= pk as isize {
                k - 1
            } else {
                p - r
            };
            for j in j1..=j2 {
                let idx = (rk + j as isize) as usize;
                a[s2][j] = if ndu[pk + 1][idx] != 0.0 {
                    (a[s1][j] - a[s1][j - 1]) / ndu[pk + 1][idx]
                } else {
                    0.0
                };
                d += a[s2][j] * ndu[idx][pk];
            }
            if r <= pk {
                a[s2][k] = if ndu[pk + 1][r] != 0.0 {
                    -a[s1][k - 1] / ndu[pk + 1][r]
                } else {
                    0.0
                };
                d += a[s2][k] * ndu[r][pk];
            }
            ders[k][r] = d;
            std::mem::swap(&mut s1, &mut s2);
        }
    }
    let mut f = p as f64;
    for k in 1..=nd {
        for j in 0..=p {
            ders[k][j] *= f;
        }
        f *= (p - k) as f64;
    }
}

/// Expand STEP-style (multiplicities, distinct knots) into a full knot vector.
pub fn expand_knots(mults: &[i64], knots: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    for (m, k) in mults.iter().zip(knots) {
        for _ in 0..(*m).max(0) {
            out.push(*k);
        }
    }
    out
}

/// Repair a knot vector whose length doesn't match n+p+2 (some writers emit one knot too many
/// or too few at the ends, a known STEP quirk).
fn fix_knots(mut k: Vec<f64>, n_ctrl: usize, p: usize) -> Option<Vec<f64>> {
    let want = n_ctrl + p + 1;
    if k.len() == want {
        return Some(k);
    }
    if k.len() == want + 2 {
        k.remove(0);
        k.pop();
        return Some(k);
    }
    if k.len() + 2 == want && !k.is_empty() {
        let a = k[0];
        let b = *k.last().unwrap();
        k.insert(0, a);
        k.push(b);
        return Some(k);
    }
    None
}

#[derive(Clone, Debug)]
pub struct BCurve {
    pub p: usize,
    pub knots: Vec<f64>,
    /// Homogeneous control points (w*x, w*y, w*z, w).
    pub cw: Vec<[f64; 4]>,
    pub rational: bool,
    /// Period when the curve is closed (parameters wrap into the active range).
    pub period: Option<f64>,
}

impl BCurve {
    pub fn new(
        p: usize,
        ctrl: Vec<V3>,
        weights: Option<Vec<f64>>,
        knots: Vec<f64>,
    ) -> Option<BCurve> {
        if ctrl.len() < 2 || p == 0 || p > 15 {
            return None;
        }
        let knots = fix_knots(knots, ctrl.len(), p)?;
        let rational = weights
            .as_ref()
            .map(|w| w.iter().any(|x| (x - 1.0).abs() > 1e-12))
            .unwrap_or(false);
        let cw = ctrl
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let w = weights
                    .as_ref()
                    .and_then(|w| w.get(i))
                    .copied()
                    .unwrap_or(1.0);
                [c.x * w, c.y * w, c.z * w, w]
            })
            .collect();
        let mut c = BCurve {
            p,
            knots,
            cw,
            rational,
            period: None,
        };
        let (a, e) = c.range();
        if e > a {
            let bb = c.ctrl_points().fold(crate::math::Aabb::EMPTY, |mut bb, q| {
                bb.add(q);
                bb
            });
            if c.eval(a).dist(c.eval(e)) <= 1e-9 * (1.0 + bb.diag()) {
                c.period = Some(e - a);
            }
        }
        Some(c)
    }
    #[inline]
    fn wrap(&self, t: f64) -> f64 {
        match self.period {
            Some(per) => {
                let (a, e) = self.range();
                if t < a || t > e {
                    crate::math::wrap_into(t, a, per)
                } else {
                    t
                }
            }
            None => t,
        }
    }
    pub fn range(&self) -> (f64, f64) {
        (self.knots[self.p], self.knots[self.cw.len()])
    }
    /// Point and first two derivatives.
    pub fn eval_d(&self, t: f64) -> (V3, V3, V3) {
        let t = self.wrap(t);
        let n = self.cw.len() - 1;
        let p = self.p;
        let span = find_span(n, p, t, &self.knots);
        let mut ders = [[0.0; 16]; 3];
        ders_basis(span, t, p, 2, &self.knots, &mut ders);
        let mut a = [[0.0f64; 4]; 3];
        for k in 0..3 {
            for j in 0..=p {
                let c = &self.cw[span - p + j];
                let b = ders[k][j];
                for d in 0..4 {
                    a[k][d] += b * c[d];
                }
            }
        }
        let w = a[0][3];
        let p0 = v3(a[0][0], a[0][1], a[0][2]) / w;
        if !self.rational {
            return (
                p0,
                v3(a[1][0], a[1][1], a[1][2]),
                v3(a[2][0], a[2][1], a[2][2]),
            );
        }
        let w1 = a[1][3];
        let w2 = a[2][3];
        let p1 = (v3(a[1][0], a[1][1], a[1][2]) - p0 * w1) / w;
        let p2 = (v3(a[2][0], a[2][1], a[2][2]) - p1 * (2.0 * w1) - p0 * w2) / w;
        (p0, p1, p2)
    }
    pub fn eval(&self, t: f64) -> V3 {
        let t = self.wrap(t);
        let n = self.cw.len() - 1;
        let p = self.p;
        let span = find_span(n, p, t, &self.knots);
        let mut ders = [[0.0; 16]; 3];
        ders_basis(span, t, p, 0, &self.knots, &mut ders);
        let mut a = [0.0f64; 4];
        for j in 0..=p {
            let c = &self.cw[span - p + j];
            for d in 0..4 {
                a[d] += ders[0][j] * c[d];
            }
        }
        v3(a[0], a[1], a[2]) / a[3]
    }
    /// Distinct knot values inside the active range (span breakpoints).
    pub fn breakpoints(&self) -> Vec<f64> {
        let (a, b) = self.range();
        let mut out = vec![a];
        for &k in &self.knots[self.p..=self.cw.len()] {
            if k > *out.last().unwrap() + 1e-12 && k <= b {
                out.push(k);
            }
        }
        if *out.last().unwrap() < b {
            out.push(b);
        }
        out
    }
    pub fn ctrl_points(&self) -> impl Iterator<Item = V3> + '_ {
        self.cw.iter().map(|c| v3(c[0], c[1], c[2]) / c[3])
    }
}

#[derive(Clone, Debug)]
pub struct BSurf {
    pub pu: usize,
    pub pv: usize,
    pub ku: Vec<f64>,
    pub kv: Vec<f64>,
    pub nu: usize,
    pub nv: usize,
    /// Homogeneous control net, index [i*nv + j], i along u.
    pub cw: Vec<[f64; 4]>,
    pub rational: bool,
    /// Periods of closed directions (set by the caller after construction).
    pub per_u: Option<f64>,
    pub per_v: Option<f64>,
}

impl BSurf {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        pu: usize,
        pv: usize,
        ctrl: Vec<Vec<V3>>,
        weights: Option<Vec<Vec<f64>>>,
        ku: Vec<f64>,
        kv: Vec<f64>,
    ) -> Option<BSurf> {
        let nu = ctrl.len();
        if nu < 2 || pu == 0 || pv == 0 || pu > 15 || pv > 15 {
            return None;
        }
        let nv = ctrl[0].len();
        if nv < 2 || ctrl.iter().any(|r| r.len() != nv) {
            return None;
        }
        let ku = fix_knots(ku, nu, pu)?;
        let kv = fix_knots(kv, nv, pv)?;
        let mut rational = false;
        let mut cw = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                let w = weights
                    .as_ref()
                    .and_then(|w| w.get(i))
                    .and_then(|r| r.get(j))
                    .copied()
                    .unwrap_or(1.0);
                if (w - 1.0).abs() > 1e-12 {
                    rational = true;
                }
                let c = ctrl[i][j];
                cw.push([c.x * w, c.y * w, c.z * w, w]);
            }
        }
        Some(BSurf {
            pu,
            pv,
            ku,
            kv,
            nu,
            nv,
            cw,
            rational,
            per_u: None,
            per_v: None,
        })
    }
    pub fn range_u(&self) -> (f64, f64) {
        (self.ku[self.pu], self.ku[self.nu])
    }
    pub fn range_v(&self) -> (f64, f64) {
        (self.kv[self.pv], self.kv[self.nv])
    }
    /// Point and first partial derivatives.
    #[inline]
    fn wrap_uv(&self, u: f64, v: f64) -> (f64, f64) {
        let mut u = u;
        let mut v = v;
        if let Some(p) = self.per_u {
            let (a, e) = self.range_u();
            if u < a || u > e {
                u = crate::math::wrap_into(u, a, p);
            }
        }
        if let Some(p) = self.per_v {
            let (a, e) = self.range_v();
            if v < a || v > e {
                v = crate::math::wrap_into(v, a, p);
            }
        }
        (u, v)
    }
    pub fn eval_d1(&self, u: f64, v: f64) -> (V3, V3, V3) {
        let (u, v) = self.wrap_uv(u, v);
        let su = find_span(self.nu - 1, self.pu, u, &self.ku);
        let sv = find_span(self.nv - 1, self.pv, v, &self.kv);
        let mut du = [[0.0; 16]; 3];
        let mut dv = [[0.0; 16]; 3];
        ders_basis(su, u, self.pu, 1, &self.ku, &mut du);
        ders_basis(sv, v, self.pv, 1, &self.kv, &mut dv);
        let mut s = [0.0f64; 4];
        let mut s_u = [0.0f64; 4];
        let mut s_v = [0.0f64; 4];
        for i in 0..=self.pu {
            let row = (su - self.pu + i) * self.nv;
            let mut t0 = [0.0f64; 4];
            let mut t1 = [0.0f64; 4];
            for j in 0..=self.pv {
                let c = &self.cw[row + sv - self.pv + j];
                for d in 0..4 {
                    t0[d] += dv[0][j] * c[d];
                    t1[d] += dv[1][j] * c[d];
                }
            }
            for d in 0..4 {
                s[d] += du[0][i] * t0[d];
                s_u[d] += du[1][i] * t0[d];
                s_v[d] += du[0][i] * t1[d];
            }
        }
        let w = s[3];
        let p = v3(s[0], s[1], s[2]) / w;
        if !self.rational {
            return (p, v3(s_u[0], s_u[1], s_u[2]), v3(s_v[0], s_v[1], s_v[2]));
        }
        let pu = (v3(s_u[0], s_u[1], s_u[2]) - p * s_u[3]) / w;
        let pv = (v3(s_v[0], s_v[1], s_v[2]) - p * s_v[3]) / w;
        (p, pu, pv)
    }
    pub fn eval(&self, u: f64, v: f64) -> V3 {
        let (u, v) = self.wrap_uv(u, v);
        let su = find_span(self.nu - 1, self.pu, u, &self.ku);
        let sv = find_span(self.nv - 1, self.pv, v, &self.kv);
        let mut du = [[0.0; 16]; 3];
        let mut dv = [[0.0; 16]; 3];
        ders_basis(su, u, self.pu, 0, &self.ku, &mut du);
        ders_basis(sv, v, self.pv, 0, &self.kv, &mut dv);
        let mut s = [0.0f64; 4];
        for i in 0..=self.pu {
            let row = (su - self.pu + i) * self.nv;
            let mut t0 = [0.0f64; 4];
            for j in 0..=self.pv {
                let c = &self.cw[row + sv - self.pv + j];
                for d in 0..4 {
                    t0[d] += dv[0][j] * c[d];
                }
            }
            for d in 0..4 {
                s[d] += du[0][i] * t0[d];
            }
        }
        v3(s[0], s[1], s[2]) / s[3]
    }
    pub fn ctrl(&self, i: usize, j: usize) -> V3 {
        let c = &self.cw[i * self.nv + j];
        v3(c[0], c[1], c[2]) / c[3]
    }
    pub fn breakpoints_u(&self) -> Vec<f64> {
        breakpoints(&self.ku, self.pu, self.nu)
    }
    pub fn breakpoints_v(&self) -> Vec<f64> {
        breakpoints(&self.kv, self.pv, self.nv)
    }
}

fn breakpoints(k: &[f64], p: usize, n: usize) -> Vec<f64> {
    let (a, b) = (k[p], k[n]);
    let mut out = vec![a];
    for &x in &k[p..=n] {
        if x > *out.last().unwrap() + 1e-12 && x <= b {
            out.push(x);
        }
    }
    if *out.last().unwrap() < b {
        out.push(b);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn quarter_circle_rational() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let c = BCurve::new(
            2,
            vec![v3(1.0, 0.0, 0.0), v3(1.0, 1.0, 0.0), v3(0.0, 1.0, 0.0)],
            Some(vec![1.0, w, 1.0]),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        )
        .unwrap();
        for i in 0..=10 {
            let t = i as f64 / 10.0;
            let (p, d1, _) = c.eval_d(t);
            assert!((p.norm() - 1.0).abs() < 1e-12);
            assert!(p.dot(d1).abs() < 1e-9);
        }
    }
    #[test]
    fn derivative_matches_finite_difference() {
        let c = BCurve::new(
            3,
            vec![
                v3(0., 0., 0.),
                v3(1., 2., 0.),
                v3(3., 3., 1.),
                v3(4., 0., 2.),
                v3(6., 1., 0.),
            ],
            Some(vec![1.0, 0.5, 2.0, 1.0, 1.0]),
            vec![0., 0., 0., 0., 0.4, 1., 1., 1., 1.],
        )
        .unwrap();
        for i in 1..10 {
            let t = i as f64 / 10.0;
            let h = 1e-6;
            let (_, d1, d2) = c.eval_d(t);
            let fd = (c.eval(t + h) - c.eval(t - h)) / (2.0 * h);
            assert!((fd - d1).norm() < 1e-5, "{t} {fd:?} {d1:?}");
            let (_, a, _) = c.eval_d(t + h);
            let (_, b, _) = c.eval_d(t - h);
            assert!(((a - b) / (2.0 * h) - d2).norm() < 1e-3);
        }
    }
}
