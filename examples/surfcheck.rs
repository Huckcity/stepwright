//! Compare analytic surface derivatives with finite differences for every face surface.
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let model = stepwright::read(&std::fs::read(&path).unwrap()).unwrap();
    for f in &model.faces {
        let Some(s) = &f.surface else { continue };
        let (u0, u1, v0, v1) = s.domain();
        let (u0, u1) = if u0.is_finite() { (u0, u1) } else { (0.0, 1.0) };
        let (v0, v1) = if v0.is_finite() { (v0, v1) } else { (0.0, 1.0) };
        let mut worst = 0.0f64;
        for i in 1..10 {
            for j in 1..10 {
                let u = u0 + (u1 - u0) * i as f64 / 10.0;
                let v = v0 + (v1 - v0) * j as f64 / 10.0;
                let (p, su, sv) = s.eval_d1(u, v);
                let p2 = s.eval(u, v);
                let h = 1e-6 * (u1 - u0).max(v1 - v0);
                let fu = (s.eval(u + h, v) - s.eval(u - h, v)) / (2.0 * h);
                let fv = (s.eval(u, v + h) - s.eval(u, v - h)) / (2.0 * h);
                let e = ((fu - su).norm() / (fu.norm() + 1e-12))
                    .max((fv - sv).norm() / (fv.norm() + 1e-12))
                    .max(p.dist(p2));
                worst = worst.max(e);
            }
        }
        println!(
            "face #{} {} worst rel derivative error {:.2e}",
            f.id,
            s.kind(),
            worst
        );
    }
}
