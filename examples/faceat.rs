//! Find which face's triangles come closest to a given point; print face info.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let path = &a[1];
    let q = stepwright::math::v3(
        a[2].parse().unwrap(),
        a[3].parse().unwrap(),
        a[4].parse().unwrap(),
    );
    let rel: f64 = a.get(5).and_then(|s| s.parse().ok()).unwrap_or(0.0005);
    let model = stepwright::read(&std::fs::read(path).unwrap()).unwrap();
    let scale = stepwright::tess::model_scale(&model);
    let tol = rel * scale;
    let edges: std::collections::HashMap<u64, std::sync::Arc<stepwright::tess::EdgePoly>> = model
        .edges
        .iter()
        .map(|(&id, e)| {
            (
                id,
                std::sync::Arc::new(stepwright::tess::discretize_edge(e, tol, 0.5)),
            )
        })
        .collect();
    let inst = model.instances();
    let mut best: Vec<(f64, u64, String)> = vec![];
    for f in &model.faces {
        if let Ok(m) = stepwright::tess::tessellate_face(f, false, &edges, tol, 0.5, 400000) {
            // world transform of the first instance containing this face (approximate)
            let xf = inst.first().map(|i| i.xform).unwrap_or_default();
            for t in &m.indices {
                let c = (m.positions[t[0] as usize]
                    + m.positions[t[1] as usize]
                    + m.positions[t[2] as usize])
                    / 3.0;
                let d = xf.point(c).dist(q);
                best.push((
                    d,
                    f.id,
                    f.surface
                        .as_ref()
                        .map(|s| s.kind())
                        .unwrap_or("-")
                        .to_string(),
                ));
            }
        }
    }
    best.sort_by(|x, y| x.0.total_cmp(&y.0));
    best.dedup_by(|x, y| x.1 == y.1);
    for b in best.iter().take(4) {
        println!("face #{} {} dist {:.5}", b.1, b.2, b.0);
    }
    if let Some(b) = best.first() {
        let f = model.faces.iter().find(|f| f.id == b.1).unwrap();
        let m = stepwright::tess::tessellate_face(f, false, &edges, tol, 0.5, 400000).unwrap();
        let mut bb = stepwright::math::Aabb::EMPTY;
        for p in &m.positions {
            bb.add(*p);
        }
        println!(
            "face bbox {:?}  verts {} tris {}",
            bb,
            m.positions.len(),
            m.indices.len()
        );
        for t in &m.indices {
            let c = (m.positions[t[0] as usize]
                + m.positions[t[1] as usize]
                + m.positions[t[2] as usize])
                / 3.0;
            if c.dist(q) < 0.01 {
                println!(
                    "tri {:?} {:?} {:?}",
                    m.positions[t[0] as usize],
                    m.positions[t[1] as usize],
                    m.positions[t[2] as usize]
                );
            }
        }
    }
}
// (appended) helper not used
