//! Per-face boundary verification: every loop segment must be used exactly once by the face's
//! triangles. Prints faces that leak.
use std::collections::HashMap;
use stepwright::math::V3;
fn key(p: V3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}
fn main() {
    let path = std::env::args().nth(1).unwrap();
    let rel: f64 = std::env::args()
        .nth(2)
        .and_then(|s| s.parse().ok())
        .unwrap_or(0.0005);
    let model = stepwright::read(&std::fs::read(&path).unwrap()).unwrap();
    let opts = stepwright::TessOptions {
        relative: rel,
        ..Default::default()
    };
    let scale = stepwright::tess::model_scale(&model);
    let tol = rel * scale;
    let ids: Vec<u64> = model.edges.keys().copied().collect();
    let edges: HashMap<u64, std::sync::Arc<stepwright::tess::EdgePoly>> = ids
        .iter()
        .map(|&id| {
            (
                id,
                std::sync::Arc::new(stepwright::tess::discretize_edge(
                    &model.edges[&id],
                    tol,
                    opts.angular,
                )),
            )
        })
        .collect();
    let mut bad = 0;
    for f in &model.faces {
        let m = match stepwright::tess::tessellate_face(
            f,
            false,
            &edges,
            tol,
            opts.angular,
            opts.max_face_vertices,
        ) {
            Ok(m) => m,
            Err(e) => {
                println!(
                    "face #{} {}: FAILED {e}",
                    f.id,
                    f.surface.as_ref().map(|s| s.kind()).unwrap_or("-")
                );
                bad += 1;
                continue;
            }
        };
        let mut cnt: HashMap<([u64; 3], [u64; 3]), i32> = HashMap::new();
        for t in &m.indices {
            for k in 0..3 {
                let a = key(m.positions[t[k] as usize]);
                let b = key(m.positions[t[(k + 1) % 3] as usize]);
                if a == b {
                    continue;
                }
                let kk = if a < b { (a, b) } else { (b, a) };
                *cnt.entry(kk).or_insert(0) += 1;
            }
        }
        let mut missing = 0;
        let mut total = 0;
        let mut ecount: HashMap<u64, i32> = HashMap::new();
        for l in &f.loops {
            if let stepwright::model::Bound::Edges(es) = &l.bound {
                for (eid, _) in es {
                    *ecount.entry(*eid).or_insert(0) += 1;
                }
            }
        }
        for l in &f.loops {
            if let stepwright::model::Bound::Edges(es) = &l.bound {
                for (eid, _) in es {
                    let p = &edges[eid].pts;
                    for w in p.windows(2) {
                        let (a, b) = (key(w[0]), key(w[1]));
                        if a == b {
                            continue;
                        }
                        total += 1;
                        let kk = if a < b { (a, b) } else { (b, a) };
                        if cnt.get(&kk).copied().unwrap_or(0) != ecount[eid].min(2) {
                            missing += 1;
                            if std::env::var("FC_VERBOSE").is_ok() {
                                println!(
                                    "   seg {:?} -> {:?} used {}",
                                    w[0],
                                    w[1],
                                    cnt.get(&kk).copied().unwrap_or(0)
                                );
                            }
                        }
                    }
                }
            }
        }
        // interior edges used once = holes inside the face
        let boundary_keys: std::collections::HashSet<_> = f
            .loops
            .iter()
            .flat_map(|l| match &l.bound {
                stepwright::model::Bound::Edges(es) => es
                    .iter()
                    .flat_map(|(eid, _)| {
                        edges[eid]
                            .pts
                            .windows(2)
                            .map(|w| {
                                let (a, b) = (key(w[0]), key(w[1]));
                                if a < b {
                                    (a, b)
                                } else {
                                    (b, a)
                                }
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>(),
                _ => vec![],
            })
            .collect();
        let inner_open = cnt
            .iter()
            .filter(|(k, &c)| c == 1 && !boundary_keys.contains(*k))
            .count();
        if missing > 0 || inner_open > 0 {
            bad += 1;
            println!("face #{} {} same_sense {}: {missing}/{total} boundary segments wrong, {inner_open} interior open edges, {} tris", f.id, f.surface.as_ref().map(|s| s.kind()).unwrap_or("-"), f.same_sense, m.indices.len());
        }
    }
    println!("{bad} bad faces of {}", model.faces.len());
}
