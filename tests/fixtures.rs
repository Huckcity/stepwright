//! Fixture tests: synthetic STEP/IGES parts (generated with bench/gen_synth.py, MIT) checked
//! against exact B-rep values computed by OpenCascade (bench/judge/occt_ref.py), recorded in
//! tests/fixtures/expected.json, so CI needs neither the benchmark corpus nor OpenCascade.

use stepwright::model::BodyKind;
use stepwright::{export, stats, TessOptions};

fn fixtures() -> Vec<(String, serde_json::Value)> {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");
    let exp: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(format!("{dir}/expected.json")).unwrap())
            .unwrap();
    let mut v: Vec<(String, serde_json::Value)> = exp
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (format!("{dir}/{k}"), v.clone()))
        .collect();
    v.sort_by(|a, b| a.0.cmp(&b.0));
    v
}

#[test]
fn fixtures_match_exact_brep_values() {
    let mut failures = vec![];
    for (path, exp) in fixtures() {
        let model = stepwright::read(&std::fs::read(&path).unwrap())
            .unwrap_or_else(|e| panic!("{path}: {e}"));
        let t = stepwright::tessellate(
            &model,
            &TessOptions {
                relative: 0.0005,
                ..Default::default()
            },
        );
        let mm = stepwright::native_to_mm(&model);
        let tol_mm = t.tolerance * mm;
        let failed: usize = t.meshes.iter().map(|m| m.failed_faces.len()).sum();
        let (mut vol, mut area, mut solids, mut open) = (0.0, 0.0, 0usize, 0usize);
        let mut bb = stepwright::math::Aabb::EMPTY;
        for inst in model.instances() {
            let st = stats::measure(&t.meshes[inst.body].mesh, &inst.xform);
            area += st.area;
            bb.merge(&st.bbox);
            if model.bodies[inst.body].kind == BodyKind::Solid {
                solids += 1;
                vol += st.volume;
                if !st.watertight() {
                    open += 1;
                }
            }
        }
        let rv = exp["volume"].as_f64().unwrap();
        let ra = exp["solid_area"].as_f64().unwrap() + exp["free_area"].as_f64().unwrap();
        let ras = exp["solid_area"].as_f64().unwrap();
        let rs = exp["n_solids"].as_u64().unwrap() as usize;
        let name = path.rsplit('/').next().unwrap();
        let mut why = vec![];
        if failed > 0 {
            why.push(format!("{failed} failed faces"));
        }
        if solids != rs {
            why.push(format!("solids {solids} != {rs}"));
        }
        if open > 0 {
            why.push(format!("{open} open solids"));
        }
        if (vol - rv).abs() > 1.5 * tol_mm * ras + 1e-9 * rv.max(1.0) {
            why.push(format!("volume {vol} vs {rv}"));
        }
        if ra > 0.0 && ((area - ra) / ra).abs() > 0.015 {
            why.push(format!("area {area} vs {ra}"));
        }
        if !why.is_empty() {
            failures.push(format!("{name}: {}", why.join(", ")));
        }
    }
    assert!(
        failures.is_empty(),
        "fixture failures:\n{}",
        failures.join("\n")
    );
}

#[test]
fn exports_are_well_formed() {
    let (path, _) = fixtures()
        .into_iter()
        .find(|(p, _)| p.contains("assembly_01"))
        .unwrap();
    let model = stepwright::read(&std::fs::read(&path).unwrap()).unwrap();
    let t = stepwright::tessellate(&model, &TessOptions::default());
    let scene = t.export();
    let tris: usize = model
        .instances()
        .iter()
        .map(|i| t.meshes[i.body].mesh.indices.len())
        .sum();

    let mut glb = vec![];
    export::write_glb(&scene, Default::default(), &mut glb).unwrap();
    assert_eq!(&glb[0..4], b"glTF");
    assert_eq!(
        u32::from_le_bytes(glb[8..12].try_into().unwrap()) as usize,
        glb.len()
    );
    let jlen = u32::from_le_bytes(glb[12..16].try_into().unwrap()) as usize;
    let json: serde_json::Value = serde_json::from_slice(&glb[20..20 + jlen]).unwrap();
    assert_eq!(json["asset"]["version"], "2.0");
    assert!(json["meshes"].as_array().unwrap().len() == model.bodies.len());

    let mut stl = vec![];
    export::write_stl_binary(&scene, &mut stl).unwrap();
    let n = u32::from_le_bytes(stl[80..84].try_into().unwrap()) as usize;
    assert_eq!(n, tris);
    assert_eq!(stl.len(), 84 + 50 * n);

    let mut m3 = vec![];
    export::write_3mf(&scene, &mut m3).unwrap();
    assert_eq!(&m3[0..4], &[0x50, 0x4b, 0x03, 0x04]);
    let s = String::from_utf8_lossy(&m3);
    assert!(s.contains("3D/3dmodel.model") && s.contains("<build>"));

    let mut obj = vec![];
    export::write_obj(&scene, &mut obj).unwrap();
    assert_eq!(
        String::from_utf8_lossy(&obj)
            .lines()
            .filter(|l| l.starts_with("f "))
            .count(),
        tris
    );

    let mut ply = vec![];
    export::write_ply(&scene, &mut ply).unwrap();
    assert!(String::from_utf8_lossy(&ply[..400]).contains(&format!("element face {tris}")));
}

#[test]
fn assembly_structure_and_colours() {
    let (path, _) = fixtures()
        .into_iter()
        .find(|(p, _)| p.contains("assembly_01"))
        .unwrap();
    let model = stepwright::read(&std::fs::read(&path).unwrap()).unwrap();
    assert_eq!(model.bodies.len(), 5, "shared part definitions");
    assert_eq!(model.instances().len(), 14, "placed instances");
    assert!(model
        .bodies
        .iter()
        .all(|b| b.color.is_some() || model.faces.iter().any(|f| f.color.is_some())));
}

#[test]
fn rejects_garbage() {
    assert!(stepwright::read(b"hello world").is_err());
    assert!(stepwright::read(b"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.)\n").is_err());
}
