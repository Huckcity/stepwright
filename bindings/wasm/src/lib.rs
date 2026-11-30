//! WebAssembly bindings: load a STEP/IGES file, tessellate, and export meshes.
use stepwright::{export, stats, TessOptions};
use wasm_bindgen::prelude::*;

fn now_ms() -> f64 {
    js_sys_now()
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_namespace = Date, js_name = now)]
    fn js_sys_now() -> f64;
}

/// A loaded and tessellated model.
#[wasm_bindgen]
pub struct Model {
    model: stepwright::Model,
    meshes: Vec<stepwright::BodyMesh>,
    tolerance: f64,
    read_ms: f64,
    tess_ms: f64,
}

fn json_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => o.push(' '),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

#[wasm_bindgen]
impl Model {
    /// Parse and tessellate. `relative` is the chordal tolerance as a fraction of the model
    /// size; `angle_deg` the angular tolerance.
    #[wasm_bindgen(constructor)]
    pub fn new(bytes: &[u8], relative: f64, angle_deg: f64) -> Result<Model, JsValue> {
        let t0 = now_ms();
        let model = stepwright::read(bytes).map_err(|e| JsValue::from_str(&e.to_string()))?;
        let t1 = now_ms();
        let opts = TessOptions {
            relative,
            angular: angle_deg.to_radians(),
            ..Default::default()
        };
        let t = stepwright::tessellate(&model, &opts);
        let (meshes, tolerance) = (t.meshes, t.tolerance);
        let t2 = now_ms();
        Ok(Model {
            model,
            meshes,
            tolerance,
            read_ms: t1 - t0,
            tess_ms: t2 - t1,
        })
    }

    fn scene(&self) -> export::Scene<'_> {
        export::Scene {
            model: &self.model,
            meshes: &self.meshes,
        }
    }

    /// Export as "glb", "stl", "obj", "ply" or "3mf".
    pub fn export(&self, format: &str) -> Result<Vec<u8>, JsValue> {
        let mut out = Vec::new();
        let s = self.scene();
        let r = match format {
            "glb" => export::write_glb(&s, export::GltfOptions::default(), &mut out),
            "stl" => export::write_stl_binary(&s, &mut out),
            "obj" => export::write_obj(&s, &mut out),
            "ply" => export::write_ply(&s, &mut out),
            "3mf" => export::write_3mf(&s, &mut out),
            _ => return Err(JsValue::from_str("unknown format")),
        };
        r.map_err(|e| JsValue::from_str(&e.to_string()))?;
        Ok(out)
    }

    /// Summary as JSON: counts, timings, units, per-instance measurements, tree, warnings.
    pub fn info(&self) -> String {
        let insts = self.model.instances();
        let mut tris = 0usize;
        let mut vol = 0.0;
        let mut area = 0.0;
        let mut open = 0usize;
        let mut solids = 0usize;
        let mut parts = Vec::new();
        for i in &insts {
            let m = &self.meshes[i.body].mesh;
            let st = stats::measure(m, &i.xform);
            tris += st.triangles;
            area += st.area;
            let solid = self.model.bodies[i.body].kind == stepwright::model::BodyKind::Solid;
            if solid {
                solids += 1;
                vol += st.volume;
                if !st.watertight() {
                    open += 1;
                }
            }
            let name = i
                .path
                .iter()
                .rev()
                .map(|&n| self.model.nodes[n].name.as_str())
                .find(|s| !s.is_empty())
                .unwrap_or("");
            let bname = &self.model.bodies[i.body].name;
            parts.push(format!(
                "{{\"name\":{},\"body\":{},\"solid\":{},\"triangles\":{},\"volume\":{},\"area\":{},\"watertight\":{}}}",
                json_str(name),
                json_str(bname),
                solid,
                st.triangles,
                if st.volume.is_finite() { st.volume } else { 0.0 },
                st.area,
                st.watertight()
            ));
        }
        let failed: usize = self.meshes.iter().map(|m| m.failed_faces.len()).sum();
        let warns: Vec<String> = self
            .model
            .warnings
            .iter()
            .take(20)
            .map(|w| json_str(w))
            .collect();
        format!(
            "{{\"source\":{},\"schema\":{},\"faces\":{},\"failed_faces\":{},\"bodies\":{},\"instances\":{},\"solids\":{},\"open_solids\":{},\"triangles\":{},\"volume_mm3\":{},\"area_mm2\":{},\"tolerance\":{},\"mm_per_unit\":{},\"read_ms\":{:.1},\"tess_ms\":{:.1},\"parts\":[{}],\"warnings\":[{}]}}",
            json_str(&self.model.source_system),
            json_str(&self.model.schema),
            self.model.faces.len(),
            failed,
            self.model.bodies.len(),
            insts.len(),
            solids,
            open,
            tris,
            vol,
            area,
            self.tolerance,
            stepwright::native_to_mm(&self.model),
            self.read_ms,
            self.tess_ms,
            parts.join(","),
            warns.join(",")
        )
    }
}

/// Library version.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}
