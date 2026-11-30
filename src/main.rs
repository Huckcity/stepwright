use std::io::{BufWriter, Write};
use std::time::Instant;
use stepwright::{export, stats, TessOptions};

const USAGE: &str = "stepwright — STEP/IGES B-rep to mesh converter

USAGE:
    stepwright <input.step|.stp|.igs|.iges> [options]

OPTIONS:
    -o, --output <file>   Output file: .glb, .stl, .obj, .ply or .3mf (default: none)
    --out-dir <dir>       Batch mode: convert every input into <dir>/<name>.<format>
    --format <ext>        Output format for batch mode (default stl)
    --tol <mm>            Absolute chordal tolerance in millimetres
    --rel <fraction>      Chordal tolerance relative to model size (default 0.001)
    --angle <degrees>     Angular tolerance (default 28.6)
    --ascii               Write ASCII STL instead of binary
    --zup                 GLB: keep CAD Z-up axes (default converts to glTF Y-up)
    --mm                  GLB: keep millimetres (default converts to metres)
    --report <file.json>  Write per-instance measurements (volume, area, watertightness)
    --info                Print a summary of the model
    -q, --quiet           No progress output
    -h, --help            Show this help
    -V, --version         Show version
";

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{USAGE}");
        return;
    }
    if args.iter().any(|a| a == "-V" || a == "--version") {
        println!("stepwright {}", env!("CARGO_PKG_VERSION"));
        return;
    }
    let mut inputs: Vec<String> = vec![];
    let mut out_dir: Option<String> = None;
    let mut format = String::from("stl");
    let mut output: Option<String> = None;
    let mut report: Option<String> = None;
    let mut opts = TessOptions::default();
    let mut tol_mm: Option<f64> = None;
    let (mut ascii, mut zup, mut mm, mut info, mut quiet) = (false, false, false, false, false);
    let mut i = 0;
    let next = |i: &mut usize| -> String {
        *i += 1;
        args.get(*i).cloned().unwrap_or_else(|| {
            eprintln!("missing value for {}", args[*i - 1]);
            std::process::exit(2)
        })
    };
    while i < args.len() {
        match args[i].as_str() {
            "-o" | "--output" => output = Some(next(&mut i)),
            "--tol" => tol_mm = next(&mut i).parse().ok(),
            "--rel" => opts.relative = next(&mut i).parse().unwrap_or(opts.relative),
            "--angle" => {
                opts.angular = next(&mut i)
                    .parse::<f64>()
                    .map(|d| d.to_radians())
                    .unwrap_or(opts.angular)
            }
            "--report" => report = Some(next(&mut i)),
            "--out-dir" => out_dir = Some(next(&mut i)),
            "--format" => format = next(&mut i).trim_start_matches('.').to_ascii_lowercase(),
            "--ascii" => ascii = true,
            "--zup" => zup = true,
            "--mm" => mm = true,
            "--info" => info = true,
            "-q" | "--quiet" => quiet = true,
            a if a.starts_with('-') => {
                eprintln!("unknown option {a}\n\n{USAGE}");
                std::process::exit(2);
            }
            a => inputs.push(a.to_string()),
        }
        i += 1;
    }
    if inputs.is_empty() {
        eprintln!("no input file\n\n{USAGE}");
        std::process::exit(2);
    }
    let flags = Flags {
        ascii,
        zup,
        mm,
        info,
        quiet,
    };
    if inputs.len() > 1 || out_dir.is_some() {
        let dir = out_dir.unwrap_or_else(|| ".".into());
        let _ = std::fs::create_dir_all(&dir);
        let mut failed = 0;
        for inp in &inputs {
            let stem = std::path::Path::new(inp)
                .file_stem()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| "out".into());
            let out = format!("{dir}/{stem}.{format}");
            if !run_one(inp, Some(&out), None, &opts, tol_mm, flags) {
                failed += 1;
            }
        }
        if failed > 0 {
            eprintln!("{failed} of {} files failed", inputs.len());
            std::process::exit(1);
        }
        return;
    }
    if !run_one(
        &inputs[0],
        output.as_deref(),
        report.as_deref(),
        &opts,
        tol_mm,
        flags,
    ) {
        std::process::exit(1);
    }
}

#[derive(Clone, Copy)]
struct Flags {
    ascii: bool,
    zup: bool,
    mm: bool,
    info: bool,
    quiet: bool,
}

fn run_one(
    input: &str,
    output: Option<&str>,
    report: Option<&str>,
    opts: &TessOptions,
    tol_mm: Option<f64>,
    flags: Flags,
) -> bool {
    let Flags {
        ascii,
        zup,
        mm,
        info,
        quiet,
    } = flags;
    let mut opts = opts.clone();
    let t0 = Instant::now();
    let bytes = match std::fs::read(input) {
        Ok(b) => b,
        Err(e) => {
            eprintln!("cannot read {input}: {e}");
            return false;
        }
    };
    let model = match stepwright::read(&bytes) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("{input}: {e}");
            return false;
        }
    };
    let t_read = t0.elapsed().as_secs_f64();
    if let Some(t) = tol_mm {
        opts.linear = Some(t / stepwright::native_to_mm(&model));
    }
    let tess = stepwright::tessellate(&model, &opts);
    let t_tess = t0.elapsed().as_secs_f64() - t_read;
    let insts = model.instances();
    let failed: usize = tess.meshes.iter().map(|m| m.failed_faces.len()).sum();
    let tris: usize = insts
        .iter()
        .map(|i| tess.meshes[i.body].mesh.indices.len())
        .sum();
    if info {
        println!("file: {input}");
        println!("source: {}  schema: {}", model.source_system, model.schema);
        println!(
            "faces: {}  edges: {}  bodies: {}  instances: {}  nodes: {}",
            model.faces.len(),
            model.edges.len(),
            model.bodies.len(),
            insts.len(),
            model.nodes.len()
        );
        println!("mm per unit: {}", stepwright::native_to_mm(&model));
        for w in model.warnings.iter().take(30) {
            println!("warning: {w}");
        }
        for m in tess.meshes.iter() {
            for (id, e) in m.failed_faces.iter().take(20) {
                println!("failed face #{id}: {e}");
            }
        }
    }
    if let Some(out) = &output {
        let f = std::fs::File::create(out).unwrap_or_else(|e| {
            eprintln!("cannot create {out}: {e}");
            std::process::exit(1)
        });
        let mut w = BufWriter::new(f);
        let scene = tess.export();
        let ext = out.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
        let r = match ext.as_str() {
            "glb" => export::write_glb(
                &scene,
                export::GltfOptions {
                    y_up: !zup,
                    metres: !mm,
                },
                &mut w,
            ),
            "stl" => {
                if ascii {
                    export::write_stl_ascii(&scene, &mut w)
                } else {
                    export::write_stl_binary(&scene, &mut w)
                }
            }
            "obj" => export::write_obj(&scene, &mut w),
            "ply" => export::write_ply(&scene, &mut w),
            "3mf" => export::write_3mf(&scene, &mut w),
            _ => {
                eprintln!("unknown output format .{ext} (use glb, stl, obj, ply or 3mf)");
                std::process::exit(2)
            }
        };
        if let Err(e) = r.and_then(|_| w.flush()) {
            eprintln!("write failed: {e}");
            std::process::exit(1);
        }
    }
    if let Some(rp) = &report {
        let mut s = String::from("{\n");
        s += &format!("\"file\": {:?},\n\"read_s\": {t_read:.4},\n\"tess_s\": {t_tess:.4},\n\"tolerance\": {},\n\"tolerance_mm\": {},\n\"faces\": {},\n\"failed_faces\": {failed},\n\"triangles\": {tris},\n\"instances\": [\n", input, tess.tolerance, tess.tolerance * stepwright::native_to_mm(&model), model.faces.len());
        for (k, inst) in insts.iter().enumerate() {
            let mut st = stats::measure(&tess.meshes[inst.body].mesh, &inst.xform);
            if st.bbox.is_empty() {
                st.bbox = stepwright::math::Aabb {
                    min: stepwright::math::V3::ZERO,
                    max: stepwright::math::V3::ZERO,
                };
            }
            let b = &model.bodies[inst.body];
            let kind = match b.kind {
                stepwright::model::BodyKind::Solid => "solid",
                stepwright::model::BodyKind::Shell => "shell",
            };
            s += &format!(
                "  {{\"body\": {}, \"name\": {:?}, \"kind\": \"{kind}\", \"faces\": {}, \"failed_faces\": {}, \"triangles\": {}, \"volume\": {}, \"area\": {}, \"bbox\": [{},{},{},{},{},{}], \"boundary_edges\": {}, \"bad_edges\": {}}}{}\n",
                inst.body,
                b.name,
                b.faces.len(),
                tess.meshes[inst.body].failed_faces.len(),
                st.triangles,
                st.volume,
                st.area,
                st.bbox.min.x, st.bbox.min.y, st.bbox.min.z, st.bbox.max.x, st.bbox.max.y, st.bbox.max.z,
                st.boundary_edges,
                st.bad_edges,
                if k + 1 < insts.len() { "," } else { "" }
            );
        }
        s += "]\n}\n";
        std::fs::write(rp, s).unwrap_or_else(|e| eprintln!("cannot write report: {e}"));
    }
    if !quiet {
        eprintln!(
            "{input}: {} faces, {} instances, {} triangles, {} failed faces, read {:.3}s, tessellate {:.3}s",
            model.faces.len(),
            insts.len(),
            tris,
            failed,
            t_read,
            t_tess
        );
    }
    true
}
