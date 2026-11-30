//! Mesh writers: glTF 2.0 binary (GLB), STL (binary/ASCII), Wavefront OBJ, PLY and 3MF.

use crate::math::*;
use crate::model::Model;
use crate::tess::BodyMesh;
use std::fmt::Write as _;
use std::io::{self, Write};

pub struct Scene<'a> {
    pub model: &'a Model,
    pub meshes: &'a [BodyMesh],
}

const DEFAULT_COLOR: [f32; 4] = [0.72, 0.74, 0.77, 1.0];

#[derive(Clone, Copy, Debug)]
pub struct GltfOptions {
    /// Rotate Z-up CAD coordinates to glTF's Y-up convention.
    pub y_up: bool,
    /// Write metres (glTF convention) instead of millimetres.
    pub metres: bool,
}
impl Default for GltfOptions {
    fn default() -> Self {
        GltfOptions {
            y_up: true,
            metres: true,
        }
    }
}

fn json_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\r' => o.push_str("\\r"),
            '\t' => o.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(o, "\\u{:04x}", c as u32);
            }
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn fmt_f(x: f64) -> String {
    if x == x.trunc() && x.abs() < 1e15 {
        format!("{x:.1}")
    } else {
        format!("{x}")
    }
}

/// Write a GLB with one glTF mesh per body (primitives split by colour) and the assembly tree
/// as nodes.
pub fn write_glb<W: Write>(scene: &Scene, opts: GltfOptions, out: &mut W) -> io::Result<()> {
    let model = scene.model;
    let mut bin: Vec<u8> = Vec::new();
    let mut buffer_views = Vec::new();
    let mut accessors = Vec::new();
    let mut meshes_json = Vec::new();
    let mut materials: Vec<[f32; 4]> = Vec::new();
    let mat_index = |c: [f32; 4], materials: &mut Vec<[f32; 4]>| -> usize {
        if let Some(i) = materials.iter().position(|m| *m == c) {
            return i;
        }
        materials.push(c);
        materials.len() - 1
    };
    let mut body_mesh_idx: Vec<Option<usize>> = vec![None; model.bodies.len()];
    for (bi, bm) in scene.meshes.iter().enumerate() {
        let m = &bm.mesh;
        if m.indices.is_empty() {
            continue;
        }
        let body_col = model.bodies[bi].color;
        // group triangles by colour
        let mut by_col: Vec<([f32; 4], Vec<[u32; 3]>)> = Vec::new();
        let f32key = |i: u32| {
            let p = m.positions[i as usize];
            [
                (p.x as f32).to_bits(),
                (p.y as f32).to_bits(),
                (p.z as f32).to_bits(),
            ]
        };
        for &(first, count, col) in &m.groups {
            let c = col.or(body_col).unwrap_or(DEFAULT_COLOR);
            // drop triangles that collapse when positions are stored as f32
            let tris: Vec<[u32; 3]> = m.indices[first as usize..(first + count) as usize]
                .iter()
                .filter(|t| {
                    let (a, b, d) = (f32key(t[0]), f32key(t[1]), f32key(t[2]));
                    a != b && b != d && a != d
                })
                .copied()
                .collect();
            let tris = &tris[..];
            match by_col.iter_mut().find(|x| x.0 == c) {
                Some(x) => x.1.extend_from_slice(tris),
                None => by_col.push((c, tris.to_vec())),
            }
        }
        // positions + normals (shared by all primitives of this mesh)
        let pos_off = bin.len();
        let mut mn = [f32::INFINITY; 3];
        let mut mx = [f32::NEG_INFINITY; 3];
        for p in &m.positions {
            let q = [p.x as f32, p.y as f32, p.z as f32];
            for k in 0..3 {
                mn[k] = mn[k].min(q[k]);
                mx[k] = mx[k].max(q[k]);
                bin.extend_from_slice(&q[k].to_le_bytes());
            }
        }
        let pos_len = bin.len() - pos_off;
        let nrm_off = bin.len();
        for n in &m.normals {
            let l = n.norm();
            let q = if l > 0.0 { *n / l } else { V3::Z };
            for v in [q.x as f32, q.y as f32, q.z as f32] {
                bin.extend_from_slice(&v.to_le_bytes());
            }
        }
        let nrm_len = bin.len() - nrm_off;
        let bv_pos = buffer_views.len();
        buffer_views.push(format!(
            "{{\"buffer\":0,\"byteOffset\":{pos_off},\"byteLength\":{pos_len},\"target\":34962}}"
        ));
        let bv_nrm = buffer_views.len();
        buffer_views.push(format!(
            "{{\"buffer\":0,\"byteOffset\":{nrm_off},\"byteLength\":{nrm_len},\"target\":34962}}"
        ));
        let acc_pos = accessors.len();
        accessors.push(format!(
            "{{\"bufferView\":{bv_pos},\"componentType\":5126,\"count\":{},\"type\":\"VEC3\",\"min\":[{},{},{}],\"max\":[{},{},{}]}}",
            m.positions.len(),
            mn[0],
            mn[1],
            mn[2],
            mx[0],
            mx[1],
            mx[2]
        ));
        let acc_nrm = accessors.len();
        accessors.push(format!(
            "{{\"bufferView\":{bv_nrm},\"componentType\":5126,\"count\":{},\"type\":\"VEC3\"}}",
            m.normals.len()
        ));
        let mut prims = Vec::new();
        for (c, tris) in by_col {
            let idx_off = bin.len();
            for t in &tris {
                for &i in t {
                    bin.extend_from_slice(&i.to_le_bytes());
                }
            }
            let idx_len = bin.len() - idx_off;
            let bv = buffer_views.len();
            buffer_views.push(format!("{{\"buffer\":0,\"byteOffset\":{idx_off},\"byteLength\":{idx_len},\"target\":34963}}"));
            let acc = accessors.len();
            accessors.push(format!(
                "{{\"bufferView\":{bv},\"componentType\":5125,\"count\":{},\"type\":\"SCALAR\"}}",
                tris.len() * 3
            ));
            let mi = mat_index(c, &mut materials);
            prims.push(format!("{{\"attributes\":{{\"POSITION\":{acc_pos},\"NORMAL\":{acc_nrm}}},\"indices\":{acc},\"material\":{mi}}}"));
        }
        let name = &model.bodies[bi].name;
        body_mesh_idx[bi] = Some(meshes_json.len());
        let kind = match model.bodies[bi].kind {
            crate::model::BodyKind::Solid => "solid",
            crate::model::BodyKind::Shell => "shell",
        };
        meshes_json.push(format!(
            "{{\"name\":{},\"primitives\":[{}],\"extras\":{{\"kind\":\"{kind}\"}}}}",
            json_str(name),
            prims.join(",")
        ));
    }
    // nodes: model nodes; bodies become child nodes carrying the mesh
    let mut nodes_json: Vec<String> = Vec::new();
    // reserve indices: model node i -> json node i; body leaf nodes appended after
    let n_model = model.nodes.len();
    let mut extra: Vec<String> = Vec::new();
    for (i, n) in model.nodes.iter().enumerate() {
        let mut children: Vec<usize> = n.children.clone();
        for &b in &n.bodies {
            if let Some(mi) = body_mesh_idx[b] {
                let idx = n_model + extra.len();
                extra.push(format!(
                    "{{\"name\":{},\"mesh\":{mi}}}",
                    json_str(&model.bodies[b].name)
                ));
                children.push(idx);
            }
        }
        let mut s = format!("{{\"name\":{}", json_str(&n.name));
        if !n.xform.is_identity() {
            let m = n.xform.to_gltf();
            let parts: Vec<String> = m.iter().map(|x| fmt_f(*x)).collect();
            let _ = write!(s, ",\"matrix\":[{}]", parts.join(","));
        }
        if !children.is_empty() {
            let c: Vec<String> = children.iter().map(|c| c.to_string()).collect();
            let _ = write!(s, ",\"children\":[{}]", c.join(","));
        }
        s.push('}');
        nodes_json.push(s);
        let _ = i;
    }
    nodes_json.extend(extra);
    // top node: unit + axis conversion
    let top = nodes_json.len();
    let mut top_x = Xform::IDENTITY;
    if opts.metres {
        top_x = Xform::scale(0.001);
    }
    if opts.y_up {
        let r = Xform {
            m: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, -1.0, 0.0, 0.0],
            ],
        };
        top_x = r.then_after(&top_x);
    }
    let roots: Vec<String> = model.roots.iter().map(|r| r.to_string()).collect();
    let mut tn = String::from("{\"name\":\"stepwright\"");
    if !top_x.is_identity() {
        let parts: Vec<String> = top_x.to_gltf().iter().map(|x| fmt_f(*x)).collect();
        let _ = write!(tn, ",\"matrix\":[{}]", parts.join(","));
    }
    if !roots.is_empty() {
        let _ = write!(tn, ",\"children\":[{}]", roots.join(","));
    }
    tn.push('}');
    nodes_json.push(tn);
    let mats: Vec<String> = materials
        .iter()
        .map(|c| {
            let blend = if c[3] < 0.999 { ",\"alphaMode\":\"BLEND\"" } else { "" };
            format!(
                "{{\"pbrMetallicRoughness\":{{\"baseColorFactor\":[{},{},{},{}],\"metallicFactor\":0.1,\"roughnessFactor\":0.6}}{blend},\"doubleSided\":false}}",
                c[0], c[1], c[2], c[3]
            )
        })
        .collect();
    while bin.len() % 4 != 0 {
        bin.push(0);
    }
    let mut json = String::new();
    let _ = write!(
        json,
        "{{\"asset\":{{\"version\":\"2.0\",\"generator\":\"stepwright {}\"}},\"scene\":0,\"scenes\":[{{\"nodes\":[{top}]}}],\"nodes\":[{}],\"meshes\":[{}],\"materials\":[{}],\"accessors\":[{}],\"bufferViews\":[{}],\"buffers\":[{{\"byteLength\":{}}}]}}",
        env!("CARGO_PKG_VERSION"),
        nodes_json.join(","),
        meshes_json.join(","),
        mats.join(","),
        accessors.join(","),
        buffer_views.join(","),
        bin.len()
    );
    let mut jb = json.into_bytes();
    while jb.len() % 4 != 0 {
        jb.push(b' ');
    }
    let total = 12 + 8 + jb.len() + if bin.is_empty() { 0 } else { 8 + bin.len() };
    out.write_all(b"glTF")?;
    out.write_all(&2u32.to_le_bytes())?;
    out.write_all(&(total as u32).to_le_bytes())?;
    out.write_all(&(jb.len() as u32).to_le_bytes())?;
    out.write_all(b"JSON")?;
    out.write_all(&jb)?;
    if !bin.is_empty() {
        out.write_all(&(bin.len() as u32).to_le_bytes())?;
        out.write_all(b"BIN\0")?;
        out.write_all(&bin)?;
    }
    Ok(())
}

/// Iterate world-space triangles of all instances (millimetres).
pub fn world_triangles<'a>(scene: &'a Scene) -> impl Iterator<Item = (usize, [V3; 3])> + 'a {
    scene
        .model
        .instances()
        .into_iter()
        .enumerate()
        .flat_map(move |(ii, inst)| {
            let m = &scene.meshes[inst.body].mesh;
            let flip = inst.xform.det3() < 0.0;
            let x = inst.xform;
            m.indices.iter().map(move |t| {
                let mut p = [
                    x.point(m.positions[t[0] as usize]),
                    x.point(m.positions[t[1] as usize]),
                    x.point(m.positions[t[2] as usize]),
                ];
                if flip {
                    p.swap(1, 2);
                }
                (ii, p)
            })
        })
}

pub fn write_stl_binary<W: Write>(scene: &Scene, out: &mut W) -> io::Result<()> {
    let tris: Vec<[V3; 3]> = world_triangles(scene).map(|x| x.1).collect();
    let mut header = [0u8; 80];
    let h = b"binary STL written by stepwright";
    header[..h.len()].copy_from_slice(h);
    out.write_all(&header)?;
    out.write_all(&(tris.len() as u32).to_le_bytes())?;
    let mut buf = Vec::with_capacity(tris.len() * 50);
    for t in &tris {
        let n = (t[1] - t[0]).cross(t[2] - t[0]).normalized();
        for v in [n, t[0], t[1], t[2]] {
            for c in [v.x as f32, v.y as f32, v.z as f32] {
                buf.extend_from_slice(&c.to_le_bytes());
            }
        }
        buf.extend_from_slice(&[0, 0]);
    }
    out.write_all(&buf)
}

pub fn write_stl_ascii<W: Write>(scene: &Scene, out: &mut W) -> io::Result<()> {
    let mut s = String::from("solid stepwright\n");
    for (_, t) in world_triangles(scene) {
        let n = (t[1] - t[0]).cross(t[2] - t[0]).normalized();
        let _ = writeln!(
            s,
            "  facet normal {:e} {:e} {:e}\n    outer loop",
            n.x, n.y, n.z
        );
        for v in t {
            let _ = writeln!(s, "      vertex {:e} {:e} {:e}", v.x, v.y, v.z);
        }
        s.push_str("    endloop\n  endfacet\n");
    }
    s.push_str("endsolid stepwright\n");
    out.write_all(s.as_bytes())
}

/// OBJ with one object per instance (welded vertices within an instance) and an MTL-free
/// colour comment per group.
pub fn write_obj<W: Write>(scene: &Scene, out: &mut W) -> io::Result<()> {
    let mut s = String::from("# written by stepwright\n");
    let mut base = 1usize;
    for (ii, inst) in scene.model.instances().iter().enumerate() {
        let m = &scene.meshes[inst.body].mesh;
        if m.indices.is_empty() {
            continue;
        }
        let name = &scene.model.bodies[inst.body].name;
        let _ = writeln!(
            s,
            "o {}_{}",
            if name.is_empty() {
                "body"
            } else {
                name.as_str()
            }
            .replace(' ', "_"),
            ii
        );
        for p in &m.positions {
            let q = inst.xform.point(*p);
            let _ = writeln!(s, "v {} {} {}", q.x, q.y, q.z);
        }
        for n in &m.normals {
            let q = inst.xform.vector(*n).normalized();
            let _ = writeln!(s, "vn {:.6} {:.6} {:.6}", q.x, q.y, q.z);
        }
        let flip = inst.xform.det3() < 0.0;
        for t in &m.indices {
            let (a, b, c) = (
                t[0] as usize + base,
                t[1] as usize + base,
                t[2] as usize + base,
            );
            let (b, c) = if flip { (c, b) } else { (b, c) };
            let _ = writeln!(s, "f {a}//{a} {b}//{b} {c}//{c}");
        }
        base += m.positions.len();
    }
    out.write_all(s.as_bytes())
}

pub fn write_ply<W: Write>(scene: &Scene, out: &mut W) -> io::Result<()> {
    let insts = scene.model.instances();
    let nv: usize = insts
        .iter()
        .map(|i| scene.meshes[i.body].mesh.positions.len())
        .sum();
    let nf: usize = insts
        .iter()
        .map(|i| scene.meshes[i.body].mesh.indices.len())
        .sum();
    let header = format!(
        "ply\nformat binary_little_endian 1.0\ncomment written by stepwright\nelement vertex {nv}\nproperty float x\nproperty float y\nproperty float z\nproperty float nx\nproperty float ny\nproperty float nz\nelement face {nf}\nproperty list uchar uint vertex_indices\nend_header\n"
    );
    out.write_all(header.as_bytes())?;
    let mut buf = Vec::new();
    for inst in &insts {
        let m = &scene.meshes[inst.body].mesh;
        for (p, n) in m.positions.iter().zip(&m.normals) {
            let q = inst.xform.point(*p);
            let nn = inst.xform.vector(*n).normalized();
            for c in [q.x, q.y, q.z, nn.x, nn.y, nn.z] {
                buf.extend_from_slice(&(c as f32).to_le_bytes());
            }
        }
    }
    let mut base = 0u32;
    for inst in &insts {
        let m = &scene.meshes[inst.body].mesh;
        let flip = inst.xform.det3() < 0.0;
        for t in &m.indices {
            buf.push(3);
            let (a, b, c) = if flip {
                (t[0], t[2], t[1])
            } else {
                (t[0], t[1], t[2])
            };
            for i in [a, b, c] {
                buf.extend_from_slice(&(i + base).to_le_bytes());
            }
        }
        base += m.positions.len() as u32;
    }
    out.write_all(&buf)
}

/// 3MF (core spec): one object per body, build items per instance; welded vertices.
pub fn write_3mf<W: Write>(scene: &Scene, out: &mut W) -> io::Result<()> {
    let model = scene.model;
    let mut x = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<model unit=\"millimeter\" xml:lang=\"en-US\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">\n <metadata name=\"Application\">stepwright</metadata>\n <resources>\n");
    let mut obj_id: Vec<Option<usize>> = vec![None; model.bodies.len()];
    let mut next = 1usize;
    for (bi, bm) in scene.meshes.iter().enumerate() {
        let m = &bm.mesh;
        if m.indices.is_empty() {
            continue;
        }
        // weld by exact position
        let mut map: std::collections::HashMap<[u64; 3], usize> = std::collections::HashMap::new();
        let mut verts: Vec<V3> = Vec::new();
        let ids: Vec<usize> = m
            .positions
            .iter()
            .map(|p| {
                *map.entry([p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
                    .or_insert_with(|| {
                        verts.push(*p);
                        verts.len() - 1
                    })
            })
            .collect();
        let name = xml_escape(&model.bodies[bi].name);
        let _ = writeln!(
            x,
            "  <object id=\"{next}\" type=\"model\" name=\"{name}\">\n   <mesh>\n    <vertices>"
        );
        for v in &verts {
            let _ = writeln!(
                x,
                "     <vertex x=\"{}\" y=\"{}\" z=\"{}\"/>",
                v.x as f32, v.y as f32, v.z as f32
            );
        }
        x.push_str("    </vertices>\n    <triangles>\n");
        for t in &m.indices {
            let (a, b, c) = (ids[t[0] as usize], ids[t[1] as usize], ids[t[2] as usize]);
            if a == b || b == c || a == c {
                continue;
            }
            let _ = writeln!(x, "     <triangle v1=\"{a}\" v2=\"{b}\" v3=\"{c}\"/>");
        }
        x.push_str("    </triangles>\n   </mesh>\n  </object>\n");
        obj_id[bi] = Some(next);
        next += 1;
    }
    x.push_str(" </resources>\n <build>\n");
    for inst in model.instances() {
        if let Some(id) = obj_id[inst.body] {
            let m = &inst.xform.m;
            let _ = writeln!(
                x,
                "  <item objectid=\"{id}\" transform=\"{} {} {} {} {} {} {} {} {} {} {} {}\"/>",
                m[0][0],
                m[1][0],
                m[2][0],
                m[0][1],
                m[1][1],
                m[2][1],
                m[0][2],
                m[1][2],
                m[2][2],
                m[0][3],
                m[1][3],
                m[2][3]
            );
        }
    }
    x.push_str(" </build>\n</model>\n");
    let content_types = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\"><Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/><Default Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\"/></Types>\n";
    let rels = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\"><Relationship Target=\"/3D/3dmodel.model\" Id=\"rel0\" Type=\"http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel\"/></Relationships>\n";
    let files: Vec<(&str, &[u8])> = vec![
        ("[Content_Types].xml", content_types.as_bytes()),
        ("_rels/.rels", rels.as_bytes()),
        ("3D/3dmodel.model", x.as_bytes()),
    ];
    write_zip_stored(&files, out)
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn crc32(data: &[u8]) -> u32 {
    static TABLE: std::sync::OnceLock<[u32; 256]> = std::sync::OnceLock::new();
    let t = TABLE.get_or_init(|| {
        let mut t = [0u32; 256];
        for (i, e) in t.iter_mut().enumerate() {
            let mut c = i as u32;
            for _ in 0..8 {
                c = if c & 1 != 0 {
                    0xEDB8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
            }
            *e = c;
        }
        t
    });
    let mut c = 0xFFFF_FFFFu32;
    for &b in data {
        c = t[((c ^ b as u32) & 0xFF) as usize] ^ (c >> 8);
    }
    c ^ 0xFFFF_FFFF
}

/// Minimal ZIP writer (stored entries, ZIP64 not supported).
pub fn write_zip_stored<W: Write>(files: &[(&str, &[u8])], out: &mut W) -> io::Result<()> {
    let mut central = Vec::new();
    let mut offset = 0u32;
    for (name, data) in files {
        let crc = crc32(data);
        let n = name.as_bytes();
        let mut h = Vec::new();
        h.extend_from_slice(&0x0403_4b50u32.to_le_bytes());
        h.extend_from_slice(&20u16.to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes()); // stored
        h.extend_from_slice(&0u16.to_le_bytes());
        h.extend_from_slice(&0x21u16.to_le_bytes());
        h.extend_from_slice(&crc.to_le_bytes());
        h.extend_from_slice(&(data.len() as u32).to_le_bytes());
        h.extend_from_slice(&(data.len() as u32).to_le_bytes());
        h.extend_from_slice(&(n.len() as u16).to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes());
        h.extend_from_slice(n);
        out.write_all(&h)?;
        out.write_all(data)?;
        let mut c = Vec::new();
        c.extend_from_slice(&0x0201_4b50u32.to_le_bytes());
        c.extend_from_slice(&20u16.to_le_bytes());
        c.extend_from_slice(&20u16.to_le_bytes());
        c.extend_from_slice(&0u16.to_le_bytes());
        c.extend_from_slice(&0u16.to_le_bytes());
        c.extend_from_slice(&0u16.to_le_bytes());
        c.extend_from_slice(&0x21u16.to_le_bytes());
        c.extend_from_slice(&crc.to_le_bytes());
        c.extend_from_slice(&(data.len() as u32).to_le_bytes());
        c.extend_from_slice(&(data.len() as u32).to_le_bytes());
        c.extend_from_slice(&(n.len() as u16).to_le_bytes());
        c.extend_from_slice(&[0u8; 8]);
        c.extend_from_slice(&0u32.to_le_bytes());
        c.extend_from_slice(&offset.to_le_bytes());
        c.extend_from_slice(n);
        central.extend_from_slice(&c);
        offset += (h.len() + data.len()) as u32;
    }
    out.write_all(&central)?;
    let mut e = Vec::new();
    e.extend_from_slice(&0x0605_4b50u32.to_le_bytes());
    e.extend_from_slice(&[0u8; 4]);
    e.extend_from_slice(&(files.len() as u16).to_le_bytes());
    e.extend_from_slice(&(files.len() as u16).to_le_bytes());
    e.extend_from_slice(&(central.len() as u32).to_le_bytes());
    e.extend_from_slice(&offset.to_le_bytes());
    e.extend_from_slice(&0u16.to_le_bytes());
    out.write_all(&e)
}
