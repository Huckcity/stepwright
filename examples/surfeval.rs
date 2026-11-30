//! Evaluate a face's surface at given (u, v): surfeval FILE FACE_ID u v
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let model = stepwright::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let id: u64 = a[2].parse().unwrap();
    let f = model.faces.iter().find(|f| f.id == id).unwrap();
    let s = f.surface.as_ref().unwrap();
    for k in (3..a.len()).step_by(2) {
        let (u, v): (f64, f64) = (a[k].parse().unwrap(), a[k + 1].parse().unwrap());
        let p = s.eval(u, v);
        println!("{u} {v} -> {:.9} {:.9} {:.9}", p.x, p.y, p.z);
    }
}
