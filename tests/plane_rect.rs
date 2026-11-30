use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation};
#[test]
fn rect_constraints() {
    let pts = [(-2.731847993664e-16, 2.638), (-5.611488963786e-16, 0.0), (0.1, 0.0), (0.1, 2.638)];
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> = ConstrainedDelaunayTriangulation::new();
    let hs: Vec<_> = pts.iter().map(|p| cdt.insert(Point2::new(p.0, p.1)).unwrap()).collect();
    for i in 0..4 {
        let r = cdt.try_add_constraint(hs[i], hs[(i + 1) % 4]);
        println!("constraint {i}: {} exists {}", r.len(), cdt.exists_constraint(hs[i], hs[(i + 1) % 4]));
    }
    println!("faces {} vertices {}", cdt.num_inner_faces(), cdt.num_vertices());
}
