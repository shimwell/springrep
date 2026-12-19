//! The rim keeps its section where the round it meets ends flush.
use springrep::{
    blend::fillet_edges,
    boolean::union,
    check,
    math::{Frame, Vec3},
    measure,
    primitive::block,
};

#[test]
fn a_rim_continues_across_both_flat_ends_of_an_eave() {
    let house = block(
        &Frame::new(Vec3::new(0., 0., -3.), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(12., 8., 3.),
        "house",
    )
    .unwrap();
    let slab = block(
        &Frame::new(Vec3::new(-1., -1., 0.), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(14., 10., 2.),
        "slab",
    )
    .unwrap();
    let b = union(&house, &slab).unwrap();
    let round = |b: &springrep::topo::Brep, y, r, name| {
        let e = measure::edge_at(b, Vec3::new(6., y, 0.)).unwrap().0;
        fillet_edges(b, &[e], r, name).unwrap()
    };
    let b = round(&b, 0., 0.8, "eave");
    let out = round(&b, -1., 0.4, "rim");
    assert!(check::check(&out).is_empty());
    // In yz the eave centre is (-0.8,-0.8). The rim centre
    // (-0.6,h) is 1.2 away. Intersect its circle with z=0.
    let h = (1.2_f64.powi(2) - 0.2_f64.powi(2)).sqrt() - 0.8;
    let y = -0.6 - (0.4_f64.powi(2) - h * h).sqrt();
    for x in [-0.5, 6., 12.5] {
        let p = Vec3::new(x, -1., h);
        assert!(measure::edge_at(&out, p).unwrap().1 < 1e-7);
        let q = if x == 6. {
            Vec3::new(x, -0.6 - 0.2 / 3., h - (h + 0.8) / 3.)
        } else {
            Vec3::new(x, y, 0.)
        };
        assert!(measure::edge_at(&out, q).unwrap().1 < 1e-7, "{q:?}");
    }
}
