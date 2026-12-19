//! The root round of a stepped shaft touches the earlier rim around a full turn.
use springrep::{
    blend::fillet_edges,
    boolean::union,
    check,
    math::{Frame, Vec3},
    measure,
    primitive::cylinder,
};

#[test]
fn a_root_round_touches_the_earlier_rim_all_the_way_around() {
    let base = cylinder(&Frame::WORLD, 8., 5., "base").unwrap();
    let stem = cylinder(&Frame::WORLD, 3., 12., "stem").unwrap();
    let b = union(&base, &stem).unwrap();
    let rim = measure::edge_at(&b, Vec3::new(0., 8., 5.)).unwrap().0;
    let b = fillet_edges(&b, &[rim], 2., "rim").unwrap();
    let edge = measure::edge_at(&b, Vec3::new(0., 3., 5.)).unwrap().0;
    let out = fillet_edges(&b, &[edge], 3.75, "root").unwrap();
    assert!(check::check(&out).is_empty());
    // The centres in the meridian are (6,3) and (6.75,h).
    // They are 5.75 apart; the joint lies 2 along their line.
    let h = 3. + (5.75_f64.powi(2) - 0.75_f64.powi(2)).sqrt();
    for d in [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y] {
        let a = d * 6. + Vec3::Z * 3.;
        let b = d * 6.75 + Vec3::Z * h;
        for q in [a + (b - a) * (2. / 5.75), d * 3. + Vec3::Z * h] {
            assert!(measure::edge_at(&out, q).unwrap().1 < 1e-7, "{q:?}");
        }
    }
}
