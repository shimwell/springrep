use springrep::{
    blend::fillet_edges,
    boolean::union,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::cylinder,
    profile::{NamedSegment, Profile},
    sweep::extrude,
};
use std::f64::consts::FRAC_PI_3;

#[test]
fn the_side_rounds_run_over_the_rounded_end() {
    let p = Vec2::new;
    let z = 2.5 + 6.75_f64.sqrt();
    let plan = Profile::outline(vec![
        NamedSegment::line(p(-1.5, 0.), p(1.5, 0.), "base"),
        NamedSegment::line(p(1.5, 0.), p(1.5, z), "right"),
        NamedSegment::arc(p(0., 2.5), 3., FRAC_PI_3, FRAC_PI_3, "crown"),
        NamedSegment::line(p(-1.5, z), p(-1.5, 0.), "left"),
    ]);
    let bar = extrude(
        &plan,
        &Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
        14.,
        "bar",
    )
    .unwrap();
    let hub = cylinder(&Frame::WORLD, 4., 3., "hub").unwrap();
    let body = union(&bar, &hub).unwrap();
    let roots = [-1.5, 1.5].map(|y| {
        measure::edge_at(&body, Vec3::new(13.75_f64.sqrt(), y, 1.))
            .unwrap()
            .0
    });
    let body = fillet_edges(&body, &roots, 0.8, "roots").unwrap();
    let end = measure::edge_at(&body, Vec3::new(14., 0., 5.5)).unwrap().0;
    let body = fillet_edges(&body, &[end], 0.8, "end").unwrap();
    let edges = [-1.5, 1.5].map(|y| measure::edge_at(&body, Vec3::new(8., y, z)).unwrap().0);
    for r in [0.8, 0.8 * (1. - 1e-6), 0.8 * (1. + 1e-5), 0.88, 1.12] {
        let out = fillet_edges(&body, &edges, r, "sides").unwrap();
        assert!(check::check(&out).is_empty());
        for name in ["end.round_0", "sides.round_0", "sides.round_1"] {
            assert!(
                out.face_ids()
                    .any(|f| out.face(f).names.iter().any(|n| n.to_string() == name)),
                "{name} at {r}"
            );
        }
        // The side ball is r inside both the side plane and crown circle.
        let h = 2.5 + ((3. - r).powi(2) - (1.5 - r).powi(2)).sqrt();
        for y in [-1.5, 1.5] {
            for point in [Vec3::new(8., y, h), Vec3::new(14. - r, y, 2.)] {
                assert!(measure::edge_at(&out, point).unwrap().1 < 1e-7);
            }
        }
    }
}
