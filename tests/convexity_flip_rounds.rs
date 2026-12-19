//! A round along an edge whose convexity flips partway: a box's flat top, z = 10 over x −10 to 0,
//! meets the top of a slab over x 0 to 10, the saddle z = 10 + K·x·y, along x = 0. The edge is
//! convex for y < 0, where the saddle falls away from the box's top, flush at y = 0 and concave
//! for y > 0. The round is cut at the flush point into a convex round, the ball inside the solid,
//! and a concave one, the ball outside it; each narrows to nothing and dies out there.
//!
//! The map (x, y, z) → (x, −y, 20 − z) takes the box's top and the saddle each to itself and
//! swaps the solid with the space above it, and the ends y = ±10 with each other: so it takes the
//! convex round's ball to the concave round's, and what the one takes from the solid is what the
//! other adds. The rounded solid has the volume of the base, 4000: the box's 2000 and the slab's,
//! whose top's twist sums to nothing over y. The rounds are fitted within the linear tolerance of
//! 1e-7 mm, so the volume lies within that times their area of it.

use springrep::{
    blend::fillet_edges,
    boolean::union,
    check,
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{block, slab},
    topo::Brep,
};

/// The saddle's twist.
const K: f64 = 0.02;

fn base() -> Brep {
    base_flush_at(0.0)
}

/// The base with the saddle `z = 10 + K·x·(y − f)`, its edge with the box's top flush at `y = f`.
fn base_flush_at(f: f64) -> Brep {
    let bx = block(
        &Frame::new(Vec3::new(-10.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(10.0, 20.0, 10.0),
        "box",
    )
    .unwrap();
    // One cubic span each way: a Bernstein basis reproduces the bilinear top from its values at
    // the control abscissae, 10 + K·x·y with x = 10u and y = 20v − 10.
    let heights: Vec<Vec<f64>> = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let (x, y) = (10.0 * i as f64 / 3.0, 20.0 * j as f64 / 3.0 - 10.0);
                    10.0 + K * x * (y - f)
                })
                .collect()
        })
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let top = slab(
        &Frame::new(Vec3::new(0.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        [10.0, 20.0],
        (&knots, &knots),
        &heights,
        "slab",
    )
    .unwrap();
    union(&bx, &top).unwrap()
}

/// The round of the edge between the tops, named by a point on its half at `y`.
fn rounded(y: f64) -> Brep {
    rounded_on(&base(), y)
}

fn rounded_on(body: &Brep, y: f64) -> Brep {
    let body = body.clone();
    let (e, d) = measure::edge_at(&body, Point3::new(0.0, y, 10.0)).unwrap();
    assert!(d <= 1e-9, "{d}");
    let out = fillet_edges(&body, &[e], 1.0, "round").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    out
}

#[test]
fn a_bevel_keeps_both_contacts_as_the_edge_changes_convexity() {
    for f in [-2.0, 2.0] {
        let body = base_flush_at(f);
        // At y the saddle has slope m. The two unit setbacks put the
        // contacts at x = -1 and x = 1/√(1+m²). The signed area added
        // between them is m/(2√(1+m²)), with m = K(y-f).
        let integral = |y: f64| (1.0 + (K * (y - f)).powi(2)).sqrt() / (2.0 * K);
        let want = 4000.0 - K * 50.0 * 20.0 * f + integral(10.) - integral(-10.);
        for y in [-5., 5.] {
            let (e, _) = measure::edge_at(&body, Point3::new(0., y, 10.)).unwrap();
            let out = springrep::blend::chamfer_edges(&body, &[e], 1., "bevel").unwrap();
            assert!(check::check(&out).is_empty());
            assert!((measure::volume(&out) - want).abs() <= 1e-7 * want);
        }
    }
}

#[test]
fn a_round_whose_edge_flips_convexity_takes_what_it_adds() {
    for y in [-5.0, 5.0] {
        let out = rounded(y);
        let round: f64 = out
            .face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "round"))
            .map(|f| measure::face_area(&out, f))
            .sum();
        assert!(round > 0.0);
        let off = (measure::volume(&out) - 4000.0).abs();
        assert!(off <= 1e-7 * round, "{y}: volume off by {off:.2e}");
    }
}

#[test]
fn a_round_whose_edge_flips_convexity_dies_out_where_its_faces_come_flush() {
    let out = rounded(-5.0);
    let flush = Point3::new(0.0, 0.0, 10.0);
    // The convex round and the concave one each close on the flush point: both end on its vertex.
    let at = out
        .vertex_ids()
        .find(|&v| out.vertex(v).point.dist(flush) <= 1e-9)
        .expect("a vertex at the flush point");
    let rounds: Vec<_> = out
        .face_ids()
        .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "round"))
        .collect();
    assert_eq!(rounds.len(), 2, "{rounds:?}");
    // Cut in two, the edge is still the one picked: both rounds are named for it.
    for &f in &rounds {
        let names = &out.face(f).names;
        assert!(names.iter().any(|n| n.face == "round_0"), "{names:?}");
    }
    for f in rounds {
        let touches = out.face(f).loops.iter().any(|&lp| {
            out.lp(lp)
                .coedges
                .iter()
                .any(|&c| out.coedge_start(c) == at || out.coedge_end(c) == at)
        });
        assert!(touches, "round face {} misses the flush point", f.index());
    }
}

/// Each round face is swept by a ball of radius 1 standing on the box's top: a point of it, less
/// its outward normal on the convex round, where the ball lies inside the solid, or plus it on
/// the concave one, is the ball's center, 1 from the box's top and from the solid all round.
fn balls_stand_tangent(out: &Brep, flush: f64) {
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == "round") {
            continue;
        }
        let surface = &out.face(f).surface;
        let uv = surface.project(measure::face_centroid(out, f));
        let p = surface.eval(uv.x, uv.y);
        let n = measure::normal_at(out, p, 1e-7).expect("a normal on the round");
        let convex = p.y < flush;
        let center = if convex { p - n } else { p + n };
        let side = if convex { -1.0 } else { 1.0 };
        assert!((center.z - 10.0 - side).abs() <= 1e-6, "{center:?}");
        let (_, d) = measure::face_at(out, center).unwrap();
        assert!((d - 1.0).abs() <= 1e-6, "face {}: {d}", f.index());
    }
}

#[test]
fn a_round_whose_edge_flips_convexity_is_a_unit_balls_on_either_side() {
    balls_stand_tangent(&rounded(-5.0), 0.0);
}

#[test]
fn a_round_whose_edge_flips_convexity_near_its_end_is_cut_there() {
    // Flush a hundredth of the edge from its end: nearer it than the first sample in from the end.
    let flush = 9.8;
    let out = rounded_on(&base_flush_at(flush), 0.0);
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let at = Point3::new(0.0, flush, 10.0);
    assert!(
        out.vertex_ids()
            .any(|v| out.vertex(v).point.dist(at) <= 1e-9)
    );
    balls_stand_tangent(&out, flush);
}
