//! Offsets that grow a solid past the radius of a concave cylindrical face, which closes on the
//! way: a blind bore, a shallow recess, a rounded inside corner and the rounded corners of a
//! pocket and of a window. Each is checked against its volume and area in closed form.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    blend::fillet,
    boolean::difference,
    check, edit,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// `b` is a valid solid of `volume` and `area`, to a part in 10⁹.
fn assert_solid(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    let a = measure::area(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} vs {area}");
}

/// The volume and the area of the box `a` × `b` × `c` grown by `d`: its faces moved out, its
/// edges quarter cylinders and its corners eighths of a ball (Steiner's formula).
fn grown_box(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    let v = a * b * c
        + 2.0 * (a * b + b * c + c * a) * d
        + PI * (a + b + c) * d * d
        + 4.0 * PI * d * d * d / 3.0;
    let s = 2.0 * (a * b + b * c + c * a) + 2.0 * PI * (a + b + c) * d + 4.0 * PI * d * d;
    (v, s)
}

/// Over a quarter of a round's rim of radius `r`, grown by `d` past it: the volume between the
/// grown rim's tube and the square corner the faces beside the round would leave, integrated over
/// the height above the rim's plane, per unit of the corner's angle weight `1 − π/4`.
fn rim_gap(r: f64, d: f64) -> f64 {
    let q = (d * d - r * r).sqrt();
    r * r * (d - q) - 2.0 * r * (PI * d * d / 4.0 - q * r / 2.0 - d * d / 2.0 * (q / d).asin())
        + d * d * (d - q)
        - (d * d * d - q * q * q) / 3.0
}

/// The rectangle from (−10, −7) to (10, 7) with its corners rounded to radius 2.
fn rounded_rectangle(name: &str) -> Profile {
    let p = Vec2::new;
    Profile::outline(vec![
        NamedSegment::line(p(-8.0, -7.0), p(8.0, -7.0), name),
        NamedSegment::arc(p(8.0, -5.0), 2.0, -FRAC_PI_2, FRAC_PI_2, "corner"),
        NamedSegment::line(p(10.0, -5.0), p(10.0, 5.0), name),
        NamedSegment::arc(p(8.0, 5.0), 2.0, 0.0, FRAC_PI_2, "corner"),
        NamedSegment::line(p(8.0, 7.0), p(-8.0, 7.0), name),
        NamedSegment::arc(p(-8.0, 5.0), 2.0, FRAC_PI_2, FRAC_PI_2, "corner"),
        NamedSegment::line(p(-10.0, 5.0), p(-10.0, -5.0), name),
        NamedSegment::arc(p(-8.0, -5.0), 2.0, PI, FRAC_PI_2, "corner"),
    ])
}

#[test]
fn a_blind_bore_grown_past_its_radius_fills_and_leaves_a_dimple_over_its_mouth_only() {
    let b = block(&at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 10.0), "block").unwrap();
    let bore = cylinder(&at(0.0, 0.0, 2.0), 3.0, 9.0, "bore").unwrap();
    let grown = edit::offset(&difference(&b, &bore).unwrap(), 4.0, "grown").unwrap();

    assert_dimple(&grown, grown_box(20.0, 20.0, 10.0, 4.0), 3.0, 4.0);
}

// The dimple over the mouth is the inner side of the tube of radius d about
// the rim of radius ρ; the floor, 8 down, is too far to matter.
fn assert_dimple(grown: &Brep, (v0, a0): (f64, f64), rho: f64, d: f64) {
    let q = (d * d - rho * rho).sqrt();
    let phi = (rho / d).asin();
    let volume = v0
        - 2.0
            * PI
            * (d * rho * rho / 2.0 - rho / 2.0 * (rho * q + d * d * phi)
                + (d.powi(3) - q.powi(3)) / 3.0);
    let area = a0 - PI * rho * rho + 2.0 * PI * d * (rho * phi - d * (1.0 - phi.cos()));
    assert_solid(grown, volume, area);
}

#[test]
fn a_closing_bore_in_thin_stock_or_between_large_rounds() {
    for (x, y, f, r) in [
        (0.0002, 20., 0., 0.00003),
        (20., 0.0002, 0., 0.00003),
        (20., 20., 4.995, 1.5015),
        (20., 20., 4.999995, 1.5000015),
    ] {
        let mut b = block(&at(-x / 2., -y / 2., 0.), Vec3::new(x, y, 10.), "block").unwrap();
        if f > 0. {
            let edges = springrep::pick::convex_edges(&b).unwrap();
            b = springrep::blend::fillet_edges(&b, &edges, f, "round").unwrap();
        }
        let bore = cylinder(&at(0., 0., 2.), r, 18., "bore").unwrap();
        let grown = edit::offset(&difference(&b, &bore).unwrap(), 4., "grown")
            .unwrap_or_else(|e| panic!("{x} {y} {f}: {e}"));
        // The outer box is the core rounded first by f and then by d.
        let outer = grown_box(x - 2. * f, y - 2. * f, 10. - 2. * f, f + 4.);
        assert_dimple(&grown, outer, r, 4.);
    }
}

#[test]
fn a_rising_floor_trims_the_round_about_the_original_rim() {
    for (x, h, f, r, depth, d) in [
        (20., 10., 0., 3., 1., 2.),
        (34., 4., 1., 7., 1., 6.),
        (20., 10., 1., 3., 1.99999, 2.),
    ] {
        let mut b = block(&at(-x / 2., -x / 2., 0.), Vec3::new(x, x, h), "block").unwrap();
        if f > 0. {
            let edges = springrep::pick::convex_edges(&b).unwrap();
            b = springrep::blend::fillet_edges(&b, &edges, f, "round").unwrap();
        }
        let bore = cylinder(&at(0., 0., h - depth), r, h + depth, "bore").unwrap();
        let grown = edit::offset(&difference(&b, &bore).unwrap(), d, "grown").unwrap();
        assert_eq!(springrep::pick::faces_named(&grown, "bore.start").len(), 1);
        let (v, a) = grown_box(x - 2. * f, x - 2. * f, h - 2. * f, f + d);
        // Horizontal discs missing above the floor have radius r − √(d² − t²),
        // for t from z to d. Integrate their areas and the arc of revolution.
        let z = d - depth;
        let u = (d * d - z * z).sqrt();
        let angle = (z / d).acos();
        let missing =
            (r * r + d * d) * depth - (d.powi(3) - z.powi(3)) / 3. - r * (d * d * angle - z * u);
        let collar = 2. * PI * d * (r * angle - depth);
        assert_solid(
            &grown,
            v - PI * missing,
            a - PI * r * r + PI * (r - u).powi(2) + collar,
        );
        if f == 0. {
            use springrep::rays::{Rays, Side};
            assert_eq!(
                Rays::new(&grown).unwrap().side(Vec3::new(2., 0., 11.8)),
                Side::Outside
            );
        }
    }
}

#[test]
fn a_closing_bore_between_corner_rounds_needs_only_the_rim_and_floor() {
    let block = block(&at(-5., -4.5, 0.), Vec3::new(10., 9., 20.), "block").unwrap();
    let edges = springrep::pick::convex_edges(&block).unwrap();
    let plate = springrep::blend::fillet_edges(&block, &edges, 2., "round").unwrap();
    let outer = grown_box(6., 5., 16., 5.);
    for depth in [1., 0.5] {
        let tool = cylinder(&at(0., 0., 20. - depth), 2., 21., "bore").unwrap();
        let cut = difference(&plate, &tool).unwrap();
        let grown = edit::offset(&cut, 3., "grown").unwrap();
        if depth == 1. {
            // The floor reaches z = 22, below the cusp at 20 + √5.
            assert_dimple(&grown, outer, 2., 3.);
        } else {
            // At z = 22.5 the floor cuts the arc at radius 2 − √11/2.
            let u = 11f64.sqrt() / 2.;
            let angle = (5f64 / 6.).acos();
            let missing = 13. / 2. - (27. - 2.5f64.powi(3)) / 3. - 18. * angle + 5. * u;
            let collar = 6. * PI * (2. * angle - 0.5);
            assert_solid(
                &grown,
                outer.0 - PI * missing,
                outer.1 - 4. * PI + PI * (2. - u).powi(2) + collar,
            );
        }
    }
}

#[test]
fn a_shallow_recess_grown_past_its_radius_leaves_a_dimple_floored_by_its_moved_floor() {
    let plate = block(&at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 4.0), "plate").unwrap();
    let recess = cylinder(&at(0.0, 0.0, 3.0), 3.0, 2.0, "recess").unwrap();
    let grown = edit::offset(&difference(&plate, &recess).unwrap(), 4.0, "grown").unwrap();

    let s7 = 7f64.sqrt();
    let w = (s7 / 4.0).asin();
    let (v0, a0) = grown_box(20.0, 20.0, 4.0, 4.0);
    let volume =
        v0 - 2.0 * PI * ((3.0 - s7).powi(2) / 2.0 + 15.0 * s7 / 2.0 - 24.0 * w - 5.0 / 3.0);
    let area = a0 - 9.0 * PI + PI * (3.0 - s7).powi(2) + 8.0 * PI * (3.0 * w - 1.0);
    assert_solid(&grown, volume, area);
}

#[test]
fn an_l_plate_with_its_inside_corner_rounded_grown_past_the_round_keeps_the_rounds_rim() {
    let outline = [
        (0., 0.),
        (20., 0.),
        (20., 5.),
        (5., 5.),
        (5., 15.),
        (0., 15.),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let section = Profile::polygon(&outline, &["front", "end", "ledge", "riser", "top", "back"]);
    let plate = extrude(&section, &at(0.0, 0.0, 0.0), 8.0, "plate").unwrap();
    let rounded = fillet(&plate, &[("plate.ledge", "plate.riser")], 4.0, "round").unwrap();
    let grown = edit::offset(&rounded, 5.0, "grown").unwrap();

    // the sharp-cornered L's area and perimeter, its thickness, its corners' turning weight
    let (a, p, t, k, r, d) = (150.0, 70.0, 8.0, 5.0 * PI / 4.0 - 1.0, 4.0f64, 5.0f64);
    let q = (d * d - r * r).sqrt();
    let corner = 1.0 - PI / 4.0;
    let volume = t * (a + p * d + k * d * d)
        + 2.0 * (a * d + PI * p * d * d / 4.0 + 2.0 * k * d.powi(3) / 3.0)
        + 2.0 * corner * rim_gap(r, d);
    let area = t * (p + 2.0 * k * d)
        + 2.0 * (a + PI * p * d / 2.0 + 2.0 * k * d * d)
        + 2.0 * corner * (r * r - 2.0 * d * r * (r / d).asin() + 2.0 * d * (d - q));
    assert_solid(&grown, volume, area);
}

/// The block (−20, −15, 0)–(20, 15, `height`) less the rounded rectangle's prism from `floor` up
/// past its top, grown by 3.
fn pocketed_grown(height: f64, floor: f64) -> Brep {
    let body = block(
        &at(-20.0, -15.0, 0.0),
        Vec3::new(40.0, 30.0, height),
        "block",
    )
    .unwrap();
    let cutter = extrude(
        &rounded_rectangle("wall"),
        &at(0.0, 0.0, floor),
        height + 1.0 - floor,
        "pocket",
    )
    .unwrap();
    edit::offset(&difference(&body, &cutter).unwrap(), 3.0, "grown").unwrap()
}

#[test]
fn a_pocket_grown_past_its_corners_radius_keeps_its_corners_rims() {
    let grown = pocketed_grown(10.0, 4.0);
    let (w, h, r, depth, d) = (20.0, 14.0, 2.0f64, 6.0, 3.0f64);
    let q = (d * d - r * r).sqrt();
    let (v0, a0) = grown_box(40.0, 30.0, 10.0, d);
    let volume = v0
        - ((w - 2.0 * d) * (h - 2.0 * d) * (depth - d) + w * h * d - PI * (w + h) * d * d / 2.0
            + 8.0 * d.powi(3) / 3.0
            - (4.0 - PI) * rim_gap(r, d));
    let area = a0 - (w * h - (4.0 - PI) * r * r)
        + (w - 2.0 * d) * (h - 2.0 * d)
        + (2.0 * (w + h) - 8.0 * d) * (depth - d)
        + PI * (w + h) * d
        - 8.0 * d * d
        + (2.0 * PI - 8.0) * d * (r * (r / d).asin() - (d - q));
    assert_solid(&grown, volume, area);
}

#[test]
fn a_window_grown_past_its_corners_radius_keeps_its_corners_rims_on_both_faces() {
    let grown = pocketed_grown(4.0, -1.0);
    let (c, w, h, r, d) = (4.0, 20.0, 14.0, 2.0f64, 3.0f64);
    let q = (d * d - r * r).sqrt();
    let (v0, a0) = grown_box(40.0, 30.0, c, d);
    let volume = v0
        - (c * (w - 2.0 * d) * (h - 2.0 * d)
            + 2.0
                * (w * h * d - PI * (w + h) * d * d / 2.0 + 8.0 * d.powi(3) / 3.0
                    - (4.0 - PI) * rim_gap(r, d)));
    let area = a0 - 2.0 * (w * h - (4.0 - PI) * r * r)
        + c * (2.0 * (w + h) - 8.0 * d)
        + 2.0
            * (PI * (w + h) * d - 8.0 * d * d
                + (2.0 * PI - 8.0) * d * (r * (r / d).asin() - (d - q)));
    assert_solid(&grown, volume, area);
}

#[test]
fn a_dimple_over_a_hole_stops_where_a_neighbours_edge_is_near() {
    // The plate (−10, −10, 0)–(10, 10, 4) drilled through by a hole of radius 3 about the z axis,
    // with a boss (3.5, −2, 4)–(6, 2, 10) standing beside the hole, grown by 4.
    let plate = block(&at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 4.0), "plate").unwrap();
    let boss = block(&at(3.5, -2.0, 4.0), Vec3::new(2.5, 4.0, 6.0), "boss").unwrap();
    let hole = cylinder(&at(0.0, 0.0, -1.0), 3.0, 6.0, "hole").unwrap();
    let part = difference(&springrep::boolean::union(&plate, &boss).unwrap(), &hole).unwrap();
    let grown = edit::offset(&part, 4.0, "grown").unwrap();
    let issues = check::check(&grown);
    assert!(issues.is_empty(), "{issues:?}");
    let rays = springrep::rays::Rays::new(&grown).unwrap();
    // (0.5, 2.6, 8): ρ = √7.01, 4.015 from the hole's rim and so in its dimple, but 3.06 from the
    // boss's vertical edge through (3.5, 2) and on no face's slab: within 4 of the part.
    let p = springrep::math::Point3::new(0.5, 2.6, 8.0);
    assert!((3.0 - 7.01f64.sqrt()).hypot(4.0) > 4.0 && 3.0f64.hypot(0.6) < 4.0);
    assert_eq!(rays.holds(p), Some(true));
    // (−1, 0, 7.9): 4.38 from the rim, 4.5 from the boss's side, 4.92 from its edges: outside.
    let q = springrep::math::Point3::new(-1.0, 0.0, 7.9);
    assert_eq!(rays.holds(q), Some(false));
}
