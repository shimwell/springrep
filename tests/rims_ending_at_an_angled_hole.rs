//! A 1 mm fillet of the arc of a quarter disc where a drill of diameter 2, tilted in the plane
//! y = 0, cuts the arc's end on the x axis (issue #700). The disc has radius and height 10, its
//! arc a rational quadratic. In the plane y = 0 the drill's near side passes through
//! (9 − t, 0, 10) on the fillet's top contact and (10 − w, 0, 9) on its wall contact: it crosses
//! the top contact by `t`, and touches the wall contact where `w` is 0 and crosses it by `w`
//! otherwise.
//!
//! A point of the fillet's section at radius `q` and height `z` sweeps the angles from where it
//! leaves the drill, `θ`, round to the plane x = 0, so the fillet takes the integral of
//! `q·(π/2 − θ)` over the section, between the quarter circle of radius 1 about (9, 9) and the
//! corner (10, 10). It is taken by Simpson's rule out along rays from (9, 9) and across them, and
//! `θ` by bisection.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

use springrep::{
    blend::fillet_edges,
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

/// The drill's axis, tilted from z towards −x, and where it meets the top face, for top and wall
/// contacts it crosses by `top` and `wall`.
fn drill(top: f64, wall: f64) -> (Vec3, Vec3) {
    let (s, c) = (1.0 + top - wall).atan().sin_cos();
    (
        Vec3::new(-s, 0.0, c),
        Vec3::new(9.0 - top + 1.0 / c, 0.0, 10.0),
    )
}

fn drilled(top: f64, wall: f64) -> Brep {
    let (x, y) = (Vec2::new(10.0, 0.0), Vec2::new(0.0, 10.0));
    let arc = Segment::Bezier {
        ctrl: vec![x, x + y, y],
        weights: vec![1.0, FRAC_1_SQRT_2, 1.0],
    };
    let sector = Profile::outline(vec![
        NamedSegment::line(Vec2::ZERO, x, "x"),
        NamedSegment::new(arc, "arc"),
        NamedSegment::line(y, Vec2::ZERO, "y"),
    ]);
    let disc = extrude(&sector, &Frame::WORLD, 10.0, "disc").unwrap();
    let (axis, on_top) = drill(top, wall);
    let at = Frame::new(on_top - axis * 24.0, axis, Vec3::new(axis.z, 0.0, -axis.x)).unwrap();
    let hole = extrude(&Profile::circle(Vec2::ZERO, 2.0), &at, 48.0, "hole").unwrap();
    difference(&disc, &hole).unwrap()
}

/// `f` integrated over `[a, b]` by Simpson's rule in `n` steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let inner: f64 = (1..n)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

fn fillet_takes(top: f64, wall: f64) -> f64 {
    let (axis, on_top) = drill(top, wall);
    let outside = |q: f64, z: f64, t: f64| {
        let d = Vec3::new(q * t.cos(), q * t.sin(), z) - on_top;
        let along = d.dot(axis);
        d.dot(d) - along * along > 1.0
    };
    let theta = |q: f64, z: f64| {
        let (mut lo, mut hi) = (0.0, 0.5);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if outside(q, z, mid) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (lo + hi)
    };
    // Out from (9, 9) at `b` from the z axis, from the quarter circle to the top or the wall.
    let ray = |b: f64, reach: f64| {
        let at = |r: f64| {
            let (q, z) = (9.0 + r * b.sin(), 9.0 + r * b.cos());
            r * q * (FRAC_PI_2 - theta(q, z))
        };
        simpson(at, 1.0, reach, 128)
    };
    simpson(|b| ray(b, 1.0 / b.cos()), 0.0, FRAC_PI_4, 128)
        + simpson(|b| ray(b, 1.0 / b.sin()), FRAC_PI_4, FRAC_PI_2, 128)
}

/// The 1 mm fillet of the drilled disc's arc passes the check and takes what the integral gives.
fn takes_the_integral(top: f64, wall: f64) {
    let body = drilled(top, wall);
    let rim = Vec3::new(10.0 * FRAC_1_SQRT_2, 10.0 * FRAC_1_SQRT_2, 10.0);
    let arc = edge_at(&body, rim).unwrap().0;
    let out =
        fillet_edges(&body, &[arc], 1.0, "f").unwrap_or_else(|e| panic!("{top:e} {wall:e}: {e}"));
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{top:e} {wall:e}: {issues:?}");
    let (got, want) = (volume(&body) - volume(&out), fillet_takes(top, wall));
    assert!(
        (got - want).abs() <= 1e-7,
        "{top:e} {wall:e}: {got} vs {want}"
    );
}

// The issue's drill, crossing the top contact by 1e-4: crossing the wall contact by 1e-8 or 3e-8,
// within the tolerance, the fillet was refused, where it builds touching it and crossing it by
// 1e-7.
#[test]
fn a_rim_fillet_ends_on_an_angled_hole_that_grazes_its_wall_contact() {
    for wall in [0.0, 1e-8, 3e-8, 1e-7] {
        takes_the_integral(1e-4, wall);
    }
}

// Crossing the top contact by 1e-3, the fillet was refused the same way at both crossings of the
// wall contact.
#[test]
fn a_rim_fillet_ends_on_an_angled_hole_that_crosses_its_top_contact_further() {
    for wall in [1e-8, 3e-8] {
        takes_the_integral(1e-3, wall);
    }
}
