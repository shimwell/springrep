//! A chamfer or fillet of a pocket's round floor edge whose strip runs on past a short bevel to a
//! corner relief. The pocket is a circle of radius 6 cut by a flat at x = 4.8 and two short bevels
//! from the flat's ends at y = ±2 out to the circle at ±0.65 rad. A relief of radius 0.3 is drilled
//! at the corner where the flat meets the upper bevel, down to the floor or on through it, or at
//! both corners. The floor edge round the circle is blended 1.15: past each end of its arc the
//! strip runs over the bevel and the relief onto the flat, which it crosses at
//! y = ±√(4.85² − 4.8²).
//!
//! Either way the blend adds the same: on the floor, inside the pocket and outside the reliefs, a
//! point `u = 6 − r` in from the circle takes the height `1.15 − u` of the chamfer or
//! `1.15 − √(2.3u − u²)` of the fillet, out to `u = 1.15`. On the circle of radius `r` that is
//! all but the turn the flat or the bevels cut off either side of the x-axis, and the stretch each
//! relief takes inside the pocket. That turn is a closed form, and the volume is the integral of
//! the height times the turn times `r` over `r`, by Simpson's rule on each stretch the turn is
//! smooth over; where a relief's circle or the fillet's height comes in as a square root, `r` is
//! taken by the square of the distance from there.
//!
//! A straight floor edge past a short bevel and a relief drilled through at its far corner adds
//! its section along the floor the same way, and a relief the strip cannot go round is refused.

use std::f64::consts::{PI, TAU};

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// The pocket's radius, the turn of each bevel's outer end off the x-axis, and the relief's
/// centre, where the flat meets the upper bevel.
const R: f64 = 6.0;
const A: f64 = 0.65;
const P: Vec2 = Vec2::new(4.8, 2.0);
/// The relief's radius and the blend's size.
const DRILL: f64 = 0.3;
const SIZE: f64 = 1.15;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::WORLD.translated(Vec3::new(x, y, z))
}

/// The box from `lo` to `hi`.
fn boxed(lo: Vec3, hi: Vec3) -> Brep {
    block(&at(lo.x, lo.y, lo.z), hi - lo, "b").unwrap()
}

/// The pocket in a plate, its floor at z = 0.
fn pocket() -> Brep {
    let q = Vec2::new(R * A.cos(), R * A.sin());
    let profile = Profile::outline(vec![
        NamedSegment::line(Vec2::new(q.x, -q.y), Vec2::new(P.x, -P.y), "lower"),
        NamedSegment::line(Vec2::new(P.x, -P.y), P, "flat"),
        NamedSegment::line(P, q, "upper"),
        NamedSegment::arc(Vec2::ZERO, R, A, TAU - 2.0 * A, "arc"),
    ]);
    let shaft = extrude(&profile, &Frame::WORLD, 20.0, "s").unwrap();
    let plate = boxed(Vec3::new(-18.0, -18.0, -2.0), Vec3::new(18.0, 18.0, 8.0));
    difference(&plate, &shaft).unwrap()
}

/// A square pocket 10 wide, its floor at z = 0, whose floor edge along y = 0 ends at a 45° bevel
/// from x = 9.5 to the wall x = 10, in a plate that ends at x = `end`.
fn straight(end: f64) -> Brep {
    let points = [
        (0.0, 0.0),
        (9.5, 0.0),
        (10.0, 0.5),
        (10.0, 10.0),
        (0.0, 10.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let shaft = extrude(
        &Profile::polygon(&points, &["s0", "s1", "s2", "s3", "s4"]),
        &Frame::WORLD,
        20.0,
        "s",
    )
    .unwrap();
    let plate = boxed(Vec3::new(-5.0, -5.0, -3.0), Vec3::new(end, 15.0, 8.0));
    difference(&plate, &shaft).unwrap()
}

/// `body` less a relief of radius `r` about `(x, y)`, drilled from `start` up.
fn drilled(body: &Brep, (x, y): (f64, f64), r: f64, start: f64) -> Brep {
    difference(body, &cylinder(&at(x, y, start), r, 25.0, "d").unwrap()).unwrap()
}

/// Simpson's rule for `f` from `a` to `b`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let step = (b - a) / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// What the blend whose height `u` in from the circle is `height(u)` adds to the floor, with
/// `reliefs` reliefs, at the upper corner or at both.
fn added(height: impl Fn(f64) -> f64, reliefs: f64) -> f64 {
    let q = Vec2::new(R * A.cos(), R * A.sin());
    let d = P.norm();
    let along = (q - P) / (q - P).norm();
    // The turn off the x-axis at which the circle of radius `r` leaves the pocket for the flat,
    // or past the relief's centre for the upper bevel.
    let cut = |r: f64| {
        if r <= d {
            (P.x / r).acos()
        } else {
            let b = P.dot(along);
            let t = -b + (b * b - d * d + r * r).sqrt();
            let x = P + along * t;
            x.y.atan2(x.x)
        }
    };
    let centre = P.y.atan2(P.x);
    let turn = |r: f64| {
        let cut = cut(r);
        let mut turn = TAU - 2.0 * cut;
        if (r - d).abs() < DRILL {
            let half = ((r * r + d * d - DRILL * DRILL) / (2.0 * r * d)).acos();
            turn -= reliefs * (centre + half - cut.max(centre - half)).max(0.0);
        }
        turn
    };
    let f = |r: f64| height(R - r) * turn(r) * r;
    // Where the relief's circle first meets the circle of radius r, crosses the flat, and leaves
    // the pocket across the upper bevel.
    let near = d - DRILL;
    let flat = Vec2::new(P.x, P.y - DRILL).norm();
    let bevel = (P + along * DRILL).norm();
    assert!(R - SIZE < near && flat < d && d < bevel && bevel < d + DRILL);
    simpson(f, R - SIZE, near)
        + simpson(|s| f(near + s * s) * 2.0 * s, 0.0, (flat - near).sqrt())
        + simpson(f, flat, d)
        + simpson(f, d, bevel)
        + simpson(|s| f(R - s * s) * 2.0 * s, 0.0, (R - bevel).sqrt())
}

/// Blends `edge` of `body` both ways by `size`, and checks what each adds against `want`.
fn adds(body: &Brep, edge: Vec3, size: f64, want: [f64; 2], name: &str) {
    let edge = measure::edge_at(body, edge).unwrap().0;
    for (blend, want) in [chamfer_edges, fillet_edges].into_iter().zip(want) {
        let out = blend(body, &[edge], size, "q").unwrap();
        let issues = check::check(&out);
        assert!(issues.is_empty(), "{name}: {issues:?}");
        let got = measure::volume(&out) - measure::volume(body);
        assert!(
            (got - want).abs() < 1e-6,
            "{name}: added {got}, want {want}"
        );
    }
}

#[test]
fn a_floor_blend_runs_past_a_relief_drilled_through_the_floor() {
    let chamfer = |n| added(|u| SIZE - u, n);
    let fillet = |n| added(|u| SIZE - (2.0 * SIZE * u - u * u).max(0.0).sqrt(), n);
    let floor = Vec3::new(-R, 0.0, 0.0);
    let pocket = pocket();
    for (start, name) in [(0.0, "blind"), (-3.0, "through")] {
        let body = drilled(&pocket, (P.x, P.y), DRILL, start);
        adds(&body, floor, SIZE, [chamfer(1.0), fillet(1.0)], name);
    }
    let both = drilled(
        &drilled(&pocket, (P.x, P.y), DRILL, -3.0),
        (P.x, -P.y),
        DRILL,
        -3.0,
    );
    adds(
        &both,
        floor,
        SIZE,
        [chamfer(2.0), fillet(2.0)],
        "both through",
    );
}

#[test]
fn a_straight_floor_blend_runs_past_a_relief_drilled_through_the_floor() {
    // The straight pocket with a relief of radius 0.15 drilled at the corner (10, 0.5). Blended 1,
    // the strip runs over the bevel and the relief onto the wall. At y in from the edge the
    // chamfer stands 1 − y and the fillet 1 − √(2y − y²), over the floor from x = 0 to the bevel
    // or the wall, less the chord the relief takes inside the pocket. Simpson's rule takes y by
    // its square near the edge, where the fillet's height comes in as a square root, and by the
    // angle round the relief across it.
    let r = 0.15;
    let pocket = straight(15.0);
    let length = |y: f64| {
        let end = if y < 0.5 { 9.5 + y } else { 10.0 };
        let half = (r * r - (y - 0.5) * (y - 0.5)).max(0.0).sqrt();
        end - (end - 10.0 + half).max(0.0)
    };
    let along = |height: fn(f64) -> f64| {
        let f = |y: f64| height(y) * length(y);
        let g = |t: f64| f(0.5 - r * t.cos()) * r * t.sin();
        simpson(|s| f(s * s) * 2.0 * s, 0.0, (0.5 - r).sqrt())
            + simpson(g, 0.0, PI / 2.0)
            + simpson(g, PI / 2.0, PI)
            + simpson(f, 0.5 + r, 1.0)
    };
    let want = [
        along(|y| 1.0 - y),
        along(|y| 1.0 - (2.0 * y - y * y).max(0.0).sqrt()),
    ];
    for (start, name) in [(0.0, "blind"), (-4.0, "through")] {
        let body = drilled(&pocket, (10.0, 0.5), r, start);
        adds(&body, Vec3::new(4.0, 0.0, 0.0), 1.0, want, name);
    }
}

#[test]
fn a_floor_blend_is_refused_past_a_relief_it_cannot_go_round() {
    let pocket = pocket();
    let through = |b: &Brep, y: f64| drilled(b, (P.x, y), DRILL, -3.0);
    // A square relief, whose walls are planes; a relief wide enough for the contact to run into
    // it; and reliefs at both corners with a slot behind the flat that leaves the bevels' planes
    // standing in it.
    let square = difference(
        &pocket,
        &boxed(Vec3::new(4.5, 1.7, -3.0), Vec3::new(5.1, 2.3, 22.0)),
    )
    .unwrap();
    let wide = drilled(&pocket, (P.x, P.y), 0.4, -3.0);
    let slot = difference(
        &pocket,
        &boxed(Vec3::new(4.815, -1.2, 0.0), Vec3::new(6.5, 1.2, 10.0)),
    )
    .unwrap();
    let slotted = through(&through(&slot, P.y), -P.y);
    let floor = Vec3::new(-R, 0.0, 0.0);
    let mut cases = vec![
        (square, floor, SIZE, "square"),
        (wide, floor, SIZE, "wide"),
        (slotted, floor, SIZE, "slotted"),
    ];
    // A straight floor edge past a bevel and a relief through the floor, in a plate that ends
    // just behind the relief: the bevel's plane would stand out past the plate's end.
    let thin = drilled(&straight(10.25), (10.0, 0.5), 0.15, -4.0);
    cases.push((thin, Vec3::new(4.0, 0.0, 0.0), 1.0, "thin"));
    for (body, edge, size, name) in cases {
        let edge = measure::edge_at(&body, edge).unwrap().0;
        for blend in [chamfer_edges, fillet_edges] {
            let out = blend(&body, &[edge], size, "q");
            assert!(
                matches!(out, Err(Error::Unsupported(_))),
                "{name}: {:?}",
                out.map(|o| measure::volume(&o) - measure::volume(&body))
            );
        }
    }
}
