//! Two parallel edges of a C-shaped plate, one at the foot of each arm, blended together. Both
//! strips on the sloping top run the same way, into their own arm, so they stay apart however
//! narrow the slot between the arms is. The same holds for two circles about one axis, at any
//! radius, while strips that run toward each other and overlap are still refused.

use springrep::{
    Error,
    blend::{EdgeName, chamfer_named, chamfer_two_named, fillet_named},
    boolean::split,
    check::check,
    math::{Frame, Vec2, Vec3},
    measure::volume,
    profile::{NamedSegment, Profile, ProfileLoop},
    sweep::extrude,
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const LO: EdgeName<'static> = EdgeName {
    a: "half.start",
    b: "b.low",
    exact: true,
};
const HI: EdgeName<'static> = EdgeName {
    a: "b.high",
    b: "half.start",
    exact: true,
};

/// The plate 12 by 7 with a slot from y = 1.3 to `h` cut 10 in from x = 12, its top the plane
/// z = 5 + 0.1y, and its volume.
fn plate(h: f64) -> (Brep, f64) {
    let outline = [
        (0.0, 0.0),
        (12.0, 0.0),
        (12.0, 1.3),
        (2.0, 1.3),
        (2.0, h),
        (12.0, h),
        (12.0, 7.0),
        (0.0, 7.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names = ["low", "r", "a", "spine", "high", "s", "back", "left"];
    let profile = Profile::polygon(&outline, &names);
    let blank = extrude(&profile, &Frame::WORLD, 20.0, "b").unwrap();
    let plate = split(&blank, Vec3::Z * 5.0, Vec3::new(0.0, -0.1, 1.0))
        .unwrap()
        .1;
    let under = |y: f64| 5.0 * y + 0.05 * y * y;
    (plate, 12.0 * under(7.0) - 10.0 * (under(h) - under(1.3)))
}

fn assert_cut(out: &Brep, want: f64, h: f64) {
    let v = volume(out);
    assert!((v - want).abs() < 1e-9 * want, "{h}: {v} {want}");
    assert!(check(out).is_empty(), "{h}: {:?}", check(out));
}

/// The edge at y = 0 bevelled 1 on the top and √1.01/0.9 down its wall, the edge at y = `h` 1
/// down its wall and √1.01/0.9 on the top. Each corner's angle has the sine 1/√1.01, so each
/// removes a triangle of area 1/1.8, half the product of its setbacks times that sine, along 12
/// and 10.
#[test]
fn bevels_on_the_arms_of_a_narrow_slot_stay_apart() {
    for h in [1.55, 1.75] {
        let (plate, uncut) = plate(h);
        let out = chamfer_two_named(&plate, &[LO, HI], 1.0, 1.01_f64.sqrt() / 0.9, "c").unwrap();
        assert_cut(&out, uncut - (12.0 + 10.0) / 1.8, h);
    }
}

/// Both edges rounded 1: each corner's angle is π/2 + atan 0.1, whose half has the cotangent
/// √1.01 − 0.1, so each strip is √1.01 − 0.1 wide, the two together wider than the slot. The walls
/// past the edges face the same way, so the ball fits beside each, and each round removes
/// r²(√1.01 − 0.1 − (π/2 − atan 0.1)/2) across, along 12 and 10.
#[test]
fn rounds_on_the_arms_of_a_narrow_slot_stay_apart() {
    let across = 1.01_f64.sqrt() - 0.1 - (FRAC_PI_2 - 0.1_f64.atan()) / 2.0;
    for h in [1.55, 1.75] {
        let (plate, uncut) = plate(h);
        let out = fillet_named(&plate, &[LO, HI], 1.0, "f").unwrap();
        assert_cut(&out, uncut - (12.0 + 10.0) * across, h);
    }
}

fn polar(r: f64, a: f64) -> Vec2 {
    Vec2::new(r * a.cos(), r * a.sin())
}

/// A disc of radius 0.45 and height 0.4 with a slot from radius 0.3 to 0.34 round all but the
/// first and last half radian. The rim and the slot's inner edge both have their strips on the
/// top run inward, so blended 0.1 they stay apart. By Pappus each cut takes its section, centred
/// `c` in from its edge, round the rim's whole turn and the slot's sweep: a triangle of area w²/2
/// with `c` = w/3, or a spandrel of area w²(1 − π/4) with `c` = w(10 − 3π)/(12 − 3π).
#[test]
fn bevels_and_rounds_on_the_arms_of_a_small_ring_slot_stay_apart() {
    let (rim, inner, outer, height, w) = (0.45, 0.3, 0.34, 0.4, 0.1);
    let (start, sweep) = (0.5, TAU - 1.0);
    let slot = ProfileLoop {
        segments: vec![
            NamedSegment::arc(Vec2::ZERO, outer, start + sweep, -sweep, "slot_out"),
            NamedSegment::line(polar(outer, start), polar(inner, start), "cap0"),
            NamedSegment::arc(Vec2::ZERO, inner, start, sweep, "slot_in"),
            NamedSegment::line(
                polar(inner, start + sweep),
                polar(outer, start + sweep),
                "cap1",
            ),
        ],
    };
    let profile = Profile::named_circle(Vec2::ZERO, 2.0 * rim, "rim").with_holes([slot]);
    let disc = extrude(&profile, &Frame::WORLD, height, "b").unwrap();
    let uncut = (PI * rim * rim - sweep / 2.0 * (outer * outer - inner * inner)) * height;
    let picks = [
        EdgeName {
            a: "b.end",
            b: "b.rim",
            exact: true,
        },
        EdgeName {
            a: "b.end",
            b: "b.slot_in",
            exact: true,
        },
    ];
    let taken = |area: f64, c: f64| area * (TAU * (rim - c) + sweep * (inner - c));
    let out = chamfer_named(&disc, &picks, w, "c").unwrap();
    assert_cut(&out, uncut - taken(w * w / 2.0, w / 3.0), inner);
    let out = fillet_named(&disc, &picks, w, "f").unwrap();
    let spandrel = taken(
        w * w * (1.0 - PI / 4.0),
        w * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    );
    assert_cut(&out, uncut - spandrel, inner);
}

/// A disc of radius 1 with a hole of radius 0.1, notched from radius 0.4 out between 0.1 and 0.25
/// rad. The hole's strip runs out and the notch's inner edge's strip runs in, so blended 0.2 the
/// two overlap from 0.2 to 0.3 and are refused, picked either way round.
#[test]
fn overlapping_strips_about_a_small_hole_are_refused() {
    let (notch, start, end) = (0.4, 0.1, 0.25);
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, notch, start, end - start, "notch"),
        NamedSegment::line(polar(notch, end), polar(1.0, end), "side1"),
        NamedSegment::arc(Vec2::ZERO, 1.0, end, TAU - (end - start), "rim"),
        NamedSegment::line(polar(1.0, start), polar(notch, start), "side0"),
    ]);
    let mut hole = Profile::named_circle(Vec2::ZERO, 0.2, "hole")
        .loops
        .remove(0);
    hole.reverse();
    let disc = extrude(&outline.with_holes([hole]), &Frame::WORLD, 1.0, "b").unwrap();
    let hole = EdgeName {
        a: "b.end",
        b: "b.hole",
        exact: true,
    };
    let notch = EdgeName {
        a: "b.end",
        b: "b.notch",
        exact: true,
    };
    for picks in [[hole, notch], [notch, hole]] {
        for out in [
            chamfer_named(&disc, &picks, 0.2, "c"),
            fillet_named(&disc, &picks, 0.2, "f"),
        ] {
            match out {
                Err(Error::Unsupported(why)) => assert!(why.contains("overlap"), "{why}"),
                other => panic!("expected a refusal, got {:?}", other.map(|o| volume(&o))),
            }
        }
    }
}
