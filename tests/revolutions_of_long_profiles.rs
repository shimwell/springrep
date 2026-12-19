//! A barrel turned from a cubic profile whose parameter runs into the thousands, as a profile
//! metres long parametrised by its length in mm does (#802). Expected values are closed forms of
//! the cubic.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean,
    geom::{BSpline, Surface},
    math::{Frame, Vec2, Vec3},
    measure, primitive,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    step,
    sweep::revolve,
    topo::Brep,
};

/// The radii of the profile's control points, spaced evenly from z = -H to H: its height runs
/// linearly with its parameter.
const R: [f64; 4] = [2000.0, 8000.0, 5000.0, 2000.0];
const H: f64 = 3000.0;

/// Knot spans of the profile. Whether the search for the face's extremes stalled on rounding
/// turned on the exact values; each of these stalled before the fix.
const LENGTHS: [f64; 4] = [2000.0, 5000.0, 10000.0, 20000.0];

/// The profile of `R` turned a whole turn about z, its knots on (0, `length`), with flat caps.
fn barrel(length: f64) -> Brep {
    let ctrl = (0..4)
        .map(|i| Vec3::new(R[i], H * (2.0 * i as f64 / 3.0 - 1.0), 0.0))
        .collect();
    let knots = [0.0, 0.0, 0.0, 0.0, length, length, length, length].to_vec();
    let curve = BSpline::new(3, knots, ctrl).unwrap();
    let corners = [(R[3], H), (0.0, H), (0.0, -H), (R[0], -H)].map(|(x, y)| Vec2::new(x, y));
    let mut segments = vec![NamedSegment::new(
        Segment::Spline {
            curve,
            reversed: false,
        },
        "side",
    )];
    for w in corners.windows(2) {
        segments.push(NamedSegment::new(Segment::Line { a: w[0], b: w[1] }, "cap"));
    }
    let outline = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let xz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    revolve(&outline, &xz, Vec3::ZERO, Vec3::Z, TAU, "barrel").unwrap()
}

#[test]
fn the_box_of_a_face_turned_from_a_long_profile_holds_its_bulge() {
    // The radius's derivative, 9000 (2 - 6t + 3t²), vanishes at t = 1 - 1/√3.
    let (t, s) = (1.0 - 1.0 / 3f64.sqrt(), 1.0 / 3f64.sqrt());
    let basis = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
    let bulge: f64 = basis.iter().zip(R).map(|(b, r)| b * r).sum();
    for length in LENGTHS {
        let b = barrel(length);
        let side = b
            .face_ids()
            .find(|&f| matches!(b.face(f).surface, Surface::Revolution(_)))
            .unwrap();
        let bb = measure::face_bbox(&b, side);
        let want = [-bulge, -bulge, -H, bulge, bulge, H];
        let got = [bb.min.x, bb.min.y, bb.min.z, bb.max.x, bb.max.y, bb.max.z];
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-6, "{length}: box {got:?}, face {want:?}");
        }
    }
}

/// A ball cut from inside the barrel leaves a void, and the solid reads back from STEP with it.
/// Before, the cut was refused as a void outside its outer shell, or dropped the ball.
#[test]
fn a_ball_cut_from_inside_a_barrel_of_a_long_profile_leaves_a_void() {
    // π ∫ r² dz with dz = 2H dt, where ∫ B_i B_j dt = C(3, i) C(3, j) / (7 C(6, i + j)).
    let (c3, c6) = ([1.0, 3.0, 3.0, 1.0], [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0]);
    let mut squared = 0.0;
    for i in 0..4 {
        for j in 0..4 {
            squared += R[i] * R[j] * c3[i] * c3[j] / (7.0 * c6[i + j]);
        }
    }
    let expected = 2.0 * PI * H * squared - 4.0 / 3.0 * PI * 500f64.powi(3);
    for length in LENGTHS {
        for x in [3500.0, -3500.0] {
            let at = Frame::WORLD.translated(Vec3::new(x, 0.0, 0.0));
            let ball = primitive::sphere(&at, 500.0, "ball").unwrap();
            let hollow = boolean::difference(&barrel(length), &ball).unwrap();
            let text = step::write(&hollow, "hollow").unwrap();
            let read = step::read_part(text.as_bytes(), "hollow").unwrap();
            for v in [measure::volume(&hollow), measure::volume(&read)] {
                assert!((v - expected).abs() < 1e-9 * expected, "{length}, {x}: {v}");
            }
        }
    }
}
