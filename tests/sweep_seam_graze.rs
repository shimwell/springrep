//! Sweeps of round bodies whose seam lies on the line the motion grazes them along, or any
//! distance beside it. The seam is no part of the shape, so each has the volume of the same body
//! with its seam anywhere else, which is a closed form.

use springrep::{
    boolean::difference,
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cone, cylinder, sphere},
    profile::Profile,
    sweep::{Helix, Motion, revolve, solid},
    topo::Brep,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// How far the seam is from the grazing line, in radians, to either side.
const OFF: [f64; 13] = [
    0.0, 1e-12, -1e-12, 1e-10, -1e-10, 1e-8, -1e-8, 1e-6, -1e-6, 1e-4, -1e-4, 1e-2, -1e-2,
];

/// How far each body is slid across its axis.
const FAR: f64 = 10.0;

/// The frame at the origin with z up and x at the angle `seam`.
fn frame(seam: f64) -> Frame {
    Frame::new(Vec3::ZERO, Vec3::Z, Vec3::new(seam.cos(), seam.sin(), 0.0)).unwrap()
}

/// Sweeps `body` and fails unless the result is valid and has the volume `expected` to 1e-9.
fn assert_swept(body: &Brep, motion: &Motion, expected: f64, what: &str) {
    assert_swept_within(body, motion, expected, 1e-9, what);
}

fn assert_swept_within(body: &Brep, motion: &Motion, expected: f64, within: f64, what: &str) {
    let swept = solid(body, motion, "sweep").unwrap_or_else(|e| panic!("{what}: {e}"));
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let volume = measure::volume(&swept);
    assert!(
        (volume / expected - 1.0).abs() < within,
        "{what}: {volume} for {expected}"
    );
}

/// The angle from x at which the band from radius `a` up to radius `b` over `height` grazes a push
/// along (1, 0, `lean`): its normal at `u` is along (`height`·cos u, `height`·sin u, `a − b`).
fn grazing(a: f64, b: f64, height: f64, lean: f64) -> f64 {
    (-lean * (a - b) / height).acos()
}

/// The volume a convex body of revolution sweeps when pushed by `FAR`·(1, 0, `lean`), `lean` not
/// negative: its own, and the push through each piece of its surface that faces it. The body's
/// bands are given as (bottom radius, top radius, height), from the bottom up.
fn pushed_volume(bands: &[(f64, f64, f64)], lean: f64) -> f64 {
    let mut own = 0.0;
    let mut through = PI * bands.last().unwrap().1.powi(2) * lean;
    for &(a, b, h) in bands {
        own += PI * h * (a * a + a * b + b * b) / 3.0;
        let u = grazing(a, b, h, lean);
        through += (a + b) * (h * u.sin() + (a - b) * lean * u);
    }
    own + FAR * through
}

/// The solid the outline through `points`, each a radius and a height, turns out about z, its seams
/// at the angle `seam`.
fn turned(points: &[(f64, f64)], seam: f64) -> Brep {
    let at = frame(seam);
    let half = Frame::new(Vec3::ZERO, -at.y, at.x).unwrap();
    let corners: Vec<Vec2> = points.iter().map(|&(r, z)| Vec2::new(r, z)).collect();
    let names = &["a", "b", "c", "d", "e", "f"][..corners.len()];
    let profile = Profile::polygon(&corners, names);
    revolve(&profile, &half, Vec3::ZERO, Vec3::Z, TAU, "body").unwrap()
}

fn push(lean: f64) -> Motion {
    Motion::Slide(Vec3::new(1.0, 0.0, lean) * FAR)
}

// Between the seam and the grazing line lies a sliver of the side, and a push nearly square to the
// axis sweeps a sheet from the sliver's rim that is thinner still.
#[test]
fn a_drum_or_a_frustum_is_pushed_with_its_seam_beside_its_grazing_line() {
    for (a, b) in [(1.0, 1.0), (1.0, 0.5)] {
        for lean in [0.0, 1e-6, 1e-4, 0.3] {
            let expected = pushed_volume(&[(a, b, 2.0)], lean);
            for off in OFF {
                let at = frame(grazing(a, b, 2.0, lean) + off);
                let body = if a == b {
                    cylinder(&at, a, 2.0, "body").unwrap()
                } else {
                    cone(&at, a, b, 2.0, "body").unwrap()
                };
                let what = format!("{a} to {b}, lean {lean}, seam off {off}");
                assert_swept(&body, &push(lean), expected, &what);
            }
        }
    }
}

// Both the seam and the grazing line run into the apex or the pole, at a small angle.
#[test]
fn a_pointed_cone_or_a_ball_is_pushed_with_its_seam_beside_its_grazing_line() {
    for lean in [0.0, 1e-6, 1e-4, 0.3] {
        let pointed = pushed_volume(&[(1.0, 0.0, 2.0)], lean);
        let capsule = 4.0 / 3.0 * PI + PI * FAR * (1.0 + lean * lean).sqrt();
        for off in OFF {
            let what = format!("lean {lean}, seam off {off}");
            let at = frame(grazing(1.0, 0.0, 2.0, lean) + off);
            let body = cone(&at, 1.0, 0.0, 2.0, "body").unwrap();
            assert_swept(&body, &push(lean), pointed, &format!("cone, {what}"));
            let body = sphere(&frame(FRAC_PI_2 + off), 1.0, "body").unwrap();
            assert_swept(&body, &push(lean), capsule, &format!("ball, {what}"));
        }
    }
}

// The seams of a drum and its chamfers meet at the circles between them, so they move together.
#[test]
fn a_chamfered_drum_is_pushed_with_its_seams_beside_its_grazing_line() {
    let outline = [
        (0.0, 0.0),
        (0.8, 0.0),
        (1.0, 0.2),
        (1.0, 1.8),
        (0.8, 2.0),
        (0.0, 2.0),
    ];
    let bands = [(0.8, 1.0, 0.2), (1.0, 1.0, 1.6), (1.0, 0.8, 0.2)];
    for lean in [0.0, 0.3] {
        let expected = pushed_volume(&bands, lean);
        for off in OFF {
            let body = turned(&outline, FRAC_PI_2 + off);
            let what = format!("lean {lean}, seams off {off}");
            assert_swept(&body, &push(lean), expected, &what);
        }
    }
}

// A shaft of radius 1 and, above its shoulder at height 1, 0.6, pushed a millionth off square. The
// shoulder sweeps a slab a few tolerances thick, and the union with it is refused for some places
// of the seams: with them turned off the grazing line, and not with them as they are drawn here.
//
// Each level section sweeps a disc along a stretch of x, and the volume is their sum over the
// levels. In the slab the wide disc runs on from where the narrow one gives way to it, at `a`; the
// narrow one's path, of half-width 0.6, ends on the wide disc's edge, `g(y) = √(1 − y²) −
// √(0.36 − y²)` short of `a`. The integral of g² is left out: g is at most 0.8, so it is less than
// 0.8 and counts for `lean`/2 of that, a part in 10⁷ of the volume at most.
#[test]
fn a_stepped_shaft_that_sweeps_with_its_seams_as_drawn_still_does() {
    let outline = [
        (0.0, 0.0),
        (1.0, 0.0),
        (1.0, 1.0),
        (0.6, 1.0),
        (0.6, 2.0),
        (0.0, 2.0),
    ];
    let (far, lean) = (5.0, 1e-6);
    let motion = Motion::Slide(Vec3::new(1.0, 0.0, lean) * far);
    // A disc's area, and its path's over the whole push and integrated over all shorter ones.
    let disc = |r: f64| PI * r * r;
    let path = |r: f64| disc(r) + 2.0 * r * far;
    let paths = |r: f64| disc(r) * far + r * far * far;
    let short = 0.6 * 0.8 + 0.6f64.asin() - 0.5 * disc(0.6);
    let slab = paths(1.0) + 0.6 * far * far - far * short;
    let expected =
        (1.0 - far * lean) * (path(1.0) + path(0.6)) + lean * (paths(1.0) + slab + paths(0.6));
    // Each is refused first with its seams turned, which takes most of the time.
    for off in [1e-12, 1e-3] {
        let body = turned(&outline, FRAC_PI_2 + off);
        let what = format!("seams off {off}");
        assert_swept_within(&body, &motion, expected, 1e-7, &what);
    }
}

// Turned about a line along its axis, a drum grazes along the lines nearest that line and
// farthest from it, and each point of a disc across the axis stays in its plane: the disc sweeps
// itself and a ring's sector as wide as it. Screwed about that line it grazes along the same two,
// and its top sweeps its own area through the rise as well.
#[test]
fn a_drum_is_turned_or_screwed_with_its_seam_beside_its_grazing_line() {
    let (away, angle, rise) = (6.0, 1.0, 0.3);
    let origin = Vec3::new(0.0, -away, 0.0);
    let turn = Motion::Turn {
        origin,
        axis: Vec3::Z,
        from: 0.0,
        to: angle,
    };
    let screw = Motion::Screw {
        screw: Helix {
            origin,
            axis: Vec3::Z,
            rise,
            sign: 1.0,
        },
        from: 0.0,
        to: angle,
    };
    let sector = 2.0 * (PI + 2.0 * away * angle);
    for side in [FRAC_PI_2, -FRAC_PI_2] {
        for off in OFF {
            let body = cylinder(&frame(side + off), 1.0, 2.0, "body").unwrap();
            let what = format!("side {side}, seam off {off}");
            assert_swept(&body, &turn, sector, &format!("turn, {what}"));
            // A screw's faces are splines, slower to check.
            if off == 1e-8 && side > 0.0 {
                let expected = sector + PI * rise * angle;
                assert_swept(&body, &screw, expected, &format!("screw, {what}"));
            }
        }
    }
}

/// Whether an edge of `body` with one face on both its sides, a seam, ends at height `z` inside
/// the drum's height where `edges` edges meet.
fn seam_ends_on_a_feature(body: &Brep, z: f64, edges: usize) -> bool {
    body.edge_ids().any(|e| {
        let uses = body.edge_uses(e);
        let own = uses.len() == 2 && body.coedge_face(uses[0]) == body.coedge_face(uses[1]);
        let edge = body.edge(e);
        own && [edge.start, edge.end].into_iter().any(|v| {
            let meet = body
                .edge_ids()
                .filter(|&d| [body.edge(d).start, body.edge(d).end].contains(&v));
            (body.vertex(v).point.z - z).abs() < 1e-9 && meet.count() == edges
        })
    })
}

// A notch across the grazing line at y = 1 holds the drum's seam: the seam ends on the notch's two
// ledges, at heights 0.5 and 1.5, and a notch does not turn. It is 0.6 wide and its floor is at
// y = 0.8.
//
// Each section across y sweeps an area in its own plane, and the volume is their sum. For c = √(1 −
// y²) half the drum's width there, the whole section, 2c by 2, sweeps 4c + 2·FAR + 2c·FAR·lean. One
// the notch only bites into fills the bite as it goes and sweeps the same. Where c < 0.3 the notch
// parts the section into two blocks 2c by 0.5, each of which sweeps c + FAR/2 + 2c·FAR·lean, clear
// of the other while FAR·lean < 1: 2c + FAR − 2c·FAR·lean less in all. The integral of c over those
// sections is half of asin 0.3 − 0.3·√0.91.
#[test]
fn a_notched_drum_is_pushed_with_its_held_seam_beside_its_grazing_line() {
    let at = Frame::new(Vec3::new(-0.3, 0.8, 0.5), Vec3::Z, Vec3::X).unwrap();
    let tool = block(&at, Vec3::new(0.6, 1.0, 1.0), "notch").unwrap();
    let from = 0.91f64.sqrt();
    let widths = 0.5 * (0.3f64.asin() - 0.3 * from);
    for lean in [0.0, 1e-4, 1e-2] {
        let less = FAR * (1.0 - from) + 2.0 * (1.0 - FAR * lean) * widths;
        let expected = pushed_volume(&[(1.0, 1.0, 2.0)], lean) - less;
        for off in OFF {
            let drum = cylinder(&frame(FRAC_PI_2 + off), 1.0, 2.0, "body").unwrap();
            let body = difference(&drum, &tool).unwrap();
            assert!(seam_ends_on_a_feature(&body, 0.5, 3));
            let what = format!("notched, lean {lean}, seam off {off}");
            assert_swept(&body, &push(lean), expected, &what);
        }
    }
}

// A hole of radius 0.3 along the push keeps the seam from being turned all the way round, as its
// rims are in the way.
//
// The section across y at a distance under 0.3 is two blocks 2c by 1 − m, for m = √(0.09 − y²)
// half the hole's height there. Each sweeps (1 − m)·(2c + FAR) + 2c·FAR·lean, and the two are
// clear of each other where m > c·lean: 4c·m + 2·FAR·(m − c·lean) less than the whole section's.
// Where they are not the sections sweep as if whole, to within 4c²·lean over a stretch of y of
// lean²/0.3 to either side, a part in 10⁹ of the volume at a lean of a thousandth at the very most.
#[test]
fn a_cross_drilled_drum_is_pushed_with_its_seam_beside_its_grazing_line() {
    let at = Frame::new(Vec3::new(-2.0, 0.0, 1.0), Vec3::X, Vec3::Z).unwrap();
    let tool = cylinder(&at, 0.3, 4.0, "hole").unwrap();
    for lean in [0.0f64, 1e-3] {
        // Over y = 0.3·sin a, by Simpson's rule: smooth up to where the two blocks meet.
        let end = (lean * (0.91 / (0.09 * (1.0 - lean * lean))).sqrt()).acos();
        let less = |a: f64| {
            let (y, m) = (0.3 * a.sin(), 0.3 * a.cos());
            let c = (1.0 - y * y).sqrt();
            (4.0 * c * m + 2.0 * FAR * (m - c * lean)) * m
        };
        let (n, mut sum) = (1000, less(-end) + less(end));
        for k in 1..n {
            let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * less(end * (2.0 * k as f64 / n as f64 - 1.0));
        }
        let expected = pushed_volume(&[(1.0, 1.0, 2.0)], lean) - sum * 2.0 * end / (3.0 * n as f64);
        for off in OFF {
            let drum = cylinder(&frame(FRAC_PI_2 + off), 1.0, 2.0, "body").unwrap();
            let body = difference(&drum, &tool).unwrap();
            let what = format!("cross-drilled, lean {lean}, seam off {off}");
            assert_swept(&body, &push(lean), expected, &what);
        }
    }
}
