//! The foot round of a boss on a plate, along two curved walls that meet at a slight convex kink,
//! within the chain angle (issue #679). Each wall's round is rolled alone, run on past the kink,
//! and cut at the other wall's surface carried on past it; what the two share past both walls is
//! taken with them. At a kink of 2° the other wall's surface stays within a round's strip for
//! about R / sin 2°, some 8.6 mm from the kink.
//!
//! The walls stand square to the plate, so at a distance `w` out along a wall's normal the round
//! stands `R − √(R² − (R − w)²)` above the plate. Its volume is `S·(L + x̄·Θ)` by Pappus's
//! centroid theorem, with `S = R²(1 − π/4)` the section's area, `x̄ = R(10 − 3π)/(12 − 3π)` its
//! centroid's distance from the wall, `L` the two walls' length and `Θ` how far the outline turns
//! along them and at the kink. Round the kink the section turns about the corner's upright edge.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::union,
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    rays::Rays,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const R: f64 = 0.3;

/// One wall's curve in plan, run the way the boss's outline runs, the boss on its left.
#[derive(Clone, Copy)]
enum Wall {
    Cubic([Vec2; 4]),
    /// About `centre`, of `radius`, from the angle `start` through `sweep`.
    Arc {
        centre: Vec2,
        radius: f64,
        start: f64,
        sweep: f64,
    },
}

impl Wall {
    /// The point at `t` in [0, 1], and the derivative there.
    fn at(&self, t: f64) -> (Vec2, Vec2) {
        match *self {
            Wall::Cubic(q) => {
                let u = 1.0 - t;
                let at = q[0] * (u * u * u)
                    + q[1] * (3.0 * u * u * t)
                    + q[2] * (3.0 * u * t * t)
                    + q[3] * (t * t * t);
                let d = (q[1] - q[0]) * (3.0 * u * u)
                    + (q[2] - q[1]) * (6.0 * u * t)
                    + (q[3] - q[2]) * (3.0 * t * t);
                (at, d)
            }
            Wall::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                let (s, c) = (start + sweep * t).sin_cos();
                (
                    centre + Vec2::new(c, s) * radius,
                    Vec2::new(-s, c) * (radius * sweep),
                )
            }
        }
    }

    /// The length, by Simpson's rule on 2000 panels.
    fn length(&self) -> f64 {
        let n = 2000;
        let speed = |i: usize| self.at(i as f64 / n as f64).1.norm();
        let sum: f64 = (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * speed(i)
            })
            .sum();
        sum / (3.0 * n as f64)
    }

    fn segment(&self) -> NamedSegment {
        match *self {
            Wall::Cubic(q) => {
                let bezier = Segment::Bezier {
                    ctrl: q.to_vec(),
                    weights: vec![1.0; 4],
                };
                NamedSegment::new(bezier, "chain")
            }
            Wall::Arc {
                centre,
                radius,
                start,
                sweep,
            } => NamedSegment::arc(centre, radius, start, sweep, "chain"),
        }
    }
}

/// The angle `a` turns through to `b`, the shorter way round.
fn turned(a: Vec2, b: Vec2) -> f64 {
    (a.x * b.y - a.y * b.x).atan2(a.dot(b))
}

/// The height of the round `w` out from its wall.
fn height(radius: f64, w: f64) -> f64 {
    radius - (radius * radius - (radius - w) * (radius - w)).sqrt()
}

/// Where a ray down through the point `w` out from `wall` at `t` first meets `out`, along the
/// outward normal: the tangent turned a right angle clockwise.
fn hit_at(rays: &Rays, wall: &Wall, t: f64, w: f64) -> (Vec2, f64) {
    let (on, d) = wall.at(t);
    let v = on + Vec2::new(d.y, -d.x) * (w / d.norm());
    let hit = rays
        .cast(Vec3::new(v.x, v.y, 1.0), -Vec3::Z, (0.0, 2.0))
        .unwrap()[0];
    (v, hit.point.z)
}

/// The issue's two cubic walls, the first from its far end to the kink and the second from the
/// kink to the origin, with the first turned clockwise by `turned` about the kink: the walls meet
/// at a kink of 2° plus that.
fn issue_walls(turned: f64) -> [Wall; 2] {
    let p = Vec2::new;
    let join = p(23.9215841584, -2.3841584158);
    let (s, c) = (-turned).sin_cos();
    let turn = |v: Vec2| {
        let d = v - join;
        join + p(d.x * c - d.y * s, d.x * s + d.y * c)
    };
    let first = [
        p(46.6312735674, -10.2706282817),
        p(39.2989399771, -6.8760319701),
        p(31.7031051042, -4.2410191457),
        join,
    ];
    let second = [join, p(16.08, -0.8), p(8.08, 0.0), Vec2::ZERO];
    [Wall::Cubic(first.map(turn)), Wall::Cubic(second)]
}

/// The boss 10 high on a plate, its plan the walls and three lines that close them 17 to their
/// left, the first and last square to the walls' ends, so the rounds end square on them; and its
/// edges along the walls on the plate.
fn boss(walls: &[Wall; 2]) -> (Brep, Vec<EdgeId>) {
    let inward = |d: Vec2| Vec2::new(-d.y, d.x) * (17.0 / d.norm());
    let (start, out) = walls[0].at(0.0);
    let (end, into) = walls[1].at(1.0);
    let (a, b) = (end + inward(into), start + inward(out));
    let mut plan: Vec<NamedSegment> = walls.iter().map(Wall::segment).collect();
    plan.push(NamedSegment::line(end, a, "left"));
    plan.push(NamedSegment::line(a, b, "back"));
    plan.push(NamedSegment::line(b, start, "right"));
    let boss = extrude(&Profile::outline(plan), &Frame::WORLD, 10.0, "b").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-100.0, -100.0, -5.0));
    let plate = block(&at, Vec3::new(240.0, 200.0, 5.0), "base").unwrap();
    let body = union(&boss, &plate).unwrap();
    let edges = walls
        .iter()
        .map(|w| {
            let (m, _) = w.at(0.5);
            edge_at(&body, Vec3::new(m.x, m.y, 0.0)).unwrap().0
        })
        .collect();
    (body, edges)
}

/// The boss's foot rounded along both walls: it checks, takes what Pappus gives, leaves no face
/// unnamed, and stands as its section does along each wall from a tenth of the way to nine
/// tenths, out to its contact on the plate.
fn rounded(walls: &[Wall; 2]) -> Brep {
    let (body, edges) = boss(walls);
    let out = fillet_edges(&body, &edges, R, "f").unwrap();
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{issues:?}");

    let turn = turned(walls[0].at(0.0).1, walls[1].at(1.0).1);
    let length = walls[0].length() + walls[1].length();
    let section = R * R * (1.0 - PI / 4.0);
    let centroid = R * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let want = section * (length + centroid * turn);
    let got = volume(&out) - volume(&body);
    assert!((got - want).abs() < 1e-6, "{got} vs {want}");
    assert!(out.face_ids().all(|f| !out.face(f).names.is_empty()));

    let rays = Rays::new(&out).unwrap();
    for wall in walls {
        for w in [0.03, 0.15, 0.27, 0.299] {
            for i in 1..=9 {
                let (v, z) = hit_at(&rays, wall, i as f64 / 10.0, w);
                assert!((z - height(R, w)).abs() < 1e-7, "{v:?} {z}");
            }
        }
    }
    out
}

// The round is whole along both walls, out to its contact on the plate. Each wall's round was cut
// at the other wall's surface beyond where the other's run on reaches, which left a wedge of bare
// plate under each wall about 7 mm from the kink.
#[test]
fn a_foot_round_at_a_slight_kink_between_cubic_walls_is_whole() {
    let walls = issue_walls(0.0);
    let out = rounded(&walls);
    // At t = 0.305 on the second wall, 7.32 from the kink, w = 0.26 puts the ray at
    // (16.740407573, −0.896426493), where the round stands 0.002678625 high.
    let rays = Rays::new(&out).unwrap();
    let (v, z) = hit_at(&rays, &walls[1], 0.305, 0.26);
    assert!(
        v.dist(Vec2::new(16.740407573, -0.896426493)) < 1e-8,
        "{v:?}"
    );
    assert!((z - 0.002678625).abs() < 1e-7, "{z}");
    // About 7 mm from the kink on either wall, 0.001 apart in t.
    for (wall, first) in [(walls[1], 280), (walls[0], 620)] {
        for w in [0.26, 0.27, 0.299] {
            for i in first..=first + 100 {
                let (v, z) = hit_at(&rays, &wall, i as f64 / 1000.0, w);
                assert!((z - height(R, w)).abs() < 1e-7, "{v:?} {z}");
            }
        }
    }
}

// The slighter the kink, the farther the other wall's surface stays within a round's strip, and the
// more was cut away: at 0.5° the round took 0.0195 too little.
#[test]
fn foot_rounds_at_slighter_kinks_between_cubic_walls_are_whole() {
    for kink in [0.5f64, 1.0, 1.5] {
        rounded(&issue_walls((kink - 2.0).to_radians()));
    }
}

// Two cubic walls that bend away from the plate, meeting at 2°, and an arc of radius 60 bending the
// same way that runs into the issue's second wall at 3°. The fillet was refused: the rolled chain
// did not close, and each run's piece at the crease did not join the body.
#[test]
fn foot_rounds_at_slight_kinks_from_walls_bending_back_are_whole() {
    let p = Vec2::new;
    let join = p(23.5588235294, 5.7647058824);
    rounded(&[
        Wall::Cubic([
            p(42.0303862889, 21.4825737156),
            p(37.0516273960, 14.5933096122),
            p(30.7447333548, 9.2807690191),
            join,
        ]),
        Wall::Cubic([join, p(16.5, 2.0), p(8.5, 0.0), Vec2::ZERO]),
    ]);
    let arc = Wall::Arc {
        centre: p(38.8644655623, 55.7253097916),
        radius: 60.0,
        start: -1.4224935093,
        sweep: -0.4,
    };
    rounded(&[arc, issue_walls(0.0)[1]]);
}

// A round 1 wide at the issue's 2° kink leaves the end of a run showing where the runs cross,
// and is refused. It used to leave four faces of the runs on the result and take 0.0029 too much.
#[test]
fn a_foot_round_that_shows_the_end_of_a_run_is_refused() {
    let (body, edges) = boss(&issue_walls(0.0));
    match fillet_edges(&body, &edges, 1.0, "f") {
        Err(Error::Unsupported(why)) => assert!(why.contains("the end of a run"), "{why}"),
        other => panic!("{:?}", other.map(|b| volume(&b) - volume(&body))),
    }
}
