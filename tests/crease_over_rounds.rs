//! A round up the crease where two curved walls of a pocket meet, made after the pocket's rim was
//! rounded with that corner sharp. The rim's two rounds cross behind the corner and meet in a
//! crease of their own, up to a point on the top. The larger round rolled up the walls' crease
//! runs on into that crease: its contacts cross from the walls onto the rim's rounds, the ball
//! running on ahead of the chain there, and it dies out at the point where the rim's rounds come
//! to touch.

use std::collections::BTreeSet;

use springrep::{
    blend::fillet_edges,
    boolean::difference,
    check,
    geom::{BSpline, Surface},
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::block,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

const R: f64 = 0.2;
const TOP: f64 = 5.0;

#[test]
fn a_leaning_wall_gives_way_to_the_floor_rounds_one_at_a_time() {
    let frame = |o| Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    let base = block(
        &frame(Vec3::new(-4., -4., -4.)),
        Vec3::new(24., 24., 14.),
        "base",
    )
    .unwrap();
    let t = 6_f64.to_radians();
    let up = Vec3::new(t.sin(), 0., t.cos());
    let end = block(
        &Frame::new(-up * 10., up, Vec3::new(t.cos(), 0., -t.sin())).unwrap(),
        Vec3::new(60., 60., 60.),
        "end",
    )
    .unwrap();
    let floor = block(&frame(-Vec3::X * 10.), Vec3::new(34., 24., 14.), "floor").unwrap();
    let room = difference(
        &base,
        &springrep::boolean::intersection(&end, &floor).unwrap(),
    )
    .unwrap();
    let ids = [Vec3::X, Vec3::Y].map(|d| measure::edge_at(&room, d * 10.).unwrap().0);
    let body = fillet_edges(&room, &ids, 2., "floor_round").unwrap();
    let edge = measure::edge_at(&body, up * 6.).unwrap().0;
    for r in [1., 1.5] {
        let out = fillet_edges(&body, &[edge], r, "upright").unwrap();
        assert!(check::check(&out).is_empty());
        // The two axes meet at z=2, distance 2 from each wall. Halfway
        // round the quarter turn, the centre lies on both cylinders
        // of radius 2-r. The feet extend those radii to 2.
        let origin = Vec3::new(2. * (1. + t.sin()) / t.cos(), 2., 2.);
        let d = std::f64::consts::FRAC_1_SQRT_2;
        let centre = origin - Vec3::new(1., 1., 1.) * ((2. - r) * d);
        for axis in [Vec3::X, Vec3::Y] {
            let foot = centre - (axis + Vec3::Z) * (r * d);
            assert!(measure::edge_at(&out, foot).unwrap().1 < 1e-7);
        }
    }
}

/// The pocket's wall toward x at `y`, and its wall toward y at `x`: each a cubic bulging `bulge`
/// out of its plane, x = 15 or y = 15, between 5 and 15 along it.
fn wall(along: f64, bulge: f64) -> f64 {
    let s = (along - 5.0) / 10.0;
    15.0 + 3.0 * bulge * s * (1.0 - s)
}

/// A block 20 × 20 × 5 with a pocket cut through it: in plan the square from
/// (5, 5) to (15, 15), its two walls that meet at (15, 15) each bulging `bulge` outward. Where
/// `knotted`, the wall toward x is the cubic spline through six points of that bulge with a
/// ripple on it, which has three knots along the wall.
fn pocketed(bulge: f64, north_bulge: f64, knotted: bool) -> Brep {
    let q = Vec2::new;
    let third = 10.0 / 3.0;
    let east = if knotted {
        let points: Vec<Vec3> = (0..=5)
            .map(|i| {
                let y = 5.0 + 2.0 * i as f64;
                let ripple = 0.05 * (1.3 * y).sin() * (y - 5.0) * (15.0 - y) / 25.0;
                Vec3::new(wall(y, bulge) + ripple, y, 0.0)
            })
            .collect();
        Segment::Spline {
            curve: BSpline::interpolate(&points).unwrap(),
            reversed: false,
        }
    } else {
        Segment::Bezier {
            ctrl: vec![
                q(15.0, 5.0),
                q(15.0 + bulge, 5.0 + third),
                q(15.0 + bulge, 15.0 - third),
                q(15.0, 15.0),
            ],
            weights: vec![1.0; 4],
        }
    };
    let north = Segment::Bezier {
        ctrl: vec![
            q(15.0, 15.0),
            q(15.0 - third, 15.0 + north_bulge),
            q(5.0 + third, 15.0 + north_bulge),
            q(5.0, 15.0),
        ],
        weights: vec![1.0; 4],
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(q(5.0, 5.0), q(15.0, 5.0), "south"),
        NamedSegment::new(east, "east"),
        NamedSegment::new(north, "north"),
        NamedSegment::line(q(5.0, 15.0), q(5.0, 5.0), "west"),
    ]);
    let pocket = extrude(
        &plan,
        &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        7.0,
        "pocket",
    )
    .unwrap();
    let body = block(
        &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(20.0, 20.0, TOP),
        "block",
    )
    .unwrap();
    difference(&body, &pocket).unwrap()
}

/// The rim's edges along the two curved walls: on the top, each an edge of one of those walls.
fn rim(b: &Brep) -> Vec<EdgeId> {
    let wall = |f: FaceId| {
        b.face(f)
            .names
            .iter()
            .any(|n| n.feature == "pocket" && (n.face == "east" || n.face == "north"))
    };
    b.edge_ids()
        .filter(|&k| {
            let x = b.edge(k);
            let Some(c) = &x.curve else { return false };
            (0..=4).all(|i| {
                let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 4.0);
                (p.z - TOP).abs() < 1e-9
            }) && faces(b, k).into_iter().any(wall)
        })
        .collect()
}

/// The radius of the crease's round.
const CREASE: f64 = 0.5;

fn faces(b: &Brep, k: EdgeId) -> Vec<FaceId> {
    b.edge_uses(k).iter().map(|&u| b.coedge_face(u)).collect()
}

/// How far `c` lies from face `f`'s surface.
fn off(b: &Brep, f: FaceId, c: Vec3) -> f64 {
    let s = &b.face(f).surface;
    let uv = s.project(c);
    s.eval(uv.x, uv.y).dist(c)
}

/// The pocket's rim rounded `R` with its corner sharp; the faces a round up the corner's crease
/// may touch, the two curved walls and the rim's rounds; and that round, of `CREASE`, along the
/// creases among them: the walls' own, and those the rim's rounds make with each other and with
/// the walls at the corner.
fn creased(body: &Brep) -> (Brep, Vec<FaceId>, Brep) {
    let rimmed = fillet_edges(body, &rim(body), R, "r").unwrap();
    let named = |f: FaceId, feature: &str, face: Option<&str>| {
        rimmed
            .face(f)
            .names
            .iter()
            .any(|n| n.feature == feature && face.is_none_or(|x| n.face == x))
    };
    let sides: Vec<FaceId> = rimmed
        .face_ids()
        .filter(|&f| {
            named(f, "pocket", Some("east"))
                || named(f, "pocket", Some("north"))
                || named(f, "r", None)
        })
        .collect();
    let normal = |f: FaceId, p: Vec3| {
        let s = &rimmed.face(f).surface;
        let uv = s.project(p);
        s.normal(uv.x, uv.y) * if rimmed.face(f).reversed { -1.0 } else { 1.0 }
    };
    let creases: Vec<EdgeId> = rimmed
        .edge_ids()
        .filter(|&k| {
            let fs = faces(&rimmed, k);
            let x = rimmed.edge(k);
            let Some(c) = &x.curve else { return false };
            let m = c.eval(0.5 * (x.range.0 + x.range.1));
            fs.len() == 2
                && fs.iter().all(|f| sides.contains(f))
                && normal(fs[0], m).cross(normal(fs[1], m)).norm() > 1e-3
        })
        .collect();
    assert!(creases.len() >= 2, "{} creases", creases.len());
    let out = fillet_edges(&rimmed, &creases, CREASE, "c").unwrap();
    assert!(
        check::check(&out).is_empty(),
        "{:?}",
        check::check(&out).first()
    );
    (rimmed, sides, out)
}

/// The most the normal of any spline face of `b` named `feature` turns across a line along
/// which the face's pieces meet, a knot as many times over as the face's degree, and how many
/// such lines there are.
fn turn_where_pieces_meet(b: &Brep, feature: &str) -> (f64, usize) {
    let (mut worst, mut lines) = (0.0f64, 0);
    for f in b.face_ids() {
        let face = b.face(f);
        if !face.names.iter().any(|n| n.feature == feature) {
            continue;
        }
        let Surface::Nurbs(s) = &face.surface else {
            continue;
        };
        let (ku, kv) = s.knots();
        let p = s.degrees().0;
        let (v0, v1) = (kv[0], kv[kv.len() - 1]);
        let mut i = p + 1;
        while i < ku.len() - p - 1 {
            let u = ku[i];
            let times = ku.iter().filter(|&&k| k == u).count();
            i += times;
            if times < p {
                continue;
            }
            lines += 1;
            // Either side of the line by a step over which the normal of a smooth face turns
            // by less than 1e-12.
            let h = 1e-13 * (ku[ku.len() - 1] - ku[0]);
            for j in 0..=8 {
                let v = v0 + (v1 - v0) * j as f64 / 8.0;
                let (before, after) =
                    (face.surface.normal(u - h, v), face.surface.normal(u + h, v));
                worst = worst.max(before.cross(after).norm());
            }
        }
    }
    (worst, lines)
}

#[test]
fn a_round_s_pieces_meet_tangent_where_its_wall_s_knots_cut_it() {
    // The rim's round along the knotted wall is fitted piece by piece between the wall's knots,
    // and the pieces joined as one face. Each piece ends on a section of the ball, and its
    // slope there is held in the ball's tangent planes, so the face's normal does not turn
    // where two pieces meet. Left as each piece's own interpolant has it, the normal turns
    // there by what the interpolants miss the round's slope by, 7e-8 here: little, but a ball
    // rolled over the round later steps by its radius times that.
    let body = pocketed(0.3, 0.3, true);
    let rimmed = fillet_edges(&body, &rim(&body), R, "r").unwrap();
    let (turn, lines) = turn_where_pieces_meet(&rimmed, "r");
    assert!(lines >= 2, "{lines} lines where pieces meet");
    assert!(turn <= 1e-10, "the normal turns {turn:e}");
}

#[test]
fn a_round_rolled_over_a_round_in_pieces_is_one_face_for_each_pair_it_touches() {
    // The crease's round over the rim's rounds, one of them in pieces along the knotted wall:
    // its contact crosses the lines where those pieces meet, and as their normal does not turn
    // there, neither does the contact step, and the round is not cut into a face a piece.
    let body = pocketed(0.3, 0.3, true);
    let (rimmed, sides, out) = creased(&body);
    let mut pairs: Vec<BTreeSet<FaceId>> = Vec::new();
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == "c") {
            continue;
        }
        // The faces every sampled point's ball touches.
        let mut all: Option<BTreeSet<FaceId>> = None;
        for (p, n) in measure::face_samples(&out, f, 6) {
            let c = p + n * CREASE;
            let touched: BTreeSet<FaceId> = sides
                .iter()
                .copied()
                .filter(|&g| (off(&rimmed, g, c) - CREASE).abs() <= 1e-6)
                .collect();
            all = Some(match all {
                Some(a) => a.intersection(&touched).copied().collect(),
                None => touched,
            });
        }
        let all = all.expect("a sampled face");
        assert_eq!(all.len(), 2, "a face touching {all:?} throughout");
        assert!(!pairs.contains(&all), "two faces touching {all:?}");
        pairs.push(all);
    }
    assert!(pairs.len() >= 2, "{} faces", pairs.len());
}

#[test]
fn a_round_up_a_wall_crease_runs_on_between_the_rim_s_rounds_and_dies_out() {
    let body = pocketed(0.4, 0.2, false);
    let (rimmed, sides, out) = creased(&body);
    let named = |f: FaceId, feature: &str, face: Option<&str>| {
        rimmed
            .face(f)
            .names
            .iter()
            .any(|n| n.feature == feature && face.is_none_or(|x| n.face == x))
    };
    assert!(measure::volume(&out) > measure::volume(&rimmed));
    // Every point of the crease's round is a point of a ball of its radius that touches two of
    // those faces: its centre the radius out along the normal, the radius from two of their
    // surfaces. Somewhere it touches two of the rim's rounds at once.
    let (mut seen, mut between) = (0, 0);
    for f in out.face_ids() {
        if !out.face(f).names.iter().any(|n| n.feature == "c") {
            continue;
        }
        for (p, n) in measure::face_samples(&out, f, 6) {
            let c = p + n * CREASE;
            let touched: Vec<FaceId> = sides
                .iter()
                .copied()
                .filter(|&g| (off(&rimmed, g, c) - CREASE).abs() <= 1e-6)
                .collect();
            assert!(
                touched.len() >= 2,
                "a ball at {c:?} touching {} faces",
                touched.len()
            );
            if touched.iter().filter(|&&g| named(g, "r", None)).count() >= 2 {
                between += 1;
            }
            seen += 1;
        }
    }
    assert!(
        seen > 0 && between > 0,
        "{seen} points, {between} between the rim's rounds"
    );
}
