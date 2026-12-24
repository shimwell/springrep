//! A band's seam turned off the curve its face grazes along where the motion starts or stops.
//!
//! A seam is no feature of the solid's shape: it is where a band's parameters close. Where it lies
//! along the curve its face grazes along at an instant a span starts or ends, as a cylinder's does
//! when the motion starts tangent to it along the ruling the seam was drawn on, the edge grazes
//! along its whole length then, and the grazing curves of the sweep leave it at a point the cut of
//! the body there has no vertex at. The band's seam is turned about its axis to where it grazes
//! least at every such instant, as booleans turn a seam to meet another band's.
//!
//! Under a steady motion the grazing curves stay where they are on the body, and a seam so near
//! one that the sheet swept from between them has no width to speak of is turned off it the same
//! way before the body is cut ([`turned_off_steady`]).
//!
//! A whole sphere's axis is free too. Its rate is `n·W` for `W` its center's velocity, so it grazes
//! along the great circle across `W`; where `W` lies across the axis, that circle runs through both
//! poles, along the seam and the meridian half a turn from it, and the curve's place along the
//! meridians, `v = atan2(−e(u)·W, z·W)`, has no value there. A ball whose center moves across its
//! axis where a span starts or ends is turned about its center to the way its center moves on the
//! whole, which leaves it the same solid.

use super::{
    super::funnel::{
        iv::{D, Iv3},
        twist,
    },
    Motion, Twist, cut, held, stills,
};
use crate::{
    geom::Surface,
    math::{Frame, Point3, Transform, Vec3},
    measure,
    topo::{Brep, EdgeId, FaceId},
};

/// Points read along a seam.
const ALONG: usize = 16;

/// Turns of a band its seam may be turned to: whole fractions of a turn.
const TURNS: usize = 64;

/// The share of the speed along the normal at which a seam lies on a grazing curve to rounding.
const ON: f64 = 1e-12;

/// The body with each free band's seam that grazes along its whole length at an instant a span of
/// `motion` starts or ends turned off it, or `None` where no seam does.
pub(super) fn turned_off(body: &Brep, motion: &Motion) -> Option<Brep> {
    let mut stops = vec![0.0];
    stops.extend(stills(body, motion));
    stops.push(1.0);
    let size = measure::bbox(body).diagonal();
    if let Some(ball) = ball_turned(body, motion, &stops, size) {
        return Some(ball);
    }
    let mut out: Option<Brep> = None;
    for f in body.face_ids() {
        let Some(frame) = body.face(f).surface.band_frame() else {
            continue;
        };
        let Some(seam) = meridian(body, f, &frame) else {
            continue;
        };
        let pts = along(body, f, seam);
        if pts.is_empty() || !body.band_turns_freely(f, &frame) {
            continue;
        }
        // How far from grazing the seam turned by `angle` stays at the least, as a share of the
        // speed: the rate at each point read along it at each instant a span starts or ends,
        // where the face is not held in its own surface (there all of it grazes).
        let least = |angle: f64| -> f64 {
            let turn = Transform::rotation(frame.origin, frame.z, angle);
            let mut least = f64::INFINITY;
            for &tau in &stops {
                if held(body, motion, size, f, tau) {
                    continue;
                }
                let tw = motion.body_twist(tau);
                let speed = tw.omega.norm() * size + tw.v.norm();
                for &(p, n) in &pts {
                    let (p, n) = (turn.point(p), turn.vector(n));
                    least = least.min(n.dot(tw.at(p)).abs() / speed.max(1e-300));
                }
            }
            least
        };
        if least(0.0) > ON {
            continue;
        }
        let angle = (1..TURNS)
            .map(|k| std::f64::consts::TAU * k as f64 / TURNS as f64)
            .max_by(|a, b| least(*a).total_cmp(&least(*b)))
            .expect("a seam has turns to take");
        let b = out.get_or_insert_with(|| body.clone());
        b.turn_seam(f, &Transform::rotation(frame.origin, frame.z, angle), angle);
    }
    out
}

/// The body with the seam of each free band that runs a hair beside a curve its face grazes along
/// under the steady `twist` turned about its axis to where it grazes least, or `None` where no seam
/// does. A seam on such a curve to rounding stays: the cut takes the seam for the curve. The bands
/// a turn takes along with one, joined to it at the circles its seam ends on, are turned as one. A
/// seam that a hole or a notch holds is slid the hair onto the curve instead ([`slid_on`]).
///
/// A whole ball grazes along the great circle across the way its center moves. Where its axis is
/// outside the cone of [`CONE`] about that way, the circle may pass its poles at any distance, and
/// the ball is turned about its center so that the circle is its equator.
///
/// Between a seam and a grazing curve close beside it lies a sliver of the face, and the arc of a
/// rim across it sweeps a sheet between the paths of its two ends. Where the unit normal
/// at the seam has the share `s` of the velocity along it, the curve is about `s` radians off, and
/// on a band `r` from its axis the paths are `r·s²/2` apart where the motion is square to the
/// axis. Paths that [`cut::ONE_PLACE`] does not tell apart would be two edges on one line.
pub(in super::super) fn turned_off_steady(body: &Brep, twist: &Twist) -> Option<Brep> {
    if let Some(Frame { origin: c, z, .. }) = whole_ball(body) {
        let way = twist.at(c).unit()?;
        if z.dot(way).abs() >= CONE {
            return None;
        }
        return axis_turned(body, c, z, way);
    }
    let mut out: Option<Brep> = None;
    let mut seen: Vec<FaceId> = Vec::new();
    for f in body.face_ids() {
        if seen.contains(&f) {
            continue;
        }
        let Some(frame) = body.face(f).surface.band_frame() else {
            continue;
        };
        let Some(stack) = body.turning_stack(f, &frame) else {
            if let Some(slid) = slid_on(out.as_ref().unwrap_or(body), f, &frame, twist) {
                out = Some(slid);
            }
            continue;
        };
        seen.extend(&stack);
        let seams: Vec<Vec<(Point3, Vec3)>> = stack
            .iter()
            .filter_map(|&g| Some(along(body, g, meridian(body, g, &frame)?)))
            .filter(|pts| !pts.is_empty())
            .collect();
        let beside = |angle: f64| {
            seams
                .iter()
                .any(|pts| runs_beside(pts, &frame, &shares(pts, &frame, twist, angle)))
        };
        if !beside(0.0) {
            continue;
        }
        // A torus's seam round its tube crosses the grazing curves wherever it is turned, so a
        // seam is judged by its mean share, and a stack by its worst seam.
        let clear = |angle: f64| {
            seams
                .iter()
                .map(|pts| {
                    let shares = shares(pts, &frame, twist, angle);
                    shares.iter().map(|s| s.abs()).sum::<f64>() / pts.len() as f64
                })
                .fold(f64::INFINITY, f64::min)
        };
        // Half-steps, so that no curve a seam is turned off comes to lie on one of the evenly
        // spaced points a rim is read at from its seam on.
        let angle = (0..TURNS)
            .map(|k| std::f64::consts::TAU * (k as f64 + 0.5) / TURNS as f64)
            .max_by(|a, b| clear(*a).total_cmp(&clear(*b)))
            .expect("a seam has turns to take");
        // A band the motion all but carries along itself grazes nearly all over, wherever its seam
        // is.
        if beside(angle) {
            continue;
        }
        let turns: Vec<(FaceId, f64)> = stack
            .iter()
            .filter_map(|&g| {
                let own = body.face(g).surface.band_frame()?;
                Some((g, angle.copysign(own.z.dot(frame.z))))
            })
            .collect();
        out.get_or_insert_with(|| body.clone())
            .turn_seams(&turns, &Transform::rotation(frame.origin, frame.z, angle));
    }
    out
}

/// The points read along a seam, turned by `angle` about the axis of `frame`: the share of the
/// velocity along the outward normal at each.
fn shares(pts: &[(Point3, Vec3)], frame: &Frame, twist: &Twist, angle: f64) -> Vec<f64> {
    let turn = Transform::rotation(frame.origin, frame.z, angle);
    pts.iter()
        .map(|&(p, n)| {
            let w = twist.at(turn.point(p));
            turn.vector(n).dot(w) / w.norm().max(f64::MIN_POSITIVE)
        })
        .collect()
}

/// Whether a seam through `pts` with the given [`shares`] runs beside a grazing curve, so near it
/// that the paths of the two are one place, and not on it.
fn runs_beside(pts: &[(Point3, Vec3)], frame: &Frame, shares: &[f64]) -> bool {
    let radius = pts
        .iter()
        .map(|&(p, _)| frame.z.cross(p - frame.origin).norm())
        .fold(f64::INFINITY, f64::min);
    shares
        .iter()
        .all(|s| 0.5 * radius * s * s <= cut::ONE_PLACE)
        && shares.iter().any(|s| s.abs() > ON)
}

/// The body with the seam of band `f`, which a hole or a notch keeps from being turned far, slid
/// onto the grazing curve it runs a hair beside, so that the seam is the curve and the face needs
/// no cut there. `None` where it runs beside none, where the curve is no turned copy of the seam,
/// or where the seam cannot slide there ([`Brep::slid_seam`]).
fn slid_on(body: &Brep, f: FaceId, frame: &Frame, twist: &Twist) -> Option<Brep> {
    let pts: Vec<(Point3, Vec3)> = body
        .seams_along(f, frame)
        .into_iter()
        .flat_map(|e| along(body, f, e))
        .collect();
    if pts.is_empty() || !runs_beside(&pts, frame, &shares(&pts, frame, twist, 0.0)) {
        return None;
    }
    let mean =
        |angle: f64| shares(&pts, frame, twist, angle).iter().sum::<f64>() / pts.len() as f64;
    // The secant steps to where the seam grazes, until they shrink no more. The share is the sine
    // of the angle to the curve where the motion is square to the axis, which gives the first.
    let (mut a, mut ga) = (0.0, mean(0.0));
    let (mut b, mut last) = (ga, f64::INFINITY);
    while (b - a).abs() < last {
        let gb = mean(b);
        last = (b - a).abs();
        let slope = (gb - ga) / (b - a);
        if slope == 0.0 {
            break;
        }
        (a, ga, b) = (b, gb, b - gb / slope);
    }
    let on = shares(&pts, frame, twist, a).iter().all(|s| s.abs() <= ON);
    if !on {
        return None;
    }
    body.slid_seam(f, frame, a)
}

/// The seam of face `f` that runs across the turns about the axis: an edge both of whose uses are
/// the face's, other than a whole circle about the axis (a torus's other seam).
fn meridian(body: &Brep, f: FaceId, frame: &Frame) -> Option<EdgeId> {
    body.seams_along(f, frame).first().copied()
}

/// Points inside seam `e` of face `f`, each with the face's outward normal there.
fn along(body: &Brep, f: FaceId, e: EdgeId) -> Vec<(Point3, Vec3)> {
    let face = body.face(f);
    let out = if face.reversed { -1.0 } else { 1.0 };
    let Some(curve) = &body.edge(e).curve else {
        return Vec::new();
    };
    let (a, b) = body.edge(e).range;
    (1..ALONG)
        .map(|k| {
            let p = curve.eval(a + (b - a) * k as f64 / ALONG as f64);
            let uv = face.surface.project(p);
            (p, face.surface.normal(uv.x, uv.y) * out)
        })
        .collect()
}

/// Instants along the motion the way a ball's center moves on the whole is read at.
const WAYS: usize = 64;

/// `body`, where it is one whole sphere whose center moves across its axis at one of `stops`,
/// turned about its center so its axis runs the way the center moves on the whole: the mean of the
/// center's direction of motion over the motion. `None` where it is no such ball, or where the
/// center moves no way on the whole.
fn ball_turned(body: &Brep, motion: &Motion, stops: &[f64], size: f64) -> Option<Brep> {
    let Frame { origin: c, z, .. } = whole_ball(body)?;
    let across = stops.iter().any(|&tau| {
        let tw = motion.body_twist(tau);
        let speed = tw.omega.norm() * size + tw.v.norm();
        z.dot(tw.at(c)).abs() <= 1e-12 * speed
    });
    if !across {
        return None;
    }
    let way = (0..=WAYS)
        .filter_map(|k| motion.body_twist(k as f64 / WAYS as f64).at(c).unit())
        .fold(Vec3::ZERO, |sum, w| sum + w)
        .unit()?;
    axis_turned(body, c, z, way)
}

/// `body`, a whole ball about `c` with its axis along `z`, turned about `c` so its axis runs along
/// the unit `way`; `None` where it does already.
fn axis_turned(body: &Brep, c: Point3, z: Vec3, way: Vec3) -> Option<Brep> {
    let axis = z.cross(way);
    let angle = axis.norm().atan2(z.dot(way));
    let turn = Transform::rotation(c, axis.unit()?, angle);
    let mut b = body.clone();
    b.transform(&turn);
    Some(b)
}

/// The frame of `body` where it is one whole sphere: about its center, its poles on z.
fn whole_ball(body: &Brep) -> Option<Frame> {
    let only = body.face_ids().next()?;
    match &body.face(only).surface {
        Surface::Sphere(ball) if body.face_ids().count() == 1 => Some(ball.frame),
        _ => None,
    }
}

/// The least cosine between a ball's axis and the way its center moves, over a stretch of the
/// motion the ball is swept over with that axis: the grazing circle, across the way, then stays
/// at least a twelfth of a turn from both poles. A ball is the same solid about any axis, so the
/// stretches this cuts the motion into change how the sweep is built and not what it is.
const CONE: f64 = 0.5;

/// How many times a stretch of the motion is halved in looking for one whose ways all lie in the
/// cone, or in proving that they do: a stop for a center that comes to rest, whose way has no
/// bound clear of zero at any depth. Past it the ball is left to the sweep of any other body.
const HALVINGS: usize = 8;

/// Whether every way the point `c` of the body moves over the instants `lo` to `hi` lies within
/// the cone of [`CONE`] about `axis`, and is no rest: proved from bounds of the motion's twist
/// over the stretch, which is halved where the bounds over the whole of it are too wide.
fn in_cone(motion: &Motion, c: Point3, axis: Vec3, (lo, hi): (f64, f64), depth: usize) -> bool {
    // A way outside the cone at either end settles it without a bound.
    let out = |t: f64| {
        let w = motion.body_twist(t).at(c);
        axis.dot(w) < CONE * w.norm()
    };
    if out(lo) || out(hi) {
        return false;
    }
    let Some((omega, v)) = twist(motion, D::var(lo, hi)) else {
        return false;
    };
    let w = v
        .value()
        .add(omega.value().cross(Iv3::point(c - Point3::ZERO)));
    let along = Iv3::point(axis).dot(w);
    // `axis·w > 0` and `(axis·w)² ≥ CONE²·w·w` for every `w` the bounds hold.
    if along.lo > 0.0 && along.sqr().sub(w.dot(w).scale(CONE * CONE)).lo >= 0.0 {
        return true;
    }
    let mid = 0.5 * (lo + hi);
    depth > 0
        && lo < mid
        && mid < hi
        && in_cone(motion, c, axis, (lo, mid), depth - 1)
        && in_cone(motion, c, axis, (mid, hi), depth - 1)
}

/// Where `body` is one whole sphere whose center never rests and whose axis the center's way
/// leaves the cone of [`CONE`] about: stretches of the motion, each with the ball turned about
/// its center so its axis runs along the center's way at the middle of the stretch, every way in
/// the stretch proved within the cone about it ([`in_cone`]). Each stretch is the longest of the
/// motion's rest, its halves, their halves and so on that is proved. Each turned ball is the same
/// solid, and the sweep is the union of the stretches' sweeps. `None` for any other body, a ball
/// whose axis already serves, or a motion whose twist has no bounds or leaves a stretch
/// unproved.
pub(super) fn ball_spans(body: &Brep, motion: &Motion) -> Option<Vec<((f64, f64), Brep)>> {
    let frame = whole_ball(body)?;
    let (c, z) = (frame.origin, frame.z);
    let way = |t: f64| motion.body_twist(t).at(c).unit();
    let drawn = if z.dot(way(0.0)?) < 0.0 { -z } else { z };
    if in_cone(motion, c, drawn, (0.0, 1.0), HALVINGS) {
        return None;
    }
    let mut out = Vec::new();
    let mut lo = 0.0;
    while lo < 1.0 {
        let (mut hi, mut halved) = (1.0, 0);
        let axis = loop {
            let axis = way(0.5 * (lo + hi))?;
            if in_cone(motion, c, axis, (lo, hi), HALVINGS) {
                break axis;
            }
            if halved == HALVINGS {
                return None;
            }
            (hi, halved) = (0.5 * (lo + hi), halved + 1);
        };
        let cross = z.cross(axis);
        let about = cross.unit().or_else(|| frame.x.unit())?;
        let turn = Transform::rotation(c, about, cross.norm().atan2(z.dot(axis)));
        let mut ball = body.clone();
        ball.transform(&turn);
        out.push(((lo, hi), ball));
        lo = hi;
    }
    Some(out)
}
