//! Sweeps of planar profiles into solids: straight, turned about an axis, along a path of legs
//! and bends, along a helix, and along a space curve. Every side face takes the names of the
//! profile segment that sweeps it; caps are `start` (on the sketch plane) and `end`. A whole solid
//! moved rigidly sweeps the solid [`solid`] builds.

mod across;
mod curve;
mod frenet;
mod helix;
mod miter;
mod solid;
pub(crate) use solid::Bend;
mod until;

pub use curve::{FrameMode, SweepOptions, along_curve, along_curve_with};
pub(crate) use curve::{Station, along_curve_run, column_at, stations};
pub(crate) use helix::SCREW_FIT;
pub(crate) use helix::helix_in;
#[cfg(test)]
pub(crate) use helix::sheet as screw_sheet;
pub use helix::{Helix, helix};
pub(crate) use solid::twins;
pub use solid::{Motion, solid};
pub use until::{Meet, extrude_to_next, revolve_to_next};

use std::f64::consts::TAU;

use crate::{
    Error, Result, boolean, check,
    error::invalid,
    geom::{
        Circle, Cone, Curve, Cylinder, Extrusion, Line, Pipe, Plane, Revolution, Sphere, Surface,
        Torus,
    },
    math::{Frame, Point3, Transform, Vec2, Vec3},
    profile::{
        NamedSegment, PlacedSegment, Profile, Segment,
        region::{Op, Region},
    },
    tol,
    topo::{Brep, CoedgeId, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

/// One leg of a sweep's path, from where the last ended, heading along the carried frame's z.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Leg {
    /// Straight ahead by `length`.
    Line { length: f64 },
    /// A bend of `radius` through `angle`, right-handed about `axis`, a direction square to the
    /// heading: the path turns toward `axis × heading`.
    Arc { radius: f64, angle: f64, axis: Vec3 },
    /// A turn through `angle` on the spot, right-handed about `axis`, with no bend: the legs
    /// either side run to the corner, and the part of the profile outside the turn is turned
    /// about the corner to fill it. The profile must be bounded by lines and arcs.
    Turn { angle: f64, axis: Vec3 },
    /// A sharp corner through `angle` on the spot, right-handed about `axis`, mitered: the
    /// straight legs either side run on past the corner and are cut by, and meet in, the plane
    /// through it that bisects the turn. Both neighbouring legs must be straight, and the turn
    /// less than half a turn. A path whose last leg is a miter that brings it back to its start,
    /// heading as it started, is closed: that miter joins the last straight leg to the first.
    Miter { angle: f64, axis: Vec3 },
}

/// A turn's axis as a unit vector, which must be square to the heading.
fn turn_axis(axis: Vec3, fr: &Frame) -> Result<Vec3> {
    match axis.unit().filter(|n| n.dot(fr.z).abs() <= tol::ANGULAR) {
        Some(n) => Ok(n),
        None => invalid("a bend's axis must be square to the path"),
    }
}

/// What fills a sharp turn about `n` at `fr`'s origin: the part of the profile on the outside of
/// the turn, turned through it. The part inside sweeps nothing the legs either side do not hold.
fn sharp_turn(
    profile: &Profile,
    fr: &Frame,
    n: Vec3,
    angle: f64,
    feature: &str,
) -> Result<Vec<Brep>> {
    let face = Region::of(profile)?;
    let local = |v: Vec3| Vec2::new(v.dot(fr.x), v.dot(fr.y));
    let along = local(n);
    // The path turns toward `n × z` through a positive angle, and away from it through a negative
    // one: the outside of the turn is the other side.
    let outward = local(fr.z.cross(n)) * if angle < 0.0 { -1.0 } else { 1.0 };
    let mut reach: f64 = 1.0;
    for s in face.segs() {
        for t in [0.0, 0.5, 1.0] {
            reach = reach.max(s.geom.at(t).norm());
        }
    }
    let l = 4.0 * reach;
    let half = Region::polygon(&[
        along * -l,
        along * l,
        along * l + outward * l,
        along * -l + outward * l,
    ]);
    let outside = face.combine(&half, Op::Intersect)?;
    if outside.loops.is_empty() {
        return Ok(Vec::new());
    }
    let parts = outside.profiles()?;
    parts
        .iter()
        .map(|p| revolve(p, fr, fr.origin, n, angle, feature))
        .collect()
}

/// `profile`, drawn on `frame`'s xy plane, carried along `legs` from the frame's origin, starting
/// along its z and staying square to the path: an extrusion for each straight leg, a revolution
/// for each bend and the fill of each sharp turn, joined into one solid. A straight leg beside a
/// miter is extruded on past the corner and cut back to the miter's plane.
pub fn along(profile: &Profile, frame: &Frame, legs: &[Leg], feature: &str) -> Result<Brep> {
    let path = miter::Path::of(profile, frame, legs)?;
    let mut whole: Option<Brep> = None;
    for (i, leg) in legs.iter().enumerate() {
        let fr = path.frames[i];
        let pieces = match *leg {
            Leg::Line { length } => vec![path.line(profile, i, length, feature)?],
            Leg::Arc {
                radius,
                angle,
                axis,
            } => {
                let n = turn_axis(axis, &fr)?;
                let centre = fr.origin + n.cross(fr.z) * radius;
                vec![revolve(profile, &fr, centre, n, angle, feature)?]
            }
            Leg::Turn { angle, axis } => {
                let n = turn_axis(axis, &fr)?;
                sharp_turn(profile, &fr, n, angle, feature)?
            }
            Leg::Miter { .. } => Vec::new(),
        };
        for piece in pieces {
            whole = Some(match whole {
                None => piece,
                Some(w) => boolean::union(&w, &piece)?,
            });
        }
    }
    match whole {
        Some(w) => Ok(w),
        None => invalid("a sweep's path needs a leg"),
    }
}

fn affine(origin: Vec2, dir: Vec2) -> PCurve {
    PCurve::Affine { origin, dir }
}

fn plane_uv(frame: &Frame, p: Point3) -> Vec2 {
    let l = frame.to_local(p);
    Vec2::new(l.x, l.y)
}

/// The pcurve of `curve` on the plane of `frame`, starting at `start`.
fn plane_pcurve(frame: &Frame, curve: &Curve, start: Point3) -> PCurve {
    match curve {
        Curve::Line(l) => affine(
            plane_uv(frame, l.origin),
            Vec2::new(l.dir.dot(frame.x), l.dir.dot(frame.y)),
        ),
        _ => PCurve::Projected {
            seed: plane_uv(frame, start),
        },
    }
}

fn coedge(edge: EdgeId, reversed: bool, pcurve: PCurve) -> CoedgeSpec {
    CoedgeSpec {
        edge,
        reversed,
        pcurve,
    }
}

/// The parameters a placed segment starts and ends at, in the loop's direction.
fn traversal(s: &PlacedSegment) -> (f64, f64) {
    if s.forward {
        s.range
    } else {
        (s.range.1, s.range.0)
    }
}

/// The solid of the points within `radius` of `spine` over `range`, its ends cut square: the pipe
/// about the spine, as its B-spline surface, exact round it and within a tenth of the tolerance
/// along it ([`Pipe::fitted`]), and where the spine is open a flat cap across each end. The face
/// is bounded by the circle about the spine's start, the circle about its end (the same circle
/// where the spine closes on itself over its period), and a seam along `v = 0`, the spine moved
/// by `radius` along its plane's normal. Every face is named
/// `<feature>.round`. An error for a spine off every plane, or one whose pipe is not a valid
/// solid, as where the radius passes the spine's radius of curvature and the pipe folds.
pub(crate) fn tube_along(
    spine: &Curve,
    range: (f64, f64),
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    let (t0, t1) = range;
    let Some(pipe) = Pipe::new(spine.clone(), range, radius) else {
        return Err(Error::Unsupported(
            "the points near an edge off every plane: its tube is not built".into(),
        ));
    };
    // Past the spine's radius of curvature the pipe folds through itself on the inside of the
    // bend: the points within `radius` are then no pipe, and the tube is not built.
    let least = match least_bend_radius(spine, range, pipe.normal) {
        Some(least) if radius < least => least,
        _ => {
            return Err(Error::Unsupported(
                "the points near an edge bent tighter than their distance, or by no known bound: \
                 its tube is not built"
                    .into(),
            ));
        }
    };
    let closed = spine.period().is_some_and(|p| t1 - t0 >= p - 1e-12);
    // Where the spine comes back near itself the pipe runs through itself there.
    if !clear_of_itself(spine, range, pipe.normal, radius, least, closed) {
        return Err(Error::Unsupported(
            "the points near an edge that comes back within twice their distance of itself: its \
             tube is not built"
                .into(),
        ));
    }
    let n = pipe.normal;
    let ends = |t: f64| -> Result<(Point3, Vec3)> {
        let (c, d) = spine.d1(t);
        let Some(along) = d.unit() else {
            return invalid("a tube about a spine that stops");
        };
        Ok((c, along))
    };
    let (c0, a0) = ends(t0)?;
    let (c1, a1) = ends(t1)?;
    // The circle about the spine at a point, turning as the pipe's `v` does: `x = n`, `y = n × T`,
    // so its frame's `z` is `x × y = −T`.
    let ring = |c: Point3, along: Vec3| -> Result<Curve> {
        Ok(Curve::Circle(Circle {
            frame: Frame::new(c, -along, n)?,
            radius,
        }))
    };
    let names = [FaceName::new(feature, "round")];
    let mut b = Brep::new();
    let a = b.add_vertex(c0 + n * radius);
    let z = if closed {
        a
    } else {
        b.add_vertex(c1 + n * radius)
    };
    let seam_curve = spine.transformed(&Transform::translation(n * radius));
    let seam = b.add_edge(seam_curve, range, a, z);
    let first = b.add_edge(ring(c0, a0)?, (0.0, TAU), a, a);
    let last = if closed {
        first
    } else {
        b.add_edge(ring(c1, a1)?, (0.0, TAU), z, z)
    };
    // The side is the pipe's B-spline surface, `u` the spine's parameter and `v` running once
    // round from `n` over `[0, 1]`: the seam is its line `v = 0` and `v = 1`, within the fit of
    // the spine's translate, and the rings, exact circles on it, are found on it by projection.
    let Some(surface) = pipe.fitted(0.0) else {
        return Err(Error::Unsupported(
            "the points near an edge whose pipe no B-spline surface follows within the tolerance: \
             its tube is not built"
                .into(),
        ));
    };
    let side = b.add_face(Surface::Nurbs(Box::new(surface)), false, names.clone());
    let seed = |u: f64, v: f64| PCurve::Projected {
        seed: Vec2::new(u, v),
    };
    b.add_loop(
        side,
        vec![
            coedge(seam, false, affine(Vec2::ZERO, Vec2::new(1.0, 0.0))),
            coedge(last, false, seed(t1, 0.0)),
            coedge(seam, true, affine(Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0))),
            coedge(first, true, seed(t0, 1.0)),
        ],
    );
    let mut faces = vec![side];
    if !closed {
        // The start cap faces back along the spine, the end cap on along it; each circle runs
        // round `−T`, so the start cap's loop takes it forward and the end cap's backward.
        for (c, along, edge, back) in [(c0, a0, first, false), (c1, a1, last, true)] {
            let frame = Frame::new(c, if back { along } else { -along }, n)?;
            let cap = b.add_face(Surface::Plane(Plane { frame }), false, names.clone());
            let start = c + n * radius;
            let circle = ring(c, along)?;
            b.add_loop(
                cap,
                vec![coedge(edge, back, plane_pcurve(&frame, &circle, start))],
            );
            faces.push(cap);
        }
    }
    let shell = b.add_shell(faces);
    b.add_solid(vec![shell]);
    finish(b)
}

#[cfg(test)]
mod pipe_tests;

/// A bound below the radius of curvature of plane curve `c`, in the plane of unit normal `n`,
/// over `range`, exactly: none for a line; the circle's radius; an ellipse's least over the range
/// ([`ellipse_least_bend`]); for a polynomial spline, on each knot span its Bézier form's. A
/// quadratic span is an arc of a parabola, whose least radius of curvature is had in closed form
/// ([`parabola_least_bend`]). Of a higher degree, from its curvature `|c′ × c″| / |c′|³`: the
/// cross is no more than the largest cross of a control point of `c′` with one of `c″`, as both
/// are weighted means of theirs, and `|c′|` no less than the distance from the origin to its
/// control points' hull (Farin, *Curves and Surfaces for CAGD*, 5th ed., chapters 4 and 5: the
/// derivatives' Bézier forms and the convex hull). `None` where no bound is known: a rational
/// spline, or a span whose hull of `c′` holds the origin.
pub(crate) fn least_bend_radius(c: &Curve, (t0, t1): (f64, f64), n: Vec3) -> Option<f64> {
    let spline = match c {
        Curve::Line(_) => return Some(f64::INFINITY),
        Curve::Circle(k) => return Some(k.radius),
        Curve::Ellipse(e) => return Some(ellipse_least_bend(e.major, e.minor, (t0, t1))),
        Curve::BSpline(s) => s.clone(),
        Curve::Intersection(x) => x.approx.clone(),
        Curve::Nurbs(_) => return None,
    };
    let x = Frame::from_axis(Point3::ZERO, n).ok()?;
    let flat = |v: Vec3| Vec2::new(v.dot(x.x), v.dot(x.y));
    let p = spline.degree();
    if p < 2 {
        return None;
    }
    let knots = spline.knots();
    let homogeneous: Vec<[f64; 4]> = spline
        .control_points()
        .iter()
        .map(|q| [q.x, q.y, q.z, 1.0])
        .collect();
    let (lo, hi) = spline.domain();
    // A closed spline's range may run past its domain by whole periods: its spans are the same.
    let (a, b) = match spline.period() {
        Some(per) if t1 - t0 >= per - 1e-12 => (lo, hi),
        _ => (t0.max(lo), t1.min(hi)),
    };
    let mut least = f64::INFINITY;
    let mut cuts: Vec<f64> = vec![a];
    cuts.extend(knots.iter().copied().filter(|&k| k > a && k < b));
    cuts.push(b);
    cuts.dedup();
    for w in cuts.windows(2) {
        if w[1] - w[0] <= 1e-12 {
            continue;
        }
        let (_, pts) = crate::geom::spline_piece(p, knots, &homogeneous, (w[0], w[1]));
        let q: Vec<Vec2> = pts
            .iter()
            .map(|h| flat(Vec3::new(h[0], h[1], h[2])))
            .collect();
        let span = w[1] - w[0];
        let d: Vec<Vec2> = q
            .windows(2)
            .map(|z| (z[1] - z[0]) * (p as f64 / span))
            .collect();
        let e: Vec<Vec2> = d
            .windows(2)
            .map(|z| (z[1] - z[0]) * ((p - 1) as f64 / span))
            .collect();
        if p == 2 {
            least = least.min(parabola_least_bend(d[0], d[1], e[0])?);
            continue;
        }
        let most_cross = d
            .iter()
            .flat_map(|di| e.iter().map(move |ej| di.cross(*ej).abs()))
            .fold(0.0, f64::max);
        let least_speed = hull_distance(&d)?;
        if most_cross > 0.0 {
            least = least.min(least_speed.powi(3) / most_cross);
        }
    }
    Some(least)
}

/// Whether plane curve `c` over `range`, in the plane of unit normal `n`, keeps more than
/// `2·radius` from itself wherever two of its points lie far apart along it, so the pipe of
/// `radius` about it does not run through itself, certified exactly; `least` is a bound below its
/// radius of curvature, above `radius`. A tube is embedded where its radius is below both the
/// least radius of curvature and half the shortest chord square to the curve at both ends
/// (Gonzalez and Maddocks, *Global curvature, thickness, and the ideal shapes of knots*, PNAS 96,
/// 1999). The curve turns by at least a half turn between such a chord's ends, so they lie at
/// least `π·least` apart along it; and two points nearer than that along it lie farther than
/// `2·radius` apart, by Schur's comparison with the circle of radius `least` (do Carmo,
/// *Differential Geometry of Curves and Surfaces*, §5-7). So only pairs of points at least
/// `π·least` apart along the curve need to be more than `2·radius` apart.
///
/// The curve is cut into pieces each held in the hull of its control points, which also bound its
/// length: a spline's Bézier spans by knot insertion, a conic's arcs of at most a quarter turn in
/// the triangle of their ends and their tangents' meeting, a line's segment (which never comes
/// back). The pieces are halved until no control polygon is longer than a sixteenth of `π·least`.
/// Every pair of pieces that may lie that far apart along the curve, as the control polygons
/// between them say, is certified by its hulls lying more than `2·radius` apart, the pair halved
/// where they do not, to a limit past which the curve is not certified. `false` where it is not.
fn clear_of_itself(
    c: &Curve,
    (t0, t1): (f64, f64),
    n: Vec3,
    radius: f64,
    least: f64,
    closed: bool,
) -> bool {
    if matches!(c, Curve::Line(_)) || !least.is_finite() {
        return true;
    }
    let Ok(frame) = Frame::from_axis(Point3::ZERO, n) else {
        return false;
    };
    let flat = |q: Point3| {
        Vec2::new(
            (q - Point3::ZERO).dot(frame.x),
            (q - Point3::ZERO).dot(frame.y),
        )
    };
    // The control points of the piece of `c` over `(a, b)`, in the plane.
    let hull = |a: f64, b: f64| -> Option<Vec<Vec2>> {
        match c {
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let (centre, x, y, rx, ry) = match c {
                    Curve::Circle(k) => (k.frame.origin, k.frame.x, k.frame.y, k.radius, k.radius),
                    Curve::Ellipse(k) => (k.frame.origin, k.frame.x, k.frame.y, k.major, k.minor),
                    _ => unreachable!("a conic"),
                };
                let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
                if h > 0.25 * std::f64::consts::PI + 1e-12 {
                    return None;
                }
                let at = |t: f64| centre + x * (rx * t.cos()) + y * (ry * t.sin());
                let tip = centre + x * (rx * m.cos() / h.cos()) + y * (ry * m.sin() / h.cos());
                Some(vec![flat(at(a)), flat(tip), flat(at(b))])
            }
            Curve::BSpline(_) | Curve::Intersection(_) => {
                let s = match c {
                    Curve::BSpline(s) => s,
                    Curve::Intersection(x) => &x.approx,
                    _ => unreachable!("a spline"),
                };
                let (lo, hi) = s.domain();
                if a < lo - 1e-12 || b > hi + 1e-12 {
                    return None;
                }
                let homogeneous: Vec<[f64; 4]> = s
                    .control_points()
                    .iter()
                    .map(|q| [q.x, q.y, q.z, 1.0])
                    .collect();
                let (_, pts) = crate::geom::spline_piece(
                    s.degree(),
                    s.knots(),
                    &homogeneous,
                    (a.max(lo), b.min(hi)),
                );
                Some(
                    pts.iter()
                        .map(|h| flat(Point3::new(h[0], h[1], h[2])))
                        .collect(),
                )
            }
            _ => None,
        }
    };
    let polygon = |q: &[Vec2]| q.windows(2).map(|w| w[0].dist(w[1])).sum::<f64>();
    // The first pieces: a conic's quarter turns, a spline's knot spans.
    let mut cuts = vec![t0];
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let k = ((t1 - t0) / (0.5 * std::f64::consts::PI)).ceil().max(1.0) as usize;
            cuts.extend((1..k).map(|i| t0 + (t1 - t0) * i as f64 / k as f64));
        }
        Curve::BSpline(s) => cuts.extend(s.knots().iter().copied().filter(|&k| k > t0 && k < t1)),
        Curve::Intersection(x) => cuts.extend(
            x.approx
                .knots()
                .iter()
                .copied()
                .filter(|&k| k > t0 && k < t1),
        ),
        _ => return false,
    }
    cuts.push(t1);
    cuts.dedup_by(|x, y| *x - *y <= 1e-12);
    let reach = std::f64::consts::PI * least;
    let longest = reach / 16.0;
    let mut pieces: Vec<(f64, f64, Vec<Vec2>)> = Vec::new();
    let mut stack: Vec<(f64, f64)> = cuts.windows(2).rev().map(|w| (w[0], w[1])).collect();
    while let Some((a, b)) = stack.pop() {
        let Some(q) = hull(a, b) else {
            return false;
        };
        if polygon(&q) > longest {
            if pieces.len() + stack.len() > 4096 || b - a <= 1e-12 * (t1 - t0) {
                return false;
            }
            let m = 0.5 * (a + b);
            stack.push((m, b));
            stack.push((a, m));
        } else {
            pieces.push((a, b, q));
        }
    }
    // Each piece's place along the curve: the control polygons before it and through it, which
    // bound the length of the curve between any two of its points from above.
    let mut along = vec![0.0];
    for p in &pieces {
        let last = *along.last().expect("one");
        along.push(last + polygon(&p.2));
    }
    let total = *along.last().expect("one");
    let boxes: Vec<(Vec2, Vec2)> = pieces.iter().map(|p| bounds(&p.2)).collect();
    let apart = 2.0 * radius;
    for i in 0..pieces.len() {
        for j in i + 1..pieces.len() {
            // The farthest two of their points can be along the curve, either way round a
            // closed one.
            let mut far = along[j + 1] - along[i];
            if closed {
                far = far.min(total - along[j] + along[i + 1]);
            }
            if far <= reach {
                continue;
            }
            if box_gap(boxes[i], boxes[j]) > apart {
                continue;
            }
            let (a, b) = (&pieces[i], &pieces[j]);
            if !certified_apart(
                &hull,
                (a.0, a.1, a.2.clone()),
                (b.0, b.1, b.2.clone()),
                apart,
                0,
            ) {
                return false;
            }
        }
    }
    true
}

/// Whether two pieces of a curve, each over its parameters with its control points, lie more than
/// `apart` from each other, by their hulls, each halved in turn where the hulls come nearer, to a
/// depth past which they are not certified.
fn certified_apart(
    hull: &dyn Fn(f64, f64) -> Option<Vec<Vec2>>,
    a: (f64, f64, Vec<Vec2>),
    b: (f64, f64, Vec<Vec2>),
    apart: f64,
    depth: u32,
) -> bool {
    if hulls_gap(&a.2, &b.2) > apart {
        return true;
    }
    if depth >= 12 {
        return false;
    }
    let halves = |p: &(f64, f64, Vec<Vec2>)| -> Option<[(f64, f64, Vec<Vec2>); 2]> {
        let m = 0.5 * (p.0 + p.1);
        Some([(p.0, m, hull(p.0, m)?), (m, p.1, hull(m, p.1)?)])
    };
    let (Some(ha), Some(hb)) = (halves(&a), halves(&b)) else {
        return false;
    };
    for x in &ha {
        for y in &hb {
            if box_gap(bounds(&x.2), bounds(&y.2)) > apart {
                continue;
            }
            if !certified_apart(hull, x.clone(), y.clone(), apart, depth + 1) {
                return false;
            }
        }
    }
    true
}

/// The box of `pts`.
fn bounds(pts: &[Vec2]) -> (Vec2, Vec2) {
    pts.iter().fold(
        (
            Vec2::new(f64::INFINITY, f64::INFINITY),
            Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        ),
        |(lo, hi), p| {
            (
                Vec2::new(lo.x.min(p.x), lo.y.min(p.y)),
                Vec2::new(hi.x.max(p.x), hi.y.max(p.y)),
            )
        },
    )
}

/// The distance between two boxes, nothing where they meet.
fn box_gap((alo, ahi): (Vec2, Vec2), (blo, bhi): (Vec2, Vec2)) -> f64 {
    let dx = (blo.x - ahi.x).max(alo.x - bhi.x).max(0.0);
    let dy = (blo.y - ahi.y).max(alo.y - bhi.y).max(0.0);
    dx.hypot(dy)
}

/// The distance between the convex hulls of `a` and `b`, nothing where they meet: where neither
/// holds a point of the other, it is the least distance between a segment joining two points of
/// one and a segment joining two of the other, as the hulls' nearest points lie on edges of them
/// and every such segment lies inside its hull.
fn hulls_gap(a: &[Vec2], b: &[Vec2]) -> f64 {
    let inside = |p: Vec2, of: &[Vec2]| {
        let moved: Vec<Vec2> = of.iter().map(|q| *q - p).collect();
        moved.iter().any(|q| q.norm() == 0.0) || hull_distance(&moved).is_none()
    };
    if a.iter().any(|&p| inside(p, b)) || b.iter().any(|&p| inside(p, a)) {
        return 0.0;
    }
    let point_seg = |p: Vec2, s: Vec2, t: Vec2| {
        let st = t - s;
        let k = if st.dot(st) > 0.0 {
            ((p - s).dot(st) / st.dot(st)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        p.dist(s + st * k)
    };
    let crosses = |p: Vec2, q: Vec2, s: Vec2, t: Vec2| {
        let side = |a: Vec2, b: Vec2, c: Vec2| (b - a).cross(c - a);
        let (d1, d2) = (side(s, t, p), side(s, t, q));
        let (d3, d4) = (side(p, q, s), side(p, q, t));
        d1 * d2 < 0.0 && d3 * d4 < 0.0
    };
    let mut least = f64::INFINITY;
    for (i, &p) in a.iter().enumerate() {
        for &q in &a[i..] {
            for (k, &s) in b.iter().enumerate() {
                for &t in &b[k..] {
                    if crosses(p, q, s, t) {
                        return 0.0;
                    }
                    least = least
                        .min(point_seg(p, s, t))
                        .min(point_seg(q, s, t))
                        .min(point_seg(s, p, q))
                        .min(point_seg(t, p, q));
                }
            }
        }
    }
    least
}

/// The least radius of curvature over `range` of the ellipse `a·cos t·x + b·sin t·y`. It is
/// `(a² sin² t + b² cos² t)^(3/2) / ab`, the speed cubed over the cross of the first two
/// derivatives, `ab`; the speed squared runs monotonically in `sin² t` between the vertices, the
/// multiples of a quarter turn, so the least lies at an end of the range or at a vertex inside it:
/// `b²/a` at the ends of the long axis, which a range short of them need not reach.
pub(crate) fn ellipse_least_bend(a: f64, b: f64, (t0, t1): (f64, f64)) -> f64 {
    let rho = |t: f64| {
        let (s, c) = t.sin_cos();
        ((a * s).powi(2) + (b * c).powi(2)).powf(1.5) / (a * b)
    };
    let quarter = 0.5 * std::f64::consts::PI;
    let mut least = rho(t0).min(rho(t1));
    if t1 - t0 >= TAU {
        return least.min(b * b / a).min(a * a / b);
    }
    let mut k = (t0 / quarter).ceil();
    while k * quarter <= t1 {
        least = least.min(rho(k * quarter));
        k += 1.0;
    }
    least
}

/// The least radius of curvature of the parabola arc whose derivative runs straight from `d0` to
/// `d1` over its span, its second derivative the fixed `e`: `|c′|³ / |c′ × c″|`, the cross the
/// same all along, least where the speed is, at the foot of the origin on the segment from `d0` to
/// `d1`, the arc's vertex where it lies inside. `None` for a straight span, which bends nowhere and
/// is bounded by infinity, as is a line: `Some(∞)` then.
fn parabola_least_bend(d0: Vec2, d1: Vec2, e: Vec2) -> Option<f64> {
    let cross = d0.cross(e).abs();
    if cross == 0.0 {
        return Some(f64::INFINITY);
    }
    let w = d1 - d0;
    let s = if w.dot(w) > 0.0 {
        (-d0.dot(w) / w.dot(w)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let speed = (d0 + w * s).norm();
    (speed > 0.0).then(|| speed.powi(3) / cross)
}

/// The distance from the origin to the convex hull of `pts`, or `None` where the hull holds it:
/// it lies outside only if the points' directions from it leave a gap of more than half a turn,
/// and then the nearest point of the hull is on a segment between two of them.
fn hull_distance(pts: &[Vec2]) -> Option<f64> {
    let mut angles: Vec<f64> = pts
        .iter()
        .map(|q| (q.norm() > 0.0).then(|| q.y.atan2(q.x)))
        .collect::<Option<_>>()?;
    angles.sort_by(f64::total_cmp);
    let mut widest = angles[0] + TAU - angles[angles.len() - 1];
    for w in angles.windows(2) {
        widest = widest.max(w[1] - w[0]);
    }
    if widest <= std::f64::consts::PI {
        return None;
    }
    let seg = |a: Vec2, b: Vec2| {
        let ab = b - a;
        let t = if ab.dot(ab) > 0.0 {
            (-a.dot(ab) / ab.dot(ab)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (a + ab * t).norm()
    };
    Some(
        pts.iter()
            .flat_map(|&a| pts.iter().map(move |&b| seg(a, b)))
            .fold(f64::INFINITY, f64::min),
    )
}

fn finish(b: Brep) -> Result<Brep> {
    let issues = check::check(&b);
    if issues.is_empty() {
        Ok(b)
    } else {
        Err(Error::InvalidResult(
            issues.into_iter().map(|i| i.to_string()).collect(),
        ))
    }
}

struct PlacedLoop {
    segs: Vec<(PlacedSegment, crate::profile::Names)>,
}

impl PlacedLoop {
    // An open run has one more point id than segments, for the end of the last.
    fn points(&self, count: usize) -> Vec<Point3> {
        let mut points: Vec<_> = self
            .segs
            .iter()
            .map(|(s, _)| s.curve.eval(traversal(s).0))
            .collect();
        if count > self.segs.len()
            && let Some((s, _)) = self.segs.last()
        {
            points.push(s.curve.eval(traversal(s).1));
        }
        points
    }
}

fn place(profile: &Profile, frame: &Frame) -> Vec<PlacedLoop> {
    profile
        .loops
        .iter()
        .map(|lp| PlacedLoop {
            segs: lp
                .segments
                .iter()
                .map(|s| (s.segment.place(frame), s.names.clone()))
                .collect(),
        })
        .collect()
}

/// Sweeps `profile`, drawn on `frame`'s xy plane, `distance` along the frame's normal (against it
/// when negative). `start` is the cap on the sketch plane.
pub fn extrude(profile: &Profile, frame: &Frame, distance: f64, feature: &str) -> Result<Brep> {
    finish(extrude_unchecked(profile, frame, distance, feature)?)
}

fn extrusion_base(frame: &Frame, distance: f64) -> Result<Frame> {
    if !distance.is_finite() {
        return invalid("extrusion distance must be finite");
    }
    if distance.abs() <= tol::LINEAR {
        return invalid("extrusion distance must be nonzero");
    }
    Ok(if distance > 0.0 {
        *frame
    } else {
        frame.translated(frame.z * distance)
    })
}

/// [`extrude`] without the check of its result, for a caller that keeps only some of its faces
/// and checks the solid it builds them into.
pub(crate) fn extrude_unchecked(
    profile: &Profile,
    frame: &Frame,
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    let base = extrusion_base(frame, distance)?;
    let touching = profile.touching()?;
    let mut extrusion = ExtrusionBuilder::new(frame.z, distance.abs(), touching.touch.len());
    let lift = extrusion.lift;
    let top = base.translated(lift.t);
    let (lo_name, hi_name) = if distance < 0.0 {
        (FaceName::END, FaceName::START)
    } else {
        (FaceName::START, FaceName::END)
    };
    let caps = cap_faces(&touching);

    let mut b = Brep::new();
    let mut faces = Vec::new();
    for _ in &caps {
        faces.push(b.add_face(
            Surface::Plane(Plane { frame: base }),
            true,
            [FaceName::new(feature, lo_name)],
        ));
        faces.push(b.add_face(
            Surface::Plane(Plane { frame: top }),
            false,
            [FaceName::new(feature, hi_name)],
        ));
    }
    let placed = place(&touching.profile, &base);
    let mut bottom_e: Vec<Vec<EdgeId>> = Vec::with_capacity(placed.len());
    let mut top_e: Vec<Vec<EdgeId>> = Vec::with_capacity(placed.len());
    let mut side: Vec<Vec<(FaceId, CoedgeId, CoedgeId)>> = Vec::with_capacity(placed.len());

    for (l, lp) in placed.iter().enumerate() {
        let walls = extrusion.extruded_walls(&mut b, lp, &touching.starts[l], feature, &mut faces);
        bottom_e.push(walls.bottom);
        top_e.push(walls.top);
        side.push(walls.sides);
    }
    let lo_loop = |cycle: &[(usize, usize)]| -> Vec<CoedgeSpec> {
        cycle
            .iter()
            .rev()
            .map(|&(l, i)| {
                let s = &placed[l].segs[i].0;
                let at = s.curve.eval(traversal(s).1);
                coedge(bottom_e[l][i], s.forward, plane_pcurve(&base, &s.curve, at))
            })
            .collect()
    };
    let hi_loop = |cycle: &[(usize, usize)]| -> Vec<CoedgeSpec> {
        cycle
            .iter()
            .map(|&(l, i)| {
                let s = &placed[l].segs[i].0;
                let c = s.curve.transformed(&lift);
                let at = c.eval(traversal(s).0);
                coedge(top_e[l][i], !s.forward, plane_pcurve(&top, &c, at))
            })
            .collect()
    };
    for (f, cap) in caps.iter().enumerate() {
        for cycle in cap {
            b.add_loop(faces[2 * f], lo_loop(cycle));
        }
    }
    for (f, cap) in caps.iter().enumerate() {
        for cycle in cap {
            b.add_loop(faces[2 * f + 1], hi_loop(cycle));
        }
    }
    // Where loops touch, the vertical edge there has four faces or more: each side face ending
    // there pairs with the one its boundary runs on to, across the material between them, and
    // lies beside the one counter-clockwise of it, across the empty wedge.
    for (l, sides) in side.iter().enumerate() {
        for (i, &(_, _, end)) in sides.iter().enumerate() {
            let k = sides.len();
            if touching.touch[touching.starts[l][(i + 1) % k]] {
                let (nl, ni) = touching.next[l][i];
                b.pair(end, side[nl][ni].1);
            }
        }
    }
    for &((l, i), (ol, oi)) in &touching.beside {
        b.set_beside(side[l][i].2, side[ol][oi].1);
    }
    let shells = sheets(&b, &faces);
    let outer = shells.len();
    let shells: Vec<_> = shells.into_iter().map(|f| b.add_shell(f)).collect();
    b.add_solid_of(shells, outer);
    Ok(b)
}

pub(crate) fn extrude_run(
    b: &mut Brep,
    run: &[NamedSegment],
    frame: &Frame,
    distance: f64,
    feature: &str,
) -> Result<Vec<FaceId>> {
    let base = extrusion_base(frame, distance)?;
    let (profile, closed) = Profile::run(run)?;
    let points = run.len() + usize::from(!closed);
    let ids: Vec<_> = (0..points).collect();
    let mut extrusion = ExtrusionBuilder::new(frame.z, distance.abs(), points);
    let mut faces = Vec::new();
    let placed = place(&profile, &base);
    extrusion.extruded_walls(b, &placed[0], &ids, feature, &mut faces);
    Ok(faces)
}

struct ExtrusionBuilder {
    n: Vec3,
    h: f64,
    lift: Transform,
    bottom_v: Vec<Option<VertexId>>,
    top_v: Vec<Option<VertexId>>,
    vertical_e: Vec<Option<EdgeId>>,
}

struct Extruded {
    bottom: Vec<EdgeId>,
    top: Vec<EdgeId>,
    // Each side face, and its coedges on the vertical edges at its start and its end.
    sides: Vec<(FaceId, CoedgeId, CoedgeId)>,
}

impl ExtrusionBuilder {
    fn new(n: Vec3, h: f64, points: usize) -> Self {
        Self {
            n,
            h,
            lift: Transform::translation(n * h),
            bottom_v: vec![None; points],
            top_v: vec![None; points],
            vertical_e: vec![None; points],
        }
    }

    fn extruded_walls(
        &mut self,
        b: &mut Brep,
        lp: &PlacedLoop,
        ids: &[usize],
        feature: &str,
        faces: &mut Vec<FaceId>,
    ) -> Extruded {
        let (n, h, lift) = (self.n, self.h, self.lift);
        let up = lift.t;
        let k = ids.len();
        let start_pts = lp.points(k);
        for (i, &p) in start_pts.iter().enumerate() {
            if self.bottom_v[ids[i]].is_none() {
                self.bottom_v[ids[i]] = Some(b.add_vertex(p));
            }
        }
        for (i, &p) in start_pts.iter().enumerate() {
            if self.top_v[ids[i]].is_none() {
                self.top_v[ids[i]] = Some(b.add_vertex(p + up));
            }
        }
        let bv = |i: usize| self.bottom_v[ids[i]].expect("each vertex is made");
        let tv = |i: usize| self.top_v[ids[i]].expect("each vertex is made");
        let mut lo_edges = Vec::with_capacity(k);
        let mut hi_edges = Vec::with_capacity(k);
        for (i, (s, _)) in lp.segs.iter().enumerate() {
            let (va, vb) = (i, (i + 1) % k);
            let (s0, s1) = if s.forward { (va, vb) } else { (vb, va) };
            lo_edges.push(b.add_edge(s.curve.clone(), s.range, bv(s0), bv(s1)));
            hi_edges.push(b.add_edge(s.curve.transformed(&lift), s.range, tv(s0), tv(s1)));
        }
        for (i, &p) in start_pts.iter().enumerate() {
            if self.vertical_e[ids[i]].is_none() {
                let line = Line { origin: p, dir: n };
                self.vertical_e[ids[i]] =
                    Some(b.add_edge(Curve::Line(line), (0.0, h), bv(i), tv(i)));
            }
        }
        let ve = |i: usize| self.vertical_e[ids[i % k]].expect("each vertical edge is made");
        let mut sides = Vec::with_capacity(k);
        for (i, (s, name)) in lp.segs.iter().enumerate() {
            let surface = match &s.curve {
                Curve::Line(l) => Surface::Plane(Plane {
                    frame: Frame {
                        origin: l.origin,
                        x: l.dir,
                        y: n,
                        z: l.dir.cross(n),
                    },
                }),
                Curve::Circle(c) => Surface::Cylinder(Cylinder {
                    frame: c.frame,
                    radius: c.radius,
                }),
                other => Surface::Extrusion(Box::new(Extrusion {
                    curve: other.clone(),
                    dir: n,
                })),
            };
            let face = b.add_face(surface, !s.forward, FaceName::all(feature, name));
            let (ta, tb) = traversal(s);
            let lp_id = b.add_loop(
                face,
                vec![
                    coedge(
                        lo_edges[i],
                        !s.forward,
                        affine(Vec2::ZERO, Vec2::new(1.0, 0.0)),
                    ),
                    coedge(
                        ve(i + 1),
                        false,
                        affine(Vec2::new(tb, 0.0), Vec2::new(0.0, 1.0)),
                    ),
                    coedge(
                        hi_edges[i],
                        s.forward,
                        affine(Vec2::new(0.0, h), Vec2::new(1.0, 0.0)),
                    ),
                    coedge(ve(i), true, affine(Vec2::new(ta, 0.0), Vec2::new(0.0, 1.0))),
                ],
            );
            let cs = &b.lp(lp_id).coedges;
            sides.push((face, cs[3], cs[1]));
            faces.push(face);
        }
        Extruded {
            bottom: lo_edges,
            top: hi_edges,
            sides,
        }
    }
}

/// The cap faces of an extrusion of `touching`: the closed chains round the boundary of the
/// profile's region that run counter-clockwise, each with the clockwise chains it holds. Where no
/// loops touch, the outline with every hole.
fn cap_faces(touching: &crate::profile::Touching) -> Vec<Vec<Vec<(usize, usize)>>> {
    let cycles = touching.cycles();
    let loops: Vec<crate::profile::ProfileLoop> =
        cycles.iter().map(|c| touching.as_loop(c)).collect();
    let areas: Vec<f64> = loops.iter().map(|l| l.signed_area2()).collect();
    let outers: Vec<usize> = (0..cycles.len()).filter(|&c| areas[c] > 0.0).collect();
    let mut caps: Vec<Vec<Vec<(usize, usize)>>> =
        outers.iter().map(|&o| vec![cycles[o].clone()]).collect();
    for (c, cycle) in cycles.iter().enumerate() {
        if areas[c] > 0.0 {
            continue;
        }
        // A point of the hole off its vertices, inside the smallest outline round it.
        let inside = touching.segment(cycle[0]).segment.at(0.5);
        let host = (0..outers.len())
            .filter(|&k| winding(&loops[outers[k]].polygon(), inside) != 0)
            .min_by(|&j, &k| areas[outers[j]].total_cmp(&areas[outers[k]]))
            .unwrap_or(0);
        if let Some(cap) = caps.get_mut(host) {
            cap.push(cycle.clone());
        }
    }
    caps
}

/// How many times the closed polygon `ring` winds counter-clockwise round `p`.
fn winding(ring: &[Vec2], p: Vec2) -> i32 {
    let mut w = 0;
    for k in 0..ring.len() {
        let (a, c) = (ring[k], ring[(k + 1) % ring.len()]);
        let side = (c - a).cross(p - a);
        if a.y <= p.y && c.y > p.y && side > 0.0 {
            w += 1;
        } else if a.y > p.y && c.y <= p.y && side < 0.0 {
            w -= 1;
        }
    }
    w
}

/// `faces` grouped into sheets: faces joined through an edge two of them use, or through coedges
/// paired across the material where more use it; each sheet in the order of `faces`.
pub(crate) fn sheets(b: &Brep, faces: &[FaceId]) -> Vec<Vec<FaceId>> {
    let at: std::collections::BTreeMap<FaceId, usize> =
        faces.iter().enumerate().map(|(k, &f)| (f, k)).collect();
    let mut root: Vec<usize> = (0..faces.len()).collect();
    fn find(root: &mut [usize], mut k: usize) -> usize {
        while root[k] != k {
            root[k] = root[root[k]];
            k = root[k];
        }
        k
    }
    for c in b.coedge_ids() {
        let Some(p) = b.partner(c) else { continue };
        let (x, y) = (at[&b.coedge_face(c)], at[&b.coedge_face(p)]);
        let (x, y) = (find(&mut root, x), find(&mut root, y));
        root[x.max(y)] = x.min(y);
    }
    let mut out: Vec<Vec<FaceId>> = Vec::new();
    let mut sheet_of: Vec<Option<usize>> = vec![None; faces.len()];
    for (k, &f) in faces.iter().enumerate() {
        let r = find(&mut root, k);
        match sheet_of[r] {
            Some(s) => out[s].push(f),
            None => {
                sheet_of[r] = Some(out.len());
                out.push(vec![f]);
            }
        }
    }
    out
}

/// A segment's turned face, if it sweeps one, and its coedges on the rings at its start and end.
type TurnedFace = Option<(FaceId, Option<CoedgeId>, Option<CoedgeId>)>;

/// How a swept face's surface parameterises the profile curve at angle 0: `v = v0 + dv·t`. A
/// plane has cartesian parameters instead.
enum Sweep {
    Curved { surface: Surface, v0: f64, dv: f64 },
    Plane { surface: Surface, frame: Frame },
}

struct Axis {
    origin: Point3,
    frame: Frame,
    off_plane: bool,
}

impl Axis {
    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.frame.z)
    }

    fn radius(&self, p: Point3) -> f64 {
        let d = p - self.origin;
        (d - self.frame.z * d.dot(self.frame.z)).norm()
    }

    fn at_height(&self, h: f64) -> Frame {
        self.frame.translated(self.frame.z * h)
    }

    fn frame_at(&self, p: Point3) -> Frame {
        let h = self.height(p);
        if !self.off_plane {
            return self.at_height(h);
        }
        let d = p - self.origin;
        let radial = self.frame.x * d.dot(self.frame.x) + self.frame.y * d.dot(self.frame.y);
        let x = radial.unit().unwrap_or(self.frame.x);
        Frame {
            origin: self.origin + self.frame.z * h,
            x,
            y: self.frame.z.cross(x),
            z: self.frame.z,
        }
    }
}

fn classify(axis: &Axis, s: &PlacedSegment) -> Sweep {
    let (e_rho, a) = (axis.frame.x, axis.frame.z);
    match &s.curve {
        Curve::Line(l) => {
            let (rho, h) = (axis.radius(l.origin), axis.height(l.origin));
            let (dr, dh) = (l.dir.dot(e_rho), l.dir.dot(a));
            if dr.abs() <= tol::ANGULAR {
                Sweep::Curved {
                    surface: Surface::Cylinder(Cylinder {
                        frame: axis.frame_at(l.origin),
                        radius: rho,
                    }),
                    v0: 0.0,
                    dv: dh,
                }
            } else if dh.abs() <= tol::ANGULAR {
                let frame = axis.at_height(h);
                Sweep::Plane {
                    surface: Surface::Plane(Plane { frame }),
                    frame,
                }
            } else if axis.off_plane {
                revolution(axis, &s.curve)
            } else {
                let frame = axis.at_height(h);
                let cone = Cone {
                    frame,
                    radius: rho,
                    half_angle: dr.atan2(dh),
                };
                Sweep::Curved {
                    surface: Surface::Cone(cone),
                    v0: 0.0,
                    dv: 1.0,
                }
            }
        }
        Curve::Circle(c) if !axis.off_plane => {
            let (rho, h) = (axis.radius(c.frame.origin), axis.height(c.frame.origin));
            let x = c.frame.x;
            let phi0 = x.dot(a).atan2(x.dot(e_rho));
            let sign = if c.frame.z.dot(axis.frame.y) > 0.0 {
                -1.0
            } else {
                1.0
            };
            let mid = phi0 + sign * 0.5 * (s.range.0 + s.range.1);
            let phi0 = phi0 - (mid / TAU).round() * TAU;
            let frame = axis.at_height(h);
            if rho <= tol::LINEAR {
                let surface = Surface::Sphere(Sphere {
                    frame,
                    radius: c.radius,
                });
                return Sweep::Curved {
                    surface,
                    v0: phi0,
                    dv: sign,
                };
            }
            if (c.frame.origin - axis.origin).dot(e_rho) < 0.0 {
                // The circle's centre lies across the axis from the arc: the arc turns into the
                // inner sheet of a spindle torus, where a torus's closed-form projection, which
                // takes the half-plane of the point, finds the outer sheet. Its exact surface of
                // revolution projects onto the arc itself.
                return revolution(axis, &s.curve);
            }
            // A meridian tangent to the axis ends at the pole of a horn
            // torus. Subtracting the placed centre and axis origins can
            // lose a few bits: even a one-ulp gap would remove that pole.
            let tangent = [s.range.0, s.range.1].into_iter().any(|t| {
                let phi = phi0 + sign * t;
                phi.cos() < 0.0 && phi.sin().abs() <= tol::ANGULAR
            });
            let surface = Surface::Torus(Torus {
                frame,
                major: if tangent && (rho - c.radius).abs() <= tol::LINEAR {
                    c.radius
                } else {
                    rho
                },
                minor: c.radius,
            });
            Sweep::Curved {
                surface,
                v0: phi0,
                dv: sign,
            }
        }
        other => revolution(axis, other),
    }
}

fn revolution(axis: &Axis, curve: &Curve) -> Sweep {
    Sweep::Curved {
        surface: Surface::Revolution(Box::new(Revolution {
            curve: curve.clone(),
            origin: axis.origin,
            axis: axis.frame.z,
        })),
        v0: 0.0,
        dv: 1.0,
    }
}

/// Turns `profile`, drawn on `frame`'s xy plane, by `angle` (radians, right-handed) about the line
/// through `origin` along `dir`, which must lie in the sketch plane and not cross the profile. A
/// partial turn has `start` and `end` caps; a full one has none.
pub fn revolve(
    profile: &Profile,
    frame: &Frame,
    origin: Point3,
    dir: Vec3,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    finish(revolve_unchecked(
        profile, frame, origin, dir, angle, feature,
    )?)
}

fn revolve_motion(frame: &Frame, origin: Point3, dir: Vec3, angle: f64) -> Result<(Vec3, f64)> {
    let Some(mut a) = dir.unit() else {
        return invalid("revolve axis has no direction");
    };
    if a.dot(frame.z).abs() > tol::ANGULAR
        || (origin - frame.origin).dot(frame.z).abs() > tol::LINEAR
    {
        return invalid("revolve axis must lie in the sketch plane");
    }
    let mut angle = angle;
    if angle < 0.0 {
        a = -a;
        angle = -angle;
    }
    if !(angle > tol::ANGULAR && angle <= TAU + tol::ANGULAR) {
        return invalid("revolve angle must be in (0, 360°]");
    }
    if angle >= TAU - tol::ANGULAR {
        angle = TAU;
    }
    Ok((a, angle))
}

fn turning(
    profile: &mut Profile,
    frame: &Frame,
    origin: Point3,
    a: Vec3,
    full: bool,
    touches: &[Vec2],
) -> Result<Axis> {
    let mut e_rho = frame.z.cross(a);
    // The signed distance from the axis line, in sketch coordinates: n·p + c.
    let n = Vec2::new(frame.x.dot(e_rho), frame.y.dot(e_rho));
    let c = (frame.origin - origin).dot(e_rho);
    let (above, below) = across::sides(profile, n, c)?;
    if above && below {
        return invalid("revolve axis crosses the profile");
    }
    if !full {
        // Where the profile touches the axis inside a segment, the caps and the side meet in that
        // one point, which only a vertex there lets them share.
        *profile = across::split_at_touches(profile, n, c)?;
    }
    if !above {
        e_rho = -e_rho;
    }
    let axis = Axis {
        origin,
        frame: Frame {
            origin,
            x: e_rho,
            y: a.cross(e_rho),
            z: a,
        },
        off_plane: false,
    };
    if let Some(p) = touches
        .iter()
        .find(|p| (n.dot(**p) + c).abs() <= tol::LINEAR)
    {
        return Err(Error::Unsupported(format!(
            "turning a profile whose loops touch on the axis, at ({:.6}, {:.6})",
            p.x, p.y
        )));
    }
    Ok(axis)
}

/// Exact revolution for a circular path sweep whose axis is parallel to, and offset from,
/// `frame`'s plane. Returns `None` to fall back to the general path for non-analytic segments,
/// touching loops, sections failing the starting curvature-centre check, or sections within
/// [`tol::LINEAR`] of the axis plane.
fn try_revolve_off_plane(
    profile: &Profile,
    frame: &Frame,
    circle: &Circle,
    (u0, u1): (f64, f64),
    feature: &str,
) -> Option<Result<Brep>> {
    let analytic = profile.loops.iter().flat_map(|lp| &lp.segments).all(|s| {
        matches!(
            s.segment,
            Segment::Line { .. }
                | Segment::Arc { .. }
                | Segment::Circle { .. }
                | Segment::Ellipse { .. }
        )
    });
    if !analytic {
        return None;
    }
    let mut angle = u1 - u0;
    if angle > TAU + tol::ANGULAR {
        return Some(invalid("revolve angle must be in (0, 360°]"));
    }
    if angle <= tol::ANGULAR {
        return None;
    }
    if angle >= TAU - tol::ANGULAR {
        angle = TAU;
    }
    let Ok((clean, touches)) = profile.normalized_touches() else {
        return None;
    };
    if !touches.is_empty() {
        return None;
    }
    let origin = circle.frame.origin;
    let a = circle.frame.z;
    let inward = -circle.frame.radial(u0);
    let n_in = Vec2::new(inward.dot(frame.x), inward.dot(frame.y));
    let c_in = inward.dot(frame.origin - origin);
    if !matches!(
        across::sides(&clean, n_in, c_in + 2.0 * tol::LINEAR),
        Ok((false, _))
    ) {
        return None;
    }
    let mut e_rho = frame.z.cross(a);
    let n = Vec2::new(frame.x.dot(e_rho), frame.y.dot(e_rho));
    let c = (frame.origin - origin).dot(e_rho);
    let Ok((near_or_above, _)) = across::sides(&clean, n, c + 2.0 * tol::LINEAR) else {
        return None;
    };
    let Ok((_, near_or_below)) = across::sides(&clean, n, c - 2.0 * tol::LINEAR) else {
        return None;
    };
    if near_or_above && near_or_below {
        return None;
    }
    if !near_or_above {
        e_rho = -e_rho;
    }
    let axis = Axis {
        origin,
        frame: Frame {
            origin,
            x: e_rho,
            y: a.cross(e_rho),
            z: a,
        },
        off_plane: true,
    };
    Some(revolve_prepared(clean, &touches, frame, axis, angle, feature).and_then(finish))
}

/// [`revolve`] without the check of its result, as [`extrude_unchecked`].
pub(crate) fn revolve_unchecked(
    profile: &Profile,
    frame: &Frame,
    origin: Point3,
    dir: Vec3,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    let (a, angle) = revolve_motion(frame, origin, dir, angle)?;
    let full = angle == TAU;
    let (mut profile, touches) = profile.normalized_touches()?;
    let axis = turning(&mut profile, frame, origin, a, full, &touches)?;
    revolve_prepared(profile, &touches, frame, axis, angle, feature)
}

fn revolve_prepared(
    profile: Profile,
    touches: &[Vec2],
    frame: &Frame,
    axis: Axis,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    let (origin, a, e_rho, e_theta, off_plane) = (
        axis.origin,
        axis.frame.z,
        axis.frame.x,
        axis.frame.y,
        axis.off_plane,
    );
    let full = angle == TAU;
    // Cut where the loops touch, and the caps' chains round the region, read with the outline
    // counter-clockwise; then the loops turned to run with the turn about the axis.
    let touching = profile.cut_at(touches)?;
    let mut caps = cap_faces(&touching);
    let touching = if frame.z.dot(e_theta) < 0.0 {
        for cap in &mut caps {
            for cycle in cap.iter_mut() {
                *cycle = touching.reversed_cycle(cycle);
            }
        }
        touching.reversed()
    } else {
        touching
    };
    let profile = &touching.profile;
    // Each chain's caps are made once the last loop it runs along is.
    let cap_after: Vec<Vec<usize>> = caps
        .iter()
        .map(|cap| {
            cap.iter()
                .map(|cycle| cycle.iter().map(|&(l, _)| l).max().unwrap_or(0))
                .collect()
        })
        .collect();
    let mut revolution = RevolutionBuilder::new(axis, angle, touching.touch.len());
    let turn = revolution.turn;

    let mut b = Brep::new();
    let start_frame = Frame {
        origin: if off_plane { frame.origin } else { origin },
        x: e_rho,
        y: a,
        z: e_rho.cross(a),
    };
    let end_frame = start_frame.transformed(&turn);
    let mut cap_faces_made: Vec<(FaceId, FaceId)> = Vec::new();
    let mut faces: Vec<FaceId> = Vec::new();
    if !full {
        for _ in &caps {
            let pair = (
                b.add_face(
                    Surface::Plane(Plane { frame: start_frame }),
                    false,
                    [FaceName::new(feature, FaceName::START)],
                ),
                b.add_face(
                    Surface::Plane(Plane { frame: end_frame }),
                    true,
                    [FaceName::new(feature, FaceName::END)],
                ),
            );
            cap_faces_made.push(pair);
            faces.extend([pair.0, pair.1]);
        }
    }
    let mut all_e0: Vec<Vec<Option<EdgeId>>> = Vec::new();
    let mut all_e1: Vec<Vec<Option<EdgeId>>> = Vec::new();
    let mut side: Vec<Vec<TurnedFace>> = Vec::new();
    let placed = place(profile, frame);
    let mut loops_faces: Vec<Vec<FaceId>> = Vec::new();

    for (l, lp) in placed.iter().enumerate() {
        let walls = revolution.revolved_walls(&mut b, lp, &touching.starts[l], feature);
        side.push(walls.sides);
        all_e0.push(walls.e0);
        all_e1.push(walls.e1);
        loops_faces.push(walls.faces);
        for (f, (cap, after)) in caps.iter().zip(&cap_after).enumerate() {
            let Some(&(sc, ec)) = cap_faces_made.get(f) else {
                continue;
            };
            for (cycle, &last) in cap.iter().zip(after) {
                if last != l {
                    continue;
                }
                let lo_loop: Vec<CoedgeSpec> = cycle
                    .iter()
                    .rev()
                    .map(|&(cl, ci)| {
                        let s = &placed[cl].segs[ci].0;
                        let e = all_e0[cl][ci].expect("partial sweep has edges");
                        coedge(
                            e,
                            s.forward,
                            plane_pcurve(&start_frame, &s.curve, s.curve.eval(traversal(s).1)),
                        )
                    })
                    .collect();
                b.add_loop(sc, lo_loop);
                let hi_loop: Vec<CoedgeSpec> = cycle
                    .iter()
                    .map(|&(cl, ci)| {
                        let s = &placed[cl].segs[ci].0;
                        let e = all_e1[cl][ci].expect("partial sweep has edges");
                        let c = s.curve.transformed(&turn);
                        coedge(
                            e,
                            !s.forward,
                            plane_pcurve(&end_frame, &c, c.eval(traversal(s).0)),
                        )
                    })
                    .collect();
                b.add_loop(ec, hi_loop);
            }
        }
    }
    // Where loops touch, the ring there has four faces or more, paired as an extrusion's upright
    // edge is.
    for (l, sides) in side.iter().enumerate() {
        let k = sides.len();
        for (i, face) in sides.iter().enumerate() {
            let Some((_, _, Some(end))) = *face else {
                continue;
            };
            if !touching.touch[touching.starts[l][(i + 1) % k]] {
                continue;
            }
            let (nl, ni) = touching.next[l][i];
            if let Some((_, Some(start), _)) = side[nl][ni] {
                b.pair(end, start);
            }
        }
    }
    for &((l, i), (ol, oi)) in &touching.beside {
        if let (Some((_, _, Some(end))), Some((_, Some(start), _))) = (side[l][i], side[ol][oi]) {
            b.set_beside(end, start);
        }
    }
    if touches.is_empty() {
        // The caps join every face into one shell; a whole turn makes a shell of each loop, the
        // outline's bounding the solid and each hole's a void.
        let mut shells: Vec<Vec<FaceId>> = Vec::new();
        if full {
            shells.extend(loops_faces);
        } else {
            shells.push(
                faces
                    .into_iter()
                    .chain(loops_faces.into_iter().flatten())
                    .collect(),
            );
        }
        let shell_ids: Vec<_> = shells.into_iter().map(|f| b.add_shell(f)).collect();
        b.add_solid(shell_ids);
        return Ok(b);
    }
    faces.extend(loops_faces.into_iter().flatten());
    // A sheet bounds the solid from outside where it has a face of a chain round the outside of
    // the region, and a void otherwise: only a whole turn leaves a void.
    let outside: Vec<FaceId> = caps
        .iter()
        .flat_map(|cap| cap[0].iter())
        .filter_map(|&(l, i)| side[l][i].map(|(f, _, _)| f))
        .collect();
    let (outer, voids): (Vec<Vec<FaceId>>, Vec<Vec<FaceId>>) = sheets(&b, &faces)
        .into_iter()
        .partition(|sheet| !full || sheet.iter().any(|f| outside.contains(f)));
    let count = outer.len();
    let shell_ids: Vec<_> = outer
        .into_iter()
        .chain(voids)
        .map(|f| b.add_shell(f))
        .collect();
    b.add_solid_of(shell_ids, count);
    Ok(b)
}

pub(crate) fn revolve_run(
    b: &mut Brep,
    run: &[NamedSegment],
    frame: &Frame,
    origin: Point3,
    dir: Vec3,
    angle: f64,
    feature: &str,
) -> Result<Vec<FaceId>> {
    let (a, angle) = revolve_motion(frame, origin, dir, angle)?;
    let (mut profile, closed) = Profile::run(run)?;
    let axis = turning(&mut profile, frame, origin, a, angle == TAU, &[])?;
    if frame.z.dot(axis.frame.y) < 0.0 {
        profile.loops[0].reverse();
    }
    let placed = place(&profile, frame);
    let points = placed[0].segs.len() + usize::from(!closed);
    let ids: Vec<_> = (0..points).collect();
    let mut revolution = RevolutionBuilder::new(axis, angle, points);
    let walls = revolution.revolved_walls(b, &placed[0], &ids, feature);
    if walls.sides.contains(&None) {
        return invalid("a segment on the revolve axis sweeps no face");
    }
    Ok(walls.faces)
}

struct RevolutionBuilder {
    axis: Axis,
    angle: f64,
    full: bool,
    turn: Transform,
    made_v0: Vec<Option<VertexId>>,
    made_v1: Vec<Option<VertexId>>,
    made_rings: Vec<Option<Option<EdgeId>>>,
}

struct Revolved {
    e0: Vec<Option<EdgeId>>,
    e1: Vec<Option<EdgeId>>,
    faces: Vec<FaceId>,
    sides: Vec<TurnedFace>,
}

impl RevolutionBuilder {
    fn new(axis: Axis, angle: f64, points: usize) -> Self {
        Self {
            turn: Transform::rotation(axis.origin, axis.frame.z, angle),
            axis,
            angle,
            full: angle == TAU,
            made_v0: vec![None; points],
            made_v1: vec![None; points],
            made_rings: vec![None; points],
        }
    }

    fn revolved_walls(
        &mut self,
        b: &mut Brep,
        lp: &PlacedLoop,
        ids: &[usize],
        feature: &str,
    ) -> Revolved {
        let axis = &self.axis;
        let (origin, a, e_theta) = (axis.origin, axis.frame.z, axis.frame.y);
        let (angle, full, turn) = (self.angle, self.full, self.turn);
        let on_axis = |p: Point3| axis.radius(p) <= tol::LINEAR;
        let k = lp.segs.len();
        let corners = ids.len();
        let pts = lp.points(corners);
        let v0: Vec<VertexId> = (0..corners)
            .map(|i| *self.made_v0[ids[i]].get_or_insert_with(|| b.add_vertex(pts[i])))
            .collect();
        let v1: Vec<VertexId> = (0..corners)
            .map(|i| {
                if full || on_axis(pts[i]) {
                    v0[i]
                } else {
                    *self.made_v1[ids[i]].get_or_insert_with(|| b.add_vertex(turn.point(pts[i])))
                }
            })
            .collect();
        let rings: Vec<Option<EdgeId>> = (0..corners)
            .map(|i| {
                *self.made_rings[ids[i]].get_or_insert_with(|| {
                    (!on_axis(pts[i])).then(|| {
                        let circle = crate::geom::Circle {
                            frame: axis.frame_at(pts[i]),
                            radius: axis.radius(pts[i]),
                        };
                        b.add_edge(Curve::Circle(circle), (0.0, angle), v0[i], v1[i])
                    })
                })
            })
            .collect();
        let ends = |i: usize, s: &PlacedSegment, v: &[VertexId]| {
            let (va, vb) = (v[i], v[(i + 1) % corners]);
            if s.forward { (va, vb) } else { (vb, va) }
        };
        let on_axis_seg: Vec<bool> = lp
            .segs
            .iter()
            .map(|(s, _)| {
                let (t0, t1) = s.range;
                [t0, 0.5 * (t0 + t1), t1]
                    .iter()
                    .all(|&t| on_axis(s.curve.eval(t)))
            })
            .collect();
        let sweeps: Vec<Option<Sweep>> = lp
            .segs
            .iter()
            .zip(&on_axis_seg)
            .map(|((s, _), &ax)| (!ax).then(|| classify(axis, s)))
            .collect();
        // Profile edges at angle 0 and at the end angle; a full turn needs them only as seams.
        let mut e0: Vec<Option<EdgeId>> = vec![None; k];
        let mut e1: Vec<Option<EdgeId>> = vec![None; k];
        for (i, (s, _)) in lp.segs.iter().enumerate() {
            let needed = !full || matches!(sweeps[i], Some(Sweep::Curved { .. }));
            if !needed {
                continue;
            }
            let (s0, s1) = ends(i, s, &v0);
            let first = b.add_edge(s.curve.clone(), s.range, s0, s1);
            e0[i] = Some(first);
            e1[i] = Some(if full || on_axis_seg[i] {
                first
            } else {
                let (s0, s1) = ends(i, s, &v1);
                b.add_edge(s.curve.transformed(&turn), s.range, s0, s1)
            });
        }
        let mut loop_faces = Vec::new();
        let mut seg_face: Vec<Option<FaceId>> = vec![None; k];
        for (i, (s, name)) in lp.segs.iter().enumerate() {
            let Some(sweep) = &sweeps[i] else { continue };
            let j = (i + 1) % corners;
            let (ta, tb) = traversal(s);
            let tm = 0.5 * (s.range.0 + s.range.1);
            let (pm, tangent) = s.curve.d1(tm);
            let tangent = if s.forward { tangent } else { -tangent };
            let half = Transform::rotation(origin, a, 0.5 * angle);
            let along = if axis.off_plane {
                a.cross(pm - origin)
            } else {
                e_theta
            };
            let outward = half.vector(tangent.cross(along));
            match sweep {
                Sweep::Curved {
                    surface,
                    v0: vo,
                    dv,
                } => {
                    let v_at = |t: f64| vo + dv * t;
                    let natural = surface.normal(0.5 * angle, v_at(tm));
                    let face = b.add_face(
                        surface.clone(),
                        natural.dot(outward) < 0.0,
                        FaceName::all(feature, name),
                    );
                    let ring_or_pole = |b: &mut Brep, idx: usize| -> EdgeId {
                        match rings[idx] {
                            Some(r) => r,
                            None => b.add_degenerate_edge(v0[idx], (0.0, angle)),
                        }
                    };
                    let rb = ring_or_pole(b, j);
                    let ra = ring_or_pole(b, i);
                    let (e0i, e1i) = (
                        e0[i].expect("curved sweep has edges"),
                        e1[i].expect("curved sweep has edges"),
                    );
                    b.add_loop(
                        face,
                        vec![
                            coedge(
                                e0i,
                                !s.forward,
                                affine(Vec2::new(0.0, *vo), Vec2::new(0.0, *dv)),
                            ),
                            coedge(
                                rb,
                                false,
                                affine(Vec2::new(0.0, v_at(tb)), Vec2::new(1.0, 0.0)),
                            ),
                            coedge(
                                e1i,
                                s.forward,
                                affine(Vec2::new(angle, *vo), Vec2::new(0.0, *dv)),
                            ),
                            coedge(
                                ra,
                                true,
                                affine(Vec2::new(0.0, v_at(ta)), Vec2::new(1.0, 0.0)),
                            ),
                        ],
                    );
                    loop_faces.push(face);
                    seg_face[i] = Some(face);
                }
                Sweep::Plane { surface, frame: pf } => {
                    let natural = pf.z;
                    let face = b.add_face(
                        surface.clone(),
                        natural.dot(outward) < 0.0,
                        FaceName::all(feature, name),
                    );
                    let ring_coedge = |idx: usize, reversed: bool| {
                        rings[idx].map(|r| {
                            let p = if reversed {
                                turn.point(pts[idx])
                            } else {
                                pts[idx]
                            };
                            coedge(
                                r,
                                reversed,
                                PCurve::Projected {
                                    seed: plane_uv(pf, p),
                                },
                            )
                        })
                    };
                    if full {
                        let mut loops: Vec<(f64, CoedgeSpec)> = Vec::new();
                        for (idx, rev) in [(j, false), (i, true)] {
                            if let Some(c) = ring_coedge(idx, rev) {
                                loops.push((axis.radius(pts[idx]), c));
                            }
                        }
                        loops.sort_by(|x, y| y.0.total_cmp(&x.0));
                        for (_, c) in loops {
                            b.add_loop(face, vec![c]);
                        }
                    } else {
                        let c1 = s.curve.transformed(&turn);
                        let mut l = vec![coedge(
                            e0[i].expect("partial sweep has edges"),
                            !s.forward,
                            plane_pcurve(pf, &s.curve, s.curve.eval(ta)),
                        )];
                        l.extend(ring_coedge(j, false));
                        l.push(coedge(
                            e1[i].expect("partial sweep has edges"),
                            s.forward,
                            plane_pcurve(pf, &c1, c1.eval(tb)),
                        ));
                        l.extend(ring_coedge(i, true));
                        b.add_loop(face, l);
                    }
                    loop_faces.push(face);
                    seg_face[i] = Some(face);
                }
            }
        }
        // The coedges of each face on the ring at its end, run with the turn, and at its start.
        let sides = (0..k)
            .map(|i| {
                seg_face[i].map(|f| {
                    let on = |ring: Option<EdgeId>, reversed: bool| {
                        let ring = ring?;
                        b.face(f).loops.iter().find_map(|&lp| {
                            b.lp(lp).coedges.iter().copied().find(|&c| {
                                b.coedge(c).edge == ring && b.coedge(c).reversed == reversed
                            })
                        })
                    };
                    (f, on(rings[i], true), on(rings[(i + 1) % corners], false))
                })
            })
            .collect();
        Revolved {
            e0,
            e1,
            faces: loop_faces,
            sides,
        }
    }
}
