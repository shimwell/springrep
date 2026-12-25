//! How a body turns along its edges: convex, concave or smooth, and the places where the one goes
//! over into another, at which such an edge is split so that each part is of one kind.
//!
//! The turn `φ` is the signed angle between the two faces' outward normals, more than zero where
//! the body is convex. Along the edge it changes at the difference of the two faces' geodesic
//! torsions (do Carmo, "Differential Geometry of Curves and Surfaces", 1976, section 4.4), and a
//! face's geodesic torsion is no more than its greatest normal curvature `κ`. So over a stretch of
//! length `l` about a place, `φ` stays within `(κ₁ + κ₂)·l/2` of what it is there: a stretch whose
//! turn is more than that is of one kind, and one that is not is halved until it is no longer than
//! `tol::LINEAR`. What is left over holds the zeros, each solved for.

use super::{
    bend::{self, Bend},
    walk::{READS, unsupported},
};
use crate::{
    Result,
    boolean::face_domain,
    geom::{Curve, FirstForm, Surface},
    hash::HashMap,
    math::{Vec2, Vec3},
    sweep::solid::trim::brent,
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};
use std::sync::Arc;

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind {
    Convex,
    Concave,
    Smooth,
    /// The turn is nothing at some place of it.
    Near,
}

/// An edge between two faces, their surfaces and the ways out of them.
struct Hinge<'a> {
    curve: &'a Curve,
    /// The sense the first face's loop runs along it.
    dir: f64,
    faces: [(&'a Surface, f64, &'a Option<Arc<Bend>>); 2],
}

impl Hinge<'_> {
    /// The turn `φ` at `t`.
    fn turn(&self, t: f64) -> f64 {
        let (c, d) = self.curve.d1(t);
        let n = |(s, out, _): (&Surface, f64, &Option<Arc<Bend>>)| {
            let uv = s.project(c);
            s.normal(uv.x, uv.y) * out
        };
        let (a, b) = (n(self.faces[0]), n(self.faces[1]));
        // Into the first face from the edge: behind the second where the body is convex.
        -(b.dot(a.cross(d * self.dir)) / d.norm()).atan2(a.dot(b))
    }

    /// Whether the faces are tangent from `a` to `b`, wherever the kernel tells two places on two
    /// surfaces apart: whether the turn is nowhere more than `tol::TANGENT`.
    ///
    /// The carve lets such an edge sweep no sheet, and takes the one face's grazing curve on it for the
    /// other's too. With a turn of `θ`, the two rates there differ by no more than `θ|v|`, `v` the
    /// edge's velocity through the body. So between the instants the two are zero at neither is more than
    /// that, and over a way `w` of the edge in between it rises over either face's sheet by no more than
    /// `θw`: within `tol::LINEAR` where the strip `w` wide that the edge would have swept is no wider than
    /// `tol::RESOLVED`, which is how `tol::TANGENT` is derived. On a path that bends away from the face
    /// at the radius `ρ`, `w` is `θρ`: the strip is told from the sheets beside it only where `ρ` is
    /// over 100 m.
    fn smooth(&self, a: f64, b: f64, speed: f64) -> bool {
        let (n, at) = apart(a, b, speed);
        (0..=n).all(|i| self.turn(at(i)).abs() <= tol::TANGENT)
    }

    /// The kinds of the stretch from `a` to `b`, between two knots of the curve, in order; `None`
    /// where the turn has no bound.
    fn kinds(&self, a: f64, b: f64, speed: f64) -> Result<Option<Vec<(f64, f64, Kind)>>> {
        if self.smooth(a, b, speed) {
            return Ok(Some(vec![(a, b, Kind::Smooth)]));
        }
        let mut out: Vec<(f64, f64, Kind)> = Vec::new();
        let mut left = vec![(a, b)];
        for read in 0.. {
            let Some((a, b)) = left.pop() else { break };
            if read == READS {
                return Err(unsupported(
                    "an edge that is smooth over a part of it between two of its curve's knots",
                ));
            }
            let m = 0.5 * (a + b);
            let r = 0.5 * speed * (b - a);
            let c = self.curve.eval(m);
            let rate: f64 = (self.faces.iter())
                .map(|(s, _, k)| bend::greatest(s, k, c, r))
                .sum();
            let turn = self.turn(m);
            let kind = if turn.abs() > rate * r {
                if turn > 0.0 {
                    Kind::Convex
                } else {
                    Kind::Concave
                }
            } else if 2.0 * r > tol::LINEAR && a < m && m < b {
                left.extend([(m, b), (a, m)]);
                continue;
            } else if rate.is_finite() {
                Kind::Near
            } else {
                return Ok(None);
            };
            match out.last_mut() {
                Some(last) if last.2 == kind => last.1 = b,
                _ => out.push((a, b, kind)),
            }
        }
        Ok(Some(out))
    }

    /// Where the edge crosses a line of a face's own knots, over which the face's bend may jump and
    /// its turn along the edge set in: the places between which a crossing is sought lie no farther
    /// apart than the kernel tells two surfaces apart over. One missed leaves an edge that is
    /// refused, not one misread.
    fn crossings(&self, t0: f64, t1: f64, speed: f64) -> Vec<f64> {
        let mut out = Vec::new();
        let (n, at) = apart(t0, t1, speed);
        for (s, _, _) in self.faces {
            let (ku, kv) = match s {
                Surface::Nurbs(n) => n.knots(),
                Surface::Extrusion(e) => match &e.curve {
                    Curve::BSpline(c) => (c.knots(), &[][..]),
                    Curve::Nurbs(c) => (c.knots(), &[][..]),
                    _ => continue,
                },
                _ => continue,
            };
            let uv = |t: f64| s.project(self.curve.eval(t));
            let places: Vec<_> = (0..=n).map(|i| (at(i), uv(at(i)))).collect();
            for (knots, along_u) in [(ku, true), (kv, false)] {
                let part = |uv: Vec2| if along_u { uv.x } else { uv.y };
                let mut inner = knots.to_vec();
                inner.dedup();
                for &k in inner.iter().skip(1).rev().skip(1) {
                    for w in places.windows(2) {
                        let (fa, fb) = (part(w[0].1) - k, part(w[1].1) - k);
                        if fa == 0.0 {
                            out.push(w[0].0);
                        } else if fa * fb < 0.0 {
                            let mut f = |t: f64| part(uv(t)) - k;
                            out.push(brent::root(&mut f, (w[0].0, fa), (w[1].0, fb), 0.0));
                        }
                    }
                }
            }
        }
        out
    }

    /// Where the edge is to be split over its range.
    fn cuts(&self, (t0, t1): (f64, f64)) -> Result<Vec<f64>> {
        let Some(speed) = top_speed(self.curve) else {
            return Ok(Vec::new());
        };
        let mut knots = vec![t0];
        knots.extend(self.curve.breakpoints(t0, t1));
        knots.extend(self.crossings(t0, t1, speed));
        knots.push(t1);
        knots.sort_by(f64::total_cmp);
        // Two nearer each other than `tol::LINEAR` are one.
        knots.dedup_by(|b, a| speed * (*b - *a) <= tol::LINEAR);
        *knots.last_mut().unwrap() = t1;
        let mut runs: Vec<(f64, f64, Kind)> = Vec::new();
        for w in knots.windows(2) {
            let Some(own) = self.kinds(w[0], w[1], speed)? else {
                return Ok(Vec::new());
            };
            for run in own {
                match runs.last_mut() {
                    Some(last) if last.2 == run.2 => last.1 = run.1,
                    _ => runs.push(run),
                }
            }
        }
        let mut cuts = Vec::new();
        for k in 1..runs.len() {
            let (a, b, kind) = runs[k];
            let before = runs[k - 1].2;
            if kind != Kind::Near {
                if before != Kind::Near {
                    cuts.push(a);
                }
                continue;
            }
            let Some(&(_, _, after)) = runs.get(k + 1) else {
                continue;
            };
            let (fa, fb) = (self.turn(a), self.turn(b));
            cuts.push(match (before, after) {
                (Kind::Smooth, _) => a,
                (_, Kind::Smooth) => b,
                _ if fa * fb < 0.0 => brent::root(&mut |t| self.turn(t), (a, fa), (b, fb), 0.0),
                _ => 0.5 * (a + b),
            });
        }
        // Not so near the edge's own ends that the part between is none.
        let far = |t: f64, e: f64| self.curve.eval(t).dist(self.curve.eval(e)) > tol::LINEAR;
        cuts.retain(|&t| t > t0 && t < t1 && far(t, t0) && far(t, t1));
        Ok(cuts)
    }
}

/// No less than the curve's speed over its parameter anywhere, where a bound is known: a spline's
/// from its derivative's control values, `|c′| ≤ (|w|·|X′| + |X|·|w′|)/w²` for `c = X/w`.
fn top_speed(c: &Curve) -> Option<f64> {
    let spline = |p: usize, knots: &[f64], h: Vec<[f64; 4]>| -> Option<f64> {
        let o = (h.iter()).fold(Vec3::ZERO, |a, x| a + Vec3::new(x[0], x[1], x[2]) / x[3])
            / h.len() as f64;
        let x = |k: usize| Vec3::new(h[k][0], h[k][1], h[k][2]) - o * h[k][3];
        let (mut dx, mut dw) = (0.0f64, 0.0f64);
        for k in 0..h.len() - 1 {
            let span = knots[k + p + 1] - knots[k + 1];
            if span > 0.0 {
                dx = dx.max((x(k + 1) - x(k)).norm() * p as f64 / span);
                dw = dw.max((h[k + 1][3] - h[k][3]).abs() * p as f64 / span);
            }
        }
        let far = (0..h.len()).map(|k| x(k).norm()).fold(0.0, f64::max);
        let (lo, hi) = (h.iter()).fold((f64::INFINITY, 0.0f64), |a, x| {
            (a.0.min(x[3]), a.1.max(x[3]))
        });
        (lo > 0.0).then(|| (hi * dx + far * dw) / (lo * lo))
    };
    match c {
        Curve::Line(l) => Some(l.dir.norm()),
        Curve::Circle(c) => Some(c.radius),
        Curve::Ellipse(e) => Some(e.major.max(e.minor)),
        Curve::BSpline(_) | Curve::Intersection(_) => {
            let b = c.spline()?;
            spline(
                b.degree(),
                b.knots(),
                (b.control_points().iter())
                    .map(|p| [p.x, p.y, p.z, 1.0])
                    .collect(),
            )
        }
        Curve::Nurbs(n) => spline(n.degree(), n.knots(), n.homogeneous()),
    }
}

/// Whether `faces`, each a surface and the way out over it, are tangent all along `curve` between `t0` and
/// `t1` ([`Hinge::smooth`]); not known, and so not, of a curve whose speed has no bound.
pub(super) fn tangent(curve: &Curve, (t0, t1): (f64, f64), faces: [(&Surface, f64); 2]) -> bool {
    let faces = faces.map(|(s, out)| (s, out, &None));
    let hinge = Hinge {
        curve,
        // Which way its loop runs tells convex from concave alone.
        dir: 1.0,
        faces,
    };
    top_speed(curve).is_some_and(|speed| hinge.smooth(t0, t1, speed))
}

/// Where `curve` turns a corner between `t0` and `t1`, by more than the tolerance two directions along
/// surfaces are told apart by, each with the mean of its two ways there: at a knot repeated as often as
/// its degree, where the control points either side of the one it passes through give them (Piegl and
/// Tiller, "The NURBS Book", 2nd ed., 1997, section 3.2), and at both ends where it is `closed`. `None`
/// where one of them has no way, or turns right back, or where the curve's own ends meet within the
/// stretch at a corner.
pub(super) fn corners(
    curve: &Curve,
    (t0, t1): (f64, f64),
    closed: bool,
) -> Option<Vec<(f64, Vec3)>> {
    let mean = |a: Vec3, b: Vec3| (a.unit()? + b.unit()?).unit();
    let turns = |a: Vec3, b: Vec3| a.dot(b) <= 0.0 || a.cross(b).norm() > tol::TANGENT * a.dot(b);
    // A closed curve's stretch may run on past its own ends.
    let within = |t: f64| {
        let by = curve.period().map_or([0.0; 3], |p| [0.0, -p, p]);
        by.map(|by| t + by).into_iter().find(|&t| t0 < t && t < t1)
    };
    if let Curve::Nurbs(n) = curve
        && within(n.domain().0).is_some()
        && n.closes_at_a_corner()
    {
        return None;
    }
    let mut out = Vec::new();
    if closed {
        let (a, b) = (curve.d1(t0).1, curve.d1(t1).1);
        if turns(a, b) {
            let way = mean(a, b)?;
            out.extend([(t0, way), (t1, way)]);
        }
    }
    let (p, knots, points) = match (curve, curve.spline()) {
        (Curve::Nurbs(n), _) => (n.degree(), n.knots(), n.control_points()),
        (_, Some(b)) => (b.degree(), b.knots(), b.control_points()),
        _ => return Some(out),
    };
    for k in 1..points.len().saturating_sub(1) {
        // The run of `p` knots after the one numbered `k` has the curve pass through that point.
        let (true, Some(t)) = (knots[k + 1] == knots[k + p], within(knots[k + 1])) else {
            continue;
        };
        let (a, b) = (points[k] - points[k - 1], points[k + 1] - points[k]);
        if turns(a, b) {
            out.push((t, mean(a, b)?));
        }
    }
    Some(out)
}

/// Whether `body` is found not to be convex: concave at a knot of an edge, or halfway between two,
/// or bent inward at one of the points within a face its domain gives, by more than the tolerance
/// over the shortest stretch two surfaces are told apart over. A body that is concave at none of
/// them alone goes unfound.
pub(super) fn concave(body: &Brep) -> bool {
    let out = |f: FaceId| if body.face(f).reversed { -1.0 } else { 1.0 };
    let edge = |id: EdgeId| {
        let e = body.edge(id);
        let (Some(curve), [ca, cb]) = (&e.curve, body.edge_uses(id)) else {
            return false;
        };
        let side = |c: &CoedgeId| {
            let f = body.coedge_face(*c);
            (&body.face(f).surface, out(f), &None)
        };
        let hinge = Hinge {
            curve,
            dir: if body.coedge(*ca).reversed { -1.0 } else { 1.0 },
            faces: [side(ca), side(cb)],
        };
        let (a, b) = (e.range.0.min(e.range.1), e.range.0.max(e.range.1));
        let mut at = vec![a];
        at.extend(curve.breakpoints(a, b));
        at.push(b);
        at.windows(2)
            .flat_map(|w| [w[0], 0.5 * (w[0] + w[1]), w[1]])
            .any(|t| hinge.turn(t) < -tol::ANGULAR)
    };
    // The greater root of the two fundamental forms' pencil, more than zero toward the outside
    // (do Carmo, "Differential Geometry of Curves and Surfaces", 1976, section 3.3).
    let inward = |f: FaceId, uv: Vec2| {
        let s = &body.face(f).surface;
        let n = s.normal(uv.x, uv.y) * out(f);
        let (_, u, v) = s.d1(uv.x, uv.y);
        let first = FirstForm::of(u, v);
        let (l, m, k) = {
            let second = s.d2(uv.x, uv.y);
            (second.0.dot(n), second.1.dot(n), second.2.dot(n))
        };
        let area = first.det();
        let mean = 0.5 * (first.uu * k + first.vv * l - 2.0 * first.uv * m) / area;
        let gauss = (l * k - m * m) / area;
        mean + (mean * mean - gauss).max(0.0).sqrt() > 2.0 * tol::LINEAR / tol::RESOLVED.powi(2)
    };
    body.edge_ids().any(edge)
        || body.face_ids().any(|f| {
            !matches!(body.face(f).surface, Surface::Plane(_))
                && (face_domain(body, f).interior_points())
                    .into_iter()
                    .any(|uv| inward(f, uv))
        })
}

/// The parameters from `a` to `b` of a curve no faster than `speed` that part it evenly, two of them
/// no farther apart on it than the kernel tells two surfaces apart over: how many parts, and the
/// parameter each starts at. Two at the least, so that a stretch shorter than that is read at its middle
/// too, and not at its ends alone, where other edges meet it.
fn apart(a: f64, b: f64, speed: f64) -> (usize, impl Fn(usize) -> f64) {
    let parts = (speed * (b - a) / tol::RESOLVED).ceil().max(2.0) as usize;
    (parts, move |i| a + (b - a) * i as f64 / parts as f64)
}

/// `body` with each edge whose turn changes its kind split where it does; `None` where none is.
/// An edge whose turn has no bound, by its curve or by a face whose bend has none, is left whole.
pub(super) fn parted(body: &Brep) -> Result<Option<Brep>> {
    let mut bends: HashMap<FaceId, Option<Arc<Bend>>> = HashMap::default();
    let mut cuts: Vec<(EdgeId, Vec<f64>)> = Vec::new();
    for id in body.edge_ids() {
        let e = body.edge(id);
        let (Some(curve), [ca, cb]) = (&e.curve, body.edge_uses(id)) else {
            continue;
        };
        let face = |c: &CoedgeId| body.coedge_face(*c);
        let (fa, fb) = (face(ca), face(cb));
        if fa == fb {
            continue;
        }
        for f in [fa, fb] {
            bends.entry(f).or_insert_with(|| Bend::of_face(body, f));
        }
        let side = |f: FaceId| {
            let r = body.face(f);
            (&r.surface, if r.reversed { -1.0 } else { 1.0 }, &bends[&f])
        };
        let hinge = Hinge {
            curve,
            dir: if body.coedge(*ca).reversed { -1.0 } else { 1.0 },
            faces: [side(fa), side(fb)],
        };
        let range = (e.range.0.min(e.range.1), e.range.0.max(e.range.1));
        let own = hinge.cuts(range)?;
        if !own.is_empty() {
            cuts.push((id, own));
        }
    }
    if cuts.is_empty() {
        return Ok(None);
    }
    let mut out = body.clone();
    for (id, own) in cuts {
        // From the far end, so that the edge itself keeps the part the next cut is in.
        for t in own.into_iter().rev() {
            out.split_edge(id, t);
        }
    }
    Ok(Some(out))
}
