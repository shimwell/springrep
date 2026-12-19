//! Section blends on a ring edge, a circle between two faces turned about its axis: a plane
//! square to it, or a cylinder, cone, sphere or torus about it. Each face meets every plane
//! through the axis in the same line or circle, so the blend is its section turned about the axis,
//! and the tool that cuts it is that section's region turned once round.
//!
//! The section is drawn in the half plane through the axis at the edge's start, `x` the distance
//! from the axis and `y` the height along it, as [`crate::blend`]'s own rings are. A setback on a
//! face whose section is a circle is the chord from the edge, as a chamfer's is there; the
//! section's legs are the faces' tangents at its two contacts, and its apex where they meet.

use std::collections::BTreeSet;
use std::f64::consts::{PI, TAU};

use super::{Section, SectionTool, fit::Band, named};
use crate::{
    blend::{Path, Picked, Trace, chord_end, ring_frame, section},
    error::{Error, Result},
    math::{Point3, Vec2, Vec3},
    profile::{ProfileLoop, Segment},
    tol,
    topo::{Brep, EdgeId},
};

/// `N(t) = |X(t) − c·W(t)|² − r²·W(t)²` for the rational quadratic `ctrl`, `weights`, `X` and `W`
/// its numerator and denominator: its sign says on which side of the circle about `c` of radius
/// `r` the arc is at `t`. Its coefficients in powers of `t`, lowest first.
fn circle_quartic(ctrl: &[Vec2], weights: &[f64], c: Vec2, r: f64) -> [f64; 5] {
    // Bernstein to powers: B0 = 1 − 2t + t², B1 = 2t − 2t², B2 = t².
    let pw = |v: [f64; 3]| [v[0], 2.0 * (v[1] - v[0]), v[0] - 2.0 * v[1] + v[2]];
    let w = pw([weights[0], weights[1], weights[2]]);
    let coord = |f: &dyn Fn(Vec2) -> f64| {
        pw([
            weights[0] * f(ctrl[0] - c),
            weights[1] * f(ctrl[1] - c),
            weights[2] * f(ctrl[2] - c),
        ])
    };
    let (x, y) = (coord(&|v| v.x), coord(&|v| v.y));
    let mul = |a: [f64; 3], b: [f64; 3]| {
        let mut out = [0.0; 5];
        for i in 0..3 {
            for j in 0..3 {
                out[i + j] += a[i] * b[j];
            }
        }
        out
    };
    let (xx, yy, ww) = (mul(x, x), mul(y, y), mul(w, w));
    std::array::from_fn(|i| xx[i] + yy[i] - r * r * ww[i])
}

/// Whether the conic `seg`, which touches the circle about `c` of radius `r` at its start, lies
/// strictly on the side `side` of it (−1 inside, +1 outside) everywhere past its start: `N(t)/t²`,
/// a quadratic, keeps that sign on [0, 1].
fn conic_clear_of(ctrl: &[Vec2], weights: &[f64], c: Vec2, r: f64, side: f64) -> bool {
    let n = circle_quartic(ctrl, weights, c, r);
    let q = |t: f64| side * (n[2] + n[3] * t + n[4] * t * t);
    let scale = r * r * weights.iter().fold(0.0f64, |m, w| m.max(w * w));
    let margin = 1e-12 * scale;
    let mut at = vec![0.0, 1.0];
    if n[4] != 0.0 {
        let v = -n[3] / (2.0 * n[4]);
        if v > 0.0 && v < 1.0 {
            at.push(v);
        }
    }
    at.into_iter().all(|t| q(t) > margin)
}

/// A quintic with each end tangent to its trace and sharing its curvature.
/// With first control step h the normal component of the second difference
/// is 5/4 times |h|² times the curvature vector (B' = 5h, B'' = 20Δ²).
fn curved_g2(t: [Vec2; 2], apex: Vec2, traces: &[Trace; 2], center: f64) -> Result<Segment> {
    let controls = |fraction: f64| {
        let end = |k: usize| {
            let h = (apex - t[k]) * fraction;
            let bend = match traces[k] {
                Trace::Line => Vec2::ZERO,
                Trace::Circle { centre, radius } => {
                    (centre - t[k]) * (1.25 * h.dot(h) / (radius * radius))
                }
            };
            [t[k], t[k] + h, t[k] + h * 2. + bend]
        };
        let [a, b, c] = end(1);
        let [f, e, d] = end(0);
        [a, b, c, d, e, f]
    };
    // Evaluate the first and second difference polygons at one half.
    let residual = |s| {
        let p = controls(s);
        let [a, b, c, d, e] = std::array::from_fn(|i| p[i + 1] - p[i]);
        let v = (a + b * 4. + c * 6. + d * 4. + e) * (5. / 16.);
        let acc = (e - a + (d - b) * 2.) * (20. / 8.);
        v.norm().powi(3) - center * v.cross(acc).abs()
    };
    let (mut lo, mut hi) = (0., 0.5);
    if residual(hi) > 0. {
        return Err(Error::Unsupported(
            "a curved G2 section whose middle radius is out of reach".into(),
        ));
    }
    for _ in 0..54 {
        let m = (lo + hi) * 0.5;
        if residual(m) > 0. {
            lo = m;
        } else {
            hi = m;
        }
    }
    let ctrl = controls(hi);
    let chord = t[0] - t[1];
    if ctrl.windows(2).any(|w| (w[1] - w[0]).dot(chord) <= 0.)
        || ctrl[1..5]
            .iter()
            .any(|&p| chord.cross(p - t[1]) * chord.cross(apex - t[1]) <= 0.)
    {
        return Err(Error::Unsupported(
            "a curved G2 section that folds or crosses its chord".into(),
        ));
    }
    Ok(Segment::Bezier {
        ctrl: ctrl.to_vec(),
        weights: vec![1.; 6],
    })
}

/// Bernstein coefficients of |B-c|²-r², apart from positive divisors.
/// The first three vanish by second order contact at the start.
fn quintic_clear_of(ctrl: &[Vec2], c: Vec2, r: f64, side: f64) -> bool {
    let w = [1., 5., 10., 10., 5., 1.];
    (3usize..=10).all(|k| {
        let sum: f64 = (k.saturating_sub(5)..=5.min(k))
            .map(|i| {
                let j = k - i;
                w[i] * w[j] * ((ctrl[i] - c).dot(ctrl[j] - c) - r * r)
            })
            .sum();
        side * sum > 0.
    })
}

/// Points whose hull holds the section loop `segments`, in its half plane: a line's ends, an arc's
/// ends and the meeting of its end tangents, a conic's control points.
fn hull(segments: &[Segment]) -> Option<Vec<Vec2>> {
    let mut out = Vec::new();
    for g in segments {
        match g {
            Segment::Line { a, b } => out.extend([*a, *b]),
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } if sweep.abs() < PI - 1e-6 => {
                let at = |a: f64| *center + Vec2::new(a.cos(), a.sin()) * *radius;
                let mid = start + 0.5 * sweep;
                out.extend([at(*start), at(start + sweep)]);
                out.push(
                    *center + Vec2::new(mid.cos(), mid.sin()) * (radius / (0.5 * sweep).cos()),
                );
            }
            Segment::Bezier { ctrl, weights } if weights.iter().all(|&w| w > 0.0) => {
                out.extend(ctrl.iter().copied());
            }
            _ => return None,
        }
    }
    Some(out)
}

/// The angles about `circle` a ring tool turns through, `(from, turn)`, for a run from angle `a`
/// on to angle `a + span` that ends on the planes `ends`, each a point and its normal toward the
/// run, neither through the axis: the run, and past each end on to where the whole section, of
/// hull `hull` in its half plane, lies outside that end's plane. Turned once round, a ring tool
/// cut back to the planes keeps any other stretch of its ring that runs between them, as a ring
/// about a hole's rim in a ball does on the ball's far side. `None` where no turn short of a
/// whole one clears both planes.
fn sector(
    circle: &crate::math::Frame,
    hull: &[Vec2],
    a: f64,
    span: f64,
    ends: [(Point3, Vec3); 2],
) -> Option<(f64, f64)> {
    let margin = tol::LINEAR;
    // How far past the end at angle `at`, the way `way` round, until every point of the section
    // lies outside the plane through `q` with normal `n`.
    let past = |at: f64, way: f64, (q, n): (Point3, Vec3)| -> Option<f64> {
        let (a1, a2, a3) = (n.dot(circle.x), n.dot(circle.y), n.dot(circle.z));
        let c = n.dot(circle.origin - q);
        let beta = a2.atan2(a1);
        let reach = a1.hypot(a2);
        // At angle φ the point (ρ, h) lies ρ·reach·cos(φ − β) + h·a3 + c from the plane.
        let gap = |phi: f64, h: Vec2| h.x * reach * (phi - beta).cos() + h.y * a3 + c;
        let mut most = 0.0f64;
        for &h in hull {
            if h.x * reach <= tol::LINEAR {
                if h.y * a3 + c > -margin {
                    return None;
                }
                continue;
            }
            let k = (-margin - h.y * a3 - c) / (h.x * reach);
            if k >= 1.0 {
                continue;
            }
            if k < -1.0 {
                return None;
            }
            // Outside where φ − β lies in [α, 2π − α].
            let alpha = k.acos();
            let psi = (at - beta).rem_euclid(TAU);
            let delta = if psi >= alpha && psi <= TAU - alpha {
                0.0
            } else if way > 0.0 {
                if psi < alpha {
                    alpha - psi
                } else {
                    TAU - psi + alpha
                }
            } else if psi > TAU - alpha {
                psi - (TAU - alpha)
            } else {
                psi + alpha
            };
            most = most.max(delta);
        }
        // A point can pass outside and come back in before another passes outside: all must be
        // outside where the turn ends.
        let end = at + way * most;
        hull.iter()
            .all(|&h| gap(end, h) <= -0.5 * margin)
            .then_some(most)
    };
    let before = past(a, -1.0, ends[0])?;
    let after = past(a + span, 1.0, ends[1])?;
    let turn = span + before + after;
    (turn < TAU - tol::ANGULAR).then_some((a - before, turn))
}

/// The tool [`super::section_tool`] cuts at the ring edge `e`: setbacks `back(α)` along each face,
/// `α` the angle between the faces at the edge, the section `blend(a, apex, b)` between them.
pub(super) fn tool(
    s: &Brep,
    e: EdgeId,
    ends: Option<&[(Point3, Vec3)]>,
    back: super::Setbacks,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<SectionTool> {
    let coedges: Vec<_> = s.coedge_ids().filter(|&c| s.coedge(c).edge == e).collect();
    let [c0, c1] = coedges[..] else {
        return Err(Error::InvalidInput(
            "a blended edge lies between two faces".into(),
        ));
    };
    let faces = [s.coedge_face(c0), s.coedge_face(c1)];
    let pk = Picked {
        edge: e,
        pairs: BTreeSet::new(),
        faces,
        coedges: [c0, c1],
    };
    let sec = section(s, &pk)?;
    let convex = sec.convex;
    let Path::Ring { circle, t0, .. } = sec.path else {
        return Err(Error::Unsupported(
            "a section blend on an edge that is not straight".into(),
        ));
    };
    let (o, axis) = (circle.origin, circle.z);
    let p = sec.p;
    let alpha = sec.m[0].dot(sec.m[1]).clamp(-1.0, 1.0).acos();
    let curved = sec
        .trace
        .iter()
        .any(|tr| matches!(tr, Trace::Circle { .. }));
    let d = match back {
        super::Setbacks::G2 { offset, .. } if curved => {
            crate::blend::outline(&sec, crate::blend::Kind::Fillet { radius: offset })?
                .reach
                .map(|(_, d)| d)
        }
        _ => back.distances(alpha, faces),
    };
    if !(d[0] > tol::LINEAR && d[1] > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a section blend's setbacks must be positive".into(),
        ));
    }
    // Each contact, the face's outward normal and its direction on from the edge there.
    let mut t = [Vec2::ZERO; 2];
    let mut nt = [Vec2::ZERO; 2];
    let mut ut = [Vec2::ZERO; 2];
    let mut bands = [Band::Linear {
        o,
        dir: axis,
        len: 0.0,
    }; 2];
    for k in 0..2 {
        match sec.trace[k] {
            Trace::Line => {
                t[k] = p + sec.m[k] * d[k];
                nt[k] = sec.n[k];
                ut[k] = sec.m[k];
                // Along the axis where the face climbs it, out from it where it is flat.
                bands[k] = if sec.m[k].y.abs() > 1e-9 {
                    Band::Linear {
                        o: o + axis * p.y,
                        dir: axis * (1.0 / sec.m[k].y),
                        len: d[k],
                    }
                } else {
                    Band::Radial {
                        o,
                        axis,
                        r0: p.x,
                        sign: sec.m[k].x.signum(),
                        len: d[k],
                    }
                };
            }
            Trace::Circle { centre, radius } => {
                t[k] = chord_end(centre, radius, p, sec.m[k], d[k])?;
                let away = if sec.n[k].dot(p - centre) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                nt[k] = (t[k] - centre) * (away / radius);
                let turn = (p - centre).cross(sec.m[k]).signum();
                ut[k] = (t[k] - centre).perp() * (turn / radius);
                bands[k] = if centre.x.abs() <= tol::LINEAR {
                    // A sphere: its section's turn rises with height, so the band is a span of
                    // heights.
                    let rise = t[k].y - p.y;
                    if rise.abs() <= tol::LINEAR {
                        return Err(Error::InvalidInput(
                            "a section blend's setback runs past its face".into(),
                        ));
                    }
                    Band::Linear {
                        o: o + axis * p.y,
                        dir: axis * (d[k] / rise),
                        len: d[k],
                    }
                } else {
                    let (f, g) = (p - centre, t[k] - centre);
                    Band::Turn {
                        o,
                        axis,
                        centre,
                        from: p,
                        sign: turn,
                        len: turn * f.cross(g).atan2(f.dot(g)),
                    }
                };
            }
        }
    }
    // The legs: each face's tangent at its contact, back to where they meet.
    let apex = if curved {
        let cr = ut[0].cross(ut[1]);
        let r = t[0] - t[1];
        let (sa, sb) = (r.cross(ut[1]) / cr, -ut[0].cross(r) / cr);
        if !(cr.abs() > 1e-9 && sa > tol::LINEAR && sb > tol::LINEAR) {
            return Err(Error::InvalidInput(
                "a section blend whose section would fold".into(),
            ));
        }
        t[0] - ut[0] * sa
    } else {
        p
    };
    let section_seg = match back {
        super::Setbacks::G2 { center, .. } if curved => curved_g2(t, apex, &sec.trace, center)?,
        _ => blend(t[1], apex, t[0]),
    };
    if curved {
        // The section must keep to the material side of each curved face past its contact at a
        // convex edge, and to the air's at a concave one.
        let Segment::Bezier { ctrl, weights } = &section_seg else {
            return Err(Error::Unsupported(
                "a section other than a conic against a face curved in its section".into(),
            ));
        };
        let quintic = matches!(back, super::Setbacks::G2 { .. });
        if !quintic && ctrl.len() != 3 {
            return Err(Error::Unsupported(
                "a section other than a conic against a face curved in its section".into(),
            ));
        }
        for k in 0..2 {
            if let Trace::Circle { centre, radius } = sec.trace[k] {
                let away = nt[k].dot(t[k] - centre).signum();
                // From face k's contact: the section runs from face 1's to face 0's.
                let (c, w): (Vec<Vec2>, Vec<f64>) = if k == 1 {
                    (ctrl.clone(), weights.clone())
                } else {
                    (
                        ctrl.iter().rev().copied().collect(),
                        weights.iter().rev().copied().collect(),
                    )
                };
                let side = if convex { -away } else { away };
                let clear = if quintic {
                    quintic_clear_of(&c, centre, radius, side)
                } else {
                    conic_clear_of(&c, &w, centre, radius, side)
                };
                if !clear {
                    return Err(Error::InvalidInput(
                        "a section blend whose section leaves a face it is set back on".into(),
                    ));
                }
            }
        }
    }
    // Face k's section from `from` to `to`, both on it.
    let along = |k: usize, from: Vec2, to: Vec2| -> Segment {
        match sec.trace[k] {
            Trace::Line => Segment::Line { a: from, b: to },
            Trace::Circle { centre, radius } => {
                let start = (from - centre).y.atan2((from - centre).x);
                let end = (to - centre).y.atan2((to - centre).x);
                let sweep = (end - start + PI).rem_euclid(TAU) - PI;
                Segment::Arc {
                    center: centre,
                    radius,
                    start,
                    sweep,
                }
            }
        }
    };
    // The tool is the region the blend takes from a convex edge or adds to a concave one, and no
    // more: the section and the faces back to the edge. Anything reaching further, past a convex
    // edge's faces into the air, would take whatever else of the solid lies there.
    let segments = [t[0], t[1], p, apex]
        .iter()
        .all(|q| q.x > tol::LINEAR)
        .then(|| vec![section_seg.clone(), along(0, t[0], p), along(1, p, t[1])]);
    let Some(mut segments) = segments else {
        return Err(Error::InvalidInput(
            "a section blend that reaches its ring's axis".into(),
        ));
    };
    // Counter-clockwise by the shoelace over each segment's start and middle.
    let ring: Vec<Vec2> = segments
        .iter()
        .flat_map(|g| [g.start(), g.at(0.5)])
        .collect();
    let twice: f64 = (0..ring.len())
        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
        .sum();
    if twice < 0.0 {
        for g in &mut segments {
            g.reverse();
        }
        segments.reverse();
    }
    let lp = ProfileLoop {
        segments: segments
            .into_iter()
            .enumerate()
            .map(|(i, g)| named(g, &format!("s{i}")))
            .collect(),
    };
    // An arc of the ring ends on the faces at the ends of its run. Where both lie in planes
    // through the axis the tool is turned through the run's own angle, its ends on them; otherwise
    // it is turned once round and cut back to their planes, which must then each hold the whole
    // run on its inner side.
    let run = super::ends::run_of(s, e, faces);
    let ends = match ends {
        Some(given) => given.to_vec(),
        None => super::ends::ends_of(s, &run, faces, &|_| true)?,
    };
    let radial = ends
        .iter()
        .all(|&(q, n)| n.dot(axis).abs() <= tol::ANGULAR && (q - o).dot(n).abs() <= tol::LINEAR);
    let (mut from, mut turn) = (t0, TAU);
    let angle = |q: Point3| {
        let l = circle.to_local(q);
        l.y.atan2(l.x)
    };
    if radial && ends.len() == 2 {
        let sweep = (angle(ends[1].0) - angle(ends[0].0)).rem_euclid(TAU);
        if sweep > tol::ANGULAR {
            (from, turn) = (angle(ends[0].0), sweep);
        }
    } else if ends.len() == 2 {
        // The run lies on the turn from one end to the other that passes the edge's middle.
        let edge = s.edge(e);
        let middle = edge
            .curve
            .as_ref()
            .map(|c| angle(c.eval(0.5 * (edge.range.0 + edge.range.1))));
        let (a, b) = (angle(ends[0].0), angle(ends[1].0));
        let ordered = middle.map(|m| {
            if (m - a).rem_euclid(TAU) < (b - a).rem_euclid(TAU) {
                [ends[0], ends[1]]
            } else {
                [ends[1], ends[0]]
            }
        });
        let shape = hull(
            &lp.segments
                .iter()
                .map(|g| g.segment.clone())
                .collect::<Vec<_>>(),
        );
        if let (Some(ends), Some(shape)) = (ordered, shape) {
            let (a, b) = (angle(ends[0].0), angle(ends[1].0));
            if let Some(sector) = sector(&circle, &shape, a, (b - a).rem_euclid(TAU), ends) {
                (from, turn) = sector;
            }
        }
    }
    if !radial {
        for &y in &run.edges {
            let x = s.edge(y);
            let curve = x.curve.as_ref().expect("a ring edge's circle");
            let (a, b) = (x.range.0.min(x.range.1), x.range.0.max(x.range.1));
            for &(q, n) in &ends {
                let mut ts = vec![a, b];
                ts.extend(curve.extremes(n, a, b));
                if ts
                    .iter()
                    .any(|&t| (curve.eval(t) - q).dot(n) < -tol::LINEAR)
                {
                    return Err(Error::Unsupported(
                        "a section blend on an arc that crosses the plane of a face it ends on"
                            .into(),
                    ));
                }
            }
        }
    }
    let frame = ring_frame(&circle, from);
    Ok(SectionTool {
        edge: e,
        sec: Section {
            frame,
            len: 0.0,
            ring: true,
            turn,
        },
        lp,
        held: Vec::new(),
        sliver: [p, t[0], t[1]],
        faces,
        bands,
        run,
        ends,
        clip: !radial,
        convex,
    })
}
