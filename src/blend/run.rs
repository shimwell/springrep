//! An end whose contact curve runs on past a short edge at its vertex: the strip a blend takes off
//! a face reaches beyond the next edge of that face's loop, onto the faces past it. Walking the
//! face's loop from the vertex finds the edge the contact curve finally crosses; every edge before
//! it lies wholly inside the strip and goes with the blend, and so does each vertex where two of
//! them meet. The faces across the walked edges bound the blend's end, so the piece is trimmed by
//! each of their surfaces as it is by the face at its vertex. The walk stops at an edge that rises
//! off the end face, away from the piece, which ends beneath it, or that sinks behind it, away
//! from a piece in front of it, which ends on it; and, for a concave piece, at a convex edge its
//! strip runs over.

use std::collections::BTreeSet;

use super::{
    Clip, Outline, Picked, Section, Trace, about, faces_at, in_section, inward_point, leaving,
    outward,
};
use crate::{
    geom::Surface,
    math::{Frame, Point3, Vec3},
    profile::Profile,
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId, VertexId},
};

/// Why a blend too big for its faces is refused: it would take a whole face, leaving nothing for
/// it to be tangent to. That is the request's fault, where every other reason here is a blend this
/// kernel does not build yet.
pub(crate) const WHOLE_FACE: &str = "a blend that takes a whole face";

/// What a piece's end at a vertex takes off the body past its own edge.
#[derive(Clone, Debug, Default)]
pub(super) struct Beyond {
    /// Vertices past the edge's end that the blend takes away.
    pub gone: Vec<VertexId>,
    /// Edges that lie wholly inside the blend.
    pub dropped: Vec<EdgeId>,
    /// Surfaces of the faces past the end, other than the one at its vertex, that trim the piece.
    pub extra: Vec<Clip>,
    /// How far past the end the piece must run to reach `extra`, where its own wall ends only
    /// part of the strip; 0 elsewhere.
    pub run: f64,
    /// Whether the face past the short edge rises off the end face, away from the piece, or sinks
    /// behind it, away from a piece in front of it: the piece stops on the end face, and the vertex
    /// where they meet stays, so `gone` does not say what sewing would need.
    pub overhung: bool,
    /// Whether `overhung` is so because the face past the short edge sinks behind the end face:
    /// the piece ends on that face, open where it is clear of it.
    pub sunk: bool,
    /// Whether a contact curve ends on a vertex past the edge, which sewing cannot place.
    pub on_vertex: bool,
    /// What lies past the walls that end a pocket's fill turned on into them by `run`, cut from the
    /// piece: a prism on the frame's plane over the outline, as high as given.
    pub behind: Option<(Frame, Profile, f64)>,
}

impl Beyond {
    /// Whether the end takes nothing past its own edge.
    pub(super) fn takes_nothing(&self) -> bool {
        self.gone.is_empty()
            && self.dropped.is_empty()
            && self.extra.is_empty()
            && !self.overhung
            && !self.on_vertex
    }
}

/// Whether the edge from `near` to `far` of `curve` leaves `v` onto the outer side of the end face
/// `end_face` there: the piece, which stops on the end face, never reaches it.
fn rises_off(
    body: &Brep,
    end_face: FaceId,
    v: VertexId,
    curve: &crate::geom::Curve,
    range: (f64, f64),
    samples: usize,
) -> bool {
    let n = outward(body, end_face, body.vertex(v).point);
    heads(body, v, n, curve, range, samples)
}

/// Whether the edge from `near` to `far` of `curve` leaves `v` onto the inner side of the end face
/// at `v`, a plane square to the edge of `pk` there, where the concave piece of `pk` lies on its
/// outer side: the piece, which stops on that plane, never reaches it.
fn sinks_behind(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    v: VertexId,
    curve: &crate::geom::Curve,
    range: (f64, f64),
    samples: usize,
) -> bool {
    let Some(f) = end_face(body, pk, v) else {
        return false;
    };
    let n = outward(body, f, body.vertex(v).point);
    !s.convex
        && matches!(body.face(f).surface, Surface::Plane(_))
        && leaving(body, pk.edge, v)
            .is_some_and(|d| d.dot(n) > 0.0 && d.cross(n).norm() <= tol::ANGULAR)
        && heads(body, v, -n, curve, range, samples)
}

/// Whether the edge from `near` to `far` of `curve` leaves `v` toward `n`: its points lie on that
/// side of the plane through `v` square to `n`, some of them clear of it.
fn heads(
    body: &Brep,
    v: VertexId,
    n: Vec3,
    curve: &crate::geom::Curve,
    (near, far): (f64, f64),
    samples: usize,
) -> bool {
    let at = body.vertex(v).point;
    let off: Vec<f64> = (1..=samples)
        .map(|i| (curve.eval(near + (far - near) * i as f64 / samples as f64) - at).dot(n))
        .collect();
    off.iter().all(|&x| x >= -tol::LINEAR) && off.iter().any(|&x| x > tol::LINEAR)
}

/// Whether the face of the loop holding coedges `a` and `b`, which meet at a vertex, goes on past
/// that vertex straight along `a`'s edge: whether the edge's direction there, away from `a`, lies
/// within the angle the face takes between the two. A strip that covers `a` wholly lies on the
/// face past the vertex only where it does; where the face turns away there, as a hole's wall
/// does at its floor, the strip runs off it.
fn runs_on(body: &Brep, a: CoedgeId, b: CoedgeId) -> bool {
    let (first, second) = if body.coedge_end(a) == body.coedge_start(b) {
        (a, b)
    } else {
        (b, a)
    };
    let w = body.coedge_end(first);
    let at = body.vertex(w).point;
    // A coedge's direction along its loop at its start or its end.
    let heading = |c: CoedgeId, at_end: bool| -> Option<Vec3> {
        let co = body.coedge(c);
        let edge = body.edge(co.edge);
        let curve = edge.curve.as_ref()?;
        let t = if at_end != co.reversed {
            edge.range.1
        } else {
            edge.range.0
        };
        let d = curve.d1(t).1;
        (if co.reversed { -d } else { d }).unit()
    };
    let (Some(back), Some(out)) = (heading(first, true).map(|d| -d), heading(second, false)) else {
        return true;
    };
    // Straight on past `w` along `a`'s edge, away from the end the strip comes from.
    let ahead = if first == a { -back } else { -out };
    let n = outward(body, body.coedge_face(a), at);
    let flat = |d: Vec3| (d - n * d.dot(n)).unit_or_zero();
    // The turn from `out` about the outward normal, counterclockwise: the face lies on the loop's
    // left, from `out` round to `back`.
    let turn = |d: Vec3| {
        let (o, d) = (flat(out), flat(d));
        let t = n.dot(o.cross(d)).atan2(o.dot(d));
        if t < 0.0 {
            t + std::f64::consts::TAU
        } else {
            t
        }
    };
    let sector = turn(back);
    let x = turn(ahead);
    x > tol::ANGULAR && x < sector - tol::ANGULAR
}

/// The one face at `v` other than `pk`'s own two.
fn end_face(body: &Brep, pk: &Picked, v: VertexId) -> Option<FaceId> {
    let others: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| !pk.faces.contains(f))
        .collect();
    match others.as_slice() {
        [f] => Some(*f),
        _ => None,
    }
}

/// How far the point `q` of face `k` lies past the contact curve on it, across the strip the blend
/// takes off that face: negative between the edge and the contact.
fn past_contact(s: &Section, o: &Outline, k: usize, q: Point3) -> f64 {
    let (q2, _) = in_section(s, q);
    let (dir, width) = o.reach[k];
    let t = s.p + dir * width;
    match s.trace[k] {
        Trace::Line => (q2 - t).dot(s.m[k]),
        Trace::Circle { centre, radius } => {
            let (a, b) = (t - centre, q2 - centre);
            let turn = a.cross(b).atan2(a.dot(b));
            let sense = if a.perp().dot(t - s.p) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            turn * radius * sense
        }
    }
}

/// The other coedge of `c`'s edge.
fn partner(body: &Brep, c: CoedgeId) -> Option<CoedgeId> {
    let e = body.coedge(c).edge;
    body.coedge_ids()
        .find(|&o| o != c && body.coedge(o).edge == e)
}

/// The face across the edge of coedge `c` from `c`'s own.
pub(super) fn across(body: &Brep, c: CoedgeId) -> Option<FaceId> {
    partner(body, c).map(|o| body.coedge_face(o))
}

/// Whether the edge of coedge `c` is convex: its faces' material meets at less than a half turn.
pub(super) fn convex(body: &Brep, c: CoedgeId) -> Option<bool> {
    bend(body, c, None)
}

/// Whether the edge of coedge `c` is convex, as [`convex`] reads it; given a blend's `size`, also
/// wherever its faces turn apart by more than the tolerance across a ball of that size: so the
/// rounds on its two faces, tangent to them, part by more than the tolerance there, and a corner
/// lies between them, where [`convex`] still takes the edge as smooth.
pub(super) fn bend(body: &Brep, c: CoedgeId, size: Option<f64>) -> Option<bool> {
    let o = partner(body, c)?;
    let edge = body.edge(body.coedge(c).edge);
    let curve = edge.curve.as_ref()?;
    let t = 0.5 * (edge.range.0 + edge.range.1);
    let (p, d) = curve.d1(t);
    let along = if body.coedge(c).reversed { -d } else { d };
    let (fa, fb) = (body.coedge_face(c), body.coedge_face(o));
    let m = outward(body, fa, p).cross(along);
    let bend = m.dot(outward(body, fb, p));
    let turned = bend.abs() > tol::TANGENT * m.norm()
        || size.is_some_and(|r| bend.abs() * r > tol::LINEAR * m.norm());
    turned.then_some(bend < 0.0)
}

/// Where along the edge `e` its two faces come flush and its convexity flips: the parameters
/// inside its range at which the bend across it, the one [`bend`] reads, changes sign, each
/// between two samples where it is clear of the tangent tolerance on both sides, found by
/// halving. The samples run evenly from end to end, the ends included, so a flip is found
/// wherever along the edge it lies; two flips between neighbouring samples are not, which bounds
/// how short a stretch of the other convexity it sees, a sixty-fourth of the edge. An edge between
/// faces tangent all along, or flush only at an end, has none.
pub(super) fn flips(body: &Brep, e: EdgeId) -> Vec<f64> {
    let &[c, o] = body.edge_uses(e) else {
        return Vec::new();
    };
    let edge = body.edge(e);
    let Some(curve) = edge.curve.as_ref() else {
        return Vec::new();
    };
    let (fa, fb) = (body.coedge_face(c), body.coedge_face(o));
    // The bend at `t`, as a fraction of the turn it could be: positive one way, negative the
    // other, and within the tangent tolerance of nothing where the faces lie flush.
    let bend = |t: f64| {
        let (p, d) = curve.d1(t);
        let along = if body.coedge(c).reversed { -d } else { d };
        let m = outward(body, fa, p).cross(along);
        m.dot(outward(body, fb, p)) / m.norm().max(1e-300)
    };
    let (t0, t1) = edge.range;
    let steps = 64;
    let at = |i: usize| t0 + (t1 - t0) * i as f64 / steps as f64;
    let mut out = Vec::new();
    let mut last: Option<(f64, f64)> = None;
    for i in 0..=steps {
        let t = at(i);
        let b = bend(t);
        if b.abs() <= tol::TANGENT {
            continue;
        }
        if let Some((tp, bp)) = last
            && bp.signum() != b.signum()
        {
            let (mut lo, mut hi) = (tp, t);
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if bend(mid).signum() == bp.signum() {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            out.push(0.5 * (lo + hi));
        }
        last = Some((t, b));
    }
    out
}

/// Whether the face `onto`, across the smooth edge `edge` from a face a blend's contact lies
/// on, curves the same way as the blend across that edge: toward the ball, as a convex face does
/// beyond a convex fillet. There the fillet does not roll over onto it but keeps its radius, as if
/// its own face ran on, and is trimmed against it along a crease, as two fillets of one convexity
/// are at a vertex. Where it curves the other way, or not at all, the ball rolls over onto it.
/// Judged at the edge's middle, by the face's normal curvature square to the edge there: the
/// second derivative by central differences of the exact normal, as [`crate::measure`] takes
/// curvature.
pub(super) fn bends_with(body: &Brep, onto: FaceId, edge: EdgeId, convex: bool) -> bool {
    let x = body.edge(edge);
    let Some(curve) = x.curve.as_ref() else {
        return false;
    };
    let (p, along) = curve.d1(0.5 * (x.range.0 + x.range.1));
    let face = body.face(onto);
    let s = &face.surface;
    let uv = crate::measure::face_params(body, onto, p);
    let (_, su, sv) = s.d1(uv.x, uv.y);
    let n = su.cross(sv);
    let Some(t) = along.unit() else {
        return false;
    };
    // The direction square to the edge in the face's tangent plane, in the face's parameters.
    let Some(d) = n.cross(t).unit() else {
        return false;
    };
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    if det.abs() <= f64::EPSILON * e * g {
        return false;
    }
    let (du, dv) = (
        (g * d.dot(su) - f * d.dot(sv)) / det,
        (e * d.dot(sv) - f * d.dot(su)) / det,
    );
    let h = 1e-5 / (su * du + sv * dv).norm().max(f64::MIN_POSITIVE);
    let normal = |k: f64| {
        let m = s.normal(uv.x + k * h * du, uv.y + k * h * dv);
        if face.reversed { -m } else { m }
    };
    // κ = dN/ds · d, positive where the face bends away from its outward normal (convex).
    let ds = (s.eval(uv.x + h * du, uv.y + h * dv) - s.eval(uv.x - h * du, uv.y - h * dv)).norm();
    let kappa = (normal(1.0) - normal(-1.0)).dot(d) / ds;
    let flat = 1e-9;
    if convex { kappa > flat } else { kappa < -flat }
}

/// Whether the edge of coedge `c` is tangent: its two faces meet along it without a bend, so the
/// one goes smoothly on into the other.
pub(super) fn tangent(body: &Brep, c: CoedgeId) -> bool {
    partner(body, c).is_some()
        && body.edge(body.coedge(c).edge).curve.is_some()
        && convex(body, c).is_none()
}

/// The edges of face `k`'s loop past `v` that the end at `v` answers for: each one the strip covers
/// wholly, then the first its contact curve crosses. Empty when the face turns away from the strip
/// at `v`.
pub(super) fn chain(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    o: &Outline,
    k: usize,
    v: VertexId,
) -> Vec<EdgeId> {
    const SAMPLES: usize = 32;
    let c0 = pk.coedges[k];
    let lp = body.lp(body.coedge(c0).lp);
    let n = lp.coedges.len();
    let Some(at) = lp.coedges.iter().position(|&c| c == c0) else {
        return Vec::new();
    };
    let forward = body.coedge_end(c0) == v;
    let end = end_face(body, pk, v);
    let mut out = Vec::new();
    for step in 1..n {
        let c = lp.coedges[if forward {
            (at + step) % n
        } else {
            (at + n - step) % n
        }];
        let e = body.coedge(c).edge;
        let edge = body.edge(e);
        let Some(curve) = edge.curve.as_ref() else {
            break;
        };
        let (near, far) = if forward == body.coedge(c).reversed {
            (edge.range.1, edge.range.0)
        } else {
            (edge.range.0, edge.range.1)
        };
        let f = |t: f64| past_contact(s, o, k, curve.eval(t));
        if step == 1 && turns_away(f, near, far, SAMPLES) {
            break;
        }
        if step > 1 && end.is_some_and(|g| rises_off(body, g, v, curve, (near, far), SAMPLES)) {
            break;
        }
        if step > 1 && sinks_behind(body, pk, s, v, curve, (near, far), SAMPLES) {
            break;
        }
        if step > 1 && smooth_past(body, c) {
            break;
        }
        out.push(e);
        let crosses = (0..=SAMPLES)
            .map(|i| f(near + (far - near) * i as f64 / SAMPLES as f64))
            .any(|x| x > tol::LINEAR);
        if crosses || f(far) >= -tol::LINEAR || spills_over(body, s, c, step) {
            break;
        }
    }
    out
}

/// Whether the edge after the vertex, `f` its points' distance past the contact from `near` to
/// `far`, keeps out of the strip: it ends no further into it than it starts, or never gets further
/// in at all, as an edge that bows out behind the picked one's line and comes back to it does.
fn turns_away(f: impl Fn(f64) -> f64, near: f64, far: f64, samples: usize) -> bool {
    let start = f(near);
    f(far) <= start
        || (1..=samples)
            .map(|i| f(near + (far - near) * i as f64 / samples as f64))
            .all(|x| x <= start + tol::LINEAR)
}

/// Whether the strip runs on past the edge of `c` as if its face ran on: a smooth edge whose
/// face beyond curves the same way as the blend ([`bends_with`]). The blend keeps its radius
/// there and meets that face along a crease, so the edge does not bound the strip.
pub(super) fn runs_past(body: &Brep, s: &Section, c: CoedgeId) -> bool {
    tangent(body, c)
        && across(body, c).is_some_and(|f| bends_with(body, f, body.coedge(c).edge, s.convex))
}

/// Whether a walk past an end, beyond the end's own short edge, stops short of the edge of `c`:
/// a smooth edge, whose face beyond is the section's, not the end's. Where that face curves the
/// same way as the blend, the blend runs on past the edge as if its own face did and meets that
/// face along a crease ([`runs_past`]); where it curves the other way or not at all, the ball
/// rolls over onto it. Either way the face beyond neither counts as taken nor trims the piece.
fn smooth_past(body: &Brep, c: CoedgeId) -> bool {
    tangent(body, c)
}

/// Whether a concave strip runs over the edge of `c`, `step` edges past the end, onto the face
/// across it: a convex edge past the end's own short edge bounds the body under the strip there,
/// and the face across it trims the blend ([`super::Spill`]) rather than the walk going on round.
fn spills_over(body: &Brep, s: &Section, c: CoedgeId, step: usize) -> bool {
    !s.convex && step > 1 && convex(body, c) == Some(true)
}

/// Whether the face across the edge of coedge `c` is the wall of a round hole: a cylinder with
/// the body outside it.
fn hole_rim(body: &Brep, c: CoedgeId) -> bool {
    let edge = body.edge(body.coedge(c).edge);
    let (Some(f), Some(curve)) = (across(body, c), edge.curve.as_ref()) else {
        return false;
    };
    let Surface::Cylinder(cy) = &body.face(f).surface else {
        return false;
    };
    let p = curve.eval(0.5 * (edge.range.0 + edge.range.1));
    let off = p - cy.frame.origin;
    let radial = off - cy.frame.z * off.dot(cy.frame.z);
    outward(body, f, p).dot(radial) < 0.0
}

/// What the convex piece of `pk` takes off past its end at `v`, where the face at `v` other than
/// its own two is `end_face`; empty when each contact curve meets the first edge of its face past
/// `v`. An error says why the end cannot be sewn.
pub(super) fn beyond(
    body: &Brep,
    picked: &[Picked],
    pk: &Picked,
    s: &Section,
    o: &Outline,
    v: VertexId,
) -> Result<Beyond, String> {
    const SAMPLES: usize = 32;
    let Some(end_face) = &end_face(body, pk, v) else {
        return Ok(Beyond::default());
    };
    let is_picked = |e: EdgeId| picked.iter().any(|p| p.edge == e);
    let mut out = Beyond::default();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    let mut joints: Vec<CoedgeId> = Vec::new();
    for k in 0..2 {
        let c0 = pk.coedges[k];
        let lp = body.lp(body.coedge(c0).lp);
        let n = lp.coedges.len();
        let at = lp
            .coedges
            .iter()
            .position(|&c| c == c0)
            .ok_or("a coedge missing from its loop")?;
        let forward = body.coedge_end(c0) == v;
        let mut walked: Vec<CoedgeId> = Vec::new();
        for step in 1..n {
            let c = lp.coedges[if forward {
                (at + step) % n
            } else {
                (at + n - step) % n
            }];
            let e = body.coedge(c).edge;
            if is_picked(e) {
                return Err("a blend that runs on past a short edge onto another blend".into());
            }
            if step > 1 && smooth_past(body, c) {
                break;
            }
            let edge = body.edge(e);
            let Some(curve) = edge.curve.as_ref() else {
                return Err("a blend that runs on past a pole".into());
            };
            let (near, far) = if forward == body.coedge(c).reversed {
                (edge.range.1, edge.range.0)
            } else {
                (edge.range.0, edge.range.1)
            };
            let f = |t: f64| past_contact(s, o, k, curve.eval(t));
            let f_far = f(far);
            if step == 1 && turns_away(f, near, far, SAMPLES) {
                // The face turns away from the strip at `v`: its edge runs on past the vertex.
                break;
            }
            if step > 1 && sinks_behind(body, pk, s, v, curve, (near, far), SAMPLES) {
                out.overhung = true;
                out.sunk = true;
                break;
            }
            let crosses = (0..=SAMPLES)
                .map(|i| f(near + (far - near) * i as f64 / SAMPLES as f64))
                .any(|x| x > tol::LINEAR);
            let mut round_hole = false;
            if step > 1 && rises_off(body, *end_face, v, curve, (near, far), SAMPLES) {
                // A concave piece fills, and is joined to the body: where its strip runs off its
                // face over a concave edge, it runs into the body under the face across, which
                // takes in what lies there, as an end wall past a narrow corner chamfer does.
                let into_body = !s.convex && convex(body, c) == Some(false);
                if into_body || runs_on(body, *walked.last().expect("a step past the first"), c) {
                    out.overhung = true;
                    break;
                }
                // Over the whole rim of a round hole through its face, as a relief drilled through
                // a pocket's floor, it goes on round the hole as round the foot of a blind
                // relief's wall, and the hole's wall trims it.
                round_hole = !crosses && spills_over(body, s, c, step) && hole_rim(body, c);
                if !round_hole {
                    return Err(
                        "a blend whose strip runs off the face it rolls on, past the \
                                edges beyond its end"
                            .into(),
                    );
                }
            }
            walked.push(c);
            // A contact that ends on the edge's far vertex leaves that vertex where it is, on the
            // contact; the trims are the same, but sewing has no point to cut the edge back to.
            if tol::within(f_far.abs(), tol::LINEAR, curve.eval(far)) {
                out.on_vertex = true;
                break;
            }
            if crosses {
                break;
            }
            if spills_over(body, s, c, step) && !round_hole {
                break;
            }
            let w = if forward {
                body.coedge_end(c)
            } else {
                body.coedge_start(c)
            };
            out.gone.push(w);
            out.dropped.push(e);
            if step == n - 1 {
                return Err(WHOLE_FACE.into());
            }
        }
        if walked.len() <= 1 {
            continue;
        }
        for &c in &walked {
            let across = partner(body, c).ok_or("an edge used once")?;
            walls.insert(body.coedge_face(across));
        }
        // Where two walked edges meet, the faces across them meet too, at the edges into the
        // vertex they share.
        for pair in walked.windows(2) {
            let w = if forward {
                body.coedge_end(pair[0])
            } else {
                body.coedge_start(pair[0])
            };
            for c in body.coedge_ids() {
                let x = body.edge(body.coedge(c).edge);
                if (x.start == w || x.end == w) && !walked.contains(&c) {
                    joints.push(c);
                }
            }
        }
    }
    if out.gone.is_empty() && !out.on_vertex {
        return Ok(Beyond::default());
    }
    for &c in &joints {
        let Some(o) = partner(body, c) else {
            continue;
        };
        let (fa, fb) = (body.coedge_face(c), body.coedge_face(o));
        let bounding = |f: FaceId| walls.contains(&f) || f == *end_face;
        if bounding(fa) && bounding(fb) && fa != fb && convex(body, c) != Some(true) {
            return Err("a blend that runs on past a short edge into a concave corner".into());
        }
    }
    let at = body.vertex(v).point;
    let q = inward_point(body, pk.edge, v, o.radius);
    for &f in &walls {
        if f == *end_face || pk.faces.contains(&f) {
            continue;
        }
        let clip = match &body.face(f).surface {
            Surface::Plane(p) => {
                let n = outward(body, f, at);
                let keep = if (q - p.frame.origin).dot(n) >= 0.0 {
                    n
                } else {
                    -n
                };
                Clip::Plane {
                    origin: p.frame.origin,
                    keep,
                }
            }
            Surface::Cylinder(c) => about(c.frame, c.radius, 0.0, q),
            Surface::Cone(c) => about(c.frame, c.radius, c.half_angle.tan(), q),
            other => {
                return Err(format!(
                    "a blend that runs on past a short edge onto {}",
                    other.a_kind()
                ));
            }
        };
        out.extra.push(clip);
    }
    Ok(out)
}
