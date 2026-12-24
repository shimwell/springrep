//! A rolling-ball fillet along a chain whose sharp corners are not all of one kind: a pocket's
//! floor round that turns the pocket's inner corners, where its walls close round the groove, and
//! crosses a crease where its floor folds over convexly from a ramp onto a slope, and ends where
//! the floor runs out through an opening in its end wall; or a boat's gunwale round, along the top
//! of a hull whose plan turns outward at some corners and inward at others. Each run between two
//! sharp corners is rolled alone as a closed solid run on past both ends ([`rolling::solid`]), as
//! [`super::rolled_cross`] and [`super::rolled_into`] roll theirs, closed off both its faces where
//! neither is a plane, and each of its ends is treated as the corner or end there suits:
//!
//! - **Into the walls** ([`super::rolled_into`]), where every other edge at the vertex bends as
//!   the chain's edges do: the run is carried on behind the walls there and joined whole, the
//!   body taking in what lies behind them where the fillet adds material, and the air where it
//!   takes material away. Past a convex edge between the walls, taking material away, that is the
//!   crease [`super::rolled_cross`] leaves: the runs pass each other, each run on, over its own
//!   two faces continued, only to the plane halving the corner, beyond which the other's ball cuts
//!   deeper. A gunwale's top round passes so where the transom meets the rounds of the sides, the
//!   plan turning only a few degrees there.
//! - **Across a crease** ([`super::rolled_cross`]), where the two runs share one face and their
//!   walls meet at an edge that bends the other way from the chain's, each wall a plane, a
//!   cylinder, or a spline surface or a spline stood along a line: each run stops on the other's
//!   wall, cut by that wall's own surface (a spline's by the solid made beside it, [`beside`],
//!   the surface carried on past its edges where the run passes them, [`carried_on`]), and what
//!   both share past both walls is joined to the first. A rod's foot round crosses so where the rod stands through
//!   a plane wall into a cylindrical deck above it.
//!   Adding material, that is an eave's corner, under a house's convex corner; taking it away it is
//!   the same turned inside out, a rim round over a concave corner of its walls. Where one run's
//!   round is a cylinder (a run along a line between a plane and a cylinder beside it, as a bar's
//!   hub round to a wall) and the other's is rolled across it, the runs along lines are rolled
//!   first and the other is asked for the crease between its rolled surface and that cylinder,
//!   found from its own sections ([`rolling::tool::Rolled::meets`]); the booleans that make the
//!   corner and join the pieces take it whole. Where the two rounds and the face they share have
//!   one tangent plane, a trace across the fitted round comes to that point only to its fit.
//! - **Cut at a free end**, where the chain ends on one other face, across which the chain's other
//!   edges bend both ways: a plane, or a boss's cylinder where a rim round has run up the round at
//!   the boss's foot and the cylinder runs on tangentially from that round. The run is cut by that
//!   surface, keeping the side its edge lies on, as a free end's trim is.
//!
//! Each piece is checked, as those modules check theirs, to lie behind its contacts on the side of
//! the body's faces the boolean takes in, and, past an end run on into walls that close round the
//! groove, to roll no ball the walls do not stop. A chain whose ends all run on into such walls is
//! [`super::rolled_into`]'s alone, and is left to it.

use std::collections::BTreeSet;

use super::{
    Clip, Kind, Picked, Rims, SIDE_MARK, bend_between, clipped, cuts_along, faces_at, leaving,
    outward, remains,
    rolled_into::{contacts_on_body, patches},
    rolling, run, shared_edges, sides_on_body,
};
use crate::{
    Error, Result, boolean,
    boolean::domain::Where,
    check,
    ctx::Ctx,
    geom::{Curve, Cylinder, NurbsSurface, Surface},
    hash::HashMap,
    math::{Aabb, Point3, Vec3},
    measure,
    rays::{Rays, Side},
    sew::{Piece, Span, sew},
    tol,
    topo::{Brep, FaceId, FaceName, VertexId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(format!(
        "a rolling-ball fillet along a chain whose sharp corners differ in kind, {why}"
    )))
}

/// Face `f`'s surface as a spline surface, where it is one or is a spline stood along a line (an
/// extrusion, over its face's extent along the line), carried on past its edges within `reach`
/// of the point `about` ([`carried_on`]). A trimmed periodic extrusion is opened
/// about the corner: no solid lies beside the whole period ([`beside`]).
fn spline_of(body: &Brep, f: FaceId, about: Option<(Point3, f64)>) -> Option<NurbsSurface> {
    let own = match &body.face(f).surface {
        Surface::Nurbs(n) => {
            (n.u_period().is_none() && n.v_period().is_none()).then(|| (**n).clone())?
        }
        Surface::Extrusion(e) => {
            let (lo, hi) = crate::measure::face_uv_bounds(body, f);
            let (degree, knots, ctrl, weights): (usize, Vec<f64>, Vec<Point3>, Option<Vec<f64>>) =
                match &e.curve {
                    Curve::BSpline(b) if b.is_periodic() => {
                        let width = hi.x - lo.x;
                        let period = b.period()?;
                        if !(width > 0. && width < period) {
                            return None;
                        }
                        // Keep the original spans on both sides of the tip,
                        // including those beyond the trimmed wall. Opening
                        // opposite it leaves either end clear of the seam.
                        let (t, half) = if let Some((point, reach)) = about {
                            let (a, z) = b.domain();
                            let t = b.nearest(point, Some(e.dir), a, z);
                            (t, reach / b.eval_ders(t, 1)[1].norm())
                        } else {
                            (0.5 * (lo.x + hi.x), width / 2.)
                        };
                        if 2. * half >= period {
                            return None;
                        }
                        let open = b.opened_at(t - period / 2.).ok()?;
                        let mid = open.domain().0 + period / 2.;
                        let piece = open.segment(mid - half, mid + half).ok()?;
                        (
                            piece.degree(),
                            piece.knots().to_vec(),
                            piece.control_points().to_vec(),
                            None,
                        )
                    }
                    Curve::BSpline(b) if !b.is_periodic() => (
                        b.degree(),
                        b.knots().to_vec(),
                        b.control_points().to_vec(),
                        None,
                    ),
                    Curve::Nurbs(c) if c.period().is_none() => (
                        c.degree(),
                        c.knots().to_vec(),
                        c.control_points().to_vec(),
                        c.weights().map(<[f64]>::to_vec),
                    ),
                    _ => return None,
                };
            let pad = if e.curve.period().is_some() {
                about.map_or(0., |(_, r)| r)
            } else {
                0.
            };
            let (v0, v1) = (lo.y - pad, hi.y + pad);
            if !(v0.is_finite() && v1.is_finite() && v1 > v0) {
                return None;
            }
            let n = ctrl.len();
            let net = ctrl
                .iter()
                .flat_map(|&p| [p + e.dir * v0, p + e.dir * v1])
                .collect();
            let weights = weights.map(|w| w.iter().flat_map(|&x| [x, x]).collect());
            let wall = NurbsSurface::new(
                (degree, 1),
                (knots, vec![v0, v0, v1, v1]),
                (n, 2),
                net,
                weights,
            )
            .ok()?;
            if e.curve.period().is_some() {
                return Some(wall);
            }
            wall
        }
        _ => return None,
    };
    match about {
        Some((p, reach)) => carried_on(&own, p, reach),
        None => Some(own),
    }
}

/// The spline surface `s` carried on about `reach` past each of its four edges that lies within
/// `reach` of the point `p`: the same surface over wider parameters, its end spans' own
/// polynomials run on. Each such end's parameters are widened by `reach` over the surface's rate
/// there, at the middle of the edge, and by no more than its own width. With no edge that near,
/// the surface is given as it is, so that a face of it lies on the body's own to the bit.
fn carried_on(s: &NurbsSurface, p: Point3, reach: f64) -> Option<NurbsSurface> {
    // Whether the surface's edge at `at` across (along v where `along_v`) lies within reach.
    let near = |along_v: bool, at: f64| {
        let line = s.iso_curve(along_v, at);
        let (a, b) = line.domain();
        (0..=64).any(|i| line.eval(a + (b - a) * i as f64 / 64.0).dist(p) <= reach)
    };
    let ((u0, u1), (v0, v1)) = s.domain();
    let ends = [
        near(true, u0),
        near(true, u1),
        near(false, v0),
        near(false, v1),
    ];
    if ends == [false; 4] {
        return Some(s.clone());
    }
    let (pu, pv) = s.degrees();
    let (nu, nv) = s.counts();
    let (ku, kv) = s.knots();
    let w = s.weights();
    let mut net: Vec<[f64; 4]> = s
        .control_points()
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = w.map_or(1.0, |w| w[i]);
            [p.x * w, p.y * w, p.z * w, w]
        })
        .collect();
    let wider = |lo: f64, hi: f64, rate_lo: f64, rate_hi: f64, ends: [bool; 2]| {
        let by = |rate: f64, end: bool| {
            if end {
                (reach / rate.max(1e-300)).min(hi - lo)
            } else {
                0.0
            }
        };
        (lo - by(rate_lo, ends[0]), hi + by(rate_hi, ends[1]))
    };
    let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let (a, b) = wider(
        u0,
        u1,
        s.d1(u0, vm).1.norm(),
        s.d1(u1, vm).1.norm(),
        [ends[0], ends[1]],
    );
    let mut ku_new = ku.to_vec();
    for j in 0..nv {
        let line: Vec<[f64; 4]> = (0..nu).map(|i| net[i * nv + j]).collect();
        let (knots, line) = polynomial_ends(pu, ku, &line, a, b)?;
        for (i, q) in line.into_iter().enumerate() {
            net[i * nv + j] = q;
        }
        ku_new = knots;
    }
    let (a, b) = wider(
        v0,
        v1,
        s.d1(um, v0).2.norm(),
        s.d1(um, v1).2.norm(),
        [ends[2], ends[3]],
    );
    let mut kv_new = kv.to_vec();
    for i in 0..nu {
        let line: Vec<[f64; 4]> = net[i * nv..(i + 1) * nv].to_vec();
        let (knots, line) = polynomial_ends(pv, kv, &line, a, b)?;
        net[i * nv..(i + 1) * nv].copy_from_slice(&line);
        kv_new = knots;
    }
    let ctrl = net
        .iter()
        .map(|q| Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
        .collect();
    let weights = w.map(|_| net.iter().map(|q| q[3]).collect());
    NurbsSurface::new((pu, pv), (ku_new, kv_new), (nu, nv), ctrl, weights).ok()
}

/// The clamped spline of degree `p` on `knots` with the homogeneous control points `pts`, over
/// the wider parameters from `lo` to `hi`: its knots with their ends moved there, and the
/// control points of the same curve on them, its first and last spans' polynomials run on. Each
/// is the span's polar form at its new knots (Ramshaw, Blossoming: a connect-the-dots approach
/// to splines, 1987), taken by de Boor's steps with a knot of its own at each. None where the
/// spline has more than one span and fewer than twice its degree in control points, a control
/// point then answering to both ends' spans.
fn polynomial_ends(
    p: usize,
    knots: &[f64],
    pts: &[[f64; 4]],
    lo: f64,
    hi: f64,
) -> Option<(Vec<f64>, Vec<[f64; 4]>)> {
    let n = pts.len();
    if n < p + 1 || knots.len() != n + p + 1 || (n > p + 1 && n < 2 * p) {
        return None;
    }
    let mut wide = knots.to_vec();
    for k in wide.iter_mut().take(p + 1) {
        *k = lo;
    }
    for k in wide.iter_mut().skip(n) {
        *k = hi;
    }
    // The polar form of span `k`'s polynomial at `args`.
    let polar = |k: usize, args: &[f64]| -> Option<[f64; 4]> {
        let mut d: Vec<[f64; 4]> = pts[k - p..=k].to_vec();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let i = k - p + j;
                let width = knots[i + p - r + 1] - knots[i];
                if width <= 0.0 {
                    return None;
                }
                let a = (args[r - 1] - knots[i]) / width;
                let (lo, hi) = (d[j - 1], d[j]);
                d[j] = std::array::from_fn(|c| lo[c] * (1.0 - a) + hi[c] * a);
            }
        }
        Some(d[p])
    };
    let mut out = pts.to_vec();
    for i in (0..p.min(n)).chain(n.saturating_sub(p)..n) {
        let span = if i < p && n >= 2 * p { p } else { n - 1 };
        let span = if n == p + 1 { p } else { span };
        out[i] = polar(span, &wide[i + 1..=i + p])?;
    }
    Some((wide, out))
}

/// The solid beside the spline surface `wall` away from `keep`, a unit vector at the wall's
/// point `p`: the surface, a face ruled against `keep` from each of its four edges, and the flat
/// face they bound, square to `keep`, past the surface's furthest pole that way. What a piece
/// cut at the wall loses is what it has in this solid. Where `wall` is a patch of the surface
/// `own`, written as a spline, the solid's face there is given `own` for its surface.
fn beside(
    wall: &NurbsSurface,
    own: Option<Surface>,
    p: Point3,
    keep: Vec3,
    past: f64,
    feature: &str,
) -> Result<Brep> {
    let t = -keep;
    let depth = wall
        .control_points()
        .iter()
        .fold(0.0f64, |d, &q| d.max((q - p).dot(t)));
    let ((u0, u1), (v0, v1)) = wall.domain();
    let size = wall.hull_box();
    // The far cap must clear the whole overrun, even on a shallow wall.
    let base = p + t * (depth + 0.1 * (size.max - size.min).norm()).max(past);
    let mut pieces = Vec::new();
    let mut rim = Vec::new();
    let mut floor = Vec::new();
    // Round the surface's edges as [`Piece::whole`] goes round them.
    for (along_v, at, from, to) in [
        (false, v0, u0, u1),
        (true, u1, v0, v1),
        (false, v1, u1, u0),
        (true, u0, v1, v0),
    ] {
        let edge = wall.iso_curve(along_v, at);
        rim.push(Span::new(Curve::Nurbs(Box::new(edge.clone())), from, to));
        let poles = edge.control_points();
        let down: Vec<Point3> = poles.iter().map(|&q| q + t * (base - q).dot(t)).collect();
        let n = poles.len();
        let ctrl = poles.iter().chain(&down).copied().collect();
        let weights = edge.weights().map(|w| w.iter().chain(w).copied().collect());
        let side = NurbsSurface::new(
            (1, edge.degree()),
            (vec![0.0, 0.0, 1.0, 1.0], edge.knots().to_vec()),
            (2, n),
            ctrl,
            weights,
        )?;
        floor.push(Span::new(
            Curve::Nurbs(Box::new(side.iso_curve(true, 1.0))),
            from,
            to,
        ));
        pieces.push(Piece::whole(side, "side")?);
    }
    pieces.push(Piece::planar(vec![floor], "floor")?);
    // The wall's face: the spline surface whole, or the same patch of the surface `own` it was
    // taken from.
    pieces.push(match own {
        Some(surface) => Piece::bounded(surface, vec![rim], "wall"),
        None => Piece::whole(wall.clone(), "wall")?,
    });
    sew(&pieces, 0.0, feature)
}

/// The solid beside wall `f` through `p`, away from its outward normal times `sign`.
pub(super) fn beside_wall(
    body: &Brep,
    f: FaceId,
    p: Point3,
    sign: f64,
    past: f64,
    feature: &str,
) -> Result<Brep> {
    let keep = outward(body, f, p) * sign;
    let Some(wall) = spline_of(body, f, Some((p, past))) else {
        return Err(Error::Unsupported(
            "a blend cut at a wall no solid can be made beside".into(),
        ));
    };
    // An extrusion whose curve was not carried on is the same surface however far along its
    // line the spline of it runs: the solid's face is given the wall's own surface, so the
    // two are known for one where a piece's cut face lies on the wall's.
    let own = match (&body.face(f).surface, spline_of(body, f, None)) {
        (s @ Surface::Extrusion(e), Some(plain))
            if e.curve.period().is_some() || plain.domain().0 == wall.domain().0 =>
        {
            Some(s.clone())
        }
        _ => None,
    };
    beside(&wall, own, p, keep, past, feature)
}

/// The point `p` written to three places, for a refusal.
fn at(p: Point3) -> String {
    format!("({:.3}, {:.3}, {:.3})", p.x, p.y, p.z)
}

/// The vertices where a chain's runs stop are those where it turns by more than this, `|a + b|`
/// of its edges' unit tangents leaving the vertex, about the angle in radians: a chain that kinks
/// by less is rolled on through the vertex, as [`rolling`] rolls a chain whose outline was written
/// to a few figures.
pub(super) const KINK: f64 = 1e-3;

/// How one end of a run is made.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    /// Carried on behind the walls at the vertex, which close round the groove.
    Into,
    /// Carried on into the air past a convex edge between plane walls, taking material away.
    Past,
    /// Across a crease between the run's wall and the next run's, each one a run can be cut at
    /// (a plane, a cylinder or a spline's surface), meeting at a convex
    /// edge, under the face the two runs share: the next run's picked edge.
    Cross(usize),
    /// Cut by the plane, or the boss's cylinder, of the one other face at a free end.
    Cut(FaceId),
}

/// The fillet of `radius` along the picked edges `group` of `picked`, a chain whose ends and sharp
/// corners need more than one of the treatments above, or none where they all need the same one,
/// or where the chain is closed with no sharp corner or its edges bend both ways.
#[allow(clippy::too_many_arguments)]
pub(super) fn blend(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    group: &[usize],
    radius: f64,
    kind: Kind,
    rim: Rims,
    feature: &str,
) -> Result<Option<Brep>> {
    #[cfg(test)]
    if rolling::pinned() {
        return Ok(None);
    }
    // The group's edges at each vertex.
    let mut at_v: HashMap<VertexId, Vec<usize>> = HashMap::default();
    for &i in group {
        let e = body.edge(picked[i].edge);
        if e.start == e.end {
            return Ok(None);
        }
        at_v.entry(e.start).or_default().push(i);
        at_v.entry(e.end).or_default().push(i);
    }
    // Every edge bends the same way.
    let concave = match run::convex(body, picked[group[0]].coedges[0]) {
        Some(convex) => !convex,
        None => return Ok(None),
    };
    if group
        .iter()
        .any(|&i| run::convex(body, picked[i].coedges[0]) != Some(!concave))
    {
        return Ok(None);
    }
    // Runs: edges joined across the vertices where the chain goes straight on.
    let mut run_of: HashMap<usize, usize> = group.iter().map(|&i| (i, i)).collect();
    fn root(run_of: &HashMap<usize, usize>, mut i: usize) -> usize {
        while run_of[&i] != i {
            i = run_of[&i];
        }
        i
    }
    let mut stops: Vec<VertexId> = Vec::new();
    let mut vertices: Vec<VertexId> = at_v.keys().copied().collect();
    vertices.sort();
    for &v in &vertices {
        match at_v[&v][..] {
            [_] => stops.push(v),
            [i, j] => {
                let (Some(a), Some(b)) = (
                    leaving(body, picked[i].edge, v),
                    leaving(body, picked[j].edge, v),
                ) else {
                    return Ok(None);
                };
                if (a + b).norm() > KINK {
                    stops.push(v);
                } else {
                    let (ri, rj) = (root(&run_of, i), root(&run_of, j));
                    run_of.insert(ri, rj);
                }
            }
            _ => return Ok(None),
        }
    }
    if stops.is_empty() {
        return Ok(None);
    }
    let point = |v: VertexId| body.vertex(v).point;
    let chain_edges: BTreeSet<_> = group.iter().map(|&i| picked[i].edge).collect();
    // Whether every edge at `v` off the chain bends as the chain's edges do.
    let closed_round = |v: VertexId| {
        body.coedge_ids().all(|c| {
            let e = body.coedge(c).edge;
            let x = body.edge(e);
            body.coedge_start(c) != v
                || chain_edges.contains(&e)
                || x.start == x.end
                || run::convex(body, c) == Some(!concave)
        })
    };
    let plane = |f: FaceId| matches!(body.face(f).surface, Surface::Plane(_));
    // A boss's cylinder at the free end of picked edge `i` at `p`, where the edge's round has run
    // up the round at the boss's foot: the cylinder runs on tangentially from that round, and the
    // edge's other face is a plane no nearer the boss's axis than the ball's radius. Nearer, the
    // balls' centres pass behind the axis, and near the end each section dips into the cylinder
    // and comes out again beside the round.
    let boss = |i: usize, f: FaceId, p: Point3| {
        let Surface::Cylinder(c) = &body.face(f).surface else {
            return false;
        };
        let n = outward(body, f, p);
        let [a, b] = picked[i].faces;
        [(a, b), (b, a)].into_iter().any(|(round, other)| {
            let side = outward(body, round, p);
            let Surface::Plane(wall) = &body.face(other).surface else {
                return false;
            };
            let apart = if wall.frame.z.dot(c.frame.z).abs() <= tol::ANGULAR {
                (c.frame.origin - wall.frame.origin).dot(wall.frame.z).abs()
            } else {
                0.0
            };
            side.dot(n) > 0.0
                && side.cross(n).norm() <= rolling::NEARLY_TANGENT
                && apart >= radius - tol::LINEAR
        })
    };
    // A wall a crease's runs can be cut at, by its own surface: a plane, a cylinder, or a spline
    // surface or a spline stood along a line, which a solid can be made beside ([`beside`]).
    let cuttable = |f: FaceId| {
        matches!(
            body.face(f).surface,
            Surface::Plane(_) | Surface::Cylinder(_)
        ) || spline_of(body, f, None).is_some()
    };
    // The wall of picked edge `i` that `j` does not share.
    let wall = |i: usize, j: usize| {
        picked[i]
            .faces
            .into_iter()
            .find(|f| !picked[j].faces.contains(f))
    };
    // How each end of each picked edge at a stop is made, by (edge, vertex).
    let mut ends: HashMap<(usize, VertexId), End> = HashMap::default();
    for &v in &stops {
        let here = &at_v[&v];
        if closed_round(v) {
            // Taking material away past a convex edge between plane walls, the two run on into the
            // air past each other's walls and are cut one after the other, leaving their crease,
            // as [`super::rolled_cross`] makes them: no ball past the corner can stay in the body.
            let past = match here[..] {
                [i, j] => {
                    !concave
                        && faces_at(body, v).len() == 3
                        && wall(i, j).is_some()
                        && wall(j, i).is_some()
                }
                _ => false,
            };
            for &i in here {
                ends.insert((i, v), if past { End::Past } else { End::Into });
            }
            continue;
        }
        match here[..] {
            [i] => {
                let others: Vec<FaceId> = faces_at(body, v)
                    .into_iter()
                    .filter(|f| !picked[i].faces.contains(f))
                    .collect();
                match others[..] {
                    [f] if plane(f) || boss(i, f, point(v)) => {
                        ends.insert((i, v), End::Cut(f));
                    }
                    _ => {
                        return unsupported(&format!(
                            "ending at {} where the other edges bend both ways, on more than \
                             one other face or a face that is neither a plane nor a boss's \
                             cylinder rising from the round beside it",
                            at(point(v))
                        ));
                    }
                }
            }
            [i, j] => {
                let shared = picked[i]
                    .faces
                    .into_iter()
                    .filter(|f| picked[j].faces.contains(f))
                    .count();
                let crease = shared == 1
                    && faces_at(body, v).len() == 3
                    && wall(i, j).is_some_and(cuttable)
                    && wall(j, i).is_some_and(cuttable)
                    && bend_between(body, picked, (i, j), v) == Some(concave);
                if !crease {
                    return unsupported(&format!(
                        "turning a corner at {} whose walls neither close round the groove nor \
                         are planes, cylinders or splines' surfaces meeting at an edge that bends \
                         the other way",
                        at(point(v))
                    ));
                }
                ends.insert((i, v), End::Cross(j));
                ends.insert((j, v), End::Cross(i));
            }
            _ => return Ok(None),
        }
    }
    // A chain whose ends all run on into walls that close round it is [`super::rolled_into`]'s.
    if ends.values().all(|&e| e == End::Into) {
        return Ok(None);
    }

    let mut runs: Vec<Vec<usize>> = Vec::new();
    let mut index: HashMap<usize, usize> = HashMap::default();
    for &i in group {
        let r = root(&run_of, i);
        let k = *index.entry(r).or_insert_with(|| {
            runs.push(Vec::new());
            runs.len() - 1
        });
        runs[k].push(i);
    }
    let run_index = |i: usize| index[&root(&run_of, i)];
    // How wide a fillet of `radius` is across picked edge `i` at `p`: the strip a ball between two
    // planes meeting at that angle takes.
    let width = |i: usize, p: Point3| {
        let [f, g] = picked[i].faces;
        let c = outward(body, f, p)
            .dot(outward(body, g, p))
            .clamp(-1.0, 1.0);
        radius * (0.5 * c.acos()).tan().min(4.0)
    };
    // How far a piece is carried off its faces behind its contacts, at least.
    let lift = 0.1 * radius;
    let names_of = |i: usize| -> BTreeSet<FaceName> {
        picked[i]
            .pairs
            .iter()
            .map(|&p| kind.face_name(feature, p))
            .collect()
    };
    let mut blend_names: BTreeSet<FaceName> = BTreeSet::new();
    for &i in group {
        blend_names.extend(names_of(i));
    }
    // Each run's ends: its picked edge there, the vertex and how it is made.
    let ends_of = |members: &[usize]| -> Vec<(usize, VertexId, End)> {
        let mut out = Vec::new();
        for &i in members {
            let e = body.edge(picked[i].edge);
            for v in [e.start, e.end] {
                if let Some(&end) = ends.get(&(i, v)) {
                    out.push((i, v, end));
                }
            }
        }
        out
    };

    // Each run made as a solid, run on past each end far enough for its whole section to pass
    // behind the walls there, across the next run's strip, or past the plane that cuts it.
    let mut tools: Vec<Brep> = Vec::with_capacity(runs.len());
    let mut runs_on = 0.0f64;
    let mut keeps: Vec<Option<usize>> = Vec::with_capacity(runs.len());
    let mut totals: Vec<f64> = Vec::with_capacity(runs.len());
    let mut plans: Vec<(Vec<Picked>, Vec<BTreeSet<FaceName>>, rolling::tool::Spec)> =
        Vec::with_capacity(runs.len());
    let count = runs.len() as f64;
    for (r, members) in runs.iter().enumerate() {
        ctx.poll()?;
        // Each run carried its own way off the faces behind its contacts: two runs that share a
        // plane face, carried as far off it, would close behind it on one plane, which no
        // boolean between them can cut cleanly.
        let lift = if concave {
            lift * (1.0 + 0.3 * r as f64 / count)
        } else {
            lift
        };
        let chain: Vec<Picked> = members.iter().map(|&i| picked[i].clone()).collect();
        let names: Vec<BTreeSet<FaceName>> = members.iter().map(|&i| names_of(i)).collect();
        // The side kept on its face: one plane all along, the one the runs beyond its corners do
        // not share where both are; where neither is, the piece is closed off both its faces.
        let one_plane = |k: usize| {
            let f = chain[0].faces[k];
            chain.iter().all(|pk| pk.faces[k] == f) && plane(f)
        };
        let shared = |k: usize| {
            let f = chain[0].faces[k];
            group
                .iter()
                .any(|&j| !members.contains(&j) && picked[j].faces.contains(&f))
        };
        let candidates: Vec<usize> = (0..2).filter(|&k| one_plane(k)).collect();
        let keep = match candidates[..] {
            [k] => Some(k),
            [a, b] => Some(if shared(a) { b } else { a }),
            _ => None,
        };
        let mut far = 0.0f64;
        // A boss's cylinder at a free end runs on tangentially from the round at its foot: past
        // there the ball rolls over that round only as far as the two radii reach. That end runs
        // on just as far as its own cut needs, the ball rolling on the run's own faces continued
        // rather than onto the cylinder.
        let mut run_at: Vec<(VertexId, f64)> = Vec::new();
        for (i, v, end) in ends_of(members) {
            let along = leaving(body, picked[i].edge, v).expect("checked above");
            let p = point(v);
            match end {
                End::Into | End::Past => {
                    // Past a corner the runs pass, this run's ball cuts no deeper than the next
                    // run's beyond the plane bisecting the corner, the two rolling on the face
                    // they share: across its strip this run need reach only that plane, which
                    // where the chain turns slightly lies close past the corner.
                    let bisector = match end {
                        End::Past => at_v[&v]
                            .iter()
                            .find(|&&j| j != i)
                            .and_then(|&j| leaving(body, picked[j].edge, v))
                            .map(|next| {
                                let turn = (-along.dot(next)).clamp(-1.0, 1.0).acos();
                                1.25 * (width(i, p) + 2.0 * lift) * (0.5 * turn).tan()
                            }),
                        _ => None,
                    };
                    let mut behind = 0.0f64;
                    for f in faces_at(body, v) {
                        if picked[i].faces.contains(&f) {
                            continue;
                        }
                        // Far enough for the section to pass behind the wall's plane, with a
                        // quarter more for a wall that curves: adding material, or past plane
                        // walls, no farther, where a narrow wall has the body's outside close
                        // behind it; taking material away past a curved wall, twice as far into
                        // the air, so the balls past the end clear the walls by enough to tell.
                        let sine = along.dot(outward(body, f, p)).abs().max(0.2);
                        let reach = if concave || end == End::Past {
                            1.25
                        } else {
                            2.0
                        };
                        behind = behind.max(reach * (width(i, p) + 2.0 * lift) / sine);
                    }
                    far = far.max(bisector.map_or(behind, |b| b.min(behind)));
                }
                End::Cross(j) => {
                    // What the two share past both walls reaches along the crease as far as
                    // the next run's strip takes to cross this one's wall, which is long where
                    // the walls meet at a slight angle: each run must reach that far, or the
                    // corner is cut short.
                    let n = outward(body, wall(j, i).expect("checked above"), p);
                    let sine = along.dot(n).abs().max(0.05);
                    far = far.max((width(j, p) + 2.0 * lift) / sine);
                }
                End::Cut(f) => {
                    let cut = 2.0 * (width(i, p) + 2.0 * lift);
                    if plane(f) {
                        far = far.max(cut);
                    } else {
                        run_at.push((v, cut + 0.25 * radius));
                    }
                }
            }
        }
        runs_on = run_at
            .iter()
            .fold(runs_on.max(far + 0.25 * radius), |m, &(_, r)| m.max(r));
        let spec = rolling::tool::Spec {
            run: far + 0.25 * radius,
            keep,
            lift,
            join: true,
            // Past a corner the runs pass the ball rolls on the run's own two faces continued,
            // only as far as the plane halving the corner: the faces beyond are the next run's,
            // whose ball cuts deeper there. So it does past a cut at a cylinder, as above.
            own_past: !run_at.is_empty()
                || ends_of(members).iter().any(|&(_, _, e)| e == End::Past),
            run_at,
            against: Vec::new(),
            found: None,
        };
        keeps.push(keep);
        totals.push(
            chain
                .iter()
                .map(|pk| {
                    let x = body.edge(pk.edge);
                    x.range.1 - x.range.0
                })
                .sum(),
        );
        plans.push((chain, names, spec));
    }

    // Each run rolled, those along straight edges first. A run whose round is a cylinder runs
    // along a line, and a run that crosses it past a corner is asked for the crease between its
    // own rolled surface and that cylinder, found from its sections
    // ([`rolling::tool::Rolled::meets`]): where the two rounds and the face they share have one
    // tangent plane, a trace across a fitted round comes to that point only to its fit.
    let straight = |r: usize| {
        runs[r]
            .iter()
            .all(|&i| matches!(body.edge(picked[i].edge).curve, Some(Curve::Line(_))))
    };
    let mut order: Vec<usize> = (0..runs.len()).collect();
    order.sort_by_key(|&r| !straight(r));
    let run_names: Vec<BTreeSet<FaceName>> = runs
        .iter()
        .map(|members| members.iter().flat_map(|&i| names_of(i)).collect())
        .collect();
    let mut made: Vec<Option<Brep>> = vec![None; runs.len()];
    let mut creases: Vec<Vec<rolling::tool::Crease>> = vec![Vec::new(); runs.len()];
    for &r in &order {
        ctx.poll()?;
        let against: Vec<Cylinder> = ends_of(&runs[r])
            .iter()
            .filter_map(|&(_, _, e)| match e {
                End::Cross(j) => made[run_index(j)].as_ref().map(|t| (run_index(j), t)),
                _ => None,
            })
            .flat_map(|(q, t)| {
                t.face_ids()
                    .filter_map(|f| match &t.face(f).surface {
                        Surface::Cylinder(c)
                            if t.face(f).names.iter().any(|n| run_names[q].contains(n)) =>
                        {
                            Some(c.clone())
                        }
                        _ => None,
                    })
                    .collect::<Vec<_>>()
            })
            .collect();
        let (chain, names, spec) = &mut plans[r];
        // Only the cylinder creases are used below. The piece runs past its
        // ends, so fitting the curves a sewn blend would end on is unnecessary.
        spec.found = (!against.is_empty()).then(|| rolling::tool::Found {
            ends: false,
            curves: Default::default(),
        });
        spec.against = against;
        made[r] = Some(rolling::solid(
            ctx,
            body,
            chain,
            radius,
            names,
            &[],
            spec,
            rim,
        )?);
        if let Some(found) = &spec.found {
            creases[r] = found.curves.take().meets.into_iter().flatten().collect();
        }
    }
    tools.extend(made.into_iter().map(|t| t.expect("every run is rolled")));
    let every_crease: Vec<rolling::tool::Crease> = creases.iter().flatten().cloned().collect();

    // The box a cut cuts within: about the whole of every run.
    let mut bb = Aabb::EMPTY;
    for t in &tools {
        for f in t.face_ids() {
            let fb = crate::measure::face_box(t, f);
            bb.add(fb.min);
            bb.add(fb.max);
        }
    }
    let reach = 2.0 * (bb.max - bb.min).norm();
    // How far past a wall's own edges a run cut at it may pass: its run on past the corner, and
    // its strip's width across.
    let past = runs_on + 4.0 * radius;
    let clip = |tool: &Brep, origin: Point3, keep: Vec3| {
        clipped(tool, &Clip::Plane { origin, keep }, origin, reach, feature)
    };
    // The solid beside wall `f`, a spline's surface, through `p`, away from the side its outward
    // normal there, times `sign`, points to: what a piece cut at the wall loses.
    let beside_wall = |f, p, sign| beside_wall(body, f, p, sign, past, feature);
    // `x` less `y`, the boolean told which edges of each lie on the other's faces: a run's
    // contact on a wall is an edge of it that lies in the wall's surface, its round tangent to
    // the surface there, where the boolean would find the two only touching.
    let less = |x: &Brep, y: &Brep| {
        boolean::boolean_in(ctx, x, y, boolean::Op::Difference, &shared_edges(x, y))
    };
    // Cut at wall `f` through `p`, keeping the side its outward normal there, times `sign`,
    // points to: by its plane, or by the cylinder it lies on, its inside or its outside.
    let clip_at_wall = |tool: &Brep, f: FaceId, p: Point3, sign: f64| -> Result<Brep> {
        let keep = outward(body, f, p) * sign;
        match &body.face(f).surface {
            Surface::Cylinder(c) => {
                let (o, axis) = (c.frame.origin, c.frame.z);
                let off = (p - o) - axis * (p - o).dot(axis);
                let cut = Clip::About {
                    origin: o,
                    axis,
                    r0: c.radius,
                    slope: 0.0,
                    inside: keep.dot(off) < 0.0,
                };
                clipped(tool, &cut, p, reach, feature)
            }
            Surface::Plane(_) => clip(tool, p, keep),
            // By the wall's own surface: less the solid beside it, away from the kept side. A
            // run reaches no further past its corner than its own length there, which the box
            // about every run bounds.
            _ => less(tool, &beside_wall(f, p, sign)?),
        }
    };
    let refused = |what: &str, v: VertexId, e: Error| -> Error {
        let why = match e {
            Error::Unsupported(m) | Error::Numerical(m) | Error::InvalidInput(m) => m,
            Error::InvalidResult(ms) => ms.join("; "),
            other => return other,
        };
        Error::Unsupported(format!(
            "a rolling-ball fillet along a chain whose sharp corners differ in kind, but {what} at \
             {} does not come out: {why}",
            at(point(v))
        ))
    };
    // Each run's piece: cut at a free end by the plane or cylinder there, and, adding material, at
    // each crease by the plane of the other run's wall.
    // Taking material away is the same turned inside out: the walls' outward sides swap.
    let side = if concave { 1.0 } else { -1.0 };
    let mut pieces: Vec<Brep> = Vec::with_capacity(runs.len());
    // The creases whose first run's piece holds what the two runs share past them.
    let mut whole: BTreeSet<VertexId> = BTreeSet::new();
    // Whether a run crosses one along a spline's wall.
    let mut beside_spline = false;
    for (r, members) in runs.iter().enumerate() {
        let mut piece = tools[r].clone();
        for (i, v, end) in ends_of(members) {
            let p = point(v);
            match end {
                End::Into | End::Past => {}
                End::Cut(f) => {
                    let cut = match &body.face(f).surface {
                        // The side its edge lies on a little way from the end: the edge leaves
                        // the end along the cylinder, up the round the cylinder runs on from.
                        Surface::Cylinder(c) => {
                            let (o, axis) = (c.frame.origin, c.frame.z);
                            let x = body.edge(picked[i].edge);
                            let step = (x.range.1 - x.range.0) / 16.0;
                            let near = if x.start == v {
                                x.range.0 + step
                            } else {
                                x.range.1 - step
                            };
                            let inside = x.curve.as_ref().is_some_and(|curve| {
                                let d = curve.eval(near) - o;
                                (d - axis * d.dot(axis)).norm() < c.radius
                            });
                            let about = Clip::About {
                                origin: o,
                                axis,
                                r0: c.radius,
                                slope: 0.0,
                                inside,
                            };
                            clipped(&piece, &about, p, reach, feature)
                        }
                        _ => {
                            let n = outward(body, f, p);
                            let back = leaving(body, picked[i].edge, v).expect("checked above");
                            let keep = if back.dot(n) > 0.0 { n } else { -n };
                            clip(&piece, p, keep)
                        }
                    };
                    piece = cut.map_err(|e| refused("its cut end", v, e))?;
                }
                End::Cross(j) => {
                    let f = wall(j, i).expect("checked above");
                    // Taking material away between walls that are splines' surfaces, the first
                    // run at the crease is cut at the other's wall with the other's round taken
                    // out of it: the wall's solid less the other run's. The piece then holds
                    // what the two share past the crease, and every face of it meets its
                    // neighbours across an edge or as a round meets its wall. That part cut out
                    // alone has an edge where a round and its own wall close on each other at no
                    // angle, which no boolean cuts cleanly between surfaces known only by
                    // their splines.
                    let spline = |f: FaceId| {
                        !matches!(
                            body.face(f).surface,
                            Surface::Plane(_) | Surface::Cylinder(_)
                        )
                    };
                    // Of the two runs, the one cut at the plainer wall holds it: its round
                    // then passes through that wall's surface, and the boolean with the body
                    // has that surface to cross, not the other's.
                    let rank = |f: FaceId| match body.face(f).surface {
                        Surface::Plane(_) => 0,
                        Surface::Cylinder(_) => 1,
                        Surface::Nurbs(_) => 3,
                        _ => 2,
                    };
                    let own = wall(i, j).expect("checked above");
                    let holds = match rank(f).cmp(&rank(own)) {
                        std::cmp::Ordering::Less => true,
                        std::cmp::Ordering::Greater => false,
                        std::cmp::Ordering::Equal => at_v[&v].first() == Some(&i),
                    };
                    let both = (!concave && holds && (spline(f) || spline(own))).then(|| {
                        let wrong = beside_wall(f, p, -side)?;
                        less(&piece, &less(&wrong, &tools[run_index(j)])?)
                    });
                    piece = match both {
                        Some(Ok(piece)) => {
                            whole.insert(v);
                            piece
                        }
                        Some(Err(Error::Canceled)) => return Err(Error::Canceled),
                        _ => {
                            let trim = |x: &Brep| clip_at_wall(x, f, p, -side);
                            let cut = trim(&piece).map_err(|e| refused("its piece", v, e))?;
                            // A spline's wall, run on behind the corner, can cut a run past the
                            // other run's end, where nothing the two share puts it back: a
                            // straight run, or one whose wall meets it at so slight a kink that
                            // it stays within the run's strip that far. The run is then cut only
                            // half as far back.
                            let back = leaving(body, picked[i].edge, v).expect("checked above");
                            let end = plans[run_index(j)].2.run;
                            let beyond = |x: &Brep| {
                                let off = |w| (x.vertex(w).point - p).dot(back);
                                x.vertex_ids().filter(|&w| off(w) > end).count()
                            };
                            let here = spline(f);
                            beside_spline |= here;
                            if here && beyond(&cut) != beyond(&piece) {
                                let o = p + back * (0.5 * end);
                                clip(&piece, o, -back)
                                    .and_then(|near| trim(&near))
                                    .and_then(|near| boolean::union(&near, &clip(&piece, o, back)?))
                                    .map_err(|e| refused("its piece", v, e))?
                            } else {
                                cut
                            }
                        }
                    };
                }
            }
        }
        pieces.push(piece);
    }
    // What each two runs that cross at a crease share past it joins the first of them, which it
    // meets face to face on the other's wall: the same solid several ways, as
    // [`super::rolled_cross`] makes it, the first that comes out taken.
    let mut crossed: BTreeSet<VertexId> = BTreeSet::new();
    let mut corners: Vec<(usize, Brep)> = Vec::new();
    for &v in &stops {
        let [a, b] = at_v[&v][..] else { continue };
        if ends.get(&(a, v)) != Some(&End::Cross(b)) || !crossed.insert(v) || whole.contains(&v) {
            continue;
        }
        ctx.poll()?;
        let (ra, rb) = (run_index(a), run_index(b));
        let p = point(v);
        let (wa, wb) = (
            wall(a, b).expect("checked above"),
            wall(b, a).expect("checked above"),
        );
        let past_a = |x: &Brep| clip_at_wall(x, wa, p, side);
        let past_b = |x: &Brep| clip_at_wall(x, wb, p, side);
        // Each run's contact lies on its own wall, which the other run is cut at: where its
        // round touches that cut face along the contact, the boolean is told the edge lies on
        // the face.
        let crease: Vec<rolling::tool::Crease> = [&creases[ra], &creases[rb]]
            .into_iter()
            .flatten()
            .cloned()
            .collect();
        // ... and where one run's round is a cylinder and the other's crosses it, they meet
        // along the crease found from the other's sections, given whole.
        let known = |x: &Brep, y: &Brep| boolean::Known {
            facts: shared_edges(x, y),
            cuts: cuts_along(x, y, &crease),
            ..Default::default()
        };
        let inter = |x: &Brep, y: &Brep| {
            boolean::boolean_known(ctx, x, y, boolean::Op::Intersection, &known(x, y))
        };
        let ways: [&dyn Fn() -> Result<Brep>; 5] = [
            &|| inter(&past_b(&tools[ra])?, &past_a(&tools[rb])?),
            &|| past_a(&inter(&past_b(&tools[ra])?, &tools[rb])?),
            &|| past_b(&inter(&tools[ra], &past_a(&tools[rb])?)?),
            // What the two runs share, whole, and then cut at each wall: between walls that are
            // splines' surfaces a run cut at a wall first may meet the other only along a
            // contact, where the two whole cross cleanly.
            &|| past_a(&past_b(&inter(&tools[ra], &tools[rb])?)?),
            &|| past_b(&past_a(&inter(&tools[ra], &tools[rb])?)?),
        ];
        // Past both walls, neither run's kept side lies on its wall: the corner's pieces of them
        // are named as no face of the body, so nothing joins them to one.
        let unnamed = |mut corner: Brep| {
            for f in corner.face_ids().collect::<Vec<FaceId>>() {
                if corner
                    .face(f)
                    .names
                    .iter()
                    .any(|n| n.feature == rolling::tool::MARK && n.face == "keep")
                {
                    corner.face_mut(f).names = BTreeSet::new();
                }
            }
            corner
        };
        // The corner joins the first run's piece face to face on the other's wall, or where the
        // boolean does not close round the crease between them there, the second's on the
        // first's wall. The same solid comes out of each way with its faces cut differently,
        // and one way's may join where another's does not: the first that joins is taken. Where
        // none joins (the walls meeting at a slight angle, and the corner a sliver along a
        // piece's face), the first that came out is joined to the body alone, after both
        // pieces, to the same effect.
        let union = |x: &Brep, y: &Brep| {
            boolean::boolean_known(ctx, x, y, boolean::Op::Union, &known(x, y))
        };
        let mut first: Result<Brep> = Err(Error::Canceled);
        let mut joined = false;
        for way in ways {
            ctx.poll()?;
            let corner = match way() {
                Ok(corner) => unnamed(corner),
                Err(Error::Canceled) => return Err(Error::Canceled),
                Err(e) => {
                    if first.is_err() {
                        first = Err(e);
                    }
                    continue;
                }
            };
            for r in [ra, rb] {
                match union(&pieces[r], &corner) {
                    Ok(with) => {
                        pieces[r] = with;
                        joined = true;
                        break;
                    }
                    Err(Error::Canceled) => return Err(Error::Canceled),
                    Err(_) => {}
                }
            }
            if joined {
                break;
            }
            if first.is_err() {
                first = Ok(corner);
            }
        }
        if !joined {
            let corner =
                first.map_err(|e| refused("what the two runs share past the crease", v, e))?;
            corners.push((ra, corner));
        }
    }

    // Every piece's faces behind its contacts lie inside the body where it adds material, and
    // outside it where it takes material away.
    let rays = Rays::new(body)?;
    let pieces: Vec<(usize, Brep)> = pieces.into_iter().enumerate().chain(corners).collect();
    for (_, piece) in pieces.iter() {
        for f in piece.face_ids() {
            if !piece
                .face(f)
                .names
                .iter()
                .any(|n| n.feature == rolling::tool::MARK && n.face == "behind")
            {
                continue;
            }
            let Surface::Nurbs(s) = &piece.face(f).surface else {
                continue;
            };
            let dom = boolean::face_domain(piece, f);
            let ((u0, u1), (v0, v1)) = s.domain();
            for i in 1..8 {
                for j in 1..4 {
                    let q = s.eval(
                        u0 + (u1 - u0) * i as f64 / 8.0,
                        v0 + (v1 - v0) * j as f64 / 4.0,
                    );
                    if !matches!(dom.locate(q), Where::Inside(_)) {
                        continue;
                    }
                    let wrong = match rays.side(q) {
                        Side::Inside => !concave,
                        Side::Outside => concave,
                        _ => false,
                    };
                    if wrong {
                        return unsupported(
                            "whose piece reaches past the body behind its contacts",
                        );
                    }
                }
            }
        }
    }
    // Run on past an end into the walls, every ball of a piece is stopped by the body, as
    // [`super::rolled_into`] checks its own: it reaches into the walls where the piece adds
    // material, and out of the body where it takes material away. Each is the circle through its
    // section's ends and middle, tried at 26 points round it a hair inside its radius; an end is
    // told by the vertex nearest the ball's section.
    let mut round: Vec<Vec3> = Vec::with_capacity(26);
    for x in [-1.0f64, 0.0, 1.0] {
        for y in [-1.0f64, 0.0, 1.0] {
            for z in [-1.0f64, 0.0, 1.0] {
                if let Some(d) = Vec3::new(x, y, z).unit() {
                    round.push(d * (0.999 * radius));
                }
            }
        }
    }
    let faces_of = |members: &[usize]| -> BTreeSet<FaceId> {
        members.iter().flat_map(|&i| picked[i].faces).collect()
    };
    let mut rolled_walls = Vec::new();
    for (r, members) in runs.iter().enumerate() {
        let run_ends = ends_of(members);
        let walls = faces_of(members);
        for f in tools[r].face_ids() {
            let names = &tools[r].face(f).names;
            if names.is_empty() || !names.iter().all(|n| blend_names.contains(n)) {
                continue;
            }
            let Surface::Nurbs(s) = &tools[r].face(f).surface else {
                continue;
            };
            // Remember which cylinders this round rolled against.
            for &wall in &walls {
                if matches!(body.face(wall).surface, Surface::Cylinder(_)) {
                    rolled_walls.push((&body.face(wall).surface, &tools[r].face(f).surface));
                }
            }
            let ((u0, u1), _) = s.domain();
            for k in 0..8 {
                let u = u0 + (u1 - u0) * (k as f64 + 0.5) / 8.0;
                if (0.0..=totals[r]).contains(&u) {
                    continue;
                }
                let [a, m, b] = [0.0, 0.5, 1.0].map(|v| s.eval(u, v));
                let Some(&(_, v, end)) = run_ends
                    .iter()
                    .min_by(|x, y| point(x.1).dist(m).total_cmp(&point(y.1).dist(m)))
                else {
                    continue;
                };
                if end != End::Into {
                    continue;
                }
                let Some(centre) = circumcentre(a, m, b) else {
                    continue;
                };
                let stopped = round.iter().any(|&d| match rays.side(centre + d) {
                    Side::Inside => concave,
                    Side::Outside => !concave,
                    _ => true,
                });
                if !stopped {
                    return unsupported(&format!(
                        "whose ball rolls on clear of the walls past its end at {}",
                        at(point(v))
                    ));
                }
            }
        }
    }
    // The kept side lies on its face of the body; every other face but the blend's is cut away.
    // A piece the boolean does not take is tried again once after the rest: where its faces meet
    // the body's nearly along a contact, as where a neighbour's piece has just cut a face it lies
    // on, joining it to the body the neighbour left can come out where joining it before does not.
    // A piece closed off both its faces lies on neither, and its contacts are found on the
    // body's faces whole, before the other pieces cut them: those go first.
    let mut pieces = pieces;
    pieces.sort_by_key(|(r, _)| keeps[*r].is_some());
    let mut queue: std::collections::VecDeque<(usize, Brep, bool)> =
        pieces.into_iter().map(|(r, p)| (r, p, false)).collect();
    let mut out = body.clone();
    let round = FaceName::new(rolling::tool::MARK, "round");
    while let Some((r, mut piece, again)) = queue.pop_front() {
        ctx.poll()?;
        for f in piece.face_ids().collect::<Vec<FaceId>>() {
            let names = &piece.face(f).names;
            let kept = names
                .iter()
                .any(|n| n.feature == rolling::tool::MARK && n.face == "keep");
            let blend = !names.is_empty() && names.iter().all(|n| blend_names.contains(n));
            piece.face_mut(f).names = if let (true, Some(k)) = (kept, keeps[r]) {
                BTreeSet::from([FaceName::new(SIDE_MARK, format!("{}_{}", runs[r][0], k))])
            } else if blend {
                names.clone()
            } else {
                BTreeSet::new()
            };
        }
        let (mut tool, mut facts) = sides_on_body(piece.clone(), body, picked, &out);
        tool.rename_faces(|n| {
            let mark = blend_names.contains(n).then(|| round.clone());
            [n.clone()].into_iter().chain(mark)
        });
        // Its contacts lie on the faces of the body they touch.
        let touching = shared_edges(&out, &tool);
        facts.on_face.extend(touching.on_face);
        if keeps[r].is_none() {
            facts
                .on_face
                .extend(contacts_on_body(&tool, body, &faces_of(&runs[r]), &out));
        }
        let op = if concave {
            boolean::Op::Union
        } else {
            boolean::Op::Difference
        };
        // The fitted round can dip just inside its own wall. Supply
        // the contact both when joining the round and when a later
        // piece's cut face meets it. Check the actual cylinder.
        let mut contacts = Vec::new();
        let mut seen = BTreeSet::new();
        for &(wall, patch) in &rolled_walls {
            for (x, y, swap) in [(&out, &tool, false), (&tool, &out, true)] {
                for i in x.face_ids().filter(|&i| x.face(i).surface == *patch) {
                    let Surface::Nurbs(s) = &x.face(i).surface else {
                        continue;
                    };
                    for j in y.face_ids() {
                        let other = &y.face(j).surface;
                        let Surface::Cylinder(c) = other else {
                            continue;
                        };
                        let faces = if swap { [j, i] } else { [i, j] };
                        if !boolean::same_domain(other, wall) || !seen.insert(faces) {
                            continue;
                        }
                        let Some(iso) = boolean::ssi::rolled_contact(s, c) else {
                            continue;
                        };
                        let range = iso.domain();
                        contacts.push(boolean::Touching {
                            faces,
                            at: boolean::Touched::Along(Curve::Nurbs(Box::new(iso)), range),
                        });
                    }
                }
            }
        }
        // A piece joined after one it crosses meets that one's round along the crease found
        // from its sections, as the corner between them did.
        let known = boolean::Known {
            cuts: cuts_along(&out, &tool, &every_crease),
            facts,
            contacts,
        };
        match boolean::boolean_known(ctx, &out, &tool, op, &known) {
            Ok(joined) => out = joined,
            Err(Error::Canceled) => return Err(Error::Canceled),
            Err(_) if !again && !queue.is_empty() => queue.push_back((r, piece, true)),
            Err(e) => {
                return Err(Error::Unsupported(format!(
                    "a rolling-ball fillet along a chain whose sharp corners differ in kind, \
                     whose piece does not join the body: {e}"
                )));
            }
        }
        // As [`super::rolled_into`] checks its own: past a gap a curved end wall bends back
        // across, the piece would round the body again.
        if patches(&out, &round, &blend_names) > 1 {
            return unsupported("whose piece rounds the body again past a gap beyond its end");
        }
        out.rename_faces(|n| (*n != round).then(|| n.clone()));
    }
    // A wall can cut a run again beyond its corner.
    if group
        .iter()
        .any(|&i| remains(body, picked[i].edge, &out).is_some())
    {
        return unsupported("whose cut leaves part of a picked edge sharp");
    }
    let problems = check::check(&out);
    if !problems.is_empty() {
        return unsupported(&format!("whose result does not check: {}", problems[0]));
    }
    // Where the two bend across each other again, the end of a run can be left showing: a face
    // neither the blend's nor the body's. One in a wall's plane but clear of the wall is left too.
    let left_over = |f: FaceId| {
        let (face, reach) = (out.face(f), measure::face_box(&out, f));
        let holds = |b: FaceId| {
            let wall = measure::face_box(body, b);
            (0..3).all(|k| {
                wall.min[k] <= reach.max[k] + tol::LINEAR
                    && reach.min[k] <= wall.max[k] + tol::LINEAR
            }) && boolean::same_domain(&body.face(b).surface, &face.surface)
        };
        face.names.is_empty() && !body.face_ids().any(holds)
    };
    if beside_spline && out.face_ids().any(left_over) {
        return unsupported("whose round shows the end of a run");
    }
    Ok(Some(out))
}

/// The centre of the circle through `a`, `b` and `c`, or none where they lie on a line.
pub(super) fn circumcentre(a: Point3, b: Point3, c: Point3) -> Option<Point3> {
    let (u, v) = (b - a, c - a);
    let n = u.cross(v);
    let nn = n.dot(n);
    if nn <= 1e-24 {
        return None;
    }
    Some(a + (n.cross(u) * v.dot(v) + v.cross(n) * u.dot(u)) / (2.0 * nn))
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::{carried_on, polynomial_ends};
    use crate::geom::NurbsSurface;

    #[test]
    fn a_spline_s_ends_run_on_are_the_same_polynomials_over_wider_parameters() {
        // A cubic of three spans, rational: its points at parameters within it are the wider
        // spline's too, and past its ends the wider spline is its end spans' own cubics.
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0];
        let pts: Vec<[f64; 4]> = [
            (0.0, 0.0, 1.0),
            (1.0, 2.0, 0.8),
            (2.5, 2.5, 1.2),
            (4.0, 1.0, 1.0),
            (5.0, -1.0, 0.9),
            (6.0, 0.5, 1.0),
        ]
        .iter()
        .map(|&(x, y, w)| [x * w, y * w, 0.3 * x * w, w])
        .collect();
        // A point of the spline of degree 3 on `knots` at `t`, by de Boor's steps, `t` taken in
        // the span `k` whichever span it lies in: that span's polynomial there.
        let at = |knots: &[f64], pts: &[[f64; 4]], k: usize, t: f64| {
            let mut d: Vec<[f64; 4]> = pts[k - 3..=k].to_vec();
            for r in 1..=3 {
                for j in (r..=3).rev() {
                    let i = k - 3 + j;
                    let a = (t - knots[i]) / (knots[i + 3 - r + 1] - knots[i]);
                    let (lo, hi) = (d[j - 1], d[j]);
                    d[j] = std::array::from_fn(|c| lo[c] * (1.0 - a) + hi[c] * a);
                }
            }
            [d[3][0] / d[3][3], d[3][1] / d[3][3], d[3][2] / d[3][3]]
        };
        let (wide, moved) = polynomial_ends(3, &knots, &pts, -0.7, 3.4).expect("run on");
        assert_eq!(wide[..4], [-0.7; 4]);
        assert_eq!(wide[6..], [3.4; 4]);
        for (span, t) in [
            (3, -0.7),
            (3, -0.2),
            (3, 0.5),
            (4, 1.5),
            (5, 2.5),
            (5, 3.2),
            (5, 3.4),
        ] {
            let (a, b) = (at(&knots, &pts, span, t), at(&wide, &moved, span, t));
            for c in 0..3 {
                assert!((a[c] - b[c]).abs() < 1e-12, "{t}: {a:?} {b:?}");
            }
        }
        // One span alone, a Bézier, answers to both its ends at once.
        let bezier = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let (wide, moved) = polynomial_ends(3, &bezier, &pts[..4], -0.5, 1.5).expect("run on");
        for t in [-0.5, 0.0, 0.3, 1.0, 1.5] {
            let (a, b) = (at(&bezier, &pts[..4], 3, t), at(&wide, &moved, 3, t));
            for c in 0..3 {
                assert!((a[c] - b[c]).abs() < 1e-12, "{t}: {a:?} {b:?}");
            }
        }
    }

    #[test]
    fn a_surface_is_carried_on_only_past_the_edges_near_the_point() {
        // A bicubic patch over the unit square, lifted in the middle.
        let bezier = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let ctrl = (0..4)
            .flat_map(|i| {
                (0..4).map(move |j| {
                    let lift = if (1..3).contains(&i) && (1..3).contains(&j) {
                        0.5
                    } else {
                        0.0
                    };
                    crate::math::Vec3::new(i as f64 / 3.0, j as f64 / 3.0, lift)
                })
            })
            .collect();
        let s = NurbsSurface::new((3, 3), (bezier.clone(), bezier), (4, 4), ctrl, None).unwrap();
        // Far from every edge, the surface itself, to the bit.
        let same = carried_on(&s, crate::math::Vec3::new(0.5, 0.5, 0.0), 0.1).unwrap();
        assert!(same.same_bits(&s));
        // By the corner at (1, 1): wider past u = 1 and v = 1 only, and the same surface within.
        let wide = carried_on(&s, crate::math::Vec3::new(1.0, 1.0, 0.0), 0.2).unwrap();
        let ((u0, u1), (v0, v1)) = wide.domain();
        assert_eq!((u0, v0), (0.0, 0.0));
        assert!(u1 > 1.1 && v1 > 1.1, "{u1} {v1}");
        for (u, v) in [(0.0, 0.0), (0.3, 0.8), (1.0, 1.0), (0.5, 0.5)] {
            assert!(wide.eval(u, v).dist(s.eval(u, v)) < 1e-12);
        }
    }

    use crate::{
        blend::{fillet, force_rolling},
        boolean::{self, difference, domain::Where},
        check,
        geom::Surface,
        math::{Frame, Point3, Vec2, Vec3},
        measure,
        mesh::{self, MeshOptions},
        primitive::block,
        profile::{NamedSegment, Profile},
        sweep::extrude,
        topo::Brep,
    };

    /// The round's radius.
    const R: f64 = 1.0;

    /// The round's section in the corner of two faces square to each other: the square of side
    /// `R` less the quarter disk, `R²(1 − π/4)`.
    fn area() -> f64 {
        R * R * (1.0 - PI / 4.0)
    }

    /// The section of a round of radius `r` in the corner of two faces square to each other.
    fn area_of(r: f64) -> f64 {
        r * r * (1.0 - PI / 4.0)
    }

    /// What two such rounds crossing square at a corner share, the cube of side `R` in the corner
    /// less the two quarter cylinders: `∫ (R − √(R² − t²))² dt` over `t` in `[0, R]`, which is
    /// `R³(5/3 − π/2)`.
    fn shared() -> f64 {
        R.powi(3) * (5.0 / 3.0 - PI / 2.0)
    }

    /// The result valid and watertight.
    fn sound(b: &Brep) {
        let issues = check::check(b);
        assert!(issues.is_empty(), "{issues:?}");
        let m = mesh::tessellate(b, &MeshOptions::new(0.05, 0.3)).unwrap();
        for s in b.solid_ids() {
            assert!(mesh::report(b, &m, s).watertight());
        }
    }

    /// The largest distance of any point of the faces of feature `w`, at even steps of their
    /// parameters, from the nearest ball `R` round a point of the lines `centres`, each a point
    /// and a unit direction.
    fn off_balls(b: &Brep, centres: &[(Point3, Vec3)]) -> f64 {
        let mut worst = 0.0f64;
        for f in b.face_ids() {
            if !b.face(f).names.iter().any(|n| n.feature == "w") {
                continue;
            }
            for p in super::super::rolling::tool::points_on(b, f) {
                {
                    let off = centres
                        .iter()
                        .map(|&(o, d)| ((p - o).cross(d).norm() - R).abs())
                        .fold(f64::INFINITY, f64::min);
                    worst = worst.max(off);
                }
            }
        }
        worst
    }

    #[test]
    fn a_pocket_floor_s_round_turns_its_inner_corners_and_is_cut_where_a_slot_opens_its_end() {
        // A block 30 × 20 × 10 with a pocket sunk 6 into its top over x in [5, 25], y in [5, 15],
        // and a slot 4 wide through its end wall at x = 5, its floor the pocket's: the floor's rim
        // from one side of the slot round to the other is rounded `R`. At the four inner corners,
        // where the walls close round the groove, the runs run on into the walls and share
        // `shared()` there; at the slot's sides, where the slot's floor edge bends the other way
        // from its corner with the end wall, each end wall's run is cut by the slot's side, square
        // to it, so it ends on its own section.
        let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let body = block(&at, Vec3::new(30.0, 20.0, 10.0), "b").unwrap();
        let p = Vec2::new;
        let sunk = Frame::new(Vec3::new(0.0, 0.0, 4.0), Vec3::Z, Vec3::X).unwrap();
        let pocket = Profile::outline(vec![
            NamedSegment::line(p(5.0, 5.0), p(25.0, 5.0), "front"),
            NamedSegment::line(p(25.0, 5.0), p(25.0, 15.0), "right"),
            NamedSegment::line(p(25.0, 15.0), p(5.0, 15.0), "back"),
            NamedSegment::line(p(5.0, 15.0), p(5.0, 5.0), "left"),
        ]);
        let pocket = extrude(&pocket, &sunk, 7.0, "pocket").unwrap();
        let slot = Profile::outline(vec![
            NamedSegment::line(p(-1.0, 8.0), p(6.0, 8.0), "side"),
            NamedSegment::line(p(6.0, 8.0), p(6.0, 12.0), "in"),
            NamedSegment::line(p(6.0, 12.0), p(-1.0, 12.0), "side"),
            NamedSegment::line(p(-1.0, 12.0), p(-1.0, 8.0), "out"),
        ]);
        let slot = extrude(&slot, &sunk, 7.0, "slot").unwrap();
        let body = difference(&difference(&body, &pocket).unwrap(), &slot).unwrap();
        let walls = ["front", "right", "back", "left"];
        let names: Vec<String> = walls.iter().map(|w| format!("pocket.{w}")).collect();
        let pairs: Vec<(&str, &str)> = names.iter().map(|w| ("pocket.start", w.as_str())).collect();
        force_rolling(true);
        let out = fillet(&body, &pairs, R, "w");
        force_rolling(false);
        let out = out.unwrap();
        sound(&out);
        let z = 4.0 + R;
        let centres = [
            (Point3::new(0.0, 5.0 + R, z), Vec3::X),
            (Point3::new(0.0, 15.0 - R, z), Vec3::X),
            (Point3::new(5.0 + R, 0.0, z), Vec3::Y),
            (Point3::new(25.0 - R, 0.0, z), Vec3::Y),
        ];
        assert!(off_balls(&out, &centres) < 1e-6);
        let edges = 20.0 + 10.0 + 20.0 + (10.0 - 4.0);
        let expected = area() * edges - 4.0 * shared();
        let added = measure::volume(&out) - measure::volume(&body);
        assert!((added - expected).abs() < 1e-6, "{added} {expected}");
    }

    #[test]
    fn a_leaning_rod_s_foot_round_crosses_from_a_plane_wall_onto_a_cylindrical_deck() {
        for r in [0.2, f64::from_bits(0.2_f64.to_bits() - 1)] {
            leaning_rod(r);
        }
    }

    fn leaning_rod(r: f64) {
        // A floor 2 thick with a wall at x ≤ 0 standing on it, the wall's top the cylinder of
        // radius 20 about the line x = −2.5, z = −16 along y, and a rod of radius 1.5 leaning back
        // into the wall through the floor and out above the wall's top, as a boat's rod holder
        // stands at its transom. The rod's foot is rounded 0.2 to all three. Where the rod leaves
        // the wall for its top the chain turns over the wall's convex top edge: the runs cross
        // there, each stopping on the other's wall, the top cut by its own cylinder. Every point
        // of the round lies on a ball of the round's radius touching the rod and one of the three.
        let p = Vec2::new;
        let (xc, zc, big) = (-2.5f64, -16.0f64, 20.0f64);
        let top_x = |x: f64| zc + (big * big - (x - xc).powi(2)).sqrt();
        // The arc from the wall's top at x = 0 back to x = −5, anticlockwise about its centre.
        let (from, to) = (((0.0 - xc) / big).acos(), ((-5.0 - xc) / big).acos());
        let section = Profile::outline(vec![
            NamedSegment::line(p(-5.0, 0.0), p(20.0, 0.0), "under"),
            NamedSegment::line(p(20.0, 0.0), p(20.0, 2.0), "end"),
            NamedSegment::line(p(20.0, 2.0), p(0.0, 2.0), "floor"),
            NamedSegment::line(p(0.0, 2.0), p(0.0, top_x(0.0)), "wall"),
            NamedSegment::arc(p(xc, zc), big, from, to - from, "top"),
            NamedSegment::line(p(-5.0, top_x(-5.0)), p(-5.0, 0.0), "back"),
        ]);
        let across = Frame::new(
            Vec3::new(0.0, 10.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::X,
        )
        .unwrap();
        let body = extrude(&section, &across, 20.0, "b").unwrap();
        let lean = Vec3::new(-0.28, 0.0, 0.96).unit().unwrap();
        let foot = Point3::new(0.74, 0.0, 0.5);
        let axis = Frame::from_axis(foot, lean).unwrap();
        let rod = crate::primitive::cylinder(&axis, 1.5, 14.0, "rod").unwrap();
        let body = crate::boolean::union(&body, &rod).unwrap();
        let pairs = [
            ("rod.side", "b.floor"),
            ("rod.side", "b.wall"),
            ("rod.side", "b.top"),
        ];
        force_rolling(true);
        let out = fillet(&body, &pairs, r, "w");
        force_rolling(false);
        let out = out.unwrap();
        sound(&out);
        // Each point of the round, its ball's centre the round's radius along its normal, either
        // way: that centre is 1.5 + r from the rod's axis, and r from the floor, the wall or the
        // top's cylinder, outside it.
        let off_rod = |c: Point3| ((c - foot).cross(lean).norm() - (1.5 + r)).abs();
        let off_walls = |c: Point3| {
            let floor = (c.z - 2.0 - r).abs();
            let wall = (c.x - r).abs();
            let top = ((c.x - xc).hypot(c.z - zc) - (big + r)).abs();
            floor.min(wall).min(top)
        };
        let mut worst = 0.0f64;
        let mut faces = 0;
        for f in out.face_ids() {
            if !out.face(f).names.iter().any(|n| n.feature == "w") {
                continue;
            }
            let surface = &out.face(f).surface;
            let Surface::Nurbs(s) = surface else {
                continue;
            };
            faces += 1;
            let ((u0, u1), (v0, v1)) = s.domain();
            for i in 0..=16 {
                for j in 0..=8 {
                    let (u, v) = (
                        u0 + (u1 - u0) * i as f64 / 16.0,
                        v0 + (v1 - v0) * j as f64 / 8.0,
                    );
                    let (q, n) = (surface.eval(u, v), surface.normal(u, v));
                    let off = [q + n * r, q - n * r]
                        .into_iter()
                        .map(|c| off_rod(c).max(off_walls(c)))
                        .fold(f64::INFINITY, f64::min);
                    worst = worst.max(off);
                }
            }
        }
        assert!(faces > 0);
        assert!(worst < 1e-6, "{worst}");
        // The round adds material at the rod's foot.
        assert!(measure::volume(&out) > measure::volume(&body));
    }

    #[test]
    fn a_block_s_top_rim_passes_the_slight_corners_where_its_end_wall_meets_its_rounds() {
        // A block like a boat's gunwale. Its top is flat at height 3 for |y| ≤ 5.085 and either
        // side falls away as the cylinder of radius 30 about the line y = ±5.085, z = −27 along
        // x, meeting the flat tangentially. Its plan is near the rectangle 20 by 16 with its
        // corners rounded 3, but the east corners' rounds turn 2.4° short of a quarter turn
        // each, and the east wall, a plane, meets them at convex corners of 2.4°, 0.04 past the
        // top's joins, as a boat's transom meets the rounds of its sides. The top rim is rounded
        // 0.5 by the rolling ball. At the slight corners the chain all but runs on: the runs pass
        // each other there, each run on only as far as the plane halving the corner, beyond
        // which the other's ball cuts deeper, its ball rolling on its own surfaces continued.
        // Every point of the round, as trimmed, lies on a ball of the round's radius touching
        // the top and a wall.
        let r = 0.5;
        let p = Vec2::new;
        let (yj, top, rt) = (5.085f64, 3.0f64, 30.0f64);
        let z_end = top - rt + (rt * rt - (10.0 - yj).powi(2)).sqrt();
        let from = ((10.0 - yj) / rt).acos();
        let section = Profile::outline(vec![
            NamedSegment::line(p(-10.0, 0.0), p(10.0, 0.0), "under"),
            NamedSegment::line(p(10.0, 0.0), p(10.0, z_end), "end"),
            NamedSegment::arc(p(yj, top - rt), rt, from, PI / 2.0 - from, "top"),
            NamedSegment::line(p(yj, top), p(-yj, top), "top"),
            NamedSegment::arc(p(-yj, top - rt), rt, PI / 2.0, PI / 2.0 - from, "top"),
            NamedSegment::line(p(-10.0, z_end), p(-10.0, 0.0), "back"),
        ]);
        let along = Frame::new(Vec3::new(-2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let block = extrude(&section, &along, 24.0, "s").unwrap();
        let kink = 2.4f64.to_radians();
        let xe = 17.0 + 3.0 * kink.cos();
        let ye = 5.0 + 3.0 * kink.sin();
        let plan = Profile::outline(vec![
            NamedSegment::line(p(3.0, -8.0), p(17.0, -8.0), "side"),
            NamedSegment::arc(p(17.0, -5.0), 3.0, -PI / 2.0, PI / 2.0 - kink, "side"),
            NamedSegment::line(p(xe, -ye), p(xe, ye), "east"),
            NamedSegment::arc(p(17.0, 5.0), 3.0, kink, PI / 2.0 - kink, "side"),
            NamedSegment::line(p(17.0, 8.0), p(3.0, 8.0), "side"),
            NamedSegment::arc(p(3.0, 5.0), 3.0, PI / 2.0, PI / 2.0, "side"),
            NamedSegment::line(p(0.0, 5.0), p(0.0, -5.0), "side"),
            NamedSegment::arc(p(3.0, -5.0), 3.0, PI, PI / 2.0, "side"),
        ]);
        let up = Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let prism = extrude(&plan, &up, 6.0, "p").unwrap();
        let body = crate::boolean::intersection(&block, &prism).unwrap();
        force_rolling(true);
        let out = fillet(&body, &[("s.top", "p.side"), ("s.top", "p.east")], r, "w");
        force_rolling(false);
        let out = out.unwrap();
        sound(&out);
        // A ball's centre is `r` under the top, flat or round, and `r` in from a wall: a flat
        // one or a corner's round.
        let off_top = |c: Point3| {
            if c.y.abs() <= yj {
                (c.z - (top - r)).abs()
            } else {
                ((c.y.abs() - yj).hypot(c.z - (top - rt)) - (rt - r)).abs()
            }
        };
        let off_wall = |c: Point3| {
            let flat = [c.x - r, xe - r - c.x, c.y + 8.0 - r, 8.0 - r - c.y]
                .into_iter()
                .map(f64::abs)
                .fold(f64::INFINITY, f64::min);
            let corners = [(17.0, -5.0), (17.0, 5.0), (3.0, 5.0), (3.0, -5.0)]
                .into_iter()
                .map(|(x, y)| ((c.x - x).hypot(c.y - y) - (3.0 - r)).abs())
                .fold(f64::INFINITY, f64::min);
            flat.min(corners)
        };
        let mut worst = 0.0f64;
        let mut faces = 0;
        for f in out.face_ids() {
            if !out.face(f).names.iter().any(|n| n.feature == "w") {
                continue;
            }
            let surface = &out.face(f).surface;
            let Surface::Nurbs(s) = surface else {
                continue;
            };
            faces += 1;
            let ((u0, u1), (v0, v1)) = s.domain();
            let trim = boolean::face_domain(&out, f);
            for i in 0..=32 {
                for j in 0..=8 {
                    let (u, v) = (
                        u0 + (u1 - u0) * i as f64 / 32.0,
                        v0 + (v1 - v0) * j as f64 / 8.0,
                    );
                    let (q, n) = (surface.eval(u, v), surface.normal(u, v));
                    // Only the face as trimmed: its run on past a corner is cut away.
                    if !matches!(trim.locate(q), Where::Inside(_)) {
                        continue;
                    }
                    let off = [q + n * r, q - n * r]
                        .into_iter()
                        .map(|c| off_top(c).max(off_wall(c)))
                        .fold(f64::INFINITY, f64::min);
                    worst = worst.max(off);
                }
            }
        }
        assert!(faces > 0);
        assert!(worst < 1e-6, "{worst}");
        // The round takes material away, less than its section all round the rim.
        let taken = measure::volume(&body) - measure::volume(&out);
        let rim = 28.0 + 12.0 * PI + 2.0 * ye;
        assert!(taken > 0.0 && taken < 1.1 * area_of(r) * rim, "{taken}");
    }

    #[test]
    fn an_l_block_s_top_rim_crosses_its_inner_corner_as_an_eave_turned_inside_out() {
        // An L-shaped block 10 high, its plan the square of side 20 less the square of side 10 at
        // one corner, its top rim rounded `R` by the rolling ball. At its five outer corners the
        // runs carry on into the air past each other's walls and are cut one after the other:
        // what both would take there they share, `shared()`. At its inner corner, where its walls
        // meet at a concave edge, each run stops on the plane of the other's wall, and what both
        // take past both walls, within the material behind the corner, is taken as well: the
        // same `shared()` again, as an eave's corner fills it under a house's convex corner.
        let at = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let p = Vec2::new;
        let outline = Profile::outline(vec![
            NamedSegment::line(p(0.0, 0.0), p(20.0, 0.0), "s"),
            NamedSegment::line(p(20.0, 0.0), p(20.0, 10.0), "s"),
            NamedSegment::line(p(20.0, 10.0), p(10.0, 10.0), "s"),
            NamedSegment::line(p(10.0, 10.0), p(10.0, 20.0), "s"),
            NamedSegment::line(p(10.0, 20.0), p(0.0, 20.0), "s"),
            NamedSegment::line(p(0.0, 20.0), p(0.0, 0.0), "s"),
        ]);
        let body = extrude(&outline, &at, 10.0, "l").unwrap();
        force_rolling(true);
        let out = fillet(&body, &[("l.end", "l.s")], R, "w");
        force_rolling(false);
        let out = out.unwrap();
        sound(&out);
        let z = 10.0 - R;
        let mut centres = Vec::new();
        for (o, d) in [
            (p(0.0, 0.0), p(1.0, 0.0)),
            (p(20.0, 0.0), p(0.0, 1.0)),
            (p(20.0, 10.0), p(-1.0, 0.0)),
            (p(10.0, 10.0), p(0.0, 1.0)),
            (p(10.0, 20.0), p(-1.0, 0.0)),
            (p(0.0, 20.0), p(0.0, -1.0)),
        ] {
            // In from the wall, to the left of its direction round the plan.
            let q = o + p(-d.y, d.x) * R;
            centres.push((Point3::new(q.x, q.y, z), Vec3::new(d.x, d.y, 0.0)));
        }
        assert!(off_balls(&out, &centres) < 1e-6);
        let perimeter = 80.0;
        let expected = area() * perimeter - 5.0 * shared() + shared();
        let taken = measure::volume(&body) - measure::volume(&out);
        assert!((taken - expected).abs() < 1e-6, "{taken} {expected}");
    }

    #[test]
    fn a_rim_round_up_a_boss_foot_is_refused_where_its_balls_pass_behind_the_boss_axis() {
        // A boss of radius 3.75 whose axis stands 1.75 behind the block's front, its foot rounded
        // 2 first; the front rim's round of 2 then runs up the foot's round to the boss. The
        // balls' centres run 2 behind the front, behind the boss's axis, and near the boss each
        // section dips into its cylinder and comes out again beside the foot's round.
        let r = 2.0;
        let base = block(&Frame::WORLD, Vec3::new(37.0, 17.0, 17.0), "base").unwrap();
        let at = Frame::WORLD.translated(Vec3::new(17.0, 1.75, 16.0));
        let boss = crate::primitive::cylinder(&at, 3.75, 5.0, "boss").unwrap();
        let body = boolean::union(&base, &boss).unwrap();
        let foot = measure::edge_at(&body, Vec3::new(17.0, 5.5, 17.0))
            .unwrap()
            .0;
        let body = crate::blend::fillet_edges(&body, &[foot], r, "foot").unwrap();
        let front = measure::edge_at(&body, Vec3::new(28.0, 0.0, 17.0))
            .unwrap()
            .0;
        let edges = [front];
        let (apart, names, skip) = super::super::apart_names(&body, &edges).unwrap();
        let names: Vec<super::super::EdgeName> = names
            .iter()
            .map(|(a, b)| super::super::EdgeName { a, b, exact: true })
            .collect();
        let rim = super::super::Rims::RIDE;
        let pairs = super::super::Pairs(
            &names,
            super::super::CHAIN_ANGLE,
            rim,
            super::super::Corner::Either,
        );
        let picked = super::super::pick(&apart, pairs, &skip, false).unwrap();
        assert_eq!(picked.len(), 2, "the rim runs on up the foot's round");
        let kind = super::super::Kind::Fillet { radius: r };
        let out = super::blend(
            &crate::ctx::Ctx::NONE,
            &apart,
            &picked,
            &[0, 1],
            r,
            kind,
            rim,
            "f",
        );
        assert!(matches!(out, Err(crate::Error::Unsupported(_))), "{out:?}");
    }
}
