//! Chamfers and fillets on solid edges. [`fillet_with`] and [`chamfer_with`] take settings and
//! select by name or id. With the default settings, `fillet` and `chamfer` pick every
//! edge where the surfaces of two named faces meet; the `_named` forms take [`EdgeName`]s, which
//! can also pick only where the faces carrying the names meet; the `_edges` forms take the edges
//! themselves. The shaped blends (`shaped`) take edges or faces.
//!
//! Every form runs on from each edge it is given into every edge that continues it within the chain
//! angle (5° by default), over a face the two share and with the same convexity, and so round the
//! whole chain: tangent, or kinked that slightly. At such a kink the two pieces meet as at the
//! corner of two edges named together.
//!
//! A blend's material is the region between the edge and the blend face: a prism along a straight
//! edge, or a ring (whole or a sector) about a circular one, of the cross-section that the two
//! faces and the chamfer line or fillet arc bound, swept into a tool solid whose sides lie on the
//! two faces, so the blend surface's tangent contact lies on the tool's own edges. The tools' blend
//! faces are sewn into the body (`sew`); where they do not close up that way each region is cut
//! away at a convex edge and added at a concave one with the kernel's booleans instead. Where
//! every piece ends square, on a plane or at a corner with one other piece, no tool is made at
//! all: each blend face is built outright, trimmed where it ends ([`strip`]), and sewn.
//!
//! Each piece ends where its edge does. Pieces whose edges continue each other tangentially share
//! their end section exactly; two pieces that meet at a corner of one face, mirror images of each
//! other in a plane that mirrors that face onto itself (two walls on a plate, or on a ball about a
//! point of that plane), are trimmed on it, where their surfaces cross; two convex pieces at a
//! corner each leaves through the other's wall into air run on through it, and their crease is
//! where the two cuts meet; two pieces across a sharp edge between plane walls, which no plane
//! mirrors, cross on a curve of their own, from where their contacts on the shared face meet to
//! where the lower piece's contact on its wall meets the other's surface ([`strip`]); two convex
//! pieces across a concave edge between walls that are not both planes (a block's side against
//! a cylinder's wall) cross the same way where both come to that edge at one point; a piece
//! whose edge runs into one other face is extended past it and
//! trimmed by that face's surface, and by the faces past any short edge its contact runs beyond
//! (`run`); on a curved
//! face met at a glancing angle it runs on only until that surface takes in its whole section, or,
//! where its edge runs on tangentially into the face's own rounded edge, stops at its vertex and is
//! cut back by that surface carried on past the face; a piece round a circular edge that leaves
//! the plane it ends on along its tangent stops at its vertex the same way, cut back by that
//! plane carried on past the face. A
//! concave piece whose strip is wider than its face runs over the face's convex edge and is
//! trimmed by the face past it. A fillet wider than a plane face that runs on tangentially into
//! the next rolls on over the edge between them: along a straight edge beside a cylinder along
//! it, its section is the ball against that cylinder, with the plane's strip and the cylinder's
//! out to the contact for its side ([`Onto`]), and the piece is added or cut as a tool; where no
//! one section holds all along, the rolling ball follows the contact ([`rolling`]). Two such
//! pieces, or one and a piece that fits its face, cross past the sharp edge between their walls
//! as two that fit do, each section carried on into the body there, since the faces they touch
//! past the corner are no longer one. A fillet whose edge runs out to the end of a round made
//! earlier, across such an edge, crosses it the same way: the earlier round is given its section
//! again from its own cylinder ([`Earlier`]). Three or more fillets meeting at a corner of planes, or three at a
//! corner where some of the faces are cylinders, cones, spheres or tori, close with the sphere
//! touching them all, the rolling ball's corner (Rossignac and Requicha 1984), or where no one ball
//! touches four planes, with two such corners and a round between them ([`ridge`]). Where
//! the balls at an edge's two ends take the whole edge, as a plate's full round does, the edge has
//! no piece and the two corners meet on the section through both balls' centre. Balls within the
//! tolerance of that take it too: the strip left between them, or their overlap, is no wider than
//! two points the kernel holds to be one, so the fillet is built at the radius, within the
//! tolerance of the one asked for, at which the balls' centres are one point. Three or more
//! chamfers close with the plane through the points where their contact lines cross.

mod options;
pub use options::*;
pub(crate) mod shaped;

pub use shaped::{
    chamfer_distances, fillet_conic, fillet_conic_two_edges, fillet_faces, fillet_g2, fillet_radii,
    fillet_section, fillet_setback, fillet_setback_g2, fillet_variable, full_round,
};
pub use shaped::{chamfer_variable, fillet_variable_section};

use crate::hash::HashMap;
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

mod behind;
mod corner;
mod flat_corner;
mod mixed;
mod ridge;
mod saddle;
mod saddle_patch;
#[cfg(test)]
#[cfg(test)]
pub(crate) use saddle::corner as saddle_corner;
mod over_rounds;
mod past_round;
mod prism;
mod rim;
mod rolled_cross;
mod rolled_into;
mod rolled_mixed;
mod rolling;
mod run;
mod sew;
mod strip;
pub(crate) mod twins;

use crate::pick::faces_named;
use crate::{
    Error, Result, boolean, check,
    ctx::Ctx,
    error::invalid,
    geom::{Curve, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep, tol,
    topo::{
        Brep, CoedgeId, CoedgeSpec, Edge, EdgeId, FaceId, FaceName, Facts, OnFace, PCurve, VertexId,
    },
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Kind {
    /// Setback `setback[k]` along the edge's face `k`, face 0 the one carrying a pair's first name,
    /// each measured from the edge in the section as `measure` says.
    Chamfer { setback: [f64; 2], measure: Measure },
    /// Constant `radius`, tangent to both faces.
    Fillet { radius: f64 },
}

impl Kind {
    fn face_name(self, feature: &str, pair: usize) -> FaceName {
        match self {
            Kind::Chamfer { .. } => FaceName::new(feature, format!("bevel_{pair}")),
            Kind::Fillet { .. } => FaceName::new(feature, format!("round_{pair}")),
        }
    }
}

/// One edge pair of a blend: the faces named `a` and `b` (as `feature.face`). It picks every edge
/// where a face on `a`'s surface meets one on `b`'s, or with `exact` only where the faces carrying
/// those names meet, so a pair on two surfaces that meet more than once picks one of the edges.
#[derive(Clone, Copy, Debug)]
pub struct EdgeName<'a> {
    pub a: &'a str,
    pub b: &'a str,
    pub exact: bool,
}

fn by_surface<'a>(pairs: &[(&'a str, &'a str)]) -> Vec<EdgeName<'a>> {
    pairs
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: false })
        .collect()
}

/// Chamfers every edge where a face named `pairs[i].0` meets one named `pairs[i].1` (names as
/// `feature.face`), in one operation; the bevel faces are `<feature>.bevel_<i>`. Each distance is
/// the straight distance from the edge, in the plane square to it, to the bevel's line on the
/// face. Along a tangent chain with an edge no constant section sweeps (an ellipse, a spline), the
/// bevel is swept square to the chain and fitted within a tenth of the linear tolerance.
pub fn chamfer(body: &Brep, pairs: &[(&str, &str)], distance: f64, feature: &str) -> Result<Brep> {
    twins::chamfer(&Ctx::NONE, body, pairs, distance, feature)
}

/// [`chamfer`] of the edges `pairs` name.
pub fn chamfer_named(
    body: &Brep,
    pairs: &[EdgeName],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_named(&Ctx::NONE, body, pairs, distance, feature)
}

/// A chamfer of the edges `pairs` name set back `along_a` on each pair's face `a` and `along_b`
/// on its face `b`.
pub fn chamfer_two_named(
    body: &Brep,
    pairs: &[EdgeName],
    along_a: f64,
    along_b: f64,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_two_named(&Ctx::NONE, body, pairs, along_a, along_b, feature)
}

fn chamfer_two_named_in(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    along_a: f64,
    along_b: f64,
    feature: &str,
) -> Result<Brep> {
    blend(
        ctx,
        body,
        pairs,
        Kind::Chamfer {
            setback: [along_a, along_b],
            measure: Measure::Straight,
        },
        feature,
    )
}

/// Fillets every edge where a face named `pairs[i].0` meets one named `pairs[i].1`, in one
/// operation; the round faces are `<feature>.round_<i>` and a vertex blend `<feature>.corner`.
/// Two rounds meeting across a sharp edge form a miter. For a swept corner across an edge
/// of opposite convexity use [`fillet_with`] and [`CornerOther::Sweep`].
pub fn fillet(body: &Brep, pairs: &[(&str, &str)], radius: f64, feature: &str) -> Result<Brep> {
    twins::fillet(&Ctx::NONE, body, pairs, radius, feature)
}

/// [`fillet`] of `edges` themselves, each between two faces. Every face keeps its names.
/// The rounds of `edges[i]` and its chain, up to another pick's, are `<feature>.round_<i>`.
pub fn fillet_edges(body: &Brep, edges: &[EdgeId], radius: f64, feature: &str) -> Result<Brep> {
    twins::fillet_edges(&Ctx::NONE, body, edges, radius, feature)
}

pub(crate) fn fillet_edges_in(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    let kind = Kind::Fillet { radius };
    blend_edges(
        ctx,
        body,
        edges,
        CHAIN_ANGLE,
        (Rims::RIDE, Corner::Either),
        kind,
        feature,
    )
}

/// [`fillet_edges_in`], refusing where its ball cannot ride a rim if `fallback` says so.
fn fillet_edges_falling(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    fallback: Fallback,
    feature: &str,
) -> Result<Brep> {
    let rims = Rims {
        fallback,
        ..Rims::RIDE
    };
    let kind = Kind::Fillet { radius };
    blend_edges(
        ctx,
        body,
        edges,
        CHAIN_ANGLE,
        (rims, Corner::Either),
        kind,
        feature,
    )
}

/// [`chamfer`] of `edges` themselves, each between two faces, set back `distance` on both.
/// The bevels of `edges[i]` and its chain, up to another pick's, are `<feature>.bevel_<i>`.
pub fn chamfer_edges(body: &Brep, edges: &[EdgeId], distance: f64, feature: &str) -> Result<Brep> {
    twins::chamfer_edges(&Ctx::NONE, body, edges, distance, feature)
}

fn chamfer_edges_in(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    let kind = Kind::Chamfer {
        setback: [distance; 2],
        measure: Measure::Straight,
    };
    blend_edges(
        ctx,
        body,
        edges,
        CHAIN_ANGLE,
        (Rims::RIDE, Corner::Either),
        kind,
        feature,
    )
}

fn blend_edges(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    chain_angle: f64,
    (rim, corner): (Rims, Corner),
    kind: Kind,
    feature: &str,
) -> Result<Brep> {
    let (apart, names, skip) = apart_names(body, edges)?;
    let names: Vec<EdgeName> = names
        .iter()
        .map(|(a, b)| EdgeName { a, b, exact: true })
        .collect();
    let pairs = Pairs(&names, chain_angle, rim, corner);
    let out = blend_with(ctx, &apart, pairs, &skip, kind, feature, &[])
        .map_err(|e| own_error(body, e))?;
    Ok(own_names(body, out))
}

/// A chamfer of `edge` itself set back `along_first` on the side of face `first`, as in
/// [`Edges::OnFace`], and `along_other` on the other side.
pub fn chamfer_two_edges(
    body: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_two_edges(
        &Ctx::NONE,
        body,
        edge,
        first,
        along_first,
        along_other,
        feature,
    )
}

/// The one edge calls, whose errors name the distance as each call does.
fn chamfer_edge_in(
    ctx: &Ctx,
    body: &Brep,
    edge: EdgeId,
    first: FaceId,
    size: ChamferSize,
    feature: &str,
) -> Result<Brep> {
    let what = match size {
        ChamferSize::DistanceAngle { angle, .. }
            if !(angle > tol::ANGULAR && angle < PI - tol::ANGULAR) =>
        {
            return invalid("a chamfer's angle must lie strictly between 0 and a half turn");
        }
        ChamferSize::DistanceAngle { .. } => "distance",
        _ => "first distance",
    };
    let why = format!(
        "the face a chamfer's {what} lies on must be one of the edge's, or one beside the \
         tangent chain it runs round"
    );
    let edges = [edge];
    let apart = on_face(body, &edges, first, CHAIN_ANGLE, &why)?;
    chamfer_apart(
        ctx,
        body,
        apart,
        size,
        CHAIN_ANGLE,
        (Corner::Either, Measure::Straight),
        feature,
    )
}

/// Order each pair with the side of `first` first. Follow one edge at a time here: two
/// edges between the same faces need not lead to the same wall.
fn on_face<'a>(
    body: &Brep,
    edges: &'a [EdgeId],
    first: FaceId,
    chain_angle: f64,
    why: &str,
) -> Result<Apart<'a>> {
    let mut names = Vec::with_capacity(edges.len());
    for pk in Edges::Ids(edges).selected(body)? {
        let faces = pk.faces;
        let Some(k) = chain_side(body, pk, first, chain_angle) else {
            return invalid(why);
        };
        names.push(apart_pair(faces[k], faces[1 - k]));
    }
    let skip = Skip {
        given: edges,
        on_face: true,
        first: None,
    };
    Ok((named_apart(body), names, skip))
}

/// The side of the edge that runs on to `first`, or that `first` is the rest of ([`split_wall`]).
/// The shared face keeps its side at each turn.
fn chain_side(body: &Brep, pk: Picked, first: FaceId, chain_angle: f64) -> Option<usize> {
    let side = |p: &Picked| p.faces.iter().position(|&f| f == first);
    let coedges = pk.coedges;
    side(&pk)
        .or_else(|| run_on(body, vec![pk], chain_angle).iter().find_map(side))
        .or_else(|| {
            let [a, b] = coedges.map(|rim| split_wall(body, rim, first));
            (a != b).then_some(usize::from(b))
        })
}

fn chamfer_apart(
    ctx: &Ctx,
    body: &Brep,
    (apart, names, skip): Apart,
    size: ChamferSize,
    chain_angle: f64,
    (corner, measure): (Corner, Measure),
    feature: &str,
) -> Result<Brep> {
    let names: Vec<_> = names
        .iter()
        .map(|(a, b)| EdgeName { a, b, exact: true })
        .collect();
    let pairs = Pairs(&names, chain_angle, Rims::RIDE, corner);
    let result = match size {
        ChamferSize::DistanceAngle { distance, angle } => {
            angled(ctx, &apart, pairs, &skip, distance, angle, feature)
        }
        ChamferSize::Two(a, b) => {
            let kind = Kind::Chamfer {
                setback: [a, b],
                measure,
            };
            blend_with(ctx, &apart, pairs, &skip, kind, feature, &[])
        }
        ChamferSize::Distance(_) => return invalid("a symmetric chamfer takes no first face"),
    };
    result
        .map(|out| own_names(body, out))
        .map_err(|e| own_error(body, e))
}

/// Whether `first` is the rest of `rim`'s wall, across a split from an end of `rim`: on the same
/// surface and facing the same way along the split.
fn split_wall(body: &Brep, rim: CoedgeId, first: FaceId) -> bool {
    let wall = body.coedge_face(rim);
    let ends = [body.coedge_start(rim), body.coedge_end(rim)];
    let is_split = |&c: &CoedgeId| {
        let edge = body.edge(body.coedge(c).edge);
        let Some(curve) = &edge.curve else {
            return false;
        };
        let (lo, hi) = edge.range;
        ends.iter().any(|&v| v == edge.start || v == edge.end)
            && body.partner(c).map(|d| body.coedge_face(d)) == Some(first)
            && (0..=4).all(|i| {
                let p = curve.eval(lo + (hi - lo) * (i as f64 / 4.0));
                tangent(outward(body, wall, p), outward(body, first, p))
            })
    };
    boolean::same_domain(&body.face(wall).surface, &body.face(first).surface)
        && body.lp(body.coedge(rim).lp).coedges.iter().any(is_split)
}

/// A chamfer of `edge` itself set back `distance` on the side of `first`, as in [`Edges::OnFace`],
/// whose bevel leaves that face at `angle` (radians) to it, turned back toward the edge, in the
/// section square to the edge, and runs to where it first meets the other face. It is the chamfer
/// of two distances whose second is the straight distance from the edge to that point. Along a
/// tangent chain with an edge no constant section sweeps (an ellipse, a spline), that second
/// distance runs with the faces' angle, and the bevel is swept square to the chain and fitted
/// within a tenth of the linear tolerance.
pub fn chamfer_distance_angle(
    body: &Brep,
    edge: EdgeId,
    first: FaceId,
    distance: f64,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_distance_angle(&Ctx::NONE, body, edge, first, distance, angle, feature)
}

fn angled(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    distance: f64,
    angle: f64,
    feature: &str,
) -> Result<Brep> {
    if !(distance.is_finite() && distance > tol::LINEAR) {
        return invalid("a blend's size must be positive");
    }
    let mut seeds = named(body, pairs.0, skip, true)?;
    // The walk takes one link at a time from each pick. Break ties by edge id, keeping
    // the caller's indices on the bevels.
    seeds.sort_unstable_by_key(|pk| pk.edge);
    let n = seeds.len();
    let mut seed: Vec<_> = (0..n).collect();
    let picked = follow(body, seeds, skip, pairs.1, |i| seed.push(seed[i]));
    let sections: Vec<_> = picked.iter().map(|pk| section(body, pk)).collect();
    // A chain no constant section sweeps takes the bevel at the angle in each plane square to it,
    // as [`blend_settled`] sends it to the rolling ball's machinery.
    if rolling_forced()
        || sections
            .iter()
            .any(|s| matches!(s, Err(Error::Unsupported(_))))
    {
        let kind = Kind::Chamfer {
            setback: [distance; 2],
            measure: Measure::Straight,
        };
        let names: Vec<BTreeSet<FaceName>> = picked
            .iter()
            .map(|pk| {
                pk.pairs
                    .iter()
                    .map(|&p| kind.face_name(feature, p))
                    .collect()
            })
            .collect();
        let shape = rolling::Shape::Angled { distance, angle };
        return rolling::swept(ctx, body, &picked, shape, None, &names, &[], pairs.2);
    }
    // Each edge picked sets the second distance for its whole chain.
    let mut others: Vec<f64> = Vec::new();
    let sections = sections.into_iter().collect::<Result<Vec<_>>>()?;
    let mut group = Vec::with_capacity(picked.len());
    for s in &sections[..n] {
        let other = bevel_reach(s, distance, angle)?;
        let near = |r: &f64| (r - other).abs() <= tol::LINEAR;
        group.push(others.iter().position(near).unwrap_or_else(|| {
            others.push(other);
            others.len() - 1
        }));
    }
    for &k in &seed[n..] {
        group.push(group[k]);
    }
    let kind = |g: usize| Kind::Chamfer {
        setback: [distance, others[g]],
        measure: Measure::Straight,
    };
    if others.len() > 1 {
        // Cut alone, a bevel stops at the next one's wall unless their corner is convex.
        let mut concave = sections.iter().any(|s| !s.convex);
        let mut at = HashMap::default();
        for (pk, &g) in picked.iter().zip(&group) {
            let e = body.edge(pk.edge);
            concave |= [e.start, e.end].into_iter().any(|v| {
                *at.entry(v).or_insert(g) != g
                    && body
                        .coedge_ids()
                        .any(|c| body.coedge_start(c) == v && run::convex(body, c) != Some(true))
            });
        }
        if concave {
            return Err(Error::Unsupported(
                "a chamfer of unequal reaches at a concave edge".into(),
            ));
        }
        let outlines = (sections.iter().zip(&group))
            .map(|(s, &g)| outline(s, kind(g)))
            .collect::<Result<Vec<_>>>()?;
        check_apart(body, &picked, &sections, &outlines)?;
    }
    // A cut can take another group's edge whole. Cut each group on the original
    // body, then keep what every cut leaves. This would lose a concave bevel's fill.
    let mut out = None;
    for g in 0..others.len() {
        let of = picked.iter().zip(&group).filter(|&(_, &h)| h == g);
        let of = of.map(|(pk, _)| pk.clone()).collect();
        let part = blend_selected(ctx, body, pairs, skip, of, kind(g), feature, &[])?;
        out = Some(match out {
            None => part,
            Some(previous) => boolean::twins::intersection_in(ctx, &previous, &part)?,
        });
    }
    match out {
        Some(out) if out.solid_ids().next().is_some() => Ok(out),
        _ => invalid("the chamfers take the whole solid"),
    }
}

/// The straight distance from the edge to where a bevel set back `distance` on face 0 at `angle`
/// to it first meets face 1, in the section `s`.
fn bevel_reach(s: &Section, distance: f64, angle: f64) -> Result<f64> {
    let p = s.p;
    // Where the bevel leaves face 0, and that face's direction there back toward the edge and its
    // outward normal.
    let (t0, back, normal) = match s.trace[0] {
        Trace::Line => (p + s.m[0] * distance, -s.m[0], s.n[0]),
        Trace::Circle { centre, radius } => {
            let t0 = chord_end(centre, radius, p, s.m[0], distance)?;
            let away = s.n[0].dot(p - centre).signum();
            let normal = unit2(t0 - centre).unwrap_or(s.n[0]) * away;
            let tangent = normal.perp();
            let back = if tangent.dot(p - t0) >= 0.0 {
                tangent
            } else {
                -tangent
            };
            (t0, back, normal)
        }
    };
    // Into the material at a convex edge, into the groove the chamfer fills at a concave one.
    let into = if s.convex { -normal } else { normal };
    let (sin, cos) = angle.sin_cos();
    let turned = |sign: f64| {
        Vec2::new(
            back.x * cos - sign * back.y * sin,
            sign * back.x * sin + back.y * cos,
        )
    };
    let dir = if turned(1.0).dot(into) >= turned(-1.0).dot(into) {
        turned(1.0)
    } else {
        turned(-1.0)
    };
    let hit = match s.trace[1] {
        Trace::Line => {
            // t0 + λ·dir = p + μ·m₁.
            let det = dir.cross(s.m[1]);
            if det.abs() <= tol::ANGULAR {
                None
            } else {
                let lambda = (p - t0).cross(s.m[1]) / det;
                (lambda > tol::LINEAR).then(|| t0 + dir * lambda)
            }
        }
        Trace::Circle { centre, radius } => {
            let w = t0 - centre;
            let (bq, cq) = (w.dot(dir), w.dot(w) - radius * radius);
            let disc = bq * bq - cq;
            (disc >= 0.0)
                .then(|| [-bq - disc.sqrt(), -bq + disc.sqrt()])
                .and_then(|roots| roots.into_iter().find(|&l| l > tol::LINEAR))
                .map(|l| t0 + dir * l)
        }
    };
    match hit {
        Some(t1) if (t1 - p).dot(s.m[1]) > tol::LINEAR => Ok(t1.dist(p)),
        _ => invalid("a chamfer whose bevel does not meet the edge's other face"),
    }
}

/// [`fillet_edges`], told of `spines`: curves the ball's centres run along beside some of
/// the edges, as an offset knows them, so the rolling ball's surface there is the pipe about
/// them, fitted from its exact form ([`Spine`]).
pub(crate) fn fillet_edges_about(
    ctx: &Ctx,
    body: &Brep,
    edges: &[EdgeId],
    radius: f64,
    spines: &[Spine],
    feature: &str,
) -> Result<Brep> {
    let (apart, names, skip) = apart_names(body, edges)?;
    let pairs: Vec<EdgeName> = names
        .iter()
        .map(|(a, b)| EdgeName { a, b, exact: true })
        .collect();
    let out = blend_with(
        ctx,
        &apart,
        Pairs(&pairs, CHAIN_ANGLE, Rims::RIDE, Corner::Either),
        &skip,
        Kind::Fillet { radius },
        feature,
        spines,
    )
    .map_err(|e| own_error(body, e))?;
    Ok(own_names(body, out))
}

/// The curve a fillet's ball centres run along beside one edge: the edge, by its curve and range
/// as they are in the solid filleted, and the spine. An offset moves every face by a distance
/// and rounds each convex edge with a ball of that radius; the ball touching both moved faces has
/// its centre on the edge as it was before the move, so its round is the pipe of that radius about
/// that edge, exactly. The edge is told by its curve and range, which the fillet's surgery copies
/// unchanged to every edge it does not cut.
#[derive(Clone, Debug)]
pub(crate) struct Spine {
    pub along: Curve,
    pub along_range: (f64, f64),
    pub spine: Curve,
    pub spine_range: (f64, f64),
}

/// The feature the faces of a solid are named under while its edges are picked by id.
const APART: &str = "edge";

/// `out`, blended from [`apart_names`]' copy of `body`, with each face's own names in place of
/// the one it was picked by. A design's names may be shared by faces a boolean brought together
/// and would pick more edges than the ones asked for, so the blend runs on names of its own.
fn own_names(body: &Brep, mut out: Brep) -> Brep {
    let own: HashMap<String, &BTreeSet<FaceName>> = body
        .face_ids()
        .map(|f| (format!("f{}", f.index()), &body.face(f).names))
        .collect();
    for f in out.face_ids().collect::<Vec<_>>() {
        let names = out
            .face(f)
            .names
            .iter()
            .flat_map(|n| match own.get(&n.face) {
                Some(own) if n.feature == APART => own.iter().cloned().collect(),
                _ => vec![n.clone()],
            })
            .collect();
        out.set_face_names(f, names);
    }
    out
}

/// `e`, from a blend of [`apart_names`]' copy of `body`, with each face it names by the name it
/// was picked by named as `body` names it, or by its index where it has no name: the names the
/// blend ran on are its own and mean nothing to the caller.
fn own_error(body: &Brep, e: Error) -> Error {
    let labels: HashMap<String, String> = body
        .face_ids()
        .map(|f| (format!("{APART}.f{}", f.index()), face_label(body, f)))
        .collect();
    let own = |m: String| {
        let prefix = format!("{APART}.f");
        let mut out = String::with_capacity(m.len());
        let mut rest = m.as_str();
        while let Some(at) = rest.find(&prefix) {
            out.push_str(&rest[..at]);
            let digits = rest[at + prefix.len()..]
                .bytes()
                .take_while(u8::is_ascii_digit)
                .count();
            let name = &rest[at..at + prefix.len() + digits];
            match labels.get(name) {
                Some(label) if digits > 0 => out.push_str(label),
                _ => out.push_str(name),
            }
            rest = &rest[at + name.len()..];
        }
        out.push_str(rest);
        out
    };
    match e {
        Error::InvalidInput(m) => Error::InvalidInput(own(m)),
        Error::Unsupported(m) => Error::Unsupported(own(m)),
        Error::Numerical(m) => Error::Numerical(own(m)),
        Error::InvalidResult(issues) => Error::InvalidResult(issues.into_iter().map(own).collect()),
        Error::Canceled => Error::Canceled,
    }
}

/// The edges picked by id, `given[i]` with index `i`. Empty for picks by name.
#[derive(Default)]
struct Skip<'a> {
    given: &'a [EdgeId],
    /// Each id specifies which side takes the first distance.
    on_face: bool,
    /// For the picks after a cut, the first pick and the solid it was made in.
    first: Option<(&'a Brep, &'a [Picked])>,
}

impl Skip<'_> {
    /// Which original edge `e` comes from. A cut can shorten one end and extend the other over
    /// a wall it fills. Take the nearest edge between the same faces that still meets `e`.
    fn original(&self, body: &Brep, e: EdgeId) -> Option<EdgeId> {
        let Some((was, _)) = self.first else {
            return Some(e);
        };
        let edge = body.edge(e);
        let curve = edge.curve.as_ref()?;
        let middle = curve.eval(0.5 * (edge.range.0 + edge.range.1));
        let uses = body.edge_uses(e);
        was.edge_ids()
            .filter(|&o| {
                let on =
                    |&c: &CoedgeId| (was.edge_uses(o).iter()).any(|&d| same_face(body, c, was, d));
                uses.iter().all(on)
            })
            .filter_map(|o| {
                let old = was.edge(o);
                let c = old.curve.as_ref()?;
                let t = c.project(middle, old.range.0, old.range.1);
                // A filled wall can also make a new rim across a gap from every old one.
                let p = c.eval(t);
                let u = curve.project(p, edge.range.0, edge.range.1);
                (curve.eval(u).dist(p) <= tol::LINEAR).then(|| (p.dist(middle), o))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, o)| o)
    }

    /// The indices the edge `e` of `body` carries.
    fn own(&self, body: &Brep, e: EdgeId) -> BTreeSet<usize> {
        let Some((_, picked)) = self.first else {
            return (0..self.given.len())
                .filter(|&i| self.given[i] == e)
                .collect();
        };
        self.original(body, e)
            .and_then(|o| picked.iter().find(|pk| pk.edge == o))
            .map_or_else(BTreeSet::new, |pk| pk.pairs.clone())
    }

    /// What is left of the first pick that the walk to `out` missed: a cut can take the whole of
    /// `given[i]` and leave the rest of its chain, between other faces too.
    fn missed(&self, body: &Brep, out: &[Picked]) -> Vec<Picked> {
        let Some((was, picked)) = self.first else {
            return Vec::new();
        };
        let left = |e: EdgeId| {
            let &[c, d] = body.edge_uses(e) else {
                return None;
            };
            picked.iter().find_map(|pk| {
                let coedges = [[c, d], [d, c]]
                    .into_iter()
                    .find(|cs| (0..2).all(|k| same_face(body, cs[k], was, pk.coedges[k])))?;
                (self.original(body, e) == Some(pk.edge)).then(|| Picked {
                    edge: e,
                    pairs: pk.pairs.clone(),
                    faces: coedges.map(|c| body.coedge_face(c)),
                    coedges,
                })
            })
        };
        body.edge_ids()
            .filter(|&e| out.iter().all(|pk| pk.edge != e))
            .filter_map(left)
            .collect()
    }
}

/// Whether the faces of coedge `c` of `a` and `d` of `b` share a name.
fn same_face(a: &Brep, c: CoedgeId, b: &Brep, d: CoedgeId) -> bool {
    let names = &a.face(a.coedge_face(c)).names;
    !names.is_disjoint(&b.face(b.coedge_face(d)).names)
}

type Apart<'a> = (Brep, Vec<(String, String)>, Skip<'a>);

fn apart_pair(a: FaceId, b: FaceId) -> (String, String) {
    let name = |f: FaceId| format!("{APART}.f{}", f.index());
    (name(a), name(b))
}

fn named_apart(body: &Brep) -> Brep {
    let mut apart = body.clone();
    for f in body.face_ids() {
        apart.set_face_names(
            f,
            std::iter::once(FaceName::new(APART, format!("f{}", f.index()))).collect(),
        );
    }
    apart
}

/// `body` with its faces named apart, each edge's pair of names and the edges as picks.
fn apart_names<'a>(body: &Brep, edges: &'a [EdgeId]) -> Result<Apart<'a>> {
    // Each edge's two coedges, the first of each named first. Along a chain the edges' first
    // faces must lie on one side, which the order a face lists its coedges in does not give: so
    // each edge's first is the coedge that starts where its neighbour's first ends, or ends where
    // it starts, carried from edge to edge through each vertex two of the edges meet at.
    let mut uses: Vec<[CoedgeId; 2]> = Vec::with_capacity(edges.len());
    for &e in edges {
        let cs: Vec<CoedgeId> = body
            .coedge_ids()
            .filter(|&c| body.coedge(c).edge == e)
            .collect();
        let [c, d] = cs[..] else {
            return invalid("a filleted edge must lie between two faces");
        };
        if body.coedge_face(c) == body.coedge_face(d) {
            return invalid("a filleted edge must lie between two faces");
        }
        uses.push([c, d]);
    }
    let ends = |e: EdgeId| [body.edge(e).start, body.edge(e).end];
    let mut at: HashMap<VertexId, Vec<usize>> = HashMap::default();
    for (i, &e) in edges.iter().enumerate() {
        for v in ends(e) {
            at.entry(v).or_default().push(i);
        }
    }
    let mut done = vec![false; edges.len()];
    for seed in 0..edges.len() {
        if done[seed] {
            continue;
        }
        done[seed] = true;
        let mut stack = vec![seed];
        while let Some(i) = stack.pop() {
            for v in ends(edges[i]) {
                let [j] = at[&v]
                    .iter()
                    .copied()
                    .filter(|&j| j != i)
                    .collect::<Vec<_>>()[..]
                else {
                    continue;
                };
                if done[j] {
                    continue;
                }
                let first = uses[i][0];
                let leaves = body.coedge_end(first) == v;
                let [c, d] = uses[j];
                let fits = |x: CoedgeId| {
                    if leaves {
                        body.coedge_start(x) == v
                    } else {
                        body.coedge_end(x) == v
                    }
                };
                if !fits(c) && fits(d) {
                    uses[j] = [d, c];
                }
                done[j] = true;
                stack.push(j);
            }
        }
    }
    let names: Vec<(String, String)> = uses
        .iter()
        .map(|&[c, d]| apart_pair(body.coedge_face(c), body.coedge_face(d)))
        .collect();
    let skip = Skip {
        given: edges,
        ..Skip::default()
    };
    Ok((named_apart(body), names, skip))
}

/// [`fillet`] of the edges `pairs` name.
pub fn fillet_named(body: &Brep, pairs: &[EdgeName], radius: f64, feature: &str) -> Result<Brep> {
    twins::fillet_named(&Ctx::NONE, body, pairs, radius, feature)
}

fn fillet_named_in(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    blend(ctx, body, pairs, Kind::Fillet { radius }, feature)
}

/// The names that select the edges, the maximum turn along their chains, how a fillet meets a
/// rim of the other convexity, and how three or more chamfers meet at a corner.
#[derive(Clone, Copy)]
struct Pairs<'a>(&'a [EdgeName<'a>], f64, Rims, Corner);

/// How the ball meets a sharp edge of the other convexity, beside a round or between two.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Rims {
    other: RimOther,
    fallback: Fallback,
    corner_other: CornerOther,
}

impl Rims {
    /// Ride a rim beside a round, cut if that fails, and miter between two rounds.
    const RIDE: Rims = Rims {
        other: RimOther::Ride,
        fallback: Fallback::Cut,
        corner_other: CornerOther::Miter,
    };
}

/// A picked edge: `faces[k]` is the face `coedges[k]` belongs to, `faces[0]` the one carrying the
/// first name of the pairs in `pairs`. An edge reached only by following a tangent chain carries
/// the pairs of the edge it continues.
#[derive(Clone, Debug)]
struct Picked {
    edge: EdgeId,
    pairs: BTreeSet<usize>,
    faces: [FaceId; 2],
    coedges: [CoedgeId; 2],
}

/// How a cross-section sweeps along its edge.
#[derive(Clone, Copy, Debug)]
enum Path {
    /// Along a straight edge: the section is on `frame`'s xy plane, `frame.z` along the edge from
    /// its start, and the edge is `length` long.
    Prism { frame: Frame, length: f64 },
    /// About a circular edge's axis, `axis` through `centre`, from the angle `t0` of `circle`'s
    /// frame through `span`; section `x` is the distance from the axis and `y` the height along it.
    Ring {
        circle: Frame,
        t0: f64,
        span: f64,
        full: bool,
    },
}

impl Path {
    /// The frame whose xy plane holds the section at the edge's start.
    fn frame(&self) -> Frame {
        match *self {
            Path::Prism { frame, .. } => frame,
            Path::Ring { circle, t0, .. } => ring_frame(&circle, t0),
        }
    }

    /// Where the section point `q` lies the fraction `f` of the way along the edge.
    fn place_along(&self, q: Vec2, f: f64) -> Point3 {
        match *self {
            Path::Prism { frame, length } => frame.to_world(Vec3::new(q.x, q.y, f * length)),
            Path::Ring {
                circle, t0, span, ..
            } => circle.origin + circle.radial(t0 + f * span) * q.x + circle.z * q.y,
        }
    }

    /// Where the section point `q` lies at the edge's start (`end` false) or end.
    fn place(&self, q: Vec2, end: bool) -> Point3 {
        match *self {
            Path::Prism { frame, length } => {
                frame.to_world(Vec3::new(q.x, q.y, if end { length } else { 0.0 }))
            }
            Path::Ring {
                circle, t0, span, ..
            } => {
                let a = if end { t0 + span } else { t0 };
                circle.origin + circle.radial(a) * q.x + circle.z * q.y
            }
        }
    }
}

/// The section plane of a ring at angle `a`: `x` radial, `y` along the axis.
fn ring_frame(circle: &Frame, a: f64) -> Frame {
    let x = circle.radial(a);
    Frame {
        origin: circle.origin,
        x,
        y: circle.z,
        z: x.cross(circle.z),
    }
}

/// How a face crosses the section plane: a straight line, or a circle about `centre`.
#[derive(Clone, Copy, Debug)]
enum Trace {
    Line,
    Circle { centre: Vec2, radius: f64 },
}

/// The blend's cross-section: the edge at `p`, face `k` leaving it along the unit `m[k]` with
/// outward normal `n[k]`, on the curve `trace[k]`. Where the blend is wider than face `k`, and the
/// face runs on tangentially into the next, `onto[k]` is where its trace hands over to that
/// face's.
#[derive(Clone, Copy, Debug)]
struct Section {
    path: Path,
    p: Vec2,
    m: [Vec2; 2],
    n: [Vec2; 2],
    trace: [Trace; 2],
    onto: [Option<Onto>; 2],
    convex: bool,
}

/// Where a side's trace runs on tangentially into the next face's, in a section every plane
/// along the edge holds alike: the joint between them, the next face and its trace. A fillet too
/// wide for the side's own face touches that face instead, its ball rolled on over the joint.
#[derive(Clone, Copy, Debug)]
struct Onto {
    joint: Vec2,
    face: FaceId,
    trace: Trace,
}

impl Section {
    /// The trace a fillet touches on side `k`, with a point of it the face's outward normal is
    /// `n[k]` at: the side's own, or the next face's past the joint.
    fn touched(&self, k: usize) -> (Trace, Vec2) {
        match self.onto[k] {
            Some(onto) => (onto.trace, onto.joint),
            None => (self.trace[k], self.p),
        }
    }
}

/// The cross-section's outline, its blend side named `blend`; the chord from the edge to where it
/// leaves each face, and the largest distance of any of its points from the edge.
struct Outline {
    profile: Profile,
    reach: [(Vec2, f64); 2],
    radius: f64,
    /// The section runs out over a face it closes to a point on the axis ([`closing_face`]).
    pole: bool,
}

/// The sides of a section that runs out over a face into air.
const OVER: &str = "over";

/// What one end of a piece does at its edge's vertex.
#[derive(Clone, Copy, Debug, PartialEq)]
enum End {
    /// Stops at the vertex, its end section on a face square to it or on its neighbour's.
    Exact,
    /// A straight piece stops this far short of the vertex, where a sphere corner takes over.
    Short(f64),
    /// Runs past the vertex and is trimmed by a surface through it.
    Trim(Clip),
    /// Run a straight piece through the end wall and cut it on the wall's spline.
    Spline { face: FaceId, sign: f64, run: f64 },
}

/// A surface through a vertex, and the side of it a piece keeps.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Clip {
    /// Keeps the points `x` with `(x − origin)·keep ≥ 0`.
    Plane { origin: Point3, keep: Vec3 },
    /// The cylinder or cone of radius `r0 + slope·h` at height `h` along `axis` from `origin`,
    /// keeping its inside or its outside.
    About {
        origin: Point3,
        axis: Vec3,
        r0: f64,
        slope: f64,
        inside: bool,
    },
}

fn blend(ctx: &Ctx, body: &Brep, pairs: Pairs, kind: Kind, feature: &str) -> Result<Brep> {
    blend_with(ctx, body, pairs, &Skip::default(), kind, feature, &[])
}

/// [`blend`], with optional spines and edges picked by id distinguished even when picked again.
fn blend_with(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    kind: Kind,
    feature: &str,
    spines: &[Spine],
) -> Result<Brep> {
    let size = match kind {
        Kind::Chamfer { setback, .. } => setback[0].min(setback[1]),
        Kind::Fillet { radius } => radius,
    };
    if !(size.is_finite() && size > tol::LINEAR) {
        return invalid("a blend's size must be positive");
    }
    let picked = pick(body, pairs, skip, true)?;
    if let Kind::Fillet { radius } = kind
        && pairs.2.other == RimOther::Extend
    {
        let sized: Vec<(&Picked, Kind)> = picked.iter().map(|pk| (pk, kind)).collect();
        let (rims, left) = rims_passed(body, &sized);
        // Picked again on the padded body as after any cut, by what the first pick found.
        let again = &Skip {
            first: (!skip.given.is_empty()).then_some((body, &picked)),
            ..*skip
        };
        let round = |padded: &Brep| {
            let edges = pick(padded, pairs, again, false)?;
            blend_selected(ctx, padded, pairs, again, edges, kind, feature, spines)
        };
        let made = if rims.is_empty() {
            blend_selected(
                ctx,
                body,
                pairs,
                skip,
                picked.clone(),
                kind,
                feature,
                spines,
            )
        } else {
            blend_extended(ctx, body, &rims, &sized, radius, feature, round)
        };
        return match made {
            // A rim no pad runs its face on past is left to the ball rolled on that face's own
            // surface ([`rolled_into`]), which not every chain takes.
            Err(Error::Unsupported(why)) if left && !why.contains("rim_other") => {
                Err(Error::Unsupported(format!(
                    "blend setting rim_other: extend past a rim of a face that is no plane, \
                     cylinder, cone, sphere or torus: {why}"
                )))
            }
            made => made,
        };
    }
    if let Kind::Fillet { radius } = kind
        && spines.is_empty()
        && picked.len() == body.edge_ids().count()
        && body
            .face_ids()
            .all(|f| matches!(body.face(f).surface, Surface::Plane(_)))
    {
        let picks: HashMap<_, _> = picked.iter().map(|pk| (pk.edge, &pk.pairs)).collect();
        if picks.len() == picked.len() {
            return blend_selected(
                ctx,
                body,
                pairs,
                skip,
                picked.clone(),
                kind,
                feature,
                spines,
            )
            .or_else(|e| match e {
                Error::Unsupported(_) => {
                    crate::edit::rounded_past_faces(ctx, body, radius, feature, |edge| {
                        picks[&edge]
                            .iter()
                            .map(|&p| kind.face_name(feature, p))
                            .collect()
                    })
                    .map_err(crate::error::unless_canceled(e))
                }
                _ => Err(e),
            });
        }
    }
    blend_selected(ctx, body, pairs, skip, picked, kind, feature, spines)
}

/// The rims the strips of blends pass, each edge with its blend's kind, as [`Spill`]s with a
/// [`Rim`], one for each rim; and whether a strip passes a rim that cannot be made one, its own
/// face or the face beyond on no surface that bounds a pad. Where one section sweeps an edge's
/// blend the strip is its section's; along any other edge it is measured at each point of the
/// edge from the angle its faces meet at there ([`strip_width`]), with half as much again for
/// what faces that curve across the strip add. An edge whose strip cannot be measured so leaves
/// every rim of its faces unmade.
fn rims_passed(body: &Brep, picked: &[(&Picked, Kind)]) -> (Vec<Spill>, bool) {
    const SAMPLES: usize = 32;
    let mut found: Vec<Spill> = Vec::new();
    let mut left = false;
    for &(pk, kind) in picked {
        match fitted(body, pk, kind, &[], RimOther::Extend) {
            Ok(Ok((_, _, spills))) => {
                found.extend(spills.into_iter().filter(|sp| sp.rim.is_some()))
            }
            // An edge no one section sweeps: the rims of its faces near it.
            Err(Error::Unsupported(_)) => {
                let size = match kind {
                    Kind::Fillet { radius } => radius,
                    Kind::Chamfer { setback, .. } => setback[0].max(setback[1]),
                };
                let (Some(convex), Some(chain)) = (
                    run::convex(body, pk.coedges[0]),
                    body.edge(pk.edge).curve.as_ref(),
                ) else {
                    continue;
                };
                let along = |curve: &Curve, (t0, t1): (f64, f64)| -> Vec<Point3> {
                    (0..=SAMPLES)
                        .map(|m| curve.eval(t0 + (t1 - t0) * m as f64 / SAMPLES as f64))
                        .collect()
                };
                let spine = along(chain, body.edge(pk.edge).range);
                let step = spine
                    .windows(2)
                    .map(|w| w[0].dist(w[1]))
                    .fold(0.0f64, f64::max);
                // How far from each point of the edge its strip may reach.
                let reach: Option<Vec<f64>> = spine
                    .iter()
                    .map(|&p| Some(1.5 * strip_width(body, pk, kind, p)? + 0.5 * step))
                    .collect();
                let ends = [body.edge(pk.edge).start, body.edge(pk.edge).end];
                for &f in &pk.faces {
                    for &lp in &body.face(f).loops {
                        for &c in &body.lp(lp).coedges {
                            let id = body.coedge(c).edge;
                            let edge = body.edge(id);
                            let Some(curve) = &edge.curve else { continue };
                            if id == pk.edge
                                || ends.contains(&edge.start)
                                || ends.contains(&edge.end)
                                || run::convex(body, c) != Some(!convex)
                            {
                                continue;
                            }
                            let Some(reach) = &reach else {
                                left = true;
                                continue;
                            };
                            let crossing: Vec<Point3> = along(curve, edge.range)
                                .into_iter()
                                .filter(|q| spine.iter().zip(reach).any(|(p, r)| p.dist(*q) <= *r))
                                .collect();
                            if crossing.is_empty() {
                                continue;
                            }
                            let rim = Some((id, f));
                            match run::across(body, c).and_then(|g| {
                                spill(body, g, &crossing, size, 2.0 * size, !convex, rim, true)
                            }) {
                                Some(sp) => found.push(sp),
                                None => left = true,
                            }
                        }
                    }
                }
            }
            _ => {}
        }
    }
    // One box about every stretch of a rim.
    let mut rims: Vec<Spill> = Vec::new();
    for sp in found {
        let same = |r: &&mut Spill| {
            r.rim.map(|rim| rim.edge) == sp.rim.map(|rim| rim.edge) && r.face == sp.face
        };
        match rims.iter_mut().find(same) {
            Some(r) => {
                let reach = 0.5 * r.at.dist(sp.at) + r.reach.max(sp.reach);
                r.at = r.at + (sp.at - r.at) * 0.5;
                r.reach = reach;
            }
            None => rims.push(sp),
        }
    }
    (rims, left)
}

/// How wide the strip of `pk`'s blend is on each of its faces at the point `p` of its edge: a
/// section's setback, or for a ball what one takes between planes meeting at the angle the faces
/// meet at there. None where the faces meet so nearly flush that the strip is over four radii
/// wide, and the planes say nothing of it.
fn strip_width(body: &Brep, pk: &Picked, kind: Kind, p: Point3) -> Option<f64> {
    let radius = match kind {
        Kind::Chamfer { setback, .. } => return Some(setback[0].max(setback[1])),
        Kind::Fillet { radius } => radius,
    };
    let [n0, n1] = pk.faces.map(|f| outward(body, f, p));
    let spread = (0.5 * n0.dot(n1).clamp(-1.0, 1.0).acos()).tan();
    (spread <= 4.0).then_some(radius * spread)
}

/// How far `p` lies on the side of `b` it keeps, negative on the other: a distance from a plane,
/// a cylinder, a sphere or a torus, and of the same sign from a cone.
fn kept_by(b: &Bound, p: Point3) -> f64 {
    let (off, inside) = match *b {
        Bound::Clip(Clip::Plane { origin, keep }) => return (p - origin).dot(keep),
        Bound::Clip(Clip::About {
            origin,
            axis,
            r0,
            slope,
            inside,
        }) => {
            let rel = p - origin;
            let h = rel.dot(axis);
            ((rel - axis * h).norm() - (r0 + slope * h), inside)
        }
        Bound::Ball {
            frame,
            radius,
            inside,
        } => (p.dist(frame.origin) - radius, inside),
        Bound::Ring {
            frame,
            major,
            minor,
            inside,
        } => {
            let l = frame.to_local(p);
            ((l.x.hypot(l.y) - major).hypot(l.z) - minor, inside)
        }
    };
    if inside { -off } else { off }
}

/// Whether a round of `picked` other than those run on past the rim of `sp` would be made past
/// the face beyond that rim, within `reach` of it, where [`blend_extended`] puts the body back:
/// an edge that lies there itself, or one on no face the rim bounds whose section reaches there,
/// taken at each point of the edge as the edge and its strips' far sides between planes
/// ([`strip_width`]), a quarter wider. A section that cannot be measured so is taken to reach.
fn rounds_past(body: &Brep, sp: &Spill, reach: f64, picked: &[(&Picked, Kind)]) -> bool {
    const SAMPLES: usize = 32;
    let Some(rim) = sp.rim else { return false };
    let own: Vec<FaceId> = body
        .edge_uses(rim.edge)
        .iter()
        .map(|&c| body.coedge_face(c))
        .filter(|&f| f != sp.face)
        .collect();
    let past = |q: Point3| {
        let d = q - sp.at;
        d.x.abs().max(d.y.abs()).max(d.z.abs()) <= reach && kept_by(&sp.clip, q) < -tol::LINEAR
    };
    picked.iter().any(|&(pk, kind)| {
        let edge = body.edge(pk.edge);
        let (Some(curve), Some(convex)) = (&edge.curve, run::convex(body, pk.coedges[0])) else {
            return false;
        };
        let runs_on = pk.faces.iter().any(|f| own.contains(f));
        (0..=SAMPLES).any(|m| {
            let t = edge.range.0 + (edge.range.1 - edge.range.0) * m as f64 / SAMPLES as f64;
            let (p, along) = curve.d1(t);
            if past(p) {
                return true;
            }
            if runs_on {
                return false;
            }
            let Some(width) = strip_width(body, pk, kind, p) else {
                return true;
            };
            let n = pk.faces.map(|f| outward(body, f, p));
            // Along each face away from the edge: into the other face's material where the
            // edge is convex, out of it where concave.
            [0, 1].iter().any(|&k| {
                let Some(m) = n[k].cross(along).unit() else {
                    return false;
                };
                let into = m.dot(n[1 - k]) < 0.0;
                let m = if into == convex { m } else { -m };
                past(p + m * (1.25 * width))
            })
        })
    })
}

/// `body` rounded by `round` as if each face a strip leaves over one of `rims` ran on, the round
/// limited to its side of the face beyond the rim ([`RimOther::Extend`]). Within a box about
/// each rim, the space past the face beyond it is filled under the face run on, where the rounds
/// fill, or emptied over it, where they cut; `round` rounds the body so padded, which has no rim
/// there to ride; and past the face beyond each rim the result is `body` again. So no other
/// round of `picked` may be made there, which is refused ([`rounds_past`]).
fn blend_extended(
    ctx: &Ctx,
    body: &Brep,
    rims: &[Spill],
    picked: &[(&Picked, Kind)],
    radius: f64,
    feature: &str,
    round: impl Fn(&Brep) -> Result<Brep>,
) -> Result<Brep> {
    use boolean::twins::{difference, intersection, union};
    let mut padded = body.clone();
    let mut past: Vec<Brep> = Vec::with_capacity(rims.len());
    for sp in rims {
        let Some(rim) = sp.rim else { continue };
        ctx.poll()?;
        // Far enough for the padded face to end out of the rounds' reach.
        let reach = sp.reach + 4.0 * radius;
        if rounds_past(body, sp, reach, picked) {
            return Err(Error::Unsupported(
                "blend setting rim_other: extend past a rim where another round is made past \
                 the face beyond it"
                    .into(),
            ));
        }
        let near = cube(sp.at, reach, feature)?;
        let beyond = bounded(&near, &flipped(sp.clip), sp.at, 2.0 * reach, feature)?;
        let pad = bounded(&beyond, &rim.own, sp.at, 2.0 * reach, feature)?;
        padded = if rim.fills {
            union(ctx, &padded, &pad)?
        } else {
            difference(ctx, &padded, &pad)?
        };
        past.push(beyond);
    }
    let mut out = round(&padded)?;
    for beyond in &past {
        let kept = intersection(ctx, body, beyond)?;
        out = union(ctx, &difference(ctx, &out, beyond)?, &kept)?;
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn blend_selected(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    picked: Vec<Picked>,
    kind: Kind,
    feature: &str,
    spines: &[Spine],
) -> Result<Brep> {
    let skip = &Skip {
        first: (!skip.given.is_empty()).then_some((body, &picked)),
        ..*skip
    };
    // An edge whose faces come flush partway along it and turn the other way is convex on one
    // side of that point and concave on the other: a round is cut there, both pieces between the
    // same faces and so picked again, each dying out where its faces touch ([`rolling`]'s
    // `Vanish`), the concave one first, as below. Picked by id, the piece cut off takes a new id:
    // the pick after the cut finds both pieces from the first pick, as after a concave cut. Only
    // one such point a chain is built so: with more, convex and concave pieces alternate along
    // it, and that is refused below. A chamfer stays full width where the
    // faces come flush: its section runs straight through without a split.
    let flips: Vec<(EdgeId, Vec<f64>)> = picked
        .iter()
        .filter(|_| matches!(kind, Kind::Fillet { .. }))
        .map(|pk| (pk.edge, run::flips(body, pk.edge)))
        .filter(|(_, ts)| !ts.is_empty())
        .collect();
    if !flips.is_empty() {
        let mut cut = body.clone();
        for (e, ts) in flips {
            // From the far end back, so each cut lies inside what is left of the edge.
            for &t in ts.iter().rev() {
                cut.split_edge(e, t);
            }
        }
        return blend_with(ctx, &cut, pairs, skip, kind, feature, spines);
    }
    // Concave and convex edges meeting at a vertex: the concave ones are blended first, and the
    // convex ones then run on round the rounds those leave, as a tangent chain picked again.
    let convex: Vec<Option<bool>> = picked
        .iter()
        .map(|pk| run::convex(body, pk.coedges[0]))
        .collect();
    // A saddle's four edges are blended together, so their vertex does not split them.
    let saddles: BTreeSet<VertexId> = match kind {
        Kind::Fillet { radius } => picked_at_vertices(body, &picked)
            .into_iter()
            .filter(|(v, at)| saddle::find(body, &picked, at, *v, radius).is_some())
            .map(|(v, _)| v)
            .collect(),
        Kind::Chamfer { .. } => BTreeSet::new(),
    };
    let mut sense: HashMap<VertexId, [bool; 2]> = HashMap::default();
    for (pk, c) in picked.iter().zip(&convex) {
        let Some(c) = *c else { continue };
        let e = body.edge(pk.edge);
        for v in [e.start, e.end] {
            if !saddles.contains(&v) {
                sense.entry(v).or_default()[usize::from(c)] = true;
            }
        }
    }
    let make =
        |body: &Brep, edges| blend_picked(ctx, body, pairs, skip, edges, kind, feature, spines);
    // Where the chain runs on down the crease of earlier rounds no larger than the ball, the earlier
    // rounds are made again after it, run on round it ([`to_redo`]).
    if let Kind::Fillet { radius } = kind
        && let Some(earlier) = to_redo(body, &picked, radius)
    {
        let gone: Vec<FaceId> = earlier.iter().map(|r| r.face).collect();
        let bare = crate::edit::twins::delete_faces(ctx, body, &gone)?;
        let again = pick(&bare, pairs, skip, false)?;
        let out = redo(ctx, &make(&bare, again)?, body, &earlier)?;
        let out = none_left_sharp(body, &picked, out)?;
        return none_past_a_rim(body, &picked, (kind, feature), out);
    }
    let made = if sense.values().any(|s| s[0] && s[1]) {
        let concave: Vec<Picked> = picked
            .iter()
            .zip(&convex)
            .filter(|(_, c)| **c == Some(false))
            .map(|(pk, _)| pk.clone())
            .collect();
        make(body, concave).and_then(|out| {
            let again = pick(&out, pairs, skip, false)?;
            make(&out, again)
        })
    } else {
        let mut chain = picked.clone();
        if let Kind::Fillet { radius } = kind {
            follow_creases(body, &mut chain, radius);
        }
        make(body, chain)
    };
    let out = made.or_else(|e| {
        if matches!(e, Error::Unsupported(_))
            && let Kind::Fillet { radius } = kind
            && spines.is_empty()
            && pairs.2 == Rims::RIDE
            && convex.iter().all(|&c| c == Some(true))
            && let Some(round) = crossed_tube(body, &picked, radius)
        {
            let rebuild = || -> Result<Brep> {
                let bare = crate::edit::twins::delete_faces(ctx, body, &[round.face])?;
                let edge = round.edge(&bare)?;
                let mut again = pick(&bare, pairs, skip, false)?;
                let ends = picked_at_vertices(&bare, &again);
                if ![bare.edge(edge).start, bare.edge(edge).end]
                    .iter()
                    .all(|v| ends.get(v).is_some_and(|at| at.len() == 2))
                {
                    return Err(Error::Unsupported(
                        "fillets that do not meet at both ends of the restored edge".into(),
                    ));
                }
                // As for simultaneous convex rounds of different radii,
                // intersect the two cuts. At equality all three edges
                // meet one corner ball; keep the old tube's names.
                if radius > round.radius {
                    return boolean::twins::intersection_in(ctx, body, &make(&bare, again)?);
                }
                let index = pairs.0.len();
                let mut extra = Edges::Ids(&[edge]).selected(&bare)?;
                extra[0].pairs = BTreeSet::from([index]);
                again.extend(extra);
                let mut out = make(&bare, again)?;
                let mark = kind.face_name(feature, index);
                out.rename_faces(|n| {
                    if n == &mark {
                        body.face(round.face).names.iter().cloned().collect()
                    } else {
                        vec![n.clone()]
                    }
                });
                Ok(out)
            };
            match rebuild() {
                Ok(out) if check::check(&out).is_empty() => return Ok(out),
                Err(Error::Canceled) => return Err(Error::Canceled),
                _ => {}
            }
        }
        if matches!(e, Error::Unsupported(_))
            && matches!(kind, Kind::Fillet { .. })
            && spines.is_empty()
            && pairs.2.other == RimOther::Ride
            && pairs.2.fallback == Fallback::Cut
            && convex.iter().all(|&c| c == Some(false))
        {
            match past_round::blend(ctx, body, &picked, kind, pairs.2, feature) {
                Ok(Some(out)) if check::check(&out).is_empty() => return Ok(out),
                Err(Error::Canceled) => return Err(Error::Canceled),
                _ => {}
            }
        }
        Err(too_big(body, &picked, kind, e))
    })?;
    // A wall that trims a piece at its end can meet it again along the picked edge.
    let out = none_left_sharp(body, &picked, out)?;
    none_past_a_rim(body, &picked, (kind, feature), out)
}

/// A fillet's refusal `e` as what it is where the ball is too big for a face it must roll on
/// ([`too_tight`]): no way of making it is missing, the input asks for what no ball can do.
fn too_big(body: &Brep, picked: &[Picked], kind: Kind, e: Error) -> Error {
    match (e, kind) {
        (Error::Unsupported(why), Kind::Fillet { radius }) => {
            match (0..picked.len()).find_map(|i| too_tight(body, picked, i, radius)) {
                Some(tight) => Error::InvalidInput(format!("{tight}: {why}")),
                None => Error::Unsupported(why),
            }
        }
        (e, _) => e,
    }
}

/// [`blend`] of the edges `picked` from `pairs`.
#[allow(clippy::too_many_arguments)]
fn blend_picked(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    picked: Vec<Picked>,
    kind: Kind,
    feature: &str,
    spines: &[Spine],
) -> Result<Brep> {
    let kink = kinked_corner(body, &picked);
    blend_settled(
        ctx, body, pairs, skip, picked, kind, feature, false, spines, true,
    )
    .map_err(|e| {
        // Where two rounds kinked toward their material by little more than the tangency
        // tolerance cross and cannot be sewn, their surfaces all but coincide and the curve
        // they cross on is all but undetermined: a failure to find it says what is not yet built,
        // not that the input is wrong.
        let why = match (&e, kink) {
            (Error::Numerical(why), Some(_)) => why.clone(),
            (Error::InvalidResult(issues), Some(_)) => issues.join("; "),
            _ => return e,
        };
        let p = kink.unwrap_or(Point3::ZERO);
        Error::Unsupported(format!(
            "rounds that cross at a slight kink toward their material, at ({:.3}, {:.3}, {:.3}): \
             {why}",
            p.x, p.y, p.z
        ))
    })
}

/// A vertex where two of the `picked` convex edges meet at a kink toward their material, between
/// walls that are not tangent there by the tangency tolerance, the rounds sharing one face: as
/// [`kinked_into_air`] finds, short of the kinks it reads at a blend's size.
fn kinked_corner(body: &Brep, picked: &[Picked]) -> Option<Point3> {
    for i in 0..picked.len() {
        for j in i + 1..picked.len() {
            let (a, b) = (body.edge(picked[i].edge), body.edge(picked[j].edge));
            for v in [a.start, a.end] {
                if (v != b.start && v != b.end) || faces_at(body, v).len() != 3 {
                    continue;
                }
                let convex = |pk: &Picked| run::convex(body, pk.coedges[0]) == Some(true);
                let shared = picked[i]
                    .faces
                    .iter()
                    .filter(|f| picked[j].faces.contains(f))
                    .count();
                if convex(&picked[i])
                    && convex(&picked[j])
                    && shared == 1
                    && bend_between(body, picked, (i, j), v) == Some(true)
                {
                    return Some(body.vertex(v).point);
                }
            }
        }
    }
    None
}

/// The edge of `out`, made from `body` by booleans that leave its edge `e` whole, that is `e`.
fn carried(body: &Brep, e: EdgeId, out: &Brep) -> Option<EdgeId> {
    let was = body.edge(e);
    out.edge_ids().find(|&id| {
        let now = out.edge(id);
        now.curve == was.curve && now.range == was.range
    })
}

/// Where part of `body`'s edge `e` is left in `out`, made from `body` by booleans: an edge they
/// trim keeps its curve, and one a cut ends on can leave a new edge along its line, either way
/// round. The point is midway along the part left.
fn remains(body: &Brep, e: EdgeId, out: &Brep) -> Option<Point3> {
    let rim = body.edge(e);
    let curve = rim.curve.as_ref()?;
    out.edge_ids().find_map(|id| {
        let left = out.edge(id);
        let [s, t] = if left.curve == rim.curve {
            if !(left.range.0 < rim.range.1 && rim.range.0 < left.range.1) {
                return None;
            }
            [left.range.0, left.range.1]
        } else {
            let (Some(Curve::Line(a)), Curve::Line(b)) = (&left.curve, curve) else {
                return None;
            };
            let off = a.origin - b.origin;
            if !parallel(a.dir, b.dir) || (off - b.dir * off.dot(b.dir)).norm() > tol::LINEAR {
                return None;
            }
            let [s, t] =
                [left.start, left.end].map(|v| (out.vertex(v).point - b.origin).dot(b.dir));
            if !(s.min(t) < rim.range.1 - tol::LINEAR && rim.range.0 + tol::LINEAR < s.max(t)) {
                return None;
            }
            [s, t]
        };
        let (from, to) = (s.min(t).max(rim.range.0), s.max(t).min(rim.range.1));
        Some(curve.eval(0.5 * (from + to)))
    })
}

/// `out`, unless it leaves part of one of the `picked` edges of `body` sharp ([`remains`]).
fn none_left_sharp(body: &Brep, picked: &[Picked], out: Brep) -> Result<Brep> {
    let Some((pk, p)) = picked
        .iter()
        .find_map(|pk| Some((pk, remains(body, pk.edge, &out)?)))
    else {
        return Ok(out);
    };
    Err(Error::Unsupported(format!(
        "a blend that leaves part of the picked edge between faces {} and {} sharp, at ({:.3}, \
         {:.3}, {:.3})",
        face_label(body, pk.faces[0]),
        face_label(body, pk.faces[1]),
        p.x,
        p.y,
        p.z
    )))
}

/// `out`, unless a round of it runs straight on past a rim its ball would ride. There the round
/// touches the surface of a face where `body` has none, past the face's rim, and ends on a side of
/// its own tool, a face with no name. Where all of the rim in the ball's reach turns more tightly
/// than the ball, no ball rides it, and the round is left to run on past it ([`Fallback::Cut`]).
fn none_past_a_rim(
    body: &Brep,
    picked: &[Picked],
    (kind, feature): (Kind, &str),
    out: Brep,
) -> Result<Brep> {
    const SAMPLES: usize = 16;
    /// The most a fitted round's normal strays from its face's along their contact, as a sine, and
    /// so its ball's centre, in radii.
    const STRAY: f64 = 1e-4;
    let Kind::Fillet { radius } = kind else {
        return Ok(out);
    };
    let unnamed = |f: FaceId| out.face(f).names.is_empty();
    if !out.face_ids().any(unnamed) {
        return Ok(out);
    }
    let off = |f: FaceId, p: Point3| {
        let uv = crate::measure::face_params(body, f, p);
        body.face(f).surface.eval(uv.x, uv.y).dist(p)
    };
    for pk in picked {
        let rims = rims_beside(body, pk);
        let concave = run::convex(body, pk.coedges[0]) == Some(false);
        let round = |f: FaceId| {
            let names = &out.face(f).names;
            pk.pairs
                .iter()
                .any(|&p| names.contains(&kind.face_name(feature, p)))
        };
        for id in out.edge_ids() {
            let edge = out.edge(id);
            let (Some(curve), &[a, b]) = (&edge.curve, out.edge_uses(id)) else {
                continue;
            };
            let (a, b) = (out.coedge_face(a), out.coedge_face(b));
            let f = if round(a) && unnamed(b) {
                a
            } else if round(b) && unnamed(a) {
                b
            } else {
                continue;
            };
            for i in 1..SAMPLES {
                let t = edge.range.0 + (edge.range.1 - edge.range.0) * i as f64 / SAMPLES as f64;
                let q = curve.eval(t);
                let n = outward(&out, f, q);
                let touches = |own: FaceId| {
                    let m = outward(body, own, q);
                    let centre = q + m * if concave { radius } else { -radius };
                    off(own, q) <= tol::LINEAR
                        && m.dot(n) > 0.0
                        && m.cross(n).norm() <= STRAY
                        && pk
                            .faces
                            .iter()
                            .all(|&g| g == own || (off(g, centre) - radius).abs() <= STRAY * radius)
                };
                let nearest = rims
                    .iter()
                    .filter(|(own, _)| touches(*own))
                    .filter_map(|(_, rim)| rides_rim(rim, q, radius))
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                let on_body =
                    || crate::measure::face_at(body, q).is_some_and(|(_, off)| off <= tol::LINEAR);
                if matches!(nearest, Some((_, true))) && !on_body() {
                    return Err(Error::Unsupported(format!(
                        "a fillet of the edge between faces {} and {} that runs straight on past \
                         a rim its ball would ride, at ({:.3}, {:.3}, {:.3})",
                        face_label(body, pk.faces[0]),
                        face_label(body, pk.faces[1]),
                        q.x,
                        q.y,
                        q.z
                    )));
                }
            }
        }
    }
    Ok(out)
}

/// The edges of `pk`'s faces a ball could touch past them, by the loop they are on, each loop
/// with its face: those bent the other way from `pk`'s edge and clear of its ends.
fn rims_beside<'a>(body: &'a Brep, pk: &Picked) -> Vec<(FaceId, Vec<&'a Edge>)> {
    let convex = run::convex(body, pk.coedges[0]);
    let own = body.edge(pk.edge);
    let ends = [own.start, own.end];
    let loops = |f: FaceId| body.face(f).loops.iter().map(move |&lp| (f, lp));
    pk.faces
        .into_iter()
        .flat_map(loops)
        .map(|(f, lp)| {
            let rim = body.lp(lp).coedges.iter().filter_map(|&c| {
                let edge = body.edge(body.coedge(c).edge);
                let bent = run::convex(body, c)?;
                (convex == Some(!bent) && !ends.contains(&edge.start) && !ends.contains(&edge.end))
                    .then_some(edge)
            });
            (f, rim.collect())
        })
        .collect()
}

/// How far `q` lies from the edges `rim`, and whether a ball of `radius` whose contact would be
/// `q`, past them, comes to rest on one: some edge in its reach turns no more tightly about `q`
/// than the ball does.
fn rides_rim(rim: &[&Edge], q: Point3, radius: f64) -> Option<(f64, bool)> {
    let near = rim.iter().filter_map(|edge| {
        let curve = edge.curve.as_ref()?;
        let t = rolling::nearest_param(curve, q, edge.range).ok()?;
        let (p, d1, d2) = curve.d2(t.clamp(edge.range.0, edge.range.1));
        let bend = d2 - d1 * (d2.dot(d1) / d1.dot(d1));
        let tight = bend.dot(q - p) > 0.0 && bend.norm() * (radius - tol::LINEAR) > d1.dot(d1);
        let away = p.dist(q);
        Some((away, away < radius && !tight))
    });
    near.reduce(|a, b| (a.0.min(b.0), a.1 || b.1))
}

/// The fillet of the `picked` edges of `body` made with the uprights of `group` first
/// ([`mixed::uprights`]), each alone, then the rest picked again from the result, where they run
/// on round the uprights' rounds. None where there are no such uprights, where that does not come
/// out, or where it leaves no part of an edge of `body` that was not picked ([`remains`]): the rim
/// it runs on round an upright's round may run on into an edge no one picked. Only a cancellation
/// is an error.
#[allow(clippy::too_many_arguments)]
fn uprights_first(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    picked: &[Picked],
    group: &[usize],
    kind: Kind,
    feature: &str,
) -> Result<Option<Brep>> {
    let Some(first) = mixed::uprights(body, picked, group) else {
        return Ok(None);
    };
    let made = first
        .iter()
        .try_fold(body.clone(), |out, &i| {
            let upright: Vec<Picked> = match carried(body, picked[i].edge, &out) {
                Some(edge) => pick(&out, pairs, skip, false)?
                    .into_iter()
                    .filter(|pk| pk.edge == edge)
                    .collect(),
                None => Vec::new(),
            };
            if upright.is_empty() {
                return Err(Error::Unsupported(
                    "an upright the rounds made before it reached".to_string(),
                ));
            }
            blend_picked(ctx, &out, pairs, skip, upright, kind, feature, &[])
        })
        .and_then(|out| {
            let rest = pick(&out, pairs, skip, false)?;
            if rest.is_empty() {
                Ok(out)
            } else {
                blend_picked(ctx, &out, pairs, skip, rest, kind, feature, &[])
            }
        });
    match made {
        Err(Error::Canceled) => Err(Error::Canceled),
        Err(_) => Ok(None),
        Ok(out) => Ok(taken_unpicked(body, picked, &out).is_none().then_some(out)),
    }
}

/// A curved edge of `body` not among its `picked` edges of which `out`, the fillet of those,
/// leaves no part ([`remains`]).
fn taken_unpicked(body: &Brep, picked: &[Picked], out: &Brep) -> Option<EdgeId> {
    body.edge_ids().find(|&e| {
        !picked.iter().any(|pk| pk.edge == e)
            && body.edge(e).curve.is_some()
            && remains(body, e, out).is_none()
    })
}

/// [`blend_picked`]; `settled` once a fillet's radius has been moved, within the tolerance, to the
/// one at which its corner balls take an edge whole ([`whole_edge`]); `balls` while a swing round
/// a sharp edge on a sphere may be built as its patch ([`corner::sharp`]).
#[allow(clippy::too_many_arguments)]
fn blend_settled(
    ctx: &Ctx,
    body: &Brep,
    pairs: Pairs,
    skip: &Skip,
    picked: Vec<Picked>,
    kind: Kind,
    feature: &str,
    settled: bool,
    spines: &[Spine],
    balls: bool,
) -> Result<Brep> {
    // A fillet's edge that runs out to the end of an earlier fillet's round, across the sharp
    // edge between their walls, crosses that round past the corner as it would had the two
    // been asked for together ([`Earlier`]): the piece stops on the earlier one's wall, where
    // its edge ended before that round was made, and an edge that lies wholly past it has none.
    // A round no picked edge runs out to the end of, every edge it is found by lying wholly past
    // its wall, is crossed by nothing: those edges are blended as they lie, against the round's
    // surface ([`surface_run`]).
    let found: Vec<Vec<Earlier>> = picked
        .iter()
        .map(|pk| match kind {
            Kind::Fillet { .. } => earlier_rounds(body, pk),
            Kind::Chamfer { .. } => Vec::new(),
        })
        .collect();
    let crossed = |e: &Earlier| {
        found.iter().flatten().any(|o| {
            o.end.is_some()
                && o.names == e.names
                && o.wall.0.dist(e.wall.0) <= tol::LINEAR
                && o.wall.1.dot(e.wall.1) > 0.0
                && parallel(o.wall.1, e.wall.1)
        })
    };
    let mut earlier: Vec<Earlier> = Vec::new();
    let mut meets: HashMap<EdgeId, [Option<usize>; 2]> = HashMap::default();
    let mut whole: Vec<bool> = Vec::with_capacity(picked.len());
    for (pk, found) in picked.iter().zip(&found) {
        let mut met = [None, None];
        let mut past = false;
        for e in found {
            if !crossed(e) {
                continue;
            }
            match e.end {
                Some(end) => met[end] = Some(earlier.len()),
                None => past = true,
            }
            earlier.push(e.clone());
        }
        meets.insert(pk.edge, met);
        whole.push(past);
    }
    // So has an edge picked as one that runs on from such an edge, round the earlier round's
    // end: all of it lies past that wall, within the two fillets' reach of the corner.
    let size = match kind {
        Kind::Fillet { radius } => radius,
        Kind::Chamfer { .. } => 0.0,
    };
    for (pk, past) in picked.iter().zip(&mut whole) {
        let edge = body.edge(pk.edge);
        let Some(curve) = &edge.curve else { continue };
        *past |= earlier.iter().any(|e| {
            let (corner, out) = e.wall;
            (0..=16).all(|i| {
                let q = curve.eval(edge.range.0 + (edge.range.1 - edge.range.0) * i as f64 / 16.0);
                (q - corner).dot(out) >= -tol::LINEAR && q.dist(corner) <= 4.0 * (e.radius + size)
            })
        });
    }
    let mut kept = whole.iter().map(|past| !past);
    let picked: Vec<Picked> = picked
        .into_iter()
        .filter(|_| kept.next().expect("one to a picked edge"))
        .collect();
    let asked = picked.clone();
    // A prism's whole top loop, over walls square to its top, and holes' rims are rounded
    // outright.
    if let Kind::Fillet { radius } = kind
        && !settled
        && spines.is_empty()
        && !rolling_forced()
        && !verifying()
        && forced().is_none()
    {
        let names: Vec<BTreeSet<FaceName>> = picked
            .iter()
            .map(|pk| {
                pk.pairs
                    .iter()
                    .map(|&p| kind.face_name(feature, p))
                    .collect()
            })
            .collect();
        if let Some(out) = prism::top_loop(body, &picked, radius, &names) {
            return Ok(out);
        }
        if let Some(out) = rim::rims(body, &picked, radius, &names) {
            return Ok(out);
        }
    }
    // A tangent chain with an edge no constant section sweeps (neither a line nor a circle about
    // both faces' axis) takes the rolling ball's surface all along, or a chamfer's bevel swept
    // the same way, square to the chain. Each such chain is blended in turn and the rest picked
    // again from the result, where that chain's edges are gone.
    let mut groups: Vec<Vec<usize>> = Vec::new();
    {
        for (i, pk) in picked.iter().enumerate() {
            let e = body.edge(pk.edge);
            let touching: Vec<usize> = (0..groups.len())
                .filter(|&g| {
                    groups[g].iter().any(|&j| {
                        let f = body.edge(picked[j].edge);
                        [f.start, f.end]
                            .iter()
                            .any(|v| *v == e.start || *v == e.end)
                    })
                })
                .collect();
            let mut merged = vec![i];
            for &g in touching.iter().rev() {
                merged.extend(groups.remove(g));
            }
            groups.push(merged);
        }
        // Only a pair the closed forms do not cover goes to the rolling ball. A ball the closed
        // form shows cannot fit is the request's fault, and stays with the closed form to say so.
        let swept = |pk: &Picked| !matches!(section(body, pk), Err(Error::Unsupported(_)));
        // A fillet whose strip is wider than its face, where the face runs on tangentially into
        // the next, is the rolling ball's too: its contact slides over the edge between them, and
        // the section changes as it does. What the closed form would say of it is kept, to say
        // should the ball not roll there either.
        let slides = |pk: &Picked| -> Option<Error> {
            if !matches!(kind, Kind::Fillet { .. }) {
                return None;
            }
            let past: Vec<(Point3, Vec3)> = meets[&pk.edge]
                .iter()
                .flatten()
                .map(|&g| earlier[g].wall)
                .collect();
            fitted(body, pk, kind, &past, pairs.2.other).ok()?.err()
        };
        let rolled = groups.iter().find(|g| {
            rolling_forced()
                || !g
                    .iter()
                    .all(|&i| swept(&picked[i]) && slides(&picked[i]).is_none())
        });
        if let Some(group) = rolled {
            // Edges that are no one chain, three meeting at a vertex: the corners there first,
            // then the rest, run on round them ([`mixed`]).
            if let Kind::Fillet { .. } = kind
                && let Some(first) = mixed::first(body, &picked, group, |i| {
                    !(swept(&picked[i]) && slides(&picked[i]).is_none())
                })
            {
                let corners: Vec<Picked> = first.iter().map(|&i| picked[i].clone()).collect();
                let out = blend_picked(ctx, body, pairs, skip, corners, kind, feature, spines)?;
                let rest = pick(&out, pairs, skip, false)?;
                let out = if rest.is_empty() {
                    out
                } else {
                    blend_picked(ctx, &out, pairs, skip, rest, kind, feature, spines)?
                };
                // The rest, run on round the corners' rounds, may run on into an edge not picked.
                return match taken_unpicked(body, &picked, &out) {
                    None => Ok(out),
                    Some(e) => {
                        let faces: Vec<String> = body
                            .edge_uses(e)
                            .iter()
                            .map(|&c| face_label(body, body.coedge_face(c)))
                            .collect();
                        Err(Error::Unsupported(format!(
                            "a fillet made a chain at a time that runs on into the edge between \
                             faces {}, which was not picked",
                            faces.join(" and ")
                        )))
                    }
                };
            }
            let refusal = if !rolling_forced() && group.iter().all(|&i| swept(&picked[i])) {
                group.iter().find_map(|&i| slides(&picked[i]))
            } else {
                None
            };
            let chain: Vec<Picked> = group.iter().map(|&i| picked[i].clone()).collect();
            let names: Vec<BTreeSet<FaceName>> = chain
                .iter()
                .map(|pk| {
                    pk.pairs
                        .iter()
                        .map(|&p| kind.face_name(feature, p))
                        .collect()
                })
                .collect();
            let shape = match kind {
                Kind::Fillet { radius } => rolling::Shape::Ball {
                    radius: [radius; 2],
                    law: Law::Linear,
                },
                Kind::Chamfer { setback, measure } => rolling::Shape::Bevel {
                    setback: setback.map(|d| [d; 2]),
                    measure,
                },
            };
            // Chains that run over rounds made earlier cross them as they would had they been
            // made with them ([`over_rounds`]), all at once. Where that does not come out the
            // ball is rolled as before, and should that not come out either, the first reason
            // is the answer.
            let over = match kind {
                Kind::Fillet { radius } if spines.is_empty() => {
                    over_rounds::blend(ctx, body, &picked, &groups, radius, pairs.2, feature)
                }
                _ => Ok(None),
            };
            let made = match over {
                Ok(Some(out)) => Ok(out),
                Err(Error::Canceled) => Err(Error::Canceled),
                over => {
                    // A chain that turns a sharp corner is rolled a run at a time, the runs
                    // crossing past each corner ([`rolled_cross`]).
                    let crossed = if spines.is_empty()
                        && (matches!(kind, Kind::Fillet { .. })
                            || group.iter().all(|&i| !swept(&picked[i])))
                    {
                        rolled_cross::blend(
                            ctx, body, &picked, group, shape, kind, pairs.2, feature,
                        )
                    } else {
                        Ok(None)
                    };
                    let made = match crossed {
                        Ok(Some(out)) => Ok(out),
                        Ok(None) => {
                            rolling::swept(ctx, body, &chain, shape, None, &names, spines, pairs.2)
                        }
                        Err(e) => Err(e),
                    };
                    match (made, over) {
                        (Err(e), Err(first)) if e != Error::Canceled => Err(first),
                        (made, _) => made,
                    }
                }
            };
            // Where that refuses, a chain whose ends and sharp corners close round its groove is
            // rolled a run at a time on into the walls there ([`rolled_into`]).
            let made = match (made, kind) {
                (Err(Error::Unsupported(why)), Kind::Fillet { radius }) if spines.is_empty() => {
                    match rolled_into::blend(
                        ctx, body, &picked, group, radius, kind, pairs.2, feature,
                    ) {
                        Ok(Some(out)) => Ok(out),
                        Ok(None) => Err(Error::Unsupported(why)),
                        Err(Error::Unsupported(also)) => {
                            Err(Error::Unsupported(format!("{why}; {also}")))
                        }
                        Err(e) => Err(e),
                    }
                }
                (made, _) => made,
            };
            // Where that refuses as well, a chain whose ends and sharp corners need more than one
            // of those treatments is rolled a run at a time, each end treated as it suits
            // ([`rolled_mixed`]).
            let made = match (made, kind) {
                (Err(Error::Unsupported(why)), Kind::Fillet { radius }) if spines.is_empty() => {
                    match rolled_mixed::blend(
                        ctx, body, &picked, group, radius, kind, pairs.2, feature,
                    ) {
                        Ok(Some(out)) => Ok(out),
                        Ok(None) => Err(Error::Unsupported(why)),
                        Err(Error::Unsupported(also)) => {
                            Err(Error::Unsupported(format!("{why}; {also}")))
                        }
                        Err(e) => Err(e),
                    }
                }
                (made, _) => made,
            };
            // Where that refuses too, make mixed chains in two passes. Fillets sweep first so
            // the ball can cross the rounds just made ([`over_rounds`]); chamfers roll first so
            // the swept pieces can run through the bevels into the air they leave ([`bends_away`]).
            let made = match (made, kind) {
                (Err(e), _) if e != Error::Canceled => {
                    // For fillets, make all the swept edges at once so the ball can roll
                    // on the resulting body before any boolean has given it local tolerances.
                    let alone = |i: usize| swept(&picked[i]) && slides(&picked[i]).is_none();
                    let leads = |i: usize| match kind {
                        Kind::Fillet { .. } => alone(i),
                        Kind::Chamfer { .. } => !alone(i),
                    };
                    let first: Vec<Picked> = groups
                        .iter()
                        .filter(|g| g.iter().any(|&i| alone(i)) && !g.iter().all(|&i| alone(i)))
                        .flatten()
                        .filter(|&&i| leads(i))
                        .map(|&i| picked[i].clone())
                        .collect();
                    if first.is_empty() || group.iter().all(|&i| alone(i)) {
                        Err(e)
                    } else {
                        let parts =
                            blend_picked(ctx, body, pairs, skip, first, kind, feature, spines)
                                .and_then(|part| {
                                    let rest = pick(&part, pairs, skip, false)?;
                                    if rest.is_empty() {
                                        Ok(part)
                                    } else {
                                        blend_picked(
                                            ctx, &part, pairs, skip, rest, kind, feature, spines,
                                        )
                                    }
                                });
                        match parts {
                            // An edge only the chain reached has no name to pick it again by once
                            // the first pass has taken the edge it runs on from.
                            Ok(out)
                                if !picked
                                    .iter()
                                    .any(|pk| remains(body, pk.edge, &out).is_some()) =>
                            {
                                return Ok(out);
                            }
                            Err(Error::Canceled) => return Err(Error::Canceled),
                            _ => Err(e),
                        }
                    }
                }
                (made, _) => made,
            };
            // Where all that refuses, a prism's uprights are made first ([`mixed::uprights`]).
            let made = match (made, kind) {
                (Err(e), Kind::Fillet { .. }) if e != Error::Canceled && spines.is_empty() => {
                    match uprights_first(ctx, body, pairs, skip, &picked, group, kind, feature) {
                        Ok(Some(out)) => Ok(out),
                        Ok(None) => Err(e),
                        Err(also) => Err(also),
                    }
                }
                (made, _) => made,
            };
            let out = match (made, refusal) {
                (Err(Error::Unsupported(why)), Some(Error::InvalidInput(fit))) => {
                    return Err(Error::InvalidInput(format!(
                        "{fit}, nor does its contact run on over the edge onto the next face: {why}"
                    )));
                }
                (out, _) => out?,
            };
            if groups.len() == 1 {
                return Ok(out);
            }
            // The rest picked again under their own indices, which name their faces.
            let rest = pick(&out, pairs, skip, false)?;
            return if rest.is_empty() {
                Ok(out)
            } else {
                blend_picked(ctx, &out, pairs, skip, rest, kind, feature, spines)
            };
        }
    }
    // A fillet larger than a convex corner round it runs over: the arc leaves the chain, the
    // straight pieces beside it end on the corner's planes, and a corner tool cuts the rest.
    let swallowed = match kind {
        Kind::Fillet { radius } => {
            let mut sw = corner::swallowed(body, &picked, radius)?;
            if pairs.2.corner_other == CornerOther::Sweep {
                sw.extend(corner::sharp(body, &picked, radius, balls)?);
            }
            sw
        }
        Kind::Chamfer { .. } => Vec::new(),
    };
    let mut corner_ends: HashMap<(EdgeId, VertexId), Clip> = HashMap::default();
    for sw in &swallowed {
        for (e, v, clip) in sw.ends {
            corner_ends.insert((e, v), clip);
        }
    }
    let picked: Vec<Picked> = {
        let arcs: BTreeSet<usize> = swallowed.iter().filter_map(|sw| sw.arc).collect();
        picked
            .into_iter()
            .enumerate()
            .filter(|(i, _)| !arcs.contains(i))
            .map(|(_, p)| p)
            .collect()
    };
    let by_vertex = picked_at_vertices(body, &picked);

    let mut sections = Vec::with_capacity(picked.len());
    let mut outlines = Vec::with_capacity(picked.len());
    let mut spills = Vec::with_capacity(picked.len());
    for pk in &picked {
        let met = meets[&pk.edge];
        let past: Vec<(Point3, Vec3)> = met.iter().flatten().map(|&g| earlier[g].wall).collect();
        let (mut s, o, sp) = fitted(body, pk, kind, &past, pairs.2.other)??;
        for (end, g) in met.iter().enumerate() {
            let (Some(g), Path::Prism { frame, length }) = (g, s.path) else {
                continue;
            };
            let at = frame.to_local(earlier[*g].wall.0).z;
            s.path = if end == 0 {
                Path::Prism {
                    frame: frame.translated(frame.z * at),
                    length: length - at,
                }
            } else {
                Path::Prism { frame, length: at }
            };
        }
        // A rim a strip passes is padded away before the rounds are made ([`blend_extended`]):
        // one found here came into reach with a round made since.
        if sp.iter().any(|sp| sp.rim.is_some()) {
            return Err(Error::Unsupported(
                "blend setting rim_other: extend past a rim that an earlier round of the same \
                 blend brings into reach"
                    .into(),
            ));
        }
        spills.push(sp);
        sections.push(s);
        outlines.push(o);
    }
    if let Kind::Fillet { radius } = kind
        && let Some(o) = overlap(body, &picked, &sections, &outlines)
        && let Some(why) = unfit_between(body, &picked, &o, radius)
    {
        return invalid(&why);
    }
    if let Kind::Fillet { radius } = kind
        && let Some(o) = overlap(body, &picked, &sections, &outlines)
        && let Some((a, b)) = swallowed_strip(body, &picked, &o)
    {
        let out = shaped::fillet_faces(body, a, b, radius, feature)?;
        let rest = pick(&out, pairs, skip, false)?;
        return if rest.is_empty() {
            Ok(out)
        } else {
            blend_picked(ctx, &out, pairs, skip, rest, kind, feature, spines)
        };
    }
    check_apart(body, &picked, &sections, &outlines)?;

    let mut ends = vec![[End::Exact; 2]; picked.len()];
    // The end faces of runs no trim ends, which the blend must not leave on the body.
    let mut run_ends: Vec<(Point3, Vec3)> = Vec::new();
    let mut corners: Vec<(Vec<usize>, Ball)> = Vec::new();
    let mut ridges: Vec<Brep> = Vec::new();
    let mut saddles: Vec<saddle::Saddle> = Vec::new();
    let mut joints: Vec<(usize, usize)> = Vec::new();
    let mut creases: Vec<[(usize, usize); 2]> = Vec::new();
    // How each end closes where the piece's blend face can be built outright ([`strip`]), and
    // the corner two pieces cross past, which can be built no other way.
    let mut closes: Vec<[Option<strip::Close>; 2]> = vec![[None; 2]; picked.len()];
    let mut crossed: Option<String> = None;
    let mut curved_miter = None;
    // The ends of each two pieces that cross past a corner.
    let mut crossings: Vec<[(usize, usize); 2]> = Vec::new();
    // The ends that cross an earlier fillet's round past a corner, each with that round.
    let mut met_earlier: Vec<(usize, usize, usize)> = Vec::new();
    let mut beyonds: Vec<[std::result::Result<run::Beyond, String>; 2]> =
        vec![[Ok(run::Beyond::default()), Ok(run::Beyond::default())]; picked.len()];
    let mut cornered = false;
    let mut flats: Vec<flat_corner::Flat> = Vec::new();
    // The ends of rings that meet the end of another across a flat or a cut, with the planes and
    // the ways [`facing`] must find no more of there, none where nothing past a cut trims them.
    let mut across = Vec::new();
    let mut vertices: Vec<&VertexId> = by_vertex.keys().collect();
    vertices.sort();
    for &v in vertices {
        let at = &by_vertex[&v];
        match at.as_slice() {
            [i] => {
                let end = end_index(body, picked[*i].edge, v);
                let met = meets[&picked[*i].edge][end];
                if let (Some(g), Path::Prism { frame, .. }) = (met, sections[*i].path) {
                    let (origin, out) = earlier[g].wall;
                    ends[*i][end] = if parallel(out, frame.z) {
                        End::Exact
                    } else {
                        End::Trim(Clip::Plane { origin, keep: -out })
                    };
                    met_earlier.push((*i, end, g));
                    crossed.get_or_insert(format!(
                        "{} that cross an earlier one past the corner at ({:.3}, {:.3}, {:.3})",
                        plural(kind),
                        origin.x,
                        origin.y,
                        origin.z
                    ));
                    continue;
                }
                if let Some(&clip) = corner_ends.get(&(picked[*i].edge, v)) {
                    ends[*i][end] = End::Trim(clip);
                    continue;
                }
                if let Some((first, extra)) =
                    corner_trims(body, &picked[*i], &sections[*i], &outlines[*i], v)?
                {
                    ends[*i][end] = End::Trim(first);
                    beyonds[*i][end] = Ok(run::Beyond {
                        extra,
                        ..Default::default()
                    });
                    cornered = true;
                    continue;
                }
                if let Some((clip, j, far)) =
                    closes_behind_cut(body, &picked, (&sections, &outlines), *i, v)
                {
                    // Nothing trims the ring, which closes behind the cut.
                    ends[*i][end] = End::Trim(clip);
                    across.push((
                        (*i, end),
                        (j, end_index(body, picked[j].edge, far)),
                        Vec::new(),
                    ));
                    continue;
                }
                let (s, o) = (&sections[*i], &outlines[*i]);
                let spline = matches!(s.path, Path::Prism { .. });
                ends[*i][end] = wall_end(body, &picked[*i], o, v, spline)?;
                if let End::Exact | End::Trim(Clip::Plane { .. }) = ends[*i][end]
                    && let Some((clip, j, far)) =
                        closes_under_cut(body, &picked, (&sections, &outlines), *i, v)
                {
                    // Nothing past the cut's walls trims the ring, which closes below its floor,
                    // also where its section reaches just to a wall, past which a trim there as
                    // across a flat would leave a step.
                    ends[*i][end] = End::Trim(clip);
                    across.push((
                        (*i, end),
                        (j, end_index(body, picked[j].edge, far)),
                        Vec::new(),
                    ));
                    continue;
                }
                if let End::Trim(flat @ Clip::Plane { origin, keep }) = ends[*i][end]
                    && let Some((clip, j, far, up)) =
                        meets_across_flat(body, &picked, (&sections, &outlines), *i, v, keep)
                {
                    // The flat still trims the ring, which runs on past it only into air, or a
                    // fill into the body.
                    ends[*i][end] = End::Trim(clip);
                    beyonds[*i][end] = Ok(run::Beyond {
                        extra: vec![flat],
                        run: body.vertex(v).point.dist(body.vertex(far).point),
                        ..Default::default()
                    });
                    // A fill's ring must leave its end bare at no gap in the flat, nor its foot over
                    // a gap in the face it rolls on, there past the flat.
                    let walls = if sections[*i].convex {
                        vec![(origin, keep)]
                    } else {
                        vec![(origin, -keep), (body.vertex(v).point, -up)]
                    };
                    across.push(((*i, end), (j, end_index(body, picked[j].edge, far)), walls));
                    continue;
                }
                beyonds[*i][end] = run::beyond(body, &picked, &picked[*i], s, o, v);
                let plain = beyonds[*i][end]
                    .as_ref()
                    .is_ok_and(run::Beyond::takes_nothing);
                // No further wall ends the piece; a concave one past a short edge may be [`spilled`].
                let alone = beyonds[*i][end]
                    .as_ref()
                    .is_ok_and(|b| b.extra.is_empty() && (plain || s.convex));
                if alone && passes_beside(s, o, ends[*i][end], end) {
                    return Err(Error::Unsupported(
                        "a straight blend whose contact misses the cylinder or cone it ends on"
                            .into(),
                    ));
                }
                if alone && turns_beside(s, o, ends[*i][end], end, &sections)? {
                    return Err(Error::Unsupported(
                        "a circular blend whose contact misses the cylinder or cone it ends on"
                            .into(),
                    ));
                }
                run_ends.extend(run_end_face(s, o, ends[*i][end], end));
                // A hollow too short to end the strip leaves the rest to the plane past it.
                if let Ok(b) = &mut beyonds[*i][end]
                    && let [clip @ Clip::Plane { origin, keep }] = b.extra[..]
                    && passes_beside(s, o, ends[*i][end], end)
                    && let Some(along) = leaving(body, picked[*i].edge, v)
                    && keep.dot(along) >= GLANCING
                {
                    let at = body.vertex(v).point;
                    let off = (at - origin).dot(keep).max(0.0) / keep.dot(along);
                    b.run = off + overrun(o, &clip, at, along)?;
                }
                if let Ok(b) = &mut beyonds[*i][end]
                    && let Some(run) =
                        ring_past_short_edge(body, &picked[*i], s, o, ends[*i][end], end, b)
                {
                    b.run = run;
                } else if let Ok(b) = &mut beyonds[*i][end]
                    && let Some((run, behind)) =
                        fill_past_short_edge(body, &picked[*i], s, o, ends[*i][end], end, v)
                {
                    b.run = run;
                    b.behind = Some(behind);
                }
                closes[*i][end] = match ends[*i][end] {
                    End::Exact if plain => Some(strip::Close::Square),
                    End::Trim(Clip::Plane { origin, keep }) if plain => Some(strip::Close::Plane {
                        origin,
                        normal: keep,
                    }),
                    _ => None,
                };
            }
            [i, j] => {
                let (ei, ej) = (
                    end_index(body, picked[*i].edge, v),
                    end_index(body, picked[*j].edge, v),
                );
                // Pieces meeting over a sharp concave corner end on its planes; its tool takes
                // the rest.
                if let (Some(&ci), Some(&cj)) = (
                    corner_ends.get(&(picked[*i].edge, v)),
                    corner_ends.get(&(picked[*j].edge, v)),
                ) {
                    ends[*i][ei] = End::Trim(ci);
                    ends[*j][ej] = End::Trim(cj);
                    continue;
                }
                // Edges across a vertex from each other, sharing no face (a saddle's two convex
                // edges), blend apart: each piece ends as if it met no other.
                if !picked[*i]
                    .faces
                    .iter()
                    .any(|f| picked[*j].faces.contains(f))
                {
                    for (k, end) in [(*i, ei), (*j, ej)] {
                        ends[k][end] = free_end(body, &picked[k], &outlines[k], v)?;
                        beyonds[k][end] =
                            run::beyond(body, &picked, &picked[k], &sections[k], &outlines[k], v);
                    }
                    continue;
                }
                if continues(body, &picked, &sections, &outlines, (*i, ei), (*j, ej), v) {
                    joints.push((*i, *j));
                    closes[*i][ei] = Some(strip::Close::Square);
                    closes[*j][ej] = Some(strip::Close::Square);
                    continue;
                }
                let walls = [(*i, *j), (*j, *i)]
                    .map(|(a, b)| wall_plane(body, &picked[a], &picked[b], body.vertex(v).point));
                let past = bend_between(body, &picked, (*i, *j), v) != Some(sections[*i].convex);
                let cross = |k: usize, mirror: Option<(Point3, Vec3)>| {
                    let (other, end) = if k == 0 { (*j, ej) } else { (*i, ei) };
                    walls[k].map(|wall| strip::Close::Cross {
                        other,
                        end,
                        wall,
                        mirror,
                        past,
                    })
                };
                // Pieces that meet at an angle stay separate tools, cut one after the other: the
                // second cut meets the first's blend surface across it and leaves their crease,
                // where a union of the two would have to resolve their shared faces at a seam.
                // A piece run on onto the next face is no mirror image of its neighbour: the
                // faces they touch past the corner are not one.
                let run_on = [*i, *j]
                    .iter()
                    .any(|&k| sections[k].onto.iter().any(Option::is_some));
                let mitered = if run_on {
                    None
                } else {
                    miter(body, &picked, (*i, *j), v)?
                };
                let check_room = past && !run_on && spills[*i].is_empty() && spills[*j].is_empty();
                let straight_crossing = mitered.is_none()
                    && [*i, *j]
                        .iter()
                        .all(|&k| matches!(sections[k].path, Path::Prism { .. }));
                if check_room && !straight_crossing {
                    check_miter_footprint(body, &picked, &sections, &outlines, [*i, *j], v, &[])?;
                }
                // A diagonal that cuts back along a short stub can run off its free end.
                // Then trim the two cuts against each other. Across an upright of opposite
                // convexity the diagonal extends beyond both ends instead: stopping square
                // at the vertex would miss the whole corner, however short the stub.
                if mitered.is_some() && !past && !outlast(body, &picked, &outlines, (*i, *j), v) {
                    ends[*i][ei] = End::Trim(own_end(body, &picked[*i], v)?);
                    ends[*j][ej] = End::Trim(own_end(body, &picked[*j], v)?);
                    continue;
                }
                if let Some([ci, cj]) = mitered {
                    ends[*i][ei] = End::Trim(ci);
                    ends[*j][ej] = End::Trim(cj);
                    let Clip::Plane { origin, keep } = ci else {
                        unreachable!("a miter is cut on a plane");
                    };
                    closes[*i][ei] = cross(0, Some((origin, keep)));
                    closes[*j][ej] = cross(1, Some((origin, keep)));
                    continue;
                }
                // At a convex corner each edge runs on past the vertex into air, so each piece runs
                // on through the other's wall.
                let into_air = leaves_into_air(body, &picked, &sections, (*i, *j), v);
                // A ring that would run on under a flat, toward the arc across it, where the other
                // piece is the flat's top edge and meets only that arc at the flat's far end, meets
                // that arc on the plane between them as it would with the flat left sharp. The
                // flat's piece still runs on through the ring's wall and takes what lies under it.
                if into_air
                    && let Some((a, ea, clip, met, far, (origin, keep))) =
                        [(*i, ei), (*j, ej)].into_iter().find_map(|(a, ea)| {
                            let Ok(End::Trim(Clip::Plane { origin, keep })) =
                                free_end(body, &picked[a], &outlines[a], v)
                            else {
                                return None;
                            };
                            let (clip, met, far, _) = meets_across_flat(
                                body,
                                &picked,
                                (&sections, &outlines),
                                a,
                                v,
                                keep,
                            )?;
                            Some((a, ea, clip, met, far, (origin, keep)))
                        })
                    && let (b, eb) = if a == *i { (*j, ej) } else { (*i, ei) }
                    && let edge = body.edge(picked[b].edge)
                    && (edge.start == far || edge.end == far)
                    && by_vertex.get(&far).is_some_and(|at| at.len() == 2)
                    && let Ok(tb) = through(body, &picked[b], &outlines[b], v)
                {
                    ends[a][ea] = End::Trim(clip);
                    beyonds[a][ea] = Ok(run::Beyond {
                        extra: vec![Clip::Plane { origin, keep }],
                        run: body.vertex(v).point.dist(body.vertex(far).point),
                        ..Default::default()
                    });
                    across.push((
                        (a, ea),
                        (met, end_index(body, picked[met].edge, far)),
                        vec![(origin, keep)],
                    ));
                    ends[b][eb] = tb;
                    continue;
                }
                if into_air
                    && let (Ok(ti), Ok(tj)) = (
                        through(body, &picked[*i], &outlines[*i], v),
                        through(body, &picked[*j], &outlines[*j], v),
                    )
                {
                    ends[*i][ei] = ti;
                    ends[*j][ej] = tj;
                    creases.push([(*i, ei), (*j, ej)]);
                    // Between plane walls the two blend faces can be built outright as well.
                    closes[*i][ei] = cross(0, None);
                    closes[*j][ej] = cross(1, None);
                    continue;
                }
                // Convex pieces over a convex edge between their walls, at a kink too slight for
                // either to run on through the other's wall by a measure its tangent plane gives:
                // each runs to its own edge's end, on the plane through the vertex square to its
                // edge, its section's own plane there. Past the kink the two half-spaces overlap,
                // and the pieces cut one after the other take the deeper of the two there, which
                // is the two trimmed against each other; what either would take past its own end
                // lies in the air beyond the other's wall.
                let size = outlines[*i].radius.max(outlines[*j].radius);
                if let Some(upright) = kinked_into_air(body, &picked, &sections, (*i, *j), v, size)
                {
                    ends[*i][ei] = End::Trim(own_end(body, &picked[*i], v)?);
                    ends[*j][ej] = End::Trim(own_end(body, &picked[*j], v)?);
                    // Below a glancing angle the two rounds' crease can be built outright too.
                    if glancing(body, &picked, (*i, *j), v) {
                        closes[*i][ei] = Some(strip::Close::Kink {
                            other: *j,
                            end: ej,
                            upright,
                        });
                        closes[*j][ej] = Some(strip::Close::Kink {
                            other: *i,
                            end: ei,
                            upright,
                        });
                    }
                    continue;
                }
                // A ball swinging round a sharp edge bent the other way from the pieces, so little
                // that it stays within the tolerance of them, leaves no patch between them: the
                // two run on to the plane halfway round, where their sections are one.
                if let Kind::Fillet { radius } = kind
                    && let Some((origin, normal)) = corner::slight_swing(body, &picked, v, radius)
                {
                    for (k, end, other, theirs) in [(*i, ei, *j, ej), (*j, ej, *i, ei)] {
                        let keep = corner::keeping(body, picked[k].edge, v, normal);
                        ends[k][end] = End::Trim(Clip::Plane { origin, keep });
                        closes[k][end] = Some(strip::Close::Miter {
                            other,
                            end: theirs,
                            origin,
                            normal: keep,
                        });
                    }
                    continue;
                }
                // On a flat face bounded by lines and circular arcs the wall contacts
                // come to the same point on the upright. Solve for the crease from there
                // to the intersection of the two offset lines or circles. Square-ended
                // tools would miss the material beyond the upright.
                if let Kind::Fillet { radius } = kind
                    && pairs.2.corner_other == CornerOther::Miter
                    && walls.contains(&None)
                    && let Some(upright) = corner::curved_upright(body, &picked, v, radius)
                {
                    for (k, end, other, theirs) in [(*i, ei, *j, ej), (*j, ej, *i, ei)] {
                        closes[k][end] = Some(strip::Close::Kink {
                            other,
                            end: theirs,
                            upright,
                        });
                    }
                    curved_miter = Some(picked[*i].edge);
                    continue;
                }
                // Across a sharp edge between two plane walls, no plane mirroring one piece onto
                // the other, the two blend surfaces cross on a curve of their own.
                if crosses_past(body, &picked, &sections, (*i, *j), v) {
                    if let Kind::Fillet { radius } = kind
                        && sections[*i].convex
                        && bend_between(body, &picked, (*i, *j), v) == Some(false)
                        && rim_cannot_reach(body, &picked[*i], &picked[*j], v, radius)
                    {
                        return Err(Error::InvalidInput(format!(
                            "a fillet of radius {radius} whose ball cannot reach the corner of the hole"
                        )));
                    }
                    if check_room && straight_crossing {
                        let trims = corner_spills(body, &picked, &sections, &outlines, [*i, *j]);
                        check_miter_footprint(
                            body,
                            &picked,
                            &sections,
                            &outlines,
                            [*i, *j],
                            v,
                            &trims,
                        )?;
                    }
                    ends[*i][ei] = free_end(body, &picked[*i], &outlines[*i], v)?;
                    ends[*j][ej] = free_end(body, &picked[*j], &outlines[*j], v)?;
                    closes[*i][ei] = cross(0, None);
                    closes[*j][ej] = cross(1, None);
                    crossings.push([(*i, ei), (*j, ej)]);
                    let at = body.vertex(v).point;
                    crossed.get_or_insert(format!(
                        "{} that cross past the corner at ({:.3}, {:.3}, {:.3})",
                        plural(kind),
                        at.x,
                        at.y,
                        at.z
                    ));
                    continue;
                }
                // Across a sharp edge between walls that are not both planes, bent the other way
                // from the pieces, the two blend surfaces cross on a curve of their own too, from
                // the point both come to that edge at.
                if let Some(upright) = meets_over_hollow(body, &picked, &sections, (*i, *j), v) {
                    ends[*i][ei] = free_end(body, &picked[*i], &outlines[*i], v)?;
                    ends[*j][ej] = free_end(body, &picked[*j], &outlines[*j], v)?;
                    for (k, end, other, theirs) in [(*i, ei, *j, ej), (*j, ej, *i, ei)] {
                        closes[k][end] = Some(strip::Close::Hollow {
                            other,
                            end: theirs,
                            upright,
                        });
                    }
                    crossings.push([(*i, ei), (*j, ej)]);
                    let at = body.vertex(v).point;
                    crossed.get_or_insert(format!(
                        "{} that cross past the corner at ({:.3}, {:.3}, {:.3})",
                        plural(kind),
                        at.x,
                        at.y,
                        at.z
                    ));
                    continue;
                }
                {
                    // A straight and a circular foot can each be swept,
                    // yet their walls close the groove without mirroring
                    // one another. Roll each run into the other wall as
                    // for a groove with a leaning wall.
                    if let Kind::Fillet { radius } = kind
                        && spines.is_empty()
                        && let [group] = groups.as_slice()
                        && !sections[*i].convex
                        && !sections[*j].convex
                        && matches!(sections[*i].path, Path::Prism { .. })
                            != matches!(sections[*j].path, Path::Prism { .. })
                    {
                        match rolled_mixed::blend(
                            ctx, body, &picked, group, radius, kind, pairs.2, feature,
                        ) {
                            Ok(Some(out)) => return Ok(out),
                            Ok(None) | Err(Error::Unsupported(_)) => {}
                            Err(e) => return Err(e),
                        }
                    }
                    let at = body.vertex(v).point;
                    let walls = |pk: &Picked| {
                        pk.faces
                            .map(|f| {
                                let fc = body.face(f);
                                let names: Vec<String> =
                                    fc.names.iter().map(|n| n.to_string()).collect();
                                format!("{}:{}", names.join("|"), fc.surface.kind())
                            })
                            .join(" / ")
                    };
                    return Err(Error::Unsupported(format!(
                        "{} that meet at a vertex other than as mirror images on one plane, at \
                         ({:.3}, {:.3}, {:.3}) between [{}] and [{}]",
                        plural(kind),
                        at.x,
                        at.y,
                        at.z,
                        walls(&picked[*i]),
                        walls(&picked[*j]),
                    )));
                }
            }
            _ => {
                // A saddle's fillets stop at the cube about it, the corner closed after.
                if let Kind::Fillet { radius } = kind
                    && let Some(s) = saddle::find(body, &picked, at, v, radius)
                {
                    for &i in at {
                        ends[i][end_index(body, picked[i].edge, v)] = End::Short(radius);
                    }
                    saddles.push(s);
                    continue;
                }
                // Chamfers miter at the corner, then the plane of their contact points closes it.
                let Kind::Fillet { radius } = kind else {
                    let point = pairs.3 == Corner::Point;
                    let flat =
                        flat_corner::find(body, &picked, &sections, &outlines, at, v, point)?;
                    for &i in at {
                        let end = end_index(body, picked[i].edge, v);
                        ends[i][end] =
                            match corner_trims(body, &picked[i], &sections[i], &outlines[i], v)? {
                                Some((first, extra)) => {
                                    beyonds[i][end] = Ok(run::Beyond {
                                        extra,
                                        ..Default::default()
                                    });
                                    End::Trim(first)
                                }
                                None => free_end(body, &picked[i], &outlines[i], v)?,
                            };
                    }
                    flats.extend(flat);
                    cornered = true;
                    continue;
                };
                let (ball, corner_ends) = match corner_ball(body, &picked, &sections, at, v, radius)
                {
                    Ok(found) => found,
                    Err(why) => {
                        let Some(split) =
                            ridge::find(body, &picked, &sections, at, v, radius, feature)?
                        else {
                            // A skew corner's ball can project behind a vertex.
                            // The edges of the inner polyhedron still join the
                            // centres, even when a strip cannot be cut back.
                            if matches!(why, Error::Unsupported(_))
                                && picked.len() == body.edge_ids().count()
                                && spines.is_empty()
                            {
                                ctx.poll()?;
                                let picks: HashMap<_, _> =
                                    picked.iter().map(|pk| (pk.edge, &pk.pairs)).collect();
                                if picks.len() == picked.len()
                                    && let Ok(out) =
                                        crate::edit::rounded_polytope(body, radius, feature, |e| {
                                            picks[&e]
                                                .iter()
                                                .map(|&p| kind.face_name(feature, p))
                                                .collect()
                                        })
                                {
                                    return Ok(out);
                                }
                            }
                            return Err(why);
                        };
                        for (i, end, e) in ridge::ends(body, &picked, &split, v)? {
                            ends[i][end] = e;
                        }
                        corners.extend(split.balls);
                        ridges.push(split.ridge);
                        continue;
                    }
                };
                // Each round stops where its section passes through the ball's centre.
                for (&i, end) in at.iter().zip(corner_ends) {
                    ends[i][end_index(body, picked[i].edge, v)] = end;
                }
                corners.push((at.clone(), ball));
            }
        }
    }
    for i in 0..picked.len() {
        if (0..2).any(|k| fills_past_rim(&sections[i], &outlines[i], ends[i], k, &spills[i])) {
            return Err(Error::Unsupported(
                "a straight blend whose contact misses the cylinder or cone it ends on".into(),
            ));
        }
    }

    // A ring ends on the plane between it and the arc across a flat only where that arc ends there
    // too.
    if across
        .iter()
        .any(|(a, b, _)| !across.iter().any(|(c, d, _)| (c, d) == (b, a)))
    {
        return Err(Error::InvalidInput(UNDER_END.into()));
    }

    // Balls within the tolerance of taking an edge whole take it whole: a strip no wider than the
    // tolerance is no face. The fillet is the full round, at the radius that is one exactly.
    if let Kind::Fillet { radius } = kind
        && !settled
        && let Some(full) = (0..picked.len()).find_map(|i| whole_edge(&sections[i], ends[i]))
        && full * radius != radius
    {
        let kind = Kind::Fillet {
            radius: full * radius,
        };
        return blend_settled(
            ctx, body, pairs, skip, asked, kind, feature, true, spines, balls,
        );
    }

    // Where every piece ends square, on a plane or at a corner with one other, each blend face is
    // built outright and sewn, with no tool to cut.
    let outright = closes
        .iter()
        .map(|c| Some([c[0]?, c[1]?]))
        .collect::<Option<Vec<_>>>()
        .filter(|_| {
            swallowed.is_empty()
                && saddles.is_empty()
                && corners.is_empty()
                && ridges.is_empty()
                && flats.is_empty()
                && !cornered
                && spills.iter().all(|s| s.is_empty())
                && outlines.iter().all(|o| !o.pole)
                && sections.iter().all(|s| s.onto.iter().all(Option::is_none))
        });
    // A corner that runs off the shared face is trimmed by the face past it, as a tool.
    let outright = outright.filter(|_| {
        crossings.iter().all(|&[(i, _), (j, _)]| {
            corner_spills(body, &picked, &sections, &outlines, [i, j]).is_empty()
        })
    });
    #[cfg(test)]
    let outright = outright.filter(|_| !matches!(FORCE.get(), Some(Method::Tools)));
    let mut miter_tool = None;
    let outright = outright.map(|closes| {
        let names: Vec<BTreeSet<FaceName>> = picked
            .iter()
            .map(|pk| {
                pk.pairs
                    .iter()
                    .map(|&p| kind.face_name(feature, p))
                    .collect()
            })
            .collect();
        let convex: Vec<bool> = sections.iter().map(|s| s.convex).collect();
        let made = strip::strips(
            body, &picked, &sections, &outlines, &closes, &joints, feature,
        )
        .and_then(|(strips, hosts)| {
            sew::sewn_strips(body, &picked, strips, &hosts, &convex, &names, feature)
        });
        // A plane can clip a short arc before its contact reaches the
        // plane. Cut the two pieces and the region between their end
        // sections separately, keeping the same crease as the sewn join.
        if curved_miter.is_some()
            && picked.len() == 2
            && convex.iter().all(|&c| c)
            && matches!(&made,Err(why) if why == strip::MISSED_END)
        {
            miter_tool = Some(strip::kink_tool(
                body, &picked, &sections, &outlines, &closes, &names, feature,
            )?);
        }
        made
    });
    if let Some(edge) = curved_miter
        && miter_tool.is_none()
    {
        // A square-ended tool cannot make this crease. Sew just its connected
        // group first if a separate group needs tools, then pick the rest again.
        if !matches!(outright, Some(Ok(_)))
            && groups.len() > 1
            && let Some(group) = groups
                .iter()
                .find(|g| g.iter().any(|&i| asked[i].edge == edge))
        {
            let first = group.iter().map(|&i| asked[i].clone()).collect();
            let out = blend_picked(ctx, body, pairs, skip, first, kind, feature, spines)?;
            let rest = pick(&out, pairs, skip, false)?;
            return if rest.is_empty() {
                Ok(out)
            } else {
                blend_picked(ctx, &out, pairs, skip, rest, kind, feature, spines)
            };
        }
        return outright
            .ok_or_else(|| {
                Error::Unsupported(
                    "a miter across a cylindrical wall beside an end that cannot be sewn".into(),
                )
            })?
            .map_err(|why| {
                Error::Unsupported(format!("a miter across a cylindrical wall: {why}"))
            });
    }
    // A corner two pieces cross past is built outright where every end beside it can be. Beside
    // an end or a corner that is cut, each piece is cut as a tool, and so is the corner: what the
    // two pieces, run on past each other's wall, share there.
    if let Some(corner) = &crossed {
        match outright {
            Some(Ok(out)) => return Ok(out),
            // Sewing puts a blend's vertex on one of the body's only where the blend takes an
            // edge whole up to it, as a round's contact through a ball's pole takes the seam;
            // elsewhere the tools can.
            Some(Err(why)) if why != sew::ON_BODY_VERTEX => {
                return Err(at_corner(corner, &why));
            }
            Some(Err(_)) | None => {
                // An end that cannot be built at all says why.
                if let Some(why) = beyonds.iter().flatten().find_map(|b| b.as_ref().err()) {
                    return Err(at_corner(corner, why));
                }
                // A corner of two blends that take material away is not cut as a tool: what the
                // two runs share there is not yet shown to be what the higher of them bounds
                // (#155).
                if crossings.iter().any(|[(i, _), _]| sections[*i].convex) {
                    return Err(Error::Unsupported(format!(
                        "{corner}, beside an end or a corner that is cut and not sewn"
                    )));
                }
            }
        }
    }
    let outright = match outright {
        Some(Ok(out)) if !verifying() => {
            #[cfg(test)]
            let sewn_asked = !matches!(FORCE.get(), Some(Method::Tools));
            #[cfg(not(test))]
            let sewn_asked = true;
            if sewn_asked {
                return Ok(out);
            }
            Some(out)
        }
        Some(Ok(out)) => Some(out),
        Some(Err(why)) => {
            if verifying() {
                eprintln!("springrep-blend: {feature} not built outright ({why})");
            }
            None
        }
        None => None,
    };

    // A piece whose corner balls take its whole edge has no tool: the balls meet on the end
    // section they share.
    let mut tools: Vec<Option<Brep>> = Vec::with_capacity(picked.len());
    for i in 0..picked.len() {
        if vanishes(&sections[i], ends[i]) {
            tools.push(None);
            continue;
        }
        let tool = trimmed(
            body,
            &sections[i],
            &outlines[i],
            ends[i],
            &beyonds[i],
            feature,
        )?;
        tools.push(Some(spilled(body, tool, &spills[i], feature)?));
    }
    // The balls at the two ends of such a piece are one sphere.
    for (i, tool) in tools.iter().enumerate() {
        if let (None, Path::Prism { frame, .. }) = (tool, sections[i].path) {
            for (at, ball) in &mut corners {
                if at.contains(&i) {
                    ball.whole = Some(frame.z);
                }
            }
        }
    }
    let verify = verifying();
    let sewing_start = verify.then(std::time::Instant::now);
    let slid = sections.iter().any(|s| s.onto.iter().any(Option::is_some));
    let sew_tools = if spills.iter().any(|s| !s.is_empty()) {
        Err("a concave blend that runs over the edge of its face".to_string())
    } else if slid {
        Err("a fillet that runs on over a tangent edge onto the next face".to_string())
    } else if outlines.iter().any(|o| o.pole) {
        Err("a blend that closes a face to a point on its axis".to_string())
    } else if cornered {
        Err("a blend that ends at a corner of several planes".to_string())
    } else {
        sewing_tools(
            body,
            &picked,
            &tools,
            &Ends {
                sections: &sections,
                outlines: &outlines,
                ends: &ends,
                beyonds: &beyonds,
                creases: &creases,
            },
            feature,
        )
    };
    let names: Vec<BTreeSet<FaceName>> = picked
        .iter()
        .map(|pk| {
            pk.pairs
                .iter()
                .map(|&p| kind.face_name(feature, p))
                .collect()
        })
        .collect();
    let convex: Vec<bool> = sections.iter().map(|s| s.convex).collect();
    let balls: Vec<(Vec<usize>, Ball)> = corners;
    // An earlier round stands in as a piece of its own past the pieces asked for: its section
    // as it was made, ending on the wall its end lies on.
    let crossed_tools = (|| {
        let count = picked.len();
        let mut picked = picked.clone();
        let mut sections = sections.clone();
        let mut outlines = sections
            .iter()
            .map(|s| outline(s, kind))
            .collect::<Result<Vec<_>>>()?;
        let (mut ends, mut names) = (ends.clone(), names.clone());
        for e in &earlier {
            picked.push(e.picked.clone());
            sections.push(e.section);
            outlines.push(outline(&e.section, Kind::Fillet { radius: e.radius })?);
            ends.push([e.stop, End::Exact]);
            names.push(e.names.clone());
        }
        crossings
            .iter()
            .copied()
            .chain(
                met_earlier
                    .iter()
                    .map(|&(i, end, g)| [(i, end), (count + g, 0)]),
            )
            .map(|pair| {
                crossing_tool(
                    body, &picked, count, &sections, &outlines, &ends, &names, pair, kind, feature,
                )
            })
            .collect::<Result<Vec<_>>>()
    })();
    // Each corner tool, the pieces it lies between, and whether it joins the first of them.
    let mut corner_tools: Vec<(usize, usize, Brep, bool)> = Vec::new();
    if let Some(tool) = miter_tool {
        corner_tools.push((0, 1, tool, false));
    }
    // The swings round sharp edges, which sewing closes with their patches.
    let mut swings: Vec<sew::Swing> = Vec::new();
    for sw in swallowed {
        let index = |e: EdgeId| picked.iter().position(|pk| pk.edge == e);
        let (Some(i), Some(j)) = (index(sw.ends[0].0), index(sw.ends[1].0)) else {
            return Err(Error::Numerical(
                "a fillet's corner lost its straight pieces".into(),
            ));
        };
        if sw.arc.is_none() {
            swings.push(sew::Swing {
                pieces: [i, j],
                tool: sw.tool.clone(),
            });
        }
        let k_plate = picked[i]
            .faces
            .iter()
            .position(|&f| f == sw.plate)
            .expect("a corner's piece lies on the plate");
        let mut tool = sw.tool;
        for f in tool.face_ids().collect::<Vec<_>>() {
            let which = tool
                .face(f)
                .names
                .iter()
                .find(|n| n.feature == corner::MARK)
                .cloned();
            let Some(which) = which else { continue };
            tool.face_mut(f).names = match which.face.as_str() {
                "patch" => names[i].union(&names[j]).cloned().collect(),
                "plate" => BTreeSet::from([FaceName::new(SIDE_MARK, format!("{i}_{k_plate}"))]),
                // A sharp corner's ends lie on the pieces' end sections, which they meet face to face.
                "start" | "end" | "axis" => BTreeSet::new(),
                other => {
                    let index = other
                        .strip_prefix("face_")
                        .expect("a corner tool face's name");
                    BTreeSet::from([FaceName::new(SIDE_MARK, format!("r_{index}"))])
                }
            };
        }
        corner_tools.push((i, j, tool, sw.arc.is_some()));
    }
    // The corner tools of rounds run over join the straight pieces as tools: sewing has no patch
    // for them. A swing's patch it sews.
    let sewn = if crossed.is_some() {
        Err("a corner two blends cross past".to_string())
    } else if balls.iter().any(|(_, b)| !b.convex) {
        Err("a fillet with a concave corner ball".to_string())
    } else if let Kind::Fillet { radius } = kind
        && rounds_meet(body, &picked, &sections, &ends, radius)
    {
        Err("a fillet whose rounds of two edges meet".to_string())
    } else if !ridges.is_empty() {
        Err("a fillet whose corner splits along a ridge".to_string())
    } else if corner_tools.len() == swings.len() && saddles.is_empty() {
        sew_tools.and_then(|(tools, beyond)| {
            let balls = joined_balls(&tools, &balls)?;
            sew::sewn(
                body, &picked, &tools, &beyond, &convex, &names, &balls, &swings, feature,
            )
        })
    } else {
        Err("a fillet with a corner patch".to_string())
    };
    let sewn = match outright {
        Some(out) => Ok(out),
        None => sewn,
    };
    let saddled = |out: Result<Brep>| -> Result<Brep> {
        let mut out = out?;
        for s in &saddles {
            out = saddle::close(&out, s, s.edges.map(|i| &names[i]))?;
        }
        flat_corner::finish(out, &flats, feature)
    };
    let sewing = sewing_start.map_or(std::time::Duration::ZERO, |t| t.elapsed());
    #[cfg(test)]
    match FORCE.get() {
        Some(Method::Sewn) => return sewn.map_err(Error::Unsupported),
        Some(Method::Tools) => {
            return saddled(by_tools(
                ctx,
                body,
                &picked,
                &sections,
                tools,
                &names,
                &joints,
                &balls,
                &ridges,
                &corner_tools,
                &crossed_tools?,
                feature,
            ));
        }
        None => {}
    }
    // A swing on a sphere has its patch alone, which sewing takes and no cut can: where sewing
    // fails, those corners are built again as the rounds' pieces cut past each other.
    let patch_only = corner_tools
        .iter()
        .any(|(_, _, tool, _)| tool.solid_ids().next().is_none());
    let tooled = |tools| {
        if patch_only {
            return blend_settled(
                ctx,
                body,
                pairs,
                skip,
                asked.clone(),
                kind,
                feature,
                settled,
                spines,
                false,
            );
        }
        let out = crossed_tools.clone().and_then(|crossed_tools| {
            saddled(by_tools(
                ctx,
                body,
                &picked,
                &sections,
                tools,
                &names,
                &joints,
                &balls,
                &ridges,
                &corner_tools,
                &crossed_tools,
                feature,
            ))
        });
        match (&crossed, out) {
            (Some(corner), Err(Error::Unsupported(why) | Error::Numerical(why))) => {
                Err(Error::Unsupported(format!("{corner}: {why}")))
            }
            (_, out) => out,
        }
    };
    let out = match sewn {
        // Cuts build a swept corner on a sphere as a miter, another solid, so there is nothing to
        // compare.
        Ok(out) if !verify || patch_only => Ok(out),
        Ok(out) => {
            let cutting = std::time::Instant::now();
            let tooled = tooled(tools);
            compare(out, tooled, sewing, cutting.elapsed(), feature)
        }
        Err(why) => {
            if verify {
                eprintln!("springrep-blend: {feature} tool ({why})");
            }
            tooled(tools)
        }
    }?;
    if across.iter().flat_map(|(_, _, walls)| walls).any(|&wall| {
        let ((n, a), (m, b)) = (facing(&out, wall), facing(body, wall));
        n > m || a > b + tol::LINEAR * (1.0 + b)
    }) {
        return Err(Error::InvalidInput(UNDER_END.into()));
    }
    if left_on(body, &out, &run_ends) {
        return Err(Error::Unsupported(
            "a blend on a circle whose end section never clears the cylinder or cone it ends on"
                .into(),
        ));
    }
    if bared(
        body,
        &out,
        &overhung_ends(body, &picked, &sections, &ends, &beyonds),
    ) {
        return Err(Error::Unsupported(
            "a concave blend whose end face, carried on past a short edge, stops it short of the \
             body"
                .into(),
        ));
    }
    Ok(out)
}

#[cfg(test)]
thread_local! {
    /// Sends this thread's fillets on closed edges round the rolling ball even where a constant
    /// section sweeps them, so tests can hold it to the exact construction.
    static ROLLING: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(crate) fn force_rolling(on: bool) {
    ROLLING.set(on);
}

/// The one way tests force this thread's blends to be made, if any.
fn forced() -> Option<()> {
    #[cfg(test)]
    {
        FORCE.get().map(|_| ())
    }
    #[cfg(not(test))]
    {
        None
    }
}

fn rolling_forced() -> bool {
    #[cfg(test)]
    {
        ROLLING.get()
    }
    #[cfg(not(test))]
    {
        false
    }
}

#[cfg(test)]
#[derive(Clone, Copy, Debug)]
enum Method {
    Sewn,
    Tools,
}

#[cfg(test)]
thread_local! {
    /// The one way this thread's blends are made, in tests, in place of sewing with the tools to
    /// fall back on.
    static FORCE: std::cell::Cell<Option<Method>> = const { std::cell::Cell::new(None) };
}

/// Whether blends run both ways and compare (`SPRINGREP_BLEND_VERIFY` set), for a run by hand.
/// Disabled on `wasm32-unknown-unknown`, where `std::time::Instant::now` panics.
fn verifying() -> bool {
    #[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
    {
        false
    }
    #[cfg(not(all(target_arch = "wasm32", target_os = "unknown")))]
    {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("SPRINGREP_BLEND_VERIFY").is_some())
    }
}

/// The sewn result, when it equals the tools' to 1e-9 of its area and volume with the same faces
/// named alike; otherwise an error naming the difference.
fn compare(
    sewn: Brep,
    tooled: Result<Brep>,
    sewing: std::time::Duration,
    cutting: std::time::Duration,
    feature: &str,
) -> Result<Brep> {
    let tooled = match tooled {
        Ok(t) => t,
        Err(e) => {
            eprintln!("springrep-blend: {feature} sewn (tools fail: {e})");
            return Ok(sewn);
        }
    };
    let (sa, sv) = crate::measure::area_and_volume(&sewn);
    let (ta, tv) = crate::measure::area_and_volume(&tooled);
    let (da, dv) = ((sa - ta).abs() / ta.abs(), (sv - tv).abs() / tv.abs());
    let same_names = sewn.name_counts() == tooled.name_counts();
    eprintln!(
        "springrep-blend: {feature} sewn (area {da:.1e}, volume {dv:.1e}, faces {} vs {}, names {}, \
         sewing {:.3} ms, cutting {:.3} ms)",
        sewn.face_count(),
        tooled.face_count(),
        if same_names { "same" } else { "differ" },
        sewing.as_secs_f64() * 1e3,
        cutting.as_secs_f64() * 1e3,
    );
    if da > 1e-9 || dv > 1e-9 || !same_names {
        return Err(Error::InvalidResult(vec![format!(
            "the sewn blend differs from the tools': area {sa} vs {ta}, volume {sv} vs {tv}, \
             names {:?} vs {:?}",
            sewn.name_counts(),
            tooled.name_counts()
        )]));
    }
    Ok(sewn)
}

/// The tool for the corner two pieces cross past, `[(i, end of i), (j, end of j)]`: each piece
/// run on past its end on the other's wall, by more than the other's strip is wide, and kept past
/// that wall; the corner is what the two share. Past the corner the lower of two blends adding
/// material bounds it, as the higher of two taking it away does, and each lies within the other
/// piece's run there.
#[allow(clippy::too_many_arguments)]
fn crossing_tool(
    body: &Brep,
    picked: &[Picked],
    asked: usize,
    sections: &[Section],
    outlines: &[Outline],
    ends: &[[End; 2]],
    names: &[BTreeSet<FaceName>],
    [(i, ei), (j, ej)]: [(usize, usize); 2],
    kind: Kind,
    feature: &str,
) -> Result<(usize, Brep)> {
    let width = |k: usize| {
        outlines[k]
            .reach
            .iter()
            .map(|r| r.1)
            .fold(outlines[k].radius, f64::max)
    };
    // Where a piece has run on onto the next face, the face the two share is not one surface
    // past the corner, and each piece's section stops short of the other's there: the corner
    // is what lies outside both balls, up to whichever face is the body's. Each section is
    // carried on into the body instead, as far as either rises off the shared face and a little
    // more, and the body takes what of the corner lies inside it when the corner is added.
    let slid = i.max(j) >= asked
        || [i, j]
            .iter()
            .any(|&k| sections[k].onto.iter().any(Option::is_some));
    let shared =
        |a: usize, b: usize| (0..2).find(|&k| picked[b].faces.contains(&picked[a].faces[k]));
    let rise = |a: usize, b: usize| -> f64 {
        let Some(k) = shared(a, b) else {
            return 0.0;
        };
        let (s, o) = (&sections[a], &outlines[a]);
        let (dir, w) = o.reach[k];
        (dir * w).dot(-s.n[k]).max(0.0)
    };
    let lift = rise(i, j).max(rise(j, i)) + 0.05 * outlines[i].radius.min(outlines[j].radius);
    let carried = |a: usize, b: usize| -> Result<Outline> {
        let (s, o) = (&sections[a], &outlines[a]);
        let Some(k) = shared(a, b) else {
            return Err(Error::Unsupported(format!(
                "{} that cross past a corner of no shared face",
                plural(kind)
            )));
        };
        let contact = s.p + o.reach[k].0 * o.reach[k].1;
        // Up into the body from the shared face, and back along the wall past the edge: the
        // wall's plane ends the other piece there, so the section is carried on along it.
        let (up, back) = (-s.n[k], -s.m[1 - k]);
        if back.dot(up) <= 0.1 {
            return Err(Error::Unsupported(format!(
                "{} that cross past a corner where a wall lies back along the face they share",
                plural(kind)
            )));
        }
        let (q1, q2) = (
            contact + up * (lift - (contact - s.p).dot(up)),
            s.p + back * (lift / back.dot(up)),
        );
        let own: Vec<NamedSegment> = o.profile.loops[0]
            .segments
            .iter()
            .filter(|sg| {
                let side = SIDES[k];
                !sg.names.iter().any(|n| n == side || n.starts_with(ONTO))
            })
            .cloned()
            .collect();
        let segments = if k == 0 {
            let mut all = vec![
                line(s.p, q2, OVER),
                line(q2, q1, OVER),
                line(q1, contact, OVER),
            ];
            all.extend(own);
            all
        } else {
            let mut all = own;
            all.extend([
                line(contact, q1, OVER),
                line(q1, q2, OVER),
                line(q2, s.p, OVER),
            ]);
            all
        };
        Ok(Outline {
            profile: Profile {
                loops: vec![ProfileLoop { segments }],
            },
            reach: o.reach,
            radius: o.radius.max(lift),
            pole: false,
        })
    };
    let run_on = |a: usize, ea: usize, b: usize| -> Result<Brep> {
        let carried = if slid { Some(carried(a, b)?) } else { None };
        let outline = carried.as_ref().unwrap_or(&outlines[a]);
        // The wall's plane the piece ends on: the one it is trimmed by, or where it ends square,
        // the plane square to its edge through the corner.
        let (origin, keep) = match (ends[a][ea], sections[a].path) {
            (End::Trim(Clip::Plane { origin, keep }), _) => (origin, keep),
            (End::Exact, Path::Prism { frame, .. }) if ea == 0 => (frame.origin, frame.z),
            (End::Exact, Path::Prism { frame, length }) => {
                (frame.origin + frame.z * length, -frame.z)
            }
            _ => {
                return Err(Error::Unsupported(format!(
                    "{} that cross past a corner off a wall's plane",
                    plural(kind)
                )));
            }
        };
        let far = 2.0 * (width(a) + width(b));
        // The other end square at its vertex: trimmed on its own neighbour's wall, a short piece
        // could be cut back into this corner.
        let mut run = [End::Exact; 2];
        run[ea] = End::Short(-far);
        let tool = piece(&sections[a], outline, run, [0.0; 2], feature)?;
        // Kept past the wall alone: the whole tool lies within the box about the corner.
        let mut bb = crate::math::Aabb::EMPTY;
        for f in tool.face_ids() {
            let fb = crate::measure::face_box(&tool, f);
            bb.add(fb.min);
            bb.add(fb.max);
        }
        let reach = 2.0 * (bb.max - bb.min).norm() + far;
        let past = clipped(
            &tool,
            &Clip::Plane {
                origin,
                keep: -keep,
            },
            origin,
            reach,
            feature,
        )?;
        let mut past = marked(past, a, &names[a]);
        // A piece not asked for, an earlier round, has no place among the pieces the sides are
        // found by: its sides lie on its own faces of the body, named by their place there.
        if a >= asked {
            for f in past.face_ids().collect::<Vec<_>>() {
                for k in 0..2 {
                    let mark = FaceName::new(SIDE_MARK, format!("{a}_{k}"));
                    if past.face(f).names.contains(&mark) {
                        past.face_mut(f).names = BTreeSet::from([FaceName::new(
                            SIDE_MARK,
                            format!("r_{}", picked[a].faces[k].index()),
                        )]);
                    }
                }
            }
        }
        Ok(past)
    };
    let (a, b) = (run_on(i, ei, j)?, run_on(j, ej, i)?);
    let corner = ended_at_vertices(boolean::boolean(&a, &b, boolean::Op::Intersection)?);
    // Past a convex edge of the face the two share the body ends, and the corner with it.
    let over = corner_spills(body, picked, sections, outlines, [i, j]);
    Ok((i, spilled(body, corner, &over, feature)?))
}

/// Where the corner two concave pieces `pair` cross past runs off the face they share over that
/// face's convex edges: the corner lies within each piece's strip of that face, and an edge of
/// the face inside both strips bounds the body there, as it does under one piece's strip
/// ([`Spill`]). The faces past such edges, which trim the corner.
fn corner_spills(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    pair: [usize; 2],
) -> Vec<Spill> {
    const SAMPLES: usize = 16;
    let [i, j] = pair;
    let mut spills = Vec::new();
    if sections[i].convex || sections[j].convex || i >= outlines.len() || j >= outlines.len() {
        return spills;
    }
    let Some(k) = (0..2).find(|&k| picked[j].faces.contains(&picked[i].faces[k])) else {
        return spills;
    };
    let shared = picked[i].faces[k];
    // Within a piece's strip of the shared face, across its edge.
    let within = |a: usize, q: Point3| {
        let Some(ka) = (0..2).find(|&ka| picked[a].faces[ka] == shared) else {
            return false;
        };
        let (s, o) = (&sections[a], &outlines[a]);
        let (dir, width) = o.reach[ka];
        let reach = (in_section(s, q).0 - s.p).dot(dir);
        reach > tol::LINEAR && reach < width - tol::LINEAR
    };
    for &lp in &body.face(shared).loops {
        for &c in &body.lp(lp).coedges {
            let edge = body.edge(body.coedge(c).edge);
            let Some(curve) = &edge.curve else { continue };
            let (t0, t1) = edge.range;
            let crossing: Vec<Point3> = (0..=SAMPLES)
                .map(|m| curve.eval(t0 + (t1 - t0) * m as f64 / SAMPLES as f64))
                .filter(|&q| within(i, q) && within(j, q))
                .collect();
            if crossing.is_empty() || run::convex(body, c) != Some(true) {
                continue;
            }
            let width = outlines[i].radius.max(outlines[j].radius);
            if let Some(sp) = run::across(body, c).and_then(|g| {
                spill(
                    body,
                    g,
                    &crossing,
                    width,
                    2.0 * outlines[i].radius,
                    true,
                    None,
                    false,
                )
            }) {
                spills.push(sp);
            }
        }
    }
    spills
}

/// `tool` with each of its edges on a curve of intersection that misses one of its own vertices
/// by more than a hundredth of the tolerance fitted again through its points, ending at those
/// vertices exactly. Where two blends cross past a corner, their crease ends where both are
/// tangent to the face they cross over: the intersection is singular there, and traced it ends
/// only within the square root of its gap, where the two contacts that meet there are exact.
fn ended_at_vertices(mut tool: Brep) -> Brep {
    const POINTS: usize = 64;
    for e in tool.edge_ids().collect::<Vec<_>>() {
        let edge = tool.edge(e);
        let Some(Curve::Intersection(ic)) = &edge.curve else {
            continue;
        };
        let (p, q) = (tool.vertex(edge.start).point, tool.vertex(edge.end).point);
        let (t0, t1) = edge.range;
        let curve = edge.curve.as_ref().expect("matched above");
        let off = curve.eval(t0).dist(p).max(curve.eval(t1).dist(q));
        if off <= 1e-2 * tol::LINEAR {
            continue;
        }
        let mut pts: Vec<Point3> = (0..=POINTS)
            .map(|k| curve.eval(t0 + (t1 - t0) * k as f64 / POINTS as f64))
            .collect();
        pts[0] = p;
        pts[POINTS] = q;
        let [sa, sb] = ic.surfaces.clone();
        let Ok(fitted) = crate::geom::IntersectionCurve::fit(&pts, sa, sb, false) else {
            continue;
        };
        let range = fitted.approx.domain();
        tool.recurve_edge(e, Curve::Intersection(Box::new(fitted)), range);
    }
    tool
}

/// The blend made by cutting each piece from the body, or adding it, with a boolean. A piece with
/// no tool ([`vanishes`]) takes nothing.
#[allow(clippy::too_many_arguments)]
fn by_tools(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    tools: Vec<Option<Brep>>,
    names: &[BTreeSet<FaceName>],
    joints: &[(usize, usize)],
    balls: &[(Vec<usize>, Ball)],
    ridges: &[Brep],
    corners: &[(usize, usize, Brep, bool)],
    crossed: &[(usize, Brep)],
    feature: &str,
) -> Result<Brep> {
    let mut cut_pieces: Vec<(usize, Brep)> = Vec::new();
    let mut add_pieces: Vec<(usize, Brep)> = Vec::new();
    for (i, tool) in tools.into_iter().enumerate() {
        let Some(tool) = tool else { continue };
        let tool = marked(tool, i, &names[i]);
        if sections[i].convex {
            cut_pieces.push((i, tool));
        } else {
            add_pieces.push((i, tool));
        }
    }
    // A corner tool joins the straight piece before it, which it meets face to face on that
    // corner's plane; the piece after it is cut on its own and meets the corner's other plane in
    // the body. Joining both would close a ring of pieces round a closed chain.
    // A sharp concave corner's tool is cut on its own once both pieces are: its patch comes to a
    // point on the concave edge, which a join would put on the piece's side.
    let mut apart: Vec<(bool, Brep)> = Vec::new();
    for (i, _j, corner, joins) in corners {
        if !joins {
            apart.push((sections[*i].convex, corner.clone()));
            continue;
        }
        let pieces = if sections[*i].convex {
            &mut cut_pieces
        } else {
            &mut add_pieces
        };
        let Some(pi) = pieces.iter().position(|p| p.0 == *i) else {
            return Err(Error::Numerical(
                "a fillet's corner lost the piece it joins".into(),
            ));
        };
        let facts = shared_edges(&pieces[pi].1, corner);
        pieces[pi].1 = boolean::boolean_in(ctx, &pieces[pi].1, corner, boolean::Op::Union, &facts)?;
    }
    // The corner two pieces cross past joins the first of them, which it meets face to face on
    // the other's wall.
    for (i, corner) in crossed {
        let pieces = if sections[*i].convex {
            &mut cut_pieces
        } else {
            &mut add_pieces
        };
        let Some(pi) = pieces.iter().position(|p| p.0 == *i) else {
            return Err(Error::Numerical(
                "a corner two blends cross past lost its piece".into(),
            ));
        };
        let facts = shared_edges(&pieces[pi].1, corner);
        pieces[pi].1 = boolean::boolean_in(ctx, &pieces[pi].1, corner, boolean::Op::Union, &facts)?;
    }
    let rings: Vec<bool> = cut_pieces
        .iter()
        .map(|(i, _)| matches!(sections[*i].path, Path::Ring { .. }))
        .collect();
    let alone = joints.is_empty()
        && corners.is_empty()
        && crossed.is_empty()
        && ridges.is_empty()
        && balls.is_empty();
    let mut cuts = joined(joints, cut_pieces)?;
    let mut adds = joined(joints, add_pieces)?;
    // First: on the body as it is, the patch's point lies on the concave edge alone, where once
    // the pieces are cut it would land on the vertex their ends and the walls' rims meet at.
    for (convex, corner) in apart.into_iter().rev() {
        if convex {
            cuts.insert(0, corner);
        } else {
            adds.insert(0, corner);
        }
    }
    cuts.extend(ridges.iter().cloned());

    for (_, ball) in balls {
        let tool = corner_tool(ball, feature)?;
        if ball.convex {
            cuts.push(tool);
        } else {
            adds.push(tool);
        }
    }

    let mut out = body.clone();
    for tool in adds {
        let (tool, facts) = sides_on_body(tool, body, picked, &out);
        out = boolean::boolean_in(ctx, &out, &tool, boolean::Op::Union, &facts)?;
    }
    let cut = |out: Brep, tool: Brep| {
        let (tool, facts) = sides_on_body(tool, body, picked, &out);
        boolean::boolean_in(ctx, &out, &tool, boolean::Op::Difference, &facts)
    };
    // Pieces cut alone commute. Where a straight piece cut after the arcs of its rim fails to
    // split the faces their rounds left, or to close the solid, the straight pieces are cut first.
    if alone && !rings.is_sorted() {
        return match cuts.iter().cloned().try_fold(out.clone(), cut) {
            Err(Error::Numerical(_) | Error::InvalidResult(_)) => {
                let (straight, round): (Vec<_>, Vec<_>) =
                    cuts.into_iter().zip(rings).partition(|&(_, ring)| !ring);
                straight
                    .into_iter()
                    .chain(round)
                    .map(|(tool, _)| tool)
                    .try_fold(out, cut)
            }
            result => result,
        };
    }
    cuts.into_iter().try_fold(out, cut)
}

/// The face cuts ([`boolean::FaceCut`]) for every pair of a face of `a` and one of `b` whose
/// surfaces both hold the whole of a stretch of one of `creases` and whose boxes reach it: where
/// the creases are where those surfaces meet, found from what they were made from, the boolean
/// takes them whole. A crease's stretches that one pair holds one after another are given as one
/// curve ([`stretches_joined`]): the boolean takes a curve's end inside both faces for where the meeting
/// stops.
pub(super) fn cuts_along(
    a: &Brep,
    b: &Brep,
    creases: &[rolling::tool::Crease],
) -> Vec<boolean::FaceCut> {
    let holding = |x: &Brep, c: &crate::geom::BSpline| -> Vec<FaceId> {
        let range = c.domain();
        let at: Vec<Point3> = (0..=16)
            .map(|k| c.eval(range.0 + (range.1 - range.0) * k as f64 / 16.0))
            .collect();
        x.face_ids()
            .filter(|&f| {
                let s = &x.face(f).surface;
                let bx = crate::measure::face_box(x, f);
                let pad = 10.0 * tol::LINEAR;
                at.iter()
                    .any(|p| (0..3).all(|k| p[k] >= bx.min[k] - pad && p[k] <= bx.max[k] + pad))
                    && at
                        .iter()
                        .all(|&p| boolean::csi::signed_distance(s, p).abs() <= tol::LINEAR)
            })
            .collect()
    };
    let mut out: Vec<boolean::FaceCut> = Vec::new();
    let mut give = |pair: [FaceId; 2], run: &[crate::geom::BSpline]| {
        let Ok(c) = stretches_joined(run) else { return };
        let curve = Curve::BSpline(c);
        let range = curve.domain();
        match out.iter_mut().find(|x| x.faces == pair) {
            Some(x) => x.curves.push((curve, range)),
            None => out.push(boolean::FaceCut {
                faces: pair,
                curves: vec![(curve, range)],
                points: Vec::new(),
            }),
        }
    };
    for crease in creases {
        let pairs: Vec<Vec<[FaceId; 2]>> = crease
            .iter()
            .map(|c| {
                let hb = holding(b, c);
                holding(a, c)
                    .into_iter()
                    .flat_map(|fa| hb.iter().map(move |&fb| [fa, fb]))
                    .collect()
            })
            .collect();
        // Each pair's runs of stretches it holds one after another.
        let mut seen: Vec<[FaceId; 2]> = Vec::new();
        for ps in &pairs {
            for &pair in ps {
                if seen.contains(&pair) {
                    continue;
                }
                seen.push(pair);
                let mut k = 0;
                while k < crease.len() {
                    if !pairs[k].contains(&pair) {
                        k += 1;
                        continue;
                    }
                    let first = k;
                    while k < crease.len() && pairs[k].contains(&pair) {
                        k += 1;
                    }
                    give(pair, &crease[first..k]);
                }
            }
        }
    }
    out
}

/// Clamped splines, each starting where the one before it ends and running on along the same
/// tangent, as one spline through each joint with a knot of full multiplicity there: each
/// stretch's parameter is scaled so the joined spline runs on at one speed across each joint, as
/// well as in one direction, and steps only in curvature, as a crease does where the laws of the
/// surfaces it lies on change.
fn stretches_joined(parts: &[crate::geom::BSpline]) -> Result<crate::geom::BSpline> {
    let Some(first) = parts.first() else {
        return Err(Error::InvalidInput("no stretch to join".into()));
    };
    if parts.len() == 1 {
        return Ok(first.clone());
    }
    let degree = first.degree();
    let mut knots: Vec<f64> = vec![first.domain().0; degree + 1];
    let mut ctrl: Vec<Vec3> = vec![first.control_points()[0]];
    // Where the stretch starts in the joined parameter, and how much its own is scaled by there.
    let (mut at, mut scale) = (first.domain().0, 1.0f64);
    for (i, part) in parts.iter().enumerate() {
        let (d0, d1) = part.domain();
        let k = part.knots();
        let clamped = k[..=degree].iter().all(|&t| t == d0)
            && k[k.len() - degree - 1..].iter().all(|&t| t == d1);
        if part.degree() != degree || !clamped || part.is_periodic() {
            return Err(Error::InvalidInput(
                "stretches to join differ in kind".into(),
            ));
        }
        if i > 0 {
            let before = &parts[i - 1];
            let speed = before.eval_ders(before.domain().1, 1)[1].norm() / scale;
            let own = part.eval_ders(d0, 1)[1].norm();
            if speed <= 0.0 || own <= 0.0 {
                return Err(Error::InvalidInput("a stretch to join stops".into()));
            }
            scale = own / speed;
        }
        knots.extend(
            k[degree + 1..k.len() - degree - 1]
                .iter()
                .map(|t| at + (t - d0) * scale),
        );
        at += (d1 - d0) * scale;
        knots.extend(std::iter::repeat_n(at, degree));
        let c = part.control_points();
        // The joint: where the stretch before ends and this one starts, a hair apart where each
        // was settled from its own start.
        let last = ctrl.len() - 1;
        ctrl[last] = (ctrl[last] + c[0]) * 0.5;
        ctrl.extend_from_slice(&c[1..]);
    }
    knots.push(at);
    crate::geom::BSpline::new(degree, knots, ctrl)
}

/// Each edge of one solid that lies on a face of the other, as facts for a boolean of the two. A
/// corner patch is tangent to the pieces it joins along the curves they share, where a boolean left
/// to find the meeting finds it only to within the band the two stay within the tolerance over.
/// Each edge is checked along its length before it is given.
///
/// An edge whose middle lies outside the box that holds a face, by more than any point the face's
/// domain counts as on it, is not one of them, and is not measured against its surface; the
/// domain is built only for a face some edge lies on the surface of.
pub(crate) fn shared_edges(a: &Brep, b: &Brep) -> Facts {
    let mut facts = Facts::default();
    for (side, own, other) in [(0, a, b), (1, b, a)] {
        let samples: Vec<(EdgeId, [Point3; 17])> = own
            .edge_ids()
            .filter_map(|e| {
                let x = own.edge(e);
                let c = x.curve.as_ref()?;
                let at = std::array::from_fn(|k| {
                    c.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 16.0)
                });
                Some((e, at))
            })
            .collect();
        for f in other.face_ids() {
            let s = &other.face(f).surface;
            let bx = crate::measure::face_box(other, f);
            let pad = 10.0 * tol::LINEAR;
            let beside = |p: Point3| {
                p.x >= bx.min.x - pad
                    && p.x <= bx.max.x + pad
                    && p.y >= bx.min.y - pad
                    && p.y <= bx.max.y + pad
                    && p.z >= bx.min.z - pad
                    && p.z <= bx.max.z + pad
            };
            let mut dom = None;
            for (e, at) in &samples {
                if !beside(at[8]) {
                    continue;
                }
                let on = at
                    .iter()
                    .all(|&p| boolean::csi::signed_distance(s, p).abs() <= 0.1 * tol::LINEAR);
                if !on {
                    continue;
                }
                let dom = dom.get_or_insert_with(|| boolean::face_domain(other, f));
                if dom.locate(at[8]) != boolean::domain::Where::Outside {
                    facts.on_face.push(OnFace {
                        side,
                        edge: *e,
                        face: f,
                    });
                }
            }
        }
    }
    facts
}

/// The names a piece's section sides sweep into faces with: side `k` lies on the picked edge's
/// face `k`.
const SIDES: [&str; 2] = ["side_0", "side_1"];

/// What a side face of a piece is marked with until the tool meets the body: the piece and side.
const SIDE_MARK: &str = "#side";

/// `tool` with its side marks dropped, and the fact that every edge of a side face lies on each
/// face of `out` on the surface of the body face that side was swept along.
fn sides_on_body(mut tool: Brep, body: &Brep, picked: &[Picked], out: &Brep) -> (Brep, Facts) {
    let mut facts = Facts::default();
    for f in tool.face_ids().collect::<Vec<_>>() {
        let marks: Vec<(usize, usize)> = tool
            .face(f)
            .names
            .iter()
            .filter(|n| n.feature == SIDE_MARK)
            .filter_map(|n| {
                let (i, k) = n.face.split_once('_')?;
                Some((i.parse().ok()?, k.parse().ok()?))
            })
            .collect();
        // A corner tool's face on a body face no piece lies on: `r_<index>` names it.
        let bodies: Vec<FaceId> = tool
            .face(f)
            .names
            .iter()
            .filter(|n| n.feature == SIDE_MARK)
            .filter_map(|n| n.face.strip_prefix("r_")?.parse::<usize>().ok())
            .filter_map(|ix| body.face_ids().nth(ix))
            .collect();
        if marks.is_empty() && bodies.is_empty() {
            continue;
        }
        let edges: BTreeSet<EdgeId> = tool
            .face(f)
            .loops
            .iter()
            .flat_map(|&lp| tool.lp(lp).coedges.iter().map(|&c| tool.coedge(c).edge))
            .filter(|&e| tool.edge(e).curve.is_some())
            .collect();
        let mut on: BTreeSet<FaceId> = BTreeSet::new();
        let walls = marks
            .iter()
            .map(|&(i, k)| picked[i].faces[k])
            .chain(bodies.iter().copied());
        for w in walls {
            let wall = &body.face(w).surface;
            on.extend(
                out.face_ids()
                    .filter(|&g| boolean::same_domain(&out.face(g).surface, wall)),
            );
        }
        // Faces apart on one surface (two plates' rounds on one cylinder) each hold only their
        // own stretch of it: an edge lies on a face only where its middle lies inside it.
        for &face in &on {
            let dom = boolean::face_domain(out, face);
            for &edge in &edges {
                let x = tool.edge(edge);
                let Some(c) = &x.curve else { continue };
                if dom.locate(c.eval(0.5 * (x.range.0 + x.range.1)))
                    == boolean::domain::Where::Outside
                {
                    continue;
                }
                facts.on_face.push(OnFace {
                    side: 1,
                    edge,
                    face,
                });
            }
        }
        tool.face_mut(f).names.clear();
    }
    (tool, facts)
}

fn plural(kind: Kind) -> &'static str {
    match kind {
        Kind::Chamfer { .. } => "chamfers",
        Kind::Fillet { .. } => "fillets",
    }
}

pub(crate) fn has_name(body: &Brep, f: FaceId, name: &str) -> bool {
    body.face(f).names.iter().any(|n| n.to_string() == name)
}

pub(crate) fn picked_edges(body: &Brep, pair: &EdgeName) -> Result<Vec<EdgeId>> {
    let pairs = Pairs(&[*pair], CHAIN_ANGLE, Rims::RIDE, Corner::Either);
    Ok(pick(body, pairs, &Skip::default(), true)?
        .into_iter()
        .map(|pk| pk.edge)
        .collect())
}

/// Every edge each pair names, in edge order, then every edge a picked one runs on into within
/// `chain_angle`, over a face the two share and with the same convexity: a blend runs round the
/// whole chain of each edge it names, tangent or kinked that slightly. An edge two pairs pick is
/// blended once and carries both pairs' names.
fn pick(
    body: &Brep,
    Pairs(pairs, chain_angle, ..): Pairs,
    skip: &Skip,
    strict: bool,
) -> Result<Vec<Picked>> {
    let picked = named(body, pairs, skip, strict)?;
    let mut out = follow(body, picked, skip, chain_angle, |_| {});
    let missed = skip.missed(body, &out);
    if missed.is_empty() {
        return Ok(out);
    }
    out.extend(missed);
    Ok(run_on(body, out, chain_angle))
}

fn follow(
    body: &Brep,
    picked: Vec<Picked>,
    skip: &Skip,
    chain_angle: f64,
    link: impl FnMut(usize),
) -> Vec<Picked> {
    // Keep the order and sides the pairs picked. Only where several indices name the same
    // two faces do we need to follow the picks separately to tell whose rim each piece is.
    let shared = |pk: &&Picked| !skip.given.is_empty() && pk.pairs.len() > 1;
    let mut reached: HashMap<EdgeId, BTreeSet<usize>> = HashMap::default();
    for pk in picked.iter().filter(shared) {
        let mut seed = pk.clone();
        seed.pairs = skip.own(body, pk.edge);
        for link in run_on(body, vec![seed], chain_angle) {
            reached.entry(link.edge).or_default().extend(link.pairs);
        }
    }
    let mut out = run_from(body, picked, chain_angle, link);
    for pk in &mut out {
        if let Some(indices) = reached.get(&pk.edge)
            && !pk.pairs.is_disjoint(indices)
        {
            pk.pairs.retain(|i| indices.contains(i));
        }
    }
    out
}

/// The edges named directly, before following their chains. A variable radius needs one such edge.
fn named(body: &Brep, pairs: &[EdgeName], skip: &Skip, strict: bool) -> Result<Vec<Picked>> {
    let mut uses: HashMap<EdgeId, Vec<CoedgeId>> = HashMap::default();
    for c in body.coedge_ids() {
        uses.entry(body.coedge(c).edge).or_default().push(c);
    }
    let two_faced = |e: EdgeId| -> Option<([FaceId; 2], [CoedgeId; 2])> {
        let cs = uses.get(&e).filter(|cs| cs.len() == 2)?;
        let fs = [body.coedge_face(cs[0]), body.coedge_face(cs[1])];
        (fs[0] != fs[1]).then_some((fs, [cs[0], cs[1]]))
    };
    let mut out: Vec<Picked> = Vec::new();
    let mut index: HashMap<EdgeId, usize> = HashMap::default();
    let carriers = |name: &str| -> BTreeSet<FaceId> {
        body.face_ids()
            .filter(|&f| has_name(body, f, name))
            .collect()
    };
    for (i, pair) in pairs.iter().enumerate() {
        let (a, b) = (pair.a, pair.b);
        let (on_a, on_b) = if pair.exact {
            (carriers(a), carriers(b))
        } else {
            (faces_named(body, a), faces_named(body, b))
        };
        let mut found = false;
        for e in body.edge_ids() {
            let Some((fs, cs)) = two_faced(e) else {
                continue;
            };
            let order = if on_a.contains(&fs[0]) && on_b.contains(&fs[1]) {
                [0, 1]
            } else if on_a.contains(&fs[1]) && on_b.contains(&fs[0]) {
                [1, 0]
            } else {
                continue;
            };
            let given = |o| skip.given.contains(&o);
            if !skip.given.is_empty() && !skip.original(body, e).is_some_and(given) {
                continue;
            }
            found = true;
            if let Some(&k) = index.get(&e) {
                out[k].pairs.insert(i);
                // Two edges between the same faces may be picked from opposite sides.
                if skip.on_face && skip.given.get(i).copied() == skip.original(body, e) {
                    out[k].faces = order.map(|k| fs[k]);
                    out[k].coedges = order.map(|k| cs[k]);
                }
                continue;
            }
            index.insert(e, out.len());
            out.push(Picked {
                edge: e,
                pairs: BTreeSet::from([i]),
                faces: order.map(|k| fs[k]),
                coedges: order.map(|k| cs[k]),
            });
        }
        let at_contact = || {
            body.radial_edges().any(|e| {
                let fs: Vec<FaceId> = body
                    .edge_uses(e)
                    .iter()
                    .map(|&c| body.coedge_face(c))
                    .collect();
                fs.iter().any(|f| on_a.contains(f)) && fs.iter().any(|f| on_b.contains(f))
            })
        };
        if !found && strict && at_contact() {
            return Err(Error::Unsupported(format!(
                "blending where faces {a} and {b} meet, along which the solid touches itself"
            )));
        }
        // Picked again after some of a feature's edges are blended, a pair may have none left.
        if !found && strict {
            return invalid(format!("no edge where a face {a} meets a face {b}"));
        }
    }
    // A blend's end there would cut the contact away from one of the pieces that touch.
    let (_, contact) = crate::check::contacts(body);
    if let Some(v) = out
        .iter()
        .flat_map(|pk| {
            let e = body.edge(pk.edge);
            [e.start, e.end]
        })
        .find(|v| contact.contains(v))
    {
        let p = body.vertex(v).point;
        return Err(Error::Unsupported(format!(
            "blending an edge up to ({:.6}, {:.6}, {:.6}), where the solid touches itself",
            p.x, p.y, p.z
        )));
    }

    Ok(out)
}

/// `picked`, then every edge a picked one runs on into within `chain_angle`, over a face the
/// two share and with the same convexity, each carrying the pairs of the edge it runs on from.
fn run_on(body: &Brep, picked: Vec<Picked>, chain_angle: f64) -> Vec<Picked> {
    run_from(body, picked, chain_angle, |_| {})
}

/// Calls `link` with the index of the edge each new piece continues.
fn run_from(
    body: &Brep,
    mut out: Vec<Picked>,
    chain_angle: f64,
    mut link: impl FnMut(usize),
) -> Vec<Picked> {
    let mut uses: HashMap<EdgeId, Vec<CoedgeId>> = HashMap::default();
    for c in body.coedge_ids() {
        uses.entry(body.coedge(c).edge).or_default().push(c);
    }
    let two_faced = |e: EdgeId| -> Option<([FaceId; 2], [CoedgeId; 2])> {
        let cs = uses.get(&e).filter(|cs| cs.len() == 2)?;
        let fs = [body.coedge_face(cs[0]), body.coedge_face(cs[1])];
        (fs[0] != fs[1]).then_some((fs, [cs[0], cs[1]]))
    };
    let mut index: HashMap<EdgeId, usize> =
        out.iter().enumerate().map(|(k, pk)| (pk.edge, k)).collect();
    let mut at_vertex: HashMap<VertexId, Vec<EdgeId>> = HashMap::default();
    for e in body.edge_ids() {
        let edge = body.edge(e);
        if edge.curve.is_none() || edge.start == edge.end {
            continue;
        }
        at_vertex.entry(edge.start).or_default().push(e);
        at_vertex.entry(edge.end).or_default().push(e);
    }
    let mut k = 0;
    while k < out.len() {
        let pk = out[k].clone();
        k += 1;
        let edge = body.edge(pk.edge);
        if edge.start == edge.end {
            continue;
        }
        for v in [edge.start, edge.end] {
            let Some(d) = leaving(body, pk.edge, v) else {
                continue;
            };
            let p = body.vertex(v).point;
            let convex = run::convex(body, pk.coedges[0]);
            // The edge that runs on here: one that leaves within `chain_angle` of the way the
            // picked edge arrives, the nearest where several do.
            let mut next: Option<(f64, Picked)> = None;
            for &e in at_vertex.get(&v).into_iter().flatten() {
                if index.contains_key(&e) {
                    continue;
                }
                let Some((fs, cs)) = two_faced(e) else {
                    continue;
                };
                let Some(d2) = leaving(body, e, v) else {
                    continue;
                };
                let turn = d.dot(-d2).clamp(-1.0, 1.0).acos();
                if turn > chain_angle && !tangent(d, -d2) {
                    continue;
                }
                // The face it shares keeps its place. Where it runs straight on, the other must
                // meet the picked edge's other face tangentially, so the two sections are one;
                // at a kink, where those faces meet along a crease, it must be of the same
                // convexity, and the corner there is the one the two edges make named. An edge
                // between the same two faces that `skip` kept from the names' pick runs on here
                // all the same.
                let Some((s, o)) = (0..2)
                    .flat_map(|s| (0..2).map(move |o| (s, o)))
                    .find(|&(s, o)| fs[o] == pk.faces[s])
                else {
                    continue;
                };
                let (here, there) = (pk.faces[1 - s], fs[1 - o]);
                let order = if s == 0 { [o, 1 - o] } else { [1 - o, o] };
                if tangent(d, -d2) {
                    if !tangent(outward(body, here, p), outward(body, there, p)) {
                        continue;
                    }
                } else if convex.is_none() || run::convex(body, cs[order[0]]) != convex {
                    continue;
                }
                if next.as_ref().is_some_and(|(t, _)| *t <= turn) {
                    continue;
                }
                next = Some((
                    turn,
                    Picked {
                        edge: e,
                        pairs: pk.pairs.clone(),
                        faces: order.map(|i| fs[i]),
                        coedges: order.map(|i| cs[i]),
                    },
                ));
            }
            if let Some((_, picked)) = next {
                link(k - 1);
                index.insert(picked.edge, out.len());
                out.push(picked);
            }
        }
    }
    out
}

/// The most an edge may turn from the way the last edge of a blend's chain arrives and still run
/// on in the chain unless the options say otherwise, 5° (π/36). An edge that turns by more ends the
/// chain there; one that turns by less but not at all meets the last at a kink, where the corner is
/// the one the two make named.
pub(crate) const CHAIN_ANGLE: f64 = std::f64::consts::PI / 36.0;

/// Whether two unit directions agree within the tangency tolerance.
fn tangent(a: Vec3, b: Vec3) -> bool {
    a.dot(b) > 0.0 && a.cross(b).norm() <= tol::TANGENT
}

/// The unit direction in which edge `e` leaves its vertex `v`.
fn leaving(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let edge = body.edge(e);
    let curve = edge.curve.as_ref()?;
    if v == edge.start {
        curve.d1(edge.range.0).1.unit()
    } else {
        curve.d1(edge.range.1).1.unit().map(|d| -d)
    }
}

/// 0 when `v` is the edge's start, 1 when it is its end.
fn end_index(body: &Brep, e: EdgeId, v: VertexId) -> usize {
    usize::from(body.edge(e).start != v)
}

/// The picked edges at each vertex.
fn picked_at_vertices(body: &Brep, picked: &[Picked]) -> HashMap<VertexId, Vec<usize>> {
    let mut out: HashMap<VertexId, Vec<usize>> = HashMap::default();
    for (i, pk) in picked.iter().enumerate() {
        let e = body.edge(pk.edge);
        if e.start == e.end {
            continue;
        }
        out.entry(e.start).or_default().push(i);
        out.entry(e.end).or_default().push(i);
    }
    out
}

/// Why a ball of `radius` cannot roll along the picked edge `pk`.
///
/// The ball cannot roll along an edge both of whose faces curve toward it everywhere, each round a
/// line or a point, at radii less than the ball's: cylinders, spheres or tori's tubes whose inside
/// the ball stands in, as it does in the solid at a convex edge and outside it at a concave one.
/// Neither face holds a ball that large from that side anywhere, so the ball touches neither.
/// Where only one does, the ball may still pivot round the edge touching the other, as it does
/// over an earlier round smaller than it, so that is no reason. Nor is an edge the chain only runs
/// on into beside an earlier round smaller than the ball: there the earlier round can run on round
/// the new one at its own radius, as if the two had been made the other way round.
fn too_tight(body: &Brep, picked: &[Picked], i: usize, radius: f64) -> Option<String> {
    edge_too_tight(body, picked[i].edge, radius, false)
}

/// [`too_tight`] for the edge `edge`.
fn edge_too_tight(body: &Brep, edge: EdgeId, radius: f64, include_equal: bool) -> Option<String> {
    let &[c, o] = body.edge_uses(edge) else {
        return None;
    };
    let convex = run::convex(body, c)?;
    let e = body.edge(edge);
    let p = e.curve.as_ref()?.eval(0.5 * (e.range.0 + e.range.1));
    // How tightly face `f` curves toward the ball, where it does so everywhere round a line or a
    // point more tightly than the ball.
    let tight = |f: FaceId| -> Option<f64> {
        let (centre, bend) = match &body.face(f).surface {
            Surface::Cylinder(c) => {
                let z = c.frame.z;
                (c.frame.origin + z * (p - c.frame.origin).dot(z), c.radius)
            }
            Surface::Sphere(s) => (s.frame.origin, s.radius),
            Surface::Torus(t) => {
                let (o, z) = (t.frame.origin, t.frame.z);
                let flat = (p - o) - z * (p - o).dot(z);
                (o + flat.unit()? * t.major, t.minor.abs())
            }
            _ => return None,
        };
        let n = outward(body, f, p);
        let ball = if convex { -n } else { n };
        let tight = if include_equal {
            radius >= bend
        } else {
            radius > bend + tol::LINEAR
        };
        (tight && (centre - p).dot(ball) > 0.0).then_some(bend)
    };
    let (fa, fb) = (body.coedge_face(c), body.coedge_face(o));
    let (ba, bb) = (tight(fa)?, tight(fb)?);
    Some(format!(
        "a fillet of radius {radius} too large for faces {} and {}, which curve toward its ball \
         at radii {ba} and {bb}",
        face_label(body, fa),
        face_label(body, fb)
    ))
}

/// At the crease of two earlier rounds neither face continues by name, but both
/// continue tangentially. Keep the coedge on each side going the same way.
fn follow_creases(body: &Brep, chain: &mut Vec<Picked>, radius: f64) {
    for (v, at) in picked_at_vertices(body, chain) {
        let [i] = at[..] else { continue };
        let pk = &chain[i];
        let Some(on) = leaving(body, pk.edge, v).map(|d| -d) else {
            continue;
        };
        let p = body.vertex(v).point;
        let mut next = body.edge_ids().filter_map(|edge| {
            let x = body.edge(edge);
            if (x.start != v && x.end != v)
                || !leaving(body, edge, v).is_some_and(|d| tangent(on, d))
            {
                return None;
            }
            let &[c, d] = body.edge_uses(edge) else {
                return None;
            };
            let coedges = if (body.coedge_start(c) == v) == (body.coedge_end(pk.coedges[0]) == v) {
                [c, d]
            } else {
                [d, c]
            };
            let faces = coedges.map(|c| body.coedge_face(c));
            for (before, after) in pk.faces.into_iter().zip(faces) {
                if !matches!(&body.face(after).surface, Surface::Cylinder(c) if c.radius > radius)
                    || round_of(body, after).is_none()
                    || !tangent(outward(body, before, p), outward(body, after, p))
                {
                    return None;
                }
            }
            Some(Picked {
                edge,
                coedges,
                faces,
                pairs: pk.pairs.clone(),
            })
        });
        if let Some(link) = next.next()
            && next.next().is_none()
            && !chain.iter().any(|pk| pk.edge == link.edge)
        {
            chain.push(link);
        }
    }
}

/// An earlier round: a face that is the envelope of one ball rolled between two others.
struct Redo {
    face: FaceId,
    radius: f64,
    /// The names of the two faces it rounds.
    between: [BTreeSet<FaceName>; 2],
}

/// A convex toroidal round crossed at both ends by the selected chains.
/// At or beyond its tube radius the ball cannot trace the old round.
fn crossed_tube(body: &Brep, picked: &[Picked], radius: f64) -> Option<Redo> {
    let mut tubes: BTreeSet<_> = picked
        .iter()
        .flat_map(|pk| pk.faces)
        .filter(|&f| {
            let face = body.face(f);
            matches!(&face.surface, Surface::Torus(t) if radius >= t.minor && !face.reversed)
        })
        .collect();
    if tubes.len() != 1 {
        return None;
    }
    let f = tubes.pop_first()?;
    let ends = picked.iter().filter(|pk| pk.faces.contains(&f)).count();
    if ends != 2 {
        return None;
    }
    round_of(body, f)
}

impl Redo {
    /// The unique edge where the two supports meet after removing this round.
    fn edge(&self, body: &Brep) -> Result<EdgeId> {
        let mut edges = body.edge_ids().filter(|&edge| {
            let &[c, d] = body.edge_uses(edge) else {
                return false;
            };
            let names = |c| &body.face(body.coedge_face(c)).names;
            (names(c) == &self.between[0] && names(d) == &self.between[1])
                || (names(c) == &self.between[1] && names(d) == &self.between[0])
        });
        if let Some(edge) = edges.next()
            && edges.next().is_none()
        {
            return Ok(edge);
        }
        Err(Error::Unsupported(
            "an earlier round run on round a later one, whose faces do not meet again along one edge"
                .into(),
        ))
    }
}

/// The earlier rounds a fillet of `radius` must be made before, where its chain `picked` runs on
/// at an end, straight on, into an edge both of whose faces are rounds no larger than the ball
/// ([`edge_too_tight`]): the crease where two earlier rounds meet. No ball that large rolls down
/// that crease, but every round keeps its radius in the solid made the other way round: the
/// earlier rounds taken out, the chain rounded, and the earlier rounds made again, run on round
/// the new one ([`redo`]). None where the chain runs on into no such edge, or where a face of one
/// is not a round ([`round_of`]).
fn to_redo(body: &Brep, picked: &[Picked], radius: f64) -> Option<Vec<Redo>> {
    let chain: BTreeSet<EdgeId> = picked.iter().map(|pk| pk.edge).collect();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for (v, at) in picked_at_vertices(body, picked) {
        let [i] = at[..] else { continue };
        let Some(on) = leaving(body, picked[i].edge, v).map(|d| -d) else {
            continue;
        };
        for e in body.edge_ids().filter(|e| !chain.contains(e)) {
            let x = body.edge(e);
            if (x.start != v && x.end != v)
                || !leaving(body, e, v).is_some_and(|d| tangent(on, d))
                // Include equality: the centre path collapses to a point, and
                // redoing the earlier rounds makes the limiting sphere.
                || edge_too_tight(body, e, radius, true).is_none()
            {
                continue;
            }
            faces.extend(body.edge_uses(e).iter().map(|&c| body.coedge_face(c)));
        }
    }
    if faces.is_empty() {
        return None;
    }
    faces.into_iter().map(|f| round_of(body, f)).collect()
}

/// Face `f` as a round: a cylinder, a sphere or a torus's tube, of the radius of the ball whose
/// envelope it is, that meets exactly two other faces tangentially, each along its edges with it:
/// the faces the ball touches.
fn round_of(body: &Brep, f: FaceId) -> Option<Redo> {
    let radius = match &body.face(f).surface {
        Surface::Cylinder(c) => c.radius,
        Surface::Sphere(s) => s.radius,
        Surface::Torus(t) => t.minor.abs(),
        _ => return None,
    };
    let mut touched: BTreeSet<FaceId> = BTreeSet::new();
    for &lp in &body.face(f).loops {
        for &c in &body.lp(lp).coedges {
            if run::tangent(body, c) {
                let other = body.edge_uses(body.coedge(c).edge).iter().copied();
                touched.extend(other.map(|d| body.coedge_face(d)).filter(|&g| g != f));
            }
        }
    }
    let [a, b] = touched.into_iter().collect::<Vec<_>>()[..] else {
        return None;
    };
    Some(Redo {
        face: f,
        radius,
        between: [a, b].map(|g| body.face(g).names.clone()),
    })
}

/// `out`, made from `body` with the `earlier` rounds taken out, with them made again: each round
/// on the edge where its two faces meet again, every round of one radius in one call, so they run
/// on round whatever `out` has made there. Each face of the new rounds carries the names of the
/// earlier round on whose surface it lies, or, where it lies on none, as where it runs on round the
/// new one, those of every earlier round of its radius.
fn redo(ctx: &Ctx, out: &Brep, body: &Brep, earlier: &[Redo]) -> Result<Brep> {
    const AGAIN: &str = "\u{1}again";
    let mut out = out.clone();
    let mut radii: Vec<f64> = earlier.iter().map(|r| r.radius).collect();
    radii.sort_by(f64::total_cmp);
    radii.dedup_by(|a, b| (*a - *b).abs() <= tol::LINEAR);
    for radius in radii {
        let group: Vec<&Redo> = earlier
            .iter()
            .filter(|r| (r.radius - radius).abs() <= tol::LINEAR)
            .collect();
        let mut edges = Vec::with_capacity(group.len());
        for r in &group {
            edges.push(r.edge(&out)?);
        }
        let made = fillet_edges_in(ctx, &out, &edges, radius, AGAIN)?;
        let mut named_again = made.clone();
        for f in made.face_ids() {
            if !made.face(f).names.iter().any(|n| n.feature == AGAIN) {
                continue;
            }
            let surface = &made.face(f).surface;
            let on: Vec<&&Redo> = group
                .iter()
                .filter(|r| crate::boolean::same_domain(surface, &body.face(r.face).surface))
                .collect();
            let from: Vec<&&Redo> = if on.is_empty() {
                group.iter().collect()
            } else {
                on
            };
            let names = from
                .iter()
                .flat_map(|r| body.face(r.face).names.iter().cloned())
                .collect();
            named_again.set_face_names(f, names);
        }
        out = named_again;
    }
    Ok(out)
}

/// A face's outward normal at a point on it.
fn outward(body: &Brep, f: FaceId, p: Point3) -> Vec3 {
    let face = body.face(f);
    let uv = crate::measure::face_params(body, f, p);
    let n = face.surface.normal(uv.x, uv.y);
    if face.reversed { -n } else { n }
}

fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).norm() <= tol::ANGULAR * a.norm() * b.norm()
}

/// Whether `s` is a plane square to `axis`, or a cylinder or cone about the line through `origin`
/// along `axis`: the surfaces whose meridians about that axis are straight.
fn straight_meridian(s: &Surface, origin: Point3, axis: Vec3) -> bool {
    let about =
        |f: &Frame| parallel(f.z, axis) && (f.origin - origin).cross(axis).norm() <= tol::LINEAR;
    match s {
        Surface::Plane(p) => parallel(p.frame.z, axis),
        Surface::Cylinder(c) => about(&c.frame),
        Surface::Cone(c) => about(&c.frame),
        _ => false,
    }
}

/// Where `s`'s meridian about the line through `origin` along `axis` is a circle: a sphere
/// centred on the line, or a torus about it. Its centre's distance from the line, a point on the
/// line level with the centre, and its radius.
fn circle_meridian(s: &Surface, origin: Point3, axis: Vec3) -> Option<(f64, Point3, f64)> {
    let on = |p: Point3| (p - origin).cross(axis).norm() <= tol::LINEAR;
    match s {
        Surface::Sphere(sp) if on(sp.frame.origin) => Some((0.0, sp.frame.origin, sp.radius)),
        Surface::Torus(t) if on(t.frame.origin) && parallel(t.frame.z, axis) => {
            Some((t.major, t.frame.origin, t.minor))
        }
        _ => None,
    }
}

/// Whether faces that meet at `p` without a bend, their directions away from the edge `m` and
/// outward normals `n`, close on one another there as a 0° edge does, the solid between them: a
/// knife. They leave the edge the same way, facing apart, and the solid lies between where the
/// trace of face 1 bends in from the line both touch, toward the solid, more than face 0's does:
/// each trace lies off that line by half its curvature times the square of the distance along it.
/// Faces that run on into each other, leaving the edge opposite ways, are no knife.
fn knife(p: Vec2, m: [Vec2; 2], n: [Vec2; 2], trace: &[Trace; 2]) -> bool {
    let inward = -n[0];
    let bends = |t: &Trace| match *t {
        Trace::Line => 0.0,
        Trace::Circle { centre, radius } => (centre - p).dot(inward) / (radius * radius),
    };
    m[0].dot(m[1]) > 0.0 && n[0].dot(n[1]) < 0.0 && bends(&trace[1]) - bends(&trace[0]) > 0.0
}

fn section(body: &Brep, pk: &Picked) -> Result<Section> {
    let e = body.edge(pk.edge);
    let curve = e
        .curve
        .as_ref()
        .expect("a picked edge is used by two faces");
    let (path, t) = match curve {
        Curve::Line(l) => {
            let start = curve.eval(e.range.0);
            let frame = Frame::new(start, l.dir, l.dir.any_perpendicular())?;
            let length = e.range.1 - e.range.0;
            (Path::Prism { frame, length }, e.range.0)
        }
        Curve::Circle(c) => {
            let span = e.range.1 - e.range.0;
            let full = e.start == e.end && (span - TAU).abs() <= tol::ANGULAR;
            let (centre, axis) = (c.frame.origin, c.frame.z);
            for f in pk.faces {
                let s = &body.face(f).surface;
                if !straight_meridian(s, centre, axis) && circle_meridian(s, centre, axis).is_none()
                {
                    return Err(Error::Unsupported(
                        "a blend on a circular edge between faces other than planes, \
                         cylinders, cones, spheres and tori about its axis"
                            .into(),
                    ));
                }
            }
            let path = Path::Ring {
                circle: c.frame,
                t0: e.range.0,
                span: if full { TAU } else { span },
                full,
            };
            (path, e.range.0)
        }
        _ => {
            return Err(Error::Unsupported(format!(
                "a blend on {} edge",
                curve.a_kind()
            )));
        }
    };
    let (p3, d) = curve.d1(t);
    let d = d
        .unit()
        .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
    let frame = path.frame();
    let to2 = |v: Vec3| Vec2::new(v.dot(frame.x), v.dot(frame.y));
    let rel = p3 - frame.origin;
    let p = Vec2::new(rel.dot(frame.x), rel.dot(frame.y));
    let mut n = [Vec2::ZERO; 2];
    let mut m = [Vec2::ZERO; 2];
    let mut trace = [Trace::Line; 2];
    for k in 0..2 {
        let n3 = outward(body, pk.faces[k], p3);
        let along = if body.coedge(pk.coedges[k]).reversed {
            -d
        } else {
            d
        };
        m[k] = unit2(to2(n3.cross(along))).ok_or_else(|| {
            Error::Numerical("a face with no direction away from its edge".into())
        })?;
        n[k] = unit2(to2(n3)).ok_or_else(|| Error::Numerical("a face with no normal".into()))?;
        if let Path::Ring { circle, .. } = path {
            // A sphere or torus about the axis meets every section in one circle.
            let s = &body.face(pk.faces[k]).surface;
            if let Some((rho, level, radius)) = circle_meridian(s, circle.origin, circle.z) {
                trace[k] = Trace::Circle {
                    centre: Vec2::new(rho, (level - frame.origin).dot(frame.y)),
                    radius,
                };
            }
        }
        if let Path::Prism { .. } = path {
            trace[k] = match &body.face(pk.faces[k]).surface {
                Surface::Plane(_) => Trace::Line,
                Surface::Cylinder(c) if parallel(c.frame.z, d) => {
                    let o = c.frame.origin - frame.origin;
                    Trace::Circle {
                        centre: Vec2::new(o.dot(frame.x), o.dot(frame.y)),
                        radius: c.radius,
                    }
                }
                _ => {
                    return Err(Error::Unsupported(
                        "a blend on a straight edge between faces other than planes and \
                         cylinders along it"
                            .into(),
                    ));
                }
            };
        }
    }
    let bend = m[0].dot(n[1]);
    let convex = if bend.abs() > tol::TANGENT {
        bend < 0.0
    } else if knife(p, m, n, &trace) {
        true
    } else {
        return invalid("a blend on an edge whose faces meet tangentially");
    };
    Ok(Section {
        path,
        p,
        m,
        n,
        trace,
        onto: [None, None],
        convex,
    })
}

/// The round of a fillet made earlier, where the edge of one asked for now runs out to its end
/// across the sharp edge between their walls: an eave's round that ends on the plane of the next
/// wall, under the roof both walls meet. Had the two been asked for together they would cross
/// past the corner ([`crossing_tool`]); the earlier round is given the section it was made with
/// again, from its own cylinder and the faces it touches, so they cross the same way now.
#[derive(Clone)]
struct Earlier {
    /// The earlier round's section and radius, on a path that starts at the corner and runs
    /// back along its wall.
    section: Section,
    radius: f64,
    /// Its wall and the face the two fillets share, as the faces of a piece.
    picked: Picked,
    names: BTreeSet<FaceName>,
    /// How its end at the corner stops on the later piece's wall.
    stop: End,
    /// The corner, where the two walls and the shared face meet, and the earlier round's
    /// wall's outward normal: past that wall the later piece's edge is the corner's.
    wall: (Point3, Vec3),
    /// The end of the later piece's edge that lies past the wall, or none where the whole edge
    /// does.
    end: Option<usize>,
}

/// The rounds of earlier fillets that the straight concave edge of `pk` runs out to the end of,
/// each across the sharp edge between a wall of `pk` and its own ([`Earlier`]). One is found by
/// its end: an arc of the wall's boundary where the wall cuts a cylinder that stands across it,
/// whose own wall, a plane it meets along a line, crosses `pk`'s edge. It counts where the
/// ball of its radius against that wall and the other face of `pk`, or the cylinder that face
/// runs on into, has its centre on the cylinder's axis.
fn earlier_rounds(body: &Brep, pk: &Picked) -> Vec<Earlier> {
    let mut out: Vec<Earlier> = Vec::new();
    let Ok(s) = section(body, pk) else {
        return out;
    };
    let Path::Prism { frame, length } = s.path else {
        return out;
    };
    if s.convex {
        return out;
    }
    let plane_of = |f: FaceId, at: Point3| match &body.face(f).surface {
        Surface::Plane(_) => Some(outward(body, f, at)),
        _ => None,
    };
    for kw in 0..2 {
        let (wall, shared) = (pk.faces[kw], pk.faces[1 - kw]);
        let (Some(n_wall), Some(n_shared)) =
            (plane_of(wall, frame.origin), plane_of(shared, frame.origin))
        else {
            continue;
        };
        for &lp in &body.face(wall).loops {
            for &c in &body.lp(lp).coedges {
                let edge = body.edge(body.coedge(c).edge);
                // The end of a round: a circle or an ellipse, where the wall cuts its cylinder.
                let Some(Curve::Circle(_) | Curve::Ellipse(_)) = &edge.curve else {
                    continue;
                };
                let Some(round) = run::across(body, c) else {
                    continue;
                };
                let Surface::Cylinder(cy) = &body.face(round).surface else {
                    continue;
                };
                if cy.frame.z.dot(n_wall).abs() <= tol::TANGENT
                    || out.iter().any(|e| e.picked.coedges[0] == c)
                {
                    continue;
                }
                // The earlier round's own wall: a plane it meets along a line, other than the
                // face the two fillets share.
                let own = body.face(round).loops.iter().find_map(|&lp| {
                    body.lp(lp).coedges.iter().find_map(|&rc| {
                        let line =
                            matches!(body.edge(body.coedge(rc).edge).curve, Some(Curve::Line(_)));
                        let f = run::across(body, rc)?;
                        let n = plane_of(f, body.vertex(body.coedge_start(rc)).point)?;
                        let square = n.dot(cy.frame.z).abs() <= tol::TANGENT;
                        (line && f != shared && f != wall && square).then_some((f, n))
                    })
                });
                let Some((own, n_own)) = own else {
                    continue;
                };
                // The corner: where both walls and the shared face meet.
                let on = |n: Vec3, f: FaceId| match &body.face(f).surface {
                    Surface::Plane(p) => n.dot(p.frame.origin),
                    _ => 0.0,
                };
                let rows = [n_own, n_wall, n_shared].map(|n| [n.x, n.y, n.z]);
                let level = [on(n_own, own), on(n_wall, wall), on(n_shared, shared)];
                let Some(x) = solve3(rows, level) else {
                    continue;
                };
                let corner = Point3::new(x[0], x[1], x[2]);
                // The earlier round's section, on a path from the corner back along its wall,
                // on the inner side of the later piece's.
                let along = if cy.frame.z.dot(n_wall) < 0.0 {
                    cy.frame.z
                } else {
                    -cy.frame.z
                };
                let Ok(path) = Frame::new(corner, along, along.any_perpendicular()) else {
                    continue;
                };
                let to2 = |v: Vec3| Vec2::new(v.dot(path.x), v.dot(path.y));
                let away = |n: Vec3, from: Vec3| unit2(to2(n - from * n.dot(from)));
                let (Some(m_own), Some(m_shared), Some(n2_own), Some(n2_shared)) = (
                    away(n_shared, n_own),
                    away(n_own, n_shared),
                    unit2(to2(n_own)),
                    unit2(to2(n_shared)),
                ) else {
                    continue;
                };
                let ghost = Picked {
                    edge: pk.edge,
                    pairs: BTreeSet::new(),
                    faces: [own, shared],
                    coedges: [c, c],
                };
                let mut section = Section {
                    path: Path::Prism {
                        frame: path,
                        length: cy.radius,
                    },
                    p: Vec2::ZERO,
                    m: [m_own, m_shared],
                    n: [n2_own, n2_shared],
                    trace: [Trace::Line; 2],
                    onto: [None, None],
                    convex: false,
                };
                // Where the earlier round touches a cylinder the shared face runs on into, its
                // section does: over the tangent edge between the two that runs along it.
                let onto = body.face(shared).loops.iter().find_map(|&lp| {
                    body.lp(lp).coedges.iter().find_map(|&sc| {
                        let next = run::across(body, sc)?;
                        let touches = body.face(round).loops.iter().any(|&lp| {
                            body.lp(lp)
                                .coedges
                                .iter()
                                .any(|&rc| run::across(body, rc) == Some(next))
                        });
                        if !touches || !run::tangent(body, sc) {
                            return None;
                        }
                        run_onto(body, &ghost, &section, 1, sc)
                    })
                });
                if let Some(onto) = onto {
                    section = onto;
                }
                let Ok(centre) = fillet_centre(&section, cy.radius, 1.0) else {
                    continue;
                };
                let centre = path.to_world(Vec3::new(centre.x, centre.y, 0.0)) - cy.frame.origin;
                if centre.cross(cy.frame.z).norm() > 10.0 * tol::LINEAR {
                    continue;
                }
                // Past the earlier round's wall, the later piece's edge is the corner's.
                let at = frame.to_local(corner).z;
                if at < -tol::LINEAR || at > length + tol::LINEAR {
                    continue;
                }
                let end = if frame.z.dot(n_own) > 0.0 {
                    (at > tol::LINEAR).then_some(1)
                } else {
                    (at < length - tol::LINEAR).then_some(0)
                };
                out.push(Earlier {
                    section,
                    radius: cy.radius,
                    picked: ghost,
                    names: body.face(round).names.clone(),
                    stop: if parallel(n_wall, along) {
                        End::Exact
                    } else {
                        End::Trim(Clip::Plane {
                            origin: corner,
                            keep: -n_wall,
                        })
                    },
                    wall: (corner, n_own),
                    end,
                });
            }
        }
    }
    out
}

/// The name a section's side on the next face past a joint sweeps into a face with: the body's
/// face it lies on, by its place among the body's faces.
const ONTO: &str = "onto_";

/// `s` with its side `k` run on over the edge of coedge `c`, which its plane face meets the next
/// face tangentially along, onto that face ([`Onto`]). One section must
/// hold all along a straight extrusion or a full turn about the same axis.
fn run_onto(body: &Brep, pk: &Picked, s: &Section, k: usize, c: CoedgeId) -> Option<Section> {
    if s.onto[k].is_some() || !matches!(s.trace[k], Trace::Line) {
        return None;
    }
    let face = run::across(body, c)?;
    if pk.faces.contains(&face) {
        return None;
    }
    let edge = body.edge(body.coedge(c).edge);
    if let Path::Ring {
        circle, full: true, ..
    } = s.path
    {
        let Some(Curve::Circle(joint)) = &edge.curve else {
            return None;
        };
        if !parallel(joint.frame.z, circle.z)
            || (joint.frame.origin - circle.origin).cross(circle.z).norm() > tol::LINEAR
            || (edge.range.1 - edge.range.0 - TAU).abs() > tol::ANGULAR
        {
            return None;
        }
        let (rho, level, radius) =
            circle_meridian(&body.face(face).surface, circle.origin, circle.z)?;
        let mut next = *s;
        next.onto[k] = Some(Onto {
            joint: Vec2::new(
                joint.radius,
                (joint.frame.origin - circle.origin).dot(circle.z),
            ),
            face,
            trace: Trace::Circle {
                centre: Vec2::new(rho, (level - circle.origin).dot(circle.z)),
                radius,
            },
        });
        return Some(next);
    }
    let Path::Prism { frame, .. } = s.path else {
        return None;
    };
    let Some(Curve::Line(l)) = &edge.curve else {
        return None;
    };
    let Surface::Cylinder(cy) = &body.face(face).surface else {
        return None;
    };
    if !parallel(l.dir, frame.z) || !parallel(cy.frame.z, frame.z) {
        return None;
    }
    let to2 = |q: Point3| {
        let l = frame.to_local(q);
        Vec2::new(l.x, l.y)
    };
    Some(Section {
        onto: {
            let mut onto = s.onto;
            onto[k] = Some(Onto {
                joint: to2(l.origin),
                face,
                trace: Trace::Circle {
                    centre: to2(cy.frame.origin),
                    radius: cy.radius,
                },
            });
            onto
        },
        ..*s
    })
}

fn line(a: Vec2, b: Vec2, name: &str) -> NamedSegment {
    NamedSegment::new(Segment::Line { a, b }, name)
}

fn unit2(v: Vec2) -> Option<Vec2> {
    let n = v.norm();
    (n > 1e-300).then(|| v * (1.0 / n))
}

fn angle(v: Vec2) -> f64 {
    v.y.atan2(v.x)
}

/// The shorter arc about `centre` from `a` to `b`.
fn arc(centre: Vec2, radius: f64, a: Vec2, b: Vec2, name: &str) -> NamedSegment {
    let start = angle(a - centre);
    let sweep = (angle(b - centre) - start + PI).rem_euclid(TAU) - PI;
    NamedSegment::new(
        Segment::Arc {
            center: centre,
            radius,
            start,
            sweep,
        },
        name,
    )
}

/// The trace of face `k` from `a` to `b`, both on it.
fn along_face(s: &Section, k: usize, a: Vec2, b: Vec2) -> NamedSegment {
    match s.trace[k] {
        Trace::Line => line(a, b, SIDES[k]),
        Trace::Circle { centre, radius } => arc(centre, radius, a, b, SIDES[k]),
    }
}

/// The centre of the circle of `radius` tangent to both faces' traces near the edge, on the side
/// `sign` (−1 inside the material, +1 outside) of each.
fn fillet_centre(s: &Section, radius: f64, sign: f64) -> Result<Vec2> {
    // Each trace offset by `sign·radius` along its outward normal: a line `n·x = c`, or a circle.
    enum Offset {
        Line { n: Vec2, c: f64 },
        Circle { o: Vec2, r: f64 },
    }
    let offset = |k: usize| -> Result<Offset> {
        let (trace, on) = s.touched(k);
        Ok(match trace {
            Trace::Line => Offset::Line {
                n: s.n[k],
                c: s.n[k].dot(s.p) + sign * radius,
            },
            Trace::Circle {
                centre,
                radius: rho,
            } => {
                let away = if s.n[k].dot(on - centre) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let r = rho + sign * radius * away;
                if r <= tol::LINEAR {
                    return Err(Error::InvalidInput(format!(
                        "a fillet of {radius} on a face curved tighter than it"
                    )));
                }
                Offset::Circle { o: centre, r }
            }
        })
    };
    let line_circle = |n: Vec2, c: f64, o: Vec2, r: f64| -> Vec<Vec2> {
        let foot = o + n * (c - n.dot(o));
        let h2 = r * r - (c - n.dot(o)).powi(2);
        if h2 < 0.0 {
            return Vec::new();
        }
        let h = h2.sqrt();
        vec![foot + n.perp() * h, foot - n.perp() * h]
    };
    let cands = match (offset(0)?, offset(1)?) {
        (Offset::Line { n: n0, c: c0 }, Offset::Line { n: n1, c: c1 }) => {
            let det = n0.cross(n1);
            vec![Vec2::new(c0 * n1.y - c1 * n0.y, n0.x * c1 - n1.x * c0) * (1.0 / det)]
        }
        (Offset::Line { n, c }, Offset::Circle { o, r })
        | (Offset::Circle { o, r }, Offset::Line { n, c }) => line_circle(n, c, o, r),
        (Offset::Circle { o: o0, r: r0 }, Offset::Circle { o: o1, r: r1 }) => {
            let d = o1 - o0;
            let dd = d.norm();
            if dd <= tol::LINEAR {
                Vec::new()
            } else {
                let u = d * (1.0 / dd);
                let a = (r0 * r0 - r1 * r1 + dd * dd) / (2.0 * dd);
                line_circle(u, a + u.dot(o0), o0, r0)
            }
        }
    };
    // The nearest centre that lies ahead of the edge, the way both faces leave it: at a 0° edge
    // the two candidates lie as near as each other, one either side of the edge along the line
    // both faces touch, and only the one ahead touches the faces' traces where they bound the
    // solid.
    let ahead = s.m[0] + s.m[1];
    cands
        .into_iter()
        .filter(|c| c.x.is_finite() && c.y.is_finite())
        .min_by(|a, b| {
            let behind = |c: &Vec2| (*c - s.p).dot(ahead) <= 0.0;
            behind(a)
                .cmp(&behind(b))
                .then(a.dist(s.p).total_cmp(&b.dist(s.p)))
        })
        .ok_or_else(|| Error::InvalidInput("a fillet that touches neither face".into()))
}

/// The point of the circle about `centre` through `p` a chord `length` from `p`, on the side the
/// circle leaves `p` along `m`.
fn chord_end(centre: Vec2, radius: f64, p: Vec2, m: Vec2, length: f64) -> Result<Vec2> {
    if length > 2.0 * radius + tol::LINEAR {
        return Err(Error::InvalidInput(format!(
            "a chamfer of {length} on a face curved to a diameter of {}",
            2.0 * radius
        )));
    }
    let half = (length / (2.0 * radius)).min(1.0).asin();
    let r = p - centre;
    let (sin, cos) = (2.0 * half).sin_cos();
    let turned =
        |sign: f64| centre + Vec2::new(r.x * cos - sign * r.y * sin, sign * r.x * sin + r.y * cos);
    let (a, b) = (turned(1.0), turned(-1.0));
    Ok(if (a - p).dot(m) >= (b - p).dot(m) {
        a
    } else {
        b
    })
}

/// The cross-section of the blend's material.
fn outline(s: &Section, kind: Kind) -> Result<Outline> {
    let p = s.p;
    let (segments, t) = match kind {
        Kind::Chamfer { setback, measure } => {
            // A setback is the straight distance from the edge in the section, so on a curved
            // trace it is a chord, or where measured along the face an arc.
            let mut t = [Vec2::ZERO; 2];
            for (k, tk) in t.iter_mut().enumerate() {
                *tk = match s.trace[k] {
                    Trace::Line => p + s.m[k] * setback[k],
                    Trace::Circle { centre, radius } => {
                        let chord = measure.chord(setback[k], radius)?;
                        chord_end(centre, radius, p, s.m[k], chord)?
                    }
                };
            }
            (
                vec![
                    along_face(s, 0, p, t[0]),
                    line(t[0], t[1], "blend"),
                    along_face(s, 1, t[1], p),
                ],
                t,
            )
        }
        Kind::Fillet { radius } => {
            let sign = if s.convex { -1.0 } else { 1.0 };
            let c = fillet_centre(s, radius, sign)?;
            // Round a whole circular edge the ball's centres run round a circle of radius `c.x`:
            // one that would lie past the axis is no circle, and no ball rolls there. (An arc of a
            // longer chain is turned otherwise, the ball rolling on round the corner it makes.)
            if let Path::Ring { full: true, .. } = s.path
                && c.x < -tol::LINEAR
            {
                return Err(Error::InvalidInput(format!(
                    "a fillet of radius {radius} whose ball's centre passes the axis of the \
                     circular edge it rolls round"
                )));
            }
            let mut t = [Vec2::ZERO; 2];
            for (k, tk) in t.iter_mut().enumerate() {
                *tk = match s.touched(k).0 {
                    Trace::Line => c - s.n[k] * (sign * radius),
                    Trace::Circle {
                        centre,
                        radius: rho,
                    } => {
                        centre
                            + unit2(c - centre).ok_or_else(|| {
                                Error::Numerical("a fillet centred on its face's axis".into())
                            })? * rho
                    }
                };
                if (*tk - p).dot(s.m[k]) <= tol::LINEAR
                    || s.onto[k].is_some_and(|o| (*tk - o.joint).dot(s.m[k]) <= tol::LINEAR)
                {
                    return Err(Error::InvalidInput(
                        "a fillet that does not run onto both faces".into(),
                    ));
                }
            }
            // Each side from the edge to the contact: along its own face, and where the fillet
            // is too wide for that, on over the joint along the next.
            let side = |k: usize| -> Vec<NamedSegment> {
                let Some(onto) = s.onto[k] else {
                    return vec![along_face(s, k, p, t[k])];
                };
                let Trace::Circle { centre, radius } = onto.trace else {
                    unreachable!("a side runs on onto a cylinder");
                };
                let name = format!("{ONTO}{}", onto.face.index());
                vec![
                    along_face(s, k, p, onto.joint),
                    arc(centre, radius, onto.joint, t[k], &name),
                ]
            };
            let mut segments = side(0);
            segments.push(arc(c, radius, t[0], t[1], "blend"));
            let mut back = side(1);
            back.reverse();
            for sg in &mut back {
                sg.segment.reverse();
            }
            segments.extend(back);
            (segments, t)
        }
    };
    let mut segments = segments;
    if let Path::Ring { .. } = s.path {
        // A section that touches the axis at a point turns into a pole; one that reaches past it
        // would sweep through itself.
        for sg in &mut segments {
            match &mut sg.segment {
                Segment::Line { a, b } => {
                    for q in [a, b] {
                        if q.x.abs() <= tol::LINEAR {
                            q.x = 0.0;
                        }
                    }
                }
                Segment::Arc { center, .. } if center.x.abs() <= tol::LINEAR => center.x = 0.0,
                _ => {}
            }
        }
        let nearest = nearest_axis(&segments);
        if nearest < -tol::LINEAR {
            return Err(Error::Unsupported(
                "a blend about a circular edge that reaches past its axis".into(),
            ));
        }
    }
    let pole = closing_face(s, t);
    if let Some(k) = pole {
        // The face closes to a point on the axis, where the swept section would pinch. Past a
        // convex edge only air lies over the face, so the section runs out over it to the axis.
        let h = t[0].dist(p).max(t[1].dist(p));
        let up = match s.trace[k] {
            Trace::Line => s.n[k],
            Trace::Circle { centre, .. } => {
                let away = (s.n[k].dot(p - centre)).signum();
                unit2(t[k] - centre).unwrap_or(s.n[k]) * away
            }
        };
        let (q1, q2) = (p + s.n[k] * h, Vec2::new(0.0, t[k].y) + up * h);
        if k == 0 {
            let over = [line(p, q1, OVER), line(q1, q2, OVER), line(q2, t[k], OVER)];
            segments.splice(0..1, over);
        } else {
            let over = [line(t[k], q2, OVER), line(q2, q1, OVER), line(q1, p, OVER)];
            segments.splice(2..3, over);
        }
    }
    let mut reach = [(Vec2::ZERO, 0.0); 2];
    for k in 0..2 {
        let w = t[k].dist(p);
        reach[k] = (unit2(t[k] - p).unwrap_or(s.m[k]), w);
    }
    let radius = farthest(&segments, p);
    Ok(Outline {
        profile: Profile {
            loops: vec![ProfileLoop { segments }],
        },
        reach,
        radius,
        pole: pole.is_some(),
    })
}

/// The face, if any, that a convex blend about a whole circle takes all of: its contact reaches the
/// axis, so the face closes to the point there.
fn closing_face(s: &Section, t: [Vec2; 2]) -> Option<usize> {
    let Path::Ring { full: true, .. } = s.path else {
        return None;
    };
    (0..2).find(|&k| s.convex && t[k].x.abs() <= tol::LINEAR)
}

/// How far along the path, from 0 at the edge's start to 1 at its end, the point `q` lies; `None`
/// round a whole circle, which has no ends.
fn along_path(s: &Section, q: Point3) -> Option<f64> {
    match s.path {
        Path::Prism { frame, length } => Some(frame.to_local(q).z / length),
        Path::Ring {
            circle,
            t0,
            span,
            full,
        } => (!full).then(|| {
            let l = circle.to_local(q);
            (l.y.atan2(l.x) - t0).rem_euclid(TAU) / span
        }),
    }
}

/// Where the point `q` lies in the section's plane, and whether it lies strictly between the
/// edge's ends along the path.
fn in_section(s: &Section, q: Point3) -> (Vec2, bool) {
    match s.path {
        Path::Prism { frame, length } => {
            let l = frame.to_local(q);
            (
                Vec2::new(l.x, l.y),
                l.z > tol::LINEAR && l.z < length - tol::LINEAR,
            )
        }
        Path::Ring {
            circle,
            t0,
            span,
            full,
        } => {
            let l = circle.to_local(q);
            let r = l.x.hypot(l.y);
            let inside = full || {
                let a = (l.y.atan2(l.x) - t0).rem_euclid(TAU);
                let eps = tol::LINEAR / r.max(tol::LINEAR);
                a > eps && a < span - eps
            };
            (Vec2::new(r, l.z), inside)
        }
    }
}

/// Where a concave blend's strip runs off its face over a convex edge: the face past that edge
/// bounds the body there, so the material the blend adds is trimmed by its surface, within `reach`
/// of `at`, and the trimmed piece lies on that face, `face`. A fillet of either kind passes the
/// edge `rim`, bent the other way, that its ball would ride, where its face is to be run on
/// ([`RimOther::Extend`]): with it, the face's surface and the side of it the body is padded on
/// or pared from so that the face runs on ([`blend_extended`]).
#[derive(Clone, Copy, Debug)]
struct Spill {
    rim: Option<Rim>,
    face: FaceId,
    clip: Bound,
    at: Point3,
    reach: f64,
}

/// The edge a strip is run on past, the surface of the strip's own face with the side of it the
/// body is padded on or pared from, and whether the blend fills.
#[derive(Clone, Copy, Debug)]
struct Rim {
    edge: EdgeId,
    own: Bound,
    fills: bool,
}

/// The surface of a face that trims a [`Spill`], and the side of it kept.
#[derive(Clone, Copy, Debug)]
enum Bound {
    Clip(Clip),
    /// The sphere about `frame`'s origin, keeping its inside or its outside.
    Ball {
        frame: Frame,
        radius: f64,
        inside: bool,
    },
    /// The torus about `frame.z`, keeping its inside or its outside.
    Ring {
        frame: Frame,
        major: f64,
        minor: f64,
        inside: bool,
    },
}

/// Refuses a blend whose strip on either face would cross another edge of that face: the strip
/// would no longer lie on the face, and the result would not be the blend. Edges at the picked
/// edge's own ends are left to how that end is finished. A concave blend's strip may run over a
/// convex edge onto a plane, cylinder or cone, which then trims what the blend adds. A strip that
/// would cross an edge its face meets the next face tangentially along is [`Fit::Slides`], with
/// the refusal a blend of one fixed section answers it with. Where `ride`, a strip that would
/// cross an edge bending the other way from the picked edge is [`Fit::Rides`]: past it the space
/// the ball rolls in opens out, and the ball leans over onto the edge itself. Where `extend`
/// instead, the strip lies there on its face's surface run on, and the face past the edge trims
/// the blend, cut or added.
fn check_width(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    o: &Outline,
    past: &[(Point3, Vec3)],
    ride: bool,
    extend: bool,
) -> Result<Fit> {
    const SAMPLES: usize = 16;
    let picked = body.edge(pk.edge);
    let ends = [picked.start, picked.end];
    let mut spills = Vec::new();
    for k in 0..2 {
        let f = pk.faces[k];
        let (dir, width) = o.reach[k];
        // Edges past a short edge at an end are the end's to trim, by the faces across them.
        // An end at the wall of an earlier round is finished by crossing that round, not by
        // the faces past it: nothing there is left to it.
        let answered: Vec<EdgeId> = ends
            .iter()
            .filter(|&&v| {
                let at = body.vertex(v).point;
                !past.iter().any(|&(o, n)| (at - o).dot(n) >= -tol::LINEAR)
            })
            .flat_map(|&v| run::chain(body, pk, s, o, k, v))
            .collect();
        let face = body.face(f);
        for &lp in &face.loops {
            let coedges = &body.lp(lp).coedges;
            // A straight cut from the outer boundary can cross a hole in a flat
            // face. The Boolean cut trims the bevel or round against its walls.
            // A boss also has an inner loop, but its foot bends the other way.
            if s.convex
                && matches!(s.path, Path::Prism { .. })
                && matches!(face.surface, Surface::Plane(_))
                && lp != face.loops[0]
                && body.coedge(pk.coedges[k]).lp == face.loops[0]
                && coedges.iter().all(|&c| run::convex(body, c) == Some(true))
            {
                continue;
            }
            for &c in coedges {
                let id = body.coedge(c).edge;
                let seam = coedges
                    .iter()
                    .filter(|&&o| body.coedge(o).edge == id)
                    .count()
                    > 1;
                let edge = body.edge(id);
                // An end trims only near its vertex; a strip running over the edge trims all along.
                let runs_over = !s.convex && run::convex(body, c) == Some(true);
                if id == pk.edge
                    || seam
                    || ends.contains(&edge.start)
                    || ends.contains(&edge.end)
                    || (answered.contains(&id)
                        && !runs_over
                        && (!(ride || extend) || s.onto[k].is_some()))
                {
                    continue;
                }
                // A sphere's pole is a point of its face like any other, and bounds nothing.
                if edge.curve.is_none() && matches!(body.face(f).surface, Surface::Sphere(_)) {
                    continue;
                }
                let (t0, t1) = edge.range;
                let at = |i: usize| match &edge.curve {
                    Some(cv) => cv.eval(t0 + (t1 - t0) * i as f64 / SAMPLES as f64),
                    None => body.vertex(edge.start).point,
                };
                // Past the wall of an earlier round the piece stops short of, its strip takes
                // nothing: what lies there is that round's end, which the corner covers.
                if past
                    .iter()
                    .any(|&(o, n)| (0..=SAMPLES).all(|i| (at(i) - o).dot(n) >= -tol::LINEAR))
                {
                    continue;
                }
                // A side run on over a joint takes its face out to the joint: the strip crosses
                // the edge along it and lies on the next face from there.
                if let Some(onto) = s.onto[k] {
                    if (0..=SAMPLES).all(|i| in_section(s, at(i)).0.dist(onto.joint) <= tol::LINEAR)
                    {
                        continue;
                    }
                    let crossed = (0..=SAMPLES).any(|i| {
                        let (q2, along_inside) = in_section(s, at(i));
                        let reach = (q2 - s.p).dot(s.m[k]);
                        along_inside
                            && reach > tol::LINEAR
                            && reach < (onto.joint - s.p).dot(s.m[k]) - tol::LINEAR
                            && (q2 - s.p).dot(s.n[k]).abs() <= tol::LINEAR
                    });
                    if crossed {
                        return Err(Error::InvalidInput(format!(
                            "a blend {width} wide does not fit on face {}",
                            face_label(body, f)
                        )));
                    }
                    continue;
                }
                let mut crossing: Vec<Point3> = Vec::new();
                for i in 0..=SAMPLES {
                    let q = at(i);
                    let (q2, along_inside) = in_section(s, q);
                    let reach = (q2 - s.p).dot(dir);
                    let off = (q2 - s.p).cross(dir).abs();
                    if along_inside
                        && reach > tol::LINEAR
                        && reach < width - tol::LINEAR
                        && off < width
                    {
                        crossing.push(q);
                    }
                }
                if crossing.is_empty() {
                    continue;
                }
                // An edge bending the other way that the strip crosses, the ball rides; but one
                // past an end is the end's, which the faces across it trim, unless the strip
                // crosses it at the chain's middle too, beside it all along. It rides even where
                // the edge lies on the plain ball's sphere within the tolerance: the round is then
                // the plain one's surface, but its strip ends on the edge, short of the plain
                // contact by more than the tolerance, and the plain round would leave a sliver
                // standing past the edge.
                let beside = || {
                    let at: Vec<f64> = crossing.iter().filter_map(|&q| along_path(s, q)).collect();
                    at.len() < crossing.len()
                        || (at.iter().any(|&a| a <= 0.5) && at.iter().any(|&a| a >= 0.5))
                };
                if (ride || extend)
                    && (!answered.contains(&id) || beside())
                    && run::convex(body, c) == Some(!s.convex)
                {
                    if ride {
                        return Ok(Fit::Rides(Error::Unsupported(format!(
                            "a fillet whose ball rides the rim of face {} where its strip runs \
                             past it",
                            face_label(body, f)
                        ))));
                    }
                    let Some(sp) = run::across(body, c).and_then(|g| {
                        spill(
                            body,
                            g,
                            &crossing,
                            width,
                            2.0 * o.radius,
                            !s.convex,
                            Some((id, f)),
                            true,
                        )
                    }) else {
                        return Err(Error::Unsupported(format!(
                            "blend setting rim_other: extend past a rim of face {} onto a face \
                             that is no plane, cylinder, cone, sphere or torus",
                            face_label(body, f)
                        )));
                    };
                    spills.push(sp);
                    continue;
                }
                // Else an edge past an end is left to the end.
                if answered.contains(&id) && !runs_over {
                    continue;
                }
                // Past a smooth edge whose face beyond curves the same way, the strip runs on as
                // if its face did, and meets that face along a crease ([`run::runs_past`]).
                if run::runs_past(body, s, c) {
                    continue;
                }
                let spilled = if runs_over {
                    run::across(body, c).and_then(|g| {
                        spill(body, g, &crossing, width, 2.0 * o.radius, true, None, false)
                    })
                } else {
                    None
                };
                match spilled {
                    Some(sp) => spills.push(sp),
                    None => {
                        let refusal = Error::InvalidInput(format!(
                            "a blend {width} wide does not fit on face {}",
                            face_label(body, f)
                        ));
                        // Across a tangent edge the face goes smoothly on, and a ball's contact
                        // slides onto the next face: a section no longer fixed, which the
                        // rolling ball follows.
                        return if run::tangent(body, c) {
                            Ok(Fit::Slides(refusal, k, c))
                        } else {
                            Err(refusal)
                        };
                    }
                }
            }
        }
    }
    // A side run on onto the next face must find its contact on that face: no other edge of the
    // face may lie between the joint and the contact.
    for k in 0..2 {
        let Some(onto) = s.onto[k] else {
            continue;
        };
        let Trace::Circle { centre, .. } = onto.trace else {
            continue;
        };
        let contact = s.p + o.reach[k].0 * o.reach[k].1;
        let turn = |q: Vec2| {
            let (a, b) = (onto.joint - centre, q - centre);
            a.cross(b).atan2(a.dot(b))
        };
        let whole = turn(contact);
        for &lp in &body.face(onto.face).loops {
            for &c in &body.lp(lp).coedges {
                // A meridian seam is not a boundary of the support.
                if run::across(body, c) == Some(onto.face) {
                    continue;
                }
                let edge = body.edge(body.coedge(c).edge);
                let Some(cv) = &edge.curve else { continue };
                let (t0, t1) = edge.range;
                // An earlier concave round may end flush on a plane
                // across the run. A convex cut continues with the same
                // section there, taking only what lies inside the body.
                if s.convex
                    && body.face(onto.face).reversed
                    && let Path::Prism { frame, .. } = s.path
                    && let Some(f) = run::across(body, c)
                    && let Surface::Plane(p) = &body.face(f).surface
                    && parallel(p.frame.z, frame.z)
                    && run::convex(body, c) == Some(true)
                {
                    continue;
                }
                if past.iter().any(|&(o, n)| {
                    (0..=SAMPLES).all(|i| {
                        let q = cv.eval(t0 + (t1 - t0) * i as f64 / SAMPLES as f64);
                        (q - o).dot(n) >= -tol::LINEAR
                    })
                }) {
                    continue;
                }
                let crossed = (0..=SAMPLES).any(|i| {
                    let q = cv.eval(t0 + (t1 - t0) * i as f64 / SAMPLES as f64);
                    let (q2, along_inside) = in_section(s, q);
                    let part = turn(q2) / whole;
                    along_inside && part > 1e-6 && part < 1.0 - 1e-6
                });
                if crossed {
                    return Err(Error::InvalidInput(format!(
                        "a blend {} wide does not fit on face {}",
                        o.reach[k].1,
                        face_label(body, onto.face)
                    )));
                }
            }
        }
    }
    Ok(Fit::Spills(spills))
}

/// The section and outline of `pk`'s blend with what trims it, its sides run on over tangent
/// edges onto the next faces where it is a fillet too wide for its own and one section still
/// sweeps it ([`run_onto`]). Where a side runs off its face over a tangent edge and no one
/// section follows it, `Err` of the refusal a fixed section answers with, in `Ok`.
type Fitted = std::result::Result<(Section, Outline, Vec<Spill>), Error>;

fn fitted(
    body: &Brep,
    pk: &Picked,
    kind: Kind,
    past: &[(Point3, Vec3)],
    rim: RimOther,
) -> Result<Fitted> {
    let mut s = section(body, pk)?;
    let fillet = matches!(kind, Kind::Fillet { .. });
    let extend = rim == RimOther::Extend;
    loop {
        let o = outline(&s, kind)?;
        match check_width(body, pk, &s, &o, past, fillet && !extend, extend)? {
            Fit::Spills(spills) => return Ok(Ok((s, o, spills))),
            Fit::Rides(why) => return Ok(Err(why)),
            Fit::Slides(refusal, k, c) => {
                let on = match kind {
                    Kind::Fillet { .. } => run_onto(body, pk, &s, k, c),
                    Kind::Chamfer { .. } => None,
                };
                match on {
                    Some(on) => s = on,
                    None => return Ok(Err(refusal)),
                }
            }
        }
    }
}

/// How a blend's strips lie on their faces, [`check_width`] says.
enum Fit {
    /// On their faces, but where they run onto these faces, which trim the blend.
    Spills(Vec<Spill>),
    /// Over a tangent edge of a face onto the next, with what refuses a blend that cannot follow
    /// it there, the side and that face's coedge on the edge.
    Slides(Error, usize, CoedgeId),
    /// Past an edge of a face that bends the other way from the picked edge, the rim of an
    /// opening whose edge the ball rides ([`rolling`]), with what answers should it not: the
    /// input is a fair one, and no fixed section builds it.
    Rides(Error),
}

/// The surface of `face` as what bounds a solid, keeping the side `kept` lies on; a sphere or
/// torus only where `round`, and no other surface.
fn bound(body: &Brep, face: FaceId, kept: Point3, round: bool) -> Option<Bound> {
    Some(match &body.face(face).surface {
        Surface::Plane(p) => {
            let n = p.frame.z;
            let keep = if (kept - p.frame.origin).dot(n) >= 0.0 {
                n
            } else {
                -n
            };
            Bound::Clip(Clip::Plane {
                origin: p.frame.origin,
                keep,
            })
        }
        Surface::Cylinder(c) => Bound::Clip(about(c.frame, c.radius, 0.0, kept)),
        Surface::Cone(c) => Bound::Clip(about(c.frame, c.radius, c.half_angle.tan(), kept)),
        Surface::Sphere(s) if round => Bound::Ball {
            frame: s.frame,
            radius: s.radius,
            inside: kept.dist(s.frame.origin) < s.radius,
        },
        Surface::Torus(t) if round => {
            let l = t.frame.to_local(kept);
            Bound::Ring {
                frame: t.frame,
                major: t.major,
                minor: t.minor,
                inside: (l.x.hypot(l.y) - t.major).hypot(l.z) < t.minor,
            }
        }
        _ => return None,
    })
}

/// `b` keeping its other side.
fn flipped(b: Bound) -> Bound {
    match b {
        Bound::Clip(Clip::Plane { origin, keep }) => Bound::Clip(Clip::Plane {
            origin,
            keep: -keep,
        }),
        Bound::Clip(Clip::About {
            origin,
            axis,
            r0,
            slope,
            inside,
        }) => Bound::Clip(Clip::About {
            origin,
            axis,
            r0,
            slope,
            inside: !inside,
        }),
        Bound::Ball {
            frame,
            radius,
            inside,
        } => Bound::Ball {
            frame,
            radius,
            inside: !inside,
        },
        Bound::Ring {
            frame,
            major,
            minor,
            inside,
        } => Bound::Ring {
            frame,
            major,
            minor,
            inside: !inside,
        },
    }
}

/// `tool` less what lies on the side of `b` it does not keep, within `reach` of `at`.
fn bounded(tool: &Brep, b: &Bound, at: Point3, reach: f64, feature: &str) -> Result<Brep> {
    let (solid, inside) = match *b {
        Bound::Clip(clip) => return clipped(tool, &clip, at, reach, feature),
        Bound::Ball {
            frame,
            radius,
            inside,
        } => (crate::primitive::sphere(&frame, radius, feature)?, inside),
        Bound::Ring {
            frame,
            major,
            minor,
            inside,
        } => (
            crate::primitive::torus(&frame, major, minor, feature)?,
            inside,
        ),
    };
    let near = cube(at, reach, feature)?;
    let wrong = if inside {
        boolean::difference(&near, &solid)?
    } else {
        boolean::intersection(&near, &solid)?
    };
    boolean::difference(tool, &wrong)
}

/// The cube about `at` reaching `reach` each way along the axes.
fn cube(at: Point3, reach: f64, feature: &str) -> Result<Brep> {
    sweep::extrude(
        &Profile::rect(Vec2::ZERO, 2.0 * reach, 2.0 * reach),
        &Frame::from_axis(at - Vec3::Z * reach, Vec3::Z)?,
        2.0 * reach,
        feature,
    )
}

/// The trim of a piece by the face `g` its strip runs onto at the points `crossing` of the edge
/// between them, keeping the side of `g` the strip's own face lies on: the side the body lies on
/// where the piece `fills`, the other where it cuts. None for a surface other than a plane,
/// cylinder or cone, or where `round` a sphere or torus.
#[allow(clippy::too_many_arguments)]
fn spill(
    body: &Brep,
    g: FaceId,
    crossing: &[Point3],
    width: f64,
    reach: f64,
    fills: bool,
    rim: Option<(EdgeId, FaceId)>,
    round: bool,
) -> Option<Spill> {
    let q = crossing[crossing.len() / 2];
    let step = if fills { 0.1 } else { -0.1 } * width;
    let clip = bound(body, g, q - outward(body, g, q) * step, round)?;
    // The own face runs on under the fill it carries, and over the air a cut leaves.
    let rim = match rim {
        Some((edge, own)) => Some(Rim {
            edge,
            own: bound(body, own, q - outward(body, own, q) * step, true)?,
            fills,
        }),
        None => None,
    };
    let (mut lo, mut hi) = (q, q);
    for p in crossing {
        lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    Some(Spill {
        rim,
        face: g,
        clip,
        at: lo + (hi - lo) * 0.5,
        reach: 0.5 * lo.dist(hi) + reach,
    })
}

/// Whether the rounds of two picked edges that share a face but no vertex share a ball: where the
/// paths their balls' centres run along meet, within the tolerance, as a set-back corner's rim
/// rounds do. Two such rounds touch where that ball touches the face, and sewn they pass through
/// each other there, at a touch the solid checker reads within rounding. Cut as tools, each trims
/// the other. Rounds whose balls only overlap cross at an angle, which the checker sees. A ball
/// that reaches past the body's walls is no round's: the paths of a short edge's two neighbours
/// cross beyond their rounds' trimmed ends.
fn rounds_meet(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    ends: &[[End; 2]],
    radius: f64,
) -> bool {
    const SAMPLES: usize = 16;
    // A path's balls' centres: samples, and the length, so that every centre is within half a
    // step's length of a sample.
    struct Run {
        path: Path,
        centre: Vec2,
        samples: Vec<Point3>,
        length: f64,
    }
    let runs: Vec<Option<Run>> = sections
        .iter()
        .map(|s| {
            let sign = if s.convex { -1.0 } else { 1.0 };
            let centre = fillet_centre(s, radius, sign).ok()?;
            let samples = (0..=SAMPLES)
                .map(|k| s.path.place_along(centre, k as f64 / SAMPLES as f64))
                .collect();
            let length = match s.path {
                Path::Prism { length, .. } => length,
                Path::Ring { span, .. } => centre.x.abs() * span.abs(),
            };
            Some(Run {
                path: s.path,
                centre,
                samples,
                length,
            })
        })
        .collect();
    // Where two paths meet: about each pair of samples near enough that the paths could meet
    // between them, a search whose step halves when it no longer moves. Paths that meet tangent
    // are within the tolerance along a stretch, which the search would crawl down, so it stops at
    // the first point within; points of one stretch are one meeting.
    let meetings = |a: &Run, b: &Run| {
        let slack = 0.5 * (a.length + b.length) / SAMPLES as f64 + tol::LINEAR;
        let gap = |f: f64, g: f64| {
            a.path
                .place_along(a.centre, f)
                .dist(b.path.place_along(b.centre, g))
        };
        let mut found: Vec<Point3> = Vec::new();
        for (k, p) in a.samples.iter().enumerate() {
            for (l, q) in b.samples.iter().enumerate() {
                if p.dist(*q) > slack {
                    continue;
                }
                let mut best = (
                    p.dist(*q),
                    k as f64 / SAMPLES as f64,
                    l as f64 / SAMPLES as f64,
                );
                let mut step = 1.0 / SAMPLES as f64;
                let mut moves = 0;
                while step > 1e-15 && best.0 > tol::LINEAR && moves < 1000 {
                    moves += 1;
                    let (_, f, g) = best;
                    let mut moved = false;
                    for (df, dg) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
                        let (nf, ng) = ((f + df).clamp(0.0, 1.0), (g + dg).clamp(0.0, 1.0));
                        let d = gap(nf, ng);
                        if d < best.0 {
                            best = (d, nf, ng);
                            moved = true;
                        }
                    }
                    if !moved {
                        step *= 0.5;
                    }
                }
                let at = a.path.place_along(a.centre, best.1);
                if best.0 <= tol::LINEAR && found.iter().all(|m| m.dist(at) > slack) {
                    found.push(at);
                }
            }
        }
        found
    };
    let mut walls = None;
    for (i, a) in picked.iter().enumerate() {
        let ea = body.edge(a.edge);
        for (j, b) in picked.iter().enumerate().skip(i + 1) {
            let eb = body.edge(b.edge);
            let shares_vertex = [eb.start, eb.end]
                .iter()
                .any(|v| *v == ea.start || *v == ea.end);
            if shares_vertex || !a.faces.iter().any(|f| b.faces.contains(f)) {
                continue;
            }
            if vanishes(&sections[i], ends[i]) || vanishes(&sections[j], ends[j]) {
                continue;
            }
            // Two rounds on one axis from end to end are one round, the face between them gone.
            if let (Some(sa), Some(sb)) = (
                spine(&sections[i], ends[i], radius),
                spine(&sections[j], ends[j], radius),
            ) && [sb, [sb[1], sb[0]]]
                .iter()
                .any(|sb| (0..2).all(|k| sa[k].dist(sb[k]) <= tol::LINEAR))
            {
                continue;
            }
            let (Some(ra), Some(rb)) = (&runs[i], &runs[j]) else {
                continue;
            };
            for centre in meetings(ra, rb) {
                let walls =
                    walls.get_or_insert_with(|| crate::distance::Nearest::boundary(body).ok());
                let clear = walls
                    .as_ref()
                    .and_then(|w| w.to(centre).ok())
                    .is_some_and(|n| n.distance >= radius - tol::LINEAR);
                if clear {
                    return true;
                }
            }
        }
    }
    false
}

/// Refuses blends of two picked edges that share a face but no vertex when their strips on that
/// face would overlap: the two blends would cut into each other, and neither would be a blend.
fn check_apart(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
) -> Result<()> {
    match overlap(body, picked, sections, outlines) {
        Some(o) => Err(Error::Unsupported(format!(
            "blends {} and {} wide meet or overlap on face {}",
            o.widths[0],
            o.widths[1],
            face_label(body, picked[o.edges[0]].faces[o.sides[0]])
        ))),
        None => Ok(()),
    }
}

/// Two picked edges whose blends' strips overlap on the face they share: `edges` by index into
/// the picked ones, `sides` the shared face's index in each one's `faces`, and the strips' widths.
struct Overlap {
    edges: [usize; 2],
    sides: [usize; 2],
    widths: [f64; 2],
}

/// The first pair of picked edges sharing a face but no vertex whose strips on it overlap.
fn overlap(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
) -> Option<Overlap> {
    const SAMPLES: usize = 16;
    for (i, a) in picked.iter().enumerate() {
        let ea = body.edge(a.edge);
        for (j, b) in picked.iter().enumerate() {
            let eb = body.edge(b.edge);
            if i == j
                || [eb.start, eb.end]
                    .iter()
                    .any(|v| *v == ea.start || *v == ea.end)
            {
                continue;
            }
            // Only edges running side by side can hold strips between them; edges that meet at
            // an angle, or across a corner the blend swallows, are the corners' to resolve.
            let beside = match (sections[i].path, sections[j].path) {
                (Path::Prism { frame: fa, .. }, Path::Prism { frame: fb, .. }) => {
                    fa.z.cross(fb.z).norm() <= 1e-9
                }
                (Path::Ring { circle: ca, .. }, Path::Ring { circle: cb, .. }) => {
                    ca.z.cross(cb.z).norm() <= 1e-9
                        && (cb.origin - ca.origin).cross(ca.z).norm() <= tol::LINEAR
                }
                _ => false,
            };
            if !beside {
                continue;
            }
            for k in 0..2 {
                let Some(l) = (0..2).find(|&l| b.faces[l] == a.faces[k]) else {
                    continue;
                };
                let (dir, wa) = outlines[i].reach[k];
                let (dir_b, wb) = outlines[j].reach[l];
                // On a face straight across both sections the strips share one line, and one
                // running the same way as this one starts at its edge and reaches away from it.
                let dir_b = match (sections[i].path, sections[j].path) {
                    (Path::Prism { frame: fa, .. }, Path::Prism { frame: fb, .. }) => {
                        let v = fb.x * dir_b.x + fb.y * dir_b.y;
                        Vec2::new(v.dot(fa.x), v.dot(fa.y))
                    }
                    (Path::Ring { circle: ca, .. }, Path::Ring { circle: cb, .. }) => {
                        Vec2::new(dir_b.x, dir_b.y * cb.z.dot(ca.z))
                    }
                    _ => Vec2::ZERO,
                };
                let straight = matches!(
                    (sections[i].touched(k).0, sections[j].touched(l).0),
                    (Trace::Line, Trace::Line)
                );
                let away = straight && dir_b.dot(dir) > 0.0;
                let toward = if away { 0.0 } else { wb };
                let (t0, t1) = eb.range;
                let Some(cv) = &eb.curve else { continue };
                for n in 0..=SAMPLES {
                    let q = cv.eval(t0 + (t1 - t0) * n as f64 / SAMPLES as f64);
                    let (q2, inside) = in_section(&sections[i], q);
                    let reach = (q2 - sections[i].p).dot(dir);
                    let off = (q2 - sections[i].p).cross(dir).abs();
                    // Strips that overlap by the tolerance meet, however the overlap rounds: read
                    // with its few ulps to spare, as the sewing reads the gap between their
                    // contacts, which it joins in one vertex.
                    let over = wa + toward - reach;
                    if inside
                        && reach > tol::LINEAR
                        && !tol::within(over, tol::LINEAR, q)
                        && off < wa
                    {
                        return Some(Overlap {
                            edges: [i, j],
                            sides: [k, l],
                            widths: [wa, wb],
                        });
                    }
                }
            }
        }
    }
    None
}

/// Why the ball does not fit where two fillets' strips overlap on the face between them, with the
/// faces beyond both planes and parallel, facing each other across a slot or back to back across
/// a plate: those faces, continued past the strip, never meet, so the ball cannot bridge over it,
/// and two parallel faces closer than twice the radius leave it no room, whatever the face between
/// them is bounded by.
fn unfit_between(body: &Brep, picked: &[Picked], o: &Overlap, radius: f64) -> Option<String> {
    let [i, j] = o.edges;
    let [k, l] = o.sides;
    let (a, b) = (picked[i].faces[1 - k], picked[j].faces[1 - l]);
    let (Surface::Plane(pa), Surface::Plane(pb)) = (&body.face(a).surface, &body.face(b).surface)
    else {
        return None;
    };
    // Edges of one convexity, so the faces face each other or turn their backs: a convex and a
    // concave edge beside parallel faces make a step, not a slot or a plate.
    let kind = |p: &Picked| run::convex(body, p.coedges[0]);
    let same = matches!((kind(&picked[i]), kind(&picked[j])), (Some(x), Some(y)) if x == y);
    if a == b || !same || pa.frame.z.cross(pb.frame.z).norm() > tol::TANGENT {
        return None;
    }
    let apart = (pb.frame.origin - pa.frame.origin).dot(pa.frame.z).abs();
    (apart < 2.0 * radius).then(|| {
        format!(
            "a fillet of radius {radius} whose ball does not fit between faces {} and {}, \
             parallel and {apart} apart",
            face_label(body, a),
            face_label(body, b)
        )
    })
}

/// Where two fillets' strips overlap on a planar strip between them, the faces beyond, if the
/// round goes there instead: the strip a plane bounded by the two edges and two others, the faces
/// past the edges planes. A ball too large for the strip rolls on those faces and the strip goes,
/// as if it had never been cut.
fn swallowed_strip(body: &Brep, picked: &[Picked], o: &Overlap) -> Option<(FaceId, FaceId)> {
    let [i, j] = o.edges;
    let [k, l] = o.sides;
    let strip = picked[i].faces[k];
    let (a, b) = (picked[i].faces[1 - k], picked[j].faces[1 - l]);
    let plane = |f: FaceId| matches!(body.face(f).surface, Surface::Plane(_));
    let loops = &body.face(strip).loops;
    let bounded = loops.len() == 1 && body.lp(loops[0]).coedges.len() == 4;
    (a != b && plane(a) && plane(b) && plane(strip) && bounded).then_some((a, b))
}

fn face_label(body: &Brep, f: FaceId) -> String {
    let names: Vec<String> = body.face(f).names.iter().map(|n| n.to_string()).collect();
    if names.is_empty() {
        format!("#{}", f.index())
    } else {
        names.join("/")
    }
}

/// The faces with a coedge at `v`.
fn faces_at(body: &Brep, v: VertexId) -> BTreeSet<FaceId> {
    body.coedge_ids()
        .filter(|&c| body.coedge_start(c) == v)
        .map(|c| body.coedge_face(c))
        .collect()
}

/// A point on the picked edge a little way in from its end `v`, to tell which side of a surface
/// through `v` the piece lies on.
fn inward_point(body: &Brep, e: EdgeId, v: VertexId, step: f64) -> Point3 {
    let edge = body.edge(e);
    let curve = edge.curve.as_ref().expect("a picked edge has a curve");
    let (t0, t1) = edge.range;
    let speed = curve.d1(0.5 * (t0 + t1)).1.norm().max(1e-300);
    let dt = (step / speed).min(0.5 * (t1 - t0));
    curve.eval(if v == edge.start { t0 + dt } else { t1 - dt })
}

/// The end of a piece whose edge meets no other picked edge at `v`, square on the one other face
/// there or trimmed where it runs past that face.
fn free_end(body: &Brep, pk: &Picked, o: &Outline, v: VertexId) -> Result<End> {
    wall_end(body, pk, o, v, false)
}

/// Only a straight blend with a free end can run its tool through a spline wall.
/// Corner joins need an analytic clip to intersect with the other pieces.
fn wall_end(body: &Brep, pk: &Picked, o: &Outline, v: VertexId, spline: bool) -> Result<End> {
    let unsupported = || {
        Err(Error::Unsupported(
            "a blend whose edge ends where more than one other face meets it, or on a face that is \
             neither a plane, cylinder or cone nor an extrusion or spline surface falling away \
             from the vertex of a convex edge"
                .into(),
        ))
    };
    // A face on the same surface as one of the edge's own (a boss's underside flush with the top
    // it overhangs) continues that face past the vertex: the piece ends on the other.
    let others: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| !pk.faces.contains(f))
        .filter(|&f| {
            !pk.faces
                .iter()
                .any(|&g| boolean::same_domain(&body.face(f).surface, &body.face(g).surface))
        })
        .collect();
    let [f] = others.as_slice() else {
        return unsupported();
    };
    let at = body.vertex(v).point;
    let along = leaving(body, pk.edge, v)
        .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
    let n = outward(body, *f, at);
    if matches!(body.face(*f).surface, Surface::Plane(_)) && parallel(n, along) {
        return Ok(End::Exact);
    }
    // A step along the edge can cross the face's surface a second time. Where the edge crosses
    // the face, its tangent at the vertex tells which side to keep.
    let q = inward_point(body, pk.edge, v, o.radius);
    let crosses = along.dot(n).abs() > tol::TANGENT;
    let inward = if crosses { along } else { q - at };
    let keep = if inward.dot(n) >= 0.0 { n } else { -n };
    let mut clip = match &body.face(*f).surface {
        // The face's own plane, not one through the vertex, which lies on it only to tolerance:
        // the trimmed end must coincide with the face it stops on.
        Surface::Plane(p) => Clip::Plane {
            origin: p.frame.origin,
            keep,
        },
        Surface::Cylinder(c) => about(c.frame, c.radius, 0.0, q),
        Surface::Cone(c) => about(c.frame, c.radius, c.half_angle.tan(), q),
        _ if run::convex(body, pk.coedges[0]) == Some(true)
            && bends_away(body, *f, at, n, along, o) =>
        {
            Clip::Plane { origin: at, keep }
        }
        Surface::Nurbs(_) | Surface::Extrusion(_) if spline && along.dot(n).abs() >= GLANCING => {
            // Allow twice the section's reach at this incidence. Check after the cut
            // that the wall took the entire end of the prism.
            return Ok(End::Spline {
                face: *f,
                // A post stands outside the wall; a pocket ends on its inside.
                sign: along.dot(n).signum(),
                run: 2.0 * o.radius / along.dot(n).abs(),
            });
        }
        _ => return unsupported(),
    };
    if let Clip::About {
        origin,
        axis,
        inside,
        ..
    } = &mut clip
        && crosses
    {
        let rel = at - *origin;
        *inside = keep.dot(rel - *axis * rel.dot(*axis)) < 0.0;
    }
    Ok(End::Trim(clip))
}

/// Whether face `f`, which an edge ends on at `at` with `n` its outward normal there, falls away
/// behind its tangent plane wherever a piece run on past `at` could reach it, the edge leaving
/// `at` along `along` and so running past it against `along`, out through the face. The piece is
/// then trimmed by that plane and removes what it would if trimmed by the face: at such a corner the
/// body near the vertex lies all behind the plane. Decided from control points ([`behind`]) on an
/// extrusion, by its curve, and on a B-spline surface; no other face is.
fn bends_away(body: &Brep, f: FaceId, at: Point3, n: Vec3, along: Vec3, o: &Outline) -> bool {
    let out = -along.dot(n);
    if out < GLANCING {
        return false;
    }
    let reach = 4.0 * o.radius / out;
    match &body.face(f).surface {
        Surface::Extrusion(x) => behind::extrusion_behind(&x.curve, x.dir, at, n, reach),
        Surface::Nurbs(s) => behind::nurbs_behind(s, at, n, reach),
        _ => false,
    }
}

/// The end at `v` of ring `i` on a flat parallel to its axis, its plane keeping the side `keep`,
/// that its section reaches or passes nearer the axis than, with air past the flat for a cut and
/// the body past it for a fill, where the flat's straight edge across the ring's plane face runs to
/// the vertex `far` of picked arc `j` of the same circle with the same section, as across a flat of
/// a double-D shaft, or to the far end of the ring's own arc, as across the one flat of a D shaft
/// or a D pocket (`j` is then `i`). The pieces make one ring, and each end lies on the plane
/// through the axis square to the flat, where they meet. With the outward normal of the ring's
/// plane face. None at any other end.
fn meets_across_flat(
    body: &Brep,
    picked: &[Picked],
    (sections, outlines): (&[Section], &[Outline]),
    i: usize,
    v: VertexId,
    keep: Vec3,
) -> Option<(Clip, usize, VertexId, Vec3)> {
    let (s, o) = (&sections[i], &outlines[i]);
    let Path::Ring { circle, .. } = s.path else {
        return None;
    };
    let near = body.vertex(v).point;
    let short = nearest_axis(&o.profile.loops[0].segments) - (circle.origin - near).dot(keep);
    if keep.dot(circle.z).abs() > tol::ANGULAR || !tol::within(short, 0.0, near) {
        return None;
    }
    let pk = &picked[i];
    for &face in &pk.faces {
        if !matches!(body.face(face).surface, Surface::Plane(_)) {
            continue;
        }
        for &l in &body.face(face).loops {
            for &c in &body.lp(l).coedges {
                let id = body.coedge(c).edge;
                let e = body.edge(id);
                let far = match (e.start == v, e.end == v) {
                    (true, false) => e.end,
                    (false, true) => e.start,
                    _ => continue,
                };
                if id == pk.edge || !matches!(e.curve, Some(Curve::Line(_))) {
                    continue;
                }
                let flat = body.coedge_face(body.partner(c)?);
                if (outward(body, flat, near).dot(keep) < 0.0) != s.convex {
                    return None;
                }
                let j = picked.iter().enumerate().position(|(j, other)| {
                    let e = body.edge(other.edge);
                    (e.start == far || e.end == far)
                        && other.faces.contains(&face)
                        && same_ring((sections, outlines), i, j)
                })?;
                let clip = Clip::Plane {
                    origin: circle.origin,
                    keep: (near - body.vertex(far).point).unit()?,
                };
                return Some((clip, j, far, outward(body, face, near)));
            }
        }
    }
    None
}

/// Whether ring `j` is as convex as ring `i` and lies on its circle with the same section.
fn same_ring((sections, outlines): (&[Section], &[Outline]), i: usize, j: usize) -> bool {
    let (Path::Ring { circle, .. }, Path::Ring { circle: c, .. }) =
        (sections[i].path, sections[j].path)
    else {
        return false;
    };
    let mine = cap_points(&outlines[i]);
    let theirs: Vec<Vec2> = cap_points(&outlines[j])
        .into_iter()
        .map(|q| Vec2::new(q.x, q.y * c.z.dot(circle.z)))
        .collect();
    let within = |a: &[Vec2], b: &[Vec2]| {
        a.iter()
            .all(|&p| b.iter().any(|&q| p.dist(q) <= tol::LINEAR))
    };
    sections[j].convex == sections[i].convex
        && c.origin.dist(circle.origin) <= tol::LINEAR
        && parallel(c.z, circle.z)
        && within(&mine, &theirs)
        && within(&theirs, &mine)
}

/// The end at `v` of ring `i` on a wall of a cut into the ring's plane face that stops short of
/// the section's depth, as a flat or keyway milled partway down a shaft does. The ring runs round
/// the shaft: its plane face lies on the axis's side of it. The cut's straight edges across that
/// face, each convex, each on a wall parallel to the axis whose plane the section stays clear of,
/// run from `v` to the vertex `far` of picked arc `j` of the same circle with the same section,
/// less than a half turn on, every vertex between them no farther from the axis than the
/// section's nearest point, and from `v` to `far` the ring sweeps only air above the cut's floor
/// and the shaft below it ([`sweeps_shaft`]). So the pieces make one ring, each end on the plane
/// through the axis square to the chord from `v` to `far` as across a flat
/// ([`meets_across_flat`]), with nothing past the walls trimming it. None at any other end. Every
/// test reads the same from `far`, so the ring closes at both ends of a cut or at neither.
fn closes_under_cut(
    body: &Brep,
    picked: &[Picked],
    rings: (&[Section], &[Outline]),
    i: usize,
    v: VertexId,
) -> Option<(Clip, usize, VertexId)> {
    let (s, o) = (&rings.0[i], &rings.1[i]);
    let Path::Ring { circle, .. } = s.path else {
        return None;
    };
    let pk = &picked[i];
    let k = pk
        .faces
        .iter()
        .position(|&f| matches!(body.face(f).surface, Surface::Plane(_)))?;
    let face = pk.faces[k];
    let inner = nearest_axis(&o.profile.loops[0].segments);
    if !s.convex || s.m[k].x >= 0.0 || inner <= tol::LINEAR {
        return None;
    }
    let off_axis = |p: Point3| {
        let r = p - circle.origin;
        (r - circle.z * r.dot(circle.z)).norm()
    };
    let coedges = &body.lp(body.coedge(pk.coedges[k]).lp).coedges;
    let n = coedges.len();
    let at = coedges.iter().position(|&c| c == pk.coedges[k])?;
    let co = body.coedge(pk.coedges[k]);
    let head = if co.reversed {
        body.edge(co.edge).start
    } else {
        body.edge(co.edge).end
    };
    let mut u = v;
    let mut walls = Vec::new();
    for step in 1..n {
        let c = coedges[if head == v { at + step } else { at + n - step } % n];
        let e = body.edge(body.coedge(c).edge);
        let wall = body.coedge_face(body.partner(c)?);
        let Surface::Plane(p) = &body.face(wall).surface else {
            return None;
        };
        // How far behind the wall the axis lies, where a section nearer the axis passes it.
        let behind = (p.frame.origin - circle.origin).dot(outward(body, wall, p.frame.origin));
        if !matches!(e.curve, Some(Curve::Line(_)))
            || p.frame.z.dot(circle.z).abs() > tol::ANGULAR
            || run::convex(body, c) != Some(true)
            || inner < behind - tol::LINEAR
        {
            return None;
        }
        walls.push(wall);
        u = if e.start == u { e.end } else { e.start };
        let ending: Vec<usize> = (0..picked.len())
            .filter(|&j| {
                let e = body.edge(picked[j].edge);
                e.start == u || e.end == u
            })
            .collect();
        match ending[..] {
            [] if off_axis(body.vertex(u).point) <= inner + tol::LINEAR => {}
            [j] if picked[j].faces.contains(&face) && same_ring(rings, i, j) => {
                let (near, far) = (body.vertex(v).point, body.vertex(u).point);
                let chord = (near - far).unit()?;
                // Each arc leaves its end away from the other: the cut takes the lesser turn.
                let lesser = [(pk.edge, v, chord), (picked[j].edge, u, -chord)]
                    .into_iter()
                    .all(|(e, at, away)| {
                        leaving(body, e, at).is_some_and(|d| d.dot(away) > tol::ANGULAR)
                    });
                let clip = Clip::Plane {
                    origin: circle.origin,
                    keep: chord,
                };
                return (lesser && sweeps_shaft(body, pk, (s, o), k, &walls, [near, far]))
                    .then_some((clip, j, u));
            }
            _ => return None,
        }
    }
    None
}

/// The end at `v` of ring `i` on a wall of a cut through the ring's plane face that its strip on
/// that face reaches round behind, as a blend round a keyed bore does once it is wider than the
/// keyway's corners lie out from the bore. The ring runs round a bore: its plane face lies away
/// from the axis, and its other face is a cylinder, so all it takes lies under that strip. The
/// cut's straight edges across the plane face, each convex, each on a plane wall parallel to the
/// axis, none nearer the axis than the ring's circle, run from `v` to the vertex `far` of picked
/// arc `j` of the same circle with the same section, less than a half turn on, every vertex
/// between them nearer the axis than the strip's far edge: the strip passes behind them unbroken,
/// and what the ring takes behind the cut is of one piece with the rest. From `v` to `far` the
/// ring sweeps no face but the walls and the arcs' own ([`sweep_clear`]): any other is a plane or
/// cylinder along the axis that keeps farther from it than the section reaches, as a hub's
/// outside does, or lies clear of the sweep. The pieces make one ring, each end on the plane
/// through the axis square to the chord from `v` to `far` as below a short cut
/// ([`closes_under_cut`]), with nothing trimming it. None at any other end. Every test reads the
/// same from `far`, so the ring closes at both ends of a cut or at neither.
fn closes_behind_cut(
    body: &Brep,
    picked: &[Picked],
    rings: (&[Section], &[Outline]),
    i: usize,
    v: VertexId,
) -> Option<(Clip, usize, VertexId)> {
    let (s, o) = (&rings.0[i], &rings.1[i]);
    let Path::Ring { circle, .. } = s.path else {
        return None;
    };
    let pk = &picked[i];
    let k = pk
        .faces
        .iter()
        .position(|&f| matches!(body.face(f).surface, Surface::Plane(_)))?;
    let face = pk.faces[k];
    if !s.convex || s.m[k].x <= 0.0 {
        return None;
    }
    let outer = cap_points(o)
        .iter()
        .fold(f64::NEG_INFINITY, |x, q| x.max(q.x));
    let off_axis = |p: Point3| {
        let r = p - circle.origin;
        (r - circle.z * r.dot(circle.z)).norm()
    };
    let coedges = &body.lp(body.coedge(pk.coedges[k]).lp).coedges;
    let n = coedges.len();
    let at = coedges.iter().position(|&c| c == pk.coedges[k])?;
    let co = body.coedge(pk.coedges[k]);
    let head = if co.reversed {
        body.edge(co.edge).start
    } else {
        body.edge(co.edge).end
    };
    let mut u = v;
    let mut walls = Vec::new();
    for step in 1..n {
        let c = coedges[if head == v { at + step } else { at + n - step } % n];
        let e = body.edge(body.coedge(c).edge);
        let wall = body.coedge_face(body.partner(c)?);
        let Surface::Plane(p) = &body.face(wall).surface else {
            return None;
        };
        let from = body.vertex(u).point;
        u = if e.start == u { e.end } else { e.start };
        let to = body.vertex(u).point;
        // The edge's point nearest the axis, which it lies square to.
        let along = to - from;
        let t = ((circle.origin - from).dot(along) / along.dot(along)).clamp(0.0, 1.0);
        if !matches!(e.curve, Some(Curve::Line(_)))
            || p.frame.z.dot(circle.z).abs() > tol::ANGULAR
            || run::convex(body, c) != Some(true)
            || off_axis(from + along * t) < s.p.x - tol::LINEAR
        {
            return None;
        }
        walls.push(wall);
        let ending: Vec<usize> = (0..picked.len())
            .filter(|&j| {
                let e = body.edge(picked[j].edge);
                e.start == u || e.end == u
            })
            .collect();
        match ending[..] {
            [] if off_axis(to) < outer - tol::LINEAR => {}
            [j] if picked[j].faces.contains(&face) && same_ring(rings, i, j) => {
                let (near, far) = (body.vertex(v).point, to);
                let chord = (near - far).unit()?;
                // Each arc leaves its end away from the other: the cut takes the lesser turn.
                let lesser = [(pk.edge, v, chord), (picked[j].edge, u, -chord)]
                    .into_iter()
                    .all(|(e, at, away)| {
                        leaving(body, e, at).is_some_and(|d| d.dot(away) > tol::ANGULAR)
                    });
                let clip = Clip::Plane {
                    origin: circle.origin,
                    keep: chord,
                };
                // How near the axis a plane or cylinder along it comes at the least.
                let least = |f: FaceId| match &body.face(f).surface {
                    Surface::Plane(p) if p.frame.z.dot(circle.z).abs() <= tol::ANGULAR => {
                        (p.frame.origin - circle.origin).dot(p.frame.z).abs()
                    }
                    Surface::Cylinder(c) if parallel(c.frame.z, circle.z) => {
                        (off_axis(c.frame.origin) - c.radius).abs()
                    }
                    _ => 0.0,
                };
                let side = |p: &Picked| p.faces[usize::from(p.faces[0] == face)];
                let bore = [side(pk), side(&picked[j])];
                let apart = |f: FaceId| {
                    f == face
                        || bore.contains(&f)
                        || walls.contains(&f)
                        || least(f) > outer + tol::LINEAR
                };
                let clear = bore
                    .iter()
                    .all(|&f| matches!(body.face(f).surface, Surface::Cylinder(_)))
                    && sweep_clear(body, (s, o), [near, far], apart);
                return (lesser && clear).then_some((clip, j, u));
            }
            _ => return None,
        }
    }
    None
}

/// Whether the ring of `pk`, of section `s` and outline `o`, its plane face `pk.faces[k]`, run on
/// from `near` to `far` past the `walls` of a cut into that face, sweeps only air above the cut's
/// floor and the shaft below it. The walls stand on floors square to the axis that face the way
/// the ring's plane face does, above the section's deepest point. Walls and floors are bounded by
/// each other and the ring's two faces alone, so the shaft runs on under the floors.
/// And every other face lies clear of the box round what the ring sweeps from `near` to `far`, by
/// more than the tolerance along one of that box's three axes ([`span_along`]), so nothing stands
/// in the cut or cuts into the shaft there.
fn sweeps_shaft(
    body: &Brep,
    pk: &Picked,
    (s, o): (&Section, &Outline),
    k: usize,
    walls: &[FaceId],
    [near, far]: [Point3; 2],
) -> bool {
    let Path::Ring { circle, .. } = s.path else {
        return false;
    };
    let cap = cap_points(o);
    let most = |f: fn(&Vec2) -> f64| cap.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    let (high, low) = (most(|q| q.y), -most(|q| -q.y));
    let up = s.n[k].y;
    let deep = if up > 0.0 { low } else { high };
    let (face, side) = (pk.faces[k], pk.faces[1 - k]);
    let around = |f: FaceId| {
        body.face(f)
            .loops
            .iter()
            .flat_map(|&l| &body.lp(l).coedges)
            .map(|&c| body.partner(c).map(|c| body.coedge_face(c)))
    };
    let mut floors: Vec<FaceId> = Vec::new();
    for g in walls.iter().flat_map(|&w| around(w)) {
        let Some(g) = g else {
            return false;
        };
        if g == face || g == side || walls.contains(&g) || floors.contains(&g) {
            continue;
        }
        let Surface::Plane(p) = &body.face(g).surface else {
            return false;
        };
        // The floor's height is taken at a vertex of it: its plane's origin may lie far off.
        let mut coedges = body.face(g).loops.iter().flat_map(|&l| &body.lp(l).coedges);
        let Some(&c) = coedges.next() else {
            return false;
        };
        let at = body.vertex(body.coedge_start(c)).point;
        let n = outward(body, g, p.frame.origin);
        let above = ((at - circle.origin).dot(circle.z) - deep) * up;
        // A floor one tolerance above is still where the side's contact ends ([`run::beyond`]),
        // however the arc at either end of the cut rounds its height.
        if !parallel(n, circle.z)
            || n.dot(circle.z) * up <= 0.0
            || tol::within(above, tol::LINEAR, at)
        {
            return false;
        }
        floors.push(g);
    }
    if floors.is_empty()
        || floors
            .iter()
            .flat_map(|&f| around(f))
            .any(|g| !g.is_some_and(|g| g == side || walls.contains(&g)))
    {
        return false;
    }
    sweep_clear(body, (s, o), [near, far], |f| {
        f == face || f == side || walls.contains(&f) || floors.contains(&f)
    })
}

/// Whether every face of `body` but those `apart` holds lies clear of the box round what the ring
/// of section `s` and outline `o` sweeps from `near` to `far`, by more than the tolerance along
/// one of that box's three axes ([`span_along`]).
fn sweep_clear(
    body: &Brep,
    (s, o): (&Section, &Outline),
    [near, far]: [Point3; 2],
    apart: impl Fn(FaceId) -> bool,
) -> bool {
    let Path::Ring { circle, .. } = s.path else {
        return false;
    };
    let cap = cap_points(o);
    let most = |f: fn(&Vec2) -> f64| cap.iter().map(f).fold(f64::NEG_INFINITY, f64::max);
    let (outer, high, low) = (most(|q| q.x), most(|q| q.y), -most(|q| -q.y));
    let radial = |p: Point3| {
        let r = p - circle.origin;
        (r - circle.z * r.dot(circle.z)).unit()
    };
    let (Some(a), Some(b), Some(chord)) = (radial(near), radial(far), (near - far).unit()) else {
        return false;
    };
    let Some(mid) = (a + b).unit() else {
        return false;
    };
    let inner = nearest_axis(&o.profile.loops[0].segments);
    let wide = outer * a.dot(chord).abs().max(b.dot(chord).abs());
    let swept = [
        (mid, inner * a.dot(mid).min(b.dot(mid)), outer),
        (chord, -wide, wide),
        (circle.z, low, high),
    ];
    body.face_ids().filter(|&f| !apart(f)).all(|f| {
        swept.iter().any(|&(d, lo, hi)| {
            let (least, most) = span_along(body, f, circle.origin, d);
            most < lo - tol::LINEAR || least > hi + tol::LINEAR
        })
    })
}

/// How far along `d` from `origin` face `f` begins and ends, or no nearer and no farther than it
/// does: a plane, cylinder, cone or extrusion reaches no farther along a line than its edges do,
/// and any other face is taken by its box.
fn span_along(body: &Brep, f: FaceId, origin: Point3, d: Vec3) -> (f64, f64) {
    let edged = matches!(
        body.face(f).surface,
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_)
    );
    if !edged {
        let bb = crate::measure::face_box(body, f);
        let (c, h) = ((bb.center() - origin).dot(d), (bb.max - bb.min) * 0.5);
        let reach = h.x * d.x.abs() + h.y * d.y.abs() + h.z * d.z.abs();
        return (c - reach, c + reach);
    }
    let coedges = body.face(f).loops.iter().flat_map(|&l| &body.lp(l).coedges);
    coedges
        .flat_map(|&c| {
            let e = body.edge(body.coedge(c).edge);
            let turns = e.curve.iter().flat_map(move |c| {
                let ts = c.extremes(d, e.range.0, e.range.1);
                ts.into_iter().map(move |t| c.eval(t))
            });
            [body.vertex(e.start).point, body.vertex(e.end).point]
                .into_iter()
                .chain(turns)
        })
        .map(|p| (p - origin).dot(d))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        })
}

/// How many faces of `b` lie on the plane through `origin` square to `keep` and face along `keep`,
/// and their area. A ring trimmed by a flat it runs on past ([`meets_across_flat`]) changes nothing
/// past the flat, so the faces a cut leaves facing the ring, or a fill facing away from it, only
/// grow: where the flat stops short of the section, as over a shoulder, a cut's trim leaves a step
/// that is a new such face or widens one it joins, and material past the flat stays; where it has
/// a gap, a fill's trim leaves its end bare there. A fill adds nothing behind the face it rolls on
/// either, so the faces facing away from the fill on that face's plane only grow where the ring
/// runs over a gap in it.
fn facing(b: &Brep, (origin, keep): (Point3, Vec3)) -> (usize, f64) {
    b.face_ids()
        .filter(|&f| {
            let Surface::Plane(p) = &b.face(f).surface else {
                return false;
            };
            parallel(p.frame.z, keep)
                && (p.frame.origin - origin).dot(keep).abs() <= tol::LINEAR
                && outward(b, f, origin).dot(keep) > 0.0
        })
        .fold((0, 0.0), |(n, a), f| {
            (n + 1, a + crate::measure::face_area(b, f))
        })
}

/// The end of a straight piece at a corner `v` where several planes besides its edge's own two
/// meet, every edge there convex: the body there is the region inside all the corner's planes, so
/// the piece runs past the vertex and is trimmed by each other plane, keeping the side its edge
/// lies on. The trim that needs the longest run, and the rest. None at any other vertex.
fn corner_trims(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    o: &Outline,
    v: VertexId,
) -> Result<Option<(Clip, Vec<Clip>)>> {
    if !matches!(s.path, Path::Prism { .. }) || !s.convex {
        return Ok(None);
    }
    let others: Vec<FaceId> = faces_at(body, v)
        .into_iter()
        .filter(|f| !pk.faces.contains(f))
        .collect();
    if others.len() < 2
        || others
            .iter()
            .any(|&f| !matches!(body.face(f).surface, Surface::Plane(_)))
    {
        return Ok(None);
    }
    let all_convex = body
        .coedge_ids()
        .filter(|&c| body.coedge_start(c) == v)
        .all(|c| run::convex(body, c) == Some(true));
    if !all_convex {
        return Ok(None);
    }
    let at = body.vertex(v).point;
    let along = leaving(body, pk.edge, v)
        .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
    let q = inward_point(body, pk.edge, v, o.radius);
    let mut clips: Vec<(f64, Clip)> = Vec::new();
    for f in others {
        let Surface::Plane(p) = &body.face(f).surface else {
            unreachable!("every other face is a plane");
        };
        let n = outward(body, f, at);
        let keep = if (q - at).dot(n) >= 0.0 { n } else { -n };
        let clip = Clip::Plane {
            origin: p.frame.origin,
            keep,
        };
        clips.push((overrun(o, &clip, at, along)?, clip));
    }
    clips.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut clips = clips.into_iter().map(|(_, c)| c);
    let first = clips.next().expect("two or more planes");
    Ok(Some((first, clips.collect())))
}

/// The cylinder or cone about `frame.z`, keeping the side of it `q` lies on.
fn about(frame: Frame, r0: f64, slope: f64, q: Point3) -> Clip {
    let l = frame.to_local(q);
    Clip::About {
        origin: frame.origin,
        axis: frame.z,
        r0,
        slope,
        inside: l.x.hypot(l.y) < r0 + slope * l.z,
    }
}

/// Whether picked edges `i` and `j` continue each other at `v`, each end `ei`, `ej` there: their
/// sections there are one, so their pieces meet face to face.
fn continues(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    (i, ei): (usize, usize),
    (j, ej): (usize, usize),
    v: VertexId,
) -> bool {
    let (Some(di), Some(dj)) = (
        leaving(body, picked[i].edge, v),
        leaving(body, picked[j].edge, v),
    ) else {
        return false;
    };
    if !tangent(di, -dj) {
        return false;
    }
    let cap = |k: usize, end: usize| -> Vec<Point3> {
        outlines[k].profile.loops[0]
            .segments
            .iter()
            .map(|sg| sections[k].path.place(sg.segment.start(), end == 1))
            .collect()
    };
    let (a, b) = (cap(i, ei), cap(j, ej));
    a.len() == b.len()
        && a.iter()
            .all(|p| b.iter().any(|q| p.dist(*q) <= tol::LINEAR))
}

/// Whether the mirror in the plane through `at` with unit normal `n` takes `s` to itself, for the
/// surfaces two plane walls can both meet in a line or a circle.
fn mirrors_itself(s: &Surface, at: Point3, n: Vec3) -> bool {
    match s {
        Surface::Plane(p) => p.frame.z.dot(n).abs() <= tol::TANGENT,
        Surface::Sphere(sp) => (sp.frame.origin - at).dot(n).abs() <= tol::LINEAR,
        _ => false,
    }
}

/// Two pieces that meet at a corner `v` of a face both their edges bound, each the mirror image
/// of the other: the mirror in the plane between their other faces, both planes, takes the shared
/// face's surface to itself. Their blend surfaces then cross on that plane, where both end.
fn miter(
    body: &Brep,
    picked: &[Picked],
    (i, j): (usize, usize),
    v: VertexId,
) -> Result<Option<[Clip; 2]>> {
    let (a, b) = (&picked[i], &picked[j]);
    let shared: Vec<FaceId> = a
        .faces
        .iter()
        .copied()
        .filter(|f| b.faces.contains(f))
        .collect();
    let [common] = shared.as_slice() else {
        return Ok(None);
    };
    let wall = |pk: &Picked| {
        pk.faces
            .into_iter()
            .find(|f| f != common)
            .expect("two faces")
    };
    let (wa, wb) = (wall(a), wall(b));
    let plane = |f: FaceId| matches!(body.face(f).surface, Surface::Plane(_));
    if !(plane(wa) && plane(wb)) {
        return Ok(None);
    }
    let at = body.vertex(v).point;
    let (na, nb) = (outward(body, wa, at), outward(body, wb, at));
    let Some(mid) = (na - nb).unit() else {
        return Ok(None);
    };
    if !mirrors_itself(&body.face(*common).surface, at, mid) {
        return Ok(None);
    }
    let keep = |pk: &Picked| {
        let q = inward_point(body, pk.edge, v, 1.0);
        let keep = if (q - at).dot(mid) >= 0.0 { mid } else { -mid };
        Clip::Plane { origin: at, keep }
    };
    Ok(Some([keep(a), keep(b)]))
}

/// The extra footprint beyond both end sections is bounded by those
/// sections and the two contacts. Test the boundary of the shared face
/// against all four limits, including loops entirely inside the footprint.
fn check_miter_footprint(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    pair: [usize; 2],
    v: VertexId,
    trims: &[Spill],
) -> Result<()> {
    use crate::boolean::csi::{curve_surface, signed_distance};
    use crate::geom::{Cylinder, Plane};
    let [a, b] = pair.map(|i| &picked[i]);
    let Some(&common) = a.faces.iter().find(|f| b.faces.contains(f)) else {
        return Ok(());
    };
    let shared = &body.face(common).surface;
    if !matches!(shared, Surface::Plane(_) | Surface::Sphere(_)) {
        return Ok(());
    }
    let origin = body.vertex(v).point;
    let plane = |p, n| Frame::from_axis(p, n).map(|frame| Surface::Plane(Plane { frame }));
    let mut limits = Vec::new();
    for i in pair {
        let pk = &picked[i];
        let k = usize::from(pk.faces[0] != common);
        let Some(along) = leaving(body, pk.edge, v) else {
            return Ok(());
        };
        limits.push((plane(origin, along)?, -1.));
        let s = &sections[i];
        let (dir, width) = outlines[i].reach[k];
        let q = s.p + dir * width;
        let contact = s.path.place(q, body.edge(pk.edge).end == v);
        // A circular contact on a flat face bounds a disk. On a sphere
        // it bounds a cap cut by the plane through the contact circle.
        let limit = match s.path {
            Path::Prism { frame, .. } => plane(contact, frame.x * dir.x + frame.y * dir.y)?,
            Path::Ring { circle, .. } if matches!(shared, Surface::Sphere(_)) => {
                plane(contact, circle.z)?
            }
            Path::Ring { circle, .. } => Surface::Cylinder(Cylinder {
                frame: circle,
                radius: q.x,
            }),
        };
        let side = signed_distance(&limit, origin).signum();
        limits.push((limit, side));
    }
    // On a sphere the two contact planes may also meet on the
    // opposite side. Keep the crossing on this upright's hemisphere.
    if let Surface::Sphere(ball) = shared {
        let [i, j] = pair;
        if let (Path::Ring { circle: x, .. }, Path::Ring { circle: y, .. }) =
            (sections[i].path, sections[j].path)
            && let Some(axis) = x.z.cross(y.z).unit()
        {
            let side = (origin - ball.frame.origin).dot(axis).signum();
            limits.push((plane(ball.frame.origin, axis)?, side));
        }
    }
    let inside = |p: Point3| {
        p.dist(origin) > tol::LINEAR
            && limits
                .iter()
                .all(|(surface, side)| signed_distance(surface, p) * side >= -tol::LINEAR)
    };
    for &lp in &body.face(common).loops {
        for &c in &body.lp(lp).coedges {
            let id = body.coedge(c).edge;
            if id == a.edge || id == b.edge || run::across(body, c) == Some(common) {
                continue;
            }
            let edge = body.edge(id);
            let Some(curve) = &edge.curve else { continue };
            if inside(curve.eval((edge.range.0 + edge.range.1) / 2.))
                || limits.iter().any(|(surface, _)| {
                    curve_surface(curve, edge.range, surface)
                        .ts
                        .into_iter()
                        .any(|t| inside(curve.eval(t)))
                })
            {
                // The crossing tool clips the corner against the faces past
                // the outer rim (as under an overhanging roof). A hole is
                // never such a trim, even where its wall meets both strips.
                if lp == body.face(common).loops[0]
                    && trims
                        .iter()
                        .any(|trim| run::across(body, c) == Some(trim.face))
                {
                    continue;
                }
                return Err(Error::Unsupported(
                    "a miter extending past the rim of the shared face or over a hole".into(),
                ));
            }
        }
    }
    Ok(())
}

/// Whether pieces `i` and `j`, meeting at corner `v` of the face they share, each cover what the
/// other reaches past the plane between their walls. Past it a piece's blend lies nearer the
/// other's wall than its own and within its strip of its own, so no farther along the other's edge
/// than that strip is wide. The other's blend is whole there if its edge is at least that long, or
/// if its far end meets another piece, whose blend covers what passes that end in turn.
fn outlast(
    body: &Brep,
    picked: &[Picked],
    outlines: &[Outline],
    (i, j): (usize, usize),
    v: VertexId,
) -> bool {
    let width = |k: usize, other: usize| {
        let side = (0..2).find(|&s| picked[other].faces.contains(&picked[k].faces[s]));
        side.map_or(f64::INFINITY, |s| outlines[k].reach[s].1)
    };
    [(i, j), (j, i)].iter().all(|&(k, other)| {
        let e = body.edge(picked[k].edge);
        let far = if e.start == v { e.end } else { e.start };
        let met = far == v
            || picked.iter().enumerate().any(|(n, p)| {
                let q = body.edge(p.edge);
                n != k && (q.start == far || q.end == far)
            });
        met || e
            .curve
            .as_ref()
            .is_some_and(|c| crate::topo::radial::length(c, e.range) >= width(other, k))
    })
}

/// The plane of the wall of `pk` that `other` does not share, as a point of it and its outward
/// normal at `at`; none where that face is not a plane.
fn wall_plane(body: &Brep, pk: &Picked, other: &Picked, at: Point3) -> Option<(Point3, Vec3)> {
    let wall = pk.faces.into_iter().find(|f| !other.faces.contains(f))?;
    match &body.face(wall).surface {
        Surface::Plane(p) => Some((p.frame.origin, outward(body, wall, at))),
        _ => None,
    }
}

/// Whether blends `i` and `j`, both convex or both concave and sharing one face at a vertex of
/// exactly three faces, meet across a sharp edge between their plane walls, so their surfaces
/// cross at the corner ([`strip`]): a post's upright edge between two foot rounds, a square
/// hole's between two rounds of its rim, a bar's between two rounds of its end.
fn crosses_past(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    (i, j): (usize, usize),
    v: VertexId,
) -> bool {
    if sections[i].convex != sections[j].convex || faces_at(body, v).len() != 3 {
        return false;
    }
    let (a, b) = (&picked[i], &picked[j]);
    let wall =
        |pk: &Picked, other: &Picked| pk.faces.into_iter().find(|f| !other.faces.contains(f));
    let (Some(wa), Some(wb)) = (wall(a, b), wall(b, a)) else {
        return false;
    };
    let plane = |f: FaceId| matches!(body.face(f).surface, Surface::Plane(_));
    plane(wa) && plane(wb) && bend_between(body, picked, (i, j), v).is_some()
}

/// The edge between the walls of convex blends `i` and `j`, which share one face at a vertex of
/// exactly three faces, where that edge is concave and so bends the other way from them: a
/// block's side against a cylinder's wall, under chamfers of the face on top of both, or a
/// tapered block's against a cone's, under rounds. Their surfaces cross at the corner
/// ([`strip`]), whatever surfaces the walls lie on.
fn meets_over_hollow(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    (i, j): (usize, usize),
    v: VertexId,
) -> Option<EdgeId> {
    let shared = picked[i]
        .faces
        .iter()
        .filter(|f| picked[j].faces.contains(f))
        .count();
    if !(sections[i].convex && sections[j].convex && faces_at(body, v).len() == 3 && shared == 1) {
        return None;
    }
    match kink_between(body, picked, (i, j), v, None) {
        Some((false, upright)) => Some(upright),
        _ => None,
    }
}

/// At a concave wall junction the ball rounding the convex rim has to
/// reach the upright on each wall before turning about it. Its centre
/// then lies on the upright shifted one radius into the material, and on
/// the inward offset of the sphere. Even the infinite line must reach it.
fn rim_cannot_reach(body: &Brep, a: &Picked, b: &Picked, v: VertexId, radius: f64) -> bool {
    let Some(common) = a.faces.into_iter().find(|f| b.faces.contains(f)) else {
        return false;
    };
    let face = body.face(common);
    let Surface::Sphere(s) = &face.surface else {
        return false;
    };
    if face.reversed {
        return false;
    }
    let p = body.vertex(v).point;
    let [u, w] = [a, b].map(|pk| {
        outward(
            body,
            if pk.faces[0] == common {
                pk.faces[1]
            } else {
                pk.faces[0]
            },
            p,
        )
    });
    let Some(axis) = u.cross(w).unit() else {
        return false;
    };
    [u, w].into_iter().any(|normal| {
        (p - s.frame.origin - normal * radius).cross(axis).norm() > s.radius - radius + tol::LINEAR
    })
}

/// Whether the edge at `v` between the walls of pieces `i` and `j`, the faces they do not share,
/// is convex; none where there is no such edge, or its faces meet tangentially.
fn bend_between(
    body: &Brep,
    picked: &[Picked],
    (i, j): (usize, usize),
    v: VertexId,
) -> Option<bool> {
    kink_between(body, picked, (i, j), v, None).map(|(convex, _)| convex)
}

/// [`bend_between`], and the edge between the walls; given the blends' `size`, read as
/// [`run::bend`] reads it at that size.
fn kink_between(
    body: &Brep,
    picked: &[Picked],
    (i, j): (usize, usize),
    v: VertexId,
    size: Option<f64>,
) -> Option<(bool, EdgeId)> {
    let (a, b) = (&picked[i], &picked[j]);
    let wall =
        |pk: &Picked, other: &Picked| pk.faces.into_iter().find(|f| !other.faces.contains(f));
    let (wa, wb) = (wall(a, b)?, wall(b, a)?);
    body.coedge_ids()
        .filter(|&c| {
            let faces = [Some(body.coedge_face(c)), run::across(body, c)];
            body.coedge_start(c) == v
                && (faces == [Some(wa), Some(wb)] || faces == [Some(wb), Some(wa)])
        })
        .find_map(|c| run::bend(body, c, size).map(|convex| (convex, body.coedge(c).edge)))
}

/// An end that runs on through the one other face at `v` into the air past it and stops square to
/// its edge, clear of that face: the piece crosses the face rather than lying on it.
fn through(body: &Brep, pk: &Picked, o: &Outline, v: VertexId) -> Result<End> {
    let End::Trim(wall) = free_end(body, pk, o, v)? else {
        return Ok(End::Exact);
    };
    let at = body.vertex(v).point;
    let onward = -leaving(body, pk.edge, v)
        .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
    let past = overrun(o, &wall, at, onward)?;
    Ok(End::Trim(Clip::Plane {
        origin: at + onward * past,
        keep: -onward,
    }))
}

/// Whether convex blends `i` and `j`, sharing one face at a vertex of exactly three faces, each run
/// on past `v` through the other's wall into air, so neither can cut material the other keeps.
fn leaves_into_air(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    (i, j): (usize, usize),
    v: VertexId,
) -> bool {
    if !(sections[i].convex && sections[j].convex) || faces_at(body, v).len() != 3 {
        return false;
    }
    let (a, b) = (&picked[i], &picked[j]);
    let shared = a.faces.iter().filter(|f| b.faces.contains(f)).count();
    let wall =
        |pk: &Picked, other: &Picked| pk.faces.into_iter().find(|f| !other.faces.contains(f));
    let (Some(wa), Some(wb)) = (wall(a, b), wall(b, a)) else {
        return false;
    };
    let at = body.vertex(v).point;
    let onward = |pk: &Picked| leaving(body, pk.edge, v).map(|d| -d);
    let (Some(da), Some(db)) = (onward(a), onward(b)) else {
        return false;
    };
    shared == 1
        && da.dot(outward(body, wb, at)) > tol::TANGENT
        && db.dot(outward(body, wa, at)) > tol::TANGENT
}

/// Whether convex blends `i` and `j`, sharing one face at a vertex of exactly three faces, meet
/// over a convex edge between their walls, so that each, run on past `v`, would leave the solid
/// through the other's wall: the corner a convex chain makes where it kinks toward its material.
///
/// The bend is read at the blends' `size`: two pieces that do not continue as one round, their
/// end sections apart by more than the tolerance, meet at a corner however slight their walls'
/// kink. Gives the edge between the walls.
fn kinked_into_air(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    (i, j): (usize, usize),
    v: VertexId,
    size: f64,
) -> Option<EdgeId> {
    let one_shared = picked[i]
        .faces
        .iter()
        .filter(|f| picked[j].faces.contains(f))
        .count()
        == 1;
    if !(sections[i].convex && sections[j].convex && faces_at(body, v).len() == 3 && one_shared) {
        return None;
    }
    match kink_between(body, picked, (i, j), v, Some(size)) {
        Some((true, upright)) => Some(upright),
        _ => None,
    }
}

/// Whether each of pieces `i` and `j` runs on past `v` into the other's wall at less than the
/// glancing angle: the kink between their walls turns by less than that.
fn glancing(body: &Brep, picked: &[Picked], (i, j): (usize, usize), v: VertexId) -> bool {
    let at = body.vertex(v).point;
    let wall =
        |pk: &Picked, other: &Picked| pk.faces.into_iter().find(|f| !other.faces.contains(f));
    [(i, j), (j, i)].iter().all(|&(a, b)| {
        let (Some(onward), Some(w)) = (
            leaving(body, picked[a].edge, v),
            wall(&picked[b], &picked[a]),
        ) else {
            return false;
        };
        onward.dot(outward(body, w, at)).abs() < GLANCING
    })
}

/// The end of `pk` at its edge's end `v`: the plane through `v` square to the edge there, keeping
/// the side the edge runs to. A piece's section lies in that plane, so the piece ends on it exactly.
fn own_end(body: &Brep, pk: &Picked, v: VertexId) -> Result<Clip> {
    let keep = leaving(body, pk.edge, v)
        .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
    Ok(Clip::Plane {
        origin: body.vertex(v).point,
        keep,
    })
}

/// How far a piece must run past its end for its whole section to clear `clip`, with as much again
/// to spare.
fn overrun(o: &Outline, clip: &Clip, at: Point3, along: Vec3) -> Result<f64> {
    let n = match *clip {
        Clip::Plane { keep, .. } => keep,
        Clip::About {
            origin,
            axis,
            slope,
            ..
        } => {
            let rel = at - origin;
            let radial = (rel - axis * rel.dot(axis))
                .unit()
                .ok_or_else(|| Error::Unsupported("a blend ending on an axis".into()))?;
            (radial - axis * slope).unit_or_zero()
        }
    };
    let c = n.dot(along).abs();
    if c < GLANCING {
        return Err(Error::Unsupported(
            "a blend whose edge meets the face it ends on at a glancing angle".into(),
        ));
    }
    Ok(o.radius * ((1.0 - c * c).max(0.0).sqrt() / c + 1.0))
}

/// The cosine below which an edge meets the face it ends on too nearly along it for the face's
/// tangent plane to say how far the piece must run on.
const GLANCING: f64 = 0.05;

/// A straight piece's run past end `k` onto a cylinder or cone, solved against the surface
/// itself, not its tangent plane at the vertex: where it meets the surface at a glancing angle the
/// plane would send the piece on without bound, and where the surface bows away from the piece's
/// side the plane sends it on past where the surface comes back, the run then cutting material
/// beyond the face's far end. The run is the middle of the first stretch past the end over which
/// every point of the end section lies on the side `clip` takes away, and with it how far back
/// along the piece the surface reaches where it comes nearest the end, past which the piece is
/// kept. Where no such stretch exists but the end section already lies on that side or on the
/// surface at the vertex, as where the edge runs on tangentially into a rounded edge and the
/// surface touches the section along one of its faces, the run is nil: the piece stops at the
/// vertex and the surface, carried on past its face, cuts it back. None where the end is not of
/// that kind, or neither holds.
fn surface_run(s: &Section, o: &Outline, clip: &Clip, k: usize) -> Option<(f64, f64)> {
    let Path::Prism { frame, .. } = s.path else {
        return None;
    };
    let Clip::About {
        origin,
        axis,
        r0,
        slope,
        inside,
    } = *clip
    else {
        return None;
    };
    let onward = if k == 1 { frame.z } else { -frame.z };
    let cap = cap_points(o);
    let quadratics: Vec<[f64; 4]> = cap
        .iter()
        .map(|&q| off_round(s.path.place(q, k == 1) - origin, onward, axis, r0, slope))
        .collect();
    let gone = |t: f64| {
        quadratics.iter().all(|&[a, b, c, _]| {
            let f = a * t * t + 2.0 * b * t + c;
            if inside { f > 0.0 } else { f < 0.0 }
        })
    };
    // The surface already takes the end section in at the vertex, every point of it on the side
    // the clip takes away or on the surface itself, where the surface touches one of the piece's
    // faces along its line through the vertex. The piece stops there and the surface trims it
    // back.
    let at_end = quadratics.iter().all(
        |&[_, _, c, slack]| {
            if inside { c > -slack } else { c < slack }
        },
    );
    let crossings: Vec<Vec<f64>> = quadratics
        .iter()
        .map(|&[a, b, c, _]| {
            let disc = b * b - a * c;
            if a.abs() <= f64::EPSILON || disc < 0.0 {
                return Vec::new();
            }
            let sq = disc.sqrt();
            vec![(-b - sq) / a, (-b + sq) / a]
        })
        .collect();
    // How far back a point's line meets the surface nearest the end: past that crossing it lies
    // on the side kept. A further crossing is the surface's far side, the far wall of a cylinder
    // the piece runs within, and bounds nothing this end takes off.
    // A line steeper than the cone meets both nappes. Count a crossing at the vertex
    // to tolerance, or rounding it just past zero can select the nappe beyond the apex.
    let zero = if quadratics.first()?[0] < 0.0 {
        tol::LINEAR
    } else {
        0.0
    };
    // A point on the surface at the end, or one the surface keeps there and first takes ahead,
    // is taken nowhere behind short of the far side: the corner and flank of a section that
    // ends on the rim of its own body's cone. Rounding may put the corner's crossing just ahead.
    let far_side_behind = |q: &[f64; 4], ts: &[f64]| {
        let &[_, _, c, slack] = q;
        let kept = if inside { c < -slack } else { c > slack };
        c.abs() <= slack || (kept && ts.iter().any(|&t| t > zero))
    };
    let back = quadratics
        .iter()
        .zip(&crossings)
        .filter(|(q, ts)| !far_side_behind(q, ts))
        .filter_map(|(_, ts)| ts.iter().copied().filter(|&t| t <= zero).reduce(f64::max))
        .fold(0.0f64, |m, t| m.max(-t));
    let mut roots: Vec<f64> = crossings.into_iter().flatten().collect();
    roots.retain(|&t| t > 0.0);
    roots.push(0.0);
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|a, b| (*a - *b).abs() <= tol::LINEAR);
    for w in roots.windows(2) {
        let mid = 0.5 * (w[0] + w[1]);
        if w[1] - w[0] > tol::LINEAR && gone(mid) {
            return Some((mid, back));
        }
    }
    let last = *roots.last()?;
    if gone(last + o.radius) {
        return Some((last + o.radius, back));
    }
    at_end.then_some((0.0, back))
}

/// How far the points `p + along·t`, `p` from a point of the axis, lie off the cylinder or cone about
/// it: `A`, `B` and `C` of `A·t² + 2B·t + C`, negative inside, and how far off zero that may be for
/// a point the tolerance puts on the surface.
fn off_round(p: Vec3, along: Vec3, axis: Vec3, r0: f64, slope: f64) -> [f64; 4] {
    let (h0, ah) = (p.dot(axis), along.dot(axis));
    let (rho, arho) = (p - axis * h0, along - axis * ah);
    let r = r0 + slope * h0;
    [
        arho.dot(arho) - slope * slope * ah * ah,
        rho.dot(arho) - slope * ah * r,
        rho.dot(rho) - r * r,
        2.0 * r.abs() * tol::LINEAR,
    ]
}

/// Points round the outline of a piece's section: each segment's start, and along each arc.
fn cap_points(o: &Outline) -> Vec<Vec2> {
    const ARC_SAMPLES: usize = 16;
    let mut cap: Vec<Vec2> = Vec::new();
    for sg in o.profile.loops.iter().flat_map(|l| &l.segments) {
        match sg.segment {
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } => cap.extend((0..ARC_SAMPLES).map(|i| {
                let a = start + sweep * i as f64 / ARC_SAMPLES as f64;
                center + Vec2::new(a.cos(), a.sin()) * radius
            })),
            _ => cap.push(sg.segment.start()),
        }
    }
    cap
}

/// A ring's run past end `k` onto a plane its edge runs along there, as where a rounded edge
/// leaves the wall it ends on along its tangent: the plane's normal lies square to the edge, so
/// its tangent plane gives no run, and the ring turned on only comes back towards the plane.
/// Where the whole end section already lies on the side the plane takes away, or on the plane, at
/// the vertex, the piece stops there and the plane, carried on past its face, cuts it back. The
/// run is nil, and with it how far from the vertex the plane takes material: the farthest any
/// point of the end section, turned back along the ring, gets before it comes out on the side the
/// plane keeps. None where the end is not of that kind.
fn ring_stop(s: &Section, o: &Outline, clip: &Clip, k: usize) -> Option<(f64, f64)> {
    let Path::Ring {
        circle,
        t0,
        span,
        full: false,
    } = s.path
    else {
        return None;
    };
    let Clip::Plane { origin, keep } = *clip else {
        return None;
    };
    let end = if k == 1 { t0 + span } else { t0 };
    if circle.z.cross(circle.radial(end)).dot(keep).abs() >= GLANCING {
        return None;
    }
    let off = |p: Point3| (p - origin).dot(keep);
    let cap = cap_points(o);
    if cap
        .iter()
        .any(|&q| off(s.path.place(q, k == 1)) > tol::LINEAR)
    {
        return None;
    }
    const STEPS: usize = 64;
    let at = s.path.place(s.p, k == 1);
    let back = if k == 1 { -span } else { span };
    let mut most: f64 = 0.0;
    for q in cap {
        let out = (1..=STEPS).find_map(|i| {
            let a = end + back * i as f64 / STEPS as f64;
            let p = circle.origin + circle.radial(a) * q.x + circle.z * q.y;
            (off(p) >= 0.0).then(|| p.dist(at))
        })?;
        most = most.max(out);
    }
    Some((0.0, most))
}

/// Where end `k` of a piece lies on its edge, how far past it the piece's material reaches, and
/// how far back along the piece its trim may take material.
fn end_reach(s: &Section, o: &Outline, end: End, k: usize) -> Result<(Point3, f64, f64)> {
    let at = s.path.place(s.p, k == 1);
    let along = match s.path {
        Path::Prism { frame, .. } => frame.z,
        Path::Ring {
            circle, t0, span, ..
        } => {
            let a = if k == 1 { t0 + span } else { t0 };
            circle.z.cross(circle.radial(a))
        }
    };
    let (ext, back) = match end {
        End::Exact => (0.0, 0.0),
        End::Short(d) => (-d, 0.0),
        End::Spline { run, .. } => (run, run),
        End::Trim(clip) => {
            match surface_run(s, o, &clip, k).or_else(|| ring_stop(s, o, &clip, k)) {
                Some(run) => run,
                None => {
                    let ext = overrun(o, &clip, at, along)?;
                    ring_run(s, o, &clip, k, ext).unwrap_or((ext, ext))
                }
            }
        }
    };
    Ok((at, ext, back))
}

/// A ring's run past end `k` onto a cylinder or cone about another axis, as where a rim ends at a
/// cross hole: the tangent plane's run `ext` can leave the end section partly on the side `clip`
/// keeps, past the hole's far wall or short of its near one. The run is then the turn
/// [`ring_clear`] finds, measured at the section's point nearest the axis as [`piece`] turns it;
/// and with it how far from the vertex the trim may take material, `ext` or as far as the end
/// section reaches there. None where it finds none.
fn ring_run(s: &Section, o: &Outline, clip: &Clip, k: usize, ext: f64) -> Option<(f64, f64)> {
    let turn = ring_clear(s, o, clip, k, ext)??;
    let cap = cap_points(o);
    let vertex = s.path.place(s.p, k == 1);
    let reach = cap
        .iter()
        .map(|&q| ring_point(s, k, turn, q).dist(vertex))
        .fold(ext, f64::max);
    Some((turn * nearest_axis(&o.profile.loops[0].segments), reach))
}

/// The run past end `k` of a convex ring that ends on a plane parallel to its axis, as a rim
/// blend deeper than a short bevel at its vertex: its contact there runs on past one straight edge
/// to one wall, in `beyond`, a plane parallel to the axis, and the section wholly clears that wall
/// sooner than the end plane, or never clears the end plane at all, so the wall ends it instead.
/// Measured at the edge as [`piece`] turns it, as far as the section needs to clear the wall. None
/// where the end is not of that kind; where the end plane comes nearest the axis on the side the
/// wall keeps, so that circles about the axis would meet the end face twice; or where the wall's
/// edge on a face of `pk` ends within the circle of the section's point nearest the axis, so that
/// other faces end the strip too.
fn ring_past_short_edge(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    o: &Outline,
    end: End,
    k: usize,
    beyond: &run::Beyond,
) -> Option<f64> {
    let (
        Path::Ring {
            circle,
            t0,
            span,
            full: false,
        },
        End::Trim(clip @ Clip::Plane { origin, keep }),
        [edge],
        [
            wall @ Clip::Plane {
                origin: at,
                keep: across,
            },
        ],
    ) = (s.path, end, &beyond.dropped[..], &beyond.extra[..])
    else {
        return None;
    };
    let along_axis = |n: Vec3| n.dot(circle.z).abs() <= tol::ANGULAR;
    let nearest = circle.origin + keep * (origin - circle.origin).dot(keep);
    if !s.convex
        || !along_axis(keep)
        || !along_axis(*across)
        || !matches!(body.edge(*edge).curve, Some(Curve::Line(_)))
        || (nearest - *at).dot(*across) >= -tol::LINEAR
    {
        return None;
    }
    let inner = nearest_axis(&o.profile.loops[0].segments);
    let on_wall = |f: FaceId| {
        matches!(&body.face(f).surface, Surface::Plane(p)
            if parallel(p.frame.z, *across) && (p.frame.origin - *at).dot(*across).abs() <= tol::LINEAR)
    };
    let outside = |v: VertexId| {
        (body.vertex(v).point - circle.origin)
            .cross(circle.z)
            .norm()
            > inner
    };
    let sides: Vec<CoedgeId> = pk
        .faces
        .iter()
        .flat_map(|&f| &body.face(f).loops)
        .flat_map(|&l| body.lp(l).coedges.iter().copied())
        .filter(|&c| {
            let uses = body.edge_uses(body.coedge(c).edge);
            uses.iter().any(|&x| on_wall(body.coedge_face(x)))
        })
        .collect();
    let across_strip = |&c: &CoedgeId| outside(body.coedge_start(c)) && outside(body.coedge_end(c));
    if sides.is_empty() || !sides.iter().all(across_strip) {
        return None;
    }
    let turn = |c: &Clip| ring_turn(&circle, (t0, span), k, &o.profile, c, 0.0);
    let [need, on, _] = turn(wall)?;
    let end_need = turn(&clip).map_or(f64::INFINITY, |[need, ..]| need);
    (need < end_need).then_some(on * s.p.x)
}

/// The run past end `k`, at `v`, of a concave ring along a plane floor that ends on a plane
/// parallel to its axis that its section never clears, as a pocket's floor fill past a short
/// bevel: the walls past the bevel end it instead. Each circle about the axis through the section
/// leaves the floor where it first meets the floor's edge on from `v`, up to where the section's
/// nearest circle meets that edge, so the ring turns on just past the farthest of those points,
/// and what it takes past them is cut away again: the frame, outline and height of the prism over
/// the floor past that stretch of its edge, within the turn. Measured at the edge as [`piece`]
/// turns it. None unless that stretch is straight, between plane walls parallel to the axis that
/// stand on the floor to above the section, and comes nearer the axis all the way, so that each
/// circle meets it once, without turning back behind `v`, but where it turns away into a notch
/// and back out within the arc's circle: circles farther out than the notch's mouth have met the
/// edge short of it, so the prism also takes in the notch beyond the circle through its mouth, and
/// the nearer ones run on into the notch. None where the edge leads out past the arc's circle, as
/// into a keyway the fill would dam; and None where another edge of the floor lies outside the
/// nearest circle short of the farthest point, as at a boss in the fill's way.
/// Past that point the prism takes all the ring turns on, so an edge there, as of a keyway just
/// past where the nearest circle meets the flat, is in no fill's way.
fn fill_past_short_edge(
    body: &Brep,
    pk: &Picked,
    s: &Section,
    o: &Outline,
    end: End,
    k: usize,
    v: VertexId,
) -> Option<(f64, (Frame, Profile, f64))> {
    let (
        Path::Ring {
            circle,
            t0,
            span,
            full: false,
        },
        End::Trim(clip @ Clip::Plane { .. }),
    ) = (s.path, end)
    else {
        return None;
    };
    if s.convex || ring_turn(&circle, (t0, span), k, &o.profile, &clip, 0.0).is_some() {
        return None;
    }
    let floor = (0..2).find(|&j| {
        matches!(&body.face(pk.faces[j]).surface, Surface::Plane(p) if parallel(p.frame.z, circle.z))
    })?;
    let segments = &o.profile.loops[0].segments;
    let inner = nearest_axis(segments);
    // How far the section stands off the floor, and which way along the axis.
    let off = segments
        .iter()
        .map(|sg| sg.segment.start().y - s.p.y)
        .max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
    let (top, up) = (off.abs(), off.signum());
    // How far the section stands off the floor at `x` from the axis.
    let rise = |x: f64| {
        const STEPS: usize = 64;
        let mut most = 0.0_f64;
        for sg in segments {
            let past = |t: f64| sg.segment.at(t).x - x;
            for i in 0..STEPS {
                let (mut lo, mut hi) = (i as f64 / STEPS as f64, (i + 1) as f64 / STEPS as f64);
                if past(lo) * past(hi) > 0.0 {
                    continue;
                }
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if past(lo) * past(mid) <= 0.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                most = most.max((sg.segment.at(lo).y - s.p.y).abs());
            }
        }
        most
    };
    let height = |w: VertexId| ((body.vertex(w).point - circle.origin).dot(circle.z) - s.p.y) * up;
    let flat = |p: Point3| {
        let d = p - circle.origin;
        Vec2::new(d.dot(circle.x), d.dot(circle.y))
    };
    // Whether the face across `c` is a plane wall that stands on the floor along it to above the
    // section: each of its edges straight, and on the floor, above the section, or up the axis.
    let upright = |c: CoedgeId| {
        let Some(f) = run::across(body, c) else {
            return false;
        };
        let Surface::Plane(p) = &body.face(f).surface else {
            return false;
        };
        let stands = |x: &CoedgeId| {
            let edge = body.edge(body.coedge(*x).edge);
            let Some(Curve::Line(line)) = &edge.curve else {
                return false;
            };
            let [a, b] = [edge.start, edge.end].map(height);
            a >= -tol::LINEAR
                && b >= -tol::LINEAR
                && (parallel(line.dir, circle.z)
                    || a.max(b) <= tol::LINEAR
                    || a.min(b) >= top - tol::LINEAR)
        };
        p.frame.z.dot(circle.z).abs() <= tol::ANGULAR
            && body
                .face(f)
                .loops
                .iter()
                .all(|&l| body.lp(l).coedges.iter().all(stands))
    };
    let way = if k == 0 { -1.0 } else { 1.0 };
    let c0 = pk.coedges[floor];
    let lp = body.lp(body.coedge(c0).lp);
    let n = lp.coedges.len();
    let at = lp.coedges.iter().position(|&c| c == c0)?;
    let forward = body.coedge_end(c0) == v;
    let start = flat(body.vertex(v).point);
    let mut path = vec![start];
    let (mut turn, mut farthest) = (0.0, 0.0_f64);
    let mut walked = Vec::new();
    let mut rest = None;
    let mut back = None;
    let mut a = start;
    // The circle through the mouth of the notch the walk is in.
    let mut notch = None;
    // Where the outline runs round the axis from one point to the next.
    let mut arcs = Vec::new();
    for step in 1..n {
        let c = lp.coedges[if forward {
            (at + step) % n
        } else {
            (at + n - step) % n
        }];
        if !matches!(body.edge(body.coedge(c).edge).curve, Some(Curve::Line(_))) || !upright(c) {
            return None;
        }
        walked.push(c);
        let w = if forward {
            body.coedge_end(c)
        } else {
            body.coedge_start(c)
        };
        let b = flat(body.vertex(w).point);
        let length = a.dist(b);
        if length <= tol::LINEAR {
            return None;
        }
        // Where the nearest circle, from outside it, first meets the edge.
        let u = (b - a) / length;
        let gap = inner * inner - a.cross(u).powi(2);
        let meets = (gap >= 0.0)
            .then(|| -a.dot(u) - gap.sqrt())
            .filter(|t| (0.0..=length).contains(t));
        let e = meets.map_or(b, |t| a + u * t);
        let away = (e - a).dot(e) > tol::LINEAR * length;
        if away {
            if a.dot(u) < -tol::LINEAR || b.norm() > s.p.x {
                return None;
            }
            notch.get_or_insert(a.norm());
        }
        turn += way * a.cross(e).atan2(a.dot(e));
        if turn < -tol::ANGULAR {
            return None;
        }
        farthest = farthest.max(turn);
        if let Some(r) = notch {
            if away || e.norm() > r {
                a = b;
                continue;
            }
            // Where the edge comes back out of the notch to the circle through its mouth.
            let p = a + u * (-a.dot(u) - (r * r - a.cross(u).powi(2)).max(0.0).sqrt());
            // The way round the mouth's circle, and the step the section leaves on it, must
            // stand clear of the tolerance.
            let mouth = path[path.len() - 1];
            let round = r * way * mouth.cross(p).atan2(mouth.dot(p));
            if round <= tol::LINEAR || rise(r) <= tol::LINEAR {
                return None;
            }
            arcs.push(path.len() - 1);
            path.push(p);
            notch = None;
            // An edge that leaves the notch on the circle through its mouth goes on from there;
            // one the nearest circle meets within the tolerance of that leaves no step between.
            if p.dist(e) <= tol::LINEAR {
                if meets.is_some() {
                    return None;
                }
                a = b;
                continue;
            }
        }
        path.push(e);
        if let Some(t) = meets {
            // The turn on round the nearest circle from where it meets the edge to where it comes
            // back in across it, past a half turn once the edge reaches past the axis.
            if t + 2.0 * gap.sqrt() <= length {
                back = Some(turn + 2.0 * gap.sqrt().atan2(way * a.cross(u)));
            }
            rest = Some((c, b));
            break;
        }
        a = b;
    }
    let (last, b) = rest?;
    let m = path[path.len() - 1];
    // The nearest circle may come back in across the same edge, where a fill past the far end
    // meets that edge, and the ring stops well short of there.
    let stop = farthest + back.map_or(1e-2, |t| (0.25 * (t - farthest)).min(1e-2));
    if stop - farthest <= tol::ANGULAR || stop >= PI {
        return None;
    }
    let turned = |t: f64, r: f64| {
        let (sin, cos) = (way * t).sin_cos();
        Vec2::new(start.x * cos - start.y * sin, start.x * sin + start.y * cos) * (r / start.norm())
    };
    // Too short a turn past the edge leaves no room for the prism's side across it.
    if (m * 0.5).dist(turned(stop, 0.5 * inner)) <= tol::LINEAR {
        return None;
    }
    let close = turned(farthest, 1.0);
    // Whether the floor's edge from `p` to `q` reaches outside the nearest circle short of the
    // farthest point.
    let within = |mut p: Vec2, mut q: Vec2| {
        for side in [start.perp() * way, close.perp() * -way] {
            let (fp, fq) = (side.dot(p), side.dot(q));
            if fp < 0.0 && fq < 0.0 {
                return false;
            }
            if fp < 0.0 {
                p = p.lerp(q, fp / (fp - fq));
            } else if fq < 0.0 {
                q = q.lerp(p, fq / (fq - fp));
            }
        }
        p.norm().max(q.norm()) > inner + tol::LINEAR
    };
    for &l in &body.face(pk.faces[floor]).loops {
        for &c in &body.lp(l).coedges {
            if c == c0 || (c != last && walked.contains(&c)) {
                continue;
            }
            let edge = body.edge(body.coedge(c).edge);
            if !matches!(edge.curve, Some(Curve::Line(_))) {
                return None;
            }
            let (p, q) = if c == last {
                (m, b)
            } else {
                (
                    flat(body.vertex(edge.start).point),
                    flat(body.vertex(edge.end).point),
                )
            };
            if within(p, q) {
                return None;
            }
        }
    }
    // Past the walked edge within the turn, inside the nearest circle back from where it meets
    // the edge, and out beyond the section.
    let far = 2.0 * (s.p.x + top) / (0.25 * stop).cos();
    path.extend([
        m * 0.5,
        turned(stop, 0.5 * inner),
        turned(stop, far),
        turned(0.5 * stop, far),
        turned(0.0, far),
    ]);
    let area: f64 = (0..path.len())
        .map(|i| path[i].cross(path[(i + 1) % path.len()]))
        .sum();
    if area < 0.0 {
        path.reverse();
        for i in &mut arcs {
            *i = path.len() - 2 - *i;
        }
    }
    let frame = circle.translated(circle.z * (s.p.y - 2.0 * top));
    let sides = (0..path.len())
        .map(|i| {
            let (p, q) = (path[i], path[(i + 1) % path.len()]);
            if arcs.contains(&i) {
                arc(Vec2::ZERO, p.norm(), p, q, "behind")
            } else {
                line(p, q, "behind")
            }
        })
        .collect();
    let behind = Profile::outline(sides);
    Some((stop * s.p.x, (frame, behind, 4.0 * top)))
}

/// Where the section point `q` of a ring lies turned on `turn` past its end `k`.
fn ring_point(s: &Section, k: usize, turn: f64, q: Vec2) -> Point3 {
    let Path::Ring {
        circle, t0, span, ..
    } = s.path
    else {
        return s.path.place(q, k == 1);
    };
    let a = if k == 1 { t0 + span + turn } else { t0 - turn };
    circle.origin + circle.radial(a) * q.x + circle.z * q.y
}

/// For a ring that ends on a cylinder or cone about another axis, where the run `ext` its tangent
/// plane gives leaves part of the end section on the side `clip` keeps: the turn past end `k` in
/// the middle of the first stretch over which the whole section lies on the side `clip` takes
/// away, looked for over the turn for which the edge itself runs on through the surface; within
/// it, None where the section never does. None where the end is not of that kind, `ext` clears
/// it, or the edge does not run on through the surface over a turn the samples can tell.
fn ring_clear(s: &Section, o: &Outline, clip: &Clip, k: usize, ext: f64) -> Option<Option<f64>> {
    const STEPS: usize = 64;
    const EDGE_STEPS: usize = 1024;
    let Path::Ring {
        circle,
        span,
        full: false,
        ..
    } = s.path
    else {
        return None;
    };
    let Clip::About { axis, .. } = *clip else {
        return None;
    };
    let inner = nearest_axis(&o.profile.loops[0].segments);
    if parallel(circle.z, axis) || inner <= tol::LINEAR {
        return None;
    }
    let cap = cap_points(o);
    let gone = |turn: f64| {
        cap.iter()
            .all(|&q| clip_takes(clip, ring_point(s, k, turn, q)))
    };
    if gone(ext / inner) {
        return None;
    }
    let rest = (TAU - span).min(PI);
    let out = (1..=EDGE_STEPS).position(|i| {
        !clip_takes(
            clip,
            ring_point(s, k, rest * i as f64 / EDGE_STEPS as f64, s.p),
        )
    })?;
    if out == 0 {
        return None;
    }
    let through = rest * (out + 1) as f64 / EDGE_STEPS as f64;
    let turns: Vec<f64> = (1..STEPS)
        .map(|i| through * i as f64 / STEPS as f64)
        .collect();
    let Some(first) = turns.iter().position(|&t| gone(t)) else {
        return Some(None);
    };
    let stretch = turns[first..].iter().take_while(|&&t| gone(t)).count();
    Some(Some(turns[first + stretch / 2]))
}

/// The plane, a point of it and its normal, of the end face that end `k` of a ring leaves where
/// [`ring_clear`] finds its section never clears the cylinder or cone about another axis it ends
/// on, as a blend deeper than a cross hole: the piece runs on as far as the tangent plane says and
/// ends square there, where no trim takes that face away.
fn run_end_face(s: &Section, o: &Outline, end: End, k: usize) -> Option<(Point3, Vec3)> {
    let (
        Path::Ring {
            circle, t0, span, ..
        },
        End::Trim(clip @ Clip::About { .. }),
    ) = (s.path, end)
    else {
        return None;
    };
    let a = if k == 1 { t0 + span } else { t0 };
    let at = s.path.place(s.p, k == 1);
    let ext = overrun(o, &clip, at, circle.z.cross(circle.radial(a))).ok()?;
    if ring_clear(s, o, &clip, k, ext) != Some(None) {
        return None;
    }
    let turn = ext / nearest_axis(&o.profile.loops[0].segments);
    let a = if k == 1 { a + turn } else { a - turn };
    Some((circle.origin, circle.z.cross(circle.radial(a))))
}

/// Whether `out` has a face on one of the planes `faces` that `body` has none on: the end face of
/// a run ([`run_end_face`]) that no other piece took away.
fn left_on(body: &Brep, out: &Brep, faces: &[(Point3, Vec3)]) -> bool {
    let on = |b: &Brep, (o, n): (Point3, Vec3)| {
        b.face_ids().any(|f| {
            matches!(&b.face(f).surface, Surface::Plane(p)
                if parallel(p.frame.z, n) && (p.frame.origin - o).dot(n).abs() <= tol::LINEAR)
        })
    };
    faces.iter().any(|&f| on(out, f) && !on(body, f))
}

/// The planes that alone end a concave piece whose strip runs on past a short edge into the body
/// under the face it rises off ([`run::Beyond::overhung`]): the body takes in what lies past
/// each only where it reaches it.
fn overhung_ends(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    ends: &[[End; 2]],
    beyonds: &[[std::result::Result<run::Beyond, String>; 2]],
) -> Vec<(Point3, Vec3)> {
    let mut out = Vec::new();
    for (i, pk) in picked.iter().enumerate() {
        for k in 0..2 {
            if sections[i].convex || !beyonds[i][k].as_ref().is_ok_and(|b| b.overhung && !b.sunk) {
                continue;
            }
            let edge = body.edge(pk.edge);
            let v = if k == 0 { edge.start } else { edge.end };
            match ends[i][k] {
                End::Trim(Clip::Plane { origin, keep }) => out.push((origin, keep)),
                End::Exact => {
                    out.extend(leaving(body, pk.edge, v).map(|d| (body.vertex(v).point, d)))
                }
                _ => {}
            }
        }
    }
    out
}

/// Whether `out` has a face with no name on one of the planes `faces` that `body` has none on: a
/// piece's trim on that plane, left bare where the body does not reach it.
fn bared(body: &Brep, out: &Brep, faces: &[(Point3, Vec3)]) -> bool {
    let on = |b: &Brep, (o, n): (Point3, Vec3)| {
        b.face_ids().any(|f| {
            b.face(f).names.is_empty()
                && matches!(&b.face(f).surface, Surface::Plane(p)
                    if parallel(p.frame.z, n) && (p.frame.origin - o).dot(n).abs() <= tol::LINEAR)
        })
    };
    faces.iter().any(|&f| on(out, f) && !on(body, f))
}

/// How each piece ends, as the sewing reads it.
struct Ends<'a> {
    sections: &'a [Section],
    outlines: &'a [Outline],
    ends: &'a [[End; 2]],
    beyonds: &'a [[std::result::Result<run::Beyond, String>; 2]],
    /// The piece ends, two at a time, that cross at a crease.
    creases: &'a [[(usize, usize); 2]],
}

/// Each piece's tool to sew, and what each of its ends takes off past its edge.
type Sewing = (Vec<Option<Brep>>, Vec<[run::Beyond; 2]>);

/// The tools to sew, with what each end takes off past its edge; or why they cannot be sewn. A
/// piece with no tool ([`vanishes`]) stays without one. A piece whose end runs past a short edge
/// is trimmed further by the faces past it. Pieces that
/// cross at a crease end on each other's wall instead of running on through it, and are joined
/// into one tool, so the curve where their blend surfaces cross is an edge of it; each keeps its
/// own blend and side faces by their marks.
fn sewing_tools(
    body: &Brep,
    picked: &[Picked],
    tools: &[Option<Brep>],
    e: &Ends,
    feature: &str,
) -> std::result::Result<Sewing, String> {
    let mut ends = e.ends.to_vec();
    let mut group: Vec<usize> = (0..tools.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for &[(i, ei), (j, ej)] in e.creases {
        for (k, end) in [(i, ei), (j, ej)] {
            let edge = body.edge(picked[k].edge);
            let v = if end == 0 { edge.start } else { edge.end };
            ends[k][end] =
                free_end(body, &picked[k], &e.outlines[k], v).map_err(|x| x.to_string())?;
        }
        let (ri, rj) = (root(&mut group, i), root(&mut group, j));
        group[ri.max(rj)] = ri.min(rj);
    }
    let mut out = Vec::with_capacity(tools.len());
    let mut taken = Vec::with_capacity(tools.len());
    for (i, tool) in tools.iter().enumerate() {
        let [b0, b1] = &e.beyonds[i];
        let b = [b0.clone()?, b1.clone()?];
        let Some(tool) = tool else {
            out.push(None);
            taken.push(b);
            continue;
        };
        if !e.sections[i].convex && b.iter().any(|bk| !bk.gone.is_empty()) {
            return Err("a concave blend that runs on past a short edge".into());
        }
        if b.iter().any(|bk| bk.overhung) {
            return Err("a blend that runs on past a short edge under an overhang".into());
        }
        let tool = if ends[i] == e.ends[i] {
            tool.clone()
        } else {
            let (s, o) = (&e.sections[i], &e.outlines[i]);
            trimmed(body, s, o, ends[i], &e.beyonds[i], feature).map_err(|x| x.to_string())?
        };
        out.push(Some(sew::marked(tool, i)));
        taken.push(b);
    }
    for i in 0..out.len() {
        let r = root(&mut group, i);
        if r == i {
            continue;
        }
        let (Some(a), Some(b)) = (&out[r], &out[i]) else {
            return Err("a crease at a piece its corners take whole".into());
        };
        let joined =
            boolean::union(a, b).map_err(|x| format!("joining the tools of a crease: {x}"))?;
        out[r] = Some(joined);
    }
    for i in 0..out.len() {
        let r = root(&mut group, i);
        if r != i {
            out[i] = out[r].clone();
        }
    }
    Ok((out, taken))
}

/// A piece trimmed by the faces past any short edge its contact runs beyond, at either end.
fn trimmed(
    body: &Brep,
    s: &Section,
    o: &Outline,
    ends: [End; 2],
    beyond: &[std::result::Result<run::Beyond, String>; 2],
    feature: &str,
) -> Result<Brep> {
    let runs = [0, 1].map(|k| beyond[k].as_ref().map_or(0.0, |b| b.run));
    let mut tool = piece(s, o, ends, runs, feature)?;
    for (k, bk) in beyond.iter().enumerate() {
        // The width check left the edges past this end to it, so an end that cannot be followed
        // there is refused, not left untrimmed.
        let bk = bk.as_ref().map_err(|why| match why.as_str() {
            run::WHOLE_FACE => Error::InvalidInput(why.clone()),
            _ => Error::Unsupported(why.clone()),
        })?;
        if let End::Spline { face, sign, run } = ends[k] {
            let at = s.path.place(s.p, k == 1);
            let mark = format!("{feature}_wall_{k}");
            let cut = rolled_mixed::beside_wall(body, face, at, sign, run + o.radius, &mark)?;
            tool = boolean::difference(&tool, &cut)?;
            // A wall that turns back, or runs out before covering the section,
            // can leave the prism's cap or the temporary solid's closing faces.
            let cap = FaceName::new(feature, [FaceName::START, FaceName::END][k]);
            let mut walls = 0;
            for f in tool.face_ids() {
                for name in &tool.face(f).names {
                    if name == &cap || (name.feature == mark && name.face != "wall") {
                        return Err(Error::Unsupported(
                            "a fillet that runs past its spline wall".into(),
                        ));
                    }
                    if name.feature == mark {
                        walls += 1;
                    }
                }
            }
            if walls != 1 || tool.solid_ids().count() != 1 {
                return Err(Error::Unsupported(
                    "a fillet not cut once by its spline wall".into(),
                ));
            }
        }
        if let Some((frame, outline, height)) = &bk.behind {
            let cut = sweep::extrude(outline, frame, *height, &format!("{feature}_behind_{k}"))?;
            tool = boolean::difference(&tool, &cut)?;
            if tool.solid_ids().count() != 1 {
                return Err(Error::Unsupported(
                    "a pocket fill not cut once by the walls past its end".into(),
                ));
            }
        }
        if bk.extra.is_empty() {
            continue;
        }
        let (at, ext, _) = end_reach(s, o, ends[k], k)?;
        let reach = 1.25 * (ext.max(bk.run) + o.radius);
        for clip in &bk.extra {
            tool = clipped(&tool, clip, at, reach, feature)?;
        }
    }
    Ok(tool)
}

/// Whether a contact line of a straight piece passes outside the cylinder or cone that trims end
/// `k`. That surface then ends only part of the strip, and the rest runs on to the tool's own end.
fn passes_beside(s: &Section, o: &Outline, end: End, k: usize) -> bool {
    matches!(end, End::Trim(Clip::About { inside: false, .. })) && misses_round(s, o, end, k)
}

/// Whether a contact line of a straight piece passes wholly outside the cylinder or cone that
/// trims end `k`.
fn misses_round(s: &Section, o: &Outline, end: End, k: usize) -> bool {
    let (
        Path::Prism { frame, .. },
        End::Trim(Clip::About {
            origin,
            axis,
            r0,
            slope,
            ..
        }),
    ) = (s.path, end)
    else {
        return false;
    };
    o.reach.iter().any(|&(dir, width)| {
        let p = s.path.place(s.p + dir * width, k == 1) - origin;
        let [a, b, c, slack] = off_round(p, frame.z, axis, r0, slope);
        a > 0.0 && c - b * b / a > slack
    })
}

/// Whether a straight piece that fills, and ends at end `k` on a cylinder or cone kept inside
/// whose axis lies square to it, is left standing past that surface: its contact misses the
/// surface, as one under a boss's cap misses the cap's rim. The lines along the piece beyond a
/// tangent plane of the surface along it lie on the side the surface takes away all along, but
/// [`piece`] trims them only up to the plane through the axis behind the vertex. Past that plane
/// the far end, and the planes the strip spills onto, may keep them. Where each keeps a line is
/// linear across the section, so the corners of the section's part beyond the tangent plane are
/// the points to ask. A piece that ends on the surface at both ends is trimmed by it all along,
/// and a strip that spills onto the surface itself is left to that spill's trim.
fn fills_past_rim(s: &Section, o: &Outline, ends: [End; 2], k: usize, spills: &[Spill]) -> bool {
    let (
        Path::Prism { frame, length },
        End::Trim(
            clip @ Clip::About {
                origin,
                axis,
                r0,
                slope,
                inside: true,
            },
        ),
    ) = (s.path, ends[k])
    else {
        return false;
    };
    let onward = if k == 1 { frame.z } else { -frame.z };
    let b = (s.path.place(s.p, k == 1) - origin).dot(onward);
    if s.convex
        || ends[1 - k] == ends[k]
        || onward.dot(axis).abs() > tol::ANGULAR
        || b <= 0.0
        || !misses_round(s, o, ends[k], k)
    {
        return false;
    }
    let trims: Vec<Clip> = spills
        .iter()
        .filter_map(|sp| match sp.clip {
            Bound::Clip(c) => Some(c),
            _ => None,
        })
        .collect();
    if trims.contains(&clip) {
        return false;
    }
    let (far, end) = match ends[1 - k] {
        End::Trim(c @ Clip::Plane { .. }) => (Some(c), f64::INFINITY),
        End::Short(d) => (None, length - d),
        _ => (None, length),
    };
    // Whether the far end and the planes the strip spills onto keep part of the line through `p`
    // past the plane through the axis.
    let kept = |p: Point3| {
        let (mut from, mut to) = (b, end);
        for c in trims.iter().chain(&far) {
            if let Clip::Plane { origin, keep } = *c {
                let (at, rate) = ((p - origin).dot(keep), onward.dot(keep));
                if rate > 0.0 {
                    to = to.min(at / rate);
                } else if rate < 0.0 {
                    from = from.max(at / rate);
                } else if at < 0.0 {
                    return false;
                }
            }
        }
        to > from + tol::LINEAR
    };
    let across = axis.cross(onward);
    let beyond = |p: Point3, side: f64| {
        let q = p - origin;
        side * q.dot(across) - (r0 + slope * q.dot(axis))
    };
    let cap: Vec<Point3> = cap_points(o)
        .into_iter()
        .map(|q| s.path.place(q, k == 1))
        .collect();
    cap.iter().zip(cap.iter().cycle().skip(1)).any(|(&p, &q)| {
        [-1.0, 1.0].into_iter().any(|side| {
            let (bp, bq) = (beyond(p, side), beyond(q, side));
            bp >= 0.0 && kept(p) || bp * bq < 0.0 && kept(p + (q - p) * (bp / (bp - bq)))
        })
    })
}

/// Whether an arc runs beside its end wall all the way to the tool's own end.
/// Leave a short arc to its trims where either can reach the opposite vertex.
fn turns_beside(
    s: &Section,
    o: &Outline,
    end: End,
    k: usize,
    sections: &[Section],
) -> Result<bool> {
    let Path::Ring {
        circle, t0, span, ..
    } = s.path
    else {
        return Ok(false);
    };
    let End::Trim(
        clip @ Clip::About {
            origin,
            axis,
            inside,
            ..
        },
    ) = end
    else {
        return Ok(false);
    };
    if !parallel(circle.z, axis)
        || ring_turn(&circle, (t0, span), k, &o.profile, &clip, 0.0).is_some()
    {
        return Ok(false);
    }
    let (at, ext, _) = end_reach(s, o, end, k)?;
    if at.dist(s.path.place(s.p, k == 0)) <= 1.25 * (ext + o.radius) {
        return Ok(false);
    }
    // Across a notch shallower than the blend the same rim can run on from both sides.
    // Its two crossings are mirror images in the plane of the axes. Each run must
    // reach that plane, and a picked arc on this circle must start back at the mirror.
    let d = (origin - circle.origin) * if inside { -1.0 } else { 1.0 };
    let mid = d.dot(circle.y).atan2(d.dot(circle.x));
    let half = if k == 0 { t0 - mid } else { mid - (t0 + span) }.rem_euclid(TAU);
    if ext < half * nearest_axis(&o.profile.loops[0].segments) {
        return Ok(true);
    }
    let other = circle.origin + circle.radial(if k == 0 { mid - half } else { mid + half }) * s.p.x;
    Ok(!sections.iter().any(|b| {
        let Path::Ring { circle: c, .. } = b.path else {
            return false;
        };
        let opposite = if c.z.dot(circle.z) > 0.0 {
            k == 0
        } else {
            k == 1
        };
        c.origin.dist(circle.origin) <= tol::LINEAR
            && parallel(c.z, circle.z)
            && b.path.place(b.p, opposite).dist(other) <= tol::LINEAR
    }))
}

/// A concave piece trimmed by each face its strip runs onto, its faces on those faces marked as a
/// corner tool's are, so the boolean that adds it is told they lie on the body.
fn spilled(body: &Brep, mut tool: Brep, spills: &[Spill], feature: &str) -> Result<Brep> {
    for sp in spills {
        tool = bounded(&tool, &sp.clip, sp.at, sp.reach, feature)?;
        let Some(ix) = body.face_ids().position(|f| f == sp.face) else {
            continue;
        };
        let wall = &body.face(sp.face).surface;
        for f in tool.face_ids().collect::<Vec<_>>() {
            if boolean::same_domain(&tool.face(f).surface, wall) {
                tool.face_mut(f).names =
                    BTreeSet::from([FaceName::new(SIDE_MARK, format!("r_{ix}"))]);
            }
        }
    }
    Ok(tool)
}

/// Where the strips of `piece`, the fillet of `radius` along `chain` rolled as a solid on its
/// faces' surfaces run on, pass a rim of those faces bent the other way from the chain: the
/// faces past the rims, which trim the piece ([`RimOther::Extend`]). A rim's point lies under a
/// strip where the piece holds the point a hair off its face, on the piece's side of it.
fn rim_spills(body: &Brep, chain: &[Picked], piece: &Brep, radius: f64) -> Result<Vec<Spill>> {
    const SAMPLES: usize = 64;
    let Some(convex) = run::convex(body, chain[0].coedges[0]) else {
        return Ok(Vec::new());
    };
    let rays = crate::rays::Rays::new(piece)?;
    let off = if convex { -0.01 } else { 0.01 } * radius;
    let faces: BTreeSet<FaceId> = chain.iter().flat_map(|pk| pk.faces).collect();
    let mut spills = Vec::new();
    for &f in &faces {
        for &lp in &body.face(f).loops {
            for &c in &body.lp(lp).coedges {
                let id = body.coedge(c).edge;
                let edge = body.edge(id);
                let Some(curve) = &edge.curve else { continue };
                if chain.iter().any(|pk| pk.edge == id) || run::convex(body, c) != Some(!convex) {
                    continue;
                }
                let (t0, t1) = edge.range;
                let crossing: Vec<Point3> = (0..=SAMPLES)
                    .map(|m| curve.eval(t0 + (t1 - t0) * m as f64 / SAMPLES as f64))
                    .filter(|&q| {
                        let under = q + outward(body, f, q) * off;
                        rays.side(under) == crate::rays::Side::Inside
                    })
                    .collect();
                if crossing.is_empty() {
                    continue;
                }
                let Some(sp) = run::across(body, c).and_then(|g| {
                    spill(
                        body,
                        g,
                        &crossing,
                        radius,
                        2.0 * radius,
                        !convex,
                        None,
                        true,
                    )
                }) else {
                    return Err(Error::Unsupported(format!(
                        "blend setting rim_other: extend past a rim of face {} onto a face that \
                         is no plane, cylinder, cone, sphere or torus",
                        face_label(body, f)
                    )));
                };
                spills.push(sp);
            }
        }
    }
    Ok(spills)
}

/// Whether an arc from the angle `start` through `sweep` passes the angle `a`.
fn sweeps(start: f64, sweep: f64, a: f64) -> bool {
    let into = (a - start).rem_euclid(TAU);
    if sweep >= 0.0 {
        into <= sweep
    } else {
        into - TAU >= sweep
    }
}

/// The largest distance from `p` of any point of `segments`.
fn farthest(segments: &[NamedSegment], p: Vec2) -> f64 {
    let mut far = 0.0f64;
    for sg in segments {
        far = far
            .max(sg.segment.start().dist(p))
            .max(sg.segment.end().dist(p));
        if let Segment::Arc {
            center,
            radius,
            start,
            sweep,
        } = sg.segment
            && sweeps(start, sweep, angle(center - p))
        {
            far = far.max(center.dist(p) + radius);
        }
    }
    far
}

/// The factor on a fillet's radius at which the corner balls of a straight piece take its edge
/// whole, where they come within the tolerance of that: each ball stands back in proportion to
/// the radius.
fn whole_edge(s: &Section, ends: [End; 2]) -> Option<f64> {
    let (Path::Prism { length, .. }, [End::Short(a), End::Short(b)]) = (s.path, ends) else {
        return None;
    };
    let at = s.path.place(s.p, false);
    tol::within((length - a - b).abs(), tol::LINEAR, at).then_some(length / (a + b))
}

/// The least distance from a ring's axis of any point of its section's `segments`.
fn nearest_axis(segments: &[NamedSegment]) -> f64 {
    segments
        .iter()
        .map(|sg| match sg.segment {
            Segment::Line { a, b } => a.x.min(b.x),
            Segment::Arc {
                center,
                radius,
                start,
                sweep,
            } => {
                if sweeps(start, sweep, PI) {
                    center.x - radius
                } else {
                    sg.segment.start().x.min(sg.segment.end().x)
                }
            }
            _ => f64::INFINITY,
        })
        .fold(f64::INFINITY, f64::min)
}

/// Whether a straight piece's corner balls take its whole edge, so it leaves no material.
fn vanishes(s: &Section, ends: [End; 2]) -> bool {
    whole_edge(s, ends).is_some()
}

/// The two ends of the axis of a straight round that stops square to its edge at both ends.
fn spine(s: &Section, ends: [End; 2], radius: f64) -> Option<[Point3; 2]> {
    let Path::Prism { frame, length } = s.path else {
        return None;
    };
    let c = fillet_centre(s, radius, if s.convex { -1.0 } else { 1.0 }).ok()?;
    let mut z = [0.0, length];
    for (k, end) in ends.into_iter().enumerate() {
        match end {
            End::Exact => {}
            End::Short(d) => z[k] += if k == 0 { d } else { -d },
            End::Trim(_) | End::Spline { .. } => return None,
        }
    }
    Some(z.map(|z| frame.to_world(Vec3::new(c.x, c.y, z))))
}

/// Where the plane through `origin` square to `normal` holds a ring's axis, how far past end `k`
/// of the ring's span from `t0` the nearer of its two half planes lies.
fn meridian_past(
    circle: &Frame,
    t0: f64,
    span: f64,
    k: usize,
    origin: Point3,
    normal: Vec3,
) -> Option<f64> {
    if normal.dot(circle.z).abs() > tol::ANGULAR
        || (origin - circle.origin).dot(normal).abs() > tol::LINEAR
    {
        return None;
    }
    let d = circle.z.cross(normal);
    let at = d.dot(circle.y).atan2(d.dot(circle.x));
    let end = if k == 0 { t0 } else { t0 + span };
    let wrap = |x: f64| (x + PI).rem_euclid(TAU) - PI;
    let past = [at, at + PI]
        .map(|a| wrap(a - end))
        .into_iter()
        .min_by(|x, y| x.abs().total_cmp(&y.abs()))
        .expect("two half planes");
    Some(if k == 0 { -past } else { past })
}

/// The refusal of blends that cross past a corner, `why` one of them cannot be built: an input
/// past its limit where that is why, else one not yet supported.
fn at_corner(corner: &str, why: &str) -> Error {
    let m = format!("{corner}: {why}");
    if why == UNDER_END {
        Error::InvalidInput(m)
    } else {
        Error::Unsupported(m)
    }
}

/// Why a blend on a circle cannot end on a plane its section passes by: nearer the axis than the
/// plane comes, the blend would run on round its circle under the face it ends on. No ball rolls
/// there, so the input is past its limit.
const UNDER_END: &str = "a blend on a circle whose section runs on round it under the face it \
                         ends on";

/// The turn past end `k` until the whole section clears the wall, that turn with a
/// margin between samples, and the first turn back out. None if a point never clears.
/// At radius ρ a point lies off a plane by A + ρ·M·cos(θ − α). For a parallel cylinder
/// or cone of radius r at the point's height, its axis M away, the law of cosines gives
/// the same test with A = (ρ² + M² − r²)/2M and swing ρ, reversed for a piece kept inside.
/// All points turn deepest at the same angle, so the narrowest interval decides both ends.
fn ring_turn(
    circle: &Frame,
    (t0, span): (f64, f64),
    k: usize,
    profile: &Profile,
    clip: &Clip,
    past: f64,
) -> Option<[f64; 3]> {
    const SAMPLES: usize = 64;
    let normal = match *clip {
        Clip::Plane { keep, .. } => keep,
        Clip::About { origin, inside, .. } => {
            (circle.origin - origin) * if inside { -1.0 } else { 1.0 }
        }
    };
    let (b, c) = (circle.x.dot(normal), circle.y.dot(normal));
    let m = b.hypot(c);
    let alpha = c.atan2(b);
    let end = if k == 0 { t0 } else { t0 + span };
    // Turning on past the end runs `θ` down from the start, up from the end.
    let way = if k == 0 { -1.0 } else { 1.0 };
    let mut limit: f64 = 1.0;
    for sg in profile.loops.iter().flat_map(|l| &l.segments) {
        for i in 0..=SAMPLES {
            let q = sg.segment.at(i as f64 / SAMPLES as f64);
            let at = circle.origin + circle.z * q.y;
            let (a, reach) = match *clip {
                Clip::Plane { origin, keep } => ((at - origin).dot(keep), q.x * m),
                Clip::About {
                    origin,
                    axis,
                    r0,
                    slope,
                    inside,
                } => {
                    let r = r0 + slope * (at - origin).dot(axis);
                    let a = (q.x * q.x + m * m - r * r) / (2.0 * m);
                    (if inside { -a } else { a }, q.x)
                }
            };
            if a + reach <= -past {
                continue;
            }
            if reach <= tol::LINEAR || a > reach {
                return None;
            }
            // A corner asking for more than the point can clear gets its deepest turn.
            limit = limit.min((-past - a) / reach);
        }
    }
    let gap = limit.max(-1.0).acos();
    let mut delta = (way * (end - alpha)).rem_euclid(TAU);
    if delta > TAU - gap {
        delta -= TAU;
    }
    let most = (gap - delta).max(0.0);
    let out = TAU - gap - delta;
    let on = (1.05 * most + 1e-2).min(0.5 * (most + out));
    Some([most, on, out])
}

/// The solid of one picked edge's blend material, finished at both ends, run on past each by at
/// least `runs`.
fn piece(s: &Section, o: &Outline, ends: [End; 2], runs: [f64; 2], feature: &str) -> Result<Brep> {
    let mut ext = [0.0; 2];
    let mut ats = [Vec3::ZERO; 2];
    let mut back = [0.0; 2];
    for k in 0..2 {
        (ats[k], ext[k], back[k]) = end_reach(s, o, ends[k], k)?;
        if runs[k] > 0.0 {
            ext[k] = ext[k].max(runs[k]);
        }
    }
    let mut crossed = [None; 2];
    let mut tool = match s.path {
        Path::Prism { frame, length } => {
            let len = length + ext[0] + ext[1];
            if len <= tol::LINEAR {
                return Err(Error::Unsupported(
                    "a blend whose corners meet along the edge".into(),
                ));
            }
            sweep::extrude(
                &o.profile,
                &frame.translated(frame.z * -ext[0]),
                len,
                feature,
            )?
        }
        Path::Ring {
            circle,
            t0,
            span,
            full,
        } => {
            let inner = nearest_axis(&o.profile.loops[0].segments);
            crossed = [0, 1].map(|k| crossed_again(&circle, (t0, span), k, inner, ends[k]));
            let meridians = [0, 1].map(|k| match ends[k] {
                End::Trim(Clip::Plane { origin, keep }) => {
                    meridian_past(&circle, t0, span, k, origin, keep)
                }
                _ => None,
            });
            // Ends on one plane through the axis a whole turn apart close the ring on itself,
            // unless its section reaches the axis.
            let full = full
                || (inner > tol::LINEAR
                    && matches!(meridians, [Some(m0), Some(m1)]
                        if (span + m0 + m1 - TAU).abs() <= tol::ANGULAR));
            let (a0, total) = if full {
                (t0, TAU)
            } else {
                if inner <= tol::LINEAR && ext.iter().any(|&e| e > 0.0) {
                    return Err(Error::Unsupported(
                        "a blend reaching its circular edge's axis that ends on another face"
                            .into(),
                    ));
                }
                let mut turn = ext.map(|e| if e > 0.0 { e / inner } else { 0.0 });
                // An end on a plane through the axis stops exactly at that half plane.
                for (k, m) in meridians.iter().enumerate() {
                    if let Some(m) = m {
                        turn[k] = *m;
                    }
                }
                // An end every point of the section reaches: where the bound by the nearest point
                // would go most of the way round, or stops short of the wall or comes back out
                // through it, or the wall crosses the ring again, it turns only as far as that end
                // needs. Where some point never reaches a plane, the blend would run on round under
                // the face it ends on, and cutting the tool there leaves no blend. A run on to the
                // plane past a short edge turns as far as that plane needs.
                for k in 0..2 {
                    if runs[k] > 0.0 {
                        turn[k] = runs[k] / s.p.x;
                    }
                }
                let wide = span + turn[0] + turn[1] >= TAU - 1e-3;
                for k in 0..2 {
                    let (End::Trim(clip), None) = (ends[k], meridians[k]) else {
                        continue;
                    };
                    if runs[k] > 0.0 {
                        continue;
                    }
                    let clear = match clip {
                        Clip::Plane { origin, keep } => (ats[k] - origin).dot(keep) > tol::LINEAR,
                        Clip::About { axis, .. } if !wide && parallel(circle.z, axis) => false,
                        _ => continue,
                    };
                    match ring_turn(&circle, (t0, span), k, &o.profile, &clip, 0.0) {
                        Some([need, on, out])
                            if wide
                                || turn[k] >= out
                                || (crossed[k].is_some() && turn[k] >= need) =>
                        {
                            turn[k] = turn[k].min(on);
                        }
                        // A plane set past the vertex, in the air, need not be reached.
                        Some([need, on, out]) if turn[k] > 0.0 && turn[k] < need && !clear => {
                            // Where the plane crosses the ring again, the mirror between its two
                            // crossings lies half way from `need` to `out`, and `on` may reach it.
                            turn[k] = if crossed[k].is_some() {
                                on.min(0.75 * need + 0.25 * out)
                            } else {
                                on
                            };
                            ext[k] = ext[k].max(turn[k] * s.p.x);
                        }
                        None if matches!(clip, Clip::Plane { .. }) => {
                            return Err(Error::InvalidInput(UNDER_END.into()));
                        }
                        _ => {}
                    }
                }
                // Ends on meridian planes short of both vertices may leave nothing between them.
                let total = span + turn[0] + turn[1];
                if total <= tol::ANGULAR {
                    return Err(Error::Unsupported(
                        "a blend whose corners meet along the edge".into(),
                    ));
                }
                (t0 - turn[0], total)
            };
            if !full && total >= TAU {
                return Err(Error::Unsupported(
                    "a blend on most of a circle that ends on other faces".into(),
                ));
            }
            let f = ring_frame(&circle, a0);
            sweep::revolve(&o.profile, &f, circle.origin, circle.z, total, feature)?
        }
    };
    for k in 0..2 {
        if let End::Trim(clip) = ends[k] {
            if let (Path::Ring { circle, .. }, Clip::Plane { origin, keep }) = (s.path, clip)
                && keep.dot(circle.z).abs() <= tol::ANGULAR
                && (origin - circle.origin).dot(keep).abs() <= tol::LINEAR
            {
                continue;
            }
            // Material past this end lies within its overrun and the section's reach of the
            // vertex. The other end, or a ring's far side, may lie on the wrong side of this end's
            // surface, so only that neighbourhood is trimmed.
            let reach = 1.25 * (ext[k].max(back[k]) + o.radius);
            // A curved face the end section lies wholly on the kept side of, along its sides and
            // not only at its corners, enters the piece only past the vertex: where it comes back
            // across the piece behind the vertex, as a smaller circle's wall continued round does
            // across a ring that kinks into it, that is the surface's far side, and the edge's own
            // run up to the vertex keeps it.
            let onward = match s.path {
                Path::Prism { frame, .. } => frame.z,
                Path::Ring {
                    circle, t0, span, ..
                } => circle
                    .z
                    .cross(circle.radial(if k == 1 { t0 + span } else { t0 })),
            } * if k == 1 { 1.0 } else { -1.0 };
            tool = if let Some(wall) = crossed[k] {
                clipped_short_of_mirror(&tool, wall, ats[k], reach, feature)?
            } else {
                let enters = cap_points(o)
                    .into_iter()
                    .any(|q| clip_takes(&clip, s.path.place(q, k == 1)))
                    || side_enters(s, o, &clip, k);
                // A line square to the axis of a cylinder or cone kept on the inside crosses it
                // either side of the plane through the axis at the same distance. The near
                // crossings are the surface's far side, which the edge's run up to the vertex
                // keeps.
                // A fill whose contact misses the surface lies past it all the way back to that
                // plane.
                let misses = !s.convex && misses_round(s, o, ends[k], k);
                let axial = match (s.path, clip) {
                    (
                        Path::Prism { .. },
                        Clip::About {
                            origin,
                            axis,
                            inside: true,
                            ..
                        },
                    ) if onward.dot(axis).abs() <= tol::ANGULAR => {
                        // The trim's box, square to the axis, reaches √2·reach behind the vertex
                        // at its corners.
                        Some((ats[k] - origin).dot(onward))
                            .filter(|&b| b > 0.0 && (misses || b < 1.5 * reach))
                    }
                    _ => None,
                };
                // Across the axis, the trim's box reaches that plane, or the piece's far end
                // short of it, from every point of the section.
                let across = match (axial, s.path) {
                    (Some(b), Path::Prism { length, .. }) if misses => {
                        reach.max(b.min(length + ext[1 - k]) + o.radius)
                    }
                    _ => reach,
                };
                let past = if enters {
                    axial.map(|b| (onward, b, across))
                } else {
                    Some((onward, 0.0, reach))
                };
                clipped_past(&tool, &clip, ats[k], past, reach, feature)?
            };
        }
    }
    Ok(tool)
}

/// The circle of a ring that ends at `end` on a plane parallel to its axis, with the plane's
/// point and the normal to the side it keeps: where the ring runs on past its vertex into the side
/// the plane takes away, not along the plane, and the whole section, its nearest point `inner` from
/// the axis, lies on the side it keeps when turned round to face along that normal. The plane then
/// crosses the ring a second time, mirrored in the plane through the axis square to it, apart from
/// the crossing at the vertex.
fn crossed_again(
    circle: &Frame,
    (t0, span): (f64, f64),
    k: usize,
    inner: f64,
    end: End,
) -> Option<(Frame, Point3, Vec3)> {
    let End::Trim(Clip::Plane { origin, keep }) = end else {
        return None;
    };
    let vertex = if k == 1 { t0 + span } else { t0 };
    let onward = circle.z.cross(circle.radial(vertex)) * if k == 1 { 1.0 } else { -1.0 };
    (keep.dot(circle.z).abs() <= tol::ANGULAR
        && onward.dot(keep) <= -GLANCING
        && inner > (origin - circle.origin).dot(keep) + tol::LINEAR)
        .then_some((*circle, origin, keep))
}

/// [`clipped`] for a ring whose end plane [`crossed_again`] finds, its turn past the vertex
/// bounded short of the mirror. Across the mirror lies only the ring's own run up to the far
/// crossing, so the trim stops at the mirror.
fn clipped_short_of_mirror(
    tool: &Brep,
    (circle, origin, keep): (Frame, Point3, Vec3),
    at: Point3,
    reach: f64,
    feature: &str,
) -> Result<Brep> {
    let o = at - keep * (at - origin).dot(keep);
    let across = circle.z.cross(keep);
    let side = (o - circle.origin).dot(across);
    let near = (-reach).max(-side.abs());
    let square = Profile::rect(
        Vec2::new(0.5 * (near + reach), 0.0),
        reach - near,
        2.0 * reach,
    );
    let frame = Frame::new(o, -keep, across * side.signum())?;
    let wrong = sweep::extrude(&square, &frame, reach, feature)?;
    boolean::difference(tool, &wrong)
}

/// Whether `clip` takes `p` away: `p` lies on its wrong side by more than the tolerance. A plane
/// end is not asked: what lies behind a plane through the vertex is all on one side of it.
fn clip_takes(clip: &Clip, p: Point3) -> bool {
    let Clip::About {
        origin,
        axis,
        r0,
        slope,
        inside,
    } = *clip
    else {
        return true;
    };
    let rel = p - origin;
    let h = rel.dot(axis);
    let off = (rel - axis * h).norm() - (r0 + slope * h);
    if inside {
        off > tol::LINEAR
    } else {
        off < -tol::LINEAR
    }
}

/// Whether `clip` takes away a point inside a straight side of end `k`'s section, as a cylinder
/// through both its ends takes the chord between them. How far a point of the side lies off the
/// surface, squared against the radius shifted by the tolerance, is a quadratic along it, so its
/// one turning point is the only place inside the side to ask; its ends are asked with the corners.
fn side_enters(s: &Section, o: &Outline, clip: &Clip, k: usize) -> bool {
    let Clip::About {
        origin,
        axis,
        r0,
        slope,
        inside,
    } = *clip
    else {
        return false;
    };
    let shift = if inside { tol::LINEAR } else { -tol::LINEAR };
    o.profile.loops.iter().flat_map(|l| &l.segments).any(|sg| {
        let Segment::Line { a, b } = sg.segment else {
            return false;
        };
        let (p0, p1) = (s.path.place(a, k == 1), s.path.place(b, k == 1));
        let [qa, qb, _, _] = off_round(p0 - origin, p1 - p0, axis, r0 + shift, slope);
        let t = -qb / qa;
        t > 0.0 && t < 1.0 && clip_takes(clip, p0 + (p1 - p0) * t)
    })
}

/// `tool` less what lies on the wrong side of `clip` within `reach` of `at`.
fn clipped(tool: &Brep, clip: &Clip, at: Point3, reach: f64, feature: &str) -> Result<Brep> {
    clipped_past(tool, clip, at, None, reach, feature)
}

/// [`clipped`], and with `onward` `(d, b, w)` only what lies past the plane square to `d` that
/// lies `b` behind `at`, within `w` of `at` across the axis of a cylinder or cone.
fn clipped_past(
    tool: &Brep,
    clip: &Clip,
    at: Point3,
    onward: Option<(Vec3, f64, f64)>,
    reach: f64,
    feature: &str,
) -> Result<Brep> {
    match *clip {
        Clip::Plane { origin, keep } => {
            let o = at - keep * (at - origin).dot(keep);
            let square = Profile::rect(Vec2::ZERO, 2.0 * reach, 2.0 * reach);
            let wrong = sweep::extrude(&square, &Frame::from_axis(o, -keep)?, reach, feature)?;
            boolean::difference(tool, &wrong)
        }
        Clip::About {
            origin,
            axis,
            r0,
            slope,
            inside,
        } => {
            let h = (at - origin).dot(axis);
            // The cone runs past the box's ends, by less where its apex lies just past them.
            let span = |k: f64, half: f64| {
                let (h0, h1) = (h - k * half, h + k * half);
                let (ra, rb) = (r0 + slope * h0, r0 + slope * h1);
                (ra > tol::LINEAR && rb > tol::LINEAR).then_some((h0, h1, ra, rb))
            };
            let clear = |half: f64| span(2.0, half).or_else(|| span(1.25, half));
            // Where the apex lies within that span, a box reaching along the axis just past the
            // tool takes the same material.
            let tight = || {
                let c = at.dot(axis);
                let (lo, hi) = crate::measure::extent(tool, axis);
                let half = 1.25 * (c - lo).max(hi - c);
                clear(half).map(|s| (half, s))
            };
            let Some((half, (h0, h1, ra, rb))) = clear(reach).map(|s| (reach, s)).or_else(tight)
            else {
                return Err(Error::Unsupported(
                    "a blend ending on a cone near its apex".into(),
                ));
            };
            let across = onward.map_or(reach, |(_, _, w)| w);
            let square = Profile::rect(Vec2::ZERO, 2.0 * across, 2.0 * across);
            let mut near = sweep::extrude(
                &square,
                &Frame::from_axis(at - axis * half, axis)?,
                2.0 * half,
                feature,
            )?;
            if let Some((d, b, _)) = onward {
                // The box's part behind the plane, its corners within `√3·across` of `at`.
                let wide = Profile::rect(Vec2::ZERO, 4.0 * across, 4.0 * across);
                let behind = sweep::extrude(
                    &wide,
                    &Frame::from_axis(at - d * b, -d)?,
                    2.0 * across,
                    feature,
                )?;
                near = boolean::difference(&near, &behind)?;
            }
            let x = axis.any_perpendicular();
            let frame = Frame::new(origin, x.cross(axis), x)?;
            let pts = [
                Vec2::new(0.0, h0),
                Vec2::new(ra, h0),
                Vec2::new(rb, h1),
                Vec2::new(0.0, h1),
            ];
            let solid = sweep::revolve(
                &Profile::polygon(&pts, &["a", "b", "c", "d"]),
                &frame,
                origin,
                axis,
                TAU,
                feature,
            )?;
            let wrong = if inside {
                boolean::difference(&near, &solid)?
            } else {
                boolean::intersection(&near, &solid)?
            };
            boolean::difference(tool, &wrong)
        }
    }
}

/// The pieces joined into one tool per run of pieces that meet face to face at `joints`, so each
/// run is one boolean with the body. Pieces whose end sections are one are glued along them, since
/// a boolean would have to intersect blend surfaces that touch there tangentially. A piece that
/// does not glue on, as the last piece of a run that closes on itself at a miter does (its far
/// end's cap would lie on the first piece's), starts a tool of its own, cut after the run as a
/// mitered piece is.
fn joined(joints: &[(usize, usize)], pieces: Vec<(usize, Brep)>) -> Result<Vec<Brep>> {
    let mut left: HashMap<usize, Brep> = pieces.into_iter().collect();
    let mut order: Vec<usize> = left.keys().copied().collect();
    order.sort();
    let mut tools = Vec::new();
    for seed in order {
        let Some(mut tool) = left.remove(&seed) else {
            continue;
        };
        let mut members = vec![seed];
        let mut k = 0;
        while k < members.len() {
            let m = members[k];
            k += 1;
            for &(a, b) in joints {
                let other = if a == m {
                    b
                } else if b == m {
                    a
                } else {
                    continue;
                };
                let Some(next) = left.get(&other) else {
                    continue;
                };
                if let Some(g) = glue(&tool, next) {
                    tool = g;
                    left.remove(&other);
                    members.push(other);
                }
            }
        }
        tools.push(tool);
    }
    Ok(tools)
}

/// An edge of one cap, the edge of the other it coincides with, and whether they run opposite ways.
type EdgePair = (EdgeId, EdgeId, bool);

/// `a` and `b` joined along every planar face of one that the other covers exactly from the other
/// side, with the same straight and circular edges: those faces go, and their edges are shared.
/// `None` when there is no such face, or the joined solid does not check valid.
pub(crate) fn glue(a: &Brep, b: &Brep) -> Option<Brep> {
    let mut caps: Vec<(FaceId, FaceId, Vec<EdgePair>)> = Vec::new();
    for fa in a.face_ids() {
        for fb in b.face_ids() {
            if let Some(m) = matching_caps(a, fa, b, fb) {
                caps.push((fa, fb, m));
            }
        }
    }
    if caps.is_empty() {
        return None;
    }
    // Only the edges a face keeps go across: where caps of one solid meet each other, their
    // shared edge goes with them.
    let used = |src: &Brep, skip: &BTreeSet<FaceId>| -> BTreeSet<EdgeId> {
        src.face_ids()
            .filter(|f| !skip.contains(f))
            .flat_map(|f| src.face(f).loops.clone())
            .flat_map(|lp| src.lp(lp).coedges.clone())
            .map(|c| src.coedge(c).edge)
            .collect()
    };
    let used_a = used(a, &caps.iter().map(|c| c.0).collect());
    let used_b = used(b, &caps.iter().map(|c| c.1).collect());
    let mut a_of_b: HashMap<EdgeId, (EdgeId, bool)> = HashMap::default();
    for (_, _, m) in &caps {
        for &(e_a, e_b, flip) in m {
            if used_b.contains(&e_b) {
                a_of_b.insert(e_b, (e_a, flip));
            }
        }
    }
    let keep_a: BTreeSet<EdgeId> = used_a
        .iter()
        .copied()
        .chain(a_of_b.values().map(|m| m.0))
        .collect();
    let mut out = Brep::new();
    let mut va: Vec<Option<VertexId>> = vec![None; a.vertex_ids().count()];
    let mut vertex_a = |out: &mut Brep, v: VertexId| -> VertexId {
        *va[v.index()].get_or_insert_with(|| out.add_vertex(a.vertex(v).point))
    };
    let mut ea: Vec<Option<EdgeId>> = vec![None; a.edge_ids().count()];
    for e in a.edge_ids().filter(|e| keep_a.contains(e)) {
        let x = a.edge(e);
        let (s0, s1) = (vertex_a(&mut out, x.start), vertex_a(&mut out, x.end));
        ea[e.index()] = Some(match &x.curve {
            Some(c) => out.add_edge(c.clone(), x.range, s0, s1),
            None => out.add_degenerate_edge(s0, x.range),
        });
    }
    let mut eb_to: HashMap<EdgeId, (EdgeId, bool)> = HashMap::default();
    let mut vb_to: HashMap<VertexId, VertexId> = HashMap::default();
    for (&e_b, &(e_a, flip)) in &a_of_b {
        eb_to.insert(e_b, (ea[e_a.index()].expect("kept"), flip));
        let (xa, xb) = (a.edge(e_a), b.edge(e_b));
        let (s, e) = if flip {
            (xa.end, xa.start)
        } else {
            (xa.start, xa.end)
        };
        vb_to.insert(xb.start, vertex_a(&mut out, s));
        vb_to.insert(xb.end, vertex_a(&mut out, e));
    }
    let mut vb: Vec<Option<VertexId>> = vec![None; b.vertex_ids().count()];
    let mut eb: Vec<Option<(EdgeId, bool)>> = Vec::with_capacity(b.edge_ids().count());
    for e in b.edge_ids() {
        if let Some(&m) = eb_to.get(&e) {
            eb.push(Some(m));
            continue;
        }
        if !used_b.contains(&e) {
            eb.push(None);
            continue;
        }
        let x = b.edge(e);
        let mut vertex_b = |v: VertexId| -> VertexId {
            *vb[v.index()].get_or_insert_with(|| match vb_to.get(&v) {
                Some(&w) => w,
                None => out.add_vertex(b.vertex(v).point),
            })
        };
        let (s0, s1) = (vertex_b(x.start), vertex_b(x.end));
        eb.push(Some((
            match &x.curve {
                Some(c) => out.add_edge(c.clone(), x.range, s0, s1),
                None => out.add_degenerate_edge(s0, x.range),
            },
            false,
        )));
    }
    let mut faces = Vec::new();
    for (src, skip, edges) in [
        (a, caps.iter().map(|c| c.0).collect::<Vec<_>>(), None),
        (b, caps.iter().map(|c| c.1).collect::<Vec<_>>(), Some(&eb)),
    ] {
        for f in src.face_ids() {
            if skip.contains(&f) {
                continue;
            }
            let face = src.face(f);
            let nf = out.add_face(face.surface.clone(), face.reversed, face.names.clone());
            for &lp in &face.loops {
                let mut specs = Vec::new();
                for &c in &src.lp(lp).coedges {
                    let co = src.coedge(c);
                    let spec = match edges {
                        None => CoedgeSpec {
                            edge: ea[co.edge.index()].expect("a kept edge"),
                            reversed: co.reversed,
                            pcurve: co.pcurve.clone(),
                        },
                        Some(map) => {
                            let (edge, flip) = map[co.edge.index()].expect("a kept edge");
                            if eb_to.contains_key(&co.edge) {
                                // Where the coedge starts in the face's parameters, which a
                                // projected pcurve continues from along the shared edge.
                                let seed = match &co.pcurve {
                                    PCurve::Affine { origin, dir } => {
                                        let t = src.edge(co.edge).range;
                                        *origin + *dir * if co.reversed { t.1 } else { t.0 }
                                    }
                                    PCurve::Projected { seed } => *seed,
                                    PCurve::Spline { uv } => {
                                        let t = src.edge(co.edge).range;
                                        crate::topo::pcurve::spline_uv(
                                            uv,
                                            if co.reversed { t.1 } else { t.0 },
                                        )
                                    }
                                };
                                CoedgeSpec {
                                    edge,
                                    reversed: co.reversed != flip,
                                    pcurve: PCurve::Projected { seed },
                                }
                            } else {
                                CoedgeSpec {
                                    edge,
                                    reversed: co.reversed,
                                    pcurve: co.pcurve.clone(),
                                }
                            }
                        }
                    };
                    specs.push(spec);
                }
                out.add_loop(nf, specs);
            }
            faces.push(nf);
        }
    }
    let shell = out.add_shell(faces);
    out.add_solid(vec![shell]);
    check::check(&out).is_empty().then_some(out)
}

/// When planar faces `fa` of `a` and `fb` of `b` lie on one plane facing each other, with one loop
/// each of the same line and circle edges, those edges paired, each with whether it runs the other
/// way.
fn matching_caps(a: &Brep, fa: FaceId, b: &Brep, fb: FaceId) -> Option<Vec<EdgePair>> {
    let (xa, xb) = (a.face(fa), b.face(fb));
    let (Surface::Plane(pa), Surface::Plane(pb)) = (&xa.surface, &xb.surface) else {
        return None;
    };
    let na = if xa.reversed { -pa.frame.z } else { pa.frame.z };
    let nb = if xb.reversed { -pb.frame.z } else { pb.frame.z };
    if xa.loops.len() != 1
        || xb.loops.len() != 1
        || !boolean::same_domain(&xa.surface, &xb.surface)
        || na.dot(nb) >= 0.0
    {
        return None;
    }
    let edges = |s: &Brep, f: &crate::topo::Face| -> Vec<EdgeId> {
        s.lp(f.loops[0])
            .coedges
            .iter()
            .map(|&c| s.coedge(c).edge)
            .collect()
    };
    let (la, lb) = (edges(a, xa), edges(b, xb));
    if la.len() != lb.len() {
        return None;
    }
    let ends = |s: &Brep, e: EdgeId| -> Option<[Point3; 3]> {
        let x = s.edge(e);
        let c = x.curve.as_ref()?;
        if !matches!(c, Curve::Line(_) | Curve::Circle(_)) || x.start == x.end {
            return None;
        }
        Some([
            s.vertex(x.start).point,
            c.eval(0.5 * (x.range.0 + x.range.1)),
            s.vertex(x.end).point,
        ])
    };
    let near = |p: Point3, q: Point3| p.dist(q) <= tol::LINEAR;
    let mut out = Vec::new();
    for &ea in &la {
        let pa = ends(a, ea)?;
        let m = lb.iter().find_map(|&eb| {
            let pb = ends(b, eb)?;
            if !near(pa[1], pb[1]) {
                return None;
            }
            if near(pa[0], pb[0]) && near(pa[2], pb[2]) {
                Some((ea, eb, false))
            } else if near(pa[0], pb[2]) && near(pa[2], pb[0]) {
                Some((ea, eb, true))
            } else {
                None
            }
        })?;
        out.push(m);
    }
    Some(out)
}

/// Piece `i`'s faces named `blend` become `names` and its side faces carry [`SIDE_MARK`]; a face
/// already marked as lying on a body face keeps its mark, and every other face loses its names.
fn marked(mut tool: Brep, i: usize, names: &BTreeSet<FaceName>) -> Brep {
    for f in tool.face_ids().collect::<Vec<_>>() {
        let face = tool.face(f);
        let side = SIDES
            .iter()
            .position(|s| face.names.iter().any(|n| n.face == *s));
        let is_blend = face.names.iter().any(|n| n.face == "blend");
        let on_body = face.names.iter().any(|n| n.feature == SIDE_MARK);
        // A side run on onto the next face lies on that face of the body.
        let onto = face.names.iter().find_map(|n| n.face.strip_prefix(ONTO));
        tool.face_mut(f).names = match (is_blend, side) {
            (true, _) => names.clone(),
            (false, _) if onto.is_some() => BTreeSet::from([FaceName::new(
                SIDE_MARK,
                format!("r_{}", onto.expect("checked")),
            )]),
            (false, Some(k)) => BTreeSet::from([FaceName::new(SIDE_MARK, format!("{i}_{k}"))]),
            (false, None) if on_body => tool.face(f).names.clone(),
            (false, None) => BTreeSet::new(),
        };
    }
    tool
}

/// Faces named `blend` become `names`; every other face of a tool loses its names, since it lies
/// on the body's faces and never reaches the result on its own.
fn renamed(mut tool: Brep, blend: &str, names: &BTreeSet<FaceName>) -> Brep {
    for f in tool.face_ids().collect::<Vec<_>>() {
        let is_blend = tool.face(f).names.iter().any(|n| n.face == blend);
        tool.face_mut(f).names = if is_blend {
            names.clone()
        } else {
            BTreeSet::new()
        };
    }
    tool
}

/// The sphere that closes a corner where three or more fillets of `radius` meet on as many faces,
/// every edge there filleted and all convex or all concave: its centre, `radius` from each face on
/// the side the fillets' balls roll (inside a convex corner, outside a concave one), and the
/// directions from the centre to its feet on the faces. Each fillet's spine runs `radius` from both
/// its faces, so all pass through the centre, and each ends on its section through it: a great
/// circle arc from the ball's foot on one face to its foot on the other. The patch is the
/// spherical polygon of the feet, whatever the angles between the faces. More than three planes
/// have such a ball only where the planes `radius` in from them meet in one point (an octahedron's
/// corner); a pyramid's apex on a rectangle splits along a ridge ([`ridge`]). Three faces of which
/// some are curved have one where their offsets by `radius` meet ([`offsets_meet`]); a round on
/// a circular edge then ends on the meridian plane through the centre, not square to its edge at
/// the vertex, so `edges` holds each end section's normal.
#[derive(Clone)]
pub(super) struct Ball {
    centre: Point3,
    radius: f64,
    feet: Vec<Vec3>,
    /// Whether the corner is convex: the patch takes material off, where a concave one adds it.
    convex: bool,
    /// The corner, and the normals of its pieces' end sections through the centre, each pointing
    /// along its piece away from the corner: along a straight edge, the direction it leaves the
    /// corner in.
    corner: Point3,
    edges: Vec<Vec3>,
    /// The middle of the patch where the direction to the corner is not ([`Ball::middle`]).
    toward: Option<Vec3>,
    /// Whether a face at the corner bends into the material the patch takes off or adds, so that
    /// the material reaches past the face's tangent plane at the ball's foot: outside a bore at
    /// a convex corner, or outside a boss at a concave one ([`corner_cell`]).
    bends_into: bool,
    /// The corner's curved faces' surfaces, each with the material on the side its level function
    /// ([`level`]) is negative.
    curved: Vec<Surface>,
    /// The direction of an edge this corner's ball and the next's take whole ([`vanishes`]): the
    /// two are one sphere, each corner's patch a part of it.
    whole: Option<Vec3>,
}

impl Ball {
    /// The direction from the centre to the middle of the patch: toward a corner of planes, which
    /// stands `radius` off every plane, so every foot lies within a quarter turn of it. A curved
    /// face bends away from its tangent plane, and the corner can lie more than a quarter turn
    /// from a foot on it; there the middle is `toward`.
    fn middle(&self) -> Vec3 {
        self.toward
            .unwrap_or_else(|| (self.corner - self.centre).unit_or_zero())
    }

    /// The planes that bound the material the patch takes off or adds, one for each foot: the
    /// face's tangent plane there, as a normal pointing out of that material and the foot. A
    /// plane face is its own; a face that bends away from the material, its material side convex,
    /// lies within it, and so does the material.
    fn walls(&self) -> Vec<(Vec3, Point3)> {
        self.feet
            .iter()
            .map(|&f| (f, self.centre + f * self.radius))
            .collect()
    }

    /// The sphere with both poles and its seam off the patch: the poles on the great circle square
    /// to the patch's middle, the seam on the far side.
    fn surface(&self) -> Result<crate::geom::Sphere> {
        let m = self.middle();
        let parallel = || Error::Numerical("a corner whose normals are parallel".into());
        // Two corners on one sphere share its frame, clear of both patches. Together they meet
        // the great circle square to the edge between them only from one of that edge's faces to
        // the other, less than a quarter turn either side of the direction to the edge: the poles
        // go on that circle a quarter turn from that direction, the seam opposite it.
        let (axis, seam) = match self.whole {
            Some(along) => {
                let to_edge = (m - along * m.dot(along)).unit().ok_or_else(parallel)?;
                (to_edge.cross(along), -to_edge)
            }
            None => {
                let mut axes = self.feet.iter().filter_map(|f| m.cross(*f).unit());
                (axes.next().ok_or_else(parallel)?, -m)
            }
        };
        Ok(crate::geom::Sphere {
            frame: Frame::new(self.centre, axis, seam)?,
            radius: self.radius,
        })
    }
}

/// The ball closing the corner at `v`, where the picked edges `at` meet, and how each of those
/// pieces ends there, in the order of `at`.
fn corner_ball(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    at: &[usize],
    v: VertexId,
    radius: f64,
) -> Result<(Ball, Vec<End>)> {
    let faces = faces_at(body, v);
    let corner = body.vertex(v).point;
    let unsupported = |why: &str| {
        Err(Error::Unsupported(format!(
            "fillets meeting at a vertex {why}"
        )))
    };
    let edges_at: BTreeSet<EdgeId> = body
        .coedge_ids()
        .filter(|&c| body.coedge_start(c) == v)
        .map(|c| body.coedge(c).edge)
        .collect();
    let picked_at: BTreeSet<EdgeId> = at.iter().map(|&i| picked[i].edge).collect();
    if at.len() < 3 || faces.len() != at.len() || edges_at != picked_at {
        return unsupported("with an edge that is not filleted");
    }
    let faces: Vec<FaceId> = faces.into_iter().collect();
    let planes = faces
        .iter()
        .all(|&f| matches!(body.face(f).surface, Surface::Plane(_)));
    if !planes && faces.len() > 3 {
        return unsupported("of four or more faces, not all planes");
    }
    let convex = sections[at[0]].convex;
    if at.iter().any(|&i| sections[i].convex != convex) {
        return unsupported("of edges not all convex or all concave");
    }
    // The ball's centre stands `radius` off every face on the side the balls roll: inside a
    // convex corner, outside a concave one.
    let side = if convex { -radius } else { radius };
    let (centre, feet, bends_into, curved) = if planes {
        // The point `radius` off each plane: n_k·(c − corner) = ∓radius, by least squares over
        // the planes, which more than three must all meet.
        let n: Vec<Vec3> = faces.iter().map(|&f| outward(body, f, corner)).collect();
        let mut a = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for nk in &n {
            let nk = [nk.x, nk.y, nk.z];
            for r in 0..3 {
                for c in 0..3 {
                    a[r][c] += nk[r] * nk[c];
                }
                b[r] += nk[r] * side;
            }
        }
        let Some(x) = solve3(a, b) else {
            return unsupported("of planes that do not meet in a point");
        };
        let offset = Vec3::new(x[0], x[1], x[2]);
        if n.iter()
            .any(|nk| (nk.dot(offset) - side).abs() > tol::LINEAR)
        {
            return unsupported("where no ball touches all its planes");
        }
        let feet = n.iter().map(|&nk| if convex { nk } else { -nk }).collect();
        (corner + offset, feet, false, Vec::new())
    } else {
        // Three faces, some curved: the centre is where the three surfaces offset by `radius`
        // meet, each surface's offset one of its own kind ([`level`]).
        let surfaces: Vec<&Surface> = faces.iter().map(|&f| &body.face(f).surface).collect();
        let mut want = [0.0; 3];
        for (k, &f) in faces.iter().enumerate() {
            let Some((_, natural)) = level(surfaces[k], corner) else {
                return unsupported(
                    "of faces other than planes, cylinders, cones, spheres and tori, or on an \
                     axis of one",
                );
            };
            // The offset along the surface's natural normal that puts the centre `side` along
            // the face's outward one.
            let agree = outward(body, f, corner).dot(natural);
            if agree.abs() < 0.5 {
                return Err(Error::Numerical(
                    "a face whose normal at a corner is not its surface's".into(),
                ));
            }
            want[k] = side * agree.signum();
        }
        let surfaces = [surfaces[0], surfaces[1], surfaces[2]];
        let Some(centre) = offsets_meet(surfaces, want, corner, radius) else {
            return unsupported("where no ball touches all its faces");
        };
        // A level function's gradient at the centre is the surface's normal at the ball's
        // foot on it; the foot lies on the side opposite the offset.
        let mut feet = Vec::with_capacity(3);
        for k in 0..3 {
            let (_, normal) = level(surfaces[k], centre)
                .ok_or_else(|| Error::Numerical("a corner ball centred on an axis".into()))?;
            feet.push(normal * -want[k].signum());
        }
        // The material between the patch and a face lies on the face's material side, and that
        // side lies within the face's tangent plane at the foot where it is convex: a plane's
        // half space; the inside of a cylinder, sphere or cone; the inside of a torus's tube where
        // the foot is on its outer half, which holds every ball of the tube there. Otherwise, as
        // outside a bore, the material reaches past that plane ([`Ball::bends_into`]).
        let mut bends_into = false;
        for k in 0..3 {
            // The material is on the side of the surface the centre is: its level below zero.
            let inside = want[k] < 0.0;
            bends_into |= match surfaces[k] {
                Surface::Plane(_) => false,
                Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Cone(_) => !inside,
                Surface::Torus(t) => {
                    let foot = centre + feet[k] * radius;
                    let rel = foot - t.frame.origin;
                    let out = (rel - t.frame.z * rel.dot(t.frame.z)).unit_or_zero();
                    let (_, natural) = level(surfaces[k], centre).ok_or_else(|| {
                        Error::Numerical("a corner ball centred on an axis".into())
                    })?;
                    !inside || natural.dot(out) < 0.0
                }
                _ => {
                    return unsupported(
                        "of faces other than planes, cylinders, cones, spheres and tori",
                    );
                }
            };
        }
        let curved = surfaces
            .iter()
            .filter(|s| !matches!(s, Surface::Plane(_)))
            .map(|&s| s.clone())
            .collect();
        (centre, feet, bends_into, curved)
    };
    // Each piece ends on its section through the centre: a straight piece on the plane square
    // to its edge, a ring on its meridian plane through the centre, each its distance or turn
    // short of the vertex. Each such section holds the centre and the ball's feet on the piece's
    // two faces, so it meets the ball in a great circle.
    let mut edges = Vec::with_capacity(at.len());
    let mut ends = Vec::with_capacity(at.len());
    let not_back = || {
        Err(Error::Unsupported(
            "fillets meeting at a corner their ball does not stand back from".into(),
        ))
    };
    for &i in at {
        match sections[i].path {
            Path::Prism { .. } => {
                let along = leaving(body, picked[i].edge, v)
                    .ok_or_else(|| Error::Numerical("an edge with no tangent".into()))?;
                let short = (centre - corner).dot(along);
                if short <= tol::LINEAR {
                    return not_back();
                }
                edges.push(along);
                ends.push(End::Short(short));
            }
            Path::Ring {
                circle, t0, span, ..
            } => {
                let k = end_index(body, picked[i].edge, v);
                let rel = centre - circle.origin;
                let a = rel.dot(circle.y).atan2(rel.dot(circle.x));
                // The turn from the vertex into the edge to the centre's meridian.
                let turn = if k == 0 {
                    (a - t0).rem_euclid(TAU)
                } else {
                    (t0 + span - a).rem_euclid(TAU)
                };
                let rho = (rel - circle.z * rel.dot(circle.z)).norm();
                if turn * rho <= tol::LINEAR || turn >= span.min(FRAC_PI_2) {
                    return not_back();
                }
                let ahead = circle.z.cross(circle.radial(a));
                let keep = if k == 0 { ahead } else { -ahead };
                edges.push(keep);
                ends.push(End::Trim(Clip::Plane {
                    origin: centre,
                    keep,
                }));
            }
        }
    }
    // Among curved faces the middle is the direction as far from each of the three feet, the
    // centre of the circle through them on the sphere: the patch, their spherical triangle, lies
    // within a quarter turn of it where every foot does.
    let toward = if planes {
        None
    } else {
        let f: Vec<[f64; 3]> = feet.iter().map(|f: &Vec3| [f.x, f.y, f.z]).collect();
        let m = solve3([f[0], f[1], f[2]], [1.0; 3])
            .and_then(|m| Vec3::new(m[0], m[1], m[2]).unit())
            .ok_or_else(|| {
                Error::Numerical("a corner ball whose feet lie on one great circle".into())
            })?;
        Some(m)
    };
    let ball = Ball {
        centre,
        radius,
        feet,
        convex,
        corner,
        edges,
        toward,
        bends_into,
        curved,
        whole: None,
    };
    // Each foot must lie on the near side of the patch's middle, so the sphere's poles and seam
    // stay off the patch.
    let m = ball.middle();
    if ball.feet.iter().any(|f| f.dot(m) <= tol::TANGENT) {
        return unsupported("too sharp for its ball's patch");
    }
    Ok((ball, ends))
}

/// A surface's level function: the signed distance of `p` from it along its natural normal, and
/// that distance's gradient, the normal at the nearest point. Exact near the surface for those
/// whose offsets are surfaces of their own kind: a plane's parallel plane, the coaxial cylinder,
/// the cone of the same angle, the concentric sphere, and the torus of the same core circle.
/// `None` for other surfaces, and on the axis of one about an axis.
fn level(s: &Surface, p: Point3) -> Option<(f64, Vec3)> {
    // Height along the axis, distance from it, and the direction away from it.
    let about = |f: &Frame| {
        let rel = p - f.origin;
        let h = rel.dot(f.z);
        let out = rel - f.z * h;
        (h, out.norm(), out.unit())
    };
    match s {
        Surface::Plane(pl) => Some(((p - pl.frame.origin).dot(pl.frame.z), pl.frame.z)),
        Surface::Cylinder(c) => {
            let (_, rho, out) = about(&c.frame);
            Some((rho - c.radius, out?))
        }
        // The generator runs (radius + t·sin a, t·cos a) in the meridian half plane, its natural
        // normal (cos a, −sin a).
        Surface::Cone(c) => {
            let (h, rho, out) = about(&c.frame);
            let (sa, ca) = c.half_angle.sin_cos();
            Some(((rho - c.radius) * ca - h * sa, out? * ca - c.frame.z * sa))
        }
        Surface::Sphere(sp) => {
            let rel = p - sp.frame.origin;
            Some((rel.norm() - sp.radius, rel.unit()?))
        }
        Surface::Torus(t) => {
            let (h, rho, out) = about(&t.frame);
            let q = out? * (rho - t.major) + t.frame.z * h;
            Some((q.norm() - t.minor, q.unit()?))
        }
        _ => None,
    }
}

/// The point near `corner` where each surface's level function ([`level`]) takes its value in
/// `want`: where the surfaces offset by those distances meet. Two planes and a cylinder, sphere
/// or cone meet where the planes' line crosses the third, a quadratic; a plane and two cylinders
/// square to it, where the cylinders' circles on the plane cross. Otherwise by Newton's method
/// ([`offsets_meet_near`]) from the point where the surfaces' tangent planes at the corner, so
/// offset, meet. Of two crossings, the one nearer that point. Every result is checked against the
/// three level functions.
fn offsets_meet(s: [&Surface; 3], want: [f64; 3], corner: Point3, radius: f64) -> Option<Point3> {
    let start = level_step(s, want, corner)?;
    let planes: Vec<usize> = (0..3)
        .filter(|&k| matches!(s[k], Surface::Plane(_)))
        .collect();
    let nearest = |points: Vec<Point3>| {
        points
            .into_iter()
            .min_by(|a, b| a.dist(start).total_cmp(&b.dist(start)))
    };
    let found = match planes[..] {
        // The start lies on both offset planes, so their line runs through it.
        [k0, k1] => {
            let q = 3 - k0 - k1;
            let (n0, n1) = (level(s[k0], start)?.1, level(s[k1], start)?.1);
            let u = n0.cross(n1).unit()?;
            line_meets_offset(s[q], want[q], start, u)
                .and_then(|ts| nearest(ts.into_iter().map(|t| start + u * t).collect()))
        }
        [k] => circles_meet(s, want, k, start).and_then(nearest),
        _ => None,
    };
    match found {
        Some(p) => levels_hold(s, want, p, corner.norm() + radius).then_some(p),
        None => offsets_meet_near(s, want, corner, radius),
    }
}

/// [`offsets_meet`] by Newton's method alone, from the meeting of the tangent planes at `corner`
/// so offset: converged to within rounding and checked.
fn offsets_meet_near(
    s: [&Surface; 3],
    want: [f64; 3],
    corner: Point3,
    radius: f64,
) -> Option<Point3> {
    let scale = corner.norm() + radius;
    let mut p = corner;
    for _ in 0..64 {
        let next = level_step(s, want, p)?;
        let moved = next.dist(p);
        p = next;
        if moved <= 1e-13 * scale {
            return levels_hold(s, want, p, scale).then_some(p);
        }
    }
    None
}

/// One step of Newton's method on the three level functions toward their values `want`.
fn level_step(s: [&Surface; 3], want: [f64; 3], p: Point3) -> Option<Point3> {
    let mut f = [0.0; 3];
    let mut j = [[0.0; 3]; 3];
    for k in 0..3 {
        let (g, n) = level(s[k], p)?;
        f[k] = want[k] - g;
        j[k] = [n.x, n.y, n.z];
    }
    let d = solve3(j, f)?;
    Some(p + Vec3::new(d[0], d[1], d[2]))
}

/// Whether each surface's level function at `p` is its value in `want`, to within rounding at
/// the `scale` of the coordinates.
fn levels_hold(s: [&Surface; 3], want: [f64; 3], p: Point3, scale: f64) -> bool {
    (0..3)
        .all(|k| level(s[k], p).is_some_and(|(g, _)| (g - want[k]).abs() <= 1e-10 * scale.max(1.0)))
}

/// Where the line through `p` along the unit `u` meets the surface `s` offset by `want` along its
/// natural normal: the roots `t` of a quadratic for a cylinder, a sphere or a cone. `None` for
/// other surfaces.
fn line_meets_offset(s: &Surface, want: f64, p: Point3, u: Vec3) -> Option<Vec<f64>> {
    // |a + b·t|² = (c + d·t)², with the sign condition c + d·t ≥ 0.
    let (a, b, c, d) = match s {
        Surface::Cylinder(cy) => {
            let z = cy.frame.z;
            let rel = p - cy.frame.origin;
            (
                rel - z * rel.dot(z),
                u - z * u.dot(z),
                cy.radius + want,
                0.0,
            )
        }
        Surface::Sphere(sp) => (p - sp.frame.origin, u, sp.radius + want, 0.0),
        // (ρ − R)·cos a − h·sin a = want: ρ = R + (want + h·sin a)/cos a, linear in `t`.
        Surface::Cone(co) => {
            let z = co.frame.z;
            let rel = p - co.frame.origin;
            let (sa, ca) = co.half_angle.sin_cos();
            (
                rel - z * rel.dot(z),
                u - z * u.dot(z),
                co.radius + (want + rel.dot(z) * sa) / ca,
                u.dot(z) * sa / ca,
            )
        }
        _ => return None,
    };
    let qa = b.dot(b) - d * d;
    let qb = a.dot(b) - c * d;
    let qc = a.dot(a) - c * c;
    let mut roots = Vec::new();
    if qa.abs() <= 1e-12 {
        if qb.abs() > 1e-300 {
            roots.push(-qc / (2.0 * qb));
        }
    } else {
        let disc = qb * qb - qa * qc;
        if disc < 0.0 {
            return Some(Vec::new());
        }
        // The two roots without cancellation.
        let q = -(qb + qb.signum() * disc.sqrt());
        roots.push(q / qa);
        if q != 0.0 {
            roots.push(qc / q);
        }
    }
    roots.retain(|&t| c + d * t >= 0.0);
    Some(roots)
}

/// Where a plane, `s[k]`, and two cylinders square to it meet, each offset by `want`: the two
/// points where the cylinders' circles cross on the offset plane. `None` where the other two
/// surfaces are not such cylinders, or the circles do not cross.
fn circles_meet(s: [&Surface; 3], want: [f64; 3], k: usize, near: Point3) -> Option<Vec<Point3>> {
    let Surface::Plane(pl) = s[k] else {
        return None;
    };
    let n = pl.frame.z;
    let mut circles = Vec::with_capacity(2);
    for q in (0..3).filter(|&q| q != k) {
        let Surface::Cylinder(c) = s[q] else {
            return None;
        };
        if !parallel(c.frame.z, n) {
            return None;
        }
        // The axis where it crosses the offset plane, through which `near` lies.
        let o = c.frame.origin + n * (near - c.frame.origin).dot(n);
        circles.push((o, c.radius + want[q]));
    }
    let [(o0, r0), (o1, r1)] = circles[..] else {
        return None;
    };
    let gap = o1 - o0;
    let d = gap.norm();
    if d <= tol::LINEAR || r0 <= 0.0 || r1 <= 0.0 {
        return None;
    }
    let along = (d * d + r0 * r0 - r1 * r1) / (2.0 * d);
    let h2 = r0 * r0 - along * along;
    if h2 < 0.0 {
        return None;
    }
    let x = gap * (1.0 / d);
    let y = n.cross(x);
    let mid = o0 + x * along;
    let h = h2.sqrt();
    Some(vec![mid + y * h, mid - y * h])
}

/// The corner balls as the sewing closes them: the two at the ends of a piece its corners take
/// whole ([`vanishes`], no tool) are one ball, whose patch is both corners' and lies between the
/// end sections of the other pieces at either. The middle of that patch is toward the edge taken.
/// The cutting takes each corner's own part of the patch off, and the two merge.
fn joined_balls(
    tools: &[Option<Brep>],
    balls: &[(Vec<usize>, Ball)],
) -> std::result::Result<Vec<(Vec<usize>, Ball)>, String> {
    let mut out = Vec::with_capacity(balls.len());
    let mut used = vec![false; balls.len()];
    for (k, (at, ball)) in balls.iter().enumerate() {
        if used[k] {
            continue;
        }
        let whole: Vec<usize> = at.iter().copied().filter(|&i| tools[i].is_none()).collect();
        let [i] = whole.as_slice() else {
            if !whole.is_empty() {
                return Err("a fillet whose corner takes more than one of its edges whole".into());
            }
            out.push((at.clone(), ball.clone()));
            continue;
        };
        let other = (k + 1..balls.len()).find(|&l| !used[l] && balls[l].0.contains(i));
        let (Some(l), Some(along)) = (other, ball.whole) else {
            return Err("a fillet whose corner takes an edge whole with no corner past it".into());
        };
        used[l] = true;
        let (at_l, ball_l) = &balls[l];
        if at_l.iter().any(|j| j != i && tools[*j].is_none()) {
            return Err("a fillet whose corner takes more than one of its edges whole".into());
        }
        let mut pieces = Vec::new();
        let mut edges = Vec::new();
        for (at, ball) in [(at, ball), (at_l, ball_l)] {
            for (j, edge) in at.iter().zip(&ball.edges) {
                if j != i {
                    pieces.push(*j);
                    edges.push(*edge);
                }
            }
        }
        let centre = ball.centre + (ball_l.centre - ball.centre) * 0.5;
        out.push((
            pieces,
            Ball {
                centre,
                radius: ball.radius,
                feet: ball.feet.iter().chain(&ball_l.feet).copied().collect(),
                convex: ball.convex,
                corner: ball.corner + along * (centre - ball.corner).dot(along),
                edges,
                bends_into: ball.bends_into || ball_l.bends_into,
                curved: ball.curved.iter().chain(&ball_l.curved).cloned().collect(),
                toward: match (ball.toward, ball_l.toward) {
                    (None, None) => None,
                    _ => (ball.middle() + ball_l.middle()).unit(),
                },
                whole: Some(along),
            },
        ));
    }
    Ok(out)
}

/// The solution of the 3 × 3 system `a·x = b`, by Cramer's rule; None where `a` is singular.
fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    let scale = a.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    if d.abs() <= 1e-12 * scale.powi(3) {
        return None;
    }
    let mut x = [0.0; 3];
    for (c, xc) in x.iter_mut().enumerate() {
        let mut m = a;
        for r in 0..3 {
            m[r][c] = b[r];
        }
        *xc = det(m) / d;
    }
    Some(x)
}

/// The parallelepiped at `origin` spanned by `w`, its faces planes facing out.
fn parallelepiped(origin: Point3, w: [Vec3; 3]) -> Result<Brep> {
    let w = if w[0].cross(w[1]).dot(w[2]) > 0.0 {
        w
    } else {
        [w[1], w[0], w[2]]
    };
    let mut b = Brep::new();
    let at = |c: [usize; 3]| origin + w[0] * c[0] as f64 + w[1] * c[1] as f64 + w[2] * c[2] as f64;
    let mut vs = HashMap::default();
    for a in 0..2 {
        for bb in 0..2 {
            for c in 0..2 {
                vs.insert([a, bb, c], b.add_vertex(at([a, bb, c])));
            }
        }
    }
    let mut edges: HashMap<([usize; 3], [usize; 3]), EdgeId> = HashMap::default();
    let mut faces = Vec::new();
    for j in 0..3 {
        let (k, l) = ((j + 1) % 3, (j + 2) % 3);
        for s in 0..2 {
            let corner = |u: usize, v: usize| {
                let mut c = [0; 3];
                c[j] = s;
                c[k] = u;
                c[l] = v;
                c
            };
            let mut ring = [corner(0, 0), corner(1, 0), corner(1, 1), corner(0, 1)];
            let mut out = w[k].cross(w[l]);
            if s == 0 {
                ring.reverse();
                out = -out;
            }
            let plane = crate::geom::Plane {
                frame: Frame::new(at(ring[0]), out, w[k])?,
            };
            let surface = Surface::Plane(plane);
            let f = b.add_face(surface.clone(), false, BTreeSet::new());
            let mut specs = Vec::new();
            for q in 0..4 {
                let (p0, p1) = (ring[q], ring[(q + 1) % 4]);
                let key = if p0 < p1 { (p0, p1) } else { (p1, p0) };
                let edge = match edges.get(&key) {
                    Some(&e) => e,
                    None => {
                        let (line, len) = crate::geom::Line::through(at(key.0), at(key.1))
                            .ok_or_else(|| Error::Numerical("a flat parallelepiped".into()))?;
                        let e = b.add_edge(Curve::Line(line), (0.0, len), vs[&key.0], vs[&key.1]);
                        edges.insert(key, e);
                        e
                    }
                };
                specs.push(CoedgeSpec {
                    edge,
                    reversed: key.0 != p0,
                    pcurve: PCurve::Projected {
                        seed: surface.project(at(p0)),
                    },
                });
            }
            b.add_loop(f, specs);
            faces.push(f);
        }
    }
    let shell = b.add_shell(faces);
    b.add_solid(vec![shell]);
    Ok(b)
}

/// The cell between four or more fillets' end sections through a corner ball's centre: the
/// pyramid from the centre along the lines where neighbouring sections meet, out past the corner
/// to a base square to the patch's middle.
fn section_cone(ball: &Ball) -> Result<Brep> {
    let m = ball.middle();
    let frame = Frame::new(ball.centre, m, m.any_perpendicular())?;
    let angle = |d: Vec3| {
        let l = frame.to_local(ball.centre + d);
        l.y.atan2(l.x)
    };
    let mut edges = ball.edges.clone();
    edges.sort_by(|a, b| angle(*a).total_cmp(&angle(*b)));
    let height = 2.0 * ball.corner.dist(ball.centre) + ball.radius;
    let mut points = vec![ball.centre];
    for (k, &a) in edges.iter().enumerate() {
        let b = edges[(k + 1) % edges.len()];
        let d = a.cross(b);
        let d = if d.dot(m) > 0.0 { d } else { -d };
        let along = d.dot(m);
        if along <= tol::ANGULAR * d.norm() {
            return Err(Error::Unsupported(
                "fillets meeting at a corner whose end sections do not close round it".into(),
            ));
        }
        points.push(ball.centre + d * (height / along));
    }
    let n = edges.len() as u32;
    let mut triangles: Vec<[u32; 3]> = (0..n).map(|k| [0, 1 + k, 1 + (k + 1) % n]).collect();
    triangles.extend((1..n - 1).map(|k| [1, 2 + k, 1 + k]));
    // Counter-clockwise seen from outside: the first side faces away from the middle of the base.
    let base = points[1..].iter().fold(Point3::ZERO, |acc, &p| acc + p) * (1.0 / n as f64);
    let out = (points[1] - points[0]).cross(points[2] - points[0]);
    if out.dot(points[0] - base) < 0.0 {
        for t in &mut triangles {
            t.swap(1, 2);
        }
    }
    crate::mesh::solid(&points, &triangles)
}

/// The material the sphere patch takes off a corner where fillets meet: the cell at the sphere's
/// centre bounded by the fillets' end sections, out past the corner, less the ball. Of three, the
/// cell is [`corner_cell`]; of more, all on planes, the cone of the sections ([`section_cone`]).
fn corner_tool(ball: &Ball, feature: &str) -> Result<Brep> {
    let cell = match ball.edges[..] {
        [e0, e1, e2] => corner_cell(ball, [e0, e1, e2], feature)?,
        _ => section_cone(ball)?,
    };
    let corner_name = BTreeSet::from([FaceName::new(feature, "corner")]);
    let solid = renamed(
        ball_about(ball, ball.radius, feature)?,
        "blend",
        &corner_name,
    );
    boolean::difference(&cell, &solid)
}

/// The ball of `radius` about a corner ball's centre, its poles and seam off the patch and so off
/// the cell's part of its sphere; its sphere face named `blend`.
fn ball_about(ball: &Ball, radius: f64, feature: &str) -> Result<Brep> {
    let centre = ball.centre;
    let sphere = ball.surface()?;
    let (axis, seam) = (sphere.frame.z, sphere.frame.x);
    let ball_frame = Frame::new(centre, seam.cross(axis), seam)?;
    let half = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius,
                        start: -PI / 2.0,
                        sweep: PI,
                    },
                    "blend",
                ),
                line(Vec2::new(0.0, radius), Vec2::new(0.0, -radius), "axis"),
            ],
        }],
    };
    sweep::revolve(&half, &ball_frame, centre, axis, TAU, feature)
}

/// The cell a corner's patch closes, where three fillets meet: the cone at the ball's centre that
/// the end sections bound, `edges` their normals each pointing away from the corner, cut off by
/// the faces' tangent planes at the ball's feet ([`Ball::walls`]). That cone is spanned by the
/// lines where two sections meet, running out through the feet; where the sections spread wide,
/// as where a sharp corner stands its ball far back, the cone reaches far past the corner and out
/// of the body, where a concave corner's tool would add material, or into its far side, where a
/// convex one's would take it.
///
/// The material the patch takes off or adds lies within the cone and on each face's material
/// side: a plane's half space, or the inside of a curved face's cylinder, sphere, cone or torus's
/// tube where the face bends away from the material. That side is convex (a tube's where the foot
/// is on its outer half, which holds every ball of the tube there), so it lies within the face's
/// tangent plane at its foot, and the cone within those three planes is bounded and holds it. The
/// cell is the cone within the planes and within each curved face's side: the material itself and,
/// past its faces, a layer as thin as the clearance below, with no allowance for the faces'
/// curvature and no bound on its reach to guess. The planes alone would not do: past a curved face
/// its tangent plane at a foot far round it stands far out, as at a pocket's wall, where a concave
/// corner's tool would add material outside the body. Where a face bends into the material, as a
/// bore's wall does at a convex corner, the material reaches round behind the face, where no side
/// of the face separates it from material the corner must keep: such a corner is refused here
/// (the sewing closes it without a cell).
///
/// Each side is moved a little further out, so the cell shares no face with the body, by as much as
/// moves the point where the three planes meet a tenth of the radius: a sharp corner's planes meet
/// far out for a small move of each. The cone within the planes is the intersection of two
/// parallelepipeds, one spanned along the cone's edges from the centre and one along the planes'
/// edges from where they meet, each just holding the region, found from its vertices, where three
/// of its six planes meet.
fn corner_cell(ball: &Ball, edges: [Vec3; 3], feature: &str) -> Result<Brep> {
    let centre = ball.centre;
    if ball.bends_into {
        return Err(Error::Unsupported(
            "fillets meeting at a corner where a face bends into the material their ball takes \
             off or adds, cut as a tool"
                .into(),
        ));
    }
    let unsupported = || {
        Err(Error::Unsupported(
            "fillets meeting at a corner whose patch's cell the corner's faces do not close".into(),
        ))
    };
    let walls = ball.walls();
    let m = [walls[0].0, walls[1].0, walls[2].0];
    let rows = m.map(|v| [v.x, v.y, v.z]);
    let Some(unit) = solve3(rows, [1.0; 3])
        .map(|x| Vec3::new(x[0], x[1], x[2]).norm())
        .filter(|&n| n > 0.0)
    else {
        return unsupported();
    };
    let clear = 0.1 * ball.radius / unit;
    let offsets = [0, 1, 2].map(|k| m[k].dot(walls[k].1) + clear);
    // Each plane as n·x ≤ b: the sections keep the corner's side of the centre, each wall its
    // material's side, a little past it.
    let planes: Vec<(Vec3, f64)> = edges
        .iter()
        .map(|&e| (e, e.dot(centre)))
        .chain((0..3).map(|k| (m[k], offsets[k])))
        .collect();
    let scale = centre.norm() + ball.corner.norm() + ball.radius;
    let inside = |p: Point3| planes.iter().all(|&(n, b)| n.dot(p) <= b + 1e-9 * scale);
    // Bounded where no direction leaves along the cone without crossing a wall: no edge of the
    // cone of the six planes through the origin lies within all six.
    for a in 0..6 {
        for b in a + 1..6 {
            let Some(d) = planes[a].0.cross(planes[b].0).unit() else {
                continue;
            };
            for d in [d, -d] {
                if planes.iter().all(|&(n, _)| n.dot(d) <= 1e-9) {
                    return unsupported();
                }
            }
        }
    }
    let mut vertices: Vec<Point3> = Vec::new();
    for a in 0..6 {
        for b in a + 1..6 {
            for c in b + 1..6 {
                let row = |k: usize| [planes[k].0.x, planes[k].0.y, planes[k].0.z];
                let Some(x) = solve3(
                    [row(a), row(b), row(c)],
                    [planes[a].1, planes[b].1, planes[c].1],
                ) else {
                    continue;
                };
                let p = Vec3::new(x[0], x[1], x[2]);
                if inside(p) {
                    vertices.push(p);
                }
            }
        }
    }
    if vertices.len() < 4 {
        return unsupported();
    }
    // The parallelepiped at `origin` spanned along the lines where each two of the `normals`'
    // planes through it meet, each running away from the third plane's outside, a quarter again
    // as far as any vertex: it holds the region.
    let spanned = |origin: Point3, normals: [Vec3; 3]| -> Result<Brep> {
        let mut w = [Vec3::ZERO; 3];
        for j in 0..3 {
            let d = normals[(j + 1) % 3].cross(normals[(j + 2) % 3]);
            let d = if d.dot(normals[j]) < 0.0 { d } else { -d };
            let along = |p: Point3| (p - origin).dot(normals[j]) / d.dot(normals[j]);
            let far = vertices.iter().map(|&p| along(p)).fold(0.0f64, f64::max);
            w[j] = d * (1.25 * far.max(ball.radius / d.norm()));
        }
        parallelepiped(origin, w)
    };
    let cone = spanned(centre, edges)?;
    let Some(apex) = solve3(rows, offsets) else {
        return unsupported();
    };
    let within = spanned(Vec3::new(apex[0], apex[1], apex[2]), m)?;
    let mut cell = boolean::intersection(&cone, &within)?;
    // Within each curved face's own material side, as far out as the planes: the planes hold that
    // side, and the cell is then the material and the thin layer past its faces.
    for s in &ball.curved {
        let side = material_side(s, clear, &vertices, ball.radius, feature)?;
        cell = boolean::intersection(&cell, &side)?;
    }
    Ok(cell)
}

/// The solid of the points where the level function ([`level`]) of `s`, a cylinder, sphere, cone
/// or torus, is at most `by`, the side of it the material lies on moved `by` out, over as much of
/// it as holds the points `over` with `margin` to spare; its faces unnamed.
fn material_side(
    s: &Surface,
    by: f64,
    over: &[Point3],
    margin: f64,
    feature: &str,
) -> Result<Brep> {
    // The heights along `frame`'s axis of the points, with the margin.
    let heights = |frame: &Frame| {
        let h = over.iter().map(|&p| (p - frame.origin).dot(frame.z));
        let (lo, hi) = h.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        });
        (lo - margin, hi + margin)
    };
    // The plane of the meridian at `frame.x`, in which `x` runs out from the axis and `y` along it.
    let meridian = |frame: &Frame| Frame::new(frame.origin, frame.x.cross(frame.z), frame.x);
    let unsupported = || {
        Err(Error::Unsupported(
            "a corner on a face whose side moved out closes up".into(),
        ))
    };
    let mut solid = match s {
        Surface::Cylinder(c) => {
            let (h0, h1) = heights(&c.frame);
            let at = Frame::new(c.frame.origin + c.frame.z * h0, c.frame.z, c.frame.x)?;
            let profile = Profile::circle(Vec2::ZERO, 2.0 * (c.radius + by));
            sweep::extrude(&profile, &at, h1 - h0, feature)?
        }
        Surface::Sphere(sp) => crate::primitive::sphere(&sp.frame, sp.radius + by, feature)?,
        // Moved out along its natural normal, a cone keeps its angle, its radius at its frame's
        // origin growing by `by·cos a` as the origin moves `−by·sin a` along the axis; its
        // radius at the height `h` is `radius + h·tan a`, closing to its apex.
        Surface::Cone(c) => {
            let (sa, ca) = c.half_angle.sin_cos();
            let mut frame = c.frame;
            frame.origin = c.frame.origin - c.frame.z * (by * sa);
            let radius = c.radius + by * ca;
            let (mut h0, mut h1) = heights(&frame);
            let at = |h: f64| radius + h * sa / ca;
            let apex = if sa.abs() > 0.0 {
                -radius * ca / sa
            } else {
                f64::NAN
            };
            if at(h0) < 0.0 {
                h0 = apex;
            }
            if at(h1) < 0.0 {
                h1 = apex;
            }
            if h1 - h0 <= tol::LINEAR {
                return unsupported();
            }
            let mut points = vec![Vec2::new(0.0, h0)];
            for h in [h0, h1] {
                if at(h) > tol::LINEAR {
                    points.push(Vec2::new(at(h), h));
                }
            }
            points.push(Vec2::new(0.0, h1));
            let names = vec!["side"; points.len()];
            let profile = Profile::polygon(&points, &names);
            sweep::revolve(
                &profile,
                &meridian(&frame)?,
                frame.origin,
                frame.z,
                TAU,
                feature,
            )?
        }
        Surface::Torus(t) => {
            let minor = t.minor + by;
            if minor >= t.major {
                return unsupported();
            }
            let profile = Profile::circle(Vec2::new(t.major, 0.0), 2.0 * minor);
            sweep::revolve(
                &profile,
                &meridian(&t.frame)?,
                t.frame.origin,
                t.frame.z,
                TAU,
                feature,
            )?
        }
        _ => return unsupported(),
    };
    for f in solid.face_ids().collect::<Vec<_>>() {
        solid.set_face_names(f, BTreeSet::new());
    }
    Ok(solid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean::csi::signed_distance;
    use crate::{check, measure, mesh};

    #[test]
    fn joined_stretches_keep_one_speed_across_the_joint() {
        use crate::geom::BSpline;

        let a = BSpline::new(1, vec![0., 0., 1., 1.], vec![Vec3::ZERO, Vec3::X]).unwrap();
        let b = BSpline::new(
            1,
            vec![0., 0., 1., 2., 2.],
            vec![Vec3::X, Vec3::X * 3., Vec3::X * 5.],
        )
        .unwrap();
        let joined = stretches_joined(&[a, b]).unwrap();
        let velocity = |t| joined.eval_ders(t, 1)[1];
        assert_eq!(velocity(1.0_f64.next_down()), velocity(1.0));
    }

    fn up(z: f64) -> Frame {
        Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
    }

    fn block() -> Brep {
        sweep::extrude(
            &Profile::rect(Vec2::ZERO, 20.0, 20.0),
            &up(0.0),
            10.0,
            "block",
        )
        .unwrap()
    }

    /// A 20 × 20 × 10 block with a ⌀6 hole down its middle, or a ⌀6 boss 4 high on top, its rim
    /// rounded R1, the fillet built round the rolling ball when `rolling`.
    fn rimmed(boss: bool, rolling: bool) -> Brep {
        let circle = Profile::circle(Vec2::ZERO, 6.0);
        let body = if boss {
            let rod = sweep::extrude(&circle, &up(10.0), 4.0, "rod").unwrap();
            boolean::union(&block(), &rod).unwrap()
        } else {
            let rod = sweep::extrude(&circle, &up(0.0), 12.0, "rod").unwrap();
            boolean::difference(&block(), &rod).unwrap()
        };
        force_rolling(rolling);
        let rounded = fillet(&body, &[("rod.side", "block.end")], 1.0, "rim");
        force_rolling(false);
        rounded.unwrap()
    }

    #[test]
    fn edges_given_round_a_pocket_s_floor_are_one_chain_however_their_faces_list_them() {
        // A 10 × 10 × 5 block with a square pocket 3 deep cut into its top, and in that pocket's
        // floor a second pocket, 4 square with its corners rounded 1, 1 deeper. The booleans
        // leave the second pocket's floor edges listing their faces in mixed order: the floor's
        // coedge first on some, the wall's on others. Given as edges, they must still be named
        // the same side first all round, or the rolling ball finds no chain through them. The
        // round, 0.5, adds the section `A = r²(1 − π/4)` along the four straight sides, each 2
        // long, and about each corner's axis a quarter turn of it at `R − x̄` from the axis, its
        // centroid `x̄ = r(5/6 − π/4)/(1 − π/4)` from the wall (Pappus).
        let a = crate::primitive::block(&up(0.0), Vec3::new(10.0, 10.0, 5.0), "a").unwrap();
        let first = crate::primitive::block(
            &Frame::new(Vec3::new(2.0, 2.0, 2.0), Vec3::Z, Vec3::X).unwrap(),
            Vec3::new(6.0, 6.0, 5.0),
            "p",
        )
        .unwrap();
        let body = boolean::difference(&a, &first).unwrap();
        let p = Vec2::new;
        let (r0, half) = (1.0f64, std::f64::consts::FRAC_PI_2);
        let outline = Profile::outline(vec![
            NamedSegment::line(p(5.0, 4.0), p(7.0, 4.0), "w"),
            NamedSegment::arc(p(7.0, 5.0), r0, -half, half, "w"),
            NamedSegment::line(p(8.0, 5.0), p(8.0, 7.0), "w"),
            NamedSegment::arc(p(7.0, 7.0), r0, 0.0, half, "w"),
            NamedSegment::line(p(7.0, 8.0), p(5.0, 8.0), "w"),
            NamedSegment::arc(p(5.0, 7.0), r0, half, half, "w"),
            NamedSegment::line(p(4.0, 7.0), p(4.0, 5.0), "w"),
            NamedSegment::arc(p(5.0, 5.0), r0, 2.0 * half, half, "w"),
        ]);
        let second = sweep::extrude(&outline, &up(1.0), 5.0, "q").unwrap();
        let body = boolean::difference(&body, &second).unwrap();
        let floor: Vec<EdgeId> = body
            .edge_ids()
            .filter(|&e| {
                let x = body.edge(e);
                [x.start, x.end]
                    .iter()
                    .all(|&v| (body.vertex(v).point.z - 1.0).abs() < 1e-9)
            })
            .collect();
        assert_eq!(floor.len(), 8);
        force_rolling(true);
        let out = fillet_edges(&body, &floor, 0.5, "f");
        force_rolling(false);
        let out = out.unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let r = 0.5f64;
        let area = r * r * (1.0 - std::f64::consts::FRAC_PI_4);
        let centroid =
            r * (5.0 / 6.0 - std::f64::consts::FRAC_PI_4) / (1.0 - std::f64::consts::FRAC_PI_4);
        let added = area * (8.0 + 2.0 * std::f64::consts::PI * (r0 - centroid));
        let got = measure::volume(&out) - measure::volume(&body);
        assert!((got - added).abs() < 1e-6, "{got} {added}");
    }

    #[test]
    fn a_tolerance_left_far_from_a_rolled_rim_does_not_stop_it_one_on_the_rim_does() {
        // A 20 × 20 × 10 block with a ⌀6 hole down its middle, its top rim rounded R1 by the
        // rolling ball. A vertex a boolean left with a tolerance of its own, where two solids
        // grazed, is none of the rim's business at the block's far bottom corner, beyond the
        // ball's reach: the rim comes out as it does with none. On the rim itself, it stops it.
        let rod = sweep::extrude(&Profile::circle(Vec2::ZERO, 6.0), &up(0.0), 12.0, "rod").unwrap();
        let body = boolean::difference(&block(), &rod).unwrap();
        let round = |b: &Brep| {
            force_rolling(true);
            let out = fillet(b, &[("rod.side", "block.end")], 1.0, "rim");
            force_rolling(false);
            out
        };
        let plain = round(&body).unwrap();
        let vertex_at = |pick: &dyn Fn(Point3) -> bool| {
            body.vertex_ids()
                .find(|&v| pick(body.vertex(v).point))
                .expect("the vertex")
        };
        let mut far = body.clone();
        let corner = vertex_at(&|p| p.z.abs() < 1e-9 && p.x < -9.0 && p.y < -9.0);
        far.set_vertex_tolerance(corner, 1e-5);
        assert!(far.has_tolerances());
        let out = round(&far).unwrap();
        assert!(check::check(&out).is_empty());
        assert!((measure::volume(&out) - measure::volume(&plain)).abs() < 1e-9);
        let mut near = body.clone();
        let on_rim =
            vertex_at(&|p| (p.z - 10.0).abs() < 1e-9 && (p.x.hypot(p.y) - 3.0).abs() < 1e-9);
        near.set_vertex_tolerance(on_rim, 1e-5);
        assert!(matches!(
            round(&near),
            Err(Error::Unsupported(m)) if m.contains("local tolerances")
        ));
    }

    #[test]
    fn a_rim_rounded_far_from_a_tolerant_corner_keeps_the_corner_s_tolerances() {
        // The block with the ⌀6 hole, one of its upright corner edges 5e-6 off its corner
        // vertices, as a boolean that grazed there may leave it: the edge and both vertices hold
        // a tolerance of 1e-5 of their own, and the block checks only with them. The hole's top
        // rim rounded R1, by the rolling ball and as the exact torus, and the block's top edge at
        // the far side rounded R1 as a cylinder, are none of the corner's business, and each
        // result must keep the corner's tolerances to check: the rolling ball rebuilds the body
        // round its blend, and must carry them.
        let rod = sweep::extrude(&Profile::circle(Vec2::ZERO, 6.0), &up(0.0), 12.0, "rod").unwrap();
        let mut body = boolean::difference(&block(), &rod).unwrap();
        let corner = body
            .edge_ids()
            .find(|&e| {
                let x = body.edge(e);
                let (a, b) = (body.vertex(x.start).point, body.vertex(x.end).point);
                a.x < -9.0 && a.y < -9.0 && b.x < -9.0 && b.y < -9.0
            })
            .expect("the corner edge");
        let x = body.edge(corner).clone();
        let (a, b) = (body.vertex(x.start).point, body.vertex(x.end).point);
        let off = Vec3::new(5e-6, 0.0, 0.0);
        let (line, len) = crate::geom::Line::through(a + off, b + off).unwrap();
        body.recurve_edge(corner, Curve::Line(line), (0.0, len));
        body.set_edge_tolerance(corner, 1e-5);
        body.set_vertex_tolerance(x.start, 1e-5);
        body.set_vertex_tolerance(x.end, 1e-5);
        assert!(check::check(&body).is_empty(), "{:?}", check::check(&body));
        for (pair, rolled) in [
            (("rod.side", "block.end"), true),
            (("rod.side", "block.end"), false),
            (("block.u_max", "block.end"), false),
        ] {
            force_rolling(rolled);
            let out = fillet(&body, &[pair], 1.0, "rim");
            force_rolling(false);
            let out = out.unwrap();
            assert!(
                check::check(&out).is_empty(),
                "{pair:?} rolled {rolled}: {:?}",
                check::check(&out)
            );
            let held = out
                .vertex_ids()
                .filter(|&v| [a, b].iter().any(|p| out.vertex(v).point.dist(*p) < 1e-9))
                .filter(|&v| out.vertex_tolerance(v) == 1e-5)
                .count();
            assert_eq!(held, 2, "{pair:?} rolled {rolled}");
        }
    }

    #[test]
    fn the_rolling_ball_round_a_circular_rim_is_the_exact_torus() {
        // On a circle about both faces' axis the exact blend is a torus; the rolling ball's fitted
        // surface must give the same solid to well within its tenth of the tolerance.
        for boss in [false, true] {
            let exact = rimmed(boss, false);
            let rolled = rimmed(boss, true);
            assert!(check::check(&rolled).is_empty());
            let (a, b) = (measure::volume(&exact), measure::volume(&rolled));
            assert!(
                (a - b).abs() < 1e-9 * a,
                "boss {boss}: torus {a}, rolling ball {b}"
            );
            let (a, b) = (measure::area(&exact), measure::area(&rolled));
            assert!(
                (a - b).abs() < 1e-9 * a,
                "boss {boss}: torus area {a}, rolling ball {b}"
            );
            assert_eq!(exact.face_count(), rolled.face_count());
        }
    }

    #[test]
    fn a_chamfer_swept_square_to_a_circular_rim_is_the_exact_cone() {
        // On a circle about both faces' axis the exact chamfer is a cone; the bevel swept square
        // to the chain and fitted must give the same solid to well within its tenth of the
        // tolerance, a hole's rim and a boss's foot alike, of one distance or two.
        let rim = |boss: bool, setback: [f64; 2], rolling: bool| {
            let circle = Profile::circle(Vec2::ZERO, 6.0);
            let body = if boss {
                let rod = sweep::extrude(&circle, &up(10.0), 4.0, "rod").unwrap();
                boolean::union(&block(), &rod).unwrap()
            } else {
                let rod = sweep::extrude(&circle, &up(0.0), 12.0, "rod").unwrap();
                boolean::difference(&block(), &rod).unwrap()
            };
            let pair = EdgeName {
                a: "rod.side",
                b: "block.end",
                exact: false,
            };
            force_rolling(rolling);
            let out = chamfer_two_named(&body, &[pair], setback[0], setback[1], "c");
            force_rolling(false);
            out.unwrap()
        };
        for boss in [false, true] {
            for setback in [[1.0, 1.0], [0.5, 1.5]] {
                let exact = rim(boss, setback, false);
                let swept = rim(boss, setback, true);
                assert!(check::check(&swept).is_empty());
                let (a, b) = (measure::volume(&exact), measure::volume(&swept));
                assert!(
                    (a - b).abs() < 1e-11 * a,
                    "boss {boss}: cone {a}, swept {b}"
                );
                let (a, b) = (measure::area(&exact), measure::area(&swept));
                assert!(
                    (a - b).abs() < 1e-11 * a,
                    "boss {boss}: cone area {a}, swept {b}"
                );
                assert_eq!(exact.face_count(), swept.face_count());
            }
        }
    }

    #[test]
    fn a_chamfer_of_a_distance_and_an_angle_swept_round_a_circular_rim_is_the_exact_cone() {
        // On a circle about both faces' axis the exact chamfer of a distance and an angle is a
        // cone, worked in the one section from the faces' traces there; the bevel swept square to
        // the chain, found afresh in each plane, must give the same solid to well within its
        // tenth of the tolerance. A hole's rim in a block's top and a boss's foot on a dome of
        // radius 25, whose trace in every such plane is a circle, so the bevel leaves a curved
        // trace there; set back on either face.
        let dome = || {
            let p = Vec2::new;
            let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
            let outline = Profile::outline(vec![
                NamedSegment::line(p(0.0, 0.0), p(20.0, 0.0), "bottom"),
                NamedSegment::line(p(20.0, 0.0), p(20.0, 5.0), "rim"),
                NamedSegment::arc(
                    p(0.0, -10.0),
                    25.0,
                    0.75f64.atan(),
                    FRAC_PI_2 - 0.75f64.atan(),
                    "crown",
                ),
                NamedSegment::line(p(0.0, 15.0), p(0.0, 0.0), "axis"),
            ]);
            sweep::revolve(&outline, &plane, Vec3::ZERO, Vec3::Z, TAU, "disc").unwrap()
        };
        let circle = Profile::circle(Vec2::ZERO, 6.0);
        let bodies = [
            (
                boolean::difference(
                    &block(),
                    &sweep::extrude(&circle, &up(0.0), 12.0, "rod").unwrap(),
                )
                .unwrap(),
                "block.end",
            ),
            (
                boolean::union(
                    &dome(),
                    &sweep::extrude(&circle, &up(5.0), 20.0, "rod").unwrap(),
                )
                .unwrap(),
                "disc.crown",
            ),
        ];
        for (body, flat) in &bodies {
            let pair = EdgeName {
                a: "rod.side",
                b: flat,
                exact: false,
            };
            let rim = picked_edges(body, &pair).unwrap()[0];
            for (on, angle) in [("rod.side", 0.9), (*flat, 0.7)] {
                let first = faces_named(body, on).into_iter().next().unwrap();
                let made = |rolling: bool| {
                    force_rolling(rolling);
                    let out = chamfer_distance_angle(body, rim, first, 1.0, angle, "c");
                    force_rolling(false);
                    out.unwrap()
                };
                let (exact, swept) = (made(false), made(true));
                assert!(check::check(&swept).is_empty());
                let (a, b) = (measure::volume(&exact), measure::volume(&swept));
                assert!(
                    (a - b).abs() < 1e-11 * a,
                    "{flat} on {on}: cone {a}, swept {b}"
                );
                let (a, b) = (measure::area(&exact), measure::area(&swept));
                assert!(
                    (a - b).abs() < 1e-11 * a,
                    "{flat} on {on}: cone area {a}, swept {b}"
                );
                assert_eq!(exact.face_count(), swept.face_count());
            }
        }
    }

    /// Every edge of each patch is smooth: the patch and the face across it share a normal there.
    fn assert_tangent_all_round(b: &Brep, patches: &[FaceId]) {
        let normal = |f: FaceId, p: Vec3| {
            let s = &b.face(f).surface;
            let uv = s.project(p);
            let n = s.normal(uv.x, uv.y);
            if b.face(f).reversed { -n } else { n }
        };
        for &f in patches {
            for &lp in &b.face(f).loops {
                for &c in &b.lp(lp).coedges {
                    let e = b.coedge(c).edge;
                    let x = b.edge(e);
                    let Some(curve) = &x.curve else { continue };
                    let other = b
                        .coedge_ids()
                        .find(|&o| o != c && b.coedge(o).edge == e)
                        .map(|o| b.coedge_face(o))
                        .expect("every edge has two faces");
                    for i in 1..34 {
                        let t = x.range.0 + (x.range.1 - x.range.0) * i as f64 / 34.0;
                        let p = curve.eval(t);
                        let angle = normal(f, p).cross(normal(other, p)).norm();
                        assert!(angle < 1e-9, "a crease of {angle} rad at {p:?}");
                        assert!(normal(f, p).dot(normal(other, p)) > 0.0);
                    }
                }
            }
        }
    }

    #[test]
    fn four_fillets_alternating_round_a_saddle_close_with_a_patch_tangent_to_each() {
        // A 10 × 10 × 5 boss stands on the block's top, overhanging its +x side by 5. At each end
        // of the overhang's underside edge the boss's side and the block's front cross the z = 10
        // plane, each line turning from concave to convex there: two saddles, mirror images.
        // Filleted R1 all round, each fillet stops a radius short of the saddle, square on the
        // cube about it, and inside the cube the convex fillets run on to the patch. Outside the
        // cubes the fillets cancel, 16 of concave edge against 16 of convex, so the part changes
        // by the two corners alone, each holding the filleted corner where the cube held 4.
        let boss = Profile::rect(Vec2::new(10.0, 0.0), 10.0, 10.0);
        let boss = sweep::extrude(&boss, &up(10.0), 5.0, "o").unwrap();
        let body = boolean::union(&block(), &boss).unwrap();
        let edges = [
            ("o.v_max", "o.start"),
            ("o.v_min", "o.start"),
            ("block.u_max", "block.end"),
            ("block.end", "o.v_max"),
            ("block.end", "o.v_min"),
            ("o.start", "block.u_max"),
        ]
        .map(|(a, b)| EdgeName { a, b, exact: true });
        let b = fillet_named(&body, &edges, 1.0, "f").unwrap();
        assert!(check::check(&b).is_empty());
        let fine = mesh::MeshOptions {
            linear: 0.01,
            angular: 0.2,
        };
        let tris = mesh::tessellate(&b, &fine).unwrap();
        let solid = b.solid_ids().next().unwrap();
        assert!(mesh::report(&b, &tris, solid).watertight());
        let corner = measure::volume(&saddle_corner(1.0).unwrap());
        let want = 4500.0 + 2.0 * (corner - 4.0);
        let got = measure::volume(&b);
        assert!((got - want).abs() < 1e-9 * want, "volume {got} for {want}");
        let of = |kind: &str| {
            b.face_ids()
                .filter(|&f| b.face(f).surface.kind() == kind)
                .count()
        };
        assert_eq!((of("plane"), of("cylinder"), of("nurbs")), (12, 7, 2));
        let patches: Vec<_> = b
            .face_ids()
            .filter(|&f| b.face(f).surface.kind() == "nurbs")
            .collect();
        assert_tangent_all_round(&b, &patches);
        for &f in &patches {
            // Each patch carries all four fillets' names, the underside edge's among them.
            assert_eq!(b.face(f).names.len(), 4);
            assert!(b.face(f).names.iter().any(|n| n.face == "round_5"));
        }
    }

    #[test]
    fn a_rounds_side_faces_lie_on_the_faces_its_edge_joins() {
        // A box 40 × 30 × 20 rounded at radius 5 where its top meets its y = 0 side: the tool's
        // two flat sides, 5 by 40 each, lie on the top and on that side.
        let body = sweep::extrude(
            &Profile::rect(Vec2::new(20.0, 15.0), 40.0, 30.0),
            &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            20.0,
            "box",
        )
        .unwrap();
        let pairs = Pairs(
            &by_surface(&[("box.end", "box.v_min")]),
            CHAIN_ANGLE,
            Rims::RIDE,
            Corner::Either,
        );
        let picked = pick(&body, pairs, &Skip::default(), true).unwrap();
        let s = section(&body, &picked[0]).unwrap();
        let o = outline(&s, Kind::Fillet { radius: 5.0 }).unwrap();
        let tool = piece(&s, &o, [End::Exact; 2], [0.0; 2], "f").unwrap();
        let tool = marked(tool, 0, &BTreeSet::new());
        let (tool, facts) = sides_on_body(tool, &body, &picked, &body);
        assert!(tool.face_ids().all(|f| tool.face(f).names.is_empty()));
        let faces: BTreeSet<FaceId> = facts.on_face.iter().map(|f| f.face).collect();
        assert_eq!(faces, BTreeSet::from(picked[0].faces));
        // Each side is a rectangle: four edges on its face.
        assert_eq!(facts.on_face.len(), 8);
        for f in &facts.on_face {
            let edge = tool.edge(f.edge);
            let c = edge.curve.as_ref().unwrap();
            for t in [edge.range.0, edge.range.1] {
                let d = signed_distance(&body.face(f.face).surface, c.eval(t));
                assert!(d.abs() <= tol::LINEAR, "{d}");
            }
        }
    }

    #[test]
    fn the_end_of_a_threaded_core_chamfers_through_the_strip_its_thread_leaves() {
        // A bolt's shank turned to radius 4 for 10, then a core of radius 3.264 to 52, a 60°
        // thread ridge of pitch 1.2 joined on the core for 32 turns: the core's face left between
        // the turns winds round it, and a chamfer of 0.36 at its end cuts that face.
        use crate::sweep::{Helix, helix};
        let seg = |segment, name: &str| NamedSegment::new(segment, name);
        let line = |a: [f64; 2], b: [f64; 2], name: &str| {
            seg(
                Segment::Line {
                    a: Vec2::new(a[0], a[1]),
                    b: Vec2::new(b[0], b[1]),
                },
                name,
            )
        };
        let (major, pitch): (f64, f64) = (4.0, 1.2);
        let minor = major - 0.6134 * pitch;
        let shank = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    line([0.0, 0.0], [major, 0.0], "bottom"),
                    line([major, 0.0], [major, 10.0], "plain"),
                    line([major, 10.0], [minor, 10.0], "step"),
                    line([minor, 10.0], [minor, 52.0], "core"),
                    line([minor, 52.0], [0.0, 52.0], "top"),
                    line([0.0, 52.0], [0.0, 0.0], "axis"),
                ],
            }],
        };
        let meridian = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let shank = sweep::revolve(&shank, &meridian, Vec3::ZERO, Vec3::Z, TAU, "shank").unwrap();
        let root = minor - 0.1 * pitch;
        let half = |x: f64| (major - x) * (PI / 6.0).tan();
        let span = 2.0 * half(root);
        let z0 = 10.0 + 0.5 * pitch + span / 2.0;
        let turns = ((52.0 - 10.0 - span - 1.5 * pitch) / pitch).floor();
        let ridge = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    line([root, z0 - half(root)], [major, z0], "a"),
                    line([major, z0], [root, z0 + half(root)], "b"),
                    line([root, z0 + half(root)], [root, z0 - half(root)], "c"),
                ],
            }],
        };
        let motion = Helix {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            rise: pitch / TAU,
            sign: 1.0,
        };
        let ridge = helix(&ridge, &meridian, &motion, turns * TAU, "hel").unwrap();
        let bolt = crate::boolean::union(&shank, &ridge).unwrap();
        let out = chamfer(&bolt, &[("shank.top", "shank.core")], 0.36, "cha").unwrap();
        assert!(check::check(&out).is_empty());
        let cut = 0.36 * 0.36 / 2.0 * TAU * (minor - 0.12);
        let got = crate::measure::volume(&out);
        let want = crate::measure::volume(&bolt) - cut;
        assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
    }

    #[test]
    fn a_round_in_the_inside_corner_of_a_union_fills_it() {
        // A plate 4 thick standing on a base 4 thick, both 20 deep: their union is an L, and a
        // round of 3 where the plate's side meets the base's top adds (1 − π/4)·9·20.
        let block = |o: Vec3, w: f64, h: f64, name: &str| {
            sweep::extrude(
                &Profile::rect(Vec2::new(w / 2.0, 10.0), w, 20.0),
                &Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
                h,
                name,
            )
            .unwrap()
        };
        let base = block(Vec3::ZERO, 30.0, 4.0, "base");
        let plate = block(Vec3::new(0.0, 0.0, 4.0), 4.0, 30.0, "plate");
        let l = crate::boolean::union(&base, &plate).unwrap();
        let out = fillet(&l, &[("base.end", "plate.u_max")], 3.0, "fil").unwrap();
        assert!(check::check(&out).is_empty());
        let want = 30.0 * 20.0 * 4.0 + 4.0 * 20.0 * 30.0 + (1.0 - PI / 4.0) * 9.0 * 20.0;
        let got = crate::measure::volume(&out);
        assert!((got - want).abs() < 1e-6, "{got} against {want}");
    }

    #[test]
    fn rounds_of_both_top_edges_must_fit_the_top_between_them() {
        // A box 40 × 30 × 20: its top's two long edges are 30 apart, so rounds of 14.9 leave a
        // strip of top between them, and rounds of 15.1 would cut into each other.
        let body = sweep::extrude(
            &Profile::rect(Vec2::new(20.0, 15.0), 40.0, 30.0),
            &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            20.0,
            "box",
        )
        .unwrap();
        let edges = [("box.end", "box.v_min"), ("box.end", "box.v_max")];
        let out = fillet(&body, &edges, 14.9, "fil").unwrap();
        assert!(check::check(&out).is_empty());
        assert!(fillet(&body, &edges, 15.1, "fil").is_err());
        // Rounds of 14.9999 leave a strip 0.0002 wide: where each meets it, the boundary is smooth
        // and faces up, though the other round's cylinder passes within a hair of the point.
        let out = fillet(&body, &edges, 14.9999, "fil").unwrap();
        let joint = Point3::new(20.0, 14.9999, 20.0);
        let n = crate::measure::normal_at(&out, joint, 10.0 * tol::LINEAR).unwrap();
        assert!((n - Vec3::Z).norm() < 1e-9, "{n:?}");
    }

    #[test]
    fn a_round_against_a_torus_about_its_edge_s_axis_is_an_exact_torus() {
        // A torus section R20 r5, its tube from 0° to 90°, turned whole, and its outer rim (where
        // the tube meets the flat underside square) rounded R1. Every half plane through the axis
        // cuts the same corner, between the line z = 0 and the tube's circle about (20, 0), so the
        // round is the torus swept by the R1 circle tangent to both: its centre is 1 above the line
        // and 5 − 1 from the tube's centre, at ρ = 20 + √15.
        let seg = |segment, name: &str| NamedSegment::new(segment, name);
        let profile = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    seg(
                        Segment::Line {
                            a: Vec2::new(20.0, 0.0),
                            b: Vec2::new(25.0, 0.0),
                        },
                        "bottom",
                    ),
                    seg(
                        Segment::Arc {
                            center: Vec2::new(20.0, 0.0),
                            radius: 5.0,
                            start: 0.0,
                            sweep: std::f64::consts::FRAC_PI_2,
                        },
                        "tube",
                    ),
                    seg(
                        Segment::Line {
                            a: Vec2::new(20.0, 5.0),
                            b: Vec2::new(20.0, 0.0),
                        },
                        "inner",
                    ),
                ],
            }],
        };
        let frame = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let body = sweep::revolve(&profile, &frame, Vec3::ZERO, Vec3::Z, TAU, "rv").unwrap();
        let out = fillet(&body, &[("rv.bottom", "rv.tube")], 1.0, "fil").unwrap();
        assert!(check::check(&out).is_empty());
        let rounds: Vec<&Surface> = out
            .face_ids()
            .filter(|&f| has_name(&out, f, "fil.round_0"))
            .map(|f| &out.face(f).surface)
            .collect();
        assert_eq!(rounds.len(), 1);
        let Surface::Torus(t) = rounds[0] else {
            panic!("the round is {}", rounds[0].a_kind());
        };
        assert!(
            (t.major - (20.0 + 15f64.sqrt())).abs() < 1e-12,
            "{}",
            t.major
        );
        assert!((t.minor - 1.0).abs() < 1e-12);
        assert!((t.frame.origin.z - 1.0).abs() < 1e-12);
    }

    #[test]
    fn every_edge_of_a_slanted_parallelepiped_rounds_to_its_inner_box_grown() {
        // Spanned by (8, 0, 0), (0, 4, 0) and (8, 5, 3): one corner's normals spread more than a
        // quarter turn from their sum. Rounding every edge by r leaves the parallelepiped whose
        // faces stand r in, spanned by w_i·(1 − 2r/h_i) for the width h_i across each pair of faces,
        // grown by r (Steiner): V' + S'r + M'r² + 4πr³/3, where the four edges along w_i turn through
        // a whole turn between them, so M' = π·Σ|w_i'|.
        let w = [
            Vec3::new(8.0, 0.0, 0.0),
            Vec3::new(0.0, 4.0, 0.0),
            Vec3::new(8.0, 5.0, 3.0),
        ];
        assert_inner_box_grown(w);
        // The inward corner displacement at w0 + w2 now projects
        // backwards along w1, so no positive cutback closes this strip.
        assert_inner_box_grown([w[0], Vec3::new(1., 4., 0.), Vec3::new(8., 6., 3.)]);
    }

    fn assert_inner_box_grown(w: [Vec3; 3]) {
        let body = parallelepiped(Vec3::ZERO, w).unwrap();
        let r = 0.5;
        let volume = w[0].cross(w[1]).dot(w[2]).abs();
        let inner: Vec<Vec3> = (0..3)
            .map(|i| {
                let h = volume / w[(i + 1) % 3].cross(w[(i + 2) % 3]).norm();
                w[i] * (1.0 - 2.0 * r / h)
            })
            .collect();
        let v_in = inner[0].cross(inner[1]).dot(inner[2]).abs();
        let s_in: f64 = (0..3)
            .map(|i| 2.0 * inner[(i + 1) % 3].cross(inner[(i + 2) % 3]).norm())
            .sum();
        let m_in = PI * inner.iter().map(|x| x.norm()).sum::<f64>();
        let edges: Vec<EdgeId> = body.edge_ids().collect();
        let out = fillet_edges(&body, &edges, r, "f").unwrap();
        assert!(check::check(&out).is_empty());
        let want_v = v_in + s_in * r + m_in * r * r + 4.0 * PI * r.powi(3) / 3.0;
        let want_a = s_in + 2.0 * m_in * r + 4.0 * PI * r * r;
        let (v, a) = (measure::volume(&out), measure::area(&out));
        assert!(
            (v - want_v).abs() < 1e-9 * want_v,
            "volume {v} against {want_v}"
        );
        assert!(
            (a - want_a).abs() < 1e-9 * want_a,
            "area {a} against {want_a}"
        );
    }

    fn plane_at(origin: Vec3, normal: Vec3) -> Surface {
        Surface::Plane(crate::geom::Plane {
            frame: Frame::new(origin, normal, normal.any_perpendicular()).unwrap(),
        })
    }

    fn upright_cylinder(x: f64, y: f64, radius: f64) -> Surface {
        Surface::Cylinder(crate::geom::Cylinder {
            frame: Frame::new(Vec3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap(),
            radius,
        })
    }

    /// Both ways to the centre, the closed form and Newton's method, against `want`.
    fn assert_meet(s: [&Surface; 3], offsets: [f64; 3], corner: Vec3, want: Vec3) {
        let closed = offsets_meet(s, offsets, corner, 1.0).unwrap();
        let newton = offsets_meet_near(s, offsets, corner, 1.0).unwrap();
        for (how, p) in [("closed form", closed), ("Newton", newton)] {
            assert!(
                p.dist(want) < 1e-13 * want.norm(),
                "{how}: {p:?} against {want:?}"
            );
        }
    }

    #[test]
    fn a_corner_ball_s_centre_is_where_the_offset_faces_meet() {
        let r: f64 = 1.0;
        let (floor, wall) = (plane_at(Vec3::ZERO, Vec3::Z), plane_at(Vec3::ZERO, Vec3::Y));
        // Two planes and a cylinder: x² + r² = (5 − r)² on the line y = z = r.
        let round = upright_cylinder(0.0, 0.0, 5.0);
        let want = Vec3::new(((5.0 - r).powi(2) - r * r).sqrt(), r, r);
        let corner = Vec3::new(5.0, 0.0, 0.0);
        assert_meet([&floor, &wall, &round], [r, r, -r], corner, want);
        // A plane and two cylinders square to it: the circles of radius 5 − r about (±3, 0)
        // cross at (0, √((5 − r)² − 9)).
        let left = upright_cylinder(-3.0, 0.0, 5.0);
        let right = upright_cylinder(3.0, 0.0, 5.0);
        let want = Vec3::new(0.0, ((5.0 - r).powi(2) - 9.0).sqrt(), r);
        let corner = Vec3::new(0.0, 4.0, 0.0);
        assert_meet([&left, &floor, &right], [-r, r, -r], corner, want);
        // Two planes and a cone of half angle a, radius 5 at height 0: on the line y = z = r its
        // offset is where (ρ − 5)·cos a − r·sin a = −r.
        let a: f64 = 0.3;
        let cone = Surface::Cone(crate::geom::Cone {
            frame: Frame::WORLD,
            radius: 5.0,
            half_angle: a,
        });
        let rho = 5.0 + (r * a.sin() - r) / a.cos();
        let want = Vec3::new((rho * rho - r * r).sqrt(), r, r);
        let corner = Vec3::new(5.0, 0.0, 0.0);
        assert_meet([&cone, &floor, &wall], [-r, r, r], corner, want);
        // Two planes and a torus, by Newton's method alone: major radius 10 and minor 2, its
        // offset tube of radius 2 − r crossed at the height h = 0.6, where (ρ − 10)² = 1 − h².
        let torus = Surface::Torus(crate::geom::Torus {
            frame: Frame::WORLD,
            major: 10.0,
            minor: 2.0,
        });
        let h = 0.6;
        let rho: f64 = 10.0 + (1.0f64 - h * h).sqrt();
        let want = Vec3::new((rho * rho - r * r).sqrt(), r, h);
        let corner = Vec3::new(12.0, 0.0, 0.0);
        let p = offsets_meet([&floor, &wall, &torus], [h, r, -r], corner, r).unwrap();
        assert!(p.dist(want) < 1e-13 * want.norm(), "{p:?} against {want:?}");
        // No point stands 2 in from a cylinder of radius 1.
        let thin = upright_cylinder(0.0, 0.0, 1.0);
        let corner = Vec3::new(1.0, 0.0, 0.0);
        let s = [&floor, &wall, &thin];
        assert!(offsets_meet(s, [r, r, -2.0], corner, 2.0).is_none());
        assert!(offsets_meet_near(s, [r, r, -2.0], corner, 2.0).is_none());
    }

    #[test]
    fn a_half_cylinder_s_curved_corners_cut_as_tools_as_they_sew() {
        // Every edge of a half cylinder of radius 5 and length 10 rounded 1, from its tools alone
        // and sewn: the prism over the segment of the disc of radius 4 on y ≥ 1, 8 long, grown by
        // 1 (Steiner), as the integration test in `tests/curved_corners.rs` derives it.
        let half = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::new(
                        Segment::Arc {
                            center: Vec2::ZERO,
                            radius: 5.0,
                            start: 0.0,
                            sweep: PI,
                        },
                        "round",
                    ),
                    line(Vec2::new(-5.0, 0.0), Vec2::new(5.0, 0.0), "flat"),
                ],
            }],
        };
        let body = sweep::extrude(&half, &up(0.0), 10.0, "h").unwrap();
        let edges: Vec<EdgeId> = body.edge_ids().collect();
        let (r, rho, length) = (1.0, 4.0f64, 8.0);
        let theta = 2.0 * (r / rho).acos();
        let a = rho * rho * (theta - theta.sin()) / 2.0;
        let p = rho * theta + 2.0 * (rho * rho - r * r).sqrt();
        let (s, m) = (2.0 * a + p * length, PI * length + PI * p / 2.0);
        let want_v = a * length + s * r + m * r * r + 4.0 * PI * r.powi(3) / 3.0;
        let want_a = s + 2.0 * m * r + 4.0 * PI * r * r;
        for method in [Method::Tools, Method::Sewn] {
            FORCE.set(Some(method));
            let out = fillet_edges(&body, &edges, r, "f");
            FORCE.set(None);
            let out = out.unwrap();
            assert!(check::check(&out).is_empty(), "{method:?}");
            let (v, a) = (measure::volume(&out), measure::area(&out));
            assert!(
                (v - want_v).abs() < 1e-9 * want_v,
                "{method:?}: volume {v} against {want_v}"
            );
            assert!(
                (a - want_a).abs() < 1e-9 * want_a,
                "{method:?}: area {a} against {want_a}"
            );
            let spheres = out
                .face_ids()
                .filter(|&f| matches!(out.face(f).surface, Surface::Sphere(_)))
                .count();
            assert_eq!(spheres, 4, "{method:?}");
        }
    }
    #[test]
    fn a_convex_corner_on_a_bore_sews_and_is_not_cut() {
        // A block 20 × 20 × 10 with a bore of radius 4 through its side y = −10, every edge of
        // the notch rounded: at each of its four corners the bore's wall, concave, bends into the
        // material the corner's patch takes off, which reaches past the wall's tangent plane and
        // round behind it, where no plane separates it from material the corner keeps. The tools
        // refuse such a corner; the sewing, which needs no cell, closes it with its patch.
        let block = sweep::extrude(
            &Profile::rect(Vec2::ZERO, 20.0, 20.0),
            &up(0.0),
            10.0,
            "block",
        )
        .unwrap();
        let rod = sweep::extrude(
            &Profile::circle(Vec2::new(0.0, -10.0), 8.0),
            &up(-1.0),
            12.0,
            "rod",
        )
        .unwrap();
        let body = boolean::difference(&block, &rod).unwrap();
        let pairs = [
            ("rod.side", "block.end"),
            ("rod.side", "block.start"),
            ("rod.side", "block.v_min"),
            ("block.v_min", "block.end"),
            ("block.v_min", "block.start"),
        ];
        for r in [0.5, 2.0] {
            FORCE.set(Some(Method::Tools));
            let cut = fillet(&body, &pairs, r, "f");
            FORCE.set(None);
            assert!(
                matches!(&cut, Err(Error::Unsupported(why)) if why.contains("bends into")),
                "{:?}",
                cut.map(|b| measure::volume(&b))
            );
            let out = fillet(&body, &pairs, r, "f").unwrap();
            assert!(check::check(&out).is_empty());
            let spheres = out
                .face_ids()
                .filter(|&f| matches!(out.face(f).surface, Surface::Sphere(_)))
                .count();
            assert_eq!(spheres, 4);
        }
    }
}
