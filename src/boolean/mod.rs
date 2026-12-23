//! Boolean union, difference and intersection of solids, and imprinting parts that touch.
//!
//! The steps, each in its own module:
//!
//! 1. Every edge of one solid is intersected with every face of the other (`csi`), coplanar edges
//!    with each other, and every face pair's surfaces with each other (`ssi`, `march`). Each
//!    meeting point becomes a vertex, shared by every curve through it.
//! 2. Every edge and intersection curve is split at every vertex on it, and an edge lying on a face
//!    of the other solid cuts it. Pieces that run along each other are one edge, so both faces of
//!    every edge use the same one.
//! 3. Each face is split by the intersection pieces inside it, and by the boundary of any face of
//!    the other solid that lies on its surface (`arrange`).
//! 4. Each piece of face is classified inside, outside, or on the other solid (`classify`); the
//!    operation selects pieces, and `sew` joins them, merges faces on one surface, and checks the
//!    result.

pub(crate) mod arrange;
pub(crate) mod classify;
mod contact;
pub(crate) mod csi;
pub(crate) mod domain;
pub(crate) mod fold;
mod hulls;
mod imprint;
pub(crate) mod march;
mod near;
pub(crate) mod pierce;
mod plane;
mod same;
pub(crate) mod sew;
pub(crate) mod simplify;
mod snap;
mod split_faces;
pub(crate) mod ssi;
pub(crate) mod twins;
mod unify;

pub use imprint::{Contact, Glue, Imprinted, imprint, imprint_within};
pub use plane::{half_space, split};
pub use split_faces::{SplitFaces, split_faces};
pub use ssi::same_domain;
pub use unify::unify;
pub(crate) use unify::unify_in;

use crate::hash::{HashMap, HashSet};
use std::collections::BTreeSet;
use std::f64::consts::PI;
use std::rc::Rc;

use self::{
    domain::{Domain, Sampler, Trim, UvMap, Where},
    fold::Part,
    sew::{OutFace, PieceGeom},
    ssi::Ssi,
};
use crate::{
    Error, Result,
    check::coedge_params,
    ctx::{Ctx, Stage},
    geom::{Curve, Surface},
    math::{Aabb, Frame, Point3, Vec2, Vec3},
    measure,
    mesh::bvh::Bvh,
    tol,
    topo::{
        Brep, CoedgeId, CoedgeSpec, EdgeId, FaceId, FaceName, Facts, OnFace, PCurve, ShellId,
        SolidId, VertexId,
    },
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Union,
    Difference,
    Intersection,
}

pub fn union(a: &Brep, b: &Brep) -> Result<Brep> {
    twins::union(&Ctx::NONE, a, b)
}

/// `a` with `b` taken away.
pub fn difference(a: &Brep, b: &Brep) -> Result<Brep> {
    twins::difference(&Ctx::NONE, a, b)
}

pub fn intersection(a: &Brep, b: &Brep) -> Result<Brep> {
    twins::intersection(&Ctx::NONE, a, b)
}

/// The operands sorted into groups whose members' boxes are apart from each other, each operand
/// by its place in `parts`. Solids whose boxes are apart share no point, so a group in one arena
/// is its own union, and one boolean combines the whole group with another solid.
pub fn apart_groups(parts: &[&Brep]) -> Vec<Vec<usize>> {
    let boxes: Vec<Aabb> = parts
        .iter()
        .map(|p| padded(&measure::bbox(p), tol::LINEAR))
        .collect();
    let meet = |a: &Aabb, b: &Aabb| {
        (0..3).all(|k| a.min.to_array()[k] <= b.max.to_array()[k])
            && (0..3).all(|k| b.min.to_array()[k] <= a.max.to_array()[k])
    };
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for (i, bx) in boxes.iter().enumerate() {
        if bx.is_empty() {
            continue;
        }
        match groups
            .iter_mut()
            .find(|g| g.iter().all(|&j| !meet(bx, &boxes[j])))
        {
            Some(g) => g.push(i),
            None => groups.push(vec![i]),
        }
    }
    groups
}

/// One arena holding every solid of the operands named.
fn gathered(parts: &[&Brep], group: &[usize]) -> Brep {
    let mut out = Brep::new();
    for &i in group {
        out.append(parts[i]);
    }
    out
}

/// The union of every operand. Operands apart from each other are gathered and combined in one
/// boolean, so a pattern costs as many booleans as its overlaps need, not one for each solid.
pub fn union_all(parts: &[&Brep]) -> Result<Brep> {
    twins::union_all(&Ctx::NONE, parts)
}

/// `target` with every tool taken away. Tools apart from each other are gathered and cut in one
/// boolean, so a drilled pattern costs as many booleans as its overlaps need, not one for each
/// hole.
pub fn difference_all(target: &Brep, tools: &[&Brep]) -> Result<Brep> {
    twins::difference_all(&Ctx::NONE, target, tools)
}

/// Combines every solid of `a` with every solid of `b`. The result passes [`crate::check`], or the
/// operation returns [`Error::InvalidResult`]. Pieces of the result that touch, along a curve or at
/// a point, are one solid: the curve an edge four faces use, the point a vertex two fans meet at.
/// A result with no material, such as a solid minus itself or the common
/// part of disjoint solids, is an empty arena: no solids, which callers must check for.
pub fn boolean(a: &Brep, b: &Brep, op: Op) -> Result<Brep> {
    twins::boolean(&Ctx::NONE, a, b, op)
}

/// [`boolean`], taking `facts` the caller's construction makes true instead of computing them. A
/// fact that does not hold is [`Error::InvalidInput`]. Facts name the inputs' own ids; where some
/// solids pass through untouched, the facts about the rest follow them into the copies combined.
pub(crate) fn boolean_with(a: &Brep, b: &Brep, op: Op, facts: &Facts) -> Result<Brep> {
    boolean_in(&Ctx::NONE, a, b, op, facts)
}

/// [`boolean_with`] under `ctx`.
pub(crate) fn boolean_in(ctx: &Ctx, a: &Brep, b: &Brep, op: Op, facts: &Facts) -> Result<Brep> {
    let known = Known {
        facts: facts.clone(),
        ..Default::default()
    };
    boolean_known(ctx, a, b, op, &known)
}

/// Faces `faces[0]` of input 0 and `faces[1]` of input 1 meet along `curves`, each over its
/// range, and at `points`, and nowhere else: the whole meeting of their surfaces about the two
/// faces, as the operation built it. Where a trace would leave to rounding how two surfaces meet
/// where they touch, as one fitted to a shape the operation knows exactly does, the operation gives
/// the meeting from that shape instead. The boolean checks that each curve and point lies on both
/// faces' surfaces.
#[derive(Clone, Debug)]
pub(crate) struct FaceCut {
    pub faces: [FaceId; 2],
    pub curves: Vec<(Curve, (f64, f64))>,
    pub points: Vec<Point3>,
}

/// Faces `faces[0]` of input 0 and `faces[1]` of input 1 touch where `at` says, as the operation
/// knows exactly, where their surfaces meet at so small an angle that a trace would leave where
/// they meet to rounding: a fitting error ε moves the crossing of two surfaces meeting at sine s by
/// ε/s. Unlike a [`FaceCut`] it is part of their meeting, not the whole: the boolean still looks for
/// the rest, from seeds on both faces away from the band about the contact where the two stay
/// within the tolerance of each other. The boolean checks that the contact lies on both faces'
/// surfaces, and that at a point their tangent planes are one.
#[derive(Clone, Debug)]
pub(crate) struct Touching {
    pub faces: [FaceId; 2],
    pub at: Touched,
}

/// Where two faces touch: along a curve over a range, or at a point.
#[derive(Clone, Debug)]
pub(crate) enum Touched {
    Along(Curve, (f64, f64)),
    At(Point3),
}

/// A curve over a range, along which a face pair touches.
type Along = (Rc<Curve>, (f64, f64));

/// Where two edge bases cross: the point, the wider of their tolerances, and the two bases.
type EdgeCrossing = (Point3, f64, usize, usize);

/// What an operation knows by construction about how the two inputs meet: [`Facts`], the face
/// pairs whose meeting it gives whole ([`FaceCut`]), and curves along which face pairs touch
/// ([`Touching`]).
#[derive(Clone, Debug, Default)]
pub(crate) struct Known {
    pub facts: Facts,
    pub cuts: Vec<FaceCut>,
    pub contacts: Vec<Touching>,
}

/// [`boolean_in`], taking also the face pairs' meetings in `known`.
pub(crate) fn boolean_known(ctx: &Ctx, a: &Brep, b: &Brep, op: Op, known: &Known) -> Result<Brep> {
    Ok(simplify::merge_edges(combined(ctx, a, b, op, known)?))
}

/// [`boolean_with`] before redundant vertices are dissolved.
fn combined(ctx: &Ctx, a: &Brep, b: &Brep, op: Op, facts: &Known) -> Result<Brep> {
    // Facts name `b`'s own faces and edges, which a snapped copy would renumber.
    if !facts.facts.on_face.is_empty() || !facts.cuts.is_empty() {
        return combined_as(ctx, a, b, op, facts).and_then(|out| not_lost(a, b, op, out));
    }
    let snapped = snap::snapped(a, b, snap::Reach::Exact);
    let used = snapped.as_ref().unwrap_or(b);
    let first = combined_as(ctx, a, used, op, facts).and_then(|out| not_lost(a, used, op, out));
    // A boolean that was canceled is not retried.
    let Err(err) = first else {
        return first;
    };
    if err == Error::Canceled {
        return Err(err);
    }
    if facts.contacts.is_empty() && matches!(err, Error::InvalidResult(_)) {
        let (left, right) = (reseamed(a, b), reseamed(b, a));
        if left.is_some() || right.is_some() {
            let (a, b) = (left.as_ref().unwrap_or(a), right.as_ref().unwrap_or(b));
            match combined_as(ctx, a, b, op, facts).and_then(|out| not_lost(a, b, op, out)) {
                Err(Error::Canceled) => return Err(Error::Canceled),
                Ok(out) => return Ok(out),
                Err(_) => {}
            }
        }
    }
    // Shapes a hair off each other that the boolean could not place, retried with them on one
    // surface: the answer then differs from the exact one by at most the gap times their area.
    match snap::snapped(a, b, snap::Reach::Grazing) {
        Some(wide) => combined_as(ctx, a, &wide, op, facts)
            .and_then(|out| not_lost(a, &wide, op, out))
            .map_err(crate::error::unless_canceled(err)),
        None => Err(err),
    }
}

/// Near the two branch points of crossing cylinders a seam can
/// intersect both branches within the same grazing band. Move only
/// free seams, and only after the original arrangement failed.
fn reseamed(b: &Brep, other: &Brep) -> Option<Brep> {
    if let Some(out) = round_extrusion(b) {
        return Some(out);
    }
    let mut out = None;
    for f in b.face_ids() {
        if let Surface::Cylinder(c) = &b.face(f).surface
            && other.face_ids().any(|g| {
                matches!(&other.face(g).surface, Surface::Cylinder(k)
                    if (c.radius - k.radius).abs() <= tol::LINEAR
                        && c.frame.z.cross(k.frame.z).norm() > tol::ANGULAR)
            })
            && b.band_turns_freely(f, &c.frame)
        {
            let angle = PI / 4.;
            let turn = crate::math::Transform::rotation(c.frame.origin, c.frame.z, angle);
            out.get_or_insert_with(|| b.clone())
                .turn_seam(f, &turn, angle);
        }
    }
    out
}

/// With two disk caps and every wall on one cylinder, the joins of
/// rational arcs are redundant seams. Preserve the common wall names.
fn round_extrusion(b: &Brep) -> Option<Brep> {
    if b.solid_ids().count() != 1 {
        return None;
    }
    let mut caps = Vec::new();
    let mut wall = None;
    for f in b.face_ids() {
        let face = b.face(f);
        if face.loops.len() != 1 {
            return None;
        }
        match &face.surface {
            Surface::Plane(p) => caps.push((
                p.frame.origin,
                if face.reversed { -p.frame.z } else { p.frame.z },
                &face.names,
            )),
            Surface::Extrusion(e) => {
                let Curve::Nurbs(n) = &e.curve else {
                    return None;
                };
                let (lo, hi) = n.domain();
                let arc = crate::sew::simplest(crate::sew::Span::new(e.curve.clone(), lo, hi));
                let Curve::Circle(c) = arc.curve else {
                    return None;
                };
                if c.frame.z.cross(e.dir).norm() > tol::ANGULAR {
                    return None;
                }
                let (first, names) = wall.get_or_insert((c.clone(), &face.names));
                if *names != &face.names
                    || (c.radius - first.radius).abs() > tol::LINEAR
                    || (c.frame.origin - first.frame.origin)
                        .cross(first.frame.z)
                        .norm()
                        > tol::LINEAR
                    || c.frame.z.cross(first.frame.z).norm() > tol::ANGULAR
                {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let (circle, names) = wall?;
    let &[(a, n, lower), (z, m, upper)] = caps.as_slice() else {
        return None;
    };
    if (m + n).norm() > tol::ANGULAR || m.cross(circle.frame.z).norm() > tol::ANGULAR {
        return None;
    }
    let o = circle.frame.origin;
    let frame = Frame::from_axis(o + m * (a - o).dot(m), m).ok()?;
    let mut out = crate::primitive::cylinder(&frame, circle.radius, (z - a).dot(m), "").ok()?;
    for f in out.face_ids().collect::<Vec<_>>() {
        let face = out.face(f);
        let set = match &face.surface {
            Surface::Plane(p) if (p.frame.z.dot(m) > 0.) != face.reversed => upper,
            Surface::Plane(_) => lower,
            _ => names,
        };
        out.set_face_names(f, set.clone());
    }
    Some(out)
}

/// `out`, the result of `op` on `a` and `b`, unless it is empty where the two share material.
fn not_lost(a: &Brep, b: &Brep, op: Op, out: Brep) -> Result<Brep> {
    if out.solid_ids().next().is_some() || !classify::material_lost(a, b, op) {
        return Ok(out);
    }
    Err(Error::Numerical(
        "the result is empty, but a point of one solid lies well inside the other: an \
         intersection was missed"
            .into(),
    ))
}

fn combined_as(ctx: &Ctx, a: &Brep, b: &Brep, op: Op, facts: &Known) -> Result<Brep> {
    ctx.poll()?;
    let (ba, bb) = (SolidBoxes::new(a), SolidBoxes::new(b));
    if let Some(out) = without_coincident(ctx, a, &ba, b, &bb, op, facts)? {
        return Ok(out);
    }
    let near = |own: &SolidBoxes, others: &SolidBoxes| -> Vec<bool> {
        (0..own.ids.len())
            .map(|i| (0..others.ids.len()).any(|j| own.meet(i, others, j)))
            .collect()
    };
    let (na, nb) = (near(&ba, &bb), near(&bb, &ba));
    if na.iter().chain(&nb).all(|&n| n) {
        return combine(ctx, a, b, op, facts);
    }
    let pick = |boxes: &SolidBoxes, n: &[bool], want: bool| -> Vec<SolidId> {
        boxes
            .ids
            .iter()
            .zip(n)
            .filter(|&(_, &k)| k == want)
            .map(|(&s, _)| s)
            .collect()
    };
    // Solids whose boxes meet nothing of the other input pass through untouched.
    let (near_a, near_b) = (pick(&ba, &na, true), pick(&bb, &nb, true));
    let mut out = if near_a.is_empty() {
        Brep::new()
    } else {
        let (sa, sb) = (copy_solids(a, &near_a), copy_solids(b, &near_b));
        combine(ctx, &sa.0, &sb.0, op, &follow(facts, Some(&sa), Some(&sb)))?
    };
    match op {
        Op::Union => {
            out.append(&solids_of(a, &pick(&ba, &na, false)));
            out.append(&solids_of(b, &pick(&bb, &nb, false)));
        }
        Op::Difference => {
            out.append(&solids_of(a, &pick(&ba, &na, false)));
        }
        Op::Intersection => {}
    }
    Ok(out)
}

/// The boolean where some solid of `a` and some solid of `b` are one solid within their tolerances
/// ([`same::same_solid`]), from the rest: such a pair is its own union and intersection, and takes
/// all of itself from a difference. `None` when no solid of `a` is one of `b`'s.
fn without_coincident(
    ctx: &Ctx,
    a: &Brep,
    ba: &SolidBoxes,
    b: &Brep,
    bb: &SolidBoxes,
    op: Op,
    facts: &Known,
) -> Result<Option<Brep>> {
    let widest = |x: &Brep| {
        let (vs, es) = x.tolerant();
        vs.iter()
            .map(|t| t.1)
            .chain(es.iter().map(|t| t.1))
            .fold(tol::LINEAR, f64::max)
    };
    // A copy's box moves with it; this only keeps the topology comparisons to likely pairs.
    let reach = 2.0 * (widest(a) + widest(b)) + 1e-6;
    let close = |x: &Aabb, y: &Aabb| {
        (0..3).all(|k| (x.min[k] - y.min[k]).abs() <= reach && (x.max[k] - y.max[k]).abs() <= reach)
    };
    let mut taken = vec![false; bb.ids.len()];
    let mut matched = vec![false; ba.ids.len()];
    for (i, sa) in ba.ids.iter().enumerate() {
        let mut one: Option<Brep> = None;
        for (j, sb) in bb.ids.iter().enumerate() {
            // Boxes that close overlap, so solids whose cheap boxes miss cannot match.
            if taken[j]
                || !overlap(&ba.hulls[i], &bb.hulls[j])
                || !close(&ba.loose(i), &bb.loose(j))
            {
                continue;
            }
            let x = one.get_or_insert_with(|| solids_of(a, &[*sa]));
            if same::same_solid(x, &solids_of(b, &[*sb])) {
                taken[j] = true;
                matched[i] = true;
                break;
            }
        }
    }
    if !matched.contains(&true) {
        return Ok(None);
    }
    let pick = |boxes: &SolidBoxes, flags: &[bool], want: bool| -> Vec<SolidId> {
        boxes
            .ids
            .iter()
            .zip(flags)
            .filter(|&(_, &f)| f == want)
            .map(|(&s, _)| s)
            .collect()
    };
    let rest_a = pick(ba, &matched, false);
    let rest_b = pick(bb, &taken, false);
    Ok(Some(match op {
        Op::Union if rest_b.is_empty() => a.clone(),
        Op::Union => {
            let cb = copy_solids(b, &rest_b);
            boolean_known(ctx, a, &cb.0, op, &follow(facts, None, Some(&cb)))?
        }
        Op::Intersection => {
            let mut out = if rest_a.is_empty() || rest_b.is_empty() {
                Brep::new()
            } else {
                let (ca, cb) = (copy_solids(a, &rest_a), copy_solids(b, &rest_b));
                boolean_known(ctx, &ca.0, &cb.0, op, &follow(facts, Some(&ca), Some(&cb)))?
            };
            out.append(&solids_of(a, &pick(ba, &matched, true)));
            out
        }
        // The matched solids of `b` stay: they may overlap the rest of `a` where `a`'s own
        // solids overlap.
        Op::Difference if rest_a.is_empty() => Brep::new(),
        Op::Difference => {
            let ca = copy_solids(a, &rest_a);
            boolean_known(ctx, &ca.0, b, op, &follow(facts, Some(&ca), None))?
        }
    }))
}

/// `facts` about the inputs restated for copies of some of their solids, `None` for an input
/// passed whole. The copies number their edges and faces afresh, and a fact about a solid left out
/// has nothing left to say.
fn follow(known: &Known, a: Option<&Copied>, b: Option<&Copied>) -> Known {
    let facts = &known.facts;
    let edge = |c: Option<&Copied>, e: EdgeId| c.map_or(Some(e), |c| c.1.get(&e).copied());
    let face = |c: Option<&Copied>, f: FaceId| c.map_or(Some(f), |c| c.2.get(&f).copied());
    let on_face = facts
        .on_face
        .iter()
        .filter_map(|f| {
            let (own, other) = if f.side == 0 { (a, b) } else { (b, a) };
            Some(OnFace {
                side: f.side,
                edge: edge(own, f.edge)?,
                face: face(other, f.face)?,
            })
        })
        .collect();
    let cuts = known
        .cuts
        .iter()
        .filter_map(|c| {
            Some(FaceCut {
                faces: [face(a, c.faces[0])?, face(b, c.faces[1])?],
                ..c.clone()
            })
        })
        .collect();
    let contacts = known
        .contacts
        .iter()
        .filter_map(|c| {
            Some(Touching {
                faces: [face(a, c.faces[0])?, face(b, c.faces[1])?],
                ..c.clone()
            })
        })
        .collect();
    Known {
        facts: Facts { on_face },
        cuts,
        contacts,
    }
}

/// How far from `q`, a point where surfaces `a` and `b` meet along `dir`, a curve lying within `t`
/// of one and [`tol::LINEAR`] of the other may stray and still be their meeting: where they cross
/// at an angle whose sine is s, either one moved by its tolerance moves the crossing by that over
/// s; where they are tangent, the band either side where they stay within the tolerance.
fn crossing_spread(a: &Surface, b: &Surface, q: Point3, dir: Vec3, t: f64) -> f64 {
    let (ua, ub) = (a.project(q), b.project(q));
    let sine = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y)).norm();
    if sine > tol::TANGENT {
        (t + tol::LINEAR) / sine
    } else {
        contact::band(a, b, q, dir)
    }
}

/// Whether `c` stays within `t` of surface `s` over `range`, at 33 points: a tolerant edge lying
/// on a face of the other solid within its own tolerance.
fn lies_within(c: &Curve, range: (f64, f64), s: &Surface, t: f64) -> bool {
    (0..=32).all(|k| {
        let p = c.eval(range.0 + (range.1 - range.0) * k as f64 / 32.0);
        csi::signed_distance(s, p).abs() <= t
    })
}

/// Each solid's box, widened by the tolerance so solids within it of each other overlap.
/// Each solid of an arena with a box that holds it, from [`measure::face_hull_box`], and its loose
/// box, worked out only where asked: the decisions read loose boxes, and solids whose hull boxes
/// miss each other have loose boxes that miss too.
struct SolidBoxes<'a> {
    x: &'a Brep,
    ids: Vec<SolidId>,
    hulls: Vec<Aabb>,
    loose: Vec<std::cell::OnceCell<Aabb>>,
}

impl<'a> SolidBoxes<'a> {
    fn new(x: &'a Brep) -> SolidBoxes<'a> {
        let ids: Vec<SolidId> = x.solid_ids().collect();
        let hulls = ids
            .iter()
            .map(|&s| {
                let mut bb = Aabb::EMPTY;
                for f in x.solid_faces(s) {
                    bb.union(&measure::face_hull_box(x, f));
                }
                padded(&bb, tol::LINEAR)
            })
            .collect();
        SolidBoxes {
            x,
            loose: vec![std::cell::OnceCell::new(); ids.len()],
            ids,
            hulls,
        }
    }

    fn loose(&self, i: usize) -> Aabb {
        *self.loose[i].get_or_init(|| {
            let bb = if self.ids.len() == 1 {
                measure::loose_bbox(self.x)
            } else {
                measure::loose_bbox(&solids_of(self.x, &[self.ids[i]]))
            };
            padded(&bb, tol::LINEAR)
        })
    }

    /// Whether solid `i` of these and solid `j` of `other` have loose boxes that meet.
    fn meet(&self, i: usize, other: &SolidBoxes, j: usize) -> bool {
        overlap(&self.hulls[i], &other.hulls[j]) && overlap(&self.loose(i), &other.loose(j))
    }
}

/// A new arena holding copies of `solids` of `x`: one piece of a result that came apart, say, to
/// measure or cut on its own.
pub fn solids_of(x: &Brep, solids: &[SolidId]) -> Brep {
    copy_solids(x, solids).0
}

/// One arena for each outer shell of solid `s` of `x`, in the solid's order, holding that shell
/// and its voids. Entry `i` of the accompanying map is the face of `x` that the part's face `i`
/// copies. A solid of one outer shell gives one copy.
///
/// Returns [`Error::Numerical`] if no face point of a void places it inside an outer shell
/// when there are several outer shells.
pub fn outer_parts(x: &Brep, s: SolidId) -> Result<Vec<(Brep, Vec<FaceId>)>> {
    let solid = x.solid(s);
    let (outer, voids) = solid.shells.split_at(solid.outer);
    let hosts = if outer.len() > 1 && !voids.is_empty() {
        crate::check::settled_void_hosts(x, outer, voids)?
    } else {
        vec![0; voids.len()]
    };
    Ok(outer
        .iter()
        .enumerate()
        .map(|(i, &sh)| {
            let inside = voids
                .iter()
                .zip(&hosts)
                .filter_map(|(&v, &h)| (h == i).then_some(v));
            let shells: Vec<_> = std::iter::once(sh).chain(inside).collect();
            let (part, _, copies, _) = copy_shells(x, [(&shells[..], 1)]);
            let mut faces: Vec<_> = copies.into_iter().collect();
            faces.sort_unstable_by_key(|&(_, to)| to);
            (part, faces.into_iter().map(|(from, _)| from).collect())
        })
        .collect())
}

type Copied = (
    Brep,
    HashMap<EdgeId, EdgeId>,
    HashMap<FaceId, FaceId>,
    HashMap<VertexId, VertexId>,
);

/// [`solids_of`], with the copy's id of each edge, face and vertex copied.
pub(crate) fn copy_solids(x: &Brep, solids: &[SolidId]) -> Copied {
    copy_shells(
        x,
        solids.iter().map(|&s| {
            let solid = x.solid(s);
            (solid.shells.as_slice(), solid.outer)
        }),
    )
}

fn copy_shells<'a>(x: &Brep, groups: impl IntoIterator<Item = (&'a [ShellId], usize)>) -> Copied {
    let mut out = Brep::new();
    let mut verts: HashMap<VertexId, VertexId> = HashMap::default();
    let mut edges: HashMap<EdgeId, EdgeId> = HashMap::default();
    let mut face_ids: HashMap<FaceId, FaceId> = HashMap::default();
    for (group, outer) in groups {
        let mut shells = Vec::new();
        for &sh in group {
            let mut faces = Vec::new();
            for &f in &x.shell(sh).faces {
                let face = x.face(f);
                let nf = out.add_face(face.surface.clone(), face.reversed, face.names.clone());
                for &lp in &face.loops {
                    let mut specs = Vec::new();
                    for &c in &x.lp(lp).coedges {
                        let co = x.coedge(c);
                        let e = match edges.get(&co.edge) {
                            Some(&e) => e,
                            None => {
                                let edge = x.edge(co.edge);
                                let mut v = |id: VertexId| {
                                    *verts.entry(id).or_insert_with(|| {
                                        let nv = out.add_vertex(x.vertex(id).point);
                                        out.set_vertex_tolerance(nv, x.vertex_tolerance(id));
                                        nv
                                    })
                                };
                                let (v0, v1) = (v(edge.start), v(edge.end));
                                let e = match &edge.curve {
                                    Some(cv) => out.add_edge(cv.clone(), edge.range, v0, v1),
                                    None => out.add_degenerate_edge(v0, edge.range),
                                };
                                out.set_edge_tolerance(e, x.edge_tolerance(co.edge));
                                edges.insert(co.edge, e);
                                e
                            }
                        };
                        specs.push(CoedgeSpec {
                            edge: e,
                            reversed: co.reversed,
                            pcurve: co.pcurve.clone(),
                        });
                    }
                    out.add_loop(nf, specs);
                }
                out.share_memo(nf, x.shared_memo(f));
                face_ids.insert(f, nf);
                faces.push(nf);
            }
            shells.push(out.add_shell(faces));
        }
        out.add_solid_of(shells, outer);
    }
    out.pair_radial();
    (out, edges, face_ids, verts)
}

fn combine(ctx: &Ctx, a: &Brep, b: &Brep, op: Op, facts: &Known) -> Result<Brep> {
    ctx.poll()?;
    let mut w = Work::new([a, b]);
    w.ctx = ctx;
    if w.many_pairs() {
        w.find_near();
    }
    w.finish(op, facts)
}

/// What a boolean reads from an input face's geometry, kept in the face's memo: each coedge's
/// whole trim (parameter range and parameter-plane ends) and its ends as one piece of the
/// boundary, the domain's samples and boxes, and the face's box.
#[derive(Debug)]
pub(crate) struct FaceImages {
    trims: Vec<Vec<TrimImage>>,
    samples: Vec<Vec<Vec<Vec2>>>,
    boxes: Vec<Vec<Aabb>>,
    bbox: Aabb,
}

#[derive(Debug)]
struct TrimImage {
    t: (f64, f64),
    uv: (Vec2, Vec2),
    whole: (Vec2, Vec2),
}

/// A face of either input.
struct Face {
    side: usize,
    id: FaceId,
    dom: Domain,
    bbox: Aabb,
}

/// A curve the result's edges are cut from: an input edge, or a face pair's intersection.
struct Base {
    curve: Option<Rc<Curve>>,
    range: (f64, f64),
    v0: Option<usize>,
    v1: Option<usize>,
    pole: Point3,
    closed: bool,
    bbox: Aabb,
    kind: BaseKind,
    /// The input edge's local tolerance, or [`tol::LINEAR`] for an intersection curve.
    tol: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum BaseKind {
    Edge,
    /// The intersection of faces `fa` and `fb`.
    Cut {
        fa: usize,
        fb: usize,
        tangent: bool,
    },
}

/// A base's stretch between two adjacent vertices on it.
#[derive(Clone, Debug)]
struct Piece {
    base: usize,
    range: (f64, f64),
    v0: usize,
    v1: usize,
    /// Which of coincident pieces stands for them all: input edges before intersection curves.
    rank: u8,
}

struct Work<'a> {
    /// Two inputs for a boolean. An imprint splits edges and faces in one pool for all parts.
    breps: Vec<&'a Brep>,
    /// What the boolean polls to be canceled, and reports its progress to.
    ctx: &'a Ctx,
    /// The polylines and boxes of the trims of the pieces' domains, worked out once.
    sampler: Sampler,
    pool: Vec<Point3>,
    /// Each pool vertex's tolerance: an input vertex's own, [`tol::LINEAR`] for a meeting, and a
    /// tolerant edge's for a meeting on it, grown where it takes in another.
    vtol: Vec<f64>,
    /// The widest of `vtol`, which bounds how far apart two pool vertices can coincide.
    widest: f64,
    /// The pool vertices whose tolerance is above [`tol::LINEAR`]: few, and searched one by one.
    tolerant: Vec<usize>,
    /// The widest tolerance of the inputs, which no tolerance grows past.
    cap: f64,
    grid: LookupMap<[i64; 3], Vec<usize>>,
    vmap: Vec<Vec<usize>>,
    faces: Vec<Face>,
    face_of: Vec<Vec<usize>>,
    bases: Vec<Base>,
    edge_base: Vec<Vec<usize>>,
    coincident: Vec<(usize, usize)>,
    pieces: Vec<Piece>,
    base_pieces: Vec<Vec<usize>>,
    /// Faces each intersection piece crosses the inside of.
    cut_faces: Vec<Vec<usize>>,
    canon: Vec<usize>,
    /// Where each edge base meets a face of the other solid, from step 1a, before they are placed.
    hits: Vec<Hit>,
    /// Each edge base that lies in the surface of a face of the other solid, with that face.
    on_face: BTreeSet<(usize, usize)>,
    /// The meeting of each face pair the caller gave whole ([`FaceCut`]), by the pair's faces.
    cuts: HashMap<(usize, usize), (Vec<ssi::SsiCurve>, Vec<Point3>)>,
    /// The curves the caller gave along which face pairs touch ([`Touching`]), by the pair's faces.
    contacts: HashMap<(usize, usize), Vec<Along>>,
    /// The points the caller gave where face pairs touch, each with how far the two stay within
    /// the tolerance of each other about it, by the pair's faces.
    touched: HashMap<(usize, usize), Vec<contact::Touch>>,
    /// How many vertices of the pool are the inputs' own.
    inputs: usize,
    /// Each placed meeting where an edge runs tangent to a face: the vertex, the edge base and the
    /// face.
    met: Vec<(usize, usize, usize)>,
    /// The vertices where two faces' surfaces meet at an isolated point, as two balls touch.
    touch_points: Vec<usize>,
    /// Vertices a hit made where it was found, on no intersection curve: anywhere in the band
    /// where its edge grazes the face, as far from where they stand as the meeting fixes them.
    unplaced: HashMap<usize, f64>,
    /// Each vertex an edge of one face met another face at: the two faces, and how far along the
    /// graze the meeting may lie from where their intersection curve runs.
    meetings: HashMap<usize, Vec<(usize, usize, f64)>>,
    /// Which faces and edges of the two inputs come near each other; every pair where unknown.
    near: Option<near::Near>,
}

/// How many face pairs, or edge pairs, with overlapping boxes make [`near::Near`] worth building.
const MANY_FACE_PAIRS: usize = 256;
const MANY_EDGE_PAIRS: usize = 4096;

/// Where edge base `base` meets face `face` of the other solid: at `p`, its parameter `t`, crossing
/// at an angle whose sine is `sine`.
#[derive(Clone, Copy, Debug)]
struct Hit {
    p: Point3,
    t: f64,
    base: usize,
    face: usize,
    sine: f64,
}

const CELL: f64 = 1e-3;

/// A hasher for the boolean's maps keyed by words, cells and bits, that are only looked up and
/// filled, never passed over: the multiply-and-rotate hash the checker's own maps use, a few
/// instructions a word where the standard keyed SipHash takes dozens. A map that is never passed
/// over gives the same answers whatever its hasher, which places its entries and nothing else.
#[derive(Clone, Copy, Default)]
pub(crate) struct WordHasher(u64);

impl std::hash::Hasher for WordHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for &w in words {
            self.write_u64(u64::from_le_bytes(w));
        }
        if !rest.is_empty() {
            let mut word = [0u8; 8];
            word[..rest.len()].copy_from_slice(rest);
            self.write_u64(u64::from_le_bytes(word));
        }
    }
    #[inline]
    fn write_u64(&mut self, n: u64) {
        self.0 = (self.0.rotate_left(5) ^ n).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    #[inline]
    fn write_usize(&mut self, n: usize) {
        self.write_u64(n as u64);
    }
    #[inline]
    fn write_i64(&mut self, n: i64) {
        self.write_u64(n as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        // Turned so the product's high bits, which every input bit reaches, place the entry.
        self.0.rotate_left(26)
    }
}

/// A map hashed by [`WordHasher`], for lookups only: never passed over.
#[allow(clippy::disallowed_types)]
pub(crate) type LookupMap<K, V> =
    std::collections::HashMap<K, V, std::hash::BuildHasherDefault<WordHasher>>;

/// The furthest a grazing meeting is taken to lie from the intersection curve it belongs to.
const GRAZE_REACH: f64 = 100.0 * tol::LINEAR;

/// The sine between a piece's way in from a cut and the other face's normal below which the cut
/// does not settle the piece's side. It is a guard against rounding, not a tolerance: where the
/// surfaces cross more shallowly a ray decides.
const LOCAL_SINE: f64 = 1e-3;

fn cell(p: Point3) -> [i64; 3] {
    [
        (p.x / CELL).floor() as i64,
        (p.y / CELL).floor() as i64,
        (p.z / CELL).floor() as i64,
    ]
}

fn overlap(a: &Aabb, b: &Aabb) -> bool {
    !a.is_empty() && !b.is_empty() && (0..3).all(|k| a.min[k] <= b.max[k] && b.min[k] <= a.max[k])
}

fn padded(b: &Aabb, pad: f64) -> Aabb {
    Aabb {
        min: b.min - Vec3::new(pad, pad, pad),
        max: b.max + Vec3::new(pad, pad, pad),
    }
}

pub(crate) fn curve_bbox(c: &Curve, range: (f64, f64)) -> Aabb {
    c.bbox(range.0, range.1)
}

/// Adds to `bb` every point of a sphere or torus about `frame` inside the face's parameter window
/// where a world coordinate is stationary: a face's extremes lie on its boundary or at those. The
/// window is widened by a tenth, since it is the box of the boundary's sampled images.
fn stationary_points(s: &Surface, frame: &Frame, dom: &Domain, bb: &mut Aabb) {
    let pad = (dom.hi - dom.lo) * 0.1;
    let (lo, hi) = (dom.lo - pad, dom.hi + pad);
    let images = |x: f64, lo: f64, hi: f64, period: Option<f64>| -> Vec<f64> {
        let Some(p) = period else {
            return if (lo..=hi).contains(&x) {
                vec![x]
            } else {
                Vec::new()
            };
        };
        let mut c = x + ((lo - x) / p).ceil() * p;
        let mut out = Vec::new();
        while c <= hi {
            out.push(c);
            c += p;
        }
        out
    };
    for d in [Vec3::X, Vec3::Y, Vec3::Z] {
        let (dx, dy, dz) = (d.dot(frame.x), d.dot(frame.y), d.dot(frame.z));
        // Along the axis every angle is stationary, and any one stands for the rest.
        let us = if dx.hypot(dy) <= f64::EPSILON {
            vec![0.5 * (lo.x + hi.x)]
        } else {
            let a = dy.atan2(dx);
            vec![a, a + PI]
        };
        for u in us
            .into_iter()
            .flat_map(|u| images(u, lo.x, hi.x, s.u_period()))
        {
            let b = dz.atan2(dx * u.cos() + dy * u.sin());
            for v in [b - PI, b, b + PI] {
                for v in images(v, lo.y, hi.y, s.v_period()) {
                    bb.add(s.eval(u, v));
                }
            }
        }
    }
}

/// A box that holds the face: its boundary's, with whatever the surface can reach past it. The
/// one box of a face for every cull against it, so a ray that leaves through a face's bulge is
/// not dropped by a box that stops short of it.
///
/// A plane, and any surface drawn by straight lines (a cylinder, a cone, an extrusion along its
/// direction, a ruled surface), reaches no further than its boundary: its extremes lie along its
/// lines, which run to the boundary. A sphere and a torus have their stationary points in closed
/// form. A surface of revolution lies on the rings of its profile, inside the cylinder that holds
/// them. A spline surface lies in its patches' boxes. The parameter window is widened by a tenth,
/// since it is the box of the boundary's sampled images.
pub(crate) fn face_bbox(dom: &Domain) -> Aabb {
    let mut bb = Aabb::EMPTY;
    for tr in dom.trims() {
        bb.union(&tr.bbox());
    }
    let s = &dom.surface;
    let pad = (dom.hi - dom.lo) * 0.1;
    let (lo, hi) = (dom.lo - pad, dom.hi + pad);
    match s {
        Surface::Sphere(sp) => stationary_points(s, &sp.frame, dom, &mut bb),
        Surface::Torus(t) => stationary_points(s, &t.frame, dom, &mut bb),
        Surface::Revolution(r) => {
            // The profile's piece lies in its own box, so its rings lie between the box's least
            // and greatest heights along the axis, no further from the axis than its furthest
            // corner: a distance from a line is greatest over a box at a corner.
            let profile = r.curve.bbox(lo.y, hi.y);
            let (mut low, mut high, mut reach) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
            for k in 0..8 {
                let pick = |bit: usize, a: f64, b: f64| if k >> bit & 1 == 0 { a } else { b };
                let corner = Vec3::new(
                    pick(0, profile.min.x, profile.max.x),
                    pick(1, profile.min.y, profile.max.y),
                    pick(2, profile.min.z, profile.max.z),
                ) - r.origin;
                let z = corner.dot(r.axis);
                (low, high) = (low.min(z), high.max(z));
                reach = reach.max((corner - r.axis * z).norm());
            }
            // A disc of that reach square to the axis at each end.
            let spread = Vec3::new(
                reach * (1.0 - r.axis.x * r.axis.x).max(0.0).sqrt(),
                reach * (1.0 - r.axis.y * r.axis.y).max(0.0).sqrt(),
                reach * (1.0 - r.axis.z * r.axis.z).max(0.0).sqrt(),
            );
            for z in [low, high] {
                let centre = r.origin + r.axis * z;
                bb.add(centre - spread);
                bb.add(centre + spread);
            }
        }
        Surface::Nurbs(ns) => {
            // A periodic parameter's window may lie a period off the patches' own.
            let periodic = ns.u_period().is_some() || ns.v_period().is_some();
            for q in ns.patches() {
                let apart = q.hi.x < lo.x || q.lo.x > hi.x || q.hi.y < lo.y || q.lo.y > hi.y;
                if periodic || !apart {
                    bb.union(&q.bbox);
                }
            }
        }
        _ => {}
    }
    padded(&bb, 1e-6 * (1.0 + bb.diagonal()))
}

/// A coedge's parameter-plane points at edge parameters `ts`, given in its direction; points in
/// between are sampled so periodic parameters continue across wide gaps.
fn coedge_uv_at(b: &Brep, c: CoedgeId, ts: &[f64]) -> Vec<Vec2> {
    match &b.coedge(c).pcurve {
        PCurve::Affine { origin, dir } => return ts.iter().map(|&t| *origin + *dir * t).collect(),
        PCurve::Spline { .. } => return b.coedge_uvs(c, ts),
        PCurve::Projected { .. } => {}
    }
    let s = &b.face(b.coedge_face(c)).surface;
    // Only a periodic parameter needs the dense samples, to continue across a wide gap.
    if s.u_period().is_none() && s.v_period().is_none() {
        return b.coedge_uvs(c, ts);
    }
    let per = 16;
    let mut dense = Vec::new();
    for w in ts.windows(2) {
        for k in 0..per {
            dense.push(w[0] + (w[1] - w[0]) * k as f64 / per as f64);
        }
    }
    dense.push(ts[ts.len() - 1]);
    let uvs = b.coedge_uvs(c, &dense);
    (0..ts.len()).map(|i| uvs[i * per]).collect()
}

/// A trim for coedge `c` over curve parameters `t0 → t1`, at `uv0 → uv1`, between vertices `v`.
pub(crate) fn coedge_trim_with(
    b: &Brep,
    c: CoedgeId,
    piece: usize,
    curve: Option<Rc<Curve>>,
    (t0, t1): (f64, f64),
    (uv0, uv1): (Vec2, Vec2),
    (v0, v1): (usize, usize),
) -> Trim {
    let co = b.coedge(c);
    let edge = b.edge(co.edge);
    let map = UvMap::of(&co.pcurve);
    Trim {
        piece,
        forward: !co.reversed,
        curve,
        pole: b.vertex(edge.start).point,
        t0,
        t1,
        map: if edge.curve.is_none() {
            match map {
                UvMap::Projected => UvMap::Affine {
                    origin: uv0,
                    dir: Vec2::ZERO,
                },
                m => m,
            }
        } else {
            map
        },
        uv0,
        uv1,
        v0,
        v1,
    }
}

/// Where a piece of curve through `[start, middle, end]` lies in a face: as its middle does,
/// except that a piece not running along one trim is inside where the exact side puts its middle.
/// Shorter than twice the tolerance, a piece leaving the boundary, or cutting across a corner, has
/// its middle within the tolerance of the boundary, though only one lying along a trim is on it.
pub(crate) fn locate_piece(dom: &Domain, pts: [Point3; 3]) -> Where {
    located_piece(dom, pts, dom.locate(pts[1]))
}

/// [`locate_piece`], given `mid`, where `dom` locates the piece's middle point `pts[1]`.
pub(crate) fn located_piece(dom: &Domain, pts: [Point3; 3], mid: Where) -> Where {
    match mid {
        Where::Boundary if !dom.along_one_trim(&pts) => dom
            .exact_side(pts[1])
            .map_or(Where::Boundary, Where::Inside),
        w => w,
    }
}

/// What a boolean keeps of face `f` of `b`, from `dom`, its domain from trims of the whole of each
/// of its coedges, each sampled at [`coedge_params`]'s 17 parameters (as [`face_domain`] and
/// `Work::original_domain` sample them), and `bbox`, [`face_bbox`] of it.
fn face_images(b: &Brep, f: FaceId, dom: &Domain, bbox: Aabb) -> FaceImages {
    let trims = b
        .face(f)
        .loops
        .iter()
        .zip(&dom.loops)
        .map(|(&lp, l)| {
            b.lp(lp)
                .coedges
                .iter()
                .zip(l)
                .map(|(&c, tr)| {
                    let (t0, t1) = b.edge(b.coedge(c).edge).range;
                    let ts = if b.coedge(c).reversed {
                        [t1, t0]
                    } else {
                        [t0, t1]
                    };
                    let uvs = coedge_uv_at(b, c, &ts);
                    TrimImage {
                        t: (tr.t0, tr.t1),
                        uv: (tr.uv0, tr.uv1),
                        whole: (uvs[0], uvs[1]),
                    }
                })
                .collect()
        })
        .collect();
    FaceImages {
        trims,
        samples: dom.samples().to_vec(),
        boxes: dom.boxes().to_vec(),
        bbox,
    }
}

/// Face `f`'s trimmed domain outside any boolean: its trims numbered by the arena's vertices.
///
/// A face of many loops is worked out here as a boolean's setting up works it out, so what that
/// keeps of it is kept for the boolean too, where nothing is yet: the checker builds the domain of
/// each such face of a boolean's result, which the next boolean takes as an input. Nothing kept
/// is read here.
pub(crate) fn face_domain(b: &Brep, f: FaceId) -> Domain {
    let dom = face_domain_anew(b, f);
    let memo = b.memo(f);
    if b.face(f).loops.len() > 8 && memo.images.get().is_none() {
        let _ = memo.images.set(face_images(b, f, &dom, face_bbox(&dom)));
    }
    dom
}

fn face_domain_anew(b: &Brep, f: FaceId) -> Domain {
    let face = b.face(f);
    let loops = face
        .loops
        .iter()
        .map(|&lp| {
            b.lp(lp)
                .coedges
                .iter()
                .map(|&c| {
                    let ts = coedge_params(b, c, 16);
                    let uvs = coedge_uv_at(b, c, &ts);
                    let curve = b.edge(b.coedge(c).edge).curve.clone().map(Rc::new);
                    let v = (b.coedge_start(c).index(), b.coedge_end(c).index());
                    let (t, uv) = ((ts[0], ts[16]), (uvs[0], uvs[16]));
                    coedge_trim_with(b, c, usize::MAX, curve, t, uv, v)
                })
                .collect()
        })
        .collect();
    Domain::new(face.surface.clone(), face.reversed, loops)
}

impl<'a> Work<'a> {
    fn new(breps: [&'a Brep; 2]) -> Work<'a> {
        Self::for_parts(&breps, &[0, 1])
    }

    /// Pool just the inputs in `sides`, in input order. The others keep their indices but
    /// contribute no geometry: an assembly's isolated parts pass through as copies.
    fn for_parts(breps: &[&'a Brep], sides: &[usize]) -> Work<'a> {
        let mut w = Work {
            breps: breps.to_vec(),
            ctx: &Ctx::NONE,
            sampler: Sampler::default(),
            pool: Vec::new(),
            vtol: Vec::new(),
            widest: tol::LINEAR,
            tolerant: Vec::new(),
            cap: tol::LINEAR,
            grid: LookupMap::default(),
            vmap: vec![Vec::new(); breps.len()],
            faces: Vec::new(),
            face_of: vec![Vec::new(); breps.len()],
            bases: Vec::new(),
            edge_base: vec![Vec::new(); breps.len()],
            coincident: Vec::new(),
            pieces: Vec::new(),
            base_pieces: Vec::new(),
            cut_faces: Vec::new(),
            canon: Vec::new(),
            hits: Vec::new(),
            on_face: BTreeSet::new(),
            cuts: HashMap::default(),
            contacts: HashMap::default(),
            touched: HashMap::default(),
            inputs: 0,
            met: Vec::new(),
            touch_points: Vec::new(),
            unplaced: HashMap::default(),
            meetings: HashMap::default(),
            near: None,
        };
        for &side in sides {
            let (vs, es) = breps[side].tolerant();
            for t in vs.iter().map(|x| x.1).chain(es.iter().map(|x| x.1)) {
                w.cap = w.cap.max(t);
            }
        }
        for &side in sides {
            let b = breps[side];
            w.vmap[side] = b
                .vertex_ids()
                .map(|v| w.vertex_with(b.vertex(v).point, b.vertex_tolerance(v)))
                .collect();
            for e in b.edge_ids() {
                let edge = b.edge(e);
                let curve = edge.curve.clone().map(Rc::new);
                let bbox = match &curve {
                    Some(c) => curve_bbox(c, edge.range),
                    None => {
                        let mut bb = Aabb::EMPTY;
                        bb.add(b.vertex(edge.start).point);
                        bb
                    }
                };
                w.edge_base[side].push(w.bases.len());
                w.bases.push(Base {
                    curve,
                    range: edge.range,
                    v0: Some(w.vmap[side][edge.start.index()]),
                    v1: Some(w.vmap[side][edge.end.index()]),
                    pole: b.vertex(edge.start).point,
                    closed: edge.start == edge.end,
                    bbox,
                    kind: BaseKind::Edge,
                    tol: b.edge_tolerance(e),
                });
            }
            for f in b.face_ids() {
                let (mut dom, mut bbox) = w.original_domain(side, f);
                if b.has_tolerances() {
                    let tols: Vec<Vec<f64>> = b
                        .face(f)
                        .loops
                        .iter()
                        .map(|&lp| {
                            let cs = &b.lp(lp).coedges;
                            cs.iter()
                                .map(|&c| b.edge_tolerance(b.coedge(c).edge))
                                .collect()
                        })
                        .collect();
                    dom.set_tolerances(tols);
                    bbox = padded(&bbox, dom.widest());
                }
                w.face_of[side].push(w.faces.len());
                w.faces.push(Face {
                    side,
                    id: f,
                    dom,
                    bbox,
                });
            }
        }
        w.inputs = w.pool.len();
        w
    }

    /// The pool vertex that is the meeting of faces `fa` and `fb` found at `p` again, if one lies
    /// on both surfaces within [`GRAZE_REACH`] of it with both surfaces within the tolerance all
    /// the way between: surfaces crossing at a shallow angle meet within the tolerance along a
    /// band, and two points with no excursion past it between them are one meeting.
    fn same_meeting(&self, p: Point3, fa: usize, fb: usize) -> Option<usize> {
        let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
        let on = |x: Point3| {
            csi::signed_distance(sa, x).abs() <= tol::LINEAR
                && csi::signed_distance(sb, x).abs() <= tol::LINEAR
        };
        let c = cell(p);
        let mut best: Option<(f64, usize)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(ids) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &i in ids {
                        let q = self.pool[i];
                        let d = q.dist(p);
                        if d > GRAZE_REACH || best.is_some_and(|b| b.0 <= d) {
                            continue;
                        }
                        if (0..=8).all(|k| on(p + (q - p) * (k as f64 / 8.0))) {
                            best = Some((d, i));
                        }
                    }
                }
            }
        }
        best.map(|b| b.1)
    }

    fn vertex(&mut self, p: Point3) -> usize {
        self.vertex_with(p, tol::LINEAR)
    }

    /// The pool vertex that `p`, with tolerance `t`, coincides with, or a new one.
    fn vertex_with(&mut self, p: Point3, t: f64) -> usize {
        if let Some(i) = self.coincident_vertex(p, t) {
            return i;
        }
        self.pool.push(p);
        self.vtol.push(t);
        self.widest = self.widest.max(t);
        let i = self.pool.len() - 1;
        if t > tol::LINEAR {
            self.tolerant.push(i);
        }
        self.grid.entry(cell(p)).or_default().push(i);
        i
    }

    /// The nearest pool vertex within the sum of its tolerance and `t` of `p` (D. J. Jackson,
    /// "Boundary representation modelling with local tolerances", Solid Modeling '95; "Jackson
    /// 1995" below).
    /// Where either is tolerant, the vertex's tolerance grows to hold `p`'s sphere, as every curve
    /// that ends at `p` must end within it, but never past the inputs' widest.
    fn coincident_vertex(&mut self, p: Point3, t: f64) -> Option<usize> {
        let mut best: Option<(f64, usize)> = None;
        let mut consider = |i: usize| {
            let d = self.pool[i].dist(p);
            if d <= tol::between(t, self.vtol[i]) && best.is_none_or(|b| d < b.0) {
                best = Some((d, i));
            }
        };
        // Exact pool vertices lie within `t` of `p`; tolerant ones are searched one by one.
        let reach = (t / CELL).ceil().max(1.0) as i64;
        if (2 * reach + 1).pow(3) as usize > self.pool.len() {
            (0..self.pool.len()).for_each(&mut consider);
        } else {
            let c = cell(p);
            for dx in -reach..=reach {
                for dy in -reach..=reach {
                    for dz in -reach..=reach {
                        if let Some(ids) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) {
                            ids.iter().for_each(|&i| consider(i));
                        }
                    }
                }
            }
            self.tolerant.iter().for_each(|&i| consider(i));
        }
        let (d, i) = best?;
        if t > tol::LINEAR || self.vtol[i] > tol::LINEAR {
            self.vtol[i] = self.vtol[i].max(d + t).min(self.cap);
            if !self.tolerant.contains(&i) {
                self.tolerant.push(i);
            }
            self.widest = self.widest.max(self.vtol[i]);
        }
        Some(i)
    }

    /// A trim for an input coedge, whole.
    fn coedge_trim(&self, side: usize, c: CoedgeId, piece: usize) -> Trim {
        let b = self.breps[side];
        let ts = coedge_params(b, c, 16);
        let uvs = coedge_uv_at(b, c, &ts);
        self.trim_of(
            side,
            c,
            piece,
            (ts[0], ts[ts.len() - 1]),
            (uvs[0], uvs[uvs.len() - 1]),
        )
    }

    /// A trim for an input coedge from its parameter range and parameter-plane ends.
    fn trim_of(
        &self,
        side: usize,
        c: CoedgeId,
        piece: usize,
        t: (f64, f64),
        uv: (Vec2, Vec2),
    ) -> Trim {
        let b = self.breps[side];
        let base = &self.bases[self.edge_base[side][b.coedge(c).edge.index()]];
        let v = (
            self.vmap[side][b.coedge_start(c).index()],
            self.vmap[side][b.coedge_end(c).index()],
        );
        coedge_trim_with(b, c, piece, base.curve.clone(), t, uv, v)
    }

    /// An input face's domain and box, from its memo when an earlier boolean worked them out.
    fn original_domain(&self, side: usize, f: FaceId) -> (Domain, Aabb) {
        let b = self.breps[side];
        let face = b.face(f);
        let coedges = |lp: &crate::topo::LoopId| b.lp(*lp).coedges.iter();
        if let Some(img) = b.memo(f).images.get() {
            let loops = face
                .loops
                .iter()
                .zip(&img.trims)
                .map(|(lp, ims)| {
                    coedges(lp)
                        .zip(ims)
                        .map(|(&c, im)| self.trim_of(side, c, usize::MAX, im.t, im.uv))
                        .collect()
                })
                .collect();
            let dom = Domain::from_samples(
                face.surface.clone(),
                face.reversed,
                loops,
                img.samples.clone(),
                img.boxes.clone(),
            );
            return (dom, img.bbox);
        }
        let (dom, bbox) = self.original_domain_anew(side, f);
        let _ = b.memo(f).images.set(face_images(b, f, &dom, bbox));
        (dom, bbox)
    }

    /// [`Work::original_domain`] worked out, nothing kept read.
    fn original_domain_anew(&self, side: usize, f: FaceId) -> (Domain, Aabb) {
        let b = self.breps[side];
        let face = b.face(f);
        let loops: Vec<Vec<Trim>> = face
            .loops
            .iter()
            .map(|&lp| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .map(|&c| self.coedge_trim(side, c, usize::MAX))
                    .collect()
            })
            .collect();
        let dom = Domain::new(face.surface.clone(), face.reversed, loops);
        let bbox = face_bbox(&dom);
        (dom, bbox)
    }

    /// `e`, saying which faces it arose on: one boolean of many solids otherwise fails without a
    /// trace of where.
    fn at_faces(&self, e: Error, faces: &[usize]) -> Error {
        let named: Vec<String> = faces
            .iter()
            .map(|&f| {
                let face = &self.faces[f];
                let c = (face.bbox.min + face.bbox.max) * 0.5;
                let b = self.breps[face.side];
                let solid = b
                    .face(face.id)
                    .shell
                    .and_then(|sh| b.shell(sh).solid)
                    .map_or(String::new(), |s| format!(" of solid {}", s.index()));
                format!(
                    "{} face {}{solid} of input {} about ({:.4}, {:.4}, {:.4})",
                    face.dom.surface.kind(),
                    face.id.index(),
                    face.side,
                    c.x,
                    c.y,
                    c.z
                )
            })
            .collect();
        let at = named.join(" and ");
        match e {
            Error::Numerical(m) => Error::Numerical(format!("{m}, on the {at}")),
            other => other,
        }
    }

    fn other(&self, side: usize) -> &[usize] {
        &self.face_of[1 - side]
    }

    /// Step 1a: where each edge of one solid crosses a face of the other, kept to be placed once
    /// every other meeting point is known.
    fn find_near(&mut self) {
        let faces = [0, 1].map(|s| -> Vec<Aabb> {
            self.face_of[s]
                .iter()
                .map(|&f| self.faces[f].bbox)
                .collect()
        });
        let edges = [0, 1].map(|s| -> Vec<Aabb> {
            self.edge_base[s]
                .iter()
                .map(|&e| self.bases[e].bbox)
                .collect()
        });
        self.near = near::Near::new(
            [self.breps[0], self.breps[1]],
            [&faces[0], &faces[1]],
            [&edges[0], &edges[1]],
            2.0 * self.cap + csi::GRAZE_GAP,
        );
    }

    /// Every step of the boolean after setting up.
    fn finish(mut self, op: Op, facts: &Known) -> Result<Brep> {
        self.take_facts(facts)?;
        self.meet()?;
        self.ctx.poll()?;
        self.split_curves();
        self.imprint_on_faces();
        self.dedup();
        self.ctx.poll()?;
        let (frags, mut poles, intact) = self.split_faces()?;
        let mut kept = self.select(frags, &intact, op)?;
        if self.keep_images(&kept) {
            let (frags, new_poles, intact) = self.split_faces()?;
            kept = self.select(frags, &intact, op)?;
            poles = new_poles;
        }
        let mut geoms = self.piece_geoms();
        self.pin_cuts(&mut kept, &mut geoms);
        geoms.extend(poles);
        self.touch_loops(&mut kept, &mut geoms);
        self.ctx.poll()?;
        sew::assemble_sampled(
            self.ctx,
            kept,
            &self.pool,
            &self.vtol,
            &geoms,
            &self.sampler,
        )
    }

    /// Whether the face pairs or edge pairs whose boxes overlap are many enough that meshing both
    /// inputs to rule most of them out costs less than the exact work on all of them.
    fn many_pairs(&self) -> bool {
        let count = |a: Vec<&Aabb>, b: Vec<&Aabb>, enough: usize| {
            let mut n = 0;
            for x in &a {
                n += b.iter().filter(|y| overlap(x, y)).count();
                if n >= enough {
                    return true;
                }
            }
            false
        };
        let faces = |side: usize| {
            self.face_of[side]
                .iter()
                .map(|&f| &self.faces[f].bbox)
                .collect()
        };
        let edges = |side: usize| {
            self.edge_base[side]
                .iter()
                .map(|&e| &self.bases[e].bbox)
                .collect()
        };
        count(faces(0), faces(1), MANY_FACE_PAIRS) || count(edges(0), edges(1), MANY_EDGE_PAIRS)
    }

    /// For each face that stays clear of the other solid, a representative of the faces joined to
    /// it through edges that stay clear too: crossing such an edge crosses nothing of the other
    /// solid, so every face of one group lies on the same side of it. `None` for the rest, and for
    /// every face where nothing is known of what is near.
    fn clear_groups(&self) -> Vec<Option<usize>> {
        let n = self.faces.len();
        let Some(near) = &self.near else {
            return vec![None; n];
        };
        let clear: Vec<bool> = (0..n)
            .map(|fi| {
                let side = self.faces[fi].side;
                near.face_clear(side, fi - self.face_of[side][0])
            })
            .collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let mut parent: Vec<usize> = (0..n).collect();
        for side in 0..2 {
            let b = self.breps[side];
            let mut users: Vec<Vec<usize>> = vec![Vec::new(); self.edge_base[side].len()];
            for (k, f) in b.face_ids().enumerate() {
                let fi = self.face_of[side][k];
                for &lp in &b.face(f).loops {
                    for &c in &b.lp(lp).coedges {
                        users[b.coedge(c).edge.index()].push(fi);
                    }
                }
            }
            for (e, faces) in users.iter().enumerate() {
                if !near.edge_clear(side, e) {
                    continue;
                }
                for w in faces.windows(2) {
                    if clear[w[0]] && clear[w[1]] {
                        let (x, y) = (root(&mut parent, w[0]), root(&mut parent, w[1]));
                        parent[x] = y;
                    }
                }
            }
        }
        (0..n)
            .map(|fi| clear[fi].then(|| root(&mut parent, fi)))
            .collect()
    }

    /// Whether faces `fa` and `fb`, of the first solid and the second, may meet.
    fn faces_near(&self, fa: usize, fb: usize) -> bool {
        self.near
            .as_ref()
            .is_none_or(|n| n.faces(fa - self.face_of[0][0], fb - self.face_of[1][0]))
    }

    /// Whether edge bases `ba` and `bb`, of the first solid and the second, may meet.
    fn edges_near(&self, ba: usize, bb: usize) -> bool {
        self.near
            .as_ref()
            .is_none_or(|n| n.edges(ba - self.edge_base[0][0], bb - self.edge_base[1][0]))
    }

    /// Whether edge base `bi` of solid `side` may meet face `fi` of the other.
    fn edge_face_near(&self, side: usize, bi: usize, fi: usize) -> bool {
        self.near.as_ref().is_none_or(|n| {
            n.edge_face(
                side,
                bi - self.edge_base[side][0],
                fi - self.face_of[1 - side][0],
            )
        })
    }

    fn pierce(&mut self) -> Result<()> {
        let mut found: Vec<Hit> = Vec::new();
        let mut on = Vec::new();
        // An edge one face uses on both sides (a seam, or a slit a contact left) bounds no
        // material: the face's surface goes on across it. Lying on the other solid's face it marks
        // no change of side there, and where the two surfaces cross at a shallow angle a seam runs
        // within the tolerance of the other face along its length without being a cut.
        let one_face: HashSet<usize> = self
            .edge_faces()
            .into_iter()
            .filter(|(_, fs)| fs.len() == 1)
            .map(|(bi, _)| bi)
            .collect();
        for side in 0..2 {
            for &bi in &self.edge_base[side] {
                let base = &self.bases[bi];
                let Some(curve) = &base.curve else { continue };
                self.ctx.poll()?;
                let bounds_nothing = one_face.contains(&bi);
                let mut boxes = csi::CurveBoxes::default();
                for &fi in self.other(side) {
                    let face = &self.faces[fi];
                    if !overlap(&base.bbox, &face.bbox)
                        || self.on_face.contains(&(bi, fi))
                        || !self.edge_face_near(side, bi, fi)
                    {
                        continue;
                    }
                    let range = match &**curve {
                        Curve::Line(l) => {
                            match ssi::clip_line(l.origin, l.dir, &padded(&face.bbox, 1e-6)) {
                                Some((a, b)) => (a.max(base.range.0), b.min(base.range.1)),
                                None => continue,
                            }
                        }
                        _ => base.range,
                    };
                    if range.1 < range.0 {
                        continue;
                    }
                    if base.tol > tol::LINEAR
                        && lies_within(curve, base.range, &face.dom.surface, base.tol)
                    {
                        if !bounds_nothing {
                            on.push((bi, fi));
                        }
                        continue;
                    }
                    let hits = csi::curve_surface_in(curve, range, &face.dom.surface, &mut boxes);
                    if hits.on_surface {
                        if !bounds_nothing {
                            on.push((bi, fi));
                        }
                        continue;
                    }
                    for t in hits.ts {
                        let p = curve.eval(t);
                        let at = face.dom.locate(p);
                        if at != Where::Outside {
                            let s = &face.dom.surface;
                            let uv = s.project(p);
                            let tangent = curve.d1(t).1.unit_or_zero();
                            let sine = tangent.dot(s.normal(uv.x, uv.y)).abs();
                            // Grazing the face along its boundary, the edge runs along a boundary
                            // edge: the vertices of that edge-edge contact are each one's ends
                            // lying on the other, and roots along the band are only rounding.
                            // Beside a pole the parameter plane puts a point a hair from the pole
                            // on the boundary though no edge is near it in space, and a seam bounds
                            // no material: a root near neither is where the edge crosses the face.
                            let seam = |c: &Rc<Curve>| {
                                face.dom
                                    .trims()
                                    .filter(|o| o.curve.as_ref().is_some_and(|x| Rc::ptr_eq(x, c)))
                                    .count()
                                    > 1
                            };
                            if at == Where::Boundary
                                && sine <= tol::TANGENT
                                && face.dom.trims().any(|tr| {
                                    tr.curve.as_ref().is_some_and(|c| {
                                        let r = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
                                        !seam(c) && csi::within(c, r, p, tol::LINEAR)
                                    })
                                })
                            {
                                continue;
                            }
                            found.push(Hit {
                                p,
                                t,
                                base: bi,
                                face: fi,
                                sine,
                            });
                        }
                    }
                }
            }
        }
        self.hits = found;
        self.on_face.extend(on);
        Ok(())
    }

    /// Records each fact that an edge lies on a face, once it is checked at the edge's ends and
    /// quarter points.
    fn take_facts(&mut self, known: &Known) -> Result<()> {
        self.take_cuts(&known.cuts)?;
        self.take_contacts(&known.contacts)?;
        let facts = &known.facts;
        for f in &facts.on_face {
            let (side, other) = match f.side {
                0 => (0, 1),
                1 => (1, 0),
                _ => {
                    return Err(Error::InvalidInput(
                        "a fact names an input other than 0 or 1".into(),
                    ));
                }
            };
            let (Some(&bi), Some(&fi)) = (
                self.edge_base[side].get(f.edge.index()),
                self.face_of[other].get(f.face.index()),
            ) else {
                return Err(Error::InvalidInput(
                    "a fact names an edge or face not in its input".into(),
                ));
            };
            let base = &self.bases[bi];
            let surface = &self.faces[fi].dom.surface;
            let holds = (0..=4).all(|k| {
                let p = match &base.curve {
                    Some(c) => {
                        c.eval(base.range.0 + (base.range.1 - base.range.0) * k as f64 / 4.0)
                    }
                    None => base.pole,
                };
                csi::signed_distance(surface, p).abs() <= base.tol
            });
            if !holds {
                return Err(Error::InvalidInput(format!(
                    "the fact that edge {} of input {side} lies on face {} of the other does not \
                     hold",
                    f.edge.index(),
                    f.face.index()
                )));
            }
            self.on_face.insert((bi, fi));
        }
        Ok(())
    }

    /// The face pairs' meetings the caller gave, each curve checked on both faces' surfaces at
    /// even steps along it, ends included.
    fn take_cuts(&mut self, cuts: &[FaceCut]) -> Result<()> {
        const STEPS: usize = 64;
        for c in cuts {
            let (Some(&fa), Some(&fb)) = (
                self.face_of[0].get(c.faces[0].index()),
                self.face_of[1].get(c.faces[1].index()),
            ) else {
                return Err(Error::InvalidInput(
                    "a face cut names a face not in its input".into(),
                ));
            };
            let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
            let on = |p: Point3| {
                csi::signed_distance(sa, p).abs() <= tol::LINEAR
                    && csi::signed_distance(sb, p).abs() <= tol::LINEAR
            };
            let refused = || {
                Error::InvalidInput(format!(
                    "the meeting given for faces {} and {} does not lie on both",
                    c.faces[0].index(),
                    c.faces[1].index()
                ))
            };
            let mut curves = Vec::with_capacity(c.curves.len());
            for (curve, range) in &c.curves {
                let at = |k: usize| range.0 + (range.1 - range.0) * k as f64 / STEPS as f64;
                if !(0..=STEPS).all(|k| on(curve.eval(at(k)))) {
                    return Err(refused());
                }
                curves.push(ssi::SsiCurve {
                    curve: curve.clone(),
                    range: *range,
                    closed: curve.eval(range.0).dist(curve.eval(range.1)) <= tol::LINEAR,
                    tangent: ssi::tangent_at(sa, sb, curve.eval(at(STEPS / 2))),
                });
            }
            if !c.points.iter().all(|&p| on(p)) {
                return Err(refused());
            }
            self.cuts.insert((fa, fb), (curves, c.points.clone()));
        }
        Ok(())
    }

    /// Where the caller gave face pairs touch: each curve checked on both faces' surfaces at even
    /// steps along it, ends included; each point on both, where their normals are parallel within
    /// [`tol::TANGENT`]. A point's reach is the narrowest band either side of it, across the four
    /// bearings a quarter turn apart in its tangent plane, that the two stay within the tolerance
    /// of each other over.
    fn take_contacts(&mut self, contacts: &[Touching]) -> Result<()> {
        const STEPS: usize = 64;
        for c in contacts {
            let (Some(&fa), Some(&fb)) = (
                self.face_of[0].get(c.faces[0].index()),
                self.face_of[1].get(c.faces[1].index()),
            ) else {
                return Err(Error::InvalidInput(
                    "a contact names a face not in its input".into(),
                ));
            };
            let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
            // How far `p` lies off the farther of the two surfaces.
            let off = |p: Point3| {
                csi::signed_distance(sa, p)
                    .abs()
                    .max(csi::signed_distance(sb, p).abs())
            };
            let refused = |why: String| {
                Error::InvalidInput(format!(
                    "the contact given for faces {} and {} does not lie on both: {why}",
                    c.faces[0].index(),
                    c.faces[1].index()
                ))
            };
            match &c.at {
                Touched::Along(curve, r) => {
                    let at = |k: usize| r.0 + (r.1 - r.0) * k as f64 / STEPS as f64;
                    if let Some(p) = (0..=STEPS)
                        .map(|k| curve.eval(at(k)))
                        .find(|&p| off(p).is_nan() || off(p) > tol::LINEAR)
                    {
                        return Err(refused(format!(
                            "its curve passes {:.1e} off one at ({:.6}, {:.6}, {:.6})",
                            off(p),
                            p.x,
                            p.y,
                            p.z
                        )));
                    }
                    self.contacts
                        .entry((fa, fb))
                        .or_default()
                        .push((Rc::new(curve.clone()), *r));
                }
                &Touched::At(p) => {
                    let (ua, ub) = (sa.project(p), sb.project(p));
                    let na = sa.normal(ua.x, ua.y);
                    let at = format!("at ({:.6}, {:.6}, {:.6})", p.x, p.y, p.z);
                    if off(p).is_nan() || off(p) > tol::LINEAR {
                        return Err(refused(format!(
                            "its point lies {:.1e} off one {at}",
                            off(p)
                        )));
                    }
                    let sine = na.cross(sb.normal(ub.x, ub.y)).norm();
                    if sine.is_nan() || sine > tol::TANGENT {
                        return Err(refused(format!(
                            "their normals part by a sine of {sine:.1e} {at}"
                        )));
                    }
                    // The bearings are taken from the normal alone: at a pole of the surface's
                    // parameters, as on a cone's apex turned, the rate along one of them is
                    // rounding, and its direction whatever the platform's arithmetic makes it.
                    let e0 = na.any_perpendicular();
                    let e1 = na.cross(e0);
                    let reach = (0..4)
                        .map(|k| {
                            let (s, c) = (k as f64 * std::f64::consts::FRAC_PI_4).sin_cos();
                            contact::band(sa, sb, p, e0 * c + e1 * s)
                        })
                        .fold(f64::INFINITY, f64::min);
                    if reach.is_nan() || reach <= 0.0 {
                        return Err(refused(format!(
                            "they stay within the tolerance of each other nowhere about it {at}"
                        )));
                    }
                    self.touched
                        .entry((fa, fb))
                        .or_default()
                        .push(contact::Touch {
                            p,
                            reach: reach.max(tol::LINEAR),
                        });
                }
            }
        }
        Ok(())
    }

    /// Each edge base's faces, by face index.
    fn edge_faces(&self) -> HashMap<usize, Vec<usize>> {
        let mut out: HashMap<usize, Vec<usize>> = HashMap::default();
        for (f, face) in self.faces.iter().enumerate() {
            let b = self.breps[face.side];
            for &lp in &b.face(face.id).loops {
                for &c in &b.lp(lp).coedges {
                    let eb = self.edge_base[face.side][b.coedge(c).edge.index()];
                    let list = out.entry(eb).or_default();
                    if !list.contains(&f) {
                        list.push(f);
                    }
                }
            }
        }
        out
    }

    fn piece_inside(&self, pi: usize, fi: usize) -> bool {
        let ends = [0.0, 0.5, 1.0].map(|f| self.piece_point(pi, f));
        matches!(locate_piece(&self.faces[fi].dom, ends), Where::Inside(_))
    }

    /// [`Work::piece_inside`], given `mid`, where face `fi`'s domain locates the piece's middle.
    fn piece_inside_at(&self, pi: usize, fi: usize, mid: Where) -> bool {
        let ends = [0.0, 0.5, 1.0].map(|f| self.piece_point(pi, f));
        matches!(
            located_piece(&self.faces[fi].dom, ends, mid),
            Where::Inside(_)
        )
    }

    /// [`Work::piece_inside`], a point of the piece lying on the face where it is within the
    /// piece's own tolerance of its surface: for an imprint with a contact tolerance, whose laid
    /// faces' edges lie off their new surface by up to their tolerance.
    fn piece_inside_within(&self, pi: usize, fi: usize) -> bool {
        let reach = self.bases[self.pieces[pi].base].tol;
        if reach <= tol::LINEAR {
            return self.piece_inside(pi, fi);
        }
        let mid = self.faces[fi]
            .dom
            .locate_within(self.piece_point(pi, 0.5), reach);
        self.piece_inside_at(pi, fi, mid)
    }

    /// Step 2c: an edge lying on a face of the other solid cuts that face, as the face pair's
    /// intersection curve along it would: where the edge's own faces cross the face, and where they
    /// only touch it, a contact the result may keep both sides of.
    fn imprint_on_faces(&mut self) {
        for &(bi, fi) in &self.on_face {
            for &pi in &self.base_pieces[bi] {
                if self.bases[bi].curve.is_none() {
                    continue;
                }
                if self.piece_inside(pi, fi) && !self.cut_faces[pi].contains(&fi) {
                    self.cut_faces[pi].push(fi);
                }
            }
        }
    }

    /// Step 1: every meeting point. Edges' meetings with faces are placed last, once the faces'
    /// intersection curves are known.
    fn meet(&mut self) -> Result<()> {
        self.ctx.enter(Stage::Intersecting, None);
        self.pierce()?;
        self.ctx.poll()?;
        self.sheet_hits()?;
        self.cross_edges();
        self.ctx.poll()?;
        self.intersect_faces()?;
        self.place_hits();
        Ok(())
    }

    /// Places step 1a's meetings, steepest first, so where several computations find one grazing
    /// meeting the vertex is the one the best-conditioned of them found, whatever order they ran in.
    fn place_hits(&mut self) {
        let mut hits = std::mem::take(&mut self.hits);
        hits.sort_by(|a, b| {
            b.sine
                .total_cmp(&a.sine)
                .then_with(|| a.p.x.total_cmp(&b.p.x))
                .then_with(|| a.p.y.total_cmp(&b.p.y))
                .then_with(|| a.p.z.total_cmp(&b.p.z))
                .then_with(|| (a.base, a.face).cmp(&(b.base, b.face)))
        });
        let edge_faces = self.edge_faces();
        let mut cuts: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (bi, base) in self.bases.iter().enumerate() {
            if let BaseKind::Cut {
                fa,
                fb,
                tangent: false,
            } = base.kind
            {
                cuts.entry((fa.min(fb), fa.max(fb))).or_default().push(bi);
            }
        }
        let mut placed = Vec::with_capacity(hits.len());
        for h in hits {
            let (mut p, mut t, mut on) = (h.p, h.t, None);
            // The steepest crossing, then one on an exact curve, then the nearest. Crossings as
            // steep as each other but for rounding are one choice: a curve fitted to two surfaces
            // places the crossing only to its fit error, which can be near the tolerance, where an
            // exact curve of the edge's other face places it exactly.
            let mut best: Option<(f64, bool, f64)> = None;
            let own = edge_faces.get(&h.base).map_or(&[][..], Vec::as_slice);
            for &f in own {
                let key = (f.min(h.face), f.max(h.face));
                for &ci in cuts.get(&key).map_or(&[][..], Vec::as_slice) {
                    if let Some((q, tq, sine)) = self.crossing(ci, h, own) {
                        let d = q.dist(h.p);
                        let exact = !matches!(
                            self.bases[ci].curve.as_deref(),
                            Some(Curve::Intersection(_))
                        );
                        let better = best.is_none_or(|(s, x, bd)| {
                            if (sine - s).abs() > tol::ANGULAR {
                                sine > s
                            } else if exact != x {
                                exact
                            } else {
                                d < bd
                            }
                        });
                        if better {
                            (p, t, on, best) = (q, tq, Some(ci), Some((sine, exact, d)));
                        }
                    }
                }
            }
            let v = self.touch_vertex(p, t, h.base, h.face, on);
            // Two surfaces each known to the tolerance fix where they cross to the tolerance over
            // the sine between them: a grazing meeting lies that far along the graze.
            let reach = (tol::LINEAR / h.sine.max(1e-12)).min(GRAZE_REACH);
            if reach > tol::LINEAR {
                let pairs = own.iter().map(|&f| (f.min(h.face), f.max(h.face), reach));
                self.meetings.entry(v).or_default().extend(pairs);
            }
            if h.sine <= tol::TANGENT {
                self.met.push((v, h.base, h.face));
            }
            placed.push((h, v));
        }
        for (h, v) in placed {
            let own = edge_faces.get(&h.base).map_or(&[][..], Vec::as_slice);
            for &f in own {
                let key = (f.min(h.face), f.max(h.face));
                for &ci in cuts.get(&key).map_or(&[][..], Vec::as_slice) {
                    for p in self.crossings_beside(ci, h, v, own) {
                        self.vertex(p);
                    }
                }
            }
        }
    }

    /// Where intersection curve `ci` crosses the edge of hit `h` at no vertex, either side of where
    /// it passes the hit's vertex `v` too far off to be cut there. An edge that dips through a face
    /// by no more than the tolerance meets it once, though it crosses it on both sides of the dip.
    /// Between the two crossings the curve lies outside the edge's other face by the dip's depth
    /// over the sine between the faces it is cut from, however far that is: it is cut at each.
    fn crossings_beside(&self, ci: usize, h: Hit, v: usize, own: &[usize]) -> Vec<Point3> {
        let (cut, edge) = (&self.bases[ci], &self.bases[h.base]);
        let (Some(c), Some(e), BaseKind::Cut { fa, fb, .. }, [f, g]) =
            (&cut.curve, &edge.curve, cut.kind, own)
        else {
            return Vec::new();
        };
        let pair = (fa.min(fb), fa.max(fb));
        let cut_at = |u: usize, p: Point3| {
            let met = self.meetings.get(&u).into_iter().flatten();
            let reach = met.filter(|m| (m.0, m.1) == pair).map(|m| m.2);
            self.pool[u].dist(p) <= reach.fold(self.vtol[u], f64::max)
        };
        let (_, s) = csi::curve_distance(c, cut.range, self.pool[v]);
        let q = c.eval(s);
        let on_edge = |p: Point3| csi::curve_distance(e, edge.range, p).1;
        let dips = csi::signed_distance(&self.faces[h.face].dom.surface, e.eval(on_edge(q)));
        if cut_at(v, q) || dips.abs() > tol::LINEAR || self.cut_inside_both(ci, q) {
            return Vec::new();
        }
        let across = &self.faces[if *f == fa || *f == fb { *g } else { *f }]
            .dom
            .surface;
        let before = csi::curve_surface(c, (cut.range.0, s), across).ts;
        let after = csi::curve_surface(c, (s, cut.range.1), across).ts;
        let round = |x: Option<&f64>| x.copied().filter(|_| cut.closed);
        let sides = [
            before.last().copied().or(round(after.last())),
            after.first().copied().or(round(before.first())),
        ];
        sides
            .into_iter()
            .flatten()
            .filter_map(|x| {
                let p = c.eval(x);
                let t = on_edge(p);
                let (p, ..) = self.crossing(ci, Hit { p, t, ..h }, own)?;
                (0..self.pool.len()).all(|u| !cut_at(u, p)).then_some(p)
            })
            .collect()
    }

    /// Where intersection curve `ci`, of one of the faces `own` of the hit's edge and the hit's face,
    /// crosses the edge within the band where the edge stays on the face from the hit. Where the
    /// faces nearly coincide, the edge grazes the face and the hit can lie anywhere in that band;
    /// the crossing lies on the curve the faces are cut along, and is no worse placed, since inside
    /// the edge's own face the edge crosses the curve at least as steeply as it crosses the face.
    fn crossing(&self, ci: usize, h: Hit, own: &[usize]) -> Option<(Point3, f64, f64)> {
        let cut = &self.bases[ci];
        let edge = &self.bases[h.base];
        let (c, e) = (cut.curve.as_ref()?, edge.curve.as_ref()?);
        let BaseKind::Cut { fa, fb, .. } = cut.kind else {
            return None;
        };
        let mine = if own.contains(&fa) { fa } else { fb };
        // The edge's other face: the curve crosses it where it crosses the edge.
        let across = match own {
            [f, g] => Some(&self.faces[if *f == mine { *g } else { *f }].dom.surface),
            _ => None,
        };
        let (mut q, mut tq, sine) =
            csi::curve_curve_near(c, cut.range, e, edge.range, h.p, h.t, across)?;
        let face = &self.faces[h.face];
        // A fitted cut curve puts the crossing off the exact surfaces by its fit error; where the
        // three surfaces fix a point within the tolerance of it, that point is the meeting.
        if let Some(b) = across {
            let exact = csi::on_three([&self.faces[mine].dom.surface, b, &face.dom.surface], q)
                .filter(|x| x.dist(q) <= tol::LINEAR)
                .map(|x| (x, csi::curve_distance(e, edge.range, x)))
                .filter(|(_, (d, _))| *d <= tol::LINEAR);
            if let Some((x, (_, tx))) = exact {
                (q, tq) = (x, tx);
            }
        }
        let grazes = |k: usize| {
            let m = e.eval(h.t + (tq - h.t) * k as f64 / 16.0);
            csi::signed_distance(&face.dom.surface, m).abs() <= tol::LINEAR
        };
        // On the edge, the point is on its own faces; where the hit was, it is on the face.
        ((0..=16).all(grazes)
            && (q.dist(h.p) <= tol::LINEAR || face.dom.locate(q) != Where::Outside))
            .then_some((q, tq, sine))
    }

    /// The vertex where base `bi` meets face `fi` at `p`, its parameter `t`. Where the edge only
    /// touches the face, rounding hides the gap along a band, and the meeting found can lie
    /// anywhere in it: a vertex already on both, with the edge within the tolerance of the face
    /// all the way to it, is the same meeting, as two crossings with no excursion past the
    /// tolerance between them are one touching point. A meeting placed on intersection curve `on`
    /// is only that curve's: a vertex off it is another meeting in the same band, unless an earlier
    /// hit left it where it was found, on no curve. That one is this meeting, found from the other
    /// solid's edge, and anywhere in the band: it moves onto the curve, so the two solids' edges
    /// and the curve all pass one vertex where they cross.
    fn touch_vertex(
        &mut self,
        p: Point3,
        t: f64,
        bi: usize,
        fi: usize,
        on: Option<usize>,
    ) -> usize {
        let bt = self.bases[bi].tol;
        if bt > tol::LINEAR || self.widest > tol::LINEAR {
            // A meeting on a tolerant edge takes the edge's tolerance (Jackson 1995).
            if let Some(i) = self.coincident_vertex(p, bt) {
                return i;
            }
            if bt > tol::LINEAR {
                return self.vertex_with(p, bt);
            }
        }
        let base = &self.bases[bi];
        let curve = base.curve.clone().expect("pierced edges have curves");
        let range = base.range;
        let surface = &self.faces[fi].dom.surface;
        let near = |d: f64| d.abs() <= tol::LINEAR;
        let on_cut = |q: Point3| {
            on.is_none_or(|ci| {
                let cut = &self.bases[ci];
                let c = cut.curve.as_ref().expect("cuts have curves");
                csi::within(c, cut.range, q, tol::LINEAR)
            })
        };
        let c = cell(p);
        let mut best: Option<(f64, usize)> = None;
        let mut placed_here = false;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(ids) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &i in ids {
                        let q = self.pool[i];
                        let d = q.dist(p);
                        if d <= tol::LINEAR {
                            return i;
                        }
                        if d > CELL || best.is_some_and(|b| b.0 <= d) {
                            continue;
                        }
                        let (off, tq) = csi::curve_distance(&curve, range, q);
                        let along = (1..8).all(|k| {
                            let m = curve.eval(t + (tq - t) * k as f64 / 8.0);
                            near(csi::signed_distance(surface, m)) || csi::near_spindle(surface, m)
                        });
                        let unplaced =
                            on.is_some() && self.unplaced.get(&i).is_some_and(|&r| d <= r);
                        // A vertex where the cut's two faces are tangent and its branches cross,
                        // as where two rounds' contacts cross on a face both are tangent to, is
                        // on the cut though its trace passes it only to within the reach there.
                        let branch = || {
                            on.is_some_and(|ci| {
                                let cut = &self.bases[ci];
                                let BaseKind::Cut { fa, fb, .. } = cut.kind else {
                                    return false;
                                };
                                let c = cut.curve.as_ref().expect("cuts have curves");
                                let (dc, _) = csi::curve_distance(c, cut.range, q);
                                self.branch_point(Some((fa, fb)), i, dc)
                            })
                        };
                        // A vertex that carries a tolerance of its own, as one a boolean placed
                        // where two solids graze does, is on the edge and on the face within
                        // that: the edge that ends at it comes only so near it.
                        let held = tol::between(tol::LINEAR, self.vtol[i]);
                        if off <= held
                            && csi::signed_distance(surface, q).abs() <= held
                            && along
                            && (unplaced || on_cut(q) || branch())
                        {
                            best = Some((d, i));
                            placed_here = unplaced && !on_cut(q);
                        }
                    }
                }
            }
        }
        match best {
            Some((_, i)) => {
                if placed_here {
                    self.pool[i] = p;
                    self.grid.entry(cell(p)).or_default().push(i);
                    self.unplaced.remove(&i);
                }
                i
            }
            None => {
                let v = self.vertex(p);
                if on.is_none() {
                    self.unplaced.insert(v, GRAZE_REACH);
                }
                v
            }
        }
    }

    /// Step 1b: where edges of the two solids cross; this is what places vertices where a face's
    /// boundary crosses a coincident face's.
    fn cross_edges(&mut self) {
        let found = self.edge_crossings(&self.edge_base[0], &self.edge_base[1]);
        self.place_edge_crossings(found);
        self.graze_edges();
    }

    fn edge_crossings(&self, left: &[usize], right: &[usize]) -> Vec<(Point3, f64, usize, usize)> {
        let mut found = Vec::new();
        for (ba, bb) in self.edge_pairs(left, right) {
            let (a, b) = (&self.bases[ba], &self.bases[bb]);
            let (Some(ca), Some(cb)) = (&a.curve, &b.curve) else {
                continue;
            };
            let t = a.tol.max(b.tol);
            found.extend(
                csi::curve_curve(ca, a.range, cb, b.range)
                    .into_iter()
                    .map(|p| (p, t, ba, bb)),
            );
        }
        found
    }

    /// The pairs of edge bases, one of `left` and one of `right`, both with curves, whose boxes
    /// meet within their tolerances and that may be near: those [`Work::edge_crossings`] crosses.
    fn edge_pairs(&self, left: &[usize], right: &[usize]) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for &ba in left {
            let a = &self.bases[ba];
            if a.curve.is_none() {
                continue;
            }
            for &bb in right {
                let b = &self.bases[bb];
                if b.curve.is_some()
                    && overlap(&padded(&a.bbox, tol::between(a.tol, b.tol)), &b.bbox)
                    && self.edges_near(ba, bb)
                {
                    out.push((ba, bb));
                }
            }
        }
        out
    }

    /// [`Work::edge_crossings`] of each pair of base lists in `lists`, in order. Two curves one of
    /// which is a spline are crossed by a search, and where two pairs or more are, they are crossed
    /// ahead on as many threads as the machine offers, each from copies of its two curves, so the
    /// crossings are those found on one thread. Other curves cross in closed form, in less time
    /// than a thread takes to start.
    fn edge_crossings_each(
        &self,
        lists: &[(Vec<usize>, Vec<usize>)],
    ) -> Result<Vec<Vec<EdgeCrossing>>> {
        let pairs: Vec<Vec<(usize, usize)>> = lists
            .iter()
            .map(|(left, right)| self.edge_pairs(left, right))
            .collect();
        let tests: Vec<(usize, usize)> = pairs.iter().flatten().copied().collect();
        let searched = |bi: usize| {
            matches!(
                self.bases[bi].curve.as_deref(),
                Some(Curve::BSpline(_) | Curve::Nurbs(_) | Curve::Intersection(_))
            )
        };
        let ahead: Vec<usize> = (0..tests.len())
            .filter(|&i| searched(tests[i].0) || searched(tests[i].1))
            .collect();
        let mut points: Vec<Option<Vec<Point3>>> = vec![None; tests.len()];
        if ahead.len() > 1 {
            let mut copies: HashMap<usize, (Curve, (f64, f64))> = HashMap::default();
            for &bi in ahead.iter().flat_map(|&i| [&tests[i].0, &tests[i].1]) {
                if let Some(c) = &self.bases[bi].curve {
                    copies
                        .entry(bi)
                        .or_insert_with(|| ((**c).clone(), self.bases[bi].range));
                }
            }
            let ctx = self.ctx;
            let found = crate::threads::map(ahead.len(), ahead.len(), |k| {
                let (ba, bb) = tests[ahead[k]];
                let ((ca, ra), (cb, rb)) = (&copies[&ba], &copies[&bb]);
                ctx.poll().map(|()| csi::curve_curve(ca, *ra, cb, *rb))
            });
            for (&i, at) in ahead.iter().zip(found) {
                points[i] = Some(at?);
            }
        }
        let mut points = points.into_iter();
        let mut out = Vec::with_capacity(pairs.len());
        for list in &pairs {
            let mut found = Vec::new();
            for &(ba, bb) in list {
                let (a, b) = (&self.bases[ba], &self.bases[bb]);
                let at = points
                    .next()
                    .expect("one test per pair")
                    .unwrap_or_else(|| {
                        let (Some(ca), Some(cb)) = (&a.curve, &b.curve) else {
                            unreachable!("edge_pairs pairs bases with curves")
                        };
                        csi::curve_curve(ca, a.range, cb, b.range)
                    });
                let t = a.tol.max(b.tol);
                found.extend(at.into_iter().map(|p| (p, t, ba, bb)));
            }
            out.push(found);
        }
        Ok(out)
    }

    fn place_edge_crossings(&mut self, found: Vec<(Point3, f64, usize, usize)>) {
        for (p, t, ba, bb) in found {
            if t <= tol::LINEAR && self.touching_vertex(p, ba, bb).is_some() {
                continue;
            }
            // Two edges crossing at a shallow angle fix their crossing only loosely along them:
            // to the tolerance over the sine between them. Edges crossing square fix it to the
            // tolerance, and a meeting of other edges further off is another one.
            let v = self.vertex_with(p, t);
            if t <= tol::LINEAR && v >= self.inputs {
                let tangent = |b: usize| -> Option<Vec3> {
                    let base = &self.bases[b];
                    let c = base.curve.as_ref()?;
                    let (_, at) = csi::curve_distance(c, base.range, p);
                    c.d1(at).1.unit()
                };
                let sine = match (tangent(ba), tangent(bb)) {
                    (Some(x), Some(y)) => x.cross(y).norm(),
                    _ => 0.0,
                };
                let reach = (tol::LINEAR / sine.max(1e-12)).min(GRAZE_REACH);
                let r = self.unplaced.entry(v).or_insert(0.0);
                *r = r.max(reach);
            }
        }
    }

    /// Step 1b, after the meetings: where edges of the two solids run within [`csi::GRAZE_GAP`] of
    /// each other and cross ([`csi::grazing`]). A seam bounds no material and is left out.
    fn graze_edges(&mut self) {
        let owners = self.edge_faces();
        let seam = |b: usize| owners.get(&b).is_some_and(|f| f.len() == 1);
        let mut parts = Vec::new();
        // Meetings the closed forms and steps missed: two splines a hair apart cross at angles of
        // 1e-7 rad, where only the gap's least finds them.
        for &ba in &self.edge_base[0] {
            let a = &self.bases[ba];
            let Some(ca) = &a.curve else { continue };
            if a.tol > tol::LINEAR || seam(ba) {
                continue;
            }
            for &bb in &self.edge_base[1] {
                let b = &self.bases[bb];
                let Some(cb) = &b.curve else { continue };
                if b.tol > tol::LINEAR
                    || seam(bb)
                    || !overlap(&padded(&a.bbox, tol::LINEAR), &b.bbox)
                    || !self.edges_near(ba, bb)
                {
                    continue;
                }
                parts.extend(csi::grazing(ca, a.range, cb, b.range));
            }
        }
        for p in parts {
            if self.pool.iter().all(|q| q.dist(p) > csi::GRAZE_GAP) {
                self.vertex(p);
            }
        }
    }

    /// A pool vertex on both edges `ba` and `bb` near their meeting `p`, the two staying within the
    /// tolerance of each other all the way from it to `p`. Where edges touch rather than cross,
    /// rounding hides the gap along a band and the meeting found can lie anywhere in it; a vertex
    /// already on both in that band is the same meeting.
    fn touching_vertex(&self, p: Point3, ba: usize, bb: usize) -> Option<usize> {
        let near = |d: f64| d <= tol::LINEAR;
        let (a, b) = (&self.bases[ba], &self.bases[bb]);
        let (ca, cb) = (a.curve.as_ref()?, b.curve.as_ref()?);
        let (_, tp) = csi::curve_distance(ca, a.range, p);
        let c = cell(p);
        let mut best: Option<(f64, usize)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let Some(ids) = self.grid.get(&[c[0] + dx, c[1] + dy, c[2] + dz]) else {
                        continue;
                    };
                    for &i in ids {
                        let q = self.pool[i];
                        let d = q.dist(p);
                        if d > CELL || best.is_some_and(|x| x.0 <= d) {
                            continue;
                        }
                        let (off_a, tq) = csi::curve_distance(ca, a.range, q);
                        if !near(off_a) || !csi::within(cb, b.range, q, tol::LINEAR) {
                            continue;
                        }
                        let along = (1..8).all(|k| {
                            let m = ca.eval(tp + (tq - tp) * k as f64 / 8.0);
                            csi::within(cb, b.range, m, tol::LINEAR)
                        });
                        if along {
                            best = Some((d, i));
                        }
                    }
                }
            }
        }
        best.map(|x| x.1)
    }

    /// Step 1c: every face pair's intersection curves, and coincident pairs.
    fn intersect_faces(&mut self) -> Result<()> {
        let pairs: Vec<(usize, usize)> = self.face_of[0]
            .iter()
            .flat_map(|&fa| self.face_of[1].iter().map(move |&fb| (fa, fb)))
            .filter(|&(fa, fb)| {
                overlap(&self.faces[fa].bbox, &self.faces[fb].bbox) && self.faces_near(fa, fb)
            })
            .collect();
        let owners = self.edge_faces();
        let ctx = self.ctx;
        for (fa, fb) in ctx.counting(Stage::Intersecting, pairs.into_iter()) {
            ctx.poll()?;
            let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
            if ssi::same_rulings(sa, sb)
                || ssi::same_domain_faces(&self.faces[fa].dom, &self.faces[fb].dom)
            {
                self.sheets_cross(fa, fb)?;
                self.coincident.push((fa, fb));
                continue;
            }
            let (ba, bb) = (&self.faces[fa].bbox, &self.faces[fb].bbox);
            let mut region = Aabb {
                min: Vec3::new(
                    ba.min.x.max(bb.min.x),
                    ba.min.y.max(bb.min.y),
                    ba.min.z.max(bb.min.z),
                ),
                max: Vec3::new(
                    ba.max.x.min(bb.max.x),
                    ba.max.y.min(bb.max.y),
                    ba.max.z.min(bb.max.z),
                ),
            };
            region = padded(&region, 1e-3 * (ba.diagonal() + bb.diagonal()) + 1e-4);
            // Edges of one face lying on the other's surface: the faces' contact along each is that
            // edge.
            let on_edges: Vec<usize> = self
                .on_face
                .iter()
                .filter(|&&(bi, f)| {
                    let own = owners.get(&bi).map_or(&[][..], Vec::as_slice);
                    (f == fb && own.contains(&fa)) || (f == fa && own.contains(&fb))
                })
                .map(|&(bi, _)| bi)
                .collect();
            // On the edge, or where the faces are tangent along it, within the band either side
            // of it where they stay within the tolerance of each other: a trace there is noise.
            // `past` widens the edge's range by that many times its length at either end.
            let along_past = |bi: usize, p: Point3, past: f64| {
                let base = &self.bases[bi];
                let (t0, t1) = base.range;
                let range = (t0 - past * (t1 - t0), t1 + past * (t1 - t0));
                base.curve.as_ref().is_some_and(|c| {
                    let (d, t) = csi::curve_distance(c, range, p);
                    let (q, dir) = c.d1(t);
                    d <= base.tol || d <= crossing_spread(sa, sb, q, dir, base.tol)
                })
            };
            let along = |bi: usize, p: Point3| along_past(bi, p, 0.0);
            // A tolerant edge lying on the other face is where the two faces meet; within its tube
            // they lie within its tolerance of each other, so a trace there finds only noise.
            // So is an edge lying on the other face where the two are tangent along it, within the
            // band either side where they stay within the tolerance of each other.
            let tangent_band = |b: &Base| {
                let c = b.curve.as_ref()?;
                let band = (1..8)
                    .map(|k| {
                        let t = b.range.0 + (b.range.1 - b.range.0) * k as f64 / 8.0;
                        contact::band(sa, sb, c.eval(t), c.d1(t).1)
                    })
                    .fold(f64::INFINITY, f64::min);
                (band > 0.0).then_some(band)
            };
            let tubes: Vec<(Rc<Curve>, (f64, f64), f64)> = on_edges
                .iter()
                .map(|&bi| &self.bases[bi])
                .filter_map(|b| {
                    let width = if b.tol > tol::LINEAR {
                        2.0 * b.tol
                    } else {
                        tangent_band(b)?
                    };
                    Some((b.curve.clone()?, b.range, width))
                })
                .collect();
            // Where the caller gave curves the faces touch along, the rest of their meeting is
            // looked for from seeds on both faces and off the band about each curve. A branch that
            // reaches either face from outside it crosses that face's boundary where an edge meets
            // the other face, which step 1a found and which is among the seeds; so seeds off a face
            // find nothing on it that those do not, and near a contact they find the touching of the
            // surfaces carried on past the faces, which has no place a trace can settle.
            let given_touch = self.contacts.get(&(fa, fb)).cloned().unwrap_or_default();
            let given_points = self.touched.get(&(fa, fb)).cloned().unwrap_or_default();
            let near_touch = |p: Point3| {
                given_touch.iter().any(|(c, r)| {
                    let (d, t) = csi::curve_distance(c, *r, p);
                    let (q, dir) = c.d1(t);
                    d <= crossing_spread(sa, sb, q, dir, tol::LINEAR).max(2.0 * tol::LINEAR)
                })
            };
            let mut touches: Vec<contact::Touch> = Vec::new();
            let result = {
                // The inputs' vertices, then the edges' meetings with faces, then the rest: a
                // trace starts from the first seed on its branch.
                let (inputs, found) = self.pool.split_at(self.inputs);
                let known = inputs
                    .iter()
                    .chain(self.hits.iter().map(|h| &h.p))
                    .chain(found);
                let (da, db) = (&self.faces[fa].dom, &self.faces[fb].dom);
                let pool = &self.pool;
                let touches = &mut touches;
                let mut seeds = || {
                    *touches = known_touches(pool, sa, sb, &region);
                    touches.extend(given_points.iter().cloned());
                    let mut out = seeds_for(known.clone(), da, db, &region);
                    out.retain(|&p| !touches.iter().any(|t| p.dist(t.p) <= t.reach));
                    out.retain(|&p| {
                        !tubes
                            .iter()
                            .any(|(c, r, w)| csi::curve_distance(c, *r, p).0 <= *w)
                    });
                    if !given_touch.is_empty() {
                        out.retain(|&p| {
                            da.locate(p) != Where::Outside
                                && db.locate(p) != Where::Outside
                                && !near_touch(p)
                        });
                    }
                    // A point the caller gave where the faces touch is one of both surfaces, so a
                    // walk that a seed beside it settles onto and that finds no curve leaving it
                    // is that touch.
                    out.extend(given_points.iter().map(|t| t.p));
                    out
                };
                let (xa, xb) = (&self.faces[fa], &self.faces[fb]);
                let faces = ssi::Faces {
                    a: self.breps[xa.side].held_memo(xa.id),
                    b: self.breps[xb.side].held_memo(xb.id),
                };
                let given = self.cuts.get(&(fa, fb)).cloned();
                let found = match given {
                    Some((curves, points)) => Ok(Ssi::Curves { curves, points }),
                    None => ssi::intersect_in(ctx, Some(faces), sa, sb, &region, &mut seeds),
                };
                match found {
                    Ok(r) => r,
                    Err(Error::Canceled) => return Err(Error::Canceled),
                    // Faces that meet along a tolerant edge lying on both are that contact, as
                    // Jackson's face-face step leaves to edge-face coincidence; the checker still
                    // reads the result for faces that pass through each other elsewhere.
                    Err(_) if !tubes.is_empty() => Ssi::Curves {
                        curves: Vec::new(),
                        points: Vec::new(),
                    },
                    Err(e) => return Err(self.at_faces(e, &[fa, fb])),
                }
            };
            let Ssi::Curves { mut curves, points } = result else {
                self.coincident.push((fa, fb));
                continue;
            };
            // A trace along a given contact is that contact found again, less well: the contact
            // stands for it.
            if !given_touch.is_empty() {
                curves.retain(|c| {
                    !(0..=8).all(|k| {
                        near_touch(
                            c.curve
                                .eval(c.range.0 + (c.range.1 - c.range.0) * k as f64 / 8.0),
                        )
                    })
                });
                for (c, r) in &given_touch {
                    let mid = c.eval(0.5 * (r.0 + r.1));
                    curves.push(ssi::SsiCurve {
                        curve: (**c).clone(),
                        range: *r,
                        closed: c.eval(r.0).dist(c.eval(r.1)) <= tol::LINEAR,
                        tangent: ssi::tangent_at(sa, sb, mid),
                    });
                }
            }
            // Where the surfaces touch at a known vertex and nowhere else near it, a trace that
            // stays within the touch's reach found only that vertex.
            curves.retain(|c| {
                !touches.iter().any(|t| {
                    (0..=8).all(|k| {
                        let x = c.range.0 + (c.range.1 - c.range.0) * k as f64 / 8.0;
                        c.curve.eval(x).dist(t.p) <= t.reach
                    })
                })
            });
            // So is a trace along an edge the faces are tangent along that runs on past its ends
            // along its curve, where the surfaces stay tangent beyond them: the region it traces in
            // reaches beyond the faces, and a point off either face is no meeting of the two. The
            // surfaces stay tangent as far as they run, which may be many times the edge's length
            // (a round's contact line with a wall, of which the edge is the stretch a cap covers),
            // and there the trace's own points say so, wherever the edge's curve carried on would
            // have come to.
            let off = |p: Point3| {
                self.faces[fa].dom.locate(p) == Where::Outside
                    || self.faces[fb].dom.locate(p) == Where::Outside
            };
            curves.retain(|c| {
                let x = |k: usize| c.range.0 + (c.range.1 - c.range.0) * k as f64 / 8.0;
                let at = |k: usize| c.curve.eval(x(k));
                // Where the surfaces are tangent at the trace's own point, along its own direction;
                // or where they do not pass through each other beside it by more than the
                // tolerance. A trace beside a curve the surfaces are tangent along lies a little
                // off it, where their normals differ by the gap's bend times that little, which
                // need not be within the tangent angle.
                let touching = |k: usize| {
                    let dir = c.curve.d1(x(k)).1;
                    contact::band(sa, sb, at(k), dir) > 0.0
                        || contact::dip(sa, sb, at(k), dir).is_some_and(|d| d <= tol::LINEAR)
                };
                !on_edges.iter().any(|&bi| {
                    let tangent = tangent_band(&self.bases[bi]).is_some();
                    (0..=8).all(|k| {
                        along(bi, at(k))
                            || tangent && off(at(k)) && (along_past(bi, at(k), 1.0) || touching(k))
                    })
                })
            });
            for p in points {
                if self.faces[fa].dom.locate(p) != Where::Outside
                    && self.faces[fb].dom.locate(p) != Where::Outside
                {
                    let v = self
                        .same_meeting(p, fa, fb)
                        .unwrap_or_else(|| self.vertex(p));
                    self.touch_points.push(v);
                }
            }
            for c in curves {
                let bbox = curve_bbox(&c.curve, c.range);
                self.bases.push(Base {
                    pole: c.curve.eval(c.range.0),
                    curve: Some(Rc::new(c.curve)),
                    range: c.range,
                    v0: None,
                    v1: None,
                    closed: c.closed,
                    bbox,
                    kind: BaseKind::Cut {
                        fa,
                        fb,
                        tangent: c.tangent,
                    },
                    tol: tol::LINEAR,
                });
            }
        }
        Ok(())
    }

    /// Where an edge lying on the spline surface of a face of the other solid passes through the
    /// face on another sheet of that surface, where it crosses itself: meetings the edge's lying
    /// on the surface hides from [`Work::pierce`], which a point of the edge projects to the sheet
    /// it lies on.
    fn sheet_hits(&mut self) -> Result<()> {
        let mut found = Vec::new();
        for &(bi, fi) in &self.on_face {
            let dom = &self.faces[fi].dom;
            let base = &self.bases[bi];
            let (Surface::Nurbs(n), Some(curve)) = (&dom.surface, &base.curve) else {
                continue;
            };
            let reach = padded(&base.bbox, base.tol);
            let (lo, hi) = (dom.lo, dom.hi);
            // A patch the curve passes through: the curve within its box's half diagonal of
            // its middle.
            let on_edge = Part {
                patch: &|b: &fold::Bezier| {
                    let bb = b.bbox();
                    overlap(&bb, &reach)
                        && csi::curve_distance(curve, base.range, bb.center()).0
                            <= 0.5 * bb.diagonal() + base.tol
                },
                at: &|uv: Vec2| {
                    csi::curve_distance(curve, base.range, dom.surface.eval(uv.x, uv.y)).0
                        <= base.tol
                },
                curve: Some((curve, base.range)),
                plane: None,
            };
            let in_face = Part {
                patch: &|b: &fold::Bezier| {
                    b.lo.x <= hi.x && lo.x <= b.hi.x && b.lo.y <= hi.y && lo.y <= b.hi.y
                },
                at: &|uv: Vec2| dom.winding(uv) != 0,
                curve: None,
                plane: None,
            };
            let crossings = fold::along_edge(n, &on_edge, &in_face)
                .map_err(|u| undecided("an edge lying on a face's spline surface", u))?;
            for x in crossings {
                let (_, t) = csi::curve_distance(curve, base.range, x.p);
                let tangent = curve.d1(t).1.unit_or_zero();
                let normal = dom.surface.normal(x.second.x, x.second.y);
                found.push(Hit {
                    p: x.p,
                    t,
                    base: bi,
                    face: fi,
                    sine: tangent.dot(normal).abs(),
                });
            }
        }
        self.hits.extend(found);
        Ok(())
    }

    /// Where the one spline surface faces `fa` and `fb` lie on crosses itself between them: a point
    /// of one face on one sheet that is a point of the other on another. Overlaying the faces on
    /// the surface's parameters takes a point of space to one of them, so there the faces' crossing
    /// through each other is not found. Refused as unsupported where it does, or where whether it
    /// does is not decided.
    fn sheets_cross(&self, fa: usize, fb: usize) -> Result<()> {
        let (da, db) = (&self.faces[fa].dom, &self.faces[fb].dom);
        let Surface::Nurbs(n) = &da.surface else {
            return Ok(());
        };
        if da.surface != db.surface {
            return Ok(());
        }
        let meets = |d: &Domain, b: &fold::Bezier| {
            b.lo.x <= d.hi.x && d.lo.x <= b.hi.x && b.lo.y <= d.hi.y && d.lo.y <= b.hi.y
        };
        let first = Part {
            patch: &|b: &fold::Bezier| meets(da, b),
            at: &|uv: Vec2| da.winding(uv) != 0,
            curve: None,
            plane: None,
        };
        let second = Part {
            patch: &|b: &fold::Bezier| meets(db, b),
            at: &|uv: Vec2| db.winding(uv) != 0,
            curve: None,
            plane: None,
        };
        match fold::crossing(n, &first, &second) {
            Ok(None) => Ok(()),
            Ok(Some(x)) => Err(Error::Unsupported(format!(
                "two faces lie on one spline surface that crosses itself at ({:.6}, {:.6}, \
                 {:.6}), where they meet on two of its sheets: overlaying them on its parameters \
                 misses that meeting",
                x.p.x, x.p.y, x.p.z
            ))),
            Err(u) => Err(undecided("two faces lying on one spline surface", u)),
        }
    }

    /// A vertex beside an edge of its own input, away from the other boundary.
    /// Splitting the edge there can turn the two sides of a thin tip into
    /// one piece with four uses. Keep any possible contact with the other
    /// input, including where its surface has no closed-form distance.
    fn away_from_cut(&self, bi: usize, vi: usize) -> bool {
        if self.breps.len() != 2 || vi >= self.inputs || self.meetings.contains_key(&vi) {
            return false;
        }
        let Some(side) = self
            .edge_base
            .iter()
            .position(|es| es.binary_search(&bi).is_ok())
        else {
            return false;
        };
        if !self.vmap[side].contains(&vi) || self.vmap[1 - side].contains(&vi) {
            return false;
        }
        let p = self.pool[vi];
        let pad = self.cap + self.widest + csi::GRAZE_GAP;
        self.faces.iter().filter(|f| f.side != side).all(|f| {
            let s = &f.dom.surface;
            (0..3).any(|k| p[k] < f.bbox.min[k] - pad || p[k] > f.bbox.max[k] + pad)
                || (csi::ray_surface_is_closed_form(s) || matches!(s, Surface::Torus(_)))
                    && csi::signed_distance(s, p).abs() > pad
        })
    }

    /// The vertices that lie inside a base's range, as `(parameter, vertex, distance)` in order.
    /// The pool vertices within reach of base `bi`'s box: those `points` (a hierarchy over the
    /// first `indexed` of the pool) finds there, and every vertex added since.
    fn splits(&self, bi: usize, points: &Bvh, indexed: usize) -> Vec<(f64, usize, f64)> {
        let base = &self.bases[bi];
        let Some(curve) = &base.curve else {
            return Vec::new();
        };
        let cut = match base.kind {
            BaseKind::Cut { fa, fb, .. } => Some((fa.min(fb), fa.max(fb))),
            _ => None,
        };
        // A meeting of the cut's own two faces is on the cut, however loosely a graze placed it.
        let grazing = |vi: usize| -> f64 {
            let met = self.meetings.get(&vi).into_iter().flatten();
            met.filter(|m| Some((m.0, m.1)) == cut)
                .map(|m| m.2)
                .fold(0.0, f64::max)
        };
        let reach = if cut.is_some() { GRAZE_REACH } else { 0.0 };
        let bb = padded(&base.bbox, base.tol + self.widest + reach);
        let mut near = Vec::new();
        points.query(&bb, &mut near);
        near.extend(indexed..self.pool.len());
        near.sort_unstable();
        // A loop traced through a sharp tip, where its two branches meet at a corner, starts and
        // ends there; a smooth loop's ends are one point of it.
        let corner = {
            let (a, b) = (
                curve.d1(base.range.0).1.unit(),
                curve.d1(base.range.1).1.unit(),
            );
            a.zip(b)
                .is_some_and(|(a, b)| a.cross(b).norm() > tol::TANGENT || a.dot(b) < 0.0)
        };
        let mut out: Vec<(f64, usize, f64)> = Vec::new();
        for vi in near {
            let p = self.pool[vi];
            if Some(vi) == base.v0 || Some(vi) == base.v1 {
                continue;
            }
            if !(0..3).all(|k| p[k] >= bb.min[k] && p[k] <= bb.max[k]) {
                continue;
            }
            let (d, t) = csi::curve_distance(curve, base.range, p);
            let within = tol::between(base.tol, self.vtol[vi]).max(grazing(vi));
            if tol::within(d, within, p) || (d <= GRAZE_REACH && self.branch_point(cut, vi, d)) {
                if cut.is_none() && self.away_from_cut(bi, vi) {
                    continue;
                }
                out.push((t, vi, d));
                // A curve that crosses itself, as where a plane cuts a swept sheet trimmed where
                // it runs into itself, passes such a vertex twice, as does a loop at its corner.
                let gap = 1e-3 * (base.range.1 - base.range.0);
                for (lo, hi) in [(base.range.0, t - gap), (t + gap, base.range.1)] {
                    if hi - lo <= gap {
                        continue;
                    }
                    let (d2, t2) = csi::curve_distance(curve, (lo, hi), p);
                    let from =
                        t2 - lo > 0.5 * gap || (corner && lo == base.range.0 && base.v0.is_none());
                    let to =
                        hi - t2 > 0.5 * gap || (corner && hi == base.range.1 && base.v1.is_none());
                    if d2 <= within && from && to {
                        out.push((t2, vi, d2));
                    }
                }
            }
        }
        // A trace that ends at no vertex stopped where it came near a branch point, a point of
        // both surfaces where they are tangent and their intersection's branches cross: it passes
        // the point only to within the reach there, which may be wider than a graze's.
        let span = base.range.1 - base.range.0;
        if cut.is_some() && !base.closed {
            for (end, free) in [
                (base.range.0, base.v0.is_none()),
                (base.range.1, base.v1.is_none()),
            ] {
                if !free || out.iter().any(|x| (x.0 - end).abs() <= 1e-6 * span) {
                    continue;
                }
                let q = curve.eval(end);
                let wide = contact::widest_crossing_reach();
                let mut near = Vec::new();
                points.query(&padded(&Aabb { min: q, max: q }, wide), &mut near);
                near.extend(indexed..self.pool.len());
                let best = near
                    .into_iter()
                    .filter(|&vi| {
                        Some(vi) != base.v0 && Some(vi) != base.v1 && !out.iter().any(|x| x.1 == vi)
                    })
                    .map(|vi| (self.pool[vi].dist(q), vi))
                    .filter(|&(d, vi)| d <= wide && self.branch_point(cut, vi, d))
                    .min_by(|a, b| a.0.total_cmp(&b.0));
                // Where the stretch from the end on to the curve's next vertex lies along another
                // curve, an edge the faces already meet along, that curve gives it: the trace ran
                // along the edge into the point, and its end carries nothing on to it.
                let next = out
                    .iter()
                    .map(|x| x.0)
                    .min_by(|a, b| (a - end).abs().total_cmp(&(b - end).abs()))
                    .unwrap_or(base.range.0 + base.range.1 - end);
                let mid = curve.eval(0.5 * (end + next));
                let along = self.bases.iter().enumerate().any(|(bj, b)| {
                    bj != bi
                        && b.curve.as_ref().is_some_and(|c| {
                            let pad = tol::between(base.tol, b.tol);
                            (0..3).all(|k| {
                                mid[k] >= b.bbox.min[k] - pad && mid[k] <= b.bbox.max[k] + pad
                            }) && csi::curve_distance(c, b.range, mid).0 <= pad
                        })
                });
                if let Some((d, vi)) = best
                    && !along
                {
                    out.push((end, vi, d));
                }
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.dedup_by(|x, y| x.1 == y.1 && (x.0 - y.0).abs() <= 1e-6 * span);
        out
    }

    /// Whether vertex `vi`, `d` off the cut between faces `cut`, lies on both their surfaces where
    /// they are tangent, within the reach there that a trace through the point keeps to: two
    /// branches of the intersection cross at such a point (a swept sheet's edge and the curve where
    /// the sheet comes back into the face it left), and the trace passes it only that near.
    fn branch_point(&self, cut: Option<(usize, usize)>, vi: usize, d: f64) -> bool {
        let Some((fa, fb)) = cut else { return false };
        let p = self.pool[vi];
        let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
        let on = |s: &Surface| csi::signed_distance(s, p).abs() <= self.vtol[vi];
        on(sa) && on(sb) && contact::crossing_reach(sa, sb, p).is_some_and(|r| d <= r)
    }

    /// Step 2a: every base split at its vertices into pieces; intersection pieces outside either
    /// face are dropped.
    fn split_curves(&mut self) {
        self.base_pieces = vec![Vec::new(); self.bases.len()];
        let mut plans: Vec<(usize, Vec<f64>, Vec<usize>)> = Vec::new();
        let indexed = self.pool.len();
        let points = Bvh::of_boxes(self.pool.iter().map(|&p| Aabb { min: p, max: p }).collect());
        for bi in 0..self.bases.len() {
            let sp: Vec<(f64, usize)> = self
                .splits(bi, &points, indexed)
                .into_iter()
                .map(|(t, v, d)| {
                    // The piece ends where the curve passes the vertex, which must hold it.
                    if d > self.vtol[v] {
                        // A grazing meeting is known only to its reach, and a branch point only
                        // to the trace's: the vertex says so.
                        let met = self.meetings.get(&v).into_iter().flatten();
                        let mut reach = met.map(|m| m.2).fold(0.0, f64::max);
                        if let BaseKind::Cut { fa, fb, .. } = self.bases[bi].kind
                            && self.branch_point(Some((fa, fb)), v, d)
                        {
                            reach = reach.max(d);
                        }
                        self.vtol[v] = d.min(self.cap.max(reach));
                        self.widest = self.widest.max(self.vtol[v]);
                        if !self.tolerant.contains(&v) {
                            self.tolerant.push(v);
                        }
                    }
                    (t, v)
                })
                .collect();
            let base = &self.bases[bi];
            let mut ts: Vec<f64> = Vec::new();
            let mut vs: Vec<usize> = Vec::new();
            match (base.v0, base.v1) {
                (Some(v0), Some(v1)) => {
                    ts.push(base.range.0);
                    vs.push(v0);
                    for &(t, v) in &sp {
                        ts.push(t);
                        vs.push(v);
                    }
                    ts.push(base.range.1);
                    vs.push(v1);
                }
                _ if base.closed => {
                    let period = base.range.1 - base.range.0;
                    if sp.is_empty() {
                        let t = base.range.0;
                        let mid = base
                            .curve
                            .as_ref()
                            .expect("cut has a curve")
                            .eval(t + 0.5 * period);
                        if !self.cut_inside_both(bi, mid) {
                            continue;
                        }
                        // A closed curve that meets no vertex gets one of its own.
                        let p = base.pole;
                        let v = self.vertex(p);
                        ts = vec![t, t + period];
                        vs = vec![v, v];
                    } else {
                        for &(t, v) in &sp {
                            ts.push(t);
                            vs.push(v);
                        }
                        ts.push(sp[0].0 + period);
                        vs.push(sp[0].1);
                    }
                }
                _ => {
                    for &(t, v) in &sp {
                        ts.push(t);
                        vs.push(v);
                    }
                }
            }
            plans.push((bi, ts, vs));
        }
        // Vertices that split one curve less than the tolerance apart along it are one place on
        // it: faces lying within the tolerance of each other can put two corners there whose
        // points are just over it apart, and the piece between them would have no direction. Two
        // vertices known only to wider tolerances are one place within the two, as the result's
        // check reads them.
        let mut parent: Vec<usize> = (0..self.pool.len()).collect();
        fn root(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        let mut shorts: Vec<Vec<bool>> = plans
            .iter()
            .map(|(bi, ts, vs)| {
                (0..ts.len().saturating_sub(1))
                    .map(|k| {
                        let reach = tol::between(self.vtol[vs[k]], self.vtol[vs[k + 1]]);
                        self.bases[*bi].curve.as_ref().is_some_and(|c| {
                            let (t0, t1) = (ts[k], ts[k + 1]);
                            let a = c.eval(t0);
                            a.dist(c.eval(t1)) <= reach && a.dist(c.eval(0.5 * (t0 + t1))) <= reach
                        })
                    })
                    .collect()
            })
            .collect();
        for ((_, ts, vs), short) in plans.iter().zip(&shorts) {
            for k in 0..ts.len().saturating_sub(1) {
                if vs[k] != vs[k + 1] && short[k] {
                    let (a, b) = (root(&mut parent, vs[k]), root(&mut parent, vs[k + 1]));
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
        // Widening a merged vertex can put another split of the same
        // curve within its tolerance. Recompute each group's centre and
        // reach from its original members, not from earlier centroids.
        let mut original = HashMap::default();
        loop {
            // Each merged vertex at its members' centroid where that holds them all: two corners just
            // over the tolerance apart are each within it of their middle.
            let mut groups: HashMap<usize, Vec<usize>> = HashMap::default();
            for v in 0..parent.len() {
                let r = root(&mut parent, v);
                if r != v {
                    original.entry(r).or_insert((self.pool[r], self.vtol[r]));
                    original.entry(v).or_insert((self.pool[v], self.vtol[v]));
                    groups.entry(r).or_insert_with(|| vec![r]).push(v);
                }
            }
            if groups.is_empty() {
                break;
            }
            for (&r, members) in &groups {
                (self.pool[r], self.vtol[r]) = original[&r];
                let sum = members
                    .iter()
                    .fold(Vec3::ZERO, |acc, m| acc + original[m].0);
                let c = sum * (1.0 / members.len() as f64);
                if members.iter().all(|m| original[m].0.dist(c) <= tol::LINEAR) {
                    self.pool[r] = c;
                }
                for &v in &members[1..] {
                    let (point, tolerance) = original[&v];
                    let gap = self.pool[r].dist(point) + tolerance;
                    if gap > self.vtol[r] {
                        // A grazing meeting is known only to its reach, as where a curve passes one.
                        let met = [r, v].map(|m| self.meetings.get(&m));
                        let reach = met.into_iter().flatten().flatten().map(|m| m.2);
                        let cap = self.cap.max(reach.fold(0.0, f64::max));
                        self.vtol[r] = self.vtol[r].max(gap.min(cap));
                        self.widest = self.widest.max(self.vtol[r]);
                        if self.vtol[r] > tol::LINEAR && !self.tolerant.contains(&r) {
                            self.tolerant.push(r);
                        }
                    }
                }
            }
            let mut more = Vec::new();
            for ((bi, ts, vs), short) in plans.iter().zip(&mut shorts) {
                let Some(curve) = &self.bases[*bi].curve else {
                    continue;
                };
                for (k, discard) in short.iter_mut().enumerate() {
                    if *discard {
                        continue;
                    }
                    let (a, b) = (root(&mut parent, vs[k]), root(&mut parent, vs[k + 1]));
                    if a == b || !(groups.contains_key(&a) || groups.contains_key(&b)) {
                        continue;
                    }
                    let reach = tol::between(self.vtol[a], self.vtol[b]);
                    if self.pool[a].dist(self.pool[b]) > reach {
                        continue;
                    }
                    let (x, y) = (ts[k], ts[k + 1]);
                    let from = curve.eval(x);
                    if from.dist(curve.eval(y)) <= reach
                        && from.dist(curve.eval(0.5 * (x + y))) <= reach
                    {
                        *discard = true;
                        more.push((a, b));
                    }
                }
            }
            if more.is_empty() {
                break;
            }
            for (a, b) in more {
                let (a, b) = (root(&mut parent, a), root(&mut parent, b));
                parent[a.max(b)] = a.min(b);
            }
        }
        for ((bi, ts, vs), mut short) in plans.into_iter().zip(shorts) {
            let met = vs;
            let vs: Vec<usize> = met.iter().map(|&v| root(&mut parent, v)).collect();
            let mut ts = ts;
            // Two vertices that another curve made one may lie over the tolerance apart along
            // this one. The piece between them, no longer than they are apart, would join the
            // vertex to itself: the curve passes the vertex once, where it comes nearest.
            for k in 0..ts.len().saturating_sub(1) {
                let (a, b) = (met[k], met[k + 1]);
                if a == b || vs[k] != vs[k + 1] || short[k] {
                    continue;
                }
                let Some(c) = &self.bases[bi].curve else {
                    continue;
                };
                let reach =
                    self.pool[a].dist(self.pool[b]) + tol::between(self.vtol[a], self.vtol[b]);
                let (from, to) = (c.eval(ts[k]), c.eval(ts[k + 1]));
                if from.dist(to) <= reach && from.dist(c.eval(0.5 * (ts[k] + ts[k + 1]))) <= reach {
                    short[k] = true;
                }
            }
            // A discarded run must leave its neighbors at one parameter.
            // At a graze the run can span much more than LINEAR. Keep the
            // base's ends (including a closed curve's seam); inside, keep
            // the split nearest the merged vertex.
            let mut i = 0;
            while i < short.len() {
                if !short[i] {
                    i += 1;
                    continue;
                }
                let start = i;
                while i < short.len() && short[i] {
                    i += 1;
                }
                let mut t = ts[start];
                if start != 0 {
                    if i == short.len() {
                        t = ts[i];
                    } else {
                        let c = self.bases[bi]
                            .curve
                            .as_ref()
                            .expect("short piece has a curve");
                        let at = self.pool[vs[start]];
                        for &candidate in &ts[start + 1..=i] {
                            if c.eval(candidate).dist(at) < c.eval(t).dist(at) {
                                t = candidate;
                            }
                        }
                    }
                }
                ts[start..=i].fill(t);
            }
            for k in 0..ts.len().saturating_sub(1) {
                if vs[k] == vs[k + 1] && (short[k] || ts[k] == ts[k + 1]) {
                    continue;
                }
                self.add_piece(bi, (ts[k], ts[k + 1]), vs[k], vs[k + 1]);
            }
        }
    }

    fn cut_inside_both(&self, bi: usize, p: Point3) -> bool {
        let BaseKind::Cut { fa, fb, .. } = self.bases[bi].kind else {
            return true;
        };
        self.faces[fa].dom.locate(p) != Where::Outside
            && self.faces[fb].dom.locate(p) != Where::Outside
    }

    fn add_piece(&mut self, bi: usize, range: (f64, f64), v0: usize, v1: usize) {
        let base = &self.bases[bi];
        let mut inside = Vec::new();
        let rank = match base.kind {
            // Input edges are split in input order; the earlier piece wins a tie in `dedup`.
            BaseKind::Edge => 0,
            // A tangent curve cuts both faces as any other: where the result keeps both, the
            // pieces touch along it, an edge four faces use; where it keeps one, the two halves of
            // that face merge again across it.
            BaseKind::Cut { fa, fb, .. } => {
                let c = base.curve.as_ref().expect("cut has a curve");
                let ends = [0.0, 0.5, 1.0].map(|f| c.eval(range.0 + (range.1 - range.0) * f));
                let (la, lb) = (
                    locate_piece(&self.faces[fa].dom, ends),
                    locate_piece(&self.faces[fb].dom, ends),
                );
                if la == Where::Outside || lb == Where::Outside {
                    return;
                }
                for (f, l) in [(fa, la), (fb, lb)] {
                    if matches!(l, Where::Inside(_)) {
                        inside.push(f);
                    }
                }
                1
            }
        };
        let id = self.pieces.len();
        self.pieces.push(Piece {
            base: bi,
            range,
            v0,
            v1,
            rank,
        });
        self.cut_faces.push(inside);
        self.base_pieces[bi].push(id);
    }

    fn piece_point(&self, pi: usize, f: f64) -> Point3 {
        let p = &self.pieces[pi];
        let b = &self.bases[p.base];
        match &b.curve {
            Some(c) => c.eval(p.range.0 + (p.range.1 - p.range.0) * f),
            None => b.pole,
        }
    }

    /// How far from `q` on intersection base `bi`, running along `dir`, another curve within `t`
    /// of both its faces may lie and still be that intersection; zero for an edge base.
    fn crossing_spread(&self, bi: usize, q: Point3, dir: Vec3, t: f64) -> f64 {
        match self.bases[bi].kind {
            BaseKind::Cut { fa, fb, .. } => {
                let (sa, sb) = (&self.faces[fa].dom.surface, &self.faces[fb].dom.surface);
                crossing_spread(sa, sb, q, dir, t)
            }
            BaseKind::Edge => 0.0,
        }
    }

    /// A coincident edge with a different parameterization replaces the
    /// original trim by projection. Projection stops at a spline's last
    /// knot even when the original trim runs past it. Prefer to keep
    /// that trim's edge where clamping would move it off the curve.
    fn keep_images(&mut self, kept: &[OutFace]) -> bool {
        let mut replace = HashMap::default();
        // A face can go out on one sheet of a fold and come back on
        // another along the same radial edge. Projecting both uses
        // can collapse them onto the same sheet. Prefer an original
        // spline image where the return would otherwise lose both.
        let mut uses = HashMap::default();
        for trim in kept.iter().flat_map(|f| f.loops.iter().flatten()) {
            *uses.entry(trim.piece).or_insert(0usize) += 1;
        }
        let mut live = vec![0usize; self.pieces.len()];
        let mut returns = Vec::new();
        for f in &self.faces {
            let Surface::Nurbs(s) = &f.dom.surface else {
                continue;
            };
            let ((u0, u1), (v0, v1)) = s.domain();
            let b = self.breps[f.side];
            for &lp in &b.face(f.id).loops {
                for &c in &b.lp(lp).coedges {
                    let co = b.coedge(c);
                    let crate::topo::PCurve::Spline { uv } = &co.pcurve else {
                        continue;
                    };
                    let bi = self.edge_base[f.side][co.edge.index()];
                    for &i in &self.base_pieces[bi] {
                        let ci = self.canon[i];
                        if uses.get(&ci) == Some(&4)
                            && let Some(face) = kept.iter().find(|face| {
                                face.side == Some(f.side)
                                    && face.loops.iter().flatten().any(|t| t.piece == ci)
                                    && face.surface == f.dom.surface
                            })
                        {
                            live[i] += 1;
                            if face
                                .loops
                                .iter()
                                .flatten()
                                .filter(|t| t.piece == ci && matches!(t.map, UvMap::Projected))
                                .count()
                                == 2
                            {
                                returns.push(i);
                            }
                        }
                        if ci == i || self.pieces[ci].rank != self.pieces[i].rank {
                            continue;
                        }
                        let (a, z) = self.pieces[i].range;
                        let outside = |t| {
                            let q = uv.eval(t);
                            let x = if s.u_period().is_some() {
                                q.x
                            } else {
                                q.x.clamp(u0, u1)
                            };
                            let y = if s.v_period().is_some() {
                                q.y
                            } else {
                                q.y.clamp(v0, v1)
                            };
                            (x != q.x || y != q.y)
                                && s.eval(q.x, q.y).dist(s.eval(x, y)) > self.bases[bi].tol
                        };
                        if (outside(a)
                            || outside(z)
                            || uv.extremes(Vec3::X, a, z).into_iter().any(outside)
                            || uv.extremes(Vec3::Y, a, z).into_iter().any(outside))
                            && kept.iter().any(|face| {
                                face.side == Some(f.side)
                                    && face.loops.iter().flatten().any(|t| t.piece == ci)
                                    && face.surface == f.dom.surface
                            })
                        {
                            replace.entry(ci).or_insert(i);
                        }
                    }
                }
            }
        }
        // Only switch to an edge that keeps both of its original
        // images. One of the two neighbouring faces may have gone.
        for i in returns {
            let ci = self.canon[i];
            if live[i] == 2 && live[ci] < 2 && self.pieces[i].rank == self.pieces[ci].rank {
                replace.entry(ci).or_insert(i);
            }
        }
        if replace.is_empty() {
            return false;
        }
        for ci in &mut self.canon {
            if let Some(&i) = replace.get(ci) {
                *ci = i;
            }
        }
        true
    }

    /// Step 2b: pieces that run along each other become one, the lowest-ranked.
    fn dedup(&mut self) {
        let n = self.pieces.len();
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], i: usize) -> usize {
            let mut r = i;
            while p[r] != r {
                r = p[r];
            }
            let mut k = i;
            while p[k] != r {
                let nx = p[k];
                p[k] = r;
                k = nx;
            }
            r
        }
        let mut by_ends: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
        for (i, p) in self.pieces.iter().enumerate() {
            if self.bases[p.base].curve.is_none() {
                continue;
            }
            by_ends
                .entry((p.v0.min(p.v1), p.v0.max(p.v1)))
                .or_default()
                .push(i);
        }
        for group in by_ends.values() {
            for (k, &i) in group.iter().enumerate() {
                for &j in &group[k + 1..] {
                    if self.pieces[i].base == self.pieces[j].base {
                        continue;
                    }
                    let pj = &self.pieces[j];
                    let cj = self.bases[pj.base].curve.as_ref().expect("has a curve");
                    let (ti, tj) = (self.bases[self.pieces[i].base].tol, self.bases[pj.base].tol);
                    let within = tol::between(tj, ti);
                    let same = [0.25, 0.5, 0.75].iter().all(|&f| {
                        let (d, t) = csi::curve_distance(cj, pj.range, self.piece_point(i, f));
                        let (q, dir) = cj.d1(t);
                        d <= within
                            || d <= self.crossing_spread(self.pieces[i].base, q, dir, tj)
                            || d <= self.crossing_spread(pj.base, q, dir, ti)
                    });
                    if same {
                        let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                        if ri != rj {
                            let key = |x: usize| (self.pieces[x].rank, x);
                            if key(ri) < key(rj) {
                                parent[rj] = ri;
                            } else {
                                parent[ri] = rj;
                            }
                        }
                    }
                }
            }
        }
        self.canon = (0..n).map(|i| find(&mut parent, i)).collect();
    }

    /// Each intersection curve held, where a kept piece of it runs on at a vertex into another
    /// kept piece tangent to it, to the tangent its surfaces give there
    /// ([`IntersectionCurve::pinned`]); its pieces' edges and the faces' trims along them moved
    /// onto the new curve. The two then meet on that one tangent rather than on the fit's
    /// derivative, which follows it only to within the tolerance; a crossing at an angle is left
    /// as it is.
    fn pin_cuts(&self, kept: &mut [OutFace], geoms: &mut [PieceGeom]) {
        let used: BTreeSet<usize> = kept
            .iter()
            .flat_map(|f| f.loops.iter().flatten().map(|t| t.piece))
            .collect();
        // Each used piece's ends: its vertex, the parameter there, and its unit tangent away. A
        // cut's is its surfaces' own, their normals' cross product, where they cross: its fit's
        // derivative follows that only as well as its points lie on the curve, and where they
        // scatter it turns further than the tangency tolerance, which would hide the run-on.
        // The surfaces' tangent is kept only within 1e-3 of the fit's, so two ends whose fits'
        // tangents away miss running on by more than twice that, and the tolerance, cannot run on
        // by their surfaces' either: only the ends that could are projected.
        // Per vertex: each end's piece, parameter, fit's unit tangent, point and sense away.
        type End = (usize, f64, Vec3, Point3, f64);
        let mut fitted: HashMap<usize, Vec<End>> = HashMap::default();
        for &pi in &used {
            let Some(g) = geoms.get(pi) else { continue };
            let Some(c) = g.curve.as_deref() else {
                continue;
            };
            for (v, t, sign) in [(g.v0, g.range.0, 1.0), (g.v1, g.range.1, -1.0)] {
                let (p, d) = c.d1(t);
                fitted
                    .entry(v)
                    .or_default()
                    .push((pi, t, d.unit_or_zero(), p, sign));
            }
        }
        let mut ends: HashMap<usize, Vec<(usize, f64, Vec3)>> = HashMap::default();
        for (&v, at) in &fitted {
            let mine = at.iter().enumerate().map(|(k, &(pi, t, d, p, sign))| {
                let base = self.pieces[pi].base;
                let may_run_on = at.iter().enumerate().any(|(m, &(pj, _, e, _, other))| {
                    m != k
                        && self.pieces[pj].base != base
                        && (d * sign + e * other).norm() <= 3e-3 + tol::TANGENT
                });
                let exact = match geoms[pi].curve.as_deref() {
                    Some(Curve::Intersection(ic)) if may_run_on => {
                        let [a, b] = &ic.surfaces;
                        let (ua, ub) = (a.project(p), b.project(p));
                        let h = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y));
                        (h.norm() > 1e-3).then(|| {
                            let h = h.unit_or_zero();
                            if h.dot(d) < 0.0 { -h } else { h }
                        })
                    }
                    _ => None,
                }
                .filter(|h| h.cross(d).norm() <= 1e-3);
                (pi, t, exact.unwrap_or(d) * sign)
            });
            ends.insert(v, mine.collect());
        }
        // Per cut base, the parameters of its pieces' ends that run on tangent into another.
        let mut hold: HashMap<usize, Vec<f64>> = HashMap::default();
        for at in ends.values() {
            for (k, &(pi, t, away)) in at.iter().enumerate() {
                let bi = self.pieces[pi].base;
                if !matches!(self.bases[bi].kind, BaseKind::Cut { .. }) {
                    continue;
                }
                let runs_on = at.iter().enumerate().any(|(m, &(pj, _, other))| {
                    m != k && self.pieces[pj].base != bi && (away + other).norm() <= tol::TANGENT
                });
                if runs_on {
                    hold.entry(bi).or_default().push(t);
                }
            }
        }
        let mut moved: HashMap<usize, Rc<Curve>> = HashMap::default();
        for (bi, held) in hold {
            let Some(Curve::Intersection(c)) = self.bases[bi].curve.as_deref() else {
                continue;
            };
            let pieces: Vec<usize> = (0..self.pieces.len())
                .filter(|&pi| self.pieces[pi].base == bi)
                .collect();
            let at: Vec<f64> = pieces
                .iter()
                .flat_map(|&pi| [self.pieces[pi].range.0, self.pieces[pi].range.1])
                .collect();
            let Ok(Some((c, at))) = c.pinned(&at, &held) else {
                continue;
            };
            let c = Rc::new(Curve::Intersection(Box::new(c)));
            for (k, &pi) in pieces.iter().enumerate() {
                geoms[pi].curve = Some(c.clone());
                geoms[pi].range = (at[2 * k], at[2 * k + 1]);
                moved.insert(pi, c.clone());
            }
        }
        for tr in kept.iter_mut().flat_map(|f| f.loops.iter_mut().flatten()) {
            if let Some(c) = moved.get(&tr.piece)
                && matches!(tr.map, UvMap::Projected)
            {
                let (r0, r1) = geoms[tr.piece].range;
                (tr.t0, tr.t1) = if tr.forward { (r0, r1) } else { (r1, r0) };
                tr.curve = Some(c.clone());
            }
        }
    }

    fn piece_geoms(&self) -> Vec<PieceGeom> {
        self.pieces
            .iter()
            .map(|p| {
                let b = &self.bases[p.base];
                PieceGeom {
                    curve: b.curve.clone(),
                    range: p.range,
                    v0: p.v0,
                    v1: p.v1,
                    tol: b.tol,
                }
            })
            .collect()
    }

    /// A trim along canonical piece `ci` from vertex `start`; `along` breaks the tie for a closed
    /// piece, by the direction the trim must run at the piece's middle.
    fn canon_trim(&self, ci: usize, start: usize, along: Option<Vec3>) -> Trim {
        let p = &self.pieces[ci];
        let b = &self.bases[p.base];
        let forward = if p.v0 != p.v1 {
            p.v0 == start
        } else {
            match (along, &b.curve) {
                (Some(d), Some(c)) => c.d1(0.5 * (p.range.0 + p.range.1)).1.dot(d) >= 0.0,
                _ => true,
            }
        };
        let (t0, t1, v0, v1) = if forward {
            (p.range.0, p.range.1, p.v0, p.v1)
        } else {
            (p.range.1, p.range.0, p.v1, p.v0)
        };
        Trim {
            piece: ci,
            forward,
            curve: b.curve.clone(),
            pole: self.pool[p.v0],
            t0,
            t1,
            map: UvMap::Projected,
            uv0: Vec2::ZERO,
            uv1: Vec2::ZERO,
            v0,
            v1,
        }
    }

    /// The face's boundary, its input coedges cut into pieces.
    fn boundary_trims(&self, fi: usize) -> Vec<Vec<Trim>> {
        let face = &self.faces[fi];
        let b = self.breps[face.side];
        let img = b.memo(face.id).images.get();
        let mut loops = Vec::new();
        for (li, &lp) in b.face(face.id).loops.iter().enumerate() {
            let mut trims = Vec::new();
            for (k, &c) in b.lp(lp).coedges.iter().enumerate() {
                let co = b.coedge(c);
                let bi = self.edge_base[face.side][co.edge.index()];
                let mut ps = self.base_pieces[bi].clone();
                // An edge whose ends came to one vertex keeps no piece: it bounds nothing, and the
                // loop runs on from that vertex.
                if ps.is_empty() {
                    continue;
                }
                if co.reversed {
                    ps.reverse();
                }
                let mut ts: Vec<f64> = Vec::new();
                for &pi in &ps {
                    let r = self.pieces[pi].range;
                    let (a, z) = if co.reversed { (r.1, r.0) } else { (r.0, r.1) };
                    if ts.is_empty() {
                        ts.push(a);
                    }
                    ts.push(z);
                }
                let uvs = match img {
                    Some(img) if ps.len() == 1 => {
                        let w = img.trims[li][k].whole;
                        vec![w.0, w.1]
                    }
                    _ => coedge_uv_at(b, c, &ts),
                };
                let whole = &face.dom.loops[li][k];
                for (k, &pi) in ps.iter().enumerate() {
                    let piece = &self.pieces[pi];
                    let ci = self.canon[pi];
                    let start = if co.reversed { piece.v1 } else { piece.v0 };
                    let mut tr = if self.bases[piece.base].curve.is_none() {
                        Trim {
                            piece: pi,
                            ..whole.clone()
                        }
                    } else {
                        let along = self.bases[piece.base].curve.as_ref().map(|c| {
                            let d = c.d1(0.5 * (piece.range.0 + piece.range.1)).1;
                            if co.reversed { -d } else { d }
                        });
                        let mut tr = self.canon_trim(ci, start, along);
                        if ci == pi && !matches!(whole.map, UvMap::Projected) {
                            tr.map = whole.map.clone();
                        }
                        tr
                    };
                    tr.uv0 = uvs[k];
                    tr.uv1 = uvs[k + 1];
                    trims.push(tr);
                }
            }
            loops.push(trims);
        }
        loops
    }

    /// A cut across face `fi` along canonical piece `ci`, its parameter-plane image continued
    /// from its middle, placed in the face's window.
    fn cut_trim(&self, fi: usize, ci: usize) -> Trim {
        let dom = &self.faces[fi].dom;
        let s = &dom.surface;
        let p = &self.pieces[ci];
        let mut tr = self.canon_trim(ci, p.v0, None);
        let tm = 0.5 * (tr.t0 + tr.t1);
        // A face that runs on past its seam's line (the seam cut away there) spans more than a
        // period, so only the image its loops enclose meets the boundary's nodes. A surface of
        // revolution whose meridian crosses its axis covers the middle twice, and the projection
        // may give the half of the meridian the face does not use: its image there runs along the
        // other half's parameters, half a turn off and past the face's ends along the meridian.
        let at = tr.point(tm);
        let near = s.project(at);
        let mid = dom
            .inside_point(at, near)
            .unwrap_or_else(|| dom.shift_point_into(at, near));
        let end = |to: f64| tr.image_from(s, (tm, mid), to);
        // Each end at its vertex's place, where the face's boundary trims end too. Where the cut
        // meets its vertex at a graze, its curve passes the vertex only to the vertex's widened
        // tolerance, and the image followed along the curve to its end stands off the vertex's
        // place by far more than the curve does in space: the two would be two nodes, the cut
        // would end where nothing else does, and the sliver between it and the boundary would be
        // lost from the face.
        let at_vertex = |uv: Vec2, v: usize| {
            let Some(&p) = self.pool.get(v) else {
                return uv;
            };
            let q = s.project_near(p, uv);
            if s.eval(q.x, q.y).dist(p) < s.eval(uv.x, uv.y).dist(p) {
                q
            } else {
                uv
            }
        };
        let (uv0, uv1) = (at_vertex(end(tr.t0), tr.v0), at_vertex(end(tr.t1), tr.v1));
        tr.uv0 = uv0;
        tr.uv1 = uv1;
        tr
    }

    /// The input edges around a face, each once and in arena order.
    fn face_bases(&self, fi: usize) -> Vec<usize> {
        let face = &self.faces[fi];
        let b = self.breps[face.side];
        let mut bases: Vec<_> = b
            .face(face.id)
            .loops
            .iter()
            .flat_map(|&lp| &b.lp(lp).coedges)
            .map(|&c| self.edge_base[face.side][b.coedge(c).edge.index()])
            .collect();
        bases.sort_unstable();
        bases.dedup();
        bases
    }

    /// The canonical pieces that cut each face: the intersection curves and the other solid's edges
    /// inside it.
    fn face_cuts(&self) -> Vec<BTreeSet<usize>> {
        let mut cuts: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); self.faces.len()];
        for (pi, fs) in self.cut_faces.iter().enumerate() {
            for &f in fs {
                cuts[f].insert(self.canon[pi]);
            }
        }
        for &(fa, fb) in &self.coincident {
            for (into, from) in [(fa, fb), (fb, fa)] {
                for bi in self.face_bases(from) {
                    for &pi in &self.base_pieces[bi] {
                        if self.bases[bi].curve.is_none() {
                            continue;
                        }
                        let mid = self.piece_point(pi, 0.5);
                        if let Where::Inside(_) = self.faces[into].dom.locate(mid) {
                            cuts[into].insert(self.canon[pi]);
                        }
                    }
                }
            }
        }
        cuts
    }

    /// The pieces each canonical piece stands for.
    fn members(&self) -> HashMap<usize, Vec<usize>> {
        let mut members: HashMap<usize, Vec<usize>> = HashMap::default();
        for (pi, &c) in self.canon.iter().enumerate() {
            members.entry(c).or_default().push(pi);
        }
        members
    }

    /// The canonical pieces of each edge face `fi` uses on both sides: its seams, and any contact
    /// it holds.
    fn held_pieces(&self, fi: usize) -> HashSet<usize> {
        let face = &self.faces[fi];
        let b = self.breps[face.side];
        let mut uses: HashMap<EdgeId, usize> = HashMap::default();
        for &lp in &b.face(face.id).loops {
            for &c in &b.lp(lp).coedges {
                *uses.entry(b.coedge(c).edge).or_default() += 1;
            }
        }
        let twice = uses.into_iter().filter(|&(_, n)| n == 2);
        twice
            .flat_map(|(e, _)| &self.base_pieces[self.edge_base[face.side][e.index()]])
            .map(|&pi| self.canon[pi])
            .collect()
    }

    /// Step 3: every face split into pieces.
    /// Also returns the pieces of poles that cuts end on, numbered after the other pieces, and
    /// whether each face came through whole ([`Work::split_face`]).
    #[allow(clippy::type_complexity)]
    fn split_faces(&self) -> Result<(Vec<Vec<Vec<Vec<Trim>>>>, Vec<PieceGeom>, Vec<bool>)> {
        let cuts = self.face_cuts();
        let members = self.members();
        let mut out = Vec::with_capacity(self.faces.len());
        let mut poles: Vec<PieceGeom> = Vec::new();
        let mut intact = Vec::with_capacity(self.faces.len());
        for (fi, face_cuts) in self.ctx.counting(Stage::Cutting, cuts.iter().enumerate()) {
            self.ctx.poll()?;
            // A contact may end inside the face: a tangent curve, or an edge of the other solid
            // lying on it.
            let slit = |ci: usize| {
                members.get(&ci).is_some_and(|ps| {
                    ps.iter().any(|&pi| {
                        let bi = self.pieces[pi].base;
                        matches!(self.bases[bi].kind, BaseKind::Cut { tangent: true, .. })
                            || self.on_face.contains(&(bi, fi))
                    })
                })
            };
            let next_id = self.pieces.len() + poles.len();
            let (regions, made, whole) = self.split_face(fi, face_cuts, next_id, &slit)?;
            poles.extend(made);
            intact.push(whole);
            out.push(regions);
        }
        Ok((out, poles, intact))
    }

    /// Face `fi` split by the canonical pieces `face_cuts`, of which those `slit` names may end
    /// inside it. Also returns the pieces of poles the cuts end on, numbered from `next_id`, and
    /// whether the face came through whole: no cut crosses it and none of its edges is split or
    /// stands in for another, so its one piece has exactly the input face's geometry.
    #[allow(clippy::type_complexity)]
    fn split_face(
        &self,
        fi: usize,
        face_cuts: &BTreeSet<usize>,
        next_id: usize,
        slit: &dyn Fn(usize) -> bool,
    ) -> Result<(Vec<Vec<Vec<Trim>>>, Vec<PieceGeom>, bool)> {
        let mut boundary = self.boundary_trims(fi);
        let on_boundary: BTreeSet<usize> = boundary.iter().flatten().map(|t| t.piece).collect();
        let trims: Vec<Trim> = face_cuts
            .iter()
            .filter(|ci| !on_boundary.contains(ci))
            .map(|&ci| self.cut_trim(fi, ci))
            .collect();
        let made = split_poles(&mut boundary, &trims, next_id);
        // Each of its edges whole and its own: where an edge lies along one of the other
        // input, the piece both take is one of the two, and on the other's the face runs
        // along another curve over another range, which its memo knows nothing of. A trim
        // names the piece taken, so the edge's own is looked up. So is an edge whose one piece
        // runs over another range than the edge's, as where its end is moved onto a vertex of
        // the other input a hair from its own: the memo holds the edge's parameters.
        let own = {
            let face = &self.faces[fi];
            let b = self.breps[face.side];
            b.face(face.id).loops.iter().all(|&lp| {
                b.lp(lp).coedges.iter().all(|&c| {
                    let e = b.coedge(c).edge;
                    let bi = self.edge_base[face.side][e.index()];
                    let ps = &self.base_pieces[bi];
                    ps.len() == 1
                        && self.canon[ps[0]] == ps[0]
                        && self.pieces[ps[0]].range == b.edge(e).range
                })
            })
        };
        let whole = trims.is_empty() && made.is_empty() && own;
        let sequence = |loops: &[Vec<Trim>]| -> Vec<Vec<usize>> {
            loops
                .iter()
                .map(|l| l.iter().map(|t| t.piece).collect())
                .collect()
        };
        let before = whole.then(|| sequence(&boundary));
        let face = &self.faces[fi];
        let vertex_tol = |v: usize| self.vtol.get(v).copied().unwrap_or(tol::LINEAR);
        let held = self.held_pieces(fi);
        let regions = arrange::split_sampled(
            &face.dom.surface,
            face.dom.reversed,
            boundary,
            trims,
            &vertex_tol,
            slit,
            &|pi| held.contains(&pi),
            &self.sampler,
        )
        .map_err(|e| self.at_faces(e, &[fi]))?;
        let intact = match before {
            Some(b) => regions.len() == 1 && sequence(&regions[0]) == b,
            None => false,
        };
        Ok((regions, made, intact))
    }

    /// Step 4: each piece of face classified and kept or dropped.
    fn select(
        &self,
        frags: Vec<Vec<Vec<Vec<Trim>>>>,
        intact: &[bool],
        op: Op,
    ) -> Result<Vec<OutFace>> {
        let solids: [Vec<(&Domain, Aabb)>; 2] = [0, 1].map(|side| {
            self.face_of[side]
                .iter()
                .map(|&f| (&self.faces[f].dom, self.faces[f].bbox))
                .collect()
        });
        let reach = solids.each_ref().map(|faces| {
            let mut bb = Aabb::EMPTY;
            for (_, fb) in faces {
                bb.union(fb);
            }
            bb
        });
        let mut kept: Vec<OutFace> = Vec::new();
        let groups = self.clear_groups();
        let mut group_class: HashMap<usize, Class> = HashMap::default();
        for (fi, pieces) in self
            .ctx
            .counting(Stage::Sewing, frags.into_iter().enumerate())
        {
            self.ctx.poll()?;
            let face = &self.faces[fi];
            let b = self.breps[face.side];
            let names = &b.face(face.id).names;
            let apart = !overlap(&face.bbox, &reach[1 - face.side]);
            // A whole face clear of the other solid takes its group's class once a face of the
            // group has been classified.
            let group = groups[fi].filter(|_| pieces.len() == 1);
            let known = if apart {
                Some(Class::Out)
            } else {
                group.and_then(|g| group_class.get(&g).copied())
            };
            for loops in pieces {
                // A face apart from the other solid, or clear of it, is on one side of it whole,
                // and no contact, slit or tangent meeting the checks below look for can involve
                // it: kept or dropped without a domain.
                if let Some(class) = known {
                    let Some((flip, _)) = choose(op, face.side, class) else {
                        continue;
                    };
                    let mut out = OutFace {
                        surface: face.dom.surface.clone(),
                        reversed: face.dom.reversed,
                        names: names.clone(),
                        loops,
                        memo: intact[fi].then(|| b.shared_memo(face.id)),
                        side: Some(face.side),
                    };
                    if flip {
                        out.flip();
                    }
                    kept.push(out);
                    continue;
                }
                let dom = Domain::sampled(
                    face.dom.surface.clone(),
                    face.dom.reversed,
                    loops,
                    &self.sampler,
                );
                let other = &solids[1 - face.side];
                // A piece of a face with no coincident partner that one of its cuts decides is
                // classified by the cut alone, as `classify` would: its interior point is not
                // read. A piece with no interior point is refused all the same, and whether it has
                // one is asked first of the trims' normals, whose answer is one step of finding
                // it (Domain::interior_point takes a point from there where the scan lines find
                // none), and of the scan lines only where the normals find nothing.
                let decided = (!self.coincident.iter().any(|&(fa, fb)| fa == fi || fb == fi))
                    .then(|| self.local_class(fi, &dom))
                    .flatten();
                let no_point =
                    || Error::Numerical("a piece of a face has no interior point".into());
                if decided.is_some()
                    && !dom.has_interior_point_from_boundary()
                    && dom.interior_point().is_none()
                {
                    return Err(no_point());
                }
                let class = if let Some(inside) = decided {
                    if inside { Class::In } else { Class::Out }
                } else {
                    // Ranked once: the first the winding number confirms is the interior point,
                    // and the rest are confirmed only where it touches the other solid.
                    let ranked = dom.candidates();
                    let inside = |c: &Vec2| dom.winding(*c) != 0;
                    let first = ranked.iter().position(inside);
                    let uv = first
                        .map(|i| ranked[i])
                        .or_else(|| dom.interior_point_from_boundary())
                        .ok_or_else(no_point)?;
                    // Where a piece touches the other solid without crossing it (a tangent line
                    // is not a cut), a point on the contact is on both sides at once; any other
                    // point of the piece stands for it.
                    let touching = |c: Vec2| {
                        let q = dom.surface.eval(c.x, c.y);
                        other.iter().any(|(d, bb)| {
                            (0..3).all(|k| q[k] >= bb.min[k] && q[k] <= bb.max[k])
                                && d.locate(q) != Where::Outside
                        })
                    };
                    let at = if touching(uv) {
                        ranked
                            .iter()
                            .skip(first.map_or(ranked.len(), |i| i + 1))
                            .filter(|c| inside(c))
                            .find(|&&c| !touching(c))
                            .copied()
                            .unwrap_or(uv)
                    } else {
                        uv
                    };
                    let p = dom.surface.eval(at.x, at.y);
                    self.classify(fi, &dom, at, p, other)?
                };
                let loops = dom.loops;
                if let Some(g) = group
                    && !matches!(class, Class::On { .. })
                {
                    group_class.insert(g, class);
                }
                let Some((flip, extra)) = choose(op, face.side, class) else {
                    continue;
                };
                let mut all_names: BTreeSet<FaceName> = names.clone();
                if let Some(g) = extra {
                    let gf = &self.faces[g];
                    all_names.extend(self.breps[gf.side].face(gf.id).names.iter().cloned());
                }
                let mut out = OutFace {
                    surface: face.dom.surface.clone(),
                    reversed: face.dom.reversed,
                    names: all_names,
                    loops,
                    memo: intact[fi].then(|| b.shared_memo(face.id)),
                    side: Some(face.side),
                };
                if flip {
                    out.flip();
                }
                kept.push(out);
            }
        }
        Ok(kept)
    }

    /// Gives each kept face a vertex loop where the result touches it at a point inside it: where
    /// another kept face meets it at an isolated point, as two balls touch, or an edge of the
    /// result runs tangent to it, as a rim touching a plane does. The point is then a vertex both
    /// sides share, which joins them into one solid. The loops' pieces are added to `geoms`.
    fn touch_loops(&self, kept: &mut [OutFace], geoms: &mut Vec<PieceGeom>) {
        let touch: BTreeSet<usize> = self
            .touch_points
            .iter()
            .copied()
            .chain(self.met.iter().map(|m| m.0))
            .collect();
        for v in touch {
            let p = self.pool[v];
            let bounds = |f: &OutFace| f.loops.iter().flatten().any(|t| t.v0 == v || t.v1 == v);
            let on_boundary = kept.iter().any(bounds);
            let inside: Vec<(usize, Vec2)> = kept
                .iter()
                .enumerate()
                .filter(|(_, f)| {
                    !bounds(f) && csi::signed_distance(&f.surface, p).abs() <= tol::LINEAR
                })
                .filter_map(|(i, f)| {
                    let dom = Domain::sampled(
                        f.surface.clone(),
                        f.reversed,
                        f.loops.clone(),
                        &self.sampler,
                    );
                    match dom.locate(p) {
                        Where::Inside(uv) => Some((i, uv)),
                        _ => None,
                    }
                })
                .collect();
            if inside.len() + usize::from(on_boundary) < 2 {
                continue;
            }
            for (i, uv) in inside {
                // An uncut copy's memo describes the input face's loops, which this one outgrows.
                kept[i].memo = None;
                geoms.push(PieceGeom {
                    curve: None,
                    range: (0.0, 1.0),
                    v0: v,
                    v1: v,
                    tol: tol::LINEAR,
                });
                kept[i].loops.push(vec![Trim {
                    piece: geoms.len() - 1,
                    forward: true,
                    curve: None,
                    pole: p,
                    t0: 0.0,
                    t1: 1.0,
                    map: UvMap::Affine {
                        origin: uv,
                        dir: Vec2::ZERO,
                    },
                    uv0: uv,
                    uv1: uv,
                    v0: v,
                    v1: v,
                }]);
            }
        }
    }

    /// Whether a piece of face `fi` lies inside the other solid, read where one of its cuts
    /// crosses the inside of a face of that solid: the piece runs into the solid when the
    /// direction into it, square to the cut along its surface, opposes that face's outward
    /// normal. `None` when no cut crosses a face cleanly, so a ray must decide.
    fn local_class(&self, fi: usize, dom: &Domain) -> Option<bool> {
        for (li, l) in dom.loops.iter().enumerate() {
            for (k, tr) in l.iter().enumerate() {
                let Some(piece) = self.pieces.get(tr.piece) else {
                    continue;
                };
                let BaseKind::Cut {
                    fa,
                    fb,
                    tangent: false,
                } = self.bases[piece.base].kind
                else {
                    continue;
                };
                let g = if fa == fi {
                    fb
                } else if fb == fi {
                    fa
                } else {
                    continue;
                };
                let Some(c) = &tr.curve else { continue };
                let (q, dq) = c.d1(0.5 * (tr.t0 + tr.t1));
                let Where::Inside(uvg) = self.faces[g].dom.locate(q) else {
                    continue;
                };
                let pl = &dom.samples()[li][k];
                let uv = pl[pl.len() / 2];
                let travel = if tr.t1 >= tr.t0 { dq } else { -dq };
                // The loops keep the material on their left, seen from outside.
                let into = dom.outward(uv).cross(travel).unit_or_zero();
                let s = into.dot(self.faces[g].dom.outward(uvg));
                if s.abs() >= LOCAL_SINE {
                    return Some(s < 0.0);
                }
            }
        }
        None
    }

    fn classify(
        &self,
        fi: usize,
        dom: &Domain,
        uv: Vec2,
        p: Point3,
        other: &[(&Domain, Aabb)],
    ) -> Result<Class> {
        for &(fa, fb) in &self.coincident {
            let g = if fa == fi {
                fb
            } else if fb == fi {
                fa
            } else {
                continue;
            };
            let gd = &self.faces[g].dom;
            let at = match gd.locate(p) {
                // The piece is thinner than twice the tolerance here. It was cut along every
                // stretch of g's boundary that crosses it, so its interior lies wholly on one side.
                Where::Boundary => gd.exact_side(p).map_or(Where::Outside, Where::Inside),
                w => w,
            };
            if let Where::Inside(uvg) = at {
                let same = dom.outward(uv).dot(gd.outward(uvg)) > 0.0;
                return Ok(Class::On { same, partner: g });
            }
        }
        let inside = self
            .local_class(fi, dom)
            .or_else(|| classify::touching(&dom.surface, other, p))
            .or_else(|| classify::contains(other, p))
            .or_else(|| {
                // A sliver beside a certified parallel may be entirely
                // in the contact band. Read the bending at the contact
                // itself, where the normals agree, and check that the
                // patch stays outside the tube up to fitting error.
                let [(ring, _)] = other else { return None };
                let (Surface::Nurbs(n), Surface::Torus(t)) = (&dom.surface, &ring.surface) else {
                    return None;
                };
                let contact = dom.trims().any(|tr| {
                    let Some(piece) = self.pieces.get(tr.piece) else {
                        return false;
                    };
                    let base = &self.bases[piece.base];
                    let BaseKind::Cut {
                        fa,
                        fb,
                        tangent: true,
                    } = base.kind
                    else {
                        return false;
                    };
                    if fi != fa && fi != fb
                        || !matches!(base.curve.as_deref(), Some(Curve::Nurbs(_)))
                    {
                        return false;
                    }
                    let Some(c) = &tr.curve else { return false };
                    let q = c.eval(0.5 * (tr.t0 + tr.t1));
                    matches!(ring.locate(q), Where::Inside(_))
                        && classify::touching(&dom.surface, other, q) == Some(false)
                });
                (contact && !ring.reversed && classify::outside_tube(n, t)).then_some(false)
            });
        match inside {
            Some(true) => Ok(Class::In),
            Some(false) => Ok(Class::Out),
            None => Err(Error::Numerical(
                "could not tell whether a face piece is inside the other solid".into(),
            )),
        }
    }
}

/// Splits each pole of a face's boundary where a cut arrives at it, so the cut meets the pole's
/// parameter-plane image at a node. The new pieces are numbered from `next_id`.
pub(crate) fn split_poles(
    boundary: &mut [Vec<Trim>],
    cuts: &[Trim],
    next_id: usize,
) -> Vec<PieceGeom> {
    let mut made = Vec::new();
    for lp in boundary.iter_mut() {
        let mut k = 0;
        while k < lp.len() {
            let tr = &lp[k];
            let UvMap::Affine { origin, dir } = tr.map else {
                k += 1;
                continue;
            };
            if tr.curve.is_some() || dir.x == 0.0 {
                k += 1;
                continue;
            }
            let v = tr.v0;
            let (lo, hi) = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
            // Along a pole the parameter is the angle a curve leaves it at: two closer than the
            // tangent tolerance leave it as one, and a cut's, read off a fitted curve's tangent,
            // is good to no better.
            let margin = (1e-9 * (hi - lo)).max(tol::TANGENT / dir.x.abs());
            let mut at: Vec<f64> = cuts
                .iter()
                .flat_map(|c| [(c.v0, c.uv0), (c.v1, c.uv1)])
                .filter(|&(w, _)| w == v)
                .map(|(_, uv)| (uv.x - origin.x) / dir.x)
                .filter(|&t| t > lo + margin && t < hi - margin)
                .collect();
            if at.is_empty() {
                k += 1;
                continue;
            }
            at.sort_by(f64::total_cmp);
            at.dedup_by(|a, b| (*a - *b).abs() <= margin);
            if tr.t1 < tr.t0 {
                at.reverse();
            }
            let mut ts = vec![tr.t0];
            ts.extend(at);
            ts.push(tr.t1);
            let parts: Vec<Trim> = ts
                .windows(2)
                .map(|w| {
                    let id = next_id + made.len();
                    made.push(PieceGeom {
                        curve: None,
                        range: (w[0].min(w[1]), w[0].max(w[1])),
                        v0: v,
                        v1: v,
                        tol: tol::LINEAR,
                    });
                    Trim {
                        piece: id,
                        forward: w[1] > w[0],
                        t0: w[0],
                        t1: w[1],
                        uv0: origin + dir * w[0],
                        uv1: origin + dir * w[1],
                        ..tr.clone()
                    }
                })
                .collect();
            let n = parts.len();
            lp.splice(k..k + 1, parts);
            k += n;
        }
    }
    made
}

/// The refusal where the search for a spline surface's self-crossings could not decide whether it
/// crosses itself through `what`.
fn undecided(what: &str, u: fold::Undecided) -> Error {
    Error::Unsupported(format!(
        "could not decide whether the surface under {what} crosses itself there, near \
         ({:.6}, {:.6}, {:.6})",
        u.at.x, u.at.y, u.at.z
    ))
}

/// The known vertices in `region` where `a` and `b` touch and share nothing else nearby.
fn known_touches(pool: &[Point3], a: &Surface, b: &Surface, region: &Aabb) -> Vec<contact::Touch> {
    pool.iter()
        .filter(|&&p| {
            (0..3).all(|k| p[k] >= region.min[k] && p[k] <= region.max[k])
                && csi::signed_distance(a, p).abs() <= tol::LINEAR
                && csi::signed_distance(b, p).abs() <= tol::LINEAR
        })
        .filter_map(|&p| contact::touch_at(a, b, p))
        .collect()
}

/// Points on both surfaces where tracing their intersection may start: the vertices already found
/// on both, and points reached from a grid over each face.
fn seeds_for<'p>(
    known: impl Iterator<Item = &'p Point3>,
    a: &Domain,
    b: &Domain,
    region: &Aabb,
) -> Vec<Point3> {
    let mut out: Vec<Point3> = known
        .copied()
        .filter(|&p| {
            (0..3).all(|k| p[k] >= region.min[k] && p[k] <= region.max[k])
                && csi::signed_distance(&a.surface, p).abs() <= tol::LINEAR
                && csi::signed_distance(&b.surface, p).abs() <= tol::LINEAR
        })
        .collect();
    let reach = 0.25 * region.diagonal();
    // A walk from one grid can cover a seed of the other. Keep the
    // known vertices first, then start on the bounded patch used for
    // the contour walk, whichever solid supplied it.
    let (a, b) = if matches!(
        (&a.surface, &b.surface),
        (Surface::Cylinder(_), Surface::Nurbs(_))
    ) {
        (b, a)
    } else {
        (a, b)
    };
    for (from, to) in [(a, b), (b, a)] {
        // A spline surface lies in its control points' box: a point farther than `reach` from
        // that box has no projection near enough to seed, so it is not projected at all.
        let hull = match &to.surface {
            Surface::Nurbs(n) => Some(padded(&n.hull_box(), reach)),
            _ => None,
        };
        let n = 8;
        for i in 0..=n {
            for j in 0..=n {
                let u = from.lo.x + (from.hi.x - from.lo.x) * (i as f64 + 0.37) / (n as f64 + 1.0);
                let v = from.lo.y + (from.hi.y - from.lo.y) * (j as f64 + 0.61) / (n as f64 + 1.0);
                let p = from.surface.eval(u, v);
                if hull
                    .as_ref()
                    .is_some_and(|h| !(0..3).all(|k| p[k] >= h.min[k] && p[k] <= h.max[k]))
                {
                    continue;
                }
                if let Some(uv) = to.surface.point_within(p, reach) {
                    out.push(p.lerp(to.surface.eval(uv.x, uv.y), 0.5));
                }
            }
        }
    }
    out
}

/// Where a piece of face lies relative to the other solid.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Class {
    In,
    Out,
    /// On face `partner` of the other solid, with the same outward normal or the opposite one.
    On {
        same: bool,
        partner: usize,
    },
}

/// Whether the operation keeps a piece of a face of solid `side`, whether it is turned inside out,
/// and the coincident face whose names it also takes.
fn choose(op: Op, side: usize, class: Class) -> Option<(bool, Option<usize>)> {
    let a = side == 0;
    match (op, class) {
        (Op::Union, Class::Out) | (Op::Intersection, Class::In) => Some((false, None)),
        (
            Op::Union | Op::Intersection,
            Class::On {
                same: true,
                partner,
            },
        ) if a => Some((false, Some(partner))),
        (Op::Difference, Class::Out) if a => Some((false, None)),
        (Op::Difference, Class::On { same: false, .. }) if a => Some((false, None)),
        (Op::Difference, Class::In) if !a => Some((true, None)),
        _ => None,
    }
}

crate::codec::fields!(FaceImages {
    trims,
    samples,
    boxes,
    bbox
});
crate::codec::fields!(TrimImage { t, uv, whole });

#[cfg(test)]
mod tests;
