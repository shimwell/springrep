//! The sweep of a solid along a motion whose velocity on the body changes as it runs (doc/design.md,
//! "Sweeps of solids", "Moving W"): the region `W(τ)` the motion carries outward slides over the
//! body. What bounds the sweep is found in planes of two parameters, `τ` and a place along a curve
//! of the body: an edge's plane holds where the edge bounds `W(τ)`, a face's plane where its
//! grazing curve lies on it. Both are cut out by the curves where a face grazes the motion along an
//! edge, which are found on a grid; each region is a face of the result on the surface fitted to
//! where the plane's points are carried.

mod charmap;
pub(super) use charmap::{ClosedForm, closed_uv, surface_jet};
mod cusp;
mod edges;
mod exact;
pub(super) use exact::{all_sheets, parted_sheets};
mod faces;
mod fins;
pub(in crate::sweep::solid) mod fit;
pub(super) use fit::fit_curve;
pub(super) mod graph;
mod pole;
pub(super) use pole::{Pole, place};
pub(in crate::sweep::solid) mod region;
pub(super) mod roots;
pub(super) mod ruled;
pub(super) mod seams;
mod tails;
#[cfg(test)]
mod tests;
mod whole;
mod zeros;

use crate::hash::HashMap;
use std::rc::Rc;

use super::cut::{self, Cut};
use super::funnel::{self, Funnel};
use super::motion::{Motion, STILL, Twist};
use super::trim;
use crate::numeric::jet::{Jet, Jet3};
use crate::{
    Error, Result, boolean,
    boolean::{
        domain::Domain,
        face_domain,
        sew::{self, OutFace, PieceGeom},
    },
    ctx::Ctx as Run,
    geom::{Curve, Surface},
    math::{Point3, Transform, Vec2, Vec3},
    measure, tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};

/// Most halvings of the motion where its sweep runs into itself.
const DEPTH: usize = 2;

/// `body`, a whole ball whose axis its center's way goes near square to, turned about its center so
/// that one axis serves the motion ([`seams::ball_spans`]): over a longitude about an axis the way is
/// square to, the grazing circle runs through both poles. `None` where it serves as it is drawn, or
/// where none does throughout.
pub(super) fn ball_turned(body: &Brep, motion: &Motion) -> Option<Brep> {
    match seams::ball_spans(body, motion)?.as_slice() {
        [(_, ball)] => Some(ball.clone()),
        _ => None,
    }
}

/// The solid `body` passes through as `motion` carries it, its booleans run under `run`. The
/// sweep's own context, [`Ctx`], is what it builds the faces with.
pub(super) fn sweep(run: &Run, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    // A ball whose center turns far round its axis is swept stretch by stretch, its axis along
    // the center's way in each.
    if let Some(parts) = seams::ball_spans(body, motion) {
        let mut out: Option<Brep> = None;
        for (at, ball) in &parts {
            run.poll()?;
            let span = Span {
                at: *at,
                held: (false, false),
            };
            let part = within(run, ball, motion, feature, span, 0)?;
            out = Some(match out {
                None => part,
                Some(o) => union(run, &o, &part)?,
            });
        }
        return out.ok_or_else(|| Error::Numerical("a sweep over no motion".into()));
    }
    let turned;
    let body = match seams::turned_off(body, motion) {
        Some(b) => {
            turned = b;
            &turned
        }
        None => body,
    };
    // Where a face moves within its own surface for an instant the motion has spans either side,
    // and their faces are trimmed together; where that fails, the spans' sweeps are united.
    if !stills(body, motion).is_empty() {
        run.poll()?;
        if let Ok(swept) = trimmed(run, body, motion, feature) {
            return Ok(swept);
        }
        run.poll()?;
    }
    by_spans(run, body, motion, feature)
}

/// [`sweep`] where the faces its spans are built from bound it as they are, each span's: `None`
/// where one of them folds or lies inside, or they run into each other, so that parts of the sweep
/// would have to be united or trimmed.
pub(super) fn direct(
    run: &Run,
    body: &Brep,
    motion: &Motion,
    feature: &str,
) -> Result<Option<Brep>> {
    if seams::ball_spans(body, motion).is_some() || !stills(body, motion).is_empty() {
        return Ok(None);
    }
    let turned = seams::turned_off(body, motion);
    let body = turned.as_ref().unwrap_or(body);
    let mut ctx = Ctx::new(run, body, motion, whole(body, motion), None)?;
    ctx.laterals(feature)?;
    if ctx.sides.iter().any(|s| s.whole && (s.folds || s.inner)) {
        return Ok(None);
    }
    match ctx.assemble(None) {
        Ok(swept) => Ok(Some(swept)),
        Err(Error::InvalidResult(_)) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The whole motion as one span.
fn whole(body: &Brep, motion: &Motion) -> Span {
    let size = measure::bbox(body).diagonal();
    let held_at = |tau: f64| body.face_ids().any(|f| held(body, motion, size, f, tau));
    Span {
        at: (0.0, 1.0),
        held: (held_at(0.0), held_at(1.0)),
    }
}

/// [`trimmed`], whatever the union of the spans' sweeps would give.
#[cfg(test)]
pub(super) fn sweep_trimmed(body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    trimmed(&Run::NONE, body, motion, feature)
}

/// [`by_spans`], whatever the trim of the whole motion would give.
#[cfg(test)]
pub(super) fn sweep_by_spans(body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    by_spans(&Run::NONE, body, motion, feature)
}

/// The sweep as the union of the sweeps over the motion's spans.
fn by_spans(run: &Run, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    // Where a face moves within its own surface for an instant, the side of it the motion carries
    // outward changes over at once; the sweep is the union of the sweeps either side.
    let mut stops = vec![0.0];
    stops.extend(stills(body, motion));
    stops.push(1.0);
    let mut out: Option<Brep> = None;
    let last = stops.len() - 2;
    // A face may move within its own surface where the motion starts or stops, too.
    let size = measure::bbox(body).diagonal();
    let held_at = |tau: f64| body.face_ids().any(|f| held(body, motion, size, f, tau));
    let ends = (held_at(0.0), held_at(1.0));
    for (i, w) in stops.windows(2).enumerate() {
        let span = Span {
            at: (w[0], w[1]),
            held: (i > 0 || ends.0, i < last || ends.1),
        };
        run.poll()?;
        let part = within(run, body, motion, feature, span, 0)?;
        out = Some(match out {
            None => part,
            Some(o) => union(run, &o, &part)?,
        });
    }
    out.ok_or_else(|| Error::Numerical("a sweep over no motion".into()))
}

/// The sweep bounded by the faces every span of the motion is built from, trimmed together to
/// what the moving body never reaches into over the whole motion. Each span after the first
/// starts on the cut of the body the one before ends on, so the faces either side of a place
/// where a face moves within its own surface share their edges there. Of the body's own faces at
/// such a place only those the motion holds bound the sweep, where it carried them outward until
/// then: a point inside any other is passed through by the body, since the motion carries the
/// face across it.
fn trimmed(run: &Run, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    let mut stops = vec![0.0];
    stops.extend(stills(body, motion));
    stops.push(1.0);
    let last = stops.len() - 2;
    let size = measure::bbox(body).diagonal();
    let held_at = |tau: f64| body.face_ids().any(|f| held(body, motion, size, f, tau));
    let ends = (held_at(0.0), held_at(1.0));
    let mut spans: Vec<Ctx> = Vec::new();
    for (i, w) in stops.windows(2).enumerate() {
        let span = Span {
            at: (w[0], w[1]),
            held: (i > 0 || ends.0, i < last || ends.1),
        };
        let start = spans.last().map(|c| c.cut1.clone());
        let mut ctx = Ctx::new(run, body, motion, span, start.as_ref())?;
        ctx.laterals(feature)?;
        spans.push(ctx);
    }
    // Each span's own names for what the span before already holds.
    let mut same: Vec<Shared> = vec![Shared::default()];
    for i in 1..spans.len() {
        let (before, after) = spans.split_at_mut(i);
        same.push(share_cuts(&mut before[i - 1], &mut after[0])?);
    }
    let mut faces: Vec<OutFace> = Vec::new();
    let mut pool: Vec<Point3> = Vec::new();
    let mut pieces: Vec<PieceGeom> = Vec::new();
    let mut pinches: Vec<usize> = Vec::new();
    let mut images = trim::Images {
        planes: Vec::new(),
        curves: HashMap::default(),
    };
    // Where the span before's vertices and pieces lie among the whole's.
    let mut before: Option<(Vec<usize>, Vec<usize>)> = None;
    for (i, ctx) in spans.iter().enumerate() {
        let (n0, np0) = (ctx.cut0.pool.len(), ctx.cut0.pieces.len());
        let prev = i.checked_sub(1).map(|k| {
            let c = &spans[k];
            (c.cut0.pool.len(), c.cut0.pieces.len())
        });
        // A vertex or piece of this span's start cut is the end cut's of the span before, and
        // so is a stretch of one the two spans cut alike; the rest are the span's own.
        let mut vmap = Vec::with_capacity(ctx.pool.len());
        for (v, &q) in ctx.pool.iter().enumerate() {
            vmap.push(match (&before, prev) {
                (Some(b), Some(_)) if same[i].verts.contains_key(&v) => b.0[same[i].verts[&v]],
                (Some(b), Some(m)) if v < n0 => b.0[m.0 + v],
                _ => {
                    pool.push(q);
                    pool.len() - 1
                }
            });
        }
        let mut pmap = Vec::with_capacity(ctx.pieces.len());
        for (p, pg) in ctx.pieces.iter().enumerate() {
            pmap.push(match (&before, prev) {
                (Some(b), Some(_)) if same[i].pieces.contains_key(&p) => b.1[same[i].pieces[&p]],
                (Some(b), Some(m)) if p < np0 => b.1[m.1 + p],
                _ => {
                    pieces.push(PieceGeom {
                        v0: vmap[pg.v0],
                        v1: vmap[pg.v1],
                        ..pg.clone()
                    });
                    pieces.len() - 1
                }
            });
        }
        let caps = [
            if i == 0 { Cap::All } else { Cap::None },
            if i == last { Cap::All } else { Cap::Held },
        ];
        let mut own = ctx.faces_of(None, true, caps)?;
        for face in &mut own {
            for t in face.loops.iter_mut().flatten() {
                t.piece = pmap[t.piece];
                t.v0 = vmap[t.v0];
                t.v1 = vmap[t.v1];
            }
        }
        images.planes.resize(faces.len(), None);
        images
            .planes
            .extend(ctx.sides.iter().filter(|s| s.whole).map(|s| s.edge));
        faces.extend(own);
        for (&p, im) in &ctx.images {
            let list = images.curves.entry(pmap[p]).or_default();
            if list.iter().all(|x| x.0 != im.0) {
                list.push(im.clone());
            }
        }
        pinches.extend(ctx.pinches.iter().map(|&v| vmap[v]));
        before = Some((vmap, pmap));
    }
    images.planes.resize(faces.len(), None);
    let mut reach = trim::Reach::new(body, motion, (0.0, 1.0))
        .ok_or_else(|| Error::Unsupported("no closed-form depth".into()))?;
    reach.hair = reach.hair.max(tol::LINEAR);
    trim::crossed(faces, pool, pieces, &pinches, &images, &reach)
}

/// A span's vertices and pieces that are the span before's, each by its place in that span.
#[derive(Clone, Default)]
struct Shared {
    verts: HashMap<usize, usize>,
    pieces: HashMap<usize, usize>,
}

/// The pieces of the cut two spans meet on, cut alike in both: each span cuts a piece where its
/// own faces' folds cross it, and the faces of both run along it, so either's cuts are the
/// other's too. Returns `after`'s stretches and their vertices as `before`'s.
fn share_cuts<'a>(before: &mut Ctx<'a>, after: &mut Ctx<'a>) -> Result<Shared> {
    let mut out = Shared::default();
    let np = after.cut0.pieces.len();
    let shift = before.cut0.pieces.len();
    for p in 0..np {
        let (mut a, mut b) = (fins::leaves(before, shift + p), fins::leaves(after, p));
        if a.len() == 1 && b.len() == 1 {
            continue;
        }
        // Each span's cuts the other has not, made in the other.
        for (from, whole) in [(false, p), (true, shift + p)] {
            let (src, dst) = if from {
                (&*after, &mut *before)
            } else {
                (&*before, &mut *after)
            };
            let theirs = if from { &b } else { &a };
            let breaks: Vec<(f64, Point3)> = theirs[..theirs.len() - 1]
                .iter()
                .map(|&q| (src.pieces[q].range.1, src.pool[src.pieces[q].v1]))
                .collect();
            for (t, x) in breaks {
                let mine = fins::leaves(dst, whole);
                if mine.iter().any(|&q| {
                    let pg = &dst.pieces[q];
                    dst.pool[pg.v0].dist(x) <= tol::LINEAR || dst.pool[pg.v1].dist(x) <= tol::LINEAR
                }) {
                    continue;
                }
                let Some(&leaf) = mine.iter().find(|&&q| {
                    let r = dst.pieces[q].range;
                    (t - r.0) * (t - r.1) < 0.0
                }) else {
                    return Err(Error::Numerical(
                        "a cut of one span's piece falls off it in the next span".into(),
                    ));
                };
                if dst.images.contains_key(&leaf) {
                    return Err(Error::Unsupported(
                        "two spans of a motion cut a grazing curve they share at different \
                         places"
                            .into(),
                    ));
                }
                let pg = dst.pieces[leaf].clone();
                let v = dst.vertex(x);
                let mut halves = Vec::new();
                for (range, v0, v1) in [((pg.range.0, t), pg.v0, v), ((t, pg.range.1), v, pg.v1)] {
                    dst.pieces.push(PieceGeom {
                        curve: pg.curve.clone(),
                        range,
                        v0,
                        v1,
                        tol: pg.tol,
                    });
                    halves.push(dst.pieces.len() - 1);
                }
                dst.subs.insert(leaf, halves);
            }
        }
        (a, b) = (fins::leaves(before, shift + p), fins::leaves(after, p));
        if a.len() != b.len() {
            return Err(Error::Numerical(
                "two spans of a motion cut a piece they share unlike".into(),
            ));
        }
        for (k, (&qa, &qb)) in a.iter().zip(&b).enumerate() {
            out.pieces.insert(qb, qa);
            if k + 1 < a.len() {
                out.verts.insert(after.pieces[qb].v1, before.pieces[qa].v1);
            }
        }
    }
    Ok(out)
}

/// Which of the body's faces at an end of a span are among the span's faces.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Cap {
    /// Those the sweep over the span alone is closed by.
    All,
    /// Of those, the ones on a face the motion holds in its own surface there.
    Held,
    None,
}

fn union(run: &Run, a: &Brep, b: &Brep) -> Result<Brep> {
    let facts = crate::blend::shared_edges(a, b);
    boolean::boolean_in(run, a, b, boolean::Op::Union, &facts)
}

/// The sweep over `span` of the motion. Where its boundary runs into itself, it is the body at the
/// span's start united with what each face sweeps where the motion carries it outward (a point the
/// body reaches is in it at the start or is crossed by such a face on the way), and where one of
/// those runs into itself too, the union of the sweeps over the span's two halves. Where those
/// unions are refused, it is bounded by the faces the span's sweep is built from, each trimmed to
/// what the moving body never reaches into.
fn within(
    run: &Run,
    body: &Brep,
    motion: &Motion,
    feature: &str,
    whole: Span,
    depth: usize,
) -> Result<Brep> {
    let mut ctx = Ctx::new(run, body, motion, whole, None)?;
    if let Err(e) = ctx.laterals(feature) {
        // A ball's sheet folding where its center turns tight, its faces may not be made: that
        // is the cause.
        let tight = e != Error::Canceled && (0..ctx.faces.len()).any(|f| turns_tight(&ctx, f));
        return Err(if tight {
            Error::Unsupported(format!(
                "a sweep along a motion whose velocity changes on the body, whose swept face \
                 folds where a ball's center turns tighter than its radius ({e})"
            ))
        } else {
            e
        });
    }
    // A face that folds back on itself, or bounds its face's sweep from within, cannot bound the
    // whole: what the faces moving outward sweep is united instead.
    if !ctx.sides.iter().any(|s| s.whole && (s.folds || s.inner)) {
        match ctx.assemble(None) {
            Err(Error::InvalidResult(_)) => {}
            other => return other,
        }
    }
    if let Some(e) = tight_ball(&ctx) {
        return Err(e);
    }
    match united(run, &ctx, feature, depth) {
        Err(e) if e != Error::Canceled => {
            // The trim needs the body's depth in closed form.
            let Some(mut reach) = trim::Reach::new(body, motion, whole.at) else {
                return Err(e);
            };
            // The faces are fitted, within a tenth of the tolerance: a point on one the body only
            // touches may read as reached by that much.
            reach.hair = reach.hair.max(tol::LINEAR);
            run.poll()?;
            ctx.trimmed(&reach)
                .map_err(crate::error::unless_canceled(e))
        }
        other => other,
    }
}

/// Where a whole side swept by a sphere may fold and the sphere's center turns tighter than its
/// radius somewhere over the span, the refusal its fold plan gives, raised before the union and the
/// trim, which take long over such a face and refuse it as well.
///
/// The sweep of a ball is a tube about its center's path, which folds on the inside of a bend
/// where the path's curvature times the radius exceeds one: `|c' × c''|·R > |c'|³`, which keeps no
/// division where the center comes to rest. The test reads that at instants across the span, so
/// it may miss a bend tight over less than one of their steps: it only saves time, and a ball it
/// misses goes on to the union and the trim as before.
fn tight_ball(ctx: &Ctx) -> Option<Error> {
    for side in ctx.sides.iter().filter(|s| s.whole && s.folds) {
        if turns_tight(ctx, side.owner) {
            let why = side.doubt.clone().unwrap_or_else(|| {
                "a sweep along a motion whose velocity changes on the body, whose swept face \
                 folds"
                    .into()
            });
            return Some(Error::Unsupported(format!(
                "{why}, where a ball's center turns tighter than its radius"
            )));
        }
    }
    None
}

/// Whether face `f` is a sphere's whose center turns tighter than its radius at one of the instants
/// [`tight_ball`] reads across the span.
fn turns_tight(ctx: &Ctx, f: usize) -> bool {
    const INSTANTS: usize = 64;
    let Surface::Sphere(ball) = &ctx.faces[f].surface else {
        return false;
    };
    let (t0, t1) = ctx.span;
    let center = Jet3::constant(ball.frame.origin - Point3::ZERO);
    (0..=INSTANTS).any(|k| {
        let tau = t0 + (t1 - t0) * k as f64 / INSTANTS as f64;
        let Some(pose) = ctx.motion.pose_jet(Jet::var(0, tau)) else {
            return false;
        };
        let c = pose.point(center);
        let (v, a) = (c.d1(0), c.diff(0).d1(0));
        v.cross(a).norm() * ball.radius > v.norm().powi(3)
    })
}

/// The body at the start of `ctx`'s span united with what each face sweeps where the motion carries
/// it outward, and where one of those runs into itself, the union of the sweeps over the span's two
/// halves.
fn united(run: &Run, ctx: &Ctx, feature: &str, depth: usize) -> Result<Brep> {
    let (body, motion, whole) = (ctx.body, ctx.motion, ctx.bounds);
    let span = whole.at;
    let mut parts = Vec::new();
    for f in 0..ctx.faces.len() {
        if !ctx.moves_out(f) {
            continue;
        }
        run.poll()?;
        match ctx.assemble(Some(f)) {
            Ok(b) => parts.push(b),
            Err(Error::InvalidResult(_)) if depth < DEPTH => {
                let mid = 0.5 * (span.0 + span.1);
                let first = Span {
                    at: (span.0, mid),
                    held: (whole.held.0, false),
                };
                let second = Span {
                    at: (mid, span.1),
                    held: (false, whole.held.1),
                };
                let a = within(run, body, motion, feature, first, depth + 1)?;
                let b = within(run, body, motion, feature, second, depth + 1)?;
                return union(run, &a, &b);
            }
            Err(e) => return Err(e),
        }
    }
    let mut out = body.clone();
    out.transform(&motion.rate(span.0).0);
    for p in &parts {
        out = union(run, &out, p)?;
    }
    Ok(out)
}

/// A face of the body: its surface, which way is out, its domain, whether the motion keeps it in
/// its own surface throughout.
struct Face {
    id: FaceId,
    surface: Surface,
    out: f64,
    dom: Domain,
    still: bool,
    /// Where the face's grazing curves have no closed form, its funnel over the span, every
    /// sheet of it monotone along the parameter `along` (0 for `u`, 1 for `v`): the curves are
    /// then that parameter as a function of the other one and τ.
    graph: Option<Graph>,
}

/// A face's funnel over a span as the graph of one parameter, `along`, over the other and τ.
struct Graph {
    along: usize,
    funnel: Funnel,
    /// Of each sheet, the curve it is a piece of: sheets that rise or fall alike and whose boxes
    /// touch, one after another, are one curve's. A face that winds more than once round the
    /// motion's axis, as a thread's flank does, has several curves of one sense, each a graph of
    /// its own.
    parts: Vec<usize>,
}

/// The curve each sheet of the funnel `found` of `surface` is a piece of, counted from zero: two
/// sheets of one chart and one sense whose closed boxes meet are of one curve, and so are any two
/// joined through others. Where the surface closes on itself along a parameter, boxes a period
/// apart along it meet as well, as a curve that runs over the seam passes between them. A curve
/// is connected, and it passes from box to box only through where they meet, so no curve is
/// split; two curves are taken for one only where a box of each meets a box of the other.
fn parts(found: &Funnel, surface: &Surface) -> Vec<usize> {
    let sheets = &found.sheets;
    let periods = [surface.u_period(), surface.v_period(), None];
    let meet = |a: &funnel::Sheet, b: &funnel::Sheet| {
        a.chart == b.chart
            && a.along == b.along
            && a.rising == b.rising
            && (0..3).all(|k| {
                let touch = |shift: f64| a.lo[k] <= b.hi[k] + shift && b.lo[k] + shift <= a.hi[k];
                let round = periods[k].filter(|_| a.chart == funnel::Chart::Own);
                touch(0.0) || round.is_some_and(|p| touch(p) || touch(-p))
            })
    };
    // In order of the instants they start at, a sheet meets none that starts after it ends: the
    // instants close on nothing, whatever the surface does.
    let mut order: Vec<usize> = (0..sheets.len()).collect();
    order.sort_by(|&i, &j| sheets[i].lo[2].total_cmp(&sheets[j].lo[2]));
    let mut beside: Vec<Vec<usize>> = vec![Vec::new(); sheets.len()];
    for (at, &i) in order.iter().enumerate() {
        for &j in &order[at + 1..] {
            if sheets[j].lo[2] > sheets[i].hi[2] {
                break;
            }
            if meet(&sheets[i], &sheets[j]) {
                beside[i].push(j);
                beside[j].push(i);
            }
        }
    }
    let mut part = vec![usize::MAX; sheets.len()];
    let mut count = 0;
    for start in 0..sheets.len() {
        if part[start] != usize::MAX {
            continue;
        }
        part[start] = count;
        let mut open = vec![start];
        while let Some(i) = open.pop() {
            for &j in &beside[i] {
                if part[j] == usize::MAX {
                    part[j] = count;
                    open.push(j);
                }
            }
        }
        count += 1;
    }
    part
}

/// The funnel of a moving face whose grazing curves have no closed form: a spline face, or an
/// extrusion of a spline whose curves are not graphs over its curve's parameter. A graph over `u`
/// is taken where the funnel is one, else one over `v`; a face whose curve turns back along both
/// is refused.
fn graph_of(
    run: &Run,
    surface: &Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Option<Graph>> {
    let bounded = funnel::bounded(motion, span);
    match surface {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => {
            return Ok(None);
        }
        // Under a motion whose velocity the funnel cannot bound, as one along a circle, an
        // extrusion keeps its closed form; a spline face, which has none, is refused below.
        Surface::Extrusion(_) if !bounded || funnel::spline_form(surface, uv).is_none() => {
            return Ok(None);
        }
        Surface::Extrusion(_) | Surface::Nurbs(_) => {}
        _ => {
            return Err(Error::Unsupported(format!(
                "a sweep along a motion whose velocity changes on the body, of a {} face",
                surface.kind()
            )));
        }
    }
    let ruled = matches!(surface, Surface::Extrusion(_));
    match funnel::solve_either(run, surface, uv, motion, span, ruled) {
        // An extrusion's rate is affine along its rulings, so where the curves are graphs over
        // its curve's parameter their closed form reads them: that graph is taken wherever there
        // is one, however soon the other is proved.
        Ok((1, _)) if ruled => Ok(None),
        Ok((along, funnel)) => {
            let parts = parts(&funnel, surface);
            Ok(Some(Graph {
                along,
                funnel,
                parts,
            }))
        }
        // An extrusion whose curves turn back both ways is left to its closed form.
        Err(Error::Unsupported(_)) if ruled => Ok(None),
        Err(Error::Unsupported(first)) => Err(Error::Unsupported(format!(
            "a sweep along a motion whose velocity changes on the body, of a {} face whose \
             grazing curves turn back along both its parameters: {first}",
            surface.kind()
        ))),
        Err(e) => Err(e),
    }
}

/// An edge of the body: its curve and ends, and each of its coedges with its face's index.
struct Edge {
    id: EdgeId,
    curve: Curve,
    range: (f64, f64),
    v0: usize,
    v1: usize,
    sides: Vec<(CoedgeId, usize)>,
}

/// A piece of curve where a face grazes the motion along an edge: its points in the edge's plane
/// of (τ, edge parameter), the face, and the piece of the result it is.
struct Graze {
    edge: usize,
    face: usize,
    pts: Vec<crate::math::Vec2>,
    piece: usize,
    ends: (usize, usize),
}

/// What the sweep over one span is built from.
struct Ctx<'a> {
    body: &'a Brep,
    motion: &'a Motion,
    span: (f64, f64),
    bounds: Span,
    size: f64,
    faces: Vec<Face>,
    edges: Vec<Edge>,
    cut0: Cut,
    cut1: Cut,
    pool: Vec<Point3>,
    pieces: Vec<PieceGeom>,
    /// Each body vertex's places along its path where a face's grazing curve passes it.
    events: HashMap<usize, Vec<(f64, usize)>>,
    /// The piece of a vertex's path between two of its places.
    paths: HashMap<(usize, usize), usize>,
    grazes: Vec<Graze>,
    sides: Vec<Side>,
    /// The vertices where an edge's two grazing curves cross: there the edge moves along itself,
    /// and its sheet pinches to a point from which a curve where it passes through itself starts.
    pinches: Vec<usize>,
    /// Each grazing piece's edge and its curve in that edge's plane.
    images: HashMap<usize, trim::ImageCurve>,
    /// Pieces cut where the curves of a fold cross them: each one's stretches, in order along it.
    subs: HashMap<usize, Vec<usize>>,
    /// Stretches of the faces' grazing curves at the span's ends that no kept swept face runs
    /// along: the part of the body's face beside each lies inside the sweep.
    dropped: crate::hash::HashSet<usize>,
    /// Cuts across the body's faces at the span's ends where a swept face folds.
    chords: Vec<fins::Chord>,
}

/// A swept face: the body face whose outward-moving part's sweep it bounds, faced out of that
/// sweep, and whether it bounds the whole sweep too (an edge's face where just one face beside the
/// edge moves outward, or a grazing curve's).
struct Side {
    face: OutFace,
    owner: usize,
    whole: bool,
    /// Whether it folds back on itself, past a cusp of the envelope.
    folds: bool,
    /// Why it is taken to fold where that is not known: the reason its sheet's fin plan was
    /// refused. Such a side is marked [`Side::folds`], so the sweep is never assembled from it
    /// directly but united and trimmed, where the trim judges each face by whether the body
    /// reaches it.
    doubt: Option<String>,
    /// Whether it bounds what its face sweeps from within, on the inner side of a turn: the face's
    /// grazing curve, where the rate's change along the way a point of space moves over the body
    /// ([`charmap::CharMap::rise`]) is negative. Each point of it is held by the body just before
    /// and just after the instant the body grazes it there, its depth then least, so it lies inside
    /// the whole sweep and bounds only the sweep of the face's outward-moving part.
    inner: bool,
    /// The edge whose plane of (τ, edge parameter) its surface is fitted at, for an edge's face.
    edge: Option<usize>,
}

/// A stretch of the motion's parameter, and whether a face moves within its own surface at each
/// end.
#[derive(Clone, Copy)]
struct Span {
    at: (f64, f64),
    held: (bool, bool),
}

/// The velocity of the body's points, in its own frame, at `tau`, read a hair inside the span at an
/// end where a face moves within its own surface.
fn twist_at(motion: &Motion, span: Span, tau: f64) -> Twist {
    let eps = 1e-9 * (span.at.1 - span.at.0);
    let lo = if span.held.0 {
        span.at.0 + eps
    } else {
        f64::NEG_INFINITY
    };
    let hi = if span.held.1 {
        span.at.1 - eps
    } else {
        f64::INFINITY
    };
    motion.body_twist(tau.clamp(lo, hi))
}

/// The points of face `f` of `body` the rate is sampled at, with the outward normal there.
fn face_samples(body: &Brep, f: FaceId) -> Vec<(Point3, Vec3)> {
    let face = body.face(f);
    let out = if face.reversed { -1.0 } else { 1.0 };
    let dom = face_domain(body, f);
    let mut uvs = dom.interior_points();
    uvs.extend(dom.samples().iter().flatten().flatten().copied());
    uvs.iter()
        .map(|uv| {
            (
                face.surface.eval(uv.x, uv.y),
                face.surface.normal(uv.x, uv.y) * out,
            )
        })
        .collect()
}

/// The places inside the motion where a face that moves outward somewhere moves within its own
/// surface for an instant.
fn stills(body: &Brep, motion: &Motion) -> Vec<f64> {
    let size = measure::bbox(body).diagonal();
    let n = 256;
    let speed = (0..=n)
        .map(|k| {
            let tw = motion.body_twist(k as f64 / n as f64);
            tw.omega.norm() * size + tw.v.norm()
        })
        .fold(0.0, f64::max);
    let mut out: Vec<f64> = Vec::new();
    for f in body.face_ids() {
        let samples = face_samples(body, f);
        let rate = |tau: f64| {
            let tw = motion.body_twist(tau);
            samples
                .iter()
                .map(|(p, n)| n.dot(tw.at(*p)).abs())
                .fold(0.0, f64::max)
        };
        let vals: Vec<f64> = (0..=n).map(|k| rate(k as f64 / n as f64)).collect();
        if vals.iter().all(|&v| v <= 1e-9 * speed) {
            continue;
        }
        for k in 1..n {
            if vals[k] > vals[k - 1] || vals[k] > vals[k + 1] || vals[k] > 1e-3 * speed {
                continue;
            }
            // Golden-section search for the least rate between the neighbours.
            let (mut a, mut b) = ((k - 1) as f64 / n as f64, (k + 1) as f64 / n as f64);
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (x1, x2) = (b - g * (b - a), a + g * (b - a));
                if rate(x1) < rate(x2) {
                    b = x2;
                } else {
                    a = x1;
                }
            }
            let t = 0.5 * (a + b);
            if rate(t) <= STILL * speed && !out.iter().any(|&o| (o - t).abs() <= 1e-9) {
                out.push(t);
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// The rate of change of the body's velocity at `tau`, read toward the inside of a span that
/// runs `len` from there (negative where the span ends at `tau`), times that span's sign: the sign
/// the velocity takes on just inside. A one-sided difference of fourth order, so where a face moves
/// within its own surface at `tau`, its grazing curve there is placed as exactly as one inside.
pub(super) fn turning(motion: &Motion, tau: f64, len: f64) -> Twist {
    let h = 1e-3 * len;
    let weights = [-25.0, 48.0, -36.0, 16.0, -3.0];
    let mut out = Twist {
        omega: Vec3::ZERO,
        v: Vec3::ZERO,
    };
    for (k, w) in weights.iter().enumerate() {
        let tw = motion.body_twist(tau + h * k as f64);
        out.omega += tw.omega * *w;
        out.v += tw.v * *w;
    }
    out
}

/// Whether the motion keeps face `f` of `body`, whose box is `size` across, in its own surface
/// at `tau`. The size is the caller's to measure, once: a body of many spline faces costs far
/// more to box than a face costs to ask about.
pub(super) fn held(body: &Brep, motion: &Motion, size: f64, f: FaceId, tau: f64) -> bool {
    let tw = motion.body_twist(tau);
    let speed = tw.omega.norm() * size + tw.v.norm();
    face_samples(body, f)
        .iter()
        .all(|(p, n)| n.dot(tw.at(*p)).abs() <= 1e-9 * speed.max(1e-300))
}

/// The body cut along its grazing curves at the start of `span` (`first`) or its end. A face the
/// motion keeps in its own surface there grazes, as the motion runs on, where the rate of change
/// of its velocity lies in it, read by one-sided differences into the span.
fn end_cut(
    body: &Brep,
    motion: &Motion,
    span: (f64, f64),
    faces: &[Face],
    first: bool,
) -> Result<Cut> {
    let (tau, dir) = if first { (span.0, 1.0) } else { (span.1, -1.0) };
    let size = measure::bbox(body).diagonal();
    let tw = motion.body_twist(tau);
    let change = turning(motion, tau, dir * (span.1 - span.0));
    let plain = move |p: Point3| tw.at(p);
    let turned = move |p: Point3| change.at(p);
    let fields: Vec<&dyn Fn(Point3) -> Vec3> = faces
        .iter()
        .map(|f| {
            if !f.still && held(body, motion, size, f.id, tau) {
                &turned as &dyn Fn(Point3) -> Vec3
            } else {
                &plain as &dyn Fn(Point3) -> Vec3
            }
        })
        .collect();
    cut::cut_by(body, &fields, None)
}

impl<'a> Ctx<'a> {
    /// With `start`, the cut of the body the span before ends on, which this one starts on: the
    /// two are cut along the same curves, and a face the motion holds there is carried outward
    /// after it just where it was not before.
    fn new(
        run: &Run,
        body: &'a Brep,
        motion: &'a Motion,
        whole: Span,
        start: Option<&Cut>,
    ) -> Result<Ctx<'a>> {
        let mut ctx = Ctx::uncut(body, motion, whole);
        let span = whole.at;
        for f in &mut ctx.faces {
            if !f.still {
                f.graph = graph_of(run, &f.surface, (f.dom.lo, f.dom.hi), motion, span)?;
            }
        }
        let cut0 = match start {
            None => end_cut(body, motion, span, &ctx.faces, true)?,
            Some(cut) => {
                let mut cut = cut.clone();
                for part in &mut cut.parts {
                    let f = &ctx.faces[part.face];
                    if f.still {
                        part.front = false;
                    } else if held(body, motion, ctx.size, f.id, span.0) {
                        part.front = !part.front;
                    }
                }
                cut
            }
        };
        let cut1 = end_cut(body, motion, span, &ctx.faces, false)?;
        let (pose0, pose1) = (motion.rate(span.0).0, motion.rate(span.1).0);
        let n0 = cut0.pool.len();
        let np0 = cut0.pieces.len();
        ctx.pool = cut0.pool.iter().map(|&p| pose0.point(p)).collect();
        ctx.pool.extend(cut1.pool.iter().map(|&p| pose1.point(p)));
        for (c, t, shift) in [(&cut0, &pose0, 0), (&cut1, &pose1, n0)] {
            for pg in &c.pieces {
                ctx.pieces.push(PieceGeom {
                    curve: pg.curve.as_ref().map(|k| Rc::new(k.transformed(t))),
                    range: pg.range,
                    v0: pg.v0 + shift,
                    v1: pg.v1 + shift,
                    tol: pg.tol,
                });
            }
        }
        debug_assert_eq!(ctx.pieces.len(), np0 + cut1.pieces.len());
        (ctx.cut0, ctx.cut1) = (cut0, cut1);
        Ok(ctx)
    }

    /// The body's faces and edges and the motion over `whole`, before the body is cut at its ends and
    /// before any face's funnel is sought: all that its exact sheets ask for.
    fn uncut(body: &'a Brep, motion: &'a Motion, whole: Span) -> Ctx<'a> {
        let span = whole.at;
        let size = measure::bbox(body).diagonal();
        let mut faces = Vec::new();
        let n = 64;
        for f in body.face_ids() {
            let face = body.face(f);
            let samples = face_samples(body, f);
            let still = (0..=n).all(|k| {
                let tw = motion.body_twist(span.0 + (span.1 - span.0) * k as f64 / n as f64);
                let speed = tw.omega.norm() * size + tw.v.norm();
                samples
                    .iter()
                    .all(|(p, nn)| nn.dot(tw.at(*p)).abs() <= 1e-9 * speed.max(1e-300))
            });
            let dom = face_domain(body, f);
            faces.push(Face {
                id: f,
                surface: face.surface.clone(),
                out: if face.reversed { -1.0 } else { 1.0 },
                dom,
                still,
                graph: None,
            });
        }
        let index: HashMap<FaceId, usize> =
            faces.iter().enumerate().map(|(i, f)| (f.id, i)).collect();
        let mut sides: HashMap<EdgeId, Vec<(CoedgeId, usize)>> = HashMap::default();
        for f in &faces {
            for &lp in &body.face(f.id).loops {
                for &c in &body.lp(lp).coedges {
                    sides
                        .entry(body.coedge(c).edge)
                        .or_default()
                        .push((c, index[&f.id]));
                }
            }
        }
        let mut edges = Vec::new();
        for e in body.edge_ids() {
            let edge = body.edge(e);
            let Some(curve) = edge.curve.clone() else {
                continue;
            };
            edges.push(Edge {
                id: e,
                curve,
                range: edge.range,
                v0: edge.start.index(),
                v1: edge.end.index(),
                sides: sides.remove(&e).unwrap_or_default(),
            });
        }
        Ctx {
            body,
            motion,
            span,
            bounds: whole,
            size,
            faces,
            edges,
            cut0: Cut::default(),
            cut1: Cut::default(),
            pool: Vec::new(),
            pieces: Vec::new(),
            events: HashMap::default(),
            paths: HashMap::default(),
            grazes: Vec::new(),
            sides: Vec::new(),
            pinches: Vec::new(),
            images: HashMap::default(),
            subs: HashMap::default(),
            dropped: Default::default(),
            chords: Vec::new(),
        }
    }

    fn pose(&self, tau: f64) -> Transform {
        self.motion.rate(tau).0
    }

    fn twist(&self, tau: f64) -> Twist {
        twist_at(self.motion, self.bounds, tau)
    }

    /// The outward normal of face `f` where coedge `c` passes at its edge's parameter `t`.
    fn normal_on(&self, c: CoedgeId, f: usize, t: f64) -> Vec3 {
        let uv = self.body.coedge_uvs(c, &[t])[0];
        self.faces[f].surface.normal(uv.x, uv.y) * self.faces[f].out
    }

    /// A new vertex of the result.
    fn vertex(&mut self, p: Point3) -> usize {
        self.pool.push(p);
        self.pool.len() - 1
    }

    /// The vertex where the path of body vertex `v` is at `tau`, made once for every face whose
    /// grazing curve passes `v` there.
    fn event(&mut self, v: usize, tau: f64) -> usize {
        let reach = 1e-7 * (self.span.1 - self.span.0);
        if let Some(&(_, id)) = self
            .events
            .get(&v)
            .and_then(|l| l.iter().find(|e| (e.0 - tau).abs() <= reach))
        {
            return id;
        }
        let p = self.pose(tau).point(self.cut0.pool[v]);
        let id = self.vertex(p);
        self.events.entry(v).or_default().push((tau, id));
        id
    }

    /// The places along body vertex `v`'s path, from the start of the span to its end.
    fn stops(&self, v: usize) -> Vec<(f64, usize)> {
        let mut list = vec![(self.span.0, v), (self.span.1, v + self.cut0.pool.len())];
        list.extend(self.events.get(&v).cloned().unwrap_or_default());
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
        list
    }

    /// The piece of body vertex `v`'s path from `a` to `b`, made once.
    fn path(&mut self, v: usize, a: (f64, usize), b: (f64, usize)) -> Result<usize> {
        if let Some(&p) = self.paths.get(&(a.1, b.1)) {
            return Ok(p);
        }
        // Fitted at τ itself, so its parameter is the plane's along the path.
        let q = self.cut0.pool[v];
        let at = |tau: f64| self.motion.rate(tau).0.point(q);
        let curve = fit::fit_curve(&at, (a.0, b.0))?;
        let range = (a.0, b.0);
        self.pieces.push(PieceGeom {
            curve: Some(Rc::new(curve)),
            range,
            v0: a.1,
            v1: b.1,
            tol: tol::LINEAR,
        });
        let id = self.pieces.len() - 1;
        self.paths.insert((a.1, b.1), id);
        Ok(id)
    }

    /// The faces the edges and the grazing curves sweep.
    fn laterals(&mut self, feature: &str) -> Result<()> {
        edges::grazes(self)?;
        edges::faces(self, feature)?;
        faces::faces(self, feature)
    }

    /// Whether the motion carries any of face `f` outward over the span.
    fn moves_out(&self, f: usize) -> bool {
        self.sides.iter().any(|s| s.owner == f)
            || self.cut0.parts.iter().any(|p| p.face == f && p.front)
            || self.cut1.parts.iter().any(|p| p.face == f && p.front)
    }

    /// The swept faces, closed by the body where the span starts less the faces the motion
    /// carries outward there, and those faces where it ends. With `only`, what that face sweeps
    /// where the motion carries it outward: its swept faces, closed by the parts of it carried
    /// outward at the start, turned inside out, and at the end.
    fn assemble(&self, only: Option<usize>) -> Result<Brep> {
        let out = self.faces_of(only, false, [Cap::All; 2])?;
        let vtol = vec![tol::LINEAR; self.pool.len()];
        if only.is_none() {
            // Where the whole is refused the sweep is built face by face, whatever the refusal
            // lists.
            return sew::assemble_or_refuse(out, &self.pool, &vtol, &self.pieces);
        }
        sew::assemble(out, &self.pool, &vtol, &self.pieces)
    }

    /// The faces of [`Ctx::assemble`] with `None`, each trimmed to what the moving body never
    /// reaches into (Ilieş and Shapiro 1999; Erdim and Ilieş 2008): where the motion carries the
    /// body back over where it has been, they run inside the swept solid and cross each other,
    /// and a point of one is on the solid's boundary just where the body at no instant holds it.
    fn trimmed(&self, reach: &trim::Reach) -> Result<Brep> {
        // The body's faces at the span's ends are marked as caps, 0 at its start and 1 at its
        // end: the trim finds a crossing on one by the body's own depth there.
        let faces = self.faces_of(None, true, [Cap::All; 2])?;
        let mut planes: Vec<Option<usize>> = self
            .sides
            .iter()
            .filter(|s| s.whole)
            .map(|s| s.edge)
            .collect();
        planes.resize(faces.len(), None);
        let images = trim::Images {
            planes,
            curves: self
                .images
                .iter()
                .map(|(&p, im)| (p, vec![im.clone()]))
                .collect(),
        };
        trim::crossed(
            faces,
            self.pool.clone(),
            self.pieces.clone(),
            &self.pinches,
            &images,
            reach,
        )
    }

    /// The faces [`Ctx::assemble`] sews: the swept faces first, then the body's at the span's
    /// start, then at its end; with `marked`, each of the body's marked as a cap, 0 at the start
    /// and 1 at the end.
    fn faces_of(&self, only: Option<usize>, marked: bool, caps: [Cap; 2]) -> Result<Vec<OutFace>> {
        let mut out: Vec<OutFace> = self
            .sides
            .iter()
            .filter(|s| match only {
                None => s.whole,
                Some(f) => s.owner == f,
            })
            .map(|s| s.face.clone())
            .collect();
        let n0 = self.cut0.pool.len();
        let np0 = self.cut0.pieces.len();
        let curves: Vec<Option<Rc<Curve>>> = self.pieces.iter().map(|p| p.curve.clone()).collect();
        for (cut, t, start, shift, pshift, cap, tau) in [
            (
                &self.cut0,
                self.pose(self.span.0),
                true,
                0,
                0,
                caps[0],
                self.span.0,
            ),
            (
                &self.cut1,
                self.pose(self.span.1),
                false,
                n0,
                np0,
                caps[1],
                self.span.1,
            ),
        ] {
            for part in &cut.parts {
                let keep = match only {
                    None => part.front != start,
                    Some(f) => part.face == f && part.front,
                } && match cap {
                    Cap::All => true,
                    Cap::Held => {
                        let f = &self.faces[part.face];
                        !f.still && held(self.body, self.motion, self.size, f.id, tau)
                    }
                    Cap::None => false,
                };
                if !keep {
                    continue;
                }
                let loops = part
                    .loops
                    .iter()
                    .map(|l| {
                        l.iter()
                            .map(|tr| {
                                let p = tr.piece + pshift;
                                crate::boolean::domain::Trim {
                                    piece: p,
                                    curve: curves[p].clone(),
                                    pole: t.point(tr.pole),
                                    v0: tr.v0 + shift,
                                    v1: tr.v1 + shift,
                                    ..tr.clone()
                                }
                            })
                            .collect()
                    })
                    .collect();
                let mut face = OutFace {
                    surface: part.surface.transformed(&t),
                    reversed: part.reversed,
                    names: part.names.clone(),
                    loops,
                    memo: None,
                    side: (marked && cap == Cap::All).then_some(usize::from(!start)),
                };
                if start && only.is_some() {
                    face.flip();
                }
                fins::expand(self, &mut face);
                // Cut along the fins' chords that run across it.
                let end = if start { 0 } else { 1 };
                let verts: crate::hash::HashSet<usize> =
                    face.loops.iter().flatten().map(|t| t.v0).collect();
                // A chord runs from the face's boundary to its boundary, or to another chord where
                // it crosses a seam of the sheet inside the face.
                let mut chords: Vec<&fins::Chord> = self
                    .chords
                    .iter()
                    .filter(|c| c.end == end && c.face == part.face)
                    .collect();
                loop {
                    let ends = |v: usize, me: usize, chords: &[&fins::Chord]| {
                        verts.contains(&v)
                            || chords.iter().enumerate().any(|(k, c)| {
                                let pg = &self.pieces[c.piece];
                                k != me && (pg.v0 == v || pg.v1 == v)
                            })
                    };
                    let keep: Vec<bool> = (0..chords.len())
                        .map(|k| {
                            let pg = &self.pieces[chords[k].piece];
                            ends(pg.v0, k, &chords) && ends(pg.v1, k, &chords)
                        })
                        .collect();
                    if keep.iter().all(|&x| x) {
                        break;
                    }
                    let mut k = 0;
                    chords.retain(|_| {
                        k += 1;
                        keep[k - 1]
                    });
                }
                if chords.is_empty() || only.is_some() {
                    out.push(face);
                } else {
                    out.extend(fins::cut_cap(self, &face, &chords)?);
                }
            }
        }
        for face in out.iter_mut() {
            fins::expand(self, face);
        }
        Ok(out)
    }
}
