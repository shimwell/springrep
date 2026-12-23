//! Parts modelled separately rarely share one surface where they are meant to touch: each carries
//! its own fit of the shape they share, a little apart from the other's. Before the imprint, one
//! face of each such pair is laid on its mate's surface. Its edges stay where they are and carry
//! their distance from that surface as a local tolerance, as an import's edges do (doc/design.md,
//! "Tolerance policy"), so that the imprint finds the two faces on one surface and pools their
//! edges within those tolerances. Where neither face of a pair lies wholly on the other's surface,
//! as where one part's face spans two of the other's, the face an edge of its mate crosses is first
//! cut along that edge.

use super::super::{
    Face, Work,
    domain::{Cells, DomainOf, Frozen, Run},
    padded, ssi,
};
use crate::{
    Error, Result,
    ctx::Ctx,
    geom::{Curve, Surface},
    hash::HashMap,
    math::{Aabb, Point3, Vec2, Vec3},
    measure,
    mesh::bvh::Bvh,
    threads, tol,
    topo::{Brep, EdgeId, FaceId, PCurve, VertexId},
};

/// Samples a face takes across each of its parameters.
const ACROSS: usize = 8;
/// Points across each parameter of the finer grid that rules out points far from a surface.
const FINE: usize = 24;
/// Samples an edge takes along its range, besides its ends.
const ALONG: usize = 64;
/// Samples on each knot span of a spline edge, for its distance from a surface.
const PER_SPAN: usize = 8;
/// How many of an edge's largest sampled distances from a surface are refined to their peaks.
const PEAKS: usize = 4;
/// Golden-section steps refining a peak: each narrows its bracket by 0.618.
const REFINE: usize = 24;
/// The most Gauss-Newton steps finding a point's foot from a nearby point's.
const FOOT_STEPS: usize = 8;
/// The most times the cells about points of a face that lie on another, where no block of
/// four does, are sampled again, finer.
const DEPTH: usize = 2;
/// The most points about which cells are sampled again, at each depth.
const SEEDS: usize = 8;

/// What the laying changes: the parts that change, by index, and for each the input face each of
/// its faces is, or is a piece of.
pub(super) struct Laid {
    pub(super) parts: HashMap<usize, Brep>,
    pub(super) origins: HashMap<usize, Vec<FaceId>>,
}

/// The most rounds of cutting faces where their mates' edges cross them.
const ROUNDS: usize = 16;

/// A face to cut along a curve whose ends lie on its outline: an edge of its mate that crosses it.
struct Cut {
    side: usize,
    face: FaceId,
    curve: Curve,
    range: (f64, f64),
    ends: [Point3; 2],
}

/// Where a point lies on a face's outline: at a vertex, or on an edge at a parameter.
enum OnOutline {
    Vertex(VertexId),
    Edge(EdgeId, f64),
}

/// Lay each face that faces a face of another part over an area they share, lying wholly within
/// `tolerance` of its surface, on that surface. Where two faces share an area and neither lies
/// wholly within the tolerance of the other's surface, as patches of two surfaces with staggered
/// ends, a face is first cut along an edge of its mate that crosses it, ends on its outline and
/// lies within the tolerance of its surface, and the faces paired again, until every pair has a
/// face within its mate's surface.
pub(super) fn lay(ctx: &Ctx, parts: &[&Brep], tolerance: f64) -> Result<Laid> {
    let boxes = Bvh::of_boxes(
        parts
            .iter()
            .map(|p| padded(&measure::loose_bbox(p), tolerance))
            .collect(),
    );
    let mut near = Vec::new();
    let mut active = vec![false; parts.len()];
    for (i, a) in boxes.boxes().iter().enumerate() {
        ctx.poll()?;
        if a.is_empty() {
            continue;
        }
        boxes.query(a, &mut near);
        for &j in near.iter().filter(|&&j| j != i) {
            active[i] = true;
            active[j] = true;
        }
    }
    let active: Vec<usize> = (0..parts.len()).filter(|&i| active[i]).collect();
    let mut laid = Laid {
        parts: HashMap::default(),
        origins: HashMap::default(),
    };
    if active.is_empty() {
        return Ok(laid);
    }
    for _ in 0..ROUNDS {
        // What to lay where, or where to cut, worked out on the parts as they now are.
        let (lays, cuts) = {
            let now: Vec<&Brep> = parts
                .iter()
                .enumerate()
                .map(|(i, &part)| laid.parts.get(&i).unwrap_or(part))
                .collect();
            let mut w = Work::for_parts(&now, &active);
            w.ctx = ctx;
            let sharing = sharing_pairs(ctx, &w, tolerance)?;
            // The face whose surface each face takes.
            let mut onto: HashMap<usize, usize> = HashMap::default();
            let mut cuts: Vec<Cut> = Vec::new();
            let mut partial = None;
            for (fa, fb) in sharing {
                let (a, b) = (&w.faces[fa], &w.faces[fb]);
                let (face, mate) = if lies_within(now[b.side], b, &a.dom.surface, tolerance) {
                    (fb, fa)
                } else if lies_within(now[a.side], a, &b.dom.surface, tolerance) {
                    (fa, fb)
                } else {
                    partial = Some((a.side, b.side));
                    let cut =
                        crossing(&now, a, b, tolerance).or_else(|| crossing(&now, b, a, tolerance));
                    if let Some(cut) = cut
                        && !cuts
                            .iter()
                            .any(|c| c.side == cut.side && c.face == cut.face)
                    {
                        cuts.push(cut);
                    }
                    continue;
                };
                if let Some(&old) = onto.get(&face)
                    && old != mate
                    && !one_surface(&w.faces[old].dom.surface, &w.faces[mate].dom.surface)
                {
                    return Err(Error::Unsupported(
                        "a face lies within the contact tolerance of faces on two surfaces".into(),
                    ));
                }
                onto.insert(face, mate);
            }
            if let Some((i, j)) = partial {
                if cuts.is_empty() {
                    return Err(Error::Unsupported(format!(
                        "faces of parts {i} and {j} lie within the contact tolerance over part \
                         of what they share, but neither lies wholly within it of the other's \
                         surface, and no edge of either crosses the other"
                    )));
                }
                (Vec::new(), cuts)
            } else {
                (lays(&w, &now, &onto)?, Vec::new())
            }
        };
        if cuts.is_empty() {
            for (side, face, surface, reversed) in lays {
                ctx.poll()?;
                let part = laid
                    .parts
                    .entry(side)
                    .or_insert_with(|| parts[side].clone());
                if !part.resurface(face, surface, reversed) {
                    return Err(Error::Unsupported(
                        "a face with a seam or a pole cannot be laid on its mate's surface".into(),
                    ));
                }
                hold(part, face)?;
            }
            return Ok(laid);
        }
        for cut in cuts {
            ctx.poll()?;
            let part = laid
                .parts
                .entry(cut.side)
                .or_insert_with(|| parts[cut.side].clone());
            let origins = laid
                .origins
                .entry(cut.side)
                .or_insert_with(|| parts[cut.side].face_ids().collect());
            let g = apply(part, &cut, tolerance)?;
            debug_assert_eq!(g.index(), origins.len());
            origins.push(origins[cut.face.index()]);
        }
    }
    Err(Error::Unsupported(
        "faces within the contact tolerance could not be cut into pieces that each lie within \
         it of one surface"
            .into(),
    ))
}

/// The pairs of faces of different parts that share an area within `tolerance` ([`shares`]),
/// found on as many threads as the machine offers, on a frozen copy of each face.
fn sharing_pairs(ctx: &Ctx, w: &Work<'_>, tolerance: f64) -> Result<Vec<(usize, usize)>> {
    let boxes: Vec<Aabb> = w.faces.iter().map(|f| padded(&f.bbox, tolerance)).collect();
    let faces = Bvh::of_boxes(boxes.clone());
    let mut near = Vec::new();
    let mut tries = Vec::new();
    for (fa, a) in w.faces.iter().enumerate() {
        ctx.poll()?;
        faces.query(&boxes[fa], &mut near);
        // Two analytic surfaces that are one point set compare in closed form, and two equal
        // surfaces are one already. Any other pair is laid on one surface: two swept or spline
        // surfaces within the modelling tolerance by samples may still not be proven one.
        tries.extend(
            near.iter()
                .filter(|&&fb| {
                    let b = &w.faces[fb];
                    a.side < b.side && !one_surface(&a.dom.surface, &b.dom.surface)
                })
                .map(|&fb| (fa, fb)),
        );
    }
    let mut frozen: Vec<Option<Frozen>> = w.faces.iter().map(|_| None).collect();
    for &(fa, fb) in &tries {
        for f in [fa, fb] {
            if frozen[f].is_none() {
                frozen[f] = Some(w.faces[f].dom.clone().frozen());
            }
        }
    }
    let face = |f: usize| frozen[f].as_ref().expect("frozen above");
    // Each face in a pair is sampled once, its grid shared by every pair it is in.
    let sampled: Vec<usize> = (0..w.faces.len())
        .filter(|&f| frozen[f].is_some())
        .collect();
    let mut clouds: Vec<Option<Cloud>> = w.faces.iter().map(|_| None).collect();
    let made = threads::map(sampled.len(), sampled.len(), |k| {
        ctx.poll().map(|()| Cloud::of(face(sampled[k])))
    });
    for (&f, cloud) in sampled.iter().zip(made) {
        clouds[f] = Some(cloud?);
    }
    let cloud = |f: usize| clouds[f].as_ref().expect("sampled above");
    let diagonal: Vec<f64> = w.faces.iter().map(|f| f.bbox.diagonal()).collect();
    let found = threads::map(tries.len(), tries.len(), |k| {
        let (fa, fb) = tries[k];
        // The smaller face's samples find an area the two share.
        let (from, to) = if diagonal[fb] <= diagonal[fa] {
            (fb, fa)
        } else {
            (fa, fb)
        };
        ctx.poll().map(|()| {
            shares(
                face(from),
                cloud(from),
                face(to),
                cloud(to),
                &boxes[to],
                tolerance,
            )
        })
    });
    let mut pairs = Vec::new();
    for (&pair, shared) in tries.iter().zip(found) {
        if shared? {
            pairs.push(pair);
        }
    }
    Ok(pairs)
}

/// Each face to lay, by part and face, with the surface it takes and which way it faces on it. A
/// face laid on a face that is itself laid on a third takes the third's surface, facing the way
/// an odd or even number of turns over leaves it.
fn lays(
    w: &Work<'_>,
    now: &[&Brep],
    onto: &HashMap<usize, usize>,
) -> Result<Vec<(usize, FaceId, Surface, bool)>> {
    let mut faces: Vec<usize> = onto.keys().copied().collect();
    faces.sort_unstable();
    let mut out = Vec::new();
    for f in faces {
        let (mut mate, mut turns) = (f, 0);
        while let Some(&next) = onto.get(&mate) {
            mate = next;
            turns += 1;
            if turns > onto.len() {
                return Err(Error::Numerical(
                    "faces laid on each other in a ring".into(),
                ));
            }
        }
        let (face, to) = (&w.faces[f], &w.faces[mate]);
        let target = now[to.side].face(to.id);
        out.push((
            face.side,
            face.id,
            target.surface.clone(),
            target.reversed ^ (turns % 2 == 1),
        ));
    }
    Ok(out)
}

/// An edge of face `from` that crosses face `across`: it lies within `tolerance` of `across`'s
/// surface, its middle lies inside `across` away from its outline, and both its ends lie on that
/// outline.
fn crossing(now: &[&Brep], from: &Face, across: &Face, tolerance: f64) -> Option<Cut> {
    let (b, other) = (now[from.side], now[across.side]);
    let surface = &across.dom.surface;
    for e in edges_of(b, from.id) {
        let edge = b.edge(e);
        let Some(curve) = &edge.curve else {
            continue;
        };
        if edge_gap(b, e, surface) > tolerance {
            continue;
        }
        let (t0, t1) = edge.range;
        let mid = curve.eval(0.5 * (t0 + t1));
        let q = surface.project(mid);
        if across.dom.inside_point(mid, q).is_none()
            || outline_distance(other, across.id, mid) <= 10.0 * tolerance
        {
            continue;
        }
        let ends = [b.vertex(edge.start).point, b.vertex(edge.end).point];
        if ends
            .iter()
            .all(|&p| on_outline(other, across.id, p, tolerance).is_some())
        {
            return Some(Cut {
                side: across.side,
                face: across.id,
                curve: curve.clone(),
                range: edge.range,
                ends,
            });
        }
    }
    None
}

/// The distance from `p` to the nearest of face `f`'s edges.
fn outline_distance(b: &Brep, f: FaceId, p: Point3) -> f64 {
    edges_of(b, f)
        .into_iter()
        .map(|e| {
            let edge = b.edge(e);
            match &edge.curve {
                Some(c) => c.eval(c.project(p, edge.range.0, edge.range.1)).dist(p),
                None => b.vertex(edge.start).point.dist(p),
            }
        })
        .fold(f64::INFINITY, f64::min)
}

/// Where `p` lies on face `f`'s outline within `tolerance`: at a vertex if one is that near, or
/// inside an edge's range.
fn on_outline(b: &Brep, f: FaceId, p: Point3, tolerance: f64) -> Option<OnOutline> {
    let edges = edges_of(b, f);
    let mut best: Option<(f64, OnOutline)> = None;
    for &e in &edges {
        let edge = b.edge(e);
        for v in [edge.start, edge.end] {
            let d = b.vertex(v).point.dist(p);
            if d <= tolerance + b.vertex_tolerance(v) && best.as_ref().is_none_or(|x| d < x.0) {
                best = Some((d, OnOutline::Vertex(v)));
            }
        }
    }
    if best.is_some() {
        return best.map(|x| x.1);
    }
    for &e in &edges {
        let edge = b.edge(e);
        let Some(curve) = &edge.curve else {
            continue;
        };
        let (t0, t1) = edge.range;
        let t = curve.project(p, t0, t1);
        let d = curve.eval(t).dist(p);
        if d <= tolerance + b.edge_tolerance(e)
            && t0 < t
            && t < t1
            && best.as_ref().is_none_or(|x| d < x.0)
        {
            best = Some((d, OnOutline::Edge(e, t)));
        }
    }
    best.map(|x| x.1)
}

/// Cut face `cut.face` along `cut.curve`, its outline's edges split where the curve's ends lie on
/// them. The new edge and its vertices carry the tolerances their distance from the face's
/// surface, and from the curve's ends, need. Returns the new face.
fn apply(b: &mut Brep, cut: &Cut, tolerance: f64) -> Result<FaceId> {
    let mut ends = Vec::with_capacity(2);
    for &p in &cut.ends {
        let v = match on_outline(b, cut.face, p, tolerance) {
            Some(OnOutline::Vertex(v)) => v,
            Some(OnOutline::Edge(e, t)) => b.split_edge(e, t).0,
            None => {
                return Err(Error::Numerical(
                    "a cut's end left the outline it was found on".into(),
                ));
            }
        };
        ends.push(v);
    }
    if ends[0] == ends[1] {
        return Err(Error::Unsupported(
            "a cut along a mate's edge would start and end at one vertex".into(),
        ));
    }
    let surface = b.face(cut.face).surface.clone();
    // Each new coedge starts at a vertex of the loop where a coedge of it starts already: at that
    // coedge's parameters, so that a periodic parameter keeps to the face's own period.
    let seed = |b: &Brep, v: VertexId| {
        let lp = b.face(cut.face).loops[0];
        b.lp(lp)
            .coedges
            .iter()
            .find(|&&c| b.coedge_start(c) == v)
            .map(|&c| {
                let (t0, t1) = b.edge(b.coedge(c).edge).range;
                let t = if b.coedge(c).reversed { t1 } else { t0 };
                b.coedge_uvs(c, &[t])[0]
            })
            .unwrap_or_else(|| surface.project(b.vertex(v).point))
    };
    let kept = PCurve::Projected {
        seed: seed(b, ends[1]),
    };
    let taken = PCurve::Projected {
        seed: seed(b, ends[0]),
    };
    let g = b
        .split_face(
            cut.face,
            (ends[0], ends[1]),
            (cut.curve.clone(), cut.range),
            (kept, taken),
        )
        .ok_or_else(|| {
            Error::Unsupported(
                "a face with holes cannot yet be cut along a mate's edge across it".into(),
            )
        })?;
    // The new face's loop runs back along the cut from its start.
    let across = b
        .lp(b.face(g).loops[0])
        .coedges
        .iter()
        .find(|&&c| b.coedge_start(c) == ends[0])
        .map(|&c| b.coedge(c).edge)
        .ok_or_else(|| Error::Numerical("a cut face's loop lost the cut".into()))?;
    let need = edge_gap(b, across, &surface) * 1.25 + tol::LINEAR;
    widen_edge(b, across, need)?;
    let held = b.edge_tolerance(across);
    for (k, &v) in ends.iter().enumerate() {
        let need = (b.vertex(v).point.dist(cut.ends[k]) * 1.25 + tol::LINEAR).max(held);
        widen_vertex(b, v, need)?;
    }
    Ok(g)
}

/// Whether `a` and `b` need no laying: equal, or analytic and the same point set.
fn one_surface(a: &Surface, b: &Surface) -> bool {
    a == b || (ssi::analytic(a) && ssi::analytic(b) && ssi::same_domain(a, b))
}

/// A face's points at a grid over its parameter box, where they lie inside it, with their
/// parameters and outward normals, and the farthest apart two neighbours on the grid lie.
struct Cloud {
    grid: Vec<Option<(Vec2, Point3, Vec3)>>,
    /// Points at a finer grid over the whole parameter box, inside the face or not, which only
    /// rule out points far from the surface.
    fine: Vec<(Vec2, Point3, Vec3)>,
    spacing: f64,
    /// The most any neighbour on the grid leaves a point's tangent plane, over half the square of
    /// their distance: the curvature the cloud shows.
    bend: f64,
}

impl Cloud {
    fn of<T: Run, C: Cells>(dom: &DomainOf<T, C>) -> Cloud {
        let (lo, hi) = (dom.lo, dom.hi);
        let mut grid = Vec::with_capacity(ACROSS * ACROSS);
        for i in 0..ACROSS {
            let u = lo.x + (hi.x - lo.x) * (i as f64 + 0.5) / ACROSS as f64;
            for j in 0..ACROSS {
                let v = lo.y + (hi.y - lo.y) * (j as f64 + 0.5) / ACROSS as f64;
                let uv = Vec2::new(u, v);
                grid.push(
                    (dom.winding(uv) != 0).then(|| (uv, dom.surface.eval(u, v), dom.outward(uv))),
                );
            }
        }
        let mut fine = Vec::with_capacity(FINE * FINE);
        for i in 0..FINE {
            let u = lo.x + (hi.x - lo.x) * (i as f64 + 0.5) / FINE as f64;
            for j in 0..FINE {
                let v = lo.y + (hi.y - lo.y) * (j as f64 + 0.5) / FINE as f64;
                let (p, n) = (dom.surface.eval(u, v), dom.surface.normal(u, v));
                fine.push((Vec2::new(u, v), p, n));
            }
        }
        let (mut spacing, mut bend): (f64, f64) = (0.0, 0.0);
        for i in 0..FINE {
            for j in 0..FINE {
                let (_, p, n) = fine[i * FINE + j];
                for (di, dj) in [(1, 0), (0, 1), (1, 1)] {
                    if i + di < FINE && j + dj < FINE {
                        let (_, q, m) = fine[(i + di) * FINE + j + dj];
                        let d = p.dist(q);
                        spacing = spacing.max(d);
                        if d > 0.0 {
                            let off = n.dot(q - p).abs().max(m.dot(p - q).abs());
                            bend = bend.max(2.0 * off / (d * d));
                        }
                    }
                }
            }
        }
        Cloud {
            grid,
            fine,
            spacing,
            bend,
        }
    }

    /// The parameters of the point of the cloud nearest `p`, if it lies within `reach`, and
    /// `p` within `tolerance` of the surface by the point's tangent plane: off it by no more than
    /// the tolerance and twice the curvature the cloud shows allows over their distance.
    fn nearest(&self, p: Point3, reach: f64, tolerance: f64) -> Option<Vec2> {
        let mut best = None;
        let mut d = reach;
        for &(uv, q, n) in &self.fine {
            let e = q.dist(p);
            if e <= d {
                (best, d) = (Some((uv, q, n)), e);
            }
        }
        let (uv, q, n) = best?;
        (n.dot(p - q).abs() <= tolerance + self.bend * d * d).then_some(uv)
    }
}

/// Whether faces `from` and `to` share an area within `tolerance`: four neighbouring points of
/// `from`'s cloud lie within it of `to`'s surface, with their feet inside `to`, facing it. Every
/// point is first ruled in or out by `to`'s cloud ([`Cloud::nearest`]), and outside `near`, `to`'s
/// box padded by the tolerance; only points of four neighbours all ruled in are projected.
///
/// Where some points of the grid lie on `to` but no block of four does, the faces may share a
/// strip narrower than the grid's cells: the cells about each such point are sampled again on a
/// finer grid of `from`'s domain, `from_dom`, down to [`DEPTH`] times.
fn shares<T: Run, C: Cells>(
    from_dom: &DomainOf<T, C>,
    from: &Cloud,
    to: &DomainOf<T, C>,
    to_cloud: &Cloud,
    near: &Aabb,
    tolerance: f64,
) -> bool {
    let reach = to_cloud.spacing + tolerance;
    let inside = |p: Point3| (0..3).all(|k| near.min[k] <= p[k] && p[k] <= near.max[k]);
    let hints: Vec<Option<Vec2>> = from
        .grid
        .iter()
        .map(|g| {
            let &(_, p, _) = g.as_ref()?;
            if !inside(p) {
                return None;
            }
            to_cloud.nearest(p, reach, tolerance)
        })
        .collect();
    // The parameters on `to` of the foot of a point of `from` with outward normal `normal`, where
    // the point lies within the tolerance of `to`, inside it, facing it. From the nearest point of
    // the cloud, or a nearby point's foot, a walk finds the foot without a global search.
    let lies_on = |p: Point3, normal: Vec3, hint: Vec2| -> Option<Vec2> {
        let (q, foot, _) = to.surface.project_onward_at(p, hint);
        if foot.dist(p) > tolerance {
            return None;
        }
        let q = to.inside_point(p, q)?;
        (normal.dot(to.outward(q)) < 0.0).then_some(q)
    };
    // Each point's verdict, worked out once it is in a block of four all ruled in.
    let mut verdict: Vec<Option<Option<Vec2>>> = vec![None; hints.len()];
    let mut on = |k: usize| -> Option<Vec2> {
        if let Some(v) = verdict[k] {
            return v;
        }
        let v = match (from.grid[k], hints[k]) {
            (Some((_, p, normal)), Some(hint)) => lies_on(p, normal, hint),
            _ => None,
        };
        verdict[k] = Some(v);
        v
    };
    for i in 1..ACROSS {
        for j in 1..ACROSS {
            let block = [
                (i - 1) * ACROSS + j - 1,
                (i - 1) * ACROSS + j,
                i * ACROSS + j - 1,
                i * ACROSS + j,
            ];
            if block.iter().all(|&k| hints[k].is_some()) && block.iter().all(|&k| on(k).is_some()) {
                return true;
            }
        }
    }
    let mut seeds: Vec<(Vec2, Vec2)> = (0..hints.len())
        .filter(|&k| hints[k].is_some())
        .filter_map(|k| Some((from.grid[k]?.0, on(k)?)))
        .collect();
    // Half the side of the box sampled about a point: a cell of the grid it is a point of.
    let mut half = (from_dom.hi - from_dom.lo) * (1.0 / ACROSS as f64);
    for _ in 0..DEPTH {
        let mut next = Vec::new();
        for &(uv, hint) in seeds.iter().take(SEEDS) {
            let step = half * (2.0 / ACROSS as f64);
            let corner = uv - half;
            let mut feet: Vec<Option<(Vec2, Option<Vec2>)>> = Vec::with_capacity(ACROSS * ACROSS);
            for i in 0..ACROSS {
                for j in 0..ACROSS {
                    let s = Vec2::new(
                        corner.x + step.x * (i as f64 + 0.5),
                        corner.y + step.y * (j as f64 + 0.5),
                    );
                    feet.push((from_dom.winding(s) != 0).then(|| {
                        let p = from_dom.surface.eval(s.x, s.y);
                        (s, lies_on(p, from_dom.outward(s), hint))
                    }));
                }
            }
            let at = |k: usize| feet[k].is_some_and(|f| f.1.is_some());
            for i in 1..ACROSS {
                for j in 1..ACROSS {
                    let block = [
                        (i - 1) * ACROSS + j - 1,
                        (i - 1) * ACROSS + j,
                        i * ACROSS + j - 1,
                        i * ACROSS + j,
                    ];
                    if block.iter().all(|&k| at(k)) {
                        return true;
                    }
                }
            }
            next.extend(feet.iter().flatten().filter_map(|&(s, q)| Some((s, q?))));
        }
        seeds = next;
        half = half * (2.0 / ACROSS as f64);
    }
    false
}

/// Whether every sample of a grid over `face`, and of its edges, lies within `tolerance` of
/// `surface`.
fn lies_within(b: &Brep, face: &Face, surface: &Surface, tolerance: f64) -> bool {
    let dom = &face.dom;
    let (lo, hi) = (dom.lo, dom.hi);
    for i in 0..ACROSS {
        let u = lo.x + (hi.x - lo.x) * (i as f64 + 0.5) / ACROSS as f64;
        for j in 0..ACROSS {
            let v = lo.y + (hi.y - lo.y) * (j as f64 + 0.5) / ACROSS as f64;
            if dom.winding(Vec2::new(u, v)) != 0
                && foot_within(surface, dom.surface.eval(u, v), tolerance).is_none()
            {
                return false;
            }
        }
    }
    edges_within(b, face.id, surface, tolerance)
}

/// The parameters of `p`'s foot on `surface`, if it lies within `tolerance` of it.
fn foot_within(surface: &Surface, p: Point3, tolerance: f64) -> Option<Vec2> {
    let q = surface.project(p);
    (surface.eval(q.x, q.y).dist(p) <= tolerance).then_some(q)
}

/// The edges of face `f`, each once.
fn edges_of(b: &Brep, f: FaceId) -> Vec<EdgeId> {
    let mut edges: Vec<EdgeId> = b
        .face(f)
        .loops
        .iter()
        .flat_map(|&lp| b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge))
        .collect();
    edges.sort_unstable();
    edges.dedup();
    edges
}

/// The farthest edge `e` lies from `surface`: of its ends, at least [`ALONG`] samples and
/// [`PER_SPAN`] on each knot span of a spline, the largest of their local maxima refined to
/// their peaks.
fn edge_gap(b: &Brep, e: EdgeId, surface: &Surface) -> f64 {
    let edge = b.edge(e);
    let global = |p: Point3| {
        let q = surface.project(p);
        (q, surface.eval(q.x, q.y).dist(p))
    };
    let ends = global(b.vertex(edge.start).point)
        .1
        .max(global(b.vertex(edge.end).point).1);
    let Some(curve) = &edge.curve else {
        return ends;
    };
    let (t0, t1) = edge.range;
    // A spline bends independently on each knot span, so each span is sampled.
    let spans = match curve {
        Curve::BSpline(c) => spans_within(c.knots(), t0, t1),
        Curve::Nurbs(c) => spans_within(c.knots(), t0, t1),
        _ => 1,
    };
    let n = ALONG.max(PER_SPAN * spans);
    let at = |k: usize| t0 + (t1 - t0) * k as f64 / n as f64;
    // Each sample's foot is found from the one before it along the edge.
    let near = |p: Point3, from: Vec2| foot_from(surface, p, from).unwrap_or_else(|| global(p));
    let mut feet = Vec::with_capacity(n + 1);
    let mut from = global(curve.eval(t0)).0;
    for k in 0..=n {
        let (uv, gap) = near(curve.eval(at(k)), from);
        feet.push((uv, gap));
        from = uv;
    }
    let mut widest = feet.iter().map(|f| f.1).fold(ends, f64::max);
    // The samples' largest local maxima are refined between their neighbours: a gap that peaks
    // between two samples is found to its peak.
    let mut peaks: Vec<usize> = (1..n)
        .filter(|&k| feet[k].1 >= feet[k - 1].1 && feet[k].1 >= feet[k + 1].1)
        .collect();
    peaks.sort_by(|&i, &j| feet[j].1.total_cmp(&feet[i].1));
    for &k in peaks.iter().take(PEAKS) {
        let g = |t: f64| near(curve.eval(t), feet[k].0).1;
        let (mut lo, mut hi) = (at(k - 1), at(k + 1));
        let phi = 0.5 * (5f64.sqrt() - 1.0);
        let (mut x1, mut x2) = (hi - phi * (hi - lo), lo + phi * (hi - lo));
        let (mut g1, mut g2) = (g(x1), g(x2));
        for _ in 0..REFINE {
            if g1 > g2 {
                hi = x2;
                (x2, g2) = (x1, g1);
                x1 = hi - phi * (hi - lo);
                g1 = g(x1);
            } else {
                lo = x1;
                (x1, g1) = (x2, g2);
                x2 = lo + phi * (hi - lo);
                g2 = g(x2);
            }
        }
        widest = widest.max(g1).max(g2);
    }
    widest
}

/// The foot on `surface` of `p`, and its distance, by Gauss-Newton steps from `from`, the foot of
/// a point nearby: `None` where the steps do not settle on a point whose offset to `p` is square
/// to the surface. For a point within the tolerance of the surface, far closer than the surface
/// bends, that is the nearest point.
fn foot_from(surface: &Surface, p: Point3, from: Vec2) -> Option<(Vec2, f64)> {
    let mut uv = from;
    for _ in 0..FOOT_STEPS {
        let (q, su, sv) = surface.d1(uv.x, uv.y);
        let r = p - q;
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        if det.is_nan() || det <= 1e-24 * a * c {
            return None;
        }
        let (gu, gv) = (su.dot(r), sv.dot(r));
        let step = Vec2::new((c * gu - b * gv) / det, (a * gv - b * gu) / det);
        uv = uv + step;
        if (su * step.x + sv * step.y).norm() <= 1e-3 * tol::LINEAR {
            let (q, su, sv) = surface.d1(uv.x, uv.y);
            let r = p - q;
            let d = r.norm();
            let square = |t: Vec3| t.dot(r).abs() <= 1e-6 * t.norm() * d.max(tol::LINEAR);
            return (square(su) && square(sv)).then_some((uv, d));
        }
    }
    None
}

/// How many knot spans of `knots` lie in `[t0, t1]`, at least one.
fn spans_within(knots: &[f64], t0: f64, t1: f64) -> usize {
    let mut inner: Vec<f64> = knots
        .iter()
        .copied()
        .filter(|&k| k > t0 && k < t1)
        .collect();
    inner.dedup();
    inner.len() + 1
}

/// Whether every edge of face `f` lies within `tolerance` of `surface`.
fn edges_within(b: &Brep, f: FaceId, surface: &Surface, tolerance: f64) -> bool {
    edges_of(b, f)
        .into_iter()
        .all(|e| edge_gap(b, e, surface) <= tolerance)
}

/// Give each edge of face `f`, just laid on its mate's surface, the tolerance its distance from
/// that surface needs, and each vertex of those edges the widest of its edges' tolerances, so that
/// its sphere holds their tubes. A quarter more than the distance [`edge_gap`] finds is a margin
/// for a peak its samples miss.
fn hold(b: &mut Brep, f: FaceId) -> Result<()> {
    let surface = b.face(f).surface.clone();
    let edges = edges_of(b, f);
    for &e in &edges {
        let need = edge_gap(b, e, &surface) * 1.25 + tol::LINEAR;
        widen_edge(b, e, need)?;
    }
    for &e in &edges {
        let (start, end, t) = {
            let edge = b.edge(e);
            (edge.start, edge.end, b.edge_tolerance(e))
        };
        for v in [start, end] {
            widen_vertex(b, v, t)?;
        }
    }
    Ok(())
}

/// Raise edge `e`'s tolerance to `need`, which is never more than a quarter of the edge
/// (doc/design.md, "Tolerance policy"): an edge shorter than four times its distance from the
/// surface it is laid on is refused.
fn widen_edge(b: &mut Brep, e: EdgeId, need: f64) -> Result<()> {
    if need <= b.edge_tolerance(e) {
        return Ok(());
    }
    if need > 0.25 * measure::edge_length(b, e) {
        return Err(Error::Unsupported(
            "an edge to lay on its mate's surface is shorter than four times its distance from it"
                .into(),
        ));
    }
    b.set_edge_tolerance(e, need);
    Ok(())
}

/// Raise vertex `v`'s tolerance to `need`, which is never more than a quarter of an edge ending
/// at it.
fn widen_vertex(b: &mut Brep, v: VertexId, need: f64) -> Result<()> {
    if need <= b.vertex_tolerance(v) {
        return Ok(());
    }
    let shortest = b
        .edge_ids()
        .filter(|&e| {
            let edge = b.edge(e);
            !edge.is_degenerate() && (edge.start == v || edge.end == v)
        })
        .map(|e| measure::edge_length(b, e))
        .fold(f64::INFINITY, f64::min);
    if need > 0.25 * shortest {
        return Err(Error::Unsupported(
            "a vertex to lay on its mate's surface ends an edge shorter than four times its \
             distance from it"
                .into(),
        ));
    }
    b.set_vertex_tolerance(v, need);
    Ok(())
}
