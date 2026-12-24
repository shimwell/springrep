//! Parts modelled separately rarely share one surface where they are meant to touch: each carries
//! its own fit of the shape they share, a little apart from the other's. Before the imprint, one
//! face of each such pair is laid on its mate's surface. Its edges stay where they are and carry
//! their distance from that surface as a local tolerance, as an import's edges do (doc/design.md,
//! "Tolerance policy"), so that the imprint finds the two faces on one surface and pools their
//! edges within those tolerances. Faces that touch through one another, or that are on one surface
//! already, are laid together on the surface of one of them. Where neither face of a pair lies
//! wholly on the other's surface, as where one part's face spans two of the other's, the face its
//! mate's outline crosses is first cut along that outline.

use super::super::{
    Face, Work, csi,
    domain::{Cells, DomainOf, Frozen, Run, uv_rate},
    padded, ssi,
};
use super::{Glue, bound::shown_within, closest_approach};
use crate::{
    Error, Result,
    ctx::Ctx,
    geom::{Curve, Surface},
    hash::HashMap,
    math::{Aabb, Point3, Vec2, Vec3},
    measure,
    mesh::bvh::Bvh,
    threads, tol,
    topo::{Brep, EdgeId, FaceId, Link, PCurve, VertexId},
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
/// How many times the contact tolerance a strip two faces share is wide at least, for it to be
/// told from two faces that meet along an edge.
const NARROWEST: f64 = 10.0;

/// What the laying changes: the parts that change, by index, and for each the input face each of
/// its faces is, or is a piece of.
pub(super) struct Laid {
    pub(super) parts: HashMap<usize, Brep>,
    pub(super) origins: HashMap<usize, Vec<FaceId>>,
}

/// The most rounds of cutting faces where their mates' edges cross them.
const ROUNDS: usize = 16;

/// Samples along an edge at which two faces' outlines are compared.
const OUTLINE: usize = 8;

/// A face to cut along a stretch of its mate's outline that crosses it, both ends on its own.
struct Cut {
    side: usize,
    face: FaceId,
    stretches: Vec<Stretch>,
}

/// A stretch of an edge, and whether the outline it is part of runs along the edge's curve.
#[derive(Clone)]
struct Stretch {
    curve: Curve,
    range: (f64, f64),
    forward: bool,
}

impl Stretch {
    /// Where the outline enters the stretch and leaves it.
    fn ends(&self) -> [Point3; 2] {
        let (a, b) = (self.curve.eval(self.range.0), self.curve.eval(self.range.1));
        if self.forward { [a, b] } else { [b, a] }
    }
}

/// Where a point lies on a face's outline: at a vertex, or on an edge at a parameter.
enum OnOutline {
    Vertex(VertexId),
    Edge(EdgeId, f64),
}

/// Lay faces of different parts that face each other over an area they share, within `tolerance`,
/// on one surface: the surface of one of them, which every other lies wholly within `tolerance`
/// of ([`lays`]). Where two faces share an area and neither lies wholly within the tolerance of
/// the other's surface, as patches of two surfaces with staggered ends, a face is first cut along
/// the stretch of its mate's outline that crosses it, and the faces paired again, until every
/// pair has a face within its mate's surface.
///
/// Under [`Glue::Full`] only faces with one outline are a contact, and nothing is cut: the other
/// pairs are left as they are.
pub(super) fn lay(ctx: &Ctx, parts: &[&Brep], glue: Glue, tolerance: f64) -> Result<Laid> {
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
            let contact = |&(a, b): &(usize, usize)| {
                glue != Glue::Full || one_outline(&now, &w.faces[a], &w.faces[b], tolerance)
            };
            let mut pairing = Pairing::new(&w, &now, tolerance);
            let mut sharing = pairing.apart()?;
            sharing.retain(contact);
            // Whether the later part's face lies on the earlier's surface, and where it does not,
            // whether the earlier's lies on the later's.
            pairing.learn(sharing.iter().map(|&(a, b)| (b, a)).collect())?;
            let other: Vec<_> = sharing
                .iter()
                .copied()
                .filter(|&(a, b)| !pairing.lies(b, a))
                .collect();
            pairing.learn(other.clone())?;
            let mut cuts: Vec<Cut> = Vec::new();
            let mut partial = None;
            for (fa, fb) in other {
                ctx.poll()?;
                if pairing.lies(fa, fb) {
                    continue;
                }
                let (a, b) = (&w.faces[fa], &w.faces[fb]);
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
            }
            if let Some((i, j)) = partial {
                if cuts.is_empty() {
                    return Err(Error::Unsupported(format!(
                        "faces of parts {i} and {j} lie within the contact tolerance over part \
                         of what they share, but neither lies wholly within it of the other's \
                         surface, and no stretch of either's outline cuts the other in two"
                    )));
                }
                (Vec::new(), cuts)
            } else {
                pairing.close(&mut sharing, contact)?;
                (lays(&mut pairing, &sharing)?, Vec::new())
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

/// The search for pairs of faces of different parts that share an area within a tolerance
/// ([`shares`]), and for which lie wholly within it of which others' surfaces ([`lies_within`]),
/// on as many threads as the machine offers, on a frozen copy of each face. Each face is sampled
/// once, its grid shared by every pair it is in.
struct Pairing<'a, 'w> {
    w: &'a Work<'w>,
    now: &'a [&'a Brep],
    tolerance: f64,
    /// Each face's box, padded by the tolerance, and a tree of them.
    boxes: Vec<Aabb>,
    tree: Bvh,
    frozen: Vec<Option<Frozen>>,
    clouds: Vec<Option<Cloud>>,
    /// Whether the first face lies wholly within the tolerance of the second's surface.
    known: HashMap<(usize, usize), bool>,
}

impl<'a, 'w> Pairing<'a, 'w> {
    fn new(w: &'a Work<'w>, now: &'a [&'a Brep], tolerance: f64) -> Self {
        let boxes: Vec<Aabb> = w.faces.iter().map(|f| padded(&f.bbox, tolerance)).collect();
        Pairing {
            w,
            now,
            tolerance,
            tree: Bvh::of_boxes(boxes.clone()),
            boxes,
            frozen: w.faces.iter().map(|_| None).collect(),
            clouds: w.faces.iter().map(|_| None).collect(),
            known: HashMap::default(),
        }
    }

    /// The pairs that share an area and are not on one surface yet, the earlier part's face first.
    ///
    /// Two analytic surfaces that are one point set compare in closed form, and two equal surfaces
    /// are one already. Any other pair is laid on one surface: two swept or spline surfaces within
    /// the modelling tolerance by samples may still not be proven one.
    fn apart(&mut self) -> Result<Vec<(usize, usize)>> {
        let w = self.w;
        let mut near = Vec::new();
        let mut tries = Vec::new();
        for (fa, a) in w.faces.iter().enumerate() {
            w.ctx.poll()?;
            self.tree.query(&self.boxes[fa], &mut near);
            tries.extend(
                near.iter()
                    .filter(|&&fb| {
                        let b = &w.faces[fb];
                        a.side < b.side && !one_surface(&a.dom.surface, &b.dom.surface)
                    })
                    .map(|&fb| (fa, fb)),
            );
        }
        self.sharing(tries)
    }

    /// Adds to `pairs` those already on one surface that share an area with a face of `pairs`,
    /// directly or through others, where `contact` takes them.
    fn close(
        &mut self,
        pairs: &mut Vec<(usize, usize)>,
        contact: impl Fn(&(usize, usize)) -> bool,
    ) -> Result<()> {
        let w = self.w;
        let mut reached = vec![false; w.faces.len()];
        let mut near = Vec::new();
        let mut from = 0;
        // The faces reached last, whose pairs are not yet tried.
        while from < pairs.len() {
            let mut fresh: Vec<usize> = pairs[from..]
                .iter()
                .flat_map(|&(a, b)| [a, b])
                .filter(|&f| !std::mem::replace(&mut reached[f], true))
                .collect();
            from = pairs.len();
            fresh.sort_unstable();
            let mut tries = Vec::new();
            for &f in &fresh {
                w.ctx.poll()?;
                let a = &w.faces[f];
                self.tree.query(&self.boxes[f], &mut near);
                for &g in &near {
                    let b = &w.faces[g];
                    // A pair of two faces reached before was tried from the first of them; of two
                    // reached together, it is tried from the lower.
                    let tried = reached[g] && (fresh.binary_search(&g).is_err() || g < f);
                    if a.side != b.side && !tried && one_surface(&a.dom.surface, &b.dom.surface) {
                        tries.push((f.min(g), f.max(g)));
                    }
                }
            }
            pairs.extend(self.sharing(tries)?.into_iter().filter(&contact));
        }
        Ok(())
    }

    /// Works out, for each face and surface's face of `asks` not known yet, whether the one lies
    /// wholly within the tolerance of the other. The faces are of pairs already tried.
    fn learn(&mut self, mut asks: Vec<(usize, usize)>) -> Result<()> {
        asks.retain(|ask| !self.known.contains_key(ask));
        let (now, frozen, tolerance, ctx) = (self.now, &self.frozen, self.tolerance, self.w.ctx);
        let face = |f: usize| frozen[f].as_ref().expect("of a pair tried");
        let at: Vec<(usize, FaceId)> = asks
            .iter()
            .map(|&(f, _)| (self.w.faces[f].side, self.w.faces[f].id))
            .collect();
        let found = threads::map(asks.len(), asks.len(), |k| {
            let ((f, to), (side, id)) = (asks[k], at[k]);
            lies_within(ctx, now[side], id, face(f), &face(to).surface, tolerance)
        });
        for (ask, lies) in asks.into_iter().zip(found) {
            self.known.insert(ask, lies?);
        }
        Ok(())
    }

    /// Whether face `f` lies wholly within the tolerance of face `to`'s surface, as learned.
    fn lies(&self, f: usize, to: usize) -> bool {
        self.known[&(f, to)]
    }

    /// Those of `tries` that share an area.
    fn sharing(&mut self, tries: Vec<(usize, usize)>) -> Result<Vec<(usize, usize)>> {
        let (w, ctx) = (self.w, self.w.ctx);
        let mut sampled = Vec::new();
        for f in tries.iter().flat_map(|&(a, b)| [a, b]) {
            if self.frozen[f].is_none() {
                self.frozen[f] = Some(w.faces[f].dom.clone().frozen());
                sampled.push(f);
            }
        }
        let frozen = &self.frozen;
        let face = |f: usize| frozen[f].as_ref().expect("frozen above");
        let made = threads::map(sampled.len(), sampled.len(), |k| {
            ctx.poll().map(|()| Cloud::of(face(sampled[k])))
        });
        for (&f, cloud) in sampled.iter().zip(made) {
            self.clouds[f] = Some(cloud?);
        }
        let cloud = |f: usize| self.clouds[f].as_ref().expect("sampled above");
        let size: Vec<f64> = w.faces.iter().map(|f| f.bbox.diagonal()).collect();
        let (now, boxes, tolerance) = (self.now, &self.boxes, self.tolerance);
        let at: Vec<(usize, FaceId)> = w.faces.iter().map(|f| (f.side, f.id)).collect();
        let found = threads::map(tries.len(), tries.len(), |k| -> Result<bool> {
            ctx.poll()?;
            let (fa, fb) = tries[k];
            // The smaller face's samples find an area the two share.
            let (from, to) = if size[fb] <= size[fa] {
                (fb, fa)
            } else {
                (fa, fb)
            };
            if shares(cloud(from), face(to), cloud(to), &boxes[to], tolerance) {
                return Ok(true);
            }
            ctx.poll()?;
            let side = |f: usize| Side {
                b: now[at[f].0],
                id: at[f].1,
                dom: face(f),
                cloud: cloud(f),
                near: &boxes[f],
            };
            let (x, y) = (side(from), side(to));
            Ok(strip(&x, &y, tolerance) || strip(&y, &x, tolerance))
        });
        let mut pairs = Vec::new();
        for (&pair, shared) in tries.iter().zip(found) {
            if shared? {
                pairs.push(pair);
            }
        }
        Ok(pairs)
    }
}

/// Each face to lay, by part and face, with the surface it takes and which way it faces on it.
///
/// Two faces are a contact only on one surface, so all the faces that touch, directly or through
/// others, take one. So `sharing` has the pairs already on one surface that touch the others too
/// ([`Pairing::close`]), or a contact that needed no laying would be lost. It is the surface of one
/// that every other lies wholly within the tolerance of, or is on already, and that leaves no face
/// with a seam or a pole to lay: of those, the one that touches the most others, which then keep
/// the least distance from the face they touch, and of equals the first in the order of the parts.
/// So no face moves by more than the tolerance, and the order of the parts does not decide whether
/// there is such a surface.
fn lays(
    pairing: &mut Pairing<'_, '_>,
    sharing: &[(usize, usize)],
) -> Result<Vec<(usize, FaceId, Surface, bool)>> {
    let (w, now, ctx) = (pairing.w, pairing.now, pairing.w.ctx);
    let mut mates: HashMap<usize, Vec<usize>> = HashMap::default();
    for &(a, b) in sharing {
        mates.entry(a).or_default().push(b);
        mates.entry(b).or_default().push(a);
    }
    let mut seen = vec![false; w.faces.len()];
    let mut out = Vec::new();
    for &(first, _) in sharing {
        if seen[first] {
            continue;
        }
        seen[first] = true;
        // Every face that touches `first`, directly or through others, and whether it faces the
        // way `first` does: two that touch face each other.
        let mut group = vec![(first, true)];
        let mut k = 0;
        while k < group.len() {
            ctx.poll()?;
            let (f, same) = group[k];
            k += 1;
            for &g in &mates[&f] {
                if !seen[g] {
                    seen[g] = true;
                    group.push((g, !same));
                }
            }
        }
        group.sort_unstable_by_key(|&(f, _)| (std::cmp::Reverse(mates[&f].len()), f));
        let on = |f: usize, to: usize| {
            f == to || one_surface(&w.faces[f].dom.surface, &w.faces[to].dom.surface)
        };
        let mut seamed = false;
        let mut target = None;
        for &(to, same) in &group {
            ctx.poll()?;
            let off: Vec<(usize, usize)> = group
                .iter()
                .filter(|&&(f, _)| !on(f, to))
                .map(|&(f, _)| (f, to))
                .collect();
            // One known not to lie there rules the surface out before the rest are worked out.
            if off.iter().any(|ask| pairing.known.get(ask) == Some(&false)) {
                continue;
            }
            pairing.learn(off.clone())?;
            if !off.iter().all(|&(f, to)| pairing.lies(f, to)) {
                continue;
            }
            if off
                .iter()
                .all(|&(f, _)| now[w.faces[f].side].can_resurface(w.faces[f].id))
            {
                target = Some((to, same));
                break;
            }
            seamed = true;
        }
        let Some((to, facing)) = target else {
            return Err(Error::Unsupported(if seamed {
                "a face with a seam or a pole cannot be laid on its mate's surface".into()
            } else {
                "faces that touch one another within the contact tolerance do not all lie within \
                 it of the surface of one of them"
                    .into()
            }));
        };
        let taken = now[w.faces[to].side].face(w.faces[to].id);
        for &(f, same) in &group {
            if !on(f, to) {
                out.push((
                    w.faces[f].side,
                    w.faces[f].id,
                    taken.surface.clone(),
                    taken.reversed ^ (same != facing),
                ));
            }
        }
    }
    Ok(out)
}

/// Whether the outlines of faces `a` and `b` are one within `tolerance`: each edge of either lies
/// within it of the other's edges. A seam, which bounds nothing, is passed over.
fn one_outline(now: &[&Brep], a: &Face, b: &Face, tolerance: f64) -> bool {
    let along = |x: &Face, y: &Face| {
        let (b, other) = (now[x.side], now[y.side]);
        edges_of(b, x.id).into_iter().all(|e| {
            let edge = b.edge(e);
            let Some(curve) = &edge.curve else {
                return true;
            };
            let uses = b.edge_uses(e);
            if uses.iter().filter(|&&c| b.coedge_face(c) == x.id).count() > 1 {
                return true;
            }
            let (t0, t1) = edge.range;
            (0..=OUTLINE).all(|k| {
                let p = curve.eval(t0 + (t1 - t0) * k as f64 / OUTLINE as f64);
                outline_distance(other, y.id, p) <= tolerance + b.edge_tolerance(e)
            })
        })
    };
    along(a, b) && along(b, a)
}

/// A stretch of the outline of face `from` that cuts face `across` in two: it lies within
/// `tolerance` of `across`'s surface and inside `across`, and only its ends lie on `across`'s
/// outline. The stretch may turn at vertices of `from`, as where a corner of it lies on `across`.
fn crossing(now: &[&Brep], from: &Face, across: &Face, tolerance: f64) -> Option<Cut> {
    let (b, other) = (now[from.side], now[across.side]);
    let near = padded(&across.bbox, tolerance);
    for &lp in &b.face(from.id).loops {
        // The loop's stretches between the points where it meets `across`'s outline or turns a
        // corner, in order, with whether each lies inside `across`.
        let mut stretches: Vec<(Stretch, bool)> = Vec::new();
        for &c in &b.lp(lp).coedges {
            let (edge, forward) = (b.edge(b.coedge(c).edge), !b.coedge(c).reversed);
            let Some(curve) = &edge.curve else {
                continue;
            };
            let mut bounds = vec![edge.range.0];
            bounds.extend(meetings(
                other, across.id, curve, edge.range, &near, tolerance,
            ));
            bounds.push(edge.range.1);
            let mut pieces: Vec<(Stretch, bool)> = bounds
                .windows(2)
                .map(|r| {
                    let stretch = Stretch {
                        curve: curve.clone(),
                        range: (r[0], r[1]),
                        forward,
                    };
                    let inside = crosses(other, across, &stretch, &near, tolerance);
                    (stretch, inside)
                })
                .collect();
            if !forward {
                pieces.reverse();
            }
            stretches.extend(pieces);
        }
        let n = stretches.len();
        let on = |p: Point3| on_outline(other, across.id, p, tolerance).is_some();
        for i in 0..n {
            if !stretches[i].1 || !on(stretches[i].0.ends()[0]) {
                continue;
            }
            let mut chain = Vec::new();
            for k in 0..n {
                let (stretch, inside) = &stretches[(i + k) % n];
                if !inside {
                    break;
                }
                chain.push(stretch.clone());
                if on(stretch.ends()[1]) {
                    return Some(Cut {
                        side: across.side,
                        face: across.id,
                        stretches: chain,
                    });
                }
            }
        }
    }
    None
}

/// Whether `stretch` lies inside face `across` of `b`, away from its outline, and within
/// `tolerance` of its surface. `near` is `across`'s box padded by the tolerance.
fn crosses(b: &Brep, across: &Face, stretch: &Stretch, near: &Aabb, tolerance: f64) -> bool {
    let (t0, t1) = stretch.range;
    let mid = stretch.curve.eval(0.5 * (t0 + t1));
    if !(0..3).all(|k| near.min[k] <= mid[k] && mid[k] <= near.max[k]) {
        return false;
    }
    let surface = &across.dom.surface;
    let Some(q) = foot_within(surface, mid, tolerance) else {
        return false;
    };
    across.dom.inside_point(surface.eval(q.x, q.y), q).is_some()
        && outline_distance(b, across.id, mid) > NARROWEST * tolerance
        && curve_gap(&stretch.curve, stretch.range, surface) <= tolerance
}

/// The parameters inside `range` where `curve` meets the outline of face `f`, within `tolerance`,
/// in order: where it passes nearest one of its edges, and nearest one of its vertices. Points
/// within the tolerance of an end of the range, or of the one before, are left out. A stretch that
/// runs along an edge gives points of it or none, and lies on the outline either way.
fn meetings(
    b: &Brep,
    f: FaceId,
    curve: &Curve,
    range: (f64, f64),
    near: &Aabb,
    tolerance: f64,
) -> Vec<f64> {
    let (t0, t1) = range;
    let n = ALONG.max(PER_SPAN * spans_of(curve, range));
    let at = |k: usize| t0 + (t1 - t0) * k as f64 / n as f64;
    let points: Vec<Point3> = (0..=n).map(|k| curve.eval(at(k))).collect();
    let mut bounds = Aabb::EMPTY;
    points.iter().for_each(|&p| bounds.add(p));
    let sag = (1..=n).fold(0.0, |s: f64, k| s.max(points[k - 1].dist(points[k])));
    if !super::super::overlap(&padded(&bounds, sag), near) {
        return Vec::new();
    }
    let mut found = Vec::new();
    for e in edges_of(b, f) {
        let edge = b.edge(e);
        for v in [edge.start, edge.end] {
            let p = b.vertex(v).point;
            let t = curve.project(p, t0, t1);
            if curve.eval(t).dist(p) <= tolerance {
                found.push(t);
            }
        }
        let Some(other) = &edge.curve else { continue };
        let gaps: Vec<(f64, f64)> = points
            .iter()
            .map(|&p| csi::curve_distance(other, edge.range, p))
            .collect();
        for k in 0..=n {
            // From each sample nearer the edge than its neighbours.
            if (k > 0 && gaps[k - 1].0 < gaps[k].0) || (k < n && gaps[k + 1].0 < gaps[k].0) {
                continue;
            }
            if let Some((s, t)) =
                closest_approach(curve, range, other, edge.range, at(k), gaps[k].1)
                && curve.eval(s).dist(other.eval(t)) <= tolerance
            {
                found.push(s);
            }
        }
    }
    found.sort_unstable_by(f64::total_cmp);
    let ends = [points[0], points[n]];
    let mut last: Option<Point3> = None;
    found.retain(|&t| {
        let p = curve.eval(t);
        let apart = |q: Point3| q.dist(p) > tolerance;
        let keep = t0 < t && t < t1 && ends.into_iter().all(apart) && last.is_none_or(apart);
        if keep {
            last = Some(p);
        }
        keep
    });
    found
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

/// Cut face `cut.face` along `cut.stretches`, its outline's edges split where the ends of the
/// stretches lie on them. The new edges and their vertices carry the tolerances their distance
/// from the face's surface, and from the stretches' ends, need. Returns the new face.
fn apply(b: &mut Brep, cut: &Cut, tolerance: f64) -> Result<FaceId> {
    let mut points = vec![cut.stretches[0].ends()[0]];
    points.extend(cut.stretches.iter().map(|s| s.ends()[1]));
    let last = points.len() - 1;
    let on_loop = |b: &mut Brep, p: Point3| match on_outline(b, cut.face, p, tolerance) {
        Some(OnOutline::Vertex(v)) => Ok(v),
        Some(OnOutline::Edge(e, t)) => Ok(b.split_edge(e, t).0),
        None => Err(Error::Numerical(
            "a cut's end left the outline it was found on".into(),
        )),
    };
    let start = on_loop(b, points[0])?;
    let end = on_loop(b, points[last])?;
    if start == end {
        return Err(Error::Unsupported(
            "a cut along a mate's outline would start and end at one vertex".into(),
        ));
    }
    if b.face(cut.face).loops.len() > 1 {
        return Err(Error::Unsupported(
            "a face with holes cannot yet be cut along a mate's outline across it".into(),
        ));
    }
    let mut through = vec![start];
    through.extend(points[1..last].iter().map(|&p| b.add_vertex(p)));
    through.push(end);
    let surface = b.face(cut.face).surface.clone();
    // Each new coedge at an end of the chain starts at a vertex of the loop where a coedge of it
    // starts already: at that coedge's parameters, so that a periodic parameter keeps to the
    // face's own period. The others start where a walk along the chain from there brings them.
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
    let walk = |s: &Stretch, along: bool, from: Vec2| {
        let (t0, t1) = if along == s.forward {
            s.range
        } else {
            (s.range.1, s.range.0)
        };
        (1..=ALONG).fold(from, |uv, k| {
            let t = t0 + (t1 - t0) * k as f64 / ALONG as f64;
            surface.project_near(s.curve.eval(t), uv)
        })
    };
    let n = cut.stretches.len();
    let mut taken = vec![seed(b, start)];
    for s in &cut.stretches[..n - 1] {
        taken.push(walk(s, true, taken[taken.len() - 1]));
    }
    let mut kept = vec![seed(b, end)];
    for s in cut.stretches[1..].iter().rev() {
        kept.push(walk(s, false, kept[kept.len() - 1]));
    }
    kept.reverse();
    let links = cut
        .stretches
        .iter()
        .zip(kept.into_iter().zip(taken))
        .map(|(s, (kept, taken))| Link {
            curve: s.curve.clone(),
            range: s.range,
            forward: s.forward,
            kept: PCurve::Projected { seed: kept },
            taken: PCurve::Projected { seed: taken },
        })
        .collect();
    let (g, made) = b
        .split_face_along(cut.face, &through, links)
        .ok_or_else(|| Error::Numerical("a cut's ends are not on the face's loop".into()))?;
    for (k, &e) in made.iter().enumerate() {
        let need = edge_gap(b, e, &surface) * 1.25 + tol::LINEAR;
        widen_edge(b, e, need)?;
        let held = b.edge_tolerance(e);
        for i in [k, k + 1] {
            let v = through[i];
            let need = (b.vertex(v).point.dist(points[i]) * 1.25 + tol::LINEAR).max(held);
            widen_vertex(b, v, need)?;
        }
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

    /// The point of the finer grid nearest `p`, with its parameters and the surface's natural
    /// normal there.
    fn closest(&self, p: Point3) -> (Vec2, Point3, Vec3) {
        let (mut best, mut least) = (self.fine[0], f64::INFINITY);
        for &(uv, q, n) in &self.fine {
            let d = (q - p).norm2();
            if d < least {
                (best, least) = ((uv, q, n), d);
            }
        }
        best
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

/// The parameters on face `to` of the foot of `p`, a point of another face with outward normal
/// `normal`, where `p` lies within `tolerance` of `to`, inside it, facing it. A walk from `hint`,
/// the foot of a point nearby, finds it without a global search.
fn lies_on<T: Run, C: Cells>(
    to: &DomainOf<T, C>,
    p: Point3,
    normal: Vec3,
    hint: Vec2,
    tolerance: f64,
) -> Option<Vec2> {
    let (q, foot, _) = to.surface.project_onward_at(p, hint);
    if foot.dist(p) > tolerance {
        return None;
    }
    let q = to.inside_point(foot, q)?;
    (normal.dot(to.outward(q)) < 0.0).then_some(q)
}

/// Whether faces `from` and `to` share an area within `tolerance`, by a grid over `from`: four
/// neighbouring points of its cloud lie on `to` ([`lies_on`]). Every point is first ruled in or
/// out by `to`'s cloud ([`Cloud::nearest`]), and outside `near`, `to`'s box padded by the
/// tolerance; only points of four neighbours all ruled in are projected.
///
/// An area that no four neighbours lie in is left to [`strip`].
fn shares<T: Run, C: Cells>(
    from: &Cloud,
    to: &DomainOf<T, C>,
    to_cloud: &Cloud,
    near: &Aabb,
    tolerance: f64,
) -> bool {
    let reach = to_cloud.spacing + tolerance;
    let hints: Vec<Option<Vec2>> = from
        .grid
        .iter()
        .map(|g| {
            let &(_, p, _) = g.as_ref()?;
            holds(near, p)
                .then(|| to_cloud.nearest(p, reach, tolerance))
                .flatten()
        })
        .collect();
    // Each point's verdict, worked out once it is in a block of four all ruled in.
    let mut verdict: Vec<Option<bool>> = vec![None; hints.len()];
    let mut on = |k: usize| -> bool {
        *verdict[k].get_or_insert_with(|| match (from.grid[k], hints[k]) {
            (Some((_, p, normal)), Some(hint)) => lies_on(to, p, normal, hint, tolerance).is_some(),
            _ => false,
        })
    };
    (1..ACROSS).any(|i| {
        (1..ACROSS).any(|j| {
            let block = [
                (i - 1) * ACROSS + j - 1,
                (i - 1) * ACROSS + j,
                i * ACROSS + j - 1,
                i * ACROSS + j,
            ];
            block.iter().all(|&k| hints[k].is_some()) && block.iter().all(|&k| on(k))
        })
    })
}

/// Whether box `b` holds `p`.
fn holds(b: &Aabb, p: Point3) -> bool {
    (0..3).all(|k| b.min[k] <= p[k] && p[k] <= b.max[k])
}

/// A face with what its pairs read of it.
struct Side<'a, T: Run, C: Cells> {
    b: &'a Brep,
    id: FaceId,
    dom: &'a DomainOf<T, C>,
    cloud: &'a Cloud,
    /// The face's box, padded by the tolerance.
    near: &'a Aabb,
}

/// Whether a stretch of an edge of `x`, `curve` over `range`, may lie on `y` with the two faces
/// facing each other there: whether at some sample of the edge `y` passes as near as the samples'
/// spacing tells, and the faces' normals are opposed, give or take what the curvature their clouds
/// show turns them by from one sample to the next. The clouds rule most samples out without
/// projecting a point, and most pairs whose boxes meet, which are side by side or square to each
/// other, are ruled out here, before the outlines are compared.
fn may_lie<T: Run, C: Cells>(
    curve: &Curve,
    range: (f64, f64),
    x: &Side<T, C>,
    y: &Side<T, C>,
    tolerance: f64,
) -> bool {
    let (t0, t1) = range;
    let sample = |n: usize| {
        let points: Vec<Point3> = (0..=n)
            .map(|k| curve.eval(t0 + (t1 - t0) * k as f64 / n as f64))
            .collect();
        let step = (1..=n).fold(0.0, |s: f64, k| s.max(points[k - 1].dist(points[k])));
        (points, step)
    };
    let (mut points, mut step) = sample(ALONG);
    // Close enough together that the faces turn by no more than a fifth of a radian between them.
    let bend = x.cloud.bend + y.cloud.bend;
    let times = (bend * step / 0.2).ceil();
    if times > 1.0 {
        (points, step) = sample(ALONG * times.min(16.0) as usize);
    }
    let near = padded(y.near, step);
    // Whether normals `l` of `x` and `m` of `y`, each read within `turn` radians of where the
    // faces may touch, are opposed there. The faces of a contact are within a fifth of a radian
    // of parallel over any width told from an edge: twice the tolerance over [`NARROWEST`] of
    // them.
    let same = x.dom.reversed == y.dom.reversed;
    let opposed = |l: Vec3, m: Vec3, turn: f64| {
        let cos = if same { l.dot(m) } else { -l.dot(m) };
        cos <= -(0.2 + turn).min(std::f64::consts::PI).cos()
    };
    let turn = bend * step;
    let apart = x.cloud.bend * x.cloud.spacing + y.cloud.bend * y.cloud.spacing;
    points.iter().any(|&p| {
        if !holds(&near, p) {
            return false;
        }
        let (at, q, m) = y.cloud.closest(p);
        let d = q.dist(p);
        if d > y.cloud.spacing + step + tolerance
            || m.dot(p - q).abs() > tolerance + step + y.cloud.bend * d * d
        {
            return false;
        }
        let (from, _, l) = x.cloud.closest(p);
        if !opposed(l, m, turn + apart) {
            return false;
        }
        // The normals at the point's own feet, not at the clouds' points.
        let normal = |s: &Surface, hint: Vec2| {
            let (uv, foot, _) = s.project_onward_at(p, hint);
            (foot.dist(p), s.normal(uv.x, uv.y))
        };
        let (off, m) = normal(&y.dom.surface, at);
        off <= tolerance + step && opposed(normal(&x.dom.surface, from).1, m, turn)
    })
}

/// Whether faces `x` and `y` share an area within `tolerance` beside a stretch of `x`'s outline.
///
/// An area two faces share is bounded by stretches of their outlines, between the points where
/// the two meet, each lying in the other face or along its outline. So each edge of `x` is cut
/// where it meets `y`'s outline ([`meetings`]), and where the middle of a stretch lies on `y`,
/// four points of `x` just inside that middle are tried on `y`: the area is found by where it
/// is, however narrow, and no spacing of samples passes over it. The four spread over half the
/// way to `y`'s outline, or less where `x` is narrower. An area narrower than [`NARROWEST`]
/// tolerances is not told from two faces that meet along an edge, and is none.
fn strip<T: Run, C: Cells>(x: &Side<T, C>, y: &Side<T, C>, tolerance: f64) -> bool {
    let least = NARROWEST * tolerance;
    edges_of(x.b, x.id).into_iter().any(|e| {
        let edge = x.b.edge(e);
        let Some(curve) = &edge.curve else {
            return false;
        };
        if !may_lie(curve, edge.range, x, y, tolerance) {
            return false;
        }
        let mut bounds = vec![edge.range.0];
        bounds.extend(meetings(y.b, y.id, curve, edge.range, y.near, tolerance));
        bounds.push(edge.range.1);
        bounds.windows(2).any(|r| {
            let mid = 0.5 * (r[0] + r[1]);
            let (p, along) = curve.d1(mid);
            if !holds(y.near, p) {
                return false;
            }
            let Some(q) = foot_within(&y.dom.surface, p, tolerance) else {
                return false;
            };
            let uv = x.dom.shift_into(x.dom.surface.project(p));
            let normal = x.dom.outward(uv);
            if normal.dot(y.dom.outward(q)) >= 0.0 {
                return false;
            }
            let (Some(along), Some(across)) = (along.unit(), normal.cross(along).unit()) else {
                return false;
            };
            let clear = outline_distance(y.b, y.id, p);
            let size = x.near.diagonal();
            let mut step = if clear <= tolerance {
                // Along `y`'s outline: how wide the two run on together is for `x` to say.
                0.25 * size
            } else if clear <= least
                || y.dom
                    .inside_point(y.dom.surface.eval(q.x, q.y), q)
                    .is_none()
            {
                return false;
            } else {
                (0.5 * clear).min(0.25 * size)
            };
            // The widest four points that lie inside `x`, to either side of the edge.
            while step >= 0.25 * least {
                for across in [across, -across] {
                    let four =
                        [(-0.25, 0.5), (0.25, 0.5), (-0.25, 1.0), (0.25, 1.0)].map(|(a, b)| {
                            let to = (along * a + across * b) * step;
                            uv + uv_rate(&x.dom.surface, uv, to)
                        });
                    if four.iter().all(|&s| x.dom.winding(s) != 0) {
                        return four.iter().all(|&s| {
                            let p = x.dom.surface.eval(s.x, s.y);
                            lies_on(y.dom, p, x.dom.outward(s), q, tolerance).is_some()
                        });
                    }
                }
                step *= 0.5;
            }
            false
        })
    })
}

/// Whether face `f`, whose domain is `dom`, lies wholly within `tolerance` of `surface`: its edges,
/// and every point inside it by a bound over the whole face ([`shown_within`]). A grid of samples
/// tells most faces that do not from those that may.
fn lies_within<T: Run, C: Cells>(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    dom: &DomainOf<T, C>,
    surface: &Surface,
    tolerance: f64,
) -> Result<bool> {
    ctx.poll()?;
    let (lo, hi) = (dom.lo, dom.hi);
    for i in 0..ACROSS {
        let u = lo.x + (hi.x - lo.x) * (i as f64 + 0.5) / ACROSS as f64;
        for j in 0..ACROSS {
            let v = lo.y + (hi.y - lo.y) * (j as f64 + 0.5) / ACROSS as f64;
            if dom.winding(Vec2::new(u, v)) != 0
                && foot_within(surface, dom.surface.eval(u, v), tolerance).is_none()
            {
                return Ok(false);
            }
        }
    }
    Ok(edges_within(b, f, surface, tolerance) && shown_within(ctx, dom, surface, tolerance)?)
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

/// The farthest edge `e` lies from `surface`: of its ends, and along its curve ([`curve_gap`]).
fn edge_gap(b: &Brep, e: EdgeId, surface: &Surface) -> f64 {
    let edge = b.edge(e);
    let ends = [edge.start, edge.end]
        .map(|v| gap(surface, b.vertex(v).point).1)
        .into_iter()
        .fold(0.0, f64::max);
    match &edge.curve {
        Some(curve) => curve_gap(curve, edge.range, surface).max(ends),
        None => ends,
    }
}

/// The parameters of `p`'s foot on `surface`, and its distance from it.
fn gap(surface: &Surface, p: Point3) -> (Vec2, f64) {
    let q = surface.project(p);
    (q, surface.eval(q.x, q.y).dist(p))
}

/// How many knot spans of `curve` lie in `range`, at least one: a spline bends independently on
/// each, so each is sampled.
fn spans_of(curve: &Curve, (t0, t1): (f64, f64)) -> usize {
    match curve {
        Curve::BSpline(c) => spans_within(c.knots(), t0, t1),
        Curve::Nurbs(c) => spans_within(c.knots(), t0, t1),
        _ => 1,
    }
}

/// The farthest `curve` over `range` lies from `surface`: of at least [`ALONG`] samples and
/// [`PER_SPAN`] on each knot span of a spline, the largest of their local maxima refined to
/// their peaks.
fn curve_gap(curve: &Curve, range: (f64, f64), surface: &Surface) -> f64 {
    let (t0, t1) = range;
    let global = |p: Point3| gap(surface, p);
    let spans = spans_of(curve, range);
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
    let mut widest = feet.iter().map(|f| f.1).fold(0.0, f64::max);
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
pub(super) fn foot_from(surface: &Surface, p: Point3, from: Vec2) -> Option<(Vec2, f64)> {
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
