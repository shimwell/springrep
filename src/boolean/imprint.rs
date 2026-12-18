//! Contacts between parts. Split in one pool, as for a boolean, but keep both copies of a
//! contact and sew each part to its own plan, without merging neighbours on one surface.

mod partial;
mod rim;
mod seam;

use super::{
    Work, classify,
    domain::{Domain, Where},
    padded, same_domain,
    sew::{self, OutFace, SolidPlan},
    ssi, twins,
};
use crate::{
    Error, Result, check,
    ctx::{Ctx, Stage},
    geom::{Curve, Surface},
    hash::{HashMap, HashSet},
    math::Vec2,
    measure,
    mesh::bvh::Bvh,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// What the caller knows of how the parts meet.
///
/// [`Glue::Partial`] and [`Glue::Full`] are promises that save the test for shared material. A
/// promise that turns out false costs contacts that are not found, never a part that fails
/// [`check`](crate::check::check).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Glue {
    /// Nothing. Test for shared material and refuse any pair that shares some.
    Off,
    /// The parts share no material. Faces of different parts may lie on each other over a
    /// part of each. The contacts are those of [`Glue::Off`].
    Partial,
    /// The parts share no material, and faces that lie on each other do so whole. Only pairs
    /// of faces that are one point set are contacts, and no face is cut. An edge of a contact
    /// is still split where its mate's outline has a vertex, so that both use the same edges.
    Full,
}

/// Two faces of different parts covering the same region, facing opposite ways.
///
/// `a` is in the earlier part and keeps its input face's surface. `b` lies on that same surface,
/// with `a`'s loops turned over, so a caller can mesh `a` and use its triangles, turned over, for
/// `b`.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Contact {
    /// Part index and face in that part of [`Imprinted::parts`]: the earlier of the two parts.
    pub a: (usize, FaceId),
    /// The later part and its face.
    pub b: (usize, FaceId),
    /// Corresponding edges in the order they first occur in `a`'s loops, holes included. A seam
    /// occurs once. The two edges have the same curve, range and end points, and the faces run
    /// along them opposite ways.
    pub edges: Vec<(EdgeId, EdgeId)>,
}

/// An assembly with a face of each part at each contact.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Imprinted {
    /// One arena per input, in input order.
    pub parts: Vec<Brep>,
    /// `sources[i][j]` is the input face that face `j` of `parts[i]` is, or is a piece of.
    pub sources: Vec<Vec<FaceId>>,
    /// Each contact once, ordered by the part of `b`, then by its face in that part.
    pub contacts: Vec<Contact>,
}

/// Cut the faces of `parts` where they lie on each other, keeping each part a solid of
/// its own. A piece keeps the names of its input face. The boundary of a contact is split at
/// the same vertices in every part that uses it, including where three or more parts meet.
///
/// Only contacts of positive area are imprinted. A meeting at a point or along a curve alone
/// cuts nothing. Full cylindrical, conical, spherical and toroidal bands about one axis
/// take a common meridian. Seams held at different angles and a ball meeting an open
/// socket with a different polar axis can give [`Error::Unsupported`].
///
/// Coincidence on swept and spline surfaces is tested by sampling. A detected disagreement
/// within a common outline or a partial overlap the splitter cannot place is refused.
///
/// With [`Glue::Off`], shared material is [`Error::InvalidInput`] naming the two part indices.
/// [`Glue::Partial`] gives the same result without looking for shared material, and
/// [`Glue::Full`] keeps only the contacts where neither face is cut.
pub fn imprint(parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    twins::imprint(&Ctx::NONE, parts, glue)
}

pub(super) fn imprint_in(ctx: &Ctx, parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    ctx.poll()?;
    let active = candidates(ctx, parts, glue == Glue::Off)?;
    let out = imprint_parts(ctx, parts, &active, glue)?;
    for (i, b) in out.parts.iter().enumerate() {
        ctx.poll()?;
        let issues = check::check(b);
        if !issues.is_empty() {
            return Err(Error::InvalidResult(
                issues
                    .into_iter()
                    .map(|issue| format!("part {i}: {issue}"))
                    .collect(),
            ));
        }
    }
    Ok(out)
}

fn imprint_parts(ctx: &Ctx, parts: &[&Brep], active: &[usize], glue: Glue) -> Result<Imprinted> {
    let unchanged = || Imprinted {
        parts: parts.iter().copied().cloned().collect(),
        sources: parts.iter().map(|b| b.face_ids().collect()).collect(),
        contacts: Vec::new(),
    };
    if active.is_empty() {
        return Ok(unchanged());
    }
    let mut w = Work::for_parts(parts, active);
    w.ctx = ctx;
    let (closed, mut pairs): (Vec<_>, Vec<_>) = w
        .opposed_faces()?
        .into_iter()
        .partition(|&(a, b)| w.closed(a) && w.closed(b));
    if glue == Glue::Full {
        pairs.retain(|&(a, b)| w.may_coincide(a, b));
    }
    if pairs.is_empty() && closed.is_empty() {
        return Ok(unchanged());
    }
    let moved = w.align_seams(&pairs)?;
    if !moved.is_empty() {
        let aligned: Vec<_> = parts
            .iter()
            .enumerate()
            .map(|(i, &part)| moved.get(&i).unwrap_or(part))
            .collect();
        w = Work::for_parts(&aligned, active);
        w.ctx = ctx;
    }
    // Every crossing goes into the pool before any edge is split.
    for &(fa, fb) in &pairs {
        ctx.poll()?;
        let found = w.edge_crossings(&w.face_bases(fa), &w.face_bases(fb));
        w.place_edge_crossings(found);
    }
    w.split_curves();
    w.dedup();
    let rims = w.contact_rims(&pairs, glue)?;
    if rims.is_empty() && closed.is_empty() {
        return Ok(unchanged());
    }
    w.sew_parts(rims, closed, glue == Glue::Off)
}

/// Parts whose boxes meet, or are apart by at most the modelling tolerance, have faces to
/// try. With `test`, a pair whose boxes overlap in their interiors, the only pairs that can
/// share material, is refused if it does.
fn candidates(ctx: &Ctx, parts: &[&Brep], test: bool) -> Result<Vec<usize>> {
    let boxes = Bvh::of_boxes(parts.iter().map(|p| measure::loose_bbox(p)).collect());
    let inner = ctx.clone_without_progress();
    let mut active = vec![false; parts.len()];
    let mut near = Vec::new();
    for (i, a) in ctx.counting(Stage::Intersecting, boxes.boxes().iter().enumerate()) {
        ctx.poll()?;
        if a.is_empty() {
            continue;
        }
        boxes.query(&padded(a, tol::LINEAR), &mut near);
        near.sort_unstable();
        for &j in near.iter().filter(|&&j| j > i) {
            ctx.poll()?;
            let b = &boxes.boxes()[j];
            if test
                && (0..3).all(|k| a.min[k] < b.max[k] && b.min[k] < a.max[k])
                && twins::intersection_in(&inner, parts[i], parts[j])?
                    .solid_ids()
                    .next()
                    .is_some()
            {
                return Err(Error::InvalidInput(format!(
                    "parts {i} and {j} share material"
                )));
            }
            active[i] = true;
            active[j] = true;
        }
    }
    Ok((0..parts.len()).filter(|&i| active[i]).collect())
}

/// From each input face and directed edge piece bounding a contact to the face
/// across the contact. A seam can bound contact on both sides.
type Rims = HashMap<(usize, usize, bool), usize>;
type Boundary = Vec<(usize, bool)>;

/// Compare the normals at one point in space. A spline can end at its face's
/// boundary, so try from the smaller patch too.
fn opposed(a: &Domain, b: &Domain) -> Result<bool> {
    if matches!(
        (&a.surface, &b.surface),
        (Surface::Plane(_), Surface::Plane(_))
    ) {
        return Ok(same_domain(&a.surface, &b.surface)
            && a.outward(Vec2::ZERO).dot(b.outward(Vec2::ZERO)) < 0.0);
    }
    if ssi::same_rulings(&a.surface, &b.surface) {
        // The normal does not vary along a ruling. Equal parameters give points
        // on the same ruling even where one patch ends short of the other.
        if let Some(uv) = a.interior_point() {
            return Ok(a.outward(uv).dot(b.outward(uv)) < 0.0);
        }
    }
    if !ssi::same_domain_faces(a, b) {
        if partial::possible(a, b) {
            return Err(Error::Unsupported(
                "a common patch extends over only part of both surface windows".into(),
            ));
        }
        return Ok(false);
    }
    for (from, to) in [(a, b), (b, a)] {
        if let Some(uv) = from.interior_point()
            && let Some(q) = to
                .surface
                .point_within(from.surface.eval(uv.x, uv.y), tol::LINEAR)
        {
            return Ok(from.outward(uv).dot(to.outward(q)) < 0.0);
        }
    }
    Err(Error::Unsupported(
        "no common point for the normals of coincident faces".into(),
    ))
}

impl Work<'_> {
    /// A sphere or torus that is a shell by itself has no neighbour to meet at its seams
    /// or poles. The second can simply take the first's, even with different polar axes.
    fn closed(&self, fi: usize) -> bool {
        let f = &self.faces[fi];
        let b = self.breps[f.side];
        matches!(f.dom.surface, Surface::Sphere(_) | Surface::Torus(_))
            && b.face(f.id)
                .shell
                .is_some_and(|s| b.shell(s).faces.len() == 1)
    }

    /// Faces of different parts on one surface, facing opposite ways.
    fn opposed_faces(&self) -> Result<Vec<(usize, usize)>> {
        let boxes = Bvh::of_boxes(self.faces.iter().map(|f| f.bbox).collect());
        let mut near = Vec::new();
        let mut pairs = Vec::new();
        for (fa, a) in self.faces.iter().enumerate() {
            self.ctx.poll()?;
            boxes.query(&a.bbox, &mut near);
            for &fb in &near {
                let b = &self.faces[fb];
                if a.side >= b.side {
                    continue;
                }
                if opposed(&a.dom, &b.dom)? && !rim::edge_only(&a.dom, &b.dom) {
                    pairs.push((fa, fb));
                }
            }
        }
        pairs.sort_unstable();
        Ok(pairs)
    }

    /// Two faces that are one point set each have every vertex on the other's outline. A
    /// vertex of either inside or outside the other face rules out a whole contact before any
    /// edge is split for it. A seam need not lie on the other face's yet, and a pole bounds
    /// no area, as in the pairing.
    fn may_coincide(&self, fa: usize, fb: usize) -> bool {
        let (a, b) = (&self.faces[fa].dom, &self.faces[fb].dom);
        let on = |from: &Domain, to: &Domain| {
            from.trims()
                .filter(|t| t.curve.is_some())
                .all(|t| to.on_boundary(t.point(t.t0)))
        };
        on(a, b) && on(b, a)
    }

    /// A stretch inside the other face cuts it. On both outlines it bounds common area only
    /// where the faces traverse it opposite ways: then both interiors lie on the same side.
    ///
    /// Under [`Glue::Full`] a pair is a contact only if each outline is the other's reversed,
    /// and nothing is cut. Under a promise of no shared material, a stretch with a second mate
    /// keeps its first: the region it bounds is a contact with the first or with none.
    fn contact_rims(&mut self, pairs: &[(usize, usize)], glue: Glue) -> Result<Rims> {
        let mut rims = Rims::default();
        for &(fa, fb) in pairs {
            self.ctx.poll()?;
            let [a, b] = [fa, fb].map(|f| {
                self.boundary_trims(f)
                    .into_iter()
                    .flatten()
                    .filter(|t| t.curve.is_some())
                    .map(|t| (t.piece, t.forward))
                    .collect::<HashSet<_>>()
            });
            if glue == Glue::Full
                && (a.len() != b.len() || a.iter().any(|&(pi, f)| !b.contains(&(pi, !f))))
            {
                continue;
            }
            for (f, from, g, other) in [(fa, &a, fb, &b), (fb, &b, fa, &a)] {
                for &(pi, forward) in from {
                    if !other.contains(&(pi, !forward)) {
                        if other.contains(&(pi, forward)) || !self.piece_inside(pi, g) {
                            continue;
                        }
                        self.cut_faces[pi].push(g);
                    }
                    for (here, dir, there) in [(f, forward, g), (g, !forward, f)] {
                        let old = *rims.entry((here, pi, dir)).or_insert(there);
                        if old != there && glue == Glue::Off {
                            return Err(Error::Numerical(
                                "a contact has more than one mate".into(),
                            ));
                        }
                    }
                }
            }
        }
        Ok(rims)
    }

    /// Keep the ends of each input edge's runs along a contact, and the junctions of those
    /// runs. A third part touching the middle of a run at a point alone must not split it.
    fn keep_rims(&mut self, rims: &mut Rims) -> Vec<bool> {
        let mut rebuild = vec![false; self.breps.len()];
        let mut shared = vec![false; self.pieces.len()];
        let mut degree = vec![0; self.pool.len()];
        for &(fi, pi, _) in rims.keys() {
            rebuild[self.faces[fi].side] = true;
            if !shared[pi] {
                shared[pi] = true;
                let p = &self.pieces[pi];
                degree[p.v0] += 1;
                degree[p.v1] += 1;
            }
        }
        let mut keep: Vec<bool> = degree.into_iter().map(|d| d > 2).collect();
        for (i, bases) in self.edge_base.iter().enumerate() {
            for &bi in bases {
                for run in self.base_pieces[bi].split(|&pi| !shared[self.canon[pi]]) {
                    if !run.is_empty() {
                        rebuild[i] = true;
                        keep[self.pieces[run[0]].v0] = true;
                        keep[self.pieces[run[run.len() - 1]].v1] = true;
                    }
                }
            }
        }
        // Join through the other splits on the original curve. All copies of a contact
        // take the joined canonical piece, even the ones running the other way.
        let mut joined: Vec<_> = (0..self.pieces.len()).collect();
        for pieces in &mut self.base_pieces {
            let mut last: Option<usize> = None;
            pieces.retain(|&pi| {
                let p = &self.pieces[pi];
                if let Some(prev) = last
                    && !keep[p.v0]
                {
                    let (end, t) = (p.v1, p.range.1);
                    self.pieces[prev].v1 = end;
                    self.pieces[prev].range.1 = t;
                    joined[pi] = prev;
                    return false;
                }
                last = Some(pi);
                true
            });
        }
        for (pi, ci) in self.canon.iter_mut().enumerate() {
            *ci = joined[if shared[*ci] { *ci } else { pi }];
        }
        rims.retain(|&(_, pi, _), _| joined[pi] == pi);
        rebuild
    }

    /// With `strict` a region whose outline does not pair is an error. Without it, as under a
    /// promise that can be false, the region is no contact.
    fn sew_parts(
        &mut self,
        mut rims: Rims,
        closed: Vec<(usize, usize)>,
        strict: bool,
    ) -> Result<Imprinted> {
        let mut rebuild = self.keep_rims(&mut rims);
        for &(fa, fb) in &closed {
            rebuild[self.faces[fa].side] = true;
            rebuild[self.faces[fb].side] = true;
        }
        let (mut regions, poles, intact) = self.split_faces()?;
        let mut pieces = self.piece_geoms();
        pieces.extend(poles);
        let mut parts = Vec::new();
        let mut sources = Vec::new();
        let mut patches = Patches {
            closed: closed
                .into_iter()
                .flat_map(|(a, b)| [(a, b), (b, a)])
                .collect(),
            rims,
            strict,
            ..Patches::default()
        };
        let mut placed = Vec::new();
        for (i, &b) in self
            .ctx
            .counting(Stage::Sewing, self.breps.iter().enumerate())
        {
            self.ctx.poll()?;
            if !rebuild[i] {
                parts.push(b.clone());
                sources.push(b.face_ids().collect());
                continue;
            }
            let mut plan: Vec<SolidPlan> = Vec::new();
            let mut from = Vec::new();
            for s in b.solid_ids() {
                let mut sheets = Vec::new();
                for &sh in &b.solid(s).shells {
                    let mut sheet = Vec::new();
                    for &f in &b.shell(sh).faces {
                        let fi = self.face_of[i][f.index()];
                        let face = b.face(f);
                        for loops in std::mem::take(&mut regions[fi]) {
                            let out = OutFace {
                                surface: face.surface.clone(),
                                reversed: face.reversed,
                                names: face.names.clone(),
                                loops,
                                memo: intact[fi].then(|| b.shared_memo(f)),
                                side: Some(i),
                            };
                            sheet.push(patches.add(self, fi, out)?);
                            from.push(f);
                        }
                    }
                    sheets.push(sheet);
                }
                plan.push((sheets, b.solid(s).outer));
            }
            let (mut part, _) =
                sew::build(&patches.faces, &plan, &self.pool, &self.vtol, &pieces, true);
            part.pair_radial();
            placed.extend(part.face_ids().map(|f| (i, f)));
            parts.push(part);
            sources.push(from);
        }
        let contacts = patches.contacts(&parts, &placed)?;
        Ok(Imprinted {
            parts,
            sources,
            contacts,
        })
    }
}

/// Face pieces in the order they are sewn, paired by their canonical boundaries.
#[derive(Default)]
struct Patches {
    faces: Vec<OutFace>,
    rims: Rims,
    waiting: HashMap<(usize, Boundary), usize>,
    closed: HashMap<usize, usize>,
    paired: Vec<(usize, usize)>,
    /// Whether an outline that does not pair is an error rather than no contact.
    strict: bool,
}

impl Patches {
    /// `msg` as an error where a region must pair, and otherwise no mate.
    fn unpaired(&self, msg: &str) -> Result<Option<usize>> {
        if self.strict {
            Err(Error::Numerical(msg.into()))
        } else {
            Ok(None)
        }
    }

    /// Look up the reversed boundary on the same pair of input faces. A cap and
    /// the curved face it closes can have the same edges. Poles bound no area.
    fn mate(&mut self, fi: usize, face: &OutFace) -> Result<Option<usize>> {
        let mut key = Vec::new();
        let other = if let Some(fb) = self.closed.remove(&fi) {
            fb
        } else {
            let mut mate = None;
            for t in face.loops.iter().flatten().filter(|t| t.curve.is_some()) {
                let Some(fb) = self.rims.remove(&(fi, t.piece, t.forward)) else {
                    if mate.is_none() {
                        return Ok(None);
                    }
                    return self.unpaired("incomplete contact boundary");
                };
                if mate.replace(fb).is_some_and(|prev| prev != fb) {
                    return self.unpaired("inconsistent contact boundary");
                }
                // Read the boundary in the earlier face's direction.
                key.push((t.piece, if fi < fb { t.forward } else { !t.forward }));
            }
            key.sort_unstable();
            let Some(fb) = mate else { return Ok(None) };
            fb
        };
        if fi < other {
            self.waiting.insert((other, key), self.faces.len());
            Ok(None)
        } else if let Some(first) = self.waiting.remove(&(fi, key)) {
            Ok(Some(first))
        } else {
            self.unpaired("a contact boundary has no matching face")
        }
    }

    fn add(&mut self, work: &Work<'_>, fi: usize, mut face: OutFace) -> Result<usize> {
        let id = self.faces.len();
        if let Some(first) = self.mate(fi, &face)? {
            let a = &self.faces[first];
            work.check_patch(a, &face)?;
            work.check_patch(&face, a)?;
            face.surface = a.surface.clone();
            face.reversed = a.reversed;
            face.loops.clone_from(&a.loops);
            face.flip();
            self.paired.push((first, id));
        }
        self.faces.push(face);
        Ok(id)
    }

    fn contacts(self, parts: &[Brep], placed: &[(usize, FaceId)]) -> Result<Vec<Contact>> {
        if self.strict
            && (!self.rims.is_empty() || !self.closed.is_empty() || !self.waiting.is_empty())
        {
            return Err(Error::Numerical(
                "a contact boundary has no matching face".into(),
            ));
        }
        let mut contacts = Vec::new();
        for (first, second) in self.paired {
            let (a, b) = (placed[first], placed[second]);
            let (x, y) = (&parts[a.0], &parts[b.0]);
            let mut edges = Vec::new();
            let mut seen = HashSet::default();
            for (&l, &r) in x.face(a.1).loops.iter().zip(&y.face(b.1).loops) {
                for (&c, &d) in x.lp(l).coedges.iter().zip(y.lp(r).coedges.iter().rev()) {
                    if seen.insert(x.coedge(c).edge) {
                        edges.push((x.coedge(c).edge, y.coedge(d).edge));
                    }
                }
            }
            contacts.push(Contact { a, b, edges });
        }
        Ok(contacts)
    }
}

/// Sample the inside of each span and its interior knots. At a knot a rational
/// patch can depart much further from its mate than anywhere sampled between knots.
fn samples(lo: f64, hi: f64, knots: Vec<f64>, degree: usize) -> Vec<f64> {
    let mut out = Vec::new();
    let mut start = lo;
    for end in knots.into_iter().chain([hi]) {
        if start > lo {
            out.push(start);
        }
        for i in 1..=degree + 1 {
            out.push(start + (end - start) * i as f64 / (degree + 2) as f64);
        }
        start = end;
    }
    out
}

impl Work<'_> {
    /// Check both parameterisations before giving a patch its mate's surface.
    /// A short span of a swept profile can hide a recess or a protrusion between
    /// the samples that first put the faces on one surface.
    fn check_patch(&self, a: &OutFace, b: &OutFace) -> Result<()> {
        if a.surface == b.surface {
            return Ok(());
        }
        let degree = |c: &Curve| match c {
            Curve::Nurbs(n) => n.degree(),
            Curve::BSpline(s) => s.degree(),
            _ => 2,
        };
        let (du, dv) = match &a.surface {
            Surface::Nurbs(s) => s.degrees(),
            Surface::Extrusion(s) => (degree(&s.curve), 1),
            Surface::Revolution(s) => (2, degree(&s.curve)),
            Surface::Ruled(s) => (degree(&s.a).max(degree(&s.b)), 1),
            _ => return Ok(()),
        };
        let dom = Domain::new(a.surface.clone(), a.reversed, a.loops.clone());
        let (lo, hi) = (dom.lo, dom.hi);
        let us = samples(lo.x, hi.x, a.surface.u_breakpoints(lo.x, hi.x), du);
        let vs = samples(lo.y, hi.y, a.surface.v_breakpoints(lo.y, hi.y), dv);
        for u in us {
            self.ctx.poll()?;
            for &v in &vs {
                let p = a.surface.eval(u, v);
                if b.surface.point_within(p, tol::LINEAR).is_some()
                    || dom.winding(Vec2::new(u, v)) == 0
                {
                    continue;
                }
                // A boundary point strictly inside the other part proves shared
                // material even when the regularized intersection missed it.
                let i = a.side.expect("input part");
                let j = b.side.expect("input part");
                let faces: Vec<_> = self
                    .faces
                    .iter()
                    .filter(|f| f.side == j)
                    .map(|f| (&f.dom, f.bbox))
                    .collect();
                if faces.iter().all(|(d, _)| d.locate(p) == Where::Outside)
                    && classify::contains(&faces, p) == Some(true)
                {
                    return Err(Error::InvalidInput(format!(
                        "parts {} and {} share material",
                        i.min(j),
                        i.max(j)
                    )));
                }
                return Err(Error::Unsupported(
                    "contact faces disagree inside their common boundary".into(),
                ));
            }
        }
        Ok(())
    }
}
