//! Contacts between parts. Split in one pool, as for a boolean, but keep both copies of a
//! contact and sew each part to its own plan, without merging neighbours on one surface.

mod bound;
mod coincide;
mod lay;
mod partial;
mod rim;
mod seam;

pub(super) use coincide::gap as spline_gap;

use super::{
    Face, Work, classify, csi,
    domain::{Cells, Domain, DomainOf, Frozen, Run, Where},
    padded, same_domain,
    sew::{self, OutFace, SolidPlan},
    ssi, twins,
};
use crate::{
    Error, Result, check,
    ctx::{Ctx, Stage},
    geom::{Curve, Surface},
    hash::{HashMap, HashSet},
    math::{Point3, Vec2},
    measure,
    mesh::bvh::Bvh,
    threads, tol,
    topo::{Brep, EdgeId, FaceId},
};

/// What the caller knows of how the parts meet.
///
/// [`Glue::Partial`] and [`Glue::Full`] are promises that save the test for shared material. A
/// false promise is not detected, but the outlines of a contact are checked as under
/// [`Glue::Off`]: faces of parts that share material lying on the same stretch of another
/// part's outline give [`Error::Numerical`].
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
/// Coincidence on swept and spline surfaces is proven before a contact is made: two sweeps about
/// one axis or along one direction by their profiles, two forms of one spline, sweep or ruled
/// surface by their control points, and such a face against a plane, a cylinder, a cone, a sphere
/// or a torus by bounds over its patches. Any other pair, such as two spline surfaces of
/// different definitions, and a contact that cannot be proven within a fixed amount of work, are
/// refused with [`Error::Unsupported`]; samples are used only to refuse. Faces that lie on each other
/// wherever either covers the other meet over what they share, though neither lies wholly on the
/// other's surface, as patches cut from one spline surface with staggered windows. A detected
/// disagreement within a common outline, or faces that lie on each other over part of what they
/// share and apart elsewhere, are refused.
///
/// With [`Glue::Off`], shared material is [`Error::InvalidInput`] naming the two part indices.
/// [`Glue::Partial`] gives the same result without looking for shared material, and
/// [`Glue::Full`] keeps only the contacts where neither face is cut.
pub fn imprint(parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    twins::imprint(&Ctx::NONE, parts, glue)
}

/// [`imprint`] of parts modelled separately, whose faces meant to touch may lie up to `tolerance`
/// apart, each carrying its own fit of the shape they share.
///
/// Where two faces of different parts face each other over an area they share, and one lies wholly
/// within `tolerance` of the other's surface, that face is first laid on the other's surface. Its
/// edges stay where they are and carry their distance from that surface as a local tolerance, as
/// an imported edge's does ([`Brep::edge_tolerance`]), and the parts are then imprinted as by
/// [`imprint`]: the face laid on its mate's surface takes it at the contact, as any contact's
/// second face does. Faces that touch through one another, as a slab's and those of two blocks
/// under it, are all laid on the surface of one of them that every other lies within the tolerance
/// of, so that no face moves further than that and no contact is lost.
///
/// Where neither face of such a pair lies wholly within the tolerance of the other's surface, as
/// where one part's face spans two faces of the other, or two faces' ends are staggered, the face
/// its mate's outline crosses, within the tolerance of its surface, is first cut along that
/// outline, and the pieces paired again. [`Imprinted::sources`] gives each piece's input face.
/// Under [`Glue::Full`] no face is cut: only faces whose outlines are one within the tolerance are
/// laid.
///
/// A `tolerance` at or below [`tol::LINEAR`] is [`imprint`]. A contact tolerance allows overlaps
/// up to it, which the test for shared material would find, so [`Glue::Off`] is refused with
/// [`Error::InvalidInput`]. Faces that lie within the tolerance over part of what they share where
/// neither's outline cuts the other in two, faces that touch through one another where no surface
/// of theirs is within the tolerance of all, a face with a seam or a pole where it is one that must
/// be laid, and a face with holes to cut give [`Error::Unsupported`].
pub fn imprint_within(parts: &[&Brep], glue: Glue, tolerance: f64) -> Result<Imprinted> {
    twins::imprint_within(&Ctx::NONE, parts, glue, tolerance)
}

pub(super) fn imprint_in(ctx: &Ctx, parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    imprint_reaching(ctx, parts, glue, tol::LINEAR)
}

pub(super) fn imprint_within_in(
    ctx: &Ctx,
    parts: &[&Brep],
    glue: Glue,
    tolerance: f64,
) -> Result<Imprinted> {
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(Error::InvalidInput(
            "a contact tolerance is a finite distance, at least zero".into(),
        ));
    }
    if tolerance <= tol::LINEAR {
        return imprint_in(ctx, parts, glue);
    }
    if glue == Glue::Off {
        return Err(Error::InvalidInput(
            "a contact tolerance needs Glue::Partial or Glue::Full: the test for shared material \
             would find the overlaps it allows"
                .into(),
        ));
    }
    ctx.poll()?;
    let laid = lay::lay(ctx, parts, glue, tolerance)?;
    let now: Vec<&Brep> = parts
        .iter()
        .enumerate()
        .map(|(i, &part)| laid.parts.get(&i).unwrap_or(part))
        .collect();
    let mut out = imprint_reaching(ctx, &now, glue, tolerance)?;
    // A face cut before the imprint is a piece of its input face.
    for (i, origins) in &laid.origins {
        for source in &mut out.sources[*i] {
            *source = origins[source.index()];
        }
    }
    Ok(out)
}

/// [`imprint`], trying parts whose boxes are at most `reach` apart.
fn imprint_reaching(ctx: &Ctx, parts: &[&Brep], glue: Glue, reach: f64) -> Result<Imprinted> {
    ctx.poll()?;
    let active = candidates(ctx, parts, glue == Glue::Off, reach)?;
    let out = imprint_parts(ctx, parts, &active, glue, reach > tol::LINEAR)?;
    // Each part is checked on a thread of its own. The first part found wanting is reported,
    // whatever the number of threads.
    let n = out.parts.len();
    let checked = threads::map(n, n, |i| ctx.poll().map(|()| check::check(&out.parts[i])));
    for (i, issues) in checked.into_iter().enumerate() {
        let issues = issues?;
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

fn imprint_parts(
    ctx: &Ctx,
    parts: &[&Brep],
    active: &[usize],
    glue: Glue,
    tolerant: bool,
) -> Result<Imprinted> {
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
    if tolerant {
        w.hold_vertices();
    }
    // Every crossing goes into the pool before any edge is split.
    let lists: Vec<_> = pairs
        .iter()
        .map(|&(fa, fb)| (w.face_bases(fa), w.face_bases(fb)))
        .collect();
    let crossings = w.edge_crossings_each(&lists)?;
    for (mut found, (left, right)) in crossings.into_iter().zip(&lists) {
        if tolerant {
            found.extend(w.near_crossings(left, right));
        }
        w.place_edge_crossings(found);
    }
    w.split_curves();
    w.dedup();
    let rims = w.contact_rims(&pairs, glue, tolerant)?;
    if rims.is_empty() && closed.is_empty() {
        return Ok(unchanged());
    }
    w.sew_parts(rims, closed, tolerant)
}

/// Parts whose boxes meet, or are apart by at most `reach`, have faces to try. With `test`, a
/// pair whose boxes overlap in their interiors, the only pairs that can share material, is
/// refused if it does.
fn candidates(ctx: &Ctx, parts: &[&Brep], test: bool, reach: f64) -> Result<Vec<usize>> {
    let boxes = Bvh::of_boxes(parts.iter().map(|p| measure::loose_bbox(p)).collect());
    let inner = ctx.clone_without_progress();
    let mut active = vec![false; parts.len()];
    let mut near = Vec::new();
    for (i, a) in ctx.counting(Stage::Intersecting, boxes.boxes().iter().enumerate()) {
        ctx.poll()?;
        if a.is_empty() {
            continue;
        }
        boxes.query(&padded(a, reach), &mut near);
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

/// What [`opposed`] samples of two faces: whether they lie on one surface, and how they lie on
/// each other where they do not.
struct Sampled {
    same: bool,
    overlap: Option<partial::Overlap>,
}

/// What [`opposed`] samples of faces `a` and `b`. It reads only what a [`Frozen`] domain answers
/// as its domain does, so it may be worked out on frozen copies of the faces, on another thread.
fn sample<T: Run, C: Cells>(a: &DomainOf<T, C>, b: &DomainOf<T, C>) -> Sampled {
    let same = ssi::same_domain_faces(a, b);
    let overlap = if same { None } else { partial::overlap(a, b) };
    Sampled { same, overlap }
}

/// Whether faces `a` and `b`, of different parts, lie on one surface facing opposite ways and
/// meet over more than an edge, `sampled` giving what [`sample`] gives of them.
fn contact(a: &Face, b: &Face, sampled: impl FnOnce() -> Sampled) -> Result<bool> {
    Ok(opposed(&a.dom, &b.dom, sampled)? && !rim::edge_only(&a.dom, &b.dom))
}

/// Compare the normals at one point in space. A spline can end at its face's
/// boundary, so try from the smaller patch too. `sampled` gives what [`sample`] gives of the two,
/// asked for only where the test needs it.
fn opposed(a: &Domain, b: &Domain, sampled: impl FnOnce() -> Sampled) -> Result<bool> {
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
    let sampled = sampled();
    if !sampled.same {
        let Some(o) = sampled.overlap else {
            return Ok(false);
        };
        let opposed = a.outward(o.at.0).dot(b.outward(o.at.1)) < 0.0;
        if opposed && o.parted {
            return Err(Error::Unsupported(
                "two faces lie on each other over part of what they share and apart elsewhere"
                    .into(),
            ));
        }
        return Ok(opposed);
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
    ///
    /// Of each pair whose boxes meet, what [`opposed`] samples is worked out first, on as many
    /// threads as the machine offers, on a frozen copy of each face, each answer filed in its
    /// place; the rest of the test reads it here, pair by pair. Two analytic faces are compared
    /// in closed form, in less time than a thread takes to start, so only a pair with another
    /// kind of face is sampled ahead, and only where there are two such pairs or more.
    fn opposed_faces(&self) -> Result<Vec<(usize, usize)>> {
        let boxes = Bvh::of_boxes(self.faces.iter().map(|f| f.bbox).collect());
        let mut near = Vec::new();
        let mut tries = Vec::new();
        for (fa, a) in self.faces.iter().enumerate() {
            self.ctx.poll()?;
            boxes.query(&a.bbox, &mut near);
            let later = near.iter().filter(|&&fb| a.side < self.faces[fb].side);
            tries.extend(later.map(|&fb| (fa, fb)));
        }
        let analytic = |f: usize| ssi::analytic(&self.faces[f].dom.surface);
        let ahead: Vec<usize> = (0..tries.len())
            .filter(|&k| !analytic(tries[k].0) || !analytic(tries[k].1))
            .collect();
        let mut sampled: Vec<Option<Sampled>> = tries.iter().map(|_| None).collect();
        if ahead.len() > 1 {
            let mut frozen: Vec<Option<Frozen>> = self.faces.iter().map(|_| None).collect();
            for f in ahead.iter().flat_map(|&k| [tries[k].0, tries[k].1]) {
                if frozen[f].is_none() {
                    frozen[f] = Some(self.faces[f].dom.clone().frozen());
                }
            }
            let face = |f: usize| frozen[f].as_ref().expect("frozen above");
            let ctx = self.ctx;
            let found = threads::map(ahead.len(), ahead.len(), |i| {
                let (fa, fb) = tries[ahead[i]];
                ctx.poll().map(|()| sample(face(fa), face(fb)))
            });
            for (&k, s) in ahead.iter().zip(found) {
                sampled[k] = Some(s?);
            }
        }
        let mut pairs = Vec::new();
        for ((fa, fb), s) in tries.into_iter().zip(sampled) {
            let (a, b) = (&self.faces[fa], &self.faces[fb]);
            if contact(a, b, || s.unwrap_or_else(|| sample(&a.dom, &b.dom)))? {
                pairs.push((fa, fb));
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

    /// Under a contact tolerance, two vertices each within its own tolerance of the surface their
    /// faces were laid on can lie on either side of it, further apart than either's tolerance:
    /// the pool vertex that stands for both takes the distance between them.
    fn hold_vertices(&mut self) {
        for (side, &b) in self.breps.iter().enumerate() {
            for (v, &i) in b.vertex_ids().zip(&self.vmap[side]) {
                let need = self.pool[i].dist(b.vertex(v).point) + tol::LINEAR;
                if self.vtol[i] > tol::LINEAR && need > self.vtol[i] {
                    self.vtol[i] = need;
                    self.widest = self.widest.max(need);
                }
            }
        }
    }

    /// The farthest piece `i` lies from piece `c`, which stands for it, at samples along `i`.
    fn piece_gap(&self, i: usize, c: usize) -> f64 {
        const SAMPLES: usize = 8;
        let to = &self.pieces[c];
        let Some(curve) = &self.bases[to.base].curve else {
            return 0.0;
        };
        (0..=SAMPLES)
            .map(|k| {
                let p = self.piece_point(i, k as f64 / SAMPLES as f64);
                csi::curve_distance(curve, to.range, p).0
            })
            .fold(0.0, f64::max)
    }

    /// Under a contact tolerance, where an edge with a tolerance passes another at an angle within
    /// their tolerances of each other, without meeting it, as an edge of a face laid on its mate's
    /// surface passes the mate's edges: the point midway between them, as
    /// [`Work::edge_crossings`] gives a meeting.
    fn near_crossings(&self, left: &[usize], right: &[usize]) -> Vec<(Point3, f64, usize, usize)> {
        const SAMPLES: usize = 32;
        let mut found: Vec<(Point3, f64, usize, usize)> = Vec::new();
        for &ba in left {
            let a = &self.bases[ba];
            let Some(ca) = &a.curve else { continue };
            for &bb in right {
                let b = &self.bases[bb];
                let Some(cb) = &b.curve else { continue };
                let within = tol::between(a.tol, b.tol);
                if a.tol.max(b.tol) <= tol::LINEAR
                    || !super::overlap(&padded(&a.bbox, within), &b.bbox)
                {
                    continue;
                }
                let at = |k: usize| a.range.0 + (a.range.1 - a.range.0) * k as f64 / SAMPLES as f64;
                let near: Vec<(f64, f64)> = (0..=SAMPLES)
                    .map(|k| csi::curve_distance(cb, b.range, ca.eval(at(k))))
                    .collect();
                for k in 0..=SAMPLES {
                    // From each sample nearer the other curve than its neighbours.
                    if (k > 0 && near[k - 1].0 < near[k].0)
                        || (k < SAMPLES && near[k + 1].0 < near[k].0)
                    {
                        continue;
                    }
                    let Some((s, t)) = closest_approach(ca, a.range, cb, b.range, at(k), near[k].1)
                    else {
                        continue;
                    };
                    let (p, q) = (ca.eval(s), cb.eval(t));
                    let gap = p.dist(q);
                    // A meeting within the modelling tolerance is the exact search's; one at an
                    // end of either is that end's vertex.
                    let inside = |x: f64, r: (f64, f64)| {
                        let margin = 1e-9 * (r.1 - r.0).abs();
                        x > r.0 + margin && x < r.1 - margin
                    };
                    if gap <= tol::LINEAR
                        || gap > within
                        || !inside(s, a.range)
                        || !inside(t, b.range)
                    {
                        continue;
                    }
                    let (da, db) = (ca.d1(s).1.unit_or_zero(), cb.d1(t).1.unit_or_zero());
                    if da.cross(db).norm() <= tol::TANGENT {
                        continue;
                    }
                    let m = p + (q - p) * 0.5;
                    let t = a.tol.max(b.tol);
                    if !found
                        .iter()
                        .any(|&(o, _, x, y)| x == ba && y == bb && o.dist(m) <= within)
                    {
                        found.push((m, t, ba, bb));
                    }
                }
            }
        }
        found
    }

    /// A stretch inside the other face cuts it. On both outlines it bounds common area only
    /// where the faces traverse it opposite ways: then both interiors lie on the same side.
    ///
    /// Under [`Glue::Full`] a pair is a contact only if each outline is the other's reversed,
    /// and nothing is cut.
    ///
    /// With `tolerant`, under a contact tolerance, an edge piece lies inside a face where it lies
    /// within its own tolerance of the face's surface ([`Work::piece_inside_within`]).
    fn contact_rims(
        &mut self,
        pairs: &[(usize, usize)],
        glue: Glue,
        tolerant: bool,
    ) -> Result<Rims> {
        // Each face's directed pieces, read once however many pairs it is in: what is cut below
        // changes none of them.
        let mut outlines: HashMap<usize, HashSet<(usize, bool)>> = HashMap::default();
        for &f in pairs.iter().flat_map(|(fa, fb)| [fa, fb]) {
            if let std::collections::hash_map::Entry::Vacant(slot) = outlines.entry(f) {
                self.ctx.poll()?;
                let outline = self
                    .boundary_trims(f)
                    .into_iter()
                    .flatten()
                    .filter(|t| t.curve.is_some())
                    .map(|t| (t.piece, t.forward))
                    .collect();
                slot.insert(outline);
            }
        }
        // Where the middle of each piece that may cut the face across lies on it. On a face whose
        // surface is not analytic it is found by a search, and where two pieces or more are, they
        // are located ahead on as many threads as the machine offers, on a frozen copy of each
        // face: what is cut below changes none of it. An analytic face locates a point in closed
        // form, in less time than a thread takes to start. With `tolerant`, a piece's middle lies
        // on the face where it is within the piece's own tolerance of the face's surface.
        let mut asks: Vec<(usize, usize)> = Vec::new();
        for &(fa, fb) in pairs {
            let (a, b) = (&outlines[&fa], &outlines[&fb]);
            if glue == Glue::Full
                && (a.len() != b.len() || a.iter().any(|&(pi, f)| !b.contains(&(pi, !f))))
            {
                continue;
            }
            for (from, g, other) in [(a, fb, b), (b, fa, a)] {
                for &(pi, forward) in from {
                    if !other.contains(&(pi, !forward))
                        && !other.contains(&(pi, forward))
                        && !ssi::analytic(&self.faces[g].dom.surface)
                    {
                        asks.push((pi, g));
                    }
                }
            }
        }
        asks.sort_unstable();
        asks.dedup();
        if asks.len() < 2 {
            asks.clear();
        }
        let mut frozen: HashMap<usize, Frozen> = HashMap::default();
        for &(_, g) in &asks {
            frozen
                .entry(g)
                .or_insert_with(|| self.faces[g].dom.clone().frozen());
        }
        let mids: Vec<Point3> = asks
            .iter()
            .map(|&(pi, _)| self.piece_point(pi, 0.5))
            .collect();
        let reaches: Vec<f64> = asks
            .iter()
            .map(|&(pi, _)| {
                if tolerant {
                    self.bases[self.pieces[pi].base].tol
                } else {
                    tol::LINEAR
                }
            })
            .collect();
        let ctx = self.ctx;
        let found = threads::map(asks.len(), asks.len(), |i| {
            let dom = &frozen[&asks[i].1];
            ctx.poll().map(|()| {
                if reaches[i] > tol::LINEAR {
                    dom.locate_within(mids[i], reaches[i])
                } else {
                    dom.locate(mids[i])
                }
            })
        });
        let mut located: HashMap<(usize, usize), Where> = HashMap::default();
        for (&ask, w) in asks.iter().zip(found) {
            located.insert(ask, w?);
        }
        let mut rims = Rims::default();
        for &(fa, fb) in pairs {
            self.ctx.poll()?;
            let [a, b] = [fa, fb].map(|f| &outlines[&f]);
            if glue == Glue::Full
                && (a.len() != b.len() || a.iter().any(|&(pi, f)| !b.contains(&(pi, !f))))
            {
                continue;
            }
            for (f, from, g, other) in [(fa, a, fb, b), (fb, b, fa, a)] {
                for &(pi, forward) in from {
                    if !other.contains(&(pi, !forward)) {
                        let inside = || match located.get(&(pi, g)) {
                            Some(&mid) => self.piece_inside_at(pi, g, mid),
                            None if tolerant => self.piece_inside_within(pi, g),
                            None => self.piece_inside(pi, g),
                        };
                        if other.contains(&(pi, forward)) || !inside() {
                            continue;
                        }
                        self.cut_faces[pi].push(g);
                    }
                    for (here, dir, there) in [(f, forward, g), (g, !forward, f)] {
                        if rims
                            .insert((here, pi, dir), there)
                            .is_some_and(|old| old != there)
                        {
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

    /// Sews the imprinted parts from the split faces and the contacts' rims.
    ///
    /// With `tolerant`, under a contact tolerance, a piece standing for coincident pieces takes the
    /// widest of their tolerances, or the distance between them where that is wider, and its ends
    /// at least that: it bounds their faces too, which lie off it by up to their own pieces'
    /// tolerances.
    fn sew_parts(
        &mut self,
        mut rims: Rims,
        closed: Vec<(usize, usize)>,
        tolerant: bool,
    ) -> Result<Imprinted> {
        let mut rebuild = self.keep_rims(&mut rims);
        for &(fa, fb) in &closed {
            rebuild[self.faces[fa].side] = true;
            rebuild[self.faces[fb].side] = true;
        }
        let (mut regions, poles, intact) = self.split_faces()?;
        let mut pieces = self.piece_geoms();
        if tolerant {
            for (i, &c) in self.canon.iter().enumerate() {
                let mut t = self.bases[self.pieces[i].base].tol;
                if c != i && t.max(pieces[c].tol) > tol::LINEAR {
                    t = t.max(self.piece_gap(i, c));
                }
                if t > pieces[c].tol {
                    pieces[c].tol = t;
                }
            }
            for g in &pieces {
                for v in [g.v0, g.v1] {
                    if g.tol > self.vtol[v] {
                        self.vtol[v] = g.tol;
                    }
                }
            }
        }
        pieces.extend(poles);
        let mut parts = Vec::new();
        let mut sources = Vec::new();
        let mut patches = Patches {
            closed: closed
                .into_iter()
                .flat_map(|(a, b)| [(a, b), (b, a)])
                .collect(),
            rims,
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
}

impl Patches {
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
                    return Err(Error::Numerical("incomplete contact boundary".into()));
                };
                if mate.replace(fb).is_some_and(|prev| prev != fb) {
                    return Err(Error::Numerical("inconsistent contact boundary".into()));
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
        } else {
            self.waiting
                .remove(&(fi, key))
                .map(Some)
                .ok_or_else(|| Error::Numerical("a contact boundary has no matching face".into()))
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
        if !self.rims.is_empty() || !self.closed.is_empty() || !self.waiting.is_empty() {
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
    /// Check both parameterisations before giving a patch its mate's surface. The patch must be
    /// proven to lie on the mate's surface ([`coincide::lies_on`]): samples between which a short
    /// span of a swept profile can hide a recess or a protrusion only refuse.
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
        let face = coincide::Face::new(&a.surface, a.reversed, &a.loops);
        let found = coincide::lies_on(self.ctx, &face, &b.surface)?;
        if found == coincide::Verdict::On {
            return Ok(());
        }
        let dom = face.dom();
        // The same refusals as the samples gave before anything was proven.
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
                return Err(self.disagreement(a, b, p));
            }
        }
        Err(match found {
            coincide::Verdict::Off(uv) => self.disagreement(a, b, a.surface.eval(uv.x, uv.y)),
            _ => {
                Error::Unsupported("contact faces could not be proven to lie on each other".into())
            }
        })
    }

    /// The error for a point `p` of `a`, inside it, that lies off `b`'s surface.
    fn disagreement(&self, a: &OutFace, b: &OutFace, p: Point3) -> Error {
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
            return Error::InvalidInput(format!(
                "parts {} and {} share material",
                i.min(j),
                i.max(j)
            ));
        }
        Error::Unsupported("contact faces disagree inside their common boundary".into())
    }
}

/// The parameters on `c` and `e` where they pass nearest each other, by Gauss-Newton steps on
/// both from `s` and `t`, each kept in its range: `None` where the steps cannot be solved, as on
/// curves running together.
fn closest_approach(
    c: &Curve,
    rc: (f64, f64),
    e: &Curve,
    re: (f64, f64),
    s: f64,
    t: f64,
) -> Option<(f64, f64)> {
    let (mut s, mut t) = (s, t);
    for _ in 0..40 {
        let ((a, da), (b, db)) = (c.d1(s), e.d1(t));
        let r = a - b;
        let (aa, ab, bb) = (da.dot(da), -da.dot(db), db.dot(db));
        let (ds, dt) = crate::numeric::solve2(aa, ab, ab, bb, -da.dot(r), db.dot(r))?;
        let (ns, nt) = ((s + ds).clamp(rc.0, rc.1), (t + dt).clamp(re.0, re.1));
        let still =
            (ns - s).abs() <= 1e-15 * (1.0 + s.abs()) && (nt - t).abs() <= 1e-15 * (1.0 + t.abs());
        (s, t) = (ns, nt);
        if still {
            break;
        }
    }
    Some((s, t))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        math::{Frame, Vec3},
        primitive::slab,
    };

    /// Three bases side by side, each roofed z = 2 + x(2 − x)/2 over [0,2], and on each a cap
    /// whose roof lies on the base's, turned over. Each base meets its cap over the roof, and its
    /// neighbouring base along a side, as each cap meets its neighbouring cap: 7 contacts.
    ///
    /// The pairs sampled ahead on frozen copies, on threads, are the pairs the faces themselves
    /// give when each pair whose boxes meet is tried in turn on the calling thread.
    #[test]
    fn pairs_sampled_ahead_on_frozen_faces_are_the_pairs_tried_in_turn() {
        let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let v = [0.0, 0.0, 1.0, 1.0];
        let heights = |mid| [vec![2.0; 2], vec![mid; 2], vec![2.0; 2]];
        let mut parts = Vec::new();
        for k in 0..3 {
            let y = 2.0 * k as f64;
            let below = Frame::new(Vec3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
            let above = Frame::new(Vec3::new(0.0, y + 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
            parts.push(slab(&below, [2.0, 2.0], (&u, &v), &heights(3.0), "base").unwrap());
            parts.push(slab(&above, [2.0, 2.0], (&u, &v), &heights(1.0), "cap").unwrap());
        }
        let refs: Vec<&Brep> = parts.iter().collect();
        let active: Vec<usize> = (0..refs.len()).collect();
        let w = Work::for_parts(&refs, &active);
        let boxes = Bvh::of_boxes(w.faces.iter().map(|f| f.bbox).collect());
        let mut near = Vec::new();
        let (mut want, mut ahead) = (Vec::new(), 0);
        for (fa, a) in w.faces.iter().enumerate() {
            boxes.query(&a.bbox, &mut near);
            for &fb in near.iter().filter(|&&fb| a.side < w.faces[fb].side) {
                let b = &w.faces[fb];
                if !ssi::analytic(&a.dom.surface) || !ssi::analytic(&b.dom.surface) {
                    ahead += 1;
                }
                if contact(a, b, || sample(&a.dom, &b.dom)).unwrap() {
                    want.push((fa, fb));
                }
            }
        }
        want.sort_unstable();
        assert!(ahead > 1, "{ahead} pairs to sample ahead");
        assert_eq!(w.opposed_faces().unwrap(), want);
        assert_eq!(imprint(&refs, Glue::Partial).unwrap().contacts.len(), 7);
    }

    /// A core and a shell of `n` wedges each, turned `turn` radians each about the z axis from a
    /// closed spline through 24 points round (6, 0) in the xz plane: the core's spline, and for
    /// the shell one 1.4 times as far out, holding the core's as its hole, the shell's wedges
    /// turned `shift` further. Neighbouring wedges touch on planes, and the core's wedges touch
    /// the shell's on surfaces of revolution, as the parts of a torus cut into sectors do.
    fn spline_sectors(n: usize, turn: f64, shift: f64) -> Vec<Brep> {
        use crate::profile::{PointsInterp, Profile};
        let round = |scale: f64| -> Vec<Vec2> {
            (0..24)
                .map(|k| {
                    let a = std::f64::consts::TAU * k as f64 / 24.0;
                    let r = scale * (2.0 + 0.3 * (3.0 * a).cos());
                    Vec2::new(6.0 + r * a.cos(), r * a.sin())
                })
                .collect()
        };
        let core = Profile::points(&round(1.0), PointsInterp::PeriodicSpline, "core").unwrap();
        let shell = Profile::points(&round(1.4), PointsInterp::PeriodicSpline, "shell")
            .unwrap()
            .with_holes(core.loops.clone());
        let sketch = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let mut parts = Vec::new();
        for k in 0..n {
            for (profile, name, by) in [(&core, "core", 0.0), (&shell, "shell", shift)] {
                let angle = k as f64 * turn + by;
                let at = crate::math::Transform::rotation(Point3::ZERO, Vec3::Z, angle);
                let mut part =
                    crate::sweep::revolve(profile, &sketch, Point3::ZERO, Vec3::Z, turn, name)
                        .unwrap();
                part.transform(&at);
                parts.push(part);
            }
        }
        parts
    }

    /// The parts as far as [`imprint_parts`] takes them before their contact rims: their faces
    /// that lie on each other, every edge crossing placed, and the curves split.
    fn split_for_rims<'a>(refs: &[&'a Brep]) -> (Work<'a>, Vec<(usize, usize)>) {
        let active: Vec<usize> = (0..refs.len()).collect();
        let mut w = Work::for_parts(refs, &active);
        let pairs = w.opposed_faces().unwrap();
        assert!(w.align_seams(&pairs).unwrap().is_empty());
        for &(fa, fb) in &pairs {
            let found = w.edge_crossings(&w.face_bases(fa), &w.face_bases(fb));
            w.place_edge_crossings(found);
        }
        w.split_curves();
        w.dedup();
        (w, pairs)
    }

    /// Three sectors of a core and a shell turned from splines touch on planes and on surfaces of
    /// revolution: the crossings found ahead on threads, from copies of the curves, are those
    /// each pair's edges give crossed in turn on the calling thread, and the imprint keeps every
    /// contact.
    #[test]
    fn edge_crossings_found_on_threads_are_those_found_in_turn() {
        let parts = spline_sectors(3, 0.5, 0.0);
        let refs: Vec<&Brep> = parts.iter().collect();
        let active: Vec<usize> = (0..refs.len()).collect();
        let w = Work::for_parts(&refs, &active);
        let pairs = w.opposed_faces().unwrap();
        let lists: Vec<_> = pairs
            .iter()
            .map(|&(fa, fb)| (w.face_bases(fa), w.face_bases(fb)))
            .collect();
        let searched = lists
            .iter()
            .flat_map(|(left, right)| w.edge_pairs(left, right))
            .filter(|&(ba, bb)| {
                [ba, bb]
                    .iter()
                    .any(|&bi| matches!(w.bases[bi].curve.as_deref(), Some(Curve::BSpline(_))))
            })
            .count();
        assert!(searched > 1, "{searched} spline pairs to cross ahead");
        let want: Vec<_> = lists
            .iter()
            .map(|(left, right)| w.edge_crossings(left, right))
            .collect();
        assert_eq!(w.edge_crossings_each(&lists).unwrap(), want);
        // Each core wedge on its shell wedge, each wedge on its neighbour: 3 + 2 + 2.
        assert_eq!(imprint(&refs, Glue::Partial).unwrap().contacts.len(), 7);
    }

    /// Where the pieces of three spline sectors' contact faces lie on the faces across, located
    /// ahead on a frozen copy of each face, is where each face itself locates them. The shell's
    /// wedges are turned half a wedge from the core's, so the ends of a core wedge lie inside the
    /// shell's faces and cut them.
    #[test]
    fn pieces_located_on_frozen_faces_lie_where_the_faces_locate_them() {
        let parts = spline_sectors(3, 0.5, 0.25);
        let refs: Vec<&Brep> = parts.iter().collect();
        let (w, pairs) = split_for_rims(&refs);
        let (mut asked, mut inside) = (0, 0);
        for &(fa, fb) in &pairs {
            for (f, g) in [(fa, fb), (fb, fa)] {
                if ssi::analytic(&w.faces[g].dom.surface) {
                    continue;
                }
                let frozen = w.faces[g].dom.clone().frozen();
                for t in w.boundary_trims(f).into_iter().flatten() {
                    if t.curve.is_none() {
                        continue;
                    }
                    let mid = frozen.locate(w.piece_point(t.piece, 0.5));
                    let want = w.piece_inside(t.piece, g);
                    assert_eq!(
                        w.piece_inside_at(t.piece, g, mid),
                        want,
                        "piece {} on face {g}",
                        t.piece
                    );
                    asked += 1;
                    inside += usize::from(want);
                }
            }
        }
        assert!(asked > 1 && inside > 0, "{inside} of {asked} pieces inside");
    }
}
