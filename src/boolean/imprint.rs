//! Contacts between parts. Split in one pool, as for a boolean, but keep both copies of a
//! contact and sew each part to its own plan, without merging neighbours on one surface.

use super::{
    Work, padded, same_domain,
    sew::{self, OutFace, SolidPlan},
    twins,
};
use crate::{
    Error, Result, check,
    ctx::{Ctx, Stage},
    geom::Surface,
    hash::{HashMap, HashSet},
    math::Vec2,
    measure,
    mesh::bvh::Bvh,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// What the caller knows of how the parts meet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Glue {
    /// Nothing. Test for shared material and refuse any pair that shares some.
    Off,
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
    /// Corresponding edges in `a` and `b`, in the order of `a`'s loops, holes included. The
    /// two edges have the same curve, range and end points; the faces run along them opposite ways.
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

/// Cut the planar faces of `parts` where they lie on each other, keeping each part a solid of
/// its own. A piece keeps the names of its input face. The boundary of a contact is split at
/// the same vertices in every part that uses it, including where three or more parts meet.
///
/// Only contacts of positive area between planes are imprinted. A meeting at a point or along
/// a curve alone cuts nothing. To avoid missing a curved contact, opposing non-planar faces of
/// different parts on the [same surface](same_domain) with overlapping boxes give
/// [`Error::Unsupported`], even if their trimmed regions may be apart.
/// With [`Glue::Off`], shared material is [`Error::InvalidInput`] naming the two part indices.
pub fn imprint(parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    twins::imprint(&Ctx::NONE, parts, glue)
}

pub(super) fn imprint_in(ctx: &Ctx, parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    ctx.poll()?;
    let active = match glue {
        Glue::Off => candidates(ctx, parts)?,
    };
    let out = imprint_parts(ctx, parts, &active)?;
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

fn imprint_parts(ctx: &Ctx, parts: &[&Brep], active: &[usize]) -> Result<Imprinted> {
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
    let planes = w.opposed_planes()?;
    if planes.is_empty() {
        return Ok(unchanged());
    }
    w.split_curves();
    w.dedup();
    let rims = w.contact_rims(&planes)?;
    if rims.is_empty() {
        return Ok(unchanged());
    }
    w.sew_parts(rims)
}

/// Only boxes whose interiors overlap can share material. Boxes that just meet still have
/// faces to try, as do boxes apart by at most the modelling tolerance.
fn candidates(ctx: &Ctx, parts: &[&Brep]) -> Result<Vec<usize>> {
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
            if (0..3).all(|k| a.min[k] < b.max[k] && b.min[k] < a.max[k])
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

/// The two input faces and a canonical edge piece bounding their contact.
type Rim = (usize, usize, usize);

impl Work<'_> {
    /// The planar faces of different parts on one plane, facing opposite ways, in pairs. Every
    /// crossing of a pair's outlines goes into the pool before any edge is split.
    fn opposed_planes(&mut self) -> Result<Vec<(usize, usize)>> {
        let boxes = Bvh::of_boxes(self.faces.iter().map(|f| f.bbox).collect());
        let mut near = Vec::new();
        let mut planes = Vec::new();
        for (fa, a) in self.faces.iter().enumerate() {
            self.ctx.poll()?;
            let planar = matches!(a.dom.surface, Surface::Plane(_));
            boxes.query(&a.bbox, &mut near);
            for &fb in &near {
                let b = &self.faces[fb];
                if a.side >= b.side
                    || planar != matches!(b.dom.surface, Surface::Plane(_))
                    || !same_domain(&a.dom.surface, &b.dom.surface)
                {
                    continue;
                }
                let (ua, ub) = if planar {
                    (Vec2::ZERO, Vec2::ZERO)
                } else {
                    // Compare normals at one point in space: the seams need not line up.
                    let uv = a.dom.interior_point().ok_or_else(|| {
                        self.at_faces(
                            Error::Numerical("no interior point for the normal".into()),
                            &[fa],
                        )
                    })?;
                    let p = a.dom.surface.eval(uv.x, uv.y);
                    (uv, b.dom.surface.project(p))
                };
                if a.dom.outward(ua).dot(b.dom.outward(ub)) >= 0.0 {
                    continue;
                }
                if !planar {
                    return Err(Error::Unsupported(format!(
                        "parts {} and {} may touch on a curved surface; imprint only cuts planes",
                        a.side, b.side
                    )));
                }
                planes.push((fa, fb));
            }
        }
        planes.sort_unstable();
        for &(fa, fb) in &planes {
            self.ctx.poll()?;
            let found = self.edge_crossings(&self.face_bases(fa), &self.face_bases(fb));
            self.place_edge_crossings(found);
        }
        Ok(planes)
    }

    /// A stretch inside the other face cuts it. On both outlines it bounds common area only
    /// where the faces traverse it opposite ways: then both interiors lie on the same side.
    fn contact_rims(&mut self, planes: &[(usize, usize)]) -> Result<HashSet<Rim>> {
        let mut rims = HashSet::default();
        for &(fa, fb) in planes {
            self.ctx.poll()?;
            let [a, b] = [fa, fb].map(|f| {
                self.boundary_trims(f)
                    .into_iter()
                    .flatten()
                    .filter(|t| t.curve.is_some())
                    .map(|t| (t.piece, t.forward))
                    .collect::<HashSet<_>>()
            });
            for (from, other, into) in [(&a, &b, fb), (&b, &a, fa)] {
                for &(pi, forward) in from {
                    if other.contains(&(pi, !forward)) {
                        rims.insert((fa, fb, pi));
                    } else if !other.contains(&(pi, forward)) && self.piece_inside(pi, into) {
                        self.cut_faces[pi].push(into);
                        rims.insert((fa, fb, pi));
                    }
                }
            }
        }
        Ok(rims)
    }

    /// Keep the ends of each input edge's runs along a contact, and the junctions of those
    /// runs. A third part touching the middle of a run at a point alone must not split it.
    fn keep_rims(&mut self, rims: &mut HashSet<Rim>) -> Vec<bool> {
        let mut rebuild = vec![false; self.breps.len()];
        let mut shared = vec![false; self.pieces.len()];
        let mut degree = vec![0; self.pool.len()];
        for &(fa, fb, pi) in rims.iter() {
            rebuild[self.faces[fa].side] = true;
            rebuild[self.faces[fb].side] = true;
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
        rims.retain(|&(_, _, pi)| joined[pi] == pi);
        rebuild
    }

    fn sew_parts(&mut self, mut rims: HashSet<Rim>) -> Result<Imprinted> {
        let rebuild = self.keep_rims(&mut rims);
        let (mut regions, poles, intact) = self.split_faces()?;
        let mut pieces = self.piece_geoms();
        pieces.extend(poles);
        let mut parts = Vec::new();
        let mut sources = Vec::new();
        let mut patches = Patches {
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
                            sheet.push(patches.add(fi, out)?);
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
    rims: HashSet<Rim>,
    waiting: HashMap<Vec<usize>, (usize, usize)>,
    paired: Vec<(usize, usize)>,
}

impl Patches {
    /// A bounded planar region is determined by all its boundary edges, holes included.
    /// Give its mate the very same plane and loops, but not its names.
    fn add(&mut self, fi: usize, mut face: OutFace) -> Result<usize> {
        let id = self.faces.len();
        if matches!(face.surface, Surface::Plane(_)) {
            let mut key: Vec<_> = face.loops.iter().flatten().map(|t| t.piece).collect();
            key.sort_unstable();
            if let Some((other, first)) = self.waiting.remove(&key) {
                if !key.iter().all(|&pi| self.rims.remove(&(other, fi, pi))) {
                    return Err(Error::Numerical("inconsistent contact boundary".into()));
                }
                face.surface = self.faces[first].surface.clone();
                face.reversed = self.faces[first].reversed;
                face.loops.clone_from(&self.faces[first].loops);
                face.flip();
                self.paired.push((first, id));
            } else {
                self.waiting.insert(key, (fi, id));
            }
        }
        self.faces.push(face);
        Ok(id)
    }

    fn contacts(self, parts: &[Brep], placed: &[(usize, FaceId)]) -> Result<Vec<Contact>> {
        if !self.rims.is_empty() {
            return Err(Error::Numerical(
                "a contact boundary has no matching face".into(),
            ));
        }
        let mut contacts = Vec::new();
        for (first, second) in self.paired {
            let (a, b) = (placed[first], placed[second]);
            let (x, y) = (&parts[a.0], &parts[b.0]);
            let mut edges = Vec::new();
            for (&l, &r) in x.face(a.1).loops.iter().zip(&y.face(b.1).loops) {
                for (&c, &d) in x.lp(l).coedges.iter().zip(y.lp(r).coedges.iter().rev()) {
                    edges.push((x.coedge(c).edge, y.coedge(d).edge));
                }
            }
            contacts.push(Contact { a, b, edges });
        }
        Ok(contacts)
    }
}
