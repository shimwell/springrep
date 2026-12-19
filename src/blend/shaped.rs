//! Rounds and chamfers beyond one size on edges picked together: a round between faces that
//! share no edge, a full round, sections that are conics or curvature continuous, a radius that
//! grows along its edge, a size for each edge, and corners set back. Each builds an exact tool
//! and cuts it from the solid, and names the faces it makes `<feature>.round`, `<feature>.bevel`
//! for a chamfer's and `<feature>.corner` for a corner patch's.

use std::f64::consts::{PI, TAU};

use super::{Fallback, Law, Measure};

use crate::{
    boolean,
    boolean::half_space,
    ctx::Ctx,
    error::{Error, Result},
    geom::{Curve, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    tol,
    topo::{Brep, EdgeId, FaceId, FaceName},
};

mod convex;
mod corner;
mod ends;
mod fit;
mod ring;
mod sewn;
mod uneven;
mod upright;
mod variable;
pub(super) use variable::{square_ends, tapered};

pub use variable::{chamfer_variable, fillet_variable_section};

/// `out` with the faces an operation here made named for its caller: `<feature>.bevel` for a
/// chamfer's, `<feature>.corner` for a corner patch's and `<feature>.round` for every other. Until
/// then they are named under features that start with a control character, which no caller's do.
fn named_made(mut out: Brep, feature: &str) -> Brep {
    out.rename_faces(|n| match n.feature.strip_prefix('\u{1}') {
        Some(made) => {
            let face = match (made, n.face.as_str()) {
                ("cha", _) => "bevel",
                ("corner" | "set", _) | (_, "corner") => "corner",
                _ => "round",
            };
            vec![FaceName::new(feature, face)]
        }
        None => vec![n.clone()],
    });
    out
}

pub use corner::fillet_setback_g2;
pub(in crate::blend) use corner::fillet_setback_g2_in;
pub(in crate::blend) use variable::{chamfer_variable_in, fillet_variable_section_in};

fn named(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

/// A plane face's point and outward unit normal.
pub(crate) fn plane_of(b: &Brep, f: FaceId) -> Result<(Point3, Vec3)> {
    match &b.face(f).surface {
        Surface::Plane(pl) => {
            let n = if b.face(f).reversed {
                -pl.frame.z
            } else {
                pl.frame.z
            };
            Ok((pl.frame.origin, n))
        }
        s => Err(Error::Unsupported(format!(
            "a blend between faces on {} surface",
            s.a_kind()
        ))),
    }
}

/// The section square to the direction planes all run along: a frame drawing in it, placed so an
/// extrusion `len` long from it runs through all of `s`. With `ring`, the half plane through a ring
/// edge's axis instead, `frame.y` along the axis through `frame.origin`, and what is drawn on it is
/// turned through `turn` about it.
struct Section {
    frame: Frame,
    len: f64,
    ring: bool,
    turn: f64,
}

impl Section {
    fn new(s: &Brep, normals: &[Vec3]) -> Result<Section> {
        let d = normals[0]
            .cross(normals[1])
            .unit()
            .ok_or_else(|| Error::InvalidInput("the faces are parallel".into()))?;
        if normals.iter().any(|n| n.dot(d).abs() > 1e-9) {
            return Err(Error::Unsupported(
                "faces that do not all run along one direction".into(),
            ));
        }
        let b = measure::bbox(s);
        let reach = b.diagonal() + 1.0;
        let frame = Frame::new(b.center() - d * reach, d, normals[0])?;
        Ok(Section {
            frame,
            len: 2.0 * reach,
            ring: false,
            turn: 0.0,
        })
    }

    fn point(&self, p: Point3) -> Vec2 {
        let l = self.frame.to_local(p);
        Vec2::new(l.x, l.y)
    }

    fn dir(&self, v: Vec3) -> Vec2 {
        let l = self.frame.dir_to_local(v);
        Vec2::new(l.x, l.y)
    }

    /// `s` less the region the loop bounds, run through all of it, or turned about the axis.
    fn cut(&self, ctx: &Ctx, s: &Brep, lp: ProfileLoop) -> Result<Brep> {
        if self.ring {
            let f = &self.frame;
            let tool = revolve(
                &Profile { loops: vec![lp] },
                f,
                f.origin,
                f.y,
                self.turn,
                BLEND,
            )?;
            return boolean::twins::difference_in(ctx, s, &tool);
        }
        let tool = extrude(
            &Profile { loops: vec![lp] },
            &self.frame,
            self.len,
            "\u{1}blend",
        )?;
        boolean::twins::difference_in(ctx, s, &tool)
    }
}

/// The loop through `pts` by lines, closed from the last back to the first by the arc round
/// `centre` of `radius` through `via`, counter-clockwise.
fn loop_with_arc(pts: &[Vec2], centre: Vec2, radius: f64, via: Vec2) -> ProfileLoop {
    let ang = |p: Vec2| (p.y - centre.y).atan2(p.x - centre.x);
    let (from, to) = (pts[pts.len() - 1], pts[0]);
    let ccw = (ang(to) - ang(from)).rem_euclid(TAU);
    let sweep = if (ang(via) - ang(from)).rem_euclid(TAU) < ccw {
        ccw
    } else {
        ccw - TAU
    };
    let mut segments: Vec<Segment> = pts
        .windows(2)
        .map(|w| Segment::Line { a: w[0], b: w[1] })
        .collect();
    segments.push(Segment::Arc {
        center: centre,
        radius,
        start: ang(from),
        sweep,
    });
    // Counter-clockwise by the shoelace over the corners and the arc's middle.
    let mid = ang(from) + sweep / 2.0;
    let mut ring: Vec<Vec2> = pts.to_vec();
    ring.push(centre + Vec2::new(mid.cos(), mid.sin()) * radius);
    let twice: f64 = (0..ring.len())
        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
        .sum();
    if twice < 0.0 {
        for s in &mut segments {
            s.reverse();
        }
        segments.reverse();
    }
    ProfileLoop {
        segments: segments
            .into_iter()
            .enumerate()
            .map(|(i, s)| named(s, &format!("s{i}")))
            .collect(),
    }
}

/// Rounds between planes `a` and `b`, which meet nowhere on the solid (a chamfer may lie between
/// them), by the ball of `radius` against both: the material between their meeting line and the
/// ball's arc goes, whatever lay there already.
pub fn fillet_faces(s: &Brep, a: FaceId, b: FaceId, radius: f64, feature: &str) -> Result<Brep> {
    super::twins::fillet_faces(&Ctx::NONE, s, a, b, radius, feature)
}

/// [`fillet_faces`] under `ctx`.
pub(in crate::blend) fn fillet_faces_in(
    ctx: &Ctx,
    s: &Brep,
    a: FaceId,
    b: FaceId,
    radius: f64,
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(fillet_faces_raw(ctx, s, a, b, radius)?, feature))
}

fn fillet_faces_raw(ctx: &Ctx, s: &Brep, a: FaceId, b: FaceId, radius: f64) -> Result<Brep> {
    let ((pa, na), (pb, nb)) = (plane_of(s, a)?, plane_of(s, b)?);
    let sec = Section::new(s, &[na, nb])?;
    let (pa, na, pb, nb) = (sec.point(pa), sec.dir(na), sec.point(pb), sec.dir(nb));
    let solve = |ra: f64, rb: f64| {
        let det = na.cross(nb);
        let (ca, cb) = (na.dot(pa) - ra, nb.dot(pb) - rb);
        Vec2::new((ca * nb.y - cb * na.y) / det, (na.x * cb - nb.x * ca) / det)
    };
    let (centre, corner) = (solve(radius, radius), solve(0.0, 0.0));
    let (ta, tb) = (centre + na * radius, centre + nb * radius);
    let pts = [
        ta,
        ta + na * radius,
        corner + (na + nb) * radius,
        tb + nb * radius,
        tb,
    ];
    let via = centre + (corner - centre) * (radius / (corner - centre).norm());
    sec.cut(ctx, s, loop_with_arc(&pts, centre, radius, via))
}

/// Replaces the plane `middle` by a round tangent to it and to the planes `side_a` and `side_b`
/// either side: the circle touching all three, the material outside it beyond its touch points
/// gone.
pub fn full_round(
    s: &Brep,
    side_a: FaceId,
    middle: FaceId,
    side_b: FaceId,
    feature: &str,
) -> Result<Brep> {
    super::twins::full_round(&Ctx::NONE, s, side_a, middle, side_b, feature)
}

/// [`full_round`] under `ctx`.
pub(in crate::blend) fn full_round_in(
    ctx: &Ctx,
    s: &Brep,
    side_a: FaceId,
    middle: FaceId,
    side_b: FaceId,
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(
        full_round_raw(ctx, s, side_a, middle, side_b)?,
        feature,
    ))
}

fn full_round_raw(
    ctx: &Ctx,
    s: &Brep,
    side_a: FaceId,
    middle: FaceId,
    side_b: FaceId,
) -> Result<Brep> {
    let faces = [
        plane_of(s, side_a)?,
        plane_of(s, middle)?,
        plane_of(s, side_b)?,
    ];
    let sec = Section::new(s, &[faces[0].1, faces[1].1, faces[2].1])?;
    let planes: Vec<(Vec2, Vec2)> = faces
        .iter()
        .map(|&(p, n)| (sec.point(p), sec.dir(n)))
        .collect();
    // The circle inside all three, touching each: n·c + ρ = n·p for each plane.
    let m: Vec<[f64; 4]> = planes
        .iter()
        .map(|(p, n)| [n.x, n.y, 1.0, n.dot(*p)])
        .collect();
    let det3 = |c: [usize; 3]| {
        let e = |i: usize, j: usize| m[i][c[j]];
        e(0, 0) * (e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1))
            - e(0, 1) * (e(1, 0) * e(2, 2) - e(1, 2) * e(2, 0))
            + e(0, 2) * (e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0))
    };
    let den = det3([0, 1, 2]);
    if den.abs() <= 1e-12 {
        return Err(Error::InvalidInput(
            "no circle touches all three faces".into(),
        ));
    }
    let (cx, cy, rho) = (
        det3([3, 1, 2]) / den,
        det3([0, 3, 2]) / den,
        det3([0, 1, 3]) / den,
    );
    if rho <= tol::LINEAR {
        return Err(Error::InvalidInput(
            "no circle inside the faces touches all three".into(),
        ));
    }
    let centre = Vec2::new(cx, cy);
    let touch = |k: usize| centre + planes[k].1 * rho;
    let (ta, tm, tb) = (touch(0), touch(1), touch(2));
    let (na, nm, nb) = (planes[0].1, planes[1].1, planes[2].1);
    let far = 2.0 * rho + 1.0;
    let pts = [
        ta,
        ta + na * rho,
        ta + na * rho + nm * far,
        tb + nb * rho + nm * far,
        tb + nb * rho,
        tb,
    ];
    sec.cut(ctx, s, loop_with_arc(&pts, centre, rho, tm))
}

/// The corner of a straight edge between two planes as the section square to it sees it: the
/// section, the corner, and each face's direction away from the edge along it.
fn corner_of(s: &Brep, e: EdgeId) -> Result<(Section, Vec2, [Vec2; 2], [Vec2; 2])> {
    let faces: Vec<FaceId> = s
        .coedge_ids()
        .filter(|&c| s.coedge(c).edge == e)
        .map(|c| s.coedge_face(c))
        .collect();
    let [f, g] = faces[..] else {
        return Err(Error::InvalidInput(
            "a blended edge lies between two faces".into(),
        ));
    };
    let Some(Curve::Line(_)) = &s.edge(e).curve else {
        return Err(Error::Unsupported(
            "a section blend on an edge that is not straight".into(),
        ));
    };
    let ((_, na), (_, nb)) = (plane_of(s, f)?, plane_of(s, g)?);
    let sec = Section::new(s, &[na, nb])?;
    let p = s.vertex(s.edge(e).start).point;
    let corner = sec.point(p);
    let (na, nb) = (sec.dir(na), sec.dir(nb));
    // Along each face away from the edge: square to its normal, toward the other face's inside.
    let along = |n: Vec2, other: Vec2| {
        let d = Vec2::new(-n.y, n.x);
        if d.dot(other) < 0.0 { d } else { -d }
    };
    Ok((sec, corner, [along(na, nb), along(nb, na)], [na, nb]))
}

/// `s` with each of `edges`, a straight edge between planes or a ring edge ([`ring`]), blended by
/// the section `blend` gives from the tangent points `setback` along each face, the corner between
/// them: the region between the corner and the section is cut from a convex edge and added to a
/// concave one. A setback past a face is refused.
fn section_blend(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: &dyn Fn(f64) -> f64,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<Brep> {
    section_blend_by(
        ctx,
        s,
        edges,
        Setbacks::Chord(&|alpha, _| [setback(alpha); 2]),
        blend,
    )
}

/// The setbacks of a section blend along its edge's two faces, in the order the edge's coedges
/// come, from the angle between the faces and the faces themselves.
#[derive(Clone, Copy)]
enum Setbacks<'a> {
    Chord(&'a dyn Fn(f64, [FaceId; 2]) -> [f64; 2]),
    G2 { offset: f64, center: f64 },
}

impl Setbacks<'_> {
    fn distances(self, alpha: f64, faces: [FaceId; 2]) -> [f64; 2] {
        match self {
            Self::Chord(back) => back(alpha, faces),
            Self::G2 { offset, .. } => [offset / (alpha / 2.).tan(); 2],
        }
    }
}

/// [`section_blend`] set back `setback(α, faces)` along each edge's two faces.
fn section_blend_by(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: Setbacks,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<Brep> {
    // Points along each edge, found again after each cut, which renumbers the solid.
    let marks: Vec<Point3> = edges
        .iter()
        .map(|&e| {
            let x = s.edge(e);
            x.curve.as_ref().map_or(s.vertex(x.start).point, |c| {
                c.eval(0.5 * (x.range.0 + x.range.1))
            })
        })
        .collect();
    let mut tools: Vec<SectionTool> = Vec::new();
    let mut marks_kept = Vec::new();
    for &p in &marks {
        ctx.poll()?;
        let tool = section_tool_ending(s, p, None, None, setback, blend)?;
        // An edge in the run of one already blended goes with it.
        if tools
            .iter()
            .all(|t| !t.run.edges.iter().any(|y| tool.run.edges.contains(y)))
        {
            tools.push(tool);
            marks_kept.push(p);
        }
    }
    let marks = marks_kept;
    // Each blend must keep to its faces: a setback past a face would leave something else.
    for tool in &tools {
        // Two planes through a ring's axis bound its arc's sector only while that is less than a
        // half turn; past it the faces are checked whole.
        let planes = if tool.sec.ring && !tool.clip && tool.sec.turn.abs() > PI {
            &[][..]
        } else {
            &tool.ends[..]
        };
        fit::fits(s, &tool.run, tool.faces, &tool.bands, planes)?;
    }
    // Blend faces that each take only the sliver along their edge, and come nowhere near each
    // other, are sewn in together.
    let pieces: Option<Vec<sewn::Piece>> = tools.iter().map(|t| t.piece(s)).collect();
    if let Some(out) = pieces.and_then(|pieces| sewn::sewn(s, pieces, BLEND)) {
        return Ok(out);
    }
    // Each tool ends on the planes its edge ended on in `s`: a cut before it may have put a
    // blend face where its edge now ends.
    let mut out = s.clone();
    for (p, tool) in marks.into_iter().zip(&tools) {
        ctx.poll()?;
        out = section_cut_ending(ctx, &out, p, None, Some(&tool.ends), setback, blend)?;
    }
    Ok(out)
}

/// The feature a section blend's tool and faces are named under until [`named_made`].
const BLEND: &str = "\u{1}blend";

/// The tool a section blend cuts from its edge: the edge, the section, the tool's loop on it,
/// the loop's corners, and the edge's corner and its two contacts on the section; the edge's two
/// faces and the part of each the blend takes; the run of edges it blends, and the planes the tool
/// ends on at the run's ends, each a point and its normal toward the edge ([`ends::ends_of`]), and
/// whether the tool is cut back to them (`clip`) or already ends on them.
struct SectionTool {
    edge: EdgeId,
    sec: Section,
    lp: ProfileLoop,
    held: Vec<Vec2>,
    sliver: [Vec2; 3],
    faces: [FaceId; 2],
    bands: [fit::Band; 2],
    run: ends::Run,
    ends: Vec<(Point3, Vec3)>,
    clip: bool,
    convex: bool,
}

impl SectionTool {
    /// The blend face this tool leaves, ready to sew where it takes only the sliver along its
    /// edge ([`sewn::piece`]).
    fn piece(&self, s: &Brep) -> Option<sewn::Piece> {
        let sec = &self.sec;
        if sec.ring || !self.convex {
            return None;
        }
        sewn::piece(
            s,
            self.edge,
            &sec.frame,
            sec.len,
            &self.lp,
            &self.held,
            self.sliver,
            BLEND,
        )
    }

    /// `s` less this tool at a convex edge, or with it at a concave one, ended on its planes.
    fn cut(&self, ctx: &Ctx, s: &Brep) -> Result<Brep> {
        let f = &self.sec.frame;
        let profile = Profile {
            loops: vec![self.lp.clone()],
        };
        let mut tool = if self.sec.ring {
            revolve(&profile, f, f.origin, f.y, self.sec.turn, BLEND)?
        } else {
            extrude(&profile, f, self.sec.len, BLEND)?
        };
        if self.clip {
            for &(p, n) in &self.ends {
                tool = boolean::twins::intersection_in(ctx, &tool, &half_space(&tool, p, n)?)?;
            }
        }
        // Cut from a convex edge, added to a concave one.
        if self.convex {
            boolean::twins::difference_in(ctx, s, &tool)
        } else {
            boolean::twins::union_in(ctx, s, &tool)
        }
    }
}

/// `s` with its straight edge through `mark`, between planes, blended as [`section_blend`] blends
/// one; with `from`, only from the plane through it square to the edge, on `mark`'s side.
fn section_cut(
    ctx: &Ctx,
    s: &Brep,
    mark: Point3,
    from: Option<Point3>,
    setback: &dyn Fn(f64) -> f64,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<Brep> {
    section_cut_ending(
        ctx,
        s,
        mark,
        from,
        None,
        Setbacks::Chord(&|alpha, _| [setback(alpha); 2]),
        blend,
    )
}

/// [`section_cut`] with its tool ended on the planes `ends` in place of those its edge ends on in
/// `s`.
fn section_cut_ending(
    ctx: &Ctx,
    s: &Brep,
    mark: Point3,
    from: Option<Point3>,
    ends: Option<&[(Point3, Vec3)]>,
    setback: Setbacks,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<Brep> {
    let tool = section_tool_ending(s, mark, from, ends, setback, blend)?;
    // Where the tool would take only the sliver along the edge, the blend face is sewn in.
    if from.is_none()
        && let Some(out) = tool.piece(s).and_then(|p| sewn::sewn(s, vec![p], BLEND))
    {
        return Ok(out);
    }
    tool.cut(ctx, s)
}

/// The tool [`section_cut`] cuts.
#[cfg(test)]
fn section_tool(
    s: &Brep,
    mark: Point3,
    from: Option<Point3>,
    setback: &dyn Fn(f64) -> f64,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<SectionTool> {
    section_tool_ending(
        s,
        mark,
        from,
        None,
        Setbacks::Chord(&|alpha, _| [setback(alpha); 2]),
        blend,
    )
}

/// [`section_tool`] ending on the planes `ends` where given, in place of those its edge ends on in
/// `s`.
fn section_tool_ending(
    s: &Brep,
    mark: Point3,
    from: Option<Point3>,
    ends: Option<&[(Point3, Vec3)]>,
    setback: Setbacks,
    blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
) -> Result<SectionTool> {
    let e = s
        .edge_ids()
        .filter_map(|e| {
            let x = s.edge(e);
            let c = x.curve.as_ref()?;
            let t = c.project(mark, x.range.0.min(x.range.1), x.range.0.max(x.range.1));
            Some((c.eval(t).dist(mark), e))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .filter(|x| x.0 <= 10.0 * tol::LINEAR)
        .map(|x| x.1)
        .ok_or_else(|| Error::InvalidInput("a blended edge is gone".into()))?;
    if let Some(Curve::Circle(_)) = &s.edge(e).curve {
        if from.is_some() {
            return Err(Error::Unsupported(
                "a section blend from part way along a ring edge".into(),
            ));
        }
        return ring::tool(s, e, ends, setback, blend);
    }
    let (mut sec, corner, mut along, _) = corner_of(s, e)?;
    // At a concave edge each face runs away from the edge to the outside of the other.
    let convex = variable::convex(s, e)?;
    if !convex {
        along = [-along[0], -along[1]];
    }
    if let Some(q) = from {
        let z = sec.frame.z;
        let ahead = (q - sec.frame.origin).dot(z);
        let back = if (mark - q).dot(z) > 0.0 {
            0.0
        } else {
            sec.len
        };
        sec.frame.origin += z * (ahead - back);
    }
    let faces = fit::faces_of(s, e)?;
    let d = setback.distances(along[0].dot(along[1]).clamp(-1.0, 1.0).acos(), faces);
    if !(d[0] > tol::LINEAR && d[1] > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a section blend's setbacks must be positive".into(),
        ));
    }
    let (ta, tb) = (corner + along[0] * d[0], corner + along[1] * d[1]);
    // The tool is the region the blend takes from a convex edge or adds to a concave one, and no
    // more: anything reaching past a convex edge's faces into the air would take whatever else of
    // the solid lies there.
    let pts: Vec<Vec2> = vec![ta, corner, tb];
    let mut segments: Vec<Segment> = pts
        .windows(2)
        .map(|w| Segment::Line { a: w[0], b: w[1] })
        .collect();
    segments.push(blend(tb, corner, ta));
    let mut ring: Vec<Vec2> = pts.to_vec();
    ring.push(segments.last().expect("a closing section").at(0.5));
    let twice: f64 = (0..ring.len())
        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
        .sum();
    if twice < 0.0 {
        for seg in &mut segments {
            seg.reverse();
        }
        segments.reverse();
    }
    let lp = ProfileLoop {
        segments: segments
            .into_iter()
            .enumerate()
            .map(|(i, seg)| named(seg, &format!("s{i}")))
            .collect(),
    };
    let mut held = pts.to_vec();
    held.push(corner);
    let at = s.vertex(s.edge(e).start).point;
    let band = |k: usize| fit::Band::Linear {
        o: at,
        dir: sec
            .frame
            .dir_to_world(Vec3::new(along[k].x, along[k].y, 0.0)),
        len: d[k],
    };
    let bands = [band(0), band(1)];
    // With `from`, the tool starts on its plane, and ends only at the edge's end past it.
    let z = sec.frame.z;
    let keep = |v: Point3| from.is_none_or(|q| (v - q).dot(z) * (mark - q).dot(z) > 0.0);
    let run = ends::run_of(s, e, faces);
    let ends = match ends {
        Some(given) => given.to_vec(),
        None => ends::ends_of(s, &run, faces, &keep)?,
    };
    Ok(SectionTool {
        edge: e,
        sec,
        lp,
        held,
        sliver: [corner, ta, tb],
        faces,
        bands,
        run,
        ends,
        clip: true,
        convex,
    })
}

/// `s` with each of `edges`, a straight edge between planes, rounded by a conic: the rational
/// quadratic arc from the point `setback` along one face through the edge's corner as apex to the
/// point `setback` along the other, its shoulder `rho` of the way from the chord's middle to the
/// corner (middle weight `rho/(1 − rho)`). The region between the corner and the arc is taken from
/// a convex edge and added to a concave one; an edge whose faces meet tangentially is refused.
///
/// An edge may also be a circle, whole or an arc, between faces turned about its axis: a
/// plane square to it, or a cylinder, cone, sphere or torus about it. The blend is then the
/// section turned about the axis. On a face whose section is a circle the setback is the chord
/// from the edge, and the apex is where the faces' tangents at the two contacts meet; a conic
/// that would leave such a face, or at a concave edge enter it, is refused. A setback that runs
/// past a face is refused.
///
/// Each blend ends on the flat face at each end of its edge, or of the run of edges that continue
/// it between the same two faces, so the rest of the solid along the same line or ring keeps its
/// edges; an edge that ends on a face that is not flat, or where more than three faces meet, is
/// refused.
pub fn fillet_conic(
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    rho: f64,
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_conic(&Ctx::NONE, s, edges, setback, rho, feature)
}

/// [`fillet_conic`] under `ctx`.
pub(in crate::blend) fn fillet_conic_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    (rho, measure): (f64, Measure),
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(
        fillet_conic_raw(ctx, s, edges, setback, rho, measure)?,
        feature,
    ))
}

fn fillet_conic_raw(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    rho: f64,
    measure: Measure,
) -> Result<Brep> {
    if !(rho > 0.0 && rho < 1.0) {
        return Err(Error::InvalidInput(
            "a conic's rho lies between 0 and 1".into(),
        ));
    }
    let w = rho / (1.0 - rho);
    if let Some(out) = upright::conic(s, edges, setback, w, BLEND) {
        return Ok(out);
    }
    // A face curved in the section is a sphere or a torus about a circular edge's axis, whose
    // section there is a circle of its radius: along it, the setback is an arc's chord.
    let bend = |f: FaceId| match &s.face(f).surface {
        Surface::Sphere(sphere) => Some(sphere.radius),
        Surface::Torus(torus) => Some(torus.minor),
        _ => None,
    };
    for &e in edges {
        for &c in s.edge_uses(e) {
            if let Some(radius) = bend(s.coedge_face(c)) {
                measure.chord(setback, radius)?;
            }
        }
    }
    let straight = |f: FaceId| match bend(f) {
        Some(radius) => measure.chord(setback, radius).unwrap_or(setback),
        None => setback,
    };
    section_blend_by(
        ctx,
        s,
        edges,
        Setbacks::Chord(&|_, faces| faces.map(straight)),
        &|a, apex, b| Segment::Bezier {
            ctrl: vec![a, apex, b],
            weights: vec![1.0, w, 1.0],
        },
    )
}

/// `s` with `edge`, an edge as [`fillet_conic`] takes, straight between planes or a ring,
/// rounded by a conic set back `along_first` on face `first`, one of the two it lies between, and
/// `along_other` on the other: the rational quadratic arc from one contact over the edge's corner
/// as apex to the other, its shoulder `rho` of the way from the chord's middle to the corner
/// (middle weight `rho/(1 − rho)`), as in [`fillet_conic`], which is this with the two setbacks
/// equal. With `rho = √2 − 1`, middle weight √2/2, the section is the affine image of a quarter
/// circle: at a square corner, the quarter ellipse with semi-axes `along_first` and `along_other`.
/// The region between the corner and the arc is taken from a convex edge and added to a concave
/// one. A setback past a face, or a face not the edge's, is refused, and the blend ends as
/// [`fillet_conic`]'s does.
pub fn fillet_conic_two_edges(
    s: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    rho: f64,
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_conic_two_edges(
        &Ctx::NONE,
        s,
        edge,
        first,
        along_first,
        along_other,
        rho,
        feature,
    )
}

/// [`fillet_conic_two_edges`] under `ctx`.
#[allow(clippy::too_many_arguments)]
pub(in crate::blend) fn fillet_conic_two_edges_in(
    ctx: &Ctx,
    s: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    rho: f64,
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(
        fillet_conic_two_edges_raw(ctx, s, edge, first, along_first, along_other, rho)?,
        feature,
    ))
}

fn fillet_conic_two_edges_raw(
    ctx: &Ctx,
    s: &Brep,
    edge: EdgeId,
    first: FaceId,
    along_first: f64,
    along_other: f64,
    rho: f64,
) -> Result<Brep> {
    if !(rho > 0.0 && rho < 1.0) {
        return Err(Error::InvalidInput(
            "a conic's rho lies between 0 and 1".into(),
        ));
    }
    if !fit::faces_of(s, edge)?.contains(&first) {
        return Err(Error::InvalidInput(
            "the face a conic's first setback lies on must be one of the edge's".into(),
        ));
    }
    let w = rho / (1.0 - rho);
    // The edge is blended in `s` itself, whose faces the setbacks are told.
    section_blend_by(
        ctx,
        s,
        &[edge],
        Setbacks::Chord(&|_, faces| {
            if faces[0] == first {
                [along_first, along_other]
            } else {
                [along_other, along_first]
            }
        }),
        &|a, apex, b| Segment::Bezier {
            ctrl: vec![a, apex, b],
            weights: vec![1.0, w, 1.0],
        },
    )
}

/// The weights `(α, β)` of a G^n section's legs at `t`, and their derivatives: `α = f·(1 − p₁)`,
/// `β = (1 − f)·p₂`, `f = t̄ⁿ⁺¹/(t̄ⁿ⁺¹ + tⁿ⁺¹)`, `p₁ = t/(1 − w + wt)`, `p₂ = t(1 − w)/(1 − wt)`.
fn gn_weights(order: u32, w: f64, t: f64) -> ([f64; 2], [f64; 2]) {
    let m = order as i32 + 1;
    let (s, u) = (1.0 - t, t);
    let (big_a, big_b) = (s.powi(m), u.powi(m));
    let (da, db) = (-(m as f64) * s.powi(m - 1), m as f64 * u.powi(m - 1));
    let sum = big_a + big_b;
    let f = big_a / sum;
    let df = (da * big_b - big_a * db) / (sum * sum);
    let (d1, d2) = (1.0 - w + w * t, 1.0 - w * t);
    let (p1, p2) = (t / d1, t * (1.0 - w) / d2);
    let (dp1, dp2) = ((1.0 - w) / (d1 * d1), (1.0 - w) / (d2 * d2));
    (
        [f * (1.0 - p1), (1.0 - f) * p2],
        [df * (1.0 - p1) - f * dp1, -df * p2 + (1.0 - f) * dp2],
    )
}

/// The radius of curvature at the middle of a G^n section of thumbweight `w` whose legs are `d`
/// long and meet at `alpha`: `d·(α'² + β'² + 2α'β' cos alpha)^(3/2) / (|α'β'' − α''β'| sin alpha)`
/// at `t = ½`, the second derivatives by a five-point difference of the exact first ones.
///
/// "Thumbweight" is this shape parameter's name in E. Hartmann, "Parametric Gⁿ blending of curves
/// and surfaces", The Visual Computer 17, 2001, pp. 1–13.
fn gn_center_radius(order: u32, w: f64, alpha: f64, d: f64) -> f64 {
    let t = 0.5;
    let (_, d1) = gn_weights(order, w, t);
    let h = 1e-3;
    let second = |k: usize| {
        let at = |s: f64| gn_weights(order, w, t + s * h).1[k];
        (at(-2.0) - 8.0 * at(-1.0) + 8.0 * at(1.0) - at(2.0)) / (12.0 * h)
    };
    let (a1, b1, a2, b2) = (d1[0], d1[1], second(0), second(1));
    let speed = a1 * a1 + b1 * b1 + 2.0 * a1 * b1 * alpha.cos();
    d * speed.powf(1.5) / ((a1 * b2 - a2 * b1).abs() * alpha.sin())
}

/// The share `∫ αβ' − α'β dt` of the triangle on its two legs that a G^n section of thumbweight
/// `w` takes off, by five-point Gauss on 256 panels.
fn gn_area_share(order: u32, w: f64) -> f64 {
    const X: [f64; 5] = [
        0.0,
        -0.538_469_310_105_683_1,
        0.538_469_310_105_683_1,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    const W: [f64; 5] = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let panels = 256;
    let h = 1.0 / panels as f64;
    let mut sum = 0.0;
    for k in 0..panels {
        let mid = (k as f64 + 0.5) * h;
        for (x, wt) in X.iter().zip(W) {
            let (v, d) = gn_weights(order, w, mid + 0.5 * h * x);
            sum += wt * 0.5 * h * (v[0] * d[1] - d[0] * v[1]);
        }
    }
    sum
}

/// The thumbweight at which a G^n section in a wedge of angle `alpha` takes off what the circle
/// tangent at the same contacts does, `(cot(α/2) − (π − α)/2) / (cot(α/2)·cos²(α/2))` of the
/// triangle: the share falls as `w` rises.
fn gn_equal_area_w(order: u32, alpha: f64) -> f64 {
    let c = 1.0 / (alpha / 2.0).tan();
    let target = (c - (PI - alpha) / 2.0) / (c * (alpha / 2.0).cos().powi(2));
    let (mut lo, mut hi) = (-1.0f64, 1.0 - 1e-9);
    while gn_area_share(order, lo) < target && lo > -1e12 {
        hi = lo;
        lo = 2.0 * lo - 1.0;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if gn_area_share(order, mid) > target {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo <= 1e-15 * (1.0 - lo) {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// The thumbweight at which a G^n section with legs `d` long meeting at `alpha` bends with radius
/// `center` at its middle: that radius falls from unbounded to zero as `w` rises to 1.
fn gn_center_w(order: u32, alpha: f64, d: f64, center: f64) -> f64 {
    let (mut lo, mut hi) = (-1.0f64, 1.0 - 1e-9);
    while gn_center_radius(order, lo, alpha, d) < center && lo > -1e12 {
        hi = lo;
        lo = 2.0 * lo - 1.0;
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if gn_center_radius(order, mid, alpha, d) > center {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo <= 1e-15 * (1.0 - lo) {
            break;
        }
    }
    0.5 * (lo + hi)
}

/// The order-2 section of thumbweight `w` from `a` to `b` on the legs from `apex`, exactly: with
/// `s = 1 − t`, `α = (1 − w)s⁴(1 − wt)/D` and `β = (1 − w)t⁴(1 − w + wt)/D` over
/// `D = (s³ + t³)(1 − w + wt)(1 − wt)`, a rational quintic whose weights are D's Bernstein
/// coefficients, positive for `w < 1`.
fn g2_section(a: Vec2, apex: Vec2, b: Vec2, w: f64) -> Segment {
    let den = |t: f64| {
        let s = 1.0 - t;
        (s.powi(3) + t.powi(3)) * (1.0 - w + w * t) * (1.0 - w * t)
    };
    let (wa, wb) = (a - apex, b - apex);
    let num = |t: f64| {
        let s = 1.0 - t;
        let al = (1.0 - w) * s.powi(4) * (1.0 - w * t);
        let be = (1.0 - w) * t.powi(4) * (1.0 - w + w * t);
        apex * den(t) + wa * al + wb * be
    };
    // Bernstein coefficients of the three quintics, from their values at six points.
    let ts: Vec<f64> = (0..6).map(|k| k as f64 / 5.0).collect();
    let binom = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
    let mut m = vec![0.0; 36];
    for (r, &t) in ts.iter().enumerate() {
        for (i, c) in binom.iter().enumerate() {
            m[r * 6 + i] = c * t.powi(i as i32) * (1.0 - t).powi(5 - i as i32);
        }
    }
    let mut rhs = vec![0.0; 18];
    for (r, &t) in ts.iter().enumerate() {
        let (p, d) = (num(t), den(t));
        rhs[r * 3] = p.x;
        rhs[r * 3 + 1] = p.y;
        rhs[r * 3 + 2] = d;
    }
    let x = crate::numeric::solve_dense(m, rhs, 6, 3).expect("the Bernstein matrix is invertible");
    let (ctrl, weights) = (0..6)
        .map(|i| {
            let wgt = x[i * 3 + 2];
            (Vec2::new(x[i * 3] / wgt, x[i * 3 + 1] / wgt), wgt)
        })
        .unzip();
    Segment::Bezier { ctrl, weights }
}

/// `s` with each of `edges`, a straight edge between planes, rounded by the curvature-continuous
/// section of order 2 between the points a ball of radius `offset` touches, its thumbweight such
/// that it bends with radius `center` at its middle. The region between the corner and the section
/// is taken from a convex edge and added to a concave one.
///
/// An edge may also be a circle, whole or an arc, between a plane square to its axis and a
/// cylinder or cone about it, or two such: the blend is then the section turned about the axis.
/// For a circular trace of a sphere or torus, a quintic shares the sizing
/// ball's contacts and each trace's curvature there. A setback that runs
/// past a face is refused. Each blend ends as [`fillet_conic`]'s does.
pub fn fillet_g2(
    s: &Brep,
    edges: &[EdgeId],
    offset: f64,
    center: f64,
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_g2(&Ctx::NONE, s, edges, offset, center, feature)
}

/// [`fillet_g2`] under `ctx`.
pub(in crate::blend) fn fillet_g2_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    offset: f64,
    center: f64,
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(
        fillet_g2_raw(ctx, s, edges, offset, center)?,
        feature,
    ))
}

fn fillet_g2_raw(ctx: &Ctx, s: &Brep, edges: &[EdgeId], offset: f64, center: f64) -> Result<Brep> {
    if !(offset > tol::LINEAR && center > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a G2 fillet's sizes must be positive".into(),
        ));
    }
    section_blend_by(
        ctx,
        s,
        edges,
        Setbacks::G2 { offset, center },
        &|a, apex, b| {
            let (da, db) = (a - apex, b - apex);
            let alpha = (da.dot(db) / (da.norm() * db.norm()))
                .clamp(-1.0, 1.0)
                .acos();
            let w = gn_center_w(2, alpha, da.norm(), center);
            g2_section(a, apex, b, w)
        },
    )
}

/// `s` with each of `edges` rounded by a section the caller gives as a Bézier curve: the points
/// `setback` along each face from the edge are its contacts `a` and `b`, the edge's corner, where
/// the faces' traces meet, is the apex, and each control point `(u, v)` of `ctrl` stands for
/// `apex + u·(a − apex) + v·(b − apex)`, weighted by the same entry of `weights`. So `(1, 0)` is
/// `a`, `(0, 0)` the apex and `(0, 1)` is `b`, whatever the angle between the faces. The curve runs
/// from `a` to `b` tangent to each face: its second control point lies on the leg to `a` and its
/// last but one on the leg to `b`. With three points it is [`fillet_conic`]'s conic; the polynomial
/// quartic `(1, 0), (½, 0), (0, 0), (0, ½), (0, 1)`, every weight 1, leaves both faces with no
/// curvature, and on a square corner bends with curvature `3/(√2·setback)` at its middle and cuts
/// off `setback²/10` of the section.
///
/// The section must be its own mirror image across the corner's bisector, control point `i`
/// being control point `n − 1 − i` with `u` and `v` exchanged and the same weight, so that which
/// face is which does not matter; and every control point must lie in the triangle of the
/// contacts and the apex, `u, v ≥ 0` and `u + v ≤ 1`, so the curve does too. The region between
/// the corner and the curve is taken from a convex edge and added to a concave one. The edges it
/// takes and how each blend ends are as for [`fillet_g2`].
pub fn fillet_section(
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    ctrl: &[Vec2],
    weights: &[f64],
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_section(&Ctx::NONE, s, edges, setback, ctrl, weights, feature)
}

/// [`fillet_section`] under `ctx`.
pub(in crate::blend) fn fillet_section_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    setback: f64,
    ctrl: &[Vec2],
    weights: &[f64],
    feature: &str,
) -> Result<Brep> {
    given_section(setback, ctrl, weights)?;
    let raw = section_blend(ctx, s, edges, &|_| setback, &|a, apex, b| Segment::Bezier {
        ctrl: ctrl
            .iter()
            .map(|p| apex + (a - apex) * p.x + (b - apex) * p.y)
            .collect(),
        weights: weights.to_vec(),
    })?;
    Ok(named_made(raw, feature))
}

/// `Err` naming what is wrong with a section [`fillet_section`] is given.
pub(super) fn given_section(setback: f64, ctrl: &[Vec2], weights: &[f64]) -> Result<()> {
    let refuse = |why: &str| {
        Err(Error::InvalidInput(format!(
            "a fillet's given section {why}"
        )))
    };
    // Control points are given in units of the legs, so a hair is a tiny fraction of one.
    const HAIR: f64 = 1e-12;
    let n = ctrl.len();
    if !(setback > tol::LINEAR && setback.is_finite()) {
        return refuse("needs a positive setback");
    }
    if !(3..=crate::geom::MAX_NURBS_DEGREE + 1).contains(&n) {
        return refuse(&format!(
            "has {n} control points; it takes 3 to {}",
            crate::geom::MAX_NURBS_DEGREE + 1
        ));
    }
    if weights.len() != n {
        return refuse("needs one weight per control point");
    }
    if ctrl.iter().any(|p| !(p.x.is_finite() && p.y.is_finite()))
        || weights.iter().any(|w| !(w.is_finite() && *w > 0.0))
    {
        return refuse("needs finite control points and positive weights");
    }
    let at = |p: Vec2, u: f64, v: f64| (p.x - u).abs() <= HAIR && (p.y - v).abs() <= HAIR;
    if !at(ctrl[0], 1.0, 0.0) || !at(ctrl[n - 1], 0.0, 1.0) {
        return refuse("must start at (1, 0) and end at (0, 1), the two contacts");
    }
    if ctrl[1].y.abs() > HAIR || ctrl[1].x > 1.0 - HAIR {
        return refuse("must leave its first contact along the face, (u, 0) with u below 1");
    }
    let mirrored = (0..n).all(|i| {
        let (p, q) = (ctrl[i], ctrl[n - 1 - i]);
        (p.x - q.y).abs() <= HAIR
            && (p.y - q.x).abs() <= HAIR
            && (weights[i] - weights[n - 1 - i]).abs() <= HAIR * weights[i]
    });
    if !mirrored {
        return refuse("must be its own mirror image across the corner's bisector");
    }
    if ctrl
        .iter()
        .any(|p| p.x < -HAIR || p.y < -HAIR || p.x + p.y > 1.0 + HAIR)
    {
        return refuse("must keep its control points in the triangle of its contacts and corner");
    }
    Ok(())
}

/// `s` with the chain of the edge `e` rounded by rolling a ball along it, whose radius runs evenly
/// with length along the chain, from `r_from` at the end nearest `from` to `r_to` at the other.
/// The chain is the one a fillet rounds: the edge and every edge it runs on into. Each ball stands
/// abreast of the point of the chain that sizes it, its centre in the plane square to the chain
/// there, the radius from both faces, and touches each face at the foot of its centre. A closed
/// chain has no end for the radius to run between: its radii must be equal, and its round is the
/// fillet's.
///
/// On a straight convex edge between two planes that runs on into no other, the balls' centres run
/// along a line, their radius growing evenly along it, so their envelope is a right circular cone
/// about that line, tangent to each plane along the line of the balls' feet: the corner wedge less
/// that cone is cut away. Elsewhere the balls' arcs between their feet are swept along the chain
/// and fitted. Where the radius varies, the round's section square to the edge is not a circle;
/// [`fillet_variable_section`] makes the round whose sections are.
pub fn fillet_variable(
    s: &Brep,
    e: EdgeId,
    from: Point3,
    r_from: f64,
    r_to: f64,
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_variable(&Ctx::NONE, s, e, from, r_from, r_to, feature)
}

/// [`fillet_variable`] under `ctx`, the radius running with the chain's length as `law` says.
#[allow(clippy::too_many_arguments)]
pub(in crate::blend) fn fillet_variable_in(
    ctx: &Ctx,
    s: &Brep,
    e: EdgeId,
    from: Point3,
    r_from: f64,
    r_to: f64,
    (law, fallback): (Law, Fallback),
    feature: &str,
) -> Result<Brep> {
    // A closed edge has no end for the radius to change between: with its two radii one, the
    // round is the fillet of that radius.
    let x = s.edge(e);
    if x.start == x.end && x.curve.is_some() {
        if (r_from - r_to).abs() > tol::LINEAR {
            return Err(Error::InvalidInput(format!(
                "a variable fillet on a closed edge, which has no end for its radius to run \
                 from {r_from} to {r_to} between"
            )));
        }
        return crate::blend::fillet_edges_falling(ctx, s, &[e], r_from, fallback, feature);
    }
    // On a straight convex edge between two planes that runs on into no other, the balls'
    // envelope is a cone where their radius runs evenly, made exactly. Elsewhere the ball rolls, standing abreast of the point of
    // the chain that sizes it, as it does on that edge too.
    let plane =
        |c: crate::topo::CoedgeId| matches!(s.face(s.coedge_face(c)).surface, Surface::Plane(_));
    let chain = crate::blend::rolling::variable_chain(s, e)?;
    let cone = matches!(x.curve, Some(Curve::Line(_)))
        && s.edge_uses(e).iter().all(|&c| plane(c))
        && variable::convex(s, e).unwrap_or(false)
        && chain.len() == 1
        && law == Law::Linear;
    // The cone runs straight on past a rim of its faces, and rides none: asked to refuse where
    // its ball cannot ride one, it cannot say.
    if cone && fallback == Fallback::Refuse {
        let kind = crate::blend::Kind::Fillet {
            radius: r_from.max(r_to),
        };
        let (rims, left) = crate::blend::rims_passed(s, &[(&chain[0], kind)]);
        if !rims.is_empty() || left {
            return Err(Error::Unsupported(
                "blend setting fallback: refuse, where a round whose radius varies along a \
                 straight edge between planes passes a rim"
                    .into(),
            ));
        }
    }
    if !cone {
        return crate::blend::rolling::round_variable_along(
            ctx,
            s,
            chain,
            from,
            [r_from, r_to],
            (law, fallback),
            feature,
        );
    }
    Ok(named_made(
        fillet_variable_raw(ctx, s, e, from, r_from, r_to)?,
        feature,
    ))
}

fn fillet_variable_raw(
    ctx: &Ctx,
    s: &Brep,
    e: EdgeId,
    from: Point3,
    r_from: f64,
    r_to: f64,
) -> Result<Brep> {
    if !(r_from > tol::LINEAR && r_to > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a fillet's radii must be positive".into(),
        ));
    }
    let x = s.edge(e);
    let (mut p0, mut p1) = (s.vertex(x.start).point, s.vertex(x.end).point);
    if p1.dist(from) < p0.dist(from) {
        std::mem::swap(&mut p0, &mut p1);
    }
    let (sec, _, along, normals) = corner_of(s, e)?;
    if !variable::convex(s, e)? {
        return Err(Error::Unsupported(
            "a variable fillet on a concave edge".into(),
        ));
    }
    let len = p0.dist(p1);
    let dir = (p1 - p0) * (1.0 / len);
    let alpha = along[0].dot(along[1]).clamp(-1.0, 1.0).acos();
    let half = alpha / 2.0;
    // The section's 2-D directions back in space.
    let world = |v: Vec2| sec.frame.dir_to_world(Vec3::new(v.x, v.y, 0.0));
    let (ua, ub) = (world(along[0]), world(along[1]));
    let bis = (ua + ub)
        .unit()
        .ok_or_else(|| Error::InvalidInput("a flat edge".into()))?;
    // The faces must hold each ball's feet, `r / tan(α/2)` out along them, all along the edge.
    for (p, r) in [(p0, r_from), (p1, r_to)] {
        for (u, k) in [(ua, 0usize), (ub, 1usize)] {
            let at = p + dir * (if p == p0 { 1e-6 } else { -1e-6 } * len) + u * (r / half.tan());
            let holds = crate::measure::face_at(s, at).is_some_and(|(f, d)| {
                d <= 10.0 * tol::LINEAR && {
                    let n = s.face(f).surface.normal(0.0, 0.0);
                    let n = if s.face(f).reversed { -n } else { n };
                    (sec.dir(n) - normals[k]).norm() <= 1e-6
                }
            });
            if !holds {
                return Err(Error::InvalidInput(
                    "a variable fillet whose ball does not fit on its faces".into(),
                ));
            }
        }
    }
    // Centres `r / sin(α/2)` along the bisector from the edge; along that line the radius grows
    // by σ per unit, and the cone's radius at axial L is cos θ·(r₀ + σ(L + σ r₀)/(1 − σ²)).
    let c0 = p0 + bis * (r_from / half.sin());
    let c1 = p1 + bis * (r_to / half.sin());
    let span = c0.dist(c1);
    let axis = (c1 - c0) * (1.0 / span);
    let sigma = (r_to - r_from) / span;
    if sigma.abs() >= 1.0 {
        return Err(Error::InvalidInput(
            "a fillet's radius may not grow faster than its edge".into(),
        ));
    }
    let cos = (1.0 - sigma * sigma).sqrt();
    let rho = |l: f64| cos * (r_from + sigma * (l + sigma * r_from) / (1.0 - sigma * sigma));
    // The two lines of feet are mirror images meeting where the radius would reach nought, so they
    // lie in one plane. Keep only the wedge between that plane, the walls and the two ends.
    let (d0, d1) = (r_from / half.tan(), r_to / half.tan());
    let (qa0, qa1, qb0) = (p0 + ua * d0, p1 + ua * d1, p0 + ub * d0);
    let mut n = (qa1 - qa0)
        .cross(qb0 - qa0)
        .unit()
        .ok_or_else(|| Error::InvalidInput("a fillet with no width".into()))?;
    if n.dot(p0 - qa0) < 0.0 {
        n = -n;
    }
    let feet = [(qa0 + qa1) * 0.5, (qb0 + p1 + ub * d1) * 0.5];
    let wedge = variable_wedge(ctx, s, e, feet, n)?;
    // An oblique end can run well past its vertex. Span the whole wedge along the cone's
    // axis, stopping short of the apex where the radius reaches nought.
    let (lo, hi) = measure::extent(&wedge, axis);
    let (lo, hi) = (lo - c0.dot(axis), hi - c0.dot(axis));
    let margin = 2.0 * r_from.max(r_to);
    let (mut la, mut lb) = (lo - margin, hi + margin);
    if sigma > 0.0 {
        la = la.max(0.5 * (lo - r_from / sigma));
    } else if sigma < 0.0 {
        lb = lb.min(0.5 * (hi - r_from / sigma));
    }
    let (ra, rb) = (rho(la), rho(lb));
    if ra <= 0.0 || rb <= 0.0 {
        return Err(Error::Unsupported(
            "a variable fillet's cone reaches its apex".into(),
        ));
    }
    let meridian = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                named(
                    Segment::Line {
                        a: Vec2::new(0.0, la),
                        b: Vec2::new(ra, la),
                    },
                    "bottom",
                ),
                named(
                    Segment::Line {
                        a: Vec2::new(ra, la),
                        b: Vec2::new(rb, lb),
                    },
                    "side",
                ),
                named(
                    Segment::Line {
                        a: Vec2::new(rb, lb),
                        b: Vec2::new(0.0, lb),
                    },
                    "top",
                ),
                named(
                    Segment::Line {
                        a: Vec2::new(0.0, lb),
                        b: Vec2::new(0.0, la),
                    },
                    "axis",
                ),
            ],
        }],
    };
    let f = Frame::from_axis(c0, axis)?;
    let cone = revolve(
        &meridian,
        &Frame::new(c0, -f.y, f.x)?,
        c0,
        f.z,
        TAU,
        "\u{1}ball",
    )?;
    let tool = boolean::twins::difference_in(ctx, &wedge, &cone)?;
    boolean::twins::difference_in(ctx, s, &tool)
}

/// The part of the half-space through the two contact lines on the inside of both walls,
/// stopped at the faces at the ends of `e`. Only this wedge can lose material to the round.
fn variable_wedge(ctx: &Ctx, s: &Brep, e: EdgeId, feet: [Point3; 2], n: Vec3) -> Result<Brep> {
    let x = s.edge(e);
    let (a, b) = (s.vertex(x.start).point, s.vertex(x.end).point);
    let mid = (a + b) * 0.5;
    let faces = fit::faces_of(s, e)?;
    let mut wedge = half_space(s, feet[0], n)?;
    for f in faces {
        let (p, outward) = plane_of(s, f)?;
        wedge = boolean::twins::intersection_in(ctx, &wedge, &half_space(s, p, -outward)?)?;
    }
    let mut open = Vec::new();
    for v in [x.start, x.end] {
        if let Ok((p, keep, _)) = ends::end_plane(s, v, faces, mid) {
            wedge = boolean::twins::intersection_in(ctx, &wedge, &half_space(s, p, keep)?)?;
        } else {
            open.push(s.vertex(v).point);
        }
    }
    if open.is_empty() {
        return Ok(wedge);
    }
    // A curved face or several planes at an end: let the body trim the wedge and keep only the
    // pieces on this edge and on the contact lines abreast of it. One that meets the edge's line
    // again past an end, or that meets the body past an end it trims on a face other than the
    // edge's two that faces sideways or back rather than on, as an end wall does, has run on under
    // a post or a slot, where no round goes.
    let cut = boolean::twins::intersection_in(ctx, &wedge, s)?;
    let mut kept: Option<Brep> = None;
    for id in cut.solid_ids() {
        for (part, _) in boolean::outer_parts(&cut, id)? {
            let holds =
                |&p: &Point3| measure::edge_at(&part, p).is_some_and(|(_, d)| d <= tol::LINEAR);
            if ![mid, feet[0], feet[1]].iter().any(holds) {
                continue;
            }
            let runs_on = part.vertex_ids().any(|v| {
                let p = part.vertex(v).point;
                (p - a).cross(b - a).norm() <= tol::LINEAR * a.dist(b)
                    && p.dist(mid) > 0.5 * a.dist(b) + tol::LINEAR
            });
            let behind = open
                .iter()
                .any(|&end| behind_a_face(s, &part, faces, mid, end));
            if runs_on || behind {
                return Err(Error::Unsupported(
                    "a variable fillet whose cut runs on past the end of its edge".into(),
                ));
            }
            kept = Some(match kept {
                Some(k) => boolean::twins::union_in(ctx, &k, &part)?,
                None => part,
            });
        }
    }
    kept.ok_or_else(|| Error::Unsupported("a variable fillet with no wedge on its edge".into()))
}

/// Whether `part` meets `s` past `end`, the end of an edge between `faces` whose middle is
/// `mid`, on a face other than those two where it faces sideways or back toward the edge.
fn behind_a_face(s: &Brep, part: &Brep, faces: [FaceId; 2], mid: Point3, end: Point3) -> bool {
    let Some(on) = (end - mid).unit() else {
        return false;
    };
    part.face_ids().any(|f| {
        measure::face_samples(part, f, 6)
            .into_iter()
            .any(|(p, outward)| {
                (p - end).dot(on) > tol::LINEAR
                    && outward.dot(on) <= tol::ANGULAR
                    && measure::face_at(s, p)
                        .is_some_and(|(g, d)| d <= tol::LINEAR && !faces.contains(&g))
            })
    })
}

/// `s` with each of `edges` rounded at its own radius, each edge with its tangent chain. Where
/// three rounds of different radii meet at a corner of three planes the corner is closed without
/// a crease (`uneven`). Where two rounds of radii `ra < rb` meet across an upright of the
/// other convexity, the corner takes the miter at `ra` and the edge of `rb` runs on at `rb`
/// beside it. Across an upright of the same convexity the rounds trim each other. The concave
/// rounds are made first, and the convex ones run on around them.
pub fn fillet_radii(s: &Brep, edges: &[(EdgeId, f64)], feature: &str) -> Result<Brep> {
    super::twins::fillet_radii(&Ctx::NONE, s, edges, feature)
}

/// [`fillet_radii`] under `ctx`.
pub(in crate::blend) fn fillet_radii_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[(EdgeId, f64)],
    fallback: Fallback,
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(
        fillet_radii_falling(ctx, s, edges, fallback)?,
        feature,
    ))
}

pub(super) fn check_radii(s: &Brep, edges: &[(EdgeId, f64)]) -> Result<()> {
    // Where rounds of different radii meet, each runs its radius along the other's edge.
    let length = |e: EdgeId| {
        let x = s.edge(e);
        x.curve
            .as_ref()
            .map_or(0.0, |c| crate::topo::radial::length(c, x.range))
    };
    let ends = |e: EdgeId| [s.edge(e).start, s.edge(e).end];
    for &(a, ra) in edges {
        for &(b, rb) in edges {
            let meet = ends(a).iter().any(|v| ends(b).contains(v));
            if a != b && ra != rb && meet && ra > length(b) + tol::LINEAR {
                return Err(Error::InvalidInput(format!(
                    "a round of {ra} runs past the end of an edge {} long at a corner",
                    length(b)
                )));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
fn fillet_radii_raw(ctx: &Ctx, s: &Brep, edges: &[(EdgeId, f64)]) -> Result<Brep> {
    fillet_radii_falling(ctx, s, edges, Fallback::Cut)
}

fn fillet_radii_falling(
    ctx: &Ctx,
    s: &Brep,
    edges: &[(EdgeId, f64)],
    fallback: Fallback,
) -> Result<Brep> {
    check_radii(s, edges)?;
    if let Ok(Some(smooth)) = uneven::rounded(s, edges) {
        return Ok(smooth);
    }
    if edges.is_empty() {
        return Err(Error::InvalidInput("no edges to round".into()));
    }
    let convex = |e: EdgeId| {
        s.coedge_ids()
            .find(|&c| s.coedge(c).edge == e)
            .and_then(|c| super::run::convex(s, c))
            .unwrap_or(true)
    };
    let (outer, inner): (Vec<_>, Vec<_>) = edges.iter().copied().partition(|e| convex(e.0));
    // The concave rounds first, as one call blends them: the convex ones then run on round them.
    let filled = concave_radii(ctx, s, &inner, fallback)?;
    if outer.is_empty() {
        return Ok(filled);
    }
    // A convex edge is found again in the filled solid by its middle, which no fill reaches: a
    // fill lies on the far side of the concave edge's faces from the convex edge's material.
    let outer = if inner.is_empty() {
        outer
    } else {
        outer
            .iter()
            .map(|&(e, r)| {
                let x = s.edge(e);
                let curve = x.curve.as_ref().ok_or_else(|| {
                    Error::InvalidInput("a round along an edge with no curve".into())
                })?;
                let middle = curve.eval(0.5 * (x.range.0 + x.range.1));
                let (found, _) = measure::edge_at(&filled, middle).ok_or_else(|| {
                    Error::Unsupported(
                        "rounds of different radii where a concave round covers a convex edge's \
                         middle"
                            .into(),
                    )
                })?;
                Ok((found, r))
            })
            .collect::<Result<Vec<_>>>()?
    };
    let mut radii: Vec<f64> = outer.iter().map(|e| e.1).collect();
    radii.sort_by(|a, b| b.total_cmp(a));
    radii.dedup();
    // At the inside corner of an L, cutting the two strips separately misses the
    // square beyond both ends. Include the larger edge in the smaller cut there:
    // the larger cut already removes that strip, leaving just the miter to add.
    // At an outside corner the cuts already overlap and trim each other.
    let mut also = Vec::new();
    if radii.len() > 1 {
        let ids: Vec<_> = outer.iter().map(|e| e.0).collect();
        let picked = super::Edges::Ids(&ids).selected(&filled)?;
        for (v, at) in super::picked_at_vertices(&filled, &picked) {
            let [i, j] = at[..] else { continue };
            let (a, b) = (outer[i], outer[j]);
            if a.1 != b.1 && super::bend_between(&filled, &picked, (i, j), v) == Some(false) {
                also.push(if a.1 < b.1 { (b.0, a.1) } else { (a.0, b.1) });
            }
        }
    }
    let mut out: Option<Brep> = None;
    for r in radii {
        ctx.poll()?;
        let these: Vec<EdgeId> = outer
            .iter()
            .filter(|&&(edge, radius)| radius == r || also.contains(&(edge, r)))
            .map(|e| e.0)
            .collect();
        let round = super::fillet_edges_falling(ctx, &filled, &these, r, fallback, "\u{1}fil")?;
        out = Some(match out {
            None => round,
            Some(o) => boolean::twins::intersection_in(ctx, &o, &round)?,
        });
    }
    Ok(out.expect("a convex edge"))
}

/// `s` with each concave edge of `edges` rounded at its own radius, or `s` where there are none.
/// A concave round adds a fill to the solid, and a ball of a smaller radius fills less of the same
/// edge, so the result is the union, over each radius `r` named, of `s` with every edge named at
/// `r` or more rounded at `r`. Along an edge alone that is its own round; where edges of radii
/// `ra < rb` meet, it is their corner rounded at `ra` and the edge of `rb` running on at `rb`
/// to where its round ends as an edge's alone does.
fn concave_radii(ctx: &Ctx, s: &Brep, edges: &[(EdgeId, f64)], fallback: Fallback) -> Result<Brep> {
    let mut radii: Vec<f64> = edges.iter().map(|e| e.1).collect();
    radii.sort_by(|a, b| a.total_cmp(b));
    radii.dedup();
    let mut out: Option<Brep> = None;
    for r in radii {
        ctx.poll()?;
        let these: Vec<EdgeId> = edges.iter().filter(|e| e.1 >= r).map(|e| e.0).collect();
        let round = super::fillet_edges_falling(ctx, s, &these, r, fallback, "\u{1}fil")?;
        out = Some(match out {
            None => round,
            Some(o) => boolean::twins::union_in(ctx, &o, &round)?,
        });
    }
    Ok(out.unwrap_or_else(|| s.clone()))
}

/// `s` with each of `edges` chamfered at its own distance, each edge with its tangent chain: each
/// distance's chamfer cut from `s` itself and the cuts taken together, so a larger chamfer never
/// takes away an edge a smaller one names.
pub fn chamfer_distances(s: &Brep, edges: &[(EdgeId, f64)], feature: &str) -> Result<Brep> {
    super::twins::chamfer_distances(&Ctx::NONE, s, edges, feature)
}

/// [`chamfer_distances`] under `ctx`.
pub(in crate::blend) fn chamfer_distances_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[(EdgeId, f64)],
    feature: &str,
) -> Result<Brep> {
    Ok(named_made(chamfer_distances_raw(ctx, s, edges)?, feature))
}

fn chamfer_distances_raw(ctx: &Ctx, s: &Brep, edges: &[(EdgeId, f64)]) -> Result<Brep> {
    // On a convex polyhedron each chamfer is a cut by its bevel plane, and all of them the
    // polyhedron of the faces' and bevels' planes.
    if let Some(out) = convex::chamfered(s, edges, "\u{1}cha") {
        return Ok(out);
    }
    let mut sizes: Vec<f64> = edges.iter().map(|e| e.1).collect();
    sizes.sort_by(|a, b| b.total_cmp(a));
    sizes.dedup();
    let mut out: Option<Brep> = None;
    for d in sizes {
        ctx.poll()?;
        let these: Vec<EdgeId> = edges.iter().filter(|e| e.1 == d).map(|e| e.0).collect();
        let cut = super::chamfer_edges_in(ctx, s, &these, d, "\u{1}cha")?;
        out = Some(match out {
            None => cut,
            Some(o) => boolean::twins::intersection_in(ctx, &o, &cut)?,
        });
    }
    out.ok_or_else(|| Error::InvalidInput("no edges to chamfer".into()))
}

/// Round the selected edges at `radius`. Where no three selected edges
/// meet this is an ordinary fillet. At a corner of three square planes, each round is
/// held whole until `setback` from the corner and the corner between them a patch tangent to
/// them all.
///
/// In the corner's own axes, the distances `u, v, w` in from its faces, a round's ball has its
/// centre on the lines `r` in from two faces. Set back, the centres near the corner lie on the
/// sphere about `(s, s, s)` through each line's point `s` along it, `√2·(s − r)` in radius, which
/// meets each line there tangentially; where the sphere passes beneath a face the centres run
/// along its circle `r` above that face. The patch the ball sweeps is that sphere grown by `r`, the
/// solid `P` it cuts from the corner's wedge, with `P`'s rims rounded at `r`: tori, each tangent
/// to its face and to the sphere. Within the cube of side `s` at the corner that rounded `P` is the
/// solid; outside it the three rounds are.
pub fn fillet_setback(
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
    feature: &str,
) -> Result<Brep> {
    super::twins::fillet_setback(&Ctx::NONE, s, edges, radius, setback, feature)
}

/// [`fillet_setback`] under `ctx`.
pub(in crate::blend) fn fillet_setback_in(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    (setback, fallback): (f64, Fallback),
    feature: &str,
) -> Result<Brep> {
    if !(radius > 0.0 && setback > radius) {
        return Err(Error::InvalidInput(
            "a corner set back no further than its radius".into(),
        ));
    }
    // Count distinct named edges, before following tangent chains. A
    // closed edge contributes only once at its seam.
    let named: std::collections::BTreeSet<_> = edges.iter().copied().collect();
    let mut degree = std::collections::BTreeMap::new();
    for id in s.edge_ids().filter(|id| named.contains(id)) {
        let e = s.edge(id);
        *degree.entry(e.start).or_insert(0) += 1;
        if e.end != e.start {
            *degree.entry(e.end).or_insert(0) += 1;
        }
    }
    if degree.values().all(|&n| n < 3) {
        return super::fillet_edges_falling(ctx, s, edges, radius, fallback, feature);
    }
    Ok(named_made(
        fillet_setback_falling(ctx, s, edges, radius, setback, fallback)?,
        feature,
    ))
}

#[cfg(test)]
fn fillet_setback_raw(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
) -> Result<Brep> {
    fillet_setback_falling(ctx, s, edges, radius, setback, Fallback::Cut)
}

fn fillet_setback_falling(
    ctx: &Ctx,
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
    fallback: Fallback,
) -> Result<Brep> {
    let (r, d) = (radius, setback);
    let (at, a) = square_corner(s, edges, r, d)?;
    let cube = |size: f64| corner_cube(at, &a, size);
    let centre = at + (a[0] + a[1] + a[2]) * d;
    let big = std::f64::consts::SQRT_2 * (d - r) + r;
    let ball = {
        // Poles across the corner's diagonal and the seam on its far side keep both off the patch
        // and the rims: each rim lies `d` beneath a face, further than √½·big from the centre.
        let axis = Frame::new(centre, a[0] - a[1], a[0] + a[1] + a[2])?;
        let skin = Segment::Arc {
            center: Vec2::ZERO,
            radius: big,
            start: -PI / 2.0,
            sweep: PI,
        };
        let line = Segment::Line {
            a: Vec2::new(0.0, big),
            b: Vec2::new(0.0, -big),
        };
        let half = Profile {
            loops: vec![ProfileLoop {
                segments: vec![named(skin, "ball"), named(line, "axis")],
            }],
        };
        revolve(
            &half,
            &Frame::new(centre, -axis.y, axis.x)?,
            centre,
            axis.z,
            TAU,
            "set",
        )?
    };
    let wedge = boolean::twins::intersection_in(ctx, &ball, &cube(d + big + 1.0)?)?;
    let faces_of = |e: EdgeId| {
        let mut f: Vec<FaceId> = wedge
            .coedge_ids()
            .filter(|&c| wedge.coedge(c).edge == e)
            .map(|c| wedge.coedge_face(c))
            .collect();
        f.dedup();
        f.len()
    };
    let rims: Vec<EdgeId> = wedge
        .edge_ids()
        .filter(|&e| !wedge.edge(e).is_degenerate() && faces_of(e) == 2)
        .collect();
    let patch = super::fillet_edges_in(ctx, &wedge, &rims, r, "set")?;
    let rounds = super::fillet_edges_falling(ctx, s, edges, r, fallback, "\u{1}fil")?;
    let k = cube(d)?;
    boolean::twins::union_in(
        ctx,
        &boolean::twins::difference_in(ctx, &rounds, &k)?,
        &boolean::twins::intersection_in(ctx, &patch, &k)?,
    )
}

pub(super) fn setback_corner(
    s: &Brep,
    edges: &[EdgeId],
    setbacks: &[f64],
) -> Result<crate::topo::VertexId> {
    let ends = |e: EdgeId| [s.edge(e).start, s.edge(e).end];
    let corner = ends(edges[0])
        .into_iter()
        .find(|v| edges[1..].iter().all(|&e| ends(e).contains(v)))
        .ok_or_else(|| Error::InvalidInput("the edges do not meet at one corner".into()))?;
    for (&e, &setback) in edges.iter().zip(setbacks) {
        let x = s.edge(e);
        if s.vertex(x.start).point.dist(s.vertex(x.end).point) <= setback + tol::LINEAR {
            return Err(Error::InvalidInput(
                "an edge shorter than the corner's setback".into(),
            ));
        }
    }
    Ok(corner)
}

/// The corner the three `edges` of `s` meet at, square between flat faces and each edge longer
/// than `setback`, itself more than `radius`: the corner, and each face's direction into the
/// solid.
fn square_corner(
    s: &Brep,
    edges: &[EdgeId],
    radius: f64,
    setback: f64,
) -> Result<(Point3, [Vec3; 3])> {
    if edges.len() != 3 {
        return Err(Error::Unsupported(
            "a set-back corner of other than three edges".into(),
        ));
    }
    if !(radius > 0.0 && setback > radius) {
        return Err(Error::InvalidInput(
            "a corner set back no further than its radius".into(),
        ));
    }
    let corner = setback_corner(s, edges, &[setback; 3])?;
    let mut normals: Vec<Vec3> = Vec::new();
    for co in s.coedge_ids() {
        let c = s.coedge(co);
        if !edges.contains(&c.edge) {
            continue;
        }
        let face = s.face(s.coedge_face(co));
        let Surface::Plane(p) = &face.surface else {
            return Err(Error::Unsupported(
                "a set-back corner of other than flat faces".into(),
            ));
        };
        let n = if face.reversed { -p.frame.z } else { p.frame.z };
        if !normals.iter().any(|m| m.dot(n) > 1.0 - 1e-9) {
            normals.push(n);
        }
    }
    let square =
        normals.len() == 3 && (0..3).all(|i| normals[i].dot(normals[(i + 1) % 3]).abs() < 1e-9);
    if !square {
        return Err(Error::Unsupported(
            "a set-back corner whose faces are not square".into(),
        ));
    }
    Ok((
        s.vertex(corner).point,
        [-normals[0], -normals[1], -normals[2]],
    ))
}

/// A box from the corner `at` along its faces' directions `a` into the solid, `size` on a side.
fn corner_cube(at: Point3, a: &[Vec3; 3], size: f64) -> Result<Brep> {
    let frame = Frame::new(at, a[2], a[0])?;
    let side = if frame.y.dot(a[1]) > 0.0 { 1.0 } else { -1.0 };
    extrude(
        &Profile::rect(Vec2::new(size / 2.0, side * size / 2.0), size, size),
        &frame,
        size,
        "\u{1}corner",
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn setback_needs_three_named_edges_at_the_same_vertex() {
        let b = crate::primitive::block(&Frame::WORLD, Vec3::new(10., 10., 10.), "box").unwrap();
        let edges = [(0., 0.), (10., 0.), (10., 10.)].map(|(x, y)| {
            crate::measure::edge_at(&b, Point3::new(x, y, 5.))
                .unwrap()
                .0
        });
        for n in 1..=3 {
            let out = fillet_setback(&b, &edges[..n], 1., 3., "f").unwrap();
            let removed = 10. * (1. - PI / 4.) * n as f64;
            assert!((crate::measure::volume(&out) - (1000. - removed)).abs() < 1e-7);
        }
        assert!(matches!(
            fillet_setback(&b, &edges[..1], 1., 1., "f"),
            Err(Error::InvalidInput(_))
        ));
    }

    #[test]
    fn a_set_back_corner_whose_rounds_cross_shallowly_keeps_each_corner_once() {
        // A box 14.88 × 14.51 × 12.13, its three edges at the far corner rounded 1.419 and set back
        // 3.875. Two of the patch's rims' rounds cross at a shallow angle at (11.003, 14.097,
        // 11.716), within the tolerance of each other along a band 3e-7 long: their meeting found
        // from either end of it is one vertex, and the result is valid. On aarch64 Linux and
        // wasm32-wasip1 the two ends were kept apart.
        let size = Vec3::new(14.878279824052331, 14.512511110418185, 12.131310523342954);
        let b = crate::primitive::block(&Frame::WORLD, size, "box").unwrap();
        let at = |p: Point3| crate::measure::edge_at(&b, p).unwrap().0;
        let edges = [
            at(Point3::new(6.497951769482199, size.y, size.z)),
            at(Point3::new(size.x, 8.360032841382534, size.z)),
            at(Point3::new(size.x, size.y, 7.959480197539578)),
        ];
        let out =
            fillet_setback(&b, &edges, 1.419369652573463, 3.875221429567226, "blend").unwrap();
        assert!(crate::check::check(&out).is_empty());
        let corner = Point3::new(11.003058394485105, 14.096787364189812, 11.71558677711458);
        let near = out
            .vertex_ids()
            .filter(|&v| out.vertex(v).point.dist(corner) < 1e-5)
            .count();
        assert_eq!(near, 1);
    }

    #[test]
    fn a_set_back_corner_s_rim_rounds_meet_and_are_cut_not_sewn() {
        // The 10 mm cube's corner rounded 2.5 and set back 3.25. The patch rounds the three rims of
        // a sphere cut by the corner's planes, and in the corner's axes each rim's ball centres run
        // round a circle of radius d − r about (r, d, d) and its turns: each two of those circles
        // meet, at (r, r, d) and its turns, so each two rounds share a ball and touch where it
        // touches the sphere. Sewn, they would pass through each other there, which the solid
        // checker reads within rounding; they are cut as tools instead, on every platform.
        let b = crate::primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "box").unwrap();
        let at = |p: Point3| crate::measure::edge_at(&b, p).unwrap().0;
        let edges = [
            at(Point3::new(5.0, 10.0, 10.0)),
            at(Point3::new(10.0, 5.0, 10.0)),
            at(Point3::new(10.0, 10.0, 5.0)),
        ];
        crate::blend::FORCE.set(Some(crate::blend::Method::Sewn));
        let sewn = fillet_setback(&b, &edges, 2.5, 3.25, "blend");
        crate::blend::FORCE.set(None);
        match sewn {
            Err(Error::Unsupported(m)) => assert!(m.contains("rounds of two edges meet"), "{m}"),
            other => panic!("sewn: {:?}", other.map(|b| b.face_count())),
        }
        let out = fillet_setback(&b, &edges, 2.5, 3.25, "blend").unwrap();
        assert!(crate::check::check(&out).is_empty());
    }

    use crate::{rays::Rays, topo::FaceName};

    /// A prism on the polygon `pts`, `h` tall, its sides named `e0`, `e1`, … from the first edge.
    fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
        let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
        let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, h, "p").unwrap()
    }

    fn face(b: &Brep, name: &str) -> FaceId {
        let n = FaceName::new("p", name);
        b.face_ids()
            .find(|&f| b.face(f).names.contains(&n))
            .unwrap()
    }

    fn close(got: f64, want: f64) {
        assert!(
            (got - want).abs() < 1e-7 * want.max(1.0),
            "{got} against {want}"
        );
    }

    /// `s` with each edge at `marks` blended by cutting its section's tool, one after another.
    fn cut_one_by_one(
        s: &Brep,
        marks: &[Point3],
        setback: &dyn Fn(f64) -> f64,
        blend: &dyn Fn(Vec2, Vec2, Vec2) -> Segment,
    ) -> Brep {
        let mut out = s.clone();
        for &p in marks {
            let tool = section_tool(&out, p, None, setback, blend).unwrap();
            out = tool.cut(&Ctx::NONE, &out).unwrap();
        }
        out
    }

    /// Faces' names, sorted.
    fn names(b: &Brep) -> Vec<String> {
        let mut out: Vec<String> = b
            .face_ids()
            .map(|f| {
                let n: Vec<String> = b.face(f).names.iter().map(|n| n.to_string()).collect();
                n.join("|")
            })
            .collect();
        out.sort();
        out
    }

    #[test]
    fn section_blends_sewn_in_leave_what_cutting_their_tools_leaves() {
        // A hexagonal prism, tilted, with every side edge blended by a conic and by a G2
        // section: sewn in where the blends lie apart, and cut where the setback brings
        // neighbours together, the result is the solid the tools cut one after another leave,
        // with the same faces by name.
        let ring: Vec<[f64; 2]> = (0..6)
            .map(|k| {
                let a = PI / 3.0 * k as f64 + 0.2 * (k % 2) as f64;
                [5.0 * a.cos(), 4.0 * a.sin()]
            })
            .collect();
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, -0.4, 1.0),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap();
        let pts: Vec<Vec2> = ring.iter().map(|p| Vec2::new(p[0], p[1])).collect();
        let labels: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
        let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
        let b = extrude(&Profile::polygon(&pts, &labels), &frame, 4.0, "p").unwrap();
        let sides: Vec<EdgeId> = b
            .edge_ids()
            .filter(|&e| {
                let x = b.edge(e);
                let run = b.vertex(x.end).point - b.vertex(x.start).point;
                run.cross(frame.z).norm() < 1e-9 * run.norm()
            })
            .collect();
        assert_eq!(sides.len(), 6);
        let marks: Vec<Point3> = sides
            .iter()
            .map(|&e| {
                let x = b.edge(e);
                b.vertex(x.start).point.lerp(b.vertex(x.end).point, 0.5)
            })
            .collect();
        let conic = |w: f64| {
            move |a: Vec2, apex: Vec2, z: Vec2| Segment::Bezier {
                ctrl: vec![a, apex, z],
                weights: vec![1.0, w, 1.0],
            }
        };
        let g2 = |a: Vec2, apex: Vec2, z: Vec2| g2_section(a, apex, z, 0.6);
        type Shape = dyn Fn(Vec2, Vec2, Vec2) -> Segment;
        let cases: [(f64, &Shape); 4] = [
            (0.8, &conic(1.6)),
            (0.8, &g2),
            (1.6, &conic(0.7)),
            (2.3, &conic(1.6)),
        ];
        for (setback, blend) in cases {
            let back = move |_: f64| setback;
            let got = section_blend(&Ctx::NONE, &b, &sides, &back, blend).unwrap();
            let want = cut_one_by_one(&b, &marks, &back, blend);
            assert!(crate::check::check(&got).is_empty(), "{setback}");
            close(measure::volume(&got), measure::volume(&want));
            close(measure::area(&got), measure::area(&want));
            assert_eq!(names(&got), names(&want), "{setback}");
        }
    }

    #[test]
    fn chamfers_of_a_convex_polyhedron_built_outright_are_those_cut_and_kept_together() {
        // Chamfers of each distance taken from the solid and kept where all keep it, against
        // the polyhedron built outright: on a box's corner at three distances, on a tilted
        // hexagonal prism's edges at two, some of one distance apart, and on an L-shaped prism,
        // not convex, where the chamfers are cut as before. The same volume, area and faces by
        // name.
        let cut_and_kept = |s: &Brep, edges: &[(EdgeId, f64)]| {
            let mut sizes: Vec<f64> = edges.iter().map(|e| e.1).collect();
            sizes.sort_by(|a, b| b.total_cmp(a));
            sizes.dedup();
            let mut out: Option<Brep> = None;
            for d in sizes {
                let these: Vec<EdgeId> = edges.iter().filter(|e| e.1 == d).map(|e| e.0).collect();
                let cut = crate::blend::chamfer_edges(s, &these, d, "\u{1}cha").unwrap();
                out = Some(match out {
                    None => cut,
                    Some(o) => boolean::intersection(&o, &cut).unwrap(),
                });
            }
            named_made(out.unwrap(), "k")
        };
        let block =
            crate::primitive::block(&Frame::WORLD, Vec3::new(9.0, 11.0, 7.0), "box").unwrap();
        let at = |b: &Brep, p: Point3| crate::measure::edge_at(b, p).unwrap().0;
        let corner = vec![
            (at(&block, Point3::new(4.0, 11.0, 7.0)), 1.5),
            (at(&block, Point3::new(9.0, 6.0, 7.0)), 1.2),
            (at(&block, Point3::new(9.0, 11.0, 3.0)), 1.3),
        ];
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 3.0),
            Vec3::new(0.3, -0.4, 1.0),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap();
        let ring: Vec<Vec2> = (0..6)
            .map(|k| {
                let a = PI / 3.0 * k as f64;
                Vec2::new(5.0 * a.cos(), 4.0 * a.sin())
            })
            .collect();
        let labels = ["e0", "e1", "e2", "e3", "e4", "e5"];
        let hex = extrude(&Profile::polygon(&ring, &labels), &frame, 4.0, "p").unwrap();
        let rim: Vec<EdgeId> = hex
            .edge_ids()
            .filter(|&e| {
                let x = hex.edge(e);
                let run = hex.vertex(x.end).point - hex.vertex(x.start).point;
                run.cross(frame.z).norm() < 1e-9 * run.norm()
            })
            .collect();
        let sides: Vec<(EdgeId, f64)> = rim
            .iter()
            .enumerate()
            .map(|(i, &e)| (e, if i % 2 == 0 { 0.7 } else { 1.1 }))
            .collect();
        let ell = prism(
            &[
                [0.0, 0.0],
                [6.0, 0.0],
                [6.0, 3.0],
                [3.0, 3.0],
                [3.0, 6.0],
                [0.0, 6.0],
            ],
            4.0,
        );
        let ell_edges = vec![
            (at(&ell, Point3::new(6.0, 0.0, 2.0)), 0.8),
            (at(&ell, Point3::new(6.0, 1.5, 4.0)), 0.5),
        ];
        for (s, edges, outright) in [
            (&block, corner, true),
            (&hex, sides, true),
            (&ell, ell_edges, false),
        ] {
            assert_eq!(convex::chamfered(s, &edges, "\u{1}cha").is_some(), outright);
            let got = chamfer_distances(s, &edges, "k").unwrap();
            let want = cut_and_kept(s, &edges);
            assert!(crate::check::check(&got).is_empty());
            close(measure::volume(&got), measure::volume(&want));
            close(measure::area(&got), measure::area(&want));
            assert_eq!(names(&got), names(&want));
        }
    }

    #[test]
    fn a_rib_s_full_round_is_a_half_cylinder_on_its_sides() {
        // A rib 2 wide, 3 tall, 5 long: its top becomes the half cylinder of radius 1, so it
        // loses (2·1 − π/2)·5 of its 30.
        let b = prism(&[[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]], 5.0);
        let out = full_round_raw(
            &Ctx::NONE,
            &b,
            face(&b, "e1"),
            face(&b, "e2"),
            face(&b, "e3"),
        )
        .unwrap();
        close(measure::volume(&out), 30.0 - (2.0 - PI / 2.0) * 5.0);
    }

    #[test]
    fn a_round_between_the_faces_beside_a_chamfer_replaces_it() {
        // A 4 × 4 square prism 1 tall, its corner at (4, 4) chamfered 1 back; the ball of
        // radius 2 between the two sides takes the corner to the round: 16 − (4 − π).
        let b = prism(
            &[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [3.0, 4.0], [0.0, 4.0]],
            1.0,
        );
        let out = fillet_faces_raw(&Ctx::NONE, &b, face(&b, "e1"), face(&b, "e3"), 2.0).unwrap();
        close(measure::volume(&out), 16.0 - (4.0 - PI));
    }

    #[test]
    fn a_convex_section_blend_takes_nothing_across_a_gap_from_its_face() {
        // A parabolic section (ρ = ½) set back d = 3 from a convex corner leaves, between the
        // corner and the curve √u + √v = √d in the corner's axes, the region of area d²/6 and
        // first moment ∫u dA = ∫₀ᵈ u(√d − √u)² du = d³/30 about either face; the parabola from
        // (d, 0) to (0, d), `d·((1 − t)², t²)`, has speed `2d·√(2t² − 2t + 1)`, so its length is
        // `d·(1 + asinh(1)/√2)`. The tool used to reach past each face into the air by d,
        // taking whatever lay there: here the other jaw, 2 across a gap.
        let d = 3.0;
        let (region, length) = (d * d / 6.0, d * (1.0 + 1f64.asinh() / 2f64.sqrt()));
        let exact = |got: f64, want: f64| {
            let err = (got - want).abs() / want;
            eprintln!("{got} against {want}, relative error {err:.1e}");
            assert!(err < 1e-12, "{got} against {want}");
        };

        // A C-shaped block 10 tall: its lower jaw's face y = 4 lies 2 below the upper jaw's face
        // y = 6. Its upright edge at (20, 4), 10 long.
        let pts = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 4.0],
            [4.0, 4.0],
            [4.0, 6.0],
            [20.0, 6.0],
            [20.0, 10.0],
            [0.0, 10.0],
        ];
        let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
        let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let c = crate::sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 10.0, "p")
            .unwrap();
        let e = crate::measure::edge_at(&c, Point3::new(20.0, 4.0, 5.0))
            .unwrap()
            .0;
        let out = fillet_conic(&c, &[e], d, 0.5, "k").unwrap();
        assert!(crate::check::check(&out).is_empty());
        // The outline is 20 × 10 less the gap 16 × 2, 92 round.
        exact(measure::volume(&out), 10.0 * (168.0 - region));
        exact(
            measure::area(&out),
            2.0 * (168.0 - region) + 920.0 - 2.0 * 10.0 * d + 10.0 * length,
        );

        // The same section turned round the rim r = 20 at z = 4 of a disc 10 thick, slotted from
        // r = 4 outward between z = 4 and z = 6. By Pappus the region turns about the axis at its
        // centroid's radius 20 − d/5, and the curve at its own, `∫(20 − d(1 − t)²)·|B′| dt`
        // (Simpson's rule, its integrand smooth); the faces lose the annulus from 20 − d to 20 and
        // the band d tall.
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let disc = |r: f64, z: f64, h: f64| {
            crate::sweep::extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &at(z), h, "p").unwrap()
        };
        let slot = boolean::difference(&disc(21.0, 4.0, 2.0), &disc(4.0, 3.0, 4.0)).unwrap();
        let ring = boolean::difference(&disc(20.0, 0.0, 10.0), &slot).unwrap();
        let rim = crate::measure::edge_at(&ring, Point3::new(12.0, 16.0, 4.0))
            .unwrap()
            .0;
        let out = fillet_conic(&ring, &[rim], d, 0.5, "k").unwrap();
        assert!(crate::check::check(&out).is_empty());
        let n = 2000;
        let h = 1.0 / n as f64;
        let turned: f64 = (0..=n)
            .map(|i| {
                let t = i as f64 * h;
                let f =
                    (20.0 - d * (1.0 - t).powi(2)) * 2.0 * d * (2.0 * t * t - 2.0 * t + 1.0).sqrt();
                f * if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                }
            })
            .sum::<f64>()
            * h
            / 3.0;
        let volume = PI * 400.0 * 10.0 - PI * (400.0 - 16.0) * 2.0;
        let area = 2.0 * PI * 400.0
            + 2.0 * PI * 20.0 * 8.0
            + 2.0 * PI * (400.0 - 16.0)
            + 2.0 * PI * 4.0 * 2.0;
        exact(
            measure::volume(&out),
            volume - TAU * (20.0 - d / 5.0) * region,
        );
        exact(
            measure::area(&out),
            area - PI * (400.0 - (20.0 - d).powi(2)) - TAU * 20.0 * d + TAU * turned,
        );
    }

    #[test]
    fn a_section_blend_whose_setback_runs_past_a_face_is_refused() {
        // A 20 × 20 × 10 block's edge between its top and a side 10 tall: a conic set back 12
        // runs past the side's bottom edge, and took the block's bottom edge with it, leaving a
        // valid solid that was not the blend. It is refused, as is a G2 section whose contacts
        // lie past it; set back 10, to the bottom edge itself, the section takes the whole side,
        // the block less the fan from the corner over a parabola, a third of the 10 × 10
        // triangle, 20 long.
        let b = crate::primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "b").unwrap();
        let e = crate::measure::edge_at(&b, Point3::new(10.0, 20.0, 10.0))
            .unwrap()
            .0;
        let past = |r: Result<Brep>| match r {
            Err(Error::InvalidInput(m)) => assert!(m.contains("runs past"), "{m}"),
            other => panic!("{:?}", other.map(|b| measure::volume(&b))),
        };
        past(fillet_conic(&b, &[e], 12.0, 0.5, "k"));
        past(fillet_g2(&b, &[e], 11.0, 20.0, "k"));
        let whole = fillet_conic(&b, &[e], 10.0, 0.5, "k").unwrap();
        assert!(crate::check::check(&whole).is_empty());
        close(measure::volume(&whole), 4000.0 - 20.0 * 50.0 / 3.0);
    }

    #[test]
    fn rounds_of_two_radii_at_a_corner_meet_mitered() {
        // A 10 cube, the top edge along x rounded 2 and the one along y rounded 1. Each takes
        // (1 − π/4)·r²·10; where they meet at the corner the strips share ∫ L₂(w)·L₁(w) dw over
        // the depth w below the top, L_r(w) = r − √(r² − (r − w)²) being a strip's width there.
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], 10.0);
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [(at(5.0, 10.0, 10.0), 2.0), (at(10.0, 5.0, 10.0), 1.0)];
        let width = |r: f64, w: f64| r - (r * r - (r - w) * (r - w)).sqrt();
        let n = 100_000;
        let shared: f64 = (0..n)
            .map(|i| (i as f64 + 0.5) / n as f64)
            .map(|w| width(2.0, w) * width(1.0, w) / n as f64)
            .sum();
        let k = 1.0 - PI / 4.0;
        let want = 1000.0 - k * 4.0 * 10.0 - k * 10.0 + shared;
        close(
            measure::volume(&fillet_radii_raw(&Ctx::NONE, &b, &edges).unwrap()),
            want,
        );
    }

    #[test]
    fn a_round_wider_than_a_chamfer_swallows_it() {
        // A 10 square prism 4 tall, its corner at (10, 10) chamfered a hundredth back along each
        // side, both edges of the chamfer filleted at 2. No ball of 2 fits on a face 0.014 wide,
        // so it rolls on the sides beyond and the chamfer goes: the uncut corner rounded at 2,
        // 400 less (1 − π/4)·2²·4.
        let c = 0.01;
        let b = prism(
            &[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 10.0 - c],
                [10.0 - c, 10.0],
                [0.0, 10.0],
            ],
            4.0,
        );
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [at(10.0, 10.0 - c, 2.0), at(10.0 - c, 10.0, 2.0)];
        let out = crate::blend::fillet_edges(&b, &edges, 2.0, "f").unwrap();
        assert!(
            crate::check::check(&out).is_empty(),
            "{:?}",
            crate::check::check(&out)
        );
        close(measure::volume(&out), 400.0 - (1.0 - PI / 4.0) * 16.0);
    }

    #[test]
    fn a_set_back_corner_keeps_its_rounds_whole_beyond_the_setback() {
        // A 10 cube's corner at (10, 10, 10), its edges rounded 1 and set back 3. Beyond the 3
        // cube at the corner each round takes (1 − π/4) from every unit of its 7 left; within
        // it the patch takes less than the whole cube and more than the rounds alone would.
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], 10.0);
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [
            at(5.0, 10.0, 10.0),
            at(10.0, 5.0, 10.0),
            at(10.0, 10.0, 5.0),
        ];
        let out = fillet_setback_raw(&Ctx::NONE, &b, &edges, 1.0, 3.0).unwrap();
        assert!(
            crate::check::check(&out).is_empty(),
            "{:?}",
            crate::check::check(&out)
        );
        let frame = Frame::new(Point3::new(7.0, 7.0, 7.0), Vec3::Z, Vec3::X).unwrap();
        let k = extrude(
            &Profile::rect(Vec2::new(1.5, 1.5), 3.0, 3.0),
            &frame,
            3.0,
            "k",
        )
        .unwrap();
        let k_ = 1.0 - PI / 4.0;
        close(
            measure::volume(&boolean::difference(&out, &k).unwrap()),
            1000.0 - 27.0 - 21.0 * k_,
        );
        let inside = measure::volume(&boolean::intersection(&out, &k).unwrap());
        let rounds = 27.0 - 9.0 * k_ - (1.0 - PI / 6.0);
        assert!(inside > 0.0 && inside < rounds, "{inside} against {rounds}");
        // The point 1 in from two faces on the third, where a ball's corner would touch, is cut.
        let r = Rays::new(&out).unwrap();
        let hits = r
            .cast(
                Point3::new(9.0, 9.0, 10.0 - 1e-4),
                Vec3::new(0.3, 0.5, 0.8),
                (0.0, 100.0),
            )
            .unwrap();
        assert!(hits.len().is_multiple_of(2), "{} crossings", hits.len());
    }

    #[test]
    fn chamfers_of_two_distances_at_a_corner_both_cut_the_block() {
        // A 10 cube, its top edge along x chamfered 4 and the one along y chamfered 1. In from the
        // faces by u, v, w, they take v + w < 4 and u + w < 1, a²/2 and b²/2 of each unit of their
        // 10 long edges, and share ∫₀¹ (4 − w)(1 − w) dw = ab² − (a + b)b²/2 + b³/3 at the corner.
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], 10.0);
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [(at(5.0, 10.0, 10.0), 4.0), (at(10.0, 5.0, 10.0), 1.0)];
        let out = chamfer_distances_raw(&Ctx::NONE, &b, &edges).unwrap();
        assert!(
            crate::check::check(&out).is_empty(),
            "{:?}",
            crate::check::check(&out)
        );
        let (a, c) = (4.0f64, 1.0f64);
        let shared = a * c * c - (a + c) * c * c / 2.0 + c.powi(3) / 3.0;
        close(
            measure::volume(&out),
            1000.0 - 5.0 * a * a - 5.0 * c * c + shared,
        );
    }

    #[test]
    fn a_round_wider_than_an_edge_it_meets_is_refused() {
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [0.0, 1.0]], 10.0);
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [(at(5.0, 1.0, 10.0), 2.0), (at(10.0, 0.5, 10.0), 0.2)];
        assert!(fillet_radii_raw(&Ctx::NONE, &b, &edges).is_err());
    }

    #[test]
    fn a_parabolic_conic_takes_a_third_of_its_corner_triangle() {
        // A 4 × 4 square prism 2 tall, its edge at (4, 4) blended by the conic of rho 0.5, a
        // parabola, set back 1 along each side: between a parabola and its two tangents lies a
        // third of their triangle, 1/6, so the prism loses 1/3.
        let b = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]], 2.0);
        let e = b
            .edge_ids()
            .find(|&e| {
                let x = b.edge(e);
                let (p, q) = (b.vertex(x.start).point, b.vertex(x.end).point);
                (p.x - 4.0).abs() < 1e-12
                    && (p.y - 4.0).abs() < 1e-12
                    && (q.x - 4.0).abs() < 1e-12
                    && (q.y - 4.0).abs() < 1e-12
            })
            .unwrap();
        let out = fillet_conic_raw(&Ctx::NONE, &b, &[e], 1.0, 0.5, Measure::Straight).unwrap();
        close(measure::volume(&out), 32.0 - 1.0 / 3.0);
    }

    #[test]
    fn curvature_continuous_fillets_on_edges_that_meet_run_into_each_other() {
        // A 10 cube's edges at the corner (10, 10, 10), blended with contacts 1 from each edge
        // at the equal-area thumbweight: two of them, then all three. Each takes (1 − π/4) from
        // every unit of its 10. With the section (u, v) = (β, α)(t) from one face to the other,
        // what is taken twice where two cross is ∬ h(max(x, y)) = 2∫αβ·β′ dt, h the section's
        // height over a face; what all three take is 2(∫αβ·β′ over t < ½ + ∫α²·β′ over t > ½).
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], 10.0);
        let at = |x, y, z| measure::edge_at(&b, Point3::new(x, y, z)).unwrap().0;
        let edges = [
            at(5.0, 10.0, 10.0),
            at(10.0, 5.0, 10.0),
            at(10.0, 10.0, 5.0),
        ];
        let w = gn_equal_area_w(2, PI / 2.0);
        let center = gn_center_radius(2, w, PI / 2.0, 1.0);
        // Simpson's rule on 2000 panels of [from, to].
        let integral = |f: &dyn Fn(f64) -> f64, from: f64, to: f64| {
            let n = 2000;
            let h = (to - from) / n as f64;
            (0..=n)
                .map(|i| {
                    let k = if i == 0 || i == n {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    k * f(from + h * i as f64)
                })
                .sum::<f64>()
                * h
                / 3.0
        };
        let twice = |t: f64| {
            let (v, d) = gn_weights(2, w, t);
            v[0] * v[1] * d[1]
        };
        let thrice = |t: f64| {
            let (v, d) = gn_weights(2, w, t);
            v[0] * v[0] * d[1]
        };
        let pair = 2.0 * integral(&twice, 0.0, 1.0);
        let all = 2.0 * (integral(&twice, 0.0, 0.5) + integral(&thrice, 0.5, 1.0));
        let round = 10.0 * (1.0 - PI / 4.0);
        for (n, taken) in [(2, 2.0 * round - pair), (3, 3.0 * round - 3.0 * pair + all)] {
            let out = fillet_g2_raw(&Ctx::NONE, &b, &edges[..n], 1.0, center).unwrap();
            assert!(
                crate::check::check(&out).is_empty(),
                "{:?}",
                crate::check::check(&out)
            );
            close(measure::volume(&out), 1000.0 - taken);
        }
    }

    #[test]
    fn the_g2_section_as_a_quintic_is_the_section_it_defines() {
        let (a, apex, b) = (
            Vec2::new(3.0, 0.5),
            Vec2::new(0.2, 0.1),
            Vec2::new(-0.4, 2.7),
        );
        for w in [-1.7, -0.3, 0.0, 0.4, 0.8] {
            let seg = g2_section(a, apex, b, w);
            for k in 0..=10 {
                let t = k as f64 / 10.0;
                let (v, _) = gn_weights(2, w, t);
                let want = apex + (a - apex) * v[0] + (b - apex) * v[1];
                assert!(seg.at(t).dist(want) < 1e-12, "w {w} t {t}");
            }
        }
    }

    #[test]
    fn a_ball_growing_along_an_edge_rounds_it_between_its_ends_radii() {
        // A 10 × 8 × 6 block's upright edge at (10, 8) rounded by a ball growing from 1 at the
        // bottom to 2 at the top: the volume lies between the edge rounded at 2 and at 1 all
        // along, the ball's foot halfway up is on the boundary with the face's normal, and a ball
        // too big for the block's side is refused.
        let b = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 8.0], [0.0, 8.0]], 6.0);
        let e = b
            .edge_ids()
            .find(|&e| {
                let x = b.edge(e);
                let (p, q) = (b.vertex(x.start).point, b.vertex(x.end).point);
                [p, q]
                    .iter()
                    .all(|v| (v.x - 10.0).abs() < 1e-12 && (v.y - 8.0).abs() < 1e-12)
            })
            .unwrap();
        let from = Point3::new(10.0, 8.0, 0.0);
        let out = fillet_variable_raw(&Ctx::NONE, &b, e, from, 1.0, 2.0).unwrap();
        let k = 1.0 - PI / 4.0;
        let v = measure::volume(&out);
        assert!(
            v > 480.0 - k * 4.0 * 6.0 && v < 480.0 - k * 1.0 * 6.0,
            "{v}"
        );
        let foot = Point3::new(10.0, 8.0 - 1.5, 3.0);
        let n = measure::normal_at(&out, foot, 1e-6).unwrap();
        assert!((n - Vec3::X).norm() < 1e-6, "{n:?}");
        assert!(fillet_variable_raw(&Ctx::NONE, &b, e, from, 1.0, 9.0).is_err());
    }
}
