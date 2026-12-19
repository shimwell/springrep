//! Changes to a solid's faces: faces moved, tilted or taken out, a solid hollowed, grown by a
//! distance or stretched, and the slab a face sweeps. Each builds exact tools and combines them
//! with the booleans, blends and face moves.

use crate::hash::HashMap;
use std::f64::consts::{PI, TAU};

use crate::{
    blend,
    blend::shaped::plane_of,
    boolean,
    ctx::Ctx,
    error::{Error, Result},
    geom::{Curve, Surface},
    math::{Aabb, Frame, Point3, Vec2, Vec3},
    measure,
    pick::{concave_edges, convex_edges},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sheet,
    sweep::revolve,
    tol,
    topo::{Brep, EdgeId, FaceId, FaceName},
};

mod affine;
mod between;
mod delete;
mod local;
pub(crate) mod near;
mod offset_convex;
pub(crate) use offset_convex::rounded_polytope;
mod offset_drilled;
mod offset_turned;
mod parallel;
mod parted;
mod rounded;
pub(crate) mod tweak;
pub(crate) mod twins;

pub use affine::{Affine, affine};
use between::{Pairing, between};
pub use delete::delete_faces;
pub use parted::draft_parted;
pub use rounded::shell_rounded;
pub use tweak::{draft, draft_faces, move_faces, move_faces_by, offset_faces};

fn named(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

/// Which side of a solid's faces a shell's wall lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Wall {
    /// Inside the solid: its outside stays where it is.
    Inward,
    /// Outside the solid: its faces become the wall's inside.
    Outward,
}

/// `s` hollowed to a wall `thickness` thick, open through the faces of `open`. The cavity's faces
/// are `<feature>.inner`. An inward wall leaves every face of `s` in place with its names. An
/// outward wall's outside is new and carries no name, and each face of `s` is the wall's inside,
/// keeping its names beside `inner`.
pub fn shell(s: &Brep, open: &[FaceId], thickness: f64, wall: Wall, feature: &str) -> Result<Brep> {
    if thickness.is_nan() || thickness <= tol::LINEAR {
        return Err(Error::InvalidInput(
            "a shell's wall must be thicker than the tolerance".into(),
        ));
    }
    followed(s, open, thickness, wall, feature).or_else(|e| match e {
        Error::Unsupported(_) if rounded_into(s, open) => {
            opened(s, open, thickness, wall, feature).map_err(|_| e)
        }
        _ => Err(e),
    })
}

/// Whether [`opened`] builds the shell open at `open`: a wall runs into an opening tangentially,
/// and every other wall beside one does too or meets it square, where the wall followed to the
/// opening ends along the opening's normal as well. Two openings may only meet tangentially: cut
/// straight out, each leaves the corner between them standing.
fn rounded_into(s: &Brep, open: &[FaceId]) -> bool {
    let outward = |f: FaceId, p: Point3| {
        let sf = &s.face(f).surface;
        let uv = measure::face_params(s, f, p);
        let n = sf.normal(uv.x, uv.y);
        if s.face(f).reversed { -n } else { n }
    };
    let mut tangent = false;
    for e in s.edge_ids() {
        let Some((f, g)) = edge_faces(s, e) else {
            continue;
        };
        let x = s.edge(e);
        let Some(c) = &x.curve else { continue };
        if f == g || !(open.contains(&f) || open.contains(&g)) {
            continue;
        }
        let walls = open.contains(&f) != open.contains(&g);
        let normals = [0.25, 0.5, 0.75].map(|k| {
            let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * k);
            (outward(f, p), outward(g, p))
        });
        if normals
            .iter()
            .all(|(n, m)| n.dot(*m) > 0.0 && n.cross(*m).norm() <= tol::TANGENT)
        {
            tangent |= walls;
        } else if !walls || normals.iter().any(|(n, m)| n.dot(*m).abs() > tol::TANGENT) {
            return false;
        }
    }
    tangent
}

/// A shell open at faces its walls run into through rounds, which the walls leave as they move:
/// every face is moved through the wall, the open ones too, so the faces that were tangent still
/// are, and each opening is cut straight through the wall from where it moved to. The wall ends
/// there along its own normal.
fn opened(s: &Brep, open: &[FaceId], t: f64, wall: Wall, feature: &str) -> Result<Brep> {
    let (by, front, back) = match wall {
        Wall::Inward => (-t, t, 0.0),
        Wall::Outward => (t, 0.0, t),
    };
    let by: HashMap<FaceId, f64> = s.face_ids().map(|f| (f, by)).collect();
    let (mut moved, _, kept) = tweak::offset_faces_traced(&Ctx::NONE, s, &by)?;
    if !kept {
        return Err(Error::Unsupported(
            "a shell open at a face that closes as the walls move".into(),
        ));
    }
    let inner = FaceName::new(feature, FaceName::INNER);
    let name = |b: &mut Brep, keep: bool| {
        for f in b.face_ids().collect::<Vec<_>>() {
            let mut names = if keep {
                b.face(f).names.clone()
            } else {
                Default::default()
            };
            names.insert(inner.clone());
            b.set_face_names(f, names);
        }
    };
    // Outward, a cut's back lies on the opening and is the rim where a wall meets it square: it
    // keeps the opening's names. Thickened from a sheet with none, the cut names only its sides.
    let mut cuts = Vec::with_capacity(open.len());
    for &f in open {
        let mut face = sheet::from_faces(&moved, &[f])?;
        for g in face.face_ids().collect::<Vec<_>>() {
            face.set_face_names(g, Default::default());
        }
        let mut cut = sheet::thicken(&face, front, back, sheet::Corners::Sharp, feature)?;
        for g in cut.face_ids().collect::<Vec<_>>() {
            let names = if wall == Wall::Outward && cut.face(g).names.is_empty() {
                s.face(f).names.clone()
            } else {
                std::iter::once(inner.clone()).collect()
            };
            cut.set_face_names(g, names);
        }
        cuts.push(cut);
    }
    let cut = |outer: &Brep, cavity: &Brep| {
        let tools: Vec<&Brep> = std::iter::once(cavity).chain(&cuts).collect();
        boolean::difference_all(outer, &tools)
    };
    match wall {
        Wall::Inward => {
            name(&mut moved, false);
            cut(s, &moved)
        }
        Wall::Outward => {
            for f in moved.face_ids().collect::<Vec<_>>() {
                moved.set_face_names(f, Default::default());
            }
            let mut cavity = s.clone();
            name(&mut cavity, true);
            cut(&moved, &cavity)
        }
    }
}

/// [`shell`] with each wall followed to where the faces beside it move.
fn followed(s: &Brep, open: &[FaceId], thickness: f64, wall: Wall, feature: &str) -> Result<Brep> {
    let inner = FaceName::new(feature, FaceName::INNER);
    // Every face moved `by` along its outward normal, the open ones `open_by`.
    // A wall that closes beside an edge turned the other way leaves no corner to meet sharp: the
    // points within `thickness` of that edge would round it, which the moved faces cannot.
    let moved = |by: f64, open_by: f64, turned: Vec<EdgeId>| {
        let by: HashMap<FaceId, f64> = s
            .face_ids()
            .map(|f| (f, if open.contains(&f) { open_by } else { by }))
            .filter(|&(_, d)| d != 0.0)
            .collect();
        let (out, closed, kept) = tweak::offset_faces_traced(&Ctx::NONE, s, &by)?;
        closed_beside(
            s,
            &turned,
            &closed,
            "a shell whose walls close past an edge",
        )?;
        Ok::<_, Error>((out, kept))
    };
    // The open faces stay where they are: moved out, they would carry the cut past their plane
    // into a wall that stands beside the opening. The cut lies on them there and leaves no skin.
    match wall {
        Wall::Inward => {
            let sharp = || {
                let (mut cavity, kept) = moved(-thickness, 0.0, concave_edges(s)?)?;
                let paired = openings(s, &cavity, open, kept);
                for f in cavity.face_ids().collect::<Vec<_>>() {
                    cavity.set_face_names(f, std::iter::once(inner.clone()).collect());
                }
                let wall = paired.and_then(|(own_big, own_small, same)| {
                    between(&Pairing {
                        big: s,
                        small: &cavity,
                        own_big,
                        own_small,
                        same,
                        kept,
                    })
                });
                match wall {
                    Some(out) => Ok(out),
                    None => boolean::difference(s, &cavity),
                }
            };
            // Walls moved through each other leave no cavity: the shell is as thick as the part.
            sharp().or_else(|e| match e {
                Error::InvalidInput(_) => Err(e),
                _ => hollowed(s, open, thickness, feature).map_err(|_| e),
            })
        }
        Wall::Outward => {
            let (mut outer, kept) = moved(thickness, 0.0, convex_edges(s)?)?;
            // Where a face closed on the way the faces after it are renumbered: an opening is
            // then known by its surface, which no moved face is on.
            let stays = |outer: &Brep, f: FaceId| {
                kept && open.contains(&f)
                    || !kept
                        && open.iter().any(|&o| {
                            let (was, is) = (s.face(o), outer.face(f));
                            was.surface == is.surface && was.reversed == is.reversed
                        })
            };
            for f in outer.face_ids().collect::<Vec<_>>() {
                if !stays(&outer, f) {
                    outer.set_face_names(f, Default::default());
                }
            }
            let mut cavity = s.clone();
            for f in cavity.face_ids().collect::<Vec<_>>() {
                let mut names = cavity.face(f).names.clone();
                names.insert(inner.clone());
                cavity.set_face_names(f, names);
            }
            let own: Vec<bool> = s.face_ids().map(|f| !open.contains(&f)).collect();
            let wall = kept.then(|| Pairing {
                big: &outer,
                small: &cavity,
                own_big: own.clone(),
                own_small: own,
                same: open.iter().map(|&f| (f, f)).collect(),
                kept,
            });
            match wall.and_then(|p| between(&p)) {
                Some(out) => Ok(out),
                None => boolean::difference(&outer, &cavity),
            }
        }
    }
}

/// How `s` and its cavity `moved`, every face but those of `open` moved in, share the open faces:
/// for each solid's faces whether the face is its own, and the open faces as each has them.
/// Where a wall closed on the way (not `kept`), an open face is paired with the one face of
/// `moved` on its surface, which must carry its names; an open face the cavity has no face on
/// stays whole. `None` where a face has more than one such face, or one of other names.
#[allow(clippy::type_complexity)]
fn openings(
    s: &Brep,
    moved: &Brep,
    open: &[FaceId],
    kept: bool,
) -> Option<(Vec<bool>, Vec<bool>, Vec<(FaceId, FaceId)>)> {
    let mut own_s: Vec<bool> = s.face_ids().map(|f| !open.contains(&f)).collect();
    if kept {
        let same = s.face_ids().filter(|f| open.contains(f)).map(|f| (f, f));
        return Some((own_s.clone(), own_s, same.collect()));
    }
    let mut own_moved = vec![true; moved.face_count()];
    let mut same = Vec::new();
    for f in s.face_ids().filter(|f| open.contains(f)) {
        let face = s.face(f);
        let mut on = moved.face_ids().filter(|&g| {
            let other = moved.face(g);
            other.surface == face.surface && other.reversed == face.reversed
        });
        match (on.next(), on.next()) {
            (None, _) => own_s[f.index()] = true,
            (Some(g), None) if moved.face(g).names == face.names && own_moved[g.index()] => {
                own_moved[g.index()] = false;
                same.push((f, g));
            }
            _ => return None,
        }
    }
    Some((own_s, own_moved, same))
}

/// The two faces of edge `e`, where two use it.
fn edge_faces(s: &Brep, e: EdgeId) -> Option<(FaceId, FaceId)> {
    let uses: Vec<FaceId> = s
        .coedge_ids()
        .filter(|&c| s.coedge(c).edge == e)
        .map(|c| s.coedge_face(c))
        .collect();
    match uses[..] {
        [f, g] => Some((f, g)),
        _ => None,
    }
}

/// An inward shell of `s` built as `s` less its points farther than `t` from its faces other than
/// `open` ([`rounded::near_inside`]), where the moved faces cannot be followed (walls that close
/// beside a concave edge, or a bore's moved wall running into another). That is the sharp shell
/// only where it rounds every concave edge, which it may only where a face beside the edge closes,
/// and where each open face meets the walls at a right angle or less, so the walls' slabs reach it
/// as the moved walls would; otherwise an error.
fn hollowed(s: &Brep, open: &[FaceId], t: f64, feature: &str) -> Result<Brep> {
    let refuse = || {
        Err(Error::Unsupported(
            "a shell whose moved walls cannot be followed, and whose wall is not the points near them"
                .into(),
        ))
    };
    let by: HashMap<FaceId, f64> = s
        .face_ids()
        .filter(|f| !open.contains(f))
        .map(|f| (f, -t))
        .collect();
    let closed = tweak::offset_faces_closing(&Ctx::NONE, s, &by)
        .map(|(_, closed)| closed)
        .unwrap_or_default();
    for &e in &concave_edges(s)? {
        let Some((f, g)) = edge_faces(s, e) else {
            return refuse();
        };
        if open.contains(&f) || open.contains(&g) || !(closed.contains(&f) || closed.contains(&g)) {
            return refuse();
        }
    }
    if rounded::square_openings(s, open).is_err() {
        return refuse();
    }
    let mut cavity = rounded::near_inside(&Ctx::NONE, s, open, t, feature)?;
    let inner = FaceName::new(feature, FaceName::INNER);
    for f in cavity.face_ids().collect::<Vec<_>>() {
        cavity.set_face_names(f, std::iter::once(inner.clone()).collect());
    }
    boolean::difference(s, &cavity)
}

/// The points within `distance` of `s`: every face moved out that far, a hole that closes on the
/// way followed there, each convex edge rounded at `distance` (which leaves a ball's patch at each
/// convex corner), over each open end of a hole that closed, the dimple its rim leaves (floored
/// where another face, as a recess's floor, is near), and about the open arc of a round that
/// closed, the points near the arc and over the face beside it. Where that cannot be built (a face beside a convex edge closes on the way, as the walls of a narrow slot,
/// or a cone's apex is convex), the union of `s` with a slab for each face, a tube about each
/// convex edge and a ball about each corner; an error where a piece of that is not built.
///
/// Grown, the result's faces are named whichever way it is built: each face of `s` moved out
/// keeps its names, the round about the `i`th of `s`'s convex edges (in [`convex_edges`]' order)
/// is `<feature>.round_<i>`, and the ball's patch at a corner or a cone's convex apex is
/// `<feature>.corner`.
///
/// A negative `distance` shrinks `s`: the points of `s` at least `-distance` from its outside,
/// each face moved in and each concave edge rounded, or where a face beside a concave edge closes
/// on the way, `s` less a slab for each face, a tube about each concave edge and a ball about each
/// concave corner. A solid the shrink splits keeps every piece.
pub fn offset(s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    twins::offset(&Ctx::NONE, s, distance, feature)
}

/// [`offset`] under `ctx`, which its booleans poll; it records no progress.
pub(crate) fn offset_in(ctx: &Ctx, s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    if distance == 0.0 {
        return Ok(s.clone());
    }
    if distance < 0.0 {
        return rounded::shrunk(ctx, s, -distance, feature);
    }
    // A convex polyhedron, one drilled straight through by round holes, a solid of revolution and
    // a torus grown past its axis are built in closed form; anything those decline, the general
    // way.
    if let Ok(out) = offset_convex::grown_polytope(s, distance, feature)
        .or_else(|_| offset_drilled::grown_drilled(s, distance, feature))
        .or_else(|_| offset_turned::grown_turned(s, distance, feature))
        .or_else(|_| offset_turned::grown_torus(s, distance, feature))
    {
        return Ok(out);
    }
    moved_and_rounded(ctx, s, distance, feature)
        .or_else(|e| grown(ctx, s, distance, feature).map_err(crate::error::unless_canceled(e)))
}

/// Whether face `f` is a cone whose apex is a convex point: its outward normal leans away from
/// the axis, so the ball of a distance about the apex would cap the moved cone.
fn convex_apex(s: &Brep, f: FaceId) -> bool {
    let face = s.face(f);
    let Surface::Cone(cone) = &face.surface else {
        return false;
    };
    let dom = boolean::face_domain(s, f);
    dom.interior_point().is_some_and(|uv| {
        let p = face.surface.eval(uv.x, uv.y);
        let n = face.surface.normal(uv.x, uv.y);
        let off = p - cone.frame.origin;
        let out = off - cone.frame.z * off.dot(cone.frame.z);
        (n.dot(out) > 0.0) != face.reversed
    })
}

/// `s` grown by `distance` as the union of `s` with the points near each face, each convex edge
/// and each corner (Rossignac and Requicha 1986).
fn grown(ctx: &Ctx, s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    let edges = convex_edges(s)?;
    let mut parts = vec![s.clone()];
    parts.extend(near::slabs(ctx, s, s.face_ids(), distance, feature)?);
    for &e in &edges {
        parts.push(round_tube(s, &edges, e, distance, feature)?);
    }
    for v in near::corners(s, &edges, |f| convex_apex(s, f)) {
        parts.push(corner_ball(s.vertex(v).point, distance, feature)?);
    }
    let refs: Vec<&Brep> = parts.iter().collect();
    boolean::twins::union_all_in(ctx, &refs)
}

/// [`offset`] by moving the faces and rounding the convex edges.
fn moved_and_rounded(ctx: &Ctx, s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    moved_and_rounded_by(ctx, s, distance, feature, round_spine)
}

/// What finds the edge of the solid a blend round rolls along, where the move did not keep the
/// topology: [`round_spine`], or in a test, one that finds none.
type SpineFinder = fn(&Brep, &[EdgeId], &Brep, FaceId, f64) -> Option<usize>;

/// [`moved_and_rounded`], each round's edge found by `spine` where the move did not keep the
/// topology; an error where it finds none, which leaves the offset to [`grown`].
fn moved_and_rounded_by(
    ctx: &Ctx,
    s: &Brep,
    distance: f64,
    feature: &str,
    spine: SpineFinder,
) -> Result<Brep> {
    let apex = s
        .coedge_ids()
        .any(|c| s.edge(s.coedge(c).edge).curve.is_none() && convex_apex(s, s.coedge_face(c)));
    if apex {
        return Err(Error::Unsupported(
            "an offset of a cone's apex: the ball about it is not built".into(),
        ));
    }
    // When a floor rises above its rim there is no cylindrical wall left for
    // a fillet to touch. Close the wall in the interim solid, then cut the
    // envelope of the original rim back to the raised floor.
    let mut by: HashMap<FaceId, f64> = s.face_ids().map(|f| (f, distance)).collect();
    let mut shallow = Vec::new();
    for f in s.face_ids() {
        if matches!(&s.face(f).surface, Surface::Cylinder(c) if s.face(f).reversed && c.radius >= distance + tol::LINEAR)
            && let Some(bore) = offset_drilled::blind(s, f, distance)
        {
            by.insert(f, bore.radius);
            shallow.push((f, bore));
        }
    }
    let (moved, closed, same_topology) = tweak::offset_faces_traced(ctx, s, &by)?;
    // A hole's rim is rounded by the dimple below; any other convex edge beside a face that
    // closed would leave its round missing.
    let closed: Vec<FaceId> = closed
        .into_iter()
        .filter(|&f| {
            hole_radius(s, f, distance).is_none() && !shallow.iter().any(|(wall, _)| *wall == f)
        })
        .collect();
    let convex = convex_edges(s)?;
    closed_beside(
        s,
        &convex,
        &closed,
        "an offset whose faces close past a convex edge",
    )?;
    // The edges to round are those convex before the move. Where the move kept the solid's
    // topology, a moved edge is its edge before the move, one for one, and is rounded only where
    // that edge was convex: two faces that met tangentially, as the halves of an ellipse drawn in
    // two, still meet so, though their moved surfaces, each fitted on its own, may meet at a kink
    // past the angular tolerance, which the moved solid's own convexity would take for an edge to
    // round. Where the topology changed, the moved solid's convex edges are all there is to go by.
    let edges: Vec<EdgeId> = if same_topology {
        convex.clone()
    } else {
        convex_edges(&moved)?
    };
    // The round about a convex edge of the moved faces is the ball of the distance rolled between
    // them, whose centre runs along the edge before the move: the pipe about that edge, which the
    // fillet takes exactly where it is told the edge. Where the move kept the solid's topology, a
    // moved edge is its edge before the move, one for one; a line's and a circle's rounds are
    // swept in closed form already.
    let spines: Vec<blend::Spine> = if same_topology {
        convex
            .iter()
            .filter_map(|&e| {
                let (was, is) = (s.edge(e), moved.edge(e));
                let spine = was.curve.as_ref()?;
                if matches!(spine, Curve::Line(_) | Curve::Circle(_)) {
                    return None;
                }
                Some(blend::Spine {
                    along: is.curve.clone()?,
                    along_range: is.range,
                    spine: spine.clone(),
                    spine_range: was.range,
                })
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut out = if edges.is_empty() {
        moved
    } else {
        // The blend names its faces under a feature of its own, renamed below after the convex
        // edges of `s`, so a face of `s` that already carries `<feature>.round_<i>` keeps it.
        let rounded = blend::fillet_edges_about(ctx, &moved, &edges, distance, &spines, BLEND)?;
        let index = |g: FaceId, j: usize| -> Option<usize> {
            // A move that kept the topology keeps every edge's id.
            if same_topology && let Some(i) = convex.iter().position(|&e| e == edges[j]) {
                return Some(i);
            }
            spine(s, &convex, &rounded, g, distance)
        };
        renamed(&rounded, feature, index)?
    };
    for (_, bore) in shallow {
        ctx.poll()?;
        let hollow = floored_dimple(s, &bore, &convex, distance, feature)?;
        out = boolean::twins::difference_in(ctx, &out, &hollow)?;
    }
    let walls: Vec<FaceId> = s
        .face_ids()
        .filter(|&f| hole_radius(s, f, distance).is_some())
        .collect();
    // The tubes about the arcs of rounds that closed, and the faces beside those arcs.
    let mut kept = Vec::new();
    let mut beside = Vec::new();
    for &f in &walls {
        let Some(radius) = hole_radius(s, f, distance) else {
            continue;
        };
        for &lp in &s.face(f).loops {
            for &co in &s.lp(lp).coedges {
                let e = s.coedge(co).edge;
                // Only a rim the wall opens at, a convex edge, leaves anything: the points beside
                // a concave one, as a blind bore's floor, are all within the distance of the solid.
                if !convex.contains(&e) {
                    continue;
                }
                let edge = s.edge(e);
                let Some(Curve::Circle(rim)) = &edge.curve else {
                    continue;
                };
                let Some(g) = s
                    .coedge_ids()
                    .filter(|&o| s.coedge(o).edge == e)
                    .map(|o| s.coedge_face(o))
                    .find(|&g| g != f)
                else {
                    continue;
                };
                if edge.range.1 - edge.range.0 < TAU - tol::ANGULAR {
                    // A round's arc, not a whole hole's rim: the faces beside the round, moved
                    // until they meet square where it closed, leave out points near the arc and
                    // over the part of the face beside it that the round bounded.
                    kept.push(round_tube(s, &convex, e, distance, feature)?);
                    if !beside.contains(&g) {
                        beside.push(g);
                    }
                    continue;
                }
                let (_, up) = plane_of(s, g)?;
                // The deepest point of the dimple is on the axis. Where
                // even it lies within tolerance of the moved plane, the
                // cut would ask the boolean to distinguish coincident faces.
                // Rationalize d − √(d² − r²) for a small mouth.
                let q = (distance * distance - radius * radius).sqrt();
                if radius * radius / (distance + q) <= tol::LINEAR {
                    continue;
                }
                ctx.poll()?;
                // At a supporting mouth the only other face that can reach
                // the dimple before its rim is the bore's own floor. A box
                // around a distant round can overlap without its slab doing so.
                let blind = offset_drilled::blind(s, f, f64::INFINITY);
                let hollow = if let Some(bore) = &blind
                    && distance - bore.depth > q + tol::LINEAR
                {
                    floored_dimple(s, bore, &convex, distance, feature)?
                } else {
                    let hollow = dimple(rim.frame.origin, up, radius, distance, feature)?;
                    let hollow = rim_named(hollow, &convex, e, feature);
                    if blind.is_some() {
                        hollow
                    } else {
                        not_near_others(ctx, s, hollow, &[g], &walls, &convex, distance, feature)?
                    }
                };
                if hollow.face_count() > 0 {
                    out = boolean::twins::difference_in(ctx, &out, &hollow)?;
                }
            }
        }
    }
    for &g in &beside {
        kept.push(near::slab(ctx, s, g, distance, feature)?);
    }
    if !kept.is_empty() {
        let mut parts = vec![&out];
        parts.extend(kept.iter());
        out = boolean::twins::union_all_in(ctx, &parts)?;
    }
    Ok(out)
}

/// `hollow` less the points within `distance` of `s` other than near its faces `skip` and `walls`
/// and the edges of `walls`: what of a dimple is near nothing else, as a shallow recess's floor or
/// a boss's edge beside the hole, stays open. The points near the rest are the slabs of its faces,
/// the tubes about its convex edges `convex` and the balls about its corners (Rossignac and
/// Requicha 1986), each taken where its box meets the dimple's.
#[allow(clippy::too_many_arguments)]
fn not_near_others(
    ctx: &Ctx,
    s: &Brep,
    mut hollow: Brep,
    skip: &[FaceId],
    walls: &[FaceId],
    convex: &[EdgeId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    let reach = measure::bbox(&hollow);
    // A box expanded along each axis also reaches diagonally distant
    // corners whose slabs cannot touch the dimple. Use the shortest
    // distance between the two boxes before building any such slab.
    let reaches = |b: Aabb| {
        let a = reach.min - b.max;
        let c = b.min - reach.max;
        Vec3::new(
            a.x.max(c.x).max(0.),
            a.y.max(c.y).max(0.),
            a.z.max(c.z).max(0.),
        )
        .norm()
            <= distance + tol::LINEAR
    };
    let mut near = Vec::new();
    for h in s.face_ids() {
        if !skip.contains(&h) && !walls.contains(&h) && reaches(measure::face_bbox(s, h)) {
            near.push(near::slab(ctx, s, h, distance, feature)?);
        }
    }
    let on_wall = |e: EdgeId| {
        s.coedge_ids()
            .any(|co| s.coedge(co).edge == e && walls.contains(&s.coedge_face(co)))
    };
    for &e in convex {
        let Some((f, g)) = edge_faces(s, e) else {
            continue;
        };
        // The edge lies on both its faces, so in both their boxes.
        let (a, b) = (measure::face_bbox(s, f), measure::face_bbox(s, g));
        let mut both = a;
        both.min = Point3::new(
            a.min.x.max(b.min.x),
            a.min.y.max(b.min.y),
            a.min.z.max(b.min.z),
        );
        both.max = Point3::new(
            a.max.x.min(b.max.x),
            a.max.y.min(b.max.y),
            a.max.z.min(b.max.z),
        );
        if !on_wall(e) && reaches(both) {
            near.push(round_tube(s, convex, e, distance, feature)?);
        }
    }
    for v in near::corners(s, convex, |f| convex_apex(s, f)) {
        let p = s.vertex(v).point;
        let mut at = Aabb::EMPTY;
        at.add(p);
        if reaches(at) {
            near.push(corner_ball(p, distance, feature)?);
        }
    }
    for piece in &near {
        if overlap(&measure::bbox(piece), &reach) {
            ctx.poll()?;
            hollow = boolean::twins::difference_in(ctx, &hollow, piece)?;
            if hollow.face_count() == 0 {
                break;
            }
        }
    }
    Ok(hollow)
}

/// Whether boxes `a` and `b` meet, to within the tolerance.
fn overlap(a: &Aabb, b: &Aabb) -> bool {
    let t = tol::LINEAR;
    a.min.x <= b.max.x + t
        && b.min.x <= a.max.x + t
        && a.min.y <= b.max.y + t
        && b.min.y <= a.max.y + t
        && a.min.z <= b.max.z + t
        && b.min.z <= a.max.z + t
}

/// The tube about convex edge `e` of `s`, every face of it named as the round about that edge:
/// `<feature>.round_<i>` for the `i`th edge of `convex`, the convex edges of `s`.
fn round_tube(s: &Brep, convex: &[EdgeId], e: EdgeId, d: f64, feature: &str) -> Result<Brep> {
    let tube = near::tube(s, e, d, feature)?;
    Ok(match convex.iter().position(|&c| c == e) {
        Some(i) => all_named(tube, FaceName::new(feature, format!("round_{i}"))),
        None => tube,
    })
}

/// The ball about `p`, its face named as a corner's patch: `<feature>.corner`.
fn corner_ball(p: Point3, d: f64, feature: &str) -> Result<Brep> {
    Ok(all_named(
        near::ball(p, d, feature)?,
        FaceName::new(feature, "corner"),
    ))
}

/// `b` with every face named `name` alone.
fn all_named(mut b: Brep, name: FaceName) -> Brep {
    for g in b.face_ids().collect::<Vec<_>>() {
        b.set_face_names(g, [name.clone()].into());
    }
    b
}

/// A dimple about the rim `e` of a hole, its ring, the round about the rim, named as that round
/// is: `<feature>.round_<i>` for the `i`th edge of `convex`.
fn rim_named(mut hollow: Brep, convex: &[EdgeId], e: EdgeId, feature: &str) -> Brep {
    if let Some(i) = convex.iter().position(|&c| c == e) {
        let round = FaceName::new(feature, format!("round_{i}"));
        for t in hollow.face_ids().collect::<Vec<_>>() {
            if hollow.face(t).names.iter().any(|n| n.face == "ring") {
                hollow.set_face_names(t, [round.clone()].into());
            }
        }
    }
    hollow
}

/// The feature the blend of an offset names its faces under before they are renamed after the
/// offset's own: no design's feature.
const BLEND: &str = "\u{1}offset";

/// `b` with each face the blend named under [`BLEND`] named under `feature` instead: the round
/// `round_<j>` about the blend's `j`th edge as `round_<i>`, `i` what `index` gives for the face and
/// `j`, and the corners as they are. An error where `index` gives nothing.
fn renamed(
    b: &Brep,
    feature: &str,
    index: impl Fn(FaceId, usize) -> Option<usize>,
) -> Result<Brep> {
    let mut out = b.clone();
    for g in b.face_ids() {
        let mut names = std::collections::BTreeSet::new();
        for n in &b.face(g).names {
            if n.feature != BLEND {
                names.insert(n.clone());
                continue;
            }
            let face = match n.face.strip_prefix("round_").and_then(|j| j.parse().ok()) {
                Some(j) => {
                    let i = index(g, j).ok_or_else(|| {
                        Error::Unsupported("a round whose edge of the solid is not found".into())
                    })?;
                    format!("round_{i}")
                }
                None => n.face.clone(),
            };
            names.insert(FaceName::new(feature, face));
        }
        out.set_face_names(g, names);
    }
    Ok(out)
}

/// The position in `convex` (edges of `s`) of the edge round face `g` of `b` rolls along at
/// distance `d`. Follow the inward normal to the rolling centre: on a short
/// edge the distances from the surface to its two ends can both round to `d`.
fn round_spine(s: &Brep, convex: &[EdgeId], b: &Brep, g: FaceId, d: f64) -> Option<usize> {
    let uv = boolean::face_domain(b, g).interior_point()?;
    let p = b.face(g).surface.eval(uv.x, uv.y);
    let normal = b.face(g).surface.normal(uv.x, uv.y);
    let centre = p + normal * if b.face(g).reversed { d } else { -d };
    let mut far: Vec<(f64, usize)> = convex
        .iter()
        .enumerate()
        .filter_map(|(i, &e)| {
            let edge = s.edge(e);
            let c = edge.curve.as_ref()?;
            let q = c.eval(c.project(centre, edge.range.0, edge.range.1));
            Some((q.dist(centre), i))
        })
        .collect();
    far.sort_by(|a, b| a.0.total_cmp(&b.0));
    let slack = 1e-6 * d.max(1.0);
    match far[..] {
        [(near, i), ..] if near <= slack && far.get(1).is_none_or(|n| n.0 > near + slack) => {
            Some(i)
        }
        _ => None,
    }
}

/// The radius of face `f` where it is a hole's cylindrical wall that an offset by `distance`
/// closes: no wider than `distance`, or wider by under the tolerance, which closes onto its axis
/// just as the move ends, its dimples coming down to a cusp there.
fn hole_radius(s: &Brep, f: FaceId, distance: f64) -> Option<f64> {
    let face = s.face(f);
    match &face.surface {
        Surface::Cylinder(c) if face.reversed && c.radius < distance + tol::LINEAR => {
            Some(c.radius.min(distance))
        }
        _ => None,
    }
}

/// An error naming `what` when a face of `closed` lies beside one of `edges`: the move followed
/// past it took the edge away, with the round about it the distance from the edge would leave.
fn closed_beside(s: &Brep, edges: &[EdgeId], closed: &[FaceId], what: &str) -> Result<()> {
    if closed.is_empty() {
        return Ok(());
    }
    let beside = s
        .coedge_ids()
        .filter(|&co| edges.contains(&s.coedge(co).edge))
        .any(|co| closed.contains(&s.coedge_face(co)));
    if beside {
        return Err(Error::Unsupported(format!(
            "{what}: a face beside it closes, and the round about the edge is not built"
        )));
    }
    Ok(())
}

/// What the offset by `d` leaves open over a hole's rim of radius `r` about `o`, opening along
/// `up`: the hole's cylinder beyond the rim, farther than `d` from it. In the meridian (ρ out from
/// the axis, z up from the rim's plane), the region above the arc of radius `d` about the rim.
fn dimple(o: Point3, up: Vec3, r: f64, d: f64, feature: &str) -> Result<Brep> {
    let q = (d * d - r * r).sqrt();
    rim_cut(o, up, r, d, Vec2::new(0., q), feature)
}

/// In the meridian the floor rises to z = d − depth. Clip the circle
/// (ρ − r)² + z² = d² there without moving its centre off the rim.
fn floored_dimple(
    s: &Brep,
    bore: &offset_drilled::Blind,
    convex: &[EdgeId],
    d: f64,
    feature: &str,
) -> Result<Brep> {
    let z = d - bore.depth;
    let rho = bore.radius - (bore.depth * (2. * d - bore.depth)).sqrt();
    let cut = rim_cut(
        bore.centre,
        bore.up,
        bore.radius,
        d,
        Vec2::new(rho, z),
        feature,
    )?;
    let mut cut = rim_named(cut, convex, bore.rim, feature);
    for f in cut.face_ids().collect::<Vec<_>>() {
        if cut.face(f).names.iter().any(|n| n.face == "floor") {
            cut.set_face_names(f, s.face(bore.floor).names.clone());
        }
    }
    Ok(cut)
}

fn rim_cut(o: Point3, up: Vec3, r: f64, d: f64, end: Vec2, feature: &str) -> Result<Brep> {
    let from = end.y.atan2(end.x - r);
    let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
        a: Vec2::new(a[0], a[1]),
        b: Vec2::new(b[0], b[1]),
    };
    let mut segments = vec![
        named(
            Segment::Arc {
                center: Vec2::new(r, 0.0),
                radius: d,
                start: from,
                sweep: PI / 2.0 - from,
            },
            "ring",
        ),
        named(line([r, d], [r, d + 1.0]), "wall"),
        named(line([r, d + 1.0], [0.0, d + 1.0]), "top"),
        named(line([0.0, d + 1.0], [0.0, end.y]), "axis"),
    ];
    if end.x > 0. {
        segments.push(named(line([0., end.y], [end.x, end.y]), "floor"));
    }
    let meridian = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let f = Frame::from_axis(o, up)?;
    revolve(&meridian, &Frame::new(o, -f.y, f.x)?, o, f.z, TAU, feature)
}

/// The solid `faces` sweep moving from 0 to `thickness` along their outward normals, inward where
/// it is negative: `s` with them moved, less `s`, or `s` less `s` with them moved in.
pub fn thicken(s: &Brep, faces: &[FaceId], thickness: f64) -> Result<Brep> {
    twins::thicken(&Ctx::NONE, s, faces, thickness)
}

/// [`thicken`] under `ctx`, which its booleans poll; it records no progress.
pub(crate) fn thicken_in(ctx: &Ctx, s: &Brep, faces: &[FaceId], thickness: f64) -> Result<Brep> {
    let by: HashMap<FaceId, f64> = faces.iter().map(|&f| (f, thickness)).collect();
    let (moved, _, kept) = tweak::offset_faces_traced(ctx, s, &by)?;
    let (big, small) = if thickness > 0.0 {
        (&moved, s)
    } else {
        (s, &moved)
    };
    let own: Vec<bool> = s.face_ids().map(|f| faces.contains(&f)).collect();
    let slab = (kept && thickness != 0.0).then(|| Pairing {
        big,
        small,
        own_big: own.clone(),
        own_small: own,
        same: s
            .face_ids()
            .filter(|f| !faces.contains(f))
            .map(|f| (f, f))
            .collect(),
        kept,
    });
    match slab.and_then(|p| between(&p)) {
        Some(out) => Ok(out),
        None => boolean::twins::difference_in(ctx, big, small),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{boolean::half_space, measure, sweep::extrude};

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

    #[test]
    fn a_block_offset_is_the_block_rounded_by_the_distance() {
        // 4 × 3 × 2 offset by 0.5: V + S·d + π(a + b + c)·d² + (4/3)π·d³, Steiner's formula.
        let b = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]], 2.0);
        let d = 0.5;
        let want = 24.0 + 52.0 * d + PI * 9.0 * d * d + 4.0 / 3.0 * PI * d.powi(3);
        close(measure::volume(&offset(&b, d, "o").unwrap()), want);
    }

    #[test]
    fn an_l_s_rounded_edges_swing_round_its_concave_edge() {
        // An L of arms 8 × 3, 5 tall, every convex edge rounded 1: the union of the balls of
        // radius 1 inside it. The two arm boxes rounded, less their overlap (the corner column
        // rounded, with (1 − π/4)·r² short of a square along the concave edge, and 4r³/3 of that
        // at its ends), and at each end of the concave edge what the ball keeps swinging round
        // it, (1 − π/4)·r³·(5/3 − π/2). A box rounded r all over: the inner box, its faces moved
        // out r, its edges' quarter cylinders and its corners' eighth balls.
        // Its area likewise, the swing's torus, (π/2)·r²(π/2 − 1), standing for two cylinder
        // pieces of r²(π/2 − 1), and the flat face keeping the corner's r × r square less its
        // quarter disk. The arms' widths, depths, heights and radii include draws of the
        // conformance suite's L-prisms the swing once failed on.
        let cases = [
            (8.0, 3.0, 8.0, 5.0, 1.0),
            (
                6.199379767061393,
                3.2446824245098926,
                5.944930609453334,
                2.787400445599377,
                0.983805266315506,
            ),
            (
                8.410642646708611,
                2.4606909192521025,
                9.679346455567444,
                7.230068216963447,
                0.2821417462255193,
            ),
            (
                9.564764789551234,
                3.3401708771362455,
                6.900089620242228,
                3.7297726032339753,
                0.7396202116839262,
            ),
            (
                7.342452085970791,
                2.923584026607261,
                6.1264770305629295,
                2.2167560977768446,
                0.8678845173029267,
            ),
            (
                5.52965122853034,
                2.429579012791682,
                9.404723647837528,
                5.938985170662157,
                0.6834351663091055,
            ),
            (
                6.3990454944784565,
                2.3841696916601958,
                8.181436493454777,
                4.839043994693185,
                0.7102451360532922,
            ),
            (
                6.538663752237994,
                3.1564303512067906,
                9.224051200212097,
                5.94676849583945,
                1.2821630460001838,
            ),
        ];
        for (w, t, d, h, r) in cases {
            let b = prism(&[[0.0, 0.0], [w, 0.0], [w, t], [t, t], [t, d], [0.0, d]], h);
            let edges = convex_edges(&b).unwrap();
            let out = blend::fillet_with(
                &b,
                blend::Edges::Ids(&edges),
                blend::Radius::Constant(r),
                &blend::FilletOptions::default().corner_other(blend::CornerOther::Sweep),
                "fil",
            )
            .unwrap();
            assert!(
                crate::check::check(&out).is_empty(),
                "{:?}",
                crate::check::check(&out)
            );
            let rounded = |x: f64, y: f64, z: f64| {
                let (a, b, c) = (x - 2.0 * r, y - 2.0 * r, z - 2.0 * r);
                (
                    a * b * c
                        + 2.0 * r * (a * b + b * c + c * a)
                        + PI * r * r * (a + b + c)
                        + 4.0 / 3.0 * PI * r.powi(3),
                    2.0 * (a * b + b * c + c * a) + 2.0 * PI * r * (a + b + c) + 4.0 * PI * r * r,
                )
            };
            let k = 1.0 - PI / 4.0;
            let ((va, sa), (vb, sb), (vc, sc)) =
                (rounded(w, t, h), rounded(t, d, h), rounded(t, t, h));
            let core_h = h - 2.0 * r;
            let miter = blend::fillet_edges(&b, &edges, r, "fil").unwrap();
            assert!(crate::check::check(&miter).is_empty());
            let v = va + vb - vc - k * (core_h * r * r + 4.0 / 3.0 * r.powi(3));
            let a = sa + sb - sc - k * (2.0 * core_h * r + 4.0 * r * r);
            close(measure::volume(&miter), v);
            close(measure::area(&miter), a);
            let volume = v + 2.0 * k * (5.0 / 3.0 - PI / 2.0) * r.powi(3);
            let area = a - 2.0 * ((2.0 - PI / 2.0) * (PI / 2.0 - 1.0) - k) * r * r;
            close(measure::volume(&out), volume);
            close(measure::area(&out), area);
            // Written and read back, the swing's torus, whose pole lies on its boundary, is
            // the same solid.
            let text = crate::step::write(&out, "l").unwrap();
            let back = crate::step::read(text.as_bytes(), "l").unwrap();
            assert!(back.rejected.is_empty(), "{:?}", back.rejected);
            close(measure::volume(&back.brep), volume);
        }
    }

    #[test]
    fn an_l_prism_offset_turned_away_is_the_same_size() {
        let (w, t, h) = (9.536367478693311, 2.7154798898513985, 6.344052519590756);
        let b = prism(
            &[[0.0, 0.0], [w, 0.0], [w, t], [t, t], [t, h], [0.0, h]],
            5.222922150702244,
        );
        let d = 0.5756566176826041;
        let here = measure::volume(&offset(&b, d, "o").unwrap());
        let mut moved = b.clone();
        moved.transform(&crate::math::Transform {
            r: [
                [
                    -0.2124025946267396,
                    -0.9641070956655728,
                    -0.15931932049542274,
                ],
                [
                    0.9494953687642673,
                    -0.1650876859267214,
                    -0.26684190197674823,
                ],
                [0.2309625131726732, -0.20795086930006934, 0.9504802751589895],
            ],
            t: Vec3::new(-45.51695804202156, 41.045298753592036, -21.51869167292315),
        });
        close(measure::volume(&offset(&moved, d, "o").unwrap()), here);
    }

    #[test]
    fn a_shell_wall_closing_a_neck_rounds_the_mouths_about_its_corners() {
        // A neck 2 wide between two squares, walled 1.5 thick from inside: the walls cross in the
        // neck, which stays solid, and each pocket's mouth to it is bounded by arcs of radius 1.5
        // about the neck's corners. A pocket is the square 7 × 7 and the bulge between x = 8.5 and
        // the arcs about (10, 4) and (10, 6), which meet at (10 − √5/2, 5): β = 3 − √5/2 −
        // (9/4)·asin(2/3). Both pockets run 4.5 deep in the plate of 208 × 6.
        let dumbbell = prism(
            &[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 4.0],
                [14.0, 4.0],
                [14.0, 0.0],
                [24.0, 0.0],
                [24.0, 10.0],
                [14.0, 10.0],
                [14.0, 6.0],
                [10.0, 6.0],
                [10.0, 10.0],
                [0.0, 10.0],
            ],
            6.0,
        );
        let top = FaceName::new("p", "end");
        let top: Vec<FaceId> = dumbbell
            .face_ids()
            .filter(|&f| dumbbell.face(f).names.contains(&top))
            .collect();
        assert_eq!(top.len(), 1);
        let shelled = shell(&dumbbell, &top, 1.5, Wall::Inward, "w").unwrap();
        let beta = 3.0 - 5f64.sqrt() / 2.0 - 2.25 * (2.0f64 / 3.0).asin();
        close(
            measure::volume(&shelled),
            208.0 * 6.0 - 4.5 * 2.0 * (49.0 + beta),
        );
        // A wall 0.5 thick leaves the neck open: the cavity is two squares 9 on a side and a
        // channel 5 × 1 between them, 5.5 deep, in the plate of 208 × 6.
        let shelled = shell(&dumbbell, &top, 0.5, Wall::Inward, "w").unwrap();
        close(
            measure::volume(&shelled),
            208.0 * 6.0 - 5.5 * (2.0 * 81.0 + 5.0),
        );
    }

    #[test]
    fn a_bore_s_moved_wall_running_into_a_shell_s_wall_merges_with_it() {
        // The block 20 × 20 × 10 bored through by a hole of radius 3 about (15.5, 10), walled 1
        // thick from inside, open at its top. The bore's wall, moved to radius 4, reaches past the
        // inside wall x = 19 by the segment of the disk of radius 4 at 3.5 from its centre,
        // 16·acos(7/8) − 7√15/4; the cavity is the square 18 × 18 less the rest of that disk, 9
        // deep.
        let bore = Profile::named_circle(Vec2::new(15.5, 10.0), 6.0, "bore").loops;
        let section = Profile::rect(Vec2::new(10.0, 10.0), 20.0, 20.0).with_holes(bore);
        let block = extrude(&section, &Frame::WORLD, 10.0, "p").unwrap();
        let top = face(&block, "end");
        let shelled = shell(&block, &[top], 1.0, Wall::Inward, "w").unwrap();
        let segment = 16.0 * (7.0f64 / 8.0).acos() - 7.0 * 15f64.sqrt() / 4.0;
        close(
            measure::volume(&shelled),
            4000.0 - 90.0 * PI - 9.0 * (324.0 - 16.0 * PI + segment),
        );
    }

    #[test]
    fn a_notch_s_faces_taken_out_leave_the_block_whole() {
        let b = prism(
            &[
                [0.0, 0.0],
                [6.0, 0.0],
                [6.0, 4.0],
                [4.0, 4.0],
                [4.0, 3.0],
                [2.0, 3.0],
                [2.0, 4.0],
                [0.0, 4.0],
            ],
            1.0,
        );
        let notch = [face(&b, "e3"), face(&b, "e4"), face(&b, "e5")];
        close(measure::volume(&delete_faces(&b, &notch).unwrap()), 24.0);
    }

    fn feature_faces(b: &Brep, feature: &str) -> Vec<FaceId> {
        b.face_ids()
            .filter(|&f| b.face(f).names.iter().any(|n| n.feature == feature))
            .collect()
    }

    /// `b` with the faces of `feature` deleted: its volume and area.
    fn deleted(b: &Brep, feature: &str) -> (f64, f64) {
        let out = delete_faces(b, &feature_faces(b, feature)).unwrap();
        assert!(
            crate::check::check(&out).is_empty(),
            "{:?}",
            crate::check::check(&out)
        );
        (measure::volume(&out), measure::area(&out))
    }

    #[test]
    fn a_boss_and_a_concave_round_deleted_take_material_away() {
        use crate::primitive::cylinder;
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        // A plate of radius 8 and 4 thick with a boss of radius 3 and 8 tall standing on it.
        let plate = cylinder(&at(-4.0), 8.0, 4.0, "plate").unwrap();
        let boss = cylinder(&at(0.0), 3.0, 8.0, "boss").unwrap();
        let solid = boolean::union(&plate, &boss).unwrap();
        let (v, a) = deleted(&solid, "boss");
        close(v, 256.0 * PI);
        close(a, 192.0 * PI);
        // An L of outline area 150 and perimeter 70, 8 tall, its inside corner rounded 2.
        let pts = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 5.0],
            [5.0, 5.0],
            [5.0, 15.0],
            [0.0, 15.0],
        ];
        let l = prism(&pts, 8.0);
        let rounded = blend::fillet(&l, &[("p.e2", "p.e3")], 2.0, "round").unwrap();
        let (v, a) = deleted(&rounded, "round");
        close(v, 150.0 * 8.0);
        close(a, 2.0 * 150.0 + 70.0 * 8.0);
    }

    #[test]
    fn deleted_flats_close_where_the_surfaces_round_them_bulge_past_their_edges() {
        use crate::primitive::{cone, cylinder, sphere};
        // A shaft of radius 5 and 20 long with |x| > 4 milled away: whole again, 500π.
        let shaft = cylinder(&Frame::WORLD, 5.0, 20.0, "shaft").unwrap();
        let right = half_space(&shaft, Point3::new(4.0, 0.0, 0.0), Vec3::X).unwrap();
        let left = half_space(&shaft, Point3::new(-4.0, 0.0, 0.0), -Vec3::X).unwrap();
        let milled = boolean::difference_all(&shaft, &[&right, &left]).unwrap();
        let (v, a) = deleted(&milled, "half");
        close(v, 500.0 * PI);
        close(a, 250.0 * PI);
        // A ball of radius 5 cut flat at z = 3: its flat's edge lies in its own plane.
        let ball = sphere(&Frame::WORLD, 5.0, "ball").unwrap();
        let above = half_space(&ball, Point3::new(0.0, 0.0, 3.0), Vec3::Z).unwrap();
        let (v, a) = deleted(&boolean::difference(&ball, &above).unwrap(), "half");
        close(v, 500.0 * PI / 3.0);
        close(a, 100.0 * PI);
        // A frustum of radii 6 and 3, 6 tall, its top rim rounded 1: (π·6/3)(6² + 6·3 + 3²).
        let frustum = cone(&Frame::WORLD, 6.0, 3.0, 6.0, "f").unwrap();
        let rounded = blend::fillet(&frustum, &[("f.top", "f.side")], 1.0, "round").unwrap();
        let (v, a) = deleted(&rounded, "round");
        close(v, 126.0 * PI);
        close(a, 45.0 * PI + 9.0 * PI * 45f64.sqrt());
        // A cone of radius 6 up to its apex 8 above, its foot rounded 1: the cone again, its first
        // vertex the apex, where the side's normal says nothing of which side its material is.
        // Volume π·6²·8/3; area the base 36π and the side π·6·10.
        let point = cone(&Frame::WORLD, 6.0, 0.0, 8.0, "c").unwrap();
        let rounded = blend::fillet(&point, &[("c.bottom", "c.side")], 1.0, "round").unwrap();
        let (v, a) = deleted(&rounded, "round");
        close(v, 96.0 * PI);
        close(a, 96.0 * PI);
    }

    #[test]
    fn a_rounded_box_s_top_rim_deleted_runs_its_corner_cylinders_up_only() {
        // The box 20 × 12 × 8, its upright edges rounded 3, then its top rim rounded 1. Deleted,
        // the rim leaves the box with its outline a rectangle with quarter circles of radius 3 at
        // its corners: area 20·12 − (4 − π)·3², perimeter 2(14 + 6) + 2π·3.
        let body = crate::primitive::block(&Frame::WORLD, Vec3::new(20.0, 12.0, 8.0), "b");
        let uprights = [
            ("b.u_min", "b.v_min"),
            ("b.v_min", "b.u_max"),
            ("b.u_max", "b.v_max"),
            ("b.v_max", "b.u_min"),
        ];
        let walls = blend::fillet(&body.unwrap(), &uprights, 3.0, "corner").unwrap();
        let rounded = blend::fillet(&walls, &[("b.end", "b.v_min")], 1.0, "rim").unwrap();
        let outline = 240.0 - (4.0 - PI) * 9.0;
        let (v, a) = deleted(&rounded, "rim");
        close(v, 8.0 * outline);
        close(a, 2.0 * outline + 8.0 * (40.0 + 6.0 * PI));
    }

    #[test]
    fn a_face_thickened_is_a_slab_on_it() {
        // The 4 × 2 side of a 4 × 3 × 2 block thickened 0.5 outward, then 1 inward.
        let b = prism(&[[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [0.0, 3.0]], 2.0);
        let side = face(&b, "e0");
        close(measure::volume(&thicken(&b, &[side], 0.5).unwrap()), 4.0);
        close(measure::volume(&thicken(&b, &[side], -1.0).unwrap()), 8.0);
    }

    #[test]
    fn a_dome_thickened_in_by_its_radius_is_the_half_ball() {
        // The half ball of radius 5: its dome moved 5 in closes on the centre, and the solid
        // between them is the half ball itself, 250π/3.
        let meridian = Profile::outline(vec![
            NamedSegment::line(Vec2::new(0.0, 0.0), Vec2::new(5.0, 0.0), "base"),
            NamedSegment::arc(Vec2::ZERO, 5.0, 0.0, PI / 2.0, "sheet"),
            NamedSegment::line(Vec2::new(0.0, 5.0), Vec2::new(0.0, 0.0), "axis"),
        ]);
        let plane = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let h = revolve(&meridian, &plane, Point3::ZERO, Vec3::Z, TAU, "p").unwrap();
        let out = thicken(&h, &[face(&h, "sheet")], -5.0).unwrap();
        close(measure::volume(&out), 250.0 * PI / 3.0);
        // The dome moved in closes to a point and is gone: no face is left smaller than the
        // tolerance.
        assert!(crate::check::check(&out).is_empty());
        for f in out.face_ids() {
            let face = out.face(f);
            assert!(
                measure::face_area(&out, f) > crate::tol::LINEAR,
                "{:?}",
                face.surface
            );
        }
        assert_eq!(out.face_count(), 2);
    }

    #[test]
    fn a_cone_grown_caps_its_apex_with_a_ball() {
        // The cone of base radius R = 3 and height H = 4 grown by d = 1, by Steiner's formula:
        // its integrated mean curvature is the side's πH and the base rim's torus turning through
        // π − β, β = atan(H/R) the angle inside the cone at the rim; the apex is a ball's cap.
        let c = crate::primitive::cone(&Frame::WORLD, 3.0, 0.0, 4.0, "c").unwrap();
        let out = offset(&c, 1.0, "o").unwrap();
        let (r, h, l, d) = (3.0f64, 4.0f64, 5.0, 1.0f64);
        let m = PI * (h + r * (PI - (h / r).atan()));
        let s = PI * (r * r + r * l);
        let v = PI * r * r * h / 3.0;
        close(
            measure::volume(&out),
            v + s * d + m * d * d + 4.0 / 3.0 * PI * d.powi(3),
        );
        close(measure::area(&out), s + 2.0 * m * d + 4.0 * PI * d * d);
    }

    /// The solid turned a whole turn about z from the polygon `pts` in (ρ, z).
    fn turned_polygon(pts: &[[f64; 2]]) -> Brep {
        let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
        let names: Vec<String> = (0..pts.len()).map(|i| format!("m{i}")).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let plane = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let profile = Profile::polygon(&pts, &names);
        revolve(&profile, &plane, Point3::ZERO, Vec3::Z, TAU, "p").unwrap()
    }

    #[test]
    fn a_groove_grown_shut_leaves_the_notch_its_rims_round() {
        // A drum of radius 10 and height 10 with a groove 1.6 wide and 3 deep about z = 5, grown
        // by 1: the groove's walls cross, and its rims' tori meet in a crease at ρ = 10.6. By
        // Pappus, 2π times the section's moment about the axis: the drum with no groove grown
        // (the rectangle 10 × 12, the strip 1 × 10 beside it and the rims' quarter disks), less the notch
        // between the rims' disks over z = 5 ± a, a = 0.8, of moment 20a − 10(a√(1 − a²) +
        // asin a) + a³/3 a side; and 2π times the moment of the outline for the area.
        let drum = turned_polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.2],
            [7.0, 4.2],
            [7.0, 5.8],
            [10.0, 5.8],
            [10.0, 10.0],
            [0.0, 10.0],
        ]);
        let out = offset(&drum, 1.0, "o").unwrap();
        let a: f64 = 0.8;
        let whole = 705.0 + 5.0 * PI + 2.0 / 3.0;
        let notch = 20.0 * a - 10.0 * (a * (1.0 - a * a).sqrt() + a.asin()) + a.powi(3) / 3.0;
        close(measure::volume(&out), TAU * (whole - notch));
        let outline = 100.0 + 2.0 * (5.0 * PI + 1.0) + 11.0 * (10.0 - 2.0 * a);
        close(
            measure::area(&out),
            TAU * (outline + 2.0 * (10.0 * a.asin() + a)),
        );
    }

    #[test]
    fn a_torus_grown_past_its_hole_is_an_apple() {
        // A tube about the circle of radius R grown past R: every point within s of the circle,
        // s the tube's radius and the growth together. Its section is the disk of radius s about
        // (R, 0) less the part past the axis, which it crosses at heights ±c, c = √(s² − R²), at
        // the half angle φ = acos(R/s) from the disk's centre. The same apple wherever the torus
        // stands: at the origin, and tilted some 70 from it.
        let v = Vec3::from_array;
        let frames = [
            ([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ([41.3, -37.9, 46.2], [0.3, -0.5, 1.0], [1.0, 0.0, 0.0]),
            ([-48.7, 22.1, -35.4], [-0.8, 0.1, 0.6], [0.0, 1.0, 0.0]),
            ([12.9, 49.6, -44.4], [0.2, 0.9, -0.4], [0.0, 0.0, 1.0]),
        ]
        .map(|(o, z, x)| Frame::new(v(o), v(z), v(x)).unwrap());
        for (r, tube, d) in [(4.0f64, 2.0, 3.0), (5.0, 2.0, 5.0)] {
            let s = tube + d;
            let c = (s * s - r * r).sqrt();
            let phi = (r / s).acos();
            for f in &frames {
                let t = crate::primitive::torus(f, r, tube, "t").unwrap();
                let out = offset(&t, d, "o").unwrap();
                close(
                    measure::volume(&out),
                    TAU * (PI * r * s * s + 2.0 * c.powi(3) / 3.0 - r * (s * s * phi - r * c)),
                );
                close(
                    measure::area(&out),
                    TAU * (2.0 * r * s * (PI - phi) + 2.0 * s * c),
                );
            }
        }
    }

    #[test]
    fn a_cylinder_cut_aslant_grown_past_its_ellipse_s_bend_holds_steiner_s_formula() {
        // The cylinder of radius 3 from z = −10 up to the plane z = x·tan 45°, grown by 4: more
        // than the cut ellipse's least radius of curvature, 9/(3√2). The body is convex, so by
        // Steiner's formula its volume is V + S·d + M·d² + 4πd³/3: V = 90π, S = 69π + 9π√2, and
        // M the side's 10π, the bottom rim's 3π²/2 and half of J, the ellipse's turning angle
        // between its faces' normals, acos(−sin α cos φ), integrated along its length element
        // 3√(1 + tan²α sin²φ) dφ.
        let a = PI / 4.0;
        let c =
            crate::primitive::cylinder(&Frame::WORLD.translated(-Vec3::Z * 10.0), 3.0, 20.0, "c")
                .unwrap();
        let above = half_space(&c, Point3::ZERO, Vec3::new(-a.sin(), 0.0, a.cos())).unwrap();
        let cut = boolean::difference(&c, &above).unwrap();
        let d = 4.0;
        let out = offset(&cut, d, "o").unwrap();
        let mut turn =
            |p: f64| (-a.sin() * p.cos()).acos() * 3.0 * (1.0 + (a.tan() * p.sin()).powi(2)).sqrt();
        let j = crate::numeric::integrate(&mut turn, 0.0, TAU, 1e-13);
        let m = 10.0 * PI + 1.5 * PI * PI + 0.5 * j;
        let s = 69.0 * PI + 9.0 * PI / a.cos();
        close(
            measure::volume(&out),
            90.0 * PI + s * d + m * d * d + 4.0 / 3.0 * PI * d.powi(3),
        );
        close(measure::area(&out), s + 2.0 * m * d + 4.0 * PI * d * d);
    }

    #[test]
    fn an_elliptic_cylinder_of_two_halves_grown_rounds_both_rims_whole() {
        // The ellipse of semi-axes 5 and 3 drawn as two half ellipses, extruded 10 and made one
        // face round, grown by 1: each rim's chain is the two halves, its contact on the side
        // starting where the side's loop meets it. By Steiner's formula, with p the ellipse's
        // perimeter: V + S·d + M·d² + 4πd³/3, V = πabh, S = 2πab + ph, M = πh + πp/2.
        let half = |start: f64| {
            let arc = Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: 5.0,
                minor: 3.0,
                start,
                sweep: PI,
            };
            NamedSegment::new(arc, "side")
        };
        let base = Profile::outline(vec![half(0.0), half(PI)]);
        let halves = extrude(&base, &Frame::WORLD, 10.0, "p").unwrap();
        let body = boolean::unify(&halves).unwrap();
        let out = offset(&body, 1.0, "o").unwrap();
        let (a, b, h, d) = (5.0f64, 3.0f64, 10.0, 1.0);
        let mut speed = |t: f64| (a * a * t.sin().powi(2) + b * b * t.cos().powi(2)).sqrt();
        let p = crate::numeric::integrate(&mut speed, 0.0, TAU, 1e-13);
        let (s, m) = (2.0 * PI * a * b + p * h, PI * h + PI * p / 2.0);
        close(
            measure::volume(&out),
            PI * a * b * h + s * d + m * d * d + 4.0 / 3.0 * PI * d.powi(3),
        );
        close(measure::area(&out), s + 2.0 * m * d + 4.0 * PI * d * d);
    }

    #[test]
    fn an_elliptic_cylinder_shrunk_past_its_curvature_keeps_its_parallel_trimmed() {
        // The ellipse of semi-axes 5 and 3 extruded 10, shrunk by 2.5 as the cylinder less its
        // complement grown by 2.5. The ellipse's least radius of curvature is 9/5, so its parallel
        // 2.5 in loops past both ends of the long axis; the section left is bounded by the
        // parallel's arcs between where they cross that axis, and its area is ½∮(x dy − y dx)
        // along them, with o′ = e′·(1 − d·κ) and κ = ab/|e′|³.
        let (a, b, d) = (5.0f64, 3.0f64, 2.5f64);
        let half = |start: f64| {
            let arc = Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: a,
                minor: b,
                start,
                sweep: PI,
            };
            NamedSegment::new(arc, "side")
        };
        let base = Profile::outline(vec![half(0.0), half(PI)]);
        let body = boolean::unify(&extrude(&base, &Frame::WORLD, 10.0, "p").unwrap()).unwrap();
        let room = crate::primitive::block(
            &Frame::WORLD.translated(Vec3::new(-10.0, -10.0, -5.0)),
            Vec3::new(20.0, 20.0, 20.0),
            "room",
        )
        .unwrap();
        let outside = boolean::difference(&room, &body).unwrap();
        let near = offset(&outside, d, "o").unwrap();
        let out = boolean::difference(&body, &near).unwrap();
        let o = |t: f64| {
            let n = Vec2::new(b * t.cos(), a * t.sin());
            let e1 = Vec2::new(-a * t.sin(), b * t.cos());
            let k = a * b / e1.norm().powi(3);
            let p = Vec2::new(a * t.cos(), b * t.sin()) - n * (d / n.norm());
            (p, e1 * (1.0 - d * k))
        };
        let (mut lo, mut hi) = (1e-9, 0.5 * PI);
        for _ in 0..200 {
            let m = 0.5 * (lo + hi);
            if o(m).0.y < 0.0 {
                lo = m;
            } else {
                hi = m;
            }
        }
        let mut green = |t: f64| {
            let (p, dp) = o(t);
            p.cross(dp)
        };
        let area = crate::numeric::integrate(&mut green, lo, PI - lo, 1e-13);
        close(measure::volume(&out), area * 5.0);
    }

    #[test]
    fn a_plate_grown_by_its_hole_s_radius_fills_the_hole_and_dimples_to_a_cusp() {
        // A plate a × b × c with a hole of radius ρ = d through it, grown by d: the box grown by
        // Steiner's formula, V₀ = abc + 2(ab + bc + ca)d + π(a + b + c)d² + 4πd³/3, with the hole
        // filled, less over each end of it the dimple inside the horn torus of radius d about the
        // rim: in the meridian, under z = d and above the quarter circle of radius d about (d, 0),
        // of volume 2π∫₀^d ρ(d − √(d² − (d − ρ)²)) dρ = 2πd³(5/6 − π/4). Its area: the box's grown,
        // A₀ = 2(ab + bc + ca) + 2π(a + b + c)d + 4πd², less the disk πd² over each end and plus
        // the torus inside the rim, 2π∫ρ ds = 2πd²(π/2 − 1).
        for (a, b, c, d) in [(20.0, 20.0, 4.0, 3.0), (30.0, 24.0, 2.0, 10.0)] {
            let plate =
                crate::primitive::block(&Frame::WORLD, Vec3::new(a, b, c), "plate").unwrap();
            let at = Frame::WORLD.translated(Vec3::new(a / 2.0, b / 2.0, -1.0));
            let drill = crate::primitive::cylinder(&at, d, c + 2.0, "hole").unwrap();
            let s = boolean::difference(&plate, &drill).unwrap();
            let out = offset(&s, d, "o").unwrap();
            assert!(crate::check::check(&out).is_empty());
            let v0 = a * b * c
                + 2.0 * (a * b + b * c + c * a) * d
                + PI * (a + b + c) * d * d
                + 4.0 / 3.0 * PI * d.powi(3);
            let a0 = 2.0 * (a * b + b * c + c * a) + 2.0 * PI * (a + b + c) * d + 4.0 * PI * d * d;
            let dimple = TAU * d.powi(3) * (5.0 / 6.0 - PI / 4.0);
            close(measure::volume(&out), v0 - 2.0 * dimple);
            let rim = TAU * d * d * (PI / 2.0 - 1.0) - PI * d * d;
            close(measure::area(&out), a0 + 2.0 * rim);
        }
    }
    /// A ball of radius 5 and a can of radius 5 and height 10, each less the block over y ≥ 0
    /// and its upper part: z ≥ 0 on the ball, z ≥ 5 on the can.
    fn trimmed_ball_and_can() -> (Brep, Brep) {
        use crate::primitive::{block, cylinder, sphere};
        let cut = |z: f64| {
            block(
                &Frame::WORLD.translated(Vec3::new(-20.0, 0.0, z)),
                Vec3::new(40.0, 20.0, 30.0),
                "cut",
            )
            .unwrap()
        };
        let ball =
            boolean::difference(&sphere(&Frame::WORLD, 5.0, "ball").unwrap(), &cut(0.0)).unwrap();
        let can = boolean::difference(
            &cylinder(&Frame::WORLD, 5.0, 10.0, "can").unwrap(),
            &cut(5.0),
        )
        .unwrap();
        (ball, can)
    }

    #[test]
    fn a_ball_and_can_less_a_quarter_grow_over_every_part_left() {
        // Q is the block's wedge, y > 0 above the cut. Off Q a point's nearest point of the solid
        // is the whole body's, so there the grown solid is the whole body grown. In Q it is the
        // points within d of the two flats F1 on y = 0 and F2 on the cut: at least the slab d
        // deep on each, less their overlap inside the box 10 long and d by d square, and at most
        // half of each flat's parallel body, A·d + π·P·d²/4 + 2π·d³/3 for a flat of area A and
        // perimeter P (Steiner's formula; Schneider, Convex Bodies: The Brunn–Minkowski Theory,
        // 2nd ed., 2014, §4.2).
        let (ball, can) = trimmed_ball_and_can();
        let d = 0.2;
        let half = |a: f64, p: f64| a * d + PI * p * d * d / 4.0 + 2.0 * PI * d.powi(3) / 3.0;
        let half_disk = (12.5 * PI, 5.0 * PI + 10.0);
        // The ball: three quarters of the ball of radius 5 + d off Q; both flats half disks.
        let off = 0.75 * 4.0 / 3.0 * PI * (5.0 + d).powi(3);
        let ball_in = (
            off + 2.0 * half_disk.0 * d - 10.0 * d * d,
            off + 2.0 * half(half_disk.0, half_disk.1),
        );
        // The can: the whole can grown, V + S·d + M·d² + 4π·d³/3, less half of its part above
        // z = 5; F1 the 10 by 5 rectangle, F2 a half disk.
        let grown = PI * (5.0 + d).powi(2) * 10.0
            + 2.0 * PI * 25.0 * d
            + PI * PI * 5.0 * d * d
            + 4.0 * PI * d.powi(3) / 3.0;
        let top = PI * (5.0 + d).powi(2) * 5.0
            + PI * 25.0 * d
            + PI * PI * 5.0 * d * d / 2.0
            + 2.0 * PI * d.powi(3) / 3.0;
        let off = grown - 0.5 * top;
        let can_in = (
            off + 50.0 * d + half_disk.0 * d - 10.0 * d * d,
            off + half(50.0, 30.0) + half(half_disk.0, half_disk.1),
        );
        for (solid, (lo, hi)) in [(&ball, ball_in), (&can, can_in)] {
            let out = offset(solid, d, "o").unwrap();
            assert!(crate::check::check(&out).is_empty());
            let v = measure::volume(&out);
            assert!(lo <= v && v <= hi, "{v} not in [{lo}, {hi}]");
        }
    }

    #[test]
    fn a_can_less_a_quarter_shrunk_keeps_every_part_left() {
        // Shrunk by d the can keeps the points d inside both the can and the block's wedge's
        // complement: the can of radius R = 5 − d from z = d to 10 − d, less the points within d
        // of the wedge y > 0, z > 5. Those fill the can's part over y > −d from z = 5 − d up, a
        // circle's segment times 5, less the corner K at y < 0, z < 5 farther than d from the
        // wedge's edge, of depth d − √(d² − y²) in z.
        let (_, can) = trimmed_ball_and_can();
        let d = 0.2;
        let r = 5.0 - d;
        let segment = PI * r * r / 2.0 + d * (r * r - d * d).sqrt() + r * r * (d / r).asin();
        let mut corner = |y: f64| 2.0 * (r * r - y * y).sqrt() * (d - (d * d - y * y).sqrt());
        let k = crate::numeric::integrate(&mut corner, -d, 0.0, 1e-13);
        let out = offset(&can, -d, "o").unwrap();
        assert!(crate::check::check(&out).is_empty());
        close(
            measure::volume(&out),
            PI * r * r * (10.0 - 2.0 * d) - 5.0 * segment + k,
        );
    }
}
