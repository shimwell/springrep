//! [`super::offset`] of a convex block drilled straight through by round holes, built in closed
//! form.
//!
//! The solid `S` is a convex polyhedron `K` less open round cylinders, each hole running straight
//! through `K` between two of its faces, its caps, which stand square to its axis. Grown by `d`,
//! it is `K` grown by `d` ([`super::offset_convex`]) less, for each hole of radius `r`:
//!
//! - over each cap, the points beyond the cap's plane, over the hole's mouth and farther than `d`
//!   from its rim: the region the round about the rim leaves open. In the meridian (ρ out from
//!   the axis, `z` out from the cap) it lies above the arc of radius `d` about the rim at
//!   `(r, 0)`, the torus of major radius `r` and minor radius `d` from the moved cap at `(r, d)`
//!   down to the axis, a dimple, where the hole closes (`r < d`), or down to `(r − d, 0)`;
//! - where the hole only narrows (`r > d`), the points of the hole farther than `d` from its wall:
//!   the hole of radius `r − d`, from one cap's plane to the other's.
//!
//! The grown solid's faces are those the general offset makes and named as it names them: each
//! face of `K` moved out keeps its names, the round about the `i`th convex edge of `S` is
//! `<feature>.round_<i>`, the torus about a rim among them, each ball's patch `<feature>.corner`,
//! and a narrowed hole's wall keeps the wall's names.
//!
//! Why that is the grown solid, and why its faces meet only along the edges they share. Let `H` be
//! a hole's open cylinder, unbounded along its axis, `D` its open disc on a cap `C` and `Π` the
//! cap's plane. `S` lies in `K` less every `H`, and `K` between its caps' planes.
//!
//! - Each disc lies inside its cap with room to spare (tested below), so the cylinder between a
//!   hole's two discs, the hull of the discs, lies in `K`, and its points off the discs lie inside
//!   `K`: a segment from inside one face to inside another, parallel one, can touch `K`'s boundary
//!   only within a face holding both its ends, and none does. So `S` is `K` less the holes'
//!   finite cylinders, `K` and `S` share every boundary point but the discs', and a hole meets
//!   `K`'s boundary only in its discs.
//! - A point `p` outside `K` has one nearest point `q` in `K` (Schneider, *Convex Bodies: The
//!   Brunn–Minkowski Theory*, 2nd ed., 2014, §1.2). Where `q` is not in a disc it is in `S`, and
//!   `p` is as far from `S` as from `K`. Where `q` is in disc `D` of cap `C`, `p − q` is `C`'s
//!   normal, so `p` lies beyond `Π` over `D`; and conversely, a point beyond `Π` over `D` has its
//!   foot on `Π` for its nearest point in `K`. There `S` lies in the half-space behind `Π` less
//!   `H`, whose nearest point to `p` is on the rim: a point of the plane outside the hole lies
//!   at least `r − ρ` across from `p` and a point of the wall at least `r − ρ` across and as far
//!   along. So `p` is as far from `S` as from the rim, which lies in `S`.
//! - A point inside `K` and inside a hole's finite cylinder is `r − ρ` from `S`: `S` lies outside
//!   `H`, and the wall's point beside `p` is in `S`. Every other point of `K` is in `S`.
//!
//! That gives the solid above. The regions taken out are apart: two holes' finite cylinders are
//! apart (tested below), and two regions beyond caps `C`, `C'` over discs `D`, `D'` are apart,
//! since a point of both would have its nearest point of `K` in `D` and in `D'`, inside two faces
//! at once, or in two discs of one cap, which are apart. Each torus lies beyond its cap over its
//! disc but for its rim on the moved cap, where it meets the cap, and, narrowed, its rim on the
//! disc, where it meets the wall. The grown block's faces lie `d` from `K`, the tori nearer it but
//! for those rims, the walls inside `K` but for their rims on the discs. So a torus meets the
//! grown block's faces only in its rim on the moved cap, a wall meets its own tori only in their
//! rims on the discs and nothing else, the tori of different holes or caps meet nowhere, and the
//! grown block's faces meet one another only along their own edges ([`super::offset_convex`]).
//! No two faces pass through each other. The checker tests the result all the same, and the offset
//! falls to the general way where it fails.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::offset_convex::{checked, grown_faces, polytope_of};
use crate::{
    error::{Error, Result},
    geom::{Circle, Curve, Cylinder, Line, Surface, Torus},
    math::{Frame, Point3, Vec2, Vec3},
    pick::convex_edges,
    tol,
    topo::{Brep, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.into()))
}

/// How far apart the preconditions want what must not meet, or must not coincide: holes from each
/// other and from their caps' outlines, and a hole's radius from the distance.
const ROOM: f64 = 10.0 * tol::LINEAR;

/// How nearly square to a hole's axis its caps must be: square enough that a circle about the axis
/// on a cap's plane, moved out, stays well within the tolerance of the moved plane in a model of
/// [`tol::MODEL_SIZE`].
const SQUARE: f64 = 1e-3 * tol::ANGULAR;

/// One end of a hole: the cap it opens in, where the axis meets the cap's plane, how far along
/// the axis that is, and the cap's outward normal, the axis or the axis turned back.
struct End {
    cap: FaceId,
    rim: EdgeId,
    centre: Point3,
    height: f64,
    up: Vec3,
}

/// A hole straight through the block: its wall, the wall's cylinder's frame and radius, and its
/// ends, the one the axis leaves by first.
struct Hole {
    wall: FaceId,
    frame: Frame,
    radius: f64,
    ends: [End; 2],
}

/// The hole whose wall is face `f` of `s`, where it is one this module builds: a cylinder turned
/// inward bounded by one loop of its two whole rims and a seam along the axis, each rim a circle
/// about the axis that is a loop of its own in a plane face standing square to the axis, the axis
/// leaving by one end and coming in by the other.
fn hole(s: &Brep, f: FaceId) -> Result<Hole> {
    let Hole {
        wall,
        frame,
        radius,
        ends: [mut top, mut bottom],
    } = bore(s, f)?;
    let z = frame.z;
    if top.up.dot(z) < 0.0 {
        std::mem::swap(&mut top, &mut bottom);
    }
    if top.up.dot(z) < 0.0
        || bottom.up.dot(z) > 0.0
        || !beyond(top.height - bottom.height, ROOM)
        || [top.cap, bottom.cap]
            .iter()
            .any(|&cap| s.face(cap).loops.len() == 1)
    {
        return unsupported("a hole that does not run from one cap to another across the block");
    }
    Ok(Hole {
        wall,
        frame,
        radius,
        ends: [top, bottom],
    })
}

/// A blind bore with a whole disc for its floor, opening in a supporting plane.
/// Above the mouth no other part can be nearer than the rim or floor: a point
/// outside the cylinder is at least as far as the rim, one below the floor at
/// least as far as the floor.
pub(super) struct Blind {
    pub rim: EdgeId,
    pub floor: FaceId,
    pub centre: Point3,
    pub up: Vec3,
    pub radius: f64,
    pub depth: f64,
}

pub(super) fn blind(s: &Brep, f: FaceId, max_depth: f64) -> Option<Blind> {
    let Hole {
        radius,
        ends: [mut mouth, mut floor],
        ..
    } = bore(s, f).ok()?;
    if s.face(mouth.cap).loops.len() == 1 {
        std::mem::swap(&mut mouth, &mut floor);
    }
    let up = mouth.up;
    let depth = (mouth.centre - floor.centre).dot(up);
    if s.face(mouth.cap).loops.len() < 2
        || s.face(floor.cap).loops.len() != 1
        || floor.up.dot(up) <= 0.0
        || depth <= tol::LINEAR
        || depth >= max_depth
        || s.solid_ids().count() != 1
        || crate::measure::extent(s, up).1 > mouth.centre.dot(up) + tol::LINEAR
    {
        return None;
    }
    Some(Blind {
        rim: mouth.rim,
        floor: floor.cap,
        centre: mouth.centre,
        up,
        radius,
        depth,
    })
}

/// The common wall and rim checks for through and blind bores.
fn bore(s: &Brep, f: FaceId) -> Result<Hole> {
    let face = s.face(f);
    let Surface::Cylinder(cyl) = &face.surface else {
        return unsupported("a face is not a plane or a cylinder");
    };
    let [lp] = face.loops[..] else {
        return unsupported("a hole's wall has more than one loop");
    };
    let coedges = &s.lp(lp).coedges;
    if !face.reversed || coedges.len() != 4 {
        return unsupported("a cylinder that is not a hole's wall of two rims and a seam");
    }
    let (z, r) = (cyl.frame.z, cyl.radius);
    let mut rims: Vec<EdgeId> = Vec::new();
    let mut seam: Vec<EdgeId> = Vec::new();
    for &c in coedges {
        let e = s.coedge(c).edge;
        match &s.edge(e).curve {
            Some(Curve::Circle(_)) => rims.push(e),
            Some(Curve::Line(l)) if l.dir.cross(z).norm() <= SQUARE => seam.push(e),
            _ => return unsupported("a hole's wall bounded by other than rims and a seam"),
        }
    }
    let (&[a, b], &[s0, s1]) = (&rims[..], &seam[..]) else {
        return unsupported("a hole's wall bounded by other than two rims and a seam");
    };
    if a == b || s0 != s1 || s.edge_uses(s0).len() != 2 {
        return unsupported("a hole's wall bounded by other than two rims and a seam");
    }
    let end = |rim: EdgeId| -> Result<End> {
        let edge = s.edge(rim);
        let Some(Curve::Circle(circle)) = &edge.curve else {
            unreachable!("the rims are circles");
        };
        let uses = s.edge_uses(rim);
        let (seam_edge, seam_ends) = (s.edge(s0), [s.edge(s0).start, s.edge(s0).end]);
        if uses.len() != 2
            || edge.start != edge.end
            || !beyond(edge.range.1 - edge.range.0, TAU - 2.0 * tol::ANGULAR)
            || !seam_ends.contains(&edge.start)
            || seam_edge.start == seam_edge.end
        {
            return unsupported("a hole's rim that is not a whole circle used twice");
        }
        let Some(cap) = uses.iter().map(|&c| s.coedge_face(c)).find(|&g| g != f) else {
            return unsupported("a hole's rim lies on the wall alone");
        };
        let cap_face = s.face(cap);
        let Surface::Plane(plane) = &cap_face.surface else {
            return unsupported("a hole opens in a face that is not a plane");
        };
        // The rim is an inner loop, or the entire outline of a floor disc.
        let alone = cap_face
            .loops
            .iter()
            .skip(usize::from(cap_face.loops.len() > 1))
            .any(|&l| s.lp(l).coedges.len() == 1 && s.coedge(s.lp(l).coedges[0]).edge == rim);
        if !alone {
            return unsupported("a hole's rim is not a loop of its own in its cap");
        }
        let n = if cap_face.reversed {
            -plane.frame.z
        } else {
            plane.frame.z
        };
        if n.cross(z).norm() > SQUARE {
            return unsupported("a hole's cap does not stand square to its axis");
        }
        let up = if n.dot(z) > 0.0 { z } else { -z };
        // Where the axis meets the cap's plane, and the rim the cap and the wall meet in there.
        let height = (plane.frame.origin - cyl.frame.origin).dot(n) / z.dot(n);
        let centre = cyl.frame.origin + z * height;
        if circle.frame.origin.dist(centre) > tol::LINEAR
            || (circle.radius - r).abs() > tol::LINEAR
            || circle.frame.z.cross(z).norm() > SQUARE
        {
            return unsupported("a hole's rim is not where its wall meets its cap");
        }
        Ok(End {
            cap,
            rim,
            centre,
            height,
            up,
        })
    };
    Ok(Hole {
        wall: f,
        frame: cyl.frame,
        radius: r,
        ends: [end(a)?, end(b)?],
    })
}

/// `s` grown by `d > 0` where it is a convex block drilled straight through by round holes between
/// caps square to their axes, apart from each other and from the caps' outlines, none of radius
/// within [`ROOM`] of `d`; named as every grown solid is (see [`super::offset`]). An error for any
/// other solid, and where the result fails the checker, which leaves the offset to the general
/// way.
pub(super) fn grown_drilled(s: &Brep, d: f64, feature: &str) -> Result<Brep> {
    if s.solid_ids().count() != 1 || s.shell_ids().count() != 1 || s.has_tolerances() {
        return unsupported("not one solid of one shell held to the tolerance");
    }
    let mut block = Vec::new();
    let mut holes = Vec::new();
    for f in s.face_ids() {
        match s.face(f).surface {
            Surface::Plane(_) => block.push(f),
            _ => holes.push(hole(s, f)?),
        }
    }
    if holes.is_empty() {
        return unsupported("no hole");
    }
    // Every loop of a block's face but its outline is a hole's rim; each rim one such loop.
    let rims: Vec<EdgeId> = holes
        .iter()
        .flat_map(|h| h.ends.iter().map(|e| e.rim))
        .collect();
    let inner: usize = block.iter().map(|&f| s.face(f).loops.len() - 1).sum();
    if inner != rims.len() {
        return unsupported("a block's face with a loop that is not a hole's rim");
    }
    let convex = convex_edges(s)?;
    let p = polytope_of(s, block, || Ok(convex.clone()))?;
    // The polyhedron's edges and vertices, and each hole's two rims, seam and two vertices, are
    // every edge and vertex.
    if p.edge_count() + 3 * holes.len() != s.edge_ids().count()
        || p.corner.len() + 2 * holes.len() != s.vertex_ids().count()
    {
        return unsupported("an edge or vertex outside the block's outlines and the holes");
    }
    let round = |e: EdgeId| convex.iter().position(|&c| c == e);
    for h in &holes {
        let r = h.radius;
        if !beyond((r - d).abs(), ROOM) {
            return unsupported("a hole the distance closes just as the move ends");
        }
        for end in &h.ends {
            if round(end.rim).is_none() {
                return unsupported("a hole's rim is not a convex edge");
            }
            // The rim's disc within the cap's outline, `ROOM` clear of each side. The outline
            // runs anticlockwise seen from outside, the cap's inside on its left.
            let outline = &s.lp(s.face(end.cap).loops[0]).coedges;
            for &c in outline {
                let (a, b) = (
                    s.vertex(s.coedge_start(c)).point,
                    s.vertex(s.coedge_end(c)).point,
                );
                let Some(along) = (b - a).unit() else {
                    return unsupported("a cap's side of no length");
                };
                if !beyond((end.centre - a).dot(end.up.cross(along)), r + ROOM) {
                    return unsupported("a hole near its cap's outline");
                }
            }
        }
    }
    for (i, h) in holes.iter().enumerate() {
        for g in &holes[i + 1..] {
            let axis = |h: &Hole| (h.ends[0].centre, h.ends[1].centre);
            let ((a0, a1), (b0, b1)) = (axis(h), axis(g));
            let (gap, _, _) = crate::mesh::bvh::segments(a0, a1, b0, b1);
            if !beyond(gap, h.radius + g.radius + ROOM) {
                return unsupported("two holes near each other");
            }
        }
    }

    let (mut out, mut faces, moved) = grown_faces(s, &p, d, feature)?;
    for h in &holes {
        let (r, x) = (h.radius, h.frame.x);
        let narrowed = r > d;
        // Each end's circle on the wall moved in, where the hole narrows, with its vertex.
        let mut wall_rims: Vec<(EdgeId, VertexId)> = Vec::new();
        for end in &h.ends {
            let up = end.up;
            // The torus about the rim, its axis out of the cap: `u` about the axis from `x`, `v`
            // about the rim from the radial direction towards `up`. The patch runs from the moved
            // cap at `v = π/2` to the narrowed wall at `v = π`, or to the axis, where
            // `r + d·cos v = 0`.
            let tf = Frame {
                origin: end.centre,
                x,
                y: up.cross(x),
                z: up,
            };
            let reach = if narrowed { PI } else { (-r / d).acos() };
            let rim = Circle {
                frame: tf.translated(up * d),
                radius: r,
            };
            let on_cap = end.centre + up * d + x * r;
            let vc = out.add_vertex(on_cap);
            let ec = out.add_edge(Curve::Circle(rim), (0.0, TAU), vc, vc);
            let meridian = Circle {
                frame: Frame {
                    origin: end.centre + x * r,
                    x,
                    y: up,
                    z: x.cross(up),
                },
                radius: d,
            };
            let foot = Curve::Circle(meridian.clone()).eval(reach);
            let (inner, foot_v) = if narrowed {
                // The wall's circle, as the wall's cylinder runs it: along `u` where `up` is the
                // axis, against the torus's `u` where it is the axis turned back.
                let at = h.frame.translated(h.frame.z * end.height);
                let v = out.add_vertex(at.origin + x * (r - d));
                let circle = Circle {
                    frame: at,
                    radius: r - d,
                };
                let e = out.add_edge(Curve::Circle(circle), (0.0, TAU), v, v);
                wall_rims.push((e, v));
                let along = up.dot(h.frame.z) > 0.0;
                let pc = if along {
                    affine(Vec2::new(0.0, PI), Vec2::new(1.0, 0.0))
                } else {
                    affine(Vec2::new(TAU, PI), Vec2::new(-1.0, 0.0))
                };
                (spec(e, along, pc), v)
            } else {
                let v = out.add_vertex(end.centre + up * (d * reach.sin()));
                let e = out.add_degenerate_edge(v, (0.0, TAU));
                let pc = affine(Vec2::new(0.0, reach), Vec2::new(1.0, 0.0));
                (spec(e, true, pc), v)
            };
            debug_assert!(out.vertex(foot_v).point.dist(foot) <= tol::LINEAR);
            let em = out.add_edge(Curve::Circle(meridian), (FRAC_PI_2, reach), vc, foot_v);
            let Some(k) = round(end.rim) else {
                unreachable!("each rim is a convex edge");
            };
            let torus = out.add_face(
                Surface::Torus(Torus {
                    frame: tf,
                    major: r,
                    minor: d,
                }),
                false,
                [FaceName::new(feature, format!("round_{k}"))],
            );
            // Anticlockwise in (u, v): along the moved cap, up the seam at `u = 2π`, back along
            // the far rim, down the seam at `u = 0`.
            out.add_loop(
                torus,
                vec![
                    spec(
                        ec,
                        false,
                        affine(Vec2::new(0.0, FRAC_PI_2), Vec2::new(1.0, 0.0)),
                    ),
                    spec(em, false, affine(Vec2::new(TAU, 0.0), Vec2::new(0.0, 1.0))),
                    inner,
                    spec(em, true, affine(Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0))),
                ],
            );
            faces.push(torus);
            // The moved cap's hole about the torus's rim.
            let cap = moved[&end.cap];
            let Surface::Plane(plane) = &out.face(cap).surface else {
                unreachable!("a moved cap is a plane");
            };
            let l = plane.frame.to_local(on_cap);
            let seed = Vec2::new(l.x, l.y);
            out.add_loop(cap, vec![spec(ec, true, PCurve::Projected { seed })]);
        }
        if let [(top, vt), (bottom, vb)] = wall_rims[..] {
            // The narrowed wall, turned inward as the hole's: clockwise in (u, v), up the seam at
            // `u = 0`, along the top rim, down the seam at `u = 2π`, back along the bottom rim.
            let (ht, hb) = (h.ends[0].height, h.ends[1].height);
            let from = out.vertex(vb).point;
            let seam = Curve::Line(Line {
                origin: from,
                dir: h.frame.z,
            });
            let es = out.add_edge(seam, (0.0, ht - hb), vb, vt);
            let wall = out.add_face(
                Surface::Cylinder(Cylinder {
                    frame: h.frame,
                    radius: r - d,
                }),
                true,
                s.face(h.wall).names.iter().cloned(),
            );
            out.add_loop(
                wall,
                vec![
                    spec(es, false, affine(Vec2::new(0.0, hb), Vec2::new(0.0, 1.0))),
                    spec(top, false, affine(Vec2::new(0.0, ht), Vec2::new(1.0, 0.0))),
                    spec(es, true, affine(Vec2::new(TAU, hb), Vec2::new(0.0, 1.0))),
                    spec(
                        bottom,
                        true,
                        affine(Vec2::new(0.0, hb), Vec2::new(1.0, 0.0)),
                    ),
                ],
            );
            faces.push(wall);
        }
    }
    let shell = out.add_shell(faces);
    out.add_solid(vec![shell]);
    checked(out)
}

/// Whether `x` exceeds `bound`: false where either is not a number.
fn beyond(x: f64, bound: f64) -> bool {
    x > bound
}

fn spec(edge: EdgeId, reversed: bool, pcurve: PCurve) -> CoedgeSpec {
    CoedgeSpec {
        edge,
        reversed,
        pcurve,
    }
}

fn affine(origin: Vec2, dir: Vec2) -> PCurve {
    PCurve::Affine { origin, dir }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::{difference, union},
        edit::offset_convex::tests::assert_routes_agree,
        math::Transform,
        primitive,
        profile::Profile,
        sweep::extrude,
    };

    /// The closed form agrees with every general way of growing `s` by `d` that succeeds: the same
    /// faces of the same kinds, named alike, and the same volume and area; and it passes the whole
    /// checker, the search for faces passing through each other with it. It has as many edges and
    /// vertices as the way the offset takes without it, the union of pieces only where moving the
    /// faces fails (the union may leave a face's seam split where pieces met).
    fn same_as_general(s: &Brep, d: f64) {
        let fast = grown_drilled(s, d, "o").unwrap();
        assert_routes_agree(&fast, s, d);
        let general = super::super::moved_and_rounded(&crate::ctx::Ctx::NONE, s, d, "o")
            .or_else(|_| super::super::grown(&crate::ctx::Ctx::NONE, s, d, "o"))
            .unwrap();
        assert_eq!(fast.edge_ids().count(), general.edge_ids().count());
        assert_eq!(fast.vertex_ids().count(), general.vertex_ids().count());
    }

    /// A `w × h` plate `t` thick, drilled through by holes of the given centres and radii.
    fn plate(w: f64, h: f64, t: f64, holes: &[(f64, f64, f64)]) -> Brep {
        let outline = Profile::rect(Vec2::new(w / 2.0, h / 2.0), w, h);
        let bores = holes.iter().enumerate().flat_map(|(i, &(x, y, r))| {
            Profile::named_circle(Vec2::new(x, y), 2.0 * r, &format!("bore{i}")).loops
        });
        extrude(&outline.with_holes(bores), &Frame::WORLD, t, "b").unwrap()
    }

    #[test]
    fn a_drilled_block_grows_as_the_general_offset_grows_it() {
        let mut b = plate(6.0, 5.0, 4.0, &[(3.0, 2.5, 1.0)]);
        // The hole narrowed, and filled save a dimple at each end.
        same_as_general(&b, 0.6);
        same_as_general(&b, 1.4);
        b.transform(&Transform::rotation(
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(0.2, -0.5, 0.8),
            0.7,
        ));
        same_as_general(&b, 0.3);
        same_as_general(&b, 2.5);
    }

    #[test]
    fn a_block_drilled_by_a_cut_grows_alike() {
        let block = primitive::block(&Frame::WORLD, Vec3::new(6.0, 5.0, 4.0), "b").unwrap();
        let at = Frame::WORLD.translated(Vec3::new(2.5, 2.0, -1.0));
        let bore = primitive::cylinder(&at, 1.2, 6.0, "c").unwrap();
        let drilled = difference(&block, &bore).unwrap();
        same_as_general(&drilled, 0.7);
        same_as_general(&drilled, 1.9);
    }

    #[test]
    fn a_prism_drilled_by_several_holes_grows_alike() {
        // A hexagonal prism, two holes along its axis and one across it, between two of its
        // sides: each hole between its own two caps.
        let hex: Vec<Vec2> = (0..6)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / 6.0;
                Vec2::new(5.0 * a.cos(), 5.0 * a.sin())
            })
            .collect();
        let names = ["a", "b", "c", "d", "e", "f"];
        let section = Profile::polygon(&hex, &names);
        let bores = [(-2.0, 0.5, 0.8), (1.8, -0.6, 0.6)]
            .iter()
            .enumerate()
            .flat_map(|(i, &(x, y, r))| {
                Profile::named_circle(Vec2::new(x, y), 2.0 * r, &format!("bore{i}")).loops
            });
        let prism = extrude(&section.with_holes(bores), &Frame::WORLD, 8.0, "p").unwrap();
        let across = Frame::new(Vec3::new(0.0, -6.0, 6.0), Vec3::Y, Vec3::X).unwrap();
        let bore = primitive::cylinder(&across, 0.5, 12.0, "x").unwrap();
        let drilled = difference(&prism, &bore).unwrap();
        for d in [0.3, 0.55, 0.7, 1.2] {
            same_as_general(&drilled, d);
        }
    }

    #[test]
    fn a_solid_the_closed_form_does_not_hold_for_is_left_to_the_general_offset() {
        let refused = |s: &Brep, d: f64| grown_drilled(s, d, "o").is_err();
        // No hole, a hole the distance closes just as the move ends, and holes near the outline
        // or each other.
        let block = primitive::block(&Frame::WORLD, Vec3::new(6.0, 5.0, 4.0), "b").unwrap();
        assert!(refused(&block, 1.0));
        assert!(refused(&plate(6.0, 5.0, 4.0, &[(3.0, 2.5, 1.0)]), 1.0));
        assert!(refused(
            &plate(6.0, 5.0, 4.0, &[(1.0 + 5e-7, 2.5, 1.0)]),
            0.5
        ));
        let two = plate(6.0, 5.0, 4.0, &[(2.0, 2.5, 0.8), (3.6 + 5e-7, 2.5, 0.8)]);
        assert!(refused(&two, 0.5));
        // A blind bore, a hole leaning across its caps, a boss on the block.
        let at = |x: f64, y: f64, z: f64| Frame::WORLD.translated(Vec3::new(x, y, z));
        let blind = difference(
            &block,
            &primitive::cylinder(&at(3.0, 2.5, 1.0), 1.0, 4.0, "c").unwrap(),
        )
        .unwrap();
        assert!(refused(&blind, 0.5));
        let leaning = Frame::new(Vec3::new(2.0, 2.5, -1.0), Vec3::new(0.3, 0.0, 1.0), Vec3::X);
        let leaning = primitive::cylinder(&leaning.unwrap(), 0.8, 7.0, "c").unwrap();
        assert!(refused(&difference(&block, &leaning).unwrap(), 0.5));
        let boss = primitive::block(&at(0.5, 0.5, 4.0), Vec3::new(1.0, 1.0, 1.0), "k").unwrap();
        let drilled = plate(6.0, 5.0, 4.0, &[(3.0, 2.5, 1.0)]);
        assert!(refused(&union(&drilled, &boss).unwrap(), 0.5));
    }

    /// A pseudo-random generator for the tests: Knuth's MMIX linear congruential generator.
    struct Lcg(u64);

    impl Lcg {
        fn unit(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.unit()
        }
    }

    #[test]
    fn random_drilled_blocks_grow_alike_every_way() {
        let mut rng = Lcg(0xd811);
        let mut built = 0;
        for _ in 0..12 {
            let (w, h, t) = (
                rng.range(4.0, 9.0),
                rng.range(4.0, 9.0),
                rng.range(2.0, 6.0),
            );
            let n = 1 + (rng.unit() * 2.0) as usize;
            let holes: Vec<(f64, f64, f64)> = (0..n)
                .map(|_| {
                    let r = w.min(h) * rng.range(0.05, 0.2);
                    (rng.range(r, w - r), rng.range(r, h - r), r)
                })
                .collect();
            let mut b = plate(w, h, t, &holes);
            b.transform(&Transform::rotation(
                Vec3::new(rng.unit(), rng.unit(), rng.unit()),
                Vec3::new(rng.unit() - 0.5, rng.unit() - 0.5, rng.unit() + 0.1),
                rng.range(0.0, 3.0),
            ));
            let r = holes[0].2;
            let d = r * if rng.unit() < 0.5 {
                rng.range(0.2, 0.95)
            } else {
                rng.range(1.05, 2.0)
            };
            // Holes drawn near each other or the outline are refused, and left to the general way.
            if grown_drilled(&b, d, "o").is_ok() {
                same_as_general(&b, d);
                built += 1;
            }
        }
        assert!(built >= 6, "{built}");
    }
}
