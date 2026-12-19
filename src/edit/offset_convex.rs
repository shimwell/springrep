//! [`super::offset`] of a convex polyhedron built face by face in closed form.
//!
//! The points within `d` of a convex body `K` are its Minkowski sum with the ball of radius `d`
//! (Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, 2nd ed., 2014, §4.2). For a convex
//! polyhedron its boundary is made of three kinds of piece: each face moved out by `d` along its
//! normal, a strip of the cylinder of radius `d` about each edge between the two moved faces, and
//! a patch of the sphere of radius `d` about each vertex between its edges' cylinders. These are
//! the faces the general offset makes, named as every grown solid is.

use crate::hash::HashMap;

use crate::{
    check,
    error::{Error, Result},
    geom::{Circle, Curve, Cylinder, Line, Plane, Sphere, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    pick::convex_edges,
    tol,
    topo::{Brep, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.into()))
}

/// A convex polyhedron read from a solid: every face a plane bounded by its first loop, every edge
/// of those loops a line between two faces, and three faces or more at every vertex.
pub(super) struct Polytope {
    /// The faces, in the solid's order.
    faces: Vec<FaceId>,
    /// Each face's outward unit normal and its plane's offset `n · p`.
    normal: HashMap<FaceId, (Vec3, f64)>,
    /// Each edge's two coedges' faces: the face whose loop runs it from its start to its end, and
    /// the other.
    sides: HashMap<EdgeId, (FaceId, FaceId)>,
    /// Each vertex's faces.
    pub(super) corner: HashMap<VertexId, Vec<FaceId>>,
    /// The edges, each with its place among the solid's convex edges ([`convex_edges`]), which
    /// numbers its round.
    edges: Vec<(usize, EdgeId)>,
}

impl Polytope {
    /// How many edges the polyhedron has.
    pub(super) fn edge_count(&self) -> usize {
        self.sides.len()
    }
}

/// The polyhedron `s` is, where it is a convex one this module builds: one solid of one shell,
/// planar faces each bounded by one loop of lines, every edge convex and every vertex on the inner
/// side of every face's plane.
fn polytope(s: &Brep) -> Result<Polytope> {
    if s.solid_ids().count() != 1 || s.shell_ids().count() != 1 || s.has_tolerances() {
        return unsupported("not one solid of one shell held to the tolerance");
    }
    let faces: Vec<FaceId> = s.face_ids().collect();
    if faces.iter().any(|&f| s.face(f).loops.len() != 1) {
        return unsupported("a face has more than one loop");
    }
    let p = polytope_of(s, faces, || convex_edges(s))?;
    if p.sides.len() != s.edge_ids().count() || p.corner.len() != s.vertex_ids().count() {
        return unsupported("an edge or vertex outside the faces' loops");
    }
    Ok(p)
}

/// The convex polyhedron that `faces` of `s` bound, each by its first loop, where they bound one
/// this module builds: planar faces, loops of lines each run once each way, three faces or more at
/// every vertex, every edge among those `convex` gives (the convex edges of `s`, whose order
/// numbers the rounds) and every vertex on the inner side of every face's plane. The faces' other
/// loops, and the faces of `s` not among them, are the caller's to account for.
pub(super) fn polytope_of(
    s: &Brep,
    faces: Vec<FaceId>,
    convex: impl FnOnce() -> Result<Vec<EdgeId>>,
) -> Result<Polytope> {
    let mut normal = HashMap::default();
    let mut sides: HashMap<EdgeId, (Option<FaceId>, Option<FaceId>)> = HashMap::default();
    let mut corner: HashMap<VertexId, Vec<FaceId>> = HashMap::default();
    for &f in &faces {
        let face = s.face(f);
        let Surface::Plane(p) = &face.surface else {
            return unsupported("a face is not a plane");
        };
        let Some(&lp) = face.loops.first() else {
            return unsupported("a face has no loop");
        };
        let n = if face.reversed { -p.frame.z } else { p.frame.z };
        normal.insert(f, (n, n.dot(p.frame.origin)));
        for &c in &s.lp(lp).coedges {
            let co = s.coedge(c);
            if !matches!(s.edge(co.edge).curve, Some(Curve::Line(_))) {
                return unsupported("an edge is not a line");
            }
            let entry = sides.entry(co.edge).or_default();
            let slot = if co.reversed {
                &mut entry.1
            } else {
                &mut entry.0
            };
            if slot.replace(f).is_some() {
                return unsupported("an edge is run one way twice");
            }
            corner.entry(s.coedge_start(c)).or_default().push(f);
        }
    }
    let sides: HashMap<EdgeId, (FaceId, FaceId)> = sides
        .into_iter()
        .map(|(e, sd)| match sd {
            (Some(a), Some(b)) if a != b => Ok((e, (a, b))),
            _ => unsupported("an edge does not lie between two faces"),
        })
        .collect::<Result<_>>()?;
    if corner.values().any(|fs| fs.len() < 3) {
        return unsupported("a vertex where fewer than three faces meet");
    }
    // Every vertex on the inner side of every face's plane: the solid is the intersection of its
    // faces' half-spaces, so convex.
    for &(n, h) in normal.values() {
        if corner
            .keys()
            .any(|&v| n.dot(s.vertex(v).point) - h > tol::LINEAR)
        {
            return unsupported("the solid is not convex");
        }
    }
    let edges: Vec<(usize, EdgeId)> = convex()?
        .iter()
        .enumerate()
        .filter(|(_, e)| sides.contains_key(e))
        .map(|(i, &e)| (i, e))
        .collect();
    if edges.len() != sides.len() {
        return unsupported("an edge is not convex");
    }
    Ok(Polytope {
        faces,
        normal,
        sides,
        corner,
        edges,
    })
}

/// An arc about a vertex as the sphere there runs it: along its parameter or against it, from
/// one vertex to the other.
#[derive(Clone, Copy)]
struct Arc {
    edge: EdgeId,
    reversed: bool,
    from: VertexId,
    to: VertexId,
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

/// `out` where the checker finds it sound, and otherwise an error.
pub(super) fn checked(out: Brep) -> Result<Brep> {
    let issues = check::check(&out);
    if issues.is_empty() {
        Ok(out)
    } else {
        Err(Error::InvalidResult(
            issues.into_iter().map(|i| i.to_string()).collect(),
        ))
    }
}

/// A line edge from `a` to `b`, by arc length.
fn line(out: &mut Brep, a: (VertexId, Point3), b: (VertexId, Point3)) -> Result<(EdgeId, f64)> {
    let len = a.1.dist(b.1);
    let Some(dir) = (b.1 - a.1).unit() else {
        return unsupported("an edge of no length");
    };
    let curve = Curve::Line(Line { origin: a.1, dir });
    Ok((out.add_edge(curve, (0.0, len), a.0, b.0), len))
}

/// The pcurve of the line from `origin` along unit `dir` on the plane of `frame`.
fn on_plane(frame: &Frame, origin: Point3, dir: Vec3) -> PCurve {
    let l = frame.to_local(origin);
    affine(
        Vec2::new(l.x, l.y),
        Vec2::new(dir.dot(frame.x), dir.dot(frame.y)),
    )
}

/// `s` grown by `d > 0` where it is a convex polyhedron, named as every grown solid is (see
/// [`super::offset`]): each face moved out keeps its names, the cylinder about the `i`th convex
/// edge is `<feature>.round_<i>` and the sphere about each vertex `<feature>.corner`. A convex
/// body's sum with a ball has these faces whatever `d`, even where moving the faces out would
/// close an edge between them. An error where `s` is not such a polyhedron or the result fails the
/// checker.
///
/// No two of its faces pass through each other. Every point `p` within `d` of a convex body `K`
/// but not in it has one nearest point `q` in `K`, and is `q + d·u` for `u` a unit vector of
/// `K`'s normal cone at `q`; so the map `(q, u) ↦ q + d·u` from those pairs onto the boundary of
/// the sum is one to one (Schneider 2014, §1.2 on the metric projection, and §4.2). The faces
/// built here are the images of disjoint families of pairs but for their rims: a moved face, `q`
/// on face `F` and `u` its normal; an edge's cylinder, `q` on the edge and `u` between its two
/// faces' normals; a corner's sphere, `q` the vertex and `u` in its normal cone. Two families
/// share pairs only where one cell lies on the other, `q` on an edge of `F` with `u` its normal,
/// or `q` the vertex of an edge with `u` between its faces' normals: exactly the edges, arcs and
/// vertices the faces are built to share. So two faces meet only along edges they share, and the
/// polyhedron's test above, a vertex at most the tolerance outside a face's plane, keeps every
/// face within the tolerance of where the proof puts it. The checker tests the result all the
/// same.
pub(super) fn grown_polytope(s: &Brep, d: f64, feature: &str) -> Result<Brep> {
    let p = polytope(s)?;
    let (mut out, faces, _) = grown_faces(s, &p, d, feature)?;
    let shell = out.add_shell(faces);
    out.add_solid(vec![shell]);
    checked(out)
}

/// The union of balls of radius `r` inside a convex polyhedron. Their
/// centres fill the intersection of its half spaces moved in by `r`.
/// Only use this when that move preserves every edge and its index.
pub(crate) fn rounded_polytope(
    s: &Brep,
    r: f64,
    feature: &str,
    names: impl Fn(EdgeId) -> std::collections::BTreeSet<FaceName>,
) -> Result<Brep> {
    let p = polytope(s)?;
    let mut moved = HashMap::default();
    for &f in &p.faces {
        let Surface::Plane(plane) = &s.face(f).surface else {
            unreachable!()
        };
        moved.insert(f, plane.frame.translated(-p.normal[&f].0 * r));
    }
    let core = super::tweak::move_planes(s, &moved)?;
    let inner = polytope(&core)?;
    let (mut out, faces, _) = grown_faces(&core, &inner, r, feature)?;
    // The planes precede the cylinders in the order of the core's edges.
    for (&(_, e), &f) in inner.edges.iter().zip(&faces[inner.faces.len()..]) {
        out.face_mut(f).names = names(e);
    }
    let shell = out.add_shell(faces);
    out.add_solid(vec![shell]);
    checked(out)
}

/// The faces of polyhedron `p` of `s` grown by `d`, as [`grown_polytope`] builds them, in no shell
/// yet: the solid built, its faces, and the moved face built for each face of `p`.
pub(super) fn grown_faces(
    s: &Brep,
    p: &Polytope,
    d: f64,
    feature: &str,
) -> Result<(Brep, Vec<FaceId>, HashMap<FaceId, FaceId>)> {
    let mut out = Brep::new();
    // The corner of each moved face at each of its vertices, and below each edge's copies, made in
    // the solid's order of its vertices and edges: the result's are numbered in that order.
    let mut at: HashMap<(VertexId, FaceId), (VertexId, Point3)> = HashMap::default();
    for v in s.vertex_ids() {
        let Some(fs) = p.corner.get(&v) else {
            continue;
        };
        for &f in fs {
            let x = s.vertex(v).point + p.normal[&f].0 * d;
            at.insert((v, f), (out.add_vertex(x), x));
        }
    }
    // Each edge's copy on each moved face, run as that face's loop runs the edge.
    let mut lines: HashMap<(EdgeId, FaceId), (EdgeId, f64)> = HashMap::default();
    for e in s.edge_ids() {
        let Some(&(fa, fb)) = p.sides.get(&e) else {
            continue;
        };
        let edge = s.edge(e);
        let (a, b) = (edge.start, edge.end);
        lines.insert((e, fa), line(&mut out, at[&(a, fa)], at[&(b, fa)])?);
        lines.insert((e, fb), line(&mut out, at[&(b, fb)], at[&(a, fb)])?);
    }

    let mut faces = Vec::new();
    let mut moved = HashMap::default();
    for &f in &p.faces {
        let face = s.face(f);
        let Surface::Plane(pl) = &face.surface else {
            unreachable!("a polytope's faces are planes");
        };
        let frame = pl.frame.translated(p.normal[&f].0 * d);
        let g = out.add_face(
            Surface::Plane(Plane { frame }),
            face.reversed,
            face.names.iter().cloned(),
        );
        let coedges = s
            .lp(face.loops[0])
            .coedges
            .iter()
            .map(|&c| {
                let e = s.coedge(c).edge;
                let (le, _) = lines[&(e, f)];
                let Some(Curve::Line(l)) = &out.edge(le).curve else {
                    unreachable!("the moved edges are lines");
                };
                spec(le, false, on_plane(&frame, l.origin, l.dir))
            })
            .collect();
        out.add_loop(g, coedges);
        faces.push(g);
        moved.insert(f, g);
    }

    // The cylinder about each edge, and its arc at each end. The edge runs from `a` to `b` in
    // face `fa`'s loop; the cylinder's frame is at `a` with `z` along the edge and `x` along
    // `fa`'s normal, so `fb`'s normal lies at the angle `turn` about `z`.
    // Each arc with the vertex it lies about, whether the sphere there runs it against its
    // parameter, and the vertices the sphere runs it from and to.
    let mut arcs: Vec<(VertexId, Arc)> = Vec::new();
    for &(i, e) in &p.edges {
        let (fa, fb) = p.sides[&e];
        let edge = s.edge(e);
        let (a, b) = (edge.start, edge.end);
        let (pa, pb) = (s.vertex(a).point, s.vertex(b).point);
        let (na, nb) = (p.normal[&fa].0, p.normal[&fb].0);
        let frame = Frame::new(pa, pb - pa, na)?;
        let turn = nb.dot(frame.y).atan2(nb.dot(frame.x));
        if !(turn > tol::ANGULAR && turn < std::f64::consts::PI) {
            return unsupported("an edge is not convex");
        }
        let mut arc = |v: VertexId, at_frame: Frame| {
            let c = Curve::Circle(Circle {
                frame: at_frame,
                radius: d,
            });
            out.add_edge(c, (0.0, turn), at[&(v, fa)].0, at[&(v, fb)].0)
        };
        let arc_a = arc(a, frame);
        let arc_b = arc(b, frame.translated(pb - pa));
        // The cylinder runs the arc at `a` along its parameter and the one at `b` against it;
        // the spheres run each the other way.
        arcs.push((
            a,
            Arc {
                edge: arc_a,
                reversed: true,
                from: at[&(a, fb)].0,
                to: at[&(a, fa)].0,
            },
        ));
        arcs.push((
            b,
            Arc {
                edge: arc_b,
                reversed: false,
                from: at[&(b, fa)].0,
                to: at[&(b, fb)].0,
            },
        ));
        let (la, len) = lines[&(e, fa)];
        let (lb, _) = lines[&(e, fb)];
        let g = out.add_face(
            Surface::Cylinder(Cylinder { frame, radius: d }),
            false,
            [FaceName::new(feature, format!("round_{i}"))],
        );
        out.add_loop(
            g,
            vec![
                spec(la, true, affine(Vec2::new(0.0, 0.0), Vec2::new(0.0, 1.0))),
                spec(
                    arc_a,
                    false,
                    affine(Vec2::new(0.0, 0.0), Vec2::new(1.0, 0.0)),
                ),
                spec(lb, true, affine(Vec2::new(turn, len), Vec2::new(0.0, -1.0))),
                spec(
                    arc_b,
                    true,
                    affine(Vec2::new(0.0, len), Vec2::new(1.0, 0.0)),
                ),
            ],
        );
        faces.push(g);
    }

    // The sphere about each vertex, its loop the arcs there run against the cylinders' way. Its
    // frame's `x` points from the solid's middle through the vertex, which every face there
    // faces, so the patch lies clear of its poles and its seam.
    let corners: Vec<VertexId> = s
        .vertex_ids()
        .filter(|v| p.corner.contains_key(v))
        .collect();
    let n = corners.len() as f64;
    let middle = corners
        .iter()
        .fold(Vec3::ZERO, |acc, &v| acc + s.vertex(v).point)
        * (1.0 / n);
    let mut by_vertex: HashMap<VertexId, Vec<Arc>> = HashMap::default();
    for (v, arc) in arcs {
        by_vertex.entry(v).or_default().push(arc);
    }
    for v in corners {
        let o = s.vertex(v).point;
        let out_dir = o - middle;
        let frame = Frame::new(o, out_dir.any_perpendicular(), out_dir)?;
        let surface = Surface::Sphere(Sphere { frame, radius: d });
        let mut left = by_vertex.remove(&v).unwrap_or_default();
        let Some(first) = left.pop() else {
            return unsupported("a vertex without edges");
        };
        let mut chain = vec![first];
        while let Some(k) = left
            .iter()
            .position(|a| Some(a.from) == chain.last().map(|c| c.to))
        {
            chain.push(left.remove(k));
        }
        if !left.is_empty() || chain.last().map(|c| c.to) != Some(chain[0].from) {
            return unsupported("a corner's arcs do not close");
        }
        let g = out.add_face(surface.clone(), false, [FaceName::new(feature, "corner")]);
        let coedges = chain
            .iter()
            .map(|a| {
                // The patch lies within a quarter turn of `u = 0`, its seam at a half turn.
                let mut seed = surface.project(out.vertex(a.from).point);
                if seed.x > std::f64::consts::PI {
                    seed.x -= std::f64::consts::TAU;
                }
                spec(a.edge, a.reversed, PCurve::Projected { seed })
            })
            .collect();
        out.add_loop(g, coedges);
        faces.push(g);
    }
    Ok((out, faces, moved))
}

#[cfg(test)]
pub(super) mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::{
        boolean::intersection, math::Transform, measure, primitive, profile::Profile,
        sweep::extrude,
    };

    /// Each face's names with its surface's kind, counted.
    fn faces(b: &Brep) -> BTreeMap<(String, Vec<String>), usize> {
        let mut out = BTreeMap::new();
        for f in b.face_ids() {
            let face = b.face(f);
            let names = face.names.iter().map(|n| n.to_string()).collect();
            *out.entry((face.surface.kind().to_string(), names))
                .or_insert(0) += 1;
        }
        out
    }

    /// The closed-form offset agrees with moving the faces and rounding the edges: the same
    /// faces, named alike, and the same volume and area.
    fn same_as_general(s: &Brep, d: f64) {
        let fast = grown_polytope(s, d, "o").unwrap();
        assert_routes_agree(&fast, s, d);
    }

    /// `fast`, `s` grown by `d`, agrees with every general way of growing `s` that succeeds, and
    /// at least one does: the same faces of the same kinds, named alike, and the same volume and
    /// area. Every way builds the same exact surfaces and measures them by their own integrals,
    /// which agree to rounding, some 1e-13 relative; 1e-9 leaves room for the traced curves'
    /// pcurves.
    pub(in crate::edit) fn assert_routes_agree(fast: &Brep, s: &Brep, d: f64) {
        assert!(check::check(fast).is_empty(), "{:?}", check::check(fast));
        let routes = [
            super::super::moved_and_rounded(&crate::ctx::Ctx::NONE, s, d, "o"),
            super::super::grown(&crate::ctx::Ctx::NONE, s, d, "o"),
        ];
        assert!(routes.iter().any(|r| r.is_ok()), "{routes:?}");
        for general in routes.iter().flatten() {
            assert_eq!(faces(fast), faces(general));
            let (vf, vg) = (measure::volume(fast), measure::volume(general));
            assert!((vf - vg).abs() <= 1e-9 * vg, "{vf} against {vg}");
            let (af, ag) = (measure::area(fast), measure::area(general));
            assert!((af - ag).abs() <= 1e-9 * ag, "{af} against {ag}");
        }
    }

    fn prism() -> Brep {
        let tri = Profile::polygon(
            &[
                Vec2::new(0.0, 0.0),
                Vec2::new(5.0, 0.0),
                Vec2::new(1.0, 3.0),
            ],
            &["a", "b", "c"],
        );
        extrude(&tri, &Frame::WORLD, 2.5, "p").unwrap()
    }

    #[test]
    fn boxes_and_prisms_grow_as_the_general_offset_grows_them() {
        let mut b = primitive::block(&Frame::WORLD, Vec3::new(2.0, 3.0, 4.0), "b").unwrap();
        same_as_general(&b, 1.0);
        b.transform(&Transform::rotation(
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(0.2, -0.5, 0.8),
            0.7,
        ));
        same_as_general(&b, 0.3);
        same_as_general(&prism(), 0.8);
    }

    #[test]
    fn a_solid_that_is_not_a_convex_polyhedron_is_left_to_the_general_offset() {
        let l = Profile::polygon(
            &[
                Vec2::new(0.0, 0.0),
                Vec2::new(4.0, 0.0),
                Vec2::new(4.0, 1.0),
                Vec2::new(1.0, 1.0),
                Vec2::new(1.0, 3.0),
                Vec2::new(0.0, 3.0),
            ],
            &["a", "b", "c", "d", "e", "f"],
        );
        let l = extrude(&l, &Frame::WORLD, 2.0, "l").unwrap();
        assert!(grown_polytope(&l, 0.5, "o").is_err());
        let cyl = primitive::cylinder(&Frame::WORLD, 1.0, 2.0, "c").unwrap();
        assert!(grown_polytope(&cyl, 0.5, "o").is_err());
        // Four faces at the apex.
        let pyramid = Profile::rect(Vec2::ZERO, 2.0, 2.0);
        let mut p = extrude(&pyramid, &Frame::WORLD, 1.0, "p").unwrap();
        for (side, tilt) in [
            (Vec3::X, 1.0),
            (-Vec3::X, 1.0),
            (Vec3::Y, 1.0),
            (-Vec3::Y, 1.0),
        ] {
            let n = (side + Vec3::Z * tilt).unit().unwrap();
            let fr = Frame::new(Vec3::Z * 0.5, n, Vec3::Z.cross(side)).unwrap();
            let origin = fr.origin - fr.x * 50.0 - fr.y * 50.0 - n * 100.0;
            let half =
                primitive::block(&Frame { origin, ..fr }, Vec3::new(100.0, 100.0, 100.0), "x")
                    .unwrap();
            p = intersection(&p, &half).unwrap();
        }
        // Four faces at the apex: the sum with a ball has a four-sided patch there.
        let out = grown_polytope(&p, 0.5, "o").unwrap();
        assert_routes_agree(&out, &p, 0.5);
    }

    /// A hip roof on the `len × 2` rectangle about the origin, its long sides rising at `long` and
    /// its ends at `end` from the base.
    fn hip_roof(len: f64, long: f64, end: f64) -> Brep {
        let mut roof = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-len, -2.0, 0.0)),
            Vec3::new(2.0 * len, 4.0, 10.0),
            "roof",
        )
        .unwrap();
        for (side, slope, reach) in [
            (Vec3::Y, long, 1.0),
            (-Vec3::Y, long, 1.0),
            (Vec3::X, end, len / 2.0),
            (-Vec3::X, end, len / 2.0),
        ] {
            let n = side * slope.sin() + Vec3::Z * slope.cos();
            let on = side * reach;
            let fr = Frame::new(on, n, Vec3::Z.cross(side)).unwrap();
            let origin = on - fr.x * 50.0 - fr.y * 50.0 - n * 100.0;
            let half =
                primitive::block(&Frame { origin, ..fr }, Vec3::new(100.0, 100.0, 100.0), "x")
                    .unwrap();
            roof = intersection(&roof, &half).unwrap();
        }
        roof
    }

    #[test]
    fn a_polyhedron_whose_moved_faces_shorten_an_edge_grows_alike_every_way() {
        use std::f64::consts::PI;
        // Ends steeper than the sides: the ridge grows, and the offset is the closed form's.
        same_as_general(&hip_roof(4.0, PI / 6.0, PI / 3.0), 0.4);
        // Ends shallower than the sides: moving the faces out shortens the ridge, 2 long, by about
        // 2.9 per unit and closes it at about 0.68, and the blend's round at its ends cannot stand
        // back from the corner; the sum with a ball keeps every face all the same.
        let roof = hip_roof(8.0, PI / 3.0, PI / 6.0);
        for d in [0.1, 0.5, 1.0] {
            let out = grown_polytope(&roof, d, "o").unwrap();
            assert_routes_agree(&out, &roof, d);
            let got = out.name_counts();
            for i in 0..9 {
                assert!(got.contains_key(&format!("o.round_{i}")), "{got:?}");
            }
            assert!(!got.contains_key("o.round_9") && got.contains_key("o.corner"));
        }
    }

    /// Every general way of growing `s` by `d` that succeeds names its faces alike and agrees in
    /// volume and area, and at least one does. Returns what they made.
    fn general_routes_agree(s: &Brep, d: f64) -> Vec<Brep> {
        let routes: Vec<Brep> = [
            super::super::moved_and_rounded(&crate::ctx::Ctx::NONE, s, d, "o"),
            super::super::grown(&crate::ctx::Ctx::NONE, s, d, "o"),
        ]
        .into_iter()
        .flatten()
        .collect();
        assert!(!routes.is_empty());
        for pair in routes.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);
            assert_eq!(
                a.name_counts().keys().collect::<Vec<_>>(),
                b.name_counts().keys().collect::<Vec<_>>()
            );
            let (va, vb) = (measure::volume(a), measure::volume(b));
            assert!((va - vb).abs() <= 1e-9 * vb, "{va} against {vb}");
            let (aa, ab) = (measure::area(a), measure::area(b));
            assert!((aa - ab).abs() <= 1e-9 * ab, "{aa} against {ab}");
        }
        routes
    }

    /// `s` grown by `d` names each face the offset adds by the convex edge of `s` it rounds, or as
    /// a corner, and the general ways agree.
    fn named_by_edges(s: &Brep, d: f64) {
        general_routes_agree(s, d);
        let convex = convex_edges(s).unwrap();
        let out = super::super::offset(s, d, "o").unwrap();
        for name in out.name_counts().keys() {
            let Some(face) = name.strip_prefix("o.") else {
                assert!(!name.starts_with('\u{1}'), "{name}");
                continue;
            };
            let edge = face
                .strip_prefix("round_")
                .and_then(|i| i.parse::<usize>().ok());
            assert!(
                face == "corner" || edge.is_some_and(|i| i < convex.len()),
                "{name}"
            );
        }
    }

    #[test]
    fn rounds_closed_past_and_floored_dimples_are_named_by_the_solid_s_edges() {
        use crate::{
            blend::fillet,
            boolean::{difference, union},
            profile::NamedSegment,
        };
        use std::f64::consts::{FRAC_PI_2, PI};
        let at = |x: f64, y: f64, z: f64| Frame::WORLD.translated(Vec3::new(x, y, z));
        let block = |o: Frame, size: Vec3, name: &str| primitive::block(&o, size, name).unwrap();
        let cylinder =
            |o: Frame, r: f64, h: f64, name: &str| primitive::cylinder(&o, r, h, name).unwrap();
        // A blind bore and a shallow recess, closed past their radius.
        let b = block(at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 10.0), "block");
        let bored = difference(&b, &cylinder(at(0.0, 0.0, 2.0), 3.0, 9.0, "bore")).unwrap();
        named_by_edges(&bored, 4.0);
        let plate = block(at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 4.0), "plate");
        let recessed =
            difference(&plate, &cylinder(at(0.0, 0.0, 3.0), 3.0, 2.0, "recess")).unwrap();
        named_by_edges(&recessed, 4.0);
        // A rounded inside corner closed past its radius, its arc's tube added.
        let outline = [
            (0., 0.),
            (20., 0.),
            (20., 5.),
            (5., 5.),
            (5., 15.),
            (0., 15.),
        ]
        .map(|(x, y)| Vec2::new(x, y));
        let section =
            Profile::polygon(&outline, &["front", "end", "ledge", "riser", "top", "back"]);
        let l = extrude(&section, &Frame::WORLD, 8.0, "plate").unwrap();
        let rounded = fillet(&l, &[("plate.ledge", "plate.riser")], 4.0, "round").unwrap();
        named_by_edges(&rounded, 5.0);
        // A pocket with rounded corners, closed past them.
        let p = Vec2::new;
        let pocket = Profile::outline(vec![
            NamedSegment::line(p(-8.0, -7.0), p(8.0, -7.0), "wall"),
            NamedSegment::arc(p(8.0, -5.0), 2.0, -FRAC_PI_2, FRAC_PI_2, "corner"),
            NamedSegment::line(p(10.0, -5.0), p(10.0, 5.0), "wall"),
            NamedSegment::arc(p(8.0, 5.0), 2.0, 0.0, FRAC_PI_2, "corner"),
            NamedSegment::line(p(8.0, 7.0), p(-8.0, 7.0), "wall"),
            NamedSegment::arc(p(-8.0, 5.0), 2.0, FRAC_PI_2, FRAC_PI_2, "corner"),
            NamedSegment::line(p(-10.0, 5.0), p(-10.0, -5.0), "wall"),
            NamedSegment::arc(p(-8.0, -5.0), 2.0, PI, FRAC_PI_2, "corner"),
        ]);
        let body = block(at(-20.0, -15.0, 0.0), Vec3::new(40.0, 30.0, 10.0), "block");
        let cutter = extrude(&pocket, &at(0.0, 0.0, 4.0), 7.0, "pocket").unwrap();
        named_by_edges(&difference(&body, &cutter).unwrap(), 3.0);
        // A hole whose dimple stops at a boss's edge beside it.
        let plate = block(at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 4.0), "plate");
        let boss = block(at(3.5, -2.0, 4.0), Vec3::new(2.5, 4.0, 6.0), "boss");
        let hole = cylinder(at(0.0, 0.0, -1.0), 3.0, 6.0, "hole");
        let part = difference(&union(&plate, &boss).unwrap(), &hole).unwrap();
        named_by_edges(&part, 4.0);
    }

    #[test]
    fn an_elliptic_cylinder_s_pipe_rounds_are_named_by_its_rims() {
        use crate::{
            boolean::unify,
            profile::{NamedSegment, ProfileLoop, Segment},
        };
        // The ellipse x²/25 + y²/9 ≤ 1 in two halves, extruded 10 and unified: its rims are
        // rounded by pipes about them, on the blend's way and the union's alike.
        let half = |start: f64| Segment::Ellipse {
            center: Vec2::ZERO,
            rotation: 0.0,
            major: 5.0,
            minor: 3.0,
            start,
            sweep: std::f64::consts::PI,
        };
        let outline = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::new(half(0.0), "side"),
                    NamedSegment::new(half(std::f64::consts::PI), "side"),
                ],
            }],
        };
        let drum = unify(&extrude(&outline, &Frame::WORLD, 10.0, "drum").unwrap()).unwrap();
        assert!(grown_polytope(&drum, 1.0, "o").is_err());
        assert!(super::super::offset_turned::grown_turned(&drum, 1.0, "o").is_err());
        // The blend's way builds it, and is the way the offset takes. The union of pieces about
        // the ellipse's pipes turns on the last bits of the platform's sines and is refused on
        // some, so it is compared where it is built ([`general_routes_agree`]).
        let blend = super::super::moved_and_rounded(&crate::ctx::Ctx::NONE, &drum, 1.0, "o");
        assert!(blend.is_ok(), "{blend:?}");
        named_by_edges(&drum, 1.0);
        let got = super::super::offset(&drum, 1.0, "o").unwrap().name_counts();
        // A round about each stretch of each rim, and no other.
        let rounds: Vec<&String> = got.keys().filter(|n| n.starts_with("o.round")).collect();
        let want: Vec<String> = (0..convex_edges(&drum).unwrap().len())
            .map(|i| format!("o.round_{i}"))
            .collect();
        assert_eq!(rounds, want.iter().collect::<Vec<_>>());
    }

    /// Where the blend's rounds cannot be told their edges of `s`, the offset falls to the union
    /// of slabs, tubes and balls: that must succeed and give what the blend gave, in names, volume
    /// and area. Whether the finding failed for `s` grown by `d`.
    fn falls_back_alike(s: &Brep, d: f64) -> bool {
        let blend = super::super::moved_and_rounded(&crate::ctx::Ctx::NONE, s, d, "o").unwrap();
        let blind = super::super::moved_and_rounded_by(
            &crate::ctx::Ctx::NONE,
            s,
            d,
            "o",
            |_, _, _, _, _| None,
        );
        if blind.is_ok() {
            return false;
        }
        let union = super::super::grown(&crate::ctx::Ctx::NONE, s, d, "o").unwrap();
        assert_eq!(blend.name_counts(), union.name_counts());
        let (vb, vu) = (measure::volume(&blend), measure::volume(&union));
        assert!((vb - vu).abs() <= 1e-9 * vu, "{vb} against {vu}");
        let (ab, au) = (measure::area(&blend), measure::area(&union));
        assert!((ab - au).abs() <= 1e-9 * au, "{ab} against {au}");
        true
    }

    #[test]
    fn a_round_whose_edge_is_not_found_falls_to_the_union_and_is_named_alike() {
        use crate::boolean::difference;
        // A hole that fills: the move does not keep the topology, so the block's rounds are told
        // their edges by where they lie.
        let outline = Profile::rect(Vec2::new(3.0, 2.5), 6.0, 5.0);
        let hole = Profile::named_circle(Vec2::new(3.0, 2.5), 1.0, "bore");
        let drilled = extrude(&outline.with_holes(hole.loops), &Frame::WORLD, 4.0, "b").unwrap();
        assert!(falls_back_alike(&drilled, 0.8));
        assert!(falls_back_alike(&drilled, 1.5));
        // A blind bore that fills.
        let b = primitive::block(
            &Frame::WORLD.translated(Vec3::new(-10.0, -10.0, 0.0)),
            Vec3::new(20.0, 20.0, 10.0),
            "block",
        )
        .unwrap();
        let bore = primitive::cylinder(
            &Frame::WORLD.translated(Vec3::new(0.0, 0.0, 2.0)),
            3.0,
            9.0,
            "bore",
        )
        .unwrap();
        assert!(falls_back_alike(&difference(&b, &bore).unwrap(), 4.0));
    }

    #[test]
    fn a_drilled_block_whose_hole_fills_names_its_rounds_by_the_block_s_edges() {
        // The hole closes on the way, so the move does not keep the topology: each round is named
        // by the edge of the block it rolls along, and each dimple as the round about its rim.
        let outline = Profile::rect(Vec2::new(3.0, 2.5), 6.0, 5.0);
        let hole = Profile::named_circle(Vec2::new(3.0, 2.5), 1.0, "bore");
        let drilled = extrude(&outline.with_holes(hole.loops), &Frame::WORLD, 4.0, "b").unwrap();
        let convex = convex_edges(&drilled).unwrap();
        for d in [0.8, 1.5] {
            let out = &general_routes_agree(&drilled, d)[0];
            let got = out.name_counts();
            let rounds: Vec<usize> = got
                .keys()
                .filter_map(|n| n.strip_prefix("o.round_")?.parse().ok())
                .collect();
            assert_eq!(rounds.len(), 14, "{got:?}");
            assert!(rounds.iter().all(|&i| i < convex.len()));
            assert!(!got.keys().any(|n| n == "o.ring" || n.starts_with("\u{1}")));
        }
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
    }

    #[test]
    fn random_convex_polyhedra_grow_alike_every_way() {
        let mut rng = Lcg(0x5eed);
        for _ in 0..4 {
            // A cube about the origin cut by planes tangent to the unit ball.
            let mut p = primitive::block(
                &Frame::WORLD.translated(Vec3::new(-1.5, -1.5, -1.5)),
                Vec3::new(3.0, 3.0, 3.0),
                "c",
            )
            .unwrap();
            for k in 0..8 {
                let z = 2.0 * rng.unit() - 1.0;
                let a = std::f64::consts::TAU * rng.unit();
                let r = (1.0 - z * z).sqrt();
                let n = Vec3::new(r * a.cos(), r * a.sin(), z);
                let fr = Frame::from_axis(n, n).unwrap();
                let origin = n - fr.x * 50.0 - fr.y * 50.0 - n * 100.0;
                let half = primitive::block(
                    &Frame { origin, ..fr },
                    Vec3::new(100.0, 100.0, 100.0),
                    &format!("p{k}"),
                )
                .unwrap();
                p = intersection(&p, &half).unwrap();
            }
            for d in [0.05, 0.4, 1.5] {
                let out = grown_polytope(&p, d, "o").unwrap();
                assert_routes_agree(&out, &p, d);
            }
        }
    }
}
