//! Whether two placed solids share material, and how much: interference for an assembly sweep.
//!
//! Each solid is meshed once, with a bounding volume hierarchy over its triangles. A mesh lies
//! within its deflection of the exact surface, so two meshes whose triangles stay farther apart
//! than both deflections, with room to spare, belong to solids whose surfaces do not meet: those
//! two either share nothing or one holds the other whole, which a point of one tells. Only a pair
//! whose meshes come that near is intersected exactly, and its volume measured on the result.

use std::collections::BinaryHeap;

use crate::{
    Result, boolean,
    distance::{self, Selection},
    math::{Aabb, Point3, Transform, Vec3},
    measure,
    mesh::{
        Mesh, MeshOptions,
        bvh::{Bvh, line_crossing, moved_box, on_triangle, triangles},
        tessellate,
    },
    rays::{Rays, Region, Side},
    tol,
    topo::Brep,
};

/// The meshes tried, finest first: the mesher can give up on a fine chord over a large part.
const MESHES: [MeshOptions; 3] = [
    MeshOptions {
        linear: 0.01,
        angular: 0.2,
    },
    MeshOptions {
        linear: 0.05,
        angular: 0.5,
    },
    MeshOptions {
        linear: 0.2,
        angular: 0.8,
    },
];

/// Overlap at most this, mm³, is surfaces in contact rather than shared material: the exact
/// intersection of two touching solids measures zero up to rounding.
pub const TOUCHING_MM3: f64 = 1e-9;

/// The tolerance shared volumes are integrated to, relative to their size cubed.
const ROUGH_VOLUME: f64 = 1e-10;

/// Below this the shared volume is integrated again to every digit, mm³.
const SLIVER_MM3: f64 = 1e-6;

/// A solid made ready to be tried against others: meshed once in its own frame.
pub struct Body {
    brep: Brep,
    mesh: Mesh,
    /// Per triangle, which solid of the body it bounds.
    part: Vec<u32>,
    /// How many solids the body holds.
    solids: u32,
    bvh: Bvh,
    deflection: f64,
    bbox: Aabb,
    /// The solid's volume, measured the first time one body is found whole inside another: on a
    /// part with large spline faces it takes longer than meshing, and most pairs never need it.
    volume: std::sync::OnceLock<f64>,
}

impl Body {
    pub fn new(brep: Brep) -> Result<Body> {
        // Every placed copy of the body inherits the spline surfaces' seeds and polynomials.
        for f in brep.face_ids() {
            if let crate::geom::Surface::Nurbs(n) = &brep.face(f).surface {
                n.prepare();
            }
        }
        let mut last = None;
        for opt in MESHES {
            match tessellate(&brep, &opt) {
                Ok(mesh) => {
                    let bvh = Bvh::new(&mesh);
                    let mut bbox = Aabb::EMPTY;
                    for p in &mesh.positions {
                        bbox.add(*p);
                    }
                    return Ok(Body {
                        part: vec![0; mesh.triangles.len()],
                        solids: 1,
                        brep,
                        mesh,
                        bvh,
                        deflection: opt.linear,
                        bbox,
                        volume: std::sync::OnceLock::new(),
                    });
                }
                Err(e) => last = Some(e),
            }
        }
        Err(last.expect("MESHES is not empty"))
    }

    pub fn brep(&self) -> &Brep {
        &self.brep
    }

    /// Several bodies as one that moves whole, each kept a solid of its own: a host with the
    /// inserts pressed into it needs no union to be tried against others.
    pub fn joined(parts: &[&Body]) -> Body {
        let mut brep = Brep::default();
        let mut mesh = Mesh::default();
        let mut part = Vec::new();
        let mut solids = 0;
        let mut bbox = Aabb::EMPTY;
        let mut deflection: f64 = 0.0;
        for b in parts {
            brep.append(&b.brep);
            let base = mesh.positions.len() as u32;
            mesh.positions.extend_from_slice(&b.mesh.positions);
            mesh.triangles
                .extend(b.mesh.triangles.iter().map(|t| t.map(|i| i + base)));
            part.extend(b.part.iter().map(|k| solids + k));
            solids += b.solids;
            bbox.union(&b.bbox);
            deflection = deflection.max(b.deflection);
        }
        Body {
            bvh: Bvh::new(&mesh),
            brep,
            mesh,
            part,
            solids,
            deflection,
            bbox,
            volume: std::sync::OnceLock::new(),
        }
    }

    /// A copy placed by the rigid motion `t`: its mesh moved with it rather than meshed again,
    /// within the same deflection of the moved solid, as a rigid motion keeps every distance.
    pub fn moved(&self, t: &Transform) -> Body {
        let mut brep = self.brep.clone();
        brep.transform(t);
        let mut mesh = self.mesh.clone();
        for p in &mut mesh.positions {
            *p = t.point(*p);
        }
        let mut bbox = Aabb::EMPTY;
        for p in &mesh.positions {
            bbox.add(*p);
        }
        let volume = std::sync::OnceLock::new();
        if let Some(&v) = self.volume.get() {
            let _ = volume.set(v);
        }
        Body {
            bvh: Bvh::new(&mesh),
            brep,
            mesh,
            part: self.part.clone(),
            solids: self.solids,
            deflection: self.deflection,
            bbox,
            volume,
        }
    }

    /// The mesh's corners, in the body's frame.
    pub fn points(&self) -> &[Point3] {
        &self.mesh.positions
    }

    /// Whether `p` lies farther than `r` from every triangle of the mesh.
    fn clear_of(&self, p: Point3, r: f64) -> bool {
        let mut near = Vec::new();
        self.bvh.within(&Aabb { min: p, max: p }, r, &mut near);
        near.iter().all(|&i| {
            let t = self.triangle(i);
            on_triangle(p, &t).dist(p) > r
        })
    }

    fn volume(&self) -> f64 {
        *self.volume.get_or_init(|| measure::volume(&self.brep))
    }

    fn triangle(&self, i: usize) -> [Point3; 3] {
        let t = self.mesh.triangles[i];
        [0, 1, 2].map(|k| self.mesh.positions[t[k] as usize])
    }

    /// Whether `p`, in this body's frame, lies inside its mesh: whether the ray from it along `x`
    /// crosses the mesh an odd number of times. `p` must lie well clear of the mesh.
    fn holds(&self, p: Point3) -> bool {
        let mut near = Vec::new();
        // The boxes are widened past any rounding in where the ray crosses a triangle, so that
        // both triangles on a side it passes through are asked.
        let ahead = (0.0, f64::INFINITY);
        self.bvh.along(p, Vec3::X, ahead, tol::LINEAR, &mut near);
        let crossed = near.iter().filter(|&&i| {
            let seen = self.triangle(i).map(|q| q - p);
            line_crossing(seen.map(|q| Vec3::new(q.y, q.z, q.x))).is_some_and(|x| x > 0.0)
        });
        crossed.count() % 2 == 1
    }
}

/// How two placed solids meet.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Overlap {
    /// Their surfaces stay farther apart than the meshes can tell, and neither holds the other.
    Apart,
    /// They meet, and share at most [`TOUCHING_MM3`]: faces or edges in contact.
    Touching,
    /// They share this much material, mm³.
    Shared(f64),
}

impl Overlap {
    pub fn volume(&self) -> f64 {
        match self {
            Overlap::Shared(v) => *v,
            _ => 0.0,
        }
    }
}

/// How `a` and `b` meet with `b` placed by `rel` in `a`'s frame.
pub fn overlap(a: &Body, b: &Body, rel: &Transform) -> Result<Overlap> {
    // Twice both deflections: where the exact surfaces meet, their meshes lie within both.
    let margin = 2.0 * (a.deflection + b.deflection);
    let moved = moved_box(&b.bbox, rel);
    let boxes_meet = crate::mesh::bvh::box_gap(&a.bbox, &moved) <= margin;
    let near = boxes_meet
        && a.bvh.any_within(&b.bvh, rel, margin, |i, j| {
            let (ta, tb) = (a.triangle(i), b.triangle(j).map(|p| rel.point(p)));
            !planes_part(&ta, &tb, margin) && triangles(&ta, &tb) <= margin
        });
    if !near {
        if !boxes_meet {
            return Ok(Overlap::Apart);
        }
        // No surfaces near: one holds the other whole, or they share nothing.
        if let Some(&p) = b.mesh.positions.first()
            && a.holds(rel.point(p))
        {
            return Ok(Overlap::Shared(b.volume()));
        }
        if let Some(&p) = a.mesh.positions.first()
            && b.holds(rel.inverse().point(p))
        {
            return Ok(Overlap::Shared(a.volume()));
        }
        return Ok(Overlap::Apart);
    }
    // Each face of `b` that can reach `a` has its volume share worked out on `b` itself, once:
    // every copy moved for a later pose keeps it, where the copy's own would be lost.
    let back = rel.inverse();
    let reach = moved_box(&a.bbox, &back);
    for f in b.brep.face_ids() {
        if crate::mesh::bvh::box_gap(&measure::face_bbox(&b.brep, f), &reach) <= margin {
            measure::prime_face_volume(&b.brep, f);
        }
    }
    shared(&a.brep, &b.brep, rel)
}

/// How `a` and `b` meet with `b` placed by `rel` in `a`'s frame, where their surfaces come near
/// enough that they may share material: by their exact intersection, measured.
fn shared(a: &Brep, b: &Brep, rel: &Transform) -> Result<Overlap> {
    let mut placed = b.clone();
    placed.transform(rel);
    let shared = boolean::intersection(a, &placed)?;
    // To 1e-10 of the size cubed the volume is good to well under a micron cubed; only a sliver
    // near the touching bound needs every digit to say which side of it it falls.
    let mut v = measure::volume_to(&shared, ROUGH_VOLUME);
    if v < SLIVER_MM3 {
        v = measure::volume(&shared);
    }
    Ok(if v > TOUCHING_MM3 {
        Overlap::Shared(v)
    } else {
        Overlap::Touching
    })
}

/// Whether the plane of one triangle has the other wholly on one side of it, farther than `d`
/// and a hair more: then every point of the one lies that far from the other, which lies in the
/// plane, so the two are farther apart than `d`, as [`triangles`] would find. The hair, a
/// billionth of `d`, keeps rounding in the heights from parting two triangles that distance
/// finds within `d`. Most pairs of triangles whose boxes come within `d` of each other on two
/// surfaces close and nearly parallel (a shaft a hair larger than its bore) are parted so, with
/// three heights a side where the distance takes six segments against triangles.
fn planes_part(a: &[Point3; 3], b: &[Point3; 3], d: f64) -> bool {
    let beyond = d * (1.0 + 1e-9) + 1e-300;
    let parts = |s: &[Point3; 3], t: &[Point3; 3]| {
        let Some(n) = (s[1] - s[0]).cross(s[2] - s[0]).unit() else {
            return false;
        };
        let h = t.map(|q| (q - s[0]).dot(n));
        h.iter().all(|&x| x > beyond) || h.iter().all(|&x| x < -beyond)
    };
    parts(a, b) || parts(b, a)
}

/// How two solids meet, with the gap between them where they do not.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Meeting {
    /// They share this much material, mm³.
    Shared(f64),
    /// They share none, and their surfaces lie within the linear tolerance of each other.
    Touching,
    /// They share none, and their surfaces come no nearer than this, mm.
    Apart(f64),
}

/// How `a` and `b` meet with `b` placed by `rel` in `a`'s frame. Where [`overlap`] stops at
/// whether the two share material, calling a hair's gap touching, this measures the gap.
pub fn meeting(a: &Body, b: &Body, rel: &Transform) -> Result<Meeting> {
    if let Overlap::Shared(v) = overlap(a, b, rel)? {
        return Ok(Meeting::Shared(v));
    }
    apart(&a.brep, &b.brep, rel)
}

/// How `a` and `b`, with `b` placed by `rel` in `a`'s frame, meet where they share no material:
/// touching, or apart by their distance.
fn apart(a: &Brep, b: &Brep, rel: &Transform) -> Result<Meeting> {
    let mut placed = b.clone();
    placed.transform(rel);
    let gap =
        distance::closest(a, &Selection::body(a), &placed, &Selection::body(&placed))?.distance;
    Ok(if gap <= tol::LINEAR {
        Meeting::Touching
    } else {
        Meeting::Apart(gap)
    })
}

/// How two solids meet as they stand, each in the one frame.
///
/// Two solids known to stand more than the tolerance apart before either is meshed meet as
/// [`meeting`] finds they do, from their distance alone: either their exact boxes are that far
/// apart, or their closed forms say how far (see `distance::closed_form`). Two such solids share
/// no material, which is the one answer of [`overlap`] that [`meeting`] does not pass over: their
/// meshes, each within its deflection of its solid, either stay apart by more than both
/// deflections, so that neither mesh holds a point of the other, which lies outside the other
/// solid and farther than its deflection from its mesh; or come near, and the intersection of the
/// two is empty. [`meeting`] then asks for the distance between the solid and the other placed by
/// the identity, which is asked here of the same two.
///
/// Nearer than that, three more cases are settled without meshes, each as [`meeting`] settles it
/// (see [`thin`], [`surfaces_cross`] and [`buried`]): polyhedra in contact face to face, which it
/// finds touching or apart by their distance; solids whose boundaries are shown to meet, whose
/// meshes it finds near, so that it measures their exact intersection, as this does; and convex
/// solids one buried deep in the other, which it finds held whole. Before the intersection it
/// works out the volume shares of `b`'s faces near `a`, a cache of what measuring the faces works
/// out alike whenever it is asked, which changes no answer.
pub fn between(a: &Brep, b: &Brep) -> Result<Meeting> {
    let mut placed = b.clone();
    placed.transform(&Transform::IDENTITY);
    let (sa, sb) = (Selection::body(a), Selection::body(&placed));
    let gap = match distance::closed_form(a, &sa, &placed, &sb) {
        Some(c) => Some(c.distance),
        None if crate::mesh::bvh::box_gap(&measure::bbox(a), &measure::bbox(&placed))
            > tol::LINEAR =>
        {
            Some(distance::closest(a, &sa, &placed, &sb)?.distance)
        }
        None => None,
    };
    if let Some(gap) = gap.filter(|&g| g > tol::LINEAR) {
        return Ok(Meeting::Apart(gap));
    }
    // Solids within the tolerance of each other but sharing nothing have their surfaces that
    // near, at their nearest points.
    if gap.is_some() && thin(a, b) {
        return apart(a, b, &Transform::IDENTITY);
    }
    // Where the surfaces are shown to come near without meshing, the meshes would come within
    // their margin, and [`meeting`] would go on to the exact intersection, as this does.
    if gap.is_some_and(|g| g > 0.0) || surfaces_cross(a, b) {
        if let Overlap::Shared(v) = shared(a, b, &Transform::IDENTITY)? {
            return Ok(Meeting::Shared(v));
        }
        return apart(a, b, &Transform::IDENTITY);
    }
    if let Some(m) = buried(a, b) {
        return Ok(m);
    }
    meeting(
        &Body::new(a.clone())?,
        &Body::new(b.clone())?,
        &Transform::IDENTITY,
    )
}

/// Whether `a` and `b`, which come within the tolerance of each other, are polyhedra that share
/// less than a hundredth of [`TOUCHING_MM3`], as two faces in contact do, with their surfaces
/// close: then [`meeting`] finds their meshes near, their exact intersection all but empty, and
/// asks their distance, as the caller then does.
///
/// A polyhedron here has every face on a plane and every edge straight. Each face lies in its
/// plane within its loops, whose edges are segments whose ends lie within `f` of that plane (the
/// most any does, measured), so the face lies within `f` of the hull of those ends; and the solid
/// lies in the hull of its faces. So along any unit `n` its points span no more than its ends do,
/// widened by `f` either way. Where `a`'s span ends below `b`'s and `b`'s starts above `a`'s, the
/// material the two share lies in the slab between `b`'s start and `a`'s end (or so with the two
/// swapped). Each section of it across `n` lies in either solid's shadow across `n`, which lies in
/// the rectangle its ends span along two units square to `n` and each other, widened by `f`: so
/// its volume is at most the slab's width times the lesser rectangle's area. Each point
/// of it lies within the slab's width of both boundaries, one step along `n` leaving `a` and one
/// against it leaving `b`; and where they share none, their nearest points, on their boundaries,
/// lie within the tolerance. The faces' normals are asked: one of two faces in contact parts the
/// solids but for rounding.
fn thin(a: &Brep, b: &Brep) -> bool {
    let (Some((pa, na, fa)), Some((pb, nb, fb))) = (flat(a), flat(b)) else {
        return false;
    };
    let span = |p: &[Point3], n: Vec3, f: f64| {
        let (lo, hi) = p
            .iter()
            .map(|q| q.dot(n))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        (lo - f, hi + f)
    };
    na.iter().chain(&nb).any(|&n| {
        let ((a0, a1), (b0, b1)) = (span(&pa, n, fa), span(&pb, n, fb));
        // The rectangle across `n` that holds each solid's shadow.
        let u = n.any_perpendicular();
        let v = n.cross(u);
        let shadow = |p: &[Point3], f: f64| {
            let ((u0, u1), (v0, v1)) = (span(p, u, f), span(p, v, f));
            (u1 - u0) * (v1 - v0)
        };
        let area = shadow(&pa, fa).min(shadow(&pb, fb));
        let width = if a1 <= b1 && a0 <= b0 {
            a1 - b0
        } else if b1 <= a1 && b0 <= a0 {
            b1 - a0
        } else {
            return false;
        };
        width * area <= THIN_MM3
    })
}

/// The most two solids [`thin`] answers for may share, mm³.
const THIN_MM3: f64 = 1e-2 * TOUCHING_MM3;

/// The ends of the edges of a solid whose faces all lie on planes and whose edges are all
/// straight, its faces' unit normals, and how far any end lies from the plane of a face it bounds;
/// `None` for any other solid.
fn flat(x: &Brep) -> Option<(Vec<Point3>, Vec<Vec3>, f64)> {
    let (mut ends, mut normals, mut off) = (Vec::new(), Vec::new(), 0.0f64);
    for f in x.face_ids() {
        let face = x.face(f);
        let crate::geom::Surface::Plane(plane) = &face.surface else {
            return None;
        };
        let n = plane.frame.z.unit()?;
        for &lp in &face.loops {
            for &co in &x.lp(lp).coedges {
                let edge = x.edge(x.coedge(co).edge);
                let Some(c @ crate::geom::Curve::Line(_)) = &edge.curve else {
                    return None;
                };
                for q in [c.eval(edge.range.0), c.eval(edge.range.1)] {
                    off = off.max((q - plane.frame.origin).dot(n).abs());
                    ends.push(q);
                }
            }
        }
        normals.push(n);
    }
    (!ends.is_empty()).then_some((ends, normals, off))
}

/// Whether the boundaries of `a` and `b` are shown to come within a hair of each other, the
/// tolerance or a few units in the last place, without meshing either.
///
/// Each edge of a solid is a connected curve on its boundary, to within the tolerance, and so is
/// the whole sphere that bounds a ball. Where such a piece of one solid's boundary has a point the
/// other solid's rays (see [`Rays::side`]) find inside it and one they find outside, the piece,
/// being connected, passes through the other's boundary between them: so the boundaries meet, to
/// within the tolerance the piece keeps to its own solid's boundary. A point the rays leave
/// undecided says nothing.
///
/// Meshes lie within their deflections of their solids' boundaries, far wider than that hair, so
/// where the boundaries meet the meshes of [`overlap`] come within its margin, and it goes on to
/// the exact intersection: which is what the caller then measures, with no mesh.
fn surfaces_cross(a: &Brep, b: &Brep) -> bool {
    let (Ok(ra), Ok(rb)) = (Rays::new(a), Rays::new(b)) else {
        return false;
    };
    let (ca, cb) = (measure::bbox(a).center(), measure::bbox(b).center());
    crosses(a, &rb, cb) || crosses(b, &ra, ca)
}

/// Whether a piece of `x`'s boundary (see [`surfaces_cross`]) has points `y`'s rays find on both
/// sides of `y`'s; `toward` is a point of `y`, which the points sampled on a ball's sphere face
/// toward and away from.
fn crosses(x: &Brep, y: &Rays, toward: Point3) -> bool {
    let split = |points: &mut dyn Iterator<Item = Point3>| {
        let (mut inside, mut outside) = (false, false);
        for p in points {
            match y.side(p) {
                Side::Inside => inside = true,
                Side::Outside => outside = true,
                Side::On => {}
            }
            if inside && outside {
                return true;
            }
        }
        false
    };
    for e in x.edge_ids() {
        let edge = x.edge(e);
        let Some(c) = &edge.curve else { continue };
        let (t0, t1) = edge.range;
        if split(
            &mut (0..=EDGE_SAMPLES)
                .map(|k| c.eval(t0 + (t1 - t0) * k as f64 / EDGE_SAMPLES as f64)),
        ) {
            return true;
        }
    }
    let spheres = x
        .face_ids()
        .all(|f| matches!(x.face(f).surface, crate::geom::Surface::Sphere(_)));
    if spheres
        && let Some(regions) = crate::rays::convex_regions(x)
        && let [Region::Ball { centre, radius }] = regions[..]
    {
        let mut ways = vec![Vec3::X, Vec3::Y, Vec3::Z];
        ways.extend((toward - centre).unit());
        let mut points = ways
            .into_iter()
            .flat_map(|u| [centre + u * radius, centre - u * radius]);
        return split(&mut points);
    }
    false
}

/// How many stretches each edge is split into for the points [`crosses`] asks about.
const EDGE_SAMPLES: usize = 8;

/// The coarsest deflection any mesh of [`Body::new`] has.
const COARSEST: f64 = MESHES[MESHES.len() - 1].linear;

/// How far apart the boundaries of two solids one of which holds the other must stand for
/// [`buried`] to answer: twice the margin of [`overlap`] at the coarsest meshes.
const BURIED: f64 = 2.0 * 2.0 * (COARSEST + COARSEST);

/// How two solids meet where both are convex and one holds the other with its boundary more than
/// [`BURIED`] inside the other's: they share the inner one's volume, as [`meeting`] measures it.
/// `None` where that is not shown.
///
/// A convex solid is the intersection of its faces' regions (see [`crate::rays::convex_regions`]),
/// each region's signed distance outside it convex and changing no faster than the point moves.
/// Over a convex inner solid each of those is greatest at a vertex of a polyhedron, the hull of its
/// vertices, and no more than at a ball's centre plus its radius. Where it is below `-c` over the
/// whole inner solid for every region of the outer, the inner lies inside the outer, and each
/// point of it at least `c` from the outer's faces, on which that region's distance is nought,
/// and so, less the tolerance, from its edges.
///
/// Meshes lie within the coarsest deflection `d` of their boundaries, so the boundaries `c > 8d`
/// apart leave the meshes more than `c - 2d`, beyond the margin `4d` of [`overlap`]: it finds no
/// surfaces near, and asks whether the outer mesh holds a corner of the inner one, which lies
/// more than `c - d` inside the outer solid, farther than its deflection from its mesh, and so is
/// held; while the inner mesh holds no corner of the outer one, which lies as far outside it. It
/// answers with the inner solid's volume, which is measured here the same way.
fn buried(a: &Brep, b: &Brep) -> Option<Meeting> {
    let (ka, kb) = (
        crate::rays::convex_regions(a)?,
        crate::rays::convex_regions(b)?,
    );
    if depth(&ka, b, &kb).is_some_and(|c| c > BURIED) {
        return Some(Meeting::Shared(measure::volume(b)));
    }
    if depth(&kb, a, &ka).is_some_and(|c| c > BURIED) {
        return Some(Meeting::Shared(measure::volume(a)));
    }
    None
}

/// The least depth of the convex solid `inner`, with regions `own`, inside every one of the
/// regions `of` (see [`buried`]): negative where it reaches out of one. `None` unless `inner` is a
/// ball or a polyhedron.
fn depth(of: &[Region], inner: &Brep, own: &[Region]) -> Option<f64> {
    let most: Box<dyn Fn(&Region) -> f64> = match own {
        [Region::Ball { centre, radius }] => {
            let (c, r) = (*centre, *radius);
            Box::new(move |g: &Region| g.outside(c) + r)
        }
        _ => {
            let flat = own.iter().all(|r| matches!(r, Region::Half { .. }))
                && inner
                    .edge_ids()
                    .all(|e| matches!(inner.edge(e).curve, Some(crate::geom::Curve::Line(_))));
            if !flat || inner.vertex_ids().next().is_none() {
                return None;
            }
            Box::new(move |g: &Region| {
                inner
                    .vertex_ids()
                    .map(|v| g.outside(inner.vertex(v).point))
                    .fold(f64::NEG_INFINITY, f64::max)
            })
        }
    };
    of.iter().map(|g| -most(g)).reduce(f64::min)
}

/// How finely [`swept_contact`] searches, and what it counts as one solid running into another.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Sweep {
    /// How deep inside both a point must lie for the move to have run in, mm, never less than the
    /// meshes' deflection: a sliver of the two thinner than twice this only touches.
    pub inside: f64,
    /// The finest cell the plane across the move is split into, mm: one ray stands for each, so
    /// material narrower than this across the move can slip between them.
    pub cell: f64,
    /// How much farther than the first contact the answer may lie, mm: the search stops once no
    /// cell left could hold a contact sooner by more than this.
    pub slack: f64,
}

impl Sweep {
    pub const fn new(inside: f64, cell: f64, slack: f64) -> Sweep {
        Sweep {
            inside,
            cell,
            slack,
        }
    }
}

impl Default for Sweep {
    /// Any point certainly inside both, the first contact itself, on cells a tenth of a
    /// millimetre wide.
    fn default() -> Sweep {
        Sweep {
            inside: 0.0,
            cell: 0.1,
            slack: 0.0,
        }
    }
}

/// A triangle seen along a move: its corners across it and how far along it each lies.
struct Seen {
    uv: [[f64; 2]; 3],
    w: [f64; 3],
    lo: [f64; 2],
    hi: [f64; 2],
    /// Facing along the move, or seen edge on: only such a triangle can lead its body into
    /// another.
    front: bool,
    /// Which solid of its body it bounds.
    part: u32,
    /// How far along the move its corners reach, least and most.
    own: (f64, f64),
    /// Its plane as `w = w0 + slope · (u − u0, v − v0)` from its first corner, or none seen edge
    /// on.
    slope: Option<[f64; 2]>,
}

impl Seen {
    fn new(t: &[Point3; 3], part: u32, [u, v, d]: [Vec3; 3]) -> Seen {
        let at = |p: Point3| {
            let x = p - Point3::new(0.0, 0.0, 0.0);
            ([x.dot(u), x.dot(v)], x.dot(d))
        };
        let (c, w): (Vec<[f64; 2]>, Vec<f64>) = t.iter().map(|&p| at(p)).unzip();
        let uv = [c[0], c[1], c[2]];
        let lo = [0, 1].map(|k| uv[0][k].min(uv[1][k]).min(uv[2][k]));
        let hi = [0, 1].map(|k| uv[0][k].max(uv[1][k]).max(uv[2][k]));
        // The mesh winds each triangle about its outward normal, and (u, v, d) is right-handed,
        // so the signed area across the move is the normal's share along it.
        let (e1, e2) = (t[1] - t[0], t[2] - t[0]);
        let facing = e1.cross(e2).dot(d);
        let span = e1.norm().max(e2.norm());
        let w = [w[0], w[1], w[2]];
        let own = (w[0].min(w[1]).min(w[2]), w[0].max(w[1]).max(w[2]));
        let [p, q, r] = uv;
        let (f1, f2) = ([q[0] - p[0], q[1] - p[1]], [r[0] - p[0], r[1] - p[1]]);
        let det = f1[0] * f2[1] - f1[1] * f2[0];
        let reach = (hi[0] - lo[0]).max(hi[1] - lo[1]);
        let slope = (det.abs() > 1e-12 * reach * reach.max(1.0)).then(|| {
            let (dw1, dw2) = (w[1] - w[0], w[2] - w[0]);
            [
                (dw1 * f2[1] - dw2 * f1[1]) / det,
                (dw2 * f1[0] - dw1 * f2[0]) / det,
            ]
        });
        Seen {
            uv,
            w,
            lo,
            hi,
            front: facing >= -1e-9 * span * span,
            part,
            own,
            slope,
        }
    }

    /// Whether the triangle, seen along the move, meets the cell: no edge's normal, nor either of
    /// the cell's sides, separates them, by the separating axis theorem (Gottschalk, Lin and
    /// Manocha, "OBBTree: A Hierarchical Structure for Rapid Interference Detection", SIGGRAPH
    /// 1996). A triangle seen edge on is a slanting segment, whose box would claim cells it never
    /// crosses.
    fn meets(&self, cell: &Cell) -> bool {
        if self.lo[0] > cell.hi[0]
            || self.hi[0] < cell.lo[0]
            || self.lo[1] > cell.hi[1]
            || self.hi[1] < cell.lo[1]
        {
            return false;
        }
        let corners = [
            [cell.lo[0], cell.lo[1]],
            [cell.hi[0], cell.lo[1]],
            [cell.lo[0], cell.hi[1]],
            [cell.hi[0], cell.hi[1]],
        ];
        (0..3).all(|k| {
            let (p, q) = (self.uv[k], self.uv[(k + 1) % 3]);
            let n = [q[1] - p[1], p[0] - q[0]];
            if n[0] == 0.0 && n[1] == 0.0 {
                return true;
            }
            let side = |c: [f64; 2]| n[0] * (c[0] - p[0]) + n[1] * (c[1] - p[1]);
            let tri = self.uv.map(side);
            let (t0, t1) = (
                tri[0].min(tri[1]).min(tri[2]),
                tri[0].max(tri[1]).max(tri[2]),
            );
            let box_side = corners.map(side);
            let (b0, b1) = (
                box_side.iter().copied().fold(f64::INFINITY, f64::min),
                box_side.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            );
            b0 <= t1 && b1 >= t0
        })
    }

    /// How far along the move the triangle reaches over `cell`: within its own corners', and,
    /// where it is not seen edge on, within its plane's at the cell's corners.
    fn depth_over(&self, cell: &Cell) -> (f64, f64) {
        let Some([a, b]) = self.slope else {
            return self.own;
        };
        // A plane over a rectangle is least and most at two of its corners.
        let p = self.uv[0];
        let base = self.w[0] - a * p[0] - b * p[1];
        let (au, bv) = (
            (a * cell.lo[0], a * cell.hi[0]),
            (b * cell.lo[1], b * cell.hi[1]),
        );
        let lo = base + au.0.min(au.1) + bv.0.min(bv.1);
        let hi = base + au.0.max(au.1) + bv.0.max(bv.1);
        (self.own.0.max(lo), self.own.1.min(hi))
    }

    /// Where the line across the plane at `(x, y)`, along the move, crosses the triangle.
    fn crossing(&self, x: f64, y: f64) -> Option<f64> {
        line_crossing([0, 1, 2].map(|k| {
            let [u, v] = self.uv[k];
            Vec3::new(u - x, v - y, self.w[k])
        }))
    }
}

/// A rectangle of the plane across a move, with the triangles of each body over it and the
/// least distance the move could go before running in there.
struct Cell {
    lo: [f64; 2],
    hi: [f64; 2],
    a: Vec<u32>,
    b: Vec<u32>,
    soonest: f64,
}

impl PartialEq for Cell {
    fn eq(&self, other: &Cell) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Cell {}

impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Cell) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    // Soonest first out of a max-heap; then by place, so the search is the same every run.
    fn cmp(&self, other: &Cell) -> std::cmp::Ordering {
        other
            .soonest
            .total_cmp(&self.soonest)
            .then(other.lo[0].total_cmp(&self.lo[0]))
            .then(other.lo[1].total_cmp(&self.lo[1]))
    }
}

/// How far `a` moves along `d` before it runs into `b`, both in one frame, or `None` when it passes
/// clear: [`swept_contacts`] for one body against one.
pub fn swept_contact(a: &Body, b: &Body, d: Vec3, how: &Sweep) -> Option<f64> {
    swept_contacts(&[a], &[b], d, how)[0]
}

/// How far the bodies `moving`, moved together along `d`, go before they run into each of
/// `fixed`, all in one frame: per fixed body, `None` where they pass it clear. They run into one
/// where they first carry a point at least [`Sweep::inside`] inside both, beyond what the two
/// share where they stand. A point inside both meshes farther than each mesh's deflection from it
/// is inside both exact solids, so the meshes' slivers where two surfaces coincide, a shaft along
/// its bore, never count. The moving bodies' triangles are seen along the move once for all the
/// fixed ones.
///
/// For each fixed body the plane across the move is split into cells, soonest possible contact
/// first. Over a cell each body's material lies within the reach of its triangles there, so a
/// cell where nothing of the fixed body lies ahead of the moving faces that face along the move is
/// clear, and the soonest they could reach it there is the gap from those faces' farthest to its
/// nearest. Only cells that could hold the first contact are split, down to [`Sweep::cell`],
/// where one ray decides each.
pub fn swept_contacts(moving: &[&Body], fixed: &[&Body], d: Vec3, how: &Sweep) -> Vec<Option<f64>> {
    let Some(frame) = across(d) else {
        return vec![None; fixed.len()];
    };
    let d = frame[2];
    let boxed = |bodies: &[&Body]| {
        let mut all = Aabb::EMPTY;
        for body in bodies {
            all.union(&body.bbox);
        }
        all
    };
    let (reach, from) = (boxed(fixed), boxed(moving));
    // The moving triangles a line along the move through any fixed body can cross, each solid of
    // each body numbered apart, so a ray's stretches in each keep their own parity.
    let mut sa = Vec::new();
    let mut first_part = 0;
    for body in moving {
        let mut near = Vec::new();
        body.bvh.along_line(&reach, d, &mut near);
        sa.extend(
            near.iter()
                .map(|&i| Seen::new(&body.triangle(i), first_part + body.part[i], frame)),
        );
        first_part += body.solids;
    }
    let ra = moving
        .iter()
        .map(|b| 1.01 * b.deflection)
        .fold(how.inside, f64::max);
    let clear_of_moving = |p: Point3| moving.iter().all(|b| b.clear_of(p, ra));
    fixed
        .iter()
        .map(|body| {
            let mut near = Vec::new();
            body.bvh.along_line(&from, d, &mut near);
            let sb: Vec<Seen> = near
                .iter()
                .map(|&i| Seen::new(&body.triangle(i), body.part[i], frame))
                .collect();
            let rb = (1.01 * body.deflection).max(how.inside);
            first_contact(&sa, &sb, frame, (ra, rb), how, &clear_of_moving, &|p| {
                body.clear_of(p, rb)
            })
        })
        .collect()
}

/// Two directions square to the unit `d` and `d` itself, a right-handed frame.
fn across(d: Vec3) -> Option<[Vec3; 3]> {
    let d = d.unit()?;
    let u = if d.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let u = (u - d * u.dot(d)).unit()?;
    Some([u, d.cross(u), d])
}

/// [`swept_contacts`] for the moving triangles `sa` against one fixed body's `sb`, seen along the
/// move in `frame`: `(ra, rb)` how far a point must lie from each side's meshes, and
/// `clear_a`/`clear_b` whether it does.
fn first_contact(
    sa: &[Seen],
    sb: &[Seen],
    [u, v, d]: [Vec3; 3],
    (ra, rb): (f64, f64),
    how: &Sweep,
    clear_a: &dyn Fn(Point3) -> bool,
    clear_b: &dyn Fn(Point3) -> bool,
) -> Option<f64> {
    if sb.is_empty() {
        return None;
    }
    let shadow = |s: &[Seen], of: &[u32]| {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for &i in of {
            let t = &s[i as usize];
            for k in 0..2 {
                lo[k] = lo[k].min(t.lo[k]);
                hi[k] = hi[k].max(t.hi[k]);
            }
        }
        (lo, hi)
    };
    let all_b: Vec<u32> = (0..sb.len() as u32).collect();
    let (lb, hb) = shadow(sb, &all_b);
    // Only the moving triangles over the fixed body's shadow.
    let all_a: Vec<u32> = (0..sa.len() as u32)
        .filter(|&i| {
            let t = &sa[i as usize];
            t.lo[0] <= hb[0] && t.hi[0] >= lb[0] && t.lo[1] <= hb[1] && t.hi[1] >= lb[1]
        })
        .collect();
    if all_a.is_empty() {
        return None;
    }
    let (la, ha) = shadow(sa, &all_a);
    let lo = [la[0].max(lb[0]), la[1].max(lb[1])];
    let hi = [ha[0].min(hb[0]), ha[1].min(hb[1])];
    // Shadows meeting only along a line hold no material in common.
    if hi[0] <= lo[0] || hi[1] <= lo[1] {
        return None;
    }
    // Over a cell: the triangles of each over it, and the soonest `a` could run into `b` there.
    let make = |lo: [f64; 2], hi: [f64; 2], pa: &[u32], pb: &[u32]| -> Option<Cell> {
        let mut cell = Cell {
            lo,
            hi,
            a: Vec::new(),
            b: Vec::new(),
            soonest: 0.0,
        };
        // Only `a`'s faces facing along the move can lead it into `b`.
        let mut ka = Vec::new();
        let (mut a_near, mut a_far) = (f64::INFINITY, f64::NEG_INFINITY);
        for &i in pa {
            let t = &sa[i as usize];
            if t.meets(&cell) {
                ka.push(i);
                if t.front {
                    let (x, y) = t.depth_over(&cell);
                    a_near = a_near.min(x);
                    a_far = a_far.max(y);
                }
            }
        }
        if ka.is_empty() || a_near > a_far {
            return None;
        }
        // Only what of `b` reaches past `a`'s near end can be run into: a wall wholly behind it
        // says nothing of how soon.
        let mut kb = Vec::new();
        let mut ahead = f64::INFINITY;
        for &i in pb {
            let t = &sb[i as usize];
            if t.meets(&cell) {
                kb.push(i);
                let (near, far) = t.depth_over(&cell);
                if far > a_near {
                    ahead = ahead.min(near);
                }
            }
        }
        if !ahead.is_finite() {
            return None;
        }
        cell.a = ka;
        cell.b = kb;
        cell.soonest = (ahead - a_far).max(0.0);
        Some(cell)
    };
    let mut queue = BinaryHeap::new();
    queue.extend(make(lo, hi, &all_a, &all_b));
    let mut best = f64::INFINITY;
    while let Some(cell) = queue.pop() {
        if cell.soonest >= best - how.slack {
            break;
        }
        let size = (cell.hi[0] - cell.lo[0]).max(cell.hi[1] - cell.lo[1]);
        if size > how.cell {
            // Halved along each side longer than the finest cell, so no two children are one.
            let halves = |k: usize| {
                let (lo, hi) = (cell.lo[k], cell.hi[k]);
                if hi - lo > how.cell {
                    let mid = 0.5 * (lo + hi);
                    vec![(lo, mid), (mid, hi)]
                } else {
                    vec![(lo, hi)]
                }
            };
            for (x0, x1) in halves(0) {
                for (y0, y1) in halves(1) {
                    queue.extend(make([x0, y0], [x1, y1], &cell.a, &cell.b));
                }
            }
            continue;
        }
        // Off the centre by an irrational share, so the ray does not run along a mesh's edges.
        let x = cell.lo[0] + (0.5 + 0.0618) * (cell.hi[0] - cell.lo[0]);
        let y = cell.lo[1] + (0.5 - 0.0414) * (cell.hi[1] - cell.lo[1]);
        let (Some(on_a), Some(on_b)) = (stretches(sa, &cell.a, x, y), stretches(sb, &cell.b, x, y))
        else {
            continue;
        };
        let place = Point3::new(0.0, 0.0, 0.0) + u * x + v * y;
        if let Some(t) = ray_contact(
            &on_a,
            &on_b,
            |at, travel| {
                let p = place + d * at;
                clear_b(p) && clear_a(p - d * travel)
            },
            2.0 * (ra + rb),
        ) {
            best = best.min(t);
        }
    }
    best.is_finite().then_some(best)
}

/// Where the line across the plane at `(x, y)` runs inside the body the triangles `tris` of `s`
/// bound: inside each solid between its crossings in pairs, and inside the body where inside any.
/// A host's exit and its insert's entry fall at one place, which one list would cancel. `None`
/// where a solid is crossed an odd number of times, which a closed mesh never is.
fn stretches(s: &[Seen], tris: &[u32], x: f64, y: f64) -> Option<Vec<(f64, f64)>> {
    let mut ws: Vec<(u32, f64)> = tris
        .iter()
        .filter_map(|&i| {
            let t = &s[i as usize];
            Some((t.part, t.crossing(x, y)?))
        })
        .collect();
    ws.sort_by(|p, q| p.0.cmp(&q.0).then(p.1.total_cmp(&q.1)));
    let mut out: Vec<(f64, f64)> = Vec::new();
    for run in ws.chunk_by(|p, q| p.0 == q.0) {
        if !run.len().is_multiple_of(2) {
            return None;
        }
        out.extend(run.chunks(2).map(|c| (c[0].1, c[1].1)));
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in out {
        match merged.last_mut() {
            Some(last) if lo <= last.1 + 1e-9 => last.1 = last.1.max(hi),
            _ => merged.push((lo, hi)),
        }
    }
    Some(merged)
}

/// Along one ray with `a`'s stretches `on_a` moving ahead into `b`'s `on_b`: the travel of a
/// leading end to `b` where it then reaches a point `certain` holds inside both, the point's place
/// and the travel to it given, first tried `first` past the meeting and twice as deep each time.
/// The move must add to what the two share along the ray by half that depth: a part sliding along
/// a fit modelled tight pushes its front into the other as far as its back comes out of it.
fn ray_contact(
    on_a: &[(f64, f64)],
    on_b: &[(f64, f64)],
    certain: impl Fn(f64, f64) -> bool,
    first: f64,
) -> Option<f64> {
    let mut tries: Vec<(f64, f64, f64)> = Vec::new();
    for &(p0, lead) in on_a {
        for &(q0, q1) in on_b {
            if q1 <= lead {
                continue;
            }
            let from = q0.max(lead);
            let mut depth = first;
            while from + depth < q1 && depth <= lead - p0 {
                tries.push((from - lead, from + depth - lead, from + 0.5 * depth));
                depth *= 2.0;
            }
        }
    }
    tries.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)));
    let shared = |t: f64| -> f64 {
        let mut total = 0.0;
        for &(p0, p1) in on_a {
            for &(q0, q1) in on_b {
                total += ((p1 + t).min(q1) - (p0 + t).max(q0)).max(0.0);
            }
        }
        total
    };
    let start = shared(0.0);
    tries
        .into_iter()
        .find(|&(contact, travel, at)| {
            shared(travel) - start >= 0.5 * (travel - contact) && certain(at, travel)
        })
        .map(|t| t.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        math::{Frame, Vec2},
        profile::Profile,
        sweep::extrude,
    };

    fn solid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let c = Vec2::new(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]));
        let frame = Frame::new(Vec3::new(0.0, 0.0, lo[2]), Vec3::Z, Vec3::X).unwrap();
        let p = Profile::rect(c, hi[0] - lo[0], hi[1] - lo[1]);
        extrude(&p, &frame, hi[2] - lo[2], "k").unwrap()
    }

    fn block(lo: [f64; 3], hi: [f64; 3]) -> Body {
        Body::new(solid(lo, hi)).unwrap()
    }

    fn moved(x: f64, y: f64, z: f64) -> Transform {
        Transform::translation(Vec3::new(x, y, z))
    }

    #[test]
    fn blocks_apart_touching_and_sharing() {
        // A 10 mm cube against a 4 mm one moved along x: 1 mm clear of it, on its face, and 1.5 mm
        // into it, sharing 1.5 × 4 × 4 = 24 mm³.
        let a = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let b = block([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
        assert_eq!(
            overlap(&a, &b, &moved(11.0, 3.0, 3.0)).unwrap(),
            Overlap::Apart
        );
        assert_eq!(
            overlap(&a, &b, &moved(10.0, 3.0, 3.0)).unwrap(),
            Overlap::Touching
        );
        let v = overlap(&a, &b, &moved(8.5, 3.0, 3.0)).unwrap().volume();
        assert!((v - 24.0).abs() < 1e-9, "{v}");
    }

    #[test]
    fn a_meeting_measures_a_gap_the_meshes_cannot_see() {
        // The 4 mm cube a hundred-thousandth of a millimetre clear of the 10 mm one's face: their
        // meshes meet, they share nothing, and the gap is the hundred-thousandth.
        let a = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let b = block([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
        let Meeting::Apart(gap) = meeting(&a, &b, &moved(10.0 + 1e-5, 3.0, 3.0)).unwrap() else {
            panic!("a clear pair read as meeting");
        };
        assert!((gap - 1e-5).abs() < 1e-9, "{gap}");
        assert_eq!(
            meeting(&a, &b, &moved(10.0, 3.0, 3.0)).unwrap(),
            Meeting::Touching
        );
        let Meeting::Apart(far) = meeting(&a, &b, &moved(13.0, 3.0, 3.0)).unwrap() else {
            panic!("a clear pair read as meeting");
        };
        assert!((far - 3.0).abs() < 1e-9, "{far}");
        let shared = between(
            &solid([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]),
            &solid([8.5, 3.0, 3.0], [12.5, 7.0, 7.0]),
        )
        .unwrap();
        let Meeting::Shared(v) = shared else {
            panic!("an overlapping pair read as {shared:?}");
        };
        assert!((v - 24.0).abs() < 1e-9, "{v}");
    }

    #[test]
    fn triangles_parted_by_a_plane_are_farther_apart_than_it_says() {
        // Pairs of triangles drawn by a fixed generator, a few of them nearly parallel and close,
        // against reaches from a hair to their size: a pair a plane parts is farther apart.
        let mut seed: u64 = 0x5eed_0007;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut parted, mut kept) = (0, 0);
        for k in 0..4000 {
            let mut v = || Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
            let a = [v(), v(), v()];
            let b = if k % 2 == 0 {
                [v(), v(), v()]
            } else {
                // Nearly parallel to `a`, a little way off it along its normal.
                let n = (a[1] - a[0]).cross(a[2] - a[0]).unit().unwrap();
                let lift = 0.05 * v().x;
                a.map(|p| p + n * lift + v() * 0.01)
            };
            let gap = triangles(&a, &b);
            for d in [1e-6, 1e-3, 0.02, 0.05, 0.3] {
                if planes_part(&a, &b, d) {
                    parted += 1;
                    assert!(gap > d, "pair {k}: {gap} within {d}");
                } else {
                    kept += 1;
                }
            }
        }
        assert!(parted > 1000 && kept > 1000, "{parted} parted, {kept} kept");
    }

    /// How two solids meet by meshing both, the way [`between`] does where nothing stands them
    /// apart first.
    fn meshed_meeting(a: &Brep, b: &Brep) -> Meeting {
        let (x, y) = (Body::new(a.clone()).unwrap(), Body::new(b.clone()).unwrap());
        meeting(&x, &y, &Transform::IDENTITY).unwrap()
    }

    #[test]
    fn solids_stood_apart_before_meshing_meet_as_their_meshes_say() {
        // Balls, blocks turned every way and a ball against a block, placed from overlapping to
        // well apart and a hair off one another; and blocks whose boxes stand apart.
        let mut seed: u64 = 0x5eed_0004;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut shown = 0;
        for k in 0..30 {
            let mut v = || Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
            let (z, x) = (v(), v());
            let frame = Frame::new(Vec3::ZERO, z, x).unwrap();
            let (dir, at) = (v().unit().unwrap(), v());
            let reach = [0.5, 1.5, 2.0 + 1e-5, 4.0][k % 4];
            let offset = at * 0.1 + dir * reach;
            let ball = |o: Vec3, r: f64| {
                crate::primitive::sphere(&Frame::new(o, z, x).unwrap(), r, "s").unwrap()
            };
            let cube = |o: Vec3| {
                let f = Frame { origin: o, ..frame };
                crate::primitive::block(&f, Vec3::new(2.0, 1.5, 1.0), "b").unwrap()
            };
            let (a, b) = match k % 3 {
                0 => (ball(Vec3::ZERO, 1.0), ball(offset, 1.0)),
                1 => (cube(Vec3::ZERO), cube(offset)),
                _ => (cube(Vec3::ZERO), ball(offset, 0.75)),
            };
            let got = between(&a, &b).unwrap();
            assert_eq!(got, meshed_meeting(&a, &b), "pair {k}");
            shown += usize::from(matches!(got, Meeting::Apart(_)));
        }
        assert!(shown >= 10, "{shown} apart");
        // Boxes apart by a hair along x, and blocks turned the same way a hair apart face to face.
        let a = solid([0.0; 3], [2.0; 3]);
        for gap in [2e-7, 1e-4, 3.0] {
            let b = solid([2.0 + gap, 0.5, 0.5], [3.0 + gap, 1.5, 1.5]);
            let got = between(&a, &b).unwrap();
            assert_eq!(got, meshed_meeting(&a, &b), "gap {gap}");
            let Meeting::Apart(d) = got else {
                panic!("a clear pair read as {got:?}");
            };
            assert!((d - gap).abs() <= 1e-9, "{d} for {gap}");
        }
    }

    /// A fixed generator of numbers in [0, 1), for placements the same on every run.
    fn lcg(seed: u64) -> impl FnMut() -> f64 {
        let mut seed = seed;
        move || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn solids_settled_without_meshes_meet_as_their_meshes_say() {
        // Pairs like an assembly's, each turned its own way: blocks overlapping, balls
        // overlapping, a shaft pressed into a tube, blocks face to face, a ball inside a block and
        // a block inside a ball, either way round. Each is settled without a mesh, by the route
        // named, and meets as the meshes say.
        let mut next = lcg(0x5eed_0011);
        let (mut crossed, mut touched, mut held) = (0, 0, 0);
        for k in 0..18 {
            let mut v = || Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
            let (z, x, o) = (v(), v(), v());
            let frame = Frame::new(o * 4.0, z, x).unwrap();
            let at = |p: Vec3| Frame {
                origin: frame.origin + frame.x * p.x + frame.y * p.y + frame.z * p.z,
                ..frame
            };
            let s = 0.5 + next();
            let block = |o: Vec3, d: Vec3| crate::primitive::block(&at(o), d, "b").unwrap();
            let ball = |o: Vec3, r: f64| crate::primitive::sphere(&at(o), r, "s").unwrap();
            let (a, b) = match k % 6 {
                0 => (
                    block(Vec3::ZERO, Vec3::new(4.0, 3.0, 2.0)),
                    block(
                        Vec3::new(1.0 + 2.5 * s, 2.0 * s - 0.5, 4.0 * s - 4.5),
                        Vec3::new(3.0, 3.0, 3.0),
                    ),
                ),
                1 => (
                    ball(Vec3::ZERO, 1.5),
                    ball(Vec3::new(0.8 + 1.6 * s, 0.0, 0.0), 2.0),
                ),
                2 => {
                    let tube = boolean::difference(
                        &crate::primitive::cylinder(&at(Vec3::ZERO), 2.0, 4.0, "t").unwrap(),
                        &crate::primitive::cylinder(&at(-Vec3::Z), 1.0, 6.0, "h").unwrap(),
                    )
                    .unwrap();
                    let shaft = crate::primitive::cylinder(&at(-Vec3::Z), 1.0 + 0.03 * s, 6.0, "p")
                        .unwrap();
                    if k % 4 == 0 {
                        (tube, shaft)
                    } else {
                        (shaft, tube)
                    }
                }
                3 => (
                    block(Vec3::ZERO, Vec3::new(3.0, 3.0, 3.0)),
                    block(Vec3::new(3.0, s - 1.0, 0.5 - s), Vec3::new(3.0, 3.0, 3.0)),
                ),
                4 => {
                    let (host, pin) = (
                        block(Vec3::ZERO, Vec3::new(6.0, 6.0, 6.0)),
                        ball(Vec3::new(3.0, 3.0, 3.0) + Vec3::X * (0.3 * s - 0.3), 1.0),
                    );
                    if k % 4 == 0 { (host, pin) } else { (pin, host) }
                }
                _ => (
                    ball(Vec3::ZERO, 4.0),
                    block(Vec3::new(-0.5, -0.5, s - 1.0), Vec3::new(1.0, 1.0, 1.0)),
                ),
            };
            let route = if thin(&a, &b) {
                touched += 1;
                "thin"
            } else if surfaces_cross(&a, &b) {
                crossed += 1;
                "crossing"
            } else if buried(&a, &b).is_some() {
                held += 1;
                "buried"
            } else {
                "meshes"
            };
            let want = [
                "crossing", "crossing", "crossing", "thin", "buried", "buried",
            ][k % 6];
            assert_eq!(route, want, "pair {k}");
            assert_eq!(between(&a, &b).unwrap(), meshed_meeting(&a, &b), "pair {k}");
        }
        assert_eq!((crossed, touched, held), (9, 3, 6));
    }

    #[test]
    fn a_ball_near_a_face_of_its_host_is_left_to_the_meshes() {
        // A ball r 1 inside a 6 mm block, 0.5 mm off its floor: within the margin the coarsest
        // meshes could close, so neither the crossing nor the burial is shown, and the meshes say.
        let frame = Frame::new(Vec3::ZERO, Vec3::new(0.2, 0.1, 1.0), Vec3::X).unwrap();
        let host = crate::primitive::block(&frame, Vec3::new(6.0, 6.0, 6.0), "b").unwrap();
        let o = frame.origin + frame.x * 3.0 + frame.y * 3.0 + frame.z * 1.5;
        let pin = crate::primitive::sphere(&Frame { origin: o, ..frame }, 1.0, "s").unwrap();
        assert!(!thin(&host, &pin) && !surfaces_cross(&host, &pin));
        assert_eq!(buried(&host, &pin), None);
        let got = between(&host, &pin).unwrap();
        assert_eq!(got, meshed_meeting(&host, &pin));
        let Meeting::Shared(v) = got else {
            panic!("a held ball read as {got:?}");
        };
        assert!((v - 4.0 / 3.0 * std::f64::consts::PI).abs() < 1e-9, "{v}");
    }

    #[test]
    fn polyhedra_share_less_than_their_thinnest_overlap_allows() {
        // Blocks turned every way, a second one moved along the first's x from overlapping by a
        // millimetre to face to face and a millimetre apart: only face to face, or apart, is thin,
        // and a pair that is thin shares nothing by its exact intersection.
        let mut next = lcg(0x5eed_0012);
        for k in 0..36 {
            let mut v = || Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
            let (o, z, x) = (v(), v(), v());
            let frame = Frame::new(o * 10.0, z, x).unwrap();
            let shift = [-1.0, -1e-3, 0.0, 0.0, 1e-3, 1.0][k % 6];
            let o = frame.origin + frame.x * (2.0 + shift) + frame.y * (next() - 0.5);
            let a = crate::primitive::block(&frame, Vec3::new(2.0, 2.0, 2.0), "a").unwrap();
            let b = crate::primitive::block(
                &Frame { origin: o, ..frame },
                Vec3::new(2.0, 1.5, 1.0),
                "b",
            )
            .unwrap();
            assert_eq!(thin(&a, &b), shift >= 0.0, "pair {k}");
            if thin(&a, &b) {
                let shared = boolean::intersection(&a, &b).map_or(0.0, |s| measure::volume(&s));
                assert!(shared <= TOUCHING_MM3, "pair {k}: {shared}");
            }
        }
        // A ball is no polyhedron, and a block crossing another is not thin.
        let unit = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let ball = crate::primitive::sphere(&unit, 1.0, "s").unwrap();
        assert!(!thin(&solid([0.0; 3], [1.0; 3]), &ball));
        assert!(!thin(
            &solid([0.0; 3], [4.0, 1.0, 1.0]),
            &solid([1.0, -1.0, -1.0], [2.0, 2.0, 2.0])
        ));
    }

    #[test]
    fn a_solid_is_buried_only_as_deep_as_its_closed_form_says() {
        // A ball r inside a 6 mm block at its centre lies 3 − r deep, buried past twice the
        // coarsest margin; a block 1 mm across inside a ball r 4 at its centre lies 4 − √3/2 deep.
        let host = solid([0.0; 3], [6.0; 3]);
        let regions = crate::rays::convex_regions(&host).unwrap();
        for r in [0.5, 1.0, 1.3, 1.5, 2.0] {
            let f = Frame::new(Vec3::new(3.0, 3.0, 3.0), Vec3::Z, Vec3::X).unwrap();
            let pin = crate::primitive::sphere(&f, r, "s").unwrap();
            let own = crate::rays::convex_regions(&pin).unwrap();
            let c = depth(&regions, &pin, &own).unwrap();
            assert!((c - (3.0 - r)).abs() < 1e-9, "{c} for {r}");
            assert_eq!(buried(&host, &pin).is_some(), 3.0 - r > BURIED, "{r}");
        }
        let f = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let ball = crate::primitive::sphere(&f, 4.0, "s").unwrap();
        let cube = solid([-0.5; 3], [0.5; 3]);
        let (kb, kc) = (
            crate::rays::convex_regions(&ball).unwrap(),
            crate::rays::convex_regions(&cube).unwrap(),
        );
        let c = depth(&kb, &cube, &kc).unwrap();
        assert!((c - (4.0 - 0.75f64.sqrt())).abs() < 1e-9, "{c}");
        // The ball reaches out of the cube.
        assert!(depth(&kc, &ball, &kb).unwrap() < 0.0);
    }

    #[test]
    fn a_block_buried_whole_shares_its_volume() {
        // The 4 mm cube 3 mm inside the 10 mm one on every side: no faces meet and the meshes stay
        // apart, so the ray parity finds it held. It shares all 64 mm³, either way round.
        let a = block([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let b = block([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
        let inside = moved(3.0, 3.0, 3.0);
        for v in [
            overlap(&a, &b, &inside).unwrap().volume(),
            overlap(&b, &a, &inside.inverse()).unwrap().volume(),
        ] {
            assert!((v - 64.0).abs() < 1e-9, "{v}");
        }
    }

    /// How `small` with its corner at `at` meets `host`, asked either way round.
    fn either_way(host: &Body, small: &Body, at: [f64; 3]) -> [Overlap; 2] {
        let at = moved(at[0], at[1], at[2]);
        [
            overlap(host, small, &at).unwrap(),
            overlap(small, host, &at.inverse()).unwrap(),
        ]
    }

    /// Whether each answer is `volume` shared, or none for 0.
    fn all_share(got: [Overlap; 2], volume: f64) -> bool {
        got.iter().all(|o| match o {
            Overlap::Shared(v) => volume > 0.0 && (v - volume).abs() < 1e-9,
            o => volume == 0.0 && *o == Overlap::Apart,
        })
    }

    /// Every whole-millimetre place from `lo` to `hi`.
    fn places(lo: [i32; 3], hi: [i32; 3]) -> impl Iterator<Item = [f64; 3]> {
        (lo[0]..=hi[0]).flat_map(move |x| {
            (lo[1]..=hi[1])
                .flat_map(move |y| (lo[2]..=hi[2]).map(move |z| [x, y, z].map(f64::from)))
        })
    }

    #[test]
    fn a_block_whole_inside_a_cube_is_held_at_every_millimetre() {
        // A 4 × 5 × 6 mm block at least 1 mm inside a 20 mm cube on every side shares its 120 mm³.
        // From many of these places a straight line out runs through an edge, a corner or the side
        // two of the cube's triangles share: from (5, 5, 5), along (1, 1, 1) and (−1, 2, 3).
        let cube = block([0.0; 3], [20.0; 3]);
        let small = block([0.0; 3], [4.0, 5.0, 6.0]);
        for at in places([1; 3], [15, 14, 13]) {
            let got = either_way(&cube, &small, at);
            assert!(all_share(got, 120.0), "{got:?} at {at:?}");
        }
        for z in [5.0, 5.001, 6.0] {
            let Meeting::Shared(v) = meeting(&cube, &small, &moved(5.0, 5.0, z)).unwrap() else {
                panic!("a held block read as clear at z = {z}");
            };
            assert!((v - 120.0).abs() < 1e-9, "{v}");
        }
    }

    #[test]
    fn a_way_out_through_a_corner_an_edge_or_a_diagonal_counts_as_one() {
        // A 1 mm block with a corner at the middle of a 20 mm cube, which holds it, and of the
        // same cube with an 8 mm void round its middle, which does not. Each cube is turned until
        // the line from the middle to one of its corners, to a point of one of its edges or of a
        // face's diagonal runs along each axis either way and along three slanting directions.
        let cube = solid([-10.0; 3], [10.0; 3]);
        let hollow = boolean::difference(&cube, &solid([-4.0; 3], [4.0; 3])).unwrap();
        let hosts = [
            (Body::new(cube).unwrap(), 1.0),
            (Body::new(hollow).unwrap(), 0.0),
        ];
        let small = block([0.0; 3], [1.0; 3]);
        let corner = small.points()[0];
        let ways = [
            Vec3::X,
            Vec3::Y,
            Vec3::Z,
            -Vec3::X,
            -Vec3::Y,
            -Vec3::Z,
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(-1.0, 2.0, 3.0),
            Vec3::new(2.0, -1.0, 1.0),
        ];
        for sign in places([-1; 3], [1; 3]).filter(|s| s.iter().all(|&x| x != 0.0)) {
            for to in [[10.0, 10.0, 10.0], [10.0, 10.0, 3.0], [10.0, 4.0, 4.0]] {
                let to = Vec3::new(sign[0] * to[0], sign[1] * to[1], sign[2] * to[2]);
                for way in ways {
                    let axis = to.cross(way);
                    let turn = axis.norm().atan2(to.dot(way));
                    let turn =
                        Transform::rotation(Vec3::ZERO, axis.unit().unwrap_or(Vec3::Z), turn);
                    for (host, volume) in &hosts {
                        let at = (Vec3::ZERO - corner).to_array();
                        let got = either_way(&host.moved(&turn), &small, at);
                        assert!(all_share(got, *volume), "{got:?}, {to:?} along {way:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_block_in_a_void_is_apart_and_one_in_the_wall_round_it_is_held() {
        // A 20 mm cube with a void from 5 to 15 mm along each axis. A 4 × 5 × 6 mm block at least
        // 1 mm clear of the void's walls inside it is apart from the cube, and a 2 mm cube 1 mm
        // clear of both skins of the 5 mm floor under the void shares its 8 mm³.
        let void = solid([5.0; 3], [15.0; 3]);
        let host = boolean::difference(&solid([0.0; 3], [20.0; 3]), &void).unwrap();
        let host = Body::new(host).unwrap();
        let small = block([0.0; 3], [4.0, 5.0, 6.0]);
        for at in places([6; 3], [10, 9, 8]) {
            let got = either_way(&host, &small, at);
            assert!(all_share(got, 0.0), "{got:?} at {at:?}");
        }
        let small = block([0.0; 3], [2.0; 3]);
        for at in places([1; 3], [17, 17, 2]) {
            let got = either_way(&host, &small, at);
            assert!(all_share(got, 8.0), "{got:?} at {at:?}");
        }
    }

    #[test]
    fn a_block_is_held_by_any_solid_of_a_body_and_not_between_them() {
        // Two 20 × 20 mm blocks 4 mm apart along x, as two bodies joined and as one block cut in
        // two: a 2 mm cube 1 mm clear of all their faces lies in one of them or between them.
        let (left, right) = ([0.0; 3], [24.0, 0.0, 0.0]);
        let joined = Body::joined(&[&block(left, [20.0; 3]), &block(right, [44.0, 20.0, 20.0])]);
        let cut = boolean::difference(
            &solid(left, [44.0, 20.0, 20.0]),
            &solid([20.0, -1.0, -1.0], [24.0, 21.0, 21.0]),
        );
        let small = block([0.0; 3], [2.0; 3]);
        for host in [joined, Body::new(cut.unwrap()).unwrap()] {
            for at in places([1; 3], [41, 17, 17]) {
                let volume = match at[0] {
                    21.0 => 0.0,
                    x if (18.0..25.0).contains(&x) => continue,
                    _ => 8.0,
                };
                let got = either_way(&host, &small, at);
                assert!(all_share(got, volume), "{got:?} at {at:?}");
            }
        }
    }

    #[test]
    fn a_block_in_a_notch_inside_its_box_but_clear_of_it_is_apart() {
        // An L of two blocks with its 5 × 5 notch open at a corner: a 2 mm cube 1.5 mm into the
        // notch from both open sides lies inside the L's box, clear of every face.
        let lower = solid([0.0, 0.0, 0.0], [10.0, 5.0, 4.0]);
        let upper = solid([0.0, 5.0, 0.0], [5.0, 10.0, 4.0]);
        let l = Body::new(boolean::union(&lower, &upper).unwrap()).unwrap();
        let cube = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        assert_eq!(
            overlap(&l, &cube, &moved(6.5, 6.5, 1.0)).unwrap(),
            Overlap::Apart
        );
    }

    #[test]
    fn a_swept_block_runs_into_a_wall_after_its_gap_and_never_backing_away() {
        let a = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let wall = block([5.0, -1.0, -1.0], [6.0, 3.0, 3.0]);
        let ahead = swept_contact(&a, &wall, Vec3::X, &Sweep::default()).unwrap();
        assert!((ahead - 3.0).abs() < 1e-9, "{ahead}");
        assert_eq!(swept_contact(&a, &wall, -Vec3::X, &Sweep::default()), None);
        // Across, the wall is never in the way.
        assert_eq!(swept_contact(&a, &wall, Vec3::Y, &Sweep::default()), None);
    }

    #[test]
    fn a_swept_shaft_slides_on_through_a_bore_its_own_size_but_not_sideways() {
        let plate = solid([-5.0, -5.0, 0.0], [5.0, 5.0, 4.0]);
        let axis = Frame::new(Vec3::new(0.0, 0.0, -3.0), Vec3::Z, Vec3::X).unwrap();
        let hole = crate::primitive::cylinder(&axis, 2.0, 10.0, "h").unwrap();
        let plate = Body::new(crate::boolean::difference(&plate, &hole).unwrap()).unwrap();
        let mut shaft = crate::primitive::cylinder(&axis, 2.0, 5.0, "s").unwrap();
        shaft.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 0.137));
        let shaft = Body::new(shaft).unwrap();
        assert_eq!(
            swept_contact(&shaft, &plate, Vec3::Z, &Sweep::default()),
            None
        );
        assert_eq!(
            swept_contact(&shaft, &plate, -Vec3::Z, &Sweep::default()),
            None
        );
        // Across, and tilted off the axis, it is in the bore's wall at once.
        let hit = swept_contact(&shaft, &plate, Vec3::X, &Sweep::default()).unwrap();
        assert!(hit < 1e-6, "{hit}");
        let tilted = Vec3::new(0.05, 0.0, 1.0);
        assert!(swept_contact(&shaft, &plate, tilted, &Sweep::default()).is_some_and(|t| t < 1e-6));
    }

    #[test]
    fn a_swept_pin_meets_a_wall_whatever_edge_lies_behind_it() {
        // A pin 0.1 mm square rising to a wall 4 mm above it. Behind the wall a tooth reaches in
        // from one side, and its edge touches the one line the pin's only cell is judged by, 0.5618
        // of the way across: a tooth the pin never comes to does not hide the wall.
        let pin = block([0.0, 0.0, -2.0], [0.1, 0.1, 0.0]);
        let tip = (0.5 + 0.0618) * 0.1;
        let upright = Frame::new(Vec3::new(0.0, 3.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        for side in [1.0, -1.0] {
            let mut outline = [
                [-3.0 * side, 4.0],
                [5.0 * side, 4.0],
                [5.0 * side, 9.0],
                [4.0 * side, 9.0],
                [tip, 7.0],
                [4.0 * side, 5.0],
                [-3.0 * side, 5.0],
            ]
            .map(|[x, z]| Vec2::new(x, z));
            if side < 0.0 {
                outline.reverse();
            }
            let outline = Profile::polygon(&outline, &["a", "b", "c", "d", "e", "f", "g"]);
            let wall = Body::new(extrude(&outline, &upright, 6.0, "w").unwrap()).unwrap();
            let t = swept_contact(&pin, &wall, Vec3::Z, &Sweep::default());
            assert!(t.is_some_and(|t| (t - 4.0).abs() < 1e-9), "{t:?}");
        }
    }

    #[test]
    fn a_swept_move_counts_only_what_it_adds_to_an_overlap_in_place() {
        let a = block([0.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
        let b = block([2.0, 0.0, 0.0], [6.0, 2.0, 2.0]);
        assert_eq!(swept_contact(&a, &b, -Vec3::X, &Sweep::default()), None);
        let on = swept_contact(&a, &b, Vec3::X, &Sweep::default()).unwrap();
        assert!(on < 1e-9, "{on}");
    }

    #[test]
    fn a_swept_ball_runs_into_a_slanted_block_where_its_face_first_touches_it() {
        // A ball r 1.3 at (1, 1.2, 0.9) moving along d toward a block's face x = 4, turned 0.4 rad
        // about z round (4.5, 1, 1): the face's outward normal is n = (−cos 0.4, −sin 0.4, 0), and
        // the ball touches it once its centre has closed to r, after (n·(c − p) − r) / (−n·d),
        // with p any point of the face; the point it touches lies well inside the face.
        let c = Vec3::new(1.0, 1.2, 0.9);
        let f = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
        let ball = Body::new(crate::primitive::sphere(&f, 1.3, "s").unwrap()).unwrap();
        let turn = 0.4_f64;
        let mut slab = solid([4.0, -2.0, -2.0], [5.0, 4.0, 4.0]);
        slab.transform(&Transform::rotation(
            Vec3::new(4.5, 1.0, 1.0),
            Vec3::Z,
            turn,
        ));
        let slab = Body::new(slab).unwrap();
        let d = Vec3::new(1.0, 0.2, 0.1).unit().unwrap();
        let n = Vec3::new(-turn.cos(), -turn.sin(), 0.0);
        let p = Vec3::new(4.5 - 0.5 * turn.cos(), 1.0 - 0.5 * turn.sin(), 1.0);
        let want = ((c - p).dot(n) - 1.3) / -n.dot(d);
        let t = swept_contact(&ball, &slab, d, &Sweep::default()).unwrap();
        // Within the ball's mesh's chord of its surface, and the rays' spacing across its curve.
        assert!((t - want).abs() < 0.02, "{t} against {want}");
    }

    #[test]
    fn a_host_and_its_insert_joined_move_as_one_and_meet_as_one() {
        // A 10 × 10 × 4 plate with a pocket r 2 down to z = 2, and an insert filling it flush:
        // up the middle a ray leaves the plate where it enters the insert, which one list of
        // crossings would cancel, losing every ray under a 2 mm block 3 mm above.
        let plate = solid([-5.0, -5.0, 0.0], [5.0, 5.0, 4.0]);
        let mouth = Frame::new(Vec3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        let pocket = crate::primitive::cylinder(&mouth, 2.0, 3.0, "h").unwrap();
        let plate = Body::new(crate::boolean::difference(&plate, &pocket).unwrap()).unwrap();
        let insert = Body::new(crate::primitive::cylinder(&mouth, 2.0, 2.0, "i").unwrap()).unwrap();
        let both = Body::joined(&[&plate, &insert]);
        let above = block([-1.0, -1.0, 7.0], [1.0, 1.0, 8.0]);
        let t = swept_contact(&both, &above, Vec3::Z, &Sweep::default()).unwrap();
        assert!((t - 3.0).abs() < 1e-9, "{t}");
        let beside = block([6.0, -1.0, 0.0], [8.0, 1.0, 9.0]);
        assert_eq!(
            swept_contact(&both, &beside, Vec3::Z, &Sweep::default()),
            None
        );
    }

    #[test]
    fn a_pin_modelled_tight_in_its_hole_slides_along_it_but_not_across() {
        // A pin r 2.1 from z = 1 to 3 in a 4 mm plate's hole r 2: they share a ring 0.1 deep in
        // place. Along its axis the pin's front pushes into the plate as far as its back comes
        // out, so it adds nothing; across, it does.
        let plate = solid([-5.0, -5.0, 0.0], [5.0, 5.0, 4.0]);
        let axis = Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let hole = crate::primitive::cylinder(&axis, 2.0, 6.0, "h").unwrap();
        let plate = Body::new(crate::boolean::difference(&plate, &hole).unwrap()).unwrap();
        let low = Frame::new(Vec3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let pin = Body::new(crate::primitive::cylinder(&low, 2.1, 2.0, "p").unwrap()).unwrap();
        assert_eq!(
            swept_contact(&pin, &plate, Vec3::Z, &Sweep::default()),
            None
        );
        assert_eq!(
            swept_contact(&pin, &plate, -Vec3::Z, &Sweep::default()),
            None
        );
        assert!(swept_contact(&pin, &plate, Vec3::X, &Sweep::default()).is_some_and(|t| t < 1e-6));
    }

    #[test]
    fn a_hair_of_interference_only_touches_but_a_fifth_of_a_millimetre_runs_in() {
        // A 2 mm cube rising past a block 1 mm above that overlaps its side by 0.03 mm: thinner than
        // twice 0.025, so only touching it then. Overlapping by 0.2, it runs in after 1.
        let a = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let how = Sweep {
            inside: 0.025,
            ..Sweep::default()
        };
        let hair = block([1.97, -1.0, 3.0], [4.0, 3.0, 5.0]);
        assert_eq!(swept_contact(&a, &hair, Vec3::Z, &how), None);
        // Any point certainly inside both counts by default.
        assert!(swept_contact(&a, &hair, Vec3::Z, &Sweep::default()).is_some());
        let fifth = block([1.8, -1.0, 3.0], [4.0, 3.0, 5.0]);
        let t = swept_contact(&a, &fifth, Vec3::Z, &how).unwrap();
        assert!((t - 1.0).abs() < 1e-9, "{t}");
    }

    #[test]
    fn a_body_moved_meets_what_its_new_place_meets_without_meshing_again() {
        // A 2 mm cube 3 mm short of a wall along x: slid 1 mm on, it meets the wall after 2;
        // turned a quarter round z about its corner (0, 0, 0) to span x from -2 to 0 and slid
        // 2 mm on, after 3.
        let cube = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let wall = block([5.0, -3.0, -1.0], [6.0, 3.0, 3.0]);
        let slid = cube.moved(&Transform::translation(Vec3::new(1.0, 0.0, 0.0)));
        assert_eq!(slid.points().len(), cube.points().len());
        let t = swept_contact(&slid, &wall, Vec3::X, &Sweep::default()).unwrap();
        assert!((t - 2.0).abs() < 1e-9, "{t}");
        let turned = cube.moved(
            &Transform::rotation(Vec3::ZERO, Vec3::Z, std::f64::consts::FRAC_PI_2)
                .then(&Transform::translation(Vec3::new(2.0, 0.0, 0.0))),
        );
        let t = swept_contact(&turned, &wall, Vec3::X, &Sweep::default()).unwrap();
        assert!((t - 3.0).abs() < 1e-9, "{t}");
    }

    #[test]
    fn one_body_against_many_meets_each_after_its_own_gap() {
        // A 2 mm cube along x: a wall 1 mm ahead, one 3 mm ahead above it, and one behind.
        let cube = block([0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
        let near = block([3.0, -1.0, -1.0], [4.0, 3.0, 1.0]);
        let far = block([5.0, -1.0, 1.5], [6.0, 3.0, 3.0]);
        let behind = block([-3.0, -1.0, -1.0], [-2.0, 3.0, 3.0]);
        let got = swept_contacts(
            &[&cube],
            &[&near, &far, &behind],
            Vec3::X,
            &Sweep::default(),
        );
        assert!((got[0].unwrap() - 1.0).abs() < 1e-9, "{got:?}");
        assert!((got[1].unwrap() - 3.0).abs() < 1e-9, "{got:?}");
        assert_eq!(got[2], None);
    }

    #[test]
    fn bodies_moved_together_keep_each_solid_apart() {
        // The pocketed plate and its flush insert as two moving bodies, not joined: up the middle
        // a ray leaves one where it enters the other, and they meet a 2 mm block 3 mm above.
        let plate = solid([-5.0, -5.0, 0.0], [5.0, 5.0, 4.0]);
        let mouth = Frame::new(Vec3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
        let pocket = crate::primitive::cylinder(&mouth, 2.0, 3.0, "h").unwrap();
        let plate = Body::new(crate::boolean::difference(&plate, &pocket).unwrap()).unwrap();
        let insert = Body::new(crate::primitive::cylinder(&mouth, 2.0, 2.0, "i").unwrap()).unwrap();
        let above = block([-1.0, -1.0, 7.0], [1.0, 1.0, 8.0]);
        let got = swept_contacts(&[&plate, &insert], &[&above], Vec3::Z, &Sweep::default());
        assert!((got[0].unwrap() - 3.0).abs() < 1e-9, "{got:?}");
    }
}
