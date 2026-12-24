//! Tessellation. Each edge is discretised once and both its faces use those points, so the mesh of
//! a valid solid is watertight by construction. Each face is a constrained Delaunay triangulation
//! of those points in its parameter plane, refined until every triangle is within the deflection
//! limits of the surface (`face`).

pub(crate) mod bvh;
mod cdt;
pub mod display;
mod face;
mod predicates;
mod solid;
#[cfg(test)]
mod tests;

pub(crate) use solid::from_indexed;
pub use solid::solid;

use crate::hash::{HashMap, HashSet};
use std::f64::consts::FRAC_PI_2;
use std::ops::Range;
use std::sync::Arc;

use cdt::BOX;
use predicates::orient;

use crate::{
    Error, Result,
    ctx::{Ctx, Stage},
    error::invalid,
    geom::{Curve, Surface},
    math::{Point3, Vec2, Vec3},
    threads,
    topo::{Brep, CoedgeId, EdgeId, FaceId, SolidId},
};

#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct MeshOptions {
    /// The largest distance from a triangle or segment to the exact geometry, in mm.
    pub linear: f64,
    /// The largest turn of the normal or tangent across one triangle or segment, in radians.
    pub angular: f64,
}

impl MeshOptions {
    /// The turn allowed across one triangle where only a distance is asked for, in radians.
    pub const ANGULAR: f64 = 0.5;

    pub const fn new(linear: f64, angular: f64) -> MeshOptions {
        MeshOptions { linear, angular }
    }

    /// A mesh within `linear` of the exact geometry, at the kernel's own limit on the turn.
    pub fn within(linear: f64) -> MeshOptions {
        MeshOptions {
            linear,
            angular: MeshOptions::ANGULAR,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Mesh {
    pub positions: Vec<Point3>,
    pub triangles: Vec<[u32; 3]>,
    /// Each face's triangles, as a range of `triangles`.
    pub faces: Vec<(FaceId, Range<usize>)>,
}

/// `opt` with its deflection between a ten-thousandth and a thousandth of `b`'s size: for a mesh
/// that seeds exact searches over `b` (rays, distances), whose triangles must stand near the faces
/// however small the part, and need not be finer than the search's own margin however large.
fn seeding(opt: &MeshOptions, b: &Brep) -> MeshOptions {
    let size = crate::measure::loose_bbox(b).diagonal();
    MeshOptions {
        linear: if size > 0.0 {
            opt.linear.clamp(1e-4 * size, 1e-3 * size)
        } else {
            opt.linear
        },
        angular: opt.angular,
    }
}

/// The deflections a seed mesh is tried at, finest first: the mesher gives up on a very fine
/// chord over a large part.
const SEEDS: [MeshOptions; 3] = [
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

/// An arena's mesh for seeding exact searches, and the deflections it was built to.
#[derive(Debug)]
pub(crate) struct SeedMesh {
    pub mesh: Mesh,
    /// Each triangle's corners' parameters on its face, by triangle ([`tessellate_placed`]).
    pub placed: Vec<[Vec2; 3]>,
    pub options: MeshOptions,
}

/// The mesh that seeds exact searches over `b`, built once for as long as `b` stays as it is.
pub(crate) fn seed_mesh(b: &Brep) -> Result<Arc<SeedMesh>> {
    let build = || {
        let mut err = None;
        for options in SEEDS.iter().map(|o| seeding(o, b)) {
            let threads = if plain(b) { 1 } else { usize::MAX };
            match tessellate_placed(&Ctx::NONE, threads, b, &options) {
                Ok((mesh, placed)) => {
                    return Ok(Arc::new(SeedMesh {
                        mesh,
                        placed,
                        options,
                    }));
                }
                Err(e) => err = Some(e),
            }
        }
        Err(err.expect("a mesh was tried"))
    };
    b.arena().seed.get_or_init(build).clone()
}

/// The parameters at which an edge's curve is sampled.
pub fn edge_params(curve: &Curve, t0: f64, t1: f64, opt: &MeshOptions) -> Vec<f64> {
    match curve {
        Curve::Line(_) => vec![t0, t1],
        Curve::Circle(c) => {
            let chord = if opt.linear < c.radius {
                2.0 * (1.0 - opt.linear / c.radius).acos()
            } else {
                f64::INFINITY
            };
            // A chord no longer than the deflection cannot stray by more, so the turn alone never
            // splits one: a hair-wide circle at a fine angle would put its samples within the
            // tolerance of each other.
            let step = chord
                .min(opt.angular.max((opt.linear / c.radius).min(FRAC_PI_2)))
                .max(1e-4);
            let n = ((t1 - t0) / step).ceil().max(1.0) as usize;
            (0..=n)
                .map(|i| t0 + (t1 - t0) * i as f64 / n as f64)
                .collect()
        }
        _ => {
            let mut cuts = vec![t0];
            // A knot that rounding puts beside an end would crowd samples onto the end's vertex.
            let margin = 1e-9 * (t1 - t0);
            cuts.extend(
                curve
                    .breakpoints(t0, t1)
                    .into_iter()
                    .filter(|&k| k > t0 + margin && k < t1 - margin),
            );
            cuts.push(t1);
            let mut out = vec![t0];
            for w in cuts.windows(2) {
                for k in 0..4 {
                    let a = w[0] + (w[1] - w[0]) * k as f64 / 4.0;
                    let b = w[0] + (w[1] - w[0]) * (k + 1) as f64 / 4.0;
                    subdivide(curve, a, b, opt, 0, &mut out);
                }
            }
            coarsen(curve, &out, opt)
        }
    }
}

/// The fewest of the `dense` parameters whose chords stay within the deflection limits, tested
/// at every dense parameter and the middles between them. A spline has a break at every knot, and
/// an intersection curve has many knots, so sampling each knot span alone is far too fine.
fn coarsen(curve: &Curve, dense: &[f64], opt: &MeshOptions) -> Vec<f64> {
    let n = dense.len();
    if n <= 2 {
        return dense.to_vec();
    }
    let pts: Vec<Point3> = dense.iter().map(|&t| curve.eval(t)).collect();
    let mids: Vec<Point3> = dense
        .windows(2)
        .map(|w| curve.eval(0.5 * (w[0] + w[1])))
        .collect();
    let tangents: Vec<Vec3> = dense.iter().map(|&t| curve.d1(t).1).collect();
    let fits = |i: usize, j: usize| {
        let (a, b) = (pts[i], pts[j]);
        // A chord no longer than the deflection cannot stray by more, so the turn alone never
        // splits one, as it never splits one in [`subdivide`]: where a traced curve comes to a
        // point its two surfaces are tangent at, its knots crowd and its direction is rounding,
        // and samples kept for the turn there lie within the tolerance of each other.
        if a.dist(b) > opt.linear && tangents[i].angle(tangents[j]) > opt.angular {
            return false;
        }
        (i..j).all(|k| {
            (k == i || segment_dist(pts[k], a, b) <= opt.linear)
                && segment_dist(mids[k], a, b) <= opt.linear
        })
    };
    let mut out = vec![dense[0]];
    let mut i = 0;
    while i < n - 1 {
        let mut j = i + 1;
        while j + 1 < n && fits(i, j + 1) {
            j += 1;
        }
        out.push(dense[j]);
        i = j;
    }
    out
}

/// A bound on how far `curve` strays from its chord from `t0` to `t1`: no point of it between
/// lies farther from the segment between its ends. A line's is nothing, a circle's its sagitta, an
/// ellipse's the sagitta of its major circle (the ellipse is that circle's affine image, which
/// stretches no distance by more than the major radius over the minor), and a spline's the farthest
/// of the control points of that stretch, which hold it in their convex hull (Piegl and Tiller,
/// The NURBS Book, 2nd ed., sections 2.2 and 5.2: the stretch's points by knot insertion, and the
/// hull for positive weights). An intersection curve is meshed as its fitted spline, and is that.
/// Where the stretch is half a turn or more of a conic, or wraps a periodic spline's seam, or a
/// weight is not positive, the bound is infinite.
fn sag_bound(curve: &Curve, t0: f64, t1: f64) -> f64 {
    let (a, b) = (curve.eval(t0), curve.eval(t1));
    let conic = |r: f64| {
        let half = 0.5 * (t1 - t0).abs();
        if half < 0.5 * std::f64::consts::PI {
            r * (1.0 - half.cos())
        } else {
            f64::INFINITY
        }
    };
    let hull = |degree: usize, knots: &[f64], pts: Vec<[f64; 4]>, period: Option<f64>| {
        if pts.iter().any(|h| h[3] <= 0.0) {
            return f64::INFINITY;
        }
        let (lo, hi) = (knots[degree], knots[knots.len() - 1 - degree]);
        let (mut s0, mut s1) = (t0.min(t1), t0.max(t1));
        if let Some(p) = period {
            let k = ((s0 - lo) / p).floor();
            (s0, s1) = (s0 - k * p, s1 - k * p);
        }
        if !(s0 >= lo && s1 <= hi && s0 < s1) {
            return f64::INFINITY;
        }
        let (_, stretch) = crate::geom::spline_piece(degree, knots, &pts, (s0, s1));
        stretch
            .iter()
            .map(|h| segment_dist(Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]), a, b))
            .fold(0.0, f64::max)
    };
    let polynomial = |s: &crate::geom::BSpline| {
        let pts = s
            .control_points()
            .iter()
            .map(|c| [c.x, c.y, c.z, 1.0])
            .collect();
        hull(s.degree(), s.knots(), pts, s.period())
    };
    match curve {
        Curve::Line(_) => 0.0,
        Curve::Circle(c) => conic(c.radius),
        Curve::Ellipse(e) => conic(e.major.max(e.minor)),
        Curve::BSpline(s) => polynomial(s),
        Curve::Intersection(i) => polynomial(&i.approx),
        Curve::Nurbs(n) => {
            let w = n.weights();
            let pts = n
                .control_points()
                .iter()
                .enumerate()
                .map(|(i, c)| {
                    let w = w.map_or(1.0, |w| w[i]);
                    [c.x * w, c.y * w, c.z * w, w]
                })
                .collect();
            hull(n.degree(), n.knots(), pts, n.period())
        }
    }
}

/// The point of surface `s` at `(u, v)`, as [`Surface::eval`] gives it. That takes the point of
/// [`Surface::d1`], which on a spline surface sums the derivatives too; the spline's own `eval`
/// sums the point alone, from the same basis values in the same order, so it gives the same
/// point to the last bit at about half the cost. The mesher asks for a point at every corner it
/// adds and every middle it weighs.
fn point(s: &Surface, u: f64, v: f64) -> Point3 {
    match s {
        Surface::Nurbs(n) => n.eval(u, v),
        _ => s.eval(u, v),
    }
}

fn segment_dist(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let s = if len2 > 0.0 {
        ((p - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p.dist(a + ab * s)
}

fn subdivide(c: &Curve, a: f64, b: f64, opt: &MeshOptions, depth: u32, out: &mut Vec<f64>) {
    let (pa, da) = c.d1(a);
    let (pb, db) = c.d1(b);
    let chord = pb - pa;
    let dev = [0.25, 0.5, 0.75]
        .iter()
        .map(|f| {
            let q = c.eval(a + (b - a) * f);
            let along = pa + chord * *f;
            q.dist(along)
        })
        .fold(0.0, f64::max);
    let turn = da.angle(db);
    let long = chord.norm() > opt.linear;
    if depth < 24 && (dev > opt.linear || (long && turn > opt.angular)) {
        let m = 0.5 * (a + b);
        subdivide(c, a, m, opt, depth + 1, out);
        subdivide(c, m, b, opt, depth + 1, out);
    } else {
        out.push(b);
    }
}

/// The most edges of a solid of flat faces and straight edges meshed on the calling thread alone.
const PLAIN_EDGES: usize = 128;

/// Whether `b` is flat faces and straight edges, and few of them: an edge is then its two ends,
/// a face the triangles of its outline, and all of it less work than starting a thread.
fn plain(b: &Brep) -> bool {
    b.edge_ids().count() <= PLAIN_EDGES
        && b.face_ids()
            .all(|f| matches!(b.face(f).surface, Surface::Plane(_)))
        && b.edge_ids()
            .all(|e| matches!(b.edge(e).curve, Some(Curve::Line(_))))
}

/// Tessellates every face of `b` within `opt`.
pub fn tessellate(b: &Brep, opt: &MeshOptions) -> Result<Mesh> {
    twins::tessellate(&Ctx::NONE, b, opt)
}

/// Tessellates only `faces` of `b` within `opt`, as a viewer zoomed in on a few faces of a large
/// body needs: each gets the triangles [`tessellate`] gives it, to the bit, on points numbered
/// anew. [`Mesh::faces`] lists them in the order of `faces`, and [`Mesh::positions`] holds only the
/// points they use, one for all the faces that meet there. No faces make an empty mesh; a face
/// listed twice, or one `b` does not have, is refused as invalid.
///
/// Two neighbours meshed in two calls take the same points along the edge between them, so their
/// meshes meet. The edges of the faces round `faces` are sampled for that too, and those of the
/// whole body where chords there cross and must be halved, since halving one can make the next face
/// cross. A crossing that starts further out and works its way in from face to face is not seen:
/// `faces` are then meshed within `opt` all the same, but [`tessellate`] would have halved more of
/// their chords, and so might a call for the faces next to them.
pub fn tessellate_faces(b: &Brep, faces: &[FaceId], opt: &MeshOptions) -> Result<Mesh> {
    twins::tessellate_faces(&Ctx::NONE, b, faces, opt)
}

/// The functions of [`crate::ctx::mesh`]: tessellation, with a [`Ctx`] first.
pub(crate) mod twins {
    use super::{Mesh, MeshOptions};
    use crate::{
        Result,
        ctx::Ctx,
        topo::{Brep, FaceId},
    };

    /// [`crate::mesh::tessellate`], under `ctx`. It reports
    /// [`Stage::Meshing`](crate::ctx::Stage::Meshing), counting faces; the edges are sampled
    /// before the first face is counted.
    pub fn tessellate(ctx: &Ctx, b: &Brep, opt: &MeshOptions) -> Result<Mesh> {
        ctx.finish(super::tessellate_in(ctx, b, opt))
    }

    /// [`crate::mesh::tessellate_faces`], under `ctx`. It reports
    /// [`Stage::Meshing`](crate::ctx::Stage::Meshing) as [`tessellate`] does, counting `faces`.
    pub fn tessellate_faces(
        ctx: &Ctx,
        b: &Brep,
        faces: &[FaceId],
        opt: &MeshOptions,
    ) -> Result<Mesh> {
        ctx.finish(super::tessellate_listed(ctx, b, faces, opt))
    }
}

/// [`tessellate`] under `ctx`, leaving it at [`Stage::Meshing`](crate::ctx::Stage::Meshing) for
/// another operation to go on.
pub(crate) fn tessellate_in(ctx: &Ctx, b: &Brep, opt: &MeshOptions) -> Result<Mesh> {
    let threads = if plain(b) { 1 } else { usize::MAX };
    tessellate_on(ctx, threads, b, opt)
}

/// [`tessellate`] under `ctx`, on at most `threads` threads: the mesh is the same on any number.
pub(crate) fn tessellate_on(
    ctx: &Ctx,
    threads: usize,
    b: &Brep,
    opt: &MeshOptions,
) -> Result<Mesh> {
    tessellate_placed(ctx, threads, b, opt).map(|(mesh, _)| mesh)
}

/// [`tessellate_on`], with each triangle's corners' parameters on its face, by triangle: the
/// points the face's mesh was made from, on one sheet of a periodic face's parameter plane, so
/// that nothing need find them on the surface again.
pub(crate) fn tessellate_placed(
    ctx: &Ctx,
    threads: usize,
    b: &Brep,
    opt: &MeshOptions,
) -> Result<(Mesh, Vec<[Vec2; 3]>)> {
    start(ctx, b.face_count(), opt)?;
    let ids: Vec<FaceId> = b.face_ids().collect();
    let edges: Vec<EdgeId> = b.edge_ids().collect();
    let mut mesh = Mesh::default();
    let (samples, _) = sample_edges(ctx, threads, b, opt, &ids, &edges, &mut mesh.positions)?;
    let mut meshes = mesh_faces(ctx, threads, b, opt, &samples, &mesh.positions, &ids)?;
    split_shared_chords(b, &ids, &mut meshes);
    let placed = append(b, &ids, &meshes, &mut mesh);
    Ok((mesh, placed))
}

/// [`tessellate_faces`] under `ctx`.
fn tessellate_listed(ctx: &Ctx, b: &Brep, listed: &[FaceId], opt: &MeshOptions) -> Result<Mesh> {
    start(ctx, listed.len(), opt)?;
    let mut own = vec![false; b.face_count()];
    for &f in listed {
        match own.get_mut(f.index()) {
            None => return invalid("a face to mesh that the body does not have"),
            Some(true) => return invalid("a mesh takes each face once"),
            Some(o) => *o = true,
        }
    }
    let mut mesh = Mesh::default();
    if listed.is_empty() {
        return Ok(mesh);
    }
    let threads = if plain(b) { 1 } else { usize::MAX };
    let mut near = faces_round(b, listed);
    let mut edges: Vec<EdgeId> = near.iter().flat_map(|&f| edges_of(b, f)).collect();
    edges.sort_unstable();
    edges.dedup();
    let (mut samples, halved) =
        sample_edges(ctx, threads, b, opt, &near, &edges, &mut mesh.positions)?;
    if halved && near.len() < b.face_count() {
        near = b.face_ids().collect();
        let edges: Vec<EdgeId> = b.edge_ids().collect();
        mesh.positions.clear();
        (samples, _) = sample_edges(ctx, threads, b, opt, &near, &edges, &mut mesh.positions)?;
    }
    let mut meshes = mesh_faces(ctx, threads, b, opt, &samples, &mesh.positions, listed)?;
    // The faces round them that may draw a side of theirs too are meshed only to split it. One that
    // cannot be meshed is no error of theirs.
    near.retain(|f| !own[f.index()]);
    let near = sharing_sides(b, &meshes, &samples, near);
    let others = threads::map(threads, near.len(), |i| {
        ctx.poll()?;
        face::mesh_face(b, near[i], opt, &samples, &mesh.positions)
    });
    ctx.poll()?;
    let mut ids = listed.to_vec();
    for (f, other) in near.into_iter().zip(others) {
        if let Ok(fm) = other {
            ids.push(f);
            meshes.push(fm);
        }
    }
    split_shared_chords(b, &ids, &mut meshes);
    append(b, listed, &meshes, &mut mesh);
    drop_unused(&mut mesh);
    Ok(mesh)
}

/// Enters [`Stage::Meshing`] with `count` faces to mesh, and refuses deflections that mesh none.
fn start(ctx: &Ctx, count: usize, opt: &MeshOptions) -> Result<()> {
    ctx.enter(Stage::Meshing, Some(count));
    ctx.poll()?;
    let positive = |x: f64| x > 0.0 && x.is_finite();
    if !positive(opt.linear) || !positive(opt.angular) {
        return Err(Error::InvalidInput(format!(
            "mesh deflections must be positive and finite: linear {}, angular {}",
            opt.linear, opt.angular
        )));
    }
    Ok(())
}

/// The edges of `f`, once for each use.
fn edges_of(b: &Brep, f: FaceId) -> impl Iterator<Item = EdgeId> + '_ {
    let loops = b.face(f).loops.iter();
    loops.flat_map(|&lp| b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge))
}

/// `listed` and every face that meets it at a vertex, in the arena's order: those that share an edge
/// with it, and those that may draw a segment between two of its points ([`split_shared_chords`]).
fn faces_round(b: &Brep, listed: &[FaceId]) -> Vec<FaceId> {
    let ends =
        |f: FaceId| edges_of(b, f).flat_map(|e| [b.edge(e).start.index(), b.edge(e).end.index()]);
    let mut met = vec![false; b.vertex_ids().count()];
    for v in listed.iter().flat_map(|&f| ends(f)) {
        met[v] = true;
    }
    b.face_ids().filter(|&f| ends(f).any(|v| met[v])).collect()
}

/// Drops the points of `mesh` that no triangle uses, the rest keeping their order.
fn drop_unused(mesh: &mut Mesh) {
    let mut at = vec![u32::MAX; mesh.positions.len()];
    for &i in mesh.triangles.iter().flatten() {
        at[i as usize] = 0;
    }
    let mut kept = 0;
    let mut k = 0;
    mesh.positions.retain(|_| {
        let used = at[k] == 0;
        if used {
            at[k] = kept;
            kept += 1;
        }
        k += 1;
        used
    });
    for i in mesh.triangles.iter_mut().flatten() {
        *i = at[*i as usize];
    }
}

/// An edge's samples, as (parameter, point), by the edge's index: none for an edge not sampled.
type Samples = Vec<Vec<(f64, u32)>>;

/// Samples `edges`, all the edges of `near` among them, adding the vertices and the samples between
/// them to `positions`; and whether chords that crossed on a face of `near` were halved.
fn sample_edges(
    ctx: &Ctx,
    threads: usize,
    b: &Brep,
    opt: &MeshOptions,
    near: &[FaceId],
    edges: &[EdgeId],
    positions: &mut Vec<Point3>,
) -> Result<(Samples, bool)> {
    let vgid: Vec<u32> = b
        .vertex_ids()
        .map(|v| {
            positions.push(b.vertex(v).point);
            (positions.len() - 1) as u32
        })
        .collect();
    let params = threads::map(threads, edges.len(), |i| {
        let edge = b.edge(edges[i]);
        let (t0, t1) = edge.range;
        match &edge.curve {
            Some(c) => fit_faces(
                b,
                c,
                edge_params(c, t0, t1, opt),
                b.edge_uses(edges[i]),
                opt,
            ),
            None => {
                let n = ((t1 - t0) / opt.angular).ceil().max(1.0) as usize;
                (0..=n)
                    .map(|k| t0 + (t1 - t0) * k as f64 / n as f64)
                    .collect()
            }
        }
    });
    let mut params = params;
    ctx.poll()?;
    // Two edges between one pair of vertices, each drawn as one chord, would draw one segment
    // that all four of their faces use.
    let mut by_ends: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for (i, &e) in edges.iter().enumerate() {
        let edge = b.edge(e);
        if edge.curve.is_some() && params[i].len() == 2 && edge.start != edge.end {
            let (a, c) = (edge.start.index(), edge.end.index());
            by_ends.entry((a.min(c), a.max(c))).or_default().push(i);
        }
    }
    for group in by_ends.values().filter(|g| g.len() > 1) {
        for &i in group {
            let ts = &mut params[i];
            ts.insert(1, 0.5 * (ts[0] + ts[1]));
        }
    }
    let mut samples: Samples = vec![Vec::new(); b.edge_ids().count()];
    for (&e, ts) in edges.iter().zip(params) {
        let edge = b.edge(e);
        let last = ts.len() - 1;
        let s = ts
            .iter()
            .enumerate()
            .map(|(k, &t)| {
                let gid = match &edge.curve {
                    _ if k == 0 => vgid[edge.start.index()],
                    _ if k == last => vgid[edge.end.index()],
                    Some(c) => {
                        positions.push(c.eval(t));
                        (positions.len() - 1) as u32
                    }
                    None => vgid[edge.start.index()],
                };
                (t, gid)
            })
            .collect();
        samples[e.index()] = s;
    }
    held_points_on_edges(b, near, &mut samples);
    let halved = uncross(threads, b, near, &mut samples, positions);
    drop_unresolved(b, edges, &mut samples);
    ctx.poll()?;
    Ok((samples, halved))
}

/// Makes each point a face holds (a vertex loop, where something touches the face) that lies on
/// one of the face's own edges a sample of that edge, at the point's parameter along it. On a
/// periodic face such a point can lie on the seam, and the seam's chord would then run through a
/// boundary point of the face, on both sides of the seam. Sampled there, the chords end at it on
/// both sides, and on the next face along any other edge, so the mesh stays watertight. A point
/// within the tolerance of a sample already there, a vertex among them, is that sample: the loop
/// takes its mesh point. The face then meshes the point once, as a sample of its boundary.
fn held_points_on_edges(b: &Brep, faces: &[FaceId], samples: &mut [Vec<(f64, u32)>]) {
    for &f in faces {
        let face = b.face(f);
        for &lp in face.loops.iter().filter(|&&lp| b.is_vertex_loop(lp)) {
            let held = b.coedge(b.lp(lp).coedges[0]).edge;
            let v = b.edge(held).start;
            // The point's mesh point, as an earlier face holding it may have made it a sample.
            let (p, mut g) = (b.vertex(v).point, samples[held.index()][0].1);
            for &other in face.loops.iter().filter(|&&o| !b.is_vertex_loop(o)) {
                for &co in &b.lp(other).coedges {
                    let e = b.coedge(co).edge;
                    let edge = b.edge(e);
                    let Some(curve) = &edge.curve else { continue };
                    let near = b.edge_tolerance(e).max(b.vertex_tolerance(v));
                    let (t0, t1) = edge.range;
                    let t = curve.project(p, t0.min(t1), t0.max(t1));
                    if curve.eval(t).dist(p) > near {
                        continue;
                    }
                    let s = &mut samples[e.index()];
                    if s.iter().any(|x| x.1 == g) {
                        continue;
                    }
                    let ascending = s[0].0 <= s[s.len() - 1].0;
                    let k = s.partition_point(|x| (x.0 < t) == ascending);
                    let close = |i: &usize| curve.eval(s[*i].0).dist(p) <= near;
                    match [k.wrapping_sub(1), k]
                        .into_iter()
                        .filter(|&i| i < s.len())
                        .find(close)
                    {
                        Some(i) => g = s[i].1,
                        None if 0 < k && k < s.len() => s.insert(k, (t, g)),
                        None => {}
                    }
                }
            }
            for x in &mut samples[held.index()] {
                x.1 = g;
            }
        }
    }
}

/// Splits boundary segments that cross another of the same face's segments in its parameter
/// plane. Two edges that leave nearly one point at a small angle, or run beside each other closer
/// than their chords' sag, can have chords that cross where the curves do not; halving the curved
/// one's chords there separates them. A chord whose curve is bound to keep within the tolerance of
/// it ([`sag_bound`]) is the curve as far as the kernel can tell, and is not halved: so edges whose images overlap, which
/// halving never parts, stop being halved once their chords lie on them, after a few rounds and
/// none at all for a straight edge, and the work is bounded by the boundary's own sag. Segments
/// that still cross after the rounds are left for the face to refuse. Returns
/// whether any was halved.
fn uncross(
    threads: usize,
    b: &Brep,
    faces: &[FaceId],
    samples: &mut [Vec<(f64, u32)>],
    positions: &mut Vec<Point3>,
) -> bool {
    let edges: Vec<EdgeId> = b.edge_ids().collect();
    let count = |samples: &[Vec<(f64, u32)>]| samples.iter().map(Vec::len).sum::<usize>();
    for round in 0..32 {
        let before = count(samples);
        let found = threads::map(threads, faces.len(), |i| {
            crossing_segments(b, faces[i], samples)
        });
        let split: HashSet<(usize, usize)> = found.into_iter().flatten().collect();
        if split.is_empty() {
            return round > 0;
        }
        let mut by_edge: HashMap<usize, Vec<usize>> = HashMap::default();
        for (e, k) in split {
            by_edge.entry(e).or_default().push(k);
        }
        for (e, ks) in by_edge {
            let Some(curve) = &b.edge(edges[e]).curve else {
                continue;
            };
            // A chord whose curve keeps within the edge's tolerance (an imported edge's own, else
            // the linear one) of it cannot be told apart from the curve by halving it: its image
            // in the face is known no better, and below the linear tolerance a curve's
            // parameter-plane points are rounding, whose wobble halving would chase down to
            // coincident samples. A smooth curve's bound on its sag quarters with each halving, so
            // a chord is halved only as often as that takes to come within the tolerance.
            let within = b.edge_tolerance(edges[e]).max(crate::tol::LINEAR);
            let resolved = |a: f64, z: f64| {
                curve.eval(a).dist(curve.eval(z)) > within && sag_bound(curve, a, z) > within
            };
            let old = std::mem::take(&mut samples[e]);
            let mut new = Vec::with_capacity(old.len() + ks.len());
            for k in 0..old.len() {
                new.push(old[k]);
                if ks.contains(&k) && k + 1 < old.len() && resolved(old[k].0, old[k + 1].0) {
                    let t = 0.5 * (old[k].0 + old[k + 1].0);
                    positions.push(curve.eval(t));
                    new.push((t, (positions.len() - 1) as u32));
                }
            }
            samples[e] = new;
        }
        // Every crossing left is between chords that lie on their curves: the next round would
        // find the same.
        if count(samples) == before {
            return round > 0;
        }
    }
    true
}

/// Drops the samples of an imported edge with a local tolerance that one of its faces sees at the
/// same parameters as a neighbour: the edge misses that face by up to its tolerance, and where it
/// runs past a pole, a stretch of it projects to one point. Both faces drop the sample, so they
/// still share every chord.
fn drop_unresolved(b: &Brep, edges: &[EdgeId], samples: &mut [Vec<(f64, u32)>]) {
    for &e in edges {
        let i = e.index();
        if b.edge_tolerance(e) <= crate::tol::LINEAR || samples[i].len() < 3 {
            continue;
        }
        let ts: Vec<f64> = samples[i].iter().map(|x| x.0).collect();
        let images: Vec<Vec<Vec2>> = b
            .coedge_ids()
            .filter(|&c| b.coedge(c).edge == e)
            .map(|c| {
                let reversed = b.coedge(c).reversed;
                let order: Vec<f64> = if reversed {
                    ts.iter().rev().copied().collect()
                } else {
                    ts.clone()
                };
                let mut uvs = b.coedge_uvs(c, &order);
                if reversed {
                    uvs.reverse();
                }
                uvs
            })
            .collect();
        let last = ts.len() - 1;
        let same = |a: usize, z: usize| {
            images.iter().any(|uvs| {
                let near = 1e-12 * (1.0 + uvs[a].x.abs() + uvs[a].y.abs());
                (uvs[a] - uvs[z]).norm() <= near
            })
        };
        let mut kept = vec![0];
        for k in 1..last {
            if !same(*kept.last().unwrap_or(&0), k) && !same(k, last) {
                kept.push(k);
            }
        }
        kept.push(last);
        if kept.len() < ts.len() {
            samples[i] = kept.into_iter().map(|k| samples[i][k]).collect();
        }
    }
}

/// Where one coedge of a loop begins among a loop's points, and the parameters it ends at.
pub(super) type Run = (usize, Vec2);

/// Lays a face's boundary out as one figure in the parameter plane of a periodic surface. Each
/// coedge's parameters are seeded on their own, and may lie a whole period from the coedge before
/// it: a cylinder's seam at −π under a rim that runs from π to 3π. Where every loop closes once
/// its coedges are laid end to end, they are laid so, and each other loop is moved by whole
/// periods into the largest. A loop that winds round the surface does not close, and a face with
/// one is left as it is seeded. A loop already inside the largest stays where it is. `runs` gives
/// each loop's coedges in order.
pub(super) fn one_sheet<T>(
    periods: (Option<f64>, Option<f64>),
    loops: &mut [Vec<(Vec2, T)>],
    runs: &[Vec<Run>],
) {
    if periods.0.is_none() && periods.1.is_none() {
        return;
    }
    let whole = |d: f64, p: Option<f64>| p.map_or(0.0, |p| (d / p).round() * p);
    let turns = |d: Vec2| Vec2::new(whole(d.x, periods.0), whole(d.y, periods.1));
    let mut shifts: Vec<Vec<Vec2>> = Vec::with_capacity(loops.len());
    for (pts, run) in loops.iter().zip(runs) {
        let mut shift = Vec2::ZERO;
        let mut each = Vec::with_capacity(run.len());
        let mut end: Option<Vec2> = None;
        for &(at, last) in run {
            let Some(&(first, _)) = pts.get(at) else {
                return;
            };
            if let Some(e) = end {
                shift = turns(e - first);
            }
            each.push(shift);
            end = Some(last + shift);
        }
        // Back at its start, to well within a period: else the loop winds round the surface.
        let (Some(e), Some(&(first, _))) = (end, pts.first()) else {
            return;
        };
        if turns(e - first) != Vec2::ZERO {
            return;
        }
        shifts.push(each);
    }
    for ((pts, run), each) in loops.iter_mut().zip(runs).zip(&shifts) {
        for (k, &(at, _)) in run.iter().enumerate() {
            let to = run.get(k + 1).map_or(pts.len(), |next| next.0);
            for p in &mut pts[at..to] {
                p.0 = p.0 + each[k];
            }
        }
    }
    let area = |pts: &[(Vec2, T)]| -> f64 {
        let n = pts.len();
        (0..n)
            .map(|i| {
                let (a, b) = (pts[i].0, pts[(i + 1) % n].0);
                a.x * b.y - b.x * a.y
            })
            .sum::<f64>()
            .abs()
    };
    let Some(outer) = (0..loops.len()).max_by(|&i, &j| area(&loops[i]).total_cmp(&area(&loops[j])))
    else {
        return;
    };
    let ring: Vec<Vec2> = loops[outer].iter().map(|p| p.0).collect();
    let inside = |q: Vec2| -> bool {
        let n = ring.len();
        let mut odd = false;
        for i in 0..n {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            if (a.y > q.y) != (b.y > q.y) && q.x < a.x + (q.y - a.y) / (b.y - a.y) * (b.x - a.x) {
                odd = !odd;
            }
        }
        odd
    };
    for (i, pts) in loops.iter_mut().enumerate() {
        if i == outer || pts.is_empty() {
            continue;
        }
        // A point of the loop's own, not on the outer loop's boundary: the middle of its points.
        let n = pts.len() as f64;
        let mid = pts.iter().fold(Vec2::ZERO, |s, p| s + p.0) * (1.0 / n);
        let steps = |p: Option<f64>| -> Vec<f64> {
            match p {
                Some(p) => (-3..=3).map(|k| f64::from(k) * p).collect(),
                None => vec![0.0],
            }
        };
        let mut best = None;
        for du in steps(periods.0) {
            for dv in steps(periods.1) {
                let d = Vec2::new(du, dv);
                if inside(mid + d) && best.is_none_or(|b: Vec2| d.norm() < b.norm()) {
                    best = Some(d);
                }
            }
        }
        if let Some(d) = best.filter(|d| *d != Vec2::ZERO) {
            for p in pts.iter_mut() {
                p.0 = p.0 + d;
            }
        }
    }
}

/// Moves each parameter-plane image of a mesh point onto an earlier image of the same point when
/// rounding alone parts them, so the face is meshed through one point there and not two a hair
/// apart. Images a period or a pole's span apart are far more than this apart.
pub(super) fn snap_repeats(pts: &mut [(Vec2, u32)]) {
    let (mut lo, mut hi) = (
        Vec2::new(f64::INFINITY, f64::INFINITY),
        Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for (uv, _) in pts.iter() {
        lo = Vec2::new(lo.x.min(uv.x), lo.y.min(uv.y));
        hi = Vec2::new(hi.x.max(uv.x), hi.y.max(uv.y));
    }
    let near = 1e-9 * (hi - lo).norm();
    let mut seen: HashMap<u32, Vec<Vec2>> = HashMap::default();
    for (uv, g) in pts.iter_mut() {
        let images = seen.entry(*g).or_default();
        match images.iter().find(|q| (**q - *uv).norm() <= near) {
            Some(&q) => *uv = q,
            None => images.push(*uv),
        }
    }
}

/// The (edge, segment) pairs of a face's boundary segments that cross or touch another of its
/// segments other than at a shared end, every segment of a loop too short to bound an area, and
/// every curved segment with another loop point between it and its curve, which a coarse
/// deflection leaves on the wrong side of the chord.
fn crossing_segments(b: &Brep, f: FaceId, samples: &[Vec<(f64, u32)>]) -> Vec<(usize, usize)> {
    // Each loop's points as the face mesher takes them: every coedge's samples but its last.
    let mut segs: Vec<(Vec2, Vec2, usize, usize)> = Vec::new();
    let mut neighbours: Vec<(usize, usize)> = Vec::new();
    let mut out = Vec::new();
    let mut loops: Vec<Vec<(Vec2, usize, usize)>> = Vec::new();
    let mut points: Vec<(Vec2, u32)> = Vec::new();
    let mut mids: Vec<Option<Vec2>> = Vec::new();
    let mut sheet: Vec<Vec<(Vec2, usize)>> = Vec::new();
    let mut runs: Vec<Vec<Run>> = Vec::new();
    for &lp in &b.face(f).loops {
        let mut pts: Vec<(Vec2, usize, usize)> = Vec::new();
        let mut run: Vec<Run> = Vec::new();
        for &co in &b.lp(lp).coedges {
            let c = b.coedge(co);
            let e = c.edge.index();
            let n = samples[e].len();
            let mut ts: Vec<f64> = samples[e].iter().map(|x| x.0).collect();
            if c.reversed {
                ts.reverse();
            }
            let uvs = b.coedge_uvs(co, &ts);
            run.push((pts.len(), uvs[n - 1]));
            let curved = matches!(&b.edge(c.edge).curve, Some(cv) if !matches!(cv, Curve::Line(_)));
            // Interleaved with the samples, so a periodic parameter continues as it does there.
            let halves: Vec<Option<Vec2>> = if curved {
                let mut both = Vec::with_capacity(2 * n);
                for w in ts.windows(2) {
                    both.push(w[0]);
                    both.push(0.5 * (w[0] + w[1]));
                }
                both.push(ts[n - 1]);
                let uv2 = b.coedge_uvs(co, &both);
                (0..n - 1).map(|k| Some(uv2[2 * k + 1])).collect()
            } else {
                vec![None; n - 1]
            };
            for (k, &uv) in uvs.iter().enumerate().take(n - 1) {
                let (seg, at) = if c.reversed {
                    (n - 2 - k, n - 1 - k)
                } else {
                    (k, k)
                };
                pts.push((uv, e, seg));
                points.push((uv, samples[e][at].1));
                mids.push(halves[k]);
            }
        }
        sheet.push(
            (0..pts.len())
                .map(|k| (pts[k].0, points.len() - pts.len() + k))
                .collect(),
        );
        runs.push(run);
        loops.push(pts);
    }
    let surface = &b.face(f).surface;
    one_sheet((surface.u_period(), surface.v_period()), &mut sheet, &runs);
    for &(uv, k) in sheet.iter().flatten() {
        if let Some(mid) = &mut mids[k] {
            *mid = *mid + (uv - points[k].0);
        }
        points[k].0 = uv;
    }
    snap_repeats(&mut points);
    let mut snapped = points.into_iter().map(|p| p.0);
    for mut pts in loops {
        for p in &mut pts {
            p.0 = snapped.next().expect("one snapped point per loop point");
        }
        let first = segs.len();
        let m = pts.len();
        if m < 3 {
            out.extend(pts.iter().map(|&(_, e, k)| (e, k)));
        }
        for i in 0..m {
            let (a, e, k) = pts[i];
            segs.push((a, pts[(i + 1) % m].0, e, k));
            neighbours.push((first + (i + m - 1) % m, first + (i + 1) % m));
        }
    }
    let lo = |s: &(Vec2, Vec2, usize, usize)| s.0.x.min(s.1.x);
    let mut order: Vec<usize> = (0..segs.len()).collect();
    order.sort_by(|&i, &j| lo(&segs[i]).total_cmp(&lo(&segs[j])));
    for (oi, &i) in order.iter().enumerate() {
        let (a, c, ..) = segs[i];
        if a == c {
            continue;
        }
        let hi = a.x.max(c.x);
        for &j in &order[oi + 1..] {
            let (p, q, ..) = segs[j];
            if lo(&segs[j]) > hi {
                break;
            }
            if p == q || neighbours[i].0 == j || neighbours[i].1 == j {
                continue;
            }
            if a.y.max(c.y) < p.y.min(q.y) || p.y.max(q.y) < a.y.min(c.y) {
                continue;
            }
            if [p, q].contains(&a) || [p, q].contains(&c) {
                continue;
            }
            let (o1, o2) = (orient(a, c, p), orient(a, c, q));
            let (o3, o4) = (orient(p, q, a), orient(p, q, c));
            if o1 * o2 <= 0.0 && o3 * o4 <= 0.0 {
                out.push((segs[i].2, segs[i].3));
                out.push((segs[j].2, segs[j].3));
            }
        }
    }
    let mut by_x: Vec<Vec2> = segs.iter().map(|s| s.0).collect();
    by_x.sort_by(|p, q| p.x.total_cmp(&q.x));
    for (i, &(a, c, e, k)) in segs.iter().enumerate() {
        let Some(m) = mids[i] else { continue };
        let turn = orient(a, c, m);
        if turn == 0.0 {
            continue;
        }
        let (x0, x1) = (a.x.min(c.x).min(m.x), a.x.max(c.x).max(m.x));
        let from = by_x.partition_point(|p| p.x < x0);
        let inside = by_x[from..]
            .iter()
            .take_while(|p| p.x <= x1)
            .filter(|&&p| p != a && p != c)
            .any(|&p| {
                // On the chord counts: a loop whose points all lie on one line bounds nothing.
                orient(a, c, p) * turn >= 0.0
                    && orient(c, m, p) * turn > 0.0
                    && orient(m, a, p) * turn > 0.0
            });
        if inside {
            out.push((e, k));
        }
    }
    out
}

/// Adds samples to an edge until, on each face that uses it, the surface over the parameter-plane
/// chord between neighbouring samples stays within the linear deflection of the curve. A face's
/// triangles along its boundary follow those chords, and the face cannot split them, since the
/// next face shares them.
fn fit_faces(
    b: &Brep,
    c: &Curve,
    mut ts: Vec<f64>,
    uses: &[CoedgeId],
    opt: &MeshOptions,
) -> Vec<f64> {
    for _ in 0..24 {
        let mut split = vec![false; ts.len().saturating_sub(1)];
        for &co in uses {
            let reversed = b.coedge(co).reversed;
            let mut order = ts.clone();
            if reversed {
                order.reverse();
            }
            let uvs = b.coedge_uvs(co, &order);
            let surface = &b.face(b.coedge_face(co)).surface;
            let n = ts.len() - 1;
            for k in 0..n {
                let mid = (uvs[k] + uvs[k + 1]) * 0.5;
                let (ta, tb) = (order[k], order[k + 1]);
                let on_curve = c.eval(0.5 * (ta + tb));
                // A step shorter than the deflection cannot stray by more than it; one that
                // still seems to stray is a parameter-plane jump that splitting cannot mend.
                let short = c.eval(ta).dist(c.eval(tb)) <= opt.linear;
                // A straight edge along a twisted surface's ruling meets the surface everywhere,
                // but the triangles on it can only follow the surface's turn if it is sampled.
                // The middle counts too: a loft side's normal can turn away and back between
                // two corners that face the same way.
                // Each end's normal a hair in from the end, along the edge: at a pole, which has
                // no one normal, it is the one along the edge's own way in.
                let inward = |uv: Vec2| {
                    let at = uv + (mid - uv) * 1e-6;
                    surface.normal(at.x, at.y)
                };
                let (na, nm) = (inward(uvs[k]), surface.normal(mid.x, mid.y));
                let nb = inward(uvs[k + 1]);
                let turn = na.angle(nb).max(na.angle(nm)).max(nm.angle(nb));
                if !short
                    && (point(surface, mid.x, mid.y).dist(on_curve) > opt.linear
                        || turn > opt.angular
                        || tips_over(surface, mid, c, ta, tb, opt))
                {
                    split[if reversed { n - 1 - k } else { k }] = true;
                }
            }
        }
        if !split.contains(&true) {
            break;
        }
        let mut next = Vec::with_capacity(2 * ts.len());
        for k in 0..ts.len() - 1 {
            next.push(ts[k]);
            if split[k] {
                next.push(0.5 * (ts[k] + ts[k + 1]));
            }
        }
        next.push(ts[ts.len() - 1]);
        ts = next;
    }
    ts
}

/// Whether the triangles a face hangs on the chord of `c` from `ta` to `tb`, whose middle is at
/// `mid` on `surface`, would lie over: whether the curve sags from its chord by more than they are
/// high. The face's triangles beside the edge are about the step the deflection limits allow
/// straight across it, by the surface's curvature that way, and none of their corners is sharper
/// than the mesher's least angle allows; a chord that sags more than that leaves the triangle's far
/// corner on the wrong side of it, as along the ridge a heavily twisted sweep's profile draws round
/// its rim, far narrower than the edge's own steps.
fn tips_over(surface: &Surface, mid: Vec2, c: &Curve, ta: f64, tb: f64, opt: &MeshOptions) -> bool {
    let (a, b) = (c.eval(ta), c.eval(tb));
    let sag = c.eval(0.5 * (ta + tb)).dist(a.lerp(b, 0.5));
    if sag <= 0.0 {
        return false;
    }
    let (_, su, sv) = surface.d1(mid.x, mid.y);
    let normal = su.cross(sv);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = e * g - f * f;
    let Some(across) = normal.cross(b - a).unit() else {
        return false;
    };
    if !(det > 0.0 && det.is_finite()) {
        return false;
    }
    // The parameter step that runs `across` in space.
    let (p, q) = (across.dot(su), across.dot(sv));
    let d = Vec2::new(g * p - f * q, e * q - f * p) / det;
    let (suu, suv, svv) = surface.d2(mid.x, mid.y);
    let bend = suu * (d.x * d.x) + suv * (2.0 * d.x * d.y) + svv * (d.y * d.y);
    let Some(n) = normal.unit() else {
        return false;
    };
    let len2 = (su * d.x + sv * d.y).dot(su * d.x + sv * d.y);
    if len2.is_nan() || len2 <= 0.0 {
        return false;
    }
    let k = (bend.dot(n) / len2).abs();
    let step = face::allowed(k, f64::INFINITY, opt);
    sag > face::MIN_ANGLE_SINE * step
}

/// Meshes each of `ids`, on as many threads as the machine offers and at most `threads`. Each face
/// polls `ctx` before it starts and counts as done when it is meshed.
fn mesh_faces(
    ctx: &Ctx,
    threads: usize,
    b: &Brep,
    opt: &MeshOptions,
    samples: &[Vec<(f64, u32)>],
    positions: &[Point3],
    ids: &[FaceId],
) -> Result<Vec<face::FaceMesh>> {
    // Unwatched, the loop is the one it was before contexts: polls in it, even ones that can never
    // fire, lead the compiler to build the meshing about 0.3% slower in counted instructions.
    let results = if ctx.is_watched() {
        threads::map(threads, ids.len(), |i| {
            ctx.poll()?;
            let meshed = face::mesh_face(b, ids[i], opt, samples, positions);
            ctx.advance();
            meshed
        })
    } else {
        threads::map(threads, ids.len(), |i| {
            face::mesh_face(b, ids[i], opt, samples, positions)
        })
    };
    // A face that failed before a cancel landed elsewhere is not the answer: the run was canceled.
    ctx.poll()?;
    let mut meshes = Vec::with_capacity(ids.len());
    for (r, &f) in results.into_iter().zip(ids) {
        let named = |m: String| {
            let names: Vec<String> = b.face(f).names.iter().map(ToString::to_string).collect();
            format!("{m} (face {} {})", f.index(), names.join(";"))
        };
        meshes.push(r.map_err(|e| match e {
            Error::Numerical(m) => Error::Numerical(named(m)),
            Error::Unsupported(m) => Error::Unsupported(named(m)),
            other => other,
        })?);
    }
    Ok(meshes)
}

/// Appends the meshes of `ids` to `mesh`. Each triangle's corners' parameters on its face, by
/// triangle.
fn append(b: &Brep, ids: &[FaceId], meshes: &[face::FaceMesh], mesh: &mut Mesh) -> Vec<[Vec2; 3]> {
    let mut placed = Vec::new();
    for (fm, &f) in meshes.iter().zip(ids) {
        let start = mesh.triangles.len();
        let local: Vec<u32> = fm
            .gid
            .iter()
            .zip(&fm.pos)
            .enumerate()
            .map(|(i, (g, p))| match g {
                Some(g) => *g,
                None if i < BOX as usize => u32::MAX,
                None => {
                    mesh.positions.push(*p);
                    (mesh.positions.len() - 1) as u32
                }
            })
            .collect();
        let reversed = b.face(f).reversed;
        let tris: Vec<([u32; 3], [Vec2; 3])> = fm
            .triangles()
            .map(|(_, t)| (t.map(|i| local[i as usize]), t.map(|i| fm.uv[i as usize])))
            .filter(|(g, _)| g[0] != g[1] && g[1] != g[2] && g[0] != g[2])
            .collect();
        for (g, uv) in unfold(tris) {
            let (g, uv) = if reversed {
                ([g[0], g[2], g[1]], [uv[0], uv[2], uv[1]])
            } else {
                (g, uv)
            };
            mesh.triangles.push(g);
            placed.push(uv);
        }
        mesh.faces.push((f, start..mesh.triangles.len()));
    }
    placed
}

/// Those of `near` with both ends of a side inside one of `meshes` on their boundary, which may
/// draw that side too, for [`split_shared_chords`].
fn sharing_sides(
    b: &Brep,
    meshes: &[face::FaceMesh],
    samples: &[Vec<(f64, u32)>],
    mut near: Vec<FaceId>,
) -> Vec<FaceId> {
    let mut sides: HashMap<u32, Vec<u32>> = HashMap::default();
    for fm in meshes {
        for (t, tri) in fm.triangles() {
            for k in 0..3 {
                let (a, c) = (tri[k] as usize, tri[(k + 1) % 3] as usize);
                if let (false, Some(a), Some(c)) =
                    (fm.cdt.fixed[t as usize][k], fm.gid[a], fm.gid[c])
                {
                    sides.entry(a).or_default().push(c);
                }
            }
        }
    }
    near.retain(|&f| {
        let on: HashSet<u32> = edges_of(b, f)
            .flat_map(|e| samples[e.index()].iter().map(|x| x.1))
            .filter(|g| sides.contains_key(g))
            .collect();
        on.iter()
            .any(|g| sides[g].iter().any(|c| c != g && on.contains(c)))
    });
    near
}

/// `tris` less every pair of triangles on the same three points facing opposite ways. Beside a pole,
/// whose copies along the parameter plane are one point, a point can be joined to the pole on both
/// sides of one chord: the two triangles cover nothing, and each of their edges would be used twice
/// too often.
fn unfold<T>(tris: Vec<([u32; 3], T)>) -> Vec<([u32; 3], T)> {
    // Each triangle turned to start at its least point: a folded pair then reads a, b, c and a, c, b.
    let turned = |g: [u32; 3]| {
        let k = (0..3).min_by_key(|&k| g[k]).unwrap_or(0);
        [g[k], g[(k + 1) % 3], g[(k + 2) % 3]]
    };
    let mut open: HashMap<[u32; 3], Vec<usize>> = HashMap::default();
    let mut folded = vec![false; tris.len()];
    for (i, &(g, _)) in tris.iter().enumerate() {
        let [a, b, c] = turned(g);
        if let Some(j) = open.get_mut(&[a, c, b]).and_then(Vec::pop) {
            folded[i] = true;
            folded[j] = true;
        } else {
            open.entry([a, b, c]).or_default().push(i);
        }
    }
    tris.into_iter()
        .zip(folded)
        .filter_map(|(g, f)| (!f).then_some(g))
        .collect()
}

/// An interior edge between two boundary points could be the very segment another face draws
/// between them, as a chord or as a boundary segment, which would make that mesh edge
/// non-manifold; a point of the face's own in its middle keeps each face's interior edges its own.
/// Uses are counted over triangles with three distinct points, since the copies of a pole or seam
/// point in one face draw the same segment more than once without using it more than twice.
fn split_shared_chords(b: &Brep, ids: &[FaceId], meshes: &mut [face::FaceMesh]) {
    let key = |fm: &face::FaceMesh, a: u32, c: u32| {
        let (ga, gc) = (fm.gid[a as usize]?, fm.gid[c as usize]?);
        (ga != gc).then(|| (ga.min(gc), ga.max(gc)))
    };
    let distinct = |fm: &face::FaceMesh, tri: [u32; 3]| {
        let g = tri.map(|v| fm.gid[v as usize]);
        (0..3).all(|k| g[k].is_none() || g[k] != g[(k + 1) % 3])
    };
    let mut uses: HashMap<(u32, u32), u32> = HashMap::default();
    for fm in meshes.iter() {
        for (_, tri) in fm.triangles().filter(|&(_, tri)| distinct(fm, tri)) {
            for k in 0..3 {
                if let Some(g) = key(fm, tri[k], tri[(k + 1) % 3]) {
                    *uses.entry(g).or_default() += 1;
                }
            }
        }
    }
    for (fm, &f) in meshes.iter_mut().zip(ids) {
        let mut todo = Vec::new();
        for (t, tri) in fm.triangles() {
            for k in 0..3 {
                let (a, c) = (tri[k], tri[(k + 1) % 3]);
                if a > c || fm.cdt.fixed[t as usize][k] {
                    continue;
                }
                if key(fm, a, c).is_some_and(|g| uses.get(&g).is_some_and(|&n| n > 2)) {
                    todo.push((a, c));
                }
            }
        }
        let surf = &b.face(f).surface;
        for (a, c) in todo {
            if let Some((t, k)) = fm.cdt.find_edge(a, c) {
                fm.split_chord(surf, t, k);
            }
        }
    }
}

/// How a solid's part of a mesh fails to close, if it does.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct MeshReport {
    pub triangles: usize,
    pub boundary_edges: usize,
    pub nonmanifold_edges: usize,
    /// Edges more than two triangles use, as many each way: where pieces of the solid touch.
    pub shared_edges: usize,
    pub inconsistent_orientation_edges: usize,
    pub faces_without_mesh: usize,
    /// Triangles with a corner within the linear tolerance of the line through the other two.
    pub degenerate_triangles: usize,
    pub volume: f64,
}

impl MeshReport {
    /// Every edge used by as many triangles one way as the other, and every face meshed.
    pub fn watertight(&self) -> bool {
        self.boundary_edges == 0
            && self.nonmanifold_edges == 0
            && self.inconsistent_orientation_edges == 0
            && self.faces_without_mesh == 0
    }
}

pub fn report(b: &Brep, mesh: &Mesh, solid: SolidId) -> MeshReport {
    let faces: HashSet<FaceId> = b.solid_faces(solid).into_iter().collect();
    let mut r = MeshReport::default();
    let mut directed: HashMap<(u32, u32), usize> = HashMap::default();
    for (f, range) in &mesh.faces {
        if !faces.contains(f) {
            continue;
        }
        if range.is_empty() {
            r.faces_without_mesh += 1;
        }
        for t in &mesh.triangles[range.clone()] {
            r.triangles += 1;
            let p = t.map(|i| mesh.positions[i as usize]);
            let n: Vec3 = (p[1] - p[0]).cross(p[2] - p[0]);
            let longest = p[0].dist(p[1]).max(p[1].dist(p[2])).max(p[2].dist(p[0]));
            if n.norm() <= crate::tol::LINEAR * longest {
                r.degenerate_triangles += 1;
            }
            r.volume += p[0].dot(p[1].cross(p[2])) / 6.0;
            for k in 0..3 {
                *directed.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
            }
        }
    }
    let mut seen = HashSet::default();
    for (&(a, c), &n_ab) in &directed {
        let k = if a < c { (a, c) } else { (c, a) };
        if !seen.insert(k) {
            continue;
        }
        let n_ba = directed.get(&(c, a)).copied().unwrap_or(0);
        match n_ab + n_ba {
            1 => r.boundary_edges += 1,
            2 if n_ab == 1 => {}
            2 => r.inconsistent_orientation_edges += 1,
            _ if n_ab == n_ba => r.shared_edges += 1,
            _ => r.nonmanifold_edges += 1,
        }
    }
    r
}
