//! The validity checker: a solid is valid when its shells are closed oriented 2-manifolds, every
//! edge lies on both its faces within tolerance, and each loop closes in its face's parameters.

use crate::hash::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicUsize, Ordering};

use std::fmt;

mod boundary;

use crate::{
    Error, Result,
    boolean::{
        classify,
        csi::{
            CurveBoxes, Hits, curve_curve, curve_distance, curve_surface_in, line_crossings,
            line_crossings_known, ray_surface_is_closed_form, signed_distance,
        },
        domain::{Domain, Where},
        face_domain,
    },
    ctx::Ctx,
    geom::{Curve, NurbsSurface, Surface, distance_to, plane_crossings, side_leaving},
    math::{Aabb, Point3, Vec2, Vec3},
    measure,
    mesh::bvh::Bvh,
    threads, tol,
    topo::{
        Brep, CoedgeId, EdgeId, FaceId, FaceMemo, LoopId, PCurve, ShellId, SolidId, VertexId,
        pcurve::spline_uv,
    },
};

/// The hasher of the checker's own maps and sets, keyed by entity ids and small tuples of them:
/// the multiply-and-rotate word hash of the Rust compiler's own maps, a few instructions a key
/// where the standard library's keyed SipHash takes dozens. Nothing the checker reports depends on
/// its maps' order: the standard maps it replaces are seeded at random in each process, so any
/// result that hung on their order would already differ from run to run. Every pass over one of
/// these maps either fills another map or set, or asks whether any entry passes a test that does
/// not depend on the others.
#[derive(Clone, Copy)]
struct IdHasher(u64);

impl Default for IdHasher {
    #[inline]
    fn default() -> IdHasher {
        IdHasher(hash_start())
    }
}

#[cfg(not(test))]
#[inline]
fn hash_start() -> u64 {
    0
}

// The tests start the hash from other words, which moves every key to another place in every
// map and so takes the maps through their entries in other orders, to show that no issue the
// checker finds depends on that order.
#[cfg(test)]
thread_local! {
    static HASH_START: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn hash_start() -> u64 {
    HASH_START.with(|s| s.get())
}

impl IdHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.0 = (self.0.rotate_left(5) ^ word).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

impl Hasher for IdHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for &w in words {
            self.add(u64::from_le_bytes(w));
        }
        if !rest.is_empty() {
            let mut word = [0u8; 8];
            word[..rest.len()].copy_from_slice(rest);
            self.add(u64::from_le_bytes(word));
        }
    }
    #[inline]
    fn write_u8(&mut self, n: u8) {
        self.add(n.into());
    }
    #[inline]
    fn write_u32(&mut self, n: u32) {
        self.add(n.into());
    }
    #[inline]
    fn write_u64(&mut self, n: u64) {
        self.add(n);
    }
    #[inline]
    fn write_usize(&mut self, n: usize) {
        self.add(n as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        // The product's low bits hold only the input's low bits, and the maps place a key by its
        // hash's low bits: turned, they hold the product's high bits, which every input bit
        // reaches.
        self.0.rotate_left(26)
    }
}

// Fixed keys (see `IdHasher`), so a pass over one is taken in the same order in every run.
#[allow(clippy::disallowed_types)]
type IdMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<IdHasher>>;
#[allow(clippy::disallowed_types)]
type IdSet<K> = std::collections::HashSet<K, BuildHasherDefault<IdHasher>>;

#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Issue {
    pub message: String,
}

/// Each face's trimmed domain, built the first time a check asks for it: a face of many loops is
/// asked for once per edge round it.
struct Domains<'a> {
    b: &'a Brep,
    built: std::cell::RefCell<IdMap<FaceId, std::rc::Rc<Domain>>>,
}

impl<'a> Domains<'a> {
    fn new(b: &'a Brep) -> Self {
        Domains {
            b,
            built: Default::default(),
        }
    }

    fn of(&self, f: FaceId) -> std::rc::Rc<Domain> {
        if let Some(d) = self.built.borrow().get(&f) {
            return d.clone();
        }
        let d = std::rc::Rc::new(face_domain(self.b, f));
        self.built.borrow_mut().insert(f, d.clone());
        d
    }

    /// Every domain built so far.
    fn built(&self) -> Vec<(FaceId, std::rc::Rc<Domain>)> {
        let built = self.built.borrow();
        built.iter().map(|(f, d)| (*f, d.clone())).collect()
    }
}

impl fmt::Display for Issue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

/// The points along each coedge at which it is tested to lie on its face's surface.
pub(crate) const SAMPLES: usize = 16;
/// A loop whose sampled outline encloses less than this times its perimeter squared is a sliver: a
/// circle encloses 1/4π of it, a strip a hundred times longer than it is wide 1/400.
const SLIVER_AREA: f64 = 1e-3;

/// A continuous coedge on a circular extrusion cannot change sides
/// of the outline seen along the rulings without reaching a tip.
/// Opposite sides at two parameters only propose the test: the exact
/// extrema of the ellipse between them must exclude both tips.
fn skips_ruling(s: &Surface, curve: Option<&Curve>, ts: &[f64], uv: &[Vec2], reach: f64) -> bool {
    let (Surface::Extrusion(e), Some(curve @ Curve::Ellipse(_))) = (s, curve) else {
        return false;
    };
    let Curve::Circle(c) = &e.curve else {
        return false;
    };
    let Some(axis) = c.frame.z.cross(e.dir).unit() else {
        return false;
    };
    let side = |u: f64| {
        let (sin, cos) = u.sin_cos();
        axis.dot(c.frame.x) * sin - axis.dot(c.frame.y) * cos
    };
    ts.windows(2).zip(uv.windows(2)).any(|(t, q)| {
        if side(q[0].x) * side(q[1].x) >= 0.0 {
            return false;
        }
        let (a, b) = (t[0].min(t[1]), t[0].max(t[1]));
        [a, b]
            .into_iter()
            .chain(curve.extremes(axis, a, b))
            .all(|x| {
                let p = curve.eval(x);
                let gap = c.radius - (p - c.frame.origin).dot(axis).abs();
                !tol::within(gap, reach, p)
            })
    })
}

/// Edge parameters along a coedge, in its own direction.
pub(crate) fn coedge_params(b: &Brep, c: CoedgeId, n: usize) -> Vec<f64> {
    let co = b.coedge(c);
    let (t0, t1) = b.edge(co.edge).range;
    let (a, z) = if co.reversed { (t1, t0) } else { (t0, t1) };
    spaced(a, z, n)
}

/// `n + 1` parameters from `a` to `z`, evenly spaced, the last exactly `z`: an end an ulp inside
/// the edge would be taken for an interior point.
fn spaced(a: f64, z: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| match i {
            _ if i == n => z,
            _ => a + (z - a) * i as f64 / n as f64,
        })
        .collect()
}

/// The length of the chords between [`SAMPLES`] + 1 even samples of `c` over `range`, each
/// sample evaluated once: the sum, in order, of the chords from each sample to the next.
fn chords_length(c: &Curve, range: (f64, f64)) -> f64 {
    let at = |i: usize| c.eval(range.0 + (range.1 - range.0) * i as f64 / SAMPLES as f64);
    let mut prev = at(0);
    (1..=SAMPLES)
        .map(|i| {
            let p = at(i);
            let d = prev.dist(p);
            prev = p;
            d
        })
        .sum()
}

/// Where an intersection curve turns back on itself over `range`: its direction at two
/// neighbouring samples, a quarter of a knot span apart, more than a right angle apart. A fitted
/// branch turns little across one span, so that is a fold, and a face bounded by it touches itself.
/// Only fitted curves are tested; an imported spline may have a cusp its designer drew.
pub(crate) fn fold(c: &Curve, range: (f64, f64)) -> Option<crate::math::Point3> {
    let Curve::Intersection(ic) = c else {
        return None;
    };
    let sp = &ic.approx;
    let (t0, t1) = range;
    let mut cuts: Vec<f64> = vec![t0];
    cuts.extend(sp.breakpoints(t0, t1));
    cuts.push(t1);
    cuts.dedup();
    let mut prev: Option<crate::math::Vec3> = None;
    for w in cuts.windows(2) {
        for j in 0..4 {
            let t = w[0] + (w[1] - w[0]) * j as f64 / 4.0;
            let [p, d] = {
                let [p, d, _] = sp.eval_ders(t, 1);
                [p, d]
            };
            if d.norm() <= 1e-12 {
                continue;
            }
            if prev.is_some_and(|q| q.dot(d) < 0.0) {
                return Some(p);
            }
            prev = Some(d);
        }
    }
    None
}

fn uv_gap(b: &Brep, face: FaceId, p: Vec2, q: Vec2) -> f64 {
    parameter_gap(&b.face(face).surface, p, q)
}

/// How far apart, as [`parameter_gap`] measures them, two coedges' images of the vertex between
/// them may lie in the parameter plane of a face, the vertex no tolerant one, before its loop is
/// open there.
pub(crate) const LOOP_GAP: f64 = 10.0 * tol::LINEAR;

/// The gap between `p` and `q` in the parameter plane of `s`, each parameter at its own speed at
/// `p`, so a gap is measured alike at any scale; where one stands still beside the other, at a
/// pole, a gap in it still opens a loop in the parameter plane and is measured at the other's.
pub(crate) fn parameter_gap(s: &Surface, p: Vec2, q: Vec2) -> f64 {
    let (_, su, sv) = s.d1(p.x, p.y);
    let (a, c) = (su.norm(), sv.norm());
    let wu = if a <= 1e-9 * c { c } else { a };
    let wv = if c <= 1e-9 * a { a } else { c };
    (p.x - q.x).abs() * wu + (p.y - q.y).abs() * wv
}

/// How far the images of `b`'s coedges in their faces' parameter planes leave their edges, as
/// the check below measures it: for each edge, the largest distance from its curve to its faces'
/// surfaces at the image of the same point, sampled at four times the check's steps; and for each
/// vertex, the largest step, as the surface carries it, between the images of two coedges of a
/// loop that meet there.
///
/// A tolerant read gives these to the edges and vertices it keeps, where the file's own accuracy
/// covers them: an image is a foot of the curve's point, and where a spline's map nearly drops
/// rank, toward a fold, the surface passes within a fraction of a tolerance of the point at feet
/// far apart, the image no nearer to it than that.
pub(crate) fn image_gaps(b: &Brep) -> (HashMap<EdgeId, f64>, HashMap<VertexId, f64>) {
    let (mut edges, mut vertices) = (HashMap::default(), HashMap::default());
    for f in b.face_ids() {
        let face = b.face(f);
        for &lp in &face.loops {
            let cs = &b.lp(lp).coedges;
            let mut ends = Vec::with_capacity(cs.len());
            for &c in cs {
                let ts = coedge_params(b, c, 4 * SAMPLES);
                let uvs = b.coedge_uvs(c, &ts);
                let e = b.coedge(c).edge;
                if let Some(curve) = &b.edge(e).curve {
                    let gap = ts
                        .iter()
                        .zip(&uvs)
                        .map(|(&t, uv)| face.surface.eval(uv.x, uv.y).dist(curve.eval(t)))
                        .fold(0.0, f64::max);
                    let worst = edges.entry(e).or_insert(0.0f64);
                    *worst = worst.max(gap);
                }
                ends.push((uvs[0], uvs[uvs.len() - 1]));
            }
            for k in 0..cs.len() {
                let (end, start) = (ends[k].1, ends[(k + 1) % cs.len()].0);
                let step = carried(&face.surface, end, start);
                let worst = vertices.entry(b.coedge_end(cs[k])).or_insert(0.0f64);
                *worst = worst.max(step);
            }
        }
    }
    (edges, vertices)
}

/// Whether the two images `p` and `q` of the vertex that coedge `c` ends at are apart by no more
/// than its diameter, as the surface carries the step between them. Each parameter's own speed
/// overstates that step where the parameters run askew, as on a blend's spline or toward a fold:
/// there the two speeds partly cancel. At a pole, where one parameter stands still, a step in it
/// is carried nowhere and still opens the loop, so only a tolerant vertex's sphere answers there.
fn within_vertex(b: &Brep, face: FaceId, c: CoedgeId, p: Vec2, q: Vec2) -> bool {
    let tol = b.vertex_tolerance(b.coedge_end(c));
    let surface = &b.face(face).surface;
    if tol <= tol::LINEAR {
        let (_, su, sv) = surface.d1(p.x, p.y);
        let (a, c) = (su.norm(), sv.norm());
        if a <= 1e-9 * c || c <= 1e-9 * a {
            return false;
        }
    }
    carried(surface, p, q) <= 2.0 * (tol - tol::LINEAR).max(0.0) + 10.0 * tol::LINEAR
}

/// Whether loop `lp` of face `f` runs only along slits and back: each coedge's edge is run the
/// other way by another coedge of the loop, over the same image in the parameter plane, not a
/// seam's a period away. Such a loop is a contact inside the face and encloses nothing.
fn slit_loop(b: &Brep, f: FaceId, lp: LoopId) -> bool {
    let cs = &b.lp(lp).coedges;
    let mid = |c: CoedgeId| {
        let (t0, t1) = b.edge(b.coedge(c).edge).range;
        b.coedge_uvs(c, &[0.5 * (t0 + t1)])[0]
    };
    cs.iter().all(|&c| {
        let co = b.coedge(c);
        b.edge(co.edge).curve.is_some()
            && cs.iter().any(|&d| {
                let other = b.coedge(d);
                other.edge == co.edge
                    && other.reversed != co.reversed
                    && uv_gap(b, f, mid(c), mid(d)) <= 10.0 * tol::LINEAR
            })
    })
}

/// How far the surface carries the straight step from `p` to `q` in parameters away from its
/// point at `p`: the farthest of the step's points, sampled. Across a fold of a spline, where its
/// map nearly drops rank, the step leaves the point and comes back to it, by far less than the
/// surface's rates at `p` say; round a period it leaves and comes back too, by the surface's width.
pub(crate) fn carried(s: &Surface, p: Vec2, q: Vec2) -> f64 {
    const STEPS: usize = 8;
    let from = s.eval(p.x, p.y);
    (1..=STEPS)
        .map(|k| {
            let at = p + (q - p) * (k as f64 / STEPS as f64);
            s.eval(at.x, at.y).dist(from)
        })
        .fold(0.0, f64::max)
}

/// Checks every solid of `b` as one shape: solids of one result may touch, at vertices or along
/// faces within the tolerance, as two pieces of a cut that meet at a point do; one passing into
/// another or lying inside it makes it invalid.
pub fn check(b: &Brep) -> Vec<Issue> {
    check_in(&Ctx::NONE, b).expect("a context never canceled")
}

/// [`check`], polling `ctx` as it goes.
pub(crate) fn check_in(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    remembered(ctx, b, false, true, false, true, false, true)
}

/// [`check`] without the search for faces passing through each other: the structure, the geometry
/// each entity lies on, and every loop's closure and direction. An imported solid is refused for
/// these; one passing through itself is kept and reported by [`self_crossings`].
pub(crate) fn check_structure(b: &Brep) -> Vec<Issue> {
    remembered(&Ctx::NONE, b, false, false, false, false, false, true)
        .expect("a context never canceled")
}

/// [`check_structure`] for a solid its caller has proved free of faces passing through each other
/// away from the edges they share, as a convex polytope grown by a distance is: each one-sheet
/// solid's sense is settled by a ray where one settles it, as [`check`] settles it, rather than by
/// the volume integral. The ray's proof needs exactly what the search for crossings would find
/// and the caller has proved: no two faces sharing no edge meet (faces sharing one are searched by
/// the ray's own test). Given that, it finds what [`check_structure`] finds, as [`checked`] says;
/// without it, it may pass a solid that passes through itself, so it must not be called there.
// Called by the offset of a convex polytope once it is built on this; until then only tests call it.
#[allow(dead_code)]
pub(crate) fn check_uncrossed(b: &Brep) -> Vec<Issue> {
    remembered(&Ctx::NONE, b, false, false, false, true, false, true)
        .expect("a context never canceled")
}

/// [`check_structure`] without the test of each solid's volume for its sign, for a solid its
/// caller has proved bounded with its faces turned outward, every shell of it the way its place
/// asks, by how it was built: each solid's volume is then positive, and the test would report
/// nothing, so this finds what [`check_structure`] finds. The caller states that proof where it
/// calls this. Without it, it may pass a solid turned inside out, so it must not be called there.
// Called by closed-form builders once they are built on this; until then only tests call it.
#[allow(dead_code)]
pub(crate) fn check_oriented(b: &Brep) -> Vec<Issue> {
    remembered(&Ctx::NONE, b, false, false, false, false, false, false)
        .expect("a context never canceled")
}

/// Where two faces of one solid of `b` that share no edge meet, and how far they pass through each
/// other there: an imported mesh stitched with small folds passes through itself by microns. Then
/// where a face's own edges meet away from the vertices they share, as the face with itself.
pub fn self_crossings(b: &Brep) -> Vec<SelfCrossing> {
    self_crossings_in(&Ctx::NONE, b).expect("a context never canceled")
}

/// [`self_crossings`], polling `ctx` as it goes.
pub(crate) fn self_crossings_in(ctx: &Ctx, b: &Brep) -> Result<Vec<SelfCrossing>> {
    let mut cache = PairCache::default();
    let faces = crossings(ctx, b, true, &mut cache, None, &|_| false)?
        .into_iter()
        .map(|x| SelfCrossing {
            a: x.a,
            b: x.b,
            at: x.at,
            depth: depth(b, x.a, x.b).max(depth(b, x.b, x.a)),
        });
    let boundaries = boundary::boundary_meetings(ctx, b, &mut cache, false)?
        .into_iter()
        .map(|x| SelfCrossing {
            a: x.face,
            b: x.face,
            at: x.at,
            depth: 0.0,
        });
    Ok(faces.chain(boundaries).collect())
}

/// How many times its tolerance an edge may come from a face that shares neither it nor its end
/// before the two meet: features of a solid nearer than that share a vertex or an edge.
pub(crate) const REACH: f64 = 10.0;

/// Two faces of one solid that share no edge but meet at `at`, and how deep one passes through
/// the other in mm: zero where they only touch. Where `a` and `b` are one face, its own edges meet
/// at `at`, and how deep it passes through itself is not measured: `depth` is zero.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SelfCrossing {
    pub a: FaceId,
    pub b: FaceId,
    pub at: Point3,
    pub depth: f64,
}

/// How far face `a`'s boundary reaches through face `b`'s surface: the lesser of how far it lies on
/// each side, from its vertices and 8 points along each edge. A boundary on one side only touches.
fn depth(b: &Brep, fa: FaceId, fb: FaceId) -> f64 {
    let s = &b.face(fb).surface;
    let (mut above, mut below) = (0.0f64, 0.0f64);
    for &lp in &b.face(fa).loops {
        for &c in &b.lp(lp).coedges {
            let e = b.edge(b.coedge(c).edge);
            let pts: Vec<Point3> = match &e.curve {
                Some(cv) => (0..=8)
                    .map(|k| cv.eval(e.range.0 + (e.range.1 - e.range.0) * k as f64 / 8.0))
                    .collect(),
                None => vec![b.vertex(e.start).point],
            };
            for p in pts {
                let d = signed_distance(s, p);
                above = above.max(d);
                below = below.max(-d);
            }
        }
    }
    above.min(below)
}

/// Checks each solid of `b` on its own, as separate parts that may touch one another: a STEP
/// assembly's placed solids, where a part seated on a board shares the board's corners within
/// the tolerance. Within any one solid it finds everything [`check`] does.
pub fn check_each(b: &Brep) -> Vec<Issue> {
    check_each_in(&Ctx::NONE, b).expect("a context never canceled")
}

/// [`check_each`], polling `ctx` as it goes.
pub(crate) fn check_each_in(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    remembered(ctx, b, true, true, false, true, false, true)
}

/// As [`check`], for a caller that asks only whether the result is valid: the search for faces
/// passing through each other stops at the first pair found, so an invalid result may list fewer
/// issues, and a valid one lists none either way.
pub(crate) fn check_to_first_in(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    remembered(ctx, b, false, true, false, true, true, true)
}

/// The shell each vertex belongs to, by the faces whose edges end there.
fn vertex_shells(b: &Brep) -> IdMap<VertexId, ShellId> {
    let mut out = IdMap::default();
    for f in b.face_ids() {
        let Some(sh) = b.face(f).shell else { continue };
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.edge(b.coedge(c).edge);
                out.insert(e.start, sh);
                out.insert(e.end, sh);
            }
        }
    }
    out
}

/// Checks a sheet: open shells of faces in no solid (doc/design.md, "Sheets"). Every edge is used
/// once, on the sheet's boundary, or twice, by coedges that run opposite ways in faces of one shell;
/// everything else [`check`] finds of faces, loops, edges and vertices holds as for a solid.
pub fn check_sheet(b: &Brep) -> Vec<Issue> {
    check_sheet_in(&Ctx::NONE, b).expect("a context never canceled")
}

/// [`check_sheet`], polling `ctx` as it goes.
pub(crate) fn check_sheet_in(ctx: &Ctx, b: &Brep) -> Result<Vec<Issue>> {
    remembered(ctx, b, false, true, true, false, false, true)
}

// How many times this thread's checks were answered by the record, in tests.
#[cfg(test)]
thread_local! {
    static SOUND_HITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// [`checked`], answered at once for an arena it found sound before with the same flags: the
/// record of that, `LightMemo::sound`, is the checker's own, kept in the arena's lightweight memo
/// outside `ArenaMemo`, and nothing else kept there or anywhere is read here.
///
/// An arena with that record is the one checked before, as it was then, its faces' memos and all.
/// Its lightweight memo is shared only by copies made after a check, pole lookup or heavy query
/// has run, and every method that changes an entity, a number or a reference of the arena's
/// content (`Brep::content`), or gives a face another memo, `Brep::share_memo` among them,
/// detaches it first. So copies sharing the record have the same content to the bit and the same
/// faces' memos, and have kept both since the arena was found sound: an operation's result checked
/// again by its caller.
///
/// Nothing the checker reads of it differs. It reads each entity, number and reference of the
/// content. It never reads a face's names, nor do the parts of the kernel it calls, which copy
/// names only onto faces they build: renaming a face keeps the arena's memo. Its own maps' order
/// changes nothing it reports (see [`IdHasher`]). And of what the faces' memos keep, what the
/// first check read there is still there, as each is set once or only grows, and what it wrote
/// there is what it found of this arena: a face's loops sound, a pair of faces apart, a face's
/// integrals. Read again, that leaves out only tests the first check made and passed. So the
/// second check finds what the first found: no issue.
#[allow(clippy::too_many_arguments)]
fn remembered(
    ctx: &Ctx,
    b: &Brep,
    each: bool,
    crossing: bool,
    sheet: bool,
    rays: bool,
    first: bool,
    signed: bool,
) -> Result<Vec<Issue>> {
    let flags = [each, crossing, sheet, rays, first, signed]
        .iter()
        .fold(0u8, |acc, &x| (acc << 1) | u8::from(x));
    let record = b.sound();
    let sound = record.load(std::sync::atomic::Ordering::Acquire) & (1 << flags) != 0;
    // In tests every answer the record gives is held to the checker's own, and the record is
    // passed by where the checker's maps start from another word, so they are searched afresh.
    #[cfg(test)]
    if sound {
        SOUND_HITS.with(|h| h.set(h.get() + 1));
        if hash_start() != 0 {
            return checked(ctx, b, each, crossing, sheet, rays, first, signed);
        }
        let issues = checked(&Ctx::NONE, b, each, crossing, sheet, rays, first, signed)
            .expect("a context never canceled");
        assert!(issues.is_empty(), "a sound arena found unsound: {issues:?}");
    }
    if sound {
        return Ok(Vec::new());
    }
    let issues = checked(ctx, b, each, crossing, sheet, rays, first, signed)?;
    if issues.is_empty() {
        record.fetch_or(1 << flags, std::sync::atomic::Ordering::Release);
    }
    Ok(issues)
}

/// With `rays`, the sign of a one-sheet solid's volume is settled by a ray where
/// [`faces_outward`] finds one, and by the integral otherwise; without, by the integral alone.
/// Both give the same issues: a ray settles only a solid whose volume is positive, and whenever
/// any issue is found after a ray settled a solid, the whole check is made again by the integral.
/// With `first`, the search for faces passing through each other ends at the first pair found.
/// Without `signed`, no solid's volume is tested for its sign, nor any shell for the way it
/// faces: for a caller that has proved both.
#[allow(clippy::too_many_arguments)]
fn checked(
    ctx: &Ctx,
    b: &Brep,
    each: bool,
    crossing: bool,
    sheet: bool,
    rays: bool,
    first: bool,
    signed: bool,
) -> Result<Vec<Issue>> {
    let mut out = Vec::new();
    let domains = Domains::new(b);
    let found = std::cell::Cell::new(0usize);
    let mut issue = |m: String| {
        found.set(found.get() + 1);
        out.push(Issue { message: m });
    };

    for e in b.edge_ids() {
        ctx.poll()?;
        let edge = b.edge(e);
        if edge.range.0.partial_cmp(&edge.range.1) != Some(std::cmp::Ordering::Less) {
            issue(format!("edge {} has an empty range", e.index()));
            continue;
        }
        if let Some(c) = &edge.curve {
            if let Some(p) = fold(c, edge.range) {
                issue(format!(
                    "edge {} turns back on itself near ({:.6}, {:.6}, {:.6})",
                    e.index(),
                    p.x,
                    p.y,
                    p.z
                ));
            }
            for (t, v) in [(edge.range.0, edge.start), (edge.range.1, edge.end)] {
                let d = c.eval(t).dist(b.vertex(v).point);
                if d > b.vertex_tolerance(v) {
                    issue(format!(
                        "edge {} ends {d:e} mm from vertex {}",
                        e.index(),
                        v.index()
                    ));
                }
            }
        }
    }

    for v in b.vertex_ids() {
        let p = b.vertex(v).point;
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            issue(format!("vertex {} is not a finite point", v.index()));
        }
    }
    // Vertices of different shells may coincide: the shells touch there.
    let solid_of = Some(vertex_shells(b));
    let apart = |v: VertexId, w: VertexId| {
        solid_of
            .as_ref()
            .is_some_and(|m| m.get(&v).is_some() && m.get(&v) != m.get(&w))
    };
    for (k, (v, w)) in coincident_vertices(ctx, b)?.into_iter().enumerate() {
        if k.is_multiple_of(COINCIDENT_POLL_INTERVAL) {
            ctx.poll()?;
        }
        if apart(v, w) {
            continue;
        }
        issue(format!(
            "vertices {} and {} are within the tolerance, so the same point",
            v.index(),
            w.index()
        ));
    }
    for e in b.edge_ids() {
        ctx.poll()?;
        let edge = b.edge(e);
        let Some(c) = &edge.curve else { continue };
        let len = chords_length(c, edge.range);
        if len.is_nan() || len <= tol::LINEAR {
            issue(format!(
                "edge {} is {len:e} mm long, within the tolerance",
                e.index()
            ));
        }
    }

    // Several fans of faces may meet at a vertex: pieces of the solid touch there.
    for e in b.edge_ids() {
        ctx.poll()?;
        let u = b.edge_uses(e);
        if b.edge(e).is_degenerate() {
            if u.len() != 1 {
                issue(format!(
                    "degenerate edge {} is used {} times",
                    e.index(),
                    u.len()
                ));
            }
            continue;
        }
        // A sheet's boundary edge has one use, and its other edges two.
        if sheet && u.len() == 1 {
            continue;
        }
        if sheet && u.len() > 2 {
            issue(format!(
                "edge {} is used by {} coedges, not 1 or 2",
                e.index(),
                u.len()
            ));
            continue;
        }
        // Two uses, or pairs of them where pieces touch along the edge: each coedge and its
        // partner run opposite ways and bound one sheet.
        if u.len() < 2 || !u.len().is_multiple_of(2) {
            issue(format!(
                "edge {} is used by {} coedges, not 2 or pairs of them",
                e.index(),
                u.len()
            ));
            continue;
        }
        for &c in u {
            let Some(p) = b.partner(c).filter(|&p| b.partner(p) == Some(c)) else {
                issue(format!(
                    "edge {} is used by {} coedges without pairing them",
                    e.index(),
                    u.len()
                ));
                break;
            };
            if c > p {
                continue;
            }
            if b.coedge(c).reversed == b.coedge(p).reversed {
                issue(format!(
                    "edge {} is used twice in the same direction",
                    e.index()
                ));
            }
            if b.face(b.coedge_face(c)).shell != b.face(b.coedge_face(p)).shell {
                issue(format!(
                    "edge {} joins faces of different shells",
                    e.index()
                ));
            }
        }
        if u.len() > 2
            && let Some((f, g)) = lying_on_each_other(b, &domains, u)
        {
            issue(format!(
                "faces {} and {} lie on each other from edge {}",
                f.index(),
                g.index(),
                e.index()
            ));
        }
    }

    for f in b.face_ids() {
        ctx.poll()?;
        let face = b.face(f);
        if face.loops.is_empty() {
            issue(format!("face {} has no loops", f.index()));
        }
        match face.shell {
            None => issue(format!("face {} is in no shell", f.index())),
            Some(s) if !sheet && b.shell(s).solid.is_none() => {
                issue(format!("shell {} is in no solid", s.index()))
            }
            Some(s) if sheet && b.shell(s).solid.is_some() => {
                issue(format!("shell {} of a sheet is in a solid", s.index()))
            }
            _ => {}
        }
        // A face's own geometry, once found sound, stays sound while the memo lives. A pole's
        // vertex is not part of that geometry, so a face with one is sampled every time.
        let memo = b.memo(f);
        let has_pole = face.loops.iter().any(|&lp| {
            b.lp(lp)
                .coedges
                .iter()
                .any(|&c| b.edge(b.coedge(c).edge).is_degenerate())
        });
        let sampled = has_pole || memo.clean.get().is_none();
        let before = found.get();
        for (li, &lp) in face.loops.iter().enumerate() {
            let cs = &b.lp(lp).coedges;
            if cs.is_empty() {
                issue(format!("face {} loop {li} is empty", f.index()));
                continue;
            }
            for (k, &c) in cs.iter().enumerate() {
                let next = cs[(k + 1) % cs.len()];
                if b.coedge_end(c) != b.coedge_start(next) {
                    issue(format!(
                        "face {} loop {li} breaks after coedge {}",
                        f.index(),
                        c.index()
                    ));
                }
            }
            if !sampled {
                continue;
            }
            let mut ends: Vec<(Vec2, Vec2)> = Vec::new();
            let mut ring: Vec<Vec2> = Vec::new();
            for &c in cs {
                let ts = coedge_params(b, c, SAMPLES);
                let uvs = b.coedge_uvs(c, &ts);
                ring.extend_from_slice(&uvs[..uvs.len() - 1]);
                let e = b.coedge(c).edge;
                let edge = b.edge(e);
                let within = match edge.curve {
                    Some(_) => b.edge_tolerance(e),
                    None => b.vertex_tolerance(edge.start),
                };
                if skips_ruling(&face.surface, edge.curve.as_ref(), &ts, &uvs, within) {
                    issue(format!(
                        "coedge {} of face {} changes sides of the extrusion without reaching its outline",
                        c.index(),
                        f.index()
                    ));
                }
                for (t, uv) in ts.iter().zip(&uvs) {
                    let want = match &edge.curve {
                        Some(curve) => curve.eval(*t),
                        None => b.vertex(edge.start).point,
                    };
                    let d = face.surface.eval(uv.x, uv.y).dist(want);
                    if !tol::within(d, within, want) {
                        issue(format!(
                            "coedge {} of face {} is {d:e} mm off its surface",
                            c.index(),
                            f.index()
                        ));
                        break;
                    }
                }
                ends.push((uvs[0], uvs[uvs.len() - 1]));
            }
            for k in 0..ends.len() {
                let (end, start) = (ends[k].1, ends[(k + 1) % ends.len()].0);
                // Two coedges' images of a tolerant vertex are each within its sphere, which
                // spans more parameter where the surface moves slower than one mm per unit.
                let mut spread = 2.0 * (b.vertex_tolerance(b.coedge_end(cs[k])) - tol::LINEAR);
                if spread > 0.0 {
                    let (_, su, sv) = face.surface.d1(end.x, end.y);
                    let slowest = su.norm().min(sv.norm()).clamp(1e-12, 1.0);
                    spread *= std::f64::consts::SQRT_2 / slowest;
                }
                if uv_gap(b, f, end, start) > LOOP_GAP + spread
                    && !within_vertex(b, f, cs[k], end, start)
                {
                    issue(format!(
                        "face {} ({}) loop {li} does not close in parameters after coedge {}: \
                         ({:.6}, {:.6}) to ({:.6}, {:.6})",
                        f.index(),
                        face.surface.kind(),
                        cs[k].index(),
                        end.x,
                        end.y,
                        start.x,
                        start.y
                    ));
                }
            }
            let area: f64 = (0..ring.len())
                .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
                .sum();
            // A sliver's chords sag further than it is wide, so its sampled outline can enclose
            // either sign: there the exact parameter curves decide.
            let perimeter: f64 = (0..ring.len())
                .map(|i| ring[i].dist(ring[(i + 1) % ring.len()]))
                .sum();
            let area = if area.abs() < SLIVER_AREA * perimeter * perimeter {
                crate::measure::loop_area(b, lp)
            } else {
                area
            };
            let want_positive = (li == 0) != face.reversed;
            // A slit encloses nothing, so its area has no sign to test: read as zero, an inner slit
            // in a face turned against its surface would run the wrong way.
            if !b.is_vertex_loop(lp) && (area > 0.0) != want_positive && !slit_loop(b, f, lp) {
                issue(format!("face {} loop {li} runs the wrong way", f.index()));
            }
        }
        if sampled && let Some((e, s, p)) = seam_crossing(b, f) {
            issue(format!(
                "face {} crosses its own seam: edge {} meets seam edge {} at ({:.6}, {:.6}, \
                 {:.6})",
                f.index(),
                e.index(),
                s.index(),
                p.x,
                p.y,
                p.z
            ));
        }
        if sampled
            && !has_pole
            && found.get() == before
            && face.loops.len() > 1
            && let Some(li) = stray_loop(&domains, f)
        {
            issue(format!(
                "face {} loop {li} lies outside the region its other loops bound",
                f.index()
            ));
        }
        if sampled && !has_pole && found.get() == before {
            let _ = memo.clean.set(());
        }
    }

    for s in b.solid_ids() {
        if b.solid(s).shells.is_empty() {
            issue(format!("solid {} has no shells", s.index()));
        }
    }
    let mut cache = PairCache::default();
    // A solid of one sheet is settled by a ray where one settles it; the volume integral settles
    // every other solid, and any the ray leaves open. The ray's proof needs no two faces to pass
    // through each other: the search below finds none where it runs, and without it the ray is
    // asked only by `check_uncrossed`, whose caller has proved there are none.
    let mut outward: IdSet<SolidId> = IdSet::default();
    if out.is_empty() {
        for s in b.solid_ids() {
            ctx.poll()?;
            if rays && faces_outward(b, &domains, &mut cache, s) {
                outward.insert(s);
                continue;
            }
            if !signed {
                continue;
            }
            let v = measure::enclosed_volume_sign_in(ctx, b, &b.solid_faces(s))?;
            if v.is_nan() || v <= 0.0 {
                out.push(Issue {
                    message: format!("solid {} has volume {v}", s.index()),
                });
            }
        }
    }
    if out.is_empty() && signed {
        let turned = turned_shells_but(ctx, b, &outward)?;
        for (s, sh, outer) in turned {
            let what = if outer { "an outer sheet" } else { "a void" };
            out.push(Issue {
                message: format!(
                    "shell {} of solid {} is {what} turned inside out",
                    sh.index(),
                    s.index()
                ),
            });
        }
    }
    if out.is_empty() && crossing {
        // Faces of different shells that meet without passing into each other only touch, at
        // points or along curves. Faces on one surface meeting inside either share an area, which
        // makes the two shells one: the regularized result has that area inside it.
        let inside = |f: FaceId, p: Point3| {
            matches!(
                domains.of(f).locate(p),
                crate::boolean::domain::Where::Inside(_)
            )
        };
        // Whether some point inside face `f` lies inside face `g` too.
        let overlaps = |f: FaceId, g: FaceId| {
            let d = domains.of(f);
            d.interior_point()
                .is_some_and(|uv| inside(g, d.surface.eval(uv.x, uv.y)))
        };
        let touching = |x: &Crossing| {
            !x.through
                && b.face(x.a).shell != b.face(x.b).shell
                && depth(b, x.a, x.b).max(depth(b, x.b, x.a)) <= tol::LINEAR
                && !(crate::boolean::ssi::same_domain(&b.face(x.a).surface, &b.face(x.b).surface)
                    && (inside(x.a, x.at)
                        || inside(x.b, x.at)
                        || overlaps(x.a, x.b)
                        || overlaps(x.b, x.a)))
        };
        cache.domains.extend(domains.built());
        let mut open: IdSet<SolidId> = IdSet::default();
        let found = crossings(ctx, b, each, &mut cache, Some(&mut open), &|x| {
            first && !touching(x)
        })?;
        // A solid a ray settled, two of whose faces could not be searched for a crossing no edge
        // shows, is settled by its volume after all.
        for &s in outward.intersection(&open) {
            ctx.poll()?;
            let v = measure::enclosed_volume_sign_in(ctx, b, &b.solid_faces(s))?;
            if v.is_nan() || v <= 0.0 {
                return checked(ctx, b, each, crossing, sheet, false, first, signed);
            }
        }
        for x in found.into_iter().filter(|x| !touching(x)) {
            out.push(Issue {
                message: format!(
                    "faces {} and {} share no edge but meet at ({:.6}, {:.6}, {:.6}): the solid \
                     passes through itself",
                    x.a.index(),
                    x.b.index(),
                    x.at.x,
                    x.at.y,
                    x.at.z
                ),
            });
        }
        if !(first && !out.is_empty()) {
            for x in boundary::boundary_meetings(ctx, b, &mut cache, first)? {
                let (p, f) = (x.at, x.face.index());
                let at = format!("({:.6}, {:.6}, {:.6})", p.x, p.y, p.z);
                let what = match x.edges {
                    (e, g) if e == g => {
                        format!("edge {} of face {f} meets itself at {at}", e.index())
                    }
                    (e, g) => format!(
                        "edges {} and {} of face {f} meet at {at}, not at a vertex they share",
                        e.index(),
                        g.index()
                    ),
                };
                out.push(Issue {
                    message: format!("{what}: the solid passes through itself"),
                });
            }
        }
    }
    if out.is_empty() {
        for (s, sh) in stray_voids(b, &domains) {
            out.push(Issue {
                message: format!(
                    "void shell {} of solid {} lies outside its outer shell",
                    sh.index(),
                    s.index()
                ),
            });
        }
    }
    if out.is_empty() && !each {
        for (s, t) in nested(b, &domains) {
            out.push(Issue {
                message: format!("solid {} lies inside solid {}", s.index(), t.index()),
            });
        }
    }
    // The ray proved nothing if faces pass through each other, lie outside their shell or nest:
    // what the integral would have reported first is reported.
    if !out.is_empty() && !outward.is_empty() {
        return checked(ctx, b, each, crossing, sheet, false, first, signed);
    }
    Ok(out)
}

/// The parameters a coedge starts at in its face, read off its pcurve without projecting.
fn start_uv(b: &Brep, c: CoedgeId) -> Vec2 {
    let co = b.coedge(c);
    let (t0, t1) = b.edge(co.edge).range;
    let t = if co.reversed { t1 } else { t0 };
    match &co.pcurve {
        PCurve::Affine { origin, dir } => *origin + *dir * t,
        PCurve::Spline { uv } => spline_uv(uv, t),
        PCurve::Projected { seed } => *seed,
    }
}

/// The seams of face `f`: edges it runs twice, once each way, with coedges a period apart in
/// the face's parameters, where its surface closes on itself; each with its face's parameters
/// at one end.
fn own_seams(b: &Brep, f: FaceId) -> Vec<(EdgeId, Vec2)> {
    let face = b.face(f);
    let periods = [face.surface.u_period(), face.surface.v_period()];
    if periods.iter().all(Option::is_none) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for &lp in &face.loops {
        for &c in &b.lp(lp).coedges {
            let e = b.coedge(c).edge;
            let edge = b.edge(e);
            if edge.is_degenerate() || out.iter().any(|&(s, _)| s == e) {
                continue;
            }
            let mut uses = b
                .edge_uses(e)
                .iter()
                .copied()
                .filter(|&x| b.coedge_face(x) == f);
            let (Some(x), Some(y), None) = (uses.next(), uses.next(), uses.next()) else {
                continue;
            };
            if b.coedge(x).reversed == b.coedge(y).reversed {
                continue;
            }
            // The two start at the seam's two ends, and differ by a period across it.
            let (p, q) = (start_uv(b, x), start_uv(b, y));
            let apart = |d: f64, period: Option<f64>| {
                period.is_some_and(|w| {
                    let turns = d / w;
                    turns.round() != 0.0 && (turns - turns.round()).abs() <= 1e-6
                })
            };
            if apart(p.x - q.x, periods[0]) || apart(p.y - q.y, periods[1]) {
                out.push((e, p));
            }
        }
    }
    out
}

/// The plane through a seam of `s` that cuts the surface across it: a point on it and its unit
/// normal. A meridian of a surface turned about an axis lies in a plane through the axis, a
/// parallel in one square to it, and a straight seam of a cylinder, cone or extrusion in the
/// plane through it and the normal, which is the same all along it. The surface's normal there
/// lies in the plane or crosses it, so on the surface near the seam the plane meets nothing but
/// the seam, and an edge of the face crosses the seam exactly where its curve crosses the plane
/// there. A plane through the axis holds the seam on one side of it only, which comes with it as
/// a point of the axis and the unit direction out to the seam. `uv` is the surface's parameters
/// at one end of the seam. `None` for a seam of any other surface, or one off every such plane.
fn seam_plane(s: &Surface, seam: &Curve, (t0, t1): (f64, f64), uv: Vec2) -> Option<SeamPlane> {
    let mid = seam.eval(0.5 * (t0 + t1));
    let normal = s.normal(uv.x, uv.y);
    let axis = match s {
        Surface::Sphere(k) => Some((k.frame.origin, k.frame.z)),
        Surface::Torus(k) => Some((k.frame.origin, k.frame.z)),
        Surface::Cone(k) => Some((k.frame.origin, k.frame.z)),
        Surface::Cylinder(k) => Some((k.frame.origin, k.frame.z)),
        Surface::Revolution(k) => Some((k.origin, k.axis)),
        Surface::Extrusion(_) => None,
        _ => return None,
    };
    let own = match seam {
        Curve::Circle(c) => Some((c.frame.origin, c.frame.z)),
        Curve::Ellipse(c) => Some((c.frame.origin, c.frame.z)),
        Curve::Line(l) => l.dir.cross(normal).unit().map(|n| (l.origin, n)),
        _ => None,
    };
    let through = axis.and_then(|(o, z)| {
        let z = z.unit()?;
        let out = (mid - o) - z * (mid - o).dot(z);
        z.cross(out).unit().map(|n| (o, n))
    });
    let planes = [own, through].into_iter().flatten();
    let on = |(o, n): (Point3, Vec3)| {
        [t0, 0.5 * (t0 + t1), t1]
            .iter()
            .all(|&t| n.dot(seam.eval(t) - o).abs() <= tol::LINEAR)
    };
    let (o, n) = planes
        .into_iter()
        .find(|&plane| on(plane) && plane.1.dot(normal).abs() <= 1.0 - 1e-6)?;
    let side = axis.and_then(|(a, z)| {
        let z = z.unit()?;
        let through = n.dot(z).abs() <= 1e-9 && n.dot(a - o).abs() <= tol::LINEAR;
        let out = (mid - a) - z * (mid - a).dot(z);
        through.then(|| out.unit().map(|out| (a, out))).flatten()
    });
    Some((o, n, side))
}

/// A seam's plane, as [`seam_plane`] gives it.
type SeamPlane = (Point3, Vec3, Option<(Point3, Vec3)>);

/// Where an edge of face `f` crosses one of its seams away from the seam's ends and the face's
/// poles, with the two edges. The face's parameters stop at the seam, a period apart on its
/// two sides, so a boundary that runs on over it leaves its loops covering the surface beyond
/// twice or not at all, though they close and its integrals add up. Each edge is solved against
/// the plane the seam lies in ([`seam_plane`]), and each crossing kept that lies on the seam
/// itself; on a surface with no such plane the edge's curve is intersected with the seam's.
/// A vertex of the boundary inside the seam is a crossing where the edges either side of it
/// leave it to either side of the plane ([`side_leaving`]). Crossing the seam's line beyond the
/// seam edge's ends is no fault: the face's cut may run on along another edge it runs twice, off
/// that line, as a band cut along a helix does.
fn seam_crossing(b: &Brep, f: FaceId) -> Option<(EdgeId, EdgeId, Point3)> {
    let seams = own_seams(b, f);
    if seams.is_empty() {
        return None;
    }
    let seam_ids: Vec<EdgeId> = seams.iter().map(|&(s, _)| s).collect();
    let surface = &b.face(f).surface;
    let mut poles: Vec<Point3> = Vec::new();
    let mut edges: Vec<EdgeId> = Vec::new();
    for &lp in &b.face(f).loops {
        for &c in &b.lp(lp).coedges {
            let e = b.coedge(c).edge;
            let edge = b.edge(e);
            if edge.is_degenerate() {
                poles.push(b.vertex(edge.start).point);
            } else if !seam_ids.contains(&e) && !edges.contains(&e) {
                edges.push(e);
            }
        }
    }
    // Each edge's box, a spline's from all its control points, which hold it.
    let mut boxes: Vec<Option<Aabb>> = vec![None; edges.len()];
    let edge_box = |e: EdgeId| {
        let edge = b.edge(e);
        let curve = edge.curve.as_ref().expect("kept above");
        match curve {
            Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_) => {
                let points = match curve {
                    Curve::Nurbs(n) => n.control_points(),
                    _ => curve.spline().expect("a spline").control_points(),
                };
                let mut bb = Aabb::EMPTY;
                for &q in points {
                    bb.add(q);
                }
                bb
            }
            _ => curve.bbox(edge.range.0, edge.range.1),
        }
    };
    for &(s, uv) in &seams {
        let seam = b.edge(s);
        let line = seam.curve.as_ref().expect("a seam has a curve");
        let ends = [seam.start, seam.end];
        let slack = Vec3::new(1.0, 1.0, 1.0) * (b.edge_tolerance(s) + tol::LINEAR);
        let tight = line.bbox(seam.range.0, seam.range.1);
        let near_box = Aabb {
            min: tight.min - slack,
            max: tight.max + slack,
        };
        let mut plane = None;
        for (k, &e) in edges.iter().enumerate() {
            let bb = *boxes[k].get_or_insert_with(|| edge_box(e));
            if !boxes_meet(&bb, &near_box) {
                continue;
            }
            let plane = *plane.get_or_insert_with(|| seam_plane(surface, line, seam.range, uv));
            let edge = b.edge(e);
            let curve = edge.curve.as_ref().expect("kept above");
            let own = [edge.start, edge.end];
            let near = b.edge_tolerance(e) + b.edge_tolerance(s) + tol::LINEAR;
            let at_end = |p: Point3| {
                ends.iter()
                    .chain(&own)
                    .any(|&v| b.vertex(v).point.dist(p) <= b.vertex_tolerance(v))
                    || poles.iter().any(|q| q.dist(p) <= tol::LINEAR)
            };
            let points: Vec<Point3> = match plane {
                Some((o, n, side)) => {
                    plane_crossings(curve, edge.range, (o, n), tol::LINEAR, &near_box)
                        .into_iter()
                        .map(|t| curve.eval(t))
                        .filter(|&p| {
                            let beside = side.is_none_or(|(a, out)| (p - a).dot(out) > tol::LINEAR);
                            if !beside || !in_box(p, &near_box) {
                                return false;
                            }
                            let t = line.project(p, seam.range.0, seam.range.1);
                            t > seam.range.0 && t < seam.range.1 && line.eval(t).dist(p) <= near
                        })
                        .collect()
                }
                None => {
                    // Only pieces of the two whose boxes meet can cross: the edges that end on
                    // the seam meet it in a piece at either end, not along it.
                    let pieces = |c: &Curve, (t0, t1): (f64, f64)| {
                        let mut cuts = vec![t0];
                        cuts.extend(c.breakpoints(t0, t1));
                        cuts.push(t1);
                        cuts.windows(2)
                            .map(|w| ((w[0], w[1]), c.bbox(w[0], w[1])))
                            .collect::<Vec<_>>()
                    };
                    let along = pieces(line, seam.range);
                    let pad = Vec3::new(1.0, 1.0, 1.0) * near;
                    let mut out = Vec::new();
                    for (r, bb) in pieces(curve, edge.range) {
                        let bb = Aabb {
                            min: bb.min - pad,
                            max: bb.max + pad,
                        };
                        for (q, sb) in &along {
                            if boxes_meet(&bb, sb) {
                                out.extend(curve_curve(curve, r, line, *q));
                            }
                        }
                    }
                    out
                }
            };
            if let Some(p) = points.into_iter().find(|&p| !at_end(p)) {
                return Some((e, s, p));
            }
        }
        // A vertex of the boundary inside the seam, its edges leaving it to either side.
        for &lp in &b.face(f).loops {
            let cs = &b.lp(lp).coedges;
            for (k, &into) in cs.iter().enumerate() {
                let out = cs[(k + 1) % cs.len()];
                let v = b.coedge_end(into);
                let point = b.vertex(v).point;
                if ends.contains(&v) || !in_box(point, &near_box) {
                    continue;
                }
                let either = [b.coedge(into).edge, b.coedge(out).edge];
                let plain = |e: &EdgeId| !seam_ids.contains(e) && !b.edge(*e).is_degenerate();
                let within = b.vertex_tolerance(v);
                let off = |w: &VertexId| b.vertex(*w).point.dist(point) > b.vertex_tolerance(*w);
                if !either.iter().all(plain)
                    || poles.iter().any(|q| q.dist(point) <= within)
                    || !ends.iter().all(off)
                {
                    continue;
                }
                let Some((o, n, side)) =
                    *plane.get_or_insert_with(|| seam_plane(surface, line, seam.range, uv))
                else {
                    continue;
                };
                let in_plane = n.dot(point - o).abs() <= within
                    && side.is_none_or(|(a, out)| (point - a).dot(out) > tol::LINEAR);
                if !in_plane {
                    continue;
                }
                let t = line.project(point, seam.range.0, seam.range.1);
                let on = t > seam.range.0
                    && t < seam.range.1
                    && line.eval(t).dist(point) <= within + b.edge_tolerance(s);
                if !on {
                    continue;
                }
                // A coedge leaves the vertex from its start, and comes to it at its end: in its
                // edge's own direction, that is the far end of the range where the two disagree.
                let leaves = |c: CoedgeId, from_start: bool| {
                    let co = b.coedge(c);
                    let edge = b.edge(co.edge);
                    let curve = edge.curve.as_ref().expect("not degenerate");
                    side_leaving(curve, edge.range, co.reversed == from_start, (o, n), within)
                };
                if leaves(into, false) * leaves(out, true) < 0 {
                    return Some((either[1], s, point));
                }
            }
        }
    }
    None
}

/// Two faces beside each other across an empty wedge round an edge more than two faces use, where
/// every interior point of one lies on the other's surface inside it: the wedge has no width, and
/// the faces lie inside the solid, as a union that kept both of two coincident faces leaves them.
/// Faces that touch along the edge part away from it; partners lying on each other bound a sliver.
fn lying_on_each_other(b: &Brep, domains: &Domains, uses: &[CoedgeId]) -> Option<(FaceId, FaceId)> {
    // Faces lying on each other leave the edge the same way, and two analytic surfaces other than
    // planes do only where they are one surface: both are decided without the faces' domains.
    let apart = |c: CoedgeId, n: CoedgeId| {
        let (s, t) = (
            &b.face(b.coedge_face(c)).surface,
            &b.face(b.coedge_face(n)).surface,
        );
        let planes = matches!((s, t), (Surface::Plane(_), Surface::Plane(_)));
        let other =
            analytic(s) && analytic(t) && !planes && !crate::boolean::ssi::same_domain(s, t);
        other
            || into_face(b, c)
                .zip(into_face(b, n))
                .is_some_and(|(x, y)| x.dot(y) <= 0.0)
    };
    let on = |f: FaceId, g: FaceId| {
        let (d, o) = (domains.of(f), domains.of(g));
        let pts = d.interior_points();
        !pts.is_empty()
            && pts.iter().all(|uv| {
                let p = d.surface.eval(uv.x, uv.y);
                signed_distance(&o.surface, p).abs() <= tol::LINEAR
                    && matches!(o.locate(p), Where::Inside(_))
            })
    };
    uses.iter().find_map(|&c| {
        let n = b.beside(c)?;
        let (f, g) = (b.coedge_face(c), b.coedge_face(n));
        (c < n && f != g && !apart(c, n) && (on(f, g) || on(g, f))).then_some((f, g))
    })
}

/// The unit direction in which coedge `c`'s face leaves the middle of its edge, tangent to the
/// surface: left of the coedge in the parameter plane, or right on a reversed face.
fn into_face(b: &Brep, c: CoedgeId) -> Option<Vec3> {
    let co = b.coedge(c);
    let (t0, t1) = b.edge(co.edge).range;
    let (m, h) = (0.5 * (t0 + t1), 1e-4 * (t1 - t0));
    let ts = if co.reversed {
        [m + h, m, m - h]
    } else {
        [m - h, m, m + h]
    };
    let uvs = b.coedge_uvs(c, &ts);
    let face = b.face(b.coedge_face(c));
    let d = uvs[2] - uvs[0];
    let left = if face.reversed {
        Vec2::new(d.y, -d.x)
    } else {
        Vec2::new(-d.y, d.x)
    };
    let (_, su, sv) = face.surface.d1(uvs[1].x, uvs[1].y);
    (su * left.x + sv * left.y).unit()
}

/// The first inner loop of face `f` that the region bounded by its other loops does not hold,
/// tested at a point halfway along the loop's first coedge. A loop that winds once round a period,
/// as each rim of a band round a cylinder, bounds nothing in the parameters, so such a face has no
/// region to test.
fn stray_loop(domains: &Domains, f: FaceId) -> Option<usize> {
    let d = domains.of(f);
    let periods = [d.surface.u_period(), d.surface.v_period()];
    let wraps = d.samples().iter().any(|l| {
        let mut run = [0.0f64; 2];
        for pl in l {
            let (a, z) = (pl[0], pl[pl.len() - 1]);
            run[0] += z.x - a.x;
            run[1] += z.y - a.y;
        }
        (0..2).any(|k| periods[k].is_some_and(|p| run[k].abs() > 0.5 * p))
    });
    if wraps {
        return None;
    }
    (1..d.loops.len()).find(|&li| {
        let pl = &d.samples()[li][0];
        !d.inside_without(pl[pl.len() / 2], li)
    })
}

/// Void shells, with their solids, that a point inside one of their faces finds outside the
/// solid's outer shell.
fn stray_voids(b: &Brep, domains: &Domains) -> Vec<(SolidId, ShellId)> {
    let mut out = Vec::new();
    for s in b.solid_ids() {
        let shells = &b.solid(s).shells;
        let n_outer = b.solid(s).outer;
        if shells.len() <= n_outer {
            continue;
        }
        let outer: Vec<(std::rc::Rc<Domain>, Aabb)> = shells[..n_outer]
            .iter()
            .flat_map(|&sh| b.shell(sh).faces.iter())
            .map(|&f| (domains.of(f), padded_box(measure::face_box(b, f))))
            .collect();
        let faces: Vec<(&Domain, Aabb)> = outer.iter().map(|(d, bb)| (&**d, *bb)).collect();
        for &sh in &shells[n_outer..] {
            let probe = b.shell(sh).faces.iter().find_map(|&f| {
                let d = domains.of(f);
                d.interior_point().map(|uv| d.surface.eval(uv.x, uv.y))
            });
            if probe.is_some_and(|p| classify::contains(&faces, p) == Some(false)) {
                out.push((s, sh));
            }
        }
    }
    out
}

/// The shells, with their solids and whether each is an outer sheet, whose faces enclose volume of
/// the wrong sign: an outer sheet's is positive, a void's negative.
pub(crate) fn turned_shells(ctx: &Ctx, b: &Brep) -> Result<Vec<(SolidId, ShellId, bool)>> {
    turned_shells_but(ctx, b, &IdSet::default())
}

/// [`turned_shells`] of every solid but those of `settled`.
fn turned_shells_but(
    ctx: &Ctx,
    b: &Brep,
    settled: &IdSet<SolidId>,
) -> Result<Vec<(SolidId, ShellId, bool)>> {
    let mut out = Vec::new();
    for s in b.solid_ids().filter(|s| !settled.contains(s)) {
        let solid = b.solid(s);
        for (k, &sh) in solid.shells.iter().enumerate() {
            let outer = k < solid.outer;
            let v = measure::enclosed_volume_sign_in(ctx, b, &b.shell(sh).faces)?;
            if (v > 0.0) != outer {
                out.push((s, sh, outer));
            }
        }
    }
    Ok(out)
}

/// How many edges of a sheet a ray is started from that must cross nothing, and how many of
/// those are then followed through the faces they cross, before the volume integral is left to
/// settle which way the sheet faces.
const RAY_EDGES: usize = 12;
const RAY_CROSSINGS: usize = 4;

/// The least cosine between a ray and the outward normal of each face it starts between.
const LEAVES: f64 = 0.1;

/// Whether solid `s` is one sheet that a ray shows facing outward. The sheet is closed and its
/// faces are joined through partners that run opposite ways, so where its faces meet only along
/// the edges and at the vertices they share, it has an inside and an outside and every face's
/// normal points to the same one: the volume it encloses is positive when one normal points out.
/// Faces that share an edge are searched here for meeting anywhere else, and the caller searches
/// those that share none. `false` wherever any of that is not certain, where an edge-sharing
/// pair is not searched ([`sharers_to_search`]), and for a solid of several shells.
fn faces_outward(b: &Brep, domains: &Domains, cache: &mut PairCache, s: SolidId) -> bool {
    let solid = b.solid(s);
    let &[sh] = solid.shells.as_slice() else {
        return false;
    };
    let faces = &b.shell(sh).faces;
    if solid.outer != 1 || !one_sheet(b, faces) {
        return false;
    }
    // A face off the analytic surfaces is not searched for crossing itself.
    if !faces.iter().all(|&f| analytic(&b.face(f).surface)) {
        return false;
    }
    let Some(sharers) = sharers_to_search(b, faces, cache) else {
        return false;
    };
    if !boundaries_simple(b, faces) {
        return false;
    }
    let boxes: Vec<Aabb> = faces.iter().map(|&f| cache.face_box(b, f)).collect();
    let finite = |bb: &Aabb| (0..3).all(|k| bb.min[k].is_finite() && bb.max[k].is_finite());
    if !boxes.iter().all(finite) {
        return false;
    }
    // An edge of a face that reaches the sheet's own box is likeliest to see nothing.
    let mut order: Vec<usize> = Vec::new();
    for k in 0..3 {
        let least = |i: &usize, j: &usize| boxes[*i].min[k].total_cmp(&boxes[*j].min[k]);
        let most = |i: &usize, j: &usize| boxes[*i].max[k].total_cmp(&boxes[*j].max[k]);
        order.extend((0..faces.len()).min_by(least));
        order.extend((0..faces.len()).max_by(most));
    }
    order.extend(0..faces.len());
    let mut tried: IdSet<EdgeId> = IdSet::default();
    let mut rays: Vec<EdgeRay> = Vec::new();
    let coedges = order
        .iter()
        .flat_map(|&i| b.face(faces[i]).loops.iter())
        .flat_map(|&lp| b.lp(lp).coedges.iter());
    for &c in coedges {
        let e = b.coedge(c).edge;
        if tried.insert(e) {
            rays.extend(ray_off_edge(b, e));
        }
        if rays.len() == RAY_EDGES {
            break;
        }
    }
    let seen = |ray: &EdgeRay, across| side_seen_along(b, domains, faces, &boxes, ray, across);
    let out = rays.iter().any(|ray| seen(ray, false) == Some(true))
        || rays
            .iter()
            .take(RAY_CROSSINGS)
            .find_map(|ray| seen(ray, true))
            == Some(true);
    out && sharers_apart(b, faces, &boxes, cache, &sharers)
}

/// Whether face `f` turns the same way at every corner it has at vertex `v`, by more than a
/// thousandth of a radian: its inside there spans less than a half turn. `false` at a pole.
fn convex_at(b: &Brep, f: FaceId, v: VertexId) -> bool {
    convex_at_corners(b, f, v, corners_at(b, f, v))
}

/// [`convex_at`], given the face's corners at the vertex, [`corners_at`].
fn convex_at_corners(
    b: &Brep,
    f: FaceId,
    v: VertexId,
    corners_here: Vec<(CoedgeId, CoedgeId)>,
) -> bool {
    let face = b.face(f);
    let uv = crate::measure::face_params(b, f, b.vertex(v).point);
    let Some(n) = face.surface.normal(uv.x, uv.y).unit() else {
        return false;
    };
    let n = if face.reversed { -n } else { n };
    // The unit direction of coedge `c` where it ends, or where it starts.
    let heading = |c: CoedgeId, at_end: bool| -> Option<Vec3> {
        let co = b.coedge(c);
        let edge = b.edge(co.edge);
        let t = if at_end != co.reversed {
            edge.range.1
        } else {
            edge.range.0
        };
        let d = edge.curve.as_ref()?.d1(t).1.unit()?;
        Some(if co.reversed { -d } else { d })
    };
    let mut corners = 0;
    for (c, next) in corners_here {
        let (Some(d_in), Some(d_out)) = (heading(c, true), heading(next, false)) else {
            return false;
        };
        if d_in.cross(d_out).dot(n) <= 1e-3 {
            return false;
        }
        corners += 1;
    }
    corners > 0
}

/// Face `f`'s corners at vertex `v`: each coedge ending there, loop by loop, with the one after it.
fn corners_at(b: &Brep, f: FaceId, v: VertexId) -> Vec<(CoedgeId, CoedgeId)> {
    let mut out = Vec::new();
    for &lp in &b.face(f).loops {
        let cs = &b.lp(lp).coedges;
        for (k, &c) in cs.iter().enumerate() {
            if b.coedge_end(c) == v {
                out.push((c, cs[(k + 1) % cs.len()]));
            }
        }
    }
    out
}

/// What the curves two faces' surfaces meet in tell of a crossing no edge shows.
enum Hidden {
    /// Not every curve the surfaces meet in is known.
    Unknown,
    /// No stretch of any of them lies inside both faces.
    Clear,
    /// The faces pass through each other along a curve through this point.
    At(Point3),
}

/// Whether faces `fa` and `fb` pass through each other along a curve that no edge of either
/// reaches, given that no edge of one meets the other face away from the vertices `va` and `vb`
/// they share: a closed curve inside both, or one that runs from one shared vertex to another.
/// The curves the two surfaces meet in are cut at the shared vertices on them; a stretch between
/// two cuts, or out to the curve's end, lies inside both faces whole or not at all, since it could
/// leave either only across an edge, so its middle is located in both. Curves the surfaces only
/// touch along are left out: there they do not pass through each other. `edges` are the edges
/// the two share: a stretch whose middle lies on one is that edge, and where the surfaces cut
/// across each other at an end of one, a stretch out of it is that edge or the edge carried on
/// past its end, which a face whose corner there is convex does not hold. Neither is located.
fn hidden_crossing(
    b: &Brep,
    (fa, fb): (FaceId, FaceId),
    (va, vb): (&[VertexId], &[VertexId]),
    edges: &[EdgeId],
    cache: &mut PairCache,
) -> Hidden {
    use crate::boolean::ssi::Ssi;
    let (sa, sb) = (&b.face(fa).surface, &b.face(fb).surface);
    if !(analytic(sa) && analytic(sb)) {
        return Hidden::Unknown;
    }
    let (ba, bb) = (cache.face_box(b, fa), cache.face_box(b, fb));
    if !boxes_meet(&ba, &bb) {
        return Hidden::Clear;
    }
    let Some(met) = cache.curves(b, sa, sb) else {
        return Hidden::Unknown;
    };
    let Ssi::Curves { curves, .. } = &*met else {
        return Hidden::Clear;
    };
    let ends: Vec<VertexId> = edges
        .iter()
        .flat_map(|&e| [b.edge(e).start, b.edge(e).end])
        .collect();
    // Whether `p` lies on an edge the two share: the stretch through it is that edge.
    let on_shared = |p: Point3| {
        edges.iter().any(|&e| {
            let edge = b.edge(e);
            let on = |c: &Curve| curve_distance(c, edge.range, p).0 <= b.edge_tolerance(e);
            edge.curve.as_ref().is_some_and(on)
        })
    };
    let shared = shared_vertices(va, vb);
    let outward = |f: FaceId, p: Point3| {
        let face = b.face(f);
        let uv = crate::measure::face_params(b, f, p);
        face.surface.normal(uv.x, uv.y)
    };
    for c in curves.iter().filter(|c| !c.tangent) {
        let (t0, t1) = c.range;
        // Each shared vertex on the curve, and whether no stretch out of it need be located.
        let mut cuts: Vec<(f64, bool)> = Vec::new();
        for &v in &shared {
            let p = b.vertex(v).point;
            let (d, t) = curve_distance(&c.curve, c.range, p);
            if d > b.vertex_tolerance(v) {
                continue;
            }
            let across = outward(fa, p).cross(outward(fb, p)).norm() > tol::TANGENT;
            let shut = across
                && ends.contains(&v)
                && (cache.convex_at(b, fa, v) || cache.convex_at(b, fb, v));
            cuts.push((t, shut));
        }
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut spans: Vec<(f64, f64, bool)> = Vec::new();
        for w in cuts.windows(2) {
            spans.push((w[0].0, w[1].0, w[0].1 || w[1].1));
        }
        match (cuts.first(), cuts.last()) {
            (Some(&first), Some(&last)) if c.closed => {
                spans.push((last.0, first.0 + (t1 - t0), first.1 || last.1));
            }
            (Some(&first), Some(&last)) => {
                spans.push((t0, first.0, first.1));
                spans.push((last.0, t1, last.1));
            }
            _ => spans.push((t0, t1, false)),
        }
        for (from, to, shut) in spans {
            if shut || to - from <= 1e-12 * (1.0 + to.abs()) {
                continue;
            }
            let mid = 0.5 * (from + to);
            let p = c.curve.eval(if mid > t1 { mid - (t1 - t0) } else { mid });
            if !(in_box(p, &ba) && in_box(p, &bb)) || on_shared(p) {
                continue;
            }
            let mut inside = |f: FaceId| {
                let dom = cache
                    .domains
                    .entry(f)
                    .or_insert_with(|| std::rc::Rc::new(face_domain(b, f)));
                matches!(dom.locate(p), Where::Inside(_))
            };
            if inside(fa) && inside(fb) {
                return Hidden::At(p);
            }
        }
    }
    Hidden::Clear
}

/// The vertices of both lists, sorted and each once: the same set however it is found, so where
/// one list is sorted the other is searched in it by halves.
fn shared_vertices(va: &[VertexId], vb: &[VertexId]) -> Vec<VertexId> {
    let mut shared: Vec<VertexId> = if va.len() >= vb.len() && va.is_sorted() {
        vb.iter()
            .copied()
            .filter(|v| va.binary_search(v).is_ok())
            .collect()
    } else if vb.is_sorted() {
        va.iter()
            .copied()
            .filter(|v| vb.binary_search(v).is_ok())
            .collect()
    } else {
        va.iter().copied().filter(|v| vb.contains(v)).collect()
    };
    shared.sort();
    shared.dedup();
    shared
}

/// Whether edge `e`'s curve is certain not to cross itself over the edge's range. A line is; a
/// circle or an ellipse over no more than a turn is. A spline is where it runs one way along its
/// chord, each span's control points stepping forward along it, or turns one way about an axis
/// through the middle of its control points for no more than a turn, each span's control points
/// and their steps turning that way: the curve's point lies among a span's control points and
/// its direction among their steps. An intersection curve is judged by the spline it is kept as.
fn edge_is_simple(b: &Brep, e: EdgeId) -> bool {
    let edge = b.edge(e);
    edge.curve
        .as_ref()
        .is_none_or(|c| curve_is_simple(c, edge.range))
}

/// [`edge_is_simple`] of a curve over a range.
fn curve_is_simple(curve: &Curve, (t0, t1): (f64, f64)) -> bool {
    let sp = match curve {
        Curve::Line(_) => return true,
        Curve::Circle(_) | Curve::Ellipse(_) => {
            return t1 - t0 <= std::f64::consts::TAU * (1.0 + 1e-12);
        }
        Curve::BSpline(sp) => sp,
        Curve::Intersection(ic) => &ic.approx,
        Curve::Nurbs(_) => return false,
    };
    let (p, knots, ctrl) = (sp.degree(), sp.knots(), sp.control_points());
    let (d0, d1) = sp.domain();
    if t0 < d0 - 1e-12 || t1 > d1 + 1e-12 || ctrl.len() + p + 1 != knots.len() {
        return false;
    }
    // Each span the range reaches, by the indices of the control points that shape it.
    let spans: Vec<(usize, usize)> = (p..ctrl.len())
        .filter(|&k| knots[k] < knots[k + 1] && knots[k] < t1 && knots[k + 1] > t0)
        .map(|k| (k - p, k))
        .collect();
    let steps = |&(lo, hi): &(usize, usize)| (lo..hi).map(|i| ctrl[i + 1] - ctrl[i]);
    let chord = sp.eval(t1) - sp.eval(t0);
    let forward =
        |s: &(usize, usize)| steps(s).all(|d| d.dot(chord) > 1e-9 * d.norm() * chord.norm());
    if chord.norm() > tol::LINEAR && spans.iter().all(forward) {
        return true;
    }
    let used: Vec<Vec3> = spans
        .iter()
        .flat_map(|&(lo, hi)| (lo..=hi).map(|i| ctrl[i]))
        .collect();
    if used.is_empty() {
        return false;
    }
    let o = used.iter().fold(Vec3::ZERO, |a, &q| a + q) * (1.0 / used.len() as f64);
    let about = used
        .windows(2)
        .fold(Vec3::ZERO, |a, w| a + (w[0] - o).cross(w[1] - o));
    let Some(axis) = about.unit() else {
        return false;
    };
    let turning = |s: &(usize, usize)| {
        let (lo, hi) = *s;
        (lo..=hi).all(|m| {
            let r = ctrl[m] - o;
            steps(s).all(|d| r.cross(d).dot(axis) > 1e-9 * r.norm() * d.norm())
        })
    };
    if !spans.iter().all(turning) {
        return false;
    }
    // How far round the axis it goes, by steps each less than a half turn.
    let n = 8 * spans.len();
    let at = |i: usize| {
        let r = sp.eval(t0 + (t1 - t0) * i as f64 / n as f64) - o;
        r - axis * r.dot(axis)
    };
    let mut turned = 0.0;
    for i in 0..n {
        let (r, q) = (at(i), at(i + 1));
        let step = r.cross(q).dot(axis).atan2(r.dot(q));
        if step.is_nan() || step <= 0.0 {
            return false;
        }
        turned += step;
    }
    turned <= std::f64::consts::TAU * (1.0 + 1e-9)
}

/// Whether no face of `faces`, a sheet every edge of which two coedges use, has a boundary that
/// crosses itself, so far as the search of faces that share an edge does not show it. Two edges
/// of a face that cross are shown there when some other face uses one and not the other: the
/// other edge then meets that face on its boundary. That leaves an edge crossing itself, and two
/// edges the same other face uses, or the face itself along a seam: each such edge must be
/// [`edge_is_simple`], and each such pair whose boxes meet must be two stretches of one curve that
/// does not cross itself over both, or lines, circles and ellipses, which are intersected.
/// A face on an analytic surface whose boundary does not cross itself covers no part of the
/// surface twice: the surfaces fold onto themselves only at a cone's apex, a sphere's poles and
/// the points where a torus that reaches its axis meets it, where a face can touch itself and not
/// pass through.
fn boundaries_simple(b: &Brep, faces: &[FaceId]) -> bool {
    let plain = |c: &Curve| matches!(c, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_));
    let mut simple: IdSet<EdgeId> = IdSet::default();
    for &f in faces {
        let mut by_other: IdMap<Option<FaceId>, Vec<EdgeId>> = IdMap::default();
        for (_, e) in face_edges(b, f) {
            if b.edge(e).curve.is_none() {
                continue;
            }
            if !simple.contains(&e) && !edge_is_simple(b, e) {
                return false;
            }
            simple.insert(e);
            let other = b
                .edge_uses(e)
                .iter()
                .map(|&c| b.coedge_face(c))
                .find(|&g| g != f);
            let group = by_other.entry(other).or_default();
            if !group.contains(&e) {
                group.push(e);
            }
        }
        for group in by_other.values() {
            for (k, &e1) in group.iter().enumerate() {
                for &e2 in &group[k + 1..] {
                    let (x, y) = (b.edge(e1), b.edge(e2));
                    let (Some(c1), Some(c2)) = (&x.curve, &y.curve) else {
                        continue;
                    };
                    let boxed = |c: &Curve, r: (f64, f64)| padded_box(c.bbox(r.0, r.1));
                    if !boxes_meet(&boxed(c1, x.range), &boxed(c2, y.range)) {
                        continue;
                    }
                    // Two stretches of one curve that does not cross itself over both.
                    let (lo, hi) = (x.range.0.min(y.range.0), x.range.1.max(y.range.1));
                    let apart = x.range.1 <= y.range.0 || y.range.1 <= x.range.0;
                    if c1 == c2 && apart && curve_is_simple(c1, (lo, hi)) {
                        continue;
                    }
                    if !(plain(c1) && plain(c2)) {
                        return false;
                    }
                    let common: Vec<VertexId> = [x.start, x.end]
                        .into_iter()
                        .filter(|v| *v == y.start || *v == y.end)
                        .collect();
                    let at_common = |p: &Point3| {
                        common
                            .iter()
                            .any(|&v| b.vertex(v).point.dist(*p) <= b.vertex_tolerance(v))
                    };
                    if !curve_curve(c1, x.range, c2, y.range).iter().all(at_common) {
                        return false;
                    }
                }
            }
        }
    }
    true
}

/// A coedge's place in its face, loop and coedge, with its edge.
type PlacedEdge = ((usize, usize), EdgeId);

/// Each coedge of face `f` by its place, with its edge.
fn face_edges(b: &Brep, f: FaceId) -> Vec<PlacedEdge> {
    let mut out = Vec::new();
    for (li, &lp) in b.face(f).loops.iter().enumerate() {
        for (ci, &c) in b.lp(lp).coedges.iter().enumerate() {
            out.push(((li, ci), b.coedge(c).edge));
        }
    }
    out
}

/// The places of the coedges of `mine`, in order, whose edges are among `theirs`, sorted.
fn shared_places(mine: &[PlacedEdge], theirs: &[EdgeId]) -> Vec<(usize, usize)> {
    mine.iter()
        .filter(|(_, e)| theirs.binary_search(e).is_ok())
        .map(|(at, _)| *at)
        .collect()
}

/// [`shared_places`] of a face's coedges, from `at`, the places of each of its edges: the places
/// of each edge of `theirs`, sorted, which are each once in `at`.
fn shared_places_at(
    at: &IdMap<EdgeId, Vec<(usize, usize)>>,
    theirs: &[EdgeId],
) -> Vec<(usize, usize)> {
    let mut found: Vec<(usize, usize)> = Vec::new();
    for (k, e) in theirs.iter().enumerate() {
        if k > 0 && theirs[k - 1] == *e {
            continue;
        }
        found.extend(at.get(e).into_iter().flatten().copied());
    }
    found.sort_unstable();
    found
}

/// The pairs of `faces` that share an edge and are not yet recorded, in both faces' memos, as
/// meeting nowhere else, each with a hash of the places of their shared edges in the two: the
/// record holds while both keep their geometry and share the same edges. `None` where such a pair
/// has a face off the analytic surfaces, or surfaces whose curves of intersection no closed form
/// gives outright: searching it costs what the volume integral does, so the sheet is left to the
/// integral.
fn sharers_to_search(
    b: &Brep,
    faces: &[FaceId],
    cache: &mut PairCache,
) -> Option<Vec<(FaceId, FaceId, u64)>> {
    use std::hash::Hash;
    let own: IdSet<FaceId> = faces.iter().copied().collect();
    let edges: IdMap<FaceId, Vec<PlacedEdge>> =
        faces.iter().map(|&f| (f, face_edges(b, f))).collect();
    // Each face's edges sorted, to ask whether it has one by a binary search.
    let sorted: IdMap<FaceId, Vec<EdgeId>> = edges
        .iter()
        .map(|(&f, placed)| {
            let mut es: Vec<EdgeId> = placed.iter().map(|&(_, e)| e).collect();
            es.sort_unstable();
            (f, es)
        })
        .collect();
    // The places of each edge of a face of many coedges, which a face of few looks up there:
    // every place of an edge of the few, sorted, is the places of the many's coedges, in order,
    // whose edges the few has.
    let mut places_of: IdMap<FaceId, IdMap<EdgeId, Vec<(usize, usize)>>> = IdMap::default();
    let mut seen: IdSet<(FaceId, FaceId)> = IdSet::default();
    let mut out = Vec::new();
    for &f in faces {
        for &(_, e) in &edges[&f] {
            for &c in b.edge_uses(e) {
                let g = b.coedge_face(c);
                if f >= g || !own.contains(&g) || !seen.insert((f, g)) {
                    continue;
                }
                let (mf, mg) = (b.memo(f), b.memo(g));
                let mut places = |x: FaceId, y: FaceId| {
                    let (mine, theirs) = (&edges[&x], &sorted[&y]);
                    if mine.len() <= 32 || 4 * theirs.len() > mine.len() {
                        return shared_places(mine, theirs);
                    }
                    let at = places_of.entry(x).or_insert_with(|| {
                        let mut at: IdMap<EdgeId, Vec<(usize, usize)>> = IdMap::default();
                        for &(place, e) in mine {
                            at.entry(e).or_default().push(place);
                        }
                        at
                    });
                    shared_places_at(at, theirs)
                };
                let mut hasher = std::collections::hash_map::DefaultHasher::new();
                if mf.id <= mg.id {
                    (places(f, g), places(g, f)).hash(&mut hasher);
                } else {
                    (places(g, f), places(f, g)).hash(&mut hasher);
                }
                let shared = hasher.finish();
                if mf.id != mg.id && mf.beside.lock().is_ok_and(|s| s.contains(&(mg.id, shared))) {
                    continue;
                }
                let (sf, sg) = (&b.face(f).surface, &b.face(g).surface);
                // Two planes meet in a line, or are one plane: nothing to ask.
                let planes = matches!((sf, sg), (Surface::Plane(_), Surface::Plane(_)));
                let known =
                    planes || (analytic(sf) && analytic(sg) && cache.curves(b, sf, sg).is_some());
                if !known {
                    return None;
                }
                out.push((f, g, shared));
            }
        }
    }
    Some(out)
}

/// Whether no pair of `pairs`, faces that share an edge, meets anywhere but along the edges and
/// at the vertices the two share: no other edge of either meets the other face, and they do not
/// cross along a curve out of a vertex they share, by the tests the search for crossings makes
/// of faces that share no edge. Each pair found so is recorded in both faces' memos.
fn sharers_apart(
    b: &Brep,
    faces: &[FaceId],
    boxes: &[Aabb],
    cache: &mut PairCache,
    pairs: &[(FaceId, FaceId, u64)],
) -> bool {
    let index: IdMap<FaceId, usize> = faces.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let mut held: IdMap<FaceId, (Vec<EdgeId>, Vec<VertexId>)> = IdMap::default();
    for &(f, g, _) in pairs {
        for x in [f, g] {
            held.entry(x).or_insert_with(|| {
                let mut edges: Vec<EdgeId> = face_edges(b, x).into_iter().map(|(_, e)| e).collect();
                edges.sort();
                edges.dedup();
                let ends = |&e: &EdgeId| [b.edge(e).start, b.edge(e).end];
                // Each read only as a set: sorted, each once, to be searched by halves.
                let mut vertices: Vec<VertexId> = edges.iter().flat_map(ends).collect();
                vertices.sort();
                vertices.dedup();
                (edges, vertices)
            });
        }
    }
    // A tree over the boxes of each face of many edges, where every edge has a finite one.
    let mut trees: IdMap<FaceId, Option<Bvh>> = IdMap::default();
    for &(f, g, shared) in pairs {
        let ((ef, vf), (eg, vg)) = (&held[&f], &held[&g]);
        // The edges of both, sorted and each once as both lists are: the shorter list's edges
        // that the longer one holds.
        let (few, many) = if ef.len() <= eg.len() {
            (ef, eg)
        } else {
            (eg, ef)
        };
        let both: Vec<EdgeId> = few
            .iter()
            .copied()
            .filter(|e| many.binary_search(e).is_ok())
            .collect();
        let record = || {
            let (mf, mg) = (b.memo(f), b.memo(g));
            if mf.id != mg.id {
                for (m, other) in [(mf, mg.id), (mg, mf.id)] {
                    if let Ok(mut s) = m.beside.lock() {
                        s.insert((other, shared));
                    }
                }
            }
        };
        if flat_beside(b, (ef, &b.face(g).surface), &both)
            || flat_beside(b, (eg, &b.face(f).surface), &both)
        {
            record();
            continue;
        }
        for (x, y, mine, own) in [(f, g, ef, vg), (g, f, eg, vf)] {
            let bound = boxes[index[&y]];
            // A face of many edges searches only those whose boxes the tree finds meeting the
            // other face's: every box that meets it, in the order of `mine`. Which are met is
            // the same in any order, and each meeting is kept by its edge and face alone.
            let near: Option<Vec<usize>> = (mine.len() > 64)
                .then(|| {
                    trees
                        .entry(x)
                        .or_insert_with(|| {
                            let boxed: Option<Vec<Aabb>> =
                                mine.iter().map(|&e| cache.edge_box(b, e)).collect();
                            let finite = |bb: &Aabb| {
                                (0..3).all(|k| bb.min[k].is_finite() && bb.max[k].is_finite())
                            };
                            boxed.filter(|bs| bs.iter().all(finite)).map(Bvh::of_boxes)
                        })
                        .as_ref()
                        .map(|tree| {
                            let mut found = Vec::new();
                            tree.query(&bound, &mut found);
                            found.sort_unstable();
                            found
                        })
                })
                .flatten();
            let candidates: &mut dyn Iterator<Item = EdgeId> = match &near {
                Some(found) => &mut found.iter().map(|&i| mine[i]),
                None => &mut mine.iter().copied(),
            };
            for e in candidates.filter(|e| !both.contains(e)) {
                if !cache
                    .edge_box(b, e)
                    .is_some_and(|eb| boxes_meet(&eb, &bound))
                {
                    continue;
                }
                let met = match cache.meetings.get(&(e, y)) {
                    Some(&m) => m,
                    None => {
                        let m = edge_meets_face(b, e, y, &bound, own, cache);
                        cache.meetings.insert((e, y), m);
                        m
                    }
                };
                if met.is_some() {
                    return false;
                }
            }
        }
        // A crossing no edge shows: a closed curve inside both, or one out of a shared vertex.
        if !matches!(
            hidden_crossing(b, (f, g), (vf, vg), &both, cache),
            Hidden::Clear
        ) {
            return false;
        }
        record();
    }
    true
}

/// Whether a flat face with the straight edges `edges` lies to one side of the plane `other`
/// but for the edges `shared`, which it shares with a face in that plane: every other vertex of
/// it stands off the plane, all to one side. The face lies among its vertices, so it meets the
/// plane only where those on the plane span, and there only along its own edges, the shared ones.
fn flat_beside(b: &Brep, (edges, other): (&[EdgeId], &Surface), shared: &[EdgeId]) -> bool {
    let Surface::Plane(plane) = other else {
        return false;
    };
    let straight = |e: &EdgeId| matches!(b.edge(*e).curve, Some(Curve::Line(_)));
    if !edges.iter().all(straight) {
        return false;
    }
    let on = |v: VertexId| {
        shared
            .iter()
            .any(|&e| b.edge(e).start == v || b.edge(e).end == v)
    };
    let mut side = 0.0;
    for &e in edges {
        for v in [b.edge(e).start, b.edge(e).end] {
            if on(v) {
                continue;
            }
            let off = (b.vertex(v).point - plane.frame.origin).dot(plane.frame.z);
            if off.abs() <= 10.0 * b.vertex_tolerance(v) || off * side < 0.0 {
                return false;
            }
            side = off;
        }
    }
    true
}

/// Whether every face of `faces` is reached from the first through coedges' partners, and no
/// edge of theirs is used by more than two coedges: a sheet that touches itself along an edge has
/// two sheets of faces there, which the pairing alone keeps from passing through each other.
fn one_sheet(b: &Brep, faces: &[FaceId]) -> bool {
    let Some(&first) = faces.first() else {
        return false;
    };
    let mut seen: IdSet<FaceId> = IdSet::from_iter([first]);
    let mut stack = vec![first];
    while let Some(f) = stack.pop() {
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.coedge(c).edge;
                if !b.edge(e).is_degenerate() && b.edge_uses(e).len() != 2 {
                    return false;
                }
                if let Some(p) = b.partner(c) {
                    let g = b.coedge_face(p);
                    if seen.insert(g) {
                        stack.push(g);
                    }
                }
            }
        }
    }
    seen.len() == faces.len() && faces.iter().all(|f| seen.contains(f))
}

/// A ray from the middle of an edge, and the two faces the edge lies between: one face twice
/// along a seam.
struct EdgeRay {
    from: Point3,
    along: Vec3,
    between: [FaceId; 2],
}

/// The ray from the middle of edge `e` along the sum of its two faces' outward normals there: it
/// leaves on the outward side of both, so a point just along it is outside the material the two
/// bound between them, whether the edge is convex or concave. `None` for an edge not used
/// exactly twice, one kept with a local tolerance, one of a face whose crossings with a line are
/// not known, and one whose faces fold back on each other so that no ray leaves both.
fn ray_off_edge(b: &Brep, e: EdgeId) -> Option<EdgeRay> {
    let edge = b.edge(e);
    let curve = edge.curve.as_ref()?;
    let &[c0, c1] = b.edge_uses(e) else {
        return None;
    };
    if b.edge_tolerance(e) > tol::LINEAR {
        return None;
    }
    let from = curve.eval(0.5 * (edge.range.0 + edge.range.1));
    let outward = |c: CoedgeId| -> Option<Vec3> {
        let face = b.face(b.coedge_face(c));
        if !line_crossings_known(&face.surface) {
            return None;
        }
        let uv = crate::measure::face_params(b, b.coedge_face(c), from);
        if face.surface.eval(uv.x, uv.y).dist(from) > tol::LINEAR {
            return None;
        }
        let n = face.surface.normal(uv.x, uv.y).unit()?;
        Some(if face.reversed { -n } else { n })
    };
    let (n0, n1) = (outward(c0)?, outward(c1)?);
    let along = (n0 + n1).unit()?;
    (along.dot(n0) >= LEAVES && along.dot(n1) >= LEAVES).then_some(EdgeRay {
        from,
        along,
        between: [b.coedge_face(c0), b.coedge_face(c1)],
    })
}

/// Whether `ray` leaves the closed sheet `faces` to its outside. Just along the ray from its
/// start, the sheet winds round the point once for each face the ray then leaves the material
/// through, less once for each it enters through, and round a point outside it winds no times.
/// `Some(false)` where it winds once the other way, so the start's normals point in, and `None`
/// where the ray decides nothing: it passes the box of a face whose crossings with a line are not
/// known, crosses a surface no closed form gives the foot on, meets a face on its boundary or at
/// a tangent, or a face other than the start's two lies on the start. Unless `across`, a ray that
/// meets any face's surface inside the face's box decides nothing either, and no face's domain
/// is built.
fn side_seen_along(
    b: &Brep,
    domains: &Domains,
    faces: &[FaceId],
    boxes: &[Aabb],
    ray: &EdgeRay,
    across: bool,
) -> Option<bool> {
    let (p, d) = (ray.from, ray.along);
    let passed: Vec<(FaceId, f64, f64)> = faces
        .iter()
        .zip(boxes)
        .filter_map(|(&f, bb)| classify::ray_box(p, d, bb).map(|(lo, hi)| (f, lo, hi)))
        .collect();
    let known = |&(f, _, _): &(FaceId, f64, f64)| line_crossings_known(&b.face(f).surface);
    if !passed.iter().all(known) {
        return None;
    }
    let (mut winds, mut at_start) = (0i64, 0usize);
    for (f, lo, hi) in passed {
        let surface = &b.face(f).surface;
        let range = (-10.0 * tol::LINEAR, hi.max(0.0) + tol::LINEAR);
        for t in line_crossings(surface, p, d, range)? {
            if !t.is_finite() {
                return None;
            }
            if t.abs() <= tol::LINEAR {
                if !ray.between.contains(&f) {
                    return None;
                }
                at_start += 1;
                continue;
            }
            if t < 0.0 || t < lo - tol::LINEAR || t > hi + tol::LINEAR {
                continue;
            }
            // Only a closed form's foot is certain to be the crossing's own.
            if !across || !ray_surface_is_closed_form(surface) {
                return None;
            }
            let dom = domains.of(f);
            match dom.locate(p + d * t) {
                Where::Outside => {}
                Where::Boundary => return None,
                Where::Inside(at) => {
                    let through = dom.outward(at).dot(d);
                    if through.is_nan() || through.abs() < tol::TANGENT {
                        return None;
                    }
                    winds += if through > 0.0 { 1 } else { -1 };
                }
            }
        }
    }
    let started = if ray.between[0] == ray.between[1] {
        1
    } else {
        2
    };
    match (at_start == started, winds) {
        (true, 0) => Some(true),
        (true, -1) => Some(false),
        _ => None,
    }
}

fn shell_domains(b: &Brep, shells: &[ShellId]) -> Vec<Vec<(Domain, Aabb)>> {
    shells
        .iter()
        .map(|&sh| {
            b.shell(sh)
                .faces
                .iter()
                .map(|&f| (face_domain(b, f), padded_box(measure::face_box(b, f))))
                .collect()
        })
        .collect()
}

fn face_point(b: &Brep, f: FaceId) -> Option<Point3> {
    let d = face_domain(b, f);
    d.interior_point().map(|uv| d.surface.eval(uv.x, uv.y))
}

/// For each void shell of solid `s`, the outer sheet it lies inside, as an index into its outer
/// shells: found by a point inside one of its faces, the first sheet where that is not found.
pub(crate) fn void_hosts(b: &Brep, s: SolidId) -> Vec<usize> {
    let solid = b.solid(s);
    let (outer, voids) = solid.shells.split_at(solid.outer);
    let sheets = shell_domains(b, outer);
    voids
        .iter()
        .map(|&sh| {
            let probe = b.shell(sh).faces.iter().find_map(|&f| face_point(b, f));
            let inside = |k: &usize| {
                let faces: Vec<(&Domain, Aabb)> =
                    sheets[*k].iter().map(|(d, bb)| (d, *bb)).collect();
                probe.is_some_and(|p| classify::contains(&faces, p) == Some(true))
            };
            (0..outer.len()).find(inside).unwrap_or(0)
        })
        .collect()
}

/// For each of `voids`, the shell of `outer` it lies inside, as an index into `outer`: found by a
/// point inside each of its faces in turn, until one lies surely inside an outer shell. An error
/// for a void that no face point places.
pub(crate) fn settled_void_hosts(
    b: &Brep,
    outer: &[ShellId],
    voids: &[ShellId],
) -> Result<Vec<usize>> {
    let domains = shell_domains(b, outer);
    let sheets: Vec<Vec<_>> = domains
        .iter()
        .map(|sheet| sheet.iter().map(|(d, bb)| (d, *bb)).collect())
        .collect();
    voids
        .iter()
        .map(|&sh| {
            b.shell(sh)
                .faces
                .iter()
                .filter_map(|&f| face_point(b, f))
                .find_map(|p| {
                    sheets
                        .iter()
                        .position(|sheet| classify::contains(sheet, p) == Some(true))
                })
                .ok_or_else(|| {
                    Error::Numerical(format!(
                        "could not tell which outer shell holds void shell {}",
                        sh.index()
                    ))
                })
        })
        .collect()
}

/// Pairs of solids whose faces do not meet but one of which lies inside the other, found by a
/// point inside a face of the first.
fn nested(b: &Brep, domains: &Domains) -> Vec<(SolidId, SolidId)> {
    let solids: Vec<SolidId> = b.solid_ids().collect();
    if solids.len() < 2 {
        return Vec::new();
    }
    let parts: Vec<Vec<(FaceId, Aabb)>> = solids
        .iter()
        .map(|&s| {
            b.solid_faces(s)
                .into_iter()
                .map(|f| (f, padded_box(measure::face_box(b, f))))
                .collect()
        })
        .collect();
    let boxes: Vec<Aabb> = parts
        .iter()
        .map(|fs| {
            fs.iter().fold(Aabb::EMPTY, |mut acc, (_, bb)| {
                acc.union(bb);
                acc
            })
        })
        .collect();
    let mut out = Vec::new();
    for (i, inner) in parts.iter().enumerate() {
        let Some(probe) = inner.iter().find_map(|&(f, _)| {
            let d = domains.of(f);
            d.interior_point().map(|uv| d.surface.eval(uv.x, uv.y))
        }) else {
            continue;
        };
        for (j, outer) in parts.iter().enumerate() {
            if i == j || !in_box(probe, &boxes[j]) {
                continue;
            }
            let held: Vec<(std::rc::Rc<Domain>, Aabb)> =
                outer.iter().map(|&(f, bb)| (domains.of(f), bb)).collect();
            let faces: Vec<(&Domain, Aabb)> = held.iter().map(|(d, bb)| (&**d, *bb)).collect();
            if classify::contains(&faces, probe) == Some(true) {
                out.push((solids[i], solids[j]));
            }
        }
    }
    out
}

/// A point where two faces that share no edge meet, away from any vertex they share: the solid
/// passes through itself there, or touches itself.
struct Crossing {
    a: FaceId,
    b: FaceId,
    at: Point3,
    /// The faces pass through each other along a curve through `at` that no edge of either
    /// reaches: their boundaries tell nothing of how deep.
    through: bool,
}

fn padded_box(bb: Aabb) -> Aabb {
    let pad = Vec3::new(tol::LINEAR, tol::LINEAR, tol::LINEAR);
    Aabb {
        min: bb.min - pad,
        max: bb.max + pad,
    }
}

fn boxes_meet(a: &Aabb, b: &Aabb) -> bool {
    (0..3).all(|k| a.min[k] <= b.max[k] && b.min[k] <= a.max[k])
}

fn in_box(p: Point3, bb: &Aabb) -> bool {
    (0..3).all(|k| p[k] >= bb.min[k] && p[k] <= bb.max[k])
}

/// An edge's crossings of a face's spline surface over a stretch: the bits of the stretch's ends,
/// the face, and the crossings.
type SplineHits = ((u64, u64), FaceId, Hits);

/// What the pair tests of one check share: each face's domain, built when a point is first
/// located in it, each edge's box and its boxes over stretches, and each edge's meeting with each
/// face.
#[derive(Default)]
struct PairCache {
    /// The curves each two surfaces asked of meet in, within [`PairCache::reach`]; `None` where
    /// no closed form gives them all.
    met: Vec<(
        Surface,
        Surface,
        Option<std::rc::Rc<crate::boolean::ssi::Ssi>>,
    )>,
    /// The places in `met` of the pairs by their surfaces' [`equal_key`]s, the lesser first.
    met_at: IdMap<([u64; 4], [u64; 4]), Vec<usize>>,
    reach: Option<Aabb>,
    /// The corners of each face of many loops asked of, by vertex, as [`corners_at`] gives them.
    corners: IdMap<FaceId, IdMap<VertexId, Vec<(CoedgeId, CoedgeId)>>>,
    domains: IdMap<FaceId, std::rc::Rc<Domain>>,
    face_boxes: IdMap<FaceId, Aabb>,
    edge_boxes: IdMap<EdgeId, Aabb>,
    curve_boxes: IdMap<EdgeId, CurveBoxes>,
    meetings: IdMap<(EdgeId, FaceId), Option<Point3>>,
    /// Where each edge, over a stretch given by the bits of its ends, meets the spline surface of
    /// a face it was tested against, by that face. Faces on one spline surface, as a freeform top
    /// a cut has parted is, ask the same of an edge: their surfaces equal to the last bit, the
    /// search finds the same crossings for each (see [`NurbsSurface::same_bits`]).
    spline_hits: IdMap<EdgeId, Vec<SplineHits>>,
}

impl PairCache {
    /// The curves surfaces `sa` and `sb` meet in, worked out once for every pair of faces on them:
    /// within a box that holds every face of `b`, so that no curve that reaches a face is cut
    /// short of it.
    fn curves(
        &mut self,
        b: &Brep,
        sa: &Surface,
        sb: &Surface,
    ) -> Option<std::rc::Rc<crate::boolean::ssi::Ssi>> {
        let same =
            |x: &(Surface, Surface, _)| (&x.0 == sa && &x.1 == sb) || (&x.0 == sb && &x.1 == sa);
        // Every pair `same` holds for has these keys, as equal surfaces have equal keys. At most
        // one pair kept is `same`: a second is kept only where none was, and two pairs both equal
        // to this one would be equal to each other, equality of surfaces holding only between
        // surfaces without a NaN, where it is transitive. So the first found is the one a search
        // of all of `met` in order would find.
        let (ka, kb) = (equal_key(sa), equal_key(sb));
        let key = if ka <= kb { (ka, kb) } else { (kb, ka) };
        if let Some(found) = self
            .met_at
            .get(&key)
            .and_then(|at| at.iter().map(|&i| &self.met[i]).find(|x| same(x)))
        {
            return found.2.clone();
        }
        if self.reach.is_none() {
            let mut all = Aabb::EMPTY;
            for f in b.face_ids() {
                all.union(&self.face_box(b, f));
            }
            self.reach = Some(all);
        }
        let reach = self.reach.expect("set above");
        let met = crate::boolean::ssi::intersect_closed(sa, sb, &reach).map(std::rc::Rc::new);
        self.met_at.entry(key).or_default().push(self.met.len());
        self.met.push((sa.clone(), sb.clone(), met.clone()));
        met
    }

    /// [`convex_at`], reading a face of many loops' corners at the vertex from an index of them
    /// built once: the same corners, in the same order.
    fn convex_at(&mut self, b: &Brep, f: FaceId, v: VertexId) -> bool {
        if b.face(f).loops.len() <= 8 {
            return convex_at(b, f, v);
        }
        let at = self.corners.entry(f).or_insert_with(|| {
            let mut at: IdMap<VertexId, Vec<(CoedgeId, CoedgeId)>> = IdMap::default();
            for &lp in &b.face(f).loops {
                let cs = &b.lp(lp).coedges;
                for (k, &c) in cs.iter().enumerate() {
                    at.entry(b.coedge_end(c))
                        .or_default()
                        .push((c, cs[(k + 1) % cs.len()]));
                }
            }
            at
        });
        convex_at_corners(b, f, v, at.get(&v).cloned().unwrap_or_default())
    }

    fn edge_box(&mut self, b: &Brep, e: EdgeId) -> Option<Aabb> {
        let edge = b.edge(e);
        let curve = edge.curve.as_ref()?;
        Some(
            *self
                .edge_boxes
                .entry(e)
                .or_insert_with(|| padded_box(curve.bbox(edge.range.0, edge.range.1))),
        )
    }

    /// A box that holds face `f`: its loose box where that is already worked out, otherwise one
    /// cheaper to find, its edges' boxes and, where the surface can bulge past them, the box of a
    /// B-spline's control points or of a whole sphere or torus.
    fn face_box(&mut self, b: &Brep, f: FaceId) -> Aabb {
        if let Some(bb) = self.face_boxes.get(&f) {
            return *bb;
        }
        let bb = self.face_box_anew(b, f);
        self.face_boxes.insert(f, bb);
        bb
    }

    fn face_box_anew(&mut self, b: &Brep, f: FaceId) -> Aabb {
        if let Some(bb) = b.memo(f).loose_box.get() {
            return padded_box(*bb);
        }
        let s = &b.face(f).surface;
        let mut bb = match s {
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_) => {
                Aabb::EMPTY
            }
            Surface::Nurbs(n) => n.hull_box(),
            Surface::Sphere(sp) => {
                let r = Vec3::new(sp.radius, sp.radius, sp.radius);
                Aabb {
                    min: sp.frame.origin - r,
                    max: sp.frame.origin + r,
                }
            }
            Surface::Torus(t) => {
                let r = t.major + t.minor;
                let r = Vec3::new(r, r, r);
                Aabb {
                    min: t.frame.origin - r,
                    max: t.frame.origin + r,
                }
            }
            _ => return padded_box(measure::face_box(b, f)),
        };
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.coedge(c).edge;
                match self.edge_box(b, e) {
                    Some(eb) => bb.union(&eb),
                    None => bb.add(b.vertex(b.edge(e).start).point),
                }
            }
        }
        padded_box(bb)
    }
}

/// A key equal for surfaces that are equal: the kind, and for a closed form its frame's origin
/// and its first size, each read with a zero's sign dropped, as `==` does. Equal surfaces have
/// these fields equal, and equal numbers give the same bits once `-0.0` is made `0.0`.
fn equal_key(s: &Surface) -> [u64; 4] {
    let bits = |x: f64| (x + 0.0).to_bits();
    let (kind, frame, size) = match s {
        Surface::Plane(p) => (0, Some(&p.frame), 0.0),
        Surface::Cylinder(c) => (1, Some(&c.frame), c.radius),
        Surface::Cone(c) => (2, Some(&c.frame), c.radius),
        Surface::Sphere(c) => (3, Some(&c.frame), c.radius),
        Surface::Torus(c) => (4, Some(&c.frame), c.major),
        Surface::Extrusion(_) => (5, None, 0.0),
        Surface::Revolution(_) => (6, None, 0.0),
        Surface::Ruled(_) => (7, None, 0.0),
        Surface::Nurbs(_) => (8, None, 0.0),
    };
    match frame {
        Some(f) => [
            kind ^ bits(size).rotate_left(8),
            bits(f.origin.x),
            bits(f.origin.y),
            bits(f.origin.z),
        ],
        None => [kind, 0, 0, 0],
    }
}

/// Faces that share no edge but meet: an edge of one crosses or touches the other away from the
/// vertices the two share, or the two pass through each other where no edge shows it
/// ([`hidden_crossing`], made only where `open` is given). Face pairs are found by their boxes,
/// sorted along `x`. A pair whose memos were found clear before is not tested again; one found
/// apart by its edges alone is searched again only where its surfaces' curves can be asked for,
/// and otherwise leaves its solid in `open`. Faces cut from one input of a boolean are searched
/// as any others: a contact the input held must still be held. With `each`, only faces of one
/// solid are paired, as an import's parts may rest on one another. The search ends at the first
/// pair that is `enough`.
fn crossings(
    ctx: &Ctx,
    b: &Brep,
    each: bool,
    cache: &mut PairCache,
    open: Option<&mut IdSet<SolidId>>,
    enough: &dyn Fn(&Crossing) -> bool,
) -> Result<Vec<Crossing>> {
    crossings_on(ctx, usize::MAX, b, each, cache, open, enough)
}

/// Minimum sum of [`spline_work`] across a candidate `(edge, face)` batch before spreading it over
/// worker threads, so small spline solids do not pay thread startup.
const PARALLEL_SPLINE_WORK: usize = 16_384;

/// Maximum uncached `(edge, face)` tasks against faces with a [`spline_work`] collected per worker
/// thread in one deferred batch, bounding speculative work ahead of an early stop.
const BATCH_PER_THREAD: usize = 16;

/// Maximum candidate face pairs examined while gathering one deferred spline batch, bounding
/// lookahead across non-spline faces in an overlapping `x` cluster.
const COLLECT_PAIR_LIMIT: usize = 1024;

/// The control points of the spline that writes surface `s`, where an edge's meetings with it are
/// searched numerically, as a measure of that search's work: a spline surface's own, and for a
/// swept surface its curve's [`curve_points`] times the points across the sweep, two for an
/// extrusion or a ruled surface and nine for a revolution, as many as a whole turn of a rational
/// quadratic circle has. An analytic surface's meetings have closed forms, and it has none.
fn spline_work(s: &Surface) -> Option<usize> {
    match s {
        Surface::Nurbs(n) => Some(n.control_points().len()),
        Surface::Extrusion(e) => Some(2 * curve_points(&e.curve)),
        Surface::Revolution(r) => Some(9 * curve_points(&r.curve)),
        Surface::Ruled(r) => Some(2 * curve_points(&r.a).max(curve_points(&r.b))),
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => None,
    }
}

/// The control points of the spline that writes curve `c`: a spline's own, an intersection's
/// approximation's, a line's two ends, and the nine of a whole circle or ellipse as a rational
/// quadratic spline.
fn curve_points(c: &Curve) -> usize {
    match c {
        Curve::Line(_) => 2,
        Curve::Circle(_) | Curve::Ellipse(_) => 9,
        Curve::BSpline(b) => b.control_points().len(),
        Curve::Nurbs(n) => n.control_points().len(),
        Curve::Intersection(i) => i.approx.control_points().len(),
    }
}

/// [`crossings`], spreading `(edge, face)` checks against faces with a [`spline_work`] over at
/// most `threads` threads with the same result on any number.
fn crossings_on(
    ctx: &Ctx,
    threads: usize,
    b: &Brep,
    each: bool,
    cache: &mut PairCache,
    mut open: Option<&mut IdSet<SolidId>>,
    enough: &dyn Fn(&Crossing) -> bool,
) -> Result<Vec<Crossing>> {
    enum PairState {
        Skip,
        Taken,
        Clear,
        Check { searched: bool },
    }

    let hidden = open.is_some();
    let faces: Vec<FaceId> = b.face_ids().collect();
    let solid_of = |f: FaceId| b.face(f).shell.and_then(|s| b.shell(s).solid);
    let mut boxes = Vec::with_capacity(faces.len());
    for &f in &faces {
        ctx.poll()?;
        boxes.push(cache.face_box(b, f));
    }
    let mut order: Vec<usize> = (0..faces.len()).collect();
    order.sort_by(|&i, &j| boxes[i].min.x.total_cmp(&boxes[j].min.x));

    let mut by_edge: IdMap<EdgeId, Vec<FaceId>> = IdMap::default();
    let mut verts: IdMap<FaceId, Vec<VertexId>> = IdMap::default();
    for &f in &faces {
        ctx.poll()?;
        let vs = verts.entry(f).or_default();
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.coedge(c).edge;
                by_edge.entry(e).or_default().push(f);
                vs.push(b.edge(e).start);
                vs.push(b.edge(e).end);
            }
        }
    }
    let adjacent: IdSet<(FaceId, FaceId)> = by_edge
        .values()
        .flat_map(|fs| fs.iter().flat_map(|&x| fs.iter().map(move |&y| (x, y))))
        .collect();
    let apart = |ma: &FaceMemo, mb: &FaceMemo| {
        for (m, other) in [(ma, mb.id), (mb, ma.id)] {
            if let Ok(mut s) = m.apart.lock() {
                s.insert(other);
            }
        }
    };
    let clear = |ma: &FaceMemo, mb: &FaceMemo| {
        for (m, other) in [(ma, mb.id), (mb, ma.id)] {
            if let Ok(mut s) = m.clear.lock() {
                s.insert(other);
            }
        }
    };
    let pair_state = |i: usize, j: usize| -> PairState {
        let (fa, fb) = (faces[i], faces[j]);
        if !boxes_meet(&boxes[i], &boxes[j])
            || adjacent.contains(&(fa, fb))
            || (each && solid_of(fa) != solid_of(fb))
        {
            return PairState::Skip;
        }
        let (ma, mb) = (b.memo(fa), b.memo(fb));
        if ma.clear.lock().is_ok_and(|s| s.contains(&mb.id)) {
            return PairState::Skip;
        }
        let (sa, sb) = (&b.face(fa).surface, &b.face(fb).surface);
        // Found apart by an earlier check's edges, though not clear: searched again where the
        // curves the surfaces meet in may be known, and otherwise left open.
        let taken = ma.apart.lock().is_ok_and(|s| s.contains(&mb.id));
        let searched = hidden && analytic(sa) && analytic(sb);
        if taken && !searched {
            return PairState::Taken;
        }
        // Where either face's box is clear of the other's surface, they cannot meet.
        if (analytic(sb) && clear_of(&boxes[i], sb)) || (analytic(sa) && clear_of(&boxes[j], sa)) {
            return PairState::Clear;
        }
        PairState::Check { searched }
    };

    let workers = threads.min(std::thread::available_parallelism().map_or(1, |n| n.get()));
    let mut scan_from = if workers > 1 { 0 } else { order.len() };
    let mut out = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        ctx.poll()?;
        for (j_pos, &j) in order[k + 1..].iter().enumerate() {
            if boxes[j].min.x > boxes[i].max.x {
                break;
            }
            let (fa, fb) = (faces[i], faces[j]);
            let (ma, mb) = (b.memo(fa), b.memo(fb));
            let leave_open = |open: &mut Option<&mut IdSet<SolidId>>| {
                if let (Some(open), Some(s)) = (open.as_mut(), solid_of(fa))
                    && solid_of(fb) == Some(s)
                {
                    open.insert(s);
                }
            };
            let searched = match pair_state(i, j) {
                PairState::Skip => continue,
                PairState::Taken => {
                    apart(ma, mb);
                    leave_open(&mut open);
                    continue;
                }
                PairState::Clear => {
                    apart(ma, mb);
                    clear(ma, mb);
                    continue;
                }
                PairState::Check { searched } => searched,
            };
            ctx.poll()?;
            let mut hit = None;
            'pair: for (x, y, ybox) in [(fa, fb, &boxes[j]), (fb, fa, &boxes[i])] {
                for &lp in &b.face(x).loops {
                    for &c in &b.lp(lp).coedges {
                        let e = b.coedge(c).edge;
                        let Some(eb) = cache.edge_box(b, e) else {
                            continue;
                        };
                        if !boxes_meet(&eb, ybox) {
                            continue;
                        }
                        if !cache.meetings.contains_key(&(e, y))
                            && k >= scan_from
                            && spline_work(&b.face(y).surface).is_some()
                        {
                            let batch_limit = workers.saturating_mul(BATCH_PER_THREAD);
                            let mut tasks: Vec<(EdgeId, Aabb, FaceId, Aabb)> = Vec::new();
                            let mut seen: IdSet<(EdgeId, FaceId)> = IdSet::default();
                            let mut work = 0usize;
                            let mut examined = 0usize;
                            let mut cluster_max = boxes[i].max.x;
                            let mut stopped_at = order.len();
                            'collect: for (bk, &bi) in order[k..].iter().enumerate() {
                                ctx.poll()?;
                                if bk > 0 && boxes[bi].min.x > cluster_max {
                                    stopped_at = k + bk;
                                    break;
                                }
                                cluster_max = cluster_max.max(boxes[bi].max.x);
                                let start = if bk == 0 { j_pos } else { 0 };
                                for &bj in &order[k + bk + 1 + start..] {
                                    if boxes[bj].min.x > boxes[bi].max.x {
                                        break;
                                    }
                                    examined += 1;
                                    if examined > COLLECT_PAIR_LIMIT {
                                        stopped_at = k + bk + 1;
                                        break 'collect;
                                    }
                                    let (p_a, p_b) = (faces[bi], faces[bj]);
                                    if (spline_work(&b.face(p_a).surface).is_none()
                                        && spline_work(&b.face(p_b).surface).is_none())
                                        || !matches!(pair_state(bi, bj), PairState::Check { .. })
                                    {
                                        continue;
                                    }
                                    for (sx, sy, sybox) in
                                        [(p_a, p_b, boxes[bj]), (p_b, p_a, boxes[bi])]
                                    {
                                        let Some(points) = spline_work(&b.face(sy).surface) else {
                                            continue;
                                        };
                                        for &slp in &b.face(sx).loops {
                                            for &sc in &b.lp(slp).coedges {
                                                let se = b.coedge(sc).edge;
                                                let Some(seb) = cache.edge_box(b, se) else {
                                                    continue;
                                                };
                                                if boxes_meet(&seb, &sybox)
                                                    && !cache.meetings.contains_key(&(se, sy))
                                                    && seen.insert((se, sy))
                                                {
                                                    work = work.saturating_add(points);
                                                    tasks.push((se, seb, sy, sybox));
                                                    if tasks.len() >= batch_limit {
                                                        stopped_at = k + bk + 1;
                                                        break 'collect;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            if tasks.len() > 1 && work >= PARALLEL_SPLINE_WORK {
                                let next = AtomicUsize::new(0);
                                let runs = threads::spread(tasks.len().min(workers), || {
                                    let mut local = PairCache::default();
                                    let mut mine = Vec::new();
                                    loop {
                                        let idx = next.fetch_add(1, Ordering::Relaxed);
                                        if idx >= tasks.len() {
                                            break Ok(mine);
                                        }
                                        ctx.poll()?;
                                        let (te, teb, ty, tybox) = tasks[idx];
                                        local.edge_boxes.entry(te).or_insert(teb);
                                        let m = edge_meets_face(
                                            b,
                                            te,
                                            ty,
                                            &tybox,
                                            &verts[&ty],
                                            &mut local,
                                        );
                                        mine.push(((te, ty), m));
                                    }
                                });
                                let chunks: Vec<_> = runs.into_iter().collect::<Result<_>>()?;
                                for chunk in chunks {
                                    for (key, m) in chunk {
                                        cache.meetings.insert(key, m);
                                    }
                                }
                            } else {
                                scan_from = stopped_at;
                            }
                        }
                        hit = match cache.meetings.get(&(e, y)) {
                            Some(&m) => m,
                            None => {
                                ctx.poll()?;
                                let m = edge_meets_face(b, e, y, ybox, &verts[&y], cache);
                                cache.meetings.insert((e, y), m);
                                m
                            }
                        };
                        if hit.is_some() {
                            break 'pair;
                        }
                    }
                }
            }
            let mut through = false;
            let mut proven = false;
            if hit.is_none() {
                let pair = ((fa, fb), (verts[&fa].as_slice(), verts[&fb].as_slice()));
                let found = match searched {
                    true => hidden_crossing(b, pair.0, pair.1, &[], cache),
                    false => Hidden::Unknown,
                };
                match found {
                    Hidden::At(p) => (hit, through) = (Some(p), true),
                    Hidden::Clear => proven = true,
                    Hidden::Unknown => {
                        hit = crossing_from_shared_vertex(b, pair.0, pair.1, cache);
                    }
                }
            }
            match hit {
                Some(at) => {
                    let x = Crossing {
                        a: fa,
                        b: fb,
                        at,
                        through,
                    };
                    let done = enough(&x);
                    out.push(x);
                    if done {
                        return Ok(out);
                    }
                }
                None => {
                    apart(ma, mb);
                    if proven {
                        clear(ma, mb);
                    } else {
                        leave_open(&mut open);
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The distance from `p` to `s`, or a lower bound of it: the analytic surfaces' signed distances
/// change no faster than the point moves, so they bound the distance to the surface from below.
fn gap(s: &Surface, p: Point3) -> f64 {
    match s {
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => signed_distance(s, p).abs(),
        _ => distance_to(s, p),
    }
}

fn analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

/// Whether no point of `bb` lies within the tolerance of `s`: the box lies wholly on one side of
/// a plane, or the surface is farther from its centre than its corners are.
fn clear_of(bb: &Aabb, s: &Surface) -> bool {
    let reach = match s {
        Surface::Plane(p) => {
            let h = (bb.max - bb.min) * 0.5;
            let n = p.frame.z;
            n.x.abs() * h.x + n.y.abs() * h.y + n.z.abs() * h.z
        }
        _ => 0.5 * bb.diagonal(),
    };
    gap(s, (bb.min + bb.max) * 0.5) > reach + tol::LINEAR
}

/// The stretches of `range` along which `curve`, whose box over all of it is `whole`, may come
/// within the tolerance of `s`, inside the box `bound`. A stretch is dropped where its box misses
/// `bound` or is [`clear_of`] the surface, or where it lies [`apart_along`] the line from the
/// surface to an enclosing stretch's middle. Kept stretches are halved, so a curve that only passes
/// near the surface costs a few distances, not the sampling a crossing is found by.
fn near_ranges(
    curve: &Curve,
    range: (f64, f64),
    whole: Aabb,
    s: &Surface,
    bound: &Aabb,
    boxes: &mut CurveBoxes,
) -> Vec<(f64, f64)> {
    near_ranges_by(curve, range, whole, s, bound, true, boxes)
}

/// [`near_ranges`], with the test [`apart_along`] left out unless `along`.
fn near_ranges_by(
    curve: &Curve,
    range: (f64, f64),
    whole: Aabb,
    s: &Surface,
    bound: &Aabb,
    along: bool,
    boxes: &mut CurveBoxes,
) -> Vec<(f64, f64)> {
    #[allow(clippy::too_many_arguments)]
    fn halve(
        c: &Curve,
        (t0, t1): (f64, f64),
        bb: Aabb,
        depth: u32,
        s: &Surface,
        bound: &Aabb,
        along: bool,
        away: Option<Vec3>,
        boxes: &mut CurveBoxes,
        out: &mut Vec<(f64, f64)>,
    ) {
        if !boxes_meet(&bb, bound) || (analytic(s) && clear_of(&bb, s)) {
            return;
        }
        if let (Surface::Nurbs(n), Some(d)) = (s, away)
            && apart_along(c, (t0, t1), &bb, n, d)
        {
            return;
        }
        let m = 0.5 * (t0 + t1);
        let p = c.eval(m);
        // Off the analytic surfaces a distance costs a projection: the one from the curve's middle
        // also bounds the stretch, which lies within the box's farthest corner of it.
        let reach = if !analytic(s) {
            let mut reach: f64 = 0.0;
            for k in 0..8 {
                let corner = Vec3::new(
                    if k & 1 == 0 { bb.min.x } else { bb.max.x },
                    if k & 2 == 0 { bb.min.y } else { bb.max.y },
                    if k & 4 == 0 { bb.min.z } else { bb.max.z },
                );
                reach = reach.max(corner.dist(p));
            }
            reach
        } else {
            0.0
        };
        let (g, away) = match s {
            Surface::Nurbs(n) => {
                let Some(uv) = n.point_within(p, reach + tol::LINEAR) else {
                    return;
                };
                let foot = n.eval(uv.x, uv.y);
                (foot.dist(p), (p - foot).unit().filter(|_| along))
            }
            _ => {
                let g = gap(s, p);
                if !analytic(s) && g > reach + tol::LINEAR {
                    return;
                }
                (g, None)
            }
        };
        // Where the curve's own middle is on the surface, halving drops nothing that matters: the
        // stretch is sampled whole.
        if depth == 0 || g <= tol::LINEAR {
            match out.last_mut() {
                Some(last) if last.1 == t0 => last.1 = t1,
                _ => out.push((t0, t1)),
            }
            return;
        }
        for r in [(t0, m), (m, t1)] {
            let bb = padded_box(boxes.bbox(c, r.0, r.1));
            halve(c, r, bb, depth - 1, s, bound, along, away, boxes, out);
        }
    }
    let mut out = Vec::new();
    halve(
        curve, range, whole, 8, s, bound, along, None, boxes, &mut out,
    );
    out
}

/// Whether the stretch `t0`–`t1` of `c`, whose padded box is `bb`, lies farther than the tolerance
/// from `n` along the unit `d`: each Bézier patch of the surface whose box meets `bb` has every
/// control point, and so its convex hull and the patch, short of the stretch's least reach along
/// `d` by more than the tolerance. A curve running beside a narrow face, as a gear's flanks do, is
/// told apart by one such test where the ball about its middle needs its length halved to the gap.
fn apart_along(c: &Curve, (t0, t1): (f64, f64), bb: &Aabb, n: &NurbsSurface, d: Vec3) -> bool {
    let mut high = f64::NEG_INFINITY;
    let mut near = Vec::new();
    n.bezier_tree().query(bb, &mut near);
    let beziers = n.beziers();
    for k in near {
        for q in beziers[k].points() {
            high = high.max(d.dot(Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3])));
        }
    }
    let ends = d.dot(c.eval(t0)).min(d.dot(c.eval(t1)));
    if high + tol::LINEAR >= ends {
        return false;
    }
    let h = (bb.max - bb.min) * 0.5;
    let boxed =
        d.dot((bb.min + bb.max) * 0.5) - (d.x.abs() * h.x + d.y.abs() * h.y + d.z.abs() * h.z);
    boxed - tol::LINEAR > high
        || c.extremes(d, t0, t1)
            .into_iter()
            .all(|t| d.dot(c.eval(t)) - tol::LINEAR > high)
}

/// Where edge `e` meets face `y`, whose box is `bound`, other than at the face's own vertices
/// `own`: inside it or on its boundary. Near a shared vertex, a meeting the edge reaches without
/// leaving the surface by more than the tolerance is that vertex, however far along it rounding put
/// the root. A stretch of edge that lies in the face's surface meets the face where it crosses the
/// face's boundary, or else lies wholly inside or outside it, as its middle does.
fn edge_meets_face(
    b: &Brep,
    e: EdgeId,
    y: FaceId,
    bound: &Aabb,
    own: &[VertexId],
    cache: &mut PairCache,
) -> Option<Point3> {
    let edge = b.edge(e);
    let curve = edge.curve.as_ref()?;
    let whole = cache.edge_box(b, e)?;
    let s = &b.face(y).surface;
    let ends: Vec<(f64, Point3, f64)> = [(edge.range.0, edge.start), (edge.range.1, edge.end)]
        .into_iter()
        .filter(|(_, v)| own.contains(v))
        .map(|(t, v)| (t, b.vertex(v).point, b.vertex_tolerance(v)))
        .collect();
    let along = b.edge_tolerance(e);
    let reaches = |t: f64, tv: f64| {
        (0..=8).all(|k| {
            let x = curve.eval(t + (tv - t) * k as f64 / 8.0);
            signed_distance(s, x).abs() <= along
        })
    };
    let at_shared = |t: f64, p: Point3| {
        ends.iter()
            .any(|&(tv, q, within)| q.dist(p) <= within || reaches(t, tv))
    };
    // Both the edge's ends the face's own, and the edge in the surface from `t` to each.
    let spans = |t: f64| ends.len() == 2 && ends.iter().all(|&(tv, _, _)| reaches(t, tv));
    let near_end = |p: Point3| ends.iter().any(|&(_, q, within)| q.dist(p) <= within);
    let mut found: Vec<Point3> = Vec::new();
    let mut hugging: Vec<Point3> = Vec::new();
    let mut spanning: Vec<Point3> = Vec::new();
    let boxes = cache.curve_boxes.entry(e).or_default();
    // Where a closed form gives every meeting of the whole edge, finding the stretches that come
    // near the surface costs more than the meetings; those outside the box are dropped below.
    let closed = match curve {
        Curve::Line(_) => ray_surface_is_closed_form(s) || matches!(s, Surface::Torus(_)),
        Curve::Circle(_) | Curve::Ellipse(_) => matches!(s, Surface::Plane(_)),
        _ => false,
    };
    let ranges = if closed && !curve_surface_in(curve, edge.range, s, boxes).on_surface {
        vec![edge.range]
    } else {
        near_ranges(curve, edge.range, whole, s, bound, boxes)
    };
    let spline = match s {
        Surface::Nurbs(n) => Some(n),
        _ => None,
    };
    let kept = cache.spline_hits.entry(e).or_default();
    for range in ranges {
        let key = (range.0.to_bits(), range.1.to_bits());
        let same = |f: FaceId| matches!(&b.face(f).surface, Surface::Nurbs(m) if spline.is_some_and(|n| m.same_bits(n)));
        let hits = match kept.iter().find(|k| k.0 == key && same(k.1)) {
            Some(k) => k.2.clone(),
            None => {
                let hits = crate::boolean::csi::proved_curve_surface(curve, range, s)
                    .unwrap_or_else(|| curve_surface_in(curve, range, s, boxes));
                if spline.is_some() {
                    kept.push((key, y, hits.clone()));
                }
                hits
            }
        };
        if !hits.on_surface {
            found.extend(
                hits.ts
                    .iter()
                    .map(|&t| (t, curve.eval(t)))
                    .filter(|&(t, p)| !at_shared(t, p))
                    .map(|(_, p)| p),
            );
            continue;
        }
        // A stretch in the surface that reaches a shared vertex without leaving it leaves that
        // vertex along the face's boundary, as an edge tangent to the face's own edge there
        // runs beside it for as long as the two are nearer than the tolerance, however short:
        // it meets the face only where it lies inside it, off the boundary. One that stays in
        // the surface from one of the face's vertices to another leaves neither: on the boundary
        // between them it is a second edge along the face's own, which the two faces do not
        // share.
        for k in 1..4 {
            let t = range.0 + (range.1 - range.0) * k as f64 / 4.0;
            let p = curve.eval(t);
            if spans(t) {
                spanning.push(p);
            } else if at_shared(t, p) {
                hugging.push(p);
            } else {
                found.push(p);
            }
        }
    }
    // A root is checked against the surface itself: beside a spline face's boundary a point
    // projects onto the boundary, and its signed distance along the normal there reads nil
    // however far off it lies in the tangent plane.
    let reach = REACH * along.max(tol::LINEAR);
    // A root is taken within this reach of the surface, so one as near a shared vertex is that
    // vertex: an edge leaving it along the face, as a blend's next contact leaves the last one's
    // end along the face both lie on, finds a root there however short it is.
    let at_end = |p: Point3| near_end(p) || ends.iter().any(|&(_, q, _)| q.dist(p) <= reach);
    found.retain(|&p| in_box(p, bound) && !at_end(p) && gap(s, p) <= reach);
    hugging.retain(|&p| in_box(p, bound) && !at_end(p) && gap(s, p) <= reach);
    spanning.retain(|&p| in_box(p, bound) && !at_end(p) && gap(s, p) <= reach);
    if found.is_empty() && hugging.is_empty() && spanning.is_empty() {
        return None;
    }
    let dom = cache
        .domains
        .entry(y)
        .or_insert_with(|| std::rc::Rc::new(face_domain(b, y)));
    if let Some(p) = found
        .into_iter()
        .chain(spanning)
        .find(|&p| dom.on_boundary(p) || dom.exact_side(p).is_some())
    {
        return Some(p);
    }
    hugging
        .into_iter()
        .find(|&p| !dom.on_boundary(p) && dom.exact_side(p).is_some())
}

/// Where two faces that share a vertex but no edge cross each other along a curve out of it: their
/// surfaces cut across each other there, and a step along the line where their tangent planes
/// meet, either way, lands inside both faces. No edge of either need meet the other's inside, as
/// where two balls turned apart overlap between the two points where the turn's axis pierces both.
fn crossing_from_shared_vertex(
    b: &Brep,
    (fa, fb): (FaceId, FaceId),
    (va, vb): (&[VertexId], &[VertexId]),
    cache: &mut PairCache,
) -> Option<Point3> {
    let (sa, sb) = (&b.face(fa).surface, &b.face(fb).surface);
    let size = cache
        .face_box(b, fa)
        .diagonal()
        .min(cache.face_box(b, fb).diagonal());
    let mut seen: Vec<VertexId> = Vec::new();
    for &v in va.iter().filter(|v| vb.contains(v)) {
        if seen.contains(&v) {
            continue;
        }
        seen.push(v);
        let p = b.vertex(v).point;
        let normal = |s: &Surface| {
            let uv = s.project(p);
            s.normal(uv.x, uv.y)
        };
        let Some(line) = normal(sa).cross(normal(sb)).unit() else {
            continue;
        };
        if normal(sa).cross(normal(sb)).norm() <= tol::TANGENT {
            continue;
        }
        let step = 1e-3 * size;
        for sign in [1.0, -1.0] {
            // A point of both surfaces a step out along the line, by alternating projections.
            let mut q = p + line * (sign * step);
            for _ in 0..8 {
                let on_a = sa.project(q);
                q = sa.eval(on_a.x, on_a.y);
                let on_b = sb.project(q);
                q = sb.eval(on_b.x, on_b.y);
            }
            if signed_distance(sa, q).abs() > tol::LINEAR || q.dist(p) < 0.5 * step {
                continue;
            }
            let inside = |f: FaceId, cache: &mut PairCache| {
                let dom = cache
                    .domains
                    .entry(f)
                    .or_insert_with(|| std::rc::Rc::new(face_domain(b, f)));
                matches!(dom.locate(q), Where::Inside(_))
            };
            if inside(fa, cache) && inside(fb, cache) {
                return Some(q);
            }
        }
    }
    None
}

/// How many inner candidate checks or coincident pairs pass between periodic cancellation polls.
const COINCIDENT_POLL_INTERVAL: usize = 4096;

/// Pairs of distinct vertices closer than the linear tolerance.
fn coincident_vertices(ctx: &Ctx, b: &Brep) -> Result<Vec<(VertexId, VertexId)>> {
    let cell = |x: f64| (x / (4.0 * tol::LINEAR)).floor() as i64;
    let mut grid: IdMap<[i64; 3], Vec<VertexId>> = IdMap::default();
    let mut out = Vec::new();
    let mut checks = 0usize;
    for v in b.vertex_ids() {
        ctx.poll()?;
        let p = b.vertex(v).point;
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            continue;
        }
        let c = [cell(p.x), cell(p.y), cell(p.z)];
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    for &w in grid
                        .get(&[c[0] + dx, c[1] + dy, c[2] + dz])
                        .into_iter()
                        .flatten()
                    {
                        checks += 1;
                        if checks.is_multiple_of(COINCIDENT_POLL_INTERVAL) {
                            ctx.poll()?;
                        }
                        if b.vertex(w).point.dist(p) <= tol::LINEAR {
                            out.push((w, v));
                        }
                    }
                }
            }
        }
        grid.entry(c).or_default().push(v);
    }
    // A tolerant vertex coincides with any within the sum of the two tolerances, which the grid's
    // cells are too small to find: a sweep along x finds those pairs.
    let (tolerant, _) = b.tolerant();
    if tolerant.is_empty() {
        return Ok(out);
    }
    let widest = tolerant.iter().map(|&(_, t)| t).fold(tol::LINEAR, f64::max);
    let mut by_x: Vec<(f64, VertexId)> = b
        .vertex_ids()
        .map(|v| (b.vertex(v).point.x, v))
        .filter(|(x, _)| x.is_finite())
        .collect();
    by_x.sort_by(|a, b| a.0.total_cmp(&b.0));
    for &(v, tv) in &tolerant {
        ctx.poll()?;
        let p = b.vertex(v).point;
        let reach = tol::between(tv, widest);
        let from = by_x.partition_point(|&(x, _)| x < p.x - reach);
        for (m, &(x, w)) in by_x[from..].iter().enumerate() {
            if (m + 1).is_multiple_of(COINCIDENT_POLL_INTERVAL) {
                ctx.poll()?;
            }
            if x > p.x + reach {
                break;
            }
            if w == v || (b.vertex_tolerance(w) > tol::LINEAR && w < v) {
                continue;
            }
            let d = b.vertex(w).point.dist(p);
            if d > tol::LINEAR && d <= tol::between(tv, b.vertex_tolerance(w)) {
                out.push((v.min(w), v.max(w)));
            }
        }
    }
    Ok(out)
}

/// How many fans of faces meet at each vertex: following each corner there across the edge it
/// leaves by, to its partner, reaches the corners of one fan. More than one is a point where
/// pieces of the solid touch.
pub(crate) fn vertex_fans(b: &Brep) -> HashMap<VertexId, usize> {
    fans_at_vertices(b)
        .into_iter()
        .map(|(v, fs)| (v, fs.len()))
        .collect()
}

/// Each vertex's fans of faces, each as the coedges arriving at the vertex round it. A degenerate
/// coedge, a pole or a vertex loop, leaves the vertex where it arrived, so its face's corners on
/// either side of it are one corner.
pub(crate) fn fans_at_vertices(b: &Brep) -> HashMap<VertexId, Vec<Vec<CoedgeId>>> {
    // A corner at a vertex: the coedge arriving there and the next one in its loop, leaving.
    let mut corners: HashMap<VertexId, Vec<(CoedgeId, CoedgeId)>> = HashMap::default();
    for lp in b.loop_ids() {
        let cs = &b.lp(lp).coedges;
        for k in 0..cs.len() {
            let (a, n) = (cs[k], cs[(k + 1) % cs.len()]);
            let v = b.coedge_end(a);
            if b.coedge_start(n) == v {
                corners.entry(v).or_default().push((a, n));
            }
        }
    }
    let mut out = HashMap::default();
    for (&v, cs) in &corners {
        let by_arrival: HashMap<CoedgeId, usize> =
            cs.iter().enumerate().map(|(i, &(a, _))| (a, i)).collect();
        let mut seen = vec![false; cs.len()];
        let mut fans = Vec::new();
        for start in 0..cs.len() {
            if seen[start] {
                continue;
            }
            let mut fan = Vec::new();
            let mut i = start;
            while !seen[i] {
                seen[i] = true;
                fan.push(cs[i].0);
                let leaving = cs[i].1;
                let mate = if b.edge(b.coedge(leaving).edge).is_degenerate() {
                    Some(leaving)
                } else {
                    b.partner(leaving).filter(|&m| b.coedge_end(m) == v)
                };
                match mate.and_then(|m| by_arrival.get(&m)) {
                    Some(&j) => i = j,
                    None => break,
                }
            }
            fans.push(fan);
        }
        out.insert(v, fans);
    }
    out
}

/// Where the solid touches itself: the edges more than two faces use, and the vertices those end
/// at or that more than one fan of faces meets at.
pub(crate) fn contacts(b: &Brep) -> (HashSet<EdgeId>, HashSet<VertexId>) {
    let edges: HashSet<EdgeId> = b.radial_edges().collect();
    let mut vertices: HashSet<VertexId> = vertex_fans(b)
        .into_iter()
        .filter(|&(_, n)| n > 1)
        .map(|(v, _)| v)
        .collect();
    for &e in &edges {
        vertices.extend([b.edge(e).start, b.edge(e).end]);
    }
    (edges, vertices)
}

/// The faces of `faces` that run up to where the solid touches itself.
pub(crate) fn faces_at_contacts(b: &Brep, faces: impl IntoIterator<Item = FaceId>) -> Vec<FaceId> {
    let (edges, vertices) = contacts(b);
    if edges.is_empty() && vertices.is_empty() {
        return Vec::new();
    }
    faces
        .into_iter()
        .filter(|&f| {
            b.face(f).loops.iter().any(|&lp| {
                b.lp(lp).coedges.iter().any(|&c| {
                    edges.contains(&b.coedge(c).edge) || vertices.contains(&b.coedge_start(c))
                })
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{BSpline, IntersectionCurve, Plane};
    use crate::math::{Frame, Vec3};
    use std::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn an_ellipse_may_change_sides_only_at_the_extrusions_outline() {
        use crate::geom::{Circle, Ellipse, Extrusion};
        // Seen along Y the unit circle has tips at x = ±1. The two
        // sides project within tolerance on this almost flat extrusion.
        let h = 1e-8;
        let wall = Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::Circle(Circle {
                frame: Frame::WORLD,
                radius: 1.,
            }),
            dir: (Vec3::Y + Vec3::Z * h).unit().unwrap(),
        }));
        let rim = Curve::Ellipse(Ellipse {
            frame: Frame::new(Vec3::ZERO, Vec3::Y, Vec3::X).unwrap(),
            major: 1.,
            minor: h,
        });
        let jumps = |a: f64, b: f64, u: f64| {
            let uv = |t: f64| Vec2::new(t, -t.sin());
            skips_ruling(&wall, Some(&rim), &[a, b], &[uv(a), uv(u)], tol::LINEAR)
        };
        assert!(jumps(0.2, 0.4, -0.4));
        assert!(!jumps(0.2, 0.4, 0.4));
        assert!(!jumps(-0.2, 0.4, 0.4));
        assert!(!jumps(PI - 0.2, PI + 0.4, PI + 0.4));
    }

    /// A fixed-seed linear congruential generator (Knuth's MMIX constants), uniform in [0, 1).
    fn lcg(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// A plate with a 6 by 6 grid of round holes through it, made in one boolean: its top and
    /// bottom faces hold 37 loops each.
    fn holed_plate() -> Brep {
        let plate =
            crate::primitive::block(&Frame::WORLD, Vec3::new(12.0, 12.0, 2.0), "plate").unwrap();
        let pins: Vec<Brep> = (0..36)
            .map(|k| {
                let at = Vec3::new(1.0 + 2.0 * (k / 6) as f64, 1.0 + 2.0 * (k % 6) as f64, -1.0);
                let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                crate::primitive::cylinder(&frame, 0.4, 4.0, "pin").unwrap()
            })
            .collect();
        let refs: Vec<&Brep> = pins.iter().collect();
        crate::boolean::difference_all(&plate, &refs).unwrap()
    }

    /// Equal surfaces have equal keys, a zero's sign aside, and the curves of each pair of
    /// surfaces looked up by key are those a search of every pair kept in order finds: the same
    /// answer for surfaces asked again in either order, copies with a zero's sign turned, and
    /// pairs never asked before.
    #[test]
    fn surface_pairs_kept_by_key_are_found_as_a_search_of_all_finds_them() {
        let mut next = lcg(0x51ab_1e5e_ed00_0001);
        let mut surfaces: Vec<Surface> = Vec::new();
        for k in 0..24 {
            let at = Vec3::new(
                (4.0 * next()).floor(),
                (4.0 * next()).floor() - 2.0,
                if k % 3 == 0 { 0.0 } else { next() },
            );
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            surfaces.push(match k % 4 {
                0 => Surface::Plane(Plane { frame }),
                1 => Surface::Cylinder(crate::geom::Cylinder {
                    frame,
                    radius: 0.5 + next(),
                }),
                2 => Surface::Sphere(crate::geom::Sphere {
                    frame,
                    radius: 0.5 + next(),
                }),
                _ => Surface::Cone(crate::geom::Cone {
                    frame,
                    radius: 0.5 + next(),
                    half_angle: 0.3,
                }),
            });
        }
        // A copy of each with every zero of its frame's origin turned to −0.0: equal to it.
        let negated: Vec<Surface> = surfaces
            .iter()
            .map(|s| {
                let mut t = s.clone();
                let o = match &mut t {
                    Surface::Plane(p) => &mut p.frame.origin,
                    Surface::Cylinder(c) => &mut c.frame.origin,
                    Surface::Sphere(c) => &mut c.frame.origin,
                    Surface::Cone(c) => &mut c.frame.origin,
                    _ => unreachable!(),
                };
                for x in [&mut o.x, &mut o.y, &mut o.z] {
                    if *x == 0.0 {
                        *x = -0.0;
                    }
                }
                assert_eq!(&t, s);
                assert_eq!(equal_key(&t), equal_key(s));
                t
            })
            .collect();
        let b = holed_plate();
        let mut cache = PairCache::default();
        // Each pair in the order first asked, with what it gave, searched in order as before.
        let mut kept: Vec<(
            Surface,
            Surface,
            Option<std::rc::Rc<crate::boolean::ssi::Ssi>>,
        )> = Vec::new();
        for _ in 0..600 {
            let pick = |r: f64| (r * surfaces.len() as f64) as usize;
            let (i, j) = (pick(next()), pick(next()));
            let sa = if next() < 0.5 {
                &surfaces[i]
            } else {
                &negated[i]
            };
            let sb = if next() < 0.5 {
                &surfaces[j]
            } else {
                &negated[j]
            };
            let got = cache.curves(&b, sa, sb);
            let found = kept
                .iter()
                .find(|x| (&x.0 == sa && &x.1 == sb) || (&x.0 == sb && &x.1 == sa));
            match found {
                Some(x) => match (&x.2, &got) {
                    (Some(p), Some(q)) => assert!(std::rc::Rc::ptr_eq(p, q)),
                    (None, None) => {}
                    _ => panic!("a pair kept gave another answer"),
                },
                None => kept.push((sa.clone(), sb.clone(), got)),
            }
        }
        assert_eq!(kept.len(), cache.met.len());
    }

    /// The places of the coedges of a face of many edges looked up by edge are those a pass over
    /// all its coedges finds, for random faces and random lists of the other face's edges, with
    /// edges repeated.
    #[test]
    fn shared_places_looked_up_by_edge_are_those_a_pass_finds() {
        let mut next = lcg(0x0dd5_ca1e_0000_0002);
        let b = holed_plate();
        let ids: Vec<EdgeId> = b.edge_ids().collect();
        assert!(ids.len() >= 80);
        for _ in 0..300 {
            let loops = 1 + (next() * 30.0) as usize;
            let mut mine: Vec<PlacedEdge> = Vec::new();
            for li in 0..loops {
                for ci in 0..1 + (next() * 4.0) as usize {
                    mine.push(((li, ci), ids[(next() * 80.0) as usize]));
                }
            }
            let mut theirs: Vec<EdgeId> = (0..(next() * 6.0) as usize)
                .map(|_| ids[(next() * 80.0) as usize])
                .collect();
            theirs.sort_unstable();
            let mut at: IdMap<EdgeId, Vec<(usize, usize)>> = IdMap::default();
            for &(place, e) in &mine {
                at.entry(e).or_default().push(place);
            }
            assert_eq!(
                shared_places_at(&at, &theirs),
                shared_places(&mine, &theirs)
            );
        }
    }

    /// The vertices two lists share, sorted and each once, whichever list is sorted and searched.
    #[test]
    fn shared_vertices_are_the_same_set_however_searched() {
        let mut next = lcg(0x0dd5_ca1e_0000_0003);
        let b = holed_plate();
        let ids: Vec<VertexId> = b.vertex_ids().collect();
        assert!(ids.len() >= 40);
        for _ in 0..500 {
            let (n, m) = ((next() * 50.0) as usize, (next() * 50.0) as usize);
            let mut va: Vec<VertexId> = (0..n).map(|_| ids[(next() * 40.0) as usize]).collect();
            let mut vb: Vec<VertexId> = (0..m).map(|_| ids[(next() * 40.0) as usize]).collect();
            let want = |va: &[VertexId], vb: &[VertexId]| {
                let mut w: Vec<VertexId> = va.iter().copied().filter(|v| vb.contains(v)).collect();
                w.sort();
                w.dedup();
                w
            };
            assert_eq!(shared_vertices(&va, &vb), want(&va, &vb));
            va.sort();
            assert_eq!(shared_vertices(&va, &vb), want(&va, &vb));
            vb.sort();
            vb.dedup();
            assert_eq!(shared_vertices(&va, &vb), want(&va, &vb));
            assert_eq!(shared_vertices(&vb, &va), want(&va, &vb));
        }
    }

    /// A tree over random boxes finds every box that meets a random box, as testing each does:
    /// the edges a face of many edges searches against another face are those a pass finds.
    #[test]
    fn a_tree_over_edge_boxes_finds_every_box_a_pass_finds() {
        let mut next = lcg(0x0dd5_ca1e_0000_0004);
        let mut random_box = |size: f64| {
            let at = Vec3::new(10.0 * next(), 10.0 * next(), next());
            let d = Vec3::new(size * next(), size * next(), size * next());
            padded_box(Aabb {
                min: at,
                max: at + d,
            })
        };
        for _ in 0..50 {
            let boxes: Vec<Aabb> = (0..65 + (random_box(1.0).min.x * 20.0) as usize)
                .map(|_| random_box(2.0))
                .collect();
            let tree = Bvh::of_boxes(boxes.clone());
            for _ in 0..40 {
                let bound = random_box(4.0);
                let mut found = Vec::new();
                tree.query(&bound, &mut found);
                found.sort_unstable();
                let found: Vec<usize> = found
                    .into_iter()
                    .filter(|&i| boxes_meet(&boxes[i], &bound))
                    .collect();
                let want: Vec<usize> = (0..boxes.len())
                    .filter(|&i| boxes_meet(&boxes[i], &bound))
                    .collect();
                assert_eq!(found, want);
            }
        }
    }

    /// A face of many loops is convex at each of its vertices as its corners read one by one say,
    /// and the check of the plate finds it sound.
    #[test]
    fn corners_looked_up_by_vertex_are_those_a_pass_finds() {
        let b = holed_plate();
        let mut cache = PairCache::default();
        let mut many = 0;
        for f in b.face_ids() {
            many += usize::from(b.face(f).loops.len() > 8);
            for v in b.vertex_ids() {
                assert_eq!(cache.convex_at(&b, f, v), convex_at(&b, f, v));
            }
        }
        assert_eq!(many, 2);
        assert!(check(&b).is_empty());
    }

    #[test]
    fn a_loop_with_a_slit_off_its_boundary_still_runs_its_face_s_way() {
        // A rod lying on a box's top face, its end flush with the box's side x = 0, touches the
        // face along a line from the face's edge: a slit off the face's outer loop, not a loop of
        // its own. Turned over, that loop runs the wrong way, slit and all.
        let frame = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let rect = crate::profile::Profile::rect(Vec2::new(10.0, 5.0), 20.0, 10.0);
        let a = crate::sweep::extrude(&rect, &frame, 10.0, "a").unwrap();
        let axis = Frame::from_axis(Vec3::new(0.0, 5.0, 12.0), Vec3::X).unwrap();
        let disc = crate::profile::Profile::circle(Vec2::ZERO, 4.0);
        let c = crate::sweep::extrude(&disc, &axis, 10.0, "c").unwrap();
        let mut u = crate::boolean::union(&a, &c).unwrap();
        assert!(check(&u).is_empty(), "{:?}", check(&u));
        let contact = u
            .edge_ids()
            .find(|&e| {
                let edge = u.edge(e);
                let mut ps = [edge.start, edge.end].map(|v| u.vertex(v).point);
                ps.sort_by(|p, q| p.x.total_cmp(&q.x));
                ps[0].dist(Vec3::new(0.0, 5.0, 10.0)) < 1e-9
                    && ps[1].dist(Vec3::new(10.0, 5.0, 10.0)) < 1e-9
            })
            .expect("the rod's line of contact");
        let (top, li, lp) = u
            .face_ids()
            .filter(|&f| matches!(u.face(f).surface, Surface::Plane(_)))
            .find_map(|f| {
                let loops = u.face(f).loops.clone();
                loops.into_iter().enumerate().find_map(|(li, lp)| {
                    let on = |c: &CoedgeId| u.coedge(*c).edge == contact;
                    let cs = &u.lp(lp).coedges;
                    (cs.iter().filter(|c| on(c)).count() == 2 && cs.len() > 2)
                        .then_some((f, li, lp))
                })
            })
            .expect("the top face's loop, with the slit on it");
        assert!(!slit_loop(&u, top, lp));
        u.face_mut(top).reversed ^= true;
        let wrong = format!("face {} loop {li} runs the wrong way", top.index());
        assert!(
            check(&u).iter().any(|i| i.message == wrong),
            "{:?}",
            check(&u)
        );
    }

    #[test]
    fn a_step_on_a_surface_whose_parameters_run_askew_is_measured_as_it_lies_in_space() {
        // A plane whose parameters run nearly opposite ways, as a blend's spline can near a
        // corner: a step along both moves the point little, though each alone moves it far.
        let (su, sv) = (Vec3::new(10.0, 0.0, 0.0), Vec3::new(-9.9, 0.5, 0.0));
        let net = vec![Vec3::ZERO, sv, su, su + sv];
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let s = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), net, None)
                .unwrap(),
        ));
        let (p, q) = (Vec2::new(0.2, 0.3), Vec2::new(0.21, 0.31));
        let apart = s.eval(p.x, p.y).dist(s.eval(q.x, q.y));
        assert!((carried(&s, p, q) - apart).abs() < 1e-12, "{apart}");
        // Each speed alone, as the strict test of a vertex weighs a gap, overstates it twentyfold.
        let each = (q.x - p.x).abs() * su.norm() + (q.y - p.y).abs() * sv.norm();
        assert!(each > 20.0 * apart);
    }

    #[test]
    fn a_step_across_a_fold_is_measured_by_how_far_the_surface_carries_it() {
        // S(u, v) = (u², v, 0) over −1 ≤ u ≤ 1 folds along u = 0: S(−a, v) = S(a, v). The straight
        // step from (−a, v) to (a, v) leaves the point by a² at most, at u = 0, and comes back.
        // The surface's rate at its start, 2a, says the step's 2a carries it 4a².
        let net: Vec<Vec3> = [1.0, -1.0, 1.0]
            .iter()
            .flat_map(|&x| [Vec3::new(x, 0.0, 0.0), Vec3::new(x, 1.0, 0.0)])
            .collect();
        let s = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new(
                (2, 1),
                (
                    vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0],
                    vec![0.0, 0.0, 1.0, 1.0],
                ),
                (3, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let a = 0.25;
        let (p, q) = (Vec2::new(-a, 0.5), Vec2::new(a, 0.5));
        assert!(s.eval(p.x, p.y).dist(s.eval(q.x, q.y)) < 1e-15);
        assert!((carried(&s, p, q) - a * a).abs() < 1e-15);
        let (_, su, _) = s.d1(p.x, p.y);
        assert!((su.norm() * (q.x - p.x) - 4.0 * a * a).abs() < 1e-12);
        // A whole period round a cylinder comes back too, by its width: no step to close a loop.
        let cyl = Surface::Cylinder(crate::geom::Cylinder {
            frame: Frame::new(Point3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            radius: 2.0,
        });
        let round = carried(
            &cyl,
            Vec2::new(0.0, 0.0),
            Vec2::new(std::f64::consts::TAU, 0.0),
        );
        assert!((round - 4.0).abs() < 1e-12, "{round}");
    }

    #[test]
    fn a_coedge_s_samples_end_exactly_at_its_edge_s_ends() {
        // Run backwards, `a + (z - a) * 1` falls an ulp short of `z` for this range, and a last
        // sample inside the edge is taken for an interior point: at a cone's apex its angle is
        // then any angle, and the loop seems not to close.
        let (t0, t1) = (-2.9474992780948828, 2.9474992780505347);
        for (a, z) in [(t1, t0), (t0, t1)] {
            for n in [1, 8, 64] {
                let ts = spaced(a, z, n);
                assert_eq!((ts[0], ts[n]), (a, z), "{n} steps from {a} to {z}");
            }
        }
    }

    fn fitted(points: &[Vec3]) -> Curve {
        let plane = |z: Vec3| {
            Surface::Plane(Plane {
                frame: Frame::from_axis(Vec3::ZERO, z).unwrap(),
            })
        };
        Curve::Intersection(Box::new(IntersectionCurve {
            approx: BSpline::interpolate(points).unwrap(),
            surfaces: [plane(Vec3::Z), plane(Vec3::Y)],
        }))
    }

    #[test]
    fn a_fitted_curve_that_doubles_back_folds_and_one_that_bends_does_not() {
        // Points along x that step back once, as scatter across a near-tangent band does, and
        // points round a quarter circle.
        let zigzag: Vec<Vec3> = [0.0, 1.0, 2.0, 1.9, 3.0, 4.0]
            .iter()
            .enumerate()
            .map(|(i, &x)| Vec3::new(x, 0.01 * i as f64, 0.0))
            .collect();
        let bend: Vec<Vec3> = (0..=8)
            .map(|k| {
                let a = std::f64::consts::FRAC_PI_2 * k as f64 / 8.0;
                Vec3::new(a.cos(), a.sin(), 0.0)
            })
            .collect();
        for (pts, folds) in [(zigzag, true), (bend, false)] {
            let c = fitted(&pts);
            let knots = c.spline().unwrap().knots();
            let range = (knots[0], knots[knots.len() - 1]);
            assert_eq!(fold(&c, range).is_some(), folds);
        }
    }

    fn helical_tooth() -> Brep {
        let mut pts = vec![Vec2::new(16.0, -1.0)];
        pts.extend((0..=6).map(|k| {
            let a = 0.04 / 3.0 * k as f64;
            Vec2::new(19.0 + 3.0 * a.sin(), 2.0 - 3.0 * a.cos())
        }));
        pts.extend([Vec2::new(19.5, 1.5), Vec2::new(16.0, 1.5)]);
        let twist = 10.0 * 15f64.to_radians().tan() / 18.0;
        let screw = crate::sweep::Helix {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            rise: 10.0 / twist,
            sign: 1.0,
        };
        let p = crate::profile::Profile::polygon(&pts, &["side"]);
        crate::sweep::helix(&p, &Frame::WORLD, &screw, twist, "tooth").unwrap()
    }

    // Faces two steps apart along a tooth's bent side, screwed as a helical gear's flank is, run
    // 0.04 apart all the way up: where the line to the surface tells a stretch apart, halving down
    // to the gap keeps nothing more of it, and both find the same stretches.
    #[test]
    fn a_stretch_told_apart_along_the_line_to_the_surface_is_one_halving_drops_too() {
        let b = helical_tooth();
        let mut cache = PairCache::default();
        let mut pairs = 0;
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            let whole = cache.edge_box(&b, e).unwrap();
            for y in b.face_ids() {
                let s = &b.face(y).surface;
                let bound = cache.face_box(&b, y);
                if !matches!(s, Surface::Nurbs(_)) || !boxes_meet(&whole, &bound) {
                    continue;
                }
                let at = |along| {
                    let mut boxes = CurveBoxes::default();
                    near_ranges_by(curve, edge.range, whole, s, &bound, along, &mut boxes)
                };
                assert_eq!(at(true), at(false));
                pairs += 1;
            }
        }
        assert!(pairs > 50, "{pairs}");
    }

    #[test]
    fn faces_round_the_line_where_two_holes_touch_leave_it_into_themselves_and_lie_apart() {
        // A plate less two holes of radius 1 whose axes are 2 apart: they touch along a line,
        // which four coedges use. A face that uses the line once leaves its middle toward any
        // point inside the face, a chord at most once round a cylinder from the edge.
        let (z, x) = (Vec3::Z, Vec3::X);
        let plate = crate::primitive::block(
            &Frame::new(Vec3::ZERO, z, x).unwrap(),
            Vec3::new(5.0, 3.0, 1.0),
            "p",
        )
        .unwrap();
        let hole = |cx: f64| {
            let f = Frame::new(Vec3::new(cx, 1.5, -1.0), z, x).unwrap();
            crate::primitive::cylinder(&f, 1.0, 3.0, "h").unwrap()
        };
        let one = crate::boolean::difference(&plate, &hole(1.5)).unwrap();
        let b = crate::boolean::difference(&one, &hole(3.5)).unwrap();
        assert!(check(&b).is_empty());
        let shared: Vec<EdgeId> = b
            .edge_ids()
            .filter(|&e| b.edge_uses(e).len() == 4)
            .collect();
        assert!(!shared.is_empty());
        for e in shared {
            let uses = b.edge_uses(e);
            let once = |c: &&CoedgeId| {
                let f = b.coedge_face(**c);
                uses.iter().filter(|&&o| b.coedge_face(o) == f).count() == 1
            };
            for &c in uses.iter().filter(once) {
                let (t0, t1) = b.edge(e).range;
                let mid = b.edge(e).curve.as_ref().unwrap().eval(0.5 * (t0 + t1));
                let d = face_domain(&b, b.coedge_face(c));
                let uv = d.interior_point().unwrap();
                let inside = d.surface.eval(uv.x, uv.y);
                assert!(into_face(&b, c).unwrap().dot(inside - mid) > 0.0);
            }
            assert_eq!(lying_on_each_other(&b, &Domains::new(&b), uses), None);
        }
    }

    fn at(x: f64, y: f64, z: f64) -> Frame {
        Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
    }

    fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
        crate::primitive::block(&at(o[0], o[1], o[2]), Vec3::from_array(size), "b").unwrap()
    }

    /// A copy of `b` with the faces of each shell `flip` picks turned inside out, as one solid of
    /// one shell when `merged`.
    fn rebuilt(b: &Brep, flip: impl Fn(ShellId) -> bool, merged: bool) -> Brep {
        use crate::topo::{CoedgeSpec, PCurve};
        let mut out = Brep::new();
        let vs: Vec<VertexId> = b
            .vertex_ids()
            .map(|v| out.add_vertex(b.vertex(v).point))
            .collect();
        let es: Vec<EdgeId> = b
            .edge_ids()
            .map(|e| {
                let x = b.edge(e);
                let (v0, v1) = (vs[x.start.index()], vs[x.end.index()]);
                match &x.curve {
                    Some(c) => out.add_edge(c.clone(), x.range, v0, v1),
                    None => out.add_degenerate_edge(v0, x.range),
                }
            })
            .collect();
        let mut all = Vec::new();
        for s in b.solid_ids() {
            let mut shells = Vec::new();
            for &sh in &b.solid(s).shells {
                let flip = flip(sh);
                let mut faces = Vec::new();
                for &f in &b.shell(sh).faces {
                    let face = b.face(f);
                    let names = face.names.iter().cloned();
                    let g = out.add_face(face.surface.clone(), face.reversed != flip, names);
                    for &lp in &face.loops {
                        let mut specs: Vec<CoedgeSpec> = b
                            .lp(lp)
                            .coedges
                            .iter()
                            .map(|&c| {
                                let co = b.coedge(c);
                                // A projected pcurve is seeded where its coedge starts.
                                let pcurve = match &co.pcurve {
                                    PCurve::Projected { .. } if flip => PCurve::Projected {
                                        seed: b.coedge_uvs(c, &coedge_params(b, c, 1))[1],
                                    },
                                    other => other.clone(),
                                };
                                CoedgeSpec {
                                    edge: es[co.edge.index()],
                                    reversed: co.reversed != flip,
                                    pcurve,
                                }
                            })
                            .collect();
                        if flip {
                            specs.reverse();
                        }
                        out.add_loop(g, specs);
                    }
                    faces.push(g);
                }
                if merged {
                    all.extend(faces);
                } else {
                    shells.push(out.add_shell(faces));
                }
            }
            if !merged {
                out.add_solid_of(shells, b.solid(s).outer);
            }
        }
        if merged {
            let sh = out.add_shell(all);
            out.add_solid(vec![sh]);
        }
        out.pair_radial();
        out
    }

    fn seen_outward(b: &Brep) -> Vec<bool> {
        let (domains, mut cache) = (Domains::new(b), PairCache::default());
        b.solid_ids()
            .map(|s| faces_outward(b, &domains, &mut cache, s))
            .collect()
    }

    /// The issues [`check`] finds in `b`, which are those the volume integral alone gives.
    fn cut_issues(b: &Brep) -> Vec<String> {
        let issues: Vec<String> = check(b).into_iter().map(|i| i.message).collect();
        let by_integral = checked(&Ctx::NONE, b, false, true, false, false, false, true).unwrap();
        let by_integral: Vec<String> = by_integral.into_iter().map(|i| i.message).collect();
        assert_eq!(issues, by_integral);
        issues
    }

    #[test]
    fn a_ray_shows_a_boolean_s_one_sheet_facing_outward_and_one_turned_inside_out_is_refused() {
        use crate::boolean::{difference, intersection, union};
        use crate::primitive::{cone, cylinder, sphere};
        let cube = || block([0.0; 3], [10.0; 3]);
        let bore = cylinder(&at(5.0, 5.0, -1.0), 3.0, 12.0, "h").unwrap();
        let ball = |x: f64| sphere(&at(x, 0.0, 0.0), 5.0, "s").unwrap();
        let spike = cone(&at(5.0, 5.0, 5.0), 4.0, 1.0, 9.0, "k").unwrap();
        let results = [
            union(&cube(), &block([5.0; 3], [10.0; 3])).unwrap(),
            intersection(&cube(), &bore).unwrap(),
            difference(&cube(), &bore).unwrap(),
            difference(&ball(0.0), &ball(4.0)).unwrap(),
            union(&cube(), &spike).unwrap(),
        ];
        for r in &results {
            assert_eq!(seen_outward(r), [true]);
            assert_eq!(cut_issues(r), Vec::<String>::new());
            // Inside out, every edge is still used twice in opposite ways and every loop runs its
            // face's way: only which side the sheet faces is wrong.
            let t = rebuilt(r, |_| true, false);
            assert_eq!(seen_outward(&t), [false]);
            assert!(measure::solid_volume_sign(&t, t.solid_ids().next().unwrap()) < 0.0);
            let issues = cut_issues(&t);
            assert_eq!(issues.len(), 1, "{issues:?}");
            assert!(issues[0].starts_with("solid 0 has volume -"), "{issues:?}");
            assert_eq!(
                issues,
                check(&t).into_iter().map(|i| i.message).collect::<Vec<_>>()
            );
        }
    }

    /// What the ray off each edge of `b` shows, followed through the faces it crosses.
    fn seen_off_edges(b: &Brep) -> Vec<Option<bool>> {
        let faces: Vec<FaceId> = b.face_ids().collect();
        let (domains, mut cache) = (Domains::new(b), PairCache::default());
        let boxes: Vec<Aabb> = faces.iter().map(|&f| cache.face_box(b, f)).collect();
        b.edge_ids()
            .filter_map(|e| ray_off_edge(b, e))
            .map(|ray| side_seen_along(b, &domains, &faces, &boxes, &ray, true))
            .collect()
    }

    #[test]
    fn a_ray_off_an_edge_of_a_sheet_turned_inside_out_shows_it_facing_in() {
        // Blocks of unequal sides, so that few rays along a diagonal leave through an edge.
        let (a, c) = (
            block([0.0; 3], [10.0, 7.0, 4.0]),
            block([5.0, 3.0, 2.0], [10.0, 7.0, 4.0]),
        );
        let r = crate::boolean::union(&a, &c).unwrap();
        // A ray that leaves through an edge decides nothing; none shows the wrong side.
        let seen = seen_off_edges(&r);
        assert!(seen.contains(&Some(true)), "{seen:?}");
        assert!(!seen.contains(&Some(false)), "{seen:?}");
        let seen = seen_off_edges(&rebuilt(&r, |_| true, false));
        assert!(seen.contains(&Some(false)), "{seen:?}");
        assert!(!seen.contains(&Some(true)), "{seen:?}");
    }

    #[test]
    fn a_ray_starts_off_convex_and_concave_edges_and_seams_but_not_off_a_knife_edge() {
        // A block less a block out of its corner has convex and concave edges; a ball has a seam.
        let notched =
            crate::boolean::difference(&block([0.0; 3], [10.0; 3]), &block([5.0; 3], [10.0; 3]))
                .unwrap();
        assert!(
            notched
                .edge_ids()
                .all(|e| ray_off_edge(&notched, e).is_some())
        );
        let seen = seen_off_edges(&notched);
        assert!(seen.iter().all(|s| *s != Some(false)), "{seen:?}");
        assert!(
            seen.iter().filter(|s| **s == Some(true)).count() >= 12,
            "{seen:?}"
        );
        let ball = crate::primitive::sphere(&at(0.0, 0.0, 0.0), 5.0, "s").unwrap();
        let seams: Vec<EdgeRay> = ball
            .edge_ids()
            .filter_map(|e| ray_off_edge(&ball, e))
            .collect();
        assert!(!seams.is_empty());
        assert!(seams.iter().all(|r| r.between[0] == r.between[1]));
        assert!(seen_off_edges(&ball).iter().all(|s| *s == Some(true)));
        // Two planes that meet at 1°, facing nearly opposite ways: no ray leaves both.
        let wedge = crate::sweep::extrude(
            &crate::profile::Profile::polygon(
                &[
                    Vec2::new(0.0, 0.0),
                    Vec2::new(10.0, 0.0),
                    Vec2::new(10.0, 10.0 * 1f64.to_radians().tan()),
                ],
                &["a", "b", "c"],
            ),
            &Frame::WORLD,
            3.0,
            "w",
        )
        .unwrap();
        assert!(wedge.edge_ids().any(|e| ray_off_edge(&wedge, e).is_none()));
        assert_eq!(seen_outward(&wedge), [true]);
        assert_eq!(cut_issues(&wedge), Vec::<String>::new());
        let issues = cut_issues(&rebuilt(&wedge, |_| true, false));
        assert_eq!(issues.len(), 1, "{issues:?}");
        assert!(issues[0].starts_with("solid 0 has volume -"), "{issues:?}");
    }

    #[test]
    fn a_solid_with_a_void_is_settled_by_its_volume_and_a_turned_shell_of_it_is_refused() {
        let hollow =
            crate::boolean::difference(&block([0.0; 3], [10.0; 3]), &block([3.0; 3], [4.0; 3]))
                .unwrap();
        let s = hollow.solid_ids().next().unwrap();
        let shells = hollow.solid(s).shells.clone();
        assert_eq!(shells.len(), 2);
        assert_eq!(seen_outward(&hollow), [false]);
        assert_eq!(cut_issues(&hollow), Vec::<String>::new());
        // The void turned to face outward, then the outer shell turned to face in.
        let void_out = rebuilt(&hollow, |sh| sh == shells[1], false);
        let issues = cut_issues(&void_out);
        assert!(
            issues
                .iter()
                .any(|m| m.contains("is a void turned inside out")),
            "{issues:?}"
        );
        let outer_in = rebuilt(&hollow, |sh| sh == shells[0], false);
        let issues = cut_issues(&outer_in);
        assert!(
            issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
            "{issues:?}"
        );
    }

    #[test]
    fn a_shell_of_two_sheets_is_settled_by_its_volume() {
        // Two blocks apart in one shell: a ray from a face of one says nothing of the other.
        let mut two = block([0.0; 3], [10.0; 3]);
        two.append(&block([20.0, 0.0, 0.0], [2.0; 3]));
        let small = two.shell_ids().nth(1).unwrap();
        for flip in [false, true] {
            let b = rebuilt(&two, |sh| flip && sh == small, true);
            let faces: Vec<FaceId> = b.face_ids().collect();
            assert!(!one_sheet(&b, &faces));
            assert_eq!(seen_outward(&b), [false]);
            assert_eq!(
                cut_issues(&b),
                check(&b).into_iter().map(|i| i.message).collect::<Vec<_>>()
            );
        }
        // The large block alone turned in leaves the shell's volume negative.
        let large = two.shell_ids().next().unwrap();
        let b = rebuilt(&two, |sh| sh == large, true);
        let issues = cut_issues(&b);
        assert!(
            issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
            "{issues:?}"
        );
    }

    #[test]
    fn a_sheet_that_touches_itself_along_an_edge_is_settled_by_its_volume() {
        // A plate less two holes that touch along a line, which four coedges use.
        let plate = block([0.0; 3], [5.0, 3.0, 1.0]);
        let hole = |x: f64| crate::primitive::cylinder(&at(x, 1.5, -1.0), 1.0, 3.0, "h").unwrap();
        let one = crate::boolean::difference(&plate, &hole(1.5)).unwrap();
        let b = crate::boolean::difference(&one, &hole(3.5)).unwrap();
        assert!(b.edge_ids().any(|e| b.edge_uses(e).len() == 4));
        assert_eq!(seen_outward(&b), [false]);
        assert_eq!(cut_issues(&b), Vec::<String>::new());
        let issues = cut_issues(&rebuilt(&b, |_| true, false));
        assert!(
            issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
            "{issues:?}"
        );
    }

    #[test]
    fn an_edge_along_a_face_s_boundary_from_one_of_its_vertices_to_another_meets_it() {
        // A square in z = 0 and a triangle standing on its side from corner to corner, the side
        // drawn twice: the triangle's foot is a second edge between the square's two corners,
        // along the square's own edge its whole length. It leaves neither corner to run beside
        // the boundary a little way: the faces meet along an edge they do not share.
        let square: &[[f64; 3]] = &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
        ];
        let triangle: &[[f64; 3]] = &[[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.0, 1.0]];
        let b = flat_sheet(&[square, triangle]);
        let faces: Vec<FaceId> = b.face_ids().collect();
        let (fa, fb) = (faces[0], faces[1]);
        let own: Vec<VertexId> = face_edges(&b, fa)
            .into_iter()
            .flat_map(|(_, e)| [b.edge(e).start, b.edge(e).end])
            .collect();
        let of_square: Vec<EdgeId> = face_edges(&b, fa).into_iter().map(|(_, e)| e).collect();
        let foot = face_edges(&b, fb)
            .into_iter()
            .map(|(_, e)| e)
            .find(|&e| {
                let ends = [b.edge(e).start, b.edge(e).end].map(|v| b.vertex(v).point);
                ends.contains(&Vec3::ZERO) && ends.contains(&Vec3::new(2.0, 0.0, 0.0))
            })
            .unwrap();
        assert!(!of_square.contains(&foot), "the side is drawn twice");
        let mut cache = PairCache::default();
        let bound = cache.face_box(&b, fa);
        let hit = edge_meets_face(&b, foot, fa, &bound, &own, &mut cache);
        assert!(hit.is_some());
    }

    #[test]
    fn an_edge_out_of_a_shared_vertex_meets_a_face_it_lies_across_and_not_one_it_runs_beside() {
        // A square in z = 0, and a triangle standing on its corner at the origin. Along the
        // square's diagonal the triangle's foot lies in the square's surface inside it; along the
        // square's side it lies on the square's boundary, which it leaves no inside to meet.
        let square: &[[f64; 3]] = &[
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
        ];
        for (foot, meets) in [([1.0, 1.0, 0.0], true), ([1.0, 0.0, 0.0], false)] {
            let triangle: &[[f64; 3]] = &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], foot];
            let b = flat_sheet(&[square, triangle]);
            let faces: Vec<FaceId> = b.face_ids().collect();
            let (fa, fb) = (faces[0], faces[1]);
            let own: Vec<VertexId> = face_edges(&b, fa)
                .into_iter()
                .flat_map(|(_, e)| [b.edge(e).start, b.edge(e).end])
                .collect();
            let mut cache = PairCache::default();
            let bound = cache.face_box(&b, fa);
            let foot = Vec3::from_array(foot);
            let along = face_edges(&b, fb)
                .into_iter()
                .map(|(_, e)| e)
                .find(|&e| {
                    let x = b.edge(e);
                    [x.start, x.end].map(|v| b.vertex(v).point).contains(&foot)
                        && [x.start, x.end]
                            .map(|v| b.vertex(v).point)
                            .contains(&Vec3::ZERO)
                })
                .unwrap();
            let hit = edge_meets_face(&b, along, fa, &bound, &own, &mut cache);
            assert_eq!(hit.is_some(), meets, "foot {foot:?}: {hit:?}");
        }
    }

    /// One solid of one shell of flat faces, each given by its corners in order, counter-clockwise
    /// seen from the side its normal points to.
    fn flat_sheet(faces: &[&[[f64; 3]]]) -> Brep {
        use crate::geom::{Line, Plane};
        use crate::topo::{CoedgeSpec, PCurve};
        let mut b = Brep::new();
        let mut verts: Vec<(Vec3, VertexId)> = Vec::new();
        let mut edges: HashMap<(VertexId, VertexId), EdgeId> = HashMap::default();
        let mut ids = Vec::new();
        for corners in faces {
            let pts: Vec<Vec3> = corners.iter().map(|c| Vec3::from_array(*c)).collect();
            let n = pts.len();
            let mut normal = Vec3::ZERO;
            for i in 0..n {
                normal += pts[i].cross(pts[(i + 1) % n]);
            }
            let frame = Frame::new(pts[0], normal, pts[1] - pts[0]).unwrap();
            let f = b.add_face(Surface::Plane(Plane { frame }), false, std::iter::empty());
            let mut specs = Vec::new();
            for i in 0..n {
                let mut vertex = |b: &mut Brep, p: Vec3| {
                    if let Some(&(_, v)) = verts.iter().find(|(x, _)| x.dist(p) < 1e-9) {
                        return v;
                    }
                    let v = b.add_vertex(p);
                    verts.push((p, v));
                    v
                };
                let (p, q) = (pts[i], pts[(i + 1) % n]);
                let (v, w) = (vertex(&mut b, p), vertex(&mut b, q));
                let line = |o: Vec3, to: Vec3| Line {
                    origin: o,
                    dir: (to - o).unit().unwrap(),
                };
                let (edge, reversed, along) = match edges.get(&(w, v)) {
                    Some(&e) => (e, true, line(q, p)),
                    None => {
                        let e = b.add_edge(Curve::Line(line(p, q)), (0.0, p.dist(q)), v, w);
                        edges.insert((v, w), e);
                        (e, false, line(p, q))
                    }
                };
                let (o, d) = (frame.to_local(along.origin), frame.dir_to_local(along.dir));
                let pcurve = PCurve::Affine {
                    origin: Vec2::new(o.x, o.y),
                    dir: Vec2::new(d.x, d.y),
                };
                specs.push(CoedgeSpec {
                    edge,
                    reversed,
                    pcurve,
                });
            }
            b.add_loop(f, specs);
            ids.push(f);
        }
        let shell = b.add_shell(ids);
        b.add_solid(vec![shell]);
        b.pair_radial();
        b
    }

    /// A 3 × 1 × 1 block facing outward and a 1 × 2 × 2 block facing inward, corner to corner
    /// along the line from (2, 0, 0) to (3, 0, 0), as one sheet: the first block's floor and the
    /// second's roof are one L-shaped face in the plane z = 0, and the first's front and the
    /// second's back one in the plane y = 0. The two share the edge from the origin to (2, 0, 0)
    /// and pass through each other along the line beyond it, which is inside both.
    fn two_lobes() -> Brep {
        flat_sheet(&[
            &[
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [3.0, 1.0, 0.0],
                [3.0, 0.0, 0.0],
                [3.0, -2.0, 0.0],
                [2.0, -2.0, 0.0],
                [2.0, 0.0, 0.0],
            ],
            &[
                [0.0, 0.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 0.0, -2.0],
                [3.0, 0.0, -2.0],
                [3.0, 0.0, 0.0],
                [3.0, 0.0, 1.0],
                [0.0, 0.0, 1.0],
            ],
            &[
                [0.0, 0.0, 1.0],
                [3.0, 0.0, 1.0],
                [3.0, 1.0, 1.0],
                [0.0, 1.0, 1.0],
            ],
            &[
                [0.0, 1.0, 0.0],
                [0.0, 1.0, 1.0],
                [3.0, 1.0, 1.0],
                [3.0, 1.0, 0.0],
            ],
            &[
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [0.0, 1.0, 0.0],
            ],
            &[
                [3.0, 0.0, 0.0],
                [3.0, 1.0, 0.0],
                [3.0, 1.0, 1.0],
                [3.0, 0.0, 1.0],
            ],
            &[
                [3.0, -2.0, 0.0],
                [3.0, 0.0, 0.0],
                [3.0, 0.0, -2.0],
                [3.0, -2.0, -2.0],
            ],
            &[
                [2.0, 0.0, 0.0],
                [2.0, -2.0, 0.0],
                [2.0, -2.0, -2.0],
                [2.0, 0.0, -2.0],
            ],
            &[
                [2.0, -2.0, 0.0],
                [3.0, -2.0, 0.0],
                [3.0, -2.0, -2.0],
                [2.0, -2.0, -2.0],
            ],
            &[
                [2.0, 0.0, -2.0],
                [2.0, -2.0, -2.0],
                [3.0, -2.0, -2.0],
                [3.0, 0.0, -2.0],
            ],
        ])
    }

    #[test]
    fn a_sheet_whose_edge_sharing_faces_cross_elsewhere_is_settled_by_its_volume() {
        let b = two_lobes();
        let s = b.solid_ids().next().unwrap();
        assert!((measure::solid_volume(&b, s) + 1.0).abs() < 1e-12);
        // Every edge is used twice in opposite ways, every loop runs its face's way, and no two
        // faces that share no edge meet: only the volume's sign is wrong.
        let faces: Vec<FaceId> = b.face_ids().collect();
        assert!(one_sheet(&b, &faces));
        let mut open = IdSet::default();
        let found = crossings(
            &Ctx::NONE,
            &b,
            false,
            &mut PairCache::default(),
            Some(&mut open),
            &|_| false,
        )
        .unwrap();
        assert!(found.is_empty() && open.is_empty());
        // The rays off the outward block's edges see nothing.
        assert!(seen_off_edges(&b).contains(&Some(true)));
        assert_eq!(seen_outward(&b), [false]);
        let issues = cut_issues(&b);
        assert_eq!(issues.len(), 1, "{issues:?}");
        assert!(issues[0].starts_with("solid 0 has volume -1"), "{issues:?}");
        // The edge-sharing pair that crosses is the only one not recorded as meeting nowhere else.
        let beside = |f: FaceId| -> Vec<u64> {
            let found = b.memo(f).beside.lock().unwrap();
            found.iter().map(|(other, _)| *other).collect()
        };
        assert!(!beside(faces[0]).contains(&b.memo(faces[1]).id));
        // A sound block's faces are all recorded once it is checked.
        let sound = block([0.0; 3], [1.0; 3]);
        assert_eq!(seen_outward(&sound), [true]);
        let recorded = |f: FaceId| sound.memo(f).beside.lock().unwrap().len();
        assert!(sound.face_ids().all(|f| recorded(f) == 4));
    }

    #[test]
    fn the_ray_and_the_integral_give_the_same_issues_of_sound_and_broken_solids() {
        use crate::boolean::{difference, union};
        let cube = || block([0.0; 3], [10.0; 3]);
        let bored = {
            let bore = crate::primitive::cylinder(&at(5.0, 5.0, -1.0), 3.0, 12.0, "h").unwrap();
            difference(&cube(), &bore).unwrap()
        };
        let hollow = difference(&cube(), &block([3.0; 3], [4.0; 3])).unwrap();
        let shells = hollow
            .solid(hollow.solid_ids().next().unwrap())
            .shells
            .clone();
        let joined = union(&cube(), &block([5.0; 3], [10.0; 3])).unwrap();
        // Two blocks that pass through each other, one inside another, and two apart.
        let with = |o: [f64; 3], size: [f64; 3]| {
            let mut b = cube();
            b.append(&block(o, size));
            b
        };
        let (through, inside) = (with([5.0; 3], [10.0; 3]), with([3.0; 3], [4.0; 3]));
        let apart = with([20.0, 0.0, 0.0], [2.0; 3]);
        let small = apart.shell_ids().nth(1).unwrap();
        let solids = [
            (cube(), 0),
            (bored.clone(), 0),
            (joined.clone(), 0),
            (hollow.clone(), 0),
            (apart.clone(), 0),
            (rebuilt(&bored, |_| true, false), 1),
            (rebuilt(&joined, |_| true, false), 1),
            (rebuilt(&hollow, |sh| sh == shells[1], false), 1),
            (rebuilt(&hollow, |sh| sh == shells[0], false), 1),
            (rebuilt(&apart, |sh| sh == small, false), 1),
            (rebuilt(&apart, |_| false, true), 0),
            (two_lobes(), 1),
            (through, 1),
            (inside, 1),
        ];
        for (b, least) in &solids {
            // `cut_issues` compares the ray's issues with the integral's.
            let issues = cut_issues(b);
            assert!(
                issues.len() >= *least && (*least > 0 || issues.is_empty()),
                "{issues:?}"
            );
            let each: Vec<Issue> = check_each(b);
            assert_eq!(
                each,
                checked(&Ctx::NONE, b, true, true, false, false, false, true).unwrap()
            );
        }
    }

    /// The ball of radius 5 about the origin bounded by one face, a biquadratic rational spline
    /// with a seam and a pole at each end.
    fn spline_ball() -> Brep {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let round = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let meridian = [(0.0, -5.0), (5.0, -5.0), (5.0, 0.0), (5.0, 5.0), (0.0, 5.0)];
        let (mut net, mut weights) = (Vec::new(), Vec::new());
        for (i, &(x, y)) in round.iter().enumerate() {
            for (j, &(rho, z)) in meridian.iter().enumerate() {
                net.push(Vec3::new(rho * x, rho * y, z));
                let w = |k: usize| if k.is_multiple_of(2) { 1.0 } else { h };
                weights.push(w(i) * w(j));
            }
        }
        let about = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let along = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
        let skin = NurbsSurface::new((2, 2), (about, along), (9, 5), net, Some(weights)).unwrap();
        let piece = crate::sew::Piece::whole(skin, "skin").unwrap();
        crate::sew::sew(&[piece], 0.0, "ball").unwrap()
    }

    #[test]
    fn a_spline_face_is_not_searched_for_crossing_itself_and_leaves_its_sheet_to_its_volume() {
        let ball = spline_ball();
        assert_eq!(ball.face_count(), 1);
        let grown = crate::edit::offset(&ball, 2.0, "grow").unwrap();
        for b in [&ball, &grown] {
            assert!(
                b.face_ids()
                    .all(|f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            );
            // The ray off its seam sees it facing outward, and is not believed.
            assert!(seen_off_edges(b).contains(&Some(true)));
            assert_eq!(seen_outward(b), [false]);
            assert_eq!(cut_issues(b), Vec::<String>::new());
            let t = rebuilt(b, |_| true, false);
            let issues = cut_issues(&t);
            assert!(
                issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
                "{issues:?}"
            );
        }
    }

    /// A patch of the cylinder of radius 1 about `frame`'s z axis, from angle `u.0` to `u.1` and
    /// height `v.0` to `v.1`, its two straight sides each cut in two at height 0. Vertices are
    /// shared with those already in `b` at the same points.
    fn cylinder_patch(b: &mut Brep, frame: Frame, u: (f64, f64), v: (f64, f64)) -> FaceId {
        use crate::geom::{Circle, Cylinder, Line};
        use crate::topo::{CoedgeSpec, PCurve};
        let surface = Surface::Cylinder(Cylinder { frame, radius: 1.0 });
        let at = |u: f64, v: f64| surface.eval(u, v);
        let vertex = |b: &mut Brep, p: Vec3| {
            let found = b.vertex_ids().find(|&w| b.vertex(w).point.dist(p) < 1e-9);
            found.unwrap_or_else(|| b.add_vertex(p))
        };
        let arc = |b: &mut Brep, h: f64, ends: (VertexId, VertexId)| {
            let ring = Circle {
                frame: Frame::new(frame.origin + frame.z * h, frame.z, frame.x).unwrap(),
                radius: 1.0,
            };
            let e = b.add_edge(Curve::Circle(ring), u, ends.0, ends.1);
            let (origin, dir) = (Vec2::new(0.0, h), Vec2::new(1.0, 0.0));
            (e, PCurve::Affine { origin, dir })
        };
        let rule = |b: &mut Brep, angle: f64, span: (f64, f64), ends: (VertexId, VertexId)| {
            let line = Line {
                origin: at(angle, 0.0),
                dir: frame.z,
            };
            let e = b.add_edge(Curve::Line(line), span, ends.0, ends.1);
            let (origin, dir) = (Vec2::new(angle, 0.0), Vec2::new(0.0, 1.0));
            (e, PCurve::Affine { origin, dir })
        };
        let corner = |b: &mut Brep, u: f64, v: f64| vertex(b, at(u, v));
        let low = (corner(b, u.0, v.0), corner(b, u.1, v.0));
        let mid = (corner(b, u.0, 0.0), corner(b, u.1, 0.0));
        let high = (corner(b, u.0, v.1), corner(b, u.1, v.1));
        let sides = [
            (arc(b, v.0, low), false),
            (rule(b, u.1, (v.0, 0.0), (low.1, mid.1)), false),
            (rule(b, u.1, (0.0, v.1), (mid.1, high.1)), false),
            (arc(b, v.1, high), true),
            (rule(b, u.0, (0.0, v.1), (mid.0, high.0)), true),
            (rule(b, u.0, (v.0, 0.0), (low.0, mid.0)), true),
        ];
        let f = b.add_face(surface.clone(), false, std::iter::empty());
        let specs = sides
            .into_iter()
            .map(|((edge, pcurve), reversed)| CoedgeSpec {
                edge,
                reversed,
                pcurve,
            })
            .collect();
        b.add_loop(f, specs);
        f
    }

    #[test]
    fn faces_that_cross_out_of_a_vertex_where_their_surfaces_touch_are_found() {
        use std::f64::consts::PI;
        // Half of each of two cylinders of radius 1 whose axes cross at the origin. The surfaces
        // touch at (0, 1, 0) and (0, -1, 0), vertices of both halves, and the halves pass through
        // each other along half an ellipse from one to the other, which no edge of either meets.
        let mut b = Brep::new();
        let upright = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
        let level = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
        let fa = cylinder_patch(&mut b, upright, (0.5 * PI, 1.5 * PI), (-1.5, 1.5));
        let fb = cylinder_patch(&mut b, level, (PI, 2.0 * PI), (-1.5, 1.5));
        b.add_shell(vec![fa, fb]);
        let vertices = |f: FaceId| -> Vec<VertexId> {
            let ends = |(_, e): PlacedEdge| [b.edge(e).start, b.edge(e).end];
            face_edges(&b, f).into_iter().flat_map(ends).collect()
        };
        let (va, vb) = (vertices(fa), vertices(fb));
        let both: HashSet<VertexId> = va.iter().copied().filter(|v| vb.contains(v)).collect();
        assert_eq!(both.len(), 2);
        let mut cache = PairCache::default();
        // No edge of either meets the other, and the step out of a shared vertex is not taken
        // where the surfaces touch.
        let boxes = [cache.face_box(&b, fa), cache.face_box(&b, fb)];
        for (x, y, bound, own) in [(fa, fb, boxes[1], &vb), (fb, fa, boxes[0], &va)] {
            for (_, e) in face_edges(&b, x) {
                assert_eq!(edge_meets_face(&b, e, y, &bound, own, &mut cache), None);
            }
        }
        assert_eq!(
            crossing_from_shared_vertex(&b, (fa, fb), (&va, &vb), &mut cache),
            None
        );
        let Hidden::At(p) = hidden_crossing(&b, (fa, fb), (&va, &vb), &[], &mut cache) else {
            panic!("the crossing along the ellipse was not found");
        };
        assert!((p.x - p.z).abs() < 1e-9 && p.x < -0.5, "{p:?}");
        let found = crossings(
            &Ctx::NONE,
            &b,
            false,
            &mut PairCache::default(),
            Some(&mut IdSet::default()),
            &|_| false,
        )
        .unwrap();
        assert_eq!(found.len(), 1);
        assert!(found[0].through);
        // What the edges and the shared vertices alone show is nothing.
        assert!(
            crossings(
                &Ctx::NONE,
                &b,
                false,
                &mut PairCache::default(),
                None,
                &|_| false
            )
            .unwrap()
            .is_empty()
        );
    }

    #[test]
    fn spline_faces_that_share_an_edge_are_not_searched_and_leave_the_sheet_to_its_volume() {
        use crate::loft::{Section, loft};
        let section = |w: f64, h: f64, z: f64| Section {
            profile: crate::profile::Profile::rect(Vec2::ZERO, w, h),
            frame: at(0.0, 0.0, z),
        };
        // A waisted loft through three rectangles, whole and with a slot cut into one side.
        let sections = [
            section(20.0, 10.0, 0.0),
            section(10.0, 6.0, 4.0),
            section(16.0, 8.0, 8.0),
        ];
        let waisted = loft(&sections, false, "lf").unwrap();
        let slot = block([0.0, -10.0, 2.0], [20.0, 20.0, 3.0]);
        let slotted = crate::boolean::difference(&waisted, &slot).unwrap();
        for b in [&waisted, &slotted] {
            assert!(
                b.face_ids()
                    .any(|f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            );
            // The rays off its edges see it facing outward, and none the other way.
            let seen = seen_off_edges(b);
            assert!(
                seen.contains(&Some(true)) && !seen.contains(&Some(false)),
                "{seen:?}"
            );
            assert_eq!(seen_outward(b), [false]);
            assert_eq!(cut_issues(b), Vec::<String>::new());
            let t = rebuilt(b, |_| true, false);
            assert!(!seen_off_edges(&t).contains(&Some(true)));
            let issues = cut_issues(&t);
            assert!(
                issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
                "{issues:?}"
            );
        }
    }

    #[test]
    fn what_each_operation_builds_is_settled_as_its_volume_settles_it_and_refused_turned() {
        use crate::loft::{Section, loft};
        use crate::primitive::{cone, cylinder, sphere, torus};
        use crate::profile::Profile;
        let cube = block([0.0; 3], [10.0; 3]);
        let top = cube
            .face_ids()
            .find(|&f| measure::face_centroid(&cube, f).z > 9.0)
            .unwrap();
        let section = |w: f64, z: f64| Section {
            profile: Profile::rect(Vec2::ZERO, w, w),
            frame: at(0.0, 0.0, z),
        };
        let wall = crate::edit::Wall::Inward;
        // Each with whether a ray settles it: all its faces lie on analytic surfaces, or it has
        // one face.
        let built = [
            (cube.clone(), true),
            (cylinder(&at(0.0, 0.0, 0.0), 3.0, 8.0, "c").unwrap(), true),
            (sphere(&at(0.0, 0.0, 0.0), 4.0, "s").unwrap(), true),
            (cone(&at(0.0, 0.0, 0.0), 4.0, 1.0, 6.0, "k").unwrap(), true),
            (torus(&at(0.0, 0.0, 0.0), 5.0, 1.0, "t").unwrap(), true),
            (
                crate::sweep::extrude(
                    &Profile::circle(Vec2::ZERO, 6.0),
                    &at(0.0, 0.0, 0.0),
                    4.0,
                    "e",
                )
                .unwrap(),
                true,
            ),
            (
                loft(&[section(10.0, 0.0), section(6.0, 5.0)], true, "f").unwrap(),
                true,
            ),
            (crate::edit::offset(&cube, 1.0, "grow").unwrap(), true),
            (crate::edit::offset(&cube, -1.0, "shrink").unwrap(), true),
            (
                crate::edit::shell(&cube, &[top], 1.0, wall, "cup").unwrap(),
                true,
            ),
            (
                crate::blend::fillet(&cube, &[("b.end", "b.u_min")], 2.0, "r").unwrap(),
                true,
            ),
            (
                crate::blend::chamfer(&cube, &[("b.end", "b.u_min")], 2.0, "c").unwrap(),
                true,
            ),
            (
                loft(
                    &[section(10.0, 0.0), section(4.0, 4.0), section(8.0, 8.0)],
                    false,
                    "w",
                )
                .unwrap(),
                false,
            ),
        ];
        for (b, by_ray) in &built {
            assert_eq!(seen_outward(b), [*by_ray]);
            assert_eq!(cut_issues(b), Vec::<String>::new());
            let t = rebuilt(b, |_| true, false);
            assert_eq!(seen_outward(&t), [false]);
            let issues = cut_issues(&t);
            assert!(
                issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
                "{issues:?}"
            );
        }
    }

    /// Two balls of radius 5 whose centres are 9.5 apart, each with its poles and its seam turned
    /// away from the other: they pass through each other along a circle inside both faces, which
    /// no edge of either reaches.
    fn two_balls() -> Brep {
        let ball = |x: f64, seam: f64| {
            let f = Frame::new(Vec3::new(x, 0.0, 0.0), Vec3::Z, Vec3::Y * seam).unwrap();
            crate::primitive::sphere(&f, 5.0, "s").unwrap()
        };
        let mut b = ball(0.0, 1.0);
        b.append(&ball(9.5, -1.0));
        b
    }

    #[test]
    fn two_curved_faces_that_cross_along_a_closed_curve_inside_both_are_found() {
        let b = two_balls();
        // No edge of either ball meets the other, and they share no vertex.
        assert!(
            crossings(
                &Ctx::NONE,
                &b,
                false,
                &mut PairCache::default(),
                None,
                &|_| false
            )
            .unwrap()
            .is_empty()
        );
        let issues = cut_issues(&b);
        assert_eq!(issues.len(), 1, "{issues:?}");
        assert!(
            issues[0].starts_with("faces 0 and 1 share no edge but meet at (4.75"),
            "{issues:?}"
        );
        // Balls that only come near each other are left alone.
        let mut near = crate::primitive::sphere(&at(0.0, 0.0, 0.0), 5.0, "s").unwrap();
        near.append(&crate::primitive::sphere(&at(10.5, 0.0, 0.0), 5.0, "s").unwrap());
        assert_eq!(cut_issues(&near), Vec::<String>::new());
    }

    #[test]
    fn an_edge_is_taken_not_to_cross_itself_only_where_its_control_points_show_it() {
        let edge = |points: &[[f64; 3]], closed: bool| {
            let points: Vec<Vec3> = points.iter().map(|q| Vec3::from_array(*q)).collect();
            let curve = match closed {
                true => BSpline::interpolate_periodic(&points).unwrap(),
                false => BSpline::interpolate(&points).unwrap(),
            };
            let range = curve.domain();
            let mut b = Brep::new();
            let (v, w) = (
                b.add_vertex(curve.eval(range.0)),
                b.add_vertex(curve.eval(range.1)),
            );
            let e = b.add_edge(Curve::BSpline(curve), range, v, w);
            edge_is_simple(&b, e)
        };
        // A shallow arc runs one way along its chord.
        assert!(edge(
            &[
                [0.0, 0.0, 0.0],
                [1.0, 0.4, 0.0],
                [2.0, 0.5, 0.2],
                [3.0, 0.0, 0.0]
            ],
            false
        ));
        // A loop back over itself does not, and turns both ways about its middle.
        let looped = [
            [0.0, 0.0, 0.0],
            [3.0, 3.0, 0.0],
            [0.0, 3.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        assert!(!edge(&looped, false));
        // A closed curve once round its middle turns one way for one turn.
        let ring = |n: usize, turns: f64| -> Vec<[f64; 3]> {
            let at = |k: usize| std::f64::consts::TAU * turns * k as f64 / n as f64;
            (0..n)
                .map(|k| {
                    [
                        3.0 * at(k).cos(),
                        2.0 * at(k).sin(),
                        0.3 * (2.0 * at(k)).cos(),
                    ]
                })
                .collect()
        };
        assert!(edge(&ring(12, 1.0), true));
        // A figure of eight is not taken so.
        let eight: Vec<[f64; 3]> = (0..12)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / 12.0;
                [3.0 * a.sin(), 2.0 * (2.0 * a).sin(), 0.0]
            })
            .collect();
        assert!(!edge(&eight, true));
        // Every edge of a rod drilled across by a thinner one is, the saddle-shaped rims too. The
        // curves its two cylinders meet in are fitted, which costs as much as cutting them did, so
        // they are not asked for and the sheet is left to its volume.
        let rod = crate::primitive::cylinder(&at(0.0, 0.0, -5.0), 3.0, 10.0, "rod").unwrap();
        let across = Frame::new(Vec3::new(-6.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let drill = crate::primitive::cylinder(&across, 1.0, 12.0, "drill").unwrap();
        let drilled = crate::boolean::difference(&rod, &drill).unwrap();
        let fitted = |e: &EdgeId| matches!(drilled.edge(*e).curve, Some(Curve::Intersection(_)));
        assert!(drilled.edge_ids().filter(fitted).count() >= 2);
        assert!(drilled.edge_ids().all(|e| edge_is_simple(&drilled, e)));
        let faces: Vec<FaceId> = drilled.face_ids().collect();
        assert!(boundaries_simple(&drilled, &faces));
        assert_eq!(seen_outward(&drilled), [false]);
        assert_eq!(cut_issues(&drilled), Vec::<String>::new());
    }

    #[test]
    fn a_ray_decides_nothing_past_a_face_whose_crossings_are_not_known() {
        use crate::profile::{NamedSegment, Profile, ProfileLoop, Segment};
        let under = |b: &Brep| {
            let mid = |e: &EdgeId| {
                let edge = b.edge(*e);
                let c = edge.curve.as_ref().unwrap();
                c.eval(0.5 * (edge.range.0 + edge.range.1))
            };
            let e = b
                .edge_ids()
                .find(|e| mid(e).dist(Vec3::new(0.0, 5.0, 10.0)) < 1e-9);
            ray_off_edge(b, e.unwrap()).unwrap()
        };
        let seen = |b: &Brep, across: bool| {
            let faces: Vec<FaceId> = b.face_ids().collect();
            let (domains, mut cache) = (Domains::new(b), PairCache::default());
            let boxes: Vec<Aabb> = faces.iter().map(|&f| cache.face_box(b, f)).collect();
            side_seen_along(b, &domains, &faces, &boxes, &under(b), across)
        };
        // An elliptic post above a block's edge, where the ray off that edge passes through it.
        let half = |start: f64, name: &str| {
            let arc = Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: 3.0,
                minor: 1.0,
                start,
                sweep: std::f64::consts::PI,
            };
            NamedSegment::new(arc, name)
        };
        let outline = Profile {
            loops: vec![ProfileLoop {
                segments: vec![half(0.0, "a"), half(std::f64::consts::PI, "b")],
            }],
        };
        let post = crate::sweep::extrude(&outline, &at(-3.0, 5.0, 12.0), 2.0, "p").unwrap();
        assert!(
            post.face_ids()
                .any(|f| !line_crossings_known(&post.face(f).surface))
        );
        let mut b = block([0.0; 3], [10.0; 3]);
        b.append(&post);
        assert_eq!(seen(&b, false), None);
        assert_eq!(seen(&b, true), None);
        // A ring there instead, through whose hole the ray passes: its quartic has no root.
        let mut b = block([0.0; 3], [10.0; 3]);
        b.append(&crate::primitive::torus(&at(-3.0, 5.0, 13.0), 3.0, 1.0, "r").unwrap());
        assert_eq!(seen(&b, false), Some(true));
        // The ring moved so that the ray passes through its tube: a crossing no closed form
        // gives is not followed.
        let mut b = block([0.0; 3], [10.0; 3]);
        b.append(&crate::primitive::torus(&at(-6.0, 5.0, 13.0), 3.0, 1.0, "r").unwrap());
        assert_eq!(seen(&b, false), None);
        assert_eq!(seen(&b, true), None);
        // A ball there is crossed in and out, each crossing located in its face.
        let mut b = block([0.0; 3], [10.0; 3]);
        b.append(&crate::primitive::sphere(&at(-3.0, 5.2, 13.1), 1.0, "s").unwrap());
        assert_eq!(seen(&b, false), None);
        assert_eq!(seen(&b, true), Some(true));
        // A ring half sunk in a plate's top: the plate's edges look away from it, and the sheet
        // turned inside out is still refused.
        let plate = block([0.0; 3], [10.0, 10.0, 2.0]);
        let ring = crate::primitive::torus(&at(5.0, 5.0, 2.0), 3.0, 1.0, "r").unwrap();
        let b = crate::boolean::union(&plate, &ring).unwrap();
        assert_eq!(seen_outward(&b), [true]);
        let t = rebuilt(&b, |_| true, false);
        assert_eq!(seen_outward(&t), [false]);
        let issues = cut_issues(&t);
        assert!(
            issues.iter().any(|m| m.starts_with("solid 0 has volume -")),
            "{issues:?}"
        );
    }

    /// A ball of radius 10 with a cone on it, tangent to it along a circle of radius 8 at 6 from
    /// the centre, about the axis at the longitude `axis` in the equator, the apex 100/6 out
    /// along it, built by hand. The ball's face keeps its whole seam, the meridian in the half
    /// plane y = 0, x > 0, and the circle cuts a hole in it, shared with the cone. The circle,
    /// a `Circle` or, when `spline`, the same circle as a rational quadratic spline, starts at
    /// the angle `start` from the ball's axis round the cone's. Its angular radius is acos 0.6,
    /// so it reaches past the seam where the axis lies nearer the seam than that; a circle is
    /// parted into edges at the angles `splits`. The hole's
    /// loop closes in the ball's parameters, so the face's integrals are those of the ball less
    /// its cap: the solid holds the ball less the cap of height 4 and the cone, under their
    /// skins.
    fn ice_cream(axis: f64, start: f64, spline: bool, splits: &[f64]) -> Brep {
        use crate::geom::{Circle, Cone, Line, NurbsCurve};
        use crate::topo::{CoedgeSpec, PCurve};
        use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};
        let ball = crate::primitive::sphere(&Frame::WORLD, 10.0, "ball").unwrap();
        let mut b = Brep::new();
        let mut vs = HashMap::default();
        let mut vertex = |b: &mut Brep, v: VertexId| {
            *vs.entry(v)
                .or_insert_with(|| b.add_vertex(ball.vertex(v).point))
        };
        let mut es = HashMap::default();
        for e in ball.edge_ids() {
            let edge = ball.edge(e).clone();
            let (s, t) = (vertex(&mut b, edge.start), vertex(&mut b, edge.end));
            let x = match edge.curve {
                Some(c) => b.add_edge(c, edge.range, s, t),
                None => b.add_degenerate_edge(s, edge.range),
            };
            es.insert(e, x);
        }
        let [skin] = ball.face_ids().collect::<Vec<_>>()[..] else {
            unreachable!("a ball has one face")
        };
        let face = ball.face(skin);
        let nf = b.add_face(face.surface.clone(), face.reversed, face.names.clone());
        for &lp in &face.loops {
            let specs = ball
                .lp(lp)
                .coedges
                .iter()
                .map(|&c| {
                    let co = ball.coedge(c);
                    CoedgeSpec {
                        edge: es[&co.edge],
                        reversed: co.reversed,
                        pcurve: co.pcurve.clone(),
                    }
                })
                .collect();
            b.add_loop(nf, specs);
        }
        let a = Vec3::new(axis.cos(), axis.sin(), 0.0);
        let x = Vec3::Z * start.cos() + a.cross(Vec3::Z) * start.sin();
        let y = a.cross(x);
        let centre = a * 6.0;
        let first = centre + x * 8.0;
        let at = b.add_vertex(first);
        let apex = b.add_vertex(a * (100.0 / 6.0));
        let rim = if spline {
            let corners = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0)];
            let corners =
                corners
                    .into_iter()
                    .chain([(-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 0.0)]);
            let ctrl = corners
                .map(|(i, j)| centre + (x * i + y * j) * 8.0)
                .collect();
            let weights = (0..9)
                .map(|k| if k % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 })
                .collect();
            let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
            let knots = knots.map(|k| k * FRAC_PI_2).to_vec();
            let circle = NurbsCurve::new(2, knots, ctrl, Some(weights)).unwrap();
            Curve::Nurbs(Box::new(circle))
        } else {
            let frame = Frame::new(centre, a, x).unwrap();
            Curve::Circle(Circle { frame, radius: 8.0 })
        };
        let mut cuts = vec![0.0];
        cuts.extend_from_slice(splits);
        cuts.push(TAU);
        let mut corners = vec![at];
        corners.extend(splits.iter().map(|&t| b.add_vertex(rim.eval(t))));
        corners.push(at);
        let rims: Vec<EdgeId> = (0..cuts.len() - 1)
            .map(|k| {
                b.add_edge(
                    rim.clone(),
                    (cuts[k], cuts[k + 1]),
                    corners[k],
                    corners[k + 1],
                )
            })
            .collect();
        // The hole runs the circle backwards from its start, its longitude unwrapped as it goes.
        let longitude = |p: Point3| p.y.atan2(p.x);
        let mut u = longitude(first).rem_euclid(TAU);
        let mut last = TAU;
        let mut hole = Vec::new();
        for k in (0..rims.len()).rev() {
            let to = cuts[k + 1];
            for step in 1..=256 {
                let t = last + (to - last) * step as f64 / 256.0;
                let back = last + (to - last) * (step - 1) as f64 / 256.0;
                let turn = longitude(rim.eval(t)) - longitude(rim.eval(back));
                u += turn - TAU * (turn / TAU).round();
            }
            last = to;
            let p = rim.eval(to);
            hole.push(CoedgeSpec {
                edge: rims[k],
                reversed: true,
                pcurve: PCurve::Projected {
                    seed: Vec2::new(u, (p.z / 10.0).asin()),
                },
            });
        }
        b.add_loop(nf, hole);
        // The cone about the axis, its frame's z pointing away from the apex, through the rim at
        // v = 0 with u = −t, and its apex at v = −40/3.
        let cone = Surface::Cone(Cone {
            frame: Frame::new(centre, -a, x).unwrap(),
            radius: 8.0,
            half_angle: 0.75f64.atan(),
        });
        let tip = -40.0 / 3.0;
        let (line, len) = Line::through(a * (100.0 / 6.0), first).unwrap();
        let side = b.add_edge(Curve::Line(line), (0.0, len), apex, at);
        let point = b.add_degenerate_edge(apex, (0.0, TAU));
        let cf = b.add_face(cone, false, []);
        let affine = |origin: Vec2, dir: Vec2| PCurve::Affine { origin, dir };
        let around = |k: usize| {
            if spline {
                PCurve::Projected {
                    seed: Vec2::new(TAU - cuts[k], 0.0),
                }
            } else {
                affine(Vec2::new(TAU, 0.0), Vec2::new(-1.0, 0.0))
            }
        };
        let mut specs = vec![
            CoedgeSpec {
                edge: point,
                reversed: false,
                pcurve: affine(Vec2::new(0.0, tip), Vec2::new(1.0, 0.0)),
            },
            CoedgeSpec {
                edge: side,
                reversed: false,
                pcurve: affine(Vec2::new(TAU, tip), Vec2::new(0.0, 1.0)),
            },
        ];
        specs.extend(rims.iter().enumerate().map(|(k, &edge)| CoedgeSpec {
            edge,
            reversed: false,
            pcurve: around(k),
        }));
        specs.push(CoedgeSpec {
            edge: side,
            reversed: true,
            pcurve: affine(Vec2::new(0.0, tip), Vec2::new(0.0, 1.0)),
        });
        b.add_loop(cf, specs);
        let shell = b.add_shell(vec![nf, cf]);
        b.add_solid_of(vec![shell], 1);
        b.pair_radial();
        b
    }

    /// The issues `check` finds in [`ice_cream`], once its volume and area are seen to be the
    /// ball's less the cap and the cone's.
    fn ice_cream_issues(axis: f64, start: f64, spline: bool, splits: &[f64]) -> Vec<Issue> {
        use std::f64::consts::PI;
        let b = ice_cream(axis, start, spline, splits);
        let (cap, cone) = (
            PI * 16.0 * 26.0 / 3.0,
            PI * 64.0 * (40.0 / 3.0 - 8.0 / 3.0) / 3.0,
        );
        let volume = 4000.0 / 3.0 * PI - cap + cone;
        let area = 400.0 * PI - 80.0 * PI + PI * 8.0 * 40.0 / 3.0;
        let (v, a) = (measure::volume(&b), measure::area(&b));
        assert!((v - volume).abs() <= 1e-9 * volume, "{v} vs {volume}");
        assert!((a - area).abs() <= 1e-9 * area, "{a} vs {area}");
        check(&b)
    }

    fn crosses_seam(issues: &[Issue]) -> bool {
        issues
            .iter()
            .any(|i| i.message.contains("crosses its own seam"))
    }

    #[test]
    fn a_face_whose_boundary_crosses_its_own_seam_beside_a_tangent_face_is_reported() {
        // The cone along x, the circle from (6, 8, 0) through (6, 0, ±8) on the seam.
        let issues = ice_cream_issues(0.0, -FRAC_PI_2, false, &[]);
        assert!(crosses_seam(&issues), "{issues:?}");
    }

    /// The angular radius of [`ice_cream`]'s circle about its axis, seen from the ball's centre.
    const RIM: f64 = 0.927_295_218_001_612_2;

    #[test]
    fn a_rim_that_reaches_over_the_seam_and_back_within_a_sixteenth_of_it_is_reported() {
        // The axis 0.005 short of the circle's angular radius from the seam: the circle reaches
        // 0.05 over it about the equator, from 3.194 to 3.482 round it, both inside one
        // sixteenth of its turn, between π and 9π/8, where the circle starts at −9π/16.
        let issues = ice_cream_issues(RIM - 0.005, -9.0 * PI / 16.0, false, &[]);
        assert!(crosses_seam(&issues), "{issues:?}");
    }

    #[test]
    fn a_spline_rim_that_grazes_over_the_seam_is_reported() {
        // The same circle as a rational spline, its axis 1e-4 short, so it reaches 0.001 over
        // the seam between the angles 3.318 and 3.358, inside the spline's parameters from π
        // to 9π/8, which reach the angles π to 3.519.
        let issues = ice_cream_issues(RIM - 1e-4, -9.0 * PI / 16.0, true, &[]);
        assert!(crosses_seam(&issues), "{issues:?}");
    }

    #[test]
    fn a_rim_that_touches_the_seam_without_crossing_it_is_not_reported() {
        // The axis at the circle's angular radius: the circle touches the seam at (10, 0, 0)
        // and stays on one side, as a circle or as a spline.
        for spline in [false, true] {
            let issues = ice_cream_issues(RIM, -9.0 * PI / 16.0, spline, &[]);
            assert!(!crosses_seam(&issues), "spline {spline}: {issues:?}");
        }
    }

    #[test]
    fn a_rim_that_crosses_the_seam_at_its_vertices_is_reported() {
        // The first case's circle parted where it crosses the seam, at (6, 0, ±8): no edge
        // crosses the seam inside itself, and the loop crosses it at two of its vertices.
        let issues = ice_cream_issues(0.0, -FRAC_PI_2, false, &[FRAC_PI_2, 1.5 * PI]);
        assert!(crosses_seam(&issues), "{issues:?}");
    }

    #[test]
    fn a_rim_that_touches_the_seam_at_a_vertex_and_turns_back_is_not_reported() {
        // The circle that touches the seam at (10, 0, 0), parted there: both edges leave the
        // vertex to the same side.
        let issues = ice_cream_issues(RIM, -9.0 * PI / 16.0, false, &[17.0 * PI / 16.0]);
        assert!(!crosses_seam(&issues), "{issues:?}");
    }

    /// Everything the checker reports of `b`, by each of its entry points, twice: the second time
    /// from what the faces' memos kept of the first.
    fn everything_found(b: &Brep) -> Vec<String> {
        let mut out = Vec::new();
        for _ in 0..2 {
            out.push(format!("{:?}", check(b)));
            out.push(format!("{:?}", check_each(b)));
            out.push(format!("{:?}", check_to_first_in(&Ctx::NONE, b).unwrap()));
            out.push(format!("{:?}", check_structure(b)));
            out.push(format!("{:?}", check_sheet(b)));
            out.push(format!("{:?}", self_crossings(b)));
            out.push(format!(
                "{:?}",
                checked(&Ctx::NONE, b, false, true, false, false, false, true).unwrap()
            ));
        }
        out
    }

    #[test]
    fn what_the_checker_finds_does_not_depend_on_the_order_of_its_maps() {
        use crate::boolean::{difference, union};
        type Made = (&'static str, fn() -> Brep);
        let solids: Vec<Made> = vec![
            ("cube", || block([0.0; 3], [10.0; 3])),
            ("grown cube", || {
                crate::edit::offset(&block([0.0; 3], [2.3, 6.4, 5.0]), 1.02, "g").unwrap()
            }),
            ("shrunk cube", || {
                crate::edit::offset(&block([0.0; 3], [4.0, 6.0, 5.0]), -1.0, "s").unwrap()
            }),
            ("rounded edge", || {
                let cube = block([0.0; 3], [10.0; 3]);
                crate::blend::fillet(&cube, &[("b.end", "b.u_min")], 2.0, "r").unwrap()
            }),
            ("bored", || {
                let bore = crate::primitive::cylinder(&at(5.0, 5.0, -1.0), 3.0, 12.0, "h").unwrap();
                difference(&block([0.0; 3], [10.0; 3]), &bore).unwrap()
            }),
            ("hollow", || {
                difference(&block([0.0; 3], [10.0; 3]), &block([3.0; 3], [4.0; 3])).unwrap()
            }),
            ("joined", || {
                union(&block([0.0; 3], [10.0; 3]), &block([5.0; 3], [10.0; 3])).unwrap()
            }),
            ("crossed rods", || {
                let a = crate::primitive::cylinder(&at(0.0, 0.0, -5.0), 2.0, 10.0, "a").unwrap();
                let frame = Frame::new(Vec3::new(-5.0, 0.5, 0.0), Vec3::X, Vec3::Y).unwrap();
                let b = crate::primitive::cylinder(&frame, 1.5, 10.0, "b").unwrap();
                union(&a, &b).unwrap()
            }),
            ("turned inside out", || {
                rebuilt(&block([0.0; 3], [10.0; 3]), |_| true, false)
            }),
            ("passing through", || {
                let mut b = block([0.0; 3], [10.0; 3]);
                b.append(&block([5.0; 3], [10.0; 3]));
                b
            }),
            ("inside", || {
                let mut b = block([0.0; 3], [10.0; 3]);
                b.append(&block([3.0; 3], [4.0; 3]));
                b
            }),
            ("two lobes", two_lobes),
            ("two balls", two_balls),
            ("spline ball", spline_ball),
            ("rim over the seam", || {
                ice_cream(0.0, -FRAC_PI_2, false, &[])
            }),
            ("rim on the seam", || {
                ice_cream(RIM, -9.0 * PI / 16.0, false, &[17.0 * PI / 16.0])
            }),
        ];
        let set = |start: u64| HASH_START.with(|s| s.set(start));
        for (name, make) in &solids {
            set(0);
            let want = everything_found(&make());
            for start in [1, 0x9e37_79b9_7f4a_7c15, u64::MAX, 0x0123_4567_89ab_cdef] {
                set(start);
                assert_eq!(
                    everything_found(&make()),
                    want,
                    "{name}, starting at {start:#x}"
                );
            }
        }
        set(0);
    }

    // An arena found sound is known again, its copies and copies with other names among it, and
    // only it: every answer the record gives in tests is held to the checker's own, and the same
    // content with new memos, or with one face's memo handed another, an arena moved by a hair,
    // one asked with other flags or one broken is checked afresh. A broken arena is never known as
    // sound, and its issues come out the same each time.
    #[test]
    fn an_arena_found_sound_is_known_again_as_it_was() {
        let hits = || SOUND_HITS.with(|h| h.get());
        let mut lcg = Lcg(0x50_0dd);
        for _ in 0..6 {
            let mut d = || lcg.next() as f64 / u64::MAX as f64;
            let size = Vec3::new(2.0 + d(), 3.0 + d(), 1.0 + d());
            let at = Frame::new(Vec3::new(10.0 * d(), -5.0 * d(), d()), Vec3::Z, Vec3::X).unwrap();
            let block = crate::primitive::block(&at, size, "b").unwrap();
            let b = crate::edit::offset(&block, 0.2 + 0.5 * d(), "o").unwrap();
            assert!(check(&b).is_empty());
            let was = hits();
            // The same arena, its copy, and a copy with other names, are known.
            assert!(check(&b).is_empty());
            let mut renamed = b.clone();
            renamed.rename_faces(|n| {
                let mut n = n.clone();
                n.feature = "other".to_string();
                [n]
            });
            assert!(check(&renamed).is_empty());
            assert_eq!(hits(), was + 2);
            // Read back from bytes, it is the same content with new memos: checked afresh.
            let read = crate::codec::from_bytes(&crate::codec::to_bytes(std::slice::from_ref(&b)))
                .unwrap();
            assert_eq!(read[0].content(), b.content());
            assert!(check(&read[0]).is_empty());
            assert_eq!(hits(), was + 2);
            // A copy one of whose faces is given another memo is checked afresh.
            let mut handed = b.clone();
            let f = handed.face_ids().next().unwrap();
            handed.share_memo(f, std::sync::Arc::default());
            assert_eq!(handed.content(), b.content());
            assert!(check(&handed).is_empty());
            assert_eq!(hits(), was + 2);
            // Another flag asks afresh.
            assert!(check_each(&b).is_empty());
            assert_eq!(hits(), was + 2);
            // Moved by a hair, it is another arena.
            let mut moved = b.clone();
            moved.transform(&crate::math::Transform::translation(Vec3::new(
                1e-12, 0.0, 0.0,
            )));
            assert!(moved.content() != b.content());
            assert!(check(&moved).is_empty());
            assert_eq!(hits(), was + 2);
            // Turned inside out, every face's loops run the wrong way: never known as sound.
            let mut turned = b.clone();
            for f in turned.face_ids().collect::<Vec<_>>() {
                let rev = turned.face(f).reversed;
                turned.face_mut(f).reversed = !rev;
            }
            let issues = check(&turned);
            assert!(!issues.is_empty());
            assert_eq!(check(&turned), issues);
            assert_eq!(hits(), was + 2);
        }
    }

    #[test]
    fn siblings_of_checked_or_queried_arena_share_later_checks() {
        let hits = || SOUND_HITS.with(|h| h.get());
        let b = crate::primitive::block(&Frame::WORLD, Vec3::new(4.0, 3.0, 2.0), "b").unwrap();
        assert!(check(&b).is_empty());

        // A flag first learned on one sibling of a checked arena is a hit on another sibling and
        // on the original, while a changed copy checks afresh without clearing the shared record.
        let was = hits();
        let s1 = b.clone();
        assert!(check_each(&s1).is_empty());
        assert_eq!(hits(), was);
        let s2 = b.clone();
        assert!(check_each(&s2).is_empty());
        assert_eq!(hits(), was + 1);
        assert!(check_each(&b).is_empty());
        assert_eq!(hits(), was + 2);

        let mut moved = b.clone();
        moved.transform(&crate::math::Transform::translation(Vec3::X));
        assert!(check_each(&moved).is_empty());
        assert_eq!(hits(), was + 2);
        assert!(check_each(&b).is_empty());
        assert_eq!(hits(), was + 3);

        // A decoded solid queried before its first check shares later checks across its clones.
        let decoded = crate::codec::from_bytes(&crate::codec::to_bytes(std::slice::from_ref(&b)))
            .unwrap()
            .pop()
            .unwrap();
        assert_eq!(
            crate::rays::Rays::new(&decoded)
                .unwrap()
                .side(Point3::new(1.0, 1.0, 1.0)),
            crate::rays::Side::Inside
        );
        let was = hits();
        let d1 = decoded.clone();
        assert!(check(&d1).is_empty());
        assert_eq!(hits(), was);
        let d2 = decoded.clone();
        assert!(check(&d2).is_empty());
        assert_eq!(hits(), was + 1);
        assert!(check(&decoded).is_empty());
        assert_eq!(hits(), was + 2);

        let mut moved = decoded.clone();
        moved.transform(&crate::math::Transform::translation(Vec3::X));
        assert!(check(&moved).is_empty());
        assert_eq!(hits(), was + 2);
        assert!(check(&decoded).is_empty());
        assert_eq!(hits(), was + 3);
    }

    // A convex solid free of crossings by construction, settled by a ray without the search for
    // crossings, has the issues the structure's check by the volume integral finds: none for
    // offset blocks and balls placed at random, and the same list for each turned inside out.
    #[test]
    fn an_uncrossed_solid_settled_by_a_ray_has_the_structures_issues() {
        let mut lcg = Lcg(0x0c0_55ed);
        for _ in 0..6 {
            let mut d = || lcg.next() as f64 / u64::MAX as f64;
            let at = Frame::new(Vec3::new(20.0 * d(), -5.0 * d(), d()), Vec3::Z, Vec3::X).unwrap();
            let size = Vec3::new(1.0 + d(), 2.0 + d(), 1.0 + 3.0 * d());
            let block = crate::primitive::block(&at, size, "b").unwrap();
            let rounded = crate::edit::offset(&block, 0.1 + d(), "o").unwrap();
            let ball = crate::primitive::sphere(&at, 1.0 + d(), "s").unwrap();
            for b in [block, rounded, ball] {
                assert!(check_uncrossed(&b).is_empty());
                assert_eq!(check_uncrossed(&b), check_structure(&b));
                let mut turned = b.clone();
                for f in turned.face_ids().collect::<Vec<_>>() {
                    let rev = turned.face(f).reversed;
                    turned.face_mut(f).reversed = !rev;
                }
                let issues = check_structure(&turned);
                assert!(!issues.is_empty());
                assert_eq!(check_uncrossed(&turned), issues);
            }
        }
    }

    // A solid whose faces are turned outward by construction, checked without the volume's
    // sign, has the issues the structure's check finds: none for blocks, offset blocks and balls
    // placed at random, and the same list for each with a face's loops broken.
    #[test]
    fn an_oriented_solid_checked_without_its_volume_has_the_structures_issues() {
        let mut lcg = Lcg(0x0_51de);
        for _ in 0..6 {
            let mut d = || lcg.next() as f64 / u64::MAX as f64;
            let at = Frame::new(Vec3::new(20.0 * d(), -5.0 * d(), d()), Vec3::Z, Vec3::X).unwrap();
            let size = Vec3::new(1.0 + d(), 2.0 + d(), 1.0 + 3.0 * d());
            let block = crate::primitive::block(&at, size, "b").unwrap();
            let rounded = crate::edit::offset(&block, 0.1 + d(), "o").unwrap();
            let ball = crate::primitive::sphere(&at, 1.0 + d(), "s").unwrap();
            for b in [block, rounded, ball] {
                assert!(check_oriented(&b).is_empty());
                assert_eq!(check_oriented(&b), check_structure(&b));
                let mut broken = b.clone();
                let f = broken.face_ids().next().unwrap();
                let rev = broken.face(f).reversed;
                broken.face_mut(f).reversed = !rev;
                let issues = check_structure(&broken);
                assert!(!issues.is_empty());
                assert_eq!(check_oriented(&broken), issues);
            }
        }
    }

    /// A ridge across a freeform slab, shaved off by a box, leaves the slab's top as faces on one
    /// spline surface either side of the cut. An edge asked against each of them takes the
    /// crossings found against the first, and gives each face exactly what a search of its own
    /// gives, in whatever order the pairs come.
    #[test]
    fn faces_on_one_spline_surface_share_an_edge_s_crossings() {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0];
        let kv = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let heights: Vec<Vec<f64>> = [2.0, 2.2, 6.0, 6.5, 2.1, 1.9]
            .iter()
            .enumerate()
            .map(|(i, &h)| (0..5).map(|j| h + 0.1 * ((i + j) % 3) as f64).collect())
            .collect();
        let slab = crate::primitive::slab(&Frame::WORLD, [8.0, 6.0], (&knots, &kv), &heights, "s")
            .unwrap();
        let cut = Frame::new(Vec3::new(-1.0, -1.0, 4.0), Vec3::Z, Vec3::X).unwrap();
        let block = crate::primitive::block(&cut, Vec3::new(10.0, 8.0, 10.0), "b").unwrap();
        let b = crate::boolean::difference(&slab, &block).unwrap();
        assert!(check(&b).is_empty(), "{:?}", check(&b));
        let tops: Vec<FaceId> = b
            .face_ids()
            .filter(|&f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            .collect();
        assert!(tops.len() >= 2, "{} spline faces", tops.len());
        let own = |y: FaceId| -> Vec<VertexId> {
            b.face(y)
                .loops
                .iter()
                .flat_map(|&lp| b.lp(lp).coedges.iter())
                .flat_map(|&c| {
                    let e = b.edge(b.coedge(c).edge);
                    [e.start, e.end]
                })
                .collect()
        };
        let mut pairs: Vec<(EdgeId, FaceId)> = b
            .edge_ids()
            .flat_map(|e| tops.iter().map(move |&y| (e, y)))
            .collect();
        let mut rng = Lcg(29);
        for round in 0..3 {
            if round > 0 {
                for i in (1..pairs.len()).rev() {
                    pairs.swap(i, rng.below(i as u64 + 1) as usize);
                }
            }
            let mut shared = PairCache::default();
            for &(e, y) in &pairs {
                let bound = PairCache::default().face_box(&b, y);
                let got = edge_meets_face(&b, e, y, &bound, &own(y), &mut shared);
                let alone = edge_meets_face(&b, e, y, &bound, &own(y), &mut PairCache::default());
                assert_eq!(
                    got.map(|p| p.to_array().map(f64::to_bits)),
                    alone.map(|p| p.to_array().map(f64::to_bits))
                );
            }
            assert!(shared.spline_hits.values().any(|v| v.len() < tops.len()));
        }
    }

    /// A small linear congruential generator, so that the randomized tests below draw the same
    /// numbers on every platform (Knuth's MMIX constants).
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            self.0 >> 11
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }

        fn unit(&mut self) -> f64 {
            self.next() as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn the_places_of_shared_edges_by_a_binary_search_are_those_of_a_scan() {
        let mut rng = Lcg(7);
        let pool: Vec<EdgeId> = block([0.0; 3], [1.0; 3]).edge_ids().collect();
        let edge = |rng: &mut Lcg| pool[rng.below(pool.len() as u64) as usize];
        for _ in 0..2000 {
            let n = rng.below(12) as usize;
            let mine: Vec<PlacedEdge> = (0..n)
                .map(|k| {
                    let at = (rng.below(3) as usize, k);
                    (at, edge(&mut rng))
                })
                .collect();
            let other: Vec<PlacedEdge> = (0..rng.below(12) as usize)
                .map(|k| ((0, k), edge(&mut rng)))
                .collect();
            // The scan the checker made before.
            let scanned: Vec<(usize, usize)> = mine
                .iter()
                .filter(|(_, e)| other.iter().any(|(_, o)| o == e))
                .map(|(at, _)| *at)
                .collect();
            let mut theirs: Vec<EdgeId> = other.iter().map(|&(_, e)| e).collect();
            theirs.sort_unstable();
            assert_eq!(shared_places(&mine, &theirs), scanned);
        }
    }

    #[test]
    fn an_edge_s_chords_each_sampled_once_sum_to_the_bit_what_each_chord_sampled_apart_does() {
        let mut rng = Lcg(11);
        let point = |rng: &mut Lcg| {
            Vec3::new(
                20.0 * rng.unit() - 10.0,
                20.0 * rng.unit() - 10.0,
                20.0 * rng.unit() - 10.0,
            )
        };
        for k in 0..600 {
            let curve = match k % 3 {
                0 => {
                    let (a, b) = (point(&mut rng), point(&mut rng));
                    Curve::Line(crate::geom::Line::through(a, b).unwrap().0)
                }
                1 => {
                    let z = point(&mut rng).unit().unwrap();
                    let frame = Frame::from_axis(point(&mut rng), z).unwrap();
                    Curve::Circle(crate::geom::Circle {
                        frame,
                        radius: 0.01 + 5.0 * rng.unit(),
                    })
                }
                _ => fitted(&(0..5).map(|_| point(&mut rng)).collect::<Vec<_>>()),
            };
            let (lo, hi) = match &curve {
                Curve::Intersection(ic) => {
                    let ks = ic.approx.knots();
                    (ks[0], ks[ks.len() - 1])
                }
                _ => (-3.0 * rng.unit(), 3.0 * rng.unit()),
            };
            let a = lo + (hi - lo) * 0.5 * rng.unit();
            let z = hi - (hi - lo) * 0.5 * rng.unit();
            // The sum the checker made before: every sample but the ends evaluated twice.
            let ts: Vec<f64> = (0..=SAMPLES)
                .map(|i| a + (z - a) * i as f64 / SAMPLES as f64)
                .collect();
            let before: f64 = ts
                .windows(2)
                .map(|w| curve.eval(w[0]).dist(curve.eval(w[1])))
                .sum();
            assert_eq!(chords_length(&curve, (a, z)).to_bits(), before.to_bits());
        }
    }

    #[test]
    fn apart_along_matches_scanning_every_bezier_patch() {
        let b = helical_tooth();
        let scan_apart = |c: &Curve, (t0, t1): (f64, f64), bb: &Aabb, n: &NurbsSurface, d: Vec3| {
            let mut high = f64::NEG_INFINITY;
            for z in n.beziers() {
                if boxes_meet(bb, &z.bbox()) {
                    for q in z.points() {
                        high = high.max(d.dot(Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3])));
                    }
                }
            }
            let ends = d.dot(c.eval(t0)).min(d.dot(c.eval(t1)));
            if high + tol::LINEAR >= ends {
                return false;
            }
            let h = (bb.max - bb.min) * 0.5;
            let boxed = d.dot((bb.min + bb.max) * 0.5)
                - (d.x.abs() * h.x + d.y.abs() * h.y + d.z.abs() * h.z);
            boxed - tol::LINEAR > high
                || c.extremes(d, t0, t1)
                    .into_iter()
                    .all(|t| d.dot(c.eval(t)) - tol::LINEAR > high)
        };
        let mut cache = PairCache::default();
        let (mut apart, mut near) = (0usize, 0usize);
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            let whole = cache.edge_box(&b, e).unwrap();
            let (t0, t1) = edge.range;
            let m = 0.5 * (t0 + t1);
            let spans = [(t0, t1), (t0, m), (m, t1)];
            for y in b.face_ids() {
                let Surface::Nurbs(n) = &b.face(y).surface else {
                    continue;
                };
                let bound = cache.face_box(&b, y);
                if !boxes_meet(&whole, &bound) {
                    continue;
                }
                let mid = curve.eval(m);
                let uv = n.project(mid);
                let Some(d) = (mid - n.eval(uv.x, uv.y)).unit() else {
                    continue;
                };
                for r in spans {
                    let bb = padded_box(curve.bbox(r.0, r.1));
                    let got = apart_along(curve, r, &bb, n, d);
                    let want = scan_apart(curve, r, &bb, n, d);
                    assert_eq!(got, want, "{r:?}");
                    if got {
                        apart += 1;
                    } else {
                        near += 1;
                    }
                }
            }
        }
        assert!(apart > 50 && near > 50, "{apart} {near}");
    }

    #[test]
    fn near_ranges_keeps_crossings_when_nurbs_bbox_undershoots_a_dip() {
        // C(t) = (t, t, t^3 / 3 - 0.04 t^2 + 0.0007 t) on [0, 1] has z turning points at 0.01
        // and 0.07, both inside the first 1/12 of the span; its minimum z is -3.26667e-5.
        let curve = Curve::Nurbs(Box::new(
            crate::geom::NurbsCurve::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![
                    Vec3::new(0.0, 0.0, 0.0),
                    Vec3::new(1.0 / 3.0, 1.0 / 3.0, 0.0007 / 3.0),
                    Vec3::new(2.0 / 3.0, 2.0 / 3.0, (0.0014 - 0.04) / 3.0),
                    Vec3::new(1.0, 1.0, 1.0 / 3.0 - 0.04 + 0.0007),
                ],
                None,
            )
            .unwrap(),
        ));
        let whole = padded_box(curve.bbox(0.0, 1.0));

        let flat = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]),
                (2, 2),
                vec![
                    Vec3::new(-1.0, -1.0, -1.5e-7),
                    Vec3::new(-1.0, 2.0, -1.5e-7),
                    Vec3::new(1.5, -1.0, -1.5e-7),
                    Vec3::new(1.5, 2.0, -1.5e-7),
                ],
                None,
            )
            .unwrap(),
        ));
        let flat_bound = padded_box(Aabb {
            min: Vec3::new(-1.0, -1.0, -1.5e-7),
            max: Vec3::new(1.5, 2.0, -1.5e-7),
        });

        let ramped = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![0.0, 0.0, 1.0, 2.0, 2.0], vec![0.0, 0.0, 1.0, 1.0]),
                (3, 2),
                vec![
                    Vec3::new(-1.0, -1.0, -1e-5),
                    Vec3::new(-1.0, 2.0, -1e-5),
                    Vec3::new(1.5, -1.0, -1e-5),
                    Vec3::new(1.5, 2.0, -1e-5),
                    Vec3::new(2.0, -1.0, 1.0),
                    Vec3::new(2.0, 2.0, 1.0),
                ],
                None,
            )
            .unwrap(),
        ));
        let ramped_bound = padded_box(Aabb {
            min: Vec3::new(-1.0, -1.0, -1e-5),
            max: Vec3::new(2.0, 2.0, 1.0),
        });

        for (s, bound, z0) in [
            (&flat, &flat_bound, -1.5e-7),
            (&ramped, &ramped_bound, -1e-5),
        ] {
            let mut boxes = CurveBoxes::default();
            let ranges = near_ranges(&curve, (0.0, 1.0), whole, s, bound, &mut boxes);
            assert!(!ranges.is_empty(), "z0={z0}: dropped all ranges");
            let mut ts = Vec::new();
            for r in ranges {
                ts.extend(curve_surface_in(&curve, r, s, &mut boxes).ts);
            }
            ts.sort_by(f64::total_cmp);
            assert_eq!(ts.len(), 2, "z0={z0}: {ts:?}");
            assert!(ts[0] > 0.01 && ts[0] < 0.07, "z0={z0}: {ts:?}");
            assert!(ts[1] > 0.07 && ts[1] < 0.12, "z0={z0}: {ts:?}");
            for t in ts {
                let z = t * t * t / 3.0 - 0.04 * t * t + 0.0007 * t;
                assert!((z - z0).abs() < 1e-12, "z0={z0}, t={t}, z={z}");
            }
        }
    }

    #[test]
    fn near_ranges_keeps_a_line_within_tolerance_across_patch_knot_rounding() {
        let s = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]),
                (2, 2),
                vec![
                    Vec3::new(0.0, 0.0, 0.7),
                    Vec3::new(0.0, 0.02, 0.7),
                    Vec3::new(1.0, 0.0, 0.7),
                    Vec3::new(1.0, 0.02, 0.7),
                ],
                None,
            )
            .unwrap(),
        ));
        let bound = padded_box(Aabb {
            min: Vec3::new(0.0, 0.0, 0.7),
            max: Vec3::new(1.0, 0.02, 0.7),
        });
        let line = Curve::Line(crate::geom::Line {
            origin: Vec3::new(0.19, 0.01, 0.6999999),
            dir: Vec3::Y,
        });
        let range = (-0.001, 0.001);
        let whole = padded_box(line.bbox(range.0, range.1));
        let mut boxes = CurveBoxes::default();
        assert_eq!(
            near_ranges(&line, range, whole, &s, &bound, &mut boxes),
            vec![range]
        );
    }

    #[test]
    fn half_span_must_keep_both_crossings_of_a_degree_elevated_plane() {
        let p = 13;
        let z = 5.3;
        let mut ku = vec![0.0; p + 1];
        ku.extend(vec![1.0; p]);
        ku.extend(vec![2.0; p + 1]);
        let mut kv = vec![0.0; p + 1];
        kv.extend(vec![1.0; p + 1]);
        let mut pts = Vec::new();
        for i in 0..=2 * p {
            for j in 0..=p {
                let u = i as f64 / p as f64;
                let v = j as f64 / p as f64;
                pts.push(Vec3::new(
                    -0.1 + 1.5 * u,
                    -0.1 + 1.5 * v,
                    z + (u - 1.0).max(0.0),
                ));
            }
        }
        let n = NurbsSurface::new((p, p), (ku, kv), (2 * p + 1, p + 1), pts, None).unwrap();
        let bound = padded_box(n.hull_box());
        let s = Surface::Nurbs(Box::new(n));
        let a = z + 1e-6;
        let c = Curve::Nurbs(Box::new(
            crate::geom::NurbsCurve::new(
                3,
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                vec![
                    Vec3::new(0.0, 0.0, a),
                    Vec3::new(1.0 / 3.0, 1.0 / 3.0, a + 0.0007 * 2.0 / 3.0),
                    Vec3::new(2.0 / 3.0, 2.0 / 3.0, a + (0.0014 * 2.0 - 0.04 * 4.0) / 3.0),
                    Vec3::new(1.0, 1.0, a + 8.0 / 3.0 - 0.04 * 4.0 + 0.0007 * 2.0),
                ],
                None,
            )
            .unwrap(),
        ));
        let mut boxes = CurveBoxes::default();
        let ranges = near_ranges(
            &c,
            (0.0, 1.0),
            padded_box(c.bbox(0.0, 1.0)),
            &s,
            &bound,
            &mut boxes,
        );
        let mut ts = Vec::new();
        for &r in &ranges {
            let hits = crate::boolean::csi::proved_curve_surface(&c, r, &s)
                .unwrap_or_else(|| curve_surface_in(&c, r, &s, &mut boxes));
            ts.extend(hits.ts);
        }
        assert_eq!(ts.len(), 2, "ranges={ranges:?} roots={ts:?}");
        assert!(ts[0] > 0.005 && ts[0] < 0.035 && ts[1] > 0.035 && ts[1] < 0.06);
        for t in ts {
            assert!((c.eval(t).z - z).abs() < 1e-12);
        }
    }

    #[test]
    fn crossings_polls_when_every_pair_is_rejected_by_boxes() {
        let mut b = Brep::new();
        for i in 0..20 {
            b.append(&block([0.0, 0.0, 2.0 * i as f64], [1.0, 1.0, 1.0]));
        }
        let faces = b.face_count() as u64;
        let counting = Ctx::canceling_at(u64::MAX);
        assert!(
            crossings(
                &counting,
                &b,
                false,
                &mut PairCache::default(),
                None,
                &|_| false
            )
            .unwrap()
            .is_empty()
        );
        let polls = counting.polls();
        assert!(
            polls >= 2 * faces,
            "expected box and outer scan polls (>= {}), got {polls}",
            2 * faces
        );
        let stopped = Ctx::canceling_at(faces + 5);
        assert!(matches!(
            crossings(
                &stopped,
                &b,
                false,
                &mut PairCache::default(),
                None,
                &|_| false
            ),
            Err(Error::Canceled)
        ));
    }

    #[test]
    fn crossings_polls_during_pair_and_edge_tests_on_cold_memos() {
        // Two overlapping blocks whose non-adjacent faces have cold memos and overlapping boxes,
        // forcing crossings into pair and uncached edge_meets_face tests.
        let make_cold = || {
            let mut raw = block([0.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
            raw.append(&block([2.0, 2.0, 2.0], [4.0, 4.0, 4.0]));
            let cold = rebuilt(&raw, |_| false, false);
            for f in cold.face_ids() {
                assert!(cold.memo(f).apart.lock().unwrap().is_empty());
                assert!(cold.memo(f).clear.lock().unwrap().is_empty());
            }
            cold
        };
        let sig = |xs: &[Crossing]| -> Vec<(FaceId, FaceId, [u64; 3], bool)> {
            xs.iter()
                .map(|x| {
                    (
                        x.a,
                        x.b,
                        [x.at.x.to_bits(), x.at.y.to_bits(), x.at.z.to_bits()],
                        x.through,
                    )
                })
                .collect()
        };
        let plain_cold = make_cold();
        let plain = crossings(
            &Ctx::NONE,
            &plain_cold,
            false,
            &mut PairCache::default(),
            None,
            &|_| false,
        )
        .unwrap();
        assert!(!plain.is_empty());
        let plain_sig = sig(&plain);
        let plain_issues = check(&make_cold());

        let counting_cold = make_cold();
        let faces = counting_cold.face_count() as u64;
        let counting = Ctx::canceling_at(u64::MAX);
        let got = crossings(
            &counting,
            &counting_cold,
            false,
            &mut PairCache::default(),
            None,
            &|_| false,
        )
        .unwrap();
        assert_eq!(sig(&got), plain_sig);
        let polls = counting.polls();
        // More polls than box construction + adjacency + outer scan alone proves pair/edge polls
        // ran.
        assert!(
            polls > 3 * faces,
            "expected pair/edge polls (> {}), got {polls}",
            3 * faces
        );

        // Cancel at every single poll ordinal on a freshly rebuilt cold input, then rerun that
        // same input uncanceled and verify exact crossing identities and checker issues.
        for n in 1..=polls {
            let rerun_cold = make_cold();
            assert!(
                matches!(
                    crossings(
                        &Ctx::canceling_at(n),
                        &rerun_cold,
                        false,
                        &mut PairCache::default(),
                        None,
                        &|_| false,
                    ),
                    Err(Error::Canceled)
                ),
                "poll {n} of {polls}"
            );
            let after = crossings(
                &Ctx::NONE,
                &rerun_cold,
                false,
                &mut PairCache::default(),
                None,
                &|_| false,
            )
            .unwrap();
            assert_eq!(sig(&after), plain_sig, "crossing mismatch after poll {n}");
            assert_eq!(
                check(&rerun_cold),
                plain_issues,
                "check issues mismatch after poll {n}"
            );
        }
    }

    #[test]
    fn coincident_vertices_polls_and_cancels_before_face_validation() {
        let mut b = Brep::new();
        let n = 40usize;
        for _ in 0..n {
            b.add_vertex(Point3::ZERO);
        }
        let plain = check(&b);
        assert_eq!(plain.len(), n * (n - 1) / 2);

        let counting = Ctx::canceling_at(u64::MAX);
        assert_eq!(check_in(&counting, &b).unwrap(), plain);
        let polls = counting.polls();
        assert!(
            polls >= n as u64,
            "expected per-vertex coincident_vertices polls (>= {n}), got {polls}"
        );
        for k in [1, polls / 2, polls] {
            assert!(
                matches!(check_in(&Ctx::canceling_at(k), &b), Err(Error::Canceled)),
                "poll {k} of {polls}"
            );
        }
        assert_eq!(check_in(&Ctx::canceling_at(polls + 1), &b).unwrap(), plain);
    }

    #[test]
    fn checked_polls_during_edge_passes_before_face_validation() {
        use crate::geom::Line;
        let mut b = Brep::new();
        let edges = 12usize;
        for i in 0..edges {
            let p0 = Point3::new(i as f64 * 2.0, 0.0, 0.0);
            let p1 = Point3::new(i as f64 * 2.0 + 1.0, 0.0, 0.0);
            let v0 = b.add_vertex(p0);
            let v1 = b.add_vertex(p1);
            b.add_edge(
                Curve::Line(Line {
                    origin: p0,
                    dir: Vec3::X,
                }),
                (0.0, 1.0),
                v0,
                v1,
            );
        }
        let plain = check(&b);
        let counting = Ctx::canceling_at(u64::MAX);
        assert_eq!(check_in(&counting, &b).unwrap(), plain);
        let verts = b.vertex_ids().count() as u64;
        let polls = counting.polls();
        // Before face validation: fold/endpoint edge pass (`edges`), vertex discovery (`verts`),
        // chord-length pass (`edges`), and edge-use/radial pass (`edges`).
        let min_polls = verts + 3 * edges as u64;
        assert!(
            polls >= min_polls,
            "expected vertex + three edge-pass polls (>= {min_polls}), got {polls}"
        );
        for k in [
            1,
            edges as u64,
            verts + edges as u64 + 1,
            verts + 2 * edges as u64 + 1,
        ] {
            assert!(
                matches!(check_in(&Ctx::canceling_at(k), &b), Err(Error::Canceled)),
                "poll {k} of {polls}"
            );
        }
    }

    #[test]
    fn near_ranges_keeps_crossings_on_closely_spaced_folded_nurbs_sheets() {
        use crate::geom::Line;
        // A degree (2, 1) surface folded back on itself with flat sheets at z = 0 and z = 0.05
        // over x in [0, 3], y in [0, 4], joined by a bend near x = 4.
        let profile = [
            (0.0, 0.0),
            (2.0, 0.0),
            (4.0, 0.0),
            (4.0, 0.05),
            (1.0, 0.05),
            (0.0, 0.05),
        ];
        let mut pts = Vec::with_capacity(profile.len() * 2);
        for &(x, z) in &profile {
            pts.push(Point3::new(x, 0.0, z));
            pts.push(Point3::new(x, 4.0, z));
        }
        let surface = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (2, 1),
                (
                    vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0],
                    vec![0.0, 0.0, 1.0, 1.0],
                ),
                (profile.len(), 2),
                pts,
                None,
            )
            .unwrap(),
        ));
        let Surface::Nurbs(n) = &surface else {
            unreachable!()
        };
        let bound = padded_box(n.hull_box());
        let search = |curve: &Curve, range: (f64, f64), along: bool| {
            let mut boxes = CurveBoxes::default();
            let whole = padded_box(boxes.bbox(curve, range.0, range.1));
            let ranges = near_ranges_by(curve, range, whole, &surface, &bound, along, &mut boxes);
            let mut ts = Vec::new();
            let mut on_surface = false;
            for &r in &ranges {
                let hits = crate::boolean::csi::proved_curve_surface(curve, r, &surface)
                    .unwrap_or_else(|| curve_surface_in(curve, r, &surface, &mut boxes));
                on_surface |= hits.on_surface;
                ts.extend(hits.ts);
            }
            ts.sort_by(f64::total_cmp);
            (ranges, ts, on_surface)
        };

        // 1. Transverse line piercing both closely spaced sheets at z = 0 and z = 0.05.
        let both = Curve::Line(Line {
            origin: Point3::new(1.0, 2.0, -1.0),
            dir: Vec3::Z,
        });
        for along in [true, false] {
            let (_, ts, on_surface) = search(&both, (0.0, 2.0), along);
            assert!(!on_surface);
            assert_eq!(ts.len(), 2, "along={along} ts={ts:?}");
            assert!((ts[0] - 1.0).abs() < 1e-9, "ts={ts:?}");
            assert!((ts[1] - 1.05).abs() < 1e-9, "ts={ts:?}");
        }

        // 2. Line stopping in the gap between the sheets after crossing only the bottom sheet.
        for along in [true, false] {
            let (_, ts, on_surface) = search(&both, (0.0, 1.025), along);
            assert!(!on_surface);
            assert_eq!(ts.len(), 1, "along={along} ts={ts:?}");
            assert!((ts[0] - 1.0).abs() < 1e-9, "ts={ts:?}");
        }

        // 3. Line lying inside the bottom sheet directly beneath the second sheet 0.05 above it.
        let on_bottom = Curve::Line(Line {
            origin: Point3::new(0.2, 2.0, 0.0),
            dir: Vec3::X,
        });
        for along in [true, false] {
            let (ranges, _, on_surface) = search(&on_bottom, (0.0, 2.0), along);
            assert_eq!(ranges, vec![(0.0, 2.0)], "along={along}");
            assert!(on_surface, "along={along}");
        }

        // 4. Line running through the gap between the sheets has no crossing, and leaves no
        // ranges even with `along = false` (a bounded `point_within` miss inside `bound`).
        let in_gap = Curve::Line(Line {
            origin: Point3::new(0.2, 2.0, 0.025),
            dir: Vec3::X,
        });
        for along in [true, false] {
            let (ranges, ts, on_surface) = search(&in_gap, (0.0, 2.0), along);
            assert!(!on_surface && ts.is_empty(), "along={along} ts={ts:?}");
            if !along {
                assert!(ranges.is_empty(), "along={along} ranges={ranges:?}");
            }
        }

        // 5. Line well clear of both sheets drops its entire stretch.
        let far = Curve::Line(Line {
            origin: Point3::new(0.2, 2.0, 5.0),
            dir: Vec3::X,
        });
        let (ranges, _, _) = search(&far, (0.0, 2.0), true);
        assert!(ranges.is_empty(), "ranges={ranges:?}");

        // 6. Oblique line whose midpoint lies on the top sheet while a seed witness lands on the
        // bottom sheet 0.05 away; halving must still recover both exact roots (-0.0625 and 0.0).
        let oblique = Curve::Line(Line {
            origin: Point3::new(0.63, 2.0, 0.05),
            dir: Vec3::new(0.6, 0.0, 0.8),
        });
        for along in [true, false] {
            let (_, ts, on_surface) = search(&oblique, (-0.5, 0.5), along);
            assert!(!on_surface);
            assert_eq!(ts.len(), 2, "along={along} ts={ts:?}");
            assert!((ts[0] + 0.0625).abs() < 1e-9, "along={along} ts={ts:?}");
            assert!(ts[1].abs() < 1e-9, "along={along} ts={ts:?}");
        }
    }

    fn crossing_sigs(xs: &[Crossing]) -> Vec<(FaceId, FaceId, [u64; 3], bool)> {
        xs.iter()
            .map(|x| {
                (
                    x.a,
                    x.b,
                    [x.at.x.to_bits(), x.at.y.to_bits(), x.at.z.to_bits()],
                    x.through,
                )
            })
            .collect()
    }

    fn wavy_slab(origin: Point3, size: [f64; 2], peak_left: bool, tag: &str) -> Brep {
        // 256 x 9 cubic control net (2304 control points per spline face), so a single interacting
        // spline cluster exceeds `PARALLEL_SPLINE_WORK` while building quickly.
        let make_knots = |n: usize| {
            let spans = n - 3;
            let mut knots = vec![0.0; 4];
            for i in 1..spans {
                knots.push(i as f64 / spans as f64);
            }
            knots.extend([1.0; 4]);
            knots
        };
        let (nu, nv) = (256usize, 9usize);
        let ku = make_knots(nu);
        let kv = make_knots(nv);
        let heights: Vec<Vec<f64>> = (0..nu)
            .map(|i| {
                (0..nv)
                    .map(|j| {
                        let u = i as f64 / (nu - 1) as f64;
                        let v = j as f64 / (nv - 1) as f64;
                        if peak_left {
                            let ridge = if i < 48 { 4.0 } else { 1.0 };
                            ridge + 0.1 * (std::f64::consts::TAU * v).cos()
                        } else {
                            2.0 + 0.4
                                * (std::f64::consts::TAU * u).sin()
                                * (std::f64::consts::TAU * v).cos()
                        }
                    })
                    .collect()
            })
            .collect();
        let frame = Frame::new(origin, Vec3::Z, Vec3::X).unwrap();
        crate::primitive::slab(&frame, size, (&ku, &kv), &heights, tag).unwrap()
    }

    fn crossing_slabs(offset_x: f64) -> Brep {
        let mut raw = wavy_slab(Point3::new(offset_x, 0.0, 0.0), [8.0, 6.0], false, "a");
        raw.append(&wavy_slab(
            Point3::new(offset_x + 0.5, 0.5, 0.0),
            [8.0, 6.0],
            false,
            "b",
        ));
        raw
    }

    fn spline_only_cluster(offset: Point3) -> Brep {
        let mut b = wavy_slab(offset, [8.0, 6.0], false, "a");
        b.append(&wavy_slab(
            offset + Vec3::new(1.0, 1.0, 2.1),
            [6.0, 4.0],
            false,
            "b",
        ));
        b
    }

    /// Wedges turned about the z axis from one closed spline through 256 points round (6, 0) in
    /// the xz plane, the k-th from `wedges[k].0` radians through `wedges[k].1` more. Each has a
    /// surface of revolution of some 256 control points, about 2,300 as the spline that writes a
    /// whole turn of it, so the edges of a few wedges against their neighbours' surfaces pass
    /// `PARALLEL_SPLINE_WORK` on two threads.
    fn revolved_wedges(wedges: &[(f64, f64)]) -> Brep {
        use crate::profile::{PointsInterp, Profile};
        let points: Vec<Vec2> = (0..256)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / 256.0;
                let r = 2.0 + 0.3 * (3.0 * a).cos();
                Vec2::new(6.0 + r * a.cos(), r * a.sin())
            })
            .collect();
        let profile = Profile::points(&points, PointsInterp::PeriodicSpline, "core").unwrap();
        let sketch = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let mut out = Brep::new();
        for &(start, turn) in wedges {
            let mut wedge =
                crate::sweep::revolve(&profile, &sketch, Point3::ZERO, Vec3::Z, turn, "wedge")
                    .unwrap();
            wedge.transform(&crate::math::Transform::rotation(
                Point3::ZERO,
                Vec3::Z,
                start,
            ));
            out.append(&wedge);
        }
        out
    }

    #[test]
    fn parallel_crossings_match_single_thread_on_sound_and_crossing_spline_solids() {
        let memo_sets = |b: &Brep| -> (Vec<Vec<usize>>, Vec<Vec<usize>>) {
            let by_memo: HashMap<u64, usize> =
                b.face_ids().map(|f| (b.memo(f).id, f.index())).collect();
            let mut apart = Vec::new();
            let mut clear = Vec::new();
            for f in b.face_ids() {
                let m = b.memo(f);
                let mut a: Vec<usize> = m
                    .apart
                    .lock()
                    .unwrap()
                    .iter()
                    .map(|id| by_memo[id])
                    .collect();
                let mut c: Vec<usize> = m
                    .clear
                    .lock()
                    .unwrap()
                    .iter()
                    .map(|id| by_memo[id])
                    .collect();
                a.sort_unstable();
                c.sort_unstable();
                apart.push(a);
                clear.push(c);
            }
            (apart, clear)
        };

        // Sound pair: slab A rises to z ~ 4 on the left and sits at z ~ 1 on the right, while
        // slab B sits over the right half at z >= 2.2 so their boxes overlap without touching.
        // Crossing pair: two wavy slabs intersecting each other.
        let mut sound_raw = wavy_slab(Point3::ZERO, [8.0, 6.0], true, "a");
        sound_raw.append(&wavy_slab(
            Point3::new(4.0, 0.0, 2.2),
            [4.0, 6.0],
            false,
            "b",
        ));
        let crossing_spline_raw = spline_only_cluster(Point3::ZERO);
        let crossing_below_cutoff = crossing_slabs(0.0);
        // Revolved wedges round a torus a little apart, and two of them turned into each other.
        let apart_wedges = revolved_wedges(&[(0.0, 0.9), (1.0, 0.9), (2.0, 0.9), (3.0, 0.9)]);
        let crossing_wedges = revolved_wedges(&[(0.0, 1.0), (0.5, 1.0), (1.0, 1.0)]);

        for (label, raw, expect_crossing) in [
            ("sound", &sound_raw, false),
            ("crossing_spline", &crossing_spline_raw, true),
            ("crossing_below_cutoff", &crossing_below_cutoff, true),
            ("apart_wedges", &apart_wedges, false),
            ("crossing_wedges", &crossing_wedges, true),
        ] {
            for stop_early in [false, true] {
                let mut baseline = None;
                for threads in [1, 2, 4, usize::MAX] {
                    let cold = rebuilt(raw, |_| false, false);
                    let mut cache = PairCache::default();
                    let mut open = IdSet::default();
                    let found = crossings_on(
                        &Ctx::NONE,
                        threads,
                        &cold,
                        false,
                        &mut cache,
                        Some(&mut open),
                        &|_| stop_early,
                    )
                    .unwrap();
                    assert_eq!(!found.is_empty(), expect_crossing, "{label}");
                    if expect_crossing && stop_early {
                        assert_eq!(found.len(), 1, "{label}");
                    }
                    let mut open_ids: Vec<usize> = open.iter().map(|s| s.index()).collect();
                    open_ids.sort_unstable();
                    let state = (crossing_sigs(&found), open_ids, memo_sets(&cold));
                    match &baseline {
                        None => baseline = Some(state),
                        Some(want) => assert_eq!(
                            &state, want,
                            "{label} stop_early={stop_early} threads={threads}"
                        ),
                    }
                }
            }
        }
    }

    #[test]
    fn early_exit_skips_later_spline_work() {
        // 1. Two overlapping blocks placed before a spline pair fail on planar faces alone, so
        // early-stop checking must not touch any spline face.
        let mut blocks_first = block([-9.0, 0.0, 0.0], [4.0, 4.0, 4.0]);
        blocks_first.append(&block([-7.0, 2.0, 2.0], [4.0, 4.0, 4.0]));
        blocks_first.append(&crossing_slabs(0.0));
        let cold = rebuilt(&blocks_first, |_| false, false);
        let mut cache = PairCache::default();
        let found = crossings_on(&Ctx::NONE, 4, &cold, false, &mut cache, None, &|_| true).unwrap();
        assert_eq!(found.len(), 1);
        assert!(
            cache
                .meetings
                .keys()
                .all(|&(_, f)| !matches!(cold.face(f).surface, Surface::Nurbs(_))),
            "earlier block failure should skip later spline meetings, got {} cached",
            cache.meetings.len()
        );

        // 2. Two disjoint crossing spline clusters at x = 0 and x = 20: stopping at the first
        // crossing in the first cluster must not evaluate meetings in the second cluster.
        let mut two_clusters = crossing_slabs(0.0);
        two_clusters.append(&crossing_slabs(20.0));
        let cold = rebuilt(&two_clusters, |_| false, false);
        let mut cache = PairCache::default();
        let found = crossings_on(&Ctx::NONE, 4, &cold, false, &mut cache, None, &|_| true).unwrap();
        assert_eq!(found.len(), 1);
        let later_meetings = cache
            .meetings
            .keys()
            .filter(|&&(_, f)| PairCache::default().face_box(&cold, f).min.x >= 15.0)
            .count();
        assert_eq!(
            later_meetings, 0,
            "early stop in first cluster evaluated {later_meetings} meetings in later cluster"
        );

        // 3. Two disjoint spline-only crossing clusters (planar faces are all clear of each
        // other, so the first crossing requires spline work): stopping in the first cluster runs
        // a parallel batch for the first cluster when workers are available while skipping the
        // second cluster completely.
        let mut two_spline_only = spline_only_cluster(Point3::ZERO);
        two_spline_only.append(&spline_only_cluster(Point3::new(20.0, 0.0, 0.0)));
        let cold_1 = rebuilt(&two_spline_only, |_| false, false);
        let mut cache_1 = PairCache::default();
        let found_1 =
            crossings_on(&Ctx::NONE, 1, &cold_1, false, &mut cache_1, None, &|_| true).unwrap();
        assert_eq!(found_1.len(), 1);

        let cold_4 = rebuilt(&two_spline_only, |_| false, false);
        let mut cache_4 = PairCache::default();
        let found_4 =
            crossings_on(&Ctx::NONE, 4, &cold_4, false, &mut cache_4, None, &|_| true).unwrap();
        assert_eq!(crossing_sigs(&found_4), crossing_sigs(&found_1));
        let first_cluster_spline = cache_4
            .meetings
            .keys()
            .filter(|&&(_, f)| {
                matches!(cold_4.face(f).surface, Surface::Nurbs(_))
                    && PairCache::default().face_box(&cold_4, f).min.x < 15.0
            })
            .count();
        let second_cluster_meetings = cache_4
            .meetings
            .keys()
            .filter(|&&(_, f)| PairCache::default().face_box(&cold_4, f).min.x >= 15.0)
            .count();
        let multi_worker = std::thread::available_parallelism().map_or(1, |n| n.get()) > 1;
        if multi_worker {
            assert!(
                first_cluster_spline > cache_1.meetings.len(),
                "first spline-only cluster should dispatch parallel batch: par={first_cluster_spline} single={}",
                cache_1.meetings.len()
            );
        }
        assert_eq!(
            second_cluster_meetings, 0,
            "second spline cluster should not be evaluated on early stop: got {second_cluster_meetings}"
        );

        // 4. Same x cluster padded with many non-spline blocks before a second spline cluster at
        // larger y: candidate lookahead must stop at the pair budget instead of scanning every
        // block face pair and reaching the distant spline cluster.
        let mut y_padded = spline_only_cluster(Point3::ZERO);
        for i in 0..200 {
            y_padded.append(&block([3.0, 12.0 + 2.0 * i as f64, 0.0], [1.0, 1.0, 1.0]));
        }
        y_padded.append(&spline_only_cluster(Point3::new(3.5, 500.0, 0.0)));
        let cold_y1 = rebuilt(&y_padded, |_| false, false);
        let found_y1 = crossings_on(
            &Ctx::NONE,
            1,
            &cold_y1,
            false,
            &mut PairCache::default(),
            None,
            &|_| true,
        )
        .unwrap();
        let cold_y4 = rebuilt(&y_padded, |_| false, false);
        let mut cache_y4 = PairCache::default();
        let found_y4 = crossings_on(&Ctx::NONE, 4, &cold_y4, false, &mut cache_y4, None, &|_| {
            true
        })
        .unwrap();
        assert_eq!(crossing_sigs(&found_y4), crossing_sigs(&found_y1));
        let far_y_meetings = cache_y4
            .meetings
            .keys()
            .filter(|&&(_, f)| PairCache::default().face_box(&cold_y4, f).min.y >= 400.0)
            .count();
        assert_eq!(
            far_y_meetings, 0,
            "collector scanned past non-spline blocks into distant y cluster: {far_y_meetings} cached"
        );
    }

    #[test]
    fn parallel_crossings_poll_and_cancel_cleanly_on_spline_solids() {
        let multi_worker = std::thread::available_parallelism().map_or(1, |n| n.get()) > 1;

        // 1. Above-cutoff spline-only cluster (8 tasks x 2304 = 18432 >= PARALLEL_SPLINE_WORK):
        // verifies cancellation both inside a real parallel worker batch and across the full scan.
        let raw = spline_only_cluster(Point3::ZERO);
        let plain = crossings_on(
            &Ctx::NONE,
            1,
            &rebuilt(&raw, |_| false, false),
            false,
            &mut PairCache::default(),
            None,
            &|_| false,
        )
        .unwrap();
        assert!(!plain.is_empty());
        let plain_sig = crossing_sigs(&plain);

        let counting_early_1 = Ctx::canceling_at(u64::MAX);
        let mut cache_early_1 = PairCache::default();
        crossings_on(
            &counting_early_1,
            1,
            &rebuilt(&raw, |_| false, false),
            false,
            &mut cache_early_1,
            None,
            &|_| true,
        )
        .unwrap();
        let counting_early_4 = Ctx::canceling_at(u64::MAX);
        let mut cache_early_4 = PairCache::default();
        crossings_on(
            &counting_early_4,
            4,
            &rebuilt(&raw, |_| false, false),
            false,
            &mut cache_early_4,
            None,
            &|_| true,
        )
        .unwrap();
        let polls_early = counting_early_4.polls();
        if multi_worker {
            assert!(
                cache_early_4.meetings.len() > cache_early_1.meetings.len(),
                "expected parallel batch dispatch on spline-only cluster: par={} single={}",
                cache_early_4.meetings.len(),
                cache_early_1.meetings.len()
            );
            assert!(
                polls_early > counting_early_1.polls(),
                "expected collector and worker polls ({polls_early}) > single-thread ({})",
                counting_early_1.polls()
            );
        }

        let counting_full = Ctx::canceling_at(u64::MAX);
        let par_out = crossings_on(
            &counting_full,
            4,
            &rebuilt(&raw, |_| false, false),
            false,
            &mut PairCache::default(),
            None,
            &|_| false,
        )
        .unwrap();
        assert_eq!(crossing_sigs(&par_out), plain_sig);
        let polls_full = counting_full.polls();
        let faces = raw.face_count() as u64;
        let in_batch = polls_early.saturating_sub(4).max(1);

        // Cancel squarely inside the dispatched worker batch on early-stop and verify no partial
        // worker results were inserted into `cache.meetings`.
        let cold_batch = rebuilt(&raw, |_| false, false);
        let mut cancel_cache = PairCache::default();
        assert!(matches!(
            crossings_on(
                &Ctx::canceling_at(in_batch),
                4,
                &cold_batch,
                false,
                &mut cancel_cache,
                None,
                &|_| true,
            ),
            Err(Error::Canceled)
        ));
        if multi_worker {
            assert!(
                cancel_cache.meetings.is_empty(),
                "canceled parallel batch should not insert partial meetings, got {}",
                cancel_cache.meetings.len()
            );
        }

        for n in [1, faces, 2 * faces + 1, in_batch, polls_early, polls_full] {
            let cold = rebuilt(&raw, |_| false, false);
            assert!(
                matches!(
                    crossings_on(
                        &Ctx::canceling_at(n),
                        4,
                        &cold,
                        false,
                        &mut PairCache::default(),
                        None,
                        &|_| false,
                    ),
                    Err(Error::Canceled)
                ),
                "poll {n} of {polls_full}"
            );
            let after = crossings_on(
                &Ctx::NONE,
                4,
                &cold,
                false,
                &mut PairCache::default(),
                None,
                &|_| false,
            )
            .unwrap();
            assert_eq!(
                crossing_sigs(&after),
                plain_sig,
                "mismatch after cancel at poll {n}"
            );
        }

        // 2. Below-cutoff serial fallback (6 tasks x 2304 = 13824 < PARALLEL_SPLINE_WORK).
        let serial_raw = crossing_slabs(0.0);
        let serial_plain = crossing_sigs(
            &crossings_on(
                &Ctx::NONE,
                1,
                &rebuilt(&serial_raw, |_| false, false),
                false,
                &mut PairCache::default(),
                None,
                &|_| false,
            )
            .unwrap(),
        );
        let counting_serial = Ctx::canceling_at(u64::MAX);
        crossings_on(
            &counting_serial,
            4,
            &rebuilt(&serial_raw, |_| false, false),
            false,
            &mut PairCache::default(),
            None,
            &|_| false,
        )
        .unwrap();
        let sp = counting_serial.polls();
        for n in [1, sp / 2, sp] {
            let cold = rebuilt(&serial_raw, |_| false, false);
            assert!(
                matches!(
                    crossings_on(
                        &Ctx::canceling_at(n),
                        4,
                        &cold,
                        false,
                        &mut PairCache::default(),
                        None,
                        &|_| false,
                    ),
                    Err(Error::Canceled)
                ),
                "serial fallback poll {n} of {sp}"
            );
            let after = crossings_on(
                &Ctx::NONE,
                4,
                &cold,
                false,
                &mut PairCache::default(),
                None,
                &|_| false,
            )
            .unwrap();
            assert_eq!(crossing_sigs(&after), serial_plain);
        }
    }
}
