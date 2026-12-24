//! The volume a rigid solid sweeps, carved at a stated resolution by an octree, with
//! the cells on its wall labeled by what forms the wall there.
//!
//! For a world point `p`, the reach `D(p) = max over τ of depth(M(τ)⁻¹·p)` reads the depth along
//! the point's path through the body's own frame, the inverted trajectory (Ilieş and Shapiro, "The
//! dual of sweep", Computer-Aided Design 31(3), 1999). A rigid motion keeps distances and the
//! depth changes no faster than its point moves, so `D` changes no faster than `p` does: a cell
//! whose center `c` has `D(c) > r`, `r` its half diagonal, lies wholly inside the swept solid, one
//! with `D(c) < −r` wholly outside, and any other holds a piece of the wall and is parted, down to
//! the stated resolution. Cells that keep what they learned of the wall's sources, the body's
//! instants and features, follow Sullivan, Erdim, Perry and Frisken, "High accuracy NC milling
//! simulation using composite adaptively sampled distance fields", Computer-Aided Design 44(6),
//! 2012.
//!
//! Along `τ` the depth of a point changes no faster than the point moves through the body's frame,
//! whose speed the motion bounds: so the instants are stepped by the depth's distance from the
//! levels that matter over that speed, as a ray is stepped by a distance bound (Hart, "Sphere
//! tracing: a geometric method for the antialiased ray tracing of implicit surfaces", The Visual
//! Computer 12(10), 1996).
//!
//! Nothing smaller than the stated resolution is promised to be told apart.

use std::cell::Cell;

use super::motion::{BackBounds, Motion, Stretch, Twist};
use super::trim::{Body, Foot, Part, Shape};
use crate::{
    Result,
    hash::{HashMap, HashSet},
    math::{Aabb, Point3, Transform, Vec3},
    measure,
    mesh::bvh::on_segment,
    numeric::jet::{Jet, Jet3},
    tol,
    topo::Brep,
};
use climb::Live;

/// The most Newton's steps the slide of a cell's center onto the wall takes. It is a choice, and it is
/// reached: a slide along a crease of the depth nears the wall by a share with each step. A cell whose
/// slide has not settled by then has no wall point and names no sheet, and what is there is left to its
/// neighbors and to smaller cells: fewer steps may ask for more of those, and more spend reads on a point
/// that may lie out of the cell after all. The bevel tooth, where 246 slides are given up at 8, is the
/// same solid at 1, 4, 16 and 64.
const SLIDE_STEPS: usize = 8;

/// The most steps of false position the slide takes once it has stepped across the wall: a
/// fail-safe, as [`SLIDE_STEPS`].
const ROOT_STEPS: usize = 64;

/// What a bound on how fast a point moves is raised by for the rounding of its terms: a choice, far over
/// what they need. No term is rounded 32 times, which is `16·ε` of the terms' sizes ([`super::motion`]'s
/// margin), and that is less than this of any speed over four millionths of them; of one that is less,
/// as beside a screw's axis, what is left out moves the point by no more than its place is rounded by.
/// A larger one costs reads. A smaller one proves as much, but the reads fall elsewhere and a top
/// between two may be passed over in another cell: at just what the terms are rounded by every hard case
/// is the same solid, and of 463 wall points of a cored thread slid across two are buried and not one.
const RAISED: f64 = 1.0 + 1e-9;

/// The most pieces the motion is cut into to bound the sweep's box: a fail-safe. The box stays
/// a true bound whatever the count; fewer pieces only make it looser.
const BOX_PIECES: usize = 4096;

/// The most reads [`Carve::settle`] takes to settle a run: a fail-safe; a run not settled by then
/// is kept, which costs its cell's children reads and changes no class.
const SETTLE_READS: usize = 64;

/// The fewest cells a thread is dealt (see [`shared::carve_labeled`]): so many subtrees a thread
/// even out their costs. It changes no class.
const SHARE: usize = 32;

/// How a cell stands to the swept solid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Class {
    Removed,
    Untouched,
    Wall,
}

/// A run of instants a wall cell keeps: from `a` to `b`, and the depths of its center read there,
/// in order (only at the finest level).
#[derive(Clone, Debug)]
pub(crate) struct Run {
    pub a: f64,
    pub b: f64,
    pub reads: Vec<(f64, f64)>,
}

/// A top the reads of a run show (see [`Carve::peaks`]).
struct Peak {
    from: f64,
    most: f64,
    bracket: (f64, f64),
    share: (f64, f64),
}

/// What a walk along the instants found for one cell.
pub(crate) struct Walk {
    pub class: Class,
    /// For a wall cell, the runs that hold every instant at which the depth of its center reaches
    /// `−r`.
    pub runs: Vec<Run>,
    /// For a removed cell, the instant found deep enough.
    #[cfg(test)]
    pub witness: f64,
}

/// A cell at the finest level that holds a piece of the wall.
pub(crate) struct Fine {
    pub level: usize,
    pub ijk: [i64; 3],
    pub center: Point3,
    pub runs: Vec<Run>,
}

/// A wall cell's label, with the name made of it, where it has one.
pub(crate) type Named<N> = (Label, Option<N>);

/// What a round of [`Carve::refine`] parts its cells into, one for each.
type Round<N> = Result<Vec<Parted<N>>>;

/// What a wall cell is parted into: the cells proved inside the sweep (`true`) or outside, by place,
/// and the wall cells with their labels and names; and the depths read to tell.
pub(crate) struct Parted<N> {
    settled: Vec<([i64; 3], bool)>,
    wall: Vec<(Fine, Label, Option<N>)>,
    reads: usize,
}

/// Cells to walk: each by its place at its level and the instants its parent's runs hold.
type Cells = Vec<([i64; 3], Vec<(f64, f64)>)>;

/// Counts at one level of the octree.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Level {
    /// The cells of each [`Class`], in its order.
    pub cells: [usize; 3],
    pub reads: usize,
}

impl Level {
    fn count(&mut self, class: Class, cells: usize) {
        self.cells[class as usize] += cells;
    }

    /// Adds what was counted at the same level elsewhere.
    fn join(&mut self, other: &Level) {
        for (own, more) in self.cells.iter_mut().zip(other.cells) {
            *own += more;
        }
        self.reads += other.reads;
    }
}

/// The carve: counts by level, the volumes it proves, and its finest wall cells.
pub(crate) struct Outcome {
    pub levels: Vec<Level>,
    /// The cells' side at the finest level.
    pub side: f64,
    pub fine: Vec<Fine>,
    /// Half a finest cell's diagonal.
    pub radius: f64,
    /// Every cell proved wholly inside the sweep (`true`) or wholly outside: its level and place.
    pub settled: Vec<(usize, [i64; 3], bool)>,
    pub removed_volume: f64,
    pub wall_volume: f64,
}

/// What forms the wall at a wall point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    /// The body as it stands at the start (`false`) or the end (`true`).
    Cap(bool),
    /// An edge of the body sweeping.
    Edge,
    /// A face of the body grazing the motion.
    Face,
}

/// A finest wall cell's label.
#[derive(Clone, Copy)]
pub(crate) struct Label {
    /// `None` for a near-wall cell: no wall point lies within its radius of its center along the
    /// slide, or the slide did not settle (`settled` false).
    wall: Option<WallPoint>,
    #[cfg(test)]
    settled: bool,
    /// The reach at the center, refined from the runs' reads.
    top: f64,
    /// Why the slide stopped (see [`Carve::label`]'s code).
    #[cfg(test)]
    why: u8,
}

/// A point of the wall a cell's center slid onto, and its sources.
#[derive(Clone, Copy)]
pub(crate) struct WallPoint {
    p: Point3,
    /// What `D` reads there: how far the slide left it off the wall.
    off: f64,
    tau: f64,
    /// The point of the body's faces nearest where it stands on the body at `tau`.
    foot: Point3,
    part: Part,
    kind: Kind,
}

/// A slide along a Bézier curve after a motion: the body, placed by the motion at `τ`, is moved by
/// `c(τ) − c(0)`, `c` the Bézier curve of these control points over `[0, 1]`.
#[derive(Clone, Debug)]
pub(crate) struct Glide(pub Vec<Point3>);

impl Glide {
    /// `c(τ) − c(0)`, by de Casteljau's steps.
    fn at(&self, tau: f64) -> Vec3 {
        let mut p = self.0.clone();
        for n in (1..p.len()).rev() {
            for i in 0..n {
                p[i] = p[i] + (p[i + 1] - p[i]) * tau;
            }
        }
        p[0] - self.0[0]
    }

    /// `c′(τ)`: the Bézier curve of the control points' differences, times the degree.
    fn rate(&self, tau: f64) -> Vec3 {
        let n = self.0.len().saturating_sub(1);
        let mut d: Vec<Vec3> = self
            .0
            .windows(2)
            .map(|w| (w[1] - w[0]) * n as f64)
            .collect();
        for k in (1..d.len()).rev() {
            for i in 0..k {
                d[i] = d[i] + (d[i + 1] - d[i]) * tau;
            }
        }
        d.first().copied().unwrap_or(Vec3::ZERO)
    }

    /// Bounds over `[0, 1]` on `|c(τ) − c(0)|` and on `|c⁽ʲ⁾|` for `j` from 1 to 4: the `j`th
    /// derivative of a Bézier curve of degree `n` is one of degree `n − j` whose control points are
    /// the `j`th differences of the curve's times `n!/(n − j)!`, and a Bézier curve lies in its
    /// control points' hull.
    fn bounds(&self) -> [f64; 5] {
        let n = self.0.len().saturating_sub(1);
        let mut g = [0.0; 5];
        g[0] = self.0.iter().map(|p| p.dist(self.0[0])).fold(0.0, f64::max);
        let mut diff: Vec<Vec3> = self.0.iter().map(|p| *p - Point3::ZERO).collect();
        let mut scale = 1.0;
        for (j, gj) in g.iter_mut().enumerate().skip(1) {
            if j > n {
                break;
            }
            diff = diff.windows(2).map(|w| w[1] - w[0]).collect();
            scale *= (n + 1 - j) as f64;
            *gj = scale * diff.iter().map(|d| d.norm()).fold(0.0, f64::max);
        }
        g
    }

    /// `b`, the bounds of a motion undone, made the bounds of the motion followed by the glide.
    /// Undone, the whole is `x ↦ A(x − g(τ)) + a`, `g = c − c(0)`: its linear part is the
    /// motion's, and Leibniz's rule bounds the derivatives of `A·g`. The body twist's turn is the
    /// motion's, and its velocity gains `Aᵀ`-turned `g′`, whose derivative is no more than
    /// `|A′||g′| + |g″|`.
    fn undone(&self, b: &BackBounds) -> BackBounds {
        let g = self.bounds();
        let choose = |k: usize, j: usize| -> f64 {
            (0..j).fold(1.0, |c, i| c * (k - i) as f64 / (i + 1) as f64)
        };
        let mut out = *b;
        for k in 0..5 {
            // `j` counts up one bound and down the other.
            #[allow(clippy::needless_range_loop)]
            for j in 0..=k {
                out.shift[k] += choose(k, j) * b.lin[k - j] * g[j];
            }
        }
        out.v[0] += g[1];
        out.v[1] += b.lin[1] * g[1] + g[2];
        out
    }
}

/// Where `motion`, then `glide`, puts the body at `τ`.
fn pose_of(motion: &Motion, glide: Option<&Glide>, tau: f64) -> Transform {
    let pose = motion.rate(tau).0;
    match glide {
        Some(g) => pose.then(&Transform::translation(g.at(tau))),
        None => pose,
    }
}

/// The runs of `n` equal ones of the motion that hold the instants from `x` to `y`, and one more either
/// side: a place a rounding short of a run's end may be read as in the next, or the other way.
fn runs_over(n: usize, x: f64, y: f64) -> std::ops::RangeInclusive<usize> {
    let at = |t: f64| ((t * n as f64) as usize).min(n - 1);
    at(x).saturating_sub(1)..=(at(y) + 1).min(n - 1)
}

/// Bounds on the speed of a point through the body's frame: over the whole motion, and over each of
/// as many equal runs of it as there are, none where the motion is not bounded run by run. A path
/// that turns sharply in one place moves far points fast there alone.
pub(crate) struct Pace {
    most: f64,
    runs: Vec<f64>,
}

impl Pace {
    /// The most over the instants from `x` to `y`.
    pub(crate) fn over(&self, x: f64, y: f64) -> f64 {
        let n = self.runs.len();
        if n == 0 {
            return self.most;
        }
        (self.runs[runs_over(n, x, y)].iter().copied()).fold(0.0, f64::max)
    }

    /// The first instant after `t` at which the point may have moved as far as `gap`.
    fn after(&self, t: f64, gap: f64) -> f64 {
        let n = self.runs.len();
        let (mut t, mut gap) = (t, gap);
        if n > 0 {
            loop {
                let i = ((t * n as f64) as usize).min(n - 1);
                let (s, end) = (self.over(t, t), (i + 1) as f64 / n as f64);
                if s * (end - t) >= gap || i + 1 == n {
                    return if s > 0.0 { t + gap / s } else { f64::INFINITY };
                }
                gap -= s * (end - t);
                t = end.max(t.next_up());
            }
        }
        let left = (self.most > 0.0).then(|| gap / self.most);
        left.map_or(f64::INFINITY, |left| t + left)
    }
}

/// A body moving, ready to be carved.
pub(crate) struct Carve<'a> {
    shape: Shape<'a>,
    parts: Body<'a>,
    motion: &'a Motion,
    glide: Option<Glide>,
    span: (f64, f64),
    steady: Option<(Twist, Transform)>,
    bounds: Option<BackBounds>,
    /// Of a motion along a path, its runs of instants: tighter bounds on its speeds.
    stretches: Option<Vec<Stretch>>,
    /// The body's bounding sphere's radius.
    pub rho: f64,
    /// The root cube's least corner and side: it holds the whole sweep.
    pub lo: Point3,
    pub size: f64,
    reads: Cell<usize>,
    /// How close to the wall a label's slide stops, and how closely its tops are searched for:
    /// `tol::LINEAR`, unless a measurement asks for tighter.
    pub(crate) slide_tol: Cell<f64>,
}

impl<'a> Carve<'a> {
    /// The carve of `body` moved by `motion` over `τ ∈ [0, 1]`, where its depth can be read, its
    /// faces meshed and the motion's speeds bounded; else `None`.
    pub(crate) fn new(body: &'a Brep, motion: &'a Motion) -> Option<Carve<'a>> {
        Self::with(body, motion, Shape::of(body)?, None)
    }

    fn with(
        body: &'a Brep,
        motion: &'a Motion,
        shape: Shape<'a>,
        glide: Option<Glide>,
    ) -> Option<Carve<'a>> {
        let parts = Body::of(body)?;
        let steady = motion
            .steady()
            .filter(|_| glide.is_none())
            .map(|tw| (tw, motion.rate(0.0).0.inverse()));
        let bounds = match &glide {
            Some(g) => motion.back_bounds().map(|b| g.undone(&b)),
            None => motion.back_bounds(),
        };
        if steady.is_none() && bounds.is_none() {
            return None;
        }
        let stretches = motion.stretches().filter(|_| glide.is_none());
        let bb = measure::bbox(body);
        let c0 = bb.min + (bb.max - bb.min) * 0.5;
        let rho = 0.5 * bb.diagonal();
        // The world speed of the body point drawn at `c0`: steady, `|ω × c0 + V|`; else no more
        // than `Ω|c0| + V`. Over a piece `Δτ` long it moves no more than that times `Δτ/2` from
        // where it is at the piece's middle, so balls about those places, grown by that, hold
        // the bounding sphere's every place.
        let speed = match &steady {
            Some((tw, _)) => tw.at(c0).norm(),
            None => {
                let b = bounds.as_ref()?;
                b.omega[0] * c0.norm() + b.v[0]
            }
        };
        // Pieces so short that a ball grows by no more than a quarter of `rho`: any number of them
        // bounds the sweep, and more of them more tightly.
        let n = ((2.0 * speed / rho).ceil() as usize).clamp(1, BOX_PIECES);
        let grow = rho + speed * 0.5 / n as f64;
        let grown = Vec3::new(grow, grow, grow);
        let mut swept = Aabb::EMPTY;
        for k in 0..n {
            let at = pose_of(motion, glide.as_ref(), (k as f64 + 0.5) / n as f64).point(c0);
            swept.add(at - grown);
            swept.add(at + grown);
        }
        let ext = swept.max - swept.min;
        let size = ext.x.max(ext.y).max(ext.z);
        let mid = swept.min + ext * 0.5;
        Some(Carve {
            shape,
            parts,
            motion,
            glide,
            span: (0.0, 1.0),
            steady,
            bounds,
            stretches,
            rho,
            lo: mid - Vec3::new(size, size, size) * 0.5,
            size,
            reads: Cell::new(0),
            slide_tol: Cell::new(tol::LINEAR),
        })
    }

    /// How many depths have been read.
    pub(crate) fn reads(&self) -> usize {
        self.reads.get()
    }

    /// Where the body is at `τ`.
    pub(crate) fn pose(&self, tau: f64) -> Transform {
        pose_of(self.motion, self.glide.as_ref(), tau)
    }

    /// Where the body is at `τ`, and its velocity there. A glide `g` after the motion leaves the
    /// turn as it is and makes the velocity at `p` that of the motion at `p − g`, plus `g′`.
    pub(crate) fn rate(&self, tau: f64) -> (Transform, Twist) {
        let (_, twist) = self.motion.rate(tau);
        let v = match &self.glide {
            Some(g) => twist.v - twist.omega.cross(g.at(tau)) + g.rate(tau),
            None => twist.v,
        };
        (self.pose(tau), Twist { v, ..twist })
    }

    /// How deep the body at `τ` holds `p`.
    pub(crate) fn depth(&self, p: Point3, tau: f64) -> f64 {
        self.reads.set(self.reads.get() + 1);
        self.shape.depth(self.pose(tau).inverse().point(p))
    }

    /// The exact signed distance of the body at `τ` from `p`, more than zero inside, where it lies
    /// within `radius` of zero; farther off, a bound that lies more than `radius` from zero (see
    /// [`Body::nearest_within`]). With the nearest body point and its part, where found.
    pub(crate) fn exact(&self, p: Point3, tau: f64, radius: f64) -> (f64, Option<(Point3, Part)>) {
        self.reads.set(self.reads.get() + 1);
        self.parts
            .nearest_within(self.pose(tau).inverse().point(p), radius)
    }

    /// The depth read for labels: exact within `radius` of zero where `radius` is given, else the
    /// carve's own.
    fn read(&self, p: Point3, tau: f64, radius: Option<f64>) -> f64 {
        match radius {
            Some(r) => self.exact(p, tau, r).0,
            None => self.depth(p, tau),
        }
    }

    /// No less than the speed of `M(τ)⁻¹·p` along `τ`, so of its depth, at any instant of the motion.
    pub(crate) fn speed(&self, p: Point3) -> f64 {
        self.speed_over(p, self.span)
    }

    /// [`Carve::speed`] at the instants from `x` to `y`. A steady twist's speed is the same all along
    /// its own flow; any other's is bounded run by run ([`Motion::stretches`]) or along the point's own
    /// path ([`Motion::back_path`]). Raised for the rounding of the terms ([`RAISED`]).
    pub(crate) fn speed_over(&self, p: Point3, (x, y): (f64, f64)) -> f64 {
        let s = match (&self.steady, &self.stretches) {
            (Some((tw, back0)), _) => tw.at(back0.point(p)).norm(),
            (_, Some(runs)) => (runs[runs_over(runs.len(), x, y)].iter())
                .map(|r| r.speed(p))
                .fold(0.0, f64::max),
            _ => self.path(p, (x, y)).map_or_else(
                || {
                    self.bounds
                        .as_ref()
                        .map_or(f64::INFINITY, |b| b.of(1, p.norm()))
                },
                |d| d[0],
            ),
        };
        s * RAISED
    }

    /// The least rate `w` such that the bounds on the derivatives of `M(τ)⁻¹·p` along `τ`, the second to
    /// the fourth, are no more than the first's times `w`, `w²` and `w³`: a turn's own rate, and
    /// nothing of a slide.
    pub(crate) fn quickness(&self, p: Point3) -> f64 {
        let Some(b) = &self.bounds else { return 0.0 };
        let of = |k: usize| b.of(k, p.norm());
        let first = of(1);
        (2..5)
            .map(|k| of(k) / first)
            .zip([1.0, 0.5, 1.0 / 3.0])
            .map(|(x, root): (f64, f64)| if first > 0.0 { x.powf(root) } else { 0.0 })
            .fold(0.0, f64::max)
    }

    /// [`Motion::back_path`] of `p` over the instants from `x` to `y`, where no glide follows.
    fn path(&self, p: Point3, (x, y): (f64, f64)) -> Option<[f64; 3]> {
        if self.glide.is_some() {
            return None;
        }
        self.motion.back_path(p, 0.5 * (x + y), 0.5 * (y - x))
    }

    /// No less than the second derivative of `M(τ)⁻¹·p` along `τ` at the instants from `x` to `y`.
    fn bend_over(&self, p: Point3, span: (f64, f64)) -> Option<f64> {
        if let Some(runs) = &self.stretches {
            let over = runs[runs_over(runs.len(), span.0, span.1)].iter();
            return Some(over.map(|r| r.second(p)).fold(0.0, f64::max) * RAISED);
        }
        let own = self.path(p, span).map(|d| d[1]);
        own.or(self.bounds.as_ref().map(|b| b.of(2, p.norm())))
    }

    /// No less than the third derivative of `M(τ)⁻¹·p` along `τ` at the instants from `x` to `y`.
    fn third_over(&self, p: Point3, span: (f64, f64)) -> Option<f64> {
        let own = self.path(p, span).map(|d| d[2]);
        own.or(self.bounds.as_ref().map(|b| b.of(3, p.norm())))
    }

    /// The first two derivatives of `M(τ)⁻¹·p` along `τ`; `None` as for [`Motion::pose_jet`], or where a
    /// glide follows.
    fn going(&self, p: Point3, tau: f64) -> Option<[Vec3; 2]> {
        if self.glide.is_some() {
            return None;
        }
        let pose = self.motion.pose_jet(Jet::var(0, tau))?;
        let y = pose.back_vector(Jet3::constant(p - Point3::ZERO) - pose.t);
        Some([1, 2].map(|k| {
            let by = [k, 0, 0];
            Vec3::new(y.x.d(by), y.y.d(by), y.z.d(by))
        }))
    }

    /// The instant after `t` until which `M(τ)⁻¹·p` moves no farther than `gap`, or `b` where that
    /// comes first: by its speed at `t` and the most that changes by up to `b`, `bend`, where told.
    fn until(&self, p: Point3, t: f64, gap: f64, (s, bend): (f64, Option<f64>), b: f64) -> f64 {
        let by = match bend {
            Some(k) => {
                let v = self
                    .motion
                    .body_twist(t)
                    .at(self.pose(t).inverse().point(p))
                    .norm();
                // `v·h + k·h²/2 ≤ gap`, raised as [`Carve::speed_over`] is.
                2.0 * gap / ((v + (v * v + 2.0 * k * gap).sqrt()) * RAISED)
            }
            None => gap / s,
        };
        if !by.is_finite() {
            return b;
        }
        (t + by.max(gap / s)).max(t.next_up()).min(b)
    }

    /// How fast `p` moves through the body's frame, instant by instant.
    pub(crate) fn pace(&self, p: Point3) -> Pace {
        let runs = self.stretches.iter().flatten();
        Pace {
            most: self.speed(p),
            runs: runs.map(|r| r.speed(p) * RAISED).collect(),
        }
    }

    /// The cell of center `c` and half diagonal `r`, searched over the instants of `within`, which
    /// hold every instant at which its depth reaches `−r`.
    ///
    /// From an instant where the depth `f` lies under `−r − η`, `η = r/2`, it stays under `−r`
    /// for `(−r − f)/s`, `s` the speed: those instants are stepped over. From any other, the step
    /// is the depth's distance from the nearer of the levels `−r` and `r` over the speed, but no
    /// less than `η/s`, and the whole step is kept. So the runs kept hold every instant where the
    /// depth reaches `−r`, and each step moves at least `η/s`: no more than `2s|within|/r + 2` reads
    /// a run. A depth over `r` read anywhere proves the cell removed and ends the walk. A run none
    /// of whose reads reaches `−r` is settled by [`Carve::settle`]. With no run left the depth
    /// stays under `−r` throughout and the cell is untouched. Each run keeps its reads, and the
    /// read that closed it.
    pub(crate) fn walk(&self, c: Point3, r: f64, within: &[(f64, f64)]) -> Walk {
        let pace = self.stretches.as_ref().map(|_| self.pace(c));
        let eta = 0.5 * r;
        let mut runs: Vec<Run> = Vec::new();
        for &(a, b) in within {
            let s = self.speed_over(c, (a, b));
            let bend = (self.steady.is_none())
                .then(|| self.path(c, (a, b)).map(|d| d[1]))
                .flatten();
            let mut t = a;
            let mut open: Option<Run> = None;
            loop {
                let f = self.depth(c, t);
                if f > r {
                    return Walk {
                        class: Class::Removed,
                        runs: Vec::new(),
                        #[cfg(test)]
                        witness: t,
                    };
                }
                let near = f >= -r - eta;
                let within = (r - f).min((f + r).abs()).max(eta);
                let gap = if near { within } else { -r - f };
                let next = match &pace {
                    Some(pace) => pace.after(t, gap).max(t.next_up()).min(b),
                    None => self.until(c, t, gap, (s, bend), b),
                };
                if near {
                    let run = open.get_or_insert(Run {
                        a: t,
                        b: next,
                        reads: Vec::new(),
                    });
                    run.b = next;
                    run.reads.push((t, f));
                } else if let Some(mut run) = open.take() {
                    run.reads.push((t, f));
                    runs.push(run);
                }
                if t >= b {
                    break;
                }
                t = next;
            }
            if let Some(run) = open.take() {
                runs.push(run);
            }
        }
        runs.retain_mut(|run| self.settle(c, r, self.speed_over(c, (run.a, run.b)), run));
        let class = match runs[..] {
            [] => Class::Untouched,
            _ => Class::Wall,
        };
        Walk {
            class,
            runs,
            #[cfg(test)]
            witness: f64::NAN,
        }
    }

    /// Whether a run must be kept: whether the depth of `c` may reach `−r` in it. Where no read
    /// of it does, the method of Piyavskii and Shubert (B. O. Shubert, "A sequential method
    /// seeking the global maximum of a function", SIAM J. Numer. Anal. 9(3), 1972) bounds the
    /// depth between each two reads by where lines of slope `s` from them meet, and reads at the
    /// highest such bound, until every bound falls under `−r` (the run is dropped) or a read
    /// reaches `−r` (it is kept). After [`SETTLE_READS`] reads it is kept, a fail-safe.
    fn settle(&self, c: Point3, r: f64, s: f64, run: &mut Run) -> bool {
        if run.reads.iter().any(|x| x.1 >= -r) {
            return true;
        }
        if s == 0.0 {
            // The depth is the same at every instant.
            return false;
        }
        let roof = |x: (f64, f64), y: (f64, f64)| 0.5 * (x.1 + y.1 + s * (y.0 - x.0));
        for _ in 0..SETTLE_READS {
            let top = run
                .reads
                .windows(2)
                .enumerate()
                .map(|(k, w)| (k, roof(w[0], w[1])))
                .max_by(|x, y| x.1.total_cmp(&y.1));
            let Some((k, top)) = top else {
                return false;
            };
            if top < -r {
                return false;
            }
            let ((x, fx), (y, fy)) = (run.reads[k], run.reads[k + 1]);
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                return true;
            }
            let fm = self.depth(c, m);
            run.reads.insert(k + 1, (m, fm));
            if fm >= -r {
                return true;
            }
        }
        true
    }

    /// The center and half diagonal of cell `ijk` at `level`.
    pub(crate) fn cell(&self, level: usize, ijk: [i64; 3]) -> (Point3, f64) {
        let side = self.size / (1u64 << level) as f64;
        let c = self.lo
            + Vec3::new(
                (ijk[0] as f64 + 0.5) * side,
                (ijk[1] as f64 + 0.5) * side,
                (ijk[2] as f64 + 0.5) * side,
            );
        (c, side * 3f64.sqrt() * 0.5)
    }

    /// The finest level a carve to `resolution` reaches.
    fn depth_for(&self, resolution: f64) -> usize {
        ((self.size / resolution).log2().ceil().max(0.0)) as usize
    }

    fn empty(&self, depth: usize) -> Outcome {
        let side = self.size / (1u64 << depth) as f64;
        Outcome {
            levels: vec![Level::default(); depth + 1],
            side,
            radius: side * 3f64.sqrt() * 0.5,
            removed_volume: 0.0,
            wall_volume: 0.0,
            fine: Vec::new(),
            settled: Vec::new(),
        }
    }

    /// Walks `cells`, at level `from`, and their children down to the level before `to`, adding
    /// to `out`; the finest level is `depth`. The cells left to walk at level `to`.
    ///
    /// A child's center lies `o = r/2` from its parent's, and its half diagonal is `r' = r/2`.
    /// Where the child's depth reaches `−r'`, the parent's reaches `−r' − o = −r`, which the
    /// parent's runs hold: so the margin the parent needs past its own `−r` is `o + r' − r = 0`,
    /// and the child searches only its parent's runs and drops no instant that matters to it. Its
    /// own runs, found within them, are subsets of them.
    fn descend(
        &self,
        mut cells: Cells,
        from: usize,
        to: usize,
        depth: usize,
        out: &mut Outcome,
    ) -> Cells {
        for level in from..to.min(depth + 1) {
            let side = self.size / (1u64 << level) as f64;
            let before = self.reads();
            let mut counts = Level::default();
            let mut next = Vec::new();
            let last = level == depth;
            for (ijk, within) in cells {
                let (c, r) = self.cell(level, ijk);
                let w = self.walk(c, r, &within);
                counts.count(w.class, 1);
                match w.class {
                    Class::Removed => {
                        out.settled.push((level, ijk, true));
                        out.removed_volume += side.powi(3);
                    }
                    Class::Untouched => out.settled.push((level, ijk, false)),
                    Class::Wall if last => {
                        out.wall_volume += side.powi(3);
                        out.fine.push(Fine {
                            level,
                            ijk,
                            center: c,
                            runs: w.runs,
                        });
                    }
                    Class::Wall => {
                        let kept = instants(&w.runs);
                        next.extend((0..8).map(|k| (child(ijk, k), kept.clone())));
                    }
                }
            }
            counts.reads = self.reads() - before;
            out.levels[level].join(&counts);
            cells = next;
        }
        cells
    }

    /// The top of the depth of `p` between `x0` and `x1`, and its instant, by golden section
    /// (Kiefer 1953) to the instants the point takes to move a quarter of `tol::LINEAR` through
    /// the body's frame: where the depth has one top there, the top found is within a quarter of
    /// `tol::LINEAR` of it, even at a corner of the depth, so a slide that asks for `tol::LINEAR`
    /// is not held off by the search's own error.
    fn top(&self, p: Point3, s: f64, x0: f64, x1: f64, exact: Option<f64>) -> (f64, f64) {
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let tol_tau = self.close(s);
        let (mut a, mut b) = (x0, x1);
        let (fa, fb) = (self.read(p, a, exact), self.read(p, b, exact));
        let mut best = if fa >= fb { (fa, a) } else { (fb, b) };
        let keep = |f: f64, x: f64, best: &mut (f64, f64)| {
            if f > best.0 {
                *best = (f, x);
            }
        };
        if b - a <= tol_tau {
            return best;
        }
        let mut u = b - g * (b - a);
        let mut v = a + g * (b - a);
        let (mut fu, mut fv) = (self.read(p, u, exact), self.read(p, v, exact));
        keep(fu, u, &mut best);
        keep(fv, v, &mut best);
        // The bracket stops shrinking where its points meet in rounding: so far and no farther.
        while b - a > tol_tau && a < u && u < v && v < b {
            if fu >= fv {
                b = v;
                v = u;
                fv = fu;
                u = b - g * (b - a);
                fu = self.read(p, u, exact);
                keep(fu, u, &mut best);
            } else {
                a = u;
                u = v;
                fu = fv;
                v = a + g * (b - a);
                fv = self.read(p, v, exact);
                keep(fv, v, &mut best);
            }
        }
        best
    }

    /// Parts the wall cells of `out` further, below the stated resolution but no smaller than
    /// `finest`: only those with no wall point, and those a neighbor of which, of whatever size,
    /// is named otherwise. The rest are left as they are: their 26 neighbors say with them that
    /// one sheet forms the wall there. `named` are the cells' labels and names, and the new ones
    /// are returned; the cells that remain keep their order, the new ones after them.
    ///
    /// The cells are parted in rounds, `part` parting each round's as [`Carve::parted`] does.
    /// Whether two cells part each other changes only with one of them, so a round looks about the
    /// cells the one before made and no others.
    pub(crate) fn refine<N: Copy + PartialEq>(
        &self,
        out: Outcome,
        named: Vec<Named<N>>,
        finest: f64,
        part: &mut dyn FnMut(&[Fine]) -> Round<N>,
    ) -> Result<(Outcome, Vec<Named<N>>)> {
        let last = ((self.size / finest).log2().ceil().max(0.0)) as usize;
        let mut out = out;
        let mut cells: Vec<Option<(Fine, Label, Option<N>)>> = std::mem::take(&mut out.fine)
            .into_iter()
            .zip(named)
            .map(|(f, (l, n))| Some((f, l, n)))
            .collect();
        let mut at = Leaves::default();
        // The cells that have been parted.
        let mut above: HashSet<(usize, [i64; 3])> = HashSet::default();
        for (i, c) in cells.iter().enumerate() {
            let Some((f, ..)) = c else { continue };
            at.insert((f.level, f.ijk), i);
            for up in 1..=f.level {
                let over = (f.level - up, f.ijk.map(|x| x >> up));
                if !above.insert(over) {
                    break;
                }
            }
        }
        let mut fresh = 0..cells.len();
        loop {
            let mut go: Vec<usize> = Vec::new();
            for i in fresh {
                let Some((f, _, name)) = &cells[i] else {
                    continue;
                };
                let Some(name) = name else {
                    go.push(i);
                    continue;
                };
                for j in touching(&at, &above, f) {
                    if let Some((_, _, Some(other))) = &cells[j]
                        && name != other
                    {
                        go.extend([i, j]);
                    }
                }
            }
            go.sort_unstable();
            go.dedup();
            go.retain(|&i| cells[i].as_ref().is_some_and(|c| c.0.level < last));
            if go.is_empty() {
                break;
            }
            let gone: Vec<Fine> = (go.iter())
                .filter_map(|&i| cells[i].take().map(|c| c.0))
                .collect();
            for f in &gone {
                at.remove(&(f.level, f.ijk));
                above.insert((f.level, f.ijk));
                out.wall_volume -= (self.size / (1u64 << f.level) as f64).powi(3);
            }
            let first = cells.len();
            for (f, p) in gone.iter().zip(part(&gone)?) {
                let level = f.level + 1;
                let volume = (self.size / (1u64 << level) as f64).powi(3);
                if out.levels.len() <= level {
                    out.levels.resize(level + 1, Level::default());
                }
                let counts = &mut out.levels[level];
                counts.reads += p.reads;
                counts.count(Class::Wall, p.wall.len());
                out.wall_volume += volume * p.wall.len() as f64;
                for (ijk, removed) in p.settled {
                    if removed {
                        counts.count(Class::Removed, 1);
                        out.removed_volume += volume;
                    } else {
                        counts.count(Class::Untouched, 1);
                    }
                    out.settled.push((level, ijk, removed));
                }
                for (f, l, n) in p.wall {
                    at.insert((level, f.ijk), cells.len());
                    cells.push(Some((f, l, n)));
                }
            }
            fresh = first..cells.len();
        }
        out.side = self.size / (1u64 << last) as f64;
        out.radius = out.side * 3f64.sqrt() * 0.5;
        let mut named = Vec::new();
        for (f, l, n) in cells.into_iter().flatten() {
            out.fine.push(f);
            named.push((l, n));
        }
        Ok((out, named))
    }

    /// The eight cells `f` is parted into, each wall cell of them with what `name` makes of it.
    pub(crate) fn parted<N>(&self, f: &Fine, name: &dyn Fn(&Fine, f64) -> Named<N>) -> Parted<N> {
        let mut out = Parted {
            settled: Vec::new(),
            wall: Vec::new(),
            reads: 0,
        };
        let level = f.level + 1;
        let kept = instants(&f.runs);
        for k in 0..8 {
            let ijk = child(f.ijk, k);
            let (center, r) = self.cell(level, ijk);
            let before = self.reads();
            let w = self.walk(center, r, &kept);
            out.reads += self.reads() - before;
            if w.class != Class::Wall {
                out.settled.push((ijk, w.class == Class::Removed));
                continue;
            }
            let runs = w.runs;
            let f = Fine {
                level,
                ijk,
                center,
                runs,
            };
            let (l, n) = name(&f, r);
            out.wall.push((f, l, n));
        }
        out
    }

    /// The reach at the center of a wall cell of half diagonal `r`, where it is less than zero, to
    /// within `tol::LINEAR`: read over its runs, which hold every instant the center comes within
    /// `r` of the body, by the method of Piyavskii and Shubert (see [`Carve::settle`]), the gap
    /// between two reads that may rise highest read next, until none can rise more than that over
    /// the most read, or that reaches `enough`.
    pub(crate) fn deepest(&self, cell: &Fine, r: f64, enough: f64) -> Result<f64> {
        let (c, pace) = (cell.center, self.pace(cell.center));
        let read = |t: f64| self.exact(c, t, 3.0 * r).0;
        let mut best = f64::NEG_INFINITY;
        let mut gaps = Vec::new();
        for run in &cell.runs {
            let (fa, fb) = (read(run.a), read(run.b));
            best = best.max(fa).max(fb);
            gaps.push((run.a, fa, run.b, fb));
        }
        let mut reads = 0;
        let roof = |g: &(f64, f64, f64, f64)| 0.5 * (g.1 + g.3 + pace.over(g.0, g.2) * (g.2 - g.0));
        while best < enough {
            let top = (0..gaps.len()).max_by(|&i, &j| roof(&gaps[i]).total_cmp(&roof(&gaps[j])));
            let Some(top) = top.filter(|&k| roof(&gaps[k]) > best + tol::LINEAR) else {
                break;
            };
            let (x, fx, y, fy) = gaps.swap_remove(top);
            let s = pace.over(x, y);
            let m = (0.5 * (x + y) + (fy - fx) / (2.0 * s)).clamp(x, y);
            if !(m > x && m < y) {
                continue;
            }
            reads += 1;
            if reads > walk::READS {
                return Err(walk::unsupported(
                    "a reach not settled in the reads allowed",
                ));
            }
            let fm = read(m);
            best = best.max(fm);
            gaps.extend([(x, fx, m, fm), (m, fm, y, fy)]);
        }
        Ok(best)
    }

    /// The tops the reads of a run show: the reads no less than those beside them, each with the
    /// bracket the ones beside it make, or the run's ends, and its share of the run, from the
    /// least read between it and the top before to the least between it and the next.
    fn peaks(run: &Run) -> Vec<Peak> {
        let at = |k: usize| run.reads[k];
        let n = run.reads.len();
        let mut out: Vec<Peak> = Vec::new();
        // The least read since the last top.
        let mut low = (run.a, f64::INFINITY);
        for k in 0..n {
            let (t, f) = at(k);
            if f <= low.1 {
                low = (t, f);
            }
            if (k > 0 && at(k - 1).1 >= f) || (k + 1 < n && at(k + 1).1 > f) {
                continue;
            }
            if let Some(last) = out.last_mut() {
                last.share.1 = low.0;
            }
            out.push(Peak {
                from: t,
                most: f,
                bracket: (
                    if k == 0 { run.a } else { at(k - 1).0 },
                    if k + 1 == n { run.b } else { at(k + 1).0 },
                ),
                share: (if out.is_empty() { run.a } else { low.0 }, run.b),
            });
            low = (t, f);
        }
        out
    }

    /// The tops of a finest wall cell of half diagonal `r`: of its center's depth over each run,
    /// one climbed from each top the run's reads show. A top changes no more than `2r` between two
    /// points of the cell, and stands over the read it was found by no more than `s` times the
    /// stretch to the reads beside it: one that cannot come up to the most read is not climbed.
    fn tops(&self, cell: &Fine, r: f64) -> Vec<Live> {
        let pace = self.pace(cell.center);
        let most = (cell.runs.iter().flat_map(|run| &run.reads))
            .map(|x| x.1)
            .fold(f64::NEG_INFINITY, f64::max);
        let mut out = Vec::new();
        for run in &cell.runs {
            let s = pace.over(run.a, run.b);
            for peak in Self::peaks(run) {
                let (x0, x1) = peak.bracket;
                let rise = s * (peak.from - x0).max(x1 - peak.from);
                if peak.most + rise < most - 2.0 * r {
                    continue;
                }
                let ends = (run.a, run.b);
                let top = self.climb(cell.center, s, peak.from, peak.bracket, ends, 3.0 * r);
                out.push(Live {
                    bracket: peak.bracket,
                    share: peak.share,
                    run: ends,
                    top,
                });
            }
        }
        out
    }

    /// Labels a finest wall cell of half diagonal `r`.
    ///
    /// `D` at a point within `r` of the center is the most of the tops there: one that at the center
    /// lies more than `2r` under the deepest cannot be deepest there. Each is climbed to (see
    /// [`Carve::climb`]). Let `D(c)` be the deepest, at `τ`, and `P` the center's nearest body
    /// point there, carried out to the world.
    ///
    /// - Where `|D(c)| > r` no wall point lies within the cell's ball: the ball of radius `|D(c)|`
    ///   about the center lies wholly inside the sweep, or wholly outside.
    /// - Where `−r ≤ D(c) < 0`, `P` is a wall point: the body holds it at `τ`, and it lies on the
    ///   rim of the ball of radius `−D(c)`, which the sweep stays out of.
    /// - Where `0 < D(c) ≤ r`, `P` lies on the body's boundary at `τ`, and is a wall point unless
    ///   the body holds it at another instant, which is asked (see [`Carve::stands`]). Where two
    ///   faces are as near at `τ`, neither one's nearest point lies on the wall but where the edge
    ///   between them sweeps, whose nearest point is tried first.
    ///
    /// Where no such point is a wall point the center slides onto the wall by Newton's steps along
    /// the depth's gradient at the deepest instant, the way from the nearest body point, of length
    /// one (read by central differences `tol::LINEAR` apart beside an edge), and by false position
    /// along the step that crosses the wall, until `D` reads within `tol::LINEAR` of zero or the
    /// wall is bracketed that closely. A slide that leaves the cell's ball, or does not settle in
    /// [`SLIDE_STEPS`], makes the cell a near-wall cell.
    ///
    /// The wall point's instant is a cap where it lies within `2·tol::LINEAR/s` of an end of the
    /// span (the point moves no more than `2·tol::LINEAR` through the body's frame from there),
    /// its part an edge where an edge lies within `tol::LINEAR` of the body point, else a face.
    ///
    /// Every depth a label reads is the body's exact signed distance wherever that lies within
    /// `3r` of zero, which holds each value it compares: tops from `−r` up, and the runs within
    /// `2r` of the deepest.
    pub(crate) fn label(&self, cell: &Fine, r: f64) -> Label {
        let c = cell.center;
        let s = self.speed(c);
        let eps = self.slide_tol.get();
        let radius = 3.0 * r;
        let mut live = self.tops(cell, r);
        // The deepest first.
        live.sort_by(|x, y| y.top.f.total_cmp(&x.top.f));
        let Some(top) = live.first().map(|x| x.top) else {
            return Label {
                wall: None,
                #[cfg(test)]
                settled: false,
                top: f64::NEG_INFINITY,
                #[cfg(test)]
                why: 6,
            };
        };
        let deepest = top.f;
        live.retain(|x| x.top.f >= deepest - 2.0 * r);
        let (mut p, mut d, mut m) = (c, deepest, top);
        let mut settled = d.abs() <= eps;
        // Why the slide stopped: 0 on the wall at once, 1 by Newton, 2 by false position, 3 false
        // position spent, 4 a step past twice the radius, or the wall crossed out of the cell's
        // ball, 5 steps spent, 6 no way to step, 7 the wall out of the cell's reach.
        let mut why = if settled { 0 } else { 5 };
        if !settled && d.abs() > r {
            (settled, why) = (true, 7);
        }
        let placed = |at: Point3, t: f64| self.pose(t).point(at);
        let mut way: Option<Vec3> = None;
        // The last step's `D` before it and its length.
        let mut last: Option<(f64, f64)> = None;
        for _ in 0..SLIDE_STEPS {
            if settled {
                break;
            }
            // The edge the two nearest faces share, at the same instant.
            if let (Some(faces), Some(foot)) = (m.tie, m.foot)
                && let pose = self.pose(m.t)
                && let Some((at, e)) = self.parts.between(faces, pose.inverse().point(p))
            {
                let (on, part) = (pose.point(at), Part::Edge(e));
                let moved = on.dist(c);
                let put = (at, part, false);
                if moved <= r && self.stands((on, moved), m.t, put, &live, radius).is_none() {
                    m.foot = Some(Foot { at, part, ..foot });
                    (p, d, settled, why) = (on, 0.0, true, 1);
                    break;
                }
            }
            // Out of the sweep, the nearest body point.
            if d < 0.0
                && let Some(foot) = m.foot
                && let on = placed(foot.at, m.t)
                && on.dist(c) <= r
            {
                (p, d, settled, why) = (on, 0.0, true, 1);
                break;
            }
            let g = m.up.unwrap_or_else(|| {
                let pose = self.pose(m.t);
                let q = pose.inverse().point(p);
                let h = tol::LINEAR;
                let diff = |e: Vec3| {
                    self.reads.set(self.reads.get() + 2);
                    (self.parts.nearest_within(q + e * h, radius).0
                        - self.parts.nearest_within(q - e * h, radius).0)
                        / (2.0 * h)
                };
                pose.vector(Vec3::new(diff(Vec3::X), diff(Vec3::Y), diff(Vec3::Z)))
            });
            let gn = g.norm();
            // Newton's step; where no gradient is read, the last way stands in, a step of `d`
            // along it.
            way = (gn > 0.0).then(|| g / gn).or(way);
            let newton = if gn > 0.0 { d / gn } else { d };
            // Inside the body the exact depth is the least of the faces' distances, and its top
            // over the instants often sits where two of them tie: there `D` falls along the one
            // face's normal by only a share of the step, the same share step after step. The
            // secant of the last step's reads stretches the step by that share's inverse.
            let step = match last {
                Some((d0, s0)) if (d0 - d) * d > 0.0 => newton.max(s0 * d / (d0 - d)),
                _ => newton,
            };
            last = Some((d, step));
            let Some(u) = way else {
                why = 6;
                break;
            };
            let next = p - u * step;
            let moved = next.dist(c);
            // Far off the cell the center's runs no longer bound the reach: give up.
            if moved > 2.0 * r {
                why = 4;
                break;
            }
            // A whole step ends on the nearest body point.
            let whole = d > 0.0 && step == newton;
            let found = match m.foot.filter(|_| whole && m.up.is_some()) {
                Some(foot) => {
                    let on = placed(foot.at, m.t);
                    // An edge nearest to a point inside is one the body is concave along.
                    let put = (foot.at, foot.part, true);
                    let higher = self.stands((on, moved), m.t, put, &live, radius);
                    if higher.is_none() {
                        (p, d, settled, why) = (on, 0.0, true, 1);
                        break;
                    }
                    higher
                }
                None => self.reach(next, moved, &live, radius),
            };
            let Some(n) = found else {
                why = 6;
                break;
            };
            if n.f.abs() <= eps {
                (p, d, m, settled) = (next, n.f, n, true);
                why = 1;
                break;
            }
            if (n.f > 0.0) != (d > 0.0) {
                // The step crossed the wall: the nearest body point of its end out of the sweep
                // is a wall point; where that lies out of the cell's ball, false position (the
                // Illinois rule) along the step.
                let out = if n.f < 0.0 { n } else { m };
                if let Some(foot) = out.foot
                    && let on = placed(foot.at, out.t)
                    && on.dist(c) <= r
                {
                    (p, d, m, settled, why) = (on, 0.0, out, true, 1);
                    break;
                }
                let (mut a, mut fa, mut b, mut fb) = (p, d, next, n.f);
                why = 3;
                for _ in 0..ROOT_STEPS {
                    // All of what is left out of the cell's ball: so is the wall there.
                    if c.dist(on_segment(c, a, b)) > r {
                        why = 4;
                        break;
                    }
                    let x = a + (b - a) * (fa / (fa - fb));
                    let Some(n) = self.reach(x, x.dist(c), &live, radius) else {
                        break;
                    };
                    let fx = n.f;
                    (p, d, m) = (x, fx, n);
                    if fx.abs() <= eps || a.dist(b) <= eps {
                        // On the wall, or within `tol::LINEAR` of it.
                        settled = true;
                        why = 2;
                        break;
                    }
                    // The end on its side comes to it, and the other's reading counts for half.
                    let (end, other) = if (fx > 0.0) == (fa > 0.0) {
                        ((&mut a, &mut fa), &mut fb)
                    } else {
                        ((&mut b, &mut fb), &mut fa)
                    };
                    (*end.0, *end.1) = (x, fx);
                    *other *= 0.5;
                }
                break;
            }
            (p, d, m) = (next, n.f, n);
        }
        let inside = why != 7 && p.dist(c) <= r;
        let wall = (settled && inside).then(|| {
            let tau = m.t;
            let q = self.pose(tau).inverse().point(p);
            let foot = m.foot?;
            // The body point lies within the slide's tolerance of the faces.
            let edge = self.parts.edge_within(q, d.abs() + tol::LINEAR);
            let part = edge.map_or(foot.part, |x| Part::Edge(x.0));
            let cap = 2.0 * tol::LINEAR / s.max(f64::MIN_POSITIVE);
            let kind = if tau - self.span.0 <= cap {
                Kind::Cap(false)
            } else if self.span.1 - tau <= cap {
                Kind::Cap(true)
            } else if matches!(part, Part::Edge(_)) {
                Kind::Edge
            } else {
                Kind::Face
            };
            Some(WallPoint {
                p,
                off: d,
                tau,

                foot: foot.at,
                part,
                kind,
            })
        });
        Label {
            wall: wall.flatten(),
            #[cfg(test)]
            settled,
            top: deepest,
            #[cfg(test)]
            why,
        }
    }
}

/// The stretches of instants that runs hold.
fn instants(runs: &[Run]) -> Vec<(f64, f64)> {
    Vec::from_iter(runs.iter().map(|run| (run.a, run.b)))
}

/// The `k`th of the eight cells a cell is parted into.
fn child(ijk: [i64; 3], k: i64) -> [i64; 3] {
    [
        2 * ijk[0] + (k & 1),
        2 * ijk[1] + ((k >> 1) & 1),
        2 * ijk[2] + ((k >> 2) & 1),
    ]
}

/// Wall cells that are parted no further, by level and place.
pub(crate) type Leaves = HashMap<(usize, [i64; 3]), usize>;

/// The cells of `at` that touch `f`, of whatever size, those that lie within one of `above` found
/// through it. One may come up more than once.
fn touching(at: &Leaves, above: &HashSet<(usize, [i64; 3])>, f: &Fine) -> Vec<usize> {
    let mut out = Vec::new();
    let mut within = Vec::new();
    for k in (0..27).filter(|&k| k != 13) {
        let n = [
            f.ijk[0] + k / 9 - 1,
            f.ijk[1] + (k / 3) % 3 - 1,
            f.ijk[2] + k % 3 - 1,
        ];
        if above.contains(&(f.level, n)) {
            within.push((f.level, n));
            continue;
        }
        let found = (0..=f.level).find_map(|up| at.get(&(f.level - up, n.map(|x| x >> up))));
        out.extend(found);
    }
    while let Some((level, ijk)) = within.pop() {
        for k in 0..8 {
            let (level, ijk) = (level + 1, child(ijk, k));
            // A smaller cell touches `f` where it is no more than one of its own size off it.
            let deep = level - f.level;
            let near =
                |i: usize| ijk[i] >= (f.ijk[i] << deep) - 1 && ijk[i] <= (f.ijk[i] + 1) << deep;
            if !(0..3).all(near) {
                continue;
            }
            match at.get(&(level, ijk)) {
                Some(&j) => out.push(j),
                None if above.contains(&(level, ijk)) => within.push((level, ijk)),
                None => {}
            }
        }
    }
    out
}

/// The cells of `at` that touch `f` and are no smaller than it: of its own size, one of each two
/// that touch, so that going over every cell each pair comes up once; of a larger, maybe more
/// than once.
pub(crate) fn beside(at: &Leaves, f: &Fine) -> Vec<usize> {
    let mut out = Vec::new();
    for k in (0..27).filter(|&k| k != 13) {
        let n = [
            f.ijk[0] + k / 9 - 1,
            f.ijk[1] + (k / 3) % 3 - 1,
            f.ijk[2] + k % 3 - 1,
        ];
        for up in 0..=f.level {
            let Some(&j) = at.get(&(f.level - up, n.map(|x| x >> up))) else {
                continue;
            };
            if (up > 0 || k > 13) && !out.contains(&j) {
                out.push(j);
            }
            break;
        }
    }
    out
}

mod bend;
pub(crate) use bend::Bend;
mod build;
mod climb;
mod joined;
mod rim;
mod shared;
mod sized;
pub(super) use sized::sweep;
mod slid;
mod thin;
mod turn;

/// Whether a sweep of `body` along a motion whose velocity on it changes is to be carved before it
/// is built by uniting what each face sweeps: whether its depth has no closed form and it is
/// found not to be convex. What the two faces of a concave edge sweep then run into each other,
/// and so does what a face curving inward sweeps with the rest, all along the motion.
pub(super) fn first(body: &Brep) -> bool {
    matches!(Shape::of(body), Some(Shape::Meshed(_))) && turn::concave(body)
}

#[cfg(test)]
pub(super) mod tests;
mod walk;
mod witness;
