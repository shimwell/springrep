//! A face's trimmed domain: its loops as trims (directed curve pieces with their parameter-plane
//! images), point-in-face classification by an exact winding number, and interior points.

use super::LookupMap;
use std::cell::{OnceCell, RefCell};
use std::f64::consts::TAU;
use std::fmt::Debug;
use std::rc::Rc;
use std::sync::{Arc, OnceLock};

use crate::{
    geom::{BSpline, Curve, Surface},
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::bvh::Bvh,
    numeric::solve2,
    tol,
    topo::{
        PCurve,
        pcurve::{lift_onto, lift_onto_or_keep, map_spline, spline_rate, spline_uv},
        project_on,
    },
};

/// How a trim's parameter-plane point follows from its curve parameter.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum UvMap {
    /// `origin + t·dir`, exactly.
    Affine { origin: Vec2, dir: Vec2 },
    /// The curve point projected onto the surface, periodic parameters continued from a hint.
    Projected,
    /// A spline's point at `t`, as [`PCurve::Spline`] holds it.
    Spline(Rc<BSpline>),
}

impl UvMap {
    /// The map a coedge's pcurve gives its trims.
    pub(crate) fn of(pcurve: &PCurve) -> UvMap {
        match pcurve {
            PCurve::Affine { origin, dir } => UvMap::Affine {
                origin: *origin,
                dir: *dir,
            },
            PCurve::Projected { .. } => UvMap::Projected,
            PCurve::Spline { uv } => UvMap::Spline(Rc::new(uv.clone())),
        }
    }

    /// The pcurve a coedge made from a trim at `seed` carries.
    pub(crate) fn pcurve(&self, seed: Vec2) -> PCurve {
        match self {
            UvMap::Affine { origin, dir } => PCurve::Affine {
                origin: *origin,
                dir: *dir,
            },
            UvMap::Projected => PCurve::Projected { seed },
            UvMap::Spline(uv) => PCurve::Spline { uv: (**uv).clone() },
        }
    }

    /// The map with its parameter plane mapped by `f`, an affine map.
    pub(crate) fn mapped(&self, f: &dyn Fn(Vec2) -> Vec2) -> UvMap {
        match self {
            UvMap::Affine { origin, dir } => UvMap::Affine {
                origin: f(*origin),
                dir: f(*origin + *dir) - f(*origin),
            },
            UvMap::Projected => UvMap::Projected,
            UvMap::Spline(uv) => UvMap::Spline(Rc::new(map_spline(uv, f))),
        }
    }
}

/// One directed piece of a face's boundary or of a cut across it.
#[derive(Clone, Debug)]
pub(crate) struct Trim {
    /// The piece of edge it runs along, and whether it runs along that piece's parameter.
    pub piece: usize,
    pub forward: bool,
    /// `None` for a pole, which sits at `pole` while its parameter-plane image runs on.
    pub curve: Option<Rc<Curve>>,
    pub pole: Point3,
    /// The curve parameters where it starts and ends.
    pub t0: f64,
    pub t1: f64,
    pub map: UvMap,
    pub uv0: Vec2,
    pub uv1: Vec2,
    /// The vertices it starts and ends at.
    pub v0: usize,
    pub v1: usize,
}

impl Trim {
    pub(crate) fn point(&self, t: f64) -> Point3 {
        match &self.curve {
            Some(c) => c.eval(t),
            None => self.pole,
        }
    }

    pub(crate) fn param(&self, f: f64) -> f64 {
        self.t0 + (self.t1 - self.t0) * f
    }

    pub(crate) fn uv(&self, s: &Surface, t: f64, hint: Vec2) -> Vec2 {
        match &self.map {
            UvMap::Affine { origin, dir } => *origin + *dir * t,
            UvMap::Spline(uv) => spline_uv(uv, t),
            UvMap::Projected => match &self.curve {
                Some(c) => {
                    // Towards the trim's inside, the side its points near a pole come from.
                    let inward = if (t - self.t0).abs() <= (t - self.t1).abs() {
                        self.t1
                    } else {
                        self.t0
                    };
                    project_on(s, c, t, inward, hint)
                }
                None => s.project_near(self.pole, hint),
            },
        }
    }

    /// The image at `to`, marched from `uv` at `from` in 16 steps of [`continue_image`], halving
    /// a step that turns a periodic parameter by over a quarter period (`u` only with `halve_u`).
    fn march(&self, s: &Surface, (from, uv): (f64, Vec2), to: f64, halve_u: bool) -> Vec2 {
        let (n, mut uv, mut t) = (16, uv, from);
        for k in 1..=n {
            let next = from + (to - from) * k as f64 / n as f64;
            uv = continue_image(self, s, (t, next), uv, halve_u);
            t = next;
        }
        uv
    }

    /// The image at `to` followed exactly from `uv` at `from`, where the angle about the
    /// surface's axis can be: a march not halving for `u` gives `v` and an angle, which
    /// [`lift_onto`] moves by whole periods onto the angle the exact lift gives. `None` where the
    /// lift does not apply (a curve through or beside the axis, a stretch in the counting plane, a
    /// surface with no axis), or where the march's angle is not the lift's but for whole periods:
    /// it landed on another sheet, a pole's leaving angle, which the lift does not speak for.
    pub(crate) fn lifted_image(
        &self,
        s: &Surface,
        (from, uv): (f64, Vec2),
        to: f64,
    ) -> Option<Vec2> {
        let c = self.curve.as_deref()?;
        lift_onto(s, c, (from, uv), to, self.march(s, (from, uv), to, false))
    }

    /// The image at `to`, continued from `uv` at `from`: exactly where [`Trim::lifted_image`]
    /// applies, and otherwise by the march halving for every periodic parameter. A curve through
    /// the axis has no angle there, and the march carries it across, a step through the pole
    /// keeping the image it lands on.
    pub(crate) fn image_from(&self, s: &Surface, (from, uv): (f64, Vec2), to: f64) -> Vec2 {
        self.lifted_image(s, (from, uv), to)
            .unwrap_or_else(|| self.march(s, (from, uv), to, true))
    }

    /// The parameter-plane point at `t` on the trim's own image, the one running from its start
    /// image to its end image. A periodic parameter continues to the image nearest the last, which
    /// is the trim's own only while a step turns it by under half a period; beside a pole a short
    /// stretch of the trim turns it by most of one, so the image nearest the start's is a period
    /// off. The angle about the surface's axis is followed exactly from the start image
    /// ([`Trim::lifted_image`]); where it cannot be, the halving march is taken only if, carried
    /// on to the trim's end, it arrives at the end image, and otherwise there is no answer.
    pub(crate) fn uv_along(&self, s: &Surface, t: f64) -> Option<Vec2> {
        let periodic = s.u_period().is_some() || s.v_period().is_some();
        if !periodic || !matches!(self.map, UvMap::Projected) {
            return Some(self.uv(s, t, self.uv0));
        }
        if let Some(uv) = self.lifted_image(s, (self.t0, self.uv0), t) {
            return Some(uv);
        }
        let at = self.march(s, (self.t0, self.uv0), t, true);
        let end = self.march(s, (t, at), self.t1, true);
        ((end - self.uv1).norm() <= 1e-6 * (1.0 + self.uv1.norm())).then_some(at)
    }

    /// `n + 1` parameter-plane points from start to end, each continued from the last.
    pub(crate) fn polyline(&self, s: &Surface, n: usize) -> Vec<Vec2> {
        // A trim winding round its surface several times (a thread's helix) turns more than a
        // period between `n` points, and continuation reads a turn as none: each gap is stepped
        // through more finely until the walk arrives at the trim's own end.
        // Beside a pole the angle about the axis turns by up to half a period within one step, and
        // by more where the curve passes the pole on its concave side: the image nearest the last
        // point is then a period off. Two such passings in opposite senses cancel, so the walk
        // still arrives at its end with the stretch between them a period off. Where the angle is
        // about an axis, each point is moved onto the exact lift from the one before
        // ([`lift_onto`]), which counts the curve's crossings of a half-plane through the axis and
        // no sample spacing can fool: the unique lift of a path to the circle's covering (Hatcher,
        // *Algebraic Topology*, 2002, §1.1).
        let periodic = s.u_period().is_some() || s.v_period().is_some();
        let lifts = matches!(self.map, UvMap::Projected) && s.u_period().is_some();
        let mut sub = 1;
        loop {
            let mut out = Vec::with_capacity(n + 1);
            out.push(self.uv0);
            let mut hint = self.uv0;
            let mut at = self.t0;
            let steps = n * sub;
            for j in 1..=steps {
                let t = self.param(j as f64 / steps as f64);
                let near = self.uv(s, t, hint);
                let uv = match self.curve.as_deref() {
                    Some(c) if lifts => lift_onto_or_keep(s, c, (at, hint), t, near),
                    _ => near,
                };
                (at, hint) = (t, uv);
                if j % sub == 0 && j < steps {
                    out.push(uv);
                }
            }
            let arrived = (hint - self.uv1).norm() <= 1e-6 * (1.0 + self.uv1.norm());
            if arrived || !periodic || !matches!(self.map, UvMap::Projected) || sub >= 256 {
                out.push(self.uv1);
                return out;
            }
            sub *= 2;
        }
    }

    /// The steps its parameter-plane image is sampled at: [`SAMPLES`], or two to each polynomial
    /// piece of its curve where that is more. A chord across several pieces (a trim round a whole
    /// cycloid, lobe after lobe) can sit near the curve at its middle while the lobes either side
    /// swing past a point, and the winding about the point read from the chord is then wrong.
    pub(crate) fn steps(&self) -> usize {
        let pieces = match (&self.map, &self.curve) {
            (UvMap::Projected | UvMap::Spline(_), Some(c)) => {
                c.breakpoints(self.t0.min(self.t1), self.t0.max(self.t1))
                    .len()
                    + 1
            }
            _ => 1,
        };
        (2 * pieces).max(SAMPLES)
    }

    /// The parameter-plane point halfway along, reached in small steps so a periodic parameter
    /// cannot jump half a period.
    pub(crate) fn mid_uv(&self, s: &Surface) -> Vec2 {
        self.polyline(s, 16)[8]
    }

    pub(crate) fn reversed(&self) -> Trim {
        Trim {
            forward: !self.forward,
            t0: self.t1,
            t1: self.t0,
            uv0: self.uv1,
            uv1: self.uv0,
            v0: self.v1,
            v1: self.v0,
            ..self.clone()
        }
    }

    /// The parameter-plane direction it leaves its start in.
    pub(crate) fn start_tangent(&self, s: &Surface) -> Vec2 {
        let sign = if self.t1 >= self.t0 { 1.0 } else { -1.0 };
        match &self.map {
            UvMap::Affine { dir, .. } => *dir * sign,
            UvMap::Spline(uv) => spline_rate(uv, self.t0) * sign,
            UvMap::Projected => {
                let Some(c) = &self.curve else {
                    return Vec2::ZERO;
                };
                let (_, su, sv) = s.d1(self.uv0.x, self.uv0.y);
                pole_rate(s, (su, sv), c, self.t0, sign)
                    .unwrap_or_else(|| rate_of(su, sv, c.d1(self.t0).1 * sign))
            }
        }
    }

    pub(crate) fn bbox(&self) -> Aabb {
        let mut bb = Aabb::EMPTY;
        let (lo, hi) = (self.t0.min(self.t1), self.t0.max(self.t1));
        match &self.curve {
            Some(c) => bb = c.bbox(lo, hi),
            None => bb.add(self.pole),
        }
        bb
    }

    /// The distance from `p` to the trim's curve.
    /// The parameter-plane rate at `t`, where its point is `uv`.
    pub(crate) fn uv_rate_at(&self, s: &Surface, t: f64, uv: Vec2) -> Vec2 {
        match (&self.map, &self.curve) {
            (UvMap::Affine { dir, .. }, _) => *dir,
            (UvMap::Spline(sp), _) => spline_rate(sp, t),
            (UvMap::Projected, Some(c)) => uv_rate(s, uv, c.d1(t).1),
            (UvMap::Projected, None) => Vec2::ZERO,
        }
    }

    pub(crate) fn distance(&self, p: Point3) -> f64 {
        match &self.curve {
            Some(c) => {
                let (lo, hi) = (self.t0.min(self.t1), self.t0.max(self.t1));
                c.eval(c.project(p, lo, hi)).dist(p)
            }
            None => self.pole.dist(p),
        }
    }
}

/// What a point's place in a face reads of one of its trims: a [`Trim`] of the domains an
/// operation builds, or a [`FrozenTrim`] of one kept with an arena. Each answers by the same
/// expressions, in the same order.
pub(crate) trait Run {
    /// [`Trim::param`].
    fn param(&self, f: f64) -> f64;
    /// [`Trim::uv`].
    fn uv(&self, s: &Surface, t: f64, hint: Vec2) -> Vec2;
    /// [`Trim::distance`].
    fn distance(&self, p: Point3) -> f64;
    /// Its ends in the parameter plane where it is a line there; `None` otherwise.
    fn straight(&self) -> Option<[Vec2; 2]>;
}

impl Run for Trim {
    #[inline]
    fn param(&self, f: f64) -> f64 {
        Trim::param(self, f)
    }
    #[inline(never)]
    fn uv(&self, s: &Surface, t: f64, hint: Vec2) -> Vec2 {
        Trim::uv(self, s, t, hint)
    }
    #[inline]
    fn distance(&self, p: Point3) -> f64 {
        Trim::distance(self, p)
    }
    #[inline]
    fn straight(&self) -> Option<[Vec2; 2]> {
        matches!(self.map, UvMap::Affine { .. }).then_some([self.uv0, self.uv1])
    }
}

/// A [`Trim`] as a [`Frozen`] domain keeps it, for [`Run`] alone: its curve and spline map held
/// so they may cross threads.
#[derive(Clone, Debug)]
pub(crate) struct FrozenTrim {
    curve: Option<Arc<Curve>>,
    pole: Point3,
    t0: f64,
    t1: f64,
    map: FrozenMap,
    uv0: Vec2,
    uv1: Vec2,
}

/// [`UvMap`], its spline held so it may cross threads.
#[derive(Clone, Debug)]
enum FrozenMap {
    Affine { origin: Vec2, dir: Vec2 },
    Projected,
    Spline(Arc<BSpline>),
}

impl FrozenTrim {
    /// `tr`'s curve and map, the same values moved or copied, and its ends.
    fn of(tr: Trim) -> FrozenTrim {
        FrozenTrim {
            curve: tr.curve.map(|c| Arc::new(Rc::unwrap_or_clone(c))),
            pole: tr.pole,
            t0: tr.t0,
            t1: tr.t1,
            map: match tr.map {
                UvMap::Affine { origin, dir } => FrozenMap::Affine { origin, dir },
                UvMap::Projected => FrozenMap::Projected,
                UvMap::Spline(uv) => FrozenMap::Spline(Arc::new(Rc::unwrap_or_clone(uv))),
            },
            uv0: tr.uv0,
            uv1: tr.uv1,
        }
    }
}

// The bodies of `Trim::param`, `Trim::uv` and `Trim::distance`, the map's and curve's holds aside.
impl Run for FrozenTrim {
    fn param(&self, f: f64) -> f64 {
        self.t0 + (self.t1 - self.t0) * f
    }
    fn uv(&self, s: &Surface, t: f64, hint: Vec2) -> Vec2 {
        match &self.map {
            FrozenMap::Affine { origin, dir } => *origin + *dir * t,
            FrozenMap::Spline(uv) => spline_uv(uv, t),
            FrozenMap::Projected => match &self.curve {
                Some(c) => {
                    // Towards the trim's inside, the side its points near a pole come from.
                    let inward = if (t - self.t0).abs() <= (t - self.t1).abs() {
                        self.t1
                    } else {
                        self.t0
                    };
                    project_on(s, c, t, inward, hint)
                }
                None => s.project_near(self.pole, hint),
            },
        }
    }
    fn distance(&self, p: Point3) -> f64 {
        match &self.curve {
            Some(c) => {
                let (lo, hi) = (self.t0.min(self.t1), self.t0.max(self.t1));
                c.eval(c.project(p, lo, hi)).dist(p)
            }
            None => self.pole.dist(p),
        }
    }
    fn straight(&self) -> Option<[Vec2; 2]> {
        matches!(self.map, FrozenMap::Affine { .. }).then_some([self.uv0, self.uv1])
    }
}

/// The parameter-plane rate of a surface curve moving at `dp` through `uv`.
pub(crate) fn uv_rate(s: &Surface, uv: Vec2, dp: Vec3) -> Vec2 {
    let (_, su, sv) = s.d1(uv.x, uv.y);
    rate_of(su, sv, dp)
}

/// [`uv_rate`] where the surface's derivatives there are `su` and `sv`.
fn rate_of(su: Vec3, sv: Vec3, dp: Vec3) -> Vec2 {
    solve2(
        su.dot(su),
        su.dot(sv),
        su.dot(sv),
        sv.dot(sv),
        su.dot(dp),
        sv.dot(dp),
    )
    .map(|(a, b)| Vec2::new(a, b))
    .unwrap_or(Vec2::ZERO)
}

/// The parameter-plane rate of `curve` leaving a pole of `s` at `t`, along its parameter or
/// against it as `sign` says, where `u` is the angle about the surface's axis and its rate is not
/// the first-order map's to solve: `u` is the angle of the curve's step `h·t + k·t²/2` across the
/// axis, `h` and `k` those parts of its first and second derivatives, which turns at
/// `z·(h × k) / 2|h|²`. `None` away from such a pole (`su` and `sv` are the surface's derivatives
/// there), or for a curve leaving along the axis.
fn pole_rate(
    s: &Surface,
    (su, sv): (Vec3, Vec3),
    curve: &Curve,
    t: f64,
    sign: f64,
) -> Option<Vec2> {
    let z = match s {
        Surface::Sphere(x) => x.frame.z,
        Surface::Cone(x) => x.frame.z,
        Surface::Torus(x) => x.frame.z,
        Surface::Revolution(x) => x.axis.unit()?,
        _ => return None,
    };
    if su.norm() > tol::LINEAR || sv.norm() <= tol::LINEAR {
        return None;
    }
    let (_, dp, ddp) = curve.d2(t);
    let dp = dp * sign;
    let across = |w: Vec3| w - z * w.dot(z);
    let (h, k) = (across(dp), across(ddp));
    let hh = h.dot(h);
    if hh <= 1e-12 * dp.dot(dp) {
        return None;
    }
    Some(Vec2::new(
        z.dot(h.cross(k)) / (2.0 * hh),
        sv.dot(dp) / sv.dot(sv),
    ))
}

/// The distance from `p` to the segment from `a` to `b`.
pub(in crate::boolean) fn segment_distance(p: Vec2, a: Vec2, b: Vec2) -> f64 {
    segment_distance_squared(p, a, b).sqrt()
}

fn segment_distance_squared(p: Vec2, a: Vec2, b: Vec2) -> f64 {
    let d = b - a;
    let l2 = d.dot(d);
    let q = if l2 <= 0.0 {
        p - a
    } else {
        let t = ((p - a).dot(d) / l2).clamp(0.0, 1.0);
        p - (a + d * t)
    };
    q.dot(q)
}

/// Segments hashed into the square cells their boxes touch, for the distance from a point to the
/// nearest of them: a plate with hundreds of holes has tens of thousands, and a point is near few.
struct SegmentGrid<'a> {
    segs: &'a [(Vec2, Vec2)],
    lo: Vec2,
    cell: f64,
    nx: usize,
    ny: usize,
    /// Cell `c` holds the segments `held[starts[c]..starts[c + 1]]`, cells row by row; empty with
    /// no cells.
    starts: Vec<usize>,
    held: Vec<u32>,
    /// With no cells, the box of the ends of each run of [`SegmentGrid::RUN`] segments in turn.
    runs: Vec<(Vec2, Vec2)>,
}

impl SegmentGrid<'_> {
    const MAX_SIDE: usize = 512;

    /// The most segments that are searched one by one, with no cells: a ring search costs more.
    const FEW: usize = 128;

    /// The segments, in their order, that one bound with no cells stands for: a face's boundary
    /// sampled along a trim runs on in one place.
    const RUN: usize = 16;

    fn new(segs: &[(Vec2, Vec2)]) -> SegmentGrid<'_> {
        if segs.len() <= Self::FEW {
            let runs = segs
                .chunks(Self::RUN)
                .map(|run| {
                    run.iter().flat_map(|&(a, b)| [a, b]).fold(
                        (
                            Vec2::new(f64::INFINITY, f64::INFINITY),
                            Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
                        ),
                        |(lo, hi), p| {
                            (
                                Vec2::new(lo.x.min(p.x), lo.y.min(p.y)),
                                Vec2::new(hi.x.max(p.x), hi.y.max(p.y)),
                            )
                        },
                    )
                })
                .collect();
            return SegmentGrid {
                segs,
                lo: Vec2::ZERO,
                cell: 1.0,
                nx: 0,
                ny: 0,
                starts: Vec::new(),
                held: Vec::new(),
                runs,
            };
        }
        let ends = || segs.iter().flat_map(|&(a, b)| [a, b]);
        let lo = ends().fold(Vec2::new(f64::INFINITY, f64::INFINITY), |m, p| {
            Vec2::new(m.x.min(p.x), m.y.min(p.y))
        });
        let hi = ends().fold(lo, |m, p| Vec2::new(m.x.max(p.x), m.y.max(p.y)));
        let (w, h) = ((hi.x - lo.x).max(0.0), (hi.y - lo.y).max(0.0));
        // About one segment a cell over the box, and no more cells than a side allows.
        let even = (w * h / segs.len().max(1) as f64).sqrt();
        let cell = even.max(w.max(h) / Self::MAX_SIDE as f64);
        let cell = if cell > 0.0 && cell.is_finite() {
            cell
        } else {
            1.0
        };
        let side = |len: f64| ((len / cell) as usize + 1).min(Self::MAX_SIDE);
        let (nx, ny) = (side(w), side(h));
        let mut grid = SegmentGrid {
            segs,
            lo,
            cell,
            nx,
            ny,
            starts: vec![0; nx * ny + 1],
            held: Vec::new(),
            runs: Vec::new(),
        };
        // The cells each segment's box covers are counted, then filled in, into one list for all.
        let span = |g: &SegmentGrid, (a, b): (Vec2, Vec2)| {
            let (x0, y0) = g.cell_of(Vec2::new(a.x.min(b.x), a.y.min(b.y)));
            let (x1, y1) = g.cell_of(Vec2::new(a.x.max(b.x), a.y.max(b.y)));
            (x0, y0, x1, y1)
        };
        for &seg in segs {
            let (x0, y0, x1, y1) = span(&grid, seg);
            for y in y0..=y1 {
                for x in x0..=x1 {
                    grid.starts[y * nx + x + 1] += 1;
                }
            }
        }
        for c in 0..nx * ny {
            grid.starts[c + 1] += grid.starts[c];
        }
        let mut fill: Vec<usize> = grid.starts[..nx * ny].to_vec();
        let mut held = vec![0; grid.starts[nx * ny]];
        for (i, &seg) in segs.iter().enumerate() {
            let (x0, y0, x1, y1) = span(&grid, seg);
            for y in y0..=y1 {
                for x in x0..=x1 {
                    let at = &mut fill[y * nx + x];
                    held[*at] = i as u32;
                    *at += 1;
                }
            }
        }
        grid.held = held;
        grid
    }

    fn cell_of(&self, p: Vec2) -> (usize, usize) {
        let at = |v: f64, n: usize| (v / self.cell).clamp(0.0, (n - 1) as f64) as usize;
        (at(p.x - self.lo.x, self.nx), at(p.y - self.lo.y, self.ny))
    }

    /// The least [`segment_distance_squared`] from `p` over all the segments, run by run of
    /// [`SegmentGrid::RUN`] in the order of their boxes' bounds, nearest first. A run whose bound
    /// exceeds the least square found so far is passed over with every run after it: none of its
    /// squares can be the least, and the least of a set of squares is the same whichever are
    /// visited first, as `min` passes over a NaN in any order.
    ///
    /// The bound is that of the box of the run's ends, less a margin for rounding. A segment's
    /// square is `|q|²`, `q = p − (a + d·t)` with `d = b − a` and `t` clamped to `[0, 1]`. The foot
    /// `a + d·t` falls within the segment's own box but for at most `4ε(|a| + |b|) ≤ 8εM` along
    /// each axis, `M` the greatest magnitude of the box's ends and `p` along it, and `p`'s gap to
    /// the box along the axis is found to within `2εM`; so `|q|` along the axis is at least the gap
    /// found less `45εM` (`1e-14·M`) wherever that is positive, and rounding in squaring and
    /// summing, which moves `|q|²` and the bound by a few `ε` each, is covered by taking the bound
    /// `1e-14` short and `1e-300` lower besides, for squares near underflow (Higham, *Accuracy and
    /// Stability of Numerical Algorithms*, 2nd ed., 2002, §2.2–2.3). A bound that is not a number
    /// is taken as no bound.
    fn least_square(&self, p: Vec2) -> f64 {
        let mut order = [(0.0, 0); Self::FEW.div_ceil(Self::RUN)];
        let ranked = &mut order[..self.runs.len()];
        for (k, (lo, hi)) in self.runs.iter().enumerate() {
            let gap = |lo: f64, hi: f64, x: f64| {
                let margin = 1e-14 * lo.abs().max(hi.abs()).max(x.abs());
                ((lo - x).max(x - hi).max(0.0) - margin).max(0.0)
            };
            let (gx, gy) = (gap(lo.x, hi.x, p.x), gap(lo.y, hi.y, p.y));
            let bound = (gx * gx + gy * gy) * (1.0 - 1e-14) - 1e-300;
            ranked[k] = (if bound.is_nan() { 0.0 } else { bound }, k);
        }
        ranked.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = f64::INFINITY;
        for &(bound, k) in ranked.iter() {
            if bound > best {
                break;
            }
            let end = ((k + 1) * Self::RUN).min(self.segs.len());
            for &(a, b) in &self.segs[k * Self::RUN..end] {
                best = best.min(segment_distance_squared(p, a, b));
            }
        }
        best
    }

    /// The segments of the cell at `(x, y)`.
    fn in_cell(&self, x: usize, y: usize) -> &[u32] {
        let c = y * self.nx + x;
        &self.held[self.starts[c]..self.starts[c + 1]]
    }

    /// The distance from `p` to the nearest segment, infinite when there is none.
    fn nearest(&self, p: Vec2) -> f64 {
        if self.starts.is_empty() {
            // The least of the same distances the cells would give: the root of the least square,
            // the root being correctly rounded and never decreasing.
            return self.least_square(p).sqrt();
        }
        let (cx, cy) = self.cell_of(p);
        let mut best = f64::INFINITY;
        let visit = |x: usize, y: usize, best: &mut f64| {
            for &i in self.in_cell(x, y) {
                let (a, b) = self.segs[i as usize];
                *best = best.min(segment_distance(p, a, b));
            }
        };
        visit(cx, cy, &mut best);
        for r in 1..self.nx.max(self.ny) {
            // A cell in ring `r` or beyond lies at least `r − 1` cells from `p`, wherever `p` is
            // in its own cell.
            if best <= (r - 1) as f64 * self.cell {
                break;
            }
            // Ring `r` is the cells `r` from `p`'s own along `x` or `y`, whichever is more: the
            // rows `r` below and above, as far as the ring reaches along them, and the columns `r`
            // left and right between those rows. The least distance is the same whatever order
            // the cells are visited in, as `min` passes over a NaN distance in any order.
            let (x0, x1) = (cx.saturating_sub(r), (cx + r).min(self.nx - 1));
            let rows = [cy.checked_sub(r), Some(cy + r).filter(|&y| y < self.ny)];
            for y in rows.into_iter().flatten() {
                for x in x0..=x1 {
                    visit(x, y, &mut best);
                }
            }
            let (y0, y1) = ((cy + 1).saturating_sub(r), (cy + r - 1).min(self.ny - 1));
            let cols = [cx.checked_sub(r), Some(cx + r).filter(|&x| x < self.nx)];
            for x in cols.into_iter().flatten() {
                for y in y0..=y1 {
                    visit(x, y, &mut best);
                }
            }
        }
        best
    }
}

fn angle(a: Vec2, b: Vec2) -> f64 {
    a.cross(b).atan2(a.dot(b))
}

/// The chords a trim's winding is read from: one for a trim that is a line in the parameter
/// plane, the steps of its polyline otherwise. `ends` holds the line's two points.
fn chords<'a>(tr: &impl Run, samples: &'a [Vec2], ends: &'a mut [Vec2; 2]) -> &'a [Vec2] {
    match tr.straight() {
        Some(two) => {
            *ends = two;
            ends
        }
        None => samples,
    }
}

/// Where the trim itself passes at the middle of each of its [`chords`]: how far each chord
/// stands off its arc, which does not turn on the point a winding is asked about.
fn chord_mids<R: Run>(s: &Surface, tr: &R, samples: &[Vec2]) -> Vec<Vec2> {
    let mut ends = [Vec2::ZERO; 2];
    let pts = chords(tr, samples, &mut ends);
    let n = pts.len() - 1;
    (0..n)
        .map(|i| {
            let ta = tr.param(i as f64 / n as f64);
            let tb = tr.param((i + 1) as f64 / n as f64);
            tr.uv(s, 0.5 * (ta + tb), (pts[i] + pts[i + 1]) * 0.5)
        })
        .collect()
}

/// The angle the trim sweeps as seen from `q`, exactly: each chord stands in for its arc only once
/// the arc lies well clear of `q`. `samples` is the trim's [`Trim::steps`]-step polyline, and
/// `mids` its [`chord_mids`].
fn trim_angle<R: Run>(s: &Surface, tr: &R, samples: &[Vec2], mids: &[Vec2], q: Vec2) -> f64 {
    let mut clear = f64::INFINITY;
    trim_angle_clear(s, tr, samples, mids, q, &mut clear)
}

/// [`trim_angle`], and `clear` brought down to how far `q` stands clear of the trim: of each chord
/// taken for its arc, the chord's distance less four times what the arc stands off it at its
/// middle, the margin a chord is taken at. Within half that of `q` no arc passes.
fn trim_angle_clear<R: Run>(
    s: &Surface,
    tr: &R,
    samples: &[Vec2],
    mids: &[Vec2],
    q: Vec2,
    clear: &mut f64,
) -> f64 {
    /// The chord from `a` to `b`, whose arc passes through `m` at its middle.
    #[allow(clippy::too_many_arguments)]
    fn rec<R: Run>(
        s: &Surface,
        tr: &R,
        q: Vec2,
        (ta, a): (f64, Vec2),
        (tb, b): (f64, Vec2),
        m: Vec2,
        depth: u32,
        clear: &mut f64,
    ) -> f64 {
        let tm = 0.5 * (ta + tb);
        let mid = (a + b) * 0.5;
        let dev = m.dist(mid);
        let d = segment_distance(q, a, b);
        if depth >= 48 || dev * 4.0 < d || dev <= 1e-15 * (1.0 + mid.norm()) {
            *clear = clear.min(d - 4.0 * dev);
            return angle(a - q, b - q);
        }
        let mut half = |(t0, p0): (f64, Vec2), (t1, p1): (f64, Vec2)| {
            let through = tr.uv(s, 0.5 * (t0 + t1), (p0 + p1) * 0.5);
            rec(s, tr, q, (t0, p0), (t1, p1), through, depth + 1, clear)
        };
        half((ta, a), (tm, m)) + half((tm, m), (tb, b))
    }
    let mut ends = [Vec2::ZERO; 2];
    let pts = chords(tr, samples, &mut ends);
    let n = pts.len() - 1;
    let mut sum = 0.0;
    for i in 0..n {
        let ta = tr.param(i as f64 / n as f64);
        let tb = tr.param((i + 1) as f64 / n as f64);
        sum += rec(s, tr, q, (ta, pts[i]), (tb, pts[i + 1]), mids[i], 0, clear);
    }
    sum
}

/// A domain's trims in a tree by their order along the loops, each node with a box of all that its
/// trims' chords stand in for, so that a winding is read from the few trims near a point: a run of
/// chords in a box the point is out of turns about it as the straight line between the run's ends
/// does (Jacobson, Kavan & Sorkine-Hornung, *Robust Inside-Outside Segmentation using Generalized
/// Winding Numbers*, 2013, §4).
#[derive(Debug)]
pub(crate) struct Chains {
    /// The root last; none where the domain has no trims.
    nodes: Vec<Chain>,
}

#[derive(Debug)]
struct Chain {
    /// The box of the chords, grown each way by four times the most an arc stands off its chord
    /// at its middle: out of it, [`trim_angle_clear`] takes every chord for its arc.
    lo: Vec2,
    hi: Vec2,
    ends: [Vec2; 2],
    /// How far in all the trims' ends lie from the next one's start.
    jumps: f64,
    part: Below,
}

#[derive(Clone, Copy, Debug)]
enum Below {
    /// Loop and place in it.
    Trim(usize, usize),
    /// Two nodes.
    Two(usize, usize),
}

impl Chain {
    /// How far `q` lies out of the box.
    fn off(&self, q: Vec2) -> f64 {
        let out = (self.lo - q).max(q - self.hi).max(Vec2::ZERO);
        out.x.hypot(out.y)
    }
}

/// What part of a face's boundary a point lies on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum OnBoundary {
    /// An edge, running in this unit direction with the face's loops.
    Edge(Vec3),
    /// A seam: the face lies on both sides.
    Seam,
    /// Where pieces of the boundary meet at an angle, or a pole.
    Corner,
}

/// Where a point lies relative to a face.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Where {
    Outside,
    Boundary,
    Inside(Vec2),
}

/// How far `surface` carries a unit step of each parameter at the middle of the window from `lo`
/// to `hi`.
fn scale_over(surface: &Surface, lo: Vec2, hi: Vec2) -> Vec2 {
    let mid = (lo + hi) * 0.5;
    let (_, su, sv) = surface.d1(mid.x, mid.y);
    Vec2::new(su.norm().max(1e-12), sv.norm().max(1e-12))
}

/// A face's trimmed domain on its surface: a [`Domain`], which the operations build, or a
/// [`Frozen`] one, which an arena keeps for its rays and may cross threads.
#[derive(Clone, Debug)]
pub(crate) struct DomainOf<T, C: Cells> {
    pub surface: Surface,
    pub reversed: bool,
    pub loops: Vec<Vec<T>>,
    pub lo: Vec2,
    pub hi: Vec2,
    boxes: Vec<Vec<Aabb>>,
    /// Each trim's [`Trim::steps`]-step polyline.
    samples: Vec<Vec<Vec<Vec2>>>,
    /// Each trim's [`chord_mids`], worked out at the first winding asked for.
    mids: C::Cell<Vec<Vec<Vec<Vec2>>>>,
    /// Each loop's sample box grown by its own size each way, worked out at the first
    /// [`Domain::inside_without`] asked for: a function of the samples alone.
    reach: C::Cell<Vec<(Vec2, Vec2)>>,
    /// A tree over those boxes for a domain of many loops, where all are finite.
    reach_tree: C::Cell<Option<Bvh>>,
    /// Each trim's local tolerance where an imported edge carries one above [`tol::LINEAR`]: a
    /// point within it of the trim's curve is on the boundary, though off the surface by as much.
    tols: Option<Vec<Vec<f64>>>,
}

/// The domains the operations build, which stay on their thread.
pub(crate) type Domain = DomainOf<Trim, Local>;

/// A face's domain as an arena keeps it for its rays (see [`crate::rays`]), which share it across
/// threads: a [`Domain`] whose trims hold their curves, and whose cells are filled, so that it
/// may. It is made from the domain by [`Domain::frozen`], which moves every value over as it is,
/// and the methods both share read them by the same code, so it answers as that domain would, to
/// the bit.
pub(crate) type Frozen = DomainOf<FrozenTrim, Shared>;

/// A cell filled once, as [`OnceCell`] and [`OnceLock`] are.
pub(crate) trait Once<T> {
    fn get_or_init(&self, f: impl FnOnce() -> T) -> &T;
}

impl<T> Once<T> for OnceCell<T> {
    #[inline]
    fn get_or_init(&self, f: impl FnOnce() -> T) -> &T {
        OnceCell::get_or_init(self, f)
    }
}

impl<T> Once<T> for OnceLock<T> {
    #[inline]
    fn get_or_init(&self, f: impl FnOnce() -> T) -> &T {
        OnceLock::get_or_init(self, f)
    }
}

/// The cells a domain fills as it is asked.
pub(crate) trait Cells {
    type Cell<T: Clone + Debug>: Once<T> + Clone + Debug + Default;
}

/// The cells of a domain that stays on its thread.
#[derive(Clone, Debug)]
pub(crate) struct Local;

impl Cells for Local {
    type Cell<T: Clone + Debug> = OnceCell<T>;
}

/// The cells of a domain that may cross threads.
#[derive(Clone, Debug)]
pub(crate) struct Shared;

impl Cells for Shared {
    type Cell<T: Clone + Debug> = OnceLock<T>;
}

/// The polylines and boxes of the trims of the domains one operation builds, each worked out once.
/// Pieces of faces share their trims, and the operation builds a domain of the same loops at more
/// than one step. A polyline is a function of the trim's curve, ends, map and surface alone, and a
/// box of its curve and range, so what is kept is what [`Domain::new`] would work out again.
#[derive(Default)]
pub(crate) struct Sampler {
    /// Each distinct surface, by [`surface_key`].
    surfaces: RefCell<LookupMap<[u64; 4], Vec<Rc<Surface>>>>,
    polylines: RefCell<LookupMap<TrimKey, Vec<Kept>>>,
    /// Boxes of spline curves' ranges, each with its curve, held as a polyline's is.
    boxes: RefCell<LookupMap<RangeKey, Vec<KeptBox>>>,
}

/// A trim's curve, by address, its range and its ends in the parameter plane.
type TrimKey = (usize, [u64; 2], [u64; 4]);

/// A curve, by address, and the least and greatest parameter of a range of it.
type RangeKey = (usize, u64, u64);

/// A box kept, with its curve.
type KeptBox = (Rc<Curve>, Aabb);

/// A polyline kept, with what besides its key it was worked out from. The curve is held so its
/// address, part of the key, is not given to another curve while the sampler lives.
struct Kept {
    surface: Rc<Surface>,
    curve: Option<Rc<Curve>>,
    pole: Point3,
    map: UvMap,
    polyline: Vec<Vec2>,
}

/// A surface's kind and the point it puts at fixed fractions of its parameter ranges (each
/// closed form's at fixed parameters): equal surfaces have the same key, and different ones almost
/// never do, so a lookup by it compares a surface with itself alone.
fn surface_key(s: &Surface) -> [u64; 4] {
    let at = |(a, b): (f64, f64), f: f64| {
        if a.is_finite() && b.is_finite() {
            a + (b - a) * f
        } else {
            f
        }
    };
    let (kind, u, v) = match s {
        Surface::Plane(_) => (0, 0.375, 0.625),
        Surface::Cylinder(_) => (1, 0.375, 0.625),
        Surface::Cone(_) => (2, 0.375, 0.625),
        Surface::Sphere(_) => (3, 0.375, 0.625),
        Surface::Torus(_) => (4, 0.375, 0.625),
        Surface::Extrusion(e) => (5, at(e.curve.domain(), 0.375), 0.625),
        Surface::Revolution(r) => (6, 0.375, at(r.curve.domain(), 0.625)),
        Surface::Ruled(_) => (7, 0.375, 0.625),
        Surface::Nurbs(n) => {
            let (du, dv) = n.domain();
            (8, at(du, 0.375), at(dv, 0.625))
        }
    };
    let p = s.eval(u, v);
    [kind, p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

fn curve_address(c: &Option<Rc<Curve>>) -> usize {
    c.as_ref().map_or(0, |c| Rc::as_ptr(c) as usize)
}

fn same_curve(a: &Option<Rc<Curve>>, b: &Option<Rc<Curve>>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => Rc::ptr_eq(a, b),
        (None, None) => true,
        _ => false,
    }
}

impl Sampler {
    /// The sampler's copy of `s`, the same one for every surface equal to it.
    fn surface(&self, s: &Surface) -> Rc<Surface> {
        let key = surface_key(s);
        let mut map = self.surfaces.borrow_mut();
        let bucket = map.entry(key).or_default();
        if let Some(found) = bucket.iter().find(|k| ***k == *s) {
            return found.clone();
        }
        let made = Rc::new(s.clone());
        bucket.push(made.clone());
        made
    }

    /// [`Trim::polyline`] at [`Trim::steps`], on `s`, a surface of [`Sampler::surface`].
    fn polyline(&self, s: &Rc<Surface>, tr: &Trim) -> Vec<Vec2> {
        // A straight trim's points cost less than looking them up.
        if matches!(tr.map, UvMap::Affine { .. }) {
            return tr.polyline(s, tr.steps());
        }
        let key = (
            curve_address(&tr.curve),
            [tr.t0.to_bits(), tr.t1.to_bits()],
            [
                tr.uv0.x.to_bits(),
                tr.uv0.y.to_bits(),
                tr.uv1.x.to_bits(),
                tr.uv1.y.to_bits(),
            ],
        );
        let same = |k: &Kept| {
            Rc::ptr_eq(&k.surface, s)
                && same_curve(&k.curve, &tr.curve)
                && k.pole == tr.pole
                && k.map == tr.map
        };
        if let Some(k) = self
            .polylines
            .borrow()
            .get(&key)
            .and_then(|b| b.iter().find(|k| same(k)))
        {
            return k.polyline.clone();
        }
        let polyline = tr.polyline(s, tr.steps());
        self.polylines
            .borrow_mut()
            .entry(key)
            .or_default()
            .push(Kept {
                surface: s.clone(),
                curve: tr.curve.clone(),
                pole: tr.pole,
                map: tr.map.clone(),
                polyline: polyline.clone(),
            });
        polyline
    }

    /// [`Trim::bbox`].
    fn bbox(&self, tr: &Trim) -> Aabb {
        // So does a conic's box.
        let Some(c) = tr.curve.as_ref().filter(|c| {
            matches!(
                ***c,
                Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_)
            )
        }) else {
            return tr.bbox();
        };
        let (lo, hi) = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
        let key = (Rc::as_ptr(c) as usize, lo.to_bits(), hi.to_bits());
        if let Some(k) = self
            .boxes
            .borrow()
            .get(&key)
            .and_then(|b| b.iter().find(|k| Rc::ptr_eq(&k.0, c)))
        {
            return k.1;
        }
        let bb = tr.bbox();
        self.boxes
            .borrow_mut()
            .entry(key)
            .or_default()
            .push((c.clone(), bb));
        bb
    }
}

/// The fewest steps a domain samples each trim's parameter-plane image at.
pub(crate) const SAMPLES: usize = 8;

/// What [`DomainOf::locate`] and the winding read, the same for a domain of either kind.
impl<T: Run, C: Cells> DomainOf<T, C> {
    /// `uv` moved by whole periods to lie in the domain's parameter window, or nearest its middle.
    pub(crate) fn shift_into(&self, uv: Vec2) -> Vec2 {
        let fit = |x: f64, lo: f64, hi: f64, period: Option<f64>| -> f64 {
            let Some(p) = period else { return x };
            let mid = 0.5 * (lo + hi);
            let base = x + ((mid - x) / p).round() * p;
            let eps = 1e-9 * p;
            for k in [0.0, -1.0, 1.0] {
                let c = base + k * p;
                if c >= lo - eps && c <= hi + eps {
                    return c;
                }
            }
            base
        };
        Vec2::new(
            fit(uv.x, self.lo.x, self.hi.x, self.surface.u_period()),
            fit(uv.y, self.lo.y, self.hi.y, self.surface.v_period()),
        )
    }

    /// The widest tolerance of any trim.
    pub(crate) fn widest(&self) -> f64 {
        self.tols
            .iter()
            .flatten()
            .flatten()
            .fold(tol::LINEAR, |a, &b| a.max(b))
    }

    fn trim_tol(&self, l: usize, k: usize) -> f64 {
        self.tols.as_ref().map_or(tol::LINEAR, |t| t[l][k])
    }

    pub(crate) fn samples(&self) -> &[Vec<Vec<Vec2>>] {
        &self.samples
    }

    pub(crate) fn trims(&self) -> impl Iterator<Item = &T> {
        self.loops.iter().flatten()
    }

    pub(crate) fn boxes(&self) -> &[Vec<Aabb>] {
        &self.boxes
    }

    /// Each loop's trims' chord middles.
    fn mids(&self) -> &Vec<Vec<Vec<Vec2>>> {
        self.mids.get_or_init(|| {
            self.loops
                .iter()
                .zip(&self.samples)
                .map(|(l, samples)| {
                    l.iter()
                        .zip(samples)
                        .map(|(tr, pl)| chord_mids(&self.surface, tr, pl))
                        .collect()
                })
                .collect()
        })
    }

    /// The winding number of the loops about `uv`.
    pub(crate) fn winding(&self, uv: Vec2) -> i64 {
        self.winding_clear(uv).0
    }

    /// [`Domain::winding`], and a radius about `uv`, in the parameters, within which no trim
    /// passes: every point of that disc has the same winding. Nothing where `uv` lies on a trim.
    pub(crate) fn winding_clear(&self, uv: Vec2) -> (i64, f64) {
        let mut clear = f64::INFINITY;
        let total: f64 = self
            .trims()
            .zip(self.samples.iter().flatten())
            .zip(self.mids().iter().flatten())
            .map(|((tr, pl), mids)| trim_angle_clear(&self.surface, tr, pl, mids, uv, &mut clear))
            .sum();
        ((total / TAU).round() as i64, (0.5 * clear).max(0.0))
    }

    /// The trims in a tree, for [`DomainOf::winding_by`].
    pub(crate) fn chains(&self) -> Chains {
        fn over(nodes: &mut Vec<Chain>, leaves: &mut [Option<Chain>]) -> usize {
            let chain = if let [leaf] = leaves {
                leaf.take().expect("each leaf is placed once")
            } else {
                let (left, right) = leaves.split_at_mut(leaves.len() / 2);
                let (i, j) = (over(nodes, left), over(nodes, right));
                let (a, b) = (&nodes[i], &nodes[j]);
                Chain {
                    lo: a.lo.min(b.lo),
                    hi: a.hi.max(b.hi),
                    ends: [a.ends[0], b.ends[1]],
                    jumps: a.jumps + b.jumps + a.ends[1].dist(b.ends[0]),
                    part: Below::Two(i, j),
                }
            };
            nodes.push(chain);
            nodes.len() - 1
        }
        let mut leaves = Vec::new();
        for (l, run) in self.loops.iter().enumerate() {
            for (k, tr) in run.iter().enumerate() {
                let mut ends = [Vec2::ZERO; 2];
                let pts = chords(tr, &self.samples[l][k], &mut ends);
                let off = (pts.windows(2).zip(&self.mids()[l][k]))
                    .map(|(w, m)| m.dist((w[0] + w[1]) * 0.5))
                    .fold(0.0, f64::max);
                let (mut lo, mut hi) = (pts[0], pts[0]);
                pts.iter().for_each(|&q| (lo, hi) = (lo.min(q), hi.max(q)));
                let grown = Vec2::new(4.0 * off, 4.0 * off);
                leaves.push(Some(Chain {
                    lo: lo - grown,
                    hi: hi + grown,
                    ends: [pts[0], pts[pts.len() - 1]],
                    jumps: 0.0,
                    part: Below::Trim(l, k),
                }));
            }
        }
        let mut nodes = Vec::new();
        if !leaves.is_empty() {
            over(&mut nodes, &mut leaves);
        }
        Chains { nodes }
    }

    /// [`DomainOf::winding_clear`]'s winding, by the domain's own `chains`, and a radius no trim
    /// passes within, which may be less than the one it gives: half the way to the nearest trim, as there.
    /// A smaller one is as true, and only has more places asked about anew.
    ///
    /// A node whose box `uv` is out of counts as the line between its ends. Its chords and the
    /// jumps between its trims all lie in the box, so they turn about `uv` just as that line does,
    /// and the jumps, which the whole sum leaves out, by no more than their length over the
    /// box's distance. Where that could bring the sum to another whole number of turns, every trim
    /// is asked.
    pub(crate) fn winding_by(&self, chains: &Chains, uv: Vec2) -> (i64, f64) {
        let (mut total, mut loose, mut clear) = (0.0, 0.0, f64::INFINITY);
        let mut stack: Vec<usize> = chains.nodes.len().checked_sub(1).into_iter().collect();
        while let Some(i) = stack.pop() {
            let chain = &chains.nodes[i];
            let off = chain.off(uv);
            if off > 0.0 {
                total += angle(chain.ends[0] - uv, chain.ends[1] - uv);
                loose += chain.jumps / off;
                clear = clear.min(off);
                continue;
            }
            match chain.part {
                Below::Two(a, b) => stack.extend([b, a]),
                Below::Trim(l, k) => {
                    let (tr, pl) = (&self.loops[l][k], &self.samples[l][k]);
                    let mids = &self.mids()[l][k];
                    total += trim_angle_clear(&self.surface, tr, pl, mids, uv, &mut clear);
                }
            }
        }
        let turns = (total / TAU).round();
        if (total - turns * TAU).abs() + loose < 0.5 * TAU {
            (turns as i64, (0.5 * clear).max(0.0))
        } else {
            self.winding_clear(uv)
        }
    }

    /// [`Domain::locate`]'s answer for `p`, a point of the surface, as whether it lies in the
    /// face or on its boundary; with the parameters `p` projects to and a radius about them
    /// within which every point of the surface has the same answer and lies off the boundary:
    /// nothing where `p` is on the boundary or off the surface, or has more than one image.
    pub(crate) fn within_clear(&self, p: Point3) -> (bool, Vec2, f64) {
        let uv = self.surface.project(p);
        let images = self.images(uv);
        let plain = !matches!(self.surface, Surface::Revolution(_)) && images.len() == 1;
        if !plain || self.surface.eval(uv.x, uv.y).dist(p) > tol::LINEAR || self.on_boundary(p) {
            return (self.locate(p) != Where::Outside, uv, 0.0);
        }
        let (winding, clear) = self.winding_clear(images[0]);
        // Less the band about the boundary a point counts as on it within, in the parameters.
        let (_, su, sv) = self.surface.d1(uv.x, uv.y);
        let speed = su.norm().min(sv.norm());
        let radius = if speed > 0.0 && images[0] == uv {
            (clear - 2.0 * self.widest() / speed).max(0.0)
        } else {
            0.0
        };
        (winding != 0, uv, radius)
    }

    /// Whether `p` lies in the face: off its surface or outside its loops, on a boundary curve
    /// (within the linear tolerance), or inside at parameters `uv`.
    pub(crate) fn locate(&self, p: Point3) -> Where {
        let uv = self.surface.project(p);
        let off = self.surface.eval(uv.x, uv.y).dist(p);
        if off > self.widest() {
            return Where::Outside;
        }
        if self.on_boundary(p) {
            return Where::Boundary;
        }
        if off > tol::LINEAR {
            return Where::Outside;
        }
        self.inside_point(p, uv)
            .map_or(Where::Outside, Where::Inside)
    }

    /// [`DomainOf::locate`] for a point of an edge whose tolerance is `reach`: the point lies on
    /// the face's surface where it is within `reach` of it, as a tolerant edge lies on its faces.
    pub(crate) fn locate_within(&self, p: Point3, reach: f64) -> Where {
        let uv = self.surface.project(p);
        let foot = self.surface.eval(uv.x, uv.y);
        let off = foot.dist(p);
        if off > self.widest().max(reach) {
            return Where::Outside;
        }
        if self.on_boundary(p) {
            return Where::Boundary;
        }
        if off > reach.max(tol::LINEAR) {
            return Where::Outside;
        }
        // The point's foot, not the point, is told by all the parameters the surface gives it.
        self.inside_point(foot, uv)
            .map_or(Where::Outside, Where::Inside)
    }

    /// The image the loops enclose of `p`, a point of the surface that projects to `uv`: of `uv`
    /// moved by whole periods, or on a surface of revolution whose meridian crosses its axis, of
    /// any pair of parameters the surface gives the point. Such a surface covers a point twice,
    /// once from each half of its meridian, the face is on one half, and a projection may give the
    /// other half's pair.
    pub(crate) fn inside_point(&self, p: Point3, uv: Vec2) -> Option<Vec2> {
        if let Some(inside) = self.inside_image(uv) {
            return Some(inside);
        }
        if !self.surface.covers_twice() {
            return None;
        }
        self.surface
            .project_all(p)
            .into_iter()
            .filter(|o| self.surface.eval(o.x, o.y).dist(p) <= tol::LINEAR)
            .find_map(|o| self.inside_image(o))
    }

    /// The image of `uv`, moved by whole periods, that the loops enclose. A face that winds along
    /// a helix spans more than a period, so a point can have two images in its window, and only one
    /// of them need be inside.
    ///
    /// The loops of a face on a periodic surface need not lie in one period: a hole may be drawn a
    /// period from the loop it is cut from, and it takes that loop's points away all the same.
    /// The point is the face's where the windings about all its images sum to other than zero.
    pub(crate) fn inside_image(&self, uv: Vec2) -> Option<Vec2> {
        let images = self.images(uv);
        if let [only] = images[..] {
            return (self.winding(only) != 0).then_some(only);
        }
        let windings: Vec<(Vec2, i64)> = images.into_iter().map(|c| (c, self.winding(c))).collect();
        let total: i64 = windings.iter().map(|w| w.1).sum();
        if total == 0 {
            return None;
        }
        windings
            .into_iter()
            .find(|&(_, w)| w.signum() == total.signum())
            .map(|w| w.0)
    }

    /// `uv` and its images a whole number of periods away within the domain's parameter window.
    pub(crate) fn images(&self, uv: Vec2) -> Vec<Vec2> {
        let images = |x: f64, lo: f64, hi: f64, period: Option<f64>| -> Vec<f64> {
            let Some(p) = period else { return vec![x] };
            let eps = 1e-9 * p;
            let first = x + ((lo - eps - x) / p).ceil() * p;
            let all: Vec<f64> = (0..)
                .map(|k| first + k as f64 * p)
                .take_while(|&c| c <= hi + eps)
                .collect();
            if all.is_empty() {
                let mid = 0.5 * (lo + hi);
                vec![x + ((mid - x) / p).round() * p]
            } else {
                all
            }
        };
        let us = images(uv.x, self.lo.x, self.hi.x, self.surface.u_period());
        let vs = images(uv.y, self.lo.y, self.hi.y, self.surface.v_period());
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Vec2::new(u, v)))
            .collect()
    }

    pub(crate) fn on_boundary(&self, p: Point3) -> bool {
        for (li, (l, boxes)) in self.loops.iter().zip(&self.boxes).enumerate() {
            for (k, (tr, bb)) in l.iter().zip(boxes).enumerate() {
                let t = self.trim_tol(li, k);
                let near = (0..3).all(|k| p[k] >= bb.min[k] - t && p[k] <= bb.max[k] + t);
                if near && tr.distance(p) <= t {
                    return true;
                }
            }
        }
        false
    }

    /// The surface's outward normal at `uv`.
    pub(crate) fn outward(&self, uv: Vec2) -> Vec3 {
        let n = self.surface.normal(uv.x, uv.y);
        if self.reversed { -n } else { n }
    }
}

impl Domain {
    pub(crate) fn new(surface: Surface, reversed: bool, loops: Vec<Vec<Trim>>) -> Domain {
        let samples = loops
            .iter()
            .map(|l| {
                l.iter()
                    .map(|tr| tr.polyline(&surface, tr.steps()))
                    .collect()
            })
            .collect();
        let boxes = loops
            .iter()
            .map(|l| l.iter().map(Trim::bbox).collect())
            .collect();
        Domain::from_samples(surface, reversed, loops, samples, boxes)
    }

    /// As [`Domain::new`], each trim's polyline and box taken from `sampler` where a domain built
    /// with it before held the same trim on the same surface.
    pub(crate) fn sampled(
        surface: Surface,
        reversed: bool,
        loops: Vec<Vec<Trim>>,
        sampler: &Sampler,
    ) -> Domain {
        let on = sampler.surface(&surface);
        let samples = loops
            .iter()
            .map(|l| l.iter().map(|tr| sampler.polyline(&on, tr)).collect())
            .collect();
        let boxes = loops
            .iter()
            .map(|l| l.iter().map(|tr| sampler.bbox(tr)).collect())
            .collect();
        Domain::from_samples(surface, reversed, loops, samples, boxes)
    }

    /// A domain from its trims' polylines and boxes, worked out before.
    pub(crate) fn from_samples(
        surface: Surface,
        reversed: bool,
        loops: Vec<Vec<Trim>>,
        samples: Vec<Vec<Vec<Vec2>>>,
        boxes: Vec<Vec<Aabb>>,
    ) -> Domain {
        let (mut lo, mut hi) = (
            Vec2::new(f64::INFINITY, f64::INFINITY),
            Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        for &p in samples.iter().flatten().flatten() {
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        Domain {
            surface,
            reversed,
            loops,
            lo,
            hi,
            boxes,
            samples,
            mids: OnceCell::new(),
            reach: OnceCell::new(),
            reach_tree: OnceCell::new(),
            tols: None,
        }
    }

    /// The domain as an arena keeps it for its rays: each value moved over as it is, a trim's
    /// curve and spline map out of their shared hold where nothing else holds them, and copied
    /// where something does, and the cells with what they were filled with.
    pub(crate) fn frozen(self) -> Frozen {
        DomainOf {
            surface: self.surface,
            reversed: self.reversed,
            loops: self
                .loops
                .into_iter()
                .map(|l| l.into_iter().map(FrozenTrim::of).collect())
                .collect(),
            lo: self.lo,
            hi: self.hi,
            boxes: self.boxes,
            samples: self.samples,
            mids: self
                .mids
                .into_inner()
                .map_or_else(OnceLock::new, OnceLock::from),
            reach: self
                .reach
                .into_inner()
                .map_or_else(OnceLock::new, OnceLock::from),
            reach_tree: self
                .reach_tree
                .into_inner()
                .map_or_else(OnceLock::new, OnceLock::from),
            tols: self.tols,
        }
    }

    /// Gives each trim its edge's local tolerance, loop by loop.
    pub(crate) fn set_tolerances(&mut self, tols: Vec<Vec<f64>>) {
        self.tols = tols
            .iter()
            .flatten()
            .any(|&t| t > tol::LINEAR)
            .then_some(tols);
    }

    /// [`Domain::shift_into`] for `p`, a point of the surface that projects to `uv`, taking on a
    /// surface of revolution that covers it twice the pair of parameters that fits in the window:
    /// the other half's pair lies past the window's ends along the meridian, where no period
    /// brings it back.
    pub(crate) fn shift_point_into(&self, p: Point3, uv: Vec2) -> Vec2 {
        let first = self.shift_into(uv);
        if !self.surface.covers_twice() || self.in_window(first) {
            return first;
        }
        self.surface
            .project_all(p)
            .into_iter()
            .filter(|o| self.surface.eval(o.x, o.y).dist(p) <= tol::LINEAR)
            .map(|o| self.shift_into(o))
            .find(|&o| self.in_window(o))
            .unwrap_or(first)
    }

    /// Whether `uv` lies in the domain's parameter window, to a part in 10⁹ of a period.
    fn in_window(&self, uv: Vec2) -> bool {
        let fits = |x: f64, lo: f64, hi: f64, period: Option<f64>| {
            let eps = 1e-9 * period.unwrap_or(1.0 + lo.abs().max(hi.abs()));
            x >= lo - eps && x <= hi + eps
        };
        fits(uv.x, self.lo.x, self.hi.x, self.surface.u_period())
            && fits(uv.y, self.lo.y, self.hi.y, self.surface.v_period())
    }

    /// The parameters of `p`, a point of the surface in the face or on its boundary, on the half of
    /// the meridian the face uses where its surface of revolution covers it twice: the image the
    /// loops enclose, or else the one that fits in the face's window.
    pub(crate) fn own_uv(&self, p: Point3) -> Vec2 {
        let uv = self.surface.project(p);
        self.inside_point(p, uv)
            .unwrap_or_else(|| self.shift_point_into(p, uv))
    }

    /// Whether the loops other than `skip` enclose `uv`, or an image of it a whole number of
    /// periods away: for a point on loop `skip`, whether that loop lies inside the face the others
    /// bound. A loop whose sampled box, widened by its own size, misses the point cannot wind
    /// round it.
    pub(crate) fn inside_without(&self, uv: Vec2, skip: usize) -> bool {
        let reach = self.reach.get_or_init(|| {
            self.samples
                .iter()
                .map(|l| {
                    let (mut lo, mut hi) = (
                        Vec2::new(f64::INFINITY, f64::INFINITY),
                        Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
                    );
                    for &p in l.iter().flatten() {
                        lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
                        hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
                    }
                    let pad = Vec2::new(hi.x - lo.x, hi.y - lo.y);
                    (
                        Vec2::new(lo.x - pad.x, lo.y - pad.y),
                        Vec2::new(hi.x + pad.x, hi.y + pad.y),
                    )
                })
                .collect()
        });
        // The loops whose boxes hold a point, in order: for many loops, those the tree finds,
        // which are every box that holds it.
        let tree = self.reach_tree.get_or_init(|| {
            let flat = |(lo, hi): &(Vec2, Vec2)| Aabb {
                min: Vec3::new(lo.x, lo.y, 0.0),
                max: Vec3::new(hi.x, hi.y, 0.0),
            };
            let finite =
                |(lo, hi): &&(Vec2, Vec2)| [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite());
            (reach.len() > 32 && reach.iter().all(|r| finite(&r)))
                .then(|| Bvh::of_boxes(reach.iter().map(flat).collect()))
        });
        let mut found = Vec::new();
        self.images(uv).into_iter().any(|q| {
            let holding: &mut dyn Iterator<Item = usize> = match tree {
                Some(t) => {
                    let at = Vec3::new(q.x, q.y, 0.0);
                    t.query(&Aabb { min: at, max: at }, &mut found);
                    found.sort_unstable();
                    &mut found.iter().copied()
                }
                None => &mut (0..self.loops.len()),
            };
            let total: f64 = holding
                .filter(|&l| l != skip)
                .filter(|&l| {
                    let (lo, hi) = reach[l];
                    q.x >= lo.x && q.x <= hi.x && q.y >= lo.y && q.y <= hi.y
                })
                .flat_map(|l| {
                    self.loops[l]
                        .iter()
                        .zip(&self.samples[l])
                        .zip(&self.mids()[l])
                })
                .map(|((tr, pl), mids)| trim_angle(&self.surface, tr, pl, mids, q))
                .sum();
            (total / TAU).round() as i64 != 0
        })
    }

    /// Whether `p`, which lies within the tolerance of a boundary curve, is inside the loops by the
    /// exact winding number, and at which parameters. Only a piece that was cut along the boundary
    /// may rely on this: it tells which side of the curve the point is on, however close.
    pub(crate) fn exact_side(&self, p: Point3) -> Option<Vec2> {
        self.inside_point(p, self.surface.project(p))
    }

    /// Whether the points all lie within the tolerance of one trim: a piece of curve through them
    /// runs along the boundary there, where one whose ends lie on two different trims cuts across a
    /// corner however short it is.
    pub(crate) fn along_one_trim(&self, pts: &[Point3]) -> bool {
        self.loops
            .iter()
            .zip(&self.boxes)
            .enumerate()
            .any(|(li, (l, boxes))| {
                l.iter().zip(boxes).enumerate().any(|(k, (tr, bb))| {
                    let t = self.trim_tol(li, k);
                    pts.iter().all(|p| {
                        (0..3).all(|j| p[j] >= bb.min[j] - t && p[j] <= bb.max[j] + t)
                            && tr.distance(*p) <= t
                    })
                })
            })
    }

    /// What of the boundary `p` lies on, within the tolerance; `None` where it lies on none.
    pub(crate) fn boundary_at(&self, p: Point3) -> Option<OnBoundary> {
        let mut found: Option<(Vec3, usize)> = None;
        let mut seam = false;
        for (li, (l, boxes)) in self.loops.iter().zip(&self.boxes).enumerate() {
            for (k, (tr, bb)) in l.iter().zip(boxes).enumerate() {
                let t = self.trim_tol(li, k);
                let near = (0..3).all(|k| p[k] >= bb.min[k] - t && p[k] <= bb.max[k] + t);
                if !near || tr.distance(p) > t {
                    continue;
                }
                let Some(c) = tr.curve.as_ref() else {
                    return Some(OnBoundary::Corner);
                };
                let (lo, hi) = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
                let (_, d) = c.d1(c.project(p, lo, hi));
                let Some(d) = if tr.t1 >= tr.t0 { d } else { -d }.unit() else {
                    return Some(OnBoundary::Corner);
                };
                match found {
                    None => found = Some((d, tr.piece)),
                    Some((f, _)) if f.cross(d).norm() > tol::TANGENT => {
                        return Some(OnBoundary::Corner);
                    }
                    // The same piece of edge both ways round: the face continues across it.
                    Some((f, piece)) if f.dot(d) < 0.0 && piece == tr.piece => seam = true,
                    Some((f, _)) if f.dot(d) < 0.0 => return Some(OnBoundary::Corner),
                    Some(_) => {}
                }
            }
        }
        found.map(|(d, _)| {
            if seam {
                OnBoundary::Seam
            } else {
                OnBoundary::Edge(d)
            }
        })
    }

    /// Parameter-plane scale: lengths along `u` and `v` per unit parameter near the middle.
    pub(crate) fn scale(&self) -> Vec2 {
        scale_over(&self.surface, self.lo, self.hi)
    }

    /// [`Domain::scale`] of [`Domain::sampled`] of these, without the domain: its window is the
    /// box of the same polylines, taken in the same order.
    pub(crate) fn sampled_scale(surface: &Surface, loops: &[Vec<Trim>], sampler: &Sampler) -> Vec2 {
        let on = sampler.surface(surface);
        let (mut lo, mut hi) = (
            Vec2::new(f64::INFINITY, f64::INFINITY),
            Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        for tr in loops.iter().flatten() {
            for &p in sampler.polyline(&on, tr).iter() {
                lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
        scale_over(surface, lo, hi)
    }

    /// The loops as parameter-plane polygons.
    pub(crate) fn polygons(&self, per_trim: usize) -> Vec<Vec<Vec2>> {
        self.loops
            .iter()
            .map(|l| {
                let mut pts = Vec::new();
                for tr in l {
                    let n = match tr.map {
                        UvMap::Affine { .. } => 1,
                        UvMap::Projected | UvMap::Spline(_) => per_trim,
                    };
                    let pl = tr.polyline(&self.surface, n);
                    pts.extend_from_slice(&pl[..pl.len() - 1]);
                }
                pts
            })
            .collect()
    }

    /// A point well inside the domain: the candidate on a grid of scan lines farthest from the
    /// boundary that the exact winding number confirms is inside.
    pub(crate) fn interior_point(&self) -> Option<Vec2> {
        self.candidates()
            .into_iter()
            .find(|&c| self.winding(c) != 0)
            .or_else(|| self.interior_point_from_boundary())
    }

    /// Points inside the domain, farthest from the boundary first: the candidates of
    /// [`Domain::interior_point`] that the exact winding number confirms.
    pub(crate) fn interior_points(&self) -> Vec<Vec2> {
        self.candidates()
            .into_iter()
            .filter(|&c| self.winding(c) != 0)
            .collect()
    }

    /// The points [`Domain::interior_points`] tries, farthest from the boundary first, before the
    /// exact winding number has confirmed any.
    pub(crate) fn candidates(&self) -> Vec<Vec2> {
        let polys = self.polygons(48);
        let sc = self.scale();
        let scaled = |p: Vec2| Vec2::new(p.x * sc.x, p.y * sc.y);
        let segs: Vec<(Vec2, Vec2)> = polys
            .iter()
            .flat_map(|poly| (0..poly.len()).map(move |i| (poly[i], poly[(i + 1) % poly.len()])))
            .collect();
        let lengths: Vec<(Vec2, Vec2)> =
            segs.iter().map(|&(a, b)| (scaled(a), scaled(b))).collect();
        let grid = SegmentGrid::new(&lengths);
        let clearance = |p: Vec2| grid.nearest(scaled(p));
        let cands = scan_candidates(&segs, self.lo, self.hi);
        let mut scored: Vec<(f64, Vec2)> = cands.into_iter().map(|c| (clearance(c), c)).collect();
        scored.sort_by(|a, b| b.0.total_cmp(&a.0));
        scored.into_iter().take(8).map(|(_, c)| c).collect()
    }

    /// An interior point found from the exact boundary rather than its polygon, for a domain
    /// thinner than the polygon's sagitta: from the middle of each trim, the deepest point along
    /// its normal that the exact winding number places inside.
    pub(crate) fn interior_point_from_boundary(&self) -> Option<Vec2> {
        let (sc, extent) = self.reach();
        let mut best: Option<(f64, Vec2)> = None;
        for tr in self.trims() {
            let Some((m, dirs)) = self.normals_at_middle(tr, sc) else {
                continue;
            };
            for dir in dirs {
                let at = |s: f64| m + dir * s;
                let Some(s) = self.first_inside(&at, extent) else {
                    continue;
                };
                // Inside at s; find where the normal leaves the domain and take the middle.
                let (mut lo, mut hi) = (s, (2.0 * s).min(extent));
                if self.winding(at(hi)) != 0 {
                    lo = hi;
                } else {
                    for _ in 0..40 {
                        let mid = 0.5 * (lo + hi);
                        if self.winding(at(mid)) != 0 {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                }
                let depth = 0.5 * lo;
                let c = at(if self.winding(at(depth)) != 0 {
                    depth
                } else {
                    s
                });
                if best.is_none_or(|(d, _)| depth > d) {
                    best = Some((depth, c));
                }
            }
        }
        best.map(|(_, c)| c)
    }

    /// Whether [`Domain::interior_point_from_boundary`] finds a point, asking no more than it
    /// takes to know: it finds one exactly where some trim's normal at its middle has a step
    /// inside, and keeps the deepest of all.
    ///
    /// Whether one is found does not turn on the order the trims, sides and steps are tried in, so
    /// each trim's left side, where its loop keeps the face (the right on a reversed face), is
    /// tried first, and of its steps first the one a thousandth of the extent in.
    pub(crate) fn has_interior_point_from_boundary(&self) -> bool {
        let (sc, extent) = self.reach();
        let s0 = 0.5 * extent;
        if s0.is_nan() {
            // No step is tried, and the search takes the start for inside.
            return self
                .trims()
                .any(|tr| self.normals_at_middle(tr, sc).is_some());
        }
        // The steps `first_inside` tries; one that never ends at an infinite extent stops here.
        let steps: Vec<f64> = std::iter::successors(Some(s0), |s| Some(s * 0.5))
            .take_while(|&s| s > 1e-6 * tol::LINEAR)
            .take(4096)
            .collect();
        let likeliest = steps.len().min(11).saturating_sub(1);
        let order: Vec<usize> = std::iter::once(likeliest)
            .chain((0..steps.len()).filter(|&k| k != likeliest))
            .collect();
        self.trims().any(|tr| {
            self.normals_at_middle(tr, sc)
                .is_some_and(|(m, [left, right])| {
                    let sides = if self.reversed {
                        [right, left]
                    } else {
                        [left, right]
                    };
                    sides
                        .into_iter()
                        .any(|dir| order.iter().any(|&k| self.winding(m + dir * steps[k]) != 0))
                })
        })
    }

    /// The parameter-plane scale and the domain's diagonal in true lengths.
    fn reach(&self) -> (Vec2, f64) {
        let sc = self.scale();
        let extent = ((self.hi.x - self.lo.x) * sc.x).hypot((self.hi.y - self.lo.y) * sc.y);
        (sc, extent)
    }

    /// The middle of `tr` and its two normals there, in true lengths mapped back to parameters;
    /// `None` where its chord there has no length.
    fn normals_at_middle(&self, tr: &Trim, sc: Vec2) -> Option<(Vec2, [Vec2; 2])> {
        let pl = tr.polyline(&self.surface, 16);
        let (m, a, b) = (pl[8], pl[7], pl[9]);
        let t = Vec2::new((b.x - a.x) * sc.x, (b.y - a.y) * sc.y);
        let n = t.norm();
        if n <= 0.0 {
            return None;
        }
        let t = t * (1.0 / n);
        let dir = |side: f64| Vec2::new(-t.y * side / sc.x, t.x * side / sc.y);
        Some((m, [dir(1.0), dir(-1.0)]))
    }

    /// The first of the steps half the extent, a quarter, … down to a millionth of the tolerance
    /// at which `at` is inside.
    fn first_inside(&self, at: &dyn Fn(f64) -> Vec2, extent: f64) -> Option<f64> {
        let mut s = 0.5 * extent;
        while s > 1e-6 * tol::LINEAR && self.winding(at(s)) == 0 {
            s *= 0.5;
        }
        // A step not at most the floor, NaN included, is taken for inside, as the search takes it.
        (s.is_nan() || s > 1e-6 * tol::LINEAR).then_some(s)
    }
}

/// The middles of the spans inside the polygon `segs` along 17 scan lines across each axis of the
/// box from `lo` to `hi`: [`Domain::candidates`] before they are ranked.
fn scan_candidates(segs: &[(Vec2, Vec2)], lo: Vec2, hi: Vec2) -> Vec<Vec2> {
    let mut cands: Vec<Vec2> = Vec::new();
    const N: usize = 17;
    let mut crossings: Vec<Vec<f64>> = vec![Vec::new(); N];
    for axis in 0..2 {
        let (lo, hi) = if axis == 0 {
            (lo.y, hi.y)
        } else {
            (lo.x, hi.x)
        };
        let levels: [f64; N] = std::array::from_fn(|k| {
            let f = (k as f64 + 0.5 + 0.1234 * (k % 3) as f64) / (N as f64 + 0.5);
            lo + (hi - lo) * f
        });
        // A segment from `ay` to `by` crosses the levels from the least of them up to before
        // the greatest; the levels rise with `k`, so those are a run of them, and only the run
        // is asked. Where the levels do not rise or an end is not a number, every level is.
        let rising = levels.windows(2).all(|w| w[0] <= w[1]);
        for list in &mut crossings {
            list.clear();
        }
        for &(a, b) in segs {
            let (ay, by, ax, bx) = if axis == 0 {
                (a.y, b.y, a.x, b.x)
            } else {
                (a.x, b.x, a.y, b.y)
            };
            let bounded = rising && !ay.is_nan() && !by.is_nan();
            let from = if bounded {
                levels.partition_point(|&l| l < ay.min(by))
            } else {
                0
            };
            for (k, &level) in levels.iter().enumerate().skip(from) {
                // At a level up to both ends, and at every level above it, it crosses none.
                if bounded && level >= ay.max(by) {
                    break;
                }
                if (ay <= level) != (by <= level) {
                    crossings[k].push(ax + (bx - ax) * (level - ay) / (by - ay));
                }
            }
        }
        for (k, xs) in crossings.iter_mut().enumerate() {
            let level = levels[k];
            xs.sort_by(f64::total_cmp);
            for w in xs.chunks(2) {
                if w.len() == 2 {
                    let m = 0.5 * (w[0] + w[1]);
                    cands.push(if axis == 0 {
                        Vec2::new(m, level)
                    } else {
                        Vec2::new(level, m)
                    });
                }
            }
        }
    }
    cands
}

/// The signed area of a closed polygon, positive counter-clockwise.
pub(crate) fn polygon_area(p: &[Vec2]) -> f64 {
    (0..p.len())
        .map(|i| p[i].cross(p[(i + 1) % p.len()]))
        .sum::<f64>()
        * 0.5
}

/// An angle wrapped into [0, 2π).
pub(crate) fn wrap_angle(a: f64) -> f64 {
    let w = a.rem_euclid(TAU);
    if w >= TAU { 0.0 } else { w }
}

/// The parameter-plane image of `tr` at `t1`, continued from `hint`, its image at `t0`. A periodic
/// parameter continues to the image nearest the last one, which is the curve's own only while the
/// step turns it by well under half a period. Beside a pole a short step can turn it by more than
/// half: a curve passing a pole on its concave side, the pole between the curve and the step's
/// chord, turns about it by over half a turn, and the nearest image is then a period off. Such a
/// step is halved until each part turns it by under a quarter, as `pcurve::follow` does for an
/// edge's image; a step through the pole itself, which cannot be halved further, keeps the image
/// it lands on. This is the fallback: the angle about a surface's axis is followed exactly
/// ([`Trim::lifted_image`]) wherever the curve keeps off the axis, and `u` is halved for only
/// where it cannot be (`halve_u`). A torus's tube angle and a periodic spline surface's or
/// extrusion's parameters are always halved for.
pub(crate) fn continue_image(
    tr: &Trim,
    s: &Surface,
    (t0, t1): (f64, f64),
    hint: Vec2,
    halve_u: bool,
) -> Vec2 {
    let uv = tr.uv(s, t1, hint);
    let jumps = |per: Option<f64>, d: f64| per.is_some_and(|p| d.abs() > 0.25 * p);
    let turned =
        (halve_u && jumps(s.u_period(), uv.x - hint.x)) || jumps(s.v_period(), uv.y - hint.y);
    let mid = 0.5 * (t0 + t1);
    if !turned || mid == t0 || mid == t1 {
        return uv;
    }
    let h = continue_image(tr, s, (t0, mid), hint, halve_u);
    continue_image(tr, s, (mid, t1), h, halve_u)
}

/// The direction `d` as an angle in [0, 2π), or `None` for a zero vector.
pub(crate) fn direction_angle(d: Vec2) -> Option<f64> {
    (d.norm() > 0.0).then(|| wrap_angle(d.y.atan2(d.x)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{Cylinder, Sphere},
        math::Frame,
    };

    /// A curve passing both poles of the unit sphere on their concave side, 10⁻³ from the axis
    /// and in opposite senses: a step straddling a passing turns the angle about the axis by over
    /// half a period, so the image nearest the last point is a period off, and the two errors
    /// cancel at the end. It never meets the half-plane y = 0, x > 0, so its own image is
    /// `u = atan2(y, x)` in [0, 2π) and `v = asin(z / |p|)` all along it.
    #[test]
    fn a_polyline_keeps_its_image_past_both_poles() {
        let d = 1e-3;
        let p = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        // Over the north pole the parabola x = y² − d from y = ½ to −½, down a line to z = −1,
        // and under the south pole the same parabola back: each a quadratic Bézier piece.
        let ctrl = vec![
            p(0.25 - d, 0.5, 1.0),
            p(-0.25 - d, 0.0, 1.0),
            p(0.25 - d, -0.5, 1.0),
            p(0.25 - d, -0.5, 0.0),
            p(0.25 - d, -0.5, -1.0),
            p(-0.25 - d, 0.0, -1.0),
            p(0.25 - d, 0.5, -1.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let curve = Curve::BSpline(BSpline::new(2, knots, ctrl).unwrap());
        let s = Surface::Sphere(Sphere {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            radius: 1.0,
        });
        let own = |t: f64| {
            let q = curve.eval(t);
            Vec2::new(q.y.atan2(q.x).rem_euclid(TAU), (q.z / q.norm()).asin())
        };
        let tr = Trim {
            piece: 0,
            forward: true,
            curve: Some(Rc::new(curve.clone())),
            pole: Vec3::ZERO,
            t0: 0.0,
            t1: 3.0,
            map: UvMap::Projected,
            uv0: own(0.0),
            uv1: own(3.0),
            v0: 0,
            v1: 1,
        };
        for n in [8, 16, 64] {
            for (k, uv) in tr.polyline(&s, n).into_iter().enumerate() {
                let want = own(tr.param(k as f64 / n as f64));
                assert!(
                    (uv - want).norm() < 1e-9,
                    "n = {n}, point {k}: {uv:?}, its image {want:?}"
                );
            }
        }
    }

    /// The grid's answer is the least distance over every segment, for points inside the
    /// segments' box, on it and well outside it.
    #[test]
    fn the_segment_grid_finds_the_nearest_segment() {
        let mut segs = Vec::new();
        for i in 0..40 {
            for j in 0..25 {
                let c = Vec2::new(3.0 * i as f64, 2.0 * j as f64);
                let d = Vec2::new(0.4 + 0.01 * j as f64, 0.3 - 0.02 * (i % 7) as f64);
                segs.push((c - d, c + d));
            }
        }
        let grid = SegmentGrid::new(&segs);
        let few = SegmentGrid::new(&segs[..SegmentGrid::FEW]);
        for k in 0..400 {
            let p = Vec2::new(
                -30.0 + 0.47 * k as f64,
                -20.0 + 0.23 * ((k * 37) % 400) as f64,
            );
            let all = segs
                .iter()
                .map(|&(a, b)| segment_distance(p, a, b))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(grid.nearest(p), all, "at {p:?}");
            let all_few = segs[..SegmentGrid::FEW]
                .iter()
                .map(|&(a, b)| segment_distance(p, a, b))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(few.nearest(p), all_few, "at {p:?}");
        }
        let flat = [(Vec2::new(1.0, 2.0), Vec2::new(1.0, 2.0))];
        assert_eq!(SegmentGrid::new(&flat).nearest(Vec2::new(4.0, 6.0)), 5.0);
        assert_eq!(SegmentGrid::new(&[]).nearest(Vec2::ZERO), f64::INFINITY);
    }

    /// The ring search gives the least distance over every segment to the bit, for outlines of
    /// many short segments (a face's boundary sampled finely) placed and stretched at random, and
    /// points inside, on and well outside them.
    #[test]
    fn the_segment_grid_finds_the_nearest_of_random_outlines() {
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x0bad_5eed_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..60 {
            let (w, h) = (0.01 + 50.0 * next(), 0.01 + 50.0 * next());
            let at = Vec2::new(200.0 * next() - 100.0, 200.0 * next() - 100.0);
            let corners =
                [(0.0, 0.0), (w, 0.0), (w, h), (0.0, h)].map(|(x, y)| at + Vec2::new(x, y));
            let per = 33 + case % 40;
            let mut pts = Vec::new();
            for k in 0..4 {
                for j in 0..per {
                    let f = j as f64 / per as f64;
                    pts.push(corners[k].lerp(corners[(k + 1) % 4], f));
                }
            }
            // A hole of a few segments, wherever it falls.
            let c = at + Vec2::new(w * next(), h * next());
            let r = 0.2 * w.min(h) * next();
            let mut segs: Vec<(Vec2, Vec2)> = (0..pts.len())
                .map(|i| (pts[i], pts[(i + 1) % pts.len()]))
                .collect();
            for k in 0..7 {
                let a = |k: usize| {
                    let t = std::f64::consts::TAU * k as f64 / 7.0;
                    c + Vec2::new(r * t.cos(), r * t.sin())
                };
                segs.push((a(k), a(k + 1)));
            }
            let grid = SegmentGrid::new(&segs);
            assert!(!grid.starts.is_empty(), "case {case} has cells");
            for _ in 0..50 {
                let p = at + Vec2::new(w * (3.0 * next() - 1.0), h * (3.0 * next() - 1.0));
                let all = segs
                    .iter()
                    .map(|&(a, b)| segment_distance(p, a, b))
                    .fold(f64::INFINITY, f64::min);
                assert_eq!(
                    grid.nearest(p).to_bits(),
                    all.to_bits(),
                    "case {case} at {p:?}"
                );
            }
            let p = pts[(next() * pts.len() as f64) as usize];
            assert_eq!(grid.nearest(p), 0.0, "case {case} on the outline");
        }
    }

    /// With few segments, passing over runs whose bound exceeds the least square found gives the
    /// least square over every segment to the bit: for outlines sampled finely and coarsely, far
    /// from the origin and near it, with segments of no length, for points inside, outside, on a
    /// run's box and a hair off it, and for a point that is not a number.
    #[test]
    fn few_segments_give_the_least_square_of_them_all() {
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x7e57_f00d_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let all = |segs: &[(Vec2, Vec2)], p: Vec2| {
            segs.iter()
                .map(|&(a, b)| segment_distance_squared(p, a, b))
                .fold(f64::INFINITY, f64::min)
        };
        for case in 0..300 {
            let far = [0.0, 1.0, 1e3, 1e6, 1e9][case % 5];
            let at = Vec2::new(far * (2.0 * next() - 1.0), far * (2.0 * next() - 1.0));
            let size = [1e-6, 1e-3, 1.0, 40.0][(case / 5) % 4];
            let n = 1 + (next() * SegmentGrid::FEW as f64) as usize;
            // A wobbling closed outline, the first segments kept of no length now and then.
            let pts: Vec<Vec2> = (0..n)
                .map(|k| {
                    let t = std::f64::consts::TAU * k as f64 / n as f64;
                    let r = size * (1.0 + 0.3 * (3.0 * t).sin() + 0.01 * next());
                    at + Vec2::new(r * t.cos(), 0.6 * r * t.sin())
                })
                .collect();
            let segs: Vec<(Vec2, Vec2)> = (0..n)
                .map(|i| {
                    let a = pts[i];
                    let b = if case % 7 == 0 && i < 3 {
                        a
                    } else {
                        pts[(i + 1) % n]
                    };
                    (a, b)
                })
                .collect();
            let grid = SegmentGrid::new(&segs);
            assert!(grid.starts.is_empty(), "case {case} has no cells");
            let mut points: Vec<Vec2> = (0..40)
                .map(|_| {
                    at + Vec2::new(
                        3.0 * size * (2.0 * next() - 1.0),
                        3.0 * size * (2.0 * next() - 1.0),
                    )
                })
                .collect();
            for &(lo, hi) in &grid.runs {
                let ulp = |x: f64| f64::from_bits(x.to_bits() + 1) - x;
                let mid = (lo + hi) * 0.5;
                points.extend([
                    lo,
                    hi,
                    Vec2::new(lo.x - ulp(lo.x.abs()), mid.y),
                    Vec2::new(mid.x, hi.y + ulp(hi.y.abs())),
                    Vec2::new(hi.x + 4.0 * ulp(hi.x.abs()), hi.y + 4.0 * ulp(hi.y.abs())),
                ]);
            }
            points.extend(pts.iter().copied());
            for p in points {
                assert_eq!(
                    grid.least_square(p).to_bits(),
                    all(&segs, p).to_bits(),
                    "case {case} at {p:?}"
                );
            }
            let nan = Vec2::new(f64::NAN, at.y);
            assert_eq!(grid.least_square(nan).to_bits(), all(&segs, nan).to_bits());
        }
    }

    /// Asking each segment only for the scan lines its ends span finds the candidates every scan
    /// line asked of every segment finds, in the same order and to the bit: for outlines placed
    /// and stretched at random, with segments along a scan line, of no length, and with ends that
    /// are not numbers or are infinite, in boxes that are empty or not numbers.
    #[test]
    fn scanning_the_lines_a_segment_spans_finds_what_scanning_all_finds() {
        // The scan as every line asking every segment, as it was written first.
        fn every_line(segs: &[(Vec2, Vec2)], lo: Vec2, hi: Vec2) -> Vec<Vec2> {
            let mut cands: Vec<Vec2> = Vec::new();
            let n = 17;
            for axis in 0..2 {
                let (lo, hi) = if axis == 0 {
                    (lo.y, hi.y)
                } else {
                    (lo.x, hi.x)
                };
                for k in 0..n {
                    let f = (k as f64 + 0.5 + 0.1234 * (k % 3) as f64) / (n as f64 + 0.5);
                    let level = lo + (hi - lo) * f;
                    let mut xs: Vec<f64> = Vec::new();
                    for &(a, b) in segs {
                        let (ay, by, ax, bx) = if axis == 0 {
                            (a.y, b.y, a.x, b.x)
                        } else {
                            (a.x, b.x, a.y, b.y)
                        };
                        if (ay <= level) != (by <= level) {
                            xs.push(ax + (bx - ax) * (level - ay) / (by - ay));
                        }
                    }
                    xs.sort_by(f64::total_cmp);
                    for w in xs.chunks(2) {
                        if w.len() == 2 {
                            let m = 0.5 * (w[0] + w[1]);
                            cands.push(if axis == 0 {
                                Vec2::new(m, level)
                            } else {
                                Vec2::new(level, m)
                            });
                        }
                    }
                }
            }
            cands
        }
        let bits = |v: &[Vec2]| -> Vec<(u64, u64)> {
            v.iter().map(|p| (p.x.to_bits(), p.y.to_bits())).collect()
        };
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x5ca7_7e12_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..400 {
            let n = 3 + (next() * 150.0) as usize;
            let at = Vec2::new(100.0 * next() - 50.0, 100.0 * next() - 50.0);
            let size = [1e-4, 1.0, 30.0][case % 3];
            let mut pts: Vec<Vec2> = (0..n)
                .map(|k| {
                    let t = std::f64::consts::TAU * k as f64 / n as f64;
                    let r = size * (0.5 + next());
                    at + Vec2::new(r * t.cos(), r * t.sin())
                })
                .collect();
            if case % 4 == 1 {
                // Points snapped to a coarse lattice: segments along scan lines and of no length.
                for p in &mut pts {
                    *p = Vec2::new((p.x * 4.0 / size).round(), (p.y * 4.0 / size).round())
                        * (size / 4.0);
                }
            }
            let special = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
            if case % 9 == 2 {
                let k = (next() * n as f64) as usize;
                pts[k].y = special[case % 3];
            }
            let segs: Vec<(Vec2, Vec2)> = (0..n).map(|i| (pts[i], pts[(i + 1) % n])).collect();
            let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
            let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
            for p in &pts {
                lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
            let boxes = [
                (lo, hi),
                (hi, lo),
                (Vec2::new(f64::NAN, lo.y), hi),
                (lo, Vec2::new(hi.x, f64::INFINITY)),
            ];
            for (b, &(lo, hi)) in boxes.iter().enumerate() {
                if b > 0 && case % 5 != 0 {
                    continue;
                }
                assert_eq!(
                    bits(&scan_candidates(&segs, lo, hi)),
                    bits(&every_line(&segs, lo, hi)),
                    "case {case}, box {b}"
                );
            }
        }
    }

    #[test]
    fn a_band_wound_further_than_a_period_finds_the_image_inside_it() {
        // On a cylinder of radius 21, the band between two helices a period less 0.4 apart: what a
        // disc's side keeps after one helical tooth is cut across its seam. Its window in u is
        // wider than a period, so a point has two images there and only one is inside.
        let surface = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 21.0,
        });
        let corners = [
            Vec2::new(0.2, 0.0),
            Vec2::new(0.2 + TAU - 0.4, 0.0),
            Vec2::new(1.4 + TAU - 0.4, 6.0),
            Vec2::new(1.4, 6.0),
        ];
        // Trims drawn only in the parameter plane: their pole, far off, is never near a test point.
        let trims = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                Trim {
                    piece: i,
                    forward: true,
                    curve: None,
                    pole: Vec3::new(0.0, 0.0, -100.0),
                    t0: 0.0,
                    t1: 1.0,
                    map: UvMap::Affine {
                        origin: a,
                        dir: b - a,
                    },
                    uv0: a,
                    uv1: b,
                    v0: i,
                    v1: (i + 1) % 4,
                }
            })
            .collect();
        let dom = Domain::new(surface.clone(), false, vec![trims]);
        let at = |u: f64, v: f64| surface.eval(u, v);
        assert!(matches!(dom.locate(at(0.539, 1.46)), Where::Inside(_)));
        assert!(matches!(dom.locate(at(6.0, 1.46)), Where::Inside(_)));
        assert_eq!(dom.locate(at(0.3, 1.46)), Where::Outside);
    }

    /// A plate 2 thick with a square grid of `n` by `n` round holes, one face of it holding them
    /// all, and the domain of that face: the top, whose normal points along z.
    fn holed_plate(n: usize) -> (crate::topo::Brep, Domain) {
        let plate = crate::primitive::block(
            &Frame::WORLD,
            Vec3::new(2.0 * n as f64, 2.0 * n as f64, 2.0),
            "plate",
        )
        .unwrap();
        let pins: Vec<crate::topo::Brep> = (0..n * n)
            .map(|k| {
                let at = Vec3::new(1.0 + 2.0 * (k / n) as f64, 1.0 + 2.0 * (k % n) as f64, -1.0);
                let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                crate::primitive::cylinder(&frame, 0.3 + 0.01 * (k % 7) as f64, 4.0, "pin").unwrap()
            })
            .collect();
        let refs: Vec<&crate::topo::Brep> = pins.iter().collect();
        let b = crate::boolean::difference_all(&plate, &refs).unwrap();
        let top = b
            .face_ids()
            .find(|&f| {
                b.face(f).loops.len() == n * n + 1 && crate::measure::face_bbox(&b, f).min.z > 1.0
            })
            .unwrap();
        let dom = crate::boolean::face_domain(&b, top);
        (b, dom)
    }

    /// [`Domain::inside_without`] as it reads every loop's box in turn, without the tree.
    fn inside_without_each(d: &Domain, uv: Vec2, skip: usize) -> bool {
        let reach: Vec<(Vec2, Vec2)> = d
            .samples
            .iter()
            .map(|l| {
                let (mut lo, mut hi) = (
                    Vec2::new(f64::INFINITY, f64::INFINITY),
                    Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
                );
                for &p in l.iter().flatten() {
                    lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
                    hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
                }
                let pad = Vec2::new(hi.x - lo.x, hi.y - lo.y);
                (
                    Vec2::new(lo.x - pad.x, lo.y - pad.y),
                    Vec2::new(hi.x + pad.x, hi.y + pad.y),
                )
            })
            .collect();
        d.images(uv).into_iter().any(|q| {
            let total: f64 = (0..d.loops.len())
                .filter(|&l| l != skip)
                .filter(|&l| {
                    let (lo, hi) = reach[l];
                    q.x >= lo.x && q.x <= hi.x && q.y >= lo.y && q.y <= hi.y
                })
                .flat_map(|l| d.loops[l].iter().zip(&d.samples[l]).zip(&d.mids()[l]))
                .map(|((tr, pl), mids)| trim_angle(&d.surface, tr, pl, mids, q))
                .sum();
            (total / TAU).round() as i64 != 0
        })
    }

    /// The tree over a face of many loops' boxes finds what reading every box finds, to the bit
    /// of the sum: at each loop's own probe, at random points over the face and past it, and at
    /// points on the loops' boxes' edges, with each loop left out in turn.
    #[test]
    fn a_face_of_many_loops_finds_a_loop_inside_the_rest_as_each_box_read_does() {
        let (_, d) = holed_plate(7);
        assert!(d.loops.len() > 32);
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut probes: Vec<Vec2> = (0..400)
            .map(|_| {
                let w = d.hi - d.lo;
                Vec2::new(
                    d.lo.x - 0.2 * w.x + 1.4 * w.x * next(),
                    d.lo.y - 0.2 * w.y + 1.4 * w.y * next(),
                )
            })
            .collect();
        for l in d.samples() {
            let pl = &l[0];
            probes.push(pl[pl.len() / 2]);
            probes.push(pl[0]);
        }
        let reach = |l: usize| {
            d.inside_without(Vec2::ZERO, usize::MAX);
            d.reach.get().unwrap()[l]
        };
        for l in 0..d.loops.len() {
            let (lo, hi) = reach(l);
            probes.extend([lo, hi, Vec2::new(lo.x, hi.y), Vec2::new(hi.x, lo.y)]);
        }
        let mut inside = 0;
        for (k, &p) in probes.iter().enumerate() {
            for skip in [usize::MAX, k % d.loops.len(), 0] {
                let want = inside_without_each(&d, p, skip);
                assert_eq!(d.inside_without(p, skip), want, "at {p:?} without {skip}");
                inside += usize::from(want);
            }
        }
        assert!(inside > 0);
    }

    /// The scale of a face's loops read off the sampler's polylines alone is the scale of the
    /// domain [`Domain::sampled`] builds of them, to the bit, on a plane and on a cylinder.
    #[test]
    fn the_scale_of_sampled_loops_is_the_sampled_domains() {
        let (b, d) = holed_plate(3);
        let sampler = Sampler::default();
        let mut doms = vec![d];
        doms.extend(b.face_ids().map(|f| crate::boolean::face_domain(&b, f)));
        for d in &doms {
            let whole = Domain::sampled(d.surface.clone(), d.reversed, d.loops.clone(), &sampler);
            let fast = Domain::sampled_scale(&d.surface, &d.loops, &sampler);
            assert_eq!(
                (fast.x.to_bits(), fast.y.to_bits()),
                (whole.scale().x.to_bits(), whole.scale().y.to_bits())
            );
            let fresh = Domain::sampled_scale(&d.surface, &d.loops, &Sampler::default());
            assert_eq!(
                (fast.x.to_bits(), fast.y.to_bits()),
                (fresh.x.to_bits(), fresh.y.to_bits())
            );
        }
    }

    /// A domain built with a sampler holds the polylines and boxes [`Domain::new`] works out, to
    /// the bit: on first use, when a later domain takes them from the sampler, the other way
    /// round, and on another surface, which takes nothing from the first.
    #[test]
    fn a_sampled_domain_is_the_domain_new_builds() {
        let pts: Vec<Vec3> = (0..40)
            .map(|i| {
                let a = TAU * i as f64 / 40.0;
                let r = 10.0 + (3.0 * a).cos();
                Vec3::new(r * a.cos(), r * a.sin(), 0.0)
            })
            .collect();
        let spline = crate::geom::BSpline::interpolate_periodic(&pts).unwrap();
        let (t0, t1) = spline.domain();
        let curve = Rc::new(Curve::BSpline(spline));
        let tm = 0.5 * (t0 + t1);
        let at = |t: f64| {
            let p = curve.eval(t);
            Vec2::new(p.x, p.y)
        };
        let half = |a: f64, b: f64, v0: usize, v1: usize| Trim {
            piece: v0,
            forward: true,
            curve: Some(curve.clone()),
            pole: Vec3::ZERO,
            t0: a,
            t1: b,
            map: UvMap::Projected,
            uv0: at(a),
            uv1: at(b),
            v0,
            v1,
        };
        let lp = vec![half(t0, tm, 0, 1), half(tm, t1, 1, 0)];
        let plane = |z: f64| {
            Surface::Plane(crate::geom::Plane {
                frame: Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            })
        };
        let same = |a: &Domain, b: &Domain| {
            assert_eq!(a.samples(), b.samples());
            assert_eq!(a.boxes(), b.boxes());
            assert_eq!((a.lo, a.hi), (b.lo, b.hi));
        };
        let sampler = Sampler::default();
        let new = Domain::new(plane(0.0), false, vec![lp.clone()]);
        same(
            &Domain::sampled(plane(0.0), false, vec![lp.clone()], &sampler),
            &new,
        );
        same(
            &Domain::sampled(plane(0.0), false, vec![lp.clone()], &sampler),
            &new,
        );
        let back: Vec<Trim> = lp.iter().rev().map(Trim::reversed).collect();
        same(
            &Domain::sampled(plane(0.0), true, vec![back.clone()], &sampler),
            &Domain::new(plane(0.0), true, vec![back]),
        );
        same(
            &Domain::sampled(plane(1.0), false, vec![lp.clone()], &sampler),
            &Domain::new(plane(1.0), false, vec![lp]),
        );
    }

    /// The sampler finds a surface of any kind by its key: a copy of an extrusion is the surface
    /// kept, and an extrusion of a moved curve, or along another direction, is a surface of its
    /// own, each in a bucket of its own.
    #[test]
    fn the_sampler_tells_surfaces_of_any_kind_apart_by_key() {
        use crate::geom::{Circle, Extrusion};
        let extrusion = |x: f64, dir: Vec3| {
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::Circle(Circle {
                    frame: Frame::new(Vec3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                    radius: 2.0,
                }),
                dir,
            }))
        };
        let sampler = Sampler::default();
        let a = sampler.surface(&extrusion(0.0, Vec3::Z));
        assert!(Rc::ptr_eq(&a, &sampler.surface(&extrusion(0.0, Vec3::Z))));
        let b = sampler.surface(&extrusion(1.0, Vec3::Z));
        let c = sampler.surface(&extrusion(0.0, Vec3::new(0.0, 0.6, 0.8)));
        assert!(!Rc::ptr_eq(&a, &b) && !Rc::ptr_eq(&a, &c) && !Rc::ptr_eq(&b, &c));
        let buckets = sampler.surfaces.borrow();
        assert_eq!(buckets.len(), 3);
        assert!(buckets.values().all(|k| k.len() == 1));
    }

    #[test]
    fn a_lobed_outline_in_one_trim_holds_points_a_hair_inside_it() {
        // A cycloid disc's cap: its outline, r = 30 + 3·cos 9θ, one closed spline and one trim.
        // A few chords across all nine lobes can sit near the outline at their middles while the
        // lobes either side swing past a point. Points 0.02 mm either side of the outline, all the
        // way round, must be inside and outside.
        let r = |a: f64| 30.0 + 3.0 * (9.0 * a).cos();
        let pts: Vec<Vec3> = (0..360)
            .map(|i| {
                let a = TAU * i as f64 / 360.0;
                Vec3::new(r(a) * a.cos(), r(a) * a.sin(), 0.0)
            })
            .collect();
        let spline = crate::geom::BSpline::interpolate_periodic(&pts).unwrap();
        let (t0, t1) = spline.domain();
        let curve = Curve::BSpline(spline);
        let start = curve.eval(t0);
        let uv0 = Vec2::new(start.x, start.y);
        let trim = Trim {
            piece: 0,
            forward: true,
            curve: Some(Rc::new(curve)),
            pole: Vec3::ZERO,
            t0,
            t1,
            map: UvMap::Projected,
            uv0,
            uv1: uv0,
            v0: 0,
            v1: 0,
        };
        let plane = Surface::Plane(crate::geom::Plane {
            frame: Frame::WORLD,
        });
        let dom = Domain::new(plane, false, vec![vec![trim]]);
        for i in 0..360 {
            let a = TAU * (i as f64 + 0.37) / 360.0;
            // The outline's normal at `a`, from its tangent.
            let (x, y) = (r(a) * a.cos(), r(a) * a.sin());
            let dr = -27.0 * (9.0 * a).sin();
            let t = Vec2::new(dr * a.cos() - r(a) * a.sin(), dr * a.sin() + r(a) * a.cos());
            let n = Vec2::new(t.y, -t.x) * (1.0 / t.norm());
            let near = |off: f64| Vec3::new(x + n.x * off, y + n.y * off, 0.0);
            assert!(
                matches!(dom.locate(near(-0.02)), Where::Inside(_)),
                "inside at {a}"
            );
            assert_eq!(dom.locate(near(0.02)), Where::Outside, "outside at {a}");
        }
    }
    #[test]
    fn a_disc_found_clear_of_a_lobed_outline_holds_one_answer_and_reaches_no_trim() {
        // The cycloid disc's outline again, r = 30 + 3·cos 9θ. A point off it along its normal
        // by `off` is that near it at most, so the disc found clear about the point is no wider;
        // every point round the disc's rim has the point's own answer; and well off the outline
        // the disc is wide enough to be of use.
        let r = |a: f64| 30.0 + 3.0 * (9.0 * a).cos();
        let pts: Vec<Vec3> = (0..360)
            .map(|i| {
                let a = TAU * i as f64 / 360.0;
                Vec3::new(r(a) * a.cos(), r(a) * a.sin(), 0.0)
            })
            .collect();
        let spline = crate::geom::BSpline::interpolate_periodic(&pts).unwrap();
        let (t0, t1) = spline.domain();
        let curve = Curve::BSpline(spline);
        let start = curve.eval(t0);
        let uv0 = Vec2::new(start.x, start.y);
        let trim = Trim {
            piece: 0,
            forward: true,
            curve: Some(Rc::new(curve)),
            pole: Vec3::ZERO,
            t0,
            t1,
            map: UvMap::Projected,
            uv0,
            uv1: uv0,
            v0: 0,
            v1: 0,
        };
        let plane = Surface::Plane(crate::geom::Plane {
            frame: Frame::WORLD,
        });
        let dom = Domain::new(plane, false, vec![vec![trim]]);
        let mut wide = 0;
        for i in 0..90 {
            let a = TAU * (i as f64 + 0.37) / 90.0;
            let (x, y) = (r(a) * a.cos(), r(a) * a.sin());
            let dr = -27.0 * (9.0 * a).sin();
            let t = Vec2::new(dr * a.cos() - r(a) * a.sin(), dr * a.sin() + r(a) * a.cos());
            let n = Vec2::new(t.y, -t.x) * (1.0 / t.norm());
            for off in [-3.0, -0.5, -0.05, 0.05, 0.5] {
                let p = Vec3::new(x + n.x * off, y + n.y * off, 0.0);
                let (within, uv, radius) = dom.within_clear(p);
                assert_eq!(within, dom.locate(p) != Where::Outside, "at {a}, {off}");
                assert_eq!(within, off < 0.0, "at {a}, {off}");
                assert!(radius <= off.abs(), "a disc of {radius} at {a}, {off}");
                wide += usize::from(radius >= 0.2 * off.abs());
                for k in 0..8 {
                    let b = TAU * k as f64 / 8.0;
                    let q = uv + Vec2::new(b.cos(), b.sin()) * (0.999 * radius);
                    let there = dom.locate(Vec3::new(q.x, q.y, 0.0)) != Where::Outside;
                    assert_eq!(there, within, "on the rim at {a}, {off}, {b}");
                }
            }
        }
        assert!(
            wide >= 400,
            "{wide} of 450 discs a fifth of the way to the outline"
        );
    }
}
