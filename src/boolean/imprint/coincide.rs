//! Whether a contact face lies on its mate's surface, proven rather than sampled.
//!
//! Three ways, tried in turn:
//!
//! - A face of a surface of revolution on one about the same axis, or of an extrusion on one
//!   swept along the same direction, is compared through its profile alone ([`sweep`]): by the
//!   profiles' control points where both are one spline, else by a bound over the face's
//!   profile where the mate's is a line or a circle.
//! - Where both surfaces have exact spline forms ([`form::Spline`]: splines, extrusions,
//!   surfaces of revolution and ruled surfaces) that may be one surface written with other
//!   parameters (shifted or scaled, reversed, u and v swapped, other knots), both are cut into
//!   Bézier patches at the knots of either over the face's window and each pair of patches is
//!   compared by its control points ([`same_spline`]). This is exact and costs a few knot
//!   insertions.
//! - Otherwise, where the mate is a plane, a sphere, a cylinder, a cone or a torus, the face's
//!   own Bézier patches are halved until each is proven within the tolerance of it by a bound
//!   over the whole patch ([`bound::Bound`]), set aside as clear of the face, or has its middle,
//!   in the face, off it; a fixed amount of work bounds the search ([`certify`]). Against any
//!   other mate this can only find a point off it.
//!
//! None accepts on samples: a sample can only prove two surfaces apart.

mod bound;
mod form;
mod sweep;

use super::super::domain::{Domain, Trim, UvMap, segment_distance};
use crate::{
    Result,
    ctx::Ctx,
    geom::{Bezier, Surface, bezier_runs},
    math::{Point3, Vec2, Vec3},
    tol,
};
use bound::Bound;
use form::{Form, Spline};
use std::f64::consts::TAU;

/// Homogeneous coordinates: the point times the weight, then the weight.
type H = [f64; 4];

/// What [`lies_on`] proved of a face and a surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Verdict {
    /// Every point of the face lies within [`tol::LINEAR`] of the surface.
    On,
    /// The face's point at these parameters, inside the face, lies farther than that from it.
    Off(Vec2),
    /// Neither, within the work allowed.
    Open,
}

/// Parameter `i` of `v`: 0 for u, 1 for v.
fn get(v: Vec2, i: usize) -> f64 {
    if i == 0 { v.x } else { v.y }
}

/// How near a point a surface's or a curve's foot of it is looked for when a map is fitted.
fn tol_of(p: Point3) -> f64 {
    1e-6 * (1.0 + p.max_abs())
}

/// Parameters of a closed curve or surface, `period` apart where they meet, moved by whole
/// periods onto one stretch shorter than a period where they fit on one: the circle of
/// parameters cut at the widest gap between them.
fn unwrap(values: &mut [f64], period: Option<f64>) {
    let Some(p) = period.filter(|p| *p > 0.0 && p.is_finite()) else {
        return;
    };
    let mut on: Vec<f64> = values.iter().map(|v| v.rem_euclid(p)).collect();
    on.sort_by(f64::total_cmp);
    let Some(&last) = on.last() else {
        return;
    };
    // The widest gap, and the value just past it, where the stretch starts.
    let (mut gap, mut start) = (on[0] + p - last, on[0]);
    for w in on.windows(2) {
        if w[1] - w[0] > gap {
            gap = w[1] - w[0];
            start = w[1];
        }
    }
    for v in values.iter_mut() {
        let k = ((*v - start) / p).floor();
        *v -= k * p;
    }
}

/// How many patches [`certify`] looks at before it gives up.
const CAP: usize = 1 << 13;

/// Parameters within this share of a window's width are taken as one, where one of them is a
/// knot: a knot of one surface carried onto the other by a fitted map lands this near its twin.
const SNAP: f64 = 1e-9;

/// A face as [`lies_on`] reads it: its surface and trims, and its [`Domain`], built only where
/// the trims alone do not answer.
pub(super) struct Face<'a> {
    surface: &'a Surface,
    reversed: bool,
    loops: &'a [Vec<Trim>],
    dom: std::cell::OnceCell<Domain>,
    guards: std::cell::OnceCell<Vec<Guard>>,
}

/// An outline in the parameter plane: a box that holds it, and points of it to fit a map by.
struct Outline {
    lo: Vec2,
    hi: Vec2,
    /// The box of the trims' own points: the face's boundary passes through these, so they lie
    /// in the surface's domain. `lo`, `hi` may reach past it by the bands guarding curved trims.
    core: (Vec2, Vec2),
    points: Vec<Vec2>,
}

impl<'a> Face<'a> {
    pub(super) fn new(surface: &'a Surface, reversed: bool, loops: &'a [Vec<Trim>]) -> Face<'a> {
        Face {
            surface,
            reversed,
            loops,
            dom: std::cell::OnceCell::new(),
            guards: std::cell::OnceCell::new(),
        }
    }

    /// Where the face's boundary may run in its parameters ([`guards`]).
    fn guards(&self) -> &[Guard] {
        self.guards.get_or_init(|| guards(self.dom()))
    }

    pub(super) fn dom(&self) -> &Domain {
        self.dom
            .get_or_init(|| Domain::new(self.surface.clone(), self.reversed, self.loops.to_vec()))
    }

    /// The outline's box and points on it. Where every trim runs straight in the parameter
    /// plane, or along a spline there, the box is exact and the points are the vertices;
    /// otherwise the box is that of the [`guards`] of its boundary and the points come from the
    /// domain's polylines.
    fn outline(&self) -> Outline {
        let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = -lo;
        let mut add = |p: Vec2| {
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        };
        let mut vertices = Vec::new();
        let mut plain = true;
        for tr in self.loops.iter().flatten() {
            add(tr.uv0);
            add(tr.uv1);
            vertices.push(tr.uv0);
            match &tr.map {
                UvMap::Affine { .. } => {}
                UvMap::Spline(sp) => {
                    let bb = sp.bbox(tr.t0.min(tr.t1), tr.t0.max(tr.t1));
                    add(Vec2::new(bb.min.x, bb.min.y));
                    add(Vec2::new(bb.max.x, bb.max.y));
                }
                UvMap::Projected => plain = false,
            }
        }
        let corners = extremes(&vertices);
        if plain && corners.len() >= 3 {
            return Outline {
                lo,
                hi,
                core: (lo, hi),
                points: corners,
            };
        }
        let dom = self.dom();
        let samples: Vec<Vec2> = dom.samples().iter().flatten().flatten().copied().collect();
        let (mut lo, mut hi) = (dom.lo, dom.hi);
        for g in self.guards() {
            let (a, b) = g.reach();
            lo = Vec2::new(lo.x.min(a.x), lo.y.min(a.y));
            hi = Vec2::new(hi.x.max(b.x), hi.y.max(b.y));
        }
        Outline {
            lo,
            hi,
            core: (dom.lo, dom.hi),
            points: extremes(&samples),
        }
    }
}

/// The points of `pts` farthest out along u, v and the two diagonals, each once.
fn extremes(pts: &[Vec2]) -> Vec<Vec2> {
    let pick = |key: &dyn Fn(Vec2) -> f64| {
        pts.iter()
            .copied()
            .min_by(|&p, &q| key(p).total_cmp(&key(q)))
    };
    let mut out: Vec<Vec2> = Vec::new();
    for p in [
        pick(&|p| p.x),
        pick(&|p| -p.x),
        pick(&|p| p.y),
        pick(&|p| -p.y),
        pick(&|p| p.x + p.y),
        pick(&|p| p.x - p.y),
        pick(&|p| -p.x - p.y),
        pick(&|p| p.y - p.x),
    ]
    .into_iter()
    .flatten()
    {
        if !out.iter().any(|q| q.x == p.x && q.y == p.y) {
            out.push(p);
        }
    }
    out
}

/// Whether `face` lies on `b`.
pub(super) fn lies_on(ctx: &Ctx, face: &Face, b: &Surface) -> Result<Verdict> {
    let outline = face.outline();
    let Some(window) = window(face.surface, &outline) else {
        return Ok(Verdict::Open);
    };
    if sweep::swept(face.surface, &outline, window, b)
        || same_spline(face.surface, &outline, window, b)
    {
        return Ok(Verdict::On);
    }
    certify(ctx, face, window, b)
}

/// The face's parameter box, grown by a hair, and cut to its surface's domain, where the surface
/// has a spline form.
fn window(surface: &Surface, outline: &Outline) -> Option<(Vec2, Vec2)> {
    let (lo, hi) = (outline.lo, outline.hi);
    if !(lo.x <= hi.x && lo.y <= hi.y) {
        return None;
    }
    let pad = (hi - lo) * 1e-12;
    let grown = (lo - pad, hi + pad);
    let s = Spline::of(surface, grown)?;
    let (u, v) = (s.domain(0), s.domain(1));
    let clamped = (
        Vec2::new(grown.0.x.max(u.0), grown.0.y.max(v.0)),
        Vec2::new(grown.1.x.min(u.1), grown.1.y.min(v.1)),
    );
    // The face lies in its surface's domain, to the rounding of its polylines; the bands
    // guarding curved trims may reach past the domain, and are clipped to it.
    let slack = |a: (f64, f64)| SNAP * (a.1 - a.0).abs().max(1.0);
    let (clo, chi) = outline.core;
    (clo.x >= u.0 - slack(u)
        && chi.x <= u.1 + slack(u)
        && clo.y >= v.0 - slack(v)
        && chi.y <= v.1 + slack(v)
        && clamped.0.x < clamped.1.x
        && clamped.0.y < clamped.1.y)
        .then_some(clamped)
}

/// An affine map of one parameter onto another: `b = off + scale·a`.
#[derive(Clone, Copy, Debug)]
struct Affine {
    off: f64,
    scale: f64,
}

impl Affine {
    const SAME: Affine = Affine {
        off: 0.0,
        scale: 1.0,
    };

    fn b_of(self, a: f64) -> f64 {
        if self.scale == 1.0 && self.off == 0.0 {
            a
        } else {
            self.off + self.scale * a
        }
    }

    fn a_of(self, b: f64) -> f64 {
        if self.scale == 1.0 && self.off == 0.0 {
            b
        } else {
            (b - self.off) / self.scale
        }
    }

    /// The map that best carries the first of each pair to the second, by least squares, the
    /// second moved by whole periods where it has `period`; a scale within a millionth of ±1
    /// taken as ±1 where `turns` (an angle onto an angle).
    fn fit(pairs: &[(f64, f64)], period: Option<f64>, turns: bool) -> Option<Affine> {
        if pairs.len() < 2 {
            return None;
        }
        let mut second: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        unwrap(&mut second, period);
        let pairs: Vec<(f64, f64)> = pairs.iter().zip(second).map(|(p, b)| (p.0, b)).collect();
        let pairs = &pairs[..];
        let n = pairs.len() as f64;
        let ca = pairs.iter().map(|p| p.0).sum::<f64>() / n;
        let cb = pairs.iter().map(|p| p.1).sum::<f64>() / n;
        let (mut sxx, mut sxy) = (0.0, 0.0);
        for &(a, b) in pairs {
            sxx += (a - ca) * (a - ca);
            sxy += (a - ca) * (b - cb);
        }
        let mut scale = sxy / sxx;
        if !(scale.is_finite() && scale != 0.0) {
            return None;
        }
        if turns && (scale.abs() - 1.0).abs() <= 1e-6 {
            scale = scale.signum();
        }
        let off = pairs.iter().map(|&(a, b)| b - scale * a).sum::<f64>() / n;
        Some(Affine { off, scale })
    }
}

/// How `b`'s parameters follow `a`'s: for each of `a`'s, the one of `b`'s it gives and the map
/// onto it.
#[derive(Clone, Copy, Debug)]
struct Map {
    ax: [(usize, Affine); 2],
}

impl Map {
    const SAME: Map = Map {
        ax: [(0, Affine::SAME), (1, Affine::SAME)],
    };

    fn b_of(self, i: usize, a: f64) -> f64 {
        self.ax[i].1.b_of(a)
    }

    fn a_of(self, i: usize, b: f64) -> f64 {
        self.ax[i].1.a_of(b)
    }

    fn rising(self, i: usize) -> bool {
        self.ax[i].1.scale > 0.0
    }
}

/// The affine map from the face's parameters to `b`'s that puts its points on `b`, where one
/// fits: its own parameters where they do, and otherwise a fit to the feet on `b` of the points
/// of its outline; a scale near ±1 is taken as ±1 along each of `turns`. Only a guess:
/// [`same_spline`] proves what it finds.
fn fit(a: &Surface, outline: &Outline, b: &Surface, turns: [bool; 2]) -> Option<Map> {
    let uvs = &outline.points;
    let near = |p: Point3, q: Point3| p.dist(q) <= tol_of(p);
    let points: Vec<(Vec2, Point3)> = uvs.iter().map(|&uv| (uv, a.eval(uv.x, uv.y))).collect();
    if points.iter().all(|&(uv, p)| near(p, b.eval(uv.x, uv.y))) {
        return Some(Map::SAME);
    }
    let mut pairs: Vec<(Vec2, Vec2)> = points
        .iter()
        .filter_map(|&(uv, p)| {
            let q = b.point_within(p, tol_of(p))?;
            near(p, b.eval(q.x, q.y)).then_some((uv, q))
        })
        .collect();
    if pairs.len() < 3 {
        return None;
    }
    let mut us: Vec<f64> = pairs.iter().map(|p| p.1.x).collect();
    let mut vs: Vec<f64> = pairs.iter().map(|p| p.1.y).collect();
    unwrap(&mut us, b.u_period());
    unwrap(&mut vs, b.v_period());
    for (k, pair) in pairs.iter_mut().enumerate() {
        pair.1 = Vec2::new(us[k], vs[k]);
    }
    // Least squares for b = M a + t, one row of M at a time, by the normal equations about the
    // centroid.
    let n = pairs.len() as f64;
    let ca = pairs.iter().fold(Vec2::ZERO, |s, p| s + p.0) * (1.0 / n);
    let cb = pairs.iter().fold(Vec2::ZERO, |s, p| s + p.1) * (1.0 / n);
    let (mut sxx, mut sxy, mut syy) = (0.0, 0.0, 0.0);
    let mut sb = [[0.0; 2]; 2];
    for &(pa, pb) in &pairs {
        let (x, y) = (pa.x - ca.x, pa.y - ca.y);
        sxx += x * x;
        sxy += x * y;
        syy += y * y;
        for (j, d) in [pb.x - cb.x, pb.y - cb.y].into_iter().enumerate() {
            sb[j][0] += x * d;
            sb[j][1] += y * d;
        }
    }
    let det = sxx * syy - sxy * sxy;
    if det.is_nan() || det.abs() <= 1e-24 * (sxx * syy).max(f64::MIN_POSITIVE) {
        return None;
    }
    let m: [[f64; 2]; 2] = std::array::from_fn(|j| {
        [
            (sb[j][0] * syy - sb[j][1] * sxy) / det,
            (sb[j][1] * sxx - sb[j][0] * sxy) / det,
        ]
    });
    let swap = m[0][1].abs() + m[1][0].abs() > m[0][0].abs() + m[1][1].abs();
    let mut ax = [(0, Affine::SAME); 2];
    for (i, slot) in ax.iter_mut().enumerate() {
        let j = if swap { 1 - i } else { i };
        let mut scale = m[j][i];
        if !(scale.is_finite() && scale != 0.0) {
            return None;
        }
        if turns[i] && (scale.abs() - 1.0).abs() <= 1e-6 {
            scale = scale.signum();
        }
        let off = pairs
            .iter()
            .map(|&(pa, pb)| get(pb, j) - scale * get(pa, i))
            .sum::<f64>()
            / n;
        *slot = (j, Affine { off, scale });
    }
    Some(Map { ax })
}

/// One parameter of a spline: its degree and knots.
#[derive(Clone, Copy)]
struct Axis<'a> {
    deg: usize,
    knots: &'a [f64],
}

impl Axis<'_> {
    fn of_spline(s: &Spline, i: usize) -> Axis<'_> {
        Axis {
            deg: s.deg[i],
            knots: &s.knots[i],
        }
    }

    fn of_form(f: &Form) -> Axis<'_> {
        Axis {
            deg: f.deg,
            knots: &f.knots,
        }
    }

    fn domain(&self) -> (f64, f64) {
        (
            self.knots[self.deg],
            self.knots[self.knots.len() - 1 - self.deg],
        )
    }

    /// The knots strictly between `lo` and `hi`, each once.
    fn knots_inside(&self, lo: f64, hi: f64) -> Vec<f64> {
        let mut out: Vec<f64> = self
            .knots
            .iter()
            .copied()
            .filter(|&k| k > lo && k < hi)
            .collect();
        out.dedup();
        out
    }
}

/// One split of a window along one of `a`'s parameters and its twin along `b`'s, each marked
/// where it is a knot (or domain end) of its own surface.
#[derive(Clone, Copy, Debug)]
struct Split {
    a: f64,
    b: f64,
    a_own: bool,
    b_own: bool,
}

/// The splits along `a`'s parameter over `a_win`: its ends, `a`'s knots inside, and `b`'s knots
/// inside its image under `map`, each with its twin, merged where [`SNAP`] takes two as one.
/// `None` where they do not run the same order on both.
fn splits(sa: Axis, sb: Axis, map: Affine, a_win: (f64, f64)) -> Option<Vec<Split>> {
    let b_ends = (map.b_of(a_win.0), map.b_of(a_win.1));
    let b_win = (b_ends.0.min(b_ends.1), b_ends.0.max(b_ends.1));
    let snap_a = SNAP * (a_win.1 - a_win.0);
    let snap_b = SNAP * (b_win.1 - b_win.0);
    let mut own_a = sa.knots_inside(a_win.0 - snap_a, a_win.1 + snap_a);
    own_a.extend([sa.domain().0, sa.domain().1]);
    let mut own_b = sb.knots_inside(b_win.0 - snap_b, b_win.1 + snap_b);
    own_b.extend([sb.domain().0, sb.domain().1]);
    let nearest = |x: f64, own: &[f64], snap: f64| {
        own.iter()
            .copied()
            .filter(|&k| (k - x).abs() <= snap)
            .min_by(|p, q| (p - x).abs().total_cmp(&(q - x).abs()))
    };
    let mut all: Vec<Split> = Vec::new();
    let mut add = |a: f64, b: f64, a_own: bool, b_own: bool| {
        let (a, a_own) = match nearest(a, &own_a, snap_a) {
            Some(k) if !a_own => (k, true),
            _ => (a, a_own),
        };
        let (b, b_own) = match nearest(b, &own_b, snap_b) {
            Some(k) if !b_own => (k, true),
            _ => (b, b_own),
        };
        all.push(Split { a, b, a_own, b_own });
    };
    add(a_win.0, b_ends.0, false, false);
    add(a_win.1, b_ends.1, false, false);
    for k in sa.knots_inside(a_win.0, a_win.1) {
        add(k, map.b_of(k), true, false);
    }
    for k in sb.knots_inside(b_win.0, b_win.1) {
        add(map.a_of(k), k, false, true);
    }
    all.sort_by(|p, q| p.a.total_cmp(&q.a));
    let mut out: Vec<Split> = Vec::with_capacity(all.len());
    for s in all {
        if let Some(last) = out.last_mut()
            && (last.a == s.a || last.b == s.b)
        {
            // One split seen from both sides: keep each surface's own value.
            if (last.a_own && s.a_own && last.a != s.a) || (last.b_own && s.b_own && last.b != s.b)
            {
                return None;
            }
            if s.a_own {
                last.a = s.a;
                last.a_own = true;
            }
            if s.b_own {
                last.b = s.b;
                last.b_own = true;
            }
            continue;
        }
        out.push(s);
    }
    let rising = map.scale > 0.0;
    let ordered = out.windows(2).all(|w| {
        w[0].a < w[1].a
            && if rising {
                w[0].b < w[1].b
            } else {
                w[0].b > w[1].b
            }
    });
    let (da, db) = (sa.domain(), sb.domain());
    let inside = out
        .iter()
        .all(|s| s.a >= da.0 && s.a <= da.1 && s.b >= db.0 && s.b <= db.1);
    (ordered && inside && out.len() >= 2).then_some(out)
}

/// The values of `splits` on `a`'s side, or on `b`'s, rising.
fn cuts(s: &[Split], on_a: bool) -> Vec<f64> {
    let mut v: Vec<f64> = s.iter().map(|s| if on_a { s.a } else { s.b }).collect();
    v.sort_by(f64::total_cmp);
    v
}

/// Whether two arc parameters, or two others, may be compared knot to knot.
fn same_kind(a: Option<f64>, b: Option<f64>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(x), Some(y)) => (x - y).abs() <= 1e-12 * x.abs().max(y.abs()),
        _ => false,
    }
}

/// The box of `b`'s parameters that `map` carries `a`'s `window` onto.
fn image(map: Map, window: (Vec2, Vec2)) -> (Vec2, Vec2) {
    let mut lo = [0.0; 2];
    let mut hi = [0.0; 2];
    for i in 0..2 {
        let j = map.ax[i].0;
        let (p, q) = (map.b_of(i, get(window.0, i)), map.b_of(i, get(window.1, i)));
        lo[j] = p.min(q);
        hi[j] = p.max(q);
    }
    (Vec2::new(lo[0], lo[1]), Vec2::new(hi[0], hi[1]))
}

/// `a`'s spline form over `window` and `b`'s over its image under the map, to be compared knot
/// to knot ([`same_kind`]), for a face whose own range in `a`'s parameters is `own`. Where they cannot be along one parameter because one is a surface of
/// revolution with its turn written as arcs and the other a spline of degree two there, as a
/// revolved face written as a spline surface is, the turn is written anew with one arc between
/// each two of the spline's knots ([`Spline::turned`]) over the whole spans that hold the face,
/// and the map along it fitted to the angles of those knots on the turn. The patches then prove
/// whether the spline's spans are those arcs. `None` where neither holds.
fn alike(
    a: &Surface,
    own: (Vec2, Vec2),
    b: &Surface,
    (sa, sb, mut map, mut window): (Spline, Spline, Map, (Vec2, Vec2)),
) -> Option<(Spline, Spline, Map, (Vec2, Vec2))> {
    let unlike: Vec<usize> = (0..2)
        .filter(|&i| !same_kind(sa.arc[i], sb.arc[map.ax[i].0]))
        .collect();
    let &[i] = &unlike[..] else {
        return unlike.is_empty().then_some((sa, sb, map, window));
    };
    let j = map.ax[i].0;
    let turn = |s: &Surface, sp: &Spline, k: usize| {
        matches!(s, Surface::Revolution(_)) && k == 0 && sp.arc[0] == Some(1.0)
    };
    let spline = |sp: &Spline, k: usize| sp.arc[k].is_none() && sp.deg[k] == 2;
    // The face's own range along `i`, and the middle of its other parameter.
    let (lo, hi) = (get(own.0, i), get(own.1, i));
    let slack = SNAP * (get(window.1, i) - get(window.0, i));
    let mid = 0.5 * (get(own.0, 1 - i) + get(own.1, 1 - i));
    let set = |w: &mut (Vec2, Vec2), lo: f64, hi: f64| {
        if i == 0 {
            (w.0.x, w.1.x) = (lo, hi);
        } else {
            (w.0.y, w.1.y) = (lo, hi);
        }
    };
    if turn(a, &sa, i) && spline(&sb, j) {
        let pairs = knot_angles(a, b, &sb, j, map.b_of(1 - i, mid), |t| map.a_of(i, t))?;
        map.ax[i].1 = Affine::fit(&pairs, None, false)?;
        let mut angles: Vec<f64> = pairs.iter().map(|&(_, t)| map.a_of(i, t)).collect();
        angles.sort_by(f64::total_cmp);
        let breaks = covering(&angles, lo + slack, hi - slack)?;
        set(&mut window, breaks[0], breaks[breaks.len() - 1]);
        let sa = Spline::turned(a, breaks, (window.0.y, window.1.y))?;
        let sb = Spline::of(b, image(map, window))?;
        Some((sa, sb, map, window))
    } else if turn(b, &sb, j) && spline(&sa, i) {
        let pairs = knot_angles(b, a, &sa, i, mid, |t| map.b_of(i, t))?;
        let flipped: Vec<(f64, f64)> = pairs.iter().map(|&(angle, t)| (t, angle)).collect();
        map.ax[i].1 = Affine::fit(&flipped, None, false)?;
        let mut knots: Vec<f64> = pairs.iter().map(|&(_, t)| t).collect();
        knots.sort_by(f64::total_cmp);
        let spans = covering(&knots, lo + slack, hi - slack)?;
        set(&mut window, spans[0], spans[spans.len() - 1]);
        let mut breaks: Vec<f64> = spans.iter().map(|&t| map.b_of(i, t)).collect();
        breaks.sort_by(f64::total_cmp);
        let b_box = image(map, window);
        let sb = Spline::turned(b, &breaks, (b_box.0.y, b_box.1.y))?;
        let sa = Spline::of(a, window)?;
        Some((sa, sb, map, window))
    } else {
        None
    }
}

/// Each knot of `other`'s spline form `sp` along `k`, its other parameter at `across`, with the
/// angle of its point about the axis of the surface of revolution `rev`: `rev`'s own u at the
/// point's foot, moved by whole turns to the nearest to `guess` of the knot. `None` where a
/// point is not on `rev`.
fn knot_angles(
    rev: &Surface,
    other: &Surface,
    sp: &Spline,
    k: usize,
    across: f64,
    guess: impl Fn(f64) -> f64,
) -> Option<Vec<(f64, f64)>> {
    let (d0, d1) = sp.domain(k);
    let mut knots = vec![d0];
    knots.extend(sp.knots_inside(k, d0, d1));
    knots.push(d1);
    knots
        .into_iter()
        .map(|t| {
            let p = if k == 0 {
                other.eval(t, across)
            } else {
                other.eval(across, t)
            };
            let angle = rev.point_within(p, tol_of(p))?.x;
            Some((angle + TAU * ((guess(t) - angle) / TAU).round(), t))
        })
        .collect()
}

/// The run of `rising` from the last value at or below `lo` to the first at or above `hi`.
fn covering(rising: &[f64], lo: f64, hi: f64) -> Option<&[f64]> {
    let first = rising.iter().rposition(|&x| x <= lo)?;
    let last = rising.iter().position(|&x| x >= hi)?;
    (first < last).then(|| &rising[first..=last])
}

/// Whether the face lies on `b` because both are one spline surface over the face's window,
/// written perhaps with other knots and with parameters mapped affinely, reversed or swapped.
///
/// Both are cut into Bézier patches at the knots of either and at the window's ends, each by
/// knot insertion (W. Boehm, "Inserting new knots into B-spline curves", CAD 12, 1980; Piegl and
/// Tiller, §5.2), and the patches of `b` turned to `a`'s parameters and raised to `a`'s degrees
/// where theirs are lower (Piegl and Tiller, §5.5). A pair of patches over the same unit square
/// whose control points lie within `d` of each other, and whose weights are in ratios within
/// `1 + ρ` of one another, lie within `d + ρ·r` of each other at every parameter, `r` the
/// reach of `a`'s control points from their box's centre: both patches are convex combinations
/// of their control points by the Bernstein functions times the weights, and those two sets of
/// coefficients differ by `ρ` in all. The rounding of every step is added to `d` and `ρ`.
///
/// Along a turn written as arcs ([`form::arc_own`]) both are written over windows that are each
/// other's image, so their arcs meet at the same knots and run alike between them; where only
/// one is, the turn is written at the other's knots ([`alike`]).
fn same_spline(a: &Surface, outline: &Outline, window: (Vec2, Vec2), b: &Surface) -> bool {
    let Some(sa) = Spline::of(a, window) else {
        return false;
    };
    if !matches!(
        b,
        Surface::Nurbs(_) | Surface::Extrusion(_) | Surface::Revolution(_) | Surface::Ruled(_)
    ) {
        return false;
    }
    let Some(map) = fit(a, outline, b, sa.arc.map(|t| t == Some(1.0))) else {
        return false;
    };
    let Some(sb) = Spline::of(b, image(map, window)) else {
        return false;
    };
    // The face's own range: its outline's within the window, which `window` cuts to the
    // surface's domain. The bands guarding curved trims may reach past the domain, where the face
    // has no points.
    let own = (
        Vec2::new(outline.lo.x.max(window.0.x), outline.lo.y.max(window.0.y)),
        Vec2::new(outline.hi.x.min(window.1.x), outline.hi.y.min(window.1.y)),
    );
    let Some((sa, sb, mut map, window)) = alike(a, own, b, (sa, sb, map, window)) else {
        return false;
    };
    // Two rational spline surfaces may be one surface whose parameters follow each other by a
    // Möbius map rather than an affine one, as two rational arcs of one circle from other angles
    // do. The affine map is then taken through the ends of the face's range, the splits' twins
    // between them are moved to their feet, and each pair of patches is put in one standard form
    // before it is compared.
    let moebius = matches!(a, Surface::Nurbs(_))
        && matches!(b, Surface::Nurbs(_))
        && (!uniform(&sa.net) || !uniform(&sb.net));
    if moebius {
        map = through_ends(a, b, own, map);
    }
    // `b`'s window, cut to its domain, and `a`'s window cut to what that maps back from.
    let (b_lo, b_hi) = image(map, window);
    let mut a_win = [(0.0, 0.0); 2];
    for (i, w) in a_win.iter_mut().enumerate() {
        let j = map.ax[i].0;
        let (d0, d1) = sb.domain(j);
        let (p, q) = (
            map.a_of(i, get(b_lo, j).max(d0)),
            map.a_of(i, get(b_hi, j).min(d1)),
        );
        let (lo, hi) = (
            p.min(q).max(get(window.0, i)),
            p.max(q).min(get(window.1, i)),
        );
        // The face itself must lie inside what both surfaces cover.
        let (f0, f1) = (get(own.0, i), get(own.1, i));
        let slack = SNAP * (get(window.1, i) - get(window.0, i));
        if !(lo <= f0 + slack && hi >= f1 - slack && lo < hi) {
            return false;
        }
        *w = (lo, hi);
    }
    let split = |i: usize| {
        splits(
            Axis::of_spline(&sa, i),
            Axis::of_spline(&sb, map.ax[i].0),
            map.ax[i].1,
            a_win[i],
        )
    };
    let (Some(mut su), Some(mut sv)) = (split(0), split(1)) else {
        return false;
    };
    if moebius {
        for (i, splits) in [(0, &mut su), (1, &mut sv)] {
            let across = 0.5 * (a_win[1 - i].0 + a_win[1 - i].1);
            let domains = (sa.domain(i), sb.domain(map.ax[i].0));
            let held = (get(own.0, i), get(own.1, i));
            meet(a, b, map, i, across, domains, held, splits);
        }
    }
    let (Some((pa, steps_a)), Some((pb, steps_b))) =
        (sa.patches(&cuts(&su, true), &cuts(&sv, true)), {
            // `b`'s own splits by its own parameter.
            let mut by_b: [Vec<f64>; 2] = [Vec::new(), Vec::new()];
            by_b[map.ax[0].0] = cuts(&su, false);
            by_b[map.ax[1].0] = cuts(&sv, false);
            sb.patches(&by_b[0], &by_b[1])
        })
    else {
        return false;
    };
    let (nu, nv) = (su.len() - 1, sv.len() - 1);
    let b_runs = |j: usize| if map.ax[0].0 == j { nu } else { nv };
    let [bdu, bdv] = sb.deg;
    let (b_rows, b_cols) = (bdu + 1, bdv + 1);
    for iu in 0..nu {
        for iv in 0..nv {
            // The patch of `b` over the same piece, by `b`'s own run along each of its parameters.
            let idx =
                |i: usize, run: usize, n: usize| if map.rising(i) { run } else { n - 1 - run };
            let mut at = [0; 2];
            at[map.ax[0].0] = idx(0, iu, nu);
            at[map.ax[1].0] = idx(1, iv, nv);
            let bnet = &pb[at[0] * b_runs(1) + at[1]];
            // Turned to `a`'s parameters: `a`'s u along `b`'s parameter `map.ax[0].0`.
            let len = [sb.deg[map.ax[0].0] + 1, sb.deg[map.ax[1].0] + 1];
            let turned: Vec<H> = (0..len[0])
                .flat_map(|r| (0..len[1]).map(move |c| (r, c)))
                .map(|(r, c)| {
                    let k0 = if map.rising(0) { r } else { len[0] - 1 - r };
                    let k1 = if map.rising(1) { c } else { len[1] - 1 - c };
                    let mut k = [0; 2];
                    k[map.ax[0].0] = k0;
                    k[map.ax[1].0] = k1;
                    bnet[k[0] * b_cols + k[1]]
                })
                .collect();
            debug_assert_eq!(turned.len(), b_rows * b_cols);
            let anet = &pa[iu * nv + iv];
            let shape = [sa.deg[0] + 1, sa.deg[1] + 1];
            let (anet, ra) = raised(anet.clone(), shape, len);
            let (bnet, rb) = raised(turned, len, shape);
            let mut steps = steps_a.max(steps_b) + ra.max(rb);
            let (anet, bnet) = if moebius {
                let full = [shape[0].max(len[0]), shape[1].max(len[1])];
                steps += STANDARD_STEPS;
                (standard(anet, full), standard(bnet, full))
            } else {
                (anet, bnet)
            };
            let d = gap(&anet, &bnet, steps);
            if d.is_nan() || d > tol::LINEAR {
                return false;
            }
        }
    }
    true
}

/// Whether every weight of `net` is its first: a polynomial net, or one scaled as a whole.
fn uniform(net: &[H]) -> bool {
    net.iter().all(|h| h[3] == net[0][3])
}

/// `x` along parameter `i` and `y` along the other, as parameters.
fn along(i: usize, x: f64, y: f64) -> Vec2 {
    if i == 0 {
        Vec2::new(x, y)
    } else {
        Vec2::new(y, x)
    }
}

/// The period of `s` along parameter `i`, if it is closed that way.
fn period(s: &Surface, i: usize) -> Option<f64> {
    if i == 0 { s.u_period() } else { s.v_period() }
}

/// `x` moved by whole periods to the nearest to `guess`.
fn nearest_turn(x: f64, guess: f64, period: Option<f64>) -> f64 {
    period.map_or(x, |p| x + p * ((guess - x) / p).round())
}

/// The parameters of the foot of `p` on `s`, searched for from `hint`, where it lies within
/// [`tol_of`] of `p`.
fn foot_near(s: &Surface, p: Point3, hint: Vec2) -> Option<Vec2> {
    let (uv, q, _) = s.project_near_at(p, hint);
    (p.dist(q) <= tol_of(p)).then_some(uv)
}

/// `map` with each parameter's affine map taken through the ends of the face's range `own`, at the
/// middle of the other parameter, and their feet on `b`. Fitted to all the points of an outline
/// where the parameters do not follow each other by an affine map, it misses those ends, and can
/// carry the end of a face that reaches the end of `b` past it. A parameter is left as it was where
/// a foot is not found or the two would turn it round.
fn through_ends(a: &Surface, b: &Surface, own: (Vec2, Vec2), map: Map) -> Map {
    let mut out = map;
    for i in 0..2 {
        let (j, fitted) = map.ax[i];
        let across = 0.5 * (get(own.0, 1 - i) + get(own.1, 1 - i));
        let foot = |x: f64| {
            let at = along(i, x, across);
            let hint = along(j, fitted.b_of(x), map.b_of(1 - i, across));
            let uv = foot_near(b, a.eval(at.x, at.y), hint)?;
            Some(nearest_turn(get(uv, j), fitted.b_of(x), period(b, j)))
        };
        let (lo, hi) = (get(own.0, i), get(own.1, i));
        let (Some(p), Some(q)) = (foot(lo), foot(hi)) else {
            continue;
        };
        let scale = (q - p) / (hi - lo);
        if scale.is_finite() && scale * fitted.scale > 0.0 {
            let off = p - scale * lo;
            out.ax[i].1 = Affine { off, scale };
        }
    }
    out
}

/// Moves each twin of `splits` along `a`'s parameter `i` that the map only guessed, one not a
/// knot or domain end of its own surface, to the foot on that surface of the other surface's
/// point at the split, the other parameter at `across` of `a`'s, held to the forms' `domains`:
/// where the two parameters do not follow each other by an affine map, each pair of patches
/// then begins and ends at the same points. The first and the last split keep the face's own range
/// `held` between them: a face that runs on past the end of `b` is then compared there too, and
/// not proven. Leaves the splits as they were where a foot is not found or they would leave their
/// order.
#[allow(clippy::too_many_arguments)]
fn meet(
    a: &Surface,
    b: &Surface,
    map: Map,
    i: usize,
    across: f64,
    (da, db): ((f64, f64), (f64, f64)),
    held: (f64, f64),
    splits: &mut [Split],
) {
    let j = map.ax[i].0;
    let b_across = map.b_of(1 - i, across);
    let mut moved = splits.to_vec();
    for s in &mut moved {
        if !s.b_own {
            let at = along(i, s.a, across);
            let Some(uv) = foot_near(b, a.eval(at.x, at.y), along(j, s.b, b_across)) else {
                return;
            };
            s.b = nearest_turn(get(uv, j), s.b, period(b, j)).clamp(db.0, db.1);
        } else if !s.a_own {
            let at = along(j, s.b, b_across);
            let Some(uv) = foot_near(a, b.eval(at.x, at.y), along(i, s.a, across)) else {
                return;
            };
            s.a = nearest_turn(get(uv, i), s.a, period(a, i)).clamp(da.0, da.1);
        }
    }
    if let Some(first) = moved.first_mut() {
        first.a = first.a.min(held.0);
    }
    if let Some(last) = moved.last_mut() {
        last.a = last.a.max(held.1);
    }
    let rising = map.rising(i);
    let ordered = moved.windows(2).all(|w| {
        w[0].a < w[1].a
            && if rising {
                w[0].b < w[1].b
            } else {
                w[0].b > w[1].b
            }
    });
    if ordered {
        splits.copy_from_slice(&moved);
    }
}

/// The rounded steps [`standard`] adds to a net: its factors, and the products by them.
const STANDARD_STEPS: usize = 2;

/// The rational Bézier patch `net`, `shape` control points along each parameter and rows along
/// the first, with each parameter moved by the Möbius map that keeps its ends and makes the
/// weights at three corners one: each homogeneous control point times `λ ρ^r σ^c` (Piegl and
/// Tiller, *The NURBS Book*, 2nd ed., §6.1). Such a map changes where a parameter lands on the
/// patch but not its points, so two patches of one surface whose parameters differ by such maps
/// come out the same, and [`gap`] can compare them. A net with a weight that is not positive is
/// left as it is, for [`gap`] to refuse.
fn standard(net: Vec<H>, shape: [usize; 2]) -> Vec<H> {
    let [rows, cols] = shape;
    let w = |r: usize, c: usize| net[r * cols + c][3];
    let (w00, wr, wc) = (w(0, 0), w(rows - 1, 0), w(0, cols - 1));
    if !(w00 > 0.0 && wr > 0.0 && wc > 0.0) {
        return net;
    }
    let ratio = |end: f64, n: usize| {
        if n > 1 {
            (w00 / end).powf(1.0 / (n - 1) as f64)
        } else {
            1.0
        }
    };
    let (rho, sigma) = (ratio(wr, rows), ratio(wc, cols));
    net.iter()
        .enumerate()
        .map(|(k, h)| {
            let f = rho.powi((k / cols) as i32) * sigma.powi((k % cols) as i32) / w00;
            h.map(|x| x * f)
        })
        .collect()
}

/// Whether the curve form `a` over `a_win`, which holds the face's own part `face`, lies within
/// `limit` of a curve whose form over a range of its parameter `b_form` gives, the two one
/// curve written perhaps with other knots and with its parameter mapped by `map`: as
/// [`same_spline`], along one parameter.
fn same_curve(
    a: &Form,
    a_win: (f64, f64),
    face: (f64, f64),
    b_form: impl Fn(f64, f64) -> Option<Form>,
    map: Affine,
    limit: f64,
) -> bool {
    let (p, q) = (map.b_of(a_win.0), map.b_of(a_win.1));
    let Some(fb) = b_form(p.min(q), p.max(q)) else {
        return false;
    };
    if !same_kind(a.arc, fb.arc) {
        return false;
    }
    let (d0, d1) = fb.domain();
    let (x, y) = (map.a_of(p.min(q).max(d0)), map.a_of(p.max(q).min(d1)));
    let win = (x.min(y).max(a_win.0), x.max(y).min(a_win.1));
    let slack = SNAP * (a_win.1 - a_win.0);
    if !(win.0 <= face.0 + slack && win.1 >= face.1 - slack && win.0 < win.1) {
        return false;
    }
    let Some(s) = splits(Axis::of_form(a), Axis::of_form(&fb), map, win) else {
        return false;
    };
    let (Some((ra, ka)), Some((rb, kb))) = (
        bezier_runs(a.deg, &a.knots, &a.net, &cuts(&s, true)),
        bezier_runs(fb.deg, &fb.knots, &fb.net, &cuts(&s, false)),
    ) else {
        return false;
    };
    let n = ra.len();
    for (k, x) in ra.into_iter().enumerate() {
        let mut y = rb[if map.scale > 0.0 { k } else { n - 1 - k }].clone();
        if map.scale < 0.0 {
            y.reverse();
        }
        let (x, sx) = raised(x, [a.deg + 1, 1], [fb.deg + 1, 1]);
        let (y, sy) = raised(y, [fb.deg + 1, 1], [a.deg + 1, 1]);
        let steps = (a.steps + ka).max(fb.steps + kb) + sx.max(sy);
        let d = gap(&x, &y, steps);
        if d.is_nan() || d > limit {
            return false;
        }
    }
    true
}

/// A Bézier net of `shape` control points along u and v, raised in degree along each to at least
/// `other`'s, and how many raisings it took (Piegl and Tiller, eq. 5.36).
fn raised(mut net: Vec<H>, shape: [usize; 2], other: [usize; 2]) -> (Vec<H>, usize) {
    let [mut rows, mut cols] = shape;
    let mut steps = 0;
    while rows < other[0] {
        let p = rows - 1;
        let mut out = vec![[0.0; 4]; (rows + 1) * cols];
        for c in 0..cols {
            for i in 0..=rows {
                let a = i as f64 / (p + 1) as f64;
                let prev = if i > 0 {
                    net[(i - 1) * cols + c]
                } else {
                    [0.0; 4]
                };
                let here = if i <= p { net[i * cols + c] } else { [0.0; 4] };
                out[i * cols + c] = std::array::from_fn(|k| a * prev[k] + (1.0 - a) * here[k]);
            }
        }
        net = out;
        rows += 1;
        steps += 1;
    }
    while cols < other[1] {
        let q = cols - 1;
        let mut out = vec![[0.0; 4]; rows * (cols + 1)];
        for r in 0..rows {
            for j in 0..=cols {
                let a = j as f64 / (q + 1) as f64;
                let prev = if j > 0 {
                    net[r * cols + j - 1]
                } else {
                    [0.0; 4]
                };
                let here = if j <= q { net[r * cols + j] } else { [0.0; 4] };
                out[r * (cols + 1) + j] =
                    std::array::from_fn(|k| a * prev[k] + (1.0 - a) * here[k]);
            }
        }
        net = out;
        cols += 1;
        steps += 1;
    }
    (net, steps)
}

/// A bound on how far apart two spline nets with the same basis lie at equal parameters, from
/// their homogeneous control points, each made from exact ones by at most `steps` rounded convex
/// combinations; infinite where they differ in shape or a weight is not positive. See
/// [`same_spline`].
pub(in crate::boolean) fn gap(a: &[H], b: &[H], steps: usize) -> f64 {
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    let eps = f64::EPSILON;
    let (mut big, mut w_big, mut w_min, mut p_max) = (0.0f64, 0.0f64, f64::INFINITY, 0.0f64);
    let (mut r_min, mut r_max, mut d) = (f64::INFINITY, 0.0f64, 0.0f64);
    let point = |h: &H| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
    let mut box_lo = Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut box_hi = -box_lo;
    for (x, y) in a.iter().zip(b) {
        if !(x[3] > 0.0 && y[3] > 0.0) {
            return f64::INFINITY;
        }
        for k in 0..3 {
            big = big.max(x[k].abs()).max(y[k].abs());
        }
        w_big = w_big.max(x[3]).max(y[3]);
        w_min = w_min.min(x[3]).min(y[3]);
        let r = x[3] / y[3];
        r_min = r_min.min(r);
        r_max = r_max.max(r);
        let (p, q) = (point(x), point(y));
        p_max = p_max.max(p.max_abs()).max(q.max_abs());
        d = d.max(p.dist(q));
        box_lo = Vec3::new(box_lo.x.min(p.x), box_lo.y.min(p.y), box_lo.z.min(p.z));
        box_hi = Vec3::new(box_hi.x.max(p.x), box_hi.y.max(p.y), box_hi.z.max(p.z));
    }
    let centre = (box_lo + box_hi) * 0.5;
    let reach = a.iter().map(|x| point(x).dist(centre)).fold(0.0, f64::max);
    // A rounded convex combination moves each component by a few units in the last place of
    // that component's largest value: a coordinate by `e_h`, a weight by `e_w`. A point is its
    // coordinates over its weight, so it moves by at most `(e_h + e_w |p|) / w`.
    let e_h = 8.0 * eps * big * (steps + 2) as f64;
    let e_w = 8.0 * eps * w_big * (steps + 2) as f64;
    let eta = e_w / w_min;
    if eta >= 0.25 {
        return f64::INFINITY;
    }
    let e_p = (e_h + e_w * p_max) / w_min + 4.0 * eps * p_max;
    let rho = r_max / r_min * ((1.0 + eta) / (1.0 - eta)).powi(2) - 1.0;
    let rho = rho.max(0.0) * (1.0 + 8.0 * eps);
    (d + 2.0 * e_p + rho * (reach + e_p) + 16.0 * eps * (d + reach + p_max)) * (1.0 + 8.0 * eps)
}

/// Where a face's boundary may run in its parameter plane.
enum Guard {
    /// Within this distance of the segment between the two points.
    Seg(Vec2, Vec2, f64),
    /// In this box.
    Box(Vec2, Vec2),
}

impl Guard {
    /// The box that holds the guard.
    fn reach(&self) -> (Vec2, Vec2) {
        match *self {
            Guard::Box(a, b) => (a, b),
            Guard::Seg(a, b, r) => (
                Vec2::new(a.x.min(b.x) - r, a.y.min(b.y) - r),
                Vec2::new(a.x.max(b.x) + r, a.y.max(b.y) + r),
            ),
        }
    }

    /// Whether the guard meets the box `lo..hi`.
    fn meets(&self, lo: Vec2, hi: Vec2) -> bool {
        match *self {
            Guard::Box(a, b) => a.x <= hi.x && b.x >= lo.x && a.y <= hi.y && b.y >= lo.y,
            Guard::Seg(a, b, r) => {
                // The segment clipped to the box grown by `r` (Liang and Barsky).
                let (lo, hi) = (lo - Vec2::new(r, r), hi + Vec2::new(r, r));
                let d = b - a;
                let (mut t0, mut t1) = (0.0f64, 1.0f64);
                for (p, q) in [
                    (-d.x, a.x - lo.x),
                    (d.x, hi.x - a.x),
                    (-d.y, a.y - lo.y),
                    (d.y, hi.y - a.y),
                ] {
                    if p == 0.0 {
                        if q < 0.0 {
                            return false;
                        }
                    } else {
                        let t = q / p;
                        if p < 0.0 {
                            t0 = t0.max(t);
                        } else {
                            t1 = t1.min(t);
                        }
                    }
                }
                t0 <= t1
            }
        }
    }
}

/// The guards of the face's boundary: a trim that runs straight in the parameter plane is its
/// own segment; one that runs along a spline there lies in the boxes of the control points of
/// its Bézier pieces, halved until small (the convex hull property); a trim projected onto the
/// surface lies about its polyline, each chord grown by four times how far its curve's middle
/// stands off it, chords halved until that middle is near the chord's ([`band`]). That last rests
/// on the sampling, as the face's own winding does.
fn guards(dom: &Domain) -> Vec<Guard> {
    let size = (dom.hi - dom.lo).norm();
    let mut out = Vec::new();
    for (tr, pl) in dom.trims().zip(dom.samples().iter().flatten()) {
        if let Some([a, b]) = straight(tr) {
            out.push(Guard::Seg(a, b, 0.0));
            continue;
        }
        if let UvMap::Spline(sp) = &tr.map
            && spline_guards(sp, tr, size, &mut out)
        {
            continue;
        }
        // The polyline's points are the trim's at even steps of its own parameter.
        let n = pl.len() - 1;
        for i in 0..n {
            let (ta, tb) = (
                tr.param(i as f64 / n as f64),
                tr.param((i + 1) as f64 / n as f64),
            );
            band(&dom.surface, tr, (ta, pl[i]), (tb, pl[i + 1]), 0, &mut out);
        }
    }
    out
}

/// A trim's two ends where it runs straight in the parameter plane.
fn straight(tr: &Trim) -> Option<[Vec2; 2]> {
    matches!(tr.map, UvMap::Affine { .. }).then_some([tr.uv0, tr.uv1])
}

/// The boxes holding a trim that runs along the spline `sp` of the parameter plane; `false`
/// where the spline's piece cannot be cut out.
fn spline_guards(sp: &crate::geom::BSpline, tr: &Trim, size: f64, out: &mut Vec<Guard>) -> bool {
    let (lo, hi) = (tr.t0.min(tr.t1), tr.t0.max(tr.t1));
    if sp.is_periodic() || lo >= hi || lo.is_nan() || hi.is_nan() {
        return false;
    }
    let p = sp.degree();
    let net: Vec<H> = sp
        .control_points()
        .iter()
        .map(|q| [q.x, q.y, q.z, 1.0])
        .collect();
    let (d0, d1) = sp.domain();
    if lo < d0 || hi > d1 {
        return false;
    }
    let mut cuts = vec![lo];
    cuts.extend(sp.knots().iter().copied().filter(|&k| k > lo && k < hi));
    cuts.push(hi);
    cuts.dedup();
    let Some((runs, _)) = bezier_runs(p, sp.knots(), &net, &cuts) else {
        return false;
    };
    let mut stack: Vec<(Bezier, u32)> = runs
        .into_iter()
        .map(|r| {
            let len = r.len();
            (
                Bezier::from_net(Vec2::ZERO, Vec2::new(1.0, 1.0), len, 1, r),
                0,
            )
        })
        .collect();
    while let Some((bz, depth)) = stack.pop() {
        let bb = bz.bbox();
        // Rounding of the cutting: a few units of the last place of the box's extent.
        let e = 64.0 * f64::EPSILON * (1.0 + bb.max.max_abs().max(bb.min.max_abs()));
        let (a, b) = (
            Vec2::new(bb.min.x - e, bb.min.y - e),
            Vec2::new(bb.max.x + e, bb.max.y + e),
        );
        if depth >= 6 || (b - a).norm() <= size / 64.0 {
            out.push(Guard::Box(a, b));
            continue;
        }
        let [x, y] = bz.halves(true);
        stack.push((x, depth + 1));
        stack.push((y, depth + 1));
    }
    true
}

/// The guard of one chord of a projected trim, from `a` at its parameter `ta` to `b` at `tb`:
/// halved where the trim's middle lies farther than an eighth of the chord's length from the
/// chord's middle. Once it lies nearer, its distance from the chord is nearly all of how far
/// the trim bulges off it (fifteen sixteenths of it at least, were the bulge a parabola), and
/// four times that holds the trim. How far the middle lies along the chord only says the trim's
/// parameter runs unevenly across it, as one face's arc projected onto another face's spline
/// does, and widens nothing; past the depth allowed, the whole distance is taken.
fn band(
    s: &Surface,
    tr: &Trim,
    (ta, a): (f64, Vec2),
    (tb, b): (f64, Vec2),
    depth: u32,
    out: &mut Vec<Guard>,
) {
    let tm = 0.5 * (ta + tb);
    let mid = (a + b) * 0.5;
    let m = tr.uv(s, tm, mid);
    let dev = m.dist(mid);
    if depth < 8 && dev * 8.0 > a.dist(b) && dev > 1e-15 * (1.0 + mid.norm()) {
        band(s, tr, (ta, a), (tm, m), depth + 1, out);
        band(s, tr, (tm, m), (tb, b), depth + 1, out);
        return;
    }
    let e = 64.0 * f64::EPSILON * (1.0 + mid.norm());
    let off = if dev * 8.0 > a.dist(b) {
        dev
    } else {
        segment_distance(m, a, b)
    };
    out.push(Guard::Seg(a, b, 4.0 * off + e));
}

/// Whether the face lies on `b`, by halving its Bézier patches over the window until each is
/// bounded within the tolerance of `b` ([`Bound`]), set aside as clear of the face, or has its
/// middle inside the face and off `b`; [`Verdict::Open`] once [`CAP`] patches have been looked at.
/// A patch is set aside where its middle lies outside the face and its box, in the surface's own
/// parameters, meets no [`guards`] of the face's boundary.
fn certify(ctx: &Ctx, face: &Face, window: (Vec2, Vec2), b: &Surface) -> Result<Verdict> {
    let dom = face.dom();
    let Some(sa) = Spline::of(&dom.surface, window) else {
        return Ok(Verdict::Open);
    };
    let cuts = |i: usize| {
        let mut v = vec![get(window.0, i)];
        v.extend(sa.knots_inside(i, get(window.0, i), get(window.1, i)));
        v.push(get(window.1, i));
        v
    };
    let (us, vs) = (cuts(0), cuts(1));
    let Some((nets, steps)) = sa.patches(&us, &vs) else {
        return Ok(Verdict::Open);
    };
    let guards = face.guards();
    let (rows, cols) = (sa.deg[0] + 1, sa.deg[1] + 1);
    // Widest first, so that a middle inside the face and off `b` is found before the work
    // goes into the thin patches along the face's outline.
    let mut queue: std::collections::VecDeque<(Bezier, usize)> = Default::default();
    for (k, net) in nets.into_iter().enumerate() {
        let (iu, iv) = (k / (vs.len() - 1), k % (vs.len() - 1));
        let lo = Vec2::new(us[iu], vs[iv]);
        let hi = Vec2::new(us[iu + 1], vs[iv + 1]);
        queue.push_back((Bezier::from_net(lo, hi, rows, cols, net), steps));
    }
    let bound = Bound::of(b);
    let own = |p: Vec2| Vec2::new(sa.own(0, p.x), sa.own(1, p.y));
    let mut looked = 0;
    while let Some((bz, depth)) = queue.pop_front() {
        looked += 1;
        if looked > CAP {
            return Ok(Verdict::Open);
        }
        if looked % 64 == 0 {
            ctx.poll()?;
        }
        let (lo, hi) = (own(bz.lo), own(bz.hi));
        let mid = own((bz.lo + bz.hi) * 0.5);
        let winding = dom.winding(mid);
        if winding == 0 && !guards.iter().any(|g| g.meets(lo, hi)) {
            continue;
        }
        if bound.holds(&bz, depth, tol::LINEAR) {
            continue;
        }
        if winding != 0 {
            let p = dom.surface.eval(mid.x, mid.y);
            if b.point_within(p, tol::LINEAR).is_none() {
                return Ok(Verdict::Off(mid));
            }
        }
        let [first, second] = bz.halves(bz.longer_in_u());
        queue.push_back((first, depth + 1));
        queue.push_back((second, depth + 1));
    }
    Ok(Verdict::On)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::domain::{Trim, UvMap},
        geom::{
            BSpline, Circle, Cone, Curve, Cylinder, Ellipse, Extrusion, Line, NurbsCurve,
            NurbsSurface, Plane, Revolution, Ruled, Sphere, Torus, octant,
        },
        math::{Frame, Transform},
    };
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

    /// A face's surface and trims.
    struct Owned {
        surface: Surface,
        loops: Vec<Vec<Trim>>,
    }

    impl Owned {
        fn face(&self) -> Face<'_> {
            Face::new(&self.surface, false, &self.loops)
        }
    }

    /// The rectangle `lo..hi` of `surface`'s parameters as a face, its trims drawn in the
    /// parameter plane alone.
    fn rect(surface: &Surface, lo: Vec2, hi: Vec2) -> Owned {
        polygon(
            surface,
            &[lo, Vec2::new(hi.x, lo.y), hi, Vec2::new(lo.x, hi.y)],
        )
    }

    /// A surface's parts: degrees, knots, control points row by row along u, and weights.
    #[derive(Clone)]
    struct Parts {
        deg: (usize, usize),
        ku: Vec<f64>,
        kv: Vec<f64>,
        n: (usize, usize),
        ctrl: Vec<Point3>,
        w: Vec<f64>,
    }

    impl Parts {
        fn surface(&self) -> Surface {
            let s = NurbsSurface::new(
                self.deg,
                (self.ku.clone(), self.kv.clone()),
                self.n,
                self.ctrl.clone(),
                Some(self.w.clone()),
            )
            .unwrap();
            Surface::Nurbs(Box::new(s))
        }

        /// The same surface with u and v swapped.
        fn swapped(&self) -> Parts {
            let (nu, nv) = self.n;
            let at = |i: usize, j: usize| i * nv + j;
            Parts {
                deg: (self.deg.1, self.deg.0),
                ku: self.kv.clone(),
                kv: self.ku.clone(),
                n: (nv, nu),
                ctrl: (0..nv)
                    .flat_map(|j| (0..nu).map(move |i| (i, j)))
                    .map(|(i, j)| self.ctrl[at(i, j)])
                    .collect(),
                w: (0..nv)
                    .flat_map(|j| (0..nu).map(move |i| (i, j)))
                    .map(|(i, j)| self.w[at(i, j)])
                    .collect(),
            }
        }

        /// The same surface with u run backwards over `a + b − u`, its domain `a..b`.
        fn reversed(&self) -> Parts {
            let (nu, nv) = self.n;
            let (a, b) = (self.ku[0], self.ku[self.ku.len() - 1]);
            let mut out = self.clone();
            out.ku = self.ku.iter().rev().map(|&k| a + b - k).collect();
            for i in 0..nu {
                for j in 0..nv {
                    out.ctrl[i * nv + j] = self.ctrl[(nu - 1 - i) * nv + j];
                    out.w[i * nv + j] = self.w[(nu - 1 - i) * nv + j];
                }
            }
            out
        }

        /// The same surface over `offset + scale·u`.
        fn mapped(&self, offset: f64, scale: f64) -> Parts {
            let mut out = self.clone();
            out.ku = self.ku.iter().map(|&k| offset + scale * k).collect();
            out
        }

        /// The same surface with knot `t` inserted along u (Boehm, 1980), in homogeneous
        /// coordinates column by column.
        fn refined(&self, t: f64) -> Parts {
            let (nu, nv) = self.n;
            let p = self.deg.0;
            let k = (p..nu).rfind(|&k| self.ku[k] <= t).unwrap();
            let h = |i: usize, j: usize| {
                let (q, w) = (self.ctrl[i * nv + j], self.w[i * nv + j]);
                [q.x * w, q.y * w, q.z * w, w]
            };
            let mut ctrl = Vec::new();
            let mut w = Vec::new();
            for i in 0..=nu {
                for j in 0..nv {
                    let x: [f64; 4] = if i <= k - p {
                        h(i, j)
                    } else if i > k {
                        h(i - 1, j)
                    } else {
                        let a = (t - self.ku[i]) / (self.ku[i + p] - self.ku[i]);
                        let (q, r) = (h(i, j), h(i - 1, j));
                        std::array::from_fn(|c| a * q[c] + (1.0 - a) * r[c])
                    };
                    ctrl.push(Vec3::new(x[0] / x[3], x[1] / x[3], x[2] / x[3]));
                    w.push(x[3]);
                }
            }
            let mut ku = self.ku.clone();
            ku.insert(k + 1, t);
            Parts {
                ku,
                n: (nu + 1, nv),
                ctrl,
                w,
                ..self.clone()
            }
        }
    }

    /// A rational patch, quadratic along u and cubic along v, with a knot inside each.
    fn patch() -> Parts {
        let (nu, nv) = (4, 5);
        let ctrl = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| {
                let (x, y) = (i as f64, j as f64);
                Vec3::new(x + 0.2 * y, y, 0.3 * x * x - 0.2 * x * y + 0.1 * y * y)
            })
            .collect();
        let w = (0..nu * nv).map(|k| 1.0 + 0.25 * (k % 3) as f64).collect();
        Parts {
            deg: (2, 3),
            ku: vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0],
            kv: vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            n: (nu, nv),
            ctrl,
            w,
        }
    }

    fn on(face: &Owned, b: &Surface) -> Verdict {
        lies_on(&Ctx::NONE, &face.face(), b).unwrap()
    }

    fn exact(face: &Owned, b: &Surface) -> bool {
        let outline = face.face().outline();
        let window = window(&face.surface, &outline).unwrap();
        same_spline(&face.surface, &outline, window, b)
    }

    #[test]
    fn one_spline_written_differently_is_proven_by_its_patches() {
        let a = patch();
        let face = (Vec2::new(0.1, 0.2), Vec2::new(0.8, 0.9));
        let dom = rect(&a.surface(), face.0, face.1);
        // Another refinement, staggered windows, a reversal, a shift and scale, and a swap.
        let variants = [
            a.refined(0.7),
            a.refined(0.05).refined(0.05).refined(0.05),
            a.reversed(),
            a.mapped(3.0, 2.0),
            a.swapped(),
            a.refined(0.25).reversed().mapped(-1.0, 0.5).swapped(),
        ];
        for b in &variants {
            assert!(exact(&dom, &b.surface()));
            assert_eq!(on(&dom, &b.surface()), Verdict::On);
        }
        // From the other side, each window in its own parameters.
        let back = rect(
            &variants[3].surface(),
            Vec2::new(3.2, 0.2),
            Vec2::new(4.6, 0.9),
        );
        assert!(exact(&back, &a.surface()));
    }

    #[test]
    fn a_spline_moved_past_the_tolerance_is_not_the_same_one() {
        let a = patch();
        let dom = rect(&a.surface(), Vec2::new(0.1, 0.2), Vec2::new(0.8, 0.9));
        let mut b = a.reversed();
        // The control point shapes the middle of the face; its weight is at least 1, and those
        // of its neighbours at most 1.5, so the surface moves there by a good share of it.
        b.ctrl[2 * 5 + 2].z += 1e-5;
        assert!(!exact(&dom, &b.surface()));
        assert_ne!(on(&dom, &b.surface()), Verdict::On);
        // Rounding is not a difference.
        let mut c = a.swapped();
        c.ctrl[7].x += 1e-13;
        assert!(exact(&dom, &c.surface()));
    }

    #[test]
    fn bands_past_a_splines_domain_do_not_hide_its_twin() {
        // A face over the whole patch, its outline reaching past the domain by the bands that
        // guard curved trims: the face has no points there, and the patch written otherwise
        // holds it.
        let a = patch();
        let core = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let outline = Outline {
            lo: Vec2::new(-1e-6, -1e-6),
            hi: Vec2::new(1.0 + 1e-6, 1.0 + 1e-6),
            core,
            points: vec![core.0, Vec2::new(1.0, 0.0), core.1, Vec2::new(0.0, 1.0)],
        };
        let window = window(&a.surface(), &outline).unwrap();
        let twin = a.refined(0.7).reversed().surface();
        assert!(same_spline(&a.surface(), &outline, window, &twin));
        // Moved past the tolerance, it is not the same.
        let mut moved = a.reversed();
        moved.ctrl[2 * 5 + 2].z += 1e-5;
        assert!(!same_spline(
            &a.surface(),
            &outline,
            window,
            &moved.surface()
        ));
    }

    #[test]
    fn patches_on_a_plane_cylinder_and_sphere_are_bounded_on_them() {
        let w = FRAC_1_SQRT_2;
        let r = 3.0;
        // A quarter of the cylinder of radius r round z, from z = −1 to 2: the rational
        // quadratic arc along u, a line along v.
        let arc = [(r, 0.0, 1.0), (r, r, w), (0.0, r, 1.0)];
        let quarter = Parts {
            deg: (2, 1),
            ku: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            kv: vec![0.0, 0.0, 1.0, 1.0],
            n: (3, 2),
            ctrl: arc
                .iter()
                .flat_map(|&(x, y, _)| [Vec3::new(x, y, -1.0), Vec3::new(x, y, 2.0)])
                .collect(),
            w: arc.iter().flat_map(|&(_, _, w)| [w, w]).collect(),
        };
        let unit = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let inside = (Vec2::new(0.2, 0.1), Vec2::new(0.7, 0.8));
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: r,
        });
        for (lo, hi) in [unit, inside] {
            let dom = rect(&quarter.surface(), lo, hi);
            assert!(!exact(&dom, &cylinder));
            assert_eq!(on(&dom, &cylinder), Verdict::On);
            let wider = Surface::Cylinder(Cylinder {
                frame: Frame::WORLD,
                radius: r + 1e-6,
            });
            assert!(matches!(on(&dom, &wider), Verdict::Off(_)));
        }
        let ball = Surface::Sphere(Sphere {
            frame: Frame::WORLD,
            radius: 2.0,
        });
        let dom = rect(&octant(2.0), unit.0, unit.1);
        assert_eq!(on(&dom, &ball), Verdict::On);
        // A flat spline with knots inside, on the plane z = 1 and off one a hair above.
        let mut flat = patch().refined(0.7);
        for q in &mut flat.ctrl {
            q.z = 1.0;
        }
        let dom = rect(&flat.surface(), inside.0, inside.1);
        let plane = |z: f64| {
            Surface::Plane(Plane {
                frame: Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            })
        };
        assert_eq!(on(&dom, &plane(1.0)), Verdict::On);
        assert!(matches!(on(&dom, &plane(1.0 + 2e-7)), Verdict::Off(_)));
    }

    /// A rational quadratic curve in the plane y = 0, off the z axis, with a knot inside.
    fn meridian() -> NurbsCurve {
        NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0],
            vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(2.0, 0.0, 1.0),
                Vec3::new(1.5, 0.0, 2.0),
                Vec3::new(2.5, 0.0, 3.0),
            ],
            Some(vec![1.0, 0.8, 1.3, 1.0]),
        )
        .unwrap()
    }

    /// The same curve with knot `t` inserted (Boehm, 1980), in homogeneous coordinates.
    fn refined(c: &NurbsCurve, t: f64) -> NurbsCurve {
        let (p, k, h) = (c.degree(), c.knots(), c.homogeneous());
        let i = (p..h.len()).rfind(|&i| k[i] <= t).unwrap();
        let mut out: Vec<H> = Vec::new();
        for j in 0..=h.len() {
            out.push(if j + p <= i {
                h[j]
            } else if j > i {
                h[j - 1]
            } else {
                let a = (t - k[j]) / (k[j + p] - k[j]);
                std::array::from_fn(|c| a * h[j][c] + (1.0 - a) * h[j - 1][c])
            });
        }
        let mut knots = k.to_vec();
        knots.insert(i + 1, t);
        let ctrl = out
            .iter()
            .map(|x| Vec3::new(x[0] / x[3], x[1] / x[3], x[2] / x[3]));
        let w = out.iter().map(|x| x[3]).collect();
        NurbsCurve::new(p, knots, ctrl.collect(), Some(w)).unwrap()
    }

    /// The same curve run backwards over `5 − t`.
    fn backwards(c: &NurbsCurve) -> NurbsCurve {
        let knots = c.knots().iter().rev().map(|&k| 5.0 - k).collect();
        let mut ctrl = c.control_points().to_vec();
        ctrl.reverse();
        let mut w = c.weights().map_or(vec![1.0; ctrl.len()], <[f64]>::to_vec);
        w.reverse();
        NurbsCurve::new(c.degree(), knots, ctrl, Some(w)).unwrap()
    }

    /// The spline form of `s` over `w` as a spline surface of its own.
    fn as_nurbs(s: &Surface, w: (Vec2, Vec2)) -> Surface {
        let sp = Spline::of(s, w).unwrap();
        let ctrl = sp
            .net
            .iter()
            .map(|h| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect();
        let weights = sp.net.iter().map(|h| h[3]).collect();
        let n = NurbsSurface::new(
            (sp.deg[0], sp.deg[1]),
            (sp.knots[0].clone(), sp.knots[1].clone()),
            (sp.n[0], sp.n[1]),
            ctrl,
            Some(weights),
        )
        .unwrap();
        Surface::Nurbs(Box::new(n))
    }

    fn off(v: Verdict) -> bool {
        matches!(v, Verdict::Off(_))
    }

    #[test]
    fn profiles_prove_sweeps_about_one_axis_and_along_one_direction() {
        let c = meridian();
        let revolution = |curve: NurbsCurve, origin: Vec3, axis: Vec3| {
            Surface::Revolution(Box::new(Revolution {
                curve: Curve::Nurbs(Box::new(curve)),
                origin,
                axis,
            }))
        };
        let a = revolution(c.clone(), Vec3::new(0.0, 0.0, -1.0), Vec3::Z);
        let face = rect(&a, Vec2::new(0.3, 0.1), Vec2::new(2.0, 0.9));
        // Another knot, turned a little over a radian about the axis, and the axis written the
        // other way from another of its points with the curve run backwards.
        let turn = Transform::rotation(Vec3::ZERO, Vec3::Z, 1.1);
        let mut moved = refined(&c, 0.7).transformed(&turn);
        let twin = revolution(moved.clone(), Vec3::new(0.0, 0.0, 4.0), Vec3::Z);
        assert!(sweep::swept(
            &a,
            &face.face().outline(),
            window(&a, &face.face().outline()).unwrap(),
            &twin
        ));
        assert_eq!(on(&face, &twin), Verdict::On);
        let back = revolution(backwards(&c).transformed(&turn), Vec3::ZERO, -Vec3::Z);
        assert_eq!(on(&face, &back), Verdict::On);
        // A turned copy a hair wider is not the same.
        moved = moved.transformed(&Transform::translation(Vec3::new(2e-7, 2e-7, 0.0)));
        let wider = revolution(moved, Vec3::new(0.0, 0.0, 4.0), Vec3::Z);
        assert_ne!(on(&face, &wider), Verdict::On);
        // A tilted axis is not the same either.
        let tilted = revolution(
            c.clone(),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1e-6, 0.0, 1.0),
        );
        assert_ne!(on(&face, &tilted), Verdict::On);

        // The same curve swept along one direction, the mate's curve moved along it, given
        // another knot and the direction written the other way.
        let dir = Vec3::new(0.1, 0.3, 1.0).unit().unwrap();
        let flat = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0],
            vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(2.0, 1.0, 0.0),
                Vec3::new(1.5, 2.0, 0.0),
                Vec3::new(2.5, 3.0, 0.0),
            ],
            Some(vec![1.0, 0.8, 1.3, 1.0]),
        )
        .unwrap();
        let extrusion = |curve: NurbsCurve, dir: Vec3| {
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::Nurbs(Box::new(curve)),
                dir,
            }))
        };
        let a = extrusion(flat.clone(), dir);
        let face = rect(&a, Vec2::new(0.1, -1.0), Vec2::new(0.9, 2.0));
        let shifted = refined(&flat, 0.2).transformed(&Transform::translation(dir * 2.5));
        assert_eq!(on(&face, &extrusion(shifted.clone(), -dir)), Verdict::On);
        let aside = shifted.transformed(&Transform::translation(
            Vec3::new(0.0, 0.0, 0.0) + dir.any_perpendicular() * 2e-7,
        ));
        assert_ne!(on(&face, &extrusion(aside, dir)), Verdict::On);
    }

    /// The turn of `c` about the z axis from 0 to `turn` as a spline surface of `n` rational
    /// quadratic arcs, its knots along u from 0 to `scale·turn`: rows along u, the curve's poles
    /// turned to the ends and middle of each arc, the middle pushed out by 1/cos α and its weight
    /// times cos α, α half the arc's angle (Piegl and Tiller, §7.5).
    fn turned_as_arcs(c: &NurbsCurve, turn: f64, n: usize, scale: f64) -> Surface {
        let half = 0.5 * turn / n as f64;
        let mut ku = vec![0.0; 3];
        for k in 1..n {
            ku.extend([scale * turn * k as f64 / n as f64; 2]);
        }
        ku.extend([scale * turn; 3]);
        let poles = c.control_points();
        let w = c.weights().map_or(vec![1.0; poles.len()], <[f64]>::to_vec);
        let (mut ctrl, mut ws) = (Vec::new(), Vec::new());
        for r in 0..=2 * n {
            let (grow, f) = if r % 2 == 0 {
                (1.0, 1.0)
            } else {
                (1.0 / half.cos(), half.cos())
            };
            let (sin, cos) = (half * r as f64).sin_cos();
            for (p, wp) in poles.iter().zip(&w) {
                ctrl.push(Vec3::new(p.x * grow * cos, p.x * grow * sin, p.z));
                ws.push(wp * f);
            }
        }
        let shape = (2 * n + 1, poles.len());
        let knots = (ku, c.knots().to_vec());
        let n = NurbsSurface::new((2, c.degree()), knots, shape, ctrl, Some(ws)).unwrap();
        Surface::Nurbs(Box::new(n))
    }

    #[test]
    fn a_turn_written_as_arcs_at_knots_of_its_own_lies_on_its_revolution() {
        let c = meridian();
        let a = Surface::Revolution(Box::new(Revolution {
            curve: Curve::Nurbs(Box::new(c.clone())),
            origin: Vec3::ZERO,
            axis: Vec3::Z,
        }));
        let (lo, hi) = (0.1, 0.9);
        // A quarter turn as one arc, its knots the angles: a face inside it, either way round,
        // and a face that is all of it.
        let quarter = turned_as_arcs(&c, FRAC_PI_2, 1, 1.0);
        let face = rect(&a, Vec2::new(0.3, lo), Vec2::new(1.2, hi));
        assert!(exact(&face, &quarter));
        assert_eq!(on(&face, &quarter), Verdict::On);
        let face = rect(&quarter, Vec2::new(0.2, lo), Vec2::new(1.4, hi));
        assert_eq!(on(&face, &a), Verdict::On);
        let face = rect(&a, Vec2::new(0.0, lo), Vec2::new(FRAC_PI_2, hi));
        assert_eq!(on(&face, &quarter), Verdict::On);
        // A face of the spline over the whole turn, its outline reaching past the turn's ends by
        // the bands that guard curved trims, where it has no points.
        let core = (Vec2::new(0.0, lo), Vec2::new(FRAC_PI_2, hi));
        let outline = Outline {
            lo: Vec2::new(-1e-6, lo),
            hi: Vec2::new(FRAC_PI_2 + 1e-6, hi),
            core,
            points: vec![core.0, Vec2::new(FRAC_PI_2, lo), core.1, Vec2::new(0.0, hi)],
        };
        let window = window(&quarter, &outline).unwrap();
        assert!(same_spline(&quarter, &outline, window, &a));
        // Three quarters of a turn as two arcs, a face across the knot between them, either way.
        let most = turned_as_arcs(&c, 1.5 * PI, 2, 1.0);
        let face = rect(&a, Vec2::new(1.0, lo), Vec2::new(3.0, hi));
        assert_eq!(on(&face, &most), Verdict::On);
        let face = rect(&most, Vec2::new(1.0, lo), Vec2::new(4.0, hi));
        assert_eq!(on(&face, &a), Verdict::On);
        // Knots that are not the angles.
        let scaled = turned_as_arcs(&c, 1.5 * PI, 2, 0.3);
        let face = rect(&a, Vec2::new(1.0, lo), Vec2::new(3.0, hi));
        assert_eq!(on(&face, &scaled), Verdict::On);
        // The same arcs a hair wider are not the same.
        let wider = c.transformed(&Transform::translation(Vec3::new(2e-7, 0.0, 0.0)));
        let face = rect(&a, Vec2::new(0.3, lo), Vec2::new(1.2, hi));
        assert_ne!(
            on(&face, &turned_as_arcs(&wider, FRAC_PI_2, 1, 1.0)),
            Verdict::On
        );
    }

    #[test]
    fn conics_swept_and_ruled_lie_on_their_quadrics() {
        // A cone written as a turned line, as a spline surface, against the cone itself.
        let (r, a) = (2.0, 0.4);
        let cone = |radius: f64| {
            Surface::Cone(Cone {
                frame: Frame::WORLD,
                radius,
                half_angle: a,
            })
        };
        let line = Curve::Line(Line {
            origin: Vec3::new(r, 0.0, 0.0),
            dir: Vec3::new(a.sin(), 0.0, a.cos()),
        });
        let turned = Surface::Revolution(Box::new(Revolution {
            curve: line,
            origin: Vec3::ZERO,
            axis: Vec3::Z,
        }));
        let box_ = (Vec2::new(0.2, -1.0), Vec2::new(2.5, 2.0));
        let face = rect(&turned, box_.0, box_.1);
        assert_eq!(on(&face, &cone(r)), Verdict::On);
        let spline = as_nurbs(&turned, box_);
        let face = rect(&spline, Vec2::new(0.3, -0.9), Vec2::new(2.4, 1.9));
        assert_eq!(on(&face, &cone(r)), Verdict::On);
        assert!(off(on(&face, &cone(r + 1e-6))));
        // A torus the same ways: its tube's circle turned, and that as a spline surface.
        let torus = |minor: f64| {
            Surface::Torus(Torus {
                frame: Frame::WORLD,
                major: 5.0,
                minor,
            })
        };
        let tube = Curve::Circle(Circle {
            frame: Frame::new(Vec3::new(5.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap(),
            radius: 1.5,
        });
        let turned = Surface::Revolution(Box::new(Revolution {
            curve: tube,
            origin: Vec3::ZERO,
            axis: Vec3::Z,
        }));
        let box_ = (Vec2::new(0.1, 0.3), Vec2::new(2.0, 4.0));
        let face = rect(&turned, box_.0, box_.1);
        assert_eq!(on(&face, &torus(1.5)), Verdict::On);
        let spline = as_nurbs(&turned, box_);
        let face = rect(&spline, Vec2::new(0.2, 0.4), Vec2::new(1.9, 3.9));
        assert_eq!(on(&face, &torus(1.5)), Verdict::On);
        assert!(off(on(&face, &torus(1.5 + 1e-6))));
        // A ruled surface between two arcs of one cylinder, against it.
        let arc = |z: f64| {
            Curve::Circle(Circle {
                frame: Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
                radius: 2.0,
            })
        };
        let ruled = Surface::Ruled(Box::new(Ruled {
            a: arc(0.0),
            a_range: (0.3, 2.1),
            b: arc(3.0),
            b_range: (0.3, 2.1),
        }));
        let face = rect(&ruled, Vec2::new(0.1, 0.0), Vec2::new(0.9, 1.0));
        let cylinder = |radius: f64| {
            Surface::Cylinder(Cylinder {
                frame: Frame::WORLD,
                radius,
            })
        };
        assert_eq!(on(&face, &cylinder(2.0)), Verdict::On);
        assert!(off(on(&face, &cylinder(2.0 + 1e-6))));
        // An ellipse swept along its normal, against the same ellipse written half a turn on
        // and moved along the sweep; and a closed spline swept, across its seam.
        let ellipse = |frame: Frame| {
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::Ellipse(Ellipse {
                    frame,
                    major: 3.0,
                    minor: 1.0,
                }),
                dir: Vec3::Z,
            }))
        };
        let a = ellipse(Frame::WORLD);
        let b = ellipse(Frame::new(Vec3::new(0.0, 0.0, 4.0), Vec3::Z, -Vec3::X).unwrap());
        let face = rect(&a, Vec2::new(-0.5, 0.0), Vec2::new(2.0, 1.0));
        assert_eq!(on(&face, &b), Verdict::On);
        let ring = BSpline::periodic_uniform(
            3,
            &[
                Vec3::new(2.0, 0.0, 0.0),
                Vec3::new(0.0, 2.0, 0.0),
                Vec3::new(-2.0, 0.5, 0.0),
                Vec3::new(-1.0, -2.0, 0.0),
                Vec3::new(1.5, -1.5, 0.0),
            ],
        )
        .unwrap();
        let closed = |dz: f64| {
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::BSpline(ring.transformed(&Transform::translation(Vec3::Z * dz))),
                dir: Vec3::Z,
            }))
        };
        let face = rect(&closed(0.0), Vec2::new(3.5, 0.0), Vec2::new(6.5, 1.0));
        assert_eq!(on(&face, &closed(2.0)), Verdict::On);
    }

    #[test]
    fn a_spindle_torus_bounds_both_its_sheets_and_nothing_else() {
        // Minor radius 2 about major radius 1: the tube crosses the axis, and the inner sheet,
        // the far side of the meridian circle about (−1, 0), is part of the surface
        // (`major + minor·cos v` turns negative). Near the axis G = |y|² + (R² − r²)·w² < 0.
        let torus = Surface::Torus(Torus {
            frame: Frame::WORLD,
            major: 1.0,
            minor: 2.0,
        });
        let bound = Bound::of(&torus);
        // A flat square through `p` along unit `a` and `b`, half width `s`.
        let square = |p: Vec3, a: Vec3, b: Vec3, s: f64| {
            let net = [(-s, -s), (-s, s), (s, -s), (s, s)]
                .map(|(i, j)| {
                    let q = p + a * i + b * j;
                    [q.x, q.y, q.z, 1.0]
                })
                .to_vec();
            Bezier::from_net(Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0), 2, 2, net)
        };
        let near = |p: Vec3| ((p.x.hypot(p.y) - 1.0).hypot(p.z) - 2.0).abs();
        let far = |p: Vec3| ((p.x.hypot(p.y) + 1.0).hypot(p.z) - 2.0).abs();
        // Off: about the axis at height 0, nearly 1 from either sheet.
        let p = Vec3::new(0.05, 0.0, 0.0);
        assert!(near(p).min(far(p)) > 0.9);
        assert!(!bound.holds(&square(p, Vec3::X, Vec3::Y, 0.01), 0, tol::LINEAR));
        assert!(!bound.holds(&square(p, Vec3::X, Vec3::Y, 1e-6), 0, tol::LINEAR));
        // On the inner sheet, where G < 0: a small square tangent there, at ρ = 1/2 on the
        // circle of radius 2 about (−1, 0). It is accepted, and moved off it, it is not.
        let h = 1.75f64.sqrt();
        let p = Vec3::new(0.5, 0.0, h);
        assert!(far(p) < 1e-15 && near(p) > 0.1);
        assert!(torus.point_within(p, 1e-12).is_some());
        let t = Vec3::new(-h, 0.0, 1.5) * 0.5;
        assert!(bound.holds(&square(p, t, Vec3::Y, 1e-5), 0, tol::LINEAR));
        let n = Vec3::new(1.5, 0.0, h) * 0.5;
        let moved = p + n * 1e-6;
        assert!(!bound.holds(&square(moved, t, Vec3::Y, 1e-5), 0, tol::LINEAR));
    }

    #[test]
    fn a_curved_trim_lies_in_its_guards() {
        let uv = BSpline::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
            vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(0.4, 0.9, 0.0),
                Vec3::new(0.8, -0.6, 0.0),
                Vec3::new(1.2, 0.7, 0.0),
                Vec3::new(1.6, 0.1, 0.0),
            ],
        )
        .unwrap();
        let tr = Trim {
            piece: 0,
            forward: true,
            curve: None,
            pole: Vec3::ZERO,
            t0: 0.9,
            t1: 0.1,
            map: UvMap::Spline(std::rc::Rc::new(uv.clone())),
            uv0: Vec2::new(uv.eval(0.9).x, uv.eval(0.9).y),
            uv1: Vec2::new(uv.eval(0.1).x, uv.eval(0.1).y),
            v0: 0,
            v1: 1,
        };
        let mut guards = Vec::new();
        assert!(spline_guards(&uv, &tr, 2.0, &mut guards));
        for k in 0..=400 {
            let p = uv.eval(0.1 + 0.8 * k as f64 / 400.0);
            let q = Vec2::new(p.x, p.y);
            assert!(guards.iter().any(|g| g.meets(q, q)), "{q:?}");
        }
        // And nothing far from the curve.
        let far = Vec2::new(0.8, 2.0);
        assert!(!guards.iter().any(|g| g.meets(far, far)));
    }

    /// A non-rational cubic profile of `n` poles on an ellipse about `(reach, 0, 0)`, its knots
    /// evenly spaced.
    fn long_profile(n: usize, reach: f64) -> NurbsCurve {
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|i| i as f64 * 5.0));
        knots.extend([(n - 3) as f64 * 5.0; 4]);
        let ctrl = (0..n)
            .map(|i| {
                let t = 3.0 * i as f64 / (n - 1) as f64;
                Vec3::new(reach + 100.0 * t.cos(), 0.0, 200.0 * t.sin())
            })
            .collect();
        NurbsCurve::new(3, knots, ctrl, None).unwrap()
    }

    #[test]
    fn a_long_profile_far_from_its_axis_is_proven_on_itself_run_backwards() {
        // Cutting the two at each other's knots takes hundreds of rounded steps; their rounding
        // grows with the coordinates, and the weights, all 1, add almost none.
        let c = long_profile(200, 500.0);
        let revolution = |curve: NurbsCurve| {
            Surface::Revolution(Box::new(Revolution {
                curve: Curve::Nurbs(Box::new(curve)),
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            }))
        };
        let a = revolution(c.clone());
        let face = rect(&a, Vec2::new(0.1, 12.3), Vec2::new(1.2, 971.4));
        assert_eq!(on(&face, &revolution(backwards(&c))), Verdict::On);
        // Moved out a hair past the tolerance, it is not the same.
        let wider = backwards(&c).transformed(&Transform::translation(Vec3::new(2e-7, 0.0, 0.0)));
        assert_ne!(on(&face, &revolution(wider)), Verdict::On);
    }

    #[test]
    fn bands_past_a_profiles_ends_do_not_hide_its_twin() {
        // A face over its whole profile, its outline reaching past both ends by the bands that
        // guard curved trims: the face has no points there, and its twin run backwards holds it.
        let c = meridian();
        let revolution = |curve: NurbsCurve| {
            Surface::Revolution(Box::new(Revolution {
                curve: Curve::Nurbs(Box::new(curve)),
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            }))
        };
        let a = revolution(c.clone());
        let core = (Vec2::new(0.2, 0.0), Vec2::new(1.4, 1.0));
        let outline = Outline {
            lo: Vec2::new(0.2, -1e-6),
            hi: Vec2::new(1.4, 1.0 + 1e-6),
            core,
            points: vec![core.0, Vec2::new(1.4, 0.0), core.1, Vec2::new(0.2, 1.0)],
        };
        let window = window(&a, &outline).unwrap();
        assert!(sweep::swept(
            &a,
            &outline,
            window,
            &revolution(backwards(&c))
        ));
    }

    /// `n` quarter turns of the cylinder of radius `r` about z from the angle `start`, over
    /// heights `0..h`: along u one rational quadratic arc for each quarter turn, a knot every
    /// `π/2`, each with its middle control point where the arc's end tangents meet and weighted
    /// `1/√2`, and a line along v, as a cylinder converted to a spline is written.
    fn quarters(r: f64, h: f64, start: f64, n: usize) -> Parts {
        let at = |reach: f64, angle: f64, z: f64| {
            Point3::new(reach * angle.cos(), reach * angle.sin(), z)
        };
        let corner = r * std::f64::consts::SQRT_2;
        let rows: Vec<(f64, f64, f64)> = (0..=2 * n)
            .map(|k| {
                let angle = start + k as f64 * FRAC_PI_2 / 2.0;
                if k % 2 == 0 {
                    (r, angle, 1.0)
                } else {
                    (corner, angle, FRAC_1_SQRT_2)
                }
            })
            .collect();
        let mut ku = vec![0.0; 3];
        for k in 1..n {
            ku.extend([k as f64 * FRAC_PI_2; 2]);
        }
        ku.extend([n as f64 * FRAC_PI_2; 3]);
        Parts {
            deg: (2, 1),
            ku,
            kv: vec![0.0, 0.0, h, h],
            n: (2 * n + 1, 2),
            ctrl: rows
                .iter()
                .flat_map(|&(reach, angle, _)| [at(reach, angle, 0.0), at(reach, angle, h)])
                .collect(),
            w: rows.iter().flat_map(|&(_, _, w)| [w, w]).collect(),
        }
    }

    #[test]
    fn quarter_turns_of_one_cylinder_from_other_angles_are_proven_where_they_overlap() {
        // Two quarter turns of one cylinder, the second from 45 degrees: they overlap from 45 to
        // 90 degrees, the second half of the first and the first half of the second. Their
        // parameters there are related by a Möbius map, not an affine one: the first's u at
        // 3π/8 is at 68.4 degrees on the cylinder, the second's u at π/8 at 66.6.
        let (a, b) = (
            quarters(5.0, 10.0, 0.0, 1),
            quarters(5.0, 10.0, FRAC_PI_2 / 2.0, 1),
        );
        let (sa, sb) = (a.surface(), b.surface());
        let half = FRAC_PI_2 / 2.0;
        for (face, other) in [
            // The whole overlap from each side.
            (
                rect(&sa, Vec2::new(half, 0.0), Vec2::new(FRAC_PI_2, 10.0)),
                &sb,
            ),
            (rect(&sb, Vec2::new(0.0, 0.0), Vec2::new(half, 10.0)), &sa),
            // A face inside it whose ends are neither knots nor middles of either.
            (rect(&sa, Vec2::new(0.9, 2.0), Vec2::new(1.4, 7.0)), &sb),
            (rect(&sb, Vec2::new(0.1, 2.0), Vec2::new(0.6, 7.0)), &sa),
        ] {
            assert!(exact(&face, other));
            assert_eq!(on(&face, other), Verdict::On);
        }
        // From -45 degrees instead, overlapping the first's first half, where the Möbius map
        // bends the other way.
        let c = quarters(5.0, 10.0, -FRAC_PI_2 / 2.0, 1).surface();
        for (face, other) in [
            (rect(&sa, Vec2::new(0.0, 0.0), Vec2::new(half, 10.0)), &c),
            (
                rect(&c, Vec2::new(half, 0.0), Vec2::new(FRAC_PI_2, 10.0)),
                &sa,
            ),
        ] {
            assert!(exact(&face, other));
            assert_eq!(on(&face, other), Verdict::On);
        }
        // Before 45 degrees the first is not on the second, nor on a cylinder a micron wider.
        let before = rect(&sa, Vec2::new(0.1, 0.0), Vec2::new(0.6, 10.0));
        assert!(!exact(&before, &sb));
        let inside = rect(&sa, Vec2::new(0.9, 2.0), Vec2::new(1.4, 7.0));
        assert!(!exact(
            &inside,
            &quarters(5.001, 10.0, FRAC_PI_2 / 2.0, 1).surface()
        ));
    }

    #[test]
    fn half_turns_of_one_cylinder_from_other_angles_are_proven_across_their_knots() {
        // Half turns as two arcs each, the second from 30 degrees: a face of the first from about
        // 40 to 170 degrees spans the first's knot at 90 degrees and the second's at 120, each at
        // a point of the other's arc that no affine map of the parameters reaches.
        let (a, b) = (
            quarters(5.0, 10.0, 0.0, 2).surface(),
            quarters(5.0, 10.0, PI / 6.0, 2).surface(),
        );
        let face = rect(&a, Vec2::new(0.7, 1.0), Vec2::new(2.9, 9.0));
        assert!(exact(&face, &b));
        assert_eq!(on(&face, &b), Verdict::On);
        let back = rect(&b, Vec2::new(0.2, 1.0), Vec2::new(2.4, 9.0));
        assert!(exact(&back, &a));
    }

    /// The face of `surface` within the polygon `corners` of its parameters.
    fn polygon(surface: &Surface, corners: &[Vec2]) -> Owned {
        let n = corners.len();
        let trims = (0..n)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % n]);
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
                    v1: (i + 1) % n,
                }
            })
            .collect();
        Owned {
            surface: surface.clone(),
            loops: vec![trims],
        }
    }

    /// A rational quadratic arc of the cylinder of radius 5 about z from the angle `start`, turning
    /// by `sweep`, over heights `0..10`.
    fn arc(start: f64, sweep: f64) -> Surface {
        let corner = (sweep / 2.0).cos();
        let rows = [
            (5.0, start, 1.0),
            (5.0 / corner, start + sweep / 2.0, corner),
            (5.0, start + sweep, 1.0),
        ];
        let at = |reach: f64, angle: f64, z: f64| {
            Point3::new(reach * angle.cos(), reach * angle.sin(), z)
        };
        Parts {
            deg: (2, 1),
            ku: vec![0.0, 0.0, 0.0, sweep, sweep, sweep],
            kv: vec![0.0, 0.0, 10.0, 10.0],
            n: (3, 2),
            ctrl: rows
                .iter()
                .flat_map(|&(reach, angle, _)| [at(reach, angle, 0.0), at(reach, angle, 10.0)])
                .collect(),
            w: rows.iter().flat_map(|&(_, _, w)| [w, w]).collect(),
        }
        .surface()
    }

    #[test]
    fn a_face_past_the_end_of_an_arc_of_its_cylinder_is_not_proven() {
        // A face with a tip past the end of the mate's arc, where the affine map fitted to the
        // rest of its outline carries that tip to the mate's end exactly: the mate's end, moved to
        // its foot on the face's surface, falls short of the tip, and the patches up to it say
        // nothing of the face beyond.
        let half = FRAC_PI_2 / 2.0;
        let a = quarters(5.0, 10.0, 0.0, 1).surface();
        for (start, end) in [(-half, FRAC_PI_2), (half, 0.0)] {
            let b = quarters(5.0, 10.0, start, 1).surface();
            // The mate from -45 degrees ends at the face's u of 45, and the one from 45 starts
            // there.
            let mirrored = start > 0.0;
            let at = |u: f64, v: f64| Vec2::new(if mirrored { FRAC_PI_2 - u } else { u }, v);
            let face = |tip: f64| {
                let mut corners = vec![
                    at(0.1, 2.0),
                    at(0.3, 1.0),
                    at(0.7, 2.0),
                    Vec2::new(tip, 5.0),
                    at(0.7, 8.0),
                    at(0.3, 9.0),
                    at(0.1, 8.0),
                ];
                if mirrored {
                    corners.reverse();
                }
                polygon(&a, &corners)
            };
            // The tip is off the mate, so the fit leaves it out wherever it is.
            let far = face(at(1.0, 0.0).x);
            let map = fit(&a, &far.face().outline(), &b, [false; 2]).unwrap();
            let tip = map.a_of(0, end);
            assert!((tip - half).abs() > 0.05 && (tip > half) != mirrored);
            let face = face(tip);
            assert!(!exact(&face, &b));
            assert_ne!(on(&face, &b), Verdict::On);
        }
    }

    #[test]
    fn faces_of_any_outline_over_the_whole_of_an_arc_of_their_cylinder_are_proven() {
        // Outlines that reach both ends of what the two arcs share, with corners between them: an
        // affine map fitted to all of them carries an end past the mate's, where the mate is an arc
        // inside the face's.
        for (own, mate) in [
            ((0.0, 1.5), (0.3, 0.7)),
            ((0.0, 1.5), (0.9, 0.5)),
            ((0.0, 2.5), (0.2, 1.0)),
            ((0.0, 1.0), (-0.5, 2.0)),
            ((0.0, 1.0), (-0.2, 0.8)),
        ] {
            let (a, b) = (arc(own.0, own.1), arc(mate.0, mate.1));
            let u = |angle: f64| {
                a.project(Point3::new(5.0 * angle.cos(), 5.0 * angle.sin(), 5.0))
                    .x
            };
            let lo = u(f64::max(own.0, mate.0));
            let hi = u(f64::min(own.0 + own.1, mate.0 + mate.1));
            let at = |&(t, v): &(f64, f64)| Vec2::new(lo + (hi - lo) * t, v);
            for outline in [
                &[(0.0, 0.0), (1.0, 0.0), (1.0, 10.0), (0.0, 10.0)][..],
                &[(0.0, 0.0), (0.6, 0.0), (1.0, 2.0), (1.0, 10.0), (0.0, 10.0)],
                &[(0.4, 0.0), (1.0, 0.0), (1.0, 10.0), (0.0, 10.0), (0.0, 2.0)],
                &[
                    (0.0, 5.0),
                    (0.3, 0.0),
                    (0.7, 0.0),
                    (1.0, 5.0),
                    (0.7, 10.0),
                    (0.3, 10.0),
                ],
                &[(0.0, 0.0), (1.0, 0.0), (0.3, 10.0)],
            ] {
                let corners: Vec<Vec2> = outline.iter().map(at).collect();
                let face = polygon(&a, &corners);
                assert_eq!(
                    on(&face, &b),
                    Verdict::On,
                    "{own:?} on {mate:?}: {outline:?}"
                );
            }
        }
    }
}
