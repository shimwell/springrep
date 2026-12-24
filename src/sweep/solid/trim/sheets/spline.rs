//! Spline curves and surfaces as jets, the height over a spline face, and a spline face's grazing
//! curve solved where it has no closed form.
//!
//! A spline is a polynomial on each span of its knots, a rational one a quotient of two. De Boor's
//! recurrence ("A Practical Guide to Splines", 1978, chapter X) run on jets gives every derivative
//! to the third order; past the ends of its knots a spline goes on as its last span's polynomial.
//!
//! What an equation gives implicitly, `G(p, y) = 0`, is carried as a jet by Newton's steps on jets
//! with the slope `∂G/∂y` at the point: each step takes the terms of one order more to rounding
//! (Griewank and Walther, "Evaluating Derivatives", 2nd ed., section 15.1).

use std::sync::Arc;

use super::super::brent;
use crate::sweep::solid::motion::Motion;
use crate::{
    geom::{Curve, FirstForm, Surface},
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::bvh::Bvh,
    numeric::jet::{Jet, Jet3, ORDERS},
    tol,
};

/// A point times its weight, and the weight.
type Weighted = (Jet3, Jet);

fn weighted(p: Point3, w: f64) -> Weighted {
    (Jet3::constant(p * w), Jet::constant(w))
}

/// The knot span of `t` among `n` functions of degree `p`: the first or the last one past the ends.
fn span(p: usize, u: &[f64], n: usize, t: f64) -> usize {
    u[p + 1..n].partition_point(|&k| k <= t) + p
}

/// De Boor's recurrence at the jet `t` on span `i`, `d` its `p + 1` control points.
fn de_boor(p: usize, u: &[f64], i: usize, t: Jet, mut d: Vec<Weighted>) -> Weighted {
    for r in 1..=p {
        for j in (r..=p).rev() {
            let (a, b) = (u[j + i - p], u[j + 1 + i - r]);
            let k = (t + -a) * (1.0 / (b - a));
            let (lo, hi) = (d[j - 1], d[j]);
            d[j] = (lo.0 + (hi.0 - lo.0).scale(k), lo.1 + (hi.1 - lo.1) * k);
        }
    }
    d[p]
}

/// A spline curve's point at the jet `t`; `None` for a curve that is no spline, or runs round.
pub(super) fn curve_jet(c: &Curve, t: Jet) -> Option<Jet3> {
    let run = |p: usize, u: &[f64], n: usize, at: &dyn Fn(usize) -> Weighted| {
        let i = span(p, u, n, t.value());
        de_boor(p, u, i, t, (i - p..=i).map(at).collect())
    };
    let (x, w) = if let Some(c) = c.spline() {
        if c.is_periodic() {
            return None;
        }
        let ctrl = c.control_points();
        run(c.degree(), c.knots(), ctrl.len(), &|k| {
            weighted(ctrl[k], 1.0)
        })
    } else if let Curve::Nurbs(c) = c {
        let (ctrl, w) = (c.control_points(), c.weights());
        run(c.degree(), c.knots(), ctrl.len(), &|k| {
            weighted(ctrl[k], w.map_or(1.0, |w| w[k]))
        })
    } else {
        return None;
    };
    Some(x.scale(w.recip()))
}

/// How many terms of each parameter a surface's Taylor series holds: to the fourth order, so that its
/// two derivatives, and the normal of them, are held to the third.
const TERMS: usize = 5;

/// The `p + 1` functions of degree `p` that are not nothing on span `i` of the knots `u`, each as a
/// polynomial in how far on from `at` it is read, by de Boor's recurrence: its first [`TERMS`] terms.
fn functions(p: usize, u: &[f64], i: usize, at: f64) -> Vec<[f64; TERMS]> {
    // `(a + b·d)·x`.
    let times = |x: [f64; TERMS], a: f64, b: f64| {
        std::array::from_fn(|k| a * x[k] + if k > 0 { b * x[k - 1] } else { 0.0 })
    };
    let mut out = vec![[0.0; TERMS]];
    out[0][0] = 1.0;
    for r in 1..=p {
        let mut saved = [0.0; TERMS];
        for (k, f) in out.iter_mut().enumerate() {
            let (a, b) = (u[i + 1 + k - r], u[i + 1 + k]);
            let share = 1.0 / (b - a);
            let on: [f64; TERMS] = times(*f, (b - at) * share, -share);
            let next = times(*f, (at - a) * share, share);
            *f = std::array::from_fn(|n| saved[n] + on[n]);
            saved = next;
        }
        out.push(saved);
    }
    out
}

/// No less than how far a spline's slope along one parameter jumps over any line of its knots between
/// `from` and `to`, but for its length: a jump along the slope itself turns no normal. Of degree `p` over
/// the knots `u`, with `n` control points along it by `m` across, `at` gives them with their weights.
///
/// Over a knot repeated `p` times the points `P₀` at it lie on the surface, and the slope on either side
/// is `p/h` times the mean of `w₁/w₀·(P₁ − P₀)` over the points across, `P₁` the next ones on that side
/// and `h` that side's piece: so the slopes, one drawn out by `k`, differ by no more than those do at
/// any of the points, whatever `k` is. A knot repeated less often leaves the slope no jump, whatever the
/// points are. Where `w₁/w₀` is not the same at all points across, the mean is out by no more than that
/// differs times how wide they lie.
fn jump(
    (p, u, n): (usize, &[f64], usize),
    m: usize,
    (from, to): (f64, f64),
    at: &dyn Fn(usize, usize) -> (Point3, f64),
) -> f64 {
    let mut most = 0.0f64;
    let mut i = p + 1;
    while i < n {
        let k = u[i];
        let after = i + u[i..].partition_point(|&x| x <= k);
        if after - i > p && from < k && k < to {
            // The points themselves may jump there.
            return f64::INFINITY;
        }
        if after - i == p && from < k && k < to {
            // The slopes' shares at the points across, on the side of row `next`, and by how much they
            // are out.
            let side = |own: usize, next: usize, h: f64| {
                let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
                let mut bb = Aabb::EMPTY;
                let d: Vec<Vec3> = (0..m)
                    .map(|b| {
                        let ((a, v), (c, w)) = (at(own, b), at(next, b));
                        let by = w / v;
                        (lo, hi) = (lo.min(by), hi.max(by));
                        bb.add(a);
                        (c - a) * (by * p as f64 / h)
                    })
                    .collect();
                (d, (hi - lo) * bb.diagonal() * p as f64 / h.abs())
            };
            let (a, x) = side(i - 1, i - 2, u[i - 1] - k);
            let (b, y) = side(after - p - 1, after - p, u[after] - k);
            let dot = |a: &[Vec3], b: &[Vec3]| a.iter().zip(b).map(|(a, b)| a.dot(*b)).sum::<f64>();
            let long = dot(&b, &a) / dot(&a, &a);
            let off = (a.iter().zip(&b)).map(|(&a, &b)| (b - a * long).norm());
            most = most.max(off.fold(0.0, f64::max) + x * long.abs() + y);
        }
        i = after;
    }
    most
}

/// Each of a spline's control points by its number, with its weight, one where it has none.
fn weighed(ctrl: &[Point3], weights: Option<&[f64]>) -> impl Fn(usize) -> (Point3, f64) {
    move |k| (ctrl[k], weights.map_or(1.0, |w| w[k]))
}

/// [`jump`] of a spline surface's or a spline extrusion's slopes along `u` and along `v`, over the lines
/// of its knots inside `lo` to `hi`; `None` for any other surface.
pub(super) fn jumps(surface: &Surface, lo: Vec2, hi: Vec2) -> Option<Vec2> {
    match surface {
        Surface::Nurbs(s) => {
            let ((p, q), (ku, kv), (n, m)) = (s.degrees(), s.knots(), s.counts());
            let own = weighed(s.control_points(), s.weights());
            let at = |a: usize, b: usize| own(a * m + b);
            Some(Vec2::new(
                jump((p, ku, n), m, (lo.x, hi.x), &at),
                jump((q, kv, m), n, (lo.y, hi.y), &|b, a| at(a, b)),
            ))
        }
        Surface::Extrusion(e) => {
            let (p, u, ctrl, w) = match (e.curve.spline(), &e.curve) {
                (Some(c), _) => (c.degree(), c.knots(), c.control_points(), None),
                (_, Curve::Nurbs(c)) => (c.degree(), c.knots(), c.control_points(), c.weights()),
                _ => return None,
            };
            let each = weighed(ctrl, w);
            let own = (p, u, ctrl.len());
            let most = jump(own, 1, (lo.x, hi.x), &|a, _| each(a));
            Some(Vec2::new(most, 0.0))
        }
        _ => None,
    }
}

/// A surface's Taylor series to the fourth order about a point of its parameters.
pub(crate) struct Local {
    at: Vec2,
    /// `s[i][j]` goes with `duⁱ·dvʲ`, over `i + j < TERMS`.
    s: [[Vec3; TERMS]; TERMS],
    /// Which way the surface's own normal faces, against `∂u × ∂v`.
    way: f64,
}

/// A spline's Taylor series about `at` from its control points by their place, `n` and `m` of them
/// each way of the degrees and knots given.
fn series(
    (p, ku, n): (usize, &[f64], usize),
    (q, kv, m): (usize, &[f64], usize),
    at: Vec2,
    ctrl: &dyn Fn(usize, usize) -> (Point3, f64),
) -> [[Vec3; TERMS]; TERMS] {
    let (i, j) = (span(p, ku, n, at.x), span(q, kv, m, at.y));
    let (fu, fv) = (functions(p, ku, i, at.x), functions(q, kv, j, at.y));
    let mut x = [[Vec3::ZERO; TERMS]; TERMS];
    let mut w = [[0.0; TERMS]; TERMS];
    for (a, f) in (i - p..).zip(&fu) {
        for (b, g) in (j - q..).zip(&fv) {
            let (c, h) = ctrl(a, b);
            for k in 0..TERMS {
                for l in 0..TERMS - k {
                    let by = f[k] * g[l] * h;
                    x[k][l] += c * by;
                    w[k][l] += by;
                }
            }
        }
    }
    // The quotient, a term from those of less order.
    let over = 1.0 / w[0][0];
    for order in 0..TERMS {
        for k in 0..=order {
            let l = order - k;
            let mut sum = x[k][l];
            for a in 0..=k {
                for b in 0..=l {
                    if a + b > 0 {
                        sum -= x[k - a][l - b] * w[a][b];
                    }
                }
            }
            x[k][l] = sum * over;
        }
    }
    x
}

impl Local {
    /// `None` for a surface neither an extrusion of a spline nor a spline.
    pub(crate) fn of(surface: &Surface, at: Vec2) -> Option<Local> {
        let s = match surface {
            Surface::Extrusion(e) => {
                let flat: (usize, &[f64], usize) = (0, &[0.0, 1.0], 1);
                let mut s = if let Some(c) = e.curve.spline() {
                    if c.is_periodic() {
                        return None;
                    }
                    let ctrl = c.control_points();
                    let own = (c.degree(), c.knots(), ctrl.len());
                    series(own, flat, at, &|a, _| (ctrl[a], 1.0))
                } else if let Curve::Nurbs(c) = &e.curve {
                    let ctrl = c.control_points();
                    let own = (c.degree(), c.knots(), ctrl.len());
                    let each = weighed(ctrl, c.weights());
                    series(own, flat, at, &|a, _| each(a))
                } else {
                    return None;
                };
                s[0][0] += e.dir * at.y;
                s[0][1] += e.dir;
                s
            }
            Surface::Nurbs(s) => {
                let ((p, q), (ku, kv), (n, m)) = (s.degrees(), s.knots(), s.counts());
                let own = weighed(s.control_points(), s.weights());
                series((p, ku, n), (q, kv, m), at, &|a, b| own(a * m + b))
            }
            _ => return None,
        };
        let way = match surface {
            // Within the domain, as past it a spline surface's own normal is its border's.
            Surface::Nurbs(n) => {
                let ((u0, u1), (v0, v1)) = n.domain();
                let c = Vec2::new(at.x.clamp(u0, u1), at.y.clamp(v0, v1));
                let (_, a, b) = surface.d1(c.x, c.y);
                a.cross(b).dot(surface.normal(c.x, c.y))
            }
            _ => s[1][0].cross(s[0][1]).dot(surface.normal(at.x, at.y)),
        };
        Some(Local {
            at,
            s,
            way: if way < 0.0 { -1.0 } else { 1.0 },
        })
    }

    /// The point at the jets `u` and `v`, and the derivatives along each, all to the third
    /// order.
    pub(crate) fn d1(&self, u: Jet, v: Jet) -> (Jet3, Jet3, Jet3) {
        let one = Jet::constant(1.0);
        let (du, dv) = (u + -self.at.x, v + -self.at.y);
        let pow = |d: Jet| [one, d, d * d, d * d * d, d * d * d * d];
        let (a, b) = (pow(du), pow(dv));
        let k = Jet3::constant;
        let (mut p, mut pu, mut pv) = (k(Vec3::ZERO), k(Vec3::ZERO), k(Vec3::ZERO));
        for i in 0..TERMS {
            for j in 0..TERMS - i {
                // The product goes into the point's term, and into one of each derivative's.
                let c = &self.s;
                let by = a[i] * b[j];
                p.add_along(c[i][j], &by);
                if i + j + 1 < TERMS {
                    pu.add_along(c[i + 1][j] * (i + 1) as f64, &by);
                    pv.add_along(c[i][j + 1] * (j + 1) as f64, &by);
                }
            }
        }
        (p, pu, pv)
    }

    /// What [`Local::d1`] gives for constant jets, its values alone.
    fn d1_at(&self, u: f64, v: f64) -> (Vec3, Vec3, Vec3) {
        let (du, dv) = (u - self.at.x, v - self.at.y);
        let pow = |d: f64| [1.0, d, d * d, d * d * d, d * d * d * d];
        let (a, b) = (pow(du), pow(dv));
        let mut out = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
        for i in 0..TERMS {
            for j in 0..TERMS - i {
                let c = self.s[i][j];
                out.0 += c * (a[i] * b[j]);
                if i > 0 {
                    out.1 += c * (a[i - 1] * b[j] * i as f64);
                }
                if j > 0 {
                    out.2 += c * (a[i] * b[j - 1] * j as f64);
                }
            }
        }
        out
    }

    /// The point and the surface's own unit normal at the jets `u` and `v`, to the third
    /// order.
    pub(crate) fn jet(&self, u: Jet, v: Jet) -> (Jet3, Jet3) {
        let (p, a, b) = self.d1(u, v);
        let n = a.cross(b);
        (p, n.scale(n.dot(n).sqrt().recip()).times(self.way))
    }
}

/// The height of the body point `b` over a spline face whose outward side `out` tells, and the
/// outward normal at its foot, the surface's point nearest: exact to the third order for a point
/// on the surface. The height does not change to the first order with the foot, so the foot's
/// second order, which the surface's third gives, is enough.
pub(crate) fn height(surface: &Surface, out: f64, b: Jet3) -> Option<(Jet, Jet3)> {
    height_from(surface, out, b, surface.project(b.value()))
}

/// [`height`] for a point that stands still: its values alone.
pub(crate) fn height_at(surface: &Surface, out: f64, b: Point3) -> Option<(f64, Vec3)> {
    height_at_from(surface, out, b, surface.project(b))
}

/// The slopes along `u` and `v` of the two conditions `(b − S)·S_u = 0` and `(b − S)·S_v = 0` at
/// the parameters `s` is about, and the determinant of the three.
fn foot_slopes(s: &Local, b: Point3, (p, a, c): (Vec3, Vec3, Vec3)) -> Option<([f64; 3], f64)> {
    let d = b - p;
    let two = |i: usize, j: usize, f: f64| d.dot(s.s[i][j]) * f;
    let (uu, uv, vv) = (
        two(2, 0, 2.0) - a.dot(a),
        two(1, 1, 1.0) - a.dot(c),
        two(0, 2, 2.0) - c.dot(c),
    );
    let det = uu * vv - uv * uv;
    (det != 0.0 && det.is_finite()).then_some(([uu, uv, vv], det))
}

/// [`height_at`], the parameters of the foot known.
pub(crate) fn height_at_from(
    surface: &Surface,
    out: f64,
    b: Point3,
    foot: Vec2,
) -> Option<(f64, Vec3)> {
    let s = Local::of(surface, foot)?;
    let ([uu, uv, vv], det) = foot_slopes(&s, b, s.d1_at(foot.x, foot.y))?;
    let (mut u, mut v) = (foot.x, foot.y);
    for _ in 0..ORDERS {
        let (p, a, c) = s.d1_at(u, v);
        let (f, g) = ((b - p).dot(a), (b - p).dot(c));
        u -= (f * vv - g * uv) * (1.0 / det);
        v -= (g * uu - f * uv) * (1.0 / det);
    }
    let (p, a, c) = s.d1_at(u, v);
    let n = a.cross(c);
    let n = n * (s.way * out / n.norm());
    Some(((b - p).dot(n), n))
}

/// How fast the slope of the height over a spline face turns at the body point `b` along `way`, along
/// `way` itself: the second derivative of the height along that straight line, `foot` the parameters
/// of `b`'s foot. The slope is the normal at the foot, which goes along the surface as `b` does.
pub(crate) fn bent_at_from(
    surface: &Surface,
    out: f64,
    b: Point3,
    foot: Vec2,
    way: Vec3,
) -> Option<f64> {
    let s = Local::of(surface, foot)?;
    let (p, a, c) = s.d1_at(foot.x, foot.y);
    let ([uu, uv, vv], det) = foot_slopes(&s, b, (p, a, c))?;
    let (f, g) = (way.dot(a), way.dot(c));
    // The foot's way in the parameters, and the part of `way` along the surface in the same.
    let foot_way = Vec2::new(g * uv - f * vv, f * uv - g * uu) / det;
    let (du, dv) = (foot_way.x, foot_way.y);
    let along = FirstForm::of(a, c);
    let Vec2 { x, y } = along.raised(f, g) / along.det();
    let n = a.cross(c);
    let n = n * (s.way * out / n.norm());
    let two = |i: usize, j: usize, k: f64| n.dot(s.s[i][j]) * k;
    let (l, m, r) = (two(2, 0, 2.0), two(1, 1, 1.0), two(0, 2, 2.0));
    let bent = -(l * du * x + m * (du * y + dv * x) + r * dv * y);
    bent.is_finite().then_some(bent)
}

/// [`height`], the parameters of the foot known.
pub(crate) fn height_from(surface: &Surface, out: f64, b: Jet3, foot: Vec2) -> Option<(Jet, Jet3)> {
    let s = Local::of(surface, foot)?;
    let ([uu, uv, vv], det) = foot_slopes(&s, b.value(), s.d1_at(foot.x, foot.y))?;
    let (mut u, mut v) = (Jet::constant(foot.x), Jet::constant(foot.y));
    for _ in 0..ORDERS {
        let (p, a, c) = s.d1(u, v);
        let (f, g) = ((b - p).dot(a), (b - p).dot(c));
        u = u - (f * vv - g * uv) * (1.0 / det);
        v = v - (g * uu - f * uv) * (1.0 / det);
    }
    let (p, n) = s.jet(u, v);
    let n = n.times(out);
    Some(((b - p).dot(n), n))
}

/// A part of a spline face's grazing curves over the motion, read as one of the face's parameters,
/// `along` (0 for `u`, 1 for `v`), over the other and the instant: boxes of `(u, v, τ)`, touching,
/// in each of which the face's rate is proved monotone along `along`, rising in all or falling in
/// all, and outside of which, on the face, there are only other parts.
#[derive(Debug)]
pub(crate) struct Boxes {
    pub along: usize,
    pub rising: bool,
    pub boxes: Vec<([f64; 3], [f64; 3])>,
    /// The face's parameters and the motion's instants, which the boxes were sought over.
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// Over the boxes, in their order.
    tree: Bvh,
}

/// Boxes as [`Boxes`] has them, over the face's parameters and the motion's instants in turn.
type Spans = Vec<([f64; 3], [f64; 3])>;

fn tree_of(boxes: &Spans) -> Bvh {
    let boxes = boxes.iter().map(|&(lo, hi)| Aabb {
        min: Point3::from_array(lo),
        max: Point3::from_array(hi),
    });
    Bvh::of_boxes(boxes.collect())
}

impl Boxes {
    /// `boxes`, sought over `lo` to `hi`, parted into those that touch.
    pub(crate) fn parted(
        along: usize,
        rising: bool,
        boxes: Spans,
        (lo, hi): ([f64; 3], [f64; 3]),
    ) -> Vec<Arc<Boxes>> {
        let tree = tree_of(&boxes);
        let mut left = vec![true; boxes.len()];
        let mut out = Vec::new();
        for first in (0..boxes.len()).rev() {
            if !std::mem::take(&mut left[first]) {
                continue;
            }
            let mut own = vec![first];
            let mut k = 0;
            while k < own.len() {
                let mut near = Vec::new();
                tree.query(&tree.boxes()[own[k]], &mut near);
                near.sort_unstable();
                own.extend(near.into_iter().filter(|&b| std::mem::take(&mut left[b])));
                k += 1;
            }
            let boxes: Spans = own.into_iter().map(|b| boxes[b]).collect();
            out.push(Arc::new(Boxes {
                along,
                rising,
                tree: tree_of(&boxes),
                boxes,
                lo,
                hi,
            }));
        }
        out
    }

    fn uv<T>(&self, y: T, x: T) -> (T, T) {
        if self.along == 0 { (y, x) } else { (x, y) }
    }

    /// Whether `uv`'s parameter solved for is one of the face's.
    pub(crate) fn reaches(&self, uv: Vec2) -> bool {
        let y = if self.along == 0 { uv.x } else { uv.y };
        (self.lo[self.along]..=self.hi[self.along]).contains(&y)
    }

    /// `uv` with `x` for the parameter not solved for.
    pub(crate) fn beside(&self, uv: Vec2, x: f64) -> Vec2 {
        let y = if self.along == 0 { uv.x } else { uv.y };
        let (u, v) = self.uv(y, x);
        Vec2::new(u, v)
    }

    /// The parameter solved for at the instant `q.x` and the other parameter `q.y`: the zero of
    /// the rate in a box that holds them. Past the face's own border, or the motion's ends, the
    /// curve goes on as the surface's polynomial does: Newton's method follows it from the nearest
    /// point of the border the boxes give, its rate's slope keeping its sense. `None` where no box
    /// holds a zero there, where two hold different ones, or where the curve is not followed.
    fn solve(&self, surface: &Surface, motion: &Motion, q: Vec2) -> Option<f64> {
        let other = 1 - self.along;
        let at = Vec2::new(
            q.x.clamp(self.lo[2], self.hi[2]),
            q.y.clamp(self.lo[other], self.hi[other]),
        );
        let tw = motion.body_twist(at.x);
        let rate = |y: f64| {
            let (u, v) = self.uv(y, at.y);
            surface.normal(u, v).dot(tw.at(surface.eval(u, v)))
        };
        let sense = if self.rising { 1.0 } else { -1.0 };
        let mut found: Option<(f64, f64, f64)> = None;
        // Where no box holds a zero the curve may have left the face across `along`'s own border.
        let mut past: Option<(f64, f64)> = None;
        // Those over `at`, in their order.
        let line = |end: f64| {
            let (u, v) = self.uv(end, at.y);
            Point3::new(u, v, at.x)
        };
        let mut over = Vec::new();
        self.tree.query(
            &Aabb {
                min: line(f64::NEG_INFINITY),
                max: line(f64::INFINITY),
            },
            &mut over,
        );
        over.sort_unstable();
        for (lo, hi) in over.into_iter().map(|k| &self.boxes[k]) {
            let (a, b) = (lo[self.along], hi[self.along]);
            let (fa, fb) = (rate(a) * sense, rate(b) * sense);
            if fa <= 0.0 && fb >= 0.0 {
                let y = if fa == 0.0 {
                    a
                } else if fb == 0.0 {
                    b
                } else {
                    brent::root(&mut |y| rate(y), (a, fa * sense), (b, fb * sense), 0.0)
                };
                // The rate has one zero in a box: another box's is the same where either box holds
                // the other's too, as where the two share a side.
                if let Some((z, lo, hi)) = found
                    && !(a..=b).contains(&z)
                    && !(lo..=hi).contains(&y)
                {
                    return None;
                }
                found = Some((y, a, b));
            }
            for (end, f) in [(a, fa), (b, -fb)] {
                let border = end == self.lo[self.along] || end == self.hi[self.along];
                if border && f > 0.0 && past.is_none_or(|p| f < p.1) {
                    past = Some((end, f));
                }
            }
        }
        let found = found.map(|f| f.0);
        if at == q && found.is_some() {
            return found;
        }
        let inside = found.is_some();
        let mut y = found.or(past.map(|p| p.0))?;
        let tw = motion.body_twist(q.x);
        let mut last = f64::INFINITY;
        loop {
            let (u, v) = self.uv(y, q.y);
            let (ju, jv) = self.uv(Jet::var(0, y), Jet::constant(q.y));
            let (p, n) = Local::of(surface, Vec2::new(u, v))?.jet(ju, jv);
            let k = Jet3::constant;
            let f = n.dot(k(tw.omega).cross(p) + k(tw.v));
            let slope = f.grad()[0];
            let step = f.value() / slope;
            if !(slope * sense > 0.0 && step.is_finite()) {
                return None;
            }
            // Each step kept is shorter than the last, down to rounding.
            if step.abs() >= last {
                break;
            }
            last = step.abs();
            y -= step;
        }
        // On the face the boxes hold every zero: one found there outside them is another's. Both
        // the last step and the border are read as places on the surface.
        let (u, v) = self.uv(y, q.y);
        let (_, du, dv) = surface.d1(u, v);
        let round = tol::param(self.uv(du, dv).0.norm());
        let held = y > self.lo[self.along] + round && y < self.hi[self.along] - round;
        (last <= round && (inside || at != q || !held)).then_some(y)
    }

    /// The face's parameters at `q`, as jets in its two coordinates, under the body twist jets
    /// `tw` there.
    pub(super) fn uv_jet(
        &self,
        surface: &Surface,
        motion: &Motion,
        tw: (Jet3, Jet3),
        q: Vec2,
    ) -> Option<(Jet, Jet)> {
        let y0 = self.solve(surface, motion, q)?;
        let (u0, v0) = self.uv(y0, q.y);
        let s = Local::of(surface, Vec2::new(u0, v0))?;
        let x = Jet::var(1, q.y);
        let rate = |y: Jet| {
            let (u, v) = self.uv(y, x);
            let (p, n) = s.jet(u, v);
            n.dot(tw.0.cross(p) + tw.1)
        };
        let slope = rate(Jet::var(2, y0)).grad()[2];
        if slope == 0.0 || !slope.is_finite() {
            return None;
        }
        let step = |y: Jet, _| y - rate(y) * (1.0 / slope);
        Some(self.uv((0..ORDERS).fold(Jet::constant(y0), step), x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom;

    /// Two quarters of a circle of radius 5 as one rational curve, its second a piece `long` for the
    /// first's 1 and turned by `turn` about where they meet: its slope there jumps by `|c'|·sin(turn)`,
    /// and that of the surface it is drawn out to with it. Not turned, the quarters are smooth however
    /// long, though their slopes are not the same. So is a ruled surface between two such, whose weights
    /// at one end are twice those at the other.
    #[test]
    fn a_splines_slope_jumps_by_what_its_pieces_are_turned() {
        let w = 0.5f64.sqrt();
        for (long, turn) in [
            (1.0, 0.0),
            (1.0, 1e-9),
            (3.0, 0.0),
            (0.01, -1e-6),
            (3.0, 0.1),
        ] {
            let (s, c) = f64::sin_cos(turn);
            let past =
                |x: f64, y: f64| Vec3::new(5.0 * (x * c - y * s), 5.0 * (1.0 + x * s + y * c), 0.0);
            let ctrl = vec![
                Vec3::new(5.0, 0.0, 0.0),
                Vec3::new(5.0, 5.0, 0.0),
                Vec3::new(0.0, 5.0, 0.0),
                past(-1.0, 0.0),
                past(-1.0, -1.0),
            ];
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0 + long, 1.0 + long, 1.0 + long];
            // The slope at the end of a quarter: `2w·5` over its piece.
            let want = 10.0 * w / long * turn.sin().abs();
            let near = |got: f64| (got - want).abs() <= 1e-13 / long + 0.01 * want;
            let weights = vec![1.0, w, 1.0, w, 1.0];
            let curve =
                geom::NurbsCurve::new(2, knots.clone(), ctrl.clone(), Some(weights.clone()));
            let drawn = Surface::Extrusion(Box::new(geom::Extrusion {
                curve: Curve::Nurbs(Box::new(curve.unwrap())),
                dir: Vec3::Z,
            }));
            let (lo, hi) = (Vec2::new(0.0, 0.0), Vec2::new(1.0 + long, 1.0));
            let got = jumps(&drawn, lo, hi).unwrap();
            assert!(near(got.x) && got.y == 0.0, "{got:?}, {want:e}");
            let up = ctrl.iter().map(|&p| p + Vec3::Z);
            let twice = weights.iter().map(|w| 2.0 * w);
            let ruled = geom::NurbsSurface::new(
                (1, 2),
                (vec![0.0, 0.0, 1.0, 1.0], knots),
                (2, 5),
                ctrl.iter().copied().chain(up).collect(),
                Some(weights.iter().copied().chain(twice).collect()),
            );
            let ruled = Surface::Nurbs(Box::new(ruled.unwrap()));
            let (lo, hi) = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0 + long));
            let got = jumps(&ruled, lo, hi).unwrap();
            assert!(near(got.y) && got.x == 0.0, "{got:?}, {want:e}");
            // A jump off the face is none of its.
            assert_eq!(jumps(&ruled, lo, Vec2::new(1.0, 1.0)), Some(Vec2::ZERO));
        }
    }

    /// A solved grazing sheet takes its place from the rate, so its point's third derivatives need the
    /// normal's. They are read here against differences of the normal's second along each parameter, on a
    /// rational surface of degrees 3 and 4, inside a span, where its fourth derivatives count.
    #[test]
    fn a_spline_faces_normal_is_a_jet_to_the_third_order() {
        let ctrl: Vec<Point3> = (0..5)
            .flat_map(|i| (0..6).map(move |j| (f64::from(i), f64::from(j))))
            .map(|(i, j)| Point3::new(i, j + 0.1 * i * i, (1.3 * i + 0.4).sin() * (0.9 * j).cos()))
            .collect();
        let weights = (0..30).map(|k| 1.0 + 0.3 * f64::from(k % 4)).collect();
        let knots = |p: usize, mid: f64| [vec![0.0; p + 1], vec![mid], vec![1.0; p + 1]].concat();
        let surface = geom::NurbsSurface::new(
            (3, 4),
            (knots(3, 0.6), knots(4, 0.3)),
            (5, 6),
            ctrl,
            Some(weights),
        );
        let surface = Surface::Nurbs(Box::new(surface.unwrap()));
        let normal = |u: f64, v: f64| {
            let s = Local::of(&surface, Vec2::new(u, v)).unwrap();
            let (p, n) = s.jet(Jet::var(0, u), Jet::var(1, v));
            assert!(p.value().dist(surface.eval(u, v)) < 1e-13);
            n
        };
        let of = |n: &Jet3, by: [u8; 3]| Vec3::new(n.x.d(by), n.y.d(by), n.z.d(by));
        let (u, v, h) = (0.35, 0.7, 1e-4);
        let at = normal(u, v);
        for (i, j) in [(3, 0), (2, 1), (1, 2), (0, 3)] {
            let (by, less, du, dv) = if i > 0 {
                ([i, j, 0], [i - 1, j, 0], h, 0.0)
            } else {
                ([i, j, 0], [i, j - 1, 0], 0.0, h)
            };
            let (a, b) = (normal(u - du, v - dv), normal(u + du, v + dv));
            let want = (of(&b, less) - of(&a, less)) * (0.5 / h);
            let got = of(&at, by);
            assert!(
                got.dist(want) <= 1e-5 * want.norm(),
                "{by:?}: {got:?} for {want:?}"
            );
        }
    }
}
