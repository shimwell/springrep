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
    geom::{Curve, FirstForm, NurbsSurface, Surface, spline_piece},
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

/// A spline curve's point at the jet `t`; `None` for a curve that is no spline.
pub(super) fn curve_jet(c: &Curve, t: Jet) -> Option<Jet3> {
    // A closed curve's parameter runs on past its knots.
    let t = match (c.period(), c.domain()) {
        (Some(whole), (lo, hi)) if t.value() < lo || t.value() > hi => {
            t + -whole * ((t.value() - lo) / whole).floor()
        }
        _ => t,
    };
    let run = |p: usize, u: &[f64], n: usize, at: &dyn Fn(usize) -> Weighted| {
        let i = span(p, u, n, t.value());
        de_boor(p, u, i, t, (i - p..=i).map(at).collect())
    };
    let (x, w) = if let Some(c) = c.spline() {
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

/// The knots of a spline surface along `u` and along `v` strictly inside `lo` to `hi` at which a part of
/// its grazing set that is read as a graph of the coordinate `along` over the others ends.
///
/// The graph's own derivatives jump wherever it crosses one along that coordinate, askew of the other two,
/// each where the surface's of one order more does. A fit of cubics comes nearer such a line with the
/// square of its spans where the graph's second derivatives jump there, and no faster than its spans
/// where it has a crease, not with their fourth power: so it ends at every such knot where the surface's
/// third derivatives jump, if `own` says so. Where it is only the `steep` part, it also ends at a knot
/// of the other parameter where the surface's second do, across which the coordinate the rate is
/// steepest along may change.
pub(crate) fn breaks(
    surface: &NurbsSurface,
    along: usize,
    (own, steep): (bool, bool),
    (lo, hi): (Vec2, Vec2),
) -> [Vec<f64>; 2] {
    let of = |k: usize, knots: &[f64], (a, b): (f64, f64)| {
        let mut inner: Vec<f64> = (knots.iter().copied())
            .filter(|&t| t > a && t < b)
            .collect();
        inner.dedup();
        inner.retain(|&t| match k == along {
            true => own && parts(surface, k == 1, t, 3),
            false => steep && parts(surface, k == 1, t, 2),
        });
        inner
    };
    let (ku, kv) = surface.knots();
    [of(0, ku, (lo.x, hi.x)), of(1, kv, (lo.y, hi.y))]
}

/// Whether a spline surface's derivatives across its knot `t`, along `v` where so told or `u`, jump there
/// by enough to show, up to those of the order `order`: where the polynomial piece on one side, run on
/// over the next, departs from that by more than `tol::LINEAR` before its end by what they jump. A knot may
/// be repeated as often as the degree and the pieces be one surface all the same, as a long thread's are.
///
/// The jumps along the lines of the control net bound those on the surface, which are means of them.
fn parts(surface: &NurbsSurface, along_v: bool, t: f64, order: usize) -> bool {
    let ((p, q), (ku, kv), (n, m)) = (surface.degrees(), surface.knots(), surface.counts());
    let (degree, knots) = if along_v { (q, kv) } else { (p, ku) };
    let many = knots.iter().filter(|&&x| x == t).count();
    if many + order <= degree {
        return false;
    }
    // The control points that tell the two pieces beside the knot, and their knots.
    let Some((from, a)) = knots.iter().copied().enumerate().rfind(|k| k.1 < t) else {
        return false;
    };
    let Some(&b) = knots.get(from + many + 1) else {
        return false;
    };
    let (first, last) = (from - degree, from + many);
    let knots = &knots[first..=last + degree + 1];
    let wide = (t - a).max(b - t);
    let own = weighed(surface.control_points(), surface.weights());
    let lines = if along_v { n } else { m };
    let off = (0..lines).map(|line| {
        let net: Vec<[f64; 4]> = (first..=last)
            .map(|k| {
                let (p, w) = own(if along_v { line * m + k } else { k * m + line });
                [p.x * w, p.y * w, p.z * w, w]
            })
            .collect();
        let (_, mut low) = spline_piece(degree, knots, &net, (a, t));
        let (_, high) = spline_piece(degree, knots, &net, (t, b));
        low.reverse();
        // Told from the point at the knot, so that weights that jump by themselves count for nothing.
        let at = high[0];
        let from = |h: &[f64; 4]| {
            let p = |k: usize| (h[k] - at[k] / at[3] * h[3]) / at[3];
            Vec3::new(p(0), p(1), p(2))
        };
        // The terms of a Bezier curve's series about its first end, over the way `x` of its own length:
        // the control points' differences there, each times the choices of so many of the degree.
        let terms = |pts: &[[f64; 4]], x: f64| -> Vec<Vec3> {
            let mut left: Vec<Vec3> = pts.iter().map(from).collect();
            let mut by = 1.0;
            (1..=order.min(degree))
                .map(|k| {
                    left = left.windows(2).map(|w| w[1] - w[0]).collect();
                    by *= x * (degree + 1 - k) as f64 / k as f64;
                    left[0] * by
                })
                .collect()
        };
        let (l, h) = (terms(&low, -wide / (t - a)), terms(&high, wide / (b - t)));
        l.iter().zip(&h).map(|(l, h)| (*l - *h).norm()).sum::<f64>()
    });
    let off = off.fold(0.0, f64::max);
    off > tol::LINEAR
}

/// The knots along `u` and along `v` between which a spline surface is one polynomial piece; none of any
/// other surface.
pub(crate) fn knots(surface: &Surface) -> [&[f64]; 2] {
    match surface {
        Surface::Extrusion(e) => match (e.curve.spline(), &e.curve) {
            (Some(c), _) => [c.knots(), &[]],
            (None, Curve::Nurbs(c)) => [c.knots(), &[]],
            _ => [&[], &[]],
        },
        Surface::Nurbs(s) => {
            let (ku, kv) = s.knots();
            [ku, kv]
        }
        _ => [&[], &[]],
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
    let (u, v) = foot_from(&s, b, foot)?;
    let (p, n) = s.jet(u, v);
    let n = n.times(out);
    Some(((b - p).dot(n), n))
}

/// The parameters of the point of a spline face nearest the body point `b`, `foot` those of its value,
/// or near them.
pub(crate) fn foot_jet(surface: &Surface, b: Jet3, foot: Vec2) -> Option<(Jet, Jet)> {
    let s = Local::of(surface, foot)?;
    foot_from(&s, b, foot)
}

/// [`foot_jet`] on the series `s` about `foot`.
fn foot_from(s: &Local, b: Jet3, foot: Vec2) -> Option<(Jet, Jet)> {
    let ([uu, uv, vv], det) = foot_slopes(s, b.value(), s.d1_at(foot.x, foot.y))?;
    let (mut u, mut v) = (Jet::constant(foot.x), Jet::constant(foot.y));
    for _ in 0..ORDERS {
        let (p, a, c) = s.d1(u, v);
        let (f, g) = ((b - p).dot(a), (b - p).dot(c));
        u = u - (f * vv - g * uv) * (1.0 / det);
        v = v - (g * uu - f * uv) * (1.0 / det);
    }
    Some((u, v))
}

/// A part of a spline face's grazing curves over the motion, read as one of the three coordinates
/// `(u, v, τ)`, `along` (0, 1 or 2), over the other two: boxes of the three, touching, in each of which
/// the face's rate is proved monotone along `along`, rising in all or falling in all, and outside of
/// which, on the face, there are only other parts.
#[derive(Debug)]
pub(crate) struct Boxes {
    pub along: usize,
    pub rising: bool,
    /// Those the part is made of, then those beside them.
    pub boxes: Vec<([f64; 3], [f64; 3])>,
    /// How many of them it is made of.
    own: usize,
    /// The face's parameters and the motion's instants, which the boxes were sought over.
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    /// Whether the part is only where the rate is steepest along `along` alone ([`Boxes::leaning`]).
    pub steep: bool,
    /// What each of the rate's slopes is taken times for that: the sides of the face's prism.
    share: [f64; 3],
    /// Along `u` and along `v`, the knots of the face at which the part ends below and above, where another
    /// goes on: its surface is the face's between them, and runs on past them as that does.
    knots: [[Option<f64>; 2]; 2],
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

/// How steeply a face's rate rises along each of `(u, v, τ)` at a grazing point, for one part of its
/// grazing set: its slopes there, each times its share, as a vector of length one, turned so that it
/// rises along the part's own; and the slopes of the three.
type Leaning = [(f64, [f64; 3]); 3];

impl Boxes {
    /// `boxes`, sought over `lo` to `hi`, parted into those that touch; and with each part, of the boxes
    /// `beside`, where the rate is as monotone but which belong to no part, those that touch it, so that
    /// it goes on a little past its own.
    pub(crate) fn parted(
        along: usize,
        rising: bool,
        (boxes, beside): (Spans, Spans),
        (lo, hi): ([f64; 3], [f64; 3]),
        (steep, share): (bool, [f64; 3]),
        knots: [[Option<f64>; 2]; 2],
    ) -> Vec<Arc<Boxes>> {
        let tree = tree_of(&boxes);
        let around = tree_of(&beside);
        let mut left = vec![true; boxes.len()];
        let mut out = Vec::new();
        for first in (0..boxes.len()).rev() {
            if !std::mem::take(&mut left[first]) {
                continue;
            }
            let mut own = vec![first];
            let mut past = Vec::new();
            let mut k = 0;
            while k < own.len() {
                let mut near = Vec::new();
                tree.query(&tree.boxes()[own[k]], &mut near);
                near.sort_unstable();
                own.extend(near.into_iter().filter(|&b| std::mem::take(&mut left[b])));
                around.query(&tree.boxes()[own[k]], &mut past);
                k += 1;
            }
            past.sort_unstable();
            past.dedup();
            let count = own.len();
            let mut boxes: Spans = own.into_iter().map(|b| boxes[b]).collect();
            boxes.extend(past.into_iter().map(|b| beside[b]));
            out.push(Arc::new(Boxes {
                along,
                rising,
                tree: tree_of(&boxes),
                boxes,
                own: count,
                lo,
                hi,
                steep,
                share,
                knots,
            }));
        }
        out
    }

    /// Which coordinates a sheet's two parameters are: the instant first, where it is one of them.
    pub(crate) fn others(&self) -> [usize; 2] {
        [[2, 1], [2, 0], [0, 1]][self.along]
    }

    /// The coordinates `(u, v, τ)` with `y` the one solved for and `q` the other two.
    pub(crate) fn at<T: Copy>(&self, y: T, q: [T; 2]) -> [T; 3] {
        let [a, b] = q;
        match self.along {
            0 => [y, b, a],
            1 => [b, y, a],
            _ => [a, b, y],
        }
    }

    /// A sheet's parameters at the face's `uv` at the instant `tau`.
    pub(crate) fn place(&self, uv: Vec2, tau: f64) -> Vec2 {
        let [a, b] = self.others().map(|k| [uv.x, uv.y, tau][k]);
        Vec2::new(a, b)
    }

    /// Whether the coordinate solved for, of the coordinates `at`, is one of the face's or the motion's.
    pub(crate) fn reaches(&self, at: [f64; 3]) -> bool {
        (self.lo[self.along]..=self.hi[self.along]).contains(&at[self.along])
    }

    /// The rate and its slope along `along` at the coordinates `at`; past the face's own parameters as
    /// its surface's polynomials go on.
    fn slope(&self, surface: &Surface, motion: &Motion, at: [f64; 3]) -> Option<(f64, f64)> {
        let [u, v, tau] = at;
        let on = |k: usize| {
            if k == self.along {
                Jet::var(0, at[k])
            } else {
                Jet::constant(at[k])
            }
        };
        let (p, n) = Local::of(surface, Vec2::new(u, v))?.jet(on(0), on(1));
        let (omega, vel) = if self.along == 2 {
            motion.body_twist_jet(on(2))?
        } else {
            let tw = motion.body_twist(tau);
            (Jet3::constant(tw.omega), Jet3::constant(tw.v))
        };
        let f = n.dot(omega.cross(p) + vel);
        Some((f.value(), f.grad()[0]))
    }

    /// The coordinate solved for at the other two, `q`: the zero of the rate in a box that holds them.
    /// Past the face's own border, or the motion's ends, the curve goes on as the surface's polynomial
    /// does: Newton's method follows it from the nearest point of the border the boxes give, its rate's
    /// slope keeping its sense. `None` where no box holds a zero there, where two hold different ones,
    /// or where the curve is not followed.
    fn solve(&self, surface: &Surface, motion: &Motion, q: Vec2) -> Option<f64> {
        let [a, b] = self.others();
        let at = Vec2::new(
            q.x.clamp(self.lo[a], self.hi[a]),
            q.y.clamp(self.lo[b], self.hi[b]),
        );
        // At the instant of `q`, where it is not the instant that is solved for.
        let tw = motion.body_twist(if self.along == 2 { self.lo[2] } else { at.x });
        let rate = |y: f64| {
            let [u, v, tau] = self.at(y, [at.x, at.y]);
            let own;
            let tw = if self.along == 2 {
                own = motion.body_twist(tau);
                &own
            } else {
                &tw
            };
            surface.normal(u, v).dot(tw.at(surface.eval(u, v)))
        };
        let sense = if self.rising { 1.0 } else { -1.0 };
        let mut found: Option<(f64, f64, f64)> = None;
        // Where no box holds a zero the curve may have left the face across `along`'s own border.
        let mut past: Option<(f64, f64)> = None;
        // Those over `at`, in their order.
        let line = |end: f64| Point3::from_array(self.at(end, [at.x, at.y]));
        let mut over = Vec::new();
        self.tree.query(
            &Aabb {
                min: line(f64::NEG_INFINITY),
                max: line(f64::INFINITY),
            },
            &mut over,
        );
        over.sort_unstable();
        for k in over {
            // What lies beside the part may be another's too.
            if k >= self.own && found.is_some() {
                break;
            }
            let (lo, hi) = &self.boxes[k];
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
        let mut last = f64::INFINITY;
        loop {
            let (f, slope) = self.slope(surface, motion, self.at(y, [q.x, q.y]))?;
            let step = f / slope;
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
        // the last step and the border are read as places on the surface, or on its way.
        let [u, v, tau] = self.at(y, [q.x, q.y]);
        let (p, du, dv) = surface.d1(u, v);
        let long = match self.along {
            0 => du.norm(),
            1 => dv.norm(),
            _ => motion.body_twist(tau).at(p).norm(),
        };
        let round = tol::param(long);
        let held = y > self.lo[self.along] + round && y < self.hi[self.along] - round;
        (last <= round && (inside || at != q || !held)).then_some(y)
    }

    /// The coordinates `(u, v, τ)` at `q`, as jets in its two.
    pub(super) fn jet(&self, surface: &Surface, motion: &Motion, q: Vec2) -> Option<[Jet; 3]> {
        let y0 = self.solve(surface, motion, q)?;
        let [u0, v0, _] = self.at(y0, [q.x, q.y]);
        let s = Local::of(surface, Vec2::new(u0, v0))?;
        let own = [Jet::var(0, q.x), Jet::var(1, q.y)];
        // The velocity does not change with a parameter solved for.
        let tw = match self.along {
            2 => None,
            _ => Some(motion.body_twist_jet(own[0])?),
        };
        let rate = |y: Jet| {
            let [u, v, tau] = self.at(y, own);
            let (omega, vel) = match tw {
                Some(tw) => tw,
                None => motion.body_twist_jet(tau)?,
            };
            let (p, n) = s.jet(u, v);
            Some(n.dot(omega.cross(p) + vel))
        };
        let slope = rate(Jet::var(2, y0))?.grad()[2];
        if slope == 0.0 || !slope.is_finite() {
            return None;
        }
        let mut y = Jet::constant(y0);
        for _ in 0..ORDERS {
            y = y - rate(y)? * (1.0 / slope);
        }
        Some(self.at(y, own))
    }

    /// See [`Leaning`]: at the coordinates `at` of a point of the face, with the shares given.
    fn leaning(
        &self,
        surface: &Surface,
        motion: &Motion,
        share: [f64; 3],
        at: [f64; 3],
    ) -> Option<Leaning> {
        let (p, n) = Local::of(surface, Vec2::new(at[0], at[1]))?
            .jet(Jet::var(0, at[0]), Jet::var(1, at[1]));
        let (omega, vel) = motion.body_twist_jet(Jet::var(2, at[2]))?;
        let f = n.dot(omega.cross(p) + vel);
        let sense = if self.rising { 1.0 } else { -1.0 };
        let [a, b, c] = [0, 1, 2].map(|k| f.diff(k) * (share[k] * sense));
        let over = (a * a + b * b + c * c).sqrt().recip();
        let out = [a, b, c].map(|x| x * over).map(|x| (x.value(), x.grad()));
        out.iter().all(|x| x.0.is_finite()).then_some(out)
    }

    /// The sides of the part of the grazing set that this is, where the rate is steepest along `along`
    /// alone: the rate's slope along another coordinate, the first or the second of [`Boxes::others`],
    /// there comes to as much as that along its own, with its sign (`true`) or against it. Those told by
    /// two or three are knots along `u` or `v`, below or above (`true`).
    const SIDES: [(usize, bool); 4] = [(0, false), (0, true), (1, false), (1, true)];

    /// Those of its sides told as this part's: of two parts that share a side the one along the
    /// lesser coordinate has it, or at a knot the one below.
    pub(crate) fn own_sides(&self) -> impl Iterator<Item = (usize, bool)> + '_ {
        self.sides().filter(|&(by, more)| match by {
            0 | 1 => self.along < self.others()[by],
            _ => more,
        })
    }

    /// All its sides; none where it is not parted so.
    pub(crate) fn sides(&self) -> impl Iterator<Item = (usize, bool)> + '_ {
        let knots = (0..2).flat_map(move |k| {
            [false, true].map(|more| self.knots[k][usize::from(more)].map(|_| (2 + k, more)))
        });
        (Self::SIDES.into_iter().filter(|_| self.steep)).chain(knots.flatten())
    }

    /// What is nothing on the side `(by, more)`, greater than nothing on the part's side of it where not
    /// `more` and less where so, at the coordinates `at` of a point of the face; and its slopes along them.
    ///
    /// The two slopes are each divided by the length of all three, so that it is smooth wherever the
    /// grazing set is, and tells the way across a side as an angle does.
    pub(crate) fn side(
        &self,
        surface: &Surface,
        motion: &Motion,
        at: [f64; 3],
        (by, more): (usize, bool),
    ) -> Option<(f64, [f64; 3])> {
        let share = self.share;
        if by > 1 {
            let k = by - 2;
            let mut slopes = [0.0; 3];
            slopes[k] = 1.0 / share[k];
            let t = self.knots[k][usize::from(more)]?;
            return Some(((at[k] - t) / share[k], slopes));
        }
        let e = self.leaning(surface, motion, share, at)?;
        let (own, other) = (e[self.along], e[self.others()[by]]);
        let way = if more { -1.0 } else { 1.0 };
        let slopes = std::array::from_fn(|k| other.1[k] + way * own.1[k]);
        Some((other.0 + way * own.0, slopes))
    }

    /// How far past the knots the part ends at the coordinates `at` lie, as a share of the face's own
    /// parameters, zero between them; those along `u` or `v` left out where `but` names them.
    pub(crate) fn past_knots(&self, at: [f64; 3], but: Option<usize>) -> f64 {
        let share = self.share;
        (0..2)
            .filter(|&k| but != Some(2 + k))
            .flat_map(|k| {
                let [lo, hi] = self.knots[k];
                let below = lo.map_or(0.0, |t| t - at[k]);
                [below, hi.map_or(0.0, |t| at[k] - t)].map(|x| x / share[k])
            })
            .fold(0.0, f64::max)
    }

    /// How far past the part's sides the coordinates `at` of a grazing point of the face lie, in what
    /// [`Boxes::side`] tells, zero inside; those of the one other coordinate left out where `but` names
    /// it. Zero where it is not parted so.
    pub(crate) fn past(
        &self,
        surface: &Surface,
        motion: &Motion,
        at: [f64; 3],
        but: Option<usize>,
    ) -> Option<f64> {
        if !self.steep {
            return Some(self.past_knots(at, but));
        }
        let share = self.share;
        let e = self.leaning(surface, motion, share, at)?;
        let own = e[self.along].0;
        let others = self.others();
        let asked = (0..2).filter(|&k| but != Some(k));
        // Where the rate runs the other way along `along` it is another part's.
        Some(
            asked
                .map(|k| e[others[k]].0.abs() - own)
                .fold((-own).max(self.past_knots(at, but)), f64::max),
        )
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
