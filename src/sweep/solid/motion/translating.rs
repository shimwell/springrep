//! A path translated without turning ([`Motion::Translate`](super::Motion::Translate)): its place and its
//! derivatives at an instant, as jets, and bounded over a stretch.
//!
//! The body is moved by `g(τ) = c(t) − c(t₀)`, `t = t₀ + τ·Δ`, so its twist is `(0, Δ·c′(t))` in
//! its own frame as in the world's, and `|g⁽ᵏ⁾| = Δᵏ·|c⁽ᵏ⁾|`. A line and a conic have their
//! derivatives in closed form, and a spline by the differences of its control points. Of a rational
//! one, `c = a/w` over the numerator `a` and the weight `w`, Leibniz's rule on `a = w·c` gives
//! `c⁽ᵏ⁾ = (a⁽ᵏ⁾ − Σ C(k,j)·w⁽ʲ⁾·c⁽ᵏ⁻ʲ⁾)/w`, `j` from 1 to `k` (L. Piegl and W. Tiller, "The NURBS
//! Book", 2nd ed., 1997, sec. 4.3).
//!
//! What is asked of the path ([`validate`]) is that it be twice continuously differentiable along
//! its parameter. The grazing curve at an instant is read from the body's velocity, so from `c′`,
//! and the surface it sweeps moves along `τ` at a rate that takes `c″`: where that jumps the swept
//! face has a crease in its parameters no one smooth sheet is fitted over. The carve bounds the
//! placement undone to its fourth derivative and solves on the third, so it takes a path with no
//! knot inside the range alone ([`super::Motion::back_bounds`]).

use super::raised;
use crate::{
    Error, Result,
    error::invalid,
    geom::{Curve, MAX_NURBS_DEGREE, basis_derivatives, spline_piece},
    math::{Point3, Vec3},
    numeric::jet::{Jet, Jet3},
    sweep::solid::funnel::{iv::Iv, span_bounds},
    tol,
};

/// `C(k, j)`, `k` and `j` to the fifth.
const CHOOSE: [[f64; 6]; 6] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 3.0, 3.0, 1.0, 0.0, 0.0],
    [1.0, 4.0, 6.0, 4.0, 1.0, 0.0],
    [1.0, 5.0, 10.0, 10.0, 5.0, 1.0],
];

/// A path by what its derivatives are read from.
enum Form<'a> {
    Line(Point3, Vec3),
    /// `o + x·cos t + y·sin t`.
    Round(Point3, Vec3, Vec3),
    Spline(Spline<'a>),
}

/// A spline over its domain, one that runs round among them: there its knots and control points say
/// the same as an open one's.
struct Spline<'a> {
    p: usize,
    knots: &'a [f64],
    ctrl: &'a [Vec3],
    weights: Option<&'a [f64]>,
}

fn form(path: &Curve) -> Form<'_> {
    match path {
        Curve::Line(l) => Form::Line(l.origin, l.dir),
        Curve::Circle(c) => Form::Round(c.frame.origin, c.frame.x * c.radius, c.frame.y * c.radius),
        Curve::Ellipse(e) => Form::Round(e.frame.origin, e.frame.x * e.major, e.frame.y * e.minor),
        Curve::Nurbs(n) => Form::Spline(Spline {
            p: n.degree(),
            knots: n.knots(),
            ctrl: n.control_points(),
            weights: n.weights(),
        }),
        Curve::BSpline(b) => Form::Spline(Spline {
            p: b.degree(),
            knots: b.knots(),
            ctrl: b.control_points(),
            weights: None,
        }),
        // Where such a curve is, is where the spline fitted to it is.
        Curve::Intersection(c) => Form::Spline(Spline {
            p: c.approx.degree(),
            knots: c.approx.knots(),
            ctrl: c.approx.control_points(),
            weights: None,
        }),
    }
}

/// The part of a spline's span that some parameters meet.
struct Piece {
    /// The span, and the parameters met.
    span: (f64, f64),
    over: Iv,
    /// The span's control points as a Bézier curve, homogeneous and less a point.
    ctrl: Vec<[f64; 4]>,
}

impl Spline<'_> {
    fn domain(&self) -> (f64, f64) {
        (self.knots[self.p], self.knots[self.ctrl.len()])
    }

    /// The place and the first `nd` derivatives at `t`, by the span that starts there where `t` is
    /// a knot, or with `before` by the one that ends there.
    fn at(&self, t: f64, nd: usize, before: bool) -> [Vec3; 6] {
        let (p, n) = (self.p, self.ctrl.len());
        let (lo, hi) = self.domain();
        let inner = &self.knots[p..=n];
        let i = if t > lo && (before || t >= hi) {
            inner.partition_point(|&k| k < t.min(hi))
        } else {
            inner.partition_point(|&k| k <= t.max(lo))
        };
        let i = p + i - 1;
        if p < 4 {
            self.blend(&basis_derivatives::<4>(p, self.knots, i, t, nd), i, nd)
        } else {
            let basis = basis_derivatives::<{ MAX_NURBS_DEGREE + 1 }>(p, self.knots, i, t, nd);
            self.blend(&basis, i, nd)
        }
    }

    fn blend<const N: usize>(&self, basis: &[[f64; N]; N], i: usize, nd: usize) -> [Vec3; 6] {
        let first = i - self.p;
        let mut a = [Vec3::ZERO; 6];
        let mut w = [0.0; 6];
        for k in 0..=nd.min(self.p) {
            for (j, &b) in basis[k][..=self.p].iter().enumerate() {
                let by = b * self.weights.map_or(1.0, |w| w[first + j]);
                a[k] += self.ctrl[first + j] * by;
                w[k] += by;
            }
        }
        if self.weights.is_none() {
            return a;
        }
        let mut c = [Vec3::ZERO; 6];
        for k in 0..=nd {
            let less = (1..=k).fold(a[k], |s, j| s - c[k - j] * (CHOOSE[k][j] * w[j]));
            c[k] = less / w[0];
        }
        c
    }

    /// Its spans that `s` meets, less the point `from`, the first and the last taken to run on past
    /// the ends of its domain.
    fn spans(&self, s: Iv, from: Point3) -> Vec<Piece> {
        let n = self.ctrl.len();
        let pts: Vec<[f64; 4]> = (self.ctrl.iter().enumerate())
            .map(|(i, &q)| {
                let w = self.weights.map_or(1.0, |w| w[i]);
                let d = (q - from) * w;
                [d.x, d.y, d.z, w]
            })
            .collect();
        let (lo, hi) = self.domain();
        (self.knots[self.p..=n].windows(2))
            .map(|w| (w[0], w[1]))
            .filter(|&(a, b)| a < b)
            .filter_map(|(a, b)| {
                let own = Iv {
                    lo: if a == lo { f64::NEG_INFINITY } else { a },
                    hi: if b == hi { f64::INFINITY } else { b },
                };
                s.meet(own).map(|over| Piece {
                    span: (a, b),
                    over,
                    ctrl: spline_piece(self.p, self.knots, &pts, (a, b)).1,
                })
            })
            .collect()
    }
}

/// The place and the first `nd` derivatives of `path` at `t`.
fn derivatives(path: &Curve, t: f64, nd: usize) -> [Vec3; 6] {
    let z = Vec3::ZERO;
    match form(path) {
        Form::Line(o, d) => [o + d * t, d, z, z, z, z],
        Form::Round(o, x, y) => {
            let (s, c) = t.sin_cos();
            let (a, b) = (x * c + y * s, y * c - x * s);
            [o + a, b, -a, -b, a, b]
        }
        Form::Spline(b) => b.at(t, nd, false),
    }
}

/// How far the body is moved at `tau`, and its velocity.
pub(super) fn place(path: &Curve, range: (f64, f64), tau: f64) -> (Vec3, Vec3) {
    let dt = range.1 - range.0;
    let [c, d, ..] = derivatives(path, range.0 + dt * tau, 1);
    (c - derivatives(path, range.0, 0)[0], d * dt)
}

/// [`place`] at `tau`, a jet: each by its series in what the parameter is off by.
pub(super) fn jets(path: &Curve, range: (f64, f64), tau: Jet) -> (Jet3, Jet3) {
    let dt = range.1 - range.0;
    let at = derivatives(path, range.0 + dt * tau.value(), 5);
    let off = (tau - Jet::constant(tau.value())) * dt;
    let der = |m: usize| {
        let d = |n: usize| Jet3::constant(at[m + n]);
        let second = (d(2) + d(3).times(1.0 / 3.0).scale(off)).times(0.5);
        d(0) + (d(1) + second.scale(off)).scale(off)
    };
    let start = Jet3::constant(derivatives(path, range.0, 0)[0]);
    (der(0) - start, der(1).times(dt))
}

/// Bounds over the parameters `s` of the path's place from where it is at `from`, and of its first
/// five derivatives. Across a knot they are those of the pieces either side, joined. `None` where a
/// rational path's weight is not told from none.
pub(in crate::sweep::solid) fn bounds(path: &Curve, from: f64, s: Iv) -> Option<[[Iv; 3]; 6]> {
    let start = derivatives(path, from, 0)[0];
    let each = |f: &dyn Fn(usize) -> Iv| -> [Iv; 3] { std::array::from_fn(f) };
    let zero = [Iv::ZERO; 3];
    match form(path) {
        Form::Line(_, d) => {
            let by = s.sub(Iv::point(from));
            let [place, rate] = [by, Iv::point(1.0)].map(|k| each(&|i| k.scale(d[i])));
            Some([place, rate, zero, zero, zero, zero])
        }
        Form::Round(o, x, y) => {
            let (c, n) = (s.cos(), s.sin());
            let a = each(&|i| c.scale(x[i]).add(n.scale(y[i])));
            let b = each(&|i| c.scale(y[i]).sub(n.scale(x[i])));
            // The center less the start is the way in from it, rounded as the two are.
            let round = 4.0 * f64::EPSILON * (o.norm() + start.norm());
            let place = each(&|i| a[i].add(Iv::point(o[i] - start[i])).spread(round));
            let less = |v: [Iv; 3]| v.map(Iv::neg);
            Some([place, b, less(a), less(b), a, b])
        }
        Form::Spline(b) => {
            let mut all: Option<[[Iv; 3]; 6]> = None;
            for Piece { span, over, ctrl } in b.spans(s, start) {
                // A knot put in `p` times at each end, and the start's taking and the weight's.
                let steps = 2 * b.p + 2;
                let a = ctrl.iter().map(|h| Vec3::new(h[0], h[1], h[2])).collect();
                let mut c = span_bounds(a, span, over, steps);
                if b.weights.is_some() {
                    let w = ctrl.iter().map(|h| Vec3::new(h[3], 0.0, 0.0)).collect();
                    let w = span_bounds(w, span, over, steps).map(|w| w[0]);
                    let one = w[0].recip()?;
                    for k in 0..6 {
                        c[k] = each(&|i| {
                            let less =
                                |s: Iv, j: usize| s.sub(w[j].mul(c[k - j][i]).scale(CHOOSE[k][j]));
                            (1..=k).fold(c[k][i], less).mul(one)
                        });
                    }
                }
                all = Some(match all {
                    None => c,
                    Some(o) => std::array::from_fn(|k| each(&|i| o[k][i].hull(c[k][i]))),
                });
            }
            all
        }
    }
}

/// The most `|g|` and its first five derivatives along `τ` reach at the instants from `a` to `b`
/// that lie in the motion.
pub(super) fn sizes(path: &Curve, range: (f64, f64), (a, b): (f64, f64)) -> [f64; 6] {
    let dt = range.1 - range.0;
    let (a, b) = (a.clamp(0.0, 1.0), b.clamp(0.0, 1.0));
    let own = match form(path) {
        Form::Line(_, d) => [f64::INFINITY, d.norm(), 0.0, 0.0, 0.0, 0.0],
        Form::Round(_, x, y) => {
            let r = x.norm().max(y.norm());
            [2.0 * r, r, r, r, r, r]
        }
        Form::Spline(_) => {
            let most = |v: [Iv; 3]| v.iter().map(|x| x.mag() * x.mag()).sum::<f64>().sqrt();
            let s = Iv::new(range.0 + dt * a, range.0 + dt * b);
            bounds(path, range.0, s).map_or([f64::INFINITY; 6], |b| b.map(most))
        }
    };
    let mut g: [f64; 6] = std::array::from_fn(|k| raised(own[k] * dt.powi(k as i32)));
    if !matches!(form(path), Form::Spline(_)) {
        // It starts at nothing, and goes no farther than its speed, bounded all along, takes it.
        g[0] = g[0].min(raised(g[1] * b));
    }
    g
}

/// The least `w` with every derivative of `g` along `τ` no more than `wᵏ` times the most of `g`, and
/// every one of its speed no more than `wᵏ` times the most of that. Infinite for a rational path or
/// one of a degree past the fifth, whose higher derivatives are not read, and for one with a knot
/// inside the range, where they jump.
pub(super) fn quickness(path: &Curve, range: (f64, f64)) -> f64 {
    if let Form::Spline(b) = form(path)
        && (b.weights.is_some() || b.p > 5 || !path.breakpoints(range.0, range.1).is_empty())
    {
        return f64::INFINITY;
    }
    let g = sizes(path, range, (0.0, 1.0));
    (0..2)
        .flat_map(|m| (m + 1..6).map(move |k| (m, k)))
        .map(|(m, k)| (g[k] / g[m]).powf(1.0 / (k - m) as f64))
        .fold(0.0, f64::max)
}

/// The slide the body makes where the path runs along a line at one speed: where it is never farther
/// than [`tol::LINEAR`] from the slide between its ends, `|g″|/8` at the most.
pub(super) fn even(path: &Curve, range: (f64, f64)) -> Option<Vec3> {
    let bend = sizes(path, range, (0.0, 1.0))[2];
    let way = place(path, range, 1.0).0;
    (bend / 8.0 <= tol::LINEAR && way.norm() > tol::LINEAR).then_some(way)
}

/// The slide that takes the body to the places the path does, where it runs along a line and never
/// back: each of its control points over the range is within [`tol::LINEAR`] of the line between its
/// ends, and none short of the one before. The curve lies in the control points' hull and crosses a
/// plane no more often than their polygon does.
pub(super) fn straight(path: &Curve, range: (f64, f64)) -> Option<Vec3> {
    let Form::Spline(b) = form(path) else {
        return even(path, range);
    };
    let from = derivatives(path, range.0, 0)[0];
    let way = place(path, range, 1.0).0;
    let dir = way.unit().filter(|_| way.norm() > tol::LINEAR)?;
    let whole = Iv::new(range.0, range.1);
    let mut far = 0.0f64;
    for Piece { span, over, ctrl } in b.spans(whole, from) {
        let (ka, kb) = span;
        let ends = (over.lo.max(ka), over.hi.min(kb));
        if ends.0 >= ends.1 {
            continue;
        }
        let mut knots = vec![ka; b.p + 1];
        knots.extend(vec![kb; b.p + 1]);
        for h in spline_piece(b.p, &knots, &ctrl, ends).1 {
            let q = Vec3::new(h[0], h[1], h[2]) / h[3];
            let on = q.dot(dir);
            if q.cross(dir).norm() > tol::LINEAR || on < far - tol::LINEAR {
                return None;
            }
            far = far.max(on);
        }
    }
    Some(way)
}

/// Refuses a path the body cannot be translated along: over no range of it, or one with a break, a
/// corner, or a jump in its speed or in its second derivative inside the range.
///
/// A jump in the velocity is none where it is no more than [`tol::ANGULAR`] of the path's top speed,
/// and one in the second derivative where over a span beside it it changes the velocity by no more
/// than that.
pub(super) fn validate(path: &Curve, range: (f64, f64)) -> Result<()> {
    let dt = range.1 - range.0;
    if !(dt > 0.0 && dt.is_finite() && range.0.is_finite()) {
        return invalid("a path is translated over a range of it");
    }
    if let Form::Spline(b) = form(path) {
        let (lo, hi) = b.domain();
        if range.0 < lo || range.1 > hi {
            return invalid("a path is translated over a range inside its own");
        }
    }
    let g = sizes(path, range, (0.0, 1.0));
    if !g.iter().all(|x| x.is_finite()) {
        return invalid("a path translated has a place and a speed all along it");
    }
    if g[0] <= tol::LINEAR {
        return invalid("a path translated is longer than the tolerance");
    }
    let Form::Spline(b) = form(path) else {
        return Ok(());
    };
    let mut stops = vec![range.0];
    stops.extend(path.breakpoints(range.0, range.1));
    stops.push(range.1);
    let least = tol::ANGULAR * g[1] / dt;
    for w in stops.windows(3) {
        let (a, z) = (b.at(w[1], 2, true), b.at(w[1], 2, false));
        if a[0].dist(z[0]) > tol::LINEAR {
            return invalid("a path translated is broken at a knot");
        }
        if (z[1] - a[1]).norm() > least {
            let slow = a[1].norm().min(z[1].norm());
            let on = a[1].cross(z[1]).norm() <= least * slow && a[1].dot(z[1]) > 0.0;
            return if on {
                Err(Error::Unsupported(
                    "translating a path whose speed along its parameter jumps".into(),
                ))
            } else {
                invalid("a path translated has a corner")
            };
        }
        let span = (w[1] - w[0]).max(w[2] - w[1]);
        if (z[2] - a[2]).norm() * span > least {
            return Err(Error::Unsupported(
                "translating a path whose second derivative along its parameter jumps".into(),
            ));
        }
    }
    Ok(())
}
