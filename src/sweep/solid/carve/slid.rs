//! Spline faces a motion slides along their own parameter lines, continued past their ends.
//!
//! On a slide, a turn or a screw the points of the body all move along the flow `V(p) = ω × p + v` of
//! one steady twist. Where a face `X(u, v)` has `X_u = k·V(X)` all over for a number `k`, each of
//! its lines along `u` is run through by the flow: `X(u, v) = F(k·(u − u₀))·X(u₀, v)`, `F` the flow, and
//! that says how the surface goes on past the face's ends, with the face's own parameters, though
//! the spline itself ends there. A thread's flanks on its own screw are such, and the sides of what a
//! profile is turned or slid into.
//!
//! A spline follows the flow only to a tolerance, which is bounded, not sampled. Over a piece, a
//! rational Bézier patch `X = x/w`, the vector `w²·(X_u − k·V(X)) = x_u·w − x·w_u − k·w·(ω × x + w·v)`
//! is a polynomial, no longer than its longest control value, so `|X_u − k·V(X)| ≤ ε` for `ε` that over the
//! least of `w²`. The flow moves points without changing the distances between them, so two paths
//! that start at one point, one the flow's and one off its speed by `ε`, stand no more than
//! `ε·|u − u₀|` apart. A face is taken where that is within `tol::LINEAR` for its whole length.
//!
//! The solid is then bounded by the continued surface, a spline fitted to `F(k·(u − u₀))·X(u₀, v)`,
//! where the face itself as the motion carries it lies within that bound and the fit's tolerance
//! of it: what is built is the sweep to `tol::LINEAR`, as where [`Motion::keeps`] reads a frame.

use super::bend::{Net3, each, longest, sum};
use crate::{
    geom::{NurbsSurface, Surface, bernstein::Net},
    math::{Point3, Vec2, Vec3},
    sweep::solid::{motion::Motion, moving::fit},
    tol,
};
use std::f64::consts::TAU;

/// A face's surface continued past it.
pub(super) struct Continued {
    pub surface: Surface,
    /// The parameters it runs over: those the face covers over the motion, and those of the body's
    /// frame that come to stand at any of them.
    pub lo: Vec2,
    pub hi: Vec2,
    pub flow: Flow,
}

/// How a motion runs over the parameters of a surface it slides along itself: along u or along v,
/// and how far on it takes each point.
#[derive(Clone, Copy, Debug)]
pub(super) struct Flow {
    pub along_u: bool,
    pub ahead: f64,
}

/// The surface of `n` continued along the motion's flow over all that the face over the parameters
/// `lo` to `hi` covers; `None` where the flow is not steady, does not
/// run along `n`'s parameter lines, or takes the face round into itself.
pub(super) fn continued(
    n: &NurbsSurface,
    motion: &Motion,
    (lo, hi): (Vec2, Vec2),
) -> Option<Continued> {
    // One flow over the whole motion.
    if !matches!(
        motion,
        Motion::Slide(_) | Motion::Turn { .. } | Motion::Screw { .. }
    ) {
        return None;
    }
    [true, false]
        .into_iter()
        .find_map(|along_u| along(n, motion, (lo, hi), along_u))
}

fn along(
    n: &NurbsSurface,
    motion: &Motion,
    (lo, hi): (Vec2, Vec2),
    along_u: bool,
) -> Option<Continued> {
    let tw = motion.body_twist(0.0);
    let turned = |q: Vec2| if along_u { q } else { Vec2::new(q.y, q.x) };
    let (l, h) = (turned(lo), turned(hi));
    let mid = (lo + hi) * 0.5;
    let (p, xu, xv) = n.d1(mid.x, mid.y);
    let v = tw.at(p);
    let k = (if along_u { xu } else { xv }).dot(v) / v.dot(v);
    let ahead = k.recip();
    if !ahead.is_finite() {
        return None;
    }
    let mut off = 0.0f64;
    for bz in n.beziers() {
        off = off.max(astray(
            bz.shape(),
            bz.points(),
            (bz.lo, bz.hi),
            (tw.omega, tw.v),
            k,
            along_u,
        )?);
    }
    if off * (h.x - l.x) > tol::LINEAR {
        return None;
    }
    // The motion takes each point `ahead` on along its line, and what of the body stands at a place
    // it covers may be a point as far back.
    let (from, to) = (l.x - ahead.abs(), h.x + ahead.abs());
    if matches!(motion, Motion::Turn { .. }) && (to - from) * k.abs() * motion.turns() >= TAU {
        return None;
    }
    let back = motion.rate(0.0).0.inverse();
    let flow = |u: f64| motion.rate(k * (u - l.x)).0.then(&back);
    let line = n.iso_curve(along_u, l.x);
    let (a, b) = (Vec2::new(from, l.y), Vec2::new(to, h.y));
    let made = fit::carried_rational(&line, &flow, a, b, &[], &[]).ok()??;
    let made = match made {
        Surface::Nurbs(s) if !along_u => Surface::Nurbs(Box::new(across(&s)?)),
        s => s,
    };
    Some(Continued {
        surface: made,
        lo: turned(a),
        hi: turned(b),
        flow: Flow { along_u, ahead },
    })
}

/// No less than `|X_u − k·V(X)|` over a piece, or `X_v` for `X_u`.
fn astray(
    (rows, cols): (usize, usize),
    points: &[[f64; 4]],
    (lo, hi): (Vec2, Vec2),
    (omega, v): (Vec3, Vec3),
    k: f64,
    along_u: bool,
) -> Option<f64> {
    let net = |f: &dyn Fn(&[f64; 4]) -> f64| Net {
        rows,
        cols,
        c: points.iter().map(f).collect(),
    };
    let w = net(&|h| h[3]);
    let least = w.range().0;
    if least <= 0.0 {
        return None;
    }
    let x: Net3 = [0, 1, 2].map(|i| net(&|h| h[i]));
    // Homogeneous: `w·V(X)`, linear in the point's coordinates and its weight.
    let flow: Net3 = [0, 1, 2].map(|i| {
        net(&|h| {
            let p = omega.cross(Vec3::new(h[0], h[1], h[2])) + v * h[3];
            [p.x, p.y, p.z][i]
        })
    });
    let width = if along_u { hi.x - lo.x } else { hi.y - lo.y };
    let d = |n: &Net| n.derivative(along_u).scaled(width.recip());
    let dw = d(&w);
    let slope = sum(
        &each(&x, |n| d(n).times(&w)),
        &each(&x, |n| n.times(&dw)),
        -1.0,
    );
    // One, of degree one along the line: it raises the slope's degree to the flow's.
    let one = Net {
        rows: if along_u { 2 } else { 1 },
        cols: if along_u { 1 } else { 2 },
        c: vec![1.0; 2],
    };
    let slope = each(&slope, |n| n.times(&one));
    let off = sum(&slope, &each(&flow, |n| n.times(&w)), -k);
    Some(longest(&off) / (least * least))
}

/// The surface with its two parameters exchanged.
fn across(s: &NurbsSurface) -> Option<NurbsSurface> {
    let ((p, q), (ku, kv), (n, m)) = (s.degrees(), s.knots(), s.counts());
    let turned = |k: usize| (k % n) * m + k / n;
    let ctrl: Vec<Point3> = (0..n * m).map(|k| s.control_points()[turned(k)]).collect();
    let weights = s
        .weights()
        .map(|w| (0..n * m).map(|k| w[turned(k)]).collect());
    NurbsSurface::new((q, p), (kv.to_vec(), ku.to_vec()), (m, n), ctrl, weights).ok()
}
