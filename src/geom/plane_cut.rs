//! Where a curve meets a plane, exactly: lines and conics in closed form, splines, rational or
//! not, of any degree, by the hull of their control values and Bernstein subdivision.

use std::f64::consts::{PI, TAU};

use crate::geom::{Curve, Revolution};
use crate::math::{Aabb, Point3, Vec3};
use crate::tol;

fn meets(a: &Aabb, b: &Aabb) -> bool {
    (0..3).all(|k| a.min[k] <= b.max[k] && b.min[k] <= a.max[k])
}

/// The parameters in the open range `(t0, t1)` where curve `c` crosses the plane through `o`
/// with unit normal `n`, from beyond `tau` on one side to beyond it on the other: a curve that
/// only touches the plane, or reaches past it by no more than `tau`, crosses nothing. A line and
/// a conic are solved in closed form; a spline's signed distances to the plane are a spline
/// too, which lies within the hull of its control values, and is split until each piece either
/// stays on one side, proven so, or holds one crossing, which halving then locates. A knot span
/// whose control points' box misses `near` is passed over: the curve there lies in that box.
pub(crate) fn plane_crossings(
    c: &Curve,
    (t0, t1): (f64, f64),
    (o, n): (Point3, Vec3),
    tau: f64,
    near: &Aabb,
) -> Vec<f64> {
    let inside = |t: f64| t > t0 && t < t1;
    match c {
        Curve::Line(l) => {
            let (g0, gd) = (n.dot(l.origin - o), n.dot(l.dir));
            let (ga, gb) = (g0 + gd * t0, g0 + gd * t1);
            if ga.min(gb) < -tau && ga.max(gb) > tau {
                vec![-g0 / gd]
            } else {
                Vec::new()
            }
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            // g(t) = a + b cos t + s sin t, which swings a ± r.
            let (a, bc, bs) = conic_terms(c, o, n);
            let r = bc.hypot(bs);
            if a - r >= -tau || a + r <= tau {
                return Vec::new();
            }
            let (phase, half) = (bs.atan2(bc), (-a / r).acos());
            let mut out = Vec::new();
            for root in [phase - half, phase + half] {
                let mut k = ((t0 - root) / TAU).ceil();
                while root + k * TAU < t1 {
                    if inside(root + k * TAU) {
                        out.push(root + k * TAU);
                    }
                    k += 1.0;
                }
            }
            out.sort_by(f64::total_cmp);
            out
        }
        _ => {
            let parts = spline_parts(c).expect("a spline");
            spline_crossings(parts, (t0, t1), (o, n), tau, near)
        }
    }
}

/// A spline's degree, knots, control points, weights (`None` where all are equal) and period.
type SplineParts<'a> = (
    usize,
    &'a [f64],
    &'a [Point3],
    Option<&'a [f64]>,
    Option<f64>,
);

/// The parts of a B-spline, an intersection curve's spline or a rational spline; `None` for a
/// line or a conic.
fn spline_parts(c: &Curve) -> Option<SplineParts<'_>> {
    match c {
        Curve::BSpline(s) => Some((s.degree(), s.knots(), s.control_points(), None, s.period())),
        Curve::Intersection(x) => {
            let s = &x.approx;
            Some((s.degree(), s.knots(), s.control_points(), None, s.period()))
        }
        Curve::Nurbs(s) => Some((
            s.degree(),
            s.knots(),
            s.control_points(),
            s.weights(),
            s.period(),
        )),
        _ => None,
    }
}

#[cfg(test)]
thread_local! {
    /// How many control points this thread has read for a plane's crossings or a spline's travel.
    static CONTROL_VALUES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// How many control points this thread has read for a plane's crossings or a spline's travel.
#[cfg(test)]
pub(crate) fn control_values() -> usize {
    CONTROL_VALUES.with(std::cell::Cell::get)
}

/// The signed distances `wᵢ·n·(Pᵢ − o)` of a spline's weighted control points from the plane
/// through `o` with unit normal `n`, and the least weight. With positive weights the spline's
/// distance has the sign of the spline of these, and is at least as far from zero divided by the
/// least weight, so a band of `tau` about the plane is one of `tau` times that about these.
fn spline_values(parts: SplineParts<'_>, o: Point3, n: Vec3) -> (Vec<f64>, f64) {
    let g = (0..parts.2.len())
        .map(|j| control_value(parts, j, o, n))
        .collect();
    (g, least_weight(parts))
}

/// The `j`th of [`spline_values`].
fn control_value((_, _, ctrl, weights, _): SplineParts<'_>, j: usize, o: Point3, n: Vec3) -> f64 {
    #[cfg(test)]
    CONTROL_VALUES.with(|n| n.set(n.get() + 1));
    weights.map_or(1.0, |w| w[j]) * n.dot(ctrl[j] - o)
}

fn least_weight((_, _, _, weights, _): SplineParts<'_>) -> f64 {
    weights.map_or(1.0, |w| w.iter().copied().fold(f64::INFINITY, f64::min))
}

/// The knot spans a spline's parameters `(t0, t1)` run through, in order: each span's index, the
/// multiple of the period it is shifted by, and the stretch of `(t0, t1)` on it.
fn spline_spans(
    (p, knots, ctrl, _, period): SplineParts<'_>,
    (t0, t1): (f64, f64),
) -> impl Iterator<Item = (usize, f64, f64, f64)> + '_ {
    let count = ctrl.len();
    let lo = knots[p];
    let copies = match period {
        Some(per) => (
            ((t0 - lo) / per).floor() as i64,
            ((t1 - lo) / per).floor() as i64,
        ),
        None => (0, 0),
    };
    (copies.0..=copies.1).flat_map(move |copy| {
        let shift = period.map_or(0.0, |per| copy as f64 * per);
        let first = knots.partition_point(|&k| k <= t0 - shift).max(1) - 1;
        (first.max(p)..count)
            .take_while(move |&i| knots[i] + shift < t1)
            .filter_map(move |i| {
                let (a, z) = ((knots[i] + shift).max(t0), (knots[i + 1] + shift).min(t1));
                (z > a).then_some((i, shift, a, z))
            })
    })
}

/// A bound on how far spline `c` runs from parameter `lo` to `hi`, read off the control points of
/// the knot spans between them alone. `None` for a line or a conic, past the ends of an open spline,
/// over more than half the period of a closed one or across its seam, where its ends may meet only to
/// a tolerance, across a knot the spline may jump at, for weights so small or large that their
/// products with the points may lose their digits, and where `lo` to `hi` is no range of numbers.
///
/// With `A = Σ Nⱼwⱼ(Pⱼ − C)` over the span, `C` the point at `t`, the spline's rate there is `A′/w`,
/// and `A′` is a mean, by the functions of degree `p − 1`, of `p/(tⱼ₊ₚ − tⱼ)` times the differences
/// `wⱼ(Pⱼ − C) − wⱼ₋₁(Pⱼ₋₁ − C) = wⱼ(Pⱼ − Pⱼ₋₁) + (wⱼ − wⱼ₋₁)(Pⱼ₋₁ − C)` (Piegl and Tiller, *The
/// NURBS Book*, 2nd ed., 1997, §3.3 and §4.3). `C` lies in the hull of the span's points, so it is
/// no farther from any of them than their polygon is long, and `w` is at least their least weight.
///
/// A share of the polygon's length covers the rounding of the spline's evaluation about its points.
/// The rounding of the points' own coordinates, which counts for a small spline far from the origin,
/// is left to the caller.
pub(crate) fn spline_travel(c: &Curve, (lo, hi): (f64, f64)) -> Option<f64> {
    let (p, knots, ctrl, weights, period) = spline_parts(c)?;
    let (start, end) = (knots[p], knots[ctrl.len()]);
    let within = match period {
        Some(per) => (hi - start) - (lo - start) <= 0.5 * per,
        None => lo >= start && hi <= end,
    };
    if !(lo <= hi && within) {
        return None;
    }
    // The parameters the spline is evaluated at, to the bit: a knot moved by many periods to meet
    // `lo` and `hi` instead would round, and a narrow span be lost.
    let wrap = |t: f64| match period.map(|per| start + (t - start).rem_euclid(per)) {
        Some(w) if w >= end => start,
        Some(w) => w,
        None => t,
    };
    let (lo, hi) = (wrap(lo), wrap(hi));
    if hi < lo {
        return None;
    }
    let weight = |j: usize| weights.map_or(1.0, |w| w[j]);
    let mut travel = 0.0;
    let mut last = None;
    let first = knots.partition_point(|&k| k <= lo).max(p + 1) - 1;
    // The span that starts at `hi` counts too: the spline is evaluated on it there.
    for i in (first..ctrl.len()).take_while(|&i| knots[i] <= hi) {
        if knots[i] == knots[i + 1] {
            continue;
        }
        #[cfg(test)]
        CONTROL_VALUES.with(|n| n.set(n.get() + p + 1));
        if last.replace(i).is_some_and(|k| i > k + p)
            || (i - p..=i).any(|j| !(1e-250..=1e250).contains(&weight(j)))
        {
            return None;
        }
        let (mut least, mut polygon) = (weight(i - p), 0.0);
        let (mut speed, mut swing) = (0.0f64, 0.0f64);
        for j in i - p + 1..=i {
            let per = p as f64 / (knots[j + p] - knots[j]);
            let run = ctrl[j].dist(ctrl[j - 1]);
            speed = speed.max(per * weight(j) * run);
            swing = swing.max(per * (weight(j) - weight(j - 1)).abs());
            least = least.min(weight(j));
            polygon += run;
        }
        let length = knots[i + 1].min(hi) - knots[i].max(lo);
        travel += (speed + swing * polygon) / least * length + 1e-10 * polygon;
    }
    Some(travel)
}

/// The Bernstein coefficients over `(a, z)`, within span `i`, of the spline whose control values
/// `i − p` to `i` are `g`: its blossom at `a` and `z` (de Boor's algorithm, a different parameter
/// at each level).
fn span_bernstein(
    (p, knots, ..): SplineParts<'_>,
    g: &[f64],
    i: usize,
    (a, z): (f64, f64),
) -> Vec<f64> {
    let mut d = vec![0.0; p + 1];
    (0..=p)
        .map(|ends| {
            d.copy_from_slice(g);
            for r in 0..p {
                let t = if r < ends { z } else { a };
                for j in (r + 1..=p).rev() {
                    let k = i - p + j;
                    let span = knots[k + p - r] - knots[k];
                    let alpha = if span > 0.0 {
                        (t - knots[k]) / span
                    } else {
                        0.0
                    };
                    d[j] = (1.0 - alpha) * d[j - 1] + alpha * d[j];
                }
            }
            d[p]
        })
        .collect()
}

/// The polynomial with Bernstein coefficients `b` at `x` (de Casteljau).
fn bernstein_at(b: &[f64], x: f64) -> f64 {
    let mut small = [0.0; 16];
    let mut large = Vec::new();
    let row: &mut [f64] = if b.len() <= small.len() {
        &mut small[..b.len()]
    } else {
        large.extend_from_slice(b);
        &mut large
    };
    row.copy_from_slice(b);
    for k in (1..row.len()).rev() {
        for j in 0..k {
            row[j] = row[j] * (1.0 - x) + row[j + 1] * x;
        }
    }
    row[0]
}

/// The Bernstein coefficients of the polynomial `b` over `[0, s]` and `[s, 1]` (de Casteljau).
fn bernstein_split(b: &[f64], s: f64) -> (Vec<f64>, Vec<f64>) {
    let last = b.len() - 1;
    let mut row = b.to_vec();
    let (mut left, mut right) = (vec![row[0]], vec![row[last]]);
    for _ in 0..last {
        for j in 0..row.len() - 1 {
            row[j] = row[j] * (1.0 - s) + row[j + 1] * s;
        }
        row.pop();
        left.push(row[0]);
        right.push(row[row.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// The one root in `(0, 1)` of the polynomial `b`, whose ends have opposite signs and whose
/// coefficients change sign once, by regula falsi with the Illinois halving of the end that
/// stays (Dowell and Jarratt 1971).
fn bernstein_root(b: &[f64]) -> f64 {
    let last = b.len() - 1;
    let ((mut x0, mut f0), (mut x1, mut f1)) = ((0.0, b[0]), (1.0, b[last]));
    let mut kept = 0;
    for _ in 0..100 {
        let x = (x0 * f1 - x1 * f0) / (f1 - f0);
        if !(x > x0 && x < x1) || x1 - x0 <= 4.0 * f64::EPSILON {
            break;
        }
        let fx = bernstein_at(b, x);
        if fx == 0.0 {
            return x;
        }
        if (fx > 0.0) == (f0 > 0.0) {
            (x0, f0) = (x, fx);
            f1 = if kept == 1 { 0.5 * f1 } else { f1 };
            kept = 1;
        } else {
            (x1, f1) = (x, fx);
            f0 = if kept == -1 { 0.5 * f0 } else { f0 };
            kept = -1;
        }
    }
    // A step that lands on an end of the bracket found that end at the root, to rounding.
    let (g0, g1) = (bernstein_at(b, x0).abs(), bernstein_at(b, x1).abs());
    if g0 <= g1 { x0 } else { x1 }
}

/// The least and the greatest of `b`.
fn hull(b: &[f64]) -> (f64, f64) {
    b.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, m), &x| {
            (l.min(x), m.max(x))
        })
}

/// How many times the nonzero coefficients of `b` change sign: no more roots lie in the interval
/// than that (Descartes' rule of signs for the Bernstein basis).
fn sign_changes(b: &[f64]) -> usize {
    let mut last = 0.0f64;
    let mut changes = 0;
    for &x in b.iter().filter(|&&x| x != 0.0) {
        if last * x < 0.0 {
            changes += 1;
        }
        last = x;
    }
    changes
}

/// The middle of `b`'s interval, or a little short of it where the polynomial is zero there, so
/// a root is never left at the end of both halves.
fn bernstein_middle(b: &[f64]) -> f64 {
    if bernstein_at(b, 0.5) == 0.0 {
        0.4375
    } else {
        0.5
    }
}

/// [`plane_crossings`] of a spline, rational or not, of any degree, knot span by knot span. The
/// spline lies in its control values' hull and each span in its own `p + 1`, so most of it is
/// passed over on those alone.
fn spline_crossings(
    parts: SplineParts<'_>,
    range: (f64, f64),
    (o, n): (Point3, Vec3),
    tau: f64,
    near: &Aabb,
) -> Vec<f64> {
    let (p, _, ctrl, weights, _) = parts;
    // Most splines keep to one side: their control values say so before any are kept.
    let least = weights.map_or(1.0, |w| w.iter().copied().fold(f64::INFINITY, f64::min));
    let band = tau * least;
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for (j, &q) in ctrl.iter().enumerate() {
        let x = weights.map_or(1.0, |w| w[j]) * n.dot(q - o);
        (low, high) = (low.min(x), high.max(x));
    }
    if low >= -band || high <= band {
        return Vec::new();
    }
    let (g, _) = spline_values(parts, o, n);
    let one_side = |d: &[f64]| {
        let (l, m) = hull(d);
        l >= -band || m <= band
    };
    let mut out = Vec::new();
    for (i, shift, a, z) in spline_spans(parts, range) {
        if one_side(&g[i - p..=i]) {
            continue;
        }
        let mut span_box = Aabb::EMPTY;
        for &q in &ctrl[i - p..=i] {
            span_box.add(q);
        }
        if !meets(&span_box, near) {
            continue;
        }
        let bern = span_bernstein(parts, &g[i - p..=i], i, (a - shift, z - shift));
        let mut roots = Vec::new();
        bernstein_crossings(&bern, (0.0, 1.0), band, 0, &mut roots);
        out.extend(roots.into_iter().map(|s| a + (z - a) * s));
    }
    out
}

/// The parameters in `(lo, hi)` where the polynomial with Bernstein coefficients `b` over that
/// interval changes sign, from beyond `band` on one side to beyond it on the other. The
/// polynomial lies within its coefficients' hull, so a piece whose coefficients keep within
/// `band` of one side holds no crossing; one whose coefficients change sign once, its ends on
/// either side, holds exactly one root, which [`bernstein_root`] finds; any other is split in two
/// and each half searched.
fn bernstein_crossings(b: &[f64], (lo, hi): (f64, f64), band: f64, depth: u32, out: &mut Vec<f64>) {
    let (least, most) = hull(b);
    if least >= -band || most <= band {
        return;
    }
    let last = b.len() - 1;
    if b[0] * b[last] < 0.0 && sign_changes(b) == 1 {
        out.push(lo + (hi - lo) * bernstein_root(b));
        return;
    }
    if depth >= 64 {
        if b[0] * b[last] < 0.0 {
            out.push(0.5 * (lo + hi));
        }
        return;
    }
    let s = bernstein_middle(b);
    let (left, right) = bernstein_split(b, s);
    let m = lo + (hi - lo) * s;
    bernstein_crossings(&left, (lo, m), band, depth + 1, out);
    bernstein_crossings(&right, (m, hi), band, depth + 1, out);
}

/// The parameters in `[0, 1]` where the polynomial `b` meets zero or comes within `band` of it
/// and turns back, each with its rank as a stand-in for the others along a stretch that keeps
/// within the band, and its distance from zero: its ends where they lie within the band, rank 0;
/// each sign change, found by [`bernstein_crossings`], rank 1; and each turn, a sign change of its
/// derivative, whose Bernstein coefficients are `n·(bⱼ₊₁ − bⱼ)`, where it lies within the band,
/// rank 2.
fn bernstein_zeros(b: &[f64], band: f64) -> Vec<(f64, u8, f64)> {
    let last = b.len() - 1;
    let mut out = Vec::new();
    if b[0].abs() <= band {
        out.push((0.0, 0, b[0].abs()));
    }
    if b[last].abs() <= band {
        out.push((1.0, 0, b[last].abs()));
    }
    let mut crossings = Vec::new();
    bernstein_crossings(b, (0.0, 1.0), 0.0, 0, &mut crossings);
    out.extend(
        crossings
            .into_iter()
            .map(|x| (x, 1, bernstein_at(b, x).abs())),
    );
    if last >= 2 {
        let d: Vec<f64> = b.windows(2).map(|w| last as f64 * (w[1] - w[0])).collect();
        let mut turns = Vec::new();
        bernstein_crossings(&d, (0.0, 1.0), 0.0, 0, &mut turns);
        for x in turns {
            let g = bernstein_at(b, x).abs();
            if g <= band {
                out.push((x, 2, g));
            }
        }
    }
    out
}

/// Whether the polynomial `b` keeps within `band` of zero over `[0, 1]`: its coefficients over a
/// piece bound it there, and a piece's end coefficients are its values, so halving settles it
/// unless it grazes the band's edge, which counts as leaving.
fn keeps_within(b: Vec<f64>, band: f64) -> bool {
    let mut stack = vec![(b, 0)];
    while let Some((q, depth)) = stack.pop() {
        let (l, m) = hull(&q);
        if l >= -band && m <= band {
            continue;
        }
        if depth >= 40 || q[0].abs() > band || q[q.len() - 1].abs() > band {
            return false;
        }
        let (left, right) = bernstein_split(&q, 0.5);
        stack.push((left, depth + 1));
        stack.push((right, depth + 1));
    }
    true
}

/// Where curve `c` comes within `tau` of the plane through `o` with unit normal `n` over
/// `[t0, t1]`, crossing it or touching it: closed forms for a line and a conic, and for a spline
/// [`bernstein_zeros`] on each knot span its control values do not keep off the band. Of a
/// spline's zeros joined by a stretch that keeps within the band, one stands for them all: an end
/// of the range, else a sign change, else the one nearest the plane. Without `ends`, an end of the
/// range within the band but off the plane stands only for a stretch that holds another zero.
/// Parameters nearer each other than a billionth of the range are one.
fn plane_zeros(
    c: &Curve,
    (t0, t1): (f64, f64),
    (o, n): (Point3, Vec3),
    tau: f64,
    ends: bool,
) -> Vec<f64> {
    let within = |t: f64| t >= t0 && t <= t1;
    let gap = 1e-9 * (t1 - t0).abs().min(1e9);
    let mut out = Vec::new();
    match c {
        Curve::Line(l) => {
            let (g0, gd) = (n.dot(l.origin - o), n.dot(l.dir));
            if gd != 0.0 && within(-g0 / gd) {
                out.push(-g0 / gd);
            }
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let (a, bc, bs) = conic_terms(c, o, n);
            let r = bc.hypot(bs);
            let phase = bs.atan2(bc);
            let roots: Vec<f64> = if (a + r).abs() <= tau {
                vec![phase]
            } else if (a - r).abs() <= tau {
                vec![phase + PI]
            } else if a.abs() < r {
                let half = (-a / r).acos();
                vec![phase - half, phase + half]
            } else {
                Vec::new()
            };
            for root in roots {
                let mut k = ((t0 - root) / TAU).ceil();
                while root + k * TAU <= t1 {
                    out.push(root + k * TAU);
                    k += 1.0;
                }
            }
        }
        _ => {
            let parts = spline_parts(c).expect("a spline");
            let p = parts.0;
            // Only the spans in the range are read, control values and weights alike: a walk along
            // an edge asks for a short range at each step, with no tolerance.
            let values = |i: usize| (i - p..=i).map(move |j| control_value(parts, j, o, n));
            let band = if tau == 0.0 {
                0.0
            } else {
                tau * least_weight(parts)
            };
            let mut g = Vec::with_capacity(p + 1);
            let on_plane = |t: f64| n.dot(c.eval(t) - o) == 0.0;
            // Each zero with its rank, its distance from the plane, and whether it counts.
            let mut found: Vec<(f64, u8, f64, bool)> = Vec::new();
            for (i, shift, a, z) in spline_spans(parts, (t0, t1)) {
                g.clear();
                g.extend(values(i));
                let (l, m) = hull(&g);
                if l > band || m < -band {
                    continue;
                }
                let bern = span_bernstein(parts, &g, i, (a - shift, z - shift));
                for (x, rank, d) in bernstein_zeros(&bern, band) {
                    let t = a + (z - a) * x;
                    let end = [t0, t1].into_iter().find(|e| (t - e).abs() <= gap);
                    found.push(match (rank, end) {
                        (0, Some(e)) => (e, 0, d, ends || on_plane(e)),
                        (0, None) => (t, 2, d, true),
                        _ => (t, rank, d, true),
                    });
                }
            }
            found.sort_by(|x, y| x.0.total_cmp(&y.0));
            let mut kept: Vec<(f64, u8, f64, bool)> = Vec::new();
            for z in found {
                let joined = kept.last().is_some_and(|y| {
                    z.0 - y.0 <= gap
                        || spline_spans(parts, (y.0, z.0)).all(|(i, shift, a, b)| {
                            let g: Vec<f64> = values(i).collect();
                            keeps_within(span_bernstein(parts, &g, i, (a - shift, b - shift)), band)
                        })
                });
                match kept.last_mut() {
                    Some(y) if joined => {
                        let counts = y.3 || z.3;
                        if (z.1, z.2) < (y.1, y.2) {
                            *y = z;
                        }
                        y.3 = counts;
                    }
                    _ => kept.push(z),
                }
            }
            return kept.into_iter().filter(|z| z.3).map(|z| z.0).collect();
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|x, y| (*x - *y).abs() <= gap);
    out
}

/// Where curve `c` meets the plane through `o` with unit normal `n` over `[t0, t1]`, crossing it,
/// touching it or ending on it within `tau`: [`plane_zeros`] with the range's ends counted.
pub(crate) fn plane_meets(
    c: &Curve,
    range: (f64, f64),
    plane: (Point3, Vec3),
    tau: f64,
) -> Vec<f64> {
    plane_zeros(c, range, plane, tau, true)
}

/// Where curve `c` turns about the axis through `o` along unit `z` over `[t0, t1]`: the parameters
/// where its azimuth about the axis, the angle of its point's projection on a plane square to it,
/// is stationary, so a half-plane bounded by the axis touches it there; with, for a spline, its
/// knots inside the range, where the azimuth may turn at a kink. A half-plane turning about the
/// axis meets the curve at points that come and go only there and at the curve's ends. The
/// azimuth's rate has the sign of `x·y′ − y·x′`, the cross of the point's offset from the axis with
/// its tangent along `z`: constant along a line, so a line never turns; `A + B cos t + C sin t`
/// along a conic, solved in closed form; and along a spline span, with `x` and `y` the weighted
/// offsets `wᵢ(Pᵢ − o)·x̂` and `wᵢ(Pᵢ − o)·ŷ` (whose ratio a positive weight leaves as it is), a
/// polynomial of degree `2p − 1` whose Bernstein coefficients are those of `x` times those of `y′`
/// less `y` times `x′`, and whose sign changes [`bernstein_crossings`] finds.
pub(crate) fn azimuth_turns(c: &Curve, (t0, t1): (f64, f64), o: Point3, z: Vec3) -> Vec<f64> {
    let cross = |p: Vec3, q: Vec3| z.dot(p.cross(q));
    let mut out = Vec::new();
    match c {
        Curve::Line(_) => {}
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let (frame, rx, ry) = match c {
                Curve::Circle(k) => (&k.frame, k.radius, k.radius),
                Curve::Ellipse(k) => (&k.frame, k.major, k.minor),
                _ => unreachable!("a conic"),
            };
            // The point c + rx cos t u + ry sin t v, its tangent −rx sin t u + ry cos t v.
            let off = frame.origin - o;
            let a = rx * ry * cross(frame.x, frame.y);
            let b = ry * cross(off, frame.y);
            let s = -rx * cross(off, frame.x);
            let r = b.hypot(s);
            if r > 0.0 && a.abs() < r {
                let phase = s.atan2(b);
                let half = (-a / r).acos();
                for root in [phase - half, phase + half] {
                    let mut k = ((t0 - root) / TAU).ceil();
                    while root + k * TAU <= t1 {
                        out.push(root + k * TAU);
                        k += 1.0;
                    }
                }
            }
        }
        _ => {
            let parts = spline_parts(c).expect("a spline");
            let (p, _, ctrl, weights, _) = parts;
            let frame = crate::math::Frame::from_axis(o, z).expect("a unit axis");
            let weight = |j: usize| weights.map_or(1.0, |w| w[j]);
            let xs: Vec<f64> = (0..ctrl.len())
                .map(|j| weight(j) * frame.x.dot(ctrl[j] - o))
                .collect();
            let ys: Vec<f64> = (0..ctrl.len())
                .map(|j| weight(j) * frame.y.dot(ctrl[j] - o))
                .collect();
            let rate = |b: &[f64]| -> Vec<f64> {
                b.windows(2).map(|w| p as f64 * (w[1] - w[0])).collect()
            };
            for (i, shift, a, e) in spline_spans(parts, (t0, t1)) {
                let x = span_bernstein(parts, &xs[i - p..=i], i, (a - shift, e - shift));
                let y = span_bernstein(parts, &ys[i - p..=i], i, (a - shift, e - shift));
                let g = bernstein_product(&x, &rate(&y))
                    .iter()
                    .zip(bernstein_product(&y, &rate(&x)))
                    .map(|(u, v)| u - v)
                    .collect::<Vec<f64>>();
                let mut roots = Vec::new();
                bernstein_crossings(&g, (0.0, 1.0), 0.0, 0, &mut roots);
                out.extend(roots.into_iter().map(|u| a + (e - a) * u));
                if a > t0 {
                    out.push(a);
                }
            }
        }
    }
    out.retain(|&t| t >= t0 && t <= t1);
    out.sort_by(f64::total_cmp);
    out
}

/// The Bernstein coefficients of the product of the polynomials with coefficients `a` and `b` on
/// one interval: `cₖ = Σ C(m, i) C(n, j) / C(m + n, k) aᵢ bⱼ` over `i + j = k`.
fn bernstein_product(a: &[f64], b: &[f64]) -> Vec<f64> {
    use crate::geom::bernstein::binomial;
    let (m, n) = (a.len() - 1, b.len() - 1);
    let mut c = vec![0.0; m + n + 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            c[i + j] += binomial(m, i) * binomial(n, j) / binomial(m + n, i + j) * ai * bj;
        }
    }
    c
}

/// A conic's distance from the plane through `o` with unit normal `n` as `a + b cos t + s sin t`:
/// `(a, b, s)`.
fn conic_terms(c: &Curve, o: Point3, n: Vec3) -> (f64, f64, f64) {
    let (frame, rx, ry) = match c {
        Curve::Circle(k) => (&k.frame, k.radius, k.radius),
        Curve::Ellipse(k) => (&k.frame, k.major, k.minor),
        _ => unreachable!("a conic"),
    };
    (
        n.dot(frame.origin - o),
        rx * n.dot(frame.x),
        ry * n.dot(frame.y),
    )
}

/// Which side of the plane through `o` with unit normal `n` curve `c` lies on beside one end of
/// `(t0, t1)`, the far end when `from_end`: the sign of its distance where, going into the range
/// from that end, it first gets more than `tau` from the plane, or 0 where it never does. Its
/// tangent decides where it leaves the plane across it, and the first derivative across it that
/// is not zero where it leaves along it; the first exit past the band reads all of these at
/// once, and a curve that touches the plane and turns back leaves on the side it came from.
pub(crate) fn side_leaving(
    c: &Curve,
    (t0, t1): (f64, f64),
    from_end: bool,
    (o, n): (Point3, Vec3),
    tau: f64,
) -> i8 {
    let sign = |x: f64| {
        if x > tau {
            1
        } else if x < -tau {
            -1
        } else {
            0
        }
    };
    match c {
        Curve::Line(l) => {
            let far = if from_end { t0 } else { t1 };
            sign(n.dot(l.origin + l.dir * far - o))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            // The first parameter from the end, going in, where a + b cos t + s sin t = ±tau.
            let (a, bc, bs) = conic_terms(c, o, n);
            let r = bc.hypot(bs);
            let phase = bs.atan2(bc);
            let (start, dir) = if from_end { (t1, -1.0) } else { (t0, 1.0) };
            let mut best: Option<(f64, i8)> = None;
            for (level, side) in [(tau, 1), (-tau, -1)] {
                if r == 0.0 || ((level - a) / r).abs() > 1.0 {
                    continue;
                }
                let half = ((level - a) / r).acos();
                for root in [phase - half, phase + half] {
                    // How far from the start, going in, the next time it is reached.
                    let ahead = (dir * (root - start)).rem_euclid(TAU);
                    // Reaching the level from inside the band, going outward.
                    let t = start + dir * ahead;
                    let slope = -bc * t.sin() + bs * t.cos();
                    let outward = slope * dir * f64::from(side) > 0.0;
                    if ahead > 0.0
                        && ahead <= (t1 - t0)
                        && outward
                        && best.is_none_or(|b| ahead < b.0)
                    {
                        best = Some((ahead, side));
                    }
                }
            }
            best.map_or(0, |b| b.1)
        }
        _ => {
            let parts = spline_parts(c).expect("a spline");
            let p = parts.0;
            let (g, least) = spline_values(parts, o, n);
            let band = tau * least;
            let mut spans: Vec<_> = spline_spans(parts, (t0, t1)).collect();
            if from_end {
                spans.reverse();
            }
            for (i, shift, a, z) in spans {
                let mut bern = span_bernstein(parts, &g[i - p..=i], i, (a - shift, z - shift));
                if from_end {
                    bern.reverse();
                }
                if let Some(side) = bernstein_exit(&bern, band, 0) {
                    return side;
                }
            }
            0
        }
    }
}

/// The sign of the polynomial `b` where, from the start of its interval, it first gets more than
/// `band` from zero; `None` where it stays within the band throughout. A piece whose coefficients
/// keep within the band never leaves it; otherwise the first half is searched before the second,
/// down to a piece no wider than rounding, where its larger end decides.
fn bernstein_exit(b: &[f64], band: f64, depth: u32) -> Option<i8> {
    let (least, most) = hull(b);
    if least >= -band && most <= band {
        return None;
    }
    let last = b.len() - 1;
    if depth >= 52 {
        let at = if b[0].abs() > band { b[0] } else { b[last] };
        return (at.abs() > band).then_some(if at > 0.0 { 1 } else { -1 });
    }
    let (left, right) = bernstein_split(b, 0.5);
    bernstein_exit(&left, band, depth + 1).or_else(|| bernstein_exit(&right, band, depth + 1))
}

/// The parameters of a surface of revolution's curve where it meets the axis: its poles. The
/// curve lies in a plane through the axis, and its distance from the axis there is its distance
/// from the plane through the axis square to that one, which [`plane_zeros`] solves exactly:
/// a line and a conic in closed form, a spline by its control values' bounds, where it crosses
/// the axis or touches it. None for a curve off every plane through the axis.
pub(crate) fn revolution_poles(r: &Revolution) -> Vec<f64> {
    let Some(z) = r.axis.unit() else {
        return Vec::new();
    };
    let o = r.origin;
    let points: Vec<Point3> = match &r.curve {
        Curve::Line(l) => vec![l.origin, l.origin + l.dir],
        Curve::Circle(k) => {
            let f = &k.frame;
            vec![
                f.origin + f.x * k.radius,
                f.origin + f.y * k.radius,
                f.origin - f.x * k.radius,
            ]
        }
        Curve::Ellipse(k) => {
            let f = &k.frame;
            vec![
                f.origin + f.x * k.major,
                f.origin + f.y * k.minor,
                f.origin - f.x * k.major,
            ]
        }
        Curve::Nurbs(n) => n.control_points().to_vec(),
        other => other
            .spline()
            .map_or(Vec::new(), |s| s.control_points().to_vec()),
    };
    let off = |p: Point3| (p - o) - z * (p - o).dot(z);
    let Some(far) = points
        .iter()
        .map(|&p| off(p))
        .max_by(|a, b| a.norm().total_cmp(&b.norm()))
    else {
        return Vec::new();
    };
    let Some(out) = far.unit() else {
        return Vec::new();
    };
    // Three points of a conic, or a spline's control points, fix its plane, or bound it.
    let normal = z.cross(out);
    if points
        .iter()
        .any(|&p| normal.dot(p - o).abs() > tol::LINEAR)
    {
        return Vec::new();
    }
    plane_zeros(&r.curve, r.curve.domain(), (o, out), tol::LINEAR, true)
}

/// Where a spline, rational or not, meets the plane through `o` with unit normal `n` over
/// `range`, as [`plane_zeros`] finds it, an end counting only where it lies on the plane, or that
/// it lies in the plane throughout, where its control values over the range all lie within `tau`
/// of it.
pub(crate) fn spline_plane_hits(
    c: &Curve,
    range: (f64, f64),
    (o, n): (Point3, Vec3),
    tau: f64,
) -> (Vec<f64>, bool) {
    let parts = spline_parts(c).expect("a spline");
    let p = parts.0;
    let (g, least) = spline_values(parts, o, n);
    let band = tau * least;
    let on = spline_spans(parts, range).all(|(i, ..)| g[i - p..=i].iter().all(|x| x.abs() <= band));
    if on {
        return (Vec::new(), true);
    }
    (plane_zeros(c, range, (o, n), tau, false), false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::BSpline;

    /// A cubic Bézier over `[0, 1]` whose control points stand `heights` over the plane z = 0.
    fn bezier(heights: [f64; 4]) -> Curve {
        let ctrl = (0..4)
            .map(|i| Vec3::new(i as f64, 0.0, heights[i]))
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap())
    }

    /// The chords along any stretch of a spline are no longer than [`spline_travel`] says: of every
    /// degree, rational or not, open or closed, with knots and weights far apart, inside a span and
    /// across several, and any number of periods round. Past an open spline's ends, across a closed
    /// one's seam and across a jump there is no bound.
    #[test]
    fn a_spline_runs_no_farther_than_its_control_points_say() {
        use crate::geom::NurbsCurve;
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x1033_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut nearest: f64 = 0.0;
        for case in 0..600 {
            let p = [1, 2, 3, 5, 9, 15][case % 6];
            let (closed, rational) = (case / 6 % 2 == 1, case / 12 % 2 == 1);
            let ring = closed && !rational && p <= 3;
            let n = p + 8;
            let mut ctrl: Vec<Vec3> = (0..n)
                .map(|_| Vec3::new(next(), next(), next()) * (6.0 * next() - 3.0).exp2())
                .collect();
            // Knots from a thousandth apart to one, some of them repeated up to `p` times.
            let mut inner = vec![0.0; 9];
            let mut run = 1;
            for k in 1..9 {
                let same = k > 1 && k < 8 && run < p && next() < 0.3;
                run = if same { run + 1 } else { 1 };
                inner[k] = inner[k - 1] + if same { 0.0 } else { (-10.0 * next()).exp2() };
            }
            let end = inner[8];
            let spline = if ring {
                ctrl.truncate(8);
                ctrl.extend_from_within(..p);
                let knot = |k: usize| inner[k % 8] + end * (k / 8) as f64 - end;
                let knots = (8 - p..=16 + p).map(knot).collect();
                Curve::BSpline(BSpline::periodic(p, knots, ctrl).unwrap())
            } else {
                if closed {
                    ctrl[n - 1] = ctrl[0];
                }
                let knots = [vec![0.0; p], inner, vec![end; p]].concat();
                let weights =
                    rational.then(|| ctrl.iter().map(|_| (12.0 * next() - 6.0).exp2()).collect());
                Curve::Nurbs(Box::new(NurbsCurve::new(p, knots, ctrl, weights).unwrap()))
            };
            assert_eq!(spline.period().is_some(), closed);
            for k in 0..40 {
                let turn = if closed {
                    end * (k % 5) as f64 - 2.0 * end
                } else {
                    0.0
                };
                let from = end * next();
                // A closed spline's stretch may be half its period, where a longer one has no bound.
                let most = (end - from).min(if closed { 0.5 * end } else { end });
                let to = from + most * next() * [1.0, 0.1, 1e-3][k % 3];
                let (lo, hi) = (turn + from, turn + to);
                let points: Vec<Point3> = (0..=64)
                    .map(|j| spline.eval(lo + (hi - lo) * j as f64 / 64.0))
                    .collect();
                let chords: f64 = points.windows(2).map(|w| w[0].dist(w[1])).sum();
                let travel = spline_travel(&spline, (lo, hi)).unwrap();
                assert!(
                    chords <= travel,
                    "case {case}, {lo} to {hi}: {chords} over {travel}"
                );
                nearest = nearest.max(chords / travel);
                // Round the end, or past it, by as little as a stretch inside runs.
                assert_eq!(
                    spline_travel(&spline, (turn + end - (to - from), turn + end * 1.25)),
                    None
                );
                if !closed {
                    assert_eq!(spline_travel(&spline, (-1e-9, to)), None);
                }
            }
        }
        assert!(nearest > 0.99, "no nearer than {nearest}");

        // Two pieces with a gap between them at 1, where the knot has one more than the degree.
        let ctrl = [0.0, 1.0, 5.0, 6.0].map(|x| Vec3::X * x).to_vec();
        let knots = vec![0.0, 0.0, 1.0, 1.0, 2.0, 2.0];
        let gap = Curve::BSpline(BSpline::new(1, knots, ctrl).unwrap());
        assert_eq!(spline_travel(&gap, (0.9, 1.1)), None);
        // At 1 the spline is already past the gap.
        assert_eq!(spline_travel(&gap, (0.9, 1.0)), None);
        let beside = spline_travel(&gap, (1.0, 1.5)).unwrap();
        assert!((beside - 0.5).abs() <= 1e-9, "{beside}");
    }

    /// The bound of [`spline_travel`] holds for the points the spline is evaluated at, however
    /// their parameters and weights round, or there is none.
    #[test]
    fn a_spline_s_travel_holds_where_its_parameters_and_weights_round() {
        use crate::geom::NurbsCurve;
        let holds = |c: &Curve, (lo, hi): (f64, f64)| {
            let chord = c.eval(lo).dist(c.eval(hi));
            let travel = spline_travel(c, (lo, hi));
            assert!(travel.is_none_or(|l| chord <= l), "{chord} over {travel:?}");
            chord
        };
        // Half a turn between knots nearer each other than parameters a hundred million periods on.
        let (a, b) = (0.5 + 3.5e-9, 0.5 + 7e-9);
        let knots = vec![b - 1.0, 0.0, 0.5, a, b, 1.0, 1.5];
        let points = [(1.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.1), (1.0, 0.0)];
        let ctrl = points.map(|(x, y)| Vec3::new(x, y, 0.0)).to_vec();
        let ring = Curve::BSpline(BSpline::periodic(1, knots, ctrl).unwrap());
        let far = 1e8 + 0.5;
        assert!(holds(&ring, (far, far.next_up())) > 2.0);
        // Almost a whole period round, so far on that the ends round to one point.
        let far = (52.0f64).exp2();
        assert_eq!(spline_travel(&ring, (far, far + 1.0)), None);
        for (lo, hi) in [
            (f64::INFINITY, f64::INFINITY),
            (f64::NEG_INFINITY, f64::NEG_INFINITY),
            (0.1, f64::NAN),
            (f64::NAN, 0.1),
            (0.3, 0.2),
            (1.1, 0.9),
        ] {
            assert_eq!(spline_travel(&ring, (lo, hi)), None, "{lo} to {hi}");
        }

        let cubic = |(a, b): (f64, f64), points: [(f64, f64); 4], weights| {
            let ctrl = points.map(|(x, y)| Vec3::new(x, y, 0.0)).to_vec();
            let knots = [[a; 4], [b; 4]].concat();
            Curve::Nurbs(Box::new(NurbsCurve::new(3, knots, ctrl, weights).unwrap()))
        };
        // Weights so small that a point times its weight keeps no digits.
        let points = [(10.0, 0.0), (10.0, 1e-3), (10.001, 1e-3), (10.001, 0.0)];
        let weights = vec![5e-324, 1e-323, 2e-323, 5e-324];
        let light = cubic((0.0, 1.0), points, Some(weights));
        assert!(holds(&light, (0.5, 0.5 + 1e-14)) > 0.1);
        // Ends a hair apart, and a parameter that rounds across them.
        let points = [
            (0.0, 0.0),
            (0.0, 1.0),
            (1.0, 1.0),
            (0.99 * tol::LINEAR, 0.0),
        ];
        let nearly = cubic((0.1, 0.4), points, None);
        assert!(holds(&nearly, (0.09999999999999992, 0.09999999999999994)) > 0.9 * tol::LINEAR);
    }

    /// A circle of radius 2 about (5, 0, 0) in the plane z = 0 turns about the z axis where the
    /// half-plane through the axis touches it, at the azimuths ±asin(2/5): as a circle in closed
    /// form, and as the exact rational quadratic circle of nine control points (Piegl and Tiller,
    /// The NURBS Book, section 7.5) by its Bernstein coefficients. A line never turns.
    #[test]
    fn a_circle_turns_about_an_axis_where_a_half_plane_through_it_touches_it() {
        use crate::geom::{Circle, Line, NurbsCurve};
        use crate::math::Frame;
        let want = (2.0f64 / 5.0).asin();
        let centre = Vec3::new(5.0, 0.0, 0.0);
        let azimuths = |c: &Curve, range: (f64, f64)| -> Vec<f64> {
            let mut a: Vec<f64> = azimuth_turns(c, range, Point3::ZERO, Vec3::Z)
                .into_iter()
                .map(|t| {
                    let p = c.eval(t);
                    p.y.atan2(p.x)
                })
                .collect();
            a.sort_by(f64::total_cmp);
            a.dedup_by(|x, y| (*x - *y).abs() <= 1e-12);
            a
        };
        let circle = Curve::Circle(Circle {
            frame: Frame::WORLD.translated(centre),
            radius: 2.0,
        });
        let got = azimuths(&circle, (0.0, TAU));
        assert_eq!(got.len(), 2, "{got:?}");
        assert!(
            (got[0] + want).abs() <= 1e-14 && (got[1] - want).abs() <= 1e-14,
            "{got:?}"
        );

        let w = std::f64::consts::FRAC_1_SQRT_2;
        let square = [
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (-1., 1.),
            (-1., 0.),
            (-1., -1.),
            (0., -1.),
        ];
        let ctrl = square
            .iter()
            .chain(&[(1., -1.), (1., 0.)])
            .map(|&(x, y)| centre + Vec3::new(2.0 * x, 2.0 * y, 0.0))
            .collect();
        let knots = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
        let weights = vec![1., w, 1., w, 1., w, 1., w, 1.];
        let spline = Curve::Nurbs(Box::new(
            NurbsCurve::new(2, knots, ctrl, Some(weights)).unwrap(),
        ));
        let got: Vec<f64> = azimuths(&spline, (0.0, 1.0))
            .into_iter()
            .filter(|a| (a.abs() - want).abs() <= 1e-6)
            .collect();
        assert_eq!(got.len(), 2, "{got:?}");
        assert!(
            (got[0] + want).abs() <= 1e-12 && (got[1] - want).abs() <= 1e-12,
            "{got:?}"
        );

        let line = Curve::Line(Line {
            origin: Point3::new(1.0, -3.0, 0.0),
            dir: Vec3::Y,
        });
        assert!(azimuth_turns(&line, (0.0, 6.0), Point3::ZERO, Vec3::Z).is_empty());
    }

    #[test]
    fn a_spline_that_crosses_a_plane_a_hair_before_ending_on_it_meets_it_once() {
        // Its height is 3s²·10⁻³ − 3s·10⁻⁸ + 10⁻¹⁰ to first order in s = 1 − t: it crosses zero
        // about 10⁻⁵ before its end and keeps within 10⁻¹² of the plane from there on.
        let c = bezier([1.0, 1e-3, -1e-8, 1e-10]);
        let plane = (Point3::ZERO, Vec3::Z);
        let zeros = plane_zeros(&c, (0.0, 1.0), plane, tol::LINEAR, true);
        assert_eq!(zeros, vec![1.0]);
        let hits = spline_plane_hits(&c, (0.0, 1.0), plane, tol::LINEAR);
        assert_eq!(hits, (vec![1.0], false));
    }

    /// Over any range a long spline meets a plane, to the bit, where the short spline made of the
    /// range's own spans does: rational or not, open or closed, for ranges inside a span, between
    /// knots, across the seam, over the whole spline and past an open one's ends. Runs of the
    /// control points lie in the plane z = 0 or within a few tolerances of it, so some stretches
    /// keep to it and some to the band about it.
    #[test]
    fn a_range_of_a_spline_meets_a_plane_as_its_own_spans_do() {
        use crate::geom::NurbsCurve;
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x936_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let made = |p: usize, knots: &[f64], ctrl: &[Vec3], weights: Option<&[f64]>| match weights {
            None => Curve::BSpline(BSpline::new(p, knots.to_vec(), ctrl.to_vec()).unwrap()),
            Some(w) => Curve::Nurbs(Box::new(
                NurbsCurve::new(p, knots.to_vec(), ctrl.to_vec(), Some(w.to_vec())).unwrap(),
            )),
        };
        let bits = |ts: &[f64]| ts.iter().map(|t| t.to_bits()).collect::<Vec<_>>();
        let mut met = 0;
        for case in 0..40 {
            let (p, closed, rational) = (2 + case % 2, case / 2 % 2 == 1, case / 4 % 2 == 1);
            let n = 40;
            let mut ctrl: Vec<Vec3> = (0..n)
                .map(|j| {
                    let z = [0.0, 4.0 * tol::LINEAR, 1.0][j / 7 % 3] * (next() - 0.5);
                    Vec3::new(next() - 0.5, next() - 0.5, z)
                })
                .collect();
            // Powers of two, so the band of the whole spline's least weight is exact in another's.
            let weights: Option<Vec<f64>> =
                rational.then(|| (0..n).map(|_| (4.0 * next()).floor().exp2()).collect());
            // Whole knots a period of `n − p` apart, so moving them by a period is exact.
            let spans = n - p;
            let clamped = |k: usize| (k.clamp(p, n) - p) as f64;
            // The spline, and the open one it is over two periods where it is closed.
            let (spline, knots, ctrl, weights) = match (closed, weights) {
                (false, w) => {
                    let knots: Vec<f64> = (0..=n + p).map(clamped).collect();
                    (made(p, &knots, &ctrl, w.as_deref()), knots, ctrl, w)
                }
                (true, None) => {
                    ctrl.truncate(spans);
                    let twice = |k: usize| k as f64 - p as f64;
                    let ring: Vec<Vec3> = (0..spans + p).map(|j| ctrl[j % spans]).collect();
                    let knots = (0..=spans + 2 * p).map(twice).collect();
                    let spline = BSpline::periodic(p, knots, ring).unwrap();
                    let knots: Vec<f64> = (0..=2 * spans + 2 * p).map(twice).collect();
                    let ctrl = (0..2 * spans + p).map(|j| ctrl[j % spans]).collect();
                    (Curve::BSpline(spline), knots, ctrl, None)
                }
                (true, Some(w)) => {
                    ctrl[n - 1] = ctrl[0];
                    let mut knots: Vec<f64> = (0..=n + p).map(clamped).collect();
                    let spline = made(p, &knots, &ctrl, Some(&w));
                    knots.extend((p + 1..=n + p).map(|k| clamped(k) + spans as f64));
                    (spline, knots, ctrl.repeat(2), Some(w.repeat(2)))
                }
            };
            assert_eq!(spline.period(), closed.then_some(spans as f64));
            let count = ctrl.len();
            let end = knots[count];
            let mut ranges = vec![(0.0, spans as f64), (0.0, 1.0), (end - 1.0, end)];
            if closed {
                ranges.extend([(spans as f64 - 1.5, spans as f64 + 2.25), (0.0, end)]);
            } else {
                ranges.extend([(-1.0, 0.75), (end - 0.75, end + 1.0)]);
            }
            for _ in 0..40 {
                // Ends at whole knots and at quarters between them.
                let a = (4.0 * next() * (end - 1.0)).floor() / 4.0;
                let len = [0.25, 0.5, 1.0, 3.75][(4.0 * next()) as usize % 4];
                ranges.push((a, (a + len).min(end)));
            }
            for (t0, t1) in ranges {
                let first = (p..count).rfind(|&i| knots[i] <= t0).unwrap_or(p);
                let last = (p..count).rfind(|&i| knots[i] < t1).unwrap();
                let own = first - p..=last;
                let short = made(
                    p,
                    &knots[first - p..=last + p + 1],
                    &ctrl[own.clone()],
                    weights.as_ref().map(|w| &w[own.clone()]),
                );
                let least = |w: &[f64]| w.iter().copied().fold(f64::INFINITY, f64::min);
                let lighter = weights
                    .as_ref()
                    .map_or(1.0, |w| least(w) / least(&w[own.clone()]));
                let through = spline.eval(t0 + (t1 - t0) * next());
                let normal = Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
                for plane in [(Point3::ZERO, Vec3::Z), (through, normal.unit().unwrap())] {
                    for tau in [0.0, tol::LINEAR] {
                        let got = plane_meets(&spline, (t0, t1), plane, tau);
                        let want = plane_meets(&short, (t0, t1), plane, tau * lighter);
                        assert_eq!(
                            bits(&got),
                            bits(&want),
                            "case {case} over {t0} to {t1}, {plane:?}: {got:?}, alone {want:?}"
                        );
                        met += got.len();
                    }
                }
            }
        }
        assert!(met > 5000, "{met}");
    }

    #[test]
    fn a_circle_touching_a_plane_meets_it_where_it_touches() {
        let c = Curve::Circle(crate::geom::Circle {
            frame: crate::math::Frame::WORLD,
            radius: 1.0,
        });
        for side in [1.0, -1.0] {
            let plane = (Point3::new(0.0, side, 0.0), Vec3::Y);
            let zeros = plane_zeros(&c, (0.0, TAU), plane, tol::LINEAR, true);
            let touches: Vec<Point3> = zeros.iter().map(|&t| c.eval(t)).collect();
            assert_eq!(touches.len(), 1, "{touches:?}");
            assert!(touches[0].dist(plane.0) < 1e-12, "{touches:?}");
        }
    }

    #[test]
    fn a_spline_ending_within_the_tolerance_of_a_plane_meets_it_only_where_ends_count() {
        let c = bezier([1.0, 1.0, 1.0, 1e-8]);
        let plane = (Point3::ZERO, Vec3::Z);
        let zeros = plane_zeros(&c, (0.0, 1.0), plane, tol::LINEAR, true);
        assert_eq!(zeros, vec![1.0]);
        let hits = spline_plane_hits(&c, (0.0, 1.0), plane, tol::LINEAR);
        assert_eq!(hits, (vec![], false));
    }
}
