//! Exact rational B-spline forms of the curves and surfaces a contact face may lie on.
//!
//! A spline keeps its own parameters. A conic arc, and the turn of a surface of revolution, are
//! written as rational quadratic arcs of at most a quarter turn each, whose parameter meets the
//! angle at their knots and runs with the tangent of half the angle between them ([`arc_own`]).

use std::f64::consts::{FRAC_PI_2, PI};

use super::{H, raised};
use crate::{
    geom::{Curve, Revolution, Ruled, Surface, bernstein::Net, bezier_runs, spline_piece},
    math::{Point3, Vec2, Vec3},
};

/// Bézier pieces, each with the range of the parameter it covers.
pub(super) type Pieces = Vec<(f64, f64, Vec<H>)>;

/// Knots, and each control point's angle and the factor on its weight.
type Arcs = (Vec<f64>, Vec<(f64, f64)>);

/// How many rounded steps of convex combination a control point worked out with a sine and a
/// cosine counts as: a few units of the last place of its largest coordinate.
const TRIG: usize = 4;

fn hom(p: Point3, w: f64) -> H {
    [p.x * w, p.y * w, p.z * w, w]
}

/// A rational B-spline curve in homogeneous coordinates.
#[derive(Clone, Debug)]
pub(super) struct Form {
    pub(super) deg: usize,
    pub(super) knots: Vec<f64>,
    pub(super) net: Vec<H>,
    /// How many rounded steps of convex combination made the net from the curve's own.
    pub(super) steps: usize,
    /// Where the parameter is the curve's own only at the knots, the angle turned per unit of
    /// it: see [`arc_own`].
    pub(super) arc: Option<f64>,
}

impl Form {
    pub(super) fn domain(&self) -> (f64, f64) {
        (
            self.knots[self.deg],
            self.knots[self.knots.len() - 1 - self.deg],
        )
    }

    /// The same form with every control point put through `f`, an affine map of the point
    /// carried over to homogeneous coordinates, which takes `extra` rounded steps.
    pub(super) fn mapped(&self, f: impl Fn(H) -> H, extra: usize) -> Form {
        Form {
            net: self.net.iter().map(|&h| f(h)).collect(),
            steps: self.steps + extra,
            ..self.clone()
        }
    }

    /// The form cut into Bézier curves at its knots between `lo` and `hi`, each with its
    /// parameter range, and how many steps the cutting took.
    pub(super) fn pieces(&self, lo: f64, hi: f64) -> Option<(Pieces, usize)> {
        let mut cuts = vec![lo];
        cuts.extend(self.knots.iter().copied().filter(|&k| k > lo && k < hi));
        cuts.push(hi);
        cuts.dedup();
        let (runs, k) = bezier_runs(self.deg, &self.knots, &self.net, &cuts)?;
        let out = cuts
            .windows(2)
            .zip(runs)
            .map(|(w, run)| (w[0], w[1], run))
            .collect();
        Some((out, self.steps + k))
    }
}

/// The knots on either side of `s`: the last at or below it short of the end, and the next.
fn around(knots: &[f64], s: f64) -> (f64, f64) {
    let (lo, hi) = (knots[0], knots[knots.len() - 1]);
    let a = knots
        .iter()
        .copied()
        .filter(|&k| k <= s && k < hi)
        .fold(lo, f64::max);
    let b = knots.iter().copied().filter(|&k| k > a).fold(hi, f64::min);
    (a, b)
}

/// The own parameter at `s` of an arc form with knots `knots`, turning `turn` radians per unit
/// of its own parameter. Between two knots `a` and `b` the rational quadratic arc of weights
/// 1, cos α, 1, `α` half its angle, puts its point at angle `φ` from its middle where
/// `tan(φ/2) = tan(α/2)·(2σ − 1)`, `σ` the share of the way from `a` to `b` (Piegl and Tiller,
/// *The NURBS Book*, 2nd ed., §7.5); its own parameter runs with the angle.
pub(super) fn arc_own(knots: &[f64], turn: f64, s: f64) -> f64 {
    let (a, b) = around(knots, s);
    if b <= a {
        return s;
    }
    let half = 0.5 * turn * (b - a);
    let sigma = (s - a) / (b - a);
    let phi = 2.0 * ((0.5 * half).tan() * (2.0 * sigma - 1.0)).atan();
    0.5 * (a + b) + phi / turn
}

/// The arcs over `lo..hi` of a parameter whose angle is `angle` of it, an affine map: the
/// knots, at most a quarter turn apart, and each control point's angle and the factor on its
/// weight. `None` past sixteen turns.
fn arcs(lo: f64, hi: f64, angle: impl Fn(f64) -> f64) -> Option<Arcs> {
    let sweep = (angle(hi) - angle(lo)).abs();
    if !(lo < hi && sweep.is_finite() && sweep > 0.0) {
        return None;
    }
    let n = (sweep / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
    if n > 64 {
        return None;
    }
    let wm = (0.5 * sweep / n as f64).cos();
    let at = |k: usize| {
        if k == n {
            hi
        } else {
            lo + (hi - lo) * k as f64 / n as f64
        }
    };
    let mut knots = vec![lo; 3];
    let mut pts = vec![(angle(lo), 1.0)];
    for k in 0..n {
        let (t0, t1) = (at(k), at(k + 1));
        pts.push((0.5 * (angle(t0) + angle(t1)), wm));
        pts.push((angle(t1), 1.0));
        knots.extend([t1, t1]);
    }
    knots.push(hi);
    Some((knots, pts))
}

/// The arcs of a turn whose parameter is its angle, as [`arcs`] gives them, but one between each
/// two of `breaks`, rising: to meet a turn written with those knots. `None` where two breaks are
/// 0.9 of a half turn or more apart, past which an arc's middle weight, the cosine of half its
/// angle, nears 0.
fn arcs_at(breaks: &[f64]) -> Option<Arcs> {
    let (&first, &last) = (breaks.first()?, breaks.last()?);
    let mut knots = vec![first; 3];
    let mut pts = vec![(first, 1.0)];
    for w in breaks.windows(2) {
        let half = 0.5 * (w[1] - w[0]);
        if !(half > 0.0 && half < 0.45 * PI) {
            return None;
        }
        pts.push((w[0] + half, half.cos()));
        pts.push((w[1], 1.0));
        knots.extend([w[1], w[1]]);
    }
    knots.push(last);
    (breaks.len() >= 2).then_some((knots, pts))
}

/// The arc `centre + cos θ·x + sin θ·y`, `θ = angle(t)`, over `lo..hi` of `t`.
fn conic(
    centre: Point3,
    x: Vec3,
    y: Vec3,
    lo: f64,
    hi: f64,
    angle: impl Fn(f64) -> f64,
    turn: f64,
) -> Option<Form> {
    let (knots, pts) = arcs(lo, hi, angle)?;
    let net = pts
        .iter()
        .map(|&(t, f)| {
            let p = centre * f + x * t.cos() + y * t.sin();
            [p.x, p.y, p.z, f]
        })
        .collect();
    Some(Form {
        deg: 2,
        knots,
        net,
        steps: TRIG,
        arc: Some(turn),
    })
}

/// The curve as a rational B-spline over at least `lo..hi` of its own parameter, where that
/// lies in its domain: a line of degree one, a circle or an ellipse as arcs, a spline as it is,
/// a periodic one unrolled over the periods that cover `lo..hi`. Its domain is cut to `lo..hi`
/// where the curve has no end of its own; a spline keeps its own.
pub(super) fn curve_form(c: &Curve, lo: f64, hi: f64) -> Option<Form> {
    if !(lo < hi && lo.is_finite() && hi.is_finite()) {
        return None;
    }
    match c {
        Curve::Line(l) => Some(Form {
            deg: 1,
            knots: vec![lo, lo, hi, hi],
            net: vec![
                hom(l.origin + l.dir * lo, 1.0),
                hom(l.origin + l.dir * hi, 1.0),
            ],
            steps: 1,
            arc: None,
        }),
        Curve::Circle(ci) => conic(
            ci.frame.origin,
            ci.frame.x * ci.radius,
            ci.frame.y * ci.radius,
            lo,
            hi,
            |t| t,
            1.0,
        ),
        Curve::Ellipse(e) => conic(
            e.frame.origin,
            e.frame.x * e.major,
            e.frame.y * e.minor,
            lo,
            hi,
            |t| t,
            1.0,
        ),
        Curve::BSpline(b) => {
            let net: Vec<H> = b.control_points().iter().map(|&p| hom(p, 1.0)).collect();
            spline_curve(b.degree(), b.knots(), net, b.period(), lo, hi)
        }
        Curve::Nurbs(n) => spline_curve(n.degree(), n.knots(), n.homogeneous(), n.period(), lo, hi),
        Curve::Intersection(_) => None,
    }
}

fn spline_curve(
    p: usize,
    knots: &[f64],
    net: Vec<H>,
    period: Option<f64>,
    lo: f64,
    hi: f64,
) -> Option<Form> {
    let (d0, d1) = (knots[p], knots[knots.len() - 1 - p]);
    if period.is_some() && (lo < d0 || hi > d1) {
        let (knots, net, steps) = unroll(p, knots, &net, lo, hi)?;
        return Some(Form {
            deg: p,
            knots,
            net,
            steps,
            arc: None,
        });
    }
    (lo.max(d0) < hi.min(d1)).then(|| Form {
        deg: p,
        knots: knots.to_vec(),
        net,
        steps: 0,
        arc: None,
    })
}

/// A closed curve's net over the whole periods that cover `lo..hi`: one period clamped at its
/// ends by knot insertion, then copies of it a period apart, their parameters shifted by
/// whole periods. Also the steps the clamping took. `None` past sixteen periods.
fn unroll(
    p: usize,
    knots: &[f64],
    net: &[H],
    lo: f64,
    hi: f64,
) -> Option<(Vec<f64>, Vec<H>, usize)> {
    let (d0, d1) = (knots[p], knots[knots.len() - 1 - p]);
    let period = d1 - d0;
    if period.is_nan() || period <= 0.0 {
        return None;
    }
    let (one_k, one_n) = spline_piece(p, knots, net, (d0, d1));
    let first = ((lo - d0) / period).floor();
    let copies = ((hi - (d0 + first * period)) / period).ceil().max(1.0);
    if !(first.is_finite() && copies <= 16.0) {
        return None;
    }
    let shift = first * period;
    let mut k: Vec<f64> = one_k.iter().map(|&x| x + shift).collect();
    let mut n = one_n.clone();
    for c in 1..copies as usize {
        let s = shift + c as f64 * period;
        k.extend(one_k[p + 1..].iter().map(|&x| x + s));
        n.extend_from_slice(&one_n);
    }
    Some((k, n, 2 * p))
}

/// A rational tensor-product B-spline in homogeneous coordinates, rows along u.
#[derive(Clone, Debug)]
pub(super) struct Spline {
    pub(super) deg: [usize; 2],
    pub(super) knots: [Vec<f64>; 2],
    pub(super) n: [usize; 2],
    pub(super) net: Vec<H>,
    /// How many rounded steps of convex combination made the net from the surface's own.
    pub(super) steps: usize,
    /// Along each parameter, as [`Form::arc`].
    pub(super) arc: [Option<f64>; 2],
}

impl Spline {
    /// The surface as a rational B-spline over at least `window` of its parameters, where it
    /// has one: a spline surface as it is (a closed one unrolled where the window runs past its
    /// domain); an extrusion with its curve's form along u and a line of degree one along v; a
    /// surface of revolution with its turn as arcs along u and its curve's form along v (Piegl
    /// and Tiller, §8.5, Algorithm A8.1); a ruled surface with its two curves made one degree
    /// and cut at the same knots, and a line of degree one across (§8.2).
    pub(super) fn of(s: &Surface, w: (Vec2, Vec2)) -> Option<Spline> {
        match s {
            Surface::Nurbs(n) => {
                let (du, dv) = n.degrees();
                let (ku, kv) = n.knots();
                let (nu, nv) = n.counts();
                let weights = n.weights();
                let net = n
                    .control_points()
                    .iter()
                    .enumerate()
                    .map(|(i, &p)| hom(p, weights.map_or(1.0, |w| w[i])))
                    .collect();
                let mut out = Spline {
                    deg: [du, dv],
                    knots: [ku.to_vec(), kv.to_vec()],
                    n: [nu, nv],
                    net,
                    steps: 0,
                    arc: [None, None],
                };
                for (axis, period) in [n.u_period(), n.v_period()].into_iter().enumerate() {
                    let (lo, hi) = (get(w.0, axis), get(w.1, axis));
                    let (d0, d1) = out.domain(axis);
                    if period.is_some() && (lo < d0 || hi > d1) {
                        out = out.unrolled(axis, lo, hi)?;
                    }
                }
                Some(out)
            }
            Surface::Extrusion(e) => {
                let f = curve_form(&e.curve, w.0.x, w.1.x)?;
                across(&f, w.0.y, w.1.y, |h, v| {
                    [
                        h[0] + e.dir.x * v * h[3],
                        h[1] + e.dir.y * v * h[3],
                        h[2] + e.dir.z * v * h[3],
                        h[3],
                    ]
                })
            }
            Surface::Revolution(r) => revolution(r, w),
            Surface::Ruled(r) => ruled(r, w),
            _ => None,
        }
    }

    /// A surface of revolution as [`Spline::of`] writes it over `v` of its curve's parameter, but
    /// with its turn as one arc between each two of `breaks`, rising angles ([`arcs_at`]).
    pub(super) fn turned(s: &Surface, breaks: &[f64], v: (f64, f64)) -> Option<Spline> {
        match s {
            Surface::Revolution(r) => revolved(r, arcs_at(breaks)?, v),
            _ => None,
        }
    }

    pub(super) fn domain(&self, axis: usize) -> (f64, f64) {
        let (k, p) = (&self.knots[axis], self.deg[axis]);
        (k[p], k[k.len() - 1 - p])
    }

    /// The surface's own parameter along `axis` at the spline's `s`.
    pub(super) fn own(&self, axis: usize, s: f64) -> f64 {
        match self.arc[axis] {
            Some(turn) => arc_own(&self.knots[axis], turn, s),
            None => s,
        }
    }

    /// The knots strictly between `lo` and `hi`, each once.
    pub(super) fn knots_inside(&self, axis: usize, lo: f64, hi: f64) -> Vec<f64> {
        let mut out: Vec<f64> = self.knots[axis]
            .iter()
            .copied()
            .filter(|&k| k > lo && k < hi)
            .collect();
        out.dedup();
        out
    }

    /// The same surface with its net along `axis`, closed, unrolled over `lo..hi` ([`unroll`]).
    fn unrolled(&self, axis: usize, lo: f64, hi: f64) -> Option<Spline> {
        let [nu, nv] = self.n;
        let line = |k: usize| -> Vec<H> {
            if axis == 0 {
                (0..nu).map(|i| self.net[i * nv + k]).collect()
            } else {
                self.net[k * nv..(k + 1) * nv].to_vec()
            }
        };
        let lines = if axis == 0 { nv } else { nu };
        let p = self.deg[axis];
        let mut knots = Vec::new();
        let mut steps = 0;
        let mut out: Vec<Vec<H>> = Vec::with_capacity(lines);
        for k in 0..lines {
            let (kn, net, s) = unroll(p, &self.knots[axis], &line(k), lo, hi)?;
            knots = kn;
            steps = s;
            out.push(net);
        }
        let len = out[0].len();
        let mut s = self.clone();
        s.knots[axis] = knots;
        s.n[axis] = len;
        s.steps += steps;
        s.net = if axis == 0 {
            (0..len)
                .flat_map(|i| out.iter().map(move |l| l[i]))
                .collect()
        } else {
            out.concat()
        };
        Some(s)
    }

    /// The Bézier patches between the splits along u, `us`, and along v, `vs`, which hold every
    /// knot strictly inside their range: rows along u of `deg[1] + 1` points, by u run then v
    /// run. Also the most knots inserted along one line, each a rounded step.
    pub(super) fn patches(&self, us: &[f64], vs: &[f64]) -> Option<(Vec<Vec<H>>, usize)> {
        let [du, dv] = self.deg;
        let [nu, nv] = self.n;
        let mut steps = 0;
        // Along u in each column, then along v in each row of each run.
        let mut columns = Vec::with_capacity(nv);
        for j in 0..nv {
            let col: Vec<H> = (0..nu).map(|i| self.net[i * nv + j]).collect();
            let (runs, k) = bezier_runs(du, &self.knots[0], &col, us)?;
            steps = steps.max(k);
            columns.push(runs);
        }
        let mut out = vec![vec![[0.0; 4]; (du + 1) * (dv + 1)]; (us.len() - 1) * (vs.len() - 1)];
        let mut across = 0;
        for a in 0..us.len() - 1 {
            for r in 0..=du {
                let row: Vec<H> = columns.iter().map(|c| c[a][r]).collect();
                let (runs, k) = bezier_runs(dv, &self.knots[1], &row, vs)?;
                across = across.max(k);
                for (b, run) in runs.into_iter().enumerate() {
                    out[a * (vs.len() - 1) + b][r * (dv + 1)..(r + 1) * (dv + 1)]
                        .copy_from_slice(&run);
                }
            }
        }
        Some((out, self.steps + steps + across))
    }
}

/// Parameter `i` of `v`: 0 for u, 1 for v.
fn get(v: Vec2, i: usize) -> f64 {
    if i == 0 { v.x } else { v.y }
}

/// The form along u and a line of degree one along v from `v0` to `v1`, `at(h, v)` the
/// control point `h` taken to `v`.
fn across(f: &Form, v0: f64, v1: f64, at: impl Fn(H, f64) -> H) -> Option<Spline> {
    if !(v0 < v1 && v0.is_finite() && v1.is_finite()) {
        return None;
    }
    let net = f.net.iter().flat_map(|&h| [at(h, v0), at(h, v1)]).collect();
    Some(Spline {
        deg: [f.deg, 1],
        knots: [f.knots.clone(), vec![v0, v0, v1, v1]],
        n: [f.net.len(), 2],
        net,
        steps: f.steps + 1,
        arc: [f.arc, None],
    })
}

/// A surface of revolution over `w`: each control point of its curve's form turned through the
/// window's angles as rational quadratic arcs about the axis, weights multiplied (Piegl and
/// Tiller, §8.5, Algorithm A8.1).
fn revolution(r: &Revolution, w: (Vec2, Vec2)) -> Option<Spline> {
    revolved(r, arcs(w.0.x, w.1.x, |t| t)?, (w.0.y, w.1.y))
}

/// A surface of revolution over `v` of its curve's parameter: each control point of its curve's
/// form turned through the angles of the arcs `turn` ([`arcs`]) about the axis, weights
/// multiplied (Piegl and Tiller, §8.5, Algorithm A8.1).
fn revolved(r: &Revolution, turn: Arcs, v: (f64, f64)) -> Option<Spline> {
    let (knots, arc) = turn;
    let z = r.axis.unit()?;
    let prof = curve_form(&r.curve, v.0, v.1)?;
    let o = r.origin;
    let m = prof.net.len();
    let mut net = Vec::with_capacity(arc.len() * m);
    for &(t, f) in &arc {
        let (s, c) = t.sin_cos();
        for h in &prof.net {
            let xw = Vec3::new(h[0], h[1], h[2]);
            // The point's circle, all times its weight: its centre on the axis and its radius.
            let cw = o * h[3] + z * (xw - o * h[3]).dot(z);
            let rw = xw - cw;
            let p = cw * f + rw * c + z.cross(rw) * s;
            net.push([p.x, p.y, p.z, h[3] * f]);
        }
    }
    Some(Spline {
        deg: [2, prof.deg],
        knots: [knots, prof.knots.clone()],
        n: [arc.len(), m],
        net,
        steps: prof.steps + 2 * TRIG,
        arc: [Some(1.0), prof.arc],
    })
}

/// One curve of a ruled surface as a form along its u over `u0..u1`, clamped at both: the
/// curve's parameter runs from `range.0` at u = 0 to `range.1` at u = 1.
fn side(c: &Curve, range: (f64, f64), u0: f64, u1: f64) -> Option<Form> {
    let (r0, r1) = range;
    let t = |u: f64| r0 + u * (r1 - r0);
    let turn = (r1 - r0).abs();
    let conic_side = |centre: Point3, x: Vec3, y: Vec3| conic(centre, x, y, u0, u1, t, turn);
    match c {
        Curve::Circle(ci) => {
            return conic_side(
                ci.frame.origin,
                ci.frame.x * ci.radius,
                ci.frame.y * ci.radius,
            );
        }
        Curve::Ellipse(e) => {
            return conic_side(e.frame.origin, e.frame.x * e.major, e.frame.y * e.minor);
        }
        _ => {}
    }
    let (ta, tb) = (t(u0), t(u1));
    let (lo, hi) = (ta.min(tb), ta.max(tb));
    let f = curve_form(c, lo, hi)?;
    let (d0, d1) = f.domain();
    if !(lo >= d0 && hi <= d1 && lo < hi) {
        return None;
    }
    let (knots, mut net) = spline_piece(f.deg, &f.knots, &f.net, (lo, hi));
    let p = f.deg;
    let mut knots: Vec<f64> = knots.iter().map(|&k| (k - r0) / (r1 - r0)).collect();
    if r1 < r0 {
        knots.reverse();
        net.reverse();
    }
    let len = knots.len();
    for (i, k) in knots.iter_mut().enumerate() {
        if i <= p {
            *k = u0;
        } else if i >= len - 1 - p {
            *k = u1;
        }
    }
    Some(Form {
        deg: p,
        knots,
        net,
        steps: f.steps + 2 * p + 1,
        arc: None,
    })
}

/// A ruled surface over `w`, its u cut to `0..1`: `(1 − v)·a(u) + v·b(u)` with each curve a
/// rational form. Over each run between the knots of either, the rows at v = 0 and v = 1 are
/// `a`'s numerator times `b`'s weight and `b`'s numerator times `a`'s weight, both over the
/// product of the weights (Piegl and Tiller, §8.2, the curves first made one degree and cut at
/// the same knots; the products keep the blend in the points rather than in their numerators).
fn ruled(r: &Ruled, w: (Vec2, Vec2)) -> Option<Spline> {
    let (u0, u1) = (w.0.x.max(0.0), w.1.x.min(1.0));
    let (v0, v1) = (w.0.y, w.1.y);
    if !(u0 < u1 && v0 < v1 && v0.is_finite() && v1.is_finite()) {
        return None;
    }
    let a = side(&r.a, r.a_range, u0, u1)?;
    let b = side(&r.b, r.b_range, u0, u1)?;
    let arc = match (a.arc, b.arc) {
        (None, None) => None,
        (Some(x), Some(y)) if (x - y).abs() <= 1e-12 * x && a.knots == b.knots => Some(x),
        _ => return None,
    };
    let mut cuts: Vec<f64> = a
        .knots
        .iter()
        .chain(&b.knots)
        .copied()
        .filter(|&k| k > u0 && k < u1)
        .collect();
    cuts.extend([u0, u1]);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let (ra, ka) = bezier_runs(a.deg, &a.knots, &a.net, &cuts)?;
    let (rb, kb) = bezier_runs(b.deg, &b.knots, &b.net, &cuts)?;
    let q = a.deg.max(b.deg);
    let flat = |f: &Form| f.net.iter().all(|h| h[3] == f.net[0][3]);
    let polynomial = flat(&a) && flat(&b);
    let lift = |run: Vec<H>, deg: usize| raised(run, [deg + 1, 1], [q + 1, 1]).0;
    let comp = |run: &[H], k: usize| Net {
        rows: run.len(),
        cols: 1,
        c: run.iter().map(|h| h[k]).collect(),
    };
    // Each run's two rows, as nets of the same degree.
    let mut rows: Vec<(Vec<H>, Vec<H>)> = Vec::with_capacity(cuts.len() - 1);
    for (x, y) in ra.into_iter().zip(rb) {
        let (x, y) = (lift(x, a.deg), lift(y, b.deg));
        if polynomial {
            let unit = |h: &H| [h[0] / h[3], h[1] / h[3], h[2] / h[3], 1.0];
            rows.push((x.iter().map(unit).collect(), y.iter().map(unit).collect()));
            continue;
        }
        let (wx, wy) = (comp(&x, 3), comp(&y, 3));
        let ww = wx.times(&wy);
        let num = |run: &[H], other: &Net| -> Vec<H> {
            let c: [Net; 3] = std::array::from_fn(|k| comp(run, k).times(other));
            (0..ww.c.len())
                .map(|i| [c[0].c[i], c[1].c[i], c[2].c[i], ww.c[i]])
                .collect()
        };
        rows.push((num(&x, &wy), num(&y, &wx)));
    }
    let deg = rows[0].0.len() - 1;
    let mut knots = vec![u0; deg + 1];
    for &c in &cuts[1..cuts.len() - 1] {
        knots.extend(std::iter::repeat_n(c, deg));
    }
    knots.extend(std::iter::repeat_n(u1, deg + 1));
    let blend =
        |x: &H, y: &H, v: f64| -> H { std::array::from_fn(|k| (1.0 - v) * x[k] + v * y[k]) };
    let mut net = Vec::new();
    for (i, (x, y)) in rows.iter().enumerate() {
        for k in usize::from(i > 0)..=deg {
            net.push(blend(&x[k], &y[k], v0));
            net.push(blend(&x[k], &y[k], v1));
        }
    }
    let steps = a.steps.max(b.steps) + ka.max(kb) + q + 2 * (q + 1) + 2;
    Some(Spline {
        deg: [deg, 1],
        knots: [knots, vec![v0, v0, v1, v1]],
        n: [net.len() / 2, 2],
        net,
        steps,
        arc: [arc, None],
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{Circle, Ellipse, Extrusion, Line, NurbsCurve},
        math::Frame,
    };
    use std::f64::consts::PI;

    /// The patches' point at the spline's `(s, t)`, found by the run that holds it.
    fn eval(sp: &Spline, s: f64, t: f64) -> Point3 {
        let cuts = |axis: usize| {
            let (lo, hi) = sp.domain(axis);
            let mut v = vec![lo];
            v.extend(sp.knots_inside(axis, lo, hi));
            v.push(hi);
            v
        };
        let (us, vs) = (cuts(0), cuts(1));
        let (nets, _) = sp.patches(&us, &vs).unwrap();
        let i = us.windows(2).position(|w| s <= w[1]).unwrap();
        let j = vs.windows(2).position(|w| t <= w[1]).unwrap();
        let (rows, cols) = (sp.deg[0] + 1, sp.deg[1] + 1);
        let bz = crate::geom::Bezier::from_net(
            Vec2::new(us[i], vs[j]),
            Vec2::new(us[i + 1], vs[j + 1]),
            rows,
            cols,
            nets[i * (vs.len() - 1) + j].clone(),
        );
        let [h, _, _] = bz.at(
            (s - us[i]) / (us[i + 1] - us[i]),
            (t - vs[j]) / (vs[j + 1] - vs[j]),
        );
        Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
    }

    /// Every form below is its surface at the surface's own parameters.
    fn agrees(s: &Surface, w: (Vec2, Vec2)) {
        let sp = Spline::of(s, w).unwrap();
        for i in 0..=6 {
            for j in 0..=5 {
                let (a, b) = (i as f64 / 6.0, j as f64 / 5.0);
                let ss = w.0.x + a * (w.1.x - w.0.x);
                let tt = w.0.y + b * (w.1.y - w.0.y);
                let p = eval(&sp, ss, tt);
                let q = s.eval(sp.own(0, ss), sp.own(1, tt));
                assert!(
                    p.dist(q) < 1e-12 * (1.0 + q.max_abs()),
                    "{p:?} {q:?} at {ss} {tt}"
                );
            }
        }
    }

    fn circle(r: f64) -> Curve {
        Curve::Circle(Circle {
            frame: Frame::new(Vec3::new(1.0, 2.0, 0.5), Vec3::new(0.2, 0.1, 1.0), Vec3::X).unwrap(),
            radius: r,
        })
    }

    fn profile() -> Curve {
        Curve::Nurbs(Box::new(
            NurbsCurve::new(
                2,
                vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
                vec![
                    Vec3::new(1.0, 0.0, 0.0),
                    Vec3::new(2.0, 0.0, 1.0),
                    Vec3::new(1.5, 0.0, 2.0),
                    Vec3::new(2.5, 0.0, 3.0),
                ],
                Some(vec![1.0, 0.8, 1.3, 1.0]),
            )
            .unwrap(),
        ))
    }

    #[test]
    fn swept_surfaces_have_exact_spline_forms_in_their_own_parameters() {
        let w = |a: f64, b: f64, c: f64, d: f64| (Vec2::new(a, c), Vec2::new(b, d));
        let ellipse = Curve::Ellipse(Ellipse {
            frame: Frame::WORLD,
            major: 3.0,
            minor: 1.5,
        });
        let line = Curve::Line(Line {
            origin: Vec3::new(0.0, 1.0, 0.0),
            dir: Vec3::new(0.6, 0.0, 0.8),
        });
        let dir = Vec3::new(0.1, 0.2, 1.0).unit().unwrap();
        for c in [circle(2.0), ellipse.clone(), line.clone(), profile()] {
            let e = Surface::Extrusion(Box::new(Extrusion {
                curve: c.clone(),
                dir,
            }));
            let u = if matches!(c, Curve::Nurbs(_)) {
                (0.1, 0.9)
            } else {
                (-1.0, 4.5)
            };
            agrees(&e, w(u.0, u.1, -2.0, 3.0));
        }
        for c in [profile(), line.clone(), circle(0.5)] {
            let r = Surface::Revolution(Box::new(Revolution {
                curve: c.clone(),
                origin: Vec3::new(0.0, 0.0, -1.0),
                axis: Vec3::Z,
            }));
            let v = if matches!(c, Curve::Nurbs(_)) {
                (0.05, 0.95)
            } else {
                (0.3, 2.0)
            };
            agrees(&r, w(-0.4, 1.7 * PI, v.0, v.1));
            agrees(&r, w(2.0, 2.3, v.0, v.1));
        }
        for (a, ar, b, br) in [
            (line.clone(), (0.0, 2.0), profile(), (1.0, 0.0)),
            (circle(2.0), (0.0, 2.0), circle(1.0), (1.0, 3.0)),
            (ellipse.clone(), (3.0, 0.5), circle(1.0), (2.0, -0.5)),
        ] {
            let r = Surface::Ruled(Box::new(Ruled {
                a,
                a_range: ar,
                b,
                b_range: br,
            }));
            agrees(&r, w(0.0, 1.0, -0.5, 1.5));
            agrees(&r, w(0.2, 0.7, 0.0, 1.0));
        }
    }
}
