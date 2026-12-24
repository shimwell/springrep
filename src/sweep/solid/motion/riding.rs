//! A frame riding a path ([`Motion::Along`]), with its derivatives carried through and bounded.
//!
//! The frame's axes are `x = c′/|c′|`, `z` the part of `up` square to `x`, made a unit, and
//! `y = z × x`. Their rates turn the frame about its own axes at `ω = (y′·z, z′·x, x′·y)`, and its
//! origin goes along `x` at `|c′|`. The body is drawn in the frame as it stands at the range's
//! start, `F₀`, and is carried by `F(τ)·F₀⁻¹`, whose twist in the body's own frame is that one
//! taken there by `F₀`. The third derivative of `ω` takes the path's fifth.

use super::{BackBounds, Motion, PoseJet, Riding, raised, riding};
use crate::{
    geom::{BSpline, Curve},
    math::{Point3, Vec3},
    numeric::jet::{Jet, Jet3},
    sweep::solid::funnel::{
        self,
        iv::{Ad, D2, Iv},
    },
};

/// The most times the pieces a path motion is bounded over are halved: a fail-safe; the bounds
/// hold whatever the count, and fewer pieces only make them looser.
const HALVINGS: usize = 12;

/// A spline's value and first five derivatives at `t`: the derivatives of a spline are splines on
/// its own knots whose control points are its control points' differences over their knots'
/// (L. Piegl and W. Tiller, "The NURBS Book", 2nd ed., 1997, sec. 3.3), each read by de Boor's
/// recurrence. `None` for one that runs round.
fn spline(b: &BSpline, t: f64) -> Option<[Vec3; 6]> {
    if b.is_periodic() {
        return None;
    }
    let (p, u, n) = (b.degree(), b.knots(), b.control_points().len());
    let i = u[p + 1..n].partition_point(|&k| k <= t) + p;
    let mut ctrl = b.control_points()[i - p..=i].to_vec();
    let mut out = [Vec3::ZERO; 6];
    for (k, value) in out.iter_mut().enumerate().take(p + 1) {
        // The `k`th derivative's points on the span, of degree `d`: the `j`th weighs the knots
        // from `i − d + j` on.
        let d = p - k;
        let mut row = ctrl.clone();
        for r in 1..=d {
            for j in (r..=d).rev() {
                let start = u[i - d + j];
                let share = (t - start) / (u[i + 1 + j - r] - start);
                row[j] = row[j - 1].lerp(row[j], share);
            }
        }
        *value = row[d];
        if d > 0 {
            ctrl = (0..d)
                .map(|j| {
                    let (lo, hi) = (u[i + 1 + j - d], u[i + 1 + j]);
                    (ctrl[j + 1] - ctrl[j]) * (d as f64 / (hi - lo))
                })
                .collect();
        }
    }
    Some(out)
}

/// A path's place and its first five derivatives at `t`; `None` for a curve they are not known of.
fn derivatives(path: &Curve, t: f64) -> Option<[Vec3; 6]> {
    let round = |o: Point3, x: Vec3, y: Vec3| {
        let (s, c) = t.sin_cos();
        let (a, b) = (x * c + y * s, y * c - x * s);
        [o + a, b, -a, -b, a, b]
    };
    match path {
        Curve::Line(l) => {
            let z = Vec3::ZERO;
            Some([l.origin + l.dir * t, l.dir, z, z, z, z])
        }
        Curve::Circle(c) => Some(round(
            c.frame.origin,
            c.frame.x * c.radius,
            c.frame.y * c.radius,
        )),
        Curve::BSpline(b) => spline(b, t),
        _ => None,
    }
}

/// The frame at a jet: its origin, its axes, its turning rate about its own axes and its origin's
/// speed, both along `τ`.
struct Frame {
    origin: Jet3,
    axes: [Jet3; 3],
    omega: Jet3,
    speed: Jet,
}

/// The frame riding `path` over `range` at `tau`.
fn frame(path: &Curve, range: (f64, f64), up: Vec3, tau: Jet) -> Option<Frame> {
    let dt = range.1 - range.0;
    let at = derivatives(path, range.0 + dt * tau.value())?;
    let off = (tau - Jet::constant(tau.value())) * dt;
    let k = Jet3::constant;
    // The `m`th derivative by its series in what the parameter is off by.
    let der = |m: usize| {
        let d = |n: usize| at.get(n).map_or(Jet3::constant(Vec3::ZERO), |v| k(*v));
        let third = d(m + 3).times(1.0 / 3.0).scale(off);
        let second = (d(m + 2) + third).times(0.5).scale(off);
        d(m) + (d(m + 1) + second).scale(off)
    };
    let (d1, d2) = (der(1), der(2));
    let unit = |v: Jet3, dv: Jet3| {
        let len = v.dot(v).sqrt();
        let (e, r) = (v.scale(len.recip()), len.recip());
        (e, (dv - e.scale(dv.dot(e))).scale(r), len)
    };
    let (x, dx, len) = unit(d1, d2);
    let up = k(up);
    let w = up - x.scale(up.dot(x));
    let dw = k(Vec3::ZERO) - (dx.scale(up.dot(x)) + x.scale(up.dot(dx)));
    let (z, dz, _) = unit(w, dw);
    let y = z.cross(x);
    let dy = dz.cross(x) + z.cross(dx);
    Some(Frame {
        origin: der(0),
        axes: [x, y, z],
        omega: Jet3::new(dy.dot(z), dz.dot(x), dx.dot(y)).times(dt),
        speed: len * dt,
    })
}

/// The pose at `tau` of a body a frame riding `path` carries.
pub(super) fn pose(path: &Curve, range: (f64, f64), up: Vec3, tau: Jet) -> Option<PoseJet> {
    let f = frame(path, range, up, tau)?;
    let start = riding(path, up, range.0)?;
    let k = Jet3::constant;
    // A vector of the body as drawn is `Σ (v·eᵢ)·aᵢ`, `e` the start's axes and `a` the frame's.
    let of = |v: Vec3| {
        (0..3).fold(k(Vec3::ZERO), |s, i| {
            s + f.axes[i].times(v.dot(start.axes[i]))
        })
    };
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(of);
    let r = [[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]];
    Some(PoseJet {
        r,
        t: f.origin - of(start.origin),
    })
}

/// The frame's own twist `(ω, v)`, taken to the body as drawn by the start's frame.
fn drawn(start: &Riding, omega: Jet3, speed: Jet) -> (Jet3, Jet3) {
    let k = Jet3::constant;
    let [x, y, z] = start.axes.map(k);
    let w = x.scale(omega.x) + y.scale(omega.y) + z.scale(omega.z);
    (w, x.scale(speed) + k(start.origin).cross(w))
}

/// The body twist at `tau` of a body a frame riding `path` carries.
pub(super) fn body_twist(
    path: &Curve,
    range: (f64, f64),
    up: Vec3,
    tau: Jet,
) -> Option<(Jet3, Jet3)> {
    let f = frame(path, range, up, tau)?;
    Some(drawn(&riding(path, up, range.0)?, f.omega, f.speed))
}

/// A run of instants of a path motion: the most its frame turns by and its origin goes by a unit
/// of `τ` there, and a ball the origin stays in.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Stretch {
    omega: f64,
    speed: f64,
    /// The most their rates of change along `τ` reach.
    rates: (f64, f64),
    center: Point3,
    radius: f64,
}

/// Bounds of a path motion: over the whole of it, and run by run.
pub(super) struct Bounds {
    pub whole: BackBounds,
    pub runs: Vec<Stretch>,
}

/// The most the vector of `v`'s parts reaches.
fn most(v: [Iv; 3]) -> f64 {
    v.iter().map(|x| x.mag() * x.mag()).sum::<f64>().sqrt()
}

/// The bounds of `motion`, a frame riding `path` over `range`, from interval bounds of its twist
/// ([`funnel::twist2`]) over ever shorter runs, until the most they say is no more than a tenth over
/// the most read in the middles of the runs: a matter of cost alone. `None` where there are none, or where the path has a knot inside the
/// range: its higher derivatives jump there, and what is solved on them does not go on through.
///
/// `M⁻¹·p = A·p + a` moves at `−(ω × · + V)`, the body twist's: so `A′ = −ΩA`, `Ω` the cross
/// product with `ω`, and `a′ = −(Ωa + V)`, and Leibniz's rule bounds the derivatives after by those
/// of `Ω` and `V`.
pub(super) fn bounds(motion: &Motion, path: &Curve, range: (f64, f64), up: Vec3) -> Option<Bounds> {
    if !path.breakpoints(range.0, range.1).is_empty() {
        return None;
    }
    let start = riding(path, up, range.0)?.origin;
    let dt = range.1 - range.0;
    let at = |n: usize| -> Option<Bounds> {
        let (mut w, mut v, mut far) = ([0.0f64; 4], [0.0f64; 4], 0.0f64);
        let mut runs = Vec::new();
        for k in 0..n {
            let [lo, hi] = [k, k + 1].map(|k| k as f64 / n as f64);
            let (o, vel) = funnel::twist2(motion, D2::var(lo, hi))?;
            let part = |x: &[D2; 3], j: usize| {
                most(std::array::from_fn(|i| match j {
                    0 => x[i].v,
                    1 => x[i].d,
                    2 => x[i].dd,
                    _ => x[i].ddd,
                }))
            };
            for j in 0..4 {
                w[j] = w[j].max(part(&o, j));
                v[j] = v[j].max(part(&vel, j));
            }
            // The origin of the frame as drawn moves along its x alone: at `ω × o + V`.
            let place = [start.x, start.y, start.z].map(D2::constant);
            let along = cross_plus(&o, &place, &vel);
            let speed = most(along.map(|x| x.v));
            let mid = path.eval(range.0 + dt * 0.5 * (lo + hi));
            let radius = 0.5 * speed * (hi - lo);
            runs.push(Stretch {
                omega: part(&o, 0),
                speed,
                rates: (part(&o, 1), most(along.map(|x| x.d))),
                center: mid,
                radius,
            });
            // `|a| = |A⁻¹a|`, how far the pose puts the origin: no farther than the frame's origin
            // and the origin's own way from it as drawn.
            far = far.max((mid - Point3::ZERO).norm() + radius + (start - Point3::ZERO).norm());
        }
        let choose = [
            [1.0, 0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0, 0.0],
            [1.0, 2.0, 1.0, 0.0],
            [1.0, 3.0, 3.0, 1.0],
        ];
        let (mut lin, mut shift) = ([1.0, 0.0, 0.0, 0.0, 0.0], [far, 0.0, 0.0, 0.0, 0.0]);
        for k in 0..4 {
            for j in 0..=k {
                lin[k + 1] += choose[k][j] * w[j] * lin[k - j];
                shift[k + 1] += choose[k][j] * w[j] * shift[k - j];
            }
            shift[k + 1] += v[k];
        }
        // Each sums at most five rounded products.
        Some(Bounds {
            whole: BackBounds {
                lin: lin.map(raised),
                shift: shift.map(raised),
                omega: [w[0], w[1], w[2]],
                v: [v[0], v[1], v[2]],
            },
            runs,
        })
    };
    // The most the bounds say, and the most read at the runs' own middles.
    let mut got = None;
    for k in 0..=HALVINGS {
        let n = 1 << k;
        got = at(n).or(got);
        let Some(b) = got.as_ref().filter(|b: &&Bounds| b.runs.len() == n) else {
            continue;
        };
        let read = (0..n).fold((0.0f64, 0.0f64), |m, i| {
            let tw = motion.body_twist((i as f64 + 0.5) / n as f64);
            (m.0.max(tw.omega.norm()), m.1.max(tw.at(start).norm()))
        });
        let most = (b.runs.iter()).fold((0.0f64, 0.0f64), |m, r| {
            (m.0.max(r.omega), m.1.max(r.speed))
        });
        // The slack is for a turning that is nothing but its bounds' rounding.
        let near = |most: f64, read: f64| most <= 1.1 * read + 1e-9 * read.max(b.runs[0].speed);
        if near(most.0, read.0) && near(most.1, read.1) {
            break;
        }
    }
    got
}

/// `ω × o + v`.
fn cross_plus(w: &[D2; 3], o: &[D2; 3], v: &[D2; 3]) -> [D2; 3] {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        let turn = w[j].mul(o[k]).sub(w[k].mul(o[j]));
        turn.add(v[i])
    })
}

impl Stretch {
    /// No less than the speed at which the point `p` moves through the body's frame in this run.
    pub(crate) fn speed(&self, p: Point3) -> f64 {
        self.speed + self.omega * (p.dist(self.center) + self.radius)
    }

    /// No less than the length of the second derivative along `τ` of `p`'s place `y` in the body's
    /// frame in this run: `y′ = −(ω × r + U)` for `r` its way from the frame's origin and `U` that
    /// origin's velocity, so `y″ = ω × (ω × r + U) − (ω′ × r + U′)`.
    pub(crate) fn second(&self, p: Point3) -> f64 {
        let far = p.dist(self.center) + self.radius;
        self.omega * self.speed(p) + self.rates.0 * far + self.rates.1
    }
}
