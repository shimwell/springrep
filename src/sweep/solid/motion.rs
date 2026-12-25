//! Rigid motions over one parameter `τ ∈ [0, 1]`: where each places a body, and how fast each point
//! of the body moves.

mod riding;
pub(super) mod translating;

use crate::{
    Result,
    error::invalid,
    geom::{Curve, Surface},
    math::{Point3, Transform, Vec3},
    numeric::jet::{Jet, Jet3},
    sweep::Helix,
    tol,
};

pub(crate) use riding::Stretch;

/// How a body moves as `τ` runs from 0 to 1. The body is given where it is drawn, and the motion
/// places it at every `τ`.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub enum Motion {
    /// Carried straight by the vector, from where it is drawn.
    Slide(Vec3),
    /// Turned right-handed about the line through `origin` along `axis`, from angle `from` to
    /// angle `to` (radians).
    Turn {
        origin: Point3,
        axis: Vec3,
        from: f64,
        to: f64,
    },
    /// Carried along `screw` from its turn `from` to its turn `to` (radians).
    Screw { screw: Helix, from: f64, to: f64 },
    /// Carried by a frame riding `path` from `range.0` to `range.1`: its origin on the path, its x
    /// along the path's tangent, its z as near `up` as square to the tangent allows. The body is
    /// drawn in the frame at `range.0`.
    Along {
        path: Curve,
        range: (f64, f64),
        up: Vec3,
    },
    /// Carried along `path` from `range.0` to `range.1` without turning, so every point of the body
    /// traces a copy of the path. The body is given where it is drawn, on the path or off it: at
    /// `τ` it is moved by `c(t) − c(range.0)`, `t = range.0 + τ·(range.1 − range.0)`.
    ///
    /// The path may be any curve whose direction, speed and acceleration along its parameter do not
    /// jump inside the range: one with a corner is refused. A body that turns nowhere is besides
    /// refused where the path comes to rest, as at a cusp, unless it runs along a straight line.
    Translate { path: Curve, range: (f64, f64) },
    /// Two motions over one parameter: the first places the body, and the second carries the
    /// whole of it, so at `τ` the body is where the first puts it, moved by the second.
    Then(Box<Motion>, Box<Motion>),
}

/// The velocity of a rigid motion as a field: a point at `x` moves at `omega × x + v`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Twist {
    pub omega: Vec3,
    pub v: Vec3,
}

impl Twist {
    pub(crate) fn at(&self, x: Point3) -> Vec3 {
        self.omega.cross(x) + self.v
    }
}

/// Bounds on the derivatives of a motion's placement undone, `x ↦ A(τ)·x + a(τ)`, over the whole
/// motion: `|A⁽ᵏ⁾| ≤ lin[k]` as an operator and `|a⁽ᵏ⁾| ≤ shift[k]`, for `k` from 0 to 4.
#[derive(Clone, Copy, Debug)]
pub(crate) struct BackBounds {
    pub lin: [f64; 5],
    pub shift: [f64; 5],
    /// The most the body twist's turning rate `|ω|` and its derivatives `|ω′|` and `|ω″|` reach.
    pub omega: [f64; 3],
    /// The most the body twist's velocity at the frame's origin `|V|`, `|V′|` and `|V″|` reach.
    pub v: [f64; 3],
}

impl BackBounds {
    /// The most the `k`th derivative along `τ` of `M(τ)⁻¹·p` reaches, for `p` no farther than
    /// `reach` from the origin.
    pub(crate) fn of(&self, k: usize, reach: f64) -> f64 {
        self.lin[k] * reach + self.shift[k]
    }
}

/// A rate along a surface's normal no more than this share of the body's speed is none: it is the sine
/// of the angle a point's way makes with the surface, and two ways no more than [`tol::ANGULAR`] apart
/// are one. That is far more than rounding, and moves a point by no more than [`tol::LINEAR`] off the
/// surface over a way as long as [`tol::MODEL_SIZE`].
pub(super) const STILL: f64 = tol::ANGULAR;

/// `16·ε`: what no more than 31 roundings of half [`f64::EPSILON`] each come to, as a share of the sum of
/// the sizes of the terms they are made in (Higham, "Accuracy and Stability of Numerical Algorithms",
/// 2nd ed., 2002, section 3.1).
pub(super) const ROUNDED: f64 = 16.0 * f64::EPSILON;

/// `x`, a sum of products of numbers none of which is below zero, no term of it rounded more than 31
/// times, raised to no less than what it is without the rounding.
pub(super) fn raised(x: f64) -> f64 {
    x * (1.0 + ROUNDED)
}

/// The most steps of Newton's method taken for an instant; from where one is taken it needs few.
const NEWTON: usize = 20;

/// Gauss's rule of five points on `[0, 1]`: exact to the ninth degree.
pub(crate) fn gauss5() -> [(f64, f64); 5] {
    let k = 2.0 * (10.0f64 / 7.0).sqrt();
    let (near, far) = ((5.0 - k).sqrt() / 6.0, (5.0 + k).sqrt() / 6.0);
    let w = 13.0 * 70f64.sqrt();
    let (wn, wf) = ((322.0 + w) / 1800.0, (322.0 - w) / 1800.0);
    [
        (0.5, 64.0 / 225.0),
        (0.5 - near, wn),
        (0.5 + near, wn),
        (0.5 - far, wf),
        (0.5 + far, wf),
    ]
}

/// A rigid move whose entries are jets: `x ↦ r·x + t`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PoseJet {
    pub r: [[Jet; 3]; 3],
    pub t: Jet3,
}

impl PoseJet {
    fn translation(t: Jet3) -> PoseJet {
        let (zero, one) = (Jet::constant(0.0), Jet::constant(1.0));
        PoseJet {
            r: [[one, zero, zero], [zero, one, zero], [zero, zero, one]],
            t,
        }
    }

    /// The right-handed rotation by `angle` about the line through `origin` along the unit
    /// vector `k`, entry for entry as [`Transform::rotation`] writes it.
    fn rotation(origin: Point3, k: Vec3, angle: Jet) -> PoseJet {
        let (s, c) = (angle.sin(), angle.cos());
        let v = Jet::constant(1.0) - c;
        let r = [
            [
                c + v * (k.x * k.x),
                v * (k.x * k.y) - s * k.z,
                v * (k.x * k.z) + s * k.y,
            ],
            [
                v * (k.y * k.x) + s * k.z,
                c + v * (k.y * k.y),
                v * (k.y * k.z) - s * k.x,
            ],
            [
                v * (k.z * k.x) - s * k.y,
                v * (k.z * k.y) + s * k.x,
                c + v * (k.z * k.z),
            ],
        ];
        let o = Jet3::constant(origin);
        let turned = PoseJet {
            r,
            t: Jet3::constant(Vec3::ZERO),
        };
        PoseJet {
            r,
            t: o - turned.vector(o),
        }
    }

    pub(crate) fn vector(&self, v: Jet3) -> Jet3 {
        let r = &self.r;
        Jet3::new(
            r[0][0] * v.x + r[0][1] * v.y + r[0][2] * v.z,
            r[1][0] * v.x + r[1][1] * v.y + r[1][2] * v.z,
            r[2][0] * v.x + r[2][1] * v.y + r[2][2] * v.z,
        )
    }

    /// The vector turned back by the inverse rotation.
    pub(crate) fn back_vector(&self, v: Jet3) -> Jet3 {
        let r = &self.r;
        Jet3::new(
            r[0][0] * v.x + r[1][0] * v.y + r[2][0] * v.z,
            r[0][1] * v.x + r[1][1] * v.y + r[2][1] * v.z,
            r[0][2] * v.x + r[1][2] * v.y + r[2][2] * v.z,
        )
    }

    pub(crate) fn point(&self, p: Jet3) -> Jet3 {
        self.vector(p) + self.t
    }

    /// `self` followed by `next`.
    fn then(&self, next: &PoseJet) -> PoseJet {
        let mut r = [[Jet::constant(0.0); 3]; 3];
        for (i, row) in r.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = next.r[i][0] * self.r[0][j]
                    + next.r[i][1] * self.r[1][j]
                    + next.r[i][2] * self.r[2][j];
            }
        }
        PoseJet {
            r,
            t: next.point(self.t),
        }
    }
}

/// The frame riding a path at `t`: its origin, its axes, and their rates along `t`.
struct Riding {
    origin: Point3,
    axes: [Vec3; 3],
    rates: [Vec3; 3],
    speed: Vec3,
}

fn riding(path: &Curve, up: Vec3, t: f64) -> Option<Riding> {
    let (c, d1, d2) = path.d2(t);
    let len = d1.norm();
    let x = d1.unit()?;
    let dx = (d2 - x * d2.dot(x)) / len;
    let w = up - x * up.dot(x);
    let wn = w.norm();
    let z = w.unit()?;
    let dw = -(dx * up.dot(x) + x * up.dot(dx));
    let dz = (dw - z * dw.dot(z)) / wn;
    let y = z.cross(x);
    let dy = dz.cross(x) + z.cross(dx);
    Some(Riding {
        origin: c,
        axes: [x, y, z],
        rates: [dx, dy, dz],
        speed: d1,
    })
}

fn frame_transform(r: &Riding) -> Transform {
    let [x, y, z] = r.axes;
    Transform {
        r: [[x.x, y.x, z.x], [x.y, y.y, z.y], [x.z, y.z, z.z]],
        t: r.origin,
    }
}

impl Motion {
    /// Refuses a motion that cannot place a body: no direction, no length, or a path whose frame
    /// is undefined somewhere along it.
    pub(crate) fn validate(&self) -> Result<()> {
        match self {
            Motion::Slide(d) => {
                if !(d.is_finite() && d.norm() > tol::LINEAR) {
                    return invalid("a slide moves by a vector longer than the tolerance");
                }
            }
            Motion::Turn { axis, from, to, .. } => {
                if axis.unit().is_none() {
                    return invalid("a turn needs an axis");
                }
                if !(from.is_finite() && to.is_finite() && (to - from).abs() > tol::ANGULAR) {
                    return invalid("a turn turns through an angle");
                }
            }
            Motion::Screw { screw, from, to } => {
                if screw.axis.unit().is_none() {
                    return invalid("a screw needs an axis");
                }
                if !(from.is_finite() && to.is_finite() && (to - from).abs() > tol::ANGULAR) {
                    return invalid("a screw motion turns through an angle");
                }
            }
            Motion::Along { path, range, up } => {
                if range.1.partial_cmp(&range.0) != Some(std::cmp::Ordering::Greater) {
                    return invalid("a frame along a path runs over a range of the path");
                }
                for k in 0..=64 {
                    let t = range.0 + (range.1 - range.0) * k as f64 / 64.0;
                    if riding(path, *up, t).is_none() {
                        return invalid("a frame along a path needs a tangent apart from up");
                    }
                }
            }
            Motion::Translate { path, range } => translating::validate(path, *range)?,
            Motion::Then(a, b) => {
                a.validate()?;
                b.validate()?;
            }
        }
        Ok(())
    }

    /// The motion as seen where `t` carries all of space: what it moves by there is `t`, after the
    /// motion, after `t` undone.
    fn carried(&self, t: &Transform) -> Motion {
        match self {
            Motion::Slide(d) => Motion::Slide(t.vector(*d)),
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => Motion::Turn {
                origin: t.point(*origin),
                axis: t.vector(*axis),
                from: *from,
                to: *to,
            },
            Motion::Screw { screw, from, to } => Motion::Screw {
                screw: Helix {
                    origin: t.point(screw.origin),
                    axis: t.vector(screw.axis),
                    ..*screw
                },
                from: *from,
                to: *to,
            },
            Motion::Along { path, range, up } => Motion::Along {
                path: path.transformed(t),
                range: *range,
                up: t.vector(*up),
            },
            Motion::Translate { path, range } => Motion::Translate {
                path: path.transformed(t),
                range: *range,
            },
            Motion::Then(a, b) => Motion::Then(Box::new(a.carried(t)), Box::new(b.carried(t))),
        }
    }

    /// The stretch of the motion from `a` to `b`, as a motion of its own over the whole of its
    /// parameter, and where the body is to be placed first.
    pub(crate) fn part(&self, a: f64, b: f64) -> (Transform, Motion) {
        let of = |(from, to): (f64, f64)| (from + (to - from) * a, from + (to - from) * b);
        let still = Transform::translation(Vec3::ZERO);
        match self {
            Motion::Slide(d) => (Transform::translation(*d * a), Motion::Slide(*d * (b - a))),
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => {
                let (from, to) = of((*from, *to));
                let (origin, axis) = (*origin, *axis);
                let part = Motion::Turn {
                    origin,
                    axis,
                    from,
                    to,
                };
                (still, part)
            }
            Motion::Screw { screw, from, to } => {
                let (from, to) = of((*from, *to));
                let screw = *screw;
                (still, Motion::Screw { screw, from, to })
            }
            Motion::Along { path, range, up } => {
                let part = Motion::Along {
                    path: path.clone(),
                    range: of(*range),
                    up: *up,
                };
                (self.rate(a).0, part)
            }
            Motion::Translate { path, range } => {
                let part = Motion::Translate {
                    path: path.clone(),
                    range: of(*range),
                };
                (self.rate(a).0, part)
            }
            // The second's own placing is taken through the first's part.
            Motion::Then(x, y) => {
                let ((px, x), (py, y)) = (x.part(a, b), y.part(a, b));
                let both = Motion::Then(Box::new(x.carried(&py)), Box::new(y));
                (px.then(&py), both)
            }
        }
    }

    /// Where the body is at `τ`, and the velocity of the motion there as a field over space.
    pub(crate) fn rate(&self, tau: f64) -> (Transform, Twist) {
        match self {
            Motion::Slide(d) => (
                Transform::translation(*d * tau),
                Twist {
                    omega: Vec3::ZERO,
                    v: *d,
                },
            ),
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => {
                let k = axis.unit_or_zero();
                let omega = k * (to - from);
                (
                    Transform::rotation(*origin, k, from + (to - from) * tau),
                    Twist {
                        omega,
                        v: -omega.cross(*origin),
                    },
                )
            }
            Motion::Screw { screw, from, to } => {
                let k = screw.axis.unit_or_zero();
                let s = Helix { axis: k, ..*screw };
                let omega = k * (screw.sign * (to - from));
                (
                    s.transform(from + (to - from) * tau),
                    Twist {
                        omega,
                        v: -omega.cross(screw.origin) + k * (screw.rise * (to - from)),
                    },
                )
            }
            Motion::Along { path, range, up } => {
                let dt = range.1 - range.0;
                let at = |t: f64| riding(path, *up, t).expect("a validated path has a frame");
                let (r0, r) = (at(range.0), at(range.0 + dt * tau));
                let pose = frame_transform(&r0).inverse().then(&frame_transform(&r));
                let half: Vec3 = (0..3).fold(Vec3::ZERO, |s, i| s + r.axes[i].cross(r.rates[i]));
                let omega = half * (0.5 * dt);
                (
                    pose,
                    Twist {
                        omega,
                        v: r.speed * dt - omega.cross(r.origin),
                    },
                )
            }
            Motion::Translate { path, range } => {
                let (by, v) = translating::place(path, *range, tau);
                let omega = Vec3::ZERO;
                (Transform::translation(by), Twist { omega, v })
            }
            Motion::Then(a, b) => {
                let (pa, ta) = a.rate(tau);
                let (pb, tb) = b.rate(tau);
                let turned = pb.vector(ta.omega);
                (
                    pa.then(&pb),
                    Twist {
                        omega: tb.omega + turned,
                        v: tb.v - turned.cross(pb.t) + pb.vector(ta.v),
                    },
                )
            }
        }
    }

    /// The pose at `tau`, a jet, with its derivatives along it carried through: `None` for a frame
    /// along a path whose derivatives past the second are not known, as a curve two surfaces meet in.
    pub(crate) fn pose_jet(&self, tau: Jet) -> Option<PoseJet> {
        Some(match self {
            Motion::Slide(d) => PoseJet::translation(Jet3::constant(*d).scale(tau)),
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => PoseJet::rotation(*origin, axis.unit_or_zero(), tau * (to - from) + *from),
            Motion::Screw { screw, from, to } => {
                let k = screw.axis.unit_or_zero();
                let turn = tau * (to - from) + *from;
                PoseJet::rotation(screw.origin, k, turn * screw.sign).then(&PoseJet::translation(
                    Jet3::constant(k * screw.rise).scale(turn),
                ))
            }
            Motion::Along { path, range, up } => return riding::pose(path, *range, *up, tau),
            Motion::Translate { path, range } => {
                PoseJet::translation(translating::jets(path, *range, tau).0)
            }
            Motion::Then(a, b) => a.pose_jet(tau)?.then(&b.pose_jet(tau)?),
        })
    }

    /// [`Motion::body_twist`] at `tau`, a jet, as the jets of its rotation and its velocity at the
    /// frame's origin. The body twist of `b` after `a` is `b`'s turned back by `a`'s pose, plus
    /// `a`'s: `M⁻¹·Ṁ` for `M = M_b·M_a`. `None` as for [`Motion::pose_jet`].
    pub(crate) fn body_twist_jet(&self, tau: Jet) -> Option<(Jet3, Jet3)> {
        match self {
            Motion::Slide(_) | Motion::Turn { .. } | Motion::Screw { .. } => {
                let tw = self.body_twist(tau.value());
                Some((Jet3::constant(tw.omega), Jet3::constant(tw.v)))
            }
            Motion::Along { path, range, up } => riding::body_twist(path, *range, *up, tau),
            Motion::Translate { path, range } => {
                let speed = translating::jets(path, *range, tau).1;
                Some((Jet3::constant(Vec3::ZERO), speed))
            }
            Motion::Then(a, b) => {
                let pa = a.pose_jet(tau)?;
                let (oa, va) = a.body_twist_jet(tau)?;
                let (ob, vb) = b.body_twist_jet(tau)?;
                // Ad(M⁻¹)(ω, v) = (Rᵀω, Rᵀ(v − t × ω)).
                let omega = pa.back_vector(ob);
                let v = pa.back_vector(vb - pa.t.cross(ob));
                Some((omega + oa, v + va))
            }
        }
    }

    /// The velocity of each point of the body as drawn, in the body's own frame, where it is the
    /// same at every `τ`: a slide, a turn or a screw.
    pub(crate) fn steady(&self) -> Option<Twist> {
        match self {
            Motion::Slide(_) | Motion::Turn { .. } | Motion::Screw { .. } => {
                Some(self.body_twist(0.0))
            }
            // One along a line is written as a slide first ([`Motion::plain`]).
            Motion::Along { .. } | Motion::Translate { .. } | Motion::Then(..) => None,
        }
    }

    /// The motion with each path translated at one speed along a line written as the slide it is, and one
    /// that is all of it, translated along a line at any speed, too: the places it takes the body to are
    /// the slide's, and only when differs.
    pub(crate) fn plain(&self) -> Motion {
        fn even(m: &Motion) -> Motion {
            match m {
                Motion::Translate { path, range } => match translating::even(path, *range) {
                    Some(way) => Motion::Slide(way),
                    None => m.clone(),
                },
                Motion::Then(a, b) => Motion::Then(Box::new(even(a)), Box::new(even(b))),
                // The others have no path to be straight.
                _ => m.clone(),
            }
        }
        match self {
            Motion::Translate { path, range } => match translating::straight(path, *range) {
                Some(way) => Motion::Slide(way),
                None => self.clone(),
            },
            _ => even(self),
        }
    }

    /// Whether a motion of translated paths and slides, which turns nowhere, comes to rest at an instant:
    /// its velocity there is no more than [`STILL`] of its most, and every face stands still at once.
    ///
    /// A stretch of half width `h` about `m` is let go where the velocity at `m` is more than the
    /// acceleration changes it by over it, and is halved otherwise.
    pub(crate) fn rests(&self) -> bool {
        /// The most of the velocity and the acceleration, and whether a path takes part.
        fn shifts(m: &Motion) -> Option<(f64, f64, bool)> {
            match m {
                Motion::Slide(d) => Some((d.norm(), 0.0, false)),
                Motion::Translate { path, range } => {
                    let g = translating::sizes(path, *range, (0.0, 1.0));
                    Some((g[1], g[2], true))
                }
                Motion::Then(a, b) => {
                    let (a, b) = (shifts(a)?, shifts(b)?);
                    Some((a.0 + b.0, a.1 + b.1, a.2 || b.2))
                }
                Motion::Turn { .. } | Motion::Screw { .. } | Motion::Along { .. } => None,
            }
        }
        let Some((most, gain, true)) = shifts(self) else {
            return false;
        };
        let mut left = vec![(0.0, 1.0)];
        while let Some((x, y)) = left.pop() {
            let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
            let speed = self.rate(m).1.v.norm();
            if speed <= STILL * most {
                return true;
            }
            if speed <= gain * h {
                left.extend([(x, m), (m, y)]);
            }
        }
        false
    }

    /// The one slide that slides alone at once make, each a share `τ` of its way: a share `τ` of their
    /// ways' sum. `None` for any other motion, and where the ways come to nothing.
    pub(crate) fn slides(&self) -> Option<Motion> {
        fn way(m: &Motion) -> Option<Vec3> {
            match m {
                Motion::Slide(d) => Some(*d),
                Motion::Then(a, b) => Some(way(a)? + way(b)?),
                _ => None,
            }
        }
        way(self)
            .filter(|d| matches!(self, Motion::Then(..)) && d.norm() > tol::LINEAR)
            .map(Motion::Slide)
    }

    /// The direction of a line the motion turns about, read from the motion as it is written:
    /// the axis of its first turn or screw, or the `up` of its first frame along a path that is
    /// no line. `None` for a motion that turns nowhere, of slides
    /// and translated paths alone.
    pub(crate) fn turns_about(&self) -> Option<Vec3> {
        match self {
            Motion::Slide(_) | Motion::Translate { .. } => None,
            Motion::Turn { axis, .. } => axis.unit(),
            Motion::Screw { screw, .. } => screw.axis.unit(),
            Motion::Along { path, up, .. } => match path {
                Curve::Line(_) => None,
                _ => up.unit(),
            },
            Motion::Then(a, b) => a.turns_about().or_else(|| b.turns_about()),
        }
    }

    /// How fast the motion turns the body about the unit vector `k`, in radians over the whole
    /// motion, where that is the same at every instant and read from the motion as it is
    /// written: the sum of its turns' and screws' angles, each signed by its axis against `k`. For
    /// a motion that [keeps the planes](Motion::keeps_planes_across) across `k` this is its whole
    /// rate of turn. `None` where a frame along a path takes part, whose turn follows the path's
    /// bend.
    pub(crate) fn steady_turn_about(&self, k: Vec3) -> Option<f64> {
        match self {
            Motion::Slide(_) | Motion::Translate { .. } => Some(0.0),
            Motion::Turn { axis, from, to, .. } => Some((to - from) * axis.dot(k).signum()),
            Motion::Screw { screw, from, to } => {
                Some(screw.sign * (to - from) * screw.axis.dot(k).signum())
            }
            Motion::Along { .. } => None,
            Motion::Then(a, b) => Some(a.steady_turn_about(k)? + b.steady_turn_about(k)?),
        }
    }

    /// Whether every pose of the motion keeps each plane square to the unit vector `k` in
    /// itself, to the tolerances: decided from the motion as it is written, at no instant.
    ///
    /// A slide does where it runs across `k`, and a turn where its axis runs along `k`. A screw
    /// does where its axis runs along `k` and it rises by less than the tolerance over its turn.
    /// A frame along a path does where `up` runs along `k` and the path lies in a plane square to
    /// `k`: the frame's z is then `up` all along, and its origin stays in the plane. A path translated
    /// without turning does where it lies in such a plane. A spline
    /// lies in the plane its control points lie in (their weights positive), by the convex hull
    /// property. One motion after another does where both do, for the first keeps `k` where it
    /// is. It is `false` for any other motion, though some of those keep the planes too.
    pub(crate) fn keeps_planes_across(&self, k: Vec3) -> bool {
        let along = |a: Vec3| a.unit().is_some_and(|a| a.cross(k).norm() <= tol::ANGULAR);
        // Whether a path lies in a plane square to `k`.
        let level = |path: &Curve, range: (f64, f64)| {
            let level = |heights: Vec<f64>| {
                heights
                    .iter()
                    .all(|h| (h - heights[0]).abs() <= tol::LINEAR)
            };
            match path {
                Curve::Line(l) => (l.dir.dot(k) * (range.1 - range.0)).abs() <= tol::LINEAR,
                Curve::Circle(c) => along(c.frame.z),
                Curve::Ellipse(e) => along(e.frame.z),
                Curve::BSpline(s) => level(s.control_points().iter().map(|p| p.dot(k)).collect()),
                Curve::Nurbs(n) => {
                    n.weights().is_none_or(|w| w.iter().all(|&w| w > 0.0))
                        && level(
                            n.control_points()
                                .iter()
                                .map(|p| (*p - Point3::ZERO).dot(k))
                                .collect(),
                        )
                }
                Curve::Intersection(_) => false,
            }
        };
        match self {
            Motion::Slide(d) => d.dot(k).abs() <= tol::LINEAR,
            Motion::Turn { axis, .. } => along(*axis),
            Motion::Screw { screw, from, to } => {
                along(screw.axis) && (screw.rise * (to - from)).abs() <= tol::LINEAR
            }
            Motion::Along { path, range, up } => along(*up) && level(path, *range),
            Motion::Translate { path, range } => level(path, *range),
            Motion::Then(a, b) => a.keeps_planes_across(k) && b.keeps_planes_across(k),
        }
    }

    /// Whether every pose of the motion keeps the surface `s` in itself, read from the surface's
    /// frame and the motion as it is written, at no instant.
    ///
    /// The rigid moves that keep a surface are, of a plane, those along it and about its normals
    /// ([`Motion::keeps_planes_across`]); of a cylinder those along its axis and about it, so any
    /// screw on that axis; of a cone or a torus the turns about its axis; of a sphere those about
    /// its center; and of an extrusion the slides along its rulings. One motion after another keeps
    /// `s` where the first does and the second does, which finds it where the first has put it at
    /// the start. It is `false` for any other motion, though two that each leave `s` may
    /// together keep it.
    pub(crate) fn keeps(&self, s: &Surface) -> bool {
        if let Surface::Plane(p) = s {
            return self.keeps_planes_across(p.frame.z);
        }
        if let Motion::Then(a, b) = self {
            return a.keeps(s) && b.keeps(&s.transformed(&a.rate(0.0).0));
        }
        // A slide's vector, or a line turned about and the rise along it.
        let (line, rise) = match self {
            Motion::Slide(d) => (None, *d),
            Motion::Turn { origin, axis, .. } => (Some((*origin, *axis)), Vec3::ZERO),
            Motion::Screw { screw, from, to } => (
                Some((screw.origin, screw.axis)),
                screw.axis.unit_or_zero() * (screw.rise * (to - from)),
            ),
            // One translated along a line at one speed is a slide by now ([`Motion::plain`]).
            Motion::Along { .. } | Motion::Translate { .. } | Motion::Then(..) => return false,
        };
        let off = |o: Point3, d: Vec3| {
            (d - o)
                .cross(line.map_or(Vec3::ZERO, |l| l.1.unit_or_zero()))
                .norm()
        };
        // About the line through `o` along `z`.
        let about = |o: Point3, z: Vec3| {
            line.is_none_or(|(p, a)| {
                a.unit().is_some_and(|a| a.cross(z).norm() <= tol::ANGULAR)
                    && off(p, o) <= tol::LINEAR
            })
        };
        let still = rise.norm() <= tol::LINEAR;
        let along = |z: Vec3| rise.cross(z).norm() <= tol::LINEAR;
        match s {
            Surface::Cylinder(c) => about(c.frame.origin, c.frame.z) && along(c.frame.z),
            Surface::Cone(c) => about(c.frame.origin, c.frame.z) && still,
            Surface::Torus(t) => about(t.frame.origin, t.frame.z) && still,
            Surface::Sphere(s) => {
                line.is_none_or(|(p, _)| off(p, s.frame.origin) <= tol::LINEAR) && still
            }
            Surface::Extrusion(e) => line.is_none() && e.dir.unit().is_some_and(along),
            _ => false,
        }
    }

    /// What the body twist's jets `tw` do to the surface `s` of the body beyond keeping it in
    /// itself, a vector each of whose parts is linear in the twist and which is zero just where
    /// they keep it: lengths, those of turns by the way they move a point `reach` off. `None` for a
    /// surface read by no line, axis or center.
    ///
    /// With `W = ω × o + V` the velocity at the surface's own origin and `z` its axis, a point of a
    /// plane at `o + d` moves off it by `z·W + (z × d)·ω`-like terms, zero for all `d` where `z·W`
    /// and `ω × z` are; a cylinder's normals are square to `z`, so there the parts of `W` and `ω`
    /// across `z` are zero; a cone's and a torus's lean along `z` too, so all of `W` is; and a
    /// sphere's is `n·W`.
    fn off(s: &Surface, (omega, vel): (Jet3, Jet3), reach: f64) -> Option<Vec<Jet3>> {
        let k = Jet3::constant;
        let at = |o: Point3| omega.cross(k(o)) + vel;
        let across = |v: Jet3, z: Vec3| v - k(z).scale(v.dot(k(z)));
        let lean = |z: Vec3| across(omega, z).times(reach);
        Some(match s {
            Surface::Plane(p) => {
                let (o, z) = (p.frame.origin, p.frame.z);
                vec![k(z).scale(at(o).dot(k(z))), lean(z)]
            }
            Surface::Cylinder(c) => {
                let (o, z) = (c.frame.origin, c.frame.z);
                vec![across(at(o), z), lean(z)]
            }
            Surface::Cone(c) => vec![at(c.frame.origin), lean(c.frame.z)],
            Surface::Torus(t) => vec![at(t.frame.origin), lean(t.frame.z)],
            Surface::Sphere(s) => vec![at(s.frame.origin)],
            _ => return None,
        })
    }

    /// The instants the motion keeps the body's surface `s` in itself for that instant alone, one
    /// that it does not keep throughout. `reach`, the body's size, weighs turns against slides.
    ///
    /// All the motions with jets are analytic in `τ`, so one that keeps `s` over a stretch keeps it
    /// throughout, and otherwise at instants apart. They are the zeros of `C(τ)` ([`Motion::off`]),
    /// every one of them found: a stretch of half width `h` about `m` is let go where `|C(m)|` is
    /// more than `C` changes by over it, and holds one zero at the most where `|C′(m)|` is more than
    /// `C′` does; that one is then solved for by Newton's method along `C′`. `None` where the surface
    /// or the motion is not one this is read for, or where two zeros are not told apart.
    pub(crate) fn stands(&self, s: &Surface, reach: f64) -> Option<Vec<f64>> {
        let b = self.back_bounds()?;
        let o = match s {
            Surface::Plane(p) => p.frame.origin,
            Surface::Cylinder(c) => c.frame.origin,
            Surface::Cone(c) => c.frame.origin,
            Surface::Torus(t) => t.frame.origin,
            Surface::Sphere(s) => s.frame.origin,
            _ => return None,
        };
        // The most of `|C|`, `|C′|` and `|C″|`: no part of a vector is longer than it is.
        let far = (o - Point3::ZERO).norm() + reach;
        let most: Vec<f64> = (0..3).map(|k| b.omega[k] * far + b.v[k]).collect();
        let read = |tau: f64| -> Option<(f64, f64, f64)> {
            let c = Motion::off(s, self.body_twist_jet(Jet::var(0, tau))?, reach)?;
            let sum = |f: &dyn Fn(&Jet3) -> f64| c.iter().map(f).sum::<f64>();
            let size = sum(&|x| x.value().dot(x.value())).sqrt();
            let slope = sum(&|x| x.d1(0).dot(x.d1(0))).sqrt();
            Some((size, slope, sum(&|x| x.value().dot(x.d1(0)))))
        };
        let zero = STILL * most[0];
        let mut out: Vec<f64> = Vec::new();
        let mut left = vec![(0.0, 1.0)];
        while let Some((x, y)) = left.pop() {
            let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
            let (size, slope, _) = read(m)?;
            if size > most[1] * h {
                continue;
            }
            if slope > most[2] * h {
                let mut t = m;
                for _ in 0..NEWTON {
                    let (_, slope, dot) = read(t)?;
                    let next = (t - dot / (slope * slope)).clamp(x, y);
                    if next == t {
                        break;
                    }
                    t = next;
                }
                if read(t)?.0 <= zero {
                    if out.iter().all(|&o| (o - t).abs() * most[1] > 2.0 * zero) {
                        out.push(t);
                    }
                    continue;
                }
            }
            // No nearer to a zero than rounding tells.
            if most[1] * h <= zero {
                return None;
            }
            left.extend([(x, m), (m, y)]);
        }
        // The velocity since such an instant ([`Motion::body_twist_since`]) is read by how fast
        // turns run and paths bend, which is not told of a frame along a path, nor of every path.
        if !out.is_empty() && (self.rides() || !self.turns().is_finite()) {
            return None;
        }
        out.sort_by(f64::total_cmp);
        Some(out)
    }

    /// The body twist at `tau` less that at `from`, over the time between them, as jets: at an
    /// instant `from` that a face is kept in its own surface the twist's rate along the face's
    /// normals is nothing, and so at any other it is `tau − from` times this one's, which goes on
    /// through `from` smoothly.
    ///
    /// It is `∫₀¹ tw′(from + a·x) dx` for `a = tau − from`, which divides by nothing. The twist's
    /// parts turn with the angles of the motion's turns, no faster in all than their sum `Ω`, so
    /// Gauss's rule of five points reads the integral with a share `(5!)⁴/(11·(10!)³)·(Ωa)¹⁰`,
    /// `3.9·10⁻¹³·(Ωa)¹⁰`, in error, and dividing with one of `ε/(Ωa)`: the two are equal, a few
    /// roundings, about where `Ωa` is a half, and each is used on its side of that. The jets hold to
    /// the second order.
    pub(crate) fn body_twist_since(&self, tau: Jet, from: f64) -> Option<(Jet3, Jet3)> {
        let a = tau - Jet::constant(from);
        if a.value().abs() * self.turns() > 0.5 {
            let (now, then) = (self.body_twist_jet(tau)?, self.body_twist(from));
            let over = a.recip();
            let k = Jet3::constant;
            return Some((
                (now.0 - k(then.omega)).scale(over),
                (now.1 - k(then.v)).scale(over),
            ));
        }
        let mut out = (Jet3::constant(Vec3::ZERO), Jet3::constant(Vec3::ZERO));
        for (x, w) in gauss5() {
            // `tw′` there by its own series, in what the instant is off by as a jet.
            let by = a.scale(x);
            let off = by - Jet::constant(by.value());
            let (omega, v) = self.body_twist_jet(Jet::var(2, from + by.value()))?;
            let put = |c: Jet3| {
                let k = |n: u8| Vec3::new(c.x.d([0, 0, n]), c.y.d([0, 0, n]), c.z.d([0, 0, n]));
                let k = |n: u8| Jet3::constant(k(n));
                k(1) + k(2).scale(off) + k(3).scale(off * off * 0.5)
            };
            out.0 = out.0 + put(omega).times(w);
            out.1 = out.1 + put(v).times(w);
        }
        Some(out)
    }

    /// The angle all the motion's turns run through, one after another, and for each path translated
    /// the least rate `w` that bounds its derivatives as a turn's are bounded by its angle
    /// ([`translating::quickness`]): each derivative along `τ` of the motion's parts is no more than this
    /// sum times the bound of the one before. Infinite where a path has no such rate that is known.
    pub(super) fn turns(&self) -> f64 {
        match self {
            Motion::Slide(_) | Motion::Along { .. } => 0.0,
            Motion::Turn { from, to, .. } | Motion::Screw { from, to, .. } => (to - from).abs(),
            Motion::Translate { path, range } => translating::quickness(path, *range),
            Motion::Then(a, b) => a.turns() + b.turns(),
        }
    }

    /// Bounds over the whole motion, `τ ∈ [0, 1]`, on the derivatives up to the fourth of the
    /// placement undone, `x ↦ M(τ)⁻¹·x = A(τ)·x + a(τ)`: `None` for a frame along a path that is
    /// no spline of one span over the motion ([`riding::bounds`]), and for a path translated that has a
    /// knot inside its range, where its higher derivatives jump and what is solved on them does not
    /// go on through.
    ///
    /// A turn by `θ(τ) = θ₀ + Δ·τ` undone is `x ↦ o + Q(−θ)(x − o)`, `Q(φ) = I + sin φ K + (1 − cos
    /// φ) K²` for `K` the cross product with the axis. Each derivative of `Q(φ)x` along `φ` is
    /// `±sin φ·Kx ± cos φ·K²x` or `±cos φ·Kx ± sin φ·K²x`, whose two parts stand square to each
    /// other and are each as long as `x`'s part across the axis: so `|A⁽ᵏ⁾| ≤ |Δ|ᵏ`. A slide undone
    /// is `x − D·τ`, a path translated `x − (c(t) − c(t₀))`, a screw's a turn less its rise along the axis,
    /// which the turn keeps. Two
    /// motions one after the other are undone in turn, `A = A₁A₂`, `a = A₁a₂ + a₁`, and Leibniz's
    /// rule bounds the derivatives of the products by those of the factors.
    pub(crate) fn back_bounds(&self) -> Option<BackBounds> {
        // A turn's, a slide's and a screw's body twists are steady: `ω = Δ·k`, `V = −ω × o`, plus
        // the rise along the axis for a screw.
        let turn = |delta: f64, o: f64| {
            let mut lin = [1.0; 5];
            let mut shift = [2.0 * o; 5];
            for k in 1..5 {
                lin[k] = delta.abs().powi(k as i32);
                shift[k] = lin[k] * o;
            }
            BackBounds {
                lin,
                shift,
                omega: [delta.abs(), 0.0, 0.0],
                v: [delta.abs() * o, 0.0, 0.0],
            }
        };
        Some(match self {
            Motion::Slide(d) => BackBounds {
                lin: [1.0, 0.0, 0.0, 0.0, 0.0],
                shift: [d.norm(), d.norm(), 0.0, 0.0, 0.0],
                omega: [0.0; 3],
                v: [d.norm(), 0.0, 0.0],
            },
            Motion::Turn {
                origin, from, to, ..
            } => turn(to - from, (*origin - Point3::ZERO).norm()),
            Motion::Screw { screw, from, to } => {
                let delta = to - from;
                let mut b = turn(delta, (screw.origin - Point3::ZERO).norm());
                let rise = screw.rise.abs() * screw.axis.unit_or_zero().norm();
                b.shift[0] += rise * from.abs().max(to.abs());
                b.shift[1] += rise * delta.abs();
                b.v[0] += rise * delta.abs();
                b
            }
            Motion::Along { path, range, up } => {
                return Some(riding::bounds(self, path, *range, *up)?.whole);
            }
            Motion::Translate { path, range } => {
                if !path.breakpoints(range.0, range.1).is_empty() {
                    return None;
                }
                let g = translating::sizes(path, *range, (0.0, 1.0));
                BackBounds {
                    lin: [1.0, 0.0, 0.0, 0.0, 0.0],
                    shift: [g[0], g[1], g[2], g[3], g[4]],
                    omega: [0.0; 3],
                    v: [g[1], g[2], g[3]],
                }
            }
            Motion::Then(first, second) => {
                // Undone: `second`'s placement first, then `first`'s.
                let (outer, inner) = (first.back_bounds()?, second.back_bounds()?);
                let choose = |k: usize, j: usize| -> f64 {
                    (0..j).fold(1.0, |c, i| c * (k - i) as f64 / (i + 1) as f64)
                };
                let mut lin = [0.0; 5];
                let mut shift = [0.0; 5];
                for k in 0..5 {
                    for j in 0..=k {
                        let c = choose(k, j);
                        lin[k] += c * outer.lin[k - j] * inner.lin[j];
                        shift[k] += c * outer.lin[k - j] * inner.shift[j];
                    }
                    shift[k] += outer.shift[k];
                }
                // The body twist is `ω = R₁ᵀω₂ + ω₁`, `V = R₁ᵀ(V₂ − t₁ × ω₂) + V₁` for `first`'s
                // pose `(R₁, t₁)`, whose undoing is `outer`: `|R₁ᵀ⁽ᵏ⁾| ≤ linₖ`, and
                // `t₁ = −R₁·a₁` gives `|t₁| ≤ shift₀`, `|t₁′| ≤ lin₁·shift₀ + shift₁` and
                // `|t₁″| ≤ lin₂·shift₀ + 2·lin₁·shift₁ + shift₂`.
                let (l, sh) = (outer.lin, outer.shift);
                let t0 = sh[0];
                let t1 = l[1] * sh[0] + sh[1];
                let t2 = l[2] * sh[0] + 2.0 * l[1] * sh[1] + sh[2];
                let (w2, v2) = (inner.omega, inner.v);
                let omega = [
                    w2[0] + outer.omega[0],
                    l[1] * w2[0] + w2[1] + outer.omega[1],
                    l[2] * w2[0] + 2.0 * l[1] * w2[1] + w2[2] + outer.omega[2],
                ];
                let c0 = v2[0] + t0 * w2[0];
                let c1 = v2[1] + t1 * w2[0] + t0 * w2[1];
                let c2 = v2[2] + t2 * w2[0] + 2.0 * t1 * w2[1] + t0 * w2[2];
                let v = [
                    c0 + outer.v[0],
                    l[1] * c0 + c1 + outer.v[1],
                    l[2] * c0 + 2.0 * l[1] * c1 + c2 + outer.v[2],
                ];
                // Each bound sums at most sixteen rounded products.
                BackBounds {
                    lin: lin.map(raised),
                    shift: shift.map(raised),
                    omega: omega.map(raised),
                    v: v.map(raised),
                }
            }
        })
    }

    /// Bounds on the derivatives of `M(τ)⁻¹·p` along `τ`, the first to the third, at the instants no
    /// farther than `h` from `m`: `None` for a frame along a path.
    ///
    /// The motions are undone in turn, the last first. One that turns by `Δ·τ` about a line undoes a
    /// path `z(τ)` that stays within `r` of the line to one of derivatives `Σ C(k,j)·|Δ|^(k−j)·|z⁽ʲ⁾|`
    /// at the most, `r` standing for `|z|`: a turn about the line leaves the way along it as it is
    /// (see [`Motion::back_bounds`]). And `z` is no farther from the line than it is at `m` and what
    /// it moves by in `h`. The first derivative is besides no more than it is at `m` and what the
    /// second changes it by.
    pub(crate) fn back_path(&self, p: Point3, m: f64, h: f64) -> Option<[f64; 3]> {
        let (y, [d1, d2, d3]) = self.undone(m, h, p, [0.0; 3])?;
        let at = self.body_twist(m).at(y).norm();
        Some([d1.min(at + d2 * h), d2, d3].map(raised))
    }

    /// Where the path through `z` at `m`, its derivatives no more than `d` within `h` of it, is at `m`
    /// with this motion undone, and the bounds on its derivatives then.
    fn undone(&self, m: f64, h: f64, z: Point3, d: [f64; 3]) -> Option<(Point3, [f64; 3])> {
        let turned = |o: Point3, axis: Vec3, delta: f64, rise: f64| {
            let w = delta.abs();
            let r = (z - o).cross(axis.unit_or_zero()).norm() + d[0] * h;
            [
                (w * r).hypot(rise * w) + d[0],
                w * (w * r + 2.0 * d[0]) + d[1],
                w * (w * (w * r + 3.0 * d[0]) + 3.0 * d[1]) + d[2],
            ]
        };
        let d = match self {
            Motion::Slide(way) => [d[0] + way.norm(), d[1], d[2]],
            Motion::Turn {
                origin,
                axis,
                from,
                to,
            } => turned(*origin, *axis, to - from, 0.0),
            Motion::Screw { screw, from, to } => {
                turned(screw.origin, screw.axis, to - from, screw.rise)
            }
            Motion::Along { .. } => return None,
            // Undone it is `z` less the path's way.
            Motion::Translate { path, range } => {
                let g = translating::sizes(path, *range, (m - h, m + h));
                [d[0] + g[1], d[1] + g[2], d[2] + g[3]]
            }
            Motion::Then(a, b) => {
                let (z, d) = b.undone(m, h, z, d)?;
                return a.undone(m, h, z, d);
            }
        };
        Some((self.rate(m).0.inverse().point(z), d))
    }

    /// The motion's instants in runs, each with how fast it moves the points of space through the
    /// body's frame, for a frame along a path that [`Motion::back_bounds`] bounds.
    pub(crate) fn stretches(&self) -> Option<Vec<Stretch>> {
        match self {
            Motion::Along { path, range, up } => {
                Some(riding::bounds(self, path, *range, *up)?.runs)
            }
            _ => None,
        }
    }

    /// Whether a frame along a path takes part, or a path translated over a knot, where its derivatives
    /// past the second may jump.
    pub(crate) fn rides(&self) -> bool {
        match self {
            Motion::Along { .. } => true,
            Motion::Translate { path, range } => !path.breakpoints(range.0, range.1).is_empty(),
            Motion::Then(a, b) => a.rides() || b.rides(),
            Motion::Slide(_) | Motion::Turn { .. } | Motion::Screw { .. } => false,
        }
    }

    /// The velocity at `τ` of each point of the body as drawn, in the body's own frame: the
    /// world velocity of its image, turned back by the pose.
    pub(crate) fn body_twist(&self, tau: f64) -> Twist {
        let (pose, w) = self.rate(tau);
        let back = pose.inverse();
        Twist {
            omega: back.vector(w.omega),
            v: back.vector(w.omega.cross(pose.t) + w.v),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn turn(origin: Point3, axis: Vec3, to: f64) -> Motion {
        Motion::Turn {
            origin,
            axis,
            from: 0.0,
            to,
        }
    }

    fn round_a_circle(normal: Vec3, up: Vec3) -> Motion {
        let frame = crate::math::Frame::new(Point3::new(1.0, 2.0, 0.5), normal, Vec3::X).unwrap();
        Motion::Along {
            path: Curve::Circle(crate::geom::Circle { frame, radius: 3.0 }),
            range: (0.2, 1.7),
            up,
        }
    }

    // A motion told to keep the planes square to z does: at instants along it, its pose leaves z
    // where it is and each point at its height. The kinds are a slide across z, a turn about an
    // upright line, a screw that does not rise, a frame round a level circle with `up` upright,
    // and one after another.
    #[test]
    fn a_motion_told_to_keep_its_planes_keeps_them() {
        let flat_screw = Motion::Screw {
            screw: Helix {
                origin: Point3::new(0.5, -1.0, 2.0),
                axis: Vec3::Z,
                rise: 0.0,
                sign: -1.0,
            },
            from: 0.3,
            to: 2.0,
        };
        let motions = [
            Motion::Slide(Vec3::new(2.0, -1.0, 0.0)),
            turn(Point3::new(3.0, 1.0, 7.0), -Vec3::Z, 2.5),
            flat_screw.clone(),
            round_a_circle(Vec3::Z, -Vec3::Z),
            Motion::Then(
                Box::new(turn(Point3::ZERO, Vec3::Z, 4.0)),
                Box::new(Motion::Then(
                    Box::new(round_a_circle(Vec3::Z, Vec3::Z)),
                    Box::new(flat_screw),
                )),
            ),
        ];
        let p = Point3::new(0.7, -0.4, 1.3);
        for m in &motions {
            assert!(m.keeps_planes_across(Vec3::Z), "{m:?}");
            let h0 = m.rate(0.0).0.point(p).z;
            for k in 0..=10 {
                let pose = m.rate(k as f64 / 10.0).0;
                assert!((pose.vector(Vec3::Z) - Vec3::Z).norm() < 1e-12, "{m:?}");
                assert!((pose.point(p).z - h0).abs() < 1e-12, "{m:?}");
            }
        }
    }

    // A motion that takes a plane square to z out of itself is told so, whichever part of it
    // does: a slide with a rise, a turn about a leaning line, a screw that rises, a frame round a
    // leaning circle or with a leaning `up`, and any of those after a motion that keeps them.
    #[test]
    fn a_motion_that_leaves_its_planes_is_told() {
        let lean = Vec3::new(0.0, 1e-3, 1.0).unit().unwrap();
        let rising = Motion::Screw {
            screw: Helix {
                origin: Point3::ZERO,
                axis: Vec3::Z,
                rise: 1e-3,
                sign: 1.0,
            },
            from: 0.0,
            to: 1.0,
        };
        let out = [
            Motion::Slide(Vec3::new(2.0, 0.0, 1e-3)),
            turn(Point3::ZERO, lean, 1.0),
            rising,
            round_a_circle(lean, Vec3::Z),
            round_a_circle(Vec3::Z, lean),
        ];
        for m in &out {
            assert!(!m.keeps_planes_across(Vec3::Z), "{m:?}");
            let after = Motion::Then(
                Box::new(turn(Point3::ZERO, Vec3::Z, 1.0)),
                Box::new(m.clone()),
            );
            assert!(!after.keeps_planes_across(Vec3::Z));
            let before = Motion::Then(
                Box::new(m.clone()),
                Box::new(turn(Point3::ZERO, Vec3::Z, 1.0)),
            );
            assert!(!before.keeps_planes_across(Vec3::Z));
        }
        // The line a motion turns about, as it is written; slides alone turn about none.
        assert!(Motion::Slide(Vec3::X).turns_about().is_none());
        let about = turn(Point3::ZERO, lean * 3.0, 1.0).turns_about().unwrap();
        assert!((about - lean).norm() < 1e-15);
        let then = Motion::Then(Box::new(Motion::Slide(Vec3::X)), Box::new(out[1].clone()));
        assert_eq!(then.turns_about(), Some(lean));
        // Two turns that cancel carry the body round without turning it; a frame along a path
        // turns it as the path bends, at no one rate.
        let carried = Motion::Then(
            Box::new(turn(Point3::ZERO, Vec3::Z, 0.7)),
            Box::new(turn(Point3::new(0.0, 5.0, 0.0), -Vec3::Z, 0.7)),
        );
        assert_eq!(carried.steady_turn_about(Vec3::Z), Some(0.0));
        assert!(carried.body_twist(0.3).omega.norm() < 1e-15);
        let twice = Motion::Then(
            Box::new(turn(Point3::ZERO, Vec3::Z, 0.7)),
            Box::new(carried),
        );
        assert_eq!(twice.steady_turn_about(Vec3::Z), Some(0.7));
        assert!((twice.body_twist(0.3).omega - Vec3::Z * 0.7).norm() < 1e-15);
        assert_eq!(
            round_a_circle(Vec3::Z, Vec3::Z).steady_turn_about(Vec3::Z),
            None
        );
    }

    // Each kind of surface under the motions its shape says keep it, and under one that does not:
    // where the motion is said to keep it, a point of it stays on it to rounding.
    #[test]
    fn a_motion_keeps_the_surfaces_its_moves_do() {
        use crate::geom::{Cone, Cylinder, Sphere, Torus};
        use crate::math::Frame;
        let (o, z) = (Point3::new(1.0, 2.0, 3.0), Vec3::new(0.6, 0.0, 0.8));
        let frame = Frame::from_axis(o, z).unwrap();
        let screw = |origin: Point3, axis: Vec3, rise: f64| Motion::Screw {
            screw: Helix {
                origin,
                axis,
                rise,
                sign: 1.0,
            },
            from: 0.2,
            to: 1.4,
        };
        let cylinder = Surface::Cylinder(Cylinder { frame, radius: 2.0 });
        let cone = Surface::Cone(Cone {
            frame,
            radius: 2.0,
            half_angle: 0.3,
        });
        let sphere = Surface::Sphere(Sphere { frame, radius: 2.0 });
        let torus = Surface::Torus(Torus {
            frame,
            major: 3.0,
            minor: 1.0,
        });
        let along = Motion::Slide(z * 2.0);
        let about = turn(o + z * 5.0, -z, 1.3);
        let rising = screw(o - z, z, 0.7);
        let round = turn(o, Vec3::Y, 0.9);
        let off = turn(o + Vec3::Y * 1e-3, z, 1.0);
        let then = Motion::Then(Box::new(rising.clone()), Box::new(about.clone()));
        let motions = [along, about, rising, round, off, then];
        for (s, keeps) in [
            (&cylinder, [true, true, true, false, false, true]),
            (&cone, [false, true, false, false, false, false]),
            (&sphere, [false, true, false, true, false, false]),
            (&torus, [false, true, false, false, false, false]),
        ] {
            for (m, want) in motions.iter().zip(keeps) {
                assert_eq!(m.keeps(s), want, "{m:?} {s:?}");
                let p = s.eval(0.7, 0.4);
                let start = s.transformed(&m.rate(0.0).0);
                let off = (1..=8).map(|k| {
                    let at = m.rate(k as f64 / 8.0).0.point(p);
                    let uv = start.project(at);
                    start.eval(uv.x, uv.y).dist(at)
                });
                let off = off.fold(0.0, f64::max);
                assert_eq!(off < 1e-12, want, "{off:e} {m:?} {s:?}");
            }
        }
        // After a move that takes the surface elsewhere, a motion keeps it where it finds it.
        let there = Motion::Then(Box::new(turn(o, z, 0.4)), Box::new(Motion::Slide(Vec3::Y)));
        assert!(!there.keeps(&cylinder));
    }

    // Two turns about lines through one point turn the body at each instant about one line through
    // it, which crosses planes set square to it: there, and only then, the motion keeps those.
    #[test]
    fn a_motion_stands_still_for_a_plane_at_the_instant_its_axis_crosses_it_square() {
        use crate::geom::Plane;
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: Point3::ZERO,
                axis: Vec3::X,
                from: -1.0,
                to: 1.2,
            }),
            Box::new(turn(Point3::ZERO, Vec3::Z, 0.8)),
        );
        for at in [0.1, 0.37, 0.9] {
            let axis = motion.body_twist(at).omega.unit().unwrap();
            let frame = |o: Point3, z: Vec3| crate::math::Frame::from_axis(o, z).unwrap();
            let plane = Surface::Plane(Plane {
                frame: frame(Point3::ZERO + axis * 3.0, axis),
            });
            let found = motion.stands(&plane, 2.0).unwrap();
            assert!(
                matches!(found[..], [t] if (t - at).abs() < 1e-12),
                "{found:?} against {at}"
            );
            // The twist since then, by the integral and by dividing, is what the twist has changed
            // by over the time.
            for tau in [0.0, at - 0.02, at + 1e-3, 1.0] {
                let since = motion.body_twist_since(Jet::constant(tau), at).unwrap();
                let (a, b) = (motion.body_twist(tau), motion.body_twist(at));
                let off = since.0.value() * (tau - at) - (a.omega - b.omega);
                assert!(off.norm() < 1e-14, "{off:?} at {tau}");
            }
            let tipped = Surface::Plane(Plane {
                frame: frame(Point3::ZERO + axis * 3.0, axis + Vec3::Y * 1e-3),
            });
            assert!(
                motion
                    .stands(&tipped, 2.0)
                    .unwrap()
                    .iter()
                    .all(|t| (t - at).abs() > 1e-6)
            );
        }
    }

    // The same two turns about a point that traces a path: where the path lies across the line the body
    // turns about at an instant, the motion keeps planes square to that then too, and not over a path
    // whose derivatives are not all known.
    #[test]
    fn a_motion_whose_pivot_translates_a_path_stands_still_for_a_plane_across_its_axis() {
        use crate::geom::{NurbsCurve, Plane};
        let first = turn(Point3::ZERO, Vec3::X, 1.2);
        let turns = Motion::Then(Box::new(first), Box::new(turn(Point3::ZERO, Vec3::Z, 0.8)));
        for at in [0.13, 0.37, 0.9] {
            let level = crate::math::Frame::from_axis(Point3::ZERO, turns.rate(at).1.omega);
            let level = level.unwrap();
            let ctrl = [(0.0, 0.0), (2.0, 0.0), (3.0, 2.0), (5.0, 1.0)]
                .map(|(x, y)| level.x * x + level.y * y);
            let knots = crate::sweep::solid::trim::tests::cubic_knots(&[]);
            let cubic = crate::geom::BSpline::new(3, knots.clone(), ctrl.to_vec()).unwrap();
            let after = |path: Curve| {
                Motion::Then(
                    Box::new(turns.clone()),
                    Box::new(translated(path, (0.0, 1.0))),
                )
            };
            let motion = after(Curve::BSpline(cubic));
            let axis = motion.body_twist(at).omega.unit().unwrap();
            let plane = Surface::Plane(Plane {
                frame: crate::math::Frame::from_axis(Point3::ZERO + axis * 3.0, axis).unwrap(),
            });
            let found = motion.stands(&plane, 2.0).unwrap();
            assert!(
                matches!(found[..], [t] if (t - at).abs() < 1e-12),
                "{found:?} against {at}"
            );
            for tau in [0.0, at - 0.02, at + 1e-3, 1.0] {
                let since = motion.body_twist_since(Jet::constant(tau), at).unwrap();
                let (a, b) = (motion.body_twist(tau), motion.body_twist(at));
                let turned = since.0.value() * (tau - at) - (a.omega - b.omega);
                let moved = since.1.value() * (tau - at) - (a.v - b.v);
                assert!(
                    turned.norm() < 1e-14 && moved.norm() < 1e-13,
                    "{moved:?} at {tau}"
                );
            }
            let weights = Some(vec![1.0, 0.8, 1.1, 1.0]);
            let rational = NurbsCurve::new(3, knots, ctrl.to_vec(), weights).unwrap();
            assert!(
                after(Curve::Nurbs(Box::new(rational)))
                    .stands(&plane, 2.0)
                    .is_none()
            );
        }
    }

    /// A tumble: a turn about z, then a turn about a skew axis, then a screw.
    fn tumble() -> Motion {
        Motion::Then(
            Box::new(Motion::Then(
                Box::new(Motion::Turn {
                    origin: Point3::new(2.0, 0.0, 0.0),
                    axis: Vec3::Z,
                    from: -0.6,
                    to: 0.6,
                }),
                Box::new(Motion::Turn {
                    origin: Point3::new(0.0, 0.6, 0.4),
                    axis: Vec3::new(0.9, 0.3, 0.2),
                    from: 1.5,
                    to: -1.5,
                }),
            )),
            Box::new(Motion::Screw {
                screw: Helix {
                    origin: Point3::new(0.5, -1.0, 0.0),
                    axis: Vec3::new(0.0, 0.6, 0.8),
                    rise: 0.3,
                    sign: -1.0,
                },
                from: 0.2,
                to: 1.1,
            }),
        )
    }

    // The jets' values are the pose and body twist `rate` and `body_twist` give, and their
    // derivatives are those of the same, read by central differences of the next lower order.
    #[test]
    fn pose_and_twist_jets_carry_the_motions_derivatives() {
        let m = tumble();
        let tau = 0.37;
        let pose = m.pose_jet(Jet::var(0, tau)).unwrap();
        let (omega, v) = m.body_twist_jet(Jet::var(0, tau)).unwrap();
        let p = Point3::new(0.3, -0.8, 1.7);
        let moved = pose.point(Jet3::constant(p));
        assert!(moved.value().dist(m.rate(tau).0.point(p)) < 1e-14);
        let tw = m.body_twist(tau);
        assert!((omega.value() - tw.omega).norm() < 1e-13);
        assert!((v.value() - tw.v).norm() < 1e-13);
        let h = 1e-4;
        let at = |t: f64| m.rate(t).0.point(p);
        let d1 = (at(tau + h) - at(tau - h)) / (2.0 * h);
        assert!((moved.d1(0) - d1).norm() < 1e-7);
        // The point's velocity is the pose's turn of the body twist at its body point.
        let vel = pose
            .vector(Jet3::constant(tw.omega.cross(p) + tw.v))
            .value();
        assert!((moved.d1(0) - vel).norm() < 1e-12);
        // The twist's derivatives, to the third order.
        let tws = |t: f64| m.body_twist(t);
        let dw = |k: u8, f: &dyn Fn(Twist) -> Vec3, j: &Jet3| {
            let e = |t: f64| f(tws(t));
            let fd = match k {
                1 => (e(tau + h) - e(tau - h)) / (2.0 * h),
                2 => (e(tau + h) - e(tau) * 2.0 + e(tau - h)) / (h * h),
                _ => {
                    let g = 1e-3;
                    (e(tau + 2.0 * g) - e(tau + g) * 2.0 + e(tau - g) * 2.0 - e(tau - 2.0 * g))
                        / (2.0 * g * g * g)
                }
            };
            let d = Vec3::new(j.x.d([k, 0, 0]), j.y.d([k, 0, 0]), j.z.d([k, 0, 0]));
            (d - fd).norm() / (1.0 + d.norm())
        };
        assert!(dw(1, &|t| t.omega, &omega) < 1e-7);
        assert!(dw(1, &|t| t.v, &v) < 1e-7);
        assert!(dw(2, &|t| t.omega, &omega) < 1e-4);
        assert!(dw(2, &|t| t.v, &v) < 1e-4);
        assert!(dw(3, &|t| t.omega, &omega) < 1e-4);
        assert!(dw(3, &|t| t.v, &v) < 1e-4);
    }

    // A frame riding a spline that bends out of its plane, and one round a circle: their jets are
    // the pose and twist `rate` and `body_twist` give, each with the slopes the ones before change
    // at; and the spline's bounds hold the speed of every point through the body's frame, and the
    // derivatives of its placement undone.
    #[test]
    fn a_frame_along_a_path_has_the_jets_and_bounds_of_its_motion() {
        let path = crate::geom::BSpline::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0],
            vec![
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(9.0, 1.0, 1.0),
                Vec3::new(20.0, 15.0, 2.0),
                Vec3::new(31.0, 13.0, 3.0),
            ],
        );
        let spline = Motion::Along {
            path: Curve::BSpline(path.unwrap()),
            range: (0.2, 1.9),
            up: Vec3::new(0.1, 0.0, 1.0),
        };
        let p = Point3::new(0.3, -0.8, 1.7);
        let part =
            |j: &Jet3, k: u8| Vec3::new(j.x.d([k, 0, 0]), j.y.d([k, 0, 0]), j.z.d([k, 0, 0]));
        for m in [&spline, &round_a_circle(Vec3::Z, Vec3::new(0.2, 0.3, 1.0))] {
            for tau in [0.0, 0.31, 0.77] {
                let of = |t: f64| {
                    let j = m.pose_jet(Jet::var(0, t)).unwrap();
                    let (o, v) = m.body_twist_jet(Jet::var(0, t)).unwrap();
                    [j.point(Jet3::constant(p)), o, v]
                };
                let [moved, omega, v] = of(tau);
                assert!(moved.value().dist(m.rate(tau).0.point(p)) < 1e-12);
                let tw = m.body_twist(tau);
                assert!((omega.value() - tw.omega).norm() < 1e-12);
                assert!((v.value() - tw.v).norm() < 1e-11);
                // Each order's slope against the order before, by central differences.
                let h = 1e-5;
                let (before, at, after) = (of(tau - h), of(tau), of(tau + h));
                for k in 1..=3 {
                    for i in 0..3 {
                        let d = part(&at[i], k);
                        let slope = (part(&after[i], k - 1) - part(&before[i], k - 1)) / (2.0 * h);
                        let off = (slope - d).norm() / (1.0 + d.norm());
                        assert!(off < 1e-6, "{off:e} order {k} part {i}");
                    }
                }
            }
        }
        let b = spline.back_bounds().unwrap();
        let runs = spline.stretches().unwrap();
        for at in [
            Point3::ZERO,
            Point3::new(12.0, 5.0, 1.0),
            Point3::new(-30.0, 8.0, 9.0),
        ] {
            let bound = runs.iter().map(|r| r.speed(at)).fold(0.0, f64::max);
            let mut top = 0.0f64;
            for k in 0..=200 {
                let tau = k as f64 / 200.0;
                let pose = spline.pose_jet(Jet::var(0, tau)).unwrap();
                let y = pose.back_vector(Jet3::constant(at) - pose.t);
                for k in 1..=3u8 {
                    let d = part(&y, k).norm();
                    assert!(d <= b.of(k.into(), at.norm()), "order {k} at {tau}");
                }
                top = top.max(y.d1(0).norm());
            }
            let n = runs.len();
            for (i, run) in runs.iter().enumerate() {
                for tau in [i as f64 / n as f64, (i as f64 + 0.5) / n as f64] {
                    let pose = spline.pose_jet(Jet::var(0, tau)).unwrap();
                    let y = pose.back_vector(Jet3::constant(at) - pose.t);
                    assert!(
                        y.d1(0).norm() <= run.speed(at) && part(&y, 2).norm() <= run.second(at)
                    );
                }
            }
            assert!(top <= bound && bound <= 2.0 * top, "{top} {bound}");
        }
        // A knot inside the range: no bounds.
        let knotted = crate::geom::BSpline::interpolate(&[
            Vec3::ZERO,
            Vec3::new(5.0, 1.0, 0.0),
            Vec3::new(9.0, 7.0, 0.0),
            Vec3::new(15.0, 9.0, 0.0),
            Vec3::new(20.0, 3.0, 0.0),
        ]);
        let path = Curve::BSpline(knotted.unwrap());
        let range = path.domain();
        let up = Vec3::Z;
        assert!(Motion::Along { path, range, up }.back_bounds().is_none());
    }
    fn translated(path: Curve, range: (f64, f64)) -> Motion {
        Motion::Translate { path, range }
    }

    fn spline(degree: usize, knots: &[f64], ctrl: &[[f64; 3]]) -> Curve {
        let ctrl = ctrl.iter().map(|c| Vec3::new(c[0], c[1], c[2])).collect();
        Curve::BSpline(crate::geom::BSpline::new(degree, knots.to_vec(), ctrl).unwrap())
    }

    /// Paths with no knot inside them, one of each kind, and an open and a closed one with some.
    fn paths() -> (Vec<Motion>, [Motion; 2]) {
        use crate::geom::{BSpline, Circle, Ellipse, Line, NurbsCurve};
        let frame = crate::math::Frame::new(
            Point3::new(1.0, 2.0, 0.5),
            Vec3::new(0.2, 0.1, 1.0),
            Vec3::X,
        );
        let frame = frame.unwrap();
        let ctrl = [
            [1.0, 0.0, 0.0],
            [3.0, 1.0, 1.0],
            [4.0, 5.0, 2.0],
            [7.0, 3.0, 3.0],
        ];
        let points = ctrl.map(|[x, y, z]| Point3::new(x, y, z)).to_vec();
        let rational = NurbsCurve::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            points.clone(),
            Some(vec![1.0, 0.7, 1.3, 0.9]),
        );
        let quintic = NurbsCurve::new(
            5,
            [[0.0; 6], [1.0; 6]].concat(),
            (points.iter().copied())
                .chain([Point3::new(8.0, 4.0, 3.0), Point3::new(9.0, 7.0, 1.0)])
                .collect(),
            None,
        );
        let radius = 3.0;
        let line = Line {
            origin: Point3::new(1.0, 1.0, 1.0),
            dir: Vec3::new(0.6, 0.0, 0.8),
        };
        let ellipse = Ellipse {
            frame,
            major: 4.0,
            minor: 2.5,
        };
        let smooth = vec![
            translated(Curve::Line(line), (0.5, 4.0)),
            translated(Curve::Circle(Circle { frame, radius }), (0.2, 1.7)),
            translated(Curve::Ellipse(ellipse), (-0.4, 1.1)),
            translated(
                spline(3, &[0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0], &ctrl),
                (0.2, 1.9),
            ),
            translated(Curve::Nurbs(Box::new(rational.unwrap())), (0.1, 0.9)),
            translated(Curve::Nurbs(Box::new(quintic.unwrap())), (0.0, 1.0)),
        ];
        let more = [
            points,
            vec![Point3::new(8.0, -2.0, 1.0), Point3::new(4.0, -4.0, 0.0)],
        ]
        .concat();
        let knotted = [
            BSpline::interpolate(&more),
            BSpline::interpolate_periodic(&more),
        ]
        .map(|c| {
            let path = Curve::BSpline(c.unwrap());
            let range = path.domain();
            translated(path, range)
        });
        (smooth, knotted)
    }

    /// The derivative of order `k` a jet along `τ` carries.
    fn part(j: &Jet3, k: u8) -> Vec3 {
        Vec3::new(j.x.d([k, 0, 0]), j.y.d([k, 0, 0]), j.z.d([k, 0, 0]))
    }

    // Each kind of path, translated alone, after a tumble and before one: the body is moved from where it
    // is drawn by what the path goes, turned by the tumble alone; the jets are the pose and the twist
    // `rate` and `body_twist` give, each with the slopes the ones before change at; and the bounds,
    // over the whole motion, along a point's own path and as intervals, hold them. A path's own
    // derivatives grow no faster than its quickness.
    #[test]
    fn a_translated_path_has_the_jets_and_bounds_of_its_motion() {
        use crate::sweep::solid::funnel::{self, iv::D2};
        let (smooth, knotted) = paths();
        let p = Point3::new(0.3, -0.8, 1.7);
        let both = |a: &Motion, b: &Motion| Motion::Then(Box::new(a.clone()), Box::new(b.clone()));
        for (path, whole) in
            (smooth.iter().map(|m| (m, true))).chain(knotted.iter().map(|m| (m, false)))
        {
            let Motion::Translate { path: c, range } = path else {
                unreachable!()
            };
            path.validate().unwrap();
            for tau in [0.0, 0.4, 1.0] {
                let by = c.eval(range.0 + tau * (range.1 - range.0)) - c.eval(range.0);
                let pose = path.rate(tau).0;
                assert!((pose.point(p) - p - by).norm() < 1e-14);
                let after = both(&tumble(), path).rate(tau).0;
                assert!(after.point(p).dist(tumble().rate(tau).0.point(p) + by) < 1e-14);
            }
            assert_eq!(path.rate(0.0).0.t, Vec3::ZERO);
            for m in [path.clone(), both(&tumble(), path), both(path, &tumble())] {
                assert_eq!(m.back_bounds().is_some(), whole);
                assert_eq!(m.rides(), !whole);
                for tau in [0.0, 0.31, 0.77] {
                    let of = |t: f64| {
                        let j = m.pose_jet(Jet::var(0, t)).unwrap();
                        let (o, v) = m.body_twist_jet(Jet::var(0, t)).unwrap();
                        [j.point(Jet3::constant(p)), o, v]
                    };
                    let at = of(tau);
                    let tw = m.body_twist(tau);
                    assert!(at[0].value().dist(m.rate(tau).0.point(p)) < 1e-13);
                    assert!((at[1].value() - tw.omega).norm() < 1e-13);
                    assert!((at[2].value() - tw.v).norm() < 1e-12);
                    let h = 1e-5;
                    if tau > 0.0 {
                        let (before, after) = (of(tau - h), of(tau + h));
                        for k in 1..=3 {
                            for i in 0..3 {
                                let d = part(&at[i], k);
                                let slope =
                                    (part(&after[i], k - 1) - part(&before[i], k - 1)) / (2.0 * h);
                                let off = (slope - d).norm() / (1.0 + d.norm());
                                assert!(off < 1e-6, "{off:e} order {k} part {i}: {m:?}");
                            }
                        }
                    }
                    let (lo, hi) = ((tau - 0.1).max(0.0), tau + 0.1);
                    let (o, v) = funnel::twist2(&m, D2::var(lo, hi)).unwrap();
                    for (iv, j) in [(o, &at[1]), (v, &at[2])] {
                        for k in 0..=3 {
                            let d = part(j, k);
                            for i in 0..3 {
                                let b = [iv[i].v, iv[i].d, iv[i].dd, iv[i].ddd][usize::from(k)];
                                let hair = 1e-12 * (1.0 + b.mag());
                                assert!(
                                    b.lo - hair <= d[i] && d[i] <= b.hi + hair,
                                    "{k} {b:?} {d:?}"
                                );
                            }
                        }
                    }
                }
                let Some(b) = m.back_bounds() else {
                    assert!(m.turns().is_infinite());
                    continue;
                };
                for k in 0..=40 {
                    let tau = k as f64 / 40.0;
                    let pose = m.pose_jet(Jet::var(0, tau)).unwrap();
                    let tw = m.body_twist_jet(Jet::var(0, tau)).unwrap();
                    let hair = 1.0 + 1e-12;
                    for k in 0..3u8 {
                        assert!(part(&tw.0, k).norm() <= b.omega[usize::from(k)] * hair);
                        assert!(part(&tw.1, k).norm() <= b.v[usize::from(k)] * hair);
                    }
                    for q in [p, Point3::new(12.0, 5.0, 1.0)] {
                        let y = pose.back_vector(Jet3::constant(q) - pose.t);
                        for k in 1..=3u8 {
                            let d = part(&y, k).norm();
                            assert!(d <= b.of(k.into(), q.norm()) * hair);
                            for (at, h) in [(tau, 0.0), (tau - 0.03, 0.03), (0.5, 0.5)] {
                                let own = m.back_path(q, at, h).unwrap()[usize::from(k) - 1];
                                assert!(d <= own * hair, "{k} at {tau}: {d} {own}");
                            }
                        }
                    }
                }
            }
        }
    }

    // What a body cannot be translated along is refused, saying why: no range, a range past the path's
    // end, a corner, a speed or a second derivative that jumps at a knot. A path that comes to rest is
    // only for a body that turns; one along a line, at any speed that does not go back, is a slide.
    #[test]
    fn a_path_with_a_corner_or_a_jump_is_refused_and_one_along_a_line_is_a_slide() {
        let one = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let two = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        // Two cubics that meet at (3, 0, 0), the second leaving toward `next` and by `after` next.
        let pair = |next: [f64; 3], after: [f64; 3]| {
            let ctrl = [
                [0.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [3.0, 0.0, 0.0],
                next,
                after,
                [6.0, 2.0, 1.0],
            ];
            translated(spline(3, &two, &ctrl), (0.0, 2.0))
        };
        let why = |m: &Motion| m.validate().unwrap_err().to_string();
        let corner = why(&pair([3.0, 1.0, 0.0], [5.0, 1.0, 0.0]));
        assert!(corner.contains("corner"), "{corner}");
        let speed = why(&pair([5.0, 0.0, 0.0], [5.0, 1.0, 0.0]));
        assert!(speed.contains("speed"), "{speed}");
        let bend = why(&pair([4.0, 0.0, 0.0], [5.0, 0.0, 0.0]));
        assert!(bend.contains("second derivative"), "{bend}");
        // The second cubic's third point where the second derivative goes on: `1` before the knot
        // and `4` over it, each a control point's place, give `5 = 1 + 2·(4 − 2)`.
        pair([4.0, 0.0, 0.0], [5.0, 1.0, 0.0]).validate().unwrap();

        let ctrl = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [3.0, 1.0, 1.0],
        ];
        for range in [
            (0.0, 0.0),
            (1.0, 0.0),
            (0.0, f64::NAN),
            (-0.1, 1.0),
            (0.0, 1.1),
        ] {
            assert!(why(&translated(spline(3, &one, &ctrl), range)).contains("range"));
        }
        // A cusp: the middle of a cubic whose arms cross so far that it stops there.
        let cusp = translated(
            spline(
                3,
                &one,
                &[
                    [0.0, 0.0, 0.0],
                    [2.0, 2.0, 0.0],
                    [0.0, 2.0, 0.0],
                    [2.0, 0.0, 0.0],
                ],
            ),
            (0.0, 1.0),
        );
        cusp.validate().unwrap();
        assert!(cusp.rests());
        assert!(!Motion::Then(Box::new(turn(Point3::ZERO, Vec3::Z, 1.0)), Box::new(cusp)).rests());

        let on = |x: [f64; 4]| {
            let ctrl = x.map(|x| [x, 2.0 * x, 1.0]);
            translated(spline(3, &one, &ctrl), (0.0, 1.0))
        };
        // From rest to rest, and at one speed.
        for x in [[0.0, 0.0, 3.0, 3.0], [0.0, 1.0, 2.0, 3.0]] {
            let Motion::Slide(d) = on(x).plain() else {
                panic!("no slide")
            };
            assert!((d - Vec3::new(3.0, 6.0, 0.0)).norm() < 1e-14);
        }
        // There and back.
        assert!(matches!(
            on([0.0, 4.0, 4.0, 0.0]).plain(),
            Motion::Translate { .. }
        ));
        assert!(on([0.0, 4.0, 4.0, 0.0]).rests());
        // After a turn the instants matter, so only a steady one is a slide.
        let after =
            |x| Motion::Then(Box::new(turn(Point3::ZERO, Vec3::Z, 1.0)), Box::new(on(x))).plain();
        let slides = |m: Motion| matches!(m, Motion::Then(_, b) if matches!(*b, Motion::Slide(_)));
        assert!(slides(after([0.0, 1.0, 2.0, 3.0])));
        assert!(!slides(after([0.0, 0.0, 3.0, 3.0])));
    }
}
