//! The rate at which a cylinder or a cone moves along its normals, read as a line along each ruling,
//! and where it is a product: there the face's grazing curves are two families that cross.
//!
//! Let `z` be the surface's axis, `e(u)` the way out from it, `(sin, cos)` of its half angle (zero for
//! a cylinder), and `W` the velocity of a point of the axis, under the body twist `(ω, V)`. A point
//! `ρ` from the axis and `h` along it, whose normal is `cos·e − sin·z`, moves along that at
//! `e·(cos·W + l·ω × z) − sin·z·W` for `l = ρ·sin + h·cos`, its place along its ruling. So the rate
//! over the surface is `n·A` for a vector `A = cos·W + l·(ω × z)` across the axis that runs along a
//! line as `l` does, and a term the same all over.
//!
//! Where that line runs through the axis of `A`'s plane, `cos·W = −l₀·(ω × z)` across `z`, and the
//! term is nothing, the rate is `(l − l₀)·e·(ω × z)`: the circle at `l₀` grazes and so do the two
//! rulings square to `ω × z`. They cross in two points, at which the rate's slopes along the surface
//! are nothing: by Morse's lemma that is how the zeros of a function run about a point where it and
//! its slopes vanish and its second derivatives do not degenerate, there two curves that cross
//! (Milnor, "Morse Theory", 1963, section 2). A motion may do that at instants apart, or at all: a
//! worm turned about its axis as it goes round a wheel does, as the point of its axis nearest the
//! wheel's moves along the axis alone.

use super::whole;
use crate::sweep::solid::motion::{Motion, STILL};
use crate::{
    geom::Surface,
    math::{Frame, Point3},
    numeric::jet::{Jet, Jet3},
    tol,
};

/// A cylinder or a cone: its frame, the sine and cosine of its half angle, and its place along its
/// rulings at the parameter `v = 0`.
struct Ruled {
    frame: Frame,
    sin: f64,
    cos: f64,
    base: f64,
}

/// A rate read by [`Ruled::read`]: `W`'s part across the axis times the cosine, `ω × z`, and the term
/// the same all over.
struct Rate {
    a0: Jet3,
    a1: Jet3,
    all: Jet,
}

impl Ruled {
    fn of(s: &Surface) -> Option<Ruled> {
        Some(match s {
            Surface::Cylinder(c) => Ruled {
                frame: c.frame,
                sin: 0.0,
                cos: 1.0,
                base: 0.0,
            },
            Surface::Cone(c) => {
                let (sin, cos) = c.half_angle.sin_cos();
                Ruled {
                    frame: c.frame,
                    sin,
                    cos,
                    base: c.radius * sin,
                }
            }
            _ => return None,
        })
    }

    fn read(&self, (omega, vel): (Jet3, Jet3)) -> Rate {
        let k = Jet3::constant;
        let z = k(self.frame.z);
        let w = omega.cross(k(self.frame.origin)) + vel;
        let along = w.dot(z);
        Rate {
            a0: (w - z.scale(along)).times(self.cos),
            a1: omega.cross(z),
            all: along * -self.sin,
        }
    }

    /// Where along the rulings the circle grazes, where the rate is a product.
    fn level(&self, r: &Rate) -> Jet {
        -(r.a0.dot(r.a1) / r.a1.dot(r.a1))
    }
}

/// The two factors of the rate of `s` at its body point `b` under the body twist `tw`, where it is a
/// product ([`apart`]): how far along its ruling the point stands from the circle that grazes, and the
/// cosine of the angle its way out makes with `ω × z`, zero on the two rulings that do. Of a torus,
/// those of [`whole::factors`].
pub(in crate::sweep::solid) fn factors(
    s: &Surface,
    tw: (Jet3, Jet3),
    b: Jet3,
) -> Option<(Jet, Jet)> {
    if let Surface::Torus(t) = s {
        return Some(whole::factors(t, tw, b));
    }
    let own = Ruled::of(s)?;
    let r = own.read(tw);
    let k = Jet3::constant;
    let (d, z) = (b - k(own.frame.origin), k(own.frame.z));
    let h = d.dot(z);
    let across = d - z.scale(h);
    let rho = across.dot(across).sqrt();
    let l = rho * own.sin + h * own.cos;
    let size = rho * r.a1.dot(r.a1).sqrt();
    Some((l - own.level(&r), across.dot(r.a1) / size))
}

/// The parameter `v` of the circle of `s` that grazes under the twist `tw`, where the rate is a
/// product.
pub(super) fn circle(s: &Surface, tw: (Jet3, Jet3)) -> Option<Jet> {
    let own = Ruled::of(s)?;
    Some(own.level(&own.read(tw)) + -own.base)
}

/// The parameter `u` of one of the two rulings of `s` that graze under the twist `tw`, where the rate
/// is a product.
pub(super) fn ruling(s: &Surface, tw: (Jet3, Jet3), minus: bool) -> Option<Jet> {
    let own = Ruled::of(s)?;
    let a1 = own.read(tw).a1;
    let k = Jet3::constant;
    let quarter = std::f64::consts::FRAC_PI_2;
    let mid = Jet::atan2(a1.dot(k(own.frame.y)), a1.dot(k(own.frame.x)));
    Some(mid + if minus { -quarter } else { quarter })
}

/// Whether the rate of `s` is a product at every instant of the motion, `reach` the body's size.
///
/// It is where `ω × z` is zero at none, and `P = z·(W × (ω × z))`, `cos` times, and the term the same
/// all over are zero at each. The first is told by its size in the middle of a span against the most
/// it changes by over it. The other two are functions of `τ` made of sines and cosines of the turns'
/// angles, `Ω` the sum of these, and of the screws' rises times `τ`, so they go on to every complex
/// `τ`, and there each cosine is no more than `cosh` of what its angle's imaginary part is. Hence on
/// the ellipse about `[0, 1]` whose half axes add up to `ρ/2` they are no more than `M = e^(2Ωb)·(3 +
/// 2ρ)` times a bound of theirs on the motion, `b = (ρ − 1/ρ)/4`; and the polynomial through their
/// values at `n + 1` points of Chebyshev's stays within `4M·ρ⁻ⁿ/(ρ − 1)` of them on `[0, 1]`
/// (Trefethen, "Approximation Theory and Approximation Practice", 2013, theorem 8.2). So where they
/// are nothing but rounding at so many points that this is no more, they are so everywhere.
pub(in crate::sweep::solid) fn apart(motion: &Motion, s: &Surface, reach: f64) -> bool {
    let (Some(own), Some(b)) = (Ruled::of(s), motion.back_bounds()) else {
        return false;
    };
    let far = (own.frame.origin - Point3::ZERO).norm() + reach;
    let speed = b.omega[0] * far + b.v[0];
    let read = |tau: f64| Some(own.read(motion.body_twist_jet(Jet::constant(tau))?));
    let mut left = vec![(0.0, 1.0)];
    while let Some((x, y)) = left.pop() {
        let (m, h) = (0.5 * (x + y), 0.5 * (y - x));
        let Some(r) = read(m) else { return false };
        if r.a1.value().norm() > b.omega[1] * h + tol::ANGULAR * b.omega[0] {
            continue;
        }
        // No nearer to a zero than turns too slow to tell from none.
        if b.omega[1] * h <= tol::ANGULAR * b.omega[0] {
            return false;
        }
        left.extend([(x, m), (m, y)]);
    }
    nothing_at(points(motion, 2.0, 1.0), |tau| {
        read(tau).is_some_and(|r| {
            let (a0, a1) = (r.a0.value(), r.a1.value());
            a0.cross(a1).norm() <= STILL * speed * a1.norm() && r.all.value().abs() <= STILL * speed
        })
    })
}

/// How many points a function of `τ` made as [`apart`] says is read at, a sum of `more` products of
/// no more than `of` such sines, cosines and their like each. A path translated takes part as a turn by
/// its [`Motion::turns`] does: with `|f⁽ᵏ⁾| ≤ F·wᵏ` on `[0, 1]`, Taylor's series bounds `f` by
/// `F·e^(w·b)` at every `τ` no farther than `b` from it, as all in the ellipse are. `None` where no
/// such rate is known of one.
fn points(motion: &Motion, of: f64, more: f64) -> Option<usize> {
    let turns = Some(motion.turns()).filter(|t| t.is_finite())?;
    // Any `ρ` over one is right: it says only how many points are read.
    let rho = 4.0f64;
    let bound = (0.25 * of * turns * (rho - rho.recip())).exp() * (3.0 + 2.0 * rho) * more;
    Some(((4.0 * bound / ((rho - 1.0) * STILL)).log(rho).ceil() + 1.0) as usize)
}

/// Whether what `none` tells is so at each of `n` points of Chebyshev's on `[0, 1]`: not told
/// without a number of them.
fn nothing_at(n: Option<usize>, none: impl Fn(f64) -> bool) -> bool {
    let Some(n) = n else { return false };
    let mut angles = (0..n).map(|k| std::f64::consts::PI * (k as f64 + 0.5) / n as f64);
    angles.all(|a| none(0.5 * (1.0 + a.cos())))
}

/// The parameter `v` of the circle of `s` that grazes, where the rate is a product at every instant
/// ([`apart`]) and that is one circle at them all; `reach` is the body's size.
///
/// The circle stands at `l₀` where `W·(ω × z) + l₀·|ω × z|²` is nothing, `cos` times the first: a
/// function as [`apart`]'s are, and no more than two of them, so it is nothing at every instant where
/// it is at as many points.
pub(in crate::sweep::solid) fn stands(motion: &Motion, s: &Surface, reach: f64) -> Option<f64> {
    let own = Ruled::of(s)?;
    let b = motion.back_bounds()?;
    let read = |tau: f64| Some(own.read(motion.body_twist_jet(Jet::constant(tau))?));
    let at = own.level(&read(0.5)?).value();
    let far = (own.frame.origin - Point3::ZERO).norm() + reach.max(at.abs());
    let speed = b.omega[0] * far + b.v[0];
    nothing_at(points(motion, 2.0, 2.0), |tau| {
        read(tau).is_some_and(|r| {
            let (a0, a1) = (r.a0.value(), r.a1.value());
            (a0.dot(a1) + at * a1.dot(a1)).abs() <= STILL * speed * a1.norm()
        })
    })
    .then_some(at - own.base)
}

/// Whether the two rulings of the cylinder `s` that graze, where its rate is a product at every
/// instant ([`apart`]), are folded on the circle that does at them all.
///
/// The place of a point held still runs over the body at `−(ω × y + v)`, so where it stands on such a
/// ruling the cosine `η` of the angle its way out makes with `a = ω × z` changes at
/// `η′·ρ·|a| = −(l − l₀)·|a|² ± ρ·k` for `k·|a| = ω·z·|a|² + (z × a)·a′`: the first by how the axis
/// passes under it, the second by how `a` turns about it. The rate is `(l − l₀)·η·|a|`, and the
/// height of the surface under the point changes at that the other way about. So where `k` is nothing
/// the height's second derivative is `(l − l₀)²·|a|²/ρ`, which has one sign on both sides of the
/// circle and is nothing on it. `k·|a|` is made as [`apart`]'s functions are, of three factors.
pub(in crate::sweep::solid) fn folds(motion: &Motion, s: &Surface) -> bool {
    let (Surface::Cylinder(c), Some(b)) = (s, motion.back_bounds()) else {
        return false;
    };
    let most = b.omega[0] * (b.omega[0] * b.omega[0] + b.omega[1]);
    let z = c.frame.z;
    nothing_at(points(motion, 3.0, 2.0), |tau| {
        let Some((omega, _)) = motion.body_twist_jet(Jet::var(0, tau)) else {
            return false;
        };
        let a = omega.cross(Jet3::constant(z));
        let turns = a.dot(Jet3::constant(z.cross(a.value()))).diff(0).value();
        let k = omega.value().dot(z) * a.value().dot(a.value()) + turns;
        k.abs() <= STILL * most
    })
}
