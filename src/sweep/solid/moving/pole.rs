//! The charts of a face's grazing set about an instant at which a whole circle of the face grazes.
//!
//! A cylinder's rate is `g = a cos w + b sin w` on its circle at the place `x` along its axis, `w` the
//! angle round it, and so is a torus's on its meridian at the place `x` round its axis, `w` the angle
//! round the tube; `P = (a, b)` is a function of the instant `τ` and of `x` alone. Where `P` is not zero
//! two opposite places of the circle graze, so that over `(τ, x)` the grazing set is two sheets,
//! `w = atan2(b, a) ± 90°`. Where it is, a **pole**, the whole circle grazes: over `(τ, x)` it is one
//! place, and each sheet's `w` runs once round about it.
//!
//! Where the slopes `J` of `P` along `τ` and `x` are independent at a pole, one chart holds both sheets
//! and the whole circle. Its parameters are `(r, φ)`, and its instants and places
//!
//! ```text
//! (τ, x) = pole + J⁻¹·r(−sin φ, cos φ),
//! ```
//!
//! which are given, not solved for, however far off the pole is. `P` is nothing at `r = 0`, so `P/r` is
//! as smooth as `P` is, and the angle is read off that: with `P/r = (a, b)`, `w = atan2(−a, b)` grazes,
//! and is the one place of the two at which `g_w` has the sign of `r`. So one of the two sheets over
//! `(τ, x)` is where `r > 0` and the other where `r < 0`. At `r = 0`, `P/r = (−sin φ, cos φ)` and
//! `w = φ`: the circle, which every curve of one `φ` crosses from the one sheet to the other. This is
//! the way a surface's singular place is blown up into a circle. The map is regular there, as `w` goes with
//! `φ` and `(τ, x)` with `r`. A cylinder's whole rulings that graze at the same instant ask for nothing:
//! over `(τ, x)` each is a line of one `w`.
//!
//! A quotient loses digits where `r` is small. With `P`'s rounding at the pole taken off it, its `n`-th
//! derivative by `r` is left with `ε/rⁿ⁺¹` of the `r` it is divided from, so with `ε/rⁿ` where `r` is
//! told in the length over which `P/r` changes by as much as it is. Derivatives to the third are read:
//! at `r = ε^¼` the third keeps a quarter of the digits, the second half and the first three quarters.
//! Nearer than that `P/r` is the mean of `P`'s slope by `r` between the pole and the place, by a rule of
//! five points, whose remainder goes with the tenth power of `r` ([`Whole::over_r`]).
//!
//! The chart about a pole serves for as much of the face as is nearer it than another pole
//! ([`tiles`]), less the rectangles about near misses. Where a torus has one pole alone that is a whole turn
//! of the torus, and the chart meets itself across from the pole along a line of one `x`: it stands
//! where a sweep by carving finds it farthest from the ends of its curves
//! ([`crate::sweep::solid::carve`]'s `rim`). Where a cylinder has one alone nothing parts the chart at all.
//! A place midway between two poles is a choice that no place of the set hangs on: both charts hold on
//! either side of it.
//!
//! None of this is asked to be a proof: a place of the chart is one that grazes, by how `w` is read.
//!
//! **Near misses.** Two poles may run into one and be gone: `P` then comes to `P₀`, near to nothing,
//! where its slopes all run one way `n` across `P₀`, and turns back. There `w` turns by nearly half a
//! turn within `|P₀|` of what `P` changes by, and no surface is fitted to it over `(τ, x)` in few pieces.
//! With `ξ` for what `P` changes by along `n`, `y` a parameter beside it, and `c` for `P`'s part along
//! `P₀`, `c ≈ |P₀| + qy²/2`, the grazing set there is `ξ·cos ω + c·sin ω = 0`, `ω` the angle from `n`:
//! two sheets, `ω = atan2(−ξ, c)` on the one and half a turn on on the other. On each `ω` runs down as
//! `ξ` runs up, so that `σ = ω − ξ/λ` runs down all along it, whatever `λ` is: with `y` it is a chart of
//! the whole sheet. Its slope by `ω` is `1 + c/(λ·cos²ω)`, and it goes over from following `ω` to
//! following `ξ` where `c = λ·cos²ω`, so that the chart bends over `√(|P₀|/λ)` where `(τ, x)` did over
//! `|P₀|/λ`. So `λ` is taken as large as the picture holds, and the rectangle holds all of `|ξ| ≤ λ`
//! where `c ≤ λ`. The picture holds where the slope of `P` by `ξ` stays within a half of `n`, and where
//! the third derivative by `y` takes no more than half of `qy²/2` off `c`; `ξ` runs the way on which
//! `c`'s mixed derivative is nothing. A near miss is worth charts of its own where `λ > |P₀|`: else `w`
//! turns no faster in the rectangle than `P` changes. The places `P` turns at are found where both
//! slopes of `|P|²` are nothing ([`funnel::turns`]). None of this is asked to be a proof: a place of the
//! chart is one that grazes, as before, and one missed is refused.
//!
//! **Sizes.** The chart about a pole has none of its own. The rectangle about a near miss is the
//! largest the picture holds in, and goes no farther than midway to any other pole or near miss, so
//! that it holds none; two next to each other that both go so far would share a side. The half the
//! slope by `ξ` may stand off `n`, and of `qy²/2` the third derivative may take, is a choice: at one
//! the picture is gone. It says how much of the grazing set is drawn by which chart, and no place of it
//! is put elsewhere by it, but where a chart is asked too much its surface does not come to its
//! tolerance and the sweep is refused. The ring grazing for an instant is the same solid with 0.35 to
//! 0.75 in place of the half, and is refused at 0.25; with its second line nearer it is from 0.45 to
//! 0.75, and refused at 0.4. At 0.95 either has the same volume in one face more.

use std::cell::Cell;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use super::super::trim::sheets::{Over, Room};
use super::ClosedForm;
use crate::{
    Result,
    ctx::Ctx as Run,
    geom::Surface,
    math::Vec2,
    numeric::jet::{Jet, Jet3, ORDERS},
    sweep::solid::{
        funnel,
        motion::{Motion, gauss5},
    },
    tol,
};

/// An instant and a place `(τ, x)` at which a whole circle grazes, or nearly does, and how the chart
/// about it runs.
#[derive(Clone, Copy, Debug)]
pub(in crate::sweep::solid) struct Pole {
    at: Vec2,
    kind: Kind,
}

/// The chart about a pole by `(r, φ)`.
#[derive(Clone, Copy, Debug)]
struct Whole {
    /// `J`: the slopes of `P` by the instant and by the place at the pole, `out` the face's outward side
    /// taken in.
    slopes: [Vec2; 2],
    /// Those of `(τ, x)` by `P`'s two coordinates, its inverse.
    back: [Vec2; 2],
    /// What rounding leaves of `P` at the pole.
    left: Vec2,
    /// Within this `|r|`, `P/r` is read as a mean of slopes.
    near: f64,
}

impl Whole {
    /// `(τ, x)` from the pole, `y = r·(−sin φ, cos φ)` its place by `P`'s slopes.
    fn way(&self, y: (Jet, Jet)) -> (Jet, Jet) {
        let [a, b] = self.back;
        (y.0 * a.x + y.1 * b.x, y.0 * a.y + y.1 * b.y)
    }

    /// `P/r` at `q = (r, φ)`, of `p`, `P` at the instant and the place from the pole, as jets in the
    /// two.
    fn over_r(&self, p: &dyn Fn(Jet, Jet) -> Option<(Jet, Jet)>, q: Vec2) -> Option<(Jet, Jet)> {
        let (r, phi) = (Jet::var(0, q.x), Jet::var(1, q.y));
        let e = (-phi.sin(), phi.cos());
        if q.x.abs() > self.near {
            let (tau, x) = self.way((e.0 * r, e.1 * r));
            let (a, b) = p(tau, x)?;
            let by = r.recip();
            return Some(((a + -self.left.x) * by, (b + -self.left.y) * by));
        }
        let mut sum = (Jet::constant(0.0), Jet::constant(0.0));
        for (t, share) in gauss5() {
            let at = r * t + Jet::var(2, 0.0);
            let (tau, x) = self.way((e.0 * at, e.1 * at));
            let (a, b) = p(tau, x)?;
            sum = (sum.0 + a.diff(2) * share, sum.1 + b.diff(2) * share);
        }
        Some(sum)
    }

    /// The parameters `(r, φ)` of the place `d` from the pole, `r` of the sign of `side` and `φ` the
    /// nearest `near` by whole turns.
    fn polar(&self, d: Vec2, side: f64, near: f64) -> Vec2 {
        let y = self.slopes[0] * d.x + self.slopes[1] * d.y;
        let r = y.norm().copysign(side);
        if r == 0.0 {
            return Vec2::new(0.0, near);
        }
        let phi = (-y.x / r).atan2(y.y / r);
        Vec2::new(r, phi + TAU * ((near - phi) / TAU).round())
    }

    /// The place from the pole at `q`.
    fn place(&self, q: Vec2) -> Vec2 {
        let (sin, cos) = q.y.sin_cos();
        (self.back[0] * -sin + self.back[1] * cos) * q.x
    }
}

/// The chart of one of the two sheets about a place at which `P` comes near to nothing.
#[derive(Clone, Copy, Debug)]
struct Near {
    /// The angle of the way `n` all of `P`'s slopes there run, so turned that `P` there is a quarter
    /// turn on from it.
    turn: f64,
    /// `n`'s share of `P`'s slopes by the instant and by the place.
    slopes: Vec2,
    /// The ways of `(τ, x)` along `ξ` and along `y`: the slopes come to one on the first and to
    /// nothing on the second.
    ways: [Vec2; 2],
    /// `λ`.
    wide: f64,
    /// What `(τ, x)` changes by as `ω` does by one with `σ` still: the first parameter is as many times
    /// `σ`, so that the two are as long as what they change.
    unit: f64,
    /// Whether the sheet is the one the angle runs half a turn on along.
    half: bool,
}

impl Near {
    /// The angle `w` where the sheet's `ω` is nothing.
    fn middle(&self) -> f64 {
        self.turn + if self.half { PI } else { 0.0 }
    }

    /// The instant and the place about `at` at the parameters `(σ, y)`, and the angle.
    fn place(
        &self,
        at: Vec2,
        p: &dyn Fn(Jet, Jet) -> Option<(Jet, Jet)>,
        q: Vec2,
    ) -> Option<(Jet, Jet, Jet)> {
        let k = Jet::constant;
        let (sin, cos) = self.turn.sin_cos();
        // The place `ω` leads to, and how far `ω` is on from the angle of the sheet there: that changes
        // by `ω` no less than `ω` does.
        let read = |s: Jet, y: Jet, o: Jet| {
            let (xi, [m, n]) = ((o - s * self.unit.recip()) * self.wide, self.ways);
            let tau = k(at.x) + xi * m.x + y * n.x;
            let x = k(at.y) + xi * m.y + y * n.y;
            let (a, b) = p(tau, x)?;
            let own = Jet::atan2(-(a * cos + b * sin), b * cos - a * sin);
            Some((o - own, tau, x, o + self.middle()))
        };
        let value = |o: f64| {
            let g = read(k(q.x), k(q.y), Jet::var(0, o))?.0;
            Some((g.value(), g.grad()[0]))
        };
        let (mut lo, mut hi) = (-PI, PI);
        let mut o = 0.0;
        let (mut g, mut slope) = value(o)?;
        // Newton's steps, or the middle of what holds the zero where one leaves it or does not halve
        // what is left.
        for _ in 0..STEPS {
            if g < 0.0 {
                lo = o
            } else {
                hi = o
            }
            let next = o - g / slope;
            let halved = |to: f64| value(to).filter(|n| n.0.abs() <= 0.5 * g.abs());
            let near = (next - o).abs() <= f64::EPSILON * PI;
            let (to, got) = match (next > lo && next < hi).then(|| halved(next)).flatten() {
                Some(got) => (next, got),
                None if near => break,
                None => {
                    let mid = 0.5 * (lo + hi);
                    (mid, value(mid)?)
                }
            };
            (o, (g, slope)) = (to, got);
        }
        if (g / slope).abs() > tol::ANGULAR {
            return None;
        }
        let (s, y) = (Jet::var(0, q.x), Jet::var(1, q.y));
        let mut to = k(o);
        for _ in 0..ORDERS {
            to = to - read(s, y, to)?.0 * slope.recip();
        }
        let (_, tau, x, w) = read(s, y, to)?;
        Some((tau, x, w))
    }

    /// The parameters of the instant and the place `d` from the middle, where `P` is `(a, b)`.
    fn inverse(&self, d: Vec2, (a, b): (f64, f64)) -> Vec2 {
        let (sin, cos) = self.turn.sin_cos();
        let (along, up) = (a * cos + b * sin, b * cos - a * sin);
        let xi = self.slopes.dot(d);
        let [own, beside] = self.ways;
        let y = (d - own * xi).dot(beside) / beside.dot(beside);
        Vec2::new(((-along).atan2(up) - xi / self.wide) * self.unit, y)
    }
}

/// The most steps taken to a place of the chart about a near miss, a fail-safe: each at the least halves
/// what holds the angle, or the rate, and one not come to by then is none.
const STEPS: usize = 100;

/// The place `x` on the surface of the body point `b`: along a cylinder's axis, or round a torus's.
pub(in crate::sweep::solid) fn place(s: &Surface, b: Jet3) -> Option<Jet> {
    let k = Jet3::constant;
    match s {
        Surface::Cylinder(c) => Some((b - k(c.frame.origin)).dot(k(c.frame.z))),
        Surface::Torus(t) => {
            let d = b - k(t.frame.origin);
            Some(Jet::atan2(d.dot(k(t.frame.y)), d.dot(k(t.frame.x))))
        }
        _ => None,
    }
}

/// The surface's own parameters `(u, v)` of the place `x` and the angle `w`, or the other way round.
fn turned<T>(s: &Surface, (x, w): (T, T)) -> (T, T) {
    match s {
        Surface::Cylinder(_) => (w, x),
        _ => (x, w),
    }
}

/// The two coefficients of the rate of `s` at the place `x` under the body twist `(ω, V)`.
fn coefficients(s: &Surface, (omega, vel): (Jet3, Jet3), x: Jet) -> Option<(Jet, Jet)> {
    let k = Jet3::constant;
    match s {
        Surface::Cylinder(c) => {
            let f = &c.frame;
            let w = omega.cross(k(f.origin) + k(f.z).scale(x)) + vel;
            Some((w.dot(k(f.x)), w.dot(k(f.y))))
        }
        Surface::Torus(t) => {
            let f = &t.frame;
            let e = k(f.x).scale(x.cos()) + k(f.y).scale(x.sin());
            let w = omega.cross(k(f.origin)) + vel;
            Some((
                w.dot(e),
                w.dot(k(f.z)) + omega.cross(e).dot(k(f.z)) * t.major,
            ))
        }
        _ => None,
    }
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    /// About a pole: see the module's words.
    Whole(Whole),
    /// About a near miss: see the module's words.
    Near(Near),
}

impl Pole {
    /// The instant and the surface's parameters at the chart's `q`, as jets in its two coordinates.
    pub(in crate::sweep::solid) fn place_jet(
        &self,
        surface: &Surface,
        out: f64,
        motion: &Motion,
        q: Vec2,
    ) -> Option<(Jet, (Jet, Jet))> {
        let whole = match &self.kind {
            Kind::Whole(whole) => whole,
            Kind::Near(near) => {
                let p = |tau: Jet, x: Jet| coefficients(surface, motion.body_twist_jet(tau)?, x);
                let (tau, x, w) = near.place(self.at, &p, q)?;
                return Some((tau, turned(surface, (x, w))));
            }
        };
        let (a, b) = whole.over_r(&self.rate(surface, out, motion), q)?;
        let (tau, x) = self.strip(q)?;
        // `P` is `r` times what the angle is read off: so on a sheet it goes on through the pole, and
        // turns there with `φ`.
        Some((tau, turned(surface, (x, Jet::atan2(-a, b)))))
    }

    /// `P` with the face's outward side taken in, at an instant and a place from the pole.
    fn rate<'a>(
        &'a self,
        surface: &'a Surface,
        out: f64,
        motion: &'a Motion,
    ) -> impl Fn(Jet, Jet) -> Option<(Jet, Jet)> + 'a {
        move |tau, x| {
            let tw = motion.body_twist_jet(tau + self.at.x)?;
            let (a, b) = coefficients(surface, tw, x + self.at.y)?;
            Some((a * out, b * out))
        }
    }

    /// The instant and the place it is about.
    pub(in crate::sweep::solid) fn at(&self) -> Vec2 {
        self.at
    }

    /// The instant and the place `x` along the face at `q`, that one as far round as the chart runs, where
    /// it is one about a pole.
    pub(in crate::sweep::solid) fn strip(&self, q: Vec2) -> Option<(Jet, Jet)> {
        let Kind::Whole(whole) = &self.kind else {
            return None;
        };
        let (r, phi) = (Jet::var(0, q.x), Jet::var(1, q.y));
        let (tau, x) = whole.way((-phi.sin() * r, phi.cos() * r));
        Some((tau + self.at.x, x + self.at.y))
    }

    /// The parameters about a pole of the instant and the place `to`, on the sheet that `q` is on and by
    /// whole turns the nearest it.
    pub(in crate::sweep::solid) fn beside(&self, to: Vec2, q: Vec2) -> Option<Vec2> {
        let Kind::Whole(whole) = &self.kind else {
            return None;
        };
        Some(whole.polar(to - self.at, q.x, q.y))
    }

    /// The chart's parameters of the surface's `uv` at the instant `tau`, about a pole at its place as
    /// far round the face as `uv` tells. About a near miss `uv`'s angle is not asked: it is the sheet's
    /// own at that instant and place.
    pub(in crate::sweep::solid) fn inverse(
        &self,
        surface: &Surface,
        out: f64,
        motion: &Motion,
        tau: f64,
        uv: Vec2,
    ) -> Option<Vec2> {
        let (x, w) = turned(surface, (uv.x, uv.y));
        let tw = motion.body_twist_jet(Jet::constant(tau))?;
        let (a, b) = coefficients(surface, tw, Jet::constant(x))?;
        if let Kind::Near(near) = &self.kind {
            // By the turn of a torus nearest the middle.
            let mut d = Vec2::new(tau, x) - self.at;
            if let (Surface::Torus(_), Some(p)) = (surface, surface.u_period()) {
                d.y -= p * (d.y / p).round();
            }
            return Some(near.inverse(d, (a.value(), b.value())));
        }
        let Kind::Whole(whole) = &self.kind else {
            return None;
        };
        // The rate's slope by `w` is `r` times what is positive.
        let side = out * (b.value() * w.cos() - a.value() * w.sin());
        let d = Vec2::new(tau, x) - self.at;
        let q = whole.polar(d, side, w);
        if q.x.abs() > whole.near {
            return Some(q);
        }
        // So near the pole that its own angle tells of the way from there no better than rounding, the
        // angle `w` does, which goes with `φ` but for a share as small as `r`.
        let y = whole.slopes[0] * d.x + whole.slopes[1] * d.y;
        let rate = self.rate(surface, out, motion);
        let mut q = Vec2::new(0.0, w);
        for _ in 0..ORDERS {
            q.x = y.dot(Vec2::new(-q.y.sin(), q.y.cos()));
            let (a, b) = whole.over_r(&rate, q)?;
            let off = w - (-a.value()).atan2(b.value());
            q.y += off - TAU * (off / TAU).round();
        }
        Some(q)
    }

    /// The parameters to look from for a place of the instant `tau`, from those of `q`: those of the same
    /// place `x` then. `q` where there are none.
    pub(in crate::sweep::solid) fn at_instant(
        &self,
        surface: &Surface,
        out: f64,
        motion: &Motion,
        tau: f64,
        q: Vec2,
    ) -> Vec2 {
        match &self.kind {
            Kind::Whole(whole) => {
                let d = Vec2::new(tau - self.at.x, whole.place(q).y);
                whole.polar(d, q.x, q.y)
            }
            Kind::Near(_) => {
                let there = || {
                    let (_, (u, v)) = self.place_jet(surface, out, motion, q)?;
                    let uv = Vec2::new(u.value(), v.value());
                    self.inverse(surface, out, motion, tau, uv)
                };
                there().unwrap_or(q)
            }
        }
    }

    /// The period of the chart's second parameter, where that is the angle about a pole.
    pub(in crate::sweep::solid) fn period(&self) -> Option<f64> {
        matches!(self.kind, Kind::Whole(_)).then_some(TAU)
    }
}

/// The charts about a near miss, half the sides of the rectangle about it that they serve in, and half
/// those of the box of their parameters, about nothing.
struct Found {
    kinds: [Near; 2],
    half: Vec2,
    most: Vec2,
}

/// The chart about the pole at `(τ, x)`. `None` where the slopes there are not independent.
fn about((s, out): (&Surface, f64), motion: &Motion, at: Vec2) -> Option<Pole> {
    let tw = motion.body_twist_jet(Jet::var(0, at.x))?;
    let (a, b) = coefficients(s, tw, Jet::var(1, at.y))?;
    let (a, b) = (a * out, b * out);
    let slope = |i: usize| Vec2::new(a.grad()[i], b.grad()[i]);
    let (ct, cx) = (slope(0), slope(1));
    let det = ct.cross(cx);
    if det.abs() <= tol::ANGULAR * ct.norm() * cx.norm() {
        return None;
    }
    let mut whole = Whole {
        slopes: [ct, cx],
        back: [Vec2::new(cx.y, -ct.y) / det, Vec2::new(-cx.x, ct.x) / det],
        left: Vec2::new(a.value(), b.value()),
        near: f64::INFINITY,
    };
    let pole = |whole: Whole| Pole {
        at,
        kind: Kind::Whole(whole),
    };
    // How far from the pole `P/r` changes by about its own length, which is one there: by its first
    // two derivatives by `r`, on lines a quarter of a right angle apart.
    let (mut one, mut two) = (0.0f64, 0.0f64);
    let own = pole(whole);
    let rate = own.rate(s, out, motion);
    for k in 0..8 {
        let (a, b) = whole.over_r(&rate, Vec2::new(0.0, PI * f64::from(k) / 8.0))?;
        let size = |p: [u8; 3]| a.d(p).hypot(b.d(p));
        (one, two) = (one.max(size([1, 0, 0])), two.max(size([2, 0, 0])));
    }
    whole.near = f64::EPSILON.sqrt().sqrt() / (one + two.sqrt());
    Some(pole(whole))
}

/// The charts about `(τ, x)`, where `P` comes near to nothing and its slopes run one way, with a
/// rectangle no larger than `room` they are good in: see the module's words. `None` where `P` does not
/// turn back there on its way to nothing, or is no smaller than it changes by over the rectangle: the
/// charts by the instant and the place then serve.
fn beside(s: &Surface, motion: &Motion, at: Vec2, room: Vec2) -> Option<Found> {
    let tw = motion.body_twist_jet(Jet::var(0, at.x))?;
    let (a, b) = coefficients(s, tw, Jet::var(1, at.y))?;
    let least = Vec2::new(a.value(), b.value());
    let up = Some(least / least.norm()).filter(|u| u.x.is_finite() && u.y.is_finite())?;
    let n = Vec2::new(up.y, -up.x);
    let slope = |i: usize| n.x * a.grad()[i] + n.y * b.grad()[i];
    let slopes = Vec2::new(slope(0), slope(1));
    // Along `y` the one of the two that changes more changes as `y` does.
    let across = Vec2::new(-slopes.y, slopes.x);
    let ways = Cell::new([
        slopes / slopes.dot(slopes),
        across / across.x.abs().max(across.y.abs()),
    ]);
    // The derivatives of `P` along `ξ` and `y`, each told by its order in the two, along `n` and `up`.
    let deriv = |along: &[usize]| {
        let of = |j: &Jet| {
            (0..1usize << along.len())
                .map(|by| {
                    let steps = along.iter().enumerate().map(|(k, &w)| {
                        let way = ways.get()[w];
                        if by >> k & 1 == 0 { way.x } else { way.y }
                    });
                    let places = by.count_ones() as u8;
                    steps.product::<f64>() * j.d([along.len() as u8 - places, places, 0])
                })
                .sum::<f64>()
        };
        let (a, b) = (of(&a), of(&b));
        Vec2::new(a * n.x + b * n.y, a * up.x + b * up.y)
    };
    let bend = deriv(&[1, 1]).y;
    let slope = slopes.norm();
    if bend <= 0.0 || bend.is_nan() || slope <= 0.0 || slope.is_nan() {
        return None;
    }
    // `ξ` runs the way on which `c` does not tilt as `y` grows.
    let [own, beside] = ways.get();
    ways.set([own - beside * (deriv(&[0, 1]).y / bend), beside]);
    let seconds = [[0, 0], [0, 1]].map(|w| deriv(&w).norm());
    let thirds = [[0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1]].map(|w| deriv(&w).norm());
    let [own, beside] = ways.get();
    // Half the sides of the rectangle for `λ`, and the most `|ξ|` and `|y|` are in it.
    let sized = |wide: f64| {
        let y = (2.0 * wide / bend).sqrt();
        let half = Vec2::new(
            wide * own.x.abs() + y * beside.x.abs(),
            wide * own.y.abs() + y * beside.y.abs(),
        );
        let xi = slopes.x.abs() * half.x + slopes.y.abs() * half.y;
        let far = (half.x * beside.x.abs() + half.y * beside.y.abs()) / beside.dot(beside)
            + xi * (own.dot(beside) / beside.dot(beside)).abs();
        (half, xi, far)
    };
    let good = |wide: f64| {
        let (half, xi, y) = sized(wide);
        let turned = seconds[0] * xi
            + seconds[1] * y
            + 0.5 * (thirds[0] * xi * xi + 2.0 * thirds[1] * xi * y + thirds[2] * y * y);
        half.x <= room.x && half.y <= room.y && turned <= 0.5 && thirds[3] * y <= 1.5 * bend
    };
    // The largest that is good: all that is asked for asks more of a larger one.
    let most = room.x * slopes.x.abs() + room.y * slopes.y.abs();
    let (mut wide, mut out) = (least.norm(), most);
    if most <= wide || !good(wide) {
        return None;
    }
    if good(most) {
        wide = most;
    }
    while wide < out {
        let mid = 0.5 * (wide + out);
        if mid <= wide || mid >= out {
            break;
        }
        if good(mid) { wide = mid } else { out = mid }
    }
    let (half, xi, y) = sized(wide);
    let unit = wide * own.x.abs().max(own.y.abs());
    let near = |half: bool| Near {
        unit,
        turn: n.y.atan2(n.x),
        slopes,
        ways: ways.get(),
        wide,
        half,
    };
    Some(Found {
        kinds: [false, true].map(near),
        half,
        most: Vec2::new((PI + xi / wide) * unit, y),
    })
}

/// A grazing sheet's form, the part of `(τ, x)` it serves in where that is not all, and the box of its
/// parameters.
pub(super) type Chart = (ClosedForm, Option<Over>, (Vec2, Vec2));

/// The charts of the grazing set of a cylinder or a torus, whose face runs from `xs.0` to `xs.1` in the
/// place `x`, along a motion over which whole circles of it graze at instants apart: see the module's
/// words. None where none do, and an error where that is not told, or one has no such chart.
pub(super) fn charts(
    s: &Surface,
    out: f64,
    xs: (f64, f64),
    motion: &Motion,
) -> Result<Option<Vec<Chart>>> {
    let span = (0.0, 1.0);
    let found = match s {
        Surface::Cylinder(c) => funnel::circles(&Run::NONE, c, xs, motion, span)?,
        Surface::Torus(t) => funnel::meridians(&Run::NONE, t, xs, motion, span)?,
        _ => return Ok(None),
    };
    // Where that search does not end, none is known, and the charts by the instant and the place are
    // asked for more than they may be good for.
    let turns = funnel::turns(&Run::NONE, s, xs, motion, span).unwrap_or_default();
    let period = matches!(s, Surface::Torus(_))
        .then(|| s.u_period())
        .flatten()
        .filter(|p| (xs.1 - xs.0 - p).abs() <= tol::ANGULAR);
    let mut at: Vec<(Vec2, bool)> = (found.iter().map(|p| (Vec2::new(p[1], p[0]), true))).collect();
    // A pole is a place where `P` is least too; a near miss is one only with all the room there is.
    let all = Vec2::new(span.1 - span.0, xs.1 - xs.0);
    for p in turns {
        let p = Vec2::new(p[1], p[0]);
        if !at.iter().any(|a| a.0.dist(p) <= tol::ANGULAR) && beside(s, motion, p, all).is_some() {
            at.push((p, false));
        }
    }
    if at.is_empty() {
        return Ok(None);
    }
    let unproved = || {
        crate::Error::Unsupported(
            "a sweep along a motion whose velocity changes on the body, of a face a whole circle of \
             which grazes at an instant about which its grazing curves have no one chart"
                .into(),
        )
    };
    let poles: Vec<Vec2> = at.iter().filter(|p| p.1).map(|p| p.0).collect();
    let tiles = tiles(poles, period);
    let mut rooms: Vec<Room> = tiles.iter().map(|t| t.1).collect();
    let mut made: Vec<(Pole, usize, (Vec2, Vec2))> = Vec::new();
    for (k, &(p, tile)) in tiles.iter().enumerate() {
        let pole = about((s, out), motion, p).ok_or_else(unproved)?;
        // As far out as any place of the tile is.
        let of = |x: f64, end: f64| if x.is_finite() { x } else { end };
        let lo = Vec2::new(of(tile.lo.x, span.0), of(tile.lo.y, xs.0));
        let hi = Vec2::new(of(tile.hi.x, span.1), of(tile.hi.y, xs.1));
        let far = [lo, hi, Vec2::new(lo.x, hi.y), Vec2::new(hi.x, lo.y)];
        let far = far.iter().filter_map(|&q| pole.beside(q, Vec2::ZERO));
        let far = far.fold(0.0, |m: f64, q| m.max(q.x.abs()));
        made.push((pole, k, (Vec2::new(-far, 0.0), Vec2::new(far, TAU))));
    }
    let all: Vec<Vec2> = at.iter().map(|p| p.0).collect();
    for &(p, _) in at.iter().filter(|p| !p.1) {
        // As the tiles do, it comes no nearer another than midway, so that it holds none.
        let mut room = Vec2::new(span.1 - span.0, xs.1 - xs.0);
        for &q in all.iter().filter(|&&q| q != p) {
            // Those of one instant lie beside each other, others one after another.
            let d = q - p;
            if d.x.abs() <= tol::ANGULAR {
                let y = period.map_or(d.y.abs(), |p| (d.y - p * (d.y / p).round()).abs());
                room.y = room.y.min(y * 0.5);
            } else {
                room.x = room.x.min(d.x.abs() * 0.5);
            }
        }
        if let Some(p) = period {
            room.y = room.y.min(p * 0.5);
        }
        let Some(found) = beside(s, motion, p, room) else {
            continue;
        };
        for &near in &found.kinds {
            let pole = Pole {
                at: p,
                kind: Kind::Near(near),
            };
            made.push((pole, rooms.len(), (-found.most, found.most)));
        }
        rooms.push(Room {
            lo: p - found.half,
            hi: p + found.half,
            period,
            tile: false,
        });
    }
    if made.is_empty() {
        return Ok(None);
    }
    let rooms: Arc<[Room]> = rooms.into();
    // A chart about one pole that nothing parts serves all of the set.
    let parted = rooms.len() > 1
        || rooms
            .iter()
            .any(|r| !r.tile || r.own_sides().next().is_some());
    let over = |room: Option<usize>| {
        parted.then(|| Over {
            rooms: rooms.clone(),
            room,
        })
    };
    let mut charts: Vec<Chart> = Vec::new();
    if tiles.is_empty() {
        let forms = match s {
            Surface::Cylinder(_) => [false, true].map(|minus| ClosedForm::Across { minus }),
            _ => [false, true].map(|half| ClosedForm::Harmonic { half }),
        };
        let all = (Vec2::new(span.0, xs.0), Vec2::new(span.1, xs.1));
        charts.extend(forms.map(|form| (form, over(None), all)));
    }
    for (pole, k, range) in made {
        charts.push((ClosedForm::Round(pole), over(Some(k)), range));
    }
    Ok(Some(charts))
}

/// Each of the poles `at`, with what its chart serves in: the places nearer in instant to it than to any
/// other, and of poles of one instant those nearer in place, round the face by `period`.
fn tiles(mut at: Vec<Vec2>, period: Option<f64>) -> Vec<(Vec2, Room)> {
    at.sort_by(|a, b| a.x.total_cmp(&b.x));
    let bands: Vec<&mut [Vec2]> = at.chunk_by_mut(|a, b| b.x - a.x <= tol::ANGULAR).collect();
    let when: Vec<f64> = bands.iter().map(|b| b[0].x).collect();
    let mid = |a: Option<&f64>, b: Option<&f64>, none: f64| match (a, b) {
        (Some(a), Some(b)) => 0.5 * (a + b),
        _ => none,
    };
    let mut out = Vec::new();
    for (k, band) in bands.into_iter().enumerate() {
        band.sort_by(|a, b| a.y.total_cmp(&b.y));
        let before = k.checked_sub(1).and_then(|k| when.get(k));
        let from = mid(before, when.get(k), f64::NEG_INFINITY);
        let to = mid(when.get(k), when.get(k + 1), f64::INFINITY);
        let n = band.len();
        // The side between a pole and the one before it: before the first, the last a period back.
        let side = |i: usize| match (i, period) {
            (0, Some(p)) => 0.5 * (band[n - 1].y - p + band[0].y),
            (0, None) => f64::NEG_INFINITY,
            (i, Some(p)) if i == n => 0.5 * (band[n - 1].y + band[0].y + p),
            (i, None) if i == n => f64::INFINITY,
            (i, _) => 0.5 * (band[i - 1].y + band[i].y),
        };
        for (i, &p) in band.iter().enumerate() {
            let tile = Room {
                lo: Vec2::new(from, side(i)),
                hi: Vec2::new(to, side(i + 1)),
                period,
                tile: true,
            };
            out.push((p, tile));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    // Two poles of one instant round a face and one later: the later begins midway in the instants, and
    // the two part each other midway either way round.
    #[test]
    fn poles_part_a_face_midway() {
        let at = [(0.8, 1.0), (0.2, 5.0), (0.2, 1.0)].map(|p| Vec2::new(p.0, p.1));
        let tiles = tiles(at.to_vec(), Some(TAU));
        let across = 3.0 + 0.5 * TAU;
        let same = |a: f64, b: f64| assert!(a == b || (a - b).abs() <= 1e-12, "{a} and {b}");
        let told = [
            (at[2], (f64::NEG_INFINITY, across - TAU), (0.5, 3.0)),
            (at[1], (f64::NEG_INFINITY, 3.0), (0.5, across)),
            (
                at[0],
                (0.5, 1.0 - 0.5 * TAU),
                (f64::INFINITY, 1.0 + 0.5 * TAU),
            ),
        ];
        assert_eq!(tiles.len(), 3);
        for ((p, room), (at, lo, hi)) in tiles.iter().zip(told) {
            assert_eq!(*p, at);
            same(room.lo.x, lo.0);
            same(room.lo.y, lo.1);
            same(room.hi.x, hi.0);
            same(room.hi.y, hi.1);
        }
        let wraps: Vec<bool> = tiles.iter().map(|t| t.1.wraps()).collect();
        assert_eq!(wraps, [false, false, true]);
    }

    // `P = J·δ + (δx², δx·δy)` has `P/r` in closed form: both ways of reading it come to that, either side
    // of where the one gives over to the other, and at the pole.
    #[test]
    fn both_ways_to_read_the_quotient_come_to_one() {
        let mut whole = Whole {
            slopes: [Vec2::new(2.0, 0.5), Vec2::new(-0.25, 1.0)],
            back: [Vec2::ZERO; 2],
            left: Vec2::ZERO,
            near: 0.0,
        };
        let [t, x] = whole.slopes;
        let det = t.cross(x);
        whole.back = [Vec2::new(x.y, -t.y) / det, Vec2::new(-x.x, t.x) / det];
        let p = |tau: Jet, y: Jet| {
            let (a, b) = (tau * t.x + y * x.x, tau * t.y + y * x.y);
            Some((a + tau * tau, b + tau * y))
        };
        for r in [0.0, 1e-4, -1e-4, 0.3] {
            for phi in [0.1, 2.0, 4.0] {
                let q = Vec2::new(r, phi);
                let e = (-Jet::var(1, phi).sin(), Jet::var(1, phi).cos());
                let (tau, y) = whole.way(e);
                let r1 = Jet::var(0, r);
                let told = (e.0 + r1 * tau * tau, e.1 + r1 * tau * y);
                for near in [0.0, 1.0] {
                    if r == 0.0 && near == 0.0 {
                        continue;
                    }
                    whole.near = near;
                    let got = whole.over_r(&p, q).unwrap();
                    // What the quotient leaves at a ten-thousandth, by the order of the slope.
                    for (d, least) in [([0, 0, 0], 1e-11), ([0, 1, 0], 1e-11), ([1, 0, 0], 1e-7)] {
                        let off = (got.0.d(d) - told.0.d(d)).hypot(got.1.d(d) - told.1.d(d));
                        assert!(off <= least, "{q:?} {near} {d:?} {off:e}");
                    }
                }
            }
        }
    }
}
