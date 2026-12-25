//! The top of a point's depth along the motion, climbed by the depth's own slope.
//!
//! The signed distance of a point `q` of the body's frame rises along the way from its nearest
//! body point, at the rate one. A world point `p` moves through that frame against the velocity
//! `v` the body has at `p`, so with `u` that way carried out to the world the depth of `p` changes
//! along `τ` at `−u·v`: each read of the depth gives its slope too. Between a read that rises and
//! a later one that falls there is a top, and the cubic that takes both depths and both slopes
//! tells where, closing in on a smooth top in a few reads.
//!
//! At a smooth top of a point off the wall, its nearest body point is itself a point of the
//! envelope: `u` is square to the velocity at `p`, and the velocity at the nearest point differs
//! from it by a turn about some axis of a vector along `u`, which is square to `u`. So the point
//! carried out to the world by the top's instant lies on the sheet its face or edge sweeps.

use super::{Carve, Run};
use crate::{
    math::{Point3, Vec3},
    sweep::solid::trim::{Foot, Part},
    topo::FaceId,
};

/// A read of a point's depth at an instant.
#[derive(Clone, Copy, Debug)]
pub(super) struct At {
    pub t: f64,
    pub f: f64,
    /// The depth's slope along `τ`.
    pub slope: Option<f64>,
    /// At a top where the depth turns over at a corner between two faces' distances: the faces.
    pub tie: Option<[FaceId; 2]>,
    pub foot: Option<Foot>,
    /// The way the depth rises in the world, of length one.
    pub up: Option<Vec3>,
}

/// A top of a cell's center's depth: the bracket it was looked for in first, its share of the run
/// of instants the bracket lies in, that run, and the top found.
#[derive(Clone, Copy, Debug)]
pub(super) struct Live {
    pub bracket: (f64, f64),
    pub share: (f64, f64),
    pub run: (f64, f64),
    pub top: At,
}

/// Where two parabolas meet in a stretch `w` long: one through `f` at its start with the slope `k`
/// and the bend `c`, the other through `g` at its end with the slope `l` and the bend `d`. Without
/// bends the lines.
fn meeting(w: f64, (f, k, c): (f64, f64, f64), (g, l, d): (f64, f64, f64)) -> f64 {
    let (a, b) = (0.5 * (c - d), k - l + d * w);
    let e = f - g + l * w - 0.5 * d * w * w;
    let root = b * b - 4.0 * a * e;
    if b > 0.0 && root >= 0.0 {
        -2.0 * e / (b + root.sqrt())
    } else {
        (g - f - l * w) / (k - l)
    }
}

/// Where the cubic with the depths `f`, `g` and the slopes `k`, `l` at the ends of a stretch `w`
/// long has its top inside it, and how high.
fn hump(w: f64, (f, k): (f64, f64), (g, l): (f64, f64)) -> Option<(f64, f64)> {
    let mean = (g - f) / w;
    let (c, d) = (
        (3.0 * mean - 2.0 * k - l) / w,
        (k + l - 2.0 * mean) / (w * w),
    );
    // Where `k + 2cx + 3dx²` is nothing and falls.
    let root = c * c - 3.0 * d * k;
    let x = k / (root.max(0.0).sqrt() - c);
    (root >= 0.0 && x > 0.0 && x < w).then_some((x, f + x * (k + x * (c + x * d))))
}

/// Whether the depth has a top between two reads `(f, k)` and `(g, l)` of it, each with its slope
/// where that is told: it has where it rises from the first and either falls to the second or is no
/// higher there, and the other way about, whatever it does between.
pub(super) fn turns((f, k): (f64, Option<f64>), (g, l): (f64, Option<f64>)) -> bool {
    let (rises, falls) = (k.is_some_and(|k| k > 0.0), l.is_some_and(|l| l < 0.0));
    rises && (falls || g <= f) || falls && f <= g
}

impl Carve<'_> {
    /// The exact depth of `p` at `t` with its slope, within `radius` of zero; farther off a bound
    /// alone, as [`Carve::exact`] gives.
    pub(super) fn at(&self, p: Point3, t: f64, radius: f64) -> At {
        self.reads.set(self.reads.get() + 1);
        let (pose, twist) = self.rate(t);
        let (f, foot) = self.parts.foot_within(pose.inverse().point(p), radius);
        let up = foot.and_then(|x| x.up).map(|u| pose.vector(u));
        At {
            t,
            f,
            foot,
            up,
            slope: up.map(|u| -u.dot(twist.at(p))),
            tie: None,
        }
    }

    /// How closely a top's instant is searched for: the instants a point of speed `s` takes to
    /// move a quarter of `tol::LINEAR` (see [`Carve::top`]).
    pub(super) fn close(&self, s: f64) -> f64 {
        if s > 0.0 {
            0.25 * self.slide_tol.get() / s
        } else {
            f64::INFINITY
        }
    }

    /// A top of the depth of `p` in the run `(a, b)`, `s` the point's speed, climbed to from the
    /// instant `from`: up the slope to `x0` or `x1`, and past it by strides that double while the
    /// depth still rises there. A read that rises and a later one that falls bracket a top, and
    /// each read between, where the cubic through the two has its top, takes the place of the one
    /// that slopes as it does, until they stand within [`Carve::close`] of each other. Where the
    /// two are on the solid's inside with different faces nearest, the depth is the lesser of two
    /// distances and may turn over at a corner, where the parabolas along the two sides meet.
    ///
    /// A step from the end of the bracket the guess is nearer goes [`Carve::close`] or more, and no
    /// farther than the middle. Where one falls short of the top and the next guess is not half as
    /// far, how far the top is may be anything from that step to the whole bracket: the next step
    /// is the mean of the two by their ratio. So one falls past the top soon, and the bracket
    /// closes to it. Where a slope is not told or the reads show more tops than one, golden section
    /// takes over ([`Carve::search`]).
    pub(super) fn climb(
        &self,
        p: Point3,
        s: f64,
        from: f64,
        (x0, x1): (f64, f64),
        (a, b): (f64, f64),
        radius: f64,
    ) -> At {
        let close = self.close(s);
        let (mut lo, mut hi): (Option<At>, Option<At>) = (None, None);
        let mut stride = x1 - x0;
        let mut next = from;
        // Whether the last read took the rising end's place, how far off the last guess put the top
        // from the nearer end, and how long the step was.
        let (mut side, mut last, mut step) = (true, f64::INFINITY, 0.0);
        // The bend of the depth on each side, by the last two reads there with one part nearest.
        let mut bends = [0.0; 2];
        // Whether the corner the slopes' lines meet at was read and found smooth.
        let mut smooth = false;
        let mut met: Option<(f64, f64)> = None;
        // Whether a stride was found to have passed over a top.
        let mut passed = false;
        loop {
            let m = self.at(p, next, radius);
            let far = |end: &Option<At>| end.is_none_or(|x| x.slope.is_none());
            let rises = match m.slope {
                Some(0.0) => return m,
                Some(k) => Some(k > 0.0),
                // Too far off to tell: down the slope of the one end that is not.
                None if m.foot.is_some() => None,
                None if !far(&lo) && far(&hi) => Some(false),
                None if !far(&hi) && far(&lo) => Some(true),
                None => None,
            };
            let single = lo.is_none() || hi.is_none();
            let place = match rises {
                Some(true) => &mut lo,
                _ => &mut hi,
            };
            // Both this read and the one before it on the same side slope toward what is past them:
            // where the cubic between them has a top higher than either, that is climbed instead.
            if let (Some(x), false, true) = (*place, passed, single)
                && let (Some(k), Some(j)) = (x.slope, m.slope)
            {
                let way = (m.t - x.t).signum();
                let top = hump((m.t - x.t).abs(), (x.f, way * k), (m.f, way * j));
                if let Some((d, f)) = top
                    && f > m.f.max(x.f)
                {
                    passed = true;
                    next = x.t + way * d;
                    continue;
                }
            }
            // Lower than the read it stands in for, it has a top on its other side too.
            let under = place.is_some_and(|x| x.slope.is_some() && m.f < x.f);
            if rises.is_none() || under {
                let l = lo.map_or(x0.min(next), |x| x.t);
                let h = hi.map_or(x1.max(next), |x| x.t);
                return self.search(p, s, (l, h), (a, b), radius);
            }
            if let (Some((k, l)), Some(x)) = (met.take(), m.slope) {
                // At a corner the slope is one side's or the other's, not what lies between.
                smooth = (x - k).abs().min((x - l).abs()) > (x - 0.5 * (k + l)).abs();
            }
            let part = |x: &At| x.foot.map(|x| x.part);
            bends[usize::from(rises != Some(true))] = match place.filter(|x| part(x) == part(&m)) {
                Some(At { t, slope, .. }) => {
                    slope.zip(m.slope).map_or(0.0, |(k, l)| (l - k) / (m.t - t))
                }
                None => 0.0,
            };
            *place = Some(m);
            let turned = std::mem::replace(&mut side, rises == Some(true)) != side;
            let (l, h) = match (lo, hi) {
                (Some(l), None) if l.t >= b => return l,
                (Some(l), None) => {
                    if l.t >= x1 {
                        stride *= 2.0;
                    }
                    next = if l.t < x1 { x1 } else { l.t + stride }.min(b);
                    continue;
                }
                (None, Some(h)) if h.t <= a => return h,
                (None, Some(h)) => {
                    if h.t <= x0 {
                        stride *= 2.0;
                    }
                    next = if h.t > x0 { x0 } else { h.t - stride }.max(a);
                    continue;
                }
                (Some(l), Some(h)) => (l, h),
                (None, None) => return m,
            };
            let w = h.t - l.t;
            // Inside the solid, with different faces nearest on the two sides.
            let faces = match (l.foot.map(|x| x.part), h.foot.map(|x| x.part)) {
                (Some(Part::Face(f)), Some(Part::Face(g))) if f != g && l.f + h.f > 0.0 => {
                    Some([f, g])
                }
                _ => None,
            };
            let higher = || At {
                tie: faces,
                ..if l.f >= h.f { l } else { h }
            };
            if w <= close {
                return higher();
            }
            let guess = match (l.slope, h.slope) {
                (Some(k), Some(j)) if faces.is_some() && !smooth => {
                    met = Some((k, j));
                    Some(meeting(w, (l.f, k, bends[0]), (h.f, j, bends[1])))
                }
                (Some(k), Some(j)) => hump(w, (l.f, k), (h.f, j)).map(|x| x.0),
                _ => None,
            };
            let x = guess.map_or(0.5 * w, |x| x.clamp(0.0, w));
            let left = 2.0 * x < w;
            let off = if left { x } else { w - x }.max(close);
            let short = left == side && !turned && 2.0 * off > last;
            step = if short { (step * w).sqrt() } else { off }.min(0.5 * w);
            last = off;
            next = if left { l.t + step } else { h.t - step };
            if !(next > l.t && next < h.t) {
                // The two ends meet in rounding.
                return higher();
            }
        }
    }

    /// [`Carve::climb`] by golden section, which asks no slope: over the bracket `(x0, x1)`, moved
    /// on toward the run's end while the search ends at the end of it on that side.
    pub(super) fn search(
        &self,
        p: Point3,
        s: f64,
        (mut x0, mut x1): (f64, f64),
        (a, b): (f64, f64),
        radius: f64,
    ) -> At {
        let near = if s > 0.0 {
            self.slide_tol.get() / s
        } else {
            0.0
        };
        let mut w = x1 - x0;
        // The way the bracket moves, once chosen: it never turns back.
        let mut way = 0;
        loop {
            let (_, t) = self.top(p, s, x0, x1, Some(radius));
            // Each move doubles the width, so a bracket found narrow reaches the run's end in a
            // few.
            w *= 2.0;
            if way <= 0 && t - x0 <= near && x0 > a {
                way = -1;
                (x0, x1) = ((x0 - w).max(a), x0);
            } else if way >= 0 && x1 - t <= near && x1 < b {
                way = 1;
                (x0, x1) = (x1, (x1 + w).min(b));
            } else {
                return self.at(p, t, radius);
            }
        }
    }

    /// The reach of `p` over `live`, and its instant.
    ///
    /// A top changes no faster than the point moves: one that `p`, `moved` from the center, is too
    /// near the center to raise over the most found is not climbed.
    pub(super) fn reach(&self, p: Point3, moved: f64, live: &[Live], radius: f64) -> Option<At> {
        let s = self.speed(p);
        let mut best: Option<At> = None;
        for x in live {
            if best.is_some_and(|b| x.top.f + moved <= b.f) {
                continue;
            }
            let found = self.climb(p, s, x.top.t, x.bracket, x.run, radius);
            if best.is_none_or(|b| found.f > b.f) {
                best = Some(found);
            }
        }
        best
    }

    /// Whether the body's point `at` on its `part` is a wall point where it stands at the instant
    /// `t`, `p` in the world, as far as the tops `live` tell; else a top of the depth of `p` over
    /// the slide's tolerance. `moved` is how far `p` lies from the center they were found at.
    ///
    /// The depth of `p` is nothing at `t`. Beside a face it starts out from there as the face's
    /// own height does, and beside an edge as the lesser of its two faces' or, where the body is
    /// concave along it (`hollow`), the greater. On each side of `t` the depth is read at the end
    /// of the bracket the top was found in, and the cubic between the two tells whether it rises
    /// over the tolerance on the way; where it does it is climbed. The other tops are climbed
    /// where they could have risen so far.
    ///
    /// The tops are the center's, and `p` may have one where the center has none. So the depth of `p`
    /// is read too at the instants of `runs` the center's was, but between two where the center's
    /// reads and the speed leave no room for `p` to come so high, and climbed from a read over the
    /// tolerance and wherever two of them prove a top between ([`turns`]).
    pub(super) fn stands(
        &self,
        (p, moved): (Point3, f64),
        t: f64,
        (at, part, hollow): (Point3, Part, bool),
        (live, runs): (&[Live], &[Run]),
        radius: f64,
    ) -> Option<At> {
        let s = self.speed(p);
        let eps = self.slide_tol.get();
        let (pose, twist) = self.rate(t);
        let v = pose.inverse().vector(twist.at(p));
        // How fast each face beside it lets the point in as the instants go on.
        let rates: Vec<f64> = (self.parts.inward(part, at).iter())
            .map(|u| -u.dot(v))
            .collect();
        let start = |way: f64| {
            let each = rates.iter().map(|k| way * k);
            way * if hollow {
                each.fold(f64::NEG_INFINITY, f64::max)
            } else {
                each.fold(f64::INFINITY, f64::min)
            }
        };
        for x in live {
            let (a, b) = x.run;
            if t < x.share.0 || t > x.share.1 {
                if x.top.f + moved > eps {
                    let found = self.climb(p, s, x.top.t, x.bracket, x.run, radius);
                    if found.f > eps {
                        return Some(found);
                    }
                }
                continue;
            }
            let w = x.bracket.1 - x.bracket.0;
            for way in [-1.0, 1.0] {
                let end = if way < 0.0 {
                    let end = Some(x.bracket.0).filter(|&e| e < t);
                    end.unwrap_or((t - w).max(a))
                } else {
                    let end = Some(x.bracket.1).filter(|&e| e > t);
                    end.unwrap_or((t + w).min(b))
                };
                let mut gap = (end - t).abs();
                while gap > self.close(s) {
                    let e = self.at(p, t + way * gap, radius);
                    if e.f > eps {
                        return Some(self.climb(p, s, e.t, x.bracket, x.run, radius));
                    }
                    let Some(k) = e.slope else {
                        // Too far off to tell the way it rises from there, or at an edge.
                        gap *= 0.5;
                        continue;
                    };
                    if way * k > 0.0 {
                        // Rising away from `t`: there is another top that way.
                        let found = self.climb(p, s, e.t, x.bracket, x.run, radius);
                        if found.f > eps {
                            return Some(found);
                        }
                    }
                    // Toward `t` from the end read.
                    if let Some((d, f)) = hump(gap, (e.f, -way * k), (0.0, -way * start(way)))
                        && f > eps
                    {
                        let ends = (t.min(e.t), t.max(e.t));
                        let found = self.climb(p, s, e.t - way * d, ends, ends, radius);
                        if found.f > eps {
                            return Some(found);
                        }
                    }
                    break;
                }
            }
        }
        for run in runs {
            let mut last: Option<At> = None;
            for w in run.reads.windows(2) {
                let ((x, f), (y, g)) = (w[0], w[1]);
                if 0.5 * (f + g + s * (y - x)) + moved <= eps {
                    last = None;
                    continue;
                }
                let e = last.unwrap_or_else(|| self.at(p, x, radius));
                let h = self.at(p, y, radius);
                last = Some(h);
                let over = [e, h].into_iter().find(|m| m.f > eps);
                // Beside `t` the depth is nothing there and was looked at above.
                let holds = x <= t && t <= y;
                if over.is_some() || !holds && turns((e.f, e.slope), (h.f, h.slope)) {
                    let from = over.unwrap_or(if e.f >= h.f { e } else { h });
                    let found = self.climb(p, s, from.t, (x, y), (run.a, run.b), radius);
                    if found.f > eps {
                        return Some(found);
                    }
                }
            }
        }
        None
    }
}
