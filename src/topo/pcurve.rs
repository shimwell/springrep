use std::f64::consts::TAU;

use crate::{
    geom::{BSpline, Curve, FirstForm, QUARTERS, Surface},
    math::{Point3, Vec2, Vec3},
    numeric::solve2,
    tol,
};

/// Where a coedge runs in its face's parameter plane, as a function of its edge's parameter `t`.
#[derive(Clone, Debug, PartialEq)]
pub enum PCurve {
    /// `origin + t·dir`: every edge a sweep makes along or across its surface's parameter lines.
    Affine { origin: Vec2, dir: Vec2 },
    /// The edge's point projected onto the surface. A periodic parameter continues from `seed`,
    /// the coedge's parameters where it starts, so a seam's two coedges stay apart. Where the edge
    /// meets a pole, `u` is the one its direction there leaves the pole by.
    Projected { seed: Vec2 },
    /// `uv` read off a B-spline in `t` whose control points lie in the plane `z = 0`: a curve
    /// whose parameters are known along it, as a swept sheet's own, where projection lands on
    /// the wrong foot because the surface's map is nearly singular.
    Spline { uv: BSpline },
}

impl PCurve {
    /// The pcurve with its parameter plane mapped by `f`, an affine map.
    pub(crate) fn mapped(&self, f: &dyn Fn(Vec2) -> Vec2) -> PCurve {
        match self {
            PCurve::Affine { origin, dir } => PCurve::Affine {
                origin: f(*origin),
                dir: f(*origin + *dir) - f(*origin),
            },
            PCurve::Projected { seed } => PCurve::Projected { seed: f(*seed) },
            PCurve::Spline { uv } => PCurve::Spline {
                uv: map_spline(uv, f),
            },
        }
    }
}

/// `s` with its control points mapped by `f`, an affine map of the parameter plane, which a
/// B-spline follows exactly.
pub(crate) fn map_spline(s: &BSpline, f: &dyn Fn(Vec2) -> Vec2) -> BSpline {
    let ctrl = s
        .control_points()
        .iter()
        .map(|p| {
            let q = f(Vec2::new(p.x, p.y));
            Vec3::new(q.x, q.y, 0.0)
        })
        .collect();
    BSpline::new(s.degree(), s.knots().to_vec(), ctrl).expect("the same knots and degree")
}

/// `s` in the parameter `k·t`, for an edge whose parameter is scaled by `k > 0`.
pub(crate) fn stretch_spline(s: &BSpline, k: f64) -> BSpline {
    let knots = s.knots().iter().map(|x| x * k).collect();
    BSpline::new(s.degree(), knots, s.control_points().to_vec()).expect("knots scaled by k > 0")
}

/// The parameter-plane point of a [`PCurve::Spline`]'s spline at `t`.
pub(crate) fn spline_uv(s: &BSpline, t: f64) -> Vec2 {
    let p = s.eval(t);
    Vec2::new(p.x, p.y)
}

/// The rate of a [`PCurve::Spline`]'s spline at `t`.
pub(crate) fn spline_rate(s: &BSpline, t: f64) -> Vec2 {
    let d = s.eval_ders(t, 1)[1];
    Vec2::new(d.x, d.y)
}

/// How far a spline pcurve's point may lie from its curve's.
pub(crate) const SPLINE_FIT: f64 = tol::LINEAR / 4.0;

/// The fewest steps [`fit_spline`] starts from: where it is given fewer points it guesses between.
pub(crate) const LEAST: usize = 32;

/// The most steps [`down_to`] and [`settle_beside_fold`] take to a place on a surface: a fail-safe; each
/// brings the point nearer, and a place not near enough by then is none, and nothing is drawn through it.
const STEPS: usize = 64;

/// The cubic B-spline in `t` through `pts`, parameter-plane points of `s` along `curve` from
/// `range.0` to `range.1`, each at the parameter of `curve` its point is nearest, so that `s` at
/// the spline's point lies within [`SPLINE_FIT`] of `curve` all along. Each span whose middle
/// strays further gets a point there, its parameters moved from the spline's by the least change
/// that brings it onto the curve, so along a direction the map nearly drops it stays put (Nocedal
/// and Wright 2006, ch. 10). `None` where no such spline is found.
pub(crate) fn fit_spline(
    s: &Surface,
    curve: &Curve,
    range: (f64, f64),
    pts: &[Vec2],
) -> Option<BSpline> {
    fit_spline_beside(s, curve, range, pts, 0.0)
}

/// [`fit_spline`] of a curve that may itself stand up to `aside` off the surface, as a body's edge
/// does by what it was made to within: the spline's point then lies within [`SPLINE_FIT`] of the
/// curve's foot on `s`. A point the spline is held to may miss the curve by as much along it: a corner,
/// which other surfaces place too, or one where the map drops in rank. Beside such a point the spline
/// misses by what it does and [`SPLINE_FIT`] more, however short the span.
///
/// Where the place given of an end misses the curve's there by more than [`SPLINE_FIT`], the places between
/// are held to no more than that either ([`Near`]).
pub(crate) fn fit_spline_beside(
    s: &Surface,
    curve: &Curve,
    range: (f64, f64),
    pts: &[Vec2],
    aside: f64,
) -> Option<BSpline> {
    fit_spline_in(s, curve, range, pts, aside, None)
}

/// The least and the most of a surface's two parameters.
pub(crate) type Extent = (Vec2, Vec2);

/// The parameters a spline surface is a surface over, one that comes round being so over all of it:
/// `None` for any other surface.
pub(crate) fn extent(s: &Surface) -> Option<Extent> {
    let Surface::Nurbs(n) = s else { return None };
    let side = |(lo, hi): (f64, f64), period: Option<f64>| match period {
        Some(_) => (f64::NEG_INFINITY, f64::INFINITY),
        None => (lo, hi),
    };
    let (u, v) = n.domain();
    let (u, v) = (side(u, s.u_period()), side(v, s.v_period()));
    Some((Vec2::new(u.0, v.0), Vec2::new(u.1, v.1)))
}

/// `q`, or the nearest to it of `within`.
fn brought(q: Vec2, (lo, hi): Extent) -> Vec2 {
    Vec2::new(q.x.clamp(lo.x, hi.x), q.y.clamp(lo.y, hi.y))
}

/// [`fit_spline_beside`] whose spline runs `within` these parameters all along, as its control points
/// do, in whose hull it lies: past a spline surface's own there is no surface. A point of it past them
/// is brought to their side where that leaves it within [`SPLINE_FIT`] of the curve's foot. `None` where
/// the curve itself leaves them by more, too.
pub(crate) fn fit_spline_within(
    s: &Surface,
    curve: &Curve,
    range: (f64, f64),
    pts: &[Vec2],
    aside: f64,
    within: Extent,
) -> Option<BSpline> {
    fit_spline_in(s, curve, range, pts, aside, Some(within))
}

/// [`fit_spline_beside`], or with `within` [`fit_spline_within`].
fn fit_spline_in(
    s: &Surface,
    curve: &Curve,
    range: (f64, f64),
    pts: &[Vec2],
    aside: f64,
    within: Option<Extent>,
) -> Option<BSpline> {
    let (lo, hi) = range;
    if pts.len() < 2 || hi <= lo {
        return None;
    }
    // A link of few points (a straight one, along a line of the plane) gets points between them,
    // each at the parameter its share of the chords in space gives as a first guess.
    let per = LEAST.div_ceil(pts.len() - 1).max(1);
    let mut dense = Vec::with_capacity((pts.len() - 1) * per + 1);
    for w in pts.windows(2) {
        for j in 0..per {
            dense.push(w[0].lerp(w[1], j as f64 / per as f64));
        }
    }
    dense.push(pts[pts.len() - 1]);
    let at: Vec<Point3> = dense.iter().map(|q| s.eval(q.x, q.y)).collect();
    let mut along = vec![0.0];
    for w in at.windows(2) {
        along.push(along[along.len() - 1] + w[0].dist(w[1]));
    }
    let total = along[along.len() - 1].max(1e-300);
    // Points all on one parameter line keep to it: there the pcurve is that line exactly. A
    // point worked out by another sum than the first may differ from it by the rounding of one.
    let same = |a: f64, b: f64| (a - b).abs() <= 2.0 * f64::EPSILON * a.abs().max(b.abs());
    let held = if pts.iter().all(|q| same(q.x, pts[0].x)) {
        Some(true)
    } else if pts.iter().all(|q| same(q.y, pts[0].y)) {
        Some(false)
    } else {
        None
    };
    let mut ts = vec![lo];
    let mut uvs = vec![pts[0]];
    let spacing = (hi - lo) * 1e-9;
    let miss = |q: Vec2, t: f64| s.eval(q.x, q.y).dist(curve.eval(t));
    let ends = miss(pts[0], lo).max(miss(pts[pts.len() - 1], hi));
    let near = Near {
        held,
        aside,
        ends: if ends > SPLINE_FIT {
            ends.min(aside)
        } else {
            0.0
        },
    };
    for (k, q) in dense.iter().enumerate().take(dense.len() - 1).skip(1) {
        let prev = *ts.last().expect("starts at lo");
        let guess = lo + (hi - lo) * along[k] / total;
        let t = nearest_param(curve, at[k], guess.max(prev), (prev, hi));
        if t <= prev + spacing || t >= hi - spacing {
            continue;
        }
        let p = curve.eval(t);
        if let Some(q) = near
            .place(s, p, *q, near.ends)
            .and_then(|q| held_in(s, p, q, aside, within))
        {
            ts.push(t);
            uvs.push(q);
        }
    }
    ts.push(hi);
    uvs.push(pts[pts.len() - 1]);
    let points = (ts.clone(), uvs.clone());
    let made = fit_halving(s, curve, points, (near, within), false);
    if made.is_some() || aside <= 0.0 || held.is_some() {
        return made;
    }
    fit_halving(s, curve, (ts, uvs), (near, within), true)
}

/// How a place on a surface is found for a point of a curve drawn there.
///
/// It is the point's foot, but where the curve is drawn from or to a place that is not one. A corner that
/// two curves come to, each brought there from its own way, may stand off the surface, and its place is
/// then one near where both came, no farther from it than an edge may stand off a face. Where the surface
/// all but drops in rank the foot of the same corner is far from there, or there is none: across the way
/// its two slopes run, a place moves by the miss over the sine of their angle to make the miss good. Drawn
/// through the feet of the points between, the curve would run away from its own end's place and come back
/// to it over the last step, across itself where a side of the surface or a fold keeps the feet from going
/// on. So the points between are asked for no more than the ends give: a place that misses by no more
/// stays, and another is brought there the steepest way, which keeps to the way the slopes run. Of a point
/// put in between two others no more is asked than those give, by the mean of what the two miss by: the
/// spline it is looked for from may stray, and is not to be left where it does.
#[derive(Clone, Copy)]
struct Near {
    /// As [`settle`] has it.
    held: Option<bool>,
    /// How far the curve may stand off the surface.
    aside: f64,
    /// What the ends' places miss by, where that is more than the fit leaves; else nothing.
    ends: f64,
}

impl Near {
    /// The place for `p` looked for from `q`, which is to miss by no more than `most` where the ends' miss.
    fn place(&self, s: &Surface, p: Point3, q: Vec2, most: f64) -> Option<Vec2> {
        let brought = || match self.held {
            None => down_to(s, p, q, most),
            Some(_) => (s.eval(q.x, q.y).dist(p) <= most).then_some(q),
        };
        let near = (self.ends > 0.0).then(brought).flatten();
        near.or_else(|| settle(s, p, q, self.held, self.aside))
    }
}

/// The foot `q` of `p` on `s`, or where it is past `within` the place at their side the nearest the
/// point there, along the side: `None` where that is more than [`SPLINE_FIT`] off.
fn held_in(s: &Surface, p: Point3, q: Vec2, aside: f64, within: Option<Extent>) -> Option<Vec2> {
    let Some(within) = within else { return Some(q) };
    let to = brought(q, within);
    if to == q {
        return Some(q);
    }
    let foot = s.eval(q.x, q.y);
    let near = |q: &Vec2| s.eval(q.x, q.y).dist(foot) <= SPLINE_FIT;
    let along = || {
        let side = if to.x != q.x { Some(true) } else { Some(false) };
        settle(s, p, to, side, aside).map(|q| brought(q, within))
    };
    Some(to).filter(near).or_else(along).filter(near)
}

/// The spline of [`fit_spline_beside`] through these points, with more put in where it misses, each at
/// the curve's foot. An end may be the place of a corner across a fold from the curve's foot there: the
/// surface keeps to the corner all the way between the two along a line that bends, and leaves it along
/// a straight one, and the feet all lie at one end of that. With `across`, a point put in where they do is
/// the first place come to from the spline that misses by no more than `aside`. `near` tells how a place is
/// found, and `within` what [`fit_spline_within`] keeps to.
fn fit_halving(
    s: &Surface,
    curve: &Curve,
    (mut ts, mut uvs): (Vec<f64>, Vec<Vec2>),
    (near, within): (Near, Option<Extent>),
    across: bool,
) -> Option<BSpline> {
    let Near { held, aside, .. } = near;
    let spacing = (ts[ts.len() - 1] - ts[0]) * 1e-9;
    // Each round halves the spans that miss, none below `spacing`, a thousand-millionth of the
    // range: thirty halvings reach it. A curve leaving a line where the surface folds has an
    // image that leaves it as a square root, which the spans close on by halving toward it.
    for _ in 0..=30 {
        let at: Vec<Vec3> = uvs.iter().map(|q| Vec3::new(q.x, q.y, 0.0)).collect();
        let mut spline = BSpline::interpolate_at(&at, &ts).ok()?;
        // Whether it was brought in, and passes its own points by, too.
        let mut moved = false;
        if let Some(within) = within {
            let out = |p: &Vec3| {
                let q = Vec2::new(p.x, p.y);
                brought(q, within) != q
            };
            if spline.control_points().iter().any(out) {
                moved = true;
                spline = map_spline(&spline, &|q| brought(q, within));
            }
        }
        let mut next_t = vec![ts[0]];
        let mut next_uv = vec![uvs[0]];
        let mut fits = true;
        let off = |i: usize| s.eval(uvs[i].x, uvs[i].y).dist(curve.eval(ts[i]));
        for i in 0..ts.len() - 1 {
            // What the points the span runs between miss by.
            let held_off = if aside > 0.0 {
                off(i).max(off(i + 1)).min(aside)
            } else {
                0.0
            };
            let places = match moved {
                true => &QUARTERS[..],
                false => &QUARTERS[1..4],
            };
            for &f in places {
                let t = ts[i] + (ts[i + 1] - ts[i]) * f;
                let uv = spline_uv(&spline, t);
                let p = curve.eval(t);
                let at = s.eval(uv.x, uv.y);
                if at.dist(p) <= SPLINE_FIT + held_off
                    || aside > 0.0
                        && settle(s, p, uv, held, aside)
                            .is_some_and(|q| at.dist(s.eval(q.x, q.y)) <= SPLINE_FIT)
                {
                    continue;
                }
                fits = false;
                let mid = 0.5 * (ts[i] + ts[i + 1]);
                if mid > ts[i] + spacing && mid < ts[i + 1] - spacing {
                    let guess = spline_uv(&spline, mid);
                    next_t.push(mid);
                    let on = curve.eval(mid);
                    let own = near.place(s, on, guess, 0.5 * (off(i) + off(i + 1)));
                    // Nearer an end of the span than what it was looked for from: the feet jump.
                    let jumps = own.is_none_or(|q| {
                        let to = |x: Vec2| (q - x).norm();
                        to(uvs[i]).min(to(uvs[i + 1])) < to(guess)
                    });
                    let first = (across && jumps).then(|| down_to(s, on, guess, aside));
                    let found = first.flatten().or(own).or_else(|| {
                        let free = aside > 0.0 && held.is_none();
                        free.then(|| settle_beside_fold(s, on, guess, aside))?
                    });
                    next_uv.push(held_in(s, on, found?, aside, within)?);
                }
                break;
            }
            next_t.push(ts[i + 1]);
            next_uv.push(uvs[i + 1]);
        }
        if fits {
            return Some(spline);
        }
        if next_t.len() == ts.len() {
            return None;
        }
        (ts, uvs) = (next_t, next_uv);
    }
    None
}

/// The parameter of `curve` in `(lo, hi)` nearest `p`, by Newton steps from `guess`, or the
/// nearest over the range where those leave it.
fn nearest_param(curve: &Curve, p: Point3, guess: f64, (lo, hi): (f64, f64)) -> f64 {
    let mut t = guess.clamp(lo, hi);
    for _ in 0..32 {
        let (c, d, dd) = curve.d2(t);
        let r = c - p;
        let slope = d.dot(d) + r.dot(dd);
        if slope <= 0.0 {
            break;
        }
        let step = r.dot(d) / slope;
        t = (t - step).clamp(lo, hi);
        if step.abs() <= 1e-15 * (1.0 + t.abs()) {
            return t;
        }
    }
    if curve.eval(t).dist(p) <= SPLINE_FIT {
        t
    } else {
        curve.project(p, lo, hi)
    }
}

/// Parameters near `uv` where `s` reaches `p` to within [`SPLINE_FIT`], or `aside` where that is
/// more, settled to its foot on `s`
/// by damped Gauss–Newton steps (Nocedal and Wright 2006, ch. 10), each the least change that meets
/// the linearized map; with `held`, `u` (`Some(true)`) or `v` stays as it is.
fn settle(s: &Surface, p: Point3, mut uv: Vec2, held: Option<bool>, aside: f64) -> Option<Vec2> {
    let eps = 1e-14 * (1.0 + p.norm());
    for _ in 0..64 {
        let (on, su, sv) = s.d1(uv.x, uv.y);
        if (p - on).norm() <= eps {
            return Some(uv);
        }
        let r = p - on;
        let mut form = FirstForm::of(su, sv);
        let damp = 1e-10 * (form.uu + form.vv);
        (form.uu, form.vv) = (form.uu + damp, form.vv + damp);
        let (x, y) = match held {
            Some(true) => (0.0, sv.dot(r) / form.vv),
            Some(false) => (su.dot(r) / form.uu, 0.0),
            None => solve2(form.uu, form.uv, form.uv, form.vv, su.dot(r), sv.dot(r))?,
        };
        if !(x.is_finite() && y.is_finite()) {
            return None;
        }
        uv = Vec2::new(uv.x + x, uv.y + y);
        if (su * x + sv * y).norm() <= eps {
            break;
        }
    }
    let at = s.eval(uv.x, uv.y);
    (at.dist(p) <= SPLINE_FIT.max(aside)).then_some(uv)
}

/// The first place within `most` of `p` that steps down the steepest way from `uv` come to; `None` where
/// they come no nearer first.
fn down_to(s: &Surface, p: Point3, mut uv: Vec2, most: f64) -> Option<Vec2> {
    let mut last = f64::INFINITY;
    for _ in 0..STEPS {
        let (at, su, sv) = s.d1(uv.x, uv.y);
        let r = p - at;
        let far = r.norm();
        if far <= most {
            return Some(uv);
        }
        if far >= std::mem::replace(&mut last, far) {
            return None;
        }
        let down = Vec2::new(su.dot(r), sv.dot(r));
        let along = su * down.x + sv * down.y;
        uv = uv + down * (down.dot(down) / along.dot(along));
    }
    None
}

/// [`settle`] with no direction held, by steps without its damping, each halved until it brings the
/// point nearer. Where the map nearly drops in rank, as beside a fold, the damping is more than what the
/// steps' matrix keeps across the fold, and the damped ones all but stand still.
fn settle_beside_fold(s: &Surface, p: Point3, mut uv: Vec2, aside: f64) -> Option<Vec2> {
    let (mut at, mut su, mut sv) = s.d1(uv.x, uv.y);
    'steps: for _ in 0..STEPS {
        let r = p - at;
        let form = FirstForm::of(su, sv);
        let (x, y) = solve2(form.uu, form.uv, form.uv, form.vv, su.dot(r), sv.dot(r))?;
        let mut step = Vec2::new(x, y);
        while step.x.is_finite() && step.y.is_finite() && uv + step != uv {
            let to = uv + step;
            let next = s.d1(to.x, to.y);
            if next.0.dist(p) < r.norm() {
                (uv, (at, su, sv)) = (to, next);
                continue 'steps;
            }
            step = step * 0.5;
        }
        break;
    }
    (at.dist(p) <= SPLINE_FIT.max(aside)).then_some(uv)
}

/// The parameters of the point at `t` of `curve`, which lies on `s`, continued from `hint`; on a
/// spline from a point of the surface within the tolerance of it where the foot continued from
/// the hint misses it ([`NurbsSurface::onto`]).
pub(crate) fn project_on(s: &Surface, curve: &Curve, t: f64, toward: f64, hint: Vec2) -> Vec2 {
    let uv = project_continued(s, curve, t, toward, hint);
    let Surface::Nurbs(n) = s else {
        return uv;
    };
    match n.onto(curve.eval(t), uv, s.eval(uv.x, uv.y)) {
        Some(on) => project_continued(s, curve, t, toward, on),
        None => uv,
    }
}

/// `curve(t)` projected onto `s` near `hint`. At a pole, where every `u` is the same point, `u` is
/// the angle the curve leaves the pole at towards `toward`, a parameter beside `t`: the limit of
/// its neighbours' `u`, which every caller finds alike whatever its sampling.
fn project_continued(s: &Surface, curve: &Curve, t: f64, toward: f64, hint: Vec2) -> Vec2 {
    // A plane has no pole. Its derivatives are its frame's `x` and `y` at every `uv`, so where
    // both are longer than the tolerance, `pole_param` returns `None` at its first test, for `u`
    // and for `v` alike, and [`project_on_poles`] answers `project_near` itself. On a plane that is
    // `project` moved toward the hint, which moves nothing: a plane has no period, and its `u` is
    // the hint's only where its `x` is no longer than the tolerance. So `project` is returned,
    // without the curve's derivatives, the surface's, or the tests that cannot apply. A frame
    // whose axes are not that long (or not numbers) takes the general path.
    if let Surface::Plane(plane) = s
        && plane.frame.x.norm() > tol::LINEAR
        && plane.frame.y.norm() > tol::LINEAR
    {
        return s.project(curve.d2(t).0);
    }
    // Nor has a cylinder whose radius is not far below the tolerance: `pole_param` returns `None`
    // at its first test there too, at any `u` that is a number, and the answer is `project_near`'s,
    // found from the same point.
    if let Surface::Cylinder(c) = s
        && cylinder_derivatives_clear(&c.frame, c.radius)
    {
        let uv = s.project_near(curve.d2(t).0, hint);
        if uv.x.is_finite() {
            return uv;
        }
    }
    project_on_poles(s, curve, t, toward, hint)
}

/// Whether a cylinder's derivatives `su = radius·(y cos u − x sin u)` and `sv = z`, as the surface
/// works them out, are longer than the tolerance at every `u`, so that no line of it is a pole.
/// `sv` is `z` itself, whose length is measured as `pole_param` measures it. With `c` and `s` the
/// cosine and sine found for `u`, `|y c − x s|² = c²|y|² + s²|x|² − 2cs·x·y`, which is at least
/// `(c² + s²)(m − |x·y|)`, `m` the lesser of `|x|²` and `|y|²`, as `2|cs| ≤ c² + s²`; and `c² + s²`
/// is within a few units in the last place of 1 for any sine and cosine of a working maths
/// library, so certainly above ½. Rounding moves each part of `su` by a few `ε(|x| + |y|)·radius`
/// and its length by a few `ε` more (Higham, *Accuracy and Stability of Numerical Algorithms*,
/// 2nd ed., 2002, §3.1), which `1e-14·(|x| + |y|)` and the factor 2 on the tolerance cover. A
/// frame that is not numbers fails the test.
fn cylinder_derivatives_clear(f: &crate::math::Frame, radius: f64) -> bool {
    let (xx, yy) = (f.x.dot(f.x), f.y.dot(f.y));
    let spread = 0.5 * (xx.min(yy) - f.x.dot(f.y).abs());
    let least = radius.abs() * (spread.max(0.0).sqrt() - 1e-14 * (xx.sqrt() + yy.sqrt()));
    least > 2.0 * tol::LINEAR && f.z.norm() > tol::LINEAR
}

/// [`project_on`] on any surface, with the pole tests asked.
fn project_on_poles(s: &Surface, curve: &Curve, t: f64, toward: f64, hint: Vec2) -> Vec2 {
    let (p, dp, ddp) = curve.d2(t);
    let (uv, su, sv) = s.project_near_with_d1(p, hint);
    let away = dp * (toward - t).signum();
    // The way the curve bends: its second derivative less its part along the curve.
    let bend = dp.unit().map(|d| ddp - d * ddp.dot(d));
    match pole_param(s, p, uv, (su, sv), away, bend, hint, false) {
        Some(u) => Vec2::new(u, uv.y),
        None => match pole_param(s, p, uv, (su, sv), away, None, hint, true) {
            Some(v) => Vec2::new(uv.x, v),
            None => uv,
        },
    }
}

/// `p` projected onto `s` near `hint`, a point of an edge between its ends. Where it lands on a
/// pole along which `v` is free (an imported edge that misses its face by its tolerance can run
/// past one), `v` stays at the hint's, as the analytic surfaces keep a free `u`. A line along which
/// the surface only stands still is no pole: its `v` names a point of its own.
pub(crate) fn project_past(s: &Surface, p: Point3, hint: Vec2) -> Vec2 {
    // A plane's `v` derivative is its frame's `y` and a cylinder's its axis `z` at every `uv`,
    // as the surface's own derivatives give them, so neither is worked out there.
    let (uv, sv) = match s {
        Surface::Plane(x) => (s.project_near(p, hint), x.frame.y),
        Surface::Cylinder(x) => (s.project_near(p, hint), x.frame.z),
        // A step whose foot lands on the far flank of a ridge is caught by [`follow`], which
        // halves a step whose end misses its point by more than its start did, and where the walk
        // leaves the tolerance [`Brep::coedge_uvs`] searches once for the curve's own track: no
        // step searches the surface on its own, which costs most where it finds nothing, beside
        // an edge that misses its face by a little more than the tolerance.
        _ => {
            let (uv, _, sv) = s.project_near_with_d1(p, hint);
            (uv, sv)
        }
    };
    if sv.norm() <= tol::LINEAR && s.line_is_point(uv, true) {
        Vec2::new(uv.x, hint.y)
    } else {
        uv
    }
}

/// An edge parameter and the parameter-plane point of a coedge there.
pub(crate) type UvAt = (f64, Vec2);

/// Whether the two rates of `s` at `uv` stand apart, which along a fold of a spline they do not.
pub(super) fn off_fold(s: &Surface, uv: Vec2) -> bool {
    let (_, u, v) = s.d1(uv.x, uv.y);
    u.cross(v).norm2() > crate::measure::FOLD * u.norm2() * v.norm2()
}

/// A walk from a fold can run along a domain side within the edge's tolerance,
/// then leap into the patch. Where the middle of a step strays by more than
/// a quarter chord beyond the tolerance, try walking back from the far foot.
/// Keep both ends fixed and change the intervening feet only if they all lie
/// on the edge to its tolerance and no step strays as far as the original.
pub(super) fn leave_fold(s: &Surface, curve: &Curve, ts: &[f64], out: &mut [Vec2], held: f64) {
    if off_fold(s, out[0]) {
        return;
    }
    let error = |k: usize, l: Vec2, r: Vec2| {
        let m = l.lerp(r, 0.5);
        s.eval(m.x, m.y).dist(curve.eval(0.5 * (ts[k] + ts[k + 1])))
    };
    let mut replace = Vec::new();
    for i in 2..ts.len() {
        let chord = curve.eval(ts[i]).dist(curve.eval(ts[i - 1]));
        let jump = error(i - 1, out[i - 1], out[i]);
        if jump <= 0.25 * chord + held || s.eval(out[i].x, out[i].y).dist(curve.eval(ts[i])) > held
        {
            continue;
        }
        let mut back = out[i];
        replace.clear();
        for k in (1..i).rev() {
            let p = curve.eval(ts[k]);
            // The reverse walk can lose the sheet too. As in the forward
            // walk, halve a step that takes it off the curve. An open
            // spline has no periodic angle to turn at a pole.
            let foot = follow(s, curve, (ts[k + 1], ts[k]), back, &|_| 0.0);
            if s.eval(foot.x, foot.y).dist(p) > held || error(k, foot, back) >= jump {
                break;
            }
            replace.push(foot);
            back = foot;
            if k == 1 || foot.dist(out[k]) <= 1e-12 * (1.0 + foot.norm()) {
                if error(k - 1, out[k - 1], back) < jump {
                    replace.reverse();
                    out[k..i].copy_from_slice(&replace);
                }
                break;
            }
        }
    }
}

#[cfg(test)]
thread_local! {
    /// How many times this thread entered [`follow`].
    static FOLLOWS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// How many times this thread has entered [`follow`].
#[cfg(test)]
pub(crate) fn follows() -> usize {
    FOLLOWS.with(std::cell::Cell::get)
}

/// [`project_past`] of `curve(t1)`, continued from `hint` at `curve(t0)`. A periodic parameter
/// continues to the image nearest the last one, which is the curve's own only while each step turns
/// it by well under half a period; beside a pole a short step can turn it by nearly half, either
/// way, so such a step is halved until each part turns it by under a quarter. A curve through the
/// pole itself turns `u` by half a period at once, in a step that cannot be halved, and either
/// way round is as near: it turns the way of the sign `side` gives at the parameters before it,
/// which only the face's loops can tell.
///
/// The nearest point to `curve(t1)` found from `hint` is the curve's image only where the step is
/// short enough for the search to stay on the image's track. On a spline a long step can stop on
/// another, near a side or a ridge of the surface, and the walk then keeps to it: so a step whose
/// end lies farther from its point than twice its start does from its own, and past the linear
/// tolerance, is halved too. Where the curve leaves the surface, its distance grows by less over
/// each half, so the halving stops within a few levels.
pub(crate) fn follow(
    s: &Surface,
    curve: &Curve,
    (t0, t1): (f64, f64),
    hint: Vec2,
    side: &dyn Fn(Vec2) -> f64,
) -> Vec2 {
    #[cfg(test)]
    FOLLOWS.with(|n| n.set(n.get() + 1));
    let p1 = curve.eval(t1);
    let uv = project_past(s, p1, hint);
    let jumps = |per: Option<f64>, d: f64| per.is_some_and(|p| d.abs() > 0.25 * p);
    let turned = jumps(s.u_period(), uv.x - hint.x) || jumps(s.v_period(), uv.y - hint.y);
    // A plane's, a cylinder's or a sphere's foot is the nearest point whatever the hint, so no
    // halving finds another.
    let lost = || {
        if matches!(
            s,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
        ) {
            return false;
        }
        let off = (s.eval(uv.x, uv.y) - p1).norm();
        off > tol::LINEAR && off > 2.0 * (s.eval(hint.x, hint.y) - curve.eval(t0)).norm()
    };
    let mid = 0.5 * (t0 + t1);
    if mid == t0 || mid == t1 || !(turned || lost()) {
        // A step that cannot be halved and still turns `u` by over a quarter passes the pole
        // within rounding, on whichever side rounding put it: it turns the way the face needs.
        // Taking the other image of the step's end turns the whole passage by the other half.
        if let Some(period) = s.u_period()
            && turned
            && (uv.x - hint.x).abs() > 0.25 * period
        {
            let (half, d) = (0.5 * period, uv.x - hint.x);
            let way = side(hint);
            if (d.abs() - half).abs() <= 1e-6 * half && way != 0.0 {
                return Vec2::new(hint.x + half * way, uv.y);
            }
            if way != 0.0 && d.signum() != way {
                return Vec2::new(uv.x - period * d.signum(), uv.y);
            }
        }
        return uv;
    }
    let h = follow(s, curve, (t0, mid), hint, side);
    follow(s, curve, (mid, t1), h, side)
}

/// `uv`, an image of curve `c` at `to` continued from `mid` at `tm`, moved by whole periods of
/// `u` onto the image [`azimuth_lift`] follows exactly from there. `None` where the lift does not
/// apply, or where `uv`'s angle is not the lift's but for whole periods: it lies on another
/// sheet, a pole's leaving angle, which the lift does not speak for.
pub(crate) fn lift_onto(
    s: &Surface,
    c: &Curve,
    (tm, mid): (f64, Vec2),
    to: f64,
    uv: Vec2,
) -> Option<Vec2> {
    let want = azimuth_lift(s, c, tm, mid, to)?;
    let u = uv.x + ((want - uv.x) / TAU).round() * TAU;
    ((u - want).abs() <= 1e-6 * TAU).then_some(Vec2::new(u, uv.y))
}

/// `uv` moved by whole periods of `u` onto the exact lift from `(tm, mid)` as [`lift_onto`] does,
/// or `uv` unchanged where the lift does not apply or cannot move it by a whole turn.
///
/// For a curve whose arc-length upper bound `l` stays below `0.9·r` from a unit axis
/// (with `r` well clear of the axis and of coordinate rounding), the curve stays in the half-plane
/// of `c(tm)` (so `turns = 0`) and its azimuth changes by strictly less than
/// `arcsin(0.9) < 0.18·TAU`. Together with `|uv.x − mid.x| < 0.25·TAU`, `|want − uv.x| < 0.5·TAU`,
/// so rounding to a whole turn moves `uv.x` by zero whether [`lift_onto`] returns `Some` or `None`.
pub(crate) fn lift_onto_or_keep(
    s: &Surface,
    c: &Curve,
    (tm, mid): (f64, Vec2),
    to: f64,
    uv: Vec2,
) -> Vec2 {
    let Some((o, z)) = angle_axis(s) else {
        return uv;
    };
    if short_step_stays((o, z), c, (tm, mid), to, uv) {
        return uv;
    }
    lift_onto(s, c, (tm, mid), to, uv).unwrap_or(uv)
}

/// Whether a step along `c` from `(tm, mid)` to `(to, uv)` about axis `(o, z)` cannot change
/// `uv`'s bits under [`lift_onto`].
fn short_step_stays(
    (o, z): (Point3, Vec3),
    c: &Curve,
    (tm, mid): (f64, Vec2),
    to: f64,
    uv: Vec2,
) -> bool {
    // `-0.0 + (+0.0)` turns `-0.0` into `+0.0` when `lift_onto` returns `Some`, while `None`
    // keeps `-0.0`: fall back to preserve exact zero sign.
    if uv.x.to_bits() != (-0.0_f64).to_bits()
        && (uv.x - mid.x).abs() < 0.25 * TAU
        && (z.norm2() - 1.0).abs() <= 1e-9
        && let Some(l) = analytic_speed_bound(c)
            .map(|speed| speed * (to - tm).abs())
            .or_else(|| crate::geom::spline_travel(c, if to < tm { (to, tm) } else { (tm, to) }))
    {
        let d = c.eval(tm) - o;
        let r = (d - z * d.dot(z)).norm();
        let scale = d.x.abs() + d.y.abs() + d.z.abs() + o.x.abs() + o.y.abs() + o.z.abs();
        r.is_finite() && r > 10.0 * tol::LINEAR + 1e-10 * scale && l < 0.9 * r
    } else {
        false
    }
}

/// `axis * scale` when finite and clear of underflow/overflow in [`Vec3::norm2`].
fn scaled_axis(axis: Vec3, scale: f64) -> Option<Vec3> {
    if !(scale.is_finite() && axis.x.is_finite() && axis.y.is_finite() && axis.z.is_finite()) {
        return None;
    }
    if scale == 0.0 || axis == Vec3::ZERO {
        return Some(Vec3::ZERO);
    }
    if scale.abs() < 1e-250 || scale.abs() > 1e250 {
        return None;
    }
    let v = axis * scale;
    let v2 = v.norm2();
    (v2.is_finite() && v2 >= 1e-100).then_some(v)
}

/// Upper bound on `‖u cos t + v sin t‖`: `‖u cos t + v sin t‖² ≤ max(‖u‖², ‖v‖²) + |u·v|`,
/// which equals `max(‖u‖, ‖v‖)²` for orthogonal axes and remains an upper bound for arbitrary
/// frames.
fn conic_speed_bound(u: Vec3, v: Vec3) -> Option<f64> {
    let m = u.norm2().max(v.norm2()) + u.dot(v).abs();
    m.is_finite().then(|| m.sqrt())
}

/// Upper bound on `‖c′(t)‖` for an analytic curve (`Line`, `Circle`, `Ellipse`).
fn analytic_speed_bound(c: &Curve) -> Option<f64> {
    match c {
        Curve::Line(l) => scaled_axis(l.dir, 1.0).map(Vec3::norm),
        Curve::Circle(c) => {
            let u = scaled_axis(c.frame.x, c.radius)?;
            let v = scaled_axis(c.frame.y, c.radius)?;
            conic_speed_bound(u, v)
        }
        Curve::Ellipse(e) => {
            let u = scaled_axis(e.frame.x, e.major)?;
            let v = scaled_axis(e.frame.y, e.minor)?;
            conic_speed_bound(u, v)
        }
        _ => None,
    }
}

/// The axis that `u` of `s` is the angle about, as a point on it and a unit direction: a
/// cylinder's, a cone's, a sphere's, a torus's and a surface of revolution's.
fn angle_axis(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Cylinder(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Cone(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Sphere(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Torus(c) => Some((c.frame.origin, c.frame.z)),
        Surface::Revolution(r) => Some((r.origin, r.axis.unit()?)),
        _ => None,
    }
}

#[cfg(test)]
thread_local! {
    /// How many times this thread entered [`azimuth_lift`].
    static AZIMUTH_LIFTS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// How many times this thread has entered [`azimuth_lift`].
#[cfg(test)]
pub(crate) fn azimuth_lifts() -> usize {
    AZIMUTH_LIFTS.with(std::cell::Cell::get)
}

/// The `u` of the image of curve `c` at `end`, where its image at `tm` is `mid` and `u` is the
/// angle about the surface's axis ([`angle_axis`]), followed exactly along the curve rather than
/// step by step: `None` for any other surface, where the curve meets the plane below within
/// [`tol::LINEAR`] of the axis or starts or ends that near it, where the angle is not defined (a
/// curve through a pole, which a march carries across instead), or where it keeps within that of
/// the plane between two zeros, so its side there is not told.
///
/// Measure the angle φ about the axis from the half-plane through the curve's point at `tm`, in
/// (−π, π]. It jumps by a whole turn only where the curve crosses the opposite half-plane, which
/// lies in the plane through the axis square to that one: the curve's zeros there are found in
/// closed form for a line and a conic and by Bernstein subdivision for a spline
/// ([`plane_meets`](crate::geom::plane_meets)). Between consecutive zeros the curve keeps to one
/// side of the plane, so its side there is read at any point between them, and a zero on the
/// opposite half-plane is a crossing, up or down a turn, only where the sides before and after it
/// differ. The lift is φ at `end` plus a turn for each crossing between, signed; `u` turns with it
/// one way or the other as the surface's `∂S/∂u` turns about the axis. A curve that ends on the
/// opposite half-plane ends at φ = ±π on the side it arrives from.
pub(crate) fn azimuth_lift(s: &Surface, c: &Curve, tm: f64, mid: Vec2, end: f64) -> Option<f64> {
    #[cfg(test)]
    AZIMUTH_LIFTS.with(|n| n.set(n.get() + 1));
    let (o, z) = angle_axis(s)?;
    let radial = |t: f64| {
        let d = c.eval(t) - o;
        d - z * d.dot(z)
    };
    let at_mid = radial(tm);
    // The curve's offset from the axis at `end`, worked out once: each use reads the same value.
    let at_end = radial(end);
    if at_mid.norm() <= tol::LINEAR || at_end.norm() <= tol::LINEAR {
        return None;
    }
    let e = at_mid.unit()?;
    let n = z.cross(e);
    // The sense `u` turns about `z`.
    let (_, su, _) = s.d1(mid.x, mid.y);
    let sense = su.dot(n).signum();
    if su.dot(n).abs() <= tol::LINEAR {
        return None;
    }
    let (g, h) = (|t: f64| radial(t).dot(n), |t: f64| radial(t).dot(e));
    let (lo, hi) = (tm.min(end), tm.max(end));
    let gap = 1e-9 * (hi - lo);
    let mut zeros = crate::geom::plane_meets(c, (lo, hi), (o, n), 0.0);
    zeros.retain(|&r| r - lo > gap && hi - r > gap);
    if end < tm {
        zeros.reverse();
    }
    // The side of the plane between consecutive zeros, from `tm` towards `end`; none where the
    // curve keeps within the tolerance of the plane there, as along a ruling through `tm`.
    let side_of = |d: f64| {
        if d.abs() <= tol::LINEAR {
            0.0
        } else {
            d.signum()
        }
    };
    // The stops are `tm`, the zeros in order and `end`. Each span between two stops is read at
    // its middle, and a zero, between the spans either side of it, is a crossing, up or down a
    // turn, where those sides differ and it lies on the opposite half-plane. Where any span keeps
    // within the tolerance of the plane, or a zero lies within it of the axis, the lift does not
    // apply.
    let mut turns = 0.0;
    let mut from = tm;
    let mut before = 0.0;
    for k in 0..=zeros.len() {
        let to = if k < zeros.len() { zeros[k] } else { end };
        let side = side_of(g(0.5 * (from + to)));
        if side == 0.0 {
            return None;
        }
        if k > 0 {
            let across = h(from);
            if across.abs() <= tol::LINEAR {
                return None;
            }
            if across < 0.0 && before != side {
                turns -= side;
            }
        }
        (from, before) = (to, side);
    }
    let last = before;
    if side_of(at_end.dot(n)) == -last {
        return None;
    }
    let phi = (last * at_end.dot(n).abs()).atan2(at_end.dot(e));
    Some(mid.x + sense * (phi + TAU * turns))
}

/// At a pole of `s` where `u` (or, with `in_v`, `v`) is free, the value of it at which the
/// surface leaves the pole along `away`; `None` away from such a pole. A curve leaving along the
/// surface's axis, as every curve through the pole of a torus whose tube touches its axis does,
/// leaves at the angle it bends toward, `bend`. `su` and `sv` are the derivatives at `uv`.
#[allow(clippy::too_many_arguments)]
fn pole_param(
    s: &Surface,
    p: Point3,
    uv: Vec2,
    (su, sv): (Vec3, Vec3),
    away: Vec3,
    bend: Option<Vec3>,
    hint: Vec2,
    in_v: bool,
) -> Option<f64> {
    let d = away.unit_or_zero();
    // The derivative is the filter; a line of the free parameter that is a curve, along which the
    // surface only stands still, is no pole.
    if (if in_v { sv } else { su }).norm() > tol::LINEAR
        || d.norm() == 0.0
        || !s.line_is_point(uv, in_v)
    {
        return None;
    }
    let (x, period, near) = if in_v {
        let v = leaving_v(s, uv.x, d).unwrap_or_else(|| s.project(p + d * 1e-3).y);
        (v, s.v_period(), hint.y)
    } else {
        // Round a pole of an analytic surface any step along a direction in the tangent plane has
        // the same angle about it; a spline's pole need not be round, and a point beside it
        // projects onto a line leaving it at another angle.
        let u = match s {
            Surface::Nurbs(n) => leaving_u(n, uv.y, d),
            _ => None,
        };
        let axis = match s {
            Surface::Sphere(x) => Some(x.frame.z),
            Surface::Cone(x) => Some(x.frame.z),
            Surface::Torus(x) => Some(x.frame.z),
            Surface::Revolution(x) => x.axis.unit(),
            _ => None,
        };
        let across = |v: Vec3, z: Vec3| v - z * v.dot(z);
        let step = match (axis, bend) {
            (Some(z), Some(k)) if across(d, z).norm() <= 1e-6 => across(k, z).unit().unwrap_or(d),
            _ => d,
        };
        // A meridian that crosses its axis gives the point beside the pole a pair of parameters
        // from each half, the other half's half a turn round: it is placed on the hint's half,
        // the half the curve arrives from.
        let beside = p + step * 1e-3;
        let u = u.unwrap_or_else(|| match s {
            Surface::Revolution(_) => s.project_near(beside, hint).x,
            _ => s.project(beside).x,
        });
        (u, s.u_period(), hint.x)
    };
    Some(match period {
        Some(per) => x + ((near - x) / per).round() * per,
        None => x,
    })
}

/// At a pole of `s` along the line `u = u0`, where `v` is free, the `v` whose `u`-line leaves the
/// pole along `away`, by the surface's own derivative rather than by projecting a point near the
/// pole, which on a thin patch lands at any `v`. `None` where `v` has no known range.
fn leaving_v(s: &Surface, u0: f64, away: Vec3) -> Option<f64> {
    let (lo, hi) = match (s, s.v_period()) {
        (Surface::Nurbs(n), _) => n.domain().1,
        (_, Some(per)) => (0.0, per),
        _ => return None,
    };
    let inward = match s {
        Surface::Nurbs(n) if u0 > 0.5 * (n.domain().0.0 + n.domain().0.1) => -1.0,
        _ => 1.0,
    };
    let leaving = |v: f64| (s.d1(u0, v).1 * inward).unit();
    best_of(&leaving, away, (lo, hi))
}

/// At a pole of `n` along the line `v = v0`, where `u` is free, the `u` whose `v`-line leaves the
/// pole along `away`, by the surface's own derivative.
fn leaving_u(n: &crate::geom::NurbsSurface, v0: f64, away: Vec3) -> Option<f64> {
    let ((lo, hi), (v_lo, v_hi)) = n.domain();
    let inward = if v0 > 0.5 * (v_lo + v_hi) { -1.0 } else { 1.0 };
    let leaving = |u: f64| (n.d1(u, v0).2 * inward).unit();
    best_of(&leaving, away, (lo, hi))
}

/// Where `leaving` points along `away`, on `[lo, hi]`: the nearest of a run of samples, refined
/// round it.
fn best_of(leaving: &dyn Fn(f64) -> Option<Vec3>, away: Vec3, (lo, hi): (f64, f64)) -> Option<f64> {
    const SAMPLES: usize = 128;
    let cos = |x: f64| leaving(x).map_or(-2.0, |l| l.dot(away));
    let at = |k: usize| lo + (hi - lo) * k as f64 / SAMPLES as f64;
    let best = (0..=SAMPLES).max_by(|&a, &b| cos(at(a)).total_cmp(&cos(at(b))))?;
    // The cosine is flat at its peak, so rounding of 1e-16 moves the peak by 1e-8. The sine
    // between the directions, signed about the pole's normal, crosses zero there at full slope.
    for (j, k) in [
        (best.saturating_sub(1), best),
        (best, (best + 1).min(SAMPLES)),
    ] {
        let (mut a, mut b) = (at(j), at(k));
        let (Some(la), Some(lb)) = (leaving(a), leaving(b)) else {
            continue;
        };
        let Some(normal) = la.cross(lb).unit() else {
            continue;
        };
        let sine = |x: f64| leaving(x).map_or(0.0, |l| l.cross(away).dot(normal));
        let (sa, sb) = (sine(a), sine(b));
        for (x, s) in [(a, sa), (b, sb)] {
            if s.abs() <= 1e-15 && cos(x) > 0.0 {
                return Some(x);
            }
        }
        if (sa > 0.0) == (sb > 0.0) {
            // Where the direction leaves along the domain's end, rounding can put the crossing a
            // hair beyond it.
            for (x, s) in [(a, sa), (b, sb)] {
                if (x == lo || x == hi) && s.abs() <= 1e-9 && cos(x) > 0.0 {
                    return Some(x);
                }
            }
            continue;
        }
        for _ in 0..64 {
            let m = 0.5 * (a + b);
            if (sine(m) > 0.0) == (sa > 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        return Some(0.5 * (a + b));
    }
    let (mut a, mut b) = (at(best.saturating_sub(1)), at((best + 1).min(SAMPLES)));
    // Golden-section search on the bracket round the best sample.
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if cos(c) >= cos(d) {
            b = d;
        } else {
            a = c;
        }
    }
    Some(0.5 * (a + b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        edit::{Affine, affine},
        geom::NurbsSurface,
        math::{Frame, Transform},
        primitive::sphere,
    };

    // `project_past` reads a plane's and a cylinder's `v` derivative off its frame: it gives what
    // reading it off the surface's derivatives gives, to the bit, for points near and far from
    // planes and cylinders placed at random, frames stretched, sheared and a tolerance short among
    // them, with hints whole turns away.
    #[test]
    fn a_planes_and_a_cylinders_v_derivative_is_read_off_its_frame() {
        use crate::geom::{Cylinder, Plane};
        let past_by_d1 = |s: &Surface, p: Point3, hint: Vec2| {
            let uv = s.project_near(p, hint);
            let (_, _, sv) = s.d1(uv.x, uv.y);
            if sv.norm() <= tol::LINEAR && s.line_is_point(uv, true) {
                Vec2::new(uv.x, hint.y)
            } else {
                uv
            }
        };
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x9a57_0b1e_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let vec = |scale: f64| {
            Vec3::new(
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
            )
        };
        for case in 0..600 {
            let frame = Frame::new(vec(50.0), vec(1.0), vec(1.0)).unwrap();
            let frame = match case % 5 {
                3 => Frame {
                    x: frame.x * 3.0,
                    y: (frame.y + frame.x * 0.9) * 0.5,
                    ..frame
                },
                4 => Frame {
                    y: frame.y * 1e-9,
                    z: frame.z * 1e-9,
                    ..frame
                },
                _ => frame,
            };
            let s = if case % 2 == 0 {
                Surface::Plane(Plane { frame })
            } else {
                Surface::Cylinder(Cylinder {
                    frame,
                    radius: [1e-8, 1e-3, 1.0, 40.0][case % 4],
                })
            };
            for _ in 0..8 {
                let p = frame.origin + vec(20.0);
                let hint = Vec2::new(std::f64::consts::TAU * (10.0 * next() - 5.0), 20.0 * next());
                let (a, b) = (project_past(&s, p, hint), past_by_d1(&s, p, hint));
                assert_eq!(
                    (a.x.to_bits(), a.y.to_bits()),
                    (b.x.to_bits(), b.y.to_bits()),
                    "case {case}"
                );
            }
        }
    }

    /// [`azimuth_lift`] as it was written first, with the zeros, the stops between them and the
    /// side of each span gathered into lists, and the curve's offset at `end` found at each use.
    fn azimuth_lift_listed(s: &Surface, c: &Curve, tm: f64, mid: Vec2, end: f64) -> Option<f64> {
        let (o, z) = angle_axis(s)?;
        let radial = |t: f64| {
            let d = c.eval(t) - o;
            d - z * d.dot(z)
        };
        let at_mid = radial(tm);
        if at_mid.norm() <= tol::LINEAR || radial(end).norm() <= tol::LINEAR {
            return None;
        }
        let e = at_mid.unit()?;
        let n = z.cross(e);
        let (_, su, _) = s.d1(mid.x, mid.y);
        let sense = su.dot(n).signum();
        if su.dot(n).abs() <= tol::LINEAR {
            return None;
        }
        let (g, h) = (|t: f64| radial(t).dot(n), |t: f64| radial(t).dot(e));
        let (lo, hi) = (tm.min(end), tm.max(end));
        let gap = 1e-9 * (hi - lo);
        let mut zeros: Vec<f64> = crate::geom::plane_meets(c, (lo, hi), (o, n), 0.0)
            .into_iter()
            .filter(|&r| r - lo > gap && hi - r > gap)
            .collect();
        if end < tm {
            zeros.reverse();
        }
        let side = |t: f64| {
            let d = g(t);
            if d.abs() <= tol::LINEAR {
                0.0
            } else {
                d.signum()
            }
        };
        let mut stops = vec![tm];
        stops.extend(&zeros);
        stops.push(end);
        let sides: Vec<f64> = stops
            .windows(2)
            .map(|w| side(0.5 * (w[0] + w[1])))
            .collect();
        let last = *sides.last()?;
        if sides.contains(&0.0) || side(end) == -last {
            return None;
        }
        let mut turns = 0.0;
        for (k, &r) in zeros.iter().enumerate() {
            let across = h(r);
            if across.abs() <= tol::LINEAR {
                return None;
            }
            if across < 0.0 && sides[k] != sides[k + 1] {
                turns -= sides[k + 1];
            }
        }
        let phi = (last * g(end).abs()).atan2(h(end));
        Some(mid.x + sense * (phi + TAU * turns))
    }

    // The lift worked out span by span, without lists, gives what the listed one gives, to the
    // bit or `None` alike: for lines, circles, ellipses and splines on cylinders, cones, spheres
    // and tori placed at random, coaxial circles and rulings among them, over runs either way,
    // short and over several turns, with the curve crossing the opposite half-plane many times.
    #[test]
    fn the_lift_span_by_span_is_the_listed_lift() {
        use crate::geom::{Circle, Cone, Cylinder, Ellipse, Line, Sphere, Torus};
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0xa21f_7c3d_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let vec = |scale: f64| {
            Vec3::new(
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
            )
        };
        let (mut some, mut none) = (0, 0);
        for case in 0..600 {
            let frame = Frame::new(vec(50.0), vec(1.0), vec(1.0)).unwrap();
            let r = 0.5 + 5.0 * next();
            let s = match case % 4 {
                0 => Surface::Cylinder(Cylinder { frame, radius: r }),
                1 => Surface::Cone(Cone {
                    frame,
                    radius: r,
                    half_angle: 0.1 + next(),
                }),
                2 => Surface::Sphere(Sphere { frame, radius: r }),
                _ => Surface::Torus(Torus {
                    frame,
                    major: r + 1.0,
                    minor: 0.2 + 0.8 * next() * r,
                }),
            };
            let on = |u: f64, v: f64| s.eval(u, v);
            let pts: Vec<Vec3> = (0..7)
                .map(|k| on(1.3 * k as f64 * (next() + 0.2), 0.1 * k as f64) + vec(0.3))
                .collect();
            let curves = [
                Curve::Line(Line {
                    origin: on(0.4, 0.2),
                    dir: frame.z * 2.0 + vec(0.01),
                }),
                Curve::Line(Line {
                    origin: frame.origin + vec(2.0 * r),
                    dir: vec(3.0),
                }),
                Curve::Circle(Circle {
                    frame: Frame::new(frame.origin + frame.z * next(), frame.z, frame.x).unwrap(),
                    radius: r * (0.5 + next()),
                }),
                Curve::Circle(Circle {
                    frame: Frame::new(frame.origin + vec(r), vec(1.0), vec(1.0)).unwrap(),
                    radius: r * (0.5 + 2.0 * next()),
                }),
                Curve::Ellipse(Ellipse {
                    frame: Frame::new(frame.origin + vec(0.5 * r), frame.z + vec(0.3), vec(1.0))
                        .unwrap(),
                    major: 2.0 * r,
                    minor: r * (0.3 + 0.6 * next()),
                }),
                Curve::BSpline(BSpline::interpolate(&pts).unwrap()),
            ];
            for c in &curves {
                for _ in 0..4 {
                    let tm = 6.0 * next() - 3.0;
                    let span = [0.05, 0.7, 3.0, 20.0][(4.0 * next()) as usize % 4];
                    let end = tm + span * (2.0 * next() - 1.0);
                    let hint = Vec2::new(TAU * (4.0 * next() - 2.0), 2.0 * next() - 1.0);
                    let mid = s.project_near(c.eval(tm), hint);
                    let a = azimuth_lift(&s, c, tm, mid, end);
                    let b = azimuth_lift_listed(&s, c, tm, mid, end);
                    assert_eq!(
                        a.map(f64::to_bits),
                        b.map(f64::to_bits),
                        "case {case}: {c:?} from {tm} to {end}"
                    );
                    if a.is_some() { some += 1 } else { none += 1 }
                }
            }
        }
        assert!(some > 4000 && none > 20, "{some} lifted, {none} not");
    }

    #[test]
    fn short_steps_match_lift_onto_to_the_bit() {
        use crate::geom::{
            Circle, Cone, Cylinder, Ellipse, Line, NurbsCurve, Plane, Revolution, Sphere, Torus,
        };
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x5b0a_7f43_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let vec = |scale: f64| {
            Vec3::new(
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
            )
        };
        let (mut skipped, mut lifted, mut spline_skips) = (0, 0, 0);
        let check_one = |s: &Surface,
                         c: &Curve,
                         tm: f64,
                         mid: Vec2,
                         to: f64,
                         uv: Vec2,
                         skipped: &mut usize,
                         lifted: &mut usize| {
            let before = azimuth_lifts();
            let got = lift_onto_or_keep(s, c, (tm, mid), to, uv);
            let entered = azimuth_lifts() - before;
            if angle_axis(s).is_some() {
                if entered == 0 {
                    *skipped += 1;
                } else {
                    *lifted += 1;
                }
            }
            let want = lift_onto(s, c, (tm, mid), to, uv).unwrap_or(uv);
            assert_eq!(
                (got.x.to_bits(), got.y.to_bits()),
                (want.x.to_bits(), want.y.to_bits()),
                "s={s:?} c={c:?} tm={tm} to={to} mid={mid:?} uv={uv:?}"
            );
        };

        for case in 0..300 {
            let base = Frame::new(vec(50.0), vec(1.0), vec(1.0)).unwrap();
            let frame = if case % 15 == 14 {
                Frame {
                    z: base.z * 2.0,
                    ..base
                }
            } else {
                base
            };
            let r = [5e-7, 1.2e-6, 0.5, 4.0, 25.0][case % 5];
            let s = match case % 6 {
                0 => Surface::Cylinder(Cylinder { frame, radius: r }),
                1 => Surface::Cone(Cone {
                    frame,
                    radius: r,
                    half_angle: 0.15 + 0.6 * next(),
                }),
                2 => Surface::Sphere(Sphere { frame, radius: r }),
                3 => Surface::Torus(Torus {
                    frame,
                    major: r + 1.0,
                    minor: 0.2 + 0.6 * r,
                }),
                4 => Surface::Revolution(Box::new(Revolution {
                    curve: Curve::Line(Line {
                        origin: frame.origin + frame.x * (r + 0.5),
                        dir: (frame.z + frame.x * 0.2).unit().unwrap(),
                    }),
                    origin: frame.origin,
                    axis: frame.z,
                })),
                _ => Surface::Plane(Plane { frame }),
            };
            let on = |u: f64, v: f64| s.eval(u, v);
            let pts: Vec<Vec3> = (0..6)
                .map(|k| on(0.7 * k as f64, 0.2 * k as f64) + vec(0.1 * r.max(1e-3)))
                .collect();
            // Of degree 4 with uneven knots and weights.
            let rational = |ctrl: Vec<Vec3>| {
                let inner = (5..ctrl.len()).map(|k| (k as f64 - 4.0 - 0.8 * next()) / 2.0);
                let knots = [vec![0.0; 5], inner.collect(), vec![1.0; 5]].concat();
                let weights = ctrl.iter().map(|_| 0.2 + 3.0 * next()).collect();
                NurbsCurve::new(4, knots, ctrl, Some(weights)).unwrap()
            };
            let mut cframe = Frame::new(frame.origin + vec(0.5 * r), vec(1.0), vec(1.0)).unwrap();
            if case % 7 == 6 {
                cframe = Frame {
                    x: cframe.x * 3.0,
                    y: (cframe.y + cframe.x * 0.5) * 2.0,
                    ..cframe
                };
            }
            let curves = [
                Curve::Line(Line {
                    origin: on(0.4, 0.2),
                    dir: frame.z * 2.0 + vec(0.5),
                }),
                Curve::Circle(Circle {
                    frame: Frame::new(frame.origin + frame.z * next(), frame.z, frame.x).unwrap(),
                    radius: r * (0.8 + 0.4 * next()),
                }),
                Curve::Circle(Circle {
                    frame: cframe,
                    radius: if case % 11 == 10 { -r } else { r },
                }),
                Curve::Ellipse(Ellipse {
                    frame: cframe,
                    major: 1.5 * r,
                    minor: 0.6 * r,
                }),
                Curve::BSpline(BSpline::interpolate(&pts).unwrap()),
                Curve::BSpline(BSpline::interpolate_periodic(&pts).unwrap()),
                Curve::Nurbs(Box::new(rational(pts.clone()))),
                Curve::Nurbs(Box::new(rational([&pts[..], &pts[..1]].concat()))),
            ];
            for c in &curves {
                // On a spline, from beside one end of it to beside the other.
                let spline = c.spline().map(BSpline::domain);
                let spline = spline.or(matches!(c, Curve::Nurbs(_)).then_some((0.0, 1.0)));
                let (first, unit) =
                    spline.map_or((0.0, 1.0), |(a, b)| (0.5 * (a + b), (b - a) / 3.5));
                let before = skipped;
                for span in [0.0, 0.05, 0.4, 1.5, 8.0] {
                    let span = span * unit;
                    let tm = first + (4.0 * next() - 2.0) * unit;
                    let to = tm + if next() < 0.5 { span } else { -span };
                    let hint = Vec2::new(TAU * (3.0 * next() - 1.5), 2.0 * next() - 1.0);
                    let mid = s.project_near(c.eval(tm), hint);
                    let near = s.project_near(c.eval(to), mid);
                    check_one(&s, c, tm, mid, to, near, &mut skipped, &mut lifted);
                    let shifted =
                        Vec2::new(near.x + if next() < 0.5 { 0.1 * TAU } else { TAU }, near.y);
                    check_one(&s, c, tm, mid, to, shifted, &mut skipped, &mut lifted);
                }
                if spline.is_some() {
                    spline_skips += skipped - before;
                }
            }
        }

        // An ellipse with extreme complementary axis/scale magnitudes evaluates to
        // `(cos t, 10 sin t, 0)`: its speed bound must reflect peak speed 10 and not drop a turn.
        let cyl10 = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 10.0,
        });
        let scaled_ellipse = Curve::Ellipse(Ellipse {
            frame: Frame {
                origin: Point3::ZERO,
                x: Vec3::X * 1e-49,
                y: Vec3::Y * 1e122,
                z: Vec3::Z,
            },
            major: 1e49,
            minor: 1e-121,
        });
        let tm = std::f64::consts::FRAC_PI_2;
        let to = tm + TAU;
        let mid = cyl10.project_near(scaled_ellipse.eval(tm), Vec2::new(tm, 0.0));
        let uv = cyl10.project_near(scaled_ellipse.eval(to), mid);
        let before = azimuth_lifts();
        let got = lift_onto_or_keep(&cyl10, &scaled_ellipse, (tm, mid), to, uv);
        assert_eq!(azimuth_lifts() - before, 1);
        let want = lift_onto(&cyl10, &scaled_ellipse, (tm, mid), to, uv).unwrap_or(uv);
        assert_eq!(
            (got.x.to_bits(), got.y.to_bits()),
            (want.x.to_bits(), want.y.to_bits())
        );
        assert!((got.x - (tm + TAU)).abs() <= 1e-9);

        // A projected step landing on `-0.0` must preserve the exact zero sign of
        // `lift_onto(...).unwrap_or(uv)`: `+0.0` when the lift adds `+0.0`, `-0.0` when it keeps.
        let cyl5 = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, -Vec3::X).unwrap(),
            radius: 5.0,
        });
        let circ5 = Curve::Circle(Circle {
            frame: Frame::new(-Vec3::Z, Vec3::Z, -Vec3::X).unwrap(),
            radius: 5.0,
        });
        for tm in [-0.5, -0.025] {
            let mid = Vec2::new(tm, -1.0);
            let uv = follow(&cyl5, &circ5, (tm, 0.0), mid, &|_| 0.0);
            assert_eq!(uv.x.to_bits(), (-0.0_f64).to_bits(), "tm={tm}");
            check_one(&cyl5, &circ5, tm, mid, 0.0, uv, &mut skipped, &mut lifted);
        }

        // Extreme coordinate cancellation far along the axis near `r = 1e-5` must fall back safely.
        let far_o = Point3::new(0.0, 0.0, 1e12);
        let far_cyl = Surface::Cylinder(Cylinder {
            frame: Frame::new(far_o, Vec3::Z, Vec3::X).unwrap(),
            radius: 1e-5,
        });
        let far_line = Curve::Line(Line {
            origin: Point3::new(1e-5, 0.0, 0.0),
            dir: Vec3::Y,
        });
        let before = azimuth_lifts();
        check_one(
            &far_cyl,
            &far_line,
            0.0,
            Vec2::new(0.0, -1e12),
            1e-7,
            Vec2::new(0.01, -1e12),
            &mut skipped,
            &mut lifted,
        );
        assert!(azimuth_lifts() - before >= 2);

        // A step to no number is not a short one, along a spline as along a line.
        let spline = Curve::BSpline(BSpline::interpolate(&[Vec3::X, Vec3::X + Vec3::Z]).unwrap());
        for c in [&spline, &far_line] {
            let cyl = Surface::Cylinder(Cylinder {
                frame: Frame::WORLD,
                radius: 1.0,
            });
            let before = azimuth_lifts();
            lift_onto_or_keep(&cyl, c, (0.0, Vec2::ZERO), f64::NAN, Vec2::ZERO);
            assert_eq!(azimuth_lifts() - before, 1);
        }

        // `lift_onto` itself still returns `None` when `uv` lies on another sheet, while
        // `lift_onto_or_keep` returns `uv` unchanged.
        let cyl = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let circ = Curve::Circle(Circle {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let mid = Vec2::new(0.5, 0.0);
        let off_sheet = Vec2::new(0.5 + 0.1 * TAU, 0.0);
        assert_eq!(lift_onto(&cyl, &circ, (0.5, mid), 0.55, off_sheet), None);
        assert_eq!(
            lift_onto_or_keep(&cyl, &circ, (0.5, mid), 0.55, off_sheet),
            off_sheet
        );
        assert!(
            skipped > 1000 && lifted > 500 && spline_skips > 500,
            "{skipped} skipped, {spline_skips} of them on splines, {lifted} lifted"
        );
    }

    // On a plane `project_on` skips the pole tests, which cannot apply there: it must give the
    // general path's parameters to the bit, for lines, conics and a spline, on planes placed at
    // random, with hints near and far and either way along the curve. A plane whose frame has an
    // axis no longer than the tolerance takes the general path, and gives the same by that.
    #[test]
    fn a_curve_on_a_plane_projects_as_the_general_path_does() {
        use crate::geom::{Circle, Ellipse, Line, Plane};
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x5eed_0f9a_1e00_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let vec = |scale: f64| {
            Vec3::new(
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
            )
        };
        let mut same = 0;
        for case in 0..400 {
            let origin = vec(100.0);
            let frame = Frame::new(origin, vec(1.0), vec(1.0)).unwrap();
            // Every fifth plane has an axis too short for the fast path.
            let frame = if case % 5 == 4 {
                Frame {
                    x: frame.x * 1e-9,
                    ..frame
                }
            } else {
                frame
            };
            let s = Surface::Plane(Plane { frame });
            let on = |u: f64, v: f64| frame.origin + frame.x * u + frame.y * v;
            let pts: Vec<Vec3> = (0..5)
                .map(|k| on(k as f64 * 3.0, 2.0 * (k as f64).sin()) + vec(1e-3))
                .collect();
            let curves = [
                Curve::Line(Line {
                    origin: on(1.0, -2.0) + vec(1.0),
                    dir: vec(5.0),
                }),
                Curve::Circle(Circle {
                    frame: Frame::new(on(0.5, 0.5), vec(1.0), vec(1.0)).unwrap(),
                    radius: 7.0,
                }),
                Curve::Ellipse(Ellipse {
                    frame: Frame::new(on(-3.0, 1.0), frame.z, frame.x + vec(0.2)).unwrap(),
                    major: 9.0,
                    minor: 4.0,
                }),
                Curve::BSpline(BSpline::interpolate(&pts).unwrap()),
            ];
            for c in &curves {
                let t = 2.0 * next() - 0.5;
                let toward = if next() < 0.5 { t - 0.25 } else { t + 0.25 };
                let hint = Vec2::new(200.0 * next() - 100.0, 200.0 * next() - 100.0);
                let fast = project_on(&s, c, t, toward, hint);
                let general = project_on_poles(&s, c, t, toward, hint);
                assert_eq!(
                    (fast.x.to_bits(), fast.y.to_bits()),
                    (general.x.to_bits(), general.y.to_bits()),
                    "case {case}: {c:?} at {t}"
                );
                same += 1;
            }
        }
        assert_eq!(same, 1600);
    }

    // On a cylinder `project_on` skips the pole tests where the radius rules poles out: it must
    // give the general path's parameters to the bit, for lines, circles and a spline round the
    // axis, on cylinders placed at random with radii from far below the tolerance to large, some
    // with a frame stretched or sheared, with hints whole turns away. Where the test says no line
    // is a pole, the surface's own `u` derivative is longer than the tolerance at every angle.
    #[test]
    fn a_curve_on_a_cylinder_projects_as_the_general_path_does() {
        use crate::geom::{Circle, Cylinder, Line};
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0xc71d_e45e_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let vec = |scale: f64| {
            Vec3::new(
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
                scale * (2.0 * next() - 1.0),
            )
        };
        let (mut fast, mut general) = (0, 0);
        for case in 0..400 {
            let frame = Frame::new(vec(50.0), vec(1.0), vec(1.0)).unwrap();
            let frame = match case % 6 {
                4 => Frame {
                    x: frame.x * 3.0,
                    y: (frame.y + frame.x * 0.9) * 0.5,
                    ..frame
                },
                5 => Frame {
                    y: frame.x * 0.999_999_999,
                    ..frame
                },
                _ => frame,
            };
            let radius = [1e-8, 1.5e-7, 1e-3, 1.0, 7.0, 300.0][case % 6 / 2 + (case / 6) % 4];
            let s = Surface::Cylinder(Cylinder { frame, radius });
            if cylinder_derivatives_clear(&frame, radius) {
                for k in 0..64 {
                    let u = -40.0 + 80.0 * k as f64 / 63.0;
                    assert!(s.d1(u, 0.0).1.norm() > tol::LINEAR, "case {case} at {u}");
                }
                fast += 1;
            } else {
                general += 1;
            }
            let on = |u: f64, v: f64| s.eval(u, v);
            let pts: Vec<Vec3> = (0..6)
                .map(|k| on(1.1 * k as f64, 0.3 * k as f64) + vec(1e-4 * radius))
                .collect();
            let curves = [
                Curve::Line(Line {
                    origin: on(0.4, -1.0),
                    dir: frame.z * 2.0 + vec(0.01),
                }),
                Curve::Circle(Circle {
                    frame: Frame::new(frame.origin, frame.z, frame.x).unwrap(),
                    radius: radius * (1.0 + 0.01 * next()),
                }),
                Curve::BSpline(BSpline::interpolate(&pts).unwrap()),
                Curve::Line(Line {
                    origin: vec(10.0),
                    dir: vec(3.0),
                }),
            ];
            for c in &curves {
                let t = 4.0 * next() - 1.0;
                let toward = if next() < 0.5 { t - 0.1 } else { t + 0.1 };
                let turns = (10.0 * next()).floor() - 5.0;
                let hint = Vec2::new(
                    std::f64::consts::TAU * (turns + next()),
                    20.0 * next() - 10.0,
                );
                let a = project_on(&s, c, t, toward, hint);
                let b = project_on_poles(&s, c, t, toward, hint);
                assert_eq!(
                    (a.x.to_bits(), a.y.to_bits()),
                    (b.x.to_bits(), b.y.to_bits()),
                    "case {case}: {c:?} at {t}"
                );
            }
        }
        assert!(fast > 100 && general > 50, "{fast} fast, {general} general");
    }

    // The sheet S(s, t) = (s, t·(s² + δ), s²) on [-1, 1]² moves δ along t at s = 0: there its map
    // nearly drops rank. The curve S(x, x) crosses that line; the spline through its plane points
    // (x, x) at the curve's own parameter x is that line of the plane, and S over it is the curve.
    #[test]
    fn a_spline_pcurve_across_a_nearly_singular_line_keeps_its_parameters() {
        let delta = 1e-6;
        let g = [1.0 + delta, delta - 1.0, 1.0 + delta];
        let ctrl: Vec<Point3> = (0..6)
            .map(|i| {
                let (k, t) = (i / 2, if i % 2 == 0 { -1.0 } else { 1.0 });
                let s = [-1.0, 0.0, 1.0][k];
                Vec3::new(s, t * g[k], [1.0, -1.0, 1.0][k])
            })
            .collect();
        let knots = (
            vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0],
            vec![-1.0, -1.0, 1.0, 1.0],
        );
        let sheet = Surface::Nurbs(Box::new(
            NurbsSurface::new((2, 1), knots, (3, 2), ctrl, None).unwrap(),
        ));
        let on = |x: f64| Vec3::new(x, x * (x * x + delta), x * x);
        let xs = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
        let pts: Vec<Vec3> = xs.iter().map(|&x| on(x)).collect();
        let curve = Curve::BSpline(BSpline::interpolate_at(&pts, &xs).unwrap());
        let plane: Vec<Vec2> = (0..=8)
            .map(|i| {
                let x = -1.0 + 0.25 * i as f64;
                Vec2::new(x, x)
            })
            .collect();
        let spline = fit_spline(&sheet, &curve, (-1.0, 1.0), &plane).unwrap();
        for i in 0..=200 {
            let t = -1.0 + 0.01 * i as f64;
            let uv = spline_uv(&spline, t);
            assert!(uv.dist(Vec2::new(t, t)) <= 1e-9, "{t}: {uv:?}");
            let off = sheet.eval(uv.x, uv.y).dist(curve.eval(t));
            assert!(off <= SPLINE_FIT, "{t}: {off:e}");
        }
    }

    // A short final span whose penultimate point lies slightly off the curve tangentially (still
    // within SPLINE_FIT) produces a large slope error that causes cubic interpolation to overshoot
    // on the neighboring span unless every interior point is settled to its foot on the surface.
    #[test]
    fn a_spline_pcurve_settles_points_beside_a_short_end_span() {
        use crate::geom::{Line, Plane};
        let plane = Surface::Plane(Plane {
            frame: Frame::new(Point3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        });
        for z_off in [0.0, 0.4 * SPLINE_FIT] {
            let curve = Curve::Line(Line {
                origin: Point3::new(0.0, 0.0, z_off),
                dir: Vec3::new(1.0, 1.0, 0.0),
            });
            let mut pts: Vec<Vec2> = (0..32)
                .map(|i| {
                    let t = i as f64 / 32.0;
                    Vec2::new(t, t)
                })
                .collect();
            // Penultimate point 1e-8 before t = 1, perturbed tangentially by 2e-9 (< 0.1*SPLINE_FIT).
            pts.push(Vec2::new(1.0 - 1e-8 + 2e-9, 1.0 - 1e-8 - 2e-9));
            pts.push(Vec2::new(1.0, 1.0));
            let spline = fit_spline(&plane, &curve, (0.0, 1.0), &pts)
                .expect("short end span must settle and fit");
            for i in 0..=200 {
                let t = i as f64 / 200.0;
                let uv = spline_uv(&spline, t);
                let off = plane.eval(uv.x, uv.y).dist(curve.eval(t));
                assert!(off <= SPLINE_FIT, "z_off={z_off:e} t={t}: off={off:e}");
            }
            let near = 1.0 - 5e-7;
            let uv = spline_uv(&spline, near);
            let off = plane.eval(uv.x, uv.y).dist(curve.eval(near));
            assert!(off <= SPLINE_FIT, "z_off={z_off:e} near end: off={off:e}");
        }
    }

    // A sheet's last span along `u`, a few thousand-millionths of the parameter wide, as the end
    // of a swept sheet at a line where its derivative drops rank leaves it, and a curve along a
    // parameter line inside that span. Its points lie on the line to the rounding of a sum, one
    // of them the next number up, as two ways of working one parameter out leave them. They
    // keep to the line: settled free of it their feet slide thousands of times the span's width
    // along the sheet, the spline through them runs out past the sheet's end, and nothing
    // settles from there. The span and the curve are as the kernel's own sweep of a gear tooth
    // left them.
    #[test]
    fn a_spline_pcurve_on_a_parameter_line_to_rounding_keeps_to_the_line() {
        let (lo, hi) = (0.5581989367369833, 0.5581989390865961);
        let (v0, v1) = (-7.0239080360010915, 7.006775116829645);
        let net: [[f64; 3]; 12] = [
            [31.455950681934308, -1.4022234412121448, 16.567640407135233],
            [19.051520311721376, -0.8492666027470495, 10.034309276658071],
            [31.455950681838807, -1.4022234412078856, 16.567640407084944],
            [19.051520311625875, -0.8492666027427924, 10.034309276607773],
            [31.455950681743296, -1.402223441203624, 16.567640407034663],
            [19.051520311530375, -0.8492666027385354, 10.034309276557476],
            [31.455950681647792, -1.4022234411993637, 16.56764040698438],
            [19.051520311434878, -0.8492666027342781, 10.034309276507178],
            [31.45595068155232, -1.4022234411951182, 16.567640406934032],
            [19.05152031133937, -0.8492666027300211, 10.034309276456877],
            [31.45595068145683, -1.4022234411908625, 16.567640406883733],
            [19.051520311243888, -0.8492666027257637, 10.034309276406585],
        ];
        let knots: Vec<f64> = vec![
            0.0,
            0.0,
            0.0,
            0.0,
            0.8759573830848089,
            1.3139360746267315,
            1.7519147661686476,
            2.1898934577105713,
            2.627872149252491,
            3.065850840794411,
            3.503829532336333,
            3.9418082238782466,
            4.37978691542017,
            4.817765606962095,
            5.255744298504007,
            5.693722990045934,
            6.131701681587849,
            6.5696803731297715,
            7.007659064671695,
            7.445637756213606,
            7.883616447755529,
            8.321595139297452,
            8.759573830839363,
            9.19755252238129,
            9.635531213923214,
            10.073509905465125,
            10.511488597007048,
            10.949467288548972,
            11.387445980090886,
            11.825424671632803,
            12.263403363174724,
            12.701382054716644,
            13.139360746258564,
            14.015318129340052,
            14.015318129340052,
            14.015318129340052,
            14.015318129340052,
        ];
        let poles: Vec<[f64; 3]> = vec![
            [19.06510442326392, -0.8498721468463408, 10.041463936991654],
            [19.32324705311433, -0.8613794652268648, 10.17742594781299],
            [19.710460998845743, -0.8786404432505053, 10.381368962191603],
            [20.226746259594975, -0.9016550805083485, 10.65329298180097],
            [20.613960205186952, -0.9189160584660564, 10.857235996449194],
            [21.00117415077082, -0.9361770364199238, 11.061179011113158],
            [21.388388096356852, -0.95343801437482, 11.2651220257729],
            [21.775602041942314, -0.9706989923294417, 11.46906504043378],
            [22.162815987527924, -0.9879599702841363, 11.673008055094346],
            [22.5500299331135, -1.005220948238811, 11.876951069754998],
            [22.93724387869908, -1.022481926193491, 12.080894084415633],
            [23.32445782428466, -1.0397429041481698, 12.284837099076261],
            [23.71167176987024, -1.057003882102849, 12.488780113736905],
            [24.098885715455815, -1.0742648600575277, 12.69272312839753],
            [24.4860996610414, -1.091525838012207, 12.896666143058175],
            [24.87331360662698, -1.1087868159668866, 13.100609157718804],
            [25.260527552212558, -1.126047793921565, 13.304552172379442],
            [25.647741497798133, -1.1433087718762447, 13.508495187040074],
            [26.034955443383712, -1.1605697498309229, 13.712438201700712],
            [26.4221693889693, -1.1778307277856028, 13.916381216361346],
            [26.809383334554866, -1.1950917057402812, 14.120324231021975],
            [27.196597280140463, -1.2123526836949612, 14.32426724568262],
            [27.583811225726038, -1.2296136616496396, 14.528210260343243],
            [27.971025171311602, -1.2468746396043173, 14.732153275003892],
            [28.35823911689721, -1.2641356175590026, 14.93609628966449],
            [28.745453062482724, -1.2813965955136555, 15.140039304325242],
            [29.132667008068523, -1.298657573468435, 15.34398231898546],
            [29.51988095365331, -1.3159185514227405, 15.547925333647635],
            [29.907094899241834, -1.3331795293788133, 15.751868348302555],
            [30.294308844816427, -1.3504405073282895, 15.95581136298449],
            [30.810594105651166, -1.3734551446270515, 16.227735382425678],
            [31.1978080509861, -1.390716122463303, 16.431678397570515],
            [31.45595068230357, -1.4022234415392207, 16.567640405545212],
        ];
        let u0: f64 = 0.5581989384714465;
        let ctrl: Vec<Point3> = net.iter().map(|p| Vec3::new(p[0], p[1], p[2])).collect();
        let sheet = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (5, 1),
                ([[lo; 6], [hi; 6]].concat(), vec![v0, v0, v1, v1]),
                (6, 2),
                ctrl,
                None,
            )
            .unwrap(),
        ));
        let range = (knots[0], knots[knots.len() - 1]);
        let poles: Vec<Vec3> = poles.iter().map(|p| Vec3::new(p[0], p[1], p[2])).collect();
        let curve = Curve::BSpline(BSpline::new(3, knots, poles).unwrap());
        let next = f64::from_bits(u0.to_bits() + 1);
        let pts = [
            Vec2::new(u0, 6.991410093340341),
            Vec2::new(next, 2.2915604140145476),
            Vec2::new(u0, -2.4082892653112395),
            Vec2::new(u0, -7.0239080360010915),
        ];
        let spline = fit_spline(&sheet, &curve, range, &pts).expect("fits along the line");
        for i in 0..=400 {
            let t = range.0 + (range.1 - range.0) * i as f64 / 400.0;
            let uv = spline_uv(&spline, t);
            assert!(
                (uv.x - u0).abs() <= 4.0 * f64::EPSILON,
                "{t}: {:e}",
                uv.x - u0
            );
            let off = sheet.eval(uv.x, uv.y).dist(curve.eval(t));
            assert!(off <= SPLINE_FIT, "{t}: {off:e}");
        }
    }

    // A direction turning once round on [-π, π] and one a hair past its end, as rounding leaves a
    // pole's line along a spline's seam: the end is the answer, not the flat peak's 1e-8 guess.
    #[test]
    fn a_direction_a_hair_past_the_domains_end_is_that_end() {
        use std::f64::consts::PI;
        let leaving = |x: f64| Some(Vec3::new(x.cos(), x.sin(), 0.0));
        for past in [1e-13, -1e-13, 0.0] {
            for (end, sign) in [(PI, 1.0), (-PI, -1.0)] {
                let a = end + sign * past;
                let found = best_of(&leaving, Vec3::new(a.cos(), a.sin(), 0.0), (-PI, PI)).unwrap();
                let off = (found - end).abs().min((found + end).abs());
                assert!(off <= 1e-10, "{past} past {end}: {found}");
            }
        }
    }

    // A ball stretched and sheared has a spline skin with a pole at each end of `v`. Each `u`'s
    // line leaves a pole along its own direction, and that direction gives the same `u` back
    // wherever the ball is placed: a coedge ending at the pole takes it, and the pole's own coedge
    // keeps the one found where the part was built. At the seam it is the domain's end exactly.
    #[test]
    fn a_direction_leaving_a_pole_names_its_parameter_to_a_hair_wherever_the_surface_is() {
        let map = Affine {
            m: [
                [0.1028, -0.9280, 0.5227],
                [-0.6650, 0.2041, 0.6977],
                [1.2920, 0.5654, 0.3662],
            ],
            t: Vec3::new(20.147, -35.624, 7.546),
        };
        let f = Frame::new(Vec3::new(-2.9, -1.3, -1.2), Vec3::Z, Vec3::X).unwrap();
        let ball = affine(&sphere(&f, 1.8, "sph").unwrap(), &map).unwrap();
        let s = &ball.face(ball.face_ids().next().unwrap()).surface;
        let Surface::Nurbs(n) = s else {
            panic!("a stretched ball's skin is a spline")
        };
        let ((u0, u1), (v0, v1)) = n.domain();
        let moves = [
            Vec3::ZERO,
            Vec3::new(100.0, -50.0, 300.0),
            Vec3::new(-731.0, 0.4, 0.0),
        ];
        let mut placed = Vec::new();
        for (k, moved) in moves.into_iter().enumerate() {
            for turn in 0..8 {
                let axis = Vec3::new(1.0, k as f64 - 1.0, 0.3 * turn as f64)
                    .unit()
                    .unwrap();
                let t = Transform::rotation(Vec3::ZERO, axis, 0.77 * turn as f64)
                    .then(&Transform::translation(moved));
                placed.push((k, t));
            }
        }
        for (k, t) in placed {
            let Surface::Nurbs(n) = s.transformed(&t) else {
                unreachable!()
            };
            for (pole, inward) in [(v0, 1.0), (v1, -1.0)] {
                assert!(
                    n.d1(0.3, pole).1.norm() <= tol::LINEAR,
                    "v {pole} is a pole"
                );
                for j in 0..=12 {
                    let off = if j == 0 || j == 12 { 0.0 } else { 0.01 };
                    let u = u0 + (u1 - u0) * j as f64 / 12.0 + off;
                    let away = (n.d1(u, pole).2 * inward).unit().unwrap();
                    let found = leaving_u(&n, pole, away).unwrap();
                    // The seam's two ends are one line.
                    let per = u1 - u0;
                    let off = (found - u) - ((found - u) / per).round() * per;
                    assert!(off.abs() <= 1e-10, "move {k}, pole {pole}: {found} for {u}");
                }
            }
        }
    }

    // A hemisphere bounded by one great circle through both poles of its sphere, with no vertex
    // or pole edge at either: its one coedge on the sphere turns half a turn of `u` at each pole
    // inside itself. It must run along the poles' lines over the longitudes the face takes, the
    // outline of a rectangle round them, or the loop encloses the other half and runs the wrong
    // way. A hemisphere of radius r holds 2πr³/3 under 3πr², its curved half and its flat disc;
    // one of radius 1 is cut out of one of radius 3 as a void, whose faces are turned inwards.
    #[test]
    fn a_hemisphere_bounded_by_a_circle_through_both_poles_runs_its_loop_round_its_half() {
        use crate::{
            check,
            geom::{Circle, Plane, Sphere},
            measure,
            topo::{Brep, CoedgeSpec, ShellId},
        };
        use std::f64::consts::{PI, TAU};
        // The half of the ball at `centre` on the side of the plane x = centre.x that `side`
        // points away from, its faces turned inwards for a void.
        let half = |b: &mut Brep, centre: Vec3, r: f64, side: f64, void: bool| -> ShellId {
            let start = centre + Vec3::new(0.0, -r * side, 0.0);
            let v = b.add_vertex(start);
            let circle = Circle {
                frame: Frame::new(centre, -Vec3::X * side, -Vec3::Y * side).unwrap(),
                radius: r,
            };
            let e = b.add_edge(Curve::Circle(circle), (0.0, TAU), v, v);
            let ball = Surface::Sphere(Sphere {
                frame: Frame::new(centre, Vec3::Z, Vec3::X).unwrap(),
                radius: r,
            });
            let disc = Surface::Plane(Plane {
                frame: Frame::new(centre, Vec3::X * side, Vec3::Y).unwrap(),
            });
            let skin = b.add_face(ball.clone(), void, []);
            let flat = b.add_face(disc.clone(), void, []);
            let on = |s: &Surface, reversed| CoedgeSpec {
                edge: e,
                reversed,
                pcurve: PCurve::Projected {
                    seed: s.project(start),
                },
            };
            b.add_loop(skin, vec![on(&ball, void)]);
            b.add_loop(flat, vec![on(&disc, !void)]);
            b.add_shell(vec![skin, flat])
        };
        let held = |r: f64| 2.0 / 3.0 * PI * r.powi(3);
        let bounded = |r: f64| 3.0 * PI * r * r;
        let assert_measures = |b: &Brep, volume: f64, area: f64, what: &str| {
            assert!(check::check(b).is_empty(), "{what}: {:?}", check::check(b));
            let (v, a) = (measure::volume(b), measure::area(b));
            assert!(
                (v - volume).abs() <= 1e-9 * volume,
                "{what}: volume {v} vs {volume}"
            );
            assert!(
                (a - area).abs() <= 1e-9 * area,
                "{what}: area {a} vs {area}"
            );
        };
        for side in [1.0, -1.0] {
            let mut b = Brep::new();
            let outer = half(&mut b, Vec3::ZERO, 3.0, side, false);
            b.add_solid(vec![outer]);
            b.pair_radial();
            assert_measures(&b, held(3.0), bounded(3.0), &format!("side {side}"));

            let mut b = Brep::new();
            let outer = half(&mut b, Vec3::ZERO, 3.0, side, false);
            let inner = half(&mut b, Vec3::new(-side, 0.0, 0.0), 1.0, side, true);
            b.add_solid(vec![outer, inner]);
            b.pair_radial();
            let what = format!("side {side} with a void");
            assert_measures(
                &b,
                held(3.0) - held(1.0),
                bounded(3.0) + bounded(1.0),
                &what,
            );
        }
    }
}

#[cfg(test)]
mod beside_tests {
    use super::*;
    use crate::geom::NurbsSurface;

    // A flat patch over the unit square, and an arc from side to side of it that rises past its upper side:
    // by less than the fit, it is kept to the side; by more, the patch does not hold it.
    #[test]
    fn a_spline_pcurve_within_a_box_keeps_to_its_side() {
        let ends = vec![0.0, 0.0, 1.0, 1.0];
        let net =
            [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)].map(|(x, y)| Vec3::new(x, y, 0.0));
        let net = NurbsSurface::new((1, 1), (ends.clone(), ends), (2, 2), net.to_vec(), None);
        let patch = Surface::Nurbs(Box::new(net.unwrap()));
        let within = extent(&patch).unwrap();
        assert_eq!(within, (Vec2::ZERO, Vec2::new(1.0, 1.0)));
        for (by, fits) in [(0.5 * SPLINE_FIT, true), (4.0 * SPLINE_FIT, false)] {
            let at = |k: usize| {
                let x = k as f64 / 8.0;
                Vec3::new(x, 0.9 + (0.1 + by) * 4.0 * x * (1.0 - x), 0.0)
            };
            let ts: Vec<f64> = (0..=8).map(|k| k as f64 / 8.0).collect();
            let on: Vec<Vec3> = (0..=8).map(at).collect();
            let curve = Curve::BSpline(BSpline::interpolate_at(&on, &ts).unwrap());
            let pts = [on[0], on[2], on[6], on[8]].map(|p| Vec2::new(p.x, p.y));
            let out = |s: &BSpline| s.control_points().iter().any(|p| p.y > 1.0);
            let free = fit_spline(&patch, &curve, (0.0, 1.0), &pts).unwrap();
            assert!(out(&free));
            let kept = fit_spline_within(&patch, &curve, (0.0, 1.0), &pts, 0.0, within);
            assert_eq!(kept.is_some(), fits, "{by:e}");
            if let Some(kept) = kept {
                assert!(!out(&kept) && off(&patch, &curve, &kept) <= 2.0 * SPLINE_FIT);
            }
        }
    }

    /// `(u + v, v², 0)` over `u` from −2 to 2 and `v` from 0 to 1: it folds on `v = 0`, its two ways
    /// there one.
    fn folding() -> Surface {
        let ctrl = [-2.0, 2.0].into_iter().flat_map(|u| {
            [(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)].map(|(v, y)| Vec3::new(u + v, y, 0.0))
        });
        let knots = (
            vec![-2.0, -2.0, 2.0, 2.0],
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        );
        let s = NurbsSurface::new((1, 2), knots, (2, 3), ctrl.collect(), None);
        Surface::Nurbs(Box::new(s.unwrap()))
    }

    /// The greatest distance of the spline's points on `s` from the curve.
    fn off(s: &Surface, c: &Curve, sp: &BSpline) -> f64 {
        let at = |k: i32| {
            let t = f64::from(k) / 4000.0;
            let q = spline_uv(sp, t);
            s.eval(q.x, q.y).dist(c.eval(t))
        };
        (0..=4000).map(at).fold(0.0, f64::max)
    }

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::BSpline(BSpline::new(1, vec![0.0, 0.0, 1.0, 1.0], vec![a, b]).unwrap())
    }

    /// The last point given stands 5e-8 on along the curve from its end, as a corner placed by other
    /// surfaces does: more than the fit, and less than the curve may stand off.
    #[test]
    fn a_curve_is_drawn_to_a_corner_that_stands_along_it_from_its_end() {
        let (s, e) = (folding(), 5e-8);
        let c = line(Vec3::new(0.0, 0.25, 0.0), Vec3::new(1.0, 0.25, 0.0));
        let pts: Vec<Vec2> = (0..=40)
            .map(|k| {
                Vec2::new(
                    f64::from(k) / 40.0 - 0.5 + if k == 40 { e } else { 0.0 },
                    0.5,
                )
            })
            .collect();
        assert!(fit_spline(&s, &c, (0.0, 1.0), &pts).is_none());
        let got = fit_spline_beside(&s, &c, (0.0, 1.0), &pts, 3.0 * SPLINE_FIT).unwrap();
        assert!(off(&s, &c, &got) <= tol::LINEAR);
        assert!(
            got.control_points().len() < 100,
            "{}",
            got.control_points().len()
        );
    }

    /// Beside the fold the damped steps stand still, and the halved ones come to the point.
    #[test]
    fn a_point_beside_a_fold_is_settled_on() {
        let s = folding();
        let (u, v) = (0.3, 1e-6);
        let p = s.eval(u, v);
        let from = Vec2::new(u - 2e-6, v + 3e-6);
        let got = settle_beside_fold(&s, p, from, 0.0).unwrap();
        assert!(got.dist(Vec2::new(u, v)) < 1e-9, "{got:?}");
        let damped = settle(&s, p, from, None, 0.0);
        assert!(
            damped.is_none_or(|q| q.dist(Vec2::new(u, v)) > 1e-7),
            "{damped:?}"
        );
    }

    // A seam that leaves the tip of a crease at the least of `v`'s side `v = 0`, where the sheet's two
    // slopes run one way, and is one with the crease for the first `LONG`: its other corner stands half the
    // tolerance off the sheet, midway to the crease. The slopes and how fast they part are those of a ring
    // that a meridian all but grazes. Moving a place across the way they run brings it no nearer the
    // corner for far less than the seam is long there, so the feet of the seam's points run on past the
    // tip and back: drawn through them it crosses itself.
    #[test]
    fn a_short_curve_from_a_tip_to_a_corner_off_the_sheet_does_not_turn_back() {
        const LONG: f64 = 1.5e-4;
        let (su, sv, part) = (0.668, -0.331, 0.49);
        let at = |q: Vec2| Point3::new(su * q.x + sv * q.y, part * q.x * q.y, 0.0);
        let (lo, hi) = (Vec2::new(-0.5, -0.3), Vec2::new(0.1, 0.0));
        let ctrl: Vec<Point3> = [lo.x, hi.x]
            .into_iter()
            .flat_map(|x| [lo.y, hi.y].map(|y| at(Vec2::new(x, y))))
            .collect();
        let knots = |a: f64, b: f64| vec![a, a, b, b];
        let knots = (knots(lo.x, hi.x), knots(lo.y, hi.y));
        let sheet = NurbsSurface::new((1, 1), knots, (2, 2), ctrl, None).unwrap();
        let s = Surface::Nurbs(Box::new(sheet));
        let way = Vec2::new(-0.038, 1.0) * (LONG / (sv - 0.038 * su));
        for off in [-0.5 * tol::LINEAR, 0.5 * tol::LINEAR] {
            let share = |k: usize| k as f64 / LEAST as f64;
            let pts: Vec<Vec2> = (0..=LEAST).map(|k| way * share(k)).collect();
            // Level at both its ends, as an end is eased to its corner.
            let ease = |x: f64| x * x * (3.0 - 2.0 * x);
            let on: Vec<Point3> = (0..=LEAST)
                .map(|k| at(pts[k]) + Vec3::Y * (off * ease(share(k))))
                .collect();
            // Its parameter is the length of its chords so far.
            let mut far = 0.0;
            let ts: Vec<f64> = (0..=LEAST)
                .map(|k| {
                    far += if k == 0 { 0.0 } else { on[k].dist(on[k - 1]) };
                    far
                })
                .collect();
            let curve = Curve::BSpline(BSpline::interpolate_at(&on, &ts).unwrap());
            let long = ts[LEAST];
            let aside = tol::LINEAR - SPLINE_FIT;
            let drawn = fit_spline_within(&s, &curve, (0.0, long), &pts, aside, (lo, hi)).unwrap();
            let mut last = f64::NEG_INFINITY;
            for k in 0..=1000 {
                let t = long * f64::from(k) / 1000.0;
                let q = spline_uv(&drawn, t);
                assert!(s.eval(q.x, q.y).dist(curve.eval(t)) <= tol::LINEAR);
                let along = q.dot(way);
                assert!(along > last, "{off:e}: back at {t:e}, {q:?}");
                last = along;
            }
        }
    }
}
