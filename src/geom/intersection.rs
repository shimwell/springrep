//! Intersection curves of surface pairs with no closed form: a cubic B-spline through points
//! refined onto both surfaces, with enough points that the spline stays within tolerance of both.

use crate::hash::HashMap;

use super::{BSpline, Curve, Surface, bspline::chord_params};
use crate::{
    Error, Result,
    math::{Point3, Transform, Vec2, Vec3},
    numeric::solve2,
    tol,
};

#[derive(Clone, Debug, PartialEq)]
pub struct IntersectionCurve {
    pub approx: BSpline,
    pub surfaces: [Surface; 2],
}

/// The shares of a cubic fit's span it is held to what it fits at, its ends among them where it does not
/// pass through its points there. Over a short span what the fit misses by is a quartic, but for terms of
/// a higher order in its length, and a quartic is fixed by its values at five places: nowhere on the
/// span is it more than 2.21 times the greatest at these, 1.87 where it is nothing at the ends (their
/// Lebesgue constants; Trefethen, "Approximation Theory and Approximation Practice", 2013, chapter 15).
/// So a fit held here to no more than `0.45·tol::LINEAR` is within the tolerance all along, to that order.
pub(crate) const QUARTERS: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

/// The distance from `p` to the nearest point of `s`.
pub(crate) fn distance_to(s: &Surface, p: Point3) -> f64 {
    let uv = s.project(p);
    s.eval(uv.x, uv.y).dist(p)
}

/// A point's parameters on each of two surfaces.
pub type UvPair = (Vec2, Vec2);

/// The point on both surfaces nearest `p`, by alternating tangent-plane steps. `None` where the
/// surfaces are tangent, so the step has no unique solution, or it does not converge.
pub(crate) fn refine_onto_both(a: &Surface, b: &Surface, p: Point3) -> Option<Point3> {
    refine(a, b, p, None, None).map(|r| r.0)
}

/// [`refine_onto_both`] from `hints`, the parameters of a point near `p` on each surface, and the
/// refined point's own parameters with it.
pub(crate) fn refine_onto_both_near(
    a: &Surface,
    b: &Surface,
    p: Point3,
    hints: Option<UvPair>,
) -> Option<(Point3, UvPair)> {
    refine_near(a, b, p, hints, None)
}

/// The point on both surfaces in the plane through `p` square to the unit `across`. Where a curve
/// turns sharply, the nearest point of the intersection can lie on another stretch of it; held to
/// the plane square to the curve's direction, the point stays between its neighbours.
pub(crate) fn refine_across(a: &Surface, b: &Surface, p: Point3, across: Vec3) -> Option<Point3> {
    refine(a, b, p, None, Some(across)).map(|r| r.0)
}

/// [`refine_across`] from `hints`, the parameters of a point near `p` on each surface, with no
/// fallback to a start from no parameters, which can settle on another branch.
pub(crate) fn refine_across_near(
    a: &Surface,
    b: &Surface,
    p: Point3,
    across: Vec3,
    hints: UvPair,
) -> Option<Point3> {
    refine(a, b, p, Some(hints), Some(across)).map(|r| r.0)
}

/// [`cross_roots`] from `x`'s own parameters on each surface: every point of both surfaces on the
/// line through `x` across the curve `dir`, out to `reach` either way.
pub(crate) fn roots_across(
    a: &Surface,
    b: &Surface,
    x: Point3,
    dir: Vec3,
    reach: f64,
) -> Vec<Point3> {
    roots_across_near(a, b, x, dir, (a.project(x), b.project(x)), reach)
}

/// [`roots_across`] from parameters near `x`'s on each surface.
pub(crate) fn roots_across_near(
    a: &Surface,
    b: &Surface,
    x: Point3,
    dir: Vec3,
    hints: UvPair,
    reach: f64,
) -> Vec<Point3> {
    cross_roots(a, b, x, dir, hints, reach)
        .into_iter()
        .map(|r| r.0)
        .collect()
}

/// The points on both surfaces along the line through `x` across the curve: square to `dir` in
/// `a`'s tangent plane, out to `reach` either way, nearest first. Where the surfaces cross at a
/// tiny angle a Newton step's error is the gap's over that angle, and the steps wander; the gap
/// from `a` to `b` along the line changes sign at each crossing, and halving the bracket finds it
/// however small the angle.
fn cross_roots(
    a: &Surface,
    b: &Surface,
    x: Point3,
    dir: Vec3,
    hints: UvPair,
    reach: f64,
) -> Vec<(Point3, UvPair)> {
    let ua = a.project_near(x, hints.0);
    let w = a.normal(ua.x, ua.y).cross(dir).unit_or_zero();
    if w.norm() == 0.0 || reach.is_nan() || reach <= 0.0 {
        return Vec::new();
    }
    // The feet are carried on from the hints, not searched for over the whole of each surface:
    // a root is kept only where its point is checked to lie on `b`, and beside a root the foot
    // from the hint is the nearest.
    let at = |s: f64| {
        let (ua, q, _) = a.project_onward_at(x + w * s, hints.0);
        let (ub, qb, nb) = b.project_onward_at(q, hints.1);
        ((q - qb).dot(nb), q, (ua, ub))
    };
    // A grid finer near `x`, a fifth wider each step, out to `reach` either way.
    let mut grid = vec![0.0];
    let mut s = 1e-6_f64.min(reach);
    while s <= reach {
        grid.push(s);
        grid.insert(0, -s);
        s *= 1.2;
    }
    let g: Vec<f64> = grid.iter().map(|&s| at(s).0).collect();
    let root = |mut lo: f64, mut hi: f64| {
        let below = at(lo).0 < 0.0;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (at(mid).0 < 0.0) == below {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let mut found = Vec::new();
    for k in 0..grid.len() - 1 {
        if (g[k] < 0.0) != (g[k + 1] < 0.0) {
            found.push(root(grid[k], grid[k + 1]));
        } else if k > 0 && g[k].abs() < g[k - 1].abs() && g[k].abs() <= g[k + 1].abs() {
            // Two crossings close together (the two sides of a thin lens) can fall between
            // samples; the gap's least magnitude between the neighbours shows them.
            let (mut lo, mut hi) = (grid[k - 1], grid[k + 1]);
            let gr = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..80 {
                let (x1, x2) = (hi - gr * (hi - lo), lo + gr * (hi - lo));
                if at(x1).0.abs() <= at(x2).0.abs() {
                    hi = x2;
                } else {
                    lo = x1;
                }
            }
            let sm = 0.5 * (lo + hi);
            if (at(sm).0 < 0.0) != (g[k] < 0.0) {
                found.push(root(grid[k - 1], sm));
                found.push(root(sm, grid[k + 1]));
            }
        }
    }
    let mut out: Vec<(f64, Point3, UvPair)> = found
        .into_iter()
        .map(|s| {
            let (_, q, uv) = at(s);
            (s.abs(), q, uv)
        })
        .filter(|(_, q, uv)| b.eval(uv.1.x, uv.1.y).dist(*q) <= tol::LINEAR)
        .collect();
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    out.into_iter().map(|(_, q, uv)| (q, uv)).collect()
}

/// The second derivative of a patch's height along the two tangent
/// directions. Pull the directions back through the patch differential
/// before applying its second derivatives. A singular chart gives no
/// reliable test for a saddle.
fn height_form(s: &super::NurbsSurface, uv: Vec2, n: Vec3, axes: [Vec3; 2]) -> Option<[f64; 3]> {
    let [_, x, y, xx, xy, yy] = s.d2(uv.x, uv.y);
    let c = x.cross(y);
    let det = c.dot(c);
    if det <= f64::EPSILON * x.dot(x) * y.dot(y) {
        return None;
    }
    let [e, f] = axes.map(|t| Vec2::new(t.cross(y).dot(c) / det, x.cross(t).dot(c) / det));
    let h = |p: Vec2, q: Vec2| {
        n.dot(xx * (p.x * q.x) + xy * (p.x * q.y + p.y * q.x) + yy * (p.y * q.y))
    };
    Some([h(e, e), h(e, f), h(f, f)])
}

/// Use the same curvature test as for a crossing, here at the local
/// parameters of a step that can still be approaching the saddle.
fn saddle_gap(a: &super::NurbsSurface, b: &super::NurbsSurface, uv: UvPair, n: Vec3) -> bool {
    let e = n.any_perpendicular().unit_or_zero();
    let axes = [e, n.cross(e)];
    let (Some([x, y, z]), Some([p, q, r])) =
        (height_form(a, uv.0, n, axes), height_form(b, uv.1, n, axes))
    else {
        return false;
    };
    let (xx, xy, yy) = (x - p, y - q, z - r);
    let mid = 0.5 * (xx + yy);
    let spread = (0.25 * (xx - yy).powi(2) + xy * xy).sqrt();
    let most = spread + mid.abs();
    spread - mid.abs() > 1e-3 * most && most >= 1e-3
}

/// The point of both surfaces about `step` on from the one at `uv`, found on `a`: the zero contour
/// of the gap from `a` to `b` over `a`'s parameters, reached by Newton steps along the gap's
/// gradient from the point `step` ahead. Where the surfaces are nearly tangent the nearest point
/// of both to a point ahead can lie across a thin lens; held to `a` and moved only square to the
/// contour, the step stays on its own side.
pub(crate) fn refine_on_contour(
    a: &Surface,
    b: &Surface,
    (ua, ub): UvPair,
    step: Vec3,
) -> Option<(Point3, UvPair)> {
    let (_, su, sv) = a.d1(ua.x, ua.y);
    let (du, dv) = solve2(
        su.dot(su),
        su.dot(sv),
        sv.dot(su),
        sv.dot(sv),
        su.dot(step),
        sv.dot(step),
    )?;
    // Past a bounded surface's parameter range its evaluation extrapolates, which no projection
    // onto it would return. A periodic parameter runs on across its seam instead: taken back into
    // its range, it is inside.
    let wrap = |uv: Vec2| match a {
        Surface::Nurbs(s) => {
            let ((u0, _), (v0, _)) = s.domain();
            let back =
                |x: f64, lo: f64, per: Option<f64>| per.map_or(x, |p| lo + (x - lo).rem_euclid(p));
            Vec2::new(back(uv.x, u0, s.u_period()), back(uv.y, v0, s.v_period()))
        }
        _ => uv,
    };
    let inside = |uv: Vec2| match a {
        Surface::Nurbs(s) => {
            let ((u0, u1), (v0, v1)) = s.domain();
            (u0..=u1).contains(&uv.x) && (v0..=v1).contains(&uv.y)
        }
        _ => true,
    };
    let mut uv = wrap(Vec2::new(ua.x + du, ua.y + dv));
    let mut hb = ub;
    // The gap is settled to rounding, not to the tolerance: across the contour a point is placed
    // only to the gap's error over its slope, the sine between the surfaces, which here is tiny.
    let mut best: Option<(f64, Point3, UvPair)> = None;
    for _ in 0..40 {
        if !inside(uv) {
            break;
        }
        let (q, su, sv) = a.d1(uv.x, uv.y);
        hb = b.project_onward_at(q, hb).0;
        let qb = b.eval(hb.x, hb.y);
        let nb = b.normal(hb.x, hb.y);
        // On a tight turn beside a saddle, even a gap at world
        // rounding can move the contour by a whole step. Measure
        // both heights about q when a hundredth of a step across
        // the contour changes the gap by less than that rounding.
        // A long step can land at the start of a much tighter turn:
        // keep the lateral error below a tenth of a tolerance too.
        let mut limit = 1e-14 * (1.0 + q.norm());
        // In a band of contact the normals can stay parallel across
        // the step. There is no resolvable turn to follow there.
        let tilt = su.cross(sv).unit_or_zero().cross(nb);
        let g = if let (Surface::Nurbs(x), Surface::Nurbs(y)) = (a, b)
            && let change = (0.01 * step.norm()).min(0.1 * tol::LINEAR) * tilt.norm()
            && change > 0.
            && change < limit
            && tilt.dist(a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y))) > tol::ANGULAR
            && saddle_gap(x, y, (uv, hb), nb)
        {
            limit = change;
            x.height_from(uv.x, uv.y, q, nb) - y.height_from(hb.x, hb.y, q, nb)
        } else {
            (q - qb).dot(nb)
        };
        // Off `b`'s edge its nearest point is on the boundary and the gap is not a distance.
        let on_b = q.dist(qb) <= g.abs() + 1e-3 * tol::LINEAR;
        if best.as_ref().is_some_and(|b| g.abs() >= b.0) {
            break;
        }
        best = on_b.then_some((g.abs(), q, (uv, hb)));
        if g.abs() <= limit {
            break;
        }
        let grad = Vec2::new(su.dot(nb), sv.dot(nb));
        let g2 = grad.dot(grad);
        if g2 <= f64::MIN_POSITIVE {
            break;
        }
        uv = wrap(Vec2::new(uv.x - grad.x * g / g2, uv.y - grad.y * g / g2));
    }
    best.filter(|b| b.0 <= 1e-3 * tol::LINEAR)
        .map(|b| (b.1, b.2))
}

fn refine_near(
    a: &Surface,
    b: &Surface,
    p: Point3,
    hints: Option<UvPair>,
    across: Option<Vec3>,
) -> Option<(Point3, UvPair)> {
    // Where surfaces nearly coincide the hints can lead the steps astray; the global start is
    // the fallback.
    refine(a, b, p, hints, across).or_else(|| hints.and_then(|_| refine(a, b, p, None, across)))
}

fn refine(
    a: &Surface,
    b: &Surface,
    p: Point3,
    hints: Option<UvPair>,
    across: Option<Vec3>,
) -> Option<(Point3, UvPair)> {
    refine_to(a, b, p, hints, across, false)
}

// The two tangent planes at the feet give the correction across the
// intersection. Along the projection of nb into the first plane, a
// displacement changes the second signed gap by sin(angle) times its
// length. Do not amplify rounding or assign a direction at tangency.
fn lateral(p: Point3, (qa, na): (Point3, Vec3), (qb, nb): (Point3, Vec3)) -> Option<f64> {
    let sine = na.cross(nb).norm();
    if sine <= tol::TANGENT {
        return None;
    }
    let residual = nb.dot(qb - p) - na.dot(qa - p) * na.dot(nb);
    let round = 16. * f64::EPSILON * (1. + p.norm());
    (round <= 0.125 * tol::LINEAR * sine).then(|| (residual.abs() - round).max(0.) / sine)
}

fn refine_to(
    a: &Surface,
    b: &Surface,
    p: Point3,
    mut hints: Option<UvPair>,
    across: Option<Vec3>,
    fit_splines: bool,
) -> Option<(Point3, UvPair)> {
    let mut x = p;
    for _ in 0..100 {
        let at = |s: &Surface, hint: Option<Vec2>| match hint {
            Some(h) => s.project_onward_at(x, h),
            None => {
                let uv = s.project(x);
                (uv, s.eval(uv.x, uv.y), s.normal(uv.x, uv.y))
            }
        };
        let (ua, qa, na) = at(a, hints.map(|h| h.0));
        let (ub, qb, nb) = at(b, hints.map(|h| h.1));
        hints = Some((ua, ub));
        if qa.dist(x) <= 1e-3 * tol::LINEAR
            && qb.dist(x) <= 1e-3 * tol::LINEAR
            && (!fit_splines
                || lateral(x, (qa, na), (qb, nb)).is_none_or(|d| d <= 0.01 * tol::LINEAR))
        {
            return Some((x, (ua, ub)));
        }
        let (ra, rb) = (na.dot(qa - x), nb.dot(qb - x));
        let step = match across {
            None => {
                let (l1, l2) = solve2(na.dot(na), na.dot(nb), nb.dot(na), nb.dot(nb), ra, rb)?;
                na * l1 + nb * l2
            }
            Some(t) => {
                let det = na.dot(nb.cross(t));
                if det.abs() <= 1e-14 {
                    return None;
                }
                let rt = t.dot(p - x);
                (nb.cross(t) * ra + t.cross(na) * rb + na.cross(nb) * rt) * (1.0 / det)
            }
        };
        x += step;
        // A step that stalls off a surface means that surface's nearest point is on its boundary,
        // where its normal no longer points at `x`: there is no meeting there.
        if step.norm() <= 1e-15 * (1.0 + x.norm()) {
            let near = 1e-2 * tol::LINEAR;
            return (qa.dist(x) <= near && qb.dist(x) <= near).then_some((x, (ua, ub)));
        }
    }
    None
}

/// A point of a branch with its parameters on both surfaces, from which nearby points project.
#[derive(Clone, Copy)]
struct Node {
    p: Point3,
    uv: UvPair,
}

/// Near a tangency, distance to either sheet can be much smaller than
/// distance to the intersection. Work in coordinates about the shallower
/// end: subtracting the squared radius from a squared length in world
/// coordinates loses the small change across a cluster of nearby nodes.
struct CylinderCut<'a> {
    cylinder: &'a super::Cylinder,
    local: super::NurbsSurface,
    origin: Point3,
    radial: Vec3,
    first: bool,
}

impl<'a> CylinderCut<'a> {
    fn new(a: &'a Surface, b: &'a Surface, points: &[Point3]) -> Option<Self> {
        let (cylinder, patch, first) = match (a, b) {
            (Surface::Cylinder(c), Surface::Nurbs(n)) => (c, n, false),
            (Surface::Nurbs(n), Surface::Cylinder(c)) => (c, n, true),
            _ => return None,
        };
        if patch.u_period().is_some() || patch.v_period().is_some() {
            return None;
        }
        let axis = cylinder.frame.z;
        let anchor = |p: Point3| {
            let d = p - cylinder.frame.origin;
            let r = d - axis * d.dot(axis);
            // With a nonzero gap at a near contact the actual contour
            // can turn away from the given end. Do not pull a fit
            // through that end onto a different branch.
            let round = 4. * f64::EPSILON * (p.norm() + cylinder.radius);
            if (r.norm() - cylinder.radius).abs() > round {
                return None;
            }
            let uv = patch.project(p);
            let (q, u, v) = patch.d1(uv.x, uv.y);
            let normal = u.cross(v).unit()?;
            (p.dist(q) <= round).then_some((p, r, r.cross(normal).norm()))
        };
        // Just past a saddle neither end need be tangent. Use the
        // shallower end if both ends lie on the contour to rounding.
        // Otherwise retain only the exact tangent anchor.
        let ends = [*points.first()?, *points.last()?].map(anchor);
        let (origin, radial, _) = match ends {
            [Some(l), Some(r)] => {
                if l.2 <= r.2 {
                    l
                } else {
                    r
                }
            }
            _ => ends
                .into_iter()
                .flatten()
                .find(|x| x.2 <= tol::ANGULAR * cylinder.radius)?,
        };
        let local = patch
            .with_control_points(patch.control_points().iter().map(|&p| p - origin).collect())
            .ok()?;
        Some(Self {
            cylinder,
            local,
            origin,
            radial,
            first,
        })
    }

    /// Newton along the more transverse parameter line, or across
    /// the cut in the tangent plane if both lines run along it.
    /// Keep only an improving solve within the patch, to rounding.
    fn point(&self, (a, b): UvPair) -> Option<Point3> {
        let mut w = if self.first { a } else { b };
        let ((u0, u1), (v0, v1)) = self.local.domain();
        let axis = self.cylinder.frame.z;
        let radius = self.cylinder.radius;
        let offset = 0.5 * (self.radial.norm2() - radius * radius);
        let mut last = f64::INFINITY;
        let mut best = None;
        for _ in 0..12 {
            if !(u0..=u1).contains(&w.x) || !(v0..=v1).contains(&w.y) {
                break;
            }
            let (q, du, dv) = self.local.d1(w.x, w.y);
            let d = q - axis * q.dot(axis);
            let gap = self.radial.dot(d) + 0.5 * d.norm2() + offset;
            if gap.abs() >= last {
                break;
            }
            last = gap.abs();
            let r = self.radial + d;
            let (i, j) = (r.dot(du), r.dot(dv));
            let (u, v) = (du.norm(), dv.norm());
            if u == 0. || v == 0. || (i.abs() / u).max(j.abs() / v) <= tol::TANGENT * radius {
                break;
            }
            let p = self.origin + q;
            if gap.abs() <= 4. * f64::EPSILON * radius * (p.norm() + radius) {
                best = Some(p);
            }
            // Hold one parameter fixed when the other moves at least
            // as far across the cut as along it. Otherwise the travel
            // along the cut can dwarf the error we want to measure.
            let along_u = i.abs() * v >= j.abs() * u;
            let dir = if along_u { du } else { dv };
            let n = du.cross(dv);
            let tangent = n.cross(r);
            if n.norm() > POLE * u * v && dir.dot(tangent).abs() > dir.cross(tangent).norm() {
                // Express the projection of the radial vector onto
                // the tangent plane in the two patch derivatives.
                let step = gap / tangent.norm2();
                let delta = Vec2::new(r.dot(dv.cross(n)), r.dot(n.cross(du))) * step;
                let next = w - delta;
                if (u0..=u1).contains(&next.x) && (v0..=v1).contains(&next.y) {
                    w = next;
                    continue;
                }
            }
            if along_u {
                w.x -= gap / i;
            } else {
                w.y -= gap / j;
            }
        }
        best
    }
}

/// The values of u and of v along whose lines spline surface `s` is C¹ at most, inside its
/// parameters, each with whether it is C⁰ there: knots of a parameter that is not periodic,
/// repeated at least as often as its degree less one, and C⁰ where as often as the degree. A curve
/// on the surface turns its curvature across such a line, and across a C⁰ one, where the surface
/// may crease, its tangent too; a cubic C² through its points can follow either only by ringing
/// about it. None for any other surface.
pub(crate) fn creases(s: &Surface) -> [Vec<(f64, bool)>; 2] {
    // An extrusion's lines along `v` stand at its curve's knots along `u`; a surface of
    // revolution's circles at its meridian's knots along `v`; a ruled surface's lines at either
    // of its curves' knots: a transom's inside swept from a cubic whose spans meet C¹ has its
    // curvature jump along each. Planes, cylinders, cones, spheres and tori are smooth throughout.
    match s {
        Surface::Extrusion(e) => return [curve_creases(&e.curve), Vec::new()],
        Surface::Revolution(r) => return [Vec::new(), curve_creases(&r.curve)],
        // A ruled surface's lines along `v` at either curve's knots, mapped to its `u` from 0 to 1.
        Surface::Ruled(r) => {
            let map = |c: &Curve, (t0, t1): (f64, f64)| -> Vec<(f64, bool)> {
                curve_creases(c)
                    .into_iter()
                    .map(|(t, c0)| ((t - t0) / (t1 - t0), c0))
                    .filter(|&(u, _)| u > 0.0 && u < 1.0)
                    .collect()
            };
            let mut along = map(&r.a, r.a_range);
            along.extend(map(&r.b, r.b_range));
            along.sort_by(|x, y| x.0.total_cmp(&y.0));
            along.dedup_by(|x, y| x.0 == y.0);
            return [along, Vec::new()];
        }
        _ => {}
    }
    let Surface::Nurbs(n) = s else {
        return [Vec::new(), Vec::new()];
    };
    let (degrees, knots, domain) = (n.degrees(), n.knots(), n.domain());
    let periodic = [n.u_period().is_some(), n.v_period().is_some()];
    let along = |k: usize| {
        let (d, kn, (lo, hi)) = [
            (degrees.0, knots.0, domain.0),
            (degrees.1, knots.1, domain.1),
        ][k];
        let mut out = Vec::new();
        if periodic[k] {
            return out;
        }
        let mut i = 0;
        while i < kn.len() {
            let j = kn[i..].iter().take_while(|&&x| x == kn[i]).count();
            if j + 1 >= d.max(2) && kn[i] > lo && kn[i] < hi {
                out.push((kn[i], j >= d));
            }
            i += j;
        }
        out
    };
    [along(0), along(1)]
}

/// The parameters inside a spline curve's domain at which it is C¹ at most, as [`creases`] gives
/// a surface's, each with whether it is only C⁰ there; none for a curve without knots.
fn curve_creases(c: &Curve) -> Vec<(f64, bool)> {
    let (d, kn): (usize, &[f64]) = match c {
        Curve::BSpline(b) if !b.is_periodic() => (b.degree(), b.knots()),
        Curve::Intersection(i) if !i.approx.is_periodic() => (i.approx.degree(), i.approx.knots()),
        Curve::Nurbs(n) if n.period().is_none() => (n.degree(), n.knots()),
        _ => return Vec::new(),
    };
    let (lo, hi) = c.domain();
    let mut out = Vec::new();
    let mut i = 0;
    while i < kn.len() {
        let j = kn[i..].iter().take_while(|&&x| x == kn[i]).count();
        if j + 1 >= d.max(2) && kn[i] > lo && kn[i] < hi {
            out.push((kn[i], j >= d));
        }
        i += j;
    }
    out
}

/// Where the branch between nodes `n0` and `n1` crosses the line on which `off` is zero, `off`
/// being of opposite signs at the two: the fraction of the chord between them and the point on
/// both surfaces there, found by halving along the chord, each point refined onto both surfaces in
/// the plane square to the chord. None where a point does not refine.
fn knot_crossing(
    a: &Surface,
    b: &Surface,
    (n0, n1): (&Node, &Node),
    off: &dyn Fn(&Node) -> f64,
) -> Option<(f64, Node)> {
    let chord = n1.p - n0.p;
    let (len, dir) = (chord.norm(), chord.unit()?);
    let (mut lo, mut hi, mut below) = (0.0, 1.0, off(n0) < 0.0);
    let mut best = None;
    while (hi - lo) * len > 1e-4 * tol::LINEAR {
        let f = 0.5 * (lo + hi);
        let (p, uv) = refine(a, b, n0.p.lerp(n1.p, f), Some(n0.uv), Some(dir))?;
        let n = Node { p, uv };
        let g = off(&n);
        best = Some((f, n));
        if g == 0.0 {
            break;
        }
        if (g < 0.0) == below {
            lo = f;
            below = g < 0.0;
        } else {
            hi = f;
        }
    }
    best
}

/// How small the cross product of a surface's two derivatives is at a pole or an apex, as a
/// share of the square of the longer: there the surface has no one normal.
const POLE: f64 = 1e-9;

/// What a branch too short to fit a curve through is refused with.
pub(crate) const SHORT_BRANCH: &str = "an intersection branch is shorter than the tolerance";

/// Points that refine onto one place are one point; a branch shorter than the tolerance has no
/// curve to fit.
fn distinct(nodes: Vec<Node>, closed: bool) -> Result<Vec<Node>> {
    let mut out: Vec<Node> = Vec::with_capacity(nodes.len());
    let count = nodes.len();
    for (i, n) in nodes.into_iter().enumerate() {
        if out.last().is_none_or(|q| q.p.dist(n.p) > tol::LINEAR) {
            out.push(n);
        } else if !closed && i + 1 == count && out.len() > 1 {
            // An open curve ends at its last node, where it is cut off: the point beside it goes.
            *out.last_mut().expect("checked") = n;
        }
    }
    while closed && out.len() > 1 && out[0].p.dist(out[out.len() - 1].p) <= tol::LINEAR {
        out.pop();
    }
    if out.len() < if closed { 3 } else { 2 } {
        return Err(Error::Numerical(SHORT_BRANCH.into()));
    }
    Ok(out)
}

/// The nodes with each that would turn the polyline back on itself dropped. Where two surfaces
/// cross at a tiny angle θ, a point on both to within ε is placed across the curve only to within
/// ε/θ, so neighbouring points can zigzag across that band; an interpolant through them folds back
/// on itself. A traced branch never reverses between neighbouring points, so a node whose chords
/// to the nodes either side of it point against each other is scatter, and every point of the band
/// is on both surfaces.
fn forward(nodes: Vec<Node>, closed: bool) -> Result<Vec<Node>> {
    let mut out: Vec<Node> = Vec::with_capacity(nodes.len());
    for n in nodes {
        while out.len() >= 2 {
            let (p0, p1) = (out[out.len() - 2].p, out[out.len() - 1].p);
            if (p1 - p0).dot(n.p - p1) >= 0.0 {
                break;
            }
            out.pop();
        }
        out.push(n);
    }
    distinct(out, closed)
}

/// The distance from `p` to the span `[lo, hi]` of `c`, by Newton steps from the fraction `f` of it,
/// where `first` is `c.eval_ders(lo + (hi - lo) * f, 2)`, which the caller has already.
fn span_distance(c: &BSpline, p: Point3, (lo, hi): (f64, f64), f: f64, first: [Point3; 3]) -> f64 {
    let mut t = lo + (hi - lo) * f;
    for k in 0..8 {
        let [q, d1, d2] = if k == 0 { first } else { c.eval_ders(t, 2) };
        let r = q - p;
        let df = d1.norm2() + r.dot(d2);
        if df <= 0.0 {
            break;
        }
        let next = (t - r.dot(d1) / df).clamp(lo, hi);
        let done = (next - t).abs() <= 1e-14 * (hi - lo);
        t = next;
        if done {
            break;
        }
    }
    c.eval(t).dist(p)
}

/// Moves `uv`, where it is on one of a surface's C⁰ `lines` to rounding, just off the line on the
/// side `from` is on. The surface's normal turns across the line, and on it is one side's alone.
fn onto_side(uv: &mut Vec2, from: Vec2, lines: &[Vec<(f64, bool)>; 2]) {
    let [u_lines, v_lines] = lines;
    for (at, from, lines) in [(&mut uv.x, from.x, u_lines), (&mut uv.y, from.y, v_lines)] {
        for &(x, _) in lines.iter().filter(|&&(_, c0)| c0) {
            let nudge = 1e-11 * x.abs().max(1.0);
            if (*at - x).abs() <= nudge && (from - x).abs() > nudge {
                *at = x + nudge.copysign(from - x);
            }
        }
    }
}

/// Fitting is internal: a failure in it is numerical, not the caller's input.
fn numerical(e: Error) -> Error {
    match e {
        Error::InvalidInput(m) => Error::Numerical(format!("intersection curve: {m}")),
        other => other,
    }
}

impl IntersectionCurve {
    /// The stretch of the curve over `range` from `ends[0]` to `ends[1]`, fitted again through
    /// twice as many of its points each time until it lies within `within` of both surfaces at the
    /// quarters of every span ([`QUARTERS`]). `None` where it does not before its points stand no further apart
    /// than the tolerance.
    pub(crate) fn within(
        &self,
        range: (f64, f64),
        ends: [Point3; 2],
        within: f64,
    ) -> Option<IntersectionCurve> {
        let mut ts = self.approx.breakpoints(range.0, range.1);
        let [a, b] = &self.surfaces;
        loop {
            let mut pts = Vec::with_capacity(ts.len());
            pts.extend(ts.iter().map(|&t| self.approx.eval(t)));
            let last = pts.len() - 1;
            (pts[0], pts[last]) = (ends[0], ends[1]);
            let made = IntersectionCurve::fit(&pts, a.clone(), b.clone(), false).ok()?;
            let (lo, hi) = made.approx.domain();
            let spans = made.approx.breakpoints(lo, hi);
            let holds = |t: f64| {
                let p = made.approx.eval(t);
                self.surfaces.iter().all(|s| distance_to(s, p) <= within)
            };
            if (spans.windows(2))
                .all(|w| (QUARTERS[1..4].iter()).all(|f| holds(w[0] + (w[1] - w[0]) * f)))
            {
                return Some(made);
            }
            if pts.windows(2).all(|w| w[0].dist(w[1]) <= tol::LINEAR) {
                return None;
            }
            ts = (ts.windows(2))
                .flat_map(|w| [w[0], 0.5 * (w[0] + w[1])])
                .chain([ts[last]])
                .collect();
        }
    }

    /// The curve through `points`, which lie near both surfaces in order along their
    /// intersection; `closed` joins the last back to the first.
    pub fn fit(
        points: &[Point3],
        a: Surface,
        b: Surface,
        closed: bool,
    ) -> Result<IntersectionCurve> {
        IntersectionCurve::fit_near(points, None, a, b, closed)
    }

    /// [`IntersectionCurve::fit`] with each point's parameters on the two surfaces, when known.
    pub fn fit_near(
        points: &[Point3],
        uvs: Option<&[UvPair]>,
        a: Surface,
        b: Surface,
        closed: bool,
    ) -> Result<IntersectionCurve> {
        let failed = || Error::Numerical("intersection point did not converge".into());
        let node = |p: Point3, near: Option<(Vec2, Vec2)>| {
            let uv = match near {
                Some((ha, hb)) => (a.project_near(p, ha), b.project_near(p, hb)),
                None => (a.project(p), b.project(p)),
            };
            Node { p, uv }
        };
        // A shallow plane cut can be far from the point even when both
        // surfaces are close. With parallel rulings the plane cuts
        // across them all at the same angle. With varying rulings a
        // nearby one may lie in the plane and give no unique section.
        let section = match (&a, &b) {
            (Surface::Plane(p), Surface::Nurbs(s)) | (Surface::Nurbs(s), Surface::Plane(p)) => s
                .ruled_along()
                .filter(|dir| dir.dot(p.frame.z).abs() > tol::TANGENT)
                .map(|_| (p, s, s.degrees().0 == 1 && s.counts().0 == 2)),
            _ => None,
        };
        let cylinder = (!closed)
            .then(|| CylinderCut::new(&a, &b, points))
            .flatten();
        let cut = |(ua, ub): UvPair| {
            if let Some(c) = &cylinder {
                return c.point((ua, ub));
            }
            let (p, s, along_u) = section?;
            let uv = if matches!(a, Surface::Nurbs(_)) {
                ua
            } else {
                ub
            };
            let ((u, x), (v, y)) = s.domain();
            let (start, end) = if along_u {
                (s.eval(u, uv.y), s.eval(x, uv.y))
            } else {
                (s.eval(uv.x, v), s.eval(uv.x, y))
            };
            let height = |q: Point3| (q - p.frame.origin).dot(p.frame.z);
            let (h, k) = (height(start), height(end));
            (h * k <= 0. && (h - k).abs() > tol::TANGENT * start.dist(end))
                .then(|| start.lerp(end, h / (h - k)))
        };
        // At a tangent patch boundary or along a stretch of contact
        // the trace is held by the boundary or by the walk. Moving the
        // fit toward the intersection of the extended tangent planes
        // can pull it off the patch or across the contact band.
        let splines = if let (Surface::Nurbs(x), Surface::Nurbs(y)) = (&a, &b) {
            let at_side = |s: &super::NurbsSurface, uv: Vec2, p: Point3| {
                let ((u0, u1), (v0, v1)) = s.domain();
                (s.u_period().is_none()
                    && [u0, u1]
                        .iter()
                        .any(|&a| s.eval(a, uv.y).dist(p) <= tol::LINEAR))
                    || (s.v_period().is_none()
                        && [v0, v1]
                            .iter()
                            .any(|&b| s.eval(uv.x, b).dist(p) <= tol::LINEAR))
            };
            let at = |i: usize| node(points[i], uvs.map(|x| x[i])).uv;
            let tangent = |(u, v): UvPair| {
                a.normal(u.x, u.y).cross(b.normal(v.x, v.y)).norm() <= tol::TANGENT
            };
            // A few very short steps can be tangent even at an
            // isolated crossing. Look for a run on the scale where
            // a turn of radius RESOLVED departs from its tangent by
            // a linear tolerance (squared length / radius).
            let mut start = None;
            !(0..points.len()).any(|i| {
                let (u, v) = at(i);
                if !tangent((u, v)) {
                    start = None;
                    return false;
                }
                let p = points[i];
                let end = !closed && (i == 0 || i + 1 == points.len());
                (end && (at_side(x, u, p) || at_side(y, v, p)))
                    || p.dist(*start.get_or_insert(p)).powi(2) >= tol::LINEAR * tol::RESOLVED
            })
        } else {
            false
        };
        let across = |n: &Node| {
            let foot = |s: &Surface, w: Vec2| (s.eval(w.x, w.y), s.normal(w.x, w.y));
            lateral(n.p, foot(&a, n.uv.0), foot(&b, n.uv.1))
        };
        let gap_at = |m: Point3, (ua, ub): UvPair| {
            let off = a.eval(ua.x, ua.y).dist(m).max(b.eval(ub.x, ub.y).dist(m));
            cut((ua, ub)).map_or(off, |q| off.max(m.dist(q)))
        };
        let gap = |m: Point3, near: UvPair| gap_at(m, node(m, Some(near)).uv);
        // The direction the branch runs at a point.
        let heading = |n: &Node| {
            let (ua, ub) = n.uv;
            a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y))
        };
        // Whether both surfaces have a normal at parameters `uv`, to tell the branch's direction
        // by: at a pole or an apex, where a surface's two derivatives span no plane, every
        // meridian that comes to the point has a normal of its own, and the one the surface
        // gives there says nothing of the branch.
        let regular = |(ua, ub): UvPair| {
            let plane = |s: &Surface, uv: Vec2| {
                let (_, du, dv) = s.d1(uv.x, uv.y);
                du.cross(dv).norm() > POLE * du.norm().max(dv.norm()).powi(2)
            };
            plane(&a, ua) && plane(&b, ub)
        };
        // Where the surfaces touch, refinement has no unique step; a point there already within
        // half the tolerance of both is as near as the fit needs.
        let on_both = |p: Point3, hint: Option<UvPair>| {
            let n = node(p, hint);
            a.eval(n.uv.0.x, n.uv.0.y).dist(p) <= 0.5 * tol::LINEAR
                && b.eval(n.uv.1.x, n.uv.1.y).dist(p) <= 0.5 * tol::LINEAR
        };
        // Where the surfaces lie within the tolerance of each other across a strip, the
        // intersection is anywhere in it; the point halfway between `x`'s feet on the two, settled
        // a few times, is on both when the strip reaches it.
        let between = |x: Point3, hint: Option<UvPair>| {
            let mut q = x;
            let mut h = hint;
            for _ in 0..4 {
                let (ua, ub) = node(q, h).uv;
                h = Some((ua, ub));
                q = a.eval(ua.x, ua.y).lerp(b.eval(ub.x, ub.y), 0.5);
            }
            on_both(q, h).then(|| node(q, h))
        };
        // An open curve's ends are where it is cut off, at vertices it must reach: refinement slides
        // a point along the curve onto both surfaces, so an end already on both stays put.
        let last = points.len().saturating_sub(1);
        let mut nodes: Vec<Node> = points
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                let hint = uvs.map(|u| u[i]);
                let exact = |p: Point3| {
                    let n = node(p, hint);
                    a.eval(n.uv.0.x, n.uv.0.y).dist(p) <= 1e-2 * tol::LINEAR
                        && b.eval(n.uv.1.x, n.uv.1.y).dist(p) <= 1e-2 * tol::LINEAR
                };
                if !closed && (i == 0 || i == last) && exact(p) {
                    return Ok(node(p, hint));
                }
                splines
                    .then(|| refine_to(&a, &b, p, hint, None, true))
                    .flatten()
                    .or_else(|| refine_near(&a, &b, p, hint, None))
                    .map(|(p, uv)| Node { p, uv })
                    .or_else(|| on_both(p, hint).then(|| node(p, hint)))
                    .or_else(|| between(p, hint))
                    .ok_or_else(failed)
            })
            .collect::<Result<_>>()?;
        // Closely spaced points can be within tolerance of the cut on
        // alternating sides. Interpolating through them magnifies their
        // offsets in the long spans next to them. Put interior points
        // on the section itself. For a correction larger than the
        // tolerance, require a forward turn between the neighbours.
        if section.is_some() || cylinder.is_some() {
            for (i, n) in nodes.iter_mut().enumerate() {
                if (closed || (i != 0 && i != last))
                    && let Some(p) = cut(n.uv)
                    && (p.dist(n.p) <= tol::LINEAR
                        || (p - points[(i + last) % points.len()])
                            .dot(points[(i + 1) % points.len()] - p)
                            > 0.)
                {
                    *n = node(p, Some(n.uv));
                }
            }
        }
        // Where an open branch crosses a line along which either surface is C¹ at most, the
        // curve's curvature turns there too: a node is put where it crosses, found by halving
        // along the chord between the nodes either side, and the curve is joined only C¹ there,
        // its derivative the one the two surfaces' normals give ([`BSpline::interpolate_held`]).
        // Across a line along which a surface is C⁰ its normal may turn, and the curve's tangent
        // with it: it is joined C⁰, with the derivative either side that side's normal gives.
        let lines = [creases(&a), creases(&b)];
        let mut joins: Vec<(Point3, usize, usize, f64, bool)> = Vec::new();
        if !closed && lines.iter().flatten().any(|l| !l.is_empty()) {
            nodes = forward(distinct(nodes, closed)?, closed)?;
            // An end on a line along which a surface is C⁰ takes its normal from the side the
            // branch is on: the far side's can point the curve back the way it came.
            let last = nodes.len() - 1;
            for (end, beside) in [(0, 1), (last, last - 1)] {
                let from = nodes[beside].uv;
                onto_side(&mut nodes[end].uv.0, from.0, &lines[0]);
                onto_side(&mut nodes[end].uv.1, from.1, &lines[1]);
            }
            let mut out: Vec<Node> = Vec::with_capacity(nodes.len() + 4);
            for (i, &n0) in nodes.iter().enumerate() {
                out.push(n0);
                let Some(&n1) = nodes.get(i + 1) else {
                    break;
                };
                type Line = (usize, usize, f64, bool);
                let mut found: Vec<(f64, Node, Line)> = Vec::new();
                for (side, k) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                    for &(x, c0) in &lines[side][k] {
                        let off = |n: &Node| {
                            let uv = if side == 0 { n.uv.0 } else { n.uv.1 };
                            [uv.x, uv.y][k] - x
                        };
                        if off(&n0) == 0.0 && i > 0 {
                            joins.push((n0.p, side, k, x, c0));
                        }
                        if off(&n0) * off(&n1) < 0.0
                            && let Some((f, c)) = knot_crossing(&a, &b, (&n0, &n1), &off)
                        {
                            found.push((f, c, (side, k, x, c0)));
                        }
                    }
                }
                found.sort_by(|x, y| x.0.total_cmp(&y.0));
                for (_, c, (side, k, x, c0)) in found {
                    if c.p.dist(out[out.len() - 1].p) <= tol::LINEAR {
                        if out.len() == 1 {
                            continue;
                        }
                        out.pop();
                    }
                    out.push(c);
                    joins.push((c.p, side, k, x, c0));
                }
            }
            nodes = out;
        }
        for _ in 0..16 {
            nodes = forward(distinct(nodes, closed)?, closed)?;
            let pts: Vec<Point3> = nodes.iter().map(|n| n.p).collect();
            let params = chord_params(&pts, closed).map_err(numerical)?;
            // How fast the curve runs by its parameter at point `at`, along the unit direction
            // `dir`: the derivative there of the polynomial through the points `idx`, which
            // holds `at`. The parameters are chord lengths, so the curve runs at the chords'
            // speed and not at one: a derivative held at unit length bends the span beside it
            // to make up the difference. One where the points give no speed along `dir`.
            let speed = |idx: &[usize], at: usize, dir: Vec3| {
                let mut d = Vec3::ZERO;
                for &j in idx {
                    let l = if j == at {
                        (idx.iter().filter(|&&m| m != j))
                            .map(|&m| 1.0 / (params[j] - params[m]))
                            .sum::<f64>()
                    } else {
                        (idx.iter().filter(|&&m| m != j && m != at))
                            .map(|&m| (params[at] - params[m]) / (params[j] - params[m]))
                            .product::<f64>()
                            / (params[j] - params[at])
                    };
                    d += pts[j] * l;
                }
                let s = d.dot(dir);
                if s > 0.0 && s.is_finite() { s } else { 1.0 }
            };
            let n_pts = pts.len();
            let mut joined: Vec<(usize, Vec3, Vec3)> = (1..nodes.len().saturating_sub(1))
                .filter_map(|j| {
                    let &(_, side, k, x, c0) = joins.iter().find(|q| q.0 == nodes[j].p)?;
                    let way = nodes[j + 1].p - nodes[j - 1].p;
                    // The unit tangent the two normals give, with the line's own surface's
                    // parameters moved `by` across it, off the knot onto one side.
                    let tangent = |by: f64| {
                        let (mut ua, mut ub) = nodes[j].uv;
                        let uv = if side == 0 { &mut ua } else { &mut ub };
                        if k == 0 {
                            uv.x = x + by;
                        } else {
                            uv.y = x + by;
                        }
                        let t = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y));
                        (t.norm() > 1e-3 && regular((ua, ub))).then(|| {
                            let t = t.unit_or_zero();
                            if t.dot(way) < 0.0 { -t } else { t }
                        })
                    };
                    if !c0 {
                        let t = tangent(0.0)?;
                        let t = t * speed(&[j - 1, j, j + 1], j, t);
                        return Some((j, t, t));
                    }
                    // Which way along the curve the line's parameter grows, from the nodes either
                    // side: the side before the node is the one it comes from.
                    let at = |n: &Node| {
                        let uv = if side == 0 { n.uv.0 } else { n.uv.1 };
                        [uv.x, uv.y][k]
                    };
                    let rising = at(&nodes[j + 1]) > at(&nodes[j - 1]);
                    let nudge = 1e-11 * x.abs().max(1.0);
                    let (before, after) = (tangent(-nudge)?, tangent(nudge)?);
                    let (before, after) = if rising {
                        (before, after)
                    } else {
                        (after, before)
                    };
                    // Each side's speed from that side's own points.
                    let back: Vec<usize> = (j.saturating_sub(2)..=j).collect();
                    let on: Vec<usize> = (j..=(j + 2).min(n_pts - 1)).collect();
                    Some((
                        j,
                        before * speed(&back, j, before),
                        after * speed(&on, j, after),
                    ))
                })
                .collect();
            // An open curve's end, where its surfaces cross at an angle, runs along their normals'
            // cross product: held to it, rather than left not-a-knot, the end span follows the
            // curve's own tangent there, as a curve run on past its end needs.
            let end = |i: usize, way: Vec3| {
                let t = heading(&nodes[i]);
                (t.norm() > 1e-3 && regular(nodes[i].uv)).then(|| {
                    let t = t.unit_or_zero();
                    let t = if t.dot(way) < 0.0 { -t } else { t };
                    // The four points nearest the end, as an end left to its points takes.
                    let near: Vec<usize> = if i == 0 {
                        (0..n_pts.min(4)).collect()
                    } else {
                        (n_pts.saturating_sub(4)..n_pts).collect()
                    };
                    t * speed(&near, i, t)
                })
            };
            let last = pts.len() - 1;
            let approx = if closed {
                BSpline::interpolate_periodic(&pts)
            } else {
                let mut ends = [
                    end(0, pts[1] - pts[0]),
                    end(last, pts[last] - pts[last - 1]),
                ];
                let fit =
                    BSpline::interpolate_held(&pts, &params, ends, &joined).map_err(numerical)?;
                // At a tangent patch end the normals give no heading.
                // A tight cluster beside the first span can swing its
                // midpoint so far out that `forward` drops every split.
                // Hold the chord at both ends of that span, joining C¹
                // to the next. The same gap checks below still apply.
                let mut changed = false;
                for (side, i, j) in [(0, 0, 1), (1, last, last - 1)] {
                    let (patch, uv) = match (&a, &b) {
                        (Surface::Nurbs(n), Surface::Cylinder(_)) => (n, nodes[i].uv.0),
                        (Surface::Cylinder(_), Surface::Nurbs(n)) => (n, nodes[i].uv.1),
                        _ => break,
                    };
                    if n_pts < 4
                        || heading(&nodes[i]).norm() > tol::TANGENT
                        || heading(&nodes[j]).norm() > tol::TANGENT
                        || joined.iter().any(|k| k.0 == j)
                    {
                        continue;
                    }
                    let m = fit.eval(0.5 * (params[i] + params[j]));
                    if (m - pts[i]).dot(pts[j] - m) >= 0. {
                        continue;
                    }
                    let ((u0, u1), (v0, v1)) = patch.domain();
                    let edge = (patch.u_period().is_none()
                        && [u0, u1]
                            .iter()
                            .any(|&x| patch.eval(x, uv.y).dist(pts[i]) <= tol::LINEAR))
                        || (patch.v_period().is_none()
                            && [v0, v1]
                                .iter()
                                .any(|&y| patch.eval(uv.x, y).dist(pts[i]) <= tol::LINEAR));
                    if edge {
                        let d = (pts[j] - pts[i]) / (params[j] - params[i]);
                        ends[side] = Some(d);
                        joined.push((j, d, d));
                        changed = true;
                    }
                }
                if changed {
                    joined.sort_by_key(|k| k.0);
                    BSpline::interpolate_held(&pts, &params, ends, &joined)
                } else {
                    Ok(fit)
                }
            }
            .map_err(numerical)?;
            let n_seg = if closed { pts.len() } else { pts.len() - 1 };
            let next_of = |i: usize| (i + 1) % pts.len();
            let err: Vec<f64> = (0..n_seg)
                .map(|i| {
                    let (lo, hi) = (params[i], params[i + 1]);
                    [0.25, 0.5, 0.75]
                        .iter()
                        .map(|&f| {
                            let near = if f < 0.5 {
                                &nodes[i]
                            } else {
                                &nodes[next_of(i)]
                            };
                            let n = node(approx.eval(lo + (hi - lo) * f), Some(near.uv));
                            let off = gap_at(n.p, n.uv);
                            // A cut held to a boundary can lie between
                            // the patches. Only refine across a span
                            // whose ends resolve the intersection.
                            if splines
                                && let Some(d) = across(&n)
                                && d > off
                                && [&nodes[i], &nodes[next_of(i)]].into_iter().all(|end| {
                                    across(end).is_some_and(|e| e <= 0.125 * tol::LINEAR)
                                })
                            {
                                d
                            } else {
                                off
                            }
                        })
                        .fold(0.0, f64::max)
                })
                .collect();
            if err.iter().all(|&e| e <= 0.5 * tol::LINEAR) {
                return Ok(IntersectionCurve {
                    approx,
                    surfaces: [a, b],
                });
            }
            // Spans near failing are split with the failing ones, and so are their neighbours:
            // splitting only the worst leaves uneven spacing, which moves the interpolant's error
            // into the spans beside it, one round at a time.
            let at = |i: usize, d: isize| {
                let k = i as isize + d;
                if closed {
                    Some(k.rem_euclid(n_seg as isize) as usize)
                } else {
                    (0..n_seg as isize).contains(&k).then_some(k as usize)
                }
            };
            let mut split: Vec<bool> = (0..n_seg)
                .map(|i| {
                    [-1, 0, 1]
                        .iter()
                        .any(|&d| at(i, d).is_some_and(|k| err[k] > 0.125 * tol::LINEAR))
                })
                .collect();
            // A span far longer than a split one beside it makes the interpolant swing across it,
            // so it is split too, until no span is over three times a split neighbour's halves.
            let span = |i: usize| pts[i].dist(pts[next_of(i)]);
            loop {
                let grown: Vec<usize> = (0..n_seg)
                    .filter(|&i| {
                        !split[i]
                            && [-1, 1].iter().any(|&d| {
                                at(i, d).is_some_and(|k| split[k] && span(i) > 1.5 * span(k))
                            })
                    })
                    .collect();
                if grown.is_empty() {
                    break;
                }
                for i in grown {
                    split[i] = true;
                }
            }
            let mut next = Vec::with_capacity(nodes.len() * 2);
            for i in 0..n_seg {
                next.push(nodes[i]);
                if !split[i] {
                    continue;
                }
                let (n0, n1) = (&nodes[i], &nodes[next_of(i)]);
                let [m, d, _] = approx.eval_ders(0.5 * (params[i] + params[i + 1]), 1);
                // At a cusp the singular sheet gives no reliable heading.
                // Project from the regular end to stay on this arm of the fold.
                let endpoint = |n: &Node| regular(n.uv).then(|| heading(n));
                let (h0, h1) = (endpoint(n0), endpoint(n1));
                let near = if h0.is_none() { n1.uv } else { n0.uv };
                // Where the surfaces are nearly tangent, two branches bound a thin lens between
                // them, and a point off the curve by little is near both; the other branch runs
                // the other way, so a point heading against its neighbours is on it.
                let along = |n: &Node| {
                    let h = heading(n);
                    [h0, h1].iter().flatten().all(|e| {
                        e.norm() <= tol::TANGENT || h.norm() <= tol::TANGENT || h.dot(*e) >= 0.0
                    })
                };
                let tries = [
                    (m, Some(d)),
                    (n0.p.lerp(n1.p, 0.5), Some(n1.p - n0.p)),
                    (m, None),
                ];
                // From the neighbour's parameters first; from scratch where those settle on the
                // other branch of a lens.
                let q = [Some(near), None]
                    .into_iter()
                    .flat_map(|hint| tries.iter().map(move |&(x, dir)| (x, dir, hint)))
                    .filter_map(|(x, dir, hint)| {
                        refine_to(&a, &b, x, hint, dir.map(|d| d.unit_or_zero()), splines)
                    })
                    .map(|(p, uv)| Node { p, uv })
                    .find(along)
                    .or_else(|| {
                        cross_roots(&a, &b, m, d.unit_or_zero(), n0.uv, n0.p.dist(n1.p))
                            .into_iter()
                            .map(|(p, uv)| Node { p, uv })
                            .filter(|n| on_both(n.p, Some(n.uv)))
                            .find(along)
                    })
                    .or_else(|| {
                        let middle = between(m, Some(near));
                        // Beside a curved boundary both the chord and the interpolant
                        // can leave the patches. The middle of each parameter segment
                        // stays in its rectangle. Try both starts and their midpoint:
                        // at a shallow angle even a small gap between the two feet
                        // can put the fit well off the intersection.
                        let (Surface::Nurbs(sa), Surface::Nurbs(sb)) = (&a, &b) else {
                            return middle;
                        };
                        if [sa, sb]
                            .iter()
                            .any(|s| s.u_period().is_some() || s.v_period().is_some())
                        {
                            return middle;
                        }
                        let ua = n0.uv.0.lerp(n1.uv.0, 0.5);
                        let ub = n0.uv.1.lerp(n1.uv.1, 0.5);
                        let (x, y) = (sa.eval(ua.x, ua.y), sb.eval(ub.x, ub.y));
                        [x, y, x.lerp(y, 0.5)]
                            .into_iter()
                            .filter_map(|p| between(p, Some((ua, ub))))
                            .filter(|q| q.p.dist(m) < 0.1 * n0.p.dist(n1.p))
                            .filter(along)
                            .chain(middle)
                            .min_by(|x, y| gap(x.p, x.uv).total_cmp(&gap(y.p, y.uv)))
                    })
                    .ok_or_else(failed)?;
                let q = cylinder
                    .as_ref()
                    .and_then(|c| c.point(q.uv))
                    .map(|p| node(p, Some(q.uv)))
                    .filter(|n| (n.p - n0.p).dot(n1.p - n.p) > 0.)
                    .filter(along)
                    .unwrap_or(q);
                next.push(q);
            }
            if !closed {
                next.push(nodes[nodes.len() - 1]);
            }
            nodes = next;
        }
        Err(Error::Numerical(
            "intersection curve did not reach tolerance".into(),
        ))
    }

    /// The curve through `sample(s)` for `s` over `range`, where `sample` gives points exactly on
    /// both surfaces (a closed form of the intersection), so nothing is refined numerically and a
    /// touching point inside the range is never lost to a step.
    ///
    /// The curve interpolates `sample` at its spans' ends, and a quarter, a half and three
    /// quarters of the way along every span it lies within half the tolerance of both surfaces
    /// and of `sample`'s point there. It is found by adding points until that holds: a span is
    /// parted in two, four or eight, by how far it strays, and so are the spans beside it, a
    /// level less each span out, to keep the spacing even. A cubic spline's error falls as the
    /// fourth power of its spans (C. A. Hall and W. W. Meyer, "Optimal error bounds for cubic
    /// spline interpolation", J. Approximation Theory 16, 1976). Every span is tried again on
    /// the curve returned, since an interpolant through new points moves everywhere; but no
    /// point is sampled twice, a span's three points being the ones it is parted at.
    /// This curve with its tangent at each parameter of `hold` the one its surfaces' normals give
    /// there, and the parameters `at` on the new curve; `None` where each is that already, to
    /// rounding. A closed curve is opened at the least of `at` and runs a period on from it.
    ///
    /// Where an edge is cut from an intersection curve at a vertex inside it, the edges either
    /// side of the vertex meet tangent only as well as the fit's derivative follows the curve
    /// there: within the tolerance, but a rolling ball's sections square to them stand apart by
    /// that angle times its reach, a step its fit cannot follow. At each cut the knot is inserted
    /// until the curve passes through a control point there, and the control points either side,
    /// on a line through it, are turned about it onto the surfaces' tangent, each as far from it
    /// as it was: the curve stays C¹ with its speed, and moves only on the two spans beside the
    /// cut, by the turn times a third of a span. Nothing else moves, so another boolean's fit of
    /// the same curve, cut elsewhere, still matches it.
    pub(crate) fn pinned(
        &self,
        at: &[f64],
        hold: &[f64],
    ) -> Result<Option<(IntersectionCurve, Vec<f64>)>> {
        let [a, b] = &self.surfaces;
        // The unit tangent the normals give at `p`, along `d`; `None` where they barely cross.
        let exact = |p: Point3, d: Vec3| {
            let (ua, ub) = (a.project(p), b.project(p));
            let h = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y));
            (h.norm() > 1e-3).then(|| {
                let h = h.unit_or_zero();
                if h.dot(d) < 0.0 { -h } else { h }
            })
        };
        let (mut spline, at, hold) = match self.approx.period() {
            Some(_) => {
                let Some(lo) = at.iter().copied().reduce(f64::min) else {
                    return Ok(None);
                };
                let open = self.approx.opened_at(lo)?;
                let shift = open.domain().0 - lo;
                let (d0, d1) = open.domain();
                let moved = |ts: &[f64]| {
                    ts.iter()
                        .map(|&t| (t + shift).clamp(d0, d1))
                        .collect::<Vec<f64>>()
                };
                (open, moved(at), moved(hold))
            }
            None => (self.approx.clone(), at.to_vec(), hold.to_vec()),
        };
        let p = spline.degree();
        if p < 2 {
            return Ok(None);
        }
        let (lo, hi) = spline.domain();
        let mut cuts: Vec<f64> = hold.iter().copied().filter(|&t| t > lo && t < hi).collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // Whether the tangent `d` is to be turned onto `u`: off it more than by rounding, but by
        // no more than a fit within the tolerance strays where its points scatter (4e-5 on a
        // boat's transom); a turn beyond that is a normal taken from the wrong part of a
        // surface, not the curve's own.
        let needs = |u: Vec3, d: Vec3| {
            let off = u.cross(d.unit_or_zero()).norm();
            off > 1e-12 && off <= 1e-3 && u.dot(d) > 0.0
        };
        // How near `t` the turn from `d` onto `u` is to be made: a control point `δ·|d|/3` from
        // the curve's point there, turned through the angle, moves the curve by at most that
        // far times the angle; so that is a tenth of the tolerance, and nothing moves beyond
        // `t ± δ`.
        let reach = |u: Vec3, d: Vec3| {
            let off = u.cross(d.unit_or_zero()).norm().max(1e-300);
            0.3 * tol::LINEAR / (off * d.norm().max(1e-300))
        };
        // `spline` with a knot `δ` from `t` on the side `side` (−1 before, 1 after), where the
        // nearest knot that way lies farther.
        let bound = |spline: BSpline, t: f64, side: f64, delta: f64| -> Result<BSpline> {
            let at = t + side * delta;
            let near = 1e-9 * (hi - lo);
            let beyond = spline
                .knots()
                .iter()
                .any(|&k| (k - t) * side > 0.0 && (k - at) * side <= near);
            if beyond || at <= lo || at >= hi {
                return Ok(spline);
            }
            spline.with_knot(at, 1)
        };
        let mut changed = false;
        // A closed curve opened at a cut ends there twice, clamped: its tangent at each end runs
        // from the end's control point to the next.
        if self.approx.is_periodic() && hold.iter().any(|&t| t == lo || t == hi) {
            // The ends' turns, each made within its reach of the end.
            for (t, side) in [(lo, 1.0), (hi, -1.0)] {
                let [q, d, _] = spline.eval_ders(t, 1);
                if let Some(u) = exact(q, d)
                    && needs(u, d)
                {
                    spline = bound(spline, t, side, reach(u, d))?;
                }
            }
            let mut ctrl = spline.control_points().to_vec();
            let last = ctrl.len() - 1;
            for (end, next) in [(0, 1), (last, last - 1)] {
                let q = ctrl[end];
                let d = if end == 0 {
                    ctrl[next] - q
                } else {
                    q - ctrl[next]
                };
                let Some(u) = exact(q, d) else { continue };
                if !needs(u, d) {
                    continue;
                }
                let along = q.dist(ctrl[next]);
                ctrl[next] = if end == 0 {
                    q + u * along
                } else {
                    q - u * along
                };
                changed = true;
            }
            spline = BSpline::new(p, spline.knots().to_vec(), ctrl)?;
        }
        for t in cuts {
            // A cut on a knot to rounding is on it: one inserted beside it would make a span
            // too short to carry a direction.
            let near = 1e-9 * (hi - lo);
            let t = spline
                .knots()
                .iter()
                .copied()
                .find(|k| (k - t).abs() <= near)
                .unwrap_or(t);
            let [q, d, _] = spline.eval_ders(t, 1);
            let Some(u) = exact(q, d) else { continue };
            if !needs(u, d) {
                continue;
            }
            let have = spline.knots().iter().filter(|&&x| x == t).count();
            if have >= p {
                continue;
            }
            let delta = reach(u, d);
            spline = bound(spline, t, -1.0, delta)?;
            spline = bound(spline, t, 1.0, delta)?;
            spline = spline.with_knot(t, p - have)?;
            let first = spline
                .knots()
                .iter()
                .position(|&x| x == t)
                .expect("just inserted");
            let mut ctrl = spline.control_points().to_vec();
            let (l, m, r) = (first - 2, first - 1, first);
            let q = ctrl[m];
            ctrl[l] = q - u * q.dist(ctrl[l]);
            ctrl[r] = q + u * q.dist(ctrl[r]);
            spline = BSpline::new(p, spline.knots().to_vec(), ctrl)?;
            changed = true;
        }
        Ok(changed.then(|| {
            (
                IntersectionCurve {
                    approx: spline,
                    surfaces: self.surfaces.clone(),
                },
                at,
            )
        }))
    }

    pub fn fit_sampled(
        sample: &dyn Fn(f64) -> Point3,
        range: (f64, f64),
        a: Surface,
        b: Surface,
        closed: bool,
        n0: usize,
    ) -> Result<IntersectionCurve> {
        Self::fit_sampled_seeded(&|s, _| sample(s), range, a, b, closed, n0)
    }

    /// [`Self::fit_sampled`], with `sample` also given a seed where there is one: the curve so far
    /// at the same fraction of its span, a point near the one asked for, to start a search from.
    pub(crate) fn fit_sampled_seeded(
        sample: &dyn Fn(f64, Option<Point3>) -> Point3,
        range: (f64, f64),
        a: Surface,
        b: Surface,
        closed: bool,
        n0: usize,
    ) -> Result<IntersectionCurve> {
        let n0 = n0.max(if closed { 3 } else { 1 });
        let at = |k: usize, n: usize| range.0 + (range.1 - range.0) * k as f64 / n as f64;
        let mut ss: Vec<f64> = (0..n0).map(|k| at(k, n0)).collect();
        if !closed {
            ss.push(range.1);
        }
        let gap = |p: Point3| distance_to(&a, p).max(distance_to(&b, p));
        let mut known: HashMap<u64, Point3> = HashMap::default();
        let mut exact = |s: f64, near: Option<Point3>| {
            *known.entry(s.to_bits()).or_insert_with(|| sample(s, near))
        };
        for _ in 0..24 {
            let mut pts: Vec<Point3> = Vec::with_capacity(ss.len());
            let mut keep: Vec<f64> = Vec::with_capacity(ss.len());
            for &s in &ss {
                let p = exact(s, None);
                if pts.last().is_none_or(|q: &Point3| q.dist(p) > tol::LINEAR) {
                    pts.push(p);
                    keep.push(s);
                }
            }
            if closed {
                while pts.len() > 1 && pts[0].dist(pts[pts.len() - 1]) <= tol::LINEAR {
                    pts.pop();
                    keep.pop();
                }
            } else if keep.len() > 1 && keep[keep.len() - 1] != range.1 {
                // The end point merged into its neighbour: the end is the one kept.
                let n = keep.len();
                keep[n - 1] = range.1;
                pts[n - 1] = exact(range.1, None);
            }
            if pts.len() < if closed { 3 } else { 2 } {
                return Err(Error::Numerical(SHORT_BRANCH.into()));
            }
            ss = keep;
            if ss.len() > 1 << 14 {
                break;
            }
            let approx = if closed {
                BSpline::interpolate_periodic(&pts)
            } else {
                BSpline::interpolate(&pts)
            }
            .map_err(numerical)?;
            let params = chord_params(&pts, closed).map_err(numerical)?;
            let n_seg = if closed { pts.len() } else { pts.len() - 1 };
            let err: Vec<f64> = (0..n_seg)
                .map(|i| {
                    let (lo, hi) = (params[i], params[i + 1]);
                    let (s0, s1) = (ss[i], ss.get(i + 1).copied().unwrap_or(range.1));
                    [0.25, 0.5, 0.75]
                        .iter()
                        .map(|&f| {
                            // The point is the same whatever derivatives come with it: they are
                            // summed apart from it.
                            let ders = approx.eval_ders(lo + (hi - lo) * f, 2);
                            let on = ders[0];
                            // Where the surfaces nearly touch, a point within the tolerance of
                            // both can still lie far along the band from the curve: the closed
                            // form is the curve, so the spline must pass within it of the form.
                            let exact = exact(s0 + (s1 - s0) * f, Some(on));
                            gap(on).max(span_distance(&approx, exact, (lo, hi), f, ders))
                        })
                        .fold(0.0, f64::max)
                })
                .collect();
            if err.iter().all(|&e| e <= 0.5 * tol::LINEAR) {
                return Ok(IntersectionCurve {
                    approx,
                    surfaces: [a, b],
                });
            }
            let beside = |i: usize, d: isize| {
                let k = i as isize + d;
                if closed {
                    Some(k.rem_euclid(n_seg as isize) as usize)
                } else {
                    (0..n_seg as isize).contains(&k).then_some(k as usize)
                }
            };
            // How many times each span is halved: enough to bring what it strays by, falling
            // sixteenfold each time, under an eighth of the tolerance. As in `fit_near`, the
            // spans beside one that is parted are parted with it, so spacing stays even.
            let wanted: Vec<u32> = err
                .iter()
                .map(|&e| {
                    let over = e / (0.125 * tol::LINEAR);
                    if over > 1.0 {
                        ((over.log2() / 4.0).ceil() as u32).clamp(1, 3)
                    } else {
                        0
                    }
                })
                .collect();
            let mut halvings: Vec<u32> = (0..n_seg)
                .map(|i| {
                    let near = [-1, 0, 1].into_iter().filter_map(|d| beside(i, d));
                    near.map(|k| wanted[k]).max().unwrap_or(0)
                })
                .collect();
            loop {
                let mut grew = false;
                for i in 0..n_seg {
                    let near = [-1, 1].into_iter().filter_map(|d| beside(i, d));
                    let least = near.map(|k| halvings[k]).max().unwrap_or(0);
                    if halvings[i] + 1 < least {
                        halvings[i] = least - 1;
                        grew = true;
                    }
                }
                if !grew {
                    break;
                }
            }
            let mut next = Vec::with_capacity(4 * ss.len());
            for i in 0..n_seg {
                next.push(ss[i]);
                let hi = if i + 1 < ss.len() { ss[i + 1] } else { range.1 };
                let parts = 1u32 << halvings[i];
                for k in 1..parts {
                    next.push(ss[i] + (hi - ss[i]) * (f64::from(k) / f64::from(parts)));
                }
            }
            if !closed {
                next.push(range.1);
            }
            ss = next;
        }
        Err(Error::Numerical(
            "intersection curve did not reach tolerance".into(),
        ))
    }

    pub fn transformed(&self, t: &Transform) -> IntersectionCurve {
        IntersectionCurve {
            approx: self.approx.transformed(t),
            surfaces: [
                self.surfaces[0].transformed(t),
                self.surfaces[1].transformed(t),
            ],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{Cylinder, Extrusion, Plane, Surface},
        math::{Frame, Vec3},
    };

    #[test]
    fn a_cylinder_cut_across_a_skew_patch_corrects_across_the_ruling() {
        // On z=0 the cylinder cuts two rulings y=±h. The patch
        // (u+v, 0.03v, 0) has both parameter lines nearly along x.
        // Correcting 2e−8 in y at fixed u moves over 6e−7 along x.
        let h = 2e-4_f64;
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame {
                origin: -Vec3::Z * (1. - h * h).sqrt(),
                x: Vec3::Y,
                y: Vec3::Z,
                z: Vec3::X,
            },
            radius: 1.,
        });
        let net = [-1., 1.]
            .into_iter()
            .flat_map(|u| [-1., 1.].map(move |v| Vec3::new(u + v, 0.03 * v, 0.)))
            .collect();
        let knots = vec![-1., -1., 1., 1.];
        let patch = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), net, None)
                .unwrap(),
        ));
        for y in [-h, h] {
            let ends = [-0.5, 0.5].map(|x| Vec3::new(x, y, 0.));
            for (a, b) in [(&patch, &cylinder), (&cylinder, &patch)] {
                let cut = CylinderCut::new(a, b, &ends).unwrap();
                for dy in [-2e-8, 2e-8] {
                    let p = Vec3::new(0., y + dy, 0.);
                    let q = cut.point((a.project(p), b.project(p))).unwrap();
                    assert!(q.dist(Vec3::new(0., y, 0.)) < 1e-10);
                }
            }
        }
    }

    #[test]
    fn a_cluster_beside_a_tangent_end_keeps_the_cylinder_ruling() {
        use crate::geom::NurbsSurface;
        // y²+(z+10)²=100 touches the patch z=0 along the x axis.
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame {
                origin: -Vec3::Z * 10.,
                x: Vec3::Y,
                y: Vec3::Z,
                z: Vec3::X,
            },
            radius: 10.,
        });
        let net = [0., 1.]
            .into_iter()
            .flat_map(|x| [-1., 1.].map(move |y| Vec3::new(x, y, 0.)))
            .collect();
        let patch = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![0., 0., 1., 1.], vec![-1., -1., 1., 1.]),
                (2, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let (h, d, e) = (0.000375, 1.2e-7, 2e-8);
        let mut pts = vec![Vec3::ZERO, Vec3::new(h, e, 0.), Vec3::new(h + d, -e, 0.)];
        pts.extend((2..18).map(|k| Vec3::X * (h + d * f64::from(k))));
        for sign in [1., -1.] {
            for (a, b) in [(&cylinder, &patch), (&patch, &cylinder)] {
                let c = IntersectionCurve::fit(&pts, a.clone(), b.clone(), false)
                    .unwrap()
                    .approx;
                let ctrl = c.control_points();
                assert!(ctrl[0].dist(pts[0]) <= tol::LINEAR);
                assert!(ctrl.last().unwrap().dist(*pts.last().unwrap()) <= tol::LINEAR);
                assert!(ctrl.windows(2).all(|p| sign * (p[1].x - p[0].x) >= 0.));
                assert!(ctrl.iter().all(|p| p.y.hypot(p.z) <= tol::LINEAR));
            }
            pts.reverse();
        }
    }

    #[test]
    fn clustered_points_follow_the_curved_arm_of_a_cylinder_saddle() {
        use crate::geom::{NurbsSurface, bernstein::Net, bezier_runs};

        // Relative to p, y²+(z+10)²=100 meets z=axy on the straight
        // arm y=0 and the curved arm y=−20ax/(1+a²x²).
        let p = Vec3::new(2., 26., 9.4);
        let a = 0.0035;
        let point = |x, y| p + Vec3::new(x, y, a * x * y);
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame {
                origin: p - Vec3::Z * 10.,
                x: Vec3::Y,
                y: Vec3::Z,
                z: Vec3::X,
            },
            radius: 10.,
        });
        let net = [-1., 1.]
            .into_iter()
            .flat_map(|x| [-2., 2.].map(move |y| point(x, y)))
            .collect();
        let patch = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (1, 1),
                (vec![-1., -1., 1., 1.], vec![-2., -2., 2., 2.]),
                (2, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let (h, d, e) = (0.000374015, 3e-7, -4e-8);
        for start in [0., 1e-6] {
            let mut points = [
                (start, 0.),
                (h, e),
                (h + d, -e),
                (h + 2. * d, e),
                (0.1, 0.),
                (0.3, 0.),
                (0.5, 0.),
                (0.7, 0.),
                (0.9, 0.),
            ]
            .map(|(x, dy)| point(x, -20. * a * x / (1. + a * a * x * x) + dy));
            for _ in 0..2 {
                points.reverse();
                for (s, t) in [(&patch, &cylinder), (&cylinder, &patch)] {
                    let c = IntersectionCurve::fit(&points, s.clone(), t.clone(), false)
                        .unwrap()
                        .approx;
                    let mut cuts = c.knots().to_vec();
                    cuts.dedup();
                    let ctrl: Vec<_> = c
                        .control_points()
                        .iter()
                        .map(|&q| {
                            let v = q - p;
                            [v.x, v.y, v.z, 1.]
                        })
                        .collect();
                    let (runs, _) = bezier_runs(c.degree(), c.knots(), &ctrl, &cuts).unwrap();
                    // Multiply both residuals by 1+a²x² ≥ 1. Each control
                    // vector then bounds its share of the error at the same x.
                    for run in runs {
                        let [x, y, z, one] = [0, 1, 2, 3].map(|i| Net {
                            rows: 1,
                            cols: run.len(),
                            c: run.iter().map(|v| v[i]).collect(),
                        });
                        let xx = x.times(&x);
                        let den = one.times(&one).plus(&xx.scaled(a * a));
                        let dy = y
                            .times(&den)
                            .plus(&x.times(&one).times(&one).scaled(20. * a));
                        let dz = z.times(&den).plus(&xx.times(&one).scaled(20. * a * a));
                        for (y, z) in dy.halves(false).into_iter().zip(dz.halves(false)) {
                            assert!(y.c.iter().zip(z.c).all(|(u, v)| u.hypot(v) <= tol::LINEAR));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_shallow_plane_cut_follows_the_parabola() {
        use crate::geom::{NurbsSurface, bernstein::Net, bezier_runs};

        // S(u,v) = (u,v,0.001(v-u²)). The plane cuts it at y=x².
        let net = [(-1., 1.), (0., -1.), (1., 1.)]
            .into_iter()
            .flat_map(|(x, xx)| [-1., 2.].map(move |y| Vec3::new(x, y, 0.001 * (y - xx))))
            .collect();
        let patch = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (2, 1),
                (vec![-1., -1., -1., 1., 1., 1.], vec![-1., -1., 2., 2.]),
                (3, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        let points = [-1., 0., 1.].map(|x| Vec3::new(x, x * x, 0.));
        for (a, b) in [(&patch, &plane), (&plane, &patch)] {
            let c = IntersectionCurve::fit(&points, a.clone(), b.clone(), false)
                .unwrap()
                .approx;
            let mut cuts = c.knots().to_vec();
            cuts.dedup();
            let ctrl: Vec<_> = c
                .control_points()
                .iter()
                .map(|p| [p.x, p.y, p.z, 1.])
                .collect();
            let (runs, _) = bezier_runs(c.degree(), c.knots(), &ctrl, &cuts).unwrap();
            // Bound y-x² and z on each whole span, elevating y by
            // multiplying it by the constant polynomial one.
            for run in runs {
                let [x, y, z, one] = [0, 1, 2, 3].map(|i| Net {
                    rows: 1,
                    cols: run.len(),
                    c: run.iter().map(|p| p[i]).collect(),
                });
                let err = y.times(&one).minus(&x.times(&x));
                for half in err.halves(false) {
                    assert!(half.c.iter().all(|e| e.abs() <= 0.9 * tol::LINEAR));
                }
                assert!(z.c.iter().all(|e| e.abs() <= 0.1 * tol::LINEAR));
            }
        }
    }

    #[test]
    fn a_shallow_crossing_of_two_spline_patches_follows_the_quartic() {
        use crate::geom::{NurbsSurface, bernstein::Net, bezier_runs};
        // One patch is flat. The other has z = (y - x⁴)/2000:
        // only the last Bernstein coefficient of x⁴ is nonzero.
        let patch = |slope: f64| {
            let net = (0..=4)
                .flat_map(|i| {
                    let x = f64::from(i) / 4.;
                    let fourth = if i == 4 { 1. } else { 0. };
                    [-1., 2.].map(move |y| Vec3::new(x, y, slope * (y - fourth)))
                })
                .collect();
            Surface::Nurbs(Box::new(
                NurbsSurface::new(
                    (4, 1),
                    (
                        vec![0., 0., 0., 0., 0., 1., 1., 1., 1., 1.],
                        vec![-1., -1., 2., 2.],
                    ),
                    (5, 2),
                    net,
                    None,
                )
                .unwrap(),
            ))
        };
        let (flat, tilted) = (patch(0.), patch(0.0005));
        let points: Vec<_> = (0..=8)
            .map(|i| {
                let x = f64::from(i) / 8.;
                Vec3::new(x, x.powi(4), 0.)
            })
            .collect();
        for (a, b) in [(&flat, &tilted), (&tilted, &flat)] {
            let c = IntersectionCurve::fit(&points, a.clone(), b.clone(), false)
                .unwrap()
                .approx;
            let mut cuts = c.knots().to_vec();
            cuts.dedup();
            let ctrl: Vec<_> = c
                .control_points()
                .iter()
                .map(|p| [p.x, p.y, p.z, 1.])
                .collect();
            let (runs, _) = bezier_runs(c.degree(), c.knots(), &ctrl, &cuts).unwrap();
            assert_eq!(runs.len(), cuts.len() - 1);
            assert!(c.eval(cuts[0]).dist(Vec3::ZERO) <= tol::LINEAR);
            assert!(c.eval(*cuts.last().unwrap()).dist(Vec3::new(1., 1., 0.)) <= tol::LINEAR);
            // Bound y − x⁴ on the entire span at the fitted x.
            for run in runs {
                assert!(run.windows(2).all(|w| w[0][0] <= w[1][0]));
                let [x, y, z, one] = [0, 1, 2, 3].map(|i| Net {
                    rows: 1,
                    cols: run.len(),
                    c: run.iter().map(|p| p[i]).collect(),
                });
                let xx = x.times(&x);
                let err = y.times(&one).times(&one).times(&one).minus(&xx.times(&xx));
                for half in err.halves(false) {
                    assert!(half.c.iter().all(|d| d.abs() <= 0.9 * tol::LINEAR));
                }
                assert!(z.c.iter().all(|d| d.abs() <= 0.1 * tol::LINEAR));
            }
        }
    }

    #[test]
    fn unevenly_spaced_points_follow_the_line_of_a_shallow_plane_cut() {
        // z = x/2000 meets z = 0 along x = 0. The three closely
        // spaced points straddle the line. In the second case the
        // middle one is more than LINEAR from the line but only
        // 8e-11 from the sheet.
        let net = [-1., 1.]
            .into_iter()
            .flat_map(|x| [-1., 1.].map(move |y| Vec3::new(x, y, x / 2000.)))
            .collect();
        let knots = vec![-1., -1., 1., 1.];
        let patch = Surface::Nurbs(Box::new(
            crate::geom::NurbsSurface::new((1, 1), (knots.clone(), knots), (2, 2), net, None)
                .unwrap(),
        ));
        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        for offset in [2e-8, 8e-8] {
            let points = [
                (0., 0.),
                (-offset, 0.001),
                (2. * offset, 0.0010004),
                (-offset, 0.0010008),
                (0., 0.002),
                (0., 0.003),
            ]
            .map(|(x, y)| Vec3::new(x, y, 0.));
            for (a, b) in [(&plane, &patch), (&patch, &plane)] {
                let c = IntersectionCurve::fit(&points, a.clone(), b.clone(), false)
                    .unwrap()
                    .approx;
                let ctrl = c.control_points();
                assert!(ctrl.iter().all(|p| p.x.hypot(p.z) <= tol::LINEAR));
                assert!(ctrl.windows(2).all(|w| w[0].y <= w[1].y));
                assert!(c.eval(c.domain().0).dist(points[0]) <= tol::LINEAR);
                assert!(c.eval(c.domain().1).dist(points[5]) <= tol::LINEAR);
            }
        }
    }

    /// [`span_distance`] as it was before it took its first evaluation from the caller.
    fn span_distance_alone(c: &BSpline, p: Point3, (lo, hi): (f64, f64), f: f64) -> f64 {
        let mut t = lo + (hi - lo) * f;
        for _ in 0..8 {
            let [q, d1, d2] = c.eval_ders(t, 2);
            let r = q - p;
            let df = d1.norm2() + r.dot(d2);
            if df <= 0.0 {
                break;
            }
            let next = (t - r.dot(d1) / df).clamp(lo, hi);
            let done = (next - t).abs() <= 1e-14 * (hi - lo);
            t = next;
            if done {
                break;
            }
        }
        c.eval(t).dist(p)
    }

    #[test]
    fn span_distance_from_the_callers_evaluation_is_the_same() {
        // The point evaluated with its derivatives is the point evaluated alone, so handing the
        // first evaluation in changes nothing, bit for bit: splines through random walks, open and
        // closed, against points near each span.
        let mut state = 0x51ab_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..60 {
            let mut p = Vec3::ZERO;
            let pts: Vec<Vec3> = (0..5 + case)
                .map(|_| {
                    p += Vec3::new(next() + 0.1, next() - 0.5, next() - 0.5);
                    p
                })
                .collect();
            let closed = case % 2 == 1;
            let c = if closed {
                BSpline::interpolate_periodic(&pts)
            } else {
                BSpline::interpolate(&pts)
            }
            .unwrap();
            let params = chord_params(&pts, closed).unwrap();
            for w in params.windows(2) {
                for f in [0.25, 0.5, 0.75] {
                    let (lo, hi) = (w[0], w[1]);
                    let ders = c.eval_ders(lo + (hi - lo) * f, 2);
                    assert_eq!(
                        ders[0].to_array().map(f64::to_bits),
                        c.eval(lo + (hi - lo) * f).to_array().map(f64::to_bits)
                    );
                    let q = ders[0] + Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5) * 0.1;
                    assert_eq!(
                        span_distance(&c, q, (lo, hi), f, ders).to_bits(),
                        span_distance_alone(&c, q, (lo, hi), f).to_bits()
                    );
                }
            }
        }
    }

    #[test]
    fn a_sampled_fit_holds_its_curve_and_both_surfaces_and_samples_no_point_twice() {
        // Where the cylinder of radius 3 along x pierces the cylinder of radius 5 along z:
        // (√(25 − 9 cos² t), 3 cos t, 3 sin t), exactly on both.
        let a = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let b = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
            radius: 3.0,
        });
        let form = |t: f64| {
            let (y, z) = (3.0 * t.cos(), 3.0 * t.sin());
            Vec3::new((25.0 - y * y).sqrt(), y, z)
        };
        let asked = std::cell::RefCell::new(Vec::new());
        let sample = |t: f64, near: Option<Point3>| {
            asked.borrow_mut().push((t, near));
            form(t)
        };
        let range = (0.2, 2.9);
        let c =
            IntersectionCurve::fit_sampled_seeded(&sample, range, a.clone(), b.clone(), false, 4)
                .unwrap();
        let asked = asked.into_inner();
        let mut at: Vec<u64> = asked.iter().map(|x| x.0.to_bits()).collect();
        at.sort_unstable();
        at.dedup();
        assert_eq!(at.len(), asked.len(), "a point sampled twice");
        // Every point given beside a sample is the curve's own at that fraction of its span,
        // before the curve is held to the tolerance: near the form's, a little along from it.
        assert!(asked.iter().any(|x| x.1.is_some()));
        for (t, near) in &asked {
            assert!(near.is_none_or(|q| q.dist(form(*t)) <= 0.5));
        }
        // The curve ends on the form's ends and passes through its points at the knots; a
        // quarter, a half and three quarters along each span it is within half the tolerance
        // of both surfaces and of the form, and everywhere between within the tolerance.
        let knots = c.approx.knots().to_vec();
        let (t0, t1) = c.approx.domain();
        assert!(c.approx.eval(t0).dist(form(range.0)) <= 1e-12);
        assert!(c.approx.eval(t1).dist(form(range.1)) <= 1e-12);
        let off_form = |p: Vec3| p.dist(form(p.z.atan2(p.y)));
        let spans: Vec<(f64, f64)> = knots
            .windows(2)
            .filter(|w| w[1] > w[0])
            .map(|w| (w[0], w[1]))
            .collect();
        assert!(spans.len() >= 8);
        for (lo, hi) in spans {
            for k in 0..=32 {
                let p = c.approx.eval(lo + (hi - lo) * f64::from(k) / 32.0);
                let within = if k % 8 == 0 {
                    0.5 * tol::LINEAR
                } else {
                    tol::LINEAR
                };
                assert!(distance_to(&a, p) <= within && distance_to(&b, p) <= within);
                assert!(off_form(p) <= within, "{} off the form", off_form(p));
            }
        }
    }

    #[test]
    fn a_fit_across_an_extrusions_c1_line_is_joined_there() {
        // An extrusion along y of a cubic in the xz-plane whose first span bends and whose second,
        // after a double knot at u = 1, runs straight on along the first's end tangent: the curve
        // is C¹ there, its curvature jumping to nothing. The plane y = 0.3 x cuts it in
        // (x(u), 0.3 x(u), z(u)) exactly. The fit must put a node where the intersection crosses
        // the line u = 1 and join there only C¹, as it does across a spline surface's such line:
        // a spline left C² across the jump bends its span beside it to make up the difference.
        let curve = BSpline::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            vec![
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(1.0, 0.0, 1.0),
                Vec3::new(2.0, 0.0, 1.5),
                Vec3::new(3.0, 0.0, 2.5),
                Vec3::new(4.0, 0.0, 3.5),
                Vec3::new(5.0, 0.0, 4.5),
            ],
        )
        .unwrap();
        let at = |u: f64| {
            let c = curve.eval(u);
            Vec3::new(c.x, 0.3 * c.x, c.z)
        };
        let a = Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::BSpline(curve.clone()),
            dir: Vec3::Y,
        }));
        let n = Vec3::new(0.3, -1.0, 0.0).unit().unwrap();
        let b = Surface::Plane(Plane {
            frame: Frame::new(Vec3::ZERO, n, Vec3::Z).unwrap(),
        });
        let pts: Vec<Vec3> = (0..=16)
            .map(|i| at(0.05 + 1.9 * f64::from(i) / 16.0))
            .collect();
        let c = IntersectionCurve::fit(&pts, a, b, false).unwrap();
        // A knot repeated, the curve there the crossing itself.
        let knots = c.approx.knots();
        let joined = knots
            .windows(2)
            .any(|w| w[0] == w[1] && w[0] > knots[0] && c.approx.eval(w[0]).dist(at(1.0)) <= 1e-9);
        assert!(joined, "no C¹ node at the crossing: knots {knots:?}");
    }

    #[test]
    fn a_fit_ending_on_a_crease_runs_along_its_own_side_there() {
        // A roof z = -|x| as one spline, creased along its ridge at u = 1, cut by the plane
        // z = (1 - y) / 4: a V of two straight legs, y = 1 + 4|x|, that turns by 153° at its tip
        // (0, 1, 0) on the ridge. Each leg, run from the tip or to it, is fitted straight.
        let at = |x: f64, y: f64| Vec3::new(x, y, -x.abs());
        let ctrl = [-1.0, 0.0, 1.0]
            .iter()
            .flat_map(|&x| [at(x, 0.0), at(x, 8.0)]);
        let roof = crate::geom::NurbsSurface::new(
            (1, 1),
            (vec![0.0, 0.0, 1.0, 2.0, 2.0], vec![0.0, 0.0, 1.0, 1.0]),
            (3, 2),
            ctrl.collect(),
            None,
        )
        .unwrap();
        let roof = Surface::Nurbs(Box::new(roof));
        let n = Vec3::new(0.0, 0.25, 1.0).unit().unwrap();
        let plane = Surface::Plane(Plane {
            frame: Frame::new(Vec3::new(0.0, 1.0, 0.0), n, Vec3::X).unwrap(),
        });
        for side in [-1.0, 1.0] {
            let mut leg: Vec<Vec3> = (0..5)
                .map(|i| 0.2 * f64::from(i))
                .map(|x| at(side * x, 1.0 + 4.0 * x))
                .collect();
            let mut along = Vec3::new(side, 4.0, -1.0).unit().unwrap();
            for from_tip in [true, false] {
                let fit = IntersectionCurve::fit(&leg, roof.clone(), plane.clone(), false)
                    .unwrap_or_else(|e| panic!("side {side}, from the tip {from_tip}: {e}"));
                let (t0, t1) = fit.approx.domain();
                let tip = if from_tip { t0 } else { t1 };
                let off = fit.approx.eval_ders(tip, 1)[1].unit().unwrap().dist(along);
                assert!(
                    off <= 1e-9,
                    "side {side}, from the tip {from_tip}: off by {off}"
                );
                leg.reverse();
                along = -along;
            }
        }
    }

    #[test]
    fn crossing_cylinders_fit_within_tolerance() {
        let a = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let fx = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
        let b = Surface::Cylinder(Cylinder {
            frame: fx,
            radius: 3.0,
        });
        // The upper loop where the Ø6 bore along x pierces the Ø10 bore along z.
        let pts: Vec<Vec3> = (0..12)
            .map(|i| {
                let t = std::f64::consts::TAU * i as f64 / 12.0;
                let (y, z) = (3.0 * t.cos(), 3.0 * t.sin());
                Vec3::new((25.0 - y * y).sqrt(), y, z)
            })
            .collect();
        // Points that refine onto one place, as marching near an end leaves, are one point.
        let mut doubled = pts.clone();
        doubled.insert(3, pts[3] + Vec3::new(0.0, 0.0, 1e-9));
        doubled.push(pts[0]);
        let c = IntersectionCurve::fit(&doubled, a.clone(), b.clone(), true).unwrap();
        let (t0, t1) = c.approx.domain();
        for i in 0..200 {
            let p = c.approx.eval(t0 + (t1 - t0) * i as f64 / 200.0);
            assert!(distance_to(&a, p) < tol::LINEAR, "{}", distance_to(&a, p));
            assert!(distance_to(&b, p) < tol::LINEAR);
        }
    }

    #[test]
    fn a_curve_pinned_at_cuts_takes_its_surfaces_tangent_there_and_moves_by_a_tenth_of_the_tolerance()
     {
        // The upper loop where the Ø6 bore along x pierces the Ø10 bore along z, fitted closed
        // from twelve points, then cut at three parameters: its fit's derivative there follows
        // the curve only as well as its points allow.
        let a = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let b = Surface::Cylinder(Cylinder {
            frame: Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
            radius: 3.0,
        });
        let mut pts: Vec<Vec3> = (0..12)
            .map(|i| {
                let t = std::f64::consts::TAU * i as f64 / 12.0;
                let (y, z) = (3.0 * t.cos(), 3.0 * t.sin());
                Vec3::new((25.0 - y * y).sqrt(), y, z)
            })
            .collect();
        pts.push(pts[0]);
        let c = IntersectionCurve::fit(&pts, a.clone(), b.clone(), true).unwrap();
        let (t0, t1) = c.approx.domain();
        let period = t1 - t0;
        let cuts = [t0 + 0.13 * period, t0 + 0.52 * period, t0 + 0.81 * period];
        let at = [
            cuts[0],
            cuts[1],
            cuts[1],
            cuts[2],
            cuts[2],
            cuts[0] + period,
        ];
        let (pinned, mapped) = c.pinned(&at, &cuts).unwrap().expect("a tangent to turn");
        let tangent = |p: Vec3| {
            let (ua, ub) = (a.project(p), b.project(p));
            a.normal(ua.x, ua.y)
                .cross(b.normal(ub.x, ub.y))
                .unit_or_zero()
        };
        assert!(!pinned.approx.is_periodic());
        for (k, &t) in mapped.iter().enumerate() {
            let [q, d, _] = pinned.approx.eval_ders(t, 1);
            assert!(tangent(q).cross(d.unit_or_zero()).norm() < 1e-12, "cut {k}");
        }
        // C¹ across each inner cut, and nowhere moved by more than a tenth of the tolerance: the
        // parameters are the old curve's, so the two are compared point by point.
        let shift = mapped[0] - at[0];
        for &t in &mapped[1..5] {
            let before = pinned.approx.eval_ders(t - 1e-10, 1)[1];
            let after = pinned.approx.eval_ders(t + 1e-10, 1)[1];
            assert!(before.dist(after) < 1e-6 * after.norm(), "C1 at {t}");
        }
        let (n0, n1) = pinned.approx.domain();
        let moved = (0..=4000)
            .map(|i| {
                let t = n0 + (n1 - n0) * i as f64 / 4000.0;
                pinned.approx.eval(t).dist(c.approx.eval(t - shift))
            })
            .fold(0.0, f64::max);
        assert!(moved <= 0.1 * tol::LINEAR + 1e-12, "moved {moved}");
        let whole = Curve::Intersection(Box::new(pinned.clone()));
        assert!(crate::check::fold(&whole, pinned.approx.domain()).is_none());
        for i in 0..=400 {
            let p = pinned.approx.eval(n0 + (n1 - n0) * i as f64 / 400.0);
            assert!(distance_to(&a, p) < tol::LINEAR && distance_to(&b, p) < tol::LINEAR);
        }
    }

    #[test]
    fn fitted_intersection_follows_two_curved_patch_edges_within_tolerance() {
        use crate::geom::{bernstein::Net, bezier_runs};
        // z=y² and z=y²+0.12x+g(1-y²/b²), x>=0. At x=0 the
        // parabola halfway between them is within g/2 of both.
        // At y=0 no place on the two edges is closer than g.
        let b = 0.1;
        let wall = |slope: f64, g: f64| {
            let net = [0.0, 1.0]
                .into_iter()
                .flat_map(|x| {
                    let z = slope * x;
                    [
                        Vec3::new(x, -b, b * b + z),
                        Vec3::new(x, 0.0, -b * b + z + 2.0 * g),
                        Vec3::new(x, b, b * b + z),
                    ]
                })
                .collect();
            Surface::Nurbs(Box::new(
                crate::geom::NurbsSurface::new(
                    (1, 2),
                    (vec![0.0, 0.0, 1.0, 1.0], vec![-b, -b, -b, b, b, b]),
                    (2, 3),
                    net,
                    None,
                )
                .unwrap(),
            ))
        };
        let a = wall(0.0, 0.0);
        let points = [-b, b].map(|y| Vec3::new(0.0, y, y * y));
        for g in [0.8 * tol::LINEAR, 4.0 * tol::LINEAR] {
            let other = wall(0.12, g);
            for (s, t) in [(&a, &other), (&other, &a)] {
                let fit = IntersectionCurve::fit(&points, s.clone(), t.clone(), false);
                if g > tol::LINEAR {
                    assert!(fit.is_err());
                    continue;
                }
                let curve = fit.unwrap().approx;
                let mut cuts = curve.knots().to_vec();
                cuts.dedup();
                let ctrl: Vec<_> = curve
                    .control_points()
                    .iter()
                    .map(|p| [p.x, p.y, p.z, 1.0])
                    .collect();
                let (runs, _) = bezier_runs(curve.degree(), curve.knots(), &ctrl, &cuts).unwrap();
                // Bound both height errors on each half span by their
                // Bernstein coefficients. Multiplication by one raises
                // the linear terms to the degree of the square.
                for run in runs {
                    let [x, y, z, one] = [0, 1, 2, 3].map(|i| Net {
                        rows: 1,
                        cols: run.len(),
                        c: run.iter().map(|p| p[i]).collect(),
                    });
                    let yy = y.times(&y);
                    let first = z.times(&one).minus(&yy);
                    let second = first
                        .minus(&x.scaled(0.12).times(&one))
                        .minus(&one.times(&one).minus(&yy.scaled(1.0 / (b * b))).scaled(g));
                    assert!(x.c.iter().all(|v| v.abs() <= tol::LINEAR));
                    for error in [first, second] {
                        for half in error.halves(false) {
                            assert!(half.c.iter().all(|e| e.abs() <= tol::LINEAR));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn fit_near_uses_uv_hints_to_keep_self_crossing_sheets_apart() {
        // Nodal cubic (t² - 1, t(t² - 1), 0) extruded along z as a NURBS surface self-intersects
        // along (0, 0, z) at u = -1 and u = +1. A perturbed endpoint on sheet u ≈ -1 must be
        // refined onto both sheets rather than accepted as exact via unhinted projection.
        let ts: Vec<f64> = (-6..=6).map(|k| k as f64 * 0.25).collect();
        let pts: Vec<Point3> = ts
            .iter()
            .map(|&t| Point3::new(t * t - 1.0, t * (t * t - 1.0), 0.0))
            .collect();
        let profile = BSpline::interpolate_at(&pts, &ts).unwrap();
        let cp = profile.control_points();
        let mut ctrl = Vec::with_capacity(cp.len() * 2);
        for &p in cp {
            ctrl.push(p);
            ctrl.push(p + Vec3::Z);
        }
        let nurbs = crate::geom::NurbsSurface::new(
            (profile.degree(), 1),
            (profile.knots().to_vec(), vec![0.0, 0.0, 1.0, 1.0]),
            (cp.len(), 2),
            ctrl,
            None,
        )
        .unwrap();
        let surf = Surface::Nurbs(Box::new(nurbs));
        let off_end = surf.eval(-1.002, 0.0);
        let seed_pts = vec![
            off_end,
            Point3::new(0.0, 0.0, 0.5),
            Point3::new(0.0, 0.0, 1.0),
        ];
        let seed_uvs = vec![
            (Vec2::new(-1.002, 0.0), Vec2::new(1.0, 0.0)),
            (Vec2::new(-1.0, 0.5), Vec2::new(1.0, 0.5)),
            (Vec2::new(-1.0, 1.0), Vec2::new(1.0, 1.0)),
        ];
        let fitted = IntersectionCurve::fit_near(
            &seed_pts,
            Some(&seed_uvs),
            surf.clone(),
            surf.clone(),
            false,
        )
        .unwrap();
        let (t0, t1) = fitted.approx.domain();
        let p0 = fitted.approx.eval(t0);
        assert!(
            p0.dist(Point3::ZERO) <= tol::LINEAR,
            "start should settle to (0,0,0), got {p0:?}"
        );
        let p1 = fitted.approx.eval(t1);
        assert!(p1.dist(Point3::new(0.0, 0.0, 1.0)) <= tol::LINEAR);
    }
}
