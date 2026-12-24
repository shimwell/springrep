//! Surfaces through the points of a map of two parameters: a plane or an extrusion where the points
//! lie on one, else the B-spline that interpolates them on a grid in those parameters (C. de Boor,
//! "A Practical Guide to Splines", 1978, chapter XVII), its grid refined where it strays until it
//! lies within [`SHEET_FIT`] of the map halfway between the grid's points, but along a map that jumps
//! along itself, by as much ([`surface_by`]).

use super::super::grazing::FIT;
use crate::{
    Error, Result,
    geom::{BSpline, Curve, Extrusion, NurbsCurve, NurbsSurface, Plane, Surface, spline_piece},
    hash::{HashMap, HashSet},
    math::{Frame, Point3, Transform, Vec2, Vec3},
    tol,
};

/// How near a fitted sheet lies to its map. Tighter than a curve's: where a sheet's two parameter
/// directions run nearly together, a point off it by `d` is read off its parameters by far more.
const SHEET_FIT: f64 = FIT / 10.0;

/// The spans a sheet's fit starts with along the motion.
const SPANS: usize = 16;

/// The most lines a sheet's fit is let grow to along the motion before it is refused: a stop for a map
/// no grid fits, as each round of refinement puts in one at least.
const MOST: usize = 4097;

/// The points of a map at places read before, by their bits: a grid keeps its lines as it is refined.
struct Known<'a> {
    /// The points at each of some places, in their order.
    map: &'a dyn Fn(&[Vec2]) -> Vec<Point3>,
    at: HashMap<(u64, u64), Point3>,
}

impl Known<'_> {
    fn key(q: Vec2) -> (u64, u64) {
        (q.x.to_bits(), q.y.to_bits())
    }

    /// Reads those of `places` not read before.
    fn read(&mut self, places: impl Iterator<Item = Vec2>) {
        let mut asked: HashSet<(u64, u64)> = HashSet::default();
        let new: Vec<Vec2> = places
            .filter(|&q| !self.at.contains_key(&Self::key(q)) && asked.insert(Self::key(q)))
            .collect();
        for (q, p) in new.iter().zip((self.map)(&new)) {
            self.at.insert(Self::key(*q), p);
        }
    }

    fn get(&self, q: Vec2) -> Point3 {
        self.at[&Self::key(q)]
    }
}

/// The surface through `map` over the rectangle from `lo` to `hi`, whose points are `size` across,
/// held to the map where `care` says it matters, asked of the box half as wide as its second argument
/// either way about its first, and a spline one through it exactly at each of
/// `sites`, its own drop in rank within its fit of each of `drops`, where the map's drops.
pub(in crate::sweep::solid) fn surface(
    map: &dyn Fn(Vec2) -> Point3,
    lo: Vec2,
    hi: Vec2,
    size: f64,
    care: &dyn Fn(Vec2, Vec2) -> bool,
    sites: &[Vec2],
    drops: &[Vec2],
) -> Result<Surface> {
    let many = |qs: &[Vec2]| qs.iter().map(|&q| map(q)).collect();
    let still = |_| None;
    surface_by(map, &many, lo, hi, size, care, sites, drops, &[], &still)
}

/// How far in space the fold of `s` stands from its point at `q`, a place its map folds at, along the
/// direction `s` moves the most in there, and the step to it: where its normal, to the first order,
/// comes to nothing. Along the direction the map drops, a fold that is out moves the sheet's points by
/// the square of what it is out by alone. `None` where the normal does not change along the step.
fn fold(s: &crate::geom::NurbsSurface, q: Vec2) -> Option<(Vec2, f64)> {
    let [_, x, y, xx, xy, yy] = s.d2(q.x, q.y);
    // The direction of the most speed, of the two the first derivatives' products are square along.
    let turn = 0.5 * (2.0 * x.dot(y)).atan2(x.dot(x) - y.dot(y));
    let way = Vec2::new(turn.cos(), turn.sin());
    let along = |a: Vec3, b: Vec3| a * way.x + b * way.y;
    let normal = x.cross(y);
    let rate = along(xx, xy).cross(y) + x.cross(along(xy, yy));
    let step = -normal.dot(rate) / rate.dot(rate);
    step.is_finite()
        .then(|| (way * step, step.abs() * along(x, y).norm()))
}

/// How far a surface strays from its map where it is off the map's point by `d`, but for what the map
/// itself `slides` by there ([`surface_by`]).
fn stray(d: Vec3, slides: &dyn Fn() -> Option<(Vec3, f64)>) -> f64 {
    let far = d.norm();
    if far <= SHEET_FIT || far > SHEET_FIT + tol::LINEAR {
        return far;
    }
    match slides() {
        Some((n, by)) if by > SHEET_FIT && by <= tol::LINEAR => {
            let off = d.dot(n);
            off.hypot(((d - n * off).norm() - by).max(0.0))
        }
        _ => far,
    }
}

/// [`surface`] with `many`, which gives `map` at each of many places at once, and with the sheet's own
/// fold within its fit of each of `folds`, where the map folds along a line.
///
/// `slides` gives, at a place, the map's normal and how far the map may jump there along itself, square
/// to that: where it may by more than [`SHEET_FIT`], which no surface follows, and by no more than the
/// kernel's tolerance, the surface may stray by as much more that way. The points it has are as near
/// the map's as ever; what moves is which of them are at which parameters.
#[allow(clippy::too_many_arguments)]
pub(in crate::sweep::solid) fn surface_by(
    map: &dyn Fn(Vec2) -> Point3,
    many: &dyn Fn(&[Vec2]) -> Vec<Point3>,
    lo: Vec2,
    hi: Vec2,
    size: f64,
    care: &dyn Fn(Vec2, Vec2) -> bool,
    sites: &[Vec2],
    drops: &[Vec2],
    folds: &[Vec2],
    slides: &dyn Fn(Vec2) -> Option<(Vec3, f64)>,
) -> Result<Surface> {
    let at = |i: usize, j: usize, n: usize| {
        map(Vec2::new(
            lo.x + (hi.x - lo.x) * i as f64 / n as f64,
            lo.y + (hi.y - lo.y) * j as f64 / n as f64,
        ))
    };
    let k = 8;
    let pts: Vec<Point3> = (0..=k)
        .flat_map(|i| (0..=k).map(move |j| (i, j)))
        .map(|(i, j)| at(i, j, k))
        .collect();
    let at = |i: usize, j: usize| pts[i * (k + 1) + j];
    let exact = 1e-11 * size.max(1.0);
    if let Some(plane) = flat(&pts, exact) {
        return Ok(plane);
    }
    // Ruled along y with one direction everywhere: the extrusion of its edge at `lo.y`.
    let w = at(0, k) - at(0, 0);
    let straight = (0..=k).all(|i| {
        let (a, b) = (at(i, 0), at(i, k));
        (b - a - w).norm() <= exact
            && (1..k).all(|j| (at(i, j) - a.lerp(b, j as f64 / k as f64)).norm() <= exact)
    });
    // Points are found on an extrusion through its curve seen along it, so the curve must not
    // come round over itself so seen: a path winding about the extrusion's direction is fitted.
    if straight
        && let Some(dir) = w.unit()
        && winding(&|x| map(Vec2::new(x, lo.y)), lo.x, hi.x, dir) < std::f64::consts::PI
    {
        let curve = fit_curve(&|x| map(Vec2::new(x, lo.y)), (lo.x, hi.x))?;
        return Ok(Surface::Extrusion(Box::new(Extrusion { curve, dir })));
    }
    let ruled = (0..=k).all(|i| {
        let (a, b) = (at(i, 0), at(i, k));
        (1..k).all(|j| (at(i, j) - a.lerp(b, j as f64 / k as f64)).norm() <= exact)
    });
    let even = |a: f64, b: f64, n: usize| -> Vec<f64> {
        (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect()
    };
    // The grid's lines pass through the sites, so the sheet holds them exactly: a vertex where the
    // map drops rank, at a cusp of the envelope, is then found at its own parameters, which no
    // projection onto the sheet there can recover.
    let (mut xs, mut ys) = (
        through(even(lo.x, hi.x, SPANS), sites.iter().map(|q| q.x)),
        even(lo.y, hi.y, if ruled { 1 } else { 4 }),
    );
    if !ruled {
        ys = through(ys, sites.iter().map(|q| q.y));
    }
    let mut known = Known {
        map: many,
        at: HashMap::default(),
    };
    known.read(drops.iter().copied());
    loop {
        known.read(
            ys.iter()
                .flat_map(|&y| xs.iter().map(move |&x| Vec2::new(x, y))),
        );
        let s = grid(&|q| known.get(q), &xs, &ys)?;
        // The most a line's spans reach either way: what the map does there is what is read on it.
        let wide = |a: &[f64], i: usize| {
            let span = |k: usize| a.get(k + 1).map_or(0.0, |b| b - a[k]);
            span(i).max(i.checked_sub(1).map_or(0.0, span))
        };
        let mid = |a: &[f64], i: usize| (0.5 * (a[i] + a[i + 1]), 0.5 * (a[i + 1] - a[i]));
        let line = |a: &[f64], i: usize| (a[i], wide(a, i));
        // Where the surface is held to the map: at the middle of each span on each line across it,
        // and of each cell.
        let (nx, ny) = (xs.len() - 1, ys.len() - 1);
        let on_x = (0..nx).flat_map(|i| (0..=ny).map(move |j| (i, j)));
        let on_y = (0..=nx).flat_map(|i| (0..ny).map(move |j| (i, j)));
        let cells = (0..nx).flat_map(|i| (0..ny).map(move |j| (i, j)));
        let places: Vec<((f64, f64), (f64, f64))> = (on_x
            .map(|(i, j)| (mid(&xs, i), line(&ys, j))))
        .chain(on_y.map(|(i, j)| (line(&xs, i), mid(&ys, j))))
        .chain(cells.map(|(i, j)| (mid(&xs, i), mid(&ys, j))))
        .collect();
        let held: HashSet<(u64, u64)> = (places.iter())
            .filter(|(u, v)| care(Vec2::new(u.0, v.0), Vec2::new(u.1, v.1)))
            .map(|(u, v)| (u.0.to_bits(), v.0.to_bits()))
            .collect();
        let bits = |k: &(u64, u64)| Vec2::new(f64::from_bits(k.0), f64::from_bits(k.1));
        let mut asked: Vec<(u64, u64)> = held.iter().copied().collect();
        asked.sort_unstable();
        known.read(asked.iter().map(bits));
        let err = |(u, _): (f64, f64), (v, _): (f64, f64)| {
            let q = Vec2::new(u, v);
            if held.contains(&Known::key(q)) {
                stray(s.eval(u, v) - known.get(q), &|| slides(q))
            } else {
                0.0
            }
        };
        // The worst stray at the middle of each interval each way, along the other way's lines;
        // a cell's middle counts toward the way whose lines stray more there.
        let mut bad_x: Vec<f64> = (0..xs.len() - 1)
            .map(|i| {
                (0..ys.len())
                    .map(|j| err(mid(&xs, i), line(&ys, j)))
                    .fold(0.0, f64::max)
            })
            .collect();
        let mut bad_y: Vec<f64> = (0..ys.len() - 1)
            .map(|j| {
                (0..xs.len())
                    .map(|i| err(line(&xs, i), mid(&ys, j)))
                    .fold(0.0, f64::max)
            })
            .collect();
        for (i, bx) in bad_x.iter_mut().enumerate() {
            for (j, by) in bad_y.iter_mut().enumerate() {
                let e = err(mid(&xs, i), mid(&ys, j));
                if *bx >= *by || ruled {
                    *bx = bx.max(e);
                } else {
                    *by = by.max(e);
                }
            }
        }
        // At a site the map drops rank; the sheet's own drop, where its derivative's error there
        // over the cusp's least singular value moves it, must map within the fit of the site's
        // point, or a proof about the cusp there starts off the vertex. So must the sheet's own fold,
        // where a region ends on the map's: past the site the sheet folds over within the region. The
        // spans beside the site are halved until it does.
        let own = drops.iter().filter_map(|&q| {
            let w = super::super::trim::rank_drop(&s, q)?;
            Some((q, w, s.eval(w.x, w.y).dist(known.get(q))))
        });
        // A site on the box's side has spans to one side alone, and a fold out past it turns the sheet
        // over in the box as much elsewhere: how far it is out is measured into the box.
        let inward = |x: f64, d: f64, (a, b): (f64, f64)| {
            if (a..=b).contains(&(x + d)) {
                x + d
            } else {
                x - d
            }
        };
        let folded = folds.iter().filter_map(|&q| {
            let (step, off) = fold(&s, q)?;
            let x = inward(q.x, step.x, (lo.x, hi.x));
            Some((q, Vec2::new(x, inward(q.y, step.y, (lo.y, hi.y))), off))
        });
        for (q, w, off) in own.chain(folded) {
            // The spans beside the site each way: a drop the solve reaches outside them is
            // another's, the site no drop of the map's.
            let spans = |lines: &[f64], x: f64| {
                let i = lines.partition_point(|&l| l < x);
                let a = lines[i.saturating_sub(1)];
                let b = lines[(i + 1).min(lines.len() - 1)];
                (a, b)
            };
            let ((xa, xb), (ya, yb)) = (spans(&xs, q.x), spans(&ys, q.y));
            if off <= SHEET_FIT || w.x < xa || w.x > xb || w.y < ya || w.y > yb {
                continue;
            }
            let beside = |lines: &[f64], x: f64, bad: &mut [f64]| {
                let i = lines.partition_point(|&l| l < x);
                for k in [i.wrapping_sub(1), i] {
                    if let Some(b) = bad.get_mut(k) {
                        *b = b.max(off);
                    }
                }
            };
            beside(&xs, q.x, &mut bad_x);
            if !ruled {
                beside(&ys, q.y, &mut bad_y);
            }
        }
        let worst = bad_x.iter().chain(&bad_y).fold(0.0f64, |a, &b| a.max(b));
        if worst <= SHEET_FIT {
            return Ok(Surface::Nurbs(Box::new(s)));
        }
        xs = refine(&xs, &bad_x);
        ys = refine(&ys, &bad_y);
        if xs.len() > MOST || ys.len() > 1025 || xs.len() * ys.len() > 1 << 18 {
            break;
        }
    }
    Err(Error::Numerical(
        "a swept surface's fit did not reach its tolerance".into(),
    ))
}

/// The surface the spline `curve` sweeps over its parameters `lo.y` to `hi.y` as `pose` carries
/// it over `lo.x` to `hi.x`: `(x, y) ↦ pose(x)·curve(y)`, through the map exactly at each of
/// `sites`. A spline is a sum of its control points, each weighted by a function of the curve's
/// parameter alone, and a pose carries that sum to the sum of the carried points. So the surface
/// keeps the curve's own knots and degree along `y`, where it is the map exactly, and each control
/// point's path is interpolated along `x`, the lines refined until every path lies within
/// [`SHEET_FIT`] of its map halfway between them: the weights are positive and sum to one, so the
/// surface then lies as near. A grid's interpolant along `y` instead strays at each of the curve's
/// knots, where the curve's higher derivatives jump and the interpolant's do not. `None` for a
/// periodic spline, or a stretch that is not inside the curve's parameters.
pub(in crate::sweep::solid) fn carried(
    curve: &BSpline,
    pose: &dyn Fn(f64) -> Transform,
    lo: Vec2,
    hi: Vec2,
    sites: &[Vec2],
    drops: &[Vec2],
) -> Result<Option<Surface>> {
    let (a, b) = curve.domain();
    let speed = |y: f64| curve.eval_ders(y, 1)[1].norm();
    if curve.is_periodic() || !inside((lo.y, hi.y), (a, b), &speed) {
        return Ok(None);
    }
    let Ok(piece) = curve.segment(lo.y.max(a), hi.y.min(b)) else {
        return Ok(None);
    };
    let net = Net {
        degree: piece.degree(),
        knots: piece.knots(),
        pts: piece.control_points(),
        weights: None,
    };
    carried_net(&net, &|y| curve.eval(y), pose, lo, hi, sites, drops).map(Some)
}

/// [`carried`] for a rational spline: the same sum with each control point's weight, which a pose
/// leaves as it is, so the surface carries the curve's weights along `y` and is the map exactly
/// there too; the weighted shares are still positive and sum to one. The surface runs over the
/// whole spans of the curve that hold the stretch. `None` for a curve that closes on itself, a stretch that is
/// not inside the curve's parameters, or a weight that is not positive.
pub(in crate::sweep::solid) fn carried_rational(
    curve: &NurbsCurve,
    pose: &dyn Fn(f64) -> Transform,
    lo: Vec2,
    hi: Vec2,
    sites: &[Vec2],
    drops: &[Vec2],
) -> Result<Option<Surface>> {
    let (a, b) = curve.domain();
    let closed = curve.eval(a).dist(curve.eval(b)) <= tol::LINEAR;
    let positive = curve.weights().is_none_or(|w| w.iter().all(|&x| x > 0.0));
    if closed || !positive || !inside((lo.y, hi.y), (a, b), &|y| curve.d2(y).1.norm()) {
        return Ok(None);
    }
    let on = |t: &&f64| (a..=b).contains(*t);
    let from = (curve.knots().iter().filter(on)).rfind(|&&t| t <= lo.y.max(a));
    let to = (curve.knots().iter().filter(on)).find(|&&t| t >= hi.y.min(b));
    let (a, b) = (from.map_or(a, |&t| t), to.map_or(b, |&t| t));
    let piece = piece_of(curve, (a, b))?;
    let net = Net {
        degree: piece.degree(),
        knots: piece.knots(),
        pts: piece.control_points(),
        weights: piece.weights(),
    };
    let (lo, hi) = (Vec2::new(lo.x, a), Vec2::new(hi.x, b));
    carried_net(&net, &|y| curve.eval(y), pose, lo, hi, sites, drops).map(Some)
}

/// The piece of `curve` between two of its parameters.
fn piece_of(curve: &NurbsCurve, ends: (f64, f64)) -> Result<NurbsCurve> {
    let (knots, pts) = spline_piece(curve.degree(), curve.knots(), &curve.homogeneous(), ends);
    NurbsCurve::new(
        curve.degree(),
        knots,
        (pts.iter())
            .map(|p| Point3::new(p[0], p[1], p[2]) * (1.0 / p[3]))
            .collect(),
        curve.weights().map(|_| pts.iter().map(|p| p[3]).collect()),
    )
}

/// Whether the stretch `(lo, hi)` of a curve's parameters lies in its domain `(a, b)`: past an
/// end by no more than the parameter tolerance there ([`tol::param`]), `speed` the curve's.
fn inside((lo, hi): (f64, f64), (a, b): (f64, f64), speed: &dyn Fn(f64) -> f64) -> bool {
    lo >= a - tol::param(speed(a)) && hi <= b + tol::param(speed(b))
}

/// A spline curve's parts: its degree, knots, control points and, where it is rational, weights.
struct Net<'a> {
    degree: usize,
    knots: &'a [f64],
    pts: &'a [Point3],
    weights: Option<&'a [f64]>,
}

fn carried_net(
    net: &Net,
    curve: &dyn Fn(f64) -> Point3,
    pose: &dyn Fn(f64) -> Transform,
    lo: Vec2,
    hi: Vec2,
    sites: &[Vec2],
    drops: &[Vec2],
) -> Result<Surface> {
    let pts = net.pts;
    let mut xs = through(
        (0..=SPANS)
            .map(|i| lo.x + (hi.x - lo.x) * i as f64 / SPANS as f64)
            .collect(),
        sites.iter().map(|q| q.x),
    );
    loop {
        let poses: Vec<Transform> = xs.iter().map(|&x| pose(x)).collect();
        let mut paths: Vec<Spline> = Vec::with_capacity(pts.len());
        for &q in pts {
            let carried: Vec<Point3> = poses.iter().map(|t| t.point(q)).collect();
            paths.push(interpolate(&carried, &xs)?);
        }
        let mut bad: Vec<f64> = xs
            .windows(2)
            .map(|w| {
                let x = 0.5 * (w[0] + w[1]);
                let at = pose(x);
                let (first, basis) = local_basis(paths[0].degree, &paths[0].knots, x);
                paths
                    .iter()
                    .zip(pts)
                    .map(|(path, &q)| {
                        let on = basis
                            .iter()
                            .enumerate()
                            .fold(Point3::ZERO, |sum, (k, w)| sum + path.ctrl[first + k] * *w);
                        on.dist(at.point(q))
                    })
                    .fold(0.0, f64::max)
            })
            .collect();
        if bad.iter().all(|&e| e <= SHEET_FIT) {
            let cu = paths[0].ctrl.len();
            let ctrl: Vec<Point3> = (0..cu)
                .flat_map(|i| paths.iter().map(move |path| path.ctrl[i]))
                .collect();
            // Each line of the net along `x` has the weight of its control point of the curve.
            let weights = net
                .weights
                .map(|w| (0..cu).flat_map(|_| w.iter().copied()).collect());
            let s = NurbsSurface::new(
                (paths[0].degree, net.degree),
                (paths[0].knots.clone(), net.knots.to_vec()),
                (cu, pts.len()),
                ctrl,
                weights,
            )?;
            // As [`surface`] holds the sheet's own drop in rank to each site where the map
            // drops: the lines beside the site are halved until it maps within the fit.
            for q in drops {
                let Some(w) = super::super::trim::rank_drop(&s, *q) else {
                    continue;
                };
                let i = xs.partition_point(|&l| l < q.x);
                let (xa, xb) = (xs[i.saturating_sub(1)], xs[(i + 1).min(xs.len() - 1)]);
                if w.x < xa || w.x > xb || w.y < lo.y || w.y > hi.y {
                    continue;
                }
                let off = s.eval(w.x, w.y).dist(pose(q.x).point(curve(q.y)));
                if off > SHEET_FIT {
                    for k in [i.wrapping_sub(1), i] {
                        if let Some(b) = bad.get_mut(k) {
                            *b = b.max(off);
                        }
                    }
                }
            }
            if bad.iter().all(|&e| e <= SHEET_FIT) {
                return Ok(Surface::Nurbs(Box::new(s)));
            }
        }
        xs = refine(&xs, &bad);
        if xs.len() > MOST {
            break;
        }
    }
    Err(Error::Numerical(
        "a swept surface's fit did not reach its tolerance".into(),
    ))
}

/// The increasing `lines` with a line at each of `sites` inside them: the nearest inner line moved
/// there where it is within a quarter of a spacing, else one more line. A site within rounding of
/// a line already there, one placed for another site or a bound, is taken to be on it: two lines
/// that close would make a span of no width, over which the sheet's polynomials run wild.
fn through(mut lines: Vec<f64>, sites: impl Iterator<Item = f64>) -> Vec<f64> {
    let (lo, hi) = (lines[0], lines[lines.len() - 1]);
    let same = 1e-9 * (hi - lo);
    for x in sites {
        if x.is_nan()
            || x <= lo + same
            || x >= hi - same
            || lines.iter().any(|&l| (l - x).abs() <= same)
        {
            continue;
        }
        let i = lines.partition_point(|&l| l < x);
        let width = lines[i] - lines[i - 1];
        let near = if x - lines[i - 1] < lines[i] - x {
            i - 1
        } else {
            i
        };
        if near > 0 && near + 1 < lines.len() && (lines[near] - x).abs() <= 0.25 * width {
            lines[near] = x;
        } else {
            lines.insert(i, x);
        }
    }
    lines
}

/// `sites` with each interval whose middle strays more than [`SHEET_FIT`] halved, and then each
/// interval more than twice as long as a neighbour halved, so the spacing changes gradually.
fn refine(sites: &[f64], bad: &[f64]) -> Vec<f64> {
    // An interpolant's error over an interval moves with the lines of the intervals beside it as
    // well: one halved alone can leave its neighbor, just within the fit, strayed past it, and
    // the stray creep along one interval a pass. Its neighbors are halved with it.
    let halve: Vec<bool> = (0..bad.len())
        .map(|i| (i.saturating_sub(1)..=(i + 1).min(bad.len() - 1)).any(|j| bad[j] > SHEET_FIT))
        .collect();
    let mut out = vec![sites[0]];
    for i in 0..bad.len() {
        if halve[i] {
            out.push(0.5 * (sites[i] + sites[i + 1]));
        }
        out.push(sites[i + 1]);
    }
    loop {
        let w: Vec<f64> = out.windows(2).map(|p| p[1] - p[0]).collect();
        let long: Vec<usize> = (0..w.len())
            .filter(|&i| {
                (i > 0 && w[i] > 2.0 * w[i - 1]) || (i + 1 < w.len() && w[i] > 2.0 * w[i + 1])
            })
            .collect();
        if long.is_empty() {
            return out;
        }
        for &i in long.iter().rev() {
            out.insert(i + 1, 0.5 * (out[i] + out[i + 1]));
        }
    }
}

/// How far the tangent of `c` over `[a, b]`, seen along `dir`, turns in all.
fn winding(c: &dyn Fn(f64) -> Point3, a: f64, b: f64, dir: crate::math::Vec3) -> f64 {
    let n = 256;
    let flat = |p: Point3| p - dir * p.dot(dir);
    let pts: Vec<Point3> = (0..=n)
        .map(|i| flat(c(a + (b - a) * i as f64 / n as f64)))
        .collect();
    let mut total = 0.0;
    for i in 1..n {
        let (d0, d1) = (pts[i] - pts[i - 1], pts[i + 1] - pts[i]);
        let s = d0.cross(d1).dot(dir);
        total += s.atan2(d0.dot(d1)).abs();
    }
    total
}

/// The plane all of `pts` lie on within `exact`, if there is one.
fn flat(pts: &[Point3], exact: f64) -> Option<Surface> {
    let p0 = pts[0];
    let p1 = *pts
        .iter()
        .max_by(|a, b| a.dist(p0).total_cmp(&b.dist(p0)))?;
    let d = (p1 - p0).unit()?;
    let off = |p: Point3| (p - p0) - d * (p - p0).dot(d);
    let p2 = *pts
        .iter()
        .max_by(|a, b| off(**a).norm().total_cmp(&off(**b).norm()))?;
    let n = d.cross(p2 - p0).unit()?;
    if pts.iter().all(|&p| (p - p0).dot(n).abs() <= exact) {
        let frame = Frame::new(p0, n, d).ok()?;
        return Some(Surface::Plane(Plane { frame }));
    }
    None
}

/// The B-spline through `map` on the grid of lines `xs` by `ys`, at the grid's own parameters.
fn grid(map: &dyn Fn(Vec2) -> Point3, xs: &[f64], ys: &[f64]) -> Result<NurbsSurface> {
    // Each row along x through its points, then each column of their control points along y.
    let mut rows: Vec<Spline> = Vec::with_capacity(ys.len());
    for &y in ys {
        let pts: Vec<Point3> = xs.iter().map(|&x| map(Vec2::new(x, y))).collect();
        rows.push(interpolate(&pts, xs)?);
    }
    let cu = rows[0].ctrl.len();
    let mut cols: Vec<Spline> = Vec::with_capacity(cu);
    for i in 0..cu {
        let pts: Vec<Point3> = rows.iter().map(|r| r.ctrl[i]).collect();
        cols.push(interpolate(&pts, ys)?);
    }
    let cv = cols[0].ctrl.len();
    let mut ctrl = Vec::with_capacity(cu * cv);
    for c in &cols {
        ctrl.extend_from_slice(&c.ctrl);
    }
    NurbsSurface::new(
        (rows[0].degree, cols[0].degree),
        (rows[0].knots.clone(), cols[0].knots.clone()),
        (cu, cv),
        ctrl,
        None,
    )
}

/// Degree of the splines the grid is interpolated with where it has points enough: a quintic's
/// error falls with the sixth power of the spacing, so a sheet that winds several turns needs far
/// fewer spans than a cubic's.
const DEGREE: usize = 5;

/// A B-spline's degree, knots and control points.
struct Spline {
    degree: usize,
    knots: Vec<f64>,
    ctrl: Vec<Point3>,
}

/// The spline of [`DEGREE`] through `pts` at the increasing `params`, its inner knots at the data
/// sites with the first and last few left out (the not-a-knot ends of de Boor, chapter XIII); a
/// cubic where there are too few points.
fn interpolate(pts: &[Point3], params: &[f64]) -> Result<Spline> {
    let n = pts.len();
    if n <= DEGREE + 1 {
        let c = BSpline::interpolate_at(pts, params)?;
        return Ok(Spline {
            degree: c.degree(),
            knots: c.knots().to_vec(),
            ctrl: c.control_points().to_vec(),
        });
    }
    let p = DEGREE;
    let skip = p.div_ceil(2);
    let mut knots = vec![params[0]; p + 1];
    knots.extend_from_slice(&params[skip..n - skip]);
    knots.extend(std::iter::repeat_n(params[n - 1], p + 1));
    let rows: Vec<(usize, Vec<f64>)> = params.iter().map(|&t| local_basis(p, &knots, t)).collect();
    let rhs: Vec<f64> = pts.iter().flat_map(|q| [q.x, q.y, q.z]).collect();
    let x = crate::numeric::solve_banded(rows, rhs, 3)?;
    let ctrl = x.chunks(3).map(|c| Point3::new(c[0], c[1], c[2])).collect();
    Ok(Spline {
        degree: p,
        knots,
        ctrl,
    })
}

/// The basis functions of `degree` on the clamped `knots` that do not vanish at `t`, and the index
/// of the first (de Boor, chapter X).
fn local_basis(degree: usize, knots: &[f64], t: f64) -> (usize, Vec<f64>) {
    let n = knots.len() - degree - 1;
    // The span holding `t`, the last one at the domain's end.
    let span = (degree..n)
        .rev()
        .find(|&i| knots[i] <= t && knots[i] < knots[i + 1])
        .unwrap_or(degree);
    let mut b = vec![0.0; degree + 1];
    let mut left = vec![0.0; degree + 1];
    let mut right = vec![0.0; degree + 1];
    b[0] = 1.0;
    for j in 1..=degree {
        left[j] = t - knots[span + 1 - j];
        right[j] = knots[span + j] - t;
        let mut saved = 0.0;
        for r in 0..j {
            let tmp = b[r] / (right[r + 1] + left[j - r]);
            b[r] = saved + right[r + 1] * tmp;
            saved = left[j - r] * tmp;
        }
        b[j] = saved;
    }
    (span - degree, b)
}

/// The cubic B-spline through `at` over `range` at its own parameter, its points refined until it
/// lies within [`FIT`] of `at` halfway between them. A cubic, as the points nearest a cubic's
/// extrusion are found along it directly.
pub(in crate::sweep::solid) fn fit_curve(
    at: &dyn Fn(f64) -> Point3,
    range: (f64, f64),
) -> Result<Curve> {
    let mut n = 16usize;
    while n <= 1 << 14 {
        let xs: Vec<f64> = (0..=n)
            .map(|i| range.0 + (range.1 - range.0) * i as f64 / n as f64)
            .collect();
        let pts: Vec<Point3> = xs.iter().map(|&x| at(x)).collect();
        let c = BSpline::interpolate_at(&pts, &xs)?;
        let worst = (0..n)
            .map(|i| {
                let x = 0.5 * (xs[i] + xs[i + 1]);
                c.eval(x).dist(at(x))
            })
            .fold(0.0, f64::max);
        if worst <= FIT {
            return Ok(Curve::BSpline(c));
        }
        n *= 2;
    }
    Err(Error::Numerical(
        "a swept curve's fit did not reach its tolerance".into(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Vec3;

    // Two values of one place, found apart and a rounding from each other, are one site: the grid
    // has one line there, not two with a span of no width between.
    #[test]
    fn sites_a_rounding_apart_are_one_line() {
        let x = 0.935_629_237_084_957_2;
        let lines = through(
            vec![0.0, 0.25, 0.5, 0.75, 1.0],
            [x, x + 4e-14, x - 3e-14].into_iter(),
        );
        assert_eq!(
            lines.iter().filter(|&&l| (l - x).abs() < 1e-9).count(),
            1,
            "{lines:?}"
        );
        // A site a rounding from a bound adds no line beside it.
        let lines = through(vec![0.0, 0.5, 1.0], [1e-15, 1.0 - 1e-15].into_iter());
        assert_eq!(lines, vec![0.0, 0.5, 1.0]);
    }

    // A cubic spline through points round a spiral, turned and pushed along an axis: its sheet
    // keeps the spline's own knots along it, where the spline's third derivative jumps, and lies
    // within the fit of the carried curve everywhere, at those knots too. The sheet holds a part
    // of the curve inside its parameters, cut at no knot.
    #[test]
    fn a_carried_spline_keeps_its_knots_along_its_sheet() {
        let pts: Vec<Point3> = (0..=40)
            .map(|k| {
                let a = 0.2 * k as f64;
                Point3::new((6.0 + 0.1 * a) * a.cos(), (6.0 + 0.1 * a) * a.sin(), a)
            })
            .collect();
        let curve = BSpline::interpolate(&pts).unwrap();
        let (a, b) = curve.domain();
        let pose = |x: f64| {
            Transform::rotation(
                Point3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 1.0).unit().unwrap(),
                2.0 * x,
            )
            .then(&Transform::translation(Vec3::new(0.0, 3.0 * x * x, x)))
        };
        let map = |q: Vec2| pose(q.x).point(curve.eval(q.y));
        let (lo, hi) = (
            Vec2::new(0.0, a + 0.137 * (b - a)),
            Vec2::new(1.0, a + 0.911 * (b - a)),
        );
        let site = Vec2::new(0.4321, a + 0.5 * (b - a));
        let Some(Surface::Nurbs(s)) = carried(&curve, &pose, lo, hi, &[site], &[]).unwrap() else {
            panic!("not a spline");
        };
        assert!(s.eval(site.x, site.y).dist(map(site)) <= 1e-12);
        let inner: Vec<f64> = curve
            .knots()
            .iter()
            .copied()
            .filter(|&k| lo.y < k && k < hi.y)
            .collect();
        assert!(inner.len() > 20);
        let n = 61;
        for i in 0..=n {
            let x = i as f64 / n as f64;
            for y in (0..=n)
                .map(|j| lo.y + (hi.y - lo.y) * j as f64 / n as f64)
                .chain(inner.iter().flat_map(|&k| [k - 1e-3, k, k + 1e-3]))
            {
                let q = Vec2::new(x, y);
                let off = s.eval(x, y).dist(map(q));
                assert!(off <= SHEET_FIT, "{q:?} {off:e}");
            }
        }
        // A periodic spline, or a stretch past the curve's parameters, is left to the grid.
        assert!(
            carried(&curve, &pose, lo, Vec2::new(1.0, b + 1.0), &[], &[])
                .unwrap()
                .is_none()
        );
    }

    // A half circle of radius 5 as a rational spline of two quarter arcs, turned and pushed along
    // an axis: its sheet carries the curve's weights, so each of its points lies on the carried
    // circle, 5 from the carried center, and within the fit of the carried curve. A circle that
    // closes is left to the grid.
    #[test]
    fn a_carried_rational_spline_keeps_its_weights_along_its_sheet() {
        let (r, w) = (5.0, 0.5f64.sqrt());
        let center = Point3::new(2.0, 0.0, 1.0);
        let at = |x: f64, y: f64| center + Vec3::new(r * x, r * y, 0.0);
        let half = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            vec![
                at(1.0, 0.0),
                at(1.0, 1.0),
                at(0.0, 1.0),
                at(-1.0, 1.0),
                at(-1.0, 0.0),
            ],
            Some(vec![1.0, w, 1.0, w, 1.0]),
        )
        .unwrap();
        let pose = |x: f64| {
            Transform::rotation(
                Point3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 1.0).unit().unwrap(),
                2.0 * x,
            )
            .then(&Transform::translation(Vec3::new(0.0, 3.0 * x * x, x)))
        };
        let (lo, hi) = (Vec2::new(0.0, 0.3), Vec2::new(1.0, 1.7));
        let site = Vec2::new(0.4321, 0.9);
        let Some(Surface::Nurbs(s)) = carried_rational(&half, &pose, lo, hi, &[site], &[]).unwrap()
        else {
            panic!("not a spline");
        };
        assert!(s.weights().is_some());
        let on = pose(site.x).point(half.eval(site.y));
        assert!(s.eval(site.x, site.y).dist(on) <= 1e-12);
        let n = 61;
        for i in 0..=n {
            let x = i as f64 / n as f64;
            for j in 0..=n {
                let y = 2.0 * j as f64 / n as f64;
                let p = s.eval(x, y);
                let off = p.dist(pose(x).point(half.eval(y)));
                assert!(off <= SHEET_FIT, "({x}, {y}) {off:e}");
                let round = (p.dist(pose(x).point(center)) - r).abs();
                assert!(round <= SHEET_FIT, "({x}, {y}) {round:e}");
            }
        }
        let whole = NurbsCurve::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
            vec![
                at(1.0, 0.0),
                at(1.0, 1.0),
                at(0.0, 1.0),
                at(-1.0, 1.0),
                at(-1.0, 0.0),
                at(-1.0, -1.0),
                at(0.0, -1.0),
                at(1.0, -1.0),
                at(1.0, 0.0),
            ],
            Some(vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0]),
        )
        .unwrap();
        let (lo, hi) = (Vec2::new(0.0, 0.5), Vec2::new(1.0, 3.5));
        assert!(
            carried_rational(&whole, &pose, lo, hi, &[], &[])
                .unwrap()
                .is_none()
        );
    }

    // A sheet that rises by 1 across a band a hundredth wide, `z = tanh((y − ½) / 0.01)`, needs
    // grid lines a few thousandths apart in the band and few elsewhere: the grid is refined only
    // where it strays, so it fits within the tolerance everywhere.
    #[test]
    fn a_sheet_with_a_steep_band_is_refined_in_the_band() {
        let map = |q: Vec2| Point3::new(q.x, q.y, ((q.y - 0.5) / 0.01).tanh() + q.x * q.x);
        let (lo, hi) = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
        let Surface::Nurbs(s) = surface(&map, lo, hi, 2.0, &|_, _| true, &[], &[]).unwrap() else {
            panic!("not a spline");
        };
        let n = 97;
        for i in 0..=n {
            for j in 0..=n {
                let q = Vec2::new(i as f64 / n as f64, j as f64 / n as f64);
                let d = s.eval(q.x, q.y).dist(map(q));
                assert!(d <= 10.0 * SHEET_FIT, "{d} at {q:?}");
            }
        }
        // An even grid fine enough for the band would hold hundreds of rows.
        assert!(
            s.control_points().len() < 64 * 200,
            "{}",
            s.control_points().len()
        );
    }

    // The sheet `(u + v, (u − v)², (u − v)³)` has both tangents along x where `u = v`: a cusp, past
    // which it folds back. A cubic, its quintic interpolant is exact. The point at `(½, ½)` is
    // found there from a start a little off, as both ends of two edges meeting at a cusp of a
    // swept face must be: the distance falls only with the fourth power of the step there.
    #[test]
    fn a_point_at_a_cusp_projects_to_its_own_parameters() {
        let map = |q: Vec2| {
            let w = q.x - q.y;
            Point3::new(q.x + q.y, w * w, w * w * w)
        };
        let lines: Vec<f64> = (0..=8).map(|i| i as f64 / 8.0).collect();
        let s = grid(&map, &lines, &lines).unwrap();
        let foot = Vec2::new(0.5, 0.5);
        for hint in [
            Vec2::new(0.503, 0.497),
            Vec2::new(0.49, 0.51),
            Vec2::new(0.52, 0.5),
        ] {
            let uv = s.project_near(map(foot), hint);
            assert!(uv.dist(foot) <= 2e-8, "{uv:?} from {hint:?}");
        }
    }

    // `(3u⁴ + u²v, 4u³ + 2uv, v)` folds along `v = −6u²` and runs through itself along `v = −2u²`,
    // where a region on it ends: the two touch at the swallowtail, so that a fold out there by any
    // way comes into the region. The sheet comes within its fit of the map well before its fold does.
    #[test]
    fn a_fit_folds_where_its_map_does_at_a_swallowtail() {
        let map = |q: Vec2| {
            let (u, v) = (q.x.exp() - 1.0, q.y * q.x.exp());
            let uu = u * u;
            Point3::new(uu * (3.0 * uu + v), u * (4.0 * uu + 2.0 * v), v)
        };
        let (lo, hi, tip) = (Vec2::new(-0.8, -0.6), Vec2::new(0.9, 0.7), Vec2::ZERO);
        let many = |qs: &[Vec2]| qs.iter().map(|&q| map(q)).collect();
        let off = |folds: &[Vec2]| {
            let s = surface_by(
                &map,
                &many,
                lo,
                hi,
                1.0,
                &|_, _| true,
                &[tip],
                &[],
                folds,
                &|_| None,
            );
            let Surface::Nurbs(s) = s.unwrap() else {
                panic!("not a spline");
            };
            fold(&s, tip).unwrap().1
        };
        let (free, held) = (off(&[]), off(&[tip]));
        assert!(free > SHEET_FIT && held <= SHEET_FIT, "{free:e} {held:e}");
    }
}
