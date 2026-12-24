//! How much a spline face bends: a bound on its normal curvature over each piece of it, and over
//! its polynomials' continuation a little past the ends of its parameters.
//!
//! A piece is a rational Bézier patch `X = x/w`. Its polynomials `U = w²·X_u`, `V = w²·X_v`,
//! `N = w³·X_u × X_v` and `P_ij = w²·N·X_ij` lie within their control values' bounds (Farouki and
//! Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988). A unit way
//! `ξ·X_u + η·X_v` on the surface has `|ξ| ≤ w·|V|/|N|` and `|η| ≤ w·|U|/|N|`, the inverse of its
//! height in the parallelogram of the two slopes, so the normal curvature along it,
//! `ξ²·n·X_uu + 2ξη·n·X_uv + η²·n·X_vv` for the unit normal `n`, is no more than
//! `(|P_uu|·|V|² + 2·|P_uv|·|U|·|V| + |P_vv|·|U|²)/|N|³`.
//!
//! How fast the bend itself changes over the surface: along a curve `s` straight in the parameters whose
//! way `s′ = ξ·X_u + η·X_v` is a unit where it is asked, the normal curvature is `n·s″`, and it changes
//! by `n·s‴ + n′·s″`. Of that `2·II(s′, s″)` is the curve's own turning in the surface, so along the
//! surface's straightest curve it is no more than `|s‴| + 3κ|s″|`, `κ` the bend.

use std::{
    f64::consts::FRAC_PI_2,
    sync::{Arc, OnceLock, PoisonError},
};

use crate::{
    codec::{Codec, Writer},
    geom::{
        Bezier, NurbsSurface, Surface,
        bernstein::{Net, halves},
    },
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::bvh::Bvh,
    sweep::solid::funnel::spline_form,
    tol,
    topo::{Brep, FaceId},
};

/// How far past an end of the face's parameters the surface is read, as shares of the piece it ends in
/// ([`Side::of`]), its last pieces continued where it ends itself, up to as far as a ball as wide either
/// way as the piece may ask ([`WAY`]): the farther the looser the bound, and a point farther out has none,
/// so the least over all is taken. Each is true, whatever the shares are; the two under `WAY` are a
/// choice, for points near the face, where a looser bound leaves more of the depth to be read. With
/// `WAY` alone the short spiroid hob is refused for its reads; with either of the two beside it, or a
/// quarter besides, the solid is the same.
const PAST: [f64; 3] = [0.5, 1.0, WAY];

/// The longest way over a surface between two points in a ball, for the ball's radius: they are no
/// farther apart than its width, and along a surface whose radii of curvature are twice the ball's or
/// more, a twentieth more.
const WAY: f64 = 2.1;

/// The most a piece is halved for its bound: a fail-safe. The bound of a part still loose by then is as
/// true, and infinite where the part's normals are not told to keep to one side: a piece with no bound,
/// about which the depth is read instead, and an edge beside it left whole.
const HALVES: usize = 8;

/// A spline face's pieces and, once asked, the most each bends.
#[derive(Debug)]
pub(crate) struct Bend {
    /// Its pieces, read past it by each of [`PAST`].
    all: Vec<Pieces>,
}

/// A spline face's pieces, and those a little past its ends.
#[derive(Debug)]
struct Pieces {
    /// Over each piece's box, in the pieces' order.
    tree: Bvh,
    own: Vec<Piece>,
    /// The parameters' ends, along each where the surface closes on itself.
    round: [Option<(f64, f64)>; 2],
    /// Whether across every knot inside, along u and v, the pieces bend alike: their second derivatives
    /// go on into each other.
    even: [bool; 2],
}

#[derive(Debug)]
struct Piece {
    /// Its homogeneous coordinates about `center`.
    x: [Net; 3],
    w: Net,
    /// Of its width along u and v, the least share that lies between the face's end and where it is read
    /// to; infinite where it is not read to there.
    past: [f64; 2],
    /// The box of what of the piece lies between the face's ends; `None` of one past them.
    own: Option<Aabb>,
    /// Its least and greatest parameters.
    span: (Vec2, Vec2),
    most: OnceLock<Bound>,
    turns: OnceLock<f64>,
}

/// What is known of a piece all over.
#[derive(Debug)]
struct Bound {
    /// The most it bends.
    bend: f64,
    /// The least way over it from an end of the face to where it is read to.
    room: f64,
    /// The way its normals point together, and the widest angle any makes with that.
    way: Vec3,
    wide: f64,
}

pub(super) type Net3 = [Net; 3];

fn dot(a: &Net3, b: &Net3) -> Net {
    (a[0].times(&b[0]).plus(&a[1].times(&b[1]))).plus(&a[2].times(&b[2]))
}

fn cross(a: &Net3, b: &Net3) -> Net3 {
    let k = |i: usize, j: usize| a[i].times(&b[j]).minus(&a[j].times(&b[i]));
    [k(1, 2), k(2, 0), k(0, 1)]
}

pub(super) fn each(a: &Net3, f: impl Fn(&Net) -> Net) -> Net3 {
    [f(&a[0]), f(&a[1]), f(&a[2])]
}

pub(super) fn sum(a: &Net3, b: &Net3, k: f64) -> Net3 {
    [0, 1, 2].map(|i| a[i].plus(&b[i].scaled(k)))
}

fn most(n: &Net) -> f64 {
    let (lo, hi) = n.range();
    lo.abs().max(hi.abs())
}

fn control(a: &Net3, k: usize) -> Vec3 {
    Vec3::new(a[0].c[k], a[1].c[k], a[2].c[k])
}

/// The longest control vector, which no value is longer than.
pub(super) fn longest(a: &Net3) -> f64 {
    (0..a[0].c.len())
        .map(|k| control(a, k).norm())
        .fold(0.0, f64::max)
}

/// The polynomial over its square stretched to `[−lo, 1 + hi]` along u or v.
fn stretched(n: &Net, across_u: bool, lo: f64, hi: f64) -> Net {
    // How many lines of points run that way, of how many each, and how far apart in the net the lines
    // stand and the points of one do.
    let (lines, len, aside, along) = if across_u {
        (n.cols, n.rows, 1, n.cols)
    } else {
        (n.rows, n.cols, n.cols, 1)
    };
    let at = |line: usize, k: usize| line * aside + k * along;
    let mut out = n.clone();
    for line in 0..lines {
        let own: Vec<f64> = (0..len).map(|k| n.c[at(line, k)]).collect();
        let [first, _] = halves(&own, 1.0 + hi);
        let [_, whole] = halves(&first, -lo / (1.0 + hi));
        for (k, x) in whole.into_iter().enumerate() {
            out.c[at(line, k)] = x;
        }
    }
    out
}

/// Along one parameter, how far a face goes and how far past it its surface is read.
#[derive(Clone, Copy, Debug)]
struct Side {
    face: (f64, f64),
    read: (f64, f64),
}

impl Side {
    /// Along a parameter of a surface that ends at `ends`, with these knots, for a face that goes from
    /// `face.0` to `face.1`: read past each end by the share `by` of the piece the face ends in. Of a
    /// piece it cuts short that is of what it leaves, or of the piece beside that where it is wider.
    fn of(knots: &[f64], ends: (f64, f64), face: (f64, f64), by: f64) -> Side {
        let (a, b) = (face.0.max(ends.0), face.1.min(ends.1));
        // An outline that tells no width of it leaves the whole.
        let (a, b) = if a < b { (a, b) } else { ends };
        let inner = knots.iter().filter(|&&t| a < t && t < b);
        let mut ends: Vec<&f64> = std::iter::once(&a).chain(inner).chain([&b]).collect();
        ends.dedup();
        let wide = Vec::from_iter(ends.windows(2).map(|piece| piece[1] - piece[0]));
        let share = |own: f64, beside: Option<&f64>, end: f64| match beside {
            Some(&w) if !knots.contains(&end) => by * own.max(w),
            _ => by * own,
        };
        let n = wide.len();
        let before = share(wide[0], wide.get(1), a);
        let after = share(wide[n - 1], wide[..n - 1].last(), b);
        Side {
            face: (a, b),
            read: (a - before, b + after),
        }
    }

    /// Along a parameter the surface closes on itself along: all of it.
    fn round(ends: (f64, f64)) -> Side {
        Side {
            face: ends,
            read: ends,
        }
    }

    /// What is read of a piece from `lo` to `hi` of a surface that ends at `ends`: it is continued
    /// where it is the last. `None` where nothing is.
    fn cut(&self, (lo, hi): (f64, f64), ends: (f64, f64)) -> Option<(f64, f64)> {
        let (a, b) = self.read;
        let from = if lo <= ends.0 { a } else { lo.max(a) };
        let to = if hi >= ends.1 { b } else { hi.min(b) };
        (from < to).then_some((from, to))
    }

    /// Of a piece read from `lo` to `hi`, the least share between the face's end and where the surface is
    /// read to.
    fn past(&self, (lo, hi): (f64, f64)) -> f64 {
        let mut least = f64::INFINITY;
        if self.read.0 < self.face.0 && lo <= self.read.0 {
            least = (self.face.0.min(hi) - lo) / (hi - lo);
        }
        if self.read.1 > self.face.1 && hi >= self.read.1 {
            least = least.min((hi - self.face.1.max(lo)) / (hi - lo));
        }
        least
    }
}

impl Piece {
    /// What is read of the piece `bz` of a surface that ends at `ends`, along u and v; `None` inside where
    /// nothing is, and outside where its weights are not known to be more than nothing.
    fn of(
        bz: &Bezier,
        ends: [(f64, f64); 2],
        [along_u, along_v]: [&Side; 2],
    ) -> Option<Option<(Aabb, Piece)>> {
        let (rows, cols) = bz.shape();
        let (us, vs) = ((bz.lo.x, bz.hi.x), (bz.lo.y, bz.hi.y));
        let (Some(u), Some(v)) = (along_u.cut(us, ends[0]), along_v.cut(vs, ends[1])) else {
            return Some(None);
        };
        // The piece's polynomials over the square from `u.0`, `v.0` to `u.1`, `v.1`.
        let over = |u: (f64, f64), v: (f64, f64), f: &dyn Fn(&[f64; 4]) -> f64| {
            let n = Net {
                rows,
                cols,
                c: bz.points().iter().map(f).collect(),
            };
            let by = |(lo, hi): (f64, f64), (a, b): (f64, f64)| {
                ((lo - a) / (hi - lo), (b - hi) / (hi - lo))
            };
            let ((a, b), (c, d)) = (by(us, u), by(vs, v));
            stretched(&stretched(&n, true, a, b), false, c, d)
        };
        let boxed = |x: &Net3, w: &Net| {
            let mut bb = Aabb::EMPTY;
            (0..w.c.len()).for_each(|k| bb.add(Point3::ZERO + control(x, k) / w.c[k]));
            bb
        };
        let w = over(u, v, &|h| h[3]);
        if w.range().0 <= 0.0 {
            return None;
        }
        let bb = boxed(&[0, 1, 2].map(|k| over(u, v, &|h| h[k])), &w);
        let c = (bb.min + bb.max) * 0.5;
        let inner = |a: (f64, f64), s: &Side| (a.0.max(s.face.0), a.1.min(s.face.1));
        let (iu, iv) = (inner(u, along_u), inner(v, along_v));
        let own = (iu.0 < iu.1 && iv.0 < iv.1).then(|| {
            let x = [0, 1, 2].map(|k| over(iu, iv, &|h| h[k]));
            boxed(&x, &over(iu, iv, &|h| h[3]))
        });
        let piece = Piece {
            x: [0, 1, 2].map(|k| over(u, v, &|h| h[k] - c[k] * h[3])),
            w,
            past: [along_u.past(u), along_v.past(v)],
            own,
            span: (bz.lo, bz.hi),
            most: OnceLock::new(),
            turns: OnceLock::new(),
        };
        Some(Some((bb, piece)))
    }

    /// The polynomial normal `N`.
    fn normal(&self) -> Net3 {
        let (x, w) = (&self.x, &self.w);
        let d = |n: &Net, u: bool| n.derivative(u);
        let (xu, xv) = (each(x, |n| d(n, true)), each(x, |n| d(n, false)));
        let (wu, wv) = (d(w, true), d(w, false));
        let first = each(&cross(&xu, &xv), |n| n.times(w));
        let first = sum(&first, &each(&cross(x, &xv), |n| n.times(&wu)), -1.0);
        sum(&first, &each(&cross(&xu, x), |n| n.times(&wv)), -1.0)
    }

    fn bound(&self) -> Bound {
        let (x, w) = (&self.x, &self.w);
        let d = |n: &Net, u: bool| n.derivative(u);
        let slope = |u: bool| {
            let (dx, dw) = (each(x, |n| d(n, u)), d(w, u));
            sum(&each(&dx, |n| n.times(w)), &each(x, |n| n.times(&dw)), -1.0)
        };
        let (u, v) = (slope(true), slope(false));
        let n = self.normal();
        let (way, _) = steady(&n);
        let wide = (0..n[0].c.len())
            .map(|k| control(&n, k).angle(way))
            .fold(0.0, f64::max);
        let nx = dot(&n, x);
        let second = |a: bool, b: bool| {
            let ddx = each(x, |k| d(&d(k, a), b));
            (dot(&n, &ddx).times(w)).minus(&nx.times(&d(&d(w, a), b)))
        };
        let p = [
            second(true, true),
            second(true, false),
            second(false, false),
        ];
        let (mut bend, mut room) = (0.0f64, f64::INFINITY);
        let mut parts = vec![(u, v, n, p, w.clone(), 0)];
        // The most it is known to bend by this measure somewhere: at a corner of a part.
        let mut some = 0.0f64;
        while let Some((u, v, n, p, w, depth)) = parts.pop() {
            let (_, least) = steady(&n);
            let (lu, lv, lw) = (longest(&u), longest(&v), most(&w));
            let by = |p: [f64; 3], lu: f64, lv: f64, ln: f64| {
                (p[0].abs() * lv * lv + 2.0 * p[1].abs() * lu * lv + p[2].abs() * lu * lu)
                    / ln.powi(3)
            };
            let at = |a: &Net3| control(a, 0).norm();
            if at(&n) > 0.0 {
                let p = [0, 1, 2].map(|k| p[k].c[0]);
                some = some.max(by(p, at(&u), at(&v), at(&n)));
            }
            let own = by([0, 1, 2].map(|k| most(&p[k])), lu, lv, least);
            // Halved while either is more than twice what it is known to come to: how near the bound is
            // asked to be is a matter of cost alone, as any is true.
            let loose = least <= 0.0 || longest(&n) > 2.0 * least || own > 2.0 * some;
            if loose && depth < HALVES {
                let across = depth % 2 == 0;
                let cut3 = |a: &Net3| {
                    let [a, b, c] = each2(a, across);
                    let ([a0, a1], [b0, b1], [c0, c1]) = (a, b, c);
                    [[a0, b0, c0], [a1, b1, c1]]
                };
                let ([u0, u1], [v0, v1], [n0, n1], [p0, p1]) =
                    (cut3(&u), cut3(&v), cut3(&n), cut3(&p));
                let [w0, w1] = w.halves(across);
                parts.push((u0, v0, n0, p0, w0, depth + 1));
                parts.push((u1, v1, n1, p1, w1, depth + 1));
                continue;
            }
            if least <= 0.0 {
                bend = f64::INFINITY;
                break;
            }
            bend = bend.max(own);
            for (share, across) in [(self.past[0], lv), (self.past[1], lu)] {
                room = room.min(share * least / (lw * across));
            }
        }
        Bound {
            bend,
            room,
            way,
            wide,
        }
    }

    /// No less than how fast the normal curvature changes over the piece, by the length gone.
    fn turning(&self, bend: f64) -> f64 {
        let d = |n: &Net, u: bool| n.derivative(u);
        let d3 = |a: &Net3, u: bool| each(a, |n| d(n, u));
        // The derivatives by how many times along u and v, those of one order together.
        let over = |x: &Net3, w: &Net| {
            let (xu, xv) = (d3(x, true), d3(x, false));
            let (wu, wv) = (d(w, true), d(w, false));
            let two = [d3(&xu, true), d3(&xu, false), d3(&xv, false)];
            let wtwo = [d(&wu, true), d(&wu, false), d(&wv, false)];
            let three = [
                d3(&two[0], true),
                d3(&two[0], false),
                d3(&two[1], false),
                d3(&two[2], false),
            ];
            let wthree = [
                d(&wtwo[0], true),
                d(&wtwo[0], false),
                d(&wtwo[1], false),
                d(&wtwo[2], false),
            ];
            let xs: Vec<Net3> = [x.clone(), xu, xv]
                .into_iter()
                .chain(two)
                .chain(three)
                .collect();
            let ws: Vec<Net> = [w.clone(), wu, wv]
                .into_iter()
                .chain(wtwo)
                .chain(wthree)
                .collect();
            (xs, ws)
        };
        let (xs, ws) = over(&self.x, &self.w);
        let mut most_of = 0.0f64;
        let mut parts = vec![(xs, ws, self.normal(), 0)];
        while let Some((xs, ws, n, depth)) = parts.pop() {
            let (_, least) = steady(&n);
            // As near as [`Piece::bound`] asks.
            if (least <= 0.0 || longest(&n) > 2.0 * least) && depth < HALVES {
                let across = depth % 2 == 0;
                let cut = |x: &Net3| {
                    let [[a0, a1], [b0, b1], [c0, c1]] = each2(x, across);
                    ([a0, b0, c0], [a1, b1, c1])
                };
                let (x0, x1): (Vec<Net3>, Vec<Net3>) = xs.iter().map(cut).unzip();
                let (w0, w1): (Vec<Net>, Vec<Net>) =
                    (ws.iter().map(|w| w.halves(across).into())).unzip();
                let (n0, n1) = cut(&n);
                parts.push((x0, w0, n0, depth + 1));
                parts.push((x1, w1, n1, depth + 1));
                continue;
            }
            let low = ws[0].range().0;
            if least <= 0.0 || low <= 0.0 {
                return f64::INFINITY;
            }
            // `x = w·X` and Leibniz's rule: `w·X_a = x_a − X·w_a`, and so on.
            let (x, w): (Vec<f64>, Vec<f64>) =
                (xs.iter().zip(&ws).map(|(x, w)| (longest(x), most(w)))).unzip();
            let p = x[0] / low;
            let [u, v] = [1, 2].map(|i| (x[i] + p * w[i]) / low);
            let [uu, uv, vv] = [
                (x[3] + 2.0 * u * w[1] + p * w[3]) / low,
                (x[4] + u * w[2] + v * w[1] + p * w[4]) / low,
                (x[5] + 2.0 * v * w[2] + p * w[5]) / low,
            ];
            let three = [
                x[6] + 3.0 * (uu * w[1] + u * w[3]) + p * w[6],
                x[7] + uu * w[2] + 2.0 * uv * w[1] + 2.0 * u * w[4] + v * w[3] + p * w[7],
                x[8] + vv * w[1] + 2.0 * uv * w[2] + 2.0 * v * w[4] + u * w[5] + p * w[8],
                x[9] + 3.0 * (vv * w[2] + v * w[5]) + p * w[9],
            ]
            .map(|x| x / low);
            // The most a unit way has of each parameter: `|X_v|/|X_u × X_v|`, and the other's.
            let square = least / w[0].powi(3);
            let (a, b) = (v / square, u / square);
            let second = uu * a * a + 2.0 * uv * a * b + vv * b * b;
            let third = three[0] * a.powi(3)
                + 3.0 * three[1] * a * a * b
                + 3.0 * three[2] * a * b * b
                + three[3] * b.powi(3);
            most_of = most_of.max(third + 3.0 * bend * second);
        }
        most_of
    }
}

fn each2(a: &Net3, across_u: bool) -> [[Net; 2]; 3] {
    [0, 1, 2].map(|k| a[k].halves(across_u))
}

/// Whether some knot inside is repeated so often that the surface may have a crease there.
fn creased(degree: usize, knots: &[f64], t: f64) -> bool {
    knots.iter().filter(|&&k| k == t).count() >= degree
}

/// Whether two pieces' normals agree all along the border they share, the end of `a` along u or v
/// and the start of `b`: nowhere so far apart that it moves a point's height by `tol::LINEAR` over
/// `size`, the surface's own.
fn smooth(a: &Net3, b: &Net3, across_u: bool, size: f64) -> bool {
    let border = |n: &Net3, last: bool| {
        each(n, |n| {
            let c = if across_u {
                let row = if last { n.rows - 1 } else { 0 };
                (0..n.cols).map(|j| n.at(row, j)).collect()
            } else {
                let col = if last { n.cols - 1 } else { 0 };
                (0..n.rows).map(|i| n.at(i, col)).collect::<Vec<f64>>()
            };
            Net {
                rows: 1,
                cols: c.len(),
                c,
            }
        })
    };
    let (a, b) = (border(a, true), border(b, false));
    let (e, least) = steady(&a);
    let (f, least_b) = steady(&b);
    let turn = longest(&cross(&a, &b));
    e.dot(f) > 0.0 && least > 0.0 && least_b > 0.0 && turn * size <= tol::LINEAR * least * least_b
}

/// The way the control vectors point together, and the least of them along it, which no value is
/// shorter than where it is more than zero.
fn steady(n: &Net3) -> (Vec3, f64) {
    let len = n[0].c.len();
    let e = (0..len)
        .fold(Vec3::ZERO, |a, k| a + control(n, k))
        .unit_or_zero();
    let least = (0..len)
        .map(|k| control(n, k).dot(e))
        .fold(f64::INFINITY, f64::min);
    (e, least)
}

/// No less than the normal curvature, either way, within `r` of `c` of `surface`, and of its
/// continuation past a spline's ends; `own` is a spline's bend.
pub(super) fn greatest(surface: &Surface, own: &Option<Arc<Bend>>, c: Point3, r: f64) -> f64 {
    match surface {
        Surface::Plane(_) => 0.0,
        Surface::Cylinder(s) => 1.0 / s.radius,
        Surface::Sphere(s) => 1.0 / s.radius,
        Surface::Torus(s) if s.major > s.minor => (1.0 / s.minor).max(1.0 / (s.major - s.minor)),
        // Round the axis at the least distance from it in the ball.
        Surface::Cone(s) => {
            let l = s.frame.to_local(c);
            let least = l.x.hypot(l.y) - r;
            if least > 0.0 {
                s.half_angle.cos().abs() / least
            } else {
                f64::INFINITY
            }
        }
        _ => own.as_ref().map_or(f64::INFINITY, |b| b.most(c, r)),
    }
}

/// The most of `3a²c` over `a² + c² = 1`: what the turn of a height's own way adds to its third
/// derivative along a unit way, by the square of the bend ([`third`]): `2/√3`, at `a² = ⅔`.
const TURNED: f64 = 1.154_700_538_379_251_7;

/// No less than the third derivative, along any straight unit way, of the height over `surface` within
/// `r` of `c`, and of a spline's over its continuation past its ends; infinite where none is known.
/// `bend` is what [`greatest`] gives there, `bend·r` no more than a half.
///
/// The height `φ` has the unit slope `n`, `H = D²φ` with `H·n = 0`, and from that `D³φ(n, x, y) =
/// −Hx·Hy`: so along `a·e + c·n`, `e` along the surface, it is `a³·D³φ(e, e, e) − 3a²c·|He|²`. Off the
/// surface by `l` a way along it is the surface's own drawn out by `1 + lκ`, and `D³φ(e, e, e)` is how
/// fast the surface's bend changes along the ways so drawn, three times over. It is nothing on a
/// cylinder and a sphere. A cone's height is that over a cylinder and one along its axis; a torus's is
/// the distance from its circle, `√((ρ − R)² + h²)`, by the chain rule from `ρ`, that from its axis.
pub(super) fn third(
    surface: &Surface,
    own: &Option<Arc<Bend>>,
    c: Point3,
    r: f64,
    bend: f64,
) -> f64 {
    let off = |frame: &crate::math::Frame| {
        let l = frame.to_local(c);
        (l.x.hypot(l.y), l.z)
    };
    let cube = |least: f64| match least > 0.0 {
        true => TURNED / (least * least),
        false => f64::INFINITY,
    };
    match surface {
        Surface::Plane(_) => 0.0,
        Surface::Cylinder(s) => cube(off(&s.frame).0 - r),
        Surface::Cone(s) => cube(off(&s.frame).0 - r) * s.half_angle.cos().abs(),
        Surface::Sphere(s) => cube(c.dist(s.frame.origin) - r),
        Surface::Torus(s) => {
            let (rho, h) = off(&s.frame);
            let (tube, axis) = ((rho - s.major).hypot(h) - r, rho - r);
            if tube > 0.0 && axis > 0.0 {
                cube(tube) + 3.0 / (tube * axis) + cube(axis)
            } else {
                f64::INFINITY
            }
        }
        _ => own.as_ref().map_or(f64::INFINITY, |b| {
            let drawn = 1.0 / (1.0 - bend * r);
            b.turning(c, r) * drawn.powi(3) + TURNED * (bend * drawn).powi(2)
        }),
    }
}

impl Bend {
    /// [`Bend::of`] a face, an extrusion's or a spline's, kept in its memo: whoever asks shares what is
    /// worked out of its pieces.
    pub(super) fn of_face(body: &Brep, f: FaceId) -> Option<Arc<Bend>> {
        let s = &body.face(f).surface;
        if !matches!(s, Surface::Extrusion(_) | Surface::Nurbs(_)) {
            return None;
        }
        let uv = crate::measure::face_uv_bounds(body, f);
        let mut key = Writer::default();
        s.put(&mut key);
        uv.put(&mut key);
        let mut kept = (body.memo(f).bend.lock()).unwrap_or_else(PoisonError::into_inner);
        if let Some((of, bend)) = &*kept
            && *of == key.0
        {
            return bend.clone();
        }
        let bend = Bend::of(s, uv).map(Arc::new);
        *kept = Some((key.0, bend.clone()));
        bend
    }

    /// The bend of `surface` over the parameters `uv` of a face on it, and a little past them. `None` for
    /// a surface that is no spline, or one with a crease there. What the surface does farther out is not
    /// asked: a spline run on past its face may go anywhere.
    pub(super) fn of(surface: &Surface, uv: (Vec2, Vec2)) -> Option<Bend> {
        let own = spline_form(surface, uv);
        let n: &NurbsSurface = match (&own, surface) {
            (Some(n), _) => n,
            (None, Surface::Nurbs(n)) => n,
            _ => return None,
        };
        let first = Pieces::of(n, uv, PAST[0])?;
        let more = PAST[1..].iter().filter_map(|&by| Pieces::of(n, uv, by));
        Some(Bend {
            all: std::iter::once(first).chain(more).collect(),
        })
    }

    /// The least of [`Pieces::most`].
    pub(super) fn most(&self, c: Point3, r: f64) -> f64 {
        (self.all.iter())
            .map(|p| p.most(c, r).0)
            .fold(f64::INFINITY, f64::min)
    }

    /// The least of how fast the pieces' bends are bounded to change within `r` of `c`: none is where
    /// two that do not bend alike on their border come near.
    fn turning(&self, c: Point3, r: f64) -> f64 {
        let own = |p: &Pieces| {
            let (bend, hung) = p.most(c, r);
            let spans: Vec<_> = hung.iter().map(|&k| p.own[k].span).collect();
            let one = |i: usize| {
                p.even[i]
                    || spans.windows(2).all(|w| match i {
                        0 => w[0].0.x == w[1].0.x,
                        _ => w[0].0.y == w[1].0.y,
                    })
            };
            if bend.is_infinite() || !one(0) || !one(1) {
                return f64::INFINITY;
            }
            (hung.iter())
                .map(|&k| {
                    let p = &p.own[k];
                    *(p.turns).get_or_init(|| p.turning(p.most.get_or_init(|| p.bound()).bend))
                })
                .fold(0.0, f64::max)
        };
        self.all.iter().map(own).fold(f64::INFINITY, f64::min)
    }
}

impl Pieces {
    /// Those of `n` over the parameters `uv` of a face, read past its ends by the share `by`; `None` where
    /// there may be a crease among them.
    fn of(n: &NurbsSurface, uv: (Vec2, Vec2), by: f64) -> Option<Pieces> {
        let ((p, q), (ku, kv)) = (n.degrees(), n.knots());
        let (us, vs) = n.domain();
        let (round_u, round_v) = (n.u_period().is_some(), n.v_period().is_some());
        let side = |round: bool, knots: &[f64], ends: (f64, f64), face: (f64, f64)| {
            if round {
                Side::round(ends)
            } else {
                Side::of(knots, ends, face, by)
            }
        };
        let along_u = side(round_u, ku, us, (uv.0.x, uv.1.x));
        let along_v = side(round_v, kv, vs, (uv.0.y, uv.1.y));
        let mut boxes = Vec::new();
        let mut own: Vec<Piece> = Vec::new();
        for bz in n.beziers() {
            if let Some((bb, piece)) = Piece::of(bz, [us, vs], [&along_u, &along_v])? {
                boxes.push(bb);
                own.push(piece);
            }
        }
        // Where a knot is repeated so often that the surface may have a crease, it must have none,
        // nor where one that closes on itself does.
        let mut all = Aabb::EMPTY;
        own.iter()
            .filter_map(|p| p.own.as_ref())
            .for_each(|b| all.union(b));
        let size = all.diagonal();
        for a in &own {
            let (lo, hi) = a.span;
            let seam_u = if hi.x < us.1 {
                creased(p, ku, hi.x)
            } else {
                round_u
            };
            let seam_v = if hi.y < vs.1 {
                creased(q, kv, hi.y)
            } else {
                round_v
            };
            let next_u = if hi.x < us.1 { hi.x } else { us.0 };
            let next_v = if hi.y < vs.1 { hi.y } else { vs.0 };
            for b in own.iter().filter(|_| seam_u || seam_v) {
                let to = b.span.0;
                let after_u = seam_u && to.x == next_u && to.y == lo.y;
                let after_v = seam_v && to.y == next_v && to.x == lo.x;
                if (after_u || after_v) && !smooth(&a.normal(), &b.normal(), after_u, size) {
                    return None;
                }
            }
        }
        // A knot repeated `k` times leaves all derivatives but the last `k` going on through it.
        let even = |degree: usize, knots: &[f64], ends: (f64, f64), side: &Side| {
            let (a, b) = (side.read.0.max(ends.0), side.read.1.min(ends.1));
            (knots.iter().filter(|&&t| t > a && t < b))
                .all(|t| knots.iter().filter(|x| *x == t).count() + 2 <= degree)
        };
        Some(Pieces {
            tree: Bvh::of_boxes(boxes),
            own,
            round: [round_u.then_some(us), round_v.then_some(vs)],
            even: [
                !round_u && even(p, ku, us, &along_u),
                !round_v && even(q, kv, vs, &along_v),
            ],
        })
    }

    /// No less than the surface's normal curvature, either way, within `r` of `c`; without a bound
    /// where that reaches farther past the face's ends than its pieces are read, or
    /// where the surface may come by the ball twice: where its pieces near the ball do not hang
    /// together there, or their normals do not all point to one side. What only the continuation of
    /// some pieces brings near, as a thread's runs over its next turn, is let go where others that
    /// come near themselves do not hang together with it. With it the pieces it is of.
    fn most(&self, c: Point3, r: f64) -> (f64, Vec<usize>) {
        let mut bb = Aabb::EMPTY;
        bb.add(c);
        let mut near = Vec::new();
        self.tree.within(&bb, r, &mut near);
        let known = |k: usize| self.own[k].most.get_or_init(|| self.own[k].bound());
        let own = |k: &usize| {
            let Some(b) = &self.own[*k].own else {
                return false;
            };
            let near = Point3::new(
                c.x.clamp(b.min.x, b.max.x),
                c.y.clamp(b.min.y, b.max.y),
                c.z.clamp(b.min.z, b.max.z),
            );
            near.dist(c) <= r
        };
        // The pieces near that hang together, those that come near themselves first.
        near.sort_unstable_by_key(|k| (!own(k), *k));
        let real = near.first().is_some_and(own);
        let mut found: Option<(f64, Vec<usize>)> = None;
        while let Some(&first) = near.first() {
            if found.is_some() {
                if real && !own(&first) {
                    break;
                }
                return (f64::INFINITY, Vec::new());
            }
            near.remove(0);
            let way = known(first).way;
            let mut most = 0.0;
            let mut hung = vec![first];
            let mut done = 0;
            while done < hung.len() {
                let k = hung[done];
                done += 1;
                let b = known(k);
                if WAY * r > b.room || b.way.angle(way) + b.wide >= FRAC_PI_2 {
                    return (f64::INFINITY, Vec::new());
                }
                most = b.bend.max(most);
                let (next, rest) = (near.into_iter()).partition(|&j| self.touch(k, j));
                hung.extend::<Vec<usize>>(next);
                near = rest;
            }
            found = Some((most, hung));
        }
        found.unwrap_or_default()
    }

    /// Whether two pieces meet in the parameters.
    fn touch(&self, i: usize, j: usize) -> bool {
        let along: [fn(Vec2) -> f64; 2] = [|q| q.x, |q| q.y];
        along.iter().zip(self.round).all(|(x, round)| {
            let [a, b] = [i, j].map(|k| (x(self.own[k].span.0), x(self.own[k].span.1)));
            // From the last of a closed parameter on to its first.
            let wraps = |end: f64, start: f64| round == Some((start, end));
            a.0 <= b.1 && b.0 <= a.1 || wraps(a.1, b.0) || wraps(b.1, a.0)
        })
    }
}
