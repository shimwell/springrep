//! A bound on how far a face lies from a surface, over the whole face rather than at samples of
//! it: what a sample between two others could miss is bounded from the control points.
//!
//! The face's parameter box is cut into cells. Over a cell the face's surface `S` is its
//! second-order Taylor polynomial about the cell's middle and a remainder, and so is the other
//! surface `T` about the foot of that middle. A quadratic map from the cell to `T`'s parameters
//! takes each point of the cell to a point of `T` near it, chosen so that the tangential parts of
//! the two polynomials cancel. What is left is the gap at the middle, the differences of slope and
//! of curvature across the surfaces, and terms of third order in the cell's size: their sum bounds
//! the distance from every point of the cell to `T`. A cell whose bound is over the tolerance is
//! halved.
//!
//! The remainder of a spline is bounded on each of its polynomial pieces from the control points
//! of its second derivative there, which hold it in their convex hull (L. Piegl and W. Tiller,
//! *The NURBS Book*, 2nd ed., 1997, ch. 1), so no bump of a spline is missed however narrow it is.
//! A rational spline's follow from its homogeneous form by the quotient rule.

use super::super::domain::{Cells, DomainOf, Run};
use super::lay::foot_from;
use crate::{
    Result,
    ctx::Ctx,
    geom::{Curve, NurbsSurface, Surface, bezier_runs},
    math::{Vec2, Vec3},
    tol,
};

/// The most cells a face is cut into before its distance is given up as not shown.
const CELLS: usize = 1 << 18;
/// How many cells are bounded between two looks at whether the run was canceled.
const POLL: usize = 256;

/// Whether every point of the face with domain `dom` is shown to lie within `tolerance` of
/// surface `to`. The answer is `false` where a point lies farther, and where the bound cannot be
/// brought within the tolerance in [`CELLS`] cells.
///
/// Past an end of a spline, `to` is taken on with the second derivatives it ends with. The caller
/// checks the face's edges against `to` itself, and a face whose edges do not run past an end
/// does not either.
pub(super) fn shown_within<T: Run, C: Cells>(
    ctx: &Ctx,
    dom: &DomainOf<T, C>,
    to: &Surface,
    tolerance: f64,
) -> Result<bool> {
    let from = &dom.surface;
    let (Some(s), Some(t)) = (Form::of(from), Form::of(to)) else {
        return Ok(false);
    };
    let (lo, hi) = (dom.lo, dom.hi);
    let stops = |a: f64, b: f64, inner: Vec<f64>| {
        let mut all = vec![a];
        all.extend(inner);
        all.push(b);
        all
    };
    let us = stops(lo.x, hi.x, from.u_breakpoints(lo.x, hi.x));
    let vs = stops(lo.y, hi.y, from.v_breakpoints(lo.y, hi.y));
    let mut cells: Vec<(Vec2, Vec2, Option<Vec2>)> = Vec::new();
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (a, b) = (Vec2::new(u[0], v[0]), Vec2::new(u[1], v[1]));
            cells.push(((a + b) * 0.5, (b - a) * 0.5, None));
        }
    }
    // Round one axis a cell is as far from `to` all along u as it is at its middle.
    let reach = match &s {
        Form::Turned { origin, .. } => dom
            .boxes()
            .iter()
            .flatten()
            .map(|b| b.min.dist(*origin) + b.diagonal())
            .fold(0.0, f64::max),
        _ => 0.0,
    };
    let round = s.round_one_axis(&t, reach);
    let mut made = cells.len();
    let mut tried = 0;
    while let Some((c, r, hint)) = cells.pop() {
        if tried % POLL == 0 {
            ctx.poll()?;
        }
        tried += 1;
        let at = Jet::of(from, c);
        let off = |q: Vec2| to.eval(q.x, q.y).dist(at.p);
        let mut q = hint
            .and_then(|h| foot_from(to, at.p, h))
            .map(|(q, _)| t.clamped(q))
            .filter(|&q| off(q) <= tolerance)
            .unwrap_or_else(|| to.project(at.p));
        q = t.clamped(q);
        let far = off(q) > tolerance;
        if far {
            // A cell off the surface counts only where the face covers it.
            let (winding, clear) = dom.winding_clear(c);
            if winding != 0 {
                return Ok(false);
            }
            if clear > r.x.hypot(r.y) {
                continue;
            }
        }
        let foot = Jet::of(to, q);
        let pair = Pair::of(&at, &foot);
        let bound = |r: Vec2| match round {
            Some(apart) => apart + pair.bound(&s, &t, (c, &at), (q, &foot), Vec2::new(0.0, r.y)),
            None => pair.bound(&s, &t, (c, &at), (q, &foot), r),
        };
        if !far && bound(r) <= tolerance {
            continue;
        }
        made += 1;
        if made > CELLS {
            return Ok(false);
        }
        // Halved the way that brings the bound down further. Off the surface, outside the face, the
        // halves are to come clear of its outline, which is told in the parameters.
        let across_u = if far {
            r.x >= r.y
        } else if round.is_some() {
            false
        } else {
            let (u, v) = (
                bound(Vec2::new(0.5 * r.x, r.y)),
                bound(Vec2::new(r.x, 0.5 * r.y)),
            );
            if u == v {
                at.d[0].norm() * r.x >= at.d[1].norm() * r.y
            } else {
                u < v
            }
        };
        let (half, step) = if across_u {
            (Vec2::new(0.5 * r.x, r.y), Vec2::new(0.5 * r.x, 0.0))
        } else {
            (Vec2::new(r.x, 0.5 * r.y), Vec2::new(0.0, 0.5 * r.y))
        };
        // Too small a cell to halve: its middle and its ends are one number.
        if c + step == c {
            return Ok(false);
        }
        for step in [step, -step] {
            cells.push((c + step, half, pair.carried(q, step)));
        }
    }
    Ok(true)
}

/// A surface's point at a pair of parameters, with its first derivatives `[u, v]` and its second
/// `[uu, uv, vv]`.
struct Jet {
    p: Vec3,
    d: [Vec3; 2],
    dd: [Vec3; 3],
}

impl Jet {
    fn of(s: &Surface, at: Vec2) -> Jet {
        let (p, u, v) = s.d1(at.x, at.y);
        let (uu, uv, vv) = s.d2(at.x, at.y);
        Jet {
            p,
            d: [u, v],
            dd: [uu, uv, vv],
        }
    }
}

/// The quadratic map from offsets on one surface to offsets on another, and what the two surfaces'
/// Taylor polynomials differ by under it.
struct Pair {
    gap: f64,
    /// The map's first derivatives and its second, where the other surface's parameters are
    /// regular.
    map: Option<([Vec2; 2], [Vec2; 3])>,
    /// The differences left of the first derivatives and of the second.
    slope: [f64; 2],
    bend: [f64; 3],
}

impl Pair {
    fn of(s: &Jet, t: &Jet) -> Pair {
        let mut pair = Pair {
            gap: s.p.dist(t.p),
            map: None,
            slope: [0.0; 2],
            bend: [0.0; 3],
        };
        let [tu, tv] = t.d;
        let (a, b, c) = (tu.dot(tu), tu.dot(tv), tv.dot(tv));
        let det = a * c - b * b;
        if det.is_nan() || det <= 1e-24 * a * c {
            return pair;
        }
        // The step on the other surface nearest `w`, and what it leaves of it.
        let onto = |w: Vec3| {
            let (x, y) = (tu.dot(w), tv.dot(w));
            let step = Vec2::new((c * x - b * y) / det, (a * y - b * x) / det);
            (step, (w - tu * step.x - tv * step.y).norm())
        };
        let first = s.d.map(onto);
        let [p, q] = first.map(|f| f.0);
        let bent = |x: Vec2, y: Vec2| {
            t.dd[0] * (x.x * y.x) + t.dd[1] * (x.x * y.y + x.y * y.x) + t.dd[2] * (x.y * y.y)
        };
        let second = [
            onto(s.dd[0] - bent(p, p)),
            onto(s.dd[1] - bent(p, q)),
            onto(s.dd[2] - bent(q, q)),
        ];
        pair.slope = first.map(|f| f.1);
        pair.bend = second.map(|f| f.1);
        pair.map = Some(([p, q], second.map(|f| f.0)));
        pair
    }

    /// Where the map takes the point `step` from the middle, `q` being the middle's foot.
    fn carried(&self, q: Vec2, step: Vec2) -> Option<Vec2> {
        let (first, _) = self.map.as_ref()?;
        Some(q + first[0] * step.x + first[1] * step.y)
    }

    /// The most any point within `r` of the middle `c` of a cell of `s` lies from `t`, `q` being
    /// the foot of the middle: by the map, or where that is less, as at a pole of `t`, by how far
    /// the point lies from the middle.
    fn bound(
        &self,
        s: &Form,
        t: &Form,
        (c, at): (Vec2, &Jet),
        (q, foot): (Vec2, &Jet),
        r: Vec2,
    ) -> f64 {
        let square = [0.5 * r.x * r.x, r.x * r.y, 0.5 * r.y * r.y];
        let sum = |by: [f64; 2], with: [f64; 3]| {
            by[0] * r.x
                + by[1] * r.y
                + (with[0] * square[0] + with[1] * square[1] + with[2] * square[2])
        };
        let own = self.gap + s.remainder(c, r, at);
        let whole = own + sum(at.d.map(Vec3::norm), at.dd.map(Vec3::norm));
        let Some((first, second)) = &self.map else {
            return whole;
        };
        // The most the map's linear part, and its quadratic part, move each parameter.
        let x = Vec2::new(
            first[0].x.abs() * r.x + first[1].x.abs() * r.y,
            first[0].y.abs() * r.x + first[1].y.abs() * r.y,
        );
        let part =
            |k: fn(&Vec2) -> f64| (0..3).map(|i| k(&second[i]).abs() * square[i]).sum::<f64>();
        let y = Vec2::new(part(|b| b.x), part(|b| b.y));
        let [uu, uv, vv] = foot.dd.map(Vec3::norm);
        let mixed = uu * y.x * (x.x + 0.5 * y.x)
            + uv * (x.x * y.y + x.y * y.x + y.x * y.y)
            + vv * y.y * (x.y + 0.5 * y.y);
        let mapped = own + sum(self.slope, self.bend) + mixed + t.remainder(q, x + y, foot);
        mapped.min(whole)
    }
}

/// A surface in the form its remainder is bounded from.
enum Form {
    Plane,
    /// A curve moved along a line.
    Moved(Arc),
    /// A curve turned about the line through `origin` along the unit vector `axis`.
    Turned {
        arc: Arc,
        origin: Vec3,
        axis: Vec3,
    },
    /// Lines between two curves, each with the rate its parameter runs at, and where from.
    Ruled(Box<[(Arc, f64, f64); 2]>),
    Net(Pieces),
}

/// A curve, with its pieces where it is a spline.
enum Arc {
    /// The greatest third derivative of a line, a circle or an ellipse.
    Smooth(f64),
    Spline(Curve, Box<Pieces>),
}

impl Arc {
    fn of(c: &Curve) -> Option<Arc> {
        Some(match c {
            Curve::Line(_) => Arc::Smooth(0.0),
            Curve::Circle(c) => Arc::Smooth(c.radius),
            Curve::Ellipse(e) => Arc::Smooth(e.major.max(e.minor)),
            // Its points are refined onto two surfaces, and no control points hold it.
            Curve::Intersection(_) => return None,
            Curve::BSpline(b) => {
                let net = b.control_points().iter().map(|p| [p.x, p.y, p.z, 1.0]);
                let along = Axis::of(b.degree(), b.knots(), b.period().is_some());
                Arc::Spline(
                    c.clone(),
                    Box::new(Pieces::of(along, Axis::point(), net.collect())?),
                )
            }
            Curve::Nurbs(n) => {
                let along = Axis::of(n.degree(), n.knots(), n.period().is_some());
                Arc::Spline(
                    c.clone(),
                    Box::new(Pieces::of(along, Axis::point(), n.homogeneous())?),
                )
            }
        })
    }

    /// The most the curve leaves its second-order Taylor polynomial about `t` within `r` of it.
    fn remainder(&self, t: f64, r: f64) -> f64 {
        match self {
            Arc::Smooth(third) => third * r * r * r / 6.0,
            Arc::Spline(c, pieces) => {
                let (p, d, dd) = c.d2(t);
                let jet = Jet {
                    p,
                    d: [d, Vec3::ZERO],
                    dd: [dd, Vec3::ZERO, Vec3::ZERO],
                };
                pieces.remainder(Vec2::new(t, 0.0), Vec2::new(r, 0.0), &jet)
            }
        }
    }

    fn clamped(&self, t: f64) -> f64 {
        match self {
            Arc::Smooth(_) => t,
            Arc::Spline(_, pieces) => pieces.u.clamped(t),
        }
    }
}

impl Form {
    fn of(s: &Surface) -> Option<Form> {
        Some(match s {
            Surface::Plane(_) => Form::Plane,
            Surface::Cylinder(s) => Form::Turned {
                arc: Arc::Smooth(0.0),
                origin: s.frame.origin,
                axis: s.frame.z,
            },
            Surface::Cone(s) => Form::Turned {
                arc: Arc::Smooth(0.0),
                origin: s.frame.origin,
                axis: s.frame.z,
            },
            Surface::Sphere(s) => Form::Turned {
                arc: Arc::Smooth(s.radius),
                origin: s.frame.origin,
                axis: s.frame.z,
            },
            Surface::Torus(s) => Form::Turned {
                arc: Arc::Smooth(s.minor),
                origin: s.frame.origin,
                axis: s.frame.z,
            },
            Surface::Extrusion(s) => Form::Moved(Arc::of(&s.curve)?),
            Surface::Revolution(s) => Form::Turned {
                arc: Arc::of(&s.curve)?,
                origin: s.origin,
                axis: s.axis,
            },
            Surface::Ruled(s) => Form::Ruled(Box::new([
                (Arc::of(&s.a)?, s.a_range.0, s.a_range.1 - s.a_range.0),
                (Arc::of(&s.b)?, s.b_range.0, s.b_range.1 - s.b_range.0),
            ])),
            Surface::Nurbs(s) => Form::Net(Pieces::of_surface(s)?),
        })
    }

    /// Where both surfaces are turned about one line, the distance from a point of either to the
    /// other is the same all round it: how far, at most, turning a point within `reach` of this
    /// one's origin about the one axis or the other takes it apart. `None` where the axes differ.
    fn round_one_axis(&self, o: &Form, reach: f64) -> Option<f64> {
        let (
            Form::Turned { origin, axis, .. },
            Form::Turned {
                origin: other,
                axis: along,
                ..
            },
        ) = (self, o)
        else {
            return None;
        };
        let apart =
            2.0 * (along.cross(*origin - *other).norm() + axis.cross(*along).norm() * reach);
        (apart <= 1e-2 * tol::LINEAR).then_some(apart)
    }

    /// `q` brought into the domain of a spline that ends.
    fn clamped(&self, q: Vec2) -> Vec2 {
        match self {
            Form::Plane | Form::Ruled(_) => q,
            Form::Moved(arc) => Vec2::new(arc.clamped(q.x), q.y),
            Form::Turned { arc, .. } => Vec2::new(q.x, arc.clamped(q.y)),
            Form::Net(pieces) => Vec2::new(pieces.u.clamped(q.x), pieces.v.clamped(q.y)),
        }
    }

    /// The most the surface leaves its second-order Taylor polynomial about `c`, where its point
    /// and derivatives are `at`, within `r` of it along each parameter.
    fn remainder(&self, c: Vec2, r: Vec2, at: &Jet) -> f64 {
        match self {
            Form::Plane => 0.0,
            Form::Moved(arc) => arc.remainder(c.x, r.x),
            // The turn by an angle `x` leaves its own Taylor polynomials by at most `x`, `x²/2` and
            // `x³/6` of the part of a vector square to the axis.
            Form::Turned { arc, axis, .. } => {
                arc.remainder(c.y, r.y)
                    + at.d[0].norm() * r.x * r.x * r.x / 6.0
                    + at.dd[1].norm() * r.x * r.x * r.y / 2.0
                    + axis.cross(at.dd[2]).norm() * r.x * r.y * r.y / 2.0
            }
            // The curves' own remainders, by the most each weighs, and how the bend across the
            // lines changes along them.
            Form::Ruled(sides) => {
                let weights = [
                    (1.0 - c.y).abs() + r.y, //
                    c.y.abs() + r.y,
                ];
                let mut sum = 0.0;
                for ((arc, from, rate), weight) in sides.iter().zip(weights) {
                    let (t, x) = (from + rate * c.x, rate.abs() * r.x);
                    sum += weight * arc.remainder(t, x) + 0.5 * arc.bend(t) * x * x * r.y;
                }
                sum
            }
            Form::Net(pieces) => pieces.remainder(c, r, at),
        }
    }
}

impl Arc {
    /// The size of the second derivative at `t`, or more.
    fn bend(&self, t: f64) -> f64 {
        match self {
            // A circle's and an ellipse's derivatives of every order are at most as large.
            Arc::Smooth(third) => *third,
            Arc::Spline(c, _) => c.d2(t).2.norm(),
        }
    }
}

/// One parameter of a spline: its degree, its knots, and the distinct ones over its domain.
struct Axis {
    degree: usize,
    knots: Vec<f64>,
    stops: Vec<f64>,
    periodic: bool,
}

impl Axis {
    fn of(degree: usize, knots: &[f64], periodic: bool) -> Axis {
        let mut stops = knots[degree..knots.len() - degree].to_vec();
        stops.dedup();
        Axis {
            degree,
            knots: knots.to_vec(),
            stops,
            periodic,
        }
    }

    /// The second parameter of a curve, which has none.
    fn point() -> Axis {
        Axis {
            degree: 0,
            knots: Vec::new(),
            stops: vec![0.0, 0.0],
            periodic: false,
        }
    }

    fn ends(&self) -> (f64, f64) {
        (self.stops[0], self.stops[self.stops.len() - 1])
    }

    fn clamped(&self, t: f64) -> f64 {
        let (a, b) = self.ends();
        if self.periodic { t } else { t.clamp(a, b) }
    }

    /// The pieces that `c ± r` meets.
    fn met(&self, c: f64, r: f64) -> Vec<Stretch> {
        if self.degree == 0 {
            return vec![Stretch {
                piece: 0,
                cut: (0.0, 0.0),
                length: 1.0,
                near: 0.0,
                offset: 0.0,
                reach: 0.0,
            }];
        }
        let (a, b) = self.ends();
        // Never a window of no width, which would meet no piece.
        let r = r.max(1e-12 * c.abs().max(b - a));
        let (lo, hi) = (c - r, c + r);
        let (turns, period) = if self.periodic {
            let p = b - a;
            (
                ((lo - a) / p).floor() as i64..=((hi - a) / p).floor() as i64,
                p,
            )
        } else {
            (0..=0, 0.0)
        };
        let last = self.stops.len() - 2;
        let mut out = Vec::new();
        for turn in turns {
            let shift = turn as f64 * period;
            let first = self.stops.partition_point(|&k| k + shift <= lo);
            for piece in first.saturating_sub(1).min(last)..=last {
                let (k0, k1) = (self.stops[piece] + shift, self.stops[piece + 1] + shift);
                if k0 >= hi && !(piece == 0 && !self.periodic) {
                    break;
                }
                // The end pieces of a spline that ends stand for what lies past them.
                let ends = !self.periodic;
                let from = if ends && piece == 0 { lo } else { lo.max(k0) };
                let to = if ends && piece == last {
                    hi
                } else {
                    hi.min(k1)
                };
                if to <= from {
                    continue;
                }
                let near = c.clamp(from.clamp(k0, k1), to.clamp(k0, k1));
                let length = k1 - k0;
                out.push(Stretch {
                    piece,
                    cut: (
                        ((from.clamp(k0, k1) - k0) / length).clamp(0.0, 1.0),
                        ((to.clamp(k0, k1) - k0) / length).clamp(0.0, 1.0),
                    ),
                    length,
                    near: ((near - k0) / length).clamp(0.0, 1.0),
                    offset: near - c,
                    reach: (to - near).max(near - from),
                });
            }
        }
        out
    }
}

/// Part of one piece of a spline's parameter, met by a window about a middle.
struct Stretch {
    piece: usize,
    /// The part, as fractions of the piece.
    cut: (f64, f64),
    /// The whole piece's length.
    length: f64,
    /// The point of the part nearest the middle, as a fraction of the piece, and its offset from
    /// the middle.
    near: f64,
    offset: f64,
    /// The farthest the window's part in this piece runs from that point.
    reach: f64,
}

/// The polynomial pieces of a spline curve, or surface, in homogeneous coordinates: each a Bézier
/// net, row by row along u.
struct Pieces {
    u: Axis,
    v: Axis,
    nets: Vec<Vec<[f64; 4]>>,
}

impl Pieces {
    fn of_surface(s: &NurbsSurface) -> Option<Pieces> {
        let ((pu, pv), (ku, kv)) = (s.degrees(), s.knots());
        let net = s
            .control_points()
            .iter()
            .enumerate()
            .map(|(k, p)| {
                let w = s.weights().map_or(1.0, |w| w[k]);
                [p.x * w, p.y * w, p.z * w, w]
            })
            .collect();
        Pieces::of(
            Axis::of(pu, ku, s.u_period().is_some()),
            Axis::of(pv, kv, s.v_period().is_some()),
            net,
        )
    }

    /// The pieces of the spline with control points `net`, row by row along u.
    fn of(u: Axis, v: Axis, net: Vec<[f64; 4]>) -> Option<Pieces> {
        let split = |axis: &Axis, line: &[[f64; 4]]| -> Option<Vec<Vec<[f64; 4]>>> {
            if axis.degree == 0 {
                return Some(vec![line.to_vec()]);
            }
            Some(bezier_runs(axis.degree, &axis.knots, line, &axis.stops)?.0)
        };
        let across = if v.degree == 0 {
            1
        } else {
            v.knots.len() - v.degree - 1
        };
        // Each row cut along v, then each column of those cut along u.
        let rows: Vec<Vec<Vec<[f64; 4]>>> = net
            .chunks(across)
            .map(|row| split(&v, row))
            .collect::<Option<_>>()?;
        let (nu, nv) = (u.stops.len() - 1, v.stops.len() - 1);
        let (pu, pv) = (u.degree + 1, v.degree + 1);
        let mut nets = vec![vec![[0.0; 4]; pu * pv]; nu * nv];
        for j in 0..nv {
            for col in 0..pv {
                let column: Vec<[f64; 4]> = rows.iter().map(|row| row[j][col]).collect();
                for (i, run) in split(&u, &column)?.into_iter().enumerate() {
                    for (row, q) in run.into_iter().enumerate() {
                        nets[i * nv + j][row * pv + col] = q;
                    }
                }
            }
        }
        Some(Pieces { u, v, nets })
    }

    /// The most the spline leaves its second-order Taylor polynomial `at` about `c` within `r` of
    /// it. On each piece the difference of the two is bounded from its value and slope at the
    /// piece's point nearest `c`, and the most its second derivative is over the piece, so that a
    /// corner or a jump of curvature where two pieces meet is counted as far as the window runs
    /// past it.
    fn remainder(&self, c: Vec2, r: Vec2, at: &Jet) -> f64 {
        let across = self.v.met(c.y, r.y);
        let mut most: f64 = 0.0;
        for u in self.u.met(c.x, r.x) {
            for v in &across {
                let net = &self.nets[u.piece * (self.v.stops.len() - 1) + v.piece];
                let held = Held::of(net, (self.u.degree + 1, self.v.degree + 1), &u, v);
                let (x, y) = (u.offset, v.offset);
                let [uu, uv, vv] = at.dd;
                let value = held.at.p
                    - (at.p
                        + at.d[0] * x
                        + at.d[1] * y
                        + uu * (0.5 * x * x)
                        + uv * (x * y)
                        + vv * (0.5 * y * y));
                let slope = [
                    held.at.d[0] - (at.d[0] + uu * x + uv * y),
                    held.at.d[1] - (at.d[1] + uv * x + vv * y),
                ];
                let bend: [f64; 3] =
                    std::array::from_fn(|k| (held.at.dd[k] - at.dd[k]).norm() + held.stray[k]);
                most = most.max(
                    value.norm()
                        + slope[0].norm() * u.reach
                        + slope[1].norm() * v.reach
                        + 0.5 * bend[0] * u.reach * u.reach
                        + bend[1] * u.reach * v.reach
                        + 0.5 * bend[2] * v.reach * v.reach,
                );
            }
        }
        most
    }
}

/// A piece of a spline over part of it: its point and derivatives at one point of the part, and
/// the most each second derivative differs from its value there over the part.
struct Held {
    at: Jet,
    stray: [f64; 3],
}

/// A derivative of a homogeneous piece over part of it: its value at a point, the most its first
/// three coordinates and its weight differ from that over the part, and the most its weight is.
#[derive(Clone, Copy, Default)]
struct Spread {
    value: Vec3,
    weight: f64,
    stray: f64,
    weight_stray: f64,
    weight_most: f64,
}

impl Held {
    fn of(net: &[[f64; 4]], (rows, cols): (usize, usize), u: &Stretch, v: &Stretch) -> Held {
        let mut net = net.to_vec();
        for col in 0..cols {
            trim(&mut net, col, cols, rows, u.cut);
        }
        for row in 0..rows {
            trim(&mut net, row * cols, 1, cols, v.cut);
        }
        // The point's place in the part, and the part's sides in the parameters.
        let place = |s: &Stretch| {
            let width = s.cut.1 - s.cut.0;
            if width > 0.0 {
                ((s.near - s.cut.0) / width).clamp(0.0, 1.0)
            } else {
                0.0
            }
        };
        let (x, y) = (place(u), place(v));
        let side = |s: &Stretch| (s.cut.1 - s.cut.0) * s.length;
        let (lu, lv) = (side(u), side(v));
        // About the point itself, whose homogeneous coordinates then vanish there.
        let [px, py, pz, w] = value(&net, rows, cols, x, y);
        let p = Vec3::new(px, py, pz) / w;
        for q in &mut net {
            *q = [
                q[0] - p.x * q[3],
                q[1] - p.y * q[3],
                q[2] - p.z * q[3],
                q[3],
            ];
        }
        let spread = |net: &[[f64; 4]], rows: usize, cols: usize| {
            if net.is_empty() {
                return Spread::default();
            }
            let [a, b, c, weight] = value(net, rows, cols, x, y);
            let value = Vec3::new(a, b, c);
            let mut out = Spread {
                value,
                weight,
                ..Spread::default()
            };
            for q in net {
                out.stray = out.stray.max(Vec3::new(q[0], q[1], q[2]).dist(value));
                out.weight_stray = out.weight_stray.max((q[3] - weight).abs());
                out.weight_most = out.weight_most.max(q[3].abs());
            }
            out
        };
        let least = net.iter().map(|q| q[3]).fold(f64::INFINITY, f64::min);
        let along_u = |net: &[[f64; 4]], rows: usize, cols: usize| -> Vec<[f64; 4]> {
            if rows < 2 || lu <= 0.0 {
                return Vec::new();
            }
            let f = (rows - 1) as f64 / lu;
            (0..(rows - 1) * cols)
                .map(|k| std::array::from_fn(|c| f * (net[k + cols][c] - net[k][c])))
                .collect()
        };
        let along_v = |net: &[[f64; 4]], cols: usize| -> Vec<[f64; 4]> {
            if cols < 2 || lv <= 0.0 {
                return Vec::new();
            }
            let f = (cols - 1) as f64 / lv;
            net.chunks(cols)
                .flat_map(|row| row.windows(2))
                .map(|q| std::array::from_fn(|c| f * (q[1][c] - q[0][c])))
                .collect()
        };
        let (nu, nv) = (along_u(&net, rows, cols), along_v(&net, cols));
        let (nuu, nuv, nvv) = (
            along_u(&nu, rows.saturating_sub(1), cols),
            along_v(&nu, cols),
            along_v(&nv, cols.saturating_sub(1)),
        );
        let whole = spread(&net, rows, cols);
        let first = [
            spread(&nu, rows.saturating_sub(1), cols),
            spread(&nv, rows, cols.saturating_sub(1)),
        ];
        let second = [
            spread(&nuu, rows.saturating_sub(2), cols),
            spread(&nuv, rows.saturating_sub(1), cols.saturating_sub(1)),
            spread(&nvv, rows, cols.saturating_sub(2)),
        ];
        // The quotient rule about the point: with `N = w·S`, `w·S' = N' − w'·S`, and
        // `w·S'' = N'' − w''·S − 2w'·S'`, `S` vanishing at the point.
        let d = first.map(|f| f.value / w);
        let twice = [(0, 0), (0, 1), (1, 1)];
        let dd: [Vec3; 3] = std::array::from_fn(|k| {
            let (i, j) = twice[k];
            (second[k].value - d[j] * first[i].weight - d[i] * first[j].weight) / w
        });
        let far = whole.stray / least;
        let turn: [f64; 2] = std::array::from_fn(|i| {
            let f = &first[i];
            (f.stray + d[i].norm() * whole.weight_stray + f.weight_most * far) / least
        });
        let stray = std::array::from_fn(|k| {
            let ((i, j), s) = (twice[k], &second[k]);
            (s.stray
                + dd[k].norm() * whole.weight_stray
                + d[j].norm() * first[i].weight_stray
                + d[i].norm() * first[j].weight_stray
                + s.weight_most * far
                + first[i].weight_most * turn[j]
                + first[j].weight_most * turn[i])
                / least
        });
        Held {
            at: Jet { p, d, dd },
            stray,
        }
    }
}

/// Cuts the line of `count` control points from `start`, each `step` on from the last, to the part
/// `from..to` of its unit interval (de Casteljau).
fn trim(net: &mut [[f64; 4]], start: usize, step: usize, count: usize, (from, to): (f64, f64)) {
    let mix = |a: [f64; 4], b: [f64; 4], x: f64| -> [f64; 4] {
        std::array::from_fn(|c| (1.0 - x) * a[c] + x * b[c])
    };
    let at = |k: usize| start + k * step;
    if to < 1.0 {
        for level in 1..count {
            for k in (level..count).rev() {
                net[at(k)] = mix(net[at(k - 1)], net[at(k)], to);
            }
        }
    }
    if from > 0.0 && to > 0.0 {
        for level in 1..count {
            for k in 0..count - level {
                net[at(k)] = mix(net[at(k)], net[at(k + 1)], from / to);
            }
        }
    }
}

/// A Bézier net at `(x, y)` of its unit square (de Casteljau).
fn value(net: &[[f64; 4]], rows: usize, cols: usize, x: f64, y: f64) -> [f64; 4] {
    let mut net = net.to_vec();
    for row in 0..rows {
        trim(&mut net, row * cols, 1, cols, (0.0, y));
    }
    trim(&mut net, cols - 1, cols, rows, (0.0, x));
    net[rows * cols - 1]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{BSpline, Circle, Extrusion, NurbsCurve, Revolution, Ruled, Torus},
        math::Frame,
    };

    /// A small generator of the fractions the tests place their windows by.
    struct Dice(u64);

    impl Dice {
        fn next(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn within(&mut self, a: f64, b: f64) -> f64 {
            a + (b - a) * self.next()
        }
    }

    /// Splines with knots of every multiplicity up to their degree, so with corners and jumps of
    /// curvature, polynomial and rational, and surfaces of each kind made from them.
    fn surfaces(dice: &mut Dice) -> Vec<(Surface, Vec2, Vec2)> {
        let knots = vec![
            0.0, 0.0, 0.0, 0.0, 0.2, 0.5, 0.5, 0.7, 0.7, 0.7, 1.0, 1.0, 1.0, 1.0,
        ];
        let n = knots.len() - 4;
        let points: Vec<Vec3> = (0..n)
            .map(|k| Vec3::new(20.0 + dice.next(), k as f64 + dice.next(), dice.next()))
            .collect();
        let weights: Vec<f64> = (0..n).map(|_| dice.within(0.5, 2.0)).collect();
        let plain = Curve::BSpline(BSpline::new(3, knots.clone(), points.clone()).unwrap());
        let rational = Curve::Nurbs(Box::new(
            NurbsCurve::new(3, knots.clone(), points, Some(weights)).unwrap(),
        ));
        let circle = Curve::Circle(Circle {
            frame: Frame::new(Vec3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
            radius: 3.0,
        });
        let other = vec![0.0, 0.0, 0.0, 0.3, 0.3, 0.6, 1.0, 1.0, 1.0];
        let m = other.len() - 3;
        let mut net = |bent: bool| {
            let ctrl = (0..n * m)
                .map(|k| {
                    let (i, j) = ((k / m) as f64, (k % m) as f64);
                    Vec3::new(i + dice.next(), j + dice.next(), 2.0 * dice.next())
                })
                .collect();
            let weights = bent.then(|| (0..n * m).map(|_| dice.within(0.5, 2.0)).collect());
            let s = NurbsSurface::new(
                (3, 2),
                (knots.clone(), other.clone()),
                (n, m),
                ctrl,
                weights,
            );
            Surface::Nurbs(Box::new(s.unwrap()))
        };
        let nets = [net(false), net(true)];
        let unit = (Vec2::ZERO, Vec2::new(1.0, 1.0));
        let mut out: Vec<(Surface, Vec2, Vec2)> =
            nets.into_iter().map(|s| (s, unit.0, unit.1)).collect();
        for curve in [plain.clone(), rational.clone(), circle] {
            out.push((
                Surface::Revolution(Box::new(Revolution {
                    curve: curve.clone(),
                    origin: Vec3::ZERO,
                    axis: Vec3::Y,
                })),
                unit.0,
                unit.1,
            ));
            out.push((
                Surface::Extrusion(Box::new(Extrusion {
                    curve,
                    dir: Vec3::Z,
                })),
                unit.0,
                unit.1,
            ));
        }
        out.push((
            Surface::Ruled(Box::new(Ruled {
                a: plain,
                a_range: (0.1, 0.9),
                b: rational,
                b_range: (1.0, 0.0),
            })),
            unit.0,
            unit.1,
        ));
        out.push((
            Surface::Torus(Torus {
                frame: Frame::WORLD,
                major: 20.0,
                minor: 5.0,
            }),
            Vec2::ZERO,
            Vec2::new(6.0, 6.0),
        ));
        out
    }

    /// No sample of a window leaves the Taylor polynomial about its middle by more than the bound,
    /// whatever corners and jumps the window runs over; and where it runs over none, the bound
    /// falls with the cube of its size.
    #[test]
    fn a_surface_leaves_its_taylor_polynomial_by_no_more_than_the_bound() {
        let mut dice = Dice(0x9e37_79b9_7f4a_7c15);
        for (s, lo, hi) in surfaces(&mut dice) {
            let form = Form::of(&s).unwrap();
            for _ in 0..400 {
                let c = Vec2::new(dice.within(lo.x, hi.x), dice.within(lo.y, hi.y));
                let size = 10f64.powf(dice.within(-4.0, -0.5));
                let room = |c: f64, lo: f64, hi: f64| (c - lo).min(hi - c);
                let r = Vec2::new(
                    (size * dice.next()).min(room(c.x, lo.x, hi.x)),
                    (size * dice.next()).min(room(c.y, lo.y, hi.y)),
                );
                let at = Jet::of(&s, c);
                let most = form.remainder(c, r, &at);
                for i in 0..=8 {
                    for j in 0..=8 {
                        let x = r.x * (i as f64 / 4.0 - 1.0);
                        let y = r.y * (j as f64 / 4.0 - 1.0);
                        let taylor = at.p
                            + at.d[0] * x
                            + at.d[1] * y
                            + at.dd[0] * (0.5 * x * x)
                            + at.dd[1] * (x * y)
                            + at.dd[2] * (0.5 * y * y);
                        let left = s.eval(c.x + x, c.y + y).dist(taylor);
                        assert!(
                            left <= most * (1.0 + 1e-9) + 1e-11,
                            "{} at {c:?} within {r:?}: {left} over {most}",
                            s.kind()
                        );
                    }
                }
            }
            // Inside one piece of each parameter.
            let c = Vec2::new(0.35, 0.45);
            let at = Jet::of(&s, c);
            let of = |r: f64| form.remainder(c, Vec2::new(r, r), &at);
            let (wide, narrow) = (of(0.02), of(0.002));
            assert!(
                narrow <= 2e-3 * wide + 1e-11,
                "{}: {narrow} of {wide}",
                s.kind()
            );
        }
    }
}
