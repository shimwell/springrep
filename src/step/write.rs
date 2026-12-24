//! Writing solids as a STEP AP214 file: one part whose advanced B-rep holds every solid of the
//! arena, or whose surface model holds every sheet of an arena of sheets, each face named by the
//! names it carries.

use crate::hash::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt::Write as _;

use super::{WRITER, part21::encode_string};
use crate::{
    Error, Result,
    ctx::{Ctx, Stage},
    geom::{BSpline, Cone, Curve, Plane, Ruled, Surface},
    math::{Frame, Point3, Transform, Vec2, Vec3},
    numeric::solve_dense,
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId, PCurve, ShellId, SolidId, VertexId, pcurve::UvAt},
};

/// Appends `x` to `out` as a STEP real: always with a decimal point, exponent in upper case.
fn write_real(out: &mut String, x: f64) {
    let start = out.len();
    let _ = write!(out, "{x:?}");
    let pointed = out[start..].contains('.');
    match out[start..].find('e') {
        Some(e) => out.replace_range(start + e..=start + e, if pointed { "E" } else { ".E" }),
        None if pointed => {}
        None => out.push('.'),
    }
}

fn real(x: f64) -> String {
    let mut out = String::new();
    write_real(&mut out, x);
    out
}

/// `items` in brackets with commas between, each appended by `write` and mostly under `width` long.
fn list<T>(
    items: impl IntoIterator<Item = T>,
    width: usize,
    write: impl Fn(&mut String, T),
) -> String {
    let items = items.into_iter();
    let mut out = String::with_capacity(2 + width * items.size_hint().0);
    out.push('(');
    for (i, x) in items.enumerate() {
        if i > 0 {
            out.push(',');
        }
        write(&mut out, x);
    }
    out.push(')');
    out
}

fn reals(xs: impl IntoIterator<Item = f64>) -> String {
    // Room for every digit a double has.
    list(xs, 24, write_real)
}

fn refs(ids: &[usize]) -> String {
    list(ids, 8, |out, i| {
        let _ = write!(out, "#{i}");
    })
}

/// Distinct knots and their multiplicities.
fn knot_mults(knots: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let (mut k, mut m): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    for &x in knots {
        if k.last() == Some(&x) {
            *m.last_mut().unwrap_or(&mut 0.0) += 1.0;
        } else {
            k.push(x);
            m.push(1.0);
        }
    }
    (k, m)
}

fn ints(xs: &[f64]) -> String {
    list(xs, 4, |out, x| {
        let _ = write!(out, "{}", *x as i64);
    })
}

/// A curve as a B-spline: degree, knots, control points and weights (`None` when polynomial).
pub(super) struct Spline {
    pub(super) degree: usize,
    pub(super) knots: Vec<f64>,
    pub(super) ctrl: Vec<Point3>,
    pub(super) weights: Option<Vec<f64>>,
}

/// Control points as homogeneous coordinates, `(w·x, w·y, w·z, w)`: a row along one parameter.
type Row = Vec<[f64; 4]>;

/// The domain of a surface's STEP form along `u` and along `v`, in each direction where it has ends
/// the kernel's does not.
pub(super) type Ends = (Option<(f64, f64)>, Option<(f64, f64)>);

/// A closed spline as its degree, knots, homogeneous control points and domain.
struct Closed<'a> {
    degree: usize,
    knots: &'a [f64],
    pts: Row,
    domain: (f64, f64),
    rational: bool,
}

/// A closed spline's parts. `None` for a curve that is not a closed spline.
fn closed_spline(curve: &Curve) -> Option<Closed<'_>> {
    curve.period()?;
    let (p, knots, ctrl, weights) = match curve {
        Curve::BSpline(s) => (s.degree(), s.knots(), s.control_points(), None),
        Curve::Intersection(ic) => {
            let s = &ic.approx;
            (s.degree(), s.knots(), s.control_points(), None)
        }
        Curve::Nurbs(n) => (n.degree(), n.knots(), n.control_points(), n.weights()),
        _ => return None,
    };
    Some(Closed {
        degree: p,
        knots,
        pts: homogeneous(ctrl, weights),
        domain: curve.domain(),
        rational: weights.is_some(),
    })
}

fn homogeneous(ctrl: &[Point3], weights: Option<&[f64]>) -> Row {
    (0..ctrl.len())
        .map(|i| {
            let w = weights.map_or(1.0, |w| w[i]);
            [ctrl[i].x * w, ctrl[i].y * w, ctrl[i].z * w, w]
        })
        .collect()
}

fn cartesian(pts: &[[f64; 4]]) -> Vec<Point3> {
    pts.iter()
        .map(|q| Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
        .collect()
}

/// Rows of homogeneous control points, each a curve on `knots` closed over `(a, b)`, over one turn
/// from `start` as splines of their own that start and end on their first and last control points,
/// with the knots they share. Each row is clamped at the ends of its own turn and run on for a
/// second, the second turn's points scaled so the two meet in one point: a scale of a whole turn's
/// homogeneous points leaves that turn as it was. The turn from `start` is cut out of the two.
/// Returns the knots, the rows, and each row's scale: a surface's rows each take their own, which
/// moves its second turn unless they agree ([`scaled_rows_move`]).
fn one_turn(
    p: usize,
    knots: &[f64],
    rows: &[Row],
    (a, b): (f64, f64),
    start: f64,
) -> (Vec<f64>, Vec<Row>, Vec<f64>) {
    let period = b - a;
    let slack = 1e-12 * period;
    let clamped: Vec<(Vec<f64>, Row)> = rows
        .iter()
        .map(|r| crate::geom::spline_piece(p, knots, r, (a, b)))
        .collect();
    let k = &clamped[0].0;
    let m = clamped[0].1.len();
    let scale = |r: &[[f64; 4]]| r[m - 1][3] / r[0][3];
    let mut two = k[..m + p].to_vec();
    two.extend(k[p + 1..].iter().map(|x| x + period));
    let near = |t: f64| {
        let k = two.iter().find(|&&k| (k - t).abs() <= slack);
        k.copied().unwrap_or(t)
    };
    let start = near(start);
    let end = near(start + period);
    let mut out = (Vec::new(), Vec::with_capacity(rows.len()), Vec::new());
    for (_, r) in &clamped {
        let s = scale(r);
        let row: Row = r
            .iter()
            .copied()
            .chain(r[1..].iter().map(|q| q.map(|x| x * s)))
            .collect();
        let (knots, row) = crate::geom::spline_piece(p, &two, &row, (start, end));
        out.0 = knots;
        out.1.push(row);
        out.2.push(s);
    }
    out
}

/// How far a surface can move where each of its rows' homogeneous points over a stretch is scaled
/// by its own `scales[j]`: at most the ratio of the largest scale to the smallest, less one, times
/// half the widest box of the control points that shape any one patch. A point of the surface is a
/// weighted average of its patch's control points; scaling the weights by factors within that ratio
/// moves each weight's share by at most that ratio less one of it, and the average by at most that
/// much of the patch's half-width about its middle.
fn scaled_rows_move(
    net: &[Point3],
    counts: (usize, usize),
    degrees: (usize, usize),
    scales: &[f64],
) -> f64 {
    let (lo, hi) = scales.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &s| {
        (lo.min(s), hi.max(s))
    });
    let ratio = hi / lo;
    if !ratio.is_finite() {
        return f64::INFINITY;
    }
    if ratio == 1.0 {
        return 0.0;
    }
    let (nu, nv) = counts;
    let (pu, pv) = degrees;
    let mut widest = 0.0f64;
    for i in 0..nu.saturating_sub(pu) {
        for j in 0..nv.saturating_sub(pv) {
            let mut bb = crate::math::Aabb::EMPTY;
            for di in 0..=pu {
                for dj in 0..=pv {
                    bb.add(net[(i + di) * nv + j + dj]);
                }
            }
            widest = widest.max(bb.diagonal());
        }
    }
    (ratio - 1.0) * 0.5 * widest
}

/// A closed spline over one turn from `start`, in the curve's own parameter there: the same curve,
/// with ends where the turn from `start` has them. `None` for a curve that is not a closed spline.
fn turned(curve: &Curve, start: f64) -> Option<Spline> {
    let c = closed_spline(curve)?;
    let (p, (a, b), rational) = (c.degree, c.domain, c.rational);
    let period = b - a;
    let at = start - period * ((start - a) / period).floor();
    // One row, scaled by one factor: the curve is exactly as it was.
    let (knots, rows, _) = one_turn(p, c.knots, &[c.pts], (a, b), at);
    let (first, last) = (knots[0], knots[knots.len() - 1]);
    let row = &rows[0];
    Some(Spline {
        degree: p,
        knots: knots
            .iter()
            .map(|&k| match k {
                k if k == first => start,
                k if k == last => start + (last - first),
                k => k + (start - first),
            })
            .collect(),
        ctrl: cartesian(row),
        weights: rational.then(|| row.iter().map(|q| q[3]).collect()),
    })
}

/// A closed spline as the spline of one turn from `range.0`, for an edge whose `range` runs past
/// where the curve's own turn ends. A STEP spline has two ends, and a reader takes an edge from its
/// first vertex along the curve to its second, which it cannot do across them. `None` for an edge
/// that lies within the curve's turn, and for a curve that is not a closed spline.
pub(super) fn turn_from(curve: &Curve, range: (f64, f64)) -> Option<Spline> {
    let period = curve.period()?;
    let (a, b) = curve.domain();
    let slack = 1e-12 * period;
    if range.0 >= a - slack && range.1 <= b + slack {
        return None;
    }
    let mut s = turned(curve, range.0)?;
    // No shorter than the edge, where it rounds to a little more than a turn.
    let last = s.knots[s.knots.len() - 1];
    for k in s.knots.iter_mut().filter(|k| **k == last) {
        *k = range.1.max(last);
    }
    Some(s)
}

/// A spline edge's curve as the edge is written: over the edge's own range, so that its ends are
/// the edge's. A reader takes an edge from where its first vertex lies on its curve to where its
/// second does, and a curve that passes through a vertex again beyond the edge, as the outline of
/// a ring seen at a steep lean crosses itself where it is cut, gives it a choice the curve over
/// the edge's range does not. The stretch keeps the curve's own parameter, so pcurves are as they
/// were; it is cut out by knot insertion, an end within rounding of a knot taken at the knot. An
/// edge past where a closed spline's turn ends is cut from the turn from its start ([`turn_from`]).
/// `None` for an edge on a line or a conic, and for one that spans its curve.
pub(super) fn edge_spline(curve: &Curve, range: (f64, f64)) -> Option<Spline> {
    let turned = turn_from(curve, range);
    let was_turned = turned.is_some();
    let whole = match (turned, curve) {
        (Some(turn), _) => turn,
        (None, Curve::BSpline(s)) => Spline {
            degree: s.degree(),
            knots: s.knots().to_vec(),
            ctrl: s.control_points().to_vec(),
            weights: None,
        },
        (None, Curve::Intersection(ic)) => Spline {
            degree: ic.approx.degree(),
            knots: ic.approx.knots().to_vec(),
            ctrl: ic.approx.control_points().to_vec(),
            weights: None,
        },
        (None, Curve::Nurbs(n)) => Spline {
            degree: n.degree(),
            knots: n.knots().to_vec(),
            ctrl: n.control_points().to_vec(),
            weights: n.weights().map(<[f64]>::to_vec),
        },
        (None, _) => return None,
    };
    let p = whole.degree;
    let (a, b) = (whole.knots[p], whole.knots[whole.knots.len() - 1 - p]);
    let slack = 1e-12 * (b - a).abs().max(1.0);
    let snap = |t: f64| {
        let t = t.clamp(a, b);
        (whole.knots.iter().copied())
            .find(|k| (k - t).abs() <= slack)
            .unwrap_or(t)
    };
    let (t0, t1) = (snap(range.0), snap(range.1));
    let spans = t0 <= a && t1 >= b;
    if spans || t0 >= t1 {
        return was_turned.then_some(whole);
    }
    let rational = whole.weights.is_some();
    let row = homogeneous(&whole.ctrl, whole.weights.as_deref());
    let (knots, pts) = crate::geom::spline_piece(p, &whole.knots, &row, (t0, t1));
    Some(Spline {
        degree: p,
        knots,
        ctrl: cartesian(&pts),
        weights: rational.then(|| pts.iter().map(|q| q[3]).collect()),
    })
}

/// Refuses an edge that goes round its closed curve more than once, which no spline of one turn
/// holds; the kernel's edges never do.
fn goes_round_once(curve: &Curve, range: (f64, f64)) -> Result<()> {
    match curve.period() {
        Some(p) if range.1 - range.0 > p * (1.0 + 1e-9) => Err(Error::InvalidInput(format!(
            "STEP: an edge goes round its closed {} more than once",
            curve.kind()
        ))),
        _ => Ok(()),
    }
}

/// A face's surface written from where the face starts, for a face that runs past the end of a
/// turn of its surface in a direction its STEP form has ends in.
pub(super) enum Rebased {
    Extrusion {
        curve: Spline,
        dir: Vec3,
    },
    Revolution {
        curve: Spline,
        origin: Point3,
        axis: Vec3,
    },
    Nurbs {
        degrees: (usize, usize),
        knots: (Vec<f64>, Vec<f64>),
        counts: (usize, usize),
        ctrl: Vec<Point3>,
        weights: Option<Vec<f64>>,
    },
}

/// How a face is written on its surface: the domain of the surface as written in each direction it
/// has ends in that the kernel's does not, the whole periods by which each coedge is moved so that
/// the face lies in that domain and each loop meets end to end, a pole's coedge among them, its
/// coedges' pcurves so moved, and the surface itself where it is written from the face's own
/// start. A face on any other surface keeps its pcurves as [`pcurve`] finds them. Those on an open
/// NURBS surface say where its net and its edges are cut as well, so they are found once, and kept
/// in `pcurves` with those not found.
///
/// A face that fits no one turn of its surface, as a loop that runs round a closed direction and
/// on across its own seam does, has no such form: it is `kept` on its surface as the kernel has
/// it, and written without pcurves, which leaves a reader to find its course on the surface.
///
/// A face on a surface of revolution whose conic meridian crosses its axis is written on the half
/// of the meridian it lies on ([`Half`]), and its pcurves are those of that surface, all of them
/// in `pcurves`.
pub(super) struct FaceForm {
    pub(super) ended: Ends,
    pub(super) shift: HashMap<CoedgeId, Vec2>,
    pcurves: HashMap<CoedgeId, Option<Curve2>>,
    pub(super) surface: Option<Rebased>,
    pub(super) kept: bool,
    pub(super) half: Option<Half>,
}

impl FaceForm {
    /// Coedge `c`'s pcurve as it is written on this face.
    pub(super) fn pcurve(&self, b: &Brep, c: CoedgeId) -> Option<Curve2> {
        match self.pcurves.get(&c) {
            Some(c2) => c2.clone(),
            None if self.ended == (None, None) && self.half.is_none() => pcurve(b, c),
            None => None,
        }
    }
}

/// The domain along `u` and along `v` of a surface's STEP form, in each direction where the kernel
/// wraps the surface's parameter but STEP gives it ends: a spline's, and the curve's of an
/// extrusion or a revolution of one. STEP wraps a conic's parameter and the angles of its
/// elementary surfaces and of a surface of revolution, as the kernel does.
pub(super) fn ended(s: &Surface) -> Ends {
    let spline = |c: &Curve| {
        c.period().is_some()
            && matches!(
                c,
                Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_)
            )
    };
    match s {
        Surface::Extrusion(e) if spline(&e.curve) => (Some(e.curve.domain()), None),
        Surface::Revolution(r) if spline(&r.curve) => (None, Some(r.curve.domain())),
        Surface::Nurbs(n) => {
            let (du, dv) = n.domain();
            (n.u_period().map(|_| du), n.v_period().map(|_| dv))
        }
        _ => (None, None),
    }
}

/// Coedge `c`'s parameter-plane ends in its own direction, and a box its course lies in, on its
/// pcurve `c2` where it has one. A line lies between its ends, and a spline in the box of its
/// control points: over the edge's range, cut into eight stretches by knot insertion, so the box
/// holds the curve and hugs it. Without a pcurve, or with a conic (on a plane, which has no ends),
/// the box is that of points along the coedge.
pub(super) fn course(b: &Brep, c: CoedgeId, c2: Option<&Curve2>) -> ([Vec2; 2], [Vec2; 2]) {
    let co = b.coedge(c);
    let (t0, t1) = b.edge(co.edge).range;
    let (from, to) = if co.reversed { (t1, t0) } else { (t0, t1) };
    let ends = c2
        .map(|c2| c2.track(&[from, to]))
        .filter(|e| e.len() == 2)
        .unwrap_or_else(|| b.coedge_uvs(c, &[from, to]));
    let mut pts: Vec<Vec2> = ends.clone();
    match c2 {
        Some(Curve2::Line { .. }) => {}
        Some(Curve2::Spline {
            degree,
            knots,
            ctrl,
            weights,
        }) => {
            let p = *degree;
            let (d0, d1) = (knots[p], knots[knots.len() - 1 - p]);
            let (s0, s1) = (t0.max(d0), t1.min(d1));
            let h: Row = (0..ctrl.len())
                .map(|i| {
                    let w = weights.as_ref().map_or(1.0, |w| w[i]);
                    [ctrl[i].x * w, ctrl[i].y * w, 0.0, w]
                })
                .collect();
            // Each cut once, the last on the end itself, so no stretch reaches past the domain.
            let cut = |k: usize| {
                if k == 8 {
                    s1
                } else {
                    s0 + (s1 - s0) * k as f64 / 8.0
                }
            };
            for k in 0..8 {
                let (a, z) = (cut(k), cut(k + 1));
                if a < z {
                    let (_, piece) = crate::geom::spline_piece(p, knots, &h, (a, z));
                    pts.extend(cartesian(&piece).iter().map(|q| Vec2::new(q.x, q.y)));
                }
            }
        }
        _ => {
            let ts: Vec<f64> = (0..=32)
                .map(|i| from + (to - from) * i as f64 / 32.0)
                .collect();
            pts.extend(b.coedge_uvs(c, &ts));
        }
    }
    let lo = pts
        .iter()
        .fold(Vec2::new(f64::INFINITY, f64::INFINITY), |m, q| {
            Vec2::new(m.x.min(q.x), m.y.min(q.y))
        });
    let hi = pts
        .iter()
        .fold(Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY), |m, q| {
            Vec2::new(m.x.max(q.x), m.y.max(q.y))
        });
    ([ends[0], ends[1]], [lo, hi])
}

/// How face `f` is written; see [`FaceForm`]. A face is `kept` where a loop does not close within
/// one turn, where the face spans more than one, and across the join of a NURBS surface whose rows
/// meet at weights so far from one scale that its turn from there would move by more than a tenth
/// of the tolerance ([`turned_net`]).
pub(super) fn face_form(b: &Brep, f: FaceId) -> FaceForm {
    let face = b.face(f);
    let s = &face.surface;
    let domains = ended(s);
    let mut form = FaceForm {
        ended: domains,
        shift: HashMap::default(),
        pcurves: HashMap::default(),
        surface: None,
        kept: false,
        half: None,
    };
    if let Surface::Revolution(r) = s
        && let Some(half) = Half::of(b, f, r)
    {
        let turned = Surface::Revolution(r.clone());
        for &lp in &face.loops {
            for &c in &b.lp(lp).coedges {
                if let Some(c2) = half.pcurve(b, c, &turned) {
                    form.pcurves.insert(c, Some(c2));
                }
            }
        }
        form.surface = Some(Rebased::Revolution {
            curve: conic_spline(&r.curve, (half.from, half.from + half.span)),
            origin: r.origin,
            axis: r.axis,
        });
        form.half = Some(half);
        return form;
    }
    let dom = [domains.0, domains.1];
    if dom == [None, None] {
        if let Surface::Nurbs(n) = s {
            for &c in face.loops.iter().flat_map(|&lp| &b.lp(lp).coedges) {
                if !b.edge(b.coedge(c).edge).is_degenerate() {
                    form.pcurves.insert(c, pcurve(b, c));
                }
            }
            form.surface = net_over_face(b, f, n, &form);
        }
        return form;
    }
    let kept = |mut form: FaceForm| {
        form.kept = true;
        form
    };
    let of = |v: Vec2| [v.x, v.y];
    let whole = |d: [f64; 2]| -> [f64; 2] {
        let mut out = [0.0; 2];
        for i in 0..2 {
            if let Some((a, b)) = dom[i] {
                out[i] = ((d[i] / (b - a)).round()) * (b - a);
            }
        }
        out
    };
    // Each loop's coedges, each moved to start where the one before it ends, and the span the
    // loop then covers.
    let mut loops: Vec<(Vec<CoedgeId>, [f64; 2], [f64; 2])> = Vec::new();
    let mut shift: HashMap<CoedgeId, [f64; 2]> = HashMap::default();
    let mut fitted: HashMap<CoedgeId, Curve2> = HashMap::default();
    for &lp in &face.loops {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let (mut first, mut prev): (Option<[f64; 2]>, Option<[f64; 2]>) = (None, None);
        let mut cs = Vec::new();
        for &c in &b.lp(lp).coedges {
            // A pole's coedge has no curve and no pcurve written, but the loop runs along its line
            // in the parameter plane, across the closed direction where the pole spans it.
            let (ends, bounds) = if b.edge(b.coedge(c).edge).is_degenerate() {
                let co = b.coedge(c);
                let (t0, t1) = b.edge(co.edge).range;
                let ts = if co.reversed { [t1, t0] } else { [t0, t1] };
                let e = b.coedge_uvs(c, &ts);
                let lo = Vec2::new(e[0].x.min(e[1].x), e[0].y.min(e[1].y));
                let hi = Vec2::new(e[0].x.max(e[1].x), e[0].y.max(e[1].y));
                ([e[0], e[1]], [lo, hi])
            } else {
                let c2 = pcurve(b, c);
                let course = course(b, c, c2.as_ref());
                if let Some(c2) = c2 {
                    fitted.insert(c, c2);
                }
                course
            };
            let (start, end) = (of(ends[0]), of(ends[1]));
            let by = prev.map_or([0.0; 2], |p| whole([p[0] - start[0], p[1] - start[1]]));
            for i in 0..2 {
                lo[i] = lo[i].min(of(bounds[0])[i] + by[i]);
                hi[i] = hi[i].max(of(bounds[1])[i] + by[i]);
            }
            first.get_or_insert([start[0] + by[0], start[1] + by[1]]);
            prev = Some([end[0] + by[0], end[1] + by[1]]);
            shift.insert(c, by);
            cs.push(c);
        }
        if let (Some(a), Some(z)) = (first, prev)
            && whole([z[0] - a[0], z[1] - a[1]]) != [0.0; 2]
        {
            return kept(form);
        }
        loops.push((cs, lo, hi));
    }
    let Some((_, lo0, hi0)) = loops.first().cloned() else {
        return form;
    };
    // The outer loop from where its low end falls in the surface's own turn. Where it then runs
    // past the turn's end, the surface is written over the turn with the face in its middle, clear
    // of both its ends; each inner loop goes in the turn the face is written in.
    let mut start = [None; 2];
    let mut written = dom;
    let mut place = vec![[0.0; 2]; loops.len()];
    for i in 0..2 {
        let Some((a, b)) = dom[i] else { continue };
        let period = b - a;
        let slack = 1e-9 * period;
        let span = hi0[i] - lo0[i];
        if span > period + slack {
            return kept(form);
        }
        let moved = -((lo0[i] - a) / period).floor() * period;
        place[0][i] = moved;
        let (mut from, low) = (a, lo0[i] + moved);
        if low + span > b + slack {
            from = low - 0.5 * (period - span).max(0.0);
            start[i] = Some(from);
            written[i] = Some((from, from + period));
        }
        for (k, (_, lo, hi)) in loops.iter().enumerate().skip(1) {
            let mid = 0.5 * (lo[i] + hi[i]);
            place[k][i] = -((mid - from) / period).floor() * period;
        }
    }
    let rebased = match (s, start) {
        (_, [None, None]) => None,
        (Surface::Extrusion(e), [Some(u), _]) => {
            turned(&e.curve, u).map(|curve| Rebased::Extrusion { curve, dir: e.dir })
        }
        (Surface::Revolution(r), [_, Some(v)]) => {
            turned(&r.curve, v).map(|curve| Rebased::Revolution {
                curve,
                origin: r.origin,
                axis: r.axis,
            })
        }
        (Surface::Nurbs(n), _) => turned_net(n, start),
        _ => None,
    };
    if start != [None, None] && rebased.is_none() {
        return kept(form);
    }
    form.surface = rebased;
    form.ended = (written[0], written[1]);
    for ((cs, _, _), by) in loops.iter().zip(&place) {
        for c in cs {
            let own = Vec2::new(shift[c][0] + by[0], shift[c][1] + by[1]);
            form.shift.insert(*c, own);
            if let Some(c2) = fitted.remove(c) {
                form.pcurves.insert(*c, Some(c2.shifted(own)));
            }
        }
    }
    form
}

/// The half of a conic meridian a face of a surface of revolution lies on, where the meridian
/// crosses the axis: from one of its two crossings to the other, `from` to `from + span` in the
/// conic's angle. Turned whole, such a meridian covers each point of the surface twice, from
/// either half half a turn apart, its natural normal opposite at the two; a reader that finds a
/// face's edges on the surface finds them on both halves, and the face's material on either side.
/// Written over its own half alone, as the rational quadratic arcs of [`conic_spline`], the face
/// has one. The arcs' parameter `s` on [0, 1] runs with the angle: each of `pieces` equal arcs of
/// angle `d`, over `s` from `k/n` to `(k + 1)/n`, has its point at angle `φ` from its start where
/// `tan((φ − d/2)/2) = tan(d/4)·(2σ − 1)`, `σ` the fraction of the arc's own stretch of `s` (Piegl
/// and Tiller, *The NURBS Book*, 2nd ed., §7.5: the circular arc of weights 1, cos(d/2), 1, and the
/// ellipse its affine image).
pub(super) struct Half {
    pub(super) from: f64,
    pub(super) span: f64,
    pieces: usize,
}

impl Half {
    /// The half face `f` on `r` lies on, where `r`'s meridian is a circle or an ellipse that
    /// crosses the axis twice and every point of the face's edges lies on that half.
    fn of(b: &Brep, f: FaceId, r: &crate::geom::Revolution) -> Option<Half> {
        if !matches!(r.curve, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let mut poles: Vec<f64> = crate::geom::revolution_poles(r)
            .into_iter()
            .map(|t| t.rem_euclid(TAU))
            .collect();
        poles.sort_by(f64::total_cmp);
        poles.dedup_by(|a, b| (*a - *b).abs() <= 1e-9);
        if poles.len() != 2 {
            return None;
        }
        let inside = crate::boolean::face_domain(b, f).interior_point()?;
        let v = inside.y.rem_euclid(TAU);
        let (from, span) = if v > poles[0] && v < poles[1] {
            (poles[0], poles[1] - poles[0])
        } else {
            (poles[1], TAU - (poles[1] - poles[0]))
        };
        let pieces = (span / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
        let half = Half { from, span, pieces };
        let slack = 1e-7;
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let edge = b.edge(b.coedge(c).edge);
                if edge.is_degenerate() {
                    continue;
                }
                let (t0, t1) = edge.range;
                let ts: Vec<f64> = (0..=16).map(|i| t0 + (t1 - t0) * i as f64 / 16.0).collect();
                if b.coedge_uvs(c, &ts)
                    .iter()
                    .any(|uv| !(-slack..=span + slack).contains(&half.along(uv.y)))
                {
                    return None;
                }
            }
        }
        Some(half)
    }

    /// Angle `v` of the conic from `from`, by whole turns nearest the half.
    fn along(&self, v: f64) -> f64 {
        let x = (v - self.from).rem_euclid(TAU);
        if x > 0.5 * (self.span + TAU) {
            x - TAU
        } else {
            x
        }
    }

    /// The arcs' parameter at angle `v` of the conic.
    pub(super) fn to_s(&self, v: f64) -> f64 {
        let n = self.pieces as f64;
        let d = self.span / n;
        let x = self.along(v).clamp(0.0, self.span);
        let k = (x / d).floor().clamp(0.0, n - 1.0);
        let phi = x - k * d;
        let sigma = 0.5 * (((phi - 0.5 * d) * 0.5).tan() / (0.25 * d).tan() + 1.0);
        (k + sigma) / n
    }

    /// The conic's angle at the arcs' parameter `s`.
    pub(super) fn to_v(&self, s: f64) -> f64 {
        let n = self.pieces as f64;
        let d = self.span / n;
        let k = (s * n).floor().clamp(0.0, n - 1.0);
        let sigma = s * n - k;
        let phi = 0.5 * d + 2.0 * ((0.25 * d).tan() * (2.0 * sigma - 1.0)).atan();
        self.from + k * d + phi
    }

    /// Coedge `c`'s pcurve on the surface written on this half: the line of a parallel where it
    /// runs along one, else a cubic through its parameters mapped onto the arcs' (see [`fitted`]).
    /// `surface` is the face's surface in the kernel's parameters.
    fn pcurve(&self, b: &Brep, c: CoedgeId, surface: &Surface) -> Option<Curve2> {
        let edge = b.edge(b.coedge(c).edge);
        let curve = edge.curve.as_ref()?;
        let own = pcurve(b, c)?;
        if let Curve2::Line { origin, dir } = own
            && dir.y == 0.0
        {
            return Some(Curve2::Line {
                origin: Vec2::new(origin.x, self.to_s(origin.y)),
                dir,
            });
        }
        let sampled = |ts: &[f64]| -> Vec<Vec2> {
            own.track(ts)
                .into_iter()
                .map(|uv| Vec2::new(uv.x, self.to_s(uv.y)))
                .collect()
        };
        let off = |t: f64, us: Vec2| surface.eval(us.x, self.to_v(us.y)).dist(curve.eval(t));
        let fit = fitted(edge.range, sampled, |_| None::<NoPoint>, off)?;
        Some(Curve2::Spline {
            degree: fit.degree(),
            knots: fit.knots().to_vec(),
            ctrl: (fit.control_points().iter())
                .map(|p| Vec2::new(p.x, p.y))
                .collect(),
            weights: None,
        })
    }
}

/// An open NURBS surface over the box in its parameters that face `f` lies in, along each direction
/// in which the face stops short of an end of the surface's domain by more than a millionth of it,
/// cut out by knot insertion in the surface's own parameters, so the face's pcurves are as they
/// were; an end within rounding of a knot is taken at the knot. The box is that of the face's
/// pcurves, a line's ends and a spline's control points over its edge's range, which hold it.
/// `None` where the face reaches the ends, or where a coedge has no such pcurve.
///
/// A reader finds a face's edges on its surface by inverting their points, and a surface that runs
/// on past the face may hold the same points again. A solid sweep's canal surface that folds along
/// a line of its own parameters, where the tube about a helix tighter than its ball turns back on
/// itself, ran on past the fold and back under the face, and an edge of the face starts on the
/// fold: an independent reader found the edge on the sheet past the fold, and read the face 5.5%
/// short of its area.
fn net_over_face(
    b: &Brep,
    f: FaceId,
    n: &crate::geom::NurbsSurface,
    form: &FaceForm,
) -> Option<Rebased> {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for &lp in &b.face(f).loops {
        for &c in &b.lp(lp).coedges {
            let co = b.coedge(c);
            let (t0, t1) = b.edge(co.edge).range;
            let pts = if b.edge(co.edge).is_degenerate() {
                b.coedge_uvs(c, &[t0, t1])
            } else {
                let c2 = form.pcurve(b, c)?;
                if !matches!(c2, Curve2::Line { .. } | Curve2::Spline { .. }) {
                    return None;
                }
                let (_, bounds) = course(b, c, Some(&c2));
                bounds.to_vec()
            };
            for p in pts {
                for (i, x) in [p.x, p.y].into_iter().enumerate() {
                    lo[i] = lo[i].min(x);
                    hi[i] = hi[i].max(x);
                }
            }
        }
    }
    let (pu, pv) = n.degrees();
    let (mut ku, mut kv) = (n.knots().0.to_vec(), n.knots().1.to_vec());
    let (mut nu, mut nv) = n.counts();
    let mut net = homogeneous(n.control_points(), n.weights());
    let (du, dv) = n.domain();
    // The stretch of each direction to keep, where the face stops short of an end by more than a
    // millionth of the domain.
    let keep = |(a, z): (f64, f64), i: usize, knots: &[f64]| -> Option<(f64, f64)> {
        let slack = 1e-12 * (z - a).abs().max(1.0);
        let snap = |t: f64| {
            let t = t.clamp(a, z);
            (knots.iter().copied())
                .find(|k| (k - t).abs() <= slack)
                .unwrap_or(t)
        };
        let short = 1e-6 * (z - a);
        let (s0, s1) = (snap(lo[i]), snap(hi[i]));
        let s0 = if s0 - a > short { s0 } else { a };
        let s1 = if z - s1 > short { s1 } else { z };
        ((s0, s1) != (a, z) && s0 < s1).then_some((s0, s1))
    };
    let (cut_u, cut_v) = (keep(du, 0, &ku), keep(dv, 1, &kv));
    if cut_u.is_none() && cut_v.is_none() {
        return None;
    }
    if let Some(range) = cut_u {
        let mut cols = Vec::with_capacity(nv);
        let mut knots = Vec::new();
        for j in 0..nv {
            let col: Row = (0..nu).map(|i| net[i * nv + j]).collect();
            let (k, pts) = crate::geom::spline_piece(pu, &ku, &col, range);
            knots = k;
            cols.push(pts);
        }
        nu = cols[0].len();
        net = (0..nu * nv).map(|x| cols[x % nv][x / nv]).collect();
        ku = knots;
    }
    if let Some(range) = cut_v {
        let mut rows = Vec::with_capacity(nu);
        let mut knots = Vec::new();
        for row in net.chunks(nv) {
            let (k, pts) = crate::geom::spline_piece(pv, &kv, row, range);
            knots = k;
            rows.push(pts);
        }
        nv = rows[0].len();
        net = rows.concat();
        kv = knots;
    }
    Some(Rebased::Nurbs {
        degrees: (pu, pv),
        knots: (ku, kv),
        counts: (nu, nv),
        ctrl: cartesian(&net),
        weights: n.weights().map(|_| net.iter().map(|q| q[3]).collect()),
    })
}

/// The parameters at which coedge `c`'s edge is cut as it is written, where the coedge's face lies
/// on an open NURBS surface and an end of the coedge lies on a fold of it, where the surface's two
/// rates run together (their angle's squared sine under [`crate::measure::FOLD`]): from each such
/// end, where the coedge's pcurve first crosses a knot line of the surface, one the end does not
/// lie on. Nothing for any other coedge, or where the pcurve crosses no knot line. `form` is how
/// the coedge's face is written.
///
/// A reader may find an edge on a face by inverting its points onto the face's surface by Newton's
/// method, each from the last, and from a fold, where the surface's derivative loses its rank, the
/// iteration converges slowly where it converges at all. A solid sweep's canal surface folds where
/// the tube about a helix tighter than its ball turns back on itself, and the edge where the end
/// ball meets a side face starts on that fold and runs on round the helix for most of a turn,
/// through 23 of the surface's spans: an independent reader lost that edge from its start and read
/// the solid, ten times larger, 0.7% short of its volume. Cut at the first knot line, the stretch
/// from the fold lies on one span of the surface, and the rest of the edge has an end the reader
/// inverts afresh where the surface is regular; the edge's curve, and the face, are as they were.
fn fold_cuts(b: &Brep, c: CoedgeId, form: &FaceForm) -> Vec<f64> {
    let face = b.face(b.coedge_face(c));
    let Surface::Nurbs(n) = &face.surface else {
        return Vec::new();
    };
    if ended(&face.surface) != (None, None) || b.edge(b.coedge(c).edge).is_degenerate() {
        return Vec::new();
    }
    let Some(c2 @ (Curve2::Line { .. } | Curve2::Spline { .. })) = form.pcurve(b, c) else {
        return Vec::new();
    };
    let (t0, t1) = b.edge(b.coedge(c).edge).range;
    if t0 >= t1 {
        return Vec::new();
    }
    let (du, dv) = n.domain();
    let interior = |knots: &[f64], (a, z): (f64, f64)| -> Vec<f64> {
        let mut ks: Vec<f64> = knots.iter().copied().filter(|&k| a < k && k < z).collect();
        ks.dedup();
        ks
    };
    let lines = [interior(n.knots().0, du), interior(n.knots().1, dv)];
    // The span the point lies in along each direction.
    let span = |p: Vec2| -> [usize; 2] {
        [
            lines[0].partition_point(|&k| k <= p.x),
            lines[1].partition_point(|&k| k <= p.y),
        ]
    };
    let folded = |p: Vec2| {
        let (_, su, sv) = n.d1(p.x, p.y);
        let m = su.cross(sv);
        m.dot(m) < crate::measure::FOLD * su.dot(su) * sv.dot(sv)
    };
    // Steps along the edge, the first a millionth of it, so a knot line through the end itself is
    // stepped off and a cut never leaves a sliver of an edge.
    const STEPS: usize = 512;
    let margin = 1e-6 * (t1 - t0);
    let mut cuts = Vec::new();
    for (from, to) in [(t0, t1), (t1, t0)] {
        if !c2.track(&[from]).first().is_some_and(|&p| folded(p)) {
            continue;
        }
        let at = |k: usize| {
            let s = margin + (1.0 - 2.0 * margin / (t1 - t0)) * (t1 - t0) * k as f64 / STEPS as f64;
            if to > from { from + s } else { from - s }
        };
        let ts: Vec<f64> = (0..=STEPS).map(at).collect();
        let pts = c2.track(&ts);
        if pts.len() != ts.len() {
            continue;
        }
        let first = span(pts[0]);
        let Some(k) = pts.iter().position(|&p| span(p) != first) else {
            continue;
        };
        // Bisect between the last step in the end's span and the first past it.
        let (mut inside, mut past) = (ts[k - 1], ts[k]);
        for _ in 0..64 {
            let mid = 0.5 * (inside + past);
            if mid == inside || mid == past {
                break;
            }
            match c2.track(&[mid]).first() {
                Some(&p) if span(p) == first => inside = mid,
                _ => past = mid,
            }
        }
        cuts.push(past);
    }
    cuts
}

/// A closed NURBS surface over one turn from `start` along each direction that has one, in its own
/// parameters there. `None` where its rows' scales would move it by more than a tenth of the
/// tolerance ([`scaled_rows_move`]); a surface the kernel finds closed meets at one scale but for
/// rounding.
fn turned_net(n: &crate::geom::NurbsSurface, start: [Option<f64>; 2]) -> Option<Rebased> {
    let (pu, pv) = n.degrees();
    let (mut ku, mut kv) = (n.knots().0.to_vec(), n.knots().1.to_vec());
    let (mut nu, mut nv) = n.counts();
    let mut net = homogeneous(n.control_points(), n.weights());
    let (du, dv) = n.domain();
    let at = |s: f64, (a, b): (f64, f64)| s - (b - a) * ((s - a) / (b - a)).floor();
    let moved = |knots: Vec<f64>, s: f64| -> Vec<f64> {
        let (first, last) = (knots[0], knots[knots.len() - 1]);
        knots
            .iter()
            .map(|&k| match k {
                k if k == first => s,
                k if k == last => s + (last - first),
                k => k + (s - first),
            })
            .collect()
    };
    // Each direction's row scales may move the surface by half of a tenth of the tolerance, so the
    // two together move it by no more than a tenth.
    let budget = 0.05 * tol::LINEAR;
    if let Some(s) = start[0] {
        let rows: Vec<Row> = (0..nv)
            .map(|j| (0..nu).map(|i| net[i * nv + j]).collect())
            .collect();
        let (k, rows, scales) = one_turn(pu, &ku, &rows, du, at(s, du));
        nu = rows[0].len();
        net = (0..nu * nv).map(|x| rows[x % nv][x / nv]).collect();
        ku = moved(k, s);
        if scaled_rows_move(&cartesian(&net), (nu, nv), (pu, pv), &scales) > budget {
            return None;
        }
    }
    if let Some(s) = start[1] {
        let rows: Vec<Row> = net.chunks(nv).map(<[[f64; 4]]>::to_vec).collect();
        let (k, rows, scales) = one_turn(pv, &kv, &rows, dv, at(s, dv));
        nv = rows[0].len();
        net = rows.concat();
        kv = moved(k, s);
        if scaled_rows_move(&cartesian(&net), (nu, nv), (pu, pv), &scales) > budget {
            return None;
        }
    }
    Some(Rebased::Nurbs {
        degrees: (pu, pv),
        knots: (ku, kv),
        counts: (nu, nv),
        ctrl: cartesian(&net),
        weights: n.weights().map(|_| net.iter().map(|q| q[3]).collect()),
    })
}

/// How a STEP file is written. The default writes each edge with its pcurve on every face that uses
/// it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct WriteOptions {
    /// Write each edge as a `SURFACE_CURVE` (a seam as a `SEAM_CURVE`) with its pcurves, its
    /// course in each face's parameters. On by default. Off, every edge is its curve in space
    /// alone, which the standard allows: a smaller file, written faster, whose reader works out
    /// each edge's course on its faces itself.
    pub pcurves: bool,
}

impl WriteOptions {
    /// These options with [`pcurves`](WriteOptions::pcurves) set to `on`.
    pub const fn pcurves(self, on: bool) -> WriteOptions {
        WriteOptions {
            pcurves: on,
            ..self
        }
    }
}

impl Default for WriteOptions {
    fn default() -> WriteOptions {
        WriteOptions { pcurves: true }
    }
}

pub(super) struct Writer {
    pub(super) out: String,
    pcurves: bool,
    next: usize,
    points: HashMap<[u64; 3], usize>,
    directions: HashMap<[u64; 3], usize>,
    /// Each vertex written, once for each fan of faces round it: where pieces touch at a vertex,
    /// each piece has its own.
    vertices: HashMap<(VertexId, usize), usize>,
    /// Each edge written, once for each pair of partner coedges, named by the first: where
    /// pieces touch along an edge, each piece has its own. An edge cut where it leaves a fold of
    /// a face's surface ([`fold_cuts`]) is written as its stretches, in its own direction.
    edges: HashMap<(EdgeId, CoedgeId), Vec<usize>>,
    /// The fan each coedge arriving at a vertex belongs to there.
    fans: HashMap<CoedgeId, usize>,
    /// Each face's surface, written before any of its edges so their pcurves can name it.
    surfaces: HashMap<FaceId, usize>,
    /// How each face is written on its surface, where that has ends the kernel's does not.
    forms: HashMap<FaceId, std::rc::Rc<FaceForm>>,
    context_2d: Option<usize>,
    /// The faces in the order their `ADVANCED_FACE`s were written.
    faces: Vec<FaceId>,
    /// What the write polls to be canceled, and counts each face it writes to.
    ctx: Ctx,
}

fn key(p: Vec3) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

impl Writer {
    #[cfg(test)]
    pub(super) fn new() -> Writer {
        Writer::with(&WriteOptions::default())
    }

    fn with(options: &WriteOptions) -> Writer {
        Writer {
            out: String::new(),
            pcurves: options.pcurves,
            next: 1,
            points: HashMap::default(),
            directions: HashMap::default(),
            vertices: HashMap::default(),
            edges: HashMap::default(),
            fans: HashMap::default(),
            surfaces: HashMap::default(),
            forms: HashMap::default(),
            context_2d: None,
            faces: Vec::new(),
            ctx: Ctx::NONE,
        }
    }

    fn form(&mut self, b: &Brep, f: FaceId) -> std::rc::Rc<FaceForm> {
        let form = self
            .forms
            .entry(f)
            .or_insert_with(|| std::rc::Rc::new(face_form(b, f)));
        std::rc::Rc::clone(form)
    }

    fn add(&mut self, body: impl std::fmt::Display) -> usize {
        let id = self.next;
        self.next += 1;
        let _ = writeln!(self.out, "#{id}={body};");
        id
    }

    fn point(&mut self, p: Point3) -> Result<usize> {
        if !p.is_finite() {
            return Err(Error::InvalidInput("STEP: a point is not finite".into()));
        }
        if let Some(&id) = self.points.get(&key(p)) {
            return Ok(id);
        }
        let id = self.add(format_args!(
            "CARTESIAN_POINT('',{})",
            reals([p.x, p.y, p.z])
        ));
        self.points.insert(key(p), id);
        Ok(id)
    }

    fn direction(&mut self, d: Vec3) -> usize {
        if let Some(&id) = self.directions.get(&key(d)) {
            return id;
        }
        let id = self.add(format!("DIRECTION('',{})", reals([d.x, d.y, d.z])));
        self.directions.insert(key(d), id);
        id
    }

    fn placement(&mut self, f: &Frame) -> Result<usize> {
        let o = self.point(f.origin)?;
        let z = self.direction(f.z);
        let x = self.direction(f.x);
        Ok(self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})")))
    }

    fn spline_curve(&mut self, s: &Spline) -> Result<usize> {
        let mut pts = Vec::with_capacity(s.ctrl.len());
        for &p in &s.ctrl {
            pts.push(self.point(p)?);
        }
        let (k, m) = knot_mults(&s.knots);
        let (deg, pts, m, k) = (s.degree, refs(&pts), ints(&m), reals(k));
        Ok(match &s.weights {
            None => self.add(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{deg},{pts},.UNSPECIFIED.,.F.,.F.,{m},{k},\
                 .UNSPECIFIED.)"
            )),
            Some(w) => self.add(format!(
                "(BOUNDED_CURVE() B_SPLINE_CURVE({deg},{pts},.UNSPECIFIED.,.F.,.F.) \
                 B_SPLINE_CURVE_WITH_KNOTS({m},{k},.UNSPECIFIED.) CURVE() \
                 GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) \
                 REPRESENTATION_ITEM(''))",
                reals(w.iter().copied())
            )),
        })
    }

    pub(super) fn curve(&mut self, c: &Curve) -> Result<usize> {
        match c {
            Curve::Line(l) => {
                let p = self.point(l.origin)?;
                let d = self.direction(l.dir);
                let v = self.add(format!("VECTOR('',#{d},1.)"));
                Ok(self.add(format!("LINE('',#{p},#{v})")))
            }
            Curve::Circle(ci) => {
                let a = self.placement(&ci.frame)?;
                Ok(self.add(format!("CIRCLE('',#{a},{})", real(ci.radius))))
            }
            Curve::Ellipse(e) => {
                let a = self.placement(&e.frame)?;
                Ok(self.add(format!(
                    "ELLIPSE('',#{a},{},{})",
                    real(e.major),
                    real(e.minor)
                )))
            }
            Curve::BSpline(b) => self.spline_curve(&Spline {
                degree: b.degree(),
                knots: b.knots().to_vec(),
                ctrl: b.control_points().to_vec(),
                weights: None,
            }),
            Curve::Intersection(ic) => self.spline_curve(&Spline {
                degree: ic.approx.degree(),
                knots: ic.approx.knots().to_vec(),
                ctrl: ic.approx.control_points().to_vec(),
                weights: None,
            }),
            Curve::Nurbs(n) => self.spline_curve(&Spline {
                degree: n.degree(),
                knots: n.knots().to_vec(),
                ctrl: n.control_points().to_vec(),
                weights: n.weights().map(<[f64]>::to_vec),
            }),
        }
    }

    fn spline_surface(
        &mut self,
        degrees: (usize, usize),
        knots: (&[f64], &[f64]),
        counts: (usize, usize),
        ctrl: &[Point3],
        weights: Option<&[f64]>,
    ) -> Result<usize> {
        let mut rows = Vec::with_capacity(counts.0);
        for i in 0..counts.0 {
            let mut row = Vec::with_capacity(counts.1);
            for j in 0..counts.1 {
                row.push(self.point(ctrl[i * counts.1 + j])?);
            }
            rows.push(refs(&row));
        }
        let net = format!("({})", rows.join(","));
        let (ku, mu) = knot_mults(knots.0);
        let (kv, mv) = knot_mults(knots.1);
        let (du, dv) = degrees;
        let tail = format!(
            "{},{},{},{},.UNSPECIFIED.",
            ints(&mu),
            ints(&mv),
            reals(ku),
            reals(kv)
        );
        Ok(match weights {
            None => self.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{du},{dv},{net},.UNSPECIFIED.,.F.,.F.,.F.,{tail})"
            )),
            Some(w) => {
                let wrows: Vec<String> = w.chunks(counts.1).map(|r| reals(r.to_vec())).collect();
                self.add(format!(
                    "(BOUNDED_SURFACE() B_SPLINE_SURFACE({du},{dv},{net},.UNSPECIFIED.,.F.,.F.,\
                     .F.) B_SPLINE_SURFACE_WITH_KNOTS({tail}) GEOMETRIC_REPRESENTATION_ITEM() \
                     RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE())",
                    wrows.join(",")
                ))
            }
        })
    }

    /// Writes `s`. A cone's STEP form may have the opposite natural normal (see [`step_cone`]),
    /// which the face that uses it accounts for.
    pub(super) fn surface(&mut self, s: &Surface) -> Result<usize> {
        match s {
            Surface::Plane(p) => {
                let a = self.placement(&p.frame)?;
                Ok(self.add(format!("PLANE('',#{a})")))
            }
            Surface::Cylinder(c) => {
                let a = self.placement(&c.frame)?;
                Ok(self.add(format!("CYLINDRICAL_SURFACE('',#{a},{})", real(c.radius))))
            }
            Surface::Cone(c) => {
                let (sc, _) = step_cone(c)?;
                let a = self.placement(&sc.frame)?;
                Ok(self.add(format!(
                    "CONICAL_SURFACE('',#{a},{},{})",
                    real(sc.radius),
                    real(sc.half_angle)
                )))
            }
            Surface::Sphere(sp) => {
                let a = self.placement(&sp.frame)?;
                Ok(self.add(format!("SPHERICAL_SURFACE('',#{a},{})", real(sp.radius))))
            }
            Surface::Torus(t) => {
                let a = self.placement(&t.frame)?;
                Ok(self.add(format!(
                    "TOROIDAL_SURFACE('',#{a},{},{})",
                    real(t.major),
                    real(t.minor)
                )))
            }
            Surface::Extrusion(e) => {
                let c = self.curve(&e.curve)?;
                let d = self.direction(e.dir);
                let v = self.add(format!("VECTOR('',#{d},1.)"));
                Ok(self.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})")))
            }
            Surface::Revolution(r) => {
                let c = self.curve(&r.curve)?;
                let o = self.point(r.origin)?;
                let d = self.direction(r.axis);
                let ax = self.add(format!("AXIS1_PLACEMENT('',#{o},#{d})"));
                Ok(self.add(format!("SURFACE_OF_REVOLUTION('',#{c},#{ax})")))
            }
            Surface::Ruled(r) => {
                let (a, b) = ruled_rails(r)?;
                let n = a.ctrl.len();
                let mut ctrl = Vec::with_capacity(2 * n);
                for i in 0..n {
                    ctrl.push(a.ctrl[i]);
                    ctrl.push(b.ctrl[i]);
                }
                let weights = a
                    .weights
                    .as_ref()
                    .map(|w| w.iter().flat_map(|&x| [x, x]).collect::<Vec<f64>>());
                self.spline_surface(
                    (a.degree, 1),
                    (&a.knots, &[0.0, 0.0, 1.0, 1.0]),
                    (n, 2),
                    &ctrl,
                    weights.as_deref(),
                )
            }
            Surface::Nurbs(n) => self.spline_surface(
                n.degrees(),
                n.knots(),
                n.counts(),
                n.control_points(),
                n.weights(),
            ),
        }
    }

    fn point_2d(&mut self, p: Vec2) -> Result<usize> {
        if !(p.x.is_finite() && p.y.is_finite()) {
            return Err(Error::InvalidInput(
                "STEP: a pcurve point is not finite".into(),
            ));
        }
        Ok(self.add(format_args!("CARTESIAN_POINT('',{})", reals([p.x, p.y]))))
    }

    fn curve_2d(&mut self, c: &Curve2) -> Result<usize> {
        match c {
            Curve2::Line { origin, dir } => {
                let p = self.point_2d(*origin)?;
                let len = dir.norm();
                let u = *dir * (1.0 / len);
                let d = self.add(format!("DIRECTION('',{})", reals([u.x, u.y])));
                let v = self.add(format!("VECTOR('',#{d},{})", real(len)));
                Ok(self.add(format!("LINE('',#{p},#{v})")))
            }
            Curve2::Conic {
                center,
                x,
                major,
                minor,
            } => {
                let p = self.point_2d(*center)?;
                let d = self.add(format!("DIRECTION('',{})", reals([x.x, x.y])));
                let a = self.add(format!("AXIS2_PLACEMENT_2D('',#{p},#{d})"));
                Ok(if major == minor {
                    self.add(format!("CIRCLE('',#{a},{})", real(*major)))
                } else {
                    self.add(format!(
                        "ELLIPSE('',#{a},{},{})",
                        real(*major),
                        real(*minor)
                    ))
                })
            }
            Curve2::Spline {
                degree,
                knots,
                ctrl,
                weights,
            } => {
                let mut pts = Vec::with_capacity(ctrl.len());
                for &p in ctrl {
                    pts.push(self.point_2d(p)?);
                }
                let (k, m) = knot_mults(knots);
                let (pts, m, k) = (refs(&pts), ints(&m), reals(k));
                Ok(match weights {
                    None => self.add(format!(
                        "B_SPLINE_CURVE_WITH_KNOTS('',{degree},{pts},.UNSPECIFIED.,.F.,.F.,{m},\
                         {k},.UNSPECIFIED.)"
                    )),
                    Some(w) => self.add(format!(
                        "(BOUNDED_CURVE() B_SPLINE_CURVE({degree},{pts},.UNSPECIFIED.,.F.,.F.) \
                         B_SPLINE_CURVE_WITH_KNOTS({m},{k},.UNSPECIFIED.) CURVE() \
                         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({}) \
                         REPRESENTATION_ITEM(''))",
                        reals(w.iter().copied())
                    )),
                })
            }
        }
    }

    /// Coedge `c`'s pcurve on its face's surface, when [`pcurve`] finds one.
    fn pcurve(&mut self, b: &Brep, c: CoedgeId) -> Result<Option<usize>> {
        let form = self.form(b, b.coedge_face(c));
        let Some(c2) = form.pcurve(b, c) else {
            return Ok(None);
        };
        if let Curve2::Line { dir, .. } = &c2
            && (dir.norm() == 0.0 || dir.norm().is_nan())
        {
            return Ok(None);
        }
        let surface = self.face_surface(b, b.coedge_face(c))?;
        let curve = self.curve_2d(&c2)?;
        let ctx = match self.context_2d {
            Some(id) => id,
            None => {
                let id = self.add(
                    "(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() \
                     REPRESENTATION_CONTEXT('2D SPACE',''))",
                );
                self.context_2d = Some(id);
                id
            }
        };
        let rep = self.add(format!("DEFINITIONAL_REPRESENTATION('',(#{curve}),#{ctx})"));
        Ok(Some(self.add(format!("PCURVE('',#{surface},#{rep})"))))
    }

    fn face_surface(&mut self, b: &Brep, f: FaceId) -> Result<usize> {
        if let Some(&id) = self.surfaces.get(&f) {
            return Ok(id);
        }
        let form = self.form(b, f);
        let id = match &form.surface {
            // A torus whose tube crosses its axis is written as a degenerate one, which says which
            // of its two sheets the face lies on: the outer, where a point inside the face stands
            // on the near side of the axis, `major + minor·cos v ≥ 0`, or the inner past it.
            None => match &b.face(f).surface {
                Surface::Torus(t) if t.minor > t.major => {
                    let outer = crate::boolean::face_domain(b, f)
                        .interior_point()
                        .is_none_or(|uv| t.major + t.minor * uv.y.cos() >= 0.0);
                    let a = self.placement(&t.frame)?;
                    self.add(format!(
                        "DEGENERATE_TOROIDAL_SURFACE('',#{a},{},{},{})",
                        real(t.major),
                        real(t.minor),
                        if outer { ".T." } else { ".F." }
                    ))
                }
                s => self.surface(s)?,
            },
            Some(Rebased::Extrusion { curve, dir }) => {
                let c = self.spline_curve(curve)?;
                let d = self.direction(*dir);
                let v = self.add(format!("VECTOR('',#{d},1.)"));
                self.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{c},#{v})"))
            }
            Some(Rebased::Revolution {
                curve,
                origin,
                axis,
            }) => {
                let c = self.spline_curve(curve)?;
                let o = self.point(*origin)?;
                let d = self.direction(*axis);
                let ax = self.add(format!("AXIS1_PLACEMENT('',#{o},#{d})"));
                self.add(format!("SURFACE_OF_REVOLUTION('',#{c},#{ax})"))
            }
            Some(Rebased::Nurbs {
                degrees,
                knots,
                counts,
                ctrl,
                weights,
            }) => self.spline_surface(
                *degrees,
                (&knots.0, &knots.1),
                *counts,
                ctrl,
                weights.as_deref(),
            )?,
        };
        self.surfaces.insert(f, id);
        Ok(id)
    }

    /// Vertex `v` for the fan of faces that coedge `arriving` reaches it in.
    fn vertex(&mut self, b: &Brep, v: VertexId, arriving: CoedgeId) -> Result<usize> {
        let key = (v, self.fans.get(&arriving).copied().unwrap_or(0));
        if let Some(&id) = self.vertices.get(&key) {
            return Ok(id);
        }
        let p = self.point(b.vertex(v).point)?;
        let id = self.add(format!("VERTEX_POINT('',#{p})"));
        self.vertices.insert(key, id);
        Ok(id)
    }

    /// The edge coedge `co` uses, as the one it and its partner share: its stretches from its
    /// start to its end, more than one where it is cut where it leaves a fold of a face's surface
    /// ([`fold_cuts`]), each on the edge's own curve.
    fn edge(&mut self, b: &Brep, co: CoedgeId) -> Result<Vec<usize>> {
        let e = b.coedge(co).edge;
        let mate = b.partner(co).unwrap_or(co);
        let first = co.min(mate);
        if let Some(ids) = self.edges.get(&(e, first)) {
            return Ok(ids.clone());
        }
        let edge = b.edge(e);
        let curve = edge
            .curve
            .as_ref()
            .expect("degenerate edges are not written");
        // `first` arrives at its end, and the coedge before it in its loop at its start.
        let cs = &b.lp(b.coedge(first).lp).coedges;
        let k = cs.iter().position(|&c| c == first).expect("in its loop");
        let before = cs[(k + cs.len() - 1) % cs.len()];
        let (at_start, at_end) = if b.coedge(first).reversed {
            (first, before)
        } else {
            (before, first)
        };
        let s = self.vertex(b, edge.start, at_start)?;
        let t = self.vertex(b, edge.end, at_end)?;
        let c = match edge_spline(curve, edge.range) {
            Some(own) => self.spline_curve(&own)?,
            None => self.curve(curve)?,
        };
        // The curve with its pcurve on each face that uses it, which other kernels integrate
        // and check along instead of projecting the curve themselves. A seam needs both.
        let uses: Vec<CoedgeId> = if mate == co {
            vec![co]
        } else {
            vec![first, co.max(mate)]
        };
        let mut pcurves = Vec::new();
        let written = if self.pcurves { &uses[..] } else { &[] };
        for &co in written {
            if let Some(pc) = self.pcurve(b, co)? {
                pcurves.push(pc);
            }
        }
        let seam = uses.len() == 2 && b.coedge_face(uses[0]) == b.coedge_face(uses[1]);
        let geometry = match (pcurves.len(), seam) {
            (0, _) | (1, true) => c,
            (2, true) => self.add(format!("SEAM_CURVE('',#{c},{},.CURVE_3D.)", refs(&pcurves))),
            _ => self.add(format!(
                "SURFACE_CURVE('',#{c},{},.CURVE_3D.)",
                refs(&pcurves)
            )),
        };
        let (t0, t1) = edge.range;
        let mut cuts: Vec<f64> = (uses.iter())
            .flat_map(|&c| fold_cuts(b, c, &self.form(b, b.coedge_face(c))))
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-9 * (t1 - t0));
        let mut ends = vec![s];
        for at in cuts {
            let p = self.point(curve.eval(at))?;
            ends.push(self.add(format!("VERTEX_POINT('',#{p})")));
        }
        ends.push(t);
        let mut ids = Vec::with_capacity(ends.len() - 1);
        for w in ends.windows(2) {
            let (s, t) = (w[0], w[1]);
            ids.push(self.add(format!("EDGE_CURVE('',#{s},#{t},#{geometry},.T.)")));
        }
        self.edges.insert((e, first), ids.clone());
        Ok(ids)
    }

    /// A face; `void` writes it as part of a void's shell, which STEP stores turned inside out.
    fn face(&mut self, b: &Brep, f: FaceId, void: bool) -> Result<usize> {
        let face = b.face(f);
        let mut bounds = Vec::new();
        for (i, &lp) in face.loops.iter().enumerate() {
            // A point where something touches the face is in neither piece's manifold boundary.
            if b.is_vertex_loop(lp) {
                continue;
            }
            // A slit, which the loop runs along and back with the face on both sides, is no edge
            // of the face's piece. The loop between its two uses is a bound of its own.
            let mut stack: Vec<Vec<usize>> = vec![Vec::new()];
            let mut parts: Vec<(bool, Vec<usize>)> = Vec::new();
            let mut opened = crate::hash::HashSet::default();
            for &c in &b.lp(lp).coedges {
                let co = b.coedge(c);
                if b.edge(co.edge).is_degenerate() {
                    continue;
                }
                if let Some(p) = slit_mate(b, c) {
                    if !opened.contains(&p) {
                        opened.insert(c);
                        stack.push(Vec::new());
                    } else if stack.len() > 1 {
                        let inner = stack.pop().expect("more than one");
                        if !inner.is_empty() {
                            parts.push((false, inner));
                        }
                    }
                    continue;
                }
                let mut pieces = self.edge(b, c)?;
                if co.reversed {
                    pieces.reverse();
                }
                let o = if co.reversed { ".F." } else { ".T." };
                for e in pieces {
                    let oe = self.add(format!("ORIENTED_EDGE('',*,*,#{e},{o})"));
                    stack.last_mut().expect("never empty").push(oe);
                }
            }
            for rest in stack.into_iter().rev() {
                if !rest.is_empty() {
                    parts.push((i == 0, rest));
                }
            }
            for (outer, oes) in parts {
                let el = self.add(format!("EDGE_LOOP('',{})", refs(&oes)));
                let kind = if outer {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                };
                let o = if void { ".F." } else { ".T." };
                bounds.push(self.add(format!("{kind}('',#{el},{o})")));
            }
        }
        let s = self.face_surface(b, f)?;
        let names: Vec<String> = face.names.iter().map(ToString::to_string).collect();
        let flips = match &face.surface {
            Surface::Cone(c) => step_cone(c)?.1,
            _ => false,
        };
        let same = if (face.reversed == void) != flips {
            ".T."
        } else {
            ".F."
        };
        Ok(self.add(format!(
            "ADVANCED_FACE({},{},#{s},{same})",
            encode_string(&names.join(";")),
            refs(&bounds)
        )))
    }

    fn shell(&mut self, b: &Brep, sh: ShellId, kind: &str, void: bool) -> Result<usize> {
        let mut faces = Vec::new();
        for &f in &b.shell(sh).faces {
            self.ctx.poll()?;
            faces.push(self.face(b, f, void)?);
            self.ctx.advance();
            self.faces.push(f);
        }
        Ok(self.add(format!("{kind}('',{})", refs(&faces))))
    }

    /// Refuses an edge of `faces` that goes round its curve more than once, then writes the faces'
    /// surfaces.
    fn surfaces_of(&mut self, b: &Brep, faces: &[FaceId]) -> Result<()> {
        for &f in faces {
            for &lp in &b.face(f).loops {
                for &c in &b.lp(lp).coedges {
                    let edge = b.edge(b.coedge(c).edge);
                    if let Some(curve) = &edge.curve {
                        goes_round_once(curve, edge.range)?;
                    }
                }
            }
        }
        for &f in faces {
            self.face_surface(b, f)?;
        }
        Ok(())
    }

    /// Sheet `sh` as a shell of a surface model: a closed one where each of its edges bounds two of
    /// its faces or one face twice, and an open one where any bounds one face once.
    fn sheet(&mut self, b: &Brep, sh: ShellId) -> Result<usize> {
        self.ctx.poll()?;
        let faces = &b.shell(sh).faces;
        self.surfaces_of(b, faces)?;
        let closed = faces.iter().all(|&f| {
            b.face(f).loops.iter().all(|&lp| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .all(|&c| b.edge(b.coedge(c).edge).is_degenerate() || b.partner(c).is_some())
            })
        });
        let kind = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        self.shell(b, sh, kind, false)
    }

    /// Solid `s` as the manifold boundary of its interior, as STEP's solids are: each outer sheet a
    /// solid of its own with the voids inside it, and where pieces touch, each with its own copy of
    /// the vertices and edges there.
    fn solid(&mut self, b: &Brep, s: SolidId) -> Result<Vec<usize>> {
        self.ctx.poll()?;
        self.surfaces_of(b, &b.solid_faces(s))?;
        let shells = b.solid(s).shells.clone();
        let n_outer = b.solid(s).outer;
        let hosts = if n_outer > 1 {
            crate::check::void_hosts(b, s)
        } else {
            vec![0; shells.len() - n_outer]
        };
        let mut out = Vec::new();
        for (k, &sh) in shells[..n_outer].iter().enumerate() {
            let outer = self.shell(b, sh, "CLOSED_SHELL", false)?;
            let mut voids = Vec::new();
            for (&v, _) in shells[n_outer..]
                .iter()
                .zip(&hosts)
                .filter(|(_, h)| **h == k)
            {
                let inner = self.shell(b, v, "CLOSED_SHELL", true)?;
                voids.push(self.add(format!("ORIENTED_CLOSED_SHELL('',*,#{inner},.F.)")));
            }
            out.push(if voids.is_empty() {
                self.add(format!("MANIFOLD_SOLID_BREP('',#{outer})"))
            } else {
                self.add(format!("BREP_WITH_VOIDS('',#{outer},{})", refs(&voids)))
            });
        }
        Ok(out)
    }
}

/// The fans of faces round vertex `v`, an open one whole. Round a vertex on a sheet's boundary a
/// fan is open, and `fans_at_vertices` finds it in pieces where its walk starts past the first
/// corner: a piece is joined to the one that starts where its last corner leads.
fn whole_fans(b: &Brep, v: VertexId, mut fans: Vec<Vec<CoedgeId>>) -> Vec<Vec<CoedgeId>> {
    let leads_to = |arriving: CoedgeId| {
        let cs = &b.lp(b.coedge(arriving).lp).coedges;
        let k = cs.iter().position(|&c| c == arriving)?;
        let leaving = cs[(k + 1) % cs.len()];
        if b.edge(b.coedge(leaving).edge).is_degenerate() {
            Some(leaving)
        } else {
            b.partner(leaving).filter(|&m| b.coedge_end(m) == v)
        }
    };
    let mut i = 0;
    while i < fans.len() {
        let next = fans[i].last().copied().and_then(leads_to);
        match next.and_then(|m| fans.iter().position(|f| f.first() == Some(&m))) {
            Some(j) if j != i => {
                let rest = fans.remove(j);
                i -= usize::from(j < i);
                fans[i].extend(rest);
            }
            _ => i += 1,
        }
    }
    fans
}

/// The partner of coedge `c` where the two run along the same curve of one face and back, the face
/// on both sides of them: a slit, not a seam, whose two coedges lie a period apart.
fn slit_mate(b: &Brep, c: CoedgeId) -> Option<CoedgeId> {
    let p = b.partner(c).filter(|&p| p != c)?;
    if b.coedge_face(p) != b.coedge_face(c) {
        return None;
    }
    let (t0, t1) = b.edge(b.coedge(c).edge).range;
    let t = [0.5 * (t0 + t1)];
    let gap = b.coedge_uvs(c, &t)[0].dist(b.coedge_uvs(p, &t)[0]);
    (gap <= 1e-9 * (1.0 + t0.abs().max(t1.abs()))).then_some(p)
}

/// A curve in a surface's STEP parameters, as a function of its edge's own parameter.
#[derive(Clone, Debug)]
pub(super) enum Curve2 {
    /// `origin + t·dir`.
    Line { origin: Vec2, dir: Vec2 },
    /// `center + major·cos t·x + minor·sin t·y`, `y` a quarter turn anticlockwise from the unit
    /// `x`: a circle where the two radii are equal.
    Conic {
        center: Vec2,
        x: Vec2,
        major: f64,
        minor: f64,
    },
    Spline {
        degree: usize,
        knots: Vec<f64>,
        ctrl: Vec<Vec2>,
        weights: Option<Vec<f64>>,
    },
}

impl Curve2 {
    /// Its points at edge parameters `ts`.
    pub(super) fn track(&self, ts: &[f64]) -> Vec<Vec2> {
        match self {
            Curve2::Line { origin, dir } => ts.iter().map(|&t| *origin + *dir * t).collect(),
            Curve2::Conic {
                center,
                x,
                major,
                minor,
            } => ts
                .iter()
                .map(|&t| *center + *x * (major * t.cos()) + x.perp() * (minor * t.sin()))
                .collect(),
            Curve2::Spline {
                degree,
                knots,
                ctrl,
                weights,
            } => {
                let pts: Vec<Vec3> = ctrl.iter().map(|p| Vec3::new(p.x, p.y, 0.0)).collect();
                match crate::geom::NurbsCurve::new(*degree, knots.clone(), pts, weights.clone()) {
                    Ok(c) => ts
                        .iter()
                        .map(|&t| {
                            let p = c.eval(t);
                            Vec2::new(p.x, p.y)
                        })
                        .collect(),
                    Err(_) => Vec::new(),
                }
            }
        }
    }

    /// The curve moved by `by` in the parameter plane.
    pub(super) fn shifted(self, by: Vec2) -> Curve2 {
        match self {
            Curve2::Line { origin, dir } => Curve2::Line {
                origin: origin + by,
                dir,
            },
            Curve2::Conic {
                center,
                x,
                major,
                minor,
            } => Curve2::Conic {
                center: center + by,
                x,
                major,
                minor,
            },
            Curve2::Spline {
                degree,
                knots,
                ctrl,
                weights,
            } => Curve2::Spline {
                degree,
                knots,
                ctrl: ctrl.into_iter().map(|p| p + by).collect(),
                weights,
            },
        }
    }
}

/// How a surface's STEP parameters follow from the kernel's: `(s·u, k·v + h)`. A cone's STEP form
/// measures `v` along its axis rather than its generator, from its apex where the kernel's frame
/// stands past it, and turns `u` the other way when it is written about the reversed axis; every
/// other surface is written in the kernel's parameters but a ruled surface between conics, whose
/// rational rails run at another rate than their angle.
fn step_affine(s: &Surface) -> Option<(Vec2, f64)> {
    match s {
        Surface::Cone(c) => {
            let (sc, _) = step_cone(c).ok()?;
            let sign = if sc.frame.z.dot(c.frame.z) > 0.0 {
                1.0
            } else {
                -1.0
            };
            let h = (c.frame.origin - sc.frame.origin).dot(sc.frame.z);
            Some((Vec2::new(sign, sign * c.half_angle.cos()), h))
        }
        Surface::Ruled(r) => {
            let conic = |c: &Curve| matches!(c, Curve::Circle(_) | Curve::Ellipse(_));
            (!conic(&r.a) && !conic(&r.b)).then_some((Vec2::new(1.0, 1.0), 0.0))
        }
        _ => Some((Vec2::new(1.0, 1.0), 0.0)),
    }
}

/// The most samples a fitted pcurve takes before the writer leaves the coedge without one.
const MAX_PCURVE_SAMPLES: usize = 4096;

/// The furthest the surface over a pcurve may lie from its edge's curve where the writer reads or
/// bounds it.
const PCURVE_FIT: f64 = 0.45 * tol::LINEAR;

/// The circle or ellipse `curve`, where it lies in the plane `pl` and turns the way the plane's
/// parameters do, in those parameters: its tilt from the plane across its reach, its centre's
/// height off the plane and the shortening of its axis laid in the plane come to no more than
/// [`PCURVE_FIT`] together. One turning the other way has no conic there with its own parameter.
fn conic_on_plane(pl: &Plane, curve: &Curve) -> Option<Curve2> {
    let (frame, major, minor) = match curve {
        Curve::Circle(c) => (&c.frame, c.radius, c.radius),
        Curve::Ellipse(e) => (&e.frame, e.major, e.minor),
        _ => return None,
    };
    let off = frame.origin - pl.frame.origin;
    let local = |d: Vec3| Vec2::new(d.dot(pl.frame.x), d.dot(pl.frame.y));
    let x = local(frame.x);
    let reach = major.max(minor);
    let tilt = frame.z.cross(pl.frame.z).norm();
    let stray = (tilt + (1.0 - x.norm()).abs()) * reach + off.dot(pl.frame.z).abs();
    if frame.z.dot(pl.frame.z) <= 0.0 || stray.is_nan() || stray > PCURVE_FIT {
        return None;
    }
    Some(Curve2::Conic {
        center: local(off),
        x: x * (1.0 / x.norm()),
        major,
        minor,
    })
}

/// The rate `d(u, v)/dt` of `curve` on `s` where its geometry makes it a parameter line of `s`: a
/// circle about the axis of a surface swept about one, a meridian circle of a sphere or a torus, a
/// line along the rulings of a cylinder, a cone or an extrusion. `uv` is a coedge's parameters at
/// the point of the curve at `t`, and `far` the parameter its edge runs to from there. Each is
/// taken where the furthest the curve can lie from that parameter line is within [`PCURVE_FIT`]:
/// its gap from the surface at `uv`, its tilt across its radius or its length, and what its centre
/// and its radius are off by, added together.
pub(super) fn steady_rate(
    s: &Surface,
    curve: &Curve,
    (t, uv): (f64, Vec2),
    far: f64,
) -> Option<Vec2> {
    let (p, _, sv) = s.d1(uv.x, uv.y);
    let gap = p.dist(curve.eval(t));
    let circle = match curve {
        Curve::Line(l) => {
            // The parameter lines along `v` of these three are straight, each of one direction.
            let ruled = matches!(
                s,
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_)
            );
            let stray = gap + l.dir.cross(sv).norm() * (far - t).abs();
            let along = ruled && stray <= PCURVE_FIT;
            return along.then(|| Vec2::new(0.0, l.dir.dot(sv).signum()));
        }
        Curve::Circle(c) => c,
        _ => return None,
    };
    let (origin, axis) = match s {
        Surface::Cylinder(x) => (x.frame.origin, x.frame.z),
        Surface::Cone(x) => (x.frame.origin, x.frame.z),
        Surface::Sphere(x) => (x.frame.origin, x.frame.z),
        Surface::Torus(x) => (x.frame.origin, x.frame.z),
        Surface::Revolution(x) => (x.origin, x.axis),
        _ => return None,
    };
    let normal = circle.frame.z;
    let off = circle.frame.origin - origin;
    let out = off - axis * off.dot(axis);
    if gap + normal.cross(axis).norm() * circle.radius + out.norm() <= PCURVE_FIT {
        return Some(Vec2::new(normal.dot(axis).signum(), 0.0));
    }
    // A meridian's plane holds the axis, and its centre is the centre of the sphere or of the
    // torus's tube there.
    let (frame, major, minor, ball) = match s {
        Surface::Sphere(x) => (&x.frame, 0.0, x.radius, true),
        Surface::Torus(x) => (&x.frame, x.major, x.minor, false),
        _ => return None,
    };
    let (rise, reach) = (off.dot(axis), out.norm());
    let centre = rise.hypot(reach - major);
    let turned = if ball {
        0.0
    } else {
        normal.dot(out).abs() / reach
    };
    let tilt = normal.dot(axis).abs() + turned;
    let stray = gap + tilt * circle.radius + centre + (circle.radius - minor).abs();
    // A torus's tube centred on its axis has no radial direction: the ratio is not a number.
    if stray.is_nan() || stray > PCURVE_FIT {
        return None;
    }
    let rate = normal.dot(frame.radial(uv.x).cross(axis)).signum();
    // Past a pole a sphere's meridian runs on at another `u`.
    let crosses = ball && (uv.y + rate * (far - t)).abs() > FRAC_PI_2 + tol::param(minor);
    (!crosses).then_some(Vec2::new(0.0, rate))
}

#[cfg(test)]
thread_local! {
    /// How many pcurves this thread has looked for with [`pcurve`].
    static PCURVES_SOUGHT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// How many pcurves this thread has looked for with [`pcurve`].
#[cfg(test)]
pub(super) fn pcurves_sought() -> usize {
    PCURVES_SOUGHT.with(std::cell::Cell::get)
}

/// Coedge `c`'s pcurve in its face's STEP surface parameters. An affine pcurve is a line and a
/// spline one its spline; on a plane a line or a spline is mapped exactly onto it, and a circle or
/// an ellipse turning the plane's way is that conic. A curve that is a parameter line of its
/// surface by its geometry ([`steady_rate`]) is the line it follows, from the coedge's own
/// parameters where it starts. Any other is a cubic through the coedge's own parameter-plane
/// points, at enough of them that the surface over it stays within half the tolerance of the
/// edge's curve. `None` where no such pcurve is found, or the surface's STEP form has other
/// parameters than the kernel's that no affine map gives.
pub(super) fn pcurve(b: &Brep, c: CoedgeId) -> Option<Curve2> {
    let co = b.coedge(c);
    let edge = b.edge(co.edge);
    let curve = edge.curve.as_ref()?;
    #[cfg(test)]
    PCURVES_SOUGHT.with(|n| n.set(n.get() + 1));
    let s = &b.face(b.coedge_face(c)).surface;
    let (k, h) = step_affine(s)?;
    let scaled = |p: Vec2| Vec2::new(p.x * k.x, p.y * k.y);
    // Adding a zero `h` would write a parameter of −0 as 0.
    let placed = |p: Vec2| {
        let q = scaled(p);
        if h == 0.0 { q } else { Vec2::new(q.x, q.y + h) }
    };
    if let PCurve::Affine { origin, dir } = &co.pcurve {
        return Some(Curve2::Line {
            origin: placed(*origin),
            dir: scaled(*dir),
        });
    }
    if let PCurve::Spline { uv } = &co.pcurve {
        return Some(Curve2::Spline {
            degree: uv.degree(),
            knots: uv.knots().to_vec(),
            ctrl: uv
                .control_points()
                .iter()
                .map(|p| placed(Vec2::new(p.x, p.y)))
                .collect(),
            weights: None,
        });
    }
    if let Surface::Plane(pl) = s {
        let local = |p: Point3| {
            let d = p - pl.frame.origin;
            Vec2::new(d.dot(pl.frame.x), d.dot(pl.frame.y))
        };
        let spline =
            |degree, knots: &[f64], ctrl: &[Point3], weights: Option<&[f64]>| Curve2::Spline {
                degree,
                knots: knots.to_vec(),
                ctrl: ctrl.iter().map(|&p| local(p)).collect(),
                weights: weights.map(<[f64]>::to_vec),
            };
        if let Some(turn) = turn_from(curve, edge.range) {
            return Some(spline(
                turn.degree,
                &turn.knots,
                &turn.ctrl,
                turn.weights.as_deref(),
            ));
        }
        match curve {
            Curve::Line(l) => {
                return Some(Curve2::Line {
                    origin: local(l.origin),
                    dir: Vec2::new(l.dir.dot(pl.frame.x), l.dir.dot(pl.frame.y)),
                });
            }
            Curve::BSpline(sp) => {
                return Some(spline(sp.degree(), sp.knots(), sp.control_points(), None));
            }
            Curve::Intersection(ic) => {
                let sp = &ic.approx;
                return Some(spline(sp.degree(), sp.knots(), sp.control_points(), None));
            }
            Curve::Nurbs(n) => {
                return Some(spline(
                    n.degree(),
                    n.knots(),
                    n.control_points(),
                    n.weights(),
                ));
            }
            Curve::Circle(_) | Curve::Ellipse(_) => {
                if let Some(c2) = conic_on_plane(pl, curve) {
                    return Some(c2);
                }
            }
        }
    }
    let (t0, t1) = edge.range;
    // Sampled the way the coedge runs, so periodic parameters continue from its own start.
    let sampled = |ts: &[f64]| {
        let mut run = ts.to_vec();
        if co.reversed {
            run.reverse();
        }
        let mut uvs = b.coedge_uvs(c, &run);
        if co.reversed {
            uvs.reverse();
        }
        uvs
    };
    if matches!(curve, Curve::Line(_) | Curve::Circle(_)) && !matches!(s, Surface::Plane(_)) {
        let ends = sampled(&[t0, t1]);
        let (from, far) = if co.reversed {
            ((t1, ends[1]), t0)
        } else {
            ((t0, ends[0]), t1)
        };
        if let Some(dir) = steady_rate(s, curve, from, far) {
            return Some(Curve2::Line {
                origin: placed(from.1 - dir * from.0),
                dir: scaled(dir),
            });
        }
    }
    let off = |t: f64, uv: Vec2| s.eval(uv.x, uv.y).dist(curve.eval(t));
    let between = |uvs: &[Vec2]| {
        let start = if co.reversed { uvs.last() } else { uvs.first() };
        let put = b.uv_between(c, *start?)?;
        Some(move |[a, z]: [UvAt; 2], t| put(if co.reversed { [z, a] } else { [a, z] }, t))
    };
    let fit = fitted((t0, t1), sampled, between, off)?;
    Some(Curve2::Spline {
        degree: fit.degree(),
        knots: fit.knots().to_vec(),
        ctrl: fit
            .control_points()
            .iter()
            .map(|p| placed(Vec2::new(p.x, p.y)))
            .collect(),
        weights: None,
    })
}

/// What puts no point between two others.
type NoPoint = fn([UvAt; 2], f64) -> Option<Vec2>;

/// A cubic over `(t0, t1)` through the parameter-plane points `sampled` gives at enough edge
/// parameters that `off`, how far the surface at a point of it lies from the edge's curve at its
/// parameter, stays within [`PCURVE_FIT`]. `None` past [`MAX_PCURVE_SAMPLES`]. A finer fit keeps the
/// points of the one before it and takes its new ones from what `between` gives for the first
/// points sampled: the point at a parameter between two others, from theirs. Once there is none,
/// every finer fit is sampled whole.
fn fitted<P: Fn([UvAt; 2], f64) -> Option<Vec2>>(
    (t0, t1): (f64, f64),
    sampled: impl Fn(&[f64]) -> Vec<Vec2>,
    between: impl Fn(&[Vec2]) -> Option<P>,
    off: impl Fn(f64, Vec2) -> f64,
) -> Option<BSpline> {
    let mut ts: Vec<f64> = (0..=8).map(|i| t0 + (t1 - t0) * i as f64 / 8.0).collect();
    let mut uvs = sampled(&ts);
    let mut put = between(&uvs);
    loop {
        let pts: Vec<Vec3> = uvs.iter().map(|uv| Vec3::new(uv.x, uv.y, 0.0)).collect();
        let fit = BSpline::interpolate_at(&pts, &ts).ok()?;
        let off = |t: f64| {
            let uv = fit.eval(t);
            off(t, Vec2::new(uv.x, uv.y))
        };
        // Points go in only where the fit strays, so the pcurve has about as many poles as the
        // curve needs there. Each span is read at seven points against 0.45 of the tolerance, so a
        // stray peaking between them still stays within half: read at three against half, one
        // reached 5.2e-8 on a lofted helical gear.
        let strays: Vec<bool> = (ts.windows(2))
            .map(|w| (1..8).any(|i| off(w[0] + (w[1] - w[0]) * i as f64 / 8.0) > PCURVE_FIT))
            .collect();
        let more = strays.iter().filter(|&&stray| stray).count();
        if more == 0 {
            return Some(fit);
        }
        if ts.len() + more > MAX_PCURVE_SAMPLES {
            return None;
        }
        let mut next = Vec::with_capacity(ts.len() + more);
        let mut points = Vec::with_capacity(ts.len() + more);
        for ((w, uv), stray) in ts.windows(2).zip(uvs.windows(2)).zip(strays) {
            next.push(w[0]);
            points.push(uv[0]);
            if stray {
                let mid = 0.5 * (w[0] + w[1]);
                next.push(mid);
                let ends = [(w[0], uv[0]), (w[1], uv[1])];
                match put.as_ref().and_then(|put| put(ends, mid)) {
                    Some(uv) => points.push(uv),
                    None => put = None,
                }
            }
        }
        next.push(t1);
        points.extend(uvs.last());
        ts = next;
        uvs = if put.is_some() { points } else { sampled(&ts) };
    }
}

/// The two rails of a ruled surface as B-splines with one knot vector and one set of weights, on
/// `u ∈ [0, 1]`, so the B-spline surface between them is the ruled surface itself. That holds for
/// two polynomial curves, and for two conics over equal angles; other pairs have no such form.
fn ruled_rails(r: &Ruled) -> Result<(Spline, Spline)> {
    let conic = |c: &Curve| matches!(c, Curve::Circle(_) | Curve::Ellipse(_));
    let span = |x: (f64, f64)| x.1 - x.0;
    if conic(&r.a) && conic(&r.b) && (span(r.a_range) - span(r.b_range)).abs() <= 1e-12 {
        return Ok((conic_spline(&r.a, r.a_range), conic_spline(&r.b, r.b_range)));
    }
    let (Some(da), Some(db)) = (poly_degree(&r.a), poly_degree(&r.b)) else {
        return Err(Error::Unsupported(format!(
            "STEP: a ruled surface between {} and {} has no exact B-spline form",
            r.a.a_kind(),
            r.b.a_kind()
        )));
    };
    let q = da.max(db);
    let to_s = |c: &Curve, rg: (f64, f64)| -> Vec<f64> {
        c.breakpoints(rg.0.min(rg.1), rg.0.max(rg.1))
            .into_iter()
            .map(|t| (t - rg.0) / (rg.1 - rg.0))
            .collect()
    };
    let mut cuts = vec![0.0, 1.0];
    cuts.extend(to_s(&r.a, r.a_range));
    cuts.extend(to_s(&r.b, r.b_range));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-14);
    Ok((
        bezier_chain(&r.a, r.a_range, &cuts, q)?,
        bezier_chain(&r.b, r.b_range, &cuts, q)?,
    ))
}

fn poly_degree(c: &Curve) -> Option<usize> {
    match c {
        Curve::Line(_) => Some(1),
        Curve::BSpline(b) => Some(b.degree()),
        Curve::Intersection(i) => Some(i.approx.degree()),
        Curve::Nurbs(n) if n.weights().is_none() => Some(n.degree()),
        _ => None,
    }
}

fn bernstein(n: usize, i: usize, s: f64) -> f64 {
    let mut c = 1.0;
    for k in 0..i {
        c = c * (n - k) as f64 / (k + 1) as f64;
    }
    c * s.powi(i as i32) * (1.0 - s).powi((n - i) as i32)
}

/// The curve over `rg`, mapped to [0, 1] and cut at `cuts`, as one Bézier of degree `q` per piece:
/// each piece is a polynomial of degree at most `q`, so interpolating it at `q + 1` points is
/// exact.
fn bezier_chain(c: &Curve, rg: (f64, f64), cuts: &[f64], q: usize) -> Result<Spline> {
    let mut knots = vec![0.0; q + 1];
    let mut ctrl: Vec<Point3> = Vec::new();
    for (k, w) in cuts.windows(2).enumerate() {
        let n = q + 1;
        let mut a = vec![0.0; n * n];
        let mut rhs = Vec::with_capacity(3 * n);
        for i in 0..n {
            let s = i as f64 / q as f64;
            for j in 0..n {
                a[i * n + j] = bernstein(q, j, s);
            }
            let t = rg.0 + (w[0] + (w[1] - w[0]) * s) * (rg.1 - rg.0);
            rhs.extend(c.eval(t).to_array());
        }
        let x = solve_dense(a, rhs, n, 3)?;
        let pts: Vec<Point3> = x.chunks(3).map(|p| Vec3::new(p[0], p[1], p[2])).collect();
        ctrl.extend_from_slice(if k == 0 { &pts } else { &pts[1..] });
        if k + 2 < cuts.len() {
            knots.extend(std::iter::repeat_n(w[1], q));
        }
    }
    knots.extend(std::iter::repeat_n(1.0, q + 1));
    Ok(Spline {
        degree: q,
        knots,
        ctrl,
        weights: None,
    })
}

/// A circle or ellipse over `rg` as rational quadratic arcs of at most a quarter turn each, on
/// [0, 1]. Two conics over equal angles share the knots and the weights.
fn conic_spline(c: &Curve, rg: (f64, f64)) -> Spline {
    let (frame, a, b) = match c {
        Curve::Circle(ci) => (ci.frame, ci.radius, ci.radius),
        Curve::Ellipse(e) => (e.frame, e.major, e.minor),
        _ => unreachable!("conic_spline takes conics"),
    };
    let at = |t: f64, scale: f64| {
        frame.origin + frame.x * (a * t.cos() * scale) + frame.y * (b * t.sin() * scale)
    };
    let span = rg.1 - rg.0;
    let n = (span.abs() / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
    let d = span / n as f64;
    let wm = (d * 0.5).cos();
    let mut knots = vec![0.0; 3];
    let mut ctrl = vec![at(rg.0, 1.0)];
    let mut weights = vec![1.0];
    for k in 0..n {
        let t0 = rg.0 + d * k as f64;
        ctrl.push(at(t0 + 0.5 * d, 1.0 / wm));
        ctrl.push(at(t0 + d, 1.0));
        weights.extend([wm, 1.0]);
        if k + 1 < n {
            knots.extend([(k + 1) as f64 / n as f64; 2]);
        }
    }
    knots.extend([1.0; 3]);
    Spline {
        degree: 2,
        knots,
        ctrl,
        weights: Some(weights),
    }
}

/// What every product of one file shares.
struct Shared {
    app: usize,
    pc: usize,
}

impl Writer {
    fn shared(&mut self) -> Shared {
        let app =
            self.add("APPLICATION_CONTEXT('core data for automotive mechanical design processes')");
        self.add(format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,\
             #{app})"
        ));
        let pc = self.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
        Shared { app, pc }
    }

    /// A product named `n` (already encoded): its definition and that definition's shape.
    fn product(&mut self, sh: &Shared, n: &str) -> (usize, usize) {
        let (app, pc) = (sh.app, sh.pc);
        let prod = self.add(format!("PRODUCT({n},{n},'',(#{pc}))"));
        self.add(format!(
            "PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#{prod}))"
        ));
        let pdf = self.add(format!("PRODUCT_DEFINITION_FORMATION('','',#{prod})"));
        let pdc = self.add(format!(
            "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
        ));
        let pd = self.add(format!("PRODUCT_DEFINITION('design','',#{pdf},#{pdc})"));
        let pds = self.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        (pd, pds)
    }

    /// A context in millimetres and radians whose geometry meets to `widest`.
    fn context(&mut self, widest: f64) -> usize {
        let mm = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let sr = self.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let why = if widest > crate::tol::LINEAR {
            "the widest local tolerance of the imported geometry"
        } else {
            "the kernel linear tolerance"
        };
        let unc = self.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({}),#{mm},'distance_accuracy_value',\
             '{why}')",
            real(widest)
        ));
        self.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc})) \
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr})) REPRESENTATION_CONTEXT('','3D'))"
        ))
    }

    /// Every solid of `b` as the shape of the product whose definition shape is `pds`, or where `b`
    /// is sheets, every sheet as a shell of one surface model, drawn in `colour` where one is
    /// given. Returns the representation and the faces in written order.
    fn body(
        &mut self,
        b: &Brep,
        n: &str,
        pds: usize,
        colour: Option<[f64; 3]>,
    ) -> Result<(usize, Vec<FaceId>)> {
        // A face over more than a turn of its surface is written as pieces within one each, which
        // count as the face they are cut from.
        let cut = super::turns::within_turns(b);
        let (b, pieces_of) = match &cut {
            Some((pieces, of)) => (pieces, Some(of)),
            None => (b, None),
        };
        // Ids are one arena's: another part's vertices, edges and faces are other things.
        self.vertices.clear();
        self.edges.clear();
        self.fans.clear();
        self.surfaces.clear();
        self.forms.clear();
        self.faces.clear();
        // Other systems read one uncertainty for the whole part: where imported geometry meets
        // only to local tolerances, the widest of them, so that they accept its edges as the
        // kernel does.
        let (vs, es) = b.tolerant();
        let widest = vs
            .iter()
            .map(|x| x.1)
            .chain(es.iter().map(|x| x.1))
            .fold(crate::tol::LINEAR, f64::max);
        let ctx = self.context(widest);
        for (v, fans) in crate::check::fans_at_vertices(b) {
            for (k, fan) in whole_fans(b, v, fans).into_iter().enumerate() {
                self.fans.extend(fan.into_iter().map(|c| (c, k)));
            }
        }
        let origin = self.placement(&Frame::WORLD)?;
        let mut items = vec![origin];
        let sheets = b.shell_ids().next().is_some() && b.solid_ids().next().is_none();
        let kind = if sheets {
            let mut shells = Vec::new();
            for sh in b.shell_ids() {
                shells.push(self.sheet(b, sh)?);
            }
            items.push(self.add(format!("SHELL_BASED_SURFACE_MODEL('',{})", refs(&shells))));
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
        } else {
            for s in b.solid_ids() {
                items.extend(self.solid(b, s)?);
            }
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        };
        let rep = self.add(format!("{kind}({n},{},#{ctx})", refs(&items)));
        self.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{rep})"));
        if let Some(c) = colour {
            let rgb = self.add(format!(
                "COLOUR_RGB('',{},{},{})",
                real(c[0]),
                real(c[1]),
                real(c[2])
            ));
            let fill = self.add(format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
            let area = self.add(format!("FILL_AREA_STYLE('',(#{fill}))"));
            let fills = self.add(format!("SURFACE_STYLE_FILL_AREA(#{area})"));
            let side = self.add(format!("SURFACE_SIDE_STYLE('',(#{fills}))"));
            let usage = self.add(format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
            let style = self.add(format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            let styled: Vec<usize> = items[1..]
                .iter()
                .map(|item| self.add(format!("STYLED_ITEM('',(#{style}),#{item})")))
                .collect();
            self.add(format!(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',{},#{ctx})",
                refs(&styled)
            ));
        }
        let faces = std::mem::take(&mut self.faces);
        let faces = match pieces_of {
            Some(of) => faces.into_iter().map(|f| of[f.index()]).collect(),
            None => faces,
        };
        Ok((rep, faces))
    }

    fn finish(self, n: &str) -> String {
        let mut text = String::from("ISO-10303-21;\nHEADER;\n");
        text += "FILE_DESCRIPTION(('springrep solid'),'2;1');\n";
        let _ = writeln!(
            text,
            "FILE_NAME({n},'',(''),(''),'',{},'');",
            encode_string(WRITER)
        );
        text += "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n";
        text += &self.out;
        text += "ENDSEC;\nEND-ISO-10303-21;\n";
        text
    }
}

/// [`crate::step::write`], under `ctx`. It reports [`Stage::Writing`], counting faces.
pub fn write(ctx: &Ctx, b: &Brep, name: &str) -> Result<String> {
    write_with(ctx, b, name, &WriteOptions::default())
}

/// [`crate::step::write_with`], under `ctx`. It reports [`Stage::Writing`], counting faces.
pub fn write_with(ctx: &Ctx, b: &Brep, name: &str, options: &WriteOptions) -> Result<String> {
    ctx.finish(faces_with(ctx, b, name, options).map(|(text, _)| text))
}

/// [`crate::step::write_faces`], under `ctx`. It reports [`Stage::Writing`], counting faces.
pub fn write_faces(ctx: &Ctx, b: &Brep, name: &str) -> Result<(String, Vec<FaceId>)> {
    ctx.finish(faces_with(ctx, b, name, &WriteOptions::default()))
}

/// Refuses an arena of solids and sheets: one part is written as solids or as a surface model.
fn refuse_sheets_beside_solids(b: &Brep, name: &str) -> Result<()> {
    if b.solid_ids().next().is_none() {
        return Ok(());
    }
    if let Some(sheet) = b.shell_ids().find(|&sh| b.shell(sh).solid.is_none()) {
        return Err(Error::Unsupported(format!(
            "STEP: shell {} of {name:?} is a sheet beside solids, and a part is written as its \
             solids or as its sheets",
            sheet.index()
        )));
    }
    Ok(())
}

pub(super) fn faces_with(
    ctx: &Ctx,
    b: &Brep,
    name: &str,
    options: &WriteOptions,
) -> Result<(String, Vec<FaceId>)> {
    ctx.poll()?;
    refuse_sheets_beside_solids(b, name)?;
    let mut w = Writer::with(options);
    ctx.enter(Stage::Writing, Some(b.face_count()));
    w.ctx = ctx.clone();
    let n = encode_string(name);
    let shared = w.shared();
    let (_, pds) = w.product(&shared, &n);
    let (_, faces) = w.body(b, &n, pds, None)?;
    Ok((w.finish(&n), faces))
}

/// One part of an assembly file: every solid of `brep`, or every sheet of a `brep` of sheets,
/// written once however often it is placed.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Part<'a> {
    pub name: &'a str,
    pub brep: &'a Brep,
    /// The colour its surfaces are drawn in, red, green and blue in 0 to 1.
    pub colour: Option<[f64; 3]>,
}

impl<'a> Part<'a> {
    pub const fn new(name: &'a str, brep: &'a Brep, colour: Option<[f64; 3]>) -> Part<'a> {
        Part { name, brep, colour }
    }
}

/// One use of a part in an assembly file: `parts[part]` moved by `at`.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Instance<'a> {
    pub name: &'a str,
    pub part: usize,
    pub at: Transform,
}

impl<'a> Instance<'a> {
    pub const fn new(name: &'a str, part: usize, at: Transform) -> Instance<'a> {
        Instance { name, part, at }
    }
}

/// [`crate::step::write_assembly`], under `ctx`. It reports [`Stage::Writing`], counting the faces
/// of its parts, each written once however often it is placed.
pub fn write_assembly(
    ctx: &Ctx,
    name: &str,
    parts: &[Part],
    instances: &[Instance],
) -> Result<String> {
    write_assembly_with(ctx, name, parts, instances, &WriteOptions::default())
}

/// [`crate::step::write_assembly_with`], under `ctx`. It reports [`Stage::Writing`], counting the
/// faces of its parts, each written once however often it is placed.
pub fn write_assembly_with(
    ctx: &Ctx,
    name: &str,
    parts: &[Part],
    instances: &[Instance],
    options: &WriteOptions,
) -> Result<String> {
    ctx.finish(assembly(ctx, name, parts, instances, options))
}

/// [`write_assembly_with`], leaving `ctx` at its last stage rather than done.
pub(super) fn assembly(
    ctx: &Ctx,
    name: &str,
    parts: &[Part],
    instances: &[Instance],
    options: &WriteOptions,
) -> Result<String> {
    ctx.poll()?;
    if let Some(i) = instances.iter().find(|i| i.part >= parts.len()) {
        return Err(Error::InvalidInput(format!(
            "STEP: instance {:?} uses part {} of {}",
            i.name,
            i.part,
            parts.len()
        )));
    }
    for part in parts {
        refuse_sheets_beside_solids(part.brep, part.name)?;
    }
    let mut w = Writer::with(options);
    ctx.enter(
        Stage::Writing,
        Some(parts.iter().map(|p| p.brep.face_count()).sum()),
    );
    w.ctx = ctx.clone();
    let n = encode_string(name);
    let shared = w.shared();
    let (root, root_shape) = w.product(&shared, &n);
    let mut made = Vec::with_capacity(parts.len());
    for part in parts {
        let pn = encode_string(part.name);
        let (pd, pds) = w.product(&shared, &pn);
        let (rep, _) = w.body(part.brep, &pn, pds, part.colour)?;
        made.push((pd, rep));
    }
    let ctx = w.context(crate::tol::LINEAR);
    let origin = w.placement(&Frame::WORLD)?;
    let mut places = Vec::with_capacity(instances.len());
    for i in instances {
        let r = &i.at.r;
        let column = |j: usize| Vec3::new(r[0][j], r[1][j], r[2][j]);
        places.push(w.placement(&Frame {
            origin: i.at.t,
            x: column(0),
            y: column(1),
            z: column(2),
        })?);
    }
    let mut items = vec![origin];
    items.extend(&places);
    let rep = w.add(format!("SHAPE_REPRESENTATION({n},{},#{ctx})", refs(&items)));
    w.add(format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{root_shape},#{rep})"
    ));
    for (k, (i, place)) in instances.iter().zip(places).enumerate() {
        let (pd, part_rep) = made[i.part];
        let used = w.add(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{}',{},'',#{root},#{pd},$)",
            k + 1,
            encode_string(i.name)
        ));
        let shape = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{used})"));
        let moved = w.add(format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{origin},#{place})"
        ));
        let relation = w.add(format!(
            "(REPRESENTATION_RELATIONSHIP('','',#{part_rep},#{rep}) \
             REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{moved}) \
             SHAPE_REPRESENTATION_RELATIONSHIP())"
        ));
        w.add(format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{shape})"
        ));
    }
    Ok(w.finish(&n))
}

/// The STEP form of a cone, whose semi-angle must lie in `[0, π/2)` and whose radius must be at
/// least zero, and whether that form's natural normal is opposite to `c`'s. A cone narrowing along
/// its axis is written about the reversed axis, which keeps its normal; one whose half angle is past
/// a right angle (opening against its axis) is the same point set as its supplement about the
/// reversed axis, whose normal is the opposite. A cone whose frame stands past its apex, where its
/// radius is negative, is placed at the apex.
pub(super) fn step_cone(c: &Cone) -> Result<(Cone, bool)> {
    let a = c.half_angle;
    let reversed = Frame {
        origin: c.frame.origin,
        x: c.frame.x,
        y: -c.frame.y,
        z: -c.frame.z,
    };
    let quarter = FRAC_PI_2;
    let (mut frame, angle, flips) = if (0.0..quarter).contains(&a) {
        (c.frame, a, false)
    } else if (-quarter..0.0).contains(&a) {
        (reversed, -a, false)
    } else if a > quarter && a <= PI {
        (reversed, PI - a, true)
    } else if (-PI..-quarter).contains(&a) {
        (c.frame, a + PI, true)
    } else {
        return Err(Error::InvalidInput(format!(
            "STEP: a cone's half angle {a} has no STEP form"
        )));
    };
    let mut radius = c.radius;
    if radius < 0.0 {
        let apex = -radius / angle.tan();
        if !apex.is_finite() {
            return Err(Error::Unsupported(format!(
                "STEP: a cone of radius {radius} and half angle {a} has no apex to place it at"
            )));
        }
        frame.origin += frame.z * apex;
        radius = 0.0;
    }
    let cone = Cone {
        frame,
        radius,
        half_angle: angle,
    };
    Ok((cone, flips))
}

#[cfg(test)]
mod tests {
    use super::*;

    // A finer fit is sampled whole once a point is refused it, so no other is asked for.
    #[test]
    fn a_fit_refused_a_point_asks_for_no_more() {
        let on = |t: f64| Vec2::new(t, (6.0 * t).sin());
        let (sampled, asked) = (std::cell::Cell::new(0), std::cell::Cell::new(0));
        let whole = |ts: &[f64]| {
            sampled.set(sampled.get() + 1);
            ts.iter().map(|&t| on(t)).collect()
        };
        let refuse = |_: &[Vec2]| {
            Some(|_, _| {
                asked.set(asked.get() + 1);
                None
            })
        };
        fitted((0.0, 1.0), whole, refuse, |t, uv| uv.dist(on(t))).unwrap();
        assert!(sampled.get() > 2, "{sampled:?}");
        assert_eq!(asked.get(), 1);
    }

    // A fit that never comes near enough takes no points for the round past the most it may have.
    #[test]
    fn a_fit_given_up_takes_no_points_it_does_not_use() {
        let asked = std::cell::Cell::new(9);
        let on = |t: f64| Vec2::new(t, t);
        let put = |_: &[Vec2]| {
            Some(|_, t| {
                asked.set(asked.get() + 1);
                Some(on(t))
            })
        };
        let whole = |ts: &[f64]| ts.iter().map(|&t| on(t)).collect();
        assert!(fitted((0.0, 1.0), whole, put, |_, _| 1.0).is_none());
        assert!(asked.get() <= MAX_PCURVE_SAMPLES, "{asked:?}");
    }

    #[test]
    fn reals_are_step_reals() {
        assert_eq!(real(25.0), "25.0");
        assert_eq!(real(1e-7), "1.E-7");
        assert_eq!(real(-1.5e20), "-1.5E20");
        assert_eq!(real(0.1), "0.1");
        for x in [1e-7, -3.25, 1.0 / 3.0, 6.02e23] {
            let s = real(x);
            assert_eq!(s.parse::<f64>().unwrap(), x);
        }
        assert_eq!(
            reals([-0.0, 2.0, 1e16, -1.25e-7]),
            "(-0.0,2.0,1.E16,-1.25E-7)"
        );
        assert_eq!(reals([]), "()");
        assert_eq!(refs(&[1, 20]), "(#1,#20)");
        assert_eq!(ints(&[4.0, 1.0]), "(4,1)");
    }

    #[test]
    fn an_edge_that_goes_round_its_curve_more_than_once_is_refused() {
        let ring: Vec<Vec3> = (0..6)
            .map(|i| {
                let a = std::f64::consts::TAU * i as f64 / 6.0;
                Vec3::new(4.0 * a.cos(), 4.0 * a.sin(), 0.0)
            })
            .collect();
        let curve = Curve::BSpline(BSpline::periodic_uniform(3, &ring).unwrap());
        assert_eq!(curve.period(), Some(6.0));
        assert!(goes_round_once(&curve, (2.5, 8.5)).is_ok());
        assert!(matches!(
            goes_round_once(&curve, (2.5, 8.6)),
            Err(Error::InvalidInput(_))
        ));
    }

    /// A rational patch, quadratic along `u` and linear along `v`, its net moved by `off`.
    fn patch(off: Vec3) -> (Vec<Point3>, Vec<f64>) {
        let net: Vec<Point3> = [
            (0.0, 0.0, 0.0),
            (0.0, 3.0, 1.0),
            (2.0, 0.0, 2.0),
            (2.0, 3.0, 2.5),
            (4.0, 0.0, 0.0),
            (4.0, 3.0, -1.0),
        ]
        .iter()
        .map(|&(x, y, z)| Vec3::new(x, y, z) + off)
        .collect();
        (net, vec![1.0, 1.0, 0.6, 0.8, 1.0, 1.0])
    }

    #[test]
    fn rows_scaled_apart_move_their_surface_by_no_more_than_the_bound() {
        // The patch's two rows along `u` (each fixed `v`) scaled by 1 and 1.25: the surface's true
        // move, read at many points, is within the bound, and the bound is the same 10 m away.
        let surface = |net: &[Point3], w: Vec<f64>| {
            let knots = (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]);
            crate::geom::NurbsSurface::new((2, 1), knots, (3, 2), net.to_vec(), Some(w)).unwrap()
        };
        let scales = [1.0, 1.25];
        let (net, w) = patch(Vec3::ZERO);
        let scaled: Vec<f64> = w
            .iter()
            .enumerate()
            .map(|(k, x)| x * scales[k % 2])
            .collect();
        let (s, t) = (surface(&net, w), surface(&net, scaled));
        let mut moved = 0.0f64;
        for i in 0..=20 {
            for j in 0..=20 {
                let (u, v) = (i as f64 / 20.0, j as f64 / 20.0);
                moved = moved.max(s.eval(u, v).dist(t.eval(u, v)));
            }
        }
        let bound = scaled_rows_move(&net, (3, 2), (2, 1), &scales);
        assert!(moved > 0.0 && moved <= bound, "{moved} vs {bound}");
        let far = scaled_rows_move(&patch(Vec3::new(1e4, -1e4, 1e4)).0, (3, 2), (2, 1), &scales);
        assert!((far - bound).abs() <= 1e-9 * bound);
        // Scales that agree but for rounding move it by far less than the budget.
        let rounding = scaled_rows_move(&net, (3, 2), (2, 1), &[1.0, 1.0 + 4.0 * f64::EPSILON]);
        assert!(rounding < 1e-3 * tol::LINEAR);
        assert_eq!(scaled_rows_move(&net, (3, 2), (2, 1), &[0.7, 0.7]), 0.0);
    }

    /// The largest distance between `n` and its turn from `start`, read at the same parameters
    /// over the turn: the turn keeps the surface's own parameters there.
    fn turned_gap(n: &crate::geom::NurbsSurface, start: [Option<f64>; 2]) -> f64 {
        let Some(Rebased::Nurbs {
            degrees,
            knots,
            counts,
            ctrl,
            weights,
        }) = turned_net(n, start)
        else {
            panic!("no turn from {start:?}");
        };
        let (du, dv) = n.domain();
        let t = crate::geom::NurbsSurface::new(degrees, knots, counts, ctrl, weights).unwrap();
        let (got_u, got_v) = t.domain();
        let want_u = start[0].map_or(du, |s| (s, s + (du.1 - du.0)));
        let want_v = start[1].map_or(dv, |s| (s, s + (dv.1 - dv.0)));
        assert!((got_u.0 - want_u.0).abs() < 1e-9 && (got_u.1 - want_u.1).abs() < 1e-9);
        assert!((got_v.0 - want_v.0).abs() < 1e-9 && (got_v.1 - want_v.1).abs() < 1e-9);
        let mut worst = 0.0f64;
        for i in 0..=40 {
            for j in 0..=40 {
                let u = got_u.0 + (got_u.1 - got_u.0) * i as f64 / 40.0;
                let v = got_v.0 + (got_v.1 - got_v.0) * j as f64 / 40.0;
                worst = worst.max(t.eval(u, v).dist(n.eval(u, v)));
            }
        }
        worst
    }

    #[test]
    fn a_net_closed_both_ways_is_turned_either_way_from_anywhere() {
        // A cubic net on even knots round a torus, its first three rows and columns again at the
        // end, closed along `u` and along `v`: turned from points on knots, beside them, between
        // them and whole periods away, it is the surface at the same parameters.
        let (nu, nv) = (8usize, 6usize);
        let mut ctrl = Vec::new();
        for i in 0..nu + 3 {
            for j in 0..nv + 3 {
                let a = std::f64::consts::TAU * (i % nu) as f64 / nu as f64;
                let c = std::f64::consts::TAU * (j % nv) as f64 / nv as f64;
                let r = 10.0 + 3.0 * c.cos() + 0.7 * (2.0 * a).cos();
                ctrl.push(Vec3::new(r * a.cos(), r * a.sin(), 3.0 * c.sin()));
            }
        }
        let ku: Vec<f64> = (0..nu + 7).map(|i| i as f64).collect();
        let kv: Vec<f64> = (0..nv + 7).map(|i| i as f64).collect();
        let n =
            crate::geom::NurbsSurface::new((3, 3), (ku, kv), (nu + 3, nv + 3), ctrl, None).unwrap();
        assert_eq!((n.u_period(), n.v_period()), (Some(8.0), Some(6.0)));
        for start in [
            [Some(5.3), Some(7.9)],
            [Some(3.0), None],
            [None, Some(8.999999)],
            [Some(10.9999999999999), Some(3.0000000000001)],
            [Some(-2.5), Some(20.25)],
            [Some(7.0 + 1e-11), Some(6.0 - 1e-11)],
        ] {
            let gap = turned_gap(&n, start);
            assert!(gap < 1e-9, "{start:?}: {gap}");
        }
    }

    #[test]
    fn a_rational_tube_whose_ends_meet_at_other_weights_is_turned() {
        // A tube whose sections are the unit circle scaled, the last quarter run at another rate
        // so the circle ends on weight 4, and each row's weights scaled again along the tube.
        let (w, l) = (std::f64::consts::FRAC_1_SQRT_2, 2.0);
        let square = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let wu = [1.0, w, 1.0, w, 1.0, w, 1.0, w * l, l * l];
        let (mut ctrl, mut ws) = (Vec::new(), Vec::new());
        for i in 0..9 {
            for j in 0..3 {
                let r = 5.0 + 2.0 * (j as f64 - 1.0).powi(2);
                ctrl.push(Vec3::new(r * square[i].0, r * square[i].1, 4.0 * j as f64));
                ws.push(wu[i] * [1.0, 0.8, 1.3][j]);
            }
        }
        let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
        let kv = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let n = crate::geom::NurbsSurface::new((2, 2), (ku, kv), (9, 3), ctrl, Some(ws)).unwrap();
        assert_eq!(n.u_period(), Some(4.0));
        for start in [[Some(0.5), None], [Some(3.75), None], [Some(-1.5), None]] {
            let gap = turned_gap(&n, start);
            assert!(gap < 1e-12, "{start:?}: {gap}");
        }
    }
}
