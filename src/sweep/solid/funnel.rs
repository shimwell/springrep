//! The funnel of a face under a motion: the points `(u, v, τ)` of the face's surface where it
//! grazes the boundary of the swept solid. In the body's own frame a point `p(u, v)` with normal
//! `n(u, v)` moves at `ω(τ) × p + v(τ)`, so the funnel is the zero set of
//!
//! `f(u, v, τ) = ⟨n(u, v), v(τ)⟩ + ⟨p(u, v) × n(u, v), ω(τ)⟩`,
//!
//! six products of a function of the surface's parameters and one of the motion's (B. Adsul,
//! J. Machchhar and M. Sohoni, "Local and global analysis of parametric solid sweeps", CAGD
//! 31(6), 2014, sec. 3). It is a surface in the prism `D × [τ₀, τ₁]` wherever the gradient of
//! `f` stands clear of zero, whatever shape the grazing curve takes at one instant: a torus
//! grazing along a whole meridian at one instant gives an ordinary piece of it. For a generic
//! motion the gradient never vanishes on the funnel: an instant where the grazing curve changes
//! its topology is a point where the funnel's tangent plane holds the parameters' plane, not a
//! singular one.
//!
//! A parametrization's own singular points are not the funnel's, though. At a pole of a sphere's
//! latitude and longitude every `u` is the one point, so where that point grazes for a while,
//! as it does whenever the motion keeps the sphere's center moving square to its axis, the whole
//! pole line of the prism is in the zero set and crosses the true funnel. A sphere is therefore
//! searched in two stereographic charts, one from each pole, rational and regular everywhere
//! ([`Chart::Stereo`]), where `f` is `⟨ñ, W(τ)⟩` exactly, `ñ = (2x, 2y, ±(1 − x² − y²))` a
//! multiple of the normal and `W` the velocity of the center.
//!
//! [`solve`] covers the prism by boxes, as the subdivision solvers of G. Elber's group do
//! (J. Machchhar, D. Plakhotnik and G. Elber, "Precise algebraic-based swept volumes for
//! arbitrary free-form shaped tools towards multi-axis CNC machining verification", CAD 90, 2017;
//! Mizrahi and Elber, "Topologically guaranteed bivariate solutions of under-constrained
//! multivariate piecewise polynomial systems", CAD 58, 2015). A box is set aside where a bound
//! of `f` over it clears zero. It is kept as a [`Sheet`] where a bound of one partial derivative
//! clears zero: `f` is then monotone along that parameter in the box, so the funnel there is the
//! graph of a function of the other two, over the part of their rectangle where `f` changes sign
//! between the box's two faces. Any other box is halved. One smaller than the tolerance in space
//! is a place where the gradient may vanish, which no bound here decides, and the search refuses
//! there: a singular curve would take more boxes of that size than its length over the tolerance.
//!
//! The bounds are proved: interval arithmetic with outward rounding ([`iv`]) for the motion and
//! for analytic surfaces, whose normals are closed forms, and Bernstein forms for a rational
//! B-spline patch, `W·N'` and `X × N'` with `X/W` the patch and
//! `N' = W·X_u × X_v − W_u·X × X_v − W_v·X_u × X = W³·S_u × S_v`, whose control values bound them
//! (R. T. Farouki and V. T. Rajan, "Algorithms for polynomials in Bernstein form", CAGD 5, 1988).

pub(crate) mod iv;
#[cfg(test)]
pub(in crate::sweep::solid) mod tests;

use self::iv::{Ad, D, D2, D3, Iv, Iv3};
use super::motion::{Motion, translating};
use crate::{
    Error, Result,
    ctx::Ctx as Run,
    geom::{Curve, NurbsSurface, Surface, bernstein::Net},
    math::{Frame, Point3, Vec2, Vec3},
    tol,
};

/// The coordinates a box of the prism is in, besides `τ`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Chart {
    /// The surface's own `(u, v)`.
    Own,
    /// A sphere's stereographic chart about one pole: the point at `(x, y)` is the center plus
    /// the radius times `(2x, 2y, ±(1 − x² − y²)) / (1 + x² + y²)` in the sphere's frame, `−`
    /// for the chart about the pole at `−z`, `below`. Its origin is that pole, and the disc of
    /// radius 1 its hemisphere.
    Stereo { below: bool },
}

impl Chart {
    /// The surface's own parameters at the chart's `(x, y)`.
    pub(crate) fn uv(self, x: f64, y: f64) -> Vec2 {
        match self {
            Chart::Own => Vec2::new(x, y),
            Chart::Stereo { below } => {
                let s = 1.0 + x * x + y * y;
                let z = (1.0 - x * x - y * y) / s;
                let z = if below { -z } else { z };
                let u = if x == 0.0 && y == 0.0 {
                    0.0
                } else {
                    y.atan2(x).rem_euclid(std::f64::consts::TAU)
                };
                Vec2::new(u, z.clamp(-1.0, 1.0).asin())
            }
        }
    }
}

/// A box of the prism, in its chart, where the funnel is the graph of a function of two of the
/// coordinates: `f` is monotone along the third, `along` (0 for the first, 1 for the second, 2
/// for τ), rising with it where `rising`.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Sheet {
    pub chart: Chart,
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub along: usize,
    pub rising: bool,
    /// Whether, of a search that asks for it ([`Want::Steepest`]), `f` may be steepest along `along`
    /// somewhere in the box.
    pub steepest: bool,
}

impl Sheet {
    /// How far the point `p` of the chart and τ lies outside the box, by the coordinate it is
    /// furthest out in: zero in the box.
    pub(crate) fn beyond(&self, p: [f64; 3]) -> f64 {
        let nearest = |k: usize| p[k].clamp(self.lo[k], self.hi[k]);
        (0..3).fold(0.0, |most, k| (p[k] - nearest(k)).abs().max(most))
    }
}

/// The funnel of a face over a span of the motion, as boxes of the prism: every zero of `f` in
/// the prism lies in a [`Sheet`].
#[derive(Clone, Debug, Default)]
pub(crate) struct Funnel {
    pub sheets: Vec<Sheet>,
}

/// The grazing rate `f` at one point: the normal's part of the velocity there, on the scale of
/// the surface's own normal.
pub(crate) fn rate(surface: &Surface, motion: &Motion, u: f64, v: f64, tau: f64) -> f64 {
    let tw = motion.body_twist(tau);
    surface.normal(u, v).dot(tw.at(surface.eval(u, v)))
}

/// The grazing rate at the point `uv` of an extrusion or a spline, as [`rate`] gives it, and its
/// derivatives along `u`, `v` and `τ`, exact to rounding: from the surface's derivatives to the
/// second order and the twist `tw` with its rate ([`twist`] at the one instant). `None` for
/// another surface, and at a point where the surface's two tangents span no plane.
pub(crate) fn rate_d1(surface: &Surface, tw: &(D3, D3), uv: Vec2) -> Option<(f64, [f64; 3])> {
    let (g, grad, _) = Patch::at(surface, uv)?.rates(surface.eval(uv.x, uv.y), tw);
    Some((g.mid(), grad.map(Iv::mid)))
}

/// The funnel of `surface` over the parameter box `uv` while `motion` runs over `span`, with
/// `run` polled between boxes.
pub(crate) fn solve(
    run: &Run,
    surface: &Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Funnel> {
    search(run, surface, uv, motion, span, Want::Any)
}

/// Whether the motion's velocity over `span` has the bounds a search needs: not where it runs
/// along a path that is no open spline, or one whose tangent comes to rest or to `up`.
pub(crate) fn bounded(motion: &Motion, span: (f64, f64)) -> bool {
    twist(motion, D::var(span.0, span.1)).is_some()
}

/// The surface as a rational B-spline surface with its own parameters over `uv`, where it is an
/// extrusion of a spline curve: the curve's net along `u`, and along `v` the line of degree one
/// from `v₀` to `v₁`.
pub(crate) fn spline_form(surface: &Surface, uv: (Vec2, Vec2)) -> Option<NurbsSurface> {
    let Surface::Extrusion(e) = surface else {
        return None;
    };
    let (degree, knots, ctrl, weights): (usize, Vec<f64>, Vec<Point3>, Option<Vec<f64>>) =
        match &e.curve {
            Curve::Nurbs(n) => (
                n.degree(),
                n.knots().to_vec(),
                n.control_points().to_vec(),
                n.weights().map(<[f64]>::to_vec),
            ),
            Curve::BSpline(b) if !b.is_periodic() => (
                b.degree(),
                b.knots().to_vec(),
                b.control_points().to_vec(),
                None,
            ),
            _ => return None,
        };
    let (v0, v1) = (uv.0.y, uv.1.y);
    if v0 >= v1 {
        return None;
    }
    let n = ctrl.len();
    // Row-major along `u`, the `v` index running fastest.
    let net: Vec<Point3> = ctrl
        .iter()
        .flat_map(|&p| [p + e.dir * v0, p + e.dir * v1])
        .collect();
    let weights = weights.map(|w| w.iter().flat_map(|&x| [x, x]).collect());
    NurbsSurface::new(
        (degree, 1),
        (knots, vec![v0, v0, v1, v1]),
        (n, 2),
        net,
        weights,
    )
    .ok()
}

fn search(
    run: &Run,
    surface: &Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
    want: Want,
) -> Result<Funnel> {
    let mut search = Search::open(surface, uv, motion, span, want)?;
    loop {
        run.poll()?;
        if search.step()? {
            return Ok(search.out);
        }
    }
}

/// As [`solve`], with every sheet monotone along one parameter, `v` (1) or `u` (0): the funnel is
/// then the graph of that parameter over the other and τ. The graph is taken along whichever
/// parameter the search proves first: the two searches are run side by side, a box of each in
/// turn, so a face whose curves run nearly along one parameter, where a graph along it takes
/// boxes without end to prove or to refute, costs no more than twice the other graph. Where the
/// curves turn back along both, the reason the graph along `v` was lost.
///
/// With `v_first` a graph along `v` is taken wherever there is one: a graph along `u` proved
/// sooner is kept aside until the search along `v` ends, and taken only if that one is lost. A
/// caller that reads a graph along `v` in closed form asks for this.
pub(crate) fn solve_either(
    run: &Run,
    surface: &Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
    v_first: bool,
) -> Result<(usize, Funnel)> {
    let mut sides = [
        Some(Search::open(surface, uv, motion, span, Want::Along(1))?),
        Some(Search::open(surface, uv, motion, span, Want::Along(0))?),
    ];
    let mut lost: Option<String> = None;
    let mut aside: Option<Funnel> = None;
    loop {
        run.poll()?;
        for (side, along) in sides.iter_mut().zip([1, 0]) {
            let Some(search) = side else {
                continue;
            };
            match search.step() {
                Ok(true) if along == 0 && v_first => {
                    aside = Some(std::mem::take(&mut search.out));
                    *side = None;
                }
                Ok(true) => return Ok((along, std::mem::take(&mut search.out))),
                Ok(false) => {}
                Err(Error::Unsupported(why)) => {
                    lost.get_or_insert(why);
                    *side = None;
                }
                Err(e) => return Err(e),
            }
        }
        if sides[0].is_none()
            && let Some(funnel) = aside.take()
        {
            return Ok((0, funnel));
        }
        if sides.iter().all(Option::is_none) {
            return Err(Error::Unsupported(lost.unwrap_or_default()));
        }
    }
}

/// What is asked of a box before it is kept.
#[derive(Clone, Copy)]
enum Want {
    /// That one derivative clears zero, whichever does.
    Any,
    /// That the one along this parameter does.
    Along(usize),
    /// That every one does that may be the steepest somewhere in it, each taken times its share here
    /// ([`Charted::Steepest`]). The box is then kept once along each it is clear for.
    Steepest([f64; 3]),
}

/// How a face's funnel is read as graphs of one coordinate over the other two.
pub(crate) enum Charted {
    /// All of it along the one parameter, 0 for `u` or 1 for `v`.
    Along(usize, Funnel),
    /// Along each coordinate, `τ` too, where `f` is steepest along it, the three derivatives each taken
    /// times the prism's side that way ([`shares`]): each box is kept once along each that may be steepest
    /// somewhere in it, and beside those along any other it is monotone along ([`Sheet::steepest`]).
    Steepest(Funnel),
}

/// The sides of a face's prism, over its parameters and the motion's instants: what each of the rate's
/// slopes is taken times to tell which is the steepest.
pub(crate) fn shares(uv: (Vec2, Vec2), span: (f64, f64)) -> [f64; 3] {
    [uv.1.x - uv.0.x, uv.1.y - uv.0.y, span.1 - span.0]
}

/// The funnel of `surface` read as graphs: along one parameter where a search for that ends first, else
/// along whichever coordinate `f` is steepest in.
///
/// Where the funnel is a surface its gradient is not zero, so along one of the three `f` is steep: a box
/// is halved for the second only until the gradient turns little over it, and the boxes are as many
/// as the funnel's area over the square of how far it goes before it turns. No fold of the funnel over
/// two of the coordinates counts, nor does an instant at which the grazing curve is born, dies, parts
/// or joins, where `f_u` and `f_v` are zero together: by Morse's lemma it is there a maximum, a
/// minimum or a saddle of `τ` over the funnel (J. Milnor, "Morse Theory", 1963, sec. 2), a graph of `τ`
/// over the two parameters. A graph along one parameter needs boxes ever smaller toward a fold of it,
/// or near one, up to no end. So the three searches are run side by side, a box of each in turn, and
/// all are over once the last of them is: no more boxes are opened than three times what that one takes.
pub(crate) fn charted(
    run: &Run,
    surface: &Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Charted> {
    let share = shares(uv, span);
    let mut searches = [Want::Along(1), Want::Along(0), Want::Steepest(share)]
        .into_iter()
        .map(|want| Search::open(surface, uv, motion, span, want))
        .collect::<Result<Vec<_>>>()?;
    loop {
        run.poll()?;
        for k in 0..searches.len() {
            let search = &mut searches[k];
            match (search.step(), search.want) {
                (Ok(true), Want::Along(along)) => {
                    return Ok(Charted::Along(along, std::mem::take(&mut search.out)));
                }
                (Ok(true), _) => {
                    return Ok(Charted::Steepest(std::mem::take(&mut search.out)));
                }
                (Ok(false), _) => {}
                // No graph along the one parameter.
                (Err(Error::Unsupported(_)), Want::Along(_)) => {
                    searches.remove(k);
                    break;
                }
                (Err(e), _) => return Err(e),
            }
        }
    }
}

/// A search under way: the boxes still to open and the sheets found so far.
struct Search<'a> {
    surface: std::borrow::Cow<'a, Surface>,
    motion: &'a Motion,
    uv: (Vec2, Vec2),
    want: Want,
    stack: Vec<Cell>,
    out: Funnel,
    /// The motion's twists over each stretch of instants a box has had, by the stretch's ends.
    twists: crate::hash::HashMap<(u64, u64), Twists>,
}

/// The motion's twist over one stretch of instants, as a box's bounds read it: over the stretch,
/// and with its derivatives to the second order at the stretch's middle and over it. A box is
/// halved along the surface's parameters far more often than along the motion's, so many boxes
/// have one stretch, and the twist of a motion made of several is a large part of a box's cost.
#[derive(Clone, Copy)]
struct Twists {
    over: (D3, D3),
    mid2: ([D2; 3], [D2; 3]),
    over2: ([D2; 3], [D2; 3]),
}

impl Twists {
    fn of(motion: &Motion, lo: f64, hi: f64) -> Twists {
        let m = 0.5 * (lo + hi);
        Twists {
            over: twist(motion, D::var(lo, hi)).expect("checked in solve"),
            mid2: twist2(motion, D2::var(m, m)).expect("checked in solve"),
            over2: twist2(motion, D2::var(lo, hi)).expect("checked in solve"),
        }
    }
}

impl<'a> Search<'a> {
    fn open(
        surface: &'a Surface,
        uv: (Vec2, Vec2),
        motion: &'a Motion,
        span: (f64, f64),
        want: Want,
    ) -> Result<Search<'a>> {
        let (surface, stack) = cells(surface, uv, motion, span)?;
        Ok(Search {
            surface,
            motion,
            uv,
            want,
            stack,
            out: Funnel::default(),
            twists: Default::default(),
        })
    }

    /// Opens the next box: `true` once none is left and the funnel is whole.
    fn step(&mut self) -> Result<bool> {
        let Some(cell) = self.stack.pop() else {
            return Ok(true);
        };
        let (surface, motion, uv) = (&*self.surface, self.motion, self.uv);
        let stretch = (cell.lo[2].to_bits(), cell.hi[2].to_bits());
        let twists = *self
            .twists
            .entry(stretch)
            .or_insert_with(|| Twists::of(motion, cell.lo[2], cell.hi[2]));
        let b = cell.bounds(surface, motion, &twists);
        if !b.g.holds_zero() {
            return Ok(false);
        }
        let width = cell.width();
        let clear = |k: usize| !b.grad[k].holds_zero();
        let mut keep = |along: usize, steepest: bool| {
            self.out.sheets.push(Sheet {
                chart: cell.chart,
                lo: cell.lo,
                hi: cell.hi,
                along,
                rising: b.grad[along].lo > 0.0,
                steepest,
            })
        };
        // Whose bound is to be settled.
        let wanted = match self.want {
            Want::Along(k) if clear(k) => {
                keep(k, true);
                return Ok(false);
            }
            Want::Along(k) => k,
            Want::Any => {
                let least = |k: usize| b.grad[k].mig() * width[k];
                let best = (0..3).filter(|&k| clear(k));
                if let Some(k) = best.max_by(|&i, &j| least(i).total_cmp(&least(j))) {
                    keep(k, true);
                    return Ok(false);
                }
                (0..3)
                    .min_by(|&i, &j| b.span[i].total_cmp(&b.span[j]))
                    .unwrap_or(2)
            }
            Want::Steepest(share) => {
                let most = |k: usize| b.grad[k].mag() * share[k];
                let least = (0..3).map(|k| b.grad[k].mig() * share[k]);
                let least = least.fold(0.0, f64::max);
                let may = |k: usize| most(k) >= least;
                let open = (0..3).filter(|&k| may(k) && !clear(k));
                match open.max_by(|&i, &j| most(i).total_cmp(&most(j))) {
                    Some(k) => k,
                    None => {
                        (0..3).filter(|&k| clear(k)).for_each(|k| keep(k, may(k)));
                        return Ok(false);
                    }
                }
            }
        };
        // Halve along τ where its span is what keeps the wanted derivative's bound from
        // settling, for halving the patch does not tighten that part; else the longest way.
        let k = if b.span[wanted] > 0.5 {
            2
        } else {
            (0..3)
                .max_by(|&i, &j| b.size[i].total_cmp(&b.size[j]))
                .unwrap_or(2)
        };
        if b.size[k] < tol::LINEAR {
            let m = cell.mid();
            let at = cell.chart.uv(m[0], m[1]);
            return Err(Error::Unsupported(format!(
                "a funnel that may be singular at ({:.6}, {:.6}) at {:.6} of the motion",
                at.x, at.y, m[2]
            )));
        }
        for half in cell.halves(k) {
            let own = half.chart == Chart::Own;
            if own && k < 2 && (half.hi[k] <= uv_lo(uv, k) || half.lo[k] >= uv_hi(uv, k)) {
                continue;
            }
            self.stack.push(half);
        }
        Ok(false)
    }
}

/// The surface a search runs on, a spline's extrusion in its spline form, and the boxes it
/// starts from.
fn cells<'a>(
    surface: &'a Surface,
    uv: (Vec2, Vec2),
    motion: &Motion,
    span: (f64, f64),
) -> Result<(std::borrow::Cow<'a, Surface>, Vec<Cell>)> {
    use std::borrow::Cow;
    if twist(motion, D::var(span.0, span.1)).is_none() {
        return Err(Error::Unsupported(
            "a funnel of a motion along a path, whose velocity has no bound here".into(),
        ));
    }
    let surface: Cow<'a, Surface> = match spline_form(surface, uv) {
        Some(s) => Cow::Owned(Surface::Nurbs(Box::new(s))),
        None => Cow::Borrowed(surface),
    };
    let stack: Vec<Cell> = match &*surface {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_) => {
            vec![Cell {
                chart: Chart::Own,
                lo: [uv.0.x, uv.0.y, span.0],
                hi: [uv.1.x, uv.1.y, span.1],
                nets: None,
            }]
        }
        // Each chart's square holds its hemisphere, the disc of radius 1, and some of the other.
        Surface::Sphere(_) => [false, true]
            .map(|below| Cell {
                chart: Chart::Stereo { below },
                lo: [-1.0, -1.0, span.0],
                hi: [1.0, 1.0, span.1],
                nets: None,
            })
            .into(),
        Surface::Nurbs(ns) => {
            let mut cells = Vec::new();
            for bz in ns.beziers() {
                if bz.hi.x <= uv.0.x || bz.lo.x >= uv.1.x || bz.hi.y <= uv.0.y || bz.lo.y >= uv.1.y
                {
                    continue;
                }
                let Some(nets) = Nets::of(bz) else {
                    return Err(Error::Unsupported(
                        "a funnel of a spline face whose weights are not all positive".into(),
                    ));
                };
                cells.push(Cell {
                    chart: Chart::Own,
                    lo: [bz.lo.x, bz.lo.y, span.0],
                    hi: [bz.hi.x, bz.hi.y, span.1],
                    nets: Some(Box::new(nets)),
                });
            }
            cells
        }
        _ => {
            return Err(Error::Unsupported(format!(
                "a funnel of a {} face",
                surface.kind()
            )));
        }
    };
    Ok((surface, stack))
}

fn uv_lo(uv: (Vec2, Vec2), k: usize) -> f64 {
    if k == 0 { uv.0.x } else { uv.0.y }
}

fn uv_hi(uv: (Vec2, Vec2), k: usize) -> f64 {
    if k == 0 { uv.1.x } else { uv.1.y }
}

/// A box of the prism being searched, with the Bernstein forms over it of a spline patch.
struct Cell {
    chart: Chart,
    lo: [f64; 3],
    hi: [f64; 3],
    nets: Option<Box<Nets>>,
}

/// Bounds over a box: of `f`, of its partial derivatives along u, v and τ, and the box's rough
/// extent in space along each, which chooses where to halve it and when to stop.
struct Bounds {
    g: Iv,
    grad: [Iv; 3],
    size: [f64; 3],
    /// How much of each of `grad`'s widths comes of the span of τ alone, as a share of it; zero
    /// where the bound does not tell the two apart.
    span: [f64; 3],
}

impl Cell {
    fn width(&self) -> [f64; 3] {
        std::array::from_fn(|k| self.hi[k] - self.lo[k])
    }

    fn mid(&self) -> [f64; 3] {
        std::array::from_fn(|k| 0.5 * (self.lo[k] + self.hi[k]))
    }

    fn halves(self, k: usize) -> [Cell; 2] {
        let m = 0.5 * (self.lo[k] + self.hi[k]);
        let (mut hi0, mut lo1) = (self.hi, self.lo);
        hi0[k] = m;
        lo1[k] = m;
        let (n0, n1) = match (&self.nets, k) {
            (Some(n), 0 | 1) => {
                let [a, b] = n.halves(k == 0);
                (Some(Box::new(a)), Some(Box::new(b)))
            }
            (n, _) => (n.clone(), n.clone()),
        };
        [
            Cell {
                chart: self.chart,
                lo: self.lo,
                hi: hi0,
                nets: n0,
            },
            Cell {
                chart: self.chart,
                lo: lo1,
                hi: self.hi,
                nets: n1,
            },
        ]
    }

    fn bounds(&self, surface: &Surface, motion: &Motion, twists: &Twists) -> Bounds {
        let w = self.width();
        let tw = twists.over;
        match (&self.nets, self.chart, surface) {
            (Some(nets), _, _) => nets.bounds(surface, motion, self, twists),
            (None, Chart::Stereo { below }, Surface::Sphere(s)) => stereo(
                s,
                below,
                self,
                &tw,
                &twist(motion, D::var(self.mid()[2], self.mid()[2])).expect("checked in solve"),
            ),
            _ => {
                let m = self.mid();
                let center = surface.eval(m[0], m[1]);
                let whole = Patch::of(
                    surface,
                    Iv::new(self.lo[0], self.hi[0]),
                    Iv::new(self.lo[1], self.hi[1]),
                );
                let at_mid = Patch::of(surface, Iv::point(m[0]), Iv::point(m[1]));
                let tw_mid = twist(motion, D::var(m[2], m[2])).expect("checked in solve");
                let (g, grad, speed) = whole.rates(center, &tw);
                let (g0, _, _) = at_mid.rates(center, &tw_mid);
                // The centered form: the value at the middle and the gradient over the box.
                let centered = (0..3).fold(g0, |s, k| {
                    s.add(grad[k].scale(0.5 * w[k]).mul(Iv::new(-1.0, 1.0)))
                });
                let g = g.meet(centered).unwrap_or(centered);
                Bounds {
                    g,
                    grad,
                    size: [whole.pu.mag() * w[0], whole.pv.mag() * w[1], speed * w[2]],
                    span: [0.0; 3],
                }
            }
        }
    }
}

/// Bounds over a box of a sphere's stereographic chart. About the center the moment of the
/// normal vanishes, `(p − c) × ñ = 0`, so `f = 2x·Wₓ + 2y·W_y ± (1 − x² − y²)·W_z` with `W` the
/// center's velocity in the sphere's frame; `tw` is the twist over the box's span and `tw_mid`
/// at its middle instant.
fn stereo(
    s: &crate::geom::Sphere,
    below: bool,
    cell: &Cell,
    tw: &(D3, D3),
    tw_mid: &(D3, D3),
) -> Bounds {
    let f = &s.frame;
    let w = cell.width();
    let sign = if below { -1.0 } else { 1.0 };
    let along = |(omega, vel): &(D3, D3)| -> [D; 3] {
        let wv = vel.add(omega.cross(D3::constant(f.origin)));
        [f.x, f.y, f.z].map(|e| {
            wv.0[0]
                .scale(e.x)
                .add(wv.0[1].scale(e.y))
                .add(wv.0[2].scale(e.z))
        })
    };
    let value = |x: Iv, y: Iv, c: &[Iv; 3]| -> Iv {
        let zz = Iv::point(1.0).sub(x.sqr()).sub(y.sqr()).scale(sign);
        x.scale(2.0)
            .mul(c[0])
            .add(y.scale(2.0).mul(c[1]))
            .add(zz.mul(c[2]))
    };
    let (x, y) = (
        Iv::new(cell.lo[0], cell.hi[0]),
        Iv::new(cell.lo[1], cell.hi[1]),
    );
    let c = along(tw);
    let (cv, cd) = (c.map(|d| d.v), c.map(|d| d.d));
    let gx = cv[0].scale(2.0).sub(x.scale(2.0 * sign).mul(cv[2]));
    let gy = cv[1].scale(2.0).sub(y.scale(2.0 * sign).mul(cv[2]));
    let gt = value(x, y, &cd);
    let grad = [gx, gy, gt];
    let m = cell.mid();
    let g0 = value(
        Iv::point(m[0]),
        Iv::point(m[1]),
        &along(tw_mid).map(|d| d.v),
    );
    let centered = (0..3).fold(g0, |s, k| {
        s.add(grad[k].mul(Iv::new(-0.5 * w[k], 0.5 * w[k])))
    });
    let g = value(x, y, &cv).meet(centered).unwrap_or(centered);
    // A point of the chart moves by at most twice the radius per unit of `x` or `y`.
    let speed = Iv3(cv).mag() + tw.0.value().mag() * s.radius;
    Bounds {
        g,
        grad,
        size: [2.0 * s.radius * w[0], 2.0 * s.radius * w[1], speed * w[2]],
        span: [0.0; 3],
    }
}

/// An analytic surface over a box of its parameters, or an extrusion or a spline at one point: the
/// point, the unit normal, and their derivatives along u and v, each bounded over a box.
struct Patch {
    p: Iv3,
    pu: Iv3,
    pv: Iv3,
    n: Iv3,
    nu: Iv3,
    nv: Iv3,
}

fn radial(f: &Frame, cu: Iv, su: Iv) -> Iv3 {
    Iv3::along(f.x, cu).add(Iv3::along(f.y, su))
}

impl Patch {
    fn of(surface: &Surface, u: Iv, v: Iv) -> Patch {
        let one = Iv::point(1.0);
        let (cu, su) = (u.cos(), u.sin());
        match surface {
            Surface::Plane(s) => {
                let f = &s.frame;
                Patch {
                    p: Iv3::point(f.origin)
                        .add(Iv3::along(f.x, u))
                        .add(Iv3::along(f.y, v)),
                    pu: Iv3::along(f.x, one),
                    pv: Iv3::along(f.y, one),
                    n: Iv3::along(f.z, one),
                    nu: Iv3::ZERO,
                    nv: Iv3::ZERO,
                }
            }
            Surface::Cylinder(s) => {
                let f = &s.frame;
                let (rad, drad) = (radial(f, cu, su), radial(f, su.neg(), cu));
                Patch {
                    p: Iv3::point(f.origin)
                        .add(rad.scale(Iv::point(s.radius)))
                        .add(Iv3::along(f.z, v)),
                    pu: drad.scale(Iv::point(s.radius)),
                    pv: Iv3::along(f.z, one),
                    n: rad,
                    nu: drad,
                    nv: Iv3::ZERO,
                }
            }
            Surface::Cone(s) => {
                let f = &s.frame;
                let (sa, ca) = s.half_angle.sin_cos();
                let (rad, drad) = (radial(f, cu, su), radial(f, su.neg(), cu));
                let r = Iv::point(s.radius).add(v.scale(sa));
                Patch {
                    p: Iv3::point(f.origin)
                        .add(rad.scale(r))
                        .add(Iv3::along(f.z, v.scale(ca))),
                    pu: drad.scale(r),
                    pv: rad.scale(Iv::point(sa)).add(Iv3::along(f.z, Iv::point(ca))),
                    n: rad.scale(Iv::point(ca)).sub(Iv3::along(f.z, Iv::point(sa))),
                    nu: drad.scale(Iv::point(ca)),
                    nv: Iv3::ZERO,
                }
            }
            Surface::Torus(s) => {
                let f = &s.frame;
                let (cv, sv) = (v.cos(), v.sin());
                let (rad, drad) = (radial(f, cu, su), radial(f, su.neg(), cu));
                let n = rad.scale(cv).add(Iv3::along(f.z, sv));
                let nu = drad.scale(cv);
                let nv = rad.scale(sv.neg()).add(Iv3::along(f.z, cv));
                let ring = Iv::point(s.major).add(cv.scale(s.minor));
                Patch {
                    p: Iv3::point(f.origin)
                        .add(rad.scale(ring))
                        .add(Iv3::along(f.z, sv.scale(s.minor))),
                    pu: drad.scale(ring),
                    pv: nv.scale(Iv::point(s.minor)),
                    n,
                    nu,
                    nv,
                }
            }
            _ => unreachable!("solve takes only these kinds"),
        }
    }

    /// The patch of an extrusion or a spline at its one point `uv`, as evaluated there. Their
    /// normal is the unit vector along `c = S_u × S_v`, so its derivatives are those of `c`,
    /// `S_uu × S_v + S_u × S_uv` along `u` and alike along `v`, less their parts along the
    /// normal, over `|c|`.
    fn at(surface: &Surface, uv: Vec2) -> Option<Patch> {
        // The point and its derivatives to the second order, from one evaluation.
        let [p, su, sv, suu, suv, svv] = match surface {
            Surface::Nurbs(n) => n.d2(uv.x, uv.y),
            Surface::Extrusion(e) => {
                let (q, slope, bend) = e.curve.d2(uv.x);
                let still = Vec3::ZERO;
                [q + e.dir * uv.y, slope, e.dir, bend, still, still]
            }
            _ => return None,
        };
        let c = su.cross(sv);
        let (normal, len) = (c.unit()?, c.norm());
        let [nu, nv] = [suu.cross(sv) + su.cross(suv), suv.cross(sv) + su.cross(svv)]
            .map(|dc| Iv3::point((dc - normal * normal.dot(dc)) / len));
        let [p, pu, pv, n] = [p, su, sv, normal].map(Iv3::point);
        Some(Patch {
            p,
            pu,
            pv,
            n,
            nu,
            nv,
        })
    }

    /// Bounds of `f` and its gradient over the patch and the twist's span, about `center`, and
    /// of the speed of the patch's points.
    fn rates(&self, center: Point3, tw: &(D3, D3)) -> (Iv, [Iv; 3], f64) {
        let (omega, vel) = tw;
        // The velocity field about the center: `ω × (p − c) + (v + ω × c)`.
        let vc = vel.add(omega.cross(D3::constant(center)));
        let q = self.p.sub(Iv3::point(center));
        let b = q.cross(self.n);
        let bu = self.pu.cross(self.n).add(q.cross(self.nu));
        let bv = self.pv.cross(self.n).add(q.cross(self.nv));
        let (o, ov) = (omega.value(), vc.value());
        let (od, ovd) = (omega.rate(), vc.rate());
        let g = self.n.dot(ov).add(b.dot(o));
        let gu = self.nu.dot(ov).add(bu.dot(o));
        let gv = self.nv.dot(ov).add(bv.dot(o));
        let gt = self.n.dot(ovd).add(b.dot(od));
        let speed = o.mag() * q.mag() + ov.mag();
        (g, [gu, gv, gt], speed)
    }
}

/// A rational Bézier patch's six polynomials, `W·N'` and `X × N'` with `X` about `center`, in
/// Bernstein form over the box they are cut to.
#[derive(Clone)]
struct Nets {
    a: [Net; 3],
    b: [Net; 3],
    center: Point3,
}

fn times3(s: &Net, v: &[Net; 3]) -> [Net; 3] {
    v.each_ref().map(|n| s.times(n))
}

fn cross_nets(a: &[Net; 3], b: &[Net; 3]) -> [Net; 3] {
    [
        a[1].times(&b[2]).minus(&a[2].times(&b[1])),
        a[2].times(&b[0]).minus(&a[0].times(&b[2])),
        a[0].times(&b[1]).minus(&a[1].times(&b[0])),
    ]
}

fn minus3(a: &[Net; 3], b: &[Net; 3]) -> [Net; 3] {
    std::array::from_fn(|k| a[k].minus(&b[k]))
}

/// The greatest magnitude of a polynomial's control values.
fn mag(n: &Net) -> f64 {
    let (lo, hi) = n.range();
    lo.abs().max(hi.abs())
}

/// The greatest magnitude of a polynomial's derivative's control values, on its own unit square.
fn mag_d(n: &Net, across_u: bool) -> f64 {
    let (lo, hi) = n.derivative_range(across_u);
    lo.abs().max(hi.abs())
}

impl Nets {
    fn of(bz: &crate::geom::Bezier) -> Option<Nets> {
        let (rows, cols) = bz.shape();
        let pts = bz.points();
        let net = |f: &dyn Fn(&[f64; 4]) -> f64| Net {
            rows,
            cols,
            c: pts.iter().map(f).collect(),
        };
        let w = net(&|h| h[3]);
        if w.range().0 <= 0.0 {
            return None;
        }
        let bb = bz.bbox();
        let center = (bb.min + bb.max) * 0.5;
        let x: [Net; 3] = std::array::from_fn(|k| net(&|h| h[k] - center[k] * h[3]));
        let xu = x.each_ref().map(|n| n.derivative(true));
        let xv = x.each_ref().map(|n| n.derivative(false));
        let (wu, wv) = (w.derivative(true), w.derivative(false));
        let n = minus3(
            &minus3(
                &times3(&w, &cross_nets(&xu, &xv)),
                &times3(&wu, &cross_nets(&x, &xv)),
            ),
            &times3(&wv, &cross_nets(&xu, &x)),
        );
        Some(Nets {
            a: times3(&w, &n),
            b: cross_nets(&x, &n),
            center,
        })
    }

    fn halves(&self, across_u: bool) -> [Nets; 2] {
        let a = self.a.each_ref().map(|n| n.halves(across_u));
        let b = self.b.each_ref().map(|n| n.halves(across_u));
        std::array::from_fn(|h| Nets {
            a: std::array::from_fn(|k| a[k][h].clone()),
            b: std::array::from_fn(|k| b[k][h].clone()),
            center: self.center,
        })
    }

    /// Bounds over the cell. `f = Σ aₖ·Vₖ + bₖ·Ωₖ` is linear in the twist, so by Taylor's
    /// theorem about the middle instant `τ₀` it is `P₀ + (τ − τ₀)·P₁` give or take
    /// `½(τ − τ₀)²` times each `aₖ` or `bₖ` times the bound of its twist's second derivative,
    /// with `P₀` and `P₁` the polynomials with the twist and its rate at `τ₀` for `Vₖ` and `Ωₖ`.
    /// `P₀ + s·P₁` is linear in `s`, so over the cell its control values at the two ends of the
    /// span bound it, and their differences its derivatives. A face that slides nearly along
    /// itself, a thread turned about its axis, has `f` a small difference of large terms: this
    /// keeps the difference, where bounding each term over the span would lose it.
    fn bounds(&self, surface: &Surface, motion: &Motion, cell: &Cell, twists: &Twists) -> Bounds {
        let w = cell.width();
        let m = cell.mid();
        let half = 0.5 * w[2];
        let c = self.center;
        // The twist about the center, one of its derivatives picked: `(v + ω × c, ω)`.
        let about = |(o, v): &([D2; 3], [D2; 3]), pick: &dyn Fn(&D2) -> Iv| -> [Iv; 6] {
            let o = o.each_ref().map(pick);
            let v = v.each_ref().map(pick);
            [
                v[0].add(o[1].scale(c.z)).sub(o[2].scale(c.y)),
                v[1].add(o[2].scale(c.x)).sub(o[0].scale(c.z)),
                v[2].add(o[0].scale(c.y)).sub(o[1].scale(c.x)),
                o[0],
                o[1],
                o[2],
            ]
        };
        let (at_mid, over) = (twists.mid2, twists.over2);
        let t0 = about(&at_mid, &|d| d.v);
        let t1 = about(&at_mid, &|d| d.d);
        let t2 = about(&over, &|d| d.dd);
        let (omega, vel) = &twists.over;
        let vc = vel.add(omega.cross(D3::constant(c)));
        let twv: [Iv; 6] = [
            vc.0[0].v,
            vc.0[1].v,
            vc.0[2].v,
            omega.0[0].v,
            omega.0[1].v,
            omega.0[2].v,
        ];
        let nets: [&Net; 6] = [
            &self.a[0], &self.a[1], &self.a[2], &self.b[0], &self.b[1], &self.b[2],
        ];
        let sum = |k: &[Iv; 6]| -> Net {
            let mut s = nets[0].scaled(k[0].mid());
            for i in 1..6 {
                s = s.plus(&nets[i].scaled(k[i].mid()));
            }
            s
        };
        // What rounding in building the polynomials and in these sums can move a value by: each
        // control value is a sum of products of the patch's, as many as there are control values.
        let terms = nets[0].c.len() as f64;
        // Each takes a size of each of the six polynomials, measured once.
        let noise = |m: &[f64; 6]| -> f64 {
            (0..6).map(|i| m[i] * twv[i].mag()).sum::<f64>() * 8.0 * terms * f64::EPSILON
        };
        // What is left of the twist past the two polynomials: the rounding of the twist at the
        // middle, and Taylor's remainder.
        let left = |m: &[f64; 6]| -> f64 {
            (0..6)
                .map(|i| {
                    m[i] * (t0[i].rad() + half * t1[i].rad() + 0.5 * half * half * t2[i].mag())
                })
                .sum::<f64>()
        };
        let range = |(lo, hi): (f64, f64), scale: f64| Iv::new(lo * scale, hi * scale);
        let both = |a: (f64, f64), b: (f64, f64)| (a.0.min(b.0), a.1.max(b.1));
        let (p0, p1) = (sum(&t0), sum(&t1));
        let swing = p1.scaled(half);
        let (first, last) = (p0.minus(&swing), p0.plus(&swing));
        let mags = nets.map(mag);
        let g = range(both(first.range(), last.range()), 1.0).spread(left(&mags) + noise(&mags));
        let along = |across_u: bool, width: f64| -> (Iv, f64) {
            let d = nets.map(|n| mag_d(n, across_u));
            let rest = left(&d);
            let hull = both(
                first.derivative_range(across_u),
                last.derivative_range(across_u),
            );
            let bound = range(hull, 1.0 / width).spread((rest + noise(&d)) / width);
            (bound, (mag_d(&swing, across_u) + rest) / width)
        };
        let ((gu, su), (gv, sv)) = (along(true, w[0]), along(false, w[1]));
        // `f`'s rate is `P₁` give or take `|τ − τ₀|` times the second derivative's bound.
        let st = (0..6)
            .map(|i| mags[i] * (t1[i].rad() + half * t2[i].mag()))
            .sum::<f64>();
        let gt = range(p1.range(), 1.0).spread(st + noise(&mags));
        let share = |part: f64, of: Iv| {
            let width = of.hi - of.lo;
            if width > 0.0 { 2.0 * part / width } else { 0.0 }
        };
        let span = [share(su, gu), share(sv, gv), share(st, gt)];
        // The extents, read at the middle: they steer the search and stop it, not decide.
        let (p, su, sv) = surface.d1(m[0], m[1]);
        let tw_mid = motion.body_twist(m[2]);
        Bounds {
            g,
            grad: [gu, gv, gt],
            size: [
                su.norm() * w[0],
                sv.norm() * w[1],
                tw_mid.at(p).norm() * w[2],
            ],
            span,
        }
    }
}

/// A rigid move with entries bounded with their derivatives: `x ↦ r·x + t`.
struct Pose<T> {
    r: [[T; 3]; 3],
    t: [T; 3],
}

fn add3<T: Ad>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    std::array::from_fn(|k| a[k].add(b[k]))
}

fn sub3<T: Ad>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    std::array::from_fn(|k| a[k].sub(b[k]))
}

fn cross3<T: Ad>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}

fn along3<T: Ad>(v: Vec3, k: T) -> [T; 3] {
    [k.scale(v.x), k.scale(v.y), k.scale(v.z)]
}

fn constant3<T: Ad>(v: Vec3) -> [T; 3] {
    [T::constant(v.x), T::constant(v.y), T::constant(v.z)]
}

impl<T: Ad> Pose<T> {
    fn translation(t: [T; 3]) -> Pose<T> {
        let (zero, one) = (T::constant(0.0), T::constant(1.0));
        Pose {
            r: [[one, zero, zero], [zero, one, zero], [zero, zero, one]],
            t,
        }
    }

    /// As [`super::motion`]'s jet of the same rotation, entry for entry.
    fn rotation(origin: Point3, k: Vec3, angle: T) -> Pose<T> {
        let (s, c) = (angle.sin(), angle.cos());
        let v = T::constant(1.0).sub(c);
        let r = [
            [
                c.add(v.scale(k.x * k.x)),
                v.scale(k.x * k.y).sub(s.scale(k.z)),
                v.scale(k.x * k.z).add(s.scale(k.y)),
            ],
            [
                v.scale(k.y * k.x).add(s.scale(k.z)),
                c.add(v.scale(k.y * k.y)),
                v.scale(k.y * k.z).sub(s.scale(k.x)),
            ],
            [
                v.scale(k.z * k.x).sub(s.scale(k.y)),
                v.scale(k.z * k.y).add(s.scale(k.x)),
                c.add(v.scale(k.z * k.z)),
            ],
        ];
        let o = constant3(origin);
        let turned = Pose {
            r,
            t: constant3(Vec3::ZERO),
        };
        Pose {
            r,
            t: sub3(o, turned.vector(o)),
        }
    }

    fn vector(&self, v: [T; 3]) -> [T; 3] {
        let r = &self.r;
        std::array::from_fn(|i| {
            r[i][0]
                .mul(v[0])
                .add(r[i][1].mul(v[1]))
                .add(r[i][2].mul(v[2]))
        })
    }

    fn back_vector(&self, v: [T; 3]) -> [T; 3] {
        let r = &self.r;
        std::array::from_fn(|i| {
            r[0][i]
                .mul(v[0])
                .add(r[1][i].mul(v[1]))
                .add(r[2][i].mul(v[2]))
        })
    }

    fn then(&self, next: &Pose<T>) -> Pose<T> {
        let r = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                next.r[i][0]
                    .mul(self.r[0][j])
                    .add(next.r[i][1].mul(self.r[1][j]))
                    .add(next.r[i][2].mul(self.r[2][j]))
            })
        });
        Pose {
            r,
            t: add3(next.vector(self.t), next.t),
        }
    }
}

fn pose<T: Ad>(m: &Motion, tau: T) -> Option<Pose<T>> {
    Some(match m {
        Motion::Slide(d) => Pose::translation(along3(*d, tau)),
        Motion::Turn {
            origin,
            axis,
            from,
            to,
        } => Pose::rotation(
            *origin,
            axis.unit_or_zero(),
            tau.scale(to - from).plus(*from),
        ),
        Motion::Screw { screw, from, to } => {
            let k = screw.axis.unit_or_zero();
            let turn = tau.scale(to - from).plus(*from);
            Pose::rotation(screw.origin, k, turn.scale(screw.sign))
                .then(&Pose::translation(along3(k * screw.rise, turn)))
        }
        Motion::Along { path, range, up } => pieced(
            path,
            *range,
            tau,
            &|t| Some(riding(path, *range, *up, t)?.0),
            &|a: Pose<T>, b: Pose<T>| Pose {
                r: std::array::from_fn(|i| hull3(a.r[i], b.r[i])),
                t: hull3(a.t, b.t),
            },
        )?,
        Motion::Translate { path, range } => Pose::translation(translated(path, *range, tau, 0)?),
        Motion::Then(a, b) => pose(a, tau)?.then(&pose(b, tau)?),
    })
}

/// The `m`th derivative along `path`'s own parameter of its place from where `range` starts, as a
/// function of `tau`; `None` where [`translating::bounds`] has none.
fn translated<T: Ad>(path: &Curve, range: (f64, f64), tau: T, m: usize) -> Option<[T; 3]> {
    let dt = range.1 - range.0;
    let at = tau.iv();
    let s = Iv::new(range.0 + dt * at.lo, range.0 + dt * at.hi)
        .spread(4.0 * f64::EPSILON * (range.0.abs() + range.1.abs()));
    let b = translating::bounds(path, range.0, s)?;
    Some(std::array::from_fn(|i| {
        tau.lift(std::array::from_fn(|k| {
            b[m + k][i].scale(dt.powi(k as i32))
        }))
    }))
}

fn inner3<T: Ad>(a: [T; 3], b: [T; 3]) -> T {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

fn scaled3<T: Ad>(a: [T; 3], k: T) -> [T; 3] {
    std::array::from_fn(|i| a[i].mul(k))
}

/// Bounds of a spline path and of its first five derivatives over the parameters `s`, which lie
/// in one of its spans, by [`span_bounds`]. `None` for another kind of curve, or parameters across
/// a knot, where the higher derivatives jump.
fn path_bounds(path: &Curve, s: Iv) -> Option<[[Iv; 3]; 6]> {
    let Curve::BSpline(b) = path else {
        return None;
    };
    if b.is_periodic() {
        return None;
    }
    let (knots, p) = (b.knots(), b.degree());
    // The span holding `s`; past either end of the path the end span's own polynomial runs on,
    // as the path's evaluation does.
    let spans: Vec<(f64, f64)> = knots
        .windows(2)
        .map(|w| (w[0], w[1]))
        .filter(|&(x, y)| x < y)
        .collect();
    let last = spans.len().checked_sub(1)?;
    let (ka, kb) = spans
        .iter()
        .enumerate()
        .find(|&(i, &(x, y))| (i == 0 || x <= s.lo) && (i == last || s.hi <= y))
        .map(|(_, &k)| k)?;
    let piece = b.segment(ka, kb).ok()?;
    let ctrl = piece.control_points().to_vec();
    // Cutting the span out of the spline put a knot in `p` times at each end.
    (ctrl.len() == p + 1).then(|| span_bounds(ctrl, (ka, kb), s, 2 * p))
}

/// Bounds of a polynomial curve and of its first five derivatives over the parameters `s`: `ctrl`
/// are its control points as a Bézier curve over `[ka, kb]`, each rounded in no more than `steps`
/// steps between two points. Each derivative's control points are the differences of the last one's,
/// cut down to `s` by de Casteljau's steps, whose hull holds the derivative there (G. Farin,
/// "Curves and Surfaces for CAGD", 5th ed., 2002, secs. 4.3, 5.3). The control points of a piece
/// cut past the span's end are still that polynomial's over the piece.
pub(crate) fn span_bounds(
    mut ctrl: Vec<Vec3>,
    (ka, kb): (f64, f64),
    s: Iv,
    steps: usize,
) -> [[Iv; 3]; 6] {
    let h = kb - ka;
    let (xa, xb) = ((s.lo - ka) / h, (s.hi - ka) / h);
    let mut out = [[Iv::ZERO; 3]; 6];
    let size = |pts: &[Vec3]| pts.iter().fold(0.0_f64, |m, q| m.max(q.norm()));
    // What `steps` steps `a + (b − a)·x` can round off a point by, each within three roundings
    // of the larger of the points it reads and writes, `big` the largest of them.
    let rounded = |steps: usize, big: f64| (4 * steps) as f64 * f64::EPSILON * big;
    // How far a point of `ctrl` may lie from the span's own at this order of derivative. At
    // first what the steps it came by rounded off; then, from one order to the next, what the
    // differences below make of it.
    let mut carried = rounded(steps, size(&ctrl));
    for slot in out.iter_mut() {
        if ctrl.is_empty() {
            break;
        }
        // The piece over `[xa, xb]`: its left part to `xb`, then that part's right from `xa`.
        let cut = |pts: &[Vec3], x: f64, left: bool| -> Vec<Vec3> {
            let mut row = pts.to_vec();
            let mut side = Vec::with_capacity(pts.len());
            while !row.is_empty() {
                side.push(if left { row[0] } else { row[row.len() - 1] });
                row = row.windows(2).map(|w| w[0].lerp(w[1], x)).collect();
            }
            if !left {
                side.reverse();
            }
            side
        };
        // Whichever order divides by the larger length.
        let (first, second, from_left) = if xb.abs() >= 0.5 {
            (xb, xa / xb, true)
        } else {
            (xa, (xb - xa) / (1.0 - xa), false)
        };
        let over = cut(&cut(&ctrl, first, from_left), second, !from_left);
        // A step weighs the two points it reads by `1 − x` and `x`, which sum past one in size
        // where the piece runs past the span's end: by that much, a step at most, the cut
        // points and what `ctrl` carries grow, over the `n` steps of each cut, `n` the degree
        // here. The slack is what `ctrl` carries so grown, what the two cuts' steps round off,
        // and what the ratio placing the second cut, a rounding off, moves a point by: that
        // share of the hull's width, at most `2n` times a control point's size.
        let n = ctrl.len() - 1;
        let weight = |x: f64| (1.0 - x).abs() + x.abs();
        let grown =
            (weight(first) * weight(second)).powi(n as i32) * (1.0 + (4 * n) as f64 * f64::EPSILON);
        let big = grown * size(&ctrl).max(size(&over));
        let rounding = grown * carried + rounded(2 * n, big) + rounded(n, big);
        for (i, iv) in slot.iter_mut().enumerate() {
            let (lo, hi) = over
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |m, q| {
                    (m.0.min(q[i]), m.1.max(q[i]))
                });
            *iv = Iv::new(lo, hi).spread(rounding);
        }
        // The next order's control points are differences of these: each carries the two it is
        // taken from, scaled, and the rounding of its own subtraction and scaling.
        ctrl = ctrl
            .windows(2)
            .map(|w| (w[1] - w[0]) * (n as f64 / h))
            .collect();
        carried = 2.0 * carried * (n as f64 / h) + rounded(1, size(&ctrl));
    }
    out
}

fn hull3<T: Ad>(a: [T; 3], b: [T; 3]) -> [T; 3] {
    std::array::from_fn(|k| a[k].hull(b[k]))
}

/// How many times [`pieced`] halves a stretch of a path whose bound fails, before it gives up:
/// a stop, not a setting. A stretch with no bound this deep has none at any depth where the
/// path's tangent comes to rest or to `up`, and giving up only leaves the motion unbounded,
/// which its sweep then says.
const HALVINGS: usize = 6;

/// `f` over `tau`, a stretch of a motion along `path`: where `f` has no bound over the whole of
/// it, as across a knot of the path or where the path turns too far for one hull of its tangent
/// to clear zero, the stretch is cut at the path's knots and then halved, and the pieces' bounds
/// joined by `join`. `None` where a piece [`HALVINGS`] deep still has none.
fn pieced<T: Ad, R>(
    path: &Curve,
    range: (f64, f64),
    tau: T,
    f: &dyn Fn(T) -> Option<R>,
    join: &dyn Fn(R, R) -> R,
) -> Option<R> {
    if let Some(r) = f(tau) {
        return Some(r);
    }
    let at = tau.iv();
    let dt = range.1 - range.0;
    let mut cuts = vec![at.lo, at.hi];
    if let (Curve::BSpline(b), true) = (path, dt != 0.0) {
        cuts.extend(
            b.knots()
                .iter()
                .map(|k| (k - range.0) / dt)
                .filter(|&t| at.lo < t && t < at.hi),
        );
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    fn halved<T: Ad, R>(
        tau: T,
        (lo, hi): (f64, f64),
        depth: usize,
        f: &dyn Fn(T) -> Option<R>,
        join: &dyn Fn(R, R) -> R,
    ) -> Option<R> {
        if let Some(r) = f(tau.within(Iv::new(lo, hi))) {
            return Some(r);
        }
        let mid = 0.5 * (lo + hi);
        if depth == 0 || !(lo < mid && mid < hi) {
            return None;
        }
        let a = halved(tau, (lo, mid), depth - 1, f, join)?;
        Some(join(a, halved(tau, (mid, hi), depth - 1, f, join)?))
    }
    let mut all: Option<R> = None;
    for w in cuts.windows(2) {
        let r = halved(tau, (w[0], w[1]), HALVINGS, f, join)?;
        all = Some(match all {
            Some(a) => join(a, r),
            None => r,
        });
    }
    all
}

/// The pose of a body a frame riding `path` carries at `tau`, and the world velocity of the
/// motion there as a field (`x` moves at `ω × x + v`), each bounded with its derivatives. The
/// frame is [`Motion::Along`]'s: its x along the path's tangent, its z as near `up` as square to
/// the tangent allows, and the body is drawn in the frame at the range's start. `None` where
/// [`path_bounds`] has none, or the bounds leave the tangent's length or its angle from `up`
/// reaching zero.
fn riding<T: Ad>(
    path: &Curve,
    range: (f64, f64),
    up: Vec3,
    tau: T,
) -> Option<(Pose<T>, [T; 3], [T; 3])> {
    let dt = range.1 - range.0;
    let at = tau.iv();
    let s = Iv::new(range.0 + dt * at.lo, range.0 + dt * at.hi)
        .spread(4.0 * f64::EPSILON * (range.0.abs() + range.1.abs()));
    let b = path_bounds(path, s)?;
    // The path's `m`th derivative along its own parameter, as a function of `tau`.
    let der = |m: usize| -> [T; 3] {
        std::array::from_fn(|i| {
            tau.lift(std::array::from_fn(|k| match b.get(m + k) {
                Some(d) => d[i].scale(dt.powi(k as i32)),
                None => Iv::ZERO,
            }))
        })
    };
    let (c, d1, d2) = (der(0), der(1), der(2));
    let upv: [T; 3] = constant3(up);
    let len = inner3(d1, d1).root()?;
    let x = scaled3(d1, len.inverse()?);
    let dx = scaled3(sub3(d2, scaled3(x, inner3(d2, x))), len.inverse()?);
    let w = sub3(upv, scaled3(x, inner3(upv, x)));
    let wn = inner3(w, w).root()?;
    let z = scaled3(w, wn.inverse()?);
    let dw = {
        let sum = add3(scaled3(dx, inner3(upv, x)), scaled3(x, inner3(upv, dx)));
        sub3(constant3(Vec3::ZERO), sum)
    };
    let dz = scaled3(sub3(dw, scaled3(z, inner3(dw, z))), wn.inverse()?);
    let y = cross3(z, x);
    let dy = add3(cross3(dz, x), cross3(z, dx));
    let axes = [x, y, z];
    let rates = [dx, dy, dz];
    let half = (0..3).fold(constant3::<T>(Vec3::ZERO), |sum, i| {
        add3(sum, cross3(axes[i], rates[i]))
    });
    let omega: [T; 3] = std::array::from_fn(|i| half[i].scale(0.5 * dt));
    let speed: [T; 3] = std::array::from_fn(|i| d1[i].scale(dt));
    let v = sub3(speed, cross3(omega, c));
    // The frame at the range's start, undone: the body is drawn there.
    let (c0, t0, _) = path.d2(range.0);
    let x0 = t0.unit()?;
    let z0 = (up - x0 * up.dot(x0)).unit()?;
    let y0 = z0.cross(x0);
    let start = [x0, y0, z0];
    let back = Pose {
        r: std::array::from_fn(|i| constant3(start[i])),
        t: std::array::from_fn(|i| T::constant(-start[i].dot(c0))),
    };
    let frame = Pose {
        r: std::array::from_fn(|i| std::array::from_fn(|j| axes[j][i])),
        t: c,
    };
    Some((back.then(&frame), omega, v))
}

/// The body twist `(ω, v)` over the span `tau` runs over, with its derivatives: `None` for a
/// frame along a path [`riding`] does not bound. As [`Motion::body_twist_jet`], which it bounds.
pub(crate) fn twist(m: &Motion, tau: D) -> Option<(D3, D3)> {
    let (o, v) = twist_of(m, tau)?;
    Some((D3(o), D3(v)))
}

/// [`twist`] with its derivatives to the second order.
pub(crate) fn twist2(m: &Motion, tau: D2) -> Option<([D2; 3], [D2; 3])> {
    twist_of(m, tau)
}

fn twist_of<T: Ad>(m: &Motion, tau: T) -> Option<([T; 3], [T; 3])> {
    match m {
        Motion::Slide(_) | Motion::Turn { .. } | Motion::Screw { .. } => {
            // The same at every instant; widened past the rounding of its computation.
            let tw = m.body_twist(0.0);
            let wide = |v: Vec3| -> [T; 3] {
                let e = 16.0 * f64::EPSILON * v.norm();
                std::array::from_fn(|k| T::constant(v[k]).widen(e))
            };
            Some((wide(tw.omega), wide(tw.v)))
        }
        // The velocity of each point of the body as drawn: the world's, turned back by the
        // pose, as [`Motion::body_twist`].
        Motion::Along { path, range, up } => pieced(
            path,
            *range,
            tau,
            &|t| {
                let (pose, omega, v) = riding(path, *range, *up, t)?;
                Some((
                    pose.back_vector(omega),
                    pose.back_vector(add3(cross3(omega, pose.t), v)),
                ))
            },
            &|a: ([T; 3], [T; 3]), b: ([T; 3], [T; 3])| (hull3(a.0, b.0), hull3(a.1, b.1)),
        ),
        // A body that does not turn goes at the path's speed in its own frame too.
        Motion::Translate { path, range } => {
            let speed = translated(path, *range, tau, 1)?;
            let dt = range.1 - range.0;
            Some((constant3(Vec3::ZERO), speed.map(|x| x.scale(dt))))
        }
        Motion::Then(a, b) => {
            let pa = pose(a, tau)?;
            let (oa, va) = twist_of(a, tau)?;
            let (ob, vb) = twist_of(b, tau)?;
            let omega = add3(pa.back_vector(ob), oa);
            let v = add3(pa.back_vector(sub3(vb, cross3(pa.t, ob))), va);
            Some((omega, v))
        }
    }
}

/// The places `(u, τ)` where a torus over `u` in `us` grazes along its whole meridian at `u` while
/// `motion` runs over `span`: its rate is `a cos v + b sin v` on the meridian at `u`, with
/// `a = ⟨e(u), V⟩` and `b = ⟨z, V⟩ − R⟨t(u), ω⟩`, `V` the velocity of the frame's origin, `e` and
/// `t` the meridian's radial and tangent directions and `R` the core radius, so it grazes along
/// the whole meridian where `a` and `b` vanish together. Each is proved the one zero of `(a, b)`
/// in a box by Krawczyk's test (R. Krawczyk, "Newton-Algorithmen zur Bestimmung von Nullstellen
/// mit Fehlerschranken", Computing 4, 1969; Moore, Kearfott and Cloud, sec. 8.4), the rest of
/// the prism shown free of zeros by bounds of `a` and `b`. Where neither decides a box, as where
/// the two vanish together along a curve, the search refuses.
pub(crate) fn meridians(
    run: &Run,
    torus: &crate::geom::Torus,
    us: (f64, f64),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Vec<[f64; 2]>> {
    let round = turns_once(us);
    let rate = |u: Iv, tau: Iv| coefficients(torus, motion, u, tau);
    zeros(
        run,
        &rate,
        (us, round),
        motion,
        span,
        "a torus that",
        "meridian",
    )
}

/// Whether the angles of `us` are a whole turn's, to the rounding of the ends they are read as.
fn turns_once(us: (f64, f64)) -> bool {
    (us.1 - us.0 - std::f64::consts::TAU).abs() <= 1e-12
}

/// The places `(v, τ)` where a cylinder over `v` in `vs` grazes along its whole circle at `v` while
/// `motion` runs over `span`, found and proved as [`meridians`]: its rate is `a cos u + b sin u` on
/// that circle ([`cylinder_coefficients`]).
pub(crate) fn circles(
    run: &Run,
    cylinder: &crate::geom::Cylinder,
    vs: (f64, f64),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Vec<[f64; 2]>> {
    let rate = |v: Iv, tau: Iv| cylinder_coefficients(cylinder, motion, v, tau);
    zeros(
        run,
        &rate,
        (vs, false),
        motion,
        span,
        "a cylinder that",
        "circle",
    )
}

/// The places `(x, τ)` where a circle of `surface` at the place `x` along it, as [`meridians`] or
/// [`circles`] has them, comes nearest to grazing whole or farthest from it: where both slopes of
/// `|P|²` are nothing, `P` the rate's two coefficients. Where that is so along a curve, it is refused.
/// None on any other surface.
pub(crate) fn turns(
    run: &Run,
    surface: &Surface,
    xs: (f64, f64),
    motion: &Motion,
    span: (f64, f64),
) -> Result<Vec<[f64; 2]>> {
    let whole = matches!(surface, Surface::Torus(_)) && turns_once(xs);
    // Each coefficient, its slopes by the place and the instant, and the second ones: `xx`, `xτ`, `ττ`.
    let read = |x: Iv, tau: Iv| -> Option<[[Iv; 6]; 2]> {
        let (om, v) = twist2(motion, D2::var(tau.lo, tau.hi))?;
        let along = |e: Iv3, w: &[D2; 3], k: usize| e.dot(Iv3(w.map(|w| [w.v, w.d, w.dd][k])));
        match surface {
            Surface::Torus(t) => {
                let fr = &t.frame;
                let w = add3(v, cross3(om, constant3(fr.origin - Point3::ZERO)));
                let (c, s) = (x.cos(), x.sin());
                let e = Iv3::along(fr.x, c).add(Iv3::along(fr.y, s));
                let t0 = Iv3::along(fr.x, s.neg()).add(Iv3::along(fr.y, c));
                let (z, r) = (Iv3::point(fr.z), t.major);
                let b = |k: usize| along(z, &w, k).sub(along(t0, &om, k).scale(r));
                let of = |k: usize| along(e, &om, k).scale(r);
                Some([
                    [
                        along(e, &w, 0),
                        along(t0, &w, 0),
                        along(e, &w, 1),
                        along(e, &w, 0).neg(),
                        along(t0, &w, 1),
                        along(e, &w, 2),
                    ],
                    [b(0), of(0), b(1), along(t0, &om, 0).scale(r), of(1), b(2)],
                ])
            }
            Surface::Cylinder(c) => {
                let fr = &c.frame;
                let w = add3(v, cross3(om, constant3(fr.origin - Point3::ZERO)));
                let m = cross3(om, constant3(fr.z));
                Some([fr.x, fr.y].map(|e| {
                    let e = Iv3::point(e);
                    let at = |k: usize| along(e, &w, k).add(along(e, &m, k).mul(x));
                    [
                        at(0),
                        along(e, &m, 0),
                        at(1),
                        Iv::ZERO,
                        along(e, &m, 1),
                        at(2),
                    ]
                }))
            }
            _ => None,
        }
    };
    if read(Iv::new(xs.0, xs.1), Iv::new(span.0, span.1)).is_none() {
        return Ok(Vec::new());
    }
    let rate = |x: Iv, tau: Iv| {
        let p = read(x, tau).expect("checked before");
        let sum = |of: &dyn Fn(&[Iv; 6]) -> Iv| of(&p[0]).add(of(&p[1]));
        let second = |i: usize, j: usize, k: usize| {
            sum(&|a| {
                let own = if i == j { a[i].sqr() } else { a[i].mul(a[j]) };
                own.add(a[0].mul(a[k]))
            })
        };
        let slopes = [1, 2].map(|i| sum(&|a| a[0].mul(a[i])));
        let cross = second(1, 2, 4);
        (slopes, [[second(1, 1, 3), cross], [cross, second(2, 2, 5)]])
    };
    zeros(
        run,
        &rate,
        (xs, whole),
        motion,
        span,
        "a face that",
        "circle",
    )
}

/// Bounds of a rate's two coefficients and of their Jacobian over a box.
pub(crate) type Coefficients<'a> = dyn Fn(Iv, Iv) -> ([Iv; 2], [[Iv; 2]; 2]) + 'a;

/// The zeros of the two coefficients `rate` over the box `us` by `span`, `whole` where `us` is a
/// period's; `what` grazes along a whole `line` there. See [`meridians`].
fn zeros(
    run: &Run,
    rate: &Coefficients,
    (us, whole): ((f64, f64), bool),
    motion: &Motion,
    span: (f64, f64),
    what: &str,
    line: &str,
) -> Result<Vec<[f64; 2]>> {
    if twist(motion, D::var(span.0, span.1)).is_none() {
        return Err(Error::Unsupported(
            "a funnel of a motion along a path, whose velocity has no bound here".into(),
        ));
    }
    // A zero on the box's side is in no box's inside: the box reaches a little past the face and
    // the span, and what lies past them is dropped after.
    let (du, dt) = if whole {
        (0.0, 1e-3 * (span.1 - span.0))
    } else {
        (1e-3 * (us.1 - us.0), 1e-3 * (span.1 - span.0))
    };
    let start = [
        Iv::new(us.0 - du, us.1 + du),
        Iv::new(span.0 - dt, span.1 + dt),
    ];
    let full = [start[0].hi - start[0].lo, start[1].hi - start[1].lo];
    let mut stack = vec![start];
    let mut out: Vec<[f64; 2]> = Vec::new();
    // The boxes each found zero is proved the one zero of: a zero in one is that zero.
    let mut proofs: Vec<[Iv; 2]> = Vec::new();
    let split = |x: [Iv; 2], stack: &mut Vec<[Iv; 2]>| -> Result<()> {
        let w = [x[0].hi - x[0].lo, x[1].hi - x[1].lo];
        if w[0] <= 1e-12 * full[0] && w[1] <= 1e-12 * full[1] {
            return Err(Error::Unsupported(format!(
                "a sweep along a motion whose velocity changes on the body, of {what} may graze \
                 along a whole {line} over a stretch of the motion"
            )));
        }
        let k = usize::from(w[1] / full[1] > w[0] / full[0]);
        let mid = x[k].mid();
        let (mut a, mut b) = (x, x);
        a[k] = Iv::new(x[k].lo, mid);
        b[k] = Iv::new(mid, x[k].hi);
        stack.push(a);
        stack.push(b);
        Ok(())
    };
    while let Some(x) = stack.pop() {
        run.poll()?;
        let verdict = match krawczyk(rate, x) {
            Krawczyk::Unknown(meet) => {
                // A zero on the box's side is in no box's inside, however far it is halved: the
                // box widened by a tenth each way may hold it inside.
                let wide: [Iv; 2] = std::array::from_fn(|i| {
                    let r = 0.55 * (x[i].hi - x[i].lo);
                    Iv::new(x[i].mid() - r, x[i].mid() + r)
                });
                match krawczyk(rate, wide) {
                    Krawczyk::One(k) => Some((k, wide)),
                    _ => {
                        let shrunk =
                            (0..2).all(|i| meet[i].hi - meet[i].lo <= 0.5 * (x[i].hi - x[i].lo));
                        if shrunk {
                            stack.push(meet);
                        } else {
                            split(x, &mut stack)?;
                        }
                        None
                    }
                }
            }
            Krawczyk::One(k) => Some((k, x)),
            Krawczyk::None => None,
        };
        let Some((k, proof)) = verdict else {
            continue;
        };
        // The one zero, in `K`: Newton's steps from its middle stay in it.
        let mut p = [k[0].mid(), k[1].mid()];
        for _ in 0..8 {
            let (fp, jp) = rate(Iv::point(p[0]), Iv::point(p[1]));
            let (fp, jp) = (fp.map(Iv::mid), jp.map(|r| r.map(Iv::mid)));
            let d = jp[0][0] * jp[1][1] - jp[0][1] * jp[1][0];
            let s = [
                (jp[1][1] * fp[0] - jp[0][1] * fp[1]) / d,
                (jp[0][0] * fp[1] - jp[1][0] * fp[0]) / d,
            ];
            let next = [p[0] - s[0], p[1] - s[1]];
            if !(0..2).all(|i| k[i].lo <= next[i] && next[i] <= k[i].hi) {
                break;
            }
            p = next;
        }
        let held = |b: &[Iv; 2]| (0..2).all(|i| b[i].lo <= p[i] && p[i] <= b[i].hi);
        if proofs.iter().any(held) {
            continue;
        }
        proofs.push(proof);
        let u = if whole {
            us.0 + (p[0] - us.0).rem_euclid(std::f64::consts::TAU)
        } else {
            p[0]
        };
        // Whether the zero lies on the face and in the span is read from a box that holds it, not
        // from where Newton's last step put it: a zero at an end of the span, as where a motion
        // starts with both its axes in a meridian's plane, lands either side of the end as
        // rounding has it. `K` of a box that holds one zero holds that zero and is narrower, so
        // taken again until it stops narrowing it is the zero to rounding. (It narrows by the
        // square of the box each time, and stops of itself in a few: eight is no tuned count.)
        let mut tight = k;
        for _ in 0..8 {
            let Krawczyk::One(next) = krawczyk(rate, tight) else {
                break;
            };
            let narrower = (0..2).any(|i| next[i].hi - next[i].lo < tight[i].hi - tight[i].lo);
            tight = next;
            if !narrower {
                break;
            }
        }
        // A box that never narrowed may reach an end with its zero past it: where the box alone
        // does not say, the part of it past the end is tested for a zero, and the part short
        // of it.
        let within = |i: usize, range: (f64, f64)| -> Result<bool> {
            if let Some(known) = placed(tight[i], range, 1e-12 * full[i]) {
                return Ok(known);
            }
            let part = |lo: f64, hi: f64| {
                let mut b = tight;
                b[i] = Iv::new(lo.max(tight[i].lo), hi.min(tight[i].hi));
                b
            };
            let empty =
                |b: [Iv; 2]| b[i].lo > b[i].hi || matches!(krawczyk(rate, b), Krawczyk::None);
            let none_past =
                empty(part(f64::NEG_INFINITY, range.0)) && empty(part(range.1, f64::INFINITY));
            if none_past {
                return Ok(true);
            }
            if empty(part(range.0, range.1)) {
                return Ok(false);
            }
            Err(Error::Unsupported(format!(
                "a sweep along a motion whose velocity changes on the body, of {what} grazes along \
                 a whole {line} too near an end of its face or of the motion to tell which side of it"
            )))
        };
        let inside = (whole || within(0, us)?) && within(1, span)?;
        let (u, tau) = (
            if whole { u } else { u.clamp(us.0, us.1) },
            p[1].clamp(span.0, span.1),
        );
        // Round a whole turn `u` and `u + 2π` are one meridian.
        let apart = |a: f64, b: f64| {
            let d = (a - b).abs();
            if whole {
                d.min(std::f64::consts::TAU - d)
            } else {
                d
            }
        };
        let again = out
            .iter()
            .any(|q| (q[1] - tau).abs() <= 1e-12 * full[1] && apart(q[0], u) <= 1e-12 * full[0]);
        if inside && !again {
            out.push([u, tau]);
        }
    }
    out.sort_by(|p, q| p[1].total_cmp(&q[1]));
    Ok(out)
}

/// Whether a zero held in the interval `x` lies in `range`: it does where all of `x` does, does
/// not where none of `x` does, and where `x` reaches an end it does only if `x` is no wider than
/// `narrow`, the zero then being at that end to rounding. None where `x` is wider and reaches an
/// end: the zero may lie either side of it.
fn placed(x: Iv, (lo, hi): (f64, f64), narrow: f64) -> Option<bool> {
    if x.hi < lo || x.lo > hi {
        Some(false)
    } else if (lo <= x.lo && x.hi <= hi) || x.hi - x.lo <= narrow {
        Some(true)
    } else {
        None
    }
}

/// What Krawczyk's test tells of a box `X` of `(u, τ)` for a rate's two coefficients.
enum Krawczyk {
    /// No zero in it.
    None,
    /// One zero in it, in `K(X)`, which lies inside it.
    One([Iv; 2]),
    /// Undecided: any zero lies in what `K(X)` leaves of it.
    Unknown([Iv; 2]),
}

/// Krawczyk's test on the box `x`: `K(X) = m − Y F(m) + (I − Y J(X)) (X − m)`, `Y` the inverse of
/// the Jacobian at the middle `m`.
fn krawczyk(rate: &Coefficients, x: [Iv; 2]) -> Krawczyk {
    let (f, jac) = rate(x[0], x[1]);
    if !f[0].holds_zero() || !f[1].holds_zero() {
        return Krawczyk::None;
    }
    let m = [x[0].mid(), x[1].mid()];
    let (fm, jm) = rate(Iv::point(m[0]), Iv::point(m[1]));
    let jm = jm.map(|row| row.map(Iv::mid));
    let det = jm[0][0] * jm[1][1] - jm[0][1] * jm[1][0];
    if det == 0.0 || !det.is_finite() {
        return Krawczyk::Unknown(x);
    }
    let y = [
        [jm[1][1] / det, -jm[0][1] / det],
        [-jm[1][0] / det, jm[0][0] / det],
    ];
    let k: [Iv; 2] = std::array::from_fn(|i| {
        let step = fm[0].scale(y[i][0]).add(fm[1].scale(y[i][1]));
        let mut s = Iv::point(m[i]).sub(step);
        for c in 0..2 {
            let yj = jac[0][c].scale(y[i][0]).add(jac[1][c].scale(y[i][1]));
            let e = Iv::point(if i == c { 1.0 } else { 0.0 }).sub(yj);
            s = s.add(e.mul(x[c].sub(Iv::point(m[c]))));
        }
        s
    });
    let meet: [Option<Iv>; 2] = std::array::from_fn(|i| k[i].meet(x[i]));
    let [Some(m0), Some(m1)] = meet else {
        return Krawczyk::None;
    };
    if (0..2).all(|i| k[i].lo > x[i].lo && k[i].hi < x[i].hi) {
        Krawczyk::One(k)
    } else {
        Krawczyk::Unknown([m0, m1])
    }
}

/// As [`coefficients`], of a cylinder at `v` along its axis: at `u` round it from its frame's `x` its
/// rate is `a cos u + b sin u`, `a` and `b` the velocity of the axis's point at `v` along the frame's `x`
/// and `y`.
fn cylinder_coefficients(
    cylinder: &crate::geom::Cylinder,
    motion: &Motion,
    v: Iv,
    tau: Iv,
) -> ([Iv; 2], [[Iv; 2]; 2]) {
    let fr = &cylinder.frame;
    let (om, vel) = twist(motion, D::var(tau.lo, tau.hi)).expect("checked before");
    let w = vel.add(om.cross(D3::constant(fr.origin)));
    let m = om.cross(D3::constant(fr.z));
    let [a, b] = [fr.x, fr.y].map(|e| {
        let e = Iv3::point(e);
        let (slope, slope_t) = (e.dot(m.value()), e.dot(m.rate()));
        (
            e.dot(w.value()).add(slope.mul(v)),
            [slope, e.dot(w.rate()).add(slope_t.mul(v))],
        )
    });
    ([a.0, b.0], [a.1, b.1])
}

/// Bounds over `u` in `u` and `τ` in `tau` of a torus's two rate coefficients `(a, b)` and of
/// their Jacobian `[[a_u, a_τ], [b_u, b_τ]]`.
fn coefficients(
    torus: &crate::geom::Torus,
    motion: &Motion,
    u: Iv,
    tau: Iv,
) -> ([Iv; 2], [[Iv; 2]; 2]) {
    let fr = &torus.frame;
    let (om, v) = twist(motion, D::var(tau.lo, tau.hi)).expect("checked in meridians");
    // The velocity of the frame's origin.
    let vo = v.add(om.cross(D3::constant(fr.origin)));
    let (c, s) = (u.cos(), u.sin());
    let e = Iv3::along(fr.x, c).add(Iv3::along(fr.y, s));
    let t = Iv3::along(fr.x, s.neg()).add(Iv3::along(fr.y, c));
    let z = Iv3::point(fr.z);
    let r = torus.major;
    let a = e.dot(vo.value());
    let a_t = e.dot(vo.rate());
    let a_u = t.dot(vo.value());
    let b = z.dot(vo.value()).sub(t.dot(om.value()).scale(r));
    let b_t = z.dot(vo.rate()).sub(t.dot(om.rate()).scale(r));
    let b_u = e.dot(om.value()).scale(r);
    ([a, b], [[a_u, a_t], [b_u, b_t]])
}
