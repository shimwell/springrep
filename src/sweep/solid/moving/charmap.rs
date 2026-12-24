//! Where a face of the body grazes the motion at each τ, as a curve of one coordinate `x`: on a
//! plane, the line `A x + B y + C = 0` by the place along it from its point nearest the face's
//! middle; on a cylinder, cone or extrusion, whose rate is affine along `v`, and on a torus, whose
//! rate is `a cos v + b sin v`, the surface's first parameter `u`, the curve's `v` at each `u` read
//! from that closed form (doc/design.md, "Finding the curves"). A torus grazes along two curves, half
//! a turn of `v` apart.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::{Ctx, roots, ruled, whole};
use crate::sweep::solid::funnel;
use crate::sweep::solid::funnel::iv::{D, Iv};
use crate::sweep::solid::motion::Twist;
use crate::{
    Error, Result,
    geom::Surface,
    math::{Point3, Vec2, Vec3},
    numeric::jet::{Jet, Jet3},
};

/// The point of a plane, cylinder, cone, sphere or torus at the jets `u` and `v`, and its normal as
/// [`Surface::normal`] gives it there; `None` for any other surface.
pub(in crate::sweep::solid) fn surface_jet(s: &Surface, u: Jet, v: Jet) -> Option<(Jet3, Jet3)> {
    let c = Jet3::constant;
    let radial = |f: &crate::math::Frame| c(f.x).scale(u.cos()) + c(f.y).scale(u.sin());
    let (p, n) = match s {
        Surface::Plane(s) => {
            let f = &s.frame;
            (c(f.origin) + c(f.x).scale(u) + c(f.y).scale(v), c(f.z))
        }
        Surface::Cylinder(s) => {
            let f = &s.frame;
            let e = radial(f);
            (c(f.origin) + e.times(s.radius) + c(f.z).scale(v), e)
        }
        Surface::Cone(s) => {
            let f = &s.frame;
            let (sa, ca) = s.half_angle.sin_cos();
            let e = radial(f);
            let rho = v * sa + s.radius;
            (
                c(f.origin) + e.scale(rho) + c(f.z).scale(v * ca),
                e.times(ca) - c(f.z).times(sa),
            )
        }
        Surface::Sphere(s) => {
            let f = &s.frame;
            let e = radial(f);
            let n = e.scale(v.cos()) + c(f.z).scale(v.sin());
            (c(f.origin) + n.times(s.radius), n)
        }
        Surface::Torus(s) => {
            let f = &s.frame;
            let e = radial(f);
            let n = e.scale(v.cos()) + c(f.z).scale(v.sin());
            (c(f.origin) + e.times(s.major) + n.times(s.minor), n)
        }
        _ => return None,
    };
    // The natural normal turns over past a cone's apex or a torus's axis: the surface's own says
    // which way it faces.
    let own = s.normal(u.value(), v.value());
    Some(if own.dot(n.value()) < 0.0 {
        (p, -n)
    } else {
        (p, n)
    })
}

/// A grazing curve's closed form ([`CharMap`]'s kinds that have one), with what it reads of the
/// face: a plane's line by its point nearest `center`, an affine rate's zero along `v` between the
/// face's two bounds `v`, a harmonic rate's branch, or a cylinder's or cone's branch across its
/// rulings; of a torus that grazes along whole meridians throughout, one of them
/// ([`super::whole`]); or, where a carve asks for it, the boxes a curve with no closed form is solved in.
#[derive(Clone, Debug)]
pub(in crate::sweep::solid) enum ClosedForm {
    Line {
        center: Vec2,
    },
    Linear {
        v: (f64, f64),
    },
    Harmonic {
        half: bool,
    },
    Across {
        minus: bool,
    },
    /// Where the rate is a product at every instant ([`super::ruled`]), the circle that grazes and
    /// each of the two rulings that do.
    Circle,
    Ruling {
        minus: bool,
    },
    Meridian {
        half: bool,
    },
    /// Of a torus that grazes along two whole meridians at every instant ([`super::whole`]), each of the
    /// two whole parallels that do too.
    Parallel {
        half: bool,
    },
    /// About a place and an instant at which a whole circle grazes, by the chart that solves both
    /// ([`super::pole`]).
    Round(super::Pole),
    Solved(std::sync::Arc<crate::sweep::solid::trim::sheets::spline::Boxes>),
}

/// The curve's point in the face's parameters as jets, at the place `x` (a jet) along it, under
/// the body twist `(ω, V)` (jets), on `surface` whose outward side `out` says: the closed forms
/// [`CharMap::uv`] reads, each derivative carried. `None` where the surface has no jet.
pub(in crate::sweep::solid) fn closed_uv(
    form: &ClosedForm,
    surface: &Surface,
    out: f64,
    (omega, vel): (Jet3, Jet3),
    xj: Jet,
) -> Option<(Jet, Jet)> {
    let rate =
        |u: Jet, v: Jet| surface_jet(surface, u, v).map(|(p, n)| n.dot(omega.cross(p) + vel) * out);
    let k = Jet::constant;
    match *form {
        ClosedForm::Line { center } => {
            let c = rate(k(0.0), k(0.0))?;
            let a = rate(k(1.0), k(0.0))? - c;
            let b = rate(k(0.0), k(1.0))? - c;
            let l = (a * a + b * b).sqrt();
            let g = a * center.x + b * center.y + c;
            let (mx, my) = (a / l, b / l);
            let (fx, fy) = (k(center.x) - mx * (g / l), k(center.y) - my * (g / l));
            // `dir = m.perp() = (−m.y, m.x)`.
            Some((fx - my * xj, fy + mx * xj))
        }
        ClosedForm::Linear { v: (v0, v1) } => {
            let g0 = rate(xj, k(v0))?;
            let g1 = rate(xj, k(v1))?;
            Some((xj, k(v0) - g0 * (v1 - v0) / (g1 - g0)))
        }
        ClosedForm::Harmonic { half } => {
            let a = rate(xj, k(0.0))?;
            let b = rate(xj, k(FRAC_PI_2))?;
            Some((xj, Jet::atan2(-a, b) + if half { PI } else { 0.0 }))
        }
        ClosedForm::Across { minus } => {
            let g0 = rate(k(0.0), xj)?;
            let g1 = rate(k(FRAC_PI_2), xj)?;
            let g2 = rate(k(PI), xj)?;
            let c = (g0 + g2) * 0.5;
            let (a, b) = ((g0 - g2) * 0.5, g1 - c);
            let r = (a * a + b * b).sqrt();
            let (mid, off) = (Jet::atan2(b, a), (-c / r).acos());
            Some((if minus { mid - off } else { mid + off }, xj))
        }
        ClosedForm::Circle => Some((xj, ruled::circle(surface, (omega, vel))?)),
        ClosedForm::Ruling { minus } => Some((ruled::ruling(surface, (omega, vel), minus)?, xj)),
        ClosedForm::Meridian { half } => {
            let Surface::Torus(t) = surface else {
                return None;
            };
            let c = Jet3::constant;
            let w = omega.cross(c(t.frame.origin)) + vel;
            let turn = if half { PI } else { 0.0 };
            let way = Jet::atan2(w.dot(c(t.frame.y)), w.dot(c(t.frame.x)));
            Some((way + FRAC_PI_2 + turn, xj))
        }
        ClosedForm::Parallel { half } => {
            let Surface::Torus(t) = surface else {
                return None;
            };
            let (along, bend) = whole::parallels(t, (omega, vel));
            Some((xj, Jet::atan2(along, bend) + if half { PI } else { 0.0 }))
        }
        ClosedForm::Round(_) | ClosedForm::Solved(_) => None,
    }
}

#[derive(Clone, Copy, Debug)]
enum Kind {
    Line,
    Linear,
    /// The branch `atan2(−a, b)`, or the one half a turn of `v` on from it.
    Harmonic {
        half: bool,
    },
    /// On a cylinder or cone whose curves run nearly along its rulings, the curve by its `v`: at
    /// each `v` the rate is `a cos u + b sin u + c`, zero at `u = atan2(b, a) ± acos(−c / √(a² +
    /// b²))`, one branch each sign.
    Across {
        minus: bool,
    },
    /// Where the face has a [`Graph`](super::Graph), the parameter `along` solved inside the
    /// sheets of its curve `part`, which rise along it where `rising` and fall where not, the
    /// coordinate the other. Each sheet proves the rate monotone along `along` over its box, so
    /// where it changes sign between the box's two sides it has the one zero between, found to
    /// rounding.
    Solved {
        along: usize,
        rising: bool,
        part: usize,
    },
}

/// Whether the grazing curves of face `f`, a cylinder or cone, run nearly along its rulings: over
/// the span its curve's `v` lies on the face over less than a tenth of the face's `u`.
fn steep(ctx: &Ctx, f: usize) -> bool {
    let face = &ctx.faces[f];
    let (lo, hi) = (face.dom.lo, face.dom.hi);
    let (n, m) = (16, 64);
    let mut on = 0usize;
    let (mut change, mut size) = (0.0, 0.0);
    for i in 0..=n {
        let tau = ctx.span.0 + (ctx.span.1 - ctx.span.0) * i as f64 / n as f64;
        let tw = ctx.twist(tau);
        let rate = |u: f64, v: f64| {
            let p = face.surface.eval(u, v);
            face.surface.normal(u, v).dot(tw.at(p))
        };
        for j in 0..m {
            let u = lo.x + (hi.x - lo.x) * (j as f64 + 0.5) / m as f64;
            let (g0, g1) = (rate(u, lo.y), rate(u, hi.y));
            if g0 * g1 <= 0.0 {
                on += 1;
            }
            change += (g1 - g0).abs();
            size += g0.abs() + g1.abs();
        }
    }
    // A rate the same all along each ruling grazes along whole rulings.
    change <= 1e-9 * size || (on > 0 && (on as f64) < 0.1 * ((n + 1) * m) as f64)
}

/// The most steps of Newton's a curve is carried past an end of its solved parameter by: a stop,
/// not a setting. The steps near a simple zero by squares, so they are down to rounding in a few;
/// where they are not by this many the curve is not carried on there, and no point is given.
const NEWTON: usize = 64;

/// The grazing curve of face `face` over the span.
pub(super) struct CharMap<'c, 'a> {
    ctx: &'c Ctx<'a>,
    face: usize,
    kind: Kind,
    centre: Vec2,
    /// At each end of the span where the motion keeps the face in its own surface, the rate of
    /// change of the velocity, whose grazing curve is the limit of the face's there.
    ends: [Option<Twist>; 2],
}

impl<'c, 'a> CharMap<'c, 'a> {
    /// The grazing curves of face `f`. A torus whose rate's two coefficients vanish together at
    /// some `u` and `τ`, where it grazes along a whole meridian and its curves' `v` turns once
    /// round about that place, is refused. `still` is the instant inside the span the motion holds
    /// the face in its own surface at, if there is one: past it all the face's rates change sign.
    pub(super) fn of(
        ctx: &'c Ctx<'a>,
        f: usize,
        still: Option<f64>,
    ) -> Result<Vec<CharMap<'c, 'a>>> {
        let face = &ctx.faces[f];
        let (span, len) = (ctx.span, ctx.span.1 - ctx.span.0);
        let end = |held: bool, tau: f64, len: f64| {
            (held && super::held(ctx.body, ctx.motion, ctx.size, face.id, tau))
                .then(|| super::turning(ctx.motion, tau, len))
        };
        let ends = [
            end(ctx.bounds.held.0, span.0, len),
            end(ctx.bounds.held.1, span.1, -len),
        ];
        let kinds = match (&face.graph, &face.surface) {
            (Some(g), _) => {
                if ends.iter().any(Option::is_some) {
                    return Err(Error::Unsupported(
                        "a sweep along a motion whose velocity changes on the body, of a face \
                         with no closed-form grazing curve that moves within its own surface at \
                         an end of a span"
                            .into(),
                    ));
                }
                // One curve for each part of the graph, in the order the parts are counted.
                let mut kinds = Vec::new();
                for (sheet, &part) in g.funnel.sheets.iter().zip(&g.parts) {
                    if part == kinds.len() {
                        kinds.push(Kind::Solved {
                            along: g.along,
                            rising: sheet.rising,
                            part,
                        });
                    }
                }
                kinds
            }
            (None, surface) => CharMap::closed_kinds(ctx, f, surface),
        };
        let maps: Vec<CharMap> = kinds
            .into_iter()
            .map(|kind| CharMap {
                ctx,
                face: f,
                kind,
                centre: (face.dom.lo + face.dom.hi) * 0.5,
                ends,
            })
            .collect();
        // A sphere's two branches trace one great circle, each whole: the other's point at `u` is
        // its antipode, this one's at `u + π`, as `atan2(−y, x) = −atan2(y, x)`. The branch to
        // sweep is the one whose `v` stays a latitude, between −π/2 and π/2: the first where the
        // rate's coefficient along the axis, `z·W`, is positive, the other where negative. Where it
        // changes sign over the span, the circle runs over a pole, where the curve's `u` has no
        // value, and the sweep is refused.
        let maps = match (&face.surface, maps.first()) {
            (Surface::Sphere(_), Some(m)) => {
                let n = 32;
                let signs: Vec<bool> = (0..=n)
                    .map(|k| span.0 + len * k as f64 / n as f64)
                    .map(|t| m.coefficients(t, 0.0).y * still.map_or(1.0, |at| t - at))
                    .filter(|b| *b != 0.0)
                    .map(|b| b > 0.0)
                    .collect();
                match signs.first() {
                    Some(&up) if signs.iter().all(|&s| s == up) => maps
                        .into_iter()
                        .filter(|m| matches!(m.kind, Kind::Harmonic { half } if half != up))
                        .collect(),
                    _ => {
                        return Err(Error::Unsupported(
                            "a sweep along a motion whose velocity changes on the body, of a \
                             sphere whose grazing circle runs over a pole within a span"
                                .into(),
                        ));
                    }
                }
            }
            _ => maps,
        };
        if let Some(m) = maps.first()
            && matches!(m.kind, Kind::Harmonic { .. })
            && m.meridian()?
        {
            return Err(Error::Unsupported(
                "a sweep along a motion whose velocity changes on the body, of a torus that grazes \
                 along a whole meridian"
                    .into(),
            ));
        }
        Ok(maps)
    }

    /// The kinds of the closed-form curves of face `f`, on `surface`.
    fn closed_kinds(ctx: &Ctx, f: usize, surface: &Surface) -> Vec<Kind> {
        match surface {
            Surface::Plane(_) => vec![Kind::Line],
            Surface::Cylinder(_) | Surface::Cone(_) if steep(ctx, f) => {
                vec![Kind::Across { minus: false }, Kind::Across { minus: true }]
            }
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Extrusion(_) => vec![Kind::Linear],
            // A sphere's rate is `n·W` for `W` its center's velocity, `cos v (e(u)·W) + sin v (z·W)`:
            // a torus's, which it is with no major radius.
            Surface::Sphere(_) | Surface::Torus(_) => vec![
                Kind::Harmonic { half: false },
                Kind::Harmonic { half: true },
            ],
            _ => Vec::new(),
        }
    }

    /// The torus rate's coefficients `(a, b)` at `u` at `tau`.
    fn coefficients(&self, tau: f64, u: f64) -> Vec2 {
        Vec2::new(
            self.rate(tau, Vec2::new(u, 0.0)),
            self.rate(tau, Vec2::new(u, FRAC_PI_2)),
        )
    }

    /// Whether the face grazes along a whole meridian over the span, at an end of it too, proved
    /// as [`funnel::meridians`] does.
    fn meridian(&self) -> Result<bool> {
        let face = &self.ctx.faces[self.face];
        let Surface::Torus(t) = &face.surface else {
            return Ok(false);
        };
        let span = self.ctx.span;
        let found = funnel::meridians(
            &crate::ctx::Ctx::NONE,
            t,
            (face.dom.lo.x, face.dom.hi.x),
            self.ctx.motion,
            span,
        )?;
        Ok(!found.is_empty())
    }

    fn surface(&self) -> &Surface {
        &self.ctx.faces[self.face].surface
    }

    /// The period the coordinate closes round with where the face spans a whole one of it: the
    /// plane's two sides along `x` are then one seam.
    pub(super) fn period(&self) -> Option<f64> {
        let (lo, hi) = self.range();
        let p = match self.kind {
            Kind::Line => None,
            Kind::Linear | Kind::Harmonic { .. } => self.surface().u_period(),
            Kind::Across { .. } => self.surface().v_period(),
            Kind::Solved { along: 1, .. } => self.surface().u_period(),
            Kind::Solved { .. } => self.surface().v_period(),
        }?;
        ((hi - lo - p).abs() <= 1e-9 * p).then_some(p)
    }

    /// The face's seam along the parameter the plane does not hold, where the face spans a whole
    /// period of it: which parameter (0 for `u`, 1 for `v`), its value there and the period. The
    /// face meets itself along that seam, whose grazing curve runs through the plane wherever the
    /// curve of the instant crosses it, rather than along one of the plane's bounds.
    pub(super) fn seam(&self) -> Option<(usize, f64, f64)> {
        let s = self.surface();
        let dom = &self.ctx.faces[self.face].dom;
        let (i, p, lo, hi) = match self.kind {
            Kind::Line => return None,
            Kind::Linear | Kind::Harmonic { .. } | Kind::Solved { along: 1, .. } => {
                (1, s.v_period()?, dom.lo.y, dom.hi.y)
            }
            Kind::Across { .. } | Kind::Solved { .. } => (0, s.u_period()?, dom.lo.x, dom.hi.x),
        };
        ((hi - lo - p).abs() <= 1e-9 * p).then_some((i, lo, p))
    }

    /// The face's surface, in the body's frame.
    pub(super) fn surface_of(&self) -> &Surface {
        self.surface()
    }

    /// The rate the face moves outward at `uv` at `tau`.
    fn rate(&self, tau: f64, uv: Vec2) -> f64 {
        let s = self.surface();
        let p = s.eval(uv.x, uv.y);
        s.normal(uv.x, uv.y).dot(self.twist(tau).at(p)) * self.ctx.faces[self.face].out
    }

    /// The velocity at `tau`, or at an end where the face moves within its own surface, its rate
    /// of change: there the velocity is the rounding of terms that cancel, and its grazing curve
    /// would jump from the one just inside.
    pub(super) fn twist(&self, tau: f64) -> Twist {
        let (span, len) = (self.ctx.span, self.ctx.span.1 - self.ctx.span.0);
        let hair = 1e-9 * len;
        match self.ends {
            [Some(tw), _] if tau <= span.0 + hair => tw,
            [_, Some(tw)] if tau >= span.1 - hair => tw,
            _ => self.ctx.motion.body_twist(tau),
        }
    }

    /// A plane's line at `tau`: its point nearest the face's middle and its direction.
    fn line(&self, tau: f64) -> Option<(Vec2, Vec2)> {
        let c = self.rate(tau, Vec2::ZERO);
        let a = self.rate(tau, Vec2::new(1.0, 0.0)) - c;
        let b = self.rate(tau, Vec2::new(0.0, 1.0)) - c;
        let l = a.hypot(b);
        let g = a * self.centre.x + b * self.centre.y + c;
        if l <= 1e-12 * (g.abs() + c.abs()) || l <= 1e-300 {
            return None;
        }
        let m = Vec2::new(a / l, b / l);
        Some((self.centre - m * (g / l), m.perp()))
    }

    /// The curve's point at `x` at `tau`, in the face's parameters.
    pub(super) fn uv(&self, tau: f64, x: f64) -> Option<Vec2> {
        match self.kind {
            Kind::Line => {
                let (foot, dir) = self.line(tau)?;
                Some(foot + dir * x)
            }
            Kind::Linear => {
                let dom = &self.ctx.faces[self.face].dom;
                let (v0, v1) = (dom.lo.y, dom.hi.y);
                let g0 = self.rate(tau, Vec2::new(x, v0));
                let g1 = self.rate(tau, Vec2::new(x, v1));
                if (g1 - g0).abs() <= 1e-300 {
                    return None;
                }
                Some(Vec2::new(x, v0 - g0 * (v1 - v0) / (g1 - g0)))
            }
            Kind::Harmonic { half } => {
                let c = self.coefficients(tau, x);
                if c.norm() <= 1e-300 {
                    return None;
                }
                Some(Vec2::new(
                    x,
                    (-c.x).atan2(c.y) + if half { PI } else { 0.0 },
                ))
            }
            Kind::Across { minus } => {
                let u = self.across(tau, x)?;
                Some(Vec2::new(if minus { u.1 } else { u.0 }, x))
            }
            Kind::Solved {
                along,
                rising,
                part,
            } => self.continued(tau, x, (along, part), rising),
        }
    }

    /// [`CharMap::solved`], carried on past where the curve's boxes reach. A surface fitted to the
    /// curve's sweep is fitted over a whole box of the plane, and asks for the curve where the
    /// graph does not hold it: a rounding past the face's own parameters or the span's instants,
    /// where a side of the face's sweep ends there, and past the instant the curve leaves the face
    /// through an end of the parameter it is solved along. The graph is proved inside its boxes
    /// alone, so there the curve is carried on along its tangent, which the fit can follow: where
    /// the rate `g` is zero along the curve, the solved parameter moves by `−g_x / g_y` for each
    /// step of the coordinate and by `−g_τ / g_y` for each step of the instant; and where the
    /// curve has left through an end of the solved parameter, it is the zero of the rate past
    /// that end, where the surface runs on, found by Newton's steps from the end. The rate's
    /// derivatives are the exact ones the funnel's bounds are of ([`funnel::rate_d1`]). `None`
    /// where the steps find no such zero, or the surface has no tangent plane.
    fn continued(&self, tau: f64, x: f64, of: (usize, usize), rising: bool) -> Option<Vec2> {
        if let Some(on) = self.solved(tau, x, of, rising) {
            return Some(on);
        }
        let g = self.ctx.faces[self.face].graph.as_ref()?;
        let (along, other) = (of.0, 1 - of.0);
        // How far the curve's boxes reach: in the coordinate, the solved parameter, the instant.
        let axes = [other, along, 2];
        let mut reach: Option<[(f64, f64); 3]> = None;
        for (sh, _) in g
            .funnel
            .sheets
            .iter()
            .zip(&g.parts)
            .filter(|x| *x.1 == of.1)
        {
            let r = reach.get_or_insert(axes.map(|k| (sh.lo[k], sh.hi[k])));
            for (r, k) in r.iter_mut().zip(axes) {
                *r = (r.0.min(sh.lo[k]), r.1.max(sh.hi[k]));
            }
        }
        let reach = reach?;
        let (c, t) = (
            x.clamp(reach[0].0, reach[0].1),
            tau.clamp(reach[2].0, reach[2].1),
        );
        let step = |k: usize, h: f64| {
            if k == 0 {
                Vec2::new(h, 0.0)
            } else {
                Vec2::new(0.0, h)
            }
        };
        // The motion at the instant, with its rate, which the rate's derivatives are read from.
        let tw = funnel::twist(self.ctx.motion, D::var(t, t))?;
        let s = self.surface();
        let on = match self.solved(t, c, of, rising) {
            Some(on) => on,
            None => {
                // The rate as the graph reads it, turned to rise along the solved parameter.
                let turn = if rising { 1.0 } else { -1.0 };
                let line = |y: f64| step(other, c) + step(along, y);
                let rate = |y: f64| {
                    let uv = line(y);
                    turn * funnel::rate(s, self.ctx.motion, uv.x, uv.y, t)
                };
                let (lo, hi) = reach[1];
                // Positive at the low end, the zero is below it; negative at the high end, above.
                let end = if rate(lo) > 0.0 {
                    lo
                } else if rate(hi) < 0.0 {
                    hi
                } else {
                    return None;
                };
                // Newton's steps from that end, to the zero the curve runs on to past it, where
                // the surface does: the same curve, as smooth past the end as before it. No
                // further from the end than the boxes reach along the parameter, and nowhere
                // the rate does not rise: past either the curve is not carried on.
                let far = hi - lo;
                let mut y = end;
                let mut settled = false;
                for _ in 0..NEWTON {
                    let (g, d) = funnel::rate_d1(s, &tw, line(y))?;
                    let slope = turn * d[along];
                    if slope <= 0.0 {
                        return None;
                    }
                    let next = y - turn * g / slope;
                    if (next - end).abs() > far {
                        return None;
                    }
                    let moved = (next - y).abs();
                    y = next;
                    // The step just taken, which bounds what is left once the steps shrink by
                    // squares, is within the rounding of the parameter it moves.
                    if moved <= 4.0 * f64::EPSILON * (y.abs() + far) {
                        settled = true;
                        break;
                    }
                }
                if !settled {
                    return None;
                }
                line(y)
            }
        };
        if t == tau && c == x {
            return Some(on);
        }
        let (_, d) = funnel::rate_d1(s, &tw, on)?;
        let (gy, gx, drift) = (d[along], d[other], d[2]);
        if gy == 0.0 {
            return None;
        }
        let y = -(gx * (x - c) + drift * (tau - t)) / gy;
        Some(on + step(other, x - c) + step(along, y))
    }

    /// The curve of the face's graph that its point `uv` at `tau` is on, among those of the sense
    /// `rising` along `along`: the one whose sheet holds the point, or is nearest it where the
    /// point is a rounding outside them all.
    fn part_at(&self, tau: f64, uv: Vec2, along: usize, rising: bool) -> Option<usize> {
        let g = self.ctx.faces[self.face].graph.as_ref()?;
        let p = [uv.x, uv.y, tau];
        g.funnel
            .sheets
            .iter()
            .zip(&g.parts)
            .filter(|(sh, _)| sh.along == along && sh.rising == rising)
            .min_by(|a, b| a.0.beyond(p).total_cmp(&b.0.beyond(p)))
            .map(|(_, &part)| part)
    }

    /// The sign of the rate's slope along `along` at the face's point `uv` at `tau`, as a sheet
    /// that holds the point proves it, else as the slope there reads.
    fn slope(&self, tau: f64, uv: Vec2, along: usize) -> Option<f64> {
        let g = self.ctx.faces[self.face].graph.as_ref()?;
        let p = [uv.x, uv.y, tau];
        if let Some(sh) =
            g.funnel.sheets.iter().find(|sh| {
                sh.along == along && (0..3).all(|k| sh.lo[k] <= p[k] && p[k] <= sh.hi[k])
            })
        {
            return Some(if sh.rising { 1.0 } else { -1.0 });
        }
        let h = 1e-6;
        let step = if along == 0 {
            Vec2::new(h, 0.0)
        } else {
            Vec2::new(0.0, h)
        };
        Some(self.rate(tau, uv + step) - self.rate(tau, uv - step))
            .map(|d| d * self.ctx.faces[self.face].out)
    }

    /// The curve's point at `x` at `tau` where the face's graph gives it ([`Kind::Solved`]): the
    /// one zero of the rate along `along` in a sheet of the curve `part` that holds `x` and `tau`
    /// and changes sign across it, rising or falling as `rising` says. `None` where no sheet
    /// holds one, or where two sheets hold different ones.
    fn solved(
        &self,
        tau: f64,
        x: f64,
        (along, part): (usize, usize),
        rising: bool,
    ) -> Option<Vec2> {
        let g = self.ctx.faces[self.face].graph.as_ref()?;
        let other = 1 - along;
        let s = self.surface();
        let tw = self.ctx.motion.body_twist(tau);
        let at = |y: f64| {
            if along == 0 {
                Vec2::new(y, x)
            } else {
                Vec2::new(x, y)
            }
        };
        // The rate at a point of the line: the normal's part of the velocity there.
        let rate = |y: f64| {
            let uv = at(y);
            let (p, normal) = s.eval_with_normal(uv.x, uv.y);
            normal.dot(tw.at(p))
        };
        let mut found: Option<f64> = None;
        for (sh, &of) in g.funnel.sheets.iter().zip(&g.parts) {
            if of != part
                || sh.along != along
                || sh.rising != rising
                || x < sh.lo[other]
                || x > sh.hi[other]
                || tau < sh.lo[2]
                || tau > sh.hi[2]
            {
                continue;
            }
            let (a, b) = (sh.lo[along], sh.hi[along]);
            let (fa, fb) = (rate(a), rate(b));
            let brackets = if rising {
                fa <= 0.0 && fb >= 0.0
            } else {
                fa >= 0.0 && fb <= 0.0
            };
            if !brackets {
                continue;
            }
            let y = if fa == 0.0 {
                a
            } else if fb == 0.0 {
                b
            } else {
                crate::sweep::solid::trim::brent::root(&mut |y| rate(y), (a, fa), (b, fb), 0.0)
            };
            match found {
                None => found = Some(y),
                // The same zero, on the side two sheets share.
                Some(f) if (f - y).abs() <= 16.0 * f64::EPSILON * (b - a + f.abs()) => {}
                Some(_) => return None,
            }
        }
        found.map(at)
    }

    /// At `v`, the two `u` the rate `a cos u + b sin u + c` of a cylinder or cone vanishes at.
    fn across(&self, tau: f64, v: f64) -> Option<(f64, f64)> {
        let g0 = self.rate(tau, Vec2::new(0.0, v));
        let g1 = self.rate(tau, Vec2::new(FRAC_PI_2, v));
        let g2 = self.rate(tau, Vec2::new(PI, v));
        let c = 0.5 * (g0 + g2);
        let (a, b) = (0.5 * (g0 - g2), g1 - c);
        let r = a.hypot(b);
        if r <= 1e-300 || c.abs() > r {
            return None;
        }
        let (mid, off) = (b.atan2(a), (-c / r).acos());
        Some((mid + off, mid - off))
    }

    /// The curve's point at `x` at `tau` in the face's parameters, as jets in `tau` (variable 0)
    /// and `x` (variable 1), by the closed forms [`CharMap::uv`] reads, the velocity a jet too.
    /// `None` where those do not hold, at an end where the face moves within its own surface,
    /// or where the motion's velocity has no jet.
    pub(super) fn uv_jet(&self, tau: f64, x: f64) -> Option<(Jet, Jet)> {
        // The searches for folds that read these are held to motions of turns and slides: one that
        // keeps its curve at one place of the face, as a drum carried upright, has them all along.
        if self.ctx.motion.rides() {
            return None;
        }
        let (span, len) = (self.ctx.span, self.ctx.span.1 - self.ctx.span.0);
        let hair = 1e-9 * len;
        if (self.ends[0].is_some() && tau <= span.0 + hair)
            || (self.ends[1].is_some() && tau >= span.1 - hair)
        {
            return None;
        }
        let (t, xj) = (Jet::var(0, tau), Jet::var(1, x));
        let (omega, vel) = self.ctx.motion.body_twist_jet(t)?;
        let form = self.closed_form()?;
        closed_uv(
            &form,
            self.surface(),
            self.ctx.faces[self.face].out,
            (omega, vel),
            xj,
        )
    }

    /// The closed form this curve is read by, with what it needs of the face: `None` for a curve
    /// solved inside the face's graph.
    pub(super) fn closed_form(&self) -> Option<ClosedForm> {
        let dom = &self.ctx.faces[self.face].dom;
        Some(match self.kind {
            Kind::Line => ClosedForm::Line {
                center: self.centre,
            },
            Kind::Linear => ClosedForm::Linear {
                v: (dom.lo.y, dom.hi.y),
            },
            Kind::Harmonic { half } => ClosedForm::Harmonic { half },
            Kind::Across { minus } => ClosedForm::Across { minus },
            Kind::Solved { .. } => return None,
        })
    }

    /// Whether the motion holds the face in its own surface at an end of the span, where the
    /// curve is read from the velocity's rate of change rather than the velocity.
    pub(super) fn held_ends(&self) -> bool {
        self.ends.iter().any(Option::is_some)
    }

    /// The face's point and outward normal at the jets `uv`, in the body's frame.
    pub(super) fn point_jet(&self, uv: (Jet, Jet)) -> Option<(Jet3, Jet3)> {
        let (p, n) = surface_jet(self.surface(), uv.0, uv.1)?;
        Some((p, n.times(self.ctx.faces[self.face].out)))
    }

    /// Whether the face's point `uv` lies on this curve rather than the face's other one.
    pub(super) fn holds(&self, tau: f64, uv: Vec2) -> bool {
        let gap = |a: f64, b: f64| {
            let d = (a - b).rem_euclid(TAU);
            d.min(TAU - d)
        };
        match self.kind {
            Kind::Harmonic { .. } => self
                .uv(tau, uv.x)
                .is_some_and(|on| gap(uv.y, on.y) <= FRAC_PI_2),
            Kind::Across { minus } => self.across(tau, uv.y).is_some_and(|(p, m)| {
                let (mine, other) = if minus { (m, p) } else { (p, m) };
                gap(uv.x, mine) <= gap(uv.x, other)
            }),
            Kind::Solved {
                along,
                rising,
                part,
            } => {
                self.slope(tau, uv, along)
                    .is_some_and(|d| (d > 0.0) == rising)
                    && self.part_at(tau, uv, along, rising) == Some(part)
            }
            _ => true,
        }
    }

    /// The curve's point at `x` at `tau`, on the body.
    pub(super) fn point(&self, tau: f64, x: f64) -> Option<Point3> {
        let uv = self.uv(tau, x)?;
        let s = self.surface();
        if let (Kind::Solved { .. }, Surface::Nurbs(n)) = (self.kind, s) {
            // Past its own parameters a spline surface has no point: its tangent plane at their
            // side carries the curve on.
            let ((u0, u1), (v0, v1)) = n.domain();
            let on = Vec2::new(uv.x.clamp(u0, u1), uv.y.clamp(v0, v1));
            if on != uv {
                let (p, su, sv) = s.d1(on.x, on.y);
                return Some(p + su * (uv.x - on.x) + sv * (uv.y - on.y));
            }
        }
        Some(s.eval(uv.x, uv.y))
    }

    /// The coordinate of the face's point `uv`, on the curve at `tau`.
    pub(super) fn coord(&self, tau: f64, uv: Vec2) -> Option<f64> {
        match self.kind {
            Kind::Line => {
                let (foot, dir) = self.line(tau)?;
                Some((uv - foot).dot(dir))
            }
            Kind::Linear | Kind::Harmonic { .. } | Kind::Solved { along: 1, .. } => Some(uv.x),
            Kind::Across { .. } | Kind::Solved { .. } => Some(uv.y),
        }
    }

    /// The range of the coordinate the face spans.
    pub(super) fn range(&self) -> (f64, f64) {
        match self.kind {
            Kind::Line => {
                let s = 2.0 * self.ctx.size.max(1.0);
                (-s, s)
            }
            Kind::Linear | Kind::Harmonic { .. } | Kind::Solved { along: 1, .. } => {
                let dom = &self.ctx.faces[self.face].dom;
                (dom.lo.x, dom.hi.x)
            }
            Kind::Across { .. } | Kind::Solved { .. } => {
                let dom = &self.ctx.faces[self.face].dom;
                (dom.lo.y, dom.hi.y)
            }
        }
    }

    /// The rate's change along the velocity at the curve's point `uv` at `tau`, less its change
    /// with `tau` there: the gradient of the rate along the way the curve's point on the body moves
    /// relative to the body, `V` plus the curve's own drift over the face (which takes up `−∂g/∂τ`
    /// as the rate stays zero on it). Positive where the swept face leaves the curve toward the
    /// side of the face the motion carries inward.
    pub(super) fn rise(&self, tau: f64, uv: Vec2) -> f64 {
        let dt = 1e-6 * (self.ctx.span.1 - self.ctx.span.0);
        let drift = (self.rate(tau + dt, uv) - self.rate(tau - dt, uv)) / (2.0 * dt);
        self.along_velocity(tau, uv) - drift
    }

    fn along_velocity(&self, tau: f64, uv: Vec2) -> f64 {
        let s = self.surface();
        let (p, su, sv) = s.d1(uv.x, uv.y);
        let vel = self.twist(tau).at(p);
        // The velocity in the face's parameters, by least squares on its two tangents.
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let (r, t) = (vel.dot(su), vel.dot(sv));
        let det = a * c - b * b;
        if det.abs() <= 1e-300 {
            return 0.0;
        }
        let du = (c * r - b * t) / det;
        let dv = (a * t - b * r) / det;
        let h = 1e-6;
        let gu = (self.rate(tau, uv + Vec2::new(h, 0.0)) - self.rate(tau, uv - Vec2::new(h, 0.0)))
            / (2.0 * h);
        let gv = (self.rate(tau, uv + Vec2::new(0.0, h)) - self.rate(tau, uv - Vec2::new(0.0, h)))
            / (2.0 * h);
        du * gu + dv * gv
    }

    /// The face's outward normal at `uv`.
    pub(super) fn normal(&self, uv: Vec2) -> Vec3 {
        self.surface().normal(uv.x, uv.y) * self.ctx.faces[self.face].out
    }

    // The map's plane read through its points alone: callers never take a coordinate of the plane
    // for the instant, so a map whose plane has other coordinates serves them as well.

    /// The instant at the plane's point `q`.
    pub(super) fn tau(&self, q: Vec2) -> f64 {
        q.x
    }

    /// The plane's corners: the span by the coordinate's range.
    pub(super) fn bounds(&self) -> (Vec2, Vec2) {
        let (span, range) = (self.ctx.span, self.range());
        (Vec2::new(span.0, range.0), Vec2::new(span.1, range.1))
    }

    /// The instants of the span's ends where the motion holds this face in its own surface, so its
    /// rate vanishes all over it, as the sweep's end cuts and this map's curves there take it to:
    /// the ends the cusp search reads through `F̃` ([`roots`]), whose bounds rest on it.
    pub(super) fn still_ends(&self) -> [Option<f64>; 2] {
        let span = self.ctx.span;
        [self.ends[0].map(|_| span.0), self.ends[1].map(|_| span.1)]
    }

    /// Whether each of the plane's two ends along its first coordinate lies at an end of the span
    /// where the face moves within its own surface, where the curve is read a hair inside.
    pub(super) fn held(&self) -> (bool, bool) {
        self.ctx.bounds.held
    }

    /// The face's point at the plane's point `q`, in its parameters.
    pub(super) fn uv_at(&self, q: Vec2) -> Option<Vec2> {
        self.uv(q.x, q.y)
    }

    /// The face's point at the plane's point `q`, on the body.
    pub(super) fn point_at(&self, q: Vec2) -> Option<Point3> {
        self.point(q.x, q.y)
    }

    /// The plane's point where the curve at `tau` passes the face's point `uv`.
    pub(super) fn plane_of(&self, tau: f64, uv: Vec2) -> Option<Vec2> {
        Some(Vec2::new(tau, self.coord(tau, uv)?))
    }

    /// The sheet's point and the face's outward normal at the plane's point `q`, carried to where
    /// the body is then, as jets in the plane's two coordinates (variables 0 and 1). `None` where
    /// [`CharMap::uv_jet`] or the motion's pose has none.
    pub(super) fn sheet_jet(&self, q: Vec2) -> Option<(Jet3, Jet3)> {
        let uv = self.uv_jet(q.x, q.y)?;
        let (p, n) = self.point_jet(uv)?;
        let pose = self.ctx.motion.pose_jet(Jet::var(0, q.x))?;
        Some((pose.point(p), pose.vector(n)))
    }

    /// The face's point `(u, v, τ)` along the segment of the plane from `q0` to `q1`, over the
    /// piece `s` of it, each with its derivative along the segment: by the closed forms of a plane's
    /// line and of a rate affine along `v`, else where the rate vanishes along the coordinate the
    /// plane does not hold, proved the one zero in an interval by Krawczyk's test with the segment's
    /// parameter in the piece (R. Krawczyk, Computing 4, 1969; Moore, Kearfott and Cloud, sec. 8.4).
    /// `None` where the test fails over the piece. `still`, a held end of the span and whether it is
    /// the span's end rather than its start, where the curve is read as the zero set of `F̃`
    /// ([`roots`]).
    pub(super) fn enclose(
        &self,
        q0: Vec2,
        q1: Vec2,
        still: Option<(f64, bool)>,
        s: Iv,
    ) -> Option<[D; 3]> {
        let d = q1 - q0;
        let coord = |o: f64, k: f64| D {
            v: Iv::point(o).add(s.scale(k)),
            d: Iv::point(k),
        };
        let (first, second) = (coord(q0.x, d.x), coord(q0.y, d.y));
        let surface = self.surface();
        let out = self.ctx.faces[self.face].out;
        let center = surface.eval(self.centre.x, self.centre.y);
        let k = D::constant;
        match self.kind {
            Kind::Line => {
                // The line's direction follows the rate's gradient: `F̃` has `F`'s sign inside the
                // span, so it gives the same line the same way.
                let tw = self.twist_over(first, still, center)?;
                let f = |u: f64, v: f64| -> Option<D> {
                    let p = roots::Patch::of(surface, k(u), k(v))?;
                    Some(roots::rates(&p, &tw, still.is_some()).f.scale(out))
                };
                let c = f(0.0, 0.0)?;
                let a = f(1.0, 0.0)?.sub(c);
                let b = f(0.0, 1.0)?.sub(c);
                let l2 = a.mul(a).add(b.mul(b));
                let (inv_l2, inv_l) = (l2.recip()?, l2.sqrt()?.recip()?);
                let g = a.scale(self.centre.x).add(b.scale(self.centre.y)).add(c);
                let x = second;
                // `foot + dir·x`, `foot = centre − (a, b)·g/l²`, `dir = (−b, a)/l`.
                let u = a
                    .mul(g)
                    .mul(inv_l2)
                    .neg()
                    .sub(b.mul(x).mul(inv_l))
                    .plus(self.centre.x);
                let v = b
                    .mul(g)
                    .mul(inv_l2)
                    .neg()
                    .add(a.mul(x).mul(inv_l))
                    .plus(self.centre.y);
                Some([u, v, first])
            }
            Kind::Linear => {
                let tw = self.twist_over(first, still, center)?;
                let dom = &self.ctx.faces[self.face].dom;
                let (v0, v1) = (dom.lo.y, dom.hi.y);
                let g = |v: f64| -> Option<D> {
                    let p = roots::Patch::of(surface, second, k(v))?;
                    Some(roots::rates(&p, &tw, still.is_some()).f)
                };
                let (g0, g1) = (g(v0)?, g(v1)?);
                let v = g0.mul(g1.sub(g0).recip()?).scale(-(v1 - v0)).plus(v0);
                Some([second, v, first])
            }
            Kind::Harmonic { .. } | Kind::Across { .. } => {
                let along_v = matches!(self.kind, Kind::Harmonic { .. });
                let at = q0.lerp(q1, s.mid());
                let uv = self.uv(at.x, at.y)?;
                let y_mid = if along_v { uv.y } else { uv.x };
                let y = self.krawczyk((q0, q1, still), along_v, y_mid, s)?;
                Some(if along_v {
                    [second, y, first]
                } else {
                    [y, second, first]
                })
            }
            Kind::Solved { .. } => None,
        }
    }

    /// The zero `y` of the rate along `v` (`along_v`) or `u`, over the piece `s` of the segment
    /// from `q0` to `q1` of a plane of `(τ, x)` with `x` the other coordinate, from its value
    /// `y_mid` at the piece's middle.
    fn krawczyk(
        &self,
        (q0, q1, still): (Vec2, Vec2, Option<(f64, bool)>),
        along_v: bool,
        y_mid: f64,
        s: Iv,
    ) -> Option<D> {
        let surface = self.surface();
        let center = surface.eval(self.centre.x, self.centre.y);
        let d = q1 - q0;
        let m = s.mid();
        let coords = |s: Iv| {
            (
                D {
                    v: Iv::point(q0.y).add(s.scale(d.y)),
                    d: Iv::point(d.y),
                },
                D {
                    v: Iv::point(q0.x).add(s.scale(d.x)),
                    d: Iv::point(d.x),
                },
            )
        };
        let at = |x: D, tau: D, y: Iv| -> Option<roots::Rates> {
            let y = D { v: y, d: Iv::ZERO };
            let (u, v) = if along_v { (x, y) } else { (y, x) };
            let p = roots::Patch::of(surface, u, v)?;
            Some(roots::rates(
                &p,
                &self.twist_over(tau, still, center)?,
                still.is_some(),
            ))
        };
        let (xm, tm) = coords(Iv::point(m));
        let r0 = at(xm, tm, Iv::point(y_mid))?;
        let c = if along_v { r0.fv } else { r0.fu }.v.mid();
        if c == 0.0 || !c.is_finite() {
            return None;
        }
        let ic = 1.0 / c;
        let lead = r0.f.v.scale(ic);
        let ds = Iv::new(s.lo - m, s.hi - m);
        let (x, tau) = coords(s);
        let mut r = 2.0 * (lead.mag() + r0.f.d.mag() * ds.mag() * ic.abs())
            + 4.0 * f64::EPSILON * (1.0 + y_mid.abs());
        for _ in 0..8 {
            let yb = Iv::new(y_mid - r, y_mid + r);
            let rb = at(x, tau, yb)?;
            let fy = if along_v { rb.fv } else { rb.fu }.v;
            // The rate's change along the segment with `y` held: `F_x·x' + F_τ·τ'`.
            let fs = rb.f.d;
            let k = Iv::point(y_mid).sub(lead).sub(fs.scale(ic).mul(ds)).add(
                Iv::point(1.0)
                    .sub(fy.scale(ic))
                    .mul(yb.sub(Iv::point(y_mid))),
            );
            if yb.holds_inside(k) {
                return Some(D {
                    v: k,
                    d: fs.neg().div(fy)?,
                });
            }
            let reach = (k.lo - y_mid).abs().max((k.hi - y_mid).abs());
            if !reach.is_finite() {
                return None;
            }
            r = (2.0 * reach).max(2.0 * r);
        }
        None
    }

    /// The fold invariant [`roots::fold`] over the piece `s` of the segment from `q0` to `q1`.
    pub(super) fn fold_over(
        &self,
        q0: Vec2,
        q1: Vec2,
        still: Option<(f64, bool)>,
        s: Iv,
    ) -> Option<D> {
        let [u, v, tau] = self.enclose(q0, q1, still, s)?;
        let surface = self.surface();
        let center = surface.eval(u.v.mid(), v.v.mid());
        let p = roots::Patch::of(surface, u, v)?;
        let tw = roots::Twist::of(self.ctx.motion, tau, center)?;
        let toward = match still {
            Some(end) => Some(roots::Twist::toward(self.ctx.motion, end, tau, center)?),
            None => None,
        };
        Some(roots::fold(&p, &tw, toward.as_ref()))
    }

    /// The twist at the instant `tau`, or toward the held end `still` from it.
    fn twist_over(
        &self,
        tau: D,
        still: Option<(f64, bool)>,
        center: Point3,
    ) -> Option<roots::Twist> {
        match still {
            Some(end) => roots::Twist::toward(self.ctx.motion, end, tau, center),
            None => roots::Twist::of(self.ctx.motion, tau, center),
        }
    }
}
