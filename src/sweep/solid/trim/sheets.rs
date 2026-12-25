//! The sheets a swept solid's boundary is made of, each kept as its exact map before any is fitted:
//! a face's grazing curve carried over the motion, an edge carried over it, and a face where the
//! body stands at an instant ([`SheetMap`]). A point of a sheet is a point of the body carried to
//! an instant of the motion ([`ExactSheet::generator`]).

use std::sync::Arc;

use crate::sweep::solid::motion::Motion;
use crate::sweep::solid::moving::{self, ClosedForm, closed_uv, surface_jet};
use crate::{
    geom::{Curve, Surface},
    math::{Point3, Vec2, Vec3},
    numeric::jet::{Jet, Jet3},
    tol,
    topo::{EdgeId, FaceId},
};

pub(crate) mod spline;
#[cfg(test)]
mod tests;

/// What a sheet is carried from: a face of the body or an edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Owner {
    Face(FaceId),
    Edge(EdgeId),
}

/// A rectangle of the instants and of the places `x` along a face ([`moving::place`]), from `lo` to
/// `hi`, about a pole of its grazing set or a near miss.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Room {
    /// Whether it is all that one pole's chart serves in, up to those of others: its sides, some of
    /// them at infinity, then part one such chart from the next, or from itself round the face.
    pub tile: bool,
    pub lo: Vec2,
    pub hi: Vec2,
    /// The period of `x`, where the face spans it.
    pub period: Option<f64>,
}

impl Room {
    /// Its sides: each by which coordinate is constant on it, whether it is the greater one, and its
    /// value.
    pub(crate) fn sides(&self) -> [(usize, bool, f64); 4] {
        [
            (0, false, self.lo.x),
            (0, true, self.hi.x),
            (1, false, self.lo.y),
            (1, true, self.hi.y),
        ]
    }

    /// Those of its sides that are curves of its own sheet: all, but of a tile only the greater ones,
    /// which are the lesser ones of the next.
    pub(crate) fn own_sides(&self) -> impl Iterator<Item = (usize, bool, f64)> {
        let tile = self.tile;
        (self.sides().into_iter()).filter(move |&(_, more, at)| !tile || more && at.is_finite())
    }

    /// Whether it is a tile that meets itself round the face.
    pub(crate) fn wraps(&self) -> bool {
        self.tile
            && self
                .period
                .is_some_and(|p| self.hi.y - self.lo.y >= p * (1.0 - tol::ANGULAR))
    }

    /// How many periods take the place `x` nearest its middle, as a length.
    pub(crate) fn beside(&self, x: f64) -> f64 {
        let mid = 0.5 * (self.lo.y + self.hi.y);
        self.period.map_or(0.0, |p| p * ((mid - x) / p).round())
    }

    /// How far the instant `tau` and the place `x` lie past each pair of its sides, less than nothing
    /// between the two.
    fn off(&self, tau: f64, x: f64) -> [f64; 2] {
        let x = x + self.beside(x);
        let out = |v: f64, lo: f64, hi: f64| (lo - v).max(v - hi);
        [out(tau, self.lo.x, self.hi.x), out(x, self.lo.y, self.hi.y)]
    }

    /// Whether the instant and the place `q` lie inside it.
    pub(crate) fn holds(&self, q: Vec2) -> bool {
        self.off(q.x, q.y).into_iter().all(|d| d < 0.0)
    }
}

/// The part of a face's grazing set one of its sheets is the chart of, where one chart does not
/// serve all of it: one of the rooms about its poles and near misses, or all that is outside every one of
/// them. A room that is a tile has those that are not cut out of it. A side of a room is a curve of the
/// room's own sheet and not of the one beyond.
#[derive(Clone, Debug)]
pub(crate) struct Over {
    pub rooms: Arc<[Room]>,
    /// Which room it is, where it is one.
    pub room: Option<usize>,
}

impl Over {
    /// The room it is, where it is one.
    pub(crate) fn own(&self) -> Option<&Room> {
        self.room.map(|k| &self.rooms[k])
    }

    /// The rooms left out of it: those within a tile, or all where it is what lies outside them.
    pub(crate) fn without(&self) -> impl Iterator<Item = (usize, &Room)> {
        let holed = self.own().is_none_or(|r| r.tile);
        (self.rooms.iter().enumerate()).filter(move |(_, r)| holed && !r.tile)
    }

    /// How far the instant `tau` or the place `x` lies outside it, zero inside. Of its own room the
    /// other is left out of account where `but` names it.
    pub(crate) fn past(&self, tau: f64, x: f64, but: Option<usize>) -> f64 {
        let own = self.own().map_or(0.0, |room| {
            let off = room.off(tau, x);
            let asked = (0..2).filter(|&k| but != Some(k));
            asked.map(|k| off[k]).fold(0.0, f64::max)
        });
        // Out of a room by its nearest side.
        (self.without().map(|(_, r)| r.off(tau, x)))
            .map(|[t, x]| -t.max(x))
            .fold(own, f64::max)
    }
}

/// How a sheet's point is found from its parameters `q`.
#[derive(Clone, Debug)]
pub(crate) enum SheetMap {
    /// A face's grazing curve over the motion: `q = (τ, x)`, `x` the place along the curve by its
    /// closed form; or, of a form that solves for the instant too, its own two parameters, so that it
    /// is asked for the instant ([`ExactSheet::instant`]). Where it is not the chart of all of the
    /// face's grazing curves, `over` says of which. Where the motion holds the face in its own surface at the instant `still`, the
    /// curve is that of the velocity since then ([`Motion::body_twist_since`]), whose rates vanish
    /// where the velocity's do at every other instant, and which has a curve at that one too.
    Graze {
        surface: Surface,
        out: f64,
        form: ClosedForm,
        still: Option<f64>,
        over: Option<Over>,
    },
    /// An edge over the motion: `q = (τ, t)`.
    Edge { curve: Curve },
    /// A face where the body stands at the instant `tau`, an end of the motion or one the motion
    /// holds the face in its own surface at: `q = (u, v)`.
    Cap {
        surface: Surface,
        out: f64,
        tau: f64,
    },
}

/// A sheet the swept solid may be bounded by, kept as its exact map: what it is carried from,
/// the map, its parameter rectangle and the motion.
#[derive(Clone, Debug)]
pub(crate) struct ExactSheet {
    pub owner: Owner,
    pub map: SheetMap,
    pub lo: Vec2,
    pub hi: Vec2,
    pub motion: Motion,
}

/// A line's, a circle's or a spline's point at the jet `t`.
fn curve_jet(c: &Curve, t: Jet) -> Option<Jet3> {
    let k = Jet3::constant;
    match c {
        Curve::Line(l) => Some(k(l.origin) + k(l.dir).scale(t)),
        Curve::Circle(ci) => {
            let f = &ci.frame;
            Some(k(f.origin) + (k(f.x).scale(t.cos()) + k(f.y).scale(t.sin())).times(ci.radius))
        }
        Curve::Ellipse(e) => {
            let (x, y) = (e.frame.x * e.major, e.frame.y * e.minor);
            Some(k(e.frame.origin) + k(x).scale(t.cos()) + k(y).scale(t.sin()))
        }
        _ => spline::curve_jet(c, t),
    }
}

/// A face's point at the jets `u` and `v`, and its surface's normal: the closed forms' or, with
/// the normal to the second order, a spline's.
fn face_jet(s: &Surface, u: Jet, v: Jet) -> Option<(Jet3, Jet3)> {
    surface_jet(s, u, v)
        .or_else(|| Some(spline::Local::of(s, Vec2::new(u.value(), v.value()))?.jet(u, v)))
}

impl ExactSheet {
    /// The face's parameters at `q` as jets in `q`'s two coordinates, on a face's sheet.
    pub(crate) fn face_uv_jet(&self, q: Vec2) -> Option<(Jet, Jet)> {
        if let Some((pole, surface, out)) = self.round() {
            return Some(pole.place_jet(surface, out, &self.motion, q)?.1);
        }
        if let Some([u, v, _]) = self.solved().and_then(|_| self.solved_jet(q)) {
            return Some((u, v));
        }
        match &self.map {
            SheetMap::Graze {
                form: ClosedForm::Solved(_),
                ..
            } => None,
            SheetMap::Graze {
                surface,
                out,
                form,
                still,
                ..
            } => {
                let tw = self.twist(Jet::var(0, q.x), *still)?;
                // The rate is affine along an extrusion's rulings, as a cylinder's.
                if let (ClosedForm::Linear { v: (v0, v1) }, Surface::Extrusion(_)) = (form, surface)
                {
                    let local = spline::Local::of(surface, Vec2::new(q.y, *v0))?;
                    let x = Jet::var(1, q.y);
                    let rate = |v: f64| {
                        let (p, n) = local.jet(x, Jet::constant(v));
                        n.dot(tw.0.cross(p) + tw.1)
                    };
                    let (g0, g1) = (rate(*v0), rate(*v1));
                    return Some((x, Jet::constant(*v0) - g0 * (v1 - v0) / (g1 - g0)));
                }
                closed_uv(form, surface, *out, tw, Jet::var(1, q.y))
            }
            SheetMap::Cap { .. } => Some((Jet::var(0, q.x), Jet::var(1, q.y))),
            SheetMap::Edge { .. } => None,
        }
    }

    /// The boxes a grazing sheet is solved in, and its surface.
    pub(crate) fn solved(&self) -> Option<(&spline::Boxes, &Surface)> {
        match &self.map {
            SheetMap::Graze {
                surface,
                form: ClosedForm::Solved(boxes),
                ..
            } => Some((boxes, surface)),
            _ => None,
        }
    }

    /// The face's parameters and the instant at `q`, as jets in `q`'s two coordinates, on such a sheet.
    pub(crate) fn solved_jet(&self, q: Vec2) -> Option<[Jet; 3]> {
        let (boxes, surface) = self.solved()?;
        boxes.jet(surface, &self.motion, q)
    }

    /// Whether the instant is what the sheet is solved for, about a pole or in boxes, rather than its
    /// first parameter.
    fn times(&self) -> bool {
        self.solved().is_some_and(|(b, _)| b.along == 2)
    }

    /// The velocity at `tau` a face's rate is read with, `still` the instant the motion holds it at.
    fn twist(&self, tau: Jet, still: Option<f64>) -> Option<(Jet3, Jet3)> {
        match still {
            Some(at) => self.motion.body_twist_since(tau, at),
            None => self.motion.body_twist_jet(tau),
        }
    }

    /// The most a grazing face's slopes along its two parameters jump over the lines of its knots
    /// ([`spline::jumps`]); `None` where they jump over none, or the sheet is not solved for along one
    /// of them.
    pub(crate) fn jumps(&self) -> Option<Vec2> {
        let SheetMap::Graze { surface, form, .. } = &self.map else {
            return None;
        };
        let (lo, hi) = match (form, surface) {
            (ClosedForm::Solved(b), _) => {
                (Vec2::new(b.lo[0], b.lo[1]), Vec2::new(b.hi[0], b.hi[1]))
            }
            (ClosedForm::Linear { v }, Surface::Extrusion(_)) => {
                (Vec2::new(self.lo.y, v.0), Vec2::new(self.hi.y, v.1))
            }
            _ => return None,
        };
        spline::jumps(surface, lo, hi).filter(|j| *j != Vec2::ZERO)
    }

    /// The normal at `q` of a grazing sheet solved for along one of its face's parameters, and how far
    /// the sheet's point moves where the face's slopes `S_u` and `S_v` jump by `jumps`.
    ///
    /// The point is where the rate `n·V` is nothing, `V` the velocity, which lies along the face there.
    /// Across a line of `v` the slope `S_u` goes on, and a jump `e` of `S_v` turns the unit normal `n`
    /// about it by no more than `e·|S_u|/|S_u × S_v|`. That changes `n·V` by that times what of `V` is
    /// square to `S_u`: by no more than `e·|S_u × V|/|S_u × S_v|`. The rate's zero along the parameter
    /// `y` solved for then moves by that over `|∂(n·V)/∂y|`, to the first order, and the point by `|S_y|`
    /// times it: along the face, which the sheet is tangent to.
    pub(crate) fn slides(&self, q: Vec2, jumps: Vec2) -> Option<(Vec3, f64)> {
        let SheetMap::Graze {
            surface,
            form,
            still,
            ..
        } = &self.map
        else {
            return None;
        };
        let along = match form {
            ClosedForm::Solved(b) => b.along,
            _ => 1,
        };
        let (tau, uv) = (self.instant(q)?.0, self.face_uv(q)?);
        let local = spline::Local::of(surface, uv)?;
        let (p, n) = local.jet(Jet::var(0, uv.x), Jet::var(1, uv.y));
        let (omega, v) = self.twist(Jet::var(2, tau), *still)?;
        let v = omega.cross(p) + v;
        let (su, sv, way) = (p.d1(0), p.d1(1), v.value());
        let turned =
            (jumps.x * sv.cross(way).norm() + jumps.y * su.cross(way).norm()) / su.cross(sv).norm();
        // The point goes with the instant by the velocity itself, which lies along the face too.
        let goes = if along == 2 { way } else { p.d1(along) };
        let by = turned * goes.norm() / n.dot(v).grad()[along].abs();
        let n = self.motion.rate(tau).0.vector(n.value());
        by.is_finite().then_some((n, by))
    }

    /// The instant and the body point at `q`, as jets in `q`'s two coordinates.
    pub(crate) fn generator_jet(&self, q: Vec2) -> Option<(Jet, Jet3)> {
        if let Some((pole, surface, out)) = self.round() {
            let (tau, (u, v)) = pole.place_jet(surface, out, &self.motion, q)?;
            return Some((tau, face_jet(surface, u, v)?.0));
        }
        match &self.map {
            SheetMap::Graze {
                surface,
                form: ClosedForm::Solved(_),
                ..
            } => {
                let [u, v, tau] = self.solved_jet(q)?;
                Some((tau, face_jet(surface, u, v)?.0))
            }
            SheetMap::Graze { surface, .. } => {
                let (u, v) = self.face_uv_jet(q)?;
                Some((Jet::var(0, q.x), face_jet(surface, u, v)?.0))
            }
            SheetMap::Cap { surface, tau, .. } => Some((
                Jet::constant(*tau),
                face_jet(surface, Jet::var(0, q.x), Jet::var(1, q.y))?.0,
            )),
            SheetMap::Edge { curve } => {
                Some((Jet::var(0, q.x), curve_jet(curve, Jet::var(1, q.y))?))
            }
        }
    }

    /// The pole a grazing sheet is the chart about, its surface and that one's outward side.
    pub(crate) fn round(&self) -> Option<(&moving::Pole, &Surface, f64)> {
        match &self.map {
            SheetMap::Graze {
                surface,
                out,
                form: ClosedForm::Round(pole),
                ..
            } => Some((pole, surface, *out)),
            _ => None,
        }
    }

    /// The instant and the place `x` along its face at `q`, that one as far round as the chart runs, of a
    /// chart of a face's grazing set about a pole of it.
    pub(crate) fn strip(&self, q: Vec2) -> Option<(Jet, Jet)> {
        self.round()?.0.strip(q)
    }

    /// The instant and the place along its face at `q`, on a sheet by the two or about a pole.
    pub(crate) fn spot(&self, q: Vec2) -> Vec2 {
        (self.strip(q)).map_or(q, |(tau, x)| Vec2::new(tau.value(), x.value()))
    }

    /// The parameters of the instant and the place `to`, on such a sheet, on the branch `q` is on.
    pub(crate) fn at_spot(&self, to: Vec2, q: Vec2) -> Vec2 {
        (self.round())
            .and_then(|(pole, ..)| pole.beside(to, q))
            .unwrap_or(to)
    }

    /// The instant at `q`, and its slopes along `q`'s two coordinates.
    pub(crate) fn instant(&self, q: Vec2) -> Option<(f64, Vec2)> {
        if let Some((pole, surface, out)) = self.round() {
            let tau = pole.place_jet(surface, out, &self.motion, q)?.0;
            let g = tau.grad();
            return Some((tau.value(), Vec2::new(g[0], g[1])));
        }
        if self.times() {
            let tau = self.solved_jet(q)?[2];
            let g = tau.grad();
            return Some((tau.value(), Vec2::new(g[0], g[1])));
        }
        Some(match &self.map {
            SheetMap::Cap { tau, .. } => (*tau, Vec2::ZERO),
            _ => (q.x, Vec2::new(1.0, 0.0)),
        })
    }

    /// The parameters nearest `q` to start looking for a place of the sheet at the instant `tau`
    /// from.
    pub(crate) fn at_instant(&self, tau: f64, q: Vec2) -> Vec2 {
        match self.round() {
            Some((pole, surface, out)) => pole.at_instant(surface, out, &self.motion, tau, q),
            // Straight along the slope of the instant.
            None if self.times() => match self.instant(q) {
                Some((now, way)) if way != Vec2::ZERO => q + way * ((tau - now) / way.dot(way)),
                _ => q,
            },
            None => Vec2::new(tau, q.y),
        }
    }

    /// The sheet's point at `q`, with its derivatives along `q`'s two coordinates (variables 0
    /// and 1).
    pub(crate) fn jet(&self, q: Vec2) -> Option<Jet3> {
        let (t, b) = self.generator_jet(q)?;
        Some(self.motion.pose_jet(t)?.point(b))
    }

    pub(crate) fn point(&self, q: Vec2) -> Option<Point3> {
        Some(self.jet(q)?.value())
    }

    /// The point and its first derivatives along `q`'s two coordinates.
    pub(crate) fn d1(&self, q: Vec2) -> Option<(Point3, Vec3, Vec3)> {
        let j = self.jet(q)?;
        Some((j.value(), j.d1(0), j.d1(1)))
    }

    /// The instant and the body point the sheet's point at `q` is carried from.
    pub(crate) fn generator(&self, q: Vec2) -> Option<(f64, Point3)> {
        let (t, b) = self.generator_jet(q)?;
        Some((t.value(), b.value()))
    }

    /// The face's parameters at `q`, on a face's sheet.
    pub(crate) fn face_uv(&self, q: Vec2) -> Option<Vec2> {
        let (u, v) = self.face_uv_jet(q)?;
        Some(Vec2::new(u.value(), v.value()))
    }
}

/// The least change `δ` with `J·δ = f`, `J` of full row rank: `δ = Jᵀ(JJᵀ)⁻¹f`, by Gaussian
/// elimination with partial pivoting. `None` where `JJᵀ` is singular.
pub(crate) fn min_norm_step(j: &[Vec<f64>], f: &[f64]) -> Option<Vec<f64>> {
    let m = j.len();
    let n = j.first()?.len();
    let mut a: Vec<Vec<f64>> = (0..m)
        .map(|r| {
            let mut row: Vec<f64> = (0..m)
                .map(|c| (0..n).map(|k| j[r][k] * j[c][k]).sum())
                .collect();
            row.push(f[r]);
            row
        })
        .collect();
    for col in 0..m {
        let size = |r: &usize| a[*r][col].abs();
        let piv = (col..m).max_by(|x, y| size(x).total_cmp(&size(y)))?;
        if size(&piv) == 0.0 {
            return None;
        }
        a.swap(col, piv);
        // The pivot's row out of the way while it is taken from the others.
        let own = std::mem::take(&mut a[col]);
        for row in a.iter_mut().filter(|row| !row.is_empty()) {
            let k = row[col] / own[col];
            for (x, y) in row[col..].iter_mut().zip(&own[col..]) {
                *x -= k * y;
            }
        }
        a[col] = own;
    }
    let lambda: Vec<f64> = (0..m).map(|r| a[r][m] / a[r][r]).collect();
    Some(
        (0..n)
            .map(|k| (0..m).map(|r| j[r][k] * lambda[r]).sum())
            .collect(),
    )
}
