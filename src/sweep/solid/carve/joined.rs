//! A sweep refused because two pieces of its wall cover one surface, built in two and joined.
//!
//! What a body sweeps is what its two parts by a plane sweep, together, and what it sweeps over a
//! motion is what it does over the motion's two stretches: both hold of any body, plane and instant.
//! Two kinds of place at which a wall covers a plane twice are cut there:
//!
//! - the rulings of a cylinder that graze, folded all along the motion on one circle of it
//!   ([`super::super::moving::ruled::folds`]), reach the same places from both sides of the circle.
//!   The plane of the circle cuts the body, and the rulings of each part end on it;
//! - a flat face whose first and last places lie in one plane with its places between out of it. The
//!   motion is cut at an instant between, and in neither stretch does the face end as it starts.
//!
//! A cut's traced edges lie within half the tolerance of the plane, and a sheet they sweep meets the
//! plane's last place at any angle: at 12° the crossing of the two is five times as far from the
//! edge as the edge is from the plane, too far for a boolean to take them as one. So the edges are
//! fitted again as near as the sweep's own curves are to theirs ([`FIT`]) before the parts are swept.
//!
//! Where the two sweeps overlap in one surface is then the boolean's to settle, as of any two solids.
//! Their union is taken only where its volume and their common part's come to those of the two, to
//! what the tolerance over their faces comes to, and where it agrees with a carve of the whole body
//! and motion ([`super::sized`]): the volumes alone would pass a union of the wrong two solids.

use super::super::grazing::FIT;
use super::build::{Report, Stock};
use super::sized::sweep_told;
use super::walk::unsupported;
use crate::{
    Error, Result,
    ctx::{Ctx as Run, boolean, check},
    geom::{Curve, Surface},
    math::{Point3, Vec3},
    measure,
    sweep::Motion,
    tol,
    topo::Brep,
};

/// Where a sweep is cut in two.
#[derive(Clone, Copy, Debug)]
pub(super) enum Split {
    /// Its body, by the plane through the point square to the vector.
    Body(Point3, Vec3),
    /// Its motion, at the instant.
    Motion(f64),
}

impl Stock<'_> {
    /// Where the sweep is to be cut, so that no wall of a part covers a plane twice for one of the
    /// reasons the module tells; `None` where neither is so.
    pub(super) fn split(&self) -> Option<Split> {
        if let Some((_, at, n)) = self.folded() {
            return Some(Split::Body(at, n));
        }
        let motion = self.carve.motion;
        let [first, last] = [0.0, 1.0].map(|t| self.carve.pose(t));
        self.body.face_ids().find_map(|f| {
            let surface = &self.body.face(f).surface;
            let Surface::Plane(p) = surface else {
                return None;
            };
            let (o, n) = (p.frame.origin, p.frame.z);
            let as_first = |pose: &crate::math::Transform| {
                let (a, b) = (first.vector(n), pose.vector(n));
                a.cross(b).norm() <= tol::ANGULAR
                    && a.dot(pose.point(o) - first.point(o)).abs() <= tol::LINEAR
            };
            if !as_first(&last) {
                return None;
            }
            // It goes out of the plane and comes back: between, it stands still along its normal.
            // Halfway to the first such instant it is on its way.
            let turns = motion.stands(surface, 2.0 * self.carve.rho)?;
            let at = 0.5 * turns.into_iter().find(|&t| t > 0.0 && t < 1.0)?;
            (!as_first(&self.carve.pose(at))).then_some(Split::Motion(at))
        })
    }
}

/// `part` with each of its edges on a curve of intersection fitted to within [`FIT`] of both its
/// surfaces, where one can be.
fn finely_edged(mut part: Brep) -> Brep {
    for e in part.edge_ids().collect::<Vec<_>>() {
        let edge = part.edge(e);
        let Some(Curve::Intersection(c)) = &edge.curve else {
            continue;
        };
        let ends = [edge.start, edge.end].map(|v| part.vertex(v).point);
        if edge.start == edge.end {
            continue;
        }
        if let Some(fine) = c.within(edge.range, ends, FIT) {
            let range = fine.approx.domain();
            part.recurve_edge(e, Curve::Intersection(Box::new(fine)), range);
        }
    }
    part
}

/// The sweep of `body` by its two parts as `split` cuts it. A motion is cut once: `once` tells that
/// it has been. A body is cut on no circle twice, as each then ends the faces it parts.
pub(super) fn sweep(
    run: &Run,
    (body, motion): (&Brep, &Motion),
    split: Split,
    name: &str,
    rep: &mut Report,
    once: bool,
) -> Result<Brep> {
    let (parts, once) = match split {
        Split::Body(at, n) => {
            let (a, b) = boolean::split(run, body, at, n)?;
            let [a, b] = [a, b].map(finely_edged);
            ([(a, motion.clone()), (b, motion.clone())], once)
        }
        Split::Motion(_) if once => {
            return Err(unsupported("a part of a motion that is to be cut again"));
        }
        Split::Motion(at) => (
            [(0.0, at), (at, 1.0)].map(|(from, to)| {
                let (placed, part) = motion.part(from, to);
                let mut body = body.clone();
                body.transform(&placed);
                (body, part)
            }),
            true,
        ),
    };
    let [a, b] = parts;
    let a = sweep_told(run, &a.0, &a.1, name, rep, once)?;
    let b = sweep_told(run, &b.0, &b.1, name, rep, once)?;
    run.poll()?;
    let whole = boolean::union(run, &a, &b)?;
    let common = boolean::intersection(run, &a, &b)?;
    let sum = |f: &dyn Fn(&Brep) -> f64| f(&a) + f(&b);
    let off = measure::volume(&whole) + measure::volume(&common) - sum(&measure::volume);
    if off.abs() > tol::LINEAR * sum(&measure::area) || !check::check(run, &whole)?.is_empty() {
        return Err(Error::Unsupported(
            "a sweep by carving: its two parts are not joined to a whole".into(),
        ));
    }
    Ok(whole)
}
