//! Everything a solid passes through as it moves rigidly (doc/design.md, "Sweeps of solids"): the
//! body at the start, and what the region of its surface that the motion carries outward sweeps.
//! That region's boundary is its characteristic curves, where the velocity lies in the surface,
//! and the sharp edges between it and the rest; under a slide, a turn or a screw it is fixed on the
//! body, and the solid's boundary is that boundary swept, capped by the rest of the body at the
//! start and the region at the end.

mod carve;
pub(crate) use carve::Bend;
mod contour;
mod cut;
mod flat;
// The moving sweep builds its faces on the funnel from the next stage of its rework on.
#[cfg(test)]
mod catalogue;
#[cfg_attr(not(test), allow(dead_code))]
mod funnel;
mod grazing;
mod motion;
mod moving;
mod orbit;
mod product;
mod sheet;
#[cfg(test)]
mod tests;
mod trim;

pub use motion::Motion;

use std::f64::consts::{PI, TAU};

use crate::{
    Error, Result, boolean,
    ctx::Ctx,
    error::invalid,
    geom::{Curve, Surface},
    hash::HashMap,
    math::{Point3, Transform},
    sweep::Helix,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

#[cfg(test)]
thread_local! {
    /// Set by a test to build a whole turn's second half as the first is built.
    static SWEEP_BOTH_HALVES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The solid `body` passes through as `motion` carries it, `τ` from 0 to 1: the union of
/// `M(τ)·body`. The faces the body's faces are cut from keep their names; each face a curve sweeps
/// is `feature.side`.
pub fn solid(body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    twins::solid(&Ctx::NONE, body, motion, feature)
}

/// The function of [`crate::ctx::sweep`] that polls as it goes: [`solid`], with a [`Ctx`] first.
pub(crate) mod twins {
    use crate::{
        Result,
        ctx::{Ctx, Stage},
        sweep::Motion,
        topo::Brep,
    };

    /// [`crate::sweep::solid`], under `ctx`. It reports
    /// [`Stage::Sweeping`](crate::ctx::Stage::Sweeping), and runs its booleans under the same
    /// context without progress of their own.
    pub fn solid(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
        ctx.poll()?;
        ctx.enter(Stage::Sweeping, None);
        let inner = ctx.clone_without_progress();
        ctx.finish(super::solid_in(&inner, body, motion, feature))
    }
}

/// [`solid`] under `ctx`, leaving it as it is.
fn solid_in(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    motion.validate()?;
    let plain = motion.plain();
    let motion = &plain.slides().unwrap_or(plain);
    if motion.rests() {
        return invalid(
            "a body that turns nowhere is translated along a path that does not come to rest",
        );
    }
    let mut solids = body.solid_ids();
    let (Some(s), None) = (solids.next(), solids.next()) else {
        return invalid("a sweep moves one solid");
    };
    if body.solid(s).shells.len() != 1 {
        return Err(Error::Unsupported("a sweep of a solid with a void".into()));
    }
    let steady = sheet::Steady::of(motion).is_some() && motion.steady().is_some();
    if !steady && carve::first(body) {
        return carved_first(ctx, body, motion, feature);
    }
    match seamed(ctx, body, motion, feature) {
        Err(e) if !matches!(e, Error::Canceled | Error::InvalidInput(_)) => {
            ctx.poll()?;
            carve::sweep(ctx, body, motion, feature).map_err(|c| refused(c, &e))
        }
        other => other,
    }
}

/// The sweep of a body in parts, its seams turned off the curves they graze.
fn seamed(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    // A seam a hair beside a grazing curve is turned off it first: the solid is the same wherever
    // its bands' seams are.
    let turned = motion
        .steady()
        .and_then(|twist| moving::seams::turned_off_steady(body, &twist));
    let Some(turned) = turned else {
        return sweep(ctx, body, motion, feature, 0);
    };
    match sweep(ctx, &turned, motion, feature, 0) {
        // The unions of a sweep in parts can be refused for one place of a seam and not for
        // another, as where a push a millionth off square to a stepped shaft carries its shoulder
        // through a slab a few tolerances thick. The body is then tried as it is drawn, so the
        // turn makes no sweep refused that is not refused without it.
        Err(e) if e != Error::Canceled => {
            ctx.poll()?;
            sweep(ctx, body, motion, feature, 0).map_err(crate::error::unless_canceled(e))
        }
        done => done,
    }
}

/// The sweep of a body found not to be convex along a motion whose velocity on it changes. Where its
/// grazing curves all have closed forms, the faces its sweep is built from are soon had, and are
/// taken where they bound it as they are. Else the sweep is carved ([`carve`]), and what the carve
/// takes and refuses is refused: uniting what each face of such a body sweeps takes minutes, and no
/// sweep refused so is known to be built that way. A body or a motion the carve does not take, as a
/// path with no bounds on its rates, is still built from its faces: some of those are.
fn carved_first(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str) -> Result<Brep> {
    if let Some(flat) = flat::sweep(body, motion, feature)? {
        return Ok(flat);
    }
    let closed = body.face_ids().all(|f| {
        // All but the surfaces drawn from curves.
        !matches!(
            body.face(f).surface,
            Surface::Nurbs(_) | Surface::Ruled(_) | Surface::Extrusion(_) | Surface::Revolution(_)
        )
    });
    if closed {
        match moving::direct(ctx, body, motion, feature) {
            Ok(Some(swept)) => return Ok(swept),
            Err(Error::Canceled) => return Err(Error::Canceled),
            _ => {}
        }
    }
    ctx.poll()?;
    match carve::tried(ctx, body, motion, feature) {
        Ok(got) => got.map_err(uncarved),
        Err(Error::Canceled) => Err(Error::Canceled),
        Err(c) => moving::sweep(ctx, body, motion, feature).map_err(|e| refused(c, &e)),
    }
}

/// The refusal `e` of a carve, saying that it is one.
fn uncarved(e: Error) -> Error {
    match e {
        Error::Canceled | Error::Unsupported(_) => e,
        e => Error::Unsupported(format!("a sweep by carving: {e}")),
    }
}

/// The refusal of a sweep neither built from its faces, for `built`, nor carved, for `carved`.
fn refused(carved: Error, built: &Error) -> Error {
    if carved == Error::Canceled || *built == Error::Canceled {
        return Error::Canceled;
    }
    match uncarved(carved) {
        Error::Unsupported(why) => {
            Error::Unsupported(format!("{why}; built from its faces: {built}"))
        }
        e => e,
    }
}

/// Most halvings of a slide, a turn or a screw whose sweep in parts is refused.
const HALVINGS: usize = 3;

/// The sweep of [`solid`], `depth` halvings of the motion down.
fn sweep(ctx: &Ctx, body: &Brep, motion: &Motion, feature: &str, depth: usize) -> Result<Brep> {
    // A whole turn ends where it starts, so its two ends would be one; it is two half turns. Turns
    // about one line compose, so the second half's sweep is the first's turned half a turn.
    if let Motion::Turn {
        origin,
        axis,
        from,
        to,
    } = *motion
        && (to - from).abs() >= TAU - tol::ANGULAR
    {
        let step = PI.copysign(to - from);
        let half = |a: f64| Motion::Turn {
            origin,
            axis,
            from: a,
            to: a + step,
        };
        let a = sweep(ctx, body, &half(from), feature, depth)?;
        #[cfg(test)]
        let again = SWEEP_BOTH_HALVES.get();
        #[cfg(not(test))]
        let again = false;
        let b = if again {
            sweep(ctx, body, &half(from + step), feature, depth)?
        } else {
            let mut b = a.clone();
            b.transform(&Transform::rotation(origin, axis, step));
            b
        };
        let facts = crate::blend::shared_edges(&a, &b);
        return boolean::boolean_in(ctx, &a, &b, boolean::Op::Union, &facts);
    }
    let (Some(steady), Some(twist)) = (sheet::Steady::of(motion), motion.steady()) else {
        if let Some(flat) = flat::sweep(body, motion, feature)? {
            return Ok(flat);
        }
        return moving::sweep(ctx, body, motion, feature);
    };
    let field = move |p| twist.at(p);
    let cut = cut::cut(body, &field, steady.held())?;
    ctx.poll()?;
    // Where the envelope folds, the faces are trimmed to what the moving body never reaches into.
    if product::folded(&cut, &steady)
        && let Some(reach) = fitted_reach(body, motion)
    {
        let why = trim::Trimming::Folds;
        return product::product(&cut, &steady, feature, None, Some((&reach, why)));
    }
    let built = match product::product(&cut, &steady, feature, None, None) {
        Err(Error::InvalidResult(why)) => {
            let runs_into_itself = why.iter().any(|w| w == product::RUNS_INTO_ITSELF);
            (
                in_parts_or_halves(ctx, body, motion, &cut, &steady, feature, depth),
                runs_into_itself,
            )
        }
        other => (other, false),
    };
    match built {
        // Where swept faces pass through each other on one spline surface, as the two sheets that
        // the parts of a drum's far rim sweep when it is screwed about a line far from its end, the
        // unions of the parts are refused: overlaying faces on one surface's parameters misses
        // where its sheets cross. The product's faces are then trimmed to what the moving body
        // never reaches into, as where a face folds, and that is the sweep.
        (Err(e), true) if e != Error::Canceled => {
            ctx.poll()?;
            match fitted_reach(body, motion) {
                Some(reach) => {
                    let why = trim::Trimming::Crossings;
                    product::product(&cut, &steady, feature, None, Some((&reach, why)))
                        .map_err(crate::error::unless_canceled(e))
                }
                None => Err(e),
            }
        }
        (r, _) => r,
    }
}

/// What the body reaches into over the whole motion, read against the product's faces: the swept
/// faces are fitted within [`grazing::FIT`], and a point on one that the body only touches may
/// read as reached by that much, as along the grazing curve of a torus slid across its axis.
fn fitted_reach<'a>(body: &'a Brep, motion: &'a Motion) -> Option<trim::Reach<'a>> {
    let mut reach = trim::Reach::new(body, motion, (0.0, 1.0))?;
    reach.hair = reach.hair.max(grazing::FIT);
    Some(reach)
}

/// The sweep of [`sweep`] where the whole product is refused: built in parts, or where the unions
/// of the parts are refused, as the union of the sweeps over the motion's two halves.
fn in_parts_or_halves(
    ctx: &Ctx,
    body: &Brep,
    motion: &Motion,
    cut: &cut::Cut,
    steady: &sheet::Steady,
    feature: &str,
    depth: usize,
) -> Result<Brep> {
    match in_parts(ctx, cut, steady, feature) {
        // The longer the motion, the more of what one piece sweeps the others' sweeps overlap,
        // and the unions of the parts can be refused where those of a shorter motion are not.
        // The motion is a one-parameter group, so the sweep over its second half is the
        // first's moved on by half the motion, and the whole is their union, as for a whole
        // turn.
        Err(Error::InvalidResult(why)) if depth < HALVINGS => {
            let Some((first, on)) = halves(motion) else {
                return Err(Error::InvalidResult(why));
            };
            let a = sweep(ctx, body, &first, feature, depth + 1)
                .map_err(crate::error::unless_canceled(Error::InvalidResult(why)))?;
            let mut b = a.clone();
            b.transform(&on);
            let facts = crate::blend::shared_edges(&a, &b);
            boolean::boolean_in(ctx, &a, &b, boolean::Op::Union, &facts)
        }
        other => other,
    }
}

/// The first half of a slide, a turn or a screw, and the move that carries its sweep onto the
/// second half's.
fn halves(motion: &Motion) -> Option<(Motion, Transform)> {
    match *motion {
        Motion::Slide(d) => Some((Motion::Slide(d * 0.5), Transform::translation(d * 0.5))),
        Motion::Turn {
            origin,
            axis,
            from,
            to,
        } => {
            let mid = 0.5 * (from + to);
            let first = Motion::Turn {
                origin,
                axis,
                from,
                to: mid,
            };
            Some((first, Transform::rotation(origin, axis.unit()?, mid - from)))
        }
        Motion::Screw { screw, from, to } => {
            let mid = 0.5 * (from + to);
            let unit = Helix {
                axis: screw.axis.unit()?,
                ..screw
            };
            let first = Motion::Screw {
                screw,
                from,
                to: mid,
            };
            Some((first, unit.transform(mid - from)))
        }
        _ => None,
    }
}

/// The sweep as the union of the body at the start and what each piece of face the motion carries
/// outward sweeps on its own, for where the body's other faces at the start and the pieces at the
/// end cross each other: a plane turned past the line it grazes along crosses where it started
/// beyond that line, and a sheet swept from a concave edge runs into the body.
fn in_parts(ctx: &Ctx, cut: &cut::Cut, steady: &sheet::Steady, feature: &str) -> Result<Brep> {
    let mut out = product::start(cut, steady)?;
    let pose0 = steady.pose0();
    let grazing: Vec<(Curve, (f64, f64))> = cut
        .curves
        .iter()
        .flatten()
        .filter_map(|&pi| {
            let pg = &cut.pieces[pi];
            Some((pg.curve.as_ref()?.transformed(&pose0), pg.range))
        })
        .collect();
    for (i, part) in cut.parts.iter().enumerate() {
        if part.front {
            ctx.poll()?;
            let piece = product::product(cut, steady, feature, Some(&[i]), None)?;
            // The piece's sweep starts on the body's face, and grazes it along the curves that
            // bound the piece there.
            let facts = crate::blend::shared_edges(&out, &piece);
            let known = boolean::Known {
                contacts: touching(&out, &piece, &facts, &grazing),
                facts,
                ..Default::default()
            };
            out = boolean::boolean_known(ctx, &out, &piece, boolean::Op::Union, &known)?;
        }
    }
    Ok(out)
}

/// Where an edge of `a` or `b` given in `facts` as lying on a face of the other runs along one of
/// the body's characteristic curves at the start, `grazing`, the faces that meet at it touch the
/// other along it: the body's surface and every sheet swept from such a curve share their tangent
/// plane there, since the motion moves the body along it. Each such face pair touches along the
/// stretch of the curve the edge covers.
fn touching(
    a: &Brep,
    b: &Brep,
    facts: &crate::topo::Facts,
    grazing: &[(Curve, (f64, f64))],
) -> Vec<boolean::Touching> {
    let owners = |x: &Brep| {
        let mut out: HashMap<EdgeId, Vec<FaceId>> = HashMap::default();
        for f in x.face_ids() {
            for &lp in &x.face(f).loops {
                for &c in &x.lp(lp).coedges {
                    let list = out.entry(x.coedge(c).edge).or_default();
                    if !list.contains(&f) {
                        list.push(f);
                    }
                }
            }
        }
        out
    };
    let own_faces = [owners(a), owners(b)];
    let mut out = Vec::new();
    for of in &facts.on_face {
        let own = if of.side == 0 { a } else { b };
        let e = own.edge(of.edge);
        let Some(c) = e.curve.as_ref() else {
            continue;
        };
        let at = [0.0, 0.5, 1.0].map(|f| c.eval(e.range.0 + (e.range.1 - e.range.0) * f));
        let found = grazing.iter().find_map(|(g, r)| {
            let fits = at.map(|p| boolean::csi::curve_distance(g, *r, p));
            fits.iter()
                .all(|&(d, _)| d <= tol::LINEAR)
                .then(|| (g, (fits[0].1.min(fits[2].1), fits[0].1.max(fits[2].1))))
        });
        let Some((g, range)) = found else {
            continue;
        };
        if range.1 <= range.0 {
            continue;
        }
        for &f in own_faces[of.side]
            .get(&of.edge)
            .map_or(&[][..], Vec::as_slice)
        {
            let faces = if of.side == 0 {
                [f, of.face]
            } else {
                [of.face, f]
            };
            out.push(boolean::Touching {
                faces,
                at: boolean::Touched::Along(g.clone(), range),
            });
        }
    }
    // A sheet swept from a characteristic curve touches the body's surface at the curve's ends
    // too, where the face it bounds meets the next across the body's edge with the same tangent
    // plane: each face of one solid with a vertex there touches each face of the other with one
    // whose tangent plane is the same.
    let ends = grazing.iter().flat_map(|(g, r)| [g.eval(r.0), g.eval(r.1)]);
    let at_point = |x: &Brep, p: Point3| -> Vec<FaceId> {
        x.face_ids()
            .filter(|&f| {
                x.face(f).loops.iter().any(|&lp| {
                    x.lp(lp).coedges.iter().any(|&c| {
                        let e = x.edge(x.coedge(c).edge);
                        [e.start, e.end]
                            .iter()
                            .any(|&v| x.vertex(v).point.dist(p) <= tol::LINEAR)
                    })
                })
            })
            .collect()
    };
    let normal = |x: &Brep, f: FaceId, p: Point3| {
        let s = &x.face(f).surface;
        let uv = s.project(p);
        s.normal(uv.x, uv.y)
    };
    for p in ends {
        for fa in at_point(a, p) {
            for fb in at_point(b, p) {
                if normal(a, fa, p).cross(normal(b, fb, p)).norm() <= tol::TANGENT {
                    out.push(boolean::Touching {
                        faces: [fa, fb],
                        at: boolean::Touched::At(p),
                    });
                }
            }
        }
    }
    out
}
