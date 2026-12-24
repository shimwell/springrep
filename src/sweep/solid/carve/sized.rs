//! A sweep by carving at a size of cell found from the body and the build itself.
//!
//! The narrowest thing the body's edges span, `w` ([`narrowest`]), sets the first cells: no larger
//! than `w/√3`, so that a cell's half diagonal is no more than `w/2`. Cells are parted further only
//! where their labels differ, and further yet while the curves and faces they lead to leave some
//! of them unaccounted for. What comes of it is taken once cells of half the size, parted as far
//! and once more, lead to the same corners, curves and regions, and the solid built of those
//! agrees with every cell of theirs ([`super::witness`]).
//!
//! What that says, and what it does not. Every point of space lies in a cell of the finer carve:
//! one proved inside the sweep or outside it, where the solid is held to be so too, or a wall
//! cell, whose center the solid is held to hold just where the sweep does. The finer cells' half
//! diagonal is no more than `w/4`, so a ball of radius `w/4` holds the center of the cell its own
//! center is in: no such ball lies in the one solid and outside the other. What may still differ
//! is a pocket, a slit, a sliver, or the last opening of a hole that the motion all but closes,
//! that holds no such ball, and no cell's center or wall point in either carve. That the curves and
//! faces are the same at two sizes is evidence, not proof, that there is none. And a wall cell's
//! center is taken to be as deep as the climb from its reads found it, but for one the solid holds
//! deeper, which is searched to the end: a top both missed would go unseen.

use super::build::{Made, Refusal, Report, Stock, moved};
use super::joined;
use super::walk::unsupported;
use crate::{Error, Result, ctx::Ctx as Run, math::Point3, measure, sweep::Motion, topo::Brep};

/// A carve of so many wall cells or more is not parted again: a fail-safe; a sweep not settled by then is
/// refused, naming what kept it from being. One parting may leave a carve with more.
const MOST: usize = 1 << 20;

/// The narrowest thing the edges of `body` span: of an edge between two vertices how far apart
/// they are, of one that closes on itself its length over π, the diameter of a circle that long. A
/// seam counts: it spans a face that has no other edge across it, as a disc's rim. `None` where
/// the body has no edge.
fn narrowest(body: &Brep) -> Option<f64> {
    body.edge_ids()
        .filter(|&e| body.edge(e).curve.is_some())
        .map(|e| {
            let edge = body.edge(e);
            if edge.start == edge.end {
                measure::edge_length(body, e) / std::f64::consts::PI
            } else {
                body.vertex(edge.start)
                    .point
                    .dist(body.vertex(edge.end).point)
            }
        })
        .min_by(f64::total_cmp)
}

/// The volume `body` sweeps as `motion` carries it, by carving: see the module's own words for
/// how its cells are sized and what is proved of the solid. All that is out of the method's
/// reach is refused, naming why ([`crate::Error::Unsupported`]).
pub(crate) fn sweep(run: &Run, body: &Brep, motion: &Motion, name: &str) -> Result<Brep> {
    sweep_told(run, body, motion, name, &mut Report::default(), false)
}

/// [`sweep`], saying in `rep` what it found: of a sweep built in two ([`joined`]), of the last part,
/// but for the cells, their bracket and the witness, which are of the carve of the whole.
/// `once` tells that the motion is a part of one cut already.
pub(crate) fn sweep_told(
    run: &Run,
    body: &Brep,
    motion: &Motion,
    name: &str,
    rep: &mut Report,
    once: bool,
) -> Result<Brep> {
    let first = narrowest(body).ok_or_else(|| unsupported("a body with no edges"))? / 3f64.sqrt();
    let mut split = None;
    let got = moved(run, body, motion, &mut |stock| {
        let got = settled(stock, first, name, rep);
        if got.as_ref().is_err_and(|e| *e != Error::Canceled) {
            split = stock.split();
        }
        got
    });
    let (Err(why), Some(split)) = (&got, split) else {
        return got;
    };
    let told = |e| match e {
        Error::Canceled => e,
        e => Error::Unsupported(format!("{why}; and in two parts: {e}")),
    };
    let whole = joined::sweep(run, (body, motion), split, name, rep, once).map_err(told)?;
    #[cfg(test)]
    rep.sheets.clear();
    // Each part agrees with its own carve. What the two make together is held against one of the
    // whole body and motion, in cells as wide as the second carve of a solid built in one.
    let side = 0.5 * first;
    let mut hold = |stock: &Stock| stock.hold(&whole, side, rep);
    moved(run, body, motion, &mut hold).map_err(told)?;
    Ok(whole)
}

/// The solid two carves in a row lead to, the first in cells no larger than `first`.
fn settled(stock: &Stock, first: f64, name: &str, rep: &mut Report) -> Result<Brep> {
    let (mut coarse, mut finest) = (first, first);
    // The corners and what is made of them, as the last carve that led to any had them.
    let mut last: Option<(Vec<Point3>, Made)> = None;
    let mut before = Vec::new();
    let mut stock = stock.clone();
    let mut roomed = false;
    loop {
        let mut cut = stock.cut((coarse, finest), rep)?;
        // What is out of reach for another reason than the cells' size: come to at two sizes in a
        // row, it is taken to stay.
        let mut shape = false;
        let why = loop {
            // Only from cells just twice as wide.
            let kept = std::mem::take(&mut before);
            let why = match stock.plan(&cut, &kept, rep) {
                Ok(plan) => {
                    // The first curves followed tell where the rooms' sides are to stand from then on.
                    if !std::mem::replace(&mut roomed, true)
                        && let Some(sheets) = plan.roomed()
                    {
                        stock.sheets = sheets;
                        continue;
                    }
                    let corners = plan.corners();
                    let same = last.as_ref().is_some_and(|(at, made)| {
                        at.len() == corners.len() && plan.made(at).as_ref() == Some(made)
                    });
                    if same {
                        match stock.build(plan, &cut, name, rep) {
                            Err(Refusal::Solid(e)) => break e,
                            got => return got.map_err(Refusal::error),
                        }
                    }
                    let made = plan
                        .made(&corners)
                        .ok_or_else(|| unsupported("a curve that ends at no corner"))?;
                    last = Some((corners, made));
                    before = plan.kept();
                    break unsupported("the solid is not the same at two sizes of cell in a row");
                }
                Err(Refusal::Shape(e)) => {
                    if shape || e == Error::Canceled {
                        return Err(e);
                    }
                    // Smaller cells do not help with these.
                    if let Some(known) = stock.known() {
                        return Err(unsupported(&format!("{known} ({e})")));
                    }
                    shape = true;
                    e
                }
                Err(e) => {
                    shape = false;
                    e.error()
                }
            };
            if cut.cells() >= MOST {
                return Err(why);
            }
            rep.rounds.push((cut.cells(), why.to_string()));
            finest *= 0.5;
            cut = stock.part(cut, finest, rep)?;
        };
        if cut.cells() >= MOST {
            return Err(why);
        }
        rep.rounds.push((cut.cells(), why.to_string()));
        (coarse, finest) = (0.5 * coarse, 0.5 * finest);
    }
}
