//! A sweep by carving at a size of cell found from the body and the build itself.
//!
//! A cell has to tell apart what is as wide as it and no more: two pieces of the wall on two sheets,
//! that a curve between them be looked for. Where the curve goes, and what narrower pieces hang on it,
//! is told by the sheets themselves: every curve that leaves each corner is followed, however short
//! ([`super::walk`]). So a short edge asks for small cells only where nothing else leads to it.
//!
//! The first cells are sized for something the body's edges span, `w` ([`spans`]): no larger than
//! `w/√3`, so that a cell's half diagonal is no more than `w/2`. It is the narrowest of all where
//! a carve that fine is within reach, and else the narrowest for which it is ([`begun`]). The edges
//! narrower than `w` are then read along the motion ([`super::tracks`]): each point of them on the
//! wall leads to the curves about it, and the solid has to end there. Cells are parted further only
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
//! that holds no such ball, no cell's center or wall point in either carve, and no point read of a
//! narrower edge. That the curves and faces are the same at two sizes is evidence, not proof, that
//! there is none. And a wall cell's center is taken to be as deep as the climb from its reads found
//! it, but for one the solid holds deeper, which is searched to the end: a top both missed would go
//! unseen.

use super::build::{Cut, Made, Refusal, Report, Stock, moved, too_many};
use super::tracks::spans;
use super::walk::unsupported;
use super::{MOST, joined};
use crate::{Error, Result, ctx::Ctx as Run, math::Point3, sweep::Motion, topo::Brep};

/// The size of the first cells for what spans `w`: a cell's half diagonal is then no more than `w/2`.
fn size_for(w: f64) -> f64 {
    w / 3f64.sqrt()
}

/// What the first cells are sized for, of `spans`, what the body's edges span with the least first,
/// and the carve in cells of that size: the narrowest span such that a carve in cells half as wide, by
/// which the solid is taken, comes to fewer than `most` wall cells. How many it comes to is told
/// from a carve sized for the widest span first, and then from each sized for a narrower one, which is
/// taken where its own count says so too. Where it comes to so many for every span, the widest.
pub(super) fn begun(
    stock: &Stock,
    spans: &[f64],
    most: usize,
    rep: &mut Report,
) -> Result<(f64, Cut)> {
    let cut = |w: f64, rep: &mut Report| stock.cut((size_for(w), size_for(w)), rep);
    let mut w = *(spans.last()).ok_or_else(|| unsupported("a body with no edges"))?;
    let mut own = cut(w, rep)?.ok_or_else(too_many)?;
    // The last carve's count and the size it was for, and the widest span found to be too narrow.
    let (mut told, mut over) = ((own.cells(), w), 0.0);
    let within = |(cells, of): (usize, f64), s: f64| {
        stock.cells_at((cells, size_for(of)), 0.5 * size_for(s)) < most as f64
    };
    while let Some(&s) = (spans.iter()).find(|&&s| s > over && s < w && within(told, s)) {
        let finer = cut(s, rep)?;
        told = (finer.as_ref().map_or(MOST, Cut::cells), s);
        match finer.filter(|_| within(told, s)) {
            Some(finer) => (w, own) = (s, finer),
            None => over = s,
        }
    }
    Ok((w, own))
}

/// The volume `body` sweeps as `motion` carries it, by carving: see the module's own words for
/// how its cells are sized and what is proved of the solid. All that is out of the method's
/// reach is refused, naming why ([`crate::Error::Unsupported`]).
pub(crate) fn sweep(run: &Run, body: &Brep, motion: &Motion, name: &str) -> Result<Brep> {
    tried(run, body, motion, name).and_then(|got| got)
}

/// [`sweep`], telling a body or a motion the method does not take, the outer error, found before
/// any cell is parted, from a sweep it took and refused, the inner one.
pub(crate) fn tried(run: &Run, body: &Brep, motion: &Motion, name: &str) -> Result<Result<Brep>> {
    told(run, body, motion, name, &mut Report::default(), false)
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
    told(run, body, motion, name, rep, once).and_then(|got| got)
}

/// [`tried`], saying in `rep` what it found, as [`sweep_told`] does.
fn told(
    run: &Run,
    body: &Brep,
    motion: &Motion,
    name: &str,
    rep: &mut Report,
    once: bool,
) -> Result<Result<Brep>> {
    let spans = spans(body);
    let mut split = None;
    // The cells' size that the solid is taken by, and what is read of the edges too narrow for them.
    let mut held = (0.0, Vec::new());
    let got = moved(run, body, motion, &mut |stock| {
        // The solid a carve of `stock` leads to, with the cells' size it is taken by and what is
        // read of the edges too narrow for them.
        let carved = |stock: &Stock, rep: &mut Report| {
            let (w, cut) = begun(stock, &spans, MOST, rep)?;
            let mut stock = stock.clone();
            let side = 0.5 * size_for(w);
            if spans[0] < w {
                stock.tracks = stock.read_tracks(w, side)?;
            }
            let kept = (side, stock.tracks.clone());
            Ok::<_, Error>((settled(&stock, (size_for(w), cut), name, rep), kept))
        };
        let mut got;
        (got, held) = carved(stock, rep)?;
        // A spline face's grazing sheet is kept whole where it can be.
        if got.as_ref().is_err_and(|e| *e != Error::Canceled)
            && let Some(parted) = stock.parted()?
        {
            *rep = Report::default();
            (got, held) = carved(&parted, rep)?;
        }
        if got.as_ref().is_err_and(|e| *e != Error::Canceled) {
            split = stock.split();
        }
        Ok(got)
    })?;
    let (Err(why), Some(split)) = (&got, split) else {
        return Ok(got);
    };
    let whole = joined::sweep(run, (body, motion), split, name, rep, once).and_then(|whole| {
        #[cfg(test)]
        rep.sheets.clear();
        // Each part agrees with its own carve. What the two make together is held against one of
        // the whole body and motion, in cells as wide as the second carve of a solid built in one.
        moved(run, body, motion, &mut |stock| {
            let mut stock = stock.clone();
            stock.tracks = held.1.clone();
            stock.hold(&whole, held.0, rep)
        })?;
        Ok(whole)
    });
    Ok(whole.map_err(|e| match e {
        Error::Canceled => e,
        e => Error::Unsupported(format!("{why}; and in two parts: {e}")),
    }))
}

/// The solid two carves in a row lead to, the first `begun`, in cells no larger than `first`.
fn settled(
    stock: &Stock,
    (first, begun): (f64, Cut),
    name: &str,
    rep: &mut Report,
) -> Result<Brep> {
    let (mut coarse, mut finest) = (first, first);
    // The corners and what is made of them, as the last carve that led to any had them.
    let mut last: Option<(Vec<Point3>, Made)> = None;
    let mut before = Vec::new();
    let mut stock = stock.clone();
    let mut roomed = false;
    let mut begun = Some(begun);
    // Why the cells before these led to no solid.
    let mut refused = None;
    loop {
        let mut cut = match begun.take() {
            Some(cut) => cut,
            None => match stock.cut((coarse, finest), rep)? {
                Some(cut) => cut,
                None => return Err(refused.unwrap_or_else(too_many)),
            },
        };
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
            rep.rounds.push((cut.cells(), why.to_string()));
            finest *= 0.5;
            match stock.part(cut, finest, rep)? {
                Some(finer) => cut = finer,
                None => return Err(why),
            }
        };
        rep.rounds.push((cut.cells(), why.to_string()));
        refused = Some(why);
        (coarse, finest) = (0.5 * coarse, 0.5 * finest);
    }
}
