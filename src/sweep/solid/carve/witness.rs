//! The carve as a witness of the solid built from it: whether the two agree in every cell.
//!
//! The solid's faces come from curves followed from the cells' labels, so a feature whose labels
//! led to no curve is missing from it. The carve's classes owe nothing to those curves. A cell it
//! proves wholly inside the sweep (or wholly outside) has a ball about its center, its own half
//! diagonal `r` in radius, that no wall enters; so the solid's boundary must stay out of that
//! ball, with the center on the right side of it. Where that holds for every such cell, the solid
//! and the sweep differ inside wall cells alone.
//!
//! In a wall cell the reach at the center says more than the side. A center the body reaches `D`
//! deep, `D > 0`, has a ball of radius `D` about it inside the sweep. A center outside has the
//! sweep just `−D` away, the least distance the body comes within over the motion. And a wall
//! point lies on the sweep's boundary, on the sheet its label names.
//!
//! At a wall point the face must be on the label's sheet, or beside one that is: this is only a
//! check of the labels, as two sheets that both pass within the tolerance of a point are one wall
//! there.
//!
//! A wall point is one the body holds no deeper than the tolerance at any instant. Beside a sharp edge
//! of the body it may lie farther than that from the sweep's boundary, and the point its label's sheet
//! has there is asked in its place.
//!
//! What is left unseen is a piece of a wall cell that holds neither its center nor its wall point
//! and comes no nearer the center than the wall does: nothing smaller than the stated resolution
//! is promised to be there, or to be told from its surroundings.

use super::walk::{Net, SAME, unsupported};
use super::{Label, Outcome, shared, tracks::Track};
use crate::sweep::{
    Motion,
    solid::trim::{Body, Part},
};
use crate::{
    Result,
    hash::HashMap,
    math::Point3,
    tol,
    topo::{Brep, FaceId},
};

/// What the witness found.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Witness {
    /// A place where the solid and the carve disagree, and what about.
    pub first: Option<(Point3, &'static str)>,
    /// Wall points not on a face of their label's sheet.
    pub off_sheet: usize,
    /// Wall cells with no wall point: only their centers are asked.
    pub blind: usize,
    /// Wall points the body turns out to hold at an instant their labels missed: none after all.
    pub misled: usize,
    /// Cells wholly inside or outside: off are those the solid's boundary enters or stands on the
    /// wrong side of.
    pub settled: Asked,
    /// Wall cells by their centers: off are those nearer the boundary than their depth allows, on
    /// its wrong side, or, outside, not as far as the body stays away.
    pub centers: Asked,
    /// Wall points: off are those off the boundary.
    pub points: Asked,
    /// Points read of the body's edges narrower than the cells: off are those out of the solid, and
    /// those on the wall that are not on its boundary.
    pub tracks: Asked,
}

impl Witness {
    fn against(&mut self, p: Point3, what: &'static str) {
        self.first.get_or_insert((p, what));
    }

    /// An error naming the place of a disagreement, if there is one.
    pub(crate) fn verdict(&self) -> Result<()> {
        match self.first {
            None => Ok(()),
            Some((p, what)) => Err(unsupported(&format!(
                "the solid built disagrees with the carve: {what} at {p:?} ({} of {} settled cells, {} of {} wall cells' centers, {} and {} of {} wall points, {} of {} points of narrow edges); a smaller resolution may tell its features apart",
                self.settled.off,
                self.settled.all,
                self.centers.off,
                self.centers.all,
                self.points.off,
                self.off_sheet,
                self.points.all,
                self.tracks.off,
                self.tracks.all
            ))),
        }
    }
}

/// How places of one kind stand to the solid.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Asked {
    pub all: usize,
    pub off: usize,
    /// The most any stands off what it should, where that is read.
    pub worst: f64,
}

/// What one wall cell says of the solid: how far its center's depth is off, and what its wall point
/// is found to be with how far that lies from the boundary, where it has one.
struct Cell {
    center: f64,
    point: Option<(Point, f64)>,
}

#[derive(Clone, Copy, PartialEq)]
enum Point {
    On,
    Misled,
    OffWall,
    OffSheet,
}

/// Holds `solid` against the carve it was built from, `body` carried by `motion`; `sheets` are the
/// sheets each of its faces was drawn on, where that is known: which sheet a wall point's face is of is
/// not asked else. The solid has to hold each point of `tracks` too.
pub(super) fn witness(
    net: &Net,
    of: (&Brep, &Motion),
    (out, labels): (&Outcome, &[Label]),
    (tracks, solid): (&[Track], &Brep),
    sheets: Option<&HashMap<FaceId, Vec<usize>>>,
) -> Result<Witness> {
    let read = || Body::of(solid);
    if read().is_none() {
        return Err(unsupported("a solid whose depth is not read"));
    }
    let mut w = Witness::default();
    let entered = shared::each(net, of, out.settled.len(), &read, &|net, body, i| {
        let (level, ijk, removed) = out.settled[i];
        let (c, r) = net.carve.cell(level, ijk);
        let d = body.nearest_within(c, r).0;
        (if removed { d } else { -d }) < r - tol::LINEAR
    })?;
    w.settled.all = entered.len();
    for (&(level, ijk, removed), _) in out.settled.iter().zip(entered).filter(|x| x.1) {
        w.settled.off += 1;
        w.against(
            net.carve.cell(level, ijk).0,
            if removed {
                "a cell the body fills is not wholly in it"
            } else {
                "a cell the body never enters is not wholly out of it"
            },
        );
    }
    let mut across: HashMap<FaceId, Vec<FaceId>> = HashMap::default();
    for e in solid.edge_ids() {
        let fs: Vec<FaceId> = solid
            .edge_uses(e)
            .iter()
            .map(|&c| solid.coedge_face(c))
            .collect();
        for &f in &fs {
            across.entry(f).or_default().extend(&fs);
        }
    }
    let on =
        |f: FaceId, s: usize| sheets.is_none_or(|of| of.get(&f).is_some_and(|x| x.contains(&s)));
    let cells = shared::each(net, of, labels.len(), &read, &|net, body, i| {
        let (f, l) = (&out.fine[i], &labels[i]);
        let r = net.carve.cell(f.level, f.ijk).1;
        // The reach read at the center: a depth the body does reach, so where it is more than
        // zero the solid must be as deep there or deeper; where less, just as far.
        // Its runs hold every instant the reach is no less than `−r`, so farther out than that no
        // reach is known but that it is farther.
        let d = body.nearest_within(f.center, 3.0 * r).0.max(-r);
        let amiss = |top: f64| {
            if top > 0.0 {
                top - d
            } else {
                (top.max(-r) - d).abs()
            }
        };
        let mut center = amiss(l.top);
        if center > SAME && l.top <= 0.0 && d > l.top {
            // A label climbs to one top of each of its runs, and may have missed a higher one.
            center = amiss(net.carve.deepest(f, r, d - SAME)?);
        }
        let Some(p) = l.wall else {
            return Ok(Cell {
                center,
                point: None,
            });
        };
        let d = body.nearest_within(p.p, r).0.abs();
        let place = net.place(&p);
        let near = body.near_parts(p.p, tol::LINEAR);
        let named = near.iter().any(|&(part, _)| match part {
            // Two sheets may leave each other so slowly from the edge they meet on that the point
            // lies on both: so the sheet of a face across an edge is as good.
            Part::Face(f) => place.is_none_or(|(s, _)| {
                on(f, s) || across.get(&f).is_some_and(|g| g.iter().any(|&g| on(g, s)))
            }),
            // Sheets meet on an edge of the solid, and a label may name any that runs into it.
            Part::Edge(_) => true,
        });
        // The point is where the body's depth is nothing to within the tolerance. Beside a sharp edge of
        // the body the sweep may hold such a point deeper than that, by as much as the wedge is
        // sharp: the wall is then where the label's own sheet has it, in the same cell.
        let on_sheet = || -> Result<bool> {
            let at = place.and_then(|(s, q)| net.sheets[s].point(q));
            let Some(at) = at.filter(|at| at.dist(p.p) <= r) else {
                return Ok(false);
            };
            Ok(body.nearest_within(at, r).0.abs() <= SAME && net.buried(at)?.is_none())
        };
        let point = if named && (d <= SAME || on_sheet()?) {
            Point::On
        } else if net.buried(p.p)?.is_some() {
            // A slide misled by a missed top ends inside the sweep: its point is no wall point.
            Point::Misled
        } else if d > SAME {
            Point::OffWall
        } else {
            Point::OffSheet
        };
        let point = Some((point, d));
        Ok(Cell { center, point })
    })?;
    for ((f, l), cell) in out.fine.iter().zip(labels).zip(cells) {
        let cell: Cell = cell?;
        w.centers.all += 1;
        w.centers.worst = w.centers.worst.max(cell.center);
        if cell.center > SAME {
            w.centers.off += 1;
            w.against(
                f.center,
                "a wall cell's center is not as deep in it as in the sweep",
            );
        }
        let (Some(p), Some((point, d))) = (l.wall, cell.point) else {
            w.blind += 1;
            continue;
        };
        w.points.all += 1;
        if point == Point::Misled {
            w.misled += 1;
            continue;
        }
        w.points.worst = w.points.worst.max(d);
        if point == Point::OffWall {
            w.points.off += 1;
            w.against(p.p, "a wall point is not on its boundary");
        } else if point == Point::OffSheet {
            w.off_sheet += 1;
            w.against(p.p, "a wall point is on no face of its own sheet");
        }
    }
    // The body holds each point at its instant, so the solid has to; and it ends at one on the wall. On
    // what sheet is not asked: two may both pass within the tolerance of it, and a feature the solid
    // lacks has a point farther than that from its boundary, or it is none.
    let off = shared::each(net, of, tracks.len(), &read, &|_, body, i| {
        let d = body.nearest_within(tracks[i].at.p, SAME).0;
        if tracks[i].shown { d.abs() } else { -d }
    })?;
    for (t, off) in tracks.iter().zip(off) {
        w.tracks.all += 1;
        w.tracks.worst = w.tracks.worst.max(off);
        if off > SAME {
            w.tracks.off += 1;
            w.against(
                t.at.p,
                "a point of an edge narrower than the cells is not on its boundary",
            );
        }
    }
    Ok(w)
}
