//! The body's edges narrower than the cells, read along the motion.
//!
//! A cell tells what is as wide as it, and what a narrow edge sweeps is as long as the motion is: to
//! find it by cells takes as many as it is narrow, squared. But its track is a line, whose every point
//! is known exactly. So it is read there instead, at its ends and its middle, at instants no farther
//! apart than the point moves a cell's side in: the narrowest features are sampled on their own curves,
//! apart from what is wider, as meshes of piecewise smooth bodies are refined (Cheng, Dey and Ramos,
//! "Delaunay refinement for piecewise smooth complexes", Discrete & Computational Geometry 43(1), 2010).
//!
//! A point the body holds at no instant deeper than the tolerance is on the wall. Where no curve
//! followed from the cells comes by such a one, a curve is looked for from it, and all that hang on
//! it are followed with it ([`Net::follow_tracks`]). And the solid built has to hold each point
//! read, and to end at each on the wall ([`super::witness`]).
//!
//! What may still go unseen of these is what shows for less than a cell's side along its track and
//! hangs on no curve found. A seam is not read: the edges at its ends are, where they are narrow.

use super::{
    Kind, WallPoint,
    build::Stock,
    shared::{self, Crew},
    walk::{Contact, Found, Job, Near, Net, SAME},
};
use crate::{Error, Result, math::Point3, measure, sweep::solid::trim::Part, topo::Brep};

/// A point of a narrow edge at an instant.
#[derive(Clone, Copy)]
pub(super) struct Track {
    /// The edge, by its place in the net, and what it spans.
    edge: usize,
    span: f64,
    pub at: WallPoint,
    /// Whether the body holds it no deeper than the tolerance all along the motion.
    pub shown: bool,
}

/// What each edge of `body` spans, the least first: of an edge between two vertices how far apart
/// they are, of one that closes on itself its length over π, the diameter of a circle that long. A
/// seam counts: it spans a face that has no other edge across it, as a disc's rim.
pub(super) fn spans(body: &Brep) -> Vec<f64> {
    let mut all: Vec<f64> = (body.edge_ids())
        .filter(|&e| body.edge(e).curve.is_some())
        .map(|e| {
            let edge = body.edge(e);
            if edge.start == edge.end {
                measure::edge_length(body, e) / std::f64::consts::PI
            } else {
                (body.vertex(edge.start).point).dist(body.vertex(edge.end).point)
            }
        })
        .collect();
    all.sort_unstable_by(f64::total_cmp);
    all
}

impl Stock<'_> {
    /// The points read of the edges that span less than `under`, at instants in which none moves
    /// farther than `step`.
    pub(super) fn read_tracks(&self, under: f64, step: f64) -> Result<Vec<Track>> {
        let (net, carve) = (self.net(step)?, self.carve);
        let mut out = Vec::new();
        for (edge, ed) in net.edges.iter().enumerate() {
            let (a, b) = ed.range;
            let ends = [a, 0.5 * (a + b), b].map(|t| ed.curve.eval(t));
            let span = if ed.closed {
                measure::edge_length(self.body, ed.id) / std::f64::consts::PI
            } else {
                ends[0].dist(ends[2])
            };
            if span >= under {
                continue;
            }
            for y in ends {
                let mut tau = 0.0;
                loop {
                    self.run.poll()?;
                    let p = carve.pose(tau).point(y);
                    let at = WallPoint {
                        p,
                        off: 0.0,
                        tau,
                        foot: y,
                        part: Part::Edge(ed.id),
                        kind: match tau {
                            0.0 => Kind::Cap(false),
                            1.0 => Kind::Cap(true),
                            _ => Kind::Edge,
                        },
                    };
                    out.push(Track {
                        edge,
                        span,
                        at,
                        shown: false,
                    });
                    if tau >= 1.0 {
                        break;
                    }
                    // As its speed there tells, and halved until it is so.
                    let speed = carve.motion.body_twist(tau).at(y).norm();
                    let mut by = (step / speed).min(1.0 - tau);
                    while tau + by > tau && carve.pose(tau + by).point(y).dist(p) > step {
                        by *= 0.5;
                    }
                    tau = (tau + by).max(tau.next_up()).min(1.0);
                }
            }
        }
        let of = (self.body, carve.motion);
        let shown = shared::each(&net, of, out.len(), &|| Some(()), &|net, (), i| {
            Ok(net.buried(out[i].at.p)?.is_none())
        })?;
        for (t, shown) in out.iter_mut().zip(shown) {
            t.shown = shown?;
        }
        Ok(out)
    }

    /// How many wall cells a carve that comes to `cells` in cells for the size `of` comes to, about, for
    /// `size`: a surface's cells grow as the square of how much smaller they are.
    pub(super) fn cells_at(&self, (cells, of): (usize, f64), size: f64) -> f64 {
        let level = |size: f64| self.carve.depth_for(size) as f64;
        cells as f64 * (2.0 * (level(size) - level(of))).exp2()
    }
}

impl Net<'_> {
    /// Follows a curve from each point of `tracks` on the wall that none followed comes by, and all that
    /// hang on it. One comes by where it bounds what the edge sweeps no farther from the point than
    /// the edge is wide.
    ///
    /// A point may be on the wall and the curve through it not, but for that one point: as where a face
    /// slides in its own plane, and what its edges leave of it covers the point. A curve that cannot be
    /// followed is let go with all that was found from it. That proves nothing, and need not: a solid
    /// that lacks what the point is of is refused by the point itself.
    pub(super) fn follow_tracks(&mut self, tracks: &[Track], crew: &Crew) -> Result<()> {
        for t in tracks.iter().filter(|t| t.shown) {
            self.run.poll()?;
            let reach = t.span.max(SAME);
            if self
                .edge_sheet(t.edge)
                .is_none_or(|s| self.bounded(s, t.at.p, reach))
            {
                continue;
            }
            let own = Contact {
                tau: t.at.tau,
                y: t.at.foot,
            };
            let near = Near {
                mid: t.at.p,
                reach,
                contacts: [own; 2],
            };
            let job = Job::Near(near, Vec::new().into());
            if let Found::Near(Some((sys, z)), _) = self.follow_one(job, crew)? {
                let before = (self.curves.clone(), self.corners.clone());
                match self.seed(sys, z, crew) {
                    Err(Error::Canceled) => return Err(Error::Canceled),
                    Err(_) => {
                        crew.drop_orders();
                        (self.curves, self.corners) = before;
                    }
                    Ok(_) => {}
                }
            }
        }
        Ok(())
    }

    /// Whether a curve followed that parts sheet `s` from another passes within `within` of `p`.
    fn bounded(&self, s: usize, p: Point3, within: f64) -> bool {
        let own = self.curves.iter().filter(|c| c.beside.contains(&s));
        own.into_iter().any(|c| c.passes(p, within))
    }
}
