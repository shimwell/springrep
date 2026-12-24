//! Faces narrower than the tolerance, taken out where their two sides are one edge.
//!
//! Two curves that bound one region may leave a corner tangent to each other: at a swallowtail, or
//! where an edge slides along itself. Or a short curve may lie all its length within `tol::LINEAR` of
//! the one it meets at a corner. Between them the region is narrower than the tolerance for a stretch
//! far longer than the corner is wide, and no point there is told from either curve.
//!
//! The rule: a region between two curves is no face where they are within the tolerance of each other.
//! There the two are one edge, between the faces either side of the region, and the corner of the
//! region is where they part by the tolerance, or where the shorter ends. The place they part at is
//! solved for on the curves, and one vertex stands there, midway between the two; where the shorter
//! ends its own corner stays, as other curves may end there. The region has no place at the corner it
//! left, and one at the new one ([`Net::shut`]). A seam, which parts a region from itself, may leave a
//! corner tangent to a curve as well, so this is done once the seams are drawn.
//!
//! Two curves that leave a corner at an angle `θ` are within the tolerance of each other beside it as
//! well, for `tol::LINEAR / sin θ`, and a new corner there would only have the same wedge again: such a
//! corner stays. Parting by `θ·s + k·s²`, two curves are tangent as far as the tolerance tells where the
//! bend parts them more than the angle does by the time they are the tolerance apart, which is just where
//! halfway there they are less than 3/8 as far apart ([`BENT`]). At the new corner they part by an angle,
//! for the tangents do there, and it is not moved again.
//!
//! What it changes. A curve is brought to the new corner by no more than the tolerance, and over no
//! more than the stretch the two were one for. An edge farther from the surface of either face than
//! the tolerance is not drawn there, but refused, as every edge is. Assembly takes a vertex and its
//! edges' ends for one within the tolerance, and the witness holds no solid to more. The region taken out
//! is no wider than the tolerance, and the surfaces that take its place are no farther from it than
//! that, so the volume that changes hands along a stretch is of the order of its length times the
//! tolerance squared. A volume read off the solid may change by more, as the edges beside a new corner
//! are drawn anew in their faces' parameters, to the same tolerance as before.
//!
//! Each step takes a stretch of two curves off a region's ring and lengthens no ring, so the steps
//! come to an end.

use super::build::{ASIDE, Half, Region};
use super::walk::{Net, Node, SAME, Sys, Vertex, WallCurve, lengths, unsupported};
use crate::{
    Result,
    boolean::sew::PieceGeom,
    geom::FirstForm,
    math::{Point3, Vec2, Vec3},
    sweep::solid::grazing::FIT,
    tol,
};

/// The most steps down the steepest way, or of Gauss and Newton's, to a place on a sheet: a fail-safe;
/// each brings it nearer. One not near enough by then is none, and its solid is refused.
const STEPS: usize = 64;

/// The share of their gap two curves have halfway, `θ/2 + k/4` to `θ + k`, where the angle and the
/// bend part them alike.
const BENT: f64 = 3.0 / 8.0;

/// The curves of a net with what is built on them: each curve's halves and edge, and the regions.
pub(super) struct Built<'x> {
    pub halves: &'x mut Vec<Half>,
    pub pieces: &'x mut Vec<PieceGeom>,
    pub regions: &'x mut Vec<Region>,
}

/// A curve from one of its ends, along its edge.
#[derive(Clone, Copy)]
struct Way<'x> {
    piece: &'x PieceGeom,
    /// Whether it is taken from its edge's start.
    first: bool,
}

impl Way<'_> {
    fn long(&self) -> f64 {
        self.piece.range.1
    }

    fn t(&self, s: f64) -> f64 {
        if self.first { s } else { self.long() - s }
    }

    fn point(&self, s: f64) -> Point3 {
        self.piece
            .curve
            .as_ref()
            .map_or(Point3::ZERO, |c| c.eval(self.t(s)))
    }

    /// How far along the point nearest `p` lies, of those no farther along than `most`.
    fn foot(&self, p: Point3, most: f64) -> f64 {
        let (a, b) = (self.t(0.0), self.t(most));
        let at = |c: &std::rc::Rc<crate::geom::Curve>| c.project(p, a.min(b), a.max(b));
        self.t(self.piece.curve.as_ref().map_or(a, at))
    }

    fn off(&self, p: Point3) -> f64 {
        self.point(self.foot(p, self.long())).dist(p)
    }
}

/// How far a curve `long` long runs from its start within the tolerance of `other`; `point` tells its
/// point so far along.
fn together(long: f64, point: &dyn Fn(f64) -> Point3, other: &Way) -> f64 {
    let held = |s: f64| other.off(point(s)) <= tol::LINEAR;
    // Outward by doubling, then halved to where the gap is the tolerance, as near as an edge is known.
    let (mut lo, mut hi) = (0.0, tol::LINEAR.min(long));
    while held(hi) {
        if hi >= long {
            return long;
        }
        (lo, hi) = (hi, (2.0 * hi).min(long));
    }
    loop {
        let m = 0.5 * (lo + hi);
        if hi - lo <= FIT || m <= lo || m >= hi {
            return lo;
        }
        if held(m) { lo = m } else { hi = m }
    }
}

/// Whether a curve within the tolerance of `other` for `along` from the corner they share, and no
/// farther, parts from it by its bend: not where that is no farther than the corner itself is wide, nor
/// where they part by their angle.
fn bent(along: f64, point: &dyn Fn(f64) -> Point3, other: &Way) -> bool {
    along > SAME && other.off(point(0.5 * along)) < BENT * tol::LINEAR
}

/// [`Net::along_half`], `at` the half's points on its sheet.
fn along_line(half: &Half, at: &[Point3], share: f64) -> (usize, Vec2) {
    let whole: f64 = at.windows(2).map(|w| w[0].dist(w[1])).sum();
    let mut left = share * whole;
    for (k, w) in at.windows(2).enumerate() {
        let step = w[0].dist(w[1]);
        if left <= step || k + 2 == at.len() {
            let share = (left / step).clamp(0.0, 1.0);
            return (k, half.pts[k].lerp(half.pts[k + 1], share));
        }
        left -= step;
    }
    (0, half.pts[0])
}

/// Two halves in a row on a ring whose curves are one edge from the corner between them.
struct Tip {
    /// The one the ring comes to the corner by, and the one it leaves by.
    halves: [usize; 2],
    /// How far each runs along the other, and whether that is all of it.
    along: [f64; 2],
    whole: [bool; 2],
}

impl Net<'_> {
    /// Takes out of every region what of it is narrower than the tolerance between two curves that
    /// leave one of its corners (see the module's words).
    pub(super) fn thinned(&mut self, on: &mut Built) -> Result<()> {
        let mut moved: Vec<usize> = Vec::new();
        while let Some(tip) = self.narrow(on)? {
            self.run.poll()?;
            let corner = self.zipped(tip, on)?;
            if !moved.contains(&corner) {
                moved.push(corner);
            }
        }
        // Once every curve is drawn for the last time.
        for &corner in &moved {
            self.shut(corner, on)?;
        }
        if !moved.is_empty() {
            for r in on.regions.iter_mut() {
                r.lines = (r.rings.iter())
                    .map(|ring| super::build::corners_line(ring, on.halves))
                    .collect();
            }
        }
        Ok(())
    }

    /// The first corner of a region's ring found that the region is narrower than the tolerance from on.
    fn narrow(&self, on: &Built) -> Result<Option<Tip>> {
        for ring in on.regions.iter().flat_map(|r| &r.rings) {
            for i in 0..ring.len() {
                let before = ring[(i + ring.len() - 1) % ring.len()];
                if let Some(tip) = self.narrow_at([before, ring[i]], on)? {
                    return Ok(Some(tip));
                }
            }
        }
        Ok(None)
    }

    /// The two halves `of`, one after the other on a ring, where the region between them is narrower than
    /// the tolerance from their corner on.
    fn narrow_at(&self, of: [usize; 2], on: &Built) -> Result<Option<Tip>> {
        let [h, g] = of.map(|h| &on.halves[h]);
        if h.curve == g.curve {
            return Ok(None);
        }
        let (a, b) = (&on.pieces[h.curve], &on.pieces[g.curve]);
        if a.curve.is_none() || b.curve.is_none() {
            return Ok(None);
        }
        let ways = [
            Way {
                piece: a,
                first: !h.forward,
            },
            Way {
                piece: b,
                first: g.forward,
            },
        ];
        let [x, y] = ways;
        let along = [
            together(x.long(), &|s| x.point(s), &y),
            together(y.long(), &|s| y.point(s), &x),
        ];
        let whole = [0, 1].map(|k| along[k] >= ways[k].long());
        if !(whole[0] || whole[1] || bent(along[0], &|s| x.point(s), &y)) {
            return Ok(None);
        }
        // The wall lies to the left of the ring: between the two just where the way back is to the left
        // of the way on.
        let out = |k: usize| -> Result<Option<Vec2>> {
            let half = &on.halves[of[k]];
            let s = 0.5 * along[0].min(along[1]);
            let c = half.curve;
            let Some((_, z)) = self.node_at(c, ways[k].t(s), on)? else {
                return Ok(None);
            };
            let share = ways[k].t(s) / ways[k].long();
            let share = if half.forward { share } else { 1.0 - share };
            let Some(q) = self.placed(half, &z, self.along_half(half, share).1)? else {
                return Ok(None);
            };
            let from = if k == 0 {
                half.pts[half.pts.len() - 1]
            } else {
                half.pts[0]
            };
            Ok(Some(q - from))
        };
        let (Some(on), Some(back)) = (out(1)?, out(0)?) else {
            return Ok(None);
        };
        Ok((on.cross(back) > 0.0).then_some(Tip {
            halves: of,
            along,
            whole,
        }))
    }

    /// Whether a seam of sheet `s` along the line of its parameters from `p` to `q` would be one edge for a
    /// way with either half of a ring at the corner it leaves: the one that comes there, and the one that
    /// goes on. The sheet drops in rank at the tip of a crease, so that most lines leave it one way.
    pub(super) fn as_one(
        &self,
        (s, (p, q)): (usize, (Vec2, Vec2)),
        beside: [&Half; 2],
        pieces: &[PieceGeom],
    ) -> bool {
        let Some(long) = self.long(s, p, q) else {
            return false;
        };
        let nowhere = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let point =
            |x: f64| (self.sheets[s].point(p.lerp(q, (x / long).min(1.0)))).unwrap_or(nowhere);
        beside.into_iter().enumerate().any(|(k, h)| {
            let way = Way {
                piece: &pieces[h.curve],
                first: h.forward == (k == 1),
            };
            let along = together(long, &point, &way);
            way.piece.curve.is_some() && (along >= long || bent(along, &point, &way))
        })
    }

    /// Makes the two curves of `tip` one edge from their corner to where they part, and tells
    /// the corner there.
    fn zipped(&mut self, tip: Tip, on: &mut Built) -> Result<usize> {
        // The one that runs along the other all its length; where neither does, the second is cut.
        let long = tip.halves.map(|h| on.pieces[on.halves[h].curve].range.1);
        let short = match tip.whole {
            [true, true] => usize::from(long[1] <= long[0]),
            [true, false] => 0,
            _ => 1,
        };
        let long = 1 - short;
        // Whether each curve starts at the corner, and which of its ends is the other.
        let first = [0, 1].map(|k| on.halves[tip.halves[k]].forward == (k == 1));
        let far = |net: &Self, k: usize, h: usize, on: &Built| {
            net.curves[on.halves[h].curve].ends[usize::from(first[k])]
        };
        let mut halves = tip.halves;
        let corner = if tip.whole[short] {
            far(self, short, halves[short], on)
        } else {
            let to = (first[short], tip.along[short]);
            let (corner, near) = self.cut(halves[short], to, None, on)?;
            halves[short] = near;
            corner
        };
        if !(tip.whole[long] && far(self, long, halves[long], on) == corner) {
            let way = Way {
                piece: &on.pieces[on.halves[halves[long]].curve],
                first: first[long],
            };
            let p = self.corners[corner].p;
            let s = way.foot(p, tip.along[long]);
            let mid = p.lerp(way.point(s), 0.5);
            let (_, near) = self.cut(halves[long], (first[long], s), Some(corner), on)?;
            halves[long] = near;
            // A corner that was one stays: other curves end there, and are not to be moved for this one.
            if !tip.whole[short] {
                self.corners[corner].p = mid;
            }
        }
        self.closed(
            (halves[short], first[short]),
            (halves[long], first[long]),
            on,
        )?;
        // As far on again as the two are one: they turn no more to come to the corner than they do by then.
        let over = tip.along[0].max(tip.along[1]);
        for c in 0..self.curves.len() {
            if self.curves[c].ends.contains(&corner) && !self.uses(c, on).is_empty() {
                let WallCurve { ends, eased, .. } = &mut self.curves[c];
                for k in (0..2).filter(|&k| ends[k] == corner) {
                    eased[k] = Some(eased[k].map_or(over, |e| e.max(over)));
                }
                self.redrawn(c, on)?;
            }
        }
        Ok(corner)
    }

    /// Gives each region one place at `corner`: where two halves of a ring meet there, each comes to the
    /// place of its own curve, and those, no farther apart than the tolerance, may be far apart in the
    /// parameters of a sheet that all but drops in rank there. Midway between them the sheet is midway
    /// between the two curves, where the corner is, but for how it bends in between: from there the place
    /// is brought to where the sheet is no farther from the corner than the two are. A seam the region runs
    /// along both ways comes there twice, whole periods apart, and has to stay so: there the place is
    /// the seam's own, if that is as near.
    fn shut(&self, corner: usize, on: &mut Built) -> Result<()> {
        for r in on.regions.iter() {
            let curves: Vec<usize> = (r.rings.iter().flatten())
                .map(|&h| on.halves[h].curve)
                .collect();
            let both_ways =
                |c: usize| self.is_seam(c) && curves.iter().filter(|&&d| d == c).count() == 2;
            for ring in &r.rings {
                for (i, &g) in ring.iter().enumerate() {
                    if self.ends(&on.halves[g])[0] != corner {
                        continue;
                    }
                    let h = ring[(i + ring.len() - 1) % ring.len()];
                    let (s, to) = (on.halves[g].sheet, on.halves[g].pts[0]);
                    let last = on.halves[h].pts.len() - 1;
                    let from = on.halves[h].pts[last];
                    let by = self.beside(s, from, to) - from;
                    let from = from + by;
                    let q = to.lerp(from, 0.5);
                    let p = self.corners[corner].p;
                    let off = |q: Vec2| self.sheets[s].point(q).map(|x| x.dist(p));
                    let own = [(g, to), (h, from)]
                        .into_iter()
                        .find(|&(h, _)| both_ways(on.halves[h].curve));
                    let own = own.filter(|&(_, q)| off(q).is_some_and(|d| d <= ASIDE));
                    let q = match off(from).zip(off(to)) {
                        _ if own.is_some() => own.map(|o| o.1),
                        None => None,
                        // Where the corner is one curve's own, the place that has it.
                        Some((a, b)) if a.min(b) <= FIT => Some(if a < b { from } else { to }),
                        // Steps that keep across a fold may all but stand still: then the nearest.
                        Some((a, b)) => match self.brought(s, p, q, a.max(b).min(ASIDE)) {
                            None => self.foot(s, p, q)?,
                            q => q,
                        },
                    };
                    let q = q.ok_or_else(|| {
                        unsupported(&format!(
                            "a corner of a face narrower than the tolerance is not on {}",
                            self.sheet_title(s)
                        ))
                    })?;
                    on.halves[g].pts[0] = q;
                    on.halves[h].pts[last] = q - by;
                }
            }
        }
        Ok(())
    }

    /// The halves of curve `c` on the regions' rings.
    fn uses(&self, c: usize, on: &Built) -> Vec<usize> {
        (on.regions.iter().flat_map(|r| r.rings.iter().flatten()))
            .copied()
            .filter(|&h| on.halves[h].curve == c)
            .collect()
    }

    /// Cuts the curve of half `h` in two `s` along from its start or its end, as `first` tells, at the
    /// corner given or a new one; the part up to there is a curve of its own, and the corner and that
    /// part's half beside `h` come back.
    fn cut(
        &mut self,
        h: usize,
        (first, s): (bool, f64),
        corner: Option<usize>,
        on: &mut Built,
    ) -> Result<(usize, usize)> {
        let c = on.halves[h].curve;
        let long = on.pieces[c].range.1;
        let t = if first { s } else { long - s };
        let (i, z) = self.node_at(c, t, on)?.ok_or_else(|| {
            unsupported(&format!(
                "the curve {} is not solved where it parts from another by the tolerance",
                self.title(self.curves[c].sys)
            ))
        })?;
        let corner = corner.unwrap_or_else(|| {
            self.corners.push(Vertex::bare(z.p));
            self.corners.len() - 1
        });
        // A point of the curve no farther off than a corner is wide gives way to the corner's.
        let old = &self.curves[c].nodes;
        let apart = |n: &&Node| n.p.dist(z.p) > tol::LINEAR;
        let head = old[..=i].iter().filter(apart).copied().chain([z]);
        let tail = [z]
            .into_iter()
            .chain(old[i + 1..].iter().filter(apart).copied());
        let (head, tail): (Vec<Node>, Vec<Node>) = (head.collect(), tail.collect());
        let (ends, m) = (self.curves[c].ends, self.curves.len());
        let parts = [(head, [ends[0], corner]), (tail, [corner, ends[1]])];
        let [near, rest] = if first {
            parts
        } else {
            let [head, tail] = parts;
            [tail, head]
        };
        let mut made = self.curves[c].clone();
        (made.nodes, made.ends) = near;
        made.eased[usize::from(first)] = None;
        self.curves.push(made);
        let old = &mut self.curves[c];
        (old.nodes, old.ends) = rest;
        old.eased[usize::from(!first)] = None;
        // Drawn anew once the corner's place is known.
        on.pieces.push(on.pieces[c].clone());
        let mut beside = None;
        for x in self.uses(c, on) {
            let half = &on.halves[x];
            let share = if half.forward {
                t / long
            } else {
                1.0 - t / long
            };
            let (k, q) = self.along_half(half, share);
            let q = self.placed(half, &z, q)?.unwrap_or(q);
            let head: Vec<Vec2> = half.pts[..=k].iter().copied().chain([q]).collect();
            let tail: Vec<Vec2> = [q]
                .into_iter()
                .chain(half.pts[k + 1..].iter().copied())
                .collect();
            // Whether the half leaves from the end the near part is at.
            let leaves = half.forward == first;
            let (near, rest) = if leaves { (head, tail) } else { (tail, head) };
            let made = Half {
                curve: m,
                pts: near,
                ..*half
            };
            on.halves[x].pts = rest;
            on.halves.push(made);
            let n = on.halves.len() - 1;
            for ring in on.regions.iter_mut().flat_map(|r| &mut r.rings) {
                if let Some(at) = ring.iter().position(|&y| y == x) {
                    ring.insert(at + usize::from(!leaves), n);
                }
            }
            if x == h {
                beside = Some(n);
            }
        }
        Ok((
            corner,
            beside.ok_or_else(|| unsupported("a curve on no ring"))?,
        ))
    }

    /// Takes the halves `keep` and `drop`, which a ring runs along one after the other from one corner to
    /// another and back, off it: the curve of `keep` goes on as the edge of the face across that of
    /// `drop`. Each is told with whether its curve starts at the corner the two have between them.
    fn closed(
        &mut self,
        (keep, starts): (usize, bool),
        (drop, first): (usize, bool),
        on: &mut Built,
    ) -> Result<()> {
        let across = (self.uses(on.halves[drop].curve, on).into_iter())
            .find(|&h| h != drop)
            .ok_or_else(|| unsupported("a curve on one ring alone"))?;
        let (own, over) = (&on.halves[keep], &on.halves[across]);
        let made = Half {
            curve: own.curve,
            sheet: over.sheet,
            side: None,
            // From the corner or to it, as the half it takes the place of.
            forward: (over.forward == first) == starts,
            pts: over.pts.clone(),
        };
        let beside = &mut self.curves[own.curve].beside;
        if let Some(k) = beside.iter().position(|&s| s == own.sheet) {
            beside[k] = over.sheet;
        }
        on.halves.push(made);
        let n = on.halves.len() - 1;
        for r in on.regions.iter_mut() {
            for ring in &mut r.rings {
                for h in ring.iter_mut().filter(|h| **h == across) {
                    *h = n;
                }
                ring.retain(|&h| h != keep && h != drop);
            }
            let outer = !r.rings[0].is_empty();
            r.rings.retain(|ring| !ring.is_empty());
            if !outer && !r.rings.is_empty() {
                return Err(unsupported(
                    "a face with a hole, all of it narrower than the tolerance",
                ));
            }
        }
        on.regions.retain(|r| !r.rings.is_empty());
        Ok(())
    }

    /// The edge of curve `c` made anew between its corners, and its halves' places with it.
    fn redrawn(&mut self, c: usize, on: &mut Built) -> Result<()> {
        // Its own end points: an edge is moved to its corners from those.
        let sys = self.curves[c].sys;
        let last = self.curves[c].nodes.len() - 1;
        for k in [0, last] {
            let q = self.curves[c].nodes[k].q;
            if let Some(z) = self.node(sys, q) {
                self.curves[c].nodes[k] = z;
            }
        }
        let own = &self.curves[c];
        let made = self.edge(own, own.ends.map(|v| self.corners[v].p))?;
        on.pieces[c] = self.curves[c].drawn(made);
        for x in self.uses(c, on) {
            let nodes = &self.curves[c].nodes;
            let along = lengths(nodes);
            let whole = along[along.len() - 1];
            let half = &on.halves[x];
            let at = self.laid(half);
            let mut pts = Vec::with_capacity(nodes.len());
            for (z, s) in nodes.iter().zip(&along) {
                let share = if half.forward {
                    s / whole
                } else {
                    1.0 - s / whole
                };
                let q = self.placed(half, z, along_line(half, &at, share).1)?;
                pts.push(q.ok_or_else(|| {
                    unsupported(&format!(
                        "the curve {} is not on {} where a face beside it is narrower than the tolerance",
                        self.title(sys),
                        self.sheet_title(half.sheet)
                    ))
                })?);
            }
            if !half.forward {
                pts.reverse();
            }
            on.halves[x].pts = pts;
        }
        Ok(())
    }

    /// The point of curve `c` at the parameter `t` of its edge, as near as the edge is known, and the step
    /// of its points it is on.
    fn node_at(&self, c: usize, t: f64, on: &Built) -> Result<Option<(usize, Node)>> {
        let WallCurve { sys, nodes, .. } = &self.curves[c];
        let edge = &on.pieces[c];
        let Some(curve) = &edge.curve else {
            return Ok(None);
        };
        let mut from = 0.0;
        for (i, w) in nodes.windows(2).enumerate() {
            let step = w[0].p.dist(w[1].p);
            if t <= from + step || i + 2 == nodes.len() {
                let mut share = ((t - from) / step).clamp(0.0, 1.0);
                let mut best: Option<(f64, Node)> = None;
                let (mut lo, mut hi) = (0.0, 1.0);
                // The parameters halfway between two points lead to a point not quite halfway: the
                // share is moved by what each is off, or to the middle of the shares it lies between
                // where that did not halve it. So each round halves what it is off or those: the one
                // comes to nothing within a double's exponents, the other to what the edge is known to.
                loop {
                    self.run.poll()?;
                    let q = [0, 1].map(|k| w[0].q[k].lerp(w[1].q[k], share));
                    let Some(z) = self.onto(*sys, q, &[]) else {
                        return Ok(None);
                    };
                    let off = t - curve.project(z.p, 0.0, edge.range.1);
                    let halved = best.is_none_or(|b| off.abs() <= 0.5 * b.0);
                    if best.is_none_or(|b| off.abs() < b.0) {
                        best = Some((off.abs(), z));
                    }
                    if off > 0.0 {
                        lo = share
                    } else {
                        hi = share
                    }
                    let near = best.is_some_and(|b| b.0 <= FIT) || (hi - lo) * step <= FIT;
                    if off == 0.0 || near && !halved {
                        break;
                    }
                    let mid = 0.5 * (lo + hi);
                    let next = share + off / step;
                    share = if halved && next > lo && next < hi {
                        next
                    } else {
                        mid
                    };
                }
                return Ok(best.map(|b| (i, b.1)));
            }
            from += step;
        }
        Ok(None)
    }

    /// The place a share of the way along `half`, between its points by their chords, and the point
    /// before it.
    fn along_half(&self, half: &Half, share: f64) -> (usize, Vec2) {
        along_line(half, &self.laid(half), share)
    }

    /// The points of `half` on its sheet.
    fn laid(&self, half: &Half) -> Vec<Point3> {
        (half.pts.iter())
            .map(|&q| self.sheets[half.sheet].point(q).unwrap_or(Point3::ZERO))
            .collect()
    }

    /// The place of `z`, a point of the curve of `half`, in its sheet's parameters, looked for from
    /// `near`: its own where the sheet is one of the curve's, else the foot of the point on it.
    fn placed(&self, half: &Half, z: &Node, near: Vec2) -> Result<Option<Vec2>> {
        let sys: Sys = self.curves[half.curve].sys;
        match half.side {
            Some(side) => Ok(self
                .on_side(sys, side, half.sheet, z, Some(near))
                .map(|q| self.beside(half.sheet, q, near))),
            None => self.foot(half.sheet, z.p, near),
        }
    }

    /// The place on sheet `s` steps down the steepest way from `q` first come within `most` of `p` at: they
    /// all but keep to the way the sheet does not drop in rank.
    fn brought(&self, s: usize, p: Point3, mut q: Vec2, most: f64) -> Option<Vec2> {
        let mut last = f64::INFINITY;
        for _ in 0..STEPS {
            let (at, u, v) = self.sheets[s].d1(q)?;
            let r = p - at;
            if r.norm() <= most {
                return Some(q);
            }
            if r.norm() >= last {
                return None;
            }
            last = r.norm();
            q = q + steepest(u, v, r);
        }
        None
    }

    /// The place on sheet `s` nearest `p`, by Gauss and Newton's steps from `q`, each halved until it
    /// brings it nearer; `None` where that is farther than the tolerance. A step is finite, so halving
    /// comes to one that moves no parameter, or to nothing, before it has run through a double's exponents.
    fn foot(&self, s: usize, p: Point3, mut q: Vec2) -> Result<Option<Vec2>> {
        let sh = &self.sheets[s];
        let Some((mut at, mut u, mut v)) = sh.d1(q) else {
            return Ok(None);
        };
        'steps: for _ in 0..STEPS {
            let r = p - at;
            let form = FirstForm::of(u, v);
            let full = form.raised(u.dot(r), v.dot(r)) / form.det();
            let mut step = if full.x.is_finite() && full.y.is_finite() {
                full
            } else {
                steepest(u, v, r)
            };
            while q + step != q && step != Vec2::ZERO {
                self.run.poll()?;
                if let Some(next) = sh.d1(q + step).filter(|n| n.0.dist(p) < r.norm()) {
                    q = q + step;
                    (at, u, v) = next;
                    continue 'steps;
                }
                step = step * 0.5;
            }
            break;
        }
        Ok((at.dist(p) <= tol::LINEAR).then_some(q))
    }
}

/// The step down the steepest way of a map of slopes `u` and `v` that brings its point nearest to what is
/// `r` away. No step where no way leads down, as where the point is there already: its length would be
/// nothing over nothing.
fn steepest(u: Vec3, v: Vec3, r: Vec3) -> Vec2 {
    let down = Vec2::new(u.dot(r), v.dot(r));
    let along = u * down.x + v * down.y;
    let step = down * (down.dot(down) / along.dot(along));
    if step.x.is_finite() && step.y.is_finite() {
        step
    } else {
        Vec2::ZERO
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{BSpline, Curve};
    use std::rc::Rc;

    /// An edge along `y = angle·x + bend·x²` up to `x = long`, near enough straight that its length is `x`.
    fn piece(angle: f64, bend: f64, long: f64) -> PieceGeom {
        let (a, b) = (Vec3::ZERO, Vec3::new(0.5 * long, 0.5 * angle * long, 0.0));
        let c = Vec3::new(long, angle * long + bend * long * long, 0.0);
        let curve = BSpline::new(2, vec![0.0, 0.0, 0.0, long, long, long], vec![a, b, c]);
        PieceGeom {
            curve: Some(Rc::new(Curve::BSpline(curve.unwrap()))),
            range: (0.0, long),
            v0: 0,
            v1: 1,
            tol: tol::LINEAR,
        }
    }

    /// How far the curve runs beside the `x` axis, and whether it parts from it by its bend.
    fn beside_axis(angle: f64, bend: f64, long: f64) -> (f64, bool) {
        let (axis, own) = (piece(0.0, 0.0, 1.0), piece(angle, bend, long));
        let [axis, own] = [&axis, &own].map(|piece| Way { piece, first: true });
        let along = together(own.long(), &|s| own.point(s), &axis);
        (along, bent(along, &|s| own.point(s), &axis))
    }

    #[test]
    fn curves_tangent_at_a_corner_part_where_their_bend_is_the_tolerance() {
        let (along, by_bend) = beside_axis(0.0, 0.25, 0.5);
        assert!(
            (along - (tol::LINEAR / 0.25).sqrt()).abs() <= 2.0 * FIT,
            "{along}"
        );
        assert!(by_bend);
    }

    #[test]
    fn curves_that_leave_a_corner_at_an_angle_stay() {
        // Within the tolerance of each other for a thousand times it, and a wedge all the same.
        let (along, by_bend) = beside_axis(1e-3, 0.25, 0.5);
        assert!(along > 500.0 * tol::LINEAR && !by_bend, "{along}");
    }

    #[test]
    fn there_is_no_step_from_where_no_way_leads_down() {
        let u = Vec3::new(1.0, 2.0, 0.0);
        // There already, where the slopes are parallel or none; and straight off the surface.
        assert_eq!(steepest(u, u * 0.5, Vec3::ZERO), Vec2::ZERO);
        assert_eq!(steepest(Vec3::ZERO, Vec3::ZERO, Vec3::X), Vec2::ZERO);
        assert_eq!(steepest(u, u * 0.5, Vec3::Z), Vec2::ZERO);
        // A way down so slight that its square is nothing.
        assert_eq!(steepest(Vec3::X, Vec3::Y, Vec3::X * 1e-200), Vec2::ZERO);
        assert_eq!(steepest(Vec3::X, Vec3::Y, Vec3::X), Vec2::new(1.0, 0.0));
    }

    #[test]
    fn a_short_curve_within_the_tolerance_all_its_length_is_told() {
        let long = 2e-5;
        assert_eq!(beside_axis(4e-3, 0.0, long).0, long);
    }
}
