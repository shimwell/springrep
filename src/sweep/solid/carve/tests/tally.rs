//! Carves on one thread or dealt round by hand, from the body's mesh or along a glide, and what
//! their labels add up to: what the tests and the measures read of a carve.

use super::super::{Carve, Cells, Fine, Glide, Kind, Label, Outcome, Run, SHARE, WallPoint};
use super::groups::Groups;
use crate::{
    hash::HashMap,
    math::Point3,
    sweep::{
        Motion,
        solid::trim::{Body, Shape},
    },
    threads, tol,
    topo::Brep,
};

/// What the labels of a carve's finest wall cells add up to.
#[derive(Debug, Default)]
pub(super) struct Tally {
    /// The finest wall cells there are.
    pub cells: usize,
    /// Labeled cells one run alone comes to, and cells two or more do.
    pub runs: [usize; 2],
    /// The wall cells with no wall point.
    pub near: NearWall,
    /// Those on a body face that slides within itself, and those whose slide did not settle.
    pub slides: Slides,
    /// How the labels gather into patches of one key.
    pub patches: Patches,
    /// What the labels name.
    pub named: Named,
    /// How often a label was read to make the carve.
    pub label_reads: usize,
}

/// The cells of a [`Tally`] by their slides.
#[derive(Debug, Default)]
pub(super) struct Slides {
    /// Those on a body face that slides within itself.
    pub within: usize,
    /// Those whose slide did not settle.
    pub unsettled: usize,
}

/// What the labels of a [`Tally`] name.
#[derive(Debug, Default)]
pub(super) struct Named {
    /// The body's faces and edges some label names.
    pub features: usize,
    /// The labels' different keys: kind and part.
    pub keys: usize,
}

/// The near-wall cells of a [`Tally`]: those with no wall point.
#[derive(Debug, Default)]
pub(super) struct NearWall {
    /// By why their slide stopped, the slides that settled outside the cell's ball counted by how
    /// they settled.
    pub why: [usize; 8],
    pub cells: usize,
    /// Those whose refined reach at the center lies over `r`, or under `−r`: removed, or
    /// untouched, which the walk's slack left as wall.
    pub removed: usize,
    pub untouched: usize,
}

/// The patches of a [`Tally`]: 26-neighbor cells with one key.
#[derive(Debug, Default)]
pub(super) struct Patches {
    pub count: usize,
    /// Caps, edges, faces.
    pub by_kind: [usize; 3],
    /// Those of one cell, those of fewer than ten, and the largest one's cells.
    pub singletons: usize,
    pub under10: usize,
    pub largest: usize,
    /// How many of the largest hold 90% and 99% of the labeled cells.
    pub cover90: usize,
    pub cover99: usize,
}

/// The key a wall point is grouped by: its kind and its part.
pub(super) fn key(w: &WallPoint) -> (Kind, String) {
    (w.kind, format!("{:?}", w.part))
}

impl<'a> Carve<'a> {
    /// [`Carve::new`], with the depth read from the body's mesh and faces even where a closed
    /// form exists: outside a convex body or a prism the closed form is only a bound on the
    /// distance, the mesh's is the distance itself near the faces.
    pub(super) fn meshed(body: &'a Brep, motion: &'a Motion) -> Option<Carve<'a>> {
        Self::with(body, motion, Shape::Meshed(Box::new(Body::of(body)?)), None)
    }

    /// [`Carve::meshed`], the body slid along `glide` after `motion` places it.
    pub(super) fn meshed_gliding(
        body: &'a Brep,
        motion: &'a Motion,
        glide: Glide,
    ) -> Option<Carve<'a>> {
        Self::with(
            body,
            motion,
            Shape::Meshed(Box::new(Body::of(body)?)),
            Some(glide),
        )
    }

    /// How deep the body as drawn holds `q`, a point in its own frame: no read counted.
    pub(super) fn body_depth(&self, q: Point3) -> f64 {
        self.shape.depth(q)
    }

    /// Carves the sweep down to cells no larger than `resolution`, the stated resolution: nothing
    /// smaller than it is promised to be told apart.
    pub(super) fn carve(&self, resolution: f64) -> Outcome {
        let depth = self.depth_for(resolution);
        let mut out = self.empty(depth);
        let cells = vec![([0, 0, 0], vec![self.span])];
        self.descend(cells, 0, depth + 1, depth, &mut out);
        out
    }

    /// How many runs of a finest wall cell of half diagonal `r` have a top within `r` of zero.
    pub(super) fn intervals(&self, cell: &Fine, r: f64) -> usize {
        let live = self.tops(cell, r);
        let near = |run: &&Run| live.iter().any(|x| x.run.0 == run.a && x.top.f >= -r);
        cell.runs.iter().filter(near).count()
    }

    /// Whether some run of a finest wall cell of half diagonal `r` is sliding: its top stands
    /// level over the instants `h = r/s` either side of it, those over which the center moves no
    /// more than the cell's radius through the body's frame: the depth there falls no more than
    /// `tol::LINEAR` short of the top on each side that lies in the span. About a smooth isolated
    /// top of curvature `κ` in `τ`, the depth stays within `ε` of it for a stretch `2·√(2ε/κ)`
    /// long; so the test reads `κ ≤ 2·tol::LINEAR/h²`: the contact moves along the body by the
    /// cell's own size without the wall point coming apart from it by more than the linear
    /// tolerance, which nothing at the stated resolution can tell from a body sliding along itself.
    pub(super) fn sliding(&self, cell: &Fine, r: f64) -> bool {
        let (c, s) = (cell.center, self.speed(cell.center));
        let h = if s > 0.0 { r / s } else { f64::INFINITY };
        self.tops(cell, r).iter().any(|x| {
            if x.top.f < -r {
                return false;
            }
            let mut sides = 0;
            for t in [x.top.t - h, x.top.t + h] {
                let t = t.clamp(self.span.0, self.span.1);
                if t == x.top.t {
                    continue;
                }
                sides += 1;
                if x.top.f - self.read(c, t, Some(3.0 * r)) > tol::LINEAR {
                    return false;
                }
            }
            sides > 0
        })
    }

    /// Labels each finest wall cell of `out`, and adds them up.
    pub(super) fn tally(&self, out: &Outcome) -> (Tally, Vec<Label>) {
        let before = self.reads();
        let labels: Vec<Label> = out.fine.iter().map(|f| self.label(f, out.radius)).collect();
        let reads = self.reads() - before;
        (self.tally_of(out, &labels, reads), labels)
    }

    /// What `labels`, those of `out`'s finest wall cells in order, add up to; `label_reads` the
    /// reads labeling them took.
    pub(super) fn tally_of(&self, out: &Outcome, labels: &[Label], label_reads: usize) -> Tally {
        let mut t = Tally {
            cells: out.fine.len(),
            label_reads,
            ..Tally::default()
        };
        let mut ids: HashMap<String, usize> = HashMap::default();
        let mut parts: HashMap<String, ()> = HashMap::default();
        let mut at: HashMap<[i64; 3], usize> = HashMap::default();
        // Of each cell, its key's number.
        let mut of = vec![None; labels.len()];
        for (i, l) in labels.iter().enumerate() {
            let f = &out.fine[i];
            let sliding = self.sliding(f, self.cell(f.level, f.ijk).1);
            let intervals = self.intervals(f, out.radius);
            if intervals >= 2 {
                t.runs[1] += 1;
            }
            if sliding {
                t.slides.within += 1;
            }
            if !l.settled {
                t.slides.unsettled += 1;
            }
            match &l.wall {
                None => {
                    t.near.cells += 1;
                    t.near.why[l.why as usize] += 1;
                    if l.top > out.radius {
                        t.near.removed += 1;
                    } else if l.top < -out.radius {
                        t.near.untouched += 1;
                    }
                }
                Some(w) => {
                    if intervals == 1 && !sliding {
                        t.runs[0] += 1;
                    }
                    let n = ids.len();
                    let id = *ids.entry(format!("{:?}", key(w))).or_insert(n);
                    parts.insert(format!("{:?}", w.part), ());
                    at.insert(f.ijk, i);
                    of[i] = Some(id);
                }
            }
        }
        t.named = Named {
            features: parts.len(),
            keys: ids.len(),
        };
        // The 26-neighbors with one key together.
        let mut patches = Groups::apart(labels.len());
        for (i, f) in out.fine.iter().enumerate() {
            let Some(id) = of[i] else { continue };
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        let n = [f.ijk[0] + dx, f.ijk[1] + dy, f.ijk[2] + dz];
                        if let Some(&j) = at.get(&n)
                            && of[j] == Some(id)
                        {
                            patches.join(i, j);
                        }
                    }
                }
            }
        }
        let groups = patches.members((0..of.len()).filter(|&i| of[i].is_some()));
        let mut sizes: Vec<usize> = groups.values().map(Vec::len).collect();
        sizes.sort_unstable_by(|a, b| b.cmp(a));
        let labeled: usize = sizes.iter().sum();
        t.patches.singletons = sizes.iter().filter(|&&n| n == 1).count();
        t.patches.under10 = sizes.iter().filter(|&&n| n < 10).count();
        t.patches.largest = sizes.first().copied().unwrap_or(0);
        let cover = |share: f64| {
            let mut sum = 0;
            sizes
                .iter()
                .take_while(|&&n| {
                    let short = (sum as f64) < share * labeled as f64;
                    sum += n;
                    short
                })
                .count()
        };
        t.patches.cover90 = cover(0.9);
        t.patches.cover99 = cover(0.99);
        // A patch's cells are all of one kind.
        for (i, l) in labels.iter().enumerate() {
            if let Some(w) = &l.wall
                && patches.of(i) == i
            {
                t.patches.count += 1;
                t.patches.by_kind[match w.kind {
                    Kind::Cap(_) => 0,
                    Kind::Edge => 1,
                    Kind::Face => 2,
                }] += 1;
            }
        }
        t
    }
}

/// [`Carve::carve`] on up to `threads` threads, each share of the cells with a carve of
/// its own from `make`, so that no state is shared between them: the cells are walked on one
/// thread down to the first level with at least [`SHARE`] cells a thread, and each thread then
/// carves every `threads`th of them, its subtrees, to the finest level. The classes and counts
/// are those of [`Carve::carve`]; only the order of the finest wall cells differs. Also labels
/// the finest wall cells the same way, and gives the reads taken in all.
pub(super) fn carve_parallel<'b>(
    make: &(dyn Fn() -> Carve<'b> + Sync),
    resolution: f64,
    threads: usize,
) -> (Outcome, Vec<Label>, usize, usize) {
    let threads = threads.max(1);
    let first = make();
    let depth = first.depth_for(resolution);
    let mut out = first.empty(depth);
    let mut cells: Cells = vec![([0, 0, 0], vec![first.span])];
    let mut level = 0;
    while level <= depth && cells.len() < SHARE * threads {
        cells = first.descend(cells, level, level + 1, depth, &mut out);
        level += 1;
    }
    let mut shares: Vec<Cells> = vec![Vec::new(); threads];
    for (k, cell) in cells.into_iter().enumerate() {
        shares[k % threads].push(cell);
    }
    let parts = threads::map(threads, threads, |k| {
        let carve = make();
        let mut part = carve.empty(depth);
        carve.descend(shares[k].clone(), level, depth + 1, depth, &mut part);
        (part, carve.reads())
    });
    let mut carve_reads = first.reads();
    for (part, reads) in parts {
        carve_reads += reads;
        for (l, p) in out.levels.iter_mut().zip(&part.levels) {
            l.join(p);
        }
        out.removed_volume += part.removed_volume;
        out.wall_volume += part.wall_volume;
        out.fine.extend(part.fine);
        out.settled.extend(part.settled);
    }
    // The labels, each thread taking every `threads`th cell.
    let radius = out.radius;
    let fine = &out.fine;
    let labeled = threads::map(threads, threads, |k| {
        let carve = make();
        let own = (k..fine.len()).step_by(threads);
        let got: Vec<(usize, Label)> = own.map(|i| (i, carve.label(&fine[i], radius))).collect();
        (got, carve.reads())
    });
    let mut labels: Vec<Option<Label>> = vec![None; out.fine.len()];
    let mut label_reads = 0;
    for (got, reads) in labeled {
        label_reads += reads;
        for (i, l) in got {
            labels[i] = Some(l);
        }
    }
    let labels = labels
        .into_iter()
        .map(|l| l.expect("every cell labeled"))
        .collect();
    (out, labels, carve_reads, label_reads)
}
