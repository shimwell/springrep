//! A sweep's faces trimmed to the swept solid (doc/design.md, "Sweeps of solids", "Folds"): where
//! the envelope folds, or the sweep runs into itself, parts of the faces built from the body's
//! curves lie inside the solid. Each face keeps what the moving body never reaches into, found in
//! the face's own parameter plane (Peternell, Pottmann, Steiner and Zhao 2005; Seong, Elber and Kim
//! 2006): the curves where that begins are found on a grid as a contour, each one where two faces
//! cross, shared by the two, and the faces are sewn once along them.

mod body;
pub(super) mod brent;
mod contour;
mod crossed;
mod pinch;
pub(super) use pinch::solve as rank_drop;
mod reach;
mod restrict;
mod section;
pub(super) mod sheets;
mod still;
#[cfg(test)]
pub(super) mod tests;

use crate::hash::HashMap;
use std::collections::BTreeSet;
use std::rc::Rc;

pub(super) use crossed::{ImageCurve, Images, crossed};
pub(crate) use reach::Reach;
pub(super) use section::prism;
pub(super) use {
    body::{Body, Foot, Meshed, Part},
    section::Shape,
};

/// Why a sweep's faces are trimmed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Trimming {
    /// A swept face folds, and its sheet past the fold lies inside the solid.
    Folds,
    /// Nothing folds, but swept faces cross each other or an end of the sweep.
    Crossings,
}

#[cfg(test)]
thread_local! {
    /// Set by a test to search as the plain methods do: every sample of a path's depth, a peak
    /// by golden section, a sign change by regula falsi.
    static PLAIN_SEARCH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

fn plain_search() -> bool {
    #[cfg(test)]
    return PLAIN_SEARCH.get();
    #[cfg(not(test))]
    false
}

use super::grazing::{fit_exact, fit_exact_within};
use super::moving::graph::{self, Link};
use super::sheet::Steady;
use crate::{
    Error, Result,
    boolean::{
        csi,
        domain::{Domain, Trim, UvMap},
        sew::{self, OutFace, PieceGeom},
    },
    geom::{Curve, Surface},
    math::{Point3, Vec2, Vec3},
    tol,
    topo::{Brep, pcurve::fit_spline},
};
use contour::{Chain, Grid};

/// A stretch of an input piece after it is cut where the body begins to reach into it.
#[derive(Clone, Debug)]
struct Sub {
    range: (f64, f64),
    piece: usize,
    v0: usize,
    v1: usize,
    held: bool,
}

/// A curve across a face where the reached part of it begins: its points in the face's plane,
/// and the vertices it runs between.
#[derive(Clone, Debug)]
struct Run {
    uvs: Vec<Vec2>,
    ends: (usize, usize),
}

/// A face being trimmed.
struct Work {
    face: OutFace,
    dom: Domain,
    /// The face's loops, each trim cut where its piece was: the trim and whether it is reached.
    bounds: Vec<Vec<(Trim, bool)>>,
    /// The vertices on its boundary where the reached part begins, and their parameters.
    marks: Vec<(usize, Vec2)>,
    runs: Vec<Run>,
    /// A cell of the grid the face was searched on.
    cell: Vec2,
    /// Whether the body reaches all of it, none of it, or some.
    state: State,
}

/// For each run, by face and run, the piece it is, whether it runs along the piece, and the map of
/// its trim on its face.
type Made = HashMap<(usize, usize), (usize, bool, UvMap)>;

#[derive(Clone, Copy, Debug, PartialEq)]
enum State {
    None,
    All,
    Some,
}

/// The solid the faces bound once each is trimmed to what `reach` does not reach into: `faces`
/// on `pieces` between the vertices of `pool`, which bound the whole swept solid where nothing
/// folds or overlaps.
pub(super) fn assemble(
    faces: Vec<OutFace>,
    mut pool: Vec<Point3>,
    mut pieces: Vec<PieceGeom>,
    reach: &Reach,
    motion: Option<&Steady>,
    why: Trimming,
    folds: &HashMap<usize, Vec<f64>>,
) -> Result<Brep> {
    let size = reach.size;
    let used: BTreeSet<usize> = faces
        .iter()
        .flat_map(|f| f.loops.iter().flatten().map(|t| t.piece))
        .collect();
    let others: Vec<Other> = faces.iter().map(Other::of).collect();
    let mut subs: HashMap<usize, Vec<Sub>> = HashMap::default();
    for &k in &used {
        let at = folds.get(&k).map_or(&[][..], |v| &v[..]);
        subs.insert(k, split(&mut pool, &mut pieces, k, reach, why, at, &others));
    }
    let mut works: Vec<Work> = Vec::with_capacity(faces.len());
    for face in faces {
        works.push(search(face, &subs, &mut pool, reach)?);
    }
    // Every vertex where a run may end, cut into each run it lies on.
    let marks: Vec<usize> = {
        let mut m: BTreeSet<usize> = BTreeSet::new();
        for w in &works {
            for r in &w.runs {
                m.insert(r.ends.0);
                m.insert(r.ends.1);
            }
            for (v, _) in &w.marks {
                m.insert(*v);
            }
        }
        m.into_iter().collect()
    };
    for w in &mut works {
        for k in 0..w.runs.len() {
            let uvs = densify(w, &w.runs[k], reach);
            w.runs[k].uvs = uvs;
        }
        cut_runs(w, &marks, &pool, reach, why, size);
    }
    let partner = partners(&works)?;
    let made = shared(
        &works,
        &partner,
        &pool,
        &mut pieces,
        reach,
        motion,
        why,
        folds,
    )?;
    let mut out: Vec<OutFace> = Vec::new();
    for (w, work) in works.iter().enumerate() {
        match work.state {
            State::All => continue,
            State::None => {
                let mut face = work.face.clone();
                face.loops = work
                    .bounds
                    .iter()
                    .map(|l| l.iter().map(|(t, _)| t.clone()).collect())
                    .collect();
                out.push(face);
            }
            State::Some => out.extend(rebuild(work, w, &made, &pieces, &pool, reach)?),
        }
    }
    let vtol = vec![tol::LINEAR; pool.len()];
    sew::assemble(out, &pool, &vtol, &pieces)
}

/// Each run (face, run) and the run it is one curve with: of another face, or of the same face
/// elsewhere, between the same two vertices and nearest it there.
fn partners(works: &[Work]) -> Result<HashMap<(usize, usize), (usize, usize)>> {
    let found: Vec<(usize, usize)> = works
        .iter()
        .enumerate()
        .flat_map(|(w, work)| (0..work.runs.len()).map(move |r| (w, r)))
        .collect();
    let mut partner: HashMap<(usize, usize), (usize, usize)> = HashMap::default();
    for i in 0..found.len() {
        if partner.contains_key(&found[i]) {
            continue;
        }
        let (wa, ra) = found[i];
        let a = &works[wa].runs[ra];
        let mid = middle(&works[wa], a);
        let mut best: Option<((usize, usize), f64)> = None;
        for &(wb, rb) in &found[i + 1..] {
            if partner.contains_key(&(wb, rb)) {
                continue;
            }
            let b = &works[wb].runs[rb];
            if a.ends != b.ends && a.ends != (b.ends.1, b.ends.0) {
                continue;
            }
            let d = near(&works[wb], b, mid);
            if best.is_none_or(|x| d < x.1) {
                best = Some(((wb, rb), d));
            }
        }
        match best {
            Some((other, d)) if d <= 0.25 => {
                partner.insert((wa, ra), other);
                partner.insert(other, (wa, ra));
            }
            _ => {
                return Err(Error::Numerical(
                    "a curve where a swept face meets the swept solid's inside has no face \
                     across it"
                        .into(),
                ));
            }
        }
    }
    Ok(partner)
}

/// The piece of the result each pair of partner runs is, fitted once through the exact points of
/// one of them, and the map of each run's trim on its face: the spline through the run's points.
#[allow(clippy::too_many_arguments)]
fn shared(
    works: &[Work],
    partner: &HashMap<(usize, usize), (usize, usize)>,
    pool: &[Point3],
    pieces: &mut Vec<PieceGeom>,
    reach: &Reach,
    motion: Option<&Steady>,
    why: Trimming,
    folds: &HashMap<usize, Vec<f64>>,
) -> Result<Made> {
    let mut keys: Vec<&(usize, usize)> = partner.keys().collect();
    keys.sort_unstable();
    let mut made: Made = HashMap::default();
    for &(wa, ra) in keys {
        if made.contains_key(&(wa, ra)) {
            continue;
        }
        let (wb, rb) = partner[&(wa, ra)];
        // The curve is found on the run whose face crosses the body where the motion starts or
        // stops, if either does: there it is where the body's own depth changes sign, a smooth
        // function, and the reach, whose depth rises only with the square of the distance where
        // the two faces nearly touch, is not needed.
        let (span0, span1) = reach.span();
        let near_end = |w: usize, r: usize| -> Option<bool> {
            let t = partner_place(&works[w], &works[w].runs[r], reach)?;
            let eps = 1e-9 * (span1 - span0);
            if t <= span0 + eps {
                Some(false)
            } else if t >= span1 - eps {
                Some(true)
            } else {
                None
            }
        };
        let exact = !folds.is_empty();
        let near_end = |w: usize, r: usize| near_end(w, r).filter(|_| exact);
        // Where nothing folds and the sweep only runs into itself, a curve where a swept sheet
        // crosses a face the sweep starts or ends on is where the sheet passes into the body
        // there: found on the sheet as the sign change of the body's own depth at that end, as
        // at a fold's cap, not by the reach over the whole motion. (Past a fold the sheet can
        // meet a cap along its own edge, where that depth does not change sign.)
        let cap = |w: usize| match works[w].face.side {
            Some(s) if why == Trimming::Crossings => Some(Some(s == 1)),
            Some(_) => Some(None),
            None => None,
        };
        let (fw, fr, end) = match (near_end(wa, ra), near_end(wb, rb), cap(wa), cap(wb)) {
            (Some(e), ..) => (wa, ra, Some(e)),
            (None, Some(e), ..) => (wb, rb, Some(e)),
            (.., Some(Some(e)), None) => (wb, rb, Some(e)),
            (.., None, Some(Some(e))) => (wa, ra, Some(e)),
            _ => (wa, ra, None),
        };
        let g = move |p: Point3| match end {
            Some(e) => reach.depth_at_end(p, e),
            None => reach.deepest(p) - reach.hair,
        };
        let a = &works[fw].runs[fr];
        let ends = (pool[a.ends.0], pool[a.ends.1]);
        // The run's ends on the face lie on the fitted curves of the boundary, which may stray from
        // the exact ones by their fit: the difference is spread along the run.
        // Each end's point found on the curve, unless it strays from the vertex further than the
        // vertex may lie from it: at an end on a fold the function the curve is found by vanishes
        // to second order, and the point found right at the end is the hair's, not the curve's.
        let end_gap = |f: f64, v: Point3| {
            let p = along(&works[fw], a, f, &g);
            if p.dist(v) <= 1e-6 * reach.size.max(1.0) {
                v - p
            } else {
                v - along(&works[fw], a, f, &|_| 0.0)
            }
        };
        let gaps = (end_gap(0.0, ends.0), end_gap(1.0, ends.1));
        let at = |s: f64| along(&works[fw], a, s, &g) + gaps.0 * (1.0 - s) + gaps.1 * s;
        // Two sheets of one steady sweep each lie along the motion's orbits, so where they cross
        // their curve is an arc of one orbit: the path of the end the motion reaches first, to
        // the other. The other end, found where the reach begins along an edge, lies a little
        // off it where the sheets cross at a shallow angle, and that gap is spread along the
        // path, as a fitted run's are.
        let sheets = works[wa].face.side.is_none() && works[wb].face.side.is_none();
        let arc = if sheets {
            motion.and_then(|m| orbit_arc(m, a.ends, pool, &at, reach.size))
        } else {
            None
        };
        let on_orbit = arc.is_some();
        let ((curve, range), order) = match arc {
            Some((path, t, (u, v))) => {
                let gap = pool[v] - path.eval(t);
                let on = |s: f64| path.eval(s * t) + gap * s;
                let ends = (pool[u], pool[v]);
                (fit_exact(&on, (0.0, 1.0), ends, reach.size)?, (u, v))
            }
            None if motion.is_none() => {
                // Read exactly where the two faces cross: the reach finds which side of the curve
                // a point is on, but its level lies a hair inside the solid, off the curve by the
                // hair over the angle the faces cross at. Each face's own points of the run are
                // the hints its surface is read from, so two faces on one surface, which cross
                // where it crosses itself, are read on their own sides of it.
                let (ow, or) = if fw == wa { (wb, rb) } else { (wa, ra) };
                let (other, b) = (&works[ow], &works[ow].runs[or]);
                let mine = &works[fw];
                let off = 10.0 * at_vertex(reach);
                let exact = |s: f64| {
                    let p = at(s);
                    if s <= 0.0 || s >= 1.0 {
                        return p;
                    }
                    let h = 1e-3;
                    let dir = (at((s + h).min(1.0)) - at((s - h).max(0.0))).unit_or_zero();
                    let ua = nearest_uv(mine, a, p);
                    let ub = nearest_uv(other, b, p);
                    match double_root(&mine.face.surface, ua, &other.face.surface, ub, p, dir, off)
                    {
                        Some(q) => q,
                        None => p,
                    }
                };
                // The farther of the two faces from a point, each read on its own side.
                let on_both = |c: Point3| {
                    let on = |w: &Work, r: &Run| {
                        let uv = nearest_uv(w, r, c);
                        w.face.surface.eval(uv.x, uv.y).dist(c)
                    };
                    on(mine, a).max(on(other, b))
                };
                // Where the faces cross at so small an angle that the crossing's place across
                // the curve is settled only to the gap's error over that angle, its points, each
                // on both faces, lie scattered across that band, and no spline through them settles
                // to a tenth of the tolerance: the curve is then one through fewer of them. Either
                // is kept only where it lies within half the tolerance of both faces all along.
                let fitted = fit_exact_within(&exact, (0.0, 1.0), ends, reach.size, 1024)
                    .ok()
                    .filter(|f| on_both_along(f, &on_both))
                    .or_else(|| banded(&exact, ends, &on_both))
                    .ok_or_else(|| {
                        Error::Numerical(
                            "a curve where two swept faces cross was not fitted within the \
                             tolerance of both"
                                .into(),
                        )
                    })?;
                (fitted, a.ends)
            }
            None => (fit_exact(&at, (0.0, 1.0), ends, reach.size)?, a.ends),
        };
        let curve = Rc::new(curve);
        pieces.push(PieceGeom {
            curve: Some(curve.clone()),
            range,
            v0: order.0,
            v1: order.1,
            tol: tol::LINEAR,
        });
        let id = pieces.len() - 1;
        for (w, r) in [(wa, ra), (wb, rb)] {
            let run = &works[w].runs[r];
            let forward = run.ends == order;
            let face = &works[w].face.surface;
            let own = (w, r) == (fw, fr) && !on_orbit;
            let mut pts = if own {
                // The fitted run's own exact points, moved onto the curve as it was found.
                let n = (2 * run.uvs.len()).max(64);
                let mut pts: Vec<Vec2> = (0..=n)
                    .map(|k| along_uv(&works[w], run, k as f64 / n as f64, &g))
                    .collect();
                pts[0] = run.uvs[0];
                pts[n] = run.uvs[run.uvs.len() - 1];
                pts
            } else {
                run.uvs.clone()
            };
            if !forward {
                pts.reverse();
            }
            let fitted = if own {
                fit_spline(face, &curve, range, &pts)
            } else {
                projected(face, &curve, range, &pts)
                    .or_else(|| fit_spline(face, &curve, range, &pts))
            };
            let map = match fitted {
                Some(s) => UvMap::Spline(Rc::new(s)),
                None => {
                    let (sp, off) = own_pcurve(&works[w].face.surface, &pts, &curve, range)?;
                    let pg = &mut pieces[id];
                    pg.tol = pg.tol.max(2.0 * off);
                    UvMap::Spline(Rc::new(sp))
                }
            };
            made.insert((w, r), (id, forward, map));
        }
    }
    Ok(made)
}

/// The orbit of `motion` from one of `ends` to the other, where the run between them, whose
/// points are `at(s)` for `s` from 0 to 1, lies along it: the path of the end the motion reaches
/// first, how far along it the other end lies, and the ends in that order. Each end and the run's
/// points lie within a millionth of the body's size of the path, as near as the reach finds them
/// where two sheets cross at a shallow angle.
fn orbit_arc(
    motion: &Steady,
    ends: (usize, usize),
    pool: &[Point3],
    at: &dyn Fn(f64) -> Point3,
    size: f64,
) -> Option<(Curve, f64, (usize, usize))> {
    let span = motion.span();
    let near = 1e-6 * size.max(1.0);
    for (u, v) in [ends, (ends.1, ends.0)] {
        let path = motion.path(pool[u]).ok()?;
        let (d, t) = csi::curve_distance(&path, (0.0, span), pool[v]);
        if d > near || t <= 0.0 {
            continue;
        }
        if (1..8).all(|k| csi::curve_distance(&path, (0.0, t), at(f64::from(k) / 8.0)).0 <= near) {
            return Some((path, t, (u, v)));
        }
    }
    None
}

/// Cuts piece `k` where the body begins to reach into it, adding the vertices there to `pool`
/// and the stretches between to `pieces`: its stretches in order, each reached or not.
fn split(
    pool: &mut Vec<Point3>,
    pieces: &mut Vec<PieceGeom>,
    k: usize,
    reach: &Reach,
    why: Trimming,
    folds: &[f64],
    others: &[Other],
) -> Vec<Sub> {
    let pg = pieces[k].clone();
    let whole = |held| {
        vec![Sub {
            range: pg.range,
            piece: k,
            v0: pg.v0,
            v1: pg.v1,
            held,
        }]
    };
    let Some(curve) = pg.curve.clone() else {
        return whole(reach.holds(pool[pg.v0]));
    };
    let n = 64;
    let (a, b) = pg.range;
    let ts: Vec<f64> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect();
    let hs: Vec<bool> = ts.iter().map(|&t| reach.holds(curve.eval(t))).collect();
    let mut cuts: Vec<f64> = Vec::new();
    // Whether each cut is where the piece crosses another face, solved exactly.
    let mut solved: Vec<bool> = Vec::new();
    for i in 0..n {
        if hs[i] != hs[i + 1] {
            let (mut lo, mut hi) = (ts[i], ts[i + 1]);
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if reach.holds(curve.eval(m)) == hs[i] {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            // Where the piece's swept face folds, the reached part begins exactly at the fold, and
            // the reach, whose depth rises only with a power of the distance there, finds it a
            // little off.
            let t = 0.5 * (lo + hi);
            let exact = match why {
                Trimming::Crossings => exact_cut(&curve, (a, b), t, k, others, reach),
                Trimming::Folds => None,
            };
            solved.push(exact.is_some());
            let t = exact.unwrap_or(t);
            let near = folds
                .iter()
                .copied()
                .filter(|&f| (f - t).abs() <= 1e-3 * (b - a))
                .min_by(|x, y| (x - t).abs().total_cmp(&(y - t).abs()));
            cuts.push(near.unwrap_or(t));
        }
    }
    // Where two sheets of a sweep that runs into itself cross, and the reach begins at an end of
    // the piece, at a vertex where the sheets part, its depth may rise only with the square of the
    // distance from the vertex, and the hair's level is found a little along the piece: the cut
    // is the vertex, and the stretch between them, which the body reaches into by less than the
    // hair, is the rest's.
    // A cut solved exactly is the vertex only where it lies on it.
    let crossings = why == Trimming::Crossings;
    let at_end = |t: f64, end: f64, exact: bool| {
        if exact {
            curve.eval(t).dist(curve.eval(end)) <= tol::LINEAR
        } else {
            begins_at(reach, &|f| curve.eval(end + (t - end) * f))
        }
    };
    let mut held = hs[0];
    if let Some(&t) = cuts.first()
        && crossings
        && at_end(t, a, solved[0])
    {
        cuts.remove(0);
        solved.remove(0);
        held = !held;
    }
    if let Some(&t) = cuts.last()
        && crossings
        && at_end(t, b, solved[solved.len() - 1])
    {
        cuts.pop();
    }
    if cuts.is_empty() {
        return whole(held);
    }
    let mut out = Vec::with_capacity(cuts.len() + 1);
    let mut from = (a, pg.v0);
    for (i, &t) in cuts.iter().chain(std::iter::once(&b)).enumerate() {
        let to = if i == cuts.len() {
            pg.v1
        } else {
            pool.push(curve.eval(t));
            pool.len() - 1
        };
        pieces.push(PieceGeom {
            curve: Some(curve.clone()),
            range: (from.0, t),
            v0: from.1,
            v1: to,
            tol: pg.tol,
        });
        out.push(Sub {
            range: (from.0, t),
            piece: pieces.len() - 1,
            v0: from.1,
            v1: to,
            held,
        });
        from = (t, to);
        held = !held;
    }
    out
}

/// A face's surface, the pieces its boundary runs along, and places on it, each with its point:
/// the hints its surface is read from near a point, so that where two faces lie on one surface
/// that crosses itself, each is read on its own side.
struct Other {
    surface: Surface,
    dom: Domain,
    pieces: BTreeSet<usize>,
    places: Vec<(Vec2, Point3)>,
}

impl Other {
    fn of(face: &OutFace) -> Other {
        let dom = Domain::new(face.surface.clone(), face.reversed, face.loops.clone());
        // Places a grid's cell apart over the face, so the one nearest a point of the face lies
        // within a cell of it in the parameters, on the face's own side of any fold.
        let mut uvs = dom.interior_points();
        uvs.extend(dom.samples().iter().flatten().flatten().copied());
        let n = 48;
        for i in 0..=n {
            for j in 0..=n {
                let uv = Vec2::new(
                    dom.lo.x + (dom.hi.x - dom.lo.x) * i as f64 / n as f64,
                    dom.lo.y + (dom.hi.y - dom.lo.y) * j as f64 / n as f64,
                );
                if dom.winding(uv) != 0 {
                    uvs.push(uv);
                }
            }
        }
        Other {
            surface: face.surface.clone(),
            dom,
            pieces: face.loops.iter().flatten().map(|t| t.piece).collect(),
            places: uvs
                .into_iter()
                .map(|uv| (uv, face.surface.eval(uv.x, uv.y)))
                .collect(),
        }
    }

    /// The parameters of the face's point nearest `p`, read from its nearest place.
    fn near(&self, p: Point3) -> Vec2 {
        let hint = self
            .places
            .iter()
            .min_by(|x, y| x.1.dist(p).total_cmp(&y.1.dist(p)))
            .map_or(Vec2::ZERO, |x| x.0);
        self.surface.project_near(p, hint)
    }
}

/// The place along piece `k` nearest `t` where it crosses the surface of a face it does not bound,
/// near where the reach was found to begin along it at `t`: there the piece passes into the swept
/// solid's inside, through that face. The reach tells which side of the face a point is on, but
/// its level lies off the face by the hair over the angle the piece crosses at, and where the
/// faces part at a vertex by the square root of the hair (see [`at_vertex`]).
fn exact_cut(
    curve: &Curve,
    range: (f64, f64),
    t: f64,
    k: usize,
    others: &[Other],
    reach: &Reach,
) -> Option<f64> {
    let p = curve.eval(t);
    let off = at_vertex(reach);
    let w = 4.0 * off / curve.d1(t).1.norm().max(1e-300);
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let mut best: Option<f64> = None;
    for o in others {
        if o.pieces.contains(&k) {
            continue;
        }
        let hint = o.near(p);
        if o.surface.eval(hint.x, hint.y).dist(p) > 4.0 * off {
            continue;
        }
        // The gap from the face to the piece, read along the face's normal from its own side:
        // none where the nearest point slides off the face, as onto the other side of a fold of
        // its surface, which lies beside it in the parameters.
        let gap = |x: f64| {
            let q = curve.eval(x);
            let uv = o.surface.project_near(q, hint);
            (o.dom.winding(uv) != 0)
                .then(|| (q - o.surface.eval(uv.x, uv.y)).dot(o.surface.normal(uv.x, uv.y)))
        };
        // Out from `t` either way, the step doubling, to the first change of sign.
        let Some(g0) = gap(t) else {
            continue;
        };
        let mut step = w * 2f64.powi(-24);
        let mut bracket = None;
        while step <= w && bracket.is_none() {
            for x in [t + step, t - step] {
                if (lo..=hi).contains(&x) && gap(x).is_some_and(|g| g.signum() != g0.signum()) {
                    bracket = Some((t, x));
                    break;
                }
            }
            step *= 2.0;
        }
        let Some((mut x0, mut x1)) = bracket else {
            continue;
        };
        let mut lost = false;
        for _ in 0..60 {
            let m = 0.5 * (x0 + x1);
            match gap(m) {
                Some(g) if g.signum() == g0.signum() => x0 = m,
                Some(_) => x1 = m,
                None => {
                    lost = true;
                    break;
                }
            }
        }
        if lost {
            continue;
        }
        let th = 0.5 * (x0 + x1);
        if best.is_none_or(|b| (th - t).abs() < (b - t).abs()) {
            best = Some(th);
        }
    }
    best
}

/// The trim `tr` of `s` cut where its piece was: each stretch and whether it is reached.
fn cut_trim(s: &Surface, tr: &Trim, subs: &[Sub]) -> Vec<(Trim, bool)> {
    if subs.len() == 1 {
        return vec![(
            Trim {
                piece: subs[0].piece,
                ..tr.clone()
            },
            subs[0].held,
        )];
    }
    let n = 64;
    let poly = tr.polyline(s, n);
    let uv_at = |t: f64| {
        // The polyline's point nearest in parameter is the hint a periodic parameter continues
        // from.
        let f = ((t - tr.t0) / (tr.t1 - tr.t0)).clamp(0.0, 1.0);
        let j = (f * n as f64).round() as usize;
        tr.uv(s, t, poly[j.min(n)])
    };
    let forward = tr.t1 >= tr.t0;
    let mut out: Vec<(Trim, bool)> = subs
        .iter()
        .map(|sub| {
            let (t0, t1, v0, v1) = if forward {
                (sub.range.0, sub.range.1, sub.v0, sub.v1)
            } else {
                (sub.range.1, sub.range.0, sub.v1, sub.v0)
            };
            let uv0 = if t0 == tr.t0 { tr.uv0 } else { uv_at(t0) };
            let uv1 = if t1 == tr.t1 { tr.uv1 } else { uv_at(t1) };
            (
                Trim {
                    piece: sub.piece,
                    t0,
                    t1,
                    uv0,
                    uv1,
                    v0,
                    v1,
                    ..tr.clone()
                },
                sub.held,
            )
        })
        .collect();
    if !forward {
        out.reverse();
    }
    out
}

/// Cells of a face's grid along its longer side.
const CELLS: f64 = 96.0;

/// Face `face` cut where its pieces were, and the runs across it where the reached part begins.
fn search(
    face: OutFace,
    subs: &HashMap<usize, Vec<Sub>>,
    pool: &mut Vec<Point3>,
    reach: &Reach,
) -> Result<Work> {
    let s = face.surface.clone();
    let bounds: Vec<Vec<(Trim, bool)>> = face
        .loops
        .iter()
        .map(|l| {
            l.iter()
                .flat_map(|tr| cut_trim(&s, tr, &subs[&tr.piece]))
                .collect()
        })
        .collect();
    let dom = Domain::new(s.clone(), face.reversed, face.loops.clone());
    let mut marks: Vec<(usize, Vec2)> = Vec::new();
    for l in &bounds {
        for (k, (_, held)) in l.iter().enumerate() {
            let (next, nh) = &l[(k + 1) % l.len()];
            if held != nh {
                marks.push((next.v0, next.uv0));
            }
        }
    }
    // The grid: a cell beyond the face's box each way, so every curve that crosses the face
    // leaves the grid outside it.
    let (lo, hi) = (dom.lo, dom.hi);
    let mid = (lo + hi) * 0.5;
    let length = |a: Vec2, b: Vec2| {
        (0..16)
            .map(|k| {
                let (p, q) = (a.lerp(b, k as f64 / 16.0), a.lerp(b, (k + 1) as f64 / 16.0));
                s.eval(p.x, p.y).dist(s.eval(q.x, q.y))
            })
            .sum::<f64>()
    };
    let lu = length(Vec2::new(lo.x, mid.y), Vec2::new(hi.x, mid.y)).max(1e-300);
    let lv = length(Vec2::new(mid.x, lo.y), Vec2::new(mid.x, hi.y)).max(1e-300);
    let longest = lu.max(lv);
    let nu = ((CELLS * lu / longest).ceil() as usize).max(8);
    let nv = ((CELLS * lv / longest).ceil() as usize).max(8);
    let cell = Vec2::new((hi.x - lo.x) / nu as f64, (hi.y - lo.y) / nv as f64);
    let grid = Grid {
        lo: lo - cell,
        hi: hi + cell,
        n: (nu + 2, nv + 2),
    };
    let (chains, vals) = contour::chains(&s, reach, grid);
    let boundary_held = bounds.iter().flatten().map(|(_, h)| *h);
    let all_bound = boundary_held.clone().all(|h| h);
    let none_bound = !bounds.iter().flatten().any(|(_, h)| *h);
    let inside_nodes: Vec<bool> = {
        let (nx, ny) = grid.n;
        (0..=nx)
            .flat_map(|i| (0..=ny).map(move |j| (i, j)))
            .map(|(i, j)| {
                let uv = Vec2::new(
                    grid.lo.x + (grid.hi.x - grid.lo.x) * i as f64 / nx as f64,
                    grid.lo.y + (grid.hi.y - grid.lo.y) * j as f64 / ny as f64,
                );
                dom.winding(uv) != 0
            })
            .collect()
    };
    let held_inside = vals.iter().zip(&inside_nodes).any(|(&v, &i)| v && i);
    let free_inside = vals.iter().zip(&inside_nodes).any(|(&v, &i)| !v && i);
    let mut work = Work {
        face,
        dom,
        bounds,
        marks,
        runs: Vec::new(),
        cell,
        state: State::Some,
    };
    if work.marks.is_empty() && none_bound && !held_inside {
        work.state = State::None;
        return Ok(work);
    }
    if work.marks.is_empty() && all_bound && !free_inside {
        work.state = State::All;
        return Ok(work);
    }
    for c in chains {
        clip(&mut work, c, pool)?;
    }
    Ok(work)
}

/// The parts of `chain` inside the face, each between the vertices where it crosses the face's
/// boundary; a part that closes inside it gets two vertices of its own.
fn clip(work: &mut Work, mut chain: Chain, pool: &mut Vec<Point3>) -> Result<()> {
    // Two cuts a sliver of a cell apart, either side of a grid node, make a chord too short to
    // say which way the curve runs: the second is left out.
    let unit = |q: Vec2| Vec2::new(q.x / work.cell.x, q.y / work.cell.y);
    let last = chain.uvs[chain.uvs.len() - 1];
    let mut thin: Vec<Vec2> = Vec::with_capacity(chain.uvs.len());
    for &q in &chain.uvs[..chain.uvs.len() - 1] {
        if thin.last().is_none_or(|&p| unit(q - p).norm() >= 0.25) {
            thin.push(q);
        }
    }
    if thin.len() > 1 && unit(last - thin[thin.len() - 1]).norm() < 0.25 {
        thin.pop();
    }
    thin.push(last);
    chain.uvs = thin;
    // A point on the face's boundary is outside: the reached part of the surface beyond the face
    // often begins right at its boundary, and a chain can run along it there.
    let edge: Vec<(Vec2, Vec2)> = work
        .dom
        .samples()
        .iter()
        .flatten()
        .flat_map(|pl| pl.windows(2).map(|w| (unit(w[0]), unit(w[1]))))
        .collect();
    let off_edge = |q: Vec2| {
        let q = unit(q);
        edge.iter().all(|&(a, b)| {
            let d = b - a;
            let t = ((q - a).dot(d) / d.dot(d).max(1e-300)).clamp(0.0, 1.0);
            q.dist(a + d * t) > 0.05
        })
    };
    let inside: Vec<bool> = chain
        .uvs
        .iter()
        .map(|&q| work.dom.winding(q) != 0 && off_edge(q))
        .collect();
    let s = &work.face.surface;
    if chain.closed && inside.iter().all(|&i| i) {
        let mut uvs = chain.uvs;
        uvs.pop();
        let half = uvs.len() / 2;
        let a = pool.len();
        pool.push(s.eval(uvs[0].x, uvs[0].y));
        pool.push(s.eval(uvs[half].x, uvs[half].y));
        let first: Vec<Vec2> = uvs[..=half].to_vec();
        let mut second: Vec<Vec2> = uvs[half..].to_vec();
        second.push(uvs[0]);
        work.runs.push(Run {
            uvs: first,
            ends: (a, a + 1),
        });
        work.runs.push(Run {
            uvs: second,
            ends: (a + 1, a),
        });
        return Ok(());
    }
    let n = chain.uvs.len();
    // A closed chain that leaves the face is read from a point outside it.
    let start = if chain.closed {
        inside.iter().position(|&i| !i).unwrap_or(0)
    } else {
        0
    };
    let order: Vec<usize> = if chain.closed {
        (0..n - 1)
            .map(|k| (start + k) % (n - 1))
            .chain([start])
            .collect()
    } else {
        (0..n).collect()
    };
    let mut current: Option<(usize, Vec<Vec2>)> = None;
    for w in order.windows(2) {
        let (i, j) = (w[0], w[1]);
        let (a, b) = (chain.uvs[i], chain.uvs[j]);
        match (inside[i], inside[j]) {
            (false, true) => {
                let (v, uv) = crossing(work, a, b)?;
                current = Some((v, vec![uv, b]));
            }
            (true, true) => {
                if let Some((_, pts)) = current.as_mut() {
                    pts.push(b);
                }
            }
            (true, false) => {
                let (v, uv) = crossing(work, a, b)?;
                if let Some((from, mut pts)) = current.take() {
                    pts.push(uv);
                    work.runs.push(Run {
                        uvs: pts,
                        ends: (from, v),
                    });
                }
            }
            (false, false) => {}
        }
    }
    if current.is_some() {
        return Err(Error::Numerical(
            "a curve where a swept face meets the swept solid's inside ends inside the face".into(),
        ));
    }
    Ok(())
}

/// The vertex where the boundary of the face crosses the segment from `a` to `b`: the vertex on
/// its boundary where the reached part begins nearest the segment.
fn crossing(work: &Work, a: Vec2, b: Vec2) -> Result<(usize, Vec2)> {
    let unit = |q: Vec2| Vec2::new(q.x / work.cell.x, q.y / work.cell.y);
    let to_segment = |p: Vec2| {
        let (p, a, b) = (unit(p), unit(a), unit(b));
        let d = b - a;
        let t = ((p - a).dot(d) / d.dot(d).max(1e-300)).clamp(0.0, 1.0);
        p.dist(a + d * t)
    };
    let best = work
        .marks
        .iter()
        .map(|&(v, uv)| (v, uv, to_segment(uv)))
        .min_by(|x, y| x.2.total_cmp(&y.2));
    match best {
        Some((v, uv, d)) if d <= 4.0 => Ok((v, uv)),
        _ => Err(Error::Numerical(
            "a curve where a swept face meets the swept solid's inside crosses the face's \
             boundary where nothing was found"
                .into(),
        )),
    }
}

/// Cuts each run of `work` at each vertex of `marks` that lies on it, between its ends.
fn cut_runs(
    work: &mut Work,
    marks: &[usize],
    pool: &[Point3],
    reach: &Reach,
    why: Trimming,
    size: f64,
) {
    // How near the curve is settled to a vertex that lies on it.
    let on = match why {
        Trimming::Folds => 1e-6 * size.max(1.0),
        Trimming::Crossings => at_vertex(reach),
    };
    let s = work.face.surface.clone();
    // The vertices runs were cut at, and how often. Two close beside one could otherwise each cut
    // off what the other left, so none within the settling distance of a cut end cuts its run
    // again; and a vertex cuts the face's runs at most twice, where one runs past it twice.
    let mut cut: HashMap<usize, usize> = HashMap::default();
    let mut k = 0;
    while k < work.runs.len() {
        let run = work.runs[k].clone();
        let pts: Vec<Point3> = run.uvs.iter().map(|q| s.eval(q.x, q.y)).collect();
        let mut hit: Option<(usize, usize, Vec2)> = None;
        'marks: for &v in marks {
            if v == run.ends.0 || v == run.ends.1 || cut.get(&v).is_some_and(|&n| n >= 2) {
                continue;
            }
            let p = pool[v];
            // A vertex at an end of the run is that end.
            let same = 1e-7 * size.max(1.0);
            let beside = |e: usize| {
                p.dist(pool[e]) <= same || (cut.contains_key(&e) && p.dist(pool[e]) <= on)
            };
            if beside(run.ends.0) || beside(run.ends.1) {
                continue;
            }
            for i in 0..pts.len() - 1 {
                let (a, b) = (pts[i], pts[i + 1]);
                let d = b - a;
                let len = d.norm();
                let t = ((p - a).dot(d) / (len * len).max(1e-300)).clamp(0.0, 1.0);
                if p.dist(a + d * t) > 0.25 * len + on {
                    continue;
                }
                let hint = run.uvs[i].lerp(run.uvs[i + 1], t);
                let uv = s.project_near(p, hint);
                if s.eval(uv.x, uv.y).dist(p) > 1e-7 * size.max(1.0) {
                    continue;
                }
                // On the curve itself, not just beside it: the curve's exact point there is the
                // vertex. Where two sheets of a sweep that runs into itself cross at a shallow
                // angle, as those the far end of a drum screwed about a line far off sweeps, the
                // depth rises slowly across the curve and is read a few hairs short where the body
                // only touches, so the hair's level is settled that much further off.
                // Beside a vertex where the faces part the hair's level may not be found at all;
                // a vertex on this face that the run passes is then taken as on it.
                let across = across(work.cell, run.uvs[i + 1] - run.uvs[i]);
                match contour::settle(&s, reach, uv, across, 0.25) {
                    Some(q) if s.eval(q.x, q.y).dist(p) > on => {}
                    Some(_) => {
                        hit = Some((i, v, uv));
                        break 'marks;
                    }
                    None if why == Trimming::Crossings && p.dist(a + d * t) <= on => {
                        hit = Some((i, v, uv));
                        break 'marks;
                    }
                    None => {}
                }
            }
        }
        let Some((i, v, uv)) = hit else {
            k += 1;
            continue;
        };
        *cut.entry(v).or_default() += 1;
        let mut first: Vec<Vec2> = run.uvs[..=i].to_vec();
        first.push(uv);
        let mut second = vec![uv];
        second.extend_from_slice(&run.uvs[i + 1..]);
        work.runs[k] = Run {
            uvs: first,
            ends: (run.ends.0, v),
        };
        work.runs.push(Run {
            uvs: second,
            ends: (v, run.ends.1),
        });
    }
}

/// How far off a vertex the reach may be found to begin where it begins at the vertex, only where
/// the faces are trimmed because two sheets of the sweep cross ([`Trimming::Crossings`]); a folded
/// sweep keeps a millionth of the size. Where the two sheets part at a vertex, the depth the body
/// reaches to rises only with the square of the distance from it, about as `d²/size`, so the
/// hair is reached some `√(hair·size)` off (`1e-5` of the size for a hair of `1e-10` of it);
/// where they cross at a shallow angle it rises slowly across their curve. This allows ten times
/// that.
fn at_vertex(reach: &Reach) -> f64 {
    let size = reach.size.max(1.0);
    10.0 * (reach.hair * size).sqrt()
}

/// Whether the reach begins at `at(0)`, a vertex, though the hair's level was found at `at(1)`
/// beside it, `at` running between them: they lie within [`at_vertex`], and the body
/// already reaches a quarter of the way along, by less than the hair but by a hundredth of it. On
/// the swept solid's boundary the body only touches, and the depth reads no more than rounding
/// there (or a little short, where the search for the deepest place misses the touch), so where
/// the reach begins a step off the vertex, the point a quarter of the way along shows none.
fn begins_at(reach: &Reach, at: &dyn Fn(f64) -> Point3) -> bool {
    at(0.0).dist(at(1.0)) <= at_vertex(reach) && reach.deepest(at(0.25)) > 1e-2 * reach.hair
}

/// The points of `run` with exact points added between any two more than half a cell apart, so
/// its polyline follows the curve closely: where a run leaves the face nearly along its boundary,
/// the grid finds no point between the last cell it crossed and the vertex where it ends.
fn densify(work: &Work, run: &Run, reach: &Reach) -> Vec<Vec2> {
    let s = &work.face.surface;
    let unit = |q: Vec2| Vec2::new(q.x / work.cell.x, q.y / work.cell.y);
    let mut out = vec![run.uvs[0]];
    for w in run.uvs.windows(2) {
        let mut stack = vec![(w[0], w[1], 0)];
        let mut seg = Vec::new();
        while let Some((a, b, depth)) = stack.pop() {
            let len = unit(b - a).norm();
            if len <= 0.5 || depth >= 6 {
                seg.push(b);
                continue;
            }
            let mid = a.lerp(b, 0.5);
            match contour::settle(s, reach, mid, across(work.cell, b - a), 0.5 * len) {
                Some(m) => {
                    stack.push((m, b, depth + 1));
                    stack.push((a, m, depth + 1));
                }
                None => seg.push(b),
            }
        }
        out.extend(seg);
    }
    out
}

/// The point halfway along `run` in space.
fn middle(work: &Work, run: &Run) -> Point3 {
    let q = run.uvs[run.uvs.len() / 2];
    work.face.surface.eval(q.x, q.y)
}

/// How near `run`'s polyline passes `p`, in lengths of the polyline's segment there.
fn near(work: &Work, run: &Run, p: Point3) -> f64 {
    let s = &work.face.surface;
    let pts: Vec<Point3> = run.uvs.iter().map(|q| s.eval(q.x, q.y)).collect();
    let mut best = f64::INFINITY;
    for w in pts.windows(2) {
        let d = w[1] - w[0];
        let t = ((p - w[0]).dot(d) / d.dot(d).max(1e-300)).clamp(0.0, 1.0);
        best = best.min(p.dist(w[0] + d * t) / d.norm().max(1e-300));
    }
    best
}

/// The exact point a share `f` of the way along `run`, by length in the grid's cells: the point
/// there on its polyline moved across it onto the curve.
fn along(work: &Work, run: &Run, f: f64, g: &dyn Fn(Point3) -> f64) -> Point3 {
    let q = along_uv(work, run, f, g);
    work.face.surface.eval(q.x, q.y)
}

/// A spline from `ends.0` to `ends.1` through points `at(s)` for `s` from 0 to 1, as few as keep it
/// within half the tolerance of both faces at every point checked, `on_both` the farther of the
/// two from a point; `None` where no number of them up to a limit does.
fn banded(
    at: &dyn Fn(f64) -> Point3,
    ends: (Point3, Point3),
    on_both: &dyn Fn(Point3) -> f64,
) -> Option<(Curve, (f64, f64))> {
    for n in [4usize, 8, 16, 32] {
        let pts: Vec<Point3> = (0..=n)
            .map(|k| match k {
                0 => ends.0,
                k if k == n => ends.1,
                k => at(k as f64 / n as f64),
            })
            .collect();
        let mut ts = vec![0.0];
        for w in pts.windows(2) {
            ts.push(ts[ts.len() - 1] + w[0].dist(w[1]));
        }
        let total = ts[n];
        if total <= 0.0 {
            return None;
        }
        let Ok(spline) = crate::geom::BSpline::interpolate_at(&pts, &ts) else {
            continue;
        };
        let fitted = (Curve::BSpline(spline), (0.0, total));
        if on_both_along(&fitted, on_both) {
            return Some(fitted);
        }
    }
    None
}

/// Whether the curve lies within half the tolerance of both faces at points along it a
/// two-hundred-and-fifty-sixth of its range apart, `on_both` the farther of the two from a point.
fn on_both_along(fitted: &(Curve, (f64, f64)), on_both: &dyn Fn(Point3) -> f64) -> bool {
    let (curve, (t0, t1)) = fitted;
    let checks = 256;
    (0..=checks).all(|k| {
        on_both(curve.eval(t0 + (t1 - t0) * k as f64 / checks as f64)) <= 0.5 * tol::LINEAR
    })
}

/// The parameters on `work`'s face of the point nearest `p`, read from the nearest point of `run`.
fn nearest_uv(work: &Work, run: &Run, p: Point3) -> Vec2 {
    let s = &work.face.surface;
    let hint = run
        .uvs
        .iter()
        .copied()
        .min_by(|x, y| {
            s.eval(x.x, x.y)
                .dist(p)
                .total_cmp(&s.eval(y.x, y.y).dist(p))
        })
        .unwrap_or(Vec2::ZERO);
    s.project_near(p, hint)
}

/// The point where two surfaces cross nearest `p`, on the line in `a`'s tangent plane square to
/// `dir`, the curve's direction, within `reach` of `p` either way: where the gap from `a` to `b`,
/// read along `b`'s normal, changes sign, found by halving the bracket. However small the angle the
/// surfaces cross at, the gap changes sign at the crossing, where a Newton step's error is the
/// gap's over that angle. Each surface is read from its own hint, `ua` and `ub`, so two parts of
/// one surface that cross where it crosses itself are kept apart.
fn double_root(
    a: &Surface,
    ua: Vec2,
    b: &Surface,
    ub: Vec2,
    p: Point3,
    dir: Vec3,
    reach: f64,
) -> Option<Point3> {
    let w = a.normal(ua.x, ua.y).cross(dir).unit()?;
    let gap = |t: f64| {
        let u = a.project_near(p + w * t, ua);
        let q = a.eval(u.x, u.y);
        let v = b.project_near(q, ub);
        ((q - b.eval(v.x, v.y)).dot(b.normal(v.x, v.y)), q)
    };
    let (g0, q0) = gap(0.0);
    if g0 == 0.0 {
        return Some(q0);
    }
    // Out from `p` either way, the step doubling, to the first change of sign.
    let mut step = reach * 2f64.powi(-24);
    let mut bracket = None;
    while step <= reach {
        for t in [step, -step] {
            if gap(t).0.signum() != g0.signum() {
                bracket = Some((0.0, t));
                break;
            }
        }
        if bracket.is_some() {
            break;
        }
        step *= 2.0;
    }
    let (mut lo, mut hi) = bracket?;
    for _ in 0..60 {
        let m = 0.5 * (lo + hi);
        if gap(m).0.signum() == g0.signum() {
            lo = m;
        } else {
            hi = m;
        }
    }
    Some(gap(0.5 * (lo + hi)).1)
}

/// [`along`]'s point in the face's parameters.
fn along_uv(work: &Work, run: &Run, f: f64, g: &dyn Fn(Point3) -> f64) -> Vec2 {
    let s = &work.face.surface;
    let unit = |q: Vec2| Vec2::new(q.x / work.cell.x, q.y / work.cell.y);
    let mut lens = vec![0.0];
    for w in run.uvs.windows(2) {
        lens.push(lens[lens.len() - 1] + unit(w[1] - w[0]).norm());
    }
    let total = lens[lens.len() - 1];
    let x = f * total;
    let i = lens
        .partition_point(|&l| l <= x)
        .clamp(1, run.uvs.len() - 1);
    let h = ((x - lens[i - 1]) / (lens[i] - lens[i - 1]).max(1e-300)).clamp(0.0, 1.0);
    let q = run.uvs[i - 1].lerp(run.uvs[i], h);
    let span = 0.5 * (lens[i] - lens[i - 1]).max(0.05);
    let dir = across(work.cell, run.uvs[i] - run.uvs[i - 1]);
    contour::settle_on(s, g, q, dir, span).unwrap_or(q)
}

/// The spline in the curve's parameter through the curve's points projected onto `s`, each from
/// the nearest of `hints` (the face's own points of the run), where the projection holds every
/// point and the face over the spline stays within [`PCURVE_FIT`] of the curve; else `None`. On
/// a face whose map is regular all along the curve, as a cap of the sweep, this is exact however
/// poorly the run's own points were found near a fold.
fn projected(
    s: &Surface,
    curve: &crate::geom::Curve,
    range: (f64, f64),
    hints: &[Vec2],
) -> Option<crate::geom::BSpline> {
    use crate::math::Vec3;
    let at: Vec<Point3> = hints.iter().map(|q| s.eval(q.x, q.y)).collect();
    let mut n = 32;
    while n <= 1024 {
        let ts: Vec<f64> = (0..=n)
            .map(|k| range.0 + (range.1 - range.0) * k as f64 / n as f64)
            .collect();
        let mut uvs = Vec::with_capacity(n + 1);
        let mut last: Option<Vec2> = None;
        for &t in &ts {
            let p = curve.eval(t);
            let hint = match last {
                Some(l) => l,
                None => {
                    let k =
                        (0..at.len()).min_by(|&a, &b| at[a].dist(p).total_cmp(&at[b].dist(p)))?;
                    hints[k]
                }
            };
            let uv = s.project_near(p, hint);
            if s.eval(uv.x, uv.y).dist(p) > PCURVE_FIT {
                return None;
            }
            uvs.push(uv);
            last = Some(uv);
        }
        let pts: Vec<Vec3> = uvs.iter().map(|q| Vec3::new(q.x, q.y, 0.0)).collect();
        let spline = crate::geom::BSpline::interpolate_at(&pts, &ts).ok()?;
        let fits = ts.windows(2).all(|w| {
            [0.25, 0.5, 0.75].iter().all(|f| {
                let t = w[0] + (w[1] - w[0]) * f;
                let q = spline.eval(t);
                s.eval(q.x, q.y).dist(curve.eval(t)) <= PCURVE_FIT
            })
        });
        if fits {
            return Some(spline);
        }
        n *= 2;
    }
    None
}

/// How far a run's pcurve may lead its face from the run's curve.
const PCURVE_FIT: f64 = tol::LINEAR / 4.0;

/// The spline in the curve's parameter through a run's points `pts` on face `s`, in order from
/// the curve's start, each at the curve's parameter nearest its point, and how far the face over it
/// strays from the curve. Where the face's map nearly drops rank, as where a run ends on a fold of
/// a swept sheet, a projection onto the face lands on the wrong foot; the run's own points need
/// none.
fn own_pcurve(
    s: &Surface,
    pts: &[Vec2],
    curve: &crate::geom::Curve,
    range: (f64, f64),
) -> Result<(crate::geom::BSpline, f64)> {
    use crate::math::Vec3;
    let (lo, hi) = range;
    let spacing = 1e-9 * (hi - lo);
    let mut ts = vec![lo];
    let mut uvs = vec![pts[0]];
    for q in &pts[1..pts.len() - 1] {
        let prev = ts[ts.len() - 1];
        let t = curve.project(s.eval(q.x, q.y), prev, hi);
        if t > prev + spacing && t < hi - spacing {
            ts.push(t);
            uvs.push(*q);
        }
    }
    ts.push(hi);
    uvs.push(pts[pts.len() - 1]);
    let at: Vec<Vec3> = uvs.iter().map(|q| Vec3::new(q.x, q.y, 0.0)).collect();
    let spline = crate::geom::BSpline::interpolate_at(&at, &ts)?;
    let mut off = 0.0f64;
    for w in ts.windows(2) {
        for f in [0.25, 0.5, 0.75] {
            let t = w[0] + (w[1] - w[0]) * f;
            let q = spline.eval(t);
            off = off.max(s.eval(q.x, q.y).dist(curve.eval(t)));
        }
    }
    Ok((spline, off))
}

/// Where along the motion the body reaches deepest just beside the middle of `run`, on the side
/// it reaches: the face the run's face crosses there is swept by the body at that place.
fn partner_place(work: &Work, run: &Run, reach: &Reach) -> Option<f64> {
    let s = &work.face.surface;
    let k = run.uvs.len() / 2;
    let (p, q) = (
        run.uvs[k.saturating_sub(1)],
        run.uvs[(k + 1).min(run.uvs.len() - 1)],
    );
    let m = run.uvs[k];
    let dir = across(work.cell, q - p) * 0.01;
    [m + dir, m - dir]
        .into_iter()
        .map(|x| s.eval(x.x, x.y))
        .find(|&x| reach.holds(x))
        .map(|x| reach.deepest_place(x))
}

/// The direction square to `dir` in a plane measured in grid cells of size `cell`, one cell
/// long there.
fn across(cell: Vec2, dir: Vec2) -> Vec2 {
    let d = Vec2::new(dir.x / cell.x, dir.y / cell.y);
    Vec2::new(-d.y * cell.x, d.x * cell.y) / d.norm().max(1e-300)
}

/// The faces `work` is trimmed to: each region of its plane between its boundary and its runs
/// that the body does not reach into.
fn rebuild(
    work: &Work,
    w: usize,
    made: &Made,
    pieces: &[PieceGeom],
    pool: &[Point3],
    reach: &Reach,
) -> Result<Vec<OutFace>> {
    let s = &work.face.surface;
    let mut nodes: Vec<Vec2> = Vec::new();
    let mut ids: Vec<usize> = Vec::new();
    let unit = |q: Vec2| Vec2::new(q.x / work.cell.x, q.y / work.cell.y);
    let node = |p: Vec2, id: usize, nodes: &mut Vec<Vec2>, ids: &mut Vec<usize>| -> usize {
        if let Some(k) =
            (0..nodes.len()).find(|&k| ids[k] == id && unit(nodes[k] - p).norm() <= 1e-3)
        {
            return k;
        }
        nodes.push(p);
        ids.push(id);
        nodes.len() - 1
    };
    // What each link stands for: a stretch of the boundary, or a run.
    enum Stands {
        Bound(Trim),
        Run(usize),
    }
    let mut links: Vec<Link> = Vec::new();
    let mut stands: Vec<Stands> = Vec::new();
    for l in &work.bounds {
        for (tr, _) in l {
            let a = node(tr.uv0, tr.v0, &mut nodes, &mut ids);
            let b = node(tr.uv1, tr.v1, &mut nodes, &mut ids);
            let mut pts = tr.polyline(s, tr.steps());
            let last = pts.len() - 1;
            pts[0] = nodes[a];
            pts[last] = nodes[b];
            links.push(Link { a, b, pts });
            stands.push(Stands::Bound(tr.clone()));
        }
    }
    for (r, run) in work.runs.iter().enumerate() {
        let a = node(run.uvs[0], run.ends.0, &mut nodes, &mut ids);
        let b = node(run.uvs[run.uvs.len() - 1], run.ends.1, &mut nodes, &mut ids);
        let mut pts = run.uvs.clone();
        let last = pts.len() - 1;
        pts[0] = nodes[a];
        pts[last] = nodes[b];
        links.push(Link { a, b, pts });
        stands.push(Stands::Run(r));
    }
    let reach_len = 1e-3 * work.cell.x.min(work.cell.y);
    let regions = graph::regions(&nodes, &links, reach_len)?;
    let mut out = Vec::new();
    for region in &regions {
        let Some(at) = graph::inside(&links, region, reach_len) else {
            return Err(Error::Numerical(
                "a trimmed piece of a swept face has no inside".into(),
            ));
        };
        if contour::held(s, reach, at) {
            continue;
        }
        let mut loops = Vec::with_capacity(region.loops.len());
        for lp in &region.loops {
            let mut trims = Vec::with_capacity(lp.len());
            for &(k, dir) in lp {
                let tr = match &stands[k] {
                    Stands::Bound(tr) => tr.clone(),
                    Stands::Run(r) => {
                        let (piece, forward, map) = &made[&(w, *r)];
                        let pg = &pieces[*piece];
                        let run = &work.runs[*r];
                        let (t0, t1) = if *forward {
                            (pg.range.0, pg.range.1)
                        } else {
                            (pg.range.1, pg.range.0)
                        };
                        Trim {
                            piece: *piece,
                            forward: *forward,
                            curve: pg.curve.clone(),
                            pole: pool[run.ends.0],
                            t0,
                            t1,
                            map: map.clone(),
                            uv0: links[k].pts[0],
                            uv1: links[k].pts[links[k].pts.len() - 1],
                            v0: run.ends.0,
                            v1: run.ends.1,
                        }
                    }
                };
                trims.push(if dir { tr } else { tr.reversed() });
            }
            // Loops run counter-clockwise in the plane on a face that is not reversed.
            if work.face.reversed {
                trims.reverse();
                for t in &mut trims {
                    *t = t.reversed();
                }
            }
            loops.push(trims);
        }
        // The face lies on one part of a sheet that folds or runs into itself, which is all its
        // surface is: past the fold or across the self-crossing a point of it has another foot.
        let (mut lo, mut hi) = (
            Vec2::new(f64::INFINITY, f64::INFINITY),
            Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        for &(k, _) in region.loops.iter().flatten() {
            for p in &links[k].pts {
                lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
        let pad = work.cell * 0.5;
        let surface = restrict::restricted(s, lo - pad, hi + pad).unwrap_or_else(|| s.clone());
        out.push(OutFace {
            surface,
            reversed: work.face.reversed,
            names: work.face.names.clone(),
            loops,
            memo: None,
            side: work.face.side,
        });
    }
    Ok(out)
}
