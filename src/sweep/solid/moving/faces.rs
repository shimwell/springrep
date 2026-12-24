//! The faces' planes of (τ, place along a grazing curve): each region where the curve lies on its
//! face is swept into a face of the result. Its sides are the curves where the face grazes the
//! motion along its edges, carried over from the edges' planes, and the face's grazing curves where
//! the span starts and ends.

use super::charmap::CharMap;
use super::cusp;
use super::fins::{self, Applied};
use super::graph::{self, Region};
use super::region::{self, Along, Plane};
use super::{Ctx, Side};
use crate::{
    Error, Result,
    boolean::domain::Where,
    geom::Surface,
    hash::{HashMap, HashSet},
    math::{Point3, Vec2},
};

/// The faces the grazing curves sweep where they lie on their faces.
pub(super) fn faces(ctx: &mut Ctx, feature: &str) -> Result<()> {
    let mut made = Vec::new();
    for f in 0..ctx.faces.len() {
        if ctx.faces[f].still {
            continue;
        }
        let n = CharMap::of(ctx, f, None)?.len();
        // The crossings with the body's faces at the span's ends that run across the span, from
        // every plane: the cuts that join them run across the faces the planes share.
        let mut pasts = Vec::new();
        for k in 0..n {
            // Where the sheet folds past a cusp edge, the cuts that trim its fins off; where they
            // cannot be found, the sheet is split directly along its solved cusp curves below.
            let plan = {
                let maps = CharMap::of(ctx, f, None)?;
                fins::plan(ctx, &maps[k], f)
            };
            // A plan refused leaves it unknown whether the sheet folds: its faces are marked as
            // folding, so the sweep is not assembled from them directly but united and trimmed,
            // where each face is judged by whether the body reaches it.
            let mut refused: Option<String> = None;
            let applied = match plan {
                Ok(Some(plan)) => {
                    let app = fins::apply(ctx, f, plan)?;
                    pasts.extend(app.pasts.iter().copied());
                    Some(app)
                }
                Ok(None) => None,
                Err(Error::Unsupported(why) | Error::Numerical(why)) => {
                    refused = Some(why);
                    None
                }
                Err(e) => return Err(e),
            };
            let built = {
                let maps = CharMap::of(ctx, f, None)?;
                build_plane(ctx, &maps[k], f, applied.as_ref())?
            };
            let Some(mut built) = built else {
                continue;
            };
            let cusp_plan = {
                let maps = CharMap::of(ctx, f, None)?;
                cusp::plan(ctx, &maps[k], &built.plane, &built.regions, &built.removed)?
            };
            let mut cusp_split = false;
            if let Some(cp) = cusp_plan {
                let old_links = built.plane.links.clone();
                if cusp::apply(ctx, &mut built.plane, cp, built.period) {
                    let old_regions = std::mem::take(&mut built.regions);
                    let old_removed = std::mem::take(&mut built.removed);
                    let new_regions = built.plane.regions(built.reach)?;
                    let new_removed = new_regions
                        .iter()
                        .map(|reg| {
                            built.plane.inside(reg, built.reach).is_some_and(|at| {
                                old_regions
                                    .iter()
                                    .zip(&old_removed)
                                    .any(|(or, &rem)| rem && graph::holds(&old_links, or, at))
                            })
                        })
                        .collect();
                    built.regions = new_regions;
                    built.removed = new_removed;
                    cusp_split = true;
                }
            }
            let maps = CharMap::of(ctx, f, None)?;
            let (sides, dropped) = make_sides(
                ctx,
                &maps[k],
                f,
                feature,
                &built,
                applied.is_some(),
                cusp_split,
            )?;
            made.extend(sides.into_iter().map(|mut s| {
                if refused.is_some() {
                    s.folds = true;
                    s.doubt.clone_from(&refused);
                }
                s
            }));
            ctx.dropped.extend(dropped);
        }
        match fins::close_ends(ctx, f, &pasts) {
            Ok(()) | Err(Error::Unsupported(_) | Error::Numerical(_)) => {}
            Err(e) => return Err(e),
        }
    }
    ctx.sides.extend(made);
    Ok(())
}

/// Which regions of a face's plane lie inside the sweep: those that hold a place on a cusp edge,
/// and from them on, across each link, the same, but across a link that `cuts` names, the other.
/// A region two ways reach with different answers is refused.
fn inside(
    plane: &Plane,
    regions: &[Region],
    cuts: &HashSet<usize>,
    folds: &[Vec2],
) -> Result<Vec<bool>> {
    let mut by_link: HashMap<usize, Vec<usize>> = HashMap::default();
    for (r, reg) in regions.iter().enumerate() {
        for &(k, _) in reg.loops.iter().flatten() {
            by_link.entry(k).or_default().push(r);
        }
    }
    let mut state: Vec<Option<bool>> = vec![None; regions.len()];
    let mut queue = std::collections::VecDeque::new();
    for (r, reg) in regions.iter().enumerate() {
        if folds.iter().any(|&p| graph::holds(&plane.links, reg, p)) {
            state[r] = Some(true);
            queue.push_back(r);
        }
    }
    while let Some(r) = queue.pop_front() {
        let here = state[r].expect("a queued region has a state");
        for &(k, _) in regions[r].loops.iter().flatten() {
            let want = here ^ cuts.contains(&k);
            for &o in by_link.get(&k).into_iter().flatten() {
                if o == r {
                    continue;
                }
                match state[o] {
                    None => {
                        state[o] = Some(want);
                        queue.push_back(o);
                    }
                    Some(s) if s != want => {
                        return Err(Error::Numerical(
                            "a folded face's regions are both inside and outside the sweep".into(),
                        ));
                    }
                    _ => {}
                }
            }
        }
    }
    Ok(state.into_iter().map(|s| s == Some(true)).collect())
}

/// Splits `pts`, a link's polyline, at the places `at` (in order along it), each moved by whole
/// periods `period` to the nearest place of the polyline: the pieces between, each starting and
/// ending at its cut.
fn split_polyline(
    pts: &[Vec2],
    at: &[Vec2],
    period: Option<f64>,
    scale: Vec2,
) -> Result<Vec<Vec<Vec2>>> {
    let unit = |d: Vec2| Vec2::new(d.x / scale.x, d.y / scale.y).norm();
    let mut out = Vec::new();
    let mut cur = vec![pts[0]];
    let mut k = 0;
    for &a in at {
        let reps: Vec<Vec2> = match period {
            Some(p) => [-p, 0.0, p]
                .iter()
                .map(|&d| Vec2::new(a.x, a.y + d))
                .collect(),
            None => vec![a],
        };
        // The segment from `k` on nearest to the cut.
        let mut best: Option<(f64, usize, Vec2)> = None;
        for j in k..pts.len() - 1 {
            for &r in &reps {
                let (p, q) = (pts[j], pts[j + 1]);
                let d = q - p;
                let t = if d.dot(d) > 0.0 {
                    ((r - p).dot(d) / d.dot(d)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let e = unit(p + d * t - r);
                if best.is_none_or(|b| e < b.0) {
                    best = Some((e, j, r));
                }
            }
        }
        let Some((e, j, r)) = best else {
            return Err(Error::Numerical(
                "a cut falls past the end of its link".into(),
            ));
        };
        if e > 1e-3 {
            return Err(Error::Numerical(format!("a cut falls {e:e} off its link")));
        }
        cur.extend(&pts[k + 1..=j]);
        cur.push(r);
        out.push(std::mem::replace(&mut cur, vec![r]));
        k = j;
    }
    cur.extend(&pts[k + 1..]);
    out.push(cur);
    Ok(out)
}

/// The coordinate along `map` of the body point `p`, a point of the face, at `tau`, taken on the
/// side of a seam nearest `hint`.
fn coord_of(
    ctx: &Ctx,
    map: &CharMap,
    f: usize,
    tau: f64,
    p: Point3,
    hint: Option<f64>,
) -> Option<f64> {
    let s = &ctx.faces[f].surface;
    let mut uv = s.project(p);
    if let (Some(h), Some(per)) = (hint, s.u_period()) {
        uv.x += ((h - uv.x) / per).round() * per;
    }
    map.coord(tau, uv)
}

/// A face's grazing plane together with its initial regions and removed-fin mask.
struct BuiltPlane {
    plane: Plane,
    regions: Vec<Region>,
    removed: Vec<bool>,
    ends: Vec<usize>,
    reach: f64,
    period: Option<f64>,
}

/// Builds the grazing plane and initial regions of face `f`'s branch.
fn build_plane(
    ctx: &Ctx,
    map: &CharMap,
    f: usize,
    applied: Option<&Applied>,
) -> Result<Option<BuiltPlane>> {
    let period = map.period();
    let mut cuts: HashSet<usize> = HashSet::default();
    let mut ends: Vec<usize> = Vec::new();
    let np0 = ctx.cut0.pieces.len();
    let (blo, bhi) = map.bounds();
    let mut plane = Plane::new(bhi - blo);
    let mut any = false;
    for (tau, first) in [(ctx.span.0, true), (ctx.span.1, false)] {
        let (cut, pshift) = if first {
            (&ctx.cut0, 0)
        } else {
            (&ctx.cut1, np0)
        };
        for &pid in &cut.curves[f] {
            let pg = &cut.pieces[pid];
            let curve = pg
                .curve
                .as_ref()
                .ok_or_else(|| Error::Numerical("a grazing curve with no curve".into()))?;
            let mid = curve.eval(0.5 * (pg.range.0 + pg.range.1));
            if !map.holds(tau, ctx.faces[f].surface.project(mid)) {
                continue;
            }
            // Each end read on the side of a seam its piece reaches it from.
            let near = |t: f64| curve.eval(pg.range.0 + (pg.range.1 - pg.range.0) * t);
            let hint_a = coord_of(ctx, map, f, tau, near(0.05), None);
            let hint_b = coord_of(ctx, map, f, tau, near(0.95), None);
            let (Some(xa), Some(xb)) = (
                coord_of(ctx, map, f, tau, cut.pool[pg.v0], hint_a),
                coord_of(ctx, map, f, tau, cut.pool[pg.v1], hint_b),
            ) else {
                return Err(Error::Numerical(
                    "a face's grazing curve where the span starts or ends has no place".into(),
                ));
            };
            // Cut where the fins' curves meet it, each stretch a link of its own.
            let subs = fins::leaves(ctx, pid + pshift);
            let mut xs = vec![xa];
            for &q in &subs[..subs.len() - 1] {
                let v = ctx.pieces[q].v1;
                let Some(at) = applied.and_then(|a| a.at.get(&v)) else {
                    return Err(Error::Numerical(
                        "a grazing curve is cut at no known place".into(),
                    ));
                };
                let (l, h) = (xa.min(xb), xa.max(xb));
                let x = match period {
                    Some(p) => l + (at.y - l).rem_euclid(p),
                    None => at.y,
                };
                if x > h + 1e-9 * (h - l) {
                    return Err(Error::Numerical(
                        "a grazing curve is cut off its stretch".into(),
                    ));
                }
                xs.push(x);
            }
            xs.push(xb);
            for (i, &q) in subs.iter().enumerate() {
                let pq = &ctx.pieces[q];
                let a = plane.node(Vec2::new(tau, xs[i]), Some(pq.v0));
                let b = plane.node(Vec2::new(tau, xs[i + 1]), Some(pq.v1));
                // The line of the instant `tau`, exactly.
                plane.link_as(
                    a,
                    b,
                    vec![Vec2::new(tau, xs[i]), Vec2::new(tau, xs[i + 1])],
                    Along::Piece(q, true),
                    true,
                );
                ends.push(q);
            }
            any = true;
        }
    }
    let mut seen: Vec<(usize, Vec2)> = Vec::new();
    for gz in ctx.grazes.iter().filter(|g| g.face == f) {
        let edge = &ctx.edges[gz.edge];
        for &(c, side_face) in &edge.sides {
            if side_face != f {
                continue;
            }
            let uvs = ctx
                .body
                .coedge_uvs(c, &gz.pts.iter().map(|q| q.y).collect::<Vec<f64>>());
            let k = gz.pts.len() / 2;
            if !map.holds(gz.pts[k].x, uvs[k]) {
                continue;
            }
            let pts = gz
                .pts
                .iter()
                .zip(&uvs)
                .map(|(q, &uv)| map.plane_of(q.x, uv))
                .collect::<Option<Vec<Vec2>>>()
                .ok_or_else(|| Error::Numerical("a grazing curve runs off its face".into()))?;
            // A seam whose two sides differ only in the parameter the plane does not hold (a
            // torus's seam along `u`) is one link.
            let first = pts[0];
            if seen
                .iter()
                .any(|s: &(usize, Vec2)| s.0 == gz.piece && s.1.dist(first) <= 0.0)
            {
                continue;
            }
            seen.push((gz.piece, first));
            let subs = fins::leaves(ctx, gz.piece);
            let mut at = Vec::new();
            for &q in &subs[..subs.len() - 1] {
                let v = ctx.pieces[q].v1;
                if let Some(p) = applied.and_then(|a| a.at.get(&v)) {
                    at.push(*p);
                } else {
                    // Where the piece's image in the edge's plane `(τ, t)` ends: the same place
                    // on the curve in every plane it is read in. The plane's own map would carry
                    // the cut's point to the place of either branch's curve.
                    let (_, image, range, _) = ctx.images.get(&q).ok_or_else(|| {
                        Error::Numerical("a grazing curve is cut at no known place".into())
                    })?;
                    let p = image.eval(range.1);
                    let uv = ctx.body.coedge_uvs(c, &[p.y])[0];
                    at.push(map.plane_of(p.x, uv).ok_or_else(|| {
                        Error::Numerical("a grazing curve is cut off its face".into())
                    })?);
                }
            }
            let parts = split_polyline(&pts, &at, period, plane.scale())?;
            for (&q, part) in subs.iter().zip(parts) {
                let pq = &ctx.pieces[q];
                let a = plane.node(part[0], Some(pq.v0));
                let b = plane.node(*part.last().expect("a piece has points"), Some(pq.v1));
                plane.link(a, b, part, Along::Piece(q, true));
            }
            any = true;
        }
    }
    if !any {
        return Ok(None);
    }
    // The fins' cuts.
    if let Some(app) = applied {
        for fins::Made {
            piece,
            ends: (v0, v1),
            images,
            divide,
        } in &app.stretches
        {
            for img in images {
                let a = plane.node(img[0], Some(*v0));
                let b = plane.node(*img.last().expect("an image has points"), Some(*v1));
                let before = plane.links.len();
                plane.link(a, b, img.clone(), Along::Piece(*piece, true));
                if plane.links.len() > before && !divide {
                    cuts.insert(before);
                }
            }
        }
    }
    let reach = 1e-3 * plane.scale().x.min(plane.scale().y);
    let regions = plane.regions(reach)?;
    // The places on cusp edges away from the cuts' ends, where a cusp edge meets them.
    let folds: Vec<Vec2> = match applied {
        Some(app) => {
            let scale = plane.scale();
            let marks: Vec<Vec2> = app
                .stretches
                .iter()
                .flat_map(|s| s.images.iter().flat_map(|img| [img[0], img[img.len() - 1]]))
                .collect();
            app.folds
                .iter()
                .copied()
                .filter(|p| {
                    marks.iter().all(|m| {
                        let d = *p - *m;
                        let dy = match period {
                            Some(per) => {
                                let r = d.y.rem_euclid(per);
                                r.min(per - r)
                            }
                            None => d.y,
                        };
                        Vec2::new(d.x / scale.x, dy / scale.y).norm() > 1e-2
                    })
                })
                .collect()
        }
        None => Vec::new(),
    };
    let removed = inside(&plane, &regions, &cuts, &folds)?;
    Ok(Some(BuiltPlane {
        plane,
        regions,
        removed,
        ends,
        reach,
        period,
    }))
}

/// Builds the swept `Side`s from a (possibly cusp-split) [`BuiltPlane`].
fn make_sides(
    ctx: &Ctx,
    map: &CharMap,
    f: usize,
    feature: &str,
    built: &BuiltPlane,
    had_fins: bool,
    cusp_split: bool,
) -> Result<(Vec<Side>, Vec<usize>)> {
    let BuiltPlane {
        plane,
        regions,
        removed,
        ends,
        reach,
        ..
    } = built;
    let reach = *reach;
    let mut used_pieces: HashSet<usize> = HashSet::default();
    let place = |q: Vec2| -> Point3 {
        let p = map.point_at(q).unwrap_or(Point3::ZERO);
        ctx.pose(map.tau(q)).point(p)
    };
    // The surface need follow the map only where the curve's point is on or near the face: beside
    // it the point may run off far, as where a cylinder's curve leaves past its end.
    let (dlo, dhi) = (ctx.faces[f].dom.lo, ctx.faces[f].dom.hi);
    let margin = (dhi - dlo) * 0.1;
    let periods = (
        ctx.faces[f].surface.u_period(),
        ctx.faces[f].surface.v_period(),
    );
    let within = |x: f64, lo: f64, hi: f64, m: f64, period: Option<f64>| match period {
        Some(p) => lo - m + (x - (lo - m)).rem_euclid(p) <= hi + m,
        None => x >= lo - m && x <= hi + m,
    };
    let care = |q: Vec2| {
        map.uv_at(q)
            .map(|uv| own_turn(&ctx.faces[f].surface, uv))
            .is_some_and(|uv| {
                within(uv.x, dlo.x, dhi.x, margin.x, periods.0)
                    && within(uv.y, dlo.y, dhi.y, margin.y, periods.1)
            })
    };
    // One surface for the whole plane where the curve's map holds over all of it; else one for
    // each region.
    let mut sheet: Option<Option<region::Sheet>> = None;
    let mut made = Vec::new();
    // Sub-regions of one cusp-split plane share its 2D graph edges, so they must share one 2D loop
    // orientation; across a cusp `P_τ × P_x` flips sign as the folded sheet turns over.
    let base_flip = if cusp_split {
        regions
            .iter()
            .enumerate()
            .filter(|&(r, _)| !removed[r])
            .filter_map(|(_, reg)| {
                let at = plane.inside(reg, reach)?;
                let uv = map.uv_at(at)?;
                let p = ctx.faces[f].surface.eval(uv.x, uv.y);
                matches!(ctx.faces[f].dom.locate(p), Where::Inside(_)).then(|| {
                    let ring = graph::outline(&plane.links, reg);
                    let area: f64 = (0..ring.len())
                        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
                        .sum::<f64>()
                        .abs();
                    let tau = map.tau(at);
                    let side = if map.rise(tau, uv) >= 0.0 { 1.0 } else { -1.0 };
                    let outward = ctx.pose(tau).vector(map.normal(uv) * side);
                    let h = plane.scale() * 1e-6;
                    let dx = place(at + Vec2::new(h.x, 0.0)) - place(at - Vec2::new(h.x, 0.0));
                    let dy = place(at + Vec2::new(0.0, h.y)) - place(at - Vec2::new(0.0, h.y));
                    (area, dx.cross(dy).dot(outward) < 0.0)
                })
            })
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map(|x| x.1)
    } else {
        None
    };
    for (r, region) in regions.iter().enumerate() {
        if removed[r] {
            continue;
        }
        used_pieces.extend(
            region
                .loops
                .iter()
                .flatten()
                .map(|&(k, _)| match plane.along[k] {
                    Along::Piece(q, _) | Along::Line { piece: q, .. } => q,
                }),
        );
        let at = plane
            .inside(region, reach)
            .ok_or_else(|| Error::Numerical("a region of a face's sweep has no inside".into()))?;
        let Some(uv) = map.uv_at(at) else {
            continue;
        };
        let p = ctx.faces[f].surface.eval(uv.x, uv.y);
        if !matches!(ctx.faces[f].dom.locate(p), Where::Inside(_)) {
            continue;
        }
        // The face reaches back from the grazing curve against the velocity. Where that is the
        // side the face moves outward on, it folds back over that side and faces the other way:
        // on the outer side of a turn the curve bounds what that side sweeps from within.
        let tau = map.tau(at);
        let inner = map.rise(tau, uv) < 0.0;
        let side = if inner { -1.0 } else { 1.0 };
        let mut outward = ctx.pose(tau).vector(map.normal(uv) * side);
        if let Some(want_flip) = base_flip {
            let h = plane.scale() * 1e-6;
            let dx = place(at + Vec2::new(h.x, 0.0)) - place(at - Vec2::new(h.x, 0.0));
            let dy = place(at + Vec2::new(0.0, h.y)) - place(at - Vec2::new(0.0, h.y));
            if (dx.cross(dy).dot(outward) < 0.0) != want_flip {
                outward = -outward;
            }
        }
        if sheet.is_none() && !had_fins && !cusp_split {
            sheet = Some(region::sheet(ctx, plane, &place, &care).ok());
        }
        let own;
        let sh = match &sheet {
            Some(Some(s)) => s,
            _ => {
                own = region::sheet_of(ctx, plane, region, &place, &care)?;
                &own
            }
        };
        let (mut face, mut folds) = region::face(ctx, plane, region, sh, at, outward, feature)?;
        // Fitted again where a parameter curve runs past the surface's domain. Each fit moves the
        // curves by no more than the last moved the surface, and the box is widened past the
        // curves by as much again, so the first refit holds them.
        for _ in 0..region::AGAIN {
            let Some(wider) = region::outgrown(&face) else {
                break;
            };
            let held = region::sheet_holding(ctx, plane, &place, &care, wider)?;
            (face, folds) = region::face(ctx, plane, region, &held, at, outward, feature)?;
        }
        if region::outgrown(&face).is_some() {
            return Err(Error::Numerical(
                "a face of a sweep has a parameter curve its surface cannot be fitted to hold"
                    .into(),
            ));
        }
        made.push(Side {
            face,
            owner: f,
            whole: true,
            folds,
            doubt: None,
            inner,
            edge: None,
        });
    }
    let dropped = if had_fins {
        ends.iter()
            .flat_map(|&q| fins::leaves(ctx, q))
            .filter(|q| !used_pieces.contains(q))
            .collect()
    } else {
        Vec::new()
    };
    Ok((made, dropped))
}

/// The parameters `uv` of a point of `surface` in its own range: a sphere's curve, read as an
/// angle about its axis's meridian, gives `v` over a whole turn, and the point at `(u, v)` past a
/// pole is the one at `(u + π, π − v)`, its latitude between −π/2 and π/2.
fn own_turn(surface: &Surface, uv: Vec2) -> Vec2 {
    if !matches!(surface, Surface::Sphere(_)) {
        return uv;
    }
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let v = (uv.y + PI).rem_euclid(TAU) - PI;
    if v > FRAC_PI_2 {
        Vec2::new(uv.x + PI, PI - v)
    } else if v < -FRAC_PI_2 {
        Vec2::new(uv.x + PI, -PI - v)
    } else {
        Vec2::new(uv.x, v)
    }
}
