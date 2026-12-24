//! Measures: the slotted rod's wall patches, each given its own two parameters from its wall
//! points' sources, checked for folds, and fitted by a tensor-product B-spline by least squares.

use std::time::Instant;

use super::{
    super::{Carve, Fine, Kind, Label, Part, WallPoint},
    around, div, extent,
    fitted::{Band, Grid, basis, products},
    groups::Groups,
    slotted_rod,
    tally::key,
    tumble,
};
use crate::{
    hash::HashMap,
    math::{Point3, Vec2, Vec3},
    tol,
    topo::Brep,
};

/// The weight of the control net's second differences against the fit's squared misses, per
/// data point per control: it only fixes controls no data reaches. Not derived: chosen far under
/// any squared miss the targets ask for.
const FAIR: f64 = 1e-14;

/// A wall point given its patch's two parameters and its world place.
struct Sample {
    ab: Vec2,
    at: Point3,
}

/// Unwraps a periodic parameter's values so the patch does not straddle the period's cut: the
/// cut moves to the widest gap between them.
pub(super) fn unwrap(vals: &mut [f64], period: Option<f64>) {
    let Some(per) = period else { return };
    let mut s: Vec<f64> = vals.iter().map(|v| v.rem_euclid(per)).collect();
    for (v, w) in vals.iter_mut().zip(&s) {
        *v = *w;
    }
    s.sort_by(f64::total_cmp);
    let mut gap = (per - (s[s.len() - 1] - s[0]), f64::INFINITY);
    for w in s.windows(2) {
        if w[1] - w[0] > gap.0 {
            gap = (w[1] - w[0], w[0]);
        }
    }
    if gap.1.is_finite() {
        for v in vals.iter_mut() {
            if *v <= gap.1 {
                *v += per;
            }
        }
    }
}

/// The world place of a wall point: its foot on the body, carried to its instant.
fn place(carve: &Carve, w: &WallPoint) -> Point3 {
    carve.motion.rate(w.tau).0.point(w.foot)
}

/// The way the grazing curve runs at a grazing wall point, in the body's frame: across the face's
/// normal and the way the wall point moves through the body's frame. The step in `τ` is a
/// measuring choice, not derived.
fn graze_way(carve: &Carve, body: &Brep, w: &WallPoint) -> Option<Vec3> {
    let Part::Face(f) = w.part else { return None };
    let s = &body.face(f).surface;
    let uv = s.project(w.foot);
    let h = 1e-6;
    let back = |t: f64| carve.motion.rate(t.clamp(0.0, 1.0)).0.inverse().point(w.p);
    let v = back(w.tau + h) - back(w.tau - h);
    let g = s.normal(uv.x, uv.y).cross(v);
    (g.norm() > 0.0).then(|| g / g.norm())
}

/// The mean of the grazing ways of a patch's points, each turned to agree with the first.
fn mean_way(ways: &[Vec3]) -> Vec3 {
    let first = ways[0];
    let sum = ways.iter().fold(Vec3::ZERO, |a, &g| {
        a + if g.dot(first) < 0.0 { -g } else { g }
    });
    sum / sum.norm()
}

/// Each wall point's raw parameters by its patch's kind and part: a cap face's own `(u, v)`; an
/// edge's `(τ, t)`; a grazing face's `(τ, w)`, `w` the body point's place along the patch's mean
/// grazing way `dir`; a cap's edge, `(t, τ)`, which is no surface's parameters.
fn raw(body: &Brep, w: &WallPoint, dir: Vec3) -> Vec2 {
    match (w.kind, w.part) {
        (Kind::Cap(_), Part::Face(f)) => body.face(f).surface.project(w.foot),
        (_, Part::Edge(e)) => {
            let edge = body.edge(e);
            let c = edge.curve.as_ref().unwrap();
            let (t0, t1) = (
                edge.range.0.min(edge.range.1),
                edge.range.0.max(edge.range.1),
            );
            let t = c.project(w.foot, t0, t1);
            if matches!(w.kind, Kind::Cap(_)) {
                Vec2::new(t, w.tau)
            } else {
                Vec2::new(w.tau, t)
            }
        }
        (_, Part::Face(_)) => Vec2::new(w.tau, (w.foot - Point3::ZERO).dot(dir)),
    }
}

/// The periods of a patch's two raw parameters: a closed surface's, or a closed edge's range.
fn periods(body: &Brep, w: &WallPoint) -> [Option<f64>; 2] {
    match (w.kind, w.part) {
        (Kind::Cap(_), Part::Face(f)) => {
            let s = &body.face(f).surface;
            [s.u_period(), s.v_period()]
        }
        (kind, Part::Edge(e)) => {
            let edge = body.edge(e);
            let c = edge.curve.as_ref().unwrap();
            let closed = c.eval(edge.range.0).dist(c.eval(edge.range.1)) <= tol::LINEAR;
            let per = closed.then(|| (edge.range.1 - edge.range.0).abs());
            if matches!(kind, Kind::Cap(_)) {
                [per, None]
            } else {
                [None, per]
            }
        }
        (_, Part::Face(_)) => [None, None],
    }
}

/// A tensor-product cubic fit over `[0, 1]²` with `n × n` controls.
struct Fit {
    n: usize,
    ctrl: Vec<Vec3>,
}

impl Fit {
    fn eval(&self, ab: Vec2) -> Point3 {
        (own(self.n, ab).iter()).fold(Point3::ZERO, |p, &(k, w)| p + self.ctrl[k] * w)
    }
}

/// The controls of `n × n` that count at `ab`, and by how much each.
fn own(n: usize, ab: Vec2) -> [(usize, f64); 16] {
    let [(i, a), (j, b)] = [ab.x, ab.y].map(|x| basis(n - 3, x));
    products((i, &a[0]), (j, &b[0]), n)
}

/// The least-squares fit to `pts` by `n × n` controls, with the net's second differences weighed
/// by [`FAIR`]; the normal equations are banded and solved by Cholesky's factors in the band.
fn fit(pts: &[Sample], n: usize, origin: Point3) -> Option<Fit> {
    let size = n * n;
    let mut normal = Band::zero(size, 3 * n + 3);
    let mut rhs = vec![Vec3::ZERO; size];
    for s in pts {
        let own = own(n, s.ab);
        normal.add_squares(&own);
        for (k, w) in own {
            rhs[k] += (s.at - origin) * w;
        }
    }
    let lambda = FAIR * pts.len() as f64 / size as f64;
    for i in 0..n {
        for j in 0..n {
            for (di, dj) in [(1usize, 0usize), (0, 1)] {
                let (ok_i, ok_j) = (i + 2 * di < n, j + 2 * dj < n);
                if !(ok_i && ok_j) {
                    continue;
                }
                let ks = [
                    i * n + j,
                    (i + di) * n + j + dj,
                    (i + 2 * di) * n + j + 2 * dj,
                ];
                let cs = [1.0, -2.0, 1.0];
                for x in 0..3 {
                    for y in 0..3 {
                        if ks[y] <= ks[x] {
                            normal.add(ks[x], ks[y], lambda * cs[x] * cs[y]);
                        }
                    }
                }
            }
        }
    }
    let ctrl = normal.solve(rhs)?;
    Some(Fit {
        n,
        ctrl: ctrl.into_iter().map(|v| origin + v).collect(),
    })
}

fn worst(f: &Fit, pts: &[Sample]) -> f64 {
    pts.iter()
        .map(|s| f.eval(s.ab).dist(s.at))
        .fold(0.0, f64::max)
}

/// A wall cell's label at a point of its own instead of its center.
pub(super) fn slide_at(carve: &Carve, cell: &Fine, p: Point3, r: f64) -> Label {
    let f = Fine {
        level: cell.level,
        ijk: cell.ijk,
        center: p,
        runs: cell.runs.clone(),
    };
    carve.label(&f, r)
}

#[test]
#[ignore = "measures; the slotted rod's patches fitted at /128 (CARVE_DIV), about 1 min on one core; at /256 about 5 min"]
fn measure_the_slotted_rods_patch_fits() {
    let div = div();
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let carve = Carve::new(&body, &motion).unwrap();
    let start = Instant::now();
    let out = carve.carve(carve.size / div);
    let (tally, labels) = carve.tally(&out);
    let bsize = 2.0 * carve.rho;
    println!(
        "slotted rod tumble 40 at /{div}: {} wall cells, near-wall {}, unsettled {}, patches {}, 99% in {}; body size {bsize:.3}; {:.1} s",
        tally.cells,
        tally.near.cells,
        tally.slides.unsettled,
        tally.patches.count,
        tally.patches.cover99,
        start.elapsed().as_secs_f64()
    );
    // Patches: 26-neighbor cells of one key.
    let walled = || (0..labels.len()).filter(|&i| labels[i].wall.is_some());
    let at: HashMap<[i64; 3], usize> = walled().map(|i| (out.fine[i].ijk, i)).collect();
    let mut joined = Groups::apart(labels.len());
    for i in walled() {
        let own = key(&labels[i].wall.unwrap());
        for &j in around(out.fine[i].ijk, 1).filter_map(|n| at.get(&n)) {
            if key(&labels[j].wall.unwrap()) == own {
                joined.join(i, j);
            }
        }
    }
    let mut groups: Vec<_> = joined.members(walled()).into_values().collect();
    groups.sort_by_key(|g| std::cmp::Reverse(g.len()));
    let labeled: usize = groups.iter().map(Vec::len).sum();
    let mut sum = 0;
    let top: Vec<Vec<usize>> = groups
        .into_iter()
        .take_while(|g| {
            let short = (sum as f64) < 0.99 * labeled as f64;
            sum += g.len();
            short
        })
        .collect();
    let patch_of: HashMap<usize, usize> = (top.iter().enumerate())
        .flat_map(|(pi, g)| g.iter().map(move |&i| (i, pi)))
        .collect();
    let side = out.side;
    let r = out.radius;
    for (pi, g) in top.iter().enumerate() {
        let t0 = Instant::now();
        let w0 = labels[g[0]].wall.unwrap();
        let axis = match w0.kind {
            Kind::Face => {
                let ways: Vec<Vec3> = g
                    .iter()
                    .filter_map(|&i| graze_way(&carve, &body, &labels[i].wall.unwrap()))
                    .collect();
                mean_way(&ways)
            }
            _ => Vec3::ZERO,
        };
        let per = periods(&body, &w0);
        // Raw parameters, unwrapped, then scaled to [0, 1]² by their ranges.
        let mut ra: Vec<f64> = g
            .iter()
            .map(|&i| raw(&body, &labels[i].wall.unwrap(), axis).x)
            .collect();
        let mut rb: Vec<f64> = g
            .iter()
            .map(|&i| raw(&body, &labels[i].wall.unwrap(), axis).y)
            .collect();
        unwrap(&mut ra, per[0]);
        unwrap(&mut rb, per[1]);
        let (alo, ahi) = extent(ra.iter().copied());
        let (blo, bhi) = extent(rb.iter().copied());
        let norm = |a: f64, b: f64, per: &[Option<f64>; 2]| {
            // A fresh point's periodic parameter is brought to within half a period of the
            // patch's middle.
            let fix = |x: f64, p: Option<f64>, lo: f64, hi: f64| match p {
                Some(p) => {
                    let mid = 0.5 * (lo + hi);
                    x + p * ((mid - x) / p).round()
                }
                None => x,
            };
            let (a, b) = (fix(a, per[0], alo, ahi), fix(b, per[1], blo, bhi));
            Vec2::new(
                (a - alo) / (ahi - alo).max(f64::MIN_POSITIVE),
                (b - blo) / (bhi - blo).max(f64::MIN_POSITIVE),
            )
        };
        let samples: Vec<Sample> = g
            .iter()
            .enumerate()
            .map(|(k, &i)| Sample {
                ab: norm(ra[k], rb[k], &per),
                at: place(&carve, &labels[i].wall.unwrap()),
            })
            .collect();
        let off = g
            .iter()
            .map(|&i| place(&carve, &labels[i].wall.unwrap()).dist(labels[i].wall.unwrap().p))
            .fold(0.0, f64::max);
        // Cleanness: an affine map of each point's neighbors' parameters onto their places; its
        // normal's turn between neighbors (a fold flips it), a map of no area, and points near
        // in the parameters but far apart on the wall.
        let index: HashMap<usize, usize> = g.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let mut normals: Vec<Option<Vec3>> = vec![None; g.len()];
        let mut spacing = Vec::new();
        let mut nbrs: Vec<Vec<usize>> = vec![Vec::new(); g.len()];
        for (k, &i) in g.iter().enumerate() {
            nbrs[k] = around(out.fine[i].ijk, 1)
                .filter_map(|n| index.get(at.get(&n)?).copied())
                .filter(|&kj| kj != k)
                .collect();
            // Least squares Δplace ≈ A·Δab over the neighbors.
            let (mut m, mut bx) = ([[0.0f64; 2]; 2], [Vec3::ZERO; 2]);
            for &kj in &nbrs[k] {
                let da = samples[kj].ab - samples[k].ab;
                let dp = samples[kj].at - samples[k].at;
                spacing.push(da.norm());
                let d = [da.x, da.y];
                for x in 0..2 {
                    for y in 0..2 {
                        m[x][y] += d[x] * d[y];
                    }
                    bx[x] += dp * d[x];
                }
            }
            let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
            if nbrs[k].len() >= 3 && det.abs() > 0.0 {
                let c0 = (bx[0] * m[1][1] - bx[1] * m[0][1]) / det;
                let c1 = (bx[1] * m[0][0] - bx[0] * m[1][0]) / det;
                normals[k] = Some(c0.cross(c1));
            }
        }
        let (mut flips, mut pairs) = (0usize, 0usize);
        for k in 0..g.len() {
            for &kj in &nbrs[k] {
                if let (Some(a), Some(b)) = (normals[k], normals[kj]) {
                    pairs += 1;
                    if a.dot(b) < 0.0 {
                        flips += 1;
                    }
                }
            }
        }
        let flat = normals.iter().filter(|n| n.is_none()).count();
        spacing.sort_by(f64::total_cmp);
        let med = spacing.get(spacing.len() / 2).map_or(0.0, |x| *x);
        let mut overlaps = 0usize;
        if med > 0.0 {
            let grid = Grid::of(samples.iter().map(|s| s.ab), med);
            for (k, s) in samples.iter().enumerate() {
                overlaps += (grid.beside(s.ab))
                    .filter(|&kj| kj > k && (samples[kj].ab - s.ab).norm() < 0.5 * med)
                    .filter(|&kj| samples[kj].at.dist(s.at) > 3.0 * side)
                    .count();
            }
        }
        // More data: wall points slid from the middles of three of each cell's faces; and fresh
        // wall points, slid from each cell's far corner. Each kept where it lands in this patch's
        // key.
        let key0 = key(&w0);
        let mut fresh = Vec::new();
        let mut samples = samples;
        let offsets = [
            (Vec3::new(0.5, 0.0, 0.0), false),
            (Vec3::new(0.0, 0.5, 0.0), false),
            (Vec3::new(0.0, 0.0, 0.5), false),
            (Vec3::new(0.5, 0.5, 0.5), true),
        ];
        for &i in g {
            let cell = &out.fine[i];
            for &(o, is_fresh) in &offsets {
                let l = slide_at(&carve, cell, cell.center + o * side, r);
                if let Some(w) = l.wall
                    && key(&w) == key0
                {
                    let x = raw(&body, &w, axis);
                    let s = Sample {
                        ab: norm(x.x, x.y, &per),
                        at: place(&carve, &w),
                    };
                    if is_fresh {
                        fresh.push(s);
                    } else if (0.0..=1.0).contains(&s.ab.x) && (0.0..=1.0).contains(&s.ab.y) {
                        samples.push(s);
                    }
                }
            }
        }
        let outside = fresh
            .iter()
            .filter(|s| !(0.0..=1.0).contains(&s.ab.x) || !(0.0..=1.0).contains(&s.ab.y))
            .count();
        fresh.retain(|s| (0.0..=1.0).contains(&s.ab.x) && (0.0..=1.0).contains(&s.ab.y));
        println!(
            "patch {pi}: {:?} {:?} graze way {:.3?}, {} cells, {} data, ranges a [{alo:.6}, {ahi:.6}] b [{blo:.6}, {bhi:.6}]; places off slid points ≤ {off:.2e}",
            w0.kind,
            w0.part,
            axis,
            g.len(),
            samples.len()
        );
        if w0.kind == Kind::Face
            && let Part::Face(f) = w0.part
        {
            // How far each grazing wall point's instant is from a true graze: the share of the
            // point's speed through the body's frame along the face's normal, which is zero there.
            let s = &body.face(f).surface;
            let mut res: Vec<f64> = g
                .iter()
                .map(|&i| {
                    let w = labels[i].wall.unwrap();
                    let uv = s.project(w.foot);
                    let h = 1e-6;
                    let back = |t: f64| carve.motion.rate(t.clamp(0.0, 1.0)).0.inverse().point(w.p);
                    let v = back(w.tau + h) - back(w.tau - h);
                    (s.normal(uv.x, uv.y).dot(v) / v.norm()).abs()
                })
                .collect();
            res.sort_by(f64::total_cmp);
            println!(
                "   graze residual |n·v̂|: median {:.2e}, 99% {:.2e}, max {:.2e}",
                res[res.len() / 2],
                res[res.len() * 99 / 100],
                res[res.len() - 1]
            );
        }
        println!(
            "   clean: neighbor pairs {pairs}, normal flips {flips}, points without a map {flat}, overlaps {overlaps}; fresh {} (+{outside} outside the range)",
            fresh.len()
        );
        // Fits, refined through the span counts until each target is met or the net outgrows a
        // quarter of the data (a fail-safe: fewer than four points a control leave controls
        // free between them).
        let origin = samples[0].at;
        let targets = [1e-4, 1e-6, 1e-8];
        let mut met = [None; 3];
        let mut best = (f64::INFINITY, 0usize);
        let mut last_fit = None;
        for spans in [1usize, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128] {
            let n = spans + 3;
            if 4 * n * n > samples.len() {
                break;
            }
            let tf = Instant::now();
            let Some(f) = fit(&samples, n, origin) else {
                println!("   {n}x{n}: normal equations not positive");
                break;
            };
            let (dw, df) = (worst(&f, &samples), worst(&f, &fresh));
            println!(
                "   {n}x{n}: max off wall points {:.2e}, fresh {:.2e} (of body size {:.2e}, {:.2e}); {:.2} s",
                dw,
                df,
                dw / bsize,
                df / bsize,
                tf.elapsed().as_secs_f64()
            );
            if df.max(dw) < best.0 {
                best = (df.max(dw), n);
            }
            for (t, m) in targets.iter().zip(met.iter_mut()) {
                if m.is_none() && dw.max(df) < t * bsize {
                    *m = Some((n, df, t0.elapsed().as_secs_f64()));
                }
            }
            last_fit = Some(f);
            if met[2].is_some() {
                break;
            }
        }
        // The worst fresh point of the last fit, and the data point nearest it on the wall.
        if let Some(f) = &last_fit
            && let Some(wf) = fresh
                .iter()
                .max_by(|a, b| f.eval(a.ab).dist(a.at).total_cmp(&f.eval(b.ab).dist(b.at)))
        {
            let near = samples
                .iter()
                .map(|s| (s.at.dist(wf.at), s.ab))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .unwrap();
            println!(
                "   worst fresh at ({:.5}, {:.5}), off {:.2e}; nearest data {:.2e} away on the wall at ({:.5}, {:.5})",
                wf.ab.x,
                wf.ab.y,
                f.eval(wf.ab).dist(wf.at),
                near.0,
                near.1.x,
                near.1.y
            );
        }
        println!(
            "   targets 1e-4 {:?}, 1e-6 {:?}, 1e-8 {:?}; best {:.2e} at {}; patch time {:.1} s",
            met[0],
            met[1],
            met[2],
            best.0 / bsize,
            best.1,
            t0.elapsed().as_secs_f64()
        );
    }
    // Boundaries between neighboring patches of the 99%: located along the line between two
    // neighboring cells' wall points by halving on the label's key; repeated from start points
    // moved along that line.
    let mut pairs: Vec<(usize, usize, f64)> = Vec::new();
    for (&i, &pi) in &patch_of {
        for &j in around(out.fine[i].ijk, 1).filter_map(|n| at.get(&n)) {
            if patch_of.get(&j).is_some_and(|&pj| pj > pi) {
                let [wi, wj] = [i, j].map(|k| labels[k].wall.unwrap());
                pairs.push((i, j, (wi.tau - wj.tau).abs()));
            }
        }
    }
    // Normals of the wall at a wall point: from the body's normal at the foot for a face, carried
    // out; else none.
    let normal = |w: &WallPoint| -> Option<Vec3> {
        let Part::Face(fid) = w.part else { return None };
        let s = &body.face(fid).surface;
        let uv = s.project(w.foot);
        Some(carve.motion.rate(w.tau).0.vector(s.normal(uv.x, uv.y)))
    };
    let mut kinds: Vec<(f64, usize, usize, f64)> = pairs
        .iter()
        .filter_map(|&(i, j, dt)| {
            // Two caps meet only at the body's own edges at one instant: not a crease of the
            // sweep's making.
            let (wi, wj) = (labels[i].wall.unwrap(), labels[j].wall.unwrap());
            if matches!(wi.kind, Kind::Cap(_)) && matches!(wj.kind, Kind::Cap(_)) {
                return None;
            }
            let (a, b) = (normal(&wi)?, normal(&wj)?);
            Some((a.dot(b).abs().min(1.0).acos(), i, j, dt))
        })
        .collect();
    kinds.sort_by(|x, y| x.0.total_cmp(&y.0));
    println!(
        "boundary pairs {} (with face normals on both sides {})",
        pairs.len(),
        kinds.len()
    );
    type Pick = (f64, usize, usize, f64);
    let picks: Vec<(&str, Pick)> = [("tangent", kinds.first()), ("sharp", kinds.last())]
        .into_iter()
        .filter_map(|(n, k)| k.map(|k| (n, *k)))
        .collect();
    for (name, (angle, i, j, dt)) in picks {
        let (wi, wj) = (labels[i].wall.unwrap(), labels[j].wall.unwrap());
        let (ka, kb) = (key(&wi), key(&wj));
        let (p1, p2) = (wi.p, wj.p);
        let dir = (p2 - p1) / p1.dist(p2);
        let mut found = Vec::new();
        let mut nones = 0;
        for step in 0..5 {
            let e = side * 0.1 * step as f64;
            let (a0, b0) = (p1 - dir * e, p2 + dir * e);
            let (mut lo, mut hi) = (0.0f64, 1.0f64);
            let mut last = None;
            for _ in 0..60 {
                if (hi - lo) * a0.dist(b0) <= 0.25 * tol::LINEAR {
                    break;
                }
                let m = 0.5 * (lo + hi);
                let l = slide_at(&carve, &out.fine[i], a0 + (b0 - a0) * m, r);
                match l.wall {
                    Some(w) if key(&w) == ka => {
                        lo = m;
                        last = Some(w.p);
                    }
                    Some(w) if key(&w) == kb => hi = m,
                    _ => {
                        nones += 1;
                        hi = m;
                    }
                }
            }
            if let Some(p) = last {
                found.push(p);
            }
        }
        let spread = found
            .iter()
            .flat_map(|a| found.iter().map(move |b| a.dist(*b)))
            .fold(0.0, f64::max);
        println!(
            "boundary {name}: {ka:?} | {kb:?}, normals {:.4} rad apart, instants {dt:.4} apart; {} of 5 found, spread {spread:.2e} ({:.2e} of the cell side), unlabeled reads {nones}",
            angle,
            found.len(),
            spread / side
        );
    }
}
