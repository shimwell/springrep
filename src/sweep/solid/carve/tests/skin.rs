//! Measures the "stiff skin": the carve's wall laid out by its own shape. Creases are found from
//! the wall's normals, smooth regions are the cells joined across no crease, each region is cut
//! into charts that are graphs over a plane, and each chart's height over its plane is fitted by
//! a tensor-product cubic B-spline by least squares with a thin-plate fairness term (Dierckx,
//! "Curve and Surface Fitting with Splines", 1993, ch. 9–10).

use std::time::Instant;

use super::{
    super::{Carve, Fine, Kind, Label, Part, WallPoint},
    around, cored_thread, div, extent,
    fitted::{Band, Grid, basis, products},
    groups::Groups,
    slotted_rod,
    tally::key,
    tumble, wavy_bar,
};
use crate::{
    hash::HashMap,
    math::{Point3, Vec2, Vec3},
    sweep::Motion,
    tol,
    topo::Brep,
};

/// Charts keep every member's normal within this angle of the chart's mean normal: `cos α = 1/2`,
/// so a step along the wall shrinks by at most half in the chart's plane, and the height's slope
/// is at most `tan α = √3`. Any angle under 90° keeps the projection locally one to one; this one
/// bounds how much the projection may squeeze the data, which the fold check below reads.
const COS_ALPHA: f64 = 0.5;

/// The crease rule's factor over the local curvature bound: NOT derived (see [`creased`]).
const CREASE_FACTOR: f64 = 2.0;

/// The most rounds the crease rule is iterated: a fail-safe; a rule still changing then is
/// reported so.
const CREASE_ROUNDS: usize = 32;

/// The stiffnesses swept, as shares of the weight that makes bending at the scale of one cell
/// cost as much as the data there (see [`fit`]); reporting values.
const STIFFNESS: [f64; 4] = [1e-12, 1e-9, 1e-6, 1e-3];

/// The most unknowns a chart's fit takes: a fail-safe on time; a chart that would need more is
/// reported at the finest net under it.
const MAX_UNKNOWNS: usize = 40_000;

/// A wall point's instant: a cap's is the end of the motion it stands at, which the slide finds
/// only to within its tolerance.
fn instant(carve: &Carve, w: &WallPoint) -> f64 {
    match w.kind {
        Kind::Cap(false) => carve.span.0,
        Kind::Cap(true) => carve.span.1,
        _ => w.tau,
    }
}

fn place(carve: &Carve, w: &WallPoint) -> Point3 {
    carve.motion.rate(instant(carve, w)).0.point(w.foot)
}

fn slide_at(carve: &Carve, cell: &Fine, p: Point3, r: f64) -> Label {
    let f = Fine {
        level: cell.level,
        ijk: cell.ijk,
        center: p,
        runs: cell.runs.clone(),
    };
    carve.label(&f, r)
}

fn unit(v: Vec3) -> Option<Vec3> {
    let n = v.norm();
    (n > 0.0).then(|| v / n)
}

/// A face's outward normal at a body point.
fn face_normal(body: &Brep, f: crate::topo::FaceId, at: Point3) -> Vec3 {
    let face = body.face(f);
    let uv = face.surface.project(at);
    let n = face.surface.normal(uv.x, uv.y);
    if face.reversed { -n } else { n }
}

/// The wall's outward normal at a wall point, in the world. A face's contact, grazing or capping,
/// makes the wall tangent to the face there: the face's normal, carried out. An edge's sweep
/// `S(s, τ) = M(τ)·e(s)` has the normal `M·(e′ × v)`, `v` the wall point's velocity through the
/// body's frame (central differences in `τ`, the step `ε^{1/3}` that balances their truncation and
/// rounding), turned to the side of the faces that meet at the edge. A cap's edge, the body's own
/// edge at an end of the motion, has no one normal: none.
pub(super) fn wall_normal(carve: &Carve, body: &Brep, w: &WallPoint) -> Option<Vec3> {
    let pose = carve.motion.rate(instant(carve, w)).0;
    match (w.kind, w.part) {
        (_, Part::Face(f)) => unit(pose.vector(face_normal(body, f, w.foot))),
        (Kind::Edge, Part::Edge(e)) => {
            let edge = body.edge(e);
            let c = edge.curve.as_ref()?;
            let (t0, t1) = (
                edge.range.0.min(edge.range.1),
                edge.range.0.max(edge.range.1),
            );
            let (_, tan) = c.d1(c.project(w.foot, t0, t1));
            let h = f64::EPSILON.cbrt();
            let x = place(carve, w);
            let back = |t: f64| carve.motion.rate(t.clamp(0.0, 1.0)).0.inverse().point(x);
            let v = back(w.tau + h) - back(w.tau - h);
            let m = unit(tan.cross(v))?;
            let side = carve
                .parts
                .near_parts(w.foot, tol::LINEAR)
                .iter()
                .filter_map(|p| match p.0 {
                    Part::Face(f) => Some(face_normal(body, f, w.foot)),
                    Part::Edge(_) => None,
                })
                .fold(Vec3::ZERO, |a, b| a + b);
            let m = if m.dot(side) < 0.0 { -m } else { m };
            unit(pose.vector(m))
        }
        _ => None,
    }
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    // atan2 of the cross and dot keeps small angles exact.
    a.cross(b).norm().atan2(a.dot(b))
}

/// A wall sample: its place on the wall and the wall's normal there.
#[derive(Clone, Copy)]
struct Pt {
    x: Point3,
    n: Vec3,
    src: (Kind, Part),
}

/// Whether two samples `d` apart, whose normals are `θ` apart, lie across a crease: a smooth wall
/// whose curvature is bounded by `κ` turns its normal by at most `κ·d` over `d`; `κ` is read
/// locally as the larger of the two cells' median turn per length over their neighbors (a
/// median, so a crease along a cell's side, which takes fewer than half its neighbors, does not
/// set it). A pair is creased where its turn exceeds [`CREASE_FACTOR`] times that bound, plus the
/// angle the linear tolerance subtends over a cell side, under which normals are not told apart.
/// The factor is not derived: the median turn over a cell's neighbors is the turn along their
/// directions, which on a cylinder is `cos φ/R` and has a median of about `0.7/R` over even
/// directions, so a factor over `√2` keeps a cylinder's pairs smooth; 2 is a margin over that.
fn creased(theta: f64, d: f64, kappa: f64, floor: f64) -> bool {
    theta > CREASE_FACTOR * kappa * d + floor
}

/// [`basis`] with its derivatives in `x`.
fn ders(spans: usize, x: f64) -> (usize, [[f64; 4]; 3]) {
    let (first, [values, slopes, bends, _]) = basis(spans, x);
    let by = spans as f64;
    let out = [values, slopes.map(|d| d * by), bends.map(|d| d * (by * by))];
    (first, out)
}

/// The Gram matrices `∫ B_a^{(k)} B_b^{(k)} dx` over `[0, len]`, `k = 0, 1, 2`, of the basis of
/// `spans` spans: four-point Gauss–Legendre on each span, exact for these sixth-degree products.
fn grams(spans: usize, len: f64) -> [Vec<[f64; 7]>; 3] {
    let n = spans + 3;
    let mut g = [vec![[0.0; 7]; n], vec![[0.0; 7]; n], vec![[0.0; 7]; n]];
    let (a, b) = (
        (3.0 - 2.0 * (6.0f64 / 5.0).sqrt()) / 7.0,
        (3.0 + 2.0 * (6.0f64 / 5.0).sqrt()) / 7.0,
    );
    let nodes = [
        (-b.sqrt(), (18.0 - 30f64.sqrt()) / 36.0),
        (-a.sqrt(), (18.0 + 30f64.sqrt()) / 36.0),
        (a.sqrt(), (18.0 + 30f64.sqrt()) / 36.0),
        (b.sqrt(), (18.0 - 30f64.sqrt()) / 36.0),
    ];
    for s in 0..spans {
        for &(xi, w) in &nodes {
            let x = (s as f64 + 0.5 + 0.5 * xi) / spans as f64;
            let (k0, d) = ders(spans, x);
            // dx = len/spans · dt/2 per node weight; derivatives in physical length.
            let wx = w * 0.5 * len / spans as f64;
            for (o, gk) in g.iter_mut().enumerate() {
                let scale = len.powi(-(o as i32));
                for i in 0..4 {
                    for j in 0..4 {
                        if k0 + j >= k0 + i {
                            gk[k0 + i][j - i + 3] += wx * d[o][i] * d[o][j] * scale * scale;
                        }
                    }
                }
            }
        }
    }
    // Symmetric: fill the lower half.
    for gk in g.iter_mut() {
        for i in 0..n {
            for off in 1..=3usize {
                if i >= off {
                    gk[i][3 - off] = gk[i - off][3 + off];
                }
            }
        }
    }
    g
}

/// A chart's rectangle `[0, long[0]] × [0, long[1]]`, cut into so many even spans each way.
#[derive(Clone, Copy)]
struct Net {
    long: [f64; 2],
    spans: [usize; 2],
}

impl Net {
    /// How many basis functions there are each way.
    fn counts(&self) -> [usize; 2] {
        self.spans.map(|n| n + 3)
    }

    /// The controls that count at `(u, v)`, and by how much each.
    fn own(&self, u: f64, v: f64) -> [(usize, f64); 16] {
        let (i, a) = basis(self.spans[0], u / self.long[0]);
        let (j, b) = basis(self.spans[1], v / self.long[1]);
        products((i, &a[0]), (j, &b[0]), self.counts()[1])
    }
}

/// A fitted height over a chart's rectangle.
struct Height {
    net: Net,
    controls: Vec<f64>,
}

impl Height {
    fn eval(&self, u: f64, v: f64) -> f64 {
        (self.net.own(u, v).iter())
            .map(|&(k, w)| self.controls[k] * w)
            .sum()
    }

    /// How far it is off each of `points` in turn.
    fn off<'a>(&'a self, points: &'a [(f64, f64, f64)]) -> impl Iterator<Item = f64> + 'a {
        points.iter().map(|&(u, v, w)| (self.eval(u, v) - w).abs())
    }
}

/// The least-squares fit of heights `w` at `(u, v)` over the rectangle of `net`,
/// minimizing `Σ (h(u, v) − w)² + λ·∫∫ (h_uu² + 2h_uv² + h_vv²)` with `λ = s·N·side⁴/A`: at
/// `s = 1` a wrinkle of one cell's size costs in bending what it would in misses at the data's
/// density `N/A`. The normal equations are banded and solved by Cholesky's factors in the band.
fn fit(data: &[(f64, f64, f64)], net: Net, s: f64, side: f64) -> Option<Height> {
    let ([nu, nv], [su, sv], [lu, lv]) = (net.counts(), net.spans, net.long);
    let mut normal = Band::zero(nu * nv, 3 * nv + 3);
    let mut rhs = vec![0.0f64; nu * nv];
    for &(u, v, h) in data {
        let own = net.own(u, v);
        normal.add_squares(&own);
        for (k, w) in own {
            rhs[k] += h * w;
        }
    }
    let lambda = s * data.len() as f64 * side.powi(4) / (lu * lv);
    let (gu, gv) = (grams(su, lu), grams(sv, lv));
    // `i` and `j` count along the unknowns and three matrices of each.
    #[allow(clippy::needless_range_loop)]
    for i in 0..nu {
        for k in i.saturating_sub(3)..=(i + 3).min(nu - 1) {
            let du = k + 3 - i;
            #[allow(clippy::needless_range_loop)]
            for j in 0..nv {
                for l in j.saturating_sub(3)..=(j + 3).min(nv - 1) {
                    let dv = l + 3 - j;
                    let (r, c) = (i * nv + j, k * nv + l);
                    if c > r {
                        continue;
                    }
                    let e = gu[2][i][du] * gv[0][j][dv]
                        + 2.0 * gu[1][i][du] * gv[1][j][dv]
                        + gu[0][i][du] * gv[2][j][dv];
                    normal.add(r, c, lambda * e);
                }
            }
        }
    }
    let controls = normal.solve(rhs)?;
    Some(Height { net, controls })
}

/// A chart's frame: origin, the two in-plane axes and the mean normal; and its rectangle.
struct Frame2 {
    o: Point3,
    e1: Vec3,
    e2: Vec3,
    m: Vec3,
    long: [f64; 2],
}

impl Frame2 {
    /// The frame of the axes `e1`, `e2` and `m` whose rectangle, no side of it under `side`, just
    /// holds `points`.
    fn holding([e1, e2, m]: [Vec3; 3], points: &[&Point3], side: f64) -> Frame2 {
        let o = *points[0];
        let [u, v] = [e1, e2].map(|e| extent(points.iter().map(|x| (**x - o).dot(e))));
        Frame2 {
            o: o + e1 * u.0 + e2 * v.0,
            e1,
            e2,
            m,
            long: [u, v].map(|(least, most)| (most - least).max(side)),
        }
    }

    /// Its rectangle cut into spans no longer than `most`.
    fn net(&self, most: f64) -> Net {
        Net {
            long: self.long,
            spans: self.long.map(|l| ((l / most).ceil() as usize).max(1)),
        }
    }
    fn uvw(&self, x: Point3) -> (f64, f64, f64) {
        let d = x - self.o;
        (d.dot(self.e1), d.dot(self.e2), d.dot(self.m))
    }
}

/// Components of `0..n` joined by `edges`, largest first.
fn components(
    n: usize,
    keep: &[bool],
    edges: impl Iterator<Item = (usize, usize)>,
) -> Vec<Vec<usize>> {
    let mut joined = Groups::apart(n);
    edges.for_each(|(i, j)| joined.join(i, j));
    let kept = (0..n).filter(|&i| keep[i]);
    let mut g: Vec<Vec<usize>> = joined.members(kept).into_values().collect();
    g.sort_by_key(|c| std::cmp::Reverse(c.len()));
    g
}

fn sizes_line(g: &[Vec<usize>]) -> String {
    let total: usize = g.iter().map(Vec::len).sum();
    let mut sum = 0;
    let c99 = g
        .iter()
        .take_while(|c| {
            let short = (sum as f64) < 0.99 * total as f64;
            sum += c.len();
            short
        })
        .count();
    let top: Vec<usize> = g.iter().take(12).map(Vec::len).collect();
    format!(
        "{} (singletons {}, 99% in {}), largest {:?}",
        g.len(),
        g.iter().filter(|c| c.len() == 1).count(),
        c99,
        top
    )
}

fn measure_skin(name: &str, body: &Brep, motion: &Motion, div: f64) {
    let carve = Carve::new(body, motion).unwrap();
    let start = Instant::now();
    let out = carve.carve(carve.size / div);
    let (tally, labels) = carve.tally(&out);
    let (side, r) = (out.side, out.radius);
    let bsize = 2.0 * carve.rho;
    println!(
        "{name} at /{div}: {} wall cells, near-wall {}, label patches {} (99% in {}); side {side:.3e}, body size {bsize:.3}; carve+labels {:.1} s",
        tally.cells,
        tally.near.cells,
        tally.patches.count,
        tally.patches.cover99,
        start.elapsed().as_secs_f64()
    );
    // Samples: each labeled cell's wall point and normal.
    let n = labels.len();
    let pts: Vec<Option<Pt>> = labels
        .iter()
        .map(|l| {
            let w = l.wall?;
            Some(Pt {
                x: place(&carve, &w),
                n: wall_normal(&carve, body, &w)?,
                src: (w.kind, w.part),
            })
        })
        .collect();
    let labeled = labels.iter().filter(|l| l.wall.is_some()).count();
    let has_normal = || (0..n).filter(|&i| pts[i].is_some());
    let with_n = has_normal().count();
    // The normals' side, checked against the slide: a center inside the swept solid slid out.
    let (mut agree, mut asked) = (0, 0);
    for (i, l) in labels.iter().enumerate() {
        if let (Some(p), Some(w)) = (pts[i], l.wall)
            && l.top.abs() > 0.25 * side
        {
            asked += 1;
            if (p.n.dot(w.p - out.fine[i].center) > 0.0) == (l.top > 0.0) {
                agree += 1;
            }
        }
    }
    println!(
        "   labeled {labeled}, with a normal {with_n}; normal sides agreeing with the slide {agree} of {asked}"
    );
    let at: HashMap<[i64; 3], usize> = has_normal().map(|i| (out.fine[i].ijk, i)).collect();
    let mut nbrs = vec![Vec::new(); n];
    for i in has_normal() {
        let near = around(out.fine[i].ijk, 1).filter_map(|n| at.get(&n).copied());
        nbrs[i].extend(near.filter(|&j| j != i));
    }
    let turn = |i: usize, j: usize| -> (f64, f64) {
        let (a, b) = (pts[i].unwrap(), pts[j].unwrap());
        (angle(a.n, b.n), a.x.dist(b.x))
    };
    let floor = tol::LINEAR / side;
    let pairs: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| {
            nbrs[i]
                .iter()
                .filter(move |&&j| j > i)
                .map(move |&j| (i, j))
        })
        .collect();
    let mut inc: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (k, &(i, j)) in pairs.iter().enumerate() {
        inc[i].push(k);
        inc[j].push(k);
    }
    let turns: Vec<_> = pairs.iter().map(|&(i, j)| turn(i, j)).collect();
    // The rule, iterated: each cell's curvature bound is the median turn per length over its pairs
    // not yet creased, and pairs are judged again, until nothing changes. A cell along a crease
    // whose first median the crease set loses its across pairs one round at a time.
    let rule = |factor: f64| -> (Vec<bool>, Vec<f64>, usize) {
        let mut cr = vec![false; pairs.len()];
        let mut kappa = vec![0.0; n];
        for round in 1..=CREASE_ROUNDS {
            for i in 0..n {
                let mut k: Vec<f64> = inc[i]
                    .iter()
                    .filter(|&&p| !cr[p] && turns[p].1 > 0.0)
                    .map(|&p| turns[p].0 / turns[p].1)
                    .collect();
                k.sort_by(f64::total_cmp);
                kappa[i] = k.get(k.len() / 2).copied().unwrap_or(0.0);
            }
            let next: Vec<bool> = pairs
                .iter()
                .zip(&turns)
                .map(|(&(i, j), &(t, d))| t > factor * kappa[i].max(kappa[j]) * d + floor)
                .collect();
            if next == cr {
                return (cr, kappa, round);
            }
            cr = next;
        }
        (cr, kappa, CREASE_ROUNDS + 1)
    };
    let (is_crease, kappa, rounds) = rule(CREASE_FACTOR);
    let keep: Vec<bool> = pts.iter().map(Option::is_some).collect();
    let regions = components(
        n,
        &keep,
        pairs.iter().zip(&is_crease).filter(|x| !*x.1).map(|x| *x.0),
    );
    let label_patches = components(
        n,
        &keep,
        pairs
            .iter()
            .copied()
            .filter(|&(i, j)| key(&labels[i].wall.unwrap()) == key(&labels[j].wall.unwrap())),
    );
    let cf = is_crease.iter().filter(|&&c| c).count();
    println!(
        "   pairs {}, creased by the rule ({rounds} rounds) {} ({:.2}%); regions {}",
        pairs.len(),
        cf,
        100.0 * cf as f64 / pairs.len() as f64,
        sizes_line(&regions)
    );
    println!(
        "   label patches (normal cells, 26-neighbors of one key) {}",
        sizes_line(&label_patches)
    );
    // Tangent joins: pairs of different keys left uncreased; and creases inside one key.
    let tangent = pairs
        .iter()
        .zip(&is_crease)
        .filter(|((i, j), c)| {
            !**c && key(&labels[*i].wall.unwrap()) != key(&labels[*j].wall.unwrap())
        })
        .count();
    let inside = pairs
        .iter()
        .zip(&is_crease)
        .filter(|((i, j), c)| {
            **c && key(&labels[*i].wall.unwrap()) == key(&labels[*j].wall.unwrap())
        })
        .count();
    println!("   pairs of two keys left smooth {tangent}; creased pairs within one key {inside}");
    for deg in [10.0f64, 30.0, 60.0] {
        let lim = deg.to_radians();
        let cr: Vec<bool> = pairs.iter().map(|&(i, j)| turn(i, j).0 > lim).collect();
        let reg = components(
            n,
            &keep,
            pairs.iter().zip(&cr).filter(|x| !*x.1).map(|x| *x.0),
        );
        println!(
            "   bin {deg}°: creased {:.2}%, regions {}",
            100.0 * cr.iter().filter(|&&c| c).count() as f64 / pairs.len() as f64,
            sizes_line(&reg)
        );
    }
    for f in [1.5f64, 4.0] {
        let cr = rule(f).0;
        let reg = components(
            n,
            &keep,
            pairs.iter().zip(&cr).filter(|x| !*x.1).map(|x| *x.0),
        );
        println!(
            "   factor {f}: creased {:.2}%, regions {}",
            100.0 * cr.iter().filter(|&&c| c).count() as f64 / pairs.len() as f64,
            sizes_line(&reg)
        );
    }
    // Each cell's neighbors over smooth pairs, and those across a crease.
    let [mut smooth, mut across] = [(); 2].map(|()| vec![Vec::<usize>::new(); n]);
    for (&(i, j), &c) in pairs.iter().zip(&is_crease) {
        let beside = if c { &mut across } else { &mut smooth };
        beside[i].push(j);
        beside[j].push(i);
    }
    let near_crease: Vec<bool> = across.iter().map(|own| !own.is_empty()).collect();
    // Extra data and fresh points for every cell with a normal: slid from the middles of three of
    // its faces, and from a point inside it; each kept where its normal turns from the cell's own
    // by no more than a smooth wall allows (the crease rule).
    let t_slide = Instant::now();
    let offsets = [
        Vec3::new(0.5, 0.0, 0.0),
        Vec3::new(0.0, 0.5, 0.0),
        Vec3::new(0.0, 0.0, 0.5),
        Vec3::new(0.3, -0.2, 0.35),
    ];
    let slide_all = |cells: &[usize], carve: &Carve| -> HashMap<usize, [Option<Pt>; 4]> {
        cells
            .iter()
            .map(|&i| {
                let own = pts[i].unwrap();
                let mut got = [None; 4];
                for (o, slot) in offsets.iter().zip(got.iter_mut()) {
                    let l = slide_at(carve, &out.fine[i], out.fine[i].center + *o * side, r);
                    if let Some(w) = l.wall
                        && let Some(nn) = wall_normal(carve, body, &w)
                    {
                        let x = place(carve, &w);
                        let (t, d) = (angle(own.n, nn), own.x.dist(x));
                        if !creased(t, d, kappa[i], floor) {
                            *slot = Some(Pt {
                                x,
                                n: nn,
                                src: (w.kind, w.part),
                            });
                        }
                    }
                }
                (i, got)
            })
            .collect()
    };
    let all: Vec<usize> = (0..n).filter(|&i| pts[i].is_some()).collect();
    let extra = slide_all(&all, &carve);
    let kept = extra
        .values()
        .map(|g| g.iter().filter(|x| x.is_some()).count())
        .sum::<usize>();
    println!(
        "   extra slides kept {kept} of {}; {:.1} s",
        4 * all.len(),
        t_slide.elapsed().as_secs_f64()
    );
    // Charts twice: across tangent joins (the smooth regions as they are), and cut also where
    // the label's key changes, so that no chart holds a join of two sources.
    for by_key in [false, true] {
        println!(
            "   charts {}:",
            if by_key {
                "within one key"
            } else {
                "across tangent joins"
            }
        );
        let same = |i: usize, j: usize| {
            !by_key || key(&labels[i].wall.unwrap()) == key(&labels[j].wall.unwrap())
        };
        // Charts: grown breadth first from a seed over smooth pairs while each new member's normal
        // lies within α of the running mean and no member lies across a crease from it; members
        // outside α of the final mean go back.
        let mut chart_of: Vec<Option<usize>> = vec![None; n];
        let mut charts: Vec<Vec<usize>> = Vec::new();
        let mut charts_per_region = Vec::new();
        for reg in &regions {
            let before = charts.len();
            // Members sent back are seeded again: loop until the region is all in charts.
            while let Some(&seed) = reg.iter().find(|&&i| chart_of[i].is_none()) {
                let id = charts.len();
                let mut members = vec![seed];
                let mut sum = pts[seed].unwrap().n;
                chart_of[seed] = Some(id);
                let mut k = 0;
                while k < members.len() {
                    let i = members[k];
                    k += 1;
                    for &j in &smooth[i] {
                        if chart_of[j].is_none()
                            && pts[j].unwrap().n.dot(sum / sum.norm()) >= COS_ALPHA
                            && across[j].iter().all(|&x| chart_of[x] != Some(id))
                            && same(seed, j)
                        {
                            chart_of[j] = Some(id);
                            sum += pts[j].unwrap().n;
                            members.push(j);
                        }
                    }
                }
                let m = sum / sum.norm();
                let (keep_m, back): (Vec<usize>, Vec<usize>) = members
                    .iter()
                    .partition(|&&i| pts[i].unwrap().n.dot(m) >= COS_ALPHA);
                let keep_m = if keep_m.is_empty() {
                    vec![seed]
                } else {
                    keep_m
                };
                for i in back {
                    if i != seed || keep_m[0] != seed {
                        chart_of[i] = None;
                    }
                }
                for &i in &keep_m {
                    chart_of[i] = Some(id);
                }
                charts.push(keep_m);
            }
            charts_per_region.push(charts.len() - before);
        }
        println!(
            "   charts {}; per region (largest regions first) {:?}",
            charts.len(),
            &charts_per_region[..charts_per_region.len().min(12)]
        );
        // Fits.
        let targets = [1e-4, 1e-6, 1e-8];
        let mut covered = [0usize; 3];
        let mut fittable_cells = 0usize;
        let mut folds_total = 0usize;
        let mut fail_where = [0usize; 7]; // near a crease, chart border, key change, crossing, sliding, cap, other
        let mut fail_pts = 0usize;
        let mut tiny = (0usize, 0usize);
        let mut stiff_report: Vec<String> = Vec::new();
        let mut chosen_for_ceiling: Option<(usize, f64, usize, usize, f64)> = None;
        let mut chart_lines = Vec::new();
        let mut ring_sizes = 0usize;
        for (ci, core) in charts.iter().enumerate() {
            let tc = Instant::now();
            let msum = core.iter().fold(Vec3::ZERO, |a, &i| a + pts[i].unwrap().n);
            let m = msum / msum.norm();
            // The ring: smooth neighbors of the core in other charts whose normals stay within α.
            let mut ring: Vec<usize> = Vec::new();
            for &i in core {
                for &j in &smooth[i] {
                    if chart_of[j] != Some(ci)
                        && !ring.contains(&j)
                        && pts[j].unwrap().n.dot(m) >= COS_ALPHA
                        && across[j].iter().all(|&x| chart_of[x] != Some(ci))
                        && same(core[0], j)
                    {
                        ring.push(j);
                    }
                }
            }
            ring_sizes += ring.len();
            let gather = |cells: &[usize], fresh: bool| -> Vec<Point3> {
                let mut v = Vec::new();
                for &i in cells {
                    let g = &extra[&i];
                    let src = pts[core[0]].unwrap().src;
                    let fits = |p: &Pt| p.n.dot(m) >= COS_ALPHA && (!by_key || p.src == src);
                    if fresh {
                        if let Some(p) = g[3]
                            && fits(&p)
                        {
                            v.push(p.x);
                        }
                    } else {
                        v.push(pts[i].unwrap().x);
                        for p in g[..3].iter().flatten() {
                            if fits(p) {
                                v.push(p.x);
                            }
                        }
                    }
                }
                v
            };
            let cells: Vec<usize> = core.iter().chain(&ring).copied().collect();
            let data_x = gather(&cells, false);
            let fresh_x = gather(core, true);
            if data_x.len() < 16 || fresh_x.is_empty() {
                tiny.0 += 1;
                tiny.1 += core.len();
                continue;
            }
            fittable_cells += core.len();
            // The frame: in-plane axes along the projected data's principal directions.
            let o = data_x[0];
            let a0 = if m.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
            let mut e1 = unit(a0 - m * a0.dot(m)).unwrap();
            let mut e2 = m.cross(e1);
            let (mut sxx, mut sxy, mut syy, mut mx, mut my) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for x in &data_x {
                let d = *x - o;
                let (u, v) = (d.dot(e1), d.dot(e2));
                mx += u;
                my += v;
                sxx += u * u;
                sxy += u * v;
                syy += v * v;
            }
            let nd = data_x.len() as f64;
            let (mx, my) = (mx / nd, my / nd);
            let (sxx, sxy, syy) = (sxx / nd - mx * mx, sxy / nd - mx * my, syy / nd - my * my);
            let phi = 0.5 * (2.0 * sxy).atan2(sxx - syy);
            let (sin, cos) = phi.sin_cos();
            (e1, e2) = (e1 * cos + e2 * sin, e2 * cos - e1 * sin);
            let points: Vec<&Point3> = data_x.iter().chain(&fresh_x).collect();
            let mut fr = Frame2::holding([e1, e2, m], &points, side);
            // The shorter side runs along v, so the band is narrow.
            if fr.long[1] > fr.long[0] {
                std::mem::swap(&mut fr.e1, &mut fr.e2);
                fr.m = -fr.m;
                fr.long.swap(0, 1);
                fr.e1 = -fr.e1;
                // (e1, e2, m) stays right-handed: (e2, e1, −m) with e1 turned: (−e2? ) — only the
                // coordinates matter here, not the handedness.
            }
            let data: Vec<(f64, f64, f64)> = data_x.iter().map(|x| fr.uvw(*x)).collect();
            let fresh: Vec<(f64, f64, f64)> = fresh_x.iter().map(|x| fr.uvw(*x)).collect();
            // One to one: pairs nearer than half a cell side in the plane yet more than a side apart
            // on the wall. Within α a graph's step of `δ` in the plane is at most `δ/cos α = 2δ` on
            // the wall, so such a pair is two sheets over one place.
            let near = 0.5 * side;
            let flat = |d: &(f64, f64, f64)| Vec2::new(d.0, d.1);
            let grid = Grid::of(data.iter().map(flat), near);
            let mut folds = 0;
            for (k, d) in data.iter().enumerate() {
                folds += (grid.beside(flat(d)))
                    .filter(|&kj| kj > k && flat(&data[kj]).dist(flat(d)) < near)
                    .filter(|&kj| data_x[kj].dist(data_x[k]) > side)
                    .count();
            }
            folds_total += folds;
            let dev = |h: &Height, set: &[(f64, f64, f64)]| -> (f64, f64) {
                let (mut mx, mut ss) = (0.0f64, 0.0);
                for e in h.off(set) {
                    mx = mx.max(e);
                    ss += e * e;
                }
                (mx, (ss / set.len() as f64).sqrt())
            };
            // Refine: knot spacing halves from the rectangle's long side down to one cell side;
            // at each net every stiffness of the sweep is fitted. A target is met at the coarsest
            // net where some stiffness meets it, and there the stiffness chosen is the largest
            // that does.
            let mut met: [Option<(usize, usize, f64)>; 3] = [None; 3];
            let mut best: Option<(f64, f64, usize, usize, f64)> = None;
            let mut by_net: Vec<(usize, usize, Vec<Option<f64>>)> = Vec::new();
            let mut spacing = fr.long[0];
            while spacing >= side {
                let net = fr.net(spacing);
                let [su, sv] = net.spans;
                if (su + 3) * (sv + 3) > MAX_UNKNOWNS {
                    break;
                }
                let mut row = Vec::new();
                for &st in &STIFFNESS {
                    let Some(h) = fit(&data, net, st, side) else {
                        row.push(None);
                        continue;
                    };
                    let (fm, frms) = dev(&h, &fresh);
                    row.push(Some(fm));
                    if best.is_none_or(|b| fm < b.0) {
                        best = Some((fm, frms, su, sv, st));
                    }
                }
                for (t, slot) in targets.iter().zip(met.iter_mut()) {
                    if slot.is_none() {
                        let ok = STIFFNESS
                            .iter()
                            .zip(&row)
                            .filter(|x| x.1.is_some_and(|f| f <= t * bsize))
                            .map(|x| *x.0)
                            .next_back();
                        if let Some(st) = ok {
                            *slot = Some((su, sv, st));
                        }
                    }
                }
                by_net.push((su, sv, row));
                if met[2].is_some() {
                    break;
                }
                spacing *= 0.5;
            }
            let Some((bm, brms, bsu, bsv, bst)) = best else {
                tiny.0 += 1;
                continue;
            };
            for (t, c) in met.iter().zip(covered.iter_mut()) {
                if t.is_some() {
                    *c += core.len();
                }
            }
            if core.len() >= 200 {
                let row = &by_net.iter().find(|x| x.0 == bsu && x.1 == bsv).unwrap().2;
                let sline: String = STIFFNESS
                    .iter()
                    .zip(row)
                    .map(|(st, f)| match f {
                        Some(f) => format!(" s={st:.0e}:{:.1e}", f / bsize),
                        None => format!(" s={st:.0e}:fail"),
                    })
                    .collect();
                stiff_report.push(format!(
                    "chart {ci} ({} cells, at the best net {}x{} spans):{sline}; chosen by target {:?}",
                    core.len(),
                    bsu,
                    bsv,
                    met.iter().map(|m| m.map(|x| x.2)).collect::<Vec<_>>()
                ));
            }
            // Where the fit misses: the fresh points over 1e-6 of the body size at the best net.
            let mut worst_c = (0.0f64, usize::MAX);
            // The best fit's miss at its own data, and the worst fresh point's nearest datum.
            let mut data_miss = f64::NAN;
            let mut worst_x = Point3::ZERO;
            if let Some(h) = fit(
                &data,
                Net {
                    spans: [bsu, bsv],
                    long: fr.long,
                },
                bst,
                side,
            ) {
                data_miss = dev(&h, &data).0;
                for &i in core {
                    if let Some(p) = extra[&i][3]
                        && p.n.dot(m) >= COS_ALPHA
                        && (!by_key || p.src == pts[core[0]].unwrap().src)
                    {
                        let (u, v, w) = fr.uvw(p.x);
                        if (h.eval(u, v) - w).abs() > worst_c.0 {
                            worst_c = ((h.eval(u, v) - w).abs(), i);
                            worst_x = p.x;
                        }
                        if (h.eval(u, v) - w).abs() > 1e-6 * bsize {
                            fail_pts += 1;
                            let l = &labels[i];
                            let k = if near_crease[i] || smooth[i].iter().any(|&j| near_crease[j]) {
                                0
                            } else if nbrs[i].iter().any(|&j| chart_of[j] != Some(ci)) {
                                1
                            } else if nbrs[i]
                                .iter()
                                .any(|&j| key(&labels[j].wall.unwrap()) != key(&l.wall.unwrap()))
                            {
                                2
                            } else if carve.intervals(&out.fine[i], out.radius) >= 2 {
                                3
                            } else if carve.sliding(&out.fine[i], out.radius) {
                                4
                            } else if matches!(l.wall.unwrap().kind, Kind::Cap(_)) {
                                5
                            } else {
                                6
                            };
                            fail_where[k] += 1;
                        }
                    }
                }
            }
            let kinds = {
                let mut c = [0usize; 3];
                for &i in core {
                    c[match labels[i].wall.unwrap().kind {
                        Kind::Cap(_) => 0,
                        Kind::Edge => 1,
                        Kind::Face => 2,
                    }] += 1;
                }
                c
            };
            let secs = tc.elapsed().as_secs_f64();
            let worst_s = if worst_c.1 < n {
                let i = worst_c.1;
                let l = &labels[i];
                format!(
                    "worst {:.1e} (data miss {:.1e}, nearest datum {:.1e} of a side) at a {:?} {:?} cell, crossing {}, by a crease {}, at the border {}",
                    worst_c.0 / bsize,
                    data_miss / bsize,
                    data_x
                        .iter()
                        .map(|x| x.dist(worst_x))
                        .fold(f64::INFINITY, f64::min)
                        / side,
                    l.wall.unwrap().kind,
                    l.wall.unwrap().part,
                    carve.intervals(&out.fine[i], out.radius) >= 2,
                    near_crease[i] || smooth[i].iter().any(|&j| near_crease[j]),
                    nbrs[i].iter().any(|&j| chart_of[j] != Some(ci))
                )
            } else {
                String::new()
            };
            if core.len() >= 100 {
                chart_lines.push(format!(
                    "   chart {ci}: {} cells (+{} ring; caps/edges/faces {:?}), {} data, {} fresh, {:.3}x{:.3}, folds {folds}; best {}x{} max {:.1e} rms {:.1e}; met 1e-4 {:?} 1e-6 {:?} 1e-8 {:?}; {secs:.2} s\n      {worst_s}",
                    core.len(),
                    ring.len(),
                    kinds,
                    data.len(),
                    fresh.len(),
                    fr.long[0],
                    fr.long[1],
                    bsu + 3,
                    bsv + 3,
                    bm / bsize,
                    brms / bsize,
                    met[0].map(|x| (x.0 + 3, x.1 + 3)),
                    met[1].map(|x| (x.0 + 3, x.1 + 3)),
                    met[2].map(|x| (x.0 + 3, x.1 + 3)),
                ));
            }
            // The ceiling: the best fitted chart of 200 cells or more whose wall is mostly a sweep.
            if kinds[0] < core.len() / 2
                && core.len() >= 200
                && chosen_for_ceiling.is_none_or(|c| bm < c.1)
            {
                chosen_for_ceiling = Some((ci, bm, core.len(), bsu.max(bsv), bst));
            }
        }
        for l in &chart_lines {
            println!("{l}");
        }
        for l in &stiff_report {
            println!("   stiffness {l}");
        }
        let total = with_n as f64;
        println!(
            "   cells in charts meeting 1e-4 {:.1}%, 1e-6 {:.1}%, 1e-8 {:.1}% (of {} cells with a normal; fittable {:.1}%; tiny charts {} holding {} cells; ring cells {ring_sizes}); folds {folds_total}",
            100.0 * covered[0] as f64 / total,
            100.0 * covered[1] as f64 / total,
            100.0 * covered[2] as f64 / total,
            with_n,
            100.0 * fittable_cells as f64 / total,
            tiny.0,
            tiny.1
        );
        println!(
            "   fresh points over 1e-6 at the best nets: {fail_pts}: by a crease {}, chart border {}, key change {}, crossing {}, sliding {}, cap {}, other {}",
            fail_where[0],
            fail_where[1],
            fail_where[2],
            fail_where[3],
            fail_where[4],
            fail_where[5],
            fail_where[6]
        );
        // The ceiling: the chosen chart re-slid with the slide's tolerance a hundred times tighter.
        if let Some((ci, bm, _, bsu, bst)) = chosen_for_ceiling {
            let src = pts[charts[ci][0]].unwrap().src;
            let core = &charts[ci];
            let msum = core.iter().fold(Vec3::ZERO, |a, &i| a + pts[i].unwrap().n);
            let m = msum / msum.norm();
            let t0 = Instant::now();
            for eps in [tol::LINEAR, tol::LINEAR / 100.0] {
                carve.slide_tol.set(eps);
                let mut dx = Vec::new();
                let mut fx = Vec::new();
                let mut offs = Vec::new();
                for &i in core {
                    let l = carve.label(&out.fine[i], r);
                    if let Some(w) = l.wall
                        && wall_normal(&carve, body, &w).is_some_and(|nn| nn.dot(m) >= COS_ALPHA)
                        && (!by_key || (w.kind, w.part) == src)
                    {
                        offs.push(w.off.abs());
                        dx.push(place(&carve, &w));
                    }
                    for (k, o) in offsets.iter().enumerate() {
                        let l = slide_at(&carve, &out.fine[i], out.fine[i].center + *o * side, r);
                        if let Some(w) = l.wall
                            && let Some(nn) = wall_normal(&carve, body, &w)
                            && nn.dot(m) >= COS_ALPHA
                            && !creased(
                                angle(nn, pts[i].unwrap().n),
                                place(&carve, &w).dist(pts[i].unwrap().x),
                                kappa[i],
                                floor,
                            )
                            && (!by_key || (w.kind, w.part) == src)
                        {
                            if k == 3 {
                                fx.push(place(&carve, &w))
                            } else {
                                dx.push(place(&carve, &w))
                            }
                        }
                    }
                }
                let a0 = if m.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
                let e1 = unit(a0 - m * a0.dot(m)).unwrap();
                let points: Vec<&Point3> = dx.iter().chain(&fx).collect();
                let fr0 = Frame2::holding([e1, m.cross(e1), m], &points, side);
                let data: Vec<(f64, f64, f64)> = dx.iter().map(|x| fr0.uvw(*x)).collect();
                let fresh: Vec<(f64, f64, f64)> = fx.iter().map(|x| fr0.uvw(*x)).collect();
                offs.sort_by(f64::total_cmp);
                // The same knot spacing as the best net, and one halving finer.
                let spacing = fr0.long[0].max(fr0.long[1]) / bsu.max(1) as f64;
                let mut line = String::new();
                for sp in [spacing, 0.5 * spacing] {
                    let net = fr0.net(sp);
                    let [su, sv] = net.spans;
                    if (su + 3) * (sv + 3) > MAX_UNKNOWNS {
                        continue;
                    }
                    if let Some(h) = fit(&data, net, bst, side) {
                        let [fm, dm] = [&fresh, &data].map(|set| h.off(set).fold(0.0, f64::max));
                        line += &format!(
                            " {}x{}: data {:.1e} fresh {:.1e};",
                            su + 3,
                            sv + 3,
                            dm / bsize,
                            fm / bsize
                        );
                    }
                }
                println!(
                    "   ceiling chart {ci} (best {:.1e}) slide tol {eps:.0e}: {} data, {} fresh, |D| median {:.1e} max {:.1e};{line} {:.1} s",
                    bm / bsize,
                    data.len(),
                    fresh.len(),
                    offs.get(offs.len() / 2).copied().unwrap_or(0.0),
                    offs.last().copied().unwrap_or(0.0),
                    t0.elapsed().as_secs_f64()
                );
            }
            carve.slide_tol.set(tol::LINEAR);
        }
    }
    println!("   total {:.1} s", start.elapsed().as_secs_f64());
}

#[test]
#[ignore = "measures; the slotted rod's stiff skin at /128 (CARVE_DIV), about 1 min on one core; /256 about 5.5 min"]
fn measure_the_slotted_rods_skin() {
    measure_skin(
        "slotted rod tumble 40",
        &slotted_rod(),
        &tumble(40.0),
        div(),
    );
}

#[test]
#[ignore = "measures; the wavy bar's stiff skin at /128 (CARVE_DIV), about 3.5 min on one core; /256 about 16 min"]
fn measure_the_wavy_bars_skin() {
    measure_skin("wavy bar tumble 40", &wavy_bar(), &tumble(40.0), div());
}

#[test]
#[ignore = "measures; the cored thread slid across its axis, stiff skin at /256 (CARVE_DIV), about 18 min on one core"]
fn measure_the_cored_threads_skin() {
    measure_skin(
        "cored thread slid across",
        &cored_thread(),
        &Motion::Slide(Vec3::new(8.0, 3.0, 0.0)),
        div(),
    );
}

/// The basis sums to one, its derivatives to zero, and the Gram matrix of the values integrates
/// one to the length.
#[test]
fn the_basis_and_its_grams_check() {
    for spans in [1usize, 2, 5] {
        for k in 0..=20 {
            let x = k as f64 / 20.0;
            let (_, d) = ders(spans, x);
            assert!((d[0].iter().sum::<f64>() - 1.0).abs() < 1e-12);
            assert!(d[1].iter().sum::<f64>().abs() < 1e-9);
            assert!(d[2].iter().sum::<f64>().abs() < 1e-8);
            // Against differences of the values.
            let h = 1e-5;
            if x > 2.0 * h && x < 1.0 - 2.0 * h {
                let (k0, d0) = ders(spans, x);
                let (k1, p) = ders(spans, x + h);
                let (k2, q) = ders(spans, x - h);
                if k0 == k1 && k0 == k2 {
                    for j in 0..4 {
                        assert!(((p[0][j] - q[0][j]) / (2.0 * h) - d0[1][j]).abs() < 1e-5);
                        assert!(((p[1][j] - q[1][j]) / (2.0 * h) - d0[2][j]).abs() < 1e-3);
                    }
                }
            }
        }
        let g = grams(spans, 2.0);
        let total: f64 = g[0].iter().map(|r| r.iter().sum::<f64>()).sum();
        assert!((total - 2.0).abs() < 1e-12, "{total}");
        // A linear function has no bending: Σ c_i c_j G2 = 0 for the line's controls.
        let n = spans + 3;
        let greville: Vec<f64> = (0..n)
            .map(|i| {
                let knot = |j: isize| ((j - 3).clamp(0, spans as isize)) as f64 / spans as f64;
                (knot(i as isize + 1) + knot(i as isize + 2) + knot(i as isize + 3)) / 3.0
            })
            .collect();
        let mut e = 0.0;
        for i in 0..n {
            for (off, w) in g[2][i].iter().enumerate() {
                let j = i as isize + off as isize - 3;
                if j >= 0 && (j as usize) < n {
                    e += greville[i] * greville[j as usize] * w;
                }
            }
        }
        assert!(e.abs() < 1e-9, "{e}");
    }
}

/// A fit reproduces a quadratic height exactly, whatever the stiffness under one.
#[test]
fn a_fit_reproduces_a_quadratic() {
    let mut data = Vec::new();
    for i in 0..30 {
        for j in 0..20 {
            let (u, v) = (i as f64 / 29.0 * 3.0, j as f64 / 19.0 * 2.0);
            data.push((u, v, 0.3 * u * u - 0.2 * u * v + 0.1 * v * v + u - 2.0));
        }
    }
    let net = Net {
        long: [3.0, 2.0],
        spans: [4, 3],
    };
    let h = fit(&data, net, 1e-9, 0.1).unwrap();
    let worst = h.off(&data).fold(0.0, f64::max);
    assert!(worst < 1e-9, "{worst}");
}
