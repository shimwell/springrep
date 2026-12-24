//! Measures: whether a carve's labels name the kernel's exact sweep sheets. Each wall point is
//! given its sheet and the sheet's own parameters `(τ, x)` from its label, each patch's piece of
//! its sheet is fitted by the pipeline's own [`fit::surface`], and the patches' boundaries are
//! placed on both sheets.

use std::{f64::consts::TAU, time::Instant};

use super::{
    super::{Carve, Fine, Kind, Outcome, Part, WallPoint},
    around, cube, div, extent,
    groups::Groups,
    holed_block,
    patches::{slide_at, unwrap},
    skin::wall_normal,
    slotted_rod, told, tumble,
};
use crate::{
    geom::{FirstForm, Surface},
    hash::HashMap,
    math::{Point3, Vec2, Vec3},
    sweep::{
        Motion,
        solid::{
            moving::{ClosedForm, all_sheets, fit},
            trim::sheets::{ExactSheet, Owner, SheetMap},
        },
    },
    tol,
    topo::Brep,
};

/// The most Newton's steps, and halvings of one, a place on a sheet is given: fail-safes; each
/// step kept lowers the distance, so stopping early only leaves a larger one reported.
const STEPS: usize = 40;

/// How closely the measures' slides settle: NOT derived. A hundredth of the sheets' own fit
/// tolerance, itself a hundredth of `tol::LINEAR`, so the wall points do not hide what the fit
/// misses.
const SLIDE: f64 = tol::LINEAR * 1e-4;

/// How near the two sheets' points must come for a join: the root of rounding would do for any
/// that converges; `tol::LINEAR` times the part in a thousand is a measuring choice, NOT derived.
const JOINED: f64 = tol::LINEAR * 1e-3;

/// The most fresh wall points slid a patch: a cap on time.
const FRESH: usize = 2000;

/// Which piece of the wall a point is on.
#[derive(Clone, Copy, PartialEq)]
struct Piece {
    sheet: usize,
    /// A body edge at an end of the motion: a curve of the wall, not a piece of it.
    rim: bool,
    /// Whether the sheet's own normal points out of the swept solid there: a sheet turns over
    /// where it folds, so its two sides are two pieces of the wall.
    out: bool,
}

/// The nearest point of `sh` to `p` that Gauss and Newton's steps reach from `q`, the instant
/// held to the motion's span.
fn nearest(sh: &ExactSheet, p: Point3, q: Vec2) -> (Vec2, f64) {
    let cap = matches!(sh.map, SheetMap::Cap { .. });
    let off = |q: Vec2| sh.point(q).map_or(f64::INFINITY, |x| x.dist(p));
    let (mut q, mut r) = (q, off(q));
    for _ in 0..STEPS {
        let Some((x, a, b)) = sh.d1(q) else { break };
        let d = p - x;
        let form = FirstForm::of(a, b);
        if form.det() <= 0.0 {
            break;
        }
        let step = form.raised(a.dot(d), b.dot(d)) / form.det();
        let mut share = 1.0;
        let mut kept = false;
        for _ in 0..STEPS {
            let mut n = q + step * share;
            if !cap {
                n.x = n.x.clamp(sh.lo.x, sh.hi.x);
            }
            let rn = off(n);
            if rn < r {
                (q, r, kept) = (n, rn, true);
                break;
            }
            share *= 0.5;
        }
        if !kept {
            break;
        }
    }
    (q, r)
}

/// A wall point on its sheet.
#[derive(Clone, Copy)]
struct Placed {
    piece: Piece,
    q: Vec2,
    /// How far the sheet at the label's own parameters lies from the wall point, and at the
    /// nearest parameters Newton's steps reach from them.
    off: [f64; 2],
}

/// The parameters of the body point `y` at the instant `tau` on `sh`, by the inverse of the
/// sheet's own map.
fn inverse(sh: &ExactSheet, tau: f64, y: Point3) -> Option<Vec2> {
    Some(match &sh.map {
        SheetMap::Cap { surface, .. } => surface.project(y),
        SheetMap::Edge { curve } => Vec2::new(tau, curve.project(y, sh.lo.y, sh.hi.y)),
        SheetMap::Graze { surface, form, .. } => {
            let uv = surface.project(y);
            let x = match form {
                ClosedForm::Line { .. } => {
                    let a = sh.face_uv(Vec2::new(tau, 0.0))?;
                    let d = sh.face_uv(Vec2::new(tau, 1.0))? - a;
                    (uv - a).dot(d) / d.dot(d)
                }
                ClosedForm::Linear { .. } | ClosedForm::Circle | ClosedForm::Parallel { .. } => {
                    uv.x
                }
                ClosedForm::Round(_) | ClosedForm::Solved(_) => return None,
                // The others go by the angle or the length along the axis.
                _ => uv.y,
            };
            Vec2::new(tau, x)
        }
    })
}

/// The sheet a label names, and the wall point's parameters on it: of a face's grazing branches
/// the one that passes nearest.
fn put(carve: &Carve, body: &Brep, sheets: &[ExactSheet], w: &WallPoint) -> Option<Placed> {
    let mut best: Option<Placed> = None;
    for (s, sh) in sheets.iter().enumerate() {
        let named = match (w.part, sh.owner, &sh.map, w.kind) {
            (Part::Edge(e), Owner::Edge(o), _, _) => e == o,
            (Part::Face(f), Owner::Face(o), SheetMap::Cap { tau, .. }, Kind::Cap(end)) => {
                f == o && *tau == f64::from(u8::from(end))
            }
            (Part::Face(f), Owner::Face(o), SheetMap::Graze { .. }, Kind::Face) => f == o,
            _ => false,
        };
        if !named {
            continue;
        }
        let tau = match w.kind {
            Kind::Cap(end) => f64::from(u8::from(end)),
            _ => w.tau,
        };
        let Some(q0) = inverse(sh, tau, w.foot) else {
            continue;
        };
        let Some(raw) = sh.point(q0).map(|x| x.dist(w.p)) else {
            continue;
        };
        let (q, res) = nearest(sh, w.p, q0);
        if !res.is_nan() && best.is_none_or(|b| res < b.off[1]) {
            let rim = matches!((w.kind, w.part), (Kind::Cap(_), Part::Edge(_)));
            let piece = Piece {
                sheet: s,
                rim,
                out: false,
            };
            best = Some(Placed {
                piece,
                q,
                off: [raw, res],
            });
        }
    }
    let mut best = best?;
    if !best.piece.rim
        && let Some((_, a, b)) = sheets[best.piece.sheet].d1(best.q)
        && let Some(n) = wall_normal(carve, body, w)
    {
        best.piece.out = a.cross(b).dot(n) > 0.0;
    }
    Some(best)
}

/// What the reach at `p` reads over evenly spread instants, each step a quarter of a cell's move,
/// and finer about the deepest: whether `p` is on the wall, found apart from any label.
fn plain_reach(carve: &Carve, p: Point3, side: f64) -> f64 {
    let n = (4.0 * carve.speed(p) / side).ceil().max(8.0);
    let read = |t: f64| carve.exact(p, t.clamp(0.0, 1.0), 4.0 * side).0;
    let (mut at, mut best) = (0.0, f64::NEG_INFINITY);
    for k in 0..=n as usize {
        let d = read(k as f64 / n);
        if d > best {
            (at, best) = (k as f64 / n, d);
        }
    }
    let mut h = 1.0 / n;
    while h > 1e-10 {
        for k in -4..=4 {
            let t = at + h * k as f64 / 4.0;
            let d = read(t);
            if d > best {
                (at, best) = (t.clamp(0.0, 1.0), d);
            }
        }
        h *= 0.5;
    }
    best
}

fn name(sh: &ExactSheet) -> String {
    match (&sh.owner, &sh.map) {
        (Owner::Face(f), SheetMap::Cap { tau, surface, .. }) => {
            format!("cap{tau} {} {f:?}", surface.kind())
        }
        (Owner::Face(f), SheetMap::Graze { surface, form, .. }) => {
            let b = match form {
                ClosedForm::Circle => "circle".into(),
                ClosedForm::Round(_) => "round".into(),
                ClosedForm::Line { .. } => "line".into(),
                ClosedForm::Harmonic { half } => format!("harmonic {half}"),
                ClosedForm::Meridian { half } => format!("meridian {half}"),
                ClosedForm::Parallel { half } => format!("parallel {half}"),

                ClosedForm::Linear { .. } => "linear".into(),
                ClosedForm::Across { minus } => format!("across {minus}"),
                ClosedForm::Ruling { minus } => format!("ruling {minus}"),
                ClosedForm::Solved(_) => "solved".into(),
            };
            format!("graze {} {f:?} {b}", surface.kind())
        }
        (o, _) => format!("edge sweep {o:?}"),
    }
}

/// The entries of a report's map, those that `size` says are the largest first.
fn most_first<T>(map: HashMap<String, T>, size: impl Fn(&T) -> usize) -> Vec<(String, T)> {
    let mut out: Vec<_> = map.into_iter().collect();
    out.sort_by_key(|(_, own)| std::cmp::Reverse(size(own)));
    out
}

/// Eps of quantiles for a report: the middle, 99% and the most.
fn spread(mut v: Vec<f64>) -> String {
    if v.is_empty() {
        return "none".into();
    }
    v.sort_by(f64::total_cmp);
    let at = |s: f64| v[((v.len() - 1) as f64 * s) as usize];
    format!("{:.1e}/{:.1e}/{:.1e}", at(0.5), at(0.99), at(1.0))
}

/// The periods of a sheet's two parameters: a closed surface's or a closed edge's.
fn periods(sh: &ExactSheet) -> [Option<f64>; 2] {
    match &sh.map {
        SheetMap::Cap { surface, .. } => [surface.u_period(), surface.v_period()],
        SheetMap::Edge { curve } => {
            let closed = curve.eval(sh.lo.y).dist(curve.eval(sh.hi.y)) <= tol::LINEAR;
            [None, closed.then_some(sh.hi.y - sh.lo.y)]
        }
        SheetMap::Graze { .. } => [None, None],
    }
}

/// `q` brought nearest `to` by whole periods.
fn by(q: Vec2, to: Vec2, per: [Option<f64>; 2]) -> Vec2 {
    let fix = |x: f64, t: f64, p: Option<f64>| p.map_or(x, |p| x + p * ((t - x) / p).round());
    Vec2::new(fix(q.x, to.x, per[0]), fix(q.y, to.y, per[1]))
}

/// The pair of points one on each sheet that meet, by least-norm Newton's steps from `qa`, `qb`.
fn meet(a: &ExactSheet, b: &ExactSheet, mut qa: Vec2, mut qb: Vec2) -> Option<(Vec2, Vec2, f64)> {
    let mut best = a.point(qa)?.dist(b.point(qb)?);
    for _ in 0..STEPS {
        let (xa, a1, a2) = a.d1(qa)?;
        let (xb, b1, b2) = b.d1(qb)?;
        let f = xb - xa;
        let cols = [a1, a2, -b1, -b2];
        // `J·Jᵀ·y = f`, the step `Jᵀ·y`.
        let row = |e: Vec3| cols.iter().fold(Vec3::ZERO, |s, c| s + *c * c.dot(e));
        let (r0, r1, r2) = (row(Vec3::X), row(Vec3::Y), row(Vec3::Z));
        let det = r0.dot(r1.cross(r2));
        if det == 0.0 {
            break;
        }
        let y = (r1.cross(r2) * f.x + r2.cross(r0) * f.y + r0.cross(r1) * f.z) / det;
        let na = qa + Vec2::new(a1.dot(y), a2.dot(y));
        let nb = qb - Vec2::new(b1.dot(y), b2.dot(y));
        let off = a.point(na)?.dist(b.point(nb)?);
        if off.is_nan() || off >= best {
            break;
        }
        (qa, qb, best) = (na, nb, off);
    }
    Some((qa, qb, best))
}

/// The point the two sheets share at the instant `tau`: where the two curves they are at that
/// instant meet, by Gauss and Newton's steps on their places alone, or on a cap both its own.
/// Tangent sheets, a face's graze and its edge's sweep, are told where they join by this and not
/// by where their points meet.
fn meet_at(
    a: &ExactSheet,
    b: &ExactSheet,
    tau: f64,
    mut qa: Vec2,
    mut qb: Vec2,
) -> Option<(Vec2, Vec2, f64)> {
    let is_cap = |s: &ExactSheet| matches!(s.map, SheetMap::Cap { .. });
    if is_cap(a) && is_cap(b) {
        return None;
    }
    if is_cap(a) || is_cap(b) {
        let (c, o, q) = if is_cap(a) {
            (a, b, &mut qb)
        } else {
            (b, a, &mut qa)
        };
        q.x = tau;
        let (_, y) = o.generator(*q)?;
        let qc = inverse(c, tau, y)?;
        let off = c.point(qc)?.dist(o.point(*q)?);
        return Some(if is_cap(a) {
            (qc, qb, off)
        } else {
            (qa, qc, off)
        });
    }
    (qa.x, qb.x) = (tau, tau);
    let mut best = a.point(qa)?.dist(b.point(qb)?);
    for _ in 0..STEPS {
        let (xa, _, u) = a.d1(qa)?;
        let (xb, _, v) = b.d1(qb)?;
        let f = xb - xa;
        let FirstForm { uu, uv, vv } = FirstForm::of(u, v);
        let det = uu * vv - uv * uv;
        if det <= 0.0 {
            break;
        }
        let (fu, fv) = (u.dot(f), v.dot(f));
        let na = Vec2::new(tau, qa.y + (vv * fu - uv * fv) / det);
        let nb = Vec2::new(tau, qb.y + (uv * fu - uu * fv) / det);
        let off = a.point(na)?.dist(b.point(nb)?);
        if off.is_nan() || off >= best {
            break;
        }
        (qa, qb, best) = (na, nb, off);
    }
    Some((qa, qb, best))
}

/// Whether two segments cross inside both.
fn cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> bool {
    // Whether the ends of the one lie on two sides of the line of the other.
    let parts = |[p, q]: [Vec2; 2], ends: [Vec2; 2]| {
        let [x, y] = ends.map(|e| (q - p).cross(e - p));
        x * y < 0.0
    };
    parts([a, b], [c, d]) && parts([c, d], [a, b])
}

/// What a boundary point is on its two sheets.
#[derive(Clone, Copy)]
struct Join {
    /// What the reach reads at the join: zero on the wall.
    reach: f64,
    p: Point3,
    /// Its parameters on the two sheets, and how far off each it lies.
    q: [Vec2; 2],
    turn: f64,
    off: [f64; 2],
    gap: f64,
    /// After [`meet`] or [`meet_at`]: how far the two sheets' points are apart, whether the join is at
    /// one instant, and how far the point moved.
    met: f64,
    same: bool,
    moved: f64,
}

/// One patch kept: its sheet and cells.
struct Patch {
    piece: Piece,
    cells: Vec<usize>,
    deep: usize,
}

fn measure_sheets(title: &str, body: &Brep, motion: &Motion, div: f64) {
    let carve = Carve::new(body, motion).unwrap();
    let slide = told("CARVE_SLIDE").unwrap_or(SLIDE);
    carve.slide_tol.set(slide);
    let sheets = all_sheets(body, motion)
        .unwrap()
        .expect("the sheets are read");
    let start = Instant::now();
    let out: Outcome = carve.carve(carve.size / div);
    let labels: Vec<_> = out
        .fine
        .iter()
        .map(|f| carve.label(f, out.radius))
        .collect();
    let (side, r) = (out.side, out.radius);
    let walls = labels.iter().filter(|l| l.wall.is_some()).count();
    let unsettled = labels.iter().filter(|l| !l.settled).count();
    println!(
        "== {title} /{div}: {} wall cells, {walls} with a wall point, {unsettled} unsettled; side {side:.4}; {} sheets; {:.1} s",
        labels.len(),
        sheets.len(),
        start.elapsed().as_secs_f64()
    );
    let start = Instant::now();
    let put_all: Vec<Option<Placed>> = labels
        .iter()
        .map(|l| put(&carve, body, &sheets, l.wall.as_ref()?))
        .collect();
    println!("placed in {:.1} s", start.elapsed().as_secs_f64());

    // Coverage.
    /// The wall points of one kind: all, and of those placed on a sheet how far off it each is by
    /// its label and at the nearest place.
    #[derive(Default)]
    struct Row {
        all: usize,
        raw: Vec<f64>,
        polished: Vec<f64>,
    }
    let near = |off: &[f64]| off.iter().filter(|&&d| d < tol::LINEAR).count();
    let mut rows: HashMap<String, Row> = HashMap::default();
    let mut rims = 0;
    let mut left: HashMap<String, Vec<Point3>> = HashMap::default();
    for (l, pl) in labels.iter().zip(&put_all) {
        let Some(w) = &l.wall else { continue };
        let kind = format!(
            "{:?} on {}",
            w.kind,
            if matches!(w.part, Part::Edge(_)) {
                "edge"
            } else {
                "face"
            }
        );
        let row = rows.entry(kind).or_default();
        row.all += 1;
        if let Some(pl) = pl {
            rims += usize::from(pl.piece.rim);
            row.raw.push(pl.off[0]);
            row.polished.push(pl.off[1]);
            if pl.off[1] < tol::LINEAR {
                continue;
            }
        }
        // What sheet the point does lie on, tried from the label's instant and body point.
        let other = sheets
            .iter()
            .filter_map(|sh| {
                let q0 = inverse(sh, w.tau, w.foot)?;
                let (_, d) = nearest(sh, w.p, q0);
                Some((d, name(sh)))
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let to = other
            .filter(|o| o.0 < tol::LINEAR)
            .map_or("no sheet".into(), |o| o.1);
        let to = format!(
            "{to}, plain D {:.1e}, τ {:.6}",
            plain_reach(&carve, w.p, side),
            w.tau
        );
        (left.entry(format!("{:?} {:?} -> {to}", w.kind, w.part)))
            .or_default()
            .push(w.foot);
    }
    let good: usize = rows.values().map(|row| near(&row.polished)).sum();
    let raw_good: usize = rows.values().map(|row| near(&row.raw)).sum();
    println!(
        "coverage: {good} of {walls} wall points ({:.3}%), {:.3}% of all wall cells; at the label's own τ {raw_good}; {rims} on rims",
        100.0 * good as f64 / walls as f64,
        100.0 * good as f64 / labels.len() as f64
    );
    for (k, row) in most_first(rows, |row| row.all) {
        println!(
            "  {k}: {}, raw<LINEAR {}, polished<LINEAR {}; raw {} polished {} (50/99/max)",
            row.all,
            near(&row.raw),
            near(&row.polished),
            spread(row.raw),
            spread(row.polished)
        );
    }
    let left = most_first(left, Vec::len);
    println!("left: {} groups", left.len());
    for (k, at) in left.iter().take(12) {
        println!("  {k}: {}, e.g. at body {:?}", at.len(), at[at.len() / 2]);
    }

    // Cells with no wall point: whether one that has stands beside them, and why they have none.
    {
        let has: HashMap<[i64; 3], ()> = out
            .fine
            .iter()
            .zip(&labels)
            .filter(|x| x.1.wall.is_some())
            .map(|x| (x.0.ijk, ()))
            .collect();
        let mut why = [0usize; 7];
        let (mut beside, mut none) = (0, 0);
        for (f, l) in out.fine.iter().zip(&labels).filter(|x| x.1.wall.is_none()) {
            why[l.why as usize] += 1;
            none += 1;
            beside += usize::from(around(f.ijk, 1).any(|n| has.contains_key(&n)));
        }
        println!(
            "no wall point: {none}, {beside} beside a cell that has one; by why the slide stopped {why:?}"
        );
    }

    // Patches: 26-neighbors on one sheet and side; rims apart.
    let placed = || (0..put_all.len()).filter(|&i| put_all[i].is_some());
    let at: HashMap<[i64; 3], usize> = placed().map(|i| (out.fine[i].ijk, i)).collect();
    let key = |i: usize| put_all[i].map(|p| p.piece);
    let mut joined = Groups::apart(put_all.len());
    for i in placed() {
        for &j in around(out.fine[i].ijk, 1).filter_map(|n| at.get(&n)) {
            if key(i) == key(j) {
                joined.join(i, j);
            }
        }
    }
    let mut patches: Vec<Patch> = joined
        .members(placed())
        .into_values()
        .map(|cells| {
            let k = key(cells[0]);
            // A cell is deep in its patch where every labeled neighbor is of the patch.
            let deep = cells
                .iter()
                .filter(|&&i| {
                    around(out.fine[i].ijk, 1).all(|n| at.get(&n).is_none_or(|&j| key(j) == k))
                })
                .count();
            Patch {
                piece: k.unwrap(),
                cells,
                deep,
            }
        })
        .collect();
    patches.sort_by_key(|p| (std::cmp::Reverse(p.cells.len()), p.cells[0]));
    let all = patches.len();
    let total: usize = patches.iter().map(|p| p.cells.len()).sum();
    let mut sum = 0;
    let cover99 = patches
        .iter()
        .take_while(|p| {
            let short = (sum as f64) < 0.99 * total as f64;
            sum += p.cells.len();
            short
        })
        .count();
    let rim_patches = patches.iter().filter(|p| p.piece.rim).count();
    patches.retain(|p| !p.piece.rim && p.deep > 0);
    println!(
        "patches: {all} in all ({rim_patches} rims), 99% in {cover99}; with an interior cell and no rim {}",
        patches.len()
    );

    // Counts of what a solid would need: cells of dropped patches take the patch most of their
    // neighbors have, outward from the kept ones, until none changes.
    let mut of: HashMap<usize, usize> = HashMap::default();
    for (k, p) in patches.iter().enumerate() {
        for &i in &p.cells {
            of.insert(i, k);
        }
    }
    let mut full = of.clone();
    loop {
        let mut add = Vec::new();
        for &i in at.values() {
            if full.contains_key(&i) {
                continue;
            }
            let mut votes: Vec<(usize, usize)> = Vec::new();
            for n in around(out.fine[i].ijk, 1) {
                if let Some(k) = at.get(&n).and_then(|j| full.get(j)) {
                    match votes.iter_mut().find(|v| v.0 == *k) {
                        Some(v) => v.1 += 1,
                        None => votes.push((*k, 1)),
                    }
                }
            }
            if let Some(v) = votes.iter().max_by_key(|v| (v.1, std::cmp::Reverse(v.0))) {
                add.push((i, v.0));
            }
        }
        if add.is_empty() {
            break;
        }
        full.extend(add);
    }
    let near = |i: usize| {
        let mut v: Vec<usize> = around(out.fine[i].ijk, 1)
            .filter_map(|n| at.get(&n).and_then(|j| full.get(j)).copied())
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    };
    let mut touch: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    let mut knots = Vec::new();
    for &i in at.values() {
        let v = near(i);
        // Sorted, so each pair of them once.
        for a in &v {
            for b in v.iter().filter(|&b| b > a) {
                touch.entry((*a, *b)).or_default().push(i);
            }
        }
        if v.len() >= 3 {
            knots.push(i);
        }
    }
    let pieces = |cells: &[usize]| -> Vec<usize> {
        let set: HashMap<[i64; 3], usize> = cells
            .iter()
            .enumerate()
            .map(|(k, &i)| (out.fine[i].ijk, k))
            .collect();
        let mut joined = Groups::apart(cells.len());
        for (k, &i) in cells.iter().enumerate() {
            for &m in around(out.fine[i].ijk, 1).filter_map(|n| set.get(&n)) {
                joined.join(k, m);
            }
        }
        let pieces = joined.members(0..cells.len());
        pieces.values().map(Vec::len).collect()
    };
    let curves: usize = touch.values().map(|c| pieces(c).len()).sum();
    // A run of boundary shorter than a cell's neighborhood is a corner's touch, not a curve.
    let long: usize = touch
        .values()
        .map(|c| pieces(c).iter().filter(|&&n| n > 27).count())
        .sum();
    let verts = pieces(&knots).len();
    for p in &patches {
        println!("FACE {} {}", name(&sheets[p.piece.sheet]), p.piece.out);
    }
    println!(
        "counts: faces {}, boundary curves {curves} ({long} of more than 27 cells), junctions {verts}; F-E+V with the long curves {}",
        patches.len(),
        patches.len() as i64 - long as i64 + verts as i64
    );
    for least in [1usize, 9, 27, 81, 243] {
        println!(
            "  patches of at least {least} cells, no rims: {}",
            patches.iter().filter(|p| p.cells.len() >= least).count()
        );
    }

    // Geometry.
    let size = 2.0 * carve.rho;
    let mut keep = 0;
    let (mut strays, mut tried) = (Vec::new(), 0usize);
    println!(
        "| patch | cells | deep | raw 50/99/max | polished | pieces in (τ,x) | turned | net | fit max | fresh n | fresh off sheet | fresh off fit | s |"
    );
    for (k, p) in patches.iter().enumerate() {
        let sh = &sheets[p.piece.sheet];
        let per = periods(sh);
        let pl: Vec<Placed> = p.cells.iter().map(|&i| put_all[i].unwrap()).collect();
        let (mut qx, mut qy): (Vec<f64>, Vec<f64>) = pl.iter().map(|a| (a.q.x, a.q.y)).unzip();
        unwrap(&mut qx, per[0]);
        unwrap(&mut qy, per[1]);
        // Joined in the parameters: neighbor cells' wall points lie within `2√3` sides, and so
        // must the sheet's point midway between their parameters lie from both.
        let index: HashMap<usize, usize> =
            p.cells.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let mut joined = Groups::apart(pl.len());
        let reach = 2.0 * 3f64.sqrt() * side;
        for (a, &i) in p.cells.iter().enumerate() {
            for n in around(out.fine[i].ijk, 1) {
                let Some(&b) = at.get(&n).and_then(|j| index.get(j)) else {
                    continue;
                };
                let mid = Vec2::new(0.5 * (qx[a] + qx[b]), 0.5 * (qy[a] + qy[b]));
                let (pa, pb) = (
                    labels[i].wall.unwrap().p,
                    labels[p.cells[b]].wall.unwrap().p,
                );
                if sh
                    .point(mid)
                    .is_some_and(|m| m.dist(pa) <= reach && m.dist(pb) <= reach)
                {
                    joined.join(a, b);
                }
            }
        }
        let parts = joined.members(0..pl.len()).len();
        // Folds: the sheet's own normal against the wall's outward one, one way all over.
        let (mut plus, mut minus) = (0usize, 0usize);
        let (mut va, mut vb) = (Vec::new(), Vec::new());
        for (a, &i) in p.cells.iter().enumerate() {
            let Some((_, d1, d2)) = sh.d1(pl[a].q) else {
                continue;
            };
            va.push(d1.norm());
            vb.push(d2.norm());
            if let Some(n) = wall_normal(&carve, body, &labels[i].wall.unwrap()) {
                if d1.cross(d2).dot(n) > 0.0 {
                    plus += 1
                } else {
                    minus += 1
                }
            }
        }
        va.sort_by(f64::total_cmp);
        vb.sort_by(f64::total_cmp);
        // Grown by one cell, by the middle speed along each parameter.
        let grow = Vec2::new(side / va[va.len() / 2], side / vb[vb.len() / 2]);
        let (x0, x1) = extent(qx.iter().copied());
        let (y0, y1) = extent(qy.iter().copied());
        let (mut lo, mut hi) = (Vec2::new(x0, y0) - grow, Vec2::new(x1, y1) + grow);
        let cap = match &sh.map {
            SheetMap::Cap { surface, tau, .. } => Some(surface.transformed(&motion.rate(*tau).0)),
            _ => {
                lo.x = lo.x.max(sh.lo.x);
                hi.x = hi.x.min(sh.hi.x);
                None
            }
        };
        if matches!(sh.map, SheetMap::Edge { .. }) && per[1].is_none() {
            lo.y = lo.y.max(sh.lo.y);
            hi.y = hi.y.min(sh.hi.y);
        }
        let mid = lo.lerp(hi, 0.5);
        let t0 = Instant::now();
        let holes = std::cell::Cell::new(0usize);
        let map = |q: Vec2| {
            sh.point(q)
                .filter(|x| (*x - Point3::ZERO).norm().is_finite())
                .unwrap_or_else(|| {
                    holes.set(holes.get() + 1);
                    Point3::ZERO
                })
        };
        let fitted = match &cap {
            Some(s) => Ok(s.clone()),
            None => fit::surface(&map, lo, hi, size, &|_, _| true, &[], &[]),
        };
        let secs = t0.elapsed().as_secs_f64();
        let net = match &fitted {
            Ok(Surface::Nurbs(s)) => format!("{:?}", s.counts()),
            Ok(s) => s.kind().into(),
            Err(e) => format!("REFUSED {e}"),
        };
        let off = |x: Point3, q: Vec2| match &fitted {
            Ok(Surface::Nurbs(s)) => s.eval(q.x, q.y).dist(x),
            Ok(s) => {
                let uv = s.project(x);
                s.eval(uv.x, uv.y).dist(x)
            }
            Err(_) => f64::NAN,
        };
        // The fit against its sheet on a grid off the fit's own lines (shares of 101 by 37).
        let mut stray = 0.0f64;
        for a in 0..101 {
            for b in 0..37 {
                let q = Vec2::new(
                    lo.x + (hi.x - lo.x) * (a as f64 + 0.5) / 101.0,
                    lo.y + (hi.y - lo.y) * (b as f64 + 0.5) / 37.0,
                );
                stray = stray.max(off(map(q), q));
            }
        }
        // Fresh wall points: slid from an eighth-to-three-eighths of a side off the centers.
        let step = (p.cells.len() / FRESH).max(1);
        let (mut from_sheet, mut from_fit) = (Vec::new(), Vec::new());
        for (n, &i) in p.cells.iter().step_by(step).enumerate() {
            let c = &out.fine[i];
            let sg = |b: usize| if (n >> b) & 1 == 0 { 1.0 } else { -1.0 };
            let at = c.center + Vec3::new(0.375 * sg(0), 0.25 * sg(1), 0.125 * sg(2)) * side;
            let Some(w) = slide_at(&carve, c, at, r).wall else {
                continue;
            };
            let Some(f) = put(&carve, body, &sheets, &w) else {
                continue;
            };
            if f.piece != p.piece {
                continue;
            }
            if f.off[1] > tol::LINEAR {
                strays.push((
                    k,
                    w.p.dist(c.center) / side,
                    w.off,
                    plain_reach(&carve, w.p, side),
                    f.off[1],
                ));
            }
            tried += 1;
            from_sheet.push(f.off[1]);
            from_fit.push(off(w.p, by(f.q, mid, per)));
        }
        let ok = parts == 1 && plus.min(minus) == 0;
        keep += usize::from(ok);
        println!(
            "| {k} {} {} | {} | {} | {} | {} | {parts} | {} | {net}{} | {stray:.1e} | {} | {} | {} | {secs:.2} |",
            name(sh),
            if p.piece.out { "out" } else { "in" },
            p.cells.len(),
            p.deep,
            spread(pl.iter().map(|a| a.off[0]).collect()),
            spread(pl.iter().map(|a| a.off[1]).collect()),
            plus.min(minus),
            if holes.get() > 0 {
                format!(" ({} undefined)", holes.get())
            } else {
                String::new()
            },
            from_fit.len(),
            spread(from_sheet),
            spread(from_fit)
        );
    }
    println!("one piece and unfolded: {keep} of {}", patches.len());
    let off_wall = strays.iter().filter(|x| x.3.abs() > tol::LINEAR).count();
    println!(
        "fresh points off their sheet by more than LINEAR: {} of {tried}; {off_wall} of them not on the wall by a plain reading of the reach",
        strays.len()
    );
    for x in strays.iter().take(8) {
        println!(
            "  patch {}, slid {:.2} sides, label's D {:.1e}, plain D {:.1e}, off sheet {:.1e}",
            x.0, x.1, x.2, x.3, x.4
        );
    }

    // Boundaries.
    let mut pairs: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::default();
    for (&i, &a) in &of {
        let mut best: HashMap<usize, (f64, usize)> = HashMap::default();
        let pi = labels[i].wall.unwrap().p;
        // Two cells off, since a rim's cells may stand between.
        for n in around(out.fine[i].ijk, 2) {
            let Some(&j) = at.get(&n) else { continue };
            let Some(&b) = of.get(&j) else { continue };
            if b <= a {
                continue;
            }
            let d = labels[j].wall.unwrap().p.dist(pi);
            let e = best.entry(b).or_insert((d, j));
            if d < e.0 {
                *e = (d, j);
            }
        }
        for (b, (_, j)) in best {
            pairs.entry((a, b)).or_default().push((i, j));
        }
    }
    let mut pairs = Vec::from_iter(pairs);
    pairs.sort_by_key(|(k, v)| (std::cmp::Reverse(v.len()), *k));
    let (mut loops, mut tips) = (0usize, Vec::<Point3>::new());
    let (mut total_long, mut bounded) = (0, vec![false; patches.len()]);
    println!(
        "| boundary | pairs | ties | joined | on wall | type | turn | |Δτ| | tie off either sheet | join off | moved/side | chains | gap/side | crossings a, b |"
    );
    for ((a, b), list) in pairs.iter().filter(|p| p.1.len() >= 9) {
        let (sa, sb) = (patches[*a].piece.sheet, patches[*b].piece.sheet);
        let (ha, hb) = (&sheets[sa], &sheets[sb]);
        let mut found: Vec<Join> = Vec::new();
        let mut ties = 0;
        for &(i, j) in list {
            let (pi, pj) = (labels[i].wall.unwrap().p, labels[j].wall.unwrap().p);
            let len = pi.dist(pj);
            let (mut lo, mut hi) = (0.0f64, 1.0f64);
            let mut last = put_all[i].map(|x| (pi, x));
            let mut end = put_all[j].map(|x| (pj, x));
            while (hi - lo) * len > 0.25 * slide {
                let m = 0.5 * (lo + hi);
                if m <= lo || m >= hi {
                    break;
                }
                let x = pi + (pj - pi) * m;
                let c: &Fine = if x.dist(out.fine[i].center) <= x.dist(out.fine[j].center) {
                    &out.fine[i]
                } else {
                    &out.fine[j]
                };
                let got = slide_at(&carve, c, x, r)
                    .wall
                    .and_then(|w| Some((w.p, put(&carve, body, &sheets, &w)?)));
                match got {
                    Some((_, f)) if f.piece == patches[*a].piece => (lo, last) = (m, got),
                    Some((_, f)) if f.piece == patches[*b].piece || f.piece.rim => {
                        (hi, end) = (m, got)
                    }
                    // A third sheet between them, or no wall point: not this pair's boundary.
                    _ => {
                        end = None;
                        break;
                    }
                }
            }
            // Where the halving lost the pair, the two cells' own wall points start the join.
            let (p, fa, pe, fb, tie) = match (last, end) {
                (Some((p, fa)), Some((pe, fb))) => (p, fa, pe, fb, true),
                _ => (pi, put_all[i].unwrap(), pj, put_all[j].unwrap(), false),
            };
            ties += usize::from(tie);
            let when = |sh: &ExactSheet, q: Vec2| match sh.map {
                SheetMap::Cap { tau, .. } => tau,
                _ => q.x,
            };
            let start = if fb.piece.sheet == sb {
                fb.q
            } else {
                // A rim's `q` is its instant and its place along the edge.
                let y = motion.rate(fb.q.x).0.inverse().point(pe);
                let Some(q) = inverse(hb, fb.q.x, y) else {
                    continue;
                };
                q
            };
            let (qb0, rb) = nearest(hb, p, start);
            let at_one = match (&ha.map, &hb.map) {
                (SheetMap::Cap { tau, .. }, _) | (_, SheetMap::Cap { tau, .. }) => *tau,
                _ => fa.q.x,
            };
            // The join at one instant and the sheets' free meeting: whichever is nearer the start.
            let best = [
                (meet_at(ha, hb, at_one, fa.q, start), true),
                (meet(ha, hb, fa.q, start), false),
            ]
            .into_iter()
            .filter_map(|(m, same)| {
                let (qa, qb, met) = m?;
                let x = ha.point(qa)?;
                (met <= JOINED).then(|| (qa, qb, met, x, x.dist(p).max(x.dist(pe)), same))
            })
            .min_by(|x, y| x.4.total_cmp(&y.4));
            let Some((qa, qb, met, x, moved, same)) = best else {
                continue;
            };
            // Past the two cells and the one between them the join is another's.
            if moved > 3.0 * 3f64.sqrt() * side {
                continue;
            }
            let n = |sh: &ExactSheet, q: Vec2| sh.d1(q).map(|(_, x, y)| x.cross(y));
            let (Some(na), Some(nb)) = (n(ha, qa), n(hb, qb)) else {
                continue;
            };
            let turn = na.cross(nb).norm().atan2(na.dot(nb).abs());
            let _ = qb0;
            found.push(Join {
                p: x,
                q: [qa, qb],
                off: [fa.off[1], rb],
                met,
                moved,
                same,
                reach: plain_reach(&carve, x, side),
                turn,
                gap: (when(ha, qa) - when(hb, qb)).abs(),
            });
        }
        if found.is_empty() {
            println!(
                "| {a}|{b} {} / {} | {} | none joined |",
                name(ha),
                name(hb),
                list.len()
            );
            continue;
        }
        let mid = |v: Vec<f64>| {
            let mut v = v;
            v.sort_by(f64::total_cmp);
            v[v.len() / 2]
        };
        let (turn, gap) = (
            mid(found.iter().map(|j| j.turn).collect()),
            mid(found.iter().map(|j| j.gap).collect()),
        );
        // Reporting bins only.
        let kind = if turn < 1e-2 {
            "tangent"
        } else if gap < 1e-3 {
            "crease"
        } else {
            "crossing"
        };
        // Order: thin to half a side, link points within two cells' reach, chain each piece from
        // an end.
        let on: Vec<Join> = found
            .iter()
            .copied()
            .filter(|j| j.reach.abs() <= tol::LINEAR)
            .collect();
        let mut thin: Vec<Join> = Vec::new();
        for j in &on {
            if thin.iter().all(|t| t.p.dist(j.p) > 0.5 * side) {
                thin.push(*j);
            }
        }
        let link = 2.0 * 3f64.sqrt() * side;
        let mut open: Vec<usize> = (0..thin.len()).collect();
        let mut lengths: Vec<f64> = Vec::new();
        let (mut chains, mut far, mut hits) = (Vec::new(), 0.0f64, [0usize; 2]);
        while let Some(&s0) = open.first() {
            // The farthest point of the piece by steps, twice, is an end of an open piece.
            let farthest = |from: usize| {
                let mut seen = vec![from];
                let mut k = 0;
                while k < seen.len() {
                    let x = seen[k];
                    let mut next: Vec<usize> = open
                        .iter()
                        .copied()
                        .filter(|y| !seen.contains(y) && thin[*y].p.dist(thin[x].p) <= link)
                        .collect();
                    next.sort_by(|u, v| {
                        thin[*u]
                            .p
                            .dist(thin[x].p)
                            .total_cmp(&thin[*v].p.dist(thin[x].p))
                    });
                    seen.extend(next);
                    k += 1;
                }
                (seen[seen.len() - 1], seen)
            };
            let (e0, mut rest) = farthest(s0);
            open.retain(|x| !rest.contains(x));
            let mut chain = vec![e0];
            rest.retain(|x| *x != e0);
            while !rest.is_empty() {
                let x = thin[chain[chain.len() - 1]].p;
                let (k, d) = rest
                    .iter()
                    .enumerate()
                    .map(|(k, y)| (k, thin[*y].p.dist(x)))
                    .min_by(|u, v| u.1.total_cmp(&v.1))
                    .unwrap();
                far = far.max(d);
                chain.push(rest.swap_remove(k));
            }
            for (w, sh) in [ha, hb].into_iter().enumerate() {
                let per = periods(sh);
                let mut line: Vec<Vec2> = Vec::new();
                for &x in &chain {
                    let q = thin[x].q[w];
                    line.push(line.last().map_or(q, |l| by(q, *l, per)));
                }
                for u in 1..line.len() {
                    for v in u + 2..line.len() {
                        hits[w] += usize::from(cross(line[u - 1], line[u], line[v - 1], line[v]));
                    }
                }
            }
            chains.push(chain.len());
            let length: f64 = chain
                .windows(2)
                .map(|w| thin[w[0]].p.dist(thin[w[1]].p))
                .sum();
            lengths.push(length);
            if length > link {
                let (x, y) = (thin[chain[0]].p, thin[chain[chain.len() - 1]].p);
                if x.dist(y) <= link {
                    loops += 1
                } else {
                    tips.extend([x, y])
                }
            }
        }
        let long = lengths.iter().filter(|&&l| l > link).count();
        total_long += long;
        if long > 0 {
            for x in [*a, *b] {
                bounded[x] = true;
            }
        }
        println!(
            "| {a}|{b} {} / {} | {} | {ties} | {} ({} at one instant) | {} | {kind} | {turn:.3} | {gap:.1e} | {} | {} | {} | {chains:?} long {long} | {:.1} | {}, {} |",
            name(ha),
            name(hb),
            list.len(),
            found.len(),
            found.iter().filter(|j| j.same).count(),
            on.len(),
            spread(found.iter().map(|j| j.off[0].max(j.off[1])).collect()),
            spread(found.iter().map(|j| j.met).collect()),
            spread(found.iter().map(|j| j.moved / side).collect()),
            far / side,
            hits[0],
            hits[1]
        );
        if long > 0 {
            println!(
                "CURVE {} {} / {} {} : {long}",
                name(ha),
                patches[*a].piece.out,
                name(hb),
                patches[*b].piece.out
            );
        }
    }
    println!(
        "curves by joins on the wall, longer than two cells' reach: {total_long}; patches with one {}",
        bounded.iter().filter(|b| **b).count()
    );
    // Corners: open curves' ends within two cells' reach of one another.
    let mut joined = Groups::apart(tips.len());
    for a in 0..tips.len() {
        for b in 0..a {
            if tips[a].dist(tips[b]) <= 2.0 * 3f64.sqrt() * side {
                joined.join(a, b);
            }
        }
    }
    let corners = joined.members(0..tips.len());
    let mut degrees: Vec<usize> = corners.values().map(Vec::len).collect();
    degrees.sort_unstable();
    println!(
        "corners {} with curve ends {degrees:?}; closed curves {loops}; F-E+V over open curves {}",
        degrees.len(),
        patches.len() as i64 - (total_long - loops) as i64 + degrees.len() as i64
    );
}

#[test]
#[ignore = "measures; the slotted rod's patches on their exact sheets at /128 (CARVE_DIV), about 5 min on one core; /256 about 10 min"]
fn measure_the_slotted_rods_exact_sheets() {
    measure_sheets("slotted rod", &slotted_rod(), &tumble(40.0), div());
}

#[test]
#[ignore = "measures; the cube's patches on their exact sheets at /128 (CARVE_DIV), about 1.5 min on one core; /256 about 4 min"]
fn measure_the_cubes_exact_sheets() {
    measure_sheets("cube", &cube(), &tumble(40.0), div());
}

#[test]
#[ignore = "measures; the holed block's patches on their exact sheets at /128 (CARVE_DIV), about 3 min on one core; /256 about 8 min"]
fn measure_the_holed_blocks_exact_sheets() {
    measure_sheets("holed block", &holed_block(), &tumble(40.0), div());
}

/// Every face of the two bodies a whole circle of which grazes at an instant: its grazing curves are
/// read by charts that part its instants and places between them, the one about that circle too, and
/// for the ring the two about a circle that comes near to it. Each place of a chart grazes, on the circle
/// itself as well, its derivatives are its own, and its parameters are found again from the body's point.
#[test]
fn the_charts_about_a_circle_that_grazes_are_exact_and_part_the_face() {
    for (body, motion, charts) in [
        (super::cored_thread(), super::tumble(40.0), 2),
        (
            crate::primitive::torus(
                &crate::math::Frame::WORLD.translated(Vec3::new(3.0, 0.0, 2.0)),
                1.0,
                0.22,
                "ring",
            )
            .unwrap(),
            super::hard::crossed(1.0),
            3,
        ),
    ] {
        let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion)
            .unwrap()
            .unwrap();
        let round = |s: &&ExactSheet| {
            matches!(
                s.map,
                SheetMap::Graze {
                    form: ClosedForm::Round(_),
                    ..
                }
            )
        };
        assert_eq!(sheets.iter().filter(round).count(), charts);
        for s in sheets.iter().filter(round) {
            let SheetMap::Graze { surface, .. } = &s.map else {
                unreachable!()
            };
            let SheetMap::Graze {
                form: ClosedForm::Round(pole),
                out,
                ..
            } = &s.map
            else {
                unreachable!()
            };
            for k in 0..72 {
                // The middle of the first parameter is the circle, of the chart about one.
                let share = Vec2::new((k % 9) as f64 / 8.0, (k / 9) as f64 / 8.0 + 0.03);
                let q = Vec2::new(
                    s.lo.x + (s.hi.x - s.lo.x) * share.x,
                    s.lo.y + (s.hi.y - s.lo.y) * share.y,
                );
                let (tau, y) = s.generator(q).unwrap();
                let uv = s.face_uv(q).unwrap();
                let v = motion.body_twist(tau).at(y);
                assert!(
                    surface.normal(uv.x, uv.y).dot(v).abs() <= 1e-12 * v.norm(),
                    "{q:?}"
                );
                if pole.period().is_some() {
                    let x = s.spot(q).y;
                    let mut own = uv;
                    let round = match surface {
                        Surface::Torus(_) => &mut own.x,
                        _ => &mut own.y,
                    };
                    *round += TAU * ((x - *round) / TAU).round();
                    let back = pole.inverse(surface, *out, &motion, tau, own).unwrap();
                    let turns = ((q.y - back.y) / TAU).round();
                    let off = back + Vec2::new(0.0, turns * TAU) - q;
                    assert!(off.norm() <= 1e-9 * (1.0 + q.x.abs()), "{q:?} {back:?}");
                }
                let (p, u, w) = s.d1(q).unwrap();
                let h = 1e-6;
                for (d, way) in [(u, Vec2::new(h, 0.0)), (w, Vec2::new(0.0, h))] {
                    let slope = (s.point(q + way).unwrap() - s.point(q - way).unwrap()) / (2.0 * h);
                    assert!(
                        slope.dist(d) <= 1e-6 * (1.0 + d.norm()),
                        "{q:?} {slope:?} {d:?} {p:?}"
                    );
                }
            }
        }
    }
}
