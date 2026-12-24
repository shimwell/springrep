//! Whether the border of each face of a solid runs clear of itself in the parameters of the face's
//! surface, and the face lies on one side of its surface's folds.
//!
//! Neither shows in the distances the solid's own check reads: beside the tip of a crease all but one of
//! the ways in the parameters lead to one way in space, and a border that crosses itself there makes a
//! lobe a thousandth long and a few tolerances wide.

use super::super::walk::SAME;
use crate::{
    geom::{NurbsSurface, Surface},
    math::{Point3, Vec2},
    tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId, PCurve},
};

/// Where the border of a face crosses itself, by which edges, and how wide the lobe is that two of them
/// make from a corner they share: read by a failing test's message alone.
pub(super) struct Crossed {
    pub face: FaceId,
    pub edges: [EdgeId; 2],
    pub at: Point3,
    pub wide: Option<f64>,
}

impl Crossed {
    /// What a failing test says of it.
    pub(super) fn told(&self) -> String {
        let Crossed {
            face,
            edges,
            at,
            wide,
        } = self;
        format!("{face:?} by {edges:?} at {at:?}, lobe {wide:?}")
    }
}

/// Two places in a row on a face's border, and what they are on.
type Side<T> = (T, [Vec2; 2]);

/// The places of a use of an edge, in its own order: eight to each span of its curve in the parameters,
/// and from the first and the last of them to the edge's ends by halves, until no farther in space than a
/// corner is wide.
fn places(b: &Brep, c: CoedgeId) -> Vec<Vec2> {
    let co = b.coedge(c);
    let e = b.edge(co.edge);
    let (lo, hi) = e.range;
    let mut knots = vec![lo, hi];
    match &co.pcurve {
        PCurve::Spline { uv } => knots.extend(uv.knots().iter().filter(|&&t| lo < t && t < hi)),
        _ => knots.extend((1..64).map(|k| lo + (hi - lo) * f64::from(k) / 64.0)),
    }
    knots.sort_by(f64::total_cmp);
    let mut ts: Vec<f64> = (knots.windows(2))
        .flat_map(|w| (0..8).map(|k| w[0] + (w[1] - w[0]) * f64::from(k) / 8.0))
        .collect();
    ts.push(hi);
    if let Some(curve) = &e.curve {
        for (end, mut t) in [(lo, ts[1]), (hi, ts[ts.len() - 2])] {
            while curve.eval(t).dist(curve.eval(end)) > SAME {
                t = 0.5 * (t + end);
                ts.push(t);
            }
        }
        ts.sort_by(f64::total_cmp);
    }
    if co.reversed {
        ts.reverse();
    }
    b.coedge_uvs(c, &ts)
}

fn border(b: &Brep, face: FaceId) -> Vec<Side<EdgeId>> {
    let uses = b.face(face).loops.iter().flat_map(|&l| &b.lp(l).coedges);
    uses.flat_map(|&c| {
        let at = places(b, c);
        let e = b.coedge(c).edge;
        Vec::from_iter(at.windows(2).map(|w| (e, [w[0], w[1]])))
    })
    .collect()
}

/// Where two of `sides` cross, and what the two are on.
fn crossings<T: Copy>(mut sides: Vec<Side<T>>) -> Vec<([T; 2], Vec2)> {
    let least = |s: &Side<T>| s.1[0].x.min(s.1[1].x);
    sides.sort_by(|a, b| least(a).total_cmp(&least(b)));
    let mut out = Vec::new();
    let mut near: Vec<Side<T>> = Vec::new();
    for s in sides {
        near.retain(|r| r.1[0].x.max(r.1[1].x) >= least(&s));
        let [p, q] = s.1;
        for &(e, [c, d]) in &near {
            let (from, to) = ((q - p).cross(c - p), (q - p).cross(d - p));
            let (back, on) = ((d - c).cross(p - c), (d - c).cross(q - c));
            if from * to < 0.0 && back * on < 0.0 {
                out.push(([e, s.0], c.lerp(d, from / (from - to))));
            }
        }
        near.push(s);
    }
    out
}

/// How far the first of `edges` comes from the other between the corner they share nearest along it to
/// `at`, where they cross, and there: one that is closed comes to its corner at both its ends. `None`
/// where they share none, or are one.
fn lobe(b: &Brep, edges: [EdgeId; 2], at: Point3) -> Option<f64> {
    let [e, f] = edges.map(|e| b.edge(e));
    let (c, d) = (e.curve.as_ref()?, f.curve.as_ref()?);
    let corners = [(e.start, e.range.0), (e.end, e.range.1)];
    let to = c.project(at, e.range.0, e.range.1);
    let shared = (corners.into_iter())
        .filter(|&(v, _)| edges[0] != edges[1] && [f.start, f.end].contains(&v))
        .min_by(|a, z| (a.1 - to).abs().total_cmp(&(z.1 - to).abs()));
    let from = shared?.1;
    let off = |k: i32| {
        let p = c.eval(from + (to - from) * f64::from(k) / 64.0);
        d.eval(d.project(p, f.range.0, f.range.1)).dist(p)
    };
    Some((1..64).map(off).fold(0.0, f64::max))
}

/// Where the borders of the faces of `b` cross themselves. Two edges that leave a corner within the
/// tolerance of each other may cross there by what their fits leave: a lobe no wider than that is none.
pub(super) fn crossed(b: &Brep) -> Vec<Crossed> {
    let mut out = Vec::new();
    for face in b.face_ids() {
        let surface = &b.face(face).surface;
        for (edges, q) in crossings(border(b, face)) {
            let at = surface.eval(q.x, q.y);
            let wide = lobe(b, edges, at);
            if wide.is_none_or(|w| w > tol::LINEAR) {
                out.push(Crossed {
                    face,
                    edges,
                    at,
                    wide,
                });
            }
        }
    }
    out
}

/// Whether the normal of `surface` turns over at one place on the line from `a` to `b` of its parameters: at
/// a fold it does however near two places either side are taken, where one that only turns fast does not.
fn turns_over(surface: &Surface, a: Vec2, b: Vec2) -> Option<Point3> {
    let read = |q: Vec2| {
        let (p, u, v) = surface.d1(q.x, q.y);
        (q, p, u.cross(v))
    };
    let mut parts = vec![(read(a), read(b))];
    while let Some((a, b)) = parts.pop() {
        if a.2.dot(b.2) >= 0.0 {
            continue;
        }
        if a.1.dist(b.1) <= SAME {
            return Some(a.1);
        }
        let mid = read(a.0.lerp(b.0, 0.5));
        parts.extend([(a, mid), (mid, b)]);
    }
    None
}

/// The folds the faces of `b` run over, looked for between places a sixty-fourth of a face's box apart.
pub(super) fn folded(b: &Brep) -> Vec<(FaceId, Point3)> {
    const N: usize = 64;
    let mut out = Vec::new();
    for face in b.face_ids() {
        let surface = &b.face(face).surface;
        let sides = border(b, face);
        let (lo, hi) = (sides.iter()).fold((sides[0].1[0], sides[0].1[0]), |(lo, hi), s| {
            (lo.min(s.1[0]), hi.max(s.1[0]))
        });
        let step = (hi - lo) * (1.0 / N as f64);
        let mut below = vec![None; N];
        for j in 0..N {
            let y = lo.y + (j as f64 + 0.5) * step.y;
            let met = |[a, b]: [Vec2; 2]| {
                ((a.y > y) != (b.y > y)).then(|| a.x + (y - a.y) * (b.x - a.x) / (b.y - a.y))
            };
            let across: Vec<f64> = sides.iter().filter_map(|s| met(s.1)).collect();
            let row: Vec<Option<Vec2>> = (0..N)
                .map(|i| {
                    let x = lo.x + (i as f64 + 0.5) * step.x;
                    let inside = across.iter().filter(|&&a| x < a).count() % 2 == 1;
                    inside.then_some(Vec2::new(x, y))
                })
                .collect();
            for i in 0..N {
                for other in [below[i], i.checked_sub(1).and_then(|i| row[i])] {
                    let fold = row[i].zip(other);
                    let fold = fold.and_then(|(q, r)| turns_over(surface, q, r));
                    out.extend(fold.map(|p| (face, p)));
                }
            }
            below = row;
        }
    }
    out
}

/// Holds that no face's border crosses itself, and that no face runs over a fold of its surface.
pub(super) fn has_none(b: &Brep) {
    let out = crossed(b);
    let told: Vec<String> = out.iter().map(Crossed::told).collect();
    assert!(out.is_empty(), "{} crossings: {told:?}", out.len());
    let out = folded(b);
    assert!(out.is_empty(), "{} places over a fold: {out:?}", out.len());
}

// A square's border crosses itself nowhere, and once where two of its corners are taken in the other order.
#[test]
fn a_border_that_crosses_itself_is_told() {
    let ring = |at: [(f64, f64); 4]| {
        let at = at.map(|(x, y)| Vec2::new(x, y));
        crossings((0..4).map(|k| (k, [at[k], at[(k + 1) % 4]])).collect())
    };
    assert_eq!(ring([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]), []);
    let eight = ring([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)]);
    assert_eq!(eight, [([0, 2], Vec2::new(0.5, 0.5))]);
}

// A sheet laid back on itself along its middle, by x = (2u − 1)², folds there; half of it does not.
#[test]
fn a_fold_is_told_from_a_sheet_beside_it() {
    let ctrl = [1.0, -1.0, 1.0].map(|x| [0.0, 1.0].map(|y| Point3::new(x, y, 0.0)));
    let (u, v) = (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]);
    let sheet = NurbsSurface::new((2, 1), (u, v), (3, 2), ctrl.concat(), None).unwrap();
    let sheet = Surface::Nurbs(Box::new(sheet));
    let at = |u: f64| Vec2::new(u, 0.5);
    let fold = turns_over(&sheet, at(0.1), at(0.8)).unwrap();
    assert!(fold.x <= SAME, "{fold:?}");
    assert!(turns_over(&sheet, at(0.1), at(0.45)).is_none());
}
