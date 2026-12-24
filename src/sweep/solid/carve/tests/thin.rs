//! Where a solid's faces are narrower than the tolerance, and its edges and vertices too near.

use crate::{
    geom::Curve,
    math::Point3,
    measure, tol,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};

/// Holds a solid to be nowhere narrower than the tolerance.
pub(super) fn has_none(b: &Brep) {
    let t = thin(b);
    for n in &t.faces {
        let all = if n.whole { ", all of it" } else { "" };
        println!(
            "{:?} between {:?} from {:?} for {:.3e}{all}",
            n.face, n.edges, n.at, n.long
        );
    }
    assert!(t.faces.is_empty(), "{} places", t.faces.len());
    assert!(t.edges.is_empty() && t.vertices.is_empty(), "{t:?}");
}

/// A stretch along which two edges that bound one face are within `tol::LINEAR` of each other, with
/// the face between them.
#[derive(Clone, Debug)]
pub(super) struct Narrow {
    pub face: FaceId,
    pub edges: [EdgeId; 2],
    /// Where it starts, and how far it runs along the first edge from there.
    pub at: Point3,
    pub long: f64,
    /// Whether it runs all along the first edge.
    pub whole: bool,
    /// Whether it starts at a corner the two share.
    pub corner: bool,
}

/// What [`thin`] finds.
#[derive(Clone, Debug, Default)]
pub(super) struct Thin {
    pub faces: Vec<Narrow>,
    /// Edges no longer than the tolerances of two vertices together: every point of one is within
    /// the tolerance of one of its ends, so it tells nothing its ends do not.
    pub edges: Vec<(EdgeId, f64)>,
    /// Pairs of vertices no farther apart than their tolerances together, and how far.
    pub vertices: Vec<(Point3, f64)>,
}

/// An edge as it is met along one of its uses, or back along it.
struct Way<'a> {
    of: CoedgeId,
    curve: &'a Curve,
    range: (f64, f64),
    /// Whether it is taken from the greater end of its range.
    back: bool,
    long: f64,
}

impl<'a> Way<'a> {
    fn new(b: &'a Brep, of: CoedgeId, onward: bool) -> Option<Way<'a>> {
        let co = b.coedge(of);
        let edge = b.edge(co.edge);
        Some(Way {
            of,
            curve: edge.curve.as_ref()?,
            range: edge.range,
            back: co.reversed == onward,
            long: measure::edge_length(b, co.edge),
        })
    }

    /// The parameter a share of the way along.
    fn t(&self, share: f64) -> f64 {
        let (a, b) = self.range;
        if self.back {
            b - (b - a) * share
        } else {
            a + (b - a) * share
        }
    }

    fn off(&self, p: Point3) -> f64 {
        let t = self.curve.project(p, self.range.0, self.range.1);
        self.curve.eval(t).dist(p)
    }

    fn point(&self, share: f64) -> Point3 {
        self.curve.eval(self.t(share))
    }

    /// How far along, as a share, it is within the tolerance of `other` from its start.
    fn beside(&self, other: &Way) -> f64 {
        let held = |x: f64| other.off(self.point(x)) <= tol::LINEAR;
        let (mut lo, mut hi) = (0.0, (tol::LINEAR / self.long).min(1.0));
        while held(hi) {
            if hi >= 1.0 {
                return 1.0;
            }
            (lo, hi) = (hi, (1.5 * hi).min(1.0));
        }
        while hi - lo > 1e-3 * hi {
            let m = 0.5 * (lo + hi);
            if held(m) { lo = m } else { hi = m }
        }
        lo
    }
}

/// Every place `b` is narrower than the tolerance at.
///
/// Two edges that leave a corner at an angle are within the tolerance of each other beside it, too,
/// for the tolerance over the angle's sine: that is no more than the corner's own tolerance blurs. So a
/// stretch from a corner counts where it is all of an edge, or where the two part by their bend more
/// than by their angle: parting by `θ·s + k·s²`, the bend's share is the more just where halfway they
/// are less than 3/8 as far apart.
pub(super) fn thin(b: &Brep) -> Thin {
    let mut out = Thin::default();
    for e in b.edge_ids().filter(|&e| b.edge(e).curve.is_some()) {
        let ends = [b.edge(e).start, b.edge(e).end].map(|v| b.vertex_tolerance(v));
        let long = measure::edge_length(b, e);
        if long <= ends[0] + ends[1] {
            out.edges.push((e, long));
        }
    }
    let mut vs: std::collections::VecDeque<_> = b.vertex_ids().collect();
    while let Some(v) = vs.pop_front() {
        let (p, own) = (b.vertex(v).point, b.vertex_tolerance(v));
        for &w in &vs {
            let gap = p.dist(b.vertex(w).point);
            if gap <= own + b.vertex_tolerance(w) {
                out.vertices.push((p, gap));
            }
        }
    }
    for f in b.face_ids() {
        let loops = &b.face(f).loops;
        for &l in loops {
            let cs = &b.lp(l).coedges;
            // Each use after the one before it, the first after the last.
            for (&g, &h) in cs.iter().zip(cs.iter().cycle().skip(cs.len() - 1)) {
                if b.coedge(g).edge != b.coedge(h).edge {
                    corner(b, f, [h, g], &mut out.faces);
                }
            }
        }
        let all: Vec<CoedgeId> = (loops.iter())
            .flat_map(|&l| b.lp(l).coedges.iter().copied())
            .collect();
        for (i, &x) in all.iter().enumerate() {
            for &y in &all[i + 1..] {
                if b.coedge(x).edge != b.coedge(y).edge {
                    neck(b, f, [x, y], &mut out.faces);
                }
            }
        }
    }
    out
}

/// The stretch from the corner use `g` of a loop of face `f` starts at, the use `h` before it.
fn corner(b: &Brep, f: FaceId, [h, g]: [CoedgeId; 2], out: &mut Vec<Narrow>) {
    let (Some(x), Some(y)) = (Way::new(b, h, false), Way::new(b, g, true)) else {
        return;
    };
    let shares = [x.beside(&y), y.beside(&x)];
    // The face lies to the left of its loop, seen from outside.
    let s = 0.5 * (shares[0] * x.long).min(shares[1] * y.long);
    let uv = |w: &Way, s: f64| b.coedge_uvs(w.of, &[w.t(s / w.long)])[0];
    let (p, q) = (uv(&y, s) - uv(&y, 0.0), uv(&x, s) - uv(&x, 0.0));
    let turn = if b.face(f).reversed { -1.0 } else { 1.0 };
    if turn * p.cross(q) < 0.0 {
        return;
    }
    for (a, c, share) in [(&x, &y, shares[0]), (&y, &x, shares[1])] {
        let halfway = c.off(a.point(0.5 * share));
        if share >= 1.0 || halfway < 0.375 * tol::LINEAR {
            out.push(Narrow {
                face: f,
                edges: [a, c].map(|w| b.coedge(w.of).edge),
                at: a.point(0.0),
                long: share * a.long,
                whole: share >= 1.0,
                corner: true,
            });
        }
    }
}

/// The places between the ends of the edges of uses `x` and `y` of face `f` where the two are within the
/// tolerance of each other and in the face's parameters too: a face may come round on itself.
fn neck(b: &Brep, f: FaceId, [x, y]: [CoedgeId; 2], out: &mut Vec<Narrow>) {
    let (Some(x), Some(y)) = (Way::new(b, x, true), Way::new(b, y, true)) else {
        return;
    };
    let (kx, ky) = (
        x.curve.bbox(x.range.0, x.range.1),
        y.curve.bbox(y.range.0, y.range.1),
    );
    let apart = |a: f64, b: f64, c: f64, d: f64| c - b > tol::LINEAR || a - d > tol::LINEAR;
    if apart(kx.min.x, kx.max.x, ky.min.x, ky.max.x)
        || apart(kx.min.y, kx.max.y, ky.min.y, ky.max.y)
        || apart(kx.min.z, kx.max.z, ky.min.z, ky.max.z)
    {
        return;
    }
    let n = 64;
    let read: Vec<f64> = (0..=n)
        .map(|k| y.off(x.point(k as f64 / n as f64)))
        .collect();
    for k in 1..n {
        // A least of the readings, not a flat run of a stretch from a corner.
        if read[k] > read[k - 1]
            || read[k] > read[k + 1]
            || read[k - 1].min(read[k + 1]) <= tol::LINEAR
        {
            continue;
        }
        let (mut lo, mut hi) = ((k - 1) as f64 / n as f64, (k + 1) as f64 / n as f64);
        for _ in 0..80 {
            let (m, w) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if y.off(x.point(m)) <= y.off(x.point(w)) {
                hi = w
            } else {
                lo = m
            }
        }
        let m = 0.5 * (lo + hi);
        let p = x.point(m);
        // Not where one of them ends on the other: there they share a corner.
        let end = [0.0, 1.0]
            .iter()
            .any(|&e| y.point(e).dist(p) <= 2.0 * tol::LINEAR);
        if end || y.off(p) > tol::LINEAR {
            continue;
        }
        let s = &b.face(f).surface;
        let u = b.coedge_uvs(x.of, &[x.t(m)])[0];
        let v = b.coedge_uvs(y.of, &[y.curve.project(p, y.range.0, y.range.1)])[0];
        let (_, su, sv) = s.d1(u.x, u.y);
        if (su * (u.x - v.x)).norm() + (sv * (u.y - v.y)).norm() <= 2.0 * tol::LINEAR {
            out.push(Narrow {
                face: f,
                edges: [&x, &y].map(|w| b.coedge(w.of).edge),
                at: p,
                long: 0.0,
                whole: false,
                corner: false,
            });
        }
    }
}
