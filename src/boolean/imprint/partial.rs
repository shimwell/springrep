//! A bounded patch can share part of another without covering all of it in either direction.

use crate::{
    boolean::domain::{Cells, DomainOf, Run},
    geom::Surface,
    math::Vec2,
    tol,
};

/// Two faces that lie on each other over some area, though neither lies wholly on the other's
/// surface: patches cut from one spline surface with staggered windows.
pub(super) struct Overlap {
    /// A point the faces share, at its parameters on the first face and on the second.
    pub at: (Vec2, Vec2),
    /// Whether they also lie apart somewhere one covers the other.
    pub parted: bool,
}

/// How faces `a` and `b` lie where each covers the other, when at least one is swept or a spline.
/// The two are the same point set there if they share some area and never part where either
/// covers the other: then the share is a contact, or shared material, as on one surface.
pub(super) fn overlap<T: Run, C: Cells>(a: &DomainOf<T, C>, b: &DomainOf<T, C>) -> Option<Overlap> {
    let (mut at, mut parted, mut off) = (None, false, false);
    for (from, to, swap) in [(a, b, false), (b, a, true)] {
        if !matches!(
            from.surface,
            Surface::Nurbs(_) | Surface::Ruled(_) | Surface::Extrusion(_) | Surface::Revolution(_)
        ) {
            continue;
        }
        let (cell, apart, covered_off) = scan(from, to);
        parted |= apart;
        off |= covered_off;
        at = at.or(cell.map(|(p, q)| if swap { (q, p) } else { (p, q) }));
    }
    // A sample one face covers but lies off counts once either direction found a shared cell:
    // one scan can find the cell and the other the samples apart.
    at.map(|at| Overlap {
        at,
        parted: parted || off,
    })
}

/// Samples `from` across the window of `to` projected onto it, so that even a narrow strip
/// between two staggered ends gets samples across its width. A sample counts where `to` covers it,
/// away from both boundaries. Gives a corner of a cell of four samples on `to` with the same
/// normal line, as parameters on both; whether the normals part at a sample both share; and
/// whether any sample `to` covers, away from both boundaries, lies off it.
fn scan<T: Run, C: Cells>(
    from: &DomainOf<T, C>,
    to: &DomainOf<T, C>,
) -> (Option<(Vec2, Vec2)>, bool, bool) {
    let (mut lo, mut hi) = (from.hi, from.lo);
    let mid = (to.lo + to.hi) * 0.5;
    for u in [to.lo.x, mid.x, to.hi.x] {
        for v in [to.lo.y, mid.y, to.hi.y] {
            let q = from.shift_into(from.surface.project(to.surface.eval(u, v)));
            lo.x = lo.x.min(q.x.max(from.lo.x));
            lo.y = lo.y.min(q.y.max(from.lo.y));
            hi.x = hi.x.max(q.x.min(from.hi.x));
            hi.y = hi.y.max(q.y.min(from.hi.y));
        }
    }
    let (mut cell, mut apart, mut off) = (None, false, Vec::new());
    if lo.x >= hi.x || lo.y >= hi.y {
        return (cell, apart, false);
    }
    // A row of points on a tangent line is not a cell.
    let mut above = [false; 5];
    for i in 1..=5 {
        let u = lo.x + (hi.x - lo.x) * i as f64 / 6.0;
        let mut row = [false; 5];
        for j in 0..5 {
            let v = lo.y + (hi.y - lo.y) * (j + 1) as f64 / 6.0;
            let uv = Vec2::new(u, v);
            if from.winding(uv) == 0 {
                continue;
            }
            let p = from.surface.eval(u, v);
            let q = to.surface.project(p);
            let foot = to.surface.eval(q.x, q.y);
            if foot.dist(p) > tol::LINEAR {
                off.push((p, q));
                continue;
            }
            let Some(q) = to.inside_point(p, q) else {
                continue;
            };
            if from.on_boundary(p) || to.on_boundary(foot) {
                continue;
            }
            if from
                .surface
                .normal(u, v)
                .cross(to.surface.normal(q.x, q.y))
                .norm()
                > tol::TANGENT
            {
                apart = true;
                continue;
            }
            row[j] = true;
            if cell.is_none() && j > 0 && row[j - 1] && above[j] && above[j - 1] {
                cell = Some((uv, q));
            }
        }
        above = row;
    }
    // Whether `to` covers a sample off it matters only where the faces share a cell, which the
    // other direction may find: the caller decides.
    let covered_off = off.into_iter().any(|(p, q)| {
        !from.on_boundary(p)
            && to
                .inside_point(p, q)
                .is_some_and(|q| !to.on_boundary(to.surface.eval(q.x, q.y)))
    });
    (cell, apart, covered_off)
}
