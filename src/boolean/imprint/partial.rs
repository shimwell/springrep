//! A bounded patch can share part of another without covering all of it in either direction.

use crate::{
    boolean::domain::{Domain, Where},
    geom::Surface,
    math::Vec2,
    tol,
};

/// When the whole-window test fails, look for evidence of a common patch. This
/// is grounds to refuse the contact, never to replace one surface by another.
pub(super) fn possible(a: &Domain, b: &Domain) -> bool {
    [(a, b), (b, a)].into_iter().any(|(from, to)| {
        matches!(
            from.surface,
            Surface::Nurbs(_) | Surface::Ruled(_) | Surface::Extrusion(_) | Surface::Revolution(_)
        ) && overlap(from, to)
    })
}

fn overlap(a: &Domain, b: &Domain) -> bool {
    // Limit the search to the projected window of the other patch. Even a narrow
    // strip between two staggered ends then gets samples across its width.
    let (mut lo, mut hi) = (a.hi, a.lo);
    let mid = (b.lo + b.hi) * 0.5;
    for u in [b.lo.x, mid.x, b.hi.x] {
        for v in [b.lo.y, mid.y, b.hi.y] {
            let q = a.shift_into(a.surface.project(b.surface.eval(u, v)));
            lo.x = lo.x.min(q.x.max(a.lo.x));
            lo.y = lo.y.min(q.y.max(a.lo.y));
            hi.x = hi.x.max(q.x.min(a.hi.x));
            hi.y = hi.y.max(q.y.min(a.hi.y));
        }
    }
    if lo.x >= hi.x || lo.y >= hi.y {
        return false;
    }

    // Require a cell with all four corners strictly inside both faces and
    // opposite normals at each. A row of points on a tangent line is not a cell.
    let mut above = [false; 5];
    for i in 1..=5 {
        let u = lo.x + (hi.x - lo.x) * i as f64 / 6.0;
        let mut row = [false; 5];
        for j in 0..5 {
            let v = lo.y + (hi.y - lo.y) * (j + 1) as f64 / 6.0;
            let uv = Vec2::new(u, v);
            let p = a.surface.eval(u, v);
            let Where::Inside(q) = b.locate(p) else {
                continue;
            };
            if a.winding(uv) == 0 || a.on_boundary(p) {
                continue;
            }
            let (n, m) = (a.outward(uv), b.outward(q));
            row[j] = n.dot(m) < 0.0 && n.cross(m).norm() <= tol::TANGENT;
            if j > 0 && row[j] && row[j - 1] && above[j] && above[j - 1] {
                return true;
            }
        }
        above = row;
    }
    false
}
