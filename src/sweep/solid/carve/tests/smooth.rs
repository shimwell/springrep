//! The edges of a carved solid that lie within one sheet of its wall.

use crate::{
    math::Vec3,
    measure,
    topo::{Brep, CoedgeId, EdgeId, FaceId},
};

/// An edge between two faces of one sheet, or of two charts of one grazing set, or along both sides of
/// one face.
#[derive(Clone, Debug)]
pub(super) struct Within {
    pub edge: EdgeId,
    /// The sheets of its two faces.
    pub sheets: [usize; 2],
    pub long: f64,
    /// Whether one face lies on both its sides.
    pub seam: bool,
    /// The greatest angle between the two faces' outward normals, of those read along it: next to nothing
    /// where the sheet runs on over it, and not where it crosses itself there.
    pub angle: f64,
}

/// Those of `b`, whose faces are of `sheets` ([`super::super::build::Report::sheets`]).
pub(super) fn within_one(b: &Brep, sheets: &[(FaceId, Vec<[usize; 2]>)]) -> Vec<Within> {
    let of = |f: FaceId| sheets.iter().find(|s| s.0 == f).map_or(&[][..], |s| &s.1);
    let normal = |c: CoedgeId, t: f64| -> Vec3 {
        let f = b.face(b.coedge_face(c));
        let q = b.coedge_uvs(c, &[t])[0];
        f.surface.normal(q.x, q.y) * if f.reversed { -1.0 } else { 1.0 }
    };
    let mut out = Vec::new();
    for e in b.edge_ids().filter(|&e| b.edge(e).curve.is_some()) {
        let &[c, d] = b.edge_uses(e) else { continue };
        let [f, g] = [c, d].map(|c| b.coedge_face(c));
        let mut both = (of(f).iter()).flat_map(|x| of(g).iter().map(move |y| (x, y)));
        let Some((x, y)) = both.find(|(x, y)| x[1] == y[1]) else {
            continue;
        };
        let (lo, hi) = b.edge(e).range;
        let angle = (1..8)
            .map(|k| lo + (hi - lo) * f64::from(k) / 8.0)
            .map(|t| (normal(c, t), normal(d, t)))
            .map(|(m, n)| m.cross(n).norm().atan2(m.dot(n)))
            .fold(0.0, f64::max);
        out.push(Within {
            edge: e,
            long: measure::edge_length(b, e),
            sheets: [x[0], y[0]],
            seam: f == g,
            angle,
        });
    }
    out
}
