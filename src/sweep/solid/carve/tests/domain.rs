//! Whether the edges of a solid run inside the parameters of its faces' surfaces.

use crate::{
    geom::Surface,
    math::{Vec2, Vec3},
    topo::{Brep, CoedgeId, FaceId, PCurve},
};

/// A coedge that leaves the domain of its face's spline surface: read by a failing test's message alone.
#[derive(Clone)]
pub(super) struct Outside {
    pub face: FaceId,
    pub coedge: CoedgeId,
    pub edge: usize,
    /// The edge's parameter where it is farthest out, of its range.
    pub at: f64,
    pub range: (f64, f64),
    /// How far out each parameter is there, below nothing under the domain and above it past it.
    pub by: Vec2,
    /// How far the edge's point is from the surface's at the nearest parameters of the domain.
    pub apart: f64,
}

impl Outside {
    /// What a failing test says of it.
    pub(super) fn told(&self) -> String {
        let Outside {
            face,
            coedge,
            edge,
            at,
            range,
            by,
            apart,
        } = self;
        format!(
            "{face:?} {coedge:?} edge {edge} at {at} of {range:?}: out by {by:?}, {apart:e} apart"
        )
    }
}

/// The coedges of `b` that leave their surfaces' domains. A spline parameter curve lies in the hull of its
/// control points, so one whose points are all inside does not, but for the rounding of a point read off
/// it; any other curve is read at the ends of its spans and at places between.
pub(super) fn outside(b: &Brep) -> Vec<Outside> {
    let mut out = Vec::new();
    for face in b.face_ids() {
        let surface = &b.face(face).surface;
        let Surface::Nurbs(n) = surface else { continue };
        let (u, v) = n.domain();
        let past = |x: f64, (lo, hi): (f64, f64), period: Option<f64>| match period {
            Some(_) => 0.0,
            None => x - x.clamp(lo, hi),
        };
        let ring = b.face(face).loops.iter().flat_map(|&l| &b.lp(l).coedges);
        for &coedge in ring {
            let co = b.coedge(coedge);
            let e = b.edge(co.edge);
            let hull: &[Vec3] = match &co.pcurve {
                PCurve::Spline { uv } => uv.control_points(),
                _ => &[],
            };
            let off = |p: &Vec3| Vec2::new(past(p.x, u, n.u_period()), past(p.y, v, n.v_period()));
            if !hull.is_empty() && hull.iter().all(|p| off(p) == Vec2::ZERO) {
                continue;
            }
            let mut knots = vec![e.range.0, e.range.1];
            if let PCurve::Spline { uv } = &co.pcurve {
                knots.extend(
                    uv.knots()
                        .iter()
                        .filter(|&&t| e.range.0 < t && t < e.range.1),
                );
            } else {
                knots.extend(
                    (1..64).map(|k| e.range.0 + (e.range.1 - e.range.0) * f64::from(k) / 64.0),
                );
            }
            knots.sort_by(f64::total_cmp);
            let mut ts: Vec<f64> = (knots.windows(2))
                .flat_map(|w| (0..16).map(|k| w[0] + (w[1] - w[0]) * f64::from(k) / 16.0))
                .collect();
            ts.push(e.range.1);
            let uvs = b.coedge_uvs(coedge, &ts);
            let far = (uvs.iter().zip(&ts)).map(|(q, &t)| (off(&Vec3::new(q.x, q.y, 0.0)), *q, t));
            let Some((by, q, at)) = far.max_by(|a, b| a.0.norm().total_cmp(&b.0.norm())) else {
                continue;
            };
            if by == Vec2::ZERO {
                continue;
            }
            let on = surface.eval(q.x - by.x, q.y - by.y);
            let p = (e.curve.as_ref()).map_or(b.vertex(e.start).point, |c| c.eval(at));
            out.push(Outside {
                face,
                coedge,
                edge: co.edge.index(),
                at,
                range: e.range,
                by,
                apart: p.dist(on),
            });
        }
    }
    out
}

/// Holds that every coedge of `b` runs inside its surface's domain.
pub(super) fn has_none(b: &Brep) {
    let out = outside(b);
    let told: Vec<String> = out.iter().map(Outside::told).collect();
    assert!(out.is_empty(), "{} run outside: {told:?}", out.len());
}

// Its grazing curves turn back between the points they were followed by, up to 6.5e-6 past the last of them:
// the surfaces over the box of the points alone ended short of them.
#[test]
fn a_carved_slotted_rods_edges_run_inside_its_surfaces() {
    let (body, motion) = super::hard::case("slotted rod");
    let swept = super::super::sized::sweep(&crate::ctx::Ctx::NONE, &body, &motion, "sw").unwrap();
    has_none(&swept);
}
