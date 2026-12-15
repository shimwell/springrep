//! An edge cut at a point of it, and a face cut in two along a new edge across it.

use std::{collections::BTreeSet, sync::Arc};

use super::{Brep, Coedge, CoedgeId, EdgeId, FaceId, Loop, LoopId, PCurve, VertexId};
use crate::{
    geom::Curve,
    math::{Transform, Vec2},
};

impl Brep {
    /// Turn the seam of a full band about its axis, leaving the surface in its own frame.
    /// Each end is a pole or a whole circle that is a loop by itself on the adjoining face.
    /// The caller checks that no other edge holds any vertex of the loop.
    pub(crate) fn turn_seam(&mut self, f: FaceId, turn: &Transform, angle: f64) {
        let lp = self.face(f).loops[0];
        let edges: BTreeSet<_> = self
            .lp(lp)
            .coedges
            .iter()
            .map(|&c| self.coedge(c).edge)
            .collect();
        let vertices: BTreeSet<_> = edges
            .iter()
            .flat_map(|&e| {
                let edge = self.edge(e);
                [edge.start, edge.end]
            })
            .collect();
        self.changed();
        for v in vertices {
            let p = &mut self.vertices[v.index()].point;
            *p = turn.point(*p);
        }
        for e in edges {
            let curve = &mut self.edges[e.index()].curve;
            *curve = curve.as_ref().map(|c| c.transformed(turn));
            for c in self.edge_uses(e).to_vec() {
                let g = self.coedge_face(c);
                let pc = if g == f {
                    self.coedge(c).pcurve.mapped(&|p| p + Vec2::new(angle, 0.0))
                } else {
                    let p = self.vertex(self.coedge_start(c)).point;
                    PCurve::Projected {
                        seed: self.face(g).surface.project(p),
                    }
                };
                self.set_pcurve(c, pc);
            }
        }
    }

    /// Edge `e` cut at `t`, inside its range: it keeps the stretch from its start to `t`, and a new
    /// edge on the same curve takes the stretch from `t` to its end. Returns the vertex at the cut
    /// and the new edge. Each coedge of `e` is joined in its loop by one of the new edge, after it
    /// where it runs along the edge and before it where it runs against it, with the same pcurve
    /// (a projected one starting where its coedge now starts); coedges paired across a wedge are
    /// paired so on the new edge too. The new edge and vertex take `e`'s tolerance.
    pub(crate) fn split_edge(&mut self, e: EdgeId, t: f64) -> (VertexId, EdgeId) {
        let edge = self.edges[e.index()].clone();
        let curve = edge.curve.clone().expect("a degenerate edge is not cut");
        let (t0, t1) = edge.range;
        assert!(t0 < t && t < t1, "a cut inside the edge's range");
        let uses = self.uses[e.index()].clone();
        let at_cut: Vec<_> = uses.iter().map(|&c| self.coedge_uvs(c, &[t])[0]).collect();
        let tolerance = self.edge_tolerance(e);
        let m = self.add_vertex(curve.eval(t));
        let rest = self.add_edge(curve, (t, t1), m, edge.end);
        self.changed();
        self.edges[e.index()].range = (t0, t);
        self.edges[e.index()].end = m;
        let mut made = Vec::with_capacity(uses.len());
        for (k, &c) in uses.iter().enumerate() {
            let co = self.coedges[c.index()].clone();
            let pcurve = match &co.pcurve {
                // Running against the edge, the coedge now starts at the cut, and its new neighbour
                // where it started.
                PCurve::Projected { seed } if co.reversed => {
                    self.coedges[c.index()].pcurve = PCurve::Projected { seed: at_cut[k] };
                    PCurve::Projected { seed: *seed }
                }
                PCurve::Projected { .. } => PCurve::Projected { seed: at_cut[k] },
                p => p.clone(),
            };
            self.coedges.push(Coedge {
                edge: rest,
                reversed: co.reversed,
                pcurve,
                lp: co.lp,
            });
            let id = CoedgeId::at(self.coedges.len() - 1);
            self.uses[rest.index()].push(id);
            let coedges = &mut self.loops[co.lp.index()].coedges;
            let i = coedges.iter().position(|&x| x == c).expect("in its loop");
            coedges.insert(if co.reversed { i } else { i + 1 }, id);
            let f = self.loops[co.lp.index()].face;
            self.memos.0[f.index()] = Arc::default();
            made.push(id);
        }
        let new_of = |c: CoedgeId| made[uses.iter().position(|&x| x == c).expect("a use")];
        for &c in &uses {
            if let Some(&p) = self.partners.get(&c) {
                self.partners.insert(new_of(c), new_of(p));
            }
            if let Some(&p) = self.beside.get(&c) {
                self.beside.insert(new_of(c), new_of(p));
            }
        }
        if tolerance > crate::tol::LINEAR {
            self.set_edge_tolerance(rest, tolerance);
            self.set_vertex_tolerance(m, tolerance);
        }
        (m, rest)
    }

    /// Face `f`, of one loop, cut in two along a new edge on `curve` over `range` from vertex `a`
    /// at `range.0` to vertex `b` at `range.1`, both on its loop. The face keeps its loop from `a`
    /// to `b` and the new edge back from `b` to `a`, with pcurve `kept` on the new edge; a new face
    /// on the same surface, the same way out and with the same names, in the same shell after
    /// it, takes the loop on from `b` to `a` and the new edge from `a` to `b`, with pcurve
    /// `taken`. Returns the new face, or `None` where `f` has more than one loop or `a` and `b` do
    /// not both start coedges of it.
    pub(crate) fn split_face(
        &mut self,
        f: FaceId,
        (a, b): (VertexId, VertexId),
        (curve, range): (Curve, (f64, f64)),
        (kept, taken): (PCurve, PCurve),
    ) -> Option<FaceId> {
        let face = self.faces[f.index()].clone();
        let [lp] = face.loops[..] else { return None };
        let coedges = self.loops[lp.index()].coedges.clone();
        let from = |v: VertexId| coedges.iter().position(|&c| self.coedge_start(c) == v);
        let (i, j) = (from(a)?, from(b)?);
        if i == j {
            return None;
        }
        let n = coedges.len();
        let path = |s: usize, e: usize| -> Vec<CoedgeId> {
            (0..(e + n - s) % n).map(|k| coedges[(s + k) % n]).collect()
        };
        let (here, there) = (path(i, j), path(j, i));
        let across = self.add_edge(curve, range, a, b);
        let g = self.add_face(face.surface.clone(), face.reversed, face.names.clone());
        self.changed();
        let other = LoopId::at(self.loops.len());
        let add = |brep: &mut Brep, reversed: bool, pcurve: PCurve, lp: LoopId| {
            brep.coedges.push(Coedge {
                edge: across,
                reversed,
                pcurve,
                lp,
            });
            let id = CoedgeId::at(brep.coedges.len() - 1);
            brep.uses[across.index()].push(id);
            id
        };
        let back = add(self, true, kept, lp);
        let forth = add(self, false, taken, other);
        let mut mine = here;
        mine.push(back);
        let mut theirs = there;
        theirs.push(forth);
        for &c in &theirs {
            self.coedges[c.index()].lp = other;
        }
        self.loops[lp.index()].coedges = mine;
        self.loops.push(Loop {
            coedges: theirs,
            face: g,
        });
        self.faces[g.index()].loops.push(other);
        if let Some(sh) = face.shell {
            self.faces[g.index()].shell = Some(sh);
            let faces = &mut self.shells[sh.index()].faces;
            let k = faces.iter().position(|&x| x == f).expect("in its shell");
            faces.insert(k + 1, g);
        }
        self.memos.0[f.index()] = Arc::default();
        self.memos.0[g.index()] = Arc::default();
        Some(g)
    }
}
