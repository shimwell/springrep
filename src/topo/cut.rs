//! An edge cut at a point of it, and a face cut in two along a new edge across it.

use std::{collections::BTreeSet, sync::Arc};

use super::{Brep, Coedge, CoedgeId, EdgeId, FaceId, Loop, LoopId, PCurve, VertexId};
use crate::{
    check,
    geom::{Curve, Surface},
    hash::HashSet,
    math::{Frame, Transform, Vec2},
    tol,
};

impl Brep {
    /// Whether face `f`, a band about the axis of `frame`, may have its seam turned by
    /// [`Brep::turn_seam`]: it has one loop, every edge of it another face uses is a whole circle
    /// about the axis that is a loop by itself on that face, and no other edge holds a vertex of
    /// the loop. An inclined circle, a hole or a vertex held by another edge fixes its angle.
    pub(crate) fn band_turns_freely(&self, f: FaceId, frame: &Frame) -> bool {
        self.stack_turns_freely(&[f], frame)
    }

    /// [`Brep::band_turns_freely`] for the bands `stack` turned as one by [`Brep::turn_seams`]:
    /// a circle between two of them turns with both.
    fn stack_turns_freely(&self, stack: &[FaceId], frame: &Frame) -> bool {
        let mut edges = HashSet::default();
        let mut vertices = HashSet::default();
        for &f in stack {
            let [lp] = self.face(f).loops[..] else {
                return false;
            };
            for &c in &self.lp(lp).coedges {
                let e = self.coedge(c).edge;
                let edge = self.edge(e);
                edges.insert(e);
                vertices.extend([edge.start, edge.end]);
                for &d in self.edge_uses(e) {
                    let g = self.coedge_face(d);
                    if g == f {
                        continue;
                    }
                    let Some(Curve::Circle(circle)) = &edge.curve else {
                        return false;
                    };
                    let z = frame.z;
                    if !(stack.contains(&g) || self.lp(self.coedge(d).lp).coedges.len() == 1)
                        || z.cross(circle.frame.z).norm() > tol::ANGULAR
                        || z.cross(circle.frame.origin - frame.origin).norm() > tol::LINEAR
                    {
                        return false;
                    }
                }
            }
        }
        !self.edge_ids().any(|e| {
            let x = self.edge(e);
            !edges.contains(&e) && (vertices.contains(&x.start) || vertices.contains(&x.end))
        })
    }

    /// The bands about the axis of `frame` whose seams turn with face `f`'s: `f`, and each band
    /// joined to one of them at a circle its seam ends on, as a chamfer is to its drum. `None`
    /// where an edge or a hole fixes the angle of any.
    pub(crate) fn turning_stack(&self, f: FaceId, frame: &Frame) -> Option<Vec<FaceId>> {
        let mut stack = vec![f];
        let mut next = 0;
        while let Some(&f) = stack.get(next) {
            next += 1;
            for &lp in &self.face(f).loops {
                for &c in &self.lp(lp).coedges {
                    for &d in self.edge_uses(self.coedge(c).edge) {
                        let g = self.coedge_face(d);
                        if self.lp(self.coedge(d).lp).coedges.len() == 1 || stack.contains(&g) {
                            continue;
                        }
                        let own = self.face(g).surface.band_frame()?;
                        if own.z.cross(frame.z).norm() > tol::ANGULAR
                            || frame.z.cross(own.origin - frame.origin).norm() > tol::LINEAR
                        {
                            return None;
                        }
                        stack.push(g);
                    }
                }
            }
        }
        self.stack_turns_freely(&stack, frame).then_some(stack)
    }

    /// Turn the seam of a full band about its axis, leaving the surface in its own frame.
    /// Each end is a pole or a whole circle that is a loop by itself on the adjoining face.
    /// The caller checks that no other edge holds any vertex of the loop.
    pub(crate) fn turn_seam(&mut self, f: FaceId, turn: &Transform, angle: f64) {
        self.turn_seams(&[(f, angle)], turn);
    }

    /// [`Brep::turn_seam`] for bands that share the circles their seams end on, each with the
    /// angle `turn` is about its own axis: a band whose axis runs the other way turns by
    /// the negative.
    pub(crate) fn turn_seams(&mut self, stack: &[(FaceId, f64)], turn: &Transform) {
        let edges: BTreeSet<_> = stack
            .iter()
            .flat_map(|&(f, _)| &self.lp(self.face(f).loops[0]).coedges)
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
                let own = stack.iter().find(|&&(f, _)| f == g);
                let pc = if let Some(&(_, angle)) = own {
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

    /// The body with the seam of band `f` about the axis of `frame` turned by `angle`, and nothing
    /// else moved, where a hole or a notch keeps [`Brep::turn_seams`] from turning it. Each end of
    /// each stretch of the seam slides along the circle about the axis it lies on, off one edge of
    /// that circle and onto the next, so the solid stays the same to rounding. `None` where an end
    /// lies on any other curve or on a third edge, where a vertex of the face lies between the two
    /// places of the seam, or where the edge an end slides along runs out.
    pub(crate) fn slid_seam(&self, f: FaceId, frame: &Frame, angle: f64) -> Option<Brep> {
        let (o, z) = (frame.origin, frame.z);
        let on_axis = |v: VertexId| z.cross(self.vertex(v).point - o).norm() <= tol::LINEAR;
        let seams = self.seams_along(f, frame);
        let first = self.edge(*seams.first()?);
        let ends: BTreeSet<VertexId> = seams
            .iter()
            .flat_map(|&e| [self.edge(e).start, self.edge(e).end])
            .filter(|&v| !on_axis(v))
            .collect();
        // The angle about the axis from the seam to `v`.
        let from = [first.start, first.end]
            .into_iter()
            .find(|&v| !on_axis(v))?;
        let x = self.vertex(from).point - o;
        let x = (x - z * z.dot(x)).unit()?;
        let y = z.cross(x);
        let past = |v: VertexId| {
            let p = self.vertex(v).point - o;
            p.dot(y).atan2(p.dot(x))
        };
        let coedges = || {
            self.face(f)
                .loops
                .iter()
                .flat_map(|&lp| &self.lp(lp).coedges)
        };
        let between = coedges().any(|&c| {
            let v = self.coedge_start(c);
            let a = past(v) * angle.signum();
            !ends.contains(&v) && !on_axis(v) && a >= 0.0 && a <= angle.abs()
        });
        if between {
            return None;
        }
        let turn = Transform::rotation(o, z, angle);
        let mut out = self.clone();
        out.changed();
        for e in self.edge_ids().filter(|e| !seams.contains(e)) {
            let edge = self.edge(e);
            let slides = [ends.contains(&edge.start), ends.contains(&edge.end)];
            if slides == [false, false] {
                continue;
            }
            let Some(Curve::Circle(circle)) = &edge.curve else {
                return None;
            };
            let about = circle.frame.z;
            if z.cross(about).norm() > tol::ANGULAR
                || z.cross(circle.frame.origin - o).norm() > tol::LINEAR
            {
                return None;
            }
            let by = angle.copysign(angle * z.dot(about));
            let (t0, t1) = edge.range;
            let range = (
                if slides[0] { t0 + by } else { t0 },
                if slides[1] { t1 + by } else { t1 },
            );
            if (range.1 - range.0) * circle.radius <= tol::LINEAR {
                return None;
            }
            out.edges[e.index()].range = range;
            for &c in self.edge_uses(e) {
                let start = self.coedge_start(c);
                let g = self.coedge_face(c);
                match &self.coedge(c).pcurve {
                    PCurve::Affine { .. } => {}
                    PCurve::Spline { .. } => return None,
                    PCurve::Projected { seed } if ends.contains(&start) => {
                        // The image of the end's new place nearest the old seed.
                        let s = &self.face(g).surface;
                        let uv = s.project(turn.point(self.vertex(start).point));
                        let (mut at, old) = ([uv.x, uv.y], [seed.x, seed.y]);
                        for (k, period) in [s.u_period(), s.v_period()].into_iter().enumerate() {
                            if let Some(p) = period {
                                at[k] += p * ((old[k] - at[k]) / p).round();
                            }
                        }
                        let seed = Vec2::new(at[0], at[1]);
                        out.set_pcurve(c, PCurve::Projected { seed });
                    }
                    PCurve::Projected { .. } => {}
                }
                out.memos.0[g.index()] = Arc::default();
            }
        }
        for v in ends {
            let p = &mut out.vertices[v.index()].point;
            *p = turn.point(*p);
        }
        // The seam's own two sides, and any pole's row of parameters, which runs from one to the
        // other.
        for &c in coedges() {
            let e = self.coedge(c).edge;
            let edge = self.edge(e);
            if !seams.contains(&e) && edge.curve.is_some() {
                continue;
            }
            out.edges[e.index()].curve = edge.curve.as_ref().map(|k| k.transformed(&turn));
            let pc = self.coedge(c).pcurve.mapped(&|p| p + Vec2::new(angle, 0.0));
            out.set_pcurve(c, pc);
        }
        // With no vertex between the two places, a hole that reaches between them crosses the new
        // one.
        check::check(&out).is_empty().then_some(out)
    }

    /// The stretches of the seam of band `f` that run across the turns about the axis of `frame`:
    /// the edges both of whose uses are the face's, other than whole circles about the axis (a
    /// torus's other seam).
    pub(crate) fn seams_along(&self, f: FaceId, frame: &Frame) -> Vec<EdgeId> {
        let mut out = Vec::new();
        for &c in self.face(f).loops.iter().flat_map(|&l| &self.lp(l).coedges) {
            let e = self.coedge(c).edge;
            let uses = self.edge_uses(e);
            let own = uses.len() == 2 && uses.iter().all(|&d| self.coedge_face(d) == f);
            let across = match &self.edge(e).curve {
                Some(Curve::Circle(c)) => c.frame.z.cross(frame.z).norm() > 1e-9,
                Some(_) => true,
                None => false,
            };
            if own && across && !out.contains(&e) {
                out.push(e);
            }
        }
        out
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
    /// at `range.0` to vertex `b` at `range.1`, both on its loop, with pcurve `kept` on the new
    /// edge in the face's own loop and `taken` in the new face's: [`Brep::split_face_along`] a
    /// chain of one edge.
    pub(crate) fn split_face(
        &mut self,
        f: FaceId,
        (a, b): (VertexId, VertexId),
        (curve, range): (Curve, (f64, f64)),
        (kept, taken): (PCurve, PCurve),
    ) -> Option<FaceId> {
        let link = Link {
            curve,
            range,
            forward: true,
            kept,
            taken,
        };
        self.split_face_along(f, &[a, b], vec![link])
            .map(|(g, _)| g)
    }

    /// Whether [`Brep::resurface`] can lay face `f` on another surface: it uses no edge twice, as
    /// a seam, and has no pole.
    pub(crate) fn can_resurface(&self, f: FaceId) -> bool {
        let mut seen = BTreeSet::new();
        self.face(f)
            .loops
            .iter()
            .flat_map(|&lp| &self.lp(lp).coedges)
            .all(|&c| {
                let e = self.coedge(c).edge;
                !self.edge(e).is_degenerate() && seen.insert(e)
            })
    }

    /// Lay face `f` on `surface`, its outward normal the surface's own, or its opposite when
    /// `reversed`. Each of its coedges takes its edge's projection onto the surface, from where the
    /// coedge's start projects. The edges stay where they are, so the caller gives each the
    /// tolerance its distance from the surface needs. A face that uses an edge twice, as a seam,
    /// or that has a pole is left as it is, and `false` returned.
    pub(crate) fn resurface(&mut self, f: FaceId, surface: Surface, reversed: bool) -> bool {
        if !self.can_resurface(f) {
            return false;
        }
        self.changed();
        let face = &mut self.faces[f.index()];
        face.surface = surface.clone();
        face.reversed = reversed;
        // Each coedge starts where the one before it in its loop ends, found by walking along that
        // one's edge, so that a periodic parameter does not jump a period between them: a half
        // turn's end projects as readily to one side of the period as to the other.
        const WALK: usize = 32;
        for lp in self.face(f).loops.clone() {
            let mut at: Option<Vec2> = None;
            for c in self.lp(lp).coedges.clone() {
                let start = self.vertex(self.coedge_start(c)).point;
                let seed = match at {
                    Some(uv) => surface.project_near(start, uv),
                    None => surface.project(start),
                };
                let edge = self.edge(self.coedge(c).edge);
                let (t0, t1) = if self.coedge(c).reversed {
                    (edge.range.1, edge.range.0)
                } else {
                    edge.range
                };
                let mut uv = seed;
                if let Some(curve) = &edge.curve {
                    for k in 1..=WALK {
                        let t = t0 + (t1 - t0) * k as f64 / WALK as f64;
                        uv = surface.project_near(curve.eval(t), uv);
                    }
                }
                at = Some(uv);
                self.set_pcurve(c, PCurve::Projected { seed });
            }
        }
        true
    }

    /// Face `f`, of one loop, cut in two along a chain of new edges through `through`: its first
    /// and last vertices, `a` and `b`, are on the face's loop, the others are not, and `links[k]`
    /// joins `through[k]` to `through[k + 1]`. The face keeps its loop from `a` to `b` and the
    /// chain back from `b` to `a`; a new face on the same surface, the same way out and with the
    /// same names, in the same shell after it, takes the loop on from `b` to `a` and the chain
    /// from `a` to `b`. Returns the new face and the new edges, in the chain's order, or `None`
    /// where `f` has more than one loop or `a` and `b` do not both start coedges of it.
    pub(crate) fn split_face_along(
        &mut self,
        f: FaceId,
        through: &[VertexId],
        links: Vec<Link>,
    ) -> Option<(FaceId, Vec<EdgeId>)> {
        debug_assert_eq!(through.len(), links.len() + 1);
        let (a, b) = (*through.first()?, *through.last()?);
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
        let (mut mine, mut theirs) = (path(i, j), path(j, i));
        let g = self.add_face(face.surface.clone(), face.reversed, face.names.clone());
        self.changed();
        let other = LoopId::at(self.loops.len());
        let add = |brep: &mut Brep, edge: EdgeId, reversed: bool, pcurve: PCurve, lp: LoopId| {
            brep.coedges.push(Coedge {
                edge,
                reversed,
                pcurve,
                lp,
            });
            let id = CoedgeId::at(brep.coedges.len() - 1);
            brep.uses[edge.index()].push(id);
            id
        };
        let mut made = Vec::with_capacity(links.len());
        let mut back = Vec::with_capacity(links.len());
        for (link, ends) in links.into_iter().zip(through.windows(2)) {
            let (start, end) = if link.forward {
                (ends[0], ends[1])
            } else {
                (ends[1], ends[0])
            };
            let e = self.add_edge(link.curve, link.range, start, end);
            back.push(add(self, e, link.forward, link.kept, lp));
            theirs.push(add(self, e, !link.forward, link.taken, other));
            made.push(e);
        }
        mine.extend(back.into_iter().rev());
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
        Some((g, made))
    }
}

/// One edge of a chain a face is cut along ([`Brep::split_face_along`]): its curve and range,
/// whether the chain runs along the curve or against it, and its pcurves in the loop of the face
/// that is cut, which runs against the chain, and of the new face, which runs along it.
pub(crate) struct Link {
    pub(crate) curve: Curve,
    pub(crate) range: (f64, f64),
    pub(crate) forward: bool,
    pub(crate) kept: PCurve,
    pub(crate) taken: PCurve,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::difference,
        math::Vec3,
        measure,
        primitive::{block, cylinder},
    };

    fn drum_face(b: &Brep) -> (FaceId, Frame) {
        b.face_ids()
            .find_map(|f| {
                let frame = b.face(f).surface.band_frame()?;
                (frame.z.cross(Vec3::Z).norm() < 1e-9).then_some((f, frame))
            })
            .unwrap()
    }

    fn at(azimuth: f64) -> Vec3 {
        Vec3::new(azimuth.cos(), azimuth.sin(), 0.0)
    }

    // A hole stops the seam whether the new place is past it or runs through it.
    #[test]
    fn a_seam_slides_only_where_no_hole_is_in_the_way() {
        let drum = cylinder(&Frame::WORLD, 1.0, 2.0, "drum").unwrap();
        let from = Frame::new(Vec3::new(0.0, 0.0, 1.0), at(0.2), Vec3::Z).unwrap();
        let hole = cylinder(&from, 0.05, 3.0, "hole").unwrap();
        let body = difference(&drum, &hole).unwrap();
        let (f, frame) = drum_face(&body);
        for angle in [0.17, 0.2, 0.23, 0.4] {
            assert!(body.slid_seam(f, &frame, angle).is_none(), "{angle}");
        }
        for angle in [0.1, -0.4] {
            let slid = body.slid_seam(f, &frame, angle).unwrap();
            assert!((measure::volume(&slid) - measure::volume(&body)).abs() < 1e-12);
            let seam = slid.seams_along(f, &frame)[0];
            let p = slid.vertex(slid.edge(seam).start).point;
            assert!((p - at(angle)).cross(Vec3::Z).norm() < 1e-12);
        }
    }

    // A notch's ledges hold the seam's ends: they slide along the ledges' arcs and not past them.
    #[test]
    fn a_seam_slides_along_the_ledges_that_hold_it() {
        let drum = cylinder(&Frame::WORLD, 1.0, 2.0, "drum").unwrap();
        let from = Frame::new(Vec3::new(0.8, -0.3, 0.5), Vec3::Z, Vec3::X).unwrap();
        let notch = block(&from, Vec3::new(1.0, 0.6, 1.0), "notch").unwrap();
        let body = difference(&drum, &notch).unwrap();
        let (f, frame) = drum_face(&body);
        assert_eq!(body.seams_along(f, &frame).len(), 2);
        assert!(!body.band_turns_freely(f, &frame));
        for angle in [0.1, -0.1] {
            let slid = body.slid_seam(f, &frame, angle).unwrap();
            assert!((measure::volume(&slid) - measure::volume(&body)).abs() < 1e-12);
        }
        assert!(body.slid_seam(f, &frame, 0.4).is_none());
        assert!(body.slid_seam(f, &frame, -0.4).is_none());
    }
}
