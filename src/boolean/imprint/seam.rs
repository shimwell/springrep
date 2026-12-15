//! Where two bands close round the same axis, their seams must meet the end circles
//! at one angle. Move the seam before pooling the vertices that split those circles.

use std::f64::consts::TAU;

use super::Work;
use crate::{
    Error, Result,
    geom::{Curve, Surface},
    hash::{HashMap, HashSet},
    math::{Frame, Transform, Vec3},
    tol,
    topo::{Brep, FaceId},
};

/// A meridian running down a face of revolution. Its angle is read from the edge:
/// it need not be the frame's zero.
struct Seam<'a> {
    surface: &'a Surface,
    frame: Frame,
    radial: Vec3,
    ends: [Vec3; 2],
    v: (f64, f64),
}

impl Seam<'_> {
    /// Compare spans along the meridian, in one frame. Two adjacent bands may have
    /// overlapping boxes but only their end circles in common.
    fn overlaps(&self, other: &Self) -> bool {
        if let Surface::Torus(t) = self.surface {
            // The meridian itself can wrap or have several edges. Compare the
            // bands' angular spans by the distance between centres modulo a turn.
            let arc = |(a, b): (f64, f64)| ((a + b) / 2.0, (b - a) / 2.0);
            let (a, da) = arc(self.v);
            let (b, db) = arc(other.v);
            let gap = (a - b * self.frame.z.dot(other.frame.z).signum()).rem_euclid(TAU);
            return (da + db - gap.min(TAU - gap)) * t.minor > tol::LINEAR;
        }
        let span = |ends: [Vec3; 2]| {
            let [x, y] = ends.map(|p| self.surface.project(p).y);
            (x.min(y), x.max(y))
        };
        let (a, b) = (span(self.ends), span(other.ends));
        let scale = match self.surface {
            Surface::Sphere(s) => s.radius,
            _ => 1.0,
        };
        (a.1.min(b.1) - a.0.max(b.0)) * scale > tol::LINEAR
    }

    fn angle(&self, target: Vec3) -> f64 {
        self.frame
            .z
            .dot(self.radial.cross(target))
            .atan2(self.radial.dot(target))
    }

    /// Only a whole circle about the axis can move with the seam. An inclined
    /// circle, a hole or a vertex held by another edge fixes its angle.
    fn free(&self, b: &Brep, f: FaceId) -> bool {
        let [lp] = b.face(f).loops[..] else {
            return false;
        };
        let mut edges = HashSet::default();
        let mut vertices = HashSet::default();
        for &c in &b.lp(lp).coedges {
            let e = b.coedge(c).edge;
            let edge = b.edge(e);
            edges.insert(e);
            vertices.extend([edge.start, edge.end]);
            for &d in b.edge_uses(e) {
                if b.coedge_face(d) == f {
                    continue;
                }
                let Some(Curve::Circle(circle)) = &edge.curve else {
                    return false;
                };
                let z = self.frame.z;
                if b.lp(b.coedge(d).lp).coedges.len() != 1
                    || z.cross(circle.frame.z).norm() > tol::ANGULAR
                    || z.cross(circle.frame.origin - self.frame.origin).norm() > tol::LINEAR
                {
                    return false;
                }
            }
        }
        !b.edge_ids().any(|e| {
            let x = b.edge(e);
            !edges.contains(&e) && (vertices.contains(&x.start) || vertices.contains(&x.end))
        })
    }
}

impl Work<'_> {
    fn seam(&self, fi: usize) -> Option<Seam<'_>> {
        let face = &self.faces[fi];
        let surface = &face.dom.surface;
        let frame = match surface {
            Surface::Cylinder(c) => c.frame,
            Surface::Cone(c) => c.frame,
            Surface::Sphere(s) => s.frame,
            Surface::Torus(t) => t.frame,
            _ => return None,
        };
        let b = self.breps[face.side];
        let lp = b.face(face.id).loops[0];
        let tr = b
            .lp(lp)
            .coedges
            .iter()
            .zip(&face.dom.loops[0])
            .find_map(|(&c, tr)| {
                let uses = b.edge_uses(b.coedge(c).edge);
                (tr.curve.is_some()
                    && uses.len() == 2
                    && uses.iter().all(|&d| b.coedge_face(d) == face.id)
                    && (tr.uv0.x - tr.uv1.x).abs() <= tol::ANGULAR)
                    .then_some(tr)
            })?;
        let p = tr.point(tr.param(0.5)) - frame.origin;
        let radial = (p - frame.z * p.dot(frame.z)).unit()?;
        Some(Seam {
            surface,
            frame,
            radial,
            ends: [tr.point(tr.t0), tr.point(tr.t1)],
            v: (face.dom.lo.y, face.dom.hi.y),
        })
    }

    /// One shaft may fit several sleeves. Give the whole connected set one angle,
    /// preferring the first face's unless a seam is fixed.
    pub(super) fn align_seams(&self, pairs: &[(usize, usize)]) -> Result<HashMap<usize, Brep>> {
        let mut adj: HashMap<usize, Vec<usize>> = HashMap::default();
        for &(fa, fb) in pairs {
            let (Some(a), Some(b)) = (self.seam(fa), self.seam(fb)) else {
                continue;
            };
            if a.frame.z.cross(b.frame.z).norm() > tol::ANGULAR {
                // A turn about a ball's axis cannot move its poles to a socket's.
                // Two whole spheres have already been paired directly.
                if self.closed(fa) || self.closed(fb) {
                    return Err(Error::Unsupported(
                        "a sphere and its seat have different polar axes".into(),
                    ));
                }
                continue;
            }
            if a.overlaps(&b) {
                adj.entry(fa).or_default().push(fb);
                adj.entry(fb).or_default().push(fa);
            }
        }
        let mut moved = HashMap::default();
        for &(first, _) in pairs {
            if !adj.contains_key(&first) {
                continue;
            }
            let mut group = Vec::new();
            let mut queue = vec![first];
            while let Some(fi) = queue.pop() {
                if let Some(next) = adj.remove(&fi) {
                    queue.extend(next);
                    group.push((&self.faces[fi], self.seam(fi).expect("a meridian")));
                }
            }
            let mut target = group[0].1.radial;
            if group
                .iter()
                .all(|(_, seam)| seam.angle(target).abs() <= tol::ANGULAR)
            {
                continue;
            }
            let mut fixed = None;
            for (f, seam) in &group {
                self.ctx.poll()?;
                if !seam.free(self.breps[f.side], f.id) {
                    if fixed.is_some_and(|r| seam.angle(r).abs() > tol::ANGULAR) {
                        return Err(Error::Unsupported(
                            "contact seams fixed at different angles".into(),
                        ));
                    }
                    fixed = Some(seam.radial);
                }
            }
            target = fixed.unwrap_or(target);
            for (f, seam) in group {
                let angle = seam.angle(target);
                if angle.abs() <= tol::ANGULAR {
                    continue;
                }
                let part = moved
                    .entry(f.side)
                    .or_insert_with(|| self.breps[f.side].clone());
                let turn = Transform::rotation(seam.frame.origin, seam.frame.z, angle);
                part.turn_seam(f.id, &turn, angle);
            }
        }
        Ok(moved)
    }
}
