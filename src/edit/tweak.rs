//! Planar faces of a solid moved onto new planes, its topology kept: every vertex goes where the
//! planes of its faces meet and every edge between two planes becomes the line between its new
//! vertices. Drafts and shells of solids bounded by planes are made this way.
//!
//! Only a vertex whose faces are all planes, three or more of them independent, can move, and only
//! straight edges move with it. A move that would need anything else, or that turns a face inside
//! out, is an error, never a solid with faces off their surfaces.

use crate::hash::HashMap;
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, TAU};

use crate::{
    Error, Result, check,
    ctx::Ctx,
    error::invalid,
    geom::{
        Circle, Cone, Curve, Cylinder, Line, Plane, Revolution, Sphere, Surface, Torus,
        revolution_poles,
    },
    math::{Frame, Point3, Transform, Vec2, Vec3},
    numeric::solve_dense,
    tol,
    topo::{Brep, CoedgeSpec, EdgeId, FaceId, PCurve, VertexId},
};

/// The faces round each vertex.
fn vertex_faces(b: &Brep) -> HashMap<VertexId, BTreeSet<FaceId>> {
    let mut out: HashMap<VertexId, BTreeSet<FaceId>> = HashMap::default();
    for f in b.face_ids() {
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.edge(b.coedge(c).edge);
                out.entry(e.start).or_default().insert(f);
                out.entry(e.end).or_default().insert(f);
            }
        }
    }
    out
}

/// The point on every plane `(n, d)`, `n·p = d`, by least squares, when they pin one point.
pub(super) fn meet(planes: &[(Vec3, f64)]) -> Option<Point3> {
    let mut a = vec![0.0; 9];
    let mut r = vec![0.0; 3];
    for &(n, d) in planes {
        let n = n.to_array();
        for i in 0..3 {
            for j in 0..3 {
                a[i * 3 + j] += n[i] * n[j];
            }
            r[i] += n[i] * d;
        }
    }
    let det = a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6])
        + a[2] * (a[3] * a[7] - a[4] * a[6]);
    // Unit normals: a determinant this small leaves the point free along a line, to rounding.
    if det.abs() < 1e-12 {
        return None;
    }
    let x = solve_dense(a, r, 3, 1).ok()?;
    let p = Vec3::new(x[0], x[1], x[2]);
    planes
        .iter()
        .all(|&(n, d)| (n.dot(p) - d).abs() <= tol::LINEAR)
        .then_some(p)
}

fn plane_of(s: &Surface) -> Option<Frame> {
    match s {
        Surface::Plane(p) => Some(p.frame),
        _ => None,
    }
}

pub(super) fn affine_on(frame: &Frame, line: &Line) -> PCurve {
    let l = frame.to_local(line.origin);
    PCurve::Affine {
        origin: Vec2::new(l.x, l.y),
        dir: Vec2::new(line.dir.dot(frame.x), line.dir.dot(frame.y)),
    }
}

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(why.to_string()))
}

/// Refuses to move a face that runs up to where the solid touches itself: moving it would open
/// the contact or push one piece into the other.
fn clear_of_contacts<'a>(b: &Brep, faces: impl IntoIterator<Item = &'a FaceId>) -> Result<()> {
    if crate::check::faces_at_contacts(b, faces.into_iter().copied()).is_empty() {
        return Ok(());
    }
    unsupported("moving a face up to where the solid touches itself")
}

/// `b` with each of `faces` tilted by `angle` about the line where it meets the `neutral` plane, its
/// outward normal turned towards the plane's normal: positive angles narrow the part along it.
/// A complete elliptic extrusion with square ends can be drafted along its axis. Its wall
/// becomes two ruled spline faces carrying the wall's names, split at the major axis.
pub fn draft(b: &Brep, faces: &[FaceId], neutral: &Frame, angle: f64) -> Result<Brep> {
    let hinged = faces.iter().map(|&f| (f, neutral));
    drafted(b, hinged, neutral.z, angle, Some(neutral))
}

/// [`draft`] with a neutral plane for each face and a separate pull direction. Each planar face
/// turns about its line on its neutral plane until its outward unit normal has component
/// `sin(angle)` along the pull. A cylinder along the pull becomes a cone through its circle on the
/// neutral plane. Drafting a cylinder about a plane not square to the pull returns
/// [`Error::Unsupported`]. A complete elliptic extrusion has the same square-plane
/// requirement as a cylinder and must be drafted alone.
pub fn draft_faces(b: &Brep, hinged: &[(FaceId, Frame)], pull: Vec3, angle: f64) -> Result<Brep> {
    let Some((_, first)) = hinged.first() else {
        return invalid("a draft needs a face");
    };
    let Some(k) = pull.unit() else {
        return invalid("a draft needs a pull direction");
    };
    if !angle.is_finite() || angle.abs() >= FRAC_PI_2 {
        return invalid("a draft angle must be strictly between −π/2 and π/2");
    }
    let common = (first.z.dist(k) <= tol::ANGULAR
        && hinged.iter().all(|(_, plane)| plane == first))
    .then_some(first);
    let faces = hinged.iter().map(|(f, plane)| (*f, plane));
    drafted(b, faces, common.map_or(k, |fr| fr.z), angle, common)
}

fn drafted<'a>(
    b: &Brep,
    hinged: impl ExactSizeIterator<Item = (FaceId, &'a Frame)>,
    k: Vec3,
    angle: f64,
    common: Option<&Frame>,
) -> Result<Brep> {
    let single = hinged.len() == 1;
    let mut moved = HashMap::default();
    let mut cones = HashMap::default();
    for (g, neutral) in hinged {
        let square = neutral.z.cross(k).norm() <= tol::ANGULAR;
        let face = b.face(g);
        if single
            && square
            && let Surface::Extrusion(ex) = &face.surface
            && let Curve::Ellipse(ellipse) = &ex.curve
            && ex.dir.cross(k).norm() <= tol::ANGULAR
            && ellipse.frame.z.cross(k).norm() <= tol::ANGULAR
        {
            return elliptic::draft(b, g, ellipse, neutral.origin, k, angle);
        }
        // A cylinder along the pull becomes the cone through its circle on the neutral plane:
        // narrowing along the pull where the material lies inside it, widening a bore.
        if let Surface::Cylinder(c) = &face.surface
            && c.frame.z.cross(k).norm() <= tol::ANGULAR
        {
            if !square {
                return unsupported("drafting a cylinder about a plane not square to the pull");
            }
            let level = (neutral.origin - c.frame.origin).dot(k) / c.frame.z.dot(k);
            let frame = Frame::new(c.frame.origin + c.frame.z * level, k, c.frame.x)?;
            let half_angle = if face.reversed { angle } else { -angle };
            cones.insert(
                g,
                Surface::Cone(Cone {
                    frame,
                    radius: c.radius,
                    half_angle,
                }),
            );
            continue;
        }
        let Some(fr) = plane_of(&face.surface) else {
            return unsupported(&format!("drafting {} face", face.surface.a_kind()));
        };
        if !square {
            let a = if face.reversed { -angle } else { angle };
            moved.insert(g, sloped_hinge(&fr, neutral, k, a)?);
            continue;
        }
        let n = if face.reversed { -fr.z } else { fr.z };
        let (Some(level), Some(up)) = ((n - k * n.dot(k)).unit(), (k - n * n.dot(k)).unit()) else {
            return Err(Error::InvalidInput(
                "a face parallel to the neutral plane has no draft".into(),
            ));
        };
        let hinge = fr.origin + up * ((neutral.origin - fr.origin).dot(k) / up.dot(k));
        let tilted = level * angle.cos() + k * angle.sin();
        let z = if face.reversed { -tilted } else { tilted };
        moved.insert(g, Frame::new(hinge, z, fr.x)?);
    }
    // Where a face closes on the way, walls leaning until they meet, the draft is followed there.
    let mut paths: HashMap<FaceId, through::Path> = HashMap::default();
    for (&g, &to) in &moved {
        let from = plane_of(&b.face(g).surface).expect("drafted planes are planes");
        paths.insert(
            g,
            Box::new(move |s| {
                Ok(Surface::Plane(Plane {
                    frame: through::pencil(&from, &to, s)?,
                }))
            }),
        );
    }
    for (&g, cone) in &cones {
        let Surface::Cone(cone) = cone.clone() else {
            unreachable!("a drafted cylinder is a cone")
        };
        paths.insert(g, Box::new(move |s| Ok(through::opening(&cone, s))));
    }
    let direct = if cones.is_empty() {
        planes_or_faces(b, &moved)
    } else {
        let mut surfaces = cones.clone();
        for (&g, &frame) in &moved {
            surfaces.insert(g, Surface::Plane(Plane { frame }));
        }
        move_faces_pinned(b, &surfaces, &HashMap::default())
    };
    direct.or_else(|e| {
        // A convex solid standing on the neutral plane, its walls leaning in, closes only faces it
        // keeps, for good: the draft is the polyhedron the planes bound, built outright.
        if cones.is_empty()
            && crate::edit::local::direct_allowed()
            && meeting::allowed()
            && let Some(neutral) = common
            && let Some(out) = meeting::drafted(b, &moved, neutral, angle)
        {
            return Ok(out);
        }
        through::through(b, &paths)
            .map(|(out, _)| out)
            .map_err(|_| e)
    })
}

fn sloped_hinge(face: &Frame, neutral: &Frame, k: Vec3, angle: f64) -> Result<Frame> {
    let n = face.z;
    let h = n.cross(neutral.z);
    let length = h.norm();
    if length <= tol::ANGULAR {
        return invalid("a face parallel to the neutral plane has no draft");
    }
    let axis = h / length;
    let distance = (neutral.origin - face.origin).dot(neutral.z) / length;
    let hinge = face.origin + axis.cross(n) * distance;

    // In the plane square to the hinge, only the projection of the pull contributes to the angle.
    let across = k.cross(axis);
    let cos_beta = across.norm();
    if cos_beta <= tol::ANGULAR {
        return invalid("a hinge along the pull has no draft");
    }
    let lift = angle.sin() / cos_beta;
    if lift.abs() >= 1.0 {
        return invalid("the draft angle is too steep for the hinge");
    }
    let out = across / cos_beta;
    let side = out.dot(n);
    if side.abs() <= tol::ANGULAR {
        return invalid("a face that turns as far either way about its hinge has no draft");
    }
    let tilted = out * (1.0 - lift * lift).sqrt().copysign(side) + axis.cross(out) * lift;
    Frame::new(hinge, tilted, axis)
}

/// [`move_planes`], or [`move_faces`] where a curved face meets the moved planes.
pub(crate) fn planes_or_faces(b: &Brep, moved: &HashMap<FaceId, Frame>) -> Result<Brep> {
    match move_planes(b, moved) {
        Err(Error::Unsupported(_)) => {
            let surfaces = moved
                .iter()
                .map(|(&f, &frame)| (f, Surface::Plane(Plane { frame })))
                .collect();
            move_faces_pinned(b, &surfaces, &HashMap::default())
        }
        r => r,
    }
}

/// `b` with each face of `by` moved that far along its outward normal, onto its offset surface;
/// empty where every face closes on the way. A planar end moving inward
/// between perpendicular walls can split as it crosses a hole.
#[allow(clippy::disallowed_types)]
pub fn offset_faces(b: &Brep, by: &std::collections::HashMap<FaceId, f64>) -> Result<Brep> {
    super::twins::offset_faces(&Ctx::NONE, b, by)
}

/// `map`'s entries in a map of the kernel's own, put in by key: a map built by the caller is
/// hashed with the keys of the caller's process, and a pass over it would take its entries in
/// another order in each process.
#[allow(clippy::disallowed_types)]
pub(super) fn fixed<V: Clone>(map: &std::collections::HashMap<FaceId, V>) -> HashMap<FaceId, V> {
    let mut entries: Vec<(FaceId, V)> = map.iter().map(|(&f, v)| (f, v.clone())).collect();
    entries.sort_unstable_by_key(|e| e.0);
    entries.into_iter().collect()
}

/// [`offset_faces`], and the faces of `b` that closed on the way.
pub(crate) fn offset_faces_closing(
    ctx: &Ctx,
    b: &Brep,
    by: &HashMap<FaceId, f64>,
) -> Result<(Brep, Vec<FaceId>)> {
    offset_faces_traced(ctx, b, by).map(|(out, closed, _)| (out, closed))
}

/// [`offset_faces_closing`], and whether the solid kept its topology: its vertices, edges, loops
/// and faces are then `b`'s, one for one in `b`'s order.
pub(crate) fn offset_faces_traced(
    ctx: &Ctx,
    b: &Brep,
    by: &HashMap<FaceId, f64>,
) -> Result<(Brep, Vec<FaceId>, bool)> {
    clear_of_contacts(b, by.keys())?;
    // Where a face closes on the way, a round offset past its radius or a riser between two faces
    // brought level, the offset is followed there.
    offset_kept(b, by)
        .map(|out| (out, Vec::new(), true))
        .or_else(|e| {
            let mut paths: HashMap<FaceId, through::Path> = HashMap::default();
            for (&f, &d) in by {
                let face = b.face(f);
                let natural = if face.reversed { -d } else { d };
                let (surface, bounds) = (face.surface.clone(), face_box(b, f));
                paths.insert(
                    f,
                    Box::new(move |s| match offset_surface(&surface, s * natural) {
                        Err(Error::Unsupported(_)) => offset_fitted(&surface, s * natural, bounds),
                        r => r,
                    }),
                );
            }
            // A face moved through another or past the face it meets is refused as it is: the
            // other ways of building the move would give a solid the move does not describe.
            let refused = |r: Error| match r {
                Error::Canceled | Error::InvalidInput(_) => r,
                _ => e.clone(),
            };
            // A face moved past its radius of curvature, or whose offset runs through itself
            // where distant parts of it come together, has no moved surface at the move's end,
            // however it is followed there: only its slab, trimmed where its parallel crosses
            // itself, builds it.
            if matches!(&e, Error::Unsupported(why) if why == FOLDED || why == CROSSED) {
                return slabbed(ctx, b, by)
                    .map(|out| (out, Vec::new(), false))
                    .map_err(refused);
            }
            let followed = through::through(b, &paths).or_else(|r| match r {
                Error::InvalidInput(_) => Err(r),
                _ => slabbed(ctx, b, by)
                    .map(|out| (out, Vec::new()))
                    .map_err(refused),
            });
            followed.map(|(out, closed)| (out, closed, false))
        })
}

/// [`offset_faces`] as `b` with the slabs of the faces moved out added and those of the faces
/// moved in taken away (Rossignac and Requicha 1986), where moved faces run into faces they did not
/// meet (holes widened until they merge) and the move cannot be followed. That is the moved solid
/// only where every edge a moved face is on keeps the corner the slabs make: a face beside one
/// that stays meets it square, so the slab's side lies on the other face; two faces moved by one
/// distance meet where the slabs leave a sharp corner (moved in at a convex edge, out at a concave
/// one) or tangentially. Otherwise an error.
fn slabbed(ctx: &Ctx, b: &Brep, by: &HashMap<FaceId, f64>) -> Result<Brep> {
    let refuse = || unsupported("moving faces whose slabs do not make the moved solid");
    let convex = crate::pick::convex_edges(b)?;
    let concave = crate::pick::concave_edges(b)?;
    let outward = |f: FaceId, p: Point3| {
        let s = &b.face(f).surface;
        let uv = crate::measure::face_params(b, f, p);
        let n = s.normal(uv.x, uv.y);
        if b.face(f).reversed { -n } else { n }
    };
    for e in b.edge_ids() {
        let uses: Vec<FaceId> = b
            .coedge_ids()
            .filter(|&c| b.coedge(c).edge == e)
            .map(|c| b.coedge_face(c))
            .collect();
        let [f, g] = uses[..] else {
            return refuse();
        };
        let (df, dg) = (
            by.get(&f).copied().unwrap_or(0.0),
            by.get(&g).copied().unwrap_or(0.0),
        );
        if f == g || (df == 0.0 && dg == 0.0) {
            continue;
        }
        let x = b.edge(e);
        let Some(c) = &x.curve else { continue };
        let sharp = if df < 0.0 { &convex } else { &concave };
        let kept = if df != 0.0 && dg != 0.0 {
            df == dg && (sharp.contains(&e) || !convex.contains(&e) && !concave.contains(&e))
        } else {
            (0..=4).all(|k| {
                let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 4.0);
                outward(f, p).dot(outward(g, p)).abs() <= tol::ANGULAR
            })
        };
        if !kept {
            return refuse();
        }
        // The slab's side lies on the face that stays only as far as that face reaches: a face
        // moved further has passed the face it meets. But where every edge of the loop of the
        // face that stays is on a face moved by the same distance (a hole's wall, a band round a
        // plane's outline), the loop moves as a whole and the face reaches it, grown or shrunk,
        // so long as the strip the edge sweeps runs off the face across that loop alone, never
        // over the face.
        if df == 0.0 || dg == 0.0 {
            let (moved, d, stays) = if df != 0.0 { (f, df, g) } else { (g, dg, f) };
            let dom = crate::boolean::face_domain(b, stays);
            // An inward cut can open a hole in a perpendicular wall. Its mouth
            // is not the end of that wall: the slab cuts only the material on
            // either side. Keep the outer boundary and any boss feet as limits.
            let wall = b.face(stays);
            let dom = if d < 0.0
                && by.len() == 1
                && convex.contains(&e)
                && matches!(b.face(moved).surface, Surface::Plane(_))
                && matches!(wall.surface, Surface::Plane(_))
                && wall.loops.len() > 1
            {
                let loops = wall
                    .loops
                    .iter()
                    .zip(dom.loops)
                    .filter_map(|(&lp, trims)| {
                        let opening = lp != wall.loops[0]
                            && b.lp(lp)
                                .coedges
                                .iter()
                                .all(|&c| convex.contains(&b.coedge(c).edge));
                        (!opening).then_some(trims)
                    })
                    .collect();
                crate::boolean::domain::Domain::new(dom.surface, dom.reversed, loops)
            } else {
                dom
            };
            let outside =
                |q: Point3| matches!(dom.locate(q), crate::boolean::domain::Where::Outside);
            let whole = b.face(stays).loops.iter().any(|&lp| {
                let edges: Vec<EdgeId> =
                    b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge).collect();
                edges.contains(&e)
                    && edges.iter().all(|&h| {
                        b.coedge_ids()
                            .filter(|&c| b.coedge(c).edge == h)
                            .map(|c| b.coedge_face(c))
                            .any(|k| k != stays && by.get(&k) == Some(&d))
                    })
            });
            let past = (0..=4).any(|k| {
                let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 4.0);
                let n = outward(moved, p);
                outside(p + n * d)
                    && (!whole || (1..8).any(|j| !outside(p + n * (d * j as f64 / 8.0))))
            });
            if past {
                return Err(Error::InvalidInput(
                    "a face moved past the face it meets".into(),
                ));
            }
        }
    }
    let feature = "moved";
    let mut grow = vec![b.clone()];
    let mut cut = Vec::new();
    // Faces moved by one distance together, so those on one closed extrusion that run round its
    // whole curve between them get the one slab trimmed as a whole ([`super::near::slabs`]).
    let mut distances: Vec<f64> = by.values().copied().filter(|&d| d != 0.0).collect();
    distances.sort_by(f64::total_cmp);
    distances.dedup();
    for d in distances {
        let faces = b.face_ids().filter(|f| by.get(f) == Some(&d));
        let slabs = super::near::slabs(ctx, b, faces, d, feature)?;
        if d > 0.0 {
            grow.extend(slabs);
        } else {
            cut.extend(slabs);
        }
    }
    let grown = crate::boolean::twins::union_all_in(ctx, &grow.iter().collect::<Vec<_>>())?;
    if cut.is_empty() {
        return Ok(grown);
    }
    let cut = crate::boolean::twins::union_all_in(ctx, &cut.iter().collect::<Vec<_>>())?;
    crate::boolean::twins::difference_in(ctx, &grown, &cut)
}

/// [`offset_faces`] with the solid's topology kept.
fn offset_kept(b: &Brep, by: &HashMap<FaceId, f64>) -> Result<Brep> {
    let mut planes = HashMap::default();
    let mut surfaces = HashMap::default();
    // Faces on one surface moved by one distance share one moved surface: fitted on their own,
    // two halves of a curve drawn in two would each get a fit of their own, which meet at a kink
    // where the faces met tangentially. One fit over all their parameter boxes keeps them
    // meeting as they did; where the boxes run round a whole period, it closes on itself.
    let mut shared: Vec<(&Surface, f64, Vec<FaceId>)> = Vec::new();
    for (&f, &d) in by {
        let face = b.face(f);
        let natural = if face.reversed { -d } else { d };
        if let Some(fr) = plane_of(&face.surface) {
            planes.insert(f, fr.translated(fr.z * natural));
        }
        match shared
            .iter_mut()
            .find(|(s, n, _)| *s == &face.surface && *n == natural)
        {
            Some((_, _, faces)) => faces.push(f),
            None => shared.push((&face.surface, natural, vec![f])),
        }
    }
    for (surface, natural, faces) in shared {
        let moved = match offset_surface(surface, natural) {
            Err(Error::Unsupported(_)) => {
                // The union of the faces' parameter boxes.
                let wide = (f64::INFINITY, f64::NEG_INFINITY);
                let (mut u, mut v) = (wide, wide);
                let (mut lo, mut hi) = (
                    Vec2::new(f64::INFINITY, f64::INFINITY),
                    Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
                );
                for &f in &faces {
                    let (fu, fv) = face_box(b, f);
                    u = (u.0.min(fu.0), u.1.max(fu.1));
                    v = (v.0.min(fv.0), v.1.max(fv.1));
                    let (l, h) = face_params(b, f);
                    lo = Vec2::new(lo.x.min(l.x), lo.y.min(l.y));
                    hi = Vec2::new(hi.x.max(h.x), hi.y.max(h.y));
                }
                // The faces' own stretch of the curve they bend along, short of a whole period
                // (round which [`offset_fitted`] looks itself): its offset must not cross itself.
                let along = match surface {
                    Surface::Extrusion(e) => Some(((lo.x, hi.x), e.curve.period())),
                    Surface::Revolution(r) => Some(((lo.y, hi.y), r.curve.period())),
                    _ => None,
                };
                if let Some(((t0, t1), period)) = along
                    && t1 > t0
                    && period.is_none_or(|p| t1 - t0 < p - 1e-9 * p)
                    && parallel_crosses(surface, natural, (t0, t1), false)
                {
                    return unsupported(CROSSED);
                }
                offset_fitted(surface, natural, (u, v))?
            }
            r => r?,
        };
        for f in faces {
            surfaces.insert(f, moved.clone());
        }
    }
    if planes.len() == surfaces.len() {
        return planes_or_faces(b, &planes);
    }
    move_faces_pinned(b, &surfaces, &HashMap::default())
}

/// `b` with each face of `moved` on its new plane, given by a frame whose `z` is the face's new
/// natural normal (on the side of its old one).
pub(crate) fn move_planes(b: &Brep, moved: &HashMap<FaceId, Frame>) -> Result<Brep> {
    clear_of_contacts(b, moved.keys())?;
    for (&f, fr) in moved {
        let Some(old) = plane_of(&b.face(f).surface) else {
            return unsupported("moving a face that is not a plane");
        };
        if old.z.dot(fr.z) <= 0.0 {
            return Err(Error::InvalidInput(
                "a moved plane must face the way the old one did".into(),
            ));
        }
    }
    let frame_of = |f: FaceId| moved.get(&f).copied().or(plane_of(&b.face(f).surface));
    let around = vertex_faces(b);
    let mut out = Brep::new();
    let mut shifted = vec![false; b.vertex_ids().count()];
    let mut verts = Vec::new();
    for v in b.vertex_ids() {
        let faces = around.get(&v).cloned().unwrap_or_default();
        let p = b.vertex(v).point;
        if !faces.iter().any(|f| moved.contains_key(f)) {
            verts.push(out.add_vertex(p));
            continue;
        }
        let mut planes = Vec::new();
        for &f in &faces {
            let Some(fr) = frame_of(f) else {
                return unsupported("moving a corner where a curved face meets the planes");
            };
            planes.push((fr.z, fr.z.dot(fr.origin)));
        }
        let Some(q) = meet(&planes) else {
            return unsupported("moving a corner whose planes do not meet at one point");
        };
        shifted[v.index()] = q.dist(p) > 0.0;
        verts.push(out.add_vertex(q));
    }
    let mut edge_faces: HashMap<EdgeId, Vec<FaceId>> = HashMap::default();
    for f in b.face_ids() {
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                edge_faces.entry(b.coedge(c).edge).or_default().push(f);
            }
        }
    }
    let mut rebuilt = vec![false; b.edge_ids().count()];
    let mut edges = Vec::new();
    for e in b.edge_ids() {
        let x = b.edge(e);
        let (s, t) = (verts[x.start.index()], verts[x.end.index()]);
        let touched = edge_faces
            .get(&e)
            .is_some_and(|fs| fs.iter().any(|f| moved.contains_key(f)))
            || shifted[x.start.index()]
            || shifted[x.end.index()];
        let id = match &x.curve {
            Some(Curve::Line(old)) if touched => {
                let (a, z) = (out.vertex(s).point, out.vertex(t).point);
                let Some((line, len)) = Line::through(a, z) else {
                    return Err(Error::InvalidResult(vec![
                        "a moved edge shrinks to nothing".into(),
                    ]));
                };
                // A face turned inside out both ways keeps its loops' sense, so the checker
                // passes it; its edges are what run backwards.
                if line.dir.dot(old.dir) <= 0.0 {
                    return Err(Error::InvalidResult(vec![
                        "a moved edge runs backwards: a face turns inside out".into(),
                    ]));
                }
                rebuilt[e.index()] = true;
                out.add_edge(Curve::Line(line), (0.0, len), s, t)
            }
            _ if touched => {
                return unsupported("moving a face bounded by a curved edge");
            }
            Some(c) => out.add_edge(c.clone(), x.range, s, t),
            None => out.add_degenerate_edge(s, x.range),
        };
        edges.push(id);
    }
    let mut faces = Vec::new();
    for f in b.face_ids() {
        let face = b.face(f);
        let surface = match moved.get(&f) {
            Some(&frame) => Surface::Plane(Plane { frame }),
            None => face.surface.clone(),
        };
        let plane = plane_of(&surface);
        let nf = out.add_face(surface, face.reversed, face.names.clone());
        for &lp in &face.loops {
            let specs = b
                .lp(lp)
                .coedges
                .iter()
                .map(|&c| {
                    let co = b.coedge(c);
                    let edge = edges[co.edge.index()];
                    let pcurve = match (&out.edge(edge).curve, plane) {
                        (Some(Curve::Line(l)), Some(fr))
                            if rebuilt[co.edge.index()] || moved.contains_key(&f) =>
                        {
                            affine_on(&fr, l)
                        }
                        _ => co.pcurve.clone(),
                    };
                    CoedgeSpec {
                        edge,
                        reversed: co.reversed,
                        pcurve,
                    }
                })
                .collect();
            out.add_loop(nf, specs);
        }
        faces.push((f, nf));
    }
    for sh in b.shell_ids() {
        let ids = b
            .shell(sh)
            .faces
            .iter()
            .map(|f| faces[f.index()].1)
            .collect();
        let _ = out.add_shell(ids);
    }
    for so in b.solid_ids() {
        out.add_solid_of(b.solid(so).shells.clone(), b.solid(so).outer);
    }
    out.pair_radial();
    let issues = check::check(&out);
    if issues.is_empty() {
        Ok(out)
    } else {
        Err(Error::InvalidResult(
            issues.into_iter().map(|i| i.to_string()).collect(),
        ))
    }
}

/// How far a fitted offset may stray from the true one at any point it is checked: a tenth of the
/// linear tolerance, so the edges traced on it keep their own budget.
const OFFSET_FIT: f64 = 0.1 * tol::LINEAR;

/// The most samples along one parameter a fitted offset may take before it is refused.
const OFFSET_SAMPLES: usize = 1 << 13;

/// The derivative of `f` at `t`, by fourth-order differences of step `h`, one-sided where `t` lies
/// within two steps of an end of `(t0, t1)`.
fn derivative(f: &dyn Fn(f64) -> Point3, t: f64, h: f64, (t0, t1): (f64, f64)) -> Vec3 {
    if t - 2.0 * h >= t0 && t + 2.0 * h <= t1 {
        return ((f(t + h) - f(t - h)) * 8.0 - (f(t + 2.0 * h) - f(t - 2.0 * h))) / (12.0 * h);
    }
    let s = if t - 2.0 * h < t0 { h } else { -h };
    let at = |k: f64| f(t + s * k);
    (at(0.0) * -25.0 + at(1.0) * 48.0 - at(2.0) * 36.0 + at(3.0) * 16.0 - at(4.0) * 3.0)
        / (12.0 * s)
}

/// The cubic through `true_at` with its derivative at every node: the nodes are `breaks` (where
/// the curve itself may lose smoothness, so the offset may too) with each piece between them cut
/// evenly, and the pieces doubled until the cubic lies within [`OFFSET_FIT`] of `true_at` at every
/// piece's middle. An open curve may need distinct derivatives at a break.
pub(crate) fn fit_offset_curve(
    true_at: &dyn Fn(f64) -> Point3,
    (t0, t1): (f64, f64),
    period: Option<f64>,
    breaks: &[f64],
) -> Result<crate::geom::BSpline> {
    // A closed curve's offset closes too, and is fitted round its whole period.
    let closed = period.filter(|&p| t1 - t0 >= p - 1e-12);
    let (t0, t1) = match closed {
        Some(p) => (t0, t0 + p),
        None => (t0, t1),
    };
    let mut cuts: Vec<f64> = vec![t0];
    cuts.extend(
        breaks
            .iter()
            .copied()
            .filter(|&b| b > t0 + 1e-12 && b < t1 - 1e-12),
    );
    cuts.push(t1);
    let h = 1e-4 * (t1 - t0) / cuts.len() as f64;
    let mut per = 2;
    while (cuts.len() - 1) * per <= OFFSET_SAMPLES {
        let mut nodes: Vec<f64> = Vec::new();
        for w in cuts.windows(2) {
            for k in 0..per {
                nodes.push(w[0] + (w[1] - w[0]) * k as f64 / per as f64);
            }
        }
        nodes.push(t1);
        let pts: Vec<Point3> = nodes.iter().map(|&t| true_at(t)).collect();
        // At a break the offset's second derivative may jump (a C² spline's curvature has a kink
        // there), and differences across it err by the step times the jump, which no finer fit
        // makes up: there they are taken on one side, as at a closed curve's start, which may be
        // a break.
        let at_break =
            |t: f64| cuts[1..cuts.len() - 1].contains(&t) || (closed.is_some() && t == t0);
        let dirs: Vec<Vec3> = nodes
            .iter()
            .map(|&t| {
                let bounds = if at_break(t) {
                    (t, f64::MAX)
                } else if closed.is_some() {
                    (f64::MIN, f64::MAX)
                } else {
                    (t0, t1)
                };
                derivative(true_at, t, h, bounds)
            })
            .collect();
        let m = nodes.len() - 1;
        let step = |j: usize| nodes[j + 1] - nodes[j];
        let fit = if closed.is_some() {
            // Nodes 0 … m − 1, node m being node 0 a period on.
            let hs: Vec<f64> = (0..m).map(step).collect();
            let minus = |j: usize| pts[j] - dirs[j] * (hs[(j + m - 1) % m] / 3.0);
            let plus = |j: usize| pts[j] + dirs[j] * (hs[j] / 3.0);
            let mut ctrl = vec![plus(m - 1)];
            for j in 0..m {
                ctrl.push(minus(j));
                if j + 1 < m {
                    ctrl.push(plus(j));
                }
            }
            for k in 0..3 {
                ctrl.push(ctrl[k]);
            }
            let n = 2 * m;
            let period = t1 - t0;
            let s = |k: isize| -> f64 {
                let q = k.rem_euclid(n as isize) as usize;
                nodes[q / 2] + period * k.div_euclid(n as isize) as f64
            };
            let knots: Vec<f64> = (-3..=(n as isize + 3)).map(s).collect();
            crate::geom::BSpline::periodic_cubic(knots, ctrl)?
        } else {
            // A C¹ face can have a jump in curvature. Its offset is then
            // only C⁰ in the edge parameter. Keep the two one-sided
            // derivatives and the node itself at a triple knot where
            // using one tangent would move a control point too far.
            let mut full = vec![pts[0]];
            let mut knots = vec![t0; 4];
            for j in 0..m {
                let t = nodes[j + 1];
                let mut incoming = dirs[j + 1];
                let mut split = false;
                if (j + 1) % per == 0 && j + 1 < m {
                    let left = derivative(true_at, t, h, (t0, t));
                    if left.dist(incoming) * step(j) / 3. > OFFSET_FIT {
                        incoming = left;
                        split = true;
                    }
                }
                full.push(pts[j] + dirs[j] * (step(j) / 3.0));
                full.push(pts[j + 1] - incoming * (step(j) / 3.0));
                if j + 1 < m {
                    knots.extend([t, t]);
                    if split {
                        full.push(pts[j + 1]);
                        knots.push(t);
                    }
                }
            }
            full.push(pts[m]);
            knots.extend([t1; 4]);
            crate::geom::BSpline::new(3, knots, full)?
        };
        let worst = nodes
            .windows(2)
            .map(|w| {
                let t = 0.5 * (w[0] + w[1]);
                fit.eval(t).dist(true_at(t))
            })
            .fold(0.0f64, f64::max);
        if worst <= OFFSET_FIT {
            return Ok(fit);
        }
        per *= 2;
    }
    unsupported("offsetting a face whose offset no spline holds to the tolerance")
}

/// Why a face moved past its radius of curvature is not moved onto a fitted offset.
const FOLDED: &str =
    "offsetting a face past its radius of curvature, where its offset loops over itself";

/// Why a face whose offset crosses itself where distant parts of it come together is not moved
/// onto a fitted offset.
const CROSSED: &str =
    "offsetting a face whose offset crosses itself where distant parts of the face come together";

/// Samples along each parameter where [`folds`] looks for the offset running backwards.
const FOLD_SAMPLES: usize = 256;

/// Whether `s` offset by `d` along its natural normal runs backwards somewhere over `(u, v)`:
/// where `d` passes a radius of curvature, the offset's derivative along that parameter turns
/// against the surface's own, `(1 − d·k)` times it, and the offset loops over itself (Farouki and
/// Neff 1990). An extrusion is checked along its curve and a revolution along its meridian, the
/// only directions in which they bend; any other surface along both parameters on a grid.
fn folds(s: &Surface, d: f64, (u, v): ((f64, f64), (f64, f64))) -> bool {
    let mid = Vec2::new(0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
    let at = |a: f64, b: f64| s.eval(a, b) + s.normal_from(a, b, mid) * d;
    // Against the surface's own derivative, the offset's by central differences over a step small
    // beside the span sampled. Where the parameters degenerate, as at a pole, the surface's own
    // derivative vanishes and says nothing.
    let backwards = |a: f64, b: f64, along_u: bool| {
        let (_, su, sv) = s.d1(a, b);
        let (own, h) = if along_u {
            (su, 1e-6 * (u.1 - u.0))
        } else {
            (sv, 1e-6 * (v.1 - v.0))
        };
        if own.norm() <= 1e-9 * (1.0 + d.abs()) {
            return false;
        }
        let moved = if along_u {
            at(a + h, b) - at(a - h, b)
        } else {
            at(a, b + h) - at(a, b - h)
        };
        moved.dot(own) < 0.0
    };
    let steps =
        |(lo, hi): (f64, f64), n: usize| (0..=n).map(move |k| lo + (hi - lo) * k as f64 / n as f64);
    match s {
        Surface::Extrusion(_) => steps(u, FOLD_SAMPLES).any(|a| backwards(a, v.0, true)),
        Surface::Revolution(r) if in_meridian_plane(r) => {
            steps(v, FOLD_SAMPLES).any(|b| backwards(u.0, b, false))
        }
        _ => {
            let n = FOLD_SAMPLES / 8;
            steps(u, n)
                .any(|a| steps(v, n).any(|b| backwards(a, b, true) || backwards(a, b, false)))
        }
    }
}

/// Whether the curve `r` turns lies in one plane through its axis, decided on the points that
/// span it: a line's two, a conic's centre and axes, a spline's control points (it lies in their
/// hull). Then the surface's normal along the curve lies in that plane, square to the curve, and
/// the offset is the revolution of the curve moved along its normal in the plane. A curve off
/// every such plane, as the skew line turned to a hyperboloid, has the surface's normal leave the
/// plane the curve is moved in.
pub(crate) fn in_meridian_plane(r: &Revolution) -> bool {
    r.meridian_radial().is_some()
}

/// The offset of a surface with no exact offset of its own kind, `d` along its natural normal,
/// over `(u, v)` (a face's parameter box, with room): an extrusion's is the extrusion of its
/// curve's offset and a revolution whose turned curve lies in one plane through its axis
/// ([`in_meridian_plane`]) the revolution of its meridian's, so only that curve is fitted; any
/// other surface is fitted in its own spline basis where possible, otherwise as a bicubic through
/// a grid. Every fit is checked against the true offset `p + d·n` inside each span and refined
/// until within [`OFFSET_FIT`]. The meridian's own offset is the surface's only where the
/// meridian lies in its plane.
pub(crate) fn offset_fitted(
    s: &Surface,
    d: f64,
    (u, v): ((f64, f64), (f64, f64)),
) -> Result<Surface> {
    let mid = Vec2::new(0.5 * (u.0 + u.1), 0.5 * (v.0 + v.1));
    let at = |a: f64, b: f64| s.eval(a, b) + s.normal_from(a, b, mid) * d;
    if folds(s, d, (u, v)) {
        return unsupported(FOLDED);
    }
    match s {
        Surface::Extrusion(e) => {
            let breaks = e.curve.breakpoints(u.0, u.1);
            if let Some(period) = e.curve.period()
                && u.1 - u.0 >= period - 1e-9 * period
                && parallel_crosses(s, d, (u.0, u.0 + period), true)
            {
                return unsupported(CROSSED);
            }
            let fit = fit_offset_curve(&|t| at(t, 0.0), u, e.curve.period(), &breaks)?;
            Ok(Surface::Extrusion(Box::new(crate::geom::Extrusion {
                curve: Curve::BSpline(fit),
                dir: e.dir,
            })))
        }
        Surface::Revolution(r) if in_meridian_plane(r) => {
            // The meridian moved along its own normal in its plane, which the surface's normal is
            // along every parallel: at a pole, where the parallels shrink to a point, the surface's
            // normal is not defined by its parameters, but the meridian's still is.
            let mid = 0.5 * (v.0 + v.1);
            let o = r.origin;
            let off = |p: Point3| (p - o) - r.axis * ((p - o).dot(r.axis) / r.axis.norm2());
            let Some(across) = r.axis.cross(off(r.curve.eval(mid))).unit() else {
                return unsupported(
                    "offsetting a revolution whose meridian's middle lies on its axis",
                );
            };
            let normal = |t: f64| r.curve.d1(t).1.cross(across).unit();
            let sign = match normal(mid) {
                Some(n) if n.dot(s.normal(0.0, mid)) < 0.0 => -1.0,
                Some(_) => 1.0,
                None => return unsupported("offsetting a revolution whose meridian stops"),
            };
            let along = |t: f64| {
                let n = normal(t).unwrap_or_else(|| s.normal(0.0, t) * sign);
                r.curve.eval(t) + n * (sign * d)
            };
            let breaks = r.curve.breakpoints(v.0, v.1);
            let fit = fit_offset_curve(&along, v, r.curve.period(), &breaks)?;
            Ok(Surface::Revolution(Box::new(crate::geom::Revolution {
                curve: Curve::BSpline(fit),
                origin: r.origin,
                axis: r.axis,
            })))
        }
        _ => {
            if let Surface::Nurbs(n) = s {
                let covered = |(a, b): (f64, f64), (lo, hi): (f64, f64), period: Option<f64>| {
                    a >= lo && b <= hi || period.is_some_and(|p| b >= a + p)
                };
                let (du, dv) = n.domain();
                if covered(u, du, n.u_period())
                    && covered(v, dv, n.v_period())
                    && let Some(fit) = n.offset_in_own_basis(&at, OFFSET_FIT)
                {
                    return Ok(Surface::Nurbs(Box::new(fit)));
                }
            }
            // The surface's own knots cut the box into blocks: across one the offset's curvature
            // jumps, so an interpolant through it would converge only as h². Each block is fitted
            // on its own and the blocks are joined at triple knots, along the curves both share.
            let cuts = |(lo, hi): (f64, f64), breaks: Vec<f64>| {
                let mut c = vec![lo];
                c.extend(
                    breaks
                        .into_iter()
                        .filter(|&k| k > lo + 1e-12 && k < hi - 1e-12),
                );
                c.push(hi);
                c
            };
            let (ucuts, vcuts) = (
                cuts(u, s.u_breakpoints(u.0, u.1)),
                cuts(v, s.v_breakpoints(v.0, v.1)),
            );
            // Each column of blocks has its own steps across u and each row its own across v, so
            // the rows of a column, and the columns of a row, still share their nodes along each
            // join. A block off the tolerance halves the steps of its column where the fit strays
            // between its u nodes, and of its row where it strays between its v nodes.
            let (mut uper, mut vper) =
                (vec![8usize; ucuts.len() - 1], vec![8usize; vcuts.len() - 1]);
            while uper.iter().sum::<usize>() <= 512 && vper.iter().sum::<usize>() <= 512 {
                // Even steps, each block's end steps halved: a not-a-knot interpolant's error is
                // largest there, and at a block's corner both directions' ends meet.
                let nodes = |c: &[f64], per: &[usize]| -> Vec<Vec<f64>> {
                    c.windows(2)
                        .zip(per)
                        .map(|(w, &per)| {
                            let h = (w[1] - w[0]) / per as f64;
                            let mut n: Vec<f64> = (0..=per).map(|k| w[0] + h * k as f64).collect();
                            n.insert(1, w[0] + 0.5 * h);
                            n.insert(n.len() - 1, w[1] - 0.5 * h);
                            n
                        })
                        .collect()
                };
                let (ubl, vbl) = (nodes(&ucuts, &uper), nodes(&vcuts, &vper));
                let fit = fit_blocks(&at, &ubl, &vbl)?;
                let miss = |a: f64, b: f64| fit.eval(a, b).dist(at(a, b));
                let (mut finer_u, mut finer_v) = (vec![false; uper.len()], vec![false; vper.len()]);
                for (i, us) in ubl.iter().enumerate() {
                    for (j, vs) in vbl.iter().enumerate() {
                        for w in us.windows(2) {
                            for z in vs.windows(2) {
                                let (a, b) = (0.5 * (w[0] + w[1]), 0.5 * (z[0] + z[1]));
                                let (across_u, across_v) = (miss(a, z[0]), miss(w[0], b));
                                // Off only in the middle: the direction that strays more.
                                let middle =
                                    across_u.max(across_v) <= OFFSET_FIT && miss(a, b) > OFFSET_FIT;
                                finer_u[i] |=
                                    across_u > OFFSET_FIT || middle && across_u >= across_v;
                                finer_v[j] |=
                                    across_v > OFFSET_FIT || middle && across_v > across_u;
                            }
                        }
                    }
                }
                if !finer_u.contains(&true) && !finer_v.contains(&true) {
                    return Ok(Surface::Nurbs(Box::new(fit)));
                }
                for (per, finer) in uper
                    .iter_mut()
                    .zip(finer_u)
                    .chain(vper.iter_mut().zip(finer_v))
                {
                    if finer {
                        *per *= 2;
                    }
                }
            }
            unsupported("offsetting a face whose offset no spline holds to the tolerance")
        }
    }
}

/// Whether the offset by `d` of `s`, an extrusion or a revolution whose meridian lies in a plane
/// through its axis, crosses itself over `(t0, t1)` of its curve (round its whole period where
/// `closed`) where distant parts of the curve come within `d` of each other (a neck moved
/// through, a channel's sides moved together), though nowhere past its radius of curvature: its
/// curve moved in the plane square to the extrusion, or its meridian in its half plane, whose
/// crossings are lines or circles the moved surface runs through itself along. The checker does not
/// find a face that crosses itself, so such an offset is not fitted. `false` for any other surface.
fn parallel_crosses(s: &Surface, d: f64, (t0, t1): (f64, f64), closed: bool) -> bool {
    let (curve, fr, at) = match s {
        Surface::Extrusion(e) => {
            let Some(fr) = e
                .dir
                .unit()
                .and_then(|up| Frame::from_axis(e.curve.eval(t0), up).ok())
            else {
                return false;
            };
            (&e.curve, fr, Vec2::new(0.5 * (t0 + t1), 0.0))
        }
        Surface::Revolution(r) if in_meridian_plane(r) => {
            let mid = 0.5 * (t0 + t1);
            let q = r.curve.eval(mid) - r.origin;
            let radial = q - r.axis * (q.dot(r.axis) / r.axis.norm2());
            let (Some(radial), Some(axis)) = (radial.unit(), r.axis.unit()) else {
                return false;
            };
            let Ok(fr) = Frame::new(r.origin, radial.cross(axis), radial) else {
                return false;
            };
            (&r.curve, fr, Vec2::new(0.0, mid))
        }
        _ => return false,
    };
    let flat = |v: Vec3| {
        let l = fr.dir_to_local(v);
        Vec2::new(l.x, l.y)
    };
    let eval = |t: f64| {
        let (p, dp, ddp) = curve.d2(t);
        let l = fr.to_local(p);
        (Vec2::new(l.x, l.y), flat(dp), flat(ddp))
    };
    let breaks = curve.breakpoints(t0, t1);
    let stretch = super::parallel::Stretch {
        eval: &eval,
        start: t0,
        end: t1,
        closed,
        breaks: &breaks,
    };
    // The side the surface's normal, by `d`'s sign, takes from the curve's left, in the middle.
    let n = flat(s.normal(at.x, at.y));
    let side = n.dot(eval(0.5 * (t0 + t1)).1.perp()).signum() * d.signum();
    // Where a near touch of the polyline closes on no crossing, the offset is fitted as before.
    super::parallel::crosses_far(&stretch, side, d.abs()).unwrap_or(false)
}

/// The bicubic through `at` on the grid of every block of `ubl` × `vbl`, the parameter nodes of
/// each block in each direction: each block's tensor-product interpolant (rows through the grid,
/// then columns through the rows' control points), joined to the next at a triple knot. Blocks
/// that meet share their boundary nodes, so their nets agree along the join.
fn fit_blocks(
    at: &dyn Fn(f64, f64) -> Point3,
    ubl: &[Vec<f64>],
    vbl: &[Vec<f64>],
) -> Result<crate::geom::NurbsSurface> {
    use crate::geom::BSpline;
    // One block's knots in each direction and its net, u-major.
    let block = |us: &[f64], vs: &[f64]| -> Result<(Vec<f64>, Vec<f64>, Vec<Point3>)> {
        let mut rows = Vec::with_capacity(vs.len());
        for &b in vs {
            let pts: Vec<Point3> = us.iter().map(|&a| at(a, b)).collect();
            rows.push(BSpline::interpolate_at(&pts, us)?);
        }
        let n = rows[0].control_points().len();
        let mut cols = Vec::with_capacity(n);
        for i in 0..n {
            let pts: Vec<Point3> = rows.iter().map(|r| r.control_points()[i]).collect();
            cols.push(BSpline::interpolate_at(&pts, vs)?);
        }
        let ctrl = cols
            .iter()
            .flat_map(|c| c.control_points().iter().copied())
            .collect();
        Ok((rows[0].knots().to_vec(), cols[0].knots().to_vec(), ctrl))
    };
    // Clamped cubic knot vectors joined end to start, the join's knot kept three times.
    let join = |parts: &[Vec<f64>]| -> Vec<f64> {
        let mut out = Vec::new();
        for (k, p) in parts.iter().enumerate() {
            let from = if k == 0 { 0 } else { 4 };
            let to = if k + 1 == parts.len() {
                p.len()
            } else {
                p.len() - 1
            };
            out.extend_from_slice(&p[from..to]);
        }
        out
    };
    let mut blocks = Vec::new();
    for us in ubl {
        let mut row = Vec::new();
        for vs in vbl {
            row.push(block(us, vs)?);
        }
        blocks.push(row);
    }
    let ku = join(&blocks.iter().map(|r| r[0].0.clone()).collect::<Vec<_>>());
    let kv = join(&blocks[0].iter().map(|b| b.1.clone()).collect::<Vec<_>>());
    let counts: Vec<(usize, usize)> = blocks[0]
        .iter()
        .map(|b| (b.0.len() - 4, b.1.len() - 4))
        .collect();
    let nus: Vec<usize> = blocks.iter().map(|r| r[0].0.len() - 4).collect();
    let nvs: Vec<usize> = counts.iter().map(|c| c.1).collect();
    let nu = nus.iter().sum::<usize>() + 1 - nus.len();
    let nv = nvs.iter().sum::<usize>() + 1 - nvs.len();
    let mut ctrl = vec![Point3::ZERO; nu * nv];
    let mut i0 = 0;
    for (bi, row) in blocks.iter().enumerate() {
        let mut j0 = 0;
        for (bj, (_, _, net)) in row.iter().enumerate() {
            for i in 0..nus[bi] {
                for j in 0..nvs[bj] {
                    ctrl[(i0 + i) * nv + j0 + j] = net[i * nvs[bj] + j];
                }
            }
            j0 += nvs[bj] - 1;
        }
        i0 += nus[bi] - 1;
    }
    crate::geom::NurbsSurface::new((3, 3), (ku, kv), (nu, nv), ctrl, None)
}

/// The least and greatest parameters of `f`'s boundary on its surface, read from its pcurves (a
/// pole's among them).
pub(crate) fn face_params(b: &Brep, f: FaceId) -> (Vec2, Vec2) {
    let face = b.face(f);
    let (mut lo, mut hi) = (
        Vec2::new(f64::INFINITY, f64::INFINITY),
        Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for &lp in &face.loops {
        for &c in &b.lp(lp).coedges {
            for uv in b.coedge_uvs(c, &check::coedge_params(b, c, 16)) {
                lo = Vec2::new(lo.x.min(uv.x), lo.y.min(uv.y));
                hi = Vec2::new(hi.x.max(uv.x), hi.y.max(uv.y));
            }
        }
    }
    (lo, hi)
}

/// The box of `f`'s boundary in its surface's parameters, read from its pcurves (a pole's among
/// them, so a face closing on one spans all of it), each side grown by a tenth of its span so the
/// moved edges stay inside. Along a period the face wraps whole, it is that one period; along one
/// it does not, it may run past the period's ends; otherwise it is held to the surface's domain.
pub(crate) fn face_box(b: &Brep, f: FaceId) -> ((f64, f64), (f64, f64)) {
    let s = &b.face(f).surface;
    let (lo, hi) = face_params(b, f);
    let (du, dv) = match s {
        Surface::Extrusion(e) => (Some(e.curve.domain()), None),
        Surface::Revolution(r) => (None, Some(r.curve.domain())),
        Surface::Nurbs(n) => {
            let (du, dv) = n.domain();
            (Some(du), Some(dv))
        }
        _ => (None, None),
    };
    let side = |a: f64, z: f64, period: Option<f64>, dom: Option<(f64, f64)>| {
        if let Some(p) = period.filter(|&p| z - a >= p - 1e-9 * p) {
            return (a, a + p);
        }
        let m = 0.1 * (z - a).max(1e-6);
        match (period, dom) {
            (None, Some(d)) => ((a - m).max(d.0), (z + m).min(d.1)),
            _ => (a - m, z + m),
        }
    };
    let (u, mut v) = (
        side(lo.x, hi.x, s.u_period(), du),
        side(lo.y, hi.y, s.v_period(), dv),
    );
    // A revolution's meridian is not carried past a pole, where it crosses the axis: beyond it the
    // meridian turns round the axis's other side, where the surface's normal turns over and its
    // offset jumps, which no spline follows. No edge of the face lies past a pole to need room.
    if let Surface::Revolution(r) = s {
        let span = (hi.y - lo.y).abs().max(1e-12);
        let near = 1e-9 * span;
        for pole in revolution_poles(r) {
            let copies = match s.v_period() {
                Some(p) => (-2..=2).map(|k| pole + k as f64 * p).collect(),
                None => vec![pole],
            };
            for q in copies {
                if q <= lo.y + near && q > v.0 {
                    v.0 = q;
                }
                if q >= hi.y - near && q < v.1 {
                    v.1 = q;
                }
            }
        }
    }
    (u, v)
}

/// `s` moved `d` along its natural normal: for planes and the analytic surfaces of revolution the
/// same kind of surface, exactly. A plane moves along its normal; a cylinder's, sphere's or
/// torus's (minor) radius grows by `d`; a cone keeps its angle, its radius at the frame's origin
/// growing by `d·cos a` as the origin moves `−d·sin a` along the axis.
pub(crate) fn offset_surface(s: &Surface, d: f64) -> Result<Surface> {
    let positive = |r: f64, what: &str| {
        if r > tol::LINEAR {
            Ok(r)
        } else {
            Err(Error::InvalidInput(format!(
                "an offset of {d} mm closes a {what} to nothing"
            )))
        }
    };
    Ok(match s {
        Surface::Plane(p) => Surface::Plane(Plane {
            frame: p.frame.translated(p.frame.z * d),
        }),
        Surface::Cylinder(c) => Surface::Cylinder(Cylinder {
            frame: c.frame,
            radius: positive(c.radius + d, "cylinder")?,
        }),
        Surface::Cone(c) => {
            let (sa, ca) = c.half_angle.sin_cos();
            Surface::Cone(Cone {
                frame: c.frame.translated(c.frame.z * (-d * sa)),
                radius: c.radius + d * ca,
                half_angle: c.half_angle,
            })
        }
        Surface::Sphere(sp) => Surface::Sphere(Sphere {
            frame: sp.frame,
            radius: positive(sp.radius + d, "sphere")?,
        }),
        Surface::Torus(t) => Surface::Torus(Torus {
            frame: t.frame,
            major: t.major,
            minor: positive(t.minor + d, "torus")?,
        }),
        other => return unsupported(&format!("offsetting {} face", other.a_kind())),
    })
}

/// The edge `old` over `range` of a face on `from`, carried to `to`, which is `from` moved along
/// its normal keeping its parameters: on a plane, `old` moved with the plane; on an extrusion,
/// where `old` is a line of one `v`, the moved extrusion's curve at that `v`. Returned with its
/// run, which is increasing, and whether it goes the way `old` did. `None` for any other surface,
/// or where `old` is no such line.
fn carried_line(
    from: &Surface,
    to: &Surface,
    old: &Curve,
    (t0, t1): (f64, f64),
) -> Option<(Curve, (f64, f64), bool)> {
    match (from, to) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let shift =
                Transform::translation(p.frame.z * p.frame.z.dot(q.frame.origin - p.frame.origin));
            let c = match old {
                // The other surface it was cut from did not move with the plane.
                Curve::Intersection(ic) => Curve::BSpline(ic.approx.transformed(&shift)),
                _ => old.transformed(&shift),
            };
            Some((c, (t0, t1), true))
        }
        (Surface::Extrusion(e), Surface::Extrusion(m)) if e.dir == m.dir => {
            let at = |k: usize| old.eval(t0 + (t1 - t0) * k as f64 / 8.0);
            let uvs: Vec<Vec2> = (0..=8).map(|k| from.project(at(k))).collect();
            let v = uvs[0].y;
            if uvs.iter().enumerate().any(|(k, uv)| {
                (uv.y - v).abs() * e.dir.norm() > tol::LINEAR
                    || from.eval(uv.x, uv.y).dist(at(k)) > tol::LINEAR
            }) {
                return None;
            }
            // The run of `u` the edge makes, taken the short way round a period at each step.
            let steps: Vec<f64> = uvs
                .windows(2)
                .map(|w| {
                    let d = w[1].x - w[0].x;
                    e.curve
                        .period()
                        .map_or(d, |p| (d + 0.5 * p).rem_euclid(p) - 0.5 * p)
                })
                .collect();
            let along = steps.iter().all(|&d| d > 0.0);
            if !along && !steps.iter().all(|&d| d < 0.0) {
                return None;
            }
            let (u0, u1) = (uvs[0].x, uvs[0].x + steps.iter().sum::<f64>());
            let c = m.curve.transformed(&Transform::translation(m.dir * v));
            Some((c, (u0.min(u1), u0.max(u1)), along))
        }
        _ => None,
    }
}

/// The seam `old` over `range` of a surface of revolution `from` moved to the revolution `to`,
/// where it is a meridian, a line of one `u`: the same parameter line of `to`, which keeps the
/// parameters, as its meridian curve turned to that `u` over the seam's run of `v`. Where the old
/// meridian crosses the axis the seam's points have parameters from either half, and the run is
/// taken on the half the moved meridian holds. `None` where the seam is no meridian, either surface
/// is no revolution, or the run turns the other way and the moved meridian is not a spline that can
/// be run backwards exactly.
fn moved_meridian(
    from: &Surface,
    to: &Surface,
    old: &Curve,
    (t0, t1): (f64, f64),
    closed: bool,
) -> Option<(Curve, (f64, f64))> {
    let (Surface::Revolution(_), Surface::Revolution(r)) = (from, to) else {
        return None;
    };
    if closed {
        return None;
    }
    // Every pair of parameters each of the seam's ends and middle has: on a meridian that crosses
    // the axis a point has one from each half ([`Surface::project_all`]), and the seam is the run
    // of one `u` (wherever it is off the axis; at a pole every `u` names the point) along which
    // `v` goes one way through the middle.
    let pairs: Vec<Vec<Vec2>> = [0.0, 0.5, 1.0]
        .iter()
        .map(|&k| from.project_all(old.eval(t0 + (t1 - t0) * k)))
        .collect();
    let pole = |uv: Vec2| from.line_is_point(uv, false);
    // The runs of one `u` the pairs make, along which `v` goes one way through the middle. On a
    // meridian that crosses the axis the other half's run is the same points with `v` turned the
    // other way: the run along `v` is taken where there is one, which needs no reversing.
    let (lo, hi) = r.curve.domain();
    let held = |v: &[f64; 3]| v.iter().all(|&x| x >= lo - 1e-12 && x <= hi + 1e-12);
    let shifts = from.v_period().map_or(vec![0.0], |p| {
        (-3..=3).map(|k| k as f64 * p).collect::<Vec<f64>>()
    });
    let mut runs: Vec<(f64, [f64; 3])> = Vec::new();
    for &m in pairs[1].iter().filter(|&&m| !pole(m)) {
        let turn = |a: f64| (a - m.x + std::f64::consts::PI).rem_euclid(TAU) - std::f64::consts::PI;
        let on = |uv: &&Vec2| pole(**uv) || turn(uv.x).abs() <= tol::ANGULAR;
        // Each end taken a period nearer the middle: the old surface's period, as the moved one
        // keeps its parameters but may be fitted over less than a turn.
        let near = |mut x: f64| {
            if let Some(p) = from.v_period() {
                while x - m.y > 0.5 * p {
                    x -= p;
                }
                while m.y - x > 0.5 * p {
                    x += p;
                }
            }
            x
        };
        for a in pairs[0].iter().filter(on) {
            for z in pairs[2].iter().filter(on) {
                let v = [near(a.y), m.y, near(z.y)];
                let one_way = (v[0] < v[1] && v[1] < v[2]) || (v[0] > v[1] && v[1] > v[2]);
                // On the half of the meridian the moved one was fitted over. Projection reads a
                // closed meridian's parameter in its first period, where the face's own may lie
                // whole periods off (a groove's ellipse run from −3π/2 to −π/2): the moved
                // meridian was fitted over the face's, so the run is shifted by whole periods
                // onto it.
                if let Some(v) = shifts.iter().map(|&k| v.map(|x| x + k)).find(held)
                    && one_way
                {
                    runs.push((m.x, v));
                }
            }
        }
    }
    let ascending = |v: &[f64; 3]| v[0] < v[1] && v[1] < v[2];
    let (u, v) = runs
        .iter()
        .find(|(_, v)| ascending(v))
        .or(runs.first())
        .copied()?;
    let curve = r
        .curve
        .transformed(&Transform::rotation(r.origin, r.axis, u));
    if v[0] < v[1] && v[1] < v[2] {
        return Some((curve, (v[0], v[2])));
    }
    if v[0] > v[1] && v[1] > v[2] {
        // Run backwards: a spline's reverse, knots mirrored and control points turned round.
        let Curve::BSpline(b) = &curve else {
            return None;
        };
        let (lo, hi) = (b.knots()[0], b.knots()[b.knots().len() - 1]);
        let knots: Vec<f64> = b.knots().iter().rev().map(|k| lo + hi - k).collect();
        let ctrl: Vec<Vec3> = b.control_points().iter().rev().copied().collect();
        let back = crate::geom::BSpline::new(b.degree(), knots, ctrl).ok()?;
        return Some((Curve::BSpline(back), (lo + hi - v[0], lo + hi - v[2])));
    }
    None
}

/// The point nearest `p` on every surface of `on`, by Gauss–Newton steps along their normals:
/// the least move that puts it on all of them where they leave it free (a seam's end on two),
/// their one meeting where three or more pin it.
fn settle(p: Point3, on: &[&Surface]) -> Option<Point3> {
    let mut x = p;
    for _ in 0..60 {
        let rows: Vec<(Vec3, f64)> = on
            .iter()
            .map(|s| {
                let uv = s.project(x);
                let q = s.eval(uv.x, uv.y);
                let n = s.normal(uv.x, uv.y);
                (n, n.dot(q - x))
            })
            .collect();
        if rows.iter().all(|r| r.1.abs() <= 1e-3 * tol::LINEAR) {
            return Some(x);
        }
        // Faces tangent at the point (a round and the wall it runs into) stay tangent when both
        // move by one distance: their rows say the same, and one of them is kept.
        let mut kept: Vec<(Vec3, f64)> = Vec::new();
        for r in rows {
            if !kept.iter().any(|q| q.0.cross(r.0).norm() <= tol::TANGENT) {
                kept.push(r);
            }
        }
        let rows = kept;
        let k = rows.len();
        let step = if k <= 3 {
            // Least norm: x moves by Jᵀy with (J Jᵀ) y = r.
            let mut a = vec![0.0; k * k];
            for i in 0..k {
                for j in 0..k {
                    a[i * k + j] = rows[i].0.dot(rows[j].0);
                }
            }
            let y = solve_dense(a, rows.iter().map(|r| r.1).collect(), k, 1).ok()?;
            rows.iter()
                .zip(&y)
                .fold(Vec3::ZERO, |acc, (r, &yi)| acc + r.0 * yi)
        } else {
            let mut a = vec![0.0; 9];
            let mut rhs = vec![0.0; 3];
            for (n, r) in &rows {
                let n = n.to_array();
                for i in 0..3 {
                    for j in 0..3 {
                        a[i * 3 + j] += n[i] * n[j];
                    }
                    rhs[i] += n[i] * r;
                }
            }
            let s = solve_dense(a, rhs, 3, 1).ok()?;
            Vec3::new(s[0], s[1], s[2])
        };
        if !(step.x.is_finite() && step.y.is_finite() && step.z.is_finite()) {
            return None;
        }
        x += step;
    }
    None
}

/// The point nearest `p` where the two surfaces of `on` meet, for a point [`settle`] cannot move:
/// where they are tangent at `p` (a wall moved off the round it ran into), their normals give its
/// steps one direction and they turn back and forth along it. Points on the faces of `fixed`, which
/// stay where they are, come before the rest.
fn meet_near(b: &Brep, p: Point3, on: &[&Surface], fixed: &[FaceId]) -> Option<Point3> {
    let [s0, s1] = on else { return None };
    let bx = crate::measure::bbox(b);
    let reach = bx.min.dist(bx.max) + 1.0;
    let pad = Vec3::new(reach, reach, reach);
    let region = crate::math::Aabb {
        min: bx.min - pad,
        max: bx.max + pad,
    };
    let crate::boolean::ssi::Ssi::Curves { curves, points } =
        crate::boolean::ssi::intersect(s0, s1, &region, &mut || vec![p]).ok()?
    else {
        return None;
    };
    let domains: Vec<_> = fixed
        .iter()
        .map(|&f| crate::boolean::face_domain(b, f))
        .collect();
    let on_fixed = |q: Point3| {
        domains
            .iter()
            .all(|d| !matches!(d.locate(q), crate::boolean::domain::Where::Outside))
    };
    curves
        .iter()
        .map(|sc| sc.curve.eval(sc.curve.project(p, sc.range.0, sc.range.1)))
        .chain(points)
        .min_by(|q, r| {
            (!on_fixed(*q), q.dist(p))
                .partial_cmp(&(!on_fixed(*r), r.dist(p)))
                .expect("finite")
        })
}

/// The circle through three points, if they are not on a line.
fn circle_through(a: Point3, b: Point3, c: Point3) -> Option<crate::geom::Circle> {
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    let n2 = n.norm2();
    // Relative to the chords, so a circle closing to nothing (a tube's) is still found while small.
    if n2 <= 1e-24 * ab.norm2() * ac.norm2() {
        return None;
    }
    let centre = a + (n.cross(ab) * ac.norm2() + ac.cross(n) * ab.norm2()) * (0.5 / n2);
    let radius = centre.dist(a);
    let frame = Frame::new(centre, n, a - centre).ok()?;
    Some(crate::geom::Circle { frame, radius })
}

fn shared_torus_meridian(a: &Surface, b: &Surface) -> Option<Curve> {
    let (cylinder, torus) = match (a, b) {
        (Surface::Cylinder(c), Surface::Torus(t)) | (Surface::Torus(t), Surface::Cylinder(c)) => {
            (c, t)
        }
        _ => return None,
    };
    let axis = cylinder.frame.z;
    let foot =
        cylinder.frame.origin + axis * (torus.frame.origin - cylinder.frame.origin).dot(axis);
    let local = torus.frame.to_local(foot);
    let radial = (torus.frame.x * local.x + torus.frame.y * local.y).unit()?;
    let centre = torus.frame.origin + radial * torus.major;
    let normal = radial.cross(torus.frame.z);
    // Projection onto a plane normal to the cylinder axis changes the radius by at most
    // the tilt term. The centre and radius differences then bound the gap around the circle.
    let gap = (centre - cylinder.frame.origin).cross(axis).norm()
        + normal.cross(axis).norm() * torus.minor
        + (torus.minor - cylinder.radius).abs();
    (gap <= tol::LINEAR).then_some(Curve::Circle(Circle {
        frame: Frame {
            origin: centre,
            x: radial,
            y: torus.frame.z,
            z: normal,
        },
        radius: torus.minor,
    }))
}

/// The surface parameters of `p` on `s` near `last`, moved by whole periods to continue it.
pub(super) fn near_uv(s: &Surface, p: Point3, last: Option<Vec2>) -> Vec2 {
    // The angle of `p` itself, which turns with it along an edge. The nearest point can lie a half
    // turn round, on a spindle torus's far tube circle: a meridian of a torus grown past its hole
    // would then never reach the axis, and the face would run round the whole tube, not stop at
    // the poles where its tube crosses the axis.
    // A surface of revolution whose meridian crosses its axis gives `p` a pair of parameters from
    // each half of the meridian, the other half's half a turn round and past the face's ends along
    // the meridian: the pair on the half of the last point's is taken.
    if let (Surface::Revolution(_), Some(to)) = (s, last) {
        return s.project_near(p, to);
    }
    let uv = s.project_in_half_plane(p);
    let Some(to) = last else { return uv };
    let shift = |x: f64, t: f64, per: Option<f64>| per.map_or(x, |q| x + ((t - x) / q).round() * q);
    Vec2::new(
        shift(uv.x, to.x, s.u_period()),
        shift(uv.y, to.y, s.v_period()),
    )
}

/// The `v` of the pole of `s` nearest `near`, where `u` runs round the axis and the surface closes
/// on it: a cone's apex, a sphere's pole. `None` for a surface with no such pole in closed form.
fn pole_v(s: &Surface, near: f64) -> Option<f64> {
    match s {
        Surface::Cone(c) if c.half_angle.sin().abs() > tol::ANGULAR => {
            Some(-c.radius / c.half_angle.sin())
        }
        Surface::Sphere(_) => Some(std::f64::consts::FRAC_PI_2.copysign(near)),
        _ => None,
    }
}

/// A pole's pcurve on `from` carried onto the pole of `to`, the surface it moved to: a moved cone's
/// apex lies at another `v` than the old one's.
fn on_pole(from: &Surface, to: &Surface, pcurve: &PCurve) -> PCurve {
    if let PCurve::Affine { origin, dir } = pcurve
        && dir.y == 0.0
        && let (Some(old), Some(new)) = (pole_v(from, origin.y), pole_v(to, origin.y))
        && (origin.y - old).abs() <= 1e-9 * (1.0 + old.abs())
    {
        return PCurve::Affine {
            origin: Vec2::new(origin.x, new),
            dir: *dir,
        };
    }
    pcurve.clone()
}

/// `b` with each face of `moved` on its new surface (natural normal on the side of its old one),
/// its topology kept: every vertex goes where its faces' surfaces meet, and every edge becomes the
/// meeting of its two faces' surfaces between its new vertices (a straight one stays a line where
/// that line lies on both), found in closed form where one exists and traced otherwise.
#[allow(clippy::disallowed_types)]
pub fn move_faces(b: &Brep, moved: &std::collections::HashMap<FaceId, Surface>) -> Result<Brep> {
    move_faces_pinned(b, &fixed(moved), &HashMap::default())
}

/// `b` with each face of `faces` carried by the rigid motion `motion`, as [`move_faces`] puts
/// each on its moved surface. As for [`offset_faces`], an end translated
/// inward between perpendicular walls can split across a hole.
pub fn move_faces_by(b: &Brep, faces: &[FaceId], motion: &Transform) -> Result<Brep> {
    let r = motion.r;
    let dot = |i: usize, j: usize| (0..3).map(|k| r[k][i] * r[k][j]).sum::<f64>();
    let square = (0..3)
        .all(|i| (0..3).all(|j| (dot(i, j) - f64::from(u8::from(i == j))).abs() <= tol::ANGULAR));
    let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    if !square || (det - 1.0).abs() > tol::ANGULAR {
        return invalid("faces move by a rigid motion: a rotation and a shift");
    }
    let moved = faces
        .iter()
        .map(|&f| (f, b.face(f).surface.transformed(motion)))
        .collect();
    move_faces_carried(b, &moved, &HashMap::default(), Some(motion)).or_else(|err| {
        // Translating one plane moves its supporting surface by the normal
        // component alone. A cut through a hole needs a change of topology;
        // use the same wall and travel checks as for an inward offset.
        if let [f] = *faces
            && motion.r == Transform::IDENTITY.r
            && let Surface::Plane(plane) = &b.face(f).surface
        {
            let normal = if b.face(f).reversed {
                -plane.frame.z
            } else {
                plane.frame.z
            };
            let d = motion.t.dot(normal);
            if d < 0.0 && matches!(err, Error::InvalidResult(_)) {
                return slabbed(&Ctx::NONE, b, &HashMap::from_iter([(f, d)])).map_err(|_| err);
            }
        }
        Err(err)
    })
}

/// [`move_faces`], with each vertex of `pins` put at its point where that lies on every new surface
/// at the vertex. A vertex its surfaces leave free to slide (a seam's end, on a circle) otherwise
/// moves the least distance onto them, which keeps how far along the curve it was.
pub(crate) fn move_faces_pinned(
    b: &Brep,
    moved: &HashMap<FaceId, Surface>,
    pins: &HashMap<VertexId, Point3>,
) -> Result<Brep> {
    move_faces_carried(b, moved, pins, None)
}

/// [`move_faces_pinned`], each edge of a face carried by `motion` found through its old middle
/// carried by it too. Settled from where it was, the middle of an arc moved further than its
/// radius lands on the far side of the arc's circle, and the edge would take the rest of it.
fn move_faces_carried(
    b: &Brep,
    moved: &HashMap<FaceId, Surface>,
    pins: &HashMap<VertexId, Point3>,
    motion: Option<&Transform>,
) -> Result<Brep> {
    clear_of_contacts(b, moved.keys())?;
    let surface_of = |f: FaceId| moved.get(&f).unwrap_or(&b.face(f).surface);
    let around = vertex_faces(b);
    let mut edge_faces: HashMap<EdgeId, Vec<FaceId>> = HashMap::default();
    for f in b.face_ids() {
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                edge_faces.entry(b.coedge(c).edge).or_default().push(f);
            }
        }
    }
    // A pole (a degenerate edge's vertex) goes to its surface's new pole exactly: its parameters
    // there are the old ones, while a point settled onto the surface sits off the pole by about √ε
    // in angle, where u is no longer free and projection gives any u at all.
    let mut poles: HashMap<VertexId, Point3> = HashMap::default();
    for c in b.coedge_ids() {
        let co = b.coedge(c);
        let edge = b.edge(co.edge);
        let f = b.coedge_face(c);
        if edge.curve.is_some() || !moved.contains_key(&f) {
            continue;
        }
        if let PCurve::Affine { origin, dir } =
            on_pole(&b.face(f).surface, surface_of(f), &co.pcurve)
        {
            let uv = origin + dir * edge.range.0;
            poles.insert(edge.start, surface_of(f).eval(uv.x, uv.y));
        }
    }
    // The seam of a surface of revolution keeps its meridian. Where only its own face and one other
    // meet at its end, nothing else holds its two ends on one: the end is settled in the meridian's
    // plane, from the point of the moved surface with its old parameters. The plane holds the
    // opposite meridian too, which a point settled on the two faces alone can be nearer.
    let mut meridians: HashMap<VertexId, (Point3, Surface)> = HashMap::default();
    for e in b.edge_ids() {
        let Some(&[f, g]) = edge_faces.get(&e).map(Vec::as_slice) else {
            continue;
        };
        let (from, to) = (&b.face(f).surface, surface_of(f));
        if f != g
            || !matches!(
                to,
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
            )
        {
            continue;
        }
        let x = b.edge(e);
        for v in [x.start, x.end] {
            let uv = from.project(b.vertex(v).point);
            let (p, du, _) = to.d1(uv.x, uv.y);
            if let Ok(frame) = Frame::from_axis(p, du) {
                meridians.insert(v, (p, Surface::Plane(Plane { frame })));
            }
        }
    }
    let mut out = Brep::new();
    let mut shifted = vec![false; b.vertex_ids().count()];
    let mut verts = Vec::new();
    for v in b.vertex_ids() {
        let faces = around.get(&v).cloned().unwrap_or_default();
        let p = b.vertex(v).point;
        if !faces.iter().any(|f| moved.contains_key(f)) {
            verts.push(out.add_vertex(p));
            continue;
        }
        let on: Vec<&Surface> = faces.iter().map(|&f| surface_of(f)).collect();
        // A rigidly carried corner can still lie on all the fixed faces,
        // notably where a moved round stays tangent to a stationary wall.
        let pinned = pins
            .get(&v)
            .or(poles.get(&v))
            .copied()
            .or_else(|| motion.map(|m| m.point(p)))
            .filter(|&q| {
                on.iter()
                    .all(|s| crate::boolean::csi::signed_distance(s, q).abs() <= 1e-2 * tol::LINEAR)
            });
        let fixed: Vec<FaceId> = faces
            .iter()
            .copied()
            .filter(|f| !moved.contains_key(f))
            .collect();
        let on_meridian = || match (&on[..], meridians.get(&v)) {
            ([f, g], Some((from, plane))) => settle(*from, &[f, g, plane]),
            _ => None,
        };
        let Some(q) = pinned
            .or_else(on_meridian)
            .or_else(|| settle(p, &on))
            .or_else(|| meet_near(b, p, &on, &fixed))
        else {
            return unsupported("moving a corner whose faces' new surfaces do not meet near it");
        };
        shifted[v.index()] = q.dist(p) > 0.0;
        verts.push(out.add_vertex(q));
    }
    let mut flipped = vec![false; b.edge_ids().count()];
    let mut rebuilt = vec![false; b.edge_ids().count()];
    let mut edges = Vec::new();
    for e in b.edge_ids() {
        let x = b.edge(e);
        let (s, t) = (verts[x.start.index()], verts[x.end.index()]);
        let mut faces = edge_faces.get(&e).cloned().unwrap_or_default();
        faces.sort();
        faces.dedup();
        let touched = faces.iter().any(|f| moved.contains_key(f))
            || shifted[x.start.index()]
            || shifted[x.end.index()];
        let Some(old) = &x.curve else {
            edges.push(out.add_degenerate_edge(s, x.range));
            continue;
        };
        if !touched {
            edges.push(out.add_edge(old.clone(), x.range, s, t));
            continue;
        }
        rebuilt[e.index()] = true;
        let on: Vec<&Surface> = faces.iter().map(|&f| surface_of(f)).collect();
        let lies_on = |c: &Curve, r: (f64, f64)| {
            (1..8).all(|k| {
                let p = c.eval(r.0 + (r.1 - r.0) * k as f64 / 8.0);
                on.iter()
                    .all(|sf| crate::boolean::csi::signed_distance(sf, p).abs() <= tol::LINEAR)
            })
        };
        let (a, z) = (out.vertex(s).point, out.vertex(t).point);
        if let (Curve::Line(old_line), Some((line, len))) = (old, Line::through(a, z))
            && lies_on(&Curve::Line(line.clone()), (0.0, len))
        {
            if line.dir.dot(old_line.dir) <= 0.0 {
                return Err(Error::InvalidResult(vec![
                    "a moved edge runs backwards: a face turns inside out".into(),
                ]));
            }
            edges.push(out.add_edge(Curve::Line(line), (0.0, len), s, t));
            continue;
        }
        if on.len() != 2 {
            // A seam: the new surface keeps its parameters (a frame kept, a radius grown), so the
            // seam is the same parameter line on it, here a circle through three of its points.
            let (Some(&f), true) = (faces.first(), faces.len() == 1) else {
                return unsupported("moving a curved edge of three faces");
            };
            let (from, to) = (&b.face(f).surface, surface_of(f));
            if let Some((c, (v0, v1))) = moved_meridian(from, to, old, x.range, x.start == x.end) {
                // The moved meridian keeps the old parameters, but its ends are the moved
                // vertices, which the faces beside it may have carried along it (a groove's mouth
                // grown, its corner moving down the groove): the run is taken between them.
                let (lo, hi) = c.domain();
                let span = (v1 - v0).abs();
                let near = |p: Point3, v: f64| {
                    let w = c.project(p, (v - span).max(lo), (v + span).min(hi));
                    (c.eval(w).dist(p) <= tol::LINEAR).then_some(w)
                };
                let range = match (near(a, v0), near(z, v1)) {
                    (Some(w0), Some(w1)) if w0 < w1 => (w0, w1),
                    _ => (v0, v1),
                };
                edges.push(out.add_edge(c, range, s, t));
                continue;
            }
            let moved_at = |k: f64| {
                let q = old.eval(x.range.0 + (x.range.1 - x.range.0) * k);
                let uv = from.project(q);
                to.eval(uv.x, uv.y)
            };
            // Its ends are the moved vertices, which a face beside it may have carried along it.
            let pts = if x.start == x.end {
                [a, moved_at(1.0 / 3.0), moved_at(2.0 / 3.0)]
            } else {
                [a, moved_at(0.5), z]
            };
            let Some(circle) = circle_through(pts[0], pts[1], pts[2]) else {
                return unsupported("moving a seam that is not a circle");
            };
            let c = Curve::Circle(circle);
            for k in [1., 3., 5., 7.] {
                let p = moved_at(k / 8.0);
                if c.eval(c.project(p, 0.0, TAU)).dist(p) > tol::LINEAR {
                    return unsupported("moving a seam that is not a circle");
                }
            }
            let lo = c.project(pts[0], 0.0, TAU);
            let hi = if x.start == x.end {
                lo + TAU
            } else {
                let mut h = c.project(pts[2], 0.0, TAU);
                while h <= lo {
                    h += TAU;
                }
                h
            };
            let (old_mid, old_dir) = old.d1(0.5 * (x.range.0 + x.range.1));
            let _ = old_mid;
            let mid_t = 0.5 * (lo + hi);
            if c.d1(mid_t).1.dot(old_dir) <= 0.0 && x.start != x.end {
                return unsupported("moving a seam that turns the other way");
            }
            edges.push(out.add_edge(c, (lo, hi), s, t));
            continue;
        }
        // The old edge's middle and direction, carried onto both new surfaces.
        let mid_t = 0.5 * (x.range.0 + x.range.1);
        let (old_mid, old_dir) = old.d1(mid_t);
        let fixed: Vec<FaceId> = faces
            .iter()
            .copied()
            .filter(|f| !moved.contains_key(f))
            .collect();
        let (from, old_dir) = match motion {
            Some(m) if fixed.len() < faces.len() => (m.point(old_mid), m.vector(old_dir)),
            _ => (old_mid, old_dir),
        };
        let Some(mid) = settle(from, &on).or_else(|| meet_near(b, from, &on, &fixed)) else {
            return unsupported("moving an edge whose faces' new surfaces do not meet near it");
        };
        // Whether the faces were tangent along the old edge, at its ends and middle.
        let tangent = || {
            [x.range.0, mid_t, x.range.1].iter().all(|&t| {
                let p = old.eval(t);
                let [n, m] = [faces[0], faces[1]].map(|f| {
                    let s = &b.face(f).surface;
                    let uv = s.project(p);
                    s.normal(uv.x, uv.y)
                });
                n.cross(m).norm() <= tol::TANGENT
            })
        };
        // How far each face moved along its outward normal, at the old edge's ends and middle: one
        // distance where the faces moved together.
        let alike = || {
            let gaps: Vec<f64> = [x.range.0, mid_t, x.range.1]
                .iter()
                .flat_map(|&t| {
                    let p = old.eval(t);
                    faces.iter().map(move |&f| {
                        let gap = crate::boolean::csi::signed_distance(surface_of(f), p);
                        if b.face(f).reversed { gap } else { -gap }
                    })
                })
                .collect();
            gaps.iter()
                .all(|g| (g - gaps[0]).abs() <= 1e-2 * tol::LINEAR)
        };
        // An arc along which two faces are tangent (a round and the wall it runs into), moved by one
        // distance, is an arc still, through its moved ends and middle. Their moved surfaces only
        // touch there, and an intersection finds the curve too loosely to run between its vertices.
        if matches!(old, Curve::Circle(_))
            && x.start != x.end
            && tangent()
            && alike()
            && let Some(circle) = circle_through(a, mid, z)
        {
            let c = Curve::Circle(circle);
            let mut end = c.project(z, 0.0, TAU);
            if end <= tol::ANGULAR {
                end += TAU;
            }
            if c.d1(c.project(mid, 0.0, end)).1.dot(old_dir) > 0.0 && lies_on(&c, (0.0, end)) {
                edges.push(out.add_edge(c, (0.0, end), s, t));
                continue;
            }
        }
        // Two faces tangent along the edge, moved by one distance, carry each of its points along
        // their shared normal. A plane, or an extrusion the edge is a line of one `v` on, keeps its
        // parameters as it moves and carries the edge with it. The moved surfaces only touch
        // there, where an intersection finds no curve or a stray piece of one.
        let ends = |along: bool| if along { (s, t) } else { (t, s) };
        let carried = || {
            faces.iter().find_map(|&f| {
                carried_line(&b.face(f).surface, surface_of(f), old, x.range).filter(
                    |(c, (lo, hi), along)| {
                        let (start, end) = ends(*along);
                        c.eval(*lo).dist(out.vertex(start).point) <= tol::LINEAR
                            && c.eval(*hi).dist(out.vertex(end).point) <= tol::LINEAR
                            && lies_on(c, (*lo, *hi))
                    },
                )
            })
        };
        if tangent()
            && alike()
            && let Some((c, range, along)) = carried()
        {
            let (start, end) = ends(along);
            flipped[e.index()] = !along;
            edges.push(out.add_edge(c, range, start, end));
            continue;
        }
        let mut region = old.bbox(x.range.0, x.range.1);
        region.add(a);
        region.add(z);
        region.add(mid);
        let reach = old_mid.dist(mid) + a.dist(b.vertex(x.start).point) + 1.0;
        let pad = Vec3::new(reach, reach, reach);
        let region = crate::math::Aabb {
            min: region.min - pad,
            max: region.max + pad,
        };
        let meridian = if matches!(old, Curve::Circle(_)) {
            shared_torus_meridian(on[0], on[1]).filter(|c| {
                [a, mid, z]
                    .into_iter()
                    .all(|p| c.eval(c.project(p, 0.0, TAU)).dist(p) <= tol::LINEAR)
            })
        } else {
            None
        };
        let intersections;
        let (c, (r0, r1)) = if let Some(c) = &meridian {
            (c, (0.0, TAU))
        } else {
            intersections =
                crate::boolean::ssi::intersect(on[0], on[1], &region, &mut || vec![mid])?;
            let crate::boolean::ssi::Ssi::Curves { curves, .. } = &intersections else {
                return unsupported("moving an edge between faces that come to coincide");
            };
            let Some(best) = curves
                .iter()
                .map(|sc| {
                    let tm = sc.curve.project(mid, sc.range.0, sc.range.1);
                    (sc.curve.eval(tm).dist(mid), sc)
                })
                .filter(|(d, _)| *d <= 10.0 * tol::LINEAR)
                .min_by(|p, q| p.0.total_cmp(&q.0))
                .map(|(_, sc)| sc)
            else {
                return unsupported("moving an edge whose new faces meet nowhere near it");
            };
            (&best.curve, best.range)
        };
        let ts = c.project(a, r0, r1);
        let te = c.project(z, r0, r1);
        let tm = c.project(mid, r0, r1);
        // A closed edge's direction is its turn: moved further than its size, its old middle
        // settles anywhere round the new one, where the tangent can run either way.
        let along = if x.start == x.end {
            let (_, d1, d2) = old.d2(mid_t);
            let (_, e1, e2) = c.d2(tm);
            d1.cross(d2).dot(e1.cross(e2)) > 0.0
        } else {
            c.d1(tm).1.dot(old_dir) > 0.0
        };
        let period = c.period();
        // The stretch from the start vertex to the end one through the middle, in the curve's own
        // direction; where that runs from the end, the edge is laid the other way.
        let span = |from: f64, to: f64| -> (f64, f64) {
            match period {
                Some(p) => {
                    let mut hi = to;
                    while hi <= from + 1e-12 {
                        hi += p;
                    }
                    while hi - from > p + 1e-12 {
                        hi -= p;
                    }
                    (from, hi)
                }
                None => (from, to),
            }
        };
        let closed = x.start == x.end;
        let (lo, hi, start, end) = if along {
            let (lo, hi) = if closed {
                (ts, ts + period.unwrap_or(r1 - r0))
            } else {
                span(ts, te)
            };
            (lo, hi, s, t)
        } else {
            let (lo, hi) = if closed {
                (ts, ts + period.unwrap_or(r1 - r0))
            } else {
                span(te, ts)
            };
            flipped[e.index()] = true;
            (lo, hi, t, s)
        };
        if hi - lo <= 0.0
            || c.eval(lo).dist(out.vertex(start).point) > tol::LINEAR
            || c.eval(hi).dist(out.vertex(end).point) > tol::LINEAR
        {
            return unsupported("moving an edge whose new curve does not run between its vertices");
        }
        edges.push(out.add_edge(c.clone(), (lo, hi), start, end));
    }
    let mut faces = Vec::new();
    for f in b.face_ids() {
        let face = b.face(f);
        let surface = surface_of(f).clone();
        // A loop with anything rebuilt is re-seeded whole, so its parameters run on unbroken.
        let changed = moved.contains_key(&f)
            || face.loops.iter().any(|&lp| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .any(|&c| rebuilt[b.coedge(c).edge.index()])
            });
        let nf = out.add_face(surface.clone(), face.reversed, face.names.clone());
        let mut same = !changed;
        for &lp in &face.loops {
            // The loop starts where it did: a moved surface keeps its parameters, so the old
            // start places a periodic u on the right side of the period.
            let mut last: Option<Vec2> = b.lp(lp).coedges.first().map(|&c| {
                let ts = check::coedge_params(b, c, 1);
                b.coedge_uvs(c, &ts[..1])[0]
            });
            let specs = b
                .lp(lp)
                .coedges
                .iter()
                .map(|&c| {
                    let co = b.coedge(c);
                    let edge = edges[co.edge.index()];
                    let reversed = co.reversed != flipped[co.edge.index()];
                    let x = out.edge(edge);
                    // A degenerate edge (a pole) keeps its own line across the parameter plane,
                    // and the next coedge carries on from its end.
                    if x.curve.is_none() {
                        let pcurve = on_pole(&face.surface, &surface, &co.pcurve);
                        if let PCurve::Affine { origin, dir } = &pcurve {
                            let t = if reversed { x.range.0 } else { x.range.1 };
                            last = Some(*origin + *dir * t);
                        }
                        return CoedgeSpec {
                            edge,
                            reversed,
                            pcurve,
                        };
                    }
                    let pcurve = if changed || rebuilt[co.edge.index()] {
                        let from = if reversed { x.end } else { x.start };
                        let mut seed = near_uv(&surface, out.vertex(from).point, last);
                        if let Some(cv) = &x.curve {
                            let (t0, t1) = if reversed {
                                (x.range.1, x.range.0)
                            } else {
                                x.range
                            };
                            // As the pcurve itself reads its start: at a pole, the u the edge
                            // leaves it by, not whatever projecting the pole gives.
                            let hint = last.unwrap_or(seed);
                            seed = crate::topo::pcurve::project_on(&surface, cv, t0, t1, hint);
                        }
                        let mut uv = seed;
                        if let Some(cv) = &x.curve {
                            let (t0, t1) = if reversed {
                                (x.range.1, x.range.0)
                            } else {
                                x.range
                            };
                            for k in 1..=32 {
                                let p = cv.eval(t0 + (t1 - t0) * k as f64 / 32.0);
                                uv = near_uv(&surface, p, Some(uv));
                            }
                        }
                        last = Some(uv);
                        PCurve::Projected { seed }
                    } else {
                        co.pcurve.clone()
                    };
                    CoedgeSpec {
                        edge,
                        reversed,
                        pcurve,
                    }
                })
                .collect::<Vec<CoedgeSpec>>();
            same = same
                && specs.iter().zip(&b.lp(lp).coedges).all(|(spec, &c)| {
                    let x = b.edge(b.coedge(c).edge);
                    spec.pcurve == b.coedge(c).pcurve
                        && !shifted[x.start.index()]
                        && !shifted[x.end.index()]
                });
            out.add_loop(nf, specs);
        }
        // A face neither moved nor beside an edge rebuilt is the old face exactly: its surface,
        // its loops' coedges in their order and sense on edges of the same curves and ranges
        // between vertices that, as compared, did not move, with the same pcurves. So it keeps
        // what was worked out about it, and the check below reads that as it does for a face a
        // boolean passes through uncut.
        if same && keep_memos() {
            out.share_memo(nf, b.shared_memo(f));
        }
        faces.push((f, nf));
    }
    for sh in b.shell_ids() {
        let ids = b
            .shell(sh)
            .faces
            .iter()
            .map(|f| faces[f.index()].1)
            .collect();
        let _ = out.add_shell(ids);
    }
    for so in b.solid_ids() {
        out.add_solid_of(b.solid(so).shells.clone(), b.solid(so).outer);
    }
    out.pair_radial();
    let issues = check::check(&out);
    if issues.is_empty() {
        Ok(out)
    } else {
        Err(Error::InvalidResult(
            issues.into_iter().map(|i| i.to_string()).collect(),
        ))
    }
}

#[cfg(test)]
thread_local! {
    /// Builds this thread's moved faces with fresh memos, in tests, so the faces a move leaves as
    /// they were can be held to what they give without the memos they keep.
    static FRESH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a face the move leaves as it was keeps its memo.
fn keep_memos() -> bool {
    #[cfg(test)]
    {
        !FRESH.get()
    }
    #[cfg(not(test))]
    {
        true
    }
}

mod elliptic;
mod meeting;
#[cfg(test)]
mod tests;
mod through;
