//! Blends built as faces and sewn into the body (D. J. Jackson, "Boundary representation
//! modelling with local tolerances", Solid Modeling '95, section 5): each piece's blend faces
//! are taken whole from its swept tool, whose sides lie on the two faces its edge joins, so the
//! contact curves where the blend leaves those faces are the tool's own edges, exact by
//! construction. The faces the edge joins give up the edge for those contact curves, every other
//! edge at the edge's ends is cut back to where a contact curve meets it, and a face the blend ends
//! on takes the tool's end section in place of its corner. Nothing is intersected: every curve and
//! point is one the sweep made or one already on the body. Where two rounds on one axis meet
//! along the face between them, as a full round's do, their contact curves are one edge and that
//! face is gone; a piece its corner balls take whole has no tool, and the two balls are one patch.
//! Where the pieces do not close up that way, the caller cuts the tools instead.

use crate::hash::HashMap;
use std::collections::BTreeSet;

use super::{Ball, Picked, SIDES, run::Beyond};
use crate::{
    boolean::{
        csi::{curve_curve, curve_curve_near, curve_distance, signed_distance},
        same_domain, unify,
    },
    check,
    geom::{Curve, Surface},
    math::{Aabb, Point3, Vec2, Vec3},
    tol,
    topo::{Brep, CoedgeId, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

/// Why a blend cannot be sewn where one of its vertices lands on one of the body's: sewn there
/// only where the blend takes an edge of the body whole up to that vertex, as a round's contact
/// through a ball's pole takes the seam, and elsewhere the face would pinch at it.
pub(super) const ON_BODY_VERTEX: &str = "a blend that ends on a vertex of the body";

/// What a face of a piece's tool is.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Role {
    Blend,
    /// A blend face of another piece sharing the tool, across a crease.
    Other,
    /// The side swept along the picked edge's face `k`.
    Side(usize),
    /// An end of the piece: square to its edge, or the surface it was trimmed by.
    Cap,
}

/// The name that marks a tool's blend and side faces with their piece, so pieces whose tools are
/// joined into one keep them apart.
const PIECE: &str = "#piece";

/// Piece `i`'s tool with its blend faces marked `i` and its side `k` marked `i_k`.
pub(super) fn marked(mut tool: Brep, i: usize) -> Brep {
    for f in tool.face_ids().collect::<Vec<_>>() {
        let mut names = tool.face(f).names.clone();
        let mark = if names.iter().any(|n| n.face == "blend") {
            format!("{i}")
        } else if let Some(k) = SIDES
            .iter()
            .position(|s| names.iter().any(|n| n.face == *s))
        {
            format!("{i}_{k}")
        } else {
            continue;
        };
        names.insert(FaceName::new(PIECE, mark));
        tool.set_face_names(f, names);
    }
    tool
}

fn role(tool: &Brep, f: FaceId, i: usize) -> Role {
    let names = &tool.face(f).names;
    let marked = |m: String| names.iter().any(|n| n.feature == PIECE && n.face == m);
    if names.iter().any(|n| n.face == "blend") {
        if marked(format!("{i}")) {
            Role::Blend
        } else {
            Role::Other
        }
    } else if let Some(k) = (0..SIDES.len()).find(|k| marked(format!("{i}_{k}"))) {
        Role::Side(k)
    } else {
        Role::Cap
    }
}

/// What an edge of a piece's blend faces is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Use {
    /// Where the blend leaves the picked edge's face `k`.
    Contact(usize),
    /// Where the blend ends, on a face of the body or on the next piece's end.
    Cross,
    /// Between two blend faces of the piece, or a blend face's seam.
    Inner,
    /// A point the blend narrows to on its edge's axis.
    Pole,
}

/// A piece's blend faces and how each of their edges is used.
struct Parts {
    blends: Vec<FaceId>,
    uses: Vec<(EdgeId, Use)>,
}

/// Piece `i`'s blend faces in its tool, which other pieces' blends may share.
fn parts(tool: &Brep, i: usize) -> Option<Parts> {
    let mut faces_of: HashMap<EdgeId, Vec<FaceId>> = HashMap::default();
    for c in tool.coedge_ids() {
        faces_of
            .entry(tool.coedge(c).edge)
            .or_default()
            .push(tool.coedge_face(c));
    }
    let role = |f: FaceId| role(tool, f, i);
    let blends: Vec<FaceId> = tool
        .face_ids()
        .filter(|&f| role(f) == Role::Blend)
        .collect();
    let mut uses: Vec<(EdgeId, Use)> = Vec::new();
    for &f in &blends {
        for &lp in &tool.face(f).loops {
            for &c in &tool.lp(lp).coedges {
                let e = tool.coedge(c).edge;
                if uses.iter().any(|u| u.0 == e) {
                    continue;
                }
                if tool.edge(e).curve.is_none() {
                    uses.push((e, Use::Pole));
                    continue;
                }
                let roles: Vec<Role> = faces_of[&e].iter().map(|&g| role(g)).collect();
                let u = match roles.as_slice() {
                    [Role::Blend, Role::Blend | Role::Other] | [Role::Other, Role::Blend] => {
                        Use::Inner
                    }
                    [Role::Blend, Role::Side(k)] | [Role::Side(k), Role::Blend] => Use::Contact(*k),
                    [Role::Blend, Role::Cap] | [Role::Cap, Role::Blend] => Use::Cross,
                    _ => return None,
                };
                uses.push((e, u));
            }
        }
    }
    (!blends.is_empty()).then_some(Parts { blends, uses })
}

/// The patch where the ball swings round a sharp edge between two pieces bent the other way
/// ([`super::corner::sharp`]): the two pieces, and the corner tool whose `patch` face it is.
pub(super) struct Swing {
    pub pieces: [usize; 2],
    pub tool: Brep,
}

/// One of the result's edges standing for a tool's edge: whether it runs the other way, and
/// whether it is the tool's edge itself, so the tool's pcurves hold for it.
#[derive(Clone, Copy)]
struct Mapped {
    edge: EdgeId,
    flipped: bool,
    own: bool,
}

/// The blend sewn into `body`: every piece's blend faces, named `names[i]`, facing out of the body
/// when the piece is `convex[i]`, cut away from it, and into it otherwise; or why it could not be.
/// A piece with no tool has no faces. Each of `swings` closes the corner between its two pieces
/// with its patch, named as both pieces are.
#[allow(clippy::too_many_arguments)]
pub(super) fn sewn(
    body: &Brep,
    picked: &[Picked],
    tools: &[Option<Brep>],
    beyond: &[[Beyond; 2]],
    convex: &[bool],
    names: &[BTreeSet<FaceName>],
    balls: &[(Vec<usize>, Ball)],
    swings: &[Swing],
    feature: &str,
) -> Result<Brep, String> {
    let parts: Vec<Parts> = tools
        .iter()
        .enumerate()
        .map(|(i, t)| match t {
            Some(t) => parts(t, i),
            None => Some(Parts {
                blends: Vec::new(),
                uses: Vec::new(),
            }),
        })
        .collect::<Option<_>>()
        .ok_or("a tool whose blend faces meet it other than at its sides and ends")?;
    let hosts: Vec<usize> = (0..tools.len()).collect();
    sewn_parts(
        body, picked, tools, parts, &hosts, false, beyond, convex, names, balls, swings, feature,
    )
}

/// [`sewn`] of pieces each built as its blend face alone ([`super::strip`]), which ends on
/// nothing past its own edge and closes no corner with a ball. Piece `i` lies on the strip of
/// piece `hosts[i]`, and has none where that is another piece.
pub(super) fn sewn_strips(
    body: &Brep,
    picked: &[Picked],
    strips: Vec<Option<super::strip::Strip>>,
    hosts: &[usize],
    convex: &[bool],
    names: &[BTreeSet<FaceName>],
    feature: &str,
) -> Result<Brep, String> {
    let mut tools = Vec::with_capacity(strips.len());
    let mut parts = Vec::with_capacity(strips.len());
    for strip in strips {
        let (face, uses) = match strip {
            Some(strip) => (Some(strip.face), strip.uses),
            None => (None, Vec::new()),
        };
        parts.push(Parts {
            blends: face.iter().flat_map(Brep::face_ids).collect(),
            uses,
        });
        tools.push(face);
    }
    let beyond = vec![[Beyond::default(), Beyond::default()]; tools.len()];
    sewn_parts(
        body,
        picked,
        &tools,
        parts,
        hosts,
        true,
        &beyond,
        convex,
        names,
        &[],
        &[],
        feature,
    )
}

#[allow(clippy::too_many_arguments)]
fn sewn_parts(
    body: &Brep,
    picked: &[Picked],
    tools: &[Option<Brep>],
    parts: Vec<Parts>,
    hosts: &[usize],
    alone: bool,
    beyond: &[[Beyond; 2]],
    convex: &[bool],
    names: &[BTreeSet<FaceName>],
    balls: &[(Vec<usize>, Ball)],
    swings: &[Swing],
    feature: &str,
) -> Result<Brep, String> {
    if body.has_tolerances() {
        return Err("a body with local tolerances".into());
    }
    let picked_of: HashMap<EdgeId, usize> = picked
        .iter()
        .enumerate()
        .map(|(i, pk)| (pk.edge, i))
        .collect();
    // The body's vertices the blend takes away, each with the pieces that take it.
    let mut gone: BTreeSet<VertexId> = BTreeSet::new();
    let mut near: HashMap<VertexId, BTreeSet<usize>> = HashMap::default();
    for (i, pk) in picked.iter().enumerate() {
        let e = body.edge(pk.edge);
        for v in [e.start, e.end] {
            gone.insert(v);
            near.entry(v).or_default().insert(i);
        }
    }
    let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
    for (i, b) in beyond.iter().enumerate() {
        for bk in b {
            for &w in &bk.gone {
                gone.insert(w);
                near.entry(w).or_default().insert(i);
            }
            dropped.extend(bk.dropped.iter().copied());
        }
    }

    swallow(
        body,
        picked,
        tools,
        &parts,
        hosts,
        &picked_of,
        &mut gone,
        &mut near,
        &mut dropped,
    );

    let mut out = Brep::new();
    let mut vmap: Vec<Option<VertexId>> = vec![None; body.vertex_ids().count()];
    for v in body.vertex_ids() {
        if !gone.contains(&v) {
            vmap[v.index()] = Some(out.add_vertex(body.vertex(v).point));
        }
    }

    // The tools' vertices, one wherever two pieces' ends meet: ends within the tolerance of the
    // first end found there, read with its few ulps to spare, as two strips' contacts exactly the
    // tolerance apart are. The vertex stands in the middle of the box of its ends, so that each
    // edge ending there ends within the tolerance of it as computed, however the gap rounds.
    // A swing's patch whose two pieces' contacts on the edge come nearer than the checker's reach
    // has one vertex for both, halfway, its tolerance reaching both: their ends gather there.
    let mut found: Vec<(Point3, Point3, Point3)> = Vec::new();
    let mut reach: Vec<f64> = Vec::new();
    for sw in swings {
        for v in sw.tool.vertex_ids() {
            let t = sw.tool.vertex_tolerance(v);
            if t > tol::LINEAR {
                let p = sw.tool.vertex(v).point;
                found.push((p, p, p));
                reach.push(t);
            }
        }
    }
    let mut tvfound: Vec<HashMap<VertexId, usize>> = vec![HashMap::default(); tools.len()];
    for (i, tool) in tools.iter().enumerate() {
        let Some(tool) = tool else { continue };
        for &(e, _) in &parts[i].uses {
            let edge = tool.edge(e);
            for v in [edge.start, edge.end] {
                if tvfound[i].contains_key(&v) {
                    continue;
                }
                let p = tool.vertex(v).point;
                let within = |k: usize| reach.get(k).copied().unwrap_or(tol::LINEAR);
                let k = match (0..found.len())
                    .find(|&k| tol::within(found[k].0.dist(p), within(k), p))
                {
                    Some(k) => {
                        let (_, lo, hi) = &mut found[k];
                        *lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                        *hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
                        k
                    }
                    None => {
                        found.push((p, p, p));
                        found.len() - 1
                    }
                };
                tvfound[i].insert(v, k);
            }
        }
    }
    // A blend's vertex on one of the body's is that vertex, where the blend takes an edge whole
    // from its end to it, as checked below.
    let mut landed: BTreeSet<VertexId> = BTreeSet::new();
    let pool: Vec<VertexId> = found
        .iter()
        .enumerate()
        .map(|(k, &(_, lo, hi))| {
            let p = lo + (hi - lo) * 0.5;
            // The farthest the box of the gathered ends reaches from `q`: every end lies within it.
            let spread = |q: Point3| {
                let far = |a: f64, b: f64, x: f64| (x - a).abs().max((x - b).abs());
                Vec3::new(
                    far(lo.x, hi.x, q.x),
                    far(lo.y, hi.y, q.y),
                    far(lo.z, hi.z, q.z),
                )
                .norm()
            };
            if let Some(v) = vmap
                .iter()
                .flatten()
                .copied()
                .find(|&v| spread(out.vertex(v).point) <= tol::LINEAR)
            {
                landed.insert(v);
                return v;
            }
            let v = out.add_vertex(p);
            if let Some(&t) = reach.get(k) {
                out.set_vertex_tolerance(v, t);
            }
            v
        })
        .collect();
    let tvmap: Vec<HashMap<VertexId, VertexId>> = tvfound
        .into_iter()
        .map(|m| m.into_iter().map(|(v, k)| (v, pool[k])).collect())
        .collect();
    let points: Vec<BTreeSet<VertexId>> = hosts
        .iter()
        .map(|&h| tvmap[h].values().copied().collect())
        .collect();

    // Every other edge at a blend's end is cut back to where a contact curve meets it, or runs on
    // to it past the end where the blend opens the face beyond.
    // Where a blend's vertex lands on one of the body's, any edge that cannot be cut back
    // beside it is that landing's to refuse: the tools take such a blend.
    let refused = |why: String| {
        if landed.is_empty() {
            why
        } else {
            ON_BODY_VERTEX.to_string()
        }
    };
    let mut taken: BTreeSet<VertexId> = BTreeSet::new();
    let mut ranges: Vec<(f64, f64)> = body.edge_ids().map(|e| body.edge(e).range).collect();
    let mut ends: Vec<[Option<VertexId>; 2]> = body
        .edge_ids()
        .map(|e| {
            let x = body.edge(e);
            [vmap[x.start.index()], vmap[x.end.index()]]
        })
        .collect();
    for e in body.edge_ids() {
        if picked_of.contains_key(&e) || dropped.contains(&e) {
            continue;
        }
        let edge = body.edge(e);
        let at = [gone.contains(&edge.start), gone.contains(&edge.end)];
        if !at[0] && !at[1] {
            continue;
        }
        let Some(curve) = &edge.curve else {
            // At a pole in the middle of a selected chain the degenerate
            // edge only connects the two sides of the surface's chart.
            // Both contacts leave the pole, so no part of that edge remains.
            if edge.start == edge.end
                && near[&edge.start].len() == 2
                && body.edge_ids().all(|d| {
                    let x = body.edge(d);
                    d == e
                        || (x.start != edge.start && x.end != edge.start)
                        || picked_of.contains_key(&d)
                })
            {
                dropped.insert(e);
                continue;
            }
            return Err(refused("a degenerate edge at a blend's end".into()));
        };
        if edge.start == edge.end {
            return Err(refused("a closed edge through a blend's end".into()));
        }
        for (k, &cut) in at.iter().enumerate() {
            if !cut {
                continue;
            }
            let v = if k == 0 { edge.start } else { edge.end };
            let corner = body.vertex(v).point;
            let candidates: BTreeSet<VertexId> = near[&v]
                .iter()
                .flat_map(|&i| points[i].iter().copied())
                .collect();
            let on = |range: (f64, f64)| -> Vec<(VertexId, f64)> {
                candidates
                    .iter()
                    .filter_map(|&w| {
                        let p = out.vertex(w).point;
                        let (d, t) = curve_distance(curve, range, p);
                        (d <= tol::LINEAR && p.dist(corner) > tol::LINEAR).then_some((w, t))
                    })
                    .collect()
            };
            let mut hits = on(edge.range);
            // Where the face the blend ends on turns more than a half turn at the corner, the end
            // section opens it past the corner, and the edge between it and the blend's own face
            // runs on to the section.
            let span = edge.range.1 - edge.range.0;
            let more = match curve {
                Curve::Line(_) => Some(1e3 * span.max(1.0)),
                Curve::Circle(_) => Some(std::f64::consts::TAU - span),
                _ => None,
            };
            if let Some(more) = more.filter(|_| hits.is_empty()) {
                let past = if k == 0 {
                    (edge.range.0 - more, edge.range.0)
                } else {
                    (edge.range.1, edge.range.1 + more)
                };
                hits = on(past);
            }
            let Some(&(w, t)) = hits.first() else {
                return Err(refused(format!(
                    "{} edge at a blend's end at ({:.3}, {:.3}, {:.3}) that no contact curve \
                     meets",
                    curve.a_kind(),
                    corner.x,
                    corner.y,
                    corner.z
                )));
            };
            // Strips that cross past a corner at nearly one height bring two of their corners
            // to this edge within the tolerance: it ends at the farther, where the higher strip's
            // contact does, and the strip's own end runs on from there to the nearer.
            // So do the two pieces a ball swings between on a sphere, its contact climbing the
            // edge between theirs: the edge ends at the farther, the patch running on beside the
            // other wall from there to the nearer.
            let swung = swings
                .iter()
                .any(|sw| sw.pieces.iter().all(|k| near[&v].contains(k)));
            let (w, t) = if hits.iter().any(|h| h.0 != w) {
                if !alone && !swung {
                    return Err(refused(
                        "an edge at a blend's end that two contact curves meet".into(),
                    ));
                }
                let far = |h: &&(VertexId, f64)| out.vertex(h.0).point.dist(corner);
                *hits
                    .iter()
                    .max_by(|a, b| far(a).total_cmp(&far(b)))
                    .expect("two hits")
            } else {
                (w, t)
            };
            ends[e.index()][k] = Some(w);
            if k == 0 {
                ranges[e.index()].0 = t;
            } else {
                ranges[e.index()].1 = t;
            }
        }
        let (t0, t1) = ranges[e.index()];
        let speed = curve.d1(0.5 * (t0 + t1)).1.norm().max(1e-300);
        // Cut back from both ends to the one point where the blends at its ends meet, it is gone.
        let [a, b] = ends[e.index()];
        if at[0] && at[1] && a == b && (t1 - t0).abs() * speed <= tol::LINEAR {
            dropped.insert(e);
            continue;
        }
        // Cut back to its other end, a vertex of the body the blend's own lies on, it is gone,
        // and that vertex is where the blend leaves the faces beside it.
        if a == b
            && a.is_some_and(|w| landed.contains(&w))
            && (t1 - t0).abs() * speed <= tol::LINEAR
        {
            dropped.insert(e);
            taken.insert(a.expect("checked above"));
            continue;
        }
        if (t1 - t0) * speed <= tol::LINEAR {
            return Err(refused(
                "an edge a blend cuts back past its other end".into(),
            ));
        }
    }
    // A blend's vertex on one of the body's that no edge was cut back to touches the face it
    // lies on at a point of its boundary, which no loop here says.
    if landed != taken {
        return Err(ON_BODY_VERTEX.into());
    }
    let mut emap: Vec<Option<EdgeId>> = vec![None; body.edge_ids().count()];
    for e in body.edge_ids() {
        if picked_of.contains_key(&e) || dropped.contains(&e) {
            continue;
        }
        let edge = body.edge(e);
        let [Some(s), Some(t)] = ends[e.index()] else {
            unreachable!("every end of a kept edge is kept or cut back");
        };
        emap[e.index()] = Some(match &edge.curve {
            Some(c) => out.add_edge(c.clone(), ranges[e.index()], s, t),
            None => out.add_degenerate_edge(s, edge.range),
        });
    }

    // The tools' edges; an end section two pieces share is one edge.
    let mut tmap: Vec<HashMap<EdgeId, Mapped>> = vec![HashMap::default(); tools.len()];
    let mut crosses: Vec<(EdgeId, Point3)> = Vec::new();
    // A crease between two pieces whose tools were joined is one edge of both.
    let mut creases: Vec<(EdgeId, Point3)> = Vec::new();
    // So is the contact curve of two rounds that meet along the face between them.
    let mut contacts: Vec<(EdgeId, Point3)> = Vec::new();
    let mut met: BTreeSet<EdgeId> = BTreeSet::new();
    for (i, tool) in tools.iter().enumerate() {
        let Some(tool) = tool else { continue };
        for &(e, u) in &parts[i].uses {
            let edge = tool.edge(e);
            let (s, t) = (tvmap[i][&edge.start], tvmap[i][&edge.end]);
            let Some(curve) = edge.curve.as_ref() else {
                let x = out.add_degenerate_edge(s, edge.range);
                tmap[i].insert(
                    e,
                    Mapped {
                        edge: x,
                        flipped: false,
                        own: true,
                    },
                );
                continue;
            };
            let mid = curve.eval(0.5 * (edge.range.0 + edge.range.1));
            let shared = match u {
                Use::Cross => Some(&crosses),
                Use::Inner => Some(&creases),
                Use::Contact(_) => Some(&contacts),
                Use::Pole => None,
            };
            if let Some(list) = shared.filter(|_| s != t) {
                let same = list.iter().find_map(|&(x, m)| {
                    let xe = out.edge(x);
                    let ends_match =
                        (xe.start == s && xe.end == t) || (xe.start == t && xe.end == s);
                    // Two pieces' cuts of one curve need not run along it at the same pace. Two
                    // rounds' contacts the tolerance apart, however it rounds, are one curve, as
                    // their ends are one vertex.
                    let near = |d: f64| tol::within(d, tol::LINEAR, mid);
                    let on = || {
                        near(m.dist(mid))
                            || xe
                                .curve
                                .as_ref()
                                .is_some_and(|c| near(curve_distance(c, xe.range, mid).0))
                    };
                    (ends_match && on()).then_some((x, xe.start != s))
                });
                if let Some((x, flipped)) = same {
                    if matches!(u, Use::Contact(_)) {
                        met.insert(x);
                    }
                    tmap[i].insert(
                        e,
                        Mapped {
                            edge: x,
                            flipped,
                            own: false,
                        },
                    );
                    continue;
                }
            }
            let x = out.add_edge(curve.clone(), edge.range, s, t);
            match u {
                Use::Cross => crosses.push((x, mid)),
                Use::Inner => creases.push((x, mid)),
                Use::Contact(_) => contacts.push((x, mid)),
                Use::Pole => {}
            }
            tmap[i].insert(
                e,
                Mapped {
                    edge: x,
                    flipped: false,
                    own: true,
                },
            );
        }
    }
    // Each swing's patch: its sides are the two pieces' end sections, edges already, and its arc
    // on the plate, an edge of its own, closes the plate's corner as an end section does. Its
    // side on the sharp edge is where both pieces' contacts on the walls end, a point on a flat
    // plate; on a sphere the stretch of the edge between them, along which a fold's two faces
    // meet, the vertices between them the patch's own.
    let mut swing_maps: Vec<(Vec<FaceId>, HashMap<EdgeId, Mapped>)> =
        Vec::with_capacity(swings.len());
    for sw in swings {
        let tool = &sw.tool;
        let patches: Vec<FaceId> = tool
            .face_ids()
            .filter(|&f| {
                tool.face(f)
                    .names
                    .iter()
                    .any(|n| n.feature == super::corner::MARK && n.face == "patch")
            })
            .collect();
        if patches.is_empty() {
            return Err("a swing round a concave edge without its patch".into());
        }
        let mut map: HashMap<EdgeId, Mapped> = HashMap::default();
        let mut own: HashMap<VertexId, VertexId> = HashMap::default();
        // The patch's own vertices are those of the arc its faces share at a fold's dip; every
        // other is where a piece's section ends.
        let inner: BTreeSet<VertexId> = tool
            .edge_ids()
            .filter(|&e| {
                tool.edge_uses(e)
                    .iter()
                    .filter(|&&u| patches.contains(&tool.coedge_face(u)))
                    .count()
                    > 1
                    && tool.edge(e).curve.is_some()
            })
            .flat_map(|e| [tool.edge(e).start, tool.edge(e).end])
            .collect();
        for &lp in patches.iter().flat_map(|&f| &tool.face(f).loops) {
            for &c in &tool.lp(lp).coedges {
                let e = tool.coedge(c).edge;
                if map.contains_key(&e) {
                    continue;
                }
                let edge = tool.edge(e);
                let mut at = |v: VertexId| -> Option<VertexId> {
                    let p = tool.vertex(v).point;
                    if let Some(w) = pool
                        .iter()
                        .copied()
                        .find(|&w| out.vertex(w).point.dist(p) <= tol::LINEAR)
                    {
                        return Some(w);
                    }
                    inner
                        .contains(&v)
                        .then(|| *own.entry(v).or_insert_with(|| out.add_vertex(p)))
                };
                let (Some(s), Some(t)) = (at(edge.start), at(edge.end)) else {
                    return Err("a swing round a concave edge whose pieces end elsewhere".into());
                };
                let Some(curve) = edge.curve.as_ref() else {
                    let x = out.add_degenerate_edge(s, edge.range);
                    map.insert(
                        e,
                        Mapped {
                            edge: x,
                            flipped: false,
                            own: true,
                        },
                    );
                    continue;
                };
                let mid = curve.eval(0.5 * (edge.range.0 + edge.range.1));
                let same = crosses.iter().find_map(|&(x, m)| {
                    let xe = out.edge(x);
                    let ends_match =
                        (xe.start == s && xe.end == t) || (xe.start == t && xe.end == s);
                    let on = || {
                        m.dist(mid) <= tol::LINEAR
                            || xe
                                .curve
                                .as_ref()
                                .is_some_and(|c| curve_distance(c, xe.range, mid).0 <= tol::LINEAR)
                    };
                    (s != t && ends_match && on()).then_some((x, xe.start != s))
                });
                let m = match same {
                    Some((x, flipped)) => Mapped {
                        edge: x,
                        flipped,
                        own: false,
                    },
                    None => {
                        let x = out.add_edge(curve.clone(), edge.range, s, t);
                        crosses.push((x, mid));
                        Mapped {
                            edge: x,
                            flipped: false,
                            own: true,
                        }
                    }
                };
                map.insert(e, m);
            }
        }
        swing_maps.push((patches, map));
    }
    let cross_edges: Vec<EdgeId> = crosses.iter().map(|c| c.0).collect();

    // The body's faces, each a face of the input (`Some(0)` to the checker) or one the blend
    // changed.
    let kept: BTreeSet<EdgeId> = body
        .edge_ids()
        .filter(|&e| ranges[e.index()] == body.edge(e).range)
        .filter_map(|e| emap[e.index()])
        .collect();
    let mut fmap: Vec<Option<FaceId>> = Vec::with_capacity(body.face_count());
    let mut sides: Vec<Option<usize>> = Vec::new();
    let mut seamed: Vec<Seamed> = Vec::new();
    for f in body.face_ids() {
        let face = body.face(f);
        let mut touched = false;
        let mut loops = Vec::with_capacity(face.loops.len());
        for &lp in &face.loops {
            let (specs, changed) = rebuild_loop(
                body,
                lp,
                &Rebuild {
                    picked,
                    picked_of: &picked_of,
                    parts: &parts,
                    tools,
                    hosts,
                    tmap: &tmap,
                    emap: &emap,
                    ranges: &ranges,
                    cross_edges: &cross_edges,
                    dropped: &dropped,
                    met: &met,
                },
                &out,
            )?;
            touched |= changed;
            loops.push(specs);
        }
        // A face the rounds on either side of it meet along is gone.
        if !loops.is_empty() && loops.iter().all(|specs| specs.is_empty()) {
            fmap.push(None);
            continue;
        }
        if loops.iter().any(|specs| specs.is_empty()) {
            return Err("a face that rounds meet along about a loop it keeps".into());
        }
        let nf = out.add_face(face.surface.clone(), face.reversed, face.names.clone());
        fmap.push(Some(nf));
        for specs in loops {
            let lp = out.add_loop(nf, specs);
            if touched {
                out.continue_loop(lp);
                if trim_poles(&mut out, lp)? {
                    out.continue_loop(lp);
                }
            }
        }
        // A face the blend leaves as it was is the body's face exactly: its loops' coedges in
        // their order, on edges of the same curves and ranges between vertices at the same
        // points, with the same pcurves. So it keeps what was worked out about it, and the check
        // below reads that as it does for a face a boolean passes through uncut.
        if !touched && keep_memos() {
            out.share_memo(nf, body.shared_memo(f));
        }
        if touched {
            let fresh = |x: EdgeId| !kept.contains(&x);
            let hits = crossings(&out, nf, &fresh);
            let runs = along_seams(&out, nf, &fresh);
            if !hits.is_empty() || !runs.is_empty() {
                seamed.push(Seamed {
                    face: nf,
                    hits,
                    runs,
                });
            }
        }
        sides.push((!touched).then_some(0));
    }

    let mut blend_faces: Vec<(usize, FaceId)> = Vec::new();
    for (i, tool) in tools.iter().enumerate() {
        let Some(tool) = tool else { continue };
        for &f in &parts[i].blends {
            let nf = tool_face(
                &mut out,
                tool,
                f,
                &tmap[i],
                convex[i],
                false,
                names[i].iter().cloned(),
            );
            sides.push(None);
            blend_faces.push((i, nf));
        }
    }

    for (at, ball) in balls {
        let f = corner_face(&mut out, ball, at, &tmap, tools, &parts, feature)?;
        sides.push(None);
        blend_faces.push((at[0], f));
    }

    // A swing's patch faces out of the body, as the convex pieces beside it do.
    for (sw, (patches, map)) in swings.iter().zip(&swing_maps) {
        let [i, j] = sw.pieces;
        for &patch in patches {
            let named = names[i].union(&names[j]).cloned();
            let f = tool_face(&mut out, &sw.tool, patch, map, true, true, named);
            sides.push(None);
            blend_faces.push((i, f));
        }
    }

    if !seamed.is_empty() {
        out = cut_at_seams(&out, &seamed, &kept).map_err(|at| {
            format!(
                "a blend whose edge on a face crosses another edge of that face at ({:.3}, {:.3}, \
                 {:.3})",
                at.x, at.y, at.z
            )
        })?;
    }

    for s in body.solid_ids() {
        let mut shells = Vec::new();
        for &sh in &body.solid(s).shells {
            let mut faces: Vec<FaceId> = body
                .shell(sh)
                .faces
                .iter()
                .filter_map(|f| fmap[f.index()])
                .collect();
            let members: BTreeSet<FaceId> = body.shell(sh).faces.iter().copied().collect();
            faces.extend(
                blend_faces
                    .iter()
                    .filter(|(i, _)| members.contains(&picked[*i].faces[0]))
                    .map(|&(_, f)| f),
            );
            shells.push(out.add_shell(faces));
        }
        out.add_solid_of(shells, body.solid(s).outer);
    }
    out.pair_radial();

    let issues = check::check(&out);
    if !issues.is_empty() {
        let first: Vec<String> = issues.iter().take(3).map(|i| i.to_string()).collect();
        if std::env::var("TMPD").is_ok() {
            for f in out.face_ids() {
                eprintln!(
                    "TMPD face {f:?} {} {:?}",
                    out.face(f).surface.kind(),
                    out.face(f)
                        .names
                        .iter()
                        .map(|n| format!("{}.{}", n.feature, n.face))
                        .collect::<Vec<_>>()
                );
                for &lp in &out.face(f).loops {
                    for &c in &out.lp(lp).coedges {
                        let e = out.coedge(c).edge;
                        let x = out.edge(e);
                        eprintln!(
                            "TMPD    e{:?} {:?}->{:?} {:?} -> {:?} deg={}",
                            e,
                            x.start,
                            x.end,
                            out.vertex(x.start).point,
                            out.vertex(x.end).point,
                            x.curve.is_none()
                        );
                    }
                }
            }
        }
        return Err(format!("the sewn solid is invalid: {}", first.join("; ")));
    }
    if mergeable(&out, &sides) {
        // Two pieces of one run, each its own tool's face, merge into one face, and the vertex
        // between their contacts then divides nothing: their edges become one, as a strip's are.
        return unify(&out)
            .map(crate::boolean::simplify::merge_edges)
            .map_err(|e| format!("merging the sewn faces: {e}"));
    }
    Ok(out)
}

/// Loop `lp`'s poles each cut to the stretch of its line between where the coedge before it
/// comes to it and where the coedge after leaves it, where those are no longer its own ends: a
/// contact that comes to a pole along an edge the blend took leaves the face only the longitudes
/// on its own side. Whether any was cut; `Err` where the stretch is not one of the pole's own, or
/// the pole is no line of `u` on a surface periodic in it, which this does not trim.
fn trim_poles(out: &mut Brep, lp: crate::topo::LoopId) -> Result<bool, String> {
    let cs = out.lp(lp).coedges.clone();
    let n = cs.len();
    if n < 3 {
        return Ok(false);
    }
    let surface = out.face(out.lp(lp).face).surface.clone();
    let mut trimmed = false;
    for k in 0..n {
        let c = cs[k];
        let co = out.coedge(c).clone();
        let edge = out.edge(co.edge).clone();
        if edge.curve.is_some() {
            continue;
        }
        let (Some(a), Some(b)) = (
            out.pole_longitude(cs[(k + n - 1) % n], true),
            out.pole_longitude(cs[(k + 1) % n], false),
        ) else {
            continue;
        };
        let (r0, r1) = edge.range;
        let (from, to) = if co.reversed { (r1, r0) } else { (r0, r1) };
        let own = out.coedge_uvs(c, &[from, to]);
        let period = surface.u_period();
        let same = |x: f64, y: f64| {
            let d = x - y;
            let d = period.map_or(d, |p| d - (d / p).round() * p);
            d.abs() <= tol::ANGULAR
        };
        if same(a, own[0].x) && same(b, own[1].x) {
            continue;
        }
        let (PCurve::Affine { origin, dir }, Some(period)) = (co.pcurve, period) else {
            return Err("a pole a blend's contacts come to that is no line of a periodic u".into());
        };
        if dir.x == 0.0 || dir.y != 0.0 {
            return Err("a pole a blend's contacts come to that is no line of a periodic u".into());
        }
        // Each end's parameter on the pole's line, on the turn that lies within its range.
        let step = period / dir.x.abs();
        let within = |x: f64| -> Option<f64> {
            let t = (x - origin.x) / dir.x;
            let t = t + ((0.5 * (r0 + r1) - t) / step).round() * step;
            (t >= r0 - tol::ANGULAR && t <= r1 + tol::ANGULAR).then_some(t.clamp(r0, r1))
        };
        let (Some(ta), Some(tb)) = (within(a), within(b)) else {
            return Err("a pole whose face a blend leaves longitudes it never had".into());
        };
        let range = if co.reversed { (tb, ta) } else { (ta, tb) };
        if range.1 - range.0 <= tol::ANGULAR {
            return Err("a pole a blend leaves no longitudes of".into());
        }
        out.retrim_pole(co.edge, range);
        trimmed = true;
    }
    Ok(trimmed)
}

#[cfg(test)]
thread_local! {
    /// Sews this thread's blends with fresh memos on every face, in tests, so the faces a blend
    /// leaves as they were can be held to what they give without the memos they keep.
    static FRESH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Whether a face of the body the blend leaves as it was keeps its memo.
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

/// Two edges of a face that meet away from a vertex they share, the first one the blend made or
/// cut back, and a point where they meet.
type Crossing = (EdgeId, EdgeId, Point3);

/// A face whose fresh edges cross its seams, or run along them.
struct Seamed {
    face: FaceId,
    hits: Vec<Crossing>,
    runs: Vec<Run>,
}

/// A fresh edge of a face lying along a stretch of one of its seams, as a foot round's contact
/// does on a ball's meridian: the seam, and its parameters at the stretch's two ends, in its own
/// order, each with the edge's vertex there; none where the stretch runs on to the seam's end,
/// which the edge passes through, as at a pole.
#[derive(Clone, Copy)]
struct Run {
    seam: EdgeId,
    ends: [(f64, Option<VertexId>); 2],
}

/// The fresh edges of face `f` that lie along a stretch of one of its seams. Such an edge does not
/// cross the seam, but where the two coincide the seam's coedge on the edge's far side and the
/// edge's own coedge bound nothing between them, and the edge stands for the seam's other.
fn along_seams(out: &Brep, f: FaceId, fresh: &dyn Fn(EdgeId) -> bool) -> Vec<Run> {
    let mut edges: Vec<EdgeId> = Vec::new();
    for &lp in &out.face(f).loops {
        for &c in &out.lp(lp).coedges {
            let e = out.coedge(c).edge;
            if out.edge(e).curve.is_some() && !edges.contains(&e) {
                edges.push(e);
            }
        }
    }
    let mut runs = Vec::new();
    for &b in edges.iter().filter(|&&b| is_seam(out, f, b)) {
        let eb = out.edge(b);
        let cb = eb.curve.as_ref().expect("kept above");
        let on_b = |p: Point3| curve_distance(cb, eb.range, p).0 <= tol::LINEAR;
        let seam_ends = [eb.start, eb.end].map(|v| out.vertex(v).point);
        for &a in edges.iter().filter(|&&a| a != b && fresh(a)) {
            let ea = out.edge(a);
            let ca = ea.curve.as_ref().expect("kept above");
            let at = |t: f64| ca.eval(t);
            // The edge's stretch along the seam, in its own parameters, with its vertex at each
            // end of the stretch that is one.
            let mut stretch: Vec<(f64, Option<VertexId>)> = Vec::new();
            for (t, v) in [(ea.range.0, ea.start), (ea.range.1, ea.end)] {
                let p = out.vertex(v).point;
                if on_b(p) && seam_ends.iter().all(|q| q.dist(p) > tol::LINEAR) {
                    stretch.push((t, Some(v)));
                }
            }
            if stretch.len() == 1 {
                // The edge leaves the seam where the seam ends, passing through its pole.
                for q in seam_ends {
                    let (d, t) = curve_distance(ca, ea.range, q);
                    let inner =
                        (t - ea.range.0).min(ea.range.1 - t) * ca.d1(t).1.norm() > tol::LINEAR;
                    if d <= tol::LINEAR && inner {
                        stretch.push((t, None));
                        break;
                    }
                }
            }
            let [(t0, _), (t1, _)] = stretch[..] else {
                continue;
            };
            if !(1..8).all(|k| on_b(at(t0 + (t1 - t0) * k as f64 / 8.0))) {
                continue;
            }
            let mut ends = [stretch[0], stretch[1]].map(|(t, v)| {
                let tb = match v {
                    Some(_) => curve_distance(cb, eb.range, at(t)).1,
                    None if at(t).dist(seam_ends[0]) <= tol::LINEAR => eb.range.0,
                    None => eb.range.1,
                };
                (tb, v)
            });
            if ends[0].0 > ends[1].0 {
                ends.swap(0, 1);
            }
            runs.push(Run { seam: b, ends });
        }
    }
    runs
}

/// Where an edge of face `f` that is `fresh`, one the blend made or cut back, meets another edge
/// of the face away from a vertex the two share, once for each pair of edges. A contact curve
/// that reaches over an edge of its face (a ball's seam beside the post) would leave the face's
/// boundary crossing itself, which the faces' integrals do not show. At a pole a face may touch
/// itself: a contact through the pole meets the seam's end there and crosses nothing.
fn crossings(out: &Brep, f: FaceId, fresh: &dyn Fn(EdgeId) -> bool) -> Vec<Crossing> {
    crossings_by(out, f, fresh, true)
}

/// [`crossings`], passing over the pairs [`leave_apart`] shows meet only where they are discarded
/// where `shortcut`.
fn crossings_by(
    out: &Brep,
    f: FaceId,
    fresh: &dyn Fn(EdgeId) -> bool,
    shortcut: bool,
) -> Vec<Crossing> {
    let mut edges: Vec<EdgeId> = Vec::new();
    let mut poles: Vec<Point3> = Vec::new();
    for &lp in &out.face(f).loops {
        for &c in &out.lp(lp).coedges {
            let e = out.coedge(c).edge;
            if out.edge(e).curve.is_none() {
                poles.push(out.vertex(out.edge(e).start).point);
            } else if !edges.contains(&e) {
                edges.push(e);
            }
        }
    }
    let is_fresh: Vec<bool> = edges.iter().map(|&e| fresh(e)).collect();
    // Edges whose boxes stand clear of each other by more than the tolerance do not meet, so a
    // loop of many edges is searched only where neighbours come together.
    let pad = Vec3::new(1.0, 1.0, 1.0) * (2.0 * tol::LINEAR);
    let boxes: Vec<Aabb> = edges
        .iter()
        .map(|&e| {
            let edge = out.edge(e);
            let curve = edge.curve.as_ref().expect("kept above");
            let tight = curve.bbox(edge.range.0, edge.range.1);
            Aabb {
                min: tight.min - pad,
                max: tight.max + pad,
            }
        })
        .collect();
    let apart = |i: usize, j: usize| {
        (0..3).any(|k| boxes[i].min[k] > boxes[j].max[k] || boxes[j].min[k] > boxes[i].max[k])
    };
    let mut out_hits = Vec::new();
    for (i, &a) in edges.iter().enumerate() {
        for (j, &b) in edges.iter().enumerate().skip(i + 1) {
            if (!is_fresh[i] && !is_fresh[j]) || apart(i, j) {
                continue;
            }
            let (ea, eb) = (out.edge(a), out.edge(b));
            let (Some(ca), Some(cb)) = (&ea.curve, &eb.curve) else {
                continue;
            };
            if shortcut && leave_apart(out, a, b) {
                continue;
            }
            let at_pole = |p: Point3| poles.iter().any(|q| q.dist(p) <= tol::LINEAR);
            let shared = |p: Point3| at_shared_vertex(out, a, b, p);
            let hits = curve_curve(ca, ea.range, cb, eb.range);
            let pair = if is_fresh[i] { (a, b) } else { (b, a) };
            for p in hits.into_iter().filter(|&p| !shared(p) && !at_pole(p)) {
                out_hits.push((pair.0, pair.1, p));
            }
        }
    }
    out_hits
}

/// Whether every meeting [`curve_curve`] can report between edges `a` and `b`, one straight and
/// the other a spline of positive weights over a range within its domain, in either order, is one
/// [`crossings`] discards at the vertex they share, so the search may be passed over. That holds
/// where the spline's control point at one of its ends, `T`, lies within an eighth of the
/// tolerance of the vertex and of the line's end there, `O`, and the line leaves `O` square to or
/// back from the direction to every other control point from `T`. In what follows `L` is the
/// tolerance, `V` the vertex and `u` the line's direction away from it.
///
/// The spline lies within the convex hull of its control points (L. Piegl and W. Tiller, The
/// NURBS Book, 2nd ed., 1997, section 4.2, the strong convex hull property), so each of its points
/// is `T + w`, `w` a combination of the directions from `T` to the control points with weights
/// of no sign but plus, and `u·w ≤ 0`. Each point of the line's edge is `O + s·u`, `s ≥ 0`.
///
/// A line and a spline, neither a conic, meet only through the sampled search, which reports the
/// midpoint `q` of a point of one and a point of the other at most `L` apart, each on its edge:
/// `X = O + s·u` and `N = T + w` with `|X − N| ≤ L`. Now `|X − N| ≥ |s·u − w| − |O − T|`, and
/// `|s·u − w|² = s²|u|² − 2s·u·w + |w|² ≥ s²|u|² + |w|²`, so `s²|u|² + |w|² ≤ (9L/8)²`. Then
/// `q − V = ((O − V) + (T − V))/2 + (s·u + w)/2`, with `|O − V| ≤ L/4`, `|T − V| ≤ L/8` and
/// `|s·u + w|² = s²|u|² + 2s·u·w + |w|² ≤ (9L/8)²`, so `|q − V| ≤ 3L/16 + 9L/16 = 3L/4`: within
/// `L` of the vertex, where [`at_shared_vertex`] discards it at its first test, whichever edge it
/// walks. The quarter of `L` to spare takes up rounding in these tests. So every meeting is
/// discarded, as it would be after the search: the old answer, with no search.
fn leave_apart(out: &Brep, a: EdgeId, b: EdgeId) -> bool {
    let (ea, eb) = (out.edge(a), out.edge(b));
    let (line, el, n, en) = match (&ea.curve, &eb.curve) {
        (Some(Curve::Line(line)), Some(Curve::Nurbs(n))) => (line, ea, n, eb),
        (Some(Curve::Nurbs(n)), Some(Curve::Line(line))) => (line, eb, n, ea),
        _ => return false,
    };
    let ctrl = n.control_points();
    let (d0, d1) = n.domain();
    if en.range.0 < d0
        || en.range.1 > d1
        || n.weights().is_some_and(|w| w.iter().any(|&w| w <= 0.0))
        || el.start == el.end
    {
        return false;
    }
    let shared: Vec<VertexId> = [el.start, el.end]
        .into_iter()
        .filter(|v| [en.start, en.end].contains(v))
        .collect();
    let [v] = shared[..] else { return false };
    let at = out.vertex(v).point;
    let near = 0.125 * tol::LINEAR;
    let (Some(&first), Some(&last)) = (ctrl.first(), ctrl.last()) else {
        return false;
    };
    let tip = if first.dist(at) <= near {
        first
    } else if last.dist(at) <= near {
        last
    } else {
        return false;
    };
    // The line's end at the vertex, and its direction away from there.
    let (end, u) = if el.start == v {
        (el.range.0, line.dir)
    } else {
        (el.range.1, -line.dir)
    };
    if Curve::Line(line.clone()).eval(end).dist(tip) > near {
        return false;
    }
    ctrl.iter().all(|&p| u.dot(p - tip) <= 0.0)
}

/// Whether edge `e` is a seam of face `f`: run by two of its coedges, one each way.
fn is_seam(out: &Brep, f: FaceId, e: EdgeId) -> bool {
    let uses: Vec<bool> = out
        .edge_uses(e)
        .iter()
        .filter(|&&c| out.coedge_face(c) == f)
        .map(|&c| out.coedge(c).reversed)
        .collect();
    matches!(uses.as_slice(), [a, b] if a != b)
}

/// `out` with each blend edge that crosses a seam of its face (a contact reaching over a ball's
/// seam beside the pole) parted at the crossing, and the seam with it: the stretch of seam on the
/// blend's side of the crossing, which the blend covers, is gone, with a pole it runs to, and the
/// face's loops are traced again through the crossings, keeping the face on their left. Face ids
/// are kept. `Err` with a crossing the face cannot be sewn through: of two edges neither of
/// which is a seam of it, at the end of either, or leaving a seam's stretch under the blend
/// running to a vertex other edges meet.
fn cut_at_seams(out: &Brep, seamed: &[Seamed], kept: &BTreeSet<EdgeId>) -> Result<Brep, Point3> {
    // Each cut edge's parameters at its crossings, each with the crossing's point and, for a
    // seam, whether the stretch after it along the seam is the face's.
    let mut cuts: HashMap<EdgeId, Vec<(f64, usize, bool)>> = HashMap::default();
    let mut points: Vec<Point3> = Vec::new();
    // The vertex a crossing is, where it is the end of an edge along a seam.
    let mut at_vertex: Vec<Option<VertexId>> = Vec::new();
    let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
    let mut retrace: BTreeSet<FaceId> = BTreeSet::new();
    for Seamed {
        face: f,
        hits,
        runs,
    } in seamed
    {
        let face = out.face(*f);
        // An edge along a seam: the seam is cut at the stretch's ends, and the stretch between
        // goes, the edge standing for it. Where the stretch runs on to the seam's end, that end
        // goes with it as a crossed stretch's does.
        for run in runs {
            seams.insert(run.seam);
            for (k, &(t, v)) in run.ends.iter().enumerate() {
                let Some(v) = v else { continue };
                let x = out.vertex(v).point;
                if points.iter().any(|q| q.dist(x) <= tol::LINEAR) {
                    return Err(x);
                }
                points.push(x);
                at_vertex.push(Some(v));
                cuts.entry(run.seam)
                    .or_default()
                    .push((t, points.len() - 1, k == 1));
            }
        }
        let along_ends = points.clone();
        for &(a, b, p) in hits {
            // Edges that end where an edge along the seam leaves it meet the seam there.
            if along_ends.iter().any(|q| q.dist(p) <= tol::LINEAR) {
                continue;
            }
            if !is_seam(out, *f, b) || is_seam(out, *f, a) {
                return Err(p);
            }
            let (ea, eb) = (out.edge(a), out.edge(b));
            let (Some(ca), Some(cb)) = (&ea.curve, &eb.curve) else {
                return Err(p);
            };
            let near = cb.project(p, eb.range.0, eb.range.1);
            let (x, tb, _) =
                curve_curve_near(ca, ea.range, cb, eb.range, p, near, None).ok_or(p)?;
            let ta = ca.project(x, ea.range.0, ea.range.1);
            let ends = [ea.start, ea.end, eb.start, eb.end];
            if ends
                .iter()
                .any(|&v| out.vertex(v).point.dist(x) <= tol::LINEAR)
            {
                return Err(p);
            }
            if points.iter().any(|q| q.dist(x) <= tol::LINEAR) {
                continue;
            }
            let [c] = out
                .edge_uses(a)
                .iter()
                .copied()
                .filter(|&c| out.coedge_face(c) == *f)
                .collect::<Vec<_>>()[..]
            else {
                return Err(p);
            };
            // The face lies left of the blend's edge, seen from outside.
            let along = ca.d1(ta).1 * if out.coedge(c).reversed { -1.0 } else { 1.0 };
            let uv = crate::measure::face_params(out, *f, x);
            let n = face.surface.normal(uv.x, uv.y) * if face.reversed { -1.0 } else { 1.0 };
            let ours = cb.d1(tb).1.dot(n.cross(along)) > 0.0;
            let k = points.len();
            points.push(x);
            at_vertex.push(None);
            seams.insert(b);
            cuts.entry(a).or_default().push((ta, k, true));
            cuts.entry(b).or_default().push((tb, k, ours));
        }
        retrace.insert(*f);
    }

    // Each cut edge's stretches, kept or not, between its ends and crossings.
    let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
    let mut stretches: HashMap<EdgeId, Vec<Stretch>> = HashMap::default();
    for (&e, at) in &mut cuts {
        at.sort_by(|x, y| x.0.total_cmp(&y.0));
        let edge = out.edge(e);
        let seam = seams.contains(&e);
        let mut list = Vec::with_capacity(at.len() + 1);
        for k in 0..=at.len() {
            let from = if k == 0 { None } else { Some(at[k - 1]) };
            let to = at.get(k).copied();
            let keep = match (from, to) {
                _ if !seam => true,
                (Some(f), Some(t)) if f.2 == t.2 => return Err(points[f.1]),
                (Some(f), _) => f.2,
                (None, Some(t)) => !t.2,
                (None, None) => unreachable!("a cut edge has a crossing"),
            };
            list.push(Stretch {
                range: (
                    from.map_or(edge.range.0, |f| f.0),
                    to.map_or(edge.range.1, |t| t.0),
                ),
                ends: [from.map(|f| f.1), to.map(|t| t.1)],
                keep,
            });
        }
        // A stretch under the blend that runs on to an end of the seam takes that end with it,
        // where nothing but the seam and a pole there meets it.
        for (s, v) in [(&list[0], edge.start), (&list[at.len()], edge.end)] {
            if s.keep {
                continue;
            }
            for x in out.edge_ids() {
                let xe = out.edge(x);
                if x == e || (xe.start != v && xe.end != v) {
                    continue;
                }
                if xe.curve.is_some() {
                    let first = s.ends.iter().flatten().next().expect("a crossing ends it");
                    return Err(points[*first]);
                }
                dropped.insert(x);
            }
        }
        stretches.insert(e, list);
    }

    let mut nb = Brep::new();
    let mut vmap: HashMap<VertexId, VertexId> = HashMap::default();
    let mut xmap: Vec<Option<VertexId>> = vec![None; points.len()];
    let mut vertex = |nb: &mut Brep, v: Option<VertexId>, x: Option<usize>| match (v, x) {
        (_, Some(k)) => match at_vertex[k] {
            Some(v) => *vmap
                .entry(v)
                .or_insert_with(|| nb.add_vertex(out.vertex(v).point)),
            None => *xmap[k].get_or_insert_with(|| nb.add_vertex(points[k])),
        },
        (Some(v), None) => *vmap
            .entry(v)
            .or_insert_with(|| nb.add_vertex(out.vertex(v).point)),
        (None, None) => unreachable!("a stretch ends at a vertex or a crossing"),
    };
    // Each edge's stretches in `nb`, in its own direction: the new edge (none where it is gone)
    // and its range; and which new edges the blend made or cut.
    type Pieces = Vec<(Option<EdgeId>, (f64, f64))>;
    let mut emap: Vec<Pieces> = Vec::new();
    let mut fresh: BTreeSet<EdgeId> = BTreeSet::new();
    for e in out.edge_ids() {
        let edge = out.edge(e);
        let list = match stretches.get(&e) {
            Some(list) => list.clone(),
            None => vec![Stretch {
                range: edge.range,
                ends: [None, None],
                keep: !dropped.contains(&e),
            }],
        };
        let mut pieces = Vec::with_capacity(list.len());
        for s in list {
            if !s.keep {
                pieces.push((None, s.range));
                continue;
            }
            let from = vertex(
                &mut nb,
                s.ends[0].is_none().then_some(edge.start),
                s.ends[0],
            );
            let to = vertex(&mut nb, s.ends[1].is_none().then_some(edge.end), s.ends[1]);
            let x = match &edge.curve {
                Some(c) => nb.add_edge(c.clone(), s.range, from, to),
                None => nb.add_degenerate_edge(from, s.range),
            };
            if !kept.contains(&e) || stretches.contains_key(&e) {
                fresh.insert(x);
            }
            pieces.push((Some(x), s.range));
        }
        emap.push(pieces);
    }

    for f in out.face_ids() {
        let face = out.face(f);
        let nf = nb.add_face(face.surface.clone(), face.reversed, face.names.clone());
        let mut loops: Vec<Vec<CoedgeSpec>> = Vec::with_capacity(face.loops.len());
        for &lp in &face.loops {
            let mut specs = Vec::new();
            for &c in &out.lp(lp).coedges {
                let co = out.coedge(c);
                let pieces = &emap[co.edge.index()];
                if let [(Some(x), _)] = pieces[..] {
                    specs.push(CoedgeSpec {
                        edge: x,
                        reversed: co.reversed,
                        pcurve: co.pcurve.clone(),
                    });
                    continue;
                }
                let mut order: Vec<&(Option<EdgeId>, (f64, f64))> = pieces.iter().collect();
                if co.reversed {
                    order.reverse();
                }
                let start = |r: (f64, f64)| if co.reversed { r.1 } else { r.0 };
                let ts: Vec<f64> = order.iter().map(|p| start(p.1)).collect();
                let seeds = match co.pcurve {
                    PCurve::Projected { .. } => out.coedge_uvs(c, &ts),
                    _ => Vec::new(),
                };
                for (k, &&(x, _)) in order.iter().enumerate() {
                    let Some(x) = x else { continue };
                    let pcurve = match co.pcurve {
                        PCurve::Projected { .. } => PCurve::Projected { seed: seeds[k] },
                        ref other => other.clone(),
                    };
                    specs.push(CoedgeSpec {
                        edge: x,
                        reversed: co.reversed,
                        pcurve,
                    });
                }
            }
            loops.push(specs);
        }
        if !retrace.contains(&f) {
            for specs in loops {
                nb.add_loop(nf, specs);
            }
            continue;
        }
        let at = points[0];
        for specs in traced(&nb, &face.surface, face.reversed, loops).ok_or(at)? {
            let lp = nb.add_loop(nf, specs);
            nb.continue_loop(lp);
        }
        let again = crossings(&nb, nf, &|x| fresh.contains(&x));
        if let Some(&(_, _, p)) = again.first() {
            return Err(p);
        }
    }
    Ok(nb)
}

/// A stretch of an edge between its ends and the crossings on it: its range, the crossings it
/// runs between (`None` at an end of the edge), and whether the face keeps it.
#[derive(Clone, Copy)]
struct Stretch {
    range: (f64, f64),
    ends: [Option<usize>; 2],
    keep: bool,
}

/// The coedges of a face's `loops`, each edge parted where it crossed a seam, chained into loops
/// again: where several coedges leave the vertex a coedge comes to, the one met first turning
/// clockwise from the way back along it, seen from outside, keeps the face on the chain's left.
/// The loop holding what is left of the outer loop comes first; `None` where none or two do, or a
/// chain stops.
fn traced(
    nb: &Brep,
    surface: &Surface,
    reversed: bool,
    loops: Vec<Vec<CoedgeSpec>>,
) -> Option<Vec<Vec<CoedgeSpec>>> {
    let pool: Vec<(usize, CoedgeSpec)> = loops
        .into_iter()
        .enumerate()
        .flat_map(|(k, specs)| specs.into_iter().map(move |s| (k, s)))
        .collect();
    // The direction a coedge runs in at its start, or at its end.
    let heading = |s: &CoedgeSpec, at_end: bool| -> Option<Vec3> {
        let e = nb.edge(s.edge);
        let c = e.curve.as_ref()?;
        let t = if at_end != s.reversed {
            e.range.1
        } else {
            e.range.0
        };
        Some(c.d1(t).1 * if s.reversed { -1.0 } else { 1.0 })
    };
    let mut used = vec![false; pool.len()];
    let mut cycles: Vec<(bool, Vec<CoedgeSpec>)> = Vec::new();
    for first in 0..pool.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let mut chain = vec![first];
        loop {
            let last = &pool[*chain.last().expect("started with one")].1;
            let (_, end) = spec_ends(nb, last);
            let mut next: Vec<usize> = (0..pool.len())
                .filter(|&j| (!used[j] || j == first) && spec_ends(nb, &pool[j].1).0 == end)
                .collect();
            // A seam's other coedge leaves its pole where the first comes in, and runs straight
            // back: the last way on, as at a slit's end.
            if next.len() > 1 {
                next.retain(|&j| pool[j].1.edge != last.edge);
            }
            let pick = match next[..] {
                [] => return None,
                [one] => one,
                _ => {
                    let p = nb.vertex(end).point;
                    let uv = surface.project(p);
                    let n = surface.normal(uv.x, uv.y) * if reversed { -1.0 } else { 1.0 };
                    let flat = |d: Vec3| (d - n * d.dot(n)).unit_or_zero();
                    let back = flat(-heading(last, true)?);
                    let clockwise = |d: Vec3| {
                        let turn = (-n.dot(back.cross(d))).atan2(back.dot(d));
                        if turn <= 0.0 {
                            turn + std::f64::consts::TAU
                        } else {
                            turn
                        }
                    };
                    let mut best: Option<(usize, f64)> = None;
                    for &j in &next {
                        let k = clockwise(flat(heading(&pool[j].1, false)?));
                        if best.is_none_or(|b| k < b.1) {
                            best = Some((j, k));
                        }
                    }
                    best?.0
                }
            };
            if pick == first {
                break;
            }
            used[pick] = true;
            chain.push(pick);
        }
        let outer = chain.iter().any(|&j| pool[j].0 == 0);
        cycles.push((
            outer,
            chain.into_iter().map(|j| pool[j].1.clone()).collect(),
        ));
    }
    let outer: Vec<usize> = (0..cycles.len()).filter(|&k| cycles[k].0).collect();
    let [o] = outer[..] else {
        return None;
    };
    let first = cycles.remove(o);
    Some(
        std::iter::once(first.1)
            .chain(cycles.into_iter().map(|c| c.1))
            .collect(),
    )
}

/// Whether `p`, where edges `a` and `b` meet, is at a vertex the two share. Two edges that leave
/// a vertex tangent to each other, as a blend's end and the edge of the face it touches do, run
/// within the tolerance of each other for a stretch, and are found to meet anywhere along it.
fn at_shared_vertex(out: &Brep, a: EdgeId, b: EdgeId, p: Point3) -> bool {
    let (ea, eb) = (out.edge(a), out.edge(b));
    let (Some(ca), Some(cb)) = (&ea.curve, &eb.curve) else {
        return false;
    };
    [ea.start, ea.end].iter().any(|v| {
        if ![eb.start, eb.end].contains(v) {
            return false;
        }
        let at = out.vertex(*v).point;
        if at.dist(p) <= tol::LINEAR {
            return true;
        }
        // A closed edge's vertex lies at both ends of its range: the stretch runs from the end
        // nearer `p`.
        let to = ca.project(p, ea.range.0, ea.range.1);
        let mut from = ca.project(at, ea.range.0, ea.range.1);
        let span = ea.range.1 - ea.range.0;
        if ea.start == ea.end && (to - from).abs() > 0.5 * span {
            from += if to > from { span } else { -span };
        }
        (1..=4).all(|k| {
            let q = ca.eval(from + (to - from) * k as f64 / 4.0);
            curve_distance(cb, eb.range, q).0 <= 2.0 * tol::LINEAR
        })
    })
}

/// The edges that lie wholly under the blend where they leave a picked edge's end `v` along the
/// section there: an edge in the plane through `v` square to the picked edges, on which the next
/// vertex of the blend lies past its far end. That stretch of the plane's cut of the face, from
/// `v` to the blend's vertex, is the section's own foot on the face, so the edge, its far vertex
/// and a pole there go with the blend (a ball's seam from a wall's foot to the pole, where the
/// round reaches over the pole).
#[allow(clippy::too_many_arguments)]
fn swallow(
    body: &Brep,
    picked: &[Picked],
    tools: &[Option<Brep>],
    parts: &[Parts],
    hosts: &[usize],
    picked_of: &HashMap<EdgeId, usize>,
    gone: &mut BTreeSet<VertexId>,
    near: &mut HashMap<VertexId, BTreeSet<usize>>,
    dropped: &mut BTreeSet<EdgeId>,
) {
    let tips = |i: usize| {
        let i = hosts[i];
        let tool = tools[i].iter();
        tool.flat_map(move |tool| {
            parts[i].uses.iter().flat_map(move |&(e, _)| {
                let edge = tool.edge(e);
                [edge.start, edge.end].map(|v| tool.vertex(v).point)
            })
        })
    };
    let mut under: Vec<(EdgeId, VertexId, VertexId)> = Vec::new();
    for e in body.edge_ids() {
        if picked_of.contains_key(&e) || dropped.contains(&e) {
            continue;
        }
        let edge = body.edge(e);
        let Some(curve) = &edge.curve else { continue };
        let (k, v, far) = match (gone.contains(&edge.start), gone.contains(&edge.end)) {
            (true, false) => (0, edge.start, edge.end),
            (false, true) => (1, edge.end, edge.start),
            _ => continue,
        };
        let span = edge.range.1 - edge.range.0;
        // Past the far end, and nearer it than the end at `v` round a circle.
        let more = match curve {
            Curve::Line(_) => 1e3 * span.max(1.0),
            Curve::Circle(_) => 0.5 * (std::f64::consts::TAU - span),
            _ => continue,
        };
        let (from, past) = if k == 0 {
            (edge.range.0, (edge.range.1, edge.range.1 + more))
        } else {
            (edge.range.1, (edge.range.0 - more, edge.range.0))
        };
        let corner = body.vertex(v).point;
        let Some(along) = near[&v]
            .iter()
            .map(|&i| super::leaving(body, picked[i].edge, v))
            .collect::<Option<Vec<Vec3>>>()
        else {
            continue;
        };
        let on_section = |p: Point3| {
            along
                .iter()
                .all(|d| (p - corner).dot(*d).abs() <= tol::LINEAR)
        };
        let hit = |range: (f64, f64)| {
            near[&v].iter().flat_map(|&i| tips(i)).find_map(|p| {
                let (d, t) = curve_distance(curve, range, p);
                (d <= tol::LINEAR && p.dist(corner) > tol::LINEAR).then_some(t)
            })
        };
        if hit(edge.range).is_some() {
            continue;
        }
        let Some(t) = hit(past) else { continue };
        if (1..=8).all(|j| on_section(curve.eval(from + (t - from) * j as f64 / 8.0))) {
            under.push((e, v, far));
        }
    }
    for (e, v, far) in under {
        dropped.insert(e);
        gone.insert(far);
        let by = near[&v].clone();
        near.entry(far).or_default().extend(by);
        for x in body.edge_ids() {
            let edge = body.edge(x);
            if edge.curve.is_none() && edge.start == far {
                dropped.insert(x);
            }
        }
    }
}

/// Face `f` of `tool` added to `out` on the edges `map` stands its edges with, named `names`: facing
/// out of the body where `convex` (the tool is cut away), into it otherwise. An edge that is not
/// the tool's own takes the projection of its points, or with `meridians` the exact parameter
/// curve of a circle of a torus's tube ([`meridian_pcurve`]) where it is one.
fn tool_face(
    out: &mut Brep,
    tool: &Brep,
    f: FaceId,
    map: &HashMap<EdgeId, Mapped>,
    convex: bool,
    meridians: bool,
    names: impl IntoIterator<Item = FaceName>,
) -> FaceId {
    let face = tool.face(f);
    let nf = out.add_face(face.surface.clone(), face.reversed != convex, names);
    for &lp in &face.loops {
        let mut specs = Vec::new();
        for &c in &tool.lp(lp).coedges {
            let co = tool.coedge(c);
            let m = map[&co.edge];
            let params = check::coedge_params(tool, c, 1);
            let reversed = if convex {
                co.reversed == m.flipped
            } else {
                co.reversed != m.flipped
            };
            let pcurve = |at_end: bool| -> PCurve {
                if m.own && !matches!(co.pcurve, PCurve::Projected { .. }) {
                    return co.pcurve.clone();
                }
                let uvs = tool.coedge_uvs(c, &params);
                let seed = if at_end { uvs[1] } else { uvs[0] };
                meridians
                    .then(|| meridian_pcurve(out, &face.surface, m.edge, reversed, seed))
                    .flatten()
                    .unwrap_or(PCurve::Projected { seed })
            };
            specs.push(CoedgeSpec {
                edge: m.edge,
                reversed,
                pcurve: pcurve(convex),
            });
        }
        if convex {
            specs.reverse();
        }
        out.add_loop(nf, specs);
    }
    nf
}

/// The sphere patch closing a corner where the pieces `at` stop short: bounded by each one's end
/// section, an arc of a great circle of the sphere, and facing out of the body.
fn corner_face(
    out: &mut Brep,
    ball: &Ball,
    at: &[usize],
    tmap: &[HashMap<EdgeId, Mapped>],
    tools: &[Option<Brep>],
    parts: &[Parts],
    feature: &str,
) -> Result<FaceId, String> {
    let sphere = ball.surface().map_err(|e| e.to_string())?;
    let mut arcs: Vec<EdgeId> = Vec::new();
    for (&i, &along) in at.iter().zip(&ball.edges) {
        let Some(tool) = &tools[i] else {
            return Err("a corner piece its corners take whole".into());
        };
        // On the plane through the centre square to the piece's edge: the far end section of a
        // piece much shorter than the radius lies within the tolerance of the sphere too.
        let on_ball = |p: Point3| {
            (p.dist(ball.centre) - ball.radius).abs() <= tol::LINEAR
                && (p - ball.centre).dot(along).abs() <= tol::LINEAR
        };
        let mut ends = parts[i].uses.iter().filter(|u| {
            let e = tool.edge(u.0);
            u.1 == Use::Cross
                && on_ball(tool.vertex(e.start).point)
                && on_ball(tool.vertex(e.end).point)
        });
        let (Some(&(e, _)), None) = (ends.next(), ends.next()) else {
            return Err("a corner piece without one end section on its sphere".into());
        };
        arcs.push(tmap[i][&e].edge);
    }
    // Chained end to end, then turned to run counter-clockwise seen from outside.
    let mut lp: Vec<(EdgeId, bool)> = vec![(arcs[0], false)];
    let mut left: Vec<EdgeId> = arcs[1..].to_vec();
    while !left.is_empty() {
        let (e, rev) = *lp.last().expect("started with one");
        let x = out.edge(e);
        let tip = if rev { x.start } else { x.end };
        let k = left
            .iter()
            .position(|&a| out.edge(a).start == tip || out.edge(a).end == tip)
            .ok_or("a corner whose end sections do not close")?;
        let a = left.remove(k);
        lp.push((a, out.edge(a).end == tip));
    }
    let start = |&(e, rev): &(EdgeId, bool)| {
        let x = out.edge(e);
        out.vertex(if rev { x.end } else { x.start }).point
    };
    let corners: Vec<Point3> = lp.iter().map(start).collect();
    let n: Vec3 = ball.middle();
    let turn = (corners[1] - corners[0])
        .cross(corners[2] - corners[1])
        .dot(n);
    if turn < 0.0 {
        lp.reverse();
        for c in &mut lp {
            c.1 = !c.1;
        }
    }
    let surface = Surface::Sphere(sphere);
    let hint = surface.project(ball.centre + n.unit_or_zero() * ball.radius);
    let specs = lp
        .iter()
        .map(|c| CoedgeSpec {
            edge: c.0,
            reversed: c.1,
            pcurve: PCurve::Projected {
                seed: surface.project_near(start(c), hint),
            },
        })
        .collect();
    let f = out.add_face(surface, false, [FaceName::new(feature, "corner")]);
    out.add_loop(f, specs);
    Ok(f)
}

/// What rebuilding a body face's loop reads.
struct Rebuild<'a> {
    picked: &'a [Picked],
    picked_of: &'a HashMap<EdgeId, usize>,
    parts: &'a [Parts],
    tools: &'a [Option<Brep>],
    /// The piece whose tool carries each piece's blend.
    hosts: &'a [usize],
    tmap: &'a [HashMap<EdgeId, Mapped>],
    emap: &'a [Option<EdgeId>],
    ranges: &'a [(f64, f64)],
    cross_edges: &'a [EdgeId],
    dropped: &'a BTreeSet<EdgeId>,
    /// The contact curves two rounds share.
    met: &'a BTreeSet<EdgeId>,
}

/// A coedge spec's ends in `out`.
fn spec_ends(out: &Brep, s: &CoedgeSpec) -> (VertexId, VertexId) {
    let e = out.edge(s.edge);
    if s.reversed {
        (e.end, e.start)
    } else {
        (e.start, e.end)
    }
}

/// Body loop `lp` with each picked edge replaced by its piece's contact curve on this face, each
/// edge cut back to its new ends, and an end section across each corner the blend took off; and
/// whether anything changed. Empty where the blends leave nothing of the loop.
fn rebuild_loop(
    body: &Brep,
    lp: crate::topo::LoopId,
    r: &Rebuild,
    out: &Brep,
) -> Result<(Vec<CoedgeSpec>, bool), String> {
    let face = body.face(body.lp(lp).face);
    let surface = &face.surface;
    let mut changed = false;
    // Each spec with the body coedge it stands for.
    let mut specs: Vec<(CoedgeSpec, CoedgeId)> = Vec::new();
    for &c in &body.lp(lp).coedges {
        let co = body.coedge(c);
        let edge = body.edge(co.edge);
        let (t_start, _) = if co.reversed {
            (edge.range.1, edge.range.0)
        } else {
            edge.range
        };
        if let Some(&i) = r.picked_of.get(&co.edge) {
            changed = true;
            // The corners at the two ends of a piece with no tool meet where it would lie.
            let h = r.hosts[i];
            let Some(tool) = &r.tools[h] else { continue };
            let k = r.picked[h]
                .faces
                .iter()
                .position(|&g| g == body.lp(lp).face)
                .ok_or("a picked edge on a face it does not join")?;
            let contacts: Vec<EdgeId> = r.parts[h]
                .uses
                .iter()
                .filter(|u| u.1 == Use::Contact(k))
                .map(|u| u.0)
                .collect();
            let curve = edge.curve.as_ref().expect("a picked edge has a curve");
            let tm = 0.5 * (edge.range.0 + edge.range.1);
            let (p, d) = curve.d1(tm);
            let shared = r.hosts.iter().filter(|&&x| x == h).count() > 1;
            let ce = match contacts.as_slice() {
                [ce] => ce,
                // The blend meets this face only at a pole, where its neighbours' contacts meet.
                [] if r.parts[h].uses.iter().any(|u| u.1 == Use::Pole) => continue,
                // A strip two pieces lie on has its contact in a stretch for each where another
                // edge of the face ends between them: the one this piece's section crosses, which
                // holds the contact's nearest point to the middle of the piece's edge.
                [_, _] if shared => {
                    let off = |ce: &&EdgeId| {
                        let x = tool.edge(**ce);
                        let c = x.curve.as_ref().expect("checked in parts");
                        curve_distance(c, x.range, p).0
                    };
                    let nearest = contacts.iter().min_by(|a, b| off(a).total_cmp(&off(b)));
                    nearest.expect("two contacts")
                }
                _ => {
                    return Err("a piece with its contact on a face in other than one edge".into());
                }
            };
            let tc = tool.edge(*ce);
            let tcurve = tc.curve.as_ref().expect("checked in parts");
            let d = if co.reversed { -d } else { d };
            let (_, s) = curve_distance(tcurve, tc.range, p);
            let m = r.tmap[h][ce];
            let reversed = (tcurve.d1(s).1.dot(d) < 0.0) != m.flipped;
            // One contact two pieces lie on stands for both their edges.
            let same = |x: &(CoedgeSpec, CoedgeId)| x.0.edge == m.edge && x.0.reversed == reversed;
            if shared && specs.last().is_some_and(same) {
                continue;
            }
            let spec_edge = out.edge(m.edge);
            let start = if reversed {
                spec_edge.end
            } else {
                spec_edge.start
            };
            let hint = body.coedge_uvs(c, &[t_start])[0];
            let seed = surface.project_near(out.vertex(start).point, hint);
            specs.push((
                CoedgeSpec {
                    edge: m.edge,
                    reversed,
                    pcurve: exact_pcurve(out, surface, m.edge, reversed, seed),
                },
                c,
            ));
            continue;
        }
        if r.dropped.contains(&co.edge) {
            changed = true;
            continue;
        }
        let ne = r.emap[co.edge.index()].expect("every unpicked edge is kept");
        let range = r.ranges[co.edge.index()];
        let new_start = if co.reversed { range.1 } else { range.0 };
        let pcurve = match &co.pcurve {
            PCurve::Projected { .. } if new_start != t_start => {
                changed = true;
                PCurve::Projected {
                    seed: body.coedge_uvs(c, &[t_start, new_start])[1],
                }
            }
            other => {
                changed |= range != edge.range;
                other.clone()
            }
        };
        specs.push((
            CoedgeSpec {
                edge: ne,
                reversed: co.reversed,
                pcurve,
            },
            c,
        ));
    }
    if !changed {
        return Ok((specs.into_iter().map(|s| s.0).collect(), false));
    }
    // And where the loop starts between the two.
    let twice = |a: &(CoedgeSpec, CoedgeId), b: &(CoedgeSpec, CoedgeId)| {
        a.0.edge == b.0.edge && a.0.reversed == b.0.reversed
    };
    if specs.len() > 1 && twice(&specs[0], &specs[specs.len() - 1]) {
        specs.pop();
    }
    let n = specs.len();
    let mut joined: Vec<CoedgeSpec> = Vec::with_capacity(n + 2);
    for i in 0..n {
        let (a, ca) = &specs[i];
        joined.push(a.clone());
        let (b, _) = &specs[(i + 1) % n];
        let (_, end) = spec_ends(out, a);
        let (start, _) = spec_ends(out, b);
        if end == start {
            continue;
        }
        let chain = across(out, surface, r.cross_edges, end, start)
            .ok_or("a corner of a face that no one end section closes")?;
        let old = body.coedge(*ca);
        let range = body.edge(old.edge).range;
        let t_end = if old.reversed { range.0 } else { range.1 };
        let hint = body.coedge_uvs(*ca, &[t_end])[0];
        for (x, reversed) in chain {
            let from = if reversed {
                out.edge(x).end
            } else {
                out.edge(x).start
            };
            let seed = surface.project_near(out.vertex(from).point, hint);
            joined.push(CoedgeSpec {
                edge: x,
                reversed,
                pcurve: exact_pcurve(out, surface, x, reversed, seed),
            });
        }
    }
    // A contact curve two rounds share, run out and back, has nothing of the face between.
    while let Some(i) = (0..joined.len()).find(|&i| {
        let (a, b) = (&joined[i], &joined[(i + 1) % joined.len()]);
        joined.len() > 1 && a.edge == b.edge && a.reversed != b.reversed && r.met.contains(&a.edge)
    }) {
        let j = (i + 1) % joined.len();
        joined.remove(i.max(j));
        joined.remove(i.min(j));
    }
    Ok((joined, true))
}

#[cfg(test)]
thread_local! {
    /// Gives this thread's sewn edges projected parameter curves only, in tests, so the exact
    /// ones can be held to what projection gives.
    static PROJECTED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
pub(super) fn set_projected(on: bool) {
    PROJECTED.set(on);
}

/// Whether sewn edges that run along their surfaces' parameter lines get straight parameter
/// curves.
pub(super) fn exact_pcurves() -> bool {
    #[cfg(test)]
    {
        !PROJECTED.get()
    }
    #[cfg(not(test))]
    {
        true
    }
}

/// The parameter curve on `surface` of edge `e` of `out`, run against it where `reversed`, that
/// starts at `seed`: straight where the edge runs along the surface's parameter lines, which holds
/// it exactly, and projected otherwise. A line on a plane is straight in the plane's parameters,
/// whose map is affine; a line along a cylinder's axis keeps its angle and moves along the axis at
/// its own pace along it; a circle about the axis square to it keeps its height and turns the angle
/// as its own parameter does, with the axis or against it. A periodic angle starts on the branch
/// the seed takes.
fn exact_pcurve(out: &Brep, surface: &Surface, e: EdgeId, reversed: bool, seed: Vec2) -> PCurve {
    if !exact_pcurves() {
        return PCurve::Projected { seed };
    }
    let edge = out.edge(e);
    let t_start = if reversed { edge.range.1 } else { edge.range.0 };
    let along = |a: Vec3, b: Vec3| a.cross(b).norm() <= tol::ANGULAR;
    let pcurve = |origin: Vec2, dir: Vec2| PCurve::Affine { origin, dir };
    match (surface, edge.curve.as_ref()) {
        (Surface::Plane(p), Some(Curve::Line(l)))
            if l.dir.dot(p.frame.z).abs() <= tol::ANGULAR
                && (l.origin - p.frame.origin).dot(p.frame.z).abs() <= tol::LINEAR =>
        {
            let o = p.frame.to_local(l.origin);
            pcurve(
                Vec2::new(o.x, o.y),
                Vec2::new(l.dir.dot(p.frame.x), l.dir.dot(p.frame.y)),
            )
        }
        (Surface::Cylinder(c), Some(Curve::Line(l)))
            if along(l.dir, c.frame.z)
                && ((l.origin - c.frame.origin).cross(c.frame.z).norm() - c.radius).abs()
                    <= tol::LINEAR =>
        {
            let z = c.frame.z;
            pcurve(
                Vec2::new(seed.x, (l.origin - c.frame.origin).dot(z)),
                Vec2::new(0.0, l.dir.dot(z)),
            )
        }
        (Surface::Cylinder(c), Some(Curve::Circle(k)))
            if along(k.frame.z, c.frame.z)
                && (k.frame.origin - c.frame.origin).cross(c.frame.z).norm() <= tol::LINEAR
                && (k.radius - c.radius).abs() <= tol::LINEAR =>
        {
            let sense = k.frame.z.dot(c.frame.z).signum();
            pcurve(
                Vec2::new(
                    seed.x - sense * t_start,
                    (k.frame.origin - c.frame.origin).dot(c.frame.z),
                ),
                Vec2::new(sense, 0.0),
            )
        }
        _ => PCurve::Projected { seed },
    }
}

/// The parameter curve on `surface`, a torus, of edge `e` of `out`, run against it where
/// `reversed`, that starts at `seed`, where the edge is a circle of the torus's tube: in the half
/// plane through the axis at the seed's `u`, about the tube's centre there, of the tube's radius.
/// On it `u` stays the seed's, and the edge's parameter, its angle about its centre, turns as the
/// surface's `v` does, with it or against it, one for one: both measure angles on one circle from
/// directions fixed in its plane. `None` for any other edge. Projection would read `u` afresh
/// where such an edge meets the axis, as on a horn torus, and could land a whole turn away.
fn meridian_pcurve(
    out: &Brep,
    surface: &Surface,
    e: EdgeId,
    reversed: bool,
    seed: Vec2,
) -> Option<PCurve> {
    let edge = out.edge(e);
    let curve = edge.curve.as_ref()?;
    let (Surface::Torus(s), Curve::Circle(k)) = (surface, curve) else {
        return None;
    };
    let t_start = if reversed { edge.range.1 } else { edge.range.0 };
    let radial = s.frame.radial(seed.x);
    let centre = s.frame.origin + radial * s.major;
    let on_tube = k.frame.origin.dist(centre) <= tol::LINEAR
        && (k.radius - s.minor).abs() <= tol::LINEAR
        && k.frame.z.dot(s.frame.z).abs() <= tol::ANGULAR
        && k.frame.z.dot(radial).abs() <= tol::ANGULAR;
    if !on_tube {
        return None;
    }
    let (at, dv) = {
        let (p, _, dv) = surface.d1(seed.x, seed.y);
        (p, dv)
    };
    let (p, dt) = curve.d1(t_start);
    if at.dist(p) > tol::LINEAR {
        return None;
    }
    // Both derivatives are tangent to the one circle, of lengths its radius and the tube's.
    let along = dt.dot(dv);
    if along.abs() < 0.5 * k.radius * s.minor {
        return None;
    }
    let sense = along.signum();
    Some(PCurve::Affine {
        origin: Vec2::new(seed.x, seed.y - sense * t_start),
        dir: Vec2::new(0.0, sense),
    })
}

/// The end sections that close a face's corner from `from` to `to`: one, or a chain of them where
/// the blend's end crosses the face past a short edge, each lying on the face's `surface`.
fn across(
    out: &Brep,
    surface: &Surface,
    cross_edges: &[EdgeId],
    from: VertexId,
    to: VertexId,
) -> Option<Vec<(EdgeId, bool)>> {
    let joins = |x: EdgeId, at: VertexId| {
        let xe = out.edge(x);
        if xe.start == at {
            Some((x, false))
        } else if xe.end == at {
            Some((x, true))
        } else {
            None
        }
    };
    let direct: Vec<(EdgeId, bool)> = cross_edges
        .iter()
        .filter_map(|&x| joins(x, from))
        .filter(|&(x, rev)| {
            let xe = out.edge(x);
            (if rev { xe.start } else { xe.end }) == to
        })
        .collect();
    match direct.as_slice() {
        [one] => return Some(vec![*one]),
        [] => {}
        _ => return None,
    }
    let on_face = |x: EdgeId| {
        let xe = out.edge(x);
        let Some(c) = xe.curve.as_ref() else {
            return false;
        };
        (0..=4).all(|i| {
            let t = xe.range.0 + (xe.range.1 - xe.range.0) * i as f64 / 4.0;
            signed_distance(surface, c.eval(t)).abs() <= tol::LINEAR
        })
    };
    let mut chain: Vec<(EdgeId, bool)> = Vec::new();
    let mut at = from;
    for _ in 0..4 {
        let next: Vec<(EdgeId, bool)> = cross_edges
            .iter()
            .filter(|&&x| !chain.iter().any(|c| c.0 == x) && on_face(x))
            .filter_map(|&x| joins(x, at))
            .collect();
        let [(x, rev)] = next.as_slice() else {
            return None;
        };
        chain.push((*x, *rev));
        let xe = out.edge(*x);
        at = if *rev { xe.start } else { xe.end };
        if at == to {
            return Some(chain);
        }
    }
    None
}

/// Whether a face the blend made or changed shares an edge with another face on its surface, so
/// [`unify`] would merge them.
fn mergeable(b: &Brep, sides: &[Option<usize>]) -> bool {
    let mut faces_of: HashMap<EdgeId, Vec<FaceId>> = HashMap::default();
    for c in b.coedge_ids() {
        faces_of
            .entry(b.coedge(c).edge)
            .or_default()
            .push(b.coedge_face(c));
    }
    faces_of.values().any(|fs| {
        fs.len() == 2
            && fs[0] != fs[1]
            && (sides[fs[0].index()].is_none() || sides[fs[1].index()].is_none())
            && same_domain(&b.face(fs[0]).surface, &b.face(fs[1]).surface)
    })
}

#[cfg(test)]
mod swing_tests;

#[cfg(test)]
pub(super) mod tests {
    use std::f64::consts::{FRAC_PI_2, PI, SQRT_2};

    use super::super::{FORCE, Method, chamfer, fillet};
    use crate::{
        Error, Result, check,
        math::{Frame, Vec2, Vec3},
        measure,
        profile::{NamedSegment, Profile, ProfileLoop, Segment},
        sweep::{extrude, revolve},
        topo::Brep,
    };

    fn up() -> Frame {
        Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap()
    }

    /// A flat face of `v`, a line from `out` to `v` (or from `v` to `out` where `line_in`), a
    /// spline from `v` through `inner` to `tip_end` with weights `weights`, and lines from there
    /// through `corner` back to `out`, the spline first in the loop where `spline_first`; with its
    /// face, line and spline. The face need be no valid one: [`super::crossings_by`] reads only its
    /// edges.
    #[allow(clippy::too_many_arguments)]
    fn line_and_spline(
        out: Vec3,
        v: Vec3,
        inner: &[Vec3],
        tip_end: Vec3,
        corner: Vec3,
        weights: Option<Vec<f64>>,
        line_in: bool,
        spline_first: bool,
    ) -> (Brep, super::FaceId, super::EdgeId, super::EdgeId) {
        use super::{CoedgeSpec, PCurve};
        use crate::geom::{Curve, Line, NurbsCurve, Plane, Surface};
        let mut b = Brep::new();
        let ids = [out, v, tip_end, corner].map(|p| b.add_vertex(p));
        let straight = |b: &mut Brep, i: usize, j: usize| {
            let (p, q) = (b.vertex(ids[i]).point, b.vertex(ids[j]).point);
            let (l, len) = Line::through(p, q).unwrap();
            b.add_edge(Curve::Line(l), (0.0, len), ids[i], ids[j])
        };
        let line = if line_in {
            straight(&mut b, 1, 0)
        } else {
            straight(&mut b, 0, 1)
        };
        let mut ctrl = vec![v];
        ctrl.extend_from_slice(inner);
        ctrl.push(tip_end);
        let degree = ctrl.len().min(4) - 1;
        let spans = ctrl.len() - degree;
        let mut knots = vec![0.0; degree + 1];
        knots.extend((1..spans).map(|k| k as f64 / spans as f64));
        knots.extend(vec![1.0; degree + 1]);
        let n = NurbsCurve::new(degree, knots, ctrl, weights).unwrap();
        let spline = b.add_edge(Curve::Nurbs(Box::new(n)), (0.0, 1.0), ids[1], ids[2]);
        let side = straight(&mut b, 2, 3);
        let back = straight(&mut b, 3, 0);
        let surface = Surface::Plane(Plane { frame: up() });
        let f = b.add_face(surface.clone(), false, []);
        let mut edges = vec![line, spline, side, back];
        if spline_first {
            edges.rotate_left(1);
        }
        let specs = edges
            .into_iter()
            .map(|e| CoedgeSpec {
                edge: e,
                reversed: false,
                pcurve: PCurve::Projected {
                    seed: surface.project(b.vertex(b.edge(e).start).point),
                },
            })
            .collect();
        b.add_loop(f, specs);
        (b, f, line, spline)
    }

    #[test]
    fn a_line_leaving_a_conics_end_is_passed_over_only_where_the_search_finds_nothing_kept() {
        // A flat face: a line from (0, 0) out at angle `a`, a conic's arc from there through the
        // control point (1, 1) to (2, 0), and two lines closing it. The line leaves square to
        // the arc's first side at 135°: just past that the pair is passed over, just short of it
        // searched, and either way the face's crossings are those the full search gives. So it
        // is with the arc first or the line first, and with the line run either way.
        use super::{EdgeId, crossings_by, leave_apart};
        let at = |x: f64, y: f64| Vec3::new(x, y, 0.0);
        for (a, passed) in [
            (0.75 * PI + 1e-9, true),
            (0.75 * PI + 0.3, true),
            (0.75 * PI - 1e-9, false),
        ] {
            for (line_in, spline_first) in [(false, false), (true, false), (false, true)] {
                let (b, f, line, arc) = line_and_spline(
                    at(a.cos(), a.sin()),
                    at(0.0, 0.0),
                    &[at(1.0, 1.0)],
                    at(2.0, 0.0),
                    at(2.0, 2.0),
                    Some(vec![1.0, 0.7, 1.0]),
                    line_in,
                    spline_first,
                );
                assert_eq!(leave_apart(&b, line, arc), passed, "{a}");
                assert_eq!(leave_apart(&b, arc, line), passed, "{a}");
                let fresh = |_: EdgeId| true;
                let full = crossings_by(&b, f, &fresh, false);
                assert_eq!(crossings_by(&b, f, &fresh, true), full, "{a}");
                assert!(full.is_empty(), "{a}: {full:?}");
            }
        }
    }

    #[test]
    fn a_line_and_a_spline_from_one_vertex_cross_where_the_full_search_says_whether_passed_over() {
        // Random flat faces of a line and a spline of degree 2 or 3 from one vertex, closed by two
        // lines that may cross either: the crossings with pairs passed over are those of the full
        // search, whichever edge comes first; many pairs are passed over, and many faces cross. The draws take
        // integers and square roots alone, which round the same on every platform.
        use super::{EdgeId, crossings_by, leave_apart};
        let mut seed: u64 = 0x5eed_b1e4d;
        let mut next = move || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((seed >> 33) as f64) / f64::from(1u32 << 31)
        };
        let (mut passed, mut crossed) = (0, 0);
        for case in 0..300 {
            let v = Vec3::new(next() - 0.5, next() - 0.5, 0.0);
            // The line's direction out of `v`, and the spline's control points: behind the line
            // (square to or back from it) in most draws, anywhere in the rest.
            let (dx, dy) = (next() - 0.5, next() - 0.5);
            let norm = (dx * dx + dy * dy).sqrt().max(1e-3);
            let u = Vec3::new(dx / norm, dy / norm, 0.0);
            let w = Vec3::new(-u.y, u.x, 0.0);
            let behind = next() < 0.7;
            let count = 2 + (next() * 3.0) as usize;
            let mut pts: Vec<Vec3> = (0..count)
                .map(|_| {
                    let back = if behind {
                        -2.0 * next()
                    } else {
                        4.0 * next() - 2.0
                    };
                    v + u * back + w * (4.0 * next() - 2.0)
                })
                .collect();
            let tip_end = pts.pop().unwrap();
            let weights = (next() < 0.5).then(|| {
                (0..count + 1)
                    .map(|_| 0.3 + 2.7 * next())
                    .collect::<Vec<f64>>()
            });
            let out = v + u * (0.5 + 2.0 * next());
            let corner = Vec3::new(4.0 * next() - 2.0, 4.0 * next() - 2.0, 0.0);
            let (line_in, spline_first) = (next() < 0.5, next() < 0.5);
            let (b, f, line, spline) = line_and_spline(
                out,
                v,
                &pts,
                tip_end,
                corner,
                weights,
                line_in,
                spline_first,
            );
            if leave_apart(&b, line, spline) {
                passed += 1;
            }
            let fresh = |_: EdgeId| true;
            let full = crossings_by(&b, f, &fresh, false);
            if !full.is_empty() {
                crossed += 1;
            }
            assert_eq!(crossings_by(&b, f, &fresh, true), full, "case {case}");
        }
        assert!(passed >= 100, "{passed} passed over");
        assert!(crossed >= 30, "{crossed} with crossings");
    }

    #[test]
    fn faces_a_blend_leaves_as_they_were_keep_their_memos_and_change_nothing() {
        // Random blocks with one to three random edges rounded at a random radius, some too large
        // to fit: the faces each round leaves as they were keep their memos, and each round gives
        // what it gives with every face's memo fresh, the same solid or the same refusal.
        use std::sync::Arc;
        let mut seed: u64 = 0xb1e4_d5ee;
        let mut next = move || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((seed >> 33) as f64) / f64::from(1u32 << 31)
        };
        let (mut kept, mut made, mut refused) = (0, 0, 0);
        for case in 0..40 {
            let b = block(2.0 + 8.0 * next(), 2.0 + 8.0 * next(), 2.0 + 8.0 * next());
            let all: Vec<_> = b.edge_ids().collect();
            let mut edges = Vec::new();
            for _ in 0..1 + (next() * 3.0) as usize {
                let e = all[(next() * all.len() as f64) as usize % all.len()];
                if !edges.contains(&e) {
                    edges.push(e);
                }
            }
            let radius = 0.2 + 3.0 * next();
            super::FRESH.set(true);
            let fresh = crate::blend::fillet_edges(&b, &edges, radius, "fil");
            super::FRESH.set(false);
            let shared = crate::blend::fillet_edges(&b, &edges, radius, "fil");
            match (&shared, &fresh) {
                (Ok(s), Ok(f)) => {
                    assert_eq!(s, f, "case {case}");
                    assert!(check::check(s).is_empty(), "case {case}");
                    made += 1;
                    kept += s
                        .face_ids()
                        .filter(|&g| {
                            b.face_ids()
                                .any(|o| Arc::ptr_eq(&s.shared_memo(g), &b.shared_memo(o)))
                        })
                        .count();
                }
                (Err(s), Err(f)) => {
                    assert_eq!(s.to_string(), f.to_string(), "case {case}");
                    refused += 1;
                }
                _ => panic!("case {case}: {shared:?} against {fresh:?}"),
            }
        }
        assert!(made >= 20 && refused >= 3, "{made} made, {refused} refused");
        assert!(kept >= 20, "{kept} faces kept their memos");
    }

    fn prism(profile: &Profile, h: f64, id: &str) -> Brep {
        extrude(profile, &up(), h, id).unwrap()
    }

    fn block(w: f64, d: f64, h: f64) -> Brep {
        prism(&Profile::rect(Vec2::new(w / 2.0, d / 2.0), w, d), h, "b")
    }

    fn with(method: Method, make: &dyn Fn() -> Result<Brep>) -> Result<Brep> {
        FORCE.set(Some(method));
        let out = make();
        FORCE.set(None);
        out
    }

    /// The blend sewn, checked valid, equal to the tools' result in area, volume, faces and names,
    /// and to the hand-worked `volume` and `area`.
    fn sewn_as_tools(make: &dyn Fn() -> Result<Brep>, volume: f64, area: f64) -> Brep {
        let sewn = with(Method::Sewn, make).unwrap();
        let tools = with(Method::Tools, make).unwrap();
        assert!(check::check(&sewn).is_empty(), "{:?}", check::check(&sewn));
        let (sa, sv) = measure::area_and_volume(&sewn);
        let (ta, tv) = measure::area_and_volume(&tools);
        assert!(
            (sv - tv).abs() <= 1e-9 * tv,
            "volume {sv} vs the tools' {tv}"
        );
        assert!((sa - ta).abs() <= 1e-9 * ta, "area {sa} vs the tools' {ta}");
        assert!(
            (sv - volume).abs() <= 1e-9 * volume,
            "volume {sv} vs {volume}"
        );
        assert!((sa - area).abs() <= 1e-9 * area, "area {sa} vs {area}");
        assert_eq!(sewn.name_counts(), tools.name_counts());
        assert_eq!(sewn.face_count(), tools.face_count());
        sewn
    }

    /// ∫ₐᵇ f by Simpson's rule on 2000 panels, for the smooth integrands of hand values.
    fn simpson_on(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
        let n = 2000;
        let h = (b - a) / n as f64;
        let inner: f64 = (1..n)
            .map(|i| f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (f(a) + inner + f(b)) * h / 3.0
    }

    fn simpson(f: &dyn Fn(f64) -> f64, b: f64) -> f64 {
        simpson_on(f, 0.0, b)
    }

    fn named(b: &Brep, name: &str) -> usize {
        b.name_counts().get(name).copied().unwrap_or(0)
    }

    #[test]
    fn a_seam_meets_a_whole_circle_at_their_vertex_from_either_end_of_its_turn() {
        // A bore's rim circle of radius 2, a whole turn from its one vertex and back to it, and
        // the bore's seam, a line up from that vertex. Where the two are found to meet lies
        // within rounding of the vertex, on one side of it round the circle or the other: at
        // the start of the circle's turn or at its end. Either is the vertex the edges share.
        use crate::geom::{Circle, Curve, Line};
        use std::f64::consts::TAU;
        let mut b = Brep::new();
        let v = b.add_vertex(Vec3::new(2.0, 0.0, 0.0));
        let w = b.add_vertex(Vec3::new(2.0, 0.0, 5.0));
        let circle = Curve::Circle(Circle {
            frame: up(),
            radius: 2.0,
        });
        let rim = b.add_edge(circle.clone(), (0.0, TAU), v, v);
        let line = Curve::Line(Line {
            origin: Vec3::new(2.0, 0.0, 0.0),
            dir: Vec3::Z,
        });
        let seam = b.add_edge(line, (0.0, 5.0), v, w);
        for turned in [1e-9, -1e-9, 0.0] {
            let p = circle.eval(turned);
            assert!(super::at_shared_vertex(&b, rim, seam, p), "{turned}");
            assert!(super::at_shared_vertex(&b, seam, rim, p), "{turned}");
        }
        // A quarter turn on, the circle is 2√2 from the vertex and nowhere near the seam.
        let far = circle.eval(TAU / 4.0);
        assert!(!super::at_shared_vertex(&b, rim, seam, far));
    }

    #[test]
    fn a_straight_round_between_square_ends_is_sewn() {
        // A 40 × 30 × 20 box rounded at radius 5 along its 40 long top edge at y = 0: a quarter
        // cylinder replaces two 5 × 40 strips, and each end face loses a spandrel 25·(1 − π/4).
        let spandrel = 25.0 * (1.0 - PI / 4.0);
        let b = sewn_as_tools(
            &|| fillet(&block(40.0, 30.0, 20.0), &[("b.end", "b.v_min")], 5.0, "f"),
            24000.0 - 40.0 * spandrel,
            5200.0 - 400.0 + FRAC_PI_2 * 5.0 * 40.0 - 2.0 * spandrel,
        );
        assert_eq!(b.face_count(), 7);
        assert_eq!(named(&b, "f.round_0"), 1);
    }

    #[test]
    fn a_concave_round_adds_material_between_square_ends() {
        // An L of 40 × 10 and 10 × 30 legs, 20 high: radius 2 in its inner corner adds a spandrel
        // 4·(1 − π/4) along 20, trades two 2 × 20 strips for a quarter cylinder, and widens the
        // top and bottom by a spandrel each.
        let pts = [
            (0.0, 0.0),
            (40.0, 0.0),
            (40.0, 10.0),
            (10.0, 10.0),
            (10.0, 30.0),
            (0.0, 30.0),
        ]
        .map(|(x, y)| Vec2::new(x, y));
        let l = prism(
            &Profile::polygon(&pts, &["a", "b", "c", "d", "e", "f"]),
            20.0,
            "l",
        );
        let spandrel = 4.0 * (1.0 - PI / 4.0);
        let b = sewn_as_tools(
            &|| fillet(&l, &[("l.c", "l.d")], 2.0, "f"),
            600.0 * 20.0 + 20.0 * spandrel,
            1200.0 + 140.0 * 20.0 - 80.0 + FRAC_PI_2 * 2.0 * 20.0 + 2.0 * spandrel,
        );
        assert_eq!(named(&b, "f.round_0"), 1);
    }

    #[test]
    fn a_round_on_a_whole_circle_is_a_torus_with_its_own_seam() {
        // A disc of radius 10, 10 high, rounded at radius 2 round its top. Pappus: the spandrel's
        // centroid sits 2·(10 − 3π)/(12 − 3π) in from the rim, the quarter arc's 2·(1 − 2/π).
        let (rr, r, h) = (10.0, 2.0, 10.0);
        let disc = prism(&Profile::circle(Vec2::ZERO, 2.0 * rr), h, "d");
        let spandrel = r * r * (1.0 - PI / 4.0);
        let off = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let arc = FRAC_PI_2 * r * 2.0 * PI * (rr - r * (1.0 - 2.0 / PI));
        let b = sewn_as_tools(
            &|| fillet(&disc, &[("d.end", "d.side")], r, "f"),
            PI * rr * rr * h - spandrel * 2.0 * PI * (rr - off),
            PI * rr * rr + PI * (rr - r).powi(2) + 2.0 * PI * rr * (h - r) + arc,
        );
        assert_eq!(b.face_count(), 4);
    }

    #[test]
    fn mitered_chamfers_share_their_end_on_the_plane_between_them() {
        // Chamfers of 2 along the top edges at y = 0 (40 long) and x = 40 (30 long) of a
        // 40 × 30 × 20 box, mitered at their corner. Each prism of section 2 runs along its
        // centroid line, 2/3 in from each face, to the miter: 40 − 2/3 and 30 − 2/3. The top keeps
        // 38 × 28, the two walls 18 of their height, the far ends lose a triangle each, and each
        // bevel is a trapezoid 2√2 wide between its 40 (30) long foot and 38 (28) long head.
        let d = 2.0;
        let b = sewn_as_tools(
            &|| {
                chamfer(
                    &block(40.0, 30.0, 20.0),
                    &[("b.end", "b.v_min"), ("b.end", "b.u_max")],
                    d,
                    "c",
                )
            },
            24000.0 - d * d / 2.0 * (70.0 - 2.0 * d / 3.0),
            1200.0
                + 38.0 * 28.0
                + 70.0 * 18.0
                + (600.0 + 800.0 - d * d)
                + d * SQRT_2 * ((80.0 - d) + (60.0 - d)) / 2.0,
        );
        assert_eq!(named(&b, "c.bevel_0"), 1);
        assert_eq!(named(&b, "c.bevel_1"), 1);
    }

    #[test]
    fn three_rounds_close_with_a_sewn_sphere_octant() {
        // A 20 cube rounded at radius 4 on the three edges at one corner: each round runs 16 to
        // the corner's cube of side 4, which keeps an eighth of the ball.
        let pairs = [
            ("b.end", "b.u_max"),
            ("b.end", "b.v_max"),
            ("b.u_max", "b.v_max"),
        ];
        let spandrel = 16.0 * (1.0 - PI / 4.0);
        let b = sewn_as_tools(
            &|| fillet(&block(20.0, 20.0, 20.0), &pairs, 4.0, "f"),
            8000.0 - 3.0 * 16.0 * spandrel - (64.0 - PI * 64.0 / 6.0),
            2400.0 - 3.0 * 4.0 * 16.0 * 2.0 - 3.0 * 16.0 - 3.0 * spandrel
                + 3.0 * FRAC_PI_2 * 4.0 * 16.0
                + PI * 16.0 / 2.0,
        );
        assert_eq!(named(&b, "f.corner"), 1);
    }

    /// The area of a polygon by the shoelace formula.
    fn shoelace(p: &[Vec2]) -> f64 {
        (0..p.len())
            .map(|i| p[i].cross(p[(i + 1) % p.len()]))
            .sum::<f64>()
            / 2.0
    }

    #[test]
    fn three_rounds_at_a_sharp_corner_close_with_a_sphere_triangle() {
        // A kite V (0, 0), A (20, 0), D, B = 20·(cos 60°, sin 60°), square at A and B, 10 high,
        // rounded at radius 2 on the vertical edge at V and both top edges there. The ball 2 from
        // all three planes sits T = 2·cot 30° along each side from V, so each round stops T from
        // the corner. The cell between the ball's centre and the corner is three pyramids of
        // height 2 on T × 2 rectangles, and the ball's part of it is the solid angle of the
        // triangle of the normals: two right angles and π − α between the sides, so Ω = π − α.
        let (r, h, side, alpha) = (2.0_f64, 10.0, 20.0, PI / 3.0);
        let t = r / (alpha / 2.0).tan();
        let b_pt = Vec2::new(side * alpha.cos(), side * alpha.sin());
        let d_pt = Vec2::new(side, side * (alpha / 2.0).tan());
        let kite = [Vec2::ZERO, Vec2::new(side, 0.0), d_pt, b_pt];
        let body = prism(&Profile::polygon(&kite, &["va", "ad", "db", "bv"]), h, "k");
        let pairs = [("k.va", "k.bv"), ("k.end", "k.va"), ("k.end", "k.bv")];
        let base = shoelace(&kite);
        let s_v = r * t - r * r * (PI - alpha) / 2.0;
        let s_q = r * r * (1.0 - PI / 4.0);
        let omega = PI - alpha;
        let cell = t * r * r - omega * r.powi(3) / 3.0;
        // The top keeps the kite less a strip r wide along each top edge: P is T along VA and r
        // in, and B' is r along BD from B.
        let along_bd = (d_pt - b_pt) * (1.0 / d_pt.dist(b_pt));
        let top = shoelace(&[
            Vec2::new(t, r),
            Vec2::new(side, r),
            d_pt,
            b_pt + along_bd * r,
        ]);
        sewn_as_tools(
            &|| fillet(&body, &pairs, r, "f"),
            base * h - s_v * (h - r) - 2.0 * s_q * (side - t) - cell,
            (base - s_v)
                + top
                + 2.0 * (side - t) * (h - r)
                + 2.0 * (d_pt.dist(b_pt) * h - s_q)
                + (PI - alpha) * r * (h - r)
                + 2.0 * FRAC_PI_2 * r * (side - t)
                + omega * r * r,
        );
    }

    #[test]
    fn a_round_where_a_hemisphere_meets_its_base_is_a_torus() {
        // A hemisphere of radius 10 rounded at radius 2 along its equator. In the meridian half
        // plane the round's centre is (c, 2), c = √(8² − 2²), touching the base at (c, 0) and the
        // sphere at θ = atan(2/c). The region it takes off is bounded by the base, the sphere's
        // arc and the round's arc; Pappus turns ∮x²/2·dy round the axis into its volume.
        let (rr, r) = (10.0_f64, 2.0_f64);
        let c = ((rr - r).powi(2) - r * r).sqrt();
        let th = (r / c).atan();
        let s = th.sin();
        let sphere_arc = rr.powi(3) / 2.0 * (s - s.powi(3) / 3.0);
        let round_arc = -r / 2.0
            * (c * c * (s + 1.0)
                + 2.0 * c * r * ((th + FRAC_PI_2) / 2.0 + (2.0 * th).sin() / 4.0)
                + r * r * ((s - s.powi(3) / 3.0) + 2.0 / 3.0));
        let quarter = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::new(
                        Segment::Line {
                            a: Vec2::ZERO,
                            b: Vec2::new(rr, 0.0),
                        },
                        "base",
                    ),
                    NamedSegment::new(
                        Segment::Arc {
                            center: Vec2::ZERO,
                            radius: rr,
                            start: 0.0,
                            sweep: FRAC_PI_2,
                        },
                        "side",
                    ),
                    NamedSegment::new(
                        Segment::Line {
                            a: Vec2::new(0.0, rr),
                            b: Vec2::ZERO,
                        },
                        "axis",
                    ),
                ],
            }],
        };
        let frame = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
        let dome = revolve(&quarter, &frame, Vec3::ZERO, Vec3::Z, 2.0 * PI, "h").unwrap();
        let torus = 2.0 * PI * r * (c * (th + FRAC_PI_2) + r * (s + 1.0));
        let b = sewn_as_tools(
            &|| fillet(&dome, &[("h.side", "h.base")], r, "f"),
            2.0 / 3.0 * PI * rr.powi(3) - 2.0 * PI * (sphere_arc + round_arc),
            3.0 * PI * rr * rr - 2.0 * PI * rr * rr * s - PI * (rr * rr - c * c) + torus,
        );
        assert_eq!(b.face_count(), 3);
    }

    #[test]
    fn a_round_runs_past_a_chamfers_short_edge_onto_the_top() {
        // A 40 × 30 × 20 box chamfered 1 along its top edge at y = 0, then rounded at radius 2 on
        // its vertical edge at x = 40, y = 0, which now stops at z = 19 on the bevel. The round's
        // contact on x = 40 lies at y = 2, past the bevel's edge there (y ≤ 1), so the round ends
        // on the bevel and on the top. In (u, w) = (40 − x, y) the spandrel is u ≤ g(w),
        // g = 2 − √(4w − w²), and the body over it stands min(19 + w, 20) high; with w = 2 − 2·cos φ
        // each integral is smooth on either side of w = 1 (φ = π/3).
        let body = chamfer(&block(40.0, 30.0, 20.0), &[("b.end", "b.v_min")], 1.0, "c").unwrap();
        let g = |phi: f64| 2.0 - 2.0 * phi.sin();
        let dw = |phi: f64| 2.0 * phi.sin();
        let w = |phi: f64| 2.0 - 2.0 * phi.cos();
        let (mid, end) = (PI / 3.0, FRAC_PI_2);
        let spandrel = 4.0 * (1.0 - PI / 4.0);
        // The spandrel's area under the bevel (w ≤ 1) and under the top, and its rise above 19.
        let under_bevel = simpson_on(&|p| g(p) * dw(p), 0.0, mid);
        let under_top = simpson_on(&|p| g(p) * dw(p), mid, end);
        let rise = simpson_on(&|p| w(p) * g(p) * dw(p), 0.0, mid) + under_top;
        // The round's generator at φ is 19 + min(w, 1) long.
        let round = 2.0 * (19.0 * end + simpson_on(&w, 0.0, mid) + (end - mid));
        sewn_as_tools(
            &|| fillet(&body, &[("b.u_max", "b.v_min")], 2.0, "f"),
            24000.0 - 20.0 - 19.0 * spandrel - rise,
            5200.0 - 80.0 + 40.0 * SQRT_2
                - 1.0
                - under_top
                - SQRT_2 * under_bevel
                - 39.5
                - 38.0
                - spandrel
                + round,
        );
    }

    #[test]
    fn a_chamfer_into_an_inner_corner_opens_the_wall_past_it() {
        // An L of 40 × 10 and 10 × 30 legs, 20 high, chamfered 1 along the top of its inner face
        // y = 10, which ends square on the inner face x = 10 at the inner corner. That face lies
        // only at y ≥ 10, so the chamfer's end triangle, at 9 ≤ y ≤ 10, opens it past the corner:
        // the face gains the half square the far end x = 40 loses.
        let pts = [
            (0.0, 0.0),
            (40.0, 0.0),
            (40.0, 10.0),
            (10.0, 10.0),
            (10.0, 30.0),
            (0.0, 30.0),
        ]
        .map(|(x, y)| Vec2::new(x, y));
        let l = prism(
            &Profile::polygon(&pts, &["a", "b", "c", "d", "e", "f"]),
            20.0,
            "l",
        );
        sewn_as_tools(
            &|| chamfer(&l, &[("l.end", "l.c")], 1.0, "c"),
            12000.0 - 15.0,
            4000.0 - 60.0 + 30.0 * SQRT_2,
        );
    }

    /// A teardrop: lines from the origin at ±45° to where they touch a circle of radius `r` about
    /// (r√2, 0), and the 270° arc of it between, so the outline is one tangent chain from one
    /// side of the corner at the origin round to the other.
    fn teardrop(r: f64) -> Profile {
        let c = Vec2::new(r * SQRT_2, 0.0);
        let t = r / SQRT_2;
        let (t0, t1) = (Vec2::new(t, -t), Vec2::new(t, t));
        let seg = |segment, name: &str| NamedSegment::new(segment, name);
        Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    seg(
                        Segment::Line {
                            a: Vec2::ZERO,
                            b: t0,
                        },
                        "s0",
                    ),
                    seg(
                        Segment::Arc {
                            center: c,
                            radius: r,
                            start: -0.75 * PI,
                            sweep: 1.5 * PI,
                        },
                        "arc",
                    ),
                    seg(
                        Segment::Line {
                            a: t1,
                            b: Vec2::ZERO,
                        },
                        "s1",
                    ),
                ],
            }],
        }
    }

    #[test]
    fn a_chain_that_closes_on_itself_at_a_miter() {
        // Chamfer 2 round the top of a teardrop of radius 10, 5 high. Its outline is the kite of
        // the 90° corner and the circle, area r², with the 270° sector, 3π/4·r², and runs 2r
        // along the lines and 3π/2·r round the arc. The bevel's triangles, area 2, have their
        // centroids 2/3 in, where the lines stop 2/3 short of the miter and the arc's radius is
        // r − 2/3. The top keeps the teardrop of radius r − 2; each bevel band is 2√2 wide about
        // its middle line, r − 1 along each straight and at radius r − 1 round the arc.
        let (r, h, d) = (10.0, 5.0, 2.0);
        let body = prism(&teardrop(r), h, "t");
        let shape = 1.0 + 0.75 * PI;
        let along = 2.0 + 1.5 * PI;
        let b = sewn_as_tools(
            &|| chamfer(&body, &[("t.end", "t.arc")], d, "c"),
            r * r * shape * h - d * d / 2.0 * (r - d / 3.0) * along,
            (r * r + (r - d).powi(2)) * shape
                + r * along * (h - d)
                + d * SQRT_2 * (r - d / 2.0) * along,
        );
        assert_eq!(named(&b, "c.bevel_0"), 3);
    }

    #[test]
    fn a_round_chain_that_closes_on_itself_at_a_miter() {
        // The teardrop rounded at radius 2: the miter's ends are cut by the plane between the
        // lines along ellipses, which the tools cannot glue, so the tools cut the last straight
        // piece on its own. The spandrel, area r²(1 − π/4), and the quarter arc, length πr/2,
        // have their centroids r(10 − 3π)/(12 − 3π) and r(1 − 2/π) in from each face (Pappus).
        let (rr, h, r) = (10.0, 5.0, 2.0);
        let body = prism(&teardrop(rr), h, "t");
        let shape = 1.0 + 0.75 * PI;
        let along = 2.0 + 1.5 * PI;
        let inset = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let b = sewn_as_tools(
            &|| fillet(&body, &[("t.end", "t.arc")], r, "f"),
            rr * rr * shape * h - r * r * (1.0 - PI / 4.0) * (rr - inset) * along,
            (rr * rr + (rr - r).powi(2)) * shape
                + rr * along * (h - r)
                + FRAC_PI_2 * r * (rr - r * (1.0 - 2.0 / PI)) * along,
        );
        assert_eq!(named(&b, "f.round_0"), 3);
    }

    /// The blend refused sewn, for the checker's `why`, and built by the tools to `volume` with
    /// `faces` faces.
    fn sewn_refused(make: &dyn Fn() -> Result<Brep>, why: &str, volume: f64, faces: usize) {
        match with(Method::Sewn, make) {
            Err(Error::Unsupported(m)) => assert!(m.contains(why), "{m}"),
            other => panic!("sewn: {:?}", other.map(|b| b.face_count())),
        }
        let b = make().unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let v = measure::volume(&b);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "volume {v} vs {volume}"
        );
        assert_eq!(b.face_count(), faces);
    }

    #[test]
    fn a_hole_wholly_inside_the_removed_wedge_goes_with_it() {
        // A Ø1.6 hole along x about (y, z) = (1.2, 18.8) of a 40 × 30 × 20 box lies wholly above
        // the plane z = y + 16 of a chamfer 4 on the top edge at y = 0, and 9.6 − 0.8 = 8.8 from
        // the axis (y, z) = (8, 12) of a round 8 there, so either takes the whole hole away. Sewn,
        // the end faces would keep the hole's rims outside their cut-back outlines.
        let frame = Frame::new(Vec3::new(-1.0, 1.2, 18.8), Vec3::X, Vec3::Y).unwrap();
        let hole = extrude(&Profile::circle(Vec2::ZERO, 1.6), &frame, 42.0, "h").unwrap();
        let body = crate::boolean::difference(&block(40.0, 30.0, 20.0), &hole).unwrap();
        let stray = "lies outside the region its other loops bound";
        sewn_refused(
            &|| chamfer(&body, &[("b.end", "b.v_min")], 4.0, "c"),
            stray,
            24000.0 - 40.0 * 8.0,
            7,
        );
        sewn_refused(
            &|| fillet(&body, &[("b.end", "b.v_min")], 8.0, "f"),
            stray,
            24000.0 - 40.0 * 64.0 * (1.0 - PI / 4.0),
            7,
        );
    }

    #[test]
    fn a_void_wholly_inside_the_removed_wedge_goes_with_it() {
        // A 1 mm cube void about (20, 1, 19) lies above the chamfer plane z = y + 16 and outside
        // the round of radius 8 about (y, z) = (8, 12): its nearest corner is 6.5√2 from the axis.
        let at = Frame::new(Vec3::new(0.0, 0.0, 18.5), Vec3::Z, Vec3::X).unwrap();
        let void = extrude(
            &Profile::rect(Vec2::new(20.0, 1.0), 1.0, 1.0),
            &at,
            1.0,
            "v",
        )
        .unwrap();
        let body = crate::boolean::difference(&block(40.0, 30.0, 20.0), &void).unwrap();
        let stray = "lies outside its outer shell";
        sewn_refused(
            &|| chamfer(&body, &[("b.end", "b.v_min")], 4.0, "c"),
            stray,
            24000.0 - 40.0 * 8.0,
            7,
        );
        sewn_refused(
            &|| fillet(&body, &[("b.end", "b.v_min")], 8.0, "f"),
            stray,
            24000.0 - 40.0 * 64.0 * (1.0 - PI / 4.0),
            7,
        );
    }

    #[test]
    fn rounds_that_cross_at_a_crease_are_sewn_along_it() {
        // A half disc of radius 10, 5 high, rounded at radius 1 along its whole top rim: the
        // straight round and the semicircular one meet square at each end of the diameter, each
        // ending on the other's wall, and their tools joined into one hold the crease where the
        // cylinder crosses the torus.
        let half = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::new(
                        Segment::Line {
                            a: Vec2::new(-10.0, 0.0),
                            b: Vec2::new(10.0, 0.0),
                        },
                        "flat",
                    ),
                    NamedSegment::new(
                        Segment::Arc {
                            center: Vec2::ZERO,
                            radius: 10.0,
                            start: 0.0,
                            sweep: PI,
                        },
                        "round",
                    ),
                ],
            }],
        };
        let body = prism(&half, 5.0, "h");
        let pairs = [("h.end", "h.flat"), ("h.end", "h.round")];
        let make = || fillet(&body, &pairs, 1.0, "f");
        // Both rounds meet square walls, so at the section angle φ of either arc both strips are
        // δ = 1 − sin φ wide, at depth 1 − cos φ. The face left at that depth is the segment of
        // the circle of radius ρ = 10 − δ beyond the chord δ from its centre, and the crease runs
        // where the chord meets the circle: the straight round is 2√(ρ² − δ²) long there, and the
        // ring turns through π − 2·asin(δ/ρ) at radius ρ.
        let seg = |rho: f64, d: f64| rho * rho * (d / rho).acos() - d * (rho * rho - d * d).sqrt();
        let delta = |phi: f64| 1.0 - phi.sin();
        let rho = |phi: f64| 10.0 - delta(phi);
        let cut = simpson(
            &|phi| (50.0 * PI - seg(rho(phi), delta(phi))) * phi.sin(),
            FRAC_PI_2,
        );
        let straight = simpson(
            &|phi| 2.0 * (rho(phi).powi(2) - delta(phi).powi(2)).sqrt(),
            FRAC_PI_2,
        );
        let ring = simpson(
            &|phi| (PI - 2.0 * (delta(phi) / rho(phi)).asin()) * rho(phi),
            FRAC_PI_2,
        );
        let b = sewn_as_tools(
            &make,
            250.0 * PI - cut,
            seg(9.0, 1.0) + 50.0 * PI + 80.0 + 40.0 * PI + straight + ring,
        );
        assert_eq!(b.face_count(), 6);
    }

    const SIDES: [&str; 4] = ["b.v_min", "b.u_max", "b.v_max", "b.u_min"];

    /// The pairs of faces along the edges of a block's top and, where `bottom`, its bottom, and
    /// along its upright edges.
    fn block_edges(bottom: bool) -> Vec<(&'static str, &'static str)> {
        let mut pairs = Vec::new();
        for (i, side) in SIDES.iter().enumerate() {
            pairs.push(("b.end", *side));
            if bottom {
                pairs.push(("b.start", *side));
            }
            pairs.push((*side, SIDES[(i + 1) % 4]));
        }
        pairs
    }

    #[test]
    fn a_plate_rounded_at_half_its_thickness_is_sewn() {
        // Every edge of a 40 × 30 × 6 plate rounded at 3: every point within 3 of the 34 × 24
        // rectangle at mid-height. The sides are gone, the top and bottom rounds along each are
        // one half cylinder, and the two balls at each upright edge one quarter ball.
        let (core, rim, r) = (34.0 * 24.0, 2.0 * (34.0 + 24.0), 3.0);
        let b = sewn_as_tools(
            &|| fillet(&block(40.0, 30.0, 6.0), &block_edges(true), r, "f"),
            2.0 * r * core + PI * r * r / 2.0 * rim + 4.0 / 3.0 * PI * r.powi(3),
            2.0 * core + PI * r * rim + 4.0 * PI * r * r,
        );
        assert_eq!(b.face_count(), 10);
        assert_eq!(named(&b, "f.corner"), 4);
        for side in SIDES {
            assert_eq!(named(&b, side), 0, "{side}");
        }
    }

    #[test]
    fn a_rib_rounded_at_half_its_width_is_sewn() {
        // The top and upright edges of a 40 × 6 × 10 rib rounded at 3. Its plan is a stadium on a
        // 34 × 6 rectangle; above the rounds' axis at height 7 it is half a cylinder 34 long and
        // two quarter balls. The top and both ends are gone, and the bottom edge of each end with
        // them: the bottom's outline runs from one upright round's foot straight into the next.
        let (c, r, h) = (34.0, 3.0, 10.0);
        let (plan, rim) = (2.0 * r * c + PI * r * r, 2.0 * c + 2.0 * PI * r);
        let b = sewn_as_tools(
            &|| fillet(&block(40.0, 6.0, h), &block_edges(false), r, "f"),
            plan * (h - r) + PI * r * r / 2.0 * c + 2.0 / 3.0 * PI * r.powi(3),
            plan + rim * (h - r) + PI * r * c + 2.0 * PI * r * r,
        );
        assert_eq!(b.face_count(), 8);
        assert_eq!(named(&b, "f.corner"), 2);
        for gone in ["b.end", "b.u_min", "b.u_max"] {
            assert_eq!(named(&b, gone), 0, "{gone}");
        }
    }

    #[test]
    fn a_plate_of_slanted_sides_rounded_at_half_its_thickness_is_sewn() {
        // A plate 6 thick, 40 long, on a section 30 wide at the bottom whose sides lean in at 60°
        // and 45°, rounded at 3. The balls at the foot and head of a side leaning at α stand
        // 3·cot(α/2) and 3·tan(α/2) back along the edge up it, its whole length 6/sin α. The solid
        // is every point within 3 of the rectangle at mid-thickness 3 inside each side, which
        // lies 3·cot(α/2) in from where the side meets the bottom.
        let (base, l, h, r) = (30.0, 40.0, 6.0, 3.0_f64);
        let (alpha, beta) = (PI / 3.0, PI / 4.0);
        let pts = [
            Vec2::new(0.0, 0.0),
            Vec2::new(base, 0.0),
            Vec2::new(base - h / beta.tan(), h),
            Vec2::new(h / alpha.tan(), h),
        ];
        let body = prism(
            &Profile::polygon(&pts, &["bottom", "right", "top", "left"]),
            l,
            "b",
        );
        let sides = ["b.bottom", "b.right", "b.top", "b.left"];
        let mut pairs = Vec::new();
        for (i, side) in sides.iter().enumerate() {
            pairs.push(("b.start", *side));
            pairs.push(("b.end", *side));
            pairs.push((*side, sides[(i + 1) % 4]));
        }
        let across = base - r / (alpha / 2.0).tan() - r / (beta / 2.0).tan();
        let (core, rim) = (across * (l - h), 2.0 * (across + l - h));
        let b = sewn_as_tools(
            &|| fillet(&body, &pairs, r, "f"),
            2.0 * r * core + PI * r * r / 2.0 * rim + 4.0 / 3.0 * PI * r.powi(3),
            2.0 * core + PI * r * rim + 4.0 * PI * r * r,
        );
        assert_eq!(b.face_count(), 10);
        assert_eq!(named(&b, "f.corner"), 4);
    }

    #[test]
    fn a_round_far_shorter_than_its_radius_between_two_corners_is_sewn() {
        // A 40 × 30 × 6 plate rounded at 3 − 1e-5: each upright edge keeps a round 2e-5 long,
        // both of whose end sections lie within the tolerance of either corner's sphere. The
        // solid is every point within r of the box r inside each face.
        let r = 3.0 - 1e-5;
        let (a, b, c) = (40.0 - 2.0 * r, 30.0 - 2.0 * r, 6.0 - 2.0 * r);
        let (faces, edges) = (2.0 * (a * b + b * c + c * a), a + b + c);
        let out = sewn_as_tools(
            &|| fillet(&block(40.0, 30.0, 6.0), &block_edges(true), r, "f"),
            a * b * c + r * faces + PI * r * r * edges + 4.0 / 3.0 * PI * r.powi(3),
            faces + 2.0 * PI * r * edges + 4.0 * PI * r * r,
        );
        assert_eq!(out.face_count(), 26);
        assert_eq!(named(&out, "f.corner"), 8);
    }

    #[test]
    fn foot_rounds_whose_contact_crosses_the_seam_of_their_ball_are_sewn() {
        // A ball of radius 41.23 with a post 8 by 30 on it. At (−5, 3) the wall `u_max` stands
        // at x = −1, 1 mm short of the pole, and a round of 2 at its foot touches the ball past
        // the pole, across the seam that runs on from it: the seam from there to the pole goes
        // under the round, with the pole. At (5, 16) the wall `v_min` stands 1 mm beside the
        // seam, and its round's ends cross the seam twice, taking the stretch between. Sewn,
        // each is the tools' result; the hand-worked measures are in the post-on-ball tests.
        let ball = || crate::primitive::sphere(&up(), 41.23, "ball").unwrap();
        for (centre, wall) in [
            (Vec2::new(-5.0, 3.0), "post.u_max"),
            (Vec2::new(5.0, 16.0), "post.v_min"),
        ] {
            let foot = Profile::rect(centre, 8.0, 30.0);
            let body = crate::boolean::union(&ball(), &prism(&foot, 60.0, "post")).unwrap();
            let make = || fillet(&body, &[(wall, "ball.skin")], 2.0, "foot");
            let sewn = with(Method::Sewn, &make).unwrap();
            let tools = with(Method::Tools, &make).unwrap();
            assert!(check::check(&sewn).is_empty(), "{:?}", check::check(&sewn));
            let (sa, sv) = measure::area_and_volume(&sewn);
            let (ta, tv) = measure::area_and_volume(&tools);
            assert!(
                (sv - tv).abs() <= 1e-9 * tv,
                "{wall}: volume {sv} vs the tools' {tv}"
            );
            assert!(
                (sa - ta).abs() <= 1e-9 * ta,
                "{wall}: area {sa} vs the tools' {ta}"
            );
            assert_eq!(sewn.name_counts(), tools.name_counts());
        }
    }

    /// A plate 10 tall whose rim runs along an arc of radius 30 about the origin and then, kinked
    /// toward the plate by `kink` at the vertex between them, along an arc of radius 6: each arc
    /// ends on a line through its own center, so a round on it ends square on its section there.
    pub(crate) fn kinked_plate(kink: f64) -> Brep {
        kinked_plate_from(kink, -0.3)
    }

    /// [`kinked_plate`] with its first rim starting at angle `from` about the origin.
    pub(crate) fn kinked_plate_from(kink: f64, from: f64) -> Brep {
        let r1 = 30.0;
        let r2 = 6.0;
        let at = 0.375_f64;
        let v = Vec2::new(r1 * at.cos(), r1 * at.sin());
        let center = v - Vec2::new((at + kink).cos(), (at + kink).sin()) * r2;
        let sweep = 1.0;
        let end = center + Vec2::new((at + kink + sweep).cos(), (at + kink + sweep).sin()) * r2;
        let start = Vec2::new(r1 * from.cos(), r1 * from.sin());
        let profile = Profile::outline(vec![
            NamedSegment::line(Vec2::ZERO, start, "s0"),
            NamedSegment::arc(Vec2::ZERO, r1, from, at - from, "rim1"),
            NamedSegment::arc(center, r2, at + kink, sweep, "rim2"),
            NamedSegment::line(end, center, "s3"),
            NamedSegment::line(center, Vec2::ZERO, "s4"),
        ]);
        prism(&profile, 10.0, "b")
    }

    #[test]
    fn rounds_across_a_slight_kink_toward_their_material_are_sewn_on_their_crease() {
        // At these kinks the two rounds' end sections part by more than the tolerance, and they
        // meet at a corner: sewn on their crease, each is the tools' result, which cuts the two
        // pieces in turn, each ended on its own section. At a kink of 0.02 the two walls still
        // meet below the glancing angle at which a piece runs on through the other's wall.
        for kink in [0.02, 1e-5, 1e-6] {
            let body = kinked_plate(kink);
            let make = || {
                fillet(
                    &body,
                    &[("b.rim1", "b.end"), ("b.rim2", "b.end")],
                    1.25,
                    "f",
                )
            };
            let sewn = with(Method::Sewn, &make).unwrap();
            let tools = with(Method::Tools, &make).unwrap();
            assert!(
                check::check(&sewn).is_empty(),
                "{kink}: {:?}",
                check::check(&sewn)
            );
            let (sa, sv) = measure::area_and_volume(&sewn);
            let (ta, tv) = measure::area_and_volume(&tools);
            assert!(
                (sv - tv).abs() <= 1e-9 * tv,
                "{kink}: volume {sv} vs the tools' {tv}"
            );
            assert!(
                (sa - ta).abs() <= 1e-9 * ta,
                "{kink}: area {sa} vs the tools' {ta}"
            );
            assert_eq!(sewn.name_counts(), tools.name_counts(), "{kink}");
        }
    }

    #[test]
    fn rounds_across_a_slight_kink_away_from_their_material_are_sewn_halfway_round() {
        // Kinked away from the plate, the upright edge is concave and the ball swings round it,
        // so little at these kinks that the two rounds, run on to the plane halfway round, stay
        // within the tolerance of the swing and meet there: sewn on that plane, each is the
        // tools' result, which cuts the two pieces in turn, each ended on that plane. Picked
        // either way round, and with the first rim running round more than half a turn, so its
        // far end lies behind the plane.
        let cases = [
            (-5e-4, -0.3, false),
            (-1e-6, -0.3, false),
            (-1e-7, -0.3, false),
            (-1e-6, -0.3, true),
            (-1e-6, -3.125, false),
        ];
        for (kink, from, reversed) in cases {
            let body = kinked_plate_from(kink, from);
            let mut edges = [("b.rim1", "b.end"), ("b.rim2", "b.end")];
            if reversed {
                edges.reverse();
            }
            let make = || fillet(&body, &edges, 1.25, "f");
            let sewn = with(Method::Sewn, &make).unwrap();
            let tools = with(Method::Tools, &make).unwrap();
            assert!(
                check::check(&sewn).is_empty(),
                "{kink}: {:?}",
                check::check(&sewn)
            );
            let (sa, sv) = measure::area_and_volume(&sewn);
            let (ta, tv) = measure::area_and_volume(&tools);
            assert!(
                (sv - tv).abs() <= 1e-9 * tv,
                "{kink}: volume {sv} vs the tools' {tv}"
            );
            assert!(
                (sa - ta).abs() <= 1e-9 * ta,
                "{kink}: area {sa} vs the tools' {ta}"
            );
            assert_eq!(sewn.name_counts(), tools.name_counts(), "{kink}");
        }
    }

    /// Asserts every straight parameter curve of `b` is exact: at nine points along each such
    /// coedge, its face's surface at the parameters is the edge's point, to far within the
    /// tolerance.
    pub(crate) fn assert_straight_pcurves_exact(b: &Brep) {
        for c in b.coedge_ids() {
            let co = b.coedge(c);
            let crate::topo::PCurve::Affine { .. } = co.pcurve else {
                continue;
            };
            let x = b.edge(co.edge);
            let Some(curve) = &x.curve else { continue };
            let s = &b.face(b.coedge_face(c)).surface;
            let ts: Vec<f64> = (0..=8)
                .map(|k| x.range.0 + (x.range.1 - x.range.0) * k as f64 / 8.0)
                .collect();
            let ts: Vec<f64> = if co.reversed {
                ts.into_iter().rev().collect()
            } else {
                ts
            };
            for (t, uv) in ts.iter().zip(b.coedge_uvs(c, &ts)) {
                let d = s.eval(uv.x, uv.y).dist(curve.eval(*t));
                assert!(d <= 1e-9, "coedge {} is {d:e} mm off", c.index());
            }
        }
    }

    /// The blend made with sewn edges given projected parameter curves only.
    fn projected(make: &dyn Fn() -> Result<Brep>) -> Result<Brep> {
        super::set_projected(true);
        let out = make();
        super::set_projected(false);
        out
    }

    #[test]
    fn sewn_edges_along_parameter_lines_take_exact_straight_parameter_curves() {
        // Rims of holes and of bosses, chamfered and filleted, and a block's edges: the contacts
        // on planes and cylinders run along their parameter lines, and each is given the straight
        // curve that holds it exactly. The solid is the one projection gives.
        let block = || prism(&Profile::rect(Vec2::ZERO, 20.0, 14.0), 8.0, "block");
        let bore = |boss: bool| {
            let rod = prism(&Profile::circle(Vec2::new(2.0, 1.0), 7.0), 12.0, "rod");
            if boss {
                let mut lifted = rod.clone();
                lifted.transform(&crate::math::Transform::translation(Vec3::new(
                    0.0, 0.0, 8.0,
                )));
                crate::boolean::union(&block(), &lifted).unwrap()
            } else {
                let mut sunk = rod.clone();
                sunk.transform(&crate::math::Transform::translation(Vec3::new(
                    0.0, 0.0, -2.0,
                )));
                crate::boolean::difference(&block(), &sunk).unwrap()
            }
        };
        let cases: Vec<Box<dyn Fn() -> Result<Brep>>> = vec![
            Box::new(move || fillet(&bore(false), &[("rod.side", "block.end")], 1.2, "rim")),
            Box::new(move || fillet(&bore(true), &[("rod.side", "block.end")], 0.9, "rim")),
            Box::new(move || chamfer(&bore(false), &[("rod.side", "block.end")], 0.7, "rim")),
            Box::new(move || fillet(&block(), &[("block.u_max", "block.end")], 1.5, "edge")),
            Box::new(move || chamfer(&block(), &[("block.v_min", "block.u_min")], 1.1, "edge")),
        ];
        for (i, make) in cases.iter().enumerate() {
            let exact = make().unwrap();
            let rough = projected(make).unwrap();
            assert!(check::check(&exact).is_empty(), "case {i}");
            assert_straight_pcurves_exact(&exact);
            assert_eq!(exact.face_count(), rough.face_count(), "case {i}");
            assert_eq!(exact.name_counts(), rough.name_counts(), "case {i}");
            let (ea, ev) = measure::area_and_volume(&exact);
            let (ra, rv) = measure::area_and_volume(&rough);
            assert!((ev - rv).abs() <= 1e-9 * rv, "case {i}: {ev} against {rv}");
            assert!((ea - ra).abs() <= 1e-9 * ra, "case {i}: {ea} against {ra}");
        }
    }
}
