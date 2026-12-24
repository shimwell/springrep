//! The topology arena: solids of shells of faces bounded by loops of coedges, each the use of an
//! edge by one face. Every entity lives in one [`Brep`] and is referred to by a typed id.

mod codec;
mod cut;
pub(crate) use cut::Link;
mod facts;
mod memo;
mod names;
pub(crate) mod pcurve;
pub(crate) mod radial;
mod similar;

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::sync::Arc;

pub use facts::{Facts, OnFace};
pub(crate) use memo::{ArenaMemo, FaceMemo, FaceVolume, IntegralKey};
pub use names::FaceName;
pub use pcurve::PCurve;
pub(crate) use pcurve::project_on;

use crate::{
    geom::{Curve, Surface},
    math::{Point3, Transform, Vec2},
    tol,
};

macro_rules! id {
    ($(#[$m:meta])* $name:ident) => {
        $(#[$m])*
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub struct $name(u32);

        impl $name {
            pub fn index(self) -> usize {
                self.0 as usize
            }

            fn at(i: usize) -> $name {
                $name(u32::try_from(i).expect("arena index fits in u32"))
            }
        }
    };
}

id!(VertexId);
id!(EdgeId);
id!(CoedgeId);
id!(LoopId);
id!(FaceId);
id!(ShellId);
id!(SolidId);

#[derive(Clone, Debug, PartialEq)]
pub struct Vertex {
    pub point: Point3,
}

/// A bounded piece of a curve from `curve(range.0)` at `start` to `curve(range.1)` at `end`,
/// `range.0 < range.1`. A degenerate edge has no curve: it is a pole, a single vertex that its face
/// spans a stretch of parameter plane at, and `range` is the parameter its pcurve runs over.
#[derive(Clone, Debug, PartialEq)]
pub struct Edge {
    pub curve: Option<Curve>,
    pub range: (f64, f64),
    pub start: VertexId,
    pub end: VertexId,
}

impl Edge {
    pub fn is_degenerate(&self) -> bool {
        self.curve.is_none()
    }
}

/// One face's use of an edge, along the edge's parameter or against it when `reversed`.
#[derive(Clone, Debug, PartialEq)]
pub struct Coedge {
    pub edge: EdgeId,
    pub reversed: bool,
    pub pcurve: PCurve,
    pub lp: LoopId,
}

/// A closed chain of coedges with the face's material on its left, seen from outside the solid.
#[derive(Clone, Debug, PartialEq)]
pub struct Loop {
    pub coedges: Vec<CoedgeId>,
    pub face: FaceId,
}

/// A bounded piece of a surface. Its outward normal is the surface's natural normal, or its
/// opposite when `reversed`. The first loop is the outer one.
#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    pub surface: Surface,
    pub reversed: bool,
    pub loops: Vec<LoopId>,
    pub names: BTreeSet<FaceName>,
    pub shell: Option<ShellId>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Shell {
    pub faces: Vec<FaceId>,
    pub solid: Option<SolidId>,
}

/// A solid: one connected piece of material. Its first `outer` shells bound it from outside, any
/// others bound voids. Each shell is a sheet: faces joined edge to edge through each coedge's
/// partner. A solid has several outer sheets where pieces touch along an edge or at a vertex they
/// share, which is the solid's own: an edge used by four faces, a vertex two fans meet at.
#[derive(Clone, Debug, PartialEq)]
pub struct Solid {
    pub shells: Vec<ShellId>,
    pub outer: usize,
}

/// What `Brep::add_loop` needs for each coedge.
#[derive(Clone, Debug, PartialEq)]
pub struct CoedgeSpec {
    pub edge: EdgeId,
    pub reversed: bool,
    pub pcurve: PCurve,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Brep {
    vertices: Vec<Vertex>,
    edges: Vec<Edge>,
    coedges: Vec<Coedge>,
    loops: Vec<Loop>,
    faces: Vec<Face>,
    shells: Vec<Shell>,
    solids: Vec<Solid>,
    memos: memo::Memos,
    arena: memo::Arena,
    /// Local tolerances above [`tol::LINEAR`], which only an import's edges and vertices carry.
    tolerances: Box<Tolerances>,
    /// Each coedge of an edge more than two faces use, with the coedge across the wedge of
    /// material it bounds. An edge two faces use pairs its two coedges without an entry.
    partners: BTreeMap<CoedgeId, CoedgeId>,
    /// Each coedge of such an edge with the coedge across the empty wedge next to its face, round
    /// the edge the other way from its partner.
    beside: BTreeMap<CoedgeId, CoedgeId>,
    /// Each edge's coedges, in the order they were added: worked out from the coedges, never
    /// encoded.
    uses: Vec<Vec<CoedgeId>>,
}

/// Each vertex and each edge with a local tolerance, with it.
pub type Tolerant = (Vec<(VertexId, f64)>, Vec<(EdgeId, f64)>);

/// The vertices and edges of imported geometry that meet only to their source's tolerance
/// (doc/design.md, "Tolerance policy"). A vertex's sphere holds the tube of every edge ending at
/// it, and two entities coincide within the sum of their tolerances.
#[derive(Clone, Debug, Default, PartialEq)]
struct Tolerances {
    vertices: BTreeMap<VertexId, f64>,
    edges: BTreeMap<EdgeId, f64>,
}

impl Brep {
    pub fn new() -> Brep {
        Brep::default()
    }

    /// What queries have worked out about the whole arena as it stands. Initialises the
    /// lightweight memo alongside it so copies of a queried solid also share later check results.
    pub(crate) fn arena(&self) -> &ArenaMemo {
        let _ = self.arena.light.get_or_init(Arc::default);
        self.arena.heavy.get_or_init(Arc::default)
    }

    /// What queries have already worked out about the whole arena, without initialising it.
    pub(crate) fn arena_if_init(&self) -> Option<&ArenaMemo> {
        self.arena.heavy.get().map(Arc::as_ref)
    }

    /// The checker's record of the flags it found the arena sound with.
    pub(crate) fn sound(&self) -> &std::sync::atomic::AtomicU64 {
        &self.arena.light.get_or_init(Arc::default).sound
    }

    /// The vertices of each multi-loop face's pole edges.
    pub(super) fn poles(&self) -> &memo::PoleMap {
        self.arena
            .light
            .get_or_init(Arc::default)
            .poles
            .get_or_init(Default::default)
    }

    /// Drops what was worked out about the whole arena: every method that adds an entity,
    /// changes one's geometry, tolerance or place in the topology, or gives a face another memo,
    /// calls it first.
    fn changed(&mut self) {
        self.arena.light.take();
        self.arena.heavy.take();
    }

    pub(crate) fn add_vertex(&mut self, point: Point3) -> VertexId {
        self.changed();
        self.vertices.push(Vertex { point });
        VertexId::at(self.vertices.len() - 1)
    }

    pub(crate) fn add_edge(
        &mut self,
        curve: Curve,
        range: (f64, f64),
        start: VertexId,
        end: VertexId,
    ) -> EdgeId {
        self.changed();
        self.edges.push(Edge {
            curve: Some(curve),
            range,
            start,
            end,
        });
        self.uses.push(Vec::new());
        EdgeId::at(self.edges.len() - 1)
    }

    /// Edge `e` given `curve` over `range` in place of its own, between the same vertices. Each of
    /// its coedges' parameter curves, which may follow the old curve's parameter, is projected
    /// from the new one instead, starting where it started.
    pub(crate) fn recurve_edge(&mut self, e: EdgeId, curve: Curve, range: (f64, f64)) {
        let uses = self.edge_uses(e).to_vec();
        let seeds: Vec<(CoedgeId, Vec2)> = uses
            .iter()
            .map(|&c| {
                let co = &self.coedges[c.index()];
                let (t0, t1) = self.edges[e.index()].range;
                let t = if co.reversed { t1 } else { t0 };
                (c, self.coedge_uvs(c, &[t])[0])
            })
            .collect();
        self.changed();
        self.edges[e.index()].curve = Some(curve);
        self.edges[e.index()].range = range;
        for (c, seed) in seeds {
            self.coedges[c.index()].pcurve = PCurve::Projected { seed };
            let f = self.coedge_face(c);
            self.memos.0[f.index()] = Arc::default();
        }
    }

    /// Degenerate edge `e`, a pole, given `range` in place of its own: the stretch of the pole's
    /// line its face still takes where a blend's contacts come to the pole on either side.
    pub(crate) fn retrim_pole(&mut self, e: EdgeId, range: (f64, f64)) {
        debug_assert!(self.edges[e.index()].curve.is_none());
        let uses = self.edge_uses(e).to_vec();
        self.changed();
        self.edges[e.index()].range = range;
        for c in uses {
            let f = self.coedge_face(c);
            self.memos.0[f.index()] = Arc::default();
        }
    }

    /// The `u` at which coedge `c` reaches the pole at its end (`at_end`) or leaves the one at its
    /// start: the limit of its image's `u` there, which a pole's point does not fix
    /// ([`pcurve::project_on`]). `None` for a coedge without a curve.
    pub(crate) fn pole_longitude(&self, c: CoedgeId, at_end: bool) -> Option<f64> {
        let co = self.coedge(c);
        let curve = self.edge(co.edge).curve.as_ref()?;
        let (t0, t1) = self.edge(co.edge).range;
        let (s, e) = if co.reversed { (t1, t0) } else { (t0, t1) };
        let (t, other) = if at_end { (e, s) } else { (s, e) };
        let hint = self.coedge_uvs(c, &[t])[0];
        let surface = &self.face(self.coedge_face(c)).surface;
        Some(pcurve::project_on(surface, curve, t, other, hint).x)
    }

    pub(crate) fn add_degenerate_edge(&mut self, vertex: VertexId, range: (f64, f64)) -> EdgeId {
        self.changed();
        self.edges.push(Edge {
            curve: None,
            range,
            start: vertex,
            end: vertex,
        });
        self.uses.push(Vec::new());
        EdgeId::at(self.edges.len() - 1)
    }

    pub(crate) fn add_face(
        &mut self,
        surface: Surface,
        reversed: bool,
        names: impl IntoIterator<Item = FaceName>,
    ) -> FaceId {
        self.changed();
        self.faces.push(Face {
            surface,
            reversed,
            loops: Vec::new(),
            names: names.into_iter().collect(),
            shell: None,
        });
        self.memos.0.push(Arc::default());
        FaceId::at(self.faces.len() - 1)
    }

    pub(crate) fn add_loop(&mut self, face: FaceId, coedges: Vec<CoedgeSpec>) -> LoopId {
        self.changed();
        let lp = LoopId::at(self.loops.len());
        let mut ids = Vec::with_capacity(coedges.len());
        for c in coedges {
            let edge = c.edge;
            self.coedges.push(Coedge {
                edge,
                reversed: c.reversed,
                pcurve: c.pcurve,
                lp,
            });
            let id = CoedgeId::at(self.coedges.len() - 1);
            self.uses[edge.index()].push(id);
            ids.push(id);
        }
        self.loops.push(Loop { coedges: ids, face });
        self.faces[face.index()].loops.push(lp);
        self.memos.0[face.index()] = Arc::default();
        lp
    }

    pub(crate) fn add_shell(&mut self, faces: Vec<FaceId>) -> ShellId {
        self.changed();
        let id = ShellId::at(self.shells.len());
        for &f in &faces {
            self.faces[f.index()].shell = Some(id);
        }
        self.shells.push(Shell { faces, solid: None });
        id
    }

    /// A solid of one outer shell, the first, and voids.
    pub(crate) fn add_solid(&mut self, shells: Vec<ShellId>) -> SolidId {
        self.add_solid_of(shells, 1)
    }

    /// A solid whose first `outer` shells bound it from outside and the rest voids.
    pub(crate) fn add_solid_of(&mut self, shells: Vec<ShellId>, outer: usize) -> SolidId {
        self.changed();
        let id = SolidId::at(self.solids.len());
        for &s in &shells {
            self.shells[s.index()].solid = Some(id);
        }
        self.solids.push(Solid { shells, outer });
        id
    }

    /// Pairs coedges `a` and `b` of one edge across the wedge of material between their faces: for
    /// an edge more than two faces use.
    pub fn pair(&mut self, a: CoedgeId, b: CoedgeId) {
        self.changed();
        self.partners.insert(a, b);
        self.partners.insert(b, a);
    }

    /// Sets coedges `a` and `b` of one edge either side of an empty wedge between their faces: for
    /// an edge more than two faces use.
    pub(crate) fn set_beside(&mut self, a: CoedgeId, b: CoedgeId) {
        self.changed();
        self.beside.insert(a, b);
        self.beside.insert(b, a);
    }

    /// The coedge across the empty wedge next to coedge `c`'s face at its edge: on an edge two
    /// faces use, its partner, the two faces bounding the empty space outside them both; on one
    /// more use, the neighbour the other way round from its partner.
    pub fn beside(&self, c: CoedgeId) -> Option<CoedgeId> {
        let us = &self.uses[self.coedges[c.index()].edge.index()];
        match us.len() {
            2 => us.iter().copied().find(|&o| o != c),
            n if n > 2 => self.beside.get(&c).copied(),
            _ => None,
        }
    }

    /// The coedges using edge `e`.
    pub fn edge_uses(&self, e: EdgeId) -> &[CoedgeId] {
        &self.uses[e.index()]
    }

    /// The coedge across the wedge of material coedge `c`'s face bounds at its edge: the edge's
    /// other use where two faces use it, the paired one where more do. `None` on a pole, and on an
    /// edge of more uses left unpaired.
    pub fn partner(&self, c: CoedgeId) -> Option<CoedgeId> {
        let us = &self.uses[self.coedges[c.index()].edge.index()];
        match us.len() {
            2 => us.iter().copied().find(|&o| o != c),
            n if n > 2 => self.partners.get(&c).copied(),
            _ => None,
        }
    }

    /// The edges more than two faces use: where pieces of a solid touch.
    pub fn radial_edges(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.edge_ids().filter(|&e| self.uses[e.index()].len() > 2)
    }

    /// Pairs the coedges of every edge more than two faces use that are not paired yet, from the
    /// faces' geometry round it: for an arena built from another one's faces.
    pub(crate) fn pair_radial(&mut self) {
        self.changed();
        let edges: Vec<EdgeId> = self.radial_edges().collect();
        for e in edges {
            let us = self.uses[e.index()].clone();
            if us.iter().all(|c| self.partners.contains_key(c)) {
                continue;
            }
            let edge = &self.edges[e.index()];
            let Some(curve) = &edge.curve else { continue };
            let (m, d) = curve.d1(0.5 * (edge.range.0 + edge.range.1));
            let Some(t) = d.unit() else { continue };
            let len = crate::topo::radial::length(curve, edge.range);
            let tm = 0.5 * (edge.range.0 + edge.range.1);
            let sides: Vec<radial::Side> = us
                .iter()
                .map(|&c| {
                    let face = &self.faces[self.coedge_face(c).index()];
                    radial::Side {
                        surface: &face.surface,
                        reversed: face.reversed,
                        travel: if self.coedges[c.index()].reversed {
                            -t
                        } else {
                            t
                        },
                        uv: self.coedge_uvs(c, &[tm])[0],
                    }
                })
                .collect();
            let Some((pairs, beside)) = radial::round(m, t, len, &sides) else {
                continue;
            };
            for (i, j) in pairs {
                self.pair(us[i], us[j]);
            }
            for (i, j) in beside {
                self.set_beside(us[i], us[j]);
            }
        }
    }

    /// Every edge's coedges, worked out again from the coedges.
    pub(crate) fn index_uses(&mut self) {
        self.uses = vec![Vec::new(); self.edges.len()];
        for (i, c) in self.coedges.iter().enumerate() {
            self.uses[c.edge.index()].push(CoedgeId::at(i));
        }
    }

    pub fn vertex(&self, id: VertexId) -> &Vertex {
        &self.vertices[id.index()]
    }

    pub fn edge(&self, id: EdgeId) -> &Edge {
        &self.edges[id.index()]
    }

    pub fn coedge(&self, id: CoedgeId) -> &Coedge {
        &self.coedges[id.index()]
    }

    pub fn lp(&self, id: LoopId) -> &Loop {
        &self.loops[id.index()]
    }

    /// Whether loop `id` is a single point inside its face: one coedge of a degenerate edge, where
    /// the solid touches itself there or another piece of it touches the face.
    pub fn is_vertex_loop(&self, id: LoopId) -> bool {
        let cs = &self.lp(id).coedges;
        cs.len() == 1 && self.edge(self.coedge(cs[0]).edge).is_degenerate()
    }

    pub fn face(&self, id: FaceId) -> &Face {
        &self.faces[id.index()]
    }

    pub(crate) fn face_mut(&mut self, id: FaceId) -> &mut Face {
        self.changed();
        self.memos.0[id.index()] = Arc::default();
        &mut self.faces[id.index()]
    }

    /// Gives coedge `c` a new pcurve, dropping what was worked out about its face.
    pub(crate) fn set_pcurve(&mut self, c: CoedgeId, pcurve: PCurve) {
        let f = self.coedge_face(c);
        self.changed();
        self.memos.0[f.index()] = Arc::default();
        self.coedges[c.index()].pcurve = pcurve;
    }

    /// Replaces every name of every face by what `names_for` gives for it: no names to drop it,
    /// itself to keep it. Nothing else about the solid changes.
    pub fn rename_faces<I>(&mut self, mut names_for: impl FnMut(&FaceName) -> I)
    where
        I: IntoIterator<Item = FaceName>,
    {
        for face in &mut self.faces {
            face.names = face.names.iter().flat_map(&mut names_for).collect();
        }
    }

    /// Replaces face `id`'s names by `names`. Nothing else about the arena changes.
    pub fn set_face_names(&mut self, id: FaceId, names: BTreeSet<FaceName>) {
        self.faces[id.index()].names = names;
    }

    pub(crate) fn memo(&self, id: FaceId) -> &FaceMemo {
        &self.memos.0[id.index()]
    }

    /// Face `id`'s memo as the arena holds it, for what keeps a weak hold on it.
    pub(crate) fn held_memo(&self, id: FaceId) -> &Arc<FaceMemo> {
        &self.memos.0[id.index()]
    }

    pub(crate) fn shared_memo(&self, id: FaceId) -> Arc<FaceMemo> {
        #[cfg(debug_assertions)]
        self.memo(id).layout.get_or_init(|| self.layout(id));
        self.memos.0[id.index()].clone()
    }

    /// Gives face `id` the memo of a face with exactly its geometry, its loops and coedges in the
    /// same order on edges of the same ranges: the memo keeps some of what it holds by a
    /// coedge's place, and an edge's parameters with it.
    pub(crate) fn share_memo(&mut self, id: FaceId, memo: Arc<FaceMemo>) {
        // What is kept about the arena was kept with its faces' memos as they were.
        self.changed();
        self.memos.0[id.index()] = memo;
        #[cfg(debug_assertions)]
        if let Some(was) = self.memo(id).layout.get() {
            debug_assert!(
                *was == self.layout(id),
                "face {} takes the memo of a face laid out another way",
                id.index()
            );
        }
    }

    #[cfg(debug_assertions)]
    fn layout(&self, id: FaceId) -> Vec<Vec<(u64, u64, bool)>> {
        let of = |&c: &CoedgeId| {
            let co = self.coedge(c);
            let (t0, t1) = self.edge(co.edge).range;
            (t0.to_bits(), t1.to_bits(), co.reversed)
        };
        let coedges = |&lp: &LoopId| self.lp(lp).coedges.iter().map(of).collect();
        self.face(id).loops.iter().map(coedges).collect()
    }

    pub fn shell(&self, id: ShellId) -> &Shell {
        &self.shells[id.index()]
    }

    pub fn solid(&self, id: SolidId) -> &Solid {
        &self.solids[id.index()]
    }

    pub fn vertex_ids(&self) -> impl Iterator<Item = VertexId> + use<> {
        (0..self.vertices.len()).map(VertexId::at)
    }

    pub fn edge_ids(&self) -> impl Iterator<Item = EdgeId> + use<> {
        (0..self.edges.len()).map(EdgeId::at)
    }

    pub fn coedge_ids(&self) -> impl Iterator<Item = CoedgeId> + use<> {
        (0..self.coedges.len()).map(CoedgeId::at)
    }

    pub fn loop_ids(&self) -> impl Iterator<Item = LoopId> + use<> {
        (0..self.loops.len()).map(LoopId::at)
    }

    pub fn face_ids(&self) -> impl Iterator<Item = FaceId> + use<> {
        (0..self.faces.len()).map(FaceId::at)
    }

    pub fn shell_ids(&self) -> impl Iterator<Item = ShellId> + use<> {
        (0..self.shells.len()).map(ShellId::at)
    }

    pub fn solid_ids(&self) -> impl Iterator<Item = SolidId> + use<> {
        (0..self.solids.len()).map(SolidId::at)
    }

    /// The radius within which vertex `v` is its point: [`tol::LINEAR`] unless it was imported
    /// with a local tolerance.
    pub fn vertex_tolerance(&self, v: VertexId) -> f64 {
        self.tolerances
            .vertices
            .get(&v)
            .copied()
            .unwrap_or(tol::LINEAR)
    }

    /// The radius of the tube round edge `e`'s curve within which its faces' surfaces pass.
    pub fn edge_tolerance(&self, e: EdgeId) -> f64 {
        self.tolerances
            .edges
            .get(&e)
            .copied()
            .unwrap_or(tol::LINEAR)
    }

    /// Gives an imported vertex a tolerance; a value at or below [`tol::LINEAR`] clears it.
    pub(crate) fn set_vertex_tolerance(&mut self, v: VertexId, t: f64) {
        self.changed();
        let old = self.vertex_tolerance(v);
        if t > tol::LINEAR {
            self.tolerances.vertices.insert(v, t);
        } else {
            self.tolerances.vertices.remove(&v);
        }
        if self.vertex_tolerance(v) != old {
            self.forget_faces_of(|b, e| b.edge(e).start == v || b.edge(e).end == v);
        }
    }

    /// Gives an imported edge a tolerance; a value at or below [`tol::LINEAR`] clears it.
    pub(crate) fn set_edge_tolerance(&mut self, e: EdgeId, t: f64) {
        self.changed();
        let old = self.edge_tolerance(e);
        if t > tol::LINEAR {
            self.tolerances.edges.insert(e, t);
        } else {
            self.tolerances.edges.remove(&e);
        }
        if self.edge_tolerance(e) != old {
            self.forget_faces_of(|_, x| x == e);
        }
    }

    /// Drops what has been worked out about the faces with an edge `uses` picks: a tolerance
    /// changes whether their geometry is sound.
    fn forget_faces_of(&mut self, uses: impl Fn(&Brep, EdgeId) -> bool) {
        let faces: Vec<FaceId> = self
            .coedges
            .iter()
            .filter(|c| uses(self, c.edge))
            .map(|c| self.loops[c.lp.index()].face)
            .collect();
        for f in faces {
            self.memos.0[f.index()] = Arc::default();
        }
    }

    /// The vertices and edges with a tolerance above [`tol::LINEAR`], each with it.
    pub fn tolerant(&self) -> Tolerant {
        (
            self.tolerances
                .vertices
                .iter()
                .map(|(&v, &t)| (v, t))
                .collect(),
            self.tolerances
                .edges
                .iter()
                .map(|(&e, &t)| (e, t))
                .collect(),
        )
    }

    /// Whether any vertex or edge carries a tolerance above [`tol::LINEAR`].
    pub fn has_tolerances(&self) -> bool {
        !self.tolerances.vertices.is_empty() || !self.tolerances.edges.is_empty()
    }

    pub fn face_count(&self) -> usize {
        self.faces.len()
    }

    /// The faces of a solid, over all its shells.
    pub fn solid_faces(&self, s: SolidId) -> Vec<FaceId> {
        self.solid(s)
            .shells
            .iter()
            .flat_map(|&sh| self.shell(sh).faces.iter().copied())
            .collect()
    }

    /// The vertex a coedge starts at, in its own direction.
    pub fn coedge_start(&self, c: CoedgeId) -> VertexId {
        let co = self.coedge(c);
        let e = self.edge(co.edge);
        if co.reversed { e.end } else { e.start }
    }

    pub fn coedge_end(&self, c: CoedgeId) -> VertexId {
        let co = self.coedge(c);
        let e = self.edge(co.edge);
        if co.reversed { e.start } else { e.end }
    }

    pub fn coedge_face(&self, c: CoedgeId) -> FaceId {
        self.lp(self.coedge(c).lp).face
    }

    /// The coedge's parameter-plane points at edge parameters `ts`, given in the coedge's own
    /// direction (descending when it is reversed).
    ///
    /// A projected coedge's answer is kept in its face's memo with the bytes of everything it is
    /// worked out from, [`Brep::uv_key`], and the bits of `ts`, and given again only where both
    /// are the same: the same inputs give the same answer.
    pub fn coedge_uvs(&self, c: CoedgeId, ts: &[f64]) -> Vec<Vec2> {
        let key = match self.coedge(c).pcurve {
            PCurve::Projected { .. } => self.uv_key(c),
            _ => None,
        };
        let Some(key) = key else {
            return self.coedge_uvs_anew(c, ts, None);
        };
        let f = self.coedge_face(c);
        let bits: Box<[u64]> = ts.iter().map(|t| t.to_bits()).collect();
        let kept = &self.memo(f).uvs;
        let found = kept.lock().ok().and_then(|k| {
            let x = &k.coedges[k.position(&key)?];
            Some(x.answers.iter().find(|a| a.0 == bits)?.1.to_vec())
        });
        if let Some(uvs) = found {
            // In tests every kept answer is held to the one worked out again.
            #[cfg(test)]
            {
                let anew = self.coedge_uvs_anew(c, ts, None);
                let same = anew.len() == uvs.len()
                    && anew.iter().zip(&uvs).all(|(p, q)| {
                        (p.x.to_bits(), p.y.to_bits()) == (q.x.to_bits(), q.y.to_bits())
                    });
                assert!(same, "coedge {} kept {uvs:?}, anew {anew:?}", c.index());
            }
            return uvs;
        }
        let uvs = self.coedge_uvs_anew(c, ts, Some((f, &key)));
        if let Ok(mut k) = kept.lock()
            && let Some(i) = {
                if k.by_coedges == 0 {
                    let face = self.face(f);
                    let n: usize = face.loops.iter().map(|&l| self.lp(l).coedges.len()).sum();
                    k.by_coedges = memo::KeptUvs::PER_COEDGE * n;
                }
                entry(&mut k, &key)
            }
            && k.held + memo::KeptUvs::PER_PARAMETER * ts.len() <= k.room()
        {
            k.held += memo::KeptUvs::PER_PARAMETER * ts.len();
            k.coedges[i]
                .answers
                .push((bits, uvs.clone().into_boxed_slice()));
        }
        uvs
    }

    /// [`Brep::coedge_uvs`] worked out. With `kept`, the coedge's face and [`Brep::uv_key`], how
    /// finely a run is followed is kept in the face's memo.
    fn coedge_uvs_anew(&self, c: CoedgeId, ts: &[f64], kept: Option<(FaceId, &[u8])>) -> Vec<Vec2> {
        let co = self.coedge(c);
        let surface = &self.face(self.coedge_face(c)).surface;
        let periodic = surface.u_period().is_some() || surface.v_period().is_some();
        if !periodic || ts.len() < 2 || !matches!(co.pcurve, PCurve::Projected { .. }) {
            return self.coedge_uvs_at(c, ts);
        }
        // An edge winding round its surface several times (a thread's helix) can turn more than
        // a period between the points asked for, and continuation then reads a turn as none. A
        // turn is at least the surface's circumference, so steps an eighth of that along the
        // curve can never skip one; finer samples cannot tell, as their remainders alias alike.
        let (Some(curve), PCurve::Projected { seed }) = (&self.edge(co.edge).curve, &co.pcurve)
        else {
            return self.coedge_uvs_at(c, ts);
        };
        let (t0, t1) = (ts[0], ts[ts.len() - 1]);
        let ends = (t0.to_bits(), t1.to_bits());
        // Where this coedge's scan of this run is kept: its entry, and the scan's place in it.
        let find = |k: &memo::KeptUvs| {
            let key = kept?.1;
            let i = k.position(key)?;
            Some((i, k.coedges[i].scans.iter().position(|s| s.ends == ends)))
        };
        let store = kept.map(|(f, _)| &self.memo(f).uvs);
        let known = store.and_then(|m| {
            let k = m.lock().ok()?;
            match find(&k)? {
                (i, Some(j)) => Some(k.coedges[i].scans[j]),
                _ => None,
            }
        });
        // In tests every kept scan is held to the one worked out again.
        #[cfg(test)]
        if let Some(s) = known {
            assert_eq!(s.steps, length_steps(surface, curve, *seed, (t0, t1)));
            if let Some(n) = s.needed {
                assert_eq!(n.to_bits(), turn_steps(surface, curve, (t0, t1)).to_bits());
            }
        }
        let steps = match known {
            Some(s) => s.steps,
            None => {
                let steps = length_steps(surface, curve, *seed, (t0, t1));
                if let (Some(m), Some((_, key))) = (store, kept)
                    && let Ok(mut k) = m.lock()
                    && let Some(i) = entry(&mut k, key)
                    && !k.coedges[i].scans.iter().any(|s| s.ends == ends)
                {
                    k.coedges[i].scans.push(memo::KeptScan {
                        ends,
                        steps,
                        needed: None,
                    });
                }
                steps
            }
        };
        // That counts the turns a curve of this length could make. Where it asks for steps, how
        // fast the curve does turn says how many it needs: an edge along a cylinder's axis turns
        // not at all, however thin the cylinder, and one a tolerance thick would otherwise take
        // millions.
        let steps = if steps >= ts.len() - 1 {
            let needed = match known.and_then(|s| s.needed) {
                Some(n) => n,
                None => {
                    let needed = turn_steps(surface, curve, (t0, t1));
                    if let Some(m) = store
                        && let Ok(mut k) = m.lock()
                        && let Some((i, Some(j))) = find(&k)
                    {
                        k.coedges[i].scans[j].needed = Some(needed);
                    }
                    needed
                }
            };
            if needed.is_finite() {
                steps.min(needed as usize)
            } else {
                steps
            }
        } else {
            steps
        };
        let per = (steps / (ts.len() - 1) + 1).min(4096);
        if per <= 1 {
            return self.coedge_uvs_at(c, ts);
        }
        let mut dense = Vec::with_capacity((ts.len() - 1) * per + 1);
        for w in ts.windows(2) {
            for k in 0..per {
                dense.push(w[0] + (w[1] - w[0]) * k as f64 / per as f64);
            }
        }
        dense.push(t1);
        let uvs = self.coedge_uvs_at(c, &dense);
        (0..ts.len()).map(|i| uvs[i * per]).collect()
    }

    /// Loop `lp`'s projected coedges each moved by whole periods to start where the coedge before
    /// it ends, going round from a coedge whose pcurve is exact where there is one. A seed placed
    /// by nearness to a hint comes out a turn away where the hint lies half a turn off, as a
    /// point just past a pole does from one just short of it.
    pub(crate) fn continue_loop(&mut self, lp: LoopId) {
        let face = self.lp(lp).face;
        let surface = &self.face(face).surface;
        let periods = [surface.u_period(), surface.v_period()];
        if periods == [None, None] {
            return;
        }
        let cs = self.lp(lp).coedges.clone();
        let n = cs.len();
        let projected = |c: CoedgeId| matches!(self.coedge(c).pcurve, PCurve::Projected { .. });
        let first = cs.iter().position(|&c| !projected(c)).unwrap_or(0);
        let ends = |c: CoedgeId| {
            let co = self.coedge(c);
            let (t0, t1) = self.edge(co.edge).range;
            let uvs = self.coedge_uvs(c, &if co.reversed { [t1, t0] } else { [t0, t1] });
            (uvs[0], uvs[1])
        };
        let mut moves: Vec<(CoedgeId, Vec2)> = Vec::new();
        let mut at = ends(cs[first]).1;
        for k in 1..n {
            let c = cs[(first + k) % n];
            let (start, end) = ends(c);
            if !projected(c) {
                at = end;
                continue;
            }
            let turn = |from: f64, to: f64, period: Option<f64>| match period {
                Some(p) => ((to - from) / p).round() * p,
                None => 0.0,
            };
            let by = Vec2::new(
                turn(start.x, at.x, periods[0]),
                turn(start.y, at.y, periods[1]),
            );
            if by != Vec2::ZERO {
                moves.push((c, by));
            }
            at = end + by;
        }
        if moves.is_empty() {
            return;
        }
        self.changed();
        self.memos.0[face.index()] = Arc::default();
        for (c, by) in moves {
            if let PCurve::Projected { seed } = &mut self.coedges[c.index()].pcurve {
                *seed = *seed + by;
            }
        }
    }

    /// Loop `lp` of a spline face, each projected coedge whose image leaves its curve, by more
    /// than its edge's tolerance, started instead where the coedge before it ends, where its
    /// image from there keeps to the curve: going round from a coedge whose own does. Where a
    /// spline's map nearly drops rank, or the surface passes through itself, a curve's start has
    /// feet far apart in the parameter plane, each within the tolerance, and the one a coedge
    /// runs on from is the one the loop reaches it by. A spline closed in a parameter is left as
    /// it is.
    pub(crate) fn rejoin_loop(&mut self, lp: LoopId) {
        let face = self.lp(lp).face;
        let surface = &self.face(face).surface;
        // On a spline closed in a parameter a seed also says which turn its coedge runs on,
        // which [`Brep::continue_loop`] settles.
        if !matches!(surface, Surface::Nurbs(_))
            || surface.u_period().is_some()
            || surface.v_period().is_some()
        {
            return;
        }
        let cs = self.lp(lp).coedges.clone();
        let n = cs.len();
        const STEPS: usize = 16;
        // A coedge's image at `STEPS` steps, and how far the surface there leaves its curve
        // beyond its edge's tolerance: nothing, for a coedge that is not projected.
        let image = |b: &Brep, c: CoedgeId| {
            let co = b.coedge(c);
            let edge = b.edge(co.edge);
            let (t0, t1) = edge.range;
            let (a, z) = if co.reversed { (t1, t0) } else { (t0, t1) };
            let ts: Vec<f64> = (0..=STEPS)
                .map(|k| match k {
                    STEPS => z,
                    _ => a + (z - a) * k as f64 / STEPS as f64,
                })
                .collect();
            let uvs = b.coedge_uvs(c, &ts);
            let past = match (&co.pcurve, &edge.curve) {
                (PCurve::Projected { .. }, Some(curve)) => {
                    let held = b.edge_tolerance(co.edge).max(tol::LINEAR);
                    let surface = &b.face(face).surface;
                    ts.iter()
                        .zip(&uvs)
                        .map(|(&t, uv)| surface.eval(uv.x, uv.y).dist(curve.eval(t)) - held)
                        .fold(0.0, f64::max)
                }
                _ => 0.0,
            };
            (uvs[STEPS], past)
        };
        let images: Vec<(Vec2, f64)> = cs.iter().map(|&c| image(self, c)).collect();
        if images.iter().all(|i| i.1 <= 0.0) {
            return;
        }
        let Some(first) = (0..n).find(|&k| images[k].1 <= 0.0) else {
            return;
        };
        let mut end = images[first].0;
        for j in 1..n {
            let k = (first + j) % n;
            let c = cs[k];
            if images[k].1 <= 0.0 {
                end = images[k].0;
                continue;
            }
            let kept = self.coedges[c.index()].pcurve.clone();
            self.changed();
            self.memos.0[face.index()] = Arc::default();
            self.coedges[c.index()].pcurve = PCurve::Projected { seed: end };
            let (to, past) = image(self, c);
            if past <= 0.0 {
                end = to;
            } else {
                self.memos.0[face.index()] = Arc::default();
                self.coedges[c.index()].pcurve = kept;
                end = images[k].0;
            }
        }
    }

    /// [`Brep::coedge_uvs`] continued from each point asked for to the next.
    fn coedge_uvs_at(&self, c: CoedgeId, ts: &[f64]) -> Vec<Vec2> {
        self.coedge_uvs_along(c, ts, true)
    }

    /// [`Brep::coedge_uvs_at`], with `flat` a point inside the edge of a plane whose frame's axes
    /// are longer than the tolerance projected straight onto it. Followed from the point before
    /// it, such a point is [`pcurve::project_past`] of the curve's point: that is
    /// `Surface::project_near`, which on a plane is `Surface::project` moved toward the hint, and
    /// moves nothing, as a plane has no period and its `u` is the hint's only where its `x` is no
    /// longer than the tolerance; and it keeps that, as its `v` derivative, `y`, is longer than the
    /// tolerance too. [`pcurve::follow`] keeps it, as no periodic parameter turns, and
    /// [`pcurve::lift_onto`] leaves it, as a plane has no axis. So `flat` gives the same points.
    fn coedge_uvs_along(&self, c: CoedgeId, ts: &[f64], flat: bool) -> Vec<Vec2> {
        let co = self.coedge(c);
        let edge = self.edge(co.edge);
        match &co.pcurve {
            PCurve::Affine { origin, dir } => ts.iter().map(|&t| *origin + *dir * t).collect(),
            PCurve::Spline { uv } => ts.iter().map(|&t| pcurve::spline_uv(uv, t)).collect(),
            PCurve::Projected { seed } => {
                let f = self.coedge_face(c);
                let surface = &self.face(f).surface;
                let flat = flat
                    && matches!(surface, Surface::Plane(p)
                        if p.frame.x.norm() > tol::LINEAR && p.frame.y.norm() > tol::LINEAR);
                let past_pole = |at: Vec2| self.past_pole(f, at);
                let mut hint = *seed;
                let mut out = Vec::with_capacity(ts.len());
                // Whether the foot before lay within the linear tolerance of its point. The seed's
                // is not weighed: a walk has a track to lose only once it has a foot on the curve.
                let mut on_track = false;
                for (i, &t) in ts.iter().enumerate() {
                    let beside = if i == 0 { ts.get(1) } else { ts.get(i - 1) };
                    let inside = t > edge.range.0 && t < edge.range.1;
                    if flat
                        && inside
                        && i > 0
                        && let Some(curve) = &edge.curve
                    {
                        let uv = surface.project(curve.eval(t));
                        hint = uv;
                        out.push(uv);
                        continue;
                    }
                    let uv = match (&edge.curve, beside) {
                        (Some(curve), Some(&b)) if inside && i > 0 => {
                            pcurve::follow(surface, curve, (b, t), hint, &past_pole)
                        }
                        (Some(curve), Some(&b)) => {
                            // An end reached from a point before it is reached along the curve,
                            // which may pass a pole on the way, up to just short of it, where the
                            // curve may meet a pole itself.
                            let hint = if i > 0 && b != t {
                                let short = b + (t - b) * (1.0 - 1.0 / 1048576.0);
                                pcurve::follow(surface, curve, (b, short), hint, &past_pole)
                            } else {
                                hint
                            };
                            let uv = pcurve::project_on(surface, curve, t, b, hint);
                            let p = curve.eval(t);
                            // Where the coedge beside has no exact image of the vertex, the seed
                            // is the one the coedge was given there, at its start, where the
                            // coedge before ends too. Beside a point where the surface's map
                            // drops rank, as at the corner where a swing's contact turns back
                            // along its edge, a point a fraction of a tolerance off has its foot
                            // as far as the root of that away, and the two images would leave the
                            // loop open in the parameter plane: the seed is kept there, where it
                            // lies on the point. Elsewhere the foot is nearer, and is taken; so
                            // is a foot on a pole, where one parameter stands still along the
                            // line and the foot's is the limit the curve comes to it by.
                            let on_pole = || {
                                let (_, su, sv) = surface.d1(uv.x, uv.y);
                                let (a, b) = (su.norm(), sv.norm());
                                a <= 1e-9 * b || b <= 1e-9 * a
                            };
                            let seeded = (i == 0
                                && surface.eval(seed.x, seed.y).dist(p) <= tol::LINEAR
                                && crate::check::parameter_gap(surface, *seed, uv)
                                    > crate::check::LOOP_GAP
                                && !on_pole())
                            .then_some(*seed);
                            self.exact_beside(c, i == 0, p, uv).or(seeded).unwrap_or(uv)
                        }
                        (Some(curve), None) => surface.project_near(curve.eval(t), hint),
                        (None, _) => surface.project_near(self.vertex(edge.start).point, hint),
                    };
                    // On a spline a walk can be held to a side of the domain, or settle on a ridge,
                    // where the surface's map nearly drops rank and passes near the curve at feet
                    // far apart along its kernel, and slide on there while the curve runs on just
                    // inside. A foot past the linear tolerance is weighed against the nearest point
                    // the global search certifies, and the walk goes on from that one where it is
                    // nearer by half: a curve on the surface lies on its own track there. Only a
                    // walk leaving the tolerance is searched, where it loses its track: a curve
                    // that runs off its surface by more is searched once on its way off, not at
                    // every point.
                    //
                    // The track it lost it had left earlier, at a point the two tracks share, as
                    // the corner of the domain a curve starts from, and rode the other within the
                    // tolerance since. Left so, the image leaps from one to the other in the
                    // parameter plane, and a loop with a leap in it bounds another region. So the
                    // curve's own track is walked back from the foot found, and its feet replace
                    // the ones before for as long as they lie on the curve and until the two
                    // tracks meet: the image is then one curve.
                    let uv = match (&edge.curve, surface) {
                        (Some(curve), Surface::Nurbs(_)) => {
                            let p = curve.eval(t);
                            let off = surface.eval(uv.x, uv.y).dist(p);
                            // A foot within the edge's own tolerance is on the edge.
                            let held = self.edge_tolerance(co.edge).max(tol::LINEAR);
                            let walked = (uv, off);
                            let (mut uv, mut off, found) = if off > held && on_track {
                                let near = surface.project(p);
                                let d = surface.eval(near.x, near.y).dist(p);
                                if d < 0.5 * off {
                                    (near, d, true)
                                } else {
                                    (uv, off, false)
                                }
                            } else {
                                (uv, off, false)
                            };
                            if found && off <= tol::LINEAR {
                                let before = out.clone();
                                let (mut back, mut whole) = (uv, true);
                                for k in (1..i).rev() {
                                    let step = (ts[k + 1], ts[k]);
                                    let foot =
                                        pcurve::follow(surface, curve, step, back, &past_pole);
                                    let q = curve.eval(ts[k]);
                                    let met = foot.dist(out[k]) <= 1e-12 * (1.0 + foot.norm());
                                    if met || surface.eval(foot.x, foot.y).dist(q) > tol::LINEAR {
                                        whole = false;
                                        break;
                                    }
                                    out[k] = foot;
                                    back = foot;
                                }
                                // Walked back the whole way, the track must be the one the
                                // coedge starts on: its first foot the coedge's, as the surface
                                // carries the step between them. Where a spline passes through itself the
                                // curve has an image on each sheet, the other's as near or
                                // nearer, and the coedge keeps the one it started on.
                                if whole && i > 0 {
                                    let first = pcurve::follow(
                                        surface,
                                        curve,
                                        (ts[1], ts[0]),
                                        back,
                                        &past_pole,
                                    );
                                    let apart = crate::check::carried(surface, first, out[0]);
                                    if apart > 10.0 * tol::LINEAR + 2.0 * (held - tol::LINEAR) {
                                        out = before;
                                        (uv, off) = walked;
                                    }
                                }
                            }
                            on_track = off <= held;
                            uv
                        }
                        _ => uv,
                    };
                    // Continuation reads a step that turns the angle about the surface's axis by
                    // over three quarters of a period, as one beside a pole can, as a short turn
                    // back. The angle is followed exactly from the point before where it can be,
                    // and the step's image moved by the whole periods it lost.
                    let uv = match (&edge.curve, i.checked_sub(1)) {
                        (Some(curve), Some(k)) => {
                            pcurve::lift_onto_or_keep(surface, curve, (ts[k], out[k]), t, uv)
                        }
                        _ => uv,
                    };
                    hint = uv;
                    out.push(uv);
                }
                if let (Some(curve), Surface::Nurbs(n)) = (&edge.curve, surface)
                    && ts.len() >= 3
                    && n.u_period().is_none()
                    && n.v_period().is_none()
                {
                    pcurve::leave_fold(surface, curve, ts, &mut out, self.edge_tolerance(co.edge));
                }
                out
            }
        }
    }

    /// Puts a point into a walk of [`Brep::coedge_uvs`] along coedge `c`: from two points next to
    /// each other in it, in the coedge's own direction, and an edge parameter between theirs, the
    /// point a walk through all three gives there. It gives none where that walk would leave the
    /// edge by more than its tolerance, where it looks for the track it lost, or would not come
    /// to the second point as the first walk did. `None` where a walk is more than its steps: on a
    /// surface with a period, where a step may skip a turn, and where its first point, `start`,
    /// lies on a fold, which it goes back to.
    pub(crate) fn uv_between(
        &self,
        c: CoedgeId,
        start: Vec2,
    ) -> Option<impl Fn([pcurve::UvAt; 2], f64) -> Option<Vec2> + '_> {
        let co = self.coedge(c);
        let surface = &self.face(self.coedge_face(c)).surface;
        let curve = self.edge(co.edge).curve.as_ref()?;
        if !matches!(co.pcurve, PCurve::Projected { .. })
            || surface.u_period().is_some()
            || surface.v_period().is_some()
            || !pcurve::off_fold(surface, start)
        {
            return None;
        }
        let held = self.edge_tolerance(co.edge).max(tol::LINEAR);
        let follow = |ts, uv| pcurve::follow(surface, curve, ts, uv, &|_| 0.0);
        Some(move |[(t0, from), (t1, to)]: [pcurve::UvAt; 2], t: f64| {
            let uv = follow((t0, t), from);
            let on = |t, uv: Vec2| surface.eval(uv.x, uv.y).dist(curve.eval(t)) <= held;
            // Two walks settle on one point of the surface, but where its rates nearly run together
            // their parameters there differ by up to about 1e-10.
            let met = |foot: Vec2| foot.dist(to) <= 1e-9 * (1.0 + to.norm());
            (on(t, uv) && on(t1, to) && met(follow((t, t1), uv))).then_some(uv)
        })
    }

    /// Which way `u` turns, by half a period, where a coedge of face `f` passes through the pole of
    /// its sphere or surface of revolution that the parameters `at` lie beside; 0 on other
    /// surfaces. The face's loops, running with it on their left, cover the pole's line in the
    /// parameter plane once over the longitudes the face takes there. Where no loop has an edge at the pole, the coedge alone
    /// runs across those, as the face's outline does along the top of its rectangle; where one
    /// runs the pole's whole line, the coedge runs back across the longitudes the face lacks.
    fn past_pole(&self, f: FaceId, at: Vec2) -> f64 {
        let face = self.face(f);
        let (pole, up) = match &face.surface {
            Surface::Sphere(s) => {
                let up = at.y > 0.0;
                (
                    s.frame.origin + s.frame.z * if up { s.radius } else { -s.radius },
                    up,
                )
            }
            // A revolution's poles are where its curve meets the axis; the one `at` lies beside
            // closes the face's `v` above it or below.
            Surface::Revolution(r) => {
                let period = r.curve.period();
                let near = |p: f64| period.map_or(p, |w| p + w * ((at.y - p) / w).round());
                let poles = crate::geom::revolution_poles(r).into_iter().map(near);
                let Some(v) = poles.min_by(|a, b| (a - at.y).abs().total_cmp(&(b - at.y).abs()))
                else {
                    return 0.0;
                };
                (r.curve.eval(v), at.y <= v)
            }
            _ => return 0.0,
        };
        let lined = face.loops.iter().any(|&lp| {
            self.lp(lp).coedges.iter().any(|&c| {
                let e = self.edge(self.coedge(c).edge);
                e.curve.is_none() && self.vertex(e.start).point.dist(pole) <= tol::LINEAR
            })
        });
        if (up != face.reversed) != lined {
            -1.0
        } else {
            1.0
        }
    }

    /// The parameters at the start (or end) of coedge `c` that the coedge beside it there gives the
    /// shared vertex, where that coedge's pcurve is exact and reaches `p`, the periodic parameters
    /// moved nearest `near`. Where the surface's map is nearly singular, as along a fold of a swept
    /// sheet, a projected end lands anywhere along the direction the map barely moves in, and the
    /// two ends must still meet in the parameter plane.
    fn exact_beside(&self, c: CoedgeId, at_start: bool, p: Point3, near: Vec2) -> Option<Vec2> {
        let co = self.coedge(c);
        let cs = &self.lp(co.lp).coedges;
        let k = cs.iter().position(|&x| x == c)?;
        let n = cs.len();
        let other = if at_start {
            cs[(k + n - 1) % n]
        } else {
            cs[(k + 1) % n]
        };
        if other == c {
            return None;
        }
        let oc = self.coedge(other);
        let range = self.edge(oc.edge).range;
        let t = if at_start != oc.reversed {
            range.1
        } else {
            range.0
        };
        let uv = match &oc.pcurve {
            PCurve::Affine { origin, dir } => *origin + *dir * t,
            PCurve::Spline { uv } => pcurve::spline_uv(uv, t),
            PCurve::Projected { .. } => return None,
        };
        let surface = &self.face(self.coedge_face(c)).surface;
        let shift = |x: f64, h: f64, period: Option<f64>| match period {
            Some(t) => x + ((h - x) / t).round() * t,
            None => x,
        };
        let uv = Vec2::new(
            shift(uv.x, near.x, surface.u_period()),
            shift(uv.y, near.y, surface.v_period()),
        );
        (surface.eval(uv.x, uv.y).dist(p) <= tol::LINEAR).then_some(uv)
    }

    /// How many faces carry each name, over the whole arena.
    pub fn name_counts(&self) -> BTreeMap<String, usize> {
        let mut out = BTreeMap::new();
        for f in &self.faces {
            for n in &f.names {
                *out.entry(n.to_string()).or_insert(0) += 1;
            }
        }
        out
    }

    /// Moves every entity by `t`. Parameters are unchanged: frames and curves move with the
    /// geometry, so pcurves stay valid.
    pub fn transform(&mut self, t: &Transform) {
        self.changed();
        for v in &mut self.vertices {
            v.point = t.point(v.point);
        }
        for e in &mut self.edges {
            if let Some(c) = &e.curve {
                e.curve = Some(c.transformed(t));
            }
        }
        for f in &mut self.faces {
            f.surface = f.surface.transformed(t);
        }
        // A face's volume share about its own anchor, and whether its loops are clean, are the
        // same wherever a rigid motion puts it: an assembly sweep moves a part before each
        // boolean, and its spline faces would otherwise be integrated again at every step.
        // Slid, a face's box slides with it; turned, the turned box's own would be looser.
        let slid = t.r == Transform::IDENTITY.r;
        for m in &mut self.memos.0 {
            let fresh = FaceMemo::default();
            if let (true, Some(b)) = (slid, m.loose_box.get()) {
                let _ = fresh.loose_box.set(crate::math::Aabb {
                    min: b.min + t.t,
                    max: b.max + t.t,
                });
            }
            if let Some(v) = m.volume.get() {
                let _ = fresh.volume.set(FaceVolume {
                    anchor: t.point(v.anchor),
                    volume: v.volume,
                    vector_area: t.vector(v.vector_area),
                });
            }
            if m.clean.get().is_some() {
                let _ = fresh.clean.set(());
            }
            *m = Arc::new(fresh);
        }
    }

    /// Copies every entity of `other` into `self`, and returns the new ids of its solids.
    pub fn append(&mut self, other: &Brep) -> Vec<SolidId> {
        self.changed();
        let (v0, e0, c0, l0, f0, sh0, so0) = (
            self.vertices.len(),
            self.edges.len(),
            self.coedges.len(),
            self.loops.len(),
            self.faces.len(),
            self.shells.len(),
            self.solids.len(),
        );
        self.vertices.extend(other.vertices.iter().cloned());
        self.edges.extend(other.edges.iter().map(|e| Edge {
            curve: e.curve.clone(),
            range: e.range,
            start: VertexId::at(e.start.index() + v0),
            end: VertexId::at(e.end.index() + v0),
        }));
        self.coedges.extend(other.coedges.iter().map(|c| Coedge {
            edge: EdgeId::at(c.edge.index() + e0),
            reversed: c.reversed,
            pcurve: c.pcurve.clone(),
            lp: LoopId::at(c.lp.index() + l0),
        }));
        self.loops.extend(other.loops.iter().map(|l| {
            Loop {
                coedges: l
                    .coedges
                    .iter()
                    .map(|c| CoedgeId::at(c.index() + c0))
                    .collect(),
                face: FaceId::at(l.face.index() + f0),
            }
        }));
        self.faces.extend(other.faces.iter().map(|f| Face {
            surface: f.surface.clone(),
            reversed: f.reversed,
            loops: f.loops.iter().map(|l| LoopId::at(l.index() + l0)).collect(),
            names: f.names.clone(),
            shell: f.shell.map(|s| ShellId::at(s.index() + sh0)),
        }));
        self.memos.0.extend(other.memos.0.iter().cloned());
        self.shells.extend(other.shells.iter().map(|s| Shell {
            faces: s.faces.iter().map(|f| FaceId::at(f.index() + f0)).collect(),
            solid: s.solid.map(|s| SolidId::at(s.index() + so0)),
        }));
        self.solids.extend(other.solids.iter().map(|s| {
            Solid {
                shells: s
                    .shells
                    .iter()
                    .map(|sh| ShellId::at(sh.index() + sh0))
                    .collect(),
                outer: s.outer,
            }
        }));
        for (&a, &b) in &other.partners {
            self.partners
                .insert(CoedgeId::at(a.index() + c0), CoedgeId::at(b.index() + c0));
        }
        for (&a, &b) in &other.beside {
            self.beside
                .insert(CoedgeId::at(a.index() + c0), CoedgeId::at(b.index() + c0));
        }
        self.index_uses();
        for (&v, &t) in &other.tolerances.vertices {
            self.tolerances
                .vertices
                .insert(VertexId::at(v.index() + v0), t);
        }
        for (&e, &t) in &other.tolerances.edges {
            self.tolerances.edges.insert(EdgeId::at(e.index() + e0), t);
        }
        (so0..self.solids.len()).map(SolidId::at).collect()
    }
}

/// The place in `k` of the entry kept for a coedge with `key`, made where there is none and room
/// for one.
fn entry(k: &mut memo::KeptUvs, key: &[u8]) -> Option<usize> {
    if let Some(i) = k.position(key) {
        return Some(i);
    }
    if k.held + key.len() > k.room() {
        return None;
    }
    k.held += key.len();
    Some(k.push(key))
}

/// The steps of [`Brep::coedge_uvs`]'s dense run from `t0` to `t1` along `curve` on `surface` that
/// its length allows for: eight a turn round the surface at `seed`, by the chords of 256 even steps.
fn length_steps(surface: &Surface, curve: &Curve, seed: Vec2, (t0, t1): (f64, f64)) -> usize {
    let around = around_at(surface, seed);
    if !around.is_finite() {
        return 0;
    }
    if let Some(steps) = known_length_steps(curve, around, (t0, t1)) {
        return steps;
    }
    (8.0 * chords_length(curve, (t0, t1)) / around).ceil() as usize
}

/// The length of the chords between 257 even samples of `curve` from `t0` to `t1`: what
/// [`length_steps`] reads a run's length from.
fn chords_length(curve: &Curve, (t0, t1): (f64, f64)) -> f64 {
    let mut length = 0.0;
    let mut prev = curve.eval(t0);
    for k in 1..=256 {
        let p = curve.eval(t0 + (t1 - t0) * k as f64 / 256.0);
        length += p.dist(prev);
        prev = p;
    }
    length
}

/// The least circumference round `surface` at `seed` along a periodic parameter, infinite where
/// it has none.
fn around_at(surface: &Surface, seed: Vec2) -> f64 {
    let (_, su, sv) = surface.d1(seed.x, seed.y);
    [(surface.u_period(), su), (surface.v_period(), sv)]
        .iter()
        .filter_map(|&(p, d)| p.map(|p| p * d.norm()))
        .filter(|&c| c > 1e-9)
        .fold(f64::INFINITY, f64::min)
}

/// [`length_steps`]' count for a line or a circle, without sampling, where the chords' length
/// settles it: `None` for any other curve, and where it does not.
///
/// The chords of a line from `t0` to `t1` add up to `|d|·|t1 − t0|`, and those of a circle of
/// radius `r` cut into 256 even steps of angle to `512·r·|sin((t1 − t0)/512)|`. The samples and
/// chords [`chords_length`] adds are those to rounding: each sample is off by a few units in the
/// last place of the figures it is made from, `size`, and each chord and partial sum by a few of
/// its own, so over 257 samples their total is off by less than `1e-12·(size + length)`. This
/// allows `1e-9` of that, and takes the count only where every length within it gives the same:
/// the ceiling of `8·length / around` the same at both ends, each widened by `1e-12` for the
/// rounding of the bounds themselves. Otherwise the chords are added.
fn known_length_steps(curve: &Curve, around: f64, (t0, t1): (f64, f64)) -> Option<usize> {
    let reach = t0.abs().max(t1.abs());
    let (length, size) = match curve {
        Curve::Line(l) => {
            let d = l.dir.norm();
            (d * (t1 - t0).abs(), l.origin.norm() + d * reach)
        }
        Curve::Circle(c) => {
            let r = c.radius.abs();
            let step = (t1 - t0) / 256.0;
            (
                512.0 * r * (0.5 * step).sin().abs(),
                c.frame.origin.norm() + r * (1.0 + reach),
            )
        }
        _ => return None,
    };
    let slack = 1e-9 * (length + size);
    if slack.is_nan() || slack <= 0.0 {
        return None;
    }
    let lo = (8.0 * (length - slack) / around * (1.0 - 1e-12)).ceil();
    let hi = (8.0 * (length + slack) / around * (1.0 + 1e-12)).ceil();
    (lo.is_finite() && lo >= 0.0 && lo == hi && hi < 1e15).then_some(hi as usize)
}

/// The steps of that run that how fast `curve` turns round `surface` calls for: sixteen a turn,
/// twice what the length's bound takes, for the rate between its 32 samples.
fn turn_steps(surface: &Surface, curve: &Curve, (t0, t1): (f64, f64)) -> f64 {
    let n = 32;
    let mut turns = 0.0;
    for k in 0..n {
        let (p, dp) = curve.d1(t0 + (t1 - t0) * (k as f64 + 0.5) / n as f64);
        let uv = surface.project(p);
        let (_, su, sv) = surface.d1(uv.x, uv.y);
        let rate = [(surface.u_period(), su), (surface.v_period(), sv)]
            .iter()
            .filter_map(|&(per, d)| per.map(|per| (per * d.norm(), d)))
            .filter(|&(c, _)| c > 1e-9)
            .map(|(c, d)| dp.dot(d).abs() / (d.norm() * c))
            .fold(0.0, f64::max);
        turns += rate * (t1 - t0).abs() / n as f64;
    }
    (16.0 * turns).ceil()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean, edit,
        math::{Frame, Vec3},
        primitive,
    };

    /// A copy of `b` whose faces have fresh memos, so that it works everything out anew.
    fn fresh(b: &Brep) -> Brep {
        let mut c = b.clone();
        c.memos = memo::Memos(c.memos.0.iter().map(|_| Arc::default()).collect());
        c.changed();
        c
    }

    /// Entries looked up by their keys' hashes are those a search of every entry in order finds,
    /// for random keys of a few bytes, many alike, and keys never kept.
    #[test]
    fn a_projected_start_beside_a_line_where_the_map_drops_rank_keeps_its_seed() {
        use crate::geom::{Line, NurbsSurface};
        // The sheet x = u², y = v: along u = 0 its map drops rank, and a point x off it has its
        // foot √x along u. The loop's corner is the origin, at (0, 0), where the side along
        // u = 0 comes to it; the side along v = 0 leaves it on a line that starts 4e-8 off it,
        // within the tolerance, as an intersection's curve may start beside the vertex it was
        // traced from. That side keeps the seed it was given at the vertex, rather than the foot
        // of its curve's start, 2e-4 along u, which would leave the loop open.
        let ctrl: Vec<Vec3> = [0.0, 0.0, 1.0]
            .into_iter()
            .flat_map(|x| [0.0, 1.0].map(|y| Vec3::new(x, y, 0.0)))
            .collect();
        let sheet = NurbsSurface::new(
            (2, 1),
            (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]),
            (3, 2),
            ctrl,
            None,
        )
        .unwrap();
        let surface = Surface::Nurbs(Box::new(sheet));
        assert!(surface.eval(0.5, 0.25).dist(Vec3::new(0.25, 0.25, 0.0)) < 1e-15);
        let mut b = Brep::new();
        let f = b.add_face(surface, false, std::iter::empty());
        let corners = [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(1.0, 1.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        ];
        // Where each side's line starts: the first a hair off its vertex.
        let starts = [
            Vec3::new(4e-8, 0.0, 0.0),
            corners[1],
            corners[2],
            corners[3],
        ];
        let seeds = [
            Vec2::new(0.0, 0.0),
            Vec2::new(1.0, 0.0),
            Vec2::new(1.0, 1.0),
            Vec2::new(0.0, 1.0),
        ];
        let vs: Vec<VertexId> = corners.iter().map(|&p| b.add_vertex(p)).collect();
        let specs: Vec<CoedgeSpec> = (0..4)
            .map(|i| {
                let (p, q) = (starts[i], corners[(i + 1) % 4]);
                let line = Line {
                    origin: p,
                    dir: (q - p).unit().unwrap(),
                };
                let edge = b.add_edge(Curve::Line(line), (0.0, p.dist(q)), vs[i], vs[(i + 1) % 4]);
                CoedgeSpec {
                    edge,
                    reversed: false,
                    pcurve: PCurve::Projected { seed: seeds[i] },
                }
            })
            .collect();
        let lp = b.add_loop(f, specs);
        let cs = b.lp(lp).coedges.clone();
        let range = |c: CoedgeId| b.edge(b.coedge(c).edge).range;
        let arrive = b.coedge_uvs(cs[3], &[range(cs[3]).0, range(cs[3]).1])[1];
        let leave = b.coedge_uvs(cs[0], &[range(cs[0]).0, range(cs[0]).1])[0];
        assert!(arrive.dist(leave) <= 1e-9, "{arrive:?} to {leave:?}");
        assert!(leave.dist(seeds[0]) <= 1e-9, "{leave:?}");
    }

    // The sheet x = u², y = v over −1 ≤ u ≤ 3 folds along u = 0 onto itself, so u and −u
    // give one point. A point put into a walk is the one a walk over all three gives. None is put
    // in where the walk's next point is on the other half, where the edge leaves the sheet, on an
    // edge that starts on the fold, or on a surface with a period.
    #[test]
    fn a_point_put_into_a_walk_is_the_walks_or_none() {
        use crate::geom::{Line, NurbsCurve, NurbsSurface};
        let net = [1.0, -3.0, 9.0]
            .into_iter()
            .flat_map(|x| [0.0, 1.0].map(|y| Vec3::new(x, y, 0.0)))
            .collect();
        let knots = (
            vec![-1.0, -1.0, -1.0, 3.0, 3.0, 3.0],
            vec![0.0, 0.0, 1.0, 1.0],
        );
        let sheet = NurbsSurface::new((2, 1), knots, (3, 2), net, None).unwrap();
        let sheet = Surface::Nurbs(Box::new(sheet));
        let edge = |s: &Surface, from: Vec3, to: Vec3, seed: Vec2| {
            let mut b = Brep::new();
            let f = b.add_face(s.clone(), false, std::iter::empty());
            let (p, q) = (b.add_vertex(from), b.add_vertex(to));
            let line = Line {
                origin: from,
                dir: to - from,
            };
            let edge = b.add_edge(Curve::Line(line), (0.0, 1.0), p, q);
            let pcurve = PCurve::Projected { seed };
            let lp = b.add_loop(
                f,
                vec![CoedgeSpec {
                    edge,
                    reversed: false,
                    pcurve,
                }],
            );
            let c = b.lp(lp).coedges[0];
            (b, c)
        };
        let (from, to) = (Vec3::new(0.04, 0.1, 0.0), Vec3::new(0.81, 0.9, 0.0));
        for u in [0.2, -0.2] {
            let (b, c) = edge(&sheet, from, to, Vec2::new(u, 0.1));
            let ts = [0.0, 0.25, 0.375, 0.5, 1.0];
            let walk = b.coedge_uvs(c, &ts);
            assert!(walk.iter().all(|p| p.x * u > 0.0), "{walk:?}");
            let between = b.uv_between(c, walk[0]).unwrap();
            for k in 1..4 {
                let ends = [k - 1, k + 1].map(|i| (ts[i], walk[i]));
                let p = between(ends, ts[k]).unwrap();
                assert!(p.dist(walk[k]) <= 1e-12, "{p:?}, walked {:?}", walk[k]);
                let (t, q) = ends[1];
                let other = (t, Vec2::new(-q.x, q.y));
                assert_eq!(between([ends[0], other], ts[k]), None);
            }
        }
        // A line 1e-5 off the sheet.
        let up = Vec3::Z * 1e-5;
        let (b, c) = edge(&sheet, from + up, to + up, Vec2::new(0.2, 0.1));
        let ends = b.coedge_uvs(c, &[0.0, 1.0]);
        let ends = [(0.0, ends[0]), (1.0, ends[1])];
        assert_eq!(b.uv_between(c, ends[0].1).unwrap()(ends, 0.5), None);
        // On the sheet up to its middle and off it from there to its end, where a walk that comes
        // from a point on the sheet looks for its track.
        let (mut b, c) = edge(&sheet, from, to, Vec2::new(0.2, 0.1));
        let knots = vec![0.0, 0.0, 0.5, 1.0, 1.0];
        let bent =
            NurbsCurve::new(1, knots, vec![from, from.lerp(to, 0.5), to + up], None).unwrap();
        b.edges[0].curve = Some(Curve::Nurbs(Box::new(bent)));
        let ends = b.coedge_uvs(c, &[0.0, 1.0]);
        let ends = [(0.0, ends[0]), (1.0, ends[1])];
        assert_eq!(b.uv_between(c, ends[0].1).unwrap()(ends, 0.5), None);

        // On the fold is where the walk starts, wherever its seed lies.
        let (b, c) = edge(&sheet, Vec3::ZERO, to, Vec2::new(0.2, 0.0));
        assert!(b.uv_between(c, Vec2::ZERO).is_none());
        let rod = Surface::Cylinder(crate::geom::Cylinder {
            frame: Frame::WORLD,
            radius: 1.0,
        });
        let (b, c) = edge(&rod, Vec3::X, Vec3::X + Vec3::Z, Vec2::ZERO);
        assert!(b.uv_between(c, Vec2::ZERO).is_none());
    }

    #[test]
    fn kept_coedges_are_found_by_key_as_a_search_of_all_finds_them() {
        let mut seed = 0x0dd5_ca1e_0000_0005u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            seed >> 33
        };
        let mut kept = memo::KeptUvs::default();
        for _ in 0..2000 {
            let key: Vec<u8> = (0..1 + next() % 4).map(|_| (next() % 3) as u8).collect();
            let want = kept.coedges.iter().position(|x| *x.key == *key);
            assert_eq!(kept.position(&key), want);
            if want.is_none() && next() % 2 == 0 {
                assert_eq!(kept.push(&key), kept.coedges.len() - 1);
            }
        }
        assert!(kept.coedges.len() > 20);
    }

    /// A face of many loops, a sphere's with poles drilled through crosswise, keeps its poles'
    /// points as a pass over its coedges finds them, and its coedges' keys are those a copy
    /// working everything out anew writes.
    #[test]
    fn a_face_of_many_loops_keeps_its_poles_as_a_pass_finds_them() {
        let ball = primitive::sphere(&Frame::WORLD, 10.0, "ball").unwrap();
        let rods: Vec<Brep> = (0..12)
            .map(|k| {
                let a = std::f64::consts::TAU * k as f64 / 12.0;
                let at = Vec3::new(-20.0, 6.0 * a.cos(), 6.0 * a.sin());
                let frame = Frame::from_axis(at, Vec3::X).unwrap();
                primitive::cylinder(&frame, 0.5, 40.0, "rod").unwrap()
            })
            .collect();
        let refs: Vec<&Brep> = rods.iter().collect();
        let b = boolean::difference_all(&ball, &refs).unwrap();
        let mut many = 0;
        for f in b.face_ids() {
            let scan: Vec<Point3> = b
                .face(f)
                .loops
                .iter()
                .flat_map(|&l| &b.lp(l).coedges)
                .map(|&x| b.edge(b.coedge(x).edge))
                .filter(|x| x.curve.is_none())
                .map(|x| b.vertex(x.start).point)
                .collect();
            if b.face(f).loops.len() > 8 {
                many += 1;
                assert!(!scan.is_empty());
            }
            for _ in 0..2 {
                assert_eq!(*b.face_poles(f), *scan);
            }
        }
        assert!(many > 0);
        let anew = fresh(&b);
        for c in b.coedge_ids() {
            assert_eq!(b.uv_key(c), anew.uv_key(c));
        }
    }

    fn bits(uvs: &[Vec2]) -> Vec<(u64, u64)> {
        uvs.iter().map(|p| (p.x.to_bits(), p.y.to_bits())).collect()
    }

    // A projected coedge's parameters kept in its face's memo are those worked out anew, bit for
    // bit: for every coedge of solids of every analytic surface placed at random, with poles and
    // seams, asked at even steps and at random runs along the edge, each asked twice, in a random
    // order, of the solid, of a copy sharing its memos and of copies whose memos are fresh.
    // The steps a line's or a circle's length allows for, without sampling, are those the chords
    // of 257 samples give, wherever the shortcut answers: on random lines and circles, runs and
    // circumferences, a third of them set so the count lands within rounding of a whole number,
    // where it must leave the answer to the chords.
    #[test]
    fn a_lines_or_circles_steps_without_sampling_are_those_its_chords_give() {
        use crate::geom::{Circle, Line};
        let mut seed = 0x5eed_1e57_u64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut answered, mut left) = (0, 0);
        for trial in 0..3000 {
            let mut v = |k: f64| {
                Vec3::new(
                    k * (2.0 * next() - 1.0),
                    k * (2.0 * next() - 1.0),
                    k * (2.0 * next() - 1.0),
                )
            };
            let curve = if trial % 2 == 0 {
                Curve::Line(Line {
                    origin: v(100.0),
                    dir: v(3.0),
                })
            } else {
                Curve::Circle(Circle {
                    frame: Frame::new(v(100.0), v(1.0), v(1.0)).unwrap(),
                    radius: 0.01 + 20.0 * next(),
                })
            };
            let t0 = 20.0 * next() - 10.0;
            let t1 = t0 + (20.0 * next() - 10.0) * [1e-6, 0.1, 1.0][trial % 3];
            let length = chords_length(&curve, (t0, t1));
            let mut around = 0.01 + 50.0 * next();
            if trial % 3 == 0 {
                // A whole number of steps, to rounding.
                let n = (8.0 * length / around).round().max(1.0);
                around = 8.0 * length / n;
            }
            let general = if around.is_finite() && around > 0.0 {
                (8.0 * length / around).ceil() as usize
            } else {
                continue;
            };
            match known_length_steps(&curve, around, (t0, t1)) {
                Some(n) => {
                    assert_eq!(n, general, "trial {trial}: {curve:?} from {t0} to {t1}");
                    answered += 1;
                }
                None => left += 1,
            }
        }
        // The shortcut answers most runs, and leaves those on a whole number.
        assert!(
            answered > 1500 && left > 500,
            "{answered} answered, {left} left"
        );
    }

    #[test]
    fn a_coedges_kept_parameters_are_those_worked_out_anew() {
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x0c0e_d9e5_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let unit = || {
            Vec3::new(2.0 * next() - 1.0, 2.0 * next() - 1.0, 2.0 * next() - 1.0)
                .unit()
                .unwrap_or(Vec3::Z)
        };
        let frame = || {
            let z = unit();
            let x = z.cross(unit()).unit().unwrap_or(Vec3::X);
            Frame::new(unit() * (100.0 * next()), z, x).unwrap_or(Frame::WORLD)
        };
        let mut solids = Vec::new();
        for _ in 0..3 {
            let size = Vec3::new(2.0 + 3.0 * next(), 2.0 + 3.0 * next(), 2.0 + 3.0 * next());
            let block = primitive::block(&frame(), size, "b").unwrap();
            solids.push(edit::offset(&block, 0.3 + next(), "o").unwrap());
            solids.push(primitive::sphere(&frame(), 1.0 + 3.0 * next(), "s").unwrap());
            solids.push(primitive::torus(&frame(), 4.0 + next(), 1.0 + next(), "t").unwrap());
            solids.push(primitive::cone(&frame(), 2.0, 0.5 + next(), 3.0, "c").unwrap());
            let f = frame();
            let block = primitive::block(&f, Vec3::new(6.0, 6.0, 2.0), "p").unwrap();
            let bore = Frame::new(
                f.origin + f.x * (2.0 + 2.0 * next()) + f.y * 3.0 - f.z,
                f.z + f.x * (0.3 * next()),
                f.x,
            )
            .unwrap();
            let hole = primitive::cylinder(&bore, 1.0 + 0.5 * next(), 4.0, "h").unwrap();
            solids.push(boolean::difference(&block, &hole).unwrap());
        }
        let mut asked = 0;
        for b in &solids {
            let shared = b.clone();
            let mut asks = Vec::new();
            for c in b.coedge_ids() {
                if !matches!(b.coedge(c).pcurve, PCurve::Projected { .. }) {
                    continue;
                }
                let (t0, t1) = b.edge(b.coedge(c).edge).range;
                for n in [1, 4, 16, 64] {
                    asks.push((c, crate::check::coedge_params(b, c, n)));
                }
                let (a, z) = (t0 + (t1 - t0) * next(), t0 + (t1 - t0) * next());
                asks.push((c, (0..=9).map(|k| a + (z - a) * k as f64 / 9.0).collect()));
                asks.push((c, vec![t0 + (t1 - t0) * next()]));
            }
            // Each ask twice, in an order drawn at random.
            let mut order: Vec<usize> = (0..2 * asks.len()).map(|i| i % asks.len()).collect();
            for i in (1..order.len()).rev() {
                order.swap(i, (next() * (i + 1) as f64) as usize % (i + 1));
            }
            for i in order {
                let (c, ts) = &asks[i];
                let kept = b.coedge_uvs(*c, ts);
                let anew = fresh(b).coedge_uvs_anew(*c, ts, None);
                assert_eq!(bits(&kept), bits(&anew), "coedge {} at {ts:?}", c.index());
                assert_eq!(bits(&shared.coedge_uvs(*c, ts)), bits(&anew));
                asked += 1;
            }
        }
        assert!(asked > 1000, "{asked} asks");
    }

    // An arena's content is the same bytes for its copy, for a copy with other names and for
    // one whose memos have worked things out, and other bytes for any change to a number, a
    // zero's sign included, to a reference or to a flag.
    #[test]
    fn an_arenas_content_tells_every_change_but_names_and_memos() {
        let b = edit::offset(
            &primitive::block(&Frame::WORLD, Vec3::new(2.0, 3.0, 4.0), "b").unwrap(),
            0.5,
            "o",
        )
        .unwrap();
        let content = b.content();
        assert_eq!(b.clone().content(), content);
        let mut renamed = b.clone();
        renamed.rename_faces(|_| [FaceName::new("x", "y")]);
        assert_eq!(renamed.content(), content);
        let worked = b.clone();
        let _ = crate::measure::volume(&worked);
        let _ = crate::check::check(&worked);
        assert_eq!(worked.content(), content);
        let mut changes: Vec<Brep> = Vec::new();
        let mut c = b.clone();
        let v = c.vertices.iter().position(|v| v.point.x == 0.0).unwrap();
        c.vertices[v].point.x = -0.0;
        changes.push(c);
        let mut c = b.clone();
        c.vertices[0].point.y = f64::from_bits(c.vertices[0].point.y.to_bits() + 1);
        changes.push(c);
        let mut c = b.clone();
        c.coedges[3].reversed = !c.coedges[3].reversed;
        changes.push(c);
        let mut c = b.clone();
        c.faces[1].reversed = !c.faces[1].reversed;
        changes.push(c);
        let mut c = b.clone();
        c.edges[2].range.1 += 1e-9;
        changes.push(c);
        let mut c = b.clone();
        c.loops[0].coedges.rotate_left(1);
        changes.push(c);
        let mut c = b.clone();
        c.set_vertex_tolerance(VertexId::at(1), 1e-4);
        changes.push(c);
        for (i, c) in changes.iter().enumerate() {
            assert!(c.content() != content, "change {i}");
        }
    }

    /// A 30 × 10 × 10 block `a` with a 10 × 12 × 6 slot cut across its top, which leaves the top
    /// as faces 1 and 2, both `a.end`.
    fn slotted_block() -> Brep {
        let block = primitive::block(&Frame::WORLD, Vec3::new(30.0, 10.0, 10.0), "a").unwrap();
        let at = Frame::new(Vec3::new(10.0, -1.0, 5.0), Vec3::Z, Vec3::X).unwrap();
        let slot = primitive::block(&at, Vec3::new(10.0, 12.0, 6.0), "s").unwrap();
        boolean::difference(&block, &slot).unwrap()
    }

    #[test]
    fn faces_of_one_name_each_take_their_own_by_id() {
        let slotted = slotted_block();
        assert_eq!(slotted.face_count(), 10);
        let top: BTreeSet<_> = [FaceName::new("a", FaceName::END)].into();
        assert_eq!(slotted.face(FaceId::at(1)).names, top);
        assert_eq!(slotted.face(FaceId::at(2)).names, top);
        let mut named = slotted.clone();
        named.set_face_names(FaceId::at(1), [FaceName::new("left", "top")].into());
        named.set_face_names(FaceId::at(2), [FaceName::new("right", "top")].into());
        assert_eq!(
            named.face(FaceId::at(1)).names,
            [FaceName::new("left", "top")].into()
        );
        assert_eq!(
            named.face(FaceId::at(2)).names,
            [FaceName::new("right", "top")].into()
        );
        for f in slotted.face_ids().filter(|f| ![1, 2].contains(&f.index())) {
            assert_eq!(
                named.face(f).names,
                slotted.face(f).names,
                "face {}",
                f.index()
            );
        }
        assert!(crate::check::check(&named).is_empty());
    }

    #[test]
    fn a_face_without_names_takes_names_by_id() {
        let mut unnamed = slotted_block();
        unnamed.rename_faces(|_| std::iter::empty());
        unnamed.set_face_names(FaceId::at(0), [FaceName::new("x", "y")].into());
        assert_eq!(
            unnamed.face(FaceId::at(0)).names,
            [FaceName::new("x", "y")].into()
        );
        for f in unnamed.face_ids().skip(1) {
            assert!(unnamed.face(f).names.is_empty(), "face {}", f.index());
        }
    }

    // A point inside a projected edge of a plane is projected straight onto the plane: the same
    // points, to the bit, as following the edge, for the circles of discs and the cuts of slanted
    // bores and of balls through blocks placed at random, asked at even steps and at random runs,
    // and for a plane a tolerance short along an axis, which follows the edge either way.
    #[test]
    fn a_projected_edge_of_a_plane_is_projected_straight_onto_it() {
        // A fixed-seed linear congruential generator (Knuth's MMIX constants).
        let seed = std::cell::Cell::new(0x0091_a7e5_u64);
        let next = || {
            seed.set(
                seed.get()
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407),
            );
            (seed.get() >> 11) as f64 / (1u64 << 53) as f64
        };
        let unit = || {
            Vec3::new(2.0 * next() - 1.0, 2.0 * next() - 1.0, 2.0 * next() - 1.0)
                .unit()
                .unwrap_or(Vec3::Z)
        };
        let frame = || {
            let z = unit();
            let x = z.cross(unit()).unit().unwrap_or(Vec3::X);
            Frame::new(unit() * (100.0 * next()), z, x).unwrap_or(Frame::WORLD)
        };
        let mut solids = Vec::new();
        for _ in 0..6 {
            solids.push(primitive::cylinder(&frame(), 1.0 + 3.0 * next(), 2.0, "c").unwrap());
            let f = frame();
            let block = primitive::block(&f, Vec3::new(6.0, 6.0, 2.0), "p").unwrap();
            let bore = Frame::new(
                f.origin + f.x * (2.0 + 2.0 * next()) + f.y * 3.0 - f.z,
                f.z + f.x * (0.5 * next()),
                f.x,
            )
            .unwrap();
            let hole = primitive::cylinder(&bore, 1.0 + 0.5 * next(), 4.0, "h").unwrap();
            solids.push(boolean::difference(&block, &hole).unwrap());
            let ball = primitive::sphere(
                &Frame::new(f.origin + f.x * 3.0 + f.y * 3.0 + f.z * 2.0, f.z, f.x).unwrap(),
                1.0 + next(),
                "s",
            )
            .unwrap();
            solids.push(boolean::difference(&block, &ball).unwrap());
        }
        let (mut flat, mut asked) = (0, 0);
        for b in &solids {
            for c in b.coedge_ids() {
                let face = b.face(b.coedge_face(c));
                if !matches!(b.coedge(c).pcurve, PCurve::Projected { .. })
                    || !matches!(face.surface, Surface::Plane(_))
                {
                    continue;
                }
                flat += 1;
                let (t0, t1) = b.edge(b.coedge(c).edge).range;
                let mut asks: Vec<Vec<f64>> = [1, 4, 16, 64]
                    .iter()
                    .map(|&n| crate::check::coedge_params(b, c, n))
                    .collect();
                let (a, z) = (t0 + (t1 - t0) * next(), t0 + (t1 - t0) * next());
                asks.push((0..=9).map(|k| a + (z - a) * k as f64 / 9.0).collect());
                for ts in &asks {
                    let fast = b.coedge_uvs_along(c, ts, true);
                    let general = b.coedge_uvs_along(c, ts, false);
                    assert_eq!(
                        bits(&fast),
                        bits(&general),
                        "coedge {} at {ts:?}",
                        c.index()
                    );
                    asked += 1;
                }
                // On a plane whose frame's `x` is a tolerance short, both follow the edge.
                let mut short = fresh(b);
                let f = short.coedge_face(c);
                if let Surface::Plane(p) = &mut short.face_mut(f).surface {
                    p.frame.x = p.frame.x * 1e-9;
                }
                let ts = &asks[2];
                assert_eq!(
                    bits(&short.coedge_uvs_along(c, ts, true)),
                    bits(&short.coedge_uvs_along(c, ts, false))
                );
            }
        }
        assert!(flat > 20 && asked > 100, "{flat} coedges, {asked} asks");
    }

    #[test]
    fn short_projected_steps_skip_azimuth_lift_while_long_steps_run_it() {
        use crate::geom::{Circle, Cylinder};
        use std::f64::consts::TAU;

        let mut b = Brep::new();
        let cyl = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let circ = Curve::Circle(Circle {
            frame: Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
            radius: 5.0,
        });
        let start = Point3::new(5.0, 0.0, 1.0);
        let v = b.add_vertex(start);
        let e = b.add_edge(circ, (0.0, TAU), v, v);
        let f = b.add_face(cyl, false, []);
        let lp = b.add_loop(
            f,
            vec![CoedgeSpec {
                edge: e,
                reversed: false,
                pcurve: PCurve::Projected {
                    seed: Vec2::new(0.0, 1.0),
                },
            }],
        );
        let c = b.lp(lp).coedges[0];

        let short_ts: Vec<f64> = (0..=32).map(|k| TAU * k as f64 / 32.0).collect();
        let before = pcurve::azimuth_lifts();
        let short_uvs = b.coedge_uvs_at(c, &short_ts);
        assert_eq!(pcurve::azimuth_lifts() - before, 0);
        for (&t, &uv) in short_ts.iter().zip(&short_uvs) {
            assert!((uv - Vec2::new(t, 1.0)).norm() <= 1e-12, "t={t}: {uv:?}");
        }

        // Step length is 5.0 >= 0.9 * 5.0, so each step must still enter `azimuth_lift`.
        let long_ts = [0.0, 1.0, 2.0];
        let before = pcurve::azimuth_lifts();
        let long_uvs = b.coedge_uvs_at(c, &long_ts);
        assert_eq!(pcurve::azimuth_lifts() - before, 2);
        for (&t, &uv) in long_ts.iter().zip(&long_uvs) {
            assert!((uv - Vec2::new(t, 1.0)).norm() <= 1e-12, "t={t}: {uv:?}");
        }
    }

    /// The rim of a hole across a rod is a spline on both cylinders, in two edges as the hole's seam
    /// cuts it. Short steps along them take no exact angle test, but for one that may close the
    /// spline, and every image is on the rim.
    #[test]
    fn short_steps_along_the_rim_of_a_cross_hole_take_no_angle_test() {
        let rod = primitive::cylinder(&Frame::WORLD, 20.0, 40.0, "rod").unwrap();
        let across = Frame::new(Point3::new(15.0, 0.0, 20.0), Vec3::X, Vec3::Z).unwrap();
        let hole = primitive::cylinder(&across, 1.5, 10.0, "hole").unwrap();
        let drilled = crate::boolean::difference(&rod, &hole).unwrap();
        let mut rims = 0;
        for c in drilled.coedge_ids() {
            let edge = drilled.edge(drilled.coedge(c).edge);
            let Some(curve @ (Curve::BSpline(_) | Curve::Intersection(_))) = &edge.curve else {
                continue;
            };
            let (t0, t1) = edge.range;
            let ts: Vec<f64> = (0..=64).map(|k| t0 + (t1 - t0) * k as f64 / 64.0).collect();
            let before = pcurve::azimuth_lifts();
            let uvs = drilled.coedge_uvs_at(c, &ts);
            let tests = pcurve::azimuth_lifts() - before;
            assert!(tests <= 1, "{tests} exact angle tests in 64 steps");
            let surface = &drilled.face(drilled.coedge_face(c)).surface;
            for (&t, uv) in ts.iter().zip(&uvs) {
                assert!(surface.eval(uv.x, uv.y).dist(curve.eval(t)) <= tol::LINEAR);
            }
            assert!(uvs.windows(2).all(|w| (w[1].x - w[0].x).abs() <= 0.2));
            rims += 1;
        }
        assert_eq!(rims, 4);
    }

    /// Following the same turn of a thread's edge reads the same control points, however many turns
    /// the edge goes on for.
    #[test]
    fn a_step_along_a_helix_costs_the_same_however_long_the_helix() {
        use crate::geom::{BSpline, Cylinder};
        use std::f64::consts::TAU;

        let read = |turns: usize| {
            let at = |a: f64| Point3::new(5.0 * a.cos(), 5.0 * a.sin(), a / TAU);
            let angles: Vec<f64> = (0..=32 * turns).map(|k| TAU * k as f64 / 32.0).collect();
            let points: Vec<Point3> = angles.iter().map(|&a| at(a)).collect();
            let helix = BSpline::interpolate_at(&points, &angles).unwrap();
            let mut b = Brep::new();
            let ends = [points[0], points[32 * turns]].map(|p| b.add_vertex(p));
            let range = (0.0, TAU * turns as f64);
            let edge = b.add_edge(Curve::BSpline(helix), range, ends[0], ends[1]);
            let cylinder = Surface::Cylinder(Cylinder {
                frame: Frame::WORLD,
                radius: 5.0,
            });
            let f = b.add_face(cylinder, false, []);
            let pcurve = PCurve::Projected { seed: Vec2::ZERO };
            let lp = b.add_loop(
                f,
                vec![CoedgeSpec {
                    edge,
                    reversed: false,
                    pcurve,
                }],
            );
            let ts: Vec<f64> = (0..=48).map(|k| TAU * k as f64 / 48.0).collect();
            let before = crate::geom::control_values();
            let uvs = b.coedge_uvs(b.lp(lp).coedges[0], &ts);
            let read = crate::geom::control_values() - before;
            for (&t, &uv) in ts.iter().zip(&uvs) {
                let off = (uv - Vec2::new(t, t / TAU)).norm();
                assert!(off <= 1e-5, "{turns} turns, at {t}: {uv:?}");
            }
            read
        };
        let (short, long) = (read(2), read(64));
        assert!(short > 0);
        assert_eq!(long, short);
    }

    #[test]
    fn periodic_coedge_uv_workloads_match_closed_form_volumes_and_topology() {
        use crate::{
            blend::fillet_edges,
            boolean::{difference, unify, union_all},
            check,
            edit::{Wall, shell},
            measure,
            profile::{NamedSegment as S, Profile},
            step,
            sweep::extrude,
        };
        use std::f64::consts::{FRAC_PI_2, PI};

        let boxed = primitive::block(&Frame::WORLD, Vec3::new(40.0, 20.0, 15.0), "box").unwrap();
        let edges: Vec<_> = boxed.edge_ids().collect();
        let fb = fillet_edges(&boxed, &edges, 3.0, "f").unwrap();
        let top = fb
            .face_ids()
            .find(|&f| {
                let face = fb.face(f);
                matches!(
                    &face.surface,
                    Surface::Plane(p)
                        if (if face.reversed { -p.frame.z } else { p.frame.z }).z > 0.99
                            && p.frame.origin.z > 14.0
                )
            })
            .unwrap();
        let shelled = shell(&fb, &[top], 1.5, Wall::Inward, "sh").unwrap();
        assert!(check::check(&shelled).is_empty());
        assert_eq!(
            (
                shelled.face_count(),
                shelled.edge_ids().count(),
                shelled.vertex_ids().count(),
            ),
            (54, 100, 48)
        );
        // Outer rounded box (9732 + 549π) less inner rounded cavity (7008 + 132.75π) and the
        // 34 × 14 × 1.5 top opening (714).
        let want_shell = 2010.0 + 416.25 * PI;
        assert!(
            (measure::volume(&shelled) - want_shell).abs() <= 1e-6 * want_shell,
            "shell volume {} vs {want_shell}",
            measure::volume(&shelled)
        );

        let (w, h, r) = (40.0, 30.0, 5.0);
        let (a, b) = (w - r, h - r);
        let p = Profile::outline(vec![
            S::line(Vec2::new(r, 0.0), Vec2::new(a, 0.0), "l0"),
            S::arc(Vec2::new(a, r), r, -FRAC_PI_2, FRAC_PI_2, "a0"),
            S::line(Vec2::new(w, r), Vec2::new(w, b), "l1"),
            S::arc(Vec2::new(a, b), r, 0.0, FRAC_PI_2, "a1"),
            S::line(Vec2::new(a, h), Vec2::new(r, h), "l2"),
            S::arc(Vec2::new(r, b), r, FRAC_PI_2, FRAC_PI_2, "a2"),
            S::line(Vec2::new(0.0, b), Vec2::new(0.0, r), "l3"),
            S::arc(Vec2::new(r, r), r, PI, FRAC_PI_2, "a3"),
        ]);
        let base = extrude(&p, &Frame::WORLD, 15.0, "b1").unwrap();
        let boss = extrude(
            &p,
            &Frame::new(Point3::new(0.0, 0.0, 15.0), Vec3::Z, Vec3::X).unwrap(),
            10.0,
            "b2",
        )
        .unwrap();
        let unified = unify(&union_all(&[&base, &boss]).unwrap()).unwrap();
        assert!(check::check(&unified).is_empty());
        assert_eq!(
            (
                unified.face_count(),
                unified.edge_ids().count(),
                unified.vertex_ids().count(),
            ),
            (10, 24, 16)
        );
        let want_unified = 27500.0 + 625.0 * PI;
        assert!(
            (measure::volume(&unified) - want_unified).abs() <= 1e-6 * want_unified,
            "unified volume {} vs {want_unified}",
            measure::volume(&unified)
        );

        let hole = primitive::cylinder(
            &Frame::new(Point3::new(20.0, 10.0, -2.0), Vec3::Z, Vec3::X).unwrap(),
            4.0,
            20.0,
            "h",
        )
        .unwrap();
        let holed = difference(&fb, &hole).unwrap();
        let stp = step::write(&holed, "part").unwrap();
        let imported = step::read(stp.as_bytes(), "imp").unwrap();
        assert!(check::check(&imported.brep).is_empty());
        assert_eq!(imported.bodies.len(), 1);
        assert_eq!(imported.brep.face_count(), 27);
        assert_eq!(
            (
                imported.brep.face_count(),
                imported.brep.edge_ids().count(),
                imported.brep.vertex_ids().count(),
            ),
            (
                holed.face_count(),
                holed.edge_ids().count(),
                holed.vertex_ids().count(),
            )
        );
        let want_holed = 9732.0 + 309.0 * PI;
        assert!(
            (measure::volume(&imported.brep) - want_holed).abs() <= 1e-6 * want_holed,
            "step_read volume {} vs {want_holed}",
            measure::volume(&imported.brep)
        );
    }
}
