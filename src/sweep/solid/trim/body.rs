//! How deep a point lies in a solid of any shape: its distance from the solid's faces, read from
//! a mesh of them where the point is far from them and from the faces themselves where it is
//! near.
//!
//! The mesh stands within its deflection `δ` of the faces, each of its pieces a triangle of a
//! face or a chord of an edge. So with `m` the point's distance from the mesh and `d` its distance
//! from the faces, `m − δ ≤ d ≤ m + δ`. The depth's size is `min(d, max(m − δ, 2δ))`: both `d` and
//! `max(m − δ, 2δ)` change no faster than the point moves, so their lesser does not either; it is
//! never more than `d`; and it is `d` wherever `d ≤ 2δ`, so it is exact near the faces and zero
//! just on them. Where `m ≥ 3δ` it is `m − δ`, which `d` is no less than, and the faces are not
//! asked.
//!
//! Where they are asked, the nearest point of the faces lies within `δ` of a piece no farther from
//! the point than `m + 2δ`: on that piece's face it is a foot of the point on the face's surface
//! that falls in the face, found from the piece by Newton's steps, or else it lies on an edge,
//! which the edges' chords cover. A foot at a face's very boundary is the edge's nearest point
//! too, so the face's loops need only say which side of them a foot clear of them falls.

use std::cell::{Cell, OnceCell, RefCell};
use std::collections::VecDeque;

use crate::{
    boolean::domain::Chains,
    geom::{Curve, Surface, extrusion_near},
    hash::HashMap,
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::{
        self,
        bvh::{Bvh, on_segment, on_triangle},
    },
    rays::Rays,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// A face or an edge of the solid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Part {
    Face(FaceId),
    Edge(EdgeId),
}

/// The nearest point of the faces to a point.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Foot {
    pub at: Point3,
    pub part: Part,
    /// The way of length one the signed distance rises along there: from outside to the foot, from
    /// inside away from it. None beside an edge, within `tol::LINEAR` of it, where the way between
    /// the two is lost in rounding and two faces' ways meet.
    pub up: Option<Vec3>,
}

/// What [`Body::exact_foot`] finds.
struct Near {
    d: f64,
    /// Whether the point stands behind the face its nearest point lies in, where one does.
    behind: Option<bool>,
    foot: Option<(Point3, Part)>,
    /// That face's own normal at the foot, out of the solid.
    out: Option<Vec3>,
}

/// A piece of the mesh.
enum Piece {
    /// A triangle of a face.
    Tri(FaceId, [Point3; 3]),
    /// A chord of an edge.
    Chord(EdgeId, [Point3; 2]),
}

impl Piece {
    /// The face or the edge it is of.
    fn part(&self) -> Part {
        match *self {
            Piece::Chord(edge, _) => Part::Edge(edge),
            Piece::Tri(face, _) => Part::Face(face),
        }
    }

    fn nearest(&self, p: Point3) -> Point3 {
        match self {
            Piece::Tri(_, t) => on_triangle(p, t),
            Piece::Chord(_, s) => on_segment(p, s[0], s[1]),
        }
    }
}

/// The pieces of each face and of each edge by themselves, which stand together among a body's.
struct Runs {
    /// Over each one's box.
    tops: Bvh,
    /// Each one's first piece, and a tree over its pieces from there on.
    own: Vec<(usize, Bvh)>,
    /// Each one's piece nearest the last point asked of, where the next is looked for first.
    last: Vec<Cell<usize>>,
}

impl Runs {
    fn of(pieces: &[Piece], boxes: &[Aabb]) -> Runs {
        let (mut tops, mut own) = (Vec::new(), Vec::new());
        let mut first = 0;
        for run in pieces.chunk_by(|a, b| a.part() == b.part()) {
            let boxes = &boxes[first..first + run.len()];
            let mut all = Aabb::EMPTY;
            boxes.iter().for_each(|b| all.union(b));
            tops.push(all);
            own.push((first, Bvh::of_boxes(boxes.to_vec())));
            first += run.len();
        }
        Runs {
            tops: Bvh::of_boxes(tops),
            last: own.iter().map(|_| Cell::new(0)).collect(),
            own,
        }
    }
}

/// A solid, ready to say how deep it holds each point.
pub(crate) struct Body<'a> {
    b: &'a Brep,
    pieces: Vec<Piece>,
    /// The parameters each chord runs over on its edge, by piece past the triangles.
    spans: Vec<(f64, f64)>,
    /// Over each piece's box, in the pieces' order.
    tree: Bvh,
    /// The piece nearest the last point asked of, where the next is looked for first.
    last: Cell<usize>,
    /// Its faces' and edges' own pieces, found when first asked.
    runs: OnceCell<Runs>,
    /// The middle of each triangle in its face's parameters, by piece, the triangles the first: as it
    /// was meshed, not found on the surface, which may pass through its points a second time
    /// outside the face.
    middles: Vec<Vec2>,
    /// The most the mesh stands off the faces.
    deflection: f64,
    rays: Rays<'a>,
    /// Whether the mesh's triangles close: each side of one is a side of just one other.
    closed: bool,
    /// The last discs of each face's parameters found clear of its loops: the middle, the
    /// radius, and whether the face holds them.
    discs: RefCell<HashMap<FaceId, VecDeque<Disc>>>,
    /// By face index, the face's trims in a tree, made when its first winding is asked.
    chains: Vec<OnceCell<Chains>>,
}

/// What of a body's mesh is near a point ([`Body::meshed_near`]): the nearest pieces with
/// their distances from it, each by its number and that of its face's or edge's among [`Runs`].
pub(crate) struct Meshed {
    near: Vec<(f64, usize, usize)>,
}

/// What [`Body::around`] finds.
pub(crate) type Around = (f64, Vec<(Part, f64, Vec2)>, Vec<(FaceId, f64, Vec2)>);

/// A disc of a face's parameters clear of its loops: its middle, its radius, and the winding of the
/// loops about it.
type Disc = (Vec2, f64, i64);

/// How many discs of a face [`Body::within`] keeps: more are found again more often and take
/// longer to look through. It changes no answer.
const DISCS: usize = 16;

/// The ways [`Body::meshed`] casts its ray, tried in turn: skew to each other and to the axes,
/// so a ray that grazes a side one way does not another.
const WAYS: [[f64; 3]; 3] = [
    [0.531, 0.297, 0.794],
    [-0.713, 0.642, 0.283],
    [0.229, -0.871, 0.434],
];

/// How near a triangle's side, as a share of the triangle, a ray's crossing counts as on it:
/// far above the rounding of the crossing's place, far below any triangle's width.
const GRAZE: f64 = 1e-9;

/// How the ray from a point meets a triangle.
enum Crossing {
    /// It crosses the triangle's plane within the triangle, clear of its sides: ahead of the
    /// point, or behind it.
    Clear(bool),
    /// It crosses the plane clear outside the triangle.
    Missed,
    /// It runs along the plane, or crosses it within rounding of a side.
    Doubtful,
}

/// How the ray from `p` along `d` meets triangle `t`.
fn crossing(p: Point3, d: Vec3, t: &[Point3; 3]) -> Crossing {
    let (side_b, side_c) = (t[1] - t[0], t[2] - t[0]);
    let normal = side_b.cross(side_c);
    let area = normal.dot(normal);
    let approach = d.dot(normal);
    if area == 0.0 {
        return Crossing::Missed;
    }
    if approach.abs() <= GRAZE * d.norm() * area.sqrt() {
        return Crossing::Doubtful;
    }
    let along = (t[0] - p).dot(normal) / approach;
    let from = p + d * along - t[0];
    let u = from.cross(side_c).dot(normal) / area;
    let v = side_b.cross(from).dot(normal) / area;
    let least = u.min(v).min(1.0 - u - v);
    if least > GRAZE {
        Crossing::Clear(along > 0.0)
    } else if least < -GRAZE {
        Crossing::Missed
    } else {
        Crossing::Doubtful
    }
}

/// Whether `pieces`' triangles close: each side of one, by its ends' very coordinates, is a
/// side of just one other.
fn closes(pieces: &[Piece]) -> bool {
    let key = |q: Point3| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()];
    let mut sides: HashMap<([u64; 3], [u64; 3]), usize> = HashMap::default();
    for piece in pieces {
        let Piece::Tri(_, t) = piece else { continue };
        let [p, q, r] = t.map(key);
        for (a, b) in [(p, q), (q, r), (r, p)] {
            *sides.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    !sides.is_empty() && sides.values().all(|&n| n == 2)
}

/// Whether `uv` stand at an end of the surface's parameters, where a projection is held: the nearest
/// point to one that stands past the end. The face ends there too, so its nearest point is one of
/// its edge's, and as at any edge the normal there does not tell the side: past an edge of less than
/// a right angle it says inside for points outside.
fn held_back(s: &Surface, uv: Vec2) -> bool {
    let at = |x: f64, (a, b): (f64, f64)| x <= a || x >= b;
    match s {
        Surface::Nurbs(n) => {
            let (us, vs) = n.domain();
            (n.u_period().is_none() && at(uv.x, us)) || (n.v_period().is_none() && at(uv.y, vs))
        }
        Surface::Extrusion(e) => e.curve.period().is_none() && at(uv.x, e.curve.domain()),
        Surface::Revolution(r) => r.curve.period().is_none() && at(uv.y, r.curve.domain()),
        _ => false,
    }
}

impl<'a> Body<'a> {
    /// `b` meshed, where it can be and rays can be cast at it; else `None`.
    pub(crate) fn of(b: &'a Brep) -> Option<Body<'a>> {
        let rays = Rays::new(b).ok()?;
        let seed = mesh::seed_mesh(b).ok()?;
        let (m, options) = (&seed.mesh, &seed.options);
        let (mut pieces, mut middles) = (Vec::new(), Vec::new());
        for (f, range) in &m.faces {
            for (t, uv) in m.triangles[range.clone()]
                .iter()
                .zip(&seed.placed[range.clone()])
            {
                pieces.push(Piece::Tri(*f, t.map(|i| m.positions[i as usize])));
                middles.push((uv[0] + uv[1] + uv[2]) * (1.0 / 3.0));
            }
        }
        let mut spans = Vec::new();
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let Some(c) = &edge.curve else { continue };
            let ts = mesh::edge_params(c, edge.range.0, edge.range.1, options);
            for w in ts.windows(2) {
                pieces.push(Piece::Chord(e, [c.eval(w[0]), c.eval(w[1])]));
                spans.push((w[0], w[1]));
            }
        }
        if pieces.is_empty() {
            return None;
        }
        let boxes = pieces
            .iter()
            .map(|piece| {
                let mut bb = Aabb::EMPTY;
                match piece {
                    Piece::Tri(_, t) => t.iter().for_each(|&q| bb.add(q)),
                    Piece::Chord(_, s) => s.iter().for_each(|&q| bb.add(q)),
                }
                bb
            })
            .collect();
        let faces = b.face_ids().map(|f| f.index() + 1).max().unwrap_or(0);
        Some(Body {
            b,
            chains: (0..faces).map(|_| OnceCell::new()).collect(),
            middles,
            spans,
            closed: closes(&pieces),
            pieces,
            tree: Bvh::of_boxes(boxes),
            runs: OnceCell::new(),
            last: Cell::new(0),
            deflection: options.linear,
            rays,
            discs: RefCell::default(),
        })
    }

    /// Whether the mesh's triangles close, so that [`Body::meshed`] is asked.
    #[cfg(test)]
    pub(crate) fn closed(&self) -> bool {
        self.closed
    }

    /// How deep `p` lies in the solid, more than zero inside and less outside: no farther from
    /// zero than its distance from the faces, that distance within twice the mesh's deflection of
    /// them, and no faster to change than `p` moves. Within the linear tolerance of an edge, where
    /// neither a ray nor a face tells the side, it is zero.
    pub(crate) fn depth(&self, p: Point3) -> f64 {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let coarse = self.coarse(p);
        let delta = self.deflection;
        let (size, apart, behind) = if coarse >= 3.0 * delta {
            (coarse - delta, coarse - delta, None)
        } else {
            let (d, behind) = self.exact(p, &bb, coarse);
            (d.min(2.0 * delta), d, behind)
        };
        match self.side(p, apart, behind) {
            Some(true) => size,
            Some(false) => -size,
            None => 0.0,
        }
    }

    /// The distance of the mesh from `p`.
    pub(crate) fn coarse(&self, p: Point3) -> f64 {
        let near = Cell::new((f64::INFINITY, 0));
        let away = |j: usize| {
            let d = p.dist(self.pieces[j].nearest(p));
            if d < near.get().0 {
                near.set((d, j));
            }
            d
        };
        // The piece nearest the last point is seldom far from this one's: nothing farther is looked at.
        let first = away(self.last.get());
        let d = self.tree.nearest_to(p, first, away);
        self.last.set(near.get().1);
        d
    }

    /// The most the mesh stands off the faces.
    pub(crate) fn deflection(&self) -> f64 {
        self.deflection
    }

    /// The parameter of a foot of `p` on the edge `e`, that near its chord `j`, `gap` from `p`, and how
    /// far it is. The edge has a point within the deflection of the chord's nearest, so a foot Newton's
    /// method comes to from there that is no farther than that is the chord's own; else the
    /// edge's nearest is searched for.
    fn on_chord(&self, p: Point3, j: usize, e: EdgeId, gap: f64) -> Option<(f64, f64)> {
        let edge = self.b.edge(e);
        let c = edge.curve.as_ref()?;
        let range = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        let far = |t: f64| (t, p.dist(c.eval(t)));
        if let (
            Curve::BSpline(_) | Curve::Intersection(_) | Curve::Nurbs(_),
            Piece::Chord(_, [a, b]),
        ) = (c, &self.pieces[j])
        {
            let (d, (t0, t1)) = (*b - *a, self.spans[j - self.middles.len()]);
            let share = ((p - *a).dot(d) / d.norm2()).clamp(0.0, 1.0);
            let share = if share.is_nan() { 0.0 } else { share };
            let foot = far(c.foot_from(p, t0 + (t1 - t0) * share, range));
            if foot.1 <= gap + self.deflection {
                return Some(foot);
            }
        }
        Some(far(c.project(p, range.0, range.1)))
    }

    /// Whether the solid holds `p`, which is no nearer the faces than `apart`; `behind` is the
    /// side its nearest face tells, where one does. Nothing where no way tells.
    ///
    /// A point whose nearest point of the faces lies within a face is on the side of that face it
    /// stands on: the way between the two crosses no face. A point farther from the faces than
    /// the mesh's deflection is asked of the mesh, where that is closed (see [`Body::meshed`]).
    /// Any other is asked of rays.
    fn side(&self, p: Point3, apart: f64, behind: Option<bool>) -> Option<bool> {
        if behind.is_some() {
            return behind;
        }
        if self.closed
            && apart > self.deflection
            && let Some(inside) = self.meshed(p)
        {
            return Some(inside);
        }
        self.rays.holds(p)
    }

    /// Whether the mesh holds `p`, a point farther from the faces than the mesh's deflection:
    /// whether the solid does.
    ///
    /// Each point of the mesh is a point of the faces moved by no more than the deflection, so
    /// sliding the faces onto the mesh along those moves never carries them through `p`, and a
    /// closed surface winds as often about a point it is slid without crossing. The mesh, closed,
    /// winds about `p` as the solid's surface does, and a ray from `p` crosses it an odd number
    /// of times just where it winds. A ray that passes within rounding of a triangle's side or
    /// runs along a triangle counts nothing: another is tried, and nothing is said where every
    /// one does.
    pub(crate) fn meshed(&self, p: Point3) -> Option<bool> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut along = Vec::new();
        'ways: for way in WAYS {
            let d = Vec3::new(way[0], way[1], way[2]);
            self.tree.along_line(&bb, d, &mut along);
            let mut crossings = 0;
            for &j in &along {
                let Piece::Tri(_, t) = &self.pieces[j] else {
                    continue;
                };
                match crossing(p, d, t) {
                    Crossing::Clear(ahead) => crossings += ahead as usize,
                    Crossing::Missed => {}
                    Crossing::Doubtful => continue 'ways,
                }
            }
            return Some(crossings % 2 == 1);
        }
        None
    }

    /// Whether the parameters `uv` of face `f`'s surface fall in the face: as
    /// [`DomainOf::inside_image`](crate::boolean::domain::DomainOf::inside_image) says, where the
    /// windings of its loops about all the images of them sum to other than zero.
    pub(crate) fn within(&self, f: FaceId, uv: Vec2) -> bool {
        let images = self.rays.domain(f).images(uv);
        images.into_iter().map(|q| self.winding(f, q)).sum::<i64>() != 0
    }

    /// The winding of face `f`'s loops about its parameters `q`. It comes with a disc about them no loop
    /// enters, where it is the same: the last few discs of each face are kept.
    fn winding(&self, f: FaceId, q: Vec2) -> i64 {
        let mut discs = self.discs.borrow_mut();
        let kept = discs.entry(f).or_default();
        if let Some(&(_, _, winding)) = kept.iter().find(|&&(c, r, _)| (q - c).norm() < r) {
            return winding;
        }
        let dom = self.rays.domain(f);
        let chains = self.chains[f.index()].get_or_init(|| dom.chains());
        let (winding, clear) = dom.winding_by(chains, q);
        if clear > 0.0 {
            if kept.len() == DISCS {
                kept.pop_front();
            }
            kept.push_back((q, clear, winding));
        }
        winding
    }

    /// Whether face `f` holds its surface's parameters `uv`, and a radius about them in the
    /// parameters within which no trim passes (none where they lie on one).
    pub(crate) fn within_clear(&self, f: FaceId, uv: Vec2) -> (bool, f64) {
        let dom = self.rays.domain(f);
        match dom.images(uv)[..] {
            [only] => {
                let (w, clear) = dom.winding_clear(only);
                (w != 0, clear)
            }
            _ => (dom.inside_image(uv).is_some(), 0.0),
        }
    }

    /// The distance `d` of `p` from the faces, and every face and edge within `reach(d)` of it, with
    /// its distance and its foot's parameters, an edge's as the first of two: a face by the nearest foot
    /// of `p` on its surface. Where that falls outside the face, the face is among the last list's, with
    /// the foot's distance and parameters: its nearest point is then on its edges, or at another foot.
    pub(crate) fn around(&self, p: Point3, reach: &dyn Fn(f64) -> f64) -> Around {
        self.around_from(p, self.meshed_near(p, self.coarse(p), reach), reach)
    }

    /// The nearest piece of the mesh of each face and each edge with one that may be within `reach(d)`
    /// of `p`, `d` the distance of `p` from the faces, the nearest first.
    /// `coarse` is the mesh's ([`Body::coarse`]).
    pub(crate) fn meshed_near(&self, p: Point3, coarse: f64, reach: &dyn Fn(f64) -> f64) -> Meshed {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let most = self.reached(coarse, reach);
        let runs = self
            .runs
            .get_or_init(|| Runs::of(&self.pieces, self.tree.boxes()));
        let mut some = Vec::new();
        runs.tops.within(&bb, most, &mut some);
        let mut near: Vec<(f64, usize, usize)> = (some.into_iter())
            .map(|k| {
                let (first, tree) = &runs.own[k];
                let mut best = (f64::INFINITY, 0, k);
                let mut away = |j: usize| {
                    let j = first + j;
                    let d = p.dist(self.pieces[j].nearest(p));
                    if d < best.0 || d == best.0 && j < best.1 {
                        best = (d, j, k);
                    }
                    d
                };
                let from = away(runs.last[k].get()).min(most);
                tree.nearest_to(p, from, away);
                runs.last[k].set(best.1 - first);
                best
            })
            .filter(|x| x.0 <= most)
            .collect();
        near.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        Meshed { near }
    }

    /// How far from a point the mesh is `coarse` from a piece may be whose face or edge is within
    /// `reach(d)` of it, `d` that of the faces.
    fn reached(&self, coarse: f64, reach: &dyn Fn(f64) -> f64) -> f64 {
        reach(coarse + self.deflection) + self.deflection
    }

    /// The two edges `of` tells among `near` that the mesh has nearest the point `p` it is about, with
    /// their distances from it.
    pub(crate) fn edges_from(
        &self,
        p: Point3,
        near: &Meshed,
        of: &dyn Fn(EdgeId) -> bool,
    ) -> Vec<(EdgeId, f64)> {
        (near.near.iter())
            .filter_map(|x| match self.pieces[x.1].part() {
                Part::Edge(e) if of(e) => Some((e, self.on_run(p, e, x)?.1)),
                _ => None,
            })
            .take(2)
            .collect()
    }

    /// The parameter of the point of the edge `e` nearest `p`, and how far it is, from the nearest of
    /// its chords, as [`Meshed`] has it: every chord that may be as near is asked.
    fn on_run(
        &self,
        p: Point3,
        e: EdgeId,
        &(gap, j, k): &(f64, usize, usize),
    ) -> Option<(f64, f64)> {
        let mut best = self.on_chord(p, j, e, gap)?;
        let (first, tree) = &self.runs.get()?.own[k];
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut others = Vec::new();
        tree.within(&bb, best.1 + self.deflection, &mut others);
        for i in others.into_iter().map(|i| first + i).filter(|&i| i != j) {
            let gap = p.dist(self.pieces[i].nearest(p));
            if gap - self.deflection < best.1
                && let Some(x) = self.on_chord(p, i, e, gap)
                && x.1 < best.1
            {
                best = x;
            }
        }
        Some(best)
    }

    /// [`Body::around`], from what [`Body::meshed_near`] gives of the same point and reach.
    pub(crate) fn around_from(
        &self,
        p: Point3,
        Meshed { near }: Meshed,
        reach: &dyn Fn(f64) -> f64,
    ) -> Around {
        let delta = self.deflection;
        let mut all: Vec<(Part, f64, Vec2)> = Vec::new();
        let mut aside = Vec::new();
        for x in near {
            let (gap, j, _) = x;
            let part = self.pieces[j].part();
            match &self.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(*f).surface;
                    let hint = self.middles[j];
                    // From the face's nearest piece Newton's method comes to its nearest foot, no
                    // farther than the piece and the deflection; else that is searched for.
                    let quick = match s {
                        Surface::Nurbs(n) => Some(n.project_onward(p, hint)),
                        Surface::Extrusion(e) => extrusion_near(e, p, hint.x),
                        _ => None,
                    };
                    let far = |uv: Vec2| p.dist(s.eval(uv.x, uv.y));
                    let uv = quick
                        .filter(|&uv| far(uv) <= gap + delta)
                        .unwrap_or_else(|| s.project_near(p, hint));
                    if self.within(*f, uv) {
                        all.push((part, far(uv), uv));
                    } else {
                        aside.push((*f, far(uv), uv));
                    }
                }
                Piece::Chord(e, _) => {
                    let own = self.on_run(p, *e, &x);
                    all.extend(own.map(|(t, d)| (part, d, Vec2::new(t, 0.0))));
                }
            }
        }
        let d = all.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        let within = reach(d);
        all.retain(|x| x.1 <= within);
        (d, all, aside)
    }

    /// The parameters of a foot of `p` on face `f`'s surface from the face's piece `j`, a
    /// triangle `gap` from `p`. The face has a point within the deflection of the piece's
    /// nearest, so a foot Newton's method settles on from the piece that is no farther than that
    /// is the piece's own; else the surface's nearest foot is searched for.
    fn foot_by(&self, p: Point3, j: usize, f: FaceId, gap: f64) -> Vec2 {
        let s = &self.b.face(f).surface;
        let hint = self.middles[j];
        let quick = match s {
            Surface::Nurbs(n) => n.foot_from(p, hint),
            Surface::Extrusion(e) => extrusion_near(e, p, hint.x),
            _ => None,
        };
        quick
            .filter(|uv| p.dist(s.eval(uv.x, uv.y)) <= gap + self.deflection)
            .unwrap_or_else(|| s.project_near(p, hint))
    }

    /// Every face and edge whose distance from `p` is within `within` of the nearest's, with its
    /// distance: an edge by its curve's nearest point, a face by a foot of `p` on its surface
    /// that falls in the face or within `within` of its trims in the parameters. Each is found
    /// from the mesh's pieces within `within` and twice the deflection of the nearest piece,
    /// which holds every face and edge that near (see [`Body::exact`]).
    pub(crate) fn near_parts(&self, p: Point3, within: f64) -> Vec<(Part, f64)> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let coarse = self.coarse(p);
        // The nearest first: a piece whose face or edge has a point found that is nearer than any the
        // piece stands for is not asked.
        let near = self.by_distance(p, &bb, coarse + 2.0 * self.deflection + within);
        // Each with its distance and a piece of it.
        let mut all: Vec<(Part, f64, usize)> = Vec::new();
        for (gap, j) in near {
            let part = self.pieces[j].part();
            let known = all.iter().position(|x| x.0 == part);
            if known.is_some_and(|k| all[k].1 <= gap - self.deflection) {
                continue;
            }
            let d = match self.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(f).surface;
                    let uv = s.project_near(p, self.middles[j]);
                    (self.holds_near(f, uv, within)).then(|| p.dist(s.eval(uv.x, uv.y)))
                }
                Piece::Chord(e, _) => self.on_chord(p, j, e, gap).map(|x| x.1),
            };
            match (known, d) {
                (Some(k), Some(d)) => all[k].1 = all[k].1.min(d),
                (None, Some(d)) => all.push((part, d, j)),
                (_, None) => {}
            }
        }
        let least = all.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        all.retain(|x| x.1 <= least + within);
        // In the pieces' order, in which those of one face or edge stand together.
        all.sort_unstable_by_key(|x| x.2);
        all.into_iter().map(|x| (x.0, x.1)).collect()
    }

    /// Whether face `f` holds its surface's parameters `uv`, or a trim passes within `within` of them.
    fn holds_near(&self, f: FaceId, uv: Vec2, within: f64) -> bool {
        let dom = self.rays.domain(f);
        if let [only] = dom.images(uv)[..] {
            // The radius the tree gives is no more than the trims leave.
            let chains = self.chains[f.index()].get_or_init(|| dom.chains());
            let (winding, clear) = dom.winding_by(chains, only);
            if winding != 0 || clear > within {
                return winding != 0;
            }
        }
        let (inside, clear) = self.within_clear(f, uv);
        inside || clear <= within
    }

    /// The distance of `p` from the faces, where the mesh is `coarse` from it; and, where its
    /// nearest point is within a face and not `p` itself, whether `p` stands behind that face,
    /// on the solid's side of it.
    fn exact(&self, p: Point3, bb: &Aabb, coarse: f64) -> (f64, Option<bool>) {
        let near = self.exact_foot(p, bb, coarse);
        (near.d, near.behind)
    }

    /// The signed distance of `p` from the faces, more than zero inside, and the nearest point
    /// of the faces and its part, where `p` lies within `radius` of the faces. Farther off, the
    /// mesh's bound `±(m − δ)` stands in, which is more than `radius` from zero, and no point is
    /// given. Within the linear tolerance of an edge, where no way tells the side, the distance
    /// is given as zero.
    pub(crate) fn nearest_within(&self, p: Point3, radius: f64) -> (f64, Option<(Point3, Part)>) {
        let (d, foot) = self.foot_within(p, radius);
        (d, foot.map(|f| (f.at, f.part)))
    }

    /// [`Body::nearest_within`], with the way the distance rises too.
    pub(crate) fn foot_within(&self, p: Point3, radius: f64) -> (f64, Option<Foot>) {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let coarse = self.coarse(p);
        let delta = self.deflection;
        let near = if coarse - delta > radius {
            Near {
                d: coarse - delta,
                behind: None,
                foot: None,
                out: None,
            }
        } else {
            self.exact_foot(p, &bb, coarse)
        };
        // On the faces there is no side to ask.
        let side = (near.d > 0.0).then(|| self.side(p, near.d, near.behind));
        let d = match side.flatten() {
            Some(true) => near.d,
            Some(false) => -near.d,
            None => 0.0,
        };
        let foot = near.foot.map(|(at, part)| Foot {
            at,
            part,
            up: match near.out {
                Some(out) => Some(-out),
                None => (d.abs() > tol::LINEAR).then(|| (p - at) / d),
            },
        });
        (d, foot)
    }

    /// [`Body::nearest_within`] at any distance, without its shortcuts: every face's nearest foot
    /// is asked, from each of its pieces that could hold the nearest point, with every one of its
    /// trims, and every edge's.
    #[cfg(test)]
    pub(super) fn nearest_of_all(&self, p: Point3) -> f64 {
        let away = |j: usize| p.dist(self.pieces[j].nearest(p));
        let coarse = (0..self.pieces.len())
            .map(away)
            .fold(f64::INFINITY, f64::min);
        let mut best = f64::INFINITY;
        for j in 0..self.pieces.len() {
            if away(j) > coarse + 2.0 * self.deflection {
                continue;
            }
            if let Piece::Tri(f, _) = &self.pieces[j] {
                let s = &self.b.face(*f).surface;
                let uv = s.project_near(p, self.middles[j]);
                let dom = self.rays.domain(*f);
                if dom.inside_image(uv).is_some() {
                    best = best.min(p.dist(s.eval(uv.x, uv.y)));
                }
            }
        }
        let edges = self.b.edge_ids().filter_map(|e| self.on_edge(e, p));
        best = edges.map(|at| p.dist(at)).fold(best, f64::min);
        match self.rays.holds(p) {
            Some(true) => best,
            Some(false) => -best,
            None => 0.0,
        }
    }

    /// The nearest edge to `p` of those within `within` of it.
    pub(crate) fn edge_within(&self, p: Point3, within: f64) -> Option<(EdgeId, f64)> {
        let mut bb = Aabb::EMPTY;
        bb.add(p);
        let mut near = Vec::new();
        self.tree.within(&bb, within + self.deflection, &mut near);
        near.sort_unstable();
        let mut asked: Vec<EdgeId> = Vec::new();
        let mut best: Option<(EdgeId, f64)> = None;
        for j in near {
            let Piece::Chord(e, _) = &self.pieces[j] else {
                continue;
            };
            if asked.contains(e) {
                continue;
            }
            asked.push(*e);
            let Some(at) = self.on_edge(*e, p) else {
                continue;
            };
            let d = p.dist(at);
            if d <= within && best.is_none_or(|b| d < b.1) {
                best = Some((*e, d));
            }
        }
        best
    }

    /// The nearest point of edge `e` to `p`.
    fn on_edge(&self, e: EdgeId, p: Point3) -> Option<Point3> {
        let edge = self.b.edge(e);
        let c = edge.curve.as_ref()?;
        let (t0, t1) = (
            edge.range.0.min(edge.range.1),
            edge.range.0.max(edge.range.1),
        );
        Some(c.eval(c.project(p, t0, t1)))
    }

    /// The nearest point to `p` of the edges faces `f` and `g` share, and its edge.
    pub(crate) fn between(&self, [f, g]: [FaceId; 2], p: Point3) -> Option<(Point3, EdgeId)> {
        let loops = self.b.face(f).loops.iter();
        loops
            .flat_map(|&lp| &self.b.lp(lp).coedges)
            .map(|&c| self.b.coedge(c).edge)
            .filter(|&e| self.beside(e).any(|h| h == g))
            .filter_map(|e| Some((self.on_edge(e, p)?, e)))
            .min_by(|x, y| p.dist(x.0).total_cmp(&p.dist(y.0)))
    }

    /// The faces that use edge `e`.
    fn beside(&self, e: EdgeId) -> impl Iterator<Item = FaceId> + '_ {
        (self.b.edge_uses(e).iter()).map(|&c| self.b.coedge_face(c))
    }

    /// The normals into the solid at `at`, a point of `part`: of the face, or of each face beside
    /// the edge.
    pub(crate) fn inward(&self, part: Part, at: Point3) -> Vec<Vec3> {
        let faces: Vec<FaceId> = match part {
            Part::Face(f) => vec![f],
            Part::Edge(e) => self.beside(e).collect(),
        };
        let normal = |f: FaceId| {
            let face = self.b.face(f);
            let uv = face.surface.project(at);
            let n = face.surface.normal(uv.x, uv.y);
            if face.reversed { n } else { -n }
        };
        faces.into_iter().map(normal).collect()
    }

    /// The pieces whose boxes come within `reach` of `bb`, the box of `p`: how far each is from `p`, the
    /// nearest first, and of those as far the first.
    fn by_distance(&self, p: Point3, bb: &Aabb, reach: f64) -> Vec<(f64, usize)> {
        let mut found = Vec::new();
        self.tree.within(bb, reach, &mut found);
        found.sort_unstable();
        let far = |j: usize| (p.dist(self.pieces[j].nearest(p)), j);
        let mut out: Vec<_> = found.into_iter().map(far).collect();
        out.sort_by(|x, y| x.0.total_cmp(&y.0));
        out
    }

    /// [`Body::exact`], with the nearest point found and its part.
    fn exact_foot(&self, p: Point3, bb: &Aabb, coarse: f64) -> Near {
        let mut foot = None;
        // Nearest piece first: a face or an edge is no nearer than its piece, less the
        // deflection, so once a foot is found the pieces past it by that much are not asked.
        let near = self.by_distance(p, bb, coarse + 2.0 * self.deflection);
        let mut best = f64::INFINITY;
        let (mut behind, mut out) = (None, None);
        // The feet already weighed on each face.
        let mut feet: Vec<(FaceId, Vec2)> = Vec::new();
        for &(gap, j) in &near {
            if gap - self.deflection >= best {
                break;
            }
            match &self.pieces[j] {
                Piece::Tri(f, _) => {
                    let s = &self.b.face(*f).surface;
                    let uv = self.foot_by(p, j, *f, gap);
                    if feet.iter().any(|&(g, w)| g == *f && w == uv) {
                        continue;
                    }
                    feet.push((*f, uv));
                    let q = s.eval(uv.x, uv.y);
                    let d = p.dist(q);
                    if d < best && self.within(*f, uv) {
                        best = d;
                        foot = Some((q, Part::Face(*f)));
                        let face = self.b.face(*f);
                        let n = s.normal(uv.x, uv.y);
                        let n = if face.reversed { -n } else { n };
                        let along = (p - q).dot(n);
                        let clear = !held_back(s, uv);
                        behind = (along != 0.0 && clear).then_some(along < 0.0);
                        out = clear.then_some(n);
                    }
                }
                Piece::Chord(e, _) => {
                    let edge = self.b.edge(*e);
                    if let (Some((t, d)), Some(c)) = (self.on_chord(p, j, *e, gap), &edge.curve)
                        && d < best
                    {
                        best = d;
                        (behind, out) = (None, None);
                        foot = Some((c.eval(t), Part::Edge(*e)));
                    }
                }
            }
        }
        // A piece in reach answers, but for a foot rounding puts just off its face beside an
        // edge rounding puts just out of reach: the mesh's bound stands in.
        if best.is_finite() {
            Near {
                d: best,
                behind,
                foot,
                out,
            }
        } else {
            Near {
                d: (coarse - self.deflection).max(0.0),
                behind: None,
                foot: None,
                out: None,
            }
        }
    }
}
