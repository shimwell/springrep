//! A parameter plane of the sweep as a graph, and each of its regions made a face of the result:
//! the surface fitted to where the plane's points are carried, its loops trims along the pieces the
//! region's links stand for, and its side the one the body's outward normal there faces.

use crate::hash::HashMap;
use std::collections::BTreeSet;
use std::rc::Rc;

use super::graph::{self, Link, Region};
use super::{Ctx, fit};
use crate::{
    Error, Result,
    boolean::{
        domain::{Trim, UvMap},
        sew::OutFace,
    },
    geom::{BSpline, Curve, Surface},
    math::{Point3, Transform, Vec2, Vec3},
    topo::{
        FaceName,
        pcurve::{Extent, extent, fit_spline, fit_spline_within},
    },
};

/// What a link stands for: a piece of the result, run along its parameter from the link's first
/// node or against it; or a piece run along its parameter `p` from the first node, whose point in
/// the plane is `origin + p·dir`.
#[derive(Clone, Copy, Debug)]
pub(super) enum Along {
    Piece(usize, bool),
    Line {
        piece: usize,
        origin: Vec2,
        dir: Vec2,
    },
}

/// A graph in a plane of parameters: nodes, each a vertex of the result or a corner of the plane,
/// and links between them. `scale` is the plane's extent each way.
pub(super) struct Plane {
    pub nodes: Vec<Vec2>,
    pub ids: Vec<Option<usize>>,
    pub links: Vec<Link>,
    pub along: Vec<Along>,
    /// Whether each link's points are its side exactly, a straight segment of the plane between
    /// each two: a span end's line of one instant. Every other side is a curve the points sample.
    pub exact: Vec<bool>,
    scale: Vec2,
    by_id: HashMap<usize, Vec<usize>>,
    /// Whether the plane is an edge's, whose sweep is a cross-cap at each pinch on it.
    pub pinched: bool,
}

impl Plane {
    pub(super) fn scale(&self) -> Vec2 {
        self.scale
    }

    pub(super) fn new(scale: Vec2) -> Plane {
        Plane {
            nodes: Vec::new(),
            ids: Vec::new(),
            links: Vec::new(),
            along: Vec::new(),
            exact: Vec::new(),
            scale,
            by_id: HashMap::default(),
            pinched: false,
        }
    }

    /// The node at `p` for vertex `id` of the result: one for each place in the plane the vertex
    /// is at (a vertex on a seam is at two).
    pub(super) fn node(&mut self, p: Vec2, id: Option<usize>) -> usize {
        let near =
            |q: Vec2| (q.x - p.x).abs() / self.scale.x + (q.y - p.y).abs() / self.scale.y <= 1e-6;
        if let Some(i) = id
            && let Some(&k) = self
                .by_id
                .get(&i)
                .and_then(|l| l.iter().find(|&&k| near(self.nodes[k])))
        {
            return k;
        }
        self.nodes.push(p);
        self.ids.push(id);
        let k = self.nodes.len() - 1;
        if let Some(i) = id {
            self.by_id.entry(i).or_default().push(k);
        }
        k
    }

    pub(super) fn link(&mut self, a: usize, b: usize, pts: Vec<Vec2>, along: Along) {
        self.link_as(a, b, pts, along, false);
    }

    /// [`Plane::link`], `exact` where the points are the side exactly ([`Plane::exact`]).
    pub(super) fn link_as(
        &mut self,
        a: usize,
        b: usize,
        pts: Vec<Vec2>,
        along: Along,
        exact: bool,
    ) {
        if a == b && pts.len() <= 2 {
            return;
        }
        self.links.push(Link { a, b, pts });
        self.along.push(along);
        self.exact.push(exact);
    }

    pub(super) fn regions(&self, reach: f64) -> Result<Vec<Region>> {
        graph::regions(&self.nodes, &self.links, reach)
    }

    pub(super) fn inside(&self, region: &Region, reach: f64) -> Option<Vec2> {
        graph::inside(&self.links, region, reach)
    }
}

/// Where a plane's points are carried, and the surface through them.
pub(super) struct Sheet<'a> {
    pub surface: Surface,
    pub map: &'a dyn Fn(Vec2) -> Point3,
}

/// The surface through `map` over the links of `plane` that stand for pieces, one for every face of
/// the plane so the faces of one curve's sweep lie on one surface.
/// `care` says where in the plane the surface must follow the map: off it, the map may run away.
pub(super) fn sheet<'a>(
    ctx: &Ctx,
    plane: &Plane,
    map: &'a dyn Fn(Vec2) -> Point3,
    care: &dyn Fn(Vec2) -> bool,
) -> Result<Sheet<'a>> {
    let all: Vec<usize> = (0..plane.links.len()).collect();
    sheet_over(ctx, plane, &all, map, care)
}

/// [`sheet`] of an edge's sweep, `map` carrying `curve` by `pose`: where the curve evaluates a
/// spline, rational or not, the surface that is the map exactly along the curve
/// ([`fit::carried`], [`fit::carried_rational`]).
pub(super) fn sheet_carried<'a>(
    ctx: &Ctx,
    plane: &Plane,
    map: &'a dyn Fn(Vec2) -> Point3,
    curve: &Curve,
    pose: &dyn Fn(f64) -> Transform,
) -> Result<Sheet<'a>> {
    if let Some((lo, hi)) = span(plane, &(0..plane.links.len()).collect::<Vec<_>>()) {
        let (sites, drops) = (sites(plane), drops(ctx, plane));
        let surface = match (curve.spline(), curve) {
            (Some(c), _) => fit::carried(c, pose, lo, hi, &sites, &drops)?,
            (None, Curve::Nurbs(c)) => fit::carried_rational(c, pose, lo, hi, &sites, &drops)?,
            _ => None,
        };
        if let Some(surface) = surface {
            return Ok(Sheet { surface, map });
        }
    }
    sheet(ctx, plane, map, &|_| true)
}

/// The surface through `map` over `region` of `plane` alone, where the map runs off over the
/// rest of the plane, or where the face is cut where its sweep folds.
pub(super) fn sheet_of<'a>(
    ctx: &Ctx,
    plane: &Plane,
    region: &Region,
    map: &'a dyn Fn(Vec2) -> Point3,
    care: &dyn Fn(Vec2) -> bool,
) -> Result<Sheet<'a>> {
    let links: Vec<usize> = region.loops.iter().flatten().map(|x| x.0).collect();
    sheet_over(ctx, plane, &links, map, care)
}

/// [`sheet_of`] over at least the box `(lo, hi)` of the plane, which [`outgrown`] gives.
pub(super) fn sheet_holding<'a>(
    ctx: &Ctx,
    plane: &Plane,
    map: &'a dyn Fn(Vec2) -> Point3,
    care: &dyn Fn(Vec2) -> bool,
    (lo, hi): (Vec2, Vec2),
) -> Result<Sheet<'a>> {
    let (sites, drops) = (sites(plane), drops(ctx, plane));
    Ok(Sheet {
        surface: fit::surface(map, lo, hi, ctx.size, &|q, _| care(q), &sites, &drops)?,
        map,
    })
}

/// The plane's nodes where its map drops rank, at a cusp of the envelope.
fn drops(ctx: &Ctx, plane: &Plane) -> Vec<Vec2> {
    plane
        .nodes
        .iter()
        .zip(&plane.ids)
        .filter(|(_, id)| plane.pinched && id.is_some_and(|v| ctx.pinches.contains(&v)))
        .map(|(q, _)| *q)
        .collect()
}

/// Where the fitted surface of `face` is too small for its loops, the box of the plane that holds
/// them, to fit it again over. The surface spans the box of the points its region's links pass
/// through, but a spline parameter curve between them may run past it: it is fitted to its curve
/// in space, and near a fold, where the map nearly drops rank, its parameters move along the map's
/// kernel at no cost there. Off its domain a B-spline surface is no surface, and a reader finds
/// the edge off its face. A spline lies in the hull of its control points, so the box that holds
/// theirs holds it. Periodic parameters are left as they are, and so is a box a curve leaves by
/// no more than a billionth of it, as an end interpolated at its side does by rounding: a face
/// refitted alone no longer shares the surface of the regions beside it. The box returned reaches
/// past each side the curves cross by as far again, so that the next fit, which moves them by less
/// than this one moved the surface, lands inside it with room left rather than on its edge.
pub(super) fn outgrown(face: &OutFace) -> Option<(Vec2, Vec2)> {
    let Surface::Nurbs(n) = &face.surface else {
        return None;
    };
    let ((u0, u1), (v0, v1)) = n.domain();
    let own = (Vec2::new(u0, v0), Vec2::new(u1, v1));
    let mut wide = own;
    for t in face.loops.iter().flatten() {
        if let UvMap::Spline(s) = &t.map {
            widen(&mut wide, s);
        }
    }
    let (mut lo, mut hi) = wide;
    let periodic = (
        face.surface.u_period().is_some(),
        face.surface.v_period().is_some(),
    );
    if periodic.0 {
        (lo.x, hi.x) = (u0, u1);
    }
    if periodic.1 {
        (lo.y, hi.y) = (v0, v1);
    }
    let (eu, ev) = (1e-9 * (u1 - u0), 1e-9 * (v1 - v0));
    let grown = lo.x < u0 - eu || hi.x > u1 + eu || lo.y < v0 - ev || hi.y > v1 + ev;
    grown.then(|| past(own, (lo, hi)))
}

/// How many times a surface may be fitted again over a box widened to hold its curves.
pub(in crate::sweep::solid) const AGAIN: usize = 3;

/// Widens a box of parameters to hold the parameter curve `s`, which lies in its control points' hull.
pub(in crate::sweep::solid) fn widen((lo, hi): &mut Extent, s: &BSpline) {
    for p in s.control_points() {
        let q = Vec2::new(p.x, p.y);
        (*lo, *hi) = (lo.min(q), hi.max(q));
    }
}

/// The box `wide`, which holds the box `own`, moved past each side of that by twice as far as it is.
pub(in crate::sweep::solid) fn past(own: Extent, wide: Extent) -> Extent {
    (wide.0 + (wide.0 - own.0), wide.1 + (wide.1 - own.1))
}

/// The plane's nodes that are vertices of the result: the surface passes through each exactly.
fn sites(plane: &Plane) -> Vec<Vec2> {
    plane
        .nodes
        .iter()
        .zip(&plane.ids)
        .filter(|(_, id)| id.is_some())
        .map(|(q, _)| *q)
        .collect()
}

fn sheet_over<'a>(
    ctx: &Ctx,
    plane: &Plane,
    links: &[usize],
    map: &'a dyn Fn(Vec2) -> Point3,
    care: &dyn Fn(Vec2) -> bool,
) -> Result<Sheet<'a>> {
    let Some(box_) = span(plane, links) else {
        return Err(Error::Numerical("a face of a sweep spans nothing".into()));
    };
    sheet_holding(ctx, plane, map, care, box_)
}

/// The box of the points `links` of `plane` pass through, `None` where it has no width or height.
fn span(plane: &Plane, links: &[usize]) -> Option<(Vec2, Vec2)> {
    let mut lo = Vec2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    for &k in links {
        for p in &plane.links[k].pts {
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
    }
    (hi.x > lo.x && hi.y > lo.y).then_some((lo, hi))
}

/// The face `region` of `plane` makes on `sheet`, its outside the way `outward` points at the
/// region's point `at`, and whether it folds back on itself.
pub(super) fn face(
    ctx: &Ctx,
    plane: &Plane,
    region: &Region,
    sheet: &Sheet,
    at: Vec2,
    outward: Vec3,
    feature: &str,
) -> Result<(OutFace, bool)> {
    let (surface, map) = (sheet.surface.clone(), sheet.map);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for &(k, _) in region.loops.iter().flatten() {
        for p in &plane.links[k].pts {
            lo = lo.min(p.y);
            hi = hi.max(p.y);
        }
    }
    let h = Vec2::new(1e-6 * plane.scale().x, 1e-6 * (hi - lo).max(1e-300));
    let normal = |q: Vec2| {
        let dx = map(q + Vec2::new(h.x, 0.0)) - map(q - Vec2::new(h.x, 0.0));
        let dy = map(q + Vec2::new(0.0, h.y)) - map(q - Vec2::new(0.0, h.y));
        dx.cross(dy)
    };
    let here = normal(at);
    let flip = here.dot(outward) < 0.0;
    // Whether the map turns over strictly inside the face, certified without a parameter grid via
    // conservative Bézier patch tangent cones (Sederberg and Meyers 1988, §4).
    let folds = super::cusp::surface_folds_in(&surface, plane, region, map);
    // A region far thinner than it is long, as where a cylinder's grazing curve runs nearly along
    // its rulings and spans almost no `u`, is a sliver of the plane on a surface stretched across
    // it; such a face is refused.
    let ring: Vec<Vec2> = graph::outline(&plane.links, region)
        .iter()
        .map(|p| Vec2::new(p.x / plane.scale().x, p.y / plane.scale().y))
        .collect();
    let area: f64 = (0..ring.len())
        .map(|i| ring[i].cross(ring[(i + 1) % ring.len()]))
        .sum::<f64>()
        .abs()
        * 0.5;
    let perimeter: f64 = (0..ring.len())
        .map(|i| ring[i].dist(ring[(i + 1) % ring.len()]))
        .sum();
    if area < 1e-4 * perimeter * perimeter {
        return Err(Error::Unsupported(
            "a sweep along a motion whose velocity changes on the body, where a face's grazing \
             curve runs nearly along the face's second parameter"
                .into(),
        ));
    }
    let fitted = matches!(surface, Surface::Nurbs(_));
    let uv_of = |q: Vec2, p: Point3| if fitted { q } else { surface.project(p) };
    let uv = uv_of(at, map(at));
    let reversed = surface.normal(uv.x, uv.y).dot(outward) < 0.0;
    let mut loops = Vec::with_capacity(region.loops.len());
    for lp in &region.loops {
        let mut order: Vec<(usize, bool)> = lp.clone();
        if flip {
            order.reverse();
            for x in &mut order {
                x.1 = !x.1;
            }
        }
        let mut trims = Vec::with_capacity(order.len());
        for (k, dir) in order {
            let link = &plane.links[k];
            let (a, b) = if dir {
                (link.a, link.b)
            } else {
                (link.b, link.a)
            };
            // On a surface fitted at the plane's own parameters a piece along a line of the plane
            // has exact parameters there, and any other piece the spline through its points there:
            // where the map nearly drops rank, projection lands on the wrong foot.
            let (pid, along, uvmap) = match plane.along[k] {
                Along::Piece(pid, along) if fitted => {
                    (pid, along, exact_map(ctx, plane, k, pid, along, &surface))
                }
                Along::Piece(pid, along) => (pid, along, UvMap::Projected),
                Along::Line { piece, origin, dir } if fitted => {
                    (piece, true, UvMap::Affine { origin, dir })
                }
                Along::Line { piece, .. } => (piece, true, UvMap::Projected),
            };
            let (Some(va), Some(vb)) = (plane.ids[a], plane.ids[b]) else {
                return Err(Error::Numerical(
                    "a face of a sweep has a corner that is no vertex".into(),
                ));
            };
            let forward = dir == along;
            let pg = &ctx.pieces[pid];
            let (t0, t1) = if forward {
                (pg.range.0, pg.range.1)
            } else {
                (pg.range.1, pg.range.0)
            };
            trims.push(Trim {
                piece: pid,
                forward,
                curve: pg.curve.clone(),
                pole: ctx.pool[va],
                t0,
                t1,
                map: uvmap,
                uv0: uv_of(plane.nodes[a], ctx.pool[va]),
                uv1: uv_of(plane.nodes[b], ctx.pool[vb]),
                v0: va,
                v1: vb,
            });
        }
        loops.push(trims);
    }
    let names: BTreeSet<FaceName> = [FaceName::new(feature, FaceName::SIDE)].into();
    let face = OutFace {
        surface,
        reversed,
        names,
        loops,
        memo: None,
        side: None,
    };
    Ok((face, folds))
}

/// The map of link `k` of `plane`, along piece `pid` (`along` its parameter or against it), on
/// `surface` fitted at the plane's own parameters: the spline through the link's points.
fn exact_map(
    ctx: &Ctx,
    plane: &Plane,
    k: usize,
    pid: usize,
    along: bool,
    surface: &Surface,
) -> UvMap {
    let link = &plane.links[k];
    let pg = &ctx.pieces[pid];
    let Some(curve) = &pg.curve else {
        return UvMap::Projected;
    };
    let mut pts = link.pts.clone();
    let last = pts.len() - 1;
    pts[0] = plane.nodes[link.a];
    pts[last] = plane.nodes[link.b];
    if !along {
        pts.reverse();
    }
    // Within the surface's own parameters, or past them for [`outgrown`] to tell how far.
    let within =
        extent(surface).and_then(|x| fit_spline_within(surface, curve, pg.range, &pts, 0.0, x));
    match within.or_else(|| fit_spline(surface, curve, pg.range, &pts)) {
        Some(s) => UvMap::Spline(Rc::new(s)),
        None => UvMap::Projected,
    }
}
