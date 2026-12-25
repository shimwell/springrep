//! A fillet along a tangent chain of edges no constant section sweeps: the surface a ball of the
//! fillet's radius sweeps rolling along the chain in contact with the faces on both sides.
//!
//! A chamfer along such a chain sweeps its bevel the same way ([`Shape::Bevel`]): in the plane
//! square to the chain at each point, the straight line between the two faces' traces at the
//! chamfer's straight distances from the chain, each found by Newton steps on the point whose rows
//! are its face's normal, the chain's tangent and the direction from the chain. A chamfer of a
//! distance and an angle takes its bevel from side 0's point at the distance, turned from that
//! trace by the angle, to where it meets side 1's face, found by Newton steps whose last row is the
//! line's normal in the plane ([`Shape::Angled`]). A round whose
//! radius varies along the chain sweeps the circle tangent to both traces in that plane
//! ([`Shape::Circle`]); a chamfer's distances may vary too, each evenly with length along an open
//! chain. Neither is a ball's: their contacts are not their nearest points on the faces, and their
//! sections stand square to the chain, cut at each vertex. A ball's radius may vary too, evenly
//! with length along an open chain ([`Shape::Ball`]): each ball stands abreast of the point of the
//! chain that sizes it, its centre in the plane square to the chain there, and touches each face
//! at the foot of its centre, which may lie off that plane. Across, a bevel is a line, of degree 1;
//! along, it is fitted as the ball's arcs are. Where a section reaches past the chain's centre of
//! curvature, the sections fold back over the ones before them, and the blend is refused
//! ([`Roll::folds`]).
//!
//! The chain runs the way its side-0 face uses it, with one parameter `s` along it. At each `s` the
//! ball's centre lies in the plane square to the chain, at the radius from both sides, found by
//! Newton steps whose rows are the two surface normals and the chain's tangent. A ball larger than
//! the chain's bend has no centre in some of those planes (they cross before they reach the
//! centres' path), and the fillet is then made again with each section in the plane square to the
//! centres' path through the chain's point, where the ball's circle of contact lies. A side's contact is
//! the nearest point on whichever of that side's faces holds it: where a side changes face at a
//! joint, between faces that meet tangentially, the ball's contact slides from one onto the other,
//! and a foot counts only on its own face's side of the edge between them. A ball's contact
//! slides the same way off the chain's vertices, wherever its strip is wider than its face and the
//! face runs on tangentially into the next across an edge within the ball's reach ([`Slide`]): a
//! wall's fillet under a slab whose rim is rounded, the wall nearer the rim than the fillet is
//! wide, touches the rim's round and not the slab's flat. Where the rim turns a corner the
//! contact passes from one such face straight onto the next, over the edge between the two
//! ([`Hop`]).
//!
//! An open chain ends where one other face, a plane, meets each end. Past an end the chain runs on
//! along its end edge's own curve, continued past the edge's range as the same line, conic or end
//! span's polynomial, so the ball keeps rolling smoothly between the same two surfaces, and the
//! blend is trimmed by that plane: for each `v` across it, `s*(v)` is where the true section
//! meets the plane, and the trim curve through those points is fitted like the blend. Where an end
//! edge's curve carried on curls too sharply for that to fit, the chain runs on straight along its
//! tangent instead, as it did before it followed the curve, and its ends are cut ([`Past`]).
//!
//! Where a chain's two faces become tangent at an open end, the ball's two offset surfaces touch
//! there too, the radius off the end along the faces' common normal: the centres' path runs into
//! that point, the section's arc closes to nothing on the end, and the blend dies out there
//! ([`Vanish`]). It runs on past no such end and nothing trims it: its last section is the end
//! itself, the last row of the fitted face's control points all on it, so the face closes on the
//! end in a pole, a degenerate edge, as a cone's on its apex, and the contacts on the two faces
//! end on the vertex, which stays. Near the end Newton's two rows across, the faces' normals,
//! close on each other, so a section there is reached from further along ([`Roll::toward_vanish`]),
//! and the path's rate, along their cross product, is not found well enough to run a [`Stretch`]
//! there: one is cut short of the end. A circle's radius may vary, and a ball's plane square to the
//! centres' path is nothing at the end, so only a ball square to the chain dies out; any other
//! such section is refused.
//!
//! The blend is cut into segments wherever a contact curve crosses onto the next face, at a joint
//! over a slide's edge partway along a link or from one slide's far face onto another's, or over a
//! face's seam, and at each inner chain vertex it does not run on through, so each segment is
//! smooth. It runs on through a vertex where the chain is tangent and the edges either side name
//! it alike: there its parameter is the length of the ball centres' path, in which the sections do
//! not kink at the vertex as they do in `s` ([`Stretch`]). An open chain's ends cut nothing: the
//! blend runs smoothly on past each one to its trim, one face across it. A segment whose fit falls
//! too slowly to reach the tolerance is cut again wherever the sections lose their second
//! derivative, so a cubic follows each piece at the third order or better: where a contact crosses
//! a knot line of its face along which the surface is less than C³ (they turn with its normal);
//! and, in `s`, at a knot where the chain is less than C³ (the sections turn with its tangent; C²
//! where they stand square to the centres' path), and where the chain crosses such a knot line of
//! its face. In the path's length the chain's knots kink nothing. A cut within a hundred
//! tolerances of another gives way to it. Across, a segment is the exact circular arc between the
//! contacts, a rational quadratic; along, its control rows are interpolated by a cubic in the
//! blend's parameter, sampled more finely until every midway section and both contact curves lie
//! within a tenth of the linear tolerance of the true ones. Neighbouring segments share the
//! section arc between them, and a trim cuts each segment it reaches.
//!
//! Round a ring, a closed chain of circles about one axis between two faces each turned about it,
//! every half plane through the axis holds the same section, turned: the round is a torus and its
//! contacts circles, built outright from the one section ([`Ring`]) rather than fitted. So is any
//! one segment whose section is the same all along it, moved or turned: between two faces each
//! the same in every plane square to one direction, a cylinder; between two faces turned about one
//! axis, a torus; and between a plane and a cylinder oblique to it, the pipe about the ellipse
//! where the two moved by the radius cross ([`piece`]). Its arcs at its ends are circles, shared
//! as they are with a fitted segment beside it, which takes its edge there by projection.
//!
//! The result is sewn by surgery: each face gives up the strip between the chain and its contact
//! curve, the edges and seams at the chain's vertices are cut back to where the contact curves cross
//! them, an end's plane gives up the corner the blend takes and gains its trim curve, and the
//! segments' faces fill the strip. Where a contact has slid over a slide's edge, the edge is split
//! where the contact crosses it and loses what lies under the strip; the face it bounds gives up
//! its strip out to that edge, the face across it the strip from the edge to the contact, and
//! both are put together again from their edges' ends. Where the contact hops between two far
//! faces, the vertex their slides' edges meet at goes with the strip, and the edge between the
//! two faces is cut back to the contact. An end the contact reaches on the far face
//! lies under the body that overhangs its end face: the end face's edge with the side's own face
//! runs on to the slide's edge, and from there the curve its surface cuts the far face in closes
//! the end to the contact ([`Cap`]).

use crate::hash::HashMap;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use super::{Fallback, Law, Measure, Picked, RimOther, Rims, Spine, outward, run};

mod piece;
mod stations;
pub(super) use stations::piecewise;
#[cfg(test)]
mod slight;
pub(super) mod tool;
use crate::{
    Error, Result,
    boolean::{
        domain::{Domain, Where},
        face_domain,
        ssi::{Ssi, intersect, intersect_closed},
    },
    check,
    ctx::Ctx,
    geom::{
        BSpline, Circle, Curve, NurbsCurve, NurbsSurface, Pipe, Sphere, Surface, Torus,
        extrusion_near,
    },
    math::{Aabb, Frame, Point3, Vec2, Vec3},
    tol,
    topo::{Brep, CoedgeId, CoedgeSpec, EdgeId, FaceId, FaceName, PCurve, VertexId},
};

/// How far a sampled blend may stray from the true one, as a fraction of the linear tolerance.
const FIT: f64 = 0.1;
/// How many steps of a [`Rim`]'s edge its kept points stand at.
const RIM_POINTS: usize = 64;
/// How far apart, as a fraction of the fit's tolerance, the rows of two fitted pieces may lie
/// where the pieces meet for the two to be joined as one face ([`joined_pieces`]): each is then
/// moved by a quarter of that tolerance at most.
const JOIN: f64 = 0.5;
/// The sine of the angle, at most, at which an open chain's end face meets a side's face, across
/// an edge no tangent one, for the end to be trimmed as one where the end face runs on from the
/// side's ([`Roll::trim_tangent`]). At no more, the side's contact crosses the end face's surface
/// where the two all but touch, a crossing known only to the sections' own error over that sine,
/// and the end face's surface lies within that sine squared over the two faces' curvatures'
/// difference, below the tolerance, of the side's between that crossing and their edge. And at
/// which the section's point at a contact's end may leave the end face's surface, at most, as the
/// blend runs on, for it only to touch it there ([`Roll::touch_at`]).
pub(super) const NEARLY_TANGENT: f64 = 1e-3;
/// Even steps along the chain at which an angled bevel's reach is measured.
const REACH_STEPS: usize = 16;
/// How far a settled section may miss any of its conditions, each a distance: a tenth of what the
/// fit allows ([`FIT`]), so the fit's error is its own.
const SETTLED: f64 = 0.1 * FIT * tol::LINEAR;
/// Section counts tried in turn for a segment; the last that still misses [`FIT`] refuses.
const SAMPLES: [usize; 10] = [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096];
/// Even steps along an edge, or between two bounds, at which the edge's or the contacts' face
/// parameters are read, to find where they cross a knot line of the face.
const KNOT_STEPS: usize = 32;

/// The sine between a ball's two contact normals below which, toward an end where its blend dies
/// out, the plane of a section square to the centres' path turns toward the plane square to the
/// chain ([`Roll::path_way`]).
const CLOSING: f64 = 0.5;

/// How many feet a face keeps, each for the point it was asked at ([`Roll::foot_on_at`]).
const FEET_KEPT: usize = 16;

/// How many discs clear of a face's boundary are kept for it ([`Roll::on_face`]).
const CLEAR_DISCS: usize = 8;
/// How near a knot line, relative to its parameter, a contact counts as on it.
const KNOT_EPS: f64 = 1e-10;
/// How near both contacts of another bound a knot's cut gives way to it, where the pieces either
/// side of it would be faces of their own: a face that narrow would be a sliver.
const KNOT_MERGE: f64 = 100.0 * tol::LINEAR;

fn unsupported<T>(why: &str) -> Result<T> {
    Err(Error::Unsupported(format!("a rolling-ball fillet {why}")))
}

/// Whether places `a` and `b` along `roll`'s chain are one place on it: less than the tolerance
/// apart along it, as two vertices are on an edge. A span between them would be a sliver whose
/// contacts stand still, as where the two contacts of a closed chain cross onto their next faces
/// a rounding apart either side of its seam, or a contact crosses a hair from a vertex.
fn same_place(roll: &Roll, a: f64, b: f64) -> bool {
    let along = gap(a, b, roll.total, roll.closed);
    let rate_at = |s: f64| roll.chain_d2(roll.on(roll.link_at(s), s)).1.norm();
    along <= 1e-9 * roll.total.max(1.0) || along * rate_at(a).max(rate_at(b)) <= tol::LINEAR
}

/// How far apart places `a` and `b` along a chain of length `total` lie: round a closed chain
/// the shorter way, so a place found a hair before its end lies a hair from its start.
fn gap(a: f64, b: f64, total: f64, closed: bool) -> f64 {
    if closed {
        let d = (a - b).rem_euclid(total);
        d.min(total - d)
    } else {
        (a - b).abs()
    }
}

/// The refusal of a blend whose sections reach past the chain's center of curvature
/// ([`Roll::folds`]). Swept there a fixed section, a bevel's or a circle's, turns back through
/// itself, so no blend of that size is a solid's face, and the input is past its limit. A ball's
/// round is the envelope of the balls along its centers' path, whichever planes it is cut by:
/// where its sections square to the chain fold, the chain turns more tightly there than the faces
/// it lies between let a ball touching both reach, as an edge's curve drawn in to its vertex
/// within a few tolerances of an end does. That is a limit of the sections, not of the round:
/// they are taken another way, or the round is not built.
fn folds_back<T>(ball: bool) -> Result<T> {
    if ball {
        return unsupported(
            "whose sections square to its chain fold back past the chain's center of curvature",
        );
    }
    Err(Error::InvalidInput(
        "a rolling-ball fillet whose sections fold back past the chain's centre of curvature"
            .into(),
    ))
}

/// One cross-section: the ball's centre and its contact point and face on each side, and the
/// section's radius, or `None` for a bevel's straight line between the contacts. A bevel's
/// `centre` is the contacts' sum less the chain's point, the far corner of the parallelogram the
/// bevel halves, so it lies across the bevel from the edge as a convex round's centre does.
#[derive(Clone, Copy, Debug)]
struct Section {
    centre: Point3,
    contact: [Point3; 2],
    face: [FaceId; 2],
    radius: Option<f64>,
    /// Each contact's parameters on its face's surface, where the section was found by Newton on
    /// them ([`Roll::settled_on`]).
    feet: Option<[Vec2; 2]>,
}

/// Where Newton starts a section from: a centre, and where it is a neighbouring section's, that
/// section's contact faces and its contacts' parameters on them, from which the new section's
/// feet are carried on rather than sought over the faces ([`Roll::settled_on`]).
#[derive(Clone, Copy, Debug)]
struct Guess {
    centre: Point3,
    feet: Option<([FaceId; 2], [Vec2; 2])>,
}

impl From<Point3> for Guess {
    fn from(centre: Point3) -> Guess {
        Guess { centre, feet: None }
    }
}

impl Section {
    /// This section as where the next one's Newton starts.
    fn guess(&self) -> Guess {
        Guess {
            centre: self.centre,
            feet: self.feet.map(|uv| (self.face, uv)),
        }
    }

    /// The rational quadratic arc from contact 0 to contact 1: its middle control point and weight.
    fn arc(&self, radius: f64) -> Result<(Point3, f64)> {
        let (a, b) = (self.contact[0] - self.centre, self.contact[1] - self.centre);
        let half = 0.5 * a.cross(b).norm().atan2(a.dot(b));
        let w = half.cos();
        if w <= 1e-3 {
            return unsupported("whose faces turn by nearly a half turn");
        }
        let Some(mid) = (a + b).unit() else {
            return unsupported("whose faces turn by a half turn");
        };
        Ok((self.centre + mid * (radius / w), w))
    }

    /// The section's control points from contact 0 to contact 1 and their weights: the arc's three,
    /// or a bevel's two.
    fn rows(&self) -> Result<Vec<(Point3, f64)>> {
        Ok(match self.radius {
            Some(r) => {
                let (m, w) = self.arc(r)?;
                vec![(self.contact[0], 1.0), (m, w), (self.contact[1], 1.0)]
            }
            None => vec![(self.contact[0], 1.0), (self.contact[1], 1.0)],
        })
    }

    /// The section's point at `v` in [0, 1].
    fn at(&self, v: f64) -> Result<Point3> {
        let Some(r) = self.radius else {
            return Ok(self.contact[0] + (self.contact[1] - self.contact[0]) * v);
        };
        let (m, w) = self.arc(r)?;
        let (b0, b1, b2) = ((1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v) * w, v * v);
        Ok((self.contact[0] * b0 + m * b1 + self.contact[1] * b2) / (b0 + b1 + b2))
    }

    /// The section as a curve over [0, 1]: the rational quadratic arc, or the bevel's line as a
    /// spline of degree 1, so both run in the blend surface's own parameter across.
    fn curve(&self) -> Result<NurbsCurve> {
        let rows = self.rows()?;
        let degree = rows.len() - 1;
        let mut knots = vec![0.0; degree + 1];
        knots.extend(vec![1.0; degree + 1]);
        NurbsCurve::new(
            degree,
            knots,
            rows.iter().map(|r| r.0).collect(),
            Some(rows.iter().map(|r| r.1).collect()),
        )
    }
}

/// One picked edge in the chain, `s` running from `s0` for `len` along it.
struct Link {
    pk: usize,
    edge: EdgeId,
    forward: bool,
    faces: [FaceId; 2],
    s0: f64,
    len: f64,
}

/// An edge at a chain vertex between the two faces a side has on either side of it, or a seam of
/// the one face it has on both, with which way is into each.
struct Junction {
    edge: EdgeId,
    at: Point3,
    /// The face before the vertex along the chain, and the face after it.
    before: FaceId,
    after: FaceId,
    seam: bool,
}

/// An edge of a side's own face, away from the chain's vertices, that the face meets its neighbour
/// tangentially along: where the strip is wider than the face there, the ball's contact slides
/// over the edge onto that neighbour, as it does at a [`Junction`].
struct Slide {
    edge: EdgeId,
    /// The side whose contact may cross.
    k: usize,
    /// The link's own face on that side, and the face across the edge from it.
    own: FaceId,
    onto: FaceId,
    /// Whether the own face uses the edge against its parameter.
    reversed: bool,
}

/// An edge of a side's own face, away from the chain's vertices, that bends the other way from the
/// chain, where the space the ball rolls in opens out past the face: the rim of a bore cut through
/// a wall above the edge being rounded, a concave edge where the ball rolls inside the body round a
/// convex chain, a convex one where it rolls outside round a concave chain. Where the strip is
/// wider than the face there, no surface stops the ball past the edge, and it leans over until it
/// touches the edge itself, which its contact then rides ([`Roll::rim_foot`]).
struct Rim {
    edge: EdgeId,
    /// The side whose contact may ride the edge.
    k: usize,
    /// The link's own face on that side, and the face across the edge from it.
    own: FaceId,
    other: FaceId,
    /// The stretch of the chain, in its raw parameter, whose points lie within the ball's reach
    /// of the edge: the contact rides it nowhere else.
    span: (f64, f64),
    /// Points of the edge at even steps of its parameter, each with its parameter, from the
    /// nearest of which a nearest point's search starts; and the box about them.
    points: Vec<(f64, Point3)>,
    bounds: Aabb,
    /// Whether the rim runs on past its edge's start and end: where that vertex shares a face
    /// other than the rim's two with an end of an open chain, the end face the blend is trimmed
    /// by, and the blend's run past that end rides the rim run on, as it rolls on its faces'
    /// surfaces run on. Only a line or a circle runs on, along itself.
    runs_on: [bool; 2],
}

/// A stretch of the chain's raw parameter, between a contact's last crossing and the end where
/// the blend dies out, over which the sections are taken by planes square to the line from the
/// ball's centre at the one to its centre at the other, set evenly along it.
///
/// Where a round runs up a crease and on over two rounds made before it, both its contacts
/// cross onto those rounds while the chain is still short of them: the ball rolls on ahead of
/// the chain, round the rounds' own axes, which the chain passes close by. A plane through the
/// chain's point then meets the centres' path more than once, or nowhere steadily, and the
/// sections by the chain jump from one meeting to another. The path from there to the end turns
/// less than a quarter turn, so planes square to its chord meet it once each.
struct Chord {
    lo: f64,
    hi: f64,
    /// The ball's centre at `lo` and at `hi`.
    from: Point3,
    to: Point3,
    /// The link whose faces the contacts lie on there: the end's.
    link: usize,
}

/// Where a contact passes from one slide's far face straight onto another's, over the edge
/// between the two, which ends where the two slides' edges meet: there the own face is narrower
/// than the strip either side of that vertex, as under a rim that turns a corner.
struct Hop {
    /// The side.
    k: usize,
    /// The edge between the two far faces, and its end the slides' edges meet at, which the
    /// strip covers.
    edge: EdgeId,
    vertex: VertexId,
    /// Where along the chain the contact lies on that edge.
    at: f64,
}

/// What a side's contact does about its slides ([`Roll::slid`]).
struct Slid {
    /// Each crossing of a slide's edge: the slide, and where along the chain.
    crossings: Vec<(usize, f64)>,
    hops: Vec<Hop>,
    /// Whether the contact lies on each slide's far face anywhere.
    far: Vec<bool>,
}

/// Where side `k`'s contact passes from one face of the junction at inner vertex `joint` to the
/// other by way of a far face both slide onto ([`passes`]).
struct Pass {
    k: usize,
    joint: usize,
    /// The junction's edge, which the contact never crosses, and its end the two slide edges
    /// share, which the strip covers.
    edge: EdgeId,
    vertex: VertexId,
}

/// Where an open chain's end face, carried on past its corner, closes the blend's end on a
/// [`Slide`]'s far face: the contact there ends off the end face's own boundary, under the body
/// that overhangs it.
struct Cap {
    /// The slide whose far face holds the contact's end.
    slide: usize,
    /// Where the slide's edge meets the end face's surface: the end face's edge with the side's
    /// own face runs on to here, and from here the far face's cut by the end face's surface runs
    /// to the contact's end.
    at: Point3,
}

/// A free end of an open chain: the vertex, the one other face there, and that face's edges at the
/// vertex with each side's face.
struct End {
    vertex: VertexId,
    face: FaceId,
    surface: Surface,
    /// The face's own parameters at the vertex: a surface of revolution whose meridian crosses its
    /// axis gives each point a pair from each half of the meridian, with the natural normal the
    /// other way at the other half's, and the face uses one.
    at: Vec2,
    /// +1 or −1, so [`End::side`] is positive on the side the blend keeps.
    sign: f64,
    edges: [EdgeId; 2],
    /// `s*` at `v` = 0, 1 and the extreme values between.
    lo: f64,
    hi: f64,
    /// Where the face runs on from one side's face all but tangentially ([`NEARLY_TANGENT`]), as
    /// one arc of an outline written to a few digits runs on into the next: that side, and the `s`
    /// at which its contact crosses their edge ([`Roll::trim_tangent`]).
    tangent: Option<(usize, f64)>,
    /// −1 at the chain's start and +1 at its end: the way `s` runs on past the end.
    onward: f64,
}

impl End {
    /// How far `p` lies from the end face's surface, along its normal, positive on the kept side.
    fn side(&self, p: Point3) -> f64 {
        let uv = match self.surface {
            Surface::Revolution(_) => self.surface.project_near(p, self.at),
            _ => self.surface.project(p),
        };
        let q = self.surface.eval(uv.x, uv.y);
        self.sign * (p - q).dot(self.surface.normal(uv.x, uv.y))
    }
}

/// How an open chain runs on past each of its ends, out to the trim there. A closed chain has no
/// end, and both are the same for it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Past {
    /// Along the end edge's own curve continued past the edge's range, the same line, conic or end
    /// span's polynomial. The sections turn smoothly through the end, so the end cuts nothing and
    /// one face runs on across it to the trim.
    Curve,
    /// Straight along the unit tangent at the end, `s` past it taken as length, and the end a cut:
    /// the sections' turning kinks there, so the blend past it is a face of its own. This is how
    /// the rolling ball ran on before [`Past::Curve`], kept as the fallback where a curve carried
    /// on past its end curls too sharply for its sections to fit.
    Straight,
}

/// What the chain sweeps: the section at each point, in the plane square to the chain there,
/// with sizes that run evenly with length along an open chain, index 0 at the end its sizes start
/// from and 1 at the other, or are the same all along.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Shape {
    /// The rolling ball, its radius running with length along the chain from `radius[0]` where
    /// the sizes start to `radius[1]`, evenly or as `law` says: its centre the radius from both side surfaces, its
    /// arc between its feet on them (Choi and Ju 1989). Where the radius varies, the ball a point
    /// of the chain sizes stands abreast of that point, its centre in the plane square to the
    /// chain there: the plane open-literature variable blends guide their sections by, which
    /// holds on any faces, as no pairing of a ball with the point of the chain it rolls past by
    /// the faces' own parameters does.
    Ball { radius: [f64; 2], law: Law },
    /// The circle tangent to both sides' traces in the plane square to the chain: its centre the
    /// radius from each trace within that plane, its arc between its feet on the traces. Where the
    /// ball's feet lie in that plane, as on a rim between a plane and a wall standing square to
    /// it, the two are one section.
    Circle { radius: [f64; 2] },
    /// The straight bevel between the points of each side's trace in that plane at the straight
    /// distance `setback[k]` from the chain, as a chamfer on a straight or circular edge measures
    /// it: the chord on a curved trace. Or, as `measure` says, the points that far along the traces.
    Bevel {
        setback: [[f64; 2]; 2],
        measure: Measure,
    },
    /// The straight bevel from the point of side 0's trace in that plane at the straight distance
    /// `distance` from the chain, leaving the trace there at `angle` to it, turned back toward the
    /// chain into the material at a convex edge and into the groove at a concave one, to where it
    /// first meets side 1's trace, as a chamfer of a distance and an angle on a straight or
    /// circular edge makes it. Side 1's distance runs with the faces' angle along the chain.
    Angled { distance: f64, angle: f64 },
}

impl Shape {
    /// Each side's size at `f` of the way along the chain's length from where the sizes start.
    fn sizes(&self, f: f64) -> [f64; 2] {
        let at = |x: [f64; 2]| x[0] + (x[1] - x[0]) * f;
        match *self {
            Shape::Ball { radius, law } => [radius[0] + (radius[1] - radius[0]) * law.at(f); 2],
            Shape::Circle { radius } => [at(radius); 2],
            Shape::Bevel { setback, .. } => [at(setback[0]), at(setback[1])],
            Shape::Angled { distance, .. } => [distance; 2],
        }
    }

    /// Whether the sizes vary along the chain.
    fn varies(&self) -> bool {
        match *self {
            Shape::Ball { radius, .. } | Shape::Circle { radius } => radius[0] != radius[1],
            Shape::Bevel { setback, .. } => setback.iter().any(|x| x[0] != x[1]),
            Shape::Angled { .. } => false,
        }
    }

    /// The largest size anywhere along the chain: how far the section reaches from it. An angled
    /// bevel's side 1 reaches as far as the faces' angle takes it, which [`rolled`] measures; this
    /// is its side 0's.
    fn reach(&self) -> f64 {
        match *self {
            Shape::Ball { radius, .. } | Shape::Circle { radius } => radius[0].max(radius[1]),
            Shape::Bevel { setback, .. } => setback.iter().flatten().fold(0.0, |m, &x| m.max(x)),
            Shape::Angled { distance, .. } => distance,
        }
    }

    fn ball(&self) -> bool {
        matches!(self, Shape::Ball { .. })
    }

    /// Whether the section is a ball of one radius all along the chain.
    fn steady_ball(&self) -> bool {
        self.ball() && !self.varies()
    }
}

/// The length along an open chain whose sections' sizes vary, held as a [`Stretch`]'s panels of
/// the chain's own speed over each link and over one end link's length past each end, the chain
/// run on there as [`Past`] says, so it is as smooth through each end as the chain is; and the
/// chain's length. `flip` where the sizes start from the chain's end.
struct Along {
    length: Stretch,
    total: f64,
    flip: bool,
}

impl Along {
    /// How far along the chain's length raw `s` is, from 0 where the sizes start to 1 where they
    /// end, and on past either.
    fn fraction(&self, s: f64) -> f64 {
        let f = (self.length.length(s) - self.length.length(0.0)) / self.total;
        if self.flip { 1.0 - f } else { f }
    }
}

/// Steps round a turn at which a ring's contacts are found in their faces ([`ring_of`]).
const RING_STEPS: usize = 16;

/// Chebyshev points per panel of a stretch's centre-path length.
const NODES: usize = 24;

/// `Σ a_k T_k(x)` by Clenshaw's recurrence (Clenshaw, A note on the summation of Chebyshev series,
/// 1955).
fn clenshaw(a: &[f64], x: f64) -> f64 {
    let (mut b1, mut b2) = (0.0, 0.0);
    for &c in a.iter().skip(1).rev() {
        let b0 = 2.0 * x * b1 - b2 + c;
        b2 = b1;
        b1 = b0;
    }
    x * b1 - b2 + a[0]
}

/// The length of the ball centres' path over raw chain parameters `p0` to `p1`: the rate the
/// centre moves at per unit of raw `s` as a Chebyshev series in `x` ∈ [−1, 1] over the panel,
/// and its integral from −1, `l0` to `l1` (Trefethen, Approximation Theory and Approximation
/// Practice, 2013, chapters 3 and 19).
struct Panel {
    /// The link the sections are square to, its curve run on past its ends where need be.
    link: usize,
    p0: f64,
    p1: f64,
    l0: f64,
    l1: f64,
    speed: Vec<f64>,
    length: Vec<f64>,
}

impl Panel {
    /// The panel on link `link` from the rates `f` at the Chebyshev points of the first kind,
    /// `x_j` = cos(π(j + ½)/N), its length starting at `l0`; and how far the series is from
    /// settled, its last three coefficients' largest against its first.
    fn new(link: usize, p0: f64, p1: f64, l0: f64, f: &[f64]) -> (Panel, f64) {
        let n = f.len();
        let mut speed: Vec<f64> = (0..n)
            .map(|k| {
                let sum: f64 = (0..n)
                    .map(|j| {
                        let a = std::f64::consts::PI * k as f64 * (j as f64 + 0.5) / n as f64;
                        f[j] * a.cos()
                    })
                    .sum();
                2.0 * sum / n as f64
            })
            .collect();
        speed[0] *= 0.5;
        // ∫ T_0 = T_1, ∫ T_1 = T_2/4 and ∫ T_k = T_{k+1}/(2(k+1)) − T_{k−1}/(2(k−1)), the
        // constant taken so the integral is nothing at x = −1.
        let c = |k: usize| speed.get(k).copied().unwrap_or(0.0);
        let mut length = vec![0.0; n + 1];
        length[1] = c(0) - 0.5 * c(2);
        for (k, b) in length.iter_mut().enumerate().skip(2) {
            *b = (c(k - 1) - c(k + 1)) / (2 * k) as f64;
        }
        length[0] = -(1..=n)
            .map(|k| if k % 2 == 0 { length[k] } else { -length[k] })
            .sum::<f64>();
        let tail = speed[n - 3..].iter().fold(0.0f64, |m, x| m.max(x.abs()))
            / speed[0].abs().max(f64::MIN_POSITIVE);
        let h = 0.5 * (p1 - p0);
        let l1 = l0 + h * clenshaw(&length, 1.0);
        let panel = Panel {
            link,
            p0,
            p1,
            l0,
            l1,
            speed,
            length,
        };
        (panel, tail)
    }

    fn x(&self, s: f64) -> f64 {
        (2.0 * s - self.p0 - self.p1) / (self.p1 - self.p0)
    }

    fn length_at(&self, s: f64) -> f64 {
        self.l0 + 0.5 * (self.p1 - self.p0) * clenshaw(&self.length, self.x(s))
    }

    /// The raw parameter at length `l` along the path: Newton steps on the series, kept inside
    /// the bracket they narrow.
    fn raw_at(&self, l: f64) -> f64 {
        let h = 0.5 * (self.p1 - self.p0);
        let target = (l - self.l0) / h;
        let (mut lo, mut hi) = (-1.0f64, 1.0f64);
        let mut x = (-1.0 + 2.0 * (l - self.l0) / (self.l1 - self.l0)).clamp(-1.0, 1.0);
        for _ in 0..60 {
            let g = clenshaw(&self.length, x) - target;
            if g > 0.0 {
                hi = x;
            } else {
                lo = x;
            }
            let d = clenshaw(&self.speed, x);
            let mut next = x - g / d;
            if !(next > lo && next < hi) {
                next = 0.5 * (lo + hi);
            }
            let done = (next - x).abs() <= 1e-15;
            x = next;
            if done {
                break;
            }
        }
        self.p0 + h * (x + 1.0)
    }
}

/// A stretch of the chain between two cuts that holds a tangent chain vertex no cut is made at,
/// where the blend's parameter is the length of the ball centres' path, scaled so it agrees with
/// the raw chain parameter at the stretch's ends (or, at an open chain's free side, at the chain's
/// end). An open side is `±∞`.
struct Stretch {
    lo: f64,
    hi: f64,
    /// The raw parameter the blend's agrees with, the path's length there, and the path's length
    /// per unit of the blend's parameter.
    at: f64,
    zero: f64,
    rate: f64,
    /// Contiguous panels in increasing raw `s`, the length running on from one to the next.
    panels: Vec<Panel>,
}

impl Stretch {
    /// The path's length at raw `s`; beyond the panels, on at the end rate.
    fn length(&self, s: f64) -> f64 {
        let (first, last) = (&self.panels[0], &self.panels[self.panels.len() - 1]);
        if s < first.p0 {
            return first.l0 - (first.p0 - s) * clenshaw(&first.speed, -1.0);
        }
        if s > last.p1 {
            return last.l1 + (s - last.p1) * clenshaw(&last.speed, 1.0);
        }
        let k = self
            .panels
            .partition_point(|p| p.p1 < s)
            .min(self.panels.len() - 1);
        self.panels[k].length_at(s)
    }

    /// How fast the path's length grows with raw `s` there: its panel's speed series, and beyond
    /// the panels the end rate the length runs on at.
    fn speed_at(&self, s: f64) -> f64 {
        let (first, last) = (&self.panels[0], &self.panels[self.panels.len() - 1]);
        if s < first.p0 {
            return clenshaw(&first.speed, -1.0);
        }
        if s > last.p1 {
            return clenshaw(&last.speed, 1.0);
        }
        let k = self
            .panels
            .partition_point(|p| p.p1 < s)
            .min(self.panels.len() - 1);
        let p = &self.panels[k];
        clenshaw(&p.speed, p.x(s).clamp(-1.0, 1.0))
    }

    /// The link and raw `s` at the path's length `l`, the inverse of [`Stretch::length`].
    fn raw(&self, l: f64) -> (usize, f64) {
        let (first, last) = (&self.panels[0], &self.panels[self.panels.len() - 1]);
        if l < first.l0 {
            let s = first.p0 - (first.l0 - l) / clenshaw(&first.speed, -1.0);
            return (first.link, s);
        }
        if l > last.l1 {
            let s = last.p1 + (l - last.l1) / clenshaw(&last.speed, 1.0);
            return (last.link, s);
        }
        let k = self
            .panels
            .partition_point(|p| p.l1 < l)
            .min(self.panels.len() - 1);
        (self.panels[k].link, self.panels[k].raw_at(l))
    }

    fn to_blend(&self, s: f64) -> f64 {
        self.at + (self.length(s) - self.zero) / self.rate
    }

    fn to_raw(&self, u: f64) -> (usize, f64) {
        self.raw(self.zero + (u - self.at) * self.rate)
    }
}

/// Where a section lies square to the chain: at a raw chain parameter, or at a distance along a
/// link from its start, past its ends on its own edge's curve.
#[derive(Clone, Copy, Debug)]
enum Place {
    Raw(f64),
    On(usize, f64),
}

/// The chain and the ball.
struct Roll<'a> {
    body: &'a Brep,
    /// Two sections in one span found by fitting to touch different faces,
    /// in the raw parameter used to scan for crossings before fitting.
    missed: &'a std::cell::Cell<Option<[f64; 2]>>,
    links: Vec<Link>,
    closed: bool,
    total: f64,
    /// The largest size of the section anywhere along the chain ([`Shape::reach`]).
    radius: f64,
    /// The section swept.
    shape: Shape,
    /// The length along the chain the sizes run with, where they vary.
    along: Option<Along>,
    /// −1 where the ball lies inside the body (a convex chain), +1 outside it.
    side: f64,
    /// Whether each section lies square to the centres' path, the two contact normals' cross
    /// product, rather than to the chain.
    spine: bool,
    /// How an open chain runs on past its ends.
    past: Past,
    /// `joints[i][k]`: the junction on side `k` where link `i` ends and the next begins.
    joints: Vec<[Option<Junction>; 2]>,
    /// The tangent edges a side's contact may slide over, off the chain's vertices.
    slides: Vec<Slide>,
    /// The sharp edges a side's contact may ride, off the chain's vertices.
    rims: Vec<Rim>,
    /// The stretches whose sections are taken along a chord, not by the chain ([`Chord`]).
    chords: Vec<Chord>,
    /// The trimmed domain of every face a side has, to tell whether a foot lies in the face.
    domains: HashMap<FaceId, Domain>,
    /// The curves the ball's centres run along beside some edges, as the caller knows them.
    spines: &'a [Spine],
    /// The pipe the ball's centres sweep, where the chain runs along one of `spines` and
    /// the part of the pipe the blend takes is certified not to fold ([`exact_spine`]).
    exact: Option<Pipe>,
    /// Where the blend's parameter is the centres' path length rather than the raw chain
    /// parameter `s`, which it is everywhere else.
    stretches: Vec<Stretch>,
    /// The ring a ball rolls round a closed circle between two faces of revolution about its
    /// axis, where the round is a torus ([`ring_of`]).
    ring: Option<Ring>,
    /// Whether a ball's segments end on the limits of the sections between ([`Roll::limits`]),
    /// and its sections at a kinked chain vertex stand between the links ([`Roll::chain_at`]).
    limits: bool,
    /// At each end of an open chain, start and end, where its two faces become tangent so the
    /// ball's section shrinks to a point there ([`Vanish`]).
    vanish: [Option<Vanish>; 2],
    /// Whether past an open chain's ends the ball rolls on the end links' own two surfaces
    /// continued ([`tool::Spec::own_past`]).
    own_past: bool,
}

/// An open chain's end where its two faces become tangent: the ball's contacts close on the
/// chain's end vertex, and its section there is that one point. The ball's centre lies the radius
/// off it along the faces' common normal, where the two offset surfaces touch, and its sections
/// before it shrink smoothly to the point: the blend's face ends there in a pole, its last row
/// of control points all at the vertex. The ball runs on past no such end, and nothing trims it.
#[derive(Clone, Copy, Debug)]
struct Vanish {
    /// The raw chain parameter of the end, 0 or the chain's length.
    s: f64,
    vertex: VertexId,
    point: Point3,
    centre: Point3,
    /// Signed distance residuals of the end ball on the two fitted supports.
    residual: [f64; 2],
    /// How far the end link's tangent at the end leans off the faces' tangent plane there, along
    /// their normal, and the link's length in `s`. The edge's curve holds the faces' crossing
    /// only to the tolerance, and where the faces touch its tangent is least sure: tilted so,
    /// the plane square to the chain at the end would miss the end's centre, and the sections
    /// would close not on the point but on a ball beside it. So along the end link the plane's
    /// normal is the chain's tangent less this lean, in full at the end and none at the link's
    /// other end ([`Roll::frame`]).
    lean: Vec3,
    /// How far the end's plane, so turned, stands off the end's center, along its normal. The
    /// edge's curve ends at the vertex only to its tolerance, and the faces touch off the
    /// vertex's own point where it carries one ([`Roll::dying`]): through the curve's end, the
    /// plane would hold no ball the faces touch at its one point, and the sections would close
    /// on none. So along the end link the plane's point is moved this far along its normal, in
    /// full at the end and none at the link's other end, as the lean is taken.
    shift: Vec3,
    span: f64,
}

/// A ball rolled round a closed chain of circles about one axis, between two faces each a surface
/// of revolution about that axis. Every half plane through the axis meets both faces in the same
/// meridians, turned, and so the ball in the same section: its centre runs on a circle about the
/// axis and the round is the torus of that circle and the ball's radius, its contacts circles
/// about the axis (Rossignac and Requicha, Constant-radius blending in solid modelling, 1984, as
/// [`super::rim`] builds a hole's rim). The section is found once, by Newton steps as anywhere,
/// and turned to every other; the round's face is the torus outright, its contacts and the arcs
/// across it at its cuts exact circles.
#[derive(Clone, Debug)]
struct Ring {
    /// About the axis, `z` the way the chain runs round it counter-clockwise, `x` towards the
    /// chain's start, so the angle round the axis is the chain's raw `s`.
    frame: Frame,
    /// The centre's and each contact's distance from the axis and height along it.
    centre: Vec2,
    contact: [Vec2; 2],
    face: [FaceId; 2],
    /// Each contact's angle round the torus's tube, from out along `x` towards `z`, contact 1's
    /// within a half turn of contact 0's.
    tube: [f64; 2],
}

impl Ring {
    /// The point at distance `q.x` from the axis and height `q.y`, turned `a` round it.
    fn point(&self, q: Vec2, a: f64) -> Point3 {
        self.frame.origin + self.frame.radial(a) * q.x + self.frame.z * q.y
    }

    /// The section in the half plane at angle `a` round the axis.
    fn section(&self, a: f64, radius: f64) -> Section {
        Section {
            centre: self.point(self.centre, a),
            contact: self.contact.map(|q| self.point(q, a)),
            face: self.face,
            radius: Some(radius),
            feet: None,
        }
    }

    /// The circle about the axis at distance `q.x` and height `q.y`, its parameter the angle
    /// round the axis.
    fn about(&self, q: Vec2) -> Curve {
        let f = &self.frame;
        Curve::Circle(Circle {
            frame: Frame {
                origin: f.origin + f.z * q.y,
                ..*f
            },
            radius: q.x,
        })
    }

    /// The torus the centres' circle sweeps, its `u` the angle round the axis and `v` the angle
    /// round its tube.
    fn torus(&self, radius: f64) -> Surface {
        let f = &self.frame;
        Surface::Torus(Torus {
            frame: Frame {
                origin: f.origin + f.z * self.centre.y,
                ..*f
            },
            major: self.centre.x,
            minor: radius,
        })
    }

    /// The arc of the ball's section at angle `a` round the axis, from contact 0 to contact 1, as
    /// a circle whose parameter runs with the tube's angle `v` or against it, its range, and its
    /// parameter curve on [`Ring::torus`].
    fn arc(&self, a: f64, radius: f64) -> (Curve, (f64, f64), PCurve) {
        let f = &self.frame;
        let sense = if self.tube[1] >= self.tube[0] {
            1.0
        } else {
            -1.0
        };
        let curve = Curve::Circle(Circle {
            frame: Frame {
                origin: self.point(self.centre, a),
                x: f.radial(a),
                y: f.z * sense,
                z: f.radial(a).cross(f.z * sense),
            },
            radius,
        });
        let pcurve = PCurve::Affine {
            origin: Vec2::new(a, 0.0),
            dir: Vec2::new(0.0, sense),
        };
        (curve, (self.tube[0] * sense, self.tube[1] * sense), pcurve)
    }
}

/// The [`Ring`] `roll`'s ball runs round, where its chain is closed, every link a circle about
/// one axis, run round it by angle, with the same two faces, each a plane square to the axis or a
/// cylinder, cone, sphere, torus or surface of revolution about it; `None` otherwise.
fn ring_of(roll: &Roll) -> Option<Ring> {
    if !roll.shape.steady_ball() || roll.spine || !roll.closed || roll.exact.is_some() {
        return None;
    }
    let faces = roll.links[0].faces;
    let Some(Curve::Circle(c0)) = roll.body.edge(roll.links[0].edge).curve.as_ref() else {
        return None;
    };
    let (origin, axis) = (c0.frame.origin, c0.frame.z);
    let along = |v: Vec3| v.cross(axis).norm() <= tol::ANGULAR;
    let on = |p: Point3| (p - origin).cross(axis).norm() <= tol::LINEAR;
    for l in &roll.links {
        let Some(Curve::Circle(c)) = roll.body.edge(l.edge).curve.as_ref() else {
            return None;
        };
        if l.faces != faces || !along(c.frame.z) || !on(c.frame.origin) {
            return None;
        }
    }
    let about = |f: FaceId| match roll.surface(f) {
        Surface::Plane(p) => along(p.frame.z),
        Surface::Cylinder(c) => along(c.frame.z) && on(c.frame.origin),
        Surface::Cone(c) => along(c.frame.z) && on(c.frame.origin),
        Surface::Torus(t) => along(t.frame.z) && on(t.frame.origin),
        Surface::Sphere(s) => on(s.frame.origin),
        Surface::Revolution(r) => r.axis.unit().is_some_and(along) && on(r.origin),
        _ => false,
    };
    if !faces.iter().all(|&f| about(f)) {
        return None;
    }
    // The axis turned so the chain runs round it counter-clockwise, from its start.
    let (start, tangent, _) = roll.chain_at(0.0).ok()?;
    let x = (start - origin - axis * (start - origin).dot(axis)).unit()?;
    let z = if axis.cross(x).dot(tangent) >= 0.0 {
        axis
    } else {
        -axis
    };
    let frame = Frame {
        origin,
        x,
        y: z.cross(x),
        z,
    };
    // The chain's raw `s` is its angle round the axis: a turn, and at a quarter turn and halfway.
    if (roll.total - TAU).abs() > tol::ANGULAR {
        return None;
    }
    for s in [0.25 * TAU, 0.5 * TAU] {
        let p = roll.chain_at(s).ok()?.0 - origin;
        let a = p.dot(frame.y).atan2(p.dot(frame.x));
        if ((a - s + PI).rem_euclid(TAU) - PI).abs() > tol::ANGULAR {
            return None;
        }
    }
    // The section at the start, in its half plane, on the link's own faces.
    let sec = roll.raw_section(0.0, None).ok()?;
    // A transverse rim can hold the starting contact inside the trimmed
    // face all round without the rotated ball staying tangent to the wall.
    // A coaxial circular rim, by contrast, turns with the section.
    if roll.rims.iter().any(|rim| {
        !matches!(&roll.body.edge(rim.edge).curve, Some(Curve::Circle(c))
            if along(c.frame.z) && on(c.frame.origin))
    }) {
        return None;
    }
    let local = |p: Point3| {
        let d = p - origin;
        (Vec2::new(d.dot(x), d.dot(z)), d.dot(frame.y))
    };
    let (centre, off) = local(sec.centre);
    let mut contact = [Vec2::ZERO; 2];
    let mut offs = [off, 0.0, 0.0];
    for k in 0..2 {
        (contact[k], offs[k + 1]) = local(sec.contact[k]);
    }
    if sec.face != faces || offs.iter().any(|o| o.abs() > tol::LINEAR) || centre.x <= roll.radius {
        return None;
    }
    let angle = |q: Vec2| (q.y - centre.y).atan2(q.x - centre.x);
    let t0 = angle(contact[0]);
    let t1 = t0 + (angle(contact[1]) - t0 + PI).rem_euclid(TAU) - PI;
    let ring = Ring {
        frame,
        centre,
        contact,
        face: faces,
        tube: [t0, t1],
    };
    // Each contact circle in its face all the way round, by the face's own trimmed domain, at
    // even steps of a turn.
    let inside = (0..RING_STEPS).all(|j| {
        let sec = ring.section(TAU * j as f64 / RING_STEPS as f64, roll.radius);
        (0..2).all(|k| {
            roll.domains
                .get(&faces[k])
                .is_some_and(|d| d.locate(sec.contact[k]) != Where::Outside)
        })
    });
    inside.then_some(ring)
}

/// The pipe about the spine `roll`'s chain runs along, where the part of it a convex chain's blend
/// takes is certified not to fold. Which spine is a lookup, not a judgement of the geometry: the
/// caller names each spine by the edge it lies beside, that edge's curve and range as they are in
/// the solid filleted ([`Spine`]), and every edge of the chain must be named, all by one spine.
/// The geometry is the caller's to vouch for: an offset's ball, touching both faces moved by its
/// radius, has its centre on the edge as it was before the move.
///
/// The fold is certified where the radius is below the spine's least radius of curvature, so the
/// whole pipe is regular; or for a conic spine with the blend on the outside of its bend, between
/// a plane through the spine (its contact along the plane's normal, the pipe's `n`) and an
/// extrusion along `n` (its contact square to both, along `±m`), on the side away from the
/// conic's centre of curvature, where the pipe's rate along the spine is the spine's own times
/// `1 + r·κ`, never less. The extrusion's contact is `±m` all along, never nothing, so which side
/// it is on is the same everywhere, and is read at the chain's middle. `None` otherwise.
fn exact_spine(roll: &Roll) -> Option<Pipe> {
    if !roll.shape.steady_ball()
        || roll.spines.is_empty()
        || roll.side > 0.0
        || roll.links.is_empty()
    {
        return None;
    }
    let named = |e: EdgeId| {
        let x = roll.body.edge(e);
        roll.spines
            .iter()
            .find(|s| x.curve.as_ref() == Some(&s.along) && x.range == s.along_range)
    };
    // Every edge of the chain named, by stretches of one spine curve: the pipe runs over them all,
    // round the spine's whole period where the chain closes on a periodic spine.
    let first = named(roll.links[0].edge)?;
    let (mut lo, mut hi) = first.spine_range;
    for l in &roll.links {
        let s = named(l.edge)?;
        if s.spine != first.spine {
            return None;
        }
        (lo, hi) = (lo.min(s.spine_range.0), hi.max(s.spine_range.1));
    }
    let curve = first.spine.clone();
    let range = match (roll.closed, curve.period()) {
        (true, Some(p)) => (lo, lo + p),
        _ => (lo, hi),
    };
    let pipe = Pipe::new(curve.clone(), range, roll.radius)?;
    let regular = crate::sweep::least_bend_radius(&curve, range, pipe.normal)
        .is_some_and(|least| roll.radius < least);
    if regular {
        return Some(pipe);
    }
    if !matches!(curve, Curve::Ellipse(_) | Curve::Circle(_)) || roll.links.is_empty() {
        return None;
    }
    let n = pipe.normal;
    // The chain's faces on its sides 0 and 1, as the sections' contacts are.
    let faces = roll.links[0].faces;
    let plane = |f: FaceId| match &roll.body.face(f).surface {
        Surface::Plane(p) => p.frame.z.cross(n).norm() <= tol::ANGULAR,
        _ => false,
    };
    let along = |f: FaceId| match &roll.body.face(f).surface {
        Surface::Extrusion(e) => e
            .dir
            .unit()
            .is_some_and(|d| d.cross(n).norm() <= tol::ANGULAR),
        Surface::Cylinder(c) => c.frame.z.cross(n).norm() <= tol::ANGULAR,
        _ => false,
    };
    let side = match (
        plane(faces[0]) && along(faces[1]),
        plane(faces[1]) && along(faces[0]),
    ) {
        (true, _) => 1,
        (_, true) => 0,
        _ => return None,
    };
    if roll.links.iter().any(|l| l.faces != faces) {
        return None;
    }
    // A conic turns about its centre of curvature on the side of `m = n × T`, its frame's normal
    // being `n`: the extrusion's contact must lie on the other side.
    let mid = roll.raw_section(0.5 * roll.total, None).ok()?;
    let u = curve.project(
        mid.centre,
        range.0,
        range.1.max(range.0 + curve.period().unwrap_or(0.0)),
    );
    let (_, d) = curve.d1(u);
    let m = n.cross(d.unit()?);
    ((mid.contact[side] - mid.centre).dot(m) < 0.0).then_some(pipe)
}

impl Roll<'_> {
    fn wrap(&self, s: f64) -> f64 {
        if self.closed {
            s.rem_euclid(self.total)
        } else {
            s
        }
    }

    fn link_at(&self, s: f64) -> usize {
        let s = self.wrap(s);
        self.links
            .iter()
            .rposition(|l| l.s0 <= s + 1e-12)
            .unwrap_or(0)
    }

    /// The point and unit tangent of link `i`'s edge `d` along it from its start in `s`; `d` past
    /// either end reads the edge's curve continued past its range, but not on past a corner where
    /// a closed curve closes, beyond which it goes back along the curve's other end.
    fn on_link(&self, i: usize, d: f64) -> Result<(Point3, Vec3)> {
        let l = &self.links[i];
        let e = self.body.edge(l.edge);
        let t = if l.forward {
            e.range.0 + d
        } else {
            e.range.1 - d
        };
        let curve = e.curve.as_ref().expect("a picked edge has a curve");
        let (p, dt) = match curve {
            Curve::Nurbs(n) => n.run_on(t),
            c => c.d1(t),
        };
        if let Curve::Nurbs(n) = curve
            && let Some(period) = n.period().filter(|_| n.closes_at_a_corner())
        {
            let (a, _) = n.domain();
            let corner = a + period * ((0.5 * (e.range.0 + e.range.1) - a) / period).floor();
            let slack = tol::param(dt.norm());
            if t < corner - slack || t > corner + period + slack {
                return unsupported("that runs on past a corner where its own curve closes");
            }
        }
        let Some(along) = (if l.forward { dt } else { -dt }).unit() else {
            return unsupported("on an edge with no tangent");
        };
        // A bevel stands square to the junction. Differentiating the
        // fitted intersection magnifies its error at short knot spans;
        // the two surface normals give the tangent directly. Keep the
        // curve's sense, and its tangent where the faces only graze.
        if matches!(self.shape, Shape::Bevel { .. } | Shape::Angled { .. })
            && matches!(e.curve, Some(Curve::Intersection(_)))
            && l.faces
                .iter()
                .all(|&f| matches!(self.surface(f), Surface::Cylinder(_) | Surface::Cone(_)))
        {
            let [u, v] = l.faces.map(|f| self.foot_on(f, p).1);
            let t = u.cross(v);
            // Near a graze, normalizing the cross product magnifies
            // the error in the normals at the fitted point.
            let sine = t.norm();
            let sense = t.dot(along);
            if sine > NEARLY_TANGENT && sense.abs() > tol::ANGULAR {
                return Ok((p, t * (sense.signum() / sine)));
            }
        }
        Ok((p, along))
    }

    /// The way the centres' path runs where the ball's contact normals are `na` and `nb`: along
    /// their cross product. Where the blend dies out at an end ([`Vanish`]) the two normals close
    /// on each other there and their cross product comes to nothing: below [`CLOSING`], the sine
    /// between them, the way turns from it to the chain's tangent `along`, which the path runs
    /// along at that end, as the sine falls.
    fn path_way(&self, na: Vec3, nb: Vec3, along: Vec3) -> Vec3 {
        let x = na.cross(nb);
        let sine = x.norm();
        if sine >= CLOSING || self.vanish.iter().all(Option::is_none) {
            return x.unit_or_zero();
        }
        // Smoothly, to the third derivative where the turn begins and where it ends, so the
        // sections kink nowhere a fit through them has to follow.
        let t = sine / CLOSING;
        let w = t.powi(4) * (35.0 - 84.0 * t + 70.0 * t * t - 20.0 * t.powi(3));
        let along = if x.dot(along) < 0.0 { -along } else { along };
        (x.unit_or_zero() * w + along * (1.0 - w)).unit_or_zero()
    }

    /// The chain's point and unit tangent at `s`, and the link it lies on. Past an open chain's
    /// end it runs on as [`Roll::past`] says: along its end edge's curve continued past the edge's
    /// range, so the sections turn smoothly through the end and one cubic follows them across it,
    /// or straight along its tangent there.
    fn chain_at(&self, s: f64) -> Result<(Point3, Vec3, usize)> {
        let s = self.wrap(s);
        let last = self.links.len() - 1;
        if !self.closed && s < 0.0 {
            return match self.past {
                Past::Curve => {
                    let (p, d) = self.on_link(0, s)?;
                    Ok((p, d, 0))
                }
                Past::Straight => {
                    let (p, d) = self.on_link(0, 0.0)?;
                    Ok((p + d * s, d, 0))
                }
            };
        }
        if !self.closed && s > self.total {
            let len = self.links[last].len;
            return match self.past {
                Past::Curve => {
                    let (p, d) = self.on_link(last, len + (s - self.total))?;
                    Ok((p, d, last))
                }
                Past::Straight => {
                    let (p, d) = self.on_link(last, len)?;
                    Ok((p + d * (s - self.total), d, last))
                }
            };
        }
        let i = self.link_at(s);
        let l = &self.links[i];
        let (p, d) = self.on_link(i, (s - l.s0).clamp(0.0, l.len))?;
        // At a vertex between two links, which meet tangentially only to within the chain's
        // tolerance, the section square to either stands off the other's by the kink times the
        // ball's reach. Where the segments end on the limits of their sections, the section
        // there stands square to neither but between: shared by the segments either side, each
        // of which runs on to it from the section square to its own link ([`Roll::limits`]), it
        // lies half that step from each.
        if s == l.s0 && (i > 0 || self.closed) {
            let h = (i + self.links.len() - 1) % self.links.len();
            let (_, before) = self.on_link(h, self.links[h].len)?;
            if self.limits
                && let Some(mean) = (before + d).unit()
            {
                return Ok((p, mean, i));
            }
        }
        Ok((p, d, i))
    }

    /// Raw `s` on link `i`, as far along it from its start, by whole turns of a closed chain to
    /// the nearest to the link's middle: past its ends on its own edge's curve.
    fn on(&self, i: usize, s: f64) -> (usize, f64) {
        let l = &self.links[i];
        let mut d = s - l.s0;
        if self.closed {
            d -= self.total * ((d - 0.5 * l.len) / self.total).round();
        }
        (i, d)
    }

    /// The raw parameters strictly between `p` and `q` on link `i` where its edge's curve, a
    /// spline, has a knot: its second derivative turns there, and so the rate [`Roll::speed`].
    fn knots(&self, i: usize, p: f64, q: f64) -> Vec<f64> {
        let l = &self.links[i];
        let e = self.body.edge(l.edge);
        let knots: &[f64] = match e.curve.as_ref() {
            Some(Curve::Nurbs(c)) => c.knots(),
            Some(c) => c.spline().map_or(&[], |b| b.knots()),
            None => &[],
        };
        // The raw parameter of the link's start, by whole turns near `p`.
        let base = p - self.on(i, p).1;
        let mut out: Vec<f64> = knots
            .iter()
            .map(|&t| {
                base + if l.forward {
                    t - e.range.0
                } else {
                    e.range.1 - t
                }
            })
            .filter(|&s| s > p + 1e-12 * (q - p) && s < q - 1e-12 * (q - p))
            .collect();
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
    }

    /// The chain's point at `d` along link `i` and its first and second derivatives in `s`.
    fn chain_d2(&self, (i, d): (usize, f64)) -> (Point3, Vec3, Vec3) {
        let l = &self.links[i];
        let e = self.body.edge(l.edge);
        let t = if l.forward {
            e.range.0 + d
        } else {
            e.range.1 - d
        };
        let (p, dt, dd) = e.curve.as_ref().expect("a picked edge has a curve").d2(t);
        (p, if l.forward { dt } else { -dt }, dd)
    }

    /// How fast the ball's centre runs along its path per unit of raw `s`, at the section `sec`
    /// square to the chain at `at`. The centre stays at the radius from both surfaces, so it moves
    /// along their normals' cross product `D`, at some rate `μ`; and it stays in the plane square
    /// to the chain, `(c − e)·T = 0`, whose derivative in `s` is `μ D·T − |e′| + (c − e)·T′ = 0`,
    /// `T′` the turn of the chain's unit tangent. So `μ = (|e′| − (c − e)·T′)/(D·T)`, which jumps
    /// at a chain vertex with the chain's curvature and with the speed of its parameter, though the
    /// path itself does not.
    fn speed(&self, at: (usize, f64), sec: &Section) -> Result<f64> {
        let (e, de, dde) = self.chain_d2(at);
        let i = at.0;
        let rate = de.norm();
        let Some(t) = de.unit() else {
            return unsupported("on an edge with no tangent");
        };
        let turn = (dde - t * dde.dot(t)) / rate;
        let (_, na, _) = self.foot(i, 0, sec.centre);
        let (_, nb, _) = self.foot(i, 1, sec.centre);
        // The centre stays the radius from both faces, on the side `side` of each, so it moves
        // along each normal as `side·r′` does. It stays in the plane square to the chain, which
        // moves along the chain at `rate` and turns by `turn`.
        let dr = self.side * self.radius_rate(Place::On(at.0, at.1));
        let ahead = rate - (sec.centre - e).dot(turn);
        Ok(centre_rate(t, ahead, [na, nb], dr)?.norm())
    }

    /// The chain's speed `|e′|` in raw `s` and the turn `T′` of its unit tangent at `at`, as
    /// [`Roll::chain_at`] runs it on past an open chain's ends: along the end edge's curve, or
    /// straight, where it does not turn and `s` is length.
    fn rates(&self, at: Place) -> (f64, Vec3) {
        let link_d = match at {
            Place::On(i, d) => (i, d),
            Place::Raw(s) => {
                let s = self.wrap(s);
                let last = self.links.len() - 1;
                let past = !self.closed && (s < 0.0 || s > self.total);
                if past && self.past == Past::Straight {
                    return (1.0, Vec3::ZERO);
                }
                if !self.closed && s < 0.0 {
                    (0, s)
                } else if !self.closed && s > self.total {
                    (last, self.links[last].len + (s - self.total))
                } else {
                    let i = self.link_at(s);
                    (i, (s - self.links[i].s0).clamp(0.0, self.links[i].len))
                }
            }
        };
        let (_, de, dde) = self.chain_d2(link_d);
        let rate = de.norm();
        let Some(t) = de.unit() else {
            return (rate, Vec3::ZERO);
        };
        (rate, (dde - t * dde.dot(t)) / rate)
    }

    /// Whether the section `sec` at blend parameter `u`, square to the chain, reaches past the
    /// chain's centre of curvature, where the sections fold back over the ones before them. Its
    /// plane `(x − e)·T = 0`, differentiated in raw `s`, moves each of its points `x` along the
    /// chain's tangent at `∂x/∂s·T = |e′| − (x − e)·T′`, linear in `x`: the sweep is regular only
    /// where that is positive at every point of the section. Over a bevel it is least at an end;
    /// over an arc at an end or where the arc points along `T′`, which is found in closed form.
    /// A ball's contacts are its centre's nearest points on the faces, so its sections do not
    /// reach that far where its centre settles; a bevel's and a circle's are points of the faces'
    /// traces in the plane, which reach past wherever their sizes do (a chamfer wider than an
    /// ellipse's least radius of curvature, at the ends of its long axis). Square to the
    /// centres' path the planes turn otherwise, and this is not asked.
    fn folds(&self, at: Place, sec: &Section) -> Result<bool> {
        if self.spine || self.chord_at(at).is_some() {
            return Ok(false);
        }
        let (e, _, _) = self.frame(at)?;
        let (rate, turn) = self.rates(at);
        let mut reach = (sec.contact[0] - e)
            .dot(turn)
            .max((sec.contact[1] - e).dot(turn));
        if let Some(r) = sec.radius {
            let (a, b) = (sec.contact[0] - sec.centre, sec.contact[1] - sec.centre);
            // The direction in the arc's plane along which `T′` points, where the arc, less than
            // a half turn, passes it.
            if let Some(n) = a.cross(b).unit()
                && let Some(q) = (turn - n * turn.dot(n)).unit()
                && a.cross(q).dot(n) >= 0.0
                && q.cross(b).dot(n) >= 0.0
            {
                reach = reach.max((sec.centre - e).dot(turn) + r * q.dot(turn));
            }
        }
        Ok(rate - reach <= 0.0)
    }

    /// The stretch holding `x`, a raw or blend parameter (the two agree at a stretch's ends), and
    /// `x` moved by whole periods into it.
    ///
    /// Round a closed chain a stretch past its start runs from its lower cut to its upper one a
    /// period on, and the two are one cut, its two ends. An `x` already in a stretch, as a
    /// segment's own parameters are, is kept as it is: a segment ending at the upper cut ends on
    /// the stretch's last section there, not on its first a period back.
    fn stretch_of(&self, x: f64) -> Option<(&Stretch, f64)> {
        if let Some(st) = self.stretches.iter().find(|st| x >= st.lo && x <= st.hi) {
            return Some((st, x));
        }
        let w = self.wrap(x);
        self.stretches.iter().find_map(|st| {
            let y = if self.closed && w < st.lo {
                w + self.total
            } else {
                w
            };
            (y >= st.lo && y <= st.hi).then_some((st, y))
        })
    }

    /// Where the section at blend parameter `u` is square to the chain: at the raw `s` equal to
    /// it outside every stretch, and on a stretch's own link inside one.
    fn place(&self, u: f64) -> Place {
        match self.stretch_of(u) {
            Some((st, y)) => {
                let (i, s) = st.to_raw(y);
                let (i, d) = self.on(i, s);
                Place::On(i, d)
            }
            None => Place::Raw(u),
        }
    }

    /// [`Roll::place`] for a segment on link `i`: for a bevel or a circle, square to that link's
    /// own curve, run on past its ends, rather than to whichever link holds `u`. At a vertex the
    /// links' tangents agree only to within [`tol::TANGENT`], so the section there square to the
    /// next link can lie that far times its reach from the one the segment's own sections run on
    /// to: a step the fit cannot follow, which no sampling closes (1.3e-8 at a vane's foot on a
    /// spherical crown, chamfered 1). The segment's end then stands off the section shared with
    /// the next by as much, within the tolerance. A ball's sections stay where they were made: a
    /// ball in any plane through the chain's point touches both faces, so its section lies on the
    /// one true round whichever link it was found square to, and the end section a segment shares
    /// with the next is exact. Square to its own link, it would end on another ball a little way
    /// along the centres' path, and the two would part there.
    fn place_in(&self, i: usize, u: f64) -> Place {
        let past = !self.closed && (u < 0.0 || u > self.total);
        match self.stretch_of(u) {
            _ if self.shape.ball() => self.place(u),
            Some(_) => self.place(u),
            // Run on straight past an open chain's end, where the link's curve is not followed.
            None if past && self.past == Past::Straight => Place::Raw(u),
            None => {
                let (i, d) = self.on(i, u);
                Place::On(i, d)
            }
        }
    }

    /// Where `at` lies within a [`Chord`]: the chord's point there, its direction, and the link
    /// whose faces the contacts lie on. Its ends are within it: at the crossing the section is
    /// the chord's own, the ball the crossing was found with, for the segments either side of it
    /// alike. By the chain a second ball may stand there.
    fn chord_at(&self, at: Place) -> Option<(Point3, Vec3, usize)> {
        if self.chords.is_empty() {
            return None;
        }
        let raw = self.raw_of(at);
        let slack = 1e-12 * (1.0 + self.total);
        let c = self
            .chords
            .iter()
            .find(|c| raw >= c.lo - slack && raw <= c.hi + slack)?;
        let along = (c.to - c.from).unit()?;
        let f = (raw - c.lo) / (c.hi - c.lo);
        Some((c.from + (c.to - c.from) * f, along, c.link))
    }

    /// Whether the section at `at` stands square to the centres' path: where the roll's do, off
    /// a [`Chord`], whose sections stand square to it.
    fn path_square(&self, at: Place) -> bool {
        self.spine && self.chord_at(at).is_none()
    }

    /// The chain's point and unit tangent at `at`, and the link it lies on: along the end link of
    /// an end where the blend dies out, the tangent less its lean there and the point moved by
    /// its shift ([`Vanish`]); a chain of one link dying out at both ends takes each end's, each
    /// in full at its own end and none at the other. Within a [`Chord`], the chord's.
    fn frame(&self, at: Place) -> Result<(Point3, Vec3, usize)> {
        if let Some(found) = self.chord_at(at) {
            return Ok(found);
        }
        let (p, along, i) = match at {
            Place::Raw(s) => self.chain_at(s)?,
            Place::On(i, d) => {
                let (p, along) = self.on_link(i, d)?;
                (p, along, i)
            }
        };
        let raw = self.raw_of(at);
        let end_link = |w: usize| if w == 0 { 0 } else { self.links.len() - 1 };
        let (mut p, mut along) = (p, along);
        let mut turned = false;
        for (w, end) in self.vanish.iter().enumerate() {
            if let Some(end) = end
                && i == end_link(w)
            {
                let near = 1.0 - (raw - end.s).abs() / end.span;
                if near > 0.0 {
                    along -= end.lean * near;
                    p += end.shift * near;
                    turned = true;
                }
            }
        }
        if !turned {
            return Ok((p, along, i));
        }
        let Some(along) = along.unit() else {
            return unsupported("on an edge with no tangent");
        };
        Ok((p, along, i))
    }

    /// The blend parameter of the section at raw chain parameter `s`.
    fn blend_at(&self, s: f64) -> f64 {
        match self.stretch_of(s) {
            Some((st, y)) => self.wrap(st.to_blend(y)),
            None => s,
        }
    }

    fn surface(&self, f: FaceId) -> &Surface {
        &self.body.face(f).surface
    }

    /// The nearest point to `q` on face `f`'s surface, and the outward normal there. A spline
    /// surface, and an extrusion of a curve that is not closed, runs on past the edge of its
    /// parameters as its end spans' polynomials, so a ball rolling on past the chain's end keeps
    /// a smooth contact instead of one held at that edge.
    fn foot_on(&self, f: FaceId, q: Point3) -> (Point3, Vec3) {
        let (p, nrm, _) = self.foot_on_at(f, q);
        (p, nrm)
    }

    /// [`Roll::foot_on`] with the foot's parameters on the surface.
    fn foot_on_at(&self, f: FaceId, q: Point3) -> (Point3, Vec3, Vec2) {
        // A section's Newton asks for a foot again at the point it has just asked at, as it
        // settles: the last few a face gave are kept in its memo ([`FaceMemo::feet`]), each for
        // the point it was asked at, to the bit.
        let key = [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()];
        let memo = self.body.memo(f);
        if let Ok(feet) = memo.feet.lock()
            && let Some((_, foot)) = feet.iter().rev().find(|(k, _)| *k == key)
        {
            return *foot;
        }
        let foot = self.foot_on_anew(f, q);
        if let Ok(mut feet) = memo.feet.lock() {
            if feet.len() >= FEET_KEPT {
                feet.remove(0);
            }
            feet.push((key, foot));
        }
        foot
    }

    /// [`Roll::foot_on_at`], worked out.
    fn foot_on_anew(&self, f: FaceId, q: Point3) -> (Point3, Vec3, Vec2) {
        let s = self.surface(f);
        let uv = s.project(q);
        if let Surface::Nurbs(n) = s {
            let uv = extended_foot(n, q, uv).unwrap_or(uv);
            return self.foot_there(f, n, q, uv);
        }
        if let Some(foot) = self.foot_on_extrusion(f, q, uv) {
            return foot;
        }
        let p = s.eval(uv.x, uv.y);
        (p, outward(self.body, f, p), uv)
    }

    /// The foot of `q` on face `f`'s surface, an extrusion of a curve that is not closed, by
    /// Newton on the curve's parameter from `uv`, and the outward normal there. A projection's
    /// steps leave out the curve's bend, so they overshoot and stop short where the ball's radius
    /// nears the curve's own, and it seeks only within the curve's parameters; these steps follow
    /// the bend and run on past the curve's ends as its end spans' polynomials, as a spline
    /// surface's foot does ([`extended_foot`]). None where they do not settle on a point that is
    /// no farther from `q`, or where the curve runs there at under half its speed at `uv`, as its
    /// run on does nearing a cusp, where its normal turns at once.
    fn foot_on_extrusion(&self, f: FaceId, q: Point3, uv: Vec2) -> Option<(Point3, Vec3, Vec2)> {
        let s = self.surface(f);
        let Surface::Extrusion(e) = s else {
            return None;
        };
        if e.curve.period().is_some() {
            return None;
        }
        let foot = extrusion_near(e, q, uv.x)?;
        let p = s.eval(foot.x, foot.y);
        let speed = |u: f64| e.curve.d1(u).1.cross(e.dir).norm();
        if p.dist(q) > s.eval(uv.x, uv.y).dist(q) + tol::LINEAR || speed(foot.x) < 0.5 * speed(uv.x)
        {
            return None;
        }
        let nrm = s.normal(foot.x, foot.y);
        let nrm = if self.body.face(f).reversed {
            -nrm
        } else {
            nrm
        };
        Some((p, nrm, foot))
    }

    /// The foot of `q` on face `f`'s spline surface `n` found at `uv`, polished by Newton to the
    /// rounding of its coordinates, with the outward normal there. A search stops within a
    /// tolerance of the foot, short of it by an amount that depends on where it started: a foot
    /// carried on and one sought would differ by that much, and so would the sections settled
    /// on them, enough to tip what is decided at a tolerance further on, one way on one maths
    /// library and the other way on another. Polished, a foot is the same wherever its search
    /// began.
    fn foot_there(&self, f: FaceId, n: &NurbsSurface, q: Point3, uv: Vec2) -> (Point3, Vec3, Vec2) {
        let uv = polished_foot(n, q, uv);
        let (p, nrm) = if within_domain(n, uv) {
            (n.eval(uv.x, uv.y), self.surface(f).normal(uv.x, uv.y))
        } else {
            let (p, du, dv) = n.d1_by_polys(uv.x, uv.y);
            (
                p,
                du.cross(dv)
                    .unit()
                    .unwrap_or_else(|| self.surface(f).normal(uv.x, uv.y)),
            )
        };
        (
            p,
            if self.body.face(f).reversed {
                -nrm
            } else {
                nrm
            },
            uv,
        )
    }

    /// The foot on face `f`'s surface of `q`, found by Newton from the parameters `hint` of a foot
    /// of a point near it, and the outward normal there: the stationary point of the distance
    /// nearest the hint, which the caller confirms is the nearest point once its own iteration
    /// has settled ([`Roll::settled_on`]).
    fn foot_near(&self, f: FaceId, q: Point3, hint: Vec2) -> (Point3, Vec3, Vec2) {
        let s = self.surface(f);
        let reversed = self.body.face(f).reversed;
        // A spline's foot past the edge of its parameters lies on its end spans run on, as
        // [`Roll::foot_on`] finds it: carried on from there, or from the edge.
        if let Surface::Nurbs(ns) = s {
            let start = if within_domain(ns, hint) {
                s.project_onward_at(q, hint).0
            } else {
                hint
            };
            let uv = if !within_domain(ns, start) || on_domain_edge(ns, start) {
                extended_foot_from(ns, q, start).unwrap_or(start)
            } else {
                start
            };
            return self.foot_there(f, ns, q, uv);
        }
        if let Some(foot) = self.foot_on_extrusion(f, q, hint) {
            return foot;
        }
        let (uv, p, n) = s.project_onward_at(q, hint);
        (p, if reversed { -n } else { n }, uv)
    }

    /// The junctions on side `k` at either end of link `i`.
    fn near(&self, i: usize, k: usize) -> Vec<&Junction> {
        let n = self.links.len();
        let mut out = Vec::new();
        if self.closed || i > 0 {
            out.extend(self.joints[(i + n - 1) % n][k].as_ref());
        }
        if self.closed || i + 1 < n {
            out.extend(self.joints[i][k].as_ref());
        }
        out
    }

    /// How far the point `p` of slide `sl`'s own face's surface lies past its edge, off the face:
    /// across the edge's nearest point, square to it in the surface. None where no point of the
    /// edge itself is nearest, `p` lying off either end of it.
    fn beyond(&self, sl: &Slide, p: Point3) -> Option<f64> {
        let x = self.body.edge(sl.edge);
        let c = x.curve.as_ref()?;
        let t = nearest_param(c, p, x.range).ok()?;
        let slack = 1e-9 * (x.range.1 - x.range.0);
        if t < x.range.0 - slack || t > x.range.1 + slack {
            return None;
        }
        let (q, d) = c.d1(t);
        // The face lies on the left of its own use of the edge, seen from outside.
        let along = if sl.reversed { -d } else { d };
        let into = outward(self.body, sl.own, q).cross(along).unit()?;
        Some(-(p - q).dot(into))
    }

    /// Side `k`'s faces about link `i`: its own, and those at the junctions at either end of the
    /// link and of the links either side of it. At a chain vertex a section is made on the link
    /// after it; where the ball stops at a corner rounded as it is and turns there, its contact
    /// may still lie on the face before the corner's round, one junction back, and a foot on the
    /// link's own face's surface off that face would stand for it.
    fn about(&self, i: usize, k: usize) -> Vec<FaceId> {
        let n = self.links.len();
        let mut faces = vec![self.links[i].faces[k]];
        let mut links = vec![i];
        if self.closed || i > 0 {
            links.push((i + n - 1) % n);
        }
        if self.closed || i + 1 < n {
            links.push((i + 1) % n);
        }
        for l in links {
            for j in self.near(l, k) {
                for f in [j.before, j.after] {
                    if !faces.contains(&f) {
                        faces.push(f);
                    }
                }
            }
        }
        faces
    }

    /// Side `k`'s contact for a centre `q` near link `i`: the nearest foot on that side's faces
    /// about the link ([`Roll::about`]) that lies in its face, by the face's own trimmed domain. A
    /// foot on the face across a [`Slide`] counts only where the own face's foot lies past the edge
    /// between them. Where none does (past an open chain's end, or where the strip runs off its
    /// face over an edge that is not tangent) the ball rolls on the link's own face's surface.
    fn foot(&self, i: usize, k: usize, q: Point3) -> (Point3, Vec3, FaceId) {
        let (p, nrm, f, _) = self.foot_at(i, k, q);
        (p, nrm, f)
    }

    /// [`Roll::foot`] with the foot's parameters on its face's surface.
    fn foot_at(&self, i: usize, k: usize, q: Point3) -> (Point3, Vec3, FaceId, Vec2) {
        let own = self.links[i].faces[k];
        let (p, nrm, uv) = self.foot_on_at(own, q);
        if self.rims.iter().any(|r| r.k == k && r.own == own)
            && let Some(foot) = self.rim_foot(k, own, q, (p, uv))
        {
            return foot;
        }
        let in_face = |f: FaceId, p: Point3, uv: Vec2| self.on_face_at(f, p, Some(uv));
        // A foot on the own face's surface can lie in another face only where the two surfaces meet,
        // along the curve between them: far from every such curve it is the contact.
        let far_from = |e: EdgeId| {
            let x = self.body.edge(e);
            match x.curve.as_ref() {
                Some(c @ (Curve::Line(_) | Curve::Circle(_))) => nearest_param(c, p, x.range)
                    .map(|t| c.eval(t).dist(p) > 4.0 * self.radius)
                    .unwrap_or(false),
                _ => false,
            }
        };
        let slides = || {
            self.slides
                .iter()
                .filter(move |sl| sl.k == k && sl.own == own)
        };
        // Every junction whose faces [`Roll::about`] searches: this link's and its neighbours'.
        // A face beyond one at the neighbour's far end is searched too, and a foot on the own
        // surface near it, though far from this link's own, may lie off the own face.
        let n = self.links.len();
        let mut links = vec![i];
        if self.closed || i > 0 {
            links.push((i + n - 1) % n);
        }
        if self.closed || i + 1 < n {
            links.push((i + 1) % n);
        }
        let far = links
            .iter()
            .flat_map(|&l| self.near(l, k))
            .filter(|j| !j.seam)
            .all(|j| far_from(j.edge))
            && slides().all(|sl| far_from(sl.edge))
            && self
                .rims
                .iter()
                .filter(|r| r.k == k && r.own == own)
                .all(|r| far_from(r.edge));
        // With no other face on this side about the link, or a foot in the link's own face, that
        // is the contact: a foot lies inside at most one face.
        // A foot is the nearest point only where the way to `q` stands square to the surface:
        // past the edge of a spline's parameters the point found is the edge's, at an angle, and
        // on the face's boundary there, which a foot on the face beyond stands for.
        let square = |p: Point3, n: Vec3| {
            let d = q - p;
            (d - n * d.dot(n)).norm() <= 1e-6 * (d.norm() + self.radius)
        };
        if (far || in_face(own, p, uv)) && square(p, nrm) {
            return (p, nrm, own, uv);
        }
        let mut faces = self.about(i, k);
        for sl in slides() {
            // A projection clamped to the limit of a fitted surface need not
            // lie beyond its edge, even when the ball already touches the
            // next face. Only a normal foot can rule that face out.
            if !faces.contains(&sl.onto)
                && (!square(p, nrm) || self.beyond(sl, p).is_some_and(|d| d > 0.0))
            {
                faces.push(sl.onto);
            }
        }
        let mut best: Option<(f64, Point3, Vec3, FaceId, Vec2)> = None;
        for f in faces {
            if f == own {
                continue;
            }
            let (p, nrm, uv) = self.foot_on_at(f, q);
            let inside = in_face(f, p, uv) && square(p, nrm);
            let d = p.dist(q);
            if inside && best.is_none_or(|b| d < b.0) {
                best = Some((d, p, nrm, f, uv));
            }
        }
        match best {
            Some((_, p, nrm, f, uv)) => (p, nrm, f, uv),
            None => (p, nrm, own, uv),
        }
    }

    /// Side `k`'s contact for a centre `q` where the ball rides a [`Rim`] of the own face `own`,
    /// `near` being the centre's foot on the face's surface: the rim's nearest point, where the
    /// ball touching the edge there cuts into neither face at it. That is where the way from the
    /// point to `q`, on the ball's side, lies between the two faces' outward normals: a ball
    /// leaning further would cut into the face it leans toward, and one leaning less, short of
    /// the own face's normal, touches the face within the rim. The normal given is that way's, as
    /// a face's foot gives its surface's: the distance to the edge falls along it.
    ///
    /// The point is the edge's as it lies on the own face's surface, which the edge's curve
    /// follows only as nearly as it was found: so where the ball comes onto the rim, the way to
    /// `q` the face's normal there, the point is the centre's foot on the face, and the contact's
    /// path is unbroken.
    fn rim_foot(
        &self,
        k: usize,
        own: FaceId,
        q: Point3,
        near: (Point3, Vec2),
    ) -> Option<(Point3, Vec3, FaceId, Vec2)> {
        let (near, near_uv) = near;
        let surface = self.surface(own);
        let flip = if self.body.face(own).reversed {
            -1.0
        } else {
            1.0
        };
        let mut best: Option<(f64, Point3, Vec3, Vec2)> = None;
        for rim in self.rims.iter().filter(|r| r.k == k && r.own == own) {
            // The ball's contact has not left the face far behind: a rim far round the face is
            // none of this contact's.
            let (lo, hi) = (rim.bounds.min, rim.bounds.max);
            let r = self.radius;
            if near.x < lo.x - r
                || near.x > hi.x + r
                || near.y < lo.y - r
                || near.y > hi.y + r
                || near.z < lo.z - r
                || near.z > hi.z + r
            {
                continue;
            }
            let x = self.body.edge(rim.edge);
            let c = x.curve.as_ref()?;
            let mut t = rim_nearest(c, &rim.points, q, x.range);
            // Past an end the rim runs on from, its nearest point on the curve run on.
            if rim.runs_on != [false; 2]
                && matches!(c, Curve::Line(_) | Curve::Circle(_))
                && let Ok(u) = nearest_param(c, q, x.range)
                && ((u < x.range.0 && rim.runs_on[0]) || (u > x.range.1 && rim.runs_on[1]))
            {
                t = u;
            }
            let (mut on_curve, mut along) = c.d1(t);
            if on_curve.dist(near) > r {
                continue;
            }
            if let (Surface::Cylinder(a), Surface::Cylinder(b)) = (surface, self.surface(rim.other))
                && let Some((p, tangent)) = cylinder_rim_foot(a, b, q, on_curve)
                && (p.dist(on_curve) <= tol::LINEAR
                    || nearest_param(c, p, x.range).is_ok_and(|u| {
                        c.eval(u.clamp(x.range.0, x.range.1)).dist(p) <= tol::LINEAR
                    }))
            {
                on_curve = p;
                along = tangent;
            }
            let (e, _, uv) = self.foot_near(own, on_curve, near_uv);
            if e.dist(on_curve) > tol::LINEAR {
                continue;
            }
            let d = q - e;
            let dist = d.norm();
            let (Some(way), Some(along)) = (d.unit(), along.unit()) else {
                continue;
            };
            // Nearest within the edge, not at an end of it: square to the edge there.
            if way.dot(along).abs() > 1e-6 {
                continue;
            }
            let v = way * self.side;
            let na = surface.normal(uv.x, uv.y) * flip;
            let nb = outward(self.body, rim.other, e);
            // v = α na + β nb: β more than nothing, the ball leaning past the own face's normal,
            // and α no less, not past the other's.
            let g = na.dot(nb);
            let det = 1.0 - g * g;
            if det <= 1e-12 {
                continue;
            }
            let (va, vb) = (v.dot(na), v.dot(nb));
            let (alpha, beta) = ((va - g * vb) / det, (vb - g * va) / det);
            if alpha < 0.0 || beta <= 0.0 {
                continue;
            }
            if best.is_none_or(|b| dist < b.0) {
                best = Some((dist, e, v, uv));
            }
        }
        let (_, e, v, uv) = best?;
        Some((e, v, own, uv))
    }

    /// The way a run's solid is carried off side `k`'s contact in `sec`, behind it, to a point
    /// `lift` away ([`tool`]): from the ball's centre through the contact, which off a face is
    /// its normal. On a [`Rim`] or within four lifts of one that way may lead into the opening
    /// past the rim, where the face across it leans over the contact's own: there it is turned
    /// toward the side of that face the solid lies on, its outward normal's round a convex chain
    /// and against it round a concave one, by as much as takes it 0.3 clear of the face at the rim
    /// itself and by less, evenly, out to four lifts from it, so the way turns smoothly as the
    /// contact comes onto the rim.
    fn behind_way(&self, k: usize, sec: &Section, lift: f64) -> Option<Vec3> {
        let away = (sec.contact[k] - sec.centre).unit()?;
        let reach = 4.0 * lift;
        let mut out = away;
        let mut nearest = reach;
        for rim in self
            .rims
            .iter()
            .filter(|r| r.k == k && r.own == sec.face[k])
        {
            let x = self.body.edge(rim.edge);
            let Some(c) = x.curve.as_ref() else {
                continue;
            };
            let Ok(t) = nearest_param(c, sec.contact[k], x.range) else {
                continue;
            };
            let e = c.eval(t.clamp(x.range.0, x.range.1));
            let d = e.dist(sec.contact[k]);
            if d >= nearest {
                continue;
            }
            nearest = d;
            // Behind a convex chain's contact the piece lies outside the body, on the side the
            // face across the rim faces; behind a concave chain's, inside it, against that face.
            let across = outward(self.body, rim.other, e) * -self.side;
            let turn = ((-away.dot(across)).max(0.0) + 0.3) * (1.0 - d / reach);
            out = (away + across * turn).unit()?;
        }
        Some(out)
    }

    /// Where a ball between `faces` comes to rest touching both at one point, near `point` where
    /// their outward normal is `nrm`: the point, the normal there and the ball's centre. The
    /// centre is the radius from both faces, its feet on the two one point: four conditions on
    /// its three coordinates that agree where the faces touch, met by Gauss and Newton's steps
    /// with rows taken by central differences. The feet part from each other evenly with the
    /// centre's distance along the path from there, so the point is as well found as the faces
    /// are known.
    fn dying(
        &self,
        faces: [FaceId; 2],
        point: Point3,
        nrm: Vec3,
        r: f64,
    ) -> Option<(Point3, Vec3, Point3)> {
        let u = nrm.any_perpendicular().unit()?;
        let v = nrm.cross(u);
        let miss = |c: Point3| -> [f64; 4] {
            let (a, na) = self.foot_on(faces[0], c);
            let (b, nb) = self.foot_on(faces[1], c);
            [
                (c - a).dot(na) - self.side * r,
                (c - b).dot(nb) - self.side * r,
                (a - b).dot(u),
                (a - b).dot(v),
            ]
        };
        let mut c = point + nrm * (self.side * r);
        let h = 1e-6 * r;
        for _ in 0..40 {
            let f = miss(c);
            // The rows' gradients, and the least-squares step from them.
            let mut j = [Vec3::ZERO; 4];
            for (axis, e) in [Vec3::X, Vec3::Y, Vec3::Z].into_iter().enumerate() {
                let (up, down) = (miss(c + e * h), miss(c - e * h));
                for k in 0..4 {
                    let d = (up[k] - down[k]) / (2.0 * h);
                    match axis {
                        0 => j[k].x = d,
                        1 => j[k].y = d,
                        _ => j[k].z = d,
                    }
                }
            }
            let mut rows = [Vec3::ZERO; 3];
            let mut rhs = [0.0; 3];
            for k in 0..4 {
                let g = [j[k].x, j[k].y, j[k].z];
                for (i, gi) in g.into_iter().enumerate() {
                    rows[i] += j[k] * gi;
                    rhs[i] += f[k] * gi;
                }
            }
            let step = solve3(rows, rhs)?;
            c -= step;
            if step.norm() <= 1e-3 * tol::LINEAR {
                let (a, na) = self.foot_on(faces[0], c);
                let (b, nb) = self.foot_on(faces[1], c);
                if miss(c).iter().any(|x| x.abs() > SETTLED) {
                    return None;
                }
                return Some(((a + b) * 0.5, (na + nb).unit()?, c));
            }
        }
        None
    }

    /// The names of segment `sg`'s face, `names` being each picked edge's: those of the picked
    /// edge between the two faces its contacts touch, where there is one, and else of the edge
    /// it runs beside. A round is named for the pair of faces it rounds; a contact changes face
    /// where it crosses onto the next, which along a tangent chain is a little before the
    /// chain's vertex or after it, and the round's name changes there with it.
    fn names_over(&self, sg: &Segment, names: &[BTreeSet<FaceName>]) -> BTreeSet<FaceName> {
        let touched = |l: &&Link| {
            (l.faces[0] == sg.face[0] && l.faces[1] == sg.face[1])
                || (l.faces[0] == sg.face[1] && l.faces[1] == sg.face[0])
        };
        let link = self
            .links
            .iter()
            .find(touched)
            .unwrap_or(&self.links[sg.link]);
        names[link.pk].clone()
    }

    /// Whether side `k`'s contact in `sec` rides a [`Rim`] of the own face `own`
    /// ([`Roll::rim_foot`]).
    fn rides(&self, k: usize, own: FaceId, sec: &Section) -> bool {
        if sec.face[k] != own || !self.rims.iter().any(|r| r.k == k && r.own == own) {
            return false;
        }
        let (p, _, uv) = self.foot_on_at(own, sec.centre);
        self.rim_foot(k, own, sec.centre, (p, uv))
            .is_some_and(|r| r.0.dist(sec.contact[k]) <= tol::LINEAR)
    }

    fn rim_steps(&self, lo: f64, hi: f64) -> usize {
        (((hi - lo) / (0.25 * self.radius)).ceil() as usize).clamp(8, 1024)
    }

    /// Where between `lo` and `hi` side `k`'s contact comes onto a [`Rim`] of the own face `own`
    /// or leaves one: there the contact's path turns from the face's surface onto the edge, and
    /// the sections lose their smoothness. Each is found by halving.
    fn rode(&self, k: usize, own: FaceId, lo: f64, hi: f64) -> Result<Vec<f64>> {
        let steps = self.rim_steps(lo, hi);
        let guess = std::cell::Cell::new(None);
        let on = |t: f64| -> Result<bool> {
            let sec = self.raw_section(t, guess.get())?;
            guess.set(Some(sec.guess()));
            Ok(self.rides(k, own, &sec))
        };
        let step = (hi - lo) / steps as f64;
        let mut out = Vec::new();
        let mut before = on(lo)?;
        for m in 1..=steps {
            let t = lo + step * m as f64;
            let here = on(t)?;
            if here != before {
                let (mut a, mut b) = (t - step, t);
                for _ in 0..48 {
                    let mid = 0.5 * (a + b);
                    if on(mid)? == before {
                        a = mid;
                    } else {
                        b = mid;
                    }
                }
                out.push(0.5 * (a + b));
            }
            before = here;
        }
        Ok(out)
    }

    /// Where between `lo` and `hi` side `k`'s contact, riding a [`Rim`] of the own face `own`,
    /// passes the point `p` of the rim: a vertex of the rim's edge, which the faces either side
    /// of the rim keep and the contact must run through. The contact's distance from `p` falls
    /// to nothing there; each least distance the scan brackets is found by golden section and
    /// kept where it is within the tolerance and the contact rides. `contacts` holds the two
    /// contacts at even steps over this stretch, including both ends.
    fn passes(
        &self,
        k: usize,
        own: FaceId,
        p: Point3,
        lo: f64,
        hi: f64,
        contacts: &[[Point3; 2]],
    ) -> Result<Vec<f64>> {
        let steps = contacts.len() - 1;
        let step = (hi - lo) / steps as f64;
        let away = |t: f64| -> Result<(f64, Section)> {
            let sec = self.raw_section(t, None)?;
            Ok((sec.contact[k].dist(p), sec))
        };
        let ds: Vec<f64> = contacts.iter().map(|c| c[k].dist(p)).collect();
        let g = 0.5 * (5f64.sqrt() - 1.0);
        let mut out = Vec::new();
        for m in 0..=steps {
            let lower = |i: usize| ds[i] >= ds[m];
            if (m > 0 && !lower(m - 1)) || (m < steps && !lower(m + 1)) {
                continue;
            }
            let t0 = lo + step * m as f64;
            let (mut a, mut b) = ((t0 - step).max(lo), (t0 + step).min(hi));
            // One probe of a golden-section step is a probe of the next
            // in exact arithmetic. Recompute both parameters as before and
            // reuse the distance only where the rounded bits agree.
            let mut last: Option<[(u64, f64); 2]> = None;
            for _ in 0..80 {
                let (x, y) = (b - g * (b - a), a + g * (b - a));
                let distance = |t: f64| match last.iter().flatten().find(|p| p.0 == t.to_bits()) {
                    Some(&(_, d)) => Ok(d),
                    None => away(t).map(|p| p.0),
                };
                let (dx, dy) = (distance(x)?, distance(y)?);
                last = Some([(x.to_bits(), dx), (y.to_bits(), dy)]);
                if dx < dy {
                    b = y;
                } else {
                    a = x;
                }
            }
            let t = 0.5 * (a + b);
            let (d, sec) = away(t)?;
            if d <= tol::LINEAR
                && self.rides(k, own, &sec)
                && !out.iter().any(|&u: &f64| (u - t).abs() <= step)
            {
                out.push(t);
            }
        }
        Ok(out)
    }

    /// What side `k`'s contact does between `lo` and `hi` about the slides of the own face
    /// `own`: where it crosses each one's edge, between the own face and the far one; where it
    /// passes from one slide's far face straight onto another's ([`Hop`]); and which slides' far
    /// faces it lies on anywhere there.
    ///
    /// A change between any other face and one of these is another's to find: a far face may be
    /// entered from one own face, over its slide's edge, and left onto another, over that one's,
    /// as a corner's patch is between a root's round and the underside; each own face's scan
    /// finds the crossing over its own edge. A change between own faces is a junction's
    /// ([`Roll::crossing`]).
    fn slid(&self, k: usize, own: FaceId, lo: f64, hi: f64, extra: &[f64]) -> Result<Slid> {
        /// Where side `k`'s contact lies: on the own face, on a slide's far face, or on neither.
        #[derive(Clone, Copy, PartialEq)]
        enum At {
            Own,
            Far(usize),
            Off(FaceId),
        }
        let far = |at: At| match at {
            At::Far(si) => Some(si),
            _ => None,
        };
        let mine: Vec<usize> = (0..self.slides.len())
            .filter(|&si| self.slides[si].k == k && self.slides[si].own == own)
            .collect();
        let steps = (((hi - lo) / (0.25 * self.radius)).ceil() as usize).clamp(64, 1024);
        let guess = std::cell::Cell::new(None);
        let section = |t: f64| -> Result<Section> {
            let sec = self.raw_section(t, guess.get())?;
            guess.set(Some(sec.guess()));
            Ok(sec)
        };
        // Which of the own face and the slides' far faces holds the contact, if either does.
        let on = |t: f64| -> Result<At> {
            let face = section(t)?.face[k];
            Ok(
                match mine
                    .iter()
                    .copied()
                    .find(|&si| self.slides[si].onto == face)
                {
                    Some(si) => At::Far(si),
                    None if face == own => At::Own,
                    None => At::Off(face),
                },
            )
        };
        let mut out = Slid {
            crossings: Vec::new(),
            hops: Vec::new(),
            far: vec![false; self.slides.len()],
        };
        let step = (hi - lo) / steps as f64;
        let mut before = on(lo)?;
        // Keep the scan's original brackets except where a fit found another
        // contact. A closed chain's scan starts before its first vertex.
        let mut samples: Vec<_> = (1..=steps).map(|m| lo + step * m as f64).collect();
        if !extra.is_empty() {
            samples.extend(
                extra
                    .iter()
                    .map(|&s| {
                        if self.closed {
                            lo + self.wrap(s - lo)
                        } else {
                            s
                        }
                    })
                    .filter(|&t| t > lo && t < hi),
            );
            samples.sort_by(f64::total_cmp);
            samples.dedup();
        }
        let mut last = lo;
        for t in samples {
            let step = if extra.is_empty() { step } else { t - last };
            last = t;
            let here = on(t)?;
            for si in [before, here].into_iter().filter_map(far) {
                out.far[si] = true;
            }
            // Every change between this step and the last, each found by halving and then to
            // the edge it happens on: where the own face's foot reaches the slide's edge, or
            // the one far face's foot the edge between it and the other.
            let (mut from, mut was) = (t - step, before);
            let mut turns = 0;
            while was != here {
                turns += 1;
                if turns > 8 {
                    return unsupported("whose contact changes face too often to follow");
                }
                let (mut a, mut b) = (from, t);
                let mut next = here;
                for _ in 0..24 {
                    let mid = 0.5 * (a + b);
                    let at = on(mid)?;
                    if at == was {
                        a = mid;
                    } else {
                        (b, next) = (mid, at);
                    }
                }
                // Between two far faces the contact may find itself in neither for a hair's
                // breadth, on the edge between them: it has passed from the one onto the other.
                if far(was).is_some() && far(next).is_none() {
                    let hair = (1e-6 * self.radius).min(0.5 * (t - b));
                    let q = on(b + hair)?;
                    if far(q).is_some() && q != was {
                        (b, next) = (b + hair, q);
                    }
                }
                if let Some(si) = far(next) {
                    out.far[si] = true;
                }
                let reach = 0.25 * step;
                let (wide_a, wide_b) = ((a - reach).max(from), (b + reach).min(t));
                let root = |g: &dyn Fn(f64) -> Result<Option<f64>>| -> Result<f64> {
                    match (g(wide_a)?, g(wide_b)?) {
                        // By halving, not [`bracketed_root`]: the offset is zero wherever the
                        // contact lies on neither face, and near the edge no truer than the
                        // sections it is measured from, so interpolation settles at another
                        // point of that blur than halving, and the contact changes face a hair
                        // elsewhere.
                        (Some(ga), Some(gb)) if ga.signum() != gb.signum() => {
                            halve(wide_a, wide_b, ga, |x| Ok(g(x)?.unwrap_or(0.0)))
                        }
                        _ => Ok(0.5 * (a + b)),
                    }
                };
                match (was, next) {
                    (At::Far(p), At::Far(q)) => {
                        let (Some(vertex), Some(edge)) = self.between(p, q) else {
                            return unsupported(
                                "whose contact passes between two faces that share no edge",
                            );
                        };
                        let j = Junction {
                            edge,
                            at: self.body.vertex(vertex).point,
                            before: self.slides[p].onto,
                            after: self.slides[q].onto,
                            seam: false,
                        };
                        let at = root(&|x| Ok(Some(self.across(&j, k, &section(x)?)?)))?;
                        out.hops.push(Hop {
                            k,
                            edge,
                            vertex,
                            at,
                        });
                        from = at;
                    }
                    (At::Far(si), At::Own) | (At::Own, At::Far(si)) => {
                        let sl = &self.slides[si];
                        let g = |x: f64| -> Result<Option<f64>> {
                            Ok(self.beyond(sl, self.foot_on(sl.own, section(x)?.centre).0))
                        };
                        // The contact passes between the two faces only over the edge between
                        // them. Where it leaves the far face elsewhere, over an edge the far
                        // face does not meet its own face tangentially along, as at a round's
                        // flat end, the ball's contact jumps from one face to the other there.
                        if !matches!(
                            (g(wide_a)?, g(wide_b)?),
                            (Some(ga), Some(gb)) if ga.signum() != gb.signum()
                        ) {
                            return unsupported(
                                "whose contact runs off the next face other than back over the \
                                 tangent edge it came by: there the ball's contact would jump \
                                 from that face back onto its own, and no ball rolls on touching \
                                 both",
                            );
                        }
                        let at = root(&g)?;
                        out.crossings.push((si, at));
                        from = at;
                    }
                    // Between a far face and another own face that slides onto it too: that own
                    // face's scan finds the crossing over its slide's edge.
                    (At::Far(si), At::Off(other)) | (At::Off(other), At::Far(si))
                        if self.slides.iter().any(|sl| {
                            sl.k == k && sl.own == other && sl.onto == self.slides[si].onto
                        }) => {}
                    // Leaving a far face onto any other, it would jump.
                    (At::Far(_), At::Off(_)) | (At::Off(_), At::Far(_)) => {
                        return unsupported(
                            "whose contact runs off the next face other than back over the \
                             tangent edge it came by: there the ball's contact would jump from \
                             that face back onto its own, and no ball rolls on touching both",
                        );
                    }
                    // Between own faces, or others: a junction's change, or another scan's.
                    (At::Off(_), _) | (_, At::Off(_)) => {}
                    (At::Own, At::Own) => unreachable!("a change is between two states"),
                }
                from = from.max(b);
                was = next;
            }
            before = here;
        }
        Ok(out)
    }

    /// The vertex the edges of slides `p` and `q` share, and the edge there between their far
    /// faces.
    fn between(&self, p: usize, q: usize) -> (Option<VertexId>, Option<EdgeId>) {
        let ends = |si: usize| {
            let x = self.body.edge(self.slides[si].edge);
            [x.start, x.end]
        };
        let Some(vertex) = ends(p).into_iter().find(|v| ends(q).contains(v)) else {
            return (None, None);
        };
        let faces = BTreeSet::from([self.slides[p].onto, self.slides[q].onto]);
        let edge = self.body.edge_ids().find(|&e| {
            let x = self.body.edge(e);
            (x.start == vertex || x.end == vertex)
                && x.curve.is_some()
                && self
                    .body
                    .edge_uses(e)
                    .iter()
                    .map(|&c| self.body.coedge_face(c))
                    .collect::<BTreeSet<FaceId>>()
                    == faces
        });
        (Some(vertex), edge)
    }

    /// The section at blend parameter `u` ([`Roll::place`]).
    fn section(&self, u: f64, guess: Option<Guess>) -> Result<Section> {
        self.section_at(self.place(u), guess)
    }

    /// The section at raw chain parameter `s`.
    fn raw_section(&self, s: f64, guess: Option<Guess>) -> Result<Section> {
        self.section_at(Place::Raw(s), guess)
    }

    /// The section square to the chain at `at`, starting Newton from `guess`, and from the chain
    /// where there is none or Newton does not settle from it: a neighbouring section's centre lies
    /// far off where a large ball rolls round a tight bend.
    fn section_at(&self, at: Place, guess: Option<Guess>) -> Result<Section> {
        if let Some(ring) = &self.ring {
            let (e, _, _) = self.frame(at)?;
            let d = e - ring.frame.origin;
            return Ok(ring.section(d.dot(ring.frame.y).atan2(d.dot(ring.frame.x)), self.radius));
        }
        match self.shape {
            Shape::Ball { .. } => {}
            Shape::Circle { .. } => return self.circle(at),
            Shape::Bevel { .. } => return self.bevel(at),
            Shape::Angled { distance, angle } => return self.angled(at, distance, angle),
        }
        // At an end where the faces become tangent, the section is the one point there: its Newton
        // rows, the two faces' normals, are one ([`Vanish`]).
        let raw = self.raw_of(at);
        if let Some(end) = self
            .vanish
            .iter()
            .flatten()
            .find(|end| (raw - end.s).abs() <= 1e-12 * (1.0 + self.total))
        {
            let (_, _, i) = self.frame(at)?;
            return Ok(Section {
                centre: end.centre,
                contact: [end.point; 2],
                face: self.links[i].faces,
                radius: Some(self.radius_at(at)?),
                feet: None,
            });
        }
        let (p, _, i) = self.frame(at)?;
        if self.shape.steady_ball()
            && let Some(sec) = self.crease_section(i, p)
        {
            return Ok(sec);
        }
        self.ball(at, guess).or_else(|err| {
            // Near an end where the blend dies out the two faces' normals, Newton's rows, are
            // nearly one, and Newton settles only from near the centre: it is reached from
            // further along the chain ([`Roll::toward_vanish`]).
            match self.vanish.iter().flatten().find(|end| {
                let d = raw - end.s;
                d != 0.0 && d.abs() <= 0.5 * self.links[i].len
            }) {
                Some(end) => self.toward_vanish(at, raw, end).map_err(|_| err),
                None => Err(err),
            }
        })
    }

    /// Where the walls give way to equal rounds of radius R, the crease
    /// scales about the axes' intersection to the crossing of the offset cylinders
    /// of radius R-r. Carry each radial direction over from the crease: near r=R
    /// projecting the centre back to a cylinder loses the direction altogether.
    fn crease_section(&self, i: usize, p: Point3) -> Option<Section> {
        let face = self.links[i].faces;
        let [Surface::Cylinder(a), Surface::Cylinder(b)] = face.map(|f| self.surface(f)) else {
            return None;
        };
        let last = self.links.len() - 1;
        if last == 0 || a.radius != b.radius || self.radius >= a.radius {
            return None;
        }
        let (end, next) = if i == 0 {
            (self.vanish[0].as_ref()?, 1)
        } else if i == last {
            (self.vanish[1].as_ref()?, last - 1)
        } else {
            return None;
        };
        if !self.links[next]
            .faces
            .iter()
            .all(|&f| face.contains(&f) || matches!(self.surface(f), Surface::Plane(_)))
        {
            return None;
        }
        let origin = end.point + (end.centre - end.point) * (a.radius / self.radius);
        // If one wall has already given way to a round, the scaled
        // centre must still lie in the next link's end section. At an
        // oblique join the two parameterizations would jump there.
        if self.links[next].faces.iter().any(|f| face.contains(f)) {
            let link = &self.links[next];
            let (joint, direction) = self
                .on_link(next, if i == 0 { 0. } else { link.len })
                .ok()?;
            if (joint - origin).dot(direction.unit()?).abs() > SETTLED {
                return None;
            }
        }
        let radial = |c: &crate::geom::Cylinder, q: Point3| {
            let d = q - c.frame.origin;
            d - c.frame.z * d.dot(c.frame.z)
        };
        if [a, b].iter().any(|c| {
            radial(c, origin).norm() > SETTLED
                || (radial(c, p).norm() - c.radius).abs() > tol::LINEAR
        }) {
            return None;
        }
        let centre = origin + (p - origin) * ((a.radius - self.radius) / a.radius);
        let contact = [a, b].map(|c| centre + radial(c, p) * (self.radius / a.radius));
        Some(Section {
            centre,
            contact,
            face,
            radius: Some(self.radius),
            feet: None,
        })
    }

    /// The ball's section square to the chain at `at`, Newton started from `guess`, as
    /// [`Roll::section_at`] seeks it away from an end where the blend dies out.
    fn ball(&self, at: Place, guess: Option<Guess>) -> Result<Section> {
        let (e, _, i) = self.frame(at)?;
        let r = self.radius_at(at)?;
        // The centre of the ball in the wedge of the two faces' tangent planes at the edge, `r`
        // from both: `(na + nb)·r/(1 + na·nb)` off it.
        let wedge = || {
            let na = outward(self.body, self.links[i].faces[0], e);
            let nb = outward(self.body, self.links[i].faces[1], e);
            let k = self.side * r / (1.0 + na.dot(nb)).max(1e-3);
            e + (na + nb) * k
        };
        // Run on past an open chain's end where the caller asks, the ball rolls on the end
        // link's own two surfaces continued: a face met past the end is no side of it.
        let raw = self.raw_of(at);
        if self.own_past && !self.closed && (raw < 0.0 || raw > self.total) {
            let own = Some(self.links[i].faces);
            let start = guess.unwrap_or_else(|| wedge().into());
            return self
                .settled_on(at, start, own)
                .or_else(|err| self.settled_on(at, wedge().into(), own).map_err(|_| err));
        }
        let pivoted = |c: Point3| (0..2).rev().find_map(|k| self.pivoted(at, k, c).ok());
        match guess {
            // Where the neighbouring section's ball stopped and turned, this one most likely turns
            // too: it is sought from that centre first, then by Newton from it, then from the edge.
            Some(g) if self.focal(i, g) => pivoted(g.centre).map_or_else(
                || {
                    self.settled(at, g)
                        .or_else(|_| self.settled(at, wedge().into()))
                },
                Ok,
            ),
            Some(g) => self.settled(at, g).or_else(|err| {
                pivoted(g.centre)
                    .map_or_else(|| self.settled(at, wedge().into()), Ok)
                    .map_err(|_| err)
            }),
            None => self
                .settled(at, wedge().into())
                .or_else(|err| pivoted(wedge()).ok_or(err)),
        }
    }

    /// The section at `at`, `raw` along the chain, near the end `end` where the blend dies out:
    /// the centres' path runs smoothly into the end's centre, where the two faces' offset
    /// surfaces touch, and across the chain Newton's two rows close on each other as the faces'
    /// normals do, so it settles only from within a distance that shrinks with the distance from
    /// the end. So the section is found first halfway along the link from the end, where the rows
    /// lie well apart, and then at half that distance from the end again and again, each from the
    /// end's centre carried on along the line through the section before it, which misses the
    /// path by the square of the step, until the distance is `raw`'s.
    fn toward_vanish(&self, at: Place, raw: f64, end: &Vanish) -> Result<Section> {
        let (_, _, i) = self.frame(at)?;
        let delta = raw - end.s;
        let shifted = |d: f64| match at {
            Place::Raw(_) => Place::Raw(end.s + d),
            Place::On(j, x) => Place::On(j, x - delta + d),
        };
        let mut d = delta.signum() * 0.5 * self.links[i].len;
        let mut sec = self.ball(shifted(d), None)?;
        while d.abs() > delta.abs() {
            let next = if 0.5 * d.abs() > delta.abs() {
                0.5 * d
            } else {
                delta
            };
            let guess = end.centre + (sec.centre - end.centre) * (next / d);
            sec = self.settled(shifted(next), guess.into())?;
            d = next;
        }
        Ok(sec)
    }

    /// Whether, from `c`, the foot on the surface of any of either side's faces about link `i` is
    /// not one point: whether it moves a thousand times as far as the centre does, as it does near
    /// a centre of curvature of the surface, the axis of a round as large as the ball
    /// ([`Roll::pivoted`]). The centre is moved along one direction lined up with no axis of the
    /// world's, along which such a round's axis is unlikely to run; where it does, the section is
    /// only sought in the other order, by Newton on the centre first.
    ///
    /// From a neighbouring section's guess, only the faces that section touched are read, each
    /// foot carried on from its own: a round the ball turns on is one it was touching. A ball
    /// that has rolled onto another face reads as not turning, is sought by Newton on its centre
    /// first, and turns where that does not settle ([`Roll::ball`]).
    fn focal(&self, i: usize, g: Guess) -> bool {
        let h = 1e-6 * self.radius;
        let v = Vec3::new(0.48, 0.6, 0.64);
        let c = g.centre;
        if let Some((faces, uv)) = g.feet {
            return (0..2).any(|k| {
                let (p, _, u) = self.foot_near(faces[k], c, uv[k]);
                self.foot_near(faces[k], c + v * h, u).0.dist(p) > 1e3 * h
            });
        }
        // The foot from the moved centre is carried on from the one found from `c`: near a centre
        // of curvature Newton's own point moves as far as the nearest does.
        (0..2).any(|k| {
            self.about(i, k).into_iter().any(|f| {
                let (p, _, uv) = self.foot_on_at(f, c);
                self.foot_near(f, c + v * h, uv).0.dist(p) > 1e3 * h
            })
        })
    }

    /// Whether `p` lies on face `f`, by its trimmed domain: as [`Domain::locate`] finds it not
    /// outside, read off a disc of the face's parameters found clear of its boundary before
    /// where `p` projects into one. The discs are kept in the face's memo
    /// ([`crate::topo::FaceMemo::within`]), the last [`CLEAR_DISCS`] of them: a ball's contacts
    /// are asked of step by step, a hair apart.
    fn on_face(&self, f: FaceId, p: Point3) -> bool {
        self.on_face_at(f, p, None)
    }

    /// [`Roll::on_face`] for a point given with parameters `at` it has on the face's surface, as
    /// a foot found there has: where the surface gives the point back at them, they are read
    /// against the discs in place of the point's projection.
    fn on_face_at(&self, f: FaceId, p: Point3, at: Option<Vec2>) -> bool {
        let Some(d) = self.domains.get(&f) else {
            return false;
        };
        let memo = self.body.memo(f);
        let uv = at
            .filter(|uv| d.surface.eval(uv.x, uv.y).dist(p) <= tol::LINEAR)
            .unwrap_or_else(|| d.surface.project(p));
        if d.surface.eval(uv.x, uv.y).dist(p) <= tol::LINEAR
            && let Ok(discs) = memo.within.lock()
            && let Some(&(_, _, within)) = discs.iter().find(|(c, r, _)| c.dist(uv) < *r)
        {
            return within;
        }
        let (within, uv, radius) = d.within_clear(p);
        if radius > 0.0
            && let Ok(mut discs) = memo.within.lock()
        {
            if discs.len() >= CLEAR_DISCS {
                discs.remove(0);
            }
            discs.push((uv, radius, within));
        }
        within
    }

    /// The section at `at` found from side `k`'s contact rather than from the centre, where
    /// [`Roll::settled`] does not settle because the centre lies where side `k`'s nearest point
    /// is not one point: on the axis of a cylinder of the ball's radius, a convex corner rounded as
    /// the ball is, every point of a circle about the axis is as near. There the ball stops while
    /// the chain runs on round the corner, and its contact on the round turns round that circle
    /// with the section's plane, though the centre does not move. So the unknowns are the
    /// contact's own parameters on its face, the centre the point the ball's radius off it along
    /// its normal (the centre lies on that side's offset surface, as in Choi and Ju,
    /// Constant-radius blending in surface modelling, 1989), and the two conditions the other
    /// side's distance and the section's plane, by Newton steps whose rows are taken by central
    /// differences. The contact must be the nearest point of its side to the centre, inside its
    /// face, and on the chain's side of the centre.
    fn pivoted(&self, at: Place, k: usize, guess: Point3) -> Result<Section> {
        let (_, _, i) = self.frame(at)?;
        // The face the guessed centre's foot lies on first: the round the ball turns on.
        let first = self.foot(i, k, guess).2;
        let mut faces = self.about(i, k);
        faces.retain(|&f| f != first);
        faces.insert(0, first);
        faces
            .into_iter()
            .find_map(|f| self.pivoted_on(at, k, f, guess).ok())
            .map_or_else(|| unsupported("whose ball's centre does not settle"), Ok)
    }

    /// [`Roll::pivoted`] with side `k`'s contact on face `f`.
    fn pivoted_on(&self, at: Place, k: usize, f: FaceId, guess: Point3) -> Result<Section> {
        let (e, along, i) = self.frame(at)?;
        let r = self.radius_at(at)?;
        let surface = self.surface(f);
        let reversed = self.body.face(f).reversed;
        // Start from the point of the face toward the chain from the guessed centre, so the
        // contact found lies on the chain's side of it rather than across the circle.
        let Some(toward) = (e - guess).unit() else {
            return unsupported("whose ball's centre does not settle");
        };
        let mut uv = surface.project(guess + toward * r);
        let ball = |uv: Vec2| -> (Point3, Point3, [f64; 2]) {
            let p = surface.eval(uv.x, uv.y);
            let n = surface.normal(uv.x, uv.y) * if reversed { -1.0 } else { 1.0 };
            let c = p + n * (self.side * r);
            let (q, m, _) = self.foot(i, 1 - k, c);
            let third = if self.path_square(at) {
                let d = if k == 1 {
                    self.path_way(m, n, along)
                } else {
                    self.path_way(n, m, along)
                };
                (c - e).dot(d)
            } else {
                (c - e).dot(along)
            };
            (p, c, [(c - q).dot(m) - self.side * r, third])
        };
        for _ in 0..60 {
            let (_, du, dv) = surface.d1(uv.x, uv.y);
            let (hu, hv) = (
                1e-6 * r / du.norm().max(1e-300),
                1e-6 * r / dv.norm().max(1e-300),
            );
            let (_, _, f0) = ball(uv);
            let (_, _, fu0) = ball(uv - Vec2::new(hu, 0.0));
            let (_, _, fu1) = ball(uv + Vec2::new(hu, 0.0));
            let (_, _, fv0) = ball(uv - Vec2::new(0.0, hv));
            let (_, _, fv1) = ball(uv + Vec2::new(0.0, hv));
            let ju = [
                (fu1[0] - fu0[0]) / (2.0 * hu),
                (fu1[1] - fu0[1]) / (2.0 * hu),
            ];
            let jv = [
                (fv1[0] - fv0[0]) / (2.0 * hv),
                (fv1[1] - fv0[1]) / (2.0 * hv),
            ];
            let Some((su, sv)) = crate::numeric::solve2(ju[0], jv[0], ju[1], jv[1], f0[0], f0[1])
            else {
                return unsupported("whose ball's centre does not settle");
            };
            uv = uv - Vec2::new(su, sv);
            if (du * su + dv * sv).norm() <= 1e-3 * tol::LINEAR {
                if f0.iter().any(|x| x.abs() > SETTLED) {
                    return unsupported("whose ball's centre does not settle");
                }
                let (p, c, _) = ball(uv);
                let (q, _, g) = self.foot(i, 1 - k, c);
                let nearest = self.foot(i, k, c).0.dist(c);
                if (nearest - r).abs() > tol::LINEAR
                    || !self.on_face(f, p)
                    || (p - c).dot(e - c) <= 0.0
                    || p.dist(e) > 10.0 * r
                    || q.dist(e) > 10.0 * r
                {
                    return unsupported("whose ball's centre does not settle");
                }
                let (contact, face) = if k == 1 {
                    ([q, p], [g, f])
                } else {
                    ([p, q], [f, g])
                };
                return Ok(Section {
                    centre: c,
                    contact,
                    face,
                    radius: Some(r),
                    feet: None,
                });
            }
        }
        unsupported("whose ball's centre does not settle")
    }

    /// The section square to the chain at `at` by Newton steps from the centre `c`.
    fn settled(&self, at: Place, c: Guess) -> Result<Section> {
        self.settled_on(at, c, None)
    }

    /// [`Roll::settled`], the ball touching the surfaces of `faces` where given, in place of the
    /// faces its feet lie in ([`Roll::foot`]).
    ///
    /// Each foot is a nearest point, which on a spline is found with certainty only by a search
    /// over the whole surface. Newton's steps need no such search: from one step to the next the
    /// centre moves a little, and so do its feet, so each is carried on from the last by Newton on
    /// its own surface ([`Roll::foot_near`]). The feet are sought over the faces where the steps
    /// start and where they settle; where the faces or the feet found there differ from those
    /// carried on, the section is sought again with every foot sought so
    /// ([`Roll::settled_searched`]).
    fn settled_on(&self, at: Place, c: Guess, faces: Option<[FaceId; 2]>) -> Result<Section> {
        match self.settled_carried(at, c, faces)? {
            Some(sec) => Ok(sec),
            None => self.settled_searched(at, c.centre, faces),
        }
    }

    /// At a tolerant tip the two fitted surfaces can miss each other by
    /// much less than SETTLED. Solving for zero there instead of the end
    /// ball's residual moves its feet apart by the miss divided by the
    /// sine of the angle between the faces, unbounded as they close.
    /// Anchor Newton's steps to that ball, fading the correction to zero
    /// along its link. The final checks still use the uncorrected distances.
    fn end_residual(&self, at: Place) -> [f64; 2] {
        let mut residual = [0.0; 2];
        for end in self.vanish.iter().flatten() {
            let d = (self.raw_of(at) - end.s).abs() / end.span;
            if d < 1.0 {
                let weight = (1.0 - d).powi(2) * (1.0 + 2.0 * d);
                for (r, delta) in residual.iter_mut().zip(end.residual) {
                    *r += weight * delta;
                }
            }
        }
        residual
    }

    /// [`Roll::settled_on`] with its feet carried on from step to step, or None where it does not
    /// settle so, or settles where a search finds other feet.
    fn settled_carried(
        &self,
        at: Place,
        guess: Guess,
        faces: Option<[FaceId; 2]>,
    ) -> Result<Option<Section>> {
        let (e, along, i) = self.frame(at)?;
        let residual = self.end_residual(at);
        let r = self.radius_at(at)?;
        let mut c = guess.centre;
        let search = |k: usize, q: Point3| match faces {
            Some(f) => {
                let (p, n, uv) = self.foot_on_at(f[k], q);
                (p, n, f[k], uv)
            }
            None => self.foot_at(i, k, q),
        };
        // Feet are carried on only over short steps: from afar Newton's first steps move far,
        // and a foot carried on along with them would keep to the part of its face it started on,
        // where the nearest point may have passed to another, and the ball settle elsewhere than
        // where the feet sought at each step take it. Until a step is shorter than a thousandth
        // of the radius, the feet are sought. A neighbouring section's feet on the faces sought
        // are carried on into the first step; where that step is a long one, it is taken again
        // from feet sought.
        let hinted = guess.feet.filter(|(f, _)| faces.is_none_or(|g| g == *f));
        let (mut face, mut uv, mut carried) = match hinted {
            Some((f, uv)) => (f, uv, true),
            None => {
                let start = [search(0, c), search(1, c)];
                ([start[0].2, start[1].2], [start[0].3, start[1].3], false)
            }
        };
        // Whether `face` and `uv` are feet just sought at `c`, and whether a step has been taken.
        let mut fresh = hinted.is_none();
        let off_plane = |q: Point3, face: [FaceId; 2], uv: [Vec2; 2], carried: bool| {
            let n = |k: usize| {
                if carried {
                    self.foot_near(face[k], q, uv[k]).1
                } else {
                    search(k, q).1
                }
            };
            (q - e).dot(self.path_way(n(0), n(1), along))
        };
        let third = |q: Point3, face: [FaceId; 2], uv: [Vec2; 2], carried: bool| {
            if self.path_square(at) {
                off_plane(q, face, uv, carried)
            } else {
                (q - e).dot(along)
            }
        };
        for _ in 0..61 {
            let (pa, na, pb, nb) = if carried {
                let (pa, na, ua) = self.foot_near(face[0], c, uv[0]);
                let (pb, nb, ub) = self.foot_near(face[1], c, uv[1]);
                uv = [ua, ub];
                (pa, na, pb, nb)
            } else {
                // Feet just sought at `c` are not sought again.
                let (sa, sb) = if fresh {
                    let found = |k: usize| (self.foot_near(face[k], c, uv[k]), face[k]);
                    let ((pa, na, ua), fa) = found(0);
                    let ((pb, nb, ub), fb) = found(1);
                    ((pa, na, fa, ua), (pb, nb, fb, ub))
                } else {
                    (search(0, c), search(1, c))
                };
                face = [sa.2, sb.2];
                uv = [sa.3, sb.3];
                (sa.0, sa.1, sb.0, sb.1)
            };
            let row = if self.path_square(at) {
                let h = 1e-6 * (1.0 + r);
                let d = |v: Vec3| {
                    (off_plane(c + v * h, face, uv, carried)
                        - off_plane(c - v * h, face, uv, carried))
                        / (2.0 * h)
                };
                Vec3::new(d(Vec3::X), d(Vec3::Y), d(Vec3::Z))
            } else {
                along
            };
            let f = [
                (c - pa).dot(na) - self.side * r - residual[0],
                (c - pb).dot(nb) - self.side * r - residual[1],
                third(c, face, uv, carried),
            ];
            let Some(step) = solve3([na, nb, row], f) else {
                return Ok(None);
            };
            fresh = false;
            c -= step;
            carried = carried || step.norm() <= 1e-3 * r;
            if step.norm() <= 1e-3 * tol::LINEAR {
                // Settled where the feet sought over the faces are the ones carried on.
                let (a, na, fa, _) = search(0, c);
                let (b, nb, fb, _) = search(1, c);
                let (ca, _, _) = self.foot_near(face[0], c, uv[0]);
                let (cb, _, _) = self.foot_near(face[1], c, uv[1]);
                if [fa, fb] != face
                    || a.dist(ca) > 1e-3 * tol::LINEAR
                    || b.dist(cb) > 1e-3 * tol::LINEAR
                {
                    return Ok(None);
                }
                let misses = [
                    (c - a).dot(na) - self.side * r,
                    (c - b).dot(nb) - self.side * r,
                    third(c, face, uv, true),
                ];
                if misses.iter().any(|x| x.abs() > SETTLED) {
                    return Ok(None);
                }
                if a.dist(e) > 10.0 * r || b.dist(e) > 10.0 * r {
                    return Ok(None);
                }
                return Ok(Some(Section {
                    centre: c,
                    contact: [a, b],
                    face: [fa, fb],
                    radius: Some(r),
                    feet: Some(uv),
                }));
            }
        }
        Ok(None)
    }

    /// [`Roll::settled_on`] with every foot sought over the faces at every step.
    fn settled_searched(
        &self,
        at: Place,
        mut c: Point3,
        faces: Option<[FaceId; 2]>,
    ) -> Result<Section> {
        let (e, along, i) = self.frame(at)?;
        let residual = self.end_residual(at);
        let r = self.radius_at(at)?;
        let found = |k: usize, q: Point3| match faces {
            Some(f) => {
                let (p, n, uv) = self.foot_on_at(f[k], q);
                (p, n, f[k], uv)
            }
            None => self.foot_at(i, k, q),
        };
        let foot = |k: usize, q: Point3| {
            let (p, n, f, _) = found(k, q);
            (p, n, f)
        };
        // The centres' path runs along both contact normals' cross product: square to it, the
        // plane through the centre holds both contacts.
        let off_plane = |q: Point3| {
            let (_, na, _) = foot(0, q);
            let (_, nb, _) = foot(1, q);
            (q - e).dot(self.path_way(na, nb, along))
        };
        let third = |q: Point3| {
            if self.path_square(at) {
                off_plane(q)
            } else {
                (q - e).dot(along)
            }
        };
        // Each condition's miss at `q`, a distance: from each side, and from the plane.
        let misses = |q: Point3, na: Vec3, pa: Point3, nb: Vec3, pb: Point3| {
            [
                (q - pa).dot(na) - self.side * r,
                (q - pb).dot(nb) - self.side * r,
                third(q),
            ]
        };
        for _ in 0..60 {
            let (pa, na, _) = foot(0, c);
            let (pb, nb, _) = foot(1, c);
            // The plane's direction turns with the centre, so its row is the gradient of the
            // distance from the plane, by central differences.
            let row = if self.path_square(at) {
                let h = 1e-6 * (1.0 + r);
                let d = |v: Vec3| (off_plane(c + v * h) - off_plane(c - v * h)) / (2.0 * h);
                Vec3::new(d(Vec3::X), d(Vec3::Y), d(Vec3::Z))
            } else {
                along
            };
            let mut f = misses(c, na, pa, nb, pb);
            f[0] -= residual[0];
            f[1] -= residual[1];
            let step = solve3([na, nb, row], f).ok_or_else(|| {
                Error::Unsupported("a rolling-ball fillet whose faces are parallel".into())
            })?;
            c -= step;
            if step.norm() <= 1e-3 * tol::LINEAR {
                let (a, na, fa, ua) = found(0, c);
                let (b, nb, fb, ub) = found(1, c);
                // Settled only where every condition is met there too: near the axis of a side's
                // cylinder of the ball's radius, where every point of a circle of it is as near,
                // the plane's row is as steep as the foot there turns fast, so a negligible step
                // can leave the plane missed by far, and the foot taken again may lie anywhere
                // round the circle ([`Roll::pivoted`]).
                if misses(c, na, a, nb, b).iter().any(|x| x.abs() > SETTLED) {
                    return unsupported("whose ball's centre does not settle");
                }
                if a.dist(e) > 10.0 * r || b.dist(e) > 10.0 * r {
                    return unsupported("whose ball leaves the edge");
                }
                return Ok(Section {
                    centre: c,
                    contact: [a, b],
                    face: [fa, fb],
                    radius: Some(r),
                    feet: Some([ua, ub]),
                });
            }
        }
        unsupported("whose ball's centre does not settle")
    }

    /// A ball's sections `secs` at even steps over `a` to `b` on link `link`, their first and last
    /// made the limits there of those between, where they are not.
    ///
    /// A section at a segment's end is shared with the next segment, and is found as the next
    /// finds it where the segment ends at a chain vertex or where a contact crosses onto another
    /// face. Where the links meet at a slight kink, within [`tol::TANGENT`], it stands square to
    /// the next link's tangent; where the two faces a contact crosses between meet at a slight
    /// crease, the ball touches the next face. Either moves the ball along the centres' path by
    /// the kink or crease times its reach, a step no cubic through the sections follows: the fit
    /// would fall no lower than half of it (3.2e-8 on a boat's gunwale, whose sheer runs between
    /// arcs meeting within 6e-7 of tangent). So each end is taken again square to the segment's
    /// own link and with its contacts on its own faces `faces`, those of the section in its middle, both
    /// run on past their ends; where that differs from it, the limit stands for the section.
    /// The segment's face then ends a step within the tolerance off the arc it shares with the
    /// next.
    fn limits(
        &self,
        link: usize,
        (a, b): (f64, f64),
        faces: [FaceId; 2],
        secs: &mut [Section],
    ) -> Result<()> {
        let n = secs.len() - 1;
        for (j, t) in [(0, a), (n, b)] {
            let at = match self.place_in(link, t) {
                Place::Raw(s) if self.closed || (s > 0.0 && s < self.total) => {
                    let (i, d) = self.on(link, s);
                    Place::On(i, d)
                }
                at => at,
            };
            // Where the blend dies out its end is the point itself ([`Vanish`]).
            let raw = self.raw_of(at);
            if self
                .vanish
                .iter()
                .flatten()
                .any(|end| (raw - end.s).abs() <= 1e-12 * (1.0 + self.total))
            {
                continue;
            }
            let from = if j == 0 {
                secs[1].guess()
            } else {
                secs[n - 1].guess()
            };
            let limit = self.settled_on(at, from, Some(faces));
            let Ok(limit) = limit else {
                continue;
            };
            let off = (0..2).fold(limit.centre.dist(secs[j].centre), |m, k| {
                m.max(limit.contact[k].dist(secs[j].contact[k]))
            });
            if off > SETTLED {
                secs[j] = limit;
            }
        }
        Ok(())
    }

    /// The raw chain parameter of `at`.
    fn raw_of(&self, at: Place) -> f64 {
        match at {
            Place::Raw(s) => s,
            Place::On(i, d) => self.links[i].s0 + d,
        }
    }

    /// Each side's size of the section at `at`, which must be positive.
    fn sizes(&self, at: Place) -> Result<[f64; 2]> {
        let f = self
            .along
            .as_ref()
            .map_or(0.0, |a| a.fraction(self.raw_of(at)));
        let d = self.shape.sizes(f);
        if !(d[0] > tol::LINEAR && d[1] > tol::LINEAR) {
            return unsupported("whose size runs out before its section reaches its end face");
        }
        Ok(d)
    }

    /// The ball's radius at `at`: where it varies, the one the length along the chain sizes there.
    fn radius_at(&self, at: Place) -> Result<f64> {
        if self.shape.varies() {
            Ok(self.sizes(at)?[0])
        } else {
            Ok(self.radius)
        }
    }

    /// How fast the ball's radius changes with raw `s` at `at`: its change over the chain's length,
    /// times how fast the length the sizes run with grows there, past the chain's ends as on it,
    /// against the way the sizes run.
    fn radius_rate(&self, at: Place) -> f64 {
        match (&self.shape, &self.along) {
            (Shape::Ball { radius, law }, Some(a)) => {
                let s = self.raw_of(at);
                let d = (radius[1] - radius[0]) * law.rate(a.fraction(s)) * a.length.speed_at(s)
                    / a.total;
                if a.flip { -d } else { d }
            }
            _ => 0.0,
        }
    }

    /// The point of face `f`'s surface in the plane square to the chain at `e`, its unit tangent
    /// `along` on link `i`, at the straight distance `d` from `e` on side `k`'s side of the chain.
    /// Newton steps on the point, whose rows are the surface's normal at its foot (the gradient of
    /// the distance from the surface), the chain's tangent and the direction from `e`; from the
    /// point `d` from `e` square to the chain in side `k`'s tangent plane there, on the side of
    /// the chain away from the other face's material at a convex edge and toward it at a concave
    /// one.
    fn trace_point(
        &self,
        e: Point3,
        along: Vec3,
        i: usize,
        k: usize,
        f: FaceId,
        d: f64,
    ) -> Result<Point3> {
        let nk = outward(self.body, self.links[i].faces[k], e);
        let Some(mut m) = along.cross(nk).unit() else {
            return unsupported("along which a face runs square to the edge");
        };
        // The chain runs as side zero uses it. Its interior is to the
        // left on that face, the other face's to the right, even where
        // their normals coincide and the edge changes convexity.
        if k == 0 {
            m = -m;
        }
        let mut q = e + m * d;
        for _ in 0..60 {
            let (p, n) = self.foot_on(f, q);
            let r = q - e;
            let res = [(q - p).dot(n), r.dot(along), 0.5 * (r.dot(r) - d * d) / d];
            let Some(step) = solve3([n, along, r / d], res) else {
                return unsupported("whose section meets a face square to it");
            };
            q -= step;
            if step.norm() <= 1e-3 * tol::LINEAR {
                if (q - e).dot(m) <= 0.0 {
                    return unsupported("whose face turns back across its section");
                }
                return Ok(q);
            }
        }
        unsupported("whose contact does not settle")
    }

    /// [`Roll::trace_point`] at the length `d` along the trace from `e`, not straight from it. The
    /// trace's length out to a straight distance is that of the chords between its points at 16
    /// and at 32 even steps of the straight distance, taken to their limit by Richardson's
    /// extrapolation; the straight distance is found from the chord of the circle that bends as
    /// the trace does there, by the secant rule.
    fn trace_point_along(
        &self,
        e: Point3,
        along: Vec3,
        i: usize,
        k: usize,
        f: FaceId,
        d: f64,
    ) -> Result<Point3> {
        let length = |c: f64| -> Result<f64> {
            let chords = |n: usize| -> Result<f64> {
                let mut sum = 0.0;
                let mut last = e;
                for j in 1..=n {
                    let q = self.trace_point(e, along, i, k, f, c * j as f64 / n as f64)?;
                    sum += last.dist(q);
                    last = q;
                }
                Ok(sum)
            };
            let (coarse, fine) = (chords(16)?, chords(32)?);
            Ok(fine + (fine - coarse) / 3.0)
        };
        // A trace's length is no less than its chord, and near it for a gentle bend.
        let (mut c0, mut c1) = (d, d);
        let mut g0 = length(c0)? - d;
        if g0.abs() <= 1e-3 * tol::LINEAR {
            return self.trace_point(e, along, i, k, f, c0);
        }
        c1 -= g0;
        for _ in 0..40 {
            if c1.is_nan() || c1 <= 0.0 {
                return unsupported("whose face turns back within its bevel's length along it");
            }
            let g1 = length(c1)? - d;
            if g1.abs() <= 1e-3 * tol::LINEAR {
                return self.trace_point(e, along, i, k, f, c1);
            }
            let next = c1 - g1 * (c1 - c0) / (g1 - g0);
            (c0, g0, c1) = (c1, g1, next);
        }
        unsupported("whose bevel's length along its face does not settle")
    }

    /// Side `k`'s point of the trace at the straight distance `d` from `e`, and its face: on link
    /// `i`'s own face where it lies in it, else on whichever other face of that side about the
    /// link holds it, by the face's trimmed domain, as [`Roll::foot`] chooses; where none does
    /// (past an open chain's end) on the own face's surface.
    fn trace_side(
        &self,
        e: Point3,
        along: Vec3,
        i: usize,
        k: usize,
        d: f64,
    ) -> Result<(Point3, FaceId)> {
        self.side_point(i, k, |f| self.trace_point(e, along, i, k, f, d))
    }

    /// Side `k`'s point `on(f)` of a face `f`: on link `i`'s own face where it lies in it, else on
    /// whichever other face of that side about the link holds it, by the face's trimmed domain, as
    /// [`Roll::foot`] chooses; where none does (past an open chain's end) on the own face's surface.
    fn side_point(
        &self,
        i: usize,
        k: usize,
        on: impl Fn(FaceId) -> Result<Point3>,
    ) -> Result<(Point3, FaceId)> {
        let own = self.links[i].faces[k];
        let p = on(own)?;
        let near = self.near(i, k);
        let in_face = |f: FaceId, p: Point3| self.on_face(f, p);
        if near.is_empty() || in_face(own, p) {
            return Ok((p, own));
        }
        let mut others: Vec<FaceId> = Vec::new();
        for j in near {
            for f in [j.before, j.after] {
                if f != own && !others.contains(&f) {
                    others.push(f);
                }
            }
        }
        for f in others {
            if let Ok(q) = on(f)
                && in_face(f, q)
            {
                return Ok((q, f));
            }
        }
        Ok((p, own))
    }

    /// A bevel's section at `at`: the line between each side's trace point at its setback.
    fn bevel(&self, at: Place) -> Result<Section> {
        let (e, along, i) = self.frame(at)?;
        let d = self.sizes(at)?;
        let along_face = matches!(
            self.shape,
            Shape::Bevel {
                measure: Measure::AlongFace,
                ..
            }
        );
        let side = |k: usize| {
            if along_face {
                self.side_point(i, k, |f| self.trace_point_along(e, along, i, k, f, d[k]))
            } else {
                self.trace_side(e, along, i, k, d[k])
            }
        };
        let (a, fa) = side(0)?;
        let (b, fb) = side(1)?;
        Ok(Section {
            centre: a + (b - e),
            contact: [a, b],
            face: [fa, fb],
            radius: None,
            feet: None,
        })
    }

    /// An angled bevel's section at `at` ([`Shape::Angled`]): from side 0's trace point `a` at
    /// `distance`, along the direction in the plane square to the chain that turns from the trace's
    /// tangent there, pointing back toward the chain, by `angle`, toward the material at a convex
    /// edge and into the groove at a concave one, to where that line first meets side 1's face.
    fn angled(&self, at: Place, distance: f64, angle: f64) -> Result<Section> {
        let (e, along, i) = self.frame(at)?;
        let (a, fa) = self.trace_side(e, along, i, 0, distance)?;
        // The trace's normal at `a` within the plane, the face's outward normal less its part
        // along the chain, and its tangent, that turned a quarter about the chain, back toward it.
        let (_, n) = self.foot_on(fa, a);
        let Some(normal) = (n - along * n.dot(along)).unit() else {
            return unsupported("whose face lies square to its section");
        };
        let mut back = along.cross(normal);
        if back.dot(e - a) < 0.0 {
            back = -back;
        }
        let (sin, cos) = angle.sin_cos();
        let dir = back * cos + normal * (self.side * sin);
        let w = along.cross(dir);
        // Square to the chain in side 1's tangent plane, away from side 0's face where the edge is
        // convex and toward it where concave: the way side 1's trace runs out from the chain.
        let faces = self.links[i].faces;
        let (n1, n0) = (
            outward(self.body, faces[1], e),
            outward(self.body, faces[0], e),
        );
        let Some(mut m) = along.cross(n1).unit() else {
            return unsupported("along which a face runs square to the edge");
        };
        if m.dot(n0) * self.side < 0.0 {
            m = -m;
        }
        // Newton steps on the point, whose rows are the face's normal at its foot, the chain's
        // tangent and the line's normal in the plane; from where the line meets side 1's tangent
        // plane at the chain, the answer on a straight edge between planes.
        let meet = |f: FaceId| -> Result<Point3> {
            let across = dir.dot(n1);
            if across.abs() <= tol::ANGULAR {
                return unsupported("whose bevel does not meet the edge's other face");
            }
            let mut q = a + dir * ((e - a).dot(n1) / across);
            for _ in 0..60 {
                let (p, nf) = self.foot_on(f, q);
                let res = [(q - p).dot(nf), (q - e).dot(along), (q - a).dot(w)];
                let Some(step) = solve3([nf, along, w], res) else {
                    return unsupported("whose bevel meets a face square to it");
                };
                q -= step;
                if step.norm() <= 1e-3 * tol::LINEAR {
                    if (q - a).dot(dir) <= tol::LINEAR || (q - e).dot(m) <= tol::LINEAR {
                        return unsupported("whose bevel does not meet the edge's other face");
                    }
                    return Ok(q);
                }
            }
            unsupported("whose contact does not settle")
        };
        let (b, fb) = self.side_point(i, 1, meet)?;
        Ok(Section {
            centre: a + (b - e),
            contact: [a, b],
            face: [fa, fb],
            radius: None,
            feet: None,
        })
    }

    /// The circle's section at `at`: in the plane square to the chain, the circle of the radius
    /// there tangent to both sides' traces. Each contact is a trace's point at some straight
    /// distance `ρ` from the chain, and the centre the radius from it along the trace's normal in
    /// the plane, the surface's normal less its part along the chain; Newton steps on the two
    /// distances bring the two centres together, their Jacobian by central differences, from the
    /// distances the circle in the wedge of the faces' tangent planes has, `r·√((1 − c)/(1 + c))`
    /// for `c` the cosine between their normals.
    fn circle(&self, at: Place) -> Result<Section> {
        let (e, along, i) = self.frame(at)?;
        let r = self.sizes(at)?[0];
        let centre = |k: usize, rho: f64| -> Result<(Point3, Point3, FaceId)> {
            let (p, f) = self.trace_side(e, along, i, k, rho)?;
            let (_, n) = self.foot_on(f, p);
            let Some(nu) = (n - along * n.dot(along)).unit() else {
                return unsupported("whose face lies square to its section");
            };
            Ok((p + nu * (self.side * r), p, f))
        };
        let faces = self.links[i].faces;
        let c = outward(self.body, faces[0], e).dot(outward(self.body, faces[1], e));
        let mut rho = [r * ((1.0 - c) / (1.0 + c).max(1e-6)).sqrt(); 2];
        let h = 1e-5 * r;
        for _ in 0..40 {
            let (c0, ..) = centre(0, rho[0])?;
            let (c1, ..) = centre(1, rho[1])?;
            let g = c0 - c1;
            let d0 = (centre(0, rho[0] + h)?.0 - centre(0, rho[0] - h)?.0) / (2.0 * h);
            let d1 = (centre(1, rho[1] - h)?.0 - centre(1, rho[1] + h)?.0) / (2.0 * h);
            // [d0 d1]·δ = g by least squares: the centres lie in the plane, so two of the three
            // rows are independent.
            let (a, b, cc) = (d0.dot(d0), d0.dot(d1), d1.dot(d1));
            let det = a * cc - b * b;
            if det.abs() <= 1e-14 * (a * cc).max(f64::MIN_POSITIVE) {
                return unsupported("whose round's centre does not settle");
            }
            let (g0, g1) = (d0.dot(g), d1.dot(g));
            let step = [(cc * g0 - b * g1) / det, (a * g1 - b * g0) / det];
            rho = [rho[0] - step[0], rho[1] - step[1]];
            if !(rho[0] > 0.0 && rho[1] > 0.0) {
                return unsupported("whose round's contact reaches the edge");
            }
            if step[0].abs().max(step[1].abs()) <= 1e-3 * tol::LINEAR {
                let (c0, a, fa) = centre(0, rho[0])?;
                let (c1, b, fb) = centre(1, rho[1])?;
                if c0.dist(c1) > 1e-2 * tol::LINEAR {
                    return unsupported("whose round's centre does not settle");
                }
                if a.dist(e) > 10.0 * r || b.dist(e) > 10.0 * r {
                    return unsupported("whose round leaves the edge");
                }
                return Ok(Section {
                    centre: c0 + (c1 - c0) * 0.5,
                    contact: [a, b],
                    face: [fa, fb],
                    radius: Some(r),
                    feet: None,
                });
            }
        }
        unsupported("whose round's centre does not settle")
    }

    /// Side `k`'s point of the section `sec` to measure across the junction `j` from the face
    /// before it: the contact itself where it lies on either face of the junction, which meet
    /// tangentially there, so it moves smoothly from one onto the other; elsewhere the ball's foot
    /// on the face before's surface, which runs on smoothly past the junction. Square to the chain
    /// away from the joint, the plane need not meet that surface at all (a slot's round end, seen
    /// from far along its flat side), and a trace's contact is measured wherever it lies. The
    /// contact rather than the foot: where the ball stops at a corner rounded as it is, its
    /// centre on the round's axis, its foot on the face before stays on the junction while its
    /// contact turns round the round ([`Roll::pivoted`]).
    ///
    /// But the foot only where it lies on the face before, or runs on past the junction no
    /// farther than the ball's radius from it, and the contact elsewhere. Where the face before
    /// is that round, its junction the one onto the wall after it, and the ball still rolls on
    /// the wall before the round, its centre a little short of the round's axis, the foot on the
    /// round's cylinder lies across the axis from the ball: off the face, twice the radius from
    /// the junction. So it is where the floor under the rim is tilted along the wall before the
    /// round: the sections lean with the floor, the ball's contacts lie behind the chain's point
    /// by the radius times the tilt's sine, and the chain turns onto the round while the ball
    /// still rolls on the wall. That foot says nothing of how far the contact has to go, and level
    /// with the junction across it, as it lay there, it read as the contact crossing the junction
    /// before it ever reached the round. The contact itself lies short of the junction, and runs
    /// on smoothly onto the round.
    fn toward(&self, sec: &Section, k: usize, j: &Junction) -> Point3 {
        if self.shape.ball() && sec.face[k] != j.before && sec.face[k] != j.after {
            let foot = self.foot_on(j.before, sec.centre).0;
            let x = self.body.edge(j.edge);
            let near = || {
                let jc = x.curve.as_ref().expect("a junction has a curve");
                nearest_param(jc, foot, x.range).is_ok_and(|t| jc.eval(t).dist(foot) <= self.radius)
            };
            if self.on_face(j.before, foot) || near() {
                return foot;
            }
        }
        sec.contact[k]
    }

    /// Where, near the joint at the end of link `i`, side `k`'s contact crosses its junction, and
    /// the centre of the ball whose contact lies on the junction there.
    fn crossing(&self, i: usize, k: usize) -> Result<Option<(f64, Point3)>> {
        let Some(j) = &self.joints[i][k] else {
            return Ok(None);
        };
        let n = self.links.len();
        let next = (i + 1) % n;
        let at = self.links[next].s0 + if next == 0 { self.total } else { 0.0 };
        // Up to four radii either side of the joint, in each link's own parameter.
        let speed = |li: usize, d: f64| -> f64 {
            let l = &self.links[li];
            let e = self.body.edge(l.edge);
            let t = if l.forward {
                e.range.0 + d
            } else {
                e.range.1 - d
            };
            e.curve
                .as_ref()
                .map_or(1.0, |c| c.d1(t).1.norm())
                .max(1e-12)
        };
        // Short of each link's far end, by a millionth of it: the section there, at the next
        // vertex, belongs to the link beyond, whose faces about it need not hold this junction's
        // contact. Where the ball stops at a corner rounded as it is, the whole round's contact
        // passes in a link a few steps long, and there a foot on that link's face found off the
        // face would stand for it ([`Roll::foot`]).
        let short = 1.0 - 1e-6;
        // Over as many links as four radii take, past links shorter than the ball either side:
        // where a round's chain runs on off a wall's corner into the short edge a later round cut
        // there, the contact crosses the junction a link or two beyond it.
        let reach = |forward: bool| -> f64 {
            let mut need = 4.0 * self.radius;
            let mut out = 0.0;
            let mut li = if forward { next } else { i };
            for _ in 0..n {
                let len = self.links[li].len;
                let rate = speed(li, if forward { 0.0 } else { len });
                let take = (len * short).min(need / rate);
                out += take;
                need -= take * rate;
                let at_end = !self.closed && if forward { li + 1 == n } else { li == 0 };
                // Only past a link shorter than the ball: across a longer one, as a round the
                // ball's own size that its contact turns round in a few steps, the crossing
                // beyond belongs to that link's own joint.
                if take < len * short || need <= 0.0 || at_end || len * rate >= self.radius {
                    break;
                }
                // The rest of the link, the millionth short of its end, joins the next.
                out += len - take;
                li = if forward {
                    (li + 1) % n
                } else {
                    (li + n - 1) % n
                };
                if li == i || li == next {
                    break;
                }
            }
            out
        };
        let (back, fwd) = (reach(false), reach(true));
        let g = |t: f64, guess: Option<Guess>| -> Result<(f64, Guess, [FaceId; 2])> {
            let sec = self.raw_section(t, guess)?;
            Ok((self.across(j, k, &sec)?, sec.guess(), sec.face))
        };
        // The offset of the ball on the surfaces of `faces`, whatever faces its feet lie in.
        let on = |t: f64, guess: Guess, faces: [FaceId; 2]| -> Result<(f64, Guess)> {
            let sec = self.settled_on(Place::Raw(t), guess, Some(faces))?;
            Ok((self.across(j, k, &sec)?, sec.guess()))
        };
        // A contact that has come to the junction: past the edge of a face whose surface ends
        // there its foot stays on that edge, and the offset is nothing from there on.
        let reached = |d: f64| d.abs() <= 1e-12;
        // Half the period the face closes in across a seam, the offset there running between
        // less and more half of it ([`Roll::across`]).
        let half = if j.seam {
            self.seam_param(j)
                .map_or(f64::INFINITY, |(_, period)| 0.5 * period)
        } else {
            f64::INFINITY
        };
        let steps = 32;
        let mut guess = None;
        let mut prev: Option<(f64, f64, [FaceId; 2])> = None;
        let mut wrapped = false;
        for m in 0..=steps {
            let t = at - back + (back + fwd) * m as f64 / steps as f64;
            let before = guess;
            let (mut d, mut c, mut faces) = g(t, guess)?;
            if reached(d) && prev.is_none() {
                return Ok(Some((t, c.centre)));
            }
            if let Some((tp, dp, fp)) = prev {
                // Near a junction two balls may stand at one place along the chain: the one on
                // the face before it, and one whose foot is held on the edge of the face after,
                // where that face's surface ends, which reads as a contact at the junction though
                // the first has not reached it. A section that reads so is asked of the first:
                // the ball on the surfaces of the faces touched at the step before, where the
                // contact there was on the junction's own face. Short of the junction still, it is
                // the section there.
                let held = (self.shape.ball() && !j.seam && fp[k] == j.before).then_some(fp);
                let seek = |t: f64, from: Option<Guess>| -> Result<(f64, Guess)> {
                    let (d, c, _) = g(t, from)?;
                    if reached(d)
                        && let (Some(f), Some(near)) = (held, from)
                    {
                        match on(t, near, f) {
                            Ok((own, c)) if !reached(own) && own.signum() == dp.signum() => {
                                return Ok((own, c));
                            }
                            Err(Error::Canceled) => return Err(Error::Canceled),
                            _ => {}
                        }
                    }
                    Ok((d, c))
                };
                if reached(d) {
                    let (own, near) = seek(t, before)?;
                    if !reached(own) {
                        (d, c, faces) = (own, near, fp);
                    }
                }
                // Half a turn from the seam the offset jumps from half the period to less half
                // of it: a jump of more than half the period is that, not the crossing.
                let wraps = (d - dp).abs() > half;
                wrapped |= wraps;
                // By halving, not [`bracketed_root`]: between two steps the offset need not
                // cross zero once. Where the ball stops at a corner rounded as it is, it jumps
                // across zero, then comes back down all but to touch it again by the far step.
                // Halving finds the jump, the crossing the segments are cut at; interpolation,
                // drawn by the small offset at the far step, finds the touch.
                //
                // Each section is sought from the last one found short of the crossing. Where a
                // contact comes to the top of a wall and rolls on over a round there, for a
                // little way before the crossing a second ball stands at the same place along
                // the chain, already on the round and cutting into the wall: sought from the far
                // step's section, the halving would follow that one back to where it begins.
                //
                // A contact come to the junction stays there, past the edge of a face whose
                // surface ends at it: the crossing is where that begins.
                if (reached(d) || dp.signum() != d.signum()) && !wraps {
                    let (mut lo, mut hi, mut from) = (tp, t, before);
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        let (gm, c) = seek(mid, from)?;
                        if !reached(gm) && gm.signum() == dp.signum() {
                            (lo, from) = (mid, Some(c));
                        } else {
                            hi = mid;
                        }
                    }
                    let root = 0.5 * (lo + hi);
                    return Ok(Some((root, seek(root, from)?.1.centre)));
                }
            }
            guess = Some(c);
            prev = Some((t, d, faces));
        }
        if wrapped {
            return Ok(None);
        }
        unsupported("whose contact never crosses onto the next face")
    }

    /// Whether the seam `j` lies at one value of its face's second parameter rather than its
    /// first, and the period the face closes in along that one: the first round a surface of
    /// revolution, the second round a pipe swept along a path, and on a surface closed in both,
    /// as a torus, the one the seam's edge keeps from its vertex to its middle.
    fn seam_param(&self, j: &Junction) -> Option<(bool, f64)> {
        let s = self.surface(j.before);
        let near = |d: f64, p: f64| ((d + 0.5 * p).rem_euclid(p) - 0.5 * p).abs();
        match (s.u_period(), s.v_period()) {
            (Some(a), Some(b)) => {
                let x = self.body.edge(j.edge);
                let c = x.curve.as_ref()?;
                let at = crate::measure::face_params(self.body, j.before, j.at);
                let mid = crate::measure::face_params(
                    self.body,
                    j.before,
                    c.eval(0.5 * (x.range.0 + x.range.1)),
                );
                Some(if near(mid.x - at.x, a) <= near(mid.y - at.y, b) {
                    (false, a)
                } else {
                    (true, b)
                })
            }
            (Some(a), None) => Some((false, a)),
            (None, Some(b)) => Some((true, b)),
            (None, None) => None,
        }
    }

    /// How far section `sec`'s contact on side `k` lies short of the junction `j`, zero where it
    /// reaches it: across a seam's parameter, or across the curve between two faces.
    fn across(&self, j: &Junction, k: usize, sec: &Section) -> Result<f64> {
        if j.seam {
            // Across the parameter the face closes in, from the seam's value of it. The face's
            // own parameters: a surface of revolution whose meridian crosses its axis gives each
            // point a pair from the other half too, half a turn round.
            let Some((along_v, period)) = self.seam_param(j) else {
                return unsupported("whose seam lies along no parameter its face closes in");
            };
            let pick = |p: Vec2| if along_v { p.y } else { p.x };
            let seam = pick(crate::measure::face_params(self.body, j.before, j.at));
            let x = pick(crate::measure::face_params(
                self.body,
                j.before,
                sec.contact[k],
            ));
            return Ok((x - seam + 0.5 * period).rem_euclid(period) - 0.5 * period);
        }
        // The foot on the face before the junction, across the junction curve from it.
        let x = self.body.edge(j.edge);
        let jc = x.curve.as_ref().expect("a junction has a curve");
        let p = self.toward(sec, k, j);
        let tq = nearest_param(jc, p, x.range)?;
        let (q, tj) = jc.d1(tq);
        let across = outward(self.body, j.before, q).cross(tj).unit_or_zero();
        Ok((p - q).dot(across))
    }

    /// Where the chain loses the smoothness the sections need, in `s`. The sections stand square
    /// to the chain, turning with its tangent, so lose a derivative more than it does, and need it
    /// C³; or square to the centres' path through the chain's point, and need it C². That is lost
    /// at a knot of an edge's own curve, except an intersection curve's approximation, whose knots
    /// are where the fit put them; and wherever an edge crosses a line of either face's parameters
    /// along which the surface is no smoother, the true edge being smooth only as far as both.
    /// In the raw chain parameter, the blend's outside a [`Stretch`]: inside one, in the path's
    /// length, the chain's knots kink no section.
    fn edge_knots(&self) -> Result<Vec<f64>> {
        let need = if self.spine { 2 } else { 3 };
        let mut out = Vec::new();
        for l in &self.links {
            let x = self.body.edge(l.edge);
            let c = x.curve.as_ref().expect("a picked edge has a curve");
            let to_s = |t: f64| {
                l.s0 + if l.forward {
                    t - x.range.0
                } else {
                    x.range.1 - t
                }
            };
            let breaks = c.breakpoints(x.range.0, x.range.1);
            if !matches!(c, Curve::Intersection(_)) {
                out.extend(
                    breaks
                        .iter()
                        .filter(|&&t| curve_smoothness(c, t) < need)
                        .map(|&t| to_s(t)),
                );
            }
            // Steps at the curve's own knots and evenly between, so each step stays within a
            // piece of it.
            let mut ts: Vec<f64> = (0..=KNOT_STEPS)
                .map(|i| x.range.0 + (x.range.1 - x.range.0) * i as f64 / KNOT_STEPS as f64)
                .chain(breaks)
                .collect();
            ts.sort_by(f64::total_cmp);
            ts.dedup();
            let steps: Vec<(f64, Point3)> = ts.iter().map(|&t| (t, c.eval(t))).collect();
            let faces: BTreeSet<FaceId> = l.faces.into_iter().collect();
            for f in faces {
                let surface = self.surface(f);
                for w in steps.windows(2) {
                    let found = line_crossings(surface, need, w[0], w[1], |t| Ok(c.eval(t)))?;
                    out.extend(
                        found
                            .into_iter()
                            .filter(|&t| t > x.range.0 && t < x.range.1)
                            .map(to_s),
                    );
                }
            }
        }
        Ok(out)
    }

    /// Where, between blend parameters `a` and `b`, a contact crosses a line of its face's parameters along which
    /// the face's surface is less than C³: its normal there, and so the section, loses its second
    /// derivative. The contacts are read at [`KNOT_STEPS`] even steps. The contact crosses those
    /// lines where the chain does only where the section stands square to them (a wall standing
    /// square to a flat top); elsewhere (the same wall under a slope) a little way off. Each
    /// crossing costs a search of its own in sections, so they are looked for only where the
    /// blend's fit from `a` to `b` falls too slowly to take it whole.
    fn face_knots(&self, a: f64, b: f64) -> Result<Vec<f64>> {
        let mut steps = Vec::with_capacity(KNOT_STEPS + 1);
        let mut guess = None;
        for i in 0..=KNOT_STEPS {
            let t = a + (b - a) * i as f64 / KNOT_STEPS as f64;
            let sec = self.section(t, guess)?;
            guess = Some(sec.guess());
            steps.push((t, sec));
        }
        let mut out = Vec::new();
        for k in 0..2 {
            for w in steps.windows(2) {
                let ((t0, s0), (t1, s1)) = (w[0], w[1]);
                // A step may end, or start, where the contact crosses onto another face: between
                // its ends the contact lies on the one face whose surface holds both, the
                // crossing a point of the edge the two faces share.
                let on = |f: FaceId, p: Point3| self.foot_on(f, p).0.dist(p) <= tol::LINEAR;
                let face = if s0.face[k] == s1.face[k] || on(s0.face[k], s1.contact[k]) {
                    s0.face[k]
                } else if on(s1.face[k], s0.contact[k]) {
                    s1.face[k]
                } else {
                    continue;
                };
                let guess = std::cell::Cell::new(Some(s0.guess()));
                let at = |t: f64| -> Result<Point3> {
                    let sec = self.section(t, guess.get())?;
                    guess.set(Some(sec.guess()));
                    Ok(sec.contact[k])
                };
                let surface = self.surface(face);
                let found =
                    line_crossings(surface, 3, (t0, s0.contact[k]), (t1, s1.contact[k]), at)?;
                out.extend(found.into_iter().filter(|&t| t > a && t < b));
            }
        }
        Ok(out)
    }

    /// `s*(v)`: where the section's arc point at `v` meets end `e`'s plane, near `from`. Secant
    /// steps from `from`, each section's Newton started from the last centre; a search for a sign
    /// change and a bracketed root ([`bracketed_root`]) where the secant strays. Both look back
    /// towards the chain first: where the arc point only touches the end face at `v` = 0 or 1,
    /// two roots part from the touch as `v` leaves it, and the one on the chain's side is the
    /// trim. Where the secant comes to rest short of the face, the point nearest it within the
    /// rounding of its distance ([`Roll::rounding`]), the point only touches the face there, the
    /// two roots one, and that is the trim.
    fn trim_at(&self, e: &End, v: f64, from: f64) -> Result<f64> {
        if let Some((k, touch)) = e.tangent {
            return self.trim_tangent(e, k, touch, v, from);
        }
        let guess = std::cell::Cell::new(None);
        let g = |s: f64| -> Result<f64> {
            let sec = self.section(s, guess.get())?;
            guess.set(Some(sec.guess()));
            Ok(e.side(sec.at(v)?))
        };
        let g0 = g(from)?;
        if g0 == 0.0 {
            return Ok(from);
        }
        let (mut a, mut ga) = (from, g0);
        let (mut b, mut gb) = (from - e.onward * 1e-3 * self.radius, 0.0);
        gb = if b != a { g(b)? } else { gb };
        let mut nearest = if gb.abs() < g0.abs() { b } else { from };
        let mut least = gb.abs().min(g0.abs());
        for _ in 0..40 {
            if gb == ga {
                break;
            }
            let c = b - gb * (b - a) / (gb - ga);
            if !c.is_finite() || (c - from).abs() > 20.0 * self.radius {
                break;
            }
            (a, ga) = (b, gb);
            b = c;
            gb = g(b)?;
            if gb == 0.0 || (b - a).abs() <= 1e-14 * (1.0 + b.abs()) {
                return Ok(b);
            }
            if gb.abs() < least {
                (nearest, least) = (b, gb.abs());
            }
        }
        if least <= self.rounding(self.section(nearest, None)?.at(v)?) {
            return Ok(nearest);
        }
        let step = 0.25 * self.radius;
        for k in 1..=80 {
            for dir in [-e.onward, e.onward] {
                let (p, b) = (
                    from + dir * step * (k - 1) as f64,
                    from + dir * step * k as f64,
                );
                let gb = g(b)?;
                if gb.signum() != g0.signum() {
                    let gp = g(p)?;
                    return if p < b {
                        bracketed_root(p, b, gp, gb, g)
                    } else {
                        bracketed_root(b, p, gb, gp, g)
                    };
                }
            }
        }
        unsupported("whose end face never crosses it")
    }

    /// Where side `k`'s contact crosses the edge `e.edges[k]` between its face and end `e`'s face,
    /// which runs on from it all but tangentially: the `s` near the chain's end at which the contact's
    /// offset across the edge, within the side's face, changes sign, by steps either way that
    /// double until it does, and a bracketed root ([`bracketed_root`]).
    fn touching(&self, e: &End, k: usize) -> Result<f64> {
        let x = self.body.edge(e.edges[k]);
        let Some(c) = x.curve.as_ref() else {
            return unsupported("ending on a face whose edge with a side has no curve");
        };
        let side = self.links[if e.onward < 0.0 {
            0
        } else {
            self.links.len() - 1
        }]
        .faces[k];
        let guess = std::cell::Cell::new(None);
        let g = |s: f64| -> Result<f64> {
            let sec = self.section(s, guess.get())?;
            guess.set(Some(sec.guess()));
            let p = sec.contact[k];
            let t = nearest_param(c, p, x.range)?;
            let (q, d) = c.d1(t);
            let (_, n) = self.foot_on(side, q);
            let Some(across) = d.cross(n).unit() else {
                return unsupported("ending on a face whose edge with a side has no direction");
            };
            Ok((p - q).dot(across))
        };
        let from = if e.onward < 0.0 { 0.0 } else { self.total };
        // The nearer of the first changes either way.
        let step = 1e-3 * self.radius;
        let mut h = step;
        let g0 = g(from)?;
        let mut last = [(from, g0); 2];
        while h <= 1e3 * self.radius {
            for (i, way) in [1.0, -1.0].into_iter().enumerate() {
                let b = from + way * h;
                let gb = g(b)?;
                if gb == 0.0 || gb.signum() != g0.signum() {
                    let (a, ga) = last[i];
                    return if a < b {
                        bracketed_root(a, b, ga, gb, g)
                    } else {
                        bracketed_root(b, a, gb, ga, g)
                    };
                }
                last[i] = (b, gb);
            }
            h *= 2.0;
        }
        unsupported("whose contact never crosses its end face's edge")
    }

    /// `s*(v)` at end `e`, whose face runs on from side `k`'s at no more than a crease too slight
    /// to tell a crossing by ([`NEARLY_TANGENT`]), that side's contact crossing the edge between
    /// them at `touch` ([`Roll::touching`]).
    ///
    /// There the end face's surface all but touches the blend: running on from the side's face,
    /// it parts from it at second order, as the blend's arc does, so near the vertex the section's
    /// point at `v` crosses it twice, once either side of `touch`, the two crossings meeting there
    /// as `v` comes to `k`; where the end face bends the other way from the side's face than the
    /// arc, once. Taken at a crossing of its own, `s*` would be no better known than the slight
    /// crease lets it be, and the two crossings could be told apart only near `touch`. So `s*` at
    /// `k` is `touch`, where the contact crosses the edge itself, and elsewhere the crossing on
    /// from it past the chain's end, or where there is none, back toward the chain: the first
    /// change of sign that way from `from` where that lies on the same side of `touch` and on the
    /// kept side of the end face, else from `touch`, by steps that double until it changes, and a
    /// bracketed root ([`bracketed_root`]).
    fn trim_tangent(&self, e: &End, k: usize, touch: f64, v: f64, from: f64) -> Result<f64> {
        if v == k as f64 {
            return Ok(touch);
        }
        let guess = std::cell::Cell::new(None);
        let g = |s: f64| -> Result<f64> {
            let sec = self.section(s, guess.get())?;
            guess.set(Some(sec.guess()));
            Ok(e.side(sec.at(v)?))
        };
        let step = 1e-3 * self.radius;
        let gt = g(touch)?;
        if from != touch {
            let way = (from - touch).signum();
            let gf = g(from)?;
            if gf > 0.0 {
                if let Some(s) = first_change(from, way, step, self.radius, &g)? {
                    return Ok(s);
                }
            } else if gt > 0.0 {
                return if touch < from {
                    bracketed_root(touch, from, gt, gf, g)
                } else {
                    bracketed_root(from, touch, gf, gt, g)
                };
            }
        }
        for way in [e.onward, -e.onward] {
            if let Some(s) = first_change(touch, way, step, self.radius, &g)? {
                return Ok(s);
            }
        }
        unsupported("whose end face never crosses it")
    }

    /// How far a point `q` of the fitted trim at `v` lies from the true one, `s` its true `s*`
    /// there: off the end face's surface, or off the blend's, whichever is the more, the latter
    /// across its tangent plane at the true point. Where the end face only touches the blend at
    /// one end of the trim, `s*` near there is ill-conditioned, the end face parting from the
    /// blend at second order, and the true point is as uncertain along the blend; this measures
    /// only how far the fitted curve strays from the two surfaces it lies on.
    fn trim_miss(&self, e: &End, v: f64, s: f64, q: Point3) -> Result<f64> {
        let sec = self.section(s, None)?;
        let p = sec.at(v)?;
        let h = 1e-4;
        let across = sec.at((v + h).min(1.0))? - sec.at((v - h).max(0.0))?;
        let step = 1e-4 * self.radius;
        let along = self.section(s + step, Some(sec.guess()))?.at(v)?
            - self.section(s - step, Some(sec.guess()))?.at(v)?;
        let Some(n) = across.cross(along).unit() else {
            return unsupported("whose trim crosses a section that closes up");
        };
        Ok(e.side(q).abs().max((q - p).dot(n).abs()))
    }

    /// Where the section's point at `v` = `k` only touches end `e`'s face near `s`, its `s*`
    /// there: `None` where, running on along the blend, the point leaves the face's surface by
    /// more than [`NEARLY_TANGENT`] of the way it moves, unlike a contact a hole is tangent to.
    ///
    /// A root sought at a touch is known only to the square root of the distance's rounding. The
    /// point comes nearest the surface at the vertex of the parabola through the sections where
    /// it lies a ten thousandth of the ball's radius either way along its path, and through those
    /// twice as far: each vertex lies off the least by the square of its step times the
    /// distance's third derivative, and the two together cancel that (Richardson's
    /// extrapolation). Where the least lies under the surface by more than the rounding of the
    /// point's coordinates, or of the ball's radius near the origin, the point crosses the
    /// surface twice, and `s` stays.
    fn touch_at(&self, e: &End, k: usize, s: f64) -> Result<Option<f64>> {
        let v = k as f64;
        let sec = self.section(s, None)?;
        let point = |t: f64| -> Result<Point3> { self.section(t, Some(sec.guess()))?.at(v) };
        let side = |t: f64| -> Result<f64> { Ok(e.side(point(t)?)) };
        let step = 1e-4 * self.radius;
        let (a, b) = (point(s - step)?, point(s + step)?);
        let (lo, hi) = (e.side(a), e.side(b));
        if (hi - lo).abs() > NEARLY_TANGENT * b.dist(a) {
            return Ok(None);
        }
        let at = sec.at(v)?;
        let vertex =
            |h: f64, lo: f64, hi: f64| s - 0.5 * h * (hi - lo) / (hi - 2.0 * e.side(at) + lo);
        let h = step * (2.0 * step / b.dist(a)).min(1.0);
        let near = vertex(h, side(s - h)?, side(s + h)?);
        let far = vertex(2.0 * h, side(s - 2.0 * h)?, side(s + 2.0 * h)?);
        let least = near + (near - far) / 3.0;
        let touches = (least - s).abs() <= step && side(least)?.abs() <= self.rounding(at);
        Ok(Some(if touches { least } else { s }))
    }

    /// Where the section's point at `v` = `k` crosses end `e`'s face twice close by, `s` its
    /// crossing on the chain's side, how far past that end it would only touch, as the trim
    /// curve's parameter measures it ([`Grade`]): `None` where, along the blend, the point comes
    /// nearest the face's surface on the kept side, or back towards the chain, or where that least
    /// distance does not deepen as `v` leaves the end.
    ///
    /// The least lies at the vertex of the parabola through the point's distance a ten thousandth
    /// of the ball's radius either way along its path, as [`Roll::touch_at`] steps, each vertex
    /// sought from the last within the ball's radius along the path. As `v` leaves the end it
    /// deepens at the rate the distance there does (the envelope theorem), read by a one-sided
    /// difference of second order, and the point would only touch where the least, run back past
    /// the end at that rate, comes up to the surface: `None` too where that lies a whole section
    /// or more past it, as no bend is left there to grade.
    fn near_touch(&self, e: &End, k: usize, s: f64) -> Result<Option<f64>> {
        let guess = self.section(s, None)?.guess();
        let point = |t: f64, v: f64| -> Result<Point3> { self.section(t, Some(guess))?.at(v) };
        let side = |t: f64, v: f64| -> Result<f64> { Ok(e.side(point(t, v)?)) };
        let (v, step) = (k as f64, 1e-4 * self.radius);
        // How far `s` runs as the point moves a unit length along its path.
        let per = 2.0 * step / point(s + step, v)?.dist(point(s - step, v)?);
        if !per.is_finite() {
            return Ok(None);
        }
        let h = step * per.min(1.0);
        let mut least = s;
        let mut moved = f64::INFINITY;
        for _ in 0..40 {
            let (lo, mid, hi) = (side(least - h, v)?, side(least, v)?, side(least + h, v)?);
            let bend = hi - 2.0 * mid + lo;
            if bend <= 0.0 {
                break;
            }
            moved = 0.5 * h * (hi - lo) / bend;
            least -= moved;
            if !least.is_finite() || (least - s).abs() > self.radius * per {
                return Ok(None);
            }
            if moved.abs() <= 1e-3 * h {
                break;
            }
        }
        let deepest = side(least, v)?;
        if moved.abs() > 1e-3 * h || deepest >= 0.0 || (least - s) * e.onward <= 0.0 {
            return Ok(None);
        }
        let (inward, dv) = (1.0 - 2.0 * v, 1e-3);
        let rate = (-3.0 * deepest + 4.0 * side(least, v + inward * dv)?
            - side(least, v + 2.0 * inward * dv)?)
            / (2.0 * dv);
        if rate >= 0.0 {
            return Ok(None);
        }
        let past = deepest / rate;
        if !past.is_finite() || past >= 1.0 {
            return Ok(None);
        }
        Ok(Some(past + (past * past + past).sqrt()))
    }

    /// The rounding of a distance from the point `at` to a surface: of the point's coordinates,
    /// or of the ball's radius near the origin.
    fn rounding(&self, at: Point3) -> f64 {
        64.0 * f64::EPSILON * at.norm().max(self.radius)
    }
}

/// The root of `g` nearest `from` going `way` (±1), the first change of its sign from `g(from)`
/// by steps from `step` that double, out to `reach` times a thousand, and then the root bracketed
/// between the last two points ([`bracketed_root`]); or none.
fn first_change(
    from: f64,
    way: f64,
    step: f64,
    reach: f64,
    g: &dyn Fn(f64) -> Result<f64>,
) -> Result<Option<f64>> {
    let g0 = g(from)?;
    if g0 == 0.0 {
        return Ok(Some(from));
    }
    let (mut a, mut ga) = (from, g0);
    let mut h = step;
    while h <= 1e3 * reach {
        let b = from + way * h;
        let gb = g(b)?;
        if gb == 0.0 {
            return Ok(Some(b));
        }
        if gb.signum() != g0.signum() {
            return if a < b {
                bracketed_root(a, b, ga, gb, g).map(Some)
            } else {
                bracketed_root(b, a, gb, ga, g).map(Some)
            };
        }
        (a, ga) = (b, gb);
        h *= 2.0;
    }
    Ok(None)
}

/// Where the foot of `q` on spline surface `n` lies past the edge of its parameters, the
/// projection `uv` having stopped on that edge: Gauss–Newton steps on the surface's polynomial
/// continuation. None where `uv` lies inside, or the steps do not settle.
fn extended_foot(n: &NurbsSurface, q: Point3, uv: Vec2) -> Option<Vec2> {
    if !on_domain_edge(n, uv) {
        return None;
    }
    extended_foot_from(n, q, uv)
}

/// The foot of `q` on spline `n` from `uv`, a foot found to within a search's tolerance, by Newton
/// on the distance's gradient until a step moves the point by no more than its coordinates'
/// rounding. A foot inside the parameters is kept inside, and one on their edge or past it, on
/// the end spans run on, is polished there; where Newton would leave the parameters, find no
/// step, or move the point further than the search could have left it short, `uv` stands.
fn polished_foot(n: &NurbsSurface, q: Point3, uv: Vec2) -> Vec2 {
    let inside = within_domain(n, uv) && !on_domain_edge(n, uv);
    let point = |at: Vec2| {
        if within_domain(n, at) {
            n.eval(at.x, at.y)
        } else {
            n.d1_by_polys(at.x, at.y).0
        }
    };
    let start = point(uv);
    let mut at = uv;
    for _ in 0..4 {
        let [p, su, sv, suu, suv, svv] = n.d2(at.x, at.y);
        let r = p - q;
        let (a, b, d) = (
            su.dot(su) + r.dot(suu),
            su.dot(sv) + r.dot(suv),
            sv.dot(sv) + r.dot(svv),
        );
        let det = a * d - b * b;
        if det.is_nan() || det.abs() <= 1e-300 {
            return uv;
        }
        let (gu, gv) = (r.dot(su), r.dot(sv));
        let step = Vec2::new((d * gu - b * gv) / det, (a * gv - b * gu) / det);
        let next = at - step;
        if inside && !within_domain(n, next) {
            return uv;
        }
        at = next;
        let moved = (su * step.x + sv * step.y).norm();
        if moved <= 4.0 * f64::EPSILON * (1.0 + q.norm()) {
            break;
        }
    }
    if point(at).dist(start) > tol::LINEAR {
        return uv;
    }
    at
}

/// Whether `uv` lies on an edge of spline `n`'s parameters that no period joins to another.
fn on_domain_edge(n: &NurbsSurface, uv: Vec2) -> bool {
    let ((u0, u1), (v0, v1)) = n.domain();
    let edge = |x: f64, a: f64, b: f64| {
        (x - a).abs() <= 1e-12 * (b - a) || (b - x).abs() <= 1e-12 * (b - a)
    };
    let periodic = (n.u_period().is_some(), n.v_period().is_some());
    (!periodic.0 && edge(uv.x, u0, u1)) || (!periodic.1 && edge(uv.y, v0, v1))
}

/// Whether `uv` lies within spline `n`'s parameters, a periodic one anywhere.
fn within_domain(n: &NurbsSurface, uv: Vec2) -> bool {
    let ((u0, u1), (v0, v1)) = n.domain();
    (n.u_period().is_some() || (uv.x >= u0 && uv.x <= u1))
        && (n.v_period().is_some() || (uv.y >= v0 && uv.y <= v1))
}

/// [`extended_foot`] by Newton from `uv`, wherever it lies.
fn extended_foot_from(n: &NurbsSurface, q: Point3, uv: Vec2) -> Option<Vec2> {
    let mut uv = uv;
    for _ in 0..40 {
        let (p, su, sv) = if within_domain(n, uv) {
            n.d1(uv.x, uv.y)
        } else {
            n.d1_by_polys(uv.x, uv.y)
        };
        let r = q - p;
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        if det.abs() <= 1e-300 {
            return None;
        }
        let (gu, gv) = (su.dot(r), sv.dot(r));
        let step = Vec2::new((c * gu - b * gv) / det, (a * gv - b * gu) / det);
        uv = uv + step;
        if step.x.abs() * su.norm() + step.y.abs() * sv.norm() <= 1e-3 * tol::LINEAR {
            return Some(uv);
        }
    }
    None
}

/// The root of `g` between `lo` and `hi`, where `g` is `glo` and `ghi`, of opposite signs:
/// Brent's method, which keeps the root bracketed, stepping by inverse quadratic or linear
/// interpolation where that closes on it fast enough and by halving where it does not (R. P.
/// Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973, ch. 4). It
/// stops once the bracket is a few units in the last place of the root wide, or, for a root at
/// zero, as wide as halving `hi − lo` eighty times leaves it. Where `g` crosses zero once between
/// `lo` and `hi`, that is the root halving finds, to the noise in `g`, in a few evaluations
/// rather than eighty; where more than once, it may find another. Where `glo` or `ghi` is zero,
/// or the two share a sign, it halves ([`halve`]).
fn bracketed_root(
    lo: f64,
    hi: f64,
    glo: f64,
    ghi: f64,
    g: impl Fn(f64) -> Result<f64>,
) -> Result<f64> {
    let bracketed = glo != 0.0 && ghi != 0.0 && glo.signum() != ghi.signum();
    if !bracketed || !lo.is_finite() || !hi.is_finite() {
        return halve(lo, hi, glo, g);
    }
    // The width halving eighty times would leave.
    let floor = 0.5 * (hi - lo).abs() * 2f64.powi(-80);
    // `b` the best estimate, `c` across the root from it, `a` the estimate before `b`.
    let (mut a, mut fa) = (lo, glo);
    let (mut b, mut fb) = (hi, ghi);
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    // Brent's safeguards bound the steps by about the square of halving's count; the bound here
    // is only a stop, far past what any root takes.
    for _ in 0..400 {
        if fb.signum() == fc.signum() {
            (c, fc) = (a, fa);
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            (a, fa) = (b, fb);
            (b, fb) = (c, fc);
            (c, fc) = (a, fa);
        }
        let tol = 2.0 * f64::EPSILON * b.abs() + floor;
        let m = 0.5 * (c - b);
        if m.abs() <= tol || fb == 0.0 {
            return Ok(b);
        }
        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if a == c {
                // Linear interpolation.
                (2.0 * m * s, 1.0 - s)
            } else {
                // Inverse quadratic interpolation.
                let (q, r) = (fa / fc, fb / fc);
                (
                    s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0)),
                    (q - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * m * q - (tol * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = m;
                e = d;
            }
        } else {
            d = m;
            e = d;
        }
        (a, fa) = (b, fb);
        b += if d.abs() > tol { d } else { tol.copysign(m) };
        fb = g(b)?;
    }
    Ok(b)
}

/// The root of `g` between `lo` and `hi`, `g(lo)` having the sign of `glo`, by halving.
fn halve(mut lo: f64, mut hi: f64, glo: f64, g: impl Fn(f64) -> Result<f64>) -> Result<f64> {
    let mut glo = glo;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        let gm = g(mid)?;
        if gm == 0.0 {
            return Ok(mid);
        }
        if gm.signum() == glo.signum() {
            (lo, glo) = (mid, gm);
        } else {
            hi = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

/// `x` with `[r0; r1; r2]·x = f`, or `None` when the rows are dependent.
/// How fast a ball's centre moves where it moves `ahead` along the chain's unit tangent `t` and
/// `dr` along each of its contact normals `n`: along their cross product, the path a centre of
/// one radius keeps to, and by `dr` times `m`, which meets each normal at 1 and lies square to
/// that path.
fn centre_rate(t: Vec3, ahead: f64, n: [Vec3; 2], dr: f64) -> Result<Vec3> {
    let Some(path) = n[0].cross(n[1]).unit() else {
        return unsupported("whose faces are parallel");
    };
    let lean = path.dot(t);
    if lean.abs() <= 1e-9 {
        return unsupported("whose centres' path runs square to the chain");
    }
    let m = (n[0] + n[1]) * (1.0 / (1.0 + n[0].dot(n[1])).max(1e-12));
    Ok(path * ((ahead - dr * m.dot(t)) / lean) + m * dr)
}

fn solve3(r: [Vec3; 3], f: [f64; 3]) -> Option<Vec3> {
    let det = r[0].dot(r[1].cross(r[2]));
    if det.abs() <= 1e-12 {
        return None;
    }
    let (c0, c1, c2) = (r[1].cross(r[2]), r[2].cross(r[0]), r[0].cross(r[1]));
    Some((c0 * f[0] + c1 * f[1] + c2 * f[2]) / det)
}

/// One segment's blend from `a` to `b`, on the faces `face`.
struct Segment {
    a: f64,
    b: f64,
    link: usize,
    face: [FaceId; 2],
    form: Form,
    /// Where the segment is fitted pieces joined ([`joined_pieces`]), each piece's span and how
    /// many sections it was fitted through, evenly; empty where it is fitted whole.
    pieces: Vec<(f64, f64, usize)>,
}

/// A piece of the section arc at a bound: its range across, from 0 to 1, its edge, and the segment
/// whose closed-form piece made it, on whose surface it runs along a parameter line.
type Arc = (f64, f64, EdgeId, Option<usize>);

/// What a segment's surface is: fitted, or a closed form built outright ([`piece`]).
enum Form {
    Fitted {
        surface: Box<NurbsSurface>,
        contact: Box<[BSpline; 2]>,
    },
    Exact(Box<piece::Exact>),
}

impl Segment {
    /// The parameters a fitted segment's sections were taken at, piece by piece: each piece's
    /// even steps, the first of each after the first being the last of the one before.
    fn even_steps(&self) -> Vec<Vec<f64>> {
        let even = |a: f64, b: f64, count: usize| -> Vec<f64> {
            (0..count)
                .map(|i| a + (b - a) * i as f64 / (count.max(2) - 1) as f64)
                .collect()
        };
        if self.pieces.is_empty() {
            return vec![even(
                self.a,
                self.b,
                self.contact()[0].control_points().len(),
            )];
        }
        self.pieces.iter().map(|&(a, b, n)| even(a, b, n)).collect()
    }

    /// The fitted surface, of a segment that is fitted.
    fn surface(&self) -> &NurbsSurface {
        match &self.form {
            Form::Fitted { surface, .. } => surface,
            Form::Exact(_) => unreachable!("a fitted segment"),
        }
    }

    /// The fitted contact curves, of a segment that is fitted.
    fn contact(&self) -> &[BSpline; 2] {
        match &self.form {
            Form::Fitted { contact, .. } => contact,
            Form::Exact(_) => unreachable!("a fitted segment"),
        }
    }

    /// The closed-form piece, of a segment that is one.
    fn exact(&self) -> Option<&piece::Exact> {
        match &self.form {
            Form::Exact(p) => Some(p),
            Form::Fitted { .. } => None,
        }
    }
}

/// The blend from `a` to `b`, its control rows interpolated by cubics in `s` through 8, 16, …
/// sections until it lies within [`FIT`] of the true one.
fn fit(roll: &Roll, a: f64, b: f64) -> Result<Segment> {
    match fit_or_slow(roll, a, b, Fit::Piece)? {
        Some(s) => Ok(s),
        None => unsupported("whose sections do not fit within the tolerance"),
    }
}

#[derive(PartialEq)]
enum Fit {
    /// Try the whole span before looking for knots.
    Whole,
    /// Fit a piece between knots with the full sample budget.
    Piece,
    /// Try a short fit before bisecting again.
    Local,
}

const LOCAL_STEPS: usize = 64;

/// Between fitted supports the contact can cross hundreds of knots, yet
/// need close spacing only where the two faces come together. Try halves
/// before finding every crossing. Keep the finest spacing no finer than
/// the last whole fit and accept only pieces that join as one strip.
fn fit_halves(roll: &Roll, a: f64, b: f64) -> Result<Option<Segment>> {
    let mut pieces = Vec::new();
    let mut pending = vec![(a, b, LOCAL_STEPS)];
    while let Some((lo, hi, count)) = pending.pop() {
        // The caller has already tried the whole span at this spacing.
        if count > LOCAL_STEPS
            && let Some(piece) = fit_or_slow(roll, lo, hi, Fit::Local)?
        {
            pieces.push(piece);
            continue;
        }
        if count >= SAMPLES[SAMPLES.len() - 1] {
            return Ok(None);
        }
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            return Ok(None);
        }
        pending.push((mid, hi, count * 2));
        pending.push((lo, mid, count * 2));
    }
    Ok(joined_pieces(roll, &pieces.iter().collect::<Vec<_>>()))
}

/// [`fit`], or `None` for a whole span when the fit falls too slowly to reach [`FIT`] by the last of
/// [`SAMPLES`]. Where the rows are C³ the error falls by 16 each time the sections double, where
/// C² by 8 at least, but across a section where they are only C¹ by 4: from 64 sections on, the
/// last fall, at most 16, carried on to the last count, must reach the fit.
fn fit_or_slow(roll: &Roll, a: f64, b: f64, mode: Fit) -> Result<Option<Segment>> {
    let link = roll.link_at(0.5 * (a + b));
    let dies_at = [a, b].map(|t| {
        roll.shape.ball() && {
            let raw = roll.raw_of(roll.place_in(link, t));
            roll.vanish
                .iter()
                .flatten()
                .any(|end| (raw - end.s).abs() <= 1e-12 * (1.0 + roll.total))
        }
    });
    let dies_out = dies_at != [false; 2];
    let mut best: Option<(f64, Segment)> = None;
    let mut last: Option<f64> = None;
    // The sections of the count before, and those found halfway between them to measure its
    // fit: together, in turn, the sections of this count, each count being twice the last. They
    // are kept where the first of them stood as it was found. Where it was moved to the ball on
    // its own faces, below, the next count's sections are sought anew from it, one after another,
    // and follow that ball where two stand near the end.
    let mut before: Option<(Vec<Section>, Vec<Section>)> = None;
    let mut from: Option<Guess> = None;
    for (step, &n) in SAMPLES.iter().enumerate() {
        let params: Vec<f64> = (0..=n).map(|i| a + (b - a) * i as f64 / n as f64).collect();
        let found: Vec<Section> = match before.take() {
            Some((at, halfway)) if at.len() + halfway.len() == n + 1 => {
                let mut all = Vec::with_capacity(n + 1);
                for (s, h) in at.iter().zip(&halfway) {
                    all.extend([*s, *h]);
                }
                all.extend(at.last());
                all
            }
            _ => {
                let mut all = Vec::with_capacity(n + 1);
                let mut guess = from;
                for &t in &params {
                    let s = roll.section_at(roll.place_in(link, t), guess)?;
                    guess = Some(s.guess());
                    all.push(s);
                }
                all
            }
        };
        let mut secs = found.clone();
        let mid = found[n / 2];
        // A ball's end section at a junction or a vertex where the faces either side meet, and
        // the chain runs on, tangent only to within the tolerance (an outline whose line and arc
        // are given to six figures) is the ball on the faces beyond, square to the link beyond:
        // a step of the angle between them times the ball's reach, which no sampling closes. The
        // segment ends instead on the ball on its own faces, square to its own link, which stands
        // off the section it shares with the next by as much, within the tolerance. Made again
        // with its ends as limits, every end that differs so is taken ([`Roll::limits`]).
        // (A segment whose contact rides a rim ends where the contact comes onto the rim or leaves
        // it, on the section found there: its limit on the face's surface run on is the ball that
        // does not ride.)
        let riding = [0, 1].map(|k| roll.rides(k, mid.face[k], &mid));
        if roll.limits && roll.shape.ball() && roll.ring.is_none() && riding == [false; 2] {
            roll.limits(link, (a, b), mid.face, &mut secs)?;
        } else if roll.shape.ball() && roll.ring.is_none() {
            for idx in [0, n] {
                if secs[idx].face == mid.face {
                    continue;
                }
                let t = params[idx];
                let own = match roll.stretch_of(t) {
                    Some(_) => roll.place_in(link, t),
                    None => {
                        let (i, d) = roll.on(link, t);
                        Place::On(i, d)
                    }
                };
                if let Ok(s) = roll.settled_on(own, secs[idx].guess(), Some(mid.face)) {
                    secs[idx] = s;
                }
            }
        }
        // Across, the section's control points from contact 0 to contact 1, homogeneous, and an
        // arc's middle weight: a bevel's two points have none.
        let across = secs[0].rows()?.len();
        let mut rows: Vec<Vec<Vec3>> = vec![Vec::with_capacity(n + 1); across + 1];
        for s in &secs {
            let r = s.rows()?;
            if r.len() != across {
                return unsupported("whose sections change form");
            }
            for (j, &(p, w)) in r.iter().enumerate() {
                rows[j].push(p * w);
            }
            rows[across].push(Vec3::new(r[across / 2].1, 0.0, 0.0));
        }
        if across == 2 {
            rows.pop();
        }
        let free: Vec<BSpline> = rows
            .iter()
            .map(|r| BSpline::interpolate_at(r, &params))
            .collect::<Result<_>>()?;
        // A ball's rows' derivatives at either end: the interpolant's own, moved the least that
        // leaves the face tangent there to the ball it ends on ([`tangent_rows`]), and held in
        // place of the section next to the end, which the fit is then measured at as well.
        let mut slopes: [Option<Vec<Vec3>>; 2] = [None, None];
        // The slopes that leave the face tangent to the end's ball rest on a ball of one radius,
        // whose centre moves square to its arc's plane ([`tangent_rows`]).
        if roll.shape.steady_ball() && across == 3 {
            for (k, i) in [0, n].into_iter().enumerate() {
                let own: Vec<Vec3> = free.iter().map(|c| c.eval_ders(params[i], 1)[1]).collect();
                if !dies_at[k] {
                    slopes[k] = tangent_rows(&secs[i], &own).map(|d| d.to_vec());
                }
            }
        }
        let held = slopes != [None, None];
        let splines: Vec<BSpline> = if held {
            rows.iter()
                .enumerate()
                .map(|(j, r)| {
                    BSpline::interpolate_ends_held(
                        r,
                        &params,
                        [0, 1].map(|k| slopes[k].as_ref().map(|d| d[j])),
                    )
                })
                .collect::<Result<_>>()?
        } else {
            free
        };
        let knots = splines[0].knots().to_vec();
        let count = splines[0].control_points().len();
        let mut ctrl = Vec::with_capacity(across * count);
        let mut weights = Vec::with_capacity(across * count);
        for i in 0..count {
            if across == 2 {
                ctrl.extend([
                    splines[0].control_points()[i],
                    splines[1].control_points()[i],
                ]);
                continue;
            }
            let w = splines[3].control_points()[i].x;
            if w <= 0.0 {
                return unsupported("whose sections turn too fast to fit");
            }
            ctrl.extend([
                splines[0].control_points()[i],
                splines[1].control_points()[i] / w,
                splines[2].control_points()[i],
            ]);
            weights.extend([1.0, w, 1.0]);
        }
        let mut v_knots = vec![0.0; across];
        v_knots.extend(vec![1.0; across]);
        let surface = NurbsSurface::new(
            (3, across - 1),
            (knots, v_knots),
            (count, across),
            ctrl,
            (across == 3).then_some(weights),
        )?;
        let mut worst = 0.0f64;
        for (k, i) in [(0, 1), (1, n - 1)] {
            if slopes[k].is_some() {
                for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    worst = worst.max(surface.eval(params[i], v).dist(secs[i].at(v)?));
                }
            }
        }
        let mut halfway = Vec::with_capacity(n);
        for (i, near) in secs[..n].iter().enumerate() {
            let t = a + (b - a) * (i as f64 + 0.5) / n as f64;
            let s = roll.section_at(roll.place_in(link, t), Some(near.guess()))?;
            halfway.push(s);
            if s.face != mid.face {
                if roll.shape.ball()
                    && roll.slides.iter().any(|sl| {
                        let k = sl.k;
                        [s.face[k], mid.face[k]] == [sl.onto, sl.own]
                            || [s.face[k], mid.face[k]] == [sl.own, sl.onto]
                    })
                {
                    roll.missed
                        .set(Some([t, 0.5 * (a + b)].map(|u| roll.raw_of(roll.place(u)))));
                }
                return unsupported("whose contact changes face inside a segment");
            }
            for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let (p, q) = (surface.eval(t, v), s.at(v)?);
                // Near an end where the blend dies out its faces close on each other, and a
                // section's contacts lie there only as surely as the faces lie on their true
                // surfaces over the sine of the angle between them: the sections slide along the
                // faces and the chain by many times that. The fit must hold the ball's shape, its
                // points the radius from the centre; along the chain, where a point slid so is
                // still on the blend, only the tolerance.
                let miss = if dies_out {
                    let (_, along, _) = roll.frame(roll.place_in(link, t))?;
                    let slide = (p - q).dot(along).abs();
                    let off = (p.dist(s.centre) - s.radius.unwrap_or(roll.radius)).abs();
                    if slide > tol::LINEAR { slide } else { off }
                } else {
                    p.dist(q)
                };
                worst = worst.max(miss);
            }
            for (k, v) in [(0, 0.0), (1, 1.0)] {
                let p = surface.eval(t, v);
                worst = worst.max(roll.foot_on(s.face[k], p).0.dist(p));
            }
            if roll.folds(roll.place_in(link, t), &s)? {
                return folds_back(roll.shape.ball());
            }
        }
        // Where the ball slides between fitted faces, a small error in a
        // short contact curve can still leave a crease. Its normal must
        // follow the ball's radius at the samples and between them. Express
        // the angular miss as a gap over the resolved length.
        if worst <= FIT * tol::LINEAR
            && roll.shape.steady_ball()
            && !roll.slides.is_empty()
            && mid
                .face
                .iter()
                .any(|&f| matches!(roll.surface(f), Surface::Nurbs(_)))
        {
            let samples = params.iter().copied().zip(&secs).skip(1).take(n - 1);
            let between = params.windows(2).map(|w| 0.5 * (w[0] + w[1])).zip(&halfway);
            for (t, sec) in samples.chain(between) {
                for (k, v) in [(0, 0.0), (1, 1.0)] {
                    let (_, du, dv) = surface.d1(t, v);
                    let radial = (sec.contact[k] - sec.centre).unit_or_zero();
                    let crease = du.cross(dv).unit_or_zero().cross(radial).norm();
                    worst = worst.max(FIT * tol::RESOLVED * crease);
                }
            }
        }
        from = Some(secs[0].guess());
        let moved = secs[0].centre != found[0].centre || secs[0].face != found[0].face;
        before = (!moved).then_some((found, halfway));
        for (&t, s) in params.iter().zip(&secs) {
            if roll.folds(roll.place_in(link, t), s)? {
                return folds_back(roll.shape.ball());
            }
        }
        let segment = |splines: Vec<BSpline>, surface: NurbsSurface| {
            let mut it = splines.into_iter();
            let c0 = it.next().expect("a spline per row");
            let c1 = it.nth(across - 2).expect("a spline per row");
            Segment {
                a,
                b,
                link,
                face: mid.face,
                form: Form::Fitted {
                    surface: Box::new(surface),
                    contact: Box::new([c0, c1]),
                },
                pieces: Vec::new(),
            }
        };
        if worst <= FIT * tol::LINEAR {
            return Ok(Some(segment(splines, surface)));
        }
        if n == LOCAL_STEPS && mode == Fit::Local {
            return Ok(None);
        }
        if n == LOCAL_STEPS
            && mode == Fit::Whole
            && dies_out
            && roll.shape.steady_ball()
            && mid
                .face
                .iter()
                .all(|&f| matches!(roll.surface(f), Surface::Nurbs(_)))
        {
            match fit_halves(roll, a, b) {
                Ok(Some(whole)) => return Ok(Some(whole)),
                Err(Error::Canceled) => return Err(Error::Canceled),
                _ => {}
            }
        }
        // Where the blend's face is the pipe about a known spine, fitted from its exact form, this
        // fit only places its edges, the contact curves, which need the tolerance alone.
        if roll.exact.is_some() && worst <= tol::LINEAR && best.as_ref().is_none_or(|b| worst < b.0)
        {
            best = Some((worst, segment(splines, surface)));
        }
        if mode == Fit::Whole
            && n >= 64
            && let Some(prev) = last
        {
            let fall = (prev / worst).clamp(1.0, 16.0);
            let left = (SAMPLES.len() - 1 - step) as i32;
            if worst / fall.powi(left) > FIT * tol::LINEAR {
                return Ok(None);
            }
        }
        last = Some(worst);
    }
    Ok(best.map(|(_, s)| s))
}

/// Fitted segments that follow one another along one span, each cut from the next only where the
/// sections lose their smoothness at a knot ([`Roll::face_knots`], [`Roll::edge_knots`]), as one
/// segment: its surface and contact curves each the pieces' own, run on one after another, their
/// knot vectors joined with the degree's multiplicity where they meet, so the face is exactly the
/// pieces' and smooth only as far as they are there. Each piece fits through the section where two
/// meet, found afresh for each, so their rows there agree only as nearly as the section's search
/// settles: the joined face's row is midway between the two. None where the pieces do not touch
/// the same faces, or those rows differ by more than half the fit's tolerance.
fn joined_pieces(roll: &Roll, pieces: &[&Segment]) -> Option<Segment> {
    let first = pieces.first()?;
    if pieces.len() < 2 {
        return None;
    }
    let mut surfaces = Vec::with_capacity(pieces.len());
    let mut contacts: [Vec<&BSpline>; 2] = [Vec::new(), Vec::new()];
    for sg in pieces {
        let Form::Fitted { surface, contact } = &sg.form else {
            return None;
        };
        if sg.face != first.face {
            return None;
        }
        surfaces.push(surface.as_ref());
        contacts[0].push(&contact[0]);
        contacts[1].push(&contact[1]);
    }
    let near = JOIN * FIT * tol::LINEAR;
    let surface = joined_surface(&surfaces, near)?;
    let contact = [
        joined_curve(&contacts[0], near)?,
        joined_curve(&contacts[1], near)?,
    ];
    let (a, b) = (first.a, pieces.last()?.b);
    Some(Segment {
        a,
        b,
        link: roll.link_at(0.5 * (a + b)),
        face: first.face,
        form: Form::Fitted {
            surface: Box::new(surface),
            contact: Box::new(contact),
        },
        // Each piece's own pieces where it was joined from some already.
        pieces: pieces
            .iter()
            .flat_map(|sg| {
                if sg.pieces.is_empty() {
                    vec![(sg.a, sg.b, sg.contact()[0].control_points().len())]
                } else {
                    sg.pieces.clone()
                }
            })
            .collect(),
    })
}

/// The derivatives of a ball's section's rows along the blend nearest `slopes`, an interpolant's
/// at the section, that leave the blend's face tangent to the ball there all the way across.
///
/// The rows are the arc's homogeneous control points `a₀ = P₀`, `a₁ = w·M`, `a₂ = P₁` and its
/// middle weight `w`, and with `C` the ball's centre and `r` its radius every point of the arc
/// `A(v)/W(v)` lies on the ball: `|A − C·W|² = r²·W²`. The ball touches its faces, or rides a
/// rim's edge, so its centre moves square to each contact's line to it and so to the arc's plane,
/// and the face is tangent to the ball along the arc: along the blend that identity holds to first
/// order with `C` held, `(A − C·W)·(A′ − C·W′) = r²·W·W′`. Both sides are polynomials of degree 4
/// in `v`, so their five Bernstein coefficients agree: five linear conditions on the rows'
/// derivatives, which the true ones meet. The interpolant's meet them only as nearly as it fits,
/// and where one piece of a face ends and the next begins each misses in its own way: the face's
/// normal turns there, by little, but a ball rolled over the face later steps by its radius times
/// that turn. The derivatives returned are the least-squares nearest that meet the conditions.
/// None where the conditions do not determine one.
fn tangent_rows(s: &Section, slopes: &[Vec3]) -> Option<[Vec3; 4]> {
    let r = s.radius?;
    let &[d0, d1, d2, dw] = slopes else {
        return None;
    };
    let (m, w) = s.arc(r).ok()?;
    let c = s.centre;
    let e = [s.contact[0] - c, (m - c) * w, s.contact[1] - c];
    // The unknowns: the three points' derivatives about the centre, and `r·w′`.
    let at = ([d0, d1 - c * dw.x, d2], r * dw.x);
    let z = Vec3::ZERO;
    let rows: [([Vec3; 3], f64); 5] = [
        ([e[0], z, z], 0.0),
        ([e[1], e[0], z], -r),
        ([e[2], e[1] * 4.0, e[0]], -4.0 * w * r),
        ([z, e[2], e[1]], -r),
        ([z, z, e[2]], 0.0),
    ];
    let dot = |a: &([Vec3; 3], f64), b: &([Vec3; 3], f64)| {
        a.0[0].dot(b.0[0]) + a.0[1].dot(b.0[1]) + a.0[2].dot(b.0[2]) + a.1 * b.1
    };
    let mut gram = Vec::with_capacity(25);
    let mut miss = Vec::with_capacity(5);
    for a in &rows {
        gram.extend(rows.iter().map(|b| dot(a, b)));
        miss.push(dot(a, &at));
    }
    let l = crate::numeric::solve_dense(gram, miss, 5, 1).ok()?;
    let (mut y, mut rho) = at;
    for (a, &l) in rows.iter().zip(&l) {
        for (yk, ak) in y.iter_mut().zip(a.0) {
            *yk -= ak * l;
        }
        rho -= a.1 * l;
    }
    let left = rows
        .iter()
        .map(|a| dot(a, &(y, rho)).abs())
        .fold(0.0, f64::max);
    let size = rows.iter().map(|a| dot(a, &at).abs()).fold(0.0, f64::max);
    if !left.is_finite() || left > 1e-6 * size && left > 1e-12 * r * r {
        return None;
    }
    // An interpolant through sections of one smooth blend misses the conditions by little. One
    // that misses them by much runs through sections that are no such family, as where a contact
    // changes face between two of them, which the fit finds for itself and refuses: a slope that
    // would move by more than a thousandth of itself is left as the interpolant has it.
    let moved = (0..3)
        .map(|k| (y[k] - at.0[k]).dot(y[k] - at.0[k]))
        .sum::<f64>()
        + (rho - at.1) * (rho - at.1);
    let whole = at.0.iter().map(|d| d.dot(*d)).sum::<f64>() + at.1 * at.1;
    if moved > 1e-6 * whole {
        return None;
    }
    let dw = rho / r;
    Some([y[0], y[1] + c * dw, y[2], Vec3::new(dw, 0.0, 0.0)])
}

/// The curve through `points` at `params`, piece by piece as a segment's [`Segment::even_steps`]
/// are, each piece interpolated at its own and the pieces joined ([`joined_curve`]): a curve with
/// the knots of the segment's own contact curves.
fn interpolated_pieces(points: &[Vec<Point3>], params: &[Vec<f64>]) -> Result<BSpline> {
    let curves: Vec<BSpline> = points
        .iter()
        .zip(params)
        .map(|(p, t)| BSpline::interpolate_at(p, t))
        .collect::<Result<_>>()?;
    if curves.len() == 1 {
        return Ok(curves.into_iter().next().expect("one curve"));
    }
    let refs: Vec<&BSpline> = curves.iter().collect();
    joined_curve(&refs, tol::LINEAR).map_or_else(
        || unsupported("made as a solid of pieces that do not join"),
        Ok,
    )
}

/// Clamped knot vectors of degree `p`, each ending where the next starts, as one: each inner
/// meeting kept `p` times.
fn joined_knots(knots: &[&[f64]], p: usize) -> Option<Vec<f64>> {
    let mut out: Vec<f64> = Vec::new();
    for (j, k) in knots.iter().enumerate() {
        let n = k.len();
        if n < 2 * (p + 1) {
            return None;
        }
        if j == 0 {
            out.extend_from_slice(&k[..n - 1]);
        } else {
            if (k[0] - out[out.len() - 1]).abs() > 1e-12 * (1.0 + k[0].abs()) {
                return None;
            }
            let last = j + 1 == knots.len();
            out.extend_from_slice(&k[p + 1..if last { n } else { n - 1 }]);
        }
    }
    Some(out)
}

/// Cubic curves, each ending where the next starts to within `near`, as one ([`joined_knots`]),
/// through the point midway between the two ends where they meet, each keeping its slope there.
fn joined_curve(curves: &[&BSpline], near: f64) -> Option<BSpline> {
    let p = curves[0].degree();
    if curves.iter().any(|c| c.degree() != p || c.is_periodic()) {
        return None;
    }
    let knots: Vec<&[f64]> = curves.iter().map(|c| c.knots()).collect();
    let knots = joined_knots(&knots, p)?;
    let mut ctrl: Vec<Vec3> = curves[0].control_points().to_vec();
    for c in &curves[1..] {
        let pts = c.control_points();
        let n = ctrl.len();
        let last = ctrl[n - 1];
        if last.dist(pts[0]) > near {
            return None;
        }
        // The point next to the one where they meet goes with it, as a surface's row does
        // ([`joined_surface`]), so the curve stays the joined surface's own edge.
        let mid = (last + pts[0]) * 0.5;
        if n >= 2 {
            ctrl[n - 2] += mid - last;
        }
        ctrl[n - 1] = mid;
        ctrl.extend_from_slice(&pts[1..]);
        if pts.len() > 2 {
            ctrl[n] += mid - pts[0];
        }
    }
    BSpline::new(p, knots, ctrl).ok()
}

/// Surfaces fitted along `u`, each starting where the one before ends to within `near` and alike
/// across, as one ([`joined_knots`]), its row where two meet midway between theirs.
fn joined_surface(surfaces: &[&NurbsSurface], near: f64) -> Option<NurbsSurface> {
    let s0 = surfaces[0];
    let (pu, pv) = s0.degrees();
    let across = s0.counts().1;
    let vk = s0.knots().1.to_vec();
    if surfaces.iter().any(|s| {
        s.degrees() != (pu, pv)
            || s.counts().1 != across
            || s.knots().1 != vk.as_slice()
            || s.weights().is_some() != s0.weights().is_some()
            || s.u_period().is_some()
    }) {
        return None;
    }
    let knots: Vec<&[f64]> = surfaces.iter().map(|s| s.knots().0).collect();
    let knots = joined_knots(&knots, pu)?;
    let mut ctrl: Vec<Vec3> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    for (j, s) in surfaces.iter().enumerate() {
        let pts = s.control_points();
        let w = s.weights();
        let skip = if j == 0 { 0 } else { across };
        if j > 0 {
            // The row where they meet: the one before's last, which this one's first must match,
            // and the joined surface's is midway between the two.
            let n = ctrl.len();
            let width = pts[0].dist(pts[across - 1]).max(near);
            for k in 0..across {
                if ctrl[n - across + k].dist(pts[k]) > near {
                    return None;
                }
                // A weight moves its row's points by no more than its change times the row's
                // width: the two rows' weights agree as nearly as their points do.
                if let Some(w) = w
                    && (weights[n - across + k] - w[k]).abs() * width > near
                {
                    return None;
                }
            }
            // Each piece's row next to the one where they meet goes with it, so the piece keeps
            // its slope there, tangent to the ball it ends on ([`tangent_rows`]).
            let from = ctrl.len();
            ctrl.extend_from_slice(&pts[across..]);
            if let Some(w) = w {
                weights.extend_from_slice(&w[across..]);
            }
            let rows = pts.len() / across;
            for k in 0..across {
                let (i, before, after) = (n - across + k, n - 2 * across + k, from + k);
                let (was, mid) = (ctrl[i], (ctrl[i] + pts[k]) * 0.5);
                if n >= 2 * across {
                    ctrl[before] += mid - was;
                }
                if rows > 2 {
                    ctrl[after] += mid - pts[k];
                }
                ctrl[i] = mid;
                if let Some(w) = w {
                    let mid = 0.5 * (weights[i] + w[k]);
                    if n >= 2 * across {
                        weights[before] += mid - weights[i];
                    }
                    if rows > 2 {
                        weights[after] += mid - w[k];
                    }
                    weights[i] = mid;
                }
            }
            continue;
        }
        ctrl.extend_from_slice(&pts[skip..]);
        if let Some(w) = w {
            weights.extend_from_slice(&w[skip..]);
        }
    }
    let count = ctrl.len() / across;
    NurbsSurface::new(
        (pu, pv),
        (knots, vk),
        (count, across),
        ctrl,
        s0.weights().is_some().then_some(weights),
    )
    .ok()
}

/// An end's trim: `s*` against `v`, and the fitted curve of the points where it meets the plane.
struct Trim {
    /// `(v, s*)` samples, `v` increasing from 0 to 1.
    samples: Vec<(f64, f64)>,
    /// The curve, whose parameter runs from 0 to 1 as `v` does, spaced as `grade` says.
    curve: BSpline,
    grade: Grade,
}

/// How a trim curve's parameter `t` spaces the section's `v`, both from 0 to 1: evenly, or closing
/// up towards each end where the section's point only touches the end face ([`Roll::touch_at`]).
/// There `s*` goes as the square root of `v`'s distance from that end, which no polynomial in `v`
/// follows; in `t`, that distance growing as the square of `t`'s, it is smooth, and so is the trim
/// curve.
///
/// Where the point crosses the end face twice close by at one end instead ([`Roll::near_touch`]),
/// `s*` goes as the square root of `v`'s distance from where, a little past that end, it would
/// only touch, and the second field is how far past it lies in `t`, `c`: `v` then grows from
/// that end as `t·(t + 2c)/(1 + 2c)`, which makes the distance from the touch `(t + c)²/(1 + 2c)`.
/// It is 0 where the point only touches.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Grade([bool; 2], f64);

impl Grade {
    /// The section's `v` at the curve's parameter `t`.
    fn v(self, t: f64) -> f64 {
        let c = self.1;
        match self.0 {
            [false, false] => t,
            [true, false] => t * (t + 2.0 * c) / (1.0 + 2.0 * c),
            [false, true] => t * (2.0 + 2.0 * c - t) / (1.0 + 2.0 * c),
            [true, true] => t * t * (3.0 - 2.0 * t),
        }
    }

    /// The curve's parameter at the section's `v`, the inverse of [`Grade::v`].
    fn t(self, v: f64) -> f64 {
        let v = v.clamp(0.0, 1.0);
        let c = self.1;
        match self.0 {
            [false, false] => v,
            [true, false] => (c * c + v * (1.0 + 2.0 * c)).sqrt() - c,
            [false, true] => 1.0 - ((c * c + (1.0 - v) * (1.0 + 2.0 * c)).sqrt() - c),
            [true, true] => 0.5 - ((1.0 - 2.0 * v).asin() / 3.0).sin(),
        }
    }
}

impl Trim {
    /// The point of the trim at the section's `v`.
    fn at(&self, v: f64) -> Point3 {
        self.curve.eval(self.grade.t(v))
    }

    /// `s*` at `v`, read off the samples.
    fn s_at(&self, v: f64) -> f64 {
        let k = self
            .samples
            .windows(2)
            .position(|w| v <= w[1].0)
            .unwrap_or(self.samples.len() - 2);
        let ((v0, s0), (v1, s1)) = (self.samples[k], self.samples[k + 1]);
        s0 + (s1 - s0) * (v - v0) / (v1 - v0)
    }
}

/// Where the rolled ball's surface meets `cyl` over raw `s` in `span`, from the roll's own
/// sections: each branch a curve through the point across each section that lies on the cylinder,
/// fitted to [`FIT`] of the linear tolerance over how far round the cylinder its points lie
/// ([`fit_round_the_cylinder`]). A branch ends where its point comes to a contact,
/// where that contact crosses the cylinder or only touches it. A round made earlier beside a face
/// the ball rolls on stands tangent to that face along a line, and the ball's contact touches the
/// round there at one point, where the face, the round and the rolled surface share one tangent
/// plane: no trace across a fitted surface comes to that point but to its fit, while the branch
/// starts there exactly, at the least of the gap between the contact and the cylinder, a root of
/// the gap's rate along the chain. A branch is also split where its point comes to a contact and
/// leaves it again, and where the chain's links meet: the crossing turns there by an angle or a
/// step in curvature, which one cubic does not follow. Refused where a section crosses the
/// cylinder more than once.
fn meets_cylinder(
    ctx: &Ctx,
    roll: &Roll,
    (lo, hi): (f64, f64),
    cyl: &crate::geom::Cylinder,
) -> Result<Vec<tool::Crease>> {
    let (o, z, r) = (cyl.frame.origin, cyl.frame.z, cyl.radius);
    let gap = |p: Point3| {
        let d = p - o;
        (d - z * d.dot(z)).norm() - r
    };
    // How far round the cylinder a point lies from its frame's `x`.
    let angle = |p: Point3| {
        let d = p - o;
        d.dot(cyl.frame.y).atan2(d.dot(cyl.frame.x))
    };
    let guess = std::cell::Cell::new(None);
    let section = |s: f64| -> Result<Section> {
        let sec = roll.section(s, guess.get())?;
        guess.set(Some(sec.guess()));
        Ok(sec)
    };
    // The `v` across a section at which it lies on the cylinder.
    let across = |sec: &Section| -> Result<Option<f64>> {
        const STEPS: usize = 32;
        let g = |v: f64| -> Result<f64> { Ok(gap(sec.at(v)?)) };
        let mut found = None;
        let mut prev = (0.0, g(0.0)?);
        for k in 1..=STEPS {
            let v = k as f64 / STEPS as f64;
            let gv = g(v)?;
            if prev.1 != 0.0 && gv != 0.0 && prev.1.signum() != gv.signum() {
                if found.is_some() {
                    return unsupported("whose section crosses a round made earlier twice");
                }
                found = Some(bracketed_root(prev.0, v, prev.1, gv, g)?);
            }
            prev = (v, gv);
        }
        Ok(found)
    };
    // The gap's rate along the chain, by central differences a millionth of the span apart.
    let h = 1e-6 * (hi - lo).abs().max(1.0);
    // Where a contact touches the cylinder between `a` and `b`, if one does: the least of its gap
    // to it, a root of the gap's rate, where that gap is nil.
    let touch = |a: f64, b: f64| -> Result<Option<f64>> {
        for k in 0..2 {
            let g = |s: f64| -> Result<f64> { Ok(gap(section(s)?.contact[k])) };
            let rate = |s: f64| -> Result<f64> { Ok((g(s + h)? - g(s - h)?) / (2.0 * h)) };
            let (ra, rb) = (rate(a)?, rate(b)?);
            if ra == 0.0 || rb == 0.0 || ra.signum() == rb.signum() {
                continue;
            }
            let s = bracketed_root(a, b, ra, rb, rate)?;
            if g(s)?.abs() <= SETTLED {
                return Ok(Some(s));
            }
        }
        Ok(None)
    };
    // Where a branch between `a`, whose section crosses the cylinder, and `b`, whose does not,
    // comes to a contact: where a contact crosses the cylinder, or else where one touches it.
    let end = |a: f64, b: f64| -> Result<f64> {
        for k in 0..2 {
            let g = |s: f64| -> Result<f64> { Ok(gap(section(s)?.contact[k])) };
            let (ga, gb) = (g(a)?, g(b)?);
            if ga != 0.0 && gb != 0.0 && ga.signum() != gb.signum() {
                return bracketed_root(a, b, ga, gb, g);
            }
        }
        match touch(a, b)? {
            Some(s) => Ok(s),
            None => unsupported("whose crossing with a round made earlier ends off its contacts"),
        }
    };
    // Where the chain's links meet and where it ends, past which it runs on by another law.
    let breaks: Vec<f64> = roll
        .links
        .iter()
        .map(|l| l.s0)
        .chain([roll.total])
        .collect();
    let mut out = Vec::new();
    // Refining the search for contacts need not change the stretch that
    // failed. Its fit already tried every resolution, independently of n.
    let mut failed = None;
    for &n in &SAMPLES {
        ctx.poll()?;
        // The branches over `n` steps: each the steps whose sections cross, and how it ends.
        let ss: Vec<f64> = (0..=n)
            .map(|i| lo + (hi - lo) * i as f64 / n as f64)
            .collect();
        let mut vs = Vec::with_capacity(n + 1);
        for &s in &ss {
            vs.push(across(&section(s)?)?);
        }
        let mut branches: Vec<(f64, f64)> = Vec::new();
        let mut i = 0;
        while i <= n {
            if vs[i].is_none() {
                i += 1;
                continue;
            }
            let first = i;
            while i < n && vs[i + 1].is_some() {
                i += 1;
            }
            let s0 = match first {
                0 => lo,
                _ => end(ss[first], ss[first - 1])?,
            };
            let s1 = match i {
                _ if i == n => hi,
                _ => end(ss[i], ss[i + 1])?,
            };
            // Within the branch, where its point comes to a contact and leaves it again: the
            // contact touches the cylinder there, and two arcs of the crossing meet at an angle.
            let mut at = s0;
            for j in first + 1..i {
                let off = |j: usize| vs[j].map_or(f64::INFINITY, |v| v.min(1.0 - v));
                if off(j) <= off(j - 1)
                    && off(j) <= off(j + 1)
                    && let Some(t) = touch(ss[j - 1], ss[j + 1])?
                {
                    branches.push((at, t));
                    at = t;
                }
            }
            branches.push((at, s1));
            i += 1;
        }
        // Each branch's points at even steps of `s`, its ends on the contacts where it has them.
        let point = |s: f64| -> Result<Point3> {
            let sec = section(s)?;
            match across(&sec)? {
                Some(v) => sec.at(v),
                None => {
                    let k = usize::from(gap(sec.contact[1]).abs() < gap(sec.contact[0]).abs());
                    Ok(sec.contact[k])
                }
            }
        };
        // Each branch split where the chain's links meet and at its ends, into stretches that
        // run on from each other along one tangent: across such a break the sections' path
        // turns by a step in curvature.
        out.clear();
        let mut fits = true;
        'branches: for &(a, b) in &branches {
            let mut cuts: Vec<f64> = vec![a];
            cuts.extend(breaks.iter().copied().filter(|&x| x > a && x < b));
            cuts.push(b);
            let mut crease = Vec::with_capacity(cuts.len() - 1);
            for w in cuts.windows(2) {
                let stretch = (w[0].to_bits(), w[1].to_bits());
                if failed == Some(stretch) {
                    fits = false;
                    break 'branches;
                }
                match fit_round_the_cylinder(ctx, w[0], w[1], &point, &angle)? {
                    Some(curve) => crease.push(curve),
                    None => {
                        failed = Some(stretch);
                        fits = false;
                        break 'branches;
                    }
                }
            }
            out.push(crease);
        }
        if fits {
            return Ok(out);
        }
    }
    unsupported("whose crossing with a round made earlier does not fit within the tolerance")
}

/// A curve on a cylinder from the point `point(s0)` to `point(s1)`, through `point(s)` between,
/// fitted to [`FIT`] of the linear tolerance over how far round the cylinder its points lie,
/// `angle`, not over `s`: where the crossing of a ball rolled along a chain with a cylinder comes
/// near where a section only grazes the cylinder, the crossing runs fast along `s` and the
/// fit over `s` takes thousands of sections, while round the cylinder it runs evenly. Each node is
/// the `s` whose point lies at the node's angle, a root bracketed by the nodes found already.
/// None where it does not fit with as many nodes as [`SAMPLES`] allows, or where the angle does
/// not run one way between the ends.
fn fit_round_the_cylinder(
    ctx: &Ctx,
    s0: f64,
    s1: f64,
    point: &impl Fn(f64) -> Result<Point3>,
    angle: &impl Fn(Point3) -> f64,
) -> Result<Option<BSpline>> {
    let (p0, p1) = (point(s0)?, point(s1)?);
    let a0 = angle(p0);
    // The angle of a point turned to run on from `a0`, without a jump at a half turn.
    let turned = |p: Point3| {
        let d = angle(p) - a0;
        d - std::f64::consts::TAU * (d / std::f64::consts::TAU).round()
    };
    let span = turned(p1);
    if span == 0.0 {
        return Ok(None);
    }
    // Each node found: its share `u` of the way round from `p0` to `p1`, its `s`, and its point.
    let mut known: Vec<(f64, f64, Point3)> = vec![(0.0, s0, p0), (1.0, s1, p1)];
    let at = |known: &[(f64, f64, Point3)], u: f64| -> Result<Option<(f64, f64, Point3)>> {
        let k = known.partition_point(|x| x.0 < u);
        if k < known.len() && known[k].0 == u {
            return Ok(Some(known[k]));
        }
        let (lo, hi) = (known[k - 1], known[k]);
        let g = |s: f64| -> Result<f64> { Ok(turned(point(s)?) / span - u) };
        let (glo, ghi) = (lo.0 - u, hi.0 - u);
        if glo >= 0.0 || ghi <= 0.0 {
            return Ok(None);
        }
        let s = bracketed_root(lo.1, hi.1, glo, ghi, g)?;
        Ok(Some((u, s, point(s)?)))
    };
    for &m in &SAMPLES {
        ctx.poll()?;
        let mut nodes = Vec::with_capacity(m + 1);
        for j in 0..=m {
            let u = j as f64 / m as f64;
            let Some(x) = at(&known, u)? else {
                return Ok(None);
            };
            nodes.push(x);
        }
        for x in &nodes {
            let k = known.partition_point(|y| y.0 < x.0);
            if known.get(k).is_none_or(|y| y.0 != x.0) {
                known.insert(k, *x);
            }
        }
        let params: Vec<f64> = nodes.iter().map(|x| x.0).collect();
        let pts: Vec<Point3> = nodes.iter().map(|x| x.2).collect();
        let curve = BSpline::interpolate_at(&pts, &params)?;
        let mut worst = 0.0f64;
        for w in nodes.windows(2) {
            let u = 0.5 * (w[0].0 + w[1].0);
            let Some(x) = at(&known, u)? else {
                return Ok(None);
            };
            let k = known.partition_point(|y| y.0 < u);
            known.insert(k, x);
            worst = worst.max(curve.eval(u).dist(x.2));
        }
        if worst <= FIT * tol::LINEAR {
            return Ok(Some(curve));
        }
    }
    Ok(None)
}

/// End `e`'s trim, fitted at each count in turn. Where it fits at none, and the section's point
/// crosses the end face twice close by at one end of it ([`Roll::near_touch`]), it is fitted again
/// closing up towards that end as [`Grade`] says.
fn fit_trim(ctx: &Ctx, roll: &Roll, e: &End, from: f64) -> Result<Trim> {
    let grade = |touch: [Option<f64>; 2]| Grade(touch.map(|t| t.is_some()), 0.0);
    let mut touch = [None; 2];
    let mut ends = (from, from);
    for (i, &n) in SAMPLES.iter().enumerate() {
        let mut samples = trim_samples(ctx, roll, e, from, touch, grade(touch), n)?;
        // The first count's ends tell where the section's point only touches the end face; a
        // nearly tangent end face is trimmed through the side's crossing instead.
        if i == 0 && e.tangent.is_none() {
            ends = (samples[0].1, samples[n].1);
            touch = [roll.touch_at(e, 0, ends.0)?, roll.touch_at(e, 1, ends.1)?];
            if touch != [None; 2] {
                samples = trim_samples(ctx, roll, e, from, touch, grade(touch), n)?;
            }
        }
        if let Some(trim) = fitted_trim(ctx, roll, e, samples, grade(touch))? {
            return Ok(trim);
        }
    }
    if e.tangent.is_none() && touch == [None; 2] {
        // An end the point does not cross close by may lead its search where no section
        // settles; that leaves the other end's near touch to stand.
        let near_touch = |k: usize, s: f64| match roll.near_touch(e, k, s) {
            Err(Error::Canceled) => Err(Error::Canceled),
            Err(_) => Ok(None),
            found => found,
        };
        let near = [near_touch(0, ends.0)?, near_touch(1, ends.1)?];
        if let [Some(c), None] | [None, Some(c)] = near {
            let grade = Grade(near.map(|c| c.is_some()), c);
            for &n in &SAMPLES {
                let samples = trim_samples(ctx, roll, e, from, touch, grade, n)?;
                if let Some(trim) = fitted_trim(ctx, roll, e, samples, grade)? {
                    return Ok(trim);
                }
            }
        }
    }
    unsupported("whose trim by its end face does not fit within the tolerance")
}

/// The curve through end `e`'s trim `samples`, spaced as `grade` says: `None` where it strays from
/// the trim midway between them by more than [`FIT`] of the tolerance.
fn fitted_trim(
    ctx: &Ctx,
    roll: &Roll,
    e: &End,
    samples: Vec<(f64, f64)>,
    grade: Grade,
) -> Result<Option<Trim>> {
    let n = samples.len() - 1;
    let pts = samples
        .iter()
        .map(|&(v, s)| roll.section(s, None)?.at(v))
        .collect::<Result<Vec<_>>>()?;
    let ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let curve = BSpline::interpolate_at(&pts, &ts)?;
    let mut worst = 0.0f64;
    for (i, &(_, near)) in samples[..n].iter().enumerate() {
        ctx.poll()?;
        let t = (i as f64 + 0.5) / n as f64;
        let v = grade.v(t);
        let s = roll.trim_at(e, v, near)?;
        let miss = if e.tangent.is_some() || grade != Grade::default() {
            roll.trim_miss(e, v, s, curve.eval(t))?
        } else {
            curve.eval(t).dist(roll.section(s, None)?.at(v)?)
        };
        worst = worst.max(miss);
    }
    Ok((worst <= FIT * tol::LINEAR).then_some(Trim {
        samples,
        curve,
        grade,
    }))
}

/// `n + 1` samples `(v, s*)` of end `e`'s trim, each sought from the last, the first from
/// `from`, spaced as `grade` says. Where `touch` holds the touch's `s*` at one end
/// ([`Roll::touch_at`]), that end takes it. Where both do, as a ball about the corner the two
/// contacts end at touches them, the ends stay on the roots sought there: on the touches, one lies
/// on the ball's seam, where the face has no single next edge.
fn trim_samples(
    ctx: &Ctx,
    roll: &Roll,
    e: &End,
    from: f64,
    touch: [Option<f64>; 2],
    grade: Grade,
    n: usize,
) -> Result<Vec<(f64, f64)>> {
    let mut samples = Vec::with_capacity(n + 1);
    let mut last = from;
    for i in 0..=n {
        ctx.poll()?;
        let v = grade.v(i as f64 / n as f64);
        let s = match (i, touch) {
            (0, [Some(s), None]) => s,
            (_, [None, Some(s)]) if i == n => s,
            _ => roll.trim_at(e, v, last)?,
        };
        last = s;
        samples.push((v, s));
    }
    Ok(samples)
}

/// The index among `ends` of the chain's start where `at_start`, else of its end: `None` where
/// the blend dies out there ([`Vanish`]).
fn end_index(ends: &[End], at_start: bool) -> Option<usize> {
    ends.iter().position(|e| (e.onward < 0.0) == at_start)
}

/// Where the blend ends at `v` across, at the chain's start where `at_start`, else at its end:
/// on that end's trim, or on the end itself where the blend dies out there.
fn end_s(roll: &Roll, ends: &[End], trims: &[Trim], at_start: bool, v: f64) -> f64 {
    match end_index(ends, at_start) {
        Some(ti) => trims[ti].s_at(v),
        None => vanish_s(roll, at_start),
    }
}

/// The least `s*` of the chain's start where `at_start`, else the greatest of its end.
fn end_lo(roll: &Roll, ends: &[End], at_start: bool) -> f64 {
    match end_index(ends, at_start) {
        Some(ti) if at_start => ends[ti].lo,
        Some(ti) => ends[ti].hi,
        None => vanish_s(roll, at_start),
    }
}

/// The raw parameter of the chain's start where `at_start`, else of its end.
fn vanish_s(roll: &Roll, at_start: bool) -> f64 {
    if at_start { 0.0 } else { roll.total }
}

/// Each end's trim, and its least and greatest `s*` set on the end.
fn trims_of(ctx: &Ctx, roll: &Roll, ends: &mut [End]) -> Result<Vec<Trim>> {
    let mut trims = Vec::with_capacity(ends.len());
    for e in ends.iter_mut() {
        let from = if e.onward < 0.0 { 0.0 } else { roll.total };
        if let Some((side, _)) = e.tangent {
            let touch = roll.touching(e, side)?;
            e.tangent = Some((side, touch));
        }
        let t = fit_trim(ctx, roll, e, from)?;
        e.lo = t.samples.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        e.hi = t
            .samples
            .iter()
            .map(|x| x.1)
            .fold(f64::NEG_INFINITY, f64::max);
        trims.push(t);
    }
    Ok(trims)
}

/// Panels of the centres' path length over raw `p` to `q`, starting at length `l0`, from the
/// rates `f`: halved until each one's Chebyshev series settles. The length at `q`. `f` is told
/// at each panel's first point that the point before it, if any, was not its neighbour: the
/// points run from `q` down to `p`, so one panel's first lies a whole panel or more from the
/// last point of the panel before it.
///
/// A panel no wider than `narrow` is taken as it is where its series' tail times its width, the
/// most the length can be off by over it, is below 1e-13: across a width that small the rate is
/// known only to its rounding, which no halving brings a series' tail under.
#[allow(clippy::too_many_arguments)]
fn piece(
    link: usize,
    p: f64,
    q: f64,
    l0: f64,
    f: &mut dyn FnMut(usize, f64, bool) -> Result<f64>,
    depth: u32,
    narrow: f64,
    out: &mut Vec<Panel>,
) -> Result<f64> {
    let (m, h) = (0.5 * (p + q), 0.5 * (q - p));
    let rates = (0..NODES)
        .map(|j| {
            let x = (std::f64::consts::PI * (j as f64 + 0.5) / NODES as f64).cos();
            f(link, m + h * x, j == 0)
        })
        .collect::<Result<Vec<f64>>>()?;
    let (panel, tail) = Panel::new(link, p, q, l0, &rates);
    let slight = q - p <= narrow && tail * (q - p) <= 1e-13;
    if tail <= 1e-13 || (depth >= 12 && tail <= 1e-9) || slight {
        let l1 = panel.l1;
        out.push(panel);
        return Ok(l1);
    }
    if depth >= 12 {
        return unsupported("whose centres' path has no settled length");
    }
    let l = piece(link, p, m, l0, f, depth + 1, narrow, out)?;
    piece(link, m, q, l, f, depth + 1, narrow, out)
}

/// The stretch of raw chain parameters from cut `lo` to cut `hi` (`±∞` past an open chain's first
/// and last) through the tangent vertices `inside`, where the blend's parameter is the length of
/// the ball centres' path.
///
/// Why: sections square to the chain move along the centres' path at the rate [`Roll::speed`],
/// which jumps at a vertex where the chain's curvature does (a line into an arc) or where its
/// parameter's speed does (length on a line, angle on a circle). No cubic in the raw parameter
/// follows sections that kink so, and the fit stalls there. But the path is the curve of points at
/// the radius from both side surfaces, whatever the chain: across a vertex where neither contact
/// changes face (a crossing would be a cut) it is as smooth as those surfaces' offsets, and the
/// section arc, from the centre to its feet on the same surfaces, is as smooth a function of the
/// centre. In the path's length the sections are therefore smooth through the vertex, and the
/// cubic interpolating them at spacing `h` converges as `h⁴` there as anywhere (de Boor, A
/// Practical Guide to Splines, 1978, chapter IV): the vertex is not seen. Where a contact crosses
/// a junction between faces that meet tangentially, the path runs on tangent to itself but its
/// curvature jumps from one offset's to the other's, and the blend's surface with it: that is a
/// cut, as before.
///
/// The length is the integral of [`Roll::speed`], held per panel as a Chebyshev series (so the
/// blend's parameter is a smooth function of the raw one inside each panel, and the panels meet
/// to within a series' tail, below 1e-13 of the rate) and split at each vertex, where the rate
/// jumps. It is scaled so the blend's parameter agrees with the raw one at the stretch's ends, so
/// the cuts, their section arcs and the faces either side stay where they were; past an open side
/// it agrees at the chain's own end instead, and its panels run on past the raw `reach` of the
/// trims by twice the blend's margin there.
fn stretch(
    roll: &Roll,
    lo: f64,
    hi: f64,
    inside: &[f64],
    reach: (f64, f64),
    crossings: &[(f64, usize, usize)],
) -> Result<Stretch> {
    // Each section's Newton starts from its neighbour's centre, but a panel's first starts from the
    // chain: the point before it lies a panel or more away. Round a loop about an axis, the plane
    // square to the chain meets the centres' path twice, half a turn apart, and from a centre near
    // half a turn off Newton settles on the far meeting. Its rate is as smooth as the near one's,
    // so the panel's series settles all the same, on the wrong length, and the blend's parameter
    // kinks where that panel meets the next: a fit through it stalls at the second order.
    let mut guess = None;
    let mut f = |i: usize, s: f64, afresh: bool| -> Result<f64> {
        let at = roll.on(i, s);
        let sec = roll.section_at(Place::On(at.0, at.1), if afresh { None } else { guess })?;
        guess = Some(sec.guess());
        roll.speed(at, &sec)
    };
    // The raw intervals between the stretch's ends and vertices, each with the link its sections
    // are square to: past an open side, the chain's end link.
    let last = roll.links.len() - 1;
    let mut cuts = vec![lo];
    cuts.extend(inside);
    cuts.push(hi);
    let mut spans: Vec<(usize, f64, f64)> = cuts
        .windows(2)
        .map(|w| {
            let link = match (w[0].is_finite(), w[1].is_finite()) {
                (false, _) => 0,
                (_, false) => last,
                _ => roll.link_at(0.5 * (w[0] + w[1])),
            };
            (link, w[0], w[1])
        })
        .collect();
    for j in 0..inside.len() {
        let (end, start) = meet(roll, spans[j].0, spans[j + 1].0, inside[j])?;
        spans[j].2 = end;
        spans[j + 1].1 = start;
    }
    // A cut is one section, shared with the segment the other side, which each end span runs to
    // along its own link, run on past its ends, as at a vertex inside. Where a contact crosses a
    // junction it is the ball whose contact lies on the junction ([`cross_on`]). At a crossing
    // at a vertex, where the links' tangents agree only to within [`tol::TANGENT`], the sections
    // square to the link either side jump across the junction as much times the ball's reach,
    // and no section square to the chain has its contact on it: the contact there, the junction
    // cut back to it, would lie off the junction by as much. Elsewhere it is the ball square to
    // the link that holds the cut: a cut a hair past a vertex lies on the next link while the end
    // span's sections are square to the one before, run on past its end. Round a whole loop the
    // stretch's two ends are one cut, and are made one section so.
    let ends = spans.len() - 1;
    for (j, at_end) in [(0, false), (ends, true)] {
        let (link, cut) = if at_end {
            (spans[j].0, spans[j].2)
        } else {
            (spans[j].0, spans[j].1)
        };
        if !cut.is_finite() {
            continue;
        }
        let near = |t: f64| {
            let d = (t - cut).rem_euclid(roll.total);
            d.min(roll.total - d) <= 1e-9 * roll.total.max(1.0)
        };
        let raw = if let Some(&(_, i, k)) = crossings.iter().find(|c| near(c.0)) {
            cross_on(roll, link, cut, i, k)?
        } else {
            let owner = roll.link_at(cut);
            if owner == link {
                continue;
            }
            let shared = roll.section_at(on_place(roll, owner, cut), None)?;
            let own = roll.section_at(on_place(roll, link, cut), Some(shared.guess()))?;
            run_to(roll, link, cut, &own, shared.centre)?
        };
        if at_end {
            spans[j].2 = raw;
        } else {
            spans[j].1 = raw;
        }
    }
    // The panels over raw `p` to `q` on `link` from length `l0`, split at the knots of the link's
    // curve between, where the rate turns, and the length at `q`.
    let mut split = |link: usize, p: f64, q: f64, l0: f64, out: &mut Vec<Panel>| -> Result<f64> {
        let mut at = vec![p];
        at.extend(roll.knots(link, p, q));
        at.push(q);
        let mut l = l0;
        for w in at.windows(2) {
            l = piece(link, w[0], w[1], l, &mut f, 0, 1e-3 * roll.radius, out)?;
        }
        Ok(l)
    };
    let mut panels: Vec<Panel> = Vec::new();
    let mut l = 0.0;
    for &(link, p, q) in &spans {
        if p.is_finite() && q.is_finite() {
            l = split(link, p, q, l, &mut panels)?;
        }
    }
    // The open sides grow outward a chunk of the end link's length at a time, from the raw end and
    // length they reach.
    let mut left = (spans[0].2, panels.first().map_or(0.0, |x| x.l0));
    let mut right = (spans[spans.len() - 1].1, l);
    let mut chunks = 0;
    let mut grow = |panels: &mut Vec<Panel>,
                    edge: &mut (f64, f64),
                    to_left: bool,
                    chunks: &mut usize|
     -> Result<()> {
        *chunks += 1;
        if *chunks > 64 {
            return unsupported("whose centres' path runs on too far past the chain's end");
        }
        let mut chunk = Vec::new();
        if to_left {
            let (q, lq) = *edge;
            let p = q - roll.links[0].len;
            let l1 = split(0, p, q, 0.0, &mut chunk)?;
            for c in &mut chunk {
                (c.l0, c.l1) = (c.l0 + lq - l1, c.l1 + lq - l1);
            }
            *edge = (p, chunk[0].l0);
            chunk.append(panels);
            *panels = chunk;
        } else {
            let (p, lp) = *edge;
            let q = p + roll.links[last].len;
            let l1 = split(last, p, q, lp, &mut chunk)?;
            *edge = (q, l1);
            panels.append(&mut chunk);
        }
        Ok(())
    };
    let open = (lo == f64::NEG_INFINITY, hi == f64::INFINITY);
    while open.0 && (panels.is_empty() || left.0 > reach.0.min(0.0)) {
        grow(&mut panels, &mut left, true, &mut chunks)?;
    }
    while open.1 && right.0 < reach.1.max(roll.total) {
        grow(&mut panels, &mut right, false, &mut chunks)?;
    }
    let mut st = Stretch {
        lo,
        hi,
        at: 0.0,
        zero: 0.0,
        rate: 1.0,
        panels,
    };
    // The blend's parameter agrees with the raw one at the stretch's ends, each the raw end its
    // span runs to.
    let (a, b) = (
        if open.0 { 0.0 } else { lo },
        if open.1 { roll.total } else { hi },
    );
    let (ra, rb) = (
        if open.0 { 0.0 } else { spans[0].1 },
        if open.1 { roll.total } else { spans[ends].2 },
    );
    (st.at, st.zero) = if open.0 && !open.1 {
        (b, st.length(rb))
    } else {
        (a, st.length(ra))
    };
    st.rate = (st.length(rb) - st.length(ra)) / (b - a);
    if st.rate.is_nan() || st.rate <= 0.0 {
        return unsupported("whose centres' path does not run along the chain");
    }
    let margin = 0.5 * roll.radius;
    while open.0 && (st.length(reach.0) - left.1) / st.rate < margin {
        grow(&mut st.panels, &mut left, true, &mut chunks)?;
    }
    while open.1 && (right.1 - st.length(reach.1)) / st.rate < margin {
        grow(&mut st.panels, &mut right, false, &mut chunks)?;
    }
    Ok(st)
}

/// The length along `roll`'s open chain that its varying sizes run with ([`Along`]), starting at
/// the chain's end nearest `from`, or at its start where there is no `from`; `None` where the
/// sizes do not vary. The chain's speed in raw `s` is integrated over each link and over one end
/// link's length past each end, along the chain as it runs on there ([`Roll::chain_at`]).
fn along_of(roll: &Roll, from: Option<Point3>) -> Result<Option<Along>> {
    if !roll.shape.varies() {
        return Ok(None);
    }
    if roll.closed {
        return unsupported("whose sizes vary round a closed chain");
    }
    let last = roll.links.len() - 1;
    let total = roll.total;
    // The chain's own speed, read from its curves outright: no section is solved, so no Newton
    // start carries from one point to the next, and a panel's first point needs no fresh start.
    let mut rate = |_: usize, s: f64, _afresh: bool| -> Result<f64> {
        let past = s < 0.0 || s > total;
        if past && roll.past == Past::Straight {
            return Ok(1.0);
        }
        let at = if s < 0.0 {
            (0, s)
        } else if s > total {
            (last, roll.links[last].len + (s - total))
        } else {
            let i = roll.link_at(s);
            (i, s - roll.links[i].s0)
        };
        Ok(roll.chain_d2(at).1.norm())
    };
    let (e0, e1) = (roll.links[0].len, roll.links[last].len);
    let mut panels = Vec::new();
    let mut l = piece(0, -e0, 0.0, 0.0, &mut rate, 0, 0.0, &mut panels)?;
    for (i, lk) in roll.links.iter().enumerate() {
        l = piece(i, lk.s0, lk.s0 + lk.len, l, &mut rate, 0, 0.0, &mut panels)?;
    }
    piece(last, total, total + e1, l, &mut rate, 0, 0.0, &mut panels)?;
    let length = Stretch {
        lo: -e0,
        hi: total + e1,
        at: 0.0,
        zero: 0.0,
        rate: 1.0,
        panels,
    };
    let along = length.length(total) - length.length(0.0);
    if along.is_nan() || along <= tol::LINEAR {
        return unsupported("along a chain of no length");
    }
    let flip = match from {
        Some(p) => roll.chain_at(total)?.0.dist(p) < roll.chain_at(0.0)?.0.dist(p),
        None => false,
    };
    Ok(Some(Along {
        length,
        total: along,
        flip,
    }))
}

/// Where the sections square to link `a`, run on past its end, meet those square to link `b`
/// at the vertex `v` between them. The two links' tangents agree there only to within
/// [`tol::TANGENT`], so the planes square to each through the vertex may differ by as much, and
/// their centres along the path by as much times the ball's reach: more than the fit's tolerance.
/// The raw end on `a` and start on `b`, one of them `v` and the other moved along its own link
/// ([`run_to`]) until the two centres coincide, so the path's length runs on through the vertex
/// without a gap.
fn meet(roll: &Roll, a: usize, b: usize, v: f64) -> Result<(f64, f64)> {
    let ca = roll.section_at(on_place(roll, a, v), None)?;
    let cb = roll.section_at(on_place(roll, b, v), Some(ca.guess()))?;
    let path = path_at(roll, a, v, &ca)?;
    let ahead = (cb.centre - ca.centre).dot(path);
    // Run the one behind on to the other.
    Ok(if ahead >= 0.0 {
        (run_to(roll, a, v, &ca, cb.centre)?, v)
    } else {
        (v, run_to(roll, b, v, &cb, ca.centre)?)
    })
}

/// The raw parameter near `v` on link `i`, its curve run on past its ends, whose section's contact
/// on side `k` lies on the junction at inner vertex `at`: secant steps on [`Roll::across`], which
/// is smooth along one link's sections.
fn cross_on(roll: &Roll, i: usize, v: f64, at: usize, k: usize) -> Result<f64> {
    let Some(j) = &roll.joints[at][k] else {
        return unsupported("whose crossing has no junction");
    };
    let mut guess = None;
    let mut g = |s: f64| -> Result<f64> {
        let sec = roll.section_at(on_place(roll, i, s), guess)?;
        guess = Some(sec.guess());
        roll.across(j, k, &sec)
    };
    let step = 1e-6 * roll.radius.max(1e-3);
    let (mut s0, mut s1) = (v - step, v);
    let (mut g0, mut g1) = (g(s0)?, g(s1)?);
    for _ in 0..16 {
        if g1.abs() <= 1e-15 * (1.0 + roll.radius) || g1 == g0 {
            break;
        }
        let s2 = s1 - g1 * (s1 - s0) / (g1 - g0);
        (s0, g0) = (s1, g1);
        s1 = s2;
        g1 = g(s1)?;
    }
    if g1.abs() > 1e-3 * FIT * tol::LINEAR || (s1 - v).abs() > 1e-3 * roll.total.max(1.0) {
        return unsupported("whose contact does not cross onto the next face at its cut");
    }
    Ok(s1)
}

/// Raw `s` on link `i`, its curve run on past its ends, as a place.
fn on_place(roll: &Roll, i: usize, s: f64) -> Place {
    let (i, d) = roll.on(i, s);
    Place::On(i, d)
}

/// The unit direction the ball's centre at section `sec`, square to link `i` at raw `v`, runs
/// along its path: the contact normals' cross product, turned to run with the chain.
fn path_at(roll: &Roll, i: usize, v: f64, sec: &Section) -> Result<Vec3> {
    let (_, na, _) = roll.foot(i, 0, sec.centre);
    let (_, nb, _) = roll.foot(i, 1, sec.centre);
    let Some(path) = na.cross(nb).unit() else {
        return unsupported("whose faces are parallel");
    };
    Ok(if path.dot(roll.chain_d2(roll.on(i, v)).1) < 0.0 {
        -path
    } else {
        path
    })
}

/// The raw parameter near `v` on link `i`, its curve run on past its ends, whose section's centre
/// is `to`, a centre on the same path near the section `from` there: Newton steps at
/// [`Roll::speed`].
fn run_to(roll: &Roll, i: usize, v: f64, from: &Section, to: Point3) -> Result<f64> {
    let path = path_at(roll, i, v, from)?;
    let mut d = 0.0;
    let mut guess = Some(from.guess());
    for _ in 0..8 {
        let at = roll.on(i, v + d);
        let sec = roll.section_at(on_place(roll, i, v + d), guess)?;
        guess = Some(sec.guess());
        let gap = (sec.centre - to).dot(path);
        if gap.abs() <= 1e-15 * (1.0 + roll.radius) {
            break;
        }
        d -= gap / roll.speed(at, &sec)?;
    }
    let sec = roll.section_at(on_place(roll, i, v + d), guess)?;
    if sec.centre.dist(to) > 1e-3 * FIT * tol::LINEAR {
        return unsupported("whose sections either side of a vertex do not meet");
    }
    Ok(v + d)
}

/// The picked edges as one chain run the way side 0's faces use them, closed or open, or `None`.
fn chain(body: &Brep, picked: &[Picked]) -> Option<(Vec<Link>, bool)> {
    let end_of = |i: usize| body.coedge_end(picked[i].coedges[0]);
    let start_of = |i: usize| body.coedge_start(picked[i].coedges[0]);
    let first = (0..picked.len())
        .find(|&i| !(0..picked.len()).any(|j| end_of(j) == start_of(i)))
        .unwrap_or(0);
    let mut order = vec![first];
    let mut used = vec![false; picked.len()];
    used[first] = true;
    while order.len() < picked.len() {
        let v = end_of(*order.last()?);
        let next = (0..picked.len()).find(|&j| !used[j] && start_of(j) == v)?;
        used[next] = true;
        order.push(next);
    }
    let closed = end_of(*order.last()?) == start_of(order[0]);
    let mut s0 = 0.0;
    let mut links = Vec::with_capacity(order.len());
    for i in order {
        let pk = &picked[i];
        let e = body.edge(pk.edge);
        let len = e.range.1 - e.range.0;
        links.push(Link {
            pk: i,
            edge: pk.edge,
            forward: !body.coedge(pk.coedges[0]).reversed,
            faces: pk.faces,
            s0,
            len,
        });
        s0 += len;
    }
    Some((links, closed))
}

/// The blend `shape` sweeps along the tangent chain `picked`, edge `i`'s faces named `names[i]`:
/// for a ball, the fillet of its radius.
/// Each section lies in the plane square to the chain where it crosses it; where that plane misses
/// the ball's path (a ball larger than the chain's bend, whose square planes cross before they
/// reach the centres), in the plane square to the centres' path through the chain's point
/// instead, the plane the ball's circle of contact lies in.
///
/// Past an open chain's ends the ball rolls on along the end edges' curves ([`Past::Curve`]). Where
/// that refuses, the chain is made again running on straight with its ends cut
/// ([`Past::Straight`]), and that result or refusal is the answer. The usual cause is an end edge's
/// curve that, carried on past its range, curls too sharply within the trim's reach for the
/// sections to fit; but any refusal falls back, since a curve carried on can as well keep a ball
/// from settling or a trim from fitting. Only a ball of one radius falls back: it rolls between
/// the same two surfaces however its sections are taken, so run on straight it sweeps the same
/// blend past the end. Any other section is measured from the chain's point, which run on straight
/// leaves the end edge's curve, and the blend past the end would be another surface: the first
/// refusal stands.
///
/// The straight run is the whole of how the fillet was made before the chain ran on along its
/// curves: [`Past`] is read only in [`Roll::chain_at`], in the segment cuts and in whether the
/// blend runs on through tangent chain vertices, and the arms for [`Past::Straight`] there are the
/// steps taken before (a cut at every vertex, none run through), so [`swept_past`] with it computes
/// the same sections, crossings, trims and cuts on the same input. So a chain that falls back gives
/// exactly the solid
/// or the refusal it gave before, and every chain gives either a blend along its curves that fits
/// within the tolerance and passes the checker, or that. A closed chain has no end, [`Past`]
/// changes nothing for it, and it is made once.
///
/// Any other `shape` is swept the same way but for that fallback, its sizes that vary starting at
/// the chain's end nearest `from`. Only a ball's sections may stand square to the centres' path or
/// run on through tangent chain vertices: a circle's or a bevel's stand square to the chain, cut at
/// each vertex.
#[allow(clippy::too_many_arguments)]
pub(super) fn swept(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    shape: Shape,
    from: Option<Point3>,
    names: &[BTreeSet<FaceName>],
    spines: &[Spine],
    rim: Rims,
) -> Result<Brep> {
    let what = match shape {
        Shape::Ball { radius, .. } if radius[0] == radius[1] => None,
        Shape::Ball { .. } => Some("a rolling-ball fillet of varying radius"),
        Shape::Circle { .. } => Some("a round of varying radius along a curved edge"),
        Shape::Bevel { .. } | Shape::Angled { .. } => Some("a chamfer along a curved edge"),
    };
    let made = swept_either(ctx, body, picked, shape, from, names, spines, rim);
    let named = |m: String, what: &str| m.replacen("a rolling-ball fillet", what, 1);
    match (made, what) {
        (Err(Error::Unsupported(m)), Some(what)) => Err(Error::Unsupported(named(m, what))),
        (Err(Error::InvalidInput(m)), Some(what)) => Err(Error::InvalidInput(named(m, what))),
        (made, _) => made,
    }
}

/// [`swept`] along the curves past an open chain's ends, falling back to straight.
#[allow(clippy::too_many_arguments)]
fn swept_either(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    shape: Shape,
    from: Option<Point3>,
    names: &[BTreeSet<FaceName>],
    spines: &[Spine],
    rim: Rims,
) -> Result<Brep> {
    #[cfg(test)]
    if let Some(past) = PAST.get() {
        return swept_past(
            ctx, body, picked, shape, from, names, spines, past, None, rim,
        );
    }
    let open = chain(body, picked).is_some_and(|(_, closed)| !closed);
    match swept_past(
        ctx,
        body,
        picked,
        shape,
        from,
        names,
        spines,
        Past::Curve,
        None,
        rim,
    ) {
        Err(e) if e != Error::Canceled && open && shape.steady_ball() => swept_past(
            ctx,
            body,
            picked,
            shape,
            from,
            names,
            spines,
            Past::Straight,
            None,
            rim,
        ),
        made => made,
    }
}

/// The fillet of `radius` along the open tangent chain `picked` as a solid of its own, run on
/// square past both of its ends as `spec` says ([`tool`]): a piece that crosses its neighbour
/// past a sharp corner of a longer chain, cut and joined to the body by booleans. Along the
/// curves past the ends, and where that refuses, straight, as [`swept`] runs.
#[allow(clippy::too_many_arguments)]
pub(super) fn solid(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    radius: f64,
    names: &[BTreeSet<FaceName>],
    spines: &[Spine],
    spec: &tool::Spec,
    rim: Rims,
) -> Result<Brep> {
    let shape = Shape::Ball {
        radius: [radius; 2],
        law: Law::Linear,
    };
    let made = |past: Past| {
        swept_past(
            ctx,
            body,
            picked,
            shape,
            None,
            names,
            spines,
            past,
            Some(spec),
            rim,
        )
    };
    match made(Past::Curve) {
        Err(e) if e != Error::Canceled => made(Past::Straight).map_err(|_| e),
        made => made,
    }
}

/// Whether a test pins the one way past an open chain's ends its rolling balls run: the chain is
/// then swept that way alone, and made no other way.
#[cfg(test)]
pub(super) fn pinned() -> bool {
    PAST.get().is_some()
}

#[cfg(test)]
thread_local! {
    /// The one way past an open chain's ends this thread's rolling balls run, in tests, in place
    /// of along the curves with straight to fall back on.
    static PAST: std::cell::Cell<Option<Past>> = const { std::cell::Cell::new(None) };
    /// Whether this thread's rolling balls are cut at every chain vertex, as they were before
    /// they ran on through the tangent ones, in tests.
    static EVERY_VERTEX: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Set where one of this thread's rolling balls, run on through its tangent vertices, refused
    /// and was made again cut at every vertex, in tests.
    static FELL_BACK: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// [`swept`] with the chain run on past its ends as `past` says: sections square to the chain,
/// and where that refuses, a ball's square to the centres' path, the first refusal kept. Along
/// the curves, a ball runs on first through the chain's tangent vertices ([`Stretch`]); should
/// that refuse, it is made again with a cut at every vertex as well, as it was before it ran on
/// through them. Run on straight, the fallback that is the fillet as it was made before, it is cut
/// at every vertex. Where a ball refuses every way, it is made again, run on through its tangent
/// vertices and cut at each, with its segments' ends taken as the limits of the sections between
/// ([`Roll::limits`]), the first refusal kept.
#[allow(clippy::too_many_arguments)]
fn swept_past(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    shape: Shape,
    from: Option<Point3>,
    names: &[BTreeSet<FaceName>],
    spines: &[Spine],
    past: Past,
    square: Option<&tool::Spec>,
    rim: Rims,
) -> Result<Brep> {
    let mut joined = false;
    #[cfg(test)]
    let join = past == Past::Curve && !EVERY_VERTEX.get();
    #[cfg(not(test))]
    let join = past == Past::Curve;
    let join = join && shape.ball() && square.is_none_or(|s| s.join);
    // Whether a side's contact has a rim to ride ([`Rim`]), and whether an end's sections could
    // be taken along a chord ([`Chord`]), as the first attempt finds.
    let rimmed = std::cell::Cell::new(false);
    let chordable = std::cell::Cell::new(false);
    let mut attempt = |ride: bool, chord: bool| {
        let run = |spine: bool, join: bool, chord: bool, joined: &mut bool, limits: bool| {
            // A short excursion onto a tangent face can fall between scan
            // points. Feed both witnesses back through the crossing search:
            // it must still bracket the shared edge, and the cuts must be
            // known before parameterizing, fitting and trimming the strip.
            // Stop if the scan cannot reproduce the switch, and bound the
            // number of refinements as for changes within a scan step.
            let mut extra = Vec::new();
            loop {
                let missed = std::cell::Cell::new(None);
                let result = rolled(
                    ctx, body, picked, shape, from, names, spine, join, joined, spines, past,
                    square, limits, ride, &rimmed, chord, &chordable, &extra, &missed,
                );
                let Some(pair) = missed.get() else {
                    return result;
                };
                if result.is_ok()
                    || matches!(result, Err(Error::Canceled))
                    || extra.len() >= 16
                    || pair.iter().all(|t| extra.contains(t))
                {
                    return result;
                }
                extra.extend(pair);
            }
        };
        let roll_by =
            |spine, join, chord, joined: &mut bool| run(spine, join, chord, joined, false);
        let roll = |spine: bool, join: bool, joined: &mut bool| roll_by(spine, join, chord, joined);
        let limited = |join: bool, joined: &mut bool| run(false, join, chord, joined, true);
        roll(false, join, &mut joined)
            // Where the ball has run on ahead of the chain to an end it dies out at, the chain's
            // own sections there fold however they are taken: a chord's are tried at once.
            .or_else(|e| {
                if e == Error::Canceled || chord || !chordable.get() {
                    return Err(e);
                }
                let mut with_chord = false;
                let made = roll_by(false, join, true, &mut with_chord);
                if made.is_ok() {
                    joined = with_chord;
                }
                made.map_err(|_| e)
            })
            .or_else(|e| {
                if joined {
                    #[cfg(test)]
                    FELL_BACK.set(true);
                    roll(false, false, &mut joined)
                } else {
                    Err(e)
                }
            })
            .or_else(|e| {
                if shape.ball() {
                    roll(true, false, &mut joined).map_err(|fallback| both_refused(e, fallback))
                } else {
                    Err(e)
                }
            })
            .or_else(|e| {
                if e == Error::Canceled || !shape.ball() {
                    return Err(e);
                }
                // Made again without running through tangent vertices only where it ran through
                // one: otherwise the second is the first again, step for step, and refuses alike.
                limited(join, &mut joined)
                    .or_else(|err| {
                        if err != Error::Canceled && joined {
                            limited(false, &mut joined)
                        } else {
                            Err(err)
                        }
                    })
                    .map_err(|_| e)
            })
    };
    // With a rim to ride, the ball rides it; where that blend does not come out, or the rim is
    // not to be ridden ([`RimOther::Extend`]), the ball rolls on its face's surface run on past
    // the rim, and the faces beyond trim the blend.
    let ride = rim.other != RimOther::Extend;
    attempt(ride, false)
        .or_else(|e| {
            if e == Error::Canceled || !ride || !rimmed.get() {
                return Err(e);
            }
            // Asked to refuse where the ball cannot ride, the blend run on in its place is told
            // from none: it is refused only where it would have been made.
            let run_on = attempt(false, false)?;
            if rim.fallback == Fallback::Refuse {
                let why = match e {
                    Error::Unsupported(why) | Error::Numerical(why) | Error::InvalidInput(why) => {
                        why
                    }
                    Error::InvalidResult(issues) => issues.join("; "),
                    Error::Canceled => unreachable!("returned above"),
                };
                return Err(Error::InvalidInput(format!(
                    "a fillet whose ball cannot ride the rim its face ends at: {why}"
                )));
            }
            Ok(run_on)
        })
        // Where the ball has run on ahead of the chain to an end it dies out at, and the blend
        // by the chain's own sections does not come out, by a chord's there.
        .or_else(|e| {
            if e == Error::Canceled || !chordable.get() {
                return Err(e);
            }
            attempt(ride, true).map_err(|_| e)
        })
}

/// The refusal where a ball's sections square to the chain refuse with `first` and those square
/// to the centres' path then refuse with `fallback`: the first's reason, then the fallback's,
/// which is the nearer one where only the fallback can follow the ball, as where it stops and
/// turns at a corner ([`Roll::pivoted`]). A cancellation is that, whichever attempt it ends.
fn both_refused(first: Error, fallback: Error) -> Error {
    let why = match fallback {
        Error::Canceled => return Error::Canceled,
        Error::Unsupported(m) | Error::Numerical(m) | Error::InvalidInput(m) => m,
        Error::InvalidResult(ms) => ms.join("; "),
    };
    match first {
        Error::Unsupported(m) => Error::Unsupported(format!(
            "{m}; with its sections square to the centres' path instead, {why}"
        )),
        other => other,
    }
}

/// Whether a vertex or edge of `body` carries a tolerance of its own within the blend's reach of the
/// chain `picked`: four times the section's size from it, as far as a contact may slide over a
/// tangent edge, and a piece's run on past its ends besides. The blend reads the body's geometry
/// nowhere else, so a vertex a boolean left tolerant elsewhere, where two solids grazed, takes
/// nothing from it. The vertices `but` are not counted.
fn tolerant_near(
    body: &Brep,
    picked: &[Picked],
    shape: Shape,
    square: Option<&tool::Spec>,
    but: &[VertexId],
) -> bool {
    if !body.has_tolerances() {
        return false;
    }
    // The chain as the segments between points 1/16 of each edge apart.
    let mut segments: Vec<(Point3, Point3)> = Vec::new();
    for pk in picked {
        let x = body.edge(pk.edge);
        let Some(c) = &x.curve else {
            return true;
        };
        let at = |m: usize| c.eval(x.range.0 + (x.range.1 - x.range.0) * m as f64 / 16.0);
        segments.extend((0..16).map(|m| (at(m), at(m + 1))));
    }
    // A segment strays from its arc by at most a quarter of its length where the arc turns less
    // than a right angle over it; the reach takes that in.
    let longest = segments
        .iter()
        .map(|(a, b)| a.dist(*b))
        .fold(0.0f64, f64::max);
    let run = square.map_or(0.0, |s| s.run_at.iter().fold(s.run, |m, &(_, r)| m.max(r)));
    let reach = 4.0 * shape.reach() + run + 0.25 * longest;
    let near = |p: Point3| {
        segments.iter().any(|&(a, b)| {
            let d = b - a;
            let t = if d.dot(d) > 0.0 {
                ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            p.dist(a + d * t) <= reach
        })
    };
    let loose = |t: f64| t > tol::LINEAR;
    body.vertex_ids()
        .any(|v| !but.contains(&v) && loose(body.vertex_tolerance(v)) && near(body.vertex(v).point))
        || body.edge_ids().any(|e| {
            if !loose(body.edge_tolerance(e)) {
                return false;
            }
            let x = body.edge(e);
            near(body.vertex(x.start).point)
                || near(body.vertex(x.end).point)
                || x.curve.as_ref().is_some_and(|c| {
                    (1..16).any(|m| {
                        near(c.eval(x.range.0 + (x.range.1 - x.range.0) * m as f64 / 16.0))
                    })
                })
        })
}

/// [`swept`], a ball's sections square to the centres' path where `spine`, else to the chain, and
/// the chain run on past an open chain's ends as `past` says. Where `join`, the blend runs on
/// through each tangent chain vertex it may ([`Stretch`]), and `joined` is set where `join` shaped
/// the cuts at any: made again without it, the blend would differ only there.
#[allow(clippy::too_many_arguments)]
fn rolled(
    ctx: &Ctx,
    body: &Brep,
    picked: &[Picked],
    shape: Shape,
    from: Option<Point3>,
    names: &[BTreeSet<FaceName>],
    spine: bool,
    join: bool,
    joined: &mut bool,
    spines: &[Spine],
    past: Past,
    square: Option<&tool::Spec>,
    limits: bool,
    ride: bool,
    rimmed: &std::cell::Cell<bool>,
    chord: bool,
    chordable: &std::cell::Cell<bool>,
    extra: &[f64],
    missed: &std::cell::Cell<Option<[f64; 2]>>,
) -> Result<Brep> {
    *joined = false;
    if picked.iter().any(|pk| body.edge(pk.edge).curve.is_none()) {
        return unsupported("on a degenerate edge");
    }
    // A ball whose radius varies stands abreast of the point of the chain that sizes it
    // ([`Shape::Ball`]): square to the centres' path it would stand abreast of none.
    if spine && shape.ball() && shape.varies() {
        return unsupported("whose radius varies, its sections square to the centres' path");
    }
    let Some((links, closed)) = chain(body, picked) else {
        return unsupported("on edges that do not run on from one to the next");
    };
    let Some(convex) = run::convex(body, picked[0].coedges[0]) else {
        return unsupported("between faces that meet tangentially");
    };
    if picked
        .iter()
        .any(|pk| run::convex(body, pk.coedges[0]) != Some(convex))
    {
        return unsupported("on a chain that is convex in places and concave in others");
    }
    // Where an open chain's faces come to touch at its end, a ball's contacts close on the edge
    // there and its section shrinks to a point: the blend dies out there ([`Vanish`]). Only a
    // ball, its sections square to the chain, is so built: a circle's section is no ball's, and
    // square to the centres' path the plane is the faces' normals' cross product, which is
    // nothing there.
    let mut vanishing: [Option<VertexId>; 2] = [None, None];
    if !closed && matches!(shape, Shape::Ball { .. } | Shape::Circle { .. }) {
        let ends = [
            (&links[0], body.coedge_start(picked[links[0].pk].coedges[0])),
            (
                &links[links.len() - 1],
                body.coedge_end(picked[links[links.len() - 1].pk].coedges[0]),
            ),
        ];
        for (w, (link, v)) in ends.into_iter().enumerate() {
            let at = body.vertex(v).point;
            let [a, b] = link.faces.map(|f| outward(body, f, at));
            if !super::tangent(a, b) {
                continue;
            }
            if !matches!(shape, Shape::Ball { .. }) || square.is_some() {
                return unsupported(&format!(
                    "whose faces become tangent where its chain ends, at ({:.6}, {:.6}, {:.6}): \
                     its section would shrink to nothing there, and a blend that dies out to a \
                     point is built only by a ball square to the chain",
                    at.x, at.y, at.z
                ));
            }
            vanishing[w] = Some(v);
        }
    }
    // (A vertex the blend dies out at may carry a tolerance: where two rounds tangent to one
    // face come to touch, a boolean finds the point only to within the reach it keeps there.
    // The blend closes on the point found from the ball itself, [`Roll::dying`].)
    let dying: Vec<VertexId> = vanishing.iter().flatten().copied().collect();
    if tolerant_near(body, picked, shape, square, &dying) {
        return unsupported("on a body with local tolerances");
    }
    let n = links.len();
    let total: f64 = links.iter().map(|l| l.len).sum();
    let chain_edges: BTreeSet<EdgeId> = links.iter().map(|l| l.edge).collect();
    let mut uses: HashMap<EdgeId, Vec<CoedgeId>> = HashMap::default();
    for c in body.coedge_ids() {
        uses.entry(body.coedge(c).edge).or_default().push(c);
    }
    let faces_of =
        |e: EdgeId| -> BTreeSet<FaceId> { uses[&e].iter().map(|&c| body.coedge_face(c)).collect() };
    let at_vertex = |v: VertexId| -> Vec<EdgeId> {
        body.edge_ids()
            .filter(|&e| {
                let x = body.edge(e);
                x.start == v || x.end == v
            })
            .collect()
    };
    let tangent = |link: &Link, leaving: bool| -> Vec3 {
        let e = body.edge(link.edge);
        let c = e.curve.as_ref().expect("checked above");
        let at_end = leaving != link.forward;
        let t = if at_end { e.range.1 } else { e.range.0 };
        let d = c.d1(t).1.unit_or_zero();
        if link.forward == leaving { d } else { -d }
    };

    // The junctions at each inner chain vertex, and every other edge there refused.
    let inner = if closed { n } else { n - 1 };
    let mut joints: Vec<[Option<Junction>; 2]> = Vec::with_capacity(inner);
    let mut vertices: Vec<VertexId> = Vec::with_capacity(inner);
    for i in 0..inner {
        let (l, m) = (&links[i], &links[(i + 1) % n]);
        // The ball rolls on through a vertex only where the chain runs on through it: round a
        // sharp corner its centre has no path from the one edge's to the next's.
        if (tangent(l, false) + tangent(m, true)).norm() > 0.1 {
            return unsupported("along a chain that turns a sharp corner");
        }
        let v = body.coedge_end(picked[l.pk].coedges[0]);
        vertices.push(v);
        let at = body.vertex(v).point;
        let mut pair: [Option<Junction>; 2] = [None, None];
        let mut taken: BTreeSet<EdgeId> = BTreeSet::new();
        #[allow(clippy::needless_range_loop)]
        for k in 0..2 {
            let (fa, fb) = (l.faces[k], m.faces[k]);
            let found = at_vertex(v).into_iter().find(|&e| {
                !chain_edges.contains(&e)
                    && faces_of(e) == BTreeSet::from([fa, fb])
                    && (fa != fb || uses[&e].len() == 2)
            });
            let Some(e) = found else {
                if fa != fb {
                    return unsupported("where a side changes face without an edge between them");
                }
                continue;
            };
            taken.insert(e);
            let x = body.edge(e);
            let Some(c) = x.curve.as_ref() else {
                return unsupported("at a pole");
            };
            let _ = c;
            pair[k] = Some(Junction {
                edge: e,
                at,
                before: fa,
                after: fb,
                seam: fa == fb,
            });
        }
        if at_vertex(v)
            .iter()
            .any(|e| !chain_edges.contains(e) && !taken.contains(e))
        {
            return unsupported("through a vertex other faces meet");
        }
        joints.push(pair);
    }
    // The tangent edges of each side's own faces its contact may slide over: off the chain's
    // vertices and within the ball's reach of the chain, the face across each no side's own.
    let mut slides: Vec<Slide> = Vec::new();
    let mut rims: Vec<Rim> = Vec::new();
    if shape.ball() {
        let reach = 4.0 * shape.reach();
        let ends_of = |e: EdgeId| [body.edge(e).start, body.edge(e).end];
        let chain_vertices: BTreeSet<VertexId> =
            links.iter().flat_map(|l| ends_of(l.edge)).collect();
        // An open chain's two ends: the vertices only one of its edges reaches.
        let chain_ends: Vec<VertexId> = if closed {
            Vec::new()
        } else {
            chain_vertices
                .iter()
                .copied()
                .filter(|&v| {
                    links
                        .iter()
                        .filter(|l| ends_of(l.edge).contains(&v))
                        .count()
                        == 1
                })
                .collect()
        };
        let sides: BTreeSet<FaceId> = links.iter().flat_map(|l| l.faces).collect();
        for l in &links {
            let e = body.edge(l.edge);
            let ec = e.curve.as_ref().expect("checked above");
            let along: Vec<Point3> = (0..=16)
                .map(|m| ec.eval(e.range.0 + (e.range.1 - e.range.0) * m as f64 / 16.0))
                .collect();
            let gap = along.windows(2).fold(0.0f64, |g, w| g.max(w[0].dist(w[1])));
            for k in 0..2 {
                let own = l.faces[k];
                for &lp in &body.face(own).loops {
                    for &c in &body.lp(lp).coedges {
                        let co = body.coedge(c);
                        let x = body.edge(co.edge);
                        let (Some(curve), &[a, b]) = (x.curve.as_ref(), &uses[&co.edge][..]) else {
                            continue;
                        };
                        let onto = body.coedge_face(if a == c { b } else { a });
                        if sides.contains(&onto)
                            || ends_of(co.edge).iter().any(|v| chain_vertices.contains(v))
                            || slides.iter().any(|sl| sl.edge == co.edge && sl.k == k)
                        {
                            continue;
                        }
                        let beside = |p: Point3| {
                            nearest_param(curve, p, x.range).is_ok_and(|t| {
                                let t = t.clamp(x.range.0, x.range.1);
                                curve.eval(t).dist(p) <= reach + 0.5 * gap
                            })
                        };
                        let near = along.iter().any(|&p| beside(p));
                        if near && run::convex(body, c).is_none() {
                            slides.push(Slide {
                                edge: co.edge,
                                k,
                                own,
                                onto,
                                reversed: co.reversed,
                            });
                        }
                        // (An edge the ball cannot lean onto, cutting into neither face, is not
                        // ridden ([`Roll::rim_foot`]): there the strip runs on over it on the
                        // face's surface and the faces beyond trim it, as a round run over one
                        // made earlier is ([`super::over_rounds`]).)
                        if near && ride && run::convex(body, c) == Some(!convex) {
                            // The chain's samples near the edge, each by how far along its link.
                            let beside: Vec<f64> = along
                                .iter()
                                .enumerate()
                                .filter(|&(_, &p)| beside(p))
                                .map(|(m, _)| {
                                    let f = m as f64 / 16.0;
                                    l.s0 + l.len * if l.forward { f } else { 1.0 - f }
                                })
                                .collect();
                            let pad = l.len / 16.0;
                            let lo = beside.iter().copied().fold(f64::MAX, f64::min) - pad;
                            let hi = beside.iter().copied().fold(f64::MIN, f64::max) + pad;
                            match rims.iter_mut().find(|r| r.edge == co.edge && r.k == k) {
                                Some(r) => r.span = (r.span.0.min(lo), r.span.1.max(hi)),
                                None => {
                                    let points: Vec<(f64, Point3)> = (0..=RIM_POINTS)
                                        .map(|m| {
                                            let t = x.range.0
                                                + (x.range.1 - x.range.0) * m as f64
                                                    / RIM_POINTS as f64;
                                            (t, curve.eval(t))
                                        })
                                        .collect();
                                    let mut bounds = Aabb::EMPTY;
                                    for &(_, p) in &points {
                                        bounds.add(p);
                                    }
                                    let shares_end = |v: VertexId| {
                                        let round = faces_round(body, v);
                                        chain_ends.iter().any(|&w| {
                                            faces_round(body, w).iter().any(|g| {
                                                *g != own && *g != onto && round.contains(g)
                                            })
                                        })
                                    };
                                    let runs_on = if x.start == x.end {
                                        [false; 2]
                                    } else {
                                        [shares_end(x.start), shares_end(x.end)]
                                    };
                                    rims.push(Rim {
                                        edge: co.edge,
                                        k,
                                        own,
                                        other: onto,
                                        span: (lo, hi),
                                        points,
                                        bounds,
                                        runs_on,
                                    })
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    if ride {
        rimmed.set(!rims.is_empty());
    }
    let mut roll = Roll {
        body,
        missed,
        links,
        closed,
        total,
        radius: shape.reach(),
        shape,
        along: None,
        side: if convex { -1.0 } else { 1.0 },
        spine,
        past,
        domains: picked
            .iter()
            .flat_map(|pk| pk.faces)
            .chain(
                joints
                    .iter()
                    .flatten()
                    .flatten()
                    .flat_map(|j| [j.before, j.after]),
            )
            .chain(slides.iter().map(|sl| sl.onto))
            .collect::<BTreeSet<FaceId>>()
            .into_iter()
            .map(|f| (f, face_domain(body, f)))
            .collect(),
        joints,
        slides,
        rims,
        chords: Vec::new(),
        spines,
        exact: None,
        stretches: Vec::new(),
        ring: None,
        limits,
        vanish: [None, None],
        own_past: square.is_some_and(|s| s.own_past),
    };
    // The length the sizes run with, read from the chain's own curves: a varying ball dies out
    // at its end's radius.
    roll.along = along_of(&roll, from)?;
    for (w, v) in vanishing.into_iter().enumerate() {
        let Some(vertex) = v else {
            continue;
        };
        let point = body.vertex(vertex).point;
        let li = if w == 0 { 0 } else { n - 1 };
        let link = &roll.links[li];
        let nrm = outward(body, link.faces[0], point);
        let (end, along) = roll.on_link(li, if w == 0 { 0.0 } else { link.len })?;
        // At a vertex that carries a tolerance the faces touch a little way off the vertex's
        // own point: the blend dies out where the ball's two contacts close on each other.
        let reach = body.vertex_tolerance(vertex);
        let r = roll.radius_at(Place::Raw(if w == 0 { 0.0 } else { total }))?;
        let mut residual = [0.0; 2];
        let (point, nrm, centre) = match roll.dying(link.faces, point, nrm, r) {
            Some(found) if reach > tol::LINEAR && found.0.dist(point) <= reach + tol::LINEAR => {
                residual = link.faces.map(|f| {
                    let (p, n) = roll.foot_on(f, found.2);
                    (found.2 - p).dot(n) - roll.side * r
                });
                found
            }
            _ => (point, nrm, point + nrm * (roll.side * r)),
        };
        let lean = nrm * along.dot(nrm);
        let Some(square) = (along - lean).unit() else {
            return unsupported("on an edge with no tangent");
        };
        roll.vanish[w] = Some(Vanish {
            s: if w == 0 { 0.0 } else { total },
            vertex,
            point,
            centre,
            residual,
            lean,
            shift: square * (centre - end).dot(square),
            span: link.len,
        });
    }
    roll.exact = exact_spine(&roll);
    roll.ring = ring_of(&roll);
    // An angled bevel reaches on side 1 as far as the faces' angle takes it: the farthest of its
    // sections at even steps along the chain, which serves as the section's scale.
    if let Shape::Angled { .. } = shape {
        for j in 0..=REACH_STEPS {
            let sec = roll.raw_section(total * j as f64 / REACH_STEPS as f64, None)?;
            let (e, ..) = roll.chain_at(total * j as f64 / REACH_STEPS as f64)?;
            roll.radius = roll.radius.max(sec.contact[1].dist(e));
        }
    }

    // An open chain's ends, each on the plane of the one other face there. A piece made as a
    // solid of its own has none: it runs on square past both ([`tool`]).
    let square = match square {
        Some(_) if closed => return unsupported("made as a solid round a closed chain"),
        Some(spec) => {
            // The run is a distance. Run on straight it is the chain's parameter past its end;
            // along an end edge's curve continued it is taken in that curve's own parameter, at
            // its speed there: round an arc, by the angle it subtends.
            let run = |li: usize, at_end: bool| -> f64 {
                let link = &roll.links[li];
                let c = picked[link.pk].coedges[0];
                let v = if at_end {
                    body.coedge_end(c)
                } else {
                    body.coedge_start(c)
                };
                let run = spec
                    .run_at
                    .iter()
                    .find(|&&(w, _)| w == v)
                    .map_or(spec.run, |&(_, r)| r);
                let e = body.edge(link.edge);
                let t = if link.forward == at_end {
                    e.range.1
                } else {
                    e.range.0
                };
                let speed = e.curve.as_ref().map_or(1.0, |c| c.d1(t).1.norm());
                if past == Past::Straight || speed <= 0.0 {
                    run
                } else {
                    run / speed
                }
            };
            let last = roll.links.len() - 1;
            Some((spec, (-run(0, false), total + run(last, true))))
        }
        None => None,
    };
    // An open chain's ends, each on the one other face there, as a blend sewn into the body ends.
    let end_list = || -> Result<Vec<End>> {
        let mut ends: Vec<End> = Vec::new();
        for (at_start, li) in [(true, 0), (false, n - 1)] {
            // Where the faces become tangent, the blend dies out on the chain's end, untrimmed.
            if roll.vanish[usize::from(!at_start)].is_some() {
                continue;
            }
            let l = &roll.links[li];
            let v = if at_start {
                body.coedge_start(picked[l.pk].coedges[0])
            } else {
                body.coedge_end(picked[l.pk].coedges[0])
            };
            let others: BTreeSet<FaceId> = at_vertex(v)
                .iter()
                .flat_map(|&e| faces_of(e))
                .filter(|f| !l.faces.contains(f))
                .collect();
            let [f] = others.iter().copied().collect::<Vec<_>>()[..] else {
                return unsupported("ending where more than one other face meets it");
            };
            let mut found = Vec::with_capacity(2);
            for k in 0..2 {
                let Some(e) = at_vertex(v)
                    .into_iter()
                    .find(|&e| faces_of(e) == BTreeSet::from([f, l.faces[k]]))
                else {
                    return unsupported("ending where its end face meets a side at no edge");
                };
                found.push(e);
            }
            let edges = [found[0], found[1]];
            if at_vertex(v).len() != 3 {
                return unsupported("ending at a vertex where other edges meet");
            }
            // The side the chain comes from: a point a little way back along it. Where the face
            // runs on all but tangentially from a side's face, the chain runs along it there and
            // that tells nothing: the side kept is then the ball's.
            let surface = body.face(f).surface.clone();
            let back = tangent(l, at_start);
            let at = body.vertex(v).point;
            let uv = crate::measure::face_params(body, f, at);
            let nrm = surface.normal(uv.x, uv.y);
            let end_normal = outward(body, f, at);
            let smooth: Vec<usize> = (0..2)
                .filter(|&k| {
                    let side = outward(body, l.faces[k], at);
                    side.dot(end_normal) > 0.0 && side.cross(end_normal).norm() <= NEARLY_TANGENT
                })
                .collect();
            let tangent_side = match smooth[..] {
                [] => None,
                [k] => Some((k, 0.0)),
                _ => return unsupported("ending on a face tangent to both its sides"),
            };
            // Kept by a face running on from a side's, the blend lies on the ball's side of it as
            // of the side's face: under the body's faces past a convex chain, over them past a
            // concave one.
            let sign = match tangent_side {
                Some(_) if body.face(f).reversed == convex => 1.0,
                Some(_) => -1.0,
                None if nrm.dot(back) >= 0.0 => 1.0,
                None => -1.0,
            };
            let s_end = if at_start { 0.0 } else { total };
            ends.push(End {
                vertex: v,
                face: f,
                surface,
                at: uv,
                sign,
                edges,
                lo: s_end,
                hi: s_end,
                tangent: tangent_side,
                onward: if at_start { -1.0 } else { 1.0 },
            });
        }
        Ok(ends)
    };
    let mut ends: Vec<End> = Vec::new();
    if !closed && square.is_none() {
        ends = end_list()?;
    }
    let mut trims = trims_of(ctx, &roll, &mut ends)?;
    // A piece made as a solid of its own runs on square past its ends; where asked, the curves a
    // sewn blend would end along there are found all the same, from the roll's own sections.
    if let Some((spec, span)) = square
        && let Some(request) = &spec.found
    {
        let found = if closed || !request.ends {
            Ok(Vec::new())
        } else {
            end_list().and_then(|mut es| {
                let ts = trims_of(ctx, &roll, &mut es)?;
                Ok(es
                    .iter()
                    .zip(ts)
                    .map(|(e, t)| (e.vertex, t.curve))
                    .collect())
            })
        };
        let ends = match found {
            Err(Error::Canceled) => return Err(Error::Canceled),
            found => found.unwrap_or_default(),
        };
        let mut meets = Vec::with_capacity(spec.against.len());
        for cyl in &spec.against {
            meets.push(match meets_cylinder(ctx, &roll, span, cyl) {
                Err(Error::Canceled) => return Err(Error::Canceled),
                found => found.unwrap_or_default(),
            });
        }
        *request.curves.borrow_mut() = tool::Rolled { ends, meets };
    }

    // Where each side's contact crosses a slide's edge between the blend's ends, and whether it
    // lies on the slide's far face anywhere there.
    let mut slid: Vec<Vec<f64>> = vec![Vec::new(); roll.slides.len()];
    let mut onto_far: Vec<bool> = vec![false; roll.slides.len()];
    let mut hops: Vec<Hop> = Vec::new();
    let sides: BTreeSet<(usize, FaceId)> = roll.slides.iter().map(|sl| (sl.k, sl.own)).collect();
    for (k, own) in sides {
        let v = k as f64;
        // Round a closed chain from the middle of its last link, not from its first vertex: a
        // contact that crosses or hops there, as round a loop whose every piece turns where the
        // chain does, lies on the scan's seam, where it would be missed.
        let seam = 0.5 * roll.links[n - 1].len;
        let (lo, hi) = match square {
            _ if closed => (-seam, total - seam),
            Some((_, span)) => span,
            None => (
                end_s(&roll, &ends, &trims, true, v),
                end_s(&roll, &ends, &trims, false, v),
            ),
        };
        let found = roll.slid(k, own, lo, hi, extra)?;
        let margin = 1e-9 * total.max(1.0);
        let inside = |t: f64| closed || (t > lo + margin && t < hi - margin);
        for (si, t) in found.crossings {
            if inside(t) {
                slid[si].push(roll.wrap(t));
            }
        }
        hops.extend(
            found
                .hops
                .into_iter()
                .filter(|h| inside(h.at))
                .map(|mut h| {
                    h.at = roll.wrap(h.at);
                    h
                }),
        );
        for (si, far) in found.far.into_iter().enumerate() {
            onto_far[si] |= far;
        }
    }
    let sliding = onto_far.contains(&true);
    // Where a side's contact passes from one face of a junction to the other by way of a far face
    // both slide onto, in over the one's slide edge and out over the other's, it never crosses the
    // junction's edge: the strip covers that edge's end the two slide edges share.
    let passes = passes(&roll, &slid);
    // Where each side's contact crosses its junction at each inner vertex, but where it passes it.
    let mut crossing: Vec<[Option<f64>; 2]> = Vec::with_capacity(inner);
    // (Each crossing with the centre of the ball it was found with.)
    let mut balls: Vec<(f64, Point3)> = Vec::new();
    for i in 0..inner {
        let mut c = [None, None];
        for (k, ck) in c.iter_mut().enumerate() {
            if passes.iter().any(|ps| ps.joint == i && ps.k == k) {
                continue;
            }
            *ck = roll.crossing(i, k)?.map(|(t, c)| {
                balls.push((roll.wrap(t), c));
                roll.wrap(t)
            });
        }
        crossing.push(c);
    }
    // Where each side's contact comes onto a rim of its own face or leaves one.
    let mut rode: Vec<f64> = Vec::new();
    let mut sampled = None;
    let mut contacts = Vec::new();
    let mut scanned = BTreeSet::new();
    let mut rim_vertices = BTreeSet::new();
    for rim in &roll.rims {
        let v = rim.k as f64;
        let seam = 0.5 * roll.links[n - 1].len;
        let (lo, hi) = match square {
            _ if closed => (-seam, total - seam),
            Some((_, span)) => span,
            None => (
                end_s(&roll, &ends, &trims, true, v),
                end_s(&roll, &ends, &trims, false, v),
            ),
        };
        // Round a closed chain the stretch may lie across the scan's seam: the whole is scanned.
        let (from, to) = if closed {
            (lo, hi)
        } else {
            (lo.max(rim.span.0), hi.min(rim.span.1))
        };
        if to <= from {
            continue;
        }
        let margin = 1e-9 * total.max(1.0);
        // The contact comes onto the rim and leaves it there, and where it rides past a vertex
        // of the rim's edge it runs through that vertex, which the faces either side keep.
        let x = body.edge(rim.edge);
        // On a closed chain every rim scans the same stretch. A scan for riding
        // considers all rims of the face, and each vertex need only be tried once
        // on that side of that face over the same stretch.
        let span = (from.to_bits(), to.to_bits());
        let side = (span, rim.k, rim.own);
        let mut ts = if scanned.insert(side) {
            roll.rode(rim.k, rim.own, from, to)?
        } else {
            Vec::new()
        };
        for v in BTreeSet::from([x.start, x.end]) {
            if !rim_vertices.insert((side, v)) {
                continue;
            }
            if sampled != Some(span) {
                // The grid for vertex searches depends only on the stretch. Keep it
                // apart from `rode`, which starts Newton from the preceding section.
                let steps = roll.rim_steps(from, to);
                let step = (to - from) / steps as f64;
                contacts.clear();
                for m in 0..=steps {
                    contacts.push(roll.raw_section(from + step * m as f64, None)?.contact);
                }
                sampled = Some(span);
            }
            ts.extend(roll.passes(rim.k, rim.own, body.vertex(v).point, from, to, &contacts)?);
        }
        for t in ts {
            if (closed || (t > lo + margin && t < hi - margin))
                && !rode
                    .iter()
                    .any(|&r: &f64| (r - roll.wrap(t)).abs() <= margin)
            {
                rode.push(roll.wrap(t));
            }
        }
    }
    // The cuts: every crossing, and each inner vertex the blend does not run on through. It runs
    // on through a vertex where the chain is tangent and the sections lie square to the chain
    // about no exactly known pipe ([`Stretch`]), whatever faces its contacts lie on there: a
    // contact slid onto a far face is cut where it crosses the slide's edge, not at the chain's
    // vertex, and a cut there would end two segments in sections that agree only to the fit. The edges either side may name the blend differently, as two picked by
    // different pairs of faces do: the ball's contacts change face where they cross onto the
    // next, not at the chain's vertex, and each face is named for the pair its contacts touch
    // ([`Roll::names_over`]).
    let at_vertex_s = |i: usize| roll.links[(i + 1) % n].s0;
    let runs_on = |i: usize| {
        let (l, m) = (&roll.links[i], &roll.links[(i + 1) % n]);
        join && !spine
            && past == Past::Curve
            && roll.exact.is_none()
            && (tangent(l, false) + tangent(m, true)).norm() <= tol::TANGENT
    };
    // Where the blend may run on through any vertex, `join` shapes the cuts, as anchors or as
    // vertices run through; elsewhere the blend is made as it would be without it.
    if (0..inner).any(runs_on) {
        *joined = true;
    }
    // Where both contacts have crossed onto the faces of an end the blend dies out at while
    // chain vertices still lie between, the sections from the last crossing to the end are taken
    // along the chord between the ball's centres there ([`Chord`]), where the caller asks.
    let vertex_s: Vec<f64> = (0..inner).map(|i| roll.links[(i + 1) % n].s0).collect();
    for (w, end) in [roll.vanish[0], roll.vanish[1]].into_iter().enumerate() {
        let Some(end) = end else {
            continue;
        };
        let cuts = crossing.iter().flatten().flatten().copied();
        let cut = if w == 0 {
            cuts.fold(f64::INFINITY, f64::min)
        } else {
            cuts.fold(f64::NEG_INFINITY, f64::max)
        };
        let (lo, hi) = if w == 0 { (end.s, cut) } else { (cut, end.s) };
        if !cut.is_finite() || !vertex_s.iter().any(|&v| v > lo && v < hi) {
            continue;
        }
        chordable.set(true);
        if chord {
            // The ball at the crossing is the one the crossing was found with: sought afresh
            // by the chain, a second ball may be found there.
            let Some(&(_, centre)) = balls.iter().find(|x| x.0 == cut) else {
                continue;
            };
            let (from, to) = if w == 0 {
                (end.centre, centre)
            } else {
                (centre, end.centre)
            };
            roll.chords.push(Chord {
                lo,
                hi,
                from,
                to,
                link: if w == 0 { 0 } else { n - 1 },
            });
        }
    }
    let chorded = |t: f64| roll.chords.iter().any(|c| t > c.lo && t < c.hi);
    let mut anchors: Vec<f64> = crossing.iter().flatten().flatten().copied().collect();
    anchors.extend(
        (0..inner)
            .filter(|&i| !runs_on(i))
            .map(at_vertex_s)
            .filter(|&t| !chorded(t)),
    );
    anchors.extend(slid.iter().flatten().copied());
    anchors.extend(rode.iter().copied());
    anchors.extend(hops.iter().map(|h| h.at));
    // Run on straight, an open chain's own ends are cuts too: the sections' turning kinks there.
    if !closed && past == Past::Straight {
        anchors.extend([0.0, total]);
    }
    if closed && anchors.is_empty() {
        anchors.push(0.0);
    }
    // Near an end where the blend dies out the path's rate is ill found: it runs along the two
    // faces' normals' cross product, which closes to nothing there. A stretch that would run on
    // to such an end is cut short halfway from its last vertex to the end, and the blend runs on
    // from there in the raw parameter, in which nothing kinks.
    // The cuts made for the blend's parameter alone, and for nothing in the faces it touches.
    // A vertex a contact crosses onto its next face at, or slides or rides or hops at, is cut
    // for that too.
    let own: Vec<f64> = (crossing.iter().flatten().flatten().copied())
        .chain(slid.iter().flatten().copied())
        .chain(rode.iter().copied())
        .chain(hops.iter().map(|h| h.at))
        .collect();
    let mut parted: Vec<f64> = (0..inner)
        .filter(|&i| !runs_on(i))
        .map(at_vertex_s)
        .filter(|&t| !chorded(t))
        .filter(|&t| !own.iter().any(|&a| same_place(&roll, a, t)))
        .collect();
    for (w, end) in roll.vanish.iter().enumerate() {
        let Some(end) = end else {
            continue;
        };
        let beyond = |t: f64| {
            if w == 0 {
                anchors.iter().all(|&a| a > t)
            } else {
                anchors.iter().all(|&a| a < t)
            }
        };
        let nearest = (0..inner)
            .filter(|&i| runs_on(i))
            .map(at_vertex_s)
            .filter(|&t| beyond(t) && !chorded(t))
            .min_by(|a, b| (a - end.s).abs().total_cmp(&(b - end.s).abs()));
        if let Some(t) = nearest {
            anchors.push(0.5 * (t + end.s));
            parted.push(0.5 * (t + end.s));
        }
    }
    anchors.sort_by(f64::total_cmp);
    anchors.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * total.max(1.0));
    let near_anchor = |t: f64| {
        anchors
            .iter()
            .any(|&a| gap(t, a, total, closed) <= 1e-9 * total.max(1.0))
    };
    let free: Vec<f64> = (0..inner)
        .filter(|&i| runs_on(i))
        .map(at_vertex_s)
        .filter(|&t| !near_anchor(t) && !chorded(t))
        .collect();
    if !free.is_empty() {
        *joined = true;
        // Between consecutive cuts, round a closed chain; out to ±∞ past an open chain's first
        // and last.
        let spans: Vec<(f64, f64)> = if closed {
            (0..anchors.len())
                .map(|j| match anchors.get(j + 1) {
                    Some(&b) => (anchors[j], b),
                    None => (anchors[j], anchors[0] + total),
                })
                .collect()
        } else {
            let mut edges = vec![f64::NEG_INFINITY];
            edges.extend(&anchors);
            edges.push(f64::INFINITY);
            edges.windows(2).map(|w| (w[0], w[1])).collect()
        };
        let reach = match square {
            _ if closed => (0.0, total),
            Some((_, span)) => span,
            None => (end_lo(&roll, &ends, true), end_lo(&roll, &ends, false)),
        };
        let crossings: Vec<(f64, usize, usize)> = crossing
            .iter()
            .enumerate()
            .flat_map(|(i, c)| (0..2).filter_map(move |k| c[k].map(|t| (t, i, k))))
            .collect();
        let mut stretches = Vec::new();
        for (lo, hi) in spans {
            let mut inside: Vec<f64> = free
                .iter()
                .map(|&t| if closed && t < lo { t + total } else { t })
                .filter(|&t| t > lo && t < hi)
                .collect();
            inside.sort_by(f64::total_cmp);
            if !inside.is_empty() {
                stretches.push(stretch(&roll, lo, hi, &inside, reach, &crossings)?);
            }
        }
        roll.stretches = stretches;
        // The trims again, in the blend's parameter.
        if !closed {
            trims = trims_of(ctx, &roll, &mut ends)?;
        }
    }

    // From each end's vertex along its face's boundary, on each side, to the edge that side's
    // contact ends on: the edges passed over and the vertices between them go with the blend.
    // Where a contact has slid onto the face across a slide's edge by its end, it ends off the
    // end face's boundary: that side's edge of the end face runs on instead to where the slide's
    // edge meets the end face's surface, and the end is capped from there ([`Cap`]).
    let mut caps: Vec<[Option<Cap>; 2]> = Vec::with_capacity(ends.len());
    for (ti, e) in ends.iter().enumerate() {
        let mut pair = [None, None];
        for (k, cap) in pair.iter_mut().enumerate() {
            if !sliding {
                continue;
            }
            let own = roll.links[if e.onward < 0.0 { 0 } else { n - 1 }].faces[k];
            let sec = roll.section(trims[ti].s_at(k as f64), None)?;
            let Some(si) = roll
                .slides
                .iter()
                .position(|sl| sl.k == k && sl.own == own && sl.onto == sec.face[k])
            else {
                continue;
            };
            let p = trims[ti].curve.eval(k as f64);
            let x = body.edge(roll.slides[si].edge);
            let c = x.curve.as_ref().expect("a slide's edge has a curve");
            let g = |t: f64| e.side(c.eval(t));
            let steps = 64;
            let at = |m: usize| x.range.0 + (x.range.1 - x.range.0) * m as f64 / steps as f64;
            let mut best: Option<Point3> = None;
            for m in 0..steps {
                let (a, b) = (at(m), at(m + 1));
                let (ga, gb) = (g(a), g(b));
                if ga == 0.0 || ga.signum() != gb.signum() {
                    let q = c.eval(bracketed_root(a, b, ga, gb, |t| Ok(g(t)))?);
                    if best.is_none_or(|o| q.dist(p) < o.dist(p)) {
                        best = Some(q);
                    }
                }
            }
            let Some(q) = best else {
                return unsupported(
                    "whose contact ends on the next face, across an edge its end face never meets",
                );
            };
            *cap = Some(Cap { slide: si, at: q });
        }
        caps.push(pair);
    }
    let mut last: Vec<[(EdgeId, bool); 2]> = Vec::with_capacity(ends.len());
    let mut dropped_edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut dropped_vertices: BTreeSet<VertexId> = BTreeSet::new();
    // A passed junction's edge lies wholly under the strip, from the chain's vertex to the end the
    // slide edges share: it goes, and that end with it.
    for ps in &passes {
        dropped_edges.insert(ps.edge);
        dropped_vertices.insert(ps.vertex);
    }
    // A seam a side's contact never crosses, running from the chain's vertex to a pole the contact
    // passes on its far side, lies wholly under the strip with the pole: the seam goes, and the
    // pole with its degenerate edge, and the face closes over where they were.
    for i in 0..inner {
        for (k, crossed) in crossing[i].iter().enumerate() {
            let Some(j) = &roll.joints[i][k] else {
                continue;
            };
            if !j.seam || crossed.is_some() || passes.iter().any(|ps| ps.joint == i && ps.k == k) {
                continue;
            }
            let x = body.edge(j.edge);
            let far = if x.start == vertices[i] {
                x.end
            } else {
                x.start
            };
            let at_far: Vec<EdgeId> = body
                .edge_ids()
                .filter(|&d| d != j.edge && (body.edge(d).start == far || body.edge(d).end == far))
                .collect();
            if at_far.is_empty() || at_far.iter().any(|&d| body.edge(d).curve.is_some()) {
                return unsupported("whose contact never crosses onto the next face");
            }
            dropped_edges.insert(j.edge);
            dropped_edges.extend(at_far);
            dropped_vertices.insert(far);
        }
    }
    // A pocket's bevel can open the other wall past the tip. Search at most one
    // turn of its periodic rim so the two contacts stay on the same turn.
    let spline_reach = |s: &BSpline, (a, b): (f64, f64)| {
        if convex
            && past == Past::Curve
            && matches!(shape, Shape::Bevel { .. })
            && !shape.varies()
            && let Some(period) = s.period()
        {
            let span = b - a;
            let extra = span.min((period - span).max(0.0) / 2.0);
            (a - extra, b + extra)
        } else {
            (a, b)
        }
    };
    let mut trim_corners = BTreeMap::new();
    for (ti, e) in ends.iter().enumerate() {
        let mut found = Vec::with_capacity(2);
        for (k, cap) in caps[ti].iter().enumerate() {
            if cap.is_some() {
                found.push((e.edges[k], body.edge(e.edges[k]).start == e.vertex));
                continue;
            }
            let p = trims[ti].curve.eval(k as f64);
            let (mut edge, mut from) = (e.edges[k], e.vertex);
            let mut steps = 0;
            loop {
                let x = body.edge(edge);
                let c = x.curve.as_ref().expect("an end face's edge has a curve");
                let starts = x.start == from;
                let w = if starts { x.end } else { x.start };
                // The contact ends on this edge's far corner: the edge goes whole, and the trim
                // ends on the corner, which stays, as does the next edge round the end face.
                if w != from && p.dist(body.vertex(w).point) <= tol::LINEAR {
                    let onward: Vec<EdgeId> = at_vertex(w)
                        .into_iter()
                        .filter(|&next| next != edge && faces_of(next).contains(&e.face))
                        .collect();
                    let [next] = onward[..] else {
                        return unsupported(
                            "whose contact ends where its end face has no single next edge",
                        );
                    };
                    dropped_edges.insert(edge);
                    trim_corners.insert((ti, k), w);
                    found.push((next, body.edge(next).start == w));
                    break;
                }
                // The first edge's contact may lie past the vertex where the blend opens the face.
                let span = x.range.1 - x.range.0;
                let reach = match c {
                    Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) if steps == 0 => {
                        (x.range.0 - span, x.range.1 + span)
                    }
                    Curve::BSpline(s) if steps == 0 => spline_reach(s, x.range),
                    _ => x.range,
                };
                if let Ok(t) = nearest_param(c, p, reach) {
                    let inside = t >= x.range.0 - tol::LINEAR && t <= x.range.1 + tol::LINEAR;
                    // Where the end face turns past a half turn at the vertex, the blend opens it
                    // beyond the corner: its first edge runs on past the vertex to the contact.
                    let past = steps == 0 && if starts { t < x.range.0 } else { t > x.range.1 };
                    if (inside || past) && c.eval(t).dist(p) <= 10.0 * tol::LINEAR {
                        found.push((edge, starts));
                        break;
                    }
                }
                steps += 1;
                let onward: Vec<EdgeId> = at_vertex(w).into_iter().filter(|&o| o != edge).collect();
                let (&[next], true) = (onward.as_slice(), steps < 6) else {
                    return unsupported("whose contact ends past more of its end face than a run");
                };
                if !faces_of(next).contains(&e.face) {
                    return unsupported("whose contact ends off its end face");
                }
                dropped_edges.insert(edge);
                dropped_vertices.insert(w);
                (edge, from) = (next, w);
            }
        }
        last.push([found[0], found[1]]);
    }

    // Segment boundaries: the cuts, and an open chain's two ends past its trims. Running on along
    // its end edges' curves, an open chain's own ends are none: the blend runs on smoothly to the
    // trims, one face across each end. Running on straight, they are: the sections' turning kinks
    // there, which no one cubic follows.
    let mut cuts = anchors.clone();
    // The margin past the trim at `s` on end link `link`, `way` outward. A curve run on past its
    // end may bend tighter within it than the sections reach, as a Bézier's polynomial curls
    // where its parameter runs much slower than length: where the section at its end folds back
    // or does not settle, the margin is taken as that length along the curve, at the chain's
    // speed there, where that is shorter, and halved until the section at its end settles
    // without folding, its contacts where their faces' feet find them again, as the fit
    // measures them.
    let margin = |s: f64, link: usize, way: f64| {
        let settles = |m: f64| {
            let at = roll.place_in(link, s + way * m);
            let Ok(sec) = roll.section_at(at, None) else {
                return false;
            };
            let on = (0..2).all(|k| {
                let c = sec.contact[k];
                roll.foot_on(sec.face[k], c).0.dist(c) <= FIT * tol::LINEAR
            });
            on && matches!(roll.folds(at, &sec), Ok(false))
        };
        let mut m = 0.25 * roll.radius;
        if roll.past == Past::Straight || settles(m) {
            return m;
        }
        let speed = roll.chain_d2(roll.on(link, s)).1.norm();
        m = if speed > 1.0 { m / speed } else { 0.5 * m };
        for _ in 0..8 {
            if settles(m) {
                break;
            }
            m *= 0.5;
        }
        m
    };
    let (lo, hi) = match square {
        _ if closed => (0.0, total),
        Some((_, span)) => span,
        None => {
            let (s0, s1) = (end_lo(&roll, &ends, true), end_lo(&roll, &ends, false));
            (
                s0 - if roll.vanish[0].is_some() {
                    0.0
                } else {
                    margin(s0, 0, -1.0)
                },
                s1 + if roll.vanish[1].is_some() {
                    0.0
                } else {
                    margin(s1, n - 1, 1.0)
                },
            )
        }
    };
    if !closed {
        cuts.retain(|&t| t > lo && t < hi);
        cuts.push(lo);
        cuts.push(hi);
    }
    cuts.sort_by(f64::total_cmp);
    let close = |a: f64, b: f64| same_place(&roll, a, b);
    let mut bounds: Vec<f64> = Vec::new();
    for t in cuts {
        if !bounds.iter().any(|&b| close(t, b)) {
            bounds.push(t);
        }
    }
    // Each span between those bounds is fitted whole where its fit falls fast enough. Where it does
    // not, it is cut wherever the chain or a contact's face loses the smoothness the sections need
    // (see [`Roll::edge_knots`] and [`Roll::face_knots`]): each piece's rows are then C² at least,
    // and its fit falls at the third order or better. Those places are looked for only once the
    // whole span's fit has fallen too slowly: a contact may cross many knot lines of a finely
    // knotted face, each found by a search of its own, where the span fits whole. Where the blend
    // gives way to a known pipe, its fit only places the contacts, and is not cut.
    let edge_knots = if roll.exact.is_none() {
        roll.edge_knots()?
    } else {
        Vec::new()
    };
    let m0 = if closed {
        bounds.len()
    } else {
        bounds.len() - 1
    };
    let mut segments = Vec::with_capacity(m0);
    for j in 0..m0 {
        let a = bounds[j];
        let b = if j + 1 < bounds.len() {
            bounds[j + 1]
        } else {
            bounds[0] + total
        };
        // A segment whose section is the same all along, moved or turned, is its cylinder or
        // torus outright ([`piece`]): in a piece made as a solid of its own too
        // ([`tool::exact`]), where only a pipe about an ellipse is fitted with the rest.
        let whole = |p: &piece::Exact| square.is_none_or(|_| tool::exact(&p.piece));
        if let Some(p) = piece::exact_of(&roll, a, b).filter(whole) {
            segments.push(Segment {
                a,
                b,
                link: roll.link_at(0.5 * (a + b)),
                face: p.piece.face(),
                form: Form::Exact(Box::new(p)),
                pieces: Vec::new(),
            });
            continue;
        }
        if roll.exact.is_some() {
            segments.push(fit(&roll, a, b)?);
            continue;
        }
        // The whole span first, given up as soon as its fit falls too slowly; where it fits so,
        // it fits as it would given every sample count.
        if let Some(sg) = fit_or_slow(&roll, a, b, Fit::Whole)? {
            segments.push(sg);
            continue;
        }
        // The chain's knots are in its raw parameter, which is the blend's outside a stretch.
        // Inside one the blend's parameter is the centres' path's length, and the sections at a
        // length are the path's, whatever the chain's tangent: its knots kink them no more.
        let mut knots: Vec<f64> = Vec::new();
        if roll.stretch_of(0.5 * (a + b)).is_none() {
            knots.extend(edge_knots.iter().filter(|&&t| t > a && t < b));
        }
        knots.extend(roll.face_knots(a, b)?);
        knots.sort_by(f64::total_cmp);
        // A cut within [`KNOT_MERGE`] of another would leave a sliver of a face: there the other
        // stands for it, the section's loss of smoothness lying that near its end.
        let mut kept: Vec<(f64, Section)> = Vec::new();
        for t in [a, b] {
            kept.push((t, roll.section(t, None)?));
        }
        // (Every cut, none given way: the ones the fit is tried with first.)
        let mut every: Vec<f64> = Vec::new();
        for t in knots {
            if kept.iter().any(|&(k, _)| close(t, k)) {
                continue;
            }
            if !every.iter().any(|&k| close(t, k)) && !close(t, a) && !close(t, b) {
                every.push(t);
            }
            let sec = roll.section(t, None)?;
            let near = |o: &(f64, Section)| {
                (0..2).all(|k| o.1.contact[k].dist(sec.contact[k]) <= KNOT_MERGE)
            };
            if !kept.iter().any(near) {
                kept.push((t, sec));
            }
        }
        let mut knots: Vec<f64> = kept[2..].iter().map(|x| x.0).collect();
        knots.sort_by(f64::total_cmp);
        // A knot's loss of smoothness hard by a bound does cost the fit, where the contact's
        // path turns sharply at it: a ball's contact crossing the end of a wall's curved profile
        // a millionth before it crosses onto the next face leaves the fit that much times the
        // turn off. The pieces between a span's knots are one face, joined, so a piece that
        // narrow is no sliver of a face: every cut is kept where the pieces fit and join so,
        // and the near ones give way only where they do not.
        if every.len() > knots.len() {
            every.sort_by(f64::total_cmp);
            let mut from = a;
            let mut pieces = Vec::with_capacity(every.len() + 1);
            for &t in every.iter().chain([&b]) {
                match fit(&roll, from, t) {
                    Ok(piece) => pieces.push(piece),
                    Err(Error::Canceled) => return Err(Error::Canceled),
                    Err(_) => break,
                }
                from = t;
            }
            if pieces.len() == every.len() + 1
                && let Some(whole) = joined_pieces(&roll, &pieces.iter().collect::<Vec<_>>())
            {
                segments.push(whole);
                continue;
            }
        }
        // With nowhere to cut, the span's fit carries on through every sample count.
        if knots.is_empty() {
            segments.push(fit(&roll, a, b)?);
            continue;
        }
        let mut from = a;
        let mut pieces = Vec::with_capacity(knots.len() + 1);
        for t in knots.into_iter().chain([b]) {
            pieces.push(fit(&roll, from, t)?);
            from = t;
        }
        // The pieces are one face: a spline whose knots stand where they meet.
        match joined_pieces(&roll, &pieces.iter().collect::<Vec<_>>()) {
            Some(whole) => segments.push(whole),
            None => segments.extend(pieces),
        }
    }
    // A cut at a chain vertex the blend does not run on through, or halfway to an end it dies out
    // at, is made for the blend's parameter, which changes there, and for nothing in the faces:
    // the ball's contacts change face where they cross onto the next, a little way off the
    // vertex wherever the seam between two faces does not meet the chain square. So the
    // segments either side of such a cut that touch the same two faces, meeting on one section,
    // are one face, a spline whose knots stand where they meet, as the pieces between a span's
    // knots are: left apart, the stretch from the vertex to the crossing is a face of its own as
    // narrow as the seam leans, a sliver beside the face it belongs to.
    // Two closed-form segments are one where the piece over both is one ([`piece::exact_of`]).
    // Round a closed chain the last segment and the first meet at its start, and the one face
    // runs on past the chain's end by the first's length.
    let one = |before: &Segment, after: &Segment, lap: f64| -> Option<Segment> {
        if before.face != after.face {
            return None;
        }
        let (a, b) = (before.a, after.b + lap);
        match (before.exact(), after.exact()) {
            (Some(_), Some(_)) => piece::exact_of(&roll, a, b).map(|p| Segment {
                a,
                b,
                link: roll.link_at(0.5 * (a + b)),
                face: p.piece.face(),
                form: Form::Exact(Box::new(p)),
                pieces: Vec::new(),
            }),
            (None, None) if lap == 0.0 => joined_pieces(&roll, &[before, after]),
            // Round the chain's start the first segment's parameters are a lap behind the last's.
            (None, None) => {
                let later = |k: &[f64]| k.iter().map(|x| x + lap).collect::<Vec<f64>>();
                let surface = after.surface();
                let (ku, kv) = surface.knots();
                let moved = NurbsSurface::new(
                    surface.degrees(),
                    (later(ku), kv.to_vec()),
                    surface.counts(),
                    surface.control_points().to_vec(),
                    surface.weights().map(<[f64]>::to_vec),
                )
                .ok()?;
                let contact = after.contact();
                let curve = |c: &BSpline| {
                    BSpline::new(c.degree(), later(c.knots()), c.control_points().to_vec()).ok()
                };
                let on = Segment {
                    a: after.a + lap,
                    b: after.b + lap,
                    link: after.link,
                    face: after.face,
                    form: Form::Fitted {
                        surface: Box::new(moved),
                        contact: Box::new([curve(&contact[0])?, curve(&contact[1])?]),
                    },
                    pieces: after
                        .pieces
                        .iter()
                        .map(|&(a, b, n)| (a + lap, b + lap, n))
                        .collect(),
                };
                joined_pieces(&roll, &[before, &on])
            }
            _ => None,
        }
    };
    // A piece asked for cut at each vertex ([`tool::Spec::join`]) keeps every cut as an edge:
    // what it is cut and kept by afterwards runs along them.
    let whole_faces = square.is_none_or(|(spec, _)| spec.join);
    for &t in parted.iter().filter(|_| whole_faces) {
        let count = segments.len();
        if count < 2 {
            break;
        }
        let inside = (0..count - 1).find(|&j| close(segments[j].b, roll.wrap(t)));
        if let Some(j) = inside {
            if let Some(whole) = one(&segments[j], &segments[j + 1], 0.0) {
                segments.splice(j..=j + 1, [whole]);
            }
        } else if closed
            && close(segments[0].a, roll.wrap(t))
            && let Some(whole) = one(&segments[count - 1], &segments[0], total)
        {
            segments.pop();
            segments.remove(0);
            segments.push(whole);
        }
    }
    // The bounds, the segments' own.
    let mut bounds: Vec<f64> = segments.iter().map(|sg| sg.a).collect();
    if !closed {
        bounds.push(segments.last().expect("a segment").b);
    }
    let m = segments.len();
    let bound_index =
        |t: f64| -> Option<usize> { (0..bounds.len()).find(|&x| close(t, bounds[x])) };
    if let Some((spec, _)) = square {
        return tool::solid(ctx, &roll, &segments, names, spec);
    }

    // A trim that lies along a bound's arc, as where an end face stands square to a chain run on
    // straight and cut at its end, is that arc: the blend ends on the trim's edges there, and
    // nothing past the bound is kept, though the trim may lie within the tolerance beyond it.
    let along = |t: &Trim, b: f64| t.samples.iter().all(|&(_, s)| close(s, b));
    // Where each segment is kept: `s` from `lower(v)` to `upper(v)`.
    let start_trim = end_index(&ends, true).map(|ti| &trims[ti]);
    let end_trim = end_index(&ends, false).map(|ti| &trims[ti]);
    let bound_along = |t: &Trim| bounds.iter().copied().find(|&b| along(t, b));
    let kept_from = start_trim
        .and_then(bound_along)
        .unwrap_or(f64::NEG_INFINITY);
    let kept_to = end_trim.and_then(bound_along).unwrap_or(f64::INFINITY);
    let lower = |j: usize, v: f64| match start_trim {
        Some(t) => segments[j].a.max(t.s_at(v)).max(kept_from),
        None => segments[j].a,
    };
    let upper = |j: usize, v: f64| match end_trim {
        Some(t) => segments[j].b.min(t.s_at(v)).min(kept_to),
        None => segments[j].b,
    };
    let alive: Vec<bool> = (0..m)
        .map(|j| (0..=64).any(|i| upper(j, i as f64 / 64.0) > lower(j, i as f64 / 64.0) + 1e-9))
        .collect();

    // The rebuilt solid.
    let mut out = Brep::new();
    let mut gone: BTreeSet<VertexId> = vertices.iter().copied().collect();
    gone.extend(ends.iter().map(|e| e.vertex));
    gone.extend(dropped_vertices.iter().copied());
    gone.extend(hops.iter().map(|h| h.vertex));
    // On a torus pierced by this chain alone, both chart seams can
    // move. Put the new chart centre on the contact so a strip passing
    // over the old seam crossing leaves one inner loop.
    let mut charts = HashMap::default();
    if closed && roll.slides.is_empty() && roll.rims.is_empty() {
        for (k, &f) in segments[0].face.iter().enumerate() {
            let Surface::Torus(t) = &body.face(f).surface else {
                continue;
            };
            if t.major <= t.minor
                || body.face(f).reversed
                || !segments.iter().all(|s| s.face[k] == f)
            {
                continue;
            }
            let mut seams = BTreeSet::new();
            let only_chain = body
                .face(f)
                .loops
                .iter()
                .flat_map(|&l| &body.lp(l).coedges)
                .all(|&c| {
                    let e = body.coedge(c).edge;
                    if chain_edges.contains(&e) {
                        return true;
                    }
                    seams.insert(e);
                    matches!(
                        body.edge_uses(e),
                        &[a, b] if body.coedge_face(a) == body.coedge_face(b)
                    )
                });
            // Leave the old chart in place unless a contact passes
            // the far end of a seam along its circle.
            let mut past = false;
            for i in 0..inner {
                if let (Some(j), Some(s)) = (&roll.joints[i][k], crossing[i][k])
                    && seams.contains(&j.edge)
                {
                    let edge = body.edge(j.edge);
                    let Some(Curve::Circle(c)) = &edge.curve else {
                        continue;
                    };
                    let starts = edge.start == vertices[i];
                    let p = roll.section(s, None)?.contact[k];
                    let q = body
                        .vertex(if starts { edge.end } else { edge.start })
                        .point;
                    let forward = c.frame.z.cross(q - c.frame.origin);
                    let sign = if starts { 1. } else { -1. };
                    past |= (p - q).dot(forward) * sign > tol::LINEAR * c.radius
                        && edge.range.1 - edge.range.0 < PI;
                }
            }
            if !only_chain || !past {
                continue;
            }
            let mid = body
                .face(f)
                .surface
                .project(roll.section(bounds[0], None)?.contact[k]);
            let corner = mid - Vec2::new(PI, PI);
            if !matches!(
                face_domain(body, f).locate(body.face(f).surface.eval(corner.x, corner.y)),
                Where::Inside(_)
            ) {
                continue;
            }
            for e in seams {
                dropped_edges.insert(e);
                gone.extend([body.edge(e).start, body.edge(e).end]);
            }
            charts.insert(f, (k, corner));
        }
    }
    let mut vmap: Vec<Option<VertexId>> = vec![None; body.vertex_ids().count()];
    for w in body.vertex_ids() {
        if !gone.contains(&w) {
            let nw = out.add_vertex(body.vertex(w).point);
            out.set_vertex_tolerance(nw, body.vertex_tolerance(w));
            vmap[w.index()] = Some(nw);
        }
    }

    // Where a contact crosses a seam at the seam's far end, and no edge but a degenerate one meets
    // the seam there, as at a sphere's pole where its face closes, the seam lies wholly under the
    // strip and goes, and the contact runs through that end's vertex. Where another edge meets the
    // seam there, as a hole's rim the seam ends on, the contact touches that edge too, and that is
    // not built here.
    let mut seam_ends: Vec<VertexId> = Vec::new();
    for i in 0..inner {
        for (k, &crossed) in crossing[i].iter().enumerate() {
            if let (Some(j), Some(t)) = (&roll.joints[i][k], crossed)
                && j.seam
            {
                let x = body.edge(j.edge);
                let far = if x.start == vertices[i] {
                    x.end
                } else {
                    x.start
                };
                let p = roll.section(t, None)?.contact[k];
                let lone = body
                    .edge_ids()
                    .filter(|&d| d != j.edge && body.edge(d).curve.is_some())
                    .all(|d| body.edge(d).start != far && body.edge(d).end != far);
                if lone && p.dist(body.vertex(far).point) <= tol::LINEAR {
                    seam_ends.push(far);
                }
            }
        }
    }
    // Vertices on each segment's corners and on the trims, shared by position.
    // A vertex where the blend dies out, or where a trim ends on an end face's corner, stays, and
    // its contacts end on it; so does a rim's, which a riding contact runs through, and a seam's
    // far end a contact crosses the seam at.
    let mut pool: Vec<VertexId> = trim_corners
        .values()
        .copied()
        .chain(roll.vanish.iter().flatten().map(|end| end.vertex))
        .chain(
            roll.rims
                .iter()
                .flat_map(|r| [body.edge(r.edge).start, body.edge(r.edge).end]),
        )
        .chain(seam_ends.iter().copied())
        .filter_map(|w| vmap[w.index()])
        .collect();
    let mut vertex_at = |out: &mut Brep, p: Point3| -> VertexId {
        if let Some(&w) = pool
            .iter()
            .find(|&&w| out.vertex(w).point.dist(p) <= tol::LINEAR)
        {
            return w;
        }
        let w = out.add_vertex(p);
        pool.push(w);
        w
    };
    // The trims' curves, split where a segment's arc meets them.
    let mut trim_splits: Vec<BTreeSet<OrderedF64>> = vec![BTreeSet::new(); trims.len()];
    // Where each trim meets each bound's arc: (bound index, v).
    let mut meets: Vec<(usize, f64)> = Vec::new();
    for (ti, t) in trims.iter().enumerate() {
        let mut vs = vec![0.0, 1.0];
        for (bi, &b) in bounds.iter().enumerate() {
            if along(t, b) {
                continue;
            }
            for w in t.samples.windows(2) {
                let ((v0, s0), (v1, s1)) = (w[0], w[1]);
                if (s0 - b) * (s1 - b) < 0.0 {
                    // Exactly where the true trim meets the bound's arc, so the two share a vertex.
                    let g = |v: f64| Ok(roll.trim_at(&ends[ti], v, s0)? - b);
                    let v = bracketed_root(v0, v1, s0 - b, s1 - b, g)?;
                    vs.push(v);
                    meets.push((bi, v));
                }
            }
        }
        // The trim's own ends first, so a crossing a hair from either merges into it.
        vs[2..].sort_by(f64::total_cmp);
        for v in vs {
            let p = t.at(v);
            let near = |x: &OrderedF64| t.at(x.0).dist(p) <= 10.0 * tol::LINEAR;
            if !trim_splits[ti].iter().any(near) {
                trim_splits[ti].insert(OrderedF64(v));
            }
        }
    }
    let mut trim_edges: Vec<BTreeMap<OrderedF64, EdgeId>> = vec![BTreeMap::new(); trims.len()];
    for (ti, t) in trims.iter().enumerate() {
        let vs: Vec<f64> = trim_splits[ti].iter().map(|x| x.0).collect();
        for w in vs.windows(2) {
            let a = vertex_at(&mut out, t.at(w[0]));
            let b = vertex_at(&mut out, t.at(w[1]));
            let range = (t.grade.t(w[0]), t.grade.t(w[1]));
            let e = out.add_edge(Curve::BSpline(t.curve.clone()), range, a, b);
            trim_edges[ti].insert(OrderedF64(w[0]), e);
        }
    }
    // Each inner bound's arc, split where a trim crosses it, kept where some segment keeps it.
    // Where a segment either side is a closed-form piece, the arc is that piece's circle, and its
    // parameter curve on that segment's surface is known: the segment is kept with the arc.
    let mut arcs: Vec<Vec<Arc>> = vec![Vec::new(); bounds.len()];
    for (bi, &b) in bounds.iter().enumerate() {
        if trims.iter().any(|t| along(t, b)) {
            continue;
        }
        let owner = (0..m).find_map(|j| {
            let sg = &segments[j];
            let s = [sg.a, sg.b].into_iter().find(|&s| close(s, b))?;
            let ex = sg.exact()?;
            Some((j, ex.end(s), &ex.piece))
        });
        let sec = match owner {
            Some((_, t, p)) => p.section(t, roll.radius),
            None => roll.section(b, None)?,
        };
        let curve = sec.curve()?;
        let mut vs = vec![0.0, 1.0];
        let _ = b;
        for &(at, v) in &meets {
            let snapped = trim_splits
                .iter()
                .flatten()
                .map(|x| x.0)
                .find(|&x| (x - v).abs() <= 1e-6)
                .unwrap_or(v);
            if at == bi && snapped > 0.0 && snapped < 1.0 {
                vs.push(snapped);
            }
        }
        vs.sort_by(f64::total_cmp);
        for w in vs.windows(2) {
            let mid = 0.5 * (w[0] + w[1]);
            let kept_by = |j: usize| -> bool {
                alive[j] && lower(j, mid) < upper(j, mid) - 1e-9 && {
                    let (a, c) = (lower(j, mid), upper(j, mid));
                    close(a, b) || close(c, b)
                }
            };
            if !(0..m).any(kept_by) {
                continue;
            }
            let a = vertex_at(&mut out, curve.eval(w[0]));
            let c = vertex_at(&mut out, curve.eval(w[1]));
            // Where the blend dies out its section is a point, the pole the face closes on.
            if roll.vanish.iter().flatten().any(|end| close(end.s, b)) {
                arcs[bi].push((w[0], w[1], out.add_degenerate_edge(a, (w[0], w[1])), None));
                continue;
            }
            let e = match owner {
                Some((_, t, p)) => {
                    let (arc, range, _) = p.arc(t, roll.radius);
                    let at = |v: f64| match v {
                        0.0 => range.0,
                        1.0 => range.1,
                        _ => p.on_arc(t, roll.radius, curve.eval(v)),
                    };
                    out.add_edge(arc, (at(w[0]), at(w[1])), a, c)
                }
                None => out.add_edge(Curve::Nurbs(Box::new(curve.clone())), (w[0], w[1]), a, c),
            };
            arcs[bi].push((w[0], w[1], e, owner.map(|o| o.0)));
        }
    }
    // Each kept segment's two contact pieces. Where the ball stops at a corner rounded as it is
    // and only turns there ([`Roll::pivoted`]), its contact on the other side stays at one point
    // while the segment runs on: that piece is no edge, the segment's face a piece of the ball
    // whose two arcs meet at the point, and its side's face passes by the point.
    let mut pieces: Vec<[Option<EdgeId>; 2]> = vec![[None, None]; m];
    let mut poles: Vec<[bool; 2]> = vec![[false, false]; m];
    for j in 0..m {
        if !alive[j] {
            continue;
        }
        for (k, v) in [(0, 0.0), (1, 1.0)] {
            let (a, b) = (lower(j, v), upper(j, v));
            if b <= a + 1e-9 {
                continue;
            }
            // A piece's contact runs in its place, the fitted one in the blend's parameter.
            let (c, a, b) = match segments[j].exact() {
                Some(ex) => {
                    let (c, shift) = ex.piece.contact(k, roll.radius);
                    (c, ex.at_u(&roll, a)? - shift, ex.at_u(&roll, b)? - shift)
                }
                None => (Curve::BSpline(segments[j].contact()[k].clone()), a, b),
            };
            let va = vertex_at(&mut out, c.eval(a));
            let still = (1..=KNOT_STEPS).all(|i| {
                c.eval(a + (b - a) * i as f64 / KNOT_STEPS as f64)
                    .dist(c.eval(a))
                    <= tol::LINEAR
            });
            if still {
                poles[j][k] = true;
                continue;
            }
            let vb = vertex_at(&mut out, c.eval(b));
            pieces[j][k] = Some(out.add_edge(c, (a, b), va, vb));
        }
    }

    // The body's edges: each junction cut back to where its side's contact crosses it, each end
    // face's edges with the sides cut back to the contacts' ends.
    // Per edge, the point its start is cut back to and the point its end is.
    let mut cut_at: HashMap<EdgeId, [Option<Point3>; 2]> = HashMap::default();
    let mut cut = |e: EdgeId, starts: bool, p: Point3| -> Result<()> {
        let slot = &mut cut_at.entry(e).or_default()[if starts { 0 } else { 1 }];
        if slot.replace(p).is_some() {
            return unsupported("that cuts one end of an edge back twice");
        }
        Ok(())
    };
    for i in 0..inner {
        for (k, &crossed) in crossing[i].iter().enumerate() {
            if let (Some(j), Some(t)) = (&roll.joints[i][k], crossed) {
                if bound_index(t).is_none() {
                    return unsupported("whose crossing is not a segment's end");
                }
                let p = roll.section(t, None)?.contact[k];
                cut(j.edge, body.edge(j.edge).start == vertices[i], p)?;
            }
        }
    }
    for (ti, l) in last.iter().enumerate() {
        for (k, &(edge, starts)) in l.iter().enumerate() {
            if trim_corners.contains_key(&(ti, k)) {
                continue;
            }
            let p = match &caps[ti][k] {
                Some(cap) => cap.at,
                None => trims[ti].curve.eval(k as f64),
            };
            cut(edge, starts, p)?;
        }
    }
    // The edge between two far faces a contact hops over is cut back to the contact there.
    for h in &hops {
        if bound_index(h.at).is_none() {
            return unsupported("whose crossing is not a segment's end");
        }
        let p = roll.section(h.at, None)?.contact[h.k];
        cut(h.edge, body.edge(h.edge).start == h.vertex, p)?;
    }
    // Each slide's edge its contact crosses, or an end's cap reaches, split there: the pieces
    // between, under the strip, go with the blend. An end of the edge lies under the strip
    // where the contact hops over it, and clear of it otherwise: from a clear end the first
    // piece stays, and every other after it.
    let covered =
        |v: VertexId| hops.iter().any(|h| h.vertex == v) || passes.iter().any(|ps| ps.vertex == v);
    let mut events: Vec<Vec<Point3>> = vec![Vec::new(); roll.slides.len()];
    for (si, ts) in slid.iter().enumerate() {
        for &t in ts {
            if bound_index(t).is_none() {
                return unsupported("whose crossing is not a segment's end");
            }
            events[si].push(roll.section(t, None)?.contact[roll.slides[si].k]);
        }
    }
    for cap in caps.iter().flatten().flatten() {
        events[cap.slide].push(cap.at);
    }
    let mut split: HashMap<EdgeId, Vec<EdgeId>> = HashMap::default();
    for (si, sl) in roll.slides.iter().enumerate() {
        let x = body.edge(sl.edge);
        let under = [covered(x.start), covered(x.end)];
        if events[si].is_empty() && under == [false, false] {
            if onto_far[si] {
                return unsupported("whose contact lies on the next face all round a closed chain");
            }
            continue;
        }
        let c = x.curve.as_ref().expect("a slide's edge has a curve");
        let mut at: Vec<(f64, Option<Point3>)> = Vec::with_capacity(events[si].len() + 2);
        for &p in &events[si] {
            let t = nearest_param(c, p, x.range)?;
            if c.eval(t).dist(p) > tol::LINEAR {
                return unsupported(
                    "whose contact crosses onto the next face off the edge between",
                );
            }
            at.push((t, Some(p)));
        }
        at.sort_by(|a, b| a.0.total_cmp(&b.0));
        at.insert(0, (x.range.0, None));
        at.push((x.range.1, None));
        // The pieces stay and go by turns, and the last must end as the edge's own end does.
        if at.len().is_multiple_of(2) != (under[0] == under[1]) {
            return unsupported(
                "whose contact runs onto the next face and round the end of the edge between",
            );
        }
        let mut kept = Vec::with_capacity(at.len() / 2);
        for (i, w) in at.windows(2).enumerate() {
            if (i % 2 == 0) == under[0] {
                continue;
            }
            let ((ta, pa), (tb, pb)) = (w[0], w[1]);
            if tb - ta <= tol::LINEAR {
                return unsupported(
                    "whose contact crosses onto the next face at the end of the edge between",
                );
            }
            let va = match pa {
                Some(p) => Some(vertex_at(&mut out, p)),
                None => vmap[x.start.index()],
            };
            let vb = match pb {
                Some(p) => Some(vertex_at(&mut out, p)),
                None => vmap[x.end.index()],
            };
            let (Some(va), Some(vb)) = (va, vb) else {
                return unsupported("whose contact slides over an edge that ends on the chain");
            };
            kept.push(out.add_edge(c.clone(), (ta, tb), va, vb));
        }
        split.insert(sl.edge, kept);
    }
    // Each contact piece that rides a rim, and the rim's index: its contact lies on the rim's
    // edge, between the own face and the face across, and that face takes it in place of the
    // stretch of the edge it rides.
    let mut ridden: Vec<[Option<usize>; 2]> = vec![[None, None]; m];
    for j in 0..m {
        for k in 0..2 {
            if pieces[j][k].is_none() {
                continue;
            }
            let own = segments[j].face[k];
            if !roll.rims.iter().any(|r| r.k == k && r.own == own) {
                continue;
            }
            let mid = roll.section(0.5 * (segments[j].a + segments[j].b), None)?;
            if !roll.rides(k, own, &mid) {
                continue;
            }
            let q = mid.contact[k];
            ridden[j][k] = roll.rims.iter().position(|r| {
                let x = body.edge(r.edge);
                r.k == k
                    && r.own == own
                    && x.curve.as_ref().is_some_and(|c| {
                        nearest_param(c, q, x.range).is_ok_and(|t| {
                            c.eval(t.clamp(x.range.0, x.range.1)).dist(q) <= tol::LINEAR
                        })
                    })
            });
            if ridden[j][k].is_none() {
                return unsupported("whose contact rides off every rim of its face");
            }
        }
    }
    // Each rim a contact rides, split where the riding starts and stops and where it passes the
    // rim's own vertices: the pieces ridden go, the pieces between stay.
    let mut rims_split: Vec<usize> = Vec::new();
    for (ri, rim) in roll.rims.iter().enumerate() {
        let riders: Vec<EdgeId> = (0..m)
            .filter(|&j| ridden[j][rim.k] == Some(ri))
            .filter_map(|j| pieces[j][rim.k])
            .collect();
        if riders.is_empty() {
            continue;
        }
        let x = body.edge(rim.edge);
        let c = x.curve.as_ref().expect("a rim has a curve");
        let mut ts: Vec<f64> = vec![x.range.0, x.range.1];
        for &e in &riders {
            for v in [out.edge(e).start, out.edge(e).end] {
                let p = out.vertex(v).point;
                let t = nearest_param(c, p, x.range)?.clamp(x.range.0, x.range.1);
                if c.eval(t).dist(p) > tol::LINEAR {
                    return unsupported("whose contact leaves a rim off its edge");
                }
                ts.push(t);
            }
        }
        ts.sort_by(f64::total_cmp);
        ts.dedup_by(|b, a| c.eval(*a).dist(c.eval(*b)) <= tol::LINEAR);
        // A piece is ridden where a riding contact runs along it, at its middle.
        let rides_at = |out: &Brep, q: Point3| {
            riders.iter().any(|&e| {
                let ex = out.edge(e);
                let cv = ex.curve.as_ref().expect("a contact has a curve");
                nearest_param(cv, q, ex.range).is_ok_and(|t| {
                    cv.eval(t.clamp(ex.range.0, ex.range.1)).dist(q) <= 10.0 * tol::LINEAR
                })
            })
        };
        let mut kept = Vec::new();
        for w in ts.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            if c.eval(ta).dist(c.eval(tb)) <= tol::LINEAR || rides_at(&out, c.eval(0.5 * (ta + tb)))
            {
                continue;
            }
            // The edge's own ends keep its vertices; the cuts take the contact's there.
            let va = if ta == x.range.0 {
                vmap[x.start.index()]
            } else {
                Some(vertex_at(&mut out, c.eval(ta)))
            };
            let vb = if tb == x.range.1 {
                vmap[x.end.index()]
            } else {
                Some(vertex_at(&mut out, c.eval(tb)))
            };
            let (Some(va), Some(vb)) = (va, vb) else {
                return unsupported("whose contact rides a rim that ends on the chain");
            };
            kept.push(out.add_edge(c.clone(), (ta, tb), va, vb));
        }
        split.insert(rim.edge, kept);
        rims_split.push(ri);
    }
    // Each cap's edge, from where the slide's edge meets the end face's surface to the contact's
    // end, along the curve the end face's surface cuts the slide's far face in; and whether it
    // runs that way along the curve's parameter.
    let mut cap_edges: Vec<[Option<(EdgeId, bool)>; 2]> = vec![[None, None]; caps.len()];
    for (ti, pair) in caps.iter().enumerate() {
        for (k, cap) in pair.iter().enumerate() {
            let Some(cap) = cap else {
                continue;
            };
            let p = trims[ti].curve.eval(k as f64);
            let far = roll.surface(roll.slides[cap.slide].onto);
            let (curve, tq, tp) = met_through(&ends[ti].surface, far, cap.at, p, roll.radius)?;
            let (vq, vp) = (vertex_at(&mut out, cap.at), vertex_at(&mut out, p));
            cap_edges[ti][k] = Some(if tq < tp {
                (out.add_edge(curve, (tq, tp), vq, vp), true)
            } else {
                (out.add_edge(curve, (tp, tq), vp, vq), false)
            });
        }
    }
    // Whether an end face's loop comes to the blend's end along its edge with side `k`, and
    // leaves it along the other's.
    let comes_in = |ti: usize, k: usize| {
        let (edge, starts) = last[ti][k];
        body.face(ends[ti].face).loops.iter().any(|&lp| {
            body.lp(lp).coedges.iter().any(|&c| {
                let co = body.coedge(c);
                co.edge == edge && co.reversed == starts
            })
        })
    };
    // The faces either side of a split edge are put together again from their edges' ends.
    let stitched: BTreeSet<FaceId> = roll
        .slides
        .iter()
        .filter(|sl| split.contains_key(&sl.edge))
        .flat_map(|sl| [sl.own, sl.onto])
        .chain(
            rims_split
                .iter()
                .flat_map(|&ri| [roll.rims[ri].own, roll.rims[ri].other]),
        )
        .collect();
    let mut emap: Vec<Option<EdgeId>> = vec![None; body.edge_ids().count()];
    for e in body.edge_ids() {
        if chain_edges.contains(&e) || dropped_edges.contains(&e) || split.contains_key(&e) {
            continue;
        }
        let x = body.edge(e);
        let Some(c) = x.curve.clone() else {
            let Some(w) = vmap[x.start.index()] else {
                return unsupported("through a pole at a chain vertex");
            };
            let ne = out.add_degenerate_edge(w, x.range);
            out.set_edge_tolerance(ne, body.edge_tolerance(e));
            emap[e.index()] = Some(ne);
            continue;
        };
        let mut range = x.range;
        let (mut na, mut nb) = (vmap[x.start.index()], vmap[x.end.index()]);
        if let Some(&[at_start, at_end]) = cut_at.get(&e) {
            // An edge may run on past its end to a contact, where the blend opens its face.
            let span = x.range.1 - x.range.0;
            let reach = match c {
                Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => {
                    (x.range.0 - span, x.range.1 + span)
                }
                Curve::BSpline(ref s) => spline_reach(s, x.range),
                _ => x.range,
            };
            if let Some(p) = at_start {
                range.0 = nearest_param(&c, p, reach)?;
                na = Some(vertex_at(&mut out, p));
            }
            if let Some(p) = at_end {
                range.1 = nearest_param(&c, p, reach)?;
                nb = Some(vertex_at(&mut out, p));
            }
            let off =
                |t: f64, p: Option<Point3>| p.is_some_and(|p| c.eval(t).dist(p) > tol::LINEAR);
            if off(range.0, at_start) || off(range.1, at_end) {
                return unsupported("that cuts an edge to a point off its curve");
            }
            if range.1 - range.0 <= tol::LINEAR {
                // Cut from one end to its other end, the edge lies wholly under the strip, as a
                // wall's seam does where the wall is lower than the radius and the contact rides
                // its foot all round. Where the blend takes every other edge of each of its faces
                // too, the chain's, a rim ridden whole or an edge dropped, those faces go whole,
                // and the edge with them, as a passed junction's edge goes. A face that keeps an
                // edge would be left open where the edge was, so that is still refused.
                let other = match (at_start, at_end) {
                    (Some(p), None) => Some((p, x.end)),
                    (None, Some(p)) => Some((p, x.start)),
                    _ => None,
                };
                let taken = |d: EdgeId| {
                    d == e
                        || chain_edges.contains(&d)
                        || dropped_edges.contains(&d)
                        || split.get(&d).is_some_and(|kept| kept.is_empty())
                };
                let faces_go = body.edge_uses(e).iter().all(|&u| {
                    body.face(body.coedge_face(u)).loops.iter().all(|&lp| {
                        body.lp(lp)
                            .coedges
                            .iter()
                            .all(|&c| taken(body.coedge(c).edge))
                    })
                });
                // A seam the contact crosses at its far end, as at a sphere's pole, has its face
                // on both sides: it goes, and the face closes over where it was. A seam cut back
                // to the vertex of a rim ridden through it also goes: both
                // sides of that rim are stitched afresh, with the riding
                // contact already sharing the rim vertex.
                let seam = matches!(body.edge_uses(e), &[a, b] if body.coedge_face(a) == body.coedge_face(b));
                let ridden_through = |w: VertexId| {
                    let Some(v) = vmap[w.index()] else {
                        return false;
                    };
                    let mut incident = 0;
                    for (j, pair) in ridden.iter().enumerate() {
                        for (k, ri) in pair.iter().enumerate() {
                            if let Some(ri) = ri
                                && let Some(edge) = pieces[j][k]
                                && body.coedge_face(body.edge_uses(e)[0]) == roll.rims[*ri].own
                            {
                                let x = out.edge(edge);
                                incident += usize::from(x.start == v) + usize::from(x.end == v);
                            }
                        }
                    }
                    incident == 2
                };
                if let Some((p, w)) = other
                    && p.dist(body.vertex(w).point) <= tol::LINEAR
                    && (faces_go || seam && (seam_ends.contains(&w) || ridden_through(w)))
                {
                    dropped_edges.insert(e);
                    continue;
                }
                return unsupported("that cuts an edge back past its other end");
            }
        }
        let (Some(na), Some(nb)) = (na, nb) else {
            return unsupported("along an edge whose vertex another edge ends on");
        };
        let ne = out.add_edge(c, range, na, nb);
        out.set_edge_tolerance(ne, body.edge_tolerance(e));
        emap[e.index()] = Some(ne);
    }

    // The body's faces: each run of chain edges swapped for the contact pieces on that face, and
    // each end face's corner swapped for its trim curve.
    let mut fmap: Vec<Option<FaceId>> = vec![None; body.face_ids().count()];
    for f in body.face_ids() {
        let face = body.face(f);
        // Made with its first loop: a face whose every edge the blend takes, its whole strip
        // under it, as a rim's under earlier rounds wider than the strip of flat between them
        // and the rim, keeps none, and goes.
        let mut nf: Option<FaceId> = None;
        let mut made = |out: &mut Brep| {
            *nf.get_or_insert_with(|| {
                out.add_face(
                    face.surface.clone(),
                    face.reversed,
                    face.names.iter().cloned(),
                )
            })
        };
        let end_here: Vec<usize> = (0..ends.len()).filter(|&t| ends[t].face == f).collect();
        let push_new = |specs: &mut Vec<CoedgeSpec>,
                        hint: &mut Option<Vec2>,
                        out: &Brep,
                        e: EdgeId,
                        reversed: bool| {
            let x = out.edge(e);
            let curve = x.curve.as_ref().expect("a new edge has a curve");
            let (ta, tb) = if reversed {
                (x.range.1, x.range.0)
            } else {
                (x.range.0, x.range.1)
            };
            let start = curve.eval(ta);
            let seed = match *hint {
                Some(h) => face.surface.project_near(start, h),
                None => face.surface.project(start),
            };
            // At a pole the surface's parameter round it says nothing of where the edge leaves,
            // and the coedge before, come to the pole, nothing of which turn: the edge lies
            // within one period of the face between the seam's crossings, so it takes that from
            // its own first step, in the surface's own period.
            let (_, su, sv) = face.surface.d1(seed.x, seed.y);
            let seed = if su.norm().min(sv.norm()) <= tol::LINEAR {
                let first = face.surface.project(curve.eval(ta + (tb - ta) / 32.0));
                face.surface.project_near(start, first)
            } else {
                seed
            };
            let mut uv = seed;
            for q in 1..=32 {
                let t = ta + (tb - ta) * q as f64 / 32.0;
                uv = face.surface.project_near(curve.eval(t), uv);
            }
            *hint = Some(uv);
            specs.push(CoedgeSpec {
                edge: e,
                reversed,
                pcurve: PCurve::Projected { seed },
            });
        };
        // The body's coedge `c` on its edge as copied, `ne`: the whole edge, cut back or run on,
        // or a piece of it.
        let push_old = |specs: &mut Vec<CoedgeSpec>,
                        hint: &mut Option<Vec2>,
                        out: &Brep,
                        c: CoedgeId,
                        ne: EdgeId| {
            let co = body.coedge(c);
            let x = out.edge(ne);
            let (from, to) = if co.reversed {
                (x.end, x.start)
            } else {
                (x.start, x.end)
            };
            let orig = body.edge(co.edge);
            let orig_end = if co.reversed {
                orig.range.0
            } else {
                orig.range.1
            };
            let end_uv = body.coedge_uvs(c, &[orig_end])[0];
            let pcurve = match &co.pcurve {
                PCurve::Projected { seed } => PCurve::Projected {
                    seed: face.surface.project_near(out.vertex(from).point, *seed),
                },
                other => other.clone(),
            };
            specs.push(CoedgeSpec {
                edge: ne,
                reversed: co.reversed,
                pcurve,
            });
            *hint = Some(face.surface.project_near(out.vertex(to).point, end_uv));
        };
        if let Some(&(k, corner)) = charts.get(&f) {
            let Surface::Torus(t) = &face.surface else {
                unreachable!()
            };
            let id = made(&mut out);
            let (u, v) = (corner.x, corner.y);
            let tip = out.add_vertex(face.surface.eval(u, v));
            let radial = t.frame.radial(u);
            let circle = |out: &mut Brep, frame, radius| {
                out.add_edge(Curve::Circle(Circle { frame, radius }), (0., TAU), tip, tip)
            };
            let a = circle(
                &mut out,
                Frame::new(
                    t.frame.origin + t.frame.z * (t.minor * v.sin()),
                    t.frame.z,
                    radial,
                )?,
                t.major + t.minor * v.cos(),
            );
            let b = circle(
                &mut out,
                Frame::new(
                    t.frame.origin + radial * t.major,
                    radial.cross(t.frame.z),
                    radial * v.cos() + t.frame.z * v.sin(),
                )?,
                t.minor,
            );
            let x = Vec2::new(1., 0.);
            let y = Vec2::new(0., 1.);
            let side = |edge, reversed, origin, dir| CoedgeSpec {
                edge,
                reversed,
                pcurve: PCurve::Affine { origin, dir },
            };
            out.add_loop(
                id,
                vec![
                    side(a, false, corner, x),
                    side(b, false, corner + x * TAU, y),
                    side(a, true, corner + y * TAU, x),
                    side(b, true, corner, y),
                ],
            );
            let mut specs = Vec::new();
            let mut hint = Some(corner + Vec2::new(PI, PI));
            for i in 0..m {
                let Some(e) = pieces[if k == 0 { i } else { m - 1 - i }][k] else {
                    return unsupported("with an incomplete torus contact");
                };
                push_new(&mut specs, &mut hint, &out, e, k == 1);
            }
            out.add_loop(id, specs);
            fmap[f.index()] = Some(id);
            continue;
        }
        if stitched.contains(&f) {
            // A face a slide's edge or a ridden rim is split on: its loops are walked afresh from
            // every edge it keeps or gains, each with the body's coedge it copies, by the
            // vertices they share. The own face's strip reaches its boundary there, joining the
            // chain's loop to the slide's or the rim's; the far face gains the contact on it and
            // each cap's edge, and the face across a rim the contact that rides it.
            if !end_here.is_empty() {
                return unsupported("whose contact slides onto an end's face");
            }
            let mut parts: Vec<(EdgeId, bool, Option<CoedgeId>)> = Vec::new();
            for &lp in &face.loops {
                for &c in &body.lp(lp).coedges {
                    let co = body.coedge(c);
                    if chain_edges.contains(&co.edge) || dropped_edges.contains(&co.edge) {
                        continue;
                    }
                    match split.get(&co.edge) {
                        Some(kept) => parts.extend(kept.iter().map(|&e| (e, co.reversed, Some(c)))),
                        None => {
                            let ne = emap[co.edge.index()].expect("every other edge is copied");
                            parts.push((ne, co.reversed, Some(c)));
                        }
                    }
                }
            }
            for (j, pair) in pieces.iter().enumerate() {
                for (k, piece) in pair.iter().enumerate() {
                    let on = match ridden[j][k] {
                        Some(ri) => roll.rims[ri].other,
                        None => segments[j].face[k],
                    };
                    if let Some(e) = *piece
                        && on == f
                    {
                        parts.push((e, k == 1, None));
                    }
                }
            }
            // A cap's edge runs on the far face against its use on the end face.
            for (ti, pair) in caps.iter().enumerate() {
                for (k, cap) in pair.iter().enumerate() {
                    if let (Some(cap), Some((e, forward))) = (cap, cap_edges[ti][k])
                        && roll.slides[cap.slide].onto == f
                    {
                        parts.push((e, forward == comes_in(ti, k), None));
                    }
                }
            }
            let from = |x: &(EdgeId, bool, Option<CoedgeId>)| {
                let e = out.edge(x.0);
                if x.1 { e.end } else { e.start }
            };
            let to = |x: &(EdgeId, bool, Option<CoedgeId>)| {
                let e = out.edge(x.0);
                if x.1 { e.start } else { e.end }
            };
            let mut leaving: HashMap<VertexId, Vec<usize>> = HashMap::default();
            for (i, x) in parts.iter().enumerate() {
                leaving.entry(from(x)).or_default().push(i);
            }
            // The coedge after `c` in its loop of the body.
            let after = |c: CoedgeId| {
                let cs = &body.lp(body.coedge(c).lp).coedges;
                let i = cs
                    .iter()
                    .position(|&x| x == c)
                    .expect("a coedge of its loop");
                cs[(i + 1) % cs.len()]
            };
            // Where more than one edge leaves a vertex, as a seam does beside a closed edge
            // through it, the loop goes on as the body's did: to what is kept of the coedge after
            // the one it came along; else, where nothing of that coedge is kept, to an edge the
            // blend made, the contact that took the place of what it rode or crossed, as of a
            // closed rim ridden all round, whose seam's two uses would otherwise close on each
            // other at its vertex; else it closes; else an edge the blend made; else any.
            let pick = |at: usize, first: usize, walked: &[bool]| -> Option<usize> {
                let free: Vec<usize> = leaving
                    .get(&to(&parts[at]))
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&i| i == first || !walked[i])
                    .collect();
                let kept = parts[at].2.map(after);
                let made = || free.iter().copied().find(|&i| parts[i].2.is_none());
                let gone = kept.is_some_and(|c| parts.iter().all(|x| x.2 != Some(c)));
                free.iter()
                    .copied()
                    .find(|&i| kept.is_some() && parts[i].2 == kept)
                    .or_else(|| if gone { made() } else { None })
                    .or_else(|| free.contains(&first).then_some(first))
                    .or_else(made)
                    .or_else(|| free.first().copied())
            };
            let mut walked = vec![false; parts.len()];
            let mut loops: Vec<Vec<usize>> = Vec::new();
            for first in 0..parts.len() {
                if walked[first] {
                    continue;
                }
                let mut lp = Vec::new();
                let mut at = first;
                loop {
                    walked[at] = true;
                    lp.push(at);
                    match pick(at, first, &walked) {
                        Some(next) if next == first => break,
                        Some(next) => at = next,
                        None => {
                            return unsupported(
                                "whose contact slides over an edge and leaves its faces open",
                            );
                        }
                    }
                }
                // From an edge the body had, whose parameters on the face are known.
                if let Some(known) = lp.iter().position(|&i| parts[i].2.is_some()) {
                    lp.rotate_left(known);
                }
                loops.push(lp);
            }
            // The outer loop is the one that keeps an edge of the outer loop.
            let outer = |lp: &Vec<usize>| {
                lp.iter().any(|&i| {
                    parts[i]
                        .2
                        .is_some_and(|c| body.coedge(c).lp == face.loops[0])
                })
            };
            loops.sort_by_key(|lp| !outer(lp));
            for lp in loops {
                let mut specs: Vec<CoedgeSpec> = Vec::new();
                let mut hint: Option<Vec2> = None;
                for i in lp {
                    let (e, reversed, old) = parts[i];
                    match old {
                        // A retained part of a ridden rim can begin a
                        // full turn from the original edge's seed. Follow
                        // the part itself from the preceding contact.
                        Some(c)
                            if split.contains_key(&body.coedge(c).edge)
                                && face.surface.u_period().is_some() =>
                        {
                            if hint.is_none() {
                                let range = out.edge(e).range;
                                hint = Some(
                                    body.coedge_uvs(c, &[if reversed { range.1 } else { range.0 }])
                                        [0],
                                );
                            }
                            push_new(&mut specs, &mut hint, &out, e, reversed);
                        }
                        Some(c) => push_old(&mut specs, &mut hint, &out, c, e),
                        None => push_new(&mut specs, &mut hint, &out, e, reversed),
                    }
                }
                let id = made(&mut out);
                out.add_loop(id, specs);
            }
            fmap[f.index()] = nf;
            continue;
        }
        for &lp in &face.loops {
            let coedges = &body.lp(lp).coedges;
            let is_chain = |c: CoedgeId| chain_edges.contains(&body.coedge(c).edge);
            let first = coedges.iter().position(|&c| !is_chain(c)).unwrap_or(0);
            let order: Vec<CoedgeId> = (0..coedges.len())
                .map(|i| coedges[(first + i) % coedges.len()])
                .collect();
            let mut specs: Vec<CoedgeSpec> = Vec::new();
            let mut hint: Option<Vec2> = None;
            let runs = (0..order.len())
                .filter(|&x| is_chain(order[x]) && (x == 0 || !is_chain(order[x - 1])))
                .count();
            let mut i = 0;
            while i < order.len() {
                let c = order[i];
                if dropped_edges.contains(&body.coedge(c).edge) {
                    i += 1;
                    continue;
                }
                if !is_chain(c) {
                    let co = body.coedge(c);
                    let ne = emap[co.edge.index()].expect("every other edge is copied");
                    push_old(&mut specs, &mut hint, &out, c, ne);
                    // At an end face's corner, its trim curve runs from this edge to the next.
                    for &t in &end_here {
                        // The walked-to edge on side k, cut where this coedge now ends.
                        let k = last[t]
                            .iter()
                            .position(|&(x, starts)| x == co.edge && starts == co.reversed);
                        let Some(k) = k else {
                            continue;
                        };
                        // From side k's contact end (v = k) to the other's.
                        let mut run: Vec<(EdgeId, bool)> =
                            trim_edges[t].values().map(|&te| (te, false)).collect();
                        if k == 1 {
                            run.reverse();
                            for r in &mut run {
                                r.1 = true;
                            }
                        }
                        // Round a cap, the end face's boundary leaves its edge with the side's
                        // own face along the cap's edge to the contact's end, and comes back
                        // from the other contact's end the same way.
                        if let Some((ce, forward)) = cap_edges[t][k] {
                            run.insert(0, (ce, !forward));
                        }
                        if let Some((ce, forward)) = cap_edges[t][1 - k] {
                            run.push((ce, forward));
                        }
                        for (te, rev) in run {
                            push_new(&mut specs, &mut hint, &out, te, rev);
                        }
                    }
                    i += 1;
                    continue;
                }
                let co = body.coedge(c);
                let li = roll
                    .links
                    .iter()
                    .position(|l| l.edge == co.edge)
                    .expect("a chain edge");
                let k = (0..2)
                    .find(|&k| roll.links[li].faces[k] == f)
                    .expect("a chain edge's face is one of its sides");
                let along = k == 0;
                let mut run = 0;
                while i + run < order.len() && is_chain(order[i + run]) {
                    run += 1;
                }
                let mut mine: Vec<usize> = (0..m)
                    .filter(|&j| {
                        (pieces[j][k].is_some() || poles[j][k]) && segments[j].face[k] == f
                    })
                    .collect();
                // A loop the chain passes through more than once (a closed chain across the
                // face's seam) takes for each run only the contact between the crossings at its
                // ends.
                if runs > 1 {
                    let links: BTreeSet<usize> = order[i..i + run]
                        .iter()
                        .map(|&c| {
                            let e = body.coedge(c).edge;
                            roll.links
                                .iter()
                                .position(|l| l.edge == e)
                                .expect("a chain edge")
                        })
                        .collect();
                    let n = roll.links.len();
                    let in_run = |x: usize| links.contains(&x);
                    let before = |x: usize| (closed || x > 0).then(|| (x + n - 1) % n);
                    let after = |x: usize| (closed || x + 1 < n).then_some(x);
                    let first = *links
                        .iter()
                        .find(|&&x| before(x).is_none_or(|b| !in_run(b)))
                        .expect("a run has a first link");
                    let last = *links
                        .iter()
                        .find(|&&x| after(x).is_none_or(|a| !in_run((a + 1) % n)))
                        .expect("a run has a last link");
                    let from = before(first)
                        .and_then(|vi| crossing[vi][k])
                        .unwrap_or_else(|| roll.blend_at(roll.links[first].s0));
                    let to = after(last)
                        .and_then(|vi| crossing[vi][k])
                        .unwrap_or_else(|| {
                            roll.blend_at(roll.links[last].s0 + roll.links[last].len)
                        });
                    let span = roll.wrap(to - from);
                    mine.retain(|&j| {
                        let past = roll.wrap(0.5 * (segments[j].a + segments[j].b) - from);
                        past >= 0.0 && past < span
                    });
                }
                if closed
                    && let Some(gap) = (0..mine.len()).find(|&x| {
                        let (p, q) = (mine[x], mine[(x + 1) % mine.len()]);
                        (p + 1) % m != q
                    })
                {
                    let len = mine.len();
                    mine.rotate_left((gap + 1) % len);
                }
                if mine.windows(2).any(|w| (w[0] + 1) % m != w[1]) {
                    return unsupported("whose contact leaves a face and comes back to it");
                }
                // A closed chain's contact all round the face starts where the loop's run does:
                // the chain's own start may lie on a later edge of the run. Where the face's seam
                // meets the run's first vertex, the contact starts where it crosses the seam,
                // which lies off that vertex wherever the section there is not square to the seam.
                if closed && runs == 1 && mine.len() == m {
                    let l = &roll.links[li];
                    let n = roll.links.len();
                    let joint = if along { (li + n - 1) % n } else { li };
                    // The crossing is a cut, where the blend's parameter and the chain's agree;
                    // the vertex, where the blend may run on through it, is mapped to the blend's.
                    let raw = roll.wrap(if along { l.s0 } else { l.s0 + l.len });
                    let start = roll.blend_at(crossing[joint][k].unwrap_or(raw));
                    let close = |a: f64| {
                        let d = roll.wrap(a - start);
                        d.min(roll.total - d) <= 1e-9 * (1.0 + roll.total)
                    };
                    if let Some(p) = mine.iter().position(|&j| close(segments[j].a)) {
                        mine.rotate_left(p);
                    }
                }
                if !along {
                    mine.reverse();
                }
                for j in mine {
                    if poles[j][k] {
                        continue;
                    }
                    let e = pieces[j][k].expect("filtered above");
                    push_new(&mut specs, &mut hint, &out, e, !along);
                }
                i += run;
            }
            let id = made(&mut out);
            out.add_loop(id, specs);
        }
        fmap[f.index()] = nf;
    }

    // The segments' faces: side 0's contact against its use there, then round by the arcs and
    // trims at its start, side 1's contact, and the arcs and trims at its end. On a fitted
    // surface each contact runs along `u` at its `v`, each arc along `v` at its `u`; on a
    // closed-form piece each runs along its own parameter line ([`piece::Piece`]).
    let mut blends = Vec::with_capacity(m);
    for (j, sg) in segments.iter().enumerate() {
        if !alive[j] {
            continue;
        }
        let named = roll.names_over(sg, names);
        let row = |k: usize, e: EdgeId, reversed: bool, out: &Brep| match sg.exact() {
            Some(ex) => ex.piece.row(k, &|| {
                let x = out.edge(e);
                let t = if reversed { x.range.1 } else { x.range.0 };
                let p = x.curve.as_ref().expect("a contact's curve").eval(t);
                ex.piece.uv(p, ex.end(if reversed { sg.b } else { sg.a }))
            }),
            None => PCurve::Affine {
                origin: Vec2::new(0.0, k as f64),
                dir: Vec2::new(1.0, 0.0),
            },
        };
        // An arc's parameter curve: along `v` at `u` on a fitted surface, made from that
        // surface's own section; on a piece, made from the piece's own circle, its parameter
        // line; and otherwise found by projection, the arc being a neighbour's.
        let at_u = |u: f64, mine: bool, seed: &dyn Fn() -> Vec2| match sg.exact() {
            Some(ex) if mine && !ex.piece.projected() => ex.piece.arc(ex.end(u), roll.radius).2,
            None if mine => PCurve::Affine {
                origin: Vec2::new(u, 0.0),
                dir: Vec2::new(0.0, 1.0),
            },
            _ => PCurve::Projected { seed: seed() },
        };
        // A closed-form piece's natural normal points away from its spine, the centres: out of
        // the body round a convex chain. The fitted surface's points into it.
        let (surface, reversed) = match sg.exact() {
            Some(ex) => (ex.piece.surface(roll.radius), !convex),
            None => (Surface::Nurbs(Box::new(sg.surface().clone())), true),
        };
        let bf = out.add_face(surface.clone(), reversed, named.iter().cloned());
        let mut specs = Vec::new();
        let on_face = |e: EdgeId, reversed: bool, hint: Vec2, out: &Brep| -> CoedgeSpec {
            let x = out.edge(e);
            let t = if reversed { x.range.1 } else { x.range.0 };
            let p = x.curve.as_ref().expect("a curve").eval(t);
            let seed = match sg.exact() {
                Some(ex) => ex.piece.uv(p, ex.at(hint.x, p)),
                None => surface.project_near(p, hint),
            };
            CoedgeSpec {
                edge: e,
                reversed,
                pcurve: PCurve::Projected { seed },
            }
        };
        if let Some(e) = pieces[j][0] {
            specs.push(CoedgeSpec {
                edge: e,
                reversed: true,
                pcurve: row(0, e, true, &out),
            });
        }
        // The start side, v rising: the arc at `a` where kept, the start trim where it cuts.
        let side_run = |at_start: bool, specs: &mut Vec<CoedgeSpec>, out: &Brep| {
            let b_here = if at_start { sg.a } else { sg.b };
            let bi = bound_index(b_here).expect("a segment ends on a bound");
            let mut parts: Vec<(f64, CoedgeSpec)> = Vec::new();
            for &(v0, v1, e, owner) in &arcs[bi] {
                let mid = 0.5 * (v0 + v1);
                let edge_here = if at_start {
                    close(lower(j, mid), b_here)
                } else {
                    close(upper(j, mid), b_here)
                };
                if edge_here {
                    // A piece's own circle, or the fitted surface's own section, is on its
                    // parameter line; a neighbour's is projected, from its start.
                    let mine = match sg.exact() {
                        Some(_) => owner == Some(j),
                        None => owner.is_none(),
                    };
                    let seed = || {
                        let x = out.edge(e);
                        let t = if at_start { x.range.0 } else { x.range.1 };
                        let start = x.curve.as_ref().expect("an arc's curve").eval(t);
                        match sg.exact() {
                            Some(ex) => ex.piece.uv(start, ex.at(b_here, start)),
                            None => Vec2::new(b_here, if at_start { v0 } else { v1 }),
                        }
                    };
                    parts.push((
                        v0,
                        CoedgeSpec {
                            edge: e,
                            reversed: !at_start,
                            pcurve: at_u(b_here, mine, &seed),
                        },
                    ));
                }
            }
            if let Some(ti) = end_index(&ends, at_start) {
                for (&OrderedF64(v0), &e) in &trim_edges[ti] {
                    let x = out.edge(e);
                    let mid = trims[ti].grade.v(0.5 * (x.range.0 + x.range.1));
                    let s = trims[ti].s_at(mid);
                    if (s > sg.a + 1e-9 && s < sg.b - 1e-9) || along(&trims[ti], b_here) {
                        parts.push((v0, on_face(e, !at_start, Vec2::new(s, mid), out)));
                    }
                }
            }
            parts.sort_by(|x, y| x.0.total_cmp(&y.0));
            if !at_start {
                parts.reverse();
            }
            specs.extend(parts.into_iter().map(|x| x.1));
        };
        side_run(true, &mut specs, &out);
        if let Some(e) = pieces[j][1] {
            specs.push(CoedgeSpec {
                edge: e,
                reversed: false,
                pcurve: row(1, e, false, &out),
            });
        }
        side_run(false, &mut specs, &out);
        out.add_loop(bf, specs);
        // Its outward side faces away from a ball inside the body, towards one outside it.
        let s = &out.face(bf).surface;
        let u = 0.5 * (lower(j, 0.5) + upper(j, 0.5));
        let (uv, sec) = match sg.exact() {
            Some(ex) => {
                let t = ex.at_u(&roll, u)?;
                (
                    ex.piece.middle(t, roll.radius),
                    ex.piece.section(t, roll.radius),
                )
            }
            None => (Vec2::new(u, 0.5), roll.section(u, None)?),
        };
        let p = s.eval(uv.x, uv.y);
        let away = (p - sec.centre) * if convex { 1.0 } else { -1.0 };
        let outward = s.normal(uv.x, uv.y) * if reversed { -1.0 } else { 1.0 };
        if outward.dot(away) <= 0.0 {
            return Err(Error::Numerical(
                "a rolling-ball fillet's face came out facing into the body".into(),
            ));
        }
        // Where the ball only turns, the face is the ball itself: its fitted surface collapses a
        // row to the point the ball touches on the other side, where a point's distance from it
        // is not well found, and a sphere is exact. The sphere's poles stand square to the plane
        // of that point, the centre and the middle of the other contact, and its seam half a turn
        // from the face, which so lies clear of both.
        if let Some(k) = (0..2).find(|&k| poles[j][k]) {
            let mid = roll.section(0.5 * (sg.a + sg.b), None)?;
            let (at, round) = (mid.contact[k] - mid.centre, mid.contact[1 - k] - mid.centre);
            let (Some(z), Some(x)) = (at.cross(round).unit(), (-(at + round)).unit()) else {
                return unsupported("whose ball turns through a half turn");
            };
            let sphere = Surface::Sphere(Sphere {
                frame: Frame::new(mid.centre, z, x)?,
                radius: mid.radius.unwrap_or(roll.radius),
            });
            let coedges: Vec<CoedgeId> = out
                .face(bf)
                .loops
                .iter()
                .flat_map(|&lp| out.lp(lp).coedges.clone())
                .collect();
            let seeds: Vec<(CoedgeId, Vec2)> = coedges
                .iter()
                .map(|&c| (c, sphere.project(out.vertex(out.coedge_start(c)).point)))
                .collect();
            let face = out.face_mut(bf);
            face.surface = sphere;
            // The sphere's natural normal points away from its centre: out of the body round a
            // convex chain.
            face.reversed = !convex;
            for (c, seed) in seeds {
                out.set_pcurve(c, PCurve::Projected { seed });
            }
        }
        blends.push(bf);
    }

    for sh in body.shell_ids() {
        let mut faces: Vec<FaceId> = body
            .shell(sh)
            .faces
            .iter()
            .filter_map(|f| fmap[f.index()])
            .collect();
        if body.shell(sh).faces.contains(&picked[0].faces[0]) {
            faces.extend(&blends);
        }
        out.add_shell(faces);
    }
    for so in body.solid_ids() {
        out.add_solid_of(body.solid(so).shells.clone(), body.solid(so).outer);
    }
    // Where the centres run along a known spine, each blend face is the pipe about it: its fitted
    // surface gives way to the pipe's own B-spline surface, exact round the pipe and within
    // a tenth of the tolerance of it along the spine, its circles started half a turn from the face's middle
    // so the face keeps clear of the surface's seam; its edges (the contact curves and section
    // arcs, on the pipe within the tolerance) stay, and its pcurves are found on the surface from
    // seeds placed within half a period of the face's middle.
    if let Some(pipe) = &roll.exact {
        let near = |x: f64, to: f64, period: Option<f64>| match period {
            Some(p) => to + (x - to + 0.5 * p).rem_euclid(p) - 0.5 * p,
            None => x,
        };
        for &bf in &blends {
            let old = out.face(bf).surface.clone();
            let (u0, u1) = old_u(&old);
            let p = old.eval(0.5 * (u0 + u1), 0.5);
            let t = pipe.spine.project(p, pipe.range.0, pipe.range.1);
            let (c, _, m, _) = pipe.frame(t);
            let angle = (p - c).dot(m).atan2((p - c).dot(pipe.normal));
            let Some(fitted) = pipe.fitted(angle + std::f64::consts::PI) else {
                return unsupported(
                    "whose round about an edge no B-spline surface follows within the tolerance",
                );
            };
            let surface = Surface::Nurbs(Box::new(fitted));
            let middle = surface.project(p);
            let coedges: Vec<CoedgeId> = out
                .face(bf)
                .loops
                .iter()
                .flat_map(|&lp| out.lp(lp).coedges.clone())
                .collect();
            let seeds: Vec<(CoedgeId, Vec2)> = coedges
                .iter()
                .map(|&c| {
                    let uv = surface.project(out.vertex(out.coedge_start(c)).point);
                    let uv = Vec2::new(
                        near(uv.x, middle.x, surface.u_period()),
                        near(uv.y, middle.y, surface.v_period()),
                    );
                    (c, uv)
                })
                .collect();
            // Round the whole of a closed spine the surface closes on itself where `u` runs from
            // one end of its range to the other, though as a B-spline it has no period: a point
            // on that line projects to either end, and seeds placed by nearness to the face's
            // middle, half a period from both, may each fall at the wrong one.
            let closes = roll.closed && pipe.spine.period().is_some();
            let seeds = if closes {
                seeds_across(&out, &surface, bf, pipe.range).unwrap_or(seeds)
            } else {
                seeds
            };
            let face = out.face_mut(bf);
            face.surface = surface;
            // The pipe's natural normal points away from the spine, the centres: out of the body
            // round a convex chain.
            face.reversed = !convex;
            for (c, seed) in seeds {
                out.set_pcurve(c, PCurve::Projected { seed });
            }
        }
    }
    out.pair_radial();
    let problems = check::check(&out);
    if !problems.is_empty() {
        return unsupported(&format!("whose result does not check: {}", problems[0]));
    }
    Ok(out)
}

/// The seeds of the pcurves of face `bf`'s coedges on `surface`, the pipe's B-spline surface round
/// the whole of a closed spine, its `u` running over `range` and the lines `u = range.0` and
/// `u = range.1` one line on the pipe. A point on that line projects to either end, so each
/// coedge's ends are projected near points a little inside it, which lie off the line unless the
/// whole coedge runs along it, as a section arc at the seam does; such a coedge's ends are then
/// both taken at the end its start fell at. Each loop is then gone round
/// from a coedge that lies away from the line, every coedge after it moved by a whole `range` in
/// `u` to start where the one before it ends. `None` for a loop with no coedge away from the line.
fn seeds_across(
    out: &Brep,
    surface: &Surface,
    bf: FaceId,
    range: (f64, f64),
) -> Option<Vec<(CoedgeId, Vec2)>> {
    let span = range.1 - range.0;
    let mut seeds = Vec::new();
    for &lp in &out.face(bf).loops {
        let cs = &out.lp(lp).coedges;
        // Each coedge's start and end on the surface, and whether it lies away from the line.
        let mut ends = Vec::with_capacity(cs.len());
        for &c in cs {
            let co = out.coedge(c);
            let x = out.edge(co.edge);
            let curve = x.curve.as_ref()?;
            let (ta, tb) = if co.reversed {
                (x.range.1, x.range.0)
            } else {
                x.range
            };
            let at = |t: f64, inside: f64| {
                let hint = surface.project(curve.eval(t + (inside - t) / 16.0));
                surface.project_near(curve.eval(t), hint)
            };
            let mid = surface.project(curve.eval(0.5 * (ta + tb))).x;
            let off = (mid - range.0).min(range.1 - mid) > span / 8.0;
            let (start, mut end) = (at(ta, tb), at(tb, ta));
            // One along the line keeps to it, its ends at the same end of the range.
            if !off {
                end.x = start.x;
            }
            ends.push((c, start, end, off));
        }
        let first = ends.iter().position(|e| e.3)?;
        let n = ends.len();
        let mut at = ends[first].2;
        seeds.push((ends[first].0, ends[first].1));
        for k in 1..n {
            let (c, start, end, _) = ends[(first + k) % n];
            let by = ((at.x - start.x) / span).round() * span;
            seeds.push((c, Vec2::new(start.x + by, start.y)));
            at = Vec2::new(end.x + by, end.y);
        }
    }
    Some(seeds)
}

/// `body` with the edge `e` rounded by a circular section in the plane square to it, the circle
/// tangent to both faces' traces there, whose radius runs evenly with length along the edge from
/// `radius[0]` at the end nearest `from` to `radius[1]` at the other ([`Shape::Circle`]): the
/// definition [`fillet_variable_section`](super::fillet_variable_section) makes exactly on a
/// straight edge between planes, swept along a curved edge and fitted. The round's faces are
/// `<feature>.round`.
///
/// [`fillet_variable_section`](super::fillet_variable_section) on any edge but a straight one.
/// A closed edge has no end to start from and is refused, as is a radius of 0.
pub(in crate::blend) fn round_section_along(
    ctx: &Ctx,
    body: &Brep,
    e: EdgeId,
    from: Point3,
    radius: [f64; 2],
    feature: &str,
) -> Result<Brep> {
    if !radius.iter().all(|r| r.is_finite() && *r > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a round's radii along a curved edge must be positive".into(),
        ));
    }
    let picked = picked_alone(body, e, None)?;
    let names = [BTreeSet::from([FaceName::new(feature, "round")])];
    swept(
        ctx,
        body,
        &[picked],
        Shape::Circle { radius },
        Some(from),
        &names,
        &[],
        Rims::RIDE,
    )
}

/// The edges of the chain [`round_variable_along`] rounds from the edge `e`: `e` and every edge it
/// runs on into, as [`fillet`](super::fillet) follows them.
pub(in crate::blend) fn variable_chain(body: &Brep, e: EdgeId) -> Result<Vec<Picked>> {
    Ok(super::run_on(
        body,
        vec![picked_alone(body, e, None)?],
        super::CHAIN_ANGLE,
    ))
}

/// Whether the chain `picked` closes on itself.
pub(in crate::blend) fn closed(body: &Brep, picked: &[Picked]) -> bool {
    chain(body, picked).is_some_and(|(_, closed)| closed)
}

/// `body` with the chain `picked` rounded by a rolling ball whose radius runs with length along
/// the chain as `law` says, from `radius[0]` at its end nearest `from` to `radius[1]` at the other
/// ([`Shape::Ball`]): the chain [`variable_chain`] finds, the one [`fillet`](super::fillet)
/// rounds. Each ball stands abreast of the point of the chain that sizes it, its centre in the
/// plane square to the chain there, and touches each face at the foot of its centre. The round's
/// faces are `<feature>.round`.
///
/// A closed chain has no end to start from: its radii must be equal, and its round is the
/// fillet's. A radius of 0 is refused.
pub(in crate::blend) fn round_variable_along(
    ctx: &Ctx,
    body: &Brep,
    picked: Vec<Picked>,
    from: Point3,
    radius: [f64; 2],
    (law, fallback): (Law, Fallback),
    feature: &str,
) -> Result<Brep> {
    if !radius.iter().all(|r| r.is_finite() && *r > tol::LINEAR) {
        return Err(Error::InvalidInput(
            "a fillet's radii must be positive".into(),
        ));
    }
    if closed(body, &picked) && (radius[0] - radius[1]).abs() > tol::LINEAR {
        return Err(Error::InvalidInput(format!(
            "a variable fillet on a closed chain, which has no end for its radius to run from \
             {} to {} between",
            radius[0], radius[1]
        )));
    }
    let names = vec![BTreeSet::from([FaceName::new(feature, "round")]); picked.len()];
    swept(
        ctx,
        body,
        &picked,
        Shape::Ball { radius, law },
        Some(from),
        &names,
        &[],
        Rims {
            fallback,
            ..Rims::RIDE
        },
    )
}

/// `body` with the edge `e` chamfered at distances that run evenly with length along it: on face
/// `first`, one of the two `e` lies between, `on_first[0]` at the end nearest `from` and
/// `on_first[1]` at the other, and on the other face `on_other[0]` and `on_other[1]`. Each
/// distance is the straight distance from the edge in the plane square to it, as a chamfer's
/// always is ([`Shape::Bevel`]): the definition
/// [`chamfer_variable`](super::chamfer_variable) makes exactly on a straight edge between planes,
/// swept along a curved edge and fitted. The bevel's faces are `<feature>.bevel`.
///
/// [`chamfer_variable`](super::chamfer_variable) on any edge but a straight one. A closed edge has
/// no end to start from and is refused, as is a distance of 0.
#[allow(clippy::too_many_arguments)]
pub(in crate::blend) fn chamfer_along(
    ctx: &Ctx,
    body: &Brep,
    e: EdgeId,
    from: Point3,
    first: FaceId,
    on_first: [f64; 2],
    on_other: [f64; 2],
    feature: &str,
) -> Result<Brep> {
    if !on_first
        .iter()
        .chain(&on_other)
        .all(|d| d.is_finite() && *d > tol::LINEAR)
    {
        return Err(Error::InvalidInput(
            "a chamfer's distances along a curved edge must be positive".into(),
        ));
    }
    let picked = picked_alone(body, e, Some(first))?;
    let names = [BTreeSet::from([FaceName::new(feature, "bevel")])];
    swept(
        ctx,
        body,
        &[picked],
        Shape::Bevel {
            setback: [on_first, on_other],
            measure: Measure::Straight,
        },
        Some(from),
        &names,
        &[],
        Rims::RIDE,
    )
}

/// The edge `e` alone as a picked edge, its face 0 `first` where given.
fn picked_alone(body: &Brep, e: EdgeId, first: Option<FaceId>) -> Result<Picked> {
    if body.edge(e).start == body.edge(e).end {
        return Err(Error::Unsupported(
            "a variable blend on a closed edge, which has no end for its sizes to start from"
                .into(),
        ));
    }
    let &[c0, c1] = body.edge_uses(e) else {
        return Err(Error::InvalidInput(
            "a blended edge must lie between two faces".into(),
        ));
    };
    let mut coedges = [c0, c1];
    let mut faces = coedges.map(|c| body.coedge_face(c));
    if faces[0] == faces[1] {
        return Err(Error::InvalidInput(
            "a blended edge must lie between two faces".into(),
        ));
    }
    if let Some(f) = first {
        if faces[1] == f {
            coedges.swap(0, 1);
            faces.swap(0, 1);
        } else if faces[0] != f {
            return Err(Error::InvalidInput(
                "the face a chamfer's first distances lie on must be one of the edge's".into(),
            ));
        }
    }
    Ok(Picked {
        edge: e,
        pairs: BTreeSet::from([0]),
        faces,
        coedges,
    })
}

/// The range along the chain a fitted blend segment's surface runs over.
fn old_u(s: &Surface) -> (f64, f64) {
    match s {
        Surface::Nurbs(n) => n.domain().0,
        _ => (0.0, 1.0),
    }
}

/// Where a point running from `p0` at `t0` to `p1` at `t1`, `at(t)` between, crosses a line of
/// `surface`'s parameters across which the surface is less than C^`need`: the lines between the
/// two points' parameters, each met by a bracketed root on `at` ([`bracketed_root`]), and `t0`
/// where `p0` lies on one that `p1` does not (`p1` lying on one is left to the step that starts
/// there). The point is taken not to wander back over a line between the two steps.
fn line_crossings(
    surface: &Surface,
    need: usize,
    (t0, p0): (f64, Point3),
    (t1, p1): (f64, Point3),
    at: impl Fn(f64) -> Result<Point3>,
) -> Result<Vec<f64>> {
    let (uv0, uv1) = (surface.project(p0), surface.project(p1));
    let mut out = Vec::new();
    for along_v in [false, true] {
        let (period, pick): (Option<f64>, fn(Vec2) -> f64) = if along_v {
            (surface.v_period(), |p| p.y)
        } else {
            (surface.u_period(), |p| p.x)
        };
        // A parameter a whole number of periods from `x`, within half a period of `to`.
        let near = |x: f64, to: f64| match period {
            Some(p) => to + (x - to + 0.5 * p).rem_euclid(p) - 0.5 * p,
            None => x,
        };
        let x0 = pick(uv0);
        let x1 = near(pick(uv1), x0);
        let (lo, hi) = (x0.min(x1), x0.max(x1));
        let wide = KNOT_EPS * (1.0 + lo.abs().max(hi.abs()));
        let lines = if along_v {
            surface.v_breakpoints(lo - wide, hi + wide)
        } else {
            surface.u_breakpoints(lo - wide, hi + wide)
        };
        for line in lines {
            if surface_smoothness(surface, along_v, line) >= need {
                continue;
            }
            let eps = KNOT_EPS * (1.0 + line.abs());
            let on = |x: f64| (x - line).abs() <= eps;
            // On the line at both steps, the point runs along it rather than across.
            if on(x0) {
                if !on(x1) {
                    out.push(t0);
                }
                continue;
            }
            if on(x1) || (x0 - line) * (x1 - line) > 0.0 {
                continue;
            }
            let g = |t: f64| Ok(near(pick(surface.project(at(t)?)), x0) - line);
            out.push(bracketed_root(t0, t1, x0 - line, x1 - line, g)?);
        }
    }
    Ok(out)
}

/// How many times a spline of degree `p` over `knots`, with `count` control points, is
/// continuously differentiable at `t`: `p − m` at a knot of multiplicity `m` (none past a knot
/// repeated more than `p` times), counted at `t` wrapped into the domain where `periodic`;
/// [`usize::MAX`] between knots, where it is polynomial.
fn spline_smoothness(p: usize, knots: &[f64], count: usize, periodic: bool, t: f64) -> usize {
    let (a, b) = (knots[p], knots[count]);
    let span = b - a;
    let mut t = t;
    if periodic {
        t = a + (t - a).rem_euclid(span);
        if b - t <= 1e-12 * span {
            t = a;
        }
    }
    let m = knots
        .iter()
        .filter(|&&k| (k - t).abs() <= 1e-12 * span)
        .count();
    if m == 0 {
        usize::MAX
    } else {
        p.saturating_sub(m)
    }
}

/// How many times curve `c` is continuously differentiable at `t`, by its knots; a line or conic
/// is everywhere smooth.
fn curve_smoothness(c: &Curve, t: f64) -> usize {
    match c {
        Curve::BSpline(b) => bspline_smoothness(b, t),
        Curve::Intersection(i) => bspline_smoothness(&i.approx, t),
        Curve::Nurbs(n) => spline_smoothness(
            n.degree(),
            n.knots(),
            n.control_points().len(),
            n.period().is_some(),
            t,
        ),
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => usize::MAX,
    }
}

fn bspline_smoothness(b: &BSpline, t: f64) -> usize {
    spline_smoothness(
        b.degree(),
        b.knots(),
        b.control_points().len(),
        b.is_periodic(),
        t,
    )
}

/// How many times surface `s` is continuously differentiable across the line of its `u`
/// parameter at `x`, or of its `v` parameter where `along_v`: its defining curve's or its own
/// knots' smoothness there; an analytic surface is everywhere smooth.
fn surface_smoothness(s: &Surface, along_v: bool, x: f64) -> usize {
    match (s, along_v) {
        (Surface::Extrusion(e), false) => curve_smoothness(&e.curve, x),
        (Surface::Revolution(r), true) => curve_smoothness(&r.curve, x),
        (Surface::Ruled(r), false) => {
            let at = |c: &Curve, (t0, t1): (f64, f64)| curve_smoothness(c, t0 + x * (t1 - t0));
            at(&r.a, r.a_range).min(at(&r.b, r.b_range))
        }
        (Surface::Nurbs(n), _) => {
            let k = usize::from(along_v);
            let (d, kn, c) = (
                [n.degrees().0, n.degrees().1][k],
                [n.knots().0, n.knots().1][k],
                [n.counts().0, n.counts().1][k],
            );
            let periodic = if along_v { n.v_period() } else { n.u_period() }.is_some();
            spline_smoothness(d, kn, c, periodic, x)
        }
        _ => usize::MAX,
    }
}

/// An `f64` ordered for use as a key.
#[derive(Clone, Copy, Debug, PartialEq)]
struct OrderedF64(f64);

impl Eq for OrderedF64 {}

impl PartialOrd for OrderedF64 {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for OrderedF64 {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&o.0)
    }
}

/// The curve surfaces `a` and `b` meet in through both `p` and `q`, with its parameter at each:
/// round a closed conic, the shorter way from the one to the other. `reach` is the blend's size.
fn met_through(
    a: &Surface,
    b: &Surface,
    p: Point3,
    q: Point3,
    reach: f64,
) -> Result<(Curve, f64, f64)> {
    let pad = p.dist(q) + reach;
    let pad = Vec3::new(pad, pad, pad);
    let region = Aabb {
        min: p - pad,
        max: p + pad,
    };
    let met = match intersect_closed(a, b, &region) {
        Some(met) => met,
        None => intersect(a, b, &region, &mut || vec![p, q])?,
    };
    let Ssi::Curves { curves, .. } = met else {
        return unsupported("whose end face lies along the face its contact slides onto");
    };
    for c in curves {
        let on = |x: Point3| {
            nearest_param(&c.curve, x, c.range)
                .ok()
                .filter(|&t| c.curve.eval(t).dist(x) <= tol::LINEAR)
        };
        let (Some(tp), Some(tq)) = (on(p), on(q)) else {
            continue;
        };
        let tq = match c.curve {
            Curve::Circle(_) | Curve::Ellipse(_) => tp + (tq - tp + PI).rem_euclid(TAU) - PI,
            _ => tq,
        };
        return Ok((c.curve, tp, tq));
    }
    unsupported("whose end face meets the face its contact slides onto in no curve through its end")
}

/// The parameter of curve `c` nearest `p`: a line's or circle's in closed form (a circle's within
/// a turn of `range`), any other's by sampling `range` and refining with Newton steps.
/// The parameter in `range` of the point of `c` nearest `p`, sought by Newton from the nearest
/// of `points`, the curve's own at their parameters.
/// The faces that meet at vertex `v`.
fn faces_round(body: &Brep, v: VertexId) -> BTreeSet<FaceId> {
    body.coedge_ids()
        .filter(|&c| body.coedge_start(c) == v || body.coedge_end(c) == v)
        .map(|c| body.coedge_face(c))
        .collect()
}

fn rim_nearest(c: &Curve, points: &[(f64, Point3)], p: Point3, range: (f64, f64)) -> f64 {
    let mut t = points
        .iter()
        .min_by(|a, b| a.1.dist(p).total_cmp(&b.1.dist(p)))
        .map_or(range.0, |x| x.0);
    let h = 1e-6 * (range.1 - range.0).max(1e-9);
    for _ in 0..50 {
        let (q, d) = c.d1(t);
        let d2 = (c.d1(t + h).1 - c.d1(t - h).1) / (2.0 * h);
        let f = (q - p).dot(d);
        let df = d.dot(d) + (q - p).dot(d2);
        if df.abs() <= 1e-300 {
            break;
        }
        let step = f / df;
        t = (t - step).clamp(range.0, range.1);
        if step.abs() <= 1e-15 * (1.0 + t.abs()) {
            break;
        }
    }
    t
}

// A fitted intersection can follow the edge within tolerance while its
// tangent moves the nearest point too far for a smooth rolling path.
// Solve the two cylinder equations and (p-q)·(a×b)=0 together, where
// a and b are the radial vectors and their derivatives are projections.
fn cylinder_rim_foot(
    a: &crate::geom::Cylinder,
    b: &crate::geom::Cylinder,
    q: Point3,
    mut p: Point3,
) -> Option<(Point3, Vec3)> {
    let flat = |v: Vec3, z: Vec3| v - z * v.dot(z);
    for _ in 0..8 {
        let u = flat(p - a.frame.origin, a.frame.z);
        let v = flat(p - b.frame.origin, b.frame.z);
        let t = u.cross(v);
        let d = p - q;
        let row = t + flat(v.cross(d), a.frame.z) + flat(d.cross(u), b.frame.z);
        let step = solve3(
            [u, v, row],
            [
                (u.dot(u) - a.radius * a.radius) * 0.5,
                (v.dot(v) - b.radius * b.radius) * 0.5,
                d.dot(t),
            ],
        )?;
        if step.norm() <= SETTLED {
            return Some((p, t));
        }
        p -= step;
    }
    None
}

/// The junctions each side's contact passes by way of a far face rather than crossing: two
/// slides of side `k` onto one far face, each crossed once (`slid`), from the junction's two
/// faces, whose edges share an end that the junction's edge, a chain vertex's, also ends on. The
/// contact enters the far face from the one and leaves it onto the other there, as round a
/// corner's patch between a root's round and the underside.
fn passes(roll: &Roll, slid: &[Vec<f64>]) -> Vec<Pass> {
    let body = roll.body;
    let ends = |e: EdgeId| [body.edge(e).start, body.edge(e).end];
    let mut out = Vec::new();
    for (joint, pair) in roll.joints.iter().enumerate() {
        for (k, j) in pair.iter().enumerate() {
            let Some(j) = j.as_ref().filter(|j| !j.seam) else {
                continue;
            };
            let once = |own: FaceId| {
                (0..roll.slides.len())
                    .filter(|&si| {
                        let sl = &roll.slides[si];
                        sl.k == k && sl.own == own && slid[si].len() == 1
                    })
                    .collect::<Vec<_>>()
            };
            let (before, after) = (once(j.before), once(j.after));
            let found = before.iter().find_map(|&a| {
                after.iter().find_map(|&b| {
                    let (sa, sb) = (&roll.slides[a], &roll.slides[b]);
                    if sa.onto != sb.onto {
                        return None;
                    }
                    ends(sa.edge)
                        .into_iter()
                        .find(|v| ends(sb.edge).contains(v) && ends(j.edge).contains(v))
                })
            });
            if let Some(vertex) = found {
                out.push(Pass {
                    k,
                    joint,
                    edge: j.edge,
                    vertex,
                });
            }
        }
    }
    out
}

pub(super) fn nearest_param(c: &Curve, p: Point3, range: (f64, f64)) -> Result<f64> {
    match c {
        Curve::Line(l) => Ok((p - l.origin).dot(l.dir)),
        Curve::Circle(ci) => {
            let q = ci.frame.to_local(p);
            let a = q.y.atan2(q.x);
            let mid = 0.5 * (range.0 + range.1);
            Ok(a + ((mid - a) / std::f64::consts::TAU).round() * std::f64::consts::TAU)
        }
        _ => {
            let n = 64;
            let mut t = (0..=n)
                .map(|i| range.0 + (range.1 - range.0) * i as f64 / n as f64)
                .min_by(|&a, &b| c.eval(a).dist(p).total_cmp(&c.eval(b).dist(p)))
                .expect("samples");
            for _ in 0..50 {
                let (q, d) = c.d1(t);
                let h = 1e-6 * (range.1 - range.0).max(1e-9);
                let d2 = (c.d1(t + h).1 - c.d1(t - h).1) / (2.0 * h);
                let f = (q - p).dot(d);
                let df = d.dot(d) + (q - p).dot(d2);
                if df.abs() <= 1e-300 {
                    break;
                }
                let step = f / df;
                t = (t - step).clamp(range.0, range.1);
                if step.abs() <= 1e-15 * (1.0 + t.abs()) {
                    break;
                }
            }
            Ok(t)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{math::Frame, measure, primitive::slab};

    #[test]
    fn round_a_closed_chain_a_place_a_hair_before_its_end_is_a_hair_from_its_start() {
        // A crossing found a hair short of a closed chain's end lies at its start: a vertex there
        // is the crossing's, and no cut the segments either side may be joined across.
        let total = 31.963590574969384;
        let found = total - 5.1e-12;
        assert!(gap(found, 0.0, total, true) <= 1e-9 * total);
        assert!(gap(0.0, found, total, true) <= 1e-9 * total);
        assert!(gap(found + total, 0.0, total, true) <= 1e-9 * total);
        // Halfway round is as far as two places on it lie.
        assert_eq!(gap(8.0, 24.0, 32.0, true), 16.0);
        assert_eq!(gap(2.0, 30.0, 32.0, true), 4.0);
        // An open chain's ends are its length apart.
        assert_eq!(gap(found, 0.0, total, false), found);
    }

    /// `body`'s top and front edge rounded `r`, the chain run on past its ends as `past` says, or
    /// as [`swept`] chooses where `None`.
    fn rounded(body: &Brep, r: f64, past: Option<Past>) -> Result<Brep> {
        PAST.set(past);
        let out = crate::blend::fillet(body, &[("s.top", "s.front")], r, "r");
        PAST.set(None);
        out
    }

    /// A bicubic patch over the unit square in x and y from `x0`, its row at `x0` raised `lift`.
    fn patch(x0: f64, lift: f64) -> NurbsSurface {
        let bezier = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let ctrl = (0..4)
            .flat_map(|i| {
                (0..4).map(move |j| {
                    let z = if i == 0 { lift } else { 0.0 };
                    Vec3::new(x0 + i as f64 / 3.0, j as f64 / 3.0, z)
                })
            })
            .collect();
        let knots: Vec<f64> = bezier.iter().map(|k| x0 + k).collect();
        NurbsSurface::new((3, 3), (knots, bezier), (4, 4), ctrl, None).unwrap()
    }

    /// [`patch`] flat, its first row's weights `first`, its last row's `last` and the two
    /// between 0.8.
    fn weighted(x0: f64, first: f64, last: f64) -> NurbsSurface {
        let flat = patch(x0, 0.0);
        let (knots, across) = flat.knots();
        let weights = (0..16)
            .map(|i| match i / 4 {
                0 => first,
                3 => last,
                _ => 0.8,
            })
            .collect();
        NurbsSurface::new(
            (3, 3),
            (knots.to_vec(), across.to_vec()),
            (4, 4),
            flat.control_points().to_vec(),
            Some(weights),
        )
        .unwrap()
    }

    /// The patch's edge along x at y = 0, as a curve.
    fn edge_of(s: &NurbsSurface) -> BSpline {
        let c = s.iso_curve(false, 0.0);
        BSpline::new(3, c.knots().to_vec(), c.control_points().to_vec()).unwrap()
    }

    #[test]
    fn slopes_held_tangent_keep_true_ones_and_bring_others_into_the_ball_s_tangent_planes() {
        // A ball of radius 1 in the corner of the floor z = 0 and the wall of radius 5 round the
        // z axis: its centre goes round the axis at radius 4, and every point of its section
        // with it, so the rows' true derivatives are the points turned a quarter about z.
        let r = 1.0;
        let radial = Vec3::new(0.3f64.cos(), 0.3f64.sin(), 0.0);
        let centre = radial * 4.0 + Vec3::Z * r;
        // Any two faces: the slopes are found from the section's points alone.
        let any = crate::primitive::block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "b").unwrap();
        let faces: Vec<FaceId> = any.face_ids().take(2).collect();
        let sec = Section {
            centre,
            contact: [centre - Vec3::Z * r, centre + radial * r],
            face: [faces[0], faces[1]],
            radius: Some(r),
            feet: None,
        };
        let (m, w) = sec.arc(r).unwrap();
        let turned = |p: Point3| Vec3::Z.cross(p);
        let truth = [
            turned(sec.contact[0]),
            turned(m) * w,
            turned(sec.contact[1]),
            Vec3::ZERO,
        ];
        // How far the face's slope along the blend leans out of the ball's tangent plane, at
        // most, across the arc: the derivative of the arc's point `A/W` against the unit normal.
        let lean = |d: &[Vec3; 4]| {
            let a = [sec.contact[0], m * w, sec.contact[1]];
            (0..=8)
                .map(|i| {
                    let v = i as f64 / 8.0;
                    let b = [(1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v), v * v];
                    let weight = b[0] + b[1] * w + b[2];
                    let at = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / weight;
                    let slope =
                        (d[0] * b[0] + d[1] * b[1] + d[2] * b[2] - at * (b[1] * d[3].x)) / weight;
                    (slope.dot(at - centre) / r).abs()
                })
                .fold(0.0, f64::max)
        };
        assert!(lean(&truth) <= 1e-14);
        let kept = tangent_rows(&sec, &truth).expect("slopes");
        for (k, t) in kept.iter().zip(&truth) {
            assert!((*k - *t).norm() <= 1e-13);
        }
        // Slopes leaning out of those planes, as an interpolant's do by what it misses the
        // blend by: brought into them, each moved by no more than it leaned.
        let out = 1e-5;
        let off = [
            truth[0] + (sec.contact[0] - centre) * out,
            truth[1] + (m - centre) * (out * w),
            truth[2] - (sec.contact[1] - centre) * out,
            Vec3::new(0.3 * out, 0.0, 0.0),
        ];
        assert!(lean(&off) > 0.1 * out);
        let held = tangent_rows(&sec, &off).expect("slopes");
        assert!(lean(&held) <= 1e-14, "{:e}", lean(&held));
        for (h, o) in held.iter().zip(&off) {
            assert!((*h - *o).norm() <= 4.0 * out);
        }
        // Slopes of no blend through the section, far out of the planes, are left alone.
        let wild = [truth[0] + Vec3::Z * 0.5, truth[1], truth[2], truth[3]];
        assert!(tangent_rows(&sec, &wild).is_none());
    }

    #[test]
    fn joined_pieces_keep_their_slopes_where_they_meet() {
        // Two pieces whose rows where they meet lie a fifth of the bound apart: the row next to
        // it on either side goes with it to the row midway, so neither piece's slope there
        // changes, and the joined curve stays the joined surface's edge.
        let near = JOIN * FIT * tol::LINEAR;
        let gap = 0.2 * near;
        let (first, second) = (patch(0.0, 0.0), patch(1.0, gap));
        let whole = joined_surface(&[&first, &second], near).expect("joined");
        let slope = |s: &NurbsSurface, u: f64, v: f64| s.d1(u, v).1;
        for v in [0.0, 0.3, 1.0] {
            assert!((slope(&whole, 1.0 - 1e-12, v) - slope(&first, 1.0, v)).norm() <= 1e-10);
            assert!((slope(&whole, 1.0 + 1e-12, v) - slope(&second, 1.0, v)).norm() <= 1e-10);
        }
        let edge = joined_curve(&[&edge_of(&first), &edge_of(&second)], near).expect("joined");
        for i in 0..=20 {
            let u = 0.1 * i as f64;
            assert!(edge.eval(u).dist(whole.eval(u, 0.0)) <= 1e-15);
        }
    }

    #[test]
    fn pieces_whose_rows_meet_within_the_bound_join_through_the_row_midway() {
        let near = JOIN * FIT * tol::LINEAR;
        let first = patch(0.0, 0.0);
        // The second piece's first row a fifth of the bound off the first's last.
        let gap = 0.2 * near;
        let second = patch(1.0, gap);
        let whole = joined_surface(&[&first, &second], near).expect("joined");
        assert_eq!(whole.counts(), (7, 4));
        assert_eq!(whole.domain().0, (0.0, 2.0));
        for j in 0..4 {
            let p = whole.control_points()[3 * 4 + j];
            assert!((p.z - 0.5 * gap).abs() <= 1e-22, "row {j} at {:e}", p.z);
        }
        // Either piece's own surface is left by half the gap at most, at the row.
        assert!((whole.eval(1.0, 0.5).z - 0.5 * gap).abs() <= 1e-18);
        assert!(whole.eval(0.5, 0.5).z.abs() <= 0.5 * gap);
        // Twice the bound apart, the pieces stay two faces.
        let far = patch(1.0, 2.0 * near);
        assert!(joined_surface(&[&first, &far], near).is_none());
        // Rational pieces' weights at the row agree as nearly as their points: a weight moves
        // its row by its change times the row's width, here 1. The joined row's are midway.
        let one = weighted(0.0, 0.9, 1.0);
        let whole = joined_surface(&[&one, &weighted(1.0, 1.0 + gap, 0.9)], near).expect("joined");
        let w = whole.weights().expect("rational")[3 * 4];
        assert!((w - (1.0 + 0.5 * gap)).abs() <= 1e-16, "{w}");
        assert!(joined_surface(&[&one, &weighted(1.0, 1.0 + 2.0 * near, 0.9)], near).is_none());
        // Their edge curves join the same way.
        let joined = joined_curve(&[&edge_of(&first), &edge_of(&second)], near).expect("joined");
        assert!((joined.control_points()[3].z - 0.5 * gap).abs() <= 1e-22);
        assert!(joined_curve(&[&edge_of(&first), &edge_of(&far)], near).is_none());
    }

    fn counts(b: &Brep) -> (usize, usize, usize, usize) {
        let rounds = b
            .face_ids()
            .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "r"))
            .count();
        (
            rounds,
            b.face_count(),
            b.edge_ids().count(),
            b.vertex_ids().count(),
        )
    }

    /// A slab on the square 20 × 20 whose top is the spline on `knots` along x, bicubic Bézier
    /// along y, with heights `rows[i][j]`.
    fn slab_of(knots: &[f64], rows: &[Vec<f64>]) -> Brep {
        let bezier = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        slab(&Frame::WORLD, [20.0, 20.0], (knots, &bezier), rows, "s").unwrap()
    }

    #[test]
    fn a_bevel_and_round_run_past_short_end_spans() {
        // The same height curve across the slab at either end, with its
        // first two columns level so the end section lies in the side.
        let knots = [0., 0., 0., 0., 0.0001, 0.5, 0.9999, 1., 1., 1., 1.];
        let rows = [0., 0., 0.0001, 0.99980002, 0.0001, 0., 0.]
            .map(|h| vec![5. + h, 6.5 + h, 7. + h, 6.5 + h]);
        let body = slab_of(&knots, &rows);
        let bevel = crate::blend::chamfer(&body, &[("s.top", "s.front")], 1., "r").unwrap();
        let round = rounded(&body, 1., None).unwrap();
        for (b, is_bevel) in [(&bevel, true), (&round, false)] {
            assert!(check::check(b).is_empty());
            for x in [0., 20.] {
                let contacts: Vec<_> = b
                    .vertex_ids()
                    .map(|v| b.vertex(v).point)
                    .filter(|p| (p.x - x).abs() < tol::LINEAR && p.y < 2. && p.z > 0.)
                    .collect();
                assert_eq!(contacts.len(), 2);
                if is_bevel {
                    for p in contacts {
                        assert!((p.dist(Vec3::new(x, 0., 5.)) - 1.).abs() < tol::LINEAR);
                    }
                }
            }
        }
    }

    #[test]
    fn a_round_along_an_open_spline_edge_runs_on_its_curve_to_each_trim_in_one_face() {
        // A slab whose top is a bicubic Bézier dome, its edge on the front rounded 1. Run on along
        // the edge's own cubic past each side, the sections turn smoothly through the ends, and
        // the round is one face from the trim on one side to the trim on the other: the slab's six
        // faces and it. Run on straight with the ends cut, as before, the round past each side was
        // a face of its own, which split the side's and the front's edges again where its arc met
        // them.
        let rows = [
            vec![4.0, 6.0, 7.0, 5.0],
            vec![6.0, 14.0, 12.0, 7.0],
            vec![5.0, 13.0, 16.0, 8.0],
            vec![3.0, 6.0, 8.0, 6.0],
        ];
        let body = slab_of(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &rows);
        let made = rounded(&body, 1.0, None).unwrap();
        assert!(check::check(&made).is_empty());
        assert_eq!(counts(&made), (1, 7, 15, 10));
        // Made along the curve, not fallen back to straight.
        assert!(made == rounded(&body, 1.0, Some(Past::Curve)).unwrap());
        let straight = rounded(&body, 1.0, Some(Past::Straight)).unwrap();
        assert!(check::check(&straight).is_empty());
        assert_eq!(counts(&straight), (3, 9, 21, 14));
        // The two take the same material to within the fit's tolerance.
        let (a, b) = (measure::volume(&made), measure::volume(&straight));
        assert!((a - b).abs() < 1e-3, "{a} against {b}");
    }

    #[test]
    fn a_round_on_a_top_level_across_runs_on_its_curve_or_straight_to_the_same_solid() {
        // A Bézier slab whose top does not vary across, its front edge's heights 10, 10, 10, 40,
        // rounded 1. Run on along the edge's cubic, the round is one face to each trim, the slab's
        // six faces and it. Run on straight with the ends cut, the side at x = 0, square to the
        // edge there, trims the round along the cut, and the round ends on that trim: the same
        // faces, and the same material to within the fit.
        let rows: Vec<Vec<f64>> = [10.0, 10.0, 10.0, 40.0].map(|h| vec![h; 4]).to_vec();
        let body = slab_of(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &rows);
        let made = rounded(&body, 1.0, None).unwrap();
        assert!(check::check(&made).is_empty());
        assert_eq!(counts(&made), (1, 7, 15, 10));
        assert!(made == rounded(&body, 1.0, Some(Past::Curve)).unwrap());
        let straight = rounded(&body, 1.0, Some(Past::Straight)).unwrap();
        assert!(check::check(&straight).is_empty());
        assert_eq!(counts(&straight), (1, 7, 15, 10));
        let (a, b) = (measure::volume(&made), measure::volume(&straight));
        assert!((a - b).abs() < 1e-6, "{a} against {b}");
    }

    #[test]
    fn a_round_whose_edge_curls_past_its_end_runs_on_straight_as_before() {
        // A Bézier slab whose front edge's heights 10, 16, 4, 10 bend it down hard at x = 0: its
        // cubic carried on past that side curls down, and a ball of radius 2 rolled along it there
        // has sections that turn too fast to fit. The round falls back to running on straight with
        // its ends cut, the way it was made before, and is that solid exactly: the slab's six
        // faces, the round and a piece of it past an end's cut, split from the round by the section
        // arc there.
        let rows = [
            vec![10.0, 6.0, 7.0, 5.0],
            vec![16.0, 14.0, 12.0, 7.0],
            vec![4.0, 13.0, 16.0, 8.0],
            vec![10.0, 6.0, 8.0, 6.0],
        ];
        let body = slab_of(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &rows);
        assert!(rounded(&body, 2.0, Some(Past::Curve)).is_err());
        let straight = rounded(&body, 2.0, Some(Past::Straight)).unwrap();
        let made = rounded(&body, 2.0, None).unwrap();
        assert!(made == straight);
        assert!(check::check(&made).is_empty());
        assert_eq!(counts(&made), (2, 8, 18, 12));
        assert_eq!(
            measure::volume(&made).to_bits(),
            measure::volume(&straight).to_bits()
        );
        assert_eq!(
            measure::area(&made).to_bits(),
            measure::area(&straight).to_bits()
        );
    }

    #[test]
    fn a_ball_refused_both_ways_gives_both_reasons_and_a_cancellation_as_one() {
        let first = || Error::Unsupported("a rolling-ball fillet whose A".into());
        assert_eq!(
            both_refused(
                first(),
                Error::Unsupported("a rolling-ball fillet that B".into())
            ),
            Error::Unsupported(
                "a rolling-ball fillet whose A; with its sections square to the centres' path \
                 instead, a rolling-ball fillet that B"
                    .into()
            )
        );
        assert_eq!(
            both_refused(first(), Error::InvalidResult(vec!["C".into(), "D".into()])),
            Error::Unsupported(
                "a rolling-ball fillet whose A; with its sections square to the centres' path \
                 instead, C; D"
                    .into()
            )
        );
        assert_eq!(both_refused(first(), Error::Canceled), Error::Canceled);
        assert_eq!(
            both_refused(Error::Numerical("E".into()), Error::Unsupported("F".into())),
            Error::Numerical("E".into())
        );
    }

    #[test]
    fn a_stretchs_length_and_its_inverse_hold_the_closed_form() {
        // The rate e^s over [0, 3] in panels: its length is e^s − 1, and back.
        let mut panels = Vec::new();
        let mut rate = |_: usize, s: f64, _: bool| Ok(s.exp());
        let mut l = 0.0;
        for w in [0.0, 1.0, 3.0].windows(2) {
            l = piece(0, w[0], w[1], l, &mut rate, 0, 0.0, &mut panels).unwrap();
        }
        assert!((l - (3.0f64.exp() - 1.0)).abs() < 1e-12, "{l}");
        let st = Stretch {
            lo: 0.0,
            hi: 3.0,
            at: 0.0,
            zero: 0.0,
            rate: 1.0,
            panels,
        };
        for k in 0..=60 {
            let s = 0.05 * k as f64;
            let want = s.exp() - 1.0;
            assert!((st.length(s) - want).abs() < 1e-12 * (1.0 + want), "{s}");
            assert!((st.raw(want).1 - s).abs() < 1e-12, "{s}");
        }
    }

    /// An obround vane 4 wide standing on a disc whose top is a spherical crown of radius 800,
    /// its foot rounded 2: one tangent chain of two flat runs and two half rounds.
    fn vane(every_vertex: bool) -> Brep {
        use crate::{
            boolean::union,
            math::{Vec2, Vec3},
            profile::{NamedSegment, Profile},
            sweep::{extrude, revolve},
        };
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let p = Vec2::new;
        let c = 3.0 - 100.0 * 63f64.sqrt();
        let from = (3.0 - c).atan2(100.0);
        let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        let outline = vec![
            NamedSegment::line(p(0.0, 0.0), p(100.0, 0.0), "bottom"),
            NamedSegment::line(p(100.0, 0.0), p(100.0, 3.0), "rim"),
            NamedSegment::arc(p(0.0, c), 800.0, from, FRAC_PI_2 - from, "crown"),
            NamedSegment::line(p(0.0, c + 800.0), p(0.0, 0.0), "axis"),
        ];
        let disc = revolve(
            &Profile::outline(outline),
            &plane,
            Vec3::ZERO,
            Vec3::Z,
            TAU,
            "disc",
        );
        let foot = Profile::outline(vec![
            NamedSegment::line(p(22.0, -2.0), p(88.0, -2.0), "side"),
            NamedSegment::arc(p(88.0, 0.0), 2.0, -FRAC_PI_2, PI, "side"),
            NamedSegment::line(p(88.0, 2.0), p(22.0, 2.0), "side"),
            NamedSegment::arc(p(22.0, 0.0), 2.0, FRAC_PI_2, PI, "side"),
        ]);
        let up = Frame::new(Vec3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
        let vane = extrude(&foot, &up, 30.0, "vane").unwrap();
        let body = union(&disc.unwrap(), &vane).unwrap();
        EVERY_VERTEX.set(every_vertex);
        let out = crate::blend::fillet(&body, &[("disc.crown", "vane.side")], 2.0, "round");
        EVERY_VERTEX.set(false);
        out.unwrap()
    }

    #[test]
    fn a_vanes_round_through_its_tangent_vertices_takes_what_it_took_cut_at_each() {
        // Cut at every vertex, the round round a vane's foot is fitted in ten segments: one more
        // between each tangent vertex and the nearby crossing of its wall contact from a flat
        // side onto a round end. A cut at a vertex is for the blend's parameter and no face's
        // edge, so the segment either side of it that touches the same two faces is one face
        // with its neighbour: six faces, as where the round runs on through the vertices, and
        // the two take the same material and skin to within the fit's tolerance. Left apart,
        // each of those four segments was a sliver of a face.
        let rounds = |b: &Brep| {
            b.face_ids()
                .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "round"))
                .count()
        };
        let cut = vane(true);
        let run = vane(false);
        assert!(check::check(&cut).is_empty() && check::check(&run).is_empty());
        assert_eq!((rounds(&cut), cut.face_count()), (6, 14));
        assert_eq!((rounds(&run), run.face_count()), (6, 14));
        let (a, b) = (measure::volume(&cut), measure::volume(&run));
        assert!((a - b).abs() < 1e-7, "volume {a} against {b}");
        let (a, b) = (measure::area(&cut), measure::area(&run));
        assert!((a - b).abs() < 1e-7, "area {a} against {b}");
    }

    /// The area of the round of radius `r` = 2 round the vane's foot, from its ball centres'
    /// path alone. The ball stays 2 from the vane's wall and from the crown, the sphere of radius
    /// 800 about `O` = (0, 0, c): its centre runs round the wall pushed out 2, the obround 8 wide,
    /// at 802 from `O`. Its round is a piece of the tube of radius `r` about that path, which
    /// touches each face along a circle in the plane square to the path; a tube's area element is
    /// `r·(1 − r·k·u) dθ ds`, for `k` the path's curvature vector and `u` the unit direction
    /// round it (Gray, Abbena and Salamon, *Modern Differential Geometry of Curves and
    /// Surfaces*, 2006, §7.6), and over the arc of angle `Δθ` between the contacts, whose unit
    /// directions `u₀` toward the wall and `u₁` toward the crown are known in closed form,
    /// `∫ u dθ = 2 sin(Δθ/2)·m`, `m` the arc's middle direction. So the round is
    /// `∫ r·Δθ − 2r² sin(Δθ/2)·k·m ds` along the path: on each flat run the circle where the plane
    /// y = ±4 cuts the sphere of radius 802, on each end round the curve where the cylinder of
    /// radius 4 cuts it, its derivatives in closed form; by 24-point Gauss–Legendre quadrature on
    /// `panels` panels of each.
    fn vane_round_area(panels: usize) -> f64 {
        let (r, big) = (2.0, 802.0);
        let c = 3.0 - 100.0 * 63f64.sqrt();
        let o = Point3::new(0.0, 0.0, c);
        // The integrand at the path's point `p`, its first and second derivatives `d` and `dd`
        // in some parameter, the wall's contact direction `u0`, and the speed `|d|`.
        let along = |p: Point3, d: Vec3, dd: Vec3, u0: Vec3| {
            let speed = d.norm();
            let t = d / speed;
            let k = (dd - t * dd.dot(t)) / (speed * speed);
            let u1 = (o - p) / (p - o).norm();
            let dtheta = u0.cross(u1).norm().atan2(u0.dot(u1));
            let m = (u0 + u1) / (u0 + u1).norm();
            (r * dtheta - 2.0 * r * r * (0.5 * dtheta).sin() * k.dot(m)) * speed
        };
        let rule = crate::numeric::gauss(24);
        let integrate = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
            let h = (b - a) / panels as f64;
            let mut sum = 0.0;
            for j in 0..panels {
                let (lo, hi) = (a + h * j as f64, a + h * (j + 1) as f64);
                for &(x, w) in rule {
                    sum += 0.5 * (hi - lo) * w * f(0.5 * (lo + hi) + 0.5 * (hi - lo) * x);
                }
            }
            sum
        };
        // A flat run, y = 4: the circle about (0, 4, c) of radius ρ, at the angle α from up.
        let rho = (big * big - 16.0f64).sqrt();
        let flat = |a: f64| {
            let (sa, ca) = a.sin_cos();
            let p = Point3::new(rho * sa, 4.0, c + rho * ca);
            let d = Vec3::new(rho * ca, 0.0, -rho * sa);
            let dd = Vec3::new(-rho * sa, 0.0, -rho * ca);
            along(p, d, dd, Vec3::new(0.0, -1.0, 0.0))
        };
        // An end round about (x0, 0), the centre at the angle φ round it.
        let end = |x0: f64, f: f64| {
            let (sf, cf) = f.sin_cos();
            let q = big * big - x0 * x0 - 16.0 - 8.0 * x0 * cf;
            let (dq, ddq) = (8.0 * x0 * sf, 8.0 * x0 * cf);
            let z = q.sqrt();
            let p = Point3::new(x0 + 4.0 * cf, 4.0 * sf, c + z);
            let d = Vec3::new(-4.0 * sf, 4.0 * cf, 0.5 * dq / z);
            let dd = Vec3::new(
                -4.0 * cf,
                -4.0 * sf,
                0.5 * ddq / z - 0.25 * dq * dq / (z * z * z),
            );
            along(p, d, dd, Vec3::new(-cf, -sf, 0.0))
        };
        let (a0, a1) = ((22.0 / rho).asin(), (88.0 / rho).asin());
        let half_pi = std::f64::consts::FRAC_PI_2;
        2.0 * integrate(a0, a1, &flat)
            + integrate(-half_pi, half_pi, &|f| end(88.0, f))
            + integrate(half_pi, 3.0 * half_pi, &|f| end(22.0, f))
    }

    #[test]
    fn a_vanes_round_cut_or_run_on_at_its_tangent_vertices_holds_the_tubes_area() {
        // The round round the vane's foot, cut at every vertex and run on through them, against
        // its area from the ball centres' path alone. Cut at a vertex where the chain's tangents
        // agree only to within the tolerance, each segment's end section is the ball square to the
        // next edge, which the next segment starts from: a ball that touches both faces, so a
        // section of the one true round whichever plane it was found in, shared by both segments.
        // Taken square to its own edge instead, the segment would end on another ball a little way
        // along, and the two segments, sewn on one edge between them, would take 9.2e-7 too little.
        let (q8, q16) = (vane_round_area(8), vane_round_area(16));
        assert!((q8 - q16).abs() < 1e-13 * q8, "{q8} {q16}");
        let rounds = |b: &Brep| -> f64 {
            b.face_ids()
                .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "round"))
                .map(|f| measure::face_area(b, f))
                .sum()
        };
        for every_vertex in [true, false] {
            let a = rounds(&vane(every_vertex));
            assert!(
                (a - q8).abs() < 1e-11 * q8,
                "cut at every vertex {every_vertex}: {a} against {q8}"
            );
        }
    }

    #[test]
    fn a_round_run_on_round_a_whole_loop_fits_at_the_first_attempt() {
        use crate::{
            boolean::{difference, union},
            loft::{Section, loft},
            math::{Vec2, Vec3},
            profile::Profile,
            sweep::extrude,
        };
        // A ⌀6 hole and boss up z through a 20 × 20 block whose top is the slope z = 7.5 − x/4,
        // the rod's seam at +y, where the rim climbs: the wall's contact crosses the seam a little
        // way along, which is the loop's one cut, and the round runs on through the rim's one
        // vertex in the centres' path's length, all the way round from the crossing back to it.
        // Each panel of that length is sampled from the chain at its first point, not from the
        // last section of the panel before, half a turn away: the round fits at the first
        // attempt, one face, and is not made again cut at the vertex.
        let up = |z: f64| Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let block = extrude(
            &Profile::rect(Vec2::ZERO, 20.0, 20.0),
            &up(0.0),
            10.0,
            "block",
        );
        let cutter =
            [(4.0, 14.0, 16.0), (11.0, -14.0, 16.0)].map(|(z, x0, x1): (f64, f64, f64)| {
                let rect = Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0);
                Section::new(rect, up(z))
            });
        let slope = loft(&cutter, true, "slope").unwrap();
        let sloped = difference(&block.unwrap(), &slope).unwrap();
        let base = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::Y).unwrap();
        for boss in [false, true] {
            let rod = Profile::circle(Vec2::ZERO, 6.0);
            let body = if boss {
                union(&sloped, &extrude(&rod, &base, 14.0, "rod").unwrap()).unwrap()
            } else {
                difference(&sloped, &extrude(&rod, &base, 12.0, "rod").unwrap()).unwrap()
            };
            FELL_BACK.set(false);
            let b = crate::blend::fillet(&body, &[("rod.side", "slope.side")], 1.0, "r").unwrap();
            assert!(
                !FELL_BACK.get(),
                "boss {boss}: made again cut at the vertex"
            );
            assert!(check::check(&b).is_empty(), "boss {boss}");
            assert_eq!(counts(&b).0, 1, "boss {boss}");
        }
    }

    /// The area of the round of radius `r` at the foot of a boss (`boss`) or the rim of a hole
    /// whose section is the ellipse (4 cos t, 2.5 sin t), up z through the slope z = 7.5 − x/4,
    /// from the ball centres' path alone, by Gauss–Legendre on `panels` panels over the ellipse's
    /// parameter. The centres run on the ellipse's parallel r out, ν its outward normal, lifted
    /// onto the plane r above the slope round the boss's concave foot or r below it in the hole's
    /// convex rim; the round is the tube of radius r about that path between the contacts' two
    /// directions u₀ = −ν and u₁ = ∓n, n the slope's normal, whose area per unit of the path's
    /// length is r·Δθ − r²·κ·∫u dθ, ∫u dθ = 2 sin(Δθ/2) times their bisector m.
    fn elliptic_rim_round_area(boss: bool, r: f64, panels: usize) -> f64 {
        let (a, b) = (4.0, 2.5);
        let lean = (1.0f64 + 1.0 / 16.0).sqrt();
        let n = Vec3::new(0.25, 0.0, 1.0) / lean;
        let up = if boss { 1.0 } else { -1.0 };
        let at = |t: f64| {
            let (st, ct) = t.sin_cos();
            // The ellipse's speed w and curvature k = ab/w³, and their rates.
            let w2 = a * a * st * st + b * b * ct * ct;
            let w = w2.sqrt();
            let dw = (a * a - b * b) * st * ct / w;
            let k = a * b / (w2 * w);
            let dk = -3.0 * k * dw / w;
            let nu = Vec3::new(b * ct, a * st, 0.0) / w;
            let (e1, e2) = (
                Vec3::new(-a * st, b * ct, 0.0),
                Vec3::new(-a * ct, -b * st, 0.0),
            );
            // The parallel q = e + rν, q′ = e′(1 + rk), lifted onto the plane (its height, a
            // constant, changes no derivative).
            let dq = e1 * (1.0 + r * k);
            let ddq = e2 * (1.0 + r * k) + e1 * (r * dk);
            let lift = |v: Vec3| Vec3::new(v.x, v.y, -0.25 * v.x);
            let (d, dd) = (lift(dq), lift(ddq));
            let speed = d.norm();
            let tan = d / speed;
            let kappa = (dd - tan * dd.dot(tan)) / (speed * speed);
            let (u0, u1) = (-nu, n * -up);
            let dtheta = u0.cross(u1).norm().atan2(u0.dot(u1));
            let m = (u0 + u1) / (u0 + u1).norm();
            (r * dtheta - 2.0 * r * r * (0.5 * dtheta).sin() * kappa.dot(m)) * speed
        };
        let rule = crate::numeric::gauss(24);
        let h = std::f64::consts::TAU / panels as f64;
        let mut sum = 0.0;
        for j in 0..panels {
            let mid = h * (j as f64 + 0.5);
            for &(x, w) in rule {
                sum += 0.5 * h * w * at(mid + 0.5 * h * x);
            }
        }
        sum
    }

    #[test]
    fn a_round_run_on_round_an_elliptic_rim_past_the_chains_start_fits_at_the_first_attempt() {
        use crate::{
            boolean::{difference, union},
            loft::{Section, loft},
            math::{Vec2, Vec3},
            profile::{NamedSegment, Profile, Segment},
            sweep::extrude,
        };
        use std::f64::consts::{FRAC_PI_2, TAU};
        // A boss or hole up z whose section is the ellipse 4 × 2.5 drawn as four quarters, through
        // the slope z = 7.5 − x/4. Where the quarters start on the ellipse's axes, the wall's
        // contact crosses a junction between its faces at a vertex, by symmetry: on the x axis in
        // the plane the slope is symmetric about, on the y axis where the wall's normal is level
        // with the slope's. That crossing is the loop's one cut, the other vertices are run on
        // through, and the one stretch runs from the cut all the way round, past the chain's
        // start, back to it. Its two ends are one cut: a segment ending at the upper end ends on
        // the stretch's own last section, not on its first a period back, and both ends run to
        // the one ball whose contact lies on the junction. The rim's edges are fitted intersection
        // curves whose tangents agree at the vertices only to within the tolerance (to 7.2e-7 at
        // one here), so the sections square to the chain either side of a vertex jump across the
        // junction by as much times the ball's reach, and none has its contact on it. Before, the
        // stretch's fit stalled at 3.6e-8, its last section the first a period back, square to
        // the next edge, and the round was made again cut at every vertex; or, where the cut's
        // vertex is so kinked, the junction was cut back to a contact off it by more than the
        // tolerance.
        let up = |z: f64| Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let block = extrude(
            &Profile::rect(Vec2::ZERO, 20.0, 20.0),
            &up(0.0),
            10.0,
            "block",
        );
        let cutter =
            [(4.0, 14.0, 16.0), (11.0, -14.0, 16.0)].map(|(z, x0, x1): (f64, f64, f64)| {
                let rect = Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0);
                Section::new(rect, up(z))
            });
        let slope = loft(&cutter, true, "slope").unwrap();
        let sloped = difference(&block.unwrap(), &slope).unwrap();
        let r = 0.5;
        for start in [0.0, FRAC_PI_2] {
            let quarter = |k: usize| {
                let ellipse = Segment::Ellipse {
                    center: Vec2::ZERO,
                    rotation: 0.0,
                    major: 4.0,
                    minor: 2.5,
                    start: start + 0.25 * TAU * k as f64,
                    sweep: 0.25 * TAU,
                };
                NamedSegment::new(ellipse, format!("q{k}"))
            };
            let rod = Profile::outline((0..4).map(quarter).collect());
            for boss in [false, true] {
                let body = if boss {
                    union(&sloped, &extrude(&rod, &up(0.0), 14.0, "rod").unwrap()).unwrap()
                } else {
                    difference(&sloped, &extrude(&rod, &up(0.0), 12.0, "rod").unwrap()).unwrap()
                };
                FELL_BACK.set(false);
                let b = crate::blend::fillet(&body, &[("rod.q0", "slope.side")], r, "r").unwrap();
                let what = format!("start {start}, boss {boss}");
                assert!(!FELL_BACK.get(), "{what}: made again cut at every vertex");
                assert!(check::check(&b).is_empty(), "{what}");
                let (q16, q32) = (
                    elliptic_rim_round_area(boss, r, 16),
                    elliptic_rim_round_area(boss, r, 32),
                );
                assert!((q16 - q32).abs() < 1e-13 * q32, "{q16} {q32}");
                let area: f64 = b
                    .face_ids()
                    .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "r"))
                    .map(|f| measure::face_area(&b, f))
                    .sum();
                assert!(
                    (area - q32).abs() < 1e-9 * q32,
                    "{what}: {area} against {q32}"
                );
            }
        }
    }

    /// A block that keeps, past x = 0, only what lies outside two cylinders of radius 5 standing
    /// on that plane, about x = 5 along z and along y, the two tangent to each other and to the
    /// plane at the origin; the block runs on to x = `far`. Their edge ends at the origin, and at
    /// x = 10, where they are tangent again, where `far` passes it: a quarter ellipse to the
    /// block's end at x = 5, or half of one between the two points. The edge, found at its
    /// point at x = 5 − 5/√2.
    fn crossed(far: f64) -> (Brep, EdgeId) {
        use crate::{
            boolean::difference,
            math::Vec2,
            profile::{NamedSegment, Profile},
            sweep::extrude,
        };
        let a = 5.0;
        let line = |p: (f64, f64), q: (f64, f64), name: &str| {
            NamedSegment::line(Vec2::new(p.0, p.1), Vec2::new(q.0, q.1), name)
        };
        let frame = |o: Vec3, z: Vec3| Frame::new(o, z, Vec3::X).unwrap();
        let block = extrude(
            &Profile::outline(vec![
                line((-6.0, -12.0), (far, -12.0), "side"),
                line((far, -12.0), (far, 6.0), "end"),
                line((far, 6.0), (-6.0, 6.0), "side"),
                line((-6.0, 6.0), (-6.0, -12.0), "side"),
            ]),
            &frame(Vec3::new(0.0, 0.0, -6.0), Vec3::Z),
            18.0,
            "block",
        )
        .unwrap();
        let w = extrude(
            &Profile::outline(vec![
                NamedSegment::arc(Vec2::new(a, 0.0), a, PI, PI, "w"),
                line((2.0 * a, 0.0), (2.0 * a, 8.0), "cut"),
                line((2.0 * a, 8.0), (0.0, 8.0), "cut"),
                line((0.0, 8.0), (0.0, 0.0), "cut"),
            ]),
            &frame(Vec3::new(0.0, 0.0, -8.0), Vec3::Z),
            22.0,
            "w",
        )
        .unwrap();
        let t = extrude(
            &Profile::outline(vec![
                NamedSegment::arc(Vec2::new(a, 0.0), a, PI, -PI, "t"),
                line((2.0 * a, 0.0), (2.0 * a, -8.0), "cut"),
                line((2.0 * a, -8.0), (0.0, -8.0), "cut"),
                line((0.0, -8.0), (0.0, 0.0), "cut"),
            ]),
            &frame(Vec3::new(0.0, 8.0, 0.0), -Vec3::Y),
            22.0,
            "t",
        )
        .unwrap();
        let body = difference(&difference(&block, &w).unwrap(), &t).unwrap();
        let (s, c) = (1.25 * PI).sin_cos();
        let (edge, d) = measure::edge_at(&body, Point3::new(a + a * c, a * s, -a * s)).unwrap();
        assert!(d < 1e-9);
        (body, edge)
    }

    /// `body` with `edge`'s curve made to stop 2e-6 short of each of `points` it ends at, as a
    /// boolean leaves a curve at a vertex it carries a tolerance on, and that vertex given the
    /// tolerance.
    fn stopped_short(body: &Brep, edge: EdgeId, points: &[Point3]) -> Brep {
        let mut out = body.clone();
        let x = out.edge(edge).clone();
        let curve = x.curve.clone().unwrap();
        let (mut lo, mut hi) = x.range;
        for &q in points {
            let step = |t: f64| 2e-6 / curve.d1(t).1.norm();
            if curve.eval(x.range.0).dist(q) < 1e-9 {
                assert!(out.vertex(x.start).point.dist(q) < 1e-9);
                lo += step(x.range.0);
                out.set_vertex_tolerance(x.start, 1e-5);
            } else {
                assert!(curve.eval(x.range.1).dist(q) < 1e-9);
                assert!(out.vertex(x.end).point.dist(q) < 1e-9);
                hi -= step(x.range.1);
                out.set_vertex_tolerance(x.end, 1e-5);
            }
        }
        out.recurve_edge(edge, curve, (lo, hi));
        out
    }

    #[test]
    fn a_round_dying_out_where_its_edge_stops_short_of_the_point_closes_on_the_point() {
        // The crossed cylinders' quarter ellipse, its round dying out at the origin where the two
        // faces touch, its curve then stopped short there: the faces still touch at the origin,
        // where the ball's contacts close, and the round closes there, taking what it took
        // before. Through the curve's end the sections' planes would hold no ball touching the
        // faces at one point, and no fit would close on the end.
        let (body, edge) = crossed(5.0);
        let r = 2.0;
        let whole = crate::blend::fillet_edges(&body, &[edge], r, "round").unwrap();
        let short = stopped_short(&body, edge, &[Point3::ZERO]);
        let shorted = crate::blend::fillet_edges(&short, &[edge], r, "round").unwrap();
        let taken = |b: &Brep| measure::volume(&body) - measure::volume(b);
        let (want, got) = (taken(&whole), taken(&shorted));
        assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
    }

    #[test]
    fn a_varying_balls_centre_moves_along_both_normals_as_its_radius_does() {
        // The centre's velocity meets each contact normal at the rate its distance from that
        // face changes, `side·r′`, and the chain's tangent at the rate the plane square to the
        // chain carries it: three conditions, solved here outright. The normals lean along the
        // chain, as where the feet leave that plane, so `m` has a part along the tangent, and the
        // sign of `dr` tells.
        let t = Vec3::new(0.3, 0.9, -0.2).unit().unwrap();
        let na = Vec3::new(0.8, -0.1, 0.5).unit().unwrap();
        let nb = Vec3::new(-0.2, -0.3, 0.9).unit().unwrap();
        let ahead = 1.7;
        for dr in [0.0, 0.4, -0.4] {
            let got = centre_rate(t, ahead, [na, nb], dr).unwrap();
            let want = solve3([na, nb, t], [dr, dr, ahead]).unwrap();
            assert!(got.dist(want) <= 1e-12, "{dr}: {got:?} against {want:?}");
        }
    }

    #[test]
    fn a_ball_whose_radius_runs_along_a_bent_edge_stands_abreast_of_the_point_that_sizes_it() {
        // The crossed cylinders' quarter ellipse P(θ) = (A + A cos θ, A sin θ, −A sin θ), θ from
        // π at the origin, where the faces touch and the round dies out, to 3π/2, rounded from 1
        // there to 2 at its other end. There the balls' feet leave the plane square to the edge.
        // Each point q of the round's contact with w is the foot of a ball whose centre stands r
        // off w, away from its axis, so at q + r·ν, and r off t, so A + r from t's axis: that
        // fixes r. The centre lies in the plane square to the edge at one point P(θ), and that
        // point must size the ball: r = r(L(θ)), L the edge's length from the origin, by
        // Simpson's rule on its speed A·√(sin²θ + 2cos²θ).
        let (body, edge) = crossed(5.0);
        let a = 5.0;
        let (r0, r1) = (1.0, 2.0);
        let out = crate::blend::fillet_variable(&body, edge, Point3::ZERO, r0, r1, "v").unwrap();
        assert!(
            crate::check::check(&out).is_empty(),
            "{:?}",
            crate::check::check(&out)
        );
        let speed = |t: f64| a * (t.sin().powi(2) + 2.0 * t.cos().powi(2)).sqrt();
        let length = |t: f64| {
            let n = 2000;
            let h = (t - PI) / n as f64;
            let sum: f64 = (0..=n)
                .map(|i| {
                    let w = if i == 0 || i == n {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    w * speed(PI + h * i as f64)
                })
                .sum();
            sum * h / 3.0
        };
        let total = length(1.5 * PI);
        let sized = |t: f64| r0 + (r1 - r0) * length(t) / total;
        let edge_at = |t: f64| Point3::new(a + a * t.cos(), a * t.sin(), -a * t.sin());
        let tangent = |t: f64| Vec3::new(-t.sin(), t.cos(), -t.cos());
        let bisect = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| {
            assert!(f(lo) * f(hi) <= 0.0, "no root between {lo} and {hi}");
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if f(lo) * f(mid) <= 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let named = |f: crate::topo::FaceId, feature: &str| {
            out.face(f).names.iter().any(|n| n.feature == feature)
        };
        let mut seen = 0;
        for e in out.edge_ids() {
            let faces: Vec<_> = out
                .edge_uses(e)
                .iter()
                .map(|&c| out.coedge_face(c))
                .collect();
            if !(faces.iter().any(|&f| named(f, "v")) && faces.iter().any(|&f| named(f, "w"))) {
                continue;
            }
            let x = out.edge(e);
            let curve = x.curve.as_ref().unwrap();
            for k in 1..10 {
                let q = curve.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 10.0);
                let Some(nu) = Vec3::new(q.x - a, q.y, 0.0).unit() else {
                    continue;
                };
                let centre = |r: f64| q + nu * r;
                let off_t = |r: f64| {
                    let c = centre(r);
                    ((c.x - a).powi(2) + c.z.powi(2)).sqrt() - a - r
                };
                let r = bisect(&off_t, 0.5, 3.0);
                let c = centre(r);
                let around = (q.y).atan2(q.x - a).rem_euclid(TAU);
                let abreast = |t: f64| (c - edge_at(t)).dot(tangent(t));
                let t = bisect(
                    &abreast,
                    (around - 0.4).max(PI),
                    (around + 0.4).min(1.5 * PI),
                );
                assert!(
                    (r - sized(t)).abs() <= 1e-6,
                    "at {q:?}: {r} against {}",
                    sized(t)
                );
                seen += 1;
            }
        }
        assert!(
            seen >= 9,
            "the round's contact with w sampled at {seen} points"
        );
    }

    #[test]
    fn a_round_of_one_edge_dying_out_at_both_ends_closes_on_both_points() {
        // The crossed cylinders run on to x = 10, where they touch again: their one edge, half an
        // ellipse, dies out at both ends, each end's planes turned and moved toward its own
        // point. Stopped short at both ends, the round closes on both points, taking what it took
        // before.
        let (body, edge) = crossed(16.0);
        let r = 2.0;
        let whole = crate::blend::fillet_edges(&body, &[edge], r, "round").unwrap();
        let short = stopped_short(&body, edge, &[Point3::ZERO, Point3::new(10.0, 0.0, 0.0)]);
        let shorted = crate::blend::fillet_edges(&short, &[edge], r, "round").unwrap();
        let taken = |b: &Brep| measure::volume(&body) - measure::volume(b);
        let (want, got) = (taken(&whole), taken(&shorted));
        assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
    }
}
