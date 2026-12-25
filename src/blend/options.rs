//! Selections, sizes and settings for edge blends.

use super::{CHAIN_ANGLE, EdgeName, Kind, Pairs, Picked, Rims, Skip, rolling, shaped, twins};
use crate::{
    Error, Result,
    ctx::Ctx,
    error::invalid,
    math::{Point3, Vec2, Vec3},
    tol,
    topo::{Brep, EdgeId, FaceId},
};
use std::f64::consts::PI;

/// The edges to blend, by name or by id.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Edges<'a> {
    /// Select by pairs of face names.
    Names(&'a [EdgeName<'a>]),
    /// Select the edges themselves.
    Ids(&'a [EdgeId]),
    /// Ids with the face a two-distance or angled chamfer is measured from.
    /// The face must lie beside each edge or its chain, or be the rest of one of the
    /// edge's own faces, on one surface with it across a split at an end of the edge.
    OnFace(&'a [EdgeId], FaceId),
}

/// The size of a fillet. For a section blend the constant is its setback or G2 offset.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum Radius<'a> {
    /// Use one size along all selected edges.
    Constant(f64),
    /// The chain of one edge, starting at the end nearest `from`, as in
    /// [`super::fillet_variable`]. A closed chain needs equal radii.
    Variable {
        from: Point3,
        r_from: f64,
        r_to: f64,
    },
    /// Circular sections square to one tangent chain. Each pair gives a point on
    /// the chain and a positive radius. Interpolate linearly by arc length in
    /// chain order, including across the seam of a closed chain. An open edge
    /// needs stations at both ends and square end planes. On a closed planar
    /// rim with upright walls, keep the radius constant on each circular arc.
    /// Where the round lies inside the arc (a pocket floor or convex top),
    /// its radius cannot exceed the arc's. A boss base rounds outward and
    /// has no such limit. Slope changes leave creases.
    /// Select one seed edge. The faces are named `<feature>.round`.
    Piecewise { stations: &'a [(Point3, f64)] },
    /// One radius per edge, as in [`super::fillet_radii`]. Each name must pick one edge.
    PerEdge(&'a [f64]),
    /// One setback per edge. [`super::fillet_setback`] builds equal setbacks.
    Setback { radius: f64, setbacks: &'a [f64] },
}

/// The first distance is on [`EdgeName::a`] or the face in [`Edges::OnFace`].
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub enum ChamferSize {
    /// Set back the same distance on both faces.
    Distance(f64),
    /// Set back the first distance on the first face and the second on the other.
    Two(f64, f64),
    /// The angle in radians, as in [`super::chamfer_distance_angle`]. On constant sections
    /// the nearest pick along the chain sets the second distance, the lower edge id breaking
    /// ties. Unequal distances require convex edges and a convex corner where groups meet.
    DistanceAngle { distance: f64, angle: f64 },
}

macro_rules! setting {
    ($(#[$doc:meta])* $name:ident { $($variants:tt)* }) => {
        $(#[$doc])*
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
        #[non_exhaustive]
        pub enum $name { $($variants)* }
    };
}

setting! {
    /// How a round meets an unnamed sharp edge of the opposite convexity.
    RimOther {
        /// The ball touches the edge at full radius.
        #[default]
        Ride,
        /// Extend the contact face and limit the round to its side of the face beyond, which
        /// must be a plane, cylinder, cone, sphere or torus.
        Extend,
        /// Reduce the radius so the contact follows the edge.
        Shrink,
    }
}

setting! {
    /// How two blends meet across a sharp edge of opposite convexity, as at a post's foot.
    /// This includes a kink within the chain angle, whether one edge or both were picked.
    CornerOther {
        /// Run the blends on to their common crease.
        #[default]
        Miter,
        /// Sweep the section around the sharp edge. Only constant circular fillets support this.
        Sweep,
    }
}

setting! {
    /// How two blends meet across a sharp edge of the same convexity.
    CornerSame {
        /// Trim the two blends against each other where the ball cannot touch the edge.
        #[default]
        Miter,
    }
}

setting! {
    /// How a round meets an unnamed sharp edge of the same convexity.
    RimSame {
        /// Run on at full radius and cut the round by the faces it meets.
        #[default]
        Cut,
        /// Reduce the radius so the contact follows the edge.
        Shrink,
    }
}

setting! {
    /// What to do where the ball cannot ride a rim or shrink to it.
    Fallback {
        /// Run on at full radius and cut the round by the faces it meets. A fillet of one radius
        /// that would run on so past a rim its ball can ride is [`Error::Unsupported`].
        #[default]
        Cut,
        /// Refuse the input: a round that would be made run on and cut, its ball having a rim
        /// to ride and not riding it, is [`Error::InvalidInput`].
        Refuse,
    }
}

setting! {
    /// How a contact crosses a smooth edge onto a flat face or one curving the other way.
    OntoOther {
        /// Roll onto the face without a crease.
        #[default]
        Roll,
    }
}

setting! {
    /// How a contact crosses a smooth edge onto a face curving the same way.
    OntoSame {
        /// Keep the radius and trim the round against the face along a crease.
        #[default]
        Trim,
        /// Roll onto the face, refusing a ball larger than its radius of curvature.
        Roll,
    }
}

setting! {
    /// Which round goes first at a vertex where one selected edge differs in convexity.
    Order {
        /// Round the odd edge first.
        #[default]
        OddFirst,
        /// Round the odd edge last.
        OddLast,
    }
}

setting! {
    /// How a round ends at a vertex with one selected edge.
    FilletEnd {
        /// Run on and cut the round by the end face.
        #[default]
        Cap,
        /// Close the end with a vertex blend.
        Blend,
    }
}

setting! {
    /// How the radius varies with the fraction `t` of the chain's length from the starting end.
    Law {
        /// Interpolate the two radii linearly in `t`.
        #[default]
        Linear,
        /// Interpolate the two radii at `3t² − 2t³`, with zero slope at both ends.
        Cubic,
    }
}

impl Measure {
    /// The straight distance from a point of a circle of `radius` to the point `distance` from it
    /// by this measure: itself, or the chord under that arc, which must be less than a half turn.
    pub(super) fn chord(self, distance: f64, radius: f64) -> Result<f64> {
        match self {
            Measure::Straight => Ok(distance),
            Measure::AlongFace if distance >= PI * radius - tol::LINEAR => {
                Err(Error::InvalidInput(format!(
                    "a chamfer of {distance} along a face curved to a radius of {radius}, past \
                     the far side of it"
                )))
            }
            Measure::AlongFace => Ok(2.0 * radius * (0.5 * distance / radius).sin()),
        }
    }
}

impl Law {
    /// The share of the way from the first radius to the second at the fraction `t` of the
    /// chain's length, and on past either end of it, where a round runs on to the faces that
    /// end it: by the same line or cubic, which leaves each end level.
    pub(super) fn at(self, t: f64) -> f64 {
        match self {
            Law::Linear => t,
            Law::Cubic => t * t * (3.0 - 2.0 * t),
        }
    }

    /// How fast [`Law::at`] grows with `t`.
    pub(super) fn rate(self, t: f64) -> f64 {
        match self {
            Law::Linear => 1.0,
            Law::Cubic => 6.0 * t * (1.0 - t),
        }
    }
}

setting! {
    /// How three or more chamfers meet at a corner.
    Corner {
        /// Accept either a point or a flat.
        #[default]
        Either,
        /// Run the bevel planes on to the point where they meet.
        Point,
        /// Cut three bevels by the plane through the three crossings of their contact lines.
        Flat,
    }
}

setting! {
    /// How a chamfer distance or conic setback is measured in the plane square to the edge.
    Measure {
        /// Take the straight distance from the edge to the contact.
        #[default]
        Straight,
        /// Follow the face from the edge to the contact.
        AlongFace,
    }
}

/// The section across a fillet. Of the other fillet settings, a section that is not circular
/// takes only [`RimOther::Extend`] and [`FilletOptions::keep`], which no ball is needed to
/// define.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum FilletSection {
    /// The round has a circular section.
    Circular,
    /// As in [`super::fillet_conic`], with the measure of the setback.
    Conic { rho: f64, measure: Measure },
    /// As in [`super::fillet_g2`].
    CurvatureContinuous { center: f64 },
    /// As in [`super::fillet_section`].
    Given { ctrl: Vec<Vec2>, weights: Vec<f64> },
}

/// Settings for [`fillet_with`]. Defaults give [`super::fillet`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct FilletOptions {
    /// Maximum turn along a chain, in radians, from 0 to π/18.
    pub chain_angle: f64,
    pub section: FilletSection,
    /// Two rounds across a sharp edge of opposite convexity. Defaults to a miter.
    /// Also applies at a kink followed within `chain_angle`.
    pub corner_other: CornerOther,
    /// Two rounds across a sharp edge of the same convexity. Always a miter.
    pub corner_same: CornerSame,
    /// Contact reaching a sharp edge of opposite convexity.
    pub rim_other: RimOther,
    /// Contact reaching a sharp edge of matching convexity.
    pub rim_same: RimSame,
    /// Where the ball cannot ride the rim or shrink to it.
    pub fallback: Fallback,
    /// Contacts crossing a smooth edge onto a face curving the other way or flat.
    pub onto_other: OntoOther,
    /// Contacts crossing onto a face curving the same way.
    pub onto_same: OntoSame,
    /// Which round goes first at a corner of mixed convexity.
    pub order: Order,
    /// How a single round ends at a vertex.
    pub end: FilletEnd,
    /// A point on each face of a feature to put back after rounding.
    pub keep: Vec<Point3>,
    /// How a variable radius changes with length.
    pub law: Law,
}

impl Default for FilletOptions {
    fn default() -> Self {
        Self {
            chain_angle: CHAIN_ANGLE,
            section: FilletSection::Circular,
            corner_other: CornerOther::Miter,
            corner_same: CornerSame::Miter,
            rim_other: RimOther::Ride,
            rim_same: RimSame::Cut,
            fallback: Fallback::Cut,
            onto_other: OntoOther::Roll,
            onto_same: OntoSame::Trim,
            order: Order::OddFirst,
            end: FilletEnd::Cap,
            keep: Vec::new(),
            law: Law::Linear,
        }
    }
}

/// Settings for [`chamfer_with`]. Defaults give [`super::chamfer`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ChamferOptions {
    /// Maximum turn along a chain, in radians, from 0 to π/18.
    pub chain_angle: f64,
    /// How three or more bevels meet.
    pub corner: Corner,
    /// Two bevels across an edge of opposite convexity. Only a miter is built.
    pub corner_other: CornerOther,
    /// Two bevels across an edge of the same convexity. Always a miter.
    pub corner_same: CornerSame,
    /// How distances are measured on a curved face.
    pub measure: Measure,
}

impl Default for ChamferOptions {
    fn default() -> Self {
        Self {
            chain_angle: CHAIN_ANGLE,
            corner: Corner::Either,
            corner_other: CornerOther::Miter,
            corner_same: CornerSame::Miter,
            measure: Measure::Straight,
        }
    }
}

fn unsupported<T>(setting: &str) -> Result<T> {
    Err(Error::Unsupported(format!("blend setting {setting}")))
}

macro_rules! builders {
    ($($field:ident: $ty:ty),+ $(,)?) => {
        $(
            #[must_use]
            pub fn $field(self, $field: $ty) -> Self {
                Self { $field, ..self }
            }
        )+

        fn check_settings(&self) -> Result<()> {
            let defaults = Self::default();
            $(
                if self.$field != defaults.$field {
                    return unsupported(stringify!($field));
                }
            )+
            Ok(())
        }
    };
}

impl FilletOptions {
    builders! {
        chain_angle: f64, rim_other: RimOther, rim_same: RimSame, fallback: Fallback,
        onto_other: OntoOther, onto_same: OntoSame, order: Order, end: FilletEnd,
        keep: Vec<Point3>, law: Law, section: FilletSection,
        corner_other: CornerOther, corner_same: CornerSame,
    }
}

impl ChamferOptions {
    builders! {
        chain_angle: f64, corner: Corner, measure: Measure,
        corner_other: CornerOther, corner_same: CornerSame,
    }
}

/// Round the selected edges with the given settings. Unbuilt settings return
/// [`Error::Unsupported`] naming the setting.
pub fn fillet_with(
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    twins::fillet_with(&Ctx::NONE, body, edges, radius, options, feature)
}

/// Bevel the selected edges with the given settings. Unbuilt settings return
/// [`Error::Unsupported`] naming the setting.
pub fn chamfer_with(
    body: &Brep,
    edges: Edges,
    size: ChamferSize,
    options: &ChamferOptions,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_with(&Ctx::NONE, body, edges, size, options, feature)
}

impl Edges<'_> {
    /// The edges selected, before following their chains.
    pub(super) fn selected(self, body: &Brep) -> Result<Vec<Picked>> {
        let ids = match self {
            Self::Names(pairs) => return super::named(body, pairs, &Skip::default(), true),
            Self::Ids(ids) | Self::OnFace(ids, _) => ids,
        };
        let pick = |(i, &edge): (usize, &EdgeId)| {
            let uses = if edge.index() < body.edge_ids().count() {
                body.edge_uses(edge)
            } else {
                &[]
            };
            let &[a, b] = uses else {
                return invalid("a blended edge must lie between two faces");
            };
            let faces = [body.coedge_face(a), body.coedge_face(b)];
            if faces[0] == faces[1] {
                return invalid("a blended edge must lie between two faces");
            }
            Ok(Picked {
                edge,
                faces,
                coedges: [a, b],
                pairs: [i].into(),
            })
        };
        ids.iter().enumerate().map(pick).collect()
    }
}

fn positive(d: f64) -> bool {
    d.is_finite() && d > tol::LINEAR
}

fn check_angle(angle: f64) -> Result<()> {
    if !(0.0..=PI / 18.0).contains(&angle) {
        return invalid("chain_angle must be between 0 and 10 degrees");
    }
    Ok(())
}

fn check_radius(radius: Radius) -> Result<()> {
    let fits = match radius {
        Radius::Constant(r) => positive(r),
        Radius::Piecewise { stations } => {
            if stations.len() < 2 || stations.iter().any(|(p, _)| !p.is_finite()) {
                return invalid("a piecewise fillet needs at least two finite station points");
            }
            stations.iter().all(|&(_, r)| positive(r))
        }
        Radius::Variable { from, r_from, r_to } => {
            if !from.is_finite() {
                return invalid("a variable fillet starts nearest a finite point");
            }
            positive(r_from) && positive(r_to)
        }
        Radius::PerEdge([]) | Radius::Setback { setbacks: [], .. } => {
            return invalid("a fillet needs one size per edge");
        }
        Radius::PerEdge(radii) => radii.iter().copied().all(positive),
        Radius::Setback { radius, setbacks } => {
            if setbacks.iter().any(|&s| !s.is_finite() || s <= radius) {
                return invalid("a corner must be set back further than its radius");
            }
            positive(radius)
        }
    };
    if !fits {
        return invalid("a blend's size must be positive");
    }
    Ok(())
}

fn check_section(section: &FilletSection) -> Result<()> {
    match section {
        FilletSection::Conic { rho, .. } if !(*rho > 0. && *rho < 1.) => {
            invalid("a conic's rho lies between 0 and 1")
        }
        FilletSection::CurvatureContinuous { center } if !positive(*center) => {
            invalid("a G2 fillet's center radius must be positive")
        }
        // Control points are in units of the setback, which `check_radius` has checked.
        FilletSection::Given { ctrl, weights } => shaped::given_section(1.0, ctrl, weights),
        _ => Ok(()),
    }
}

fn check_keep(body: &Brep, picked: &[Picked], keep: &[Point3]) -> Result<()> {
    for &point in keep {
        let free = |(f, d)| d <= tol::LINEAR && !picked.iter().any(|pk| pk.faces.contains(&f));
        if !point.is_finite() || !crate::measure::face_at(body, point).is_some_and(free) {
            return invalid("keep needs a point on a face without a selected edge");
        }
    }
    Ok(())
}

/// [`fillet_in`] with the features of `options.keep` made again after the rounds are: with
/// `bare` the body less the kept faces, its gaps closed by their neighbours run on, the rounds
/// of `bare`, less what closing the gaps filled, with what it took away. Where a round fills
/// over a pocket's mouth, the pocket is cut on through the fill by its walls run on, and where
/// one cuts under a boss, the boss is run on down to the round ([`Kept::run_on`]); a feature
/// that cannot be is refused, never left a closed void or standing over a gap. Each edge picked
/// by id is the edge of `bare` it lies along, two that closing a gap joins being one.
fn fillet_keeping(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    use crate::boolean::twins::{difference, intersection, union};
    let unbuilt = |why: &str| Error::Unsupported(format!("blend setting keep: {why}"));
    // Each feature is taken out on its own: the kept faces that share edges, one after another.
    let mut bare = body.clone();
    let mut features: Vec<Kept> = Vec::new();
    let mut left: Vec<Point3> = options.keep.clone();
    while let Some(&first) = left.first() {
        let at = |p: Point3| {
            crate::measure::face_at(&bare, p)
                .filter(|&(_, off)| off <= tol::LINEAR)
                .map(|(f, _)| f)
        };
        let kept: Vec<FaceId> = left.iter().filter_map(|&p| at(p)).collect();
        let Some(seed) = at(first) else {
            return Err(unbuilt("a kept face that goes with another kept feature"));
        };
        let edges_of = |f: FaceId| -> Vec<EdgeId> {
            let loops = &bare.face(f).loops;
            loops
                .iter()
                .flat_map(|&lp| bare.lp(lp).coedges.iter().map(|&c| bare.coedge(c).edge))
                .collect()
        };
        let mut feature = vec![seed];
        let mut next = 0;
        while next < feature.len() {
            let mine = edges_of(feature[next]);
            for &f in &kept {
                if !feature.contains(&f) && edges_of(f).iter().any(|e| mine.contains(e)) {
                    feature.push(f);
                }
            }
            next += 1;
        }
        left.retain(|&p| !at(p).is_some_and(|f| feature.contains(&f)));
        let closed =
            crate::edit::twins::delete_faces(ctx, &bare, &feature).map_err(|e| match e {
                Error::Unsupported(why) => unbuilt(&why),
                e => e,
            })?;
        features.push(Kept {
            faces: feature,
            before: std::mem::replace(&mut bare, closed),
        });
    }
    // The sizes given one to an edge, by the edges of `bare`.
    let sizes: Option<&[f64]> = match radius {
        Radius::PerEdge(radii) => Some(radii),
        Radius::Setback { setbacks, .. } => Some(setbacks),
        _ => None,
    };
    let mut ids: Vec<EdgeId> = Vec::new();
    let mut sized: Vec<f64> = Vec::new();
    if let Edges::Ids(given) | Edges::OnFace(given, _) = edges {
        for (i, &e) in given.iter().enumerate() {
            let edge = body.edge(e);
            let Some(curve) = &edge.curve else {
                return Err(unbuilt("a picked edge of no length"));
            };
            let middle = curve.eval(0.5 * (edge.range.0 + edge.range.1));
            let on = crate::measure::edge_at(&bare, middle).filter(|&(_, off)| off <= tol::LINEAR);
            let Some((on, _)) = on else {
                return Err(unbuilt("a picked edge that goes with the kept faces"));
            };
            let size = sizes.map(|s| s[i]);
            match ids.iter().position(|&had| had == on) {
                Some(k) if size.is_some_and(|size| size != sized[k]) => {
                    return invalid("keep joins two picked edges of different sizes");
                }
                Some(_) => {}
                None => {
                    ids.push(on);
                    sized.extend(size);
                }
            }
        }
    }
    let on_bare = match edges {
        Edges::Names(pairs) => Edges::Names(pairs),
        Edges::Ids(_) => Edges::Ids(&ids),
        Edges::OnFace(_, first) => Edges::OnFace(&ids, first),
    };
    let radius = match radius {
        Radius::PerEdge(_) => Radius::PerEdge(&sized),
        Radius::Setback { radius, .. } => Radius::Setback {
            radius,
            setbacks: &sized,
        },
        other => other,
    };
    let size = match radius {
        Radius::Constant(r) => r,
        Radius::Piecewise { .. } => unreachable!("piecewise fillets refuse keep"),
        Radius::Variable { r_from, r_to, .. } => r_from.max(r_to),
        Radius::PerEdge(radii) => radii.iter().copied().fold(0.0, f64::max),
        Radius::Setback { radius, setbacks } => setbacks.iter().copied().fold(radius, f64::max),
    };
    let rounded = fillet_in(
        ctx,
        &bare,
        on_bare,
        radius,
        &options.clone().keep(Vec::new()),
        feature,
    )?;
    let whole = |b: &Brep| b.solid_ids().next().is_some();
    let filled = difference(ctx, &bare, body)?;
    let taken = difference(ctx, body, &bare)?;
    let mut out = rounded.clone();
    if whole(&filled) {
        out = difference(ctx, &out, &filled)?;
    }
    if whole(&taken) {
        out = union(ctx, &out, &taken)?;
    }
    // A pocket a round fills over is cut on through the fill, and a boss a round cuts under is
    // run on down to the round: each by its own walls, from the face they stood in.
    let rays = crate::rays::Rays::new(&rounded)?;
    let step = 1e-3 * size;
    let mut open: Vec<Point3> = Vec::new();
    let mut stood: Vec<Point3> = Vec::new();
    let mut after = features.iter().skip(1).map(|k| &k.before).chain([&bare]);
    for kept in &features {
        let closed = after.next().expect("one solid after each feature");
        for (pocket, part) in [
            (true, difference(ctx, closed, &kept.before)?),
            (false, difference(ctx, &kept.before, closed)?),
        ] {
            if !whole(&part) {
                continue;
            }
            for (mouth, lid) in kept.mouths(&part) {
                let past: Vec<Point3> = lid.iter().map(|&(p, n)| p + n * step).collect();
                // Under a fill the way out of a pocket is in the rounded solid; over a cut the
                // way into the body from a boss is out of it.
                let worked_against = past.iter().any(|&p| {
                    rays.side(p)
                        == if pocket {
                            crate::rays::Side::Inside
                        } else {
                            crate::rays::Side::Outside
                        }
                });
                if !worked_against {
                    continue;
                }
                ctx.poll()?;
                let run_on = kept.run_on(ctx, &part, mouth, &lid, pocket, 4.0 * size, feature)?;
                if pocket {
                    out = difference(ctx, &out, &difference(ctx, &run_on, &bare)?)?;
                    open.extend(past);
                } else {
                    out = union(ctx, &out, &intersection(ctx, &run_on, &bare)?)?;
                    stood.extend(past);
                }
            }
        }
    }
    if open.is_empty() && stood.is_empty() {
        return Ok(out);
    }
    // Run on, a wall may meet another or the body before it clears the round: the pocket is
    // then not open through the fill, or the boss not down on the round.
    let made = crate::rays::Rays::new(&out)?;
    let voids = |b: &Brep| -> usize {
        b.solid_ids()
            .map(|s| b.solid(s).shells.len() - b.solid(s).outer)
            .sum()
    };
    if open
        .iter()
        .any(|&p| made.side(p) == crate::rays::Side::Inside)
        || stood
            .iter()
            .any(|&p| made.side(p) == crate::rays::Side::Outside)
        || voids(&out) > voids(body)
    {
        return Err(unbuilt(
            "a kept feature whose walls, run on through the round, meet each other or the body \
             before they clear it",
        ));
    }
    Ok(out)
}

/// A feature [`FilletOptions::keep`] names: its faces in the solid it was taken out of.
struct Kept {
    faces: Vec<FaceId>,
    before: Brep,
}

impl Kept {
    /// Each face of `before` the feature opens into or stands on, with points of the feature's
    /// own face there and the way out of it: of `part`, what taking the feature out filled or
    /// took away, the faces on that face's surface.
    fn mouths(&self, part: &Brep) -> Vec<(FaceId, Vec<(Point3, Vec3)>)> {
        let b = &self.before;
        let mut mouths: Vec<FaceId> = Vec::new();
        for &f in &self.faces {
            for &lp in &b.face(f).loops {
                for &c in &b.lp(lp).coedges {
                    for &u in b.edge_uses(b.coedge(c).edge) {
                        let g = b.coedge_face(u);
                        if !self.faces.contains(&g) && !mouths.contains(&g) {
                            mouths.push(g);
                        }
                    }
                }
            }
        }
        mouths
            .into_iter()
            .map(|m| {
                let lid: Vec<(Point3, Vec3)> = part
                    .face_ids()
                    .filter(|&f| {
                        crate::boolean::same_domain(&part.face(f).surface, &b.face(m).surface)
                    })
                    .flat_map(|f| crate::measure::face_samples(part, f, 8))
                    .collect();
                (m, lid)
            })
            .filter(|(_, lid)| !lid.is_empty())
            .collect()
    }

    /// The feature's walls at `mouth` run on past it within `reach` of its `lid` there: out of
    /// the solid from a `pocket`, into it from a boss. The space on the feature's side of each
    /// wall that meets the mouth, past the mouth's face, and short of every other face the
    /// feature opens into or stands on. Before the mouth cuts it, that space must hold all of
    /// `part`, the feature, within its reach: where the walls' sides meet in less, as a slot's
    /// two half cylinders do, part of the feature would be left as it was, a pocket sealed under
    /// its fill, and the feature is refused.
    #[allow(clippy::too_many_arguments)]
    fn run_on(
        &self,
        ctx: &Ctx,
        part: &Brep,
        mouth: FaceId,
        lid: &[(Point3, Vec3)],
        pocket: bool,
        reach: f64,
        feature: &str,
    ) -> Result<Brep> {
        let b = &self.before;
        let unbuilt = |why: &str| Error::Unsupported(format!("blend setting keep: {why}"));
        let (mut lo, mut hi) = (lid[0].0, lid[0].0);
        for &(p, _) in lid {
            lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let at = lo + (hi - lo) * 0.5;
        let reach = lo.dist(hi) + reach;
        let step = 1e-3 * reach;
        let meets = |f: FaceId, g: FaceId| {
            b.face(f).loops.iter().any(|&lp| {
                b.lp(lp).coedges.iter().any(|&c| {
                    b.edge_uses(b.coedge(c).edge)
                        .iter()
                        .any(|&u| b.coedge_face(u) == g)
                })
            })
        };
        // A point of a face of the solid and the way out of the solid there.
        let on = |f: FaceId| crate::measure::face_samples(b, f, 6).into_iter().next();
        let mut space = super::cube(at, reach, feature)?;
        let mut cut = |bound: super::Bound| -> Result<()> {
            space = super::bounded(&space, &bound, at, 2.0 * reach, feature)?;
            Ok(())
        };
        for &w in self.faces.iter().filter(|&&w| meets(w, mouth)) {
            let Some((p, n)) = on(w) else {
                return Err(unbuilt("a kept wall with no point to run it on from"));
            };
            // A pocket lies out of the solid from its wall, and a boss in from it.
            let side = p + n * if pocket { step } else { -step };
            let Some(wall) = super::bound(b, w, side, false) else {
                return Err(unbuilt(&format!(
                    "a kept feature to run on through its round along {}",
                    b.face(w).surface.a_kind()
                )));
            };
            cut(wall)?;
        }
        // Short of the feature's other mouths: the solid's side of each.
        let others = self.faces.iter().flat_map(|&f| {
            b.face(f).loops.iter().flat_map(move |&lp| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .flat_map(move |&c| b.edge_uses(b.coedge(c).edge).iter().copied())
            })
        });
        let mut seen = vec![mouth];
        for u in others {
            let g = b.coedge_face(u);
            if self.faces.contains(&g) || seen.contains(&g) {
                continue;
            }
            seen.push(g);
            if let Some((p, n)) = on(g)
                && let Some(face) = super::bound(b, g, p - n * step, true)
            {
                cut(face)?;
            }
        }
        // The walls' sides must meet in all of the feature that lies within their reach.
        use crate::boolean::twins::{difference, intersection};
        let near = intersection(ctx, part, &super::cube(at, reach, feature)?)?;
        let left = difference(ctx, &near, &space)?;
        if crate::measure::volume(&left) > 1e-9 * crate::measure::volume(&near) {
            return Err(unbuilt(
                "a kept feature whose outline is not the meet of its walls' sides, to run on \
                 through its round",
            ));
        }
        // Past the mouth: out of the solid from a pocket, into it from a boss.
        let (p, n) = lid[0];
        if let Some(face) = super::bound(b, mouth, p + n * step, true) {
            space = super::bounded(&space, &face, at, 2.0 * reach, feature)?;
        }
        Ok(space)
    }
}

pub(super) fn fillet_in(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    radius: Radius,
    options: &FilletOptions,
    feature: &str,
) -> Result<Brep> {
    use FilletSection::*;
    use Radius::*;
    let chain_angle = options.chain_angle;
    check_angle(chain_angle)?;
    check_radius(radius)?;
    check_section(&options.section)?;
    if let Edges::OnFace(..) = edges {
        return invalid("a fillet takes no first face");
    }
    // What the build takes goes back to its default, so `check_settings` finds only the rest.
    let mut unbuilt = options.clone();
    if let Piecewise { stations } = radius {
        unbuilt.chain_angle = CHAIN_ANGLE;
        unbuilt.check_settings()?;
        let picked = edges.selected(body)?;
        if picked.len() != 1 {
            return invalid("a piecewise fillet takes one seed edge");
        }
        return rolling::piecewise(
            ctx,
            body,
            super::run_on(body, picked, chain_angle),
            stations,
            feature,
        );
    }
    let rim = options.rim_other;
    match (radius, &options.section) {
        (Constant(_), Circular) => {
            unbuilt.chain_angle = CHAIN_ANGLE;
            unbuilt.corner_other = CornerOther::Miter;
        }
        (Constant(_), _) => unbuilt.section = Circular,
        _ => {}
    }
    if rim == RimOther::Extend {
        unbuilt.rim_other = RimOther::Ride;
    }
    // Only a ball rides a rim, and so can find that it cannot: no other section does.
    if let Circular = options.section {
        unbuilt.fallback = Fallback::Cut;
    }
    let fallback = options.fallback;
    let rims = Rims {
        other: rim,
        fallback: options.fallback,
        corner_other: options.corner_other,
    };
    // Only a radius that varies along its chain has a law to follow.
    unbuilt.law = Law::Linear;
    let picked = match (radius, &options.section) {
        // The build picks these edges itself, so pick them here only if a setting stops it.
        (Constant(_), Circular) if unbuilt.check_settings().is_ok() && options.keep.is_empty() => {
            Vec::new()
        }
        _ => edges.selected(body)?,
    };
    let ids: Vec<EdgeId> = picked.iter().map(|pk| pk.edge).collect();
    let one_each = |sizes: &[f64]| {
        // A name that picks several edges, or an edge two names pick, leaves its size in doubt.
        let paired = (0..).zip(&picked).all(|(i, pk)| pk.pairs == [i].into());
        if sizes.len() != ids.len() || !paired {
            return invalid("a fillet needs one size per edge");
        }
        Ok(())
    };
    let with = |ids: &[EdgeId], radii: &[f64]| -> Vec<_> {
        ids.iter().copied().zip(radii.iter().copied()).collect()
    };
    match radius {
        Piecewise { .. } => unreachable!("built above"),
        Constant(_) => {}
        Variable { r_from, r_to, .. } => {
            if ids.len() != 1 {
                return invalid("a variable fillet takes one edge");
            }
            let chain = super::run_on(body, picked.clone(), chain_angle);
            if (r_from - r_to).abs() > tol::LINEAR && rolling::closed(body, &chain) {
                return invalid("a variable fillet on a closed chain needs equal radii");
            }
        }
        PerEdge(radii) => {
            one_each(radii)?;
            shaped::check_radii(body, &with(&ids, radii))?;
        }
        Setback { setbacks, .. } => {
            one_each(setbacks)?;
            shaped::setback_corner(body, &ids, setbacks)?;
        }
    }
    check_keep(body, &picked, &options.keep)?;
    unbuilt.keep = Vec::new();
    unbuilt.check_settings()?;
    if !options.keep.is_empty() {
        return fillet_keeping(ctx, body, edges, radius, options, feature);
    }
    if let (Constant(r), Circular) = (radius, &options.section) {
        return match edges {
            Edges::Names(pairs) => super::fillet_named_in(
                ctx,
                body,
                Pairs(pairs, chain_angle, rims, Corner::Either),
                r,
                feature,
            ),
            Edges::Ids(ids) | Edges::OnFace(ids, _) => {
                let kind = Kind::Fillet { radius: r };
                super::blend_edges(
                    ctx,
                    body,
                    ids,
                    chain_angle,
                    (rims, Corner::Either),
                    kind,
                    feature,
                )
            }
        };
    }
    let build = |body: &Brep, ids: &[EdgeId]| match (radius, &options.section) {
        (Piecewise { .. }, _) => unreachable!("built above"),
        (Constant(r), Conic { rho, measure }) => {
            shaped::fillet_conic_in(ctx, body, ids, r, (*rho, *measure), feature)
        }
        (Constant(r), CurvatureContinuous { center }) => {
            shaped::fillet_g2_in(ctx, body, ids, r, *center, feature)
        }
        (Constant(r), Given { ctrl, weights }) => {
            shaped::fillet_section_in(ctx, body, ids, r, ctrl, weights, feature)
        }
        (Constant(_), Circular) => unreachable!("built above"),
        (Variable { from, r_from, r_to }, _) => shaped::fillet_variable_in(
            ctx,
            body,
            ids[0],
            from,
            r_from,
            r_to,
            (options.law, fallback),
            feature,
        ),
        (PerEdge(radii), _) => {
            shaped::fillet_radii_in(ctx, body, &with(ids, radii), fallback, feature)
        }
        (Setback { radius, setbacks }, _) => {
            if setbacks.iter().any(|&s| s != setbacks[0]) {
                return Err(Error::Unsupported("unequal setbacks".into()));
            }
            shaped::fillet_setback_in(ctx, body, ids, radius, (setbacks[0], fallback), feature)
        }
    };
    if rim != RimOther::Extend {
        return build(body, &ids);
    }
    // Each edge of the chains with the reach of its own blend: a section's setback along its
    // faces, a round's radius, the larger where it varies.
    let chain = super::run_on(body, picked.clone(), chain_angle);
    let size = |pk: &Picked| match radius {
        Piecewise { .. } => unreachable!("built above"),
        Constant(d) => Kind::Chamfer {
            setback: [d; 2],
            measure: Measure::Straight,
        },
        Variable { r_from, r_to, .. } => Kind::Fillet {
            radius: r_from.max(r_to),
        },
        PerEdge(radii) => Kind::Fillet {
            radius: pk.pairs.first().map_or(radii[0], |&i| radii[i]),
        },
        Setback { radius, .. } => Kind::Fillet { radius },
    };
    let sized: Vec<(&Picked, Kind)> = chain.iter().map(|pk| (pk, size(pk))).collect();
    let (rims, left) = super::rims_passed(body, &sized);
    // These builders roll no ball on a face's own surface run on, as the plain round's do.
    if left {
        return Err(Error::Unsupported(
            "blend setting rim_other: extend past a rim that no pad runs its face on past, with \
             a size or section of its own"
                .into(),
        ));
    }
    if rims.is_empty() {
        return build(body, &ids);
    }
    let reach = sized.iter().fold(0.0f64, |most, (_, kind)| match *kind {
        Kind::Fillet { radius } => most.max(radius),
        Kind::Chamfer { setback, .. } => most.max(setback[0]),
    });
    super::blend_extended(ctx, body, &rims, &sized, reach, feature, |padded| {
        let carried: Option<Vec<EdgeId>> = ids
            .iter()
            .map(|&e| super::carried(body, e, padded))
            .collect();
        match carried {
            Some(ids) => build(padded, &ids),
            None => Err(Error::Unsupported(
                "blend setting rim_other: extend, where a picked edge ends on the rim".into(),
            )),
        }
    })
}

pub(super) fn chamfer_in(
    ctx: &Ctx,
    body: &Brep,
    edges: Edges,
    size: ChamferSize,
    options: &ChamferOptions,
    feature: &str,
) -> Result<Brep> {
    use ChamferSize::*;
    let chain_angle = options.chain_angle;
    check_angle(chain_angle)?;
    match size {
        DistanceAngle { angle, .. } if !(angle > tol::ANGULAR && angle < PI - tol::ANGULAR) => {
            return invalid("a chamfer's angle must lie strictly between 0 and a half turn");
        }
        Distance(d) | DistanceAngle { distance: d, .. } if positive(d) => {}
        Two(a, b) if positive(a) && positive(b) => {}
        _ => return invalid("a blend's size must be positive"),
    }
    // Three or more chamfers at a corner close flat or not at all, so either corner is built.
    let corner = options.corner;
    let measure = options.measure;
    let mut unbuilt = options
        .clone()
        .chain_angle(CHAIN_ANGLE)
        .corner(Corner::Either);
    // A distance and an angle set back the one distance straight: no contract says where an
    // angle is taken from a face that curves.
    if !matches!(size, DistanceAngle { .. }) {
        unbuilt.measure = Measure::Straight;
    }
    let apart = match (edges, size) {
        (Edges::OnFace(..), Distance(_)) => {
            return invalid("a symmetric chamfer takes no first face");
        }
        (Edges::Ids(_), Two(..) | DistanceAngle { .. }) => {
            return invalid("an asymmetric chamfer needs a first face");
        }
        (Edges::OnFace([], _), _) | (Edges::Names([]), DistanceAngle { .. }) => {
            return invalid("no edges to chamfer");
        }
        (Edges::OnFace(ids, first), _) => Some(super::on_face(
            body,
            ids,
            first,
            chain_angle,
            "the first face must lie beside the chamfer's chain",
        )?),
        _ => {
            // Otherwise the build picks the edges itself unless a setting stops it.
            if unbuilt != ChamferOptions::default() {
                edges.selected(body)?;
            }
            None
        }
    };
    unbuilt.check_settings()?;
    if let Some(apart) = apart {
        return super::chamfer_apart(
            ctx,
            body,
            apart,
            size,
            chain_angle,
            (corner, measure),
            feature,
        );
    }
    match (edges, size) {
        (Edges::Names(pairs), Distance(d)) => super::blend(
            ctx,
            body,
            Pairs(pairs, chain_angle, Rims::RIDE, corner),
            Kind::Chamfer {
                setback: [d; 2],
                measure,
            },
            feature,
        ),
        (Edges::Names(pairs), Two(a, b)) => super::blend(
            ctx,
            body,
            Pairs(pairs, chain_angle, Rims::RIDE, corner),
            Kind::Chamfer {
                setback: [a, b],
                measure,
            },
            feature,
        ),
        (Edges::Names(pairs), DistanceAngle { distance, angle }) => super::angled(
            ctx,
            body,
            Pairs(pairs, chain_angle, Rims::RIDE, corner),
            &Skip::default(),
            distance,
            angle,
            feature,
        ),
        (Edges::Ids(ids), Distance(d)) => {
            let kind = Kind::Chamfer {
                setback: [d; 2],
                measure,
            };
            super::blend_edges(
                ctx,
                body,
                ids,
                chain_angle,
                (Rims::RIDE, corner),
                kind,
                feature,
            )
        }
        _ => invalid("an asymmetric chamfer needs a first face"),
    }
}
