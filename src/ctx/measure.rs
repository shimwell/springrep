//! The functions of [`crate::measure`], with a [`Ctx`] first, each marking its context done when
//! it returns.
//!
//! The measures of a whole arena, [`area`], [`volume`], [`area_and_volume`] and
//! [`mass_properties`], report [`Stage::Measuring`](super::Stage::Measuring), counting faces, and
//! poll before each face. The other functions poll before they start.

pub use crate::measure::twins::*;

use crate::{
    Result,
    ctx::Ctx,
    math::{Aabb, Point3, Vec2, Vec3},
    measure::{MassProperties, SectionEdge, SliceCurve},
    topo::{Brep, EdgeId, FaceId, SolidId},
};

/// [`crate::measure::face_area`], under `ctx`.
pub fn face_area(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_area(b, f)))
}

/// [`crate::measure::face_volume`], under `ctx`.
pub fn face_volume(ctx: &Ctx, b: &Brep, f: FaceId, apex: Point3) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_volume(b, f, apex)))
}

/// [`crate::measure::solid_volume`], under `ctx`.
pub fn solid_volume(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::solid_volume(b, s)))
}

/// [`crate::measure::solid_volume_sign`], under `ctx`.
pub fn solid_volume_sign(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::solid_volume_sign(b, s)))
}

/// [`crate::measure::volume_to`], under `ctx`.
pub fn volume_to(ctx: &Ctx, b: &Brep, rel: f64) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::volume_to(b, rel)))
}

/// [`crate::measure::solid_mass_properties`], under `ctx`.
pub fn solid_mass_properties(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<MassProperties> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::solid_mass_properties(b, s)))
}

/// [`crate::measure::betti`], under `ctx`.
pub fn betti(ctx: &Ctx, b: &Brep) -> Result<[u64; 3]> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::betti(b)))
}

/// [`crate::measure::edge_at`], under `ctx`.
pub fn edge_at(ctx: &Ctx, b: &Brep, p: Point3) -> Result<Option<(crate::topo::EdgeId, f64)>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::edge_at(b, p)))
}

/// [`crate::measure::normal_at`], under `ctx`.
pub fn normal_at(ctx: &Ctx, b: &Brep, p: Point3, within: f64) -> Result<Option<Vec3>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::normal_at(b, p, within)))
}

/// [`crate::measure::face_at`], under `ctx`.
pub fn face_at(ctx: &Ctx, b: &Brep, p: Point3) -> Result<Option<(FaceId, f64)>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_at(b, p)))
}

/// [`crate::measure::curvature`], under `ctx`.
pub fn curvature(ctx: &Ctx, b: &Brep, p: Point3) -> Result<Option<[f64; 2]>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::curvature(b, p)))
}

/// [`crate::measure::loose_bbox`], under `ctx`.
pub fn loose_bbox(ctx: &Ctx, b: &Brep) -> Result<Aabb> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::loose_bbox(b)))
}

/// [`crate::measure::face_bbox`], under `ctx`.
pub fn face_bbox(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<Aabb> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_bbox(b, f)))
}

/// [`crate::measure::bbox`], under `ctx`.
pub fn bbox(ctx: &Ctx, b: &Brep) -> Result<Aabb> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::bbox(b)))
}

/// [`crate::measure::face_centroid`], under `ctx`.
pub fn face_centroid(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<Point3> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_centroid(b, f)))
}

/// [`crate::measure::edge_length`], under `ctx`.
pub fn edge_length(ctx: &Ctx, b: &Brep, e: EdgeId) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::edge_length(b, e)))
}

/// [`crate::measure::face_uv_bounds`], under `ctx`.
pub fn face_uv_bounds(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<(Vec2, Vec2)> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_uv_bounds(b, f)))
}

/// [`crate::measure::face_extent`], under `ctx`.
pub fn face_extent(ctx: &Ctx, b: &Brep, f: FaceId, dir: Vec3) -> Result<(f64, f64)> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_extent(b, f, dir)))
}

/// [`crate::measure::extent`], under `ctx`.
pub fn extent(ctx: &Ctx, b: &Brep, dir: Vec3) -> Result<(f64, f64)> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::extent(b, dir)))
}

/// [`crate::measure::solid_bbox`], under `ctx`.
pub fn solid_bbox(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<Aabb> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::solid_bbox(b, s)))
}

/// [`crate::measure::solid_area`], under `ctx`.
pub fn solid_area(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::solid_area(b, s)))
}

/// [`crate::measure::face_samples`], under `ctx`.
pub fn face_samples(ctx: &Ctx, b: &Brep, f: FaceId, n: usize) -> Result<Vec<(Point3, Vec3)>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::measure::face_samples(b, f, n)))
}

/// [`crate::measure::section`], under `ctx`.
pub fn section(
    ctx: &Ctx,
    s: &Brep,
    origin: Point3,
    normal: Vec3,
    tolerance: f64,
) -> Result<Vec<Vec<Point3>>> {
    ctx.poll()?;
    ctx.finish(crate::measure::section(s, origin, normal, tolerance))
}

/// [`crate::measure::section_area`], under `ctx`.
pub fn section_area(ctx: &Ctx, s: &Brep, origin: Point3, normal: Vec3) -> Result<f64> {
    ctx.poll()?;
    ctx.finish(crate::measure::section_area(s, origin, normal))
}

/// [`crate::measure::section_curves`], under `ctx`.
pub fn section_curves(
    ctx: &Ctx,
    s: &Brep,
    origin: Point3,
    normal: Vec3,
) -> Result<Vec<Vec<SectionEdge>>> {
    ctx.poll()?;
    ctx.finish(crate::measure::section_curves(s, origin, normal))
}

/// [`crate::measure::slice`], under `ctx`.
pub fn slice(ctx: &Ctx, b: &Brep, origin: Point3, normal: Vec3) -> Result<Vec<SliceCurve>> {
    ctx.poll()?;
    ctx.finish(crate::measure::slice(b, origin, normal))
}

/// [`crate::measure::slices`], under `ctx`.
pub fn slices(
    ctx: &Ctx,
    b: &Brep,
    origin: Point3,
    normal: Vec3,
    offsets: &[f64],
) -> Result<Vec<Vec<SliceCurve>>> {
    ctx.poll()?;
    ctx.finish(crate::measure::slices(b, origin, normal, offsets))
}
