//! The functions of [`crate::boolean`], with a [`Ctx`] first, each marking its context done when it
//! returns.
//!
//! A boolean reports [`Stage::Intersecting`](super::Stage::Intersecting) for each pair of faces
//! whose boxes meet, then [`Stage::Cutting`](super::Stage::Cutting) and
//! [`Stage::Sewing`](super::Stage::Sewing) for each face, polling as it goes. `union_all` and
//! `difference_all` report [`Stage::Combining`](super::Stage::Combining) where they run several
//! booleans. `imprint` reports intersecting, cutting and sewing across the assembly. The other
//! functions are quick, and poll before they start.

pub use crate::boolean::twins::*;

use crate::{
    Result,
    ctx::Ctx,
    geom::Surface,
    math::{Point3, Vec3},
    topo::{Brep, FaceId, SolidId},
};

/// [`crate::boolean::apart_groups`], under `ctx`.
pub fn apart_groups(ctx: &Ctx, parts: &[&Brep]) -> Result<Vec<Vec<usize>>> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::apart_groups(parts)))
}

/// [`crate::boolean::solids_of`], under `ctx`.
pub fn solids_of(ctx: &Ctx, x: &Brep, solids: &[SolidId]) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::solids_of(x, solids)))
}

/// [`crate::boolean::outer_parts`], under `ctx`.
pub fn outer_parts(ctx: &Ctx, x: &Brep, s: SolidId) -> Result<Vec<(Brep, Vec<FaceId>)>> {
    ctx.poll()?;
    ctx.finish(crate::boolean::outer_parts(x, s))
}

/// [`crate::boolean::half_space`], under `ctx`.
pub fn half_space(ctx: &Ctx, s: &Brep, origin: Point3, normal: Vec3) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::half_space(s, origin, normal))
}

/// [`crate::boolean::split`], under `ctx`.
pub fn split(ctx: &Ctx, s: &Brep, origin: Point3, normal: Vec3) -> Result<(Brep, Brep)> {
    ctx.poll()?;
    ctx.finish(crate::boolean::split(s, origin, normal))
}

/// [`crate::boolean::same_domain`], under `ctx`.
pub fn same_domain(ctx: &Ctx, a: &Surface, b: &Surface) -> Result<bool> {
    ctx.poll()?;
    ctx.finish(Ok(crate::boolean::same_domain(a, b)))
}

/// [`crate::boolean::unify`], under `ctx`.
pub fn unify(ctx: &Ctx, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(crate::boolean::unify(b))
}
