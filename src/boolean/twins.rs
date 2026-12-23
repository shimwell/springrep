//! The functions of [`crate::ctx::boolean`]: the booleans, with a [`Ctx`] first.

use super::{Facts, Glue, Imprinted, Op, SplitFaces, apart_groups, boolean_in, gathered};
use crate::{
    Result,
    ctx::{Ctx, Stage},
    topo::{Brep, FaceId},
};

/// [`crate::boolean::union`], under `ctx`.
pub fn union(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean(ctx, a, b, Op::Union)
}

/// [`crate::boolean::difference`], under `ctx`.
pub fn difference(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean(ctx, a, b, Op::Difference)
}

/// [`crate::boolean::intersection`], under `ctx`.
pub fn intersection(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean(ctx, a, b, Op::Intersection)
}

/// [`crate::boolean::imprint`], under `ctx`. Reports intersecting the parts, cutting their
/// faces and sewing each part back together.
pub fn imprint(ctx: &Ctx, parts: &[&Brep], glue: Glue) -> Result<Imprinted> {
    ctx.finish(super::imprint::imprint_in(ctx, parts, glue))
}

/// [`crate::boolean::split_faces`], under `ctx`. Reports intersecting the faces with the tool and
/// cutting them, for each solid that has some of them.
pub fn split_faces(ctx: &Ctx, s: &Brep, faces: &[FaceId], tool: &Brep) -> Result<SplitFaces> {
    ctx.finish(super::split_faces::split_faces_in(ctx, s, faces, tool))
}

/// [`crate::boolean::imprint_within`], under `ctx`, reporting the stages [`imprint`] does.
pub fn imprint_within(ctx: &Ctx, parts: &[&Brep], glue: Glue, tolerance: f64) -> Result<Imprinted> {
    ctx.finish(super::imprint::imprint_within_in(
        ctx, parts, glue, tolerance,
    ))
}

/// [`crate::boolean::boolean`], under `ctx`. It reports
/// [`Stage::Intersecting`](crate::ctx::Stage::Intersecting) for each pair of faces whose boxes
/// meet, then [`Stage::Cutting`](crate::ctx::Stage::Cutting) and
/// [`Stage::Sewing`](crate::ctx::Stage::Sewing) for each face, and polls during the post-sewing
/// validity checks as well.
pub fn boolean(ctx: &Ctx, a: &Brep, b: &Brep, op: Op) -> Result<Brep> {
    ctx.finish(boolean_in(ctx, a, b, op, &Facts::default()))
}

/// [`crate::boolean::union_all`], under `ctx`. Where it takes several booleans it reports
/// [`Stage::Combining`](crate::ctx::Stage::Combining), counting them; where it takes one, that
/// boolean's own stages.
pub fn union_all(ctx: &Ctx, parts: &[&Brep]) -> Result<Brep> {
    ctx.finish(union_all_in(ctx, parts))
}

/// [`union_all`], leaving `ctx` at its last stage rather than done, for another operation to go on.
pub(crate) fn union_all_in(ctx: &Ctx, parts: &[&Brep]) -> Result<Brep> {
    ctx.poll()?;
    let mut groups = apart_groups(parts).into_iter();
    let Some(first) = groups.next() else {
        return Ok(Brep::new());
    };
    let mut out = gathered(parts, &first);
    if groups.len() == 1 {
        let second = gathered(parts, &groups.next().unwrap());
        return boolean_in(ctx, &out, &second, Op::Union, &Facts::default());
    }
    let inner = ctx.clone_without_progress();
    for g in ctx.counting(Stage::Combining, groups) {
        out = boolean_in(
            &inner,
            &out,
            &gathered(parts, &g),
            Op::Union,
            &Facts::default(),
        )?;
    }
    Ok(out)
}

/// [`crate::boolean::difference_all`], under `ctx`. Where it takes several booleans it reports
/// [`Stage::Combining`](crate::ctx::Stage::Combining), counting them; where it takes one, that
/// boolean's own stages.
pub fn difference_all(ctx: &Ctx, target: &Brep, tools: &[&Brep]) -> Result<Brep> {
    ctx.finish(difference_all_in(ctx, target, tools))
}

/// [`difference_all`], leaving `ctx` at its last stage rather than done.
pub(crate) fn difference_all_in(ctx: &Ctx, target: &Brep, tools: &[&Brep]) -> Result<Brep> {
    ctx.poll()?;
    let groups = apart_groups(tools);
    let cut = |ctx: &Ctx, out: &Brep, tools: &Brep| {
        boolean_in(ctx, out, tools, Op::Difference, &Facts::default())
    };
    if let [one] = &groups[..] {
        return cut(ctx, target, &gathered(tools, one));
    }
    let mut out = target.clone();
    let inner = ctx.clone_without_progress();
    for g in ctx.counting(Stage::Combining, groups.into_iter()) {
        out = cut(&inner, &out, &gathered(tools, &g))?;
    }
    Ok(out)
}

/// `a` and `b` united under `ctx`, for another operation to run: its context is left at the
/// boolean's last stage rather than done.
pub(crate) fn union_in(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean_in(ctx, a, b, Op::Union, &Facts::default())
}

/// What `a` and `b` share under `ctx`, for another operation to run, as [`union_in`].
pub(crate) fn intersection_in(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean_in(ctx, a, b, Op::Intersection, &Facts::default())
}

/// `a` less `b` under `ctx`, for another operation to run, as [`union_in`].
pub(crate) fn difference_in(ctx: &Ctx, a: &Brep, b: &Brep) -> Result<Brep> {
    boolean_in(ctx, a, b, Op::Difference, &Facts::default())
}
