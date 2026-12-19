//! STEP AP214 import and export: [`write()`] turns an arena's solids into an exchange file whose
//! faces carry their names, and [`write_assembly`] several parts placed by their instances;
//! [`read`] turns a file's advanced B-reps, placed by its product structure, into checked kernel
//! solids, each with its product's name, its colour and its material.
//!
//! [`crate::ctx::step`] has the functions here that can take a while, reading and sewing, with a
//! [`Ctx`] first, to cancel them and read their progress.

mod adjust;
mod geometry;
mod heal;
mod part21;
mod read;
mod topology;
mod turns;
mod write;

use crate::{
    Result,
    ctx::Ctx,
    topo::{Brep, FaceId},
};

pub use heal::{Healed, MAX_HEAL};
pub use read::{
    Body, Crossed, Healing, Import, Material, PlacementAdjustment, ReadOptions, Separated,
    Tolerant, TurnedBound,
};
pub(crate) use topology::{PartFace, Parts, parts_of, rebuilt, sewn, solid_of};
pub use write::{Instance, Part, WriteOptions};

/// The functions of [`crate::ctx::step`]: each function of this module that can take a while,
/// with a [`Ctx`] first. Writing is one pass over the arena and has none.
pub(crate) mod twins {
    pub use super::read::{read, read_part, read_part_with, read_with, sew};
    pub use super::write::{write, write_assembly, write_assembly_with, write_faces, write_with};
}

/// The faces of a STEP file, each its own with its own vertices and edges, sewn into one solid
/// where their edges lie within `tolerance` of each other, then healed onto their surfaces.
pub fn sew(text: &[u8], tolerance: f64) -> Result<Brep> {
    twins::sew(&Ctx::NONE, text, tolerance)
}

/// Reads a STEP file as one part: the union of its solids, as the pieces of a solid that touches
/// itself are written one by one and join again. A file with a solid this kernel rejects is an
/// error, since the part would lack it.
pub fn read_part(text: &[u8], feature: &str) -> Result<Brep> {
    twins::read_part(&Ctx::NONE, text, feature)
}

/// [`read_part`], read as `options` say.
pub fn read_part_with(text: &[u8], feature: &str, options: &ReadOptions) -> Result<Brep> {
    twins::read_part_with(&Ctx::NONE, text, feature, options)
}

/// Reads a STEP file into kernel solids. Faces carry the names a file this kernel wrote
/// gave them; otherwise each is `<feature>.face_<i>`, numbered in the order the solids are placed.
pub fn read(text: &[u8], feature: &str) -> Result<Import> {
    twins::read(&Ctx::NONE, text, feature)
}

/// [`read`], read as `options` say.
pub fn read_with(text: &[u8], feature: &str, options: &ReadOptions) -> Result<Import> {
    twins::read_with(&Ctx::NONE, text, feature, options)
}

/// The whole arena as one part's advanced B-rep, in millimetres and radians. `name` names the
/// product.
pub fn write(b: &Brep, name: &str) -> Result<String> {
    twins::write(&Ctx::NONE, b, name)
}

/// [`write()`] as `options` say.
pub fn write_with(b: &Brep, name: &str, options: &WriteOptions) -> Result<String> {
    twins::write_with(&Ctx::NONE, b, name, options)
}

/// [`write()`], and the faces in the order the file holds them: the n-th `ADVANCED_FACE` of the
/// file is the n-th face here. A reader that keeps the file's order can tell its faces by it.
pub fn write_faces(b: &Brep, name: &str) -> Result<(String, Vec<FaceId>)> {
    twins::write_faces(&Ctx::NONE, b, name)
}

/// An assembly named `name` as one file, in millimetres and radians: each part a product with its
/// own advanced B-rep, and each instance a use of its part's product, placed in the assembly.
/// [`read`] gives every instance's solids where it places them, with the part's and the
/// instance's names.
pub fn write_assembly(name: &str, parts: &[Part], instances: &[Instance]) -> Result<String> {
    twins::write_assembly(&Ctx::NONE, name, parts, instances)
}

/// [`write_assembly`] as `options` say.
pub fn write_assembly_with(
    name: &str,
    parts: &[Part],
    instances: &[Instance],
    options: &WriteOptions,
) -> Result<String> {
    twins::write_assembly_with(&Ctx::NONE, name, parts, instances, options)
}

/// The `originating_system` this kernel writes; a file that names it carries the kernel's face names.
pub const WRITER: &str = "springrep";

#[cfg(test)]
mod tests;

#[cfg(test)]
mod twin_tests;
