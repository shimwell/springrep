//! Curves and surfaces, each with evaluation, derivatives, projection and parameter ranges.

pub(crate) mod bernstein;
mod bspline;
mod curve;
mod intersection;
pub(crate) mod nets;
mod nurbs;
mod plane_cut;
pub(crate) mod spline_crossing;
mod steady;
#[cfg(test)]
pub(crate) use nurbs::tests::octant;
mod surface;

pub use bspline::BSpline;
pub use curve::{Circle, Curve, Ellipse, Line};
pub use intersection::{IntersectionCurve, UvPair};
pub(crate) use intersection::{QUARTERS, SHORT_BRANCH};
pub(crate) use intersection::{
    creases, distance_to, refine_across, refine_across_near, refine_on_contour, refine_onto_both,
    refine_onto_both_near, roots_across, roots_across_near,
};
pub(crate) use nurbs::Bezier;
pub(crate) use nurbs::MAX_DEGREE as MAX_NURBS_DEGREE;
pub(crate) use nurbs::basis_derivatives;
pub(crate) use nurbs::bezier_runs;
pub(crate) use nurbs::piece as spline_piece;
pub use nurbs::{IsoLine, NurbsCurve, NurbsSurface, Patch};
#[cfg(test)]
pub(crate) use plane_cut::control_values;
pub(crate) use plane_cut::{
    azimuth_turns, plane_crossings, plane_meets, revolution_poles, side_leaving, spline_plane_hits,
    spline_travel,
};
mod pipe;
#[cfg(test)]
pub(crate) use pipe::PIPE_FIT;
pub(crate) use pipe::Pipe;
pub(crate) use pipe::{BallSection, ball_strip};
pub(crate) use steady::{Steady, Swept};
pub use surface::{Cone, Cylinder, Extrusion, Plane, Revolution, Ruled, Sphere, Surface, Torus};
pub(crate) use surface::{FirstForm, Meridian, extrusion_near};
