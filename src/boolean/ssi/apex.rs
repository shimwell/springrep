//! A cone whose apex lies on a sphere, or on another cone's apex, meeting it there alone: the
//! intersection a trace would find is that one point, which is no branch.
//!
//! The kernel's cone is the nappe its own parameters run on, as [`super::conic`] takes it; the
//! other nappe is no part of any face. That nappe is the rays from the apex `P` along the unit
//! directions at the angle `α` to its own axis `u`, the circle of directions of radius `α` about
//! `u`, and every point of it lies on one of them. A trace of such a pair spends its time at `P`:
//! every seed refines onto it, where the cone has no tangent plane, slowly, and each step a walk
//! from it tries refines back onto it, halved down to the least step before the walk gives up and
//! the branch, a point, is dropped.
//!
//! A sphere, centre `C`, radius `R`, with `w = P − C`, `L = |w|` and `n = w / L`: a ray `P + t·d`
//! meets it where `f(t) = t² + 2L·(d·n)·t + L² − R² = 0`. The rays make angles with `n` filling
//! `[|ψ − α|, ψ + α]`, `ψ` the angle between `u` and `n`; with `ψ + α < π/2` every one has `d·n
//! ≥ μ = cos(ψ + α) > 0`: the nappe leaves `P` outward from the sphere. Where `t ≥ 0`, `t + 2L·d·n
//! ≥ 2Lμ`, so a root there has `t ≤ τ = |L² − R²| / (2Lμ)`.
//!
//! Two cones with apexes `P₁`, `P₂` a distance `δ` apart, whose directions are at least `γ > 0`
//! apart: a common point `P₁ + t₁·d₁ = P₂ + t₂·d₂`, `t₁, t₂ ≥ 0`, has `|t₁·d₁ − t₂·d₂| = δ`, and
//! the distance from `t₁·d₁` to the ray along `d₂` is at least `t₁·sin(min(γ, π/2))`; so it lies
//! within `δ / sin(min(γ, π/2))` of `P₁`.
//!
//! Where that reach is within [`REACH`] the surfaces meet in a set less than the tolerance across:
//! no branch, and no crossing of branches, so the trace's answer is nothing.

use std::f64::consts::FRAC_PI_2;

use super::Ssi;
use crate::{
    geom::{Cone, Sphere, Surface},
    math::{Aabb, Frame, Point3, Vec3},
    tol,
};

/// The farthest from the apex the surfaces may meet for the meeting to be a point: any two points
/// within it are less than the tolerance apart.
const REACH: f64 = 0.4 * tol::LINEAR;

/// The largest coordinate or radius taken on, so that rounding stays far inside the margins.
const SIZE: f64 = 1e4;

/// An allowance for the rounding of the angles compared, in radians: far above it at these sizes.
const ANGLE_SLACK: f64 = 1e-9;

/// The intersection of `a` and `b` where it is a cone's apex alone: nothing.
pub(super) fn intersect(a: &Surface, b: &Surface) -> Option<Ssi> {
    #[cfg(test)]
    if super::TRACE_ONLY.get() {
        return None;
    }
    let alone = match (a, b) {
        (Surface::Cone(c), Surface::Sphere(s)) | (Surface::Sphere(s), Surface::Cone(c)) => {
            on_sphere(c, s)
        }
        (Surface::Cone(c1), Surface::Cone(c2)) => on_apex(c1, c2),
        _ => false,
    };
    alone.then(super::none)
}

/// A cone's apex, the unit axis its own nappe runs along and the angle in `(0, π/2)` its rays make
/// with it, where its frame is orthonormal: [`Surface::eval`] gives the point at `v` as the apex
/// plus `(v − v₀)·(radial(u)·sin a + z·cos a)` for the half angle `a`, `v₀ = −radius / sin a` the
/// apex's, and the nappe is where `(v − v₀)·sin a > 0`, the radius positive.
fn apex_of(c: &Cone) -> Option<(Point3, Vec3, f64)> {
    let (sa, ca) = c.half_angle.sin_cos();
    let al = sa.abs().atan2(ca.abs());
    if !(al > 1e-3 && al < FRAC_PI_2 - 1e-3) || !orthonormal(&c.frame) {
        return None;
    }
    let p = c.frame.origin + c.frame.z * (-c.radius / sa * ca);
    let axis = if sa * ca > 0.0 { c.frame.z } else { -c.frame.z };
    (p.norm() <= SIZE).then_some((p, axis, al))
}

fn orthonormal(f: &Frame) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-12;
    near(f.x.norm(), 1.0)
        && near(f.y.norm(), 1.0)
        && near(f.z.norm(), 1.0)
        && near(f.x.dot(f.y), 0.0)
        && near(f.y.dot(f.z), 0.0)
        && near(f.z.dot(f.x), 0.0)
}

/// The angle between the unit vectors `u` and `v`, in `[0, π]`.
fn angle(u: Vec3, v: Vec3) -> f64 {
    u.cross(v).norm().atan2(u.dot(v))
}

/// Whether `c`'s own nappe meets `s` within [`REACH`] of its apex alone.
fn on_sphere(c: &Cone, s: &Sphere) -> bool {
    let Some((p, u, al)) = apex_of(c) else {
        return false;
    };
    let w = p - s.frame.origin;
    let (l, r) = (w.norm(), s.radius);
    if !orthonormal(&s.frame) || !(r > 0.0 && r <= SIZE && l > 0.0 && l <= SIZE) {
        return false;
    }
    let out = FRAC_PI_2 - al - angle(u, w) - ANGLE_SLACK;
    out > 0.0 && (l * l - r * r).abs() / (2.0 * l * out.sin()) <= REACH
}

/// Whether two cones' own nappes meet within [`REACH`] of the first's apex alone.
fn on_apex(c1: &Cone, c2: &Cone) -> bool {
    let (Some((p1, u1, a1)), Some((p2, u2, a2))) = (apex_of(c1), apex_of(c2)) else {
        return false;
    };
    // The first circle's directions lie at angles from `u2` filling `[|φ − a1|, φ + a1]` (capped
    // at `2π − φ − a1`, past `a2` here): the second's are `a2` from it.
    let phi = angle(u1, u2);
    let gamma = (phi - a1 - a2).max((a1 - a2).abs() - phi) - ANGLE_SLACK;
    gamma > 0.0 && p1.dist(p2) <= REACH * gamma.min(FRAC_PI_2).sin()
}

/// Transverse generators of two cones with a common apex. On the unit
/// sphere a generator d satisfies u₁·d = cos α₁ and u₂·d = cos α₂.
/// Resolve it in the plane of the axes; its remaining component has
/// either sign. Leave nearly tangent or ill-conditioned pairs to tracing.
pub(super) fn rays(a: &Cone, b: &Cone, region: &Aabb) -> Option<Ssi> {
    #[cfg(test)]
    if super::TRACE_ONLY.get() {
        return None;
    }
    let (p, u, alpha) = apex_of(a)?;
    let (q, v, beta) = apex_of(b)?;
    let n = u.cross(v);
    let sine = n.norm();
    if sine <= ANGLE_SLACK {
        return None;
    }
    let normal = n / sine;
    let x = alpha.cos();
    let y = (beta.cos() - u.dot(v) * x) / sine;
    let z2 = alpha.sin().powi(2) - y * y;
    if z2 <= ANGLE_SLACK {
        return None;
    }
    let base = u * x + normal.cross(u) * y;
    // The normals at either generator cross at sine sin(phi)*z/(sin α sin β).
    // Allow for rounding in locating the two apexes only when the resulting
    // transverse displacement stays inside the point budget.
    let crossing = sine * z2.sqrt() / (alpha.sin() * beta.sin());
    if p.dist(q) > REACH * crossing {
        return None;
    }
    let mut curves = Vec::new();
    for sign in [-1., 1.] {
        let d = (base + normal * (sign * z2.sqrt())).unit()?;
        if let Some(mut ray) = super::line_curve((p + q) * 0.5, d, region, false) {
            let length = ray.range.1;
            if length * (angle(u, d) - alpha).abs().max((angle(v, d) - beta).abs()) > REACH {
                return None;
            }
            ray.range.0 = ray.range.0.max(0.);
            if ray.range.1 > ray.range.0 {
                curves.push(ray);
            }
        }
    }
    Some(Ssi::Curves {
        curves,
        points: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean::{difference, intersection, union},
        check::check,
        math::Frame,
        measure::volume,
        primitive::{cone, sphere},
        topo::Brep,
    };

    use super::super::TRACE_ONLY;

    fn cone_surface(apex: Point3, axis: Vec3, half: f64) -> Cone {
        let frame = Frame::from_axis(apex, axis).unwrap();
        Cone {
            frame,
            radius: 0.0,
            half_angle: half,
        }
    }

    fn sphere_surface(centre: Point3, radius: f64) -> Sphere {
        Sphere {
            frame: Frame::from_axis(centre, Vec3::Z).unwrap(),
            radius,
        }
    }

    /// `z` turned by `angle` towards `x`.
    fn tilted(angle: f64) -> Vec3 {
        Vec3::new(angle.sin(), 0.0, angle.cos())
    }

    #[test]
    fn an_apex_on_a_sphere_is_alone_where_no_ray_of_the_nappe_dips_into_it() {
        // The sphere below z = 0 touching it at the origin; a nappe of half angle 30° whose axis
        // leans ψ from the vertical stays above the plane while ψ + 30° < 90°.
        let s = sphere_surface(Vec3::new(0.0, 0.0, -3.0), 3.0);
        let at = |psi: f64| on_sphere(&cone_surface(Vec3::ZERO, tilted(psi), PI / 6.0), &s);
        let deg = |d: f64| d.to_radians();
        assert!(at(0.0) && at(deg(30.0)) && at(deg(59.0)));
        assert!(!at(deg(61.0)) && !at(deg(90.0)) && !at(deg(180.0)));
        // A cone whose own nappe runs the other way along its axis, by its half angle.
        let down = |psi: f64| on_sphere(&cone_surface(Vec3::ZERO, -tilted(psi), PI - 0.5), &s);
        assert!(down(deg(20.0)) && !down(deg(70.0)));
        // An apex off the sphere by more than the tolerance meets it round a small loop.
        let off = sphere_surface(Vec3::new(0.0, 0.0, -3.0 - 1e-6), 3.0);
        assert!(!on_sphere(&cone_surface(Vec3::ZERO, Vec3::Z, 0.5), &off));
    }

    #[test]
    fn a_thread_that_leaves_its_pairs_to_the_trace_leaves_other_threads_their_closed_forms() {
        // An upright cone standing on its apex on the top of a sphere: met at the apex alone.
        let pair = || {
            let cone = Surface::Cone(cone_surface(Vec3::ZERO, Vec3::Z, PI / 6.0));
            let ball = Surface::Sphere(sphere_surface(Vec3::new(0.0, 0.0, -3.0), 3.0));
            intersect(&cone, &ball).is_some()
        };
        assert!(pair());
        TRACE_ONLY.set(true);
        assert!(!pair());
        // Another thread, as another test runs on, still has the closed form while this one
        // has set it aside. A WebAssembly host has no other thread to ask.
        if !cfg!(target_family = "wasm") {
            assert!(std::thread::spawn(pair).join().unwrap());
        }
        TRACE_ONLY.set(false);
        assert!(pair());
    }

    #[test]
    fn two_apexes_are_alone_where_the_nappes_share_no_ray() {
        let up = cone_surface(Vec3::ZERO, Vec3::Z, 0.3);
        let other = |phi: f64, half: f64| cone_surface(Vec3::ZERO, tilted(phi), half);
        // Apart where the axes are farther apart than the half angles together, or the one nappe
        // lies inside the other.
        assert!(on_apex(&up, &other(PI, 0.4)));
        assert!(on_apex(&up, &other(0.8, 0.4)));
        assert!(on_apex(&up, &other(0.1, 0.6)));
        assert!(!on_apex(&up, &other(0.6, 0.4)));
        assert!(!on_apex(&up, &other(0.2, 0.4)));
        // Apexes apart by more than the tolerance allows.
        let moved = cone_surface(Vec3::new(1e-6, 0.0, 0.0), -Vec3::Z, 0.4);
        assert!(!on_apex(&up, &moved));
    }

    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }

        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next()
        }

        /// A unit vector within `limit` of `z`.
        fn within(&mut self, z: Vec3, limit: f64) -> Vec3 {
            let frame = Frame::from_axis(Vec3::ZERO, z).unwrap();
            let (t, u) = (self.range(0.0, limit), self.range(0.0, TAU));
            frame.dir_to_world(Vec3::new(t.sin() * u.cos(), t.sin() * u.sin(), t.cos()))
        }
    }

    use std::f64::consts::{PI, TAU};

    fn same(x: &Result<Brep, crate::Error>, y: &Result<Brep, crate::Error>) {
        match (x, y) {
            (Ok(x), Ok(y)) => {
                assert!(check(x).is_empty() && check(y).is_empty());
                assert_eq!(x.face_ids().count(), y.face_ids().count());
                assert_eq!(x.edge_ids().count(), y.edge_ids().count());
                assert_eq!(x.vertex_ids().count(), y.vertex_ids().count());
                let (vx, vy) = (volume(x), volume(y));
                assert!((vx - vy).abs() <= 1e-9 * vx.abs().max(1.0), "{vx} {vy}");
            }
            (Err(_), Err(_)) => {}
            _ => panic!("one way failed: {:?} / {:?}", x.is_ok(), y.is_ok()),
        }
    }

    /// A cone standing on its apex on a sphere's top, or on another cone's apex, each leaning short
    /// of letting its side cross the other: every boolean of the two is the one the trace gives.
    #[test]
    fn booleans_at_a_lone_apex_are_those_the_trace_gives() {
        let mut r = Lcg(0x5eed_a9e3);
        let mut fast = 0;
        for k in 0..8 {
            let (h, rad) = (r.range(3.0, 8.0), r.range(1.0, 4.0));
            let alpha = (rad / h).atan();
            let axis = r.within(Vec3::Z, 0.9 * (FRAC_PI_2 - alpha) * 0.7);
            let a = cone(
                &Frame::from_axis(Vec3::ZERO, axis).unwrap(),
                0.0,
                rad,
                h,
                "a",
            )
            .unwrap();
            let b = if k % 2 == 0 {
                let rs = r.range(1.0, 6.0);
                let f = Frame::from_axis(Vec3::new(0.0, 0.0, -rs), Vec3::Z).unwrap();
                sphere(&f, rs, "b").unwrap()
            } else {
                let (h2, r2) = (r.range(3.0, 8.0), r.range(1.0, 4.0));
                let down = r.within(-Vec3::Z, 0.5 * (FRAC_PI_2 - (r2 / h2).atan()));
                cone(
                    &Frame::from_axis(Vec3::ZERO, down).unwrap(),
                    0.0,
                    r2,
                    h2,
                    "b",
                )
                .unwrap()
            };
            let surfaces = |x: &Brep| -> Vec<Surface> {
                x.face_ids().map(|f| x.face(f).surface.clone()).collect()
            };
            let (sa, sb) = (surfaces(&a), surfaces(&b));
            if sa
                .iter()
                .any(|x| sb.iter().any(|y| intersect(x, y).is_some()))
            {
                fast += 1;
            }
            for op in [union, intersection, difference] {
                for (x, y) in [(&a, &b), (&b, &a)] {
                    let quick = op(x, y);
                    TRACE_ONLY.set(true);
                    let traced = op(x, y);
                    TRACE_ONLY.set(false);
                    same(&quick, &traced);
                }
            }
        }
        assert_eq!(fast, 8);
    }
}
