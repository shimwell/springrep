//! Surfaces: the analytic five in closed form, and the swept and ruled surfaces built on curves.
//!
//! Each surface's natural normal is `∂S/∂u × ∂S/∂v`; a face whose material lies on that side is
//! not reversed. On every surface swept about an axis `u` is the angle about it.

use std::f64::consts::{PI, TAU};

use super::{Curve, NurbsSurface};
use crate::{
    math::{Frame, Point3, Transform, Vec2, Vec3},
    numeric::solve2,
    tol,
};

/// Seen along the rulings a circle projects to an ellipse. The radius
/// square to the rulings keeps its length, the other is foreshortened
/// by the cosine with the circle axis. Solve in that view even when
/// the two sides are closer than the linear tolerance.
fn circular_shadow(e: &Extrusion, p: Point3) -> Option<Vec2> {
    let Curve::Circle(c) = &e.curve else {
        return None;
    };
    let f = c.frame;
    let cos = f.z.dot(e.dir);
    if cos.abs() <= tol::ANGULAR {
        return None;
    }
    let x = f.z.cross(e.dir).unit()?;
    let y = e.dir.cross(x) * cos.signum();
    let d = p - f.origin;
    let t = super::curve::ellipse_nearest(c.radius, c.radius * cos.abs(), d.dot(x), d.dot(y));
    let u = t + x.dot(f.y).atan2(x.dot(f.x));
    Some(Vec2::new(u, (p - e.curve.eval(u)).dot(e.dir)))
}

/// A surface's first fundamental form at a point: the inner products of its slopes there along its
/// two parameters.
#[derive(Clone, Copy)]
pub(crate) struct FirstForm {
    pub uu: f64,
    pub uv: f64,
    pub vv: f64,
}

impl FirstForm {
    pub(crate) fn of(along_u: Vec3, along_v: Vec3) -> FirstForm {
        FirstForm {
            uu: along_u.dot(along_u),
            uv: along_u.dot(along_v),
            vv: along_v.dot(along_v),
        }
    }

    /// The square of the area the two slopes span: nothing where they run one way.
    pub(crate) fn det(self) -> f64 {
        self.uu * self.vv - self.uv * self.uv
    }

    /// [`FirstForm::det`] times the change of the parameters that moves the point by the part along
    /// the surface of a way, `du` and `dv` that way's inner products with the slopes.
    pub(crate) fn raised(self, du: f64, dv: f64) -> Vec2 {
        Vec2::new(self.vv * du - self.uv * dv, self.uu * dv - self.uv * du)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Plane {
    pub frame: Frame,
}

/// `origin + radius·radial(u) + v·z`.
#[derive(Clone, Debug, PartialEq)]
pub struct Cylinder {
    pub frame: Frame,
    pub radius: f64,
}

/// `origin + (radius + v·sin a)·radial(u) + v·cos a·z`, `a` the signed half angle, so `v` is arc
/// length along a generator and `radius` the radius at `v = 0`.
#[derive(Clone, Debug, PartialEq)]
pub struct Cone {
    pub frame: Frame,
    pub radius: f64,
    pub half_angle: f64,
}

/// `origin + radius·(cos v·radial(u) + sin v·z)`, `v` the latitude.
#[derive(Clone, Debug, PartialEq)]
pub struct Sphere {
    pub frame: Frame,
    pub radius: f64,
}

/// `origin + (major + minor·cos v)·radial(u) + minor·sin v·z`.
#[derive(Clone, Debug, PartialEq)]
pub struct Torus {
    pub frame: Frame,
    pub major: f64,
    pub minor: f64,
}

/// `curve(u) + v·dir`, `dir` a unit vector.
#[derive(Clone, Debug, PartialEq)]
pub struct Extrusion {
    pub curve: Curve,
    pub dir: Vec3,
}

/// `curve(v)` turned by `u` about the line through `origin` along the unit vector `axis`.
#[derive(Clone, Debug, PartialEq)]
pub struct Revolution {
    pub curve: Curve,
    pub origin: Point3,
    pub axis: Vec3,
}

impl Revolution {
    /// A unit radial in the meridian plane, toward the farthest point that spans the curve.
    /// A curve off every plane through the axis has no such radial.
    pub(crate) fn meridian_radial(&self) -> Option<Vec3> {
        let axis = self.axis.unit()?;
        let points: Vec<Point3> = match &self.curve {
            Curve::Line(l) => vec![l.origin, l.origin + l.dir],
            Curve::Circle(c) => vec![
                c.frame.origin,
                c.frame.origin + c.frame.x,
                c.frame.origin + c.frame.y,
            ],
            Curve::Ellipse(e) => vec![
                e.frame.origin,
                e.frame.origin + e.frame.x,
                e.frame.origin + e.frame.y,
            ],
            Curve::BSpline(b) => b.control_points().to_vec(),
            Curve::Nurbs(n) => n.control_points().to_vec(),
            Curve::Intersection(_) => return None,
        };
        let radial = |p: Point3| {
            let q = p - self.origin;
            q - axis * q.dot(axis)
        };
        let far = points
            .iter()
            .map(|&p| radial(p))
            .max_by(|a, b| a.norm().total_cmp(&b.norm()))?;
        let across = axis.cross(far).unit()?;
        let radial_axis = far.unit()?;
        points
            .iter()
            .all(|&p| radial(p).dot(across).abs() <= tol::LINEAR)
            .then_some(radial_axis)
    }
}

/// `(1 − v)·a(u) + v·b(u)`, each curve's range mapped onto `u ∈ [0, 1]`.
#[derive(Clone, Debug, PartialEq)]
pub struct Ruled {
    pub a: Curve,
    pub a_range: (f64, f64),
    pub b: Curve,
    pub b_range: (f64, f64),
}

#[derive(Clone, Debug, PartialEq)]
pub enum Surface {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Extrusion(Box<Extrusion>),
    Revolution(Box<Revolution>),
    Ruled(Box<Ruled>),
    /// A rational B-spline surface of any degree, as STEP files carry them.
    Nurbs(Box<NurbsSurface>),
}

fn d_radial(f: &Frame, u: f64) -> Vec3 {
    f.y * u.cos() - f.x * u.sin()
}

/// Whether a cone's or a torus's signed radius `rho` at a point puts it past the apex or the axis,
/// on the part of the surface no face lies on, where the natural normal turns over. `scale` bounds
/// the size of the figures the point is placed from (the frame's origin, the radii, the
/// parameter), and where `rho` is within the rounding of those, sixteen ulps of `scale`, the
/// point is the apex, or the pole, itself: rounding alone puts it on either side.
fn past_axis(rho: f64, scale: f64) -> bool {
    rho < -16.0 * f64::EPSILON * scale
}

fn angle_of(local: Vec3) -> f64 {
    if local.x.abs() < 1e-300 && local.y.abs() < 1e-300 {
        0.0
    } else {
        local.y.atan2(local.x).rem_euclid(TAU)
    }
}

/// The unit vector across the partial derivatives `su` and `sv`; `None` where their cross product
/// vanishes, as at a pole, and the normal is a limit [`Surface::normal`] takes.
fn across(su: Vec3, sv: Vec3) -> Option<Vec3> {
    let c = su.cross(sv);
    c.unit().filter(|_| c.norm() > 1e-12)
}

impl Surface {
    /// The frame of a band about an axis, whose seam a turn about the frame's z moves.
    pub(crate) fn band_frame(&self) -> Option<Frame> {
        let (Surface::Cylinder(Cylinder { frame, .. })
        | Surface::Cone(Cone { frame, .. })
        | Surface::Sphere(Sphere { frame, .. })
        | Surface::Torus(Torus { frame, .. })) = self
        else {
            return None;
        };
        Some(*frame)
    }

    pub fn kind(&self) -> &'static str {
        match self {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere(_) => "sphere",
            Surface::Torus(_) => "torus",
            Surface::Extrusion(_) => "extrusion",
            Surface::Revolution(_) => "revolution",
            Surface::Ruled(_) => "ruled",
            Surface::Nurbs(_) => "nurbs",
        }
    }

    /// [`Surface::kind`] after its indefinite article, for messages: "an extrusion", "a plane".
    pub(crate) fn a_kind(&self) -> &'static str {
        match self {
            Surface::Plane(_) => "a plane",
            Surface::Cylinder(_) => "a cylinder",
            Surface::Cone(_) => "a cone",
            Surface::Sphere(_) => "a sphere",
            Surface::Torus(_) => "a torus",
            Surface::Extrusion(_) => "an extrusion",
            Surface::Revolution(_) => "a revolution",
            Surface::Ruled(_) => "a ruled",
            Surface::Nurbs(_) => "a nurbs",
        }
    }

    pub fn eval(&self, u: f64, v: f64) -> Point3 {
        match self {
            Surface::Plane(s) => s.frame.at(u, v),
            Surface::Cylinder(s) => s.frame.origin + s.frame.radial(u) * s.radius + s.frame.z * v,
            Surface::Cone(s) => {
                let f = &s.frame;
                let (sa, ca) = s.half_angle.sin_cos();
                let rho = s.radius + v * sa;
                f.origin + f.radial(u) * rho + f.z * (v * ca)
            }
            Surface::Sphere(s) => {
                let (sv, cv) = v.sin_cos();
                s.frame.origin + (s.frame.radial(u) * cv + s.frame.z * sv) * s.radius
            }
            Surface::Torus(s) => {
                let (sv, cv) = v.sin_cos();
                let rho = s.major + s.minor * cv;
                s.frame.origin + s.frame.radial(u) * rho + s.frame.z * (s.minor * sv)
            }
            Surface::Extrusion(s) => s.curve.eval(u) + s.dir * v,
            Surface::Revolution(s) => {
                Transform::rotation(s.origin, s.axis, u).point(s.curve.eval(v))
            }
            Surface::Ruled(s) => {
                let ta = s.a_range.0 + u * (s.a_range.1 - s.a_range.0);
                let tb = s.b_range.0 + u * (s.b_range.1 - s.b_range.0);
                s.a.eval(ta).lerp(s.b.eval(tb), v)
            }
            Surface::Nurbs(s) => s.eval(u, v),
        }
    }

    /// The point and its two first partial derivatives.
    pub fn d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        match self {
            Surface::Plane(s) => (s.frame.at(u, v), s.frame.x, s.frame.y),
            Surface::Cylinder(s) => {
                let f = &s.frame;
                let e = f.radial(u);
                (
                    f.origin + e * s.radius + f.z * v,
                    d_radial(f, u) * s.radius,
                    f.z,
                )
            }
            Surface::Cone(s) => {
                let f = &s.frame;
                let (sa, ca) = s.half_angle.sin_cos();
                let rho = s.radius + v * sa;
                let e = f.radial(u);
                (
                    f.origin + e * rho + f.z * (v * ca),
                    d_radial(f, u) * rho,
                    e * sa + f.z * ca,
                )
            }
            Surface::Sphere(s) => {
                let f = &s.frame;
                let (sv, cv) = v.sin_cos();
                let e = f.radial(u);
                let r = s.radius;
                (
                    f.origin + (e * cv + f.z * sv) * r,
                    d_radial(f, u) * (r * cv),
                    (f.z * cv - e * sv) * r,
                )
            }
            Surface::Torus(s) => {
                let f = &s.frame;
                let (sv, cv) = v.sin_cos();
                let e = f.radial(u);
                let rho = s.major + s.minor * cv;
                (
                    f.origin + e * rho + f.z * (s.minor * sv),
                    d_radial(f, u) * rho,
                    (f.z * cv - e * sv) * s.minor,
                )
            }
            Surface::Extrusion(s) => {
                let (p, d) = s.curve.d1(u);
                (p + s.dir * v, d, s.dir)
            }
            Surface::Revolution(s) => {
                let (q, dq) = s.curve.d1(v);
                let rot = Transform::rotation(s.origin, s.axis, u);
                let p = rot.point(q);
                (p, s.axis.cross(p - s.origin), rot.vector(dq))
            }
            Surface::Ruled(s) => {
                let (ta, sa) = (
                    s.a_range.0 + u * (s.a_range.1 - s.a_range.0),
                    s.a_range.1 - s.a_range.0,
                );
                let (tb, sb) = (
                    s.b_range.0 + u * (s.b_range.1 - s.b_range.0),
                    s.b_range.1 - s.b_range.0,
                );
                let (pa, da) = s.a.d1(ta);
                let (pb, db) = s.b.d1(tb);
                (
                    pa.lerp(pb, v),
                    da * (sa * (1.0 - v)) + db * (sb * v),
                    pb - pa,
                )
            }
            Surface::Nurbs(s) => s.d1(u, v),
        }
    }

    /// The three second partial derivatives, `(Suu, Suv, Svv)`.
    pub fn d2(&self, u: f64, v: f64) -> (Vec3, Vec3, Vec3) {
        match self {
            Surface::Plane(_) => (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO),
            Surface::Cylinder(s) => (-s.frame.radial(u) * s.radius, Vec3::ZERO, Vec3::ZERO),
            Surface::Cone(s) => {
                let f = &s.frame;
                let sa = s.half_angle.sin();
                let rho = s.radius + v * sa;
                (-f.radial(u) * rho, d_radial(f, u) * sa, Vec3::ZERO)
            }
            Surface::Sphere(s) => {
                let f = &s.frame;
                let (sv, cv) = v.sin_cos();
                let e = f.radial(u);
                let r = s.radius;
                (
                    -e * (r * cv),
                    -d_radial(f, u) * (r * sv),
                    -(f.z * sv + e * cv) * r,
                )
            }
            Surface::Torus(s) => {
                let f = &s.frame;
                let (sv, cv) = v.sin_cos();
                let e = f.radial(u);
                (
                    -e * (s.major + s.minor * cv),
                    -d_radial(f, u) * (s.minor * sv),
                    -(f.z * sv + e * cv) * s.minor,
                )
            }
            Surface::Extrusion(s) => (s.curve.d2(u).2, Vec3::ZERO, Vec3::ZERO),
            Surface::Revolution(s) => {
                let (q, dq, ddq) = s.curve.d2(v);
                let rot = Transform::rotation(s.origin, s.axis, u);
                let su = s.axis.cross(rot.point(q) - s.origin);
                (
                    s.axis.cross(su),
                    s.axis.cross(rot.vector(dq)),
                    rot.vector(ddq),
                )
            }
            Surface::Ruled(s) => {
                let sa = s.a_range.1 - s.a_range.0;
                let sb = s.b_range.1 - s.b_range.0;
                let (_, da, dda) = s.a.d2(s.a_range.0 + u * sa);
                let (_, db, ddb) = s.b.d2(s.b_range.0 + u * sb);
                (
                    dda * (sa * sa * (1.0 - v)) + ddb * (sb * sb * v),
                    db * sb - da * sa,
                    Vec3::ZERO,
                )
            }
            Surface::Nurbs(s) => {
                let [_, _, _, uu, uv, vv] = s.d2(u, v);
                (uu, uv, vv)
            }
        }
    }

    /// The unit natural normal. At a pole, where the derivatives' cross product vanishes, it is
    /// the limit from inside the parameter domain: from the side of the pole the surface's faces
    /// lie on.
    ///
    /// A cone's faces lie on its own nappe, where its radius `R + v·sin a` is not negative, and a
    /// torus's on its outer sheet, where `major + minor·cos v` is not (springrep turns and reads a
    /// spindle torus's inner sheet as a surface of revolution). The natural normal of each is that
    /// radius times a unit vector, so it turns over past the apex, or past the axis, where no face
    /// lies but a projection or an intersection curve through the apex may land; there it is the
    /// natural normal, turned over, so that a curve traced across the apex finds it continuous on
    /// each side. At the apex or pole itself it is the limit from the faces' side. The sign of the
    /// radius there cannot tell which side that is, nor can an exact comparison of `v` with the
    /// apex's parameter: a face's apex is placed from a frame, a radius and an angle that were each
    /// rounded where the cone was made, and its radius lands some ulps of those figures either
    /// side of zero, its `v` up to a hundred ulps either side of `−R / sin a`. So a radius within
    /// rounding of zero, sixteen ulps of the figures it is computed from, is the apex.
    ///
    /// On a surface of revolution whose meridian ends on the axis, the pole there is the limit from
    /// inside the meridian's domain, at the end and wherever the point is the end's. Where the
    /// meridian crosses the axis inside its domain, either half of it may be a face's, and the
    /// limit is taken from the side of rising `v`; a reader that knows its face reads
    /// `normal_from`, which takes it from the face's side.
    pub fn normal(&self, u: f64, v: f64) -> Vec3 {
        match self {
            Surface::Plane(s) => s.frame.z,
            Surface::Cylinder(s) => s.frame.radial(u),
            Surface::Cone(s) => {
                let (sa, ca) = s.half_angle.sin_cos();
                let n = s.frame.radial(u) * ca - s.frame.z * sa;
                let scale = s.frame.origin.norm() + s.radius.abs() + v.abs();
                if past_axis(s.radius + v * sa, scale) {
                    -n
                } else {
                    n
                }
            }
            // The sphere's outward normal: the natural normal's limit from inside at each pole,
            // the same from either side of it, so no rounding of the pole's latitude turns it.
            Surface::Sphere(s) => {
                let (sv, cv) = v.sin_cos();
                s.frame.radial(u) * cv + s.frame.z * sv
            }
            Surface::Torus(s) => {
                let (sv, cv) = v.sin_cos();
                let n = s.frame.radial(u) * cv + s.frame.z * sv;
                let scale = s.frame.origin.norm() + s.major.abs() + s.minor.abs();
                if past_axis(s.major + s.minor * cv, scale) {
                    -n
                } else {
                    n
                }
            }
            _ => {
                let (_, su, sv) = self.d1(u, v);
                if let Some(n) = across(su, sv) {
                    return n;
                }
                // At a pole where `su` vanishes it grows as `suv·(v − v_pole)`, so the normal is
                // the limit of `suv × sv` taken from inside the domain (and alike for `sv`). Along
                // a boundary line where the surface only stands still, `su` vanishes all along
                // the line, `suv` with it, and grows as `suu·(u − u_end)` off it: the normal is
                // the limit of `suu × sv` from inside (and alike for `sv`).
                if let Surface::Nurbs(n) = self {
                    let ((u0, u1), (v0, v1)) = n.domain();
                    let [_, su, sv, suu, suv, svv] = n.d2(u, v);
                    let uv = Vec2::new(u, v);
                    let at_end = |x: f64, lo: f64, hi: f64| x <= lo || x >= hi;
                    let (limit, top) = if su.norm() <= sv.norm() {
                        if at_end(u, u0, u1) && !self.line_is_point(uv, false) {
                            (suu.cross(sv), u - u0 > u1 - u)
                        } else {
                            (suv.cross(sv), v - v0 > v1 - v)
                        }
                    } else if at_end(v, v0, v1) && !self.line_is_point(uv, true) {
                        (su.cross(svv), v - v0 > v1 - v)
                    } else {
                        (su.cross(suv), u - u0 > u1 - u)
                    };
                    if let Some(l) = limit.unit() {
                        return if top { -l } else { l };
                    }
                }
                // A revolution's `su` is `z × (p − o)`, which off its pole grows as `(z × sv)·(v −
                // v_pole)`: the normal is the limit of `(z × sv) × sv` taken from inside the curve's
                // domain, not from past its end, where the curve runs on across the axis. That
                // holds at the end and anywhere so near it that the point is the end's, where the
                // meridian may already have crossed the axis by its rounding: a step of `v` from
                // there, as below, could land past the end and read the normal turned over.
                if let Surface::Revolution(r) = self
                    && let Some(z) = r.axis.unit()
                {
                    let (lo, hi) = r.curve.domain();
                    let top = v - lo > hi - v;
                    let end = if top { hi } else { lo };
                    let at_end = v <= lo
                        || v >= hi
                        || r.curve.eval(v).dist(r.curve.eval(end)) <= tol::LINEAR;
                    let pole = at_end || self.line_is_point(Vec2::new(u, v), false);
                    if pole && let Some(n) = z.cross(sv).cross(sv).unit() {
                        // A pole inside the meridian's domain, where the meridian crosses the
                        // axis: the halves either side of it each make the whole surface, a face
                        // uses one, and the surface alone cannot tell which. The limit is taken
                        // from the side of rising `v`; a reader that knows its face asks
                        // `Surface::normal_from`.
                        return if at_end && top { -n } else { n };
                    }
                }
                for (du, dv) in [(0.0, 1e-6), (0.0, -1e-6), (1e-6, 0.0), (-1e-6, 0.0)] {
                    let (_, su, sv) = self.d1(u + du, v + dv);
                    if let Some(n) = su.cross(sv).unit() {
                        return n;
                    }
                }
                Vec3::ZERO
            }
        }
    }

    /// The point and [`Surface::normal`] there: a spline's from one evaluation, where the normal
    /// is its two partial derivatives' cross product.
    pub(crate) fn eval_with_normal(&self, u: f64, v: f64) -> (Point3, Vec3) {
        if let Surface::Nurbs(s) = self {
            let (p, su, sv) = s.d1(u, v);
            if let Some(n) = across(su, sv) {
                return (p, n);
            }
        }
        (self.eval(u, v), self.normal(u, v))
    }

    /// [`Surface::normal`] at `(u, v)` read for a face that `inside`, the parameters of a point of
    /// the face, lies in: at a pole where the circle of `u` is one point, the natural normal's limit
    /// from the side of the pole the face lies on, whichever side that is. Away from such a pole,
    /// and on a surface that has none, [`Surface::normal`].
    ///
    /// The natural normal there is `ρ(v)` times a unit vector `m`, `ρ` the signed radius of the
    /// circle of `u`, which passes through zero at the pole; so the limit is `m` turned by the
    /// sign `ρ` takes towards `inside`: `sin a·Δv` on a cone, `−sin v·Δv` on a torus, and on a
    /// surface of revolution `Δv` itself, `m` being `(z × ∂v) × ∂v` (`su` grows as `(z × ∂v)·(v −
    /// v_pole)` off the pole). `Δv` is `inside`'s `v` less `v`, by the shorter way round where
    /// `v` is periodic. This decides what [`Surface::normal`] cannot at a pole inside a surface of
    /// revolution's meridian, where the meridian crosses the axis and either half may be a face's,
    /// and on the inner sheet of a spindle torus.
    pub(crate) fn normal_from(&self, u: f64, v: f64, inside: Vec2) -> Vec3 {
        let normal = || self.normal(u, v);
        if !self.line_is_point(Vec2::new(u, v), false) {
            return normal();
        }
        let dv = match self.v_period() {
            Some(t) => {
                let d = (inside.y - v).rem_euclid(t);
                if d > 0.5 * t { d - t } else { d }
            }
            None => inside.y - v,
        };
        let (m, rate) = match self {
            Surface::Cone(s) => {
                let (sa, ca) = s.half_angle.sin_cos();
                (s.frame.radial(u) * ca - s.frame.z * sa, sa)
            }
            // A horn torus's tube only touches its axis: the radius is not negative either side.
            Surface::Torus(s) if s.major >= s.minor => return normal(),
            Surface::Torus(s) => {
                let (sv, cv) = v.sin_cos();
                (s.frame.radial(u) * cv + s.frame.z * sv, -s.minor * sv)
            }
            Surface::Revolution(r) => {
                let (_, _, sv) = self.d1(u, v);
                let Some(m) = r.axis.cross(sv).cross(sv).unit() else {
                    return normal();
                };
                (m, 1.0)
            }
            _ => return normal(),
        };
        let side = rate * dv;
        if side > 0.0 {
            m
        } else if side < 0.0 {
            -m
        } else {
            normal()
        }
    }

    /// Whether the line of `u` through `uv` (of `v`, `along_v`) is one point within `LINEAR`, as at
    /// a pole. A vanishing derivative alone is not one: it only makes the parameterisation singular
    /// at that point (do Carmo, *Differential Geometry of Curves and Surfaces*, §2-2), and a spline
    /// whose end control points coincide has a zero end derivative (Piegl & Tiller, *The NURBS
    /// Book*, §3.3) along a whole end line that is a curve all the same.
    ///
    /// Each surface answers in closed form. A line of `u` on a cone, a sphere, a torus or a
    /// revolution is a circle about the axis, a point where its radius is; a ruling of a ruled
    /// surface is the segment between its two curves, a point where they meet; a spline's line is
    /// a point where its control points are ([`NurbsSurface::line_is_point`]). No other line of
    /// these surfaces, and no line of a plane, a cylinder or an extrusion, is a point.
    pub(crate) fn line_is_point(&self, uv: Vec2, along_v: bool) -> bool {
        let (u, v) = (uv.x, uv.y);
        let radius = match (self, along_v) {
            (Surface::Nurbs(n), _) => {
                return n.line_is_point(along_v, if along_v { u } else { v });
            }
            (Surface::Cone(s), false) => (s.radius + v * s.half_angle.sin()).abs(),
            (Surface::Sphere(s), false) => s.radius * v.cos().abs(),
            (Surface::Torus(s), false) => (s.major + s.minor * v.cos()).abs(),
            (Surface::Revolution(s), false) => {
                let w = s.curve.eval(v) - s.origin;
                (w - s.axis * w.dot(s.axis)).norm()
            }
            (Surface::Ruled(_), true) => {
                let (q0, q1) = (self.eval(u, 0.0), self.eval(u, 1.0));
                q0.dist(q1)
            }
            _ => return false,
        };
        radius <= tol::LINEAR
    }

    pub fn u_period(&self) -> Option<f64> {
        match self {
            Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::Revolution(_) => Some(TAU),
            Surface::Extrusion(s) => s.curve.period(),
            Surface::Nurbs(s) => s.u_period(),
            Surface::Plane(_) | Surface::Ruled(_) => None,
        }
    }

    pub fn v_period(&self) -> Option<f64> {
        match self {
            Surface::Torus(_) => Some(TAU),
            Surface::Revolution(s) => s.curve.period(),
            Surface::Nurbs(s) => s.v_period(),
            _ => None,
        }
    }

    /// Parameters strictly inside (u0, u1) where the surface may lose smoothness along `u`.
    pub fn u_breakpoints(&self, u0: f64, u1: f64) -> Vec<f64> {
        match self {
            Surface::Extrusion(s) => s.curve.breakpoints(u0, u1),
            Surface::Ruled(s) => {
                let map = |r: (f64, f64), c: &Curve| -> Vec<f64> {
                    let (lo, hi) = (r.0 + u0 * (r.1 - r.0), r.0 + u1 * (r.1 - r.0));
                    let (lo, hi) = (lo.min(hi), lo.max(hi));
                    c.breakpoints(lo, hi)
                        .into_iter()
                        .map(|t| (t - r.0) / (r.1 - r.0))
                        .collect()
                };
                let mut out = map(s.a_range, &s.a);
                out.extend(map(s.b_range, &s.b));
                out.sort_by(f64::total_cmp);
                out.dedup();
                out
            }
            Surface::Nurbs(s) => s.u_breakpoints(u0, u1),
            _ => Vec::new(),
        }
    }

    /// Parameters strictly inside (v0, v1) where the surface may lose smoothness along `v`.
    pub fn v_breakpoints(&self, v0: f64, v1: f64) -> Vec<f64> {
        match self {
            Surface::Revolution(s) => s.curve.breakpoints(v0, v1),
            Surface::Nurbs(s) => s.v_breakpoints(v0, v1),
            _ => Vec::new(),
        }
    }

    pub fn transformed(&self, t: &Transform) -> Surface {
        match self {
            Surface::Plane(s) => Surface::Plane(Plane {
                frame: s.frame.transformed(t),
            }),
            Surface::Cylinder(s) => Surface::Cylinder(Cylinder {
                frame: s.frame.transformed(t),
                ..*s
            }),
            Surface::Cone(s) => Surface::Cone(Cone {
                frame: s.frame.transformed(t),
                ..*s
            }),
            Surface::Sphere(s) => Surface::Sphere(Sphere {
                frame: s.frame.transformed(t),
                ..*s
            }),
            Surface::Torus(s) => Surface::Torus(Torus {
                frame: s.frame.transformed(t),
                ..*s
            }),
            Surface::Extrusion(s) => Surface::Extrusion(Box::new(Extrusion {
                curve: s.curve.transformed(t),
                dir: t.vector(s.dir),
            })),
            Surface::Revolution(s) => Surface::Revolution(Box::new(Revolution {
                curve: s.curve.transformed(t),
                origin: t.point(s.origin),
                axis: t.vector(s.axis),
            })),
            Surface::Ruled(s) => Surface::Ruled(Box::new(Ruled {
                a: s.a.transformed(t),
                b: s.b.transformed(t),
                ..(**s).clone()
            })),
            Surface::Nurbs(s) => Surface::Nurbs(Box::new(s.transformed(t))),
        }
    }

    /// `p`'s parameters on the generator of a cone, or the tube circle of a torus, in the half
    /// plane through `p` and the axis: the foot on that line or circle, though the other one in the
    /// same meridian plane may be nearer. Its `u` is `p`'s own angle, so it turns with `p` along a
    /// path, as a pcurve carried across a spindle torus's axis needs. Any other surface's
    /// [`Surface::project`].
    pub(crate) fn project_in_half_plane(&self, p: Point3) -> Vec2 {
        match self {
            Surface::Cone(s) => {
                let l = s.frame.to_local(p);
                let (sa, ca) = s.half_angle.sin_cos();
                Vec2::new(angle_of(l), (l.x.hypot(l.y) - s.radius) * sa + l.z * ca)
            }
            Surface::Torus(s) => {
                let l = s.frame.to_local(p);
                let rho = l.x.hypot(l.y);
                Vec2::new(angle_of(l), l.z.atan2(rho - s.major).rem_euclid(TAU))
            }
            _ => self.project(p),
        }
    }

    /// `p`'s parameters on the other generator of a cone, or the other tube circle of a torus, in
    /// the meridian plane through `p`: the one half a turn round, which crosses the apex, or the
    /// axis, onto `p`'s side. Any other surface's [`Surface::project`].
    fn project_across_axis(&self, p: Point3) -> Vec2 {
        match self {
            Surface::Cone(s) => {
                let l = s.frame.to_local(p);
                let (sa, ca) = s.half_angle.sin_cos();
                Vec2::new(
                    (angle_of(l) + PI).rem_euclid(TAU),
                    (-l.x.hypot(l.y) - s.radius) * sa + l.z * ca,
                )
            }
            Surface::Torus(s) => {
                let l = s.frame.to_local(p);
                Vec2::new(
                    (angle_of(l) + PI).rem_euclid(TAU),
                    l.z.atan2(-l.x.hypot(l.y) - s.major).rem_euclid(TAU),
                )
            }
            _ => self.project(p),
        }
    }

    /// Whether the point at `uv` of a torus stands on the ray at its own angle `u`, on the part of
    /// its tube circles short of the axis. A spindle torus's tube circles reach past the axis onto
    /// the far sheet. True for any other surface.
    fn on_near_sheet(&self, uv: Vec2) -> bool {
        match self {
            Surface::Torus(s) => s.major + s.minor * uv.y.cos() >= 0.0,
            _ => true,
        }
    }

    /// The parameters of the surface point nearest `p`. A periodic parameter comes back in its
    /// first period.
    pub fn project(&self, p: Point3) -> Vec2 {
        match self {
            Surface::Plane(s) => {
                let l = s.frame.to_local(p);
                Vec2::new(l.x, l.y)
            }
            Surface::Cylinder(s) => {
                let l = s.frame.to_local(p);
                Vec2::new(angle_of(l), l.z)
            }
            // The meridian plane through `p` holds two of a cone's generators, the one at `p`'s
            // own angle and the one half a turn round, which crosses the apex onto `p`'s side; so
            // it holds two of a torus's tube circles, and a spindle torus's far one reaches past
            // the axis to `p`'s side. The nearest point is on the nearer of the two.
            Surface::Cone(_) => self.nearer(
                p,
                self.project_in_half_plane(p),
                self.project_across_axis(p),
            ),
            Surface::Sphere(s) => {
                let l = s.frame.to_local(p);
                Vec2::new(angle_of(l), l.z.atan2(l.x.hypot(l.y)))
            }
            Surface::Torus(s) => {
                let near = self.project_in_half_plane(p);
                if s.minor <= s.major {
                    return near;
                }
                self.nearer(p, near, self.project_across_axis(p))
            }
            Surface::Extrusion(s) if s.curve.spline().is_some() => {
                let (a, b) = s.curve.domain();
                let spline = s.curve.spline().expect("checked above");
                // The nearest point lies on the generator through the curve point nearest `p`
                // seen along the extrusion.
                let u = spline.nearest(p, Some(s.dir), a, b);
                let v = (p - s.curve.eval(u)).dot(s.dir);
                self.refine_projection(p, std::iter::once(Vec2::new(u, v)))
            }
            Surface::Extrusion(s) => {
                if let Some(uv) = circular_shadow(s, p) {
                    return uv;
                }
                if let Curve::Nurbs(c) = &s.curve
                    && let Some(seed) = nurbs_extrusion_seed(c, s.dir, p)
                {
                    return self.refine_projection(p, std::iter::once(seed));
                }
                let (a, b) = finite_domain(&s.curve);
                let seeds = curve_seeds(&s.curve, a, b)
                    .into_iter()
                    .map(|u| Vec2::new(u, (p - s.curve.eval(u)).dot(s.dir)));
                self.refine_projection(p, seeds)
            }
            Surface::Revolution(s) => self.project_meridian(&Meridian::with_angles(s), p),
            Surface::Ruled(_) => {
                let seeds = (0..=16)
                    .flat_map(|i| (0..=4).map(move |j| Vec2::new(i as f64 / 16.0, j as f64 / 4.0)));
                self.refine_projection(p, seeds)
            }
            Surface::Nurbs(s) => s.project(p),
        }
    }

    /// Every parameter pair of the point of the surface nearest `p`: one, but on a surface of
    /// revolution whose meridian crosses its axis, where each half of the meridian turned about the
    /// axis may cover the same points, one for each half that comes as near. A face on such a
    /// surface uses one half, and a point of it is told by the pair that half gives it. So too on
    /// a cone or a spindle torus, whose meridian plane through `p` holds two generators or two
    /// tube circles: each that comes within [`tol::LINEAR`] of as near gives a pair. Near a spindle
    /// torus's axis its two sheets lie within that of each other, and a point of one may come out
    /// nearer the other by rounding.
    pub(crate) fn project_all(&self, p: Point3) -> Vec<Vec2> {
        if self.covers_twice() && !matches!(self, Surface::Revolution(_)) {
            let pairs = [self.project_in_half_plane(p), self.project_across_axis(p)];
            let off = pairs.map(|uv| self.eval(uv.x, uv.y).dist(p));
            let least = off[0].min(off[1]);
            return (0..2)
                .filter(|&i| off[i] <= least + tol::LINEAR)
                .map(|i| pairs[i])
                .collect();
        }
        let Surface::Revolution(s) = self else {
            return vec![self.project(p)];
        };
        let m = Meridian::of(s);
        let seeds = meridian_seeds(s, &m, p);
        let found: Vec<(f64, Vec2)> = seeds
            .into_iter()
            .map(|v| {
                let uv = self.refine_projection(p, std::iter::once(m.seed(s, p, v)));
                (self.eval(uv.x, uv.y).dist(p), uv)
            })
            .collect();
        let least = found.iter().map(|f| f.0).fold(f64::INFINITY, f64::min);
        let mut out: Vec<Vec2> = Vec::new();
        for (d, uv) in found {
            if d <= least + tol::LINEAR && !out.iter().any(|o| o.dist(uv) <= 1e-12) {
                out.push(uv);
            }
        }
        if out.is_empty() {
            out.push(self.project(p));
        }
        out
    }

    /// Whether a point of the surface may take two pairs of parameters that are not a period
    /// apart ([`Surface::project_all`]): on a surface of revolution, whose meridian may cross its
    /// axis, a cone, whose two sheets meet at its apex, and a spindle torus, whose two meet on its
    /// axis.
    pub(crate) fn covers_twice(&self) -> bool {
        match self {
            Surface::Revolution(_) | Surface::Cone(_) => true,
            Surface::Torus(t) => t.minor > t.major,
            _ => false,
        }
    }

    /// [`Surface::project`] onto a surface of revolution from its meridian `m`, read once
    /// ([`Meridian::with_angles`]) for as many points as are projected onto it: the same
    /// parameters. Each sample's seed is placed on the surface, to pick the nearest, by turning the
    /// curve's point there, which `m` holds, as [`Surface::eval`] turns it.
    pub(crate) fn project_meridian(&self, m: &Meridian, p: Point3) -> Vec2 {
        let Surface::Revolution(s) = self else {
            return self.project(p);
        };
        // A sample's seed is the angle of `p` less its own, as [`Meridian::seed`] turns it, and
        // lies as far from `p` as the sample lies from it in the meridian plane, up to rounding.
        // One farther there than the nearest sample by more cannot be the nearest seed, and is not
        // placed on the surface ([`Surface::project_on`] keeps the same seeds).
        let ang = angle_of(m.frame.to_local(p));
        let target = m.to_meridian(p);
        let least = (m.at.iter())
            .map(|q| q.dist(target))
            .fold(f64::INFINITY, f64::min);
        let far = least + 1e-9 * (1.0 + least + target.norm());
        let mut best = (f64::INFINITY, Vec2::ZERO);
        for (k, v) in meridian_seeds(s, m, p).into_iter().enumerate() {
            let (uv, q) = match (m.points.get(k), m.angles.get(k)) {
                (Some(_), Some(_)) if m.at[k].dist(target) > far => continue,
                (Some(&q), Some(&at)) => {
                    let uv = Vec2::new((ang - at).rem_euclid(TAU), v);
                    (uv, Transform::rotation(s.origin, s.axis, uv.x).point(q))
                }
                _ => {
                    let uv = m.seed(s, p, v);
                    (uv, self.eval(uv.x, uv.y))
                }
            };
            let d = q.dist(p);
            if d < best.0 {
                best = (d, uv);
            }
        }
        self.refine_projection(p, std::iter::once(best.1))
    }

    /// [`Surface::project`] onto a surface of revolution whose meridian `m` holds, for many points
    /// in turn: the same seeds and the same point. A seed turned to the angle of `p` lies as far
    /// from `p` as its place in the meridian plane lies from that of `p`, so only the seeds within
    /// rounding of the nearest there are placed on the surface to pick the nearest from.
    ///
    /// A meridian that crosses its axis gives each point a pair of parameters from each half, and
    /// the natural normal is opposite at the two. Where both halves come as near, the pair is taken
    /// from one fixed half, so the side of the surface a point lies on, read along the normal
    /// there, is the same for every point: which pair the nearest seed gave was a matter of
    /// rounding, and the side read off it changed from point to point.
    pub(crate) fn project_on(&self, m: &Meridian, p: Point3) -> Vec2 {
        let Surface::Revolution(s) = self else {
            return self.project(p);
        };
        let target = m.to_meridian(p);
        let seeds = meridian_seeds(s, m, p);
        let gaps: Vec<f64> = (0..seeds.len())
            .map(|k| match m.at.get(k) {
                Some(q) => q.dist(target),
                None => m.to_meridian(s.curve.eval(seeds[k])).dist(target),
            })
            .collect();
        let least = gaps.iter().copied().fold(f64::INFINITY, f64::min);
        let near = least + 1e-9 * (1.0 + least + target.norm());
        let mut nearest: Vec<f64> = (0..seeds.len())
            .filter(|&k| gaps[k] <= near)
            .map(|k| seeds[k])
            .collect();
        let Some(half) = m.half else {
            return self.refine_projection(p, nearest.into_iter().map(|v| m.seed(s, p, v)));
        };
        if nearest
            .iter()
            .any(|&v| half_side(s, half, v) != Some(false))
        {
            nearest.retain(|&v| half_side(s, half, v) != Some(false));
        }
        let uv = self.refine_projection(p, nearest.into_iter().map(|v| m.seed(s, p, v)));
        // Beside a pole a step strays as readily on past it onto the other half.
        self.on_hint_half(s, p, uv, Vec2::new(0.0, half))
    }

    /// As [`Surface::project`], with each periodic parameter moved by whole periods to lie
    /// nearest `hint`. At a pole, where every `u` is the same point, `u` stays at the hint's, so a
    /// curve through the pole keeps the `u` it arrived with.
    pub fn project_near(&self, p: Point3, hint: Vec2) -> Vec2 {
        self.project_near_by(p, hint, |q| self.project(q))
    }

    /// [`Surface::project_near`], with `global` for the nearest point, [`Surface::project`]'s,
    /// where the walk from `hint` does not settle it: one that reads what the projections onto
    /// the surface share once for many ([`Surface::project_meridian`]).
    pub(crate) fn project_near_by(
        &self,
        p: Point3,
        hint: Vec2,
        global: impl Fn(Point3) -> Vec2,
    ) -> Vec2 {
        // [`Surface::project_near_at`]'s parameters, without the normal it works out beside them.
        let uv = self.project_near_raw_by(p, hint, global);
        let (_, su, _) = self.d1(uv.x, uv.y);
        self.toward(uv, hint, su)
    }

    /// [`Surface::project_near`] with the partial derivatives at the parameters it gives, as
    /// [`Surface::d1`] gives them there. The evaluation that places the parameters is at the
    /// projection's own; where placing them moves neither, as on a surface without a period away
    /// from a pole, its derivatives are those, and the surface is evaluated once.
    pub(crate) fn project_near_with_d1(&self, p: Point3, hint: Vec2) -> (Vec2, Vec3, Vec3) {
        let raw = self.project_near_raw(p, hint);
        let (_, su, sv) = self.d1(raw.x, raw.y);
        let uv = self.toward(raw, hint, su);
        if uv.x.to_bits() == raw.x.to_bits() && uv.y.to_bits() == raw.y.to_bits() {
            return (uv, su, sv);
        }
        let (_, su, sv) = self.d1(uv.x, uv.y);
        (uv, su, sv)
    }

    /// [`Surface::project_near`] with the surface point there and its unit natural normal, from
    /// the one evaluation that places the parameters.
    pub fn project_near_at(&self, p: Point3, hint: Vec2) -> (Vec2, Point3, Vec3) {
        self.placed_near(self.project_near_raw(p, hint), hint)
    }

    /// The parameters of a point of the surface within `r` of `p`, if there is one: on a spline
    /// [`NurbsSurface::point_within`], which is certain of the answer without finding the nearest
    /// point; elsewhere the nearest point, where it is that near.
    pub(crate) fn point_within(&self, p: Point3, r: f64) -> Option<Vec2> {
        match self {
            Surface::Nurbs(s) => s.point_within(p, r),
            _ => {
                let uv = self.project(p);
                (self.eval(uv.x, uv.y).dist(p) <= r).then_some(uv)
            }
        }
    }

    /// [`Surface::project_near_at`] for a point carried on from `hint`, as an iterate of a
    /// refinement onto two surfaces is, whose caller checks the point it converges to: on a
    /// spline, [`NurbsSurface::project_onward`], which does not certify a fallback to the global
    /// nearest point; elsewhere the same.
    pub(crate) fn project_onward_at(&self, p: Point3, hint: Vec2) -> (Vec2, Point3, Vec3) {
        match self {
            Surface::Nurbs(s) => self.placed_near(s.project_onward(p, hint), hint),
            _ => self.project_near_at(p, hint),
        }
    }

    /// The parameters `uv` a projection near `hint` placed a point at, moved toward the hint, with
    /// the surface point there and its unit natural normal.
    fn placed_near(&self, uv: Vec2, hint: Vec2) -> (Vec2, Point3, Vec3) {
        let (q, su, sv) = self.d1(uv.x, uv.y);
        let out = self.toward(uv, hint, su);
        let n = match self {
            Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => self.normal(out.x, out.y),
            _ => across(su, sv).unwrap_or_else(|| self.normal(out.x, out.y)),
        };
        (out, q, n)
    }

    /// [`Surface::project_near`] with the partial derivatives there, a spline's from its span
    /// polynomials.
    pub(crate) fn project_near_d1(&self, p: Point3, hint: Vec2) -> (Vec2, Vec3, Vec3) {
        let uv = self.project_near_raw(p, hint);
        let (_, su, sv) = match self {
            Surface::Nurbs(n) => n.d1_by_polys(uv.x, uv.y),
            _ => self.d1(uv.x, uv.y),
        };
        (self.toward(uv, hint, su), su, sv)
    }

    /// [`Surface::project_near_d1`] on a spline, with the second partial derivatives too, from
    /// the one evaluation: `(S, Su, Sv, Suu, Suv, Svv)` at the parameters given.
    pub(crate) fn project_near_d2(
        &self,
        n: &NurbsSurface,
        p: Point3,
        hint: Vec2,
    ) -> (Vec2, [Vec3; 6]) {
        let uv = self.project_near_raw(p, hint);
        let d = n.d2(uv.x, uv.y);
        (self.toward(uv, hint, d[1]), d)
    }

    /// The parameters [`Surface::project_near`] places `p` at, before they are moved toward `hint`.
    fn project_near_raw(&self, p: Point3, hint: Vec2) -> Vec2 {
        self.project_near_raw_by(p, hint, |q| self.project(q))
    }

    /// [`Surface::project_near_raw`], with `global` for the nearest point, [`Surface::project`]'s,
    /// where the walk from `hint` does not settle it.
    fn project_near_raw_by(&self, p: Point3, hint: Vec2, global: impl Fn(Point3) -> Vec2) -> Vec2 {
        if let Surface::Extrusion(e) = self
            && let Some(uv) = circular_shadow(e, p)
        {
            return uv;
        }
        match self {
            // A point on the surface near the hint is found by Newton from the hint alone; the
            // global seed search is needed only when that lands off the surface.
            Surface::Extrusion(e) if e.curve.spline().is_some() => {
                match extrusion_near(e, p, hint.x) {
                    Some(uv) if self.eval(uv.x, uv.y).dist(p) <= tol::LINEAR => uv,
                    _ => global(p),
                }
            }
            // The global search is taken only where that lands off the surface and it finds a
            // nearer point: a point off the surface, as a step of a trace between two surfaces
            // is, keeps the foot near the hint where none is nearer. A surface of revolution whose
            // meridian crosses its axis gives that foot a second pair of parameters, from the other
            // half of the meridian half a turn away, and the global search may give that one: its
            // normal is the other way, and a trace refined onto it turns back.
            Surface::Extrusion(_) | Surface::Revolution(_) | Surface::Ruled(_) => {
                let local = self.refine_projection(p, std::iter::once(hint));
                let near = self.eval(local.x, local.y).dist(p);
                let found = if near <= tol::LINEAR {
                    local
                } else {
                    let global = global(p);
                    if near <= self.eval(global.x, global.y).dist(p) + 1e-3 * tol::LINEAR {
                        local
                    } else {
                        global
                    }
                };
                match self {
                    Surface::Revolution(r) => self.on_hint_half(r, p, found, hint),
                    _ => found,
                }
            }
            Surface::Nurbs(s) => s.project_near(p, hint),
            // The nearest foot is not taken: a point stepped off a face, as a pcurve followed past
            // its edge is, can lie nearer the other nappe or the other tube circle, a part of the
            // surface the face does not reach, and must not come back there. The foot in `p`'s own
            // half plane is taken, which turns with `p` across a spindle torus's axis.
            //
            // But a curve along a generator, as two cones sharing an apex meet in, runs on through
            // the apex onto the other nappe along the same line: past the apex, `p` stands half a
            // turn from the hint's `u`, its own half plane's foot is the apex or beyond, off by as
            // far as `p` is from it, and the foot across the axis is the point itself, on the
            // hint's generator. Where that is so, the point comes back at itself.
            Surface::Cone(_) => {
                let near = self.project_in_half_plane(p);
                if self.eval(near.x, near.y).dist(p) <= tol::LINEAR {
                    return near;
                }
                let far = self.project_across_axis(p);
                let turn = |u: f64| {
                    let d = (u - hint.x).rem_euclid(TAU);
                    d.min(TAU - d)
                };
                if turn(far.x) < turn(near.x) && self.eval(far.x, far.y).dist(p) <= tol::LINEAR {
                    far
                } else {
                    near
                }
            }
            // But a point of a face that lies on a spindle torus's tube circles past its axis, as
            // a lemon-shaped face does, stands half a turn from its own `u`, on the other tube
            // circle of its meridian plane: its own half plane's foot is off the surface and on
            // the near sheet. Where the hint is on the far sheet and the foot across the axis is
            // the point itself, the point comes back at itself.
            Surface::Torus(_) => {
                let near = self.project_in_half_plane(p);
                if self.eval(near.x, near.y).dist(p) <= tol::LINEAR {
                    return near;
                }
                let sheet = self.on_near_sheet(hint);
                let far = self.project_across_axis(p);
                if self.on_near_sheet(near) != sheet
                    && self.on_near_sheet(far) == sheet
                    && self.eval(far.x, far.y).dist(p) <= tol::LINEAR
                {
                    far
                } else {
                    near
                }
            }
            _ => global(p),
        }
    }

    /// `uv`, the parameters of the foot of `p` on surface of revolution `r`, moved onto the half of
    /// the meridian `hint` is on. A meridian that crosses the axis gives each point a pair from each
    /// half, between two poles; a face uses one half, and a curve on it keeps to that half. Passing
    /// beside a pole, a refinement from the last point's parameters steps as readily on past the
    /// pole along the meridian, onto the other half's pair half a turn round, as round the axis.
    /// The halves are told apart by the side of the axis the meridian's point lies on, in the
    /// meridian's own plane: a meridian that is not planar about the axis, or that only meets it,
    /// has no other pair on the hint's side, and `uv` stands.
    fn on_hint_half(&self, r: &Revolution, p: Point3, uv: Vec2, hint: Vec2) -> Vec2 {
        let side = |v: f64| half_side(r, hint.y, v);
        if side(uv.y) != Some(false) {
            return uv;
        }
        self.project_all(p)
            .into_iter()
            .filter(|o| side(o.y) == Some(true))
            .filter(|o| self.eval(o.x, o.y).dist(p) <= self.eval(uv.x, uv.y).dist(p) + tol::LINEAR)
            .min_by(|a, b| {
                let gap = |o: &Vec2| {
                    let d = o.y - hint.y;
                    r.curve
                        .period()
                        .map_or(d, |t| d - (d / t).round() * t)
                        .abs()
                };
                gap(a).total_cmp(&gap(b))
            })
            .unwrap_or(uv)
    }

    /// `uv` with each periodic parameter moved by whole periods to lie nearest `hint`, and `u` the
    /// hint's where the point is a pole: where the hint's `u` names the same point.
    fn toward(&self, uv: Vec2, hint: Vec2, su: Vec3) -> Vec2 {
        let shift = |x: f64, h: f64, period: Option<f64>| match period {
            Some(t) => x + ((h - x) / t).round() * t,
            None => x,
        };
        // A small `su` alone is not a pole: just beside one, the hint's `u` can be a whole
        // tolerance away, which a fit to half the tolerance cannot absorb.
        let pole = || self.eval(hint.x, uv.y).dist(self.eval(uv.x, uv.y)) <= 1e-3 * tol::LINEAR;
        let u = if su.norm() <= tol::LINEAR && pole() {
            hint.x
        } else {
            shift(uv.x, hint.x, self.u_period())
        };
        Vec2::new(u, shift(uv.y, hint.y, self.v_period()))
    }

    /// Of the parameters `near` and `far`, those whose point is nearer `p`, as the surface itself
    /// gives it; `near` where they are as near, as at a point on both sheets, where a spindle torus
    /// crosses its axis or at a cone's apex.
    fn nearer(&self, p: Point3, near: Vec2, far: Vec2) -> Vec2 {
        if self.eval(far.x, far.y).dist(p) < self.eval(near.x, near.y).dist(p) {
            far
        } else {
            near
        }
    }

    fn refine_projection(&self, p: Point3, seeds: impl Iterator<Item = Vec2>) -> Vec2 {
        let mut best = (f64::INFINITY, Vec2::ZERO);
        for s in seeds {
            let d = self.eval(s.x, s.y).dist(p);
            if d < best.0 {
                best = (d, s);
            }
        }
        let mut uv = best.1;
        for _ in 0..60 {
            let (q, su, sv) = self.d1(uv.x, uv.y);
            let r = q - p;
            // At a pole one partial vanishes, and the step along the other alone leaves it: a
            // seed on a revolution's axis would otherwise hold a point beside the pole there.
            let along = |s: Vec3| (s.dot(s) > 0.0).then(|| -s.dot(r) / s.dot(s));
            let Some((du, dv)) = solve2(
                su.dot(su),
                su.dot(sv),
                su.dot(sv),
                sv.dot(sv),
                -su.dot(r),
                -sv.dot(r),
            )
            .or_else(|| match (su.norm() <= sv.norm(), along(su), along(sv)) {
                (true, _, Some(dv)) => Some((0.0, dv)),
                (false, Some(du), _) => Some((du, 0.0)),
                _ => None,
            }) else {
                break;
            };
            let mut next = Vec2::new(uv.x + du, uv.y + dv);
            // A surface of revolution ends where its curve does: past an end, a curve that comes
            // back to the axis there runs on across it, and the points it sweeps are the
            // surface's own, turned half a turn, with the normal the other way.
            if let Surface::Revolution(s) = self
                && s.curve.period().is_none()
            {
                let (a, b) = s.curve.domain();
                next.y = next.y.clamp(a, b);
            }
            let (du, dv) = (next.x - uv.x, next.y - uv.y);
            let done = du.abs() + dv.abs() <= 1e-15 * (1.0 + uv.x.abs() + uv.y.abs());
            if self.eval(next.x, next.y).dist(p) > r.norm() * (1.0 + 1e-12) + 1e-15 {
                break;
            }
            uv = next;
            if done {
                break;
            }
        }
        let wrap = |x: f64, period: Option<f64>, start: f64| match period {
            Some(t) => start + (x - start).rem_euclid(t),
            None => x,
        };
        let u0 = match self {
            Surface::Extrusion(s) => s.curve.domain().0,
            _ => 0.0,
        };
        let v0 = match self {
            Surface::Revolution(s) => s.curve.domain().0,
            _ => 0.0,
        };
        Vec2::new(
            wrap(uv.x, self.u_period(), u0),
            wrap(uv.y, self.v_period(), v0),
        )
    }
}

/// The nearest point of an extrusion by Newton's method on the curve parameter alone, from `u`:
/// across the extrusion's direction the surface is its curve, and `v` follows in closed form.
pub(crate) fn extrusion_near(e: &Extrusion, p: Point3, mut u: f64) -> Option<Vec2> {
    let flat = |w: Vec3| w - e.dir * w.dot(e.dir);
    let mut step = f64::INFINITY;
    for _ in 0..30 {
        let (c, d1, d2) = e.curve.d2(u);
        let (r, d1) = (flat(c - p), flat(d1));
        let f = r.dot(d1);
        let df = d1.norm2() + r.dot(flat(d2));
        if df <= 0.0 {
            return None;
        }
        step = f / df;
        u -= step;
        if step.abs() <= 1e-15 * (1.0 + u.abs()) {
            break;
        }
    }
    // Rounding may keep the last steps from vanishing; the caller checks the point is on `e`.
    (step.abs() <= 1e-9 * (1.0 + u.abs())).then(|| Vec2::new(u, (p - e.curve.eval(u)).dot(e.dir)))
}

/// The nearest of [`curve_seeds`]'s seeds on an extrusion of NURBS curve `c` along `dir`, bit for
/// bit, pruning knot spans whose control-point ball cannot come as near `p` across `dir` as the
/// best seed found so far. `None` where the curve's domain is clipped by [`finite_domain`] or its
/// period differs from its domain.
fn nurbs_extrusion_seed(c: &super::NurbsCurve, dir: Vec3, p: Point3) -> Option<Vec2> {
    let (a, b) = c.domain();
    if a < -1e4 || b > 1e4 || c.period().is_some_and(|t| t != b - a) {
        return None;
    }
    let unit = dir.unit()?;
    let spans = c.spans();
    if spans.is_empty() {
        return None;
    }
    let lower = |s: &super::nurbs::CurveSpan| {
        let off = s.centre - p;
        let gap = (off - unit * off.dot(unit)).norm();
        (gap - s.radius) - 1e-11 * (1.0 + gap + s.radius)
    };
    let (first, _) = spans
        .iter()
        .enumerate()
        .map(|(k, s)| (k, lower(s)))
        .min_by(|x, y| x.1.total_cmp(&y.1))?;
    let mut best = (f64::INFINITY, usize::MAX, Vec2::ZERO);
    let consider = |best: &mut (f64, usize, Vec2), idx: usize, u: f64| {
        let q = c.eval(u);
        let v = (p - q).dot(dir);
        let d = (q + dir * v).dist(p);
        if d < best.0 || (d == best.0 && idx < best.1) {
            *best = (d, idx, Vec2::new(u, v));
        }
    };
    let search_span = |best: &mut (f64, usize, Vec2), k: usize, s: &super::nurbs::CurveSpan| {
        for i in 0..8 {
            consider(best, k * 8 + i, s.t0 + (s.t1 - s.t0) * i as f64 / 8.0);
        }
    };
    search_span(&mut best, first, &spans[first]);
    consider(&mut best, spans.len() * 8, b);
    for (k, s) in spans.iter().enumerate() {
        let lb = lower(s);
        if k != first && (lb <= best.0 || lb.is_nan()) {
            search_span(&mut best, k, s);
        }
    }
    Some(best.2)
}

fn finite_domain(c: &Curve) -> (f64, f64) {
    let (a, b) = c.domain();
    (a.max(-1e4), b.min(1e4))
}

/// A surface of revolution's curve read once for the projections onto it: its samples, and where
/// each lies in the meridian plane, by its distance from the axis and its place along it.
pub(crate) struct Meridian {
    frame: Frame,
    /// The end of the curve's domain the samples stop at.
    end: f64,
    samples: Vec<f64>,
    /// The curve's point at each sample.
    points: Vec<Point3>,
    at: Vec<Vec2>,
    /// The angle about the axis of the curve's point at each sample ([`Meridian::angle`]), where
    /// [`Meridian::with_angles`] read them; empty otherwise.
    angles: Vec<f64>,
    /// Where the curve meets its axis, in a plane through it: the parameter of its first sample
    /// off the axis, which names the half of the meridian [`Surface::project_on`] keeps to where
    /// both halves come as near.
    half: Option<f64>,
}

impl Meridian {
    pub(crate) fn of(s: &Revolution) -> Meridian {
        let (a, b) = finite_domain(&s.curve);
        let frame = Frame::from_axis(s.origin, s.axis).unwrap_or(Frame::WORLD);
        // Where the curve meets the axis its distance from it turns back through zero, a kink in
        // the meridian distance that a Newton step strays across onto the other sheet: each stretch
        // between the poles is sampled and searched on its own.
        let poles = super::revolution_poles(s);
        let samples = curve_seeds_cut(&s.curve, a, b, &poles);
        let points = samples.iter().map(|&v| s.curve.eval(v)).collect();
        let mut m = Meridian {
            frame,
            end: b,
            samples,
            points,
            at: Vec::new(),
            angles: Vec::new(),
            half: None,
        };
        m.at = m.points.iter().map(|&q| m.to_meridian(q)).collect();
        if !poles.is_empty() {
            m.half = (m.samples.iter().zip(&m.at))
                .find(|(_, q)| q.x > tol::LINEAR)
                .map(|(&v, _)| v);
        }
        m
    }

    fn to_meridian(&self, q: Point3) -> Vec2 {
        let l = self.frame.to_local(q);
        Vec2::new(l.x.hypot(l.y), l.z)
    }

    /// [`Meridian::of`], with the angle about the axis of each sample: for a surface projected
    /// onto from every sample ([`Surface::project_meridian`]), where [`Meridian::seed`] would work
    /// each out from the curve again at each projection.
    pub(crate) fn with_angles(s: &Revolution) -> Meridian {
        let mut m = Meridian::of(s);
        m.angles = m.samples.iter().map(|&v| m.angle(s, v)).collect();
        m
    }

    /// The angle about the axis of the curve's point at `v`.
    fn angle(&self, s: &Revolution, v: f64) -> f64 {
        let frame = &self.frame;
        let (q, dq) = s.curve.d1(v);
        let q = frame.to_local(q);
        // A point on the axis has no angle of its own: the meridian leaves it along its tangent,
        // which is the way the curve's points beside it lie.
        if q.x.hypot(q.y) <= tol::LINEAR {
            let dq = frame.to_local(frame.origin + dq);
            angle_of(if v < self.end { dq } else { -dq })
        } else {
            angle_of(q)
        }
    }

    /// The parameters of the curve's point at `v`, turned to the angle of `p` about the axis.
    fn seed(&self, s: &Revolution, p: Point3, v: f64) -> Vec2 {
        let ang = angle_of(self.frame.to_local(p));
        Vec2::new((ang - self.angle(s, v)).rem_euclid(TAU), v)
    }
}

/// Whether the point of `r`'s meridian at `v` lies on the same side of the axis as the one at
/// `own`, in the meridian's plane: on the same half of a meridian that crosses its axis. `None`
/// where either lies on the axis, or the two are not in one plane with it.
fn half_side(r: &Revolution, own: f64, v: f64) -> Option<bool> {
    let z = r.axis.unit()?;
    let radial = |v: f64| {
        let d = r.curve.eval(v) - r.origin;
        d - z * d.dot(z)
    };
    let (own, at) = (radial(own), radial(v));
    if own.norm() <= tol::LINEAR || at.norm() <= tol::LINEAR {
        return None;
    }
    // How far `at` stands out of the plane through the axis and `own`. Beside a pole the radial
    // part is all rounding's to turn, so the angle alone would call a planar meridian skew there.
    let out = own.cross(at).norm() / own.norm();
    (out <= 1e-9 * at.norm() || out <= 1e-3 * tol::LINEAR).then(|| own.dot(at) > 0.0)
}

/// The curve's sample parameters, each local least of the distance in the meridian plane (from the
/// axis and along it) from `p` refined by Newton's method on that distance alone. The point of a
/// surface of revolution nearest `p` lies in the half-plane through `p` and the axis, so this is
/// the whole problem; the two-parameter steps stall where the curve crosses its own meridian
/// square to it, where the surface folds back on itself and its partials are parallel.
fn meridian_seeds(s: &Revolution, m: &Meridian, p: Point3) -> Vec<f64> {
    let frame = &m.frame;
    let target = m.to_meridian(p);
    let mut seeds = m.samples.clone();
    let gaps: Vec<f64> = m.at.iter().map(|q| q.dist(target)).collect();
    let n = seeds.len();
    for k in 0..n {
        let below = |j: usize| gaps[k] <= gaps[j];
        if (k == 0 || below(k - 1)) && (k + 1 == n || below(k + 1)) {
            // Where the meridian turns back the sample can sit on a stationary point of the
            // distance with the least either side of it, so each side is started on its own.
            let (lo, v, hi) = (
                seeds[k.saturating_sub(1)],
                seeds[k],
                seeds[(k + 1).min(n - 1)],
            );
            for (start, range) in [
                (v, (lo, hi)),
                (0.5 * (lo + v), (lo, v)),
                (0.5 * (v + hi), (v, hi)),
            ] {
                seeds.push(meridian_newton(s, frame, target, start, range));
            }
        }
    }
    seeds
}

/// Newton's method on half the squared meridian distance from `target`, from `v` within `range`,
/// each step taken only where it brings the curve nearer.
fn meridian_newton(
    s: &Revolution,
    frame: &Frame,
    target: Vec2,
    mut v: f64,
    range: (f64, f64),
) -> f64 {
    let state = |v: f64| {
        let (q, d1, d2) = s.curve.d2(v);
        let (l, l1, l2) = (
            frame.to_local(q),
            frame.dir_to_local(d1),
            frame.dir_to_local(d2),
        );
        let rho = l.x.hypot(l.y);
        (rho, l, l1, l2)
    };
    let gap2 = |v: f64| {
        let (rho, l, ..) = state(v);
        (rho - target.x).powi(2) + (l.z - target.y).powi(2)
    };
    let mut g = gap2(v);
    for _ in 0..30 {
        let (rho, l, l1, l2) = state(v);
        if rho <= 1e-12 {
            break;
        }
        let r1 = (l.x * l1.x + l.y * l1.y) / rho;
        let r2 = (l1.x * l1.x + l1.y * l1.y + l.x * l2.x + l.y * l2.y) / rho - r1 * r1 / rho;
        let (dr, dh) = (rho - target.x, l.z - target.y);
        let grad = dr * r1 + dh * l1.z;
        let hess = r1 * r1 + dr * r2 + l1.z * l1.z + dh * l2.z;
        if grad == 0.0 || hess <= 0.0 {
            break;
        }
        let mut step = -grad / hess;
        let mut taken = false;
        for _ in 0..52 {
            let next = (v + step).clamp(range.0, range.1);
            let gn = gap2(next);
            // On the axis the distance from it turns back through zero, and a step clamped onto
            // a pole there would hold: the halving goes on until it stops short of it.
            if gn < g && state(next).0 > 1e-12 {
                taken = true;
                let done = (next - v).abs() <= 1e-15 * (1.0 + v.abs());
                (v, g) = (next, gn);
                if done {
                    return v;
                }
                break;
            }
            step *= 0.5;
        }
        if !taken {
            break;
        }
    }
    v
}

fn curve_seeds(c: &Curve, a: f64, b: f64) -> Vec<f64> {
    curve_seeds_cut(c, a, b, &[])
}

/// [`curve_seeds`] with the curve also cut at `more`.
fn curve_seeds_cut(c: &Curve, a: f64, b: f64, more: &[f64]) -> Vec<f64> {
    let mut cuts = vec![a];
    cuts.extend(c.breakpoints(a, b));
    cuts.extend(more.iter().copied().filter(|&t| t > a && t < b));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.push(b);
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        for i in 0..8 {
            out.push(w[0] + (w[1] - w[0]) * i as f64 / 8.0);
        }
    }
    out.push(b);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{BSpline, Circle};

    fn frame() -> Frame {
        Frame::new(Vec3::new(1.0, -2.0, 0.5), Vec3::new(0.2, 0.3, 1.0), Vec3::X).unwrap()
    }

    fn all() -> Vec<Surface> {
        let f = frame();
        let spline = BSpline::interpolate(&[
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(2.0, 1.0, 0.0),
            Vec3::new(4.0, 0.5, 0.0),
            Vec3::new(6.0, 2.0, 0.0),
        ])
        .unwrap();
        let profile = Curve::BSpline(
            BSpline::interpolate(&[
                Vec3::new(5.0, 0.0, 0.0),
                Vec3::new(6.0, 0.0, 2.0),
                Vec3::new(5.5, 0.0, 4.0),
                Vec3::new(7.0, 0.0, 6.0),
            ])
            .unwrap(),
        );
        let circle = Curve::Circle(Circle {
            frame: Frame::WORLD,
            radius: 3.0,
        });
        vec![
            Surface::Plane(Plane { frame: f }),
            Surface::Cylinder(Cylinder {
                frame: f,
                radius: 4.0,
            }),
            Surface::Cone(Cone {
                frame: f,
                radius: 4.0,
                half_angle: 0.4,
            }),
            Surface::Sphere(Sphere {
                frame: f,
                radius: 4.0,
            }),
            Surface::Torus(Torus {
                frame: f,
                major: 6.0,
                minor: 2.0,
            }),
            Surface::Extrusion(Box::new(Extrusion {
                curve: Curve::BSpline(spline),
                dir: Vec3::new(0.0, 0.6, 0.8),
            })),
            Surface::Revolution(Box::new(Revolution {
                curve: profile,
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            })),
            Surface::Ruled(Box::new(Ruled {
                a: circle.clone(),
                a_range: (0.0, TAU),
                b: circle.transformed(&Transform::translation(Vec3::new(0.0, 0.0, 5.0))),
                b_range: (0.0, TAU),
            })),
        ]
    }

    /// A bicubic height field over the unit square on 6 × 5 coefficients, as a slab's top is.
    fn height_field() -> Surface {
        let knots = |n: usize| {
            let mut k = vec![0.0; 4];
            k.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
            k.extend([1.0; 4]);
            k
        };
        let (nu, nv) = (6, 5);
        let ctrl = (0..nu)
            .flat_map(|i| (0..nv).map(move |j| (i, j)))
            .map(|(i, j)| {
                let z = 3.0 + ((i * 7 + j * 3) % 5) as f64 * 0.6;
                Vec3::new(
                    i as f64 / (nu - 1) as f64 * 8.0,
                    j as f64 / (nv - 1) as f64 * 6.0,
                    z,
                )
            })
            .collect();
        let n = NurbsSurface::new((3, 3), (knots(nu), knots(nv)), (nu, nv), ctrl, None).unwrap();
        Surface::Nurbs(Box::new(n))
    }

    /// Every kind of surface's second derivatives are the rates of its first, by central
    /// differences, whose error is of the order of the step squared times the third derivatives.
    #[test]
    fn second_derivatives_are_the_rates_of_the_first() {
        let h = 1e-5;
        for s in all().into_iter().chain([height_field()]) {
            for (u, v) in [(0.3, 0.4), (0.7, 0.2), (0.55, 0.85)] {
                let (suu, suv, svv) = s.d2(u, v);
                let (_, su_p, sv_p) = s.d1(u + h, v);
                let (_, su_m, sv_m) = s.d1(u - h, v);
                let (_, su_q, sv_q) = s.d1(u, v + h);
                let (_, su_r, _) = s.d1(u, v - h);
                let (_, _, sv_r) = s.d1(u, v - h);
                let rate = |a: Vec3, b: Vec3| (a - b) / (2.0 * h);
                let size = suu.norm().max(suv.norm()).max(svv.norm()).max(1.0);
                for (got, want) in [
                    (suu, rate(su_p, su_m)),
                    (suv, rate(sv_p, sv_m)),
                    (suv, rate(su_q, su_r)),
                    (svv, rate(sv_q, sv_r)),
                ] {
                    assert!(
                        got.dist(want) <= 1e-6 * size,
                        "{s:?} at ({u}, {v}): {got:?} against {want:?}"
                    );
                }
            }
        }
    }

    /// `project_near_with_d1` gives `project_near`'s parameters and `d1`'s derivatives there, to
    /// the last bit, from points about every kind of surface and hints near and far, on and off
    /// the periodic seams and poles.
    #[test]
    fn projection_with_derivatives_is_projection_then_derivatives() {
        let mut seed = 0x5eed_u64;
        let mut unit = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let bits = |v: Vec3| v.to_array().map(f64::to_bits);
        for s in all().into_iter().chain([height_field()]) {
            for _ in 0..60 {
                let uv = Vec2::new(unit() * 7.0 - 0.5, unit() * 1.4 - 0.2);
                let off = Vec3::new(unit() - 0.5, unit() - 0.5, unit() - 0.5) * 0.4;
                let p = s.eval(uv.x, uv.y) + off;
                let hint = uv + Vec2::new(unit() - 0.5, unit() - 0.5) * 0.3;
                let (got, su, sv) = s.project_near_with_d1(p, hint);
                let want = s.project_near(p, hint);
                let (_, wu, wv) = s.d1(want.x, want.y);
                assert_eq!(
                    (got.x.to_bits(), got.y.to_bits()),
                    (want.x.to_bits(), want.y.to_bits()),
                    "{}",
                    s.kind()
                );
                assert_eq!((bits(su), bits(sv)), (bits(wu), bits(wv)), "{}", s.kind());
                // And `project_near` places the parameters as `project_near_at` does.
                let at = s.project_near_at(p, hint).0;
                assert_eq!(
                    (at.x.to_bits(), at.y.to_bits()),
                    (want.x.to_bits(), want.y.to_bits())
                );
            }
        }
    }

    #[test]
    fn a_kind_takes_the_article_its_sound_wants() {
        // Of the kinds, only "extrusion" starts with a vowel sound.
        for s in all() {
            let article = if s.kind() == "extrusion" { "an" } else { "a" };
            assert_eq!(s.a_kind(), format!("{article} {}", s.kind()));
        }
        assert!(all().iter().any(|s| s.a_kind() == "an extrusion"));
    }

    #[test]
    fn eval_matches_d1_point_to_the_bit() {
        let bits = |v: Vec3| v.to_array().map(f64::to_bits);
        for s in all().into_iter().chain([height_field()]) {
            for &(u, v) in &[(0.0, 0.0), (0.3, 0.4), (0.7, 0.2), (1.0, 1.0)] {
                assert_eq!(bits(s.eval(u, v)), bits(s.d1(u, v).0), "{}", s.kind());
            }
        }
    }

    #[test]
    fn nurbs_extrusion_seed_matches_full_seed_scan_to_the_bit() {
        use crate::geom::NurbsCurve;
        let n = 16usize;
        let ctrl: Vec<Vec3> = (0..n)
            .map(|i| {
                let a = TAU * i as f64 / n as f64;
                Vec3::new(
                    3.0 * a.cos() + 0.6 * (3.0 * a).sin(),
                    2.5 * a.sin(),
                    0.4 * (2.0 * a).cos(),
                )
            })
            .collect();
        let mut knots = vec![0.0; 4];
        knots.extend((1..n - 3).map(|i| i as f64 / (n - 3) as f64));
        knots.extend([1.0; 4]);
        let weights: Vec<f64> = (0..n).map(|i| 1.0 + 0.2 * (i % 3) as f64).collect();
        let c = NurbsCurve::new(3, knots, ctrl, Some(weights)).unwrap();
        let dir = Vec3::new(0.2, -0.3, 1.0).unit().unwrap();
        let surf = Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::Nurbs(Box::new(c.clone())),
            dir,
        }));
        let (a, b) = finite_domain(&Curve::Nurbs(Box::new(c.clone())));
        let all_u = curve_seeds(&Curve::Nurbs(Box::new(c.clone())), a, b);
        for k in 0..400 {
            let x = k as f64 * 0.618;
            let p = match k % 3 {
                0 => surf.eval((x * 0.13).fract(), (x * 1.7).sin() * 4.0),
                1 => {
                    surf.eval((x * 0.29).fract(), (x * 0.9).cos() * 3.0)
                        + Vec3::new(x.sin(), (2.0 * x).cos(), (3.0 * x).sin()) * 1e-4
                }
                _ => Vec3::new(5.0 * x.sin(), 5.0 * (1.3 * x).cos(), 5.0 * (2.1 * x).sin()),
            };
            let got = nurbs_extrusion_seed(&c, dir, p).unwrap();
            let mut want = (f64::INFINITY, Vec2::ZERO);
            for &u in &all_u {
                let seed = Vec2::new(u, (p - c.eval(u)).dot(dir));
                let d = surf.eval(seed.x, seed.y).dist(p);
                if d < want.0 {
                    want = (d, seed);
                }
            }
            assert_eq!(
                (got.x.to_bits(), got.y.to_bits()),
                (want.1.x.to_bits(), want.1.y.to_bits()),
                "case {k}"
            );
        }
    }

    #[test]
    fn derivatives_and_normals_match_differences() {
        for s in all() {
            let (u, v) = (0.7, 0.4);
            let h = 1e-6;
            let (_, su, sv) = s.d1(u, v);
            let fu = (s.eval(u + h, v) - s.eval(u - h, v)) / (2.0 * h);
            let fv = (s.eval(u, v + h) - s.eval(u, v - h)) / (2.0 * h);
            assert!(su.dist(fu) < 1e-7, "{} su", s.kind());
            assert!(sv.dist(fv) < 1e-7, "{} sv", s.kind());
            let n = s.normal(u, v);
            assert!(
                n.dist(su.cross(sv).unit().unwrap()) < 1e-12,
                "{} normal",
                s.kind()
            );
        }
    }

    #[test]
    fn a_spline_normal_at_a_pole_is_its_limit() {
        // At the octant's pole every `u` is the point (0, 0, r), where the sphere's normal is +z.
        let s = crate::geom::octant(2.0);
        for u in [0.0, 0.3, 0.5, 1.0] {
            let n = s.normal(u, 1.0);
            assert!(n.dist(Vec3::Z) < 1e-14, "u {u}: {n:?}");
        }
    }

    #[test]
    fn projection_beside_a_revolutions_pole_lands_on_the_point() {
        // The meridian starts on the axis, so the seed nearest a point a hair round from it is
        // the pole, where every `u` is one point and the partial along `u` vanishes.
        let mut pts: Vec<Vec3> = (0..4)
            .map(|i| Vec3::new(i as f64, 0.0, 0.125 * (i * i) as f64))
            .collect();
        for _ in 0..2 {
            let meridian = BSpline::interpolate(&pts).unwrap();
            pts.reverse();
            let (a, b) = meridian.domain();
            let s = Surface::Revolution(Box::new(Revolution {
                curve: Curve::BSpline(meridian),
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            }));
            let near_pole = if s.eval(0.0, a).norm() < 1e-12 {
                a + 1e-3 * (b - a)
            } else {
                b - 1e-3 * (b - a)
            };
            for u in [0.0, 1.0, 2.5, 4.0, 5.9] {
                let p = s.eval(u, near_pole);
                let uv = s.project(p);
                assert!(s.eval(uv.x, uv.y).dist(p) < 1e-9, "at {u}: {uv:?}");
            }
        }
    }

    /// [`Surface::project`] onto a surface of revolution as it was before
    /// [`Surface::project_meridian`]: the meridian read again, each seed turned from the curve, and
    /// every seed placed on the surface to pick the nearest.
    fn project_reading_every_sample(s: &Surface, p: Point3) -> Vec2 {
        let Surface::Revolution(r) = s else {
            panic!("not a surface of revolution");
        };
        let m = Meridian::of(r);
        let seeds = meridian_seeds(r, &m, p);
        s.refine_projection(p, seeds.into_iter().map(|v| m.seed(r, p, v)))
    }

    // A meridian read once gives each projection, global or near a hint, the parameters reading it
    // again for each gave, to the bit: on a long wavy spline, one that starts on the axis and one
    // off every meridian plane, from points on, beside and far from the surface and on its axis.
    #[test]
    fn projection_from_stored_samples_is_projection_from_the_curve() {
        let wavy: Vec<Vec3> = (0..60)
            .map(|i| {
                let t = i as f64 / 59.0;
                Vec3::new(
                    3.0 + 0.8 * (9.0 * t).sin(),
                    0.0,
                    10.0 * t + 0.3 * (23.0 * t).cos(),
                )
            })
            .collect();
        let from_axis: Vec<Vec3> = (0..4)
            .map(|i| Vec3::new(i as f64, 0.0, 0.125 * (i * i) as f64))
            .collect();
        let skew: Vec<Vec3> = (0..9)
            .map(|i| {
                let a = 0.7 * i as f64;
                Vec3::new(2.0 + a.cos(), 1.5 * a.sin(), a)
            })
            .collect();
        let bits = |uv: Vec2| (uv.x.to_bits(), uv.y.to_bits());
        for pts in [wavy, from_axis, skew] {
            let s = Surface::Revolution(Box::new(Revolution {
                curve: Curve::BSpline(BSpline::interpolate(&pts).unwrap()),
                origin: Vec3::new(0.5, -0.25, 0.0),
                axis: Vec3::new(0.1, 0.0, 1.0).unit().unwrap(),
            }));
            let Surface::Revolution(r) = &s else {
                unreachable!()
            };
            let m = Meridian::with_angles(r);
            let (a, b) = r.curve.domain();
            let mut points: Vec<(Point3, Vec2)> = (-2..=12)
                .map(|k| (r.origin + r.axis * k as f64, Vec2::new(0.0, a)))
                .collect();
            for i in 0..24 {
                for j in 0..=20 {
                    let (u, v) = (
                        TAU * (i as f64 + 0.37) / 24.0,
                        a + (b - a) * j as f64 / 20.0,
                    );
                    for off in [0.0, 1e-7, 0.3, 4.0] {
                        let p = s.eval(u, v) + Vec3::new(0.3, -0.5, 0.8) * off;
                        points.push((p, Vec2::new(u + 0.05, v)));
                    }
                }
            }
            for (p, hint) in points {
                let old = project_reading_every_sample(&s, p);
                assert_eq!(bits(s.project_meridian(&m, p)), bits(old), "{p:?}");
                assert_eq!(bits(s.project(p)), bits(old), "{p:?}");
                assert_eq!(
                    bits(s.project_near_by(p, hint, |q| s.project_meridian(&m, q))),
                    bits(s.project_near_by(p, hint, |q| project_reading_every_sample(&s, q))),
                    "{p:?} from {hint:?}"
                );
            }
        }
    }

    // Three meridians: a spline that wanders, a circle out of every meridian plane, whose image
    // there runs out and turns back on itself, and a line that starts on the axis.
    #[test]
    fn projection_from_a_meridian_read_once_is_projection() {
        let wander = Curve::BSpline(
            BSpline::interpolate(&[
                Vec3::new(5.0, 0.0, 0.0),
                Vec3::new(6.0, 0.5, 2.0),
                Vec3::new(5.5, -0.5, 4.0),
                Vec3::new(7.0, 0.0, 6.0),
                Vec3::new(6.0, 1.0, 7.0),
            ])
            .unwrap(),
        );
        let askew = Curve::Circle(Circle {
            frame: Frame::new(Vec3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
            radius: 0.5,
        });
        let spoke = Curve::BSpline(
            BSpline::interpolate(&[
                Vec3::ZERO,
                Vec3::new(1.0, 0.0, 0.125),
                Vec3::new(2.0, 0.0, 0.5),
                Vec3::new(3.0, 0.0, 1.125),
            ])
            .unwrap(),
        );
        for (curve, span) in [(wander, 8.0), (askew, 6.0), (spoke, 4.0)] {
            let r = Revolution {
                curve,
                origin: Vec3::ZERO,
                axis: Vec3::Z,
            };
            let m = Meridian::of(&r);
            let (a, b) = finite_domain(&r.curve);
            let s = Surface::Revolution(Box::new(r));
            for k in 0..3000 {
                let x = k as f64 * 0.618;
                // Points on the surface, a hair off it, and anywhere about it.
                let p = match k % 3 {
                    0 => s.eval(x, a + (b - a) * (x * 0.37).sin().abs()),
                    1 => {
                        let (u, v) = (x, a + (b - a) * (x * 0.37).sin().abs());
                        s.eval(u, v) + s.normal(u, v) * (1e-4 * (x * 1.7).sin())
                    }
                    _ => Vec3::new(
                        span * (x * 1.3).sin(),
                        span * (x * 0.7).cos(),
                        span * (x * 2.1).sin(),
                    ),
                };
                assert_eq!(s.project(p), s.project_on(&m, p), "{k}");
            }
        }
    }

    #[test]
    fn projection_inverts_evaluation() {
        for s in all() {
            for &(u, v) in &[(0.7, 0.4), (2.5, 0.9), (5.9, 0.1)] {
                let (u, v) = match s {
                    Surface::Ruled(_) => (u / 6.0, v),
                    Surface::Extrusion(_) | Surface::Revolution(_) => (u, v * 4.0),
                    _ => (u, v),
                };
                let p = s.eval(u, v);
                let uv = s.project_near(p, Vec2::new(u, v));
                assert!(
                    s.eval(uv.x, uv.y).dist(p) < 1e-9,
                    "{} at {u},{v}: {uv:?}",
                    s.kind()
                );
                assert!(
                    (uv.x - u).abs() < 1e-7 && (uv.y - v).abs() < 1e-7,
                    "{}",
                    s.kind()
                );
            }
        }
    }

    /// A tilted cone, and a tilted spindle torus whose tube is wider than its reach from the axis,
    /// with points in a box round each, below the cone's apex and inside the torus's spindle too.
    fn far_sheets() -> Vec<(Surface, Vec<Point3>)> {
        let f = frame();
        let cone = Surface::Cone(Cone {
            frame: f,
            radius: 2.0,
            half_angle: 0.4,
        });
        let spindle = Surface::Torus(Torus {
            frame: f,
            major: 2.0,
            minor: 3.0,
        });
        let grid = |half: f64, below: f64| -> Vec<Point3> {
            let mut pts = Vec::new();
            for i in 0..9 {
                for j in 0..9 {
                    for k in 0..9 {
                        let at = |n: usize, lo: f64, hi: f64| lo + (hi - lo) * n as f64 / 8.0;
                        let l = Vec3::new(
                            at(i, -half, half) + 0.013,
                            at(j, -half, half) - 0.007,
                            at(k, below, half),
                        );
                        pts.push(f.to_world(l));
                    }
                }
            }
            pts
        };
        vec![(cone, grid(12.0, -16.0)), (spindle, grid(7.0, -7.0))]
    }

    /// The distance from a point at `rho` from the axis and `z` along it to a cone or a torus, in
    /// the meridian plane through the point: two lines through the cone's apex, two circles of the
    /// torus's tube, one each side of the axis, the nearer of the two the nearest point's.
    fn meridian_gap(s: &Surface, rho: f64, z: f64) -> f64 {
        match s {
            Surface::Cone(c) => {
                let (sa, ca) = c.half_angle.sin_cos();
                let near = ((rho - c.radius) * ca - z * sa).abs();
                let far = ((rho + c.radius) * ca + z * sa).abs();
                near.min(far)
            }
            Surface::Torus(t) => {
                let near = ((rho - t.major).hypot(z) - t.minor).abs();
                let far = ((rho + t.major).hypot(z) - t.minor).abs();
                near.min(far)
            }
            _ => unreachable!("cones and tori"),
        }
    }

    fn frame_of(s: &Surface) -> Frame {
        match s {
            Surface::Cone(c) => c.frame,
            Surface::Torus(t) => t.frame,
            _ => unreachable!("cones and tori"),
        }
    }

    #[test]
    fn a_point_projects_onto_the_far_sheet_of_a_cone_or_a_spindle_torus_where_that_is_nearer() {
        for (s, pts) in far_sheets() {
            let f = frame_of(&s);
            for p in pts {
                let l = f.to_local(p);
                let want = meridian_gap(&s, l.x.hypot(l.y), l.z);
                let uv = s.project(p);
                let got = s.eval(uv.x, uv.y).dist(p);
                assert!(
                    (got - want).abs() <= 1e-9,
                    "{} at {l:?}: {got} vs {want}",
                    s.kind()
                );
            }
        }
        // The cone and point of the report: the nearest point is on the other nappe, past the apex.
        let cone = Surface::Cone(Cone {
            frame: Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            radius: 2.0,
            half_angle: 0.4,
        });
        let p = Vec3::new(3.0, 0.0, -10.0);
        let uv = cone.project(p);
        assert!((cone.eval(uv.x, uv.y).dist(p) - meridian_gap(&cone, 3.0, -10.0)).abs() < 1e-12);
        assert!((uv.x - std::f64::consts::PI).abs() < 1e-12);
    }

    #[test]
    fn a_point_of_a_face_past_a_spindle_torus_axis_continues_at_itself() {
        // A face can lie wholly on the part of a spindle torus's tube circles past its axis, as a
        // lemon-shaped face does. A point of such a face stands half a turn from its own `u`, on
        // the other tube circle of its meridian plane, so its own half plane's foot is off the
        // surface. Continued from a hint on that sheet, it must come back at itself. Each `uv`
        // here is past the axis: major + minor·cos v < 0.
        let spindle = Surface::Torus(Torus {
            frame: frame(),
            major: 2.0,
            minor: 5.0,
        });
        for uv in [
            Vec2::new(0.7, 2.5),
            Vec2::new(5.2, 3.6),
            Vec2::new(3.0, 2.0),
        ] {
            assert!(!spindle.on_near_sheet(uv), "{uv:?}");
            let p = spindle.eval(uv.x, uv.y);
            let got = spindle.project_near(p, Vec2::new(uv.x + 1e-3, uv.y - 1e-3));
            let off = spindle.eval(got.x, got.y).dist(p);
            assert!(off <= 1e-9, "{uv:?}: {got:?} is {off} off");
            assert!((got - uv).norm() <= 1e-9, "{uv:?}: {got:?}");
        }
    }

    /// `x` moved `k` representable numbers up, or down where `k` is negative.
    fn ulps(x: f64, k: i32) -> f64 {
        (0..k.abs()).fold(x, |y, _| if k > 0 { y.next_up() } else { y.next_down() })
    }

    /// Cones on frames near and far from the origin, of radius 4, 0.1, none and −2 at `v = 0`,
    /// and half angles wide and narrow, opening along their axis and against it.
    fn cones() -> Vec<Cone> {
        let far = Frame::new(
            Vec3::new(310.0, -1270.0, 45.5),
            Vec3::new(-0.6, 0.3, 0.2),
            Vec3::Y,
        )
        .unwrap();
        let mut out = Vec::new();
        for f in [frame(), far] {
            for radius in [4.0, 0.1, 0.0, -2.0] {
                for half_angle in [0.4, -0.4, 0.011, 1.2, -1.2] {
                    out.push(Cone {
                        frame: f,
                        radius,
                        half_angle,
                    });
                }
            }
        }
        out
    }

    /// The closed-form unit normal of the nappe of `c` where its radius `R + v·sin a` is positive,
    /// `cos a·e(u) − sin a·z`, and the step in `v` that leads onto that nappe from the apex.
    fn own_nappe(c: &Cone, u: f64) -> (Vec3, f64) {
        let (sa, ca) = c.half_angle.sin_cos();
        let e = c.frame.x * u.cos() + c.frame.y * u.sin();
        (e * ca - c.frame.z * sa, sa.signum())
    }

    #[test]
    fn a_cones_normal_at_its_apex_is_the_limit_from_its_own_nappe() {
        // The apex `v = −R / sin a`, and every parameter within a few ulps of it, whose radius is
        // zero to rounding: each reads the own nappe's closed-form normal. It is the natural
        // normal's limit from that side, the unit `∂u × ∂v` a step onto the nappe.
        let mut worst: f64 = 0.0;
        for c in cones() {
            let s = Surface::Cone(c.clone());
            let apex = -c.radius / c.half_angle.sin();
            for u in [0.0, 0.7, 2.5, 4.4] {
                let (n, onto) = own_nappe(&c, u);
                for k in -8..=8 {
                    let v = ulps(apex, k);
                    let got = s.normal(u, v);
                    worst = worst.max(got.dist(n));
                    assert!(
                        got.dist(n) <= 1e-15,
                        "{c:?} at {k} ulps: {got:?}, not {n:?}"
                    );
                }
                let (_, su, sv) = s.d1(u, apex + onto * 1e-6);
                let limit = su.cross(sv).unit().unwrap();
                assert!(s.normal(u, apex).dist(limit) <= 1e-15, "{c:?} at u {u}");
            }
        }
        assert!(worst <= 1e-15, "{worst:e}");
    }

    #[test]
    fn a_cones_normal_near_its_apex_is_the_natural_normal_of_the_side_it_is_on() {
        // On the own nappe the closed-form normal, which `∂u × ∂v` points along; past the apex,
        // where only a projection or a curve through the apex lands, the natural normal turns
        // over with the radius, and the normal turns with it however near the apex the point is
        // beyond rounding: from a radius of 1e-12 of the figures the point is placed from on.
        for c in cones() {
            let s = Surface::Cone(c.clone());
            let sa = c.half_angle.sin();
            let apex = -c.radius / sa;
            let size = c.frame.origin.norm() + c.radius.abs() + apex.abs();
            for u in [0.3, 3.9] {
                let (n, onto) = own_nappe(&c, u);
                for r in [1e-12, 1e-9, 1e-6, 1e-3, 1.0, 10.0] {
                    for (side, want) in [(1.0, n), (-1.0, -n)] {
                        let d = r * size / sa.abs();
                        let v = apex + onto * side * d;
                        let got = s.normal(u, v);
                        assert!(got.dist(want) <= 1e-15, "{c:?} {side} {d}: {got:?}");
                        let (_, su, sv) = s.d1(u, v);
                        let natural = su.cross(sv).unit().unwrap();
                        assert!(got.dist(natural) <= 1e-9, "{c:?} {side} {d}: {natural:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_spindle_torus_normal_at_its_poles_is_the_limit_from_its_outer_sheet() {
        // The tube crosses the axis where `major + minor·cos v = 0`, at `v = ±acos(−major/minor)`.
        // There, and within a few ulps, the normal is the outer sheet's closed form `cos v·e(u) +
        // sin v·z`, the natural normal's limit from that sheet; a step past the axis onto the
        // inner sheet turns it over with the natural normal.
        let far = Frame::new(
            Vec3::new(-830.0, 95.0, 2210.0),
            Vec3::new(0.1, -0.9, 0.3),
            Vec3::X,
        )
        .unwrap();
        for f in [frame(), far] {
            for (major, minor) in [(2.0, 5.0), (1.1, 1.3), (0.3, 1.7)] {
                let s = Surface::Torus(Torus {
                    frame: f,
                    major,
                    minor,
                });
                let pole = (-major / minor).acos();
                for u in [0.0f64, 1.3, 4.1] {
                    let e = f.x * u.cos() + f.y * u.sin();
                    for (at, outer) in [(pole, -1.0), (-pole, 1.0)] {
                        let n = |v: f64| e * v.cos() + f.z * v.sin();
                        for k in -8..=8 {
                            let v = ulps(at, k);
                            let got = s.normal(u, v);
                            assert!(got.dist(n(v)) <= 1e-15, "{major} {minor} {at} {k}: {got:?}");
                        }
                        for d in [1e-9, 1e-6, 1e-3] {
                            let (_, su, sv) = s.d1(u, at + outer * d);
                            let limit = su.cross(sv).unit().unwrap();
                            assert!(s.normal(u, at).dist(limit) <= 2.0 * d, "{at} {d}");
                            let v = at - outer * d;
                            let (_, su, sv) = s.d1(u, v);
                            let natural = su.cross(sv).unit().unwrap();
                            assert!(s.normal(u, v).dist(-n(v)) <= 1e-15, "{at} {d}");
                            assert!(s.normal(u, v).dist(natural) <= 1e-9, "{at} {d}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_pole_inside_a_meridian_reads_the_normal_from_the_faces_side() {
        // A whole ellipse about its minor axis's line, the spheroid's meridian: the point at `t`
        // stands a·cos t out from the axis and c·sin t up it, so it crosses the axis at t = ±π/2,
        // inside its domain. ∂u × ∂v = a·cos t·(a·sin t·z + c·cos t·e(u)), which tends to +z at
        // π/2 from below and −z from above; at −π/2, where sin t = −1, the same: +z from below
        // and −z from above.
        for (k, (a, c)) in [(3.0, 2.0), (1.5, 1.2), (2.0, 3.0)].into_iter().enumerate() {
            let f = Frame::from_axis(
                Vec3::new(1.0, -2.0, 0.5) * (0.61 * k as f64),
                Vec3::new(0.1 * k as f64, 0.2, 1.0).unit().unwrap(),
            )
            .unwrap();
            let meridian = Curve::Ellipse(crate::geom::Ellipse {
                frame: Frame::new(f.origin, f.y, f.x).unwrap(),
                major: a,
                minor: c,
            });
            let s = Surface::Revolution(Box::new(Revolution {
                curve: meridian,
                origin: f.origin,
                axis: f.z,
            }));
            let half = std::f64::consts::FRAC_PI_2;
            for u in [0.0, 0.8, 3.3] {
                for (pole, below, above) in [(half, f.z, -f.z), (-half, f.z, -f.z)] {
                    for k in -2..=2 {
                        let v = ulps(pole, k);
                        let from_below = s.normal_from(u, v, Vec2::new(u, pole - 1.0));
                        let from_above = s.normal_from(u, v, Vec2::new(u, pole + 1.0));
                        assert!(
                            from_below.dist(below) <= 1e-15,
                            "{k} {pole}: {from_below:?}"
                        );
                        assert!(
                            from_above.dist(above) <= 1e-15,
                            "{k} {pole}: {from_above:?}"
                        );
                        // Without a face, from rising `v`.
                        assert!(s.normal(u, v).dist(above) <= 1e-15, "{k} {pole}");
                    }
                    // And the natural normal a step off the pole agrees.
                    let (_, su, sv) = s.d1(u, pole - 1e-6);
                    assert!(su.cross(sv).unit().unwrap().dist(below) <= 1e-5);
                }
            }
        }
        // A spindle torus's inner sheet and a cone's far nappe, read for faces on them.
        let spindle = Surface::Torus(Torus {
            frame: frame(),
            major: 2.0,
            minor: 5.0,
        });
        let pole = (-0.4f64).acos();
        let m = |u: f64, v: f64| {
            let f = frame();
            (f.x * u.cos() + f.y * u.sin()) * v.cos() + f.z * v.sin()
        };
        assert!(
            spindle
                .normal_from(0.7, pole, Vec2::new(0.7, PI))
                .dist(-m(0.7, pole))
                <= 1e-15
        );
        assert!(
            spindle
                .normal_from(0.7, pole, Vec2::new(0.7, 0.0))
                .dist(m(0.7, pole))
                <= 1e-15
        );
        let c = Cone {
            frame: frame(),
            radius: 4.0,
            half_angle: 0.4,
        };
        let apex = -4.0 / 0.4f64.sin();
        let (n, _) = own_nappe(&c, 1.1);
        let cone = Surface::Cone(c);
        assert!(
            cone.normal_from(1.1, apex, Vec2::new(1.1, apex - 1.0))
                .dist(-n)
                <= 1e-15
        );
        assert!(
            cone.normal_from(1.1, apex, Vec2::new(1.1, apex + 1.0))
                .dist(n)
                <= 1e-15
        );
    }

    #[test]
    fn a_revolutions_normal_beside_a_pole_at_its_meridians_end_is_the_limit_from_inside() {
        // A meridian that starts off the axis and ends on it, turned about an axis away from the
        // origin. Within rounding of the end the point is the pole, where `∂u` vanishes; the
        // normal is the limit of `(z × ∂v) × ∂v` from inside the meridian's domain, the unit
        // `∂u × ∂v` a step in from the end, and not the one past the end, where the meridian runs
        // on across the axis.
        let axis = Vec3::new(0.1, 0.2, 1.0).unit().unwrap();
        let f = Frame::from_axis(Vec3::new(1.2, -2.4, 0.6), axis).unwrap();
        let meridian = BSpline::interpolate(&[
            f.origin + f.x * 2.0,
            f.origin + f.x * 1.8 + f.z * 1.5,
            f.origin + f.x + f.z * 2.6,
            f.origin + f.z * 3.2,
        ])
        .unwrap();
        for reversed in [false, true] {
            let mut pts = meridian.clone();
            if reversed {
                pts = BSpline::interpolate(&[
                    f.origin + f.z * 3.2,
                    f.origin + f.x + f.z * 2.6,
                    f.origin + f.x * 1.8 + f.z * 1.5,
                    f.origin + f.x * 2.0,
                ])
                .unwrap();
            }
            let (lo, hi) = pts.domain();
            let s = Surface::Revolution(Box::new(Revolution {
                curve: Curve::BSpline(pts),
                origin: f.origin,
                axis,
            }));
            let (pole, inward) = if reversed { (lo, 1.0) } else { (hi, -1.0) };
            for u in [0.0, 0.3, 2.0, 5.5] {
                let (_, su, sv) = s.d1(u, pole + inward * 1e-6 * (hi - lo));
                let inside = su.cross(sv).unit().unwrap();
                let (_, _, sv) = s.d1(u, pole);
                let limit = axis.cross(sv).cross(sv).unit().unwrap() * inward;
                assert!(limit.dot(inside) > 1.0 - 1e-9, "{reversed} u {u}");
                for d in [0.0, 1e-15, 1e-14, 1e-13] {
                    let v = pole + inward * d;
                    let got = s.normal(u, v);
                    assert!(
                        got.dist(limit) <= 1e-12,
                        "{reversed} u {u} {d}: {got:?} against {limit:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn a_cone_faces_normal_at_its_apex_faces_its_own_way() {
        // A face's apex is placed from rounded figures and lands up to a hundred ulps either side
        // of `−R / sin a`, most often past it on these frames: read there, the normal is still the
        // one along the generator into the face, the own nappe's closed form.
        let mut checked = 0;
        for (k, z) in [
            Vec3::Z,
            Vec3::new(0.3, 0.1, 0.9),
            Vec3::new(0.866, 0.0, 0.5),
            Vec3::new(0.2, -0.7, 0.3),
        ]
        .into_iter()
        .enumerate()
        {
            for (j, (bottom, top, height)) in [(2.0, 0.0, 5.0), (3.3, 0.0, 1.1), (0.0, 0.1, 9.0)]
                .into_iter()
                .enumerate()
            {
                let at = Vec3::new(1.0, -2.0, 0.5) * (0.37 * (3 * k + j) as f64);
                let f = Frame::from_axis(at, z.unit().unwrap()).unwrap();
                let b = crate::primitive::cone(&f, bottom, top, height, "c").unwrap();
                for g in b.face_ids() {
                    let Surface::Cone(c) = &b.face(g).surface else {
                        continue;
                    };
                    let s = &b.face(g).surface;
                    for &lp in &b.face(g).loops {
                        for &co in &b.lp(lp).coedges {
                            let e = b.edge(b.coedge(co).edge);
                            if !e.is_degenerate() {
                                continue;
                            }
                            for uv in b.coedge_uvs(co, &[e.range.0, e.range.1]) {
                                let (n, _) = own_nappe(c, uv.x);
                                let got = s.normal(uv.x, uv.y);
                                assert!(got.dist(n) <= 1e-15, "{k} {j}: {got:?}, not {n:?}");
                                checked += 1;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(checked, 24);
    }
}
