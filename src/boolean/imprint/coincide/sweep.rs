//! Sweeps compared through their profiles: a face of a surface of revolution on a surface of
//! revolution about the same axis, and a face of an extrusion on a surface swept along the same
//! direction. Every point of such a face is its profile's point turned or moved, and the mate
//! is the same about the axis or along the direction, so the face lies within `d` of the mate
//! where its profile lies within `d` of the mate's, less what the axes or directions differ by.

use super::{Affine, Outline, bound::Bound, form::Form, form::curve_form, get, same_curve, tol_of};
use crate::{
    geom::{Bezier, Curve, Extrusion, Revolution, Surface},
    math::{Point3, Transform, Vec2, Vec3},
    tol,
};

/// How many Bézier pieces of a profile [`bounded`] looks at before it gives up.
const CAP: usize = 1 << 10;

/// The rounded steps a rotation or a projection of a control point counts as.
const MOVE: usize = 4;

fn point(h: &[f64; 4]) -> Point3 {
    Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// Whether the face, whose outline is `outline` and window `window`, lies on `b` by its profile.
pub(super) fn swept(a: &Surface, outline: &Outline, window: (Vec2, Vec2), b: &Surface) -> bool {
    // The face's own range of each parameter, within the window: the bands guarding curved
    // trims may reach past the surface's domain, where the face has no points.
    let range = |i: usize| {
        let (w0, w1) = (get(window.0, i), get(window.1, i));
        (get(outline.lo, i).max(w0), get(outline.hi, i).min(w1))
    };
    match a {
        Surface::Revolution(r) => revolved(r, range(1), range(1), b),
        Surface::Extrusion(e) => extruded(e, range(0), range(0), range(1), b),
        _ => false,
    }
}

/// The distance of `a` from the line through `o` along the unit `z`.
fn off_line(a: Point3, o: Point3, z: Vec3) -> f64 {
    let d = a - o;
    (d - z * d.dot(z)).norm()
}

/// A face of `ra` over `range` of its profile's parameter, `face` the face's own part of it,
/// on `b`.
fn revolved(ra: &Revolution, range: (f64, f64), face: (f64, f64), b: &Surface) -> bool {
    let Some(za) = ra.axis.unit() else {
        return false;
    };
    let Some(prof) = curve_form(&ra.curve, range.0, range.1) else {
        return false;
    };
    let (d0, d1) = prof.domain();
    let range = (range.0.max(d0), range.1.min(d1));
    let Some((pieces, steps)) = prof.pieces(range.0, range.1) else {
        return false;
    };
    let reach = pieces
        .iter()
        .flat_map(|p| p.2.iter())
        .map(|h| point(h).dist(ra.origin))
        .fold(0.0, f64::max);
    // The mate's axis: about it the mate is the same turned through any angle.
    let (ob, zb) = match b {
        Surface::Revolution(r) => match r.axis.unit() {
            Some(z) => (r.origin, z),
            None => return false,
        },
        Surface::Cylinder(c) => (c.frame.origin, c.frame.z),
        Surface::Cone(c) => (c.frame.origin, c.frame.z),
        Surface::Torus(t) => (t.frame.origin, t.frame.z),
        Surface::Sphere(s) => (s.frame.origin, za),
        Surface::Plane(p) => (ra.origin, p.frame.z),
        _ => return false,
    };
    // The face's point turned by θ about its own axis and about the mate's lie apart by at most
    // (|sin θ| + 2(1 − cos θ))·|za − zb| ≤ 4.25·|za − zb| times its reach from the face's
    // origin, and twice the origin's distance from the mate's axis.
    let aligned = if zb.dot(za) < 0.0 { -zb } else { zb };
    let eps = f64::EPSILON;
    let e_axis = 4.25 * (za - aligned).norm() * reach
        + 2.0 * off_line(ra.origin, ob, zb)
        + 16.0 * eps * (reach + ra.origin.max_abs() + ob.max_abs());
    let limit = tol::LINEAR - e_axis;
    if limit.is_nan() || limit <= 0.0 {
        return false;
    }
    match b {
        Surface::Revolution(rb) => {
            // The mate's profile turned about its own axis into the face's half plane.
            let (Some(ea), Some(eb)) = (ra.meridian_radial(), rb.meridian_radial()) else {
                return false;
            };
            let Some(ea) = (ea - zb * ea.dot(zb)).unit() else {
                return false;
            };
            let angle = eb.cross(ea).dot(zb).atan2(eb.dot(ea));
            let cb = rb
                .curve
                .transformed(&Transform::rotation(rb.origin, zb, angle));
            let foot = |p: Point3| {
                let (t0, t1) = cb.domain();
                let t = cb.project(p, t0, t1);
                (cb.eval(t).dist(p) <= tol_of(p)).then_some(t)
            };
            match &cb {
                Curve::Line(l) => {
                    let line = Bound::Line {
                        point: l.origin,
                        dir: l.dir,
                    };
                    bounded(&pieces, steps, &line, limit)
                }
                Curve::Circle(c) => {
                    let circle = Bound::Circle {
                        centre: c.frame.origin,
                        normal: c.frame.z,
                        radius: c.radius,
                    };
                    bounded(&pieces, steps, &circle, limit)
                }
                _ => fitted(
                    &ra.curve,
                    &prof,
                    (range, face),
                    |lo, hi| curve_form(&cb, lo, hi).map(|f| f.mapped(|h| h, MOVE)),
                    (foot, cb.period()),
                    limit,
                ),
            }
        }
        Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_)
        | Surface::Plane(_) => bounded(&pieces, steps, &Bound::of(b), limit),
        _ => false,
    }
}

/// A face of `ea` over `range` of its curve's parameter, `face` the face's own part of it, and
/// `along` of the extrusion's, on `b`.
fn extruded(
    ea: &Extrusion,
    range: (f64, f64),
    face: (f64, f64),
    along: (f64, f64),
    b: &Surface,
) -> bool {
    let Some(da) = ea.dir.unit() else {
        return false;
    };
    let Some(prof) = curve_form(&ea.curve, range.0, range.1) else {
        return false;
    };
    let (d0, d1) = prof.domain();
    let range = (range.0.max(d0), range.1.min(d1));
    // The face's point `c(u) + v·da` lies within `|v|·|da − db|` of `c(u) + v·db`.
    let far = along.0.abs().max(along.1.abs());
    let eps = f64::EPSILON;
    let aligned = |z: Vec3| if z.dot(da) < 0.0 { -z } else { z };
    match b {
        Surface::Extrusion(eb) => {
            let Some(db) = eb.dir.unit().map(aligned) else {
                return false;
            };
            let limit = tol::LINEAR - far * (da - db).norm() - 16.0 * eps * far;
            if limit.is_nan() || limit <= 0.0 {
                return false;
            }
            // Both curves moved along the mate's direction onto the plane across it through the
            // origin: the face's point lies within the distance between them of the mate.
            let flat_h = move |h: [f64; 4]| {
                let x = Vec3::new(h[0], h[1], h[2]);
                let p = x - db * x.dot(db);
                [p.x, p.y, p.z, h[3]]
            };
            let flat = move |p: Point3| p - db * p.dot(db);
            let a_flat = prof.mapped(flat_h, MOVE);
            let Some((pieces, steps)) = a_flat.pieces(range.0, range.1) else {
                return false;
            };
            match &eb.curve {
                Curve::Line(l) => {
                    let Some(dir) = flat(l.dir).unit() else {
                        return false;
                    };
                    let line = Bound::Line {
                        point: flat(l.origin),
                        dir,
                    };
                    bounded(&pieces, steps, &line, limit)
                }
                Curve::Circle(c) if c.frame.z.cross(db).norm() <= 1e-9 => {
                    // Moved across, the circle is an ellipse with axes r and r·|z·db|.
                    let r = c.radius;
                    let limit = limit - r * (1.0 - c.frame.z.dot(db).abs()) - 8.0 * eps * r;
                    let circle = Bound::Circle {
                        centre: flat(c.frame.origin),
                        normal: db,
                        radius: r,
                    };
                    bounded(&pieces, steps, &circle, limit)
                }
                curve => fitted(
                    &ea.curve,
                    &a_flat,
                    (range, face),
                    |lo, hi| curve_form(curve, lo, hi).map(|f| f.mapped(flat_h, MOVE)),
                    (
                        |p| b.point_within(p, tol_of(p)).map(|uv| uv.x),
                        curve.period(),
                    ),
                    limit,
                ),
            }
        }
        Surface::Cylinder(c) => {
            let zb = aligned(c.frame.z);
            let limit = tol::LINEAR - far * (da - zb).norm() - 16.0 * eps * far;
            let Some((pieces, steps)) = prof.pieces(range.0, range.1) else {
                return false;
            };
            limit > 0.0 && bounded(&pieces, steps, &Bound::of(b), limit)
        }
        Surface::Plane(p) => {
            let limit = tol::LINEAR - far * da.dot(p.frame.z).abs() - 16.0 * eps * far;
            let Some((pieces, steps)) = prof.pieces(range.0, range.1) else {
                return false;
            };
            limit > 0.0 && bounded(&pieces, steps, &Bound::of(b), limit)
        }
        _ => false,
    }
}

/// Whether a profile's form `prof` lies within `limit` of a curve whose form over a range of
/// its parameter `b_form` gives, both one spline written perhaps with other knots and
/// parameters ([`same_curve`]): its map fitted to the feet on that curve, which `foot` finds, of
/// points of `ca`, the face's own profile, over `face`, the face's part of `range`; `period` is
/// that curve's, where it is closed.
fn fitted(
    ca: &Curve,
    prof: &Form,
    (range, face): ((f64, f64), (f64, f64)),
    b_form: impl Fn(f64, f64) -> Option<Form>,
    (foot, period): (impl Fn(Point3) -> Option<f64>, Option<f64>),
    limit: f64,
) -> bool {
    let pairs: Vec<(f64, f64)> = (0..=4)
        .filter_map(|k| {
            let t = face.0 + (face.1 - face.0) * k as f64 / 4.0;
            Some((t, foot(ca.eval(t))?))
        })
        .collect();
    let Some(map) = Affine::fit(&pairs, period, prof.arc.is_some()) else {
        return false;
    };
    same_curve(prof, range, face, b_form, map, limit)
}

/// Whether every piece lies within `limit` by `bound`, each halved until it does, within
/// [`CAP`] pieces.
fn bounded(pieces: &[(f64, f64, Vec<[f64; 4]>)], steps: usize, bound: &Bound, limit: f64) -> bool {
    let mut stack: Vec<(Bezier, usize)> = pieces
        .iter()
        .map(|(lo, hi, net)| {
            let bz = Bezier::from_net(
                Vec2::new(*lo, 0.0),
                Vec2::new(*hi, 1.0),
                net.len(),
                1,
                net.clone(),
            );
            (bz, steps)
        })
        .collect();
    let mut looked = 0;
    while let Some((bz, depth)) = stack.pop() {
        looked += 1;
        if looked > CAP {
            return false;
        }
        if bound.holds(&bz, depth, limit) {
            continue;
        }
        if depth > steps + 40 {
            return false;
        }
        let [x, y] = bz.halves(true);
        stack.push((x, depth + 1));
        stack.push((y, depth + 1));
    }
    true
}
