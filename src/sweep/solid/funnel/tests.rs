//! The funnel against closed forms. On a torus or a sphere the rate at a point is
//! `A cos v + B sin v`, with `A` and `B` the parts along the radial and the axis of the velocity
//! of the point the normal line through it passes on the core circle or at the center, so the
//! grazing points of each meridian are `v = atan2(−A, B)` and the opposite one; on a cylinder it
//! is affine in `v`. Each test asks both ways: every closed-form grazing point lies in a box the
//! search keeps, and the zero of each kept box, found by halving along its monotone parameter,
//! lies on the closed-form curve.

use super::*;
use crate::geom::NurbsSurface;
use crate::math::Frame;
use crate::sweep::Helix;
use crate::sweep::solid::motion::Motion;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn turn(origin: Point3, axis: Vec3, from: f64, to: f64) -> Motion {
    Motion::Turn {
        origin,
        axis,
        from,
        to,
    }
}

fn then(a: Motion, b: Motion) -> Motion {
    Motion::Then(Box::new(a), Box::new(b))
}

/// Two turns about skew axes and a screw, all at once.
fn tumble() -> Motion {
    then(
        then(
            turn(Point3::new(2.0, 0.0, 0.0), Vec3::Z, -0.6, 0.6),
            turn(
                Point3::new(0.0, 0.6, 0.4),
                Vec3::new(0.9, 0.3, 0.2),
                1.5,
                -1.5,
            ),
        ),
        Motion::Screw {
            screw: Helix {
                origin: Point3::new(0.5, -1.0, 0.0),
                axis: Vec3::new(0.0, 0.6, 0.8),
                rise: 0.3,
                sign: -1.0,
            },
            from: 0.2,
            to: 1.1,
        },
    )
}

/// The tumble under which a ring at (3, 0, 2) grazes along a whole meridian at one instant.
fn meridian_tumble() -> Motion {
    let (h, a, b) = (
        std::f64::consts::FRAC_1_SQRT_2,
        45f64.to_radians(),
        20f64.to_radians(),
    );
    let (from, to) = (-100f64.to_radians(), 100f64.to_radians());
    then(
        turn(Point3::new(2.0, 0.0, 0.0), Vec3::Z, 0.7 * from, 0.7 * to),
        turn(
            Point3::new(0.0, h * a.cos(), h * a.sin()),
            Vec3::new(b.cos(), b.sin() * a.cos(), b.sin() * a.sin()),
            from,
            to,
        ),
    )
}

fn ring(minor: f64) -> Surface {
    Surface::Torus(crate::geom::Torus {
        frame: Frame::new(Point3::new(3.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap(),
        major: 1.0,
        minor,
    })
}

/// The grazing latitudes of the meridian at `u` of a torus or sphere with this frame and core
/// radius, at `tau`.
fn harmonic(frame: &Frame, major: f64, motion: &Motion, u: f64, tau: f64) -> [f64; 2] {
    let tw = motion.body_twist(tau);
    let rad = frame.radial(u);
    let w = tw.at(frame.origin + rad * major);
    let v = (-w.dot(rad)).atan2(w.dot(frame.z));
    [v, v + PI]
}

fn same_angle(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(TAU);
    d.min(TAU - d)
}

/// The zero of `f` in a sheet, on the line along its monotone parameter through the middle of
/// its other two: `None` where `f` keeps one sign along it.
fn zero_in(surface: &Surface, motion: &Motion, s: &Sheet) -> Option<[f64; 3]> {
    let mut x: [f64; 3] = std::array::from_fn(|k| 0.5 * (s.lo[k] + s.hi[k]));
    let k = s.along;
    let at = |x: &[f64; 3]| {
        let uv = s.chart.uv(x[0], x[1]);
        rate(surface, motion, uv.x, uv.y, x[2])
    };
    let (mut a, mut b) = (s.lo[k], s.hi[k]);
    x[k] = a;
    let fa = at(&x);
    x[k] = b;
    let fb = at(&x);
    if fa.signum() == fb.signum() {
        return None;
    }
    // Monotone: the rate rises along it where the sheet says, so the ends' signs agree.
    assert_eq!(fa < fb, s.rising, "{s:?}: {fa} {fb}");
    for _ in 0..100 {
        x[k] = 0.5 * (a + b);
        if (at(&x) > 0.0) == (fb > 0.0) {
            b = x[k];
        } else {
            a = x[k];
        }
    }
    Some(x)
}

/// A chart's coordinates of the surface's own `(u, v)`: `None` for the pole a stereographic
/// chart leaves out.
fn in_chart(chart: Chart, u: f64, v: f64) -> Option<(f64, f64)> {
    match chart {
        Chart::Own => Some((u, v)),
        Chart::Stereo { below } => {
            let (nx, ny, nz) = (v.cos() * u.cos(), v.cos() * u.sin(), v.sin());
            let d = 1.0 + if below { -nz } else { nz };
            (d > 1e-9).then(|| (nx / d, ny / d))
        }
    }
}

/// Whether a kept box holds the point of the surface at `(u, v)` at `tau`, in its own chart.
fn holds(f: &Funnel, u: f64, v: f64, tau: f64) -> bool {
    f.sheets.iter().any(|s| {
        in_chart(s.chart, u, v).is_some_and(|(x, y)| {
            let p = [x, y, tau];
            (0..3).all(|k| s.lo[k] <= p[k] && p[k] <= s.hi[k])
        })
    })
}

/// Checks the funnel of a torus or sphere about `frame` with core radius `major` (0 for a
/// sphere) both ways against the closed form, `to_angles` taking the surface's parameters to
/// the torus's own `(u, v)` and `from_angles` back.
#[allow(clippy::too_many_arguments)]
fn against_harmonic(
    surface: &Surface,
    uv: (Vec2, Vec2),
    frame: &Frame,
    major: f64,
    minor: f64,
    motion: &Motion,
    to_angles: &dyn Fn(f64, f64) -> (f64, f64),
    from_angles: &dyn Fn(f64, f64) -> Option<(f64, f64)>,
) -> Funnel {
    let f = solve(&Run::NONE, surface, uv, motion, (0.0, 1.0)).unwrap();
    // Every closed-form grazing point lies in a kept box.
    for i in 0..=40 {
        let tau = i as f64 / 40.0;
        for j in 0..64 {
            let u = TAU * (j as f64 + 0.37) / 64.0;
            for v in harmonic(frame, major, motion, u, tau) {
                let Some((s, t)) = from_angles(u, v) else {
                    continue;
                };
                assert!(
                    holds(&f, s, t, tau),
                    "({u}, {v}, {tau}) at ({s}, {t}) is in no box"
                );
            }
        }
    }
    // The zero of each kept box is a closed-form grazing point.
    let mut found = 0;
    for s in &f.sheets {
        let Some(x) = zero_in(surface, motion, s) else {
            continue;
        };
        found += 1;
        let at = s.chart.uv(x[0], x[1]);
        let (u, v) = to_angles(at.x, at.y);
        let off = harmonic(frame, major, motion, u, x[2])
            .iter()
            .map(|&w| same_angle(v, w))
            .fold(f64::INFINITY, f64::min);
        assert!(
            off * minor < tol::LINEAR,
            "{s:?}: zero at {x:?} is {off} off"
        );
    }
    assert!(found > 0);
    f
}

fn torus_angles(s: f64, t: f64) -> (f64, f64) {
    (s, t)
}

fn torus_back(u: f64, v: f64) -> Option<(f64, f64)> {
    Some((u.rem_euclid(TAU), v.rem_euclid(TAU)))
}

fn whole_torus() -> (Vec2, Vec2) {
    (Vec2::new(0.0, 0.0), Vec2::new(TAU, TAU))
}

#[test]
fn a_tumbling_torus_funnel_lies_on_its_closed_form() {
    let s = ring(0.16);
    let Surface::Torus(t) = &s else {
        unreachable!()
    };
    against_harmonic(
        &s,
        whole_torus(),
        &t.frame,
        1.0,
        0.16,
        &tumble(),
        &torus_angles,
        &torus_back,
    );
}

// At one instant the whole meridian through one point of the core grazes, so the grazing curve
// is no function of either parameter there; the funnel is still a smooth surface through it.
#[test]
fn a_torus_grazing_along_a_whole_meridian_has_a_regular_funnel() {
    let s = ring(0.22);
    let Surface::Torus(t) = &s else {
        unreachable!()
    };
    let m = meridian_tumble();
    // The instant and core point whose velocity lies along the core, where both parts of the
    // rate, along the radial and along the axis, vanish: Newton's method on the two from the
    // middle of the one cell of a grid round which they wind.
    let ab = |tau: f64, u: f64| {
        let w = m.body_twist(tau).at(t.frame.origin + t.frame.radial(u));
        (w.dot(t.frame.radial(u)), w.dot(t.frame.z))
    };
    // Cells of a grid round which (a, b) winds, read at 32 points a side.
    let (ni, nj) = (32, 64);
    let mut starts = Vec::new();
    for i in 0..ni {
        for j in 0..nj {
            let (t0, t1) = (i as f64 / ni as f64, (i + 1) as f64 / ni as f64);
            let (u0, u1) = (TAU * j as f64 / nj as f64, TAU * (j + 1) as f64 / nj as f64);
            let mut ring = Vec::new();
            for k in 0..32 {
                let s = k as f64 / 32.0;
                ring.push((t0 + (t1 - t0) * s, u0));
            }
            for k in 0..32 {
                let s = k as f64 / 32.0;
                ring.push((t1, u0 + (u1 - u0) * s));
            }
            for k in 0..32 {
                let s = k as f64 / 32.0;
                ring.push((t1 - (t1 - t0) * s, u1));
            }
            for k in 0..32 {
                let s = k as f64 / 32.0;
                ring.push((t0, u1 - (u1 - u0) * s));
            }
            let ang: Vec<f64> = ring
                .iter()
                .map(|&(t, u)| {
                    let (a, b) = ab(t, u);
                    b.atan2(a)
                })
                .collect();
            let mut turn = 0.0;
            for k in 0..ang.len() {
                let d = ang[(k + 1) % ang.len()] - ang[k];
                turn += (d + PI).rem_euclid(TAU) - PI;
            }
            if turn.abs() > PI {
                starts.push((0.5 * (t0 + t1), 0.5 * (u0 + u1)));
            }
        }
    }
    // The map's degree round the cell is one, so a zero lies inside it.
    assert_eq!(starts.len(), 1, "{starts:?}");
    let mut x = starts[0];
    let h = 1e-7;
    for _ in 0..20 {
        let (a, b) = ab(x.0, x.1);
        let (at, bt) = ab(x.0 + h, x.1);
        let (au, bu) = ab(x.0, x.1 + h);
        let (j11, j12, j21, j22) = ((at - a) / h, (au - a) / h, (bt - b) / h, (bu - b) / h);
        let det = j11 * j22 - j12 * j21;
        x.0 -= (a * j22 - b * j12) / det;
        x.1 -= (j11 * b - j21 * a) / det;
    }
    let (a, b) = ab(x.0, x.1);
    assert!(
        a.hypot(b) < 1e-12 && (0.0..=1.0).contains(&x.0),
        "{x:?}: {a} {b}"
    );
    let f = against_harmonic(
        &s,
        whole_torus(),
        &t.frame,
        1.0,
        0.22,
        &m,
        &torus_angles,
        &torus_back,
    );
    // The whole meridian at that instant lies in kept boxes.
    for k in 0..64 {
        let v = TAU * (k as f64 + 0.5) / 64.0;
        assert!(holds(&f, x.1.rem_euclid(TAU), v, x.0), "{v}");
    }
}

fn ball() -> (Surface, Frame) {
    let frame = Frame::new(Point3::new(5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let s = Surface::Sphere(crate::geom::Sphere { frame, radius: 1.0 });
    (s, frame)
}

/// A ball turned about the world's axis while it slides along x: in its own frame its center
/// moves square to its axis at every instant, through more than half the directions there are.
fn turned_while_slid() -> Motion {
    then(
        turn(Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.0, PI),
        Motion::Slide(Vec3::new(25.0, 0.0, 0.0)),
    )
}

fn sphere_back(u: f64, v: f64) -> Option<(f64, f64)> {
    // A latitude past a pole is the meridian opposite.
    let v = (v + PI).rem_euclid(TAU) - PI;
    if v.abs() <= FRAC_PI_2 {
        Some((u.rem_euclid(TAU), v))
    } else {
        Some(((u + PI).rem_euclid(TAU), v.signum() * PI - v))
    }
}

fn whole_sphere() -> (Vec2, Vec2) {
    (Vec2::new(0.0, -FRAC_PI_2), Vec2::new(TAU, FRAC_PI_2))
}

// The ball's poles graze at every instant, so in latitude and longitude the whole pole line of
// the prism is in the zero set and crosses the true funnel; the stereographic charts hold the
// grazing great circle as a regular surface, the poles on it.
#[test]
fn a_ball_turned_while_slid_has_a_regular_funnel_through_its_poles() {
    let (s, frame) = ball();
    let m = turned_while_slid();
    let f = against_harmonic(
        &s,
        whole_sphere(),
        &frame,
        0.0,
        1.0,
        &m,
        &torus_angles,
        &sphere_back,
    );
    for i in 0..=40 {
        let tau = i as f64 / 40.0;
        assert!(holds(&f, 0.0, FRAC_PI_2, tau) && holds(&f, 0.0, -FRAC_PI_2, tau));
    }
}

// With a turn about the ball's x as well, its poles graze at single instants only.
#[test]
fn a_tumbled_ball_funnel_lies_on_its_closed_form() {
    let (s, frame) = ball();
    let m = then(
        turned_while_slid(),
        turn(Point3::new(5.0, 0.0, 0.0), Vec3::X, 0.0, 1.0),
    );
    against_harmonic(
        &s,
        whole_sphere(),
        &frame,
        0.0,
        1.0,
        &m,
        &torus_angles,
        &sphere_back,
    );
}

/// The nine-point rational circle of degree two: its unit control points and weights.
pub(in crate::sweep::solid) fn circle9() -> ([(f64, f64); 9], [f64; 9], Vec<f64>) {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let pts = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let w = [1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    (pts, w, knots)
}

/// The angle of the nine-point circle at `s`, and back by halving: the angle rises with `s`.
fn circle_angle(s: f64) -> f64 {
    let (pts, w, _) = circle9();
    let q = ((s * 4.0).floor() as usize).min(3);
    let t = s * 4.0 - q as f64;
    let (a, b, c) = (pts[2 * q], pts[2 * q + 1], pts[2 * q + 2]);
    let (wa, wb, wc) = (w[2 * q], w[2 * q + 1], w[2 * q + 2]);
    let (ba, bb, bc) = (
        (1.0 - t) * (1.0 - t) * wa,
        2.0 * t * (1.0 - t) * wb,
        t * t * wc,
    );
    let d = ba + bb + bc;
    let (x, y) = (
        (ba * a.0 + bb * b.0 + bc * c.0) / d,
        (ba * a.1 + bb * b.1 + bc * c.1) / d,
    );
    y.atan2(x).rem_euclid(TAU)
}

fn circle_param(angle: f64) -> f64 {
    let a = angle.rem_euclid(TAU);
    let q = ((a / FRAC_PI_2).floor() as usize).min(3);
    let (mut lo, mut hi) = (q as f64 * 0.25, (q + 1) as f64 * 0.25);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        let am = if m >= 1.0 { TAU } else { circle_angle(m) };
        let am = if q == 3 && am < PI { am + TAU } else { am };
        if am < a {
            lo = m;
        } else {
            hi = m;
        }
    }
    0.5 * (lo + hi)
}

// The same ring as a rational B-spline, a nine-point circle revolved on another (L. Piegl and
// W. Tiller, *The NURBS Book*, 2nd ed., 1997, sec. 8.5): the funnel of the spline is the
// torus's, read through the circle's parameter.
#[test]
fn a_spline_torus_funnel_lies_on_the_torus_closed_form() {
    let (pts, w, knots) = circle9();
    let (o, major, minor) = (Point3::new(3.0, 0.0, 2.0), 1.0, 0.16);
    let mut ctrl = Vec::new();
    let mut weights = Vec::new();
    for i in 0..9 {
        for j in 0..9 {
            let rho = major + minor * pts[j].0;
            ctrl.push(o + Vec3::new(rho * pts[i].0, rho * pts[i].1, minor * pts[j].1));
            weights.push(w[i] * w[j]);
        }
    }
    let ns =
        NurbsSurface::new((2, 2), (knots.clone(), knots), (9, 9), ctrl, Some(weights)).unwrap();
    let s = Surface::Nurbs(Box::new(ns));
    // It is the ring: a point of it at the torus's own angles.
    let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
    for (a, b) in [(0.3, 1.1), (2.0, 4.0), (5.5, 0.2)] {
        let p = s.eval(circle_param(a), circle_param(b));
        let rho = major + minor * b.cos();
        let want = o + frame.radial(a) * rho + Vec3::Z * (minor * b.sin());
        assert!(p.dist(want) < 1e-12, "{p:?} {want:?}");
    }
    let to = |s: f64, t: f64| (circle_angle(s), circle_angle(t));
    let back = |u: f64, v: f64| Some((circle_param(u), circle_param(v)));
    let uv = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
    against_harmonic(&s, uv, &frame, major, minor, &tumble(), &to, &back);
}

// A cylinder's rate is affine along its axis: `v = −A/B` on each ruling.
#[test]
fn a_tumbling_cylinder_funnel_lies_on_its_closed_form() {
    let frame = Frame::new(
        Point3::new(1.0, 0.5, -0.3),
        Vec3::new(0.2, 0.1, 1.0),
        Vec3::X,
    )
    .unwrap();
    let s = Surface::Cylinder(crate::geom::Cylinder { frame, radius: 0.4 });
    let m = tumble();
    let uv = (Vec2::new(0.0, -1.0), Vec2::new(TAU, 1.0));
    let f = solve(&Run::NONE, &s, uv, &m, (0.0, 1.0)).unwrap();
    let closed = |u: f64, tau: f64| {
        let tw = m.body_twist(tau);
        let rad = frame.radial(u);
        let a = rad.dot(tw.at(frame.origin + rad * 0.4));
        let b = rad.dot(tw.omega.cross(frame.z));
        -a / b
    };
    for i in 0..=20 {
        let tau = i as f64 / 20.0;
        for j in 0..64 {
            let u = TAU * (j as f64 + 0.5) / 64.0;
            let v = closed(u, tau);
            if v.abs() < 1.0 {
                assert!(holds(&f, u, v, tau), "({u}, {v}, {tau}) in no box");
            }
        }
    }
    let mut found = 0;
    for sh in &f.sheets {
        if let Some(x) = zero_in(&s, &m, sh) {
            found += 1;
            assert!(
                (x[1] - closed(x[0], x[2])).abs() < tol::LINEAR,
                "{sh:?} {x:?}"
            );
        }
    }
    assert!(found > 0);
}

// The bounds of the twist hold its value and its rate at instants across each span.
#[test]
fn the_twist_bounds_hold_the_motion() {
    for m in [tumble(), meridian_tumble()] {
        for k in 0..8 {
            let (a, b) = (k as f64 / 8.0, (k + 1) as f64 / 8.0);
            let (o, v) = twist(&m, D::var(a, b)).unwrap();
            for i in 0..=16 {
                let t = a + (b - a) * i as f64 / 16.0;
                let tw = m.body_twist(t);
                for c in 0..3 {
                    let (oi, vi) = (o.0[c].v, v.0[c].v);
                    assert!(oi.lo <= tw.omega[c] && tw.omega[c] <= oi.hi);
                    assert!(vi.lo <= tw.v[c] && tw.v[c] <= vi.hi);
                }
                if i < 16 {
                    let t2 = a + (b - a) * (i + 1) as f64 / 16.0;
                    let tw2 = m.body_twist(t2);
                    for c in 0..3 {
                        let so = (tw2.omega[c] - tw.omega[c]) / (t2 - t);
                        let sv = (tw2.v[c] - tw.v[c]) / (t2 - t);
                        assert!(o.0[c].d.lo - 1e-9 <= so && so <= o.0[c].d.hi + 1e-9);
                        assert!(v.0[c].d.lo - 1e-9 <= sv && sv <= v.0[c].d.hi + 1e-9);
                    }
                }
            }
        }
    }
}

/// A frame riding a cubic Bézier curve that bends out of its plane.
fn along_a_bezier() -> Motion {
    let path = crate::geom::BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(10.0, 0.0, 1.0),
            Vec3::new(20.0, 16.0, -1.0),
            Vec3::new(30.0, 20.0, 2.0),
        ],
    )
    .unwrap();
    Motion::Along {
        path: Curve::BSpline(path),
        range: (0.1, 0.9),
        up: Vec3::Z,
    }
}

// The bounds of a path motion's twist hold its value and its rate at instants across each span,
// and close in on them as the span shrinks.
#[test]
fn the_twist_bounds_hold_a_motion_along_a_path() {
    let m = along_a_bezier();
    for k in 0..8 {
        let (a, b) = (k as f64 / 8.0, (k + 1) as f64 / 8.0);
        let (o, v) = twist(&m, D::var(a, b)).unwrap();
        for i in 0..=16 {
            let t = a + (b - a) * i as f64 / 16.0;
            let tw = m.body_twist(t);
            for c in 0..3 {
                let (oi, vi) = (o.0[c].v, v.0[c].v);
                assert!(
                    oi.lo <= tw.omega[c] && tw.omega[c] <= oi.hi,
                    "{oi:?} {}",
                    tw.omega[c]
                );
                assert!(vi.lo <= tw.v[c] && tw.v[c] <= vi.hi, "{vi:?} {}", tw.v[c]);
            }
            if i < 16 {
                let t2 = a + (b - a) * (i + 1) as f64 / 16.0;
                let tw2 = m.body_twist(t2);
                for c in 0..3 {
                    let so = (tw2.omega[c] - tw.omega[c]) / (t2 - t);
                    let sv = (tw2.v[c] - tw.v[c]) / (t2 - t);
                    assert!(o.0[c].d.lo - 1e-9 <= so && so <= o.0[c].d.hi + 1e-9);
                    assert!(v.0[c].d.lo - 1e-9 <= sv && sv <= v.0[c].d.hi + 1e-9);
                }
            }
        }
    }
    let t = 0.37;
    let tw = m.body_twist(t);
    let (o, v) = twist(&m, D::var(t, t)).unwrap();
    for c in 0..3 {
        assert!(o.0[c].v.rad() < 1e-10 && (o.0[c].v.mid() - tw.omega[c]).abs() < 1e-10);
        assert!(v.0[c].v.rad() < 1e-9 && (v.0[c].v.mid() - tw.v[c]).abs() < 1e-9);
    }
    // The second-order bounds hold the first-order ones' rates.
    let (o2, v2) = twist2(&m, D2::var(0.25, 0.375)).unwrap();
    let (o1, v1) = twist(&m, D::var(0.25, 0.375)).unwrap();
    for c in 0..3 {
        assert!(o2[c].d.lo <= o1.0[c].d.hi && o1.0[c].d.lo <= o2[c].d.hi);
        assert!(v2[c].d.lo <= v1.0[c].d.hi && v1.0[c].d.lo <= v2[c].d.hi);
    }
}

// The rate's derivatives on a rational spline and on an extrusion, tumbled and riding a path, are
// those its values give by central differences: of a step of the cube root of the rounding unit,
// each good to the square of that (Press et al., Numerical Recipes, 3rd ed., sec. 5.7).
#[test]
fn the_rate_s_derivatives_are_those_of_its_values() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let rim = crate::geom::NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![Vec3::X, Vec3::X + Vec3::Y, Vec3::Y],
        Some(vec![1.0, w, 1.0]),
    )
    .unwrap();
    let extrusion = Surface::Extrusion(Box::new(crate::geom::Extrusion {
        curve: Curve::Nurbs(Box::new(rim)),
        dir: Vec3::new(0.2, 0.1, 1.0),
    }));
    let mut net = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            net.push(Vec3::new(i as f64, j as f64, 0.3 * (i * i + 2 * j) as f64));
        }
    }
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let weights = vec![1.0, 0.8, 1.0, 0.7, 1.2, 0.9, 1.0, 1.1, 1.0];
    let spline =
        NurbsSurface::new((2, 2), (knots.clone(), knots), (3, 3), net, Some(weights)).unwrap();
    let h = f64::EPSILON.cbrt();
    for s in [extrusion, Surface::Nurbs(Box::new(spline))] {
        for m in [tumble(), along_a_bezier()] {
            // The last is past the end of `v`, where the surface runs on.
            for x in [[0.3, 0.4, 0.2], [0.7, 0.2, 0.6], [0.55, 1.1, 0.85]] {
                let at = |x: [f64; 3]| rate(&s, &m, x[0], x[1], x[2]);
                let tw = twist(&m, D::var(x[2], x[2])).unwrap();
                let (g, d) = rate_d1(&s, &tw, Vec2::new(x[0], x[1])).unwrap();
                let size = 1.0 + tw.0.value().mag() + tw.1.value().mag();
                assert!((g - at(x)).abs() <= 1e-13 * size, "{g} {}", at(x));
                for k in 0..3 {
                    let (mut a, mut b) = (x, x);
                    a[k] -= h;
                    b[k] += h;
                    let want = (at(b) - at(a)) / (b[k] - a[k]);
                    // A hundred for the third derivatives, against the rate's size.
                    let error = 100.0 * h * h * size;
                    assert!((d[k] - want).abs() <= error, "{k}: {} {want}", d[k]);
                }
            }
        }
    }
}

// The instant and core point where the ring above grazes along a whole meridian are proved the one
// zero of the rate's two coefficients, which read the velocity of the core point along its radial
// and along the axis; a ring slid in its own plane grazes along two whole meridians all the while,
// which is refused.
#[test]
fn a_ring_s_whole_meridian_instants_are_proved() {
    let Surface::Torus(t) = ring(0.22) else {
        unreachable!()
    };
    let m = meridian_tumble();
    let found = meridians(&Run::NONE, &t, (0.0, TAU), &m, (0.0, 1.0)).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    let [u, tau] = found[0];
    let w = m.body_twist(tau).at(t.frame.origin + t.frame.radial(u));
    let (a, b) = (w.dot(t.frame.radial(u)), w.dot(t.frame.z));
    assert!(a.hypot(b) < 1e-12 * w.norm(), "{u} {tau}: {a} {b}");

    let ring = crate::geom::Torus {
        frame: Frame::WORLD,
        major: 2.0,
        minor: 0.5,
    };
    let slid = then(
        Motion::Slide(Vec3::new(1.0, 0.0, 0.0)),
        Motion::Slide(Vec3::new(2.0, 0.0, 0.0)),
    );
    assert!(matches!(
        meridians(&Run::NONE, &ring, (0.0, TAU), &slid, (0.0, 1.0)),
        Err(Error::Unsupported(_))
    ));
}

// A ring whose motion starts with the axes of both its turns in the plane of two of its meridians:
// every point of that plane starts out moving square to it, so both meridians graze whole at the
// first instant, an end of the span. Each is found once, whichever side of the end rounding puts
// its zero on, from a span that starts or ends there and from one that runs through it; a span
// that starts just after holds neither.
#[test]
fn a_ring_s_whole_meridian_instants_at_an_end_of_the_span_are_found() {
    let frame = Frame::new(Point3::new(3.0, 0.0, 1.5), Vec3::Z, Vec3::X).unwrap();
    let t = crate::geom::Torus {
        frame,
        major: 1.0,
        minor: 0.22,
    };
    for (about_z, about_x) in [(1.0, 0.7), (0.5, 0.35), (1.0, 0.35)] {
        let m = then(
            turn(Point3::ZERO, Vec3::Z, 0.0, about_z),
            turn(Point3::new(0.0, 0.0, 1.0), Vec3::X, 0.0, about_x),
        );
        for u in [0.0, PI] {
            let w = m.body_twist(0.0).at(t.frame.origin + t.frame.radial(u));
            let (a, b) = (w.dot(t.frame.radial(u)), w.dot(t.frame.z));
            assert!(a.hypot(b) < 1e-12 * w.norm(), "{u}: {a} {b}");
        }
        for span in [(0.0, 1.0), (-0.25, 0.0), (-0.05, 1.0)] {
            let found = meridians(&Run::NONE, &t, (0.0, TAU), &m, span).unwrap();
            let mut us: Vec<f64> = found
                .iter()
                .filter(|p| p[1].abs() < 1e-12)
                .map(|p| p[0].rem_euclid(TAU))
                .collect();
            us.sort_by(f64::total_cmp);
            assert_eq!(us.len(), 2, "{span:?}: {found:?}");
            assert!(us[0].min(TAU - us[0]) < 1e-12, "{span:?}: {found:?}");
            assert!((us[1] - PI).abs() < 1e-12, "{span:?}: {found:?}");
            for p in &found {
                assert!(span.0 <= p[1] && p[1] <= span.1, "{span:?}: {found:?}");
            }
        }
        let after = meridians(&Run::NONE, &t, (0.0, TAU), &m, (1e-9, 0.25)).unwrap();
        assert!(after.iter().all(|p| p[1] > 1e-6), "{after:?}");
        let before = meridians(&Run::NONE, &t, (0.0, TAU), &m, (-0.25, -1e-9)).unwrap();
        assert!(before.iter().all(|p| p[1] < -1e-6), "{before:?}");
    }
}

// A zero is placed by the box that holds it: in a range that holds the box, out of one the box
// misses, and at an end the box reaches only where the box is the zero to rounding. A wider box
// across an end says nothing, and is not taken for a zero at that end.
#[test]
fn a_zero_s_box_across_an_end_of_its_range_places_it_only_when_narrow() {
    let range = (0.0, 1.0);
    let narrow = 1e-12;
    assert_eq!(placed(Iv::new(0.2, 0.3), range, narrow), Some(true));
    assert_eq!(placed(Iv::new(0.0, 1.0), range, narrow), Some(true));
    assert_eq!(placed(Iv::new(-0.3, -0.2), range, narrow), Some(false));
    assert_eq!(placed(Iv::new(1.0 + 1e-9, 1.1), range, narrow), Some(false));
    assert_eq!(placed(Iv::new(-1e-17, 1e-17), range, narrow), Some(true));
    assert_eq!(
        placed(Iv::new(1.0 - 4e-13, 1.0 + 4e-13), range, narrow),
        Some(true)
    );
    assert_eq!(placed(Iv::new(-0.02, 0.01), range, narrow), None);
    assert_eq!(placed(Iv::new(0.99, 1.0 + 1e-9), range, narrow), None);
}

// A parabola's extrusion along z as a spline face, turned about the z axis: the rate is the
// same all along a ruling, so the funnel is the plane `u = 0.3` of the parabola's point nearest
// the axis, at every `v` and τ. No box of it is a graph along `v`, and none is proved not to
// be until it is too small to halve; a graph along `u` is proved at once, and taken.
#[test]
fn a_graph_is_taken_along_the_parameter_that_proves_it_first() {
    // `(u − 0.3, 1 + (u − 0.3)², v)` over the unit square.
    let (xs, ys) = ([-0.3, 0.2, 0.7], [1.09, 0.79, 1.49]);
    let ctrl: Vec<Point3> = (0..3)
        .flat_map(|i| [0.0, 1.0].map(|z| Point3::new(xs[i], ys[i], z)))
        .collect();
    let knots = (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]);
    let ns = NurbsSurface::new((2, 1), knots, (3, 2), ctrl, None).unwrap();
    let s = Surface::Nurbs(Box::new(ns));
    let p = s.eval(0.5, 0.25);
    assert!(p.dist(Point3::new(0.2, 1.04, 0.25)) < 1e-14, "{p:?}");
    let m = turn(Point3::ZERO, Vec3::Z, 0.0, 1.0);
    let uv = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
    let (along, f) = solve_either(&Run::NONE, &s, uv, &m, (0.0, 1.0), false).unwrap();
    assert_eq!(along, 0);
    assert!(f.sheets.iter().all(|sh| sh.along == 0));
    for (v, tau) in [(0.0, 0.0), (0.37, 0.61), (1.0, 1.0), (0.9, 0.05)] {
        assert!(rate(&s, &m, 0.3, v, tau).abs() < 1e-14);
        assert!(holds(&f, 0.3, v, tau), "{v} {tau}");
    }
    // Off the plane the rate is not zero, and where it is far enough off no sheet holds it.
    assert!(!holds(&f, 0.8, 0.5, 0.5));
}

// The same face turned about the line through the origin along `(0.02, 1, 1)`: the rate is
// `(0.02 + 2x)·v − x(3 + 2x²)` times a constant, `x = u − 0.3`. Its zeros over the face are the
// one curve `v = x(3 + 2x²)/(0.02 + 2x)`, `x ≥ 0`, a graph along `v` and along `u` alike. The
// rate's slope along `u` is below zero all over the face. Its slope along `v` changes sign at
// `x = −0.01`, where there is no zero but one is near, so the graph along `v` takes many more
// boxes to prove. Left to itself the search takes the graph along `u`; asked for `v` first it
// gives the graph along `v`, and both hold the closed-form curve.
#[test]
fn a_graph_along_v_is_taken_where_there_is_one_when_asked_for_first() {
    let (xs, ys) = ([-0.3, 0.2, 0.7], [1.09, 0.79, 1.49]);
    let ctrl: Vec<Point3> = (0..3)
        .flat_map(|i| [0.0, 1.0].map(|z| Point3::new(xs[i], ys[i], z)))
        .collect();
    let knots = (vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]);
    let ns = NurbsSurface::new((2, 1), knots, (3, 2), ctrl, None).unwrap();
    let s = Surface::Nurbs(Box::new(ns));
    let axis = Vec3::new(0.02, 1.0, 1.0).unit().unwrap();
    let m = turn(Point3::ZERO, axis, 0.0, 1.0);
    let uv = (Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0));
    let (along, f) = solve_either(&Run::NONE, &s, uv, &m, (0.0, 1.0), true).unwrap();
    assert_eq!(along, 1);
    assert!(f.sheets.iter().all(|sh| sh.along == 1));
    let (sooner, g) = solve_either(&Run::NONE, &s, uv, &m, (0.0, 1.0), false).unwrap();
    assert_eq!(sooner, 0);
    for (x, tau) in [(0.0, 0.0), (0.005, 0.61), (0.01, 1.0), (0.015, 0.05)] {
        let (u, v) = (x + 0.3, x * (3.0 + 2.0 * x * x) / (0.02 + 2.0 * x));
        assert!(rate(&s, &m, u, v, tau).abs() < 1e-14);
        assert!(holds(&f, u, v, tau), "{x} {tau}");
        assert!(holds(&g, u, v, tau), "{x} {tau}");
    }
    assert!(!holds(&f, 0.05, 0.5, 0.5));
    assert!(!holds(&g, 0.05, 0.5, 0.5));
}

// A path a thousand kilometres from the origin and straight to a billionth: its second
// derivative's control points are differences of differences of points whose own rounding is a
// tenth of a nanometre, so the hull of the second derivative along the path, whose computed
// control points are exactly zero, is no narrower than that rounding carried through the two
// differences, and holds the zero it bounds.
#[test]
fn a_nearly_straight_paths_derivative_hulls_carry_the_rounding_of_its_points() {
    let far = 1e9;
    let path = Curve::BSpline(
        crate::geom::BSpline::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![
                Vec3::new(far, 0.0, 0.0),
                Vec3::new(far + 1.0, 0.0, 0.0),
                Vec3::new(far + 2.0, 0.0, 0.0),
                Vec3::new(far + 3.0, 1e-9, 0.0),
            ],
        )
        .unwrap(),
    );
    let bounds = super::path_bounds(&path, Iv::new(0.25, 0.5)).unwrap();
    let second = bounds[2][0];
    assert!(second.lo <= 0.0 && 0.0 <= second.hi);
    // One rounding of a point, through `·3` and `·2` and two differences of two.
    assert!(
        second.hi - second.lo >= 24.0 * f64::EPSILON * far,
        "{second:?}"
    );
    // The first derivative along the path is 3 throughout, and is held closely still.
    let first = bounds[1][0];
    assert!(first.lo <= 3.0 && 3.0 <= first.hi && first.hi - first.lo < 1e-3);
}
