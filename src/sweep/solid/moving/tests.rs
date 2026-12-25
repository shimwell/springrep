use std::f64::consts::PI;

use super::charmap::CharMap;
use super::{Ctx, Span};
use crate::{
    math::{Frame, Vec3},
    primitive::block,
    sweep::solid::Motion,
};

#[test]
fn a_tumbled_circles_sweep_meets_the_cylinder_it_lies_on_halfway() {
    use crate::geom::{Circle, Curve, Cylinder, Surface};
    use crate::math::{Aabb, Point3, Vec2};
    let axis = Frame::from_axis(Point3::new(2.4, 0.0, 2.0), Vec3::X).unwrap();
    let (from, to) = (-40f64.to_radians(), 40f64.to_radians());
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.25 * from,
            to: 0.25 * to,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, 0.5, 0.5),
            axis: Vec3::X,
            from: -from,
            to: -to,
        }),
    );
    let circle = Curve::Circle(Circle {
        frame: axis,
        radius: 0.6,
    });
    let map = |q: Vec2| motion.rate(q.x).0.point(circle.eval(q.y));
    let (lo, hi) = (Vec2::new(0.0, 0.307), Vec2::new(0.634, 3.489));
    let swept = super::fit::surface(&map, lo, hi, 1.4, &|_, _| true, &[], &[]).unwrap();
    let side = Surface::Cylinder(Cylinder {
        frame: axis,
        radius: 0.6,
    });
    let mut bb = Aabb::EMPTY;
    bb.add(Point3::new(2.4, -0.6, 1.4));
    bb.add(Point3::new(3.6, 0.6, 2.6));
    let mut seeds = || {
        (1..32)
            .map(|k| map(Vec2::new(0.5, 0.1 * f64::from(k))))
            .collect()
    };
    for (a, b) in [(&swept, &side), (&side, &swept)] {
        let result = crate::boolean::ssi::intersect(a, b, &bb, &mut seeds).unwrap();
        let crate::boolean::ssi::Ssi::Curves { curves, points } = result else {
            panic!("expected curves")
        };
        // Halfway, the center velocity in yz is proportional to
        // (0.4/4 + 1.5, 0.5). At the crossing the radius is perpendicular
        // to it. Only the lower of the two antipodes lies in the patch.
        let crossing = axis.origin + Vec3::new(0., 0.5, -1.6).unit().unwrap() * 0.6;
        assert_eq!(points.len(), 1);
        assert!(points[0].dist(crossing) < 2e-6);
        let mut arms = 0;
        for c in &curves {
            let (lo, hi) = c.range;
            for u in [lo, hi] {
                if c.curve.eval(u).dist(points[0]) < crate::tol::LINEAR {
                    arms += 1;
                }
            }
            for i in 0..=16 {
                let p = c.curve.eval(lo + (hi - lo) * f64::from(i) / 16.);
                assert!((p.y.hypot(p.z - 2.) - 0.6).abs() <= crate::tol::LINEAR);
            }
        }
        assert_eq!(arms, 4);
        for angle in [lo.y, 1., 2., 3., hi.y] {
            let p = circle.eval(angle);
            assert!(
                curves.iter().any(|c| {
                    let t = c.curve.project(p, c.range.0, c.range.1);
                    c.curve.eval(t).dist(p) <= crate::tol::LINEAR
                }),
                "missing circle at {angle}"
            );
        }
    }
}

#[test]
fn a_wheeled_rings_wall_meets_the_ring_along_the_circle_they_share() {
    use crate::geom::{BSpline, Surface, Torus};
    use crate::math::{Aabb, Point3, Transform, Vec2};
    let path = BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        [(0.0, 0.0), (9.0, 0.0), (17.0, 14.0), (26.0, 14.0)]
            .map(|(x, y)| Vec3::new(x, y, 0.0))
            .to_vec(),
    )
    .unwrap();
    let (major, minor) = (1.4, 0.45);
    let pose = |t: f64| {
        let d = path.eval_ders(t, 1);
        Transform::rotation(Vec3::ZERO, Vec3::Z, d[1].y.atan2(d[1].x))
            .then(&Transform::translation(d[0]))
    };
    let map = |q: Vec2| {
        let d = path.eval_ders(q.x, 2);
        let speed = d[1].norm();
        let turn = d[1].cross(d[2]).z / (speed * speed);
        let b = speed.atan2(-turn * major);
        let out = major + minor * b.cos();
        pose(q.x).point(Point3::new(
            out * q.y.cos(),
            minor * b.sin(),
            0.4 + out * q.y.sin(),
        ))
    };
    let (lo, hi) = (Vec2::new(0.0, 1.574), Vec2::new(1.0, 4.709));
    let wall = super::fit::surface(&map, lo, hi, 30.0, &|_, _| true, &[], &[]).unwrap();
    for i in 1..100 {
        let t = f64::from(i) / 100.;
        let place = pose(t);
        let center = place.point(Point3::new(0.0, 0.0, 0.4));
        let frame = Frame::new(center, place.vector(Vec3::Y), place.vector(Vec3::X)).unwrap();
        let ring = Surface::Torus(Torus {
            frame,
            major,
            minor,
        });
        let mut near = Aabb::EMPTY;
        let half = major + minor;
        for (x, y, z) in [(-1., -1., -1.), (-1., 1., 1.), (1., -1., 1.), (1., 1., -1.)] {
            near.add(place.point(Point3::new(half * x, minor * y, 0.4 + half * z)));
        }
        // The reported trace starts with 33 seeds. Also try the
        // opposite surface order with only the ends of the arc.
        for (a, b, count) in [(&wall, &ring, 32), (&ring, &wall, 1)] {
            let mut seeds = || {
                (0..=count)
                    .map(|k| {
                        map(Vec2::new(
                            t,
                            lo.y + (hi.y - lo.y) * f64::from(k) / f64::from(count),
                        ))
                    })
                    .collect::<Vec<_>>()
            };
            let result = crate::boolean::ssi::intersect(a, b, &near, &mut seeds).unwrap();
            let crate::boolean::ssi::Ssi::Curves { curves, .. } = result else {
                panic!("expected a tangent arc at {t}")
            };
            assert_eq!(curves.len(), 1, "{t}");
            assert!(curves[0].tangent, "{t}");
            let arc = &curves[0];
            for j in 0..=8 {
                let p = map(Vec2::new(t, lo.y + (hi.y - lo.y) * f64::from(j) / 8.));
                let param = arc.curve.project(p, arc.range.0, arc.range.1);
                assert!(
                    arc.curve.eval(param).dist(p) <= crate::tol::LINEAR,
                    "{t} {j}"
                );
            }
        }
    }
}

#[test]
fn a_tangent_parallel_does_not_hide_a_second_crossing() {
    use crate::geom::{Surface, Torus};
    use crate::math::{Aabb, Vec2};
    // On the wall ρ = 3 − z², the torus equation (ρ − 2)² + z² = 1
    // reduces to z²(z² − 1) = 0. This patch touches at 0 and crosses at 1.
    let at = |z: f64, v: f64| Vec3::new((3. - z * z) * v.cos(), (3. - z * z) * v.sin(), z);
    let wall = super::fit::surface(
        &|q| at(q.x, q.y),
        Vec2::new(-0.4, -0.5),
        Vec2::new(1.2, 0.5),
        4.,
        &|_, _| true,
        &[],
        &[],
    )
    .unwrap();
    let ring = Surface::Torus(Torus {
        frame: Frame::WORLD,
        major: 2.,
        minor: 1.,
    });
    let mut region = Aabb::EMPTY;
    region.add(Vec3::new(1., -2., -0.5));
    region.add(Vec3::new(4., 2., 1.5));
    for (a, b) in [(&wall, &ring), (&ring, &wall)] {
        let mut seeds = || vec![at(0., -0.5), at(1., 0.), at(0., 0.5)];
        let result = crate::boolean::ssi::intersect(a, b, &region, &mut seeds).unwrap();
        let crate::boolean::ssi::Ssi::Curves { curves, .. } = result else {
            panic!("expected two arcs")
        };
        assert_eq!(curves.len(), 2);
        for (z, tangent) in [(0., true), (1., false)] {
            let arc = curves.iter().find(|c| c.tangent == tangent).unwrap();
            for v in [-0.5, 0., 0.5] {
                let p = at(z, v);
                let t = arc.curve.project(p, arc.range.0, arc.range.1);
                assert!(arc.curve.eval(t).dist(p) <= crate::tol::LINEAR, "{z} {v}");
            }
        }
    }
}

#[test]
fn a_tangent_parallel_between_two_seeded_crossings_keeps_both() {
    use crate::boolean::ssi::{Ssi, intersect};
    use crate::geom::{Surface, Torus};
    use crate::math::{Aabb, Vec2};

    // The meridian equation is z²(z² − 1) = 0. The seeds are
    // on the two transverse arcs; neither is on the double root.
    let at = |z: f64, v: f64| Vec3::new((3. - z * z) * v.cos(), (3. - z * z) * v.sin(), z);
    let wall = super::fit::surface(
        &|q| at(q.x, q.y),
        Vec2::new(-1.2, -0.5),
        Vec2::new(1.2, 0.5),
        4.,
        &|_, _| true,
        &[],
        &[],
    )
    .unwrap();
    let ring = Surface::Torus(Torus {
        frame: Frame::WORLD,
        major: 2.,
        minor: 1.,
    });
    let region = Aabb {
        min: Vec3::new(1., -2., -1.5),
        max: Vec3::new(4., 2., 1.5),
    };
    for (a, b) in [(&wall, &ring), (&ring, &wall)] {
        let mut seeds = || vec![at(-1., 0.), at(1., 0.)];
        let Ssi::Curves { curves, .. } = intersect(a, b, &region, &mut seeds).unwrap() else {
            panic!("expected three arcs")
        };
        assert_eq!(curves.len(), 3);
        for z in [-1., 0., 1.] {
            let arc = curves
                .iter()
                .find(|c| (c.curve.eval(c.range.0).z - z).abs() <= crate::tol::LINEAR)
                .unwrap();
            assert_eq!(arc.tangent, z == 0.);
            let (l, h) = arc.range;
            let start = arc.curve.eval(l);
            let end = arc.curve.eval(h);
            let sign = if start.y < 0. { 1. } else { -1. };
            assert!(start.dist(at(z, -0.5 * sign)) <= crate::tol::LINEAR);
            assert!(end.dist(at(z, 0.5 * sign)) <= crate::tol::LINEAR);
        }
    }
}

// Two cones rolling on each other: turned by t about x and by t/2 about z, the body turns at t = 0
// about the line along (2, 0, 1), and a box whose ends are square to that line holds them in their
// own planes there. Each face's grazing curve at the end of the span stopping there is the limit
// of its curves just inside, read off cubic extrapolation from four places a thousandth apart.
#[test]
fn grazing_curves_run_on_to_a_span_end_where_faces_stand_still() {
    let g = Vec3::new(2.0, 0.0, 1.0).unit().unwrap();
    let d = Vec3::new(-1.0, 0.0, 2.0).unit().unwrap();
    let frame = Frame::new(g * 25.0 - d * 2.0 - Vec3::Y * 1.5, g, d).unwrap();
    let body = block(&frame, Vec3::new(4.0, 3.0, 10.0), "tooth").unwrap();
    let a = PI / 18.0;
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::X,
            from: -a,
            to: a,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: -a / 2.0,
            to: a / 2.0,
        }),
    );
    let span = Span {
        at: (0.0, 0.5),
        held: (false, true),
    };
    let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
    let h = 1e-3;
    let mut checked = 0;
    for f in 0..ctx.faces.len() {
        if ctx.faces[f].still {
            continue;
        }
        for map in CharMap::of(&ctx, f, None).unwrap() {
            let (lo, hi) = map.range();
            let x = 0.5 * (lo + hi);
            let Some(end) = map.point(0.5, x) else {
                continue;
            };
            let at = |k: f64| map.point(0.5 - k * h, x).unwrap();
            let guess = at(1.0) * 4.0 - at(2.0) * 6.0 + at(3.0) * 4.0 - at(4.0);
            assert!(end.dist(guess) < 1e-9, "face {f}: {end:?} {guess:?}");
            checked += 1;
        }
    }
    assert!(checked >= 4, "{checked}");
}

// No candidate face produced by `Ctx::laterals` for the bevel tooth or tumbling torus/cube may
// hold a fold (normal turnover / cusp curve) inside its domain, but those whose sheet's fin plan
// was refused: those are taken to fold, so the sweep is united and trimmed rather than assembled
// from them, and each is listed below by body, span, face and reason. The list may only shrink: a
// face that joins it fails the test, and a fix that clears one must take it off.
#[test]
fn no_moving_candidate_face_holds_a_fold_inside_it() {
    use crate::math::Point3;
    use crate::primitive::{block as make_block, torus};
    use crate::sweep::solid::moving::{held, stills};

    // 1. Bevel pinion tooth (two perpendicular turns).
    let outer = 15.0 * 5f64.sqrt();
    let r5 = 5f64.sqrt();
    let (g, d) = (
        Vec3::new(2.0 / r5, 0.0, 1.0 / r5),
        Vec3::new(-1.0 / r5, 0.0, 2.0 / r5),
    );
    let half = |u: f64| PI / 2.0 - u * 20f64.to_radians().tan();
    let section = |s: f64| {
        let k = s / outer;
        let pts = [
            crate::math::Vec2::new(-2.5 * k, -half(-2.5) * k),
            crate::math::Vec2::new(2.5 * k, -half(2.5) * k),
            crate::math::Vec2::new(2.5 * k, half(2.5) * k),
            crate::math::Vec2::new(-2.5 * k, half(-2.5) * k),
        ];
        let prof = crate::profile::Profile::polygon(&pts, &["f0", "f1", "f2", "f3"]);
        let plane = Frame::new(g * s, g, d).unwrap();
        crate::loft::Section::new(prof, plane)
    };
    let tooth = crate::loft::loft(
        &[section(outer - 12.0), section(outer + 2.0)],
        true,
        "tooth",
    )
    .unwrap();
    let bevel_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::X,
            from: -60f64.to_radians(),
            to: 60f64.to_radians(),
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: -30f64.to_radians(),
            to: 30f64.to_radians(),
        }),
    );

    // 2. Tumbling torus (near-orthogonal turns).
    let ring = torus(
        &Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        2.0,
        0.3,
        "ring",
    )
    .unwrap();
    let torus_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, -1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, -1.0),
            axis: Vec3::new(0.0, 0.99, 0.141).unit().unwrap(),
            from: 0.0,
            to: 1.0,
        }),
    );

    // 3. Tumbling cube.
    let cube = make_block(
        &Frame::new(Point3::new(1.5, -0.6, -0.6), Vec3::X, Vec3::Y).unwrap(),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap();
    let cube_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    );

    // 4. Hypoid pinion tooth (skew-axis turns).
    let phi = (24.0 / (75.0 - 5.0 * r5)).asin();
    let mut hypoid_tooth = tooth.clone();
    hypoid_tooth.transform(&crate::math::Transform::rotation(
        Point3::ZERO,
        Vec3::Z,
        phi,
    ));
    let hypoid_motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, 12.0, 0.0),
            axis: Vec3::X,
            from: -70f64.to_radians(),
            to: 70f64.to_radians(),
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            from: -70f64.to_radians() * 7.0 / 15.0,
            to: 70f64.to_radians() * 7.0 / 15.0,
        }),
    );

    let mut all_folded = Vec::new();
    let mut doubted: std::collections::BTreeMap<(&str, usize, usize), usize> = Default::default();
    // Which of a face's plans is refused first, and so the reason given, can turn on rounding in
    // the platform's own functions: the faces are pinned, and each reason is one of these.
    let reasons = [
        "along a cusp edge whose rate along its kernel cannot be told from its rounding",
        "along a cusp edge whose rate along its kernel vanishes along it",
        "along a cusp edge that cannot be followed across the span",
        "along a double curve that cannot be followed",
        "at a swallowtail point that cannot be found",
        "where its crossing with the body cannot be followed",
    ];
    for (label, body, motion) in [
        ("bevel_tooth", &tooth, &bevel_motion),
        ("hypoid_tooth", &hypoid_tooth, &hypoid_motion),
        ("tumbling_torus", &ring, &torus_motion),
        ("tumbling_cube", &cube, &cube_motion),
    ] {
        let mut stops = vec![0.0];
        stops.extend(stills(body, motion));
        stops.push(1.0);
        let last = stops.len() - 2;
        let held_at = |tau: f64| {
            body.face_ids()
                .any(|f| held(body, motion, crate::measure::bbox(body).diagonal(), f, tau))
        };
        let ends = (held_at(0.0), held_at(1.0));
        for (i, w) in stops.windows(2).enumerate() {
            let span = Span {
                at: (w[0], w[1]),
                held: (i > 0 || ends.0, i < last || ends.1),
            };
            let mut ctx = Ctx::new(&crate::ctx::Ctx::NONE, body, motion, span, None).unwrap();
            ctx.laterals("test").unwrap();
            for (si, side) in ctx.sides.iter().enumerate() {
                if let Some(why) = &side.doubt {
                    assert!(
                        side.folds,
                        "{label} {i} {si}: a doubted side not taken to fold"
                    );
                    let why = why.trim_start_matches(
                        "a sweep along a motion whose velocity changes on the body, whose swept face folds ",
                    );
                    assert!(
                        reasons.contains(&why),
                        "{label} {i} {si}: taken to fold for a reason not listed: {why}"
                    );
                    *doubted.entry((label, i, side.owner)).or_default() += 1;
                    continue;
                }
                if side.whole && side.folds {
                    let dom = crate::boolean::domain::Domain::new(
                        side.face.surface.clone(),
                        side.face.reversed,
                        side.face.loops.clone(),
                    );
                    all_folded.push((
                        label,
                        i,
                        si,
                        side.owner,
                        side.face.surface.kind(),
                        dom.lo,
                        dom.hi,
                    ));
                }
            }
        }
    }
    assert!(
        all_folded.is_empty(),
        "{} candidate whole faces still hold a fold: {all_folded:#?}",
        all_folded.len()
    );
    // Body, span and the body's face, and how many of its swept faces.
    let listed: std::collections::BTreeMap<(&str, usize, usize), usize> = [
        (("bevel_tooth", 0, 4), 2),
        (("bevel_tooth", 0, 5), 2),
        (("bevel_tooth", 1, 4), 2),
        (("bevel_tooth", 1, 5), 2),
        (("hypoid_tooth", 0, 0), 3),
        (("hypoid_tooth", 0, 1), 1),
        (("hypoid_tooth", 0, 2), 2),
        (("hypoid_tooth", 0, 3), 1),
    ]
    .into_iter()
    .collect();
    assert_eq!(
        doubted, listed,
        "the faces taken to fold where a fin plan was refused"
    );
}
/// A cylinder about z, its middle at (3, 0, 1.5) and its seam turned off the x direction, tumbled:
/// turned about z, and at once about the line along x through (0, 0, 1).
fn tumbled_cylinder() -> (crate::topo::Brep, Motion) {
    let frame = Frame::new(Vec3::new(3.0, 0.0, 0.7), Vec3::Z, Vec3::X).unwrap();
    let mut body = crate::primitive::cylinder(&frame, 0.5, 1.6, "cylinder").unwrap();
    body.transform(&crate::math::Transform::rotation(
        Vec3::new(3.0, 0.0, 1.5),
        Vec3::Z,
        37f64.to_radians(),
    ));
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: 1.0,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, 0.0, 1.0),
            axis: Vec3::X,
            from: 0.0,
            to: 0.7,
        }),
    );
    (body, motion)
}

// Tumbled from where it stands, a ball's center (3, 0, 1.5) starts moving along y, across its axis
// z: its grazing circle then runs through both poles. The ball is turned about its center so its
// axis runs the way its center moves on the whole, where the center moves across it at no instant,
// and is then the same ball, turned again by nothing.
#[test]
fn a_ball_whose_center_starts_moving_across_its_axis_is_turned_to_its_way() {
    let (_, motion) = tumbled_cylinder();
    let center = crate::math::Point3::new(3.0, 0.0, 1.5);
    let frame = Frame::new(center, Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&frame, 0.6, "ball").unwrap();
    let turned = super::seams::turned_off(&ball, &motion).expect("the ball starts across its axis");
    assert!(crate::check::check(&turned).is_empty());
    let (a, b) = (
        crate::measure::volume(&ball),
        crate::measure::volume(&turned),
    );
    assert!((a - b).abs() <= 1e-9 * a, "{a} {b}");
    let f = turned.face_ids().next().unwrap();
    let crate::geom::Surface::Sphere(s) = &turned.face(f).surface else {
        panic!("a ball turned is a ball");
    };
    assert!(s.frame.origin.dist(center) <= 1e-12);
    // The center's velocity at the start, (0, 3 − 0.7·0.5, 0), lies along the new axis's way.
    let w = motion.body_twist(0.0).at(center);
    assert!(
        s.frame.z.dot(w).abs() > 0.5 * w.norm(),
        "{:?} {w:?}",
        s.frame.z
    );
    assert!(super::seams::turned_off(&turned, &motion).is_none());
}

// Tumbled, a cylinder drawn with its seam along x starts tangent to its side all along that seam:
// the velocity at the start, (0, 3.5 − 0.7 (z − 1), 0), lies in the side's tangent plane there. The
// seam is turned off that line, the body left as it is otherwise, and turned once it grazes nowhere
// along its length as the motion starts or stops, so it is not turned again.
#[test]
fn a_seam_the_motion_starts_grazing_along_is_turned_off_it() {
    let (_, motion) = tumbled_cylinder();
    let frame = Frame::new(Vec3::new(3.0, 0.0, 0.7), Vec3::Z, Vec3::X).unwrap();
    let body = crate::primitive::cylinder(&frame, 0.5, 1.6, "cylinder").unwrap();
    let turned = super::seams::turned_off(&body, &motion).expect("the seam grazes as it starts");
    assert!(crate::check::check(&turned).is_empty());
    let (a, b) = (
        crate::measure::volume(&body),
        crate::measure::volume(&turned),
    );
    assert!((a - b).abs() <= 1e-9 * a, "{a} {b}");
    assert!(super::seams::turned_off(&turned, &motion).is_none());
    // Turned already, as `tumbled_cylinder` draws it, its seam is left where it is.
    let (drawn, _) = tumbled_cylinder();
    assert!(super::seams::turned_off(&drawn, &motion).is_none());
}

// The turn about z carries each of the tumbled cylinder's ends within its own plane, so the planes
// an end passes through are those of the turn about the line along x through (0, 0, 1): the planes
// that touch a cylinder about that line, 0.3 in radius for the end at z = 0.7 and 1.3 for the one
// at z = 2.3. That line lies on the body's side of both ends, so each half-space the body fills at
// an instant holds all of that cylinder: where an end grazes a point of it, the end has just held
// it and holds it again. The face each end's grazing line sweeps bounds only what the end's
// outward-moving part sweeps, from within, and lies inside the whole sweep.
#[test]
fn the_ends_of_a_tumbled_cylinder_bound_their_own_sweeps_from_within() {
    let (body, motion) = tumbled_cylinder();
    let span = Span {
        at: (0.0, 1.0),
        held: (false, false),
    };
    let mut ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
    ctx.laterals("test").unwrap();
    let mut ends = std::collections::BTreeSet::new();
    for side in ctx.sides.iter().filter(|s| s.whole && s.edge.is_none()) {
        if matches!(
            ctx.faces[side.owner].surface,
            crate::geom::Surface::Plane(_)
        ) {
            assert!(
                side.inner,
                "an end's swept face is taken to bound the whole"
            );
            ends.insert(side.owner);
        }
    }
    assert_eq!(
        ends.len(),
        2,
        "each end sweeps a face along its grazing line"
    );
}

fn crossed(turn: f64) -> (crate::topo::Brep, Motion) {
    let deg = |x: f64| x.to_radians();
    let frame = Frame::new(crate::math::Point3::new(3.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, 1.0, 0.22, "ring").unwrap();
    let (l, a, h) = (deg(45.0), deg(20.0), std::f64::consts::FRAC_1_SQRT_2);
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: crate::math::Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.7 * deg(-100.0),
            to: 0.7 * deg(100.0),
        }),
        Box::new(Motion::Turn {
            origin: crate::math::Point3::new(0.0, h * l.cos(), h * l.sin()),
            axis: Vec3::new(a.cos(), a.sin() * l.cos(), a.sin() * l.sin()),
            from: turn * deg(-100.0),
            to: turn * deg(100.0),
        }),
    );
    (ring, motion)
}

// The events of the fold search along a segment read the other way: the same roots at the
// mirrored places and the same signs in the reverse order.
fn reversed(events: &[super::roots::Event]) -> Vec<super::roots::Event> {
    use super::roots::Event;
    events
        .iter()
        .rev()
        .map(|e| match *e {
            Event::Root(s) => Event::Root(1.0 - s),
            sign => sign,
        })
        .collect()
}

fn same_events(a: &[super::roots::Event], b: &[super::roots::Event]) -> bool {
    use super::roots::Event;
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| match (x, y) {
            (Event::Root(x), Event::Root(y)) => (x - y).abs() < 1e-9,
            _ => x == y,
        })
}

// The two forms of the fold invariant, `G` of `F` and of `F̃` toward a held end, never take
// opposite proved signs over a piece of a segment: checked over 64 pieces of it.
fn forms_agree(map: &CharMap, q0: crate::math::Vec2, q1: crate::math::Vec2) -> bool {
    use super::roots::Bound;
    use crate::sweep::solid::funnel::iv::Iv;
    let g = super::roots::bounds_along(map, q0, q1);
    (0..64).all(|i| {
        let s = Iv::new(i as f64 / 64.0, (i + 1) as f64 / 64.0);
        let signs: Vec<bool> = g
            .over(s)
            .iter()
            .filter(|b| !b.v.holds_zero())
            .map(|b| b.v.lo > 0.0)
            .collect();
        signs.windows(2).all(|w| w[0] == w[1])
    })
}

// The rolling cones' box of `grazing_curves_run_on_to_a_span_end_where_faces_stand_still`, held
// at `τ = 0.5`, at the upper end of the span before it and the lower end of the span after: only
// the faces the motion holds in their own surfaces there read `F̃` toward that end, and their
// rates vanish all over them at it. Along sides of their planes from the held end into the span,
// read either way, the search finds the same roots and signs, its two forms never at odds.
#[test]
fn a_fold_search_toward_a_held_end_reads_alike_either_way_and_only_where_the_face_is_held() {
    use crate::math::Vec2;
    use crate::sweep::solid::funnel::iv::D;
    let g = Vec3::new(2.0, 0.0, 1.0).unit().unwrap();
    let d = Vec3::new(-1.0, 0.0, 2.0).unit().unwrap();
    let frame = Frame::new(g * 25.0 - d * 2.0 - Vec3::Y * 1.5, g, d).unwrap();
    let body = block(&frame, Vec3::new(4.0, 3.0, 10.0), "tooth").unwrap();
    let a = PI / 18.0;
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::X,
            from: -a,
            to: a,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::ZERO,
            axis: Vec3::Z,
            from: -a / 2.0,
            to: a / 2.0,
        }),
    );
    let mut checked = [0; 2];
    for (at, held, end) in [
        ((0.0, 0.5), (false, true), 1),
        ((0.5, 1.0), (true, false), 0),
    ] {
        let span = Span { at, held };
        let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
        let tau_e = if end == 0 { at.0 } else { at.1 };
        let inside = if end == 0 { at.0 + 0.2 } else { at.1 - 0.2 };
        let mut unheld = 0;
        for f in 0..ctx.faces.len() {
            if ctx.faces[f].still {
                continue;
            }
            let holds = super::held(&body, &motion, ctx.size, ctx.faces[f].id, tau_e);
            for map in CharMap::of(&ctx, f, None).unwrap() {
                let ends = map.still_ends();
                assert_eq!(ends[1 - end], None, "face {f}");
                assert_eq!(ends[end], holds.then_some(tau_e), "face {f}");
                if !holds {
                    unheld += 1;
                    continue;
                }
                // Held: the rate vanishes over the face at the end, to rounding.
                let face = &ctx.faces[f];
                let surface = &face.surface;
                let tw = super::roots::Twist::of(&motion, D::constant(tau_e), Vec3::ZERO).unwrap();
                for i in 0..=4 {
                    for j in 0..=4 {
                        let u = face.dom.lo.x + (face.dom.hi.x - face.dom.lo.x) * i as f64 / 4.0;
                        let v = face.dom.lo.y + (face.dom.hi.y - face.dom.lo.y) * j as f64 / 4.0;
                        let p = super::roots::Patch::of(surface, D::constant(u), D::constant(v))
                            .unwrap();
                        let rate = super::roots::rates(&p, &tw, false).f.v;
                        assert!(
                            rate.lo.abs().max(rate.hi.abs()) < 1e-9,
                            "face {f}: {rate:?}"
                        );
                    }
                }
                let (lo, hi) = map.range();
                for k in 1..4 {
                    let y = lo + (hi - lo) * k as f64 / 4.0;
                    let (q0, q1) = (Vec2::new(tau_e, y), Vec2::new(inside, lo + (hi - lo) * 0.5));
                    if map.uv_at(q0).is_none() || map.uv_at(q1).is_none() {
                        continue;
                    }
                    let there = super::roots::on_segment(&map, q0, q1).unwrap();
                    let back = super::roots::on_segment(&map, q1, q0).unwrap();
                    assert!(same_events(&there, &reversed(&back)), "{there:?} {back:?}");
                    assert!(forms_agree(&map, q0, q1) && forms_agree(&map, q1, q0));
                    checked[end] += 1;
                }
            }
        }
        assert!(unheld > 0);
    }
    assert!(checked[0] >= 4 && checked[1] >= 4, "{checked:?}");
}

// The crossed ring turned the other way, over the span from `τ = 0.75` to `0.84`, short of where
// it grazes along a whole meridian: along the side of each torus plane at `0.75` the search finds
// each place where the cusp function changes sign, as a fine scan of it in floating point sees
// them, and no other; among them two close together that a sampled search reads as none.
#[test]
fn a_fold_search_along_the_reversed_crossing_finds_each_change_of_sign() {
    use super::roots::Event;
    use crate::math::Vec2;
    let (ring, motion) = crossed(-1.0);
    let span = Span {
        at: (0.75, 0.84),
        held: (false, false),
    };
    let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &ring, &motion, span, None).unwrap();
    let mut most = 0;
    for f in 0..ctx.faces.len() {
        for map in CharMap::of(&ctx, f, None).unwrap() {
            let (lo, hi) = map.range();
            let (q0, q1) = (Vec2::new(0.75, lo), Vec2::new(0.75, hi));
            let events = super::roots::on_segment(&map, q0, q1).unwrap();
            let found: Vec<f64> = events
                .iter()
                .filter_map(|e| match e {
                    Event::Root(s) => Some(*s),
                    Event::Sign(_) => None,
                })
                .collect();
            let sheet = super::tails::Sheet::new(&map);
            let n = 1 << 14;
            let mut seen = Vec::new();
            let mut last: Option<f64> = None;
            for i in 0..=n {
                let s = i as f64 / n as f64;
                let Some((c, _)) = sheet.cusp(q0.lerp(q1, s)) else {
                    continue;
                };
                if let Some(l) = last
                    && (l < 0.0) != (c < 0.0)
                {
                    seen.push(s);
                }
                last = Some(c);
            }
            assert_eq!(found.len(), seen.len(), "{found:?} {seen:?}");
            for (a, b) in found.iter().zip(&seen) {
                assert!((a - b).abs() <= 1.0 / n as f64, "{found:?} {seen:?}");
            }
            most = most.max(found.len());
        }
    }
    assert!(most >= 4, "{most}");
}

// The crossing of the sheet with the face at each end of `ctx`'s span, its function `C` the sheet's
// distance from the face over `w²`, read by quadrature of the distance's second derivatives near the
// end line and directly further in. Each check is held to the error it carries: the readings agree
// where they hand over to the quotient's rounding there and the rule's own; the end line's jet and
// the quadrature agree to the trapezoid rule's error, read from the rates themselves; and the
// curvature read a hundred-thousandth apart is the curvature read further apart, to that reading's
// error and rounding over its step's square, through the band where the quotient lost the places'
// rounding over `w²`.
fn crossing_reads_smoothly(ctx: &Ctx, map: &CharMap) {
    use super::tails::{NEAR, Sheet, cap_crossing};
    let eps = f64::EPSILON;
    let sheet = Sheet::new(map);
    for (end, tau) in [(0.0, ctx.span.0), (1.0, ctx.span.1)] {
        let cross = cap_crossing(&sheet, ctx.pose(tau), end);
        // At `w` in from the end line: `C`, its rate along `w` and its rate along `x`.
        let inward = if end == 0.0 { 1.0 } else { -1.0 };
        let at = |w: f64, x: f64| {
            let (v, g) = cross(&[end + inward * w, x]).unwrap();
            (v[0], inward * g[0][0], g[0][1])
        };
        for k in 0..16 {
            let x = (k as f64 + 0.5) / 16.0;
            let c = at(0.0, x).0;
            // The rounding the rule's reading carries, relative to its size: its integrand, second
            // derivatives of a distance read by jets from places near unit size, carries some six
            // hundred times rounding.
            let rule = |v: f64| 1e3 * eps * (1.0 + v.abs());
            // Where the readings hand over: the quotient loses the places' rounding over `w²`,
            // and its rate over `w³`.
            let places = ctx.size;
            let (inner, outer) = (at(NEAR - 1e-12, x), at(NEAR, x));
            let gap = 1e-12 * (1.0 + outer.1.abs());
            assert!(
                (inner.0 - outer.0).abs()
                    <= rule(outer.0) + 16.0 * eps * places / (NEAR * NEAR) + gap,
                "{end} {x} {inner:?} {outer:?}"
            );
            // The rates: the two readings have been seen to part by up to three parts in ten
            // thousand million, more than either's rounding and not yet explained (two rules agree
            // with each other there), and far less than a Newton step or a tangent minds.
            for (a, b) in [(inner.1, outer.1), (inner.2, outer.2)] {
                assert!(
                    (a - b).abs() <= 1e-9 * (1.0 + b.abs()),
                    "{end} {x} {inner:?} {outer:?}"
                );
            }
            // The trapezoid rule from the end line's jet, against its error `−w³·C‴/12`, `C‴` read
            // from the rates at the end line, halfway and at `w`, taken twice for the next order,
            // and the readings' rounding. A wrong value or rate at the end line would stand off by
            // far more.
            let edge = at(0.0, x);
            let w = 1e-3;
            let (mid, far) = (at(0.5 * w, x), at(w, x));
            let third = (far.1 - 2.0 * mid.1 + edge.1) / (0.25 * w * w);
            let residual = far.0 - edge.0 - 0.5 * w * (edge.1 + far.1);
            let bound = 2.0 * w.powi(3) * third.abs() / 12.0 + 4.0 * rule(c) + w * rule(edge.1);
            assert!(residual.abs() <= bound, "{end} {x} {residual} {bound}");
            // The curvature, centred: a hundred-thousandth apart against five times that, whose
            // own error is `h²·C⁗/12`, `C⁗` read from the same places.
            let f = |w: f64| at(w, x).0;
            let second = |w: f64, h: f64| (f(w - h) - 2.0 * f(w) + f(w + h)) / (h * h);
            for w in [1.5e-4, 1e-3, 5e-3] {
                let (hf, hc) = (1e-5, 5e-5);
                let (fine, coarse) = (second(w, hf), second(w, hc));
                let fourth = (f(w - 2.0 * hc) - 4.0 * f(w - hc) + 6.0 * f(w) - 4.0 * f(w + hc)
                    + f(w + 2.0 * hc))
                    / hc.powi(4);
                let bound = hc * hc * fourth.abs() / 12.0 * 2.0
                    + 4.0 * rule(f(w)) / (hf * hf)
                    + 16.0 * rule(f(w)) / (hc * hc);
                assert!(
                    (fine - coarse).abs() <= bound,
                    "{end} {x} {w} {fine} {coarse} {bound}"
                );
            }
        }
    }
}

// The ring turned about two skew lines, over the last quarter of its motion but a hundredth: its
// sheets fold, and the crossing of one with the ring where the span starts leaves the end line
// bending sharply. Its crossings read smoothly from both end lines, and every plane's fins are
// planned, none refused. The ring turned the other way about the second line over the whole
// motion, four times the span and so each derivative in the scaled plane four times the more per
// order, reads as smoothly.
#[test]
fn a_crossing_with_the_face_at_a_span_end_reads_smoothly_from_its_end_line() {
    for (turn, at) in [(1.0, (0.76, 1.0)), (-1.0, (0.0, 0.5))] {
        let (ring, motion) = crossed(turn);
        let span = Span {
            at,
            held: (false, false),
        };
        let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &ring, &motion, span, None).unwrap();
        let mut planned = 0;
        for f in 0..ctx.faces.len() {
            for map in CharMap::of(&ctx, f, None).unwrap() {
                crossing_reads_smoothly(&ctx, &map);
                let sheet = super::tails::Sheet::new(&map);
                if turn == 1.0 && !sheet.roots_along(span.at.0, 2048).is_empty() {
                    assert!(super::fins::plan(&ctx, &map, f).unwrap().is_some());
                    planned += 1;
                }
            }
        }
        assert!(turn != 1.0 || planned >= 2, "{planned}");
    }
}

/// The links of a unit-high strip two wide, counter-clockwise from (0, 0) through its corners 0 to
/// 3, then `chords`, each as its ends and points.
/// A chord's ends and points.
type StripChord<'a> = (usize, usize, &'a [(f64, f64)]);

fn strip_with(chords: &[StripChord]) -> Vec<super::graph::Link> {
    use crate::math::Vec2;
    let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)];
    let mut links: Vec<super::graph::Link> = (0..4)
        .map(|k| {
            let (a, b): ((f64, f64), (f64, f64)) = (corners[k], corners[(k + 1) % 4]);
            super::graph::Link {
                a: k,
                b: (k + 1) % 4,
                pts: (0..=4)
                    .map(|i| {
                        let t = f64::from(i) / 4.0;
                        Vec2::new(a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)
                    })
                    .collect(),
            }
        })
        .collect();
    for &(a, b, pts) in chords {
        links.push(super::graph::Link {
            a,
            b,
            pts: pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect(),
        });
    }
    links
}

/// The links of each region, each region's sorted, and the regions in order.
fn links_of(regions: &[super::graph::Region]) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = regions
        .iter()
        .map(|r| {
            let mut v: Vec<usize> = r.loops.iter().flatten().map(|e| e.0).collect();
            v.sort_unstable();
            v
        })
        .collect();
    out.sort();
    out
}

// A chord from corner 2 to corner 3 that leaves each tangentially to the side between them and
// runs just outside it near both, as a crossing with the body leaves a cusp edge's ends on the
// grazing curve, closer to that curve than its polyline: the chord's ends alone split the strip,
// into the lens between it and that side and the rest.
#[test]
fn a_chord_tangent_to_a_face_side_at_its_ends_splits_the_face_by_its_ends() {
    let chord: &[(f64, f64)] = &[
        (2.0, 1.0),
        (1.9, 1.001),
        (1.0, 0.8),
        (0.1, 1.001),
        (0.0, 1.0),
    ];
    let links = strip_with(&[(2, 3, chord)]);
    let regions = super::fins::split_by_ends(&links, 4, 4).expect("split by its ends");
    assert_eq!(links_of(&regions), vec![vec![0, 1, 3, 4], vec![2, 4]]);
}

// Two chords joined at a node inside the strip run from corner 1 to corner 3 as one cut.
#[test]
fn chords_joined_inside_a_face_split_it_as_one_cut() {
    let one: &[(f64, f64)] = &[(2.0, 0.0), (1.0, 0.5)];
    let two: &[(f64, f64)] = &[(1.0, 0.5), (0.0, 1.0)];
    let links = strip_with(&[(1, 4, one), (4, 3, two)]);
    let regions = super::fins::split_by_ends(&links, 4, 4).expect("split by its ends");
    assert_eq!(links_of(&regions), vec![vec![0, 3, 4, 5], vec![1, 2, 4, 5]]);
}

// Three chords meeting at a node inside the strip make no single cut from side to side: they are
// left to the parameter graph.
#[test]
fn chords_meeting_three_at_a_node_inside_a_face_are_not_split_by_their_ends() {
    let one: &[(f64, f64)] = &[(2.0, 0.0), (1.0, 0.5)];
    let two: &[(f64, f64)] = &[(1.0, 0.5), (0.0, 1.0)];
    let three: &[(f64, f64)] = &[(1.0, 0.5), (2.0, 1.0)];
    let links = strip_with(&[(1, 4, one), (4, 3, two), (4, 2, three)]);
    assert!(super::fins::split_by_ends(&links, 4, 4).is_none());
}

// A cube 1.2 on a side about (3, 0, 1.5), turned about z through (2, 0, 0) by ±70° and at once
// about a line through (0, ½, ½) leaning 20° off x by ±100°. Its faces' sheets are planes' sweeps,
// which run past each face's sides, where a cusp edge's end on an end line can lie off the face;
// and its sheets' fits stray about their tolerance over long stretches. Every side over each span
// is made.
#[test]
fn a_cube_turned_about_two_skew_lines_has_each_side_made() {
    use crate::math::Point3;
    use crate::sweep::solid::moving::{held, stills};
    let d = 100f64.to_radians();
    let (l, a, h) = (
        45f64.to_radians(),
        20f64.to_radians(),
        std::f64::consts::FRAC_1_SQRT_2,
    );
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: -0.7 * d,
            to: 0.7 * d,
        }),
        Box::new(Motion::Turn {
            origin: Point3::new(0.0, h * l.cos(), h * l.sin()),
            axis: Vec3::new(a.cos(), a.sin() * l.cos(), a.sin() * l.sin()),
            from: -d,
            to: d,
        }),
    );
    let cube = block(
        &Frame::WORLD.translated(Vec3::new(2.4, -0.6, 0.9)),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap();
    let mut stops = vec![0.0];
    stops.extend(stills(&cube, &motion));
    stops.push(1.0);
    let last = stops.len() - 2;
    let held_at = |tau: f64| {
        cube.face_ids().any(|f| {
            held(
                &cube,
                &motion,
                crate::measure::bbox(&cube).diagonal(),
                f,
                tau,
            )
        })
    };
    let ends = (held_at(0.0), held_at(1.0));
    for (i, w) in stops.windows(2).enumerate() {
        let span = Span {
            at: (w[0], w[1]),
            held: (i > 0 || ends.0, i < last || ends.1),
        };
        let mut ctx = Ctx::new(&crate::ctx::Ctx::NONE, &cube, &motion, span, None).unwrap();
        ctx.laterals("test").unwrap();
    }
}

// A ball 5 from the z axis turned half a turn about it while it slides 25 along x: in the ball's
// own frame its center's way turns more than its axis's cone holds. The stretches the motion is
// cut into run end to end over the whole of it, each ball is the same ball about another axis,
// and at a thousand instants of each stretch the center's way lies within the cone about that
// stretch's axis: what the bounds proved, read here from the motion itself. A ball slid straight
// along its axis has one way throughout and is left alone.
#[test]
fn a_balls_stretches_each_keep_its_centers_way_within_the_cone_about_its_axis() {
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: crate::math::Point3::ZERO,
            axis: Vec3::Z,
            from: 0.0,
            to: PI,
        }),
        Box::new(Motion::Slide(Vec3::new(25.0, 0.0, 0.0))),
    );
    let center = crate::math::Point3::new(5.0, 0.0, 0.0);
    let ball = crate::primitive::sphere(
        &Frame::WORLD.translated(center - crate::math::Point3::ZERO),
        1.0,
        "ball",
    )
    .unwrap();
    let parts = super::seams::ball_spans(&ball, &motion).expect("the way leaves the axis's cone");
    assert!(parts.len() > 1);
    assert_eq!(parts[0].0.0, 0.0);
    assert_eq!(parts[parts.len() - 1].0.1, 1.0);
    for w in parts.windows(2) {
        assert_eq!(w[0].0.1, w[1].0.0);
    }
    for ((lo, hi), turned) in &parts {
        let f = turned.face_ids().next().unwrap();
        let crate::geom::Surface::Sphere(s) = &turned.face(f).surface else {
            panic!("a ball turned is a ball");
        };
        assert!(s.frame.origin.dist(center) <= 1e-12);
        for k in 0..=1000 {
            let way = motion
                .body_twist(lo + (hi - lo) * k as f64 / 1000.0)
                .at(center);
            assert!(s.frame.z.dot(way) >= 0.5 * way.norm(), "{lo} {hi} {k}");
        }
    }
    let slid = Motion::Slide(Vec3::new(0.0, 0.0, 7.0));
    assert!(super::seams::ball_spans(&ball, &slid).is_none());
}

// The round of an upright mill grazes along two whole meridians throughout a flat path, and is
// tangent to the flat below it, which does not sweep. Leaning, or as a whole ring, or where the path
// climbs, more of it grazes, or less.
#[test]
fn an_upright_round_grazes_along_two_meridians_throughout() {
    use crate::geom::{BSpline, Curve, Torus};
    let along = |z: f64| {
        let points = vec![
            Vec3::ZERO,
            Vec3::new(4.0, 1.0, 0.0),
            Vec3::new(5.0, 5.0, z),
            Vec3::new(2.0, 8.0, z),
        ];
        let knots = crate::sweep::solid::trim::tests::cubic_knots(&[]);
        Motion::Along {
            path: Curve::BSpline(BSpline::new(3, knots, points).unwrap()),
            range: (0.0, 1.0),
            up: Vec3::Z,
        }
    };
    let round = |lean: f64| {
        let axis = Vec3::new(lean.sin(), 0.0, lean.cos());
        Torus {
            frame: Frame::new(Vec3::ZERO, axis, Vec3::Y).unwrap(),
            major: 1.4,
            minor: 0.4,
        }
    };
    let quarter = (-0.5 * PI, 0.0);
    let taken = |t: &Torus, vs, z| super::whole::meridians(t, vs, &along(z)).is_some();
    assert!(taken(&round(0.0), quarter, 0.0));
    assert!(!taken(&round(0.4), quarter, 0.0));
    assert!(!taken(&round(0.0), quarter, 1.0));
    assert!(!taken(&round(0.0), (0.0, 2.0 * PI), 0.0));
    assert!(!taken(&round(0.0), (-0.75 * PI, 0.0), 0.0));
}

#[test]
fn a_thread_edge_in_mesh_is_searched_for_crossings_of_its_sheet() {
    use crate::boolean::csi::curve_distance;
    use crate::boolean::fold::{Bezier, Known, Part, crossings};
    use crate::geom::{Curve, Surface};
    use crate::math::{Aabb, Point3, Vec2};
    use crate::tol;
    // A thread's edge, a helix of radius 9.4 and 0.8 a radian about the line y = 26, z = 0 along x,
    // turned by q.x about that line and by -q.x/24 about the z axis; q.y is the place along x.
    let (far, radius, rise, teeth) = (26.0f64, 9.4f64, 0.8, 24.0);
    // Where the edge at x = 0 moves along itself: there y = 0.8 * 24 = 19.2.
    let still = ((rise * teeth - far) / radius).acos();
    let map = |q: Vec2| {
        let (sin, cos) = (still + q.x + q.y / rise).sin_cos();
        let (x, y) = (q.y, far + radius * cos);
        let (s, c) = (q.x / teeth).sin_cos();
        Point3::new(c * x + s * y, c * y - s * x, radius * sin)
    };
    let (lo, hi) = (Vec2::new(-0.2, -0.5), Vec2::new(0.5, 0.0));
    let sheet = super::fit::surface(&map, lo, hi, 20.0, &|_, _| true, &[], &[]).unwrap();
    let Surface::Nurbs(net) = &sheet else {
        panic!("a spline sheet")
    };
    // The path of the thread's end at x = 0 over a tenth of a radian, an edge on the sheet, asked
    // for as `Work::sheet_hits` asks.
    let own = net.iso_curve(false, 0.0);
    for offset in [0.0, 1e-10, 4e-9] {
        let beside = own
            .control_points()
            .iter()
            .map(|&p| p + Vec3::Z * offset)
            .collect();
        let edge = Curve::Nurbs(Box::new(
            crate::geom::NurbsCurve::new(own.degree(), own.knots().to_vec(), beside, None).unwrap(),
        ));
        for range in [
            (0.0, 0.1),
            (0.0, 1.3e-6),
            (0.0, 1e-4),
            (0.0, 0.01),
            (0.05, 0.1),
        ] {
            let near = edge.bbox(range.0, range.1);
            let on_edge = Part {
                patch: &|b: &Bezier| {
                    let bb: Aabb = b.bbox();
                    (0..3).all(|k| {
                        bb.min[k] <= near.max[k] + tol::LINEAR
                            && near.min[k] - tol::LINEAR <= bb.max[k]
                    }) && curve_distance(&edge, range, bb.center()).0
                        <= 0.5 * bb.diagonal() + tol::LINEAR
                },
                at: &|uv: Vec2| {
                    curve_distance(&edge, range, sheet.eval(uv.x, uv.y)).0 <= tol::LINEAR
                },
                curve: Some((&edge, range)),
                plane: None,
            };
            let in_face = Part {
                patch: &|_: &Bezier| true,
                at: &|_: Vec2| true,
                curve: None,
                plane: None,
            };
            let found = crossings(net, &on_edge, &in_face, true, &|_, _| Known::Open);
            // Seen from the thread, a point of the edge turns about the z axis and is nearest the line y = 26
            // where it starts, so it is at the helix's radius then only: the sheet meets it nowhere else.
            assert!(
                found.as_ref().is_ok_and(Vec::is_empty),
                "{range:?} at offset {offset}: {found:?}"
            );
        }
    }
}

// Six boxes of a funnel, all solved along v. The first two rise and share a side: one curve. The
// third falls, and though it touches both it is another. The fourth and fifth rise again a turn
// further up, apart from the first two, and meet along an edge: a third curve. The sixth rises a
// period of u from the first: on a plane it is a curve of its own, and on a cylinder, which closes
// along u, it is the first curve come round the seam.
#[test]
fn sheets_of_one_sense_whose_boxes_meet_are_one_curve() {
    use crate::geom::{Cylinder, Plane, Surface};
    use crate::sweep::solid::funnel::{Chart, Funnel, Sheet};
    use std::f64::consts::TAU;
    let sheet = |lo: [f64; 3], hi: [f64; 3], rising: bool| Sheet {
        chart: Chart::Own,
        lo,
        hi,
        along: 1,
        rising,
        steepest: true,
    };
    let found = Funnel {
        sheets: vec![
            sheet([0.0, 0.0, 0.0], [1.0, 1.0, 0.5], true),
            sheet([1.0, 0.5, 0.0], [2.0, 1.5, 0.5], true),
            sheet([0.0, 1.0, 0.0], [2.0, 3.0, 0.5], false),
            sheet([0.0, 4.0, 0.0], [1.0, 5.0, 0.5], true),
            sheet([1.0, 4.5, 0.5], [2.0, 5.0, 1.0], true),
            sheet([5.5, 0.0, 0.0], [TAU, 1.0, 0.5], true),
        ],
    };
    let flat = Surface::Plane(Plane {
        frame: Frame::WORLD,
    });
    assert_eq!(super::parts(&found, &flat), [0, 0, 1, 2, 2, 3]);
    let round = Surface::Cylinder(Cylinder {
        frame: Frame::WORLD,
        radius: 1.0,
    });
    assert_eq!(super::parts(&found, &round), [0, 0, 1, 2, 2, 0]);
}

/// The half toward +y of a drum of radius 1 about the line through (3, 0, 0.7) along z, 1.6
/// high, its round side the spline surface the extrusion of the whole rim is, over a wider span
/// of its rulings than the side holds: the spline runs on past the side every way.
fn spline_drum() -> crate::topo::Brep {
    use crate::geom::NurbsCurve;
    use crate::math::Point3;
    use crate::profile::{NamedSegment, Profile, Segment};
    let (pts, w, knots) = crate::sweep::solid::funnel::tests::circle9();
    let ctrl = pts.map(|(x, y)| Vec3::X * x + Vec3::Y * y).to_vec();
    let curve = NurbsCurve::new(2, knots, ctrl, Some(w.to_vec())).unwrap();
    let rim = Profile::outline(vec![NamedSegment::new(
        Segment::Nurbs {
            curve,
            reversed: false,
        },
        "rim",
    )]);
    let at = Frame::WORLD.translated(Vec3::new(3.0, 0.0, 0.7));
    let whole = crate::sweep::extrude(&rim, &at, 1.6, "d").unwrap();
    let mut drum = crate::boolean::split(&whole, Point3::new(3.0, 0.0, 0.0), Vec3::Y)
        .unwrap()
        .0;
    let wide = (
        crate::math::Vec2::new(0.0, -1.0),
        crate::math::Vec2::new(1.0, 2.6),
    );
    let side = drum
        .face_ids()
        .find_map(|f| {
            crate::sweep::solid::funnel::spline_form(&drum.face(f).surface, wide).map(|n| (f, n))
        })
        .expect("the drum has a side");
    drum.face_mut(side.0).surface = crate::geom::Surface::Nurbs(Box::new(side.1));
    drum
}

// Tumbled, the half drum's round side grazes along a curve that leaves it through the end of
// its arc. Past the instant it leaves, and a little past the span's instants, the curve is still
// read: where the spline runs on past the side, at the rate's zero there, the same curve carried
// on.
#[test]
fn a_solved_curve_is_carried_on_past_where_its_face_holds_it() {
    let (_, motion) = tumbled_cylinder();
    let body = spline_drum();
    let span = Span {
        at: (0.0, 1.0),
        held: (false, false),
    };
    let ctx = Ctx::new(&crate::ctx::Ctx::NONE, &body, &motion, span, None).unwrap();
    let (mut solved, mut past, mut beside) = (0, 0, 0);
    for f in 0..ctx.faces.len() {
        if ctx.faces[f].graph.is_none() {
            continue;
        }
        let face = &ctx.faces[f];
        let (lo, hi) = (face.dom.lo, face.dom.hi);
        let zero = |tau: f64, uv: crate::math::Vec2| {
            let way = ctx.twist(tau).at(face.surface.eval(uv.x, uv.y));
            face.surface.normal(uv.x, uv.y).dot(way).abs() <= 1e-9 * way.norm()
        };
        for map in CharMap::of(&ctx, f, None).unwrap() {
            solved += 1;
            let (a, b) = map.bounds();
            let n = 60;
            for i in 0..=n {
                for j in 0..=n {
                    let q = a.lerp(b, i as f64 / n as f64);
                    let q = crate::math::Vec2::new(q.x, a.y + (b.y - a.y) * j as f64 / n as f64);
                    let Some(uv) = map.uv_at(q) else { continue };
                    assert!(zero(q.x, uv), "{q:?} {uv:?}");
                    if uv.x < lo.x || uv.x > hi.x || uv.y < lo.y || uv.y > hi.y {
                        past += 1;
                    }
                }
                // A little past the plane's own sides.
                let x = a.y + (b.y - a.y) * i as f64 / n as f64;
                for q in [
                    crate::math::Vec2::new(a.x - 1e-7, x),
                    crate::math::Vec2::new(b.x + 1e-7, x),
                ] {
                    if let Some(uv) = map.uv_at(q) {
                        assert!(zero(q.x, uv), "{q:?} {uv:?}");
                        beside += 1;
                    }
                }
            }
        }
    }
    assert!(solved > 0 && past > 0 && beside > 0);
}
