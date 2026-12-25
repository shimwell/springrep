//! Bodies translated along a path without turning ([`Motion::Translate`]), alone and after turns.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use super::{assert_same_solid, rel};
use crate::{
    check,
    geom::{BSpline, Circle, Curve, Line, NurbsCurve},
    math::{Frame, Point3, Vec3},
    measure,
    primitive::{block, cylinder, sphere},
    sweep::{Motion, solid},
    topo::Brep,
};

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::WORLD.translated(Vec3::new(x, y, z))
}

/// Round a circle of radius `r` about `center` in the plane across `z`, `x` where its angle is none.
fn round(center: Point3, (z, x): (Vec3, Vec3), r: f64, range: (f64, f64)) -> Motion {
    let frame = Frame::new(center, z, x).unwrap();
    Motion::Translate {
        path: Curve::Circle(Circle { frame, radius: r }),
        range,
    }
}

fn level(r: f64, range: (f64, f64)) -> Motion {
    round(Point3::ZERO, (Vec3::Z, Vec3::X), r, range)
}

fn bezier(ctrl: &[[f64; 3]]) -> Motion {
    let p = ctrl.len() - 1;
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let ctrl = ctrl.iter().map(|c| Vec3::new(c[0], c[1], c[2])).collect();
    Motion::Translate {
        path: Curve::BSpline(BSpline::new(p, knots, ctrl).unwrap()),
        range: (0.0, 1.0),
    }
}

fn turn(origin: Point3, axis: Vec3, to: f64) -> Motion {
    Motion::Turn {
        origin,
        axis,
        from: 0.0,
        to,
    }
}

fn then(a: Motion, b: Motion) -> Motion {
    Motion::Then(Box::new(a), Box::new(b))
}

/// A slab with a post on one corner of it: each level slice of it is a rectangle, `3 × 2` to the height
/// 1 and `1 × 1` on to 2.
fn slab_and_post() -> Brep {
    let slab = block(&Frame::WORLD, Vec3::new(3.0, 2.0, 1.0), "slab").unwrap();
    let post = block(&Frame::WORLD, Vec3::new(1.0, 1.0, 2.0), "post").unwrap();
    crate::boolean::union(&slab, &post).unwrap()
}

fn holds(b: &Brep, area: f64, volume: f64) {
    assert_eq!(check::check(b), []);
    let (a, v) = measure::area_and_volume(b);
    assert!(rel(v, volume) < 1e-8, "volume {v} against {volume}");
    assert!(rel(a, area) < 1e-8, "area {a} against {area}");
}

// A ball translated round an arc sweeps a sector of a torus with half a ball at each end, whichever way
// the arc's plane lies to the ball's axis, and round the whole circle the torus. Along a conic
// written as a rational spline, whose speed changes, it is the same.
#[test]
fn a_ball_translated_round_an_arc_is_a_sector_of_a_torus() {
    let (r, big) = (1.0, 5.0);
    let ball = sphere(&at(1.0, 2.0, 3.0), r, "ball").unwrap();
    let sector = |angle: f64| {
        let long = big * angle;
        let area = 2.0 * PI * r * long + 4.0 * PI * r * r;
        (area, PI * r * r * long + 4.0 / 3.0 * PI * r.powi(3))
    };
    for (z, x) in [(Vec3::Z, Vec3::X), (Vec3::Y, Vec3::X)] {
        let range = (0.3, 1.2);
        let b = solid(&ball, &round(Point3::ZERO, (z, x), big, range), "sw").unwrap();
        let (area, volume) = sector(range.1 - range.0);
        holds(&b, area, volume);
        // Every point of the body traces a copy of the path, the ball's center too.
        let c = Point3::new(1.0, 2.0, 3.0);
        let y = z.cross(x);
        let on = |t: f64| (x * t.cos() + y * t.sin()) * big;
        let far = c + (on(range.1) - on(range.0));
        let rays = crate::rays::Rays::new(&b).unwrap();
        assert_eq!(rays.holds(far), Some(true));
        assert_eq!(
            rays.holds(far + (far - c).unit().unwrap() * 1.1),
            Some(false)
        );
    }
    let quarter = NurbsCurve::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        [(big, 0.0), (big, big), (0.0, big)]
            .map(|(x, y)| Point3::new(x, y, 0.0))
            .to_vec(),
        Some(vec![1.0, 0.5f64.sqrt(), 1.0]),
    );
    let path = Curve::Nurbs(Box::new(quarter.unwrap()));
    let range = (0.0, 1.0);
    let b = solid(&ball, &Motion::Translate { path, range }, "sw").unwrap();
    let (area, volume) = sector(FRAC_PI_2);
    holds(&b, area, volume);
    let b = solid(&ball, &level(big, (0.0, TAU)), "sw").unwrap();
    let round = 2.0 * PI * big;
    holds(&b, round * 2.0 * PI * r, round * PI * r * r);
}

/// The area and the perimeter of what a rectangle `a` by `b` along x and y sweeps, translated round a
/// quarter of a circle of radius `r` from its x to its y: the path goes neither way back, so its
/// leading sides sweep `b·r` and `a·r` besides the rectangle, and round it lie the paths of two of
/// its corners and each of its sides once.
fn quarter_round(a: f64, b: f64, r: f64) -> (f64, f64) {
    (a * b + (a + b) * r, 2.0 * r * FRAC_PI_2 + 2.0 * (a + b))
}

// A box translated round a quarter of a circle in the plane of its base: over the region its base sweeps.
#[test]
fn a_box_translated_round_an_arc_is_the_prism_over_what_its_base_sweeps() {
    let (size, r) = (Vec3::new(1.0, 2.0, 3.0), 5.0);
    let cube = block(&at(-0.5, 0.3, 0.2), size, "box").unwrap();
    let b = solid(&cube, &level(r, (0.0, FRAC_PI_2)), "sw").unwrap();
    let (area, edge) = quarter_round(size.x, size.y, r);
    holds(&b, 2.0 * area + edge * size.z, area * size.z);
}

// Bodies that are not convex, translated round the same arc. Of the slab and post each level slice sweeps
// what its own rectangle does, the post's inside the slab's. A box's bore along z is passed over whole
// by the box beside it, at the start and at the end, so it sweeps what the box does.
#[test]
fn bodies_that_are_not_convex_translated_round_an_arc() {
    let (r, arc) = (5.0, level(5.0, (0.0, FRAC_PI_2)));
    let b = solid(&slab_and_post(), &arc, "sw").unwrap();
    let ((slab, round), (post, about)) = (quarter_round(3.0, 2.0, r), quarter_round(1.0, 1.0, r));
    holds(&b, 2.0 * slab + round + about, slab + post);

    let size = Vec3::new(1.0, 2.0, 3.0);
    let cube = block(&at(-0.5, 0.3, 0.2), size, "box").unwrap();
    let hole = cylinder(&at(0.0, 1.3, 0.0), 0.3, 4.0, "hole").unwrap();
    let bored = crate::boolean::difference(&cube, &hole).unwrap();
    let b = solid(&bored, &arc, "sw").unwrap();
    let (area, edge) = quarter_round(size.x, size.y, r);
    holds(&b, 2.0 * area + edge * size.z, area * size.z);
}

// Along a straight path a body sweeps what it does slid by the same way, face for face: along a line,
// a spline of even speed, and one that starts and ends at rest. After a slide it is the slide of the
// two ways' sum.
#[test]
fn a_body_translated_along_a_straight_path_is_the_body_slid() {
    let way = Vec3::new(3.0, 1.0, 0.5);
    let dir = way.unit().unwrap();
    let line = Motion::Translate {
        path: Curve::Line(Line {
            origin: Point3::new(1.0, 1.0, 1.0),
            dir,
        }),
        range: (0.5, 0.5 + way.norm()),
    };
    let on = |shares: [f64; 4]| bezier(&shares.map(|s| [3.0 * s, s, 0.5 * s]));
    let even = on([0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]);
    let eased = on([0.0, 0.0, 1.0, 1.0]);
    let half = then(
        Motion::Slide(way * 0.5),
        on([0.0, 1.0 / 6.0, 1.0 / 3.0, 0.5]),
    );
    let cube = block(&Frame::WORLD, Vec3::new(1.0, 2.0, 1.0), "box").unwrap();
    for body in [cube, slab_and_post()] {
        let slid = solid(&body, &Motion::Slide(way), "sw").unwrap();
        for motion in [&line, &even, &eased, &half] {
            let b = solid(&body, motion, "sw").unwrap();
            assert_eq!(check::check(&b), []);
            assert_same_solid(&b, &slid, 1e-12);
        }
    }
}

/// The turn by `angle` about the upright line through `about` as a turn by it about the upright line
/// through `o` and then `o` translated round `about`: the two leave each point in one place, for
/// `q + R(p − q) = (o + R(p − o)) + ((q + R(o − q)) − o)`.
fn turn_in_two(o: Point3, about: Point3, angle: f64) -> Motion {
    let out = o - about;
    let circle = round(
        about,
        (Vec3::Z, out.unit().unwrap()),
        out.norm(),
        (0.0, angle),
    );
    then(turn(o, Vec3::Z, angle), circle)
}

// A turn about one line and the round of its own line about another are a turn about the other. A box
// beside that line, square to the way out to it, sweeps under it the ring between its nearest side's
// middle and its far corners, cut short at either end: from the arc of its far corners at the start
// to its near side there, and so at the end, what lies in the ring besides its sector is the box and
// the sliver between the far side and the arc of its corners.
#[test]
fn a_turn_whose_line_is_translated_round_another_is_the_turn_about_that() {
    let (near, size, angle) = (4.0, Vec3::new(2.0, 1.0, 3.0), 1.1);
    let cube = block(&at(near, -0.5 * size.y, 0.0), size, "box").unwrap();
    let motion = turn_in_two(Point3::new(1.0, 2.0, 0.0), Point3::ZERO, angle);
    let b = solid(&cube, &motion, "sw").unwrap();
    assert_eq!(check::check(&b), []);
    let far = near + size.x;
    let corner = far.hypot(0.5 * size.y);
    let half = (0.5 * size.y / corner).asin();
    let sliver = corner * corner * half - far * 0.5 * size.y;
    let base = 0.5 * angle * (corner * corner - near * near) + size.x * size.y + sliver;
    let v = measure::volume(&b);
    assert!(
        rel(v, base * size.z) < 1e-8,
        "{v} against {}",
        base * size.z
    );

    // Two that are not convex, against the turn itself: a prism, and one that is none.
    let at_line = at(near, -0.3, 0.0);
    let [long, wide] = [("long", 3.0, 1.0), ("wide", 1.0, 2.0)]
        .map(|(name, x, y)| block(&at_line, Vec3::new(x, y, 2.0), name).unwrap());
    let ell = crate::boolean::union(&long, &wide).unwrap();
    let mut stepped = slab_and_post();
    stepped.transform(&crate::math::Transform::translation(at_line.origin));
    let motion = turn_in_two(Point3::new(5.0, 1.0, 0.0), Point3::ZERO, angle);
    for body in [ell, stepped] {
        let b = solid(&body, &motion, "sw").unwrap();
        assert_eq!(check::check(&b), []);
        let whole = solid(&body, &turn(Point3::ZERO, Vec3::Z, angle), "sw").unwrap();
        assert!(rel(measure::volume(&b), measure::volume(&whole)) < 1e-8);
        assert!(rel(measure::area(&b), measure::area(&whole)) < 1e-8);
    }
}

// A path a body cannot be swept along is refused with what is wrong with it, not swept some way.
#[test]
fn a_path_with_a_corner_or_a_cusp_is_refused() {
    let cube = block(&Frame::WORLD, Vec3::new(1.0, 1.0, 1.0), "box").unwrap();
    let why = |m: &Motion| solid(&cube, m, "sw").unwrap_err();
    let legs = [(0.0, 0.0), (5.0, 0.0), (5.0, 5.0)].map(|(x, y)| Vec3::new(x, y, 0.0));
    let legs = BSpline::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0], legs.to_vec()).unwrap();
    let corner = Motion::Translate {
        path: Curve::BSpline(legs),
        range: (0.0, 2.0),
    };
    let e = why(&corner);
    assert!(
        matches!(&e, crate::Error::InvalidInput(w) if w.contains("corner")),
        "{e}"
    );
    let cusp = [
        [0.0, 0.0, 0.0],
        [4.0, 4.0, 0.0],
        [0.0, 4.0, 0.0],
        [4.0, 0.0, 0.0],
    ];
    let e = why(&bezier(&cusp));
    assert!(
        matches!(&e, crate::Error::InvalidInput(w) if w.contains("rest")),
        "{e}"
    );
}
