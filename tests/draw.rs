//! The outlines of curved faces in a hidden-line drawing.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    Error,
    blend::{EdgeName, fillet},
    boolean::{difference, union},
    check::{check, check_sheet},
    draw::{Drawing, Kind, Piece, Source, hidden_lines, scene},
    geom::{BSpline, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    pick::{edges_named, faces_named},
    primitive::{block, cone, cylinder, sphere, torus},
    profile::{NamedSegment, Profile, Segment},
    sheet::{flipped, from_faces},
    sweep::{extrude, revolve},
    tol,
    topo::{Brep, EdgeId},
};

#[test]
fn a_side_view_shows_both_generators_of_a_cylinder() {
    let (radius, height) = (5.0, 2.0);
    let b = cylinder(&Frame::WORLD, radius, height, "post").unwrap();
    let drawing = hidden_lines(&b, Vec3::Y, 0.1).unwrap();
    let generators: Vec<_> = drawing
        .visible
        .iter()
        .filter(|line| {
            let Some((a, z)) = line.first().zip(line.last()) else {
                return false;
            };
            ((a.z - z.z).abs() - height).abs() <= tol::LINEAR
        })
        .collect();
    assert_eq!(generators.len(), 2);
    // Looking along y, the grazing points lie at (±r, 0) all the way up the cylinder.
    for x in [-radius, radius] {
        let foot = Point3::new(x, 0.0, 0.0);
        let tip = Point3::new(x, 0.0, height);
        assert!(generators.iter().any(|line| {
            let (a, z) = (line[0], line[line.len() - 1]);
            (a.dist(foot) <= tol::LINEAR && z.dist(tip) <= tol::LINEAR)
                || (z.dist(foot) <= tol::LINEAR && a.dist(tip) <= tol::LINEAR)
        }));
    }
}

fn assert_generator_stops_at_slot(body: &Brep, top_radius: f64) {
    let slot = block(
        &Frame::WORLD.translated(Vec3::new(3.5, -0.2, 0.85)),
        Vec3::new(1.0, 0.4, 0.05),
        "slot",
    )
    .unwrap();
    let cut = difference(body, &slot).unwrap();
    let drawing = hidden_lines(&cut, Vec3::Y, CHORD).unwrap();
    let at = |z| Point3::new(4.0 + (top_radius - 4.0) * z / 5.0, 0.0, z);
    let mut spans: Vec<_> = drawing
        .visible
        .iter()
        .filter(|line| line.iter().all(|p| p.dist(at(p.z)) <= tol::LINEAR))
        .map(|line| {
            let (a, b) = (line[0].z, line[line.len() - 1].z);
            (a.min(b), a.max(b))
        })
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(spans.len(), 2, "visible generator spans: {spans:?}");
    for ((a, b), (start, end)) in spans.into_iter().zip([(0.0, 0.85), (0.9, 5.0)]) {
        assert!(
            (a - start).abs() <= tol::LINEAR && (b - end).abs() <= tol::LINEAR,
            "expected {start} to {end}, got {a} to {b}"
        );
    }
}

#[test]
fn a_cylinder_generator_stops_at_a_short_slot() {
    let body = cylinder(&Frame::WORLD, 4.0, 5.0, "can").unwrap();
    assert_generator_stops_at_slot(&body, 4.0);
}

#[test]
fn a_frustum_generator_stops_at_a_short_slot() {
    let body = cone(&Frame::WORLD, 4.0, 3.0, 5.0, "cone").unwrap();
    assert_generator_stops_at_slot(&body, 3.0);
}

fn elliptic_boss() -> Brep {
    let halves = [PI / 4.0, 5.0 * PI / 4.0].map(|start| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::ZERO,
                rotation: 0.0,
                major: 4.0,
                minor: 2.0,
                start,
                sweep: PI,
            },
            "wall",
        )
    });
    extrude(&Profile::outline(halves.into()), &Frame::WORLD, 5.0, "boss").unwrap()
}

fn assert_generator(lines: &[Vec<Point3>], foot: Point3, height: f64) {
    let tip = foot + Vec3::Z * height;
    let count = lines
        .iter()
        .filter(|line| {
            let (a, b) = (line[0], line[line.len() - 1]);
            let matches =
                |a: Point3, b: Point3| a.dist(foot) <= tol::LINEAR && b.dist(tip) <= tol::LINEAR;
            matches(a, b) || matches(b, a)
        })
        .count();
    assert_eq!(count, 1, "generator from {foot:?} to {tip:?}");
}

#[test]
fn an_elliptic_extrusion_draws_its_generators_across_the_axis() {
    let body = elliptic_boss();
    let axial = hidden_lines(&body, Vec3::Z, CHORD).unwrap();
    assert!(axial.visible.iter().chain(&axial.hidden).all(|line| {
        let z = line[0].z;
        line.iter().all(|p| (p.z - z).abs() <= tol::LINEAR)
    }));

    // For the diagonal view, d(4 cos t − 2 sin t)/dt = 0 gives tan t = −1/2.
    for (view, foot) in [
        (Vec3::Y, Point3::new(4.0, 0.0, 0.0)),
        (
            Vec3::new(1.0, 1.0, 0.0),
            Point3::new(8.0, -2.0, 0.0) / 5.0_f64.sqrt(),
        ),
    ] {
        let drawing = hidden_lines(&body, view, CHORD).unwrap();
        for p in [foot, -foot] {
            assert_generator(&drawing.visible, p, 5.0);
        }
    }
}

#[test]
fn an_elliptic_generator_stops_at_a_short_slot() {
    assert_generator_stops_at_slot(&elliptic_boss(), 4.0);
}

fn bezier(ctrl: Vec<Vec2>, weights: Vec<f64>) -> Segment {
    Segment::Bezier { ctrl, weights }
}

fn spline(degree: usize, knots: Vec<f64>, ctrl: &[Vec2]) -> Segment {
    Segment::Spline {
        curve: BSpline::new(
            degree,
            knots,
            ctrl.iter().map(|p| Point3::new(p.x, p.y, 0.0)).collect(),
        )
        .unwrap(),
        reversed: false,
    }
}

fn extruded_profile(side: Segment, via: &[Vec2], height: f64) -> Brep {
    let (start, end) = (side.start(), side.end());
    let mut segments = vec![NamedSegment::new(side, "wall")];
    segments.extend(
        std::iter::once(end)
            .chain(via.iter().copied())
            .zip(via.iter().copied().chain(std::iter::once(start)))
            .enumerate()
            .map(|(i, (a, b))| NamedSegment::line(a, b, &format!("edge{i}"))),
    );
    extrude(&Profile::outline(segments), &Frame::WORLD, height, "part").unwrap()
}

fn arch(weights: Vec<f64>) -> Brep {
    let ctrl = vec![
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, 2.0),
        Vec2::new(-1.0, 0.0),
    ];
    extruded_profile(bezier(ctrl, weights), &[], 3.0)
}

#[test]
fn a_parabolic_extrusion_draws_its_grazing_generator() {
    let drawing = hidden_lines(&arch(vec![1.0; 3]), Vec3::new(1.0, -1.0, 0.0), CHORD).unwrap();
    // x + y = x + 1 − x² has its maximum at x = 1/2.
    assert_generator(&drawing.visible, Point3::new(0.5, 0.75, 0.0), 3.0);
}

#[test]
fn a_parabolic_generator_divides_the_visible_and_hidden_rim() {
    let drawing = hidden_lines(&arch(vec![1.0; 3]), Vec3::new(1.0, -1.0, -1.0), CHORD).unwrap();
    let foot = Point3::new(0.5, 1.0 - 0.5_f64.powi(2), 0.0);
    let ends = |line: &Vec<Point3>, at: Point3| {
        let (a, b) = (line[0], line[line.len() - 1]);
        (a.dist(foot) <= tol::LINEAR && b.dist(at) <= tol::LINEAR)
            || (b.dist(foot) <= tol::LINEAR && a.dist(at) <= tol::LINEAR)
    };
    assert!(
        drawing.hidden.iter().any(|line| ends(line, Vec3::X)),
        "the lower rim should be hidden from the generator to (1, 0, 0)"
    );
    assert!(drawing.visible.iter().any(|line| ends(line, -Vec3::X)));
}

#[test]
fn an_extrusion_draws_both_folds_inside_one_spline_span() {
    let (a, b) = (0.51, 0.58);
    let (c1, c2, c3) = (300.0 * a * b, -150.0 * (a + b), 100.0);
    let ctrl: Vec<_> = [0.0, c1 / 3.0, (2.0 * c1 + c2) / 3.0, c1 + c2 + c3]
        .into_iter()
        .enumerate()
        .map(|(i, x)| Vec2::new(x, i as f64))
        .collect();
    let via = [Vec2::new(-5.0, 3.0), Vec2::new(-5.0, 0.0)];
    for side in [
        bezier(ctrl.clone(), vec![1.0; 4]),
        spline(3, [vec![0.0; 4], vec![1.0; 4]].concat(), &ctrl),
    ] {
        let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
        // Integrate x′(u) = 300(u − a)(u − b), with x(0) = 0.
        let foot = |u| Point3::new(u * (c1 + u * (c2 + u * c3)), 3.0 * u, 0.0);
        assert_generator(&drawing.visible, foot(a), 2.0);
        assert_generator(&drawing.hidden, foot(b), 2.0);
    }
}

#[test]
fn an_extrusion_draws_folds_on_both_halving_cuts() {
    let ctrl = [0.0, 21.0, 7.0, 14.0]
        .into_iter()
        .enumerate()
        .map(|(i, x)| Vec2::new(x, i as f64))
        .collect();
    let side = bezier(ctrl, vec![1.0; 4]);
    let via = [Vec2::new(-5.0, 3.0), Vec2::new(-5.0, 0.0)];
    let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
    // x′(u) = 21(2u − 1)(4u − 3), so x = 56u³ − 105u² + 63u.
    let foot = |u| Point3::new(u * (63.0 + u * (-105.0 + u * 56.0)), 3.0 * u, 0.0);
    assert_generator(&drawing.visible, foot(0.5), 2.0);
    assert_generator(&drawing.hidden, foot(0.75), 2.0);
}

#[test]
fn the_outline_of_a_rational_extrusion_is_independent_of_weight_scale() {
    // At u = 1/2 the weighted basis is (1/4, 1, 1/4).
    let foot = Point3::new(0.0, 2.0 / (0.25 + 1.0 + 0.25), 0.0);
    for scale in [1.0, 1e155, 1e-170] {
        let body = arch(vec![scale, 2.0 * scale, scale]);
        let drawing = hidden_lines(&body, Vec3::X, CHORD).unwrap();
        assert_generator(&drawing.visible, foot, 3.0);
    }
}

#[test]
fn an_extrusion_draws_its_outline_at_a_spline_knot() {
    // A linear spline's corner, and a quadratic's top at its knot a on the level middle leg.
    let a = 0.3;
    for (side, top) in [
        (
            spline(
                1,
                vec![0.0, 0.0, 0.5, 1.0, 1.0],
                &[
                    Vec2::new(1.0, 0.0),
                    Vec2::new(0.0, 1.0),
                    Vec2::new(-1.0, 0.0),
                ],
            ),
            Vec3::Y,
        ),
        (
            spline(
                2,
                vec![0.0, 0.0, 0.0, a, 1.0, 1.0, 1.0],
                &[
                    Vec2::new(2.0, 0.0),
                    Vec2::new(1.0, 2.0),
                    Vec2::new(-1.0, 2.0),
                    Vec2::new(-2.0, 0.0),
                ],
            ),
            Point3::new(1.0 - 2.0 * a, 2.0, 0.0),
        ),
    ] {
        let drawing = hidden_lines(&extruded_profile(side, &[], 2.0), Vec3::X, CHORD).unwrap();
        assert_generator(&drawing.visible, top, 2.0);
    }
}

#[test]
fn an_extrusion_draws_a_quadratic_spline_corner_and_the_fold_beside_it() {
    let side = spline(
        2,
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        &[
            Vec2::ZERO,
            Vec2::new(0.5, 1.0),
            Vec2::new(-1.0, 2.0),
            Vec2::new(-0.5, 3.0),
            Vec2::new(0.0, 4.0),
        ],
    );
    let via = [Vec2::new(-5.0, 4.0), Vec2::new(-5.0, 0.0)];
    let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
    // The first span has x = s − 2s² and y = 2s, with its fold at s = 1/4.
    let s = 0.25;
    assert_generator(
        &drawing.visible,
        Point3::new(s - 2.0 * s * s, 2.0 * s, 0.0),
        2.0,
    );
    assert_generator(&drawing.hidden, Point3::new(-1.0, 2.0, 0.0), 2.0);
}

#[test]
fn a_stationary_inflection_and_an_edge_on_wall_draw_no_outlines() {
    // x = (2u − 1)³ and x = 0, respectively, with y = 3u on both.
    for xs in [[-1.0, 1.0, -1.0, 1.0], [0.0; 4]] {
        let ctrl = xs
            .into_iter()
            .enumerate()
            .map(|(i, x)| Vec2::new(x, i as f64))
            .collect();
        let via = [Vec2::new(-4.0, 3.0), Vec2::new(-4.0, 0.0)];
        let side = bezier(ctrl, vec![1.0; 4]);
        let drawing = hidden_lines(&extruded_profile(side, &via, 2.0), Vec3::Y, CHORD).unwrap();
        assert!(drawing.visible.iter().chain(&drawing.hidden).all(|line| {
            let mid = line[line.len() / 2];
            !(mid.y > tol::LINEAR
                && mid.y < 3.0 - tol::LINEAR
                && mid.z > tol::LINEAR
                && mid.z < 2.0 - tol::LINEAR)
        }));
    }
}

#[test]
fn a_thin_foreground_block_hides_a_short_arc_of_a_rim() {
    use std::f64::consts::PI;

    let radius = 100.0;
    let half_width = 2.0;
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    let radial = Frame::WORLD.radial(PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let origin = radial * (radius - 0.06) - tangent * half_width + Vec3::Z * 4.0;
    let frame = Frame::new(origin, Vec3::Z, radial).unwrap();
    let foreground =
        springrep::primitive::block(&frame, Vec3::new(0.16, 2.0 * half_width, 1.0), "bar").unwrap();
    scene.append(&foreground);

    let drawing = hidden_lines(&scene, -Vec3::Z, 0.5).unwrap();
    let hidden: Vec<_> = drawing
        .hidden
        .iter()
        .filter(|line| (line[0].z - 1.0).abs() <= tol::LINEAR)
        .collect();
    assert_eq!(hidden.len(), 1, "{hidden:?}");
    let line = hidden[0];
    let along_radial = (radius * radius - half_width * half_width).sqrt();
    for side in [-1.0, 1.0] {
        let crossing = radial * along_radial + tangent * (side * half_width) + Vec3::Z;
        assert!(
            [line[0], *line.last().unwrap()]
                .into_iter()
                .any(|p| p.dist(crossing) <= tol::LINEAR),
            "{line:?} should end at {crossing:?}"
        );
    }
}

#[test]
fn a_foreground_pin_hides_an_arc_between_two_rims_seen_obliquely() {
    use std::f64::consts::PI;

    let radius = 100.0;
    let pin_radius = 0.8;
    let centre_distance = radius + pin_radius - 0.08;
    let radial = Frame::WORLD.radial(PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let viewer = Vec3::Z - radial * 0.25;
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    let frame = Frame::new(
        radial * centre_distance + Vec3::Z + viewer * 3.0,
        Vec3::Z,
        Vec3::X,
    )
    .unwrap();
    scene.append(&cylinder(&frame, pin_radius, 1.0, "pin").unwrap());

    let drawing = hidden_lines(&scene, -viewer, 0.5).unwrap();
    let hidden: Vec<_> = drawing
        .hidden
        .iter()
        .filter(|line| line.iter().all(|p| (p.z - 1.0).abs() <= tol::LINEAR))
        .collect();
    assert_eq!(hidden.len(), 1, "{hidden:?}");
    let x = (radius * radius + centre_distance * centre_distance - pin_radius * pin_radius)
        / (2.0 * centre_distance);
    let y = (radius * radius - x * x).sqrt();
    let line = hidden[0];
    for side in [-1.0, 1.0] {
        let crossing = radial * x + tangent * (side * y) + Vec3::Z;
        assert!(
            [line[0], *line.last().unwrap()]
                .into_iter()
                .any(|p| p.dist(crossing) <= tol::LINEAR),
            "{line:?} should end at {crossing:?}"
        );
    }
}

#[test]
fn a_cylinder_rim_hides_the_inner_end_of_a_straight_edge() {
    let radius = 100.0;
    let half_width = 2.0;
    let inner_radius = radius - 0.06;
    let radial = Frame::WORLD.radial(std::f64::consts::PI / 64.0);
    let tangent = Vec3::Z.cross(radial);
    let origin = radial * inner_radius - tangent * half_width - Vec3::Z * 4.0;
    let frame = Frame::new(origin, Vec3::Z, radial).unwrap();
    let strip =
        springrep::primitive::block(&frame, Vec3::new(0.16, 2.0 * half_width, 1.0), "strip")
            .unwrap();
    let mut scene = cylinder(&Frame::WORLD, radius, 1.0, "rim").unwrap();
    scene.append(&strip);

    let drawing = hidden_lines(&scene, -Vec3::Z, 0.5).unwrap();
    let inner = origin + Vec3::Z;
    let rim_radius = (radius * radius - half_width * half_width).sqrt();
    let crossing = inner + radial * (rim_radius - inner_radius);
    assert!(
        drawing.hidden.iter().any(|line| {
            let (a, z) = (line[0], *line.last().unwrap());
            (a.dist(inner) <= tol::LINEAR && z.dist(crossing) <= tol::LINEAR)
                || (z.dist(inner) <= tol::LINEAR && a.dist(crossing) <= tol::LINEAR)
        }),
        "expected a hidden edge from {inner:?} to {crossing:?}, got {:?}",
        drawing.hidden
    );
}

/// The arc about `centre` of radius `radius`, from `x` toward `y` (perpendicular unit vectors)
/// through `sweep`.
struct Arc {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    radius: f64,
    sweep: f64,
}

impl Arc {
    fn circle(centre: Point3, x: Vec3, y: Vec3, radius: f64) -> Arc {
        Arc {
            centre,
            x,
            y,
            radius,
            sweep: TAU,
        }
    }

    fn points(&self) -> impl Iterator<Item = Point3> + '_ {
        (0..=32).map(|k| {
            let angle = self.sweep * f64::from(k) / 32.0;
            self.centre + (self.x * angle.cos() + self.y * angle.sin()) * self.radius
        })
    }

    fn holds(&self, p: Point3) -> bool {
        let q = p - self.centre;
        let (u, v) = (q.dot(self.x), q.dot(self.y));
        let off_plane = (q - self.x * u - self.y * v).norm();
        let angle = v.atan2(u).rem_euclid(TAU);
        let slack = tol::ANGULAR;
        off_plane <= tol::LINEAR
            && (u.hypot(v) - self.radius).abs() <= tol::LINEAR
            && (angle <= self.sweep + slack || angle >= TAU - slack)
    }
}

const CHORD: f64 = 0.01;

fn distance(lines: &[Vec<Point3>], p: Point3) -> f64 {
    lines
        .iter()
        .flat_map(|line| line.windows(2))
        .map(|w| {
            let along = w[1] - w[0];
            let t = ((p - w[0]).dot(along) / along.norm2()).clamp(0.0, 1.0);
            p.dist(w[0] + along * t)
        })
        .fold(f64::INFINITY, f64::min)
}

fn assert_covered(lines: &[Vec<Point3>], arcs: &[Arc]) {
    for p in arcs.iter().flat_map(Arc::points) {
        assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
    }
}

fn assert_drawn(lines: &[Vec<Point3>], arcs: &[Arc]) {
    for p in lines.iter().flatten() {
        assert!(
            arcs.iter().any(|arc| arc.holds(*p)),
            "{p:?} lies on no expected arc"
        );
    }
    assert_covered(lines, arcs);
}

fn assert_seen_along_its_axis(frame: &Frame, major: f64, minor: f64, d: Vec3) {
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let rim = |radius| Arc::circle(frame.origin, frame.x, frame.y, radius);
    assert_eq!(drawing.visible.len(), 2);
    assert_drawn(&drawing.visible, &[rim(major + minor), rim(major - minor)]);
    assert!(drawing.hidden.is_empty(), "{:?}", drawing.hidden);
}

/// The outer and the inner point at spine angle `u` where the line of sight along `d` grazes a
/// torus about `frame`.
fn grazing_points(frame: &Frame, major: f64, minor: f64, d: Vec3, u: f64) -> [Point3; 2] {
    let spine = frame.origin + frame.radial(u) * major;
    let across = frame.radial(u + FRAC_PI_2).cross(d).unit().unwrap() * minor;
    let outward = across * across.dot(frame.radial(u)).signum();
    [spine + outward, spine - outward]
}

/// The spine angle from `x` of the first cusp of the inner outline of a ring torus about the world
/// `z` axis seen along `d`, square to `x`: where the spine, an ellipse of semi-axes `a` and `b` in
/// projection, has radius of curvature `(a²·sin²ψ + b²·cos²ψ)^(3/2) / (a·b) = minor`.
fn cusp_angle(major: f64, minor: f64, d: Vec3) -> f64 {
    let (a, b) = (major, major * d.z.abs());
    (((a * b * minor).cbrt().powi(2) - b * b) / (a * a - b * b))
        .sqrt()
        .asin()
}

fn ends_at(lines: &[Vec<Point3>], p: Point3) -> bool {
    lines.iter().any(|line| {
        [line[0], line[line.len() - 1]]
            .iter()
            .any(|end| end.dist(p) <= tol::LINEAR)
    })
}

fn assert_seen_obliquely(frame: &Frame, major: f64, minor: f64, d: Vec3) -> Vec<Vec<Point3>> {
    let d = d.unit().unwrap();
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let lines = [drawing.visible, drawing.hidden].concat();
    for p in lines.iter().flatten() {
        let local = frame.to_local(*p);
        let from_spine = local - Vec3::new(local.x, local.y, 0.0).unit().unwrap() * major;
        assert!((from_spine.norm() - minor).abs() <= tol::LINEAR, "{p:?}");
        let grazing = from_spine.unit().unwrap().dot(frame.dir_to_local(d));
        assert!(grazing.abs() < 1e-14, "{p:?}");
    }
    for k in 0..64 {
        let u = TAU * f64::from(k) / 64.0;
        for p in grazing_points(frame, major, minor, d, u) {
            assert!(distance(&lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
    lines
}

fn assert_seen_square_to_its_axis(frame: &Frame, major: f64, minor: f64, d: Vec3) {
    let ring = torus(frame, major, minor, "ring").unwrap();
    let drawing = hidden_lines(&ring, d, CHORD).unwrap();
    let axis = frame.z;
    let across = axis.cross(d).unit().unwrap();
    let rim = |side: f64| {
        Arc::circle(
            frame.origin + axis * (side * minor),
            frame.x,
            frame.y,
            major,
        )
    };
    // The tube circle where the spine runs along d, from its top through its outer or inner side.
    let tube_half = |side: f64, outward: f64| Arc {
        centre: frame.origin + across * (side * major),
        x: axis,
        y: across * (side * outward),
        radius: minor,
        sweep: PI,
    };
    assert_eq!((drawing.visible.len(), drawing.hidden.len()), (4, 2));
    assert_drawn(
        &drawing.visible,
        &[
            rim(-1.0),
            rim(1.0),
            tube_half(-1.0, 1.0),
            tube_half(1.0, 1.0),
        ],
    );
    assert_drawn(
        &drawing.hidden,
        &[tube_half(-1.0, -1.0), tube_half(1.0, -1.0)],
    );
}

#[test]
fn a_ring_torus_seen_along_its_axis_draws_its_outer_and_inner_rims() {
    assert_seen_along_its_axis(&Frame::WORLD, 10.0, 2.0, -Vec3::Z);
}

#[test]
fn a_ring_torus_seen_square_to_its_axis_hides_the_inner_halves_of_its_tube() {
    assert_seen_square_to_its_axis(&Frame::WORLD, 10.0, 2.0, Vec3::X);
    assert_seen_square_to_its_axis(&Frame::WORLD, 10.0, 2.0, Frame::WORLD.radial(0.3));
}

#[test]
fn a_ring_torus_off_the_world_frame_draws_its_outlines_in_its_own_frame() {
    let frame = Frame::new(
        Point3::new(3.0, -2.0, 5.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::X,
    )
    .unwrap();
    assert_seen_along_its_axis(&frame, 6.0, 1.5, frame.z);
    assert_seen_square_to_its_axis(&frame, 6.0, 1.5, frame.radial(0.3));
    assert_seen_obliquely(&frame, 6.0, 1.5, frame.radial(0.3) - frame.z * 2.0);
}

fn below_the_world_plane(degrees: f64) -> Vec3 {
    let tilt = degrees.to_radians();
    Vec3::new(0.0, tilt.cos(), -tilt.sin())
}

#[test]
fn a_ring_torus_seen_obliquely_draws_both_branches_of_its_outline() {
    let (major, minor) = (10.0, 2.0);
    assert_seen_obliquely(&Frame::WORLD, major, minor, below_the_world_plane(30.0));
    let d = below_the_world_plane(20.0);
    let lines = assert_seen_obliquely(&Frame::WORLD, major, minor, d);
    let cusp = cusp_angle(major, minor, d);
    for u in [-cusp, cusp, PI - cusp, PI + cusp] {
        let [_, inner] = grazing_points(&Frame::WORLD, major, minor, d, u);
        assert!(ends_at(&lines, inner), "{inner:?} is not a stroke's end");
    }

    let ring = torus(&Frame::WORLD, major, minor, "ring").unwrap();
    assert!(check(&ring).is_empty());
    let pieces = scene(&[&ring], d, CHORD, false).unwrap();
    assert!(!pieces.is_empty());
    assert!(pieces.iter().all(|p| matches!(p.source, Source::Outline(_))
        && p.kind == Kind::Outline
        && p.points.len() >= 2
        && p.curve.is_none()));
    let (seen, hidden): (Vec<_>, Vec<_>) = pieces.into_iter().partition(|p| p.visible);
    let legacy = hidden_lines(&ring, d, CHORD).unwrap();
    assert_eq!(
        seen.into_iter().map(|p| p.points).collect::<Vec<_>>(),
        legacy.visible
    );
    assert_eq!(
        hidden.into_iter().map(|p| p.points).collect::<Vec<_>>(),
        legacy.hidden
    );
}

#[test]
fn a_bar_crossing_a_torus_outline_beside_a_cusp_hides_it_from_there() {
    let major = 10.0;
    for (minor, degrees) in [(2.0, 20.0), (7.0, 50.0)] {
        let d = below_the_world_plane(degrees);
        let u = -cusp_angle(major, minor, d) - 1e-3;
        let [_, crossing] = grazing_points(&Frame::WORLD, major, minor, d, u);
        // Seen along d, the bar's lower edge passes over the crossing and the bar covers the inner
        // branch from there to the cusp.
        let in_front = Frame::new(crossing - d * 30.0 + Vec3::X, d, -Vec3::X).unwrap();
        let mut scene = torus(&Frame::WORLD, major, minor, "ring").unwrap();
        scene.append(&block(&in_front, Vec3::new(2.0, 1.0, 1.0), "bar").unwrap());
        let drawing = hidden_lines(&scene, d, CHORD).unwrap();
        assert!(ends_at(&drawing.visible, crossing), "{degrees}°");
        assert!(ends_at(&drawing.hidden, crossing), "{degrees}°");
    }
}

#[test]
fn a_view_just_outside_aligned_draws_what_one_just_inside_draws_with_about_as_many_points() {
    let ring = torus(&Frame::WORLD, 10.0, 2.0, "ring").unwrap();
    let views = |tilt: f64| {
        [
            Vec3::new(tilt.sin(), 0.0, -tilt.cos()),
            Vec3::new(tilt.cos(), 0.0, tilt.sin()),
        ]
    };
    let points = |drawing: &Drawing| -> usize {
        drawing
            .visible
            .iter()
            .chain(&drawing.hidden)
            .map(Vec::len)
            .sum()
    };
    for (inside, outside) in views(0.5 * tol::ANGULAR)
        .into_iter()
        .zip(views(2.0 * tol::ANGULAR))
    {
        let [inside, outside] = [inside, outside].map(|d| hidden_lines(&ring, d, CHORD).unwrap());
        for (a, b) in [
            (&inside.visible, &outside.visible),
            (&inside.hidden, &outside.hidden),
            (&outside.visible, &inside.visible),
            (&outside.hidden, &inside.hidden),
        ] {
            for p in a.iter().flatten() {
                assert!(distance(b, *p) <= CHORD, "{p:?} is drawn on one side only");
            }
        }
        assert!(2 * points(&outside) <= 3 * points(&inside));
    }
}

fn filleted_can() -> Brep {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    fillet(&can, &[("can.side", "can.end")], 2.0, "round").unwrap()
}

fn at_height(lines: &[Vec<Point3>], z: f64) -> Vec<Vec<Point3>> {
    lines
        .iter()
        .filter(|line| line.iter().all(|p| (p.z - z).abs() <= tol::LINEAR))
        .cloned()
        .collect()
}

#[test]
fn a_filleted_can_seen_from_the_side_draws_its_round_and_its_top() {
    let drawing = hidden_lines(&filleted_can(), Vec3::Y, CHORD).unwrap();
    let right = Arc {
        centre: Point3::new(8.0, 0.0, 8.0),
        x: Vec3::X,
        y: Vec3::Z,
        radius: 2.0,
        sweep: FRAC_PI_2,
    };
    let left = Arc {
        centre: Point3::new(-8.0, 0.0, 8.0),
        x: Vec3::Z,
        y: -Vec3::X,
        ..right
    };
    assert_covered(&drawing.visible, &[right, left]);
    // One stroke, seen along Y as the line from (-8, 0, 10) to (8, 0, 10): the top's edge with the
    // round, not also the round's outline along it.
    let top = at_height(&drawing.visible, 10.0);
    assert_eq!(top.len(), 1, "{top:?}");
    assert_drawn(
        &top,
        &[Arc::circle(
            Point3::new(0.0, 0.0, 10.0),
            Vec3::X,
            Vec3::Y,
            8.0,
        )],
    );
    assert!(at_height(&drawing.hidden, 10.0).is_empty());
}

#[test]
fn a_filleted_can_seen_from_above_draws_the_rim_of_its_round_once() {
    let drawing = hidden_lines(&filleted_can(), -Vec3::Z, CHORD).unwrap();
    assert!(at_height(&drawing.visible, 10.0).is_empty());
    assert!(at_height(&drawing.hidden, 10.0).is_empty());
    let rim = at_height(&drawing.visible, 8.0);
    assert_eq!(rim.len(), 1, "{rim:?}");
    assert_drawn(
        &rim,
        &[Arc::circle(
            Point3::new(0.0, 0.0, 8.0),
            Vec3::X,
            Vec3::Y,
            10.0,
        )],
    );
}

#[test]
fn a_filleted_can_seen_obliquely_draws_the_outline_of_its_round() {
    let d = below_the_world_plane(30.0);
    let drawing = hidden_lines(&filleted_can(), d, CHORD).unwrap();
    let spine = Frame::WORLD.translated(Vec3::Z * 8.0);
    // From (10, 0, 8) over (0, 9, 8 + √3) to (−10, 0, 8).
    for k in 0..=32 {
        let u = PI * f64::from(k) / 32.0;
        let [outer, _] = grazing_points(&spine, 8.0, 2.0, d, u);
        assert!(
            distance(&drawing.visible, outer) <= CHORD,
            "{outer:?} is not drawn"
        );
    }
}

fn filleted_boss() -> Brep {
    let plate = cylinder(&Frame::WORLD, 20.0, 5.0, "plate").unwrap();
    let boss_frame = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let boss = cylinder(&boss_frame, 8.0, 10.0, "boss").unwrap();
    let body = union(&plate, &boss).unwrap();
    fillet(&body, &[("plate.end", "boss.side")], 2.0, "round").unwrap()
}

#[test]
fn a_concave_round_seen_from_the_side_draws_its_tube_arcs() {
    let rounded = filleted_boss();
    assert!(rounded.face_ids().any(|f| {
        let face = rounded.face(f);
        face.reversed && matches!(face.surface, Surface::Torus(_))
    }));
    let drawing = hidden_lines(&rounded, Vec3::Y, CHORD).unwrap();
    let right = Arc {
        centre: Point3::new(10.0, 0.0, 7.0),
        x: -Vec3::X,
        y: -Vec3::Z,
        radius: 2.0,
        sweep: FRAC_PI_2,
    };
    let left = Arc {
        centre: Point3::new(-10.0, 0.0, 7.0),
        x: -Vec3::Z,
        y: Vec3::X,
        ..right
    };
    assert_covered(&drawing.visible, &[right, left]);
}

#[test]
fn a_concave_round_seen_obliquely_draws_its_outline() {
    let d = below_the_world_plane(30.0);
    let drawing = hidden_lines(&filleted_boss(), d, CHORD).unwrap();
    let lines = [drawing.visible, drawing.hidden].concat();
    let spine = Frame::WORLD.translated(Vec3::Z * 7.0);
    // The round is the quarter of the tube inside and below the spine, where the inner branch runs
    // from u = 0 to π.
    for k in 1..32 {
        let u = PI * f64::from(k) / 32.0;
        let [_, inner] = grazing_points(&spine, 10.0, 2.0, d, u);
        assert!(distance(&lines, inner) <= CHORD, "{inner:?} is not drawn");
    }
}

#[test]
fn an_edge_along_part_of_a_generator_leaves_the_rest_of_it_drawn() {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    let lug_frame = Frame::new(Point3::new(0.0, -5.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let lug = block(&lug_frame, Vec3::new(12.0, 5.0, 2.0), "lug").unwrap();
    let drawing = hidden_lines(&union(&can, &lug).unwrap(), Vec3::Y, CHORD).unwrap();
    for z in [0.0, 2.0, 4.0, 6.0, 8.0, 10.0] {
        let p = Point3::new(10.0, 0.0, z);
        assert!(
            distance(&drawing.visible, p) <= tol::LINEAR,
            "{p:?} is not drawn"
        );
    }
}

#[test]
fn a_smooth_edge_seen_end_on_is_not_drawn() {
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "box").unwrap();
    let corners = [
        ("box.u_min", "box.v_min"),
        ("box.v_min", "box.u_max"),
        ("box.u_max", "box.v_max"),
        ("box.v_max", "box.u_min"),
    ];
    let rounded = fillet(&plate, &corners, 2.0, "round").unwrap();
    let drawing = hidden_lines(&rounded, -Vec3::Z, CHORD).unwrap();
    for line in drawing.visible.iter().chain(&drawing.hidden) {
        let a = line[0];
        let reach = line
            .iter()
            .map(|p| (p.x - a.x).hypot(p.y - a.y))
            .fold(0.0, f64::max);
        assert!(reach > CHORD, "{line:?}");
    }
}

fn revolved(segments: Vec<NamedSegment>) -> Brep {
    let sketch = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let profile = Profile::outline(segments);
    let body = revolve(&profile, &sketch, Point3::ZERO, Vec3::Z, TAU, "part").unwrap();
    assert!(check(&body).is_empty());
    body
}

fn assert_only_two_edges(body: &Brep, direction: Vec3) {
    let mut edges: Vec<_> = scene(&[body], direction, CHORD, false)
        .unwrap()
        .into_iter()
        .map(|piece| match piece.source {
            Source::Edge(edge) => edge,
            source => panic!("unexpected {source:?}"),
        })
        .collect();
    edges.sort_unstable();
    edges.dedup();
    assert_eq!(edges.len(), 2);
}

#[test]
fn a_revolved_barrel_draws_outlines_only_near_its_aligned_views() {
    let [a, b, c, d] =
        [(0.0, 0.0), (3.0, 0.0), (3.0, 6.0), (0.0, 6.0)].map(|(x, y)| Vec2::new(x, y));
    let body = revolved(vec![
        NamedSegment::line(a, b, "bottom"),
        NamedSegment::new(
            bezier(vec![b, Vec2::new(6.0, 3.0), c], vec![1.0; 3]),
            "wall",
        ),
        NamedSegment::line(c, d, "top"),
        NamedSegment::line(d, a, "axis"),
    ]);
    let meridians = |view, radial| {
        let drawing = hidden_lines(&body, view, CHORD).unwrap();
        for side in [-1.0, 1.0] {
            for k in 0..=12 {
                let z = 0.5 * f64::from(k);
                let p = radial * (side * (3.0 + z - z * z / 6.0)) + Vec3::Z * z;
                assert!(distance(&drawing.visible, p) <= CHORD, "{p:?} is not drawn");
            }
        }
    };
    // r = 3 + 6t − 6t² turns at t = 1/2, where z = 6t = 3.
    let widest = Arc::circle(Vec3::Z * 3.0, Vec3::X, Vec3::Y, 4.5);
    for k in [0.0, 0.5, 1.0] {
        let (sin, cos) = (k * tol::ANGULAR).sin_cos();
        let axial = hidden_lines(&body, Vec3::new(sin, 0.0, -cos), CHORD).unwrap();
        assert_covered(&axial.visible, std::slice::from_ref(&widest));
        meridians(Vec3::new(0.0, cos, sin), Vec3::X);
    }
    meridians(Vec3::X + Vec3::Y, (Vec3::X - Vec3::Y) / 2.0_f64.sqrt());

    let (sin, cos) = (2.0 * tol::ANGULAR).sin_cos();
    for direction in [
        Vec3::new(sin, 0.0, -cos),
        Vec3::new(0.0, cos, sin),
        Vec3::new(-1.0, 1.0, -1.0),
    ] {
        assert_only_two_edges(&body, direction);
    }

    let slot = checked_block(
        Vec3::new(3.3, -0.2, 0.85),
        Vec3::new(2.0, 0.4, 0.05),
        "slot",
    );
    let cut = difference(&body, &slot).unwrap();
    assert!(check(&cut).is_empty());
    let mut spans: Vec<_> = scene(&[&cut], Vec3::Y, CHORD, false)
        .unwrap()
        .into_iter()
        .filter(|p| matches!(p.source, Source::Outline(_)) && p.points[0].x > 0.0)
        .map(|p| {
            assert!(p.visible);
            let (a, b) = (p.points[0].z, p.points.last().unwrap().z);
            (a.min(b), a.max(b))
        })
        .collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert_eq!(spans.len(), 2, "{spans:?}");
    for ((a, b), (lo, hi)) in spans.into_iter().zip([(0.0, 0.85), (0.9, 6.0)]) {
        assert!(
            (a - lo).abs() <= tol::LINEAR && (b - hi).abs() <= tol::LINEAR,
            "{a} to {b}"
        );
    }
}

#[test]
fn a_revolved_ring_draws_its_top_edge_on_and_hides_its_inner_meridians() {
    let (outer, inner) = (Vec2::new(5.0, 0.0), Vec2::new(3.0, 0.0));
    let ring = revolved(vec![
        NamedSegment::new(
            bezier(vec![outer, Vec2::new(4.0, 4.0), inner], vec![1.0; 3]),
            "bump",
        ),
        NamedSegment::line(inner, outer, "base"),
    ]);
    // r = 5 − 2t and z = 8t(1 − t), which turns at t = 1/2, where r = 4.
    let drawing = hidden_lines(&ring, Vec3::Y, CHORD).unwrap();
    let top = Arc::circle(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Y, 4.0);
    assert_covered(&drawing.visible, &[top]);
    for k in 0..=8 {
        let t = f64::from(k) / 8.0;
        let lines = if t <= 0.5 {
            &drawing.visible
        } else {
            &drawing.hidden
        };
        for side in [-1.0, 1.0] {
            let p = Point3::new(side * (5.0 - 2.0 * t), 0.0, 8.0 * t * (1.0 - t));
            assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
    assert_only_two_edges(&ring, -Vec3::Z);
}

#[test]
fn an_elliptic_ring_draws_its_inner_and_outer_parallels_with_either_parameter_axes() {
    // The same ellipse about (0.5, 0) in two halves, its parameter axes as drawn or turned by π.
    for turn in [0.0, PI] {
        let half = |start: f64| {
            let segment = Segment::Ellipse {
                center: Vec2::new(0.5, 0.0),
                rotation: turn,
                major: 0.2,
                minor: 0.1,
                start: start - turn,
                sweep: PI,
            };
            NamedSegment::new(segment, format!("half{start}"))
        };
        let ring = revolved(vec![half(PI / 4.0), half(5.0 * PI / 4.0)]);
        let drawing = hidden_lines(&ring, -Vec3::Z, CHORD).unwrap();
        let circle = |radius| Arc::circle(Point3::ZERO, Vec3::X, Vec3::Y, radius);
        assert_covered(&drawing.visible, &[circle(0.3), circle(0.7)]);
    }
}

#[test]
fn a_spheroid_draws_its_whole_equator_and_both_meridians() {
    let (a, c) = (3.0, 2.0);
    let skin = Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: a,
        minor: c,
        start: -FRAC_PI_2,
        sweep: PI,
    };
    let spheroid = revolved(vec![
        NamedSegment::new(skin, "skin"),
        NamedSegment::line(Vec2::new(0.0, c), Vec2::new(0.0, -c), "axis"),
    ]);
    let axial = hidden_lines(&spheroid, -Vec3::Z, CHORD).unwrap();
    assert_drawn(
        &axial.visible,
        &[Arc::circle(Point3::ZERO, Vec3::X, Vec3::Y, a)],
    );
    assert!(axial.hidden.is_empty());

    let side = hidden_lines(&spheroid, Vec3::Y, CHORD).unwrap();
    assert!(side.hidden.is_empty());
    for k in 0..64 {
        let (sin, cos) = (TAU * f64::from(k) / 64.0).sin_cos();
        let p = Point3::new(a * cos, 0.0, c * sin);
        assert!(distance(&side.visible, p) <= CHORD, "{p:?} is not drawn");
    }
}

#[test]
fn a_meridian_tangent_to_the_axis_at_its_midpoint_is_drawn() {
    let origin = Point3::new(8.0, 0.0, 0.0);
    let sketch = Frame::new(origin, -Vec3::Y, Vec3::X).unwrap();
    let half = |start| {
        NamedSegment::new(
            Segment::Ellipse {
                center: Vec2::new(2.0, 0.0),
                rotation: 0.0,
                major: 2.0,
                minor: 1.0,
                start,
                sweep: PI,
            },
            "skin",
        )
    };
    let profile = Profile::outline(vec![half(3.0 * FRAC_PI_2), half(5.0 * FRAC_PI_2)]);
    let ring = revolve(&profile, &sketch, origin, Vec3::Z, TAU, "ring").unwrap();
    assert!(check(&ring).is_empty());

    let sketch = hidden_lines(&ring, Vec3::Y, CHORD).unwrap();
    // At z = 1/2 the inner and outer radii are 2 ∓ √3.
    for side in [-1.0, 1.0] {
        for (r, lines) in [
            (2.0 - 3.0_f64.sqrt(), &sketch.hidden),
            (2.0 + 3.0_f64.sqrt(), &sketch.visible),
        ] {
            let p = origin + Vec3::new(side * r, 0.0, 0.5);
            assert!(distance(lines, p) <= CHORD, "{p:?} is not drawn");
        }
    }
}

fn sheet_of(body: &Brep, name: &str) -> Brep {
    let faces: Vec<_> = faces_named(body, name).into_iter().collect();
    let sheet = from_faces(body, &faces).unwrap();
    assert!(check_sheet(&sheet).is_empty());
    sheet
}

fn checked_block(at: Point3, size: Vec3, name: &str) -> Brep {
    let block = block(&Frame::WORLD.translated(at), size, name).unwrap();
    assert!(check(&block).is_empty());
    block
}

fn named_edge(body: &Brep, a: &str, b: &str) -> EdgeId {
    let edges = edges_named(body, &EdgeName { a, b, exact: true }).unwrap();
    assert_eq!(edges.len(), 1);
    edges[0]
}

fn assert_spans(
    pieces: &[Piece],
    bodies: &[&Brep],
    body: usize,
    edge: EdgeId,
    expected: &[(bool, f64, f64)],
) {
    let original = bodies[body].edge(edge).curve.as_ref().unwrap();
    let mut spans: Vec<_> = pieces
        .iter()
        .filter(|p| p.body == body && p.source == Source::Edge(edge))
        .map(|p| {
            let (curve, a, z) = p.curve.as_ref().unwrap();
            assert_eq!(p.kind, Kind::Sharp);
            let (lo, hi) = (p.points[0], p.points[p.points.len() - 1]);
            for (t, point) in [(*a, lo), (*z, hi)] {
                assert!(point.dist(curve.eval(t)) <= tol::LINEAR);
                assert!(point.dist(original.eval(t)) <= tol::LINEAR);
            }
            (p.visible, lo.y.min(hi.y), lo.y.max(hi.y))
        })
        .collect();
    spans.sort_by(|a, b| a.1.total_cmp(&b.1));
    assert_eq!(spans.len(), expected.len(), "{spans:?}");
    for (&(visible, a, z), &(want, lo, hi)) in spans.iter().zip(expected) {
        assert_eq!(visible, want, "{spans:?}");
        assert!(
            (a - lo).abs() <= tol::LINEAR && (z - hi).abs() <= tol::LINEAR,
            "{spans:?}"
        );
    }
}

#[test]
fn a_scene_hides_an_edge_behind_a_block_or_a_sheet() {
    let side = 10.0;
    let cube = checked_block(Point3::ZERO, Vec3::new(side, side, side), "cube");
    let front = checked_block(
        Point3::new(-2.0, 4.0, 20.0),
        Vec3::new(4.0, 2.0, 4.0),
        "front",
    );
    let resting = checked_block(
        Point3::new(-2.0, 4.0, side),
        Vec3::new(4.0, 2.0, 4.0),
        "resting",
    );
    let downward = sheet_of(&front, "front.start");
    let upward = sheet_of(&front, "front.end");
    let edge = named_edge(&cube, "cube.end", "cube.u_min");
    let shadow = [(true, 0.0, 4.0), (false, 4.0, 6.0), (true, 6.0, side)];
    for near in [&front, &resting, &downward, &upward] {
        let bodies = [near, &cube];
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, 1, edge, &shadow);
    }

    let contact = sheet_of(&resting, "resting.start");
    let bottom = named_edge(&cube, "cube.start", "cube.u_min");
    for (bodies, i) in [([&cube, &contact], 0), ([&contact, &cube], 1)] {
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, i, bottom, &shadow);
    }

    let side = 100.0;
    let large = checked_block(Point3::ZERO, Vec3::new(side, side, side), "large");
    let narrow = checked_block(
        Point3::new(-0.000005, 4.0, side + 0.000005),
        Vec3::new(0.004, 2.0, 1.0),
        "narrow",
    );
    let close = sheet_of(&narrow, "narrow.start");
    let edge = named_edge(&large, "large.end", "large.u_min");
    let shadow = [(true, 0.0, 4.0), (false, 4.0, 6.0), (true, 6.0, side)];
    for near in [&narrow, &close] {
        let bodies = [near, &large];
        let pieces = scene(&bodies, -Vec3::Z, CHORD, false).unwrap();
        assert_spans(&pieces, &bodies, 1, edge, &shadow);
    }

    let mut arena = cube;
    arena.append(&downward);
    let drawing = hidden_lines(&arena, -Vec3::Z, CHORD).unwrap();
    assert!(drawing.visible.iter().any(|line| {
        line.iter()
            .all(|p| p.x.abs() <= tol::LINEAR && (p.z - 10.0).abs() <= tol::LINEAR)
            && (line[0].y - line[line.len() - 1].y).abs() >= 10.0 - tol::LINEAR
    }));
}

#[test]
fn touching_a_balls_projected_outline_does_not_hide_an_edge() {
    let along = Vec3::new(3.0, 4.0, 0.0) / 5.0;
    let frame = Frame::new(-5.0 * along, Vec3::Z, along).unwrap();
    let block = block(&frame, Vec3::new(10.0, 2.0, 10.0), "block").unwrap();
    let offset = Vec3::new(along.y, -along.x, 0.0);
    let ball = sphere(
        &Frame::WORLD.translated(5.0 * offset + 20.0 * Vec3::Z),
        5.0,
        "ball",
    )
    .unwrap();
    assert!(check(&block).is_empty() && check(&ball).is_empty());
    let pieces = scene(&[&block, &ball], -Vec3::Z, CHORD, false).unwrap();
    let edge = named_edge(&block, "block.end", "block.v_min");
    let matching: Vec<_> = pieces
        .iter()
        .filter(|p| p.body == 0 && p.source == Source::Edge(edge))
        .collect();
    assert_eq!(matching.len(), 1);
    assert!(matching[0].visible);
}

#[test]
fn a_scene_draws_a_sheet_with_its_back_rims_hidden() {
    let can = cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    assert!(check(&can).is_empty());
    let sheet = sheet_of(&can, "can.side");
    let reversed = flipped(&sheet).unwrap();
    assert!(check_sheet(&reversed).is_empty());
    for body in [&sheet, &reversed] {
        let face = body.face_ids().next().unwrap();
        let pieces = scene(&[body], Vec3::Y, CHORD, false).unwrap();
        // Seen along Y, the view grazes the wall at x = ±10, where each rim passes behind it.
        let (rims, outlines): (Vec<&Piece>, Vec<&Piece>) = pieces
            .iter()
            .partition(|p| matches!(p.source, Source::Edge(_)));
        assert_eq!(rims.len(), 4, "{rims:?}");
        for rim in rims {
            let (a, z) = (rim.points[0], rim.points[rim.points.len() - 1]);
            assert!([a, z].iter().all(|p| p.y.abs() <= tol::LINEAR));
            assert!((a.x * z.x + 100.0).abs() <= tol::LINEAR);
            assert_eq!(rim.kind, Kind::Sharp);
            assert_eq!(rim.visible, rim.points[rim.points.len() / 2].y < 0.0);
        }
        assert_eq!(outlines.len(), 2, "{outlines:?}");
        for x in [-10.0, 10.0] {
            assert!(outlines.iter().any(|p| {
                let (a, z) = (p.points[0], p.points[p.points.len() - 1]);
                p.source == Source::Outline(face)
                    && p.kind == Kind::Outline
                    && p.visible
                    && [a, z]
                        .iter()
                        .all(|q| (q.x - x).abs() <= tol::LINEAR && q.y.abs() <= tol::LINEAR)
                    && a.z.min(z.z).abs() <= tol::LINEAR
                    && (a.z.max(z.z) - 10.0).abs() <= tol::LINEAR
            }));
        }
    }
}

#[test]
fn a_scene_draws_a_grazed_smooth_edge_as_an_outline_and_the_others_only_when_asked() {
    let can = filleted_can();
    assert!(check(&can).is_empty());
    for smooth in [false, true] {
        let pieces = scene(&[&can], -Vec3::Z, CHORD, smooth).unwrap();
        let circle = |z: f64, radius: f64| -> Vec<&Piece> {
            pieces
                .iter()
                .filter(|p| {
                    p.points.iter().all(|q| {
                        (q.z - z).abs() <= tol::LINEAR
                            && (q.x.hypot(q.y) - radius).abs() <= tol::LINEAR
                    })
                })
                .collect()
        };
        // The round meets the side along the circle of radius 10 at z = 10 − 2, where the view
        // grazes both, and the top along the circle of radius 10 − 2 at z = 10.
        let rim = circle(8.0, 10.0);
        assert_eq!(rim.len(), 1, "{rim:?}");
        assert!(matches!(rim[0].source, Source::Edge(_)));
        assert_eq!((rim[0].kind, rim[0].visible), (Kind::Outline, true));
        let top = circle(10.0, 8.0);
        assert_eq!(top.len(), usize::from(smooth), "{top:?}");
        assert!(top.iter().all(|p| p.kind == Kind::Smooth && p.visible));
    }
}

#[test]
fn a_scene_draws_the_top_edge_of_a_round_along_a_spline_wall_as_an_outline() {
    let end = 33.9183350265452;
    let knots = [
        vec![0.0; 4],
        vec![11.6619037896906, 21.7117794108115],
        vec![end; 4],
    ]
    .concat();
    let ctrl = [
        (0.0, 0.0),
        (3.1381003110177, 2.2897634726722),
        (8.98052046389591, 6.55277578336726),
        (21.2791074422345, 8.50536442719161),
        (26.9111191528308, 3.01254224878074),
        (30.0, 0.0),
    ];
    let curve = BSpline::new(3, knots, ctrl.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec()).unwrap();
    let wall = Segment::Spline {
        curve,
        reversed: true,
    };
    let profile = Profile::outline(vec![
        NamedSegment::new(wall, "wall"),
        NamedSegment::line(Vec2::ZERO, Vec2::new(30.0, 0.0), "front"),
    ]);
    let prism = extrude(&profile, &Frame::WORLD, 10.0, "prism").unwrap();
    let picks = [("prism.end", "prism.wall"), ("prism.end", "prism.front")];
    let rounded = fillet(&prism, &picks, 0.8, "round").unwrap();
    assert!(check(&rounded).is_empty());
    // The round takes 0.8 off the top along each wall and nothing stands above the top, so the
    // view grazes the top and the round all along their edges: seen along −x, the edge on the
    // spline wall across y = 4; seen along y, that edge and the one on the straight wall at
    // y = 0.8 across x = 15.
    for (direction, across, at) in [(-Vec3::X, Vec3::Y, 4.0), (Vec3::Y, Vec3::X, 15.0)] {
        let cut = |q: Point3| q.dot(across) - at;
        for smooth in [false, true] {
            let pieces = scene(&[&rounded], direction, CHORD, smooth).unwrap();
            let crossings: Vec<(&Piece, f64)> = pieces
                .iter()
                .filter_map(|p| {
                    p.points.windows(2).find_map(|w| {
                        let on_top = w.iter().all(|q| (q.z - 10.0).abs() <= tol::LINEAR);
                        (on_top && cut(w[0]) * cut(w[1]) <= 0.0).then_some((p, w[0].y))
                    })
                })
                .collect();
            assert!(!crossings.is_empty(), "{direction:?} {smooth}");
            for (p, _) in &crossings {
                assert!(matches!(p.source, Source::Edge(_)), "{p:?}");
                assert_eq!((p.kind, p.visible), (Kind::Outline, true), "{smooth} {p:?}");
            }
            if direction == Vec3::Y {
                let straight = |y: f64| (y - 0.8).abs() <= tol::LINEAR;
                assert!(crossings.iter().any(|&(_, y)| straight(y)));
                assert!(crossings.iter().any(|&(_, y)| y > 4.0));
            }
        }
    }
}

#[test]
fn a_scene_refuses_a_zero_direction_and_a_tolerance_not_finite_and_above_zero() {
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
    let refused =
        |d: Vec3, t: f64| matches!(scene(&[&cube], d, t, false), Err(Error::InvalidInput(_)));
    assert!(check(&cube).is_empty());
    let sheet = sheet_of(&cube, "cube.start");
    assert!(matches!(
        scene(&[&sheet], Vec3::ZERO, CHORD, false),
        Err(Error::InvalidInput(_))
    ));
    for t in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        assert!(refused(-Vec3::Z, t), "{t}");
    }
}
