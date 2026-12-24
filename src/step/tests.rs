use std::f64::consts::{PI, TAU};

use super::{
    EdgeSource, ReadOptions, WriteOptions, read, read_part_with, read_with, write, write_with,
};
use crate::{
    boolean, check,
    edit::Affine,
    geom::{Circle, Cone, Curve, Line, Ruled, Surface},
    math::{Frame, Point3, Transform, Vec2, Vec3},
    measure, mesh,
    profile::{NamedSegment, PointsInterp, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::Brep,
};

fn seg(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

fn block(id: &str, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let c = Vec2::new(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]));
    let frame = Frame::new(Vec3::new(0.0, 0.0, lo[2]), Vec3::Z, Vec3::X).unwrap();
    let p = Profile::rect(c, hi[0] - lo[0], hi[1] - lo[1]);
    extrude(&p, &frame, hi[2] - lo[2], id).unwrap()
}

fn step_ids(file: &super::part21::File, kind: &str) -> Vec<u64> {
    file.ids
        .iter()
        .copied()
        .zip(&file.entities)
        .filter_map(|(id, e)| e.has(kind).then_some(id))
        .collect()
}

fn xz() -> Frame {
    Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn ball(r: f64) -> Brep {
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                seg(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius: r,
                        start: -PI / 2.0,
                        sweep: PI,
                    },
                    "surface",
                ),
                seg(
                    Segment::Line {
                        a: Vec2::new(0.0, r),
                        b: Vec2::new(0.0, -r),
                    },
                    "axis",
                ),
            ],
        }],
    };
    revolve(&p, &xz(), Vec3::ZERO, Vec3::Z, TAU, "ball").unwrap()
}

/// Writes `b`, reads it back, and checks the copy is valid with the same measures and names.
/// `b` written as STEP, with pcurves and without, and read back as the same solid each way.
fn round_trip(b: &Brep) -> Brep {
    let bare = write_with(b, "part", &WriteOptions::default().pcurves(false)).unwrap();
    let text = write(b, "part").unwrap();
    round_trip_written(b, &bare, &text)
}

fn round_trip_written(b: &Brep, bare: &str, text: &str) -> Brep {
    assert_within_step_domains(b);
    for kind in [
        "PCURVE",
        "SURFACE_CURVE",
        "SEAM_CURVE",
        "DEFINITIONAL_REPRESENTATION",
    ] {
        assert_eq!(instances(bare, kind), 0, "{kind} without pcurves");
    }
    assert_eq!(
        write_with(b, "part", &WriteOptions::default()).unwrap(),
        text
    );
    let expected = ReadBackWant::of(b);
    expected.check(bare);
    expected.check(text)
}

struct ReadBackWant {
    solids: usize,
    faces: usize,
    volume: f64,
    area: f64,
    bbox: crate::math::Aabb,
    names: std::collections::BTreeMap<String, usize>,
}

impl ReadBackWant {
    fn of(b: &Brep) -> Self {
        assert!(check::check(b).is_empty());
        // A face over more than a turn of its surface is written as pieces ([`super::turns`]).
        let pieces = super::turns::within_turns(b).map(|(pieces, _)| pieces);
        let written = pieces.as_ref().unwrap_or(b);
        Self {
            solids: b.solid_ids().count(),
            faces: written.face_count(),
            volume: measure::volume(b),
            area: measure::area(b),
            bbox: measure::bbox(b),
            names: written.name_counts(),
        }
    }

    fn check(&self, text: &str) -> Brep {
        let back = read(text.as_bytes(), "imp").unwrap();
        assert!(back.rejected.is_empty(), "{:?}", back.rejected);
        let c = back.brep;
        assert!(check::check(&c).is_empty(), "{:?}", check::check(&c));
        assert_eq!(c.solid_ids().count(), self.solids);
        assert_eq!(c.face_count(), self.faces);
        for (got, want, what) in [
            (measure::volume(&c), self.volume, "volume"),
            (measure::area(&c), self.area, "area"),
        ] {
            assert!((got - want).abs() <= 1e-9 * want, "{what} {got} vs {want}");
        }
        let cb = measure::bbox(&c);
        assert!(
            (self.bbox.min - cb.min)
                .max_abs()
                .max((self.bbox.max - cb.max).max_abs())
                < 1e-9
        );
        assert_eq!(c.name_counts(), self.names);
        c
    }
}

#[test]
fn planar_solids_round_trip() {
    round_trip(&block("blk", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]));
    let hole = Profile::circle(Vec2::new(2.0, 0.0), 2.0).loops.remove(0);
    let p = Profile::rect(Vec2::ZERO, 10.0, 6.0).with_holes([hole]);
    round_trip(&extrude(&p, &Frame::WORLD, 2.0, "plate").unwrap());
}

#[test]
fn spheres_and_tori_round_trip_through_their_poles_and_seams() {
    round_trip(&ball(5.0));
    let ring = Profile::circle(Vec2::new(8.0, 0.0), 4.0);
    round_trip(&revolve(&ring, &xz(), Vec3::ZERO, Vec3::Z, TAU, "ring").unwrap());
    let half = revolve(&ring, &xz(), Vec3::ZERO, Vec3::Z, PI, "arc").unwrap();
    round_trip(&half);
}

/// Cones of all four kinds of half angle, each written with a STEP semi-angle in `[0, π/2)` and a
/// radius of at least zero.
#[test]
fn cones_round_trip_both_ways() {
    for pts in [
        [(0.0, 0.0), (6.0, 0.0), (6.0, 2.0), (3.0, 5.0), (0.0, 5.0)],
        [(0.0, 0.0), (3.0, 0.0), (6.0, 3.0), (6.0, 5.0), (0.0, 5.0)],
    ] {
        for (flip, axis) in [
            (1.0, Vec3::Z),
            (-1.0, Vec3::Z),
            (1.0, -Vec3::Z),
            (-1.0, -Vec3::Z),
        ] {
            let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, flip * y)).collect();
            let p = Profile::polygon(&pts, &["a", "b", "c", "d", "e"]);
            let b = revolve(&p, &xz(), Vec3::ZERO, axis, TAU, "t").unwrap();
            let text = write(&b, "t").unwrap();
            for l in text.lines().filter(|l| l.contains("=CONICAL_SURFACE(")) {
                let a: f64 = l
                    .rsplit(',')
                    .next()
                    .unwrap()
                    .trim_end_matches(");")
                    .parse()
                    .unwrap();
                assert!((0.0..PI / 2.0).contains(&a), "{l}");
            }
            round_trip(&b);
        }
    }
    // Each quadrant of half angle reads back as the same points, with the normal flip the face's
    // sense undoes, and with no negative radius where its frame stands past its apex.
    let frame = Frame::new(Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 0.6, 0.8), Vec3::X).unwrap();
    for (a, radius) in [0.4, -0.4, PI - 0.4, 0.4 - PI]
        .into_iter()
        .flat_map(|a| [(a, 4.0), (a, -1.5)])
    {
        let cone = Surface::Cone(Cone {
            frame,
            radius,
            half_angle: a,
        });
        let mut w = super::write::Writer::new();
        let id = w.surface(&cone).unwrap();
        let text = format!(
            "ISO-10303-21;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            w.out
        );
        let file = super::part21::parse(text.as_bytes()).unwrap();
        let back = super::geometry::Geometry::new(&file)
            .surface(id as u64)
            .unwrap();
        let Surface::Cone(read) = &back else {
            panic!("{a}: a cone");
        };
        assert!(read.radius >= 0.0, "{a}: {}", read.radius);
        let flips = a.abs() > PI / 2.0;
        for (u, v) in [(0.3, 0.5), (2.0, -1.0), (4.0, 2.5)] {
            let p = cone.eval(u, v);
            let q = back.project(p);
            assert!(back.eval(q.x, q.y).dist(p) < 1e-9, "{a}");
            let dot = back.normal(q.x, q.y).dot(cone.normal(u, v));
            assert!(
                (dot - if flips { -1.0 } else { 1.0 }).abs() < 1e-9,
                "{a}: {dot}"
            );
        }
    }
    // A cone of half angle zero has no apex to stand its frame on.
    let flat = Surface::Cone(Cone {
        frame,
        radius: -1.5,
        half_angle: 0.0,
    });
    let refused = super::write::Writer::new().surface(&flat);
    assert!(
        matches!(refused, Err(crate::Error::Unsupported(_))),
        "{refused:?}"
    );
}

/// A cone's wall moved inward past the radius its frame holds is written with a radius of at least
/// zero, as STEP requires, on the same cone: semi-angle α = atan(5.5/3.3), radius 5.5 − 0.4/cos α
/// on the base and apex 0.4/sin α below the old one.
#[test]
fn a_cone_moved_inward_is_written_with_no_negative_radius() {
    let body = crate::primitive::cone(&Frame::WORLD, 5.5, 0.0, 3.3, "c").unwrap();
    let side = *crate::pick::faces_named(&body, "c.side").first().unwrap();
    let b = crate::edit::offset_faces(&body, &[(side, -0.4)].into()).unwrap();
    let text = write(&b, "part").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let [id] = step_ids(&file, "CONICAL_SURFACE")[..] else {
        panic!("one cone");
    };
    let Surface::Cone(cone) = super::geometry::Geometry::new(&file).surface(id).unwrap() else {
        panic!("a cone");
    };
    assert!(cone.radius >= 0.0, "{}", cone.radius);
    let a = (5.5f64 / 3.3).atan();
    assert!((cone.half_angle - a).abs() < 1e-12, "{}", cone.half_angle);
    let base = 5.5 - 0.4 / a.cos();
    let apex = Vec3::new(0.0, 0.0, 3.3 - 0.4 / a.sin());
    let s = Surface::Cone(cone);
    for p in [apex, Vec3::new(base, 0.0, 0.0), Vec3::new(0.0, -base, 0.0)] {
        let q = s.project(p);
        assert!(s.eval(q.x, q.y).dist(p) < 1e-9, "{p:?}");
    }
    assert_pcurves_follow(&b);
    round_trip(&b);
}

#[test]
fn spline_extrusions_and_revolutions_round_trip() {
    let pts: Vec<Vec2> = (0..7)
        .map(|i| {
            let a = TAU * i as f64 / 7.0;
            let r = 10.0 + 2.0 * (3.0 * a).cos();
            Vec2::new(r * a.cos(), r * a.sin())
        })
        .collect();
    let p = Profile::points(&pts, PointsInterp::PeriodicSpline, "side").unwrap();
    round_trip(&extrude(&p, &Frame::WORLD, 4.0, "cam").unwrap());
    let open = [
        (0.0, 0.0),
        (4.0, 0.0),
        (5.0, 2.0),
        (4.5, 4.0),
        (5.5, 6.0),
        (0.0, 6.0),
    ];
    let open: Vec<Vec2> = open.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let prof = Profile::points(&open, PointsInterp::Smooth { corner: 0.5 }, "s").unwrap();
    round_trip(&revolve(&prof, &xz(), Vec3::ZERO, Vec3::Z, TAU, "vase").unwrap());
}

#[test]
fn a_dome_turned_from_an_ellipse_that_ends_on_its_axis_round_trips() {
    // The quarter ellipse x²/9 + z²/4 = 1 from the plane z = 1 to the pole, closed down the axis
    // and across, turned about z: the cap of the spheroid above z = 1, of volume
    // π·9·∫(1 − z²/4) dz over [1, 2] = 15π/4. It is written as the whole half ellipse from pole to
    // pole, its ends a rounding off the axis, and a point of the rim lies on the curve's run on
    // past its end too, turned half a turn: the rim is read where the curve is, not there.
    let x = 1.5 * 3.0_f64.sqrt();
    let w = 3.0_f64.sqrt() / 2.0;
    let segments = [
        Segment::Line {
            a: Vec2::new(0.0, 1.0),
            b: Vec2::new(x, 1.0),
        },
        Segment::conic(
            Vec2::new(x, 1.0),
            Vec2::new(3.0_f64.sqrt(), 2.0),
            Vec2::new(0.0, 2.0),
            w,
        )
        .unwrap(),
        Segment::Line {
            a: Vec2::new(0.0, 2.0),
            b: Vec2::new(0.0, 1.0),
        },
    ];
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: segments
                .into_iter()
                .enumerate()
                .map(|(i, s)| NamedSegment::new(s, format!("s{i}")))
                .collect(),
        }],
    };
    let meridian = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let dome = revolve(&p, &meridian, Point3::ZERO, Vec3::Z, TAU, "dome").unwrap();
    let want = 15.0 * PI / 4.0;
    assert!((measure::volume(&dome) - want).abs() < 1e-9 * want);
    for pcurves in [true, false] {
        let text = write_with(&dome, "dome", &WriteOptions::default().pcurves(pcurves)).unwrap();
        let back = read(text.as_bytes(), "back").unwrap();
        assert!(back.rejected.is_empty(), "{:?}", back.rejected);
        assert!(check::check(&back.brep).is_empty());
        let v = measure::volume(&back.brep);
        assert!((v - want).abs() < 1e-9 * want, "pcurves {pcurves}: {v}");
    }
}

#[test]
fn boolean_results_with_voids_round_trip() {
    let outer = block("o", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let inner = block("i", [3.0, 3.0, 3.0], [6.0, 6.0, 6.0]);
    let hollow = boolean::difference(&outer, &inner).unwrap();
    assert_eq!(
        hollow
            .solid(hollow.solid_ids().next().unwrap())
            .shells
            .len(),
        2
    );
    round_trip(&hollow);
}

/// Some systems write a void's faces already facing into it and turn its shell as well, so the
/// shell's own orientation and the solid's say opposite things: the void is read by the volume it
/// encloses, which is negative.
#[test]
fn a_void_turned_twice_is_read_as_a_void() {
    let outer = block("o", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let inner = block("i", [3.0, 3.0, 3.0], [6.0, 6.0, 6.0]);
    let hollow = boolean::difference(&outer, &inner).unwrap();
    let text = write(&hollow, "part").unwrap();
    // The void's faces: those of the shell its ORIENTED_CLOSED_SHELL names.
    let entity = |id: &str| {
        let at = text.find(&format!("\n#{id}=")).unwrap() + 1;
        text[at..at + text[at..].find(";\n").unwrap()].to_string()
    };
    let refs_in = |s: &str| -> Vec<String> {
        s.split('#')
            .skip(1)
            .map(|r| r.chars().take_while(char::is_ascii_digit).collect())
            .collect()
    };
    let at = text.find("=ORIENTED_CLOSED_SHELL(").unwrap();
    let line = &text[text[..at].rfind('\n').unwrap() + 1..at + text[at..].find(";\n").unwrap()];
    let shell = refs_in(line.split_once('=').unwrap().1)[0].clone();
    // Each face's sense and each of its bounds' orientation turned: the same face, facing the
    // other way, its loops still keeping it on their left.
    let mut turned = text.clone();
    let mut turn = |id: &str| {
        let line = entity(id);
        let flipped = match line.strip_suffix(".T.)") {
            Some(head) => format!("{head}.F.)"),
            None => format!("{}.T.)", line.strip_suffix(".F.)").unwrap()),
        };
        turned = turned.replace(&format!("\n{line};"), &format!("\n{flipped};"));
    };
    for f in refs_in(entity(&shell).split_once('=').unwrap().1) {
        let face = entity(&f);
        let bounds = face
            .split_once("(")
            .unwrap()
            .1
            .split_once(")")
            .unwrap()
            .0
            .to_string();
        for bd in refs_in(&bounds) {
            turn(&bd);
        }
        turn(&f);
    }
    assert_ne!(turned, text);
    let back = read(turned.as_bytes(), "imp").unwrap();
    assert!(back.rejected.is_empty(), "{:?}", back.rejected);
    assert!(check::check(&back.brep).is_empty());
    assert!((measure::volume(&back.brep) - 973.0).abs() < 1e-9);
}

/// How many instances of each of `kinds` the file has.
fn instances(text: &str, kind: &str) -> usize {
    text.matches(&format!("={kind}(")).count()
}

/// Writes a solid whose pieces touch, checks the file holds them as manifold solids, as systems
/// that write the manifold boundary of a solid's interior do: each piece its own solid, the
/// contact's vertices and edges written once for each side, no `VERTEX_LOOP`. Returns the file and
/// what reading it gives.
fn written_as_pieces(b: &Brep, solids: usize) -> (String, Brep) {
    assert!(check::check(b).is_empty());
    let text = write(b, "part").unwrap();
    let written = instances(&text, "MANIFOLD_SOLID_BREP") + instances(&text, "BREP_WITH_VOIDS");
    assert_eq!(written, solids, "{text}");
    assert_eq!(instances(&text, "VERTEX_LOOP"), 0);
    let back = read(text.as_bytes(), "imp").unwrap();
    assert!(back.rejected.is_empty(), "{:?}", back.rejected);
    let c = back.brep;
    assert!(
        check::check_each(&c).is_empty(),
        "{:?}",
        check::check_each(&c)
    );
    let (vb, vc) = (measure::volume(b), measure::volume(&c));
    assert!((vb - vc).abs() <= 1e-9 * vb, "volume {vc} vs {vb}");
    (text, c)
}

/// The vertices with a point, and the edges with a curve, of `b`.
fn vertices_and_edges(b: &Brep) -> (usize, usize) {
    let edges = b.edge_ids().filter(|&e| !b.edge(e).is_degenerate()).count();
    (b.vertex_ids().count(), edges)
}

/// Two cubes sharing an edge are two solids in the file, each with all 8 corners and 12 edges.
#[test]
fn pieces_touching_along_an_edge_are_written_as_two_solids() {
    let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = block("b", [10.0, 10.0, 0.0], [20.0, 20.0, 10.0]);
    let u = boolean::union(&a, &b).unwrap();
    let (text, back) = written_as_pieces(&u, 2);
    assert_eq!(instances(&text, "VERTEX_POINT"), 16);
    assert_eq!(instances(&text, "EDGE_CURVE"), 24);
    assert_eq!(back.solid_ids().count(), 2);
}

/// A rod lying on a box's top face along a line: in the result the line is a slit in the top face,
/// which runs along it and back, and splits the rod's side in two. In the box's own boundary it is
/// no edge at all, so the file has a plain box; the rod keeps its two halves.
#[test]
fn a_slit_where_a_piece_touches_a_face_is_not_written() {
    let a = block("a", [0.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
    let frame = Frame::new(Vec3::new(5.0, 5.0, 12.0), Vec3::X, Vec3::Y).unwrap();
    let rod = extrude(&Profile::circle(Vec2::ZERO, 4.0), &frame, 10.0, "c").unwrap();
    let u = boolean::union(&a, &rod).unwrap();
    assert_eq!(u.radial_edges().count(), 1);
    let (text, back) = written_as_pieces(&u, 2);
    // The box's 12 edges, and the rod's: the line between its halves, its seam and the two arcs
    // of each end.
    assert_eq!(instances(&text, "EDGE_CURVE"), 18);
    assert_eq!(back.solid_ids().count(), 2);
}

/// Two balls touching at a point are two balls in the file; the point is in neither.
#[test]
fn balls_touching_at_a_point_are_written_as_two_solids() {
    let mut b = ball(5.0);
    b.transform(&crate::math::Transform::translation(Vec3::new(
        0.0, 10.0, 0.0,
    )));
    let u = boolean::union(&ball(5.0), &b).unwrap();
    let (_, back) = written_as_pieces(&u, 2);
    assert_eq!(back.solid_ids().count(), 2);
}

/// A block less a bore whose top line lies on its top face: one solid touching itself along that
/// line.
fn block_touching_itself_along_a_line() -> Brep {
    let a = block("a", [0.0, 0.0, 0.0], [12.0, 10.0, 8.0]);
    let frame = Frame::new(Vec3::new(-1.0, 5.0, 5.0), Vec3::X, Vec3::Y).unwrap();
    let bore = extrude(&Profile::circle(Vec2::ZERO, 6.0), &frame, 14.0, "c").unwrap();
    boolean::difference(&a, &bore).unwrap()
}

/// [`block_touching_itself_along_a_line`]: the file gives each side of the contact its own edge,
/// and reading it joins them into the edge four faces use again.
#[test]
fn a_solid_touching_itself_along_a_line_is_one_solid_read_back_joined() {
    let d = block_touching_itself_along_a_line();
    assert_eq!(d.radial_edges().count(), 1);
    let (text, back) = written_as_pieces(&d, 1);
    let (vertices, edges) = vertices_and_edges(&d);
    // The contact line and its two ends, once more each.
    assert_eq!(instances(&text, "EDGE_CURVE"), edges + 1);
    assert_eq!(instances(&text, "VERTEX_POINT"), vertices + 2);
    assert!(check::check(&back).is_empty());
    assert_eq!(back.radial_edges().count(), 1);
    assert_eq!(vertices_and_edges(&back), (vertices, edges));
    assert_eq!(measure::betti(&back), [1, 1, 0]);
}

/// A cube less the ball touching its six faces: the void and the skin are written apart, the
/// six points where they touch in neither, so the file's solid has its void but not the contacts.
#[test]
fn a_void_touching_the_skin_at_points_is_written_apart_from_it() {
    let mut s = ball(5.0);
    s.transform(&crate::math::Transform::translation(Vec3::new(
        5.0, 5.0, 5.0,
    )));
    let d = boolean::difference(&block("c", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]), &s).unwrap();
    assert!(d.loop_ids().any(|lp| d.is_vertex_loop(lp)));
    let (text, back) = written_as_pieces(&d, 1);
    assert_eq!(instances(&text, "BREP_WITH_VOIDS"), 1);
    assert_eq!(back.solid_ids().count(), 1);
    assert_eq!(measure::betti(&back), [1, 0, 1]);
}

#[test]
fn intersection_curves_are_written_as_their_splines() {
    let a = Surface::Cylinder(crate::geom::Cylinder {
        frame: Frame::WORLD,
        radius: 5.0,
    });
    let b = Surface::Cylinder(crate::geom::Cylinder {
        frame: Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap(),
        radius: 3.0,
    });
    let pts: Vec<Vec3> = (0..12)
        .map(|i| {
            let t = TAU * i as f64 / 12.0;
            let (y, z) = (3.0 * t.cos(), 3.0 * t.sin());
            Vec3::new((25.0 - y * y).sqrt(), y, z)
        })
        .collect();
    let fit = crate::geom::IntersectionCurve::fit(&pts, a.clone(), b.clone(), true).unwrap();
    let curve = Curve::Intersection(Box::new(fit));
    let mut w = super::write::Writer::new();
    let id = w.curve(&curve).unwrap();
    let text = format!(
        "ISO-10303-21;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        w.out
    );
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let back = super::geometry::Geometry::new(&file)
        .curve(id as u64)
        .unwrap();
    assert!(back.period().is_some());
    let (t0, t1) = curve.domain();
    for i in 0..=50 {
        let t = t0 + (t1 - t0) * i as f64 / 50.0;
        assert!(back.eval(t).dist(curve.eval(t)) < 1e-12);
        assert!(crate::geom::distance_to(&a, back.eval(t)) < crate::tol::LINEAR);
        assert!(crate::geom::distance_to(&b, back.eval(t)) < crate::tol::LINEAR);
    }
}

#[test]
fn ruled_surfaces_are_written_as_the_same_surface() {
    let circle = |z: f64, r: f64| {
        Curve::Circle(Circle {
            frame: Frame::WORLD.translated(Vec3::new(0.0, 0.0, z)),
            radius: r,
        })
    };
    let line = |a: Vec3, b: Vec3| Curve::Line(Line::through(a, b).unwrap().0);
    let cases = [
        Ruled {
            a: circle(0.0, 3.0),
            a_range: (0.0, TAU),
            b: circle(5.0, 2.0),
            b_range: (1.0, 1.0 + TAU),
        },
        Ruled {
            a: line(Vec3::ZERO, Vec3::X),
            a_range: (0.0, 1.0),
            b: Curve::BSpline(
                crate::geom::BSpline::interpolate(&[
                    Vec3::new(0.0, 2.0, 0.0),
                    Vec3::new(0.3, 2.5, 0.0),
                    Vec3::new(0.7, 2.2, 1.0),
                    Vec3::new(1.0, 2.0, 0.0),
                ])
                .unwrap(),
            ),
            b_range: (0.0, 1.0),
        },
    ];
    for r in cases {
        let ruled = Surface::Ruled(Box::new(r));
        let mut w = super::write::Writer::new();
        let id = w.surface(&ruled).unwrap();
        let text = format!(
            "ISO-10303-21;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            w.out
        );
        let file = super::part21::parse(text.as_bytes()).unwrap();
        let mut geo = super::geometry::Geometry::new(&file);
        let Surface::Nurbs(n) = geo.surface(id as u64).unwrap() else {
            panic!("expected a B-spline surface")
        };
        // The B-spline's parameter along the rails need not be the ruled surface's, but each
        // of its rulings must be one of the ruled surface's, run at the same rate.
        let ((u0, u1), _) = n.domain();
        for i in 0..=10 {
            let u = u0 + (u1 - u0) * i as f64 / 10.0;
            let at = ruled.project(n.eval(u, 0.0));
            assert!(at.y.abs() < 1e-9);
            for j in 0..=4 {
                let v = j as f64 / 4.0;
                let d = n.eval(u, v).dist(ruled.eval(at.x, v));
                assert!(d < 1e-9, "{d} at {u},{v}");
            }
        }
    }
}

/// A part of two blocks placed by an assembly under blank names, in inches, as other systems write
/// them. With `cycle`, the part also uses itself.
fn assembly_text(cycle: bool) -> String {
    let part = block("b", [0.0; 3], [1.0; 3]);
    assert!(check::check(&part).is_empty());
    let part = write(&part, "blk").unwrap();
    let data = part
        .split("DATA;\n")
        .nth(1)
        .unwrap()
        .split("ENDSEC;")
        .next()
        .unwrap()
        .replace(
            "(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))",
            "(CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(*))",
        );
    let pd = data
        .lines()
        .find(|l| l.contains("=PRODUCT_DEFINITION('design'"))
        .and_then(|l| l[1..].split('=').next())
        .unwrap()
        .to_string();
    let rep = data
        .lines()
        .find(|l| l.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .and_then(|l| l[1..].split('=').next())
        .unwrap()
        .to_string();
    let extra = format!(
        "#9000=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#9001=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9000);
#9010=PRODUCT('asm','asm','',(#3));
#9011=PRODUCT_DEFINITION_FORMATION('','',#9010);
#9012=PRODUCT_DEFINITION('design','',#9011,#6);
#9013=PRODUCT_DEFINITION_SHAPE('','',#9012);
#9014=SHAPE_REPRESENTATION('asm',(#9020),#9099);
#9015=SHAPE_DEFINITION_REPRESENTATION(#9013,#9014);
#9020=AXIS2_PLACEMENT_3D('',#9021,#9022,#9023);
#9021=CARTESIAN_POINT('',(0.,0.,0.));
#9022=DIRECTION('',(0.,0.,1.));
#9023=DIRECTION('',(1.,0.,0.));
#9030=AXIS2_PLACEMENT_3D('',#9031,#9022,#9023);
#9031=CARTESIAN_POINT('',(10.,0.,0.));
#9040=AXIS2_PLACEMENT_3D('',#9041,#9042,#9023);
#9041=CARTESIAN_POINT('',(0.,0.,5.));
#9042=DIRECTION('',(0.,-1.,0.));
#9099=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9000)) \
       REPRESENTATION_CONTEXT('','3D'));
{}",
        [("9030", "1", "9012"), ("9040", "2", "9012"), ("9030", "3", &pd)]
            .iter()
            .take(if cycle { 3 } else { 2 })
            .map(|(place, k, parent)| format!(
                "#91{k}0=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{k}',' ','',#{parent},#{pd},$);
#91{k}1=ITEM_DEFINED_TRANSFORMATION('','',#9020,#{place});
#91{k}2=(REPRESENTATION_RELATIONSHIP('','',#{rep},#9014) \
       REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#91{k}1) SHAPE_REPRESENTATION_RELATIONSHIP());
#91{k}3=PRODUCT_DEFINITION_SHAPE('','',#91{k}0);
#91{k}4=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#91{k}2,#91{k}3);
"
            ))
            .collect::<String>()
    );
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_NAME('a','',(''),(''),'','other','');\nENDSEC;\nDATA;\n\
         {data}{extra}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

#[test]
fn assemblies_place_each_instance_in_file_units() {
    let text = assembly_text(false);
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let b = &imp.brep;
    assert_eq!(b.solid_ids().count(), 2);
    let inch: f64 = 25.4;
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let holder = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let solid = step_ids(&file, "MANIFOLD_SOLID_BREP")[0];
    let sources = step_ids(&file, "ADVANCED_FACE");
    let placements = [
        (9110, Transform::IDENTITY.r, Vec3::new(10.0, 0.0, 0.0)),
        (
            9120,
            [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]],
            Vec3::new(0.0, 0.0, 5.0),
        ),
    ];
    assert_eq!(imp.bodies.len(), 2);
    assert_eq!(imp.face_sources, sources.repeat(2));
    for (i, (used, m, t)) in placements.into_iter().enumerate() {
        let body = &imp.bodies[i];
        assert_eq!(body.step_id, solid);
        assert_eq!(body.representation, Some(holder));
        assert_eq!(body.path, [9012, used, holder]);
        assert_eq!(body.instance, [" "]);
        assert_eq!(body.uses, [used]);
        assert_eq!(body.placement, Affine { m, t });
        let (copy, ids) = imp.body(i);
        assert_eq!(copy.solid_ids().count(), 1);
        assert!(check::check(&copy).is_empty());
        assert_eq!(ids.len(), copy.face_count());
        assert_eq!(ids, sources);
        assert!((measure::bbox(&copy).min.x - t.x).abs() < 1e-9);
    }
    assert!((measure::volume(b) - 2.0 * inch.powi(3)).abs() < 1e-9 * inch.powi(3));
    let bb = measure::bbox(b);
    // The first block moves 10 mm along x; the second turns y→z, z→−y and rises 5 mm.
    assert!(
        (bb.min - Vec3::new(0.0, -inch, 0.0)).max_abs() < 1e-9,
        "{bb:?}"
    );
    assert!(
        (bb.max - Vec3::new(10.0 + inch, inch, 5.0 + inch)).max_abs() < 1e-9,
        "{bb:?}"
    );
    assert_eq!(b.name_counts().get("imp.face_0"), Some(&1));
    assert_eq!(b.name_counts().len(), 12);
}

/// The `edge_start` and `edge_end` of `EDGE_CURVE` `id`.
fn edge_curve_ends(file: &super::part21::File, id: u64) -> (u64, u64) {
    let a = file.get(id).and_then(|e| e.part("EDGE_CURVE")).unwrap();
    (a[1].as_ref().unwrap(), a[2].as_ref().unwrap())
}

/// The point of `VERTEX_POINT` `id`, in a file in millimetres.
fn vertex_point_at(file: &super::part21::File, id: u64) -> Point3 {
    let a = file.get(id).and_then(|e| e.part("VERTEX_POINT")).unwrap();
    super::geometry::Geometry::new(file)
        .point(a[1].as_ref().unwrap())
        .unwrap()
}

/// The `VERTEX_POINT` an edge read from `source` starts at.
fn first_vertex(file: &super::part21::File, source: EdgeSource) -> u64 {
    let (start, end) = edge_curve_ends(file, source.step_id);
    if source.reversed { end } else { start }
}

/// A block written and read back: each of its 12 edges is one of the file's 12 `EDGE_CURVE`s and
/// starts where its sense says, and each of its 8 vertices one of the 8 `VERTEX_POINT`s, at its
/// point.
#[test]
fn a_block_read_back_names_the_step_edge_and_vertex_of_each_edge_and_vertex() {
    let text = write(&block("b", [0.0; 3], [10.0, 20.0, 30.0]), "part").unwrap();
    let imp = read(text.as_bytes(), "imp").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let c = &imp.brep;
    assert_eq!(c.edge_ids().count(), 12);
    assert_eq!(imp.edge_sources.len(), 12);
    let mut ids = Vec::new();
    for (e, sources) in c.edge_ids().zip(&imp.edge_sources) {
        let &[source] = &sources[..] else {
            panic!("edge {e:?} from {sources:?}");
        };
        ids.push(source.step_id);
        let start = c.edge(e).start;
        let first = first_vertex(&file, source);
        assert_eq!(imp.vertex_sources[start.index()], [first]);
        assert!(c.vertex(start).point.dist(vertex_point_at(&file, first)) < 1e-12);
    }
    ids.sort_unstable();
    assert_eq!(ids, step_ids(&file, "EDGE_CURVE"));
    assert_eq!(c.vertex_ids().count(), 8);
    let mut vertices = Vec::new();
    for (v, sources) in c.vertex_ids().zip(&imp.vertex_sources) {
        let &[id] = &sources[..] else {
            panic!("vertex {v:?} from {sources:?}");
        };
        assert!(c.vertex(v).point.dist(vertex_point_at(&file, id)) < 1e-12);
        vertices.push(id);
    }
    vertices.sort_unstable();
    assert_eq!(vertices, step_ids(&file, "VERTEX_POINT"));
}

/// An `EDGE_CURVE` written from its other end, with `same_sense` turned and each
/// `ORIENTED_EDGE` of it turned, is the same edge used the same ways: the solid reads the same,
/// and only that edge's sense differs.
#[test]
fn an_edge_curve_written_from_its_other_end_differs_only_in_its_sense() {
    let text = write(&block("b", [0.0; 3], [10.0, 20.0, 30.0]), "part").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let turned_id = step_ids(&file, "EDGE_CURVE")[0];
    let (start, end) = edge_curve_ends(&file, turned_id);
    let line = format!("#{turned_id}=EDGE_CURVE('',#{start},#{end},");
    let rest = &text[text.find(&line).unwrap() + line.len()..];
    let curve = &rest[..rest.find(',').unwrap()];
    let mut turned_text = text.replace(
        &format!("{line}{curve},.T.)"),
        &format!("#{turned_id}=EDGE_CURVE('',#{end},#{start},{curve},.F.)"),
    );
    let [along, against] = ["T", "F"].map(|o| format!("ORIENTED_EDGE('',*,*,#{turned_id},.{o}.)"));
    turned_text = turned_text
        .replace(&along, "@")
        .replace(&against, &along)
        .replace('@', &against);
    assert_eq!(
        text.matches(&along).count() + text.matches(&against).count(),
        2
    );
    assert_eq!(
        text.matches(&along).count(),
        turned_text.matches(&against).count()
    );
    let (imp, turned) = (
        read(text.as_bytes(), "imp").unwrap(),
        read(turned_text.as_bytes(), "imp").unwrap(),
    );
    assert!(turned.rejected.is_empty(), "{:?}", turned.rejected);
    // The reader meets the turned edge's ends the other way round, so they are numbered so.
    let (b, c) = (&imp.brep, &turned.brep);
    let ends = |x: &Brep, e| [x.edge(e).start, x.edge(e).end].map(|v| x.vertex(v).point);
    assert_eq!(b.edge_ids().count(), c.edge_ids().count());
    for (e, f) in b.edge_ids().zip(c.edge_ids()) {
        assert_eq!(ends(b, e), ends(c, f));
        assert_eq!(b.edge(e).range, c.edge(f).range);
    }
    let source_at = |p: Point3| {
        c.vertex_ids()
            .find(|&w| c.vertex(w).point == p)
            .map(|w| &turned.vertex_sources[w.index()])
    };
    assert_eq!(b.vertex_ids().count(), c.vertex_ids().count());
    for v in b.vertex_ids() {
        assert_eq!(
            source_at(b.vertex(v).point),
            Some(&imp.vertex_sources[v.index()])
        );
    }
    assert_eq!(imp.face_sources, turned.face_sources);
    let (vb, vc) = (measure::volume(b), measure::volume(c));
    assert!((vb - vc).abs() <= 1e-12 * vb, "volume {vc} vs {vb}");
    let mut changed = 0;
    for (x, y) in imp.edge_sources.iter().zip(&turned.edge_sources) {
        if x[0].step_id == turned_id {
            let turned = EdgeSource {
                reversed: !x[0].reversed,
                ..x[0]
            };
            assert_eq!(y, &[turned]);
            changed += 1;
        } else {
            assert_eq!(x, y);
        }
    }
    assert_eq!(changed, 1);
}

/// [`block_touching_itself_along_a_line`]: the edge read from the two `EDGE_CURVE`s along the
/// contact lists both, each in its sense, and every other edge its one; each end of it lists the
/// two `VERTEX_POINT`s there, and every other vertex its one.
#[test]
fn a_contact_edge_and_its_ends_list_each_step_instance_they_were_joined_from() {
    let text = write(&block_touching_itself_along_a_line(), "part").unwrap();
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let c = &imp.brep;
    let contact: Vec<_> = c.radial_edges().collect();
    assert_eq!(contact.len(), 1);
    let mut listed = Vec::new();
    for e in c.edge_ids().filter(|&e| !c.edge(e).is_degenerate()) {
        let sources = &imp.edge_sources[e.index()];
        listed.extend(sources.iter().map(|s| s.step_id));
        if e != contact[0] {
            assert_eq!(sources.len(), 1, "edge {e:?} from {sources:?}");
            continue;
        }
        assert_eq!(sources.len(), 2, "{sources:?}");
        let edge = c.edge(e);
        let (p, q) = (c.vertex(edge.start).point, c.vertex(edge.end).point);
        for source in sources {
            let (start, end) = edge_curve_ends(&file, source.step_id);
            let (s, t) = (vertex_point_at(&file, start), vertex_point_at(&file, end));
            let at = |a: Point3, b: Point3| a.dist(b) < 1e-9;
            assert!(at(s, p) && at(t, q) || at(s, q) && at(t, p));
            assert_eq!(source.reversed, at(s, q), "{source:?}");
        }
    }
    listed.sort_unstable();
    assert_eq!(listed, step_ids(&file, "EDGE_CURVE"));
    let ends = [c.edge(contact[0]).start, c.edge(contact[0]).end];
    let mut listed: Vec<u64> = Vec::new();
    for (v, sources) in c.vertex_ids().zip(&imp.vertex_sources) {
        let n = if ends.contains(&v) { 2 } else { 1 };
        assert_eq!(sources.len(), n, "vertex {v:?} from {sources:?}");
        for &id in sources {
            assert!(c.vertex(v).point.dist(vertex_point_at(&file, id)) < 1e-9);
        }
        listed.extend(sources);
    }
    listed.sort_unstable();
    assert_eq!(listed, step_ids(&file, "VERTEX_POINT"));
}

/// The `EDGE_CURVE`s and the `VERTEX_POINT`s of the one solid in `file`, each in the order a read
/// meets it: its shell's faces in turn, each face's bounds, each bound's edges, and each edge's
/// `edge_start` and `edge_end`.
fn met_in_order(file: &super::part21::File) -> (Vec<u64>, Vec<u64>) {
    let params = |id: u64| {
        let e = file.get(id).unwrap();
        e.part(e.kind()).unwrap()
    };
    let list = |id: u64| -> Vec<u64> {
        let a = params(id);
        let items = a[1].as_list().unwrap();
        items.iter().map(|p| p.as_ref().unwrap()).collect()
    };
    let (mut edges, mut vertices) = (Vec::new(), Vec::new());
    let &[shell] = &step_ids(file, "CLOSED_SHELL")[..] else {
        panic!("not one shell");
    };
    for face in list(shell) {
        for bound in list(face) {
            for used in list(params(bound)[1].as_ref().unwrap()) {
                let edge = params(used)[3].as_ref().unwrap();
                if edges.contains(&edge) {
                    continue;
                }
                edges.push(edge);
                let (start, end) = edge_curve_ends(file, edge);
                for v in [start, end] {
                    if !vertices.contains(&v) {
                        vertices.push(v);
                    }
                }
            }
        }
    }
    (edges, vertices)
}

/// [`block_touching_itself_along_a_line`] written, and written again with its shell's faces listed
/// the other way round: the read keeps the first `EDGE_CURVE` and `VERTEX_POINT` it meets along
/// the contact and lists it first, so the two files list them in opposite orders.
#[test]
fn a_contact_lists_the_step_instance_the_read_kept_first() {
    let text = write(&block_touching_itself_along_a_line(), "part").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let shell = step_ids(&file, "CLOSED_SHELL")[0];
    let line = &text[text.find(&format!("#{shell}=CLOSED_SHELL(")).unwrap()..];
    let line = &line[..line.find(';').unwrap()];
    let (open, close) = (line.find("(#").unwrap() + 1, line.rfind(')').unwrap() - 1);
    let mut faces: Vec<&str> = line[open..close].split(',').collect();
    faces.reverse();
    let turned_line = format!("{}{}{}", &line[..open], faces.join(","), &line[close..]);
    let turned_text = text.replace(line, &turned_line);
    assert_ne!(turned_text, text);
    // The contact edge's sources and its two ends', each checked against the order the read meets
    // them.
    let listed = |text: &str| {
        let imp = read(text.as_bytes(), "imp").unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        let (edges, vertices) = met_in_order(&super::part21::parse(text.as_bytes()).unwrap());
        let met = |ids: &[u64], order: &[u64]| {
            let at: Vec<_> = ids
                .iter()
                .map(|id| order.iter().position(|m| m == id).unwrap())
                .collect();
            assert!(ids.len() == 2 && at.is_sorted(), "{ids:?} met at {at:?}");
            ids.to_vec()
        };
        let c = &imp.brep;
        let &[e] = &c.radial_edges().collect::<Vec<_>>()[..] else {
            panic!("not one contact edge");
        };
        let sources: Vec<u64> = imp.edge_sources[e.index()]
            .iter()
            .map(|s| s.step_id)
            .collect();
        let ends = [c.edge(e).start, c.edge(e).end]
            .map(|v| met(&imp.vertex_sources[v.index()], &vertices));
        (met(&sources, &edges), ends)
    };
    let (edges, ends) = listed(&text);
    let (turned_edges, turned_ends) = listed(&turned_text);
    let back = |ids: &[u64]| ids.iter().rev().copied().collect::<Vec<_>>();
    assert_eq!(turned_edges, back(&edges));
    for end in &ends {
        assert!(
            turned_ends.contains(&back(end)),
            "{turned_ends:?} vs {ends:?}"
        );
    }
}

/// A band of a linear extrusion read from `extrusion-band.step`, whose four closed `EDGE_CURVE`s
/// all have `same_sense` true. The read splits two of them at a vertex of its own each, from which
/// it runs the seams of the two curved faces: those vertices and seams come from nothing in the
/// file, and the halves of each split edge both come from it, in its sense.
#[test]
fn the_vertices_and_seams_a_read_makes_name_no_step_instance() {
    let text = include_bytes!("fixtures/extrusion-band.step");
    let imp = read(text, "tube").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let c = &imp.brep;
    assert_eq!(c.edge_ids().count(), 8);
    let made = imp.vertex_sources.iter().filter(|s| s.is_empty()).count();
    assert_eq!(made, 2);
    let mut vertices: Vec<u64> = imp.vertex_sources.concat();
    vertices.sort_unstable();
    assert_eq!(vertices, [15, 23, 31, 39]);
    let mut seams = 0;
    let mut pieces: std::collections::BTreeMap<u64, Vec<bool>> = Default::default();
    for e in c.edge_ids() {
        let sources = &imp.edge_sources[e.index()];
        match &sources[..] {
            [] => {
                let faces: Vec<_> = c.edge_uses(e).iter().map(|&u| c.coedge_face(u)).collect();
                assert!(
                    faces.len() == 2 && faces[0] == faces[1],
                    "{e:?} in {faces:?}"
                );
                seams += 1;
            }
            &[source] => pieces
                .entry(source.step_id)
                .or_default()
                .push(source.reversed),
            _ => panic!("edge {e:?} from {sources:?}"),
        }
    }
    assert_eq!(seams, 2);
    assert_eq!(pieces.keys().copied().collect::<Vec<_>>(), [21, 29, 37, 45]);
    assert_eq!(
        pieces.values().filter(|halves| halves.len() == 2).count(),
        2
    );
    assert!(pieces.values().flatten().all(|&reversed| !reversed));
}

/// The band of [`the_vertices_and_seams_a_read_makes_name_no_step_instance`] with its closed
/// `EDGE_CURVE` #21 written against its circle, `same_sense` false and both its `ORIENTED_EDGE`s
/// turned: the same solid, each piece of #21 now reversed and every other piece still not.
#[test]
fn a_closed_edge_curve_against_its_curve_reads_reversed() {
    let text = std::str::from_utf8(include_bytes!("fixtures/extrusion-band.step")).unwrap();
    let mut turned_text = text.to_owned();
    for (from, to) in [
        (
            "#21=EDGE_CURVE('',#15,#15,#20,.T.)",
            "#21=EDGE_CURVE('',#15,#15,#20,.F.)",
        ),
        (
            "#46=ORIENTED_EDGE('',*,*,#21,.T.)",
            "#46=ORIENTED_EDGE('',*,*,#21,.F.)",
        ),
        (
            "#65=ORIENTED_EDGE('',*,*,#21,.F.)",
            "#65=ORIENTED_EDGE('',*,*,#21,.T.)",
        ),
    ] {
        assert_eq!(turned_text.matches(from).count(), 1, "{from}");
        turned_text = turned_text.replace(from, to);
    }
    let (imp, turned) = (
        read(text.as_bytes(), "tube").unwrap(),
        read(turned_text.as_bytes(), "tube").unwrap(),
    );
    assert!(turned.rejected.is_empty(), "{:?}", turned.rejected);
    let (vb, vc) = (measure::volume(&imp.brep), measure::volume(&turned.brep));
    assert!((vb - vc).abs() <= 1e-12 * vb, "volume {vc} vs {vb}");
    assert_eq!(imp.edge_sources.len(), turned.edge_sources.len());
    let pieces: Vec<_> = turned.edge_sources.iter().flatten().collect();
    assert_eq!(pieces.iter().filter(|s| s.step_id == 21).count(), 2);
    for s in pieces {
        assert_eq!(s.reversed, s.step_id == 21, "{s:?}");
    }
}

/// Each instance of a two-instance assembly copied on its own: each face, edge and vertex of the
/// copy maps to the import's it copies, through which the import's sources read, and the two copies
/// between them copy each of the import's once.
#[test]
fn a_body_copied_on_its_own_maps_each_entity_to_the_one_it_copies() {
    let text = assembly_text(false);
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let b = &imp.brep;
    assert_eq!(imp.edge_sources.len(), b.edge_ids().count());
    assert_eq!(imp.vertex_sources.len(), b.vertex_ids().count());
    let ends = |x: &Brep, e| [x.edge(e).start, x.edge(e).end].map(|v| x.vertex(v).point);
    let edges_of = |x: &Brep, f| -> Vec<_> {
        x.face(f)
            .loops
            .iter()
            .flat_map(|&l| x.lp(l).coedges.iter().map(|&c| x.coedge(c).edge))
            .collect()
    };
    let (mut faces, mut edges, mut vertices) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..2 {
        let copy = imp.body_copy(i);
        let c = &copy.brep;
        assert_eq!(copy.faces.len(), c.face_count());
        assert_eq!(copy.edges.len(), c.edge_ids().count());
        assert_eq!(copy.vertices.len(), c.vertex_ids().count());
        for (v, &from) in c.vertex_ids().zip(&copy.vertices) {
            assert_eq!(c.vertex(v).point, b.vertex(from).point);
            assert_eq!(imp.vertex_sources[from.index()].len(), 1);
        }
        for (e, &from) in c.edge_ids().zip(&copy.edges) {
            assert_eq!(ends(c, e), ends(b, from));
            assert_eq!(imp.edge_sources[from.index()].len(), 1);
        }
        for (f, &from) in c.face_ids().zip(&copy.faces) {
            let copied: Vec<_> = edges_of(c, f)
                .into_iter()
                .map(|e| copy.edges[e.index()])
                .collect();
            assert_eq!(copied, edges_of(b, from));
        }
        let sources: Vec<_> = copy
            .faces
            .iter()
            .map(|f| imp.face_sources[f.index()])
            .collect();
        assert_eq!(imp.body(i).1, sources);
        faces.extend(copy.faces);
        edges.extend(copy.edges);
        vertices.extend(copy.vertices);
    }
    faces.sort_unstable();
    edges.sort_unstable();
    vertices.sort_unstable();
    assert_eq!(faces, b.face_ids().collect::<Vec<_>>());
    assert_eq!(edges, b.edge_ids().collect::<Vec<_>>());
    assert_eq!(vertices, b.vertex_ids().collect::<Vec<_>>());
}

/// [`assembly_text`] used once, 10 mm along x, by a root that gives it no shape definition.
fn subassembly_text() -> String {
    assembly_text(false).replace(
        "#9015=SHAPE_DEFINITION_REPRESENTATION(#9013,#9014);",
        "#9200=PRODUCT('root','root','',(#3));
#9201=PRODUCT_DEFINITION_FORMATION('','',#9200);
#9202=PRODUCT_DEFINITION('design','',#9201,#6);
#9203=PRODUCT_DEFINITION_SHAPE('','',#9202);
#9204=SHAPE_REPRESENTATION('root',(#9030),#9099);
#9205=SHAPE_DEFINITION_REPRESENTATION(#9203,#9204);
#9206=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','subassembly','',#9202,#9012,$);
#9207=PRODUCT_DEFINITION_SHAPE('','',#9206);
#9208=ITEM_DEFINED_TRANSFORMATION('','',#9020,#9030);
#9209=(REPRESENTATION_RELATIONSHIP('','',#9014,#9204) \
       REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9208) SHAPE_REPRESENTATION_RELATIONSHIP());
#9210=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9209,#9207);",
    )
}

#[test]
fn a_subassembly_without_a_shape_definition_representation_is_placed() {
    let import = read(subassembly_text().as_bytes(), "imp").unwrap();
    assert!(import.rejected.is_empty(), "{:?}", import.rejected);
    assert_eq!(import.bodies.len(), 2);
    assert!((measure::bbox(&import.brep).min.x - 10.0).abs() < crate::tol::LINEAR);
}

#[test]
fn a_part_in_two_subassemblies_keeps_its_material_on_each_path() {
    let text = assembly_text(false);
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let block = step_ids(&file, "PRODUCT_DEFINITION")[0];
    let holder = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    // A root uses the assembly of two blocks, and a second subassembly that uses the block once,
    // 50 mm along y. The block is made of steel.
    let extra = format!(
        "#9050=AXIS2_PLACEMENT_3D('',#9051,#9022,#9023);
#9051=CARTESIAN_POINT('',(0.,50.,0.));
#9200=PRODUCT('root','root','',(#3));
#9201=PRODUCT_DEFINITION_FORMATION('','',#9200);
#9202=PRODUCT_DEFINITION('design','',#9201,#6);
#9203=PRODUCT_DEFINITION_SHAPE('','',#9202);
#9204=SHAPE_REPRESENTATION('root',(#9020,#9050),#9099);
#9205=SHAPE_DEFINITION_REPRESENTATION(#9203,#9204);
#9210=NEXT_ASSEMBLY_USAGE_OCCURRENCE('10','pair','',#9202,#9012,$);
#9211=PRODUCT_DEFINITION_SHAPE('','',#9210);
#9212=ITEM_DEFINED_TRANSFORMATION('','',#9020,#9020);
#9213=(REPRESENTATION_RELATIONSHIP('','',#9014,#9204) \
       REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9212) SHAPE_REPRESENTATION_RELATIONSHIP());
#9214=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9213,#9211);
#9220=NEXT_ASSEMBLY_USAGE_OCCURRENCE('11','side','',#9202,#9302,$);
#9221=PRODUCT_DEFINITION_SHAPE('','',#9220);
#9222=ITEM_DEFINED_TRANSFORMATION('','',#9020,#9050);
#9223=(REPRESENTATION_RELATIONSHIP('','',#9304,#9204) \
       REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9222) SHAPE_REPRESENTATION_RELATIONSHIP());
#9224=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9223,#9221);
#9300=PRODUCT('side','side','',(#3));
#9301=PRODUCT_DEFINITION_FORMATION('','',#9300);
#9302=PRODUCT_DEFINITION('design','',#9301,#6);
#9303=PRODUCT_DEFINITION_SHAPE('','',#9302);
#9304=SHAPE_REPRESENTATION('side',(#9020),#9099);
#9305=SHAPE_DEFINITION_REPRESENTATION(#9303,#9304);
#9310=NEXT_ASSEMBLY_USAGE_OCCURRENCE('12','block','',#9302,#{block},$);
#9311=PRODUCT_DEFINITION_SHAPE('','',#9310);
#9312=ITEM_DEFINED_TRANSFORMATION('','',#9020,#9020);
#9313=(REPRESENTATION_RELATIONSHIP('','',#{holder},#9304) \
       REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#9312) SHAPE_REPRESENTATION_RELATIONSHIP());
#9314=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#9313,#9311);
#9400=PROPERTY_DEFINITION('material property','',#{block});
#9401=REPRESENTATION_CONTEXT('','');
#9402=REPRESENTATION('material name',(#9403),#9401);
#9403=DESCRIPTIVE_REPRESENTATION_ITEM('steel','steel');
#9404=PROPERTY_DEFINITION_REPRESENTATION(#9400,#9402);
ENDSEC;\nEND-ISO-10303-21;\n"
    );
    let text = text.replace("ENDSEC;\nEND-ISO-10303-21;\n", &extra);
    let import = read(text.as_bytes(), "imp").unwrap();
    assert!(import.rejected.is_empty(), "{:?}", import.rejected);
    let paths: Vec<&[u64]> = import.bodies.iter().map(|b| &b.path[..]).collect();
    let want: [&[u64]; 3] = [
        &[9202, 9210, 9110, holder],
        &[9202, 9210, 9120, holder],
        &[9202, 9220, 9310, holder],
    ];
    assert_eq!(paths, want);
    for body in &import.bodies {
        assert_eq!(body.name.as_deref(), Some("blk"));
        let steel = super::Material {
            id: "steel".into(),
            name: "steel".into(),
        };
        assert_eq!(body.material, Some(steel));
    }
    // The block in the second subassembly lies where that subassembly puts it.
    assert_eq!(import.bodies[2].placement.t, Vec3::new(0.0, 50.0, 0.0));
}

#[test]
fn a_subassembly_whose_use_has_no_parent_is_not_read_as_a_root() {
    for parent in ["$", "#999999"] {
        let text = subassembly_text().replace(
            "'subassembly','',#9202,",
            &format!("'subassembly','',{parent},"),
        );
        let import = read(text.as_bytes(), "imp").unwrap();
        assert!(import.bodies.is_empty(), "{parent}");
        assert_eq!(import.rejected.len(), 1, "{:?}", import.rejected);
        assert!(
            import.rejected[0].contains("STEP #9206:"),
            "{:?}",
            import.rejected
        );
    }
}

/// The text of `b` written as STEP with the point of its first vertex moved by `d`.
fn with_vertex_moved(b: &Brep, d: Vec3) -> String {
    let text = write(b, "blk").unwrap();
    let vp = text.lines().find(|l| l.contains("=VERTEX_POINT(")).unwrap();
    with_point_moved(&text, vp, d)
}

/// `text`, a file this kernel wrote, with the point of its vertex `vp`, a line of it, moved by `d`,
/// and written by another system, so that a read heals it rather than keeping it as it was written.
fn with_point_moved(text: &str, vp: &str, d: Vec3) -> String {
    let pid = vp.split('#').nth(2).unwrap().trim_end_matches(");");
    let head = format!("#{pid}=CARTESIAN_POINT('',(");
    let line = text.lines().find(|l| l.starts_with(&head)).unwrap();
    let xyz: Vec<f64> = line[head.len()..line.len() - 3]
        .split(',')
        .map(|x| x.parse().unwrap())
        .collect();
    // A new point, so geometry that shared the vertex's point stays where it was.
    let moved = format!(
        "#99999=CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
        xyz[0] + d.x,
        xyz[1] + d.y,
        xyz[2] + d.z
    );
    let vp_moved = vp.replace(&format!("#{pid})"), "#99999)");
    text.replace(vp, &vp_moved)
        .replace("ENDSEC;\nEND-ISO", &format!("{moved}ENDSEC;\nEND-ISO"))
        .replace("'springrep'", "'other'")
}

#[test]
fn a_vertex_off_its_faces_is_moved_back_onto_them() {
    let blk = block("b", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let text = with_vertex_moved(&blk, Vec3::new(2e-5, -1e-5, 3e-5));
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    assert!((measure::volume(&imp.brep) - 120.0).abs() < 1e-9);
    let bb = measure::bbox(&imp.brep);
    assert!(
        bb.min
            .max_abs()
            .max((bb.max - Vec3::new(10.0, 4.0, 3.0)).max_abs())
            < 1e-9
    );
}

#[test]
fn faces_that_do_not_meet_are_rejected_not_widened() {
    // A vertex a millimetre off its corner is far past anything healing may move.
    let blk = block("b", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let text = with_vertex_moved(&blk, Vec3::new(1.0, 0.0, 0.0));
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert_eq!(imp.brep.solid_ids().count(), 0);
    assert_eq!(imp.rejected.len(), 1);
}

#[test]
fn reference_cycles_and_short_points_are_errors() {
    assert!(read(assembly_text(true).as_bytes(), "imp").is_err());
    let blk = block("b", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let text = write(&blk, "blk").unwrap();
    let line = |kind: &str| {
        let l = text.lines().find(|l| l.contains(kind)).unwrap();
        (l.to_string(), l.split('=').next().unwrap().to_string())
    };
    let (vp, vid) = line("=VERTEX_POINT(");
    let (pl, pid) = line("=PLANE(");
    let (cp, _) = line("=CARTESIAN_POINT(");
    let mutants = [
        text.replace(&vp, &format!("{vid}=VERTEX_POINT('',{vid});")),
        text.replace(
            &pl,
            &format!("{pid}=RECTANGULAR_TRIMMED_SURFACE('',{pid},0.,1.,0.,1.,.T.,.T.);"),
        ),
        text.replace(
            &cp,
            &format!(
                "{}=CARTESIAN_POINT('',(1.0));",
                cp.split('=').next().unwrap()
            ),
        ),
    ];
    for m in mutants {
        let imp = read(m.as_bytes(), "imp").unwrap();
        assert_eq!(imp.brep.solid_ids().count(), 0);
        assert_eq!(imp.rejected.len(), 1, "{:?}", imp.rejected);
    }
}

/// A block with one vertical edge rounded: the round is a cylinder tangent to two planes.
pub(super) fn rounded_block() -> Brep {
    let (w, h, r) = (10.0, 6.0, 1.0);
    let line = |a: (f64, f64), b: (f64, f64), name: &str| {
        seg(
            Segment::Line {
                a: Vec2::new(a.0, a.1),
                b: Vec2::new(b.0, b.1),
            },
            name,
        )
    };
    let round = seg(
        Segment::Arc {
            center: Vec2::new(w - r, h - r),
            radius: r,
            start: 0.0,
            sweep: PI / 2.0,
        },
        "round",
    );
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line((0.0, 0.0), (w, 0.0), "s"),
                line((w, 0.0), (w, h - r), "e"),
                round,
                line((w - r, h), (0.0, h), "n"),
                line((0.0, h), (0.0, 0.0), "w"),
            ],
        }],
    };
    extrude(&p, &Frame::WORLD, 3.0, "rb").unwrap()
}

/// `b` written as another system's STEP with every cylinder's radius grown by `dr`, so the
/// rounds no longer touch the sides they are tangent to.
pub(super) fn with_rounds_grown(b: &Brep, dr: f64) -> String {
    let text = write(b, "rb").unwrap().replace("'springrep'", "'other'");
    text.lines()
        .map(|l| match l.find("=CYLINDRICAL_SURFACE(") {
            Some(_) => {
                let (head, r) = l.rsplit_once(',').unwrap();
                let r: f64 = r.trim_end_matches(");").parse().unwrap();
                format!("{head},{:?});", r + dr)
            }
            None => l.to_string(),
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn faces_held_apart_are_closed_by_moving_their_surfaces() {
    let b = rounded_block();
    let dr = 3e-5;
    let imp = read(with_rounds_grown(&b, dr).as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    assert_eq!(imp.healed.len(), 1);
    let h = &imp.healed[0];
    assert!(h.moved >= 0.5 * dr && h.moved <= 0.05, "{h:?}");
    assert!(h.surfaces > 0.0 && h.surfaces <= h.moved, "{h:?}");
    // Moving surfaces by at most `surfaces` changes the volume by at most that times the area.
    let (v0, v1) = (measure::volume(&b), measure::volume(&imp.brep));
    assert!(
        (v1 - v0).abs() <= measure::area(&b) * h.surfaces,
        "{v1} vs {v0}"
    );
}

#[test]
fn geometry_healing_may_not_close_is_kept_with_the_tolerances_it_measures() {
    // The rounds grown 0.2 mm: healing would move a surface 0.15 mm, more than it may, so the
    // file's surfaces stay and the round's four edges and four vertices hold the gap, whatever
    // the file states. An end arc of the round takes a curve between its faces instead, out on
    // the grown round mid-way along it: that moves it 0.2 mm, and the report says so.
    let imp = read(with_rounds_grown(&rounded_block(), 0.2).as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.healed.len(), 1, "{:?}", imp.healed);
    let h = &imp.healed[0];
    assert!(
        h.what.starts_with("edge #") && (h.moved - 0.2).abs() < 0.005 && h.surfaces == 0.0,
        "{h:?}"
    );
    assert!(check::check(&imp.brep).is_empty());
    assert_eq!((imp.tolerant[0].vertices, imp.tolerant[0].edges), (4, 4));
    assert!(
        (imp.tolerant[0].largest - 0.3).abs() < 1e-6,
        "{:?}",
        imp.tolerant
    );
}

#[test]
fn a_gap_too_wide_to_tell_an_edge_s_ends_apart_is_rejected() {
    // Grown 0.5 mm, the round's edges need tolerances of 0.75 mm, and vertices 1.4 mm apart are
    // then one point within them: the solid has no definite shape, whatever the file states.
    let text = with_uncertainty(&with_rounds_grown(&rounded_block(), 0.5), 5.0);
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert_eq!(imp.brep.solid_ids().count(), 0);
    let why = &imp.rejected[0];
    assert!(
        why.contains("within the tolerance, so the same point")
            || why.contains("too far for an edge"),
        "{why}"
    );
}

/// `text` with its file's stated uncertainty set to `mm`.
fn with_uncertainty(text: &str, mm: f64) -> String {
    let head = "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(";
    let at = text.find(head).unwrap() + head.len();
    let end = at + text[at..].find(')').unwrap();
    format!("{}{mm:?}{}", &text[..at], &text[end..])
}

/// The rounded block's rounds grown by 0.2 mm, past what healing may move (0.05 mm): the round
/// misses the two sides it was tangent to, and its two end arcs, by 0.2 mm.
fn rounds_held_apart(uncertainty: f64) -> super::Import {
    let text = with_uncertainty(&with_rounds_grown(&rounded_block(), 0.2), uncertainty);
    read(text.as_bytes(), "imp").unwrap()
}

#[test]
fn faces_held_apart_within_the_files_uncertainty_keep_local_tolerances() {
    let imp = rounds_held_apart(0.4);
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(imp.healed.is_empty());
    assert!(check::check(&imp.brep).is_empty());
    // The round's two lines and two arcs, and the four vertices they end at, each 0.2 mm off it,
    // get 1.5 times that; every other edge and vertex lies on its faces.
    let (vs, es) = imp.brep.tolerant();
    assert_eq!((vs.len(), es.len()), (4, 4));
    for t in vs.iter().map(|x| x.1).chain(es.iter().map(|x| x.1)) {
        assert!((t - 0.3).abs() < 1e-6, "{t}");
    }
    assert_eq!(imp.tolerant.len(), 1);
    assert_eq!((imp.tolerant[0].vertices, imp.tolerant[0].edges), (4, 4));
    // Faces bounded by edges that miss them by at most 0.3 enclose the block to within its
    // area times that.
    let b = rounded_block();
    let (v0, v1) = (measure::volume(&b), measure::volume(&imp.brep));
    assert!((v1 - v0).abs() <= 0.3 * measure::area(&b), "{v1} vs {v0}");
    // Clearing the tolerances leaves edges that miss their faces.
    let mut exact = imp.brep.clone();
    for (e, _) in es {
        exact.set_edge_tolerance(e, crate::tol::LINEAR);
    }
    for (v, _) in vs {
        exact.set_vertex_tolerance(v, crate::tol::LINEAR);
    }
    assert!(!check::check(&exact).is_empty());
}

#[test]
fn gaps_wider_than_the_file_states_are_kept_and_counted() {
    // The file states 0.15 mm and its round misses by 0.2: the eight tolerances of 0.3 mm are
    // all past what it states, and the report says so.
    let imp = rounds_held_apart(0.15);
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let t = &imp.tolerant[0];
    assert_eq!((t.vertices, t.edges, t.past_stated), (4, 4, 8));
    assert_eq!(t.stated, Some(0.15));
    // Stated at 0.4 mm, none is past it.
    let within = rounds_held_apart(0.4);
    assert_eq!(within.tolerant[0].past_stated, 0);
}

/// `b` written as another system's STEP with its first straight edge's curve bent into a spline
/// through its two vertices whose middle lies `d` off the edge, along the unit vector (1, 1, 1)
/// leaves across it.
fn with_edge_bent(b: &Brep, d: f64) -> String {
    let text = write(b, "b").unwrap().replace("'springrep'", "'other'");
    let ents: crate::hash::HashMap<&str, &str> =
        text.lines().filter_map(|l| l.split_once('=')).collect();
    let refs = |s: &str| -> Vec<String> {
        s.split('#')
            .skip(1)
            .map(|r| {
                format!(
                    "#{}",
                    r.split(|c: char| !c.is_ascii_digit()).next().unwrap()
                )
            })
            .collect()
    };
    let point = |id: &str| -> Vec3 {
        let body = ents[id];
        let inner = &body[body.rfind('(').unwrap() + 1..body.find(')').unwrap()];
        let c: Vec<f64> = inner
            .split(',')
            .map(|x| x.trim().parse().unwrap())
            .collect();
        Vec3::new(c[0], c[1], c[2])
    };
    let (curve, pa, pb) = ents
        .values()
        .filter(|body| body.starts_with("EDGE_CURVE("))
        .find_map(|body| {
            let r = refs(body);
            let geom = ents[r[2].as_str()];
            let curve = match geom.starts_with("SURFACE_CURVE(") {
                true => refs(geom)[0].clone(),
                false => r[2].clone(),
            };
            let vertex = |v: &str| refs(ents[v])[0].clone();
            ents[curve.as_str()]
                .starts_with("LINE(")
                .then(|| (curve, vertex(&r[0]), vertex(&r[1])))
        })
        .unwrap();
    let (a, b) = (point(&pa), point(&pb));
    let along = (b - a).unit_or_zero();
    let diag = Vec3::new(1.0, 1.0, 1.0);
    let off = (diag - along * diag.dot(along)).unit_or_zero();
    // A quadratic's middle lies halfway to its middle control point.
    let m = (a + b) * 0.5 + off * (2.0 * d);
    let old = format!("{curve}={}", ents[curve.as_str()]);
    text.replace(
        &old,
        &format!(
            "{curve}=B_SPLINE_CURVE_WITH_KNOTS('',2,({pa},#99990,{pb}),.UNSPECIFIED.,.F.,.F.,\
             (3,3),(0.,1.),.UNSPECIFIED.);"
        ),
    )
    .replace(
        "ENDSEC;\nEND-ISO",
        &format!(
            "#99990=CARTESIAN_POINT('',({:?},{:?},{:?}));\nENDSEC;\nEND-ISO",
            m.x, m.y, m.z
        ),
    )
}

#[test]
fn an_edge_off_its_faces_past_the_files_uncertainty_takes_a_curve_between_them() {
    // The bent edge's middle lies 0.1 mm off the block's edge along a unit vector across both
    // faces' normals, so off each plane by 0.1/√2, more than the file's 0.05 mm, and healing may
    // move it only 0.05 mm. Between two planes that cross, the curve midway is their line: the
    // block comes back exact, with no local tolerance. Its middle moved the 0.1 mm the bend put
    // it off, square to the line, and the report says so whether or not the file states how
    // closely its geometry meets.
    let b = block("b", [0.0; 3], [10.0, 6.0, 3.0]);
    let bent = with_edge_bent(&b, 0.1);
    for text in [with_uncertainty(&bent, 0.05), bent] {
        let imp = read(text.as_bytes(), "imp").unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert!(check::check(&imp.brep).is_empty());
        assert_eq!(imp.brep.tolerant(), (vec![], vec![]));
        assert!((measure::volume(&imp.brep) - 180.0).abs() < 1e-9);
        assert_eq!(imp.healed.len(), 1, "{:?}", imp.healed);
        let h = &imp.healed[0];
        assert!(h.what.starts_with("edge #"), "{h:?}");
        assert!((h.moved - 0.1).abs() < 1e-6, "{h:?}");
    }
}

#[test]
fn local_tolerances_are_written_as_the_files_uncertainty_and_read_back() {
    let imp = rounds_held_apart(0.4);
    let text = write(&imp.brep, "rb").unwrap();
    assert!(text.contains("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.3"));
    let back = read(text.as_bytes(), "imp").unwrap();
    assert!(back.rejected.is_empty(), "{:?}", back.rejected);
    assert_eq!(back.brep.tolerant(), imp.brep.tolerant());
    let (v0, v1) = (measure::volume(&imp.brep), measure::volume(&back.brep));
    assert!((v1 - v0).abs() <= 1e-9 * v0, "{v1} vs {v0}");
}

#[test]
fn a_solid_kept_with_local_tolerances_reads_back_as_it_was_written() {
    // A vertex 0.03 mm off its corner, in a file that states 0.01: healing would move it further
    // than that, so it is kept where it is. Written, the file states its 0.042 mm tolerance, within
    // which healing could move it; read back, it is still the solid that was written.
    let blk = block("b", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let moved = with_vertex_moved(&blk, Vec3::new(0.01, -0.02, 0.02));
    let imp = read(with_uncertainty(&moved, 0.01).as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.tolerant.len(), 1, "{:?}", imp.healed);
    let back = read(write(&imp.brep, "b").unwrap().as_bytes(), "imp").unwrap();
    assert!(back.rejected.is_empty(), "{:?}", back.rejected);
    assert!(back.healed.is_empty(), "{:?}", back.healed);
    assert_eq!(back.brep.tolerant(), imp.brep.tolerant());
    assert_eq!(measure::bbox(&back.brep), measure::bbox(&imp.brep));
    for (got, want) in [
        (measure::volume(&back.brep), measure::volume(&imp.brep)),
        (measure::area(&back.brep), measure::area(&imp.brep)),
    ] {
        assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    }
}

#[test]
fn a_solid_healed_loosely_further_than_its_file_states_is_kept_and_its_move_reported() {
    // A vertex 0.03 mm off its corner, in a file that states 0.01, read by the last resort alone:
    // healed where it can be, then held by tolerances. The loose heal puts the vertex back on its
    // three planes, 0.03 mm away, further than the file states. That is reported, not refused:
    // only a strict read refuses a solid for being moved, and only past 0.05 mm is a move too far.
    let blk = block("b", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let moved = with_vertex_moved(&blk, Vec3::new(0.01, -0.02, 0.02));
    let text = with_uncertainty(&moved, 0.01);
    super::topology::ONLY_LOOSE.set(true);
    let imp = read(text.as_bytes(), "imp");
    super::topology::ONLY_LOOSE.set(false);
    let imp = imp.unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.healed.len(), 1, "{:?}", imp.healed);
    let far = imp.healed[0].moved;
    assert!((far - 0.03).abs() <= 1e-9, "{:?}", imp.healed);
    assert!(check::check(&imp.brep).is_empty());
    let v = measure::volume(&imp.brep);
    assert!((v - 120.0).abs() <= 1e-9 * 120.0, "{v}");
    // The strict read of the same file refuses it.
    let strict = read_with(text.as_bytes(), "imp", &ReadOptions::default().strict(true)).unwrap();
    assert_eq!(strict.rejected.len(), 1, "{:?}", strict.rejected);
}

#[test]
fn booleans_pass_tolerant_solids_they_do_not_reach() {
    let imp = rounds_held_apart(0.4).brep;
    let far = block("far", [20.0, 0.0, 0.0], [21.0, 1.0, 1.0]);
    let both = boolean::union(&imp, &far).unwrap();
    assert!(check::check(&both).is_empty());
    assert_eq!(both.tolerant().1.len(), 4);
}

#[test]
fn a_cut_away_from_tolerant_entities_stays_exact() {
    // A pocket in the block's top, 4 mm from the round: its edges and vertices are kernel-made
    // and touch nothing tolerant, so only the round's 4 edges and 4 vertices keep 0.3 mm.
    let imp = rounds_held_apart(0.4).brep;
    let pocket = block("pocket", [2.0, 2.0, 2.0], [4.0, 3.0, 4.0]);
    let cut = boolean::difference(&imp, &pocket).unwrap();
    assert!(check::check(&cut).is_empty());
    let (vs, es) = cut.tolerant();
    assert_eq!((vs.len(), es.len()), (4, 4));
    // The pocket takes 2 x 1 x 1 mm³ of exact material.
    let lost = measure::volume(&imp) - measure::volume(&cut);
    assert!((lost - 2.0).abs() < 1e-9, "{lost}");
}

#[test]
fn a_cut_through_tolerant_edges_gives_its_vertices_their_tolerance() {
    // A slab z 1..2 across the whole block cuts the round's two tolerant lines at z = 1 and 2: the
    // four new vertices on them inherit the lines' 0.3 mm (D. J. Jackson, "Boundary
    // representation modelling with local tolerances", Solid Modeling '95), the lines split into
    // four tolerant pieces, and the two arcs keep theirs. What remains is two solids.
    let imp = rounds_held_apart(0.4).brep;
    let slab = block("slab", [-1.0, -1.0, 1.0], [12.0, 8.0, 2.0]);
    let cut = boolean::difference(&imp, &slab).unwrap();
    assert!(check::check(&cut).is_empty());
    assert_eq!(cut.solid_ids().count(), 2);
    let (vs, es) = cut.tolerant();
    assert_eq!((vs.len(), es.len()), (8, 6));
    for t in vs.iter().map(|x| x.1).chain(es.iter().map(|x| x.1)) {
        assert!((t - 0.3).abs() < 1e-6, "{t}");
    }
    // The slab's part and the rest make up the whole, to within the area its faces bound by
    // tolerant edges can differ by: the slab's two faces cross the 1.2 mm round's 0.2 mm gap.
    let common = boolean::intersection(&imp, &slab).unwrap();
    assert!(check::check(&common).is_empty());
    let whole = measure::volume(&imp);
    let parts = measure::volume(&cut) + measure::volume(&common);
    assert!(
        (parts - whole).abs() <= 2.0 * 0.3 * 1.2,
        "{parts} vs {whole}"
    );
}

#[test]
fn a_tolerant_solid_and_its_copy_within_tolerance_are_one_solid() {
    let imp = rounds_held_apart(0.4).brep;
    let mut copy = imp.clone();
    copy.transform(&crate::math::Transform::translation(Vec3::new(
        1e-9, 0.0, 0.0,
    )));
    let u = boolean::union(&imp, &copy).unwrap();
    assert_eq!(u.face_count(), imp.face_count());
    assert_eq!(u.tolerant(), imp.tolerant());
    let i = boolean::intersection(&imp, &copy).unwrap();
    assert_eq!(measure::volume(&i), measure::volume(&imp));
    let d = boolean::difference(&imp, &copy).unwrap();
    assert_eq!(d.solid_ids().count(), 0);
}

/// A file of `data` lines, from another system.
fn step_file(data: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_NAME('a','',(''),(''),'','other','');\nENDSEC;\nDATA;\n\
         {data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

#[test]
fn faceted_solids_read_their_polygons() {
    let corners = [
        (0.0, 0.0, 0.0),
        (2.0, 0.0, 0.0),
        (2.0, 3.0, 0.0),
        (0.0, 3.0, 0.0),
        (0.0, 0.0, 4.0),
        (2.0, 0.0, 4.0),
        (2.0, 3.0, 4.0),
        (0.0, 3.0, 4.0),
    ];
    // Each side counter-clockwise seen from outside, with its outward normal.
    let sides: [([usize; 4], (f64, f64, f64)); 6] = [
        ([0, 3, 2, 1], (0.0, 0.0, -1.0)),
        ([4, 5, 6, 7], (0.0, 0.0, 1.0)),
        ([0, 1, 5, 4], (0.0, -1.0, 0.0)),
        ([2, 3, 7, 6], (0.0, 1.0, 0.0)),
        ([1, 2, 6, 5], (1.0, 0.0, 0.0)),
        ([0, 4, 7, 3], (-1.0, 0.0, 0.0)),
    ];
    let mut d = String::new();
    for (i, c) in corners.iter().enumerate() {
        d += &format!(
            "#{}=CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
            1 + i,
            c.0,
            c.1,
            c.2
        );
    }
    let mut faces = Vec::new();
    for (k, (idx, n)) in sides.iter().enumerate() {
        let b = 100 + 10 * k;
        let o = corners[idx[0]];
        let pts: Vec<String> = idx.iter().map(|i| format!("#{}", 1 + i)).collect();
        let x = if n.0 == 0.0 {
            "(1.,0.,0.)"
        } else {
            "(0.,1.,0.)"
        };
        d += &format!("#{b}=POLY_LOOP('',({}));\n", pts.join(","));
        d += &format!("#{}=FACE_OUTER_BOUND('',#{b},.T.);\n", b + 1);
        d += &format!(
            "#{}=CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
            b + 2,
            o.0,
            o.1,
            o.2
        );
        d += &format!(
            "#{}=DIRECTION('',({:?},{:?},{:?}));\n",
            b + 3,
            n.0,
            n.1,
            n.2
        );
        d += &format!("#{}=DIRECTION('',{x});\n", b + 4);
        d += &format!(
            "#{}=AXIS2_PLACEMENT_3D('',#{},#{},#{});\n",
            b + 5,
            b + 2,
            b + 3,
            b + 4
        );
        d += &format!("#{}=PLANE('',#{});\n", b + 6, b + 5);
        d += &format!("#{}=FACE_SURFACE('',(#{}),#{},.T.);\n", b + 7, b + 1, b + 6);
        faces.push(format!("#{}", b + 7));
    }
    faces.reverse();
    d += &format!(
        "#200=CLOSED_SHELL('',({}));\n#201=FACETED_BREP('',#200);",
        faces.join(",")
    );
    let imp = read(step_file(&d).as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    assert_eq!(imp.brep.face_count(), 6);
    assert_eq!(
        imp.face_sources,
        (0..6).rev().map(|i| 107 + 10 * i).collect::<Vec<_>>()
    );
    // Its polygons' sides and corners are no `EDGE_CURVE` or `VERTEX_POINT`.
    assert_eq!(
        imp.edge_sources,
        vec![Vec::new(); imp.brep.edge_ids().count()]
    );
    assert_eq!(
        imp.vertex_sources,
        vec![Vec::new(); imp.brep.vertex_ids().count()]
    );
    assert!((measure::volume(&imp.brep) - 24.0).abs() < 1e-12);
}

/// A cone of base radius 6 and height 5 whose sloped face closes on its apex by a vertex loop,
/// as many systems write it, on `surface`.
fn cone_with_vertex_loop(surface: &str) -> String {
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CIRCLE('',#4,6.);
#6=CARTESIAN_POINT('',(6.,0.,0.));
#7=VERTEX_POINT('',#6);
#8=EDGE_CURVE('',#7,#7,#5,.T.);
#9=CARTESIAN_POINT('',(0.,0.,5.));
#10=VERTEX_POINT('',#9);
#11=DIRECTION('',(0.,0.,-1.));
#12=AXIS2_PLACEMENT_3D('',#1,#11,#3);
#13={surface};
#14=PLANE('',#12);
#20=ORIENTED_EDGE('',*,*,#8,.F.);
#21=EDGE_LOOP('',(#20));
#22=FACE_OUTER_BOUND('',#21,.T.);
#23=ADVANCED_FACE('',(#22),#14,.T.);
#30=ORIENTED_EDGE('',*,*,#8,.T.);
#31=EDGE_LOOP('',(#30));
#32=FACE_OUTER_BOUND('',#31,.T.);
#33=VERTEX_LOOP('',#10);
#34=FACE_BOUND('',#33,.T.);
#35=ADVANCED_FACE('',(#32,#34),#13,.T.);
#40=CLOSED_SHELL('',(#23,#35));
#41=MANIFOLD_SOLID_BREP('',#40);"
    ))
}

/// A block whose top face has a further bound: a point (a `VERTEX_LOOP`), or a slit, a line inside
/// it the bound runs along and back. Each marks where something touched the face, and is kept.
#[test]
fn a_point_or_a_slit_bounding_a_face_is_kept() {
    let text = write(&block("b", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]), "part").unwrap();
    let top = text
        .lines()
        .find(|l| l.contains("ADVANCED_FACE('b.end'"))
        .unwrap()
        .to_string();
    let n = text.matches("\n#").count() + 100;
    let with = |extra: String, bound: usize| {
        let (head, tail) = top.split_once("),").unwrap();
        let face = format!("{head},#{bound}),{tail}");
        text.replace(&top, &face)
            .replace("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"))
    };
    let point = format!(
        "#{n}=CARTESIAN_POINT('',(5.,5.,10.));\n#{}=VERTEX_POINT('',#{n});\n\
         #{}=VERTEX_LOOP('',#{});\n#{}=FACE_BOUND('',#{},.T.);\n",
        n + 1,
        n + 2,
        n + 1,
        n + 3,
        n + 2
    );
    let slit = format!(
        "#{n}=CARTESIAN_POINT('',(3.,5.,10.));\n#{a}=VERTEX_POINT('',#{n});\n\
         #{b}=CARTESIAN_POINT('',(7.,5.,10.));\n#{c}=VERTEX_POINT('',#{b});\n\
         #{d}=DIRECTION('',(1.,0.,0.));\n#{e}=VECTOR('',#{d},1.);\n#{f}=LINE('',#{n},#{e});\n\
         #{g}=EDGE_CURVE('',#{a},#{c},#{f},.T.);\n#{h}=ORIENTED_EDGE('',*,*,#{g},.T.);\n\
         #{i}=ORIENTED_EDGE('',*,*,#{g},.F.);\n#{j}=EDGE_LOOP('',(#{h},#{i}));\n\
         #{k}=FACE_BOUND('',#{j},.T.);\n",
        a = n + 1,
        b = n + 2,
        c = n + 3,
        d = n + 4,
        e = n + 5,
        f = n + 6,
        g = n + 7,
        h = n + 8,
        i = n + 9,
        j = n + 10,
        k = n + 11
    );
    for (file, vertices, edges) in [(with(point, n + 3), 9, 13), (with(slit, n + 11), 10, 13)] {
        let back = read(file.as_bytes(), "imp").unwrap();
        assert!(back.rejected.is_empty(), "{:?}", back.rejected);
        let b = back.brep;
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        assert_eq!(b.face_count(), 6);
        assert_eq!(
            (b.vertex_ids().count(), b.edge_ids().count()),
            (vertices, edges)
        );
        assert!((measure::volume(&b) - 1000.0).abs() < 1e-9);
        assert!((measure::area(&b) - 600.0).abs() < 1e-9);
    }
}

/// A ball of radius 5 written as one face bounded only by a `VERTEX_LOOP` at its south pole: a
/// closed surface needs no edge, and the loop names a point of it.
#[test]
fn a_ball_bounded_by_a_vertex_loop_alone_is_read_whole() {
    let text = step_file(
        "#1=CARTESIAN_POINT('',(1.,2.,3.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);
#6=CARTESIAN_POINT('',(1.,2.,-2.));
#7=VERTEX_POINT('',#6);
#8=VERTEX_LOOP('',#7);
#9=FACE_BOUND('',#8,.T.);
#10=ADVANCED_FACE('',(#9),#5,.T.);
#11=CLOSED_SHELL('',(#10));
#12=MANIFOLD_SOLID_BREP('',#11);",
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    let want = 4.0 / 3.0 * PI * 125.0;
    assert!((measure::volume(&imp.brep) - want).abs() < 1e-9 * want);
    assert!((measure::area(&imp.brep) - 100.0 * PI).abs() < 1e-9 * 100.0 * PI);
}

/// A ball of radius 5 about (1, 2, 3), its sphere's axis along `(0, a, b)`, written as one face
/// bounded only by a `VERTEX_LOOP` at each point `c + 5 s (0, a, b)` for `s` in `at`, as a file
/// writes a ball where two races touch it at the ends of a diameter.
fn ball_held_at(a: f64, b: f64, at: &[f64]) -> String {
    let mut data = format!(
        "#1=CARTESIAN_POINT('',(1.,2.,3.));
#2=DIRECTION('',(0.,{a:?},{b:?}));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);\n"
    );
    let mut bounds = Vec::new();
    for (k, s) in at.iter().enumerate() {
        let i = 20 + 4 * k;
        let (y, z) = (2.0 + 5.0 * s * a, 3.0 + 5.0 * s * b);
        data.push_str(&format!(
            "#{i}=CARTESIAN_POINT('',(1.,{y:?},{z:?}));\n#{}=VERTEX_POINT('',#{i});\n\
             #{}=VERTEX_LOOP('',#{});\n#{}=FACE_BOUND('',#{},.T.);\n",
            i + 1,
            i + 2,
            i + 1,
            i + 3,
            i + 2
        ));
        bounds.push(format!("#{}", i + 3));
    }
    data.push_str(&format!(
        "#10=ADVANCED_FACE('',({}),#5,.T.);\n#11=CLOSED_SHELL('',(#10));\n\
         #12=MANIFOLD_SOLID_BREP('',#11);",
        bounds.join(",")
    ));
    step_file(&data)
}

/// A ball of radius 5 bounded only by two `VERTEX_LOOP`s, one at each pole of its sphere, as
/// where two races touch a bearing's ball: the whole sphere, its seam a meridian between the two
/// loops' vertices. Volume 4 pi r^3 / 3 = 500 pi / 3 and area 4 pi r^2 = 100 pi, by default and
/// strictly, with the axis along z or tilted; it meshes watertight, with both vertices corners of
/// the mesh. Two loops at the same pole are refused by name.
#[test]
fn a_ball_bounded_by_vertex_loops_at_both_poles_is_read_whole() {
    let (volume, area) = (500.0 * PI / 3.0, 100.0 * PI);
    for (a, b) in [(0.0, 1.0), (0.6, 0.8)] {
        for at in [[-1.0, 1.0], [1.0, -1.0]] {
            let text = ball_held_at(a, b, &at);
            for options in [ReadOptions::default(), ReadOptions::default().strict(true)] {
                let imp = read_with(text.as_bytes(), "ball", &options).unwrap();
                assert!(
                    imp.rejected.is_empty(),
                    "{a} {b} {at:?}: {:?}",
                    imp.rejected
                );
                assert!(imp.healed.is_empty() && imp.tolerant.is_empty());
                let brep = &imp.brep;
                assert!(check::check(brep).is_empty(), "{:?}", check::check(brep));
                assert_eq!(brep.face_count(), 1);
                assert_eq!(brep.vertex_ids().count(), 2);
                // One seam, and the kernel's degenerate edge at each pole.
                let seams = brep.edge_ids().filter(|&e| !brep.edge(e).is_degenerate());
                assert_eq!(seams.count(), 1);
                let (got_area, got) = measure::area_and_volume(brep);
                assert!((got - volume).abs() <= 1e-9 * volume, "{got}");
                assert!((got_area - area).abs() <= 1e-9 * area, "{got_area}");
                let poles: Vec<Vec3> = at
                    .iter()
                    .map(|s| Vec3::new(1.0, 2.0 + 5.0 * s * a, 3.0 + 5.0 * s * b))
                    .collect();
                for p in &poles {
                    assert!(
                        brep.vertex_ids()
                            .any(|v| brep.vertex(v).point.dist(*p) <= 1e-12),
                        "{p:?}"
                    );
                }
                let opt = crate::mesh::MeshOptions::within(0.01);
                let m = crate::mesh::tessellate(brep, &opt).unwrap();
                let s = brep.solid_ids().next().unwrap();
                let rep = crate::mesh::report(brep, &m, s);
                assert!(rep.watertight(), "{rep:?}");
                assert_eq!(rep.degenerate_triangles, 0);
                assert!((rep.volume.abs() - volume).abs() <= area * opt.linear);
                for p in &poles {
                    let corner = m.triangles.iter().flatten();
                    assert!(
                        corner
                            .into_iter()
                            .any(|&i| m.positions[i as usize].dist(*p) <= 1e-12)
                    );
                }
                round_trip(brep);
            }
        }
    }
    // The same vertex twice, or two vertices at one pole, close the sphere at one point only:
    // here 5 (1 -+ 1.6e-8) along the axis, each 0.8e-7 from the pole and 1.6e-7 from the other,
    // so the two are further apart than the tolerance but nearest the same pole.
    let d = 1.6e-8;
    for at in [[1.0, 1.0], [1.0 - d, 1.0 + d], [-1.0 - d, -1.0 + d]] {
        let imp = read(ball_held_at(0.0, 1.0, &at).as_bytes(), "ball").unwrap();
        assert_eq!(imp.rejected.len(), 1, "{at:?}");
        assert!(
            imp.rejected[0].contains("more than one vertex loop at a pole of a sphere"),
            "{at:?}: {:?}",
            imp.rejected
        );
    }
}

/// One solid whose only face is the whole of surface #5, given by `surface` with the instances it
/// uses from #20, used as `sense` says and bounded by a `VERTEX_LOOP` at `at`, or by nothing.
fn whole_face(surface: &str, at: Option<Vec3>, sense: &str) -> String {
    let (bound, held) = match at {
        Some(p) => (
            "#10",
            format!(
                "#7=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#8=VERTEX_POINT('',#7);\n\
                 #9=VERTEX_LOOP('',#8);\n#10=FACE_BOUND('',#9,.T.);\n",
                p.x, p.y, p.z
            ),
        ),
        None => ("", String::new()),
    };
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#6=AXIS1_PLACEMENT('',#1,#2);
{surface}
{held}#11=ADVANCED_FACE('',({bound}),#5,{sense});
#12=CLOSED_SHELL('',(#11));
#13=MANIFOLD_SOLID_BREP('',#12);"
    ))
}

/// A face that is the whole of a ring torus, or of a profile turned a whole turn, has no edge to
/// be bounded by, so a writer bounds it by a vertex loop or by nothing; it is read with the
/// kernel's seams. Volumes and areas by Pappus's theorems: the torus R 20 r 5, 1000 pi^2 and
/// 400 pi^2; the square of half side 5 about (20, 0, 0) with its corners rounded by four
/// parabolic arcs, a closed spline of area 250 / 3 (Archimedes, *Quadrature of the Parabola*) and
/// length 20 + 10 sqrt 2 ln(1 + sqrt 2); the half ellipse of semi-axes 10 and 5 from pole to pole,
/// the spheroid of 2000 pi / 3 and 200 pi + (100 pi / sqrt 3) ln(2 + sqrt 3). A vertex loop at the
/// seams' vertex is that vertex; one elsewhere is a vertex of its own.
#[test]
fn whole_faces_of_revolution_bounded_by_a_vertex_loop_alone_are_read() {
    let torus = "#5=TOROIDAL_SURFACE('',#4,20.,5.);".to_string();
    let square = |poles: &str| {
        format!(
            "#5=SURFACE_OF_REVOLUTION('',#20,#6);
#20=B_SPLINE_CURVE_WITH_KNOTS('',2,({poles}),.UNSPECIFIED.,.T.,.F.,(3,2,2,2,3),\
(0.,1.,2.,3.,4.),.UNSPECIFIED.);
#21=CARTESIAN_POINT('',(25.,0.,0.));
#22=CARTESIAN_POINT('',(25.,0.,5.));
#23=CARTESIAN_POINT('',(20.,0.,5.));
#24=CARTESIAN_POINT('',(15.,0.,5.));
#25=CARTESIAN_POINT('',(15.,0.,0.));
#26=CARTESIAN_POINT('',(15.,0.,-5.));
#27=CARTESIAN_POINT('',(20.,0.,-5.));
#28=CARTESIAN_POINT('',(25.,0.,-5.));"
        )
    };
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let half_ellipse = format!(
        "#5=SURFACE_OF_REVOLUTION('',#20,#6);
#20=(BOUNDED_CURVE() B_SPLINE_CURVE(2,(#21,#22,#23,#24,#25),.UNSPECIFIED.,.F.,.F.) \
B_SPLINE_CURVE_WITH_KNOTS((3,2,3),(0.,1.,2.),.UNSPECIFIED.) CURVE() \
GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,{w:?},1.,{w:?},1.)) \
REPRESENTATION_ITEM(''));
#21=CARTESIAN_POINT('',(0.,0.,5.));
#22=CARTESIAN_POINT('',(10.,0.,5.));
#23=CARTESIAN_POINT('',(10.,0.,0.));
#24=CARTESIAN_POINT('',(10.,0.,-5.));
#25=CARTESIAN_POINT('',(0.,0.,-5.));"
    );
    let (r2, r3) = (2f64.sqrt(), 3f64.sqrt());
    let ring = (1000.0 * PI * PI, 400.0 * PI * PI);
    let rounded = (
        10000.0 * PI / 3.0,
        40.0 * PI * (20.0 + 10.0 * r2 * (1.0 + r2).ln()),
    );
    let spheroid = (
        2000.0 * PI / 3.0,
        200.0 * PI + 100.0 * PI / r3 * (2.0 + r3).ln(),
    );
    let (seam, inside, pole) = (
        Vec3::new(25.0, 0.0, 0.0),
        Vec3::new(0.0, 15.0, 0.0),
        Vec3::new(0.0, 0.0, -5.0),
    );
    // The square listed so its surface faces out of the solid, and listed the other way round
    // with the face against its surface; the half ellipse runs down, against its surface too.
    let (out, back) = (
        "#21,#22,#23,#24,#25,#26,#27,#28,#21",
        "#21,#28,#27,#26,#25,#24,#23,#22,#21",
    );
    for (name, surface, at, sense, (volume, area), vertices) in [
        ("torus", torus.clone(), None, ".T.", ring, 1),
        ("torus held at its seams", torus, Some(seam), ".T.", ring, 1),
        (
            "square held inside",
            square(out),
            Some(inside),
            ".T.",
            rounded,
            2,
        ),
        ("square against", square(back), None, ".F.", rounded, 1),
        ("half ellipse", half_ellipse, Some(pole), ".F.", spheroid, 2),
    ] {
        let text = whole_face(&surface, at, sense);
        assert_eq!(reads_exactly(&text, name, volume, area), vertices, "{name}");
    }
}

/// A ball of radius 5 about the origin, its sphere's frame the global one, with the cap beyond 3
/// along `(c, s, 0)` cut off flat for each `(c, s)` in `cuts`. Its sphere face is bounded by the
/// cuts' circles of radius 4 and by a `VERTEX_LOOP` at the pole `(0, 0, pole)`.
fn ball_cut_in_its_side(pole: f64, cuts: &[(f64, f64)]) -> String {
    let (mut data, mut holes, mut faces) = (String::new(), String::new(), String::new());
    for (k, &(c, s)) in cuts.iter().enumerate() {
        let (i, x, y) = (k + 1, 3.0 * c, 3.0 * s);
        data.push_str(&format!(
            "#{i}00=CARTESIAN_POINT('',({x:?},{y:?},0.));
#{i}01=DIRECTION('',({c:?},{s:?},0.));
#{i}02=AXIS2_PLACEMENT_3D('',#{i}00,#{i}01,#2);
#{i}03=CIRCLE('',#{i}02,4.);
#{i}04=CARTESIAN_POINT('',({x:?},{y:?},4.));
#{i}05=VERTEX_POINT('',#{i}04);
#{i}06=EDGE_CURVE('',#{i}05,#{i}05,#{i}03,.T.);
#{i}07=ORIENTED_EDGE('',*,*,#{i}06,.T.);
#{i}08=EDGE_LOOP('',(#{i}07));
#{i}09=FACE_OUTER_BOUND('',#{i}08,.T.);
#{i}10=PLANE('',#{i}02);
#{i}11=ADVANCED_FACE('',(#{i}09),#{i}10,.T.);
#{i}12=FACE_BOUND('',#{i}08,.F.);\n"
        ));
        holes.push_str(&format!(",#{i}12"));
        faces.push_str(&format!(",#{i}11"));
    }
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=SPHERICAL_SURFACE('',#4,5.);
#6=CARTESIAN_POINT('',(0.,0.,{pole:?}));
#7=VERTEX_POINT('',#6);
#8=VERTEX_LOOP('',#7);
#9=FACE_BOUND('',#8,.T.);
{data}#10=ADVANCED_FACE('',(#9{holes}),#5,.T.);
#11=CLOSED_SHELL('',(#10{faces}));
#12=MANIFOLD_SOLID_BREP('',#11);"
    ))
}

/// A ball of radius 5 with n flat cuts in its side and a `VERTEX_LOOP` at either pole. No cut
/// goes round the axis, so the sphere face holds both poles: the whole sphere less n caps of
/// height 2, each pi h^2 (3 r - h) / 3 = 52 pi / 3 by volume and 2 pi r h = 20 pi by area, its
/// disk 16 pi. The seam, a meridian from pole to pole, stays on the frame's own at angle 0 where
/// that is clear, and otherwise runs in the middle of the widest gap between the cuts, each of
/// which spans asin(4 / 5) either side of its angle. It meshes watertight and writes back.
#[test]
fn a_ball_cut_in_its_side_holds_both_poles() {
    let third = (-0.5, 0.75f64.sqrt());
    for pole in [5.0, -5.0] {
        for (cuts, seam) in [
            (vec![(-1.0, 0.0)], 0.0),
            (vec![(1.0, 0.0)], PI),
            (vec![(1.0, 0.0), third], 4.0 * PI / 3.0),
        ] {
            let name = format!("pole {pole}, cuts {cuts:?}");
            let n = cuts.len() as f64;
            let (volume, area) = ((500.0 - 52.0 * n) * PI / 3.0, (100.0 - 4.0 * n) * PI);
            let imp = read(ball_cut_in_its_side(pole, &cuts).as_bytes(), "ball").unwrap();
            assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
            let b = &imp.brep;
            assert!(check::check(b).is_empty(), "{name}: {:?}", check::check(b));
            let (got_area, got) = measure::area_and_volume(b);
            assert!((got - volume).abs() <= 1e-9 * volume, "{name}: {got}");
            assert!((got_area - area).abs() <= 1e-9 * area, "{name}: {got_area}");
            // The one edge between two vertices, the cuts' circles each closing on one.
            let mut seams = (b.edge_ids().map(|e| b.edge(e)))
                .filter(|e| !e.is_degenerate() && e.start != e.end);
            let edge = seams.next().unwrap();
            assert!(seams.next().is_none(), "{name}");
            let mid = edge.curve.as_ref().unwrap();
            let mid = mid.eval(0.5 * (edge.range.0 + edge.range.1));
            let want = Vec3::new(5.0 * seam.cos(), 5.0 * seam.sin(), 0.0);
            assert!(mid.dist(want) <= 1e-9, "{name}: {mid:?}");
            let opt = mesh::MeshOptions::within(0.01);
            let m = mesh::tessellate(b, &opt).unwrap();
            let rep = mesh::report(b, &m, b.solid_ids().next().unwrap());
            assert!(
                rep.watertight() && rep.degenerate_triangles == 0,
                "{name}: {rep:?}"
            );
            assert!(
                (rep.volume.abs() - volume).abs() <= area * opt.linear,
                "{name}"
            );
            round_trip(b);
        }
    }
}

#[test]
fn vertex_loops_close_cones_on_their_apex() {
    let cone = cone_with_vertex_loop("CONICAL_SURFACE('',#12,6.,0.876058050598193)");
    let imp = read(cone.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    let want = 60.0 * PI;
    assert!((measure::volume(&imp.brep) - want).abs() < 1e-9 * want);
    // On a cylinder the vertex is no apex, so it would be a point the face holds, but it is off
    // the surface: refused by name.
    let bad = cone_with_vertex_loop("CYLINDRICAL_SURFACE('',#12,6.)");
    let imp = read(bad.as_bytes(), "imp").unwrap();
    assert_eq!(imp.rejected.len(), 1);
    assert!(
        imp.rejected[0].contains("VERTEX_LOOP"),
        "{:?}",
        imp.rejected
    );
}

/// A solid of revolution about z whose side is one face on `surface` bounded by two circles and no
/// seam, as some systems write a band: the circle of radius `rb` at height `zb` and of `rt` at
/// `zt`, each closed by a disc, with the top circle's vertex turned by `turn` from the bottom's.
fn seamless_band(surface: &str, (zb, rb): (f64, f64), (zt, rt): (f64, f64), turn: f64) -> String {
    let (c, s) = (turn.cos(), turn.sin());
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=DIRECTION('',(0.,0.,-1.));
#10=CARTESIAN_POINT('',(0.,0.,{zb:?}));
#11=AXIS2_PLACEMENT_3D('',#10,#2,#3);
#12=CIRCLE('',#11,{rb:?});
#13=CARTESIAN_POINT('',({rb:?},0.,{zb:?}));
#14=VERTEX_POINT('',#13);
#15=EDGE_CURVE('',#14,#14,#12,.T.);
#16=AXIS2_PLACEMENT_3D('',#10,#5,#3);
#17=PLANE('',#16);
#20=CARTESIAN_POINT('',(0.,0.,{zt:?}));
#21=AXIS2_PLACEMENT_3D('',#20,#2,#3);
#22=CIRCLE('',#21,{rt:?});
#23=CARTESIAN_POINT('',({:?},{:?},{zt:?}));
#24=VERTEX_POINT('',#23);
#25=EDGE_CURVE('',#24,#24,#22,.T.);
#26=PLANE('',#21);
#30={surface};
#40=ORIENTED_EDGE('',*,*,#15,.F.);
#41=EDGE_LOOP('',(#40));
#42=FACE_OUTER_BOUND('',#41,.T.);
#43=ADVANCED_FACE('',(#42),#17,.T.);
#50=ORIENTED_EDGE('',*,*,#25,.T.);
#51=EDGE_LOOP('',(#50));
#52=FACE_OUTER_BOUND('',#51,.T.);
#53=ADVANCED_FACE('',(#52),#26,.T.);
#60=ORIENTED_EDGE('',*,*,#15,.T.);
#61=EDGE_LOOP('',(#60));
#62=FACE_BOUND('',#61,.T.);
#63=ORIENTED_EDGE('',*,*,#25,.F.);
#64=EDGE_LOOP('',(#63));
#65=FACE_BOUND('',#64,.T.);
#66=ADVANCED_FACE('',(#62,#65),#30,.T.);
#70=CLOSED_SHELL('',(#43,#53,#66));
#71=MANIFOLD_SOLID_BREP('',#70);",
        rt * c,
        rt * s,
    ))
}

/// `text` with a point `p` (a `VERTEX_LOOP`, as a file holds where something touches the face)
/// added to the bounds of the face whose bounds `bounds` lists, `#66=ADVANCED_FACE('',(…),#30,.T.)`.
fn holding(text: &str, bounds: &str, p: Vec3) -> String {
    let face = format!("#66=ADVANCED_FACE('',({bounds}),#30,.T.);");
    assert!(text.contains(&face));
    text.replace(
        &face,
        &format!(
            "#80=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#81=VERTEX_POINT('',#80);\n\
             #82=VERTEX_LOOP('',#81);\n#83=FACE_BOUND('',#82,.T.);\n\
             #66=ADVANCED_FACE('',({bounds},#83),#30,.T.);",
            p.x, p.y, p.z
        ),
    )
}

/// Reads `text`, a solid whose face holds the point `p`, whole and of volume `want`, and meshes
/// it watertight with `corner`, `p` or the vertex `p` lies within the tolerance of, a corner of
/// the mesh. Every mesh point lies on the surfaces and every
/// triangle within the deflection of them, so the mesh's volume is within the area times the
/// deflection of the solid's.
fn meshes_through(text: &str, corner: Vec3, want: f64, name: &str) {
    let opt = crate::mesh::MeshOptions::within(0.01);
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
    let b = imp.brep;
    assert!(
        check::check(&b).is_empty(),
        "{name}: {:?}",
        check::check(&b)
    );
    assert!(b.loop_ids().any(|lp| b.is_vertex_loop(lp)), "{name}");
    let (area, volume) = measure::area_and_volume(&b);
    assert!((volume - want).abs() < 1e-9 * want, "{name}: {volume}");
    let m = crate::mesh::tessellate(&b, &opt).unwrap_or_else(|e| panic!("{name}: {e}"));
    let s = b.solid_ids().next().unwrap();
    let rep = crate::mesh::report(&b, &m, s);
    assert!(rep.watertight(), "{name}: {rep:?}");
    assert_eq!(rep.degenerate_triangles, 0, "{name}");
    assert!(
        (rep.volume.abs() - want).abs() <= area * opt.linear,
        "{name}: {}",
        rep.volume
    );
    let found = m
        .triangles
        .iter()
        .flatten()
        .any(|&i| m.positions[i as usize].dist(corner) <= 1e-12);
    assert!(found, "{name}: no triangle has {corner:?} as a corner");
}

/// A cylinder of radius 5 from z 0 to 10, and the outer half of a torus R 10 r 2, each with its
/// side bounded by its two circles and no seam, that holds a point at angle `at`. At the circles'
/// vertices' angle the point lies on the seam the side is given, and at z 0 on the cylinder's
/// bottom circle; elsewhere inside. Either way it is read whole, and meshes watertight through
/// the point.
#[test]
fn a_point_bound_on_a_seam_meshes_through_the_point() {
    let cylinder = 250.0 * PI;
    // As in `seamless_bands_of_revolution_are_given_a_seam`.
    let torus = 400.0 * PI + TAU * (10.0 + 8.0 / (3.0 * PI)) * TAU;
    for turn in [0.0, 1.0] {
        let band = seamless_band(
            "CYLINDRICAL_SURFACE('',#4,5.)",
            (0.0, 5.0),
            (10.0, 5.0),
            turn,
        );
        for (at, z) in [(0.0, 5.0), (1.0, 5.0), (PI, 5.0), (0.0, 0.0), (2.0, 0.0)] {
            let p = Vec3::new(5.0 * f64::cos(at), 5.0 * f64::sin(at), z);
            let name = format!("cylinder {turn} {at} {z}");
            meshes_through(&holding(&band, "#62,#65", p), p, cylinder, &name);
        }
        let band = seamless_band(
            "TOROIDAL_SURFACE('',#4,10.,2.)",
            (-2.0, 10.0),
            (2.0, 10.0),
            turn,
        );
        for at in [0.0, 1.0, PI] {
            let p = Vec3::new(12.0 * f64::cos(at), 12.0 * f64::sin(at), 0.0);
            let name = format!("torus {turn} {at}");
            meshes_through(&holding(&band, "#62,#65", p), p, torus, &name);
        }
    }
}

/// The cylinder of `a_point_bound_on_a_seam_meshes_through_the_point` with its seam written, a
/// line from the bottom circle's vertex to the top's, and the point on it, within the linear
/// tolerance of 1e-7 of the bottom vertex, or opposite.
#[test]
fn a_point_bound_on_a_written_seam_meshes_through_the_point() {
    let text = step_file(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=DIRECTION('',(0.,0.,-1.));
#11=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#12=CIRCLE('',#11,5.);
#13=CARTESIAN_POINT('',(5.,0.,0.));
#14=VERTEX_POINT('',#13);
#15=EDGE_CURVE('',#14,#14,#12,.T.);
#16=AXIS2_PLACEMENT_3D('',#1,#5,#3);
#17=PLANE('',#16);
#20=CARTESIAN_POINT('',(0.,0.,10.));
#21=AXIS2_PLACEMENT_3D('',#20,#2,#3);
#22=CIRCLE('',#21,5.);
#23=CARTESIAN_POINT('',(5.,0.,10.));
#24=VERTEX_POINT('',#23);
#25=EDGE_CURVE('',#24,#24,#22,.T.);
#26=PLANE('',#21);
#27=VECTOR('',#2,1.);
#28=LINE('',#13,#27);
#29=EDGE_CURVE('',#14,#24,#28,.T.);
#30=CYLINDRICAL_SURFACE('',#4,5.);
#40=ORIENTED_EDGE('',*,*,#15,.F.);
#41=EDGE_LOOP('',(#40));
#42=FACE_OUTER_BOUND('',#41,.T.);
#43=ADVANCED_FACE('',(#42),#17,.T.);
#50=ORIENTED_EDGE('',*,*,#25,.T.);
#51=EDGE_LOOP('',(#50));
#52=FACE_OUTER_BOUND('',#51,.T.);
#53=ADVANCED_FACE('',(#52),#26,.T.);
#60=ORIENTED_EDGE('',*,*,#15,.T.);
#61=ORIENTED_EDGE('',*,*,#29,.T.);
#62=ORIENTED_EDGE('',*,*,#25,.F.);
#63=ORIENTED_EDGE('',*,*,#29,.F.);
#64=EDGE_LOOP('',(#60,#61,#62,#63));
#65=FACE_OUTER_BOUND('',#64,.T.);
#66=ADVANCED_FACE('',(#65),#30,.T.);
#70=CLOSED_SHELL('',(#43,#53,#66));
#71=MANIFOLD_SOLID_BREP('',#70);",
    );
    for (at, z) in [(0.0, 5.0), (0.0, 1e-3), (0.0, 5e-8), (PI, 5.0)] {
        let p = Vec3::new(5.0 * f64::cos(at), 5.0 * f64::sin(at), z);
        let corner = if z < 1e-7 {
            Vec3::new(5.0, 0.0, 0.0)
        } else {
            p
        };
        let name = format!("written seam {at} {z}");
        meshes_through(&holding(&text, "#65", p), corner, 250.0 * PI, &name);
    }
}

#[test]
fn seamless_bands_of_revolution_are_given_a_seam() {
    // Cylinder r 4 from z 0 to 5: 80π. Sphere r 5 between z ±3: π∫(25 − z²)dz = 132π. The outer
    // half of a torus R 10 r 2 and the cylinder r 10 inside it: 400π, plus by Pappus the half
    // disc's 2π about its centroid at 10 + 8/3π.
    let torus = 400.0 * PI + TAU * (10.0 + 8.0 / (3.0 * PI)) * TAU;
    let cases = [
        (
            "CYLINDRICAL_SURFACE('',#4,4.)",
            (0.0, 4.0),
            (5.0, 4.0),
            80.0 * PI,
        ),
        (
            "SPHERICAL_SURFACE('',#4,5.)",
            (-3.0, 4.0),
            (3.0, 4.0),
            132.0 * PI,
        ),
        (
            "TOROIDAL_SURFACE('',#4,10.,2.)",
            (-2.0, 10.0),
            (2.0, 10.0),
            torus,
        ),
    ];
    for (surface, bottom, top, want) in cases {
        // Vertices on one line along the surface, and turned apart, which splits an edge.
        for turn in [0.0, 1.0] {
            let imp = read(seamless_band(surface, bottom, top, turn).as_bytes(), "imp").unwrap();
            assert!(
                imp.rejected.is_empty(),
                "{surface} {turn}: {:?}",
                imp.rejected
            );
            assert!(check::check(&imp.brep).is_empty(), "{surface} {turn}");
            let got = measure::volume(&imp.brep);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "{surface} {turn}: {got} vs {want}"
            );
        }
    }
}

/// The part `above` or below the plane at height `z` of a solid on `surface`, as a disc and one
/// face bounded by the circle of radius √(25 − z²) there and no seam. `#4` frames along z at the
/// origin, `#6` along x, and `#11` along z at the circle.
fn cap(surface: &str, z: f64, above: bool) -> String {
    let r = (25.0 - z * z).sqrt();
    let (disc_axis, disc_use, cap_use) = if above {
        ("#16", ".F.", ".T.")
    } else {
        ("#11", ".T.", ".F.")
    };
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=DIRECTION('',(0.,0.,-1.));
#6=AXIS2_PLACEMENT_3D('',#1,#3,#7);
#7=DIRECTION('',(0.,1.,0.));
#10=CARTESIAN_POINT('',(0.,0.,{z:?}));
#11=AXIS2_PLACEMENT_3D('',#10,#2,#3);
#12=CIRCLE('',#11,{r:?});
#13=CARTESIAN_POINT('',({r:?},0.,{z:?}));
#14=VERTEX_POINT('',#13);
#15=EDGE_CURVE('',#14,#14,#12,.T.);
#16=AXIS2_PLACEMENT_3D('',#10,#5,#3);
#17=PLANE('',{disc_axis});
#30={surface};
#40=ORIENTED_EDGE('',*,*,#15,{disc_use});
#41=EDGE_LOOP('',(#40));
#42=FACE_OUTER_BOUND('',#41,.T.);
#43=ADVANCED_FACE('',(#42),#17,.T.);
#60=ORIENTED_EDGE('',*,*,#15,{cap_use});
#61=EDGE_LOOP('',(#60));
#62=FACE_OUTER_BOUND('',#61,.T.);
#66=ADVANCED_FACE('',(#62),#30,.T.);
#70=CLOSED_SHELL('',(#43,#66));
#71=MANIFOLD_SOLID_BREP('',#70);"
    ))
}

#[test]
fn caps_without_a_seam_close_on_the_pole_or_apex_they_cover() {
    // A cap of height h on a sphere of radius 5: πh²(15 − h)/3. Cut at z 3, the small cap above
    // has h 2, and the rest of the ball, 500π/3, lies below. Cut at z 0, a hemisphere: 250π/3,
    // its circle through the poles of a sphere framed along x. A cone of radius 4 at z 3 and half
    // angle atan(4/3) has its apex at the origin, a drill's point: π·16·3/3 = 16π.
    let (along_z, along_x) = ("SPHERICAL_SURFACE('',#4,5.)", "SPHERICAL_SURFACE('',#6,5.)");
    let cone = format!("CONICAL_SURFACE('',#11,4.,{:?})", (4.0f64 / 3.0).atan());
    let cases = [
        (along_z, 3.0, true, 52.0 * PI / 3.0),
        (along_z, 3.0, false, 448.0 * PI / 3.0),
        (along_x, 0.0, true, 250.0 * PI / 3.0),
        (along_x, 0.0, false, 250.0 * PI / 3.0),
        (cone.as_str(), 3.0, false, 16.0 * PI),
    ];
    for (surface, z, above, want) in cases {
        let imp = read(cap(surface, z, above).as_bytes(), "imp").unwrap();
        assert!(
            imp.rejected.is_empty(),
            "{surface} {z} {above}: {:?}",
            imp.rejected
        );
        assert!(check::check(&imp.brep).is_empty(), "{surface} {z} {above}");
        let got = measure::volume(&imp.brep);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{surface} {z} {above}: {got} vs {want}"
        );
    }
}

/// The rib of a dome: the part of the ball of radius 5 at the origin between the planes y = ±2
/// and above the plane z = −3. Its sphere face has one loop round the pole at +z and no seam:
/// the arcs of the circle of radius 4 at z = −3, between y = ±2, and the arcs over the top of the
/// circles of radius √21 in y = ±2, starting at the vertex (√12, −2, −3). The meridian from that
/// vertex leaves the rib at once (the ball widens to radius 5 above it, where |y| reaches 2.5)
/// and crosses the arc in y = −2 back into it. With `held`, the face also holds its pole, a
/// `VERTEX_LOOP` at (0, 0, 5), as a file writes where something touches it there.
fn dome_rib(held: bool) -> String {
    let x = 12f64.sqrt();
    let pole = if held {
        "#92=CARTESIAN_POINT('',(0.,0.,5.));\n#93=VERTEX_POINT('',#92);\n\
         #94=VERTEX_LOOP('',#93);\n#95=FACE_BOUND('',#94,.T.);\n\
         #58=ADVANCED_FACE('',(#57,#95),#51,.T.);"
    } else {
        "#58=ADVANCED_FACE('',(#57),#51,.T.);"
    };
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=DIRECTION('',(0.,-1.,0.));
#5=DIRECTION('',(0.,1.,0.));
#6=DIRECTION('',(0.,0.,-1.));
#7=DIRECTION('',(-1.,0.,0.));
#10=CARTESIAN_POINT('',({x:?},-2.,-3.));
#11=VERTEX_POINT('',#10);
#12=CARTESIAN_POINT('',({x:?},2.,-3.));
#13=VERTEX_POINT('',#12);
#14=CARTESIAN_POINT('',({nx:?},2.,-3.));
#15=VERTEX_POINT('',#14);
#16=CARTESIAN_POINT('',({nx:?},-2.,-3.));
#17=VERTEX_POINT('',#16);
#20=CARTESIAN_POINT('',(0.,0.,-3.));
#21=AXIS2_PLACEMENT_3D('',#20,#2,#3);
#22=CIRCLE('',#21,4.);
#23=EDGE_CURVE('',#11,#13,#22,.T.);
#24=EDGE_CURVE('',#15,#17,#22,.T.);
#30=CARTESIAN_POINT('',(0.,2.,0.));
#31=AXIS2_PLACEMENT_3D('',#30,#4,#3);
#32=CIRCLE('',#31,{r:?});
#33=EDGE_CURVE('',#13,#15,#32,.T.);
#34=CARTESIAN_POINT('',(0.,-2.,0.));
#35=AXIS2_PLACEMENT_3D('',#34,#4,#3);
#36=CIRCLE('',#35,{r:?});
#37=EDGE_CURVE('',#11,#17,#36,.T.);
#40=VECTOR('',#7,1.);
#41=LINE('',#12,#40);
#42=EDGE_CURVE('',#13,#15,#41,.T.);
#43=VECTOR('',#3,1.);
#44=LINE('',#16,#43);
#45=EDGE_CURVE('',#17,#11,#44,.T.);
#50=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#51=SPHERICAL_SURFACE('',#50,5.);
#52=ORIENTED_EDGE('',*,*,#23,.T.);
#53=ORIENTED_EDGE('',*,*,#33,.T.);
#54=ORIENTED_EDGE('',*,*,#24,.T.);
#55=ORIENTED_EDGE('',*,*,#37,.F.);
#56=EDGE_LOOP('',(#52,#53,#54,#55));
#57=FACE_OUTER_BOUND('',#56,.T.);
{pole}
#60=AXIS2_PLACEMENT_3D('',#30,#5,#3);
#61=PLANE('',#60);
#62=ORIENTED_EDGE('',*,*,#33,.F.);
#63=ORIENTED_EDGE('',*,*,#42,.T.);
#64=EDGE_LOOP('',(#62,#63));
#65=FACE_OUTER_BOUND('',#64,.T.);
#66=ADVANCED_FACE('',(#65),#61,.T.);
#70=AXIS2_PLACEMENT_3D('',#34,#4,#3);
#71=PLANE('',#70);
#72=ORIENTED_EDGE('',*,*,#37,.T.);
#73=ORIENTED_EDGE('',*,*,#45,.T.);
#74=EDGE_LOOP('',(#72,#73));
#75=FACE_OUTER_BOUND('',#74,.T.);
#76=ADVANCED_FACE('',(#75),#71,.T.);
#80=AXIS2_PLACEMENT_3D('',#20,#6,#3);
#81=PLANE('',#80);
#82=ORIENTED_EDGE('',*,*,#23,.F.);
#83=ORIENTED_EDGE('',*,*,#45,.F.);
#84=ORIENTED_EDGE('',*,*,#24,.F.);
#85=ORIENTED_EDGE('',*,*,#42,.F.);
#86=EDGE_LOOP('',(#82,#83,#84,#85));
#87=FACE_OUTER_BOUND('',#86,.T.);
#88=ADVANCED_FACE('',(#87),#81,.T.);
#90=CLOSED_SHELL('',(#58,#66,#76,#88));
#91=MANIFOLD_SOLID_BREP('',#90);",
        nx = -x,
        r = 21f64.sqrt(),
    ))
}

/// The dome's rib reads as one solid and meshes watertight, with its pole held by a vertex loop
/// or not. The read gives its sphere face a seam to the pole from a point of the loop nearest the
/// pole, the top of an arc in y = ±2, so the seam stays inside the face: from the loop's first
/// vertex, the meridian crosses the face's boundary, and so it would from any of its vertices.
///
/// Its volume, slice by slice across y in [−a, a], a = 2: the slice is the disc of radius
/// ρ = √(R² − y²), R = 5, above the chord at z = −d, d = 3, of area πρ² − ρ² acos(d/ρ) + d√(ρ² −
/// d²). With k² = R² − d², s = √(k² − y²) and v = R²y − y³/3, so that ∫ρ² dy = v, the terms
/// integrate to
///   ∫ πρ² = πv,
///   ∫ d√(ρ² − d²) = d (y s/2 + (k²/2) asin(y/k)),
///   ∫ ρ² acos(d/ρ) = v acos(d/ρ) + d ∫ v y / (ρ² s), by parts, where
///   v y / ρ² = (y² − 2R²)/3 + (2R⁴/3)/(R² − y²), and ∫ dy/((R² − y²) s) = atan(d y/(R s))/(d R)
/// (R² − k² = d²), with ∫ y²/s = (k²/2) asin(y/k) − y s/2 and ∫ 1/s = asin(y/k) (Gradshteyn &
/// Ryzhik, *Table of Integrals*, 2.261, 2.271 and 2.284). The integrand is even, so the volume is
/// twice the antiderivative at y = a.
#[test]
fn a_cap_whose_vertex_meridian_leaves_it_is_seamed_from_its_point_nearest_the_pole() {
    let (r, d, a) = (5.0f64, 3.0f64, 2.0f64);
    let k = (r * r - d * d).sqrt();
    let s = (k * k - a * a).sqrt();
    let rho = (r * r - a * a).sqrt();
    let v = r * r * a - a.powi(3) / 3.0;
    let by_parts = d
        * ((k * k / 2.0 * (a / k).asin() - a * s / 2.0) / 3.0 - 2.0 * r * r / 3.0 * (a / k).asin()
            + 2.0 * r.powi(4) / 3.0 * (d * a / (r * s)).atan() / (d * r));
    let along = PI * v - (v * (d / rho).acos() + by_parts)
        + d * (a * s / 2.0 + k * k / 2.0 * (a / k).asin());
    let want = 2.0 * along;
    for held in [false, true] {
        let imp = read(dome_rib(held).as_bytes(), "rib").unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert!(imp.healed.is_empty() && imp.tolerant.is_empty());
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        let (area, volume) = measure::area_and_volume(b);
        assert!((volume - want).abs() <= 1e-9 * want, "{volume} vs {want}");
        let opt = crate::mesh::MeshOptions::within(0.01);
        let m = crate::mesh::tessellate(b, &opt).unwrap();
        let solid = b.solid_ids().next().unwrap();
        let rep = crate::mesh::report(b, &m, solid);
        assert!(rep.watertight(), "{rep:?}");
        assert_eq!(rep.degenerate_triangles, 0);
        assert!(
            (rep.volume.abs() - want).abs() <= area * opt.linear,
            "{}",
            rep.volume
        );
        // The seam runs to the pole from the top of an arc over the top, (0, ±2, √21), the loop's
        // points nearest the pole.
        let top = |y: f64| Vec3::new(0.0, y, 21f64.sqrt());
        let tops = b.vertex_ids().filter(|&x| {
            [top(2.0), top(-2.0)]
                .iter()
                .any(|t| b.vertex(x).point.dist(*t) <= 1e-12)
        });
        assert_eq!(tops.count(), 1);
        round_trip(b);
    }
}

/// A file's data section written entity by entity, numbered from #1.
#[derive(Default)]
struct Entities(u64, String);

impl Entities {
    fn put(&mut self, entity: String) -> u64 {
        self.0 += 1;
        self.1 += &format!("#{}={entity};\n", self.0);
        self.0
    }

    fn point(&mut self, p: Vec3) -> u64 {
        self.put(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p.x, p.y, p.z
        ))
    }

    fn direction(&mut self, d: Vec3) -> u64 {
        self.put(format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z))
    }

    fn placement(&mut self, o: Vec3, z: Vec3, x: Vec3) -> u64 {
        let (o, z, x) = (self.point(o), self.direction(z), self.direction(x));
        self.put(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn vertex(&mut self, p: Vec3) -> u64 {
        let p = self.point(p);
        self.put(format!("VERTEX_POINT('',#{p})"))
    }

    /// The edge from vertex `a` at `pa` to vertex `b` at `pb` along their line.
    fn line(&mut self, (a, pa): (u64, Vec3), (b, pb): (u64, Vec3)) -> u64 {
        let (o, d) = (self.point(pa), self.direction((pb - pa).unit_or_zero()));
        let v = self.put(format!("VECTOR('',#{d},1.)"));
        let l = self.put(format!("LINE('',#{o},#{v})"));
        self.put(format!("EDGE_CURVE('',#{a},#{b},#{l},.T.)"))
    }

    /// The edge from vertex `a` to vertex `b` along the circle of `radius` on `placement`.
    fn arc(&mut self, a: u64, b: u64, placement: u64, radius: f64) -> u64 {
        let c = self.put(format!("CIRCLE('',#{placement},{radius:?})"));
        self.put(format!("EDGE_CURVE('',#{a},#{b},#{c},.T.)"))
    }

    /// A face on `surface` with `bounds`, each its edges and whether each is used along itself,
    /// and whether the file says it is used as listed. The first bound is the outer one.
    fn face(&mut self, surface: u64, bounds: &[(&[(u64, bool)], bool)]) -> u64 {
        let flag = |b: bool| if b { ".T." } else { ".F." };
        let mut ids = Vec::new();
        for (i, &(edges, sense)) in bounds.iter().enumerate() {
            let used: Vec<String> = edges
                .iter()
                .map(|&(e, along)| {
                    let id = self.put(format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(along)));
                    format!("#{id}")
                })
                .collect();
            let l = self.put(format!("EDGE_LOOP('',({}))", used.join(",")));
            let kind = if i == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            ids.push(format!(
                "#{}",
                self.put(format!("{kind}('',#{l},{})", flag(sense)))
            ));
        }
        self.put(format!(
            "ADVANCED_FACE('',({}),#{surface},.T.)",
            ids.join(",")
        ))
    }

    /// The file of one solid closed by `faces`.
    fn solid(mut self, faces: &[u64]) -> String {
        let faces: Vec<String> = faces.iter().map(|f| format!("#{f}")).collect();
        let shell = self.put(format!("CLOSED_SHELL('',({}))", faces.join(",")));
        self.put(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        step_file(&self.1)
    }
}

/// A hole of the ball of radius 5 at the origin: the cap beyond the plane n·p = d cut away, n at
/// the angle θ from +z and φ about it. Its circle's one vertex lies the way `toward` points from
/// the circle's centre, square to n.
#[derive(Clone, Copy)]
struct Hole {
    n: Vec3,
    d: f64,
    toward: Vec3,
}

impl Hole {
    /// The hole at `(θ, φ)` cut at `d`, with its vertex on the circle's parallel of latitude
    /// about n's, the way φ grows.
    fn at(theta: f64, phi: f64, d: f64) -> Hole {
        let n = Vec3::new(
            theta.sin() * phi.cos(),
            theta.sin() * phi.sin(),
            theta.cos(),
        );
        let toward = Vec3::new(-phi.sin(), phi.cos(), 0.0);
        Hole { n, d, toward }
    }

    /// The volume and the area of the sphere the hole takes from the ball, a cap of height
    /// h = 5 − d: πh²(15 − h)/3 and 10πh (Archimedes, *On the Sphere and Cylinder*), and the area
    /// of its disc, π(25 − d²).
    fn measures(&self) -> (f64, f64, f64) {
        let h = 5.0 - self.d;
        (
            PI * h * h * (15.0 - h) / 3.0,
            10.0 * PI * h,
            PI * (25.0 - self.d * self.d),
        )
    }
}

/// The part of the ball of radius 5 at the origin above the plane z = −3, with `holes` cut away:
/// a sphere face, the disc of radius 4 at z = −3 and a disc for each hole. The sphere face has the
/// circle at z = −3 for its loop round the pole at +z, one vertex on it at (`vx`, √(16 − vx²), −3),
/// and the holes' circles for its other loops; a hole's vertex where the circle's is is that
/// vertex. With `turned`, the file flags the loop round the pole as used against the way it lists
/// it, `.F.`, and lists it the other way. Returns the file and the solid's volume and area, the
/// ball's 448π/3 above z = −3 (a cap of height 2 below it holds 52π/3) and 80π + 16π, less what
/// the holes take, where no two holes meet.
fn holed_ball(vx: f64, holes: &[Hole], turned: bool) -> (String, f64, f64) {
    let p = Vec3::new(vx, (16.0 - vx * vx).max(0.0).sqrt(), -3.0);
    split_holed_ball(&[p], holes, turned)
}

/// [`holed_ball`] with the circle at z = −3 split at `vertices`, in order round +z, its arcs
/// between them in turn: the file's vertices, which may lie off the circle, as a file can have a
/// vertex off its curves by less than healing moves it.
fn split_holed_ball(vertices: &[Vec3], holes: &[Hole], turned: bool) -> (String, f64, f64) {
    tilted_holed_ball(0.0, vertices, holes, turned)
}

/// The axis of the plane that cuts [`tilted_holed_ball`]'s ball, tilted by `tilt` from +z toward
/// +x, and the direction from its circle's centre to the circle's point at ψ = 0, square to it,
/// toward −z: n₀ = (sin a, 0, cos a) and e₁ = (cos a, 0, −sin a), a = `tilt`, with
/// n₀ = e₁ × (0, 1, 0).
fn tilted_frame(tilt: f64) -> (Vec3, Vec3) {
    (
        Vec3::new(tilt.sin(), 0.0, tilt.cos()),
        Vec3::new(tilt.cos(), 0.0, -tilt.sin()),
    )
}

/// The point of [`tilted_holed_ball`]'s circle at the angle ψ about n₀ from e₁ toward +y
/// ([`tilted_frame`]), moved `out` outward from the circle's centre in its plane: −3n₀ + (4 +
/// out)(e₁ cos ψ + ŷ sin ψ).
fn tilted_at(tilt: f64, psi: f64, out: f64) -> Vec3 {
    let (n, e) = tilted_frame(tilt);
    n * -3.0 + (e * psi.cos() + Vec3::Y * psi.sin()) * (4.0 + out)
}

/// [`split_holed_ball`] with the ball cut by the plane n₀·p = −3 instead of z = −3, n₀ tilted by
/// `tilt` from +z toward +x ([`tilted_frame`]): the circle of radius 4 about −3n₀ in it, split at
/// `vertices`, in order round n₀. The ball is turned, not changed, so the volume and area are
/// those of [`split_holed_ball`] where the holes keep clear of the plane. With the plane tilted,
/// the circle's centre lies off the axis of the sphere, +z, so the half-plane bounded by the axis
/// through a point moved outward from the circle meets the circle elsewhere than at the point's
/// nearest point of it: the azimuths about +z of the two differ.
fn tilted_holed_ball(
    tilt: f64,
    vertices: &[Vec3],
    holes: &[Hole],
    turned: bool,
) -> (String, f64, f64) {
    let (n0, e1) = tilted_frame(tilt);
    let mut s = Entities::default();
    let at = s.placement(Vec3::ZERO, Vec3::Z, Vec3::X);
    let sphere = s.put(format!("SPHERICAL_SURFACE('',#{at},5.)"));
    let vs: Vec<u64> = vertices.iter().map(|&p| s.vertex(p)).collect();
    let base = n0 * -3.0;
    let at = s.placement(base, n0, e1);
    let arcs: Vec<u64> = (0..vs.len())
        .map(|i| s.arc(vs[i], vs[(i + 1) % vs.len()], at, 4.0))
        .collect();
    let (mut volume, mut area) = (448.0 * PI / 3.0, 96.0 * PI);
    let round: Vec<(u64, bool)> = if turned {
        arcs.iter().rev().map(|&e| (e, false)).collect()
    } else {
        arcs.iter().map(|&e| (e, true)).collect()
    };
    let (mut sphere_bounds, mut discs) = (vec![round], Vec::new());
    for hole in holes {
        let (c, r) = (hole.n * hole.d, (25.0 - hole.d * hole.d).sqrt());
        let x = (hole.toward - hole.n * hole.toward.dot(hole.n)).unit_or_zero();
        let q = c + x * r;
        let w = match vertices.iter().position(|p| q.dist(*p) <= 1e-12) {
            Some(i) => vs[i],
            None => s.vertex(q),
        };
        let at = s.placement(c, hole.n, x);
        let e = s.arc(w, w, at, r);
        sphere_bounds.push(vec![(e, false)]);
        let plane = s.put(format!("PLANE('',#{at})"));
        discs.push(s.face(plane, &[(&[(e, true)], true)]));
        let (cap, zone, disc) = hole.measures();
        volume -= cap;
        area += disc - zone;
    }
    let bounds: Vec<(&[(u64, bool)], bool)> = sphere_bounds
        .iter()
        .enumerate()
        .map(|(i, b)| (b.as_slice(), i != 0 || !turned))
        .collect();
    let mut faces = vec![s.face(sphere, &bounds)];
    let at = s.placement(base, -n0, e1);
    let plane = s.put(format!("PLANE('',#{at})"));
    let under: Vec<(u64, bool)> = arcs.iter().rev().map(|&e| (e, false)).collect();
    faces.push(s.face(plane, &[(&under, true)]));
    faces.extend(discs);
    (s.solid(&faces), volume, area)
}

/// [`holed_ball`] with the holes at `(θ, φ, d)`, as written.
fn holed_cap(vx: f64, holes: &[(f64, f64, f64)]) -> String {
    let holes: Vec<Hole> = holes.iter().map(|&(t, p, d)| Hole::at(t, p, d)).collect();
    holed_ball(vx, &holes, false).0
}

/// `text` reads as one solid with nothing rejected, healed or kept with tolerances, checks clean,
/// has `volume` and `area` to 1e-9 relative, meshes watertight with the mesh volume within
/// area × deflection, and writes and reads back. Returns how many vertices it has.
fn reads_exactly(text: &str, name: &str, volume: f64, area: f64) -> usize {
    reads_healed(text, name, volume, area, None)
}

/// [`reads_exactly`], but with the solid healed where `moved` is given: its geometry moved by no
/// more than `moved`, and no surface moved.
fn reads_healed(text: &str, name: &str, volume: f64, area: f64, moved: Option<f64>) -> usize {
    let imp = read(text.as_bytes(), "part").unwrap();
    assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
    assert!(imp.tolerant.is_empty(), "{name}: {:?}", imp.tolerant);
    match moved {
        None => assert!(imp.healed.is_empty(), "{name}: {:?}", imp.healed),
        Some(moved) => assert!(
            imp.healed.len() == 1 && imp.healed[0].moved <= moved && imp.healed[0].surfaces == 0.0,
            "{name}: {:?}",
            imp.healed
        ),
    }
    let b = &imp.brep;
    assert!(check::check(b).is_empty(), "{name}: {:?}", check::check(b));
    let (got_area, got) = measure::area_and_volume(b);
    assert!(
        (got - volume).abs() <= 1e-9 * volume,
        "{name}: {got} vs {volume}"
    );
    assert!(
        (got_area - area).abs() <= 1e-9 * area,
        "{name}: {got_area} vs {area}"
    );
    let opt = crate::mesh::MeshOptions::within(0.01);
    let m = crate::mesh::tessellate(b, &opt).unwrap();
    let solid = b.solid_ids().next().unwrap();
    let rep = crate::mesh::report(b, &m, solid);
    assert!(rep.watertight(), "{name}: {rep:?}");
    assert_eq!(rep.degenerate_triangles, 0, "{name}");
    assert!(
        (rep.volume.abs() - volume).abs() <= area * opt.linear,
        "{name}: {}",
        rep.volume
    );
    round_trip(b);
    b.vertex_ids().count()
}

/// A cap's seam to its pole clears the cap's holes as well as its loop round the pole. The ball
/// above z = −3 with the cap beyond n·p = 4 cut away, n = (√3/2, 0, 1/2): the hole lies 23.13° to
/// 96.87° from the pole on the meridian through +x, and the meridian through −x, 60° and more from
/// n, misses it. From the circle's vertex at (4, 0, −3) the meridian runs through the hole; from
/// (−4, 0, −3) it does not.
/// Either way the cut ball reads as one solid and meshes watertight. A cap of the ball of radius
/// R cut a distance d from its centre holds πh²(3R − h)/3, h = R − d, and its zone of the sphere
/// is 2πRh (Archimedes): with R = 5, the ball 500π/3, less 52π/3 below z = −3 (h = 2) and 14π/3
/// beyond n·p = 4 (h = 1), is 434π/3; the sphere face is 2π·5·8 − 2π·5·1 = 70π, and with the
/// discs of radius 4 and 3 the area is 95π. The vertex at −x starts the seam, as before; from the
/// one at +x the reader starts it at a new point of the circle, where a meridian meets the circle
/// before the hole.
#[test]
fn a_caps_seam_to_its_pole_clears_its_holes() {
    let (want, area) = (434.0 * PI / 3.0, 95.0 * PI);
    let hole = [(PI / 3.0, 0.0, 4.0)];
    for (sx, vertices) in [(1.0, 4), (-1.0, 3)] {
        let imp = read(holed_cap(4.0 * sx, &hole).as_bytes(), "cap").unwrap();
        assert!(imp.rejected.is_empty(), "{sx}: {:?}", imp.rejected);
        assert!(imp.healed.is_empty() && imp.tolerant.is_empty());
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        assert_eq!(b.vertex_ids().count(), vertices, "{sx}");
        let (got_area, volume) = measure::area_and_volume(b);
        assert!(
            (volume - want).abs() <= 1e-9 * want,
            "{sx}: {volume} vs {want}"
        );
        assert!((got_area - area).abs() <= 1e-9 * area, "{sx}: {got_area}");
        let opt = crate::mesh::MeshOptions::within(0.01);
        let m = crate::mesh::tessellate(b, &opt).unwrap();
        let solid = b.solid_ids().next().unwrap();
        let rep = crate::mesh::report(b, &m, solid);
        assert!(rep.watertight(), "{rep:?}");
        assert_eq!(rep.degenerate_triangles, 0);
        assert!(
            (rep.volume.abs() - want).abs() <= area * opt.linear,
            "{}",
            rep.volume
        );
        round_trip(b);
    }
}

/// Where holes stand between the pole and the loop round it on every meridian, no seam from the
/// pole reaches the loop clear of them, and the cap is refused by name. Four holes of angular
/// radius 20° at 35° from the pole, a quarter turn apart, each shade 2 asin(sin 20°/sin 35°) =
/// 73.2° of the turn, and four more at 80°, between them, each shade 2 asin(sin 20°/sin 80°) =
/// 40.6°, which covers the 16.8° gaps the first four leave. All lie nearer the pole than the
/// loop, 126.87° from it, and no two meet: the nearest centres lie 47.8° apart.
#[test]
fn a_cap_whose_holes_shade_its_loop_from_the_pole_all_round_is_refused() {
    let d = 5.0 * (20f64).to_radians().cos();
    let holes: Vec<(f64, f64, f64)> = (0..8)
        .map(|k| {
            let theta = if k % 2 == 0 { 35f64 } else { 80f64 };
            (theta.to_radians(), k as f64 * PI / 4.0, d)
        })
        .collect();
    let imp = read(holed_cap(4.0, &holes).as_bytes(), "cap").unwrap();
    assert_eq!(imp.rejected.len(), 1, "{:?}", imp.rejected);
    assert!(
        imp.rejected[0].contains(
            "no seam from the pole of a face reaches the loop round it clear of its other loops"
        ),
        "{:?}",
        imp.rejected
    );
}

/// A cap whose loop round the pole the file flags as used against the way it lists it is read
/// first as the cap over the other pole, and turned to agree with the discs across its edges; its
/// seam then runs to the new pole, and starts where a seam the read places there would, clear of
/// its holes. The cut ball of `a_caps_seam_to_its_pole_clears_its_holes`, so the same 434π/3 and
/// 95π: from (4, 0, −3) the meridian to the new pole runs through the hole, and the seam starts at
/// a new point of the circle; from (−4, 0, −3) it starts at the file's vertex.
#[test]
fn a_turned_caps_seam_to_its_new_pole_clears_its_holes() {
    let (want, area) = (434.0 * PI / 3.0, 95.0 * PI);
    let hole = [Hole::at(PI / 3.0, 0.0, 4.0)];
    for (sx, vertices) in [(1.0, 4), (-1.0, 3)] {
        let (text, volume, got_area) = holed_ball(4.0 * sx, &hole, true);
        assert!((volume - want).abs() <= 1e-12 * want && (got_area - area).abs() <= 1e-12 * area);
        assert_eq!(reads_exactly(&text, &format!("{sx}"), want, area), vertices);
    }
}

/// A seam clears holes that only touch the meridian from the loop's vertex, or reach over it by a
/// hair, and holes that touch the loop round the pole. Each solid's volume and area are the
/// ball's above z = −3, 448π/3 and 96π, less each hole's cap, πh²(15 − h)/3, and zone, 10πh, plus
/// its disc, π(25 − d²), h = 5 − d ([`Hole::measures`]).
///
/// - A hole of angular radius β = 30° about the direction at θ = 60° from the pole, φ =
///   ∓asin(sin β/sin θ) about it, touches the meridian φ = 0 through the vertex (4, 0, −3) at the
///   angle acos(cos θ/cos β) from the pole (the right spherical triangle of the pole, the centre
///   and the point of tangency), where its vertex is; at φ = asin(sin β/sin θ) − 1e-6 it reaches
///   over that meridian.
/// - The hole beyond the plane x = 4, of radius 3, touches the circle at z = −3 at the vertex (4,
///   0, −3), its own vertex: 434π/3 and 95π.
#[test]
fn a_caps_seam_clears_holes_that_graze_its_vertex_meridian_or_touch_its_loop() {
    let (theta, beta) = (PI / 3.0, PI / 6.0);
    let side = (beta.sin() / theta.sin()).asin();
    let touches = 5.0
        * Vec3::new(
            (theta.cos() / beta.cos()).acos().sin(),
            0.0,
            theta.cos() / beta.cos(),
        );
    let d = 5.0 * beta.cos();
    let grazing = |phi: f64, toward: Option<Vec3>| {
        let hole = Hole::at(theta, phi, d);
        let toward = toward.map_or(hole.toward, |t| t - hole.n * d);
        Hole { toward, ..hole }
    };
    let cases = [
        ("touching from +y", grazing(side, Some(touches))),
        ("touching from −y", grazing(-side, Some(touches))),
        (
            "reaching over",
            grazing(side - 1e-6, Some(Vec3::new(0.0, 0.0, 5.0))),
        ),
        (
            "touching the loop",
            Hole {
                toward: -Vec3::Z,
                ..Hole::at(PI / 2.0, 0.0, 4.0)
            },
        ),
    ];
    for (name, hole) in cases {
        let (text, volume, area) = holed_ball(4.0, &[hole], false);
        reads_exactly(&text, name, volume, area);
    }
    let (_, volume, area) = holed_ball(4.0, &[cases[3].1], false);
    assert!(
        (volume - 434.0 * PI / 3.0).abs() <= 1e-12 * volume
            && (area - 95.0 * PI).abs() <= 1e-12 * area
    );
}

/// Where holes leave the seam one gap a little wider than the spacing of the 64 half-planes, the
/// read finds it. Four holes of angular radius 20° at 35° from the pole, a quarter turn apart,
/// shade 2α of the turn each, α = asin(sin 20°/sin 35°) = 36.6°; three of angular radius 20° at
/// 80°, between them, cover three of the gaps they leave, and a fourth at 80° covers the last from
/// α + 8° to 90° − α + 1°, leaving 8° clear: at 80° from the pole a hole of angular radius β
/// shades 2 asin(sin β/sin 80°) of the turn, so its β is asin(sin 80° sin w) for the half-width w.
#[test]
fn a_caps_seam_passes_between_holes_through_a_gap_wider_than_its_search_steps() {
    let deg = PI / 180.0;
    let d = |beta: f64| 5.0 * beta.cos();
    let alpha = ((20.0 * deg).sin() / (35.0 * deg).sin()).asin();
    let mut holes: Vec<Hole> = (0..4)
        .map(|k| Hole::at(35.0 * deg, k as f64 * PI / 2.0, d(20.0 * deg)))
        .collect();
    holes.extend(
        (1..4).map(|k| Hole::at(80.0 * deg, PI / 4.0 + k as f64 * PI / 2.0, d(20.0 * deg))),
    );
    let (lo, hi) = (alpha + 8.0 * deg, PI / 2.0 - alpha + deg);
    let beta = ((80.0 * deg).sin() * (0.5 * (hi - lo)).sin()).asin();
    holes.push(Hole::at(80.0 * deg, 0.5 * (lo + hi), d(beta)));
    let (text, volume, area) = holed_ball(4.0, &holes, false);
    reads_exactly(&text, "gap", volume, area);
}

/// Where holes leave the seam one window narrower than the spacing the read once searched at,
/// 5.625°, the read finds it wherever it lies: on one of those directions or between two, the loop's
/// vertex staying at φ = 0. The holes of
/// `a_caps_seam_passes_between_holes_through_a_gap_wider_than_its_search_steps`, with the fourth at
/// 80° covering from the window's far side to 90° − α + 1° of its quarter, and all turned by the
/// window's start less α, so the window runs from `start` to `start + w`.
#[test]
fn a_caps_seam_passes_through_a_window_narrower_than_any_search_step_wherever_it_lies() {
    let deg = PI / 180.0;
    let d = |beta: f64| 5.0 * beta.cos();
    let alpha = ((20.0 * deg).sin() / (35.0 * deg).sin()).asin();
    // Windows from the issue's table, as (width, start) in degrees; and windows starting on the old
    // directions 39.375° and 45°, and between them.
    let a = alpha / deg;
    let cases = [
        (3.0, a),
        (3.0, a + 3.0),
        (4.0, a + 3.0),
        (4.0, a + 5.0),
        (5.0, a + 3.0),
        (5.0, a + 4.0),
        (2.0, 39.375),
        (1.0, 45.0),
        (1.0, 42.1875),
    ];
    for (w, start) in cases {
        let turn = start * deg - alpha;
        let mut holes: Vec<Hole> = (0..4)
            .map(|k| Hole::at(35.0 * deg, turn + k as f64 * PI / 2.0, d(20.0 * deg)))
            .collect();
        holes.extend((1..4).map(|k| {
            Hole::at(
                80.0 * deg,
                turn + PI / 4.0 + k as f64 * PI / 2.0,
                d(20.0 * deg),
            )
        }));
        let (lo, hi) = (alpha + w * deg, PI / 2.0 - alpha + deg);
        let beta = ((80.0 * deg).sin() * (0.5 * (hi - lo)).sin()).asin();
        holes.push(Hole::at(80.0 * deg, turn + 0.5 * (lo + hi), d(beta)));
        let (text, volume, area) = holed_ball(4.0, &holes, false);
        reads_exactly(&text, &format!("{w}° from {start}°"), volume, area);
    }
}

/// The cone of half-angle 45° on the disc of radius 4 at z = 0, apex (0, 0, 4), with a window cut
/// into its side over the quarter turn 0 ≤ φ ≤ π/2 between z = 1 and z = 2, down to the cylinder
/// of radius 1: the cone face has the base circle for its loop round the apex, with one vertex at
/// φ = `phi`, and the window's outline for a hole, two arcs and two generators of the cone. The
/// generator in y = 0 lies in the half-plane through the vertex at φ = 0, and the one through φ =
/// π/4 runs through the window.
fn windowed_cone(phi: f64) -> String {
    let mut s = Entities::default();
    let at = s.placement(Vec3::ZERO, -Vec3::Z, Vec3::X);
    let cone = s.put(format!("CONICAL_SURFACE('',#{at},4.,{:?})", PI / 4.0));
    let v = s.vertex(Vec3::new(4.0 * phi.cos(), 4.0 * phi.sin(), 0.0));
    let at = s.placement(Vec3::ZERO, Vec3::Z, Vec3::new(phi.cos(), phi.sin(), 0.0));
    let base = s.arc(v, v, at, 4.0);
    // The window's corners on the cone, a to d, and on the cylinder below them, e to h.
    let corners = [
        Vec3::new(3.0, 0.0, 1.0),
        Vec3::new(2.0, 0.0, 2.0),
        Vec3::new(0.0, 2.0, 2.0),
        Vec3::new(0.0, 3.0, 1.0),
        Vec3::new(1.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 2.0),
        Vec3::new(0.0, 1.0, 2.0),
        Vec3::new(0.0, 1.0, 1.0),
    ];
    let [a, b, c, d, e, f, g, h] = corners.map(|p| (s.vertex(p), p));
    let level = |s: &mut Entities, z: f64| s.placement(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X);
    let ab = s.line(a, b);
    let dc = s.line(d, c);
    let at = level(&mut s, 2.0);
    let bc = s.arc(b.0, c.0, at, 2.0);
    let fg = s.arc(f.0, g.0, at, 1.0);
    let at = level(&mut s, 1.0);
    let ad = s.arc(a.0, d.0, at, 3.0);
    let eh = s.arc(e.0, h.0, at, 1.0);
    let (bf, gc, hd, ea, ef, hg) = (
        s.line(b, f),
        s.line(g, c),
        s.line(h, d),
        s.line(e, a),
        s.line(e, f),
        s.line(h, g),
    );
    let mut faces = vec![s.face(
        cone,
        &[
            (&[(base, true)], true),
            (&[(ab, true), (bc, true), (dc, false), (ad, false)], true),
        ],
    )];
    let mut plane = |s: &mut Entities, o: Vec3, z: Vec3, x: Vec3, edges: &[(u64, bool)]| {
        let at = s.placement(o, z, x);
        let p = s.put(format!("PLANE('',#{at})"));
        faces.push(s.face(p, &[(edges, true)]));
    };
    plane(&mut s, Vec3::ZERO, -Vec3::Z, Vec3::X, &[(base, false)]);
    let (up, low) = (Vec3::new(0.0, 0.0, 2.0), Vec3::new(0.0, 0.0, 1.0));
    plane(
        &mut s,
        up,
        -Vec3::Z,
        Vec3::X,
        &[(bc, false), (bf, true), (fg, true), (gc, true)],
    );
    plane(
        &mut s,
        low,
        Vec3::Z,
        Vec3::X,
        &[(ad, true), (hd, false), (eh, false), (ea, true)],
    );
    plane(
        &mut s,
        Vec3::ZERO,
        Vec3::Y,
        Vec3::X,
        &[(ef, true), (bf, false), (ab, false), (ea, false)],
    );
    plane(
        &mut s,
        Vec3::ZERO,
        Vec3::X,
        Vec3::Y,
        &[(dc, true), (gc, false), (hg, false), (hd, true)],
    );
    let at = s.placement(Vec3::ZERO, Vec3::Z, Vec3::X);
    let cylinder = s.put(format!("CYLINDRICAL_SURFACE('',#{at},1.)"));
    faces.push(s.face(
        cylinder,
        &[(&[(eh, true), (hg, true), (fg, false), (ef, false)], true)],
    ));
    s.solid(&faces)
}

/// A cone's seam to its apex clears a hole in its side, from a vertex whose generator runs through
/// the hole or along its side. The cone holds 64π/3 (πr²h/3, r = h = 4); the window takes a
/// quarter of the frustum between z = 1 and z = 2 less the cylinder within it, (π/4)(∫₁² (4 −
/// z)² dz − 1) = (π/4)(19/3 − 1) = 4π/3, leaving 20π. The area: the cone's side, πr·√2r = 16√2π,
/// less a quarter of the frustum's, π(3 + 2)√2/4, the base 16π, the window's floor and ceiling
/// (π/4)(9 − 1) and (π/4)(4 − 1), its back, a quarter of the cylinder's 2π, and its two sides,
/// trapezia of area 3/2.
#[test]
fn a_cones_seam_to_its_apex_clears_a_window_in_its_side() {
    let volume = 20.0 * PI;
    let area = 16.0 * 2f64.sqrt() * PI - 5.0 * 2f64.sqrt() * PI / 4.0
        + 16.0 * PI
        + 2.0 * PI
        + 0.75 * PI
        + 0.5 * PI
        + 3.0;
    for phi in [0.0, PI / 4.0, PI] {
        reads_exactly(&windowed_cone(phi), &format!("{phi}"), volume, area);
    }
}

/// The cone of half-angle 45° on the disc of radius 4 at z = 0, apex (0, 0, 4): the cone face has
/// the base circle for its loop round the apex, with one vertex at `p`, which may lie off the
/// circle. It holds 64π/3 (πr²h/3, r = h = 4), and its area is the side's πr·√2r = 16√2π and the
/// base's 16π.
fn cone_on(p: Vec3) -> String {
    let mut s = Entities::default();
    let at = s.placement(Vec3::ZERO, -Vec3::Z, Vec3::X);
    let cone = s.put(format!("CONICAL_SURFACE('',#{at},4.,{:?})", PI / 4.0));
    let v = s.vertex(p);
    let at = s.placement(Vec3::ZERO, Vec3::Z, Vec3::X);
    let base = s.arc(v, v, at, 4.0);
    let mut faces = vec![s.face(cone, &[(&[(base, true)], true)])];
    let at = s.placement(Vec3::ZERO, -Vec3::Z, Vec3::X);
    let plane = s.put(format!("PLANE('',#{at})"));
    faces.push(s.face(plane, &[(&[(base, false)], true)]));
    s.solid(&faces)
}

/// A cap whose loop's vertices lie off their circle by δ, less than healing moves a vertex, reads
/// as the same cap with them on it, healed: the seam starts at the vertex where it starts on the
/// circle, told by the edges that end there, and no edge is split beside a vertex. Each vertex
/// lies δ = 2e-7 to 1e-3 mm off the circle of radius 4 at z = −3, outward or up: the nearest point
/// of the circle is δ away, and healing moves the vertex there, no further. The surfaces stay,
/// so the measures are those of the exact solid:
///
/// - the ball above z = −3, 448π/3 and 96π, its vertex at (4 + δ, 0, −3) or (4, 0, −3 + δ), as
///   written and with its loop turned;
/// - the ball cut by the hole of `a_caps_seam_to_its_pole_clears_its_holes`, 434π/3 and 95π, its
///   vertex at −x, where the seam starts, and at +x, where a new vertex starts it, as written and
///   turned;
/// - that cut ball with its circle in four arcs, a vertex at each quarter turn, each 1e-6 off
///   outward, as written and turned;
/// - the cone of [`cone_on`], 64π/3 and 16√2π + 16π, its base vertex at (4 + δ, 0, 0) or
///   (4, 0, δ).
///
/// Each has as many vertices as the cap with its vertices on the circle.
///
/// Nor is an edge split beside a vertex where the seam's start is found among half-planes about
/// the axis: the cut ball with its circle in two arcs, from the vertex at +x, whose meridian runs
/// through the hole, to one at φ = π + ε, ε = 5e-8 to 2.5e-6, beside the start the search finds
/// at φ = π, the middle of the half-planes clear of the hole, which is symmetric about y = 0. The
/// seam starts at that vertex rather than at a new one 4ε from it, and the solid has as many
/// vertices as with ε = 0.
#[test]
fn a_caps_loop_vertex_off_its_circle_by_less_than_healing_moves_it_is_healed_onto_it() {
    let hole = Hole::at(PI / 3.0, 0.0, 4.0);
    let at = |phi: f64, out: f64, up: f64| {
        Vec3::new((4.0 + out) * phi.cos(), (4.0 + out) * phi.sin(), -3.0 + up)
    };
    let both = |d: f64| [(d, 0.0), (0.0, d)];
    for d in [2e-7, 1e-6, 1e-5, 1e-4, 1e-3] {
        let reach = Some(d * (1.0 + 1e-9));
        for (out, up) in both(d) {
            for turned in [false, true] {
                let name = format!("δ = {d:e} out {out:e} up {up:e}, turned {turned}");
                for (phi, holes) in [(0.0, &[][..]), (PI, &[hole][..]), (0.0, &[hole][..])] {
                    let (text, volume, area) = split_holed_ball(&[at(phi, out, up)], holes, turned);
                    let (exact, ..) = split_holed_ball(&[at(phi, 0.0, 0.0)], holes, turned);
                    let name = format!("{name}, φ {phi}, {} holes", holes.len());
                    assert_eq!(
                        reads_healed(&text, &name, volume, area, reach),
                        reads_exactly(&exact, &name, volume, area),
                        "{name}"
                    );
                }
            }
            let (volume, area) = (64.0 * PI / 3.0, 16.0 * 2f64.sqrt() * PI + 16.0 * PI);
            let p = Vec3::new(4.0 + out, 0.0, up);
            let name = format!("cone, δ = {d:e} out {out:e} up {up:e}");
            assert_eq!(
                reads_healed(&cone_on(p), &name, volume, area, reach),
                reads_exactly(&cone_on(Vec3::new(4.0, 0.0, 0.0)), &name, volume, area),
            );
        }
    }
    for turned in [false, true] {
        let halves = |e: f64| [at(0.0, 0.0, 0.0), at(PI + e, 0.0, 0.0)];
        let (exact, volume, area) = split_holed_ball(&halves(0.0), &[hole], turned);
        let vertices = reads_exactly(&exact, "two arcs", volume, area);
        for e in [5e-8, 2.5e-7, 2.5e-6] {
            let (text, ..) = split_holed_ball(&halves(e), &[hole], turned);
            let name = format!("two arcs, ε = {e:e}, turned {turned}");
            assert_eq!(
                reads_exactly(&text, &name, volume, area),
                vertices,
                "{name}"
            );
        }
    }
    let quarters = [0.0, PI / 2.0, PI, 1.5 * PI];
    for turned in [false, true] {
        let off: Vec<Vec3> = quarters.iter().map(|&phi| at(phi, 1e-6, 0.0)).collect();
        let on: Vec<Vec3> = quarters.iter().map(|&phi| at(phi, 0.0, 0.0)).collect();
        let (text, volume, area) = split_holed_ball(&off, &[hole], turned);
        let (exact, ..) = split_holed_ball(&on, &[hole], turned);
        let name = format!("four arcs, turned {turned}");
        assert_eq!(
            reads_healed(&text, &name, volume, area, Some(1e-6 * (1.0 + 1e-9))),
            reads_exactly(&exact, &name, volume, area),
            "{name}"
        );
    }
}

/// The azimuth about +z of `p`, in [0, 2π).
fn azimuth(p: Vec3) -> f64 {
    p.y.atan2(p.x).rem_euclid(TAU)
}

/// A hole whose rim passes between the meridians at azimuths `clear` and `cut`, square to the
/// meridian midway between them, crossing the one at `cut` and missing the one at `clear`: its
/// centre 60° from the pole, 30° from `clear` the way `cut` lies, and its angular radius β its
/// angular distance from the meridian at the azimuth m midway, sin β = sin 60° sin |φ − m| (the
/// right spherical triangle of the pole, the centre and the foot of the perpendicular on the
/// meridian), its vertex toward the pole.
fn wedge_hole(clear: f64, cut: f64) -> Hole {
    let theta = PI / 3.0;
    let phi = clear + (cut - clear).signum() * PI / 6.0;
    let mid = 0.5 * (clear + cut);
    let beta = (theta.sin() * (phi - mid).abs().sin()).asin();
    Hole {
        toward: Vec3::Z,
        ..Hole::at(theta, phi, 5.0 * beta.cos())
    }
}

/// A cap whose loop's vertex lies off its circle, the circle's centre off the sphere's axis, is
/// seamed from that vertex, as where it lies on the circle: the meridian the seam follows is the
/// one through the circle's end at the vertex, where healing moves the vertex, not the one through
/// the vertex's point, which meets the circle elsewhere. The ball of radius 5 cut by the plane
/// n₀·p = −3, n₀ tilted 10° from +z ([`tilted_holed_ball`]), with one vertex at ψ = π/2 moved δ =
/// 1e-6 to 1e-2 outward in the plane: (−3 sin 10°, 4 + δ, −3 cos 10°), whose azimuth about +z
/// differs from its nearest point of the circle's by about 3δ sin 10°/(16 + 9 sin² 10°), so that
/// the half-plane through it meets the circle some 0.13δ from that point, beyond the tolerance
/// from δ = 1e-6 up. It reads as the cap with its vertex on the circle, healed by δ, with the same
/// 2 vertices, the loop's and the pole's, as written and turned: 448π/3 and 96π, the ball's above
/// a plane 3 from its centre ([`holed_ball`]). Healing moves the vertex by δ to within 1e-10 mm:
/// the tilted circle's frame and the vertex are written to 17 digits, about 5 mm from the origin,
/// which leaves the distance between them a few 1e-12 mm off δ.
#[test]
fn a_tilted_caps_vertex_off_its_circle_starts_its_seam() {
    let tilt = 10f64.to_radians();
    for turned in [false, true] {
        let exact = tilted_holed_ball(tilt, &[tilted_at(tilt, PI / 2.0, 0.0)], &[], turned);
        let (volume, area) = (exact.1, exact.2);
        assert!(
            (volume - 448.0 * PI / 3.0).abs() <= 1e-12 * volume
                && (area - 96.0 * PI).abs() <= 1e-12 * area
        );
        assert_eq!(reads_exactly(&exact.0, "on the circle", volume, area), 2);
        for d in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2] {
            let (text, ..) = tilted_holed_ball(tilt, &[tilted_at(tilt, PI / 2.0, d)], &[], turned);
            let name = format!("δ = {d:e}, turned {turned}");
            let reach = Some(d + 1e-10);
            assert_eq!(reads_healed(&text, &name, volume, area, reach), 2, "{name}");
        }
    }
}

/// The seam starts at a loop's vertex near the point the read finds for it only where the seam
/// from that vertex is clear too. The tilted cap of
/// `a_tilted_caps_vertex_off_its_circle_starts_its_seam`, its loop's point nearest the pole q at
/// ψ = π, azimuth π, with vertices A and B at ψ = 0 and ψ = π + s, B a distance of about 4s =
/// 0.01 to 0.049 mm from q, within what healing moves a vertex ([`crate::step::MAX_HEAL`]):
///
/// - A hole of angular radius 20° 60° from the pole on A's meridian, azimuth 0, takes the seam
///   from A; a second, a [`wedge_hole`], passes between q's meridian and B's, about
///   5 asin(sin 60° sin(φ_B − π)/2) mm from each, 4.8e-3 mm and more, and takes the seam from B:
///   the read splits the circle at q and starts the seam there. Six vertices: A, B, q, the holes'
///   and the pole's.
/// - Without the second hole, the seam from B is clear, and the read starts it at B rather than
///   split the circle beside it: four vertices, A, B, the hole's and the pole's.
///
/// Each hole lies within 90° of the pole, and the circle 116.87° and more from it (126.87°, its
/// angle from n₀, less the tilt), so the solid holds 448π/3 and 96π less what each hole takes
/// ([`Hole::measures`]).
#[test]
fn a_caps_seam_starts_at_a_vertex_near_its_point_only_where_the_vertex_is_clear() {
    let tilt = 10f64.to_radians();
    let blocking = Hole {
        toward: Vec3::Z,
        ..Hole::at(PI / 3.0, 0.0, 5.0 * (20f64).to_radians().cos())
    };
    for d in [0.01, 0.02, 0.04, 0.049] {
        let b = tilted_at(tilt, PI + d / 4.0, 0.0);
        assert!(b.dist(tilted_at(tilt, PI, 0.0)) < crate::step::MAX_HEAL);
        let vertices = [tilted_at(tilt, 0.0, 0.0), b];
        for turned in [false, true] {
            let name = format!("|qB| = {d} mm, turned {turned}");
            let holes = [blocking, wedge_hole(PI, azimuth(b))];
            let (text, volume, area) = tilted_holed_ball(tilt, &vertices, &holes, turned);
            assert_eq!(reads_exactly(&text, &name, volume, area), 6, "{name}");
            let (text, volume, area) = tilted_holed_ball(tilt, &vertices, &holes[..1], turned);
            assert_eq!(reads_exactly(&text, &name, volume, area), 4, "{name}");
        }
    }
}

/// A vertex off its circle that starts a clear seam keeps it where another vertex lies near the
/// loop's point nearest the pole with a hole across its meridian. The tilted cap of
/// `a_tilted_caps_vertex_off_its_circle_starts_its_seam`, its first vertex A at ψ = π/2 moved δ =
/// 0 to 1e-3 outward, its meridian clear, and a second vertex B at ψ = π + s, 0.04 or 0.06 mm
/// from q at ψ = π, with a [`wedge_hole`] between q's meridian and B's. The seam starts at A, as
/// with A on the circle: four vertices, A, B, the hole's and the pole's, healed by δ where A lies
/// off the circle, as written and turned (to within 1e-10 mm, as in
/// `a_tilted_caps_vertex_off_its_circle_starts_its_seam`).
#[test]
fn a_caps_vertex_off_its_circle_keeps_its_clear_seam_beside_a_vertex_near_its_point() {
    let tilt = 10f64.to_radians();
    for d in [0.04, 0.06] {
        let b = tilted_at(tilt, PI + d / 4.0, 0.0);
        let holes = [wedge_hole(PI, azimuth(b))];
        for turned in [false, true] {
            for off in [0.0, 1e-6, 1e-4, 1e-3] {
                let vertices = [tilted_at(tilt, PI / 2.0, off), b];
                let (text, volume, area) = tilted_holed_ball(tilt, &vertices, &holes, turned);
                let name = format!("|qB| = {d} mm, δ = {off:e}, turned {turned}");
                let reach = (off > 0.0).then_some(off + 1e-10);
                assert_eq!(reads_healed(&text, &name, volume, area, reach), 4, "{name}");
            }
        }
    }
}

/// The text of `b` with its first cylinder written as an offset by `d` of a cylinder `d`
/// thinner, or of `basis` where given.
fn with_offset_cylinder(b: &Brep, d: f64, basis: Option<&str>) -> String {
    let text = write(b, "c").unwrap().replace("'springrep'", "'other'");
    let l = text
        .lines()
        .find(|l| l.contains("=CYLINDRICAL_SURFACE("))
        .unwrap();
    let (id, rest) = l.split_once('=').unwrap();
    let (head, r) = rest.rsplit_once(',').unwrap();
    let r: f64 = r.trim_end_matches(");").parse().unwrap();
    let inner = match basis {
        Some(s) => s.to_string(),
        None => format!("{head},{:?})", r - d),
    };
    text.replace(l, &format!("{id}=OFFSET_SURFACE('',#99990,{d:?},.F.);"))
        .replace(
            "ENDSEC;\nEND-ISO",
            &format!("#99990={inner};\nENDSEC;\nEND-ISO"),
        )
}

#[test]
fn offset_surfaces_read_as_the_surface_they_are() {
    let rod = extrude(&Profile::circle(Vec2::ZERO, 4.0), &Frame::WORLD, 5.0, "c").unwrap();
    let imp = read(with_offset_cylinder(&rod, 0.5, None).as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(imp.healed.is_empty());
    let want = measure::volume(&rod);
    assert!((measure::volume(&imp.brep) - want).abs() < 1e-9 * want);
    // An offset with no closed form is refused by name, never approximated.
    let ext = "SURFACE_OF_LINEAR_EXTRUSION('',#99991,#99992);\n\
               #99991=LINE('',#99993,#99992);\n#99992=VECTOR('',#99994,1.);\n\
               #99993=CARTESIAN_POINT('',(0.,0.,0.));\n#99994=DIRECTION('',(0.,0.,1.))";
    let imp = read(with_offset_cylinder(&rod, 0.5, Some(ext)).as_bytes(), "imp").unwrap();
    assert_eq!(imp.rejected.len(), 1);
    assert!(
        imp.rejected[0].contains("OFFSET_SURFACE"),
        "{:?}",
        imp.rejected
    );
}

fn mapped_part(part: &Brep, mapping_origin: u64, mapping: &str) -> String {
    let part = write(part, "part").unwrap();
    let data = part
        .split("DATA;\n")
        .nth(1)
        .unwrap()
        .split("ENDSEC;")
        .next()
        .unwrap();
    let rep = data
        .lines()
        .find(|l| l.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .and_then(|l| l[1..].split('=').next())
        .unwrap();
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_NAME('a','',(''),(''),'','other','');
ENDSEC;
DATA;
         {data}#9000=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
         #9010=PRODUCT('asm','asm','',(#3));
         #9011=PRODUCT_DEFINITION_FORMATION('','',#9010);
         #9012=PRODUCT_DEFINITION('design','',#9011,#6);
         #9013=PRODUCT_DEFINITION_SHAPE('','',#9012);
         #9014=SHAPE_REPRESENTATION('asm',(#9016),#9099);
         #9015=SHAPE_DEFINITION_REPRESENTATION(#9013,#9014);
         #9096=REPRESENTATION_MAP(#{mapping_origin},#{rep});
         #9020=AXIS2_PLACEMENT_3D('',#9021,#9022,#9023);
         #9021=CARTESIAN_POINT('',(0.,0.,0.));
         #9022=DIRECTION('',(0.,0.,1.));
         #9023=DIRECTION('',(1.,0.,0.));
         #9024=DIRECTION('',(0.,1.,0.));
         #9025=DIRECTION('',(-1.,0.,0.));
         #9026=DIRECTION('',(0.,-1.,0.));
         #9031=CARTESIAN_POINT('',(10.,0.,0.));
         #9099=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#9000))
                REPRESENTATION_CONTEXT('','3D'));
         {mapping}ENDSEC;
END-ISO-10303-21;
"
    )
}

#[test]
fn scaled_transformations_place_scaled_copies() {
    let part = block("b", [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let text = mapped_part(
        &part,
        9020,
        "#9016=MAPPED_ITEM('',#9096,#9018);
         #9018=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9023,#9024,#9031,2.,#9022);
",
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let b = imp.brep;
    // The part itself, and a copy twice its size whose corner sits at x = 10.
    assert_eq!(b.solid_ids().count(), 2);
    assert!((measure::volume(&b) - 9.0 * 6.0).abs() < 1e-9);
    let bb = measure::bbox(&b);
    assert!(
        (bb.max - Vec3::new(12.0, 4.0, 6.0)).max_abs() < 1e-9,
        "{bb:?}"
    );
}

#[test]
fn a_mapped_solid_with_coplanar_axes_is_reported_as_rejected() {
    let part = block("b", [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let text = mapped_part(
        &part,
        9020,
        "#9016=MAPPED_ITEM('',#9096,#9018);
         #9018=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9023,#9023,#9031,1.,#9022);
",
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert_eq!(imp.bodies.len(), 1);
    assert_eq!(imp.rejected.len(), 1, "{:?}", imp.rejected);
    let why = &imp.rejected[0];
    assert!(why.starts_with("#9016:"), "{why}");
    assert!(
        why.contains("STEP #9018: a transformation's axes are coplanar"),
        "{why}"
    );
}

#[test]
fn a_map_to_a_missing_representation_is_reported() {
    let part = block("b", [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    let text = mapped_part(
        &part,
        9020,
        "#9016=MAPPED_ITEM('',#9097,#9018);
         #9097=REPRESENTATION_MAP(#9020,#9900);
         #9018=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9023,#9024,#9031,1.,#9022);
",
    );
    let import = read(text.as_bytes(), "imp").unwrap();
    assert!(
        matches!(import.rejected.as_slice(), [reason] if reason.starts_with("#9016:") && reason.contains("#9900")),
        "{:?}",
        import.rejected
    );
}

#[test]
fn a_part_placed_by_a_map_is_read_once_where_the_map_puts_it() {
    let part = block("b", [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]);
    assert!(check::check(&part).is_empty());
    let text = mapped_part(
        &part,
        9020,
        "#9016=MAPPED_ITEM('',#9096,#9018);
         #9018=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9023,#9024,#9031,1.,#9022);
",
    );
    let part_definition = text
        .lines()
        .find(|l| l.contains("=PRODUCT_DEFINITION('design'"))
        .and_then(|l| l.split('=').next())
        .unwrap();
    let occurrence =
        format!("#9100=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#9012,{part_definition},$);\n");
    let occurrence_shape = "#9101=PRODUCT_DEFINITION_SHAPE('','',#9100);
#9102=SHAPE_DEFINITION_REPRESENTATION(#9101,#9014);
";
    let parent_shape = text.replace("ENDSEC;\nEND-ISO", &format!("{occurrence}ENDSEC;\nEND-ISO"));
    let shared_shape = parent_shape.replace(
        "ENDSEC;\nEND-ISO",
        &format!("{occurrence_shape}ENDSEC;\nEND-ISO"),
    );
    let used_shape =
        shared_shape.replace("#9015=SHAPE_DEFINITION_REPRESENTATION(#9013,#9014);", "");
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let holder = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    for (input, path) in [
        (parent_shape, &[9012, 9014, 9016, holder][..]),
        (shared_shape, &[9012, 9014, 9016, holder][..]),
        (used_shape, &[9012, 9100, 9014, 9016, holder][..]),
    ] {
        let imp = read(input.as_bytes(), "imp").unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert_eq!(imp.bodies.len(), 1);
        assert_eq!(imp.bodies[0].path, path);
        assert!(imp.bodies[0].instance.is_empty());
        assert!(check::check(&imp.brep).is_empty());
        let bb = measure::bbox(&imp.brep);
        // The map moves the block 10 mm along x.
        assert!(
            bb.min.dist(Point3::new(10.0, 0.0, 0.0)) <= crate::tol::LINEAR,
            "{bb:?}"
        );
        assert!(
            bb.max.dist(Point3::new(11.0, 2.0, 3.0)) <= crate::tol::LINEAR,
            "{bb:?}"
        );
    }
}

fn block_with_off_centre_bore() -> Brep {
    let plate = Profile::rect(Vec2::new(0.5, 1.0), 1.0, 2.0);
    let bore = Profile::circle(Vec2::new(0.25, 0.5), 0.25);
    let part = extrude(&plate.with_holes(bore.loops), &Frame::WORLD, 3.0, "plate").unwrap();
    assert!(check::check(&part).is_empty());
    part
}

fn assert_bored_block(
    body: &Brep,
    solid: crate::topo::SolidId,
    min: Vec3,
    max: Vec3,
    bore_centre: Vec2,
    scale: f64,
) {
    let bounds = measure::solid_bbox(body, solid);
    assert!(bounds.min.dist(min) <= crate::tol::LINEAR, "{bounds:?}");
    assert!(bounds.max.dist(max) <= crate::tol::LINEAR, "{bounds:?}");

    let bore_radius = 0.125;
    let cylinders: Vec<_> = body
        .solid_faces(solid)
        .into_iter()
        .filter_map(|f| match &body.face(f).surface {
            Surface::Cylinder(cylinder) => Some(cylinder),
            _ => None,
        })
        .collect();
    assert_eq!(cylinders.len(), 1);
    let bore = cylinders[0];
    assert!((bore.frame.origin.x - bore_centre.x).abs() <= crate::tol::LINEAR);
    assert!((bore.frame.origin.y - bore_centre.y).abs() <= crate::tol::LINEAR);
    assert!((bore.radius - bore_radius * scale).abs() <= crate::tol::LINEAR);
    let volume = measure::solid_volume(body, solid);
    let expected = 3.0 * (2.0 - PI * bore_radius * bore_radius) * scale.powi(3);
    assert!(
        (volume - expected).abs() <= crate::tol::LINEAR * 22.0 * scale.powi(2),
        "{volume}"
    );
}

fn assert_reflected_bore(axis3: &str) {
    let part = block_with_off_centre_bore();
    let text = mapped_part(
        &part,
        9020,
        &format!(
            "#9016=MAPPED_ITEM('',#9096,#9018);
             #9018=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9025,#9024,#9031,2.,{axis3});
"
        ),
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.bodies.len(), 2);
    let b = imp.brep;
    // The target maps (x, y, z) to (10 − 2x, 2y, 2z).
    assert_eq!(
        imp.bodies[1].placement,
        Affine {
            m: [[-2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
            t: Vec3::new(10.0, 0.0, 0.0),
        }
    );
    assert_bored_block(
        &b,
        imp.bodies[1].solid,
        Vec3::new(8.0, 0.0, 0.0),
        Vec3::new(10.0, 4.0, 6.0),
        Vec2::new(9.5, 1.0),
        2.0,
    );
    assert!(check::check(&b).is_empty());
}

#[test]
fn a_mapped_solid_reflects_its_off_centre_bore() {
    assert_reflected_bore("#9022");
}

#[test]
fn a_reflected_mapping_defaults_its_third_axis_to_positive_z() {
    assert_reflected_bore("$");
}

#[test]
fn nested_reflections_compose_around_a_rotated_mapping_origin() {
    let part = block_with_off_centre_bore();
    let text = mapped_part(
        &part,
        9047,
        "#9016=MAPPED_ITEM('',#9040,#9041);
         #9040=REPRESENTATION_MAP(#9020,#9042);
         #9041=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9023,#9026,#9043,0.5,#9022);
         #9042=SHAPE_REPRESENTATION('nested',(#9044),#9099);
         #9043=CARTESIAN_POINT('',(0.,10.,2.));
         #9044=MAPPED_ITEM('',#9096,#9046);
         #9046=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#9025,#9024,#9031,2.,#9022);
         #9047=AXIS2_PLACEMENT_3D('',#9048,#9022,#9024);
         #9048=CARTESIAN_POINT('',(1.,2.,3.));
",
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.bodies.len(), 2);
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let holder = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    let own = &imp.bodies[0];
    let mapped = &imp.bodies[1];
    assert_eq!(mapped.representation, Some(holder));
    assert_eq!(own.path, [step_ids(&file, "PRODUCT_DEFINITION")[0], holder]);
    assert_eq!(mapped.path, [9012, 9014, 9016, 9042, 9044, holder]);
    assert_eq!(
        own.placement,
        Affine {
            m: Transform::IDENTITY.r,
            t: Vec3::ZERO,
        }
    );
    assert_eq!(imp.face_sources, step_ids(&file, "ADVANCED_FACE").repeat(2));
    let b = imp.brep;
    assert_bored_block(
        &b,
        imp.bodies[0].solid,
        Vec3::ZERO,
        Vec3::new(1.0, 2.0, 3.0),
        Vec2::new(0.25, 0.5),
        1.0,
    );
    // The inner map is (14 − 2y, 2 − 2x, 2z − 6). The outer map scales by 1/2,
    // reflects Y, and translates by (0, 10, 2), giving (7 − y, 9 + x, z − 1).
    for p in [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z] {
        let expected = Vec3::new(7.0 - p.y, 9.0 + p.x, p.z - 1.0);
        assert!(mapped.placement.point(p).dist(expected) <= 1e-12);
    }
    assert_bored_block(
        &b,
        imp.bodies[1].solid,
        Vec3::new(5.0, 9.0, -1.0),
        Vec3::new(7.0, 10.0, 2.0),
        Vec2::new(6.5, 9.25),
        1.0,
    );
    assert!(check::check(&b).is_empty());
}

#[test]
fn paths_tell_apart_each_route_to_a_solid() {
    let part = block("b", [0.0; 3], [1.0, 2.0, 3.0]);
    let text = mapped_part(
        &part,
        9020,
        "#9016=MAPPED_ITEM('',#9096,#9020);
         #9030=SHAPE_REPRESENTATION('',(#9016),#9099);
         #9032=SHAPE_DEFINITION_REPRESENTATION(#9013,#9030);
",
    );
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let part_definition = step_ids(&file, "PRODUCT_DEFINITION")[0];
    let part_shape = step_ids(&file, "PRODUCT_DEFINITION_SHAPE")[0];
    let holder = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION")[0];
    // The two products share both the direct representation and the first mapped representation.
    let shared = format!(
        "#9200=SHAPE_DEFINITION_REPRESENTATION(#{part_shape},#9014);\n\
         #9201=SHAPE_DEFINITION_REPRESENTATION(#9013,#{holder});\n"
    );
    let shared = text.replace("ENDSEC;\nEND-ISO", &format!("{shared}ENDSEC;\nEND-ISO"));
    // The map is reached again through a linked representation, then through two
    // representations of one assembly use.
    let bound = "#9032=SHAPE_DEFINITION_REPRESENTATION(#9013,#9030);";
    let linked = text.replace(
        bound,
        "#9032=SHAPE_REPRESENTATION_RELATIONSHIP('','',#9014,#9030);",
    );
    let occurrence = format!(
        "#9100=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#9012,#{part_definition},$);
         #9101=PRODUCT_DEFINITION_SHAPE('','',#9100);
         #9102=SHAPE_DEFINITION_REPRESENTATION(#9101,#9014);
         #9103=SHAPE_DEFINITION_REPRESENTATION(#9101,#9030);"
    );
    let used = text.replace(bound, "").replace(
        "#9015=SHAPE_DEFINITION_REPRESENTATION(#9013,#9014);",
        &occurrence,
    );
    for (input, expected) in [
        (
            shared,
            &[
                &[part_definition, holder][..],
                &[part_definition, 9014, 9016, holder],
                &[9012, 9014, 9016, holder],
                &[9012, 9030, 9016, holder],
                &[9012, holder],
            ][..],
        ),
        (
            linked,
            &[
                &[part_definition, holder][..],
                &[9012, 9014, 9016, holder],
                &[9012, 9014, 9030, 9016, holder],
            ],
        ),
        (
            used,
            &[
                &[9012, 9100, 9014, 9016, holder][..],
                &[9012, 9100, 9030, 9016, holder],
            ],
        ),
    ] {
        let imp = read(input.as_bytes(), "imp").unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        let paths: Vec<&[u64]> = imp.bodies.iter().map(|b| &b.path[..]).collect();
        assert_eq!(paths, expected);
    }
}

#[test]
fn a_scaled_reflection_and_its_inverse_compose_to_identity() {
    let file = super::part21::parse(
        b"ISO-10303-21; DATA;
        #1=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#2,#3,#5,2.,#4);
        #2=DIRECTION('',(0.,1.,0.));
        #3=DIRECTION('',(1.,0.,0.));
        #4=DIRECTION('',(0.,0.,1.));
        #5=CARTESIAN_POINT('',(1.,2.,3.));
        ENDSEC; END-ISO-10303-21;",
    )
    .unwrap();
    let placing = super::geometry::Geometry::new(&file)
        .transform_of(1)
        .unwrap();
    let identity = super::geometry::Placing::IDENTITY;
    assert_eq!(placing.then(&placing.inverse()), identity);
    assert_eq!(placing.inverse().then(&placing), identity);
}

#[test]
fn a_transformation_operator_rejects_a_second_axis_in_the_first_and_third_axes_plane() {
    let file = super::part21::parse(
        b"ISO-10303-21; DATA;
        #1=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',#2,#3,#5,1.,#4);
        #2=DIRECTION('',(1.,0.,0.));
        #3=DIRECTION('',(1.,0.,1.));
        #4=DIRECTION('',(0.,0.,1.));
        #5=CARTESIAN_POINT('',(0.,0.,0.));
        ENDSEC; END-ISO-10303-21;",
    )
    .unwrap();
    assert!(matches!(
        super::geometry::Geometry::new(&file).transform_of(1),
        Err(crate::Error::InvalidInput(message)) if message.contains("STEP #1:")
    ));
}

#[test]
fn a_transformation_operator_defaults_its_first_axis_to_y_when_its_third_axis_is_x() {
    let file = super::part21::parse(
        b"ISO-10303-21; DATA;
        #1=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#2,#4,1.,#3);
        #2=DIRECTION('',(0.,0.,1.));
        #3=DIRECTION('',(1.,0.,0.));
        #4=CARTESIAN_POINT('',(0.,0.,0.));
        ENDSEC; END-ISO-10303-21;",
    )
    .unwrap();
    assert!(
        super::geometry::Geometry::new(&file)
            .transform_of(1)
            .is_ok()
    );
}

#[test]
fn touching_placed_solids_check_valid_each_but_not_as_one() {
    let mut b = block("a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    b.append(&block("b", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]));
    let text = write(&b, "board").unwrap();
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.brep.solid_ids().count(), 2);
    assert!(!check::check(&imp.brep).is_empty());
    assert!(check::check_each(&imp.brep).is_empty());
}

/// Where a pcurve puts the edge at its parameter `t`, on the face's surface as STEP parameterizes
/// it: a cone by height along its STEP axis, every other surface as the kernel does.
fn on_step_surface(s: &Surface, c2: &super::write::Curve2, t: f64) -> Vec3 {
    let uv = match c2 {
        super::write::Curve2::Line { origin, dir } => *origin + *dir * t,
        super::write::Curve2::Conic {
            center,
            x,
            major,
            minor,
        } => *center + *x * (major * t.cos()) + x.perp() * (minor * t.sin()),
        super::write::Curve2::Spline {
            degree,
            knots,
            ctrl,
            weights,
        } => {
            let pts: Vec<Vec3> = ctrl.iter().map(|p| Vec3::new(p.x, p.y, 0.0)).collect();
            let c = crate::geom::NurbsCurve::new(*degree, knots.clone(), pts, weights.clone());
            let p = c.unwrap().eval(t);
            Vec2::new(p.x, p.y)
        }
    };
    match s {
        Surface::Cone(c) => {
            let (sc, _) = super::write::step_cone(c).unwrap();
            let (fr, a) = (sc.frame, sc.half_angle);
            let (u, h) = (uv.x, uv.y);
            fr.origin + (fr.x * u.cos() + fr.y * u.sin()) * (sc.radius + h * a.tan()) + fr.z * h
        }
        _ => s.eval(uv.x, uv.y),
    }
}

/// Every coedge's pcurve, read on its face's surface as STEP parameterizes it, follows its edge
/// within the tolerance, and each edge is written with one per face, a seam with both.
fn assert_pcurves_follow(b: &Brep) {
    for c in b.coedge_ids() {
        let edge = b.edge(b.coedge(c).edge);
        let Some(curve) = &edge.curve else { continue };
        let s = &b.face(b.coedge_face(c)).surface;
        let c2 = super::write::pcurve(b, c).unwrap_or_else(|| panic!("{} has none", s.kind()));
        let (t0, t1) = edge.range;
        for i in 0..=200 {
            let t = t0 + (t1 - t0) * i as f64 / 200.0;
            let d = on_step_surface(s, &c2, t).dist(curve.eval(t));
            assert!(d <= crate::tol::LINEAR, "{} {d:e}", s.kind());
        }
    }
    let text = write(b, "part").unwrap();
    let edges = b.edge_ids().filter(|&e| !b.edge(e).is_degenerate()).count();
    let with = text.matches("=SURFACE_CURVE(").count() + text.matches("=SEAM_CURVE(").count();
    assert_eq!(with, edges);
    assert_eq!(text.matches("=PCURVE(").count(), 2 * edges);
}

// The top is (s + w², k·w⁴, s·w) for −1 ≤ s ≤ 0 and 0 ≤ w ≤ 1, with
// s = u − v/4 and w = v. Both partials lie along x at the origin. The edge
// s = 0 leaves there along y = k·x², beside the domain side v = 0. Its wall
// stops short by up to 1e-4 mm, so the read replaces the edge's curve and
// projects it. A projection along v = 0 misses part of the face.
#[test]
fn a_projected_edge_leaves_a_fold_into_the_patch() {
    use crate::geom::{NurbsCurve, NurbsSurface};
    use crate::sew::{Piece, Span, sew};
    let k = 0.2;
    let bezier = |d: usize| [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
    let row = |u: f64| {
        // The blossom's values of v, v² and v⁴ at the four rows of a Bézier quartic.
        let v = |j: usize| (j as f64 / 4.0, (j * j.saturating_sub(1)) as f64 / 12.0);
        (0..5).map(move |j| {
            let (e, q) = v(j);
            Vec3::new(
                u - 0.25 * e + q,
                if j == 4 { k } else { 0.0 },
                u * e - 0.25 * q,
            )
        })
    };
    let net = row(-1.0).chain(row(1.25)).collect();
    let knots = (vec![-1.0, -1.0, 1.25, 1.25], bezier(4));
    let top = NurbsSurface::new((1, 4), knots, (2, 5), net, None).unwrap();
    // The outline: the side v = 0 to the fold, the parabola, the side v = 1, and back along s = −1.
    let outline = [
        vec![(-1.0, 0.0, 0.0), (0.0, 0.0, 0.0)],
        vec![(0.0, 0.0, 0.0), (0.5, 0.0, 0.0), (1.0, k, 0.0)],
        vec![(1.0, k, 0.0), (0.0, k, -1.0)],
        vec![
            (0.0, k, -1.0),
            (-0.5, 0.0, -0.75),
            (-5.0 / 6.0, 0.0, -0.5),
            (-1.0, 0.0, -0.25),
            (-1.0, 0.0, 0.0),
        ],
    ];
    let side = |i: usize, foot: bool| -> Vec<Vec3> {
        let at = |&(x, y, z): &(f64, f64, f64)| Vec3::new(x, if foot { -1.0 } else { y }, z);
        outline[i].iter().map(at).collect()
    };
    let span = |i: usize, foot: bool| {
        let c = NurbsCurve::new(
            outline[i].len() - 1,
            bezier(outline[i].len() - 1),
            side(i, foot),
            None,
        );
        Span::new(Curve::Nurbs(Box::new(c.unwrap())), 0.0, 1.0)
    };
    let wall = |i: usize, short: f64| {
        let (n, mut head) = (outline[i].len(), side(i, false));
        for p in &mut head[1..n - 1] {
            p.y -= 2.0 * short;
        }
        let net = side(i, true)
            .into_iter()
            .zip(head)
            .flat_map(|(p, q)| [p, q])
            .collect();
        NurbsSurface::new((n - 1, 1), (bezier(n - 1), bezier(1)), (n, 2), net, None).unwrap()
    };
    let mut pieces = vec![
        Piece::bounded(
            Surface::Nurbs(Box::new(top)),
            vec![(0..4).map(|i| span(i, false)).collect()],
            "top",
        ),
        Piece::planar(vec![(0..4).map(|i| span(i, true)).collect()], "low").unwrap(),
    ];
    pieces.extend((0..4).map(|i| Piece::whole(wall(i, 0.0), &format!("wall{i}")).unwrap()));
    let mut b = sew(&pieces, crate::tol::LINEAR, "fold").unwrap();
    // Integrate (1 + k·w⁴)(2w² − s) above the base y = −1. For area,
    // integrate hypot(2w² − s, 4k·w³·sqrt(1 + w²)) in s analytically,
    // then in w by Simpson's rule (256 and 512 panels agree to 1e-10).
    let exact = 7.0 / 6.0 + k * (2.0 / 7.0 + 0.1);
    let area = |b: &Brep| measure::face_area(b, b.face_ids().next().unwrap());
    let sound = 1.20656297562;
    assert!((area(&b) - sound).abs() < 1e-7);
    assert!(check::check(&b).is_empty() && (measure::volume(&b) - exact).abs() < 1e-7);
    let f = b.face_ids().nth(3).unwrap();
    b.face_mut(f).surface = Surface::Nurbs(Box::new(wall(1, 1e-4)));
    let imp = read(
        with_uncertainty(&write(&b, "fold").unwrap(), 1e-6).as_bytes(),
        "imp",
    )
    .unwrap();
    assert!(imp.rejected.is_empty() && check::check(&imp.brep).is_empty());
    assert!(!imp.healed.is_empty() && !imp.tolerant.is_empty());
    let (vol, top) = (measure::volume(&imp.brep) - exact, area(&imp.brep) - sound);
    // On the parabola x = w². The neighboring domain side has w = 0
    // instead, even where its spatial gap still fits the edge tolerance.
    let b = &imp.brep;
    let top_face = b.face_ids().next().unwrap();
    let c = b
        .coedge_ids()
        .find(|&c| {
            b.coedge_face(c) == top_face && b.edge_tolerance(b.coedge(c).edge) > crate::tol::LINEAR
        })
        .unwrap();
    let co = b.coedge(c);
    let edge = b.edge(co.edge);
    for n in [16, 64, 256, 1024] {
        let ts = crate::check::coedge_params(b, c, n);
        for (t, uv) in ts.iter().zip(b.coedge_uvs(c, &ts)) {
            let p = edge.curve.as_ref().unwrap().eval(*t);
            assert!(
                (uv.y * uv.y - p.x).abs() < 1e-3,
                "{n} steps, {p:?} at {uv:?}"
            );
        }
    }
    assert!(
        vol.abs() < 1e-3 && top.abs() < 1e-3,
        "volume off by {vol:e} mm³ of {exact}, top by {top:e} mm² of {sound}"
    );
}

#[test]
fn pcurves_follow_their_edges_on_every_surface() {
    // A frustum narrowing up its axis (written about the reversed axis) and one widening, each cut
    // by a tilted block, so their cones carry traced conic sections as well as their own circles.
    for pts in [
        [(0.0, 0.0), (6.0, 0.0), (3.0, 5.0), (0.0, 5.0)],
        [(0.0, 0.0), (3.0, 0.0), (6.0, 5.0), (0.0, 5.0)],
    ] {
        let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
        let p = Profile::polygon(&pts, &["a", "b", "c", "d"]);
        let cone = revolve(&p, &xz(), Vec3::ZERO, Vec3::Z, TAU, "t").unwrap();
        let mut cut = block("k", [0.0, -10.0, -10.0], [20.0, 10.0, 10.0]);
        cut.transform(&crate::math::Transform::rotation(
            Vec3::new(2.0, 0.0, 2.5),
            Vec3::new(0.3, 1.0, 0.2).unit().unwrap(),
            0.4,
        ));
        let d = boolean::difference(&cone, &cut).unwrap();
        assert_pcurves_follow(&d);
        round_trip(&d);
    }
    // Traced curves on rational B-spline sides, and the loft's own edges on its plane caps.
    assert_pcurves_follow(&drilled_twist());
}

/// A twisted loft with a rod through its sides.
fn drilled_twist() -> Brep {
    let sq = Profile::rect(Vec2::ZERO, 6.0, 6.0);
    let sections: Vec<crate::loft::Section> = (0..2)
        .map(|i| {
            let th = 0.6 * i as f64;
            crate::loft::Section {
                profile: sq.clone(),
                frame: Frame::new(
                    Vec3::new(0.0, 0.0, 8.0 * i as f64),
                    Vec3::Z,
                    Vec3::new(th.cos(), th.sin(), 0.0),
                )
                .unwrap(),
            }
        })
        .collect();
    let loft = crate::loft::loft(&sections, false, "l").unwrap();
    let rod = extrude(
        &Profile::circle(Vec2::new(4.0, 1.0), 3.0),
        &Frame::new(Vec3::new(-10.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        20.0,
        "r",
    )
    .unwrap();
    boolean::difference(&loft, &rod).unwrap()
}

/// Whether `s` is a spline open in both parameters.
fn open_spline(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_)) && s.u_period().is_none() && s.v_period().is_none()
}

// The net of an open spline face and the cuts of its edges are read off its pcurves, which are
// written as well: each is worked out once for all three, and so is one no fit is found for, on
// faces moved off their edges by less than the tolerance but more than a fit may stray.
#[test]
fn each_pcurve_is_worked_out_once() {
    let sound = drilled_twist();
    let mut off = sound.clone();
    let up = Transform::translation(Vec3::new(8e-8, 8e-8, 0.0));
    for f in off.face_ids().collect::<Vec<_>>() {
        let s = &mut off.face_mut(f).surface;
        if open_spline(s) {
            *s = s.transformed(&up);
        }
    }
    for (b, all) in [(sound, true), (off, false)] {
        let coedges = (b.coedge_ids())
            .filter(|&c| !b.edge(b.coedge(c).edge).is_degenerate())
            .count();
        let before = super::write::pcurves_sought();
        let text = write(&b, "part").unwrap();
        assert_eq!(super::write::pcurves_sought() - before, coedges);
        assert_eq!(text.matches("=PCURVE(").count() == coedges, all);
    }
}

// A finer fit keeps the points of the one before it, so a pcurve is worked out in about two steps
// along its edge for each of its points: one to the point, and one on to the next, which shows
// that a walk through them all would come to the same.
#[test]
fn a_finer_fit_follows_its_new_points_only() {
    use crate::topo::pcurve::follows;
    let b = drilled_twist();
    let mut finest = 0;
    for c in b.coedge_ids() {
        if !open_spline(&b.face(b.coedge_face(c)).surface) {
            continue;
        }
        let before = follows();
        let c2 = super::write::pcurve(&b, c).unwrap();
        let steps = follows() - before;
        let super::write::Curve2::Spline { ctrl, .. } = c2 else {
            continue;
        };
        // The fit has a pole for each point it goes through.
        let points = ctrl.len();
        finest = finest.max(points);
        assert!(steps <= 2 * points, "{steps} steps for {points} points");
    }
    assert!(finest > 64, "{finest} points");
}

/// A rod with a V groove of three turns cut round it, off both its ends.
fn threaded_rod() -> Brep {
    use crate::sweep::{Helix, helix};
    let v = [(4.4, 0.0), (5.1, -0.4), (5.1, 0.4)].map(|(x, y)| Vec2::new(x, y));
    let groove = Profile::polygon(&v, &["g0", "g1", "g2"]);
    let screw = Helix {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        rise: 1.0 / TAU,
        sign: 1.0,
    };
    let plane = Frame::new(-Vec3::Z, -Vec3::Y, Vec3::X).unwrap();
    let thread = helix(&groove, &plane, &screw, 3.0 * TAU, "t").unwrap();
    let rod = crate::primitive::cylinder(&Frame::WORLD, 5.0, 1.0, "rod").unwrap();
    boolean::difference(&rod, &thread).unwrap()
}

// The points a fitted pcurve goes through are those of one walk along its coedge over all of them:
// on a loft's twisted sides, a thread's flanks, and a swept tooth flank with a bore through it.
#[test]
fn a_fitted_pcurve_goes_through_the_points_of_one_walk() {
    let flank = include_bytes!("../../tests/fixtures/bevel-pinion-flank-swept.step");
    let flank = super::read_part(flank, "flank").unwrap();
    let bb = measure::bbox(&flank);
    let along = Vec3::new(1.0, 0.13, 0.07);
    let bore = Frame::from_axis((bb.min + bb.max) * 0.5 - along * 40.0, along).unwrap();
    let bore = crate::primitive::cylinder(&bore, 1.0, 80.0, "bore").unwrap();
    let flank = boolean::difference(&flank, &bore).unwrap();
    let mut fitted = 0;
    for b in [drilled_twist(), threaded_rod(), flank] {
        for c in b.coedge_ids() {
            let s = &b.face(b.coedge_face(c)).surface;
            let co = b.coedge(c);
            if !open_spline(s) || !matches!(co.pcurve, crate::topo::PCurve::Projected { .. }) {
                continue;
            }
            let Some(super::write::Curve2::Spline { knots, ctrl, .. }) =
                super::write::pcurve(&b, c)
            else {
                continue;
            };
            fitted += 1;
            // The fit's points stand at its knots, but for the second and the last but one, which
            // a cubic with no knot there takes from its ends.
            let mut ts = knots[3..knots.len() - 3].to_vec();
            if co.reversed {
                ts.reverse();
            }
            let c2 = super::write::Curve2::Spline {
                degree: 3,
                knots,
                ctrl,
                weights: None,
            };
            for (p, q) in c2.track(&ts).iter().zip(b.coedge_uvs(c, &ts)) {
                assert!(p.dist(q) <= 1e-9 * (1.0 + q.norm()), "{p:?}, walked {q:?}");
            }
        }
    }
    assert!(fitted > 12, "{fitted}");
}

/// A written 2D line, circle or ellipse as a function of its parameter; `None` for any other curve.
fn flat_curve(file: &super::part21::File, id: u64) -> Option<Box<dyn Fn(f64) -> Vec2>> {
    let args = |id: u64, kind: &str| file.get(id).unwrap().part(kind).unwrap().to_vec();
    let pair = |id: u64, kind: &str| {
        let xs = args(id, kind)[1].as_list().unwrap().to_vec();
        assert_eq!(xs.len(), 2);
        Vec2::new(xs[0].as_f64().unwrap(), xs[1].as_f64().unwrap())
    };
    let placed = |id: u64| {
        let a = args(id, "AXIS2_PLACEMENT_2D");
        let x = pair(a[2].as_ref().unwrap(), "DIRECTION");
        assert!((x.norm() - 1.0).abs() < 1e-12);
        (pair(a[1].as_ref().unwrap(), "CARTESIAN_POINT"), x)
    };
    let e = file.get(id).unwrap();
    match e.kind() {
        "LINE" => {
            let a = args(id, "LINE");
            let o = pair(a[1].as_ref().unwrap(), "CARTESIAN_POINT");
            let v = args(a[2].as_ref().unwrap(), "VECTOR");
            let d = pair(v[1].as_ref().unwrap(), "DIRECTION") * v[2].as_f64().unwrap();
            Some(Box::new(move |t| o + d * t))
        }
        "CIRCLE" | "ELLIPSE" => {
            let a = args(id, e.kind());
            let (c, x) = placed(a[1].as_ref().unwrap());
            let r1 = a[2].as_f64().unwrap();
            let r2 = a.get(3).map_or(r1, |p| p.as_f64().unwrap());
            Some(Box::new(move |t| {
                c + x * (r1 * t.cos()) + x.perp() * (r2 * t.sin())
            }))
        }
        _ => None,
    }
}

/// How many pcurves of each kind `text` holds, a spline under a conic that turns against its
/// plane's parameters counted as `against`. Each that is a line or a conic on an elementary
/// surface, under a line or a conic in space, is read back from the text and lifted onto its
/// surface as STEP parameterizes it, where it must lie on the curve in space at equal parameters.
fn written_pcurves(text: &str) -> std::collections::BTreeMap<String, usize> {
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let mut g = super::geometry::Geometry::new(&file);
    let mut kinds = std::collections::BTreeMap::new();
    for (&id, e) in file.ids.iter().zip(&file.entities) {
        if !matches!(e.kind(), "SURFACE_CURVE" | "SEAM_CURVE") {
            continue;
        }
        let a = e.part(e.kind()).unwrap();
        let space = g.curve(id).unwrap();
        for pc in a[2].as_list().unwrap() {
            let pc = file.get(pc.as_ref().unwrap()).unwrap();
            let pc = pc.part("PCURVE").unwrap();
            let surface = g.surface(pc[1].as_ref().unwrap()).unwrap();
            let rep = file.get(pc[2].as_ref().unwrap()).unwrap();
            let rep = rep.part("DEFINITIONAL_REPRESENTATION").unwrap();
            let c2 = rep[1].as_list().unwrap()[0].as_ref().unwrap();
            let against = match (&space, &surface) {
                (Curve::Circle(c), Surface::Plane(p)) => c.frame.z.dot(p.frame.z) < 0.0,
                (Curve::Ellipse(c), Surface::Plane(p)) => c.frame.z.dot(p.frame.z) < 0.0,
                _ => false,
            };
            let kind = match file.get(c2).unwrap().kind() {
                "" => "rational",
                "B_SPLINE_CURVE_WITH_KNOTS" if against => "against",
                k => k,
            };
            *kinds.entry(kind.to_string()).or_insert(0) += 1;
            let lift: Box<dyn Fn(Vec2) -> Vec3> = match &surface {
                Surface::Cone(c) => {
                    let c = c.clone();
                    Box::new(move |uv| {
                        let fr = c.frame;
                        let r = c.radius + uv.y * c.half_angle.tan();
                        fr.origin + (fr.x * uv.x.cos() + fr.y * uv.x.sin()) * r + fr.z * uv.y
                    })
                }
                Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Sphere(_)
                | Surface::Torus(_) => {
                    let s = surface.clone();
                    Box::new(move |uv| s.eval(uv.x, uv.y))
                }
                _ => continue,
            };
            if !matches!(space, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
                continue;
            }
            let Some(flat) = flat_curve(&file, c2) else {
                continue;
            };
            for i in -4..=12 {
                let t = 0.7 * i as f64;
                let d = lift(flat(t)).dist(space.eval(t));
                assert!(
                    d <= crate::tol::LINEAR,
                    "{kind} on {} {d:e}",
                    surface.kind()
                );
            }
        }
    }
    kinds
}

/// `b`'s pcurves by kind as written, after checking that each follows its edge and that the
/// solid reads back.
fn pcurve_kinds(b: &Brep) -> Vec<(String, usize)> {
    assert_pcurves_follow(b);
    round_trip(b);
    written_pcurves(&write(b, "part").unwrap())
        .into_iter()
        .collect()
}

fn kinds(want: &[(&str, usize)]) -> Vec<(String, usize)> {
    want.iter().map(|&(k, n)| (k.to_string(), n)).collect()
}

/// Every pcurve of `b` is written as a line or a circle, but a circle's that turns against its
/// plane's parameters, which has no circle there with the edge's own parameter.
fn lines_and_circles_only(b: &Brep) {
    let got = pcurve_kinds(b);
    let exact = |k: &str| matches!(k, "CIRCLE" | "LINE" | "against");
    assert!(got.iter().all(|(k, _)| exact(k)), "{got:?}");
    assert!(got.iter().any(|(k, _)| k == "LINE"), "{got:?}");
}

fn frustum(pts: [(f64, f64); 4]) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let p = Profile::polygon(&pts, &["a", "b", "c", "d"]);
    revolve(&p, &xz(), Vec3::ZERO, Vec3::Z, TAU, "t").unwrap()
}

#[test]
fn circles_and_rulings_of_swept_solids_are_written_as_exact_pcurves() {
    // Two rims, each a circle on its cap and a line on the side, and the seam, a line twice.
    let rod = extrude(
        &Profile::circle(Vec2::new(1.0, 2.0), 10.0),
        &Frame::WORLD,
        7.0,
        "rod",
    );
    let rims_and_seam = kinds(&[("CIRCLE", 2), ("LINE", 4)]);
    assert_eq!(pcurve_kinds(&rod.unwrap()), rims_and_seam);
    for pts in [
        [(0.0, 0.0), (6.0, 0.0), (3.0, 5.0), (0.0, 5.0)],
        [(0.0, 0.0), (3.0, 0.0), (6.0, 5.0), (0.0, 5.0)],
    ] {
        assert_eq!(pcurve_kinds(&frustum(pts)), rims_and_seam);
    }
}

#[test]
fn circles_and_lines_a_boolean_leaves_on_surfaces_of_revolution_are_exact_pcurves() {
    // Two balls on one axis meet in a circle of latitude of each.
    let mut small = ball(4.0);
    small.transform(&crate::math::Transform::translation(Vec3::new(
        0.0, 0.0, 6.0,
    )));
    lines_and_circles_only(&boolean::union(&ball(5.0), &small).unwrap());
    // A ring halved across its axis, leaving circles of latitude that are circles on the cut too,
    // and one halved through its axis, leaving circles of its tube.
    let ring = Profile::circle(Vec2::new(8.0, 0.0), 4.0);
    let ring = revolve(&ring, &xz(), Vec3::ZERO, Vec3::Z, TAU, "ring").unwrap();
    let (above, _) = boolean::split(&ring, Vec3::new(0.0, 0.0, 0.5), Vec3::Z).unwrap();
    lines_and_circles_only(&above);
    let (half, _) = boolean::split(&ring, Vec3::ZERO, Vec3::Y).unwrap();
    lines_and_circles_only(&half);
    // A block bored through, the bore's rims circles on the block's faces.
    let bore = extrude(
        &Profile::circle(Vec2::new(1.0, 0.5), 3.0),
        &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        6.0,
        "bore",
    )
    .unwrap();
    let plate = block("b", [-5.0, -5.0, 0.0], [5.0, 5.0, 4.0]);
    lines_and_circles_only(&boolean::difference(&plate, &bore).unwrap());
    // A cone and a rod, each cut square across its axis and along it.
    let rod = extrude(&Profile::circle(Vec2::ZERO, 4.0), &Frame::WORLD, 5.0, "rod").unwrap();
    for b in [
        &frustum([(0.0, 0.0), (6.0, 0.0), (3.0, 5.0), (0.0, 5.0)]),
        &rod,
    ] {
        let (_, below) = boolean::split(b, Vec3::new(0.0, 0.0, 2.0), Vec3::Z).unwrap();
        lines_and_circles_only(&below);
        let (_, side) = boolean::split(b, Vec3::ZERO, Vec3::new(0.6, 0.8, 0.0)).unwrap();
        lines_and_circles_only(&side);
    }
}

/// The rate [`super::write::steady_rate`] reads for `curve` on `s` from its point at `t = 0.3`, to
/// which the surface's own projection gives the parameters.
fn rate_on(s: &Surface, curve: &Curve) -> Option<Vec2> {
    let uv = s.project(curve.eval(0.3));
    super::write::steady_rate(s, curve, (0.3, uv), 0.9)
}

// Each curve refused lies close to a parameter line of its surface but strays from it by more
// than the 0.45 of the tolerance a pcurve keeps to, by its tilt across its size or by its centre.
#[test]
fn a_curve_close_to_a_parameter_line_but_not_one_is_not_written_as_a_line() {
    let (lin, ang) = (crate::tol::LINEAR, crate::tol::ANGULAR);
    let circle = |origin: Vec3, z: Vec3, radius: f64| {
        let frame = Frame::from_axis(origin, z.unit().unwrap()).unwrap();
        Curve::Circle(Circle { frame, radius })
    };
    let line = |origin: Vec3, dir: Vec3| {
        Curve::Line(Line {
            origin,
            dir: dir.unit().unwrap(),
        })
    };
    let up = Vec3::new(0.0, 0.0, 2.0);
    // In radians: 5e-7 mm across a radius of 5 mm, and 6e-8 mm along the 0.6 mm of a line read.
    let lean = 1e-7;
    let tilt = Vec3::new(lean, 0.0, 1.0);
    let aside = Vec3::new(4.0 * lin, 0.0, 2.0);

    let rod = Surface::Cylinder(crate::geom::Cylinder {
        frame: Frame::WORLD,
        radius: 5.0,
    });
    let along = Some(Vec2::new(1.0, 0.0));
    assert_eq!(rate_on(&rod, &circle(up, Vec3::Z, 5.0)), along);
    assert_eq!(rate_on(&rod, &circle(up, -Vec3::Z, 5.0)), along.map(|d| -d));
    assert_eq!(rate_on(&rod, &circle(up, tilt, 5.0)), None);
    // A tilt of the angular tolerance strays 5e-10 mm across this radius and 1e-6 mm across 10 m.
    let slight = Vec3::new(ang, 0.0, 1.0);
    assert_eq!(rate_on(&rod, &circle(up, slight, 5.0)), along);
    let mast = Surface::Cylinder(crate::geom::Cylinder {
        frame: Frame::WORLD,
        radius: 1e4,
    });
    assert_eq!(rate_on(&mast, &circle(up, Vec3::Z, 1e4)), along);
    assert_eq!(rate_on(&mast, &circle(up, slight, 1e4)), None);
    assert_eq!(rate_on(&rod, &circle(aside, Vec3::Z, 5.0)), None);
    let foot = Vec3::new(5.0, 0.0, 0.0);
    assert_eq!(
        rate_on(&rod, &line(foot, Vec3::Z)),
        Some(Vec2::new(0.0, 1.0))
    );
    assert_eq!(
        rate_on(&rod, &line(foot, -Vec3::Z)),
        Some(Vec2::new(0.0, -1.0))
    );
    assert_eq!(rate_on(&rod, &line(foot, Vec3::new(0.0, lean, 1.0))), None);

    let cone = Surface::Cone(Cone {
        frame: Frame::WORLD,
        radius: 5.0,
        half_angle: 0.5,
    });
    let slant = Vec3::new(0.5f64.sin(), 0.0, 0.5f64.cos());
    let rim = 5.0 + 2.0 * 0.5f64.tan();
    assert_eq!(rate_on(&cone, &circle(up, Vec3::Z, rim)), along);
    assert_eq!(rate_on(&cone, &circle(up, tilt, rim)), None);
    assert_eq!(
        rate_on(&cone, &line(foot, slant)),
        Some(Vec2::new(0.0, 1.0))
    );
    let off_slant = slant + Vec3::new(0.0, lean, 0.0);
    assert_eq!(rate_on(&cone, &line(foot, off_slant)), None);

    let globe = Surface::Sphere(crate::geom::Sphere {
        frame: Frame::WORLD,
        radius: 5.0,
    });
    assert_eq!(rate_on(&globe, &circle(up, Vec3::Z, 21f64.sqrt())), along);
    assert_eq!(rate_on(&globe, &circle(up, tilt, 21f64.sqrt())), None);
    assert_eq!(rate_on(&globe, &circle(aside, Vec3::Z, 21f64.sqrt())), None);
    let meridian = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let great = |frame: Frame| Curve::Circle(Circle { frame, radius: 5.0 });
    assert_eq!(rate_on(&globe, &great(meridian)), Some(Vec2::new(0.0, 1.0)));
    let leaning = Frame::from_axis(Vec3::ZERO, Vec3::new(0.0, -1.0, lean).unit().unwrap());
    assert_eq!(rate_on(&globe, &great(leaning.unwrap())), None);
    // The meridian itself, on an edge that runs on over the pole.
    let uv = globe.project(great(meridian).eval(0.3));
    let over = super::write::steady_rate(&globe, &great(meridian), (0.3, uv), 2.0);
    assert_eq!(over, None);

    let ring = Surface::Torus(crate::geom::Torus {
        frame: Frame::WORLD,
        major: 8.0,
        minor: 3.0,
    });
    assert_eq!(
        rate_on(&ring, &circle(up, Vec3::Z, 8.0 + 5f64.sqrt())),
        along
    );
    assert_eq!(rate_on(&ring, &circle(up, tilt, 8.0 + 5f64.sqrt())), None);
    let tube = |origin: Vec3, z: Vec3| {
        let frame = Frame::new(origin, z.unit().unwrap(), Vec3::X).unwrap();
        Curve::Circle(Circle { frame, radius: 3.0 })
    };
    let hub = Vec3::new(8.0, 0.0, 0.0);
    assert_eq!(
        rate_on(&ring, &tube(hub, -Vec3::Y)),
        Some(Vec2::new(0.0, 1.0))
    );
    assert_eq!(rate_on(&ring, &tube(hub, Vec3::new(lean, -1.0, 0.0))), None);
    assert_eq!(
        rate_on(&ring, &tube(hub + Vec3::X * (4.0 * lin), -Vec3::Y)),
        None
    );

    // Two balls whose centres lie two tolerances off one axis meet in a circle that strays from a
    // latitude of each by about that much.
    let mut small = ball(4.0);
    small.transform(&crate::math::Transform::translation(Vec3::new(
        2e-7, 0.0, 6.0,
    )));
    let got = pcurve_kinds(&boolean::union(&ball(5.0), &small).unwrap());
    assert_eq!(got, kinds(&[("B_SPLINE_CURVE_WITH_KNOTS", 2), ("LINE", 4)]));
}

#[test]
fn an_ellipse_on_a_plane_is_written_as_an_ellipse_pcurve() {
    let rod = extrude(&Profile::circle(Vec2::ZERO, 4.0), &Frame::WORLD, 9.0, "rod").unwrap();
    let up = Vec3::new(0.3, 0.1, 1.0).unit().unwrap();
    let (_, below) = boolean::split(&rod, Vec3::new(0.0, 0.0, 5.0), up).unwrap();
    let got = pcurve_kinds(&below);
    assert!(got.contains(&("ELLIPSE".to_string(), 1)), "{got:?}");
}

// Fitted pcurves on a ball and on a rod, each crossed obliquely by another rod: read at three
// points a span, the surface over them strayed 5.33e-8 and 5.35e-8 mm from their edges between
// those points, past the half tolerance the writer promises.
#[test]
fn fitted_pcurves_stay_within_half_the_tolerance_between_their_checks() {
    let rod = |base: [f64; 3], axis: [f64; 3], r: f64| {
        let f = Frame::from_axis(Vec3::from_array(base), Vec3::from_array(axis)).unwrap();
        extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &f, 40.0, "r").unwrap()
    };
    let shapes = [
        boolean::difference(&ball(6.0), &rod([1.0, -20.0, -15.0], [0.1, 1.0, 0.8], 2.5)),
        boolean::union(
            &rod([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], 4.0),
            &rod([-20.0, 0.5, 0.0], [1.0, 0.0, 0.3], 3.0),
        ),
    ];
    for b in shapes.iter().map(|b| b.as_ref().unwrap()) {
        for c in b.coedge_ids() {
            let edge = b.edge(b.coedge(c).edge);
            let Some(curve) = &edge.curve else { continue };
            let s = &b.face(b.coedge_face(c)).surface;
            let c2 = super::write::pcurve(b, c).unwrap();
            let (t0, t1) = edge.range;
            for i in 0..=1000 {
                let t = t0 + (t1 - t0) * i as f64 / 1000.0;
                let d = on_step_surface(s, &c2, t).dist(curve.eval(t));
                assert!(d <= 0.5 * crate::tol::LINEAR, "{} {d:e}", s.kind());
            }
        }
    }
}

/// Two 2 mm blocks overlapping by 1 mm each way, written as two solids, then made one solid whose
/// one shell holds both blocks' faces: it passes through itself where their faces cross, the
/// faces reaching 1 mm either side of each other.
fn blocks_in_one_shell() -> String {
    let mut b = block("a", [0.0, 0.0, 0.0], [2.0, 2.0, 2.0]);
    b.append(&block("b", [1.0, 1.0, 1.0], [3.0, 3.0, 3.0]));
    let text = write(&b, "board").unwrap();
    let shells: Vec<&str> = text
        .lines()
        .filter(|l| l.contains("=CLOSED_SHELL("))
        .collect();
    assert_eq!(shells.len(), 2);
    let id = |l: &str| l[..l.find('=').unwrap()].to_string();
    let faces = |l: &str| l[l.find("(#").unwrap() + 1..l.rfind("))").unwrap()].to_string();
    let merged = shells[0].replace(
        &faces(shells[0]),
        &format!("{},{}", faces(shells[0]), faces(shells[1])),
    );
    let second = text
        .lines()
        .find(|l| l.contains(&format!("MANIFOLD_SOLID_BREP('',{})", id(shells[1]))))
        .unwrap();
    let one: String = text
        .lines()
        .filter(|&l| l != shells[1] && l != second)
        .map(|l| {
            let l = if l == shells[0] {
                merged.clone()
            } else {
                l.to_string()
            };
            l.replace(&format!(",{}", id(second)), "") + "\n"
        })
        .collect();
    one
}

#[test]
fn a_solid_passing_through_itself_is_kept_with_where_and_how_deep() {
    let imp = read(blocks_in_one_shell().as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert_eq!(imp.brep.solid_ids().count(), 1);
    assert!(check::check_structure(&imp.brep).is_empty());
    assert!(!check::check(&imp.brep).is_empty());
    assert!(!imp.crossed.is_empty());
    let deepest = imp.crossed.iter().map(|x| x.depth).fold(0.0, f64::max);
    assert!((deepest - 1.0).abs() < 1e-9, "{deepest}");
    for x in &imp.crossed {
        assert_eq!((x.index, x.step_id), (0, imp.crossed[0].step_id));
        // Every crossing lies on the overlap's box.
        assert!(
            (0..3).all(|k| x.at[k] >= 1.0 - 1e-9 && x.at[k] <= 2.0 + 1e-9),
            "{:?}",
            x.at
        );
    }
}

#[test]
fn a_tessellated_solid_reads_as_the_polyhedron_of_its_triangles() {
    // The corner of the unit cube cut off by x + y + z = 1, its four triangles counter-clockwise
    // seen from outside: volume 1/6.
    let text = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=COORDINATES_LIST('',4,((0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(0.,0.,1.)));
#2=TRIANGULATED_FACE('',#1,0,(),$,(),((1,3,2),(1,2,4),(1,4,3),(2,3,4)));
#3=TESSELLATED_SOLID('',(#2),$);
ENDSEC;
END-ISO-10303-21;
";
    let imp = read(text.as_bytes(), "t").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    assert!((measure::volume(&imp.brep) - 1.0 / 6.0).abs() < 1e-12);
    assert_eq!(imp.brep.face_count(), 4);
    assert_eq!(imp.face_sources, [0; 4]);
    assert_eq!(imp.edge_sources, vec![Vec::new(); 6]);
    assert_eq!(imp.vertex_sources, vec![Vec::new(); 4]);
}

#[test]
fn a_tessellated_solid_of_triangle_strips_and_fans_reads_as_its_triangles() {
    // The unit cube, corners 1 to 8: the bottom, top, front and back as strips, the back's with a
    // triangle of no area at its end, as strips are joined; the left and right as fans. Each quad
    // a, b, c, d counter-clockwise from outside is the strip b, c, a, d and the fan a, b, c, d.
    let text = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('t','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=COORDINATES_LIST('',8,((0.,0.,0.),(1.,0.,0.),(1.,1.,0.),(0.,1.,0.),(0.,0.,1.),(1.,0.,1.),\
(1.,1.,1.),(0.,1.,1.)));
#2=COMPLEX_TRIANGULATED_FACE('',#1,0,(),$,(),((4,3,1,2),(6,7,5,8),(2,6,1,5),(4,8,3,7,7)),());
#3=COMPLEX_TRIANGULATED_FACE('',#1,0,(),$,(),(),((1,5,8,4),(2,3,7,6)));
#4=TESSELLATED_SOLID('',(#2,#3),$);
ENDSEC;
END-ISO-10303-21;
";
    let imp = read(text.as_bytes(), "t").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    assert!((measure::volume(&imp.brep) - 1.0).abs() < 1e-12);
}

/// The triangles as loose plane faces, each its own open shell with its own vertices and edges.
fn loose_faces(tris: &[[[f64; 3]; 3]]) -> String {
    let mut lines: Vec<String> = Vec::new();
    let mut add = |s: String| {
        lines.push(s);
        lines.len()
    };
    let num = |x: f64| format!("{x:.17E}");
    let pt = |p: [f64; 3]| format!("({},{},{})", num(p[0]), num(p[1]), num(p[2]));
    for t in tris {
        let vs: Vec<usize> = t
            .iter()
            .map(|&p| {
                let c = add(format!("CARTESIAN_POINT('',{})", pt(p)));
                add(format!("VERTEX_POINT('',#{c})"))
            })
            .collect();
        let mut oes = Vec::new();
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let l = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            let c = add(format!("CARTESIAN_POINT('',{})", pt(a)));
            let dir = add(format!("DIRECTION('',{})", pt(d.map(|x| x / l))));
            let vec = add(format!("VECTOR('',#{dir},1.)"));
            let line = add(format!("LINE('',#{c},#{vec})"));
            let e = add(format!(
                "EDGE_CURVE('',#{},#{},#{line},.T.)",
                vs[k],
                vs[(k + 1) % 3]
            ));
            oes.push(add(format!("ORIENTED_EDGE('',*,*,#{e},.T.)")));
        }
        let lp = add(format!(
            "EDGE_LOOP('',({}))",
            oes.iter()
                .map(|o| format!("#{o}"))
                .collect::<Vec<_>>()
                .join(",")
        ));
        let bound = add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
        let (a, b, c) = (t[0], t[1], t[2]);
        let (u, v) = (
            [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
            [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        );
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let nl = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let ul = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let o = add(format!("CARTESIAN_POINT('',{})", pt(a)));
        let z = add(format!("DIRECTION('',{})", pt(n.map(|x| x / nl))));
        let x = add(format!("DIRECTION('',{})", pt(u.map(|x| x / ul))));
        let ax = add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"));
        let plane = add(format!("PLANE('',#{ax})"));
        let face = add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"));
        add(format!("OPEN_SHELL('',(#{face}))"));
    }
    let mut out = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('t','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
    );
    for (i, l) in lines.iter().enumerate() {
        out.push_str(&format!("#{}={l};\n", i + 1));
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    out
}

#[test]
fn loose_faces_a_hair_apart_and_some_inside_out_sew_into_their_solid() {
    // The tetrahedron on the unit cube's corner, each face shifted up to 5e-5 along its normal
    // and two of them written inside out: sewn within 1e-3, it is the tetrahedron, volume 1/6 to
    // what the shifts move it.
    let (o, x, y, z) = ([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let shift = |t: [[f64; 3]; 3], d: f64| {
        let (u, v) = (
            [t[1][0] - t[0][0], t[1][1] - t[0][1], t[1][2] - t[0][2]],
            [t[2][0] - t[0][0], t[2][1] - t[0][1], t[2][2] - t[0][2]],
        );
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        t.map(|p| [0, 1, 2].map(|k| p[k] + d * n[k] / l))
    };
    let tris = [
        shift([o, y, x], 3e-5),
        [x, o, z],
        shift([o, z, y], -5e-5),
        [x, z, y],
    ];
    let text = loose_faces(&tris);
    let b = super::sew(text.as_bytes(), 1e-3).unwrap();
    assert!(check::check(&b).is_empty());
    assert_eq!(b.face_count(), 4);
    assert!((measure::volume(&b) - 1.0 / 6.0).abs() < 1e-4);
}

/// A cylinder of radius 2 and height 3 whose side is a rational spline surface, straight along its
/// axis and an exact circle round it, so periodic round it: its side is bounded by the two circles
/// alone, a band with no seam, between two plane ends. `top_first` lists the top circle's bound
/// first, so that the seam's first end comes last along the surface's iso line.
fn spline_band_cylinder(top_first: bool) -> String {
    let (r, h, w) = (2.0, 3.0, std::f64::consts::FRAC_1_SQRT_2);
    let round = [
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
    let mut out = String::new();
    let mut ids = [Vec::new(), Vec::new()];
    for (row, z) in [0.0, h].iter().enumerate() {
        for (k, (x, y)) in round.iter().enumerate() {
            let id = 100 + 10 * row + k;
            out += &format!("#{id}=CARTESIAN_POINT('',({},{},{z:?}));\n", x * r, y * r);
            ids[row].push(format!("#{id}"));
        }
    }
    let weights: Vec<String> = (0..9)
        .map(|k| {
            if k % 2 == 0 {
                "1.".into()
            } else {
                format!("{w:?}")
            }
        })
        .collect();
    let row = |i: usize| format!("({})", ids[i].join(","));
    let wrow = format!("({})", weights.join(","));
    out += &format!(
        "#1=(BOUNDED_SURFACE() B_SPLINE_SURFACE(1,2,({},{}),.UNSPECIFIED.,.F.,.T.,.F.) \
         B_SPLINE_SURFACE_WITH_KNOTS((2,2),(3,2,2,2,3),(0.,1.),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.) \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({wrow},{wrow})) \
         REPRESENTATION_ITEM('') SURFACE());\n",
        row(0),
        row(1)
    );
    let bounds = if top_first { "#25,#24" } else { "#24,#25" };
    out += &format!(
        "#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=CARTESIAN_POINT('',(0.,0.,0.));
#5=CARTESIAN_POINT('',(0.,0.,{h:?}));
#6=AXIS2_PLACEMENT_3D('',#4,#2,#3);
#7=AXIS2_PLACEMENT_3D('',#5,#2,#3);
#8=CIRCLE('',#6,{r:?});
#9=CIRCLE('',#7,{r:?});
#10=CARTESIAN_POINT('',({r:?},0.,0.));
#11=CARTESIAN_POINT('',({r:?},0.,{h:?}));
#12=VERTEX_POINT('',#10);
#13=VERTEX_POINT('',#11);
#14=EDGE_CURVE('',#12,#12,#8,.T.);
#15=EDGE_CURVE('',#13,#13,#9,.T.);
#20=ORIENTED_EDGE('',*,*,#14,.T.);
#21=EDGE_LOOP('',(#20));
#22=ORIENTED_EDGE('',*,*,#15,.F.);
#23=EDGE_LOOP('',(#22));
#24=FACE_BOUND('',#21,.T.);
#25=FACE_BOUND('',#23,.T.);
#26=ADVANCED_FACE('',({bounds}),#1,.F.);
#30=ORIENTED_EDGE('',*,*,#14,.F.);
#31=EDGE_LOOP('',(#30));
#32=FACE_OUTER_BOUND('',#31,.T.);
#33=PLANE('',#6);
#34=ADVANCED_FACE('',(#32),#33,.F.);
#40=ORIENTED_EDGE('',*,*,#15,.T.);
#41=EDGE_LOOP('',(#40));
#42=FACE_OUTER_BOUND('',#41,.T.);
#43=PLANE('',#7);
#44=ADVANCED_FACE('',(#42),#43,.T.);
#50=CLOSED_SHELL('',(#26,#34,#44));
#51=MANIFOLD_SOLID_BREP('',#50);
"
    );
    format!("ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n{out}ENDSEC;\nEND-ISO-10303-21;\n")
}

#[test]
fn a_band_of_a_spline_surface_closed_round_one_parameter_is_read() {
    // The side's two circles each go once round the surface's period, opposite ways; the reader
    // joins them with a seam along the surface, as it does for a cylinder of its own.
    for top_first in [false, true] {
        let imp = read(spline_band_cylinder(top_first).as_bytes(), "band").unwrap();
        assert!(imp.rejected.is_empty(), "{top_first}: {:?}", imp.rejected);
        // The file is exact: it reads with nothing healed and no tolerance widened.
        assert!(
            imp.healed.is_empty() && imp.tolerant.is_empty(),
            "{top_first}: healed {:?}, tolerant {:?}",
            imp.healed,
            imp.tolerant
        );
        let b = imp.brep;
        assert_eq!(b.solid_ids().count(), 1);
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let want = PI * 4.0 * 3.0;
        assert!((measure::volume(&b) - want).abs() < 1e-6 * want);
    }
}

const STRICT: ReadOptions = ReadOptions { strict: true };

#[test]
fn options_are_set_one_by_name() {
    assert_eq!(ReadOptions::default().strict(true), STRICT);
    assert_eq!(
        ReadOptions::default().strict(true).strict(false),
        ReadOptions::default()
    );
    assert!(WriteOptions::default().pcurves);
    assert!(!WriteOptions::default().pcurves(false).pcurves);
}

/// What a strict read of `text` rejects: its one solid, with the reason.
fn strictly_rejected(text: &str) -> String {
    let imp = read_with(text.as_bytes(), "imp", &STRICT).unwrap();
    assert_eq!(imp.brep.solid_ids().count(), 0);
    assert_eq!(imp.rejected.len(), 1, "{:?}", imp.rejected);
    imp.rejected[0].clone()
}

#[test]
fn a_strict_read_keeps_a_file_that_agrees_with_itself_as_it_is() {
    // Another system's block, its geometry meeting exactly: read strictly, it is the plain read's
    // solid, unmoved and with nothing to report.
    let b = block("b", [0.0; 3], [10.0, 6.0, 3.0]);
    let text = write(&b, "b").unwrap().replace("'springrep'", "'other'");
    let imp = read_with(text.as_bytes(), "imp", &STRICT).unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(imp.healed.is_empty() && imp.tolerant.is_empty() && imp.crossed.is_empty());
    assert!(check::check(&imp.brep).is_empty());
    assert!((measure::volume(&imp.brep) - 180.0).abs() < 1e-9);
    let part = read_part_with(text.as_bytes(), "imp", &STRICT).unwrap();
    assert!((measure::volume(&part) - 180.0).abs() < 1e-9);
}

#[test]
fn a_strict_read_rejects_what_the_plain_read_heals() {
    // A vertex 3.7e-5 mm off its corner, and rounds grown 3e-5 mm off the sides they are tangent
    // to: the plain read moves both back.
    let blk = block("b", [0.0; 3], [10.0, 4.0, 3.0]);
    let off = with_vertex_moved(&blk, Vec3::new(2e-5, -1e-5, 3e-5));
    assert_eq!(read(off.as_bytes(), "imp").unwrap().healed.len(), 1);
    let why = strictly_rejected(&off);
    assert!(
        why.contains("ends") && why.contains("from vertex #"),
        "{why}"
    );
    let grown = with_rounds_grown(&rounded_block(), 3e-5);
    assert_eq!(read(grown.as_bytes(), "imp").unwrap().healed.len(), 1);
    let why = strictly_rejected(&grown);
    assert!(why.contains("strict read moves nothing"), "{why}");
}

#[test]
fn a_strict_read_rejects_what_the_plain_read_keeps_with_tolerances_or_moves_between_faces() {
    // Rounds held 0.2 mm off their sides in a file that states 0.4 mm, which the plain read keeps
    // with local tolerances, and the bent edge, which it straightens between its faces.
    let held = with_uncertainty(&with_rounds_grown(&rounded_block(), 0.2), 0.4);
    assert_eq!(read(held.as_bytes(), "imp").unwrap().tolerant.len(), 1);
    let why = strictly_rejected(&held);
    assert!(why.contains("off face #"), "{why}");
    let bent = with_uncertainty(
        &with_edge_bent(&block("b", [0.0; 3], [10.0, 6.0, 3.0]), 0.1),
        0.05,
    );
    let why = strictly_rejected(&bent);
    assert!(why.contains("off face #"), "{why}");
}

#[test]
fn a_strict_read_rejects_what_the_plain_read_heals_loosely() {
    // A 1 mm cube with a corner 0.35 mm off: past what healing may move, so the plain read heals
    // it loosely or rejects it; the strict read rejects it whatever the plain one does.
    let cube = block("b", [0.0; 3], [1.0, 1.0, 1.0]);
    let text = with_vertex_moved(&cube, Vec3::new(0.35, 0.0, 0.0));
    let why = strictly_rejected(&text);
    assert!(why.contains("strict read moves nothing"), "{why}");
}

#[test]
fn a_strict_read_rejects_a_solid_passing_through_itself_and_keeps_one_touching_itself() {
    let why = strictly_rejected(&blocks_in_one_shell());
    assert!(why.contains("passes through itself in"), "{why}");
    // A block bored so the bore touches its top along a line: written as one solid touching
    // itself, read back with the contact joined. It moves nothing, so a strict read keeps it.
    let a = block("a", [0.0, 0.0, 0.0], [12.0, 10.0, 8.0]);
    let frame = Frame::new(Vec3::new(-1.0, 5.0, 5.0), Vec3::X, Vec3::Y).unwrap();
    let bore = extrude(&Profile::circle(Vec2::ZERO, 6.0), &frame, 14.0, "c").unwrap();
    let d = boolean::difference(&a, &bore).unwrap();
    let text = write(&d, "part").unwrap();
    let imp = read_with(text.as_bytes(), "imp", &STRICT).unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(imp.crossed.iter().all(|x| x.depth <= crate::tol::LINEAR));
    let (v0, v1) = (measure::volume(&d), measure::volume(&imp.brep));
    assert!((v1 - v0).abs() <= 1e-9 * v0, "{v1} vs {v0}");
}

#[test]
fn a_face_of_thousands_of_edges_reads_back_on_a_small_stack() {
    // A prism on a 2000-gon of radius 10, 3 tall: each end face's loop has 2000 edges. Read back
    // on a thread with a quarter of a mebibyte of stack, a quarter of what a WebAssembly program
    // has, or on wasm32-wasip1, which cannot spawn a thread, on that program's own stack: tracing a
    // loop's parameter-plane samples must not take a call per edge.
    let n = 2000;
    let pts: Vec<Vec2> = (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            Vec2::new(10.0 * a.cos(), 10.0 * a.sin())
        })
        .collect();
    let p = Profile::polygon(&pts, &["side"]);
    let b = extrude(&p, &Frame::WORLD, 3.0, "gon").unwrap();
    let text = write(&b, "gon").unwrap().replace("'springrep'", "'other'");
    #[cfg(target_os = "wasi")]
    let read_back = read(text.as_bytes(), "imp").unwrap();
    #[cfg(not(target_os = "wasi"))]
    let read_back = std::thread::Builder::new()
        .stack_size(256 * 1024)
        .spawn(move || read(text.as_bytes(), "imp").unwrap())
        .unwrap()
        .join()
        .unwrap();
    assert!(read_back.rejected.is_empty(), "{:?}", read_back.rejected);
    // The polygon's area, n/2 · r² · sin(2π/n), times the height.
    let want = 0.5 * n as f64 * 100.0 * (TAU / n as f64).sin() * 3.0;
    let got = measure::volume(&read_back.brep);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
}

/// The piece a plane cuts from the cone of base radius 2 at z = 0 and apex at z = 2, as three
/// faces: the base, the cut, and the cone between them. `#30` is the cut's plane, `#33` its curve
/// across the cone from `#11` to `#13`, the two ends of the chord x = `x` of the base circle, and
/// `arc` the ends and sense of the base circle's edge. `uses` are the senses of the arc and the
/// chord round the base, of the chord and the curve round the cut, and of the arc and the curve
/// round the cone, whose seam is at `seam` along x.
fn cone_cut(x: f64, cut: &str, arc: &str, seam: f64, uses: [&str; 6]) -> String {
    let y = (4.0 - x * x).sqrt();
    let [ba, bl, cl, ch, ka, kh] = uses;
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=DIRECTION('',(0.,0.,-1.));
#6=DIRECTION('',({seam:?},0.,0.));
#7=AXIS2_PLACEMENT_3D('',#1,#5,#6);
#8=DIRECTION('',(0.,1.,0.));
#10=CARTESIAN_POINT('',({x:?},{:?},0.));
#11=VERTEX_POINT('',#10);
#12=CARTESIAN_POINT('',({x:?},{y:?},0.));
#13=VERTEX_POINT('',#12);
#20=CIRCLE('',#4,2.);
#21=EDGE_CURVE('',{arc},#20,.T.);
#22=VECTOR('',#8,1.);
#23=LINE('',#10,#22);
#24=EDGE_CURVE('',#11,#13,#23,.T.);
{cut}
#34=EDGE_CURVE('',#11,#13,#33,.T.);
#40=PLANE('',#7);
#41=CONICAL_SURFACE('',#7,2.,{:?});
#50=ORIENTED_EDGE('',*,*,#21,{ba});
#51=ORIENTED_EDGE('',*,*,#24,{bl});
#52=EDGE_LOOP('',(#50,#51));
#53=FACE_OUTER_BOUND('',#52,.T.);
#54=ADVANCED_FACE('',(#53),#40,.T.);
#60=ORIENTED_EDGE('',*,*,#24,{cl});
#61=ORIENTED_EDGE('',*,*,#34,{ch});
#62=EDGE_LOOP('',(#60,#61));
#63=FACE_OUTER_BOUND('',#62,.T.);
#64=ADVANCED_FACE('',(#63),#30,.T.);
#70=ORIENTED_EDGE('',*,*,#21,{ka});
#71=ORIENTED_EDGE('',*,*,#34,{kh});
#72=EDGE_LOOP('',(#70,#71));
#73=FACE_OUTER_BOUND('',#72,.T.);
#74=ADVANCED_FACE('',(#73),#41,.T.);
#80=CLOSED_SHELL('',(#54,#64,#74));
#81=MANIFOLD_SOLID_BREP('',#80);",
        -y,
        PI / 4.0,
    ))
}

/// Reads `text` as one sound solid whose volume and area are `volume` and `area`, and reads it
/// again from what the writer makes of it.
fn assert_reads_as(text: &str, volume: f64, area: f64, what: &str) {
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{what}: {:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty(), "{what}");
    let (a, v) = measure::area_and_volume(&imp.brep);
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "{what}: {v} vs {volume}"
    );
    assert!((a - area).abs() < 1e-9 * area, "{what}: {a} vs {area}");
    let back = read(write(&imp.brep, "p").unwrap().as_bytes(), "back").unwrap();
    assert!(check::check(&back.brep).is_empty(), "{what}");
    let v = measure::volume(&back.brep);
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "{what}: {v} vs {volume}"
    );
}

#[test]
fn a_hyperbola_edge_is_read_as_its_exact_arc() {
    // The plane x = d cuts the cone r = 2 − z in the hyperbola (2 − z)² − y² = d², and the piece
    // beyond it stands on the base's segment of half angle t = acos(d/2). In polar coordinates the
    // column over (r, θ) is 2 − r high from r = d·sec θ to 2, so the volume is
    // ∫(4/3 − d²sec²θ + d³sec³θ/3)dθ over ±t. The cone's face is √2 times the segment under it,
    // and the cut is ∫z dy = ∫(2 − d·cosh u)·d·cosh u du over ±acosh(2/d).
    // At d = 0.1 the arc spans 7.4 in u and is read in four pieces; at d = 1, in two.
    for d in [1.0_f64, 0.1] {
        let t = (d / 2.0).acos();
        let (sec, tan) = (1.0 / t.cos(), t.tan());
        let volume =
            8.0 / 3.0 * t - 2.0 * d * d * tan + d.powi(3) / 3.0 * (sec * tan + (sec + tan).ln());
        let segment = 2.0 * (2.0 * t - (2.0 * t).sin());
        let u = (2.0 / d).acosh();
        let cut = 4.0 * d * u.sinh() - d * d * (u + (2.0 * u).sinh() / 2.0);
        let area = segment * (1.0 + 2.0_f64.sqrt()) + cut;
        let text = cone_cut(
            d,
            &format!(
                "#25=CARTESIAN_POINT('',({d:?},0.,0.));
#26=DIRECTION('',(-1.,0.,0.));
#27=AXIS2_PLACEMENT_3D('',#25,#26,#8);
#30=PLANE('',#27);
#31=CARTESIAN_POINT('',({d:?},0.,2.));
#32=AXIS2_PLACEMENT_3D('',#31,#3,#5);
#33=HYPERBOLA('',#32,{d:?},{d:?});"
            ),
            "#11,#13",
            -1.0,
            [".F.", ".T.", ".F.", ".T.", ".T.", ".F."],
        );
        assert_reads_as(&text, volume, area, &format!("hyperbola at {d}"));
    }
    // At d = 1 the volume is 8π/9 − 4√3/3 + ln(2 + √3)/3.
    let want = 8.0 * PI / 9.0 - 4.0 * 3.0_f64.sqrt() / 3.0 + (2.0 + 3.0_f64.sqrt()).ln() / 3.0;
    let t = 0.5_f64.acos();
    let got =
        8.0 / 3.0 * t - 2.0 * t.tan() + (t.tan() / t.cos() + (1.0 / t.cos() + t.tan()).ln()) / 3.0;
    assert!((got - want).abs() < 1e-14, "{got} vs {want}");
}

#[test]
fn a_parabola_edge_is_read_as_its_exact_arc() {
    // The plane x + z = 1 is parallel to the cone's side at y = 0 and cuts it in the parabola
    // y² = 1 + 2x, whose focus is on the axis: in polar coordinates r = 1/(1 − cos θ). The piece
    // on the apex's side has volume 8π/9 (the columns are 4/3 − sec²θ/6 for |θ| < π/3 and
    // 1/(6(1 − cos θ)²) beyond, whose integrals are 8π/9 − √3/3 and √3/3), so the piece read here,
    // the rest of the cone's 8π/3, has 16π/9.
    // Its base is the disc less the segment beyond x = 1, 8π/3 + √3. Its cone face stands over
    // the disc less the parabola's inside, 8π/3 − √3, and is √2 times that. Its cut is the
    // parabola's segment of chord 2√3 and height 3/√2: by Archimedes two thirds of their product.
    let r3 = 3.0_f64.sqrt();
    let r2 = 2.0_f64.sqrt();
    let volume = 16.0 * PI / 9.0;
    let area = 8.0 * PI / 3.0 + r3 + r2 * (8.0 * PI / 3.0 - r3) + 2.0 * 6.0_f64.sqrt();
    let h = r2 / 2.0;
    let text = cone_cut(
        1.0,
        &format!(
            "#25=CARTESIAN_POINT('',(1.,0.,0.));
#26=DIRECTION('',({h:?},0.,{h:?}));
#27=AXIS2_PLACEMENT_3D('',#25,#26,#8);
#30=PLANE('',#27);
#31=CARTESIAN_POINT('',(-0.5,0.,1.5));
#28=DIRECTION('',({h:?},0.,{:?}));
#32=AXIS2_PLACEMENT_3D('',#31,#26,#28);
#33=PARABOLA('',#32,{:?});",
            -h,
            r2 / 4.0,
        ),
        "#13,#11",
        1.0,
        [".F.", ".F.", ".T.", ".F.", ".T.", ".T."],
    );
    assert_reads_as(&text, volume, area, "parabola");
}

/// A prism `h` high standing on the region between the conic `conic`, placed at `(3, −2, 1)` with
/// its axis along x, and the chord across it at local `x = xe` from `y = −ye` to `ye`. Its curved
/// side is the conic, unbounded as the file names it, swept up z.
fn conic_prism(conic: &str, xe: f64, ye: f64, h: f64) -> String {
    let p = |x: f64, y: f64, z: f64| format!("({:?},{:?},{:?})", 3.0 + x, -2.0 + y, 1.0 + z);
    step_file(&format!(
        "#1=DIRECTION('',(0.,0.,1.));
#2=DIRECTION('',(1.,0.,0.));
#3=DIRECTION('',(0.,0.,-1.));
#4=DIRECTION('',(0.,1.,0.));
#5=DIRECTION('',(0.,-1.,0.));
#10=CARTESIAN_POINT('',{p1});
#11=CARTESIAN_POINT('',{p2});
#12=CARTESIAN_POINT('',{p3});
#13=CARTESIAN_POINT('',{p4});
#14=VERTEX_POINT('',#10);
#15=VERTEX_POINT('',#11);
#16=VERTEX_POINT('',#12);
#17=VERTEX_POINT('',#13);
#20=CARTESIAN_POINT('',{o0});
#21=AXIS2_PLACEMENT_3D('',#20,#1,#2);
#22={conic}('',#21,{conic_args});
#23=CARTESIAN_POINT('',{oh});
#24=AXIS2_PLACEMENT_3D('',#23,#1,#2);
#25={conic}('',#24,{conic_args});
#30=VECTOR('',#5,{len:?});
#31=LINE('',#11,#30);
#32=LINE('',#13,#30);
#33=VECTOR('',#1,{h:?});
#34=LINE('',#10,#33);
#35=LINE('',#11,#33);
#40=EDGE_CURVE('',#14,#15,#22,.T.);
#41=EDGE_CURVE('',#16,#17,#25,.T.);
#42=EDGE_CURVE('',#15,#14,#31,.T.);
#43=EDGE_CURVE('',#17,#16,#32,.T.);
#44=EDGE_CURVE('',#14,#16,#34,.T.);
#45=EDGE_CURVE('',#15,#17,#35,.T.);
#50=ORIENTED_EDGE('',*,*,#40,.T.);
#51=ORIENTED_EDGE('',*,*,#42,.T.);
#52=EDGE_LOOP('',(#50,#51));
#53=FACE_OUTER_BOUND('',#52,.T.);
#54=AXIS2_PLACEMENT_3D('',#20,#3,#2);
#55=PLANE('',#54);
#56=ADVANCED_FACE('',(#53),#55,.T.);
#60=ORIENTED_EDGE('',*,*,#41,.F.);
#61=ORIENTED_EDGE('',*,*,#43,.F.);
#62=EDGE_LOOP('',(#60,#61));
#63=FACE_OUTER_BOUND('',#62,.T.);
#64=PLANE('',#24);
#65=ADVANCED_FACE('',(#63),#64,.T.);
#70=ORIENTED_EDGE('',*,*,#40,.F.);
#71=ORIENTED_EDGE('',*,*,#44,.T.);
#72=ORIENTED_EDGE('',*,*,#41,.T.);
#73=ORIENTED_EDGE('',*,*,#45,.F.);
#74=EDGE_LOOP('',(#70,#71,#72,#73));
#75=FACE_OUTER_BOUND('',#74,.T.);
#76=VECTOR('',#1,1.);
#77=SURFACE_OF_LINEAR_EXTRUSION('',#22,#76);
#78=ADVANCED_FACE('',(#75),#77,.F.);
#80=ORIENTED_EDGE('',*,*,#42,.F.);
#81=ORIENTED_EDGE('',*,*,#45,.T.);
#82=ORIENTED_EDGE('',*,*,#43,.T.);
#83=ORIENTED_EDGE('',*,*,#44,.F.);
#84=EDGE_LOOP('',(#80,#81,#82,#83));
#85=FACE_OUTER_BOUND('',#84,.T.);
#86=AXIS2_PLACEMENT_3D('',#10,#2,#4);
#87=PLANE('',#86);
#88=ADVANCED_FACE('',(#85),#87,.T.);
#90=CLOSED_SHELL('',(#56,#65,#78,#88));
#91=MANIFOLD_SOLID_BREP('',#90);",
        p1 = p(xe, -ye, 0.0),
        p2 = p(xe, ye, 0.0),
        p3 = p(xe, -ye, h),
        p4 = p(xe, ye, h),
        o0 = p(0.0, 0.0, 0.0),
        oh = p(0.0, 0.0, h),
        conic_args = match conic {
            "PARABOLA" => "2.".to_owned(),
            _ => "1.,1.".to_owned(),
        },
        len = 2.0 * ye,
    ))
}

#[test]
fn a_surface_swept_from_a_bare_parabola_or_hyperbola_is_read_exactly() {
    // A conic no edge bounds is the curve a surface sweeps. The parabola of focal distance 2,
    // x = y²/8, cut by x = 2 at y = ±4, bounds a region of area 16 − 128/24 = 32/3; 3 high, the
    // prism holds 32. Its faces: the two ends, the flat side 8 × 3, and the curved side 3 times
    // the arc, ∫√(1 + y²/16) dy over ±4 = 4(√2 + asinh 1).
    let text = conic_prism("PARABOLA", 2.0, 4.0, 3.0);
    let r2 = 2.0_f64.sqrt();
    let area = 64.0 / 3.0 + 24.0 + 12.0 * (r2 + 1.0_f64.asinh());
    assert_reads_as(&text, 32.0, area, "parabola");
    // The hyperbola x = cosh u, y = sinh u, cut by x = 2 at y = ±√3, bounds a region of area
    // 4√3 − ∫√(1 + y²) dy = 2√3 − ln(2 + √3); 2 high, the prism holds twice that. The curved side
    // is 2 times the arc ∫√(cosh 2u) du over ±acosh 2, taken here by Gauss–Legendre on 64 panels.
    let r3 = 3.0_f64.sqrt();
    let volume = 2.0 * (2.0 * r3 - (2.0 + r3).ln());
    let u = 2.0_f64.acosh();
    let (panels, mut arc) = (64, 0.0);
    let gl = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    for k in 0..panels {
        let (a, b) = (
            -u + 2.0 * u * k as f64 / panels as f64,
            -u + 2.0 * u * (k + 1) as f64 / panels as f64,
        );
        for (x, w) in gl {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * x;
            arc += 0.5 * (b - a) * w * (2.0 * t).cosh().sqrt();
        }
    }
    let area = 2.0 * (2.0 * r3 - (2.0 + r3).ln()) + 2.0 * 2.0 * r3 + 2.0 * arc;
    let text = conic_prism("HYPERBOLA", 2.0, r3, 2.0);
    assert_reads_as(&text, volume, area, "hyperbola");
}

#[test]
fn an_open_conic_that_closes_on_itself_is_refused() {
    let text = step_file(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=PARABOLA('',#4,1.);
#6=CARTESIAN_POINT('',(1.,2.,0.));
#7=VERTEX_POINT('',#6);
#8=EDGE_CURVE('',#7,#7,#5,.T.);
#9=ORIENTED_EDGE('',*,*,#8,.T.);
#10=EDGE_LOOP('',(#9));
#11=FACE_OUTER_BOUND('',#10,.T.);
#12=PLANE('',#4);
#13=ADVANCED_FACE('',(#11),#12,.T.);
#14=CLOSED_SHELL('',(#13));
#15=MANIFOLD_SOLID_BREP('',#14);",
    );
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(
        imp.rejected[0].contains("an open conic cannot close on itself"),
        "{:?}",
        imp.rejected
    );
}

/// A hole of radius 2.4 drilled along a radius into a cylinder of radius 56.4, the hole turned
/// `turn` about the cylinder's axis.
fn drilled_cylinder(turn: f64) -> Brep {
    let big = crate::primitive::cylinder(&Frame::WORLD, 56.4, 20.0, "big").unwrap();
    let dir = Vec3::new(turn.cos(), turn.sin(), 0.0);
    let frame = Frame::new(Vec3::new(0.0, 0.0, 10.0) + dir * 40.0, dir, Vec3::Z).unwrap();
    let hole = crate::primitive::cylinder(&frame, 2.4, 30.0, "hole").unwrap();
    boolean::difference(&big, &hole).unwrap()
}

#[test]
fn an_edge_past_the_end_of_a_closed_spline_is_written_on_a_spline_that_starts_at_it() {
    // At no turn the hole's mouth is two edges, split where it crosses the cylinder's seam, and
    // one of them runs past where the mouth's curve ends; turned, it is one edge all the way
    // round, from a vertex a quarter of the way along the curve.
    for (turn, closed) in [(0.0, false), (0.3, true)] {
        let b = drilled_cylinder(turn);
        let dir = Vec3::new(turn.cos(), turn.sin(), 0.0);
        let mut past = 0;
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let Some(curve @ Curve::Intersection(_)) = &edge.curve else {
                continue;
            };
            let Some(turned) = super::write::turn_from(curve, edge.range) else {
                assert!(edge.range.1 <= curve.domain().1 + 1e-9);
                continue;
            };
            past += 1;
            assert_eq!(edge.start == edge.end, closed);
            let (t0, t1) = edge.range;
            assert_eq!(turned.knots[0], t0);
            assert!(turned.knots[turned.knots.len() - 1] >= t1);
            assert!(turned.ctrl[0].dist(b.vertex(edge.start).point) < crate::tol::LINEAR);
            if closed {
                let last = turned.ctrl[turned.ctrl.len() - 1];
                assert!(last.dist(b.vertex(edge.end).point) < crate::tol::LINEAR);
            }
            let spline =
                crate::geom::BSpline::new(turned.degree, turned.knots, turned.ctrl).unwrap();
            for i in 0..=64 {
                let p = spline.eval(t0 + (t1 - t0) * i as f64 / 64.0);
                // On the cylinder, 56.4 from its axis, and on the hole, 2.4 from its own.
                assert!((p.x.hypot(p.y) - 56.4).abs() < crate::tol::LINEAR);
                let off = p - Vec3::new(0.0, 0.0, 10.0);
                let out = off - dir * off.dot(dir);
                assert!((out.norm() - 2.4).abs() < crate::tol::LINEAR);
            }
        }
        assert_eq!(past, 1, "turn {turn}");
        assert_pcurves_follow(&b);
        round_trip(&b);
    }
}

#[test]
fn a_plane_s_edge_past_the_end_of_a_closed_spline_has_that_spline_for_its_pcurve() {
    // A ring of tube radius 2 round a circle of radius 8, tilted, cut out of a slab through its
    // top at z = 10: each mouth it leaves in that plane is a closed curve of the two.
    let tilt = 0.6f64;
    let axis = Vec3::new(tilt.sin(), 0.0, tilt.cos());
    let centre = Vec3::new(0.0, 0.0, 10.0);
    let frame = Frame::new(centre, axis, Vec3::Y).unwrap();
    let ring = crate::primitive::torus(&frame, 8.0, 2.0, "ring").unwrap();
    let slab = block("slab", [-20.0, -20.0, 0.0], [20.0, 20.0, 10.0]);
    let b = boolean::difference(&slab, &ring).unwrap();
    let (mut whole, mut part) = (0, 0);
    for c in b.coedge_ids() {
        let edge = b.edge(b.coedge(c).edge);
        let Some(curve @ Curve::Intersection(_)) = &edge.curve else {
            continue;
        };
        if !matches!(b.face(b.coedge_face(c)).surface, Surface::Plane(_)) {
            continue;
        }
        let Some(turned) = super::write::turn_from(curve, edge.range) else {
            continue;
        };
        if edge.start == edge.end {
            whole += 1;
        } else {
            part += 1;
        }
        let Some(super::write::Curve2::Spline { knots, ctrl, .. }) = super::write::pcurve(&b, c)
        else {
            panic!("a spline on a plane has a spline for its pcurve");
        };
        assert_eq!(knots, turned.knots);
        assert_eq!(knots[0], edge.range.0);
        assert_eq!(ctrl.len(), turned.ctrl.len());
        assert!(turned.ctrl[0].dist(b.vertex(edge.start).point) < crate::tol::LINEAR);
        let spline = crate::geom::BSpline::new(turned.degree, turned.knots, turned.ctrl).unwrap();
        let (t0, t1) = edge.range;
        for i in 0..=64 {
            let p = spline.eval(t0 + (t1 - t0) * i as f64 / 64.0);
            assert!((p.z - 10.0).abs() < crate::tol::LINEAR);
            let off = p - centre;
            let rise = off.dot(axis);
            let reach = (off - axis * rise).norm();
            assert!(((reach - 8.0).hypot(rise) - 2.0).abs() < crate::tol::LINEAR);
        }
    }
    assert_eq!((whole, part), (1, 1));
    assert_pcurves_follow(&b);
    round_trip(&b);
}

/// A written file's entities by id, each the text between `=` and the closing `;`.
fn entities(text: &str) -> crate::hash::HashMap<usize, &str> {
    text.lines()
        .filter_map(|l| {
            let (id, body) = l.strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, body.strip_suffix(';')?))
        })
        .collect()
}

/// The ids an entity names, in order.
fn named(body: &str) -> Vec<usize> {
    body.split('#')
        .skip(1)
        .filter_map(|s| {
            let digits: String = s.chars().take_while(char::is_ascii_digit).collect();
            digits.parse().ok()
        })
        .collect()
}

/// A `CARTESIAN_POINT`'s point.
fn cartesian_point(es: &crate::hash::HashMap<usize, &str>, id: usize) -> Point3 {
    let body = es[&id];
    let inner = &body[body.rfind('(').unwrap() + 1..body.find(')').unwrap()];
    let xs: Vec<f64> = inner.split(',').map(|x| x.parse().unwrap()).collect();
    Vec3::new(xs[0], xs[1], xs[2])
}

/// Each edge of a file written without pcurves whose curve is a B-spline, as its two vertices'
/// points and its curve's first and last control points, which a clamped spline ends on.
fn spline_edge_ends(text: &str) -> Vec<([Point3; 2], [Point3; 2])> {
    let es = entities(text);
    let vertex = |id: usize| cartesian_point(&es, named(es[&id])[0]);
    let mut out = Vec::new();
    for body in es.values() {
        let Some(args) = body.strip_prefix("EDGE_CURVE(") else {
            continue;
        };
        let [s, t, c] = named(args)[..] else {
            panic!("an edge names two vertices and a curve: {body}");
        };
        if !es[&c].contains("B_SPLINE_CURVE") {
            continue;
        }
        let ctrl = named(es[&c]);
        let ends = [
            cartesian_point(&es, ctrl[0]),
            cartesian_point(&es, ctrl[ctrl.len() - 1]),
        ];
        out.push(([vertex(s), vertex(t)], ends));
    }
    out
}

/// A ring at a 65° lean pushed straight down into a block: below that lean the outline of the
/// ring seen from above cusps and crosses itself, and the hole it leaves in the block's top is
/// bounded by two edges along that one closed curve, each from one of its crossings to the
/// other. The curve passes through each of the edges' vertices twice, so a reader taking each
/// edge from where its first vertex lies on the whole curve to where its second does can take the
/// wrong stretch: the file measured 1906.93 for the solid's 1907.0021. Each spline edge is now
/// written over its own range, ending on its vertices, and the file reads back as the solid
/// springrep built, against springrep's own measure of it, within two parts in 10⁸: the built
/// solid is measured along its pcurves, fitted to its edges within the tolerance, the read one
/// along its edges projected onto its faces.
#[test]
fn edges_along_a_curve_that_crosses_itself_are_written_over_their_own_ranges() {
    let stock = block("block", [-8.0, -8.0, -8.0], [8.0, 8.0, 0.0]);
    let lean = 65f64.to_radians();
    let axis = Vec3::new(lean.sin(), 0.0, lean.cos());
    let frame = Frame::new(Vec3::new(0.0, 0.0, 4.0), axis, Vec3::X).unwrap();
    let ring = crate::primitive::torus(&frame, 3.0, 1.0, "ring").unwrap();
    let motion = crate::sweep::Motion::Slide(Vec3::new(0.0, 0.0, -8.0));
    let swept = crate::sweep::solid(&ring, &motion, "push").unwrap();
    let b = boolean::difference(&stock, &swept).unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    let (volume, area) = (measure::volume(&b), measure::area(&b));

    // Within its range the edge's curve is the solid's, and it passes through a vertex of its own
    // again beyond the range: the edges of the hole in the top are such.
    let crossing = b.edge_ids().any(|e| {
        let edge = b.edge(e);
        let Some(curve @ Curve::BSpline(_)) = &edge.curve else {
            return false;
        };
        let (a, z) = curve.domain();
        let (t0, t1) = edge.range;
        let start = b.vertex(edge.start).point;
        (0..=4000).any(|i| {
            let t = a + (z - a) * i as f64 / 4000.0;
            let beyond = (t - t0).abs().min((t - t1).abs()) > 0.1 && (t < t0 || t > t1);
            beyond && curve.eval(t).dist(start) < 1e-3
        })
    });
    assert!(crossing, "an edge's curve passes through its vertex again");

    let bare = write_with(&b, "part", &WriteOptions::default().pcurves(false)).unwrap();
    let ends = spline_edge_ends(&bare);
    assert!(!ends.is_empty());
    // Within a tenth of the tolerance: the solid's vertices lie within rounding of their curves.
    let near = 0.1 * crate::tol::LINEAR;
    for ([s, t], [first, last]) in ends {
        assert!(
            s.dist(first) < near && t.dist(last) < near,
            "{s:?} {t:?} {first:?} {last:?}"
        );
    }
    for text in [bare, write(&b, "part").unwrap()] {
        let back = read(text.as_bytes(), "imp").unwrap();
        assert!(back.rejected.is_empty(), "{:?}", back.rejected);
        let c = back.brep;
        assert!(check::check(&c).is_empty(), "{:?}", check::check(&c));
        for (got, want, what) in [
            (measure::volume(&c), volume, "volume"),
            (measure::area(&c), area, "area"),
        ] {
            assert!((got - want).abs() <= 2e-8 * want, "{what} {got} vs {want}");
        }
    }
}

/// The solid x² + y² over a² plus z² over c², at most 1, about the z axis of `frame`: the whole
/// ellipse of the xz plane through (a, 0) and (0, c) turned about the z axis, from its bottom pole
/// up through x > 0 and back down the axis.
fn spheroid_on(a: f64, c: f64, frame: &Frame) -> Brep {
    let (major, minor, rotation, start) = if a >= c {
        (a, c, 0.0, -PI / 2.0)
    } else {
        (c, a, PI / 2.0, PI)
    };
    let arc = Segment::Ellipse {
        center: Vec2::ZERO,
        rotation,
        major,
        minor,
        start,
        sweep: PI,
    };
    let axis = Segment::Line {
        a: Vec2::new(0.0, c),
        b: Vec2::new(0.0, -c),
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![seg(arc, "skin"), seg(axis, "axis")],
        }],
    };
    let o = frame.origin;
    let xz = Frame::new(o, -frame.y, frame.x).unwrap();
    revolve(&outline, &xz, o, frame.z, TAU, "spheroid").unwrap()
}

/// Each `SURFACE_OF_REVOLUTION` of a written file, as its meridian's entity and the distance of
/// each of its control points from the axis, signed along the direction of the furthest.
fn revolution_meridians(text: &str) -> Vec<(String, Vec<f64>)> {
    let es = entities(text);
    let mut out = Vec::new();
    for body in es.values() {
        let Some(args) = body.strip_prefix("SURFACE_OF_REVOLUTION(") else {
            continue;
        };
        let [curve, axis] = named(args)[..] else {
            panic!("a surface of revolution names a curve and an axis: {body}");
        };
        let [o, d] = named(es[&axis])[..] else {
            panic!("an axis names a point and a direction");
        };
        let o = cartesian_point(&es, o);
        let d = cartesian_point(&es, d).unit().unwrap();
        let meridian = es[&curve].to_string();
        let off: Vec<Vec3> = if meridian.contains("B_SPLINE_CURVE") {
            named(&meridian)
                .into_iter()
                .filter(|&id| es[&id].starts_with("CARTESIAN_POINT"))
                .map(|id| {
                    let q = cartesian_point(&es, id) - o;
                    q - d * q.dot(d)
                })
                .collect()
        } else {
            Vec::new()
        };
        let far = off
            .iter()
            .copied()
            .max_by(|a, b| a.norm().total_cmp(&b.norm()))
            .and_then(|v| v.unit());
        let signed = far.map_or(Vec::new(), |f| off.iter().map(|q| q.dot(f)).collect());
        out.push((meridian, signed));
    }
    out
}

/// A spheroid turned from a whole ellipse has a meridian that crosses its axis, which turned a
/// whole turn covers each point twice, the natural normal outward on the half the face lies on and
/// inward on the other. Written with the whole ellipse for its meridian, a reader finding the
/// face's edges on the surface finds them on either half: the benchmark's reader took the other
/// for a hollowed prolate spheroid and measured it inside out, -306.93 for its 145.46. The face is
/// now written on the half of the ellipse it lies on, rational quadratic arcs whose control points
/// all lie on one side of the axis, and reads back as the spheroid, with pcurves and without,
/// against the closed forms of its volume 4πa²c/3 and of its area, 2πa²(1 + (c/(ae))·asin e) for
/// a prolate one, e² = 1 - a²/c², and 2πa²(1 + ((1 - e²)/e)·atanh e) for an oblate one,
/// e² = 1 - c²/a², within a part in 10¹². A prolate spheroid hollowed to a wall 1 thick reads back
/// as the solid springrep built.
#[test]
fn a_spheroid_turned_from_a_whole_ellipse_is_written_on_the_half_its_face_lies_on() {
    let tilted = Frame::new(
        Vec3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.4, 0.8),
        Vec3::new(0.8, 0.6, 0.0),
    )
    .unwrap();
    let on_one_side = |text: &str| {
        let meridians = revolution_meridians(text);
        assert!(!meridians.is_empty());
        for (meridian, signed) in meridians {
            assert!(
                meridian.contains("B_SPLINE_CURVE"),
                "a meridian written as {meridian}"
            );
            assert!(
                signed.iter().all(|&x| x >= -1e-12),
                "a meridian across its axis: {signed:?}"
            );
        }
    };
    for (a, c) in [(3.0f64, 6.0f64), (5.0, 2.0)] {
        let e = (1.0 - (a * a).min(c * c) / (a * a).max(c * c)).sqrt();
        let volume = 4.0 * PI * a * a * c / 3.0;
        let area = if c > a {
            TAU * a * a * (1.0 + c / (a * e) * e.asin())
        } else {
            TAU * a * a * (1.0 + (1.0 - e * e) / e * e.atanh())
        };
        for frame in [Frame::WORLD, tilted] {
            let b = spheroid_on(a, c, &frame);
            for (got, want) in [(measure::volume(&b), volume), (measure::area(&b), area)] {
                assert!((got - want).abs() <= 1e-12 * want, "{got} vs {want}");
            }
            let bare = write_with(&b, "part", &WriteOptions::default().pcurves(false)).unwrap();
            on_one_side(&bare);
            for text in [bare, write(&b, "part").unwrap()] {
                let back = read(text.as_bytes(), "imp").unwrap().brep;
                assert!(check::check(&back).is_empty(), "{:?}", check::check(&back));
                let got = [measure::volume(&back), measure::area(&back)];
                for (got, want) in got.into_iter().zip([volume, area]) {
                    assert!(
                        (got - want).abs() <= 1e-12 * want,
                        "{a} {c}: {got} vs {want}"
                    );
                }
            }
            round_trip(&b);
        }
    }
    let prolate = spheroid_on(3.0, 6.0, &Frame::WORLD);
    let hollow =
        crate::edit::shell(&prolate, &[], 1.0, crate::edit::Wall::Inward, "shell").unwrap();
    assert!(measure::volume(&hollow) > 0.0);
    on_one_side(&write_with(&hollow, "part", &WriteOptions::default().pcurves(false)).unwrap());
    round_trip(&hollow);
}

/// An arc whose centre lies past the axis it is turned about, run from the axis, where it meets
/// it at an angle, turns into a face that closes on the axis in a point (#255): the round of a
/// recess's corner turned about the corner's axis. The arc's circle crosses the axis twice, and
/// turned a whole turn it covers each point twice; written with the whole circle for its meridian,
/// such a face was measured off by the benchmark's reader, a recess cutter's volume short by
/// 12447 in 1752043 and its area long by 5218, and the corner turned alone was read as a volume of
/// -815 for its 1861. Since #260 the face is written on the half of the circle it lies on.
///
/// The profile is the circle of radius `R` about `(-c, 0)` beyond the axis `x = 0`, from where it
/// crosses the axis down to where it crosses it again (a lemon), or down only to its widest point
/// and back to the axis along a line (half a lemon, with a flat face that closes on the axis too),
/// turned a whole turn and through 100°, upright and on a tilted frame. Each surface of revolution
/// of the file has a spline meridian whose control points lie on one side of its axis, and the
/// file, with pcurves and without, reads back as Pappus gives the solid: turned through `θ`, its
/// volume is `θ·∫x dA` over the profile, and its turned faces' area `θ·∫x ds` along their
/// meridians, with the profile's area twice over for the two ends of a partial turn. With
/// `α = acos(c/R)`, the lemon's profile has area `A = R²(α − sin α cos α)` and `∫x dA =
/// (2/3)R³sin³α − cA`, and its arc `∫x ds = 2R(R sin α − cα)`; half a lemon has half of each, and
/// its line `∫x ds = (R − c)²/2`.
#[test]
fn a_face_turned_from_an_arc_centred_past_its_axis_closes_on_the_axis_as_built() {
    let (c, r) = (1.0f64, 2.0f64);
    let alpha = (c / r).acos();
    let (sa, ca) = alpha.sin_cos();
    let y0 = r * sa;
    let centre = Vec2::new(-c, 0.0);
    let arc = |from: f64, sweep: f64| NamedSegment::arc(centre, r, from, sweep, "round");
    let lemon = Profile::outline(vec![
        arc(alpha, -2.0 * alpha),
        NamedSegment::line(Vec2::new(0.0, -y0), Vec2::new(0.0, y0), "axis"),
    ]);
    let half = Profile::outline(vec![
        arc(alpha, -alpha),
        NamedSegment::line(Vec2::new(r - c, 0.0), Vec2::ZERO, "floor"),
        NamedSegment::line(Vec2::ZERO, Vec2::new(0.0, y0), "axis"),
    ]);
    let area = r * r * (alpha - sa * ca);
    let moment = 2.0 / 3.0 * r.powi(3) * sa.powi(3) - c * area;
    let along = 2.0 * r * (r * sa - c * alpha);
    // (profile, its area, ∫x dA, ∫x ds along its turned faces' meridians)
    let shapes = [
        (&lemon, area, moment, along),
        (
            &half,
            0.5 * area,
            0.5 * moment,
            0.5 * along + 0.5 * (r - c).powi(2),
        ),
    ];
    let tilted = Frame::new(
        Vec3::new(1.0, -2.0, 0.5),
        Vec3::new(0.3, -0.4, 0.8),
        Vec3::new(0.8, 0.6, 0.0),
    )
    .unwrap();
    for (profile, a, m, s) in shapes {
        for theta in [TAU, 100f64.to_radians()] {
            let volume = theta * m;
            let ends = if theta < TAU { 2.0 * a } else { 0.0 };
            let want_area = theta * s + ends;
            for place in [Frame::WORLD, tilted] {
                let frame = Frame::new(place.origin, place.y * -1.0, place.x).unwrap();
                let b = revolve(profile, &frame, place.origin, place.z, theta, "corner").unwrap();
                for (got, want) in [
                    (measure::volume(&b), volume),
                    (measure::area(&b), want_area),
                ] {
                    assert!((got - want).abs() <= 1e-12 * want, "{got} vs {want}");
                }
                let bare = write_with(&b, "part", &WriteOptions::default().pcurves(false)).unwrap();
                let meridians = revolution_meridians(&bare);
                assert!(!meridians.is_empty());
                for (meridian, signed) in meridians {
                    assert!(
                        meridian.contains("B_SPLINE_CURVE"),
                        "a meridian written as {meridian}"
                    );
                    assert!(
                        signed.iter().all(|&x| x >= -1e-12),
                        "a meridian across its axis: {signed:?}"
                    );
                }
                for text in [bare, write(&b, "part").unwrap()] {
                    let back = read(text.as_bytes(), "imp").unwrap().brep;
                    assert!(check::check(&back).is_empty(), "{:?}", check::check(&back));
                    let got = [measure::volume(&back), measure::area(&back)];
                    for (got, want) in got.into_iter().zip([volume, want_area]) {
                        assert!((got - want).abs() <= 1e-12 * want, "{got} vs {want}");
                    }
                }
                round_trip(&b);
            }
        }
    }
}

/// A ball of radius 2 screwed two turns round a helix of radius 1.5 rising 3 a turn, tighter than
/// the ball, sweeps a tube that folds: each side face's canal surface runs on past the line of its
/// own parameters where it turns back on itself, and the face stops at that fold where the end
/// ball meets it, an edge starting there. Written on its whole surface, the face let an independent
/// reader find that edge on the sheet past the fold, and the solid read 245.85 for its 253.45 (the
/// same ten times larger, and on a tilted axis). Each B-spline face is now written on its surface
/// cut to the face's own box of parameters, so no written surface reaches past its face (on the
/// previous commit the side faces' surfaces reach 0.005 past them).
///
/// The file, with pcurves and without, reads back as the solid springrep built within what its
/// edges' tolerances leave open. The reader finds each face's boundary by projecting its edges'
/// curves onto the face's surface, and a point of the boundary it finds and the one springrep
/// holds each lie within the edge's tolerance of the same point of the curve, so within twice that
/// of each other: the face between the two is a strip no wider. The area read moves by no more
/// than `δA = Σ 2·tol·length` over the edges' uses, and the volume, the integral of `p·n/3` over
/// the boundary, by no more than `R·δA/3`, `R` the furthest the solid's box reaches from the
/// origin. Where the sweep's edges are all within 1e-7 of their faces the bounds are 1.7e-7 of the
/// area and 7.0e-7 of the volume, and the read is 5e-10 off (aarch64 macOS, x86_64 Windows,
/// wasm32); on x86_64 Linux the sweep makes the edge where the end ball meets one side face a
/// tolerant one, 7.7e-6, the bounds are 1.0e-6 and 4.2e-6, and the read is 2.1e-7 and 2.3e-7 off.
///
/// Two edges where the end ball meets a side face end on the fold: the ball's circle across the
/// tube, and the edge that runs on from the fold round the helix for most of a turn, through 23 of
/// the side face's knot spans. An independent reader, inverting that edge's points onto the surface
/// from its end on the fold, lost it, and read the solid ten times larger 6.8e-3 short. Each edge
/// is now written cut where it first crosses a knot line of the surface, so its stretch from the
/// fold lies on one span: read back, every edge of a side face with an end on the fold, where the
/// solid springrep built has one, passes through one span of its surface, where on the previous
/// commit the two pass through 23 and 2.
#[test]
fn a_spline_face_is_written_on_its_surface_cut_to_the_face() {
    let screw = crate::sweep::Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: 3.0 / TAU,
            sign: 1.0,
        },
        from: 0.0,
        to: 2.0 * TAU,
    };
    let at = Frame::new(Vec3::new(1.5, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&at, 2.0, "ball").unwrap();
    let b = crate::sweep::solid(&ball, &screw, "screw").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    let want = [measure::volume(&b), measure::area(&b)];
    let mut strips = 0.0;
    for e in b.edge_ids() {
        if b.edge(e).curve.is_some() {
            let uses = b.edge_uses(e).len() as f64;
            strips += uses * 2.0 * b.edge_tolerance(e) * measure::edge_length(&b, e);
        }
    }
    let bbox = measure::bbox(&b);
    let reach = [bbox.min, bbox.max]
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(0.0f64, f64::max)
        * 3f64.sqrt();
    let open = [reach * strips / 3.0, strips];
    let folds = fold_courses(&b);
    assert!(!folds.is_empty());
    assert!(folds.iter().all(|&(_, spans)| spans > 1), "{folds:?}");
    let bare = write_with(&b, "part", &WriteOptions::default().pcurves(false)).unwrap();
    for text in [bare, write(&b, "part").unwrap()] {
        let back = read(text.as_bytes(), "imp").unwrap().brep;
        assert!(check::check(&back).is_empty(), "{:?}", check::check(&back));
        let read_folds = fold_courses(&back);
        for &(p, _) in &folds {
            let at: Vec<usize> = read_folds
                .iter()
                .filter(|(q, _)| q.dist(p) <= 1e-6)
                .map(|&(_, spans)| spans)
                .collect();
            assert!(
                !at.is_empty() && at.iter().all(|&spans| spans == 1),
                "the edges from the fold at {p:?} pass through {at:?} spans"
            );
        }
        let got = [measure::volume(&back), measure::area(&back)];
        for ((got, want), open) in got.into_iter().zip(want).zip(open) {
            assert!((got - want).abs() <= open, "{got} vs {want}, within {open}");
        }
        let mut splines = 0;
        for f in back.face_ids() {
            let Surface::Nurbs(n) = &back.face(f).surface else {
                continue;
            };
            splines += 1;
            let (lo, hi) = measure::face_uv_bounds(&back, f);
            let (du, dv) = n.domain();
            for ((a, z), (l, h)) in [(du, (lo.x, hi.x)), (dv, (lo.y, hi.y))] {
                let slack = 1e-6 * (z - a);
                assert!(
                    a >= l - slack && z <= h + slack,
                    "a surface over {a}..{z} for a face over {l}..{h}"
                );
            }
        }
        assert_eq!(splines, 2);
    }
}

/// Each end of a coedge of a B-spline face that lies on a fold of the face's surface, where its two
/// rates run together, as the end's point and the number of the surface's knot spans the coedge's
/// course passes through, from 63 points strictly inside it.
fn fold_courses(b: &Brep) -> Vec<(Point3, usize)> {
    let mut out = Vec::new();
    for f in b.face_ids() {
        let Surface::Nurbs(n) = &b.face(f).surface else {
            continue;
        };
        let (du, dv) = n.domain();
        let interior = |knots: &[f64], (a, z): (f64, f64)| {
            let mut ks: Vec<f64> = knots.iter().copied().filter(|&k| a < k && k < z).collect();
            ks.dedup();
            ks
        };
        let lines = [interior(n.knots().0, du), interior(n.knots().1, dv)];
        let folded = |p: Vec2| {
            let (_, su, sv) = n.d1(p.x, p.y);
            let m = su.cross(sv);
            m.dot(m) < measure::FOLD * su.dot(su) * sv.dot(sv)
        };
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let co = b.coedge(c);
                if b.edge(co.edge).is_degenerate() {
                    continue;
                }
                let (t0, t1) = b.edge(co.edge).range;
                let (from, to) = if co.reversed { (t1, t0) } else { (t0, t1) };
                let ts: Vec<f64> = (0..=64)
                    .map(|k| from + (to - from) * f64::from(k) / 64.0)
                    .collect();
                let uvs = b.coedge_uvs(c, &ts);
                let mut spans: Vec<[usize; 2]> = uvs[1..64]
                    .iter()
                    .map(|p| {
                        [
                            lines[0].partition_point(|&k| k <= p.x),
                            lines[1].partition_point(|&k| k <= p.y),
                        ]
                    })
                    .collect();
                spans.sort_unstable();
                spans.dedup();
                for (end, v) in [(uvs[0], b.coedge_start(c)), (uvs[64], b.coedge_end(c))] {
                    if folded(end) {
                        out.push((b.vertex(v).point, spans.len()));
                    }
                }
            }
        }
    }
    out
}

/// An edge's curve that loops back through the edge's start vertex reads from the curve's start,
/// not from where it passes the vertex again. The cubic through seven points, at parameters 0 to
/// 6, starts a twentieth of the tolerance off the origin, loops round through (2, 0, 0) and
/// passes through the origin itself at 4 before it ends at (-2, 0, 0): the origin's nearest point
/// on it is at 4, and the edge from the origin to (-2, 0, 0) was read as the stretch from 4 to 6,
/// a third of it. It reads as all of it, from 0 to 6, and the same from its end where the curve
/// passes through its end vertex before it gets there. A patch folded onto itself along its
/// rim, sewn, gives such an edge.
#[test]
fn an_edge_whose_curve_passes_its_vertex_again_is_read_from_the_curve_s_end() {
    let off = 0.05 * crate::tol::LINEAR;
    let pts = [
        Vec3::new(off, 0.0, 0.0),
        Vec3::new(1.0, 1.0, 0.0),
        Vec3::new(2.0, 0.0, 0.0),
        Vec3::new(1.0, -1.0, 0.0),
        Vec3::ZERO,
        Vec3::new(-1.0, 1.0, 0.0),
        Vec3::new(-2.0, 0.0, 0.0),
    ];
    let ts = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
    let looped = crate::geom::BSpline::interpolate_at(&pts, &ts).unwrap();
    let curve = Curve::BSpline(looped);
    assert!(curve.eval(4.0).dist(Vec3::ZERO) < curve.eval(0.0).dist(Vec3::ZERO));
    let range = super::topology::edge_range(&curve, Vec3::ZERO, pts[6], false);
    assert_eq!(range, Some((0.0, 6.0)));

    // The same curve run the other way: its end vertex is passed at 2 before the end at 6.
    let back: Vec<Vec3> = pts.iter().rev().copied().collect();
    let curve = Curve::BSpline(crate::geom::BSpline::interpolate_at(&back, &ts).unwrap());
    assert!(curve.eval(2.0).dist(Vec3::ZERO) < curve.eval(6.0).dist(Vec3::ZERO));
    let range = super::topology::edge_range(&curve, back[0], Vec3::ZERO, false);
    assert_eq!(range, Some((0.0, 6.0)));
}

#[test]
fn a_rational_circle_is_turned_to_start_where_its_edge_does() {
    // The unit circle as a rational quadratic in four quarter arcs, each a unit of parameter: by
    // symmetry it is at 45° half a unit in, and on an axis at each whole one.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let square = [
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
    let ctrl: Vec<Vec3> = square.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect();
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let circle = crate::geom::NurbsCurve::new(2, knots, ctrl, Some(weights)).unwrap();
    let curve = Curve::Nurbs(Box::new(circle));
    assert!(super::write::turn_from(&curve, (0.5, 3.0)).is_none());
    let turned = super::write::turn_from(&curve, (0.5, 4.5)).unwrap();
    assert_eq!(turned.knots[0], 0.5);
    assert_eq!(turned.knots[turned.knots.len() - 1], 4.5);
    let back =
        crate::geom::NurbsCurve::new(turned.degree, turned.knots, turned.ctrl, turned.weights)
            .unwrap();
    let at = [
        (0.5, (w, w)),
        (1.0, (0.0, 1.0)),
        (2.0, (-1.0, 0.0)),
        (3.0, (0.0, -1.0)),
        (4.0, (1.0, 0.0)),
        (4.5, (w, w)),
    ];
    for (t, (x, y)) in at {
        assert!(back.eval(t).dist(Vec3::new(x, y, 0.0)) < 1e-14, "at {t}");
    }
    for i in 0..=64 {
        let p = back.eval(0.5 + 4.0 * i as f64 / 64.0);
        assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-14 && p.z == 0.0);
    }
}

/// Everything written lies in the domain of what it is written on, as a reader that wraps only
/// what STEP itself wraps sees it: each edge in its curve's, each pcurve in its surface's and in
/// its own, and each loop's pcurves, its poles' lines among them, meet end to end along every
/// direction the surface has ends in. A seam's two pcurves on its face lie a whole number of
/// periods apart, and not on one another. A face kept as the kernel has it has no pcurves to check.
/// Returns how many faces had such a direction, and how many of those had their surface written
/// from where the face starts.
fn assert_within_step_domains(b: &Brep) -> (usize, usize) {
    let inside = |x: f64, (lo, hi): (f64, f64)| {
        let slack = 1e-9 * (1.0 + lo.abs().max(hi.abs()));
        x >= lo - slack && x <= hi + slack
    };
    for e in b.edge_ids() {
        let edge = b.edge(e);
        let Some(curve) = &edge.curve else { continue };
        if matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
            continue;
        }
        let domain = match super::write::turn_from(curve, edge.range) {
            Some(s) => (s.knots[0], s.knots[s.knots.len() - 1]),
            None => curve.domain(),
        };
        let (t0, t1) = edge.range;
        assert!(
            inside(t0, domain) && inside(t1, domain),
            "{} edge over {t0}..{t1} on a curve written over {domain:?}",
            curve.a_kind()
        );
    }
    let (mut ended, mut rebased) = (0, 0);
    for f in b.face_ids() {
        let form = super::write::face_form(b, f);
        let (du, dv) = form.ended;
        if du.is_none() && dv.is_none() {
            continue;
        }
        ended += 1;
        rebased += usize::from(form.surface.is_some());
        if form.kept {
            continue;
        }
        let surface = &b.face(f).surface;
        let kind = surface.kind();
        // Each seam's two pcurves on this face, at the middle of its edge: whole periods apart
        // along some direction, and so not one on the other.
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let Some(p) = b.partner(c).filter(|&p| p > c && b.coedge_face(p) == f) else {
                    continue;
                };
                let edge = b.edge(b.coedge(c).edge);
                let (Some(a), Some(z)) = (form.pcurve(b, c), form.pcurve(b, p)) else {
                    continue;
                };
                let t = [0.5 * (edge.range.0 + edge.range.1)];
                let gap = a.track(&t)[0] - z.track(&t)[0];
                let whole = |g: f64, period: Option<f64>| {
                    period.is_some_and(|q| {
                        let n = (g / q).round();
                        n != 0.0 && (g - n * q).abs() <= 1e-6 * q
                    })
                };
                let apart = whole(gap.x, surface.u_period()) || whole(gap.y, surface.v_period());
                assert!(apart, "{kind}: a seam's two pcurves {gap:?} apart");
            }
        }
        for &lp in &b.face(f).loops {
            let mut ends: Vec<(Vec2, Vec2)> = Vec::new();
            // A coedge the writer finds no pcurve for within the tolerance has none written, and
            // its loop's pcurves cannot be followed end to end.
            let mut whole = true;
            for &c in &b.lp(lp).coedges {
                let co = b.coedge(c);
                let edge = b.edge(co.edge);
                if edge.is_degenerate() {
                    // A pole's line across the parameter plane, moved as the writer moves it.
                    let by = form.shift[&c];
                    let (t0, t1) = edge.range;
                    let ts = if co.reversed { [t1, t0] } else { [t0, t1] };
                    let e = b.coedge_uvs(c, &ts);
                    ends.push((e[0] + by, e[1] + by));
                    continue;
                }
                let Some(c2) = form.pcurve(b, c) else {
                    whole = false;
                    continue;
                };
                let (t0, t1) = edge.range;
                if let super::write::Curve2::Spline { knots, .. } = &c2 {
                    let own = (knots[0], knots[knots.len() - 1]);
                    assert!(
                        inside(t0, own) && inside(t1, own),
                        "{kind}: pcurve's own domain"
                    );
                }
                let ts: Vec<f64> = (0..=64).map(|i| t0 + (t1 - t0) * i as f64 / 64.0).collect();
                let uvs = c2.track(&ts);
                // The box the pcurve is known to lie in, as well as points along it.
                let (_, bounds) = super::write::course(b, c, Some(&c2));
                for &uv in uvs.iter().chain(&bounds) {
                    if let Some(d) = du {
                        assert!(inside(uv.x, d), "{kind}: u {} outside {d:?}", uv.x);
                    }
                    if let Some(d) = dv {
                        assert!(inside(uv.y, d), "{kind}: v {} outside {d:?}", uv.y);
                    }
                }
                let (a, z) = (uvs[0], uvs[64]);
                ends.push(if co.reversed { (z, a) } else { (a, z) });
            }
            for k in 0..if whole { ends.len() } else { 0 } {
                let (to, from) = (ends[k].1, ends[(k + 1) % ends.len()].0);
                let gap = to - from;
                for (g, d) in [(gap.x, du), (gap.y, dv)] {
                    if let Some((lo, hi)) = d {
                        assert!(
                            g.abs() <= 1e-6 * (hi - lo),
                            "{kind}: a loop's pcurves {g} apart"
                        );
                    }
                }
            }
        }
    }
    (ended, rebased)
}

/// A cam: a closed spline round `centre`, of radius `r` waved three times, its turn starting at
/// `start` radians round from `+x`.
fn cam(centre: Vec2, r: f64, start: f64) -> Profile {
    let pts: Vec<Vec2> = (0..9)
        .map(|i| {
            let a = start + TAU * i as f64 / 9.0;
            let rr = r * (1.0 + 0.2 * (3.0 * a).cos());
            centre + Vec2::new(rr * a.cos(), rr * a.sin())
        })
        .collect();
    Profile::points(&pts, PointsInterp::PeriodicSpline, "side").unwrap()
}

/// The half of `b` on the side of the plane `x = 0` that `keep` points to.
fn half(b: &Brep, keep: f64) -> Brep {
    let lo = if keep > 0.0 { -100.0 } else { 0.0 };
    boolean::difference(
        b,
        &block("cut", [lo, -100.0, -100.0], [lo + 100.0, 100.0, 100.0]),
    )
    .unwrap()
}

#[test]
fn a_face_across_an_extruded_splines_join_is_written_inside_its_surface() {
    // The cam's turn starts at +x: the half towards +x has its side across the join, the half
    // towards -x has not.
    let tall = extrude(&cam(Vec2::ZERO, 10.0, 0.0), &Frame::WORLD, 4.0, "cam").unwrap();
    for (keep, across) in [(1.0, 1), (-1.0, 0)] {
        let b = half(&tall, keep);
        assert_eq!(assert_within_step_domains(&b), (1, across));
        round_trip(&b);
    }
}

#[test]
fn a_face_across_a_revolved_splines_join_is_written_inside_its_surface() {
    // A ring whose tube is a cam turned about z, the cam's turn starting outermost: the ring's
    // outer half has its face across the join.
    let ring = revolve(
        &cam(Vec2::new(20.0, 0.0), 3.0, 0.0),
        &xz(),
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "r",
    )
    .unwrap();
    let core = extrude(
        &Profile::circle(Vec2::ZERO, 40.0),
        &Frame::new(Vec3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap(),
        20.0,
        "core",
    )
    .unwrap();
    for (b, across) in [
        (boolean::difference(&ring, &core).unwrap(), 1),
        (boolean::intersection(&ring, &core).unwrap(), 0),
    ] {
        assert_eq!(assert_within_step_domains(&b), (1, across));
        round_trip(&b);
    }
}

#[test]
fn a_face_across_a_lofted_splines_join_is_written_inside_its_surface() {
    let sections: Vec<crate::loft::Section> = (0..2)
        .map(|i| crate::loft::Section {
            profile: cam(Vec2::ZERO, 8.0 + 2.0 * i as f64, 0.0),
            frame: Frame::new(Vec3::new(0.0, 0.0, 6.0 * i as f64), Vec3::Z, Vec3::X).unwrap(),
        })
        .collect();
    let loft = crate::loft::loft(&sections, false, "l").unwrap();
    for (keep, across) in [(1.0, 1), (-1.0, 0)] {
        let b = half(&loft, keep);
        assert_eq!(assert_within_step_domains(&b), (1, across));
        round_trip(&b);
    }
}

#[test]
fn a_smooth_loft_whose_surface_narrows_past_an_end_reads_back_as_written() {
    // Smooth lofts through four circles, the last or the first much smaller than its neighbour.
    // The side's surface, carried on past that end section, narrows through its axis to a small
    // ring, so every seed of global projection on that end of the surface lies near every other.
    // The end section's rim must still project onto itself, not onto the surface's end over a
    // millimetre away, or the file reads back with the rim moved, or not at all (#99).
    let lofts: [[(f64, [f64; 2], f64); 4]; 2] = [
        [
            (0.0, [0.0405, -0.3460], 3.8359),
            (3.5205, [0.0995, -0.1082], 3.1895),
            (5.6382, [-0.4869, -0.2673], 3.7598),
            (7.6977, [-0.3815, -0.2006], 1.4138),
        ],
        [
            (0.0, [0.4459, -0.0143], 1.1754),
            (4.4557, [0.0546, 0.3519], 3.0649),
            (8.1294, [-0.1458, 0.0460], 1.7985),
            (11.5904, [0.4700, 0.2362], 1.0658),
        ],
    ];
    for circles in lofts {
        let sections: Vec<crate::loft::Section> = circles
            .iter()
            .map(|&(z, c, r)| crate::loft::Section {
                profile: Profile::circle(Vec2::new(c[0], c[1]), 2.0 * r),
                frame: Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
            })
            .collect();
        let b = crate::loft::loft(&sections, false, "l").unwrap();
        // Both rims and the seam lie on the side, and projection finds them there.
        let side = b
            .face_ids()
            .find(|&f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            .unwrap();
        let s = &b.face(side).surface;
        for e in b.edge_ids() {
            let edge = b.edge(e);
            let c = edge.curve.as_ref().unwrap();
            for i in 0..=32 {
                let p = c.eval(edge.range.0 + (edge.range.1 - edge.range.0) * i as f64 / 32.0);
                let uv = s.project(p);
                let off = s.eval(uv.x, uv.y).dist(p);
                assert!(off <= crate::tol::LINEAR, "{p:?} projects {off} off");
            }
        }
        round_trip(&b);
        // The file agrees with itself, so a strict read takes it as it is.
        let text = write(&b, "l").unwrap();
        let imp = read_with(text.as_bytes(), "imp", &STRICT).unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert!(imp.healed.is_empty(), "{:?}", imp.healed);
        for (got, want, what) in [
            (measure::volume(&imp.brep), measure::volume(&b), "volume"),
            (measure::area(&imp.brep), measure::area(&b), "area"),
        ] {
            assert!((got - want).abs() <= 1e-9 * want, "{what} {got} vs {want}");
        }
    }
}

#[test]
fn an_unclamped_closed_nurbs_is_turned_to_start_where_its_edge_does() {
    // A cubic on even knots round eight points, its first three again at the end, as a file may
    // carry a closed curve: it is closed, and has no knot of more than one at its ends.
    let ring: Vec<Vec3> = (0..8)
        .map(|i| {
            let a = TAU * i as f64 / 8.0;
            Vec3::new(5.0 * a.cos(), 3.0 * a.sin(), 0.5 * (2.0 * a).sin())
        })
        .collect();
    let ctrl: Vec<Vec3> = (0..11).map(|i| ring[i % 8]).collect();
    let knots: Vec<f64> = (0..15).map(|i| i as f64).collect();
    let n = crate::geom::NurbsCurve::new(3, knots, ctrl, None).unwrap();
    assert_eq!(n.domain(), (3.0, 11.0));
    assert_eq!(n.period(), Some(8.0));
    let curve = Curve::Nurbs(Box::new(n.clone()));
    let turned = super::write::turn_from(&curve, (5.5, 13.5)).expect("past the end");
    assert_eq!(turned.knots[0], 5.5);
    assert_eq!(turned.knots[turned.knots.len() - 1], 13.5);
    assert!(turned.ctrl[0].dist(n.eval(5.5)) < 1e-12);
    let back = crate::geom::BSpline::new(turned.degree, turned.knots, turned.ctrl).unwrap();
    for i in 0..=64 {
        let t = 5.5 + 8.0 * i as f64 / 64.0;
        assert!(back.eval(t).dist(n.eval(t)) < 1e-12, "at {t}");
    }
}

#[test]
fn a_closed_nurbs_with_unequal_end_weights_is_turned_to_start_where_its_edge_does() {
    // The unit circle in four quarter arcs, the last arc's weights (1, w, 1) taken to
    // (1, w·λ, λ²): the same arc, run at another rate, so the circle ends on a weight of λ².
    let (w, lambda) = (std::f64::consts::FRAC_1_SQRT_2, 2.0);
    let square = [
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
    let ctrl: Vec<Vec3> = square.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect();
    let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w * lambda, lambda * lambda];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let n = crate::geom::NurbsCurve::new(2, knots, ctrl, Some(weights)).unwrap();
    let curve = Curve::Nurbs(Box::new(n.clone()));
    let turned = super::write::turn_from(&curve, (0.5, 4.5)).expect("past the end");
    let back =
        crate::geom::NurbsCurve::new(turned.degree, turned.knots, turned.ctrl, turned.weights)
            .unwrap();
    for i in 0..=64 {
        let t = 0.5 + 4.0 * i as f64 / 64.0;
        let p = back.eval(t);
        assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-14 && p.z == 0.0, "at {t}");
        assert!(p.dist(n.eval(t)) < 1e-14, "at {t}");
    }
}

#[test]
fn whole_closed_spline_solids_are_written_inside_their_surfaces() {
    // Uncut, each closed side is one face round its seam: in its surface's own turn, and with no
    // surface written anew.
    let tall = extrude(
        &cam(Vec2::new(1.0, -2.0), 10.0, 0.7),
        &Frame::WORLD,
        4.0,
        "cam",
    )
    .unwrap();
    let ring = revolve(
        &cam(Vec2::new(20.0, 0.0), 3.0, 2.0),
        &xz(),
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "r",
    )
    .unwrap();
    let sections: Vec<crate::loft::Section> = (0..3)
        .map(|i| crate::loft::Section {
            profile: cam(Vec2::ZERO, 8.0 + i as f64, 0.4 * i as f64),
            frame: Frame::new(Vec3::new(0.0, 0.0, 5.0 * i as f64), Vec3::Z, Vec3::X).unwrap(),
        })
        .collect();
    let loft = crate::loft::loft(&sections, false, "l").unwrap();
    for b in [tall, ring, loft] {
        let (ended, rebased) = assert_within_step_domains(&b);
        assert!(ended > 0);
        assert_eq!(rebased, 0);
        round_trip(&b);
    }
}

#[test]
fn a_hole_on_the_join_of_a_face_across_it_is_written_inside_its_surface() {
    // The halves whose sides run across their surfaces' joins, each drilled right on the join: a
    // rod along x through the cam's and the loft's side, and one along z through the ring's tube.
    // The hole's loop lies across the join too, inside the face's own.
    let core = extrude(
        &Profile::circle(Vec2::ZERO, 40.0),
        &Frame::new(Vec3::new(0.0, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap(),
        20.0,
        "core",
    )
    .unwrap();
    let rod = |frame: Frame, d: f64| {
        extrude(&Profile::circle(Vec2::ZERO, d), &frame, 60.0, "rod").unwrap()
    };
    let along_x = Frame::new(Vec3::new(-30.0, 0.0, 2.0), Vec3::X, Vec3::Y).unwrap();
    let tall = extrude(&cam(Vec2::ZERO, 10.0, 0.0), &Frame::WORLD, 4.0, "cam").unwrap();
    let sections: Vec<crate::loft::Section> = (0..2)
        .map(|i| crate::loft::Section {
            profile: cam(Vec2::ZERO, 8.0 + 2.0 * i as f64, 0.0),
            frame: Frame::new(Vec3::new(0.0, 0.0, 4.0 * i as f64), Vec3::Z, Vec3::X).unwrap(),
        })
        .collect();
    let loft = crate::loft::loft(&sections, false, "l").unwrap();
    let ring = revolve(
        &cam(Vec2::new(20.0, 0.0), 3.0, 0.0),
        &xz(),
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "r",
    )
    .unwrap();
    let along_z = Frame::new(Vec3::new(23.6, 0.0, -30.0), Vec3::Z, Vec3::X).unwrap();
    let outer = boolean::difference(&ring, &core).unwrap();
    for b in [
        boolean::difference(&half(&tall, 1.0), &rod(along_x, 2.0)).unwrap(),
        boolean::difference(&half(&loft, 1.0), &rod(along_x, 2.0)).unwrap(),
        boolean::difference(&outer, &rod(along_z, 1.0)).unwrap(),
    ] {
        assert_eq!(assert_within_step_domains(&b), (1, 1));
        round_trip(&b);
    }
}

#[test]
fn a_piece_across_both_of_a_rings_joins_is_written_inside_its_surface() {
    // A block over the ring's outer side round where both its angle and its tube's turn start,
    // so the piece of the tube it keeps runs across both.
    let ring = revolve(
        &cam(Vec2::new(20.0, 0.0), 3.0, 0.0),
        &xz(),
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "r",
    )
    .unwrap();
    let b =
        boolean::intersection(&ring, &block("k", [20.5, -6.0, -10.0], [30.0, 6.0, 10.0])).unwrap();
    assert_eq!(assert_within_step_domains(&b), (1, 1));
    round_trip(&b);
}

#[test]
fn an_assembly_writes_each_part_on_its_own_surfaces() {
    // A part with a face across its surface's join, then another: the second's faces are written
    // on their own surfaces, not on the first's turned one, and both come back whole.
    use super::{Instance, Part, write_assembly};
    let tall = extrude(&cam(Vec2::ZERO, 10.0, 0.0), &Frame::WORLD, 4.0, "cam").unwrap();
    let cam_half = half(&tall, 1.0);
    let sections: Vec<crate::loft::Section> = (0..2)
        .map(|i| crate::loft::Section {
            profile: cam(Vec2::ZERO, 8.0 + 2.0 * i as f64, 0.0),
            frame: Frame::new(Vec3::new(0.0, 0.0, 6.0 * i as f64), Vec3::Z, Vec3::X).unwrap(),
        })
        .collect();
    let loft_half = half(&crate::loft::loft(&sections, false, "l").unwrap(), 1.0);
    let blk = block("blk", [0.0, 0.0, 0.0], [10.0, 4.0, 3.0]);
    let count = |t: &str, k: &str| t.matches(k).count();
    for (x, y) in [
        (&cam_half, &blk),
        (&blk, &cam_half),
        (&cam_half, &loft_half),
    ] {
        let (alone_x, alone_y) = (write(x, "x").unwrap(), write(y, "y").unwrap());
        let parts = [Part::new("x", x, None), Part::new("y", y, None)];
        let at = crate::math::Transform::translation(Vec3::new(100.0, 0.0, 0.0));
        let instances = [
            Instance::new("i", 0, crate::math::Transform::IDENTITY),
            Instance::new("j", 1, at),
        ];
        let both = write_assembly("a", &parts, &instances).unwrap();
        for k in [
            "PLANE(",
            "SURFACE_OF_LINEAR_EXTRUSION(",
            "PCURVE(",
            "ADVANCED_FACE(",
        ] {
            assert_eq!(
                count(&both, k),
                count(&alone_x, k) + count(&alone_y, k),
                "{k}"
            );
        }
        let back = read(both.as_bytes(), "imp").unwrap();
        assert!(back.rejected.is_empty(), "{:?}", back.rejected);
        assert!(check::check(&back.brep).is_empty());
        let want = measure::volume(x) + measure::volume(y);
        assert!((measure::volume(&back.brep) - want).abs() <= 1e-9 * want);
    }
}

#[test]
fn a_loft_to_a_point_from_a_closed_spline_is_written_across_its_pole() {
    // Its side is closed along `u` and meets the point in a pole, whose line crosses the closed
    // direction in the parameter plane: the loop runs along it and closes.
    let sections = vec![crate::loft::Section {
        profile: cam(Vec2::ZERO, 8.0, 0.0),
        frame: Frame::WORLD,
    }];
    for ruled in [false, true] {
        let apex = Vec3::new(0.0, 0.0, 9.0);
        let b = crate::loft::loft_to_point(&sections, apex, ruled, "l").unwrap();
        assert!(assert_within_step_domains(&b).0 > 0);
        round_trip(&b);
    }
}

/// A file of a solid whose one face is a rational spline surface closed along `u`, with a pole at
/// each end of `v` and one seam: a circle of radius 2 turned along a parabola from (0, 0, −1) to
/// (0, 0, 1) through the circle, so the solid is the revolution of ρ = 1 − z².
fn lemon_text() -> String {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (2.0, 0.0),
        (2.0, 2.0),
        (0.0, 2.0),
        (-2.0, 2.0),
        (-2.0, 0.0),
        (-2.0, -2.0),
        (0.0, -2.0),
        (2.0, -2.0),
        (2.0, 0.0),
    ];
    let mut t = String::from(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n",
    );
    t += "#1=CARTESIAN_POINT('',(0.,0.,-1.));\n#2=CARTESIAN_POINT('',(0.,0.,1.));\n";
    for (i, (x, y)) in ring.iter().enumerate() {
        t += &format!("#{}=CARTESIAN_POINT('',({x:?},{y:?},0.));\n", 10 + i);
    }
    let net: Vec<String> = (0..9).map(|i| format!("(#1,#{},#2)", 10 + i)).collect();
    let ws: Vec<String> = (0..9)
        .map(|i| {
            let x = if i % 2 == 0 { 1.0 } else { w };
            format!("({x:?},{x:?},{x:?})")
        })
        .collect();
    t += &format!(
        "#30=(BOUNDED_SURFACE() B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.) \
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,3),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.) \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) \
         REPRESENTATION_ITEM('') SURFACE());\n",
        net.join(","),
        ws.join(",")
    );
    t += "#31=B_SPLINE_CURVE_WITH_KNOTS('',2,(#1,#10,#2),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),\
          .UNSPECIFIED.);\n";
    t += "#32=VERTEX_POINT('',#1);\n#33=VERTEX_POINT('',#2);\n";
    t += "#34=EDGE_CURVE('',#32,#33,#31,.T.);\n";
    t += "#35=ORIENTED_EDGE('',*,*,#34,.T.);\n#36=ORIENTED_EDGE('',*,*,#34,.F.);\n";
    t += "#37=EDGE_LOOP('',(#35,#36));\n#38=FACE_OUTER_BOUND('',#37,.T.);\n";
    t += "#39=ADVANCED_FACE('',(#38),#30,.T.);\n#40=CLOSED_SHELL('',(#39));\n";
    t += "#41=MANIFOLD_SOLID_BREP('',#40);\n";
    t += "#50=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n";
    t += "#51=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n";
    t += "#52=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());\n";
    t += "#53=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#50,'distance_accuracy_value',\
          '');\n";
    t += "#54=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#53)) \
          GLOBAL_UNIT_ASSIGNED_CONTEXT((#50,#51,#52)) REPRESENTATION_CONTEXT('','3D'));\n";
    t += "#55=ADVANCED_BREP_SHAPE_REPRESENTATION('lemon',(#41),#54);\n";
    t += "ENDSEC;\nEND-ISO-10303-21;\n";
    t
}

#[test]
fn a_face_between_two_poles_keeps_its_seam_a_period_apart() {
    // Volume π∫(1 − z²)² dz over −1..1, 16π/15; its seam's two pcurves a turn of `u` apart.
    let imp = read(lemon_text().as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let b = imp.brep;
    let want = 16.0 * PI / 15.0;
    assert!((measure::volume(&b) - want).abs() <= 1e-9 * want);
    assert!(assert_within_step_domains(&b).0 > 0);
    round_trip(&b);
}

#[test]
fn a_face_that_fits_no_one_turn_is_written_as_the_kernel_has_it() {
    // A ring with a cam for its tube, less a slab tilted through it: one face runs a whole turn
    // of the tube and on past its seam, which no one turn of the tube's curve holds. It is kept on
    // the surface as it is, without pcurves, as before, and reads back whole.
    let ring = revolve(
        &cam(Vec2::new(20.0, 0.0), 3.0, 0.0),
        &xz(),
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "r",
    )
    .unwrap();
    let (tilt, turn) = (0.21f64, 2.2f64);
    let z = Vec3::new(tilt.sin() * turn.cos(), tilt.sin() * turn.sin(), tilt.cos());
    let frame = Frame::new(Vec3::new(0.0, 0.0, 0.3), z, Vec3::Y.cross(z)).unwrap();
    let slab = extrude(
        &Profile::rect(Vec2::ZERO, 300.0, 300.0),
        &frame,
        100.0,
        "cut",
    )
    .unwrap();
    let b = boolean::difference(&ring, &slab).unwrap();
    assert!(check::check(&b).is_empty());
    let kept = b
        .face_ids()
        .filter(|&f| super::write::face_form(&b, f).kept)
        .count();
    assert_eq!(kept, 1);
    round_trip(&b);
}

#[test]
fn a_cut_spline_face_s_trimmed_edges_are_placed_within_their_pcurves() {
    // A lofted cam cut by planes along x and then across z, so its intersection edges start part
    // way along their pcurves: each stretch the writer bounds lies within its pcurve's domain.
    let sections: Vec<crate::loft::Section> = (0..3)
        .map(|i| crate::loft::Section {
            profile: cam(Vec2::ZERO, 8.0 + 2.0 * i as f64, 0.0),
            frame: Frame::new(Vec3::new(0.0, 0.0, 3.0 * i as f64), Vec3::Z, Vec3::X).unwrap(),
        })
        .collect();
    let loft = crate::loft::loft(&sections, false, "l").unwrap();
    let mut written = 0;
    for off in [-4.0, -0.93, 2.4] {
        let first = boolean::difference(
            &loft,
            &block("x", [off, -100.0, -100.0], [off + 100.0, 100.0, 100.0]),
        )
        .unwrap();
        for zc in [1.31, 2.53, 4.97] {
            let b = boolean::difference(
                &first,
                &block("z", [-100.0, -100.0, zc], [100.0, 100.0, 100.0]),
            )
            .unwrap();
            assert!(check::check(&b).is_empty());
            assert_within_step_domains(&b);
            write(&b, "p").unwrap();
            written += 1;
        }
    }
    assert_eq!(written, 9);
}

#[test]
fn a_spline_whose_kind_implies_its_knots_has_them() {
    let knots = |kind: &str, degree: usize, n: usize| {
        super::geometry::implied_knots(0, kind, degree, n).unwrap()
    };
    assert_eq!(
        knots("UNIFORM_CURVE", 2, 5),
        [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
    );
    assert_eq!(
        knots("QUASI_UNIFORM_CURVE", 2, 5),
        [0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]
    );
    assert_eq!(
        knots("BEZIER_SURFACE", 2, 5),
        [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]
    );
    assert_eq!(knots("QUASI_UNIFORM_CURVE", 1, 2), [0.0, 0.0, 1.0, 1.0]);
    assert!(super::geometry::implied_knots(0, "BEZIER_CURVE", 2, 4).is_err());
    assert!(super::geometry::implied_knots(0, "UNIFORM_CURVE", 3, 3).is_err());
    assert!(super::geometry::implied_knots(0, "B_SPLINE_CURVE", 2, 5).is_err());
}

#[test]
fn quadratic_splines_whose_kind_implies_their_knots_pass_through_their_closed_form_points() {
    let points = "#1=CARTESIAN_POINT('',(0.,0.,0.));#2=CARTESIAN_POINT('',(1.,0.,0.));\
                  #3=CARTESIAN_POINT('',(2.,2.,0.));#4=CARTESIAN_POINT('',(4.,1.,0.));\
                  #5=CARTESIAN_POINT('',(5.,3.,1.));#6=CARTESIAN_POINT('',(0.,1.,0.));\
                  #7=CARTESIAN_POINT('',(1.,1.,4.));#8=CARTESIAN_POINT('',(2.,1.,0.));\
                  #9=CARTESIAN_POINT('',(0.,2.,0.));#10=CARTESIAN_POINT('',(2.,0.,0.));\
                  #16=CARTESIAN_POINT('',(1.,2.,0.));";
    let curves = "#11=UNIFORM_CURVE('',2,(#1,#2,#3,#4,#5),.UNSPECIFIED.,.F.,.F.);\
                  #12=QUASI_UNIFORM_CURVE('',2,(#1,#2,#3,#4,#5),.UNSPECIFIED.,.F.,.F.);\
                  #13=BEZIER_CURVE('',2,(#1,#2,#3,#4,#5),.UNSPECIFIED.,.F.,.F.);";
    // A 3 × 3 net on the grid (i, j, 0) with its middle point raised to z = 4.
    let net = "((#1,#6,#9),(#2,#7,#16),(#10,#8,#3))";
    let surfaces = format!(
        "#14=UNIFORM_SURFACE('',2,2,{net},.UNSPECIFIED.,.F.,.F.,.F.);\
         #15=QUASI_UNIFORM_SURFACE('',2,2,{net},.UNSPECIFIED.,.F.,.F.,.F.);"
    );
    let text =
        format!("ISO-10303-21;\nDATA;\n{points}{curves}{surfaces}ENDSEC;\nEND-ISO-10303-21;\n");
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let mut g = super::geometry::Geometry::new(&file);
    let at =
        |c: &Curve, t: f64, p: Vec3| assert!(c.eval(t).dist(p) < 1e-14, "{t}: {:?}", c.eval(t));
    // Uniform: a span starts halfway between its first two control points, and its middle lies at
    // (P0 + 6 P1 + P2) / 8.
    let uniform = g.curve(11).unwrap();
    assert_eq!(uniform.domain(), (0.0, 3.0));
    at(&uniform, 0.0, Vec3::new(0.5, 0.0, 0.0));
    at(&uniform, 0.5, Vec3::new(1.0, 0.25, 0.0));
    at(&uniform, 3.0, Vec3::new(4.5, 2.0, 0.5));
    let quasi = g.curve(12).unwrap();
    assert_eq!(quasi.domain(), (0.0, 3.0));
    at(&quasi, 0.0, Vec3::new(0.0, 0.0, 0.0));
    at(&quasi, 3.0, Vec3::new(5.0, 3.0, 1.0));
    // Bézier: two pieces joined at P2, the first's middle at (P0 + 2 P1 + P2) / 4.
    let bezier = g.curve(13).unwrap();
    assert_eq!(bezier.domain(), (0.0, 2.0));
    at(&bezier, 0.5, Vec3::new(1.0, 0.5, 0.0));
    at(&bezier, 1.0, Vec3::new(2.0, 2.0, 0.0));
    at(&bezier, 2.0, Vec3::new(5.0, 3.0, 1.0));
    // A uniform net of one span starts at the mean of its first 2 × 2 points; a quasi-uniform one
    // of one span is a Bézier patch, through its corner and, in the middle, a quarter of z = 4.
    let uniform = g.surface(14).unwrap();
    assert!(uniform.eval(0.0, 0.0).dist(Vec3::new(0.5, 0.5, 1.0)) < 1e-14);
    let quasi = g.surface(15).unwrap();
    assert!(quasi.eval(0.0, 0.0).dist(Vec3::new(0.0, 0.0, 0.0)) < 1e-14);
    assert!(quasi.eval(0.5, 0.5).dist(Vec3::new(1.0, 1.0, 1.0)) < 1e-14);
}

#[test]
fn a_face_round_more_than_a_turn_of_its_surface_is_written_as_two_within_one_each() {
    // A torus tumbled about two lines at once: turned a quarter as far as it rolls about the
    // upright line through (2, 0, 0), and rolled back about the line through (0, ½, ½) along x,
    // over ±75°. The side of the swept tube is one face round the tube, cut open along an aslant
    // seam where an end cap meets it, and spans more than a turn of the tube's closed direction:
    // no one turn of the surface, as STEP writes it, holds it. It is written as two pieces cut
    // along a parameter line where each lies within a turn, and reads back as the same solid with
    // and without pcurves.
    use crate::sweep::{Motion, solid};
    let roll = 75f64.to_radians();
    let motion = Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: -0.25 * roll,
            to: 0.25 * roll,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, 0.5, 0.5),
            axis: Vec3::X,
            from: roll,
            to: -roll,
        }),
    );
    let ring = crate::primitive::torus(
        &Frame::WORLD.translated(Vec3::new(3.0, 0.0, 2.0)),
        1.0,
        0.5,
        "ring",
    )
    .unwrap();
    let b = solid(&ring, &motion, "tumble").unwrap();
    assert!(check::check(&b).is_empty());
    let (pieces, of) = super::turns::within_turns(&b).expect("a face cut");
    assert!(pieces.face_count() > b.face_count());
    assert_eq!(of.len(), pieces.face_count());
    for g in pieces.face_ids() {
        // Each piece named as the face it is cut from, and within one turn of its surface.
        assert_eq!(pieces.face(g).names, b.face(of[g.index()]).names);
        assert!(!super::write::face_form(&pieces, g).kept);
    }
    assert_within_step_domains(&pieces);
    for (got, want) in [
        (measure::volume(&pieces), measure::volume(&b)),
        (measure::area(&pieces), measure::area(&b)),
    ] {
        assert!((got - want).abs() <= 1e-12 * want, "{got} vs {want}");
    }
    let bare = write_with(&b, "part", &WriteOptions::default().pcurves(false)).unwrap();
    assert_eq!(instances(&bare, "ADVANCED_FACE"), pieces.face_count());
    // The faces written, each piece as the face it is cut from.
    let (text, mut faces) = super::write_faces(&b, "part").unwrap();
    let mut want = of.clone();
    faces.sort();
    want.sort();
    assert_eq!(faces, want);
    round_trip_written(&b, &bare, &text);
}

#[test]
fn a_solid_cut_for_writing_then_renamed_writes_its_new_names() {
    use crate::sweep::{Motion, solid};
    use crate::topo::FaceName;

    let build = || {
        let roll = 75f64.to_radians();
        let motion = Motion::Then(
            Box::new(Motion::Turn {
                origin: Vec3::new(2.0, 0.0, 0.0),
                axis: Vec3::Z,
                from: -0.25 * roll,
                to: 0.25 * roll,
            }),
            Box::new(Motion::Turn {
                origin: Vec3::new(0.0, 0.5, 0.5),
                axis: Vec3::X,
                from: roll,
                to: -roll,
            }),
        );
        let ring = crate::primitive::torus(
            &Frame::WORLD.translated(Vec3::new(3.0, 0.0, 2.0)),
            1.0,
            0.5,
            "ring",
        )
        .unwrap();
        solid(&ring, &motion, "tumble").unwrap()
    };

    let rename = |b: &mut Brep| {
        b.rename_faces(|n| [FaceName::new(format!("renamed_{}", n.feature), &n.face)]);
    };

    // Write once so the arena memo is populated, then rename both a clone (which shares the memo)
    // and the original solid in place.
    let mut b = build();
    let opts = WriteOptions::default().pcurves(false);
    let _first = write_with(&b, "part", &opts).unwrap();

    let mut cloned = b.clone();
    rename(&mut cloned);
    let after_clone_rename = write_with(&cloned, "part", &opts).unwrap();

    rename(&mut b);
    let after_inplace_rename = write_with(&b, "part", &opts).unwrap();

    let mut fresh = build();
    rename(&mut fresh);
    let fresh_renamed = write_with(&fresh, "part", &opts).unwrap();

    let want = fresh_renamed.matches("renamed_").count();
    assert!(want > 0, "expected renamed faces in STEP output");
    assert_eq!(after_clone_rename.matches("renamed_").count(), want);
    assert_eq!(after_inplace_rename.matches("renamed_").count(), want);
    assert!(
        after_clone_rename == fresh_renamed,
        "a write after clone + rename_faces differs from a write of a freshly renamed solid"
    );
    assert!(
        after_inplace_rename == fresh_renamed,
        "a write after rename_faces differs from a write of a freshly renamed solid"
    );

    // Direct set_face_names must also be reflected by within_turns.
    let f0 = b.face_ids().next().unwrap();
    let custom: std::collections::BTreeSet<_> = [FaceName::new("custom", "face")].into();
    b.set_face_names(f0, custom.clone());
    let (pieces, of) = super::turns::within_turns(&b).expect("a face cut");
    for (g, &src) in pieces.face_ids().zip(&of) {
        if src == f0 {
            assert_eq!(pieces.face(g).names, custom);
        } else {
            assert_eq!(pieces.face(g).names, b.face(src).names);
        }
    }
}

/// `text`, written without pcurves, with each edge's line and each face's plane given in a form
/// whose kind implies its knots, the kinds taken in turn: a line as the degree-1 spline between its
/// edge's ends, a plane as the bilinear patch over a square of side 200 about its origin.
fn with_implied_knots(text: &str) -> String {
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let point = |r: u64| -> Vec3 {
        let p = file.get(r).unwrap().part("CARTESIAN_POINT").unwrap()[1]
            .as_list()
            .unwrap();
        Vec3::new(
            p[0].as_f64().unwrap(),
            p[1].as_f64().unwrap(),
            p[2].as_f64().unwrap(),
        )
    };
    let dir = |r: u64| -> Vec3 {
        let d = file.get(r).unwrap().part("DIRECTION").unwrap()[1]
            .as_list()
            .unwrap();
        Vec3::new(
            d[0].as_f64().unwrap(),
            d[1].as_f64().unwrap(),
            d[2].as_f64().unwrap(),
        )
    };
    let id_of = |l: &str| l.strip_prefix('#')?.split('=').next()?.parse::<u64>().ok();
    let mut next = text.lines().filter_map(id_of).max().unwrap() + 1;
    let mut added = String::new();
    let mut new_point = |q: Vec3, added: &mut String| {
        let id = next;
        next += 1;
        *added += &format!(
            "#{id}=CARTESIAN_POINT('',({:?},{:?},{:?}));\n",
            q.x, q.y, q.z
        );
        id
    };
    // Each line's edge, by the line's id: its two vertices' points.
    let mut ends: crate::hash::HashMap<u64, (u64, u64)> = Default::default();
    for line in text.lines() {
        let Some(id) = id_of(line) else { continue };
        let Some(e) = file.get(id).and_then(|e| e.part("EDGE_CURVE")) else {
            continue;
        };
        let vertex = |k: usize| {
            let v = e[k].as_ref().unwrap();
            file.get(v).unwrap().part("VERTEX_POINT").unwrap()[1]
                .as_ref()
                .unwrap()
        };
        let geometry = e[3].as_ref().unwrap();
        if e[4].as_bool() == Some(true) {
            ends.insert(geometry, (vertex(1), vertex(2)));
        } else {
            ends.insert(geometry, (vertex(2), vertex(1)));
        }
    }
    let curves = [
        "UNIFORM_CURVE",
        "QUASI_UNIFORM_CURVE",
        "BEZIER_CURVE",
        "RATIONAL",
    ];
    let surfaces = ["UNIFORM_SURFACE", "QUASI_UNIFORM_SURFACE", "BEZIER_SURFACE"];
    let (mut nc, mut ns) = (0, 0);
    let mut out = Vec::new();
    for line in text.lines() {
        let id = id_of(line);
        let e = id.and_then(|id| file.get(id));
        if let (Some(id), Some(_)) = (id, e.and_then(|e| e.part("LINE"))) {
            let (a, b) = ends[&id];
            let kind = curves[nc % curves.len()];
            nc += 1;
            out.push(if kind == "RATIONAL" {
                format!(
                    "#{id}=(BOUNDED_CURVE() B_SPLINE_CURVE(1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.) \
                     CURVE() GEOMETRIC_REPRESENTATION_ITEM() QUASI_UNIFORM_CURVE() \
                     RATIONAL_B_SPLINE_CURVE((2.,2.)) REPRESENTATION_ITEM(''));"
                )
            } else {
                format!("#{id}={kind}('',1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.);")
            });
            continue;
        }
        if let (Some(id), Some(p)) = (id, e.and_then(|e| e.part("PLANE"))) {
            let place = file.get(p[1].as_ref().unwrap()).unwrap();
            let axes = place.part("AXIS2_PLACEMENT_3D").unwrap();
            let o = point(axes[1].as_ref().unwrap());
            let z = dir(axes[2].as_ref().unwrap());
            let x = dir(axes[3].as_ref().unwrap());
            let y = z.cross(x);
            let mut net = Vec::new();
            for i in [-100.0, 100.0] {
                let row: Vec<String> = [-100.0, 100.0]
                    .iter()
                    .map(|&j| format!("#{}", new_point(o + x * i + y * j, &mut added)))
                    .collect();
                net.push(format!("({})", row.join(",")));
            }
            let kind = surfaces[ns % surfaces.len()];
            ns += 1;
            out.push(format!(
                "#{id}={kind}('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.);",
                net.join(",")
            ));
            continue;
        }
        out.push(line.to_string());
    }
    assert!(nc >= curves.len() && ns >= surfaces.len());
    out.join("\n")
        .replace("ENDSEC;\nEND-ISO", &format!("{added}ENDSEC;\nEND-ISO"))
}

#[test]
fn splines_whose_kind_implies_their_knots_are_read() {
    // The block's every edge and face, in turn uniform, quasi-uniform, Bézier and rational: the
    // same block, 10 by 6 by 3, read back.
    let b = block("blk", [0.0, 0.0, 0.0], [10.0, 6.0, 3.0]);
    let text = write_with(&b, "blk", &WriteOptions::default().pcurves(false)).unwrap();
    let implied = with_implied_knots(&text);
    for kind in [
        "UNIFORM_CURVE(",
        "QUASI_UNIFORM_SURFACE(",
        "BEZIER_CURVE(",
        "QUASI_UNIFORM_CURVE()",
    ] {
        assert!(implied.contains(kind), "{kind}");
    }
    let read_back = read(implied.as_bytes(), "imp").unwrap();
    assert!(read_back.rejected.is_empty(), "{:?}", read_back.rejected);
    let c = read_back.brep;
    assert!(check::check(&c).is_empty(), "{:?}", check::check(&c));
    assert_eq!(c.face_count(), 6);
    assert!((measure::volume(&c) - 180.0).abs() <= 1e-9 * 180.0);
    assert!((measure::area(&c) - 2.0 * (60.0 + 30.0 + 18.0)).abs() <= 1e-9 * 216.0);
}

/// `text` with the placement of each `CONICAL_SURFACE` moved onto its other nappe: the same apex,
/// the axis turned over, and the origin as far past the apex as it was before it, so the cone is
/// the same point set and the face on it lies on the nappe the new placement calls far.
fn cones_from_their_far_nappes(text: &str) -> String {
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let ids = text
        .lines()
        .filter_map(|l| l.strip_prefix('#')?.split('=').next()?.parse::<u64>().ok());
    let mut next = ids.max().unwrap() + 1;
    let mut added = String::new();
    let mut out = text.to_string();
    for line in text.lines() {
        let Some((id, body)) = line.strip_prefix('#').and_then(|l| l.split_once('=')) else {
            continue;
        };
        let Some(args) = body.strip_prefix("CONICAL_SURFACE('',#") else {
            continue;
        };
        let place: u64 = args.split(',').next().unwrap().parse().unwrap();
        let cone = file
            .get(id.parse().unwrap())
            .unwrap()
            .part("CONICAL_SURFACE")
            .unwrap();
        let (radius, half_angle) = (cone[2].as_f64().unwrap(), cone[3].as_f64().unwrap());
        let axes = file
            .get(place)
            .unwrap()
            .part("AXIS2_PLACEMENT_3D")
            .unwrap()
            .to_vec();
        let point = |r: u64| -> Vec3 {
            let p = file.get(r).unwrap().part("CARTESIAN_POINT").unwrap()[1]
                .as_list()
                .unwrap();
            Vec3::new(
                p[0].as_f64().unwrap(),
                p[1].as_f64().unwrap(),
                p[2].as_f64().unwrap(),
            )
        };
        let dir = |r: u64| -> Vec3 {
            let d = file.get(r).unwrap().part("DIRECTION").unwrap()[1]
                .as_list()
                .unwrap();
            Vec3::new(
                d[0].as_f64().unwrap(),
                d[1].as_f64().unwrap(),
                d[2].as_f64().unwrap(),
            )
        };
        let (o, z) = (
            point(axes[1].as_ref().unwrap()),
            dir(axes[2].as_ref().unwrap()),
        );
        let x = axes[3].as_ref().unwrap();
        let apex = o - z * (radius / half_angle.tan());
        let o2 = apex * 2.0 - o;
        let (p, d, a) = (next, next + 1, next + 2);
        next += 3;
        added += &format!(
            "#{p}=CARTESIAN_POINT('',({:?},{:?},{:?}));\n#{d}=DIRECTION('',({:?},{:?},{:?}));\n\
             #{a}=AXIS2_PLACEMENT_3D('',#{p},#{d},#{x});\n",
            o2.x, o2.y, o2.z, -z.x, -z.y, -z.z
        );
        out = out.replace(
            &format!("#{id}=CONICAL_SURFACE('',#{place},"),
            &format!("#{id}=CONICAL_SURFACE('',#{a},"),
        );
    }
    out.replace("ENDSEC;\nEND-ISO", &format!("{added}ENDSEC;\nEND-ISO"))
}

#[test]
fn a_face_on_the_far_nappe_of_its_cone_is_read_and_cut() {
    // A frustum of radii 6 and 3 and height 5, its cone written about the other nappe: its volume,
    // 105π, read back, and 100π once bored through by a coaxial rod of radius 1.
    let pts: Vec<Vec2> = [(0.0, 0.0), (6.0, 0.0), (3.0, 5.0), (0.0, 5.0)]
        .iter()
        .map(|&(x, y)| Vec2::new(x, y))
        .collect();
    let p = Profile::polygon(&pts, &["a", "b", "c", "d"]);
    let frustum = revolve(&p, &xz(), Vec3::ZERO, Vec3::Z, TAU, "f").unwrap();
    for pcurves in [true, false] {
        let text = write_with(&frustum, "f", &WriteOptions::default().pcurves(pcurves)).unwrap();
        let far = cones_from_their_far_nappes(&text);
        assert_ne!(far, text);
        let read_back = read(far.as_bytes(), "far").unwrap();
        assert!(read_back.rejected.is_empty(), "{:?}", read_back.rejected);
        // Read whole, and sewn from its faces alone.
        for b in [read_back.brep, super::sew(far.as_bytes(), 1e-6).unwrap()] {
            assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
            assert!((measure::volume(&b) - 105.0 * PI).abs() <= 1e-9 * 105.0 * PI);
            let rod = extrude(
                &Profile::circle(Vec2::ZERO, 2.0),
                &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
                7.0,
                "rod",
            )
            .unwrap();
            let bored = boolean::difference(&b, &rod).unwrap();
            assert!(check::check(&bored).is_empty());
            assert!((measure::volume(&bored) - 100.0 * PI).abs() <= 1e-9 * 100.0 * PI);
            // A coaxial rod of radius 4 cuts the cone face itself, at the height 10/3 where the
            // frustum's radius 6 − 0.6·z is 4: what is left is π times the integral of
            // (6 − 0.6·z)² − 16 up to there, 280π/9.
            let rod = extrude(
                &Profile::circle(Vec2::ZERO, 8.0),
                &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
                7.0,
                "rod",
            )
            .unwrap();
            let ring = boolean::difference(&b, &rod).unwrap();
            assert!(check::check(&ring).is_empty());
            let want = 280.0 * PI / 9.0;
            assert!((measure::volume(&ring) - want).abs() <= 1e-9 * want);
            // The plane x = 1 along the axis cuts the cone face in a hyperbola. Each section of
            // what the cut leaves is the disc of radius R = 6 − 0.6·z less its segment past x = 1,
            // R²·acos(1/R) − √(R² − 1), integrated up the height by Simpson's rule.
            let cut = boolean::difference(&b, &block("x", [1.0, -10.0, -1.0], [10.0, 10.0, 6.0]))
                .unwrap();
            assert!(check::check(&cut).is_empty());
            let section = |z: f64| {
                let r = 6.0 - 0.6 * z;
                PI * r * r - (r * r * (1.0 / r).acos() - (r * r - 1.0).sqrt())
            };
            let n = 2000;
            let h = 5.0 / n as f64;
            let simpson: f64 = (0..=n)
                .map(|k| {
                    let w = if k == 0 || k == n {
                        1.0
                    } else if k % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    w * section(k as f64 * h)
                })
                .sum::<f64>()
                * h
                / 3.0;
            assert!((measure::volume(&cut) - simpson).abs() <= 1e-9 * simpson);
        }
    }
}

#[test]
fn an_edge_of_no_length_between_coincident_vertices_is_dropped() {
    // A 10 mm cube whose corner at the origin is written as two vertices at one point, joined by a
    // line edge of length 0 that the faces x = 0 and y = 0 use, one each way. Joined, the two
    // vertices are the cube's corner and the edge is no edge: the cube is read with its 8
    // vertices, 12 edges and 6 faces, volume 1000 and area 600, as the file's own geometry.
    let text = include_bytes!("fixtures/zero-length-edge.step");
    for options in [ReadOptions::default(), ReadOptions::default().strict(true)] {
        let imp = read_with(text, "cube", &options).unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert!(imp.healed.is_empty() && imp.tolerant.is_empty());
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        assert_eq!(
            (b.vertex_ids().count(), b.edge_ids().count(), b.face_count()),
            (8, 12, 6)
        );
        assert!((measure::volume(b) - 1000.0).abs() <= 1e-9 * 1000.0);
        assert!((measure::area(b) - 600.0).abs() <= 1e-9 * 600.0);
    }
    round_trip(&read(text, "cube").unwrap().brep);
}

#[test]
fn a_band_on_a_surface_of_revolution_gets_a_seam() {
    // Tubes between z = 0 and 10 about the z axis whose outer wall is a band bounded by its two
    // rims and no seam; fixtures/band-fixtures.py writes them and works their volumes.
    //
    // The outer wall the revolution of the cubic Bezier r = 10, 13, 13, 10 at z = 10 t round a
    // cylinder of radius 6: π (∫ r² dz − 6² · 10) = 967π. The rims are written as an outer and an
    // inner bound, as two outer bounds, and with their vertices a quarter turn apart. A window a
    // twelfth of a turn wide through the wall between z = 3 and 7 takes (π / 12) ∫₃⁷ (r² − 36) dz:
    // two off the seam's line leave 66967579π / 75000, one across it, from 160° to 190°, leaves
    // 139492579π / 150000. The two through a tube of radii 6 and 10, its outer wall a cylinder,
    // leave 1792π / 3.
    //
    // The outer wall the extrusion of the ellipse of semi-axes 10 and 8 round a cylinder of radius
    // 5: π (80 − 25) · 10 = 550π; with a window from 135° to 225°, across the seam's line,
    // 575π − 320 atan(5/4). The extrusion of a rational circle of radius 10 whose parameter runs
    // over [2, 3]: π (100 − 25) · 10 = 750π; with a window from 170° to 200°, 725π.
    let cases: [(&str, &[u8], f64); 10] = [
        (
            "band",
            include_bytes!("fixtures/revolution-band.step"),
            967.0 * PI,
        ),
        (
            "two outer",
            include_bytes!("fixtures/revolution-band-two-outer.step"),
            967.0 * PI,
        ),
        (
            "apart",
            include_bytes!("fixtures/revolution-band-apart.step"),
            967.0 * PI,
        ),
        (
            "windows",
            include_bytes!("fixtures/revolution-band-windows.step"),
            66967579.0 * PI / 75000.0,
        ),
        (
            "window on the seam",
            include_bytes!("fixtures/revolution-band-window-on-seam.step"),
            139492579.0 * PI / 150000.0,
        ),
        (
            "cylinder",
            include_bytes!("fixtures/cylinder-band-windows.step"),
            1792.0 * PI / 3.0,
        ),
        (
            "extrusion",
            include_bytes!("fixtures/extrusion-band.step"),
            550.0 * PI,
        ),
        (
            "extrusion window",
            include_bytes!("fixtures/extrusion-band-window.step"),
            575.0 * PI - 320.0 * 1.25f64.atan(),
        ),
        (
            "nurbs extrusion",
            include_bytes!("fixtures/extrusion-nurbs-band.step"),
            750.0 * PI,
        ),
        (
            "nurbs extrusion window",
            include_bytes!("fixtures/extrusion-nurbs-band-window.step"),
            725.0 * PI,
        ),
    ];
    for (name, text, volume) in cases {
        let imp = read(text, "tube").unwrap();
        assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{name}: {:?}", check::check(b));
        let v = measure::volume(b);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "{name}: volume {v}, not {volume}"
        );
        round_trip(b);
        // A seam across a window would make the band's boundary overlap itself, which the mesher
        // refuses. Every mesh point lies within the deflection of the boundary, so the mesh's
        // volume is within the area times the deflection of the solid's.
        let linear = 0.01;
        let m = mesh::tessellate(b, &mesh::MeshOptions::within(linear))
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let rep = mesh::report(b, &m, b.solid_ids().next().unwrap());
        assert!(rep.watertight(), "{name}: {rep:?}");
        assert_eq!(rep.degenerate_triangles, 0, "{name}");
        let area = measure::area(b);
        assert!(
            (rep.volume - volume).abs() <= area * linear,
            "{name}: mesh volume {}",
            rep.volume
        );
    }
}

/// The octant x, y, z ≥ 0 of a ball of radius 10 at the origin: three quarter discs and an
/// eighth of the sphere, bounded by three quarter circles, its sphere framed by `axis` and `ref`.
fn octant(axis: [f64; 3], reference: [f64; 3]) -> String {
    let d = |v: [f64; 3]| format!("({:?},{:?},{:?})", v[0], v[1], v[2]);
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(1.,0.,0.));
#3=DIRECTION('',(0.,1.,0.));
#4=DIRECTION('',(0.,0.,1.));
#5=DIRECTION('',(-1.,0.,0.));
#6=DIRECTION('',(0.,-1.,0.));
#7=DIRECTION('',(0.,0.,-1.));
#10=VERTEX_POINT('',#1);
#11=CARTESIAN_POINT('',(10.,0.,0.));
#12=VERTEX_POINT('',#11);
#13=CARTESIAN_POINT('',(0.,10.,0.));
#14=VERTEX_POINT('',#13);
#15=CARTESIAN_POINT('',(0.,0.,10.));
#16=VERTEX_POINT('',#15);
#20=LINE('',#1,#25);
#21=LINE('',#1,#26);
#22=LINE('',#1,#27);
#25=VECTOR('',#2,1.);
#26=VECTOR('',#3,1.);
#27=VECTOR('',#4,1.);
#30=EDGE_CURVE('',#10,#12,#20,.T.);
#31=EDGE_CURVE('',#10,#14,#21,.T.);
#32=EDGE_CURVE('',#10,#16,#22,.T.);
#33=AXIS2_PLACEMENT_3D('',#1,#4,#2);
#34=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#35=AXIS2_PLACEMENT_3D('',#1,#3,#4);
#36=CIRCLE('',#33,10.);
#37=CIRCLE('',#34,10.);
#38=CIRCLE('',#35,10.);
#40=EDGE_CURVE('',#12,#14,#36,.T.);
#41=EDGE_CURVE('',#14,#16,#37,.T.);
#42=EDGE_CURVE('',#16,#12,#38,.T.);
#50=ORIENTED_EDGE('',*,*,#31,.T.);
#51=ORIENTED_EDGE('',*,*,#40,.F.);
#52=ORIENTED_EDGE('',*,*,#30,.F.);
#53=EDGE_LOOP('',(#50,#51,#52));
#54=FACE_OUTER_BOUND('',#53,.T.);
#55=AXIS2_PLACEMENT_3D('',#1,#7,#2);
#56=PLANE('',#55);
#57=ADVANCED_FACE('',(#54),#56,.T.);
#60=ORIENTED_EDGE('',*,*,#32,.T.);
#61=ORIENTED_EDGE('',*,*,#41,.F.);
#62=ORIENTED_EDGE('',*,*,#31,.F.);
#63=EDGE_LOOP('',(#60,#61,#62));
#64=FACE_OUTER_BOUND('',#63,.T.);
#65=AXIS2_PLACEMENT_3D('',#1,#5,#3);
#66=PLANE('',#65);
#67=ADVANCED_FACE('',(#64),#66,.T.);
#70=ORIENTED_EDGE('',*,*,#30,.T.);
#71=ORIENTED_EDGE('',*,*,#42,.F.);
#72=ORIENTED_EDGE('',*,*,#32,.F.);
#73=EDGE_LOOP('',(#70,#71,#72));
#74=FACE_OUTER_BOUND('',#73,.T.);
#75=AXIS2_PLACEMENT_3D('',#1,#6,#4);
#76=PLANE('',#75);
#77=ADVANCED_FACE('',(#74),#76,.T.);
#80=ORIENTED_EDGE('',*,*,#40,.T.);
#81=ORIENTED_EDGE('',*,*,#41,.T.);
#82=ORIENTED_EDGE('',*,*,#42,.T.);
#83=EDGE_LOOP('',(#80,#81,#82));
#84=FACE_OUTER_BOUND('',#83,.T.);
#85=DIRECTION('',{});
#86=DIRECTION('',{});
#87=AXIS2_PLACEMENT_3D('',#1,#85,#86);
#88=SPHERICAL_SURFACE('',#87,10.);
#89=ADVANCED_FACE('',(#84),#88,.T.);
#90=CLOSED_SHELL('',(#57,#67,#77,#89));
#91=MANIFOLD_SOLID_BREP('',#90);",
        d(axis),
        d(reference)
    ))
}

#[test]
fn a_sphere_face_whose_edge_passes_through_a_pole_is_split_there() {
    // An eighth of a ball of radius 10: volume π·10³/6, and area three quarter discs and an eighth
    // of the sphere, 3π·10²/4 + π·10²/2 = 125π. The file frames its sphere five ways: its north
    // pole in the middle of the quarter circle in y = 0, its south pole there, its north pole in
    // the middle of the quarter circle in z = 0, at a corner of the face, and inside the face.
    // Six edges with curves bound the octant. One that passes through a pole between its vertices
    // is split there, at a vertex of its own, for the plane face beside it too: seven. A pole at
    // a corner needs nothing, and one inside the face is reached by a seam: seven again.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let (volume, area) = (1000.0 * PI / 6.0, 125.0 * PI);
    let cases = [
        ([h, 0.0, h], [h, 0.0, -h], 1),
        ([-h, 0.0, -h], [h, 0.0, -h], 1),
        ([h, h, 0.0], [0.0, 0.0, 1.0], 1),
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 0),
        ([1.0, 1.0, 1.0], [1.0, -1.0, 0.0], 1),
    ];
    for (axis, reference, more) in cases {
        let imp = read(octant(axis, reference).as_bytes(), "imp").unwrap();
        assert!(imp.rejected.is_empty(), "{axis:?}: {:?}", imp.rejected);
        let b = imp.brep;
        assert!(
            check::check(&b).is_empty(),
            "{axis:?}: {:?}",
            check::check(&b)
        );
        let (v, a) = (measure::volume(&b), measure::area(&b));
        assert!((v - volume).abs() < 1e-9 * volume, "{axis:?}: volume {v}");
        assert!((a - area).abs() < 1e-9 * area, "{axis:?}: area {a}");
        let edges = b.edge_ids().filter(|&e| b.edge(e).curve.is_some()).count();
        assert_eq!(edges, 6 + more, "{axis:?}");
        round_trip(&b);
    }
}

#[test]
fn a_spline_face_that_stands_still_along_an_end_line_is_no_pole() {
    // A prism of height 4 over the region bounded by the segment O A, O = (0, 0) and A = (10, 0), a
    // cubic Bezier from A to B = (5, 10), and the segment B O. Its side on the Bezier is a spline,
    // cubic in u along the Bezier and linear in v up the prism. Where two end control points of the
    // cubic coincide, the side's u derivative vanishes along the whole end line u = 1 (or u = 0),
    // though that line is the segment up from B (or A), not a point. The side is also written
    // with its u, its v, and both running the other way. The volume is 4 times the region's area,
    // ∮x dy over its polynomial boundary, exact: 230 with the end still, 248 with the start
    // still, 251 for four distinct control points. Where the last three control points coincide
    // the cubic is the segment A B, run as B + s³(A − B) back from B, so the side's second
    // derivative across its end line vanishes too: the triangle O A B, 200, also written cubic in
    // v. The four planar faces are the region top and
    // bottom, 10 × 4 on y = 0, and |OB| × 4 = 20√5 through O and B.
    let cases: [(&str, &[u8], f64); 8] = [
        ("end", include_bytes!("fixtures/still-line-end.step"), 230.0),
        (
            "end, u reversed",
            include_bytes!("fixtures/still-line-end-u.step"),
            230.0,
        ),
        (
            "end, v reversed",
            include_bytes!("fixtures/still-line-end-v.step"),
            230.0,
        ),
        (
            "end, both reversed",
            include_bytes!("fixtures/still-line-end-uv.step"),
            230.0,
        ),
        (
            "start",
            include_bytes!("fixtures/still-line-start.step"),
            248.0,
        ),
        (
            "regular",
            include_bytes!("fixtures/still-line-regular.step"),
            251.0,
        ),
        (
            "three",
            include_bytes!("fixtures/still-line-three.step"),
            200.0,
        ),
        (
            "three, cubic in v",
            include_bytes!("fixtures/still-line-three-t.step"),
            200.0,
        ),
    ];
    for (name, text, volume) in cases {
        // The file agrees with itself exactly: a strict read, which moves nothing, keeps it, and
        // the plain read heals nothing.
        let strict = read_with(text, "prism", &ReadOptions::default().strict(true)).unwrap();
        assert!(strict.rejected.is_empty(), "{name}: {:?}", strict.rejected);
        let imp = read(text, "prism").unwrap();
        assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
        assert!(imp.healed.is_empty(), "{name}: {:?}", imp.healed);
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{name}: {:?}", check::check(b));
        assert_eq!(b.face_count(), 5, "{name}");
        let v = measure::volume(b);
        assert!(
            (v - volume).abs() <= 1e-12 * volume,
            "{name}: volume {v}, not {volume}"
        );
        let mut planar: Vec<f64> = b
            .face_ids()
            .filter(|&f| matches!(b.face(f).surface, Surface::Plane(_)))
            .map(|f| measure::face_area(b, f))
            .collect();
        planar.sort_by(f64::total_cmp);
        let mut expected = [volume / 4.0, volume / 4.0, 40.0, 20.0 * 5f64.sqrt()];
        expected.sort_by(f64::total_cmp);
        assert_eq!(planar.len(), 4, "{name}");
        for (a, e) in planar.iter().zip(expected) {
            assert!(
                (a - e).abs() <= 1e-12 * e,
                "{name}: planar areas {planar:?}, not {expected:?}"
            );
        }
        round_trip(b);
    }
}

#[test]
fn a_face_that_stops_where_its_spline_crosses_itself_is_read() {
    // A wedge under S(u, v) = (u v, u, v²), which passes through itself along the z axis,
    // S(0, v) = S(0, −v), its two sheets parting from the origin, where its map drops rank;
    // fixtures/pinch-fixtures.py writes the files and works their figures. The curved face is S
    // over 0 ≤ u ≤ 4, −2 ≤ v ≤ 2: its loop runs down the axis on one sheet and up it on the other,
    // one edge used twice at two images that meet only at the origin. At height z the wedge is the
    // triangle with corners (0, 0) and (±4√z, 4), so its volume is ∫₀⁴ 16√z dz = 256/3; its lid is
    // a triangle of area 32 and its flat side the segment of a parabola, 128/3.
    //
    // The axis lies inside the surface's domain, on a side of it, and inside it with v written
    // reversed. Followed from the origin, the second use of the axis ran back over the first, and
    // the loop did not close; with v reversed the loop's first point was taken on the wrong sheet
    // and the read gave a solid of another volume, 85.499.
    let cases: [(&str, &[u8]); 3] = [
        ("inside", include_bytes!("fixtures/pinch-wedge.step")),
        ("side", include_bytes!("fixtures/pinch-wedge-side.step")),
        ("turned", include_bytes!("fixtures/pinch-wedge-turned.step")),
    ];
    let volume = 256.0 / 3.0;
    for (name, text) in cases {
        // The file agrees with itself exactly: a strict read, which moves nothing, keeps it, and
        // the plain read heals nothing.
        let strict = read_with(text, "wedge", &ReadOptions::default().strict(true)).unwrap();
        assert!(strict.rejected.is_empty(), "{name}: {:?}", strict.rejected);
        let imp = read(text, "wedge").unwrap();
        assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
        assert!(imp.healed.is_empty(), "{name}: {:?}", imp.healed);
        assert!(imp.tolerant.is_empty(), "{name}: {:?}", imp.tolerant);
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{name}: {:?}", check::check(b));
        assert_eq!(b.face_count(), 3, "{name}");
        let v = measure::volume(b);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "{name}: volume {v}, not {volume}"
        );
        let mut planar: Vec<f64> = b
            .face_ids()
            .filter(|&f| matches!(b.face(f).surface, Surface::Plane(_)))
            .map(|f| measure::face_area(b, f))
            .collect();
        planar.sort_by(f64::total_cmp);
        let expected = [32.0, 128.0 / 3.0];
        assert_eq!(planar.len(), 2, "{name}");
        for (a, e) in planar.iter().zip(expected) {
            assert!(
                (a - e).abs() <= 1e-9 * e,
                "{name}: planar areas {planar:?}, not {expected:?}"
            );
        }
        // The two uses of the axis lie on the two sheets: halfway up, at z = 2, at (0, √2) and
        // (0, −√2).
        let curved = b
            .face_ids()
            .find(|&f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            .expect("the curved face");
        let lp = b.face(curved).loops[0];
        let mids: Vec<Vec2> = b
            .lp(lp)
            .coedges
            .iter()
            .filter(|&&c| {
                b.edge_uses(b.coedge(c).edge)
                    .iter()
                    .all(|&d| b.coedge_face(d) == curved)
            })
            .map(|&c| {
                let (t0, t1) = b.edge(b.coedge(c).edge).range;
                b.coedge_uvs(c, &[0.5 * (t0 + t1)])[0]
            })
            .collect();
        assert_eq!(mids.len(), 2, "{name}");
        for uv in &mids {
            assert!(uv.x.abs() <= 1e-9, "{name}: {mids:?}");
        }
        assert!(
            (mids[0].y * mids[1].y + 2.0).abs() <= 1e-6,
            "{name}: {mids:?}"
        );
    }
}

/// `text`, a file of solids written one after another, as one solid with voids: the first solid's
/// shell is its outer shell, and the shell of each other one, turned by an `ORIENTED_CLOSED_SHELL`
/// as a void's is, one of its voids. The file's representation then lists that solid alone. A file
/// that writes a compound of bodies this way lists as voids bodies that lie outside the outer one.
fn written_as_voids(text: &str) -> (String, Vec<u64>) {
    let solids: Vec<(String, String)> = text
        .lines()
        .filter_map(|l| {
            let (id, rest) = l.split_once("=MANIFOLD_SOLID_BREP('',")?;
            Some((id.to_string(), rest.trim_end_matches(");").to_string()))
        })
        .collect();
    let (first, voids) = solids.split_first().unwrap();
    let listed: Vec<&str> = voids.iter().map(|v| v.0.as_str()).collect();
    let mut out = String::new();
    for l in text.lines() {
        let at = |id: &str| l.starts_with(&format!("{id}="));
        let line = if at(&first.0) {
            format!(
                "{}=BREP_WITH_VOIDS('',{},({}));",
                first.0,
                first.1,
                listed.join(",")
            )
        } else if let Some(v) = voids.iter().find(|v| at(&v.0)) {
            format!("{}=ORIENTED_CLOSED_SHELL('',*,{},.F.);", v.0, v.1)
        } else if l.contains("=ADVANCED_BREP_SHAPE_REPRESENTATION(") {
            let mut l = l.to_string();
            for v in &listed {
                l = l
                    .replace(&format!(",{v},"), ",")
                    .replace(&format!(",{v})"), ")");
            }
            l
        } else {
            l.to_string()
        };
        out.push_str(&line);
        out.push('\n');
    }
    let ids = listed.iter().map(|v| v[1..].parse().unwrap()).collect();
    (out, ids)
}

/// Reads `text` by default and strictly, and asserts each read rejects its one solid, a void of it
/// lying outside its outer shell, naming each of `voids`; and that the file read as one part is
/// an error.
fn void_outside_refused(text: &str, voids: &[u64]) {
    for options in [ReadOptions::default(), ReadOptions::default().strict(true)] {
        let imp = read_with(text.as_bytes(), "imp", &options).unwrap();
        assert_eq!(imp.brep.solid_ids().count(), 0);
        assert!(imp.turned_bounds.is_empty() && imp.healed.is_empty());
        assert_eq!(imp.rejected.len(), 1, "{:?}", imp.rejected);
        let why = &imp.rejected[0];
        assert!(why.contains("outside the outer shell"), "{why}");
        for v in voids {
            assert!(why.contains(&format!("#{v}")), "{why}");
        }
    }
    assert!(matches!(
        super::read_part(text.as_bytes(), "imp"),
        Err(crate::Error::InvalidResult(_))
    ));
}

/// A cube of 10 mm listed as the void of another beside it, touching it along a face or 2 mm
/// apart: neither is a void of the other, so the shells bound no solid and the solid is refused,
/// by a strict read and a lenient one alike.
#[test]
fn voids_outside_the_outer_shell_are_refused() {
    for gap in [0.0, 2.0] {
        let mut b = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        b.append(&block(
            "b",
            [10.0 + gap, 0.0, 0.0],
            [20.0 + gap, 10.0, 10.0],
        ));
        let (text, voids) = written_as_voids(&write(&b, "board").unwrap());
        assert_eq!(instances(&text, "BREP_WITH_VOIDS"), 1);
        assert_eq!(instances(&text, "MANIFOLD_SOLID_BREP"), 0);
        void_outside_refused(&text, &voids);
    }
}

/// Of two voids listed, one inside the outer cube and one beside it: the solid is refused, naming
/// the one beside it. The void inside alone is a solid with a void, as the file means it: the cube
/// of 10 mm less the void of 3 mm, 973 mm³.
#[test]
fn a_void_beside_the_outer_shell_is_refused_and_one_inside_kept() {
    let mut b = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    b.append(&block("v", [3.0, 3.0, 3.0], [6.0, 6.0, 6.0]));
    b.append(&block("b", [10.0, 0.0, 0.0], [20.0, 10.0, 10.0]));
    let (text, voids) = written_as_voids(&write(&b, "board").unwrap());
    void_outside_refused(&text, &voids[1..]);
    let mut c = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    c.append(&block("v", [3.0, 3.0, 3.0], [6.0, 6.0, 6.0]));
    let (text, _) = written_as_voids(&write(&c, "board").unwrap());
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!((measure::volume(&imp.brep) - 973.0).abs() < 1e-9);
    assert_eq!(imp.brep.solid_ids().count(), 1);
}

/// A block listed as the void of a cube it passes through, as one body of a compound may through
/// another: it lies partly outside the cube, so it is no void, and the solid is refused.
#[test]
fn a_void_passing_through_the_outer_shell_is_refused() {
    let mut b = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    b.append(&block("v", [8.0, 3.0, 3.0], [12.0, 6.0, 6.0]));
    let (text, voids) = written_as_voids(&write(&b, "board").unwrap());
    void_outside_refused(&text, &voids);
}

/// Reads `text`, a hand-made solid of torus or sphere faces closed by discs, by default and
/// strictly, and checks it against its closed forms: volume `volume`, area `area`, and the torus
/// or sphere faces whose bound the read turned against the file's flag, by their STEP ids.
fn read_turned(text: &[u8], volume: f64, area: f64, turned: &[u64]) {
    for options in [ReadOptions::default(), ReadOptions::default().strict(true)] {
        let imp = read_with(text, "band", &options).unwrap();
        assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
        assert!(imp.healed.is_empty() && imp.tolerant.is_empty());
        let b = &imp.brep;
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        assert_eq!(b.solid_ids().count(), 1);
        assert!((measure::volume(b) - volume).abs() <= 1e-9 * volume);
        assert!((measure::area(b) - area).abs() <= 1e-9 * area);
        let ids: Vec<u64> = imp.turned_bounds.iter().map(|t| t.face_step_id).collect();
        assert_eq!(ids, turned);
        for t in &imp.turned_bounds {
            assert_eq!((t.index, t.bounds), (0, 1));
            assert!(matches!(
                b.face(t.face).surface,
                Surface::Torus(_) | Surface::Sphere(_)
            ));
        }
        round_trip(b);
    }
}

#[test]
fn a_torus_bound_flagged_against_its_edges_takes_the_sense_its_neighbours_agree_with() {
    // A quarter torus, R = 10 and r = 2 about Z from u = 0 to pi/2, closed by two discs. Its torus
    // face's one loop is listed the way that bounds the quarter band, and flagged .F.: on a closed
    // surface either sense of a loop bounds a region, the band or the rest of the torus, so the
    // flag alone turns the face against both discs across every edge. Read the way the discs
    // agree with, it is the band: volume (pi r^2)(R pi/2) = 20 pi^2, area a quarter of the
    // torus's 4 pi^2 R r plus two discs, 20 pi^2 + 8 pi; the read says it turned face #52's bound.
    let text = include_bytes!("fixtures/torus-bound-against-its-edges.step");
    let (volume, area) = (20.0 * PI * PI, 20.0 * PI * PI + 8.0 * PI);
    read_turned(text, volume, area, &[52]);
    // Flagged .T., or flagged .F. over the loop listed the other way, the file means the same band
    // as it says, and nothing is turned.
    let text = std::str::from_utf8(text).unwrap();
    let agreed = text.replace(
        "#46=FACE_OUTER_BOUND('',#45,.F.)",
        "#46=FACE_OUTER_BOUND('',#45,.T.)",
    );
    read_turned(agreed.as_bytes(), volume, area, &[]);
    let listed_back = text
        .replace(
            "#41=ORIENTED_EDGE('',*,*,#10,.T.)",
            "#41=ORIENTED_EDGE('',*,*,#10,.F.)",
        )
        .replace(
            "#42=ORIENTED_EDGE('',*,*,#22,.T.)",
            "#42=ORIENTED_EDGE('',*,*,#22,.F.)",
        )
        .replace(
            "#43=ORIENTED_EDGE('',*,*,#16,.F.)",
            "#43=ORIENTED_EDGE('',*,*,#16,.T.)",
        )
        .replace(
            "#44=ORIENTED_EDGE('',*,*,#22,.F.)",
            "#44=ORIENTED_EDGE('',*,*,#22,.T.)",
        )
        .replace("(#41,#42,#43,#44)", "(#44,#43,#42,#41)");
    assert_ne!(listed_back, text);
    read_turned(listed_back.as_bytes(), volume, area, &[]);
}

#[test]
fn torus_bounds_flagged_against_their_edges_take_their_sense_from_face_to_face() {
    // A half torus, R = 10 and r = 2 about Z from u = 0 to pi, in three torus faces of pi/3 each,
    // closed by two discs, each torus bound flagged .F. over a loop listed its band's way. The
    // middle face touches only the other two, so its sense follows theirs once the discs have set
    // them. Volume (pi r^2)(R pi) = 40 pi^2, area 40 pi^2 + 8 pi; the read turned all three, faces #80, #87 and #94.
    let text = include_bytes!("fixtures/half-torus-bounds-against-their-edges.step");
    let (volume, area) = (40.0 * PI * PI, 40.0 * PI * PI + 8.0 * PI);
    read_turned(text, volume, area, &[80, 87, 94]);
}

#[test]
fn a_sphere_cap_flagged_against_its_edge_takes_its_pole_from_its_neighbour() {
    // The upper half of a ball of radius r = 5 at the origin, closed by the disc at z = 0. The
    // sphere face's one loop, the equator, is listed anticlockwise about +Z, the way that bounds
    // the upper half, and flagged .F.: on a sphere either sense of a loop bounds a cap, so the flag
    // alone puts the face on the lower half, against the disc. Read the way the disc agrees with,
    // it is the upper half, over the pole at +Z: volume 2 pi r^3 / 3 = 250 pi / 3, area
    // 2 pi r^2 + pi r^2 = 75 pi; the read says it turned face #18's bound.
    let text = include_bytes!("fixtures/hemisphere-bound-against-its-edge.step");
    let (volume, area) = (250.0 * PI / 3.0, 75.0 * PI);
    read_turned(text, volume, area, &[18]);
    let text = std::str::from_utf8(text).unwrap();
    // Flagged .T., the file means the same half as it says, and nothing is turned.
    let agreed = text.replace(
        "#16=FACE_OUTER_BOUND('',#15,.F.)",
        "#16=FACE_OUTER_BOUND('',#15,.T.)",
    );
    read_turned(agreed.as_bytes(), volume, area, &[]);
    // On a sphere whose axis lies in the disc's plane, the equator runs through the sphere's own
    // poles and is read as a latitude about its circle's normal: the same half, and turned.
    let tilted = text.replace(
        "#17=SPHERICAL_SURFACE('',#6,5.0);",
        "#17=SPHERICAL_SURFACE('',#37,5.0);\n#37=AXIS2_PLACEMENT_3D('',#3,#5,#38);\n\
         #38=DIRECTION('',(0.0,1.0,0.0));",
    );
    assert_ne!(tilted, text);
    read_turned(tilted.as_bytes(), volume, area, &[18]);
    // With the disc turned to close the lower half, the flag agrees with it: the lower half, of
    // the same volume and area, read as written.
    let lower = text
        .replace(
            "#9=ORIENTED_EDGE('',*,*,#8,.F.)",
            "#9=ORIENTED_EDGE('',*,*,#8,.T.)",
        )
        .replace(
            "#13=ADVANCED_FACE('',(#11),#12,.F.)",
            "#13=ADVANCED_FACE('',(#11),#12,.T.)",
        );
    read_turned(lower.as_bytes(), volume, area, &[]);
}

/// The quarter torus of `torus-bound-against-its-edges.step` as the outer shell of a solid, with
/// a copy of its shell 50 mm along X listed as the solid's void, as a file writing two bodies this
/// way would. The copy lies outside the outer shell, so it is no void and is read as a solid of its
/// own (#117). The outer torus face's bound (#46) is flagged against its edges when
/// `outer_against`, and the copy's (#146) when `void_against`; otherwise each is flagged `.T.`,
/// the way its loop is listed.
fn torus_with_void_outside(outer_against: bool, void_against: bool) -> String {
    let text = std::str::from_utf8(include_bytes!(
        "fixtures/torus-bound-against-its-edges.step"
    ))
    .unwrap();
    // Instances #1 to #53 are the shell and everything it uses.
    let shift = |l: &str| {
        let mut out = String::new();
        let mut rest = l;
        while let Some(i) = rest.find('#') {
            out.push_str(&rest[..=i]);
            rest = &rest[i + 1..];
            let n = rest.bytes().take_while(u8::is_ascii_digit).count();
            let id: u64 = rest[..n].parse().unwrap();
            out.push_str(&(id + 100).to_string());
            rest = &rest[n..];
        }
        out.push_str(rest);
        out
    };
    let mut out = String::new();
    for l in text.lines() {
        let id = l
            .strip_prefix('#')
            .and_then(|r| r.split_once('='))
            .and_then(|(n, _)| n.parse::<u64>().ok());
        if id == Some(54) {
            out.push_str("#54=BREP_WITH_VOIDS('',#53,(#154));\n");
            out.push_str("#154=ORIENTED_CLOSED_SHELL('',*,#153,.F.);\n");
            continue;
        }
        out.push_str(l);
        out.push('\n');
        if id.is_some_and(|n| n <= 53) {
            let mut copy = shift(l);
            if let Some(at) = copy.strip_suffix("));")
                && let Some((head, xyz)) = at.split_once("=CARTESIAN_POINT('',(")
            {
                let mut c: Vec<f64> = xyz.split(',').map(|x| x.parse().unwrap()).collect();
                c[0] += 50.0;
                copy = format!(
                    "{head}=CARTESIAN_POINT('',({:?},{:?},{:?}));",
                    c[0], c[1], c[2]
                );
            }
            out.push_str(&copy);
            out.push('\n');
        }
    }
    for (id, against) in [(46, outer_against), (146, void_against)] {
        if !against {
            let flagged = format!("#{id}=FACE_OUTER_BOUND('',#{},.F.)", id - 1);
            assert!(out.contains(&flagged));
            out = out.replace(
                &flagged,
                &format!("#{id}=FACE_OUTER_BOUND('',#{},.T.)", id - 1),
            );
        }
    }
    out
}

#[test]
fn a_torus_band_with_a_void_outside_it_is_refused_however_its_bounds_are_flagged() {
    // A void lying outside the band is refused whichever bounds are flagged against their edges,
    // and no bound is reported turned.
    for (outer_against, void_against) in
        [(true, true), (false, true), (true, false), (false, false)]
    {
        let text = torus_with_void_outside(outer_against, void_against);
        assert_eq!(instances(&text, "BREP_WITH_VOIDS"), 1);
        assert_eq!(instances(&text, "MANIFOLD_SOLID_BREP"), 0);
        void_outside_refused(&text, &[154]);
    }
}

/// The rounded block with its round grown by `dr`, in a file that states `stated` as its
/// uncertainty, or states none.
fn rounds_grown(dr: f64, stated: Option<f64>) -> super::Import {
    let text = with_rounds_grown(&rounded_block(), dr);
    let text = match stated {
        Some(u) => with_uncertainty(&text, u),
        None => text,
    };
    read(text.as_bytes(), "imp").unwrap()
}

/// Grown by `dr`, the round lies `dr` off the two sides it is tangent to along its two lines, and
/// at each of its four corners, where an end of the block crosses it: sheets that touch, which no
/// point or curve within the kernel tolerance of both can join once `dr` passes half of it. In a
/// file that states an uncertainty above `dr`, they are held, and no surface moves: each of the
/// round's lines is the curve midway between its faces, `dr/2` from each, and each corner the
/// point midway between the sheets on the end, `dr/2` from each, its edges ending on their own
/// faces. Each carries 1.5 times its gap, `0.75 dr`, as a kept solid's tolerances are widened;
/// for `dr = 1e-7` that is within the kernel tolerance, and the solid is exact. Every face lies
/// within `dr` of the block's, so the volume is within `A dr` of the block's,
/// `V₀ = 3 (60 − (1 − π/4))`, `A` its area.
#[test]
fn touching_faces_within_the_files_uncertainty_are_held_rather_than_moved() {
    let b = rounded_block();
    let (v0, a) = (measure::volume(&b), measure::area(&b));
    assert!((v0 - 3.0 * (60.0 - (1.0 - PI / 4.0))).abs() < 1e-9);
    for (dr, stated) in [
        (1e-7, 1e-6),
        (3e-7, 1e-6),
        (5e-7, 1e-6),
        (2e-6, 1e-5),
        (5e-6, 1e-5),
    ] {
        let imp = rounds_grown(dr, Some(stated));
        assert!(imp.rejected.is_empty(), "{dr}: {:?}", imp.rejected);
        assert!(check::check(&imp.brep).is_empty(), "{dr}");
        assert_eq!(imp.healed.len(), 1, "{dr}");
        let h = &imp.healed[0];
        assert!(h.surfaces == 0.0 && h.moved <= 1.001 * dr, "{dr}: {h:?}");
        if 0.75 * dr <= crate::tol::LINEAR {
            assert!(imp.tolerant.is_empty(), "{dr}: {:?}", imp.tolerant);
        } else {
            let t = &imp.tolerant[0];
            assert_eq!(
                (t.vertices, t.edges, t.past_stated),
                (4, 2, 0),
                "{dr}: {t:?}"
            );
            assert!((t.largest - 0.75 * dr).abs() <= 1e-13, "{dr}: {t:?}");
        }
        // The round is carried onto itself along its lines, as the sides are: each held line is
        // the line midway, not a B-spline.
        let held: Vec<_> = imp
            .brep
            .edge_ids()
            .filter(|&e| imp.brep.edge_tolerance(e) > crate::tol::LINEAR)
            .map(|e| imp.brep.edge(e).curve.clone())
            .collect();
        let lines = if 0.75 * dr <= crate::tol::LINEAR {
            0
        } else {
            2
        };
        assert_eq!(held.len(), lines, "{dr}: {held:?}");
        assert!(
            held.iter().all(|c| matches!(c, Some(Curve::Line(_)))),
            "{dr}: {held:?}"
        );
        let v = measure::volume(&imp.brep);
        assert!((v - v0).abs() <= a * dr, "{dr}: {v} vs {v0}");
    }
}

/// A file that states no uncertainty is healed as before: the surface step moves the round onto
/// the sides it touches, and the solid is exact, within `A dr` of the block's volume.
#[test]
fn touching_faces_in_a_file_that_states_no_uncertainty_are_closed_by_moving_a_surface() {
    let b = rounded_block();
    let (v0, a) = (measure::volume(&b), measure::area(&b));
    for dr in [1e-7, 3e-7, 2e-6, 5e-6] {
        let imp = rounds_grown(dr, None);
        assert!(imp.rejected.is_empty(), "{dr}: {:?}", imp.rejected);
        assert!(check::check(&imp.brep).is_empty(), "{dr}");
        assert!(imp.tolerant.is_empty(), "{dr}: {:?}", imp.tolerant);
        let h = &imp.healed[0];
        assert!(h.surfaces > 0.0 && h.surfaces <= dr, "{dr}: {h:?}");
        let v = measure::volume(&imp.brep);
        assert!((v - v0).abs() <= a * dr, "{dr}: {v} vs {v0}");
    }
}

/// Grown 5e-6 in a file that states 1e-6, the round's corners are 2.5e-6 from the sheets they
/// would be held between, more than the file says its geometry is off, so nothing is held, and
/// the file's geometry is kept with tolerances of 1.5 times the 5e-6 gap, as before.
#[test]
fn touching_faces_further_apart_than_the_file_states_are_kept_as_it_has_them() {
    let imp = rounds_grown(5e-6, Some(1e-6));
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    assert!(check::check(&imp.brep).is_empty());
    let t = &imp.tolerant[0];
    assert_eq!((t.vertices, t.edges, t.past_stated), (4, 4, 8));
    assert!((t.largest - 7.5e-6).abs() < 1e-8, "{t:?}");
}

/// Grown by `dr` in a file that states `dr` or more, but no more than twice `dr`, the round's
/// corners would be held `dr/2` from the sheets, within what the file states; but each arc at a
/// corner ends on the round and the end it crosses, `dr` from the file's vertex on the side, and
/// so would the solid's geometry move `dr`, which is not within it. Nothing is held: the surface
/// step moves the round onto the sides, as in a file that states none, and the solid is exact.
/// So too where the hold would be within what the file states but `dr` past what healing may
/// move ([`MAX_HEAL`](super::MAX_HEAL), 0.05 mm): grown 0.06 or 0.066 mm in a file that states
/// 0.2 mm.
#[test]
fn touching_faces_a_hold_would_move_further_than_it_may_are_closed_by_moving_a_surface() {
    let b = rounded_block();
    let (v0, a) = (measure::volume(&b), measure::area(&b));
    for (dr, stated) in [(1e-6, 1e-6), (0.06, 0.2), (0.066, 0.2)] {
        let imp = rounds_grown(dr, Some(stated));
        assert!(imp.rejected.is_empty(), "{dr}: {:?}", imp.rejected);
        assert!(check::check(&imp.brep).is_empty(), "{dr}");
        assert!(imp.tolerant.is_empty(), "{dr}: {:?}", imp.tolerant);
        let h = &imp.healed[0];
        assert!(
            h.surfaces > 0.0 && h.moved <= dr && h.moved <= super::MAX_HEAL,
            "{dr}: {h:?}"
        );
        let v = measure::volume(&imp.brep);
        assert!((v - v0).abs() <= a * dr, "{dr}: {v} vs {v0}");
    }
}

/// Where healing that held some of the round's lines or corners then fails, as when the surface
/// step it leaves would move the round more than [`MAX_HEAL`](super::MAX_HEAL), that heal is set
/// aside and healing runs again holding nothing: the round grown 0.05 or −0.05 mm in a file that
/// states 0.1 mm, 0.05 mm in one that states 0.05 mm, and −1e-3 mm in one that states 1e-3 mm
/// heal as the same file stating no uncertainty does, the surface step moving the round, at most
/// |dr|, and the solid exact with nothing kept with tolerances.
#[test]
fn touching_faces_a_heal_holding_them_cannot_finish_are_healed_holding_nothing() {
    let b = rounded_block();
    let (v0, a) = (measure::volume(&b), measure::area(&b));
    for (dr, stated) in [(0.05, 0.1), (-0.05, 0.1), (0.05, 0.05), (-1e-3, 1e-3)] {
        let imp = rounds_grown(dr, Some(stated));
        let none = rounds_grown(dr, None);
        assert!(imp.rejected.is_empty(), "{dr}: {:?}", imp.rejected);
        assert!(check::check(&imp.brep).is_empty(), "{dr}");
        assert!(imp.tolerant.is_empty(), "{dr}: {:?}", imp.tolerant);
        let h = &imp.healed[0];
        assert!(
            h.surfaces > 0.0 && h.moved <= dr.abs() && h.moved <= super::MAX_HEAL,
            "{dr}: {h:?}"
        );
        assert_eq!(
            (h.moved, h.surfaces),
            (none.healed[0].moved, none.healed[0].surfaces),
            "{dr}"
        );
        let v = measure::volume(&imp.brep);
        assert_eq!(v, measure::volume(&none.brep), "{dr}");
        assert!((v - v0).abs() <= a * dr.abs(), "{dr}: {v} vs {v0}");
    }
}

/// The loose heal, which a solid reaches only where healing exactly and keeping it as the file has
/// it both fail, holds no more than the exact heal may: grown by `dr` in a file that states `dr`,
/// a hold of the round's corners would move the arcs' ends `dr` from the file's vertices, which is
/// not within it, so the loose heal holds nothing there, as the exact heal does not, and moves
/// nothing past what the file states.
#[test]
fn touching_faces_a_hold_would_move_too_far_are_not_held_loosely_either() {
    for dr in [1e-6, 1e-3, 0.05] {
        super::topology::LOOSE_PROBE.set(Some(Vec::new()));
        let imp = rounds_grown(dr, Some(dr));
        let probe = super::topology::LOOSE_PROBE.take().unwrap();
        assert!(imp.rejected.is_empty(), "{dr}: {:?}", imp.rejected);
        assert_eq!(probe.len(), 1, "{dr}");
        if let Some(h) = &probe[0] {
            assert!(h.moved <= dr, "{dr}: {h:?}");
        }
    }
}

/// A wedge of angle `alpha` along the z axis, H = 2 high and L = 10 long, in a file that states
/// `stated` as its uncertainty: the planes y = 0 and y = x tan α meet the bottom z = 0, the top
/// z = H and the end x = L. The edge where they meet is written as the line through `(dx, dy)`
/// parallel to the axis, off both planes, its vertices on the axis.
fn wedge(alpha: f64, (dx, dy): (f64, f64), stated: f64) -> String {
    let (l, h) = (10.0f64, 2.0f64);
    let q = l * alpha.tan();
    let (s, c) = (alpha.sin(), alpha.cos());
    step_file(&format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=CARTESIAN_POINT('',(0.,0.,{h:?}));
#3=CARTESIAN_POINT('',({l:?},0.,0.));
#4=CARTESIAN_POINT('',({l:?},0.,{h:?}));
#5=CARTESIAN_POINT('',({l:?},{q:?},0.));
#6=CARTESIAN_POINT('',({l:?},{q:?},{h:?}));
#7=CARTESIAN_POINT('',({dx:?},{dy:?},0.));
#11=VERTEX_POINT('',#1);
#12=VERTEX_POINT('',#2);
#13=VERTEX_POINT('',#3);
#14=VERTEX_POINT('',#4);
#15=VERTEX_POINT('',#5);
#16=VERTEX_POINT('',#6);
#20=DIRECTION('',(1.,0.,0.));
#21=DIRECTION('',({c:?},{s:?},0.));
#22=DIRECTION('',(0.,1.,0.));
#23=DIRECTION('',(0.,0.,1.));
#24=DIRECTION('',(0.,0.,-1.));
#25=DIRECTION('',(0.,-1.,0.));
#26=DIRECTION('',({ns:?},{c:?},0.));
#30=VECTOR('',#20,1.);
#31=VECTOR('',#21,1.);
#32=VECTOR('',#22,1.);
#33=VECTOR('',#23,1.);
#40=LINE('',#1,#30);
#41=LINE('',#2,#30);
#42=LINE('',#1,#31);
#43=LINE('',#2,#31);
#44=LINE('',#3,#32);
#45=LINE('',#4,#32);
#46=LINE('',#7,#33);
#47=LINE('',#3,#33);
#48=LINE('',#5,#33);
#50=EDGE_CURVE('',#11,#13,#40,.T.);
#51=EDGE_CURVE('',#12,#14,#41,.T.);
#52=EDGE_CURVE('',#11,#15,#42,.T.);
#53=EDGE_CURVE('',#12,#16,#43,.T.);
#54=EDGE_CURVE('',#13,#15,#44,.T.);
#55=EDGE_CURVE('',#14,#16,#45,.T.);
#56=EDGE_CURVE('',#11,#12,#46,.T.);
#57=EDGE_CURVE('',#13,#14,#47,.T.);
#58=EDGE_CURVE('',#15,#16,#48,.T.);
#60=AXIS2_PLACEMENT_3D('',#1,#24,#20);
#61=AXIS2_PLACEMENT_3D('',#2,#23,#20);
#62=AXIS2_PLACEMENT_3D('',#1,#25,#20);
#63=AXIS2_PLACEMENT_3D('',#1,#26,#21);
#64=AXIS2_PLACEMENT_3D('',#3,#20,#22);
#70=PLANE('',#60);
#71=PLANE('',#61);
#72=PLANE('',#62);
#73=PLANE('',#63);
#74=PLANE('',#64);
#80=ORIENTED_EDGE('',*,*,#52,.T.);
#81=ORIENTED_EDGE('',*,*,#54,.F.);
#82=ORIENTED_EDGE('',*,*,#50,.F.);
#83=EDGE_LOOP('',(#80,#81,#82));
#84=FACE_OUTER_BOUND('',#83,.T.);
#85=ADVANCED_FACE('',(#84),#70,.T.);
#90=ORIENTED_EDGE('',*,*,#51,.T.);
#91=ORIENTED_EDGE('',*,*,#55,.T.);
#92=ORIENTED_EDGE('',*,*,#53,.F.);
#93=EDGE_LOOP('',(#90,#91,#92));
#94=FACE_OUTER_BOUND('',#93,.T.);
#95=ADVANCED_FACE('',(#94),#71,.T.);
#100=ORIENTED_EDGE('',*,*,#50,.T.);
#101=ORIENTED_EDGE('',*,*,#57,.T.);
#102=ORIENTED_EDGE('',*,*,#51,.F.);
#103=ORIENTED_EDGE('',*,*,#56,.F.);
#104=EDGE_LOOP('',(#100,#101,#102,#103));
#105=FACE_OUTER_BOUND('',#104,.T.);
#106=ADVANCED_FACE('',(#105),#72,.T.);
#110=ORIENTED_EDGE('',*,*,#56,.T.);
#111=ORIENTED_EDGE('',*,*,#53,.T.);
#112=ORIENTED_EDGE('',*,*,#58,.F.);
#113=ORIENTED_EDGE('',*,*,#52,.F.);
#114=EDGE_LOOP('',(#110,#111,#112,#113));
#115=FACE_OUTER_BOUND('',#114,.T.);
#116=ADVANCED_FACE('',(#115),#73,.T.);
#120=ORIENTED_EDGE('',*,*,#54,.T.);
#121=ORIENTED_EDGE('',*,*,#58,.T.);
#122=ORIENTED_EDGE('',*,*,#55,.F.);
#123=ORIENTED_EDGE('',*,*,#57,.F.);
#124=EDGE_LOOP('',(#120,#121,#122,#123));
#125=FACE_OUTER_BOUND('',#124,.T.);
#126=ADVANCED_FACE('',(#125),#74,.T.);
#130=CLOSED_SHELL('',(#85,#95,#106,#116,#126));
#131=MANIFOLD_SOLID_BREP('',#130);
#140=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#141=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));
#142=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());
#143=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({stated:?}),#140,'distance_accuracy_value','');
#144=(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#143)) \
GLOBAL_UNIT_ASSIGNED_CONTEXT((#140,#141,#142)) REPRESENTATION_CONTEXT('','3D'));
#145=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#131),#144);",
        ns = -s,
    ))
}

/// Planes at 4° or 5° to each other have normals within a sine of 0.1 of each other, as faces that
/// touch do, but they cross, along the axis: an edge written off them is refitted onto that line,
/// as in a file that states no uncertainty, not held between them. The edge moves by the
/// distance its line was written off the axis, √(dx² + dy²), no surface moves, and the solid is
/// exact, with the wedge's volume H L² tan α / 2. The file states 1e-3 mm.
#[test]
fn faces_that_cross_at_a_shallow_angle_meet_where_they_cross_rather_than_being_held() {
    for deg in [4.0f64, 5.0] {
        let alpha = deg.to_radians();
        let want = 2.0 * 100.0 * alpha.tan() / 2.0;
        for (dx, dy) in [(-2e-6, -1e-6), (-2e-5, -1e-5)] {
            let imp = read(wedge(alpha, (dx, dy), 1e-3).as_bytes(), "wedge").unwrap();
            let name = format!("{deg}° ({dx}, {dy})");
            assert!(imp.rejected.is_empty(), "{name}: {:?}", imp.rejected);
            assert!(imp.tolerant.is_empty(), "{name}: {:?}", imp.tolerant);
            assert!(check::check(&imp.brep).is_empty(), "{name}");
            let h = &imp.healed[0];
            let off = (dx * dx + dy * dy).sqrt();
            assert!(
                h.surfaces == 0.0 && (h.moved - off).abs() <= 1e-12,
                "{name}: {h:?}"
            );
            let v = measure::volume(&imp.brep);
            assert!((v - want).abs() <= 1e-12 * want, "{name}: {v} vs {want}");
        }
    }
}

/// The apple and the lemon of the torus whose tube, of radius `r`, is wider than its centre
/// circle, of radius `R`: the solid inside the tube's outer sheet, the spindle torus, and the one
/// inside its inner sheet, the lens between the axis and the tube's far arc turned about the axis.
/// With α = acos(R/r), h = √(r² − R²) and A = r²α − Rh, the circular segment beyond the chord the
/// axis cuts from the tube's circle, Pappus gives the lemon 2π(2h³/3 − RA) and 4πr(h − Rα), and the
/// apple, the disc less that segment, 2π(πr²R − AR + 2h³/3) and 4πr((π − α)R + h).
fn apple_and_lemon(major: f64, minor: f64) -> [(&'static str, Brep, f64, f64); 2] {
    let (big_r, r) = (major, minor);
    let alpha = (big_r / r).acos();
    let h = (r * r - big_r * big_r).sqrt();
    let seg_area = r * r * alpha - big_r * h;
    let apple = crate::primitive::spindle_torus(&Frame::WORLD, big_r, r, "apple").unwrap();
    let lens = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                seg(
                    Segment::Arc {
                        center: Vec2::new(-big_r, 0.0),
                        radius: r,
                        start: -alpha,
                        sweep: 2.0 * alpha,
                    },
                    "skin",
                ),
                seg(
                    Segment::Line {
                        a: Vec2::new(0.0, h),
                        b: Vec2::new(0.0, -h),
                    },
                    "axis",
                ),
            ],
        }],
    };
    let xz = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let lemon = revolve(&lens, &xz, Point3::ZERO, Vec3::Z, TAU, "lemon").unwrap();
    [
        (
            "apple",
            apple,
            2.0 * PI * (PI * r * r * big_r - seg_area * big_r + 2.0 * h.powi(3) / 3.0),
            4.0 * PI * r * ((PI - alpha) * big_r + h),
        ),
        (
            "lemon",
            lemon,
            2.0 * PI * (2.0 * h.powi(3) / 3.0 - big_r * seg_area),
            4.0 * PI * r * (h - big_r * alpha),
        ),
    ]
}

/// `b` is valid and of `volume` and `area`, to a part in 10⁹.
fn assert_measures(b: &Brep, name: &str, volume: f64, area: f64) {
    assert!(check::check(b).is_empty(), "{name}");
    let (v, a) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{name}: volume {v} vs {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{name}: area {a} vs {area}"
    );
}

/// The one degenerate toroidal surface `text` holds, flagged `flag`, and no plain one.
fn assert_one_degenerate_torus(text: &str, flag: &str) {
    assert_eq!(instances(text, "TOROIDAL_SURFACE"), 0, "{text}");
    assert_eq!(instances(text, "DEGENERATE_TOROIDAL_SURFACE"), 1, "{text}");
    assert!(
        text.lines()
            .any(|l| l.contains("=DEGENERATE_TOROIDAL_SURFACE(")
                && l.ends_with(&format!("{flag});"))),
        "{text}"
    );
}

/// The apple, the spindle torus, is written on a degenerate toroidal surface flagged for its outer
/// sheet, and reads back as the same solid, against its closed-form volume and area.
#[test]
fn an_apple_is_written_on_a_degenerate_torus_flagged_for_its_outer_sheet() {
    let [(name, apple, volume, area), _] = apple_and_lemon(2.0, 3.0);
    assert_measures(&apple, name, volume, area);
    assert_one_degenerate_torus(&write(&apple, "part").unwrap(), ".T.");
    round_trip(&apple);
}

/// A lemon whose skin a file puts on the inner sheet of a degenerate torus reads as that solid,
/// against its closed-form volume and area, its skin on the surface springrep turns a lemon on,
/// the tube circle across the axis turned about it, and reads back the same once written. The
/// file is the lemon springrep turns from its lens, its surface of revolution swapped for the
/// degenerate torus about the z axis whose inner sheet it is.
#[test]
fn a_lemon_on_a_degenerate_tori_inner_sheet_reads_as_the_lemon() {
    let [_, (name, lemon, volume, area)] = apple_and_lemon(2.0, 3.0);
    assert_measures(&lemon, name, volume, area);
    let bare = write_with(&lemon, "part", &WriteOptions::default().pcurves(false)).unwrap();
    let mut text = String::new();
    for line in bare.lines() {
        match line.split_once("=SURFACE_OF_REVOLUTION(") {
            Some((id, _)) => {
                text.push_str(&format!(
                    "{id}=DEGENERATE_TOROIDAL_SURFACE('',#900001,2.,3.,.F.);\n"
                ));
            }
            None if line == "ENDSEC;" && text.contains("DATA;") => {
                text.push_str(
                    "#900001=AXIS2_PLACEMENT_3D('',#900002,#900003,#900004);\n\
                     #900002=CARTESIAN_POINT('',(0.,0.,0.));\n\
                     #900003=DIRECTION('',(0.,0.,1.));\n\
                     #900004=DIRECTION('',(1.,0.,0.));\nENDSEC;\n",
                );
            }
            None => text.push_str(&format!("{line}\n")),
        }
    }
    assert_one_degenerate_torus(&text, ".F.");
    let imp = read(text.as_bytes(), "imp").unwrap();
    assert!(imp.rejected.is_empty(), "{:?}", imp.rejected);
    let read = imp.brep;
    assert_measures(&read, "read", volume, area);
    assert!(
        read.face_ids()
            .any(|f| matches!(read.face(f).surface, Surface::Revolution(_))),
        "the lemon's skin is read on the tube circle turned"
    );
    round_trip(&read);
}

/// The degenerate torus's flag names a sheet the torus has, or the file is refused; written as a
/// plain toroidal surface, as springrep once wrote it, the same solid reads as well.
#[test]
fn a_degenerate_toroidal_surface_needs_a_sheet_it_has_and_a_plain_one_reads_too() {
    let [(_, apple, volume, area), _] = apple_and_lemon(2.0, 3.0);
    let text = write(&apple, "part").unwrap();
    let plain = text
        .replace("=DEGENERATE_TOROIDAL_SURFACE(", "=TOROIDAL_SURFACE(")
        .replace(",.T.)", ")");
    reads_exactly(&plain, "plain", volume, area);
    let unflagged = text.replace(",.T.)", ")");
    let imp = read(unflagged.as_bytes(), "imp").unwrap();
    assert!(
        imp.rejected
            .iter()
            .any(|r| r.contains("without its sheet's flag")),
        "{:?}",
        imp.rejected
    );

    // A ring torus has no inner sheet to flag.
    let ring = crate::primitive::torus(&Frame::WORLD, 3.0, 1.0, "ring").unwrap();
    let inner: String = write(&ring, "part")
        .unwrap()
        .lines()
        .map(|l| match l.split_once("=TOROIDAL_SURFACE(") {
            Some((id, rest)) => format!(
                "{id}=DEGENERATE_TOROIDAL_SURFACE({},.F.);\n",
                rest.trim_end_matches(");")
            ),
            None => format!("{l}\n"),
        })
        .collect();
    let imp = read(inner.as_bytes(), "imp").unwrap();
    assert!(
        imp.rejected
            .iter()
            .any(|r| r.contains("does not cross its axis")),
        "{:?}",
        imp.rejected
    );
}

/// The side of a can of radius 10 and height 10 as a sheet, `200π` of a cylinder.
fn can_side() -> Brep {
    let can = crate::primitive::cylinder(&Frame::WORLD, 10.0, 10.0, "can").unwrap();
    let side = can
        .face_ids()
        .find(|&f| matches!(can.face(f).surface, Surface::Cylinder(_)))
        .unwrap();
    let sheet = crate::sheet::from_faces(&can, &[side]).unwrap();
    assert!(check::check_sheet(&sheet).is_empty());
    sheet
}

/// The parameters of instance `id` of a file, as its part `kind`.
fn params<'f>(file: &'f super::part21::File, id: u64, kind: &str) -> &'f [super::part21::Param] {
    file.get(id).and_then(|e| e.part(kind)).unwrap()
}

fn list_refs(p: &super::part21::Param) -> Vec<u64> {
    p.as_list()
        .unwrap()
        .iter()
        .map(|r| r.as_ref().unwrap())
        .collect()
}

/// The shells of each surface model of a file, its representation's one, each as its type and
/// its faces.
fn surface_models(file: &super::part21::File) -> Vec<Vec<(String, Vec<u64>)>> {
    let rep = "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
    let model = "SHELL_BASED_SURFACE_MODEL";
    step_ids(file, rep)
        .into_iter()
        .map(|r| {
            let models: Vec<u64> = list_refs(&params(file, r, rep)[1])
                .into_iter()
                .filter(|&i| file.get(i).unwrap().has(model))
                .collect();
            assert_eq!(models.len(), 1);
            list_refs(&params(file, models[0], model)[1])
                .into_iter()
                .map(|s| {
                    let shell = file.get(s).unwrap();
                    (shell.kind().to_string(), list_refs(&shell.parts[0].1[1]))
                })
                .collect()
        })
        .collect()
}

/// Each `EDGE_CURVE` of face `f`'s bounds as the file writes them, with the sense its
/// `ORIENTED_EDGE` takes it in.
fn face_edges(file: &super::part21::File, f: u64) -> Vec<(u64, bool)> {
    let mut out = Vec::new();
    for bound in list_refs(&params(file, f, "ADVANCED_FACE")[1]) {
        let lp = file.get(bound).unwrap().parts[0].1[1].as_ref().unwrap();
        for oe in list_refs(&params(file, lp, "EDGE_LOOP")[1]) {
            let p = params(file, oe, "ORIENTED_EDGE");
            out.push((p[3].as_ref().unwrap(), p[4].as_bool().unwrap()));
        }
    }
    out
}

/// The curve in space of `EDGE_CURVE` `e`, under its pcurves where it has them.
fn edge_curve(file: &super::part21::File, e: u64) -> &super::part21::Entity {
    let g = file
        .get(params(file, e, "EDGE_CURVE")[3].as_ref().unwrap())
        .unwrap();
    match g.kind() {
        "SURFACE_CURVE" | "SEAM_CURVE" => file.get(g.parts[0].1[1].as_ref().unwrap()).unwrap(),
        _ => g,
    }
}

fn face_name(file: &super::part21::File, f: u64) -> &str {
    params(file, f, "ADVANCED_FACE")[0].as_str().unwrap()
}

fn close_to(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{got} for {want}");
}

#[test]
fn a_cylinders_side_is_written_as_a_surface_model_of_one_open_shell() {
    use super::write_faces;
    let sheet = can_side();
    let no_pcurves = WriteOptions::default().pcurves(false);
    let (text, order) = write_faces(&sheet, "side").unwrap();
    assert_eq!(order, sheet.face_ids().collect::<Vec<_>>());
    for text in [
        text,
        write(&sheet, "side").unwrap(),
        write_with(&sheet, "side", &no_pcurves).unwrap(),
    ] {
        let file = super::part21::parse(text.as_bytes()).unwrap();
        assert!(step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION").is_empty());
        let models = surface_models(&file);
        assert_eq!(models.len(), 1);
        let [(kind, faces)] = models[0].as_slice() else {
            panic!("{models:?}")
        };
        assert_eq!((kind.as_str(), faces.len()), ("OPEN_SHELL", 1));
        let face = params(&file, faces[0], "ADVANCED_FACE");
        let surface = params(&file, face[2].as_ref().unwrap(), "CYLINDRICAL_SURFACE");
        assert_eq!(surface[2].as_f64(), Some(10.0));

        let edges = face_edges(&file, faces[0]);
        assert_eq!(edges.len(), 4);
        let uses = |e: u64| edges.iter().filter(|u| u.0 == e).count();
        let seams: Vec<&(u64, bool)> = edges.iter().filter(|u| uses(u.0) == 2).collect();
        let [(seam, a), (_, b)] = seams.as_slice() else {
            panic!("{edges:?}")
        };
        assert_ne!(a, b);
        assert_eq!(edge_curve(&file, *seam).kind(), "LINE");
        let rims: Vec<u64> = edges
            .iter()
            .map(|u| u.0)
            .filter(|&e| uses(e) == 1)
            .collect();
        assert_eq!(rims.len(), 2);
        for rim in rims {
            let circle = edge_curve(&file, rim).part("CIRCLE").unwrap();
            assert_eq!(circle[2].as_f64(), Some(10.0));
        }

        let back = super::topology::faces_of(text.as_bytes()).unwrap();
        assert_eq!(back.face_count(), 1);
        close_to(measure::area(&back), 200.0 * PI);
    }
}

#[test]
fn faces_that_share_an_edge_in_a_sheet_share_it_in_the_file() {
    let b = block("b", [0.0, 0.0, 0.0], [10.0, 20.0, 30.0]);
    let named = |n: &str| {
        b.face_ids()
            .find(|&f| b.face(f).names.iter().any(|x| x.to_string() == n))
            .unwrap()
    };
    let sheet = crate::sheet::from_faces(&b, &[named("b.end"), named("b.v_min")]).unwrap();
    assert!(check::check_sheet(&sheet).is_empty());
    let text = write(&sheet, "corner").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let models = surface_models(&file);
    let [(kind, faces)] = models[0].as_slice() else {
        panic!("{models:?}")
    };
    assert_eq!((kind.as_str(), faces.len()), ("OPEN_SHELL", 2));
    assert_eq!(step_ids(&file, "EDGE_CURVE").len(), 7);
    assert_eq!(step_ids(&file, "VERTEX_POINT").len(), 6);
    let (one, other) = (face_edges(&file, faces[0]), face_edges(&file, faces[1]));
    let shared: Vec<_> = one
        .iter()
        .filter(|u| other.iter().any(|w| w.0 == u.0 && w.1 != u.1))
        .collect();
    assert_eq!(shared.len(), 1);

    let back = super::topology::faces_of(text.as_bytes()).unwrap();
    let mut got: Vec<(&str, f64)> = faces
        .iter()
        .zip(back.face_ids())
        .map(|(&f, g)| (face_name(&file, f), measure::face_area(&back, g)))
        .collect();
    got.sort_by(|x, y| x.0.cmp(y.0));
    assert_eq!((got[0].0, got[1].0), ("b.end", "b.v_min"));
    close_to(got[0].1, 200.0);
    close_to(got[1].1, 300.0);
}

#[test]
fn sheets_apart_are_open_shells_of_one_surface_model() {
    let mut sheets = can_side();
    let b = block("b", [100.0, 0.0, 0.0], [110.0, 20.0, 30.0]);
    let top = b
        .face_ids()
        .find(|&f| b.face(f).names.iter().any(|x| x.to_string() == "b.end"))
        .unwrap();
    sheets.append(&crate::sheet::from_faces(&b, &[top]).unwrap());
    assert!(check::check_sheet(&sheets).is_empty());
    let file = super::part21::parse(write(&sheets, "two").unwrap().as_bytes()).unwrap();
    let models = surface_models(&file);
    assert_eq!(models.len(), 1);
    let kinds: Vec<(&str, usize)> = models[0]
        .iter()
        .map(|(k, faces)| (k.as_str(), faces.len()))
        .collect();
    assert_eq!(kinds, [("OPEN_SHELL", 1), ("OPEN_SHELL", 1)]);
}

#[test]
fn an_assembly_holds_a_solid_part_and_a_sheet_part() {
    use super::{Instance, Part, write_assembly, write_assembly_with};
    let (solid, sheet) = (block("b", [0.0; 3], [1.0; 3]), can_side());
    let parts = [
        Part::new("b", &solid, None),
        Part::new("side", &sheet, None),
    ];
    let instances = [
        Instance::new("i", 0, Transform::IDENTITY),
        Instance::new("j", 1, Transform::IDENTITY),
    ];
    let no_pcurves = WriteOptions::default().pcurves(false);
    for text in [
        write_assembly("a", &parts, &instances).unwrap(),
        write_assembly_with("a", &parts, &instances, &no_pcurves).unwrap(),
    ] {
        let file = super::part21::parse(text.as_bytes()).unwrap();
        assert_eq!(
            step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION").len(),
            1
        );
        let models = surface_models(&file);
        assert_eq!(models.len(), 1);
        assert_eq!(models[0].len(), 1);
    }
}

#[test]
fn every_writer_refuses_solids_and_sheets_in_one_part() {
    use super::{Instance, Part, write_assembly, write_assembly_with, write_faces};
    let solid = block("b", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let sheet_shell = solid.shell_ids().count();
    let mut mixed = solid.clone();
    mixed.append(&can_side());
    let no_pcurves = WriteOptions::default().pcurves(false);
    let parts = [
        Part::new("b", &solid, None),
        Part::new("bob's plate", &mixed, None),
    ];
    let instances = [Instance::new("i", 1, Transform::IDENTITY)];
    for refused in [
        write(&mixed, "bob's plate"),
        write_with(&mixed, "bob's plate", &no_pcurves),
        write_faces(&mixed, "bob's plate").map(|(text, _)| text),
        write_assembly("a", &parts, &instances),
        write_assembly_with("a", &parts, &instances, &no_pcurves),
    ] {
        assert!(
            matches!(
                &refused,
                Err(crate::Error::Unsupported(why))
                    if why.contains(&format!("shell {sheet_shell} of \"bob's plate\""))
            ),
            "{refused:?}"
        );
    }

    let empty = write(&Brep::new(), "empty").unwrap();
    let file = super::part21::parse(empty.as_bytes()).unwrap();
    let reps = step_ids(&file, "ADVANCED_BREP_SHAPE_REPRESENTATION");
    assert_eq!(reps.len(), 1);
    let items = list_refs(&params(&file, reps[0], "ADVANCED_BREP_SHAPE_REPRESENTATION")[1]);
    assert_eq!(items.len(), 1);
    assert!(step_ids(&file, "MANIFOLD_SURFACE_SHAPE_REPRESENTATION").is_empty());
}

#[test]
fn a_sheet_with_no_boundary_is_a_closed_shell_of_its_surface_model() {
    let circle = Profile::circle(Vec2::new(10.0, 0.0), 4.0);
    let ring = crate::sheet::revolve(
        &circle.loops[0].segments,
        &Frame::WORLD,
        Vec3::ZERO,
        Vec3::Y,
        TAU,
        "r",
    )
    .unwrap();
    let text = write(&ring, "ring").unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let models = surface_models(&file);
    let kinds: Vec<(&str, usize)> = models[0]
        .iter()
        .map(|(k, faces)| (k.as_str(), faces.len()))
        .collect();
    assert_eq!(kinds, [("CLOSED_SHELL", 1)]);
    assert!(step_ids(&file, "OPEN_SHELL").is_empty());
    let back = super::topology::faces_of(text.as_bytes()).unwrap();
    close_to(measure::area(&back), 80.0 * PI * PI);
}

#[test]
fn a_sheet_parts_colour_styles_its_surface_model() {
    use super::{Instance, Part, write_assembly};
    let sheet = can_side();
    let parts = [Part::new("side", &sheet, Some([0.2, 0.4, 0.6]))];
    let instances = [Instance::new("i", 0, Transform::IDENTITY)];
    let text = write_assembly("a", &parts, &instances).unwrap();
    let file = super::part21::parse(text.as_bytes()).unwrap();
    let styled = step_ids(&file, "STYLED_ITEM");
    assert_eq!(styled.len(), 1);
    let item = params(&file, styled[0], "STYLED_ITEM")[2].as_ref().unwrap();
    assert!(file.get(item).unwrap().has("SHELL_BASED_SURFACE_MODEL"));
}

// A 100 × 100 × 1 plate with a 1 mm round at one corner. The leaning wall stops
// short of the top by up to 1e-3 mm along its rulings. The replacement curve's
// parameter ends 4.2e-4 before the file's. Using it on the file's pcurve leaves
// a gap in the top loop, magnified by the width of the plate in the area.
#[test]
fn an_edge_given_a_curve_between_its_faces_drops_the_old_pcurve() {
    use crate::geom::{BSpline, NurbsSurface};
    use crate::sew::{Piece, Span, sew};
    let (w, n, a) = (100.0, 64, std::f64::consts::FRAC_PI_2);
    let (lean, d) = (0.5, 1e-3);
    // The round at height z by its angle, its middle `inside` within the circle.
    let round = |z: f64, inside: f64| {
        let ts: Vec<f64> = (0..=n).map(|i| a * i as f64 / n as f64).collect();
        let at = |&t: &f64| {
            let r = 1.0 - inside * 4.0 * t * (a - t) / (a * a);
            Vec3::new(w - 1.0 + r * t.cos(), w - 1.0 + r * t.sin(), z)
        };
        BSpline::interpolate_at(&ts.iter().map(at).collect::<Vec<_>>(), &ts).unwrap()
    };
    let line = |p: Vec3, q: Vec3| Span::line(p, q).unwrap();
    let ring = [(w, 0.0), (w, w - 1.0), (w - 1.0, w), (0.0, w), (0.0, 0.0)];
    let at = |i: usize, z: f64| Vec3::new(ring[i % 5].0, ring[i % 5].1, z);
    let level = |z: f64| -> Vec<Span> {
        let side = |i: usize| match i {
            1 => Span::new(Curve::BSpline(round(z, lean * (1.0 - z))), 0.0, a),
            _ => line(at(i, z), at(i + 1, z)),
        };
        (0..5).map(side).collect()
    };
    let (foot, head) = (round(0.0, lean), round(1.0, 0.0));
    let count = foot.control_points().len();
    let wall = |short: f64| {
        let pairs = foot.control_points().iter().zip(head.control_points());
        let net = pairs.enumerate().flat_map(|(i, (&p, &q))| {
            let s = i as f64 / (count - 1) as f64;
            [p, q + (p - q) * (short * 4.0 * s * (1.0 - s))]
        });
        let knots = (foot.knots().to_vec(), vec![0.0, 0.0, 1.0, 1.0]);
        NurbsSurface::new((3, 1), knots, (count, 2), net.collect(), None).unwrap()
    };
    let ends = vec![0.0, 0.0, w, w];
    let net = [(0.0, 0.0), (w, 0.0), (0.0, w), (w, w)].map(|(x, y)| Vec3::new(x, y, 1.0));
    let top = NurbsSurface::new((1, 1), (ends.clone(), ends), (2, 2), net.to_vec(), None).unwrap();
    let mut pieces = vec![
        Piece::bounded(Surface::Nurbs(Box::new(top)), vec![level(1.0)], "top"),
        Piece::planar(vec![level(0.0)], "low").unwrap(),
        Piece::whole(wall(0.0), "round").unwrap(),
    ];
    for i in [0, 2, 3, 4] {
        let c = [at(i, 0.0), at(i + 1, 0.0), at(i + 1, 1.0), at(i, 1.0)];
        let side = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
        pieces.push(Piece::planar(vec![side], &format!("side{i}")).unwrap());
    }
    let area = w * w - 1.0 + 0.5 * a;
    // The sector's ½∫r² at each height, integrated over the height.
    let solid = area + 0.5 * a * (lean * lean * 8.0 / 45.0 - lean * 2.0 / 3.0);
    let of_top = |b: &Brep| {
        let f = b.face_ids().next().unwrap();
        measure::face_area(b, f) - area
    };
    let mut b = sew(&pieces, crate::tol::LINEAR, "plate").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(of_top(&b).abs() < 1e-6 && (measure::volume(&b) - solid).abs() < 1e-5);
    let f = b.face_ids().nth(2).unwrap();
    b.face_mut(f).surface = Surface::Nurbs(Box::new(wall(d)));
    let imp = read(
        with_uncertainty(&write(&b, "plate").unwrap(), 1e-6).as_bytes(),
        "imp",
    )
    .unwrap();
    assert!(imp.rejected.is_empty() && check::check(&imp.brep).is_empty());
    assert!(!imp.healed.is_empty() && !imp.tolerant.is_empty());
    // The edge's own move changes the top by less than d times the round's length.
    let off = of_top(&imp.brep);
    assert!(off.abs() < a * d, "top off by {off:e} mm²");
}
