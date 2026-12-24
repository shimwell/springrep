use std::cmp::Ordering;

use super::section::{Section, Shape};
use super::{PLAIN_SEARCH, Reach};
use crate::{
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::bvh::on_segment,
    primitive::{block, torus},
    sweep::{Motion, solid},
    tol,
};

// A torus's depth has a closed form: the tube's radius less the distance from its middle circle.
#[test]
fn a_torus_section_reads_the_depth_of_a_tube() {
    let frame = Frame::new(Vec3::new(1.0, -2.0, 0.5), Vec3::new(0.3, 0.4, 1.0), Vec3::X).unwrap();
    let (big, small) = (3.0, 1.0);
    let ring = torus(&frame, big, small, "ring").unwrap();
    let section = Section::of(&ring).unwrap();
    for k in 0..500 {
        let a = k as f64 * 0.731;
        let p = Point3::new(
            4.0 * (a * 1.3).sin(),
            4.0 * (a * 0.7).cos(),
            2.0 * (a * 2.1).sin(),
        ) + frame.origin;
        let l = frame.to_local(p);
        let rho = (l.x * l.x + l.y * l.y).sqrt();
        let want = small - ((rho - big).powi(2) + l.z * l.z).sqrt();
        let got = section.depth(p);
        assert!((got - want).abs() <= 1e-12, "{got} {want} at {p:?}");
    }
}

// A box's depth has a closed form: the least of how far a point lies behind its six faces, which
// inside is the distance to the nearest face and outside minus how far it lies beyond the face
// plane it is farthest past.
#[test]
fn a_box_reads_its_depth_from_its_faces_planes() {
    let (lo, size) = (Vec3::new(1.0, -2.0, 0.5), Vec3::new(2.0, 3.0, 5.0));
    let b = block(&Frame::WORLD.translated(lo), size, "box").unwrap();
    let shape = Shape::of(&b).unwrap();
    assert!(matches!(shape, Shape::Convex(_)));
    for k in 0..500 {
        let a = k as f64 * 0.731;
        let f = Vec3::new(
            0.5 + 0.8 * (a * 1.3).sin(),
            0.5 + 0.8 * (a * 0.7).cos(),
            0.5 + 0.8 * (a * 2.1).sin(),
        );
        let d = Vec3::new(f.x * size.x, f.y * size.y, f.z * size.z);
        let want = [d.x, d.y, d.z, size.x - d.x, size.y - d.y, size.z - d.z]
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let got = shape.depth(lo + d);
        assert!((got - want).abs() <= 1e-12, "{got} {want} at {d:?}");
    }
}

/// The volume a torus (radii `big`, `small`, about `frame`) sweeps slid straight down by `drop`,
/// by the midpoint rule over upright lines `h` apart: along each, the stretches inside the torus,
/// each from its closed form `(|q|² + R² − r²)² = 4R²(|q|² − (q·a)²)`, run down by `drop` and
/// joined.
fn slid_torus_volume(frame: &Frame, big: f64, small: f64, drop: f64, h: f64) -> f64 {
    let inside = |p: Point3| {
        let l = frame.to_local(p);
        let rho = (l.x * l.x + l.y * l.y).sqrt();
        (rho - big).powi(2) + l.z * l.z < small * small
    };
    let reach = big + small;
    let (z0, z1) = (frame.origin.z - reach, frame.origin.z + reach);
    let n = ((2.0 * reach) / h).ceil() as i64;
    let steps = 400;
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let x = frame.origin.x - reach + h * (i as f64 + 0.5);
            let y = frame.origin.y - reach + h * (j as f64 + 0.5);
            let at = |k: usize| z0 + (z1 - z0) * k as f64 / steps as f64;
            let mut ends = Vec::new();
            let mut last = inside(Point3::new(x, y, at(0)));
            for k in 1..=steps {
                let now = inside(Point3::new(x, y, at(k)));
                if now != last {
                    let (mut lo, mut hi) = (at(k - 1), at(k));
                    for _ in 0..50 {
                        let m = 0.5 * (lo + hi);
                        if inside(Point3::new(x, y, m)) == last {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    ends.push(0.5 * (lo + hi));
                }
                last = now;
            }
            let mut length = 0.0;
            let mut cur: Option<(f64, f64)> = None;
            for w in ends.chunks(2) {
                let (lo, hi) = (w[0] - drop, w[1]);
                cur = match cur {
                    Some((a, b)) if lo <= b => Some((a, b.max(hi))),
                    Some((a, b)) => {
                        length += b - a;
                        Some((lo, hi))
                    }
                    None => Some((lo, hi)),
                };
            }
            if let Some((a, b)) = cur {
                length += b - a;
            }
            total += length;
        }
    }
    total * h * h
}

// A ring leaning 65° pushed straight down: past a lean of atan √((R − r)/r) its inner outline, seen
// along the push, folds into two swallowtails, and the faces it sweeps run into each other there.
// The trimmed sweep is a valid solid of the volume its upright lines add up to.
#[test]
fn a_ring_pushed_past_its_fold_is_trimmed_where_it_folds() {
    let lean = 65f64.to_radians();
    let frame = Frame::new(
        Vec3::new(0.0, 0.0, 4.0),
        Vec3::new(lean.sin(), 0.0, lean.cos()),
        Vec3::X,
    )
    .unwrap();
    let ring = torus(&frame, 3.0, 1.0, "ring").unwrap();
    let b = solid(&ring, &Motion::Slide(Vec3::new(0.0, 0.0, -8.0)), "push").unwrap();
    assert!(check::check(&b).is_empty());
    let volume = measure::volume(&b);
    let want = slid_torus_volume(&frame, 3.0, 1.0, 8.0, 0.02);
    assert!((volume - want).abs() <= 1e-4 * want, "{volume} {want}");
}

// The block under the plane z = 0 less the trimmed sweep of the leaning ring: the sweep is symmetric
// through the origin, where the ring's path is halved, so the block loses half of it. The plane
// cuts each face of the sheet's self-crossing, and the cut curve passes the vertex there twice.
#[test]
fn a_block_less_a_ring_pushed_past_its_fold_loses_half_of_it() {
    let lean = 65f64.to_radians();
    let frame = Frame::new(
        Vec3::new(0.0, 0.0, 4.0),
        Vec3::new(lean.sin(), 0.0, lean.cos()),
        Vec3::X,
    )
    .unwrap();
    let ring = torus(&frame, 3.0, 1.0, "ring").unwrap();
    let b = solid(&ring, &Motion::Slide(Vec3::new(0.0, 0.0, -8.0)), "push").unwrap();
    let block = crate::primitive::block(
        &Frame::WORLD.translated(Vec3::new(-8.0, -8.0, -8.0)),
        Vec3::new(16.0, 16.0, 8.0),
        "block",
    )
    .unwrap();
    let cut = crate::boolean::difference(&block, &b).unwrap();
    assert!(check::check(&cut).is_empty());
    let want = 2048.0 - 0.5 * measure::volume(&b);
    let got = measure::volume(&cut);
    assert!((got - want).abs() <= 1e-8 * want, "{got} {want}");
}

/// The volume within `r` of the helix of radius `a` about the z axis rising `rise` a turn, from
/// turn 0 to `turns`, by the midpoint rule over upright lines `h` apart: along each, the stretches
/// within `r` of the helix, each end pinned by bisection, the distance the least over the helix's
/// parameter (samples, then Newton steps on the squared distance).
fn helix_tube_volume(a: f64, rise: f64, turns: f64, r: f64, h: f64) -> f64 {
    let end = turns * std::f64::consts::TAU;
    let k = rise / std::f64::consts::TAU;
    let dist2 = |p: Point3, s: f64| {
        let (x, y, z) = (p.x - a * s.cos(), p.y - a * s.sin(), p.z - k * s);
        x * x + y * y + z * z
    };
    let near = |p: Point3| {
        let n = 400;
        let mut best = (f64::INFINITY, 0.0);
        for i in 0..=n {
            let s = end * i as f64 / n as f64;
            let d = dist2(p, s);
            if d < best.0 {
                best = (d, s);
            }
        }
        let mut s = best.1;
        for _ in 0..30 {
            let ds = 1e-6;
            let (f0, fp, fm) = (dist2(p, s), dist2(p, s + ds), dist2(p, s - ds));
            let g = (fp - fm) / (2.0 * ds);
            let hh = (fp - 2.0 * f0 + fm) / (ds * ds);
            if hh <= 0.0 {
                break;
            }
            s = (s - g / hh).clamp(0.0, end);
        }
        dist2(p, s).min(best.0) <= r * r
    };
    let reach = a + r;
    let (z0, z1) = (-r, k * end + r);
    let n = ((2.0 * reach) / h).ceil() as i64;
    let steps = 200;
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let x = -reach + h * (i as f64 + 0.5);
            let y = -reach + h * (j as f64 + 0.5);
            let at = |q: usize| z0 + (z1 - z0) * q as f64 / steps as f64;
            let mut last = near(Point3::new(x, y, at(0)));
            let mut from = if last { Some(at(0)) } else { None };
            for q in 1..=steps {
                let now = near(Point3::new(x, y, at(q)));
                if now != last {
                    let (mut lo, mut hi) = (at(q - 1), at(q));
                    for _ in 0..40 {
                        let m = 0.5 * (lo + hi);
                        if near(Point3::new(x, y, m)) == last {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    let z = 0.5 * (lo + hi);
                    match from.take() {
                        Some(f) => total += z - f,
                        None => from = Some(z),
                    }
                }
                last = now;
            }
        }
    }
    total * h * h
}

// A ball of radius 2 screwed two turns round a helix of radius 1.5 rising 3 a turn: the helix's
// radius of curvature, (1.5² + (3/2π)²)/1.5 ≈ 1.65, is less than the ball's, so the tube about it
// folds on its inner side, and the turns, 3 apart, run into each other. The trimmed sweep is a
// valid solid of the volume within 2 of the helix.
#[test]
fn a_ball_screwed_round_a_helix_tighter_than_itself_is_trimmed_where_it_folds() {
    let ball = crate::primitive::sphere(
        &Frame::WORLD.translated(Vec3::new(1.5, 0.0, 0.0)),
        2.0,
        "ball",
    )
    .unwrap();
    let screw = crate::sweep::Helix {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        rise: 3.0 / std::f64::consts::TAU,
        sign: 1.0,
    };
    let m = Motion::Screw {
        screw,
        from: 0.0,
        to: 2.0 * std::f64::consts::TAU,
    };
    let b = solid(&ball, &m, "screw").unwrap();
    assert!(check::check(&b).is_empty());
    let volume = measure::volume(&b);
    let want = helix_tube_volume(1.5, 3.0, 2.0, 2.0, 0.1);
    assert!((volume - want).abs() <= 2e-3 * want, "{volume} {want}");
}

fn leaning_ring() -> crate::topo::Brep {
    let lean = 65f64.to_radians();
    let frame = Frame::new(
        Vec3::new(0.0, 0.0, 4.0),
        Vec3::new(lean.sin(), 0.0, lean.cos()),
        Vec3::X,
    )
    .unwrap();
    torus(&frame, 3.0, 1.0, "ring").unwrap()
}

fn two_turns_of_a_tight_screw() -> Motion {
    Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: 3.0 / std::f64::consts::TAU,
            sign: 1.0,
        },
        from: 0.0,
        to: 2.0 * std::f64::consts::TAU,
    }
}

// The depth is read at fewer places along a point's path than its samples, and its peaks are
// climbed by another method: the deepest reach of each point is the one every sample and a
// golden-section search give, and so is whether the body reaches it. A peak at a corner of the
// depth is as sharp as the bracket of `τ` it is climbed to, times the point's speed.
#[test]
fn the_deepest_reach_is_the_one_every_sample_gives() {
    let ring = leaning_ring();
    let ball = crate::primitive::sphere(
        &Frame::WORLD.translated(Vec3::new(1.5, 0.0, 0.0)),
        2.0,
        "ball",
    )
    .unwrap();
    let drum = crate::primitive::cylinder(
        &Frame::WORLD.translated(Vec3::new(2.0, 0.0, -1.0)),
        1.0,
        2.0,
        "drum",
    )
    .unwrap();
    let turn = Motion::Turn {
        origin: Point3::ZERO,
        axis: Vec3::new(0.2, 1.0, 0.1),
        from: 0.3,
        to: 4.0,
    };
    let cases = [
        (&ring, Motion::Slide(Vec3::new(0.0, 0.0, -8.0))),
        (&ball, two_turns_of_a_tight_screw()),
        (&drum, turn),
        (&drum, Motion::Slide(Vec3::new(40.0, 3.0, 0.0))),
    ];
    for (body, motion) in &cases {
        let reach = Reach::new(body, motion, (0.0, 1.0)).unwrap();
        let (mut held, mut free) = (0, 0);
        let bbox = measure::bbox(body);
        let (mid, half) = ((bbox.min + bbox.max) * 0.5, bbox.max - bbox.min);
        for k in 0..4000 {
            let a = k as f64 * 0.917;
            let tau = (a * 0.37).sin().abs();
            // Points about the body where the motion has carried it.
            let reach_out = 0.6 * (a * 0.53).sin().abs();
            let p = motion.rate(tau).0.point(Point3::new(
                mid.x + reach_out * half.x * (a * 1.3).sin(),
                mid.y + reach_out * half.y * (a * 0.7).cos(),
                mid.z + reach_out * half.z * (a * 2.1).sin(),
            ));
            let (got, holds) = (reach.deepest(p), reach.holds(p));
            PLAIN_SEARCH.set(true);
            let (want, plain) = (reach.deepest(p), reach.holds(p));
            PLAIN_SEARCH.set(false);
            assert!(
                (got - want).abs() <= 1e-7 * reach.size,
                "{got} {want} at {p:?}"
            );
            if (want - reach.hair).abs() > 1e-7 * reach.size {
                assert_eq!(holds, plain, "{got} {want} at {p:?}");
                assert_eq!(holds, want > reach.hair);
            }
            if holds {
                held += 1;
            } else {
                free += 1;
            }
        }
        assert!(held > 200 && free > 200, "{held} {free}");
    }
}

// A trimmed sweep is the same solid whichever way the depth's peaks and the curves' points are
// searched for.
#[test]
fn a_trimmed_sweep_is_the_one_the_plain_searches_trim() {
    let ring = leaning_ring();
    let ball = crate::primitive::sphere(
        &Frame::WORLD.translated(Vec3::new(1.5, 0.0, 0.0)),
        2.0,
        "ball",
    )
    .unwrap();
    for (body, motion) in [
        (&ring, Motion::Slide(Vec3::new(0.0, 0.0, -8.0))),
        (&ball, two_turns_of_a_tight_screw()),
    ] {
        let fast = solid(body, &motion, "sw").unwrap();
        PLAIN_SEARCH.set(true);
        let plain = solid(body, &motion, "sw");
        PLAIN_SEARCH.set(false);
        assert!(check::check(&fast).is_empty());
        super::super::tests::assert_same_solid(&fast, &plain.unwrap(), 1e-9);
    }
}

// A swept sheet cut to a rectangle of its parameters is the same sweep over less of each.
#[test]
fn a_swept_sheet_cut_to_a_rectangle_keeps_its_curve_and_motion() {
    use crate::{
        geom::{Curve, Line, Surface},
        loft::rail::Rail,
        math::Vec2,
        sweep,
    };
    let line = Curve::Line(Line {
        origin: Point3::new(2.0, -3.0, 0.0),
        dir: Vec3::new(0.0, 0.6, 0.8),
    });
    let screw = sweep::Helix {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        rise: 0.3,
        sign: 1.0,
    };
    let rail = Rail::of_curve(&line, 0.0, 5.0).unwrap();
    let whole = Surface::Nurbs(Box::new(sweep::screw_sheet(&rail, &screw, 4.0).unwrap()));
    let (lo, hi) = (Vec2::new(0.7, 0.25), Vec2::new(2.9, 0.8));
    let Some(Surface::Nurbs(cut)) = super::restrict::restricted(&whole, lo, hi) else {
        panic!("a spline sheet is cut to a spline sheet");
    };
    assert_eq!(cut.domain(), ((lo.x, hi.x), (lo.y, hi.y)));
    let swept = cut.swept().expect("the cut keeps what swept it");
    for i in 0..=20 {
        for j in 0..=8 {
            let (u, v) = (
                lo.x + (hi.x - lo.x) * i as f64 / 20.0,
                lo.y + (hi.y - lo.y) * j as f64 / 8.0,
            );
            let carried = swept.motion.pose(u).point(swept.generator.eval(v));
            assert!(carried.dist(cut.eval(u, v)) <= 2.0 * sweep::SCREW_FIT);
            assert!(cut.eval(u, v).dist(whole.eval(u, v)) <= 1e-12);
        }
    }
}

fn near_orthogonal_tumble(from_deg: f64, to_deg: f64) -> Motion {
    let (lean, tilt) = (1f64.to_radians(), 89f64.to_radians());
    let (from, to) = (from_deg.to_radians(), to_deg.to_radians());
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 1.01 * from,
            to: 1.01 * to,
        }),
        Box::new(Motion::Turn {
            origin: Point3::ZERO,
            axis: Vec3::new(tilt.cos(), tilt.sin() * lean.cos(), tilt.sin() * lean.sin()),
            from: -from,
            to: -to,
        }),
    )
}

#[test]
fn trimmed_tumbling_cube() {
    let (lo, side) = (Vec3::new(2.4, -0.6, 1.4), 1.2);
    let cube = block(
        &Frame::WORLD.translated(lo),
        Vec3::new(side, side, side),
        "cube",
    )
    .unwrap();
    let (from, to) = (-75f64.to_radians(), 75f64.to_radians());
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
    let swept = super::super::moving::sweep_trimmed(&cube, &motion, "sw").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
    // The swept solid holds the cube wherever the motion has it: what the two have in common
    // is the whole cube, whose volume is its side cubed.
    for tau in [0.0, 0.3, 0.5, 1.0] {
        let mut placed = cube.clone();
        placed.transform(&motion.rate(tau).0);
        let common = crate::boolean::intersection(&swept, &placed).unwrap();
        let (v, want) = (measure::volume(&common), side * side * side);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "at {tau}: the common part {v:.10}, the cube {want:.10}"
        );
    }
}

#[test]
fn trimmed_thin_near_orthogonal_tumbling_torus() {
    let ring = torus(
        &Frame::WORLD.translated(Vec3::new(2.02, 0.0, 1.0)),
        1.0,
        0.08,
        "ring",
    )
    .unwrap();
    let motion = near_orthogonal_tumble(-180.0, 0.0);
    let ref_b = super::super::moving::sweep_by_spans(&ring, &motion, "ref").unwrap();
    let swept = super::super::moving::sweep_trimmed(&ring, &motion, "trim").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
    let (v, want) = (measure::volume(&swept), measure::volume(&ref_b));
    let rel = (v - want).abs() / want;
    assert!(rel <= 1e-6, "volume {v:.10} vs {want:.10} (rel {rel:.3e})");
}

#[test]
fn trimmed_thick_near_orthogonal_tumbling_torus() {
    let ring = torus(
        &Frame::WORLD.translated(Vec3::new(2.02, 0.0, 1.0)),
        1.0,
        0.35,
        "ring",
    )
    .unwrap();
    let motion = near_orthogonal_tumble(-180.0, 0.0);
    let ref_b = super::super::moving::sweep_by_spans(&ring, &motion, "ref").unwrap();
    let swept = super::super::moving::sweep_trimmed(&ring, &motion, "trim").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
    let (v, want) = (measure::volume(&swept), measure::volume(&ref_b));
    let rel = (v - want).abs() / want;
    assert!(rel <= 1e-6, "volume {v:.10} vs {want:.10} (rel {rel:.3e})");
}

// A block two wide slid four along x passes through the box from 0 to 6: a line along its middle
// is a unit deep in it but for a unit at each end, where its depth is the distance from the end.
#[test]
fn a_line_through_a_swept_block_is_open_only_where_it_comes_out() {
    use crate::geom::{Curve, Line};
    let b = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "box").unwrap();
    let motion = Motion::Slide(Vec3::new(4.0, 0.0, 0.0));
    let reach = Reach::new(&b, &motion, (0.0, 1.0)).unwrap();
    let (line, len) =
        Line::through(Point3::new(-2.0, 1.0, 1.0), Point3::new(8.0, 1.0, 1.0)).unwrap();
    let open = super::crossed::open_ranges(&Curve::Line(line), (0.0, len), &reach);
    // The line's parameter is its x plus 2. All of it outside the box is open. A stretch is
    // proved buried once its middle is deeper than it is long, so once it starts deeper than
    // half its length: of the ten halvings, the stretches of the sixth on, under a twentieth
    // long, leave less than that open inside the box.
    assert_eq!(open.len(), 2, "{open:?}");
    let (a, b) = (open[0], open[1]);
    assert!(a.0 == 0.0 && a.1 >= 2.0 && a.1 <= 2.05, "{open:?}");
    assert!(b.1 == len && b.0 <= 8.0 && b.0 >= 7.95, "{open:?}");
}

pub(in crate::sweep::solid) fn bevel_pinion_tooth() -> (crate::topo::Brep, Motion) {
    use crate::{
        loft::{Section, loft},
        profile::Profile,
    };
    let outer = 15.0 * 5f64.sqrt();
    let r5 = 5f64.sqrt();
    let (g, d) = (
        Vec3::new(2.0 / r5, 0.0, 1.0 / r5),
        Vec3::new(-1.0 / r5, 0.0, 2.0 / r5),
    );
    let half = |u: f64| std::f64::consts::PI / 2.0 - u * 20f64.to_radians().tan();
    let section = |s: f64| {
        let k = s / outer;
        let pts = [
            crate::math::Vec2::new(-2.5 * k, -half(-2.5) * k),
            crate::math::Vec2::new(2.5 * k, -half(2.5) * k),
            crate::math::Vec2::new(2.5 * k, half(2.5) * k),
            crate::math::Vec2::new(-2.5 * k, half(-2.5) * k),
        ];
        let prof = Profile::polygon(&pts, &["f0", "f1", "f2", "f3"]);
        let plane = Frame::new(g * s, g, d).unwrap();
        Section::new(prof, plane)
    };
    let tooth = loft(
        &[section(outer - 12.0), section(outer + 2.0)],
        true,
        "tooth",
    )
    .unwrap();
    let motion = Motion::Then(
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
    (tooth, motion)
}

pub(in crate::sweep::solid) fn hypoid_pinion_tooth() -> (crate::topo::Brep, Motion) {
    let (mut tooth, _) = bevel_pinion_tooth();
    let r5 = 5f64.sqrt();
    let phi = (24.0 / (75.0 - 5.0 * r5)).asin();
    tooth.transform(&crate::math::Transform::rotation(
        Point3::ZERO,
        Vec3::Z,
        phi,
    ));
    let motion = Motion::Then(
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
    (tooth, motion)
}

// The two below trim sweeps of many pieces, and take ten and twenty seconds each: run them with
// `cargo test --release -- --ignored trimmed_`.

#[test]
#[ignore = "takes about 20 s"]
fn trimmed_bevel_pinion_tooth() {
    let (tooth, motion) = bevel_pinion_tooth();
    let swept = super::super::moving::sweep_trimmed(&tooth, &motion, "trim").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
    // The swept solid holds the tooth at every instant: it is larger than the tooth at three.
    let at = |tau: f64| {
        let mut placed = tooth.clone();
        placed.transform(&motion.rate(tau).0);
        placed
    };
    let ends = crate::boolean::union(&at(0.0), &at(1.0)).unwrap();
    let held = measure::volume(&crate::boolean::union(&ends, &at(0.5)).unwrap());
    let v = measure::volume(&swept);
    assert!(
        v > held,
        "volume {v:.6} vs the tooth at three instants {held:.6}"
    );
}

#[test]
#[ignore = "takes about 10 s"]
fn trimmed_hypoid_pinion_tooth() {
    let (tooth, motion) = hypoid_pinion_tooth();
    let swept = super::super::moving::sweep_trimmed(&tooth, &motion, "trim").unwrap();
    let issues = check::check(&swept);
    assert!(issues.is_empty(), "{issues:?}");
}

// A prism that is not convex has its depth in closed form: the distance to its nearest side or
// end inside, less than zero outside by no more than the distance.
#[test]
fn a_prism_that_is_not_convex_has_a_closed_form_depth() {
    use crate::math::Vec2;
    let (a, w) = (30.0, 4.0);
    let pts: Vec<Vec2> = [
        (a, -w),
        (a, w),
        (w, w),
        (w, a),
        (-w, a),
        (-w, w),
        (-a, w),
        (-a, -w),
        (-w, -w),
        (-w, -a),
        (w, -a),
        (w, -w),
    ]
    .iter()
    .map(|&(x, y)| Vec2::new(x, y))
    .collect();
    let plus = crate::profile::Profile::polygon(&pts, &["plus"]);
    let low = crate::math::Frame::WORLD.translated(crate::math::Vec3::new(0.0, 0.0, -10.0));
    let b = crate::sweep::extrude(&plus, &low, 10.0, "tool").unwrap();
    let shape = Shape::of(&b).unwrap();
    assert!(matches!(shape, Shape::Prism(_)));
    let depth = |x: f64, y: f64, z: f64| shape.depth(crate::math::Point3::new(x, y, z));
    // Its middle is nearest its ends; a point along an arm, the arm's sides.
    assert!((depth(0.0, 0.0, -5.0) - 5.0).abs() < 1e-12);
    assert!((depth(0.0, 0.0, -1.0) - 1.0).abs() < 1e-12);
    assert!((depth(20.0, 1.0, -5.0) - 3.0).abs() < 1e-12);
    // Beside an arm, and in the corner between two arms.
    assert!((depth(20.0, 6.0, -5.0) + 2.0).abs() < 1e-12);
    assert!((depth(10.0, 10.0, -5.0) + 6.0).abs() < 1e-12);
    // Past an end over the middle.
    assert!((depth(0.0, 0.0, 2.0) + 2.0).abs() < 1e-12);
    // Each side of the outline runs with the inside on its left, seen along the axis.
    let Shape::Prism(prism) = &shape else {
        unreachable!();
    };
    assert_eq!(prism.sides.len(), 12);
    for &(a, b) in &prism.sides {
        let left = (b - a).perp() * (1e-3 / (b - a).norm());
        let at = |q: Vec2| {
            crate::math::Point3::ZERO
                + prism.x * q.x
                + prism.y * q.y
                + prism.axis * (0.5 * (prism.low + prism.high))
        };
        assert!(shape.depth(at(a.lerp(b, 0.5) + left)) > 0.0);
        assert!(shape.depth(at(a.lerp(b, 0.5) - left)) < 0.0);
    }
}

/// The outline through `pts`, straight from each to the next, but for the stretch from the last
/// back to the first, which is `closing` where one is given.
fn outline(
    pts: &[(f64, f64)],
    closing: Option<crate::geom::NurbsCurve>,
) -> crate::profile::Profile {
    use crate::math::Vec2;
    use crate::profile::{NamedSegment, Profile, Segment};
    let at = |k: usize| Vec2::new(pts[k % pts.len()].0, pts[k % pts.len()].1);
    let mut sides: Vec<NamedSegment> = (0..pts.len() - 1)
        .map(|k| {
            NamedSegment::new(
                Segment::Line {
                    a: at(k),
                    b: at(k + 1),
                },
                format!("side{k}"),
            )
        })
        .collect();
    sides.push(NamedSegment::new(
        match closing {
            Some(curve) => Segment::Nurbs {
                curve,
                reversed: false,
            },
            None => Segment::Line {
                a: at(pts.len() - 1),
                b: at(0),
            },
        },
        "closing",
    ));
    Profile::outline(sides)
}

/// Points scattered through the box from `lo` to `hi`, the same every run.
fn scattered(lo: Point3, hi: Point3, n: usize) -> Vec<Point3> {
    let frac = |x: f64| x - x.floor();
    (1..=n)
        .map(|k| {
            let k = k as f64;
            Point3::new(
                lo.x + (hi.x - lo.x) * frac(k * 0.754877666),
                lo.y + (hi.y - lo.y) * frac(k * 0.569840291),
                lo.z + (hi.z - lo.z) * frac(k * 0.430159709),
            )
        })
        .collect()
}

// An L-shaped prism is two boxes joined: a point outside it is as far from it as from the nearer
// box, and a point inside as far from its surface as from the nearest of its six sides' lines
// and its two ends. The meshed depth is that distance wherever it is under twice the mesh's
// deflection, never farther from zero than it, of its sign, and no faster to change than the
// point moves.
#[test]
fn a_meshed_body_reads_an_l_shaped_prisms_depth() {
    let corners = [
        (0.0, 0.0),
        (3.0, 0.0),
        (3.0, 1.0),
        (1.0, 1.0),
        (1.0, 2.0),
        (0.0, 2.0),
    ];
    let height = 1.5;
    let body = crate::sweep::extrude(&outline(&corners, None), &Frame::WORLD, height, "l").unwrap();
    assert!(check::check(&body).is_empty());
    let shape = super::body::Body::of(&body).unwrap();
    let outside = |p: Point3, lo: (f64, f64), hi: (f64, f64)| {
        let d = |x: f64, a: f64, b: f64| (a - x).max(x - b).max(0.0);
        (d(p.x, lo.0, hi.0).powi(2) + d(p.y, lo.1, hi.1).powi(2) + d(p.z, 0.0, height).powi(2))
            .sqrt()
    };
    let inside = |p: Point3| {
        let mut least = p.z.min(height - p.z);
        let flat = |&(x, y): &(f64, f64)| Point3::new(x, y, p.z);
        for (a, b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
            least = least.min(p.dist(on_segment(p, flat(a), flat(b))));
        }
        least
    };
    let held = |p: Point3| {
        p.z > 0.0
            && p.z < height
            && ((p.x > 0.0 && p.x < 3.0 && p.y > 0.0 && p.y < 1.0)
                || (p.x > 0.0 && p.x < 1.0 && p.y > 0.0 && p.y < 2.0))
    };
    let want = |p: Point3| {
        if held(p) {
            inside(p)
        } else {
            -outside(p, (0.0, 0.0), (3.0, 1.0)).min(outside(p, (0.0, 0.0), (1.0, 2.0)))
        }
    };
    let pts = scattered(
        Point3::new(-0.5, -0.5, -0.5),
        Point3::new(3.5, 2.5, 2.0),
        4000,
    );
    let depths: Vec<f64> = pts.iter().map(|&p| shape.depth(p)).collect();
    let mut exact = 0;
    let mut least = f64::INFINITY;
    for (&p, &got) in pts.iter().zip(&depths) {
        let d = want(p);
        least = least.min(d.abs());
        assert!(got.abs() <= d.abs() + 1e-12, "{got} past {d} at {p:?}");
        assert!(got * d >= 0.0, "{got} against {d} at {p:?}");
        if (got - d).abs() <= 1e-12 {
            exact += 1;
        }
    }
    // Near the surface the depth is the distance itself: the points nearest it are among them.
    for (&p, &got) in pts.iter().zip(&depths) {
        let d = want(p);
        if d.abs() <= 2.0 * least.max(1e-4) {
            assert!((got - d).abs() <= 1e-12, "{got} {d} at {p:?}");
        }
    }
    assert!(exact > 0);
    for (i, &p) in pts.iter().enumerate().step_by(7) {
        let j = (i * 31 + 17) % pts.len();
        let gap = (depths[i] - depths[j]).abs();
        assert!(
            gap <= p.dist(pts[j]) + 1e-12,
            "{gap} over {}",
            p.dist(pts[j])
        );
    }
}

// A point a little way off a spline face along its normal, clear of the face's edges, has the
// place it was stepped from as its foot: its depth is the step, to the sign.
#[test]
fn a_meshed_body_reads_the_depth_off_a_spline_face_exactly() {
    use crate::geom::Surface;
    let body = wavy_bar(&Frame::WORLD, 1.0);
    assert!(check::check(&body).is_empty());
    let shape = Shape::of(&body).unwrap();
    assert!(matches!(shape, Shape::Meshed(_)));
    let f = body
        .face_ids()
        .find(|&f| !matches!(body.face(f).surface, Surface::Plane(_)))
        .unwrap();
    let face = body.face(f);
    let dom = crate::boolean::face_domain(&body, f);
    let size = measure::bbox(&body).diagonal();
    let mut read = 0;
    for uv in dom.interior_points() {
        let q = face.surface.eval(uv.x, uv.y);
        let own = face.surface.normal(uv.x, uv.y);
        let out = if face.reversed { -own } else { own };
        // Clear of the ends and the flat bottom by more than the steps.
        if q.z < 0.2 || q.z > 1.8 || q.y < 0.3 {
            continue;
        }
        for step in [1e-9, 1e-6, 1e-5].map(|h| h * size) {
            for way in [1.0, -1.0] {
                let got = shape.depth(q + out * (way * step));
                assert!(
                    (got + way * step).abs() <= 1e-12,
                    "{got} for {step} at {q:?}"
                );
                read += 1;
            }
        }
    }
    assert!(read > 0);
}

/// The knots of a cubic spline over `[0, 1]` that ends at its first and last control points, with
/// `inner` between.
pub(in crate::sweep::solid) fn cubic_knots(inner: &[f64]) -> Vec<f64> {
    [&[0.0; 4], inner, &[1.0; 4]].concat()
}

/// A bar under one cubic spline from (3, 0) round to (0, 0), 2 thick, all `scale` times as
/// large, drawn in `frame`.
fn wavy_bar(frame: &Frame, scale: f64) -> crate::topo::Brep {
    use crate::geom::NurbsCurve;
    let ctrl = [(3.0, 0.0), (3.0, 1.5), (1.5, 0.6), (0.0, 1.6), (0.0, 0.0)]
        .iter()
        .map(|&(x, y)| Point3::new(scale * x, scale * y, 0.0))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let top = NurbsCurve::new(3, knots, ctrl, None).unwrap();
    let profile = outline(&[(0.0, 0.0), (3.0 * scale, 0.0)], Some(top));
    crate::sweep::extrude(&profile, frame, 2.0 * scale, "wavy").unwrap()
}

// A solid's mesh closes, and holds a point clear of the faces just where rays find the solid
// does.
#[test]
fn a_closed_mesh_holds_the_points_its_solid_does() {
    let body = wavy_bar(&Frame::WORLD, 1.0);
    let meshed = super::body::Body::of(&body).unwrap();
    assert!(meshed.closed());
    let rays = crate::rays::Rays::new(&body).unwrap();
    let pts = scattered(
        Point3::new(-0.5, -0.5, -0.5),
        Point3::new(3.5, 2.0, 2.5),
        2000,
    );
    let (mut inside, mut outside) = (0, 0);
    for p in pts {
        // Clear of the faces by far more than the mesh's deflection.
        if meshed.depth(p).abs() < 0.05 {
            continue;
        }
        let want = rays.holds(p).unwrap();
        assert_eq!(meshed.meshed(p), Some(want), "{p:?}");
        if want {
            inside += 1;
        } else {
            outside += 1;
        }
    }
    assert!(inside > 100 && outside > 100, "{inside} {outside}");
}

// Past an edge of less than a right angle at a spline face's end, the face's nearest point is held
// at the end of its parameters, where its normal says inside for points outside: there the edge is
// nearest, and the side is found another way.
#[test]
fn a_point_past_a_spline_faces_sharp_edge_is_outside() {
    use crate::{
        geom::NurbsCurve,
        math::Vec2,
        profile::{NamedSegment, Profile, Segment},
    };
    // An arch that leaves its base at 45 degrees at either end, extruded.
    let ctrl =
        [(3.0, 0.0), (2.0, 1.0), (1.0, 1.0), (0.0, 0.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let arch = NurbsCurve::new(3, cubic_knots(&[]), ctrl.to_vec(), None).unwrap();
    let base = Segment::Line {
        a: Vec2::ZERO,
        b: Vec2::new(3.0, 0.0),
    };
    let arch = Segment::Nurbs {
        curve: arch,
        reversed: false,
    };
    let sides = vec![
        NamedSegment::new(base, "base"),
        NamedSegment::new(arch, "arch"),
    ];
    let body = crate::sweep::extrude(&Profile::outline(sides), &Frame::WORLD, 2.0, "arch").unwrap();
    let solid = super::body::Body::of(&body).unwrap();
    // Round each edge, clear of both faces.
    for deg in (0..360).step_by(5) {
        let (sin, cos) = f64::from(deg).to_radians().sin_cos();
        if [0, 45].contains(&deg) {
            continue;
        }
        for (x, way) in [(0.0, 1.0), (3.0, -1.0)] {
            let p = Point3::new(x + way * 0.01 * cos, 0.01 * sin, 1.0);
            assert_eq!(solid.depth(p) > 0.0, deg < 45, "{deg} degrees at {x}");
        }
    }
    // A thread's crest and flank, both spline surfaces: its distance from the axis is 12.0217, and the crest's is 12.
    let thread = crate::sweep::solid::carve::tests::cored_thread();
    let p = Point3::new(0.4161052590775445, -12.01448817384489, 4.681865536408636);
    let depth = super::body::Body::of(&thread).unwrap().depth(p);
    assert!((depth + (p.x.hypot(p.y) - 12.0)).abs() < 0.01, "{depth}");
}

/// A gear of `n` teeth about z, 1 out to its tips, a tenth thick, its flanks curved: each tooth
/// two spline flanks with a flat tip and a flat root between.
fn gear(n: usize) -> crate::topo::Brep {
    use crate::{
        geom::NurbsCurve,
        math::Vec2,
        profile::{NamedSegment, Profile, Segment},
    };
    let step = std::f64::consts::TAU / n as f64;
    let (root, tip) = (1.0 - 0.6 * step, 1.0);
    let at = |r: f64, a: f64| Vec2::new(r * (a * step).cos(), r * (a * step).sin());
    let line = |a: Vec2, b: Vec2| Segment::Line { a, b };
    // A flank between two of its ends' places round the gear, bowed out of the tooth.
    let flank = |a: Vec2, b: Vec2, bow: f64| {
        let side = (b - a) * bow;
        let side = Vec2::new(side.y, -side.x);
        let ctrl = [a, a.lerp(b, 0.3) + side, a.lerp(b, 0.7) + side, b]
            .map(|p| Point3::new(p.x, p.y, 0.0));
        let knots = cubic_knots(&[]);
        Segment::Nurbs {
            curve: NurbsCurve::new(3, knots, ctrl.to_vec(), None).unwrap(),
            reversed: false,
        }
    };
    let sides = (0..n).flat_map(|k| {
        let k = k as f64;
        [
            line(at(root, k), at(root, k + 0.3)),
            flank(at(root, k + 0.3), at(tip, k + 0.5), 0.1),
            line(at(tip, k + 0.5), at(tip, k + 0.8)),
            flank(at(tip, k + 0.8), at(root, k + 1.0), 0.1),
        ]
    });
    let sides = sides
        .enumerate()
        .map(|(i, s)| NamedSegment::new(s, format!("s{i}")));
    crate::sweep::extrude(
        &Profile::outline(sides.collect()),
        &Frame::WORLD,
        0.1,
        "gear",
    )
    .unwrap()
}

// Reads a depth from a foot near the mesh's nearest pieces, with the few trims near it, and from
// every piece, edge and trim: the same.
#[test]
fn a_near_depth_is_the_least_over_every_face_and_edge() {
    let thread = crate::sweep::solid::carve::tests::cored_thread();
    let wavy = wavy_bar(&Frame::WORLD, 1.0);
    let hole = Frame::WORLD.translated(Vec3::new(1.0, 1.0, -0.1));
    let bored = crate::boolean::difference(
        &block(&Frame::WORLD, Vec3::new(2.0, 2.0, 1.0), "block").unwrap(),
        &crate::primitive::cylinder(&hole, 0.4, 1.2, "hole").unwrap(),
    )
    .unwrap();
    for (name, body) in [
        ("gear", gear(24)),
        ("thread", thread),
        ("wavy", wavy),
        ("bored", bored),
    ] {
        let solid = super::body::Body::of(&body).unwrap();
        let seed = crate::mesh::seed_mesh(&body).unwrap();
        let (m, delta) = (&seed.mesh, seed.options.linear);
        let size = measure::bbox(&body).diagonal();
        let every = (m.triangles.len() / 60).max(1);
        for (k, t) in m.triangles.iter().enumerate().step_by(every) {
            let corner = |k: usize| m.positions[t[k] as usize];
            let (a, b, c) = (corner(0), corner(1), corner(2));
            let n = (b - a).cross(c - a).unit_or_zero();
            let w = 0.1 + 0.8 * (k as f64 * 0.618).fract();
            for off in [-20.0, -3.0, -0.5, 0.5, 3.0, 20.0] {
                let p = a + (b - a) * (w * 0.95) + (c - a) * ((1.0 - w) * 0.95) + n * (off * delta);
                let (d, whole) = (solid.nearest_within(p, size).0, solid.nearest_of_all(p));
                assert!(
                    (d - whole).abs() <= tol::LINEAR,
                    "{name} {p:?}: {d} {whole}"
                );
            }
        }
    }
}

// The winding read from a tree of the trims is the winding of them all, and no trim passes within
// the radius it tells.
#[test]
fn a_winding_by_the_tree_is_the_winding_of_every_trim() {
    let bodies = [gear(24), crate::sweep::solid::carve::tests::cored_thread()];
    for body in &bodies {
        let rays = crate::rays::Rays::new(body).unwrap();
        for f in body.face_ids() {
            let dom = rays.domain(f);
            let chains = dom.chains();
            let span = dom.hi - dom.lo;
            for i in 0..17 {
                for j in 0..17 {
                    let at = |k: i32| -0.1 + 1.2 * f64::from(k) / 16.0;
                    let uv = dom.lo + Vec2::new(span.x * at(i), span.y * at(j));
                    let (whole, clear) = dom.winding_clear(uv);
                    let (turns, near) = dom.winding_by(&chains, uv);
                    assert_eq!(turns, whole);
                    assert!(near <= clear * (1.0 + 1e-12), "{near} {clear}");
                }
            }
        }
    }
}

/// What [`deepest_outside`] finds: the deepest depth read and its instant, a true bound on
/// the depth over the instants searched, and how many depths it read.
#[derive(Clone, Copy, Debug)]
pub(in crate::sweep::solid) struct Outside {
    pub best: f64,
    pub at: f64,
    pub upper: f64,
    pub reads: usize,
}

/// A gap of the search over instants: its upper bound, its ends and their depths, ordered by
/// the bound.
struct Gap(f64, f64, f64, f64, f64);

impl Ord for Gap {
    fn cmp(&self, o: &Gap) -> Ordering {
        self.0.total_cmp(&o.0)
    }
}

impl PartialOrd for Gap {
    fn partial_cmp(&self, o: &Gap) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Eq for Gap {}

impl PartialEq for Gap {
    fn eq(&self, o: &Gap) -> bool {
        self.cmp(o).is_eq()
    }
}

/// The deepest `reach`'s body reaches `p` at the instants of its span outside `windows`, searched by
/// the method of Piyavskii and Shubert (B. O. Shubert, "A sequential method seeking the global
/// maximum of a function", SIAM J. Numer. Anal. 9(3), 1972) with `speed` a true bound on how
/// fast the point moves through the body's frame, so on how fast its depth changes: between
/// two instants read the depth rises no higher than where lines of that slope from the two
/// meet. The highest such bound is read next, until the deepest found exceeds `stop.1`, the
/// bound falls to `stop.0` or below, or neither can happen: the deepest found exceeds
/// `stop.0` and the bound is no more than `stop.1`. With `settle`, it goes on until the bound
/// is within `settle` of the deepest found. At most `reads` depths are read, a fail-safe:
/// the answer then holds its bound as it stands.
pub(in crate::sweep::solid) fn deepest_outside(
    reach: &Reach,
    p: Point3,
    windows: &[(f64, f64)],
    speed: f64,
    stop: (f64, f64),
    settle: Option<f64>,
    reads: usize,
) -> Outside {
    let mut pieces: Vec<(f64, f64)> = vec![reach.span()];
    for &(w0, w1) in windows {
        pieces = pieces
            .into_iter()
            .flat_map(|(x, y)| [(x, y.min(w0)), (x.max(w1), y)])
            .filter(|(x, y)| x <= y)
            .collect();
    }
    let mut out = Outside {
        best: f64::NEG_INFINITY,
        at: f64::NAN,
        upper: f64::NEG_INFINITY,
        reads: 0,
    };
    // Each gap between two instants read: its upper bound, its ends and their depths, the
    // highest bound first.
    let mut gaps: std::collections::BinaryHeap<Gap> = std::collections::BinaryHeap::new();
    let read = |t: f64, out: &mut Outside| {
        let d = reach.depth_at(p, t);
        out.reads += 1;
        if d > out.best {
            out.best = d;
            out.at = t;
        }
        d
    };
    let roof = |x: f64, fx: f64, y: f64, fy: f64| 0.5 * (fx + fy + speed * (y - x));
    for &(x, y) in &pieces {
        let fx = read(x, &mut out);
        if y > x {
            let fy = read(y, &mut out);
            gaps.push(Gap(roof(x, fx, y, fy), x, fx, y, fy));
        }
    }
    loop {
        let top = gaps.peek().map(|g| g.0);
        out.upper = top.map_or(out.best, |u| u.max(out.best));
        let done = out.best > stop.1
            || out.upper <= stop.0
            || match settle {
                Some(s) => out.upper - out.best <= s,
                None => out.best > stop.0 && out.upper <= stop.1,
            };
        if top.is_none() || done || out.reads >= reads {
            break;
        }
        let Some(Gap(_, x, fx, y, fy)) = gaps.pop() else {
            break;
        };
        // Where the two lines meet, kept inside the gap.
        let m = (0.5 * (x + y) + (fy - fx) / (2.0 * speed)).clamp(x, y);
        if !(m > x && m < y) {
            // The gap is too short to part: its bound is its higher end.
            continue;
        }
        let fm = read(m, &mut out);
        gaps.push(Gap(roof(x, fx, m, fm), x, fx, m, fm));
        gaps.push(Gap(roof(m, fm, y, fy), m, fm, y, fy));
    }
    out
}

// A block two wide slid four along x holds the point (3, 1, 1) a unit deep at τ = 1/2 and as deep
// as its nearer end face elsewhere, `min(1, 3 − 4τ, 4τ − 1)`: outside the window from 0.4 to 0.6
// the deepest is 0.6, at the window's two edges, which the search settles on and bounds.
#[test]
fn the_deepest_depth_outside_a_window_is_found_and_bounded() {
    let b = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "box").unwrap();
    let motion = Motion::Slide(Vec3::new(4.0, 0.0, 0.0));
    let reach = Reach::new(&b, &motion, (0.0, 1.0)).unwrap();
    let p = Point3::new(3.0, 1.0, 1.0);
    let whole = deepest_outside(
        &reach,
        p,
        &[],
        4.0,
        (f64::NEG_INFINITY, 2.0),
        Some(1e-9),
        1 << 16,
    );
    assert!(
        (whole.best - 1.0).abs() <= 1e-9 && whole.upper - whole.best <= 1e-9,
        "{whole:?}"
    );
    let o = deepest_outside(
        &reach,
        p,
        &[(0.4, 0.6)],
        4.0,
        (f64::NEG_INFINITY, 2.0),
        Some(1e-9),
        1 << 16,
    );
    assert!((o.best - 0.6).abs() <= 1e-12, "{o:?}");
    assert!(o.upper >= o.best && o.upper - o.best <= 1e-9, "{o:?}");
    assert!(
        (o.at - 0.4).abs() <= 1e-12 || (o.at - 0.6).abs() <= 1e-12,
        "{o:?}"
    );
    // Stopped once past a depth, or once proved short of one.
    let past = deepest_outside(&reach, p, &[], 4.0, (-1.0, 0.5), None, 1 << 16);
    assert!(past.best > 0.5);
    let short = deepest_outside(&reach, p, &[(0.2, 0.8)], 4.0, (0.25, 0.9), None, 1 << 16);
    assert!(short.upper <= 0.25, "{short:?}");
}
