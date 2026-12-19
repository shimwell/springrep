// `offset_faces` and `move_faces` take the caller's maps.
#![allow(clippy::disallowed_types)]

use super::*;
use crate::{measure, profile::Profile, sweep, topo::FaceName};
use std::collections::HashMap;

fn cube() -> Brep {
    let p = Profile::rect(Vec2::ZERO, 10.0, 10.0);
    sweep::extrude(&p, &Frame::WORLD, 10.0, "box").unwrap()
}

fn face(b: &Brep, name: &str) -> FaceId {
    let n = FaceName::new("box", name);
    b.face_ids()
        .find(|&f| b.face(f).names.contains(&n))
        .unwrap()
}

fn frame(b: &Brep, f: FaceId) -> Frame {
    plane_of(&b.face(f).surface).unwrap()
}

// The 10 mm cube's top raised 5 mm: 10 · 10 · 15.
#[test]
fn raising_the_top_stretches_the_sides() {
    let b = cube();
    let top = face(&b, "end");
    let fr = frame(&b, top).translated(Vec3::Z * 5.0);
    let out = move_planes(&b, &crate::hash::HashMap::from_iter([(top, fr)])).unwrap();
    assert!((measure::volume(&out) - 1500.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 6);
}

// One side tilted about its bottom edge until its top edge is 2 mm in: a wedge of 10 · 2 · 10 / 2
// comes off.
#[test]
fn tilting_a_side_about_its_foot_takes_off_a_wedge() {
    let b = cube();
    let side = face(&b, "u_max");
    let old = frame(&b, side);
    let n = old.z;
    let tilted = (n * 10.0 + Vec3::Z * 2.0).unit().unwrap();
    let foot = old.origin - Vec3::Z * old.origin.z;
    let fr = Frame::new(foot, tilted, old.x).unwrap();
    let out = move_planes(&b, &crate::hash::HashMap::from_iter([(side, fr)])).unwrap();
    assert!((measure::volume(&out) - 900.0).abs() < 1e-9);
}

// A 20 × 20 × 10 block with every wall drafted about its foot: at 0.5 rad the top shrinks to
// 20 − 2·10·tan 0.5 across, and past 45° it crosses itself both ways, so its loop keeps its sense
// and only its edges show it inside out.
#[test]
fn a_draft_past_the_apex_is_refused() {
    let p = Profile::rect(Vec2::ZERO, 20.0, 20.0);
    let b = sweep::extrude(&p, &Frame::WORLD, 10.0, "box").unwrap();
    let drafted = |a: f64| {
        let mut moved = crate::hash::HashMap::default();
        for name in ["u_min", "u_max", "v_min", "v_max"] {
            let f = face(&b, name);
            let fr = frame(&b, f);
            let n = if b.face(f).reversed { -fr.z } else { fr.z };
            let tilted = n * a.cos() + Vec3::Z * a.sin();
            let z = if b.face(f).reversed { -tilted } else { tilted };
            let foot = fr.origin - Vec3::Z * fr.origin.z;
            moved.insert(f, Frame::new(foot, z, fr.x).unwrap());
        }
        move_planes(&b, &moved)
    };
    let top = 20.0 - 20.0 * 0.5f64.tan();
    let want = 10.0 / 3.0 * (400.0 + top * top + 20.0 * top);
    assert!((measure::volume(&drafted(0.5).unwrap()) - want).abs() < 1e-9);
    for a in [std::f64::consts::FRAC_PI_4 + 1e-6, 0.79, 0.9] {
        assert!(matches!(drafted(a), Err(Error::InvalidResult(_))), "{a}");
    }
}

#[test]
fn a_curved_face_at_a_moved_corner_is_unsupported() {
    let p = Profile::circle(Vec2::ZERO, 10.0);
    let b = sweep::extrude(&p, &Frame::WORLD, 10.0, "box").unwrap();
    let top = face(&b, "end");
    let fr = frame(&b, top).translated(Vec3::Z * 5.0);
    assert!(matches!(
        move_planes(&b, &crate::hash::HashMap::from_iter([(top, fr)])),
        Err(Error::Unsupported(_))
    ));
}

// A C of 30 × 30 with 6 mm arms, 5 mm tall; a lip x 22..30, y 6..10 rises from the lower arm and
// one x 24..28, y 20..24 hangs from the upper. Raising the lower lip's tip from y 10 to 15 adds
// 8 · 5 · 5; raising it to 22 drives it through the upper lip, which no face of it shares an edge
// with, so only a test of every face against every other finds it.
#[test]
fn a_tip_moved_through_the_other_tip_is_refused() {
    let pts = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (22.0, 10.0),
        (22.0, 6.0),
        (6.0, 6.0),
        (6.0, 24.0),
        (24.0, 24.0),
        (24.0, 20.0),
        (28.0, 20.0),
        (28.0, 24.0),
        (30.0, 24.0),
        (30.0, 30.0),
        (0.0, 30.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let b = sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 5.0, "box").unwrap();
    let tip = face(&b, "e2");
    let raised = |dy: f64| {
        let fr = frame(&b, tip).translated(Vec3::Y * dy);
        move_planes(&b, &crate::hash::HashMap::from_iter([(tip, fr)]))
    };
    let v0 = measure::volume(&b);
    assert!((measure::volume(&raised(5.0).unwrap()) - v0 - 200.0).abs() < 1e-9);
    assert!(matches!(raised(12.0), Err(Error::InvalidResult(_))));
}

#[test]
fn a_spline_walled_prism_offset_inward_holds_steiners_area() {
    // A closed spline through 24 points of an ellipse 12 × 8, extruded 10, every face moved 1 mm
    // in. The spline's side has no exact offset of its own kind; its curve's offset is fitted and
    // extruded. By Steiner's formula an inward offset t of a smooth convex outline (t below its
    // least radius of curvature, here 8²/12 > 5) has area A − P·t + π·t², so the moved prism holds
    // (A − P + π)·8, A and P the outline's area and perimeter, read from the prism itself.
    let pts: Vec<Vec2> = (0..24)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / 24.0;
            Vec2::new(12.0 * a.cos(), 8.0 * a.sin())
        })
        .collect();
    let p = Profile::points(&pts, crate::profile::PointsInterp::PeriodicSpline, "wall").unwrap();
    let b = sweep::extrude(&p, &Frame::WORLD, 10.0, "can").unwrap();
    let area = measure::volume(&b) / 10.0;
    let perimeter = (measure::area(&b) - 2.0 * area) / 10.0;
    let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -1.0)).collect();
    let moved = offset_faces(&b, &by).unwrap();
    assert!(check::check(&moved).is_empty());
    let want = (area - perimeter + std::f64::consts::PI) * 8.0;
    let got = measure::volume(&moved);
    assert!((got - want).abs() < 1e-8 * want, "{got} for {want}");
}

/// A closed spline through `n` points of the ellipse 12 × 8, as the prism above has.
fn spline_outline(n: usize) -> Profile {
    let pts: Vec<Vec2> = (0..n)
        .map(|k| {
            let a = std::f64::consts::TAU * k as f64 / n as f64;
            Vec2::new(12.0 * a.cos(), 8.0 * a.sin())
        })
        .collect();
    Profile::points(&pts, crate::profile::PointsInterp::PeriodicSpline, "wall").unwrap()
}

/// The ellipse 12 × 8 itself.
fn ellipse_outline() -> Profile {
    let wall = crate::profile::Segment::Ellipse {
        center: Vec2::ZERO,
        rotation: 0.0,
        major: 12.0,
        minor: 8.0,
        start: 0.0,
        sweep: std::f64::consts::TAU,
    };
    Profile::outline(vec![crate::profile::NamedSegment::new(wall, "wall")])
}

/// `p` extruded 10 with the rims at each of `ends` (`start`, `end`) filleted `r`, and its
/// outline's area and perimeter read from the prism before the fillet.
fn rounded_can(p: &Profile, ends: &[&str], r: f64) -> (Brep, f64, f64) {
    let can = sweep::extrude(p, &Frame::WORLD, 10.0, "can").unwrap();
    let area = measure::volume(&can) / 10.0;
    let perimeter = (measure::area(&can) - 2.0 * area) / 10.0;
    let ends: Vec<String> = ends.iter().map(|e| format!("can.{e}")).collect();
    let pairs: Vec<(&str, &str)> = ends.iter().map(|e| (e.as_str(), "can.wall")).collect();
    let b = crate::blend::fillet(&can, &pairs, r, "round").unwrap();
    (b, area, perimeter)
}

/// The volume of a can of [`rounded_can`] with `rims` of its rims rounded, shrunk by `d` below
/// `r`. A round meets its end and the wall tangentially, and both joins move `d` along their
/// shared normal. Away from the rounds each section is the outline's inward offset by `d`; over
/// a round, which keeps its centre while its radius becomes ρ = r − d, the offset is
/// δ = r − √(ρ² − s²) at s from where it meets the wall. By Steiner's formula a section holds
/// A − P·δ + π·δ², and over a round ∫δ = rρ − πρ²/4 and ∫δ² = r²ρ − πrρ²/2 + 2ρ³/3.
fn rounded_can_shrunk(area: f64, perimeter: f64, rims: f64, r: f64, d: f64) -> f64 {
    let (pi, rho) = (std::f64::consts::PI, r - d);
    let round = area * rho - perimeter * (r * rho - pi * rho * rho / 4.0)
        + pi * (r * r * rho - pi * r * rho * rho / 2.0 + 2.0 * rho.powi(3) / 3.0);
    (area - perimeter * d + pi * d * d) * (10.0 - rims * r - (2.0 - rims) * d) + rims * round
}

/// The volume of a can of [`rounded_can`] with `rims` of its rims rounded, grown by `d`. Each
/// section is the outline's offset by a signed e out, which holds A + P·e + π·e². A sharp rim is
/// rounded at d, e = √(d² − z²) over the d past its end, which adds A·d + P·πd²/4 + π·2d³/3. The
/// wall moves d out, and a round keeps its centre with its radius R = r + d, e = √(R² − s²) − r
/// at s past where it met the wall: ∫e = πR²/4 − rR and ∫e² = 2R³/3 − πrR²/2 + r²R.
fn rounded_can_grown(area: f64, perimeter: f64, rims: f64, r: f64, d: f64) -> f64 {
    let (pi, big_r) = (std::f64::consts::PI, r + d);
    let sharp = area * d + perimeter * pi * d * d / 4.0 + pi * 2.0 * d.powi(3) / 3.0;
    let round = area * big_r
        + perimeter * (pi * big_r * big_r / 4.0 - r * big_r)
        + pi * (2.0 * big_r.powi(3) / 3.0 - pi * r * big_r * big_r / 2.0 + r * r * big_r);
    (2.0 - rims) * sharp + (area + perimeter * d + pi * d * d) * (10.0 - rims * r) + rims * round
}

#[test]
fn a_spline_walled_can_with_a_rounded_rim_offset_inward_holds_steiners_area() {
    let spline = spline_outline(24);
    let cases = [
        (spline.clone(), &["end"][..], 1.0, 0.3),
        (spline.clone(), &["end"], 2.0, 1.2),
        (spline.clone(), &["end"], 1.0, 0.1),
        (spline.clone(), &["start"], 1.0, 0.3),
        (spline.clone(), &["start", "end"], 1.0, 0.3),
        (spline_outline(12), &["end"], 1.0, 0.3),
        (ellipse_outline(), &["end"], 1.0, 0.3),
    ];
    for (p, ends, r, d) in cases {
        let (b, area, perimeter) = rounded_can(&p, ends, r);
        // The can read back from its own encoding, as a saved part is.
        let read =
            crate::codec::from_bytes(&crate::codec::to_bytes(std::slice::from_ref(&b))).unwrap();
        let rims = ends.len() as f64;
        let want = rounded_can_shrunk(area, perimeter, rims, r, d);
        let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -d)).collect();
        for moved in [
            crate::edit::offset(&b, -d, "o").unwrap(),
            offset_faces(&b, &by).unwrap(),
            crate::edit::offset(&read[0], -d, "o").unwrap(),
        ] {
            assert_eq!(moved.face_count(), 3 + ends.len());
            assert!(check::check(&moved).is_empty());
            let bbox = measure::bbox(&moved);
            assert!((bbox.min.z - d).abs() < 1e-9 && (bbox.max.z - 10.0 + d).abs() < 1e-9);
            let got = measure::volume(&moved);
            assert!((got - want).abs() < 1e-8 * want, "{got} for {want}");
        }
    }
}

#[test]
fn a_spline_walled_can_with_a_rounded_rim_grows_and_shells_by_steiners_area() {
    let spline = spline_outline(24);
    let cases = [
        (spline.clone(), &["end"][..], 1.0, 0.3),
        (spline.clone(), &["end"], 1.0, 0.1),
        (spline.clone(), &["start"], 1.0, 0.3),
        (spline.clone(), &["start", "end"], 1.0, 0.3),
        (ellipse_outline(), &["end"], 1.0, 0.3),
    ];
    for (p, ends, r, d) in cases {
        let (b, area, perimeter) = rounded_can(&p, ends, r);
        let want = rounded_can_grown(area, perimeter, ends.len() as f64, r, d);
        let moved = crate::edit::offset(&b, d, "o").unwrap();
        assert_eq!(moved.face_count(), 5);
        assert!(check::check(&moved).is_empty());
        let got = measure::volume(&moved);
        assert!((got - want).abs() < 1e-8 * want, "{got} for {want}");
    }
    // A shell open at the bottom has that face stay where it is: inward, the cavity runs down to
    // it; outward, the bottom rim is not rounded.
    let (pi, r, d) = (std::f64::consts::PI, 1.0, 0.3);
    let (b, area, perimeter) = rounded_can(&spline, &["end"], r);
    let solid = rounded_can_shrunk(area, perimeter, 1.0, r, 0.0);
    let cavity =
        rounded_can_shrunk(area, perimeter, 1.0, r, d) + (area - perimeter * d + pi * d * d) * d;
    let sharp = area * d + perimeter * pi * d * d / 4.0 + pi * 2.0 * d.powi(3) / 3.0;
    let outer = rounded_can_grown(area, perimeter, 1.0, r, d) - sharp;
    let open: Vec<FaceId> = crate::pick::faces_named(&b, "can.start")
        .into_iter()
        .collect();
    for (wall, want) in [
        (crate::edit::Wall::Inward, solid - cavity),
        (crate::edit::Wall::Outward, outer - solid),
    ] {
        let moved = crate::edit::shell(&b, &open, d, wall, "s").unwrap();
        assert_eq!(moved.face_count(), 7);
        assert!(check::check(&moved).is_empty());
        let got = measure::volume(&moved);
        assert!((got - want).abs() < 1e-8 * want, "{got} for {want}");
    }
}

#[test]
fn an_intersection_edge_carried_on_a_plane_drops_the_surfaces_it_was_cut_from() {
    // The plane z = 0 cut by the R5 sphere about the origin along a half circle, carried with the
    // plane up 0.5: the sphere did not move with it, so the carried curve keeps only its points.
    let plane = Surface::Plane(Plane {
        frame: Frame::WORLD,
    });
    let moved = offset_surface(&plane, 0.5).unwrap();
    let sphere = Surface::Sphere(Sphere {
        frame: Frame::WORLD,
        radius: 5.0,
    });
    let pts: Vec<Point3> = (0..=16)
        .map(|k| {
            let a = std::f64::consts::PI * k as f64 / 16.0;
            Point3::new(5.0 * a.cos(), 5.0 * a.sin(), 0.0)
        })
        .collect();
    let ic = crate::geom::IntersectionCurve::fit(&pts, plane.clone(), sphere, false).unwrap();
    let old = Curve::Intersection(Box::new(ic));
    let range = old.domain();
    let (c, run, along) = carried_line(&plane, &moved, &old, range).unwrap();
    assert!(matches!(c, Curve::BSpline(_)));
    assert!(along && run == range);
    for k in 0..=8 {
        let t = range.0 + (range.1 - range.0) * k as f64 / 8.0;
        assert!(c.eval(t).dist(old.eval(t) + Vec3::new(0.0, 0.0, 0.5)) < 1e-12);
    }
}

#[test]
fn a_spline_sphere_octant_offset_is_the_octant_of_the_grown_sphere() {
    // The octant of the R5 sphere as a rational B-spline, offset 0.5 along its normal: the fitted
    // bicubic must lie on the R5.5 sphere about the same centre wherever it is sampled, not only at
    // the points it was checked at.
    let s = crate::geom::octant(5.0);
    let crate::geom::Surface::Nurbs(n) = &s else {
        panic!("the octant is a spline")
    };
    let ((u0, u1), (v0, v1)) = n.domain();
    let off = offset_fitted(&s, 0.5, ((u0, u1), (v0, v1))).unwrap();
    let mut worst = 0.0f64;
    for i in 0..=37 {
        for j in 0..=37 {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / 37.0,
                v0 + (v1 - v0) * j as f64 / 37.0,
            );
            worst = worst.max((off.eval(u, v).norm() - 5.5).abs());
        }
    }
    assert!(worst <= 2.0 * OFFSET_FIT, "{worst:e}");
}

#[test]
fn a_spline_quarter_cylinder_offset_keeps_its_arc_exact_in_its_domain() {
    use std::f64::consts::FRAC_1_SQRT_2 as H;
    let arc = [(5., 0.), (5., 5.), (0., 5.)];
    let ctrl = arc
        .iter()
        .flat_map(|&(x, y)| [Vec3::new(x, y, 0.), Vec3::new(x, y, 8.)])
        .collect();
    let knots = (vec![0., 0., 0., 1., 1., 1.], vec![0., 0., 1., 1.]);
    let weights = Some(vec![1., 1., H, H, 1., 1.]);
    let n = crate::geom::NurbsSurface::new((2, 1), knots, (3, 2), ctrl, weights).unwrap();
    let s = crate::geom::Surface::Nurbs(Box::new(n));
    for (v, error) in [((0., 1.), 1e-12), ((-0.1, 1.1), 2.0 * OFFSET_FIT)] {
        let off = offset_fitted(&s, 1.0, ((0., 1.), v)).unwrap();
        let crate::geom::Surface::Nurbs(n) = &off else {
            panic!("the offset is a spline")
        };
        if v == (0., 1.) {
            assert_eq!(n.span_counts(), (1, 1));
        } else {
            // Past the domain the blocks need refinement only round the arc.
            let (u_spans, v_spans) = n.span_counts();
            assert_eq!(v_spans, 8);
            assert!(u_spans > 8);
        }
        for i in 0..=37 {
            for j in 0..=37 {
                let p = n.eval(i as f64 / 37.0, v.0 + (v.1 - v.0) * j as f64 / 37.0);
                assert!((p.x.hypot(p.y) - 6.0).abs() <= error, "{p:?}");
            }
        }
    }
}

// The ball of radius 5 as one biquadratic rational spline face, closed on its seam and pinched at
// its poles, offset 2: its pcurves span the whole period and both poles, so the fit covers the
// whole face, and the fit cut at the circles' double knots holds the ball of radius 7.
#[test]
fn a_spline_ball_offset_whole_is_the_grown_ball() {
    use std::f64::consts::FRAC_1_SQRT_2 as H;
    let circle = [
        (1., 0.),
        (1., 1.),
        (0., 1.),
        (-1., 1.),
        (-1., 0.),
        (-1., -1.),
        (0., -1.),
        (1., -1.),
        (1., 0.),
    ];
    let cw = [1., H, 1., H, 1., H, 1., H, 1.];
    let meridian = [(0., -5.), (5., -5.), (5., 0.), (5., 5.), (0., 5.)];
    let mw = [1., H, 1., H, 1.];
    let mut ctrl = Vec::new();
    let mut weights = Vec::new();
    for (&(cx, cy), &wi) in circle.iter().zip(&cw) {
        for (&(rho, z), &wj) in meridian.iter().zip(&mw) {
            ctrl.push(Vec3::new(rho * cx, rho * cy, z));
            weights.push(wi * wj);
        }
    }
    let ku = vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.];
    let kv = vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.];
    let skin =
        crate::geom::NurbsSurface::new((2, 2), (ku, kv), (9, 5), ctrl, Some(weights)).unwrap();
    let piece = crate::sew::Piece::whole(skin, "skin").unwrap();
    let ball = crate::sew::sew(&[piece], 0.0, "ball").unwrap();
    let by: HashMap<FaceId, f64> = ball.face_ids().map(|f| (f, 2.0)).collect();
    let out = offset_faces(&ball, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let f = out.face_ids().next().unwrap();
    let crate::geom::Surface::Nurbs(n) = &out.face(f).surface else {
        panic!("the offset is a spline")
    };
    let ((u0, u1), (v0, v1)) = n.domain();
    let mut worst = 0.0f64;
    for i in 0..=37 {
        for j in 0..=37 {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / 37.0,
                v0 + (v1 - v0) * j as f64 / 37.0,
            );
            worst = worst.max((n.eval(u, v).norm() - 7.0).abs());
        }
    }
    assert!(worst <= 2.0 * OFFSET_FIT, "{worst:e}");
    // The fit spans the whole period, not the sliver round the seam a projection reads.
    assert!(u1 - u0 >= 1.0 && v1 - v0 >= 1.0);
}

/// A box 4 wide in x, 6 deep and 4 tall, its walls in `walls` drafted about their feet by 45°:
/// the walls lean in 1 per 1 of height.
fn drafted_box(walls: &[&str]) -> Result<Brep> {
    let p = Profile::rect(Vec2::ZERO, 4.0, 6.0);
    let b = sweep::extrude(&p, &Frame::WORLD, 4.0, "box").unwrap();
    let faces: Vec<FaceId> = walls.iter().map(|w| face(&b, w)).collect();
    draft(&b, &faces, &Frame::WORLD, std::f64::consts::FRAC_PI_4)
}

// The two x walls lean in until they meet 2 up, a ridge along y: the top is gone, and the box is a
// prism on the triangle of base 4 and height 2, 6 deep: 24, of five faces.
#[test]
fn walls_drafted_until_they_meet_close_over_the_top() {
    let out = drafted_box(&["u_min", "u_max"]).unwrap();
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - 24.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 5);
}

// Every wall leans in: the x walls meet 2 up while the y walls are still 2 apart, a hipped roof.
// Its section at height z is (4 − 2z) by (6 − 2z), so its volume is ∫₀² (4 − 2z)(6 − 2z) dz = 56/3.
#[test]
fn all_walls_drafted_until_two_meet_make_a_hipped_roof() {
    let out = drafted_box(&["u_min", "u_max", "v_min", "v_max"]).unwrap();
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - 56.0 / 3.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 5);
}

// A box w × d × h with nx of its x walls and ny of its y walls leaning in by t per unit of height
// has the section (w − nx·t·z)(d − ny·t·z) at height z, up to the height where a pair of walls
// meet or to its top: its volume is that integrated. Over leans that close at every height from
// just under the top down, and every choice of walls, so the search for where an edge closes is
// tried wherever it lands, and the draft built outright at every lean.
#[test]
fn drafts_that_close_hold_their_closed_form_at_every_lean() {
    let (w, d, h) = (5.0, 7.0, 3.0);
    let b = sweep::extrude(&Profile::rect(Vec2::ZERO, w, d), &Frame::WORLD, h, "box").unwrap();
    let choices: [&[&str]; 5] = [
        &["u_min"],
        &["u_min", "u_max"],
        &["u_min", "v_max"],
        &["u_min", "u_max", "v_min"],
        &["u_min", "u_max", "v_min", "v_max"],
    ];
    for walls in choices {
        let nx = walls.iter().filter(|n| n.starts_with('u')).count() as f64;
        let ny = walls.iter().filter(|n| n.starts_with('v')).count() as f64;
        let faces: Vec<FaceId> = walls.iter().map(|n| face(&b, n)).collect();
        for k in 1..=7 {
            let meet = h * (0.98 - 0.13 * f64::from(k));
            let run = (w / nx).min(if ny > 0.0 { d / ny } else { f64::INFINITY });
            let t = run / meet;
            let z = meet;
            let want =
                w * d * z - (w * ny + d * nx) * t * z * z / 2.0 + nx * ny * t * t * z.powi(3) / 3.0;
            // Built outright as a convex solid standing on its neutral plane, and followed.
            let outright = draft(&b, &faces, &Frame::WORLD, t.atan()).unwrap();
            let followed = meeting::followed(|| draft(&b, &faces, &Frame::WORLD, t.atan()));
            for out in [outright, followed.unwrap()] {
                assert!(check::check(&out).is_empty());
                assert!(
                    (measure::volume(&out) - want).abs() < 1e-9 * want,
                    "{walls:?} meeting at {meet}: {} against {want}",
                    measure::volume(&out)
                );
            }
        }
    }
}

/// The prism 8 tall on the polygon `pts`, every side drafted inward about its foot by `degrees`.
fn drafted_prism(pts: &[(f64, f64)], degrees: f64) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let b = sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 8.0, "box").unwrap();
    let sides: Vec<FaceId> = names.iter().map(|n| face(&b, n)).collect();
    draft(&b, &sides, &Frame::WORLD, degrees.to_radians()).unwrap()
}

// An L of arms 5 wide, its sides drafted 30°: its section at height z is the L moved in by
// d = z·tan 30°, both arms closing in ridges at d = 2.5 under the top, whose face is taken out
// with the ridges two walls' edges. Its volume is ∫ (5 − 2d)(30 − 2d) dd / tan 30° over d from 0
// to 2.5, 2125√3/12.
#[test]
fn an_l_s_sides_drafted_until_its_arms_close_meet_in_ridges() {
    let l = [
        (0., 0.),
        (20., 0.),
        (20., 5.),
        (5., 5.),
        (5., 15.),
        (0., 15.),
    ];
    let out = drafted_prism(&l, 30.0);
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = 2125.0 * 3f64.sqrt() / 12.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
    assert_eq!(out.face_count(), 7);
}

// A T of bar 20 × 4 and stem 6 wide standing 12 past it, its sides drafted 45°: the bar closes in
// a ridge at height 2, where its top edge comes down onto the stem's corners and splits there, and
// each corner of four faces then pulls apart along the stem's wall; the stem closes at 3. Its
// section at height d is the T moved in by d: ∫₀² (152 − 72d + 4d²) dd + ∫₂³ (6 − 2d)(16 − 2d) dd.
#[test]
fn a_t_s_sides_drafted_until_its_bar_and_stem_close_pull_its_corners_apart() {
    let t = [
        (0., 0.),
        (20., 0.),
        (20., 4.),
        (13., 4.),
        (13., 16.),
        (7., 16.),
        (7., 4.),
        (0., 4.),
    ];
    let out = drafted_prism(&t, 45.0);
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = 512.0 / 3.0 + 34.0 / 3.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

// An L 10 wide and 6 tall with a step at 2 from x 4 to 10, 3 deep. Raising the step 4 brings it
// level with the top: the riser between them closes, and the L is a 10 × 6 × 3 block.
#[test]
fn a_step_raised_level_with_the_top_closes_the_riser() {
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 2.0),
        (4.0, 2.0),
        (4.0, 6.0),
        (0.0, 6.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names = ["e0", "e1", "e2", "e3", "e4", "e5"];
    let b = sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 3.0, "box").unwrap();
    let out = offset_faces(&b, &HashMap::from([(face(&b, "e2"), 4.0)])).unwrap();
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - 180.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 6);
    // Raised 5.5, the step would pass the riser it meets, which ends at the top.
    let past = offset_faces(&b, &HashMap::from([(face(&b, "e2"), 5.5)]));
    assert!(matches!(past, Err(Error::InvalidInput(_))), "{past:?}");
}

// The 10 mm cube's top moved in by 11 passes its bottom: the two meet face to face with 1 of the
// move left, and nothing of the cube is left.
#[test]
fn a_top_pushed_through_the_part_is_refused() {
    let b = cube();
    let out = offset_faces(&b, &HashMap::from([(face(&b, "end"), -11.0)]));
    assert!(matches!(out, Err(Error::InvalidInput(_))), "{out:?}");
}

// A 10 × 8 block 6 tall with its vertical edges rounded to 1, every face moved in by 1.5: the
// rounds close to nothing and the walls meet square, a 7 × 5 × 3 block.
#[test]
fn rounds_offset_past_their_radius_close_to_sharp_corners() {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    use std::f64::consts::{FRAC_PI_2, PI};
    let (w, d, r) = (10.0, 8.0, 1.0);
    let (x0, y0, x1, y1) = (-w / 2.0, -d / 2.0, w / 2.0, d / 2.0);
    let line = |a: (f64, f64), b: (f64, f64), n: &str| {
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(a.0, a.1),
                b: Vec2::new(b.0, b.1),
            },
            n,
        )
    };
    let arc = |c: (f64, f64), start: f64, n: &str| {
        NamedSegment::new(
            Segment::Arc {
                center: Vec2::new(c.0, c.1),
                radius: r,
                start,
                sweep: FRAC_PI_2,
            },
            n,
        )
    };
    let p = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line((x0 + r, y0), (x1 - r, y0), "s0"),
                arc((x1 - r, y0 + r), -FRAC_PI_2, "r0"),
                line((x1, y0 + r), (x1, y1 - r), "s1"),
                arc((x1 - r, y1 - r), 0.0, "r1"),
                line((x1 - r, y1), (x0 + r, y1), "s2"),
                arc((x0 + r, y1 - r), FRAC_PI_2, "r2"),
                line((x0, y1 - r), (x0, y0 + r), "s3"),
                arc((x0 + r, y0 + r), PI, "r3"),
            ],
        }],
    };
    let b = sweep::extrude(&p, &Frame::WORLD, 6.0, "box").unwrap();
    let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -1.5)).collect();
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - 105.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 6);
}

fn up(z: f64) -> Frame {
    Frame::WORLD.translated(Vec3::Z * z)
}

// A cylinder of radius 6 from z 0 to 10, both rims rounded 2 (tori of tube 2), every face moved in
// by 2 and by 3: the rounds close to nothing, leaving the sharp cylinders of radius 4 from z 2 to 8
// and of radius 3 from z 3 to 7.
#[test]
fn a_puck_s_rounds_moved_in_by_their_radius_or_more_close() {
    let c = crate::primitive::cylinder(&up(0.0), 6.0, 10.0, "puck").unwrap();
    let pairs = [("puck.start", "puck.side"), ("puck.end", "puck.side")];
    let b = crate::blend::fillet(&c, &pairs, 2.0, "round").unwrap();
    for (d, r, h) in [(2.0, 4.0, 6.0), (3.0, 3.0, 4.0)] {
        let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -d)).collect();
        let out = offset_faces(&b, &by).unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let want = std::f64::consts::PI * r * r * h;
        assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
        assert_eq!(out.face_count(), 3);
    }
}

// The cone of base radius 6 at z 0 and apex at z 12, its tip rounded by the ball of radius 1
// tangent to its side, every face moved in by 1.5: the ball closes onto the moved side's apex at
// z 12 − 1.5√5, leaving the plain cone of height h = 10.5 − 1.5√5 and base radius h/2, πh³/12.
#[test]
fn a_ball_tip_moved_in_past_its_radius_closes_onto_the_cone_s_apex() {
    use crate::profile::NamedSegment;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let s5 = 5f64.sqrt();
    let centre = Vec2::new(0.0, 12.0 - s5);
    let touch = Vec2::new(2.0 / s5, 12.0 - 4.0 / s5);
    let from = (touch.y - centre.y).atan2(touch.x - centre.x);
    let half = Profile::outline(vec![
        NamedSegment::line(Vec2::new(0.0, 0.0), Vec2::new(6.0, 0.0), "base"),
        NamedSegment::line(Vec2::new(6.0, 0.0), touch, "side"),
        NamedSegment::arc(centre, 1.0, from, FRAC_PI_2 - from, "tip"),
        NamedSegment::line(Vec2::new(0.0, 13.0 - s5), Vec2::new(0.0, 0.0), "axis"),
    ]);
    let plane = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let b = sweep::revolve(&half, &plane, Point3::ZERO, Vec3::Z, TAU, "cone").unwrap();
    let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -1.5)).collect();
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let h = 10.5 - 1.5 * s5;
    let want = PI * h.powi(3) / 12.0;
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
    assert_eq!(out.face_count(), 2);
}

// The cone of base radius 3 at z 0 and apex at z 4 with every face moved out by 1: the side's
// apex rises 1/sin α = 5/3, α = atan(3/4), and the base drops to z −1, a cone 20/3 tall of base
// radius 5, 500π/9.
#[test]
fn a_cone_moved_out_carries_its_apex_to_the_moved_cone_s() {
    let c = crate::primitive::cone(&Frame::WORLD, 3.0, 0.0, 4.0, "cone").unwrap();
    let by: HashMap<FaceId, f64> = c.face_ids().map(|f| (f, 1.0)).collect();
    let out = offset_faces(&c, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = 500.0 * std::f64::consts::PI / 9.0;
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
}

// A frustum of radii 6 and 3, 4 tall, bored by a hole of radius 1, every face but its top moved in
// by 1: the moved side ρ = 4.75 − 3z/4 and the moved bore ρ = 2 meet at z = 11/3 before the top,
// whose annulus closes between them. Left is the ring of section the triangle (2, 1), (4, 1),
// (2, 11/3): area 8/3 about ρ̄ = 8/3, so 2π·64/9.
#[test]
fn an_annulus_closed_between_two_moved_walls_is_taken_out() {
    use std::f64::consts::TAU;
    let pts = [(1.0, 0.0), (6.0, 0.0), (3.0, 4.0), (1.0, 4.0)].map(|(x, y)| Vec2::new(x, y));
    let names = ["base", "side", "top", "bore"];
    let plane = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let section = Profile::polygon(&pts, &names);
    let b = sweep::revolve(&section, &plane, Point3::ZERO, Vec3::Z, TAU, "box").unwrap();
    let top = face(&b, "top");
    let by: HashMap<FaceId, f64> = b
        .face_ids()
        .filter(|&f| f != top)
        .map(|f| (f, -1.0))
        .collect();
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = TAU * 64.0 / 9.0;
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
    assert_eq!(out.face_count(), 3);
}

// The ball of radius 5 below the plane z = 4.5, its sphere moved in by 1 and its flat kept: the
// sphere shrinks through the plane, whose disk closes onto the sphere's pole at radius 4.5 and is
// taken out. Left is the whole ball of radius 4, 256π/3.
#[test]
fn a_ball_s_flat_closed_by_its_sphere_shrinking_through_it_is_taken_out() {
    use crate::profile::NamedSegment;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let (cut, r) = (4.5f64, 4.75f64.sqrt());
    let half = Profile::outline(vec![
        NamedSegment::arc(
            Vec2::ZERO,
            5.0,
            -FRAC_PI_2,
            FRAC_PI_2 + (cut / 5.0).asin(),
            "skin",
        ),
        NamedSegment::line(Vec2::new(r, cut), Vec2::new(0.0, cut), "top"),
        NamedSegment::line(Vec2::new(0.0, cut), Vec2::new(0.0, -5.0), "axis"),
    ]);
    for angle in [0.0, 0.6, 1.2, 2.4] {
        let f = Frame::WORLD.transformed(&Transform::rotation(
            Vec3::new(2., -1., 4.),
            Vec3::new(1., 2., 3.),
            angle,
        ));
        let plane = Frame::new(f.origin, -f.y, f.x).unwrap();
        let b = sweep::revolve(&half, &plane, f.origin, f.z, TAU, "box").unwrap();
        let out = offset_faces(&b, &HashMap::from([(face(&b, "skin"), -1.0)])).unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let want = 256.0 * PI / 3.0;
        assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
        assert_eq!(out.face_count(), 1);
    }
}

// A cylinder of radius 5 from z 0 to 10 capped by the half ball of radius 5 about (0, 0, 10), its
// side and base moved in by 1 and its dome kept: the side, tangent to the dome where they meet,
// runs on as the cylinder of radius 4 up into the dome until it meets the sphere at z 13. Left is
// that cylinder from z 1 to 13 and the ball's cap above it, 2 high: 192π + 52π/3.
#[test]
fn a_wall_moved_off_the_dome_it_ran_into_tangentially_runs_on_to_meet_it() {
    use crate::profile::NamedSegment;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};
    let half = Profile::outline(vec![
        NamedSegment::line(Vec2::new(0.0, 0.0), Vec2::new(5.0, 0.0), "base"),
        NamedSegment::line(Vec2::new(5.0, 0.0), Vec2::new(5.0, 10.0), "side"),
        NamedSegment::arc(Vec2::new(0.0, 10.0), 5.0, 0.0, FRAC_PI_2, "dome"),
        NamedSegment::line(Vec2::new(0.0, 15.0), Vec2::new(0.0, 0.0), "axis"),
    ]);
    let plane = Frame::new(Point3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let b = sweep::revolve(&half, &plane, Point3::ZERO, Vec3::Z, TAU, "box").unwrap();
    let by = HashMap::from([(face(&b, "side"), -1.0), (face(&b, "base"), -1.0)]);
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = 192.0 * PI + 52.0 * PI / 3.0;
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
}

// A plate 40 × 30 × 8 drilled through by two holes of radius 3 whose axes are 10 apart, both walls
// moved 3 into the plate: the holes of radius 6 run into each other. Left is the plate less the
// union of the two disks, of area 72(π − α) + 10√11, α = acos(5/6) the half angle each disk's
// centre sees the other's chord in.
#[test]
fn holes_widened_until_they_merge_leave_one_opening() {
    use std::f64::consts::PI;
    let holes = vec![
        Profile::named_circle(Vec2::new(15.0, 15.0), 6.0, "a").loops[0].clone(),
        Profile::named_circle(Vec2::new(25.0, 15.0), 6.0, "b").loops[0].clone(),
    ];
    let section = Profile::rect(Vec2::new(20.0, 15.0), 40.0, 30.0).with_holes(holes);
    let b = sweep::extrude(&section, &Frame::WORLD, 8.0, "box").unwrap();
    let by = HashMap::from([(face(&b, "a"), -3.0), (face(&b, "b"), -3.0)]);
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let alpha = (5.0f64 / 6.0).acos();
    let want = 8.0 * (1200.0 - 72.0 * (PI - alpha) - 10.0 * 11f64.sqrt());
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
}

// The box 40 × 30 × 10, the edge of its top and its back rounded 3, the top and the round moved up
// 6, further than the round's radius: the round's arcs on the ends are carried up whole, not taken
// as the rest of their circles. The box 40 × 30 × 16 less the round's corner, (1 − π/4)·9 by 40.
#[test]
fn a_round_moved_further_than_its_radius_keeps_its_arcs() {
    use std::f64::consts::PI;
    for angle in [0.0, 0.6, 1.2, 2.4] {
        let frame = Frame::WORLD.transformed(&Transform::rotation(
            Vec3::new(2., -1., 4.),
            Vec3::new(1., 2., 3.),
            angle,
        ));
        let body = crate::primitive::block(&frame, Vec3::new(40.0, 30.0, 10.0), "box").unwrap();
        let b = crate::blend::fillet(&body, &[("box.end", "box.v_max")], 3.0, "round").unwrap();
        let faces: Vec<FaceId> = b
            .face_ids()
            .filter(|&f| {
                let names = &b.face(f).names;
                names.contains(&FaceName::new("box", "end"))
                    || names.iter().any(|n| n.feature == "round")
            })
            .collect();
        let out = move_faces_by(&b, &faces, &Transform::translation(frame.z * 6.0)).unwrap();
        let want = 40.0 * 30.0 * 16.0 - (1.0 - PI / 4.0) * 9.0 * 40.0;
        assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
    }
}

// A plate of radius 8 from z −4 to 0 under a post of radius 3 up to z 8, the concave edge between
// them filleted 2, every face moved out by 3: the fillet's tube closes and the plate's top meets
// the post square. A plate of radius 11 from z −7 to 3 and a post of radius 6 from 3 to 11.
#[test]
fn a_concave_fillet_grown_past_its_radius_closes_to_a_square_corner() {
    use crate::primitive::cylinder;
    let plate = cylinder(&up(-4.0), 8.0, 4.0, "plate").unwrap();
    let post = cylinder(&up(0.0), 3.0, 8.0, "post").unwrap();
    let body = crate::boolean::union(&plate, &post).unwrap();
    let b = crate::blend::fillet(&body, &[("plate.end", "post.side")], 2.0, "f").unwrap();
    let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, 3.0)).collect();
    let out = offset_faces(&b, &by).unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    let want = std::f64::consts::PI * (121.0 * 10.0 + 36.0 * 8.0);
    assert!((measure::volume(&out) - want).abs() < 1e-7 * want);
}

// A 10 × 6 block 3 deep with a slot from x 3 to 7 down to 2: its left wall moved 4 across the slot
// lands on the right one, and the slot closes over its floor: a 10 × 6 × 3 block.
#[test]
fn a_wall_moved_across_its_slot_closes_it() {
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 6.0),
        (7.0, 6.0),
        (7.0, 2.0),
        (3.0, 2.0),
        (3.0, 6.0),
        (0.0, 6.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names = ["e0", "e1", "e2", "e3", "e4", "e5", "e6", "e7"];
    let b = sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 3.0, "box").unwrap();
    let out = offset_faces(&b, &HashMap::from([(face(&b, "e5"), 4.0)])).unwrap();
    assert!(check::check(&out).is_empty());
    assert!((measure::volume(&out) - 180.0).abs() < 1e-9);
    assert_eq!(out.face_count(), 6);
}

/// A ball of radius `r` about `f.origin`, its axis `f.z`, revolved as a sketch's half disc is.
fn ball(f: &Frame, r: f64) -> Brep {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    let seg = |segment, name: &str| NamedSegment::new(segment, name);
    let skin = Segment::Arc {
        center: Vec2::ZERO,
        radius: r,
        start: -std::f64::consts::FRAC_PI_2,
        sweep: std::f64::consts::PI,
    };
    let axis = Segment::Line {
        a: Vec2::new(0.0, r),
        b: Vec2::new(0.0, -r),
    };
    let half = Profile {
        loops: vec![ProfileLoop {
            segments: vec![seg(skin, "skin"), seg(axis, "axis")],
        }],
    };
    let meridian = Frame::new(f.origin, -f.y, f.x).unwrap();
    sweep::revolve(&half, &meridian, f.origin, f.z, TAU, "sph").unwrap()
}

/// Frames turned every which way, as moved copies are.
fn turned_frames() -> Vec<Frame> {
    (0..200)
        .map(|k| {
            let a = k as f64 * 0.731;
            let z = Vec3::new(
                a.sin() * (1.7 * a).cos(),
                a.sin() * (1.7 * a).sin(),
                a.cos(),
            );
            let x = Vec3::new((2.3 * a).cos(), (2.3 * a).sin(), 0.4);
            Frame::new(Vec3::new(1.5, -2.0, 3.0), z, x).unwrap()
        })
        .collect()
}

// A plate 12 × 8 × 3 with a hole of radius 1.8 at (6, 4), the hole's wall moved 3.4 in −x and
// 1.1 in −y, further than its radius: the hole goes with it, its rims running round it the same
// way, and the plate keeps its volume.
#[test]
fn a_hole_moved_further_than_its_radius_keeps_its_rims_turning_its_way() {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    let mut p = Profile::rect(Vec2::new(6.0, 4.0), 12.0, 8.0);
    p.loops.push(ProfileLoop {
        segments: vec![NamedSegment::new(
            Segment::Circle {
                center: Vec2::new(6.0, 4.0),
                radius: 1.8,
                ccw: false,
            },
            "hole",
        )],
    });
    let b = sweep::extrude(&p, &Frame::WORLD, 3.0, "box").unwrap();
    let hole = face(&b, "hole");
    let moved = b
        .face(hole)
        .surface
        .transformed(&crate::math::Transform::translation(Vec3::new(
            -3.4, -1.1, 0.0,
        )));
    let out = move_faces(&b, &HashMap::from([(hole, moved)])).unwrap();
    assert!(check::check(&out).is_empty());
    let want = 3.0 * (96.0 - std::f64::consts::PI * 1.8 * 1.8);
    assert!((measure::volume(&out) - want).abs() < 1e-9 * want);
}

// A ball grown in any frame: its seam's two coedges leave the poles, where every u is the same
// point, and each must keep its own side of the period.
#[test]
fn a_ball_offset_keeps_its_seam_apart_in_any_frame() {
    let (r, d): (f64, f64) = (5.358245536894633, 0.8586557324583324);
    let want = 4.0 / 3.0 * std::f64::consts::PI * (r + d).powi(3);
    for (k, f) in turned_frames().iter().enumerate() {
        let b = ball(f, r);
        let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, d)).collect();
        let grown = offset_faces(&b, &by).unwrap_or_else(|e| panic!("frame {k}: {e}"));
        let got = measure::volume(&grown);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "frame {k}: {got} against {want}"
        );
    }
}

// An extrusion of the ellipse of semi-axes 5 and 3, whose least radius of curvature is 9/5 at the
// ends of its long axis. Moved inward by 2.5, past that radius, its offset runs backwards there and
// loops over itself: no surface holds it, and the offset is refused rather than fitted. Moved
// inward by 1.5, short of it, or outward by 2.5, the offset is fitted.
#[test]
fn an_extrusion_moved_past_its_radius_of_curvature_is_not_fitted() {
    let e = Surface::Extrusion(Box::new(crate::geom::Extrusion {
        curve: Curve::Ellipse(crate::geom::Ellipse {
            frame: Frame::WORLD,
            major: 5.0,
            minor: 3.0,
        }),
        dir: Vec3::Z,
    }));
    let bounds = ((0.0, TAU), (0.0, 10.0));
    // The natural normal at the end of the long axis, (5, 0, 0): inward where it points to -x.
    let inward = if e.normal(0.0, 0.0).x < 0.0 {
        1.0
    } else {
        -1.0
    };
    let past = offset_fitted(&e, 2.5 * inward, bounds);
    assert!(
        matches!(&past, Err(Error::Unsupported(why)) if why.contains("radius of curvature")),
        "{past:?}"
    );
    assert!(offset_fitted(&e, 1.5 * inward, bounds).is_ok());
    assert!(offset_fitted(&e, -2.5 * inward, bounds).is_ok());
}

/// What `f` builds, which must be the solid it builds with every closing bracketed, and how many
/// closings its search stopped at short of a bracket.
fn followed_both_ways(f: impl Fn() -> Result<Brep>) -> (Brep, usize) {
    use crate::edit::local::{assert_same, counted, general};
    let (fast, stops) = counted(|| f().unwrap());
    let (slow, bracketed) = counted(|| general(&f).unwrap());
    assert_eq!(bracketed, 0);
    assert_same(&fast, &slow);
    (fast, stops)
}

/// A prism 3 tall on the polygon `pts`, its sides named `e0`, `e1`, … from the first edge.
fn sided(pts: &[(f64, f64)]) -> Brep {
    let pts: Vec<Vec2> = pts.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
    let names: Vec<String> = (0..pts.len()).map(|i| format!("e{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    sweep::extrude(&Profile::polygon(&pts, &names), &Frame::WORLD, 3.0, "box").unwrap()
}

#[test]
fn a_move_stopped_at_each_closing_is_the_move_bracketed_there() {
    // A riser closed from below and from above, at the end of the move.
    let step = sided(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 2.0),
        (4.0, 2.0),
        (4.0, 6.0),
        (0.0, 6.0),
    ]);
    for (name, d) in [("e2", 4.0), ("e4", -4.0)] {
        let by = HashMap::from([(face(&step, name), d)]);
        let (out, stops) = followed_both_ways(|| offset_faces(&step, &by));
        assert_eq!((out.face_count(), stops), (6, 1));
    }
    // A slot's walls brought face to face.
    let slot = sided(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, 6.0),
        (7.0, 6.0),
        (7.0, 2.0),
        (3.0, 2.0),
        (3.0, 6.0),
        (0.0, 6.0),
    ]);
    let by = HashMap::from([(face(&slot, "e5"), 4.0)]);
    let (out, stops) = followed_both_ways(|| offset_faces(&slot, &by));
    assert_eq!((out.face_count(), stops), (6, 1));
    // A puck's rounds closed part of the way: arcs stopped at where they are still rebuilt.
    let c = crate::primitive::cylinder(&up(0.0), 6.0, 10.0, "puck").unwrap();
    let pairs = [("puck.start", "puck.side"), ("puck.end", "puck.side")];
    let puck = crate::blend::fillet(&c, &pairs, 2.0, "round").unwrap();
    for d in [2.0, 3.0] {
        let by: HashMap<FaceId, f64> = puck.face_ids().map(|f| (f, -d)).collect();
        let (out, stops) = followed_both_ways(|| offset_faces(&puck, &by));
        assert_eq!((out.face_count(), stops), (3, 1));
    }
    // A cone's side shrunk onto its apex below its top: a circle closed onto a pole.
    let frustum = crate::primitive::cone(&up(0.0), 6.0, 3.0, 4.0, "frustum").unwrap();
    let top = FaceName::new("frustum", "top");
    let by: HashMap<FaceId, f64> = frustum
        .face_ids()
        .filter(|&f| !frustum.face(f).names.contains(&top))
        .map(|f| (f, -2.7))
        .collect();
    assert!(followed_both_ways(|| offset_faces(&frustum, &by)).1 > 0);
    // Walls drafted until they meet: planes turned, their edges shrinking unevenly. Followed, not
    // built outright as a convex solid standing on its neutral plane is.
    let walls = |w: &[&str]| followed_both_ways(|| meeting::followed(|| drafted_box(w)));
    let (out, stops) = walls(&["u_min", "u_max"]);
    assert_eq!(out.face_count(), 5);
    assert!(stops > 0);
    assert!(walls(&["u_min", "u_max", "v_min", "v_max"]).1 > 0);
}

#[test]
fn edges_that_close_together_at_uneven_rates_are_made_one_in_one_step() {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    // A prism whose corners turn 90°, 90°, 10°, 80° and 90°, each rounded to 1, every face moved
    // in by 1.5: the rounds close together, the arc of the 10° corner nine times slower than
    // the others. Where it is short enough to stop at, theirs are still longer than what is made
    // one, so the search goes on to its bracket's end, where all five close in one step.
    let (sin, cos) = 100f64.to_radians().sin_cos();
    let d = Vec2::new(10.0 + 3.0 * cos, 6.0 + 3.0 * sin);
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(10.0, 0.0),
        Vec2::new(10.0, 6.0),
        d,
        Vec2::new(0.0, d.y),
    ];
    let n = pts.len();
    let mut segments = Vec::new();
    // Each corner's arc from where it leaves the side before it to where it joins the next.
    let arcs: Vec<(Vec2, f64, f64, Vec2, Vec2)> = (0..n)
        .map(|i| {
            let (p, q, r) = (pts[(i + n - 1) % n], pts[i], pts[(i + 1) % n]);
            let unit = |w: Vec2| w * (1.0 / w.dot(w).sqrt());
            let (u, v) = (unit(q - p), unit(r - q));
            let turn = (u.x * v.y - u.y * v.x).atan2(u.dot(v));
            let t = (turn / 2.0).tan();
            let centre = q - u * t + Vec2::new(-u.y, u.x);
            (
                centre,
                u.y.atan2(u.x) - std::f64::consts::FRAC_PI_2,
                turn,
                q - u * t,
                q + v * t,
            )
        })
        .collect();
    for i in 0..n {
        let (centre, start, sweep, _, leaves) = arcs[i];
        segments.push(NamedSegment::new(
            Segment::Arc {
                center: centre,
                radius: 1.0,
                start,
                sweep,
            },
            format!("r{i}"),
        ));
        let joins = arcs[(i + 1) % n].3;
        let side = Segment::Line {
            a: leaves,
            b: joins,
        };
        segments.push(NamedSegment::new(side, format!("s{i}")));
    }
    let p = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let b = sweep::extrude(&p, &Frame::WORLD, 6.0, "box").unwrap();
    assert_eq!(b.face_count(), 12);
    let by: HashMap<FaceId, f64> = b.face_ids().map(|f| (f, -1.5)).collect();
    let (out, stops) = followed_both_ways(|| offset_faces(&b, &by));
    assert_eq!((out.face_count(), stops), (7, 0));
}

#[test]
fn an_edge_already_shorter_than_what_is_made_one_closes_no_sooner() {
    // The step's corner at the origin is cut by a face 7e-7 wide, which the wall beside it,
    // moved in by 2e-7, narrows a little all the way; the riser closes as the move ends. The
    // narrow face is not on its way to closing, so nothing stops the search for it, and it is
    // made one where the riser closes, as with the bracket.
    let c = 5e-7;
    let step = sided(&[
        (c, 0.0),
        (10.0, 0.0),
        (10.0, 2.0),
        (4.0, 2.0),
        (4.0, 6.0),
        (0.0, 6.0),
        (0.0, c),
    ]);
    assert!(check::check(&step).is_empty());
    let by = HashMap::from([(face(&step, "e2"), 4.0), (face(&step, "e5"), -2e-7)]);
    use crate::edit::local::{assert_same, counted, general};
    let (fast, stops) = counted(|| offset_faces(&step, &by));
    let slow = general(|| offset_faces(&step, &by));
    let (fast, slow) = (fast.unwrap(), slow.unwrap());
    assert_same(&fast, &slow);
    assert_eq!((fast.face_count(), stops), (6, 1));
}

#[test]
fn a_move_no_edge_closes_on_is_bracketed() {
    use crate::edit::local::{assert_same, counted, general};
    // A torus grown until its hole closes folds onto its axis with every edge as long as it was:
    // the move cannot be followed there, and the grown torus is built from its slab.
    let ring = crate::primitive::torus(&Frame::WORLD, 4.0, 2.0, "ring").unwrap();
    let by: HashMap<FaceId, f64> = ring.face_ids().map(|f| (f, 3.0)).collect();
    let (fast, stops) = counted(|| offset_faces(&ring, &by).unwrap());
    assert_eq!(stops, 0);
    assert_same(&fast, &general(|| offset_faces(&ring, &by)).unwrap());
}

#[test]
fn a_hyperboloid_turned_from_a_skew_line_is_offset_along_its_own_normal() {
    // x² + y² − z² = 1, turned from the line through (1, 0, 0) along (0, 1, 1): its normal at
    // (x, y, z) is along (x, y, −z), out of the plane through the axis and the line's point, so the
    // line moved along its own normal in that plane is not the offset. The offset is fitted as a
    // bicubic and checked against p + d·n off the fit's nodes.
    let curve = crate::geom::BSpline::new(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![Vec3::new(1.0, -3.0, -3.0), Vec3::new(1.0, 3.0, 3.0)],
    )
    .unwrap();
    let r = Revolution {
        curve: Curve::BSpline(curve),
        origin: Vec3::ZERO,
        axis: Vec3::Z,
    };
    assert!(!in_meridian_plane(&r));
    let s = Surface::Revolution(Box::new(r.clone()));
    let d = 0.25;
    let (u, v) = ((0.2, 2.0), (0.4, 0.75));
    let off = offset_fitted(&s, d, (u, v)).unwrap();
    assert!(matches!(off, Surface::Nurbs(_)));
    let (mut worst, mut meridian_worst) = (0.0f64, 0.0f64);
    for i in 0..=37 {
        for j in 0..=37 {
            let (a, b) = (
                u.0 + (u.1 - u.0) * (i as f64 + 0.3) / 38.0,
                v.0 + (v.1 - v.0) * (j as f64 + 0.7) / 38.0,
            );
            let p = s.eval(a, b);
            // The closed form: the gradient of x² + y² − z², turned to the surface's side.
            let g = Vec3::new(p.x, p.y, -p.z).unit().unwrap();
            let n = s.normal(a, b);
            assert!(n.cross(g).norm() <= 1e-12, "{n:?} against {g:?}");
            let exact = p + g * (d * g.dot(n).signum());
            worst = worst.max(off.eval(a, b).dist(exact));
        }
    }
    assert!(worst <= OFFSET_FIT, "{worst:e}");
    // The meridian moved in the plane through the axis and its middle, the route taken for a
    // curve in such a plane, misses the offset by far more than the tolerance.
    let mid = r.curve.eval(0.5 * (v.0 + v.1));
    let across = Vec3::Z.cross(Vec3::new(mid.x, mid.y, 0.0)).unit().unwrap();
    for j in 0..=8 {
        let b = v.0 + (v.1 - v.0) * j as f64 / 8.0;
        let (q, dq) = r.curve.d1(b);
        let m = dq.cross(across).unit().unwrap();
        let m = if m.dot(s.normal(0.0, b)) < 0.0 { -m } else { m };
        meridian_worst =
            meridian_worst.max((q + m * d).dist(s.eval(0.0, b) + s.normal(0.0, b) * d));
    }
    assert!(meridian_worst > 100.0 * tol::LINEAR, "{meridian_worst:e}");
}

// Random L-shaped prisms with one or two side faces carried by a random shift: the faces the move
// leaves as they were keep their memos, and each move gives what it gives with every face's memo
// fresh, the same solid or the same refusal.
#[test]
fn faces_a_move_leaves_as_they_were_keep_their_memos_and_change_nothing() {
    use std::sync::Arc;
    let mut seed: u64 = 0x1a7e_5eed;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((seed >> 33) as f64) / f64::from(1u32 << 31)
    };
    let (mut kept, mut made, mut refused) = (0, 0, 0);
    for case in 0..60 {
        let (w, d) = (4.0 + 6.0 * next(), 4.0 + 6.0 * next());
        let (a, c) = (1.0 + (w - 2.0) * next(), 1.0 + (d - 2.0) * next());
        let pts = [
            Vec2::new(0.0, 0.0),
            Vec2::new(w, 0.0),
            Vec2::new(w, c),
            Vec2::new(a, c),
            Vec2::new(a, d),
            Vec2::new(0.0, d),
        ];
        let names = ["s0", "s1", "s2", "s3", "s4", "s5"];
        let p = Profile::polygon(&pts, &names);
        let b = sweep::extrude(&p, &Frame::WORLD, 2.0 + 4.0 * next(), "box").unwrap();
        let count = 1 + usize::from(next() < 0.4);
        let faces: Vec<FaceId> = (0..count)
            .map(|_| face(&b, names[(next() * 6.0) as usize % 6]))
            .collect();
        let shift = Vec3::new(8.0 * next() - 4.0, 8.0 * next() - 4.0, 0.0);
        let motion = Transform::translation(shift);
        FRESH.set(true);
        let fresh = move_faces_by(&b, &faces, &motion);
        FRESH.set(false);
        let shared = move_faces_by(&b, &faces, &motion);
        match (&shared, &fresh) {
            (Ok(s), Ok(f)) => {
                assert_eq!(s, f, "case {case}");
                assert!(check::check(s).is_empty(), "case {case}");
                made += 1;
                kept += s
                    .face_ids()
                    .filter(|&g| Arc::ptr_eq(&s.shared_memo(g), &b.shared_memo(g)))
                    .count();
            }
            (Err(s), Err(f)) => {
                assert_eq!(s.to_string(), f.to_string(), "case {case}");
                refused += 1;
            }
            _ => panic!("case {case}: {shared:?} against {fresh:?}"),
        }
    }
    assert!(made >= 20 && refused >= 5, "{made} made, {refused} refused");
    assert!(kept >= 20, "{kept} faces kept their memos");
}
