//! Booleans of small swept solids against closed-form volume and area, each result checked valid
//! and watertight, with face names following history.

// `move_faces` and `offset_faces` take a standard map.
#![allow(clippy::disallowed_types)]

use std::f64::consts::{PI, TAU};

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::{difference, difference_all, intersection, union},
    check,
    geom::Curve,
    math::{Frame, Transform, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::{self, slab},
    profile::{NamedSegment, PointsInterp, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    topo::Brep,
};

const COARSE: MeshOptions = MeshOptions::new(0.2, 0.5);

fn block(id: &str, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let c = Vec2::new(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]));
    let frame = Frame::new(Vec3::new(0.0, 0.0, lo[2]), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &Profile::rect(c, hi[0] - lo[0], hi[1] - lo[1]),
        &frame,
        hi[2] - lo[2],
        id,
    )
    .unwrap()
}

/// A cylinder of radius `r` along `axis` from `base`, `len` long.
fn rod(id: &str, base: [f64; 3], axis: [f64; 3], r: f64, len: f64) -> Brep {
    let z = Vec3::from_array(axis);
    let frame = Frame::from_axis(Vec3::from_array(base), z).unwrap();
    extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &frame, len, id).unwrap()
}

fn ball(id: &str, centre: [f64; 3], r: f64) -> Brep {
    let seg = |segment: Segment, name: &str| NamedSegment::new(segment, name);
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
    let c = Vec3::from_array(centre);
    let frame = Frame::new(c, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    revolve(&p, &frame, c, Vec3::Z, TAU, id).unwrap()
}

fn assert_solid(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    let a = measure::area(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} vs {area}");
    let m = mesh::tessellate(b, &COARSE).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

fn names(b: &Brep, name: &str) -> usize {
    b.name_counts().get(name).copied().unwrap_or(0)
}

#[test]
fn overlapping_blocks_unite_intersect_and_subtract() {
    let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = block("b", [5.0, 5.0, 5.0], [15.0, 15.0, 15.0]);
    let u = union(&a, &b).unwrap();
    assert_solid(&u, 2000.0 - 125.0, 2.0 * 600.0 - 6.0 * 25.0);
    assert_eq!(u.face_count(), 12);
    let i = intersection(&a, &b).unwrap();
    assert_solid(&i, 125.0, 150.0);
    for n in [
        "a.end", "a.u_max", "a.v_max", "b.start", "b.u_min", "b.v_min",
    ] {
        assert_eq!(names(&i, n), 1, "{n}");
    }
    assert_eq!(names(&i, "a.start") + names(&i, "b.end"), 0);
    let d = difference(&a, &b).unwrap();
    assert_solid(&d, 875.0, 600.0);
    assert_eq!(names(&d, "b.start"), 1);
}

#[test]
fn a_tool_inside_leaves_a_void() {
    let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = block("b", [3.0, 3.0, 3.0], [6.0, 6.0, 6.0]);
    let d = difference(&a, &b).unwrap();
    assert_eq!(d.solid_ids().count(), 1);
    assert_eq!(d.solid(d.solid_ids().next().unwrap()).shells.len(), 2);
    assert_solid(&d, 1000.0 - 27.0, 600.0 + 54.0);
    let u = union(&a, &b).unwrap();
    assert_solid(&u, 1000.0, 600.0);
    let i = intersection(&a, &b).unwrap();
    assert_solid(&i, 27.0, 54.0);
}

#[test]
fn disjoint_solids_stay_apart() {
    let a = block("a", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let b = block("b", [3.0, 0.0, 0.0], [4.0, 1.0, 1.0]);
    let u = union(&a, &b).unwrap();
    assert_eq!(u.solid_ids().count(), 2);
    assert_solid(&u, 2.0, 12.0);
    assert_eq!(intersection(&a, &b).unwrap().solid_ids().count(), 0);
    assert_solid(&difference(&a, &b).unwrap(), 1.0, 6.0);
}

#[test]
fn a_rod_through_a_block_is_a_hole() {
    let a = block("a", [-10.0, -10.0, 0.0], [10.0, 10.0, 5.0]);
    let h = rod("h", [2.0, 1.0, -3.0], [0.0, 0.0, 1.0], 3.0, 20.0);
    let d = difference(&a, &h).unwrap();
    assert_solid(
        &d,
        2000.0 - 45.0 * PI,
        2.0 * (400.0 - 9.0 * PI) + 400.0 + 30.0 * PI,
    );
    assert_eq!(names(&d, "h.side"), 1);
    let u = union(&a, &h).unwrap();
    // The rod's caps replace the discs it takes from the block's faces.
    assert_solid(&u, 2000.0 + 15.0 * 9.0 * PI, 1200.0 + 6.0 * PI * 15.0);
    assert_eq!(names(&u, "h.side"), 2);
}

#[test]
fn a_ball_cut_by_a_plane_face_leaves_a_cap() {
    let s = ball("s", [0.0, 0.0, 0.0], 5.0);
    let a = block("a", [-10.0, -10.0, 3.0], [10.0, 10.0, 10.0]);
    let cap = intersection(&s, &a).unwrap();
    let h = 2.0;
    let disc = PI * (25.0 - 9.0);
    assert_solid(
        &cap,
        PI * h * h * (15.0 - h) / 3.0,
        2.0 * PI * 5.0 * h + disc,
    );
}

#[test]
fn coplanar_faces_merge_and_carry_both_names() {
    let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let b = block("b", [10.0, 0.0, 0.0], [20.0, 10.0, 10.0]);
    let u = union(&a, &b).unwrap();
    assert_solid(&u, 2000.0, 1000.0);
    assert_eq!(u.face_count(), 6);
    assert_eq!(names(&u, "a.end"), 1);
    let top = u
        .face_ids()
        .find(|&f| u.face(f).names.iter().any(|n| n.to_string() == "a.end"))
        .unwrap();
    assert!(u.face(top).names.iter().any(|n| n.to_string() == "b.end"));
}

/// The volume two cylinders of radii `a ≥ b` share when their axes cross at right angles.
fn crossing_volume(a: f64, b: f64) -> f64 {
    let n = 2000;
    let (h, mut sum) = (2.0 * b / n as f64, 0.0);
    for i in 0..n {
        let t = -b + h * (i as f64 + 0.5);
        sum += 4.0 * ((b * b - t * t) * (a * a - t * t)).sqrt();
    }
    sum * h
}

#[test]
fn equal_crossing_holes_split_each_other_at_the_touching_points() {
    let cube = block("k", [-10.0, -10.0, -10.0], [10.0, 10.0, 10.0]);
    let hx = rod("hx", [-10.0, 0.0, 0.0], [1.0, 0.0, 0.0], 4.0, 1000.0);
    let hy = rod("hy", [0.0, -10.0, 0.0], [0.0, 1.0, 0.0], 4.0, 1000.0);
    let two = difference(&difference(&cube, &hx).unwrap(), &hy).unwrap();
    let steinmetz = 16.0 * 64.0 / 3.0;
    let area = 6.0 * 400.0 - 4.0 * 16.0 * PI + 2.0 * 8.0 * PI * 20.0 - 16.0 * 16.0;
    assert_solid(&two, 8000.0 - 2.0 * 16.0 * PI * 20.0 + steinmetz, area);
    assert_eq!(names(&two, "hx.side"), 2);
    assert_eq!(names(&two, "hy.side"), 2);
}

#[test]
fn holes_a_hair_from_tangent_stay_valid() {
    let a = block("a", [0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    for (x, faces) in [(5.000001, 7), (4.999999, 8)] {
        let h = rod("h", [x, 10.0, 0.0], [0.0, 0.0, 1.0], 5.0, 1000.0);
        let d = difference(&a, &h).unwrap();
        assert!(check::check(&d).is_empty(), "{x}");
        assert_eq!(d.face_count(), faces, "{x}");
        let lens = if x < 5.0 {
            let (c, r) = (x, 5.0f64);
            r * r * (c / r).acos() - c * (r * r - c * c).sqrt()
        } else {
            0.0
        };
        let v = 4000.0 - 10.0 * (25.0 * PI - lens);
        assert!((measure::volume(&d) - v).abs() < 1e-9 * v, "{x}");
    }
}

#[test]
fn coaxial_cut_with_coincident_caps_leaves_a_tube() {
    let outer = rod("o", [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 15.0);
    let bore = rod("b", [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 15.0);
    let t = difference(&outer, &bore).unwrap();
    assert_solid(
        &t,
        PI * 75.0 * 15.0,
        2.0 * PI * 75.0 + 2.0 * PI * 15.0 * 15.0,
    );
    assert_eq!(names(&t, "b.start") + names(&t, "b.end"), 0);
    assert_eq!(t.face_count(), 4);
}

#[test]
fn coaxial_rods_unite_into_one_side_across_their_seams() {
    let a = rod("a", [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    let mut b = rod("b", [0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    b.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 1.0));
    let u = union(&a, &b).unwrap();
    assert_solid(&u, PI * 25.0 * 15.0, 2.0 * PI * 25.0 + 10.0 * PI * 15.0);
    assert_eq!(u.face_count(), 3);
    assert_eq!(names(&u, "a.side") + names(&u, "b.side"), 2);
}

#[test]
fn a_hole_through_a_rod_crosses_its_seam() {
    let body = rod("body", [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 10.0, 30.0);
    let h = rod("h", [-15.0, 0.0, 15.0], [1.0, 0.0, 0.0], 3.0, 1000.0);
    let d = difference(&body, &h).unwrap();
    let v = PI * 100.0 * 30.0 - crossing_volume(10.0, 3.0);
    assert!(check::check(&d).is_empty());
    assert!((measure::volume(&d) - v).abs() < 1e-6 * v);
    assert_eq!(d.face_count(), 4);
}

#[test]
fn a_plane_through_a_balls_poles_halves_it() {
    let s = ball("s", [0.0, 0.0, 0.0], 5.0);
    let half = intersection(&s, &block("k", [0.0, -10.0, -10.0], [10.0, 10.0, 10.0])).unwrap();
    assert_solid(&half, 2.0 / 3.0 * PI * 125.0, 2.0 * PI * 25.0 + PI * 25.0);
    assert_eq!(half.face_count(), 2);
}

#[test]
fn a_counterbore_and_a_boss_share_caps_with_the_plate() {
    let plate = block("p", [0.0, 0.0, 0.0], [40.0, 40.0, 10.0]);
    let h = rod("h", [20.0, 20.0, 0.0], [0.0, 0.0, 1.0], 5.0, 1000.0);
    let holed = difference(&plate, &h).unwrap();
    let cb = rod("cb", [20.0, 20.0, 10.0], [0.0, 0.0, -1.0], 8.0, 4.0);
    let bored = difference(&holed, &cb).unwrap();
    assert_solid(
        &bored,
        16000.0 - 250.0 * PI - 4.0 * 39.0 * PI,
        2.0 * 1600.0 + 1600.0 - 64.0 * PI - 25.0 * PI
            + 39.0 * PI
            + 16.0 * PI * 4.0
            + 10.0 * PI * 6.0,
    );
    assert_eq!(names(&bored, "cb.end"), 1);
    let boss = rod("b", [20.0, 20.0, 10.0], [0.0, 0.0, 1.0], 5.0, 8.0);
    let u = union(&plate, &boss).unwrap();
    assert_solid(
        &u,
        16000.0 + 200.0 * PI,
        2.0 * 1600.0 + 1600.0 + 10.0 * PI * 8.0,
    );
    assert_eq!(names(&u, "b.start"), 0);
}

/// The circle where two balls meet bounds both sphere faces, whose meshes refine against it.
#[test]
fn overlapping_balls_unite_and_mesh() {
    let (big, small) = (5.0, 4.0);
    let d = 14f64.sqrt();
    let lens = PI
        * (big + small - d).powi(2)
        * (d * d + 2.0 * d * small - 3.0 * small * small + 2.0 * d * big + 6.0 * small * big
            - 3.0 * big * big)
        / (12.0 * d);
    let volume = 4.0 / 3.0 * PI * (big.powi(3) + small.powi(3)) - lens;
    let h1 = (small - big + d) * (small + big - d) / (2.0 * d);
    let h2 = (big - small + d) * (big + small - d) / (2.0 * d);
    let area = 4.0 * PI * (big * big + small * small) - 2.0 * PI * (big * h1 + small * h2);
    let u = union(
        &ball("a", [0.0, 0.0, 0.0], big),
        &ball("b", [3.0, 2.0, 1.0], small),
    )
    .unwrap();
    assert_solid(&u, volume, area);
}

#[test]
fn a_solid_minus_itself_is_empty() {
    let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    for r in [
        difference(&a, &a.clone()).unwrap(),
        intersection(&a, &block("b", [20.0, 0.0, 0.0], [30.0, 10.0, 10.0])).unwrap(),
    ] {
        assert_eq!(r.solid_ids().count(), 0);
        assert_eq!(r.face_count(), 0);
        assert!(check::check(&r).is_empty());
    }
}

/// Within the tolerance of tangent a hole touches the wall: the block touches itself along that
/// line, one solid round an edge four faces use. Just past it the hole cuts a slot, its cap's
/// sliver outside the wall decided by the exact side.
#[test]
fn holes_at_the_tolerance_from_tangent_touch_or_cut() {
    let a = block("a", [0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    for x in [5.0 + 5e-8, 5.0 - 5e-8, 5.0 - 9e-8] {
        let h = rod("h", [x, 10.0, 0.0], [0.0, 0.0, 1.0], 5.0, 1000.0);
        let d = difference(&a, &h).unwrap();
        assert!(check::check(&d).is_empty(), "{x}: {:?}", check::check(&d));
        assert_eq!(d.solid_ids().count(), 1, "{x}");
        assert_eq!(d.radial_edges().count(), 1, "{x}");
        let v = 4000.0 - 250.0 * PI;
        assert!((measure::volume(&d) - v).abs() < 1e-9 * v, "{x}");
    }
    for x in [5.0 - 1.5e-7, 5.0 - 3e-7] {
        let h = rod("h", [x, 10.0, 0.0], [0.0, 0.0, 1.0], 5.0, 1000.0);
        let d = difference(&a, &h).unwrap();
        assert!(check::check(&d).is_empty(), "{x}");
        assert_eq!(d.face_count(), 8, "{x}");
        let (c, r) = (x, 5.0f64);
        let lens = r * r * (c / r).acos() - c * (r * r - c * c).sqrt();
        let v = 4000.0 - 10.0 * (25.0 * PI - lens);
        assert!((measure::volume(&d) - v).abs() < 1e-9 * v, "{x}");
    }
}

/// Faces 1.5 times the tolerance off coplanar leave slivers that are classified by their exact
/// side rather than refused.
#[test]
fn faces_just_past_the_tolerance_from_coplanar_unite() {
    let a = block("a", [0.0, 0.0, 0.0], [20.0, 20.0, 10.0]);
    let b = block("b", [20.0, 0.0, 1.5e-7], [40.0, 20.0, 10.0 + 1.5e-7]);
    let u = union(&a, &b).unwrap();
    assert!(check::check(&u).is_empty());
    assert!((measure::volume(&u) - 8000.0).abs() < 1e-9 * 8000.0);
}

/// A relief bore 0.05 mm over a bore leaves annuli thinner than a polygon of their circles can
/// find an inside point in.
#[test]
fn a_relief_bore_leaves_thin_annuli() {
    let body = rod("b", [0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 52.5, 45.0);
    let bore = rod("h", [0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 45.0, 47.0);
    let relief = rod("r", [0.0, 0.0, 10.0], [0.0, 0.0, 1.0], 45.05, 24.0);
    let d = difference(&difference(&body, &bore).unwrap(), &relief).unwrap();
    let v =
        PI * (52.5f64.powi(2) - 45.0f64.powi(2)) * 45.0 - PI * (45.05f64.powi(2) - 2025.0) * 24.0;
    assert!(check::check(&d).is_empty());
    assert!((measure::volume(&d) - v).abs() < 1e-9 * v);
}

fn spline_disc(z: f64, h: f64) -> Brep {
    let pts: Vec<Vec2> = (0..8)
        .map(|i| {
            let a = i as f64 * TAU / 8.0;
            Vec2::new(6.0 * a.cos(), 4.0 * a.sin())
        })
        .collect();
    let p = Profile::points(&pts, PointsInterp::PeriodicSpline, "s").unwrap();
    extrude(&p, &Frame::WORLD.translated(Vec3::new(0.0, 0.0, z)), h, "e").unwrap()
}

/// A solid with spline edges against an exact copy keeps its edges whole: curves that run together
/// meet only at their ends.
#[test]
fn a_spline_solid_unites_with_itself_unchanged() {
    let a = spline_disc(0.0, 2.0);
    let v = measure::volume(&a);
    for r in [
        union(&a, &a.clone()).unwrap(),
        intersection(&a, &a.clone()).unwrap(),
    ] {
        assert!(check::check(&r).is_empty());
        assert_eq!(r.edge_ids().count(), a.edge_ids().count());
        assert!((measure::volume(&r) - v).abs() < 1e-9 * v);
        let m = mesh::tessellate(&r, &COARSE).unwrap();
        assert!(mesh::report(&r, &m, r.solid_ids().next().unwrap()).watertight());
    }
}

/// Two extrusions of one spline in frames a height apart have the same side surface, so stacked
/// they unite into one side face.
#[test]
fn stacked_spline_extrusions_share_their_side() {
    let (a, b) = (spline_disc(0.0, 2.0), spline_disc(2.0, 3.0));
    let u = union(&a, &b).unwrap();
    assert!(check::check(&u).is_empty());
    assert_eq!(u.face_count(), 3);
    let v = measure::volume(&a) / 2.0 * 5.0;
    assert!((measure::volume(&u) - v).abs() < 1e-9 * v);
}

#[test]
fn staggered_spline_patches_unite_and_unify_to_one_roof() {
    use springrep::{boolean::unify, pick::faces_named};

    // Both roofs are z = 2 + x(2 − x)/2 for 0 ≤ x ≤ 2. Their rulings run
    // along y over [0, 2] and [1, 3], so neither patch covers the other.
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let heights = [vec![2.0; 2], vec![3.0; 2], vec![2.0; 2]];
    let a = slab(&Frame::WORLD, [2.0; 2], (&u, &v), &heights, "a").unwrap();
    let shifted = Frame::WORLD.translated(Vec3::Y);
    let b = slab(&shifted, [2.0; 2], (&u, &v), &heights, "b").unwrap();

    // Each end has area ∫ z dx = 14/3. The other faces sweep the base,
    // two walls and the arc of length ∫ √(1 + (1 − x)²) dx through 3.
    let end = 14.0 / 3.0;
    let roof = 3.0 * (2.0f64.sqrt() + 1.0f64.asinh());
    let area = 2.0 * end + 3.0 * 6.0 + roof;
    for (first, second) in [(&a, &b), (&b, &a)] {
        let joined = union(first, second).unwrap();
        assert_solid(&joined, 3.0 * end, area);
        let whole = unify(&joined).unwrap();
        assert_solid(&whole, 3.0 * end, area);
        assert_eq!(whole.face_count(), 6);
        let tops = faces_named(&whole, "a.top");
        assert_eq!(tops.len(), 1);
        assert_eq!(tops, faces_named(&whole, "b.top"));
        assert!((measure::face_area(&whole, *tops.first().unwrap()) - roof).abs() < 1e-9);
    }
}

#[test]
fn staggered_spline_patches_touch_across_their_rulings_and_share_no_material() {
    // Both roofs are z = 2 + x(2 − x)/2: the base's over x in [0, 2], and the cap's, which sits on
    // it up to z = 4, over [1/4, 9/4]. Neither patch covers the other.
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let heights = |a, b, c| [vec![a; 2], vec![b; 2], vec![c; 2]];
    let base = slab(
        &Frame::WORLD,
        [2.0; 2],
        (&u, &v),
        &heights(2.0, 3.0, 2.0),
        "base",
    )
    .unwrap();
    let above = Frame::new(Vec3::new(0.25, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let cap = slab(
        &above,
        [2.0; 2],
        (&u, &v),
        &heights(1.78125, 1.03125, 2.28125),
        "cap",
    )
    .unwrap();
    // 2∫ z dx over [0, 2], and 2∫ (4 − z) dx over [1/4, 9/4].
    let (vb, vc) = (28.0 / 3.0, 163.0 / 24.0);
    for (first, second, kept) in [(&base, &cap, vb), (&cap, &base, vc)] {
        assert_eq!(intersection(first, second).unwrap().solid_ids().count(), 0);
        for (b, want) in [
            (union(first, second).unwrap(), vb + vc),
            (difference(first, second).unwrap(), kept),
        ] {
            assert!(check::check(&b).is_empty());
            let got = measure::volume(&b);
            assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
        }
    }
}

/// A drum of radius 5, 0 ≤ z ≤ 10, and a sleeve 5 ≤ ρ ≤ 7, 2 ≤ z ≤ 8, whose bore is the drum's
/// cylinder written as a rational B-spline surface (the nine-point circle swept along z): the bore
/// and the drum's side are one surface where they overlap, and the union keeps neither there.
#[test]
fn a_sleeve_with_a_spline_bore_on_a_drum_unites_without_the_bore() {
    use springrep::{
        edit::move_faces,
        geom::{NurbsSurface, Surface},
    };
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (0.0, 5.0, 1.0),
        (-5.0, 5.0, w),
        (-5.0, 0.0, 1.0),
        (-5.0, -5.0, w),
        (0.0, -5.0, 1.0),
        (5.0, -5.0, w),
        (5.0, 0.0, 1.0),
        (5.0, 5.0, w),
        (0.0, 5.0, 1.0),
    ];
    let (mut ctrl, mut weights) = (Vec::new(), Vec::new());
    for (x, y, wt) in ring {
        ctrl.extend([Vec3::new(x, y, 2.0), Vec3::new(x, y, 8.0)]);
        weights.extend([wt, wt]);
    }
    let around = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let bore = NurbsSurface::new(
        (2, 1),
        (around, vec![0.0, 0.0, 1.0, 1.0]),
        (9, 2),
        ctrl,
        Some(weights),
    )
    .unwrap();
    let hole = Profile::named_circle(Vec2::ZERO, 10.0, "bore").loops;
    let section = Profile::named_circle(Vec2::ZERO, 14.0, "outer").with_holes(hole);
    let base = Frame::new(Vec3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let plain = extrude(&section, &base, 6.0, "sleeve").unwrap();
    let f = plain
        .face_ids()
        .find(|&f| plain.face(f).names.iter().any(|n| n.face == "bore"))
        .unwrap();
    let moved = std::collections::HashMap::from([(f, Surface::Nurbs(Box::new(bore)))]);
    let sleeve = move_faces(&plain, &moved).unwrap();
    let drum = rod("drum", [0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let joined = union(&drum, &sleeve).unwrap();
    // π·5²·10 + π(7² − 5²)·6. Faces: the drum's ends, its side less the bore's 2π·5·6, the
    // sleeve's annular ends and its outer side.
    let area = 50.0 * PI + (100.0 * PI - 60.0 * PI) + 48.0 * PI + 84.0 * PI;
    assert_solid(&joined, 394.0 * PI, area);
}

#[test]
fn a_rod_touching_a_box_face_along_a_line_takes_nothing_from_it() {
    // The rod's side touches the face x = 10 along its middle, where both faces' interior points
    // fall; overlaps within the tolerance are the same touch.
    for overlap in [0.0, 1e-9, 5e-8, 1e-7] {
        let a = block("a", [0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
        let c = rod("c", [15.0 - overlap, 5.0, 2.0], [0.0, 0.0, 1.0], 5.0, 6.0);
        let d = difference(&a, &c).unwrap();
        assert_solid(&d, 1000.0, 600.0);
        assert_eq!(intersection(&a, &c).unwrap().solid_ids().count(), 0);
    }
}

#[test]
fn a_tube_a_hair_off_the_axis_of_its_pocket_meets_the_wall_in_a_crescent() {
    // A tube of outer radius 2.4 in a pocket of the same radius, its axis 0.38 µm off the
    // pocket's, as an insert placed by a pose given to a tenth of a micron sits in its wall: it
    // meets the wall only in the crescent of its circle outside the pocket's, along its 4 mm. Its
    // end faces are lunes 0.38 µm wide whose chords sag 30 times further, so whether they check
    // valid turns on the angle the tube's circles start at, which each turn below varies.
    let r = 2.4;
    let (ex, ey) = (1.95e-4f64, 3.31e-4f64);
    let e = (ex * ex + ey * ey).sqrt();
    let wall = difference(
        &block("wall", [-6.0, -6.0, 0.0], [6.0, 6.0, 8.0]),
        &rod("pocket", [0.0, 0.0, 2.0], [0.0, 0.0, 1.0], r, 7.0),
    )
    .unwrap();
    let lens = 2.0 * r * r * (e / (2.0 * r)).acos() - 0.5 * e * (4.0 * r * r - e * e).sqrt();
    let want = (PI * r * r - lens) * 4.0;
    for turn in [0.5f64, 2.3, 2.7, 4.0, 5.5] {
        let at = |z: f64| {
            let x = Vec3::new(turn.cos(), turn.sin(), 0.0);
            Frame::new(Vec3::new(ex, ey, z), Vec3::Z, x).unwrap()
        };
        let tube = difference(
            &extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &at(2.4), 4.0, "o").unwrap(),
            &extrude(&Profile::circle(Vec2::ZERO, 3.0), &at(1.4), 6.0, "b").unwrap(),
        )
        .unwrap();
        let x = intersection(&wall, &tube).unwrap_or_else(|e| panic!("turn {turn}: {e}"));
        assert!(check::check(&x).is_empty(), "turn {turn}");
        let got = measure::volume(&x);
        assert!(
            (got - want).abs() <= 1e-7 * want,
            "turn {turn}: {got} vs {want}"
        );
    }
}

#[test]
fn faces_within_a_micron_of_each_other_all_over_only_touch() {
    // A is the cube 0..4; B starts `o` inside A's face x = 4, its faces y = 0 and y = 4 on A's,
    // from below A's floor to z = 3. B's face lies within o of A's all over, so where o is under
    // the micron that a part placed by a rounded pose sits off its seat, the two only touch: no
    // common part, A's 64 and B's 64 together, A's 64 alone. Past it, the sliver o × 4 × 3 is kept.
    let a = block("a", [0.0; 3], [4.0; 3]);
    for o in [1.2e-7, 1.6e-7, 5e-7, 9e-7, 3e-6] {
        let b = block("b", [4.0 - o, 0.0, -1.0], [8.0, 4.0, 3.0]);
        let common = if o < 1e-6 { 0.0 } else { o * 4.0 * 3.0 };
        let b_volume = if o < 1e-6 { 64.0 } else { (4.0 + o) * 16.0 };
        for (name, r, want) in [
            ("common", intersection(&a, &b), common),
            ("union", union(&a, &b), 64.0 + b_volume - common),
            ("cut", difference(&a, &b), 64.0 - common),
        ] {
            let x = r.unwrap_or_else(|e| panic!("{o} {name}: {e}"));
            assert!(check::check(&x).is_empty(), "{o} {name}");
            let got = measure::volume(&x);
            assert!((got - want).abs() <= 1e-11, "{o} {name}: {got} vs {want}");
        }
    }
}

#[test]
fn a_tube_within_a_micron_of_its_pockets_axis_only_touches_the_wall() {
    // As the crescent test's tube, its axis 0.51 µm off the pocket's: the crescent's tips would run
    // within the tolerance of both cylinders for half a millimetre, so the tube sits in the pocket.
    let r = 2.4;
    let wall = difference(
        &block("wall", [-6.0, -6.0, 0.0], [6.0, 6.0, 8.0]),
        &rod("pocket", [0.0, 0.0, 2.0], [0.0, 0.0, 1.0], r, 7.0),
    )
    .unwrap();
    for turn in [0.5f64, 2.7] {
        let x = Vec3::new(turn.cos(), turn.sin(), 0.0);
        let at = |z: f64| Frame::new(Vec3::new(3e-7, 4.1e-7, z), Vec3::Z, x).unwrap();
        let tube = difference(
            &extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &at(2.4), 4.0, "o").unwrap(),
            &extrude(&Profile::circle(Vec2::ZERO, 3.0), &at(1.4), 6.0, "b").unwrap(),
        )
        .unwrap();
        let common = intersection(&wall, &tube).unwrap_or_else(|e| panic!("turn {turn}: {e}"));
        assert_eq!(common.solid_ids().count(), 0, "turn {turn}");
    }
}

#[test]
fn flush_faces_crossing_at_a_hair_meet_along_their_line() {
    // A 2 × 2 × 2 box in the cube 0..4, its face x = 4 on the cube's, turned 1.56e-5 rad about an
    // oblique axis through that face and moved by up to 1e-5 mm: the two faces cross along a line
    // across the box's face, as a plate placed by a pose rounded in its fifth decimal meets its
    // cover. Planes that far off parallel put their meeting line 1e-5 mm off both where its point
    // was found as the difference of two numbers 1 − c² apart. Every result is valid, and the
    // three agree: common and union add up to both, and the cube less the box is the cube less
    // the common part, a hair under the box's 8 where a wedge of it runs past the cube's face.
    let a = block("a", [0.0; 3], [4.0; 3]);
    for (turn, off) in [(1.56e-5f64, 0.0f64), (1.56e-5, -1e-5), (2.4e-5, 0.0)] {
        let mut b = block("b", [2.0, 1.0, 1.0], [4.0, 3.0, 3.0]);
        let axis = Vec3::new(0.0, 0.6, 0.8);
        b.transform(&Transform::rotation(Vec3::new(4.0, 2.2, 1.9), axis, turn));
        b.transform(&Transform::translation(Vec3::new(off, 0.0, 0.0)));
        let run = |r: Result<Brep, Error>, name: &str| {
            let x = r.unwrap_or_else(|e| panic!("{turn} {off} {name}: {e}"));
            assert!(check::check(&x).is_empty(), "{turn} {off} {name}");
            measure::volume(&x)
        };
        let common = run(intersection(&a, &b), "common");
        let joined = run(union(&a, &b), "union");
        let cut = run(difference(&a, &b), "cut");
        let vb = measure::volume(&b);
        assert!((common + joined - 64.0 - vb).abs() <= 1e-11, "{turn} {off}");
        assert!((cut - (64.0 - common)).abs() <= 1e-11, "{turn} {off}");
        assert!(
            common < 8.0 && common > 8.0 - 1e-3,
            "{turn} {off}: {common}"
        );
    }
}

#[test]
fn a_plane_a_millionth_off_a_cube_top_cuts_a_wedge() {
    // The half-space above z = s·y, s = 1e-6, as a 40 × 40 × 20 block, against the cube
    // (−5, −5, −10)–(5, 5, 0): the plane crosses the top along the x axis, at a sine of just under
    // the tangent threshold, and lies 2e-5 mm off it at the block's edges. The common part is a
    // wedge under the top's half y < 0, 5·s thick at y = −5, and nothing of it may be moved away.
    let s = 1e-6;
    let cube = block("cube", [-5.0, -5.0, -10.0], [5.0, 5.0, 0.0]);
    let f = Frame::from_axis(Vec3::ZERO, Vec3::new(0.0, -s, 1.0)).unwrap();
    let corner = f.origin - f.x * 20.0 - f.y * 20.0;
    let above = extrude(
        &Profile::rect(Vec2::new(20.0, 20.0), 40.0, 40.0),
        &Frame::new(corner, f.z, f.x).unwrap(),
        20.0,
        "above",
    )
    .unwrap();
    let common = intersection(&cube, &above).unwrap();
    let wedge = 10.0 * 5.0 * 5.0 * s / 2.0;
    let area = 50.0 + 50.0 * (1.0 + s * s).sqrt() + 10.0 * 5.0 * s + 2.0 * (5.0 * 5.0 * s / 2.0);
    assert_solid(&common, wedge, area);
    let cut = difference(&cube, &above).unwrap();
    assert!(check::check(&cut).is_empty());
    assert!((measure::volume(&cut) - (1000.0 - wedge)).abs() <= 1e-9);
}

#[test]
fn equal_boxes_a_millionth_apart_unite_as_one() {
    // Two 2 × 3 × 5 boxes, the second turned θ = 1e-6 rad about an oblique axis through the
    // middle and moved by d: every face of one lies within g of the other's, g at most θ times the
    // farthest corner's distance from the axis plus |d|, a few millionths, and crosses it at θ, a
    // sine at the tangent threshold, where the tolerance cannot place their crossing. Union and
    // common differ from the first box, and the cut from nothing, by at most g times its area.
    let a = block("a", [0.0; 3], [2.0, 3.0, 5.0]);
    let mut b = block("b", [0.0; 3], [2.0, 3.0, 5.0]);
    let (centre, axis, turn) = (Vec3::new(1.0, 1.5, 2.5), Vec3::new(0.6, 0.48, 0.64), 1e-6);
    let d = Vec3::new(1e-6, -7e-7, 5e-7);
    b.transform(&Transform::rotation(centre, axis, turn));
    b.transform(&Transform::translation(d));
    let far = a
        .vertex_ids()
        .map(|v| {
            let r = a.vertex(v).point - centre;
            (r - axis * r.dot(axis)).norm()
        })
        .fold(0.0, f64::max);
    let gap = turn * far + d.norm();
    let (va, area) = (30.0, 2.0 * (6.0 + 10.0 + 15.0));
    let run = |r: Result<Brep, Error>, name: &str| {
        let x = r.unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(check::check(&x).is_empty(), "{name}");
        measure::volume(&x)
    };
    let joined = run(union(&a, &b), "union");
    let common = run(intersection(&a, &b), "common");
    let cut = run(difference(&a, &b), "cut");
    for v in [joined, common] {
        assert!((v - va).abs() <= gap * area, "{v}");
    }
    assert!(cut <= gap * area, "{cut}");
}

#[test]
fn a_plane_a_ten_thousandth_over_a_paraboloids_vertex_cuts_its_tip() {
    // The paraboloid x² + y² ≤ 8z, z ≤ 8, turned from its parabola (a quadratic Bézier) about the
    // z axis, against a block whose top is z = h = 1e-4: the two meet in a circle of radius √(8h)
    // about the vertex, where the turned curve meets the axis.
    let (k, top, h) = (8.0f64, 8.0f64, 1e-4f64);
    let r = (k * top).sqrt();
    let meridian = Profile::outline(vec![
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![Vec2::ZERO, Vec2::new(r / 2.0, 0.0), Vec2::new(r, top)],
                weights: vec![1.0; 3],
            },
            "side",
        ),
        NamedSegment::line(Vec2::new(r, top), Vec2::new(0.0, top), "top"),
        NamedSegment::line(Vec2::new(0.0, top), Vec2::ZERO, "axis"),
    ]);
    let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let body = revolve(&meridian, &plane, Vec3::ZERO, Vec3::Z, TAU, "p").unwrap();
    let below = block("below", [-10.0, -10.0, -1.0], [10.0, 10.0, h]);
    let tip = intersection(&body, &below).unwrap();
    // ∫ π·k·z dz from 0 to h; the disk π·k·h and the side 2π∫ρ√(1 + (2ρ/k)²) dρ to √(k·h).
    let volume = PI * k * h * h / 2.0;
    let side = PI * k * k / 6.0 * ((1.0 + 4.0 * h / k).powf(1.5) - 1.0);
    assert_solid(&tip, volume, PI * k * h + side);
    let rest = difference(&body, &below).unwrap();
    assert!(check::check(&rest).is_empty());
    let whole = PI * k * top * top / 2.0;
    assert!((measure::volume(&rest) - (whole - volume)).abs() <= 1e-9 * whole);
}

/// Two cylinders micrometres across crossing at an odd angle: a loop's parameter images meet to a
/// gap far below the tolerance in space, however large it is in radians on so small a radius.
/// Valid every way round, the four results agreeing: |a ∪ b| = |a| + |b| − |a ∩ b| and so on.
#[test]
fn cylinders_micrometres_across_crossing_aslant_combine() {
    let cyl = |o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64| {
        let f = Frame::new(
            Vec3::from_array(o),
            Vec3::from_array(z),
            Vec3::from_array(x),
        )
        .unwrap();
        extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &f, h, "c").unwrap()
    };
    let a = cyl(
        [0.0, 0.0, -0.015],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        0.007173807691792167,
        0.03,
    );
    let b = cyl(
        [
            -0.002532118538179013,
            0.0072643840011615635,
            0.008785851568869818,
        ],
        [0.2734748768191249, -0.9104945125904419, -0.3101793582614065],
        [0.9618791461242749, 0.25886555049919935, 0.08818806617667722],
        0.0053024717958101335,
        0.03,
    );
    let results = [
        union(&a, &b),
        intersection(&a, &b),
        difference(&a, &b),
        difference(&b, &a),
    ];
    let mut vols = Vec::new();
    for r in results {
        let r = r.unwrap();
        assert!(check::check(&r).is_empty(), "{:?}", check::check(&r));
        vols.push(measure::volume(&r));
    }
    // Exact to the tolerance in space, so to it times the area in volume.
    let (va, vb) = (measure::volume(&a), measure::volume(&b));
    let bound = 1e-7 * (measure::area(&a) + measure::area(&b));
    assert!((vols[0] - (va + vb - vols[1])).abs() <= bound);
    assert!((vols[2] - (va - vols[1])).abs() <= bound);
    assert!((vols[3] - (vb - vols[1])).abs() <= bound);
}

/// A round thread, a 0.37 mm circle 8.01 mm out, screwed half a turn and a little, cut by a rod on
/// its axis whose side bites through the thread's section: the intersection is the same solid
/// whichever operand comes first, and valid.
#[test]
fn a_thread_and_a_rod_biting_into_it_intersect_either_way_round() {
    use springrep::sweep::{Helix, helix};
    let profile = Profile::circle(
        Vec2::new(8.013653159337178, 0.5917483297087343),
        2.0 * 0.37382307626072764,
    );
    let meridian = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let motion = Helix {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        rise: 0.25338470539470814,
        sign: 1.0,
    };
    let thread = helix(&profile, &meridian, &motion, 3.1916513479467015, "hel").unwrap();
    let rod = rod(
        "r",
        [0.0, 0.0, -1.0],
        [0.0, 0.0, 1.0],
        7.932446399148578,
        3.9922122959395665,
    );
    let ab = intersection(&thread, &rod).unwrap();
    let ba = intersection(&rod, &thread).unwrap();
    for x in [&ab, &ba] {
        assert!(check::check(x).is_empty(), "{:?}", check::check(x));
    }
    // Exact to the tolerance in space, so to it times the area in volume.
    let (va, vb) = (measure::volume(&ab), measure::volume(&ba));
    assert!((va - vb).abs() <= 1e-7 * measure::area(&ab), "{va} vs {vb}");
}

#[test]
fn a_block_sewn_under_a_patch_folded_over_its_rim_is_notched_across_the_rim() {
    use springrep::{
        geom::{Curve, NurbsSurface, Surface},
        sew::{Piece, Span, sew},
    };
    // The quartic Bézier patch S(u, v) = (s², v, 1/2 + 3s⁴/10 + v/10), s = 2u − 1: the graph of
    // f = 1/2 + 3x²/10 + y/10 over 0 ≤ x, y ≤ 1 twice, folded back along u = 1/2. Its boundary
    // lines v = 0 and v = 1 are closed, and pass x = 9/100 at u = 7/20 and at u = 13/20.
    let (xs, zs) = ([1.0, 0.0, -1.0 / 3.0, 0.0, 1.0], [0.8, 0.2, 0.8, 0.2, 0.8]);
    let ctrl: Vec<Vec3> = (0..5)
        .flat_map(|i| (0..2).map(move |j| Vec3::new(xs[i], j as f64, zs[i] + j as f64 / 10.0)))
        .collect();
    let mut knots = vec![0.0; 5];
    knots.extend([1.0; 5]);
    let patch = NurbsSurface::new(
        (4, 1),
        (knots, vec![0.0, 0.0, 1.0, 1.0]),
        (5, 2),
        ctrl,
        None,
    )
    .unwrap();
    // The top, the patch over 13/20 ≤ u ≤ 1, on the plan 9/100 ≤ x ≤ 1, 0 ≤ y ≤ 1, an upright
    // wall under each of its sides and the floor z = 0.
    let line = |along_v: bool, at: f64, t0: f64, t1: f64| {
        Span::new(Curve::Nurbs(Box::new(patch.iso_curve(along_v, at))), t0, t1)
    };
    let sides = vec![
        line(false, 0.0, 0.65, 1.0),
        line(true, 1.0, 0.0, 1.0),
        line(false, 1.0, 1.0, 0.65),
        line(true, 0.65, 1.0, 0.0),
    ];
    let down = |p: Vec3| Vec3::new(p.x, p.y, 0.0);
    let mut pieces = Vec::new();
    let mut floor = Vec::new();
    for (k, s) in sides.iter().enumerate() {
        let (a, b) = (s.curve.eval(s.t0), s.curve.eval(s.t1));
        let wall = vec![
            Span::line(down(a), down(b)).unwrap(),
            Span::line(down(b), b).unwrap(),
            Span::new(s.curve.clone(), s.t1, s.t0),
            Span::line(a, down(a)).unwrap(),
        ];
        pieces.push(Piece::planar(vec![wall], &format!("wall_{k}")).unwrap());
        floor.push(Span::line(down(a), down(b)).unwrap());
    }
    pieces.push(Piece::planar(vec![floor], "floor").unwrap());
    pieces.push(Piece::bounded(
        Surface::Nurbs(Box::new(patch.clone())),
        vec![sides],
        "top",
    ));
    let block = sew(&pieces, 0.0, "block").unwrap();
    assert!(check::check(&block).is_empty());
    let notch = extrude(
        &Profile::rect(Vec2::new(0.275, -0.25), 0.45, 1.5),
        &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
        4.0,
        "notch",
    )
    .unwrap();
    let notched = difference(&block, &notch).unwrap();
    assert!(check::check(&notched).is_empty());
    // The volume under f over a rectangle of the plan, in closed form; the solid is the block's
    // plan less the notch's [9/100, 1/2] × [0, 1/2].
    let under = |(x0, x1): (f64, f64), (y0, y1): (f64, f64)| {
        (x1 - x0) * (y1 - y0) / 2.0
            + (x1.powi(3) - x0.powi(3)) / 10.0 * (y1 - y0)
            + (x1 - x0) * (y1 * y1 - y0 * y0) / 20.0
    };
    let volume = under((0.09, 1.0), (0.0, 1.0)) - under((0.09, 0.5), (0.0, 0.5));
    // The top's area element √(1 + f_x² + f_y²) = √(a + b²x²), a = 101/100, b = 3/5, depends on
    // x alone: ∫ √(a + b²x²) dx = (x/2)√(a + b²x²) + (a/2b) arsinh(bx/√a). Each wall is f
    // integrated along its foot, and the floor is the L-shaped plan.
    let (a, b) = (1.01f64, 0.6f64);
    let g =
        |x: f64| x / 2.0 * (a + b * b * x * x).sqrt() + a / (2.0 * b) * (b * x / a.sqrt()).asinh();
    let top = (g(1.0) - g(0.09)) - 0.5 * (g(0.5) - g(0.09));
    let along_x = |y: f64, (x0, x1): (f64, f64)| {
        (x1 - x0) * (0.5 + y / 10.0) + (x1.powi(3) - x0.powi(3)) / 10.0
    };
    let along_y =
        |x: f64, (y0, y1): (f64, f64)| (y1 - y0) * (0.5 + 0.3 * x * x) + (y1 * y1 - y0 * y0) / 20.0;
    let walls = along_x(0.0, (0.5, 1.0))
        + along_y(1.0, (0.0, 1.0))
        + along_x(1.0, (0.09, 1.0))
        + along_y(0.09, (0.5, 1.0))
        + along_x(0.5, (0.09, 0.5))
        + along_y(0.5, (0.0, 0.5));
    let area = top + (0.91 - 0.41 * 0.5) + walls;
    let (got_a, got_v) = measure::area_and_volume(&notched);
    assert!(
        (got_v - volume).abs() <= 1e-9 * volume,
        "volume {got_v} vs {volume}"
    );
    assert!(
        (got_a - area).abs() <= 1e-9 * area,
        "area {got_a} vs {area}"
    );
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() <= 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

#[test]
fn a_cut_across_a_spline_tops_c1_knot_follows_its_tangent_and_rounds() {
    // A slab 20 × 20 whose top z = F(x) is the cubic B-spline on the knots 0, 0, 0, 0, ½, ½, 1, 1,
    // 1, 1 over x/20, its heights 3, 3, 3, 7, 7, 7: C¹ only at the double knot, x = 10, where its
    // curvature turns from 0.12 to −0.12. Inserting that knot once more splits it into the Béziers
    // 3, 3, 3, 5 and 5, 7, 7, 7, so with s the fraction along each half, z = 3 + 2s³ and then
    // z = 7 − 2(1 − s)³. Cut along y = 10, the top meets the cut in a traced curve that crosses
    // the knot. A C² interpolant through that curve's points rings about the knot, its tangent off
    // the true one by far more than its points are off the curve; joined only C¹ at the knot, it
    // follows the tangent on either side.
    let heights: Vec<Vec<f64>> = [3.0, 3.0, 3.0, 7.0, 7.0, 7.0].map(|h| vec![h; 2]).to_vec();
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let across = [0.0, 0.0, 1.0, 1.0];
    let top = slab(
        &Frame::WORLD,
        [20.0, 20.0],
        (&knots, &across),
        &heights,
        "s",
    )
    .unwrap();
    let cut = difference(&top, &block("cut", [-1.0, 10.0, -1.0], [21.0, 30.0, 20.0])).unwrap();
    assert!(check::check(&cut).is_empty());
    let traced: Vec<_> = cut
        .edge_ids()
        .filter(|&e| matches!(cut.edge(e).curve, Some(Curve::Intersection(_))))
        .collect();
    assert_eq!(traced.len(), 1);
    let x = cut.edge(traced[0]);
    let Some(Curve::Intersection(c)) = &x.curve else {
        unreachable!()
    };
    let [a, b] = &c.surfaces;
    // The curve's tangent against the true one, the cross product of the two surfaces' normals,
    // finely enough to see a ring a few of the trace's spans wide: it was 2.4e-5 about the knot,
    // and as much at the ends, where the spline was left not-a-knot.
    let mut worst = 0.0f64;
    for i in 0..=100_000 {
        let t = x.range.0 + (x.range.1 - x.range.0) * f64::from(i) / 100_000.0;
        let [p, d, _] = c.approx.eval_ders(t, 1);
        let (ua, ub) = (a.project(p), b.project(p));
        let true_way = a.normal(ua.x, ua.y).cross(b.normal(ub.x, ub.y));
        worst = worst.max(d.cross(true_way).norm() / (d.norm() * true_way.norm()));
    }
    assert!(
        worst <= 1e-6,
        "the traced curve's tangent is off by {worst:e}"
    );

    // Rounded 1, the round's section is the corner between the cut's plane and the top, square
    // everywhere since the top's normal has no part along y, less the quarter disc: A = 1 − π/4,
    // its centroid off the curve by a fixed amount. Pappus's theorem for a section swept square
    // to a plane curve takes A times the curve's length, less A times the centroid's offset times
    // the curve's turning, which is nothing here, F being flat at both ends. The length is
    // ∫₀¹ √(20² + F'(u)²) du, F' = 12s² on the first half and 12(1 − s)² on the second, du = ds/2:
    // ∫₀¹ √(400 + 144s⁴) ds, by Gauss–Legendre, the rules agreeing.
    let length = |n: usize| {
        let rule = gauss_legendre(n);
        let pieces = 64;
        (0..pieces)
            .map(|k| {
                let (lo, hi) = (k as f64 / pieces as f64, (k + 1) as f64 / pieces as f64);
                rule.iter()
                    .map(|&(x, w)| {
                        let s = lo + 0.5 * (x + 1.0) * (hi - lo);
                        0.5 * (hi - lo) * w * (400.0 + 144.0 * s.powi(4)).sqrt()
                    })
                    .sum::<f64>()
            })
            .sum::<f64>()
    };
    let (l16, l24) = (length(16), length(24));
    assert!((l16 - l24).abs() <= 1e-12 * l24);
    // The slab's half: 10 times ∫₀²⁰ F dx = 200 (½(3 + ½) + ½(7 − ½)).
    let half = 1000.0;
    assert!((measure::volume(&cut) - half).abs() <= 1e-9 * half);
    let round = fillet_edges(&cut, &traced, 1.0, "r").unwrap();
    assert!(check::check(&round).is_empty());
    let expected = half - (1.0 - PI / 4.0) * l24;
    let v = measure::volume(&round);
    assert!((v - expected).abs() <= 1e-6, "volume {v} vs {expected}");
    let m = mesh::tessellate(&round, &COARSE).unwrap();
    for s in round.solid_ids() {
        assert!(mesh::report(&round, &m, s).watertight());
    }
}

/// A slanted bore through a block's side and the round corner the side runs on into, tangent:
/// where the bore's rim crosses from the flat to the round, its two edges are cut from two fitted
/// intersection curves, each of whose derivative follows its curve only as well as its points lie
/// on it. Both are held at that vertex to the tangent their surfaces give, which is one there, so
/// the edges run on into each other with no kink: a ball rolled round the rim crosses the vertex
/// square to the one tangent.
#[test]
fn a_bore_through_a_side_and_its_round_corner_runs_on_without_a_kink_where_they_meet() {
    let p = |x: f64, y: f64| Vec2::new(x, y);
    let outline = Profile::outline(vec![
        NamedSegment::line(p(-10.0, -10.0), p(10.0, -10.0), "s"),
        NamedSegment::line(p(10.0, -10.0), p(10.0, 6.0), "e"),
        NamedSegment::arc(p(6.0, 6.0), 4.0, 0.0, 0.5 * PI, "corner"),
        NamedSegment::line(p(6.0, 10.0), p(-10.0, 10.0), "n"),
        NamedSegment::line(p(-10.0, 10.0), p(-10.0, -10.0), "w"),
    ]);
    let body = extrude(&outline, &Frame::WORLD, 10.0, "block").unwrap();
    let axis = Vec3::new(1.0, 0.35, 0.2).unit().unwrap();
    let frame = Frame::from_axis(Vec3::new(10.0, 6.0, 5.0) - axis * 8.0, axis).unwrap();
    let bore = springrep::primitive::cylinder(&frame, 1.7, 16.0, "bore").unwrap();
    let out = difference(&body, &bore).unwrap();
    assert!(check::check(&out).is_empty());
    let named = |f, name: &str| {
        out.face(f)
            .names
            .iter()
            .any(|n| format!("{}.{}", n.feature, n.face) == name)
    };
    // The rim's edges, on the bore and either the side or the corner, and their vertices.
    let rim: Vec<_> = out
        .edge_ids()
        .filter(|&e| {
            let fs: Vec<_> = out
                .edge_uses(e)
                .iter()
                .map(|&u| out.coedge_face(u))
                .collect();
            fs.iter().any(|&f| named(f, "bore.side"))
                && fs
                    .iter()
                    .any(|&f| named(f, "block.e") || named(f, "block.corner"))
        })
        .collect();
    // The unit tangent leaving vertex `v` along edge `e`.
    let leaving = |e, v| {
        let x = out.edge(e);
        let c = x.curve.as_ref().expect("a rim edge has a curve");
        let (t, sign) = if x.start == v {
            (x.range.0, 1.0)
        } else {
            (x.range.1, -1.0)
        };
        c.d1(t).1.unit().unwrap() * sign
    };
    let mut seams = 0;
    for &e in &rim {
        for &f in &rim {
            if e >= f {
                continue;
            }
            let (a, b) = (out.edge(e), out.edge(f));
            for v in [a.start, a.end] {
                if v != b.start && v != b.end {
                    continue;
                }
                // Only where the rim crosses from the side to the corner.
                let on = |x| {
                    out.edge_uses(x)
                        .iter()
                        .any(|&u| named(out.coedge_face(u), "block.corner"))
                };
                if on(e) == on(f) {
                    continue;
                }
                seams += 1;
                // A fitted edge's tangent at its own end is its surfaces' there; its end lies
                // within the tolerance of the vertex, not on it (3.9e-9 here), so the two edges'
                // tangents differ by that gap times the curve's curvature, not by its fit's.
                for x in [e, f] {
                    let c = out.edge(x).curve.as_ref().expect("a rim edge has a curve");
                    if !matches!(c, Curve::Intersection(_)) {
                        continue;
                    }
                    let fs: Vec<_> = out
                        .edge_uses(x)
                        .iter()
                        .map(|&u| out.coedge_face(u))
                        .collect();
                    let (t, sign) = if out.edge(x).start == v {
                        (out.edge(x).range.0, 1.0)
                    } else {
                        (out.edge(x).range.1, -1.0)
                    };
                    let q = c.eval(t);
                    let normal = |f| {
                        let s = &out.face(f).surface;
                        let uv = s.project(q);
                        s.normal(uv.x, uv.y)
                    };
                    let exact = normal(fs[0]).cross(normal(fs[1])).unit().unwrap();
                    let off = exact.cross(leaving(x, v) * sign).norm();
                    assert!(
                        off < 1e-11,
                        "edge {x:?} off its surfaces' tangent by {off:e}"
                    );
                }
                let kink = (leaving(e, v) + leaving(f, v)).norm();
                assert!(kink < 1e-9, "kink {kink:e} at {:?}", out.vertex(v).point);
            }
        }
    }
    assert_eq!(seams, 2);
}

/// The quarter `k` (counted anticlockwise from +x) of a disc of radius 3.5, cut along the lines
/// through (x, 0), `off` below the disc's centre, from z = `floor` to 3.
fn disc_quarter(x: f64, off: f64, k: usize, floor: f64) -> Brep {
    let r = 3.5;
    let lean = (off / r).asin();
    let turns = [-lean, 0.5 * PI, PI + lean, 1.5 * PI, TAU - lean];
    let (from, to) = (turns[k], turns[k + 1]);
    let (corner, centre) = (Vec2::new(x, 0.0), Vec2::new(x, off));
    let on = |t: f64| Vec2::new(centre.x + r * t.cos(), centre.y + r * t.sin());
    let arc = |from: f64, to: f64, name: &str| {
        let arc = Segment::Arc {
            center: centre,
            radius: r,
            start: from,
            sweep: to - from,
        };
        NamedSegment::new(arc, name)
    };
    let line = |a: Vec2, b: Vec2, name: &str| NamedSegment::new(Segment::Line { a, b }, name);
    let mut segments = vec![line(corner, on(from), "in")];
    if k == 0 {
        segments.extend([arc(from, 0.0, "sliver"), arc(0.0, to, "arc")]);
    } else {
        segments.push(arc(from, to, "arc"));
    }
    segments.push(line(on(to), corner, "out"));
    let outline = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let frame = Frame::WORLD.translated(Vec3::Z * floor);
    extrude(&outline, &frame, 3.0 - floor, "tool").unwrap()
}

#[test]
fn quarters_of_a_disc_just_off_the_plates_underside_cut_whole_holes() {
    // A plate 3 thick less two discs in quarters, the second short of one, that stop 1.1e-7 above
    // its underside. The cut moves the quarters' floors down onto it, and leaves their walls: the
    // arcs at the two ends of one wall are then between faces moved by one distance at one end and
    // not at the other, and must still close the same wall.
    let (x, r) = (-211.5, 3.5_f64);
    let at = Frame::WORLD.translated(Vec3::new(-230.0, -11.0, 0.0));
    let plate = primitive::block(&at, Vec3::new(60.0, 25.0, 3.0), "plate").unwrap();
    for off in [0.004_f64, 0.0045] {
        let quarters = [(0, 3), (0, 0), (0, 1), (0, 2), (1, 1), (1, 0), (1, 2)];
        let tools = quarters.map(|(d, k)| disc_quarter(x + 19.0 * d as f64, off, k, 1.1e-7));
        let out = difference_all(&plate, &tools.each_ref()).unwrap();
        assert!(check::check(&out).is_empty());
        // The missing quarter is the disc's quarter less the strip between its centre and the cut.
        let strip = 0.5 * (off * (r * r - off * off).sqrt() + r * r * (off / r).asin());
        let missing = 0.25 * PI * r * r - strip;
        let want = 3.0 * (60.0 * 25.0 - 2.0 * PI * r * r + missing);
        assert!(
            (measure::volume(&out) - want).abs() < 1e-4,
            "{} vs {want}",
            measure::volume(&out)
        );
    }
}

/// Two crossing cylinders meet in two closed curves, which touch where the cylinders do. Each is
/// cut into pieces where the faces' seams cross it, and the pieces of one curve share its fit,
/// whose tangent is one at such a cut: no such cut is held to the surfaces' tangent, so no knot is
/// inserted to the degree there, and each edge keeps the fit as it was made.
#[test]
fn pieces_of_one_cut_curve_keep_their_fit() {
    let frame = |o: Vec3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    let a = primitive::cylinder(
        &frame(Vec3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X),
        2.0,
        10.0,
        "a",
    );
    let b = primitive::cylinder(
        &frame(Vec3::new(-5.0, 0.5, 0.0), Vec3::X, Vec3::Y),
        1.5,
        10.0,
        "b",
    );
    let out = intersection(&a.unwrap(), &b.unwrap()).unwrap();
    assert!(check::check(&out).is_empty());
    let cut: Vec<_> = out
        .edge_ids()
        .filter(|&e| matches!(out.edge(e).curve, Some(Curve::Intersection(_))))
        .collect();
    assert!(cut.len() >= 4, "{}", cut.len());
    for &e in &cut {
        let Some(Curve::Intersection(c)) = &out.edge(e).curve else {
            unreachable!()
        };
        let (p, knots) = (c.approx.degree(), c.approx.knots());
        let (lo, hi) = (knots[p], knots[knots.len() - 1 - p]);
        for &k in knots.iter().filter(|&&k| k > lo && k < hi) {
            let m = knots.iter().filter(|&&x| x == k).count();
            assert!(
                m < p,
                "a knot of multiplicity {m} at {k} on a degree {p} fit"
            );
        }
    }
}

#[test]
fn a_ring_cut_by_a_face_along_its_axis_and_a_hair_off_it_splits_where_the_face_is() {
    // A ring about the y axis, its tube of radius r at R, and a block from the plane x = d, along
    // the axis, out past the ring. The block holds half the ring less a sliver d wide through the
    // tube at either side of the axis: `π²Rr² − 2πr²·d`. A plane within the tolerance's order of
    // the axis meets the ring only on meridians within d/R of a quarter turn from its normal,
    // which reading the meridians' angle could not resolve: the block came back holding the whole
    // ring, or none, or was refused.
    let (big, r) = (7.8, 0.1);
    let xy = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap();
    let ring = revolve(
        &Profile::circle(Vec2::new(big, 0.0), 2.0 * r),
        &xy,
        Vec3::ZERO,
        Vec3::Y,
        TAU,
        "ring",
    )
    .unwrap();
    let whole = 2.0 * PI * PI * big * r * r;
    let near = |got: f64, want: f64| {
        // The cut's two circles, `4πr` round, each within the tolerance of where it is.
        assert!(
            (got - want).abs() <= 4.0 * PI * r * 1e-7,
            "{got:.12} against {want:.12}"
        );
    };
    for d in [0.0, 3e-8, 5e-8, 6e-8, 1e-7, 1.5e-7, 1e-6, 1e-5, 1e-3] {
        let b = block("b", [d, -1.0, -10.0], [d + 10.0, 1.0, 10.0]);
        let inside = whole / 2.0 - 2.0 * PI * r * r * d;
        let i = intersection(&ring, &b).unwrap();
        let o = difference(&ring, &b).unwrap();
        let u = union(&ring, &b).unwrap();
        for s in [&i, &o, &u] {
            assert!(check::check(s).is_empty(), "d {d:e}");
        }
        near(measure::volume(&i), inside);
        near(measure::volume(&o), whole - inside);
        near(measure::volume(&u), 400.0 + whole - inside);
    }
}

/// A ball of radius 2 whose poles lie just inside a rod of radius 3, its axis parallel to the
/// rod's, with the rod's seam turned so that it crosses the ball and splits the meeting curve
/// beside the poles. Each split edge then passes a pole on its concave side, where a step of its
/// sampled image turns the angle about the ball's axis by over half a period.
#[test]
fn a_ball_whose_poles_lie_just_inside_a_rod_combines_with_it_whatever_the_rods_seam() {
    let (r, big, height) = (2.0, 3.0, 10.0);
    let ball = primitive::sphere(
        &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
        r,
        "ball",
    )
    .unwrap();
    // The ball's volume inside the rod whose axis is `d` from its own: the circle of radius ρ
    // about the ball's axis has the angle θ(ρ) of itself in the rod, over a column 2√(r² − ρ²)
    // tall. With ρ = r·sin s the column's root goes, and the kink of θ at ρ = 3 − d is a node.
    let inside = |d: f64| {
        let theta = |rho: f64| {
            if rho <= 0.0 {
                return TAU;
            }
            let c = (rho * rho + d * d - big * big) / (2.0 * rho * d);
            2.0 * c.clamp(-1.0, 1.0).acos()
        };
        let f = |s: f64| {
            let (sn, cs) = s.sin_cos();
            4.0 * r * r * r * cs * cs * sn * theta(r * sn) * 0.5
        };
        let simpson = |a: f64, b: f64| {
            let n = 20_000;
            let h = (b - a) / n as f64;
            let inner: f64 = (1..n)
                .map(|k| f(a + k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            (f(a) + f(b) + inner) * h / 3.0
        };
        let kink = ((big - d) / r).asin();
        simpson(0.0, kink) + simpson(kink, PI / 2.0)
    };
    let whole = 4.0 * PI * r * r * r / 3.0;
    let rod_volume = PI * big * big * height;
    for gap in [1e-2, 1e-3, 1e-6] {
        let d = big - gap;
        let want = inside(d);
        for degrees in [0.0, 150.0, 165.0, 180.0, 199.7, 210.0_f64] {
            let a = degrees.to_radians();
            let frame = Frame::new(
                Vec3::new(d, 0.0, -height / 2.0),
                Vec3::Z,
                Vec3::new(a.cos(), a.sin(), 0.0),
            )
            .unwrap();
            let rod = primitive::cylinder(&frame, big, height, "rod").unwrap();
            let at = format!("gap {gap:e}, seam {degrees}°");
            let i = intersection(&ball, &rod).unwrap_or_else(|e| panic!("{at}: ∩ {e}"));
            let o = difference(&ball, &rod).unwrap_or_else(|e| panic!("{at}: ∖ {e}"));
            let u = union(&ball, &rod).unwrap_or_else(|e| panic!("{at}: ∪ {e}"));
            for s in [&i, &o, &u] {
                assert!(check::check(s).is_empty(), "{at}: {:?}", check::check(s));
            }
            let (vi, vo, vu) = (
                measure::volume(&i),
                measure::volume(&o),
                measure::volume(&u),
            );
            assert!((vi - want).abs() < 1e-5, "{at}: ∩ {vi} against {want}");
            assert!((vi + vo - whole).abs() < 1e-5, "{at}: ∩ + ∖ = {}", vi + vo);
            assert!((vu - rod_volume - vo).abs() < 1e-5, "{at}: ∪ {vu}");
        }
    }
}
