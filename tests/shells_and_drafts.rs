//! Shells and drafts made by moving faces: a shell is the solid less its own faces offset inward
//! (or, grown outward, the offset solid less the original), open where a face is left in place,
//! and a draft tilts faces about where they meet a neutral plane. Flat, cylindrical and spherical
//! walls are each measured against closed forms.

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    Error,
    blend::fillet,
    boolean::unify,
    check,
    edit::{self, Wall},
    geom::{Curve, Surface},
    math::{Frame, Vec2, Vec3},
    measure,
    pick::faces_named,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::{extrude, revolve},
    tol,
    topo::{Brep, FaceId, FaceName},
};

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The 20 × 20 × 10 block on the xy plane, centred on the origin.
fn block() -> Brep {
    extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap()
}

/// A cylinder R`r` × `h` standing on the xy plane.
fn can(r: f64, h: f64) -> Brep {
    extrude(&Profile::circle(Vec2::ZERO, 2.0 * r), &up(0.0), h, "can").unwrap()
}

/// The faces `names` stand for: those carrying one, and every face on the surface of one.
fn picked(b: &Brep, names: &[&str]) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for &name in names {
        let found = faces_named(b, name);
        assert!(!found.is_empty(), "no face is named {name}");
        out.extend(found);
    }
    out
}

/// `solid` hollowed to a wall `t` thick, open at the faces named `open`.
fn shell(solid: &Brep, open: &[&str], t: f64, id: &str) -> Brep {
    let open: Vec<FaceId> = picked(solid, open).into_iter().collect();
    unify(&edit::shell(solid, &open, t, Wall::Inward, id).unwrap()).unwrap()
}

/// `solid` with a wall `t` thick grown round it, open at the faces named `open`.
fn shell_outward(solid: &Brep, open: &[&str], t: f64, id: &str) -> Brep {
    let open: Vec<FaceId> = picked(solid, open).into_iter().collect();
    unify(&edit::shell(solid, &open, t, Wall::Outward, id).unwrap()).unwrap()
}

/// `solid` with the faces named `faces` tilted by `angle` about where they meet the xy plane.
fn drafted(solid: &Brep, faces: &[&str], angle: f64) -> Brep {
    let faces: Vec<FaceId> = picked(solid, faces).into_iter().collect();
    unify(&edit::draft(solid, &faces, &up(0.0), angle).unwrap()).unwrap()
}

fn faces_of(b: &Brep, kind: &str) -> usize {
    b.face_ids()
        .filter(|&f| b.face(f).surface.kind() == kind)
        .count()
}

#[test]
fn a_shell_open_at_the_top_leaves_a_cup() {
    // A 20 × 20 × 10 mm block less a 16 × 16 × 8 cavity open at the top: 4000 − 2048.
    let b = shell(&block(), &["block.end"], 2.0, "hollow");
    assert!((measure::volume(&b) - 1952.0).abs() < 1e-9);
    let names = b.name_counts();
    assert_eq!(names.get("hollow.inner"), Some(&5), "{names:?}");
    assert_eq!(names.get("block.end"), Some(&1), "{names:?}");
}

// The 20 × 20 × 10 block open at its top, shelled 10: the walls meet in the planes x = 0 and
// y = 0 and the floor reaches the top, so nothing is hollowed. Shelled 11 the walls pass through
// each other, and a 40 × 40 × 10 block shelled 11 has its floor pass the top: both are refused.
#[test]
fn a_shell_as_thick_as_the_part_is_refused() {
    let top = |b: &Brep| picked(b, &["block.end"]).into_iter().collect::<Vec<_>>();
    let b = block();
    let met = edit::shell(&b, &top(&b), 10.0, Wall::Inward, "hollow").unwrap();
    assert!((measure::volume(&met) - 4000.0).abs() < 1e-9);
    let through = edit::shell(&b, &top(&b), 11.0, Wall::Inward, "hollow");
    assert!(
        matches!(through, Err(Error::InvalidInput(_))),
        "{through:?}"
    );
    let wide = extrude(
        &Profile::rect(Vec2::ZERO, 40.0, 40.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let floor = edit::shell(&wide, &top(&wide), 11.0, Wall::Inward, "hollow");
    assert!(matches!(floor, Err(Error::InvalidInput(_))), "{floor:?}");
}

// A frustum of radius 6 at z = 0 and 3 at z = 4, open at its top, shelled 3.5: its side moved in
// closes onto its apex below the moved base, with no two faces moved through each other, and
// nothing is hollowed. Left is the frustum, πH(R² + Rr + r²)/3 = 84π.
#[test]
fn a_frustum_shelled_past_its_apex_is_left_whole() {
    let f = springrep::primitive::cone(&up(0.0), 6.0, 3.0, 4.0, "frustum").unwrap();
    let open: Vec<FaceId> = picked(&f, &["frustum.top"]).into_iter().collect();
    let out = edit::shell(&f, &open, 3.5, Wall::Inward, "hollow").unwrap();
    assert!((measure::volume(&out) - 84.0 * PI).abs() < 1e-9 * 84.0 * PI);
}

#[test]
fn a_shell_grown_outward_keeps_the_inside() {
    // The 20 × 20 × 10 mm block grown 2 mm out on every side but the open top: 24 · 24 · 12 − 4000.
    let b = shell_outward(&block(), &["block.end"], 2.0, "skin");
    assert!((measure::volume(&b) - (24.0 * 24.0 * 12.0 - 4000.0)).abs() < 1e-9);
    // The inside is the block's own faces, where they were: each keeps its name and is the wall's
    // inside too. The grown outside is new and names nothing; the rim keeps the open top's name.
    let names = b.name_counts();
    assert_eq!(names.get("block.u_min"), Some(&1), "{names:?}");
    assert_eq!(names.get("block.start"), Some(&1), "{names:?}");
    assert_eq!(names.get("skin.inner"), Some(&5), "{names:?}");
    assert_eq!(names.get("block.end"), Some(&1), "{names:?}");
    assert_eq!(b.face_count(), 11);
}

#[test]
fn a_shell_open_at_a_step_keeps_the_wall_beside_the_opening() {
    // An L, (0, 0) to (20, 20) less x < 15, y > 5, 20 tall: 3500. Open at its step y = 5, the
    // face x = 15 stands beside the opening, and its wall runs down to the opening's plane.
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [15.0, 20.0],
        [15.0, 5.0],
        [0.0, 5.0],
    ];
    let pts: Vec<Vec2> = pts.iter().map(|p| Vec2::new(p[0], p[1])).collect();
    let names = ["s0", "s1", "s2", "s3", "step", "s5"];
    let l = extrude(&Profile::polygon(&pts, &names), &up(0.0), 20.0, "l").unwrap();
    // Inward 1: the cavity is (1, 1) to (19, 5) and (16, 5) to (19, 19), 18 tall.
    let b = shell(&l, &["l.step"], 1.0, "in");
    assert!(check::check(&b).is_empty());
    let want = 3500.0 - 18.0 * (18.0 * 4.0 + 3.0 * 14.0);
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
    // Outward 1: (−1, −1) to (21, 5) and (14, 5) to (21, 21), 22 tall, less the L.
    let b = shell_outward(&l, &["l.step"], 1.0, "out");
    assert!(check::check(&b).is_empty());
    let want = 22.0 * (22.0 * 6.0 + 7.0 * 16.0) - 3500.0;
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
}

#[test]
fn a_draft_tapers_the_walls_from_the_neutral_plane() {
    // Two opposite walls of the 20 × 20 × 10 mm block tilted so they come 2 mm in at the top: a
    // trapezoid 20 at the foot and 16 at the top, 10 high, 20 deep.
    let angle = (2.0f64 / 10.0).atan();
    let b = drafted(&block(), &["block.u_min", "block.u_max"], angle);
    let want = 20.0 * 10.0 * 36.0 / 2.0;
    assert!((measure::volume(&b) - want).abs() < 1e-9 * want);
    assert_eq!(b.name_counts().get("block.u_min"), Some(&1));
}

fn face(b: &Brep, name: &str) -> FaceId {
    *faces_named(b, name).first().unwrap()
}

#[test]
fn a_draft_keeps_both_sloping_parting_edges() {
    let yz = Frame::new(Vec3::ZERO, Vec3::X, Vec3::Y).unwrap();
    let points = [(0., 0.), (10., 4.), (10., 10.), (0., 10.)].map(|(y, z)| Vec2::new(y, z));
    let profile = Profile::polygon(&points, &["bottom", "back", "top", "front"]);
    let b = extrude(&profile, &yz, 10.0, "block").unwrap();
    let neutral = Frame::from_axis(Vec3::ZERO, Vec3::new(0.0, -4.0, 10.0)).unwrap();
    let ends = ["block.start", "block.end"].map(|name| (face(&b, name), neutral));
    let angle = 5f64.to_radians();
    let out = edit::draft_faces(&b, &ends, Vec3::Z, angle).unwrap();
    for x in [0.0, 10.0] {
        for p in [Vec3::new(x, 0.0, 0.0), Vec3::new(x, 10.0, 4.0)] {
            assert!(
                out.vertex_ids()
                    .any(|v| out.vertex(v).point.dist(p) < tol::LINEAR)
            );
        }
    }
    // Each end loses a wedge of width (z − 0.4y) cos β tan θ, from z = 0.4y to 10.
    let cos_beta = 10.0 / 116f64.sqrt();
    let theta = (angle.sin() / cos_beta).asin();
    let wedge = 980.0 / 3.0 * cos_beta * theta.tan();
    assert!((measure::volume(&out) - (800.0 - 2.0 * wedge)).abs() < 1e-9);
    for a in [-70f64, 70.0] {
        assert!(matches!(
            edit::draft_faces(&b, &ends[1..], Vec3::Z, a.to_radians()),
            Err(Error::InvalidInput(_))
        ));
    }
}

#[test]
fn a_draft_can_hinge_opposite_walls_at_different_heights() {
    let size = Vec3::new(10.0, 10.0, 10.0);
    let b = springrep::primitive::block(&Frame::WORLD, size, "box").unwrap();
    let (left, right) = (face(&b, "box.u_min"), face(&b, "box.u_max"));
    let angle = 5f64.to_radians();
    let walls = [(left, up(0.0)), (right, up(10.0))];
    let out = edit::draft_faces(&b, &walls, Vec3::Z, angle).unwrap();
    // The wedge lost on the left is gained on the right.
    assert!((measure::volume(&out) - 1000.0).abs() < 1e-9);

    let near = Frame::from_axis(Vec3::X * 10.0, Vec3::new(1.0, 0.0, 1e-9)).unwrap();
    let lean = |plane| edit::draft_faces(&b, &[(right, plane)], Vec3::Z, angle).unwrap();
    let tilted = lean(up(0.0));
    let want = 1000.0 - 500.0 * angle.tan();
    assert!((measure::volume(&tilted) - want).abs() < 1e-9);
    assert!((measure::volume(&lean(near)) - want).abs() < 1e-9);
    let back = edit::draft_faces(&tilted, &[(right, up(0.0))], Vec3::Z, 0.0).unwrap();
    assert!(back.face(right).surface.normal(0.0, 0.0).z.abs() < tol::ANGULAR);

    let frame = Frame::new(Vec3::ZERO, Vec3::new(0.0, 3.0, 4.0), Vec3::X).unwrap();
    let b = springrep::primitive::block(&frame, size, "box").unwrap();
    for n in [Vec3::X, -Vec3::X] {
        let plane = Frame::from_axis(Vec3::ZERO, n).unwrap();
        assert!(matches!(
            edit::draft_faces(&b, &[(face(&b, "box.end"), plane)], Vec3::Z, angle),
            Err(Error::InvalidInput(_))
        ));
    }
}

#[test]
fn a_shared_neutral_gives_the_same_draft_when_the_top_closes() {
    let b = springrep::primitive::block(&Frame::WORLD, Vec3::new(4.0, 6.0, 5.0), "box").unwrap();
    let wall = face(&b, "box.u_min");
    let angle = 1.2;
    let out = edit::draft_faces(&b, &[(wall, Frame::WORLD)], Vec3::Z, angle).unwrap();
    let other = edit::draft(&b, &[wall], &Frame::WORLD, angle).unwrap();
    let points = |b: &Brep| {
        b.vertex_ids()
            .map(|v| b.vertex(v).point.to_array().map(f64::to_bits))
            .collect::<Vec<_>>()
    };
    assert_eq!(points(&out), points(&other));
    let want = 6.0 * 4.0 * (4.0 / angle.tan()) / 2.0;
    assert!((measure::volume(&out) - want).abs() < 1e-9);
}

#[test]
fn a_cylinder_needs_a_neutral_plane_square_to_the_pull() {
    let b = can(4.0, 8.0);
    let side = face(&b, "can.side");
    let angle = 5f64.to_radians();
    let lean = |plane| edit::draft_faces(&b, &[(side, plane)], Vec3::Z, angle);
    let r = 4.0 - 8.0 * angle.tan();
    let want = PI * 8.0 / 3.0 * (16.0 + 4.0 * r + r * r);
    assert!((measure::volume(&lean(up(0.0)).unwrap()) - want).abs() < 1e-9);
    let skew = Frame::from_axis(Vec3::ZERO, Vec3::new(0.5, 0.0, 1.0)).unwrap();
    assert!(matches!(lean(skew), Err(Error::Unsupported(_))));
}

#[test]
fn a_cylinder_shelled_open_at_the_top_is_a_cup_with_a_round_wall() {
    // R10 × 20 hollowed 2 mm, the top open: the cavity is the cylinder R8 from z = 2 to 20, its
    // wall the cylinder's offset 2 mm in, exactly.
    let b = shell(&can(10.0, 20.0), &["can.end"], 2.0, "cup");
    assert!(check::check(&b).is_empty());
    let want = PI * (100.0 * 20.0 - 64.0 * 18.0);
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
    let walls: Vec<f64> = b
        .face_ids()
        .filter_map(|f| match &b.face(f).surface {
            Surface::Cylinder(c) => Some(c.radius),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 2);
    assert!(walls.iter().any(|r| (r - 8.0).abs() < 1e-12), "{walls:?}");
}

#[test]
fn a_cylinder_shelled_outward_grows_its_wall_round_it() {
    // R10 × 20 shelled 2 mm outward, the top open: the outside is R12 from z = −2 to 20 and the
    // inside the original cylinder.
    let b = shell_outward(&can(10.0, 20.0), &["can.end"], 2.0, "cup");
    assert!(check::check(&b).is_empty());
    let want = PI * (144.0 * 22.0 - 100.0 * 20.0);
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
}

#[test]
fn a_dome_shelled_open_at_its_base_is_a_spherical_cap() {
    // An R10 hemisphere standing on its flat, hollowed 1 mm with the flat open: the shell between
    // the spheres R10 and R9, 2π(10³ − 9³)/3.
    let segment = |segment: Segment, name: &str| NamedSegment::new(segment, name);
    let (foot, pole) = (Vec2::new(10.0, 0.0), Vec2::new(0.0, 10.0));
    let quarter = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                segment(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius: 10.0,
                        start: 0.0,
                        sweep: FRAC_PI_2,
                    },
                    "ball_side",
                ),
                segment(
                    Segment::Line {
                        a: pole,
                        b: Vec2::ZERO,
                    },
                    "half_u_min",
                ),
                segment(
                    Segment::Line {
                        a: Vec2::ZERO,
                        b: foot,
                    },
                    "half_v_min",
                ),
            ],
        }],
    };
    let rz = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let dome = revolve(&quarter, &rz, Vec3::ZERO, rz.y, TAU, "dome").unwrap();
    let b = shell(&dome, &["dome.half_v_min"], 1.0, "cap");
    assert!(check::check(&b).is_empty());
    let want = 2.0 * PI * (1000.0 - 729.0) / 3.0;
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
}

#[test]
fn a_rounded_block_shelled_keeps_its_rounds_as_offset_cylinders() {
    // The 20 × 20 × 10 block with its four vertical edges rounded R4, hollowed 1 mm with the top
    // open. Each section is the rounded square, and the cavity's the square 2 smaller with rounds
    // R3: (20² − (4 − π)·4²)·10 − (18² − (4 − π)·3²)·9.
    let rounded = fillet(
        &block(),
        &[
            ("block.u_min", "block.v_min"),
            ("block.v_min", "block.u_max"),
            ("block.u_max", "block.v_max"),
            ("block.v_max", "block.u_min"),
        ],
        4.0,
        "round",
    )
    .unwrap();
    let b = shell(&rounded, &["block.end"], 1.0, "tray");
    assert!(check::check(&b).is_empty());
    let section = |w: f64, r: f64| w * w - (4.0 - PI) * r * r;
    let want = section(20.0, 4.0) * 10.0 - section(18.0, 3.0) * 9.0;
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
}

#[test]
fn a_drafted_cylinder_boss_is_a_frustum() {
    // R10 × 10, its side drafted 5° from the base: a frustum from R10 to R10 − 10·tan 5°.
    let b = drafted(&can(10.0, 10.0), &["can.side"], 5f64.to_radians());
    assert!(check::check(&b).is_empty());
    let r = 10.0 - 10.0 * 5f64.to_radians().tan();
    let want = PI * 10.0 / 3.0 * (100.0 + 10.0 * r + r * r);
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
    assert_eq!(faces_of(&b, "cone"), 1);
}

#[test]
fn a_cylinder_parted_at_its_middle_is_drafted_both_ways() {
    // R10 × 20 parted at z = 10, each half drafted 3° away from the parting line: two frustums from
    // R10 at z = 10 to R10 − 10·tan 3° at either end, with a crease between them.
    let post = can(10.0, 20.0);
    let side: Vec<FaceId> = faces_named(&post, "can.side").into_iter().collect();
    let angle = 3f64.to_radians();
    let b = edit::draft_parted(&post, &side, &up(10.0), angle).unwrap();
    assert!(check::check(&b).is_empty());
    let r = 10.0 - 10.0 * angle.tan();
    let want = 2.0 * PI * 10.0 / 3.0 * (100.0 + 10.0 * r + r * r);
    let area = 2.0 * PI * r * r + 2.0 * PI * (10.0 + r) * 10.0 / angle.cos();
    assert!((measure::volume(&b) - want).abs() < 1e-9 * want);
    assert!((measure::area(&b) - area).abs() < 1e-9 * area);
    assert_eq!(faces_of(&b, "cone"), 2);
    // both halves keep the side's name
    assert_eq!(faces_named(&b, "can.side").len(), 2);
    // Parted below the part, the whole side is drafted with the pull along the normal, narrowing
    // from R10 at z = −5.
    let b = edit::draft_parted(&post, &side, &up(-5.0), angle).unwrap();
    let r = 10.0 - 5.0 * angle.tan();
    let top = 10.0 - 25.0 * angle.tan();
    let want = PI * 20.0 / 3.0 * (r * r + r * top + top * top);
    assert!((measure::volume(&b) - want).abs() < 1e-9 * want);
}

#[test]
fn a_drafted_bore_widens_along_the_pull() {
    // The 20 × 20 × 10 block with a Ø8 through hole, the hole's wall drafted 3° from the base: the
    // hole is a frustum from R4 at z = 0 to R4 + 10·tan 3° at the top.
    let bore = Profile::named_circle(Vec2::ZERO, 8.0, "bore_side").loops;
    let drilled = Profile::rect(Vec2::ZERO, 20.0, 20.0).with_holes(bore);
    let drilled = extrude(&drilled, &up(0.0), 10.0, "block").unwrap();
    let b = drafted(&drilled, &["block.bore_side"], 3f64.to_radians());
    assert!(check::check(&b).is_empty());
    let r = 4.0 + 10.0 * 3f64.to_radians().tan();
    let want = 4000.0 - PI * 10.0 / 3.0 * (16.0 + 4.0 * r + r * r);
    assert!(
        (measure::volume(&b) - want).abs() < 1e-9 * want,
        "{}",
        measure::volume(&b)
    );
}

fn shell_at_a_torus_cylinder_join(side: Wall, wall: f64) {
    let (width, height, corner, rim) = (20.0, 10.0, 3.0, 2.0);
    let b = extrude(
        &Profile::rect(Vec2::ZERO, width, width),
        &Frame::WORLD,
        height,
        "block",
    )
    .unwrap();
    let edge = measure::edge_at(&b, Vec3::new(width / 2.0, width / 2.0, height / 2.0))
        .unwrap()
        .0;
    let b = springrep::blend::fillet_edges(&b, &[edge], corner, "corner").unwrap();
    let top = *picked(&b, &["block.end"]).first().unwrap();
    let edges: Vec<_> = b
        .lp(b.face(top).loops[0])
        .coedges
        .iter()
        .map(|&c| b.coedge(c).edge)
        .collect();
    let b = springrep::blend::fillet_edges(&b, &edges, rim, "rim").unwrap();

    // At inward distance d the horizontal section is a square of side width − 2d with
    // one corner of radius corner − d. Along the rim d grows by r − √(r² − z²),
    // for z in [0, r]. Its first two moments are r²(1 − π/4) and r³(5/3 − π/2).
    let cut = 1.0 - PI / 4.0;
    let volume = |d: f64| {
        let (w, c, r) = (width - 2.0 * d, corner - d, rim - d);
        let area = w * w - cut * c * c;
        let area_slope = -4.0 * w + 2.0 * cut * c;
        area * (height - d)
            + area_slope * r * r * cut
            + (4.0 - cut) * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
    };
    let volume_tolerance = tol::LINEAR * (2.0 * width * width + 4.0 * width * height);
    let original_volume = volume(0.0);
    assert!((measure::volume(&b) - original_volume).abs() <= volume_tolerance);

    let open: Vec<_> = picked(&b, &["block.start"]).into_iter().collect();
    let shell = edit::shell(&b, &open, wall, side, "wall").unwrap();
    let issues = check::check(&shell);
    assert!(issues.is_empty(), "{issues:?}");
    let (expected_volume, join_radius) = match side {
        Wall::Inward => (original_volume - volume(wall), rim - wall),
        Wall::Outward => (volume(-wall) - original_volume, rim + wall),
    };
    let actual_volume = measure::volume(&shell);
    assert!(
        (actual_volume - expected_volume).abs() <= volume_tolerance,
        "{actual_volume} vs {expected_volume}"
    );

    let inner = FaceName::new("wall", FaceName::INNER);
    let mut joins = 0;
    for edge in shell.edge_ids() {
        let [a, b] = shell.edge_uses(edge) else {
            continue;
        };
        let faces = [a, b].map(|&c| shell.face(shell.coedge_face(c)));
        if faces.iter().all(|f| f.names.contains(&inner) == matches!(side, Wall::Inward))
            && faces.iter().any(|f| matches!(f.surface, Surface::Torus(_)))
            && faces.iter().any(|f| {
                matches!(&f.surface, Surface::Cylinder(c) if c.frame.z.dot(Vec3::Z).abs() <= tol::ANGULAR)
            })
        {
            joins += 1;
            let Some(Curve::Circle(circle)) = &shell.edge(edge).curve else {
                panic!("offset torus and cylinder share a noncircular edge {edge:?}");
            };
            assert!((circle.radius - join_radius).abs() <= tol::LINEAR);
        }
    }
    assert!(joins > 0);
}

#[test]
fn an_inward_shell_keeps_the_circular_join_of_a_torus_and_cylinder() {
    shell_at_a_torus_cylinder_join(Wall::Inward, 1.5);
}

#[test]
fn an_outward_shell_keeps_the_circular_join_of_a_torus_and_cylinder() {
    shell_at_a_torus_cylinder_join(Wall::Outward, 0.25);
}

/// The 20 × 20 × 10 block with every upright edge rounded R4 and the rim of its top rounded R2: the
/// top meets the walls through rounds only.
fn rounded_top() -> Brep {
    let pairs = [
        ("block.u_min", "block.v_min"),
        ("block.v_min", "block.u_max"),
        ("block.u_max", "block.v_max"),
        ("block.v_max", "block.u_min"),
    ];
    let b = fillet(&block(), &pairs, 4.0, "round").unwrap();
    let top = *picked(&b, &["block.end"]).first().unwrap();
    let rim = b.coedge(b.lp(b.face(top).loops[0]).coedges[0]).edge;
    springrep::blend::fillet_edges(&b, &[rim], 2.0, "rim").unwrap()
}

/// The volume of [`rounded_top`] with every face moved `d` in: at height z in the rim the section
/// is inset by r − √(r² − z²), whose first two moments over the rim are r²(1 − π/4) and r³(5/3 −
/// π/2).
fn rounded_top_volume(d: f64) -> f64 {
    let (w, c, r) = (20.0 - 2.0 * d, 4.0 - d, 2.0 - d);
    let cut = 1.0 - PI / 4.0;
    let area = w * w - 4.0 * cut * c * c;
    let around = 4.0 * (w - 2.0 * c) + TAU * c;
    area * (10.0 - 2.0 * d) - around * r * r * cut + PI * r.powi(3) * (5.0 / 3.0 - PI / 2.0)
}

/// The top of [`rounded_top`], the same however far its faces are moved: the rounds' centres stay.
fn rounded_top_area() -> f64 {
    16.0 * 16.0 - (4.0 - PI) * 2.0 * 2.0
}

#[test]
fn a_shell_opens_at_a_face_its_walls_run_into_through_rounds() {
    // The top is tangent to the rim's round. The wall ends there along its normal, so the opening
    // is the whole top: the cavity is the block with every face moved in, and the top's own outline
    // run up to it.
    let b = rounded_top();
    assert!((measure::volume(&b) - rounded_top_volume(0.0)).abs() < 1e-6);
    let open: Vec<_> = picked(&b, &["block.end"]).into_iter().collect();
    let t = 0.5;
    let inward = edit::shell(&b, &open, t, Wall::Inward, "wall").unwrap();
    let want = rounded_top_volume(0.0) - rounded_top_volume(t) - rounded_top_area() * t;
    assert!(check::check(&inward).is_empty());
    assert!(
        (measure::volume(&inward) - want).abs() < 1e-5,
        "{} vs {want}",
        measure::volume(&inward)
    );
}

#[test]
fn a_shell_opens_at_a_curved_face_its_walls_run_into_through_rounds() {
    // A bar 16 wide and 20 long, its top the cylinder of radius 12 about the middle of its base,
    // run into the sides through rounds of radius 2 about (±6, 8). The opening is cut out to the
    // top itself, cylinder on cylinder.
    let (r, round, length, t) = (12.0, 2.0, 20.0, 0.5);
    let lean = f64::atan2(6.0, 8.0);
    let turn = FRAC_PI_2 - lean;
    let line = |a: (f64, f64), b: (f64, f64), n: &str| {
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(a.0, a.1),
                b: Vec2::new(b.0, b.1),
            },
            n,
        )
    };
    let arc = |c: (f64, f64), radius: f64, start: f64, sweep: f64, n: &str| {
        NamedSegment::new(
            Segment::Arc {
                center: Vec2::new(c.0, c.1),
                radius,
                start,
                sweep,
            },
            n,
        )
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line((-8.0, 0.0), (8.0, 0.0), "base"),
                line((8.0, 0.0), (8.0, 8.0), "right"),
                arc((6.0, 8.0), round, 0.0, turn, "right_round"),
                arc((0.0, 0.0), r, turn, 2.0 * lean, "top"),
                arc((-6.0, 8.0), round, FRAC_PI_2 + lean, turn, "left_round"),
                line((-8.0, 8.0), (-8.0, 0.0), "left"),
            ],
        }],
    };
    let b = extrude(&outline, &up(0.0), length, "bar").unwrap();
    // The section moved d in: the top's sector, the two rounds' sectors, the trapezoids under
    // them, less the strip the base moves over.
    let section = |d: f64| {
        lean * (r - d).powi(2) + turn * (round - d).powi(2) + 2.0 * (40.0 - 8.0 * d)
            - 2.0 * d * (8.0 - d)
    };
    assert!((measure::volume(&b) - section(0.0) * length).abs() < 1e-6);
    let open: Vec<_> = picked(&b, &["bar.top"]).into_iter().collect();
    // Outward the section moves t out over a bar 2t longer, and the mouth runs from r out to r + t.
    let inner = FaceName::new("wall", FaceName::INNER);
    for wall in [Wall::Inward, Wall::Outward] {
        let shell = edit::shell(&b, &open, t, wall, "wall").unwrap();
        assert!(check::check(&shell).is_empty(), "{wall:?}");
        let want = match wall {
            Wall::Inward => {
                let mouth = lean * (r * r - (r - t).powi(2));
                section(0.0) * length - (section(t) + mouth) * (length - 2.0 * t)
            }
            Wall::Outward => {
                let mouth = lean * ((r + t).powi(2) - r * r);
                (section(-t) - mouth) * (length + 2.0 * t) - section(0.0) * length
            }
        };
        assert!(
            (measure::volume(&shell) - want).abs() < 1e-5,
            "{wall:?}: {} vs {want}",
            measure::volume(&shell)
        );
        // The ends meet the top square, so the wall there ends in a rim on the top's own surface,
        // one at each end, which keeps the top's name and is no part of the cavity.
        let rim = faces_named(&shell, "bar.top");
        assert_eq!(rim.len(), 2, "{wall:?}");
        assert!(
            rim.iter().all(|&f| !shell.face(f).names.contains(&inner)),
            "{wall:?}"
        );
    }
}

#[test]
fn a_shell_either_way_opens_at_the_flat_top_of_a_box_rounded_all_round() {
    // A 30 × 20 × 10 box with every edge rounded R2: a 26 × 16 × 6 core grown by a ball of radius
    // 2. Moved by a distance, it is the same core grown by the radius moved, whose volume is the
    // core, six slabs, twelve quarter cylinders and eight eighths of a ball. The top stays 26 × 16
    // however far it moves, and the opening takes that much of the wall's thickness out.
    let (a, b, c) = (26.0, 16.0, 6.0);
    let grown = |r: f64| {
        a * b * c
            + 2.0 * r * (a * b + b * c + c * a)
            + PI * r * r * (a + b + c)
            + 4.0 * PI * r.powi(3) / 3.0
    };
    let size = Vec3::new(30.0, 20.0, 10.0);
    let part = springrep::primitive::block(&Frame::WORLD, size, "box").unwrap();
    let edges: Vec<_> = part.edge_ids().collect();
    let part = springrep::blend::fillet_edges(&part, &edges, 2.0, "round").unwrap();
    let open: Vec<_> = picked(&part, &["box.end"]).into_iter().collect();
    let t = 0.6;
    for (wall, inside, outside) in [(Wall::Inward, 2.0 - t, 2.0), (Wall::Outward, 2.0, 2.0 + t)] {
        let shell = edit::shell(&part, &open, t, wall, "wall").unwrap();
        assert!(check::check(&shell).is_empty(), "{wall:?}");
        let want = grown(outside) - grown(inside) - a * b * t;
        assert!(
            (measure::volume(&shell) - want).abs() < 1e-6,
            "{wall:?}: {} vs {want}",
            measure::volume(&shell)
        );
    }
    // Outward, the part's faces but the top are the wall's inside, each keeping its names beside
    // `inner`. Moved out, they are its outside and name nothing, and the four strips the opening is
    // cut through are `inner` alone.
    let shell = edit::shell(&part, &open, t, Wall::Outward, "wall").unwrap();
    let inner = FaceName::new("wall", FaceName::INNER);
    let mut want: Vec<BTreeSet<FaceName>> = part
        .face_ids()
        .filter(|f| !open.contains(f))
        .map(|f| {
            let mut names = part.face(f).names.clone();
            names.insert(inner.clone());
            names
        })
        .collect();
    want.extend(std::iter::repeat_n(BTreeSet::from([inner]), 4));
    want.extend(std::iter::repeat_n(BTreeSet::new(), 25));
    let mut got: Vec<_> = shell
        .face_ids()
        .map(|f| shell.face(f).names.clone())
        .collect();
    got.sort();
    want.sort();
    assert_eq!(got, want);
}

#[test]
fn a_shell_open_where_a_leaning_wall_meets_the_opening_sharp_is_not_cut_square() {
    // A bar whose right side runs into the top through a round, and whose left side leans in to
    // meet the top at a sharp edge. A wall cut straight out from the moved top would not follow the
    // leaning side to the opening.
    let line = |a: (f64, f64), b: (f64, f64), n: &str| {
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(a.0, a.1),
                b: Vec2::new(b.0, b.1),
            },
            n,
        )
    };
    let round = Segment::Arc {
        center: Vec2::new(6.0, 8.0),
        radius: 2.0,
        start: 0.0,
        sweep: FRAC_PI_2,
    };
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                line((-8.0, 0.0), (8.0, 0.0), "base"),
                line((8.0, 0.0), (8.0, 8.0), "right"),
                NamedSegment::new(round, "round"),
                line((6.0, 10.0), (-5.0, 10.0), "top"),
                line((-5.0, 10.0), (-8.0, 0.0), "left"),
            ],
        }],
    };
    let b = extrude(&outline, &up(0.0), 20.0, "bar").unwrap();
    let open: Vec<_> = picked(&b, &["bar.top"]).into_iter().collect();
    for wall in [Wall::Inward, Wall::Outward] {
        let shell = edit::shell(&b, &open, 0.5, wall, "wall");
        assert!(
            matches!(shell, Err(springrep::Error::Unsupported(_))),
            "{wall:?}"
        );
    }
}

#[test]
fn a_shell_moves_a_hole_through_a_sloping_face() {
    // A block whose top slopes from z = 10 at x = −10 to z = 6 at x = 10, with an upright Ø4 hole.
    // The hole's seam, on its +y side, ends on the slope, where only the slope and the hole itself
    // meet.
    let side = Profile {
        loops: vec![ProfileLoop {
            segments: [[-10.0, 0.0], [10.0, 0.0], [10.0, 6.0], [-10.0, 10.0]]
                .iter()
                .zip([[10.0, 0.0], [10.0, 6.0], [-10.0, 10.0], [-10.0, 0.0]])
                .zip(["base", "low", "slope", "high"])
                .map(|((&a, b), n)| {
                    NamedSegment::new(
                        Segment::Line {
                            a: Vec2::new(a[0], a[1]),
                            b: Vec2::new(b[0], b[1]),
                        },
                        n,
                    )
                })
                .collect(),
        }],
    };
    let upright = Frame::new(Vec3::new(0.0, 10.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let wedge = extrude(&side, &upright, 20.0, "wedge").unwrap();
    let turned = Frame::new(Vec3::new(1.0, 2.0, -1.0), Vec3::Z, Vec3::Y).unwrap();
    let hole = extrude(&Profile::circle(Vec2::ZERO, 4.0), &turned, 20.0, "hole").unwrap();
    let b = springrep::boolean::difference(&wedge, &hole).unwrap();
    let open: Vec<_> = picked(&b, &["wedge.base"]).into_iter().collect();
    let t = 1.0;
    let shell = edit::shell(&b, &open, t, Wall::Inward, "wall").unwrap();
    assert!(check::check(&shell).is_empty());
    // A slope moved t in drops by t·√(1 + 0.2²), and is as high over the middle as on average.
    let top = |x: f64| 8.0 - 0.2 * x;
    let drop = t * 1.04f64.sqrt();
    let solid = 400.0 * top(0.0) - PI * 4.0 * top(1.0);
    let cavity = 18.0 * 18.0 * (top(0.0) - drop) - PI * 9.0 * (top(1.0) - drop);
    assert!(
        (measure::volume(&shell) - (solid - cavity)).abs() < 1e-6,
        "{} vs {}",
        measure::volume(&shell),
        solid - cavity
    );
}

#[test]
fn a_shell_moves_a_round_that_ends_at_a_slanting_wall() {
    // A disc R10 × 8 cut flat 4 short of its axis, its curved top edge rounded R2, open at the
    // base. The round ends where the flat wall crosses it at a slant, and is tangent to the top and
    // to the curved wall.
    let (r, y) = (10.0, 4.0);
    let x = f64::sqrt(r * r - y * y);
    let from = f64::atan2(-y, x);
    let outline = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(
                    Segment::Line {
                        a: Vec2::new(-x, -y),
                        b: Vec2::new(x, -y),
                    },
                    "flat",
                ),
                NamedSegment::new(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius: r,
                        start: from,
                        sweep: PI - 2.0 * from,
                    },
                    "side",
                ),
            ],
        }],
    };
    let disc = extrude(&outline, &up(0.0), 8.0, "disc").unwrap();
    let b = fillet(&disc, &[("disc.side", "disc.end")], 2.0, "round").unwrap();
    // The section of radius q cut flat `flat` from the axis, and the volume of the part with its
    // curved wall, flat wall, top and round all moved d in, by Simpson's rule over the angle up the
    // round.
    let section =
        |q: f64, flat: f64| q * q * (PI - (flat / q).acos()) + flat * (q * q - flat * flat).sqrt();
    let volume = |d: f64| {
        let (r, flat, h, round) = (r - d, y - d, 8.0 - d, 2.0 - d);
        let n = 2000;
        let step = FRAC_PI_2 / n as f64;
        let rim: f64 = (0..=n)
            .map(|k| {
                let a = k as f64 * step;
                let w = if k == 0 || k == n {
                    1.0
                } else if k % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * section(r - round + round * a.cos(), flat) * round * a.cos()
            })
            .sum::<f64>()
            * step
            / 3.0;
        section(r, flat) * (h - round) + rim
    };
    assert!(
        (measure::volume(&b) - volume(0.0)).abs() < 1e-5,
        "{} vs {}",
        measure::volume(&b),
        volume(0.0)
    );
    let open: Vec<_> = picked(&b, &["disc.start"]).into_iter().collect();
    let shell = edit::shell(&b, &open, 1.0, Wall::Inward, "wall").unwrap();
    assert!(check::check(&shell).is_empty());
    let want = volume(0.0) - volume(1.0);
    assert!(
        (measure::volume(&shell) - want).abs() < 1e-5,
        "{} vs {want}",
        measure::volume(&shell)
    );
}
