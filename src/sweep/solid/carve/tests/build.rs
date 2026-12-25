//! Solids built from a carve: the topology closed by following curves from its labels, the
//! geometry from the exact sheets.

use super::super::{
    build::{Lean, Refusal, Report, moved, sweep_between},
    sized, slid,
};
use super::{cube, extent, slotted_rod, tumble};
use crate::{
    check,
    ctx::Ctx,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    sweep::{
        Motion,
        solid::{
            moving::ruled,
            trim::{
                Body, Reach,
                tests::{cubic_knots, deepest_outside},
            },
        },
    },
    threads, tol,
    topo::Brep,
};
use std::f64::consts::{PI, TAU};
use std::sync::atomic::{AtomicUsize, Ordering};

pub(super) fn run(body: &Brep, motion: &Motion, resolution: f64) -> (crate::Result<Brep>, Report) {
    run_between(body, motion, (resolution, resolution))
}

/// Holds that the kernel's own check finds nothing wrong with the solid.
fn sound(b: &Brep) {
    let wrong = check::check(b);
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// Holds the solid's volume to `want`, to a millionth of it.
fn has_volume(b: &Brep, want: f64) {
    volume_within(b, want, 1e-6 * want);
}

/// Holds the solid's volume to `want`, to no more than `off` either way.
fn volume_within(b: &Brep, want: f64, off: f64) {
    let v = measure::volume(b);
    assert!((v - want).abs() <= off, "{v} against {want}");
}

/// What `rep` says, in two lines.
fn told(rep: &Report) -> String {
    let [carve, parted, curves, fits, assembly] = rep.seconds;
    let found = format!(
        "cells {:?} side {:.5}: {} faces, {} curves, {} corners, least ends {}, corners apart {:.1e}",
        rep.cells,
        rep.side,
        rep.faces.len(),
        rep.curves.len(),
        rep.corners.count,
        rep.corners.least_ends,
        rep.corners.apart
    );
    let read = format!(
        "tried {} open {}; {} reaches; labels inside {} astray {}",
        rep.search.tried, rep.search.open, rep.search.reaches, rep.labels.inside, rep.labels.astray
    );
    format!(
        "{found}; {read}; seconds carve {carve:.1} parted {parted:.1} curves {curves:.1} fits {fits:.1} assembly {assembly:.1}\nwitness {:?} in {:.1} s",
        rep.witness, rep.witnessed
    )
}

fn run_between(body: &Brep, motion: &Motion, sizes: (f64, f64)) -> (crate::Result<Brep>, Report) {
    let mut rep = Report::default();
    let got = sweep_between(body, motion, sizes, "sw", &mut rep);
    eprintln!("{}", told(&rep));
    if std::env::var("CARVE_LIST").is_ok() {
        for f in &rep.faces {
            eprintln!("  face {f}");
        }
        for c in &rep.curves {
            eprintln!("  curve {c}");
        }
    }
    if let Err(e) = &got {
        eprintln!("{e}");
    }
    (got, rep)
}

/// The solid carved at a share `1/div` of the root cube's side: valid, its faces and curves close,
/// and its volume in the bracket the carve proves alone.
fn built(body: &Brep, motion: &Motion, div: f64) -> (Brep, Report) {
    let size = super::Carve::new(body, motion).unwrap().size;
    let (got, rep) = run(body, motion, size / div);
    let b = got.unwrap();
    sound(&b);
    assert!(
        rep.corners.least_ends >= 3,
        "a corner with {} curve ends",
        rep.corners.least_ends
    );
    assert!(
        rep.corners.apart <= tol::LINEAR,
        "a corner {:e} off a sheet",
        rep.corners.apart
    );
    assert_eq!((rep.search.open, rep.labels.astray), (0, 0));
    // Euler and Poincaré's count for one closed sheet of genus 0, each ring past a face's first
    // taken off.
    let euler = rep.corners.count as i64 - rep.curves.len() as i64 + rep.faces.len() as i64
        - rep.holes as i64;
    assert_eq!(euler, 2);
    let v = measure::volume(&b);
    eprintln!(
        "volume {v:.10} of {:.6} to {:.6}",
        rep.removed,
        rep.removed + rep.wall
    );
    assert!(rep.removed <= v && v <= rep.removed + rep.wall);
    (b, rep)
}

/// The faces' and curves' names, sorted: what the solid is made of, whatever order it was found in.
fn made_of(rep: &Report) -> (Vec<String>, Vec<String>) {
    let sorted = |v: &[String]| {
        let mut v = v.to_vec();
        v.sort();
        v
    };
    (sorted(&rep.faces), sorted(&rep.curves))
}

/// How deep in the solid `swept` the point of `placed` lies that is held least.
fn shallowest(swept: &Brep, placed: &Brep) -> f64 {
    let solid = Body::of(swept).unwrap();
    (points_on(placed).iter())
        .map(|&p| solid.nearest_within(p, tol::RESOLVED).0)
        .fold(f64::INFINITY, f64::min)
}

/// The solid holds the points of the body placed at each of `taus`.
pub(super) fn holds_the_points(swept: &Brep, body: &Brep, motion: &Motion, taus: &[f64]) {
    for &tau in taus {
        let mut placed = body.clone();
        placed.transform(&motion.rate(tau).0);
        let worst = shallowest(swept, &placed);
        assert!(worst >= -tol::LINEAR, "{worst:e} at {tau}");
    }
}

/// The common part with the body placed at each of `taus` is the whole body; where the boolean
/// refuses it, the body's own points stand in, each held by the solid.
pub(super) fn holds_the_body(swept: &Brep, body: &Brep, motion: &Motion, taus: &[f64]) {
    let held = measure::volume(body);
    for &tau in taus {
        let mut placed = body.clone();
        placed.transform(&motion.rate(tau).0);
        let common = match crate::boolean::intersection(swept, &placed) {
            Ok(common) => measure::volume(&common),
            Err(e) => {
                let worst = shallowest(swept, &placed);
                eprintln!("no common part at {tau} ({e}): its points lie {worst:.1e} deep or more");
                assert!(worst >= -tol::LINEAR, "{worst:e} at {tau}");
                continue;
            }
        };
        eprintln!("common at {tau}: {:.2e}", common / held - 1.0);
        assert!(
            (common - held).abs() <= 1e-6 * held,
            "{common} of {held} at {tau}"
        );
    }
}

/// The volume the trimmed sweep of the same cube and motion has (`sweep_trimmed`, which the sheets
/// tests compare with too).
const TUMBLED_CUBE: f64 = 11.0993193907;

#[test]
fn a_carved_tumbling_cube_is_the_trimmed_sweep_at_either_resolution() {
    let (body, motion) = (cube(), tumble(75.0));
    let (a, coarse) = built(&body, &motion, 32.0);
    let (_, fine) = built(&body, &motion, 64.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    let v = measure::volume(&a);
    assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
}

#[test]
#[ignore = "about 35 s on one core: the cube carved at 1/128 and 1/256"]
fn a_finely_carved_tumbling_cube_is_the_trimmed_sweep() {
    let (body, motion) = (cube(), tumble(75.0));
    let (a, coarse) = built(&body, &motion, 128.0);
    let (b, fine) = built(&body, &motion, 256.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    for v in [&a, &b].map(measure::volume) {
        assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
    }
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
}

/// Points on the faces and edges of `b`: its mesh's corners, each moved to the nearest of them. A
/// corner within a face may lie past the face's edge by the mesh's own deflection, where the
/// edge's chords cut across it.
fn points_on(b: &Brep) -> Vec<Point3> {
    let solid = Body::of(b).unwrap();
    let mesh = crate::mesh::seed_mesh(b).unwrap();
    let near = |&p: &Point3| solid.nearest_within(p, tol::RESOLVED).1.map_or(p, |x| x.0);
    mesh.mesh.positions.iter().map(near).collect()
}

/// Every point meshed on `swept`'s faces is touched by the moving body and held by it at no
/// instant, to `tol::LINEAR`: found from the body and the motion alone.
pub(super) fn bounds_the_reach(swept: &Brep, body: &Brep, motion: &Motion) {
    let pts = points_on(swept);
    // Searched until the most the depth could be stands within the tolerance of the most read:
    // near a swallowtail the depth stays that near its top for long, and that takes many reads.

    let next = AtomicUsize::new(0);
    let look = || {
        let carve = super::Carve::new(body, motion).unwrap();
        let reach = Reach::new(body, motion, (0.0, 1.0)).unwrap();
        let mut read = Vec::new();
        while let Some(&p) = pts.get(next.fetch_add(1, Ordering::Relaxed)) {
            let never = (f64::NEG_INFINITY, f64::INFINITY);
            let settle = Some(tol::LINEAR);
            let found = deepest_outside(&reach, p, &[], carve.speed(p), never, settle, 1 << 24);
            assert!(found.upper - found.best <= tol::LINEAR);
            read.push(found.best);
        }
        read
    };
    let (low, high) = extent(threads::spread(usize::MAX, look).into_iter().flatten());
    eprintln!(
        "{} points of the solid's faces, their reach from {low:.1e} to {high:.1e}",
        pts.len()
    );
    assert!(
        low >= -tol::LINEAR && high <= tol::LINEAR,
        "{low:e} to {high:e}"
    );
}

#[test]
#[ignore = "about 75 s on one core: the rod carved at 1/32 and 1/64, its reach at the solid's points"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_and_is_bounded_by_its_reach() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, coarse) = built(&body, &motion, 32.0);
    let (_, fine) = built(&body, &motion, 64.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    // Halfway the boolean is refused (see the test below).
    holds_the_body(&a, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "fails: the boolean of the swept rod with the rod placed at 0.45 to 0.51 is refused for \
            the reason the next test shows; about 25 s"]
fn a_carved_tumbling_slotted_rod_holds_the_rod_halfway() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    let mut placed = body.clone();
    placed.transform(&motion.rate(0.5).0);
    crate::boolean::intersection(&a, &placed).unwrap();
}

/// The surface the rod's end circle sweeps, over the box of the face of the solid the boolean is
/// refused on, against the rod's own side where it stands halfway. The circle itself is one branch
/// of their meeting; near parameters (0.5, 0.32) the march leaves it for another, and the curve's
/// fit finds no point between the two. That place lies outside the face, which is regular but at
/// two of its corners, where the circle crosses its own sweep.
#[test]
#[ignore = "fails: an intersection point of the two surfaces does not converge; under a second"]
fn an_end_circles_sweep_meets_the_rods_side_halfway() {
    use crate::geom::{Circle, Curve, Cylinder, Surface};
    use crate::math::{Aabb, Frame, Vec2, Vec3};
    let axis = Frame::from_axis(Point3::new(2.4, 0.0, 2.0), Vec3::X).unwrap();
    let motion = tumble(40.0);
    let circle = Curve::Circle(Circle {
        frame: axis,
        radius: 0.6,
    });
    let map = |q: Vec2| motion.rate(q.x).0.point(circle.eval(q.y));
    let (lo, hi) = (Vec2::new(0.0, 0.307), Vec2::new(0.634, 3.489));
    let swept =
        crate::sweep::solid::moving::fit::surface(&map, lo, hi, 1.4, &|_, _| true, &[], &[])
            .unwrap();
    let side = Surface::Cylinder(Cylinder {
        frame: axis,
        radius: 0.6,
    });
    let mut bb = Aabb::EMPTY;
    bb.add(Point3::new(2.4, -0.6, 1.4));
    bb.add(Point3::new(3.6, 0.6, 2.6));
    // The circle is common to the two: any of its points starts the march.
    let mut seeds = || {
        (1..32)
            .map(|k| map(Vec2::new(0.5, 0.1 * f64::from(k))))
            .collect()
    };
    crate::boolean::ssi::intersect(&swept, &side, &bb, &mut seeds).unwrap();
}

// An L and a stepped block have edges the body is not convex along. The trimmed sweep makes the L's
// solid without a carve; the stepped block's, which it refuses, is held against the body's reach.
#[test]
fn a_carved_tumbling_l_has_the_trimmed_sweeps_volume() {
    let (body, motion) = (super::ell(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    let b = crate::sweep::solid::moving::sweep_trimmed(&body, &motion, "sw").unwrap();
    has_volume(&a, measure::volume(&b));
}

#[test]
fn a_carved_tumbling_stepped_block_holds_the_block_and_is_bounded_by_its_reach() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    let (a, _) = built(&body, &motion, 32.0);
    holds_the_body(&a, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    bounds_the_reach(&a, &body, &motion);
}

/// The cube with a dome on its top, less than half a ball, whose poles and seam lie in the cube.
fn domed_block() -> Brep {
    let frame = Frame {
        origin: Point3::new(3.0, -0.1, 2.5),
        x: -Vec3::Z,
        y: -Vec3::X,
        z: Vec3::Y,
    };
    let ball = crate::primitive::sphere(&frame, 0.4, "ball").unwrap();
    crate::boolean::union(&cube(), &ball).unwrap()
}

/// The cube with a shallow dimple in the face the tumble leaves behind, its poles and seam outside.
fn dimpled_block() -> Brep {
    let frame = Frame {
        origin: Point3::new(3.0, -1.02, 2.0),
        x: (-Vec3::Y - Vec3::Z).unit_or_zero(),
        y: -Vec3::X,
        z: (Vec3::Y - Vec3::Z).unit_or_zero(),
    };
    let ball = crate::primitive::sphere(&frame, 0.5, "ball").unwrap();
    crate::boolean::difference(&cube(), &ball).unwrap()
}

/// The cube with a cone cut short on its top.
fn coned_block() -> Brep {
    let frame = Frame::WORLD.translated(Vec3::new(3.0, -0.05, 2.5));
    let cone = crate::primitive::cone(&frame, 0.45, 0.25, 0.4, "cone").unwrap();
    crate::boolean::union(&cube(), &cone).unwrap()
}

/// A quarter of the upper half of a ring, cut square at both ends and below.
fn ring_quarter() -> Brep {
    let at = Vec3::new(2.4, -0.6, 1.4);
    let ring = crate::primitive::torus(&Frame::WORLD.translated(at), 0.8, 0.35, "ring").unwrap();
    crate::boolean::intersection(&cube(), &ring).unwrap()
}

/// A cylinder with half a ball on each end, its axis leaning so that the tumble carries it along
/// the axis at every instant: the balls' grazing circles stay off their poles, which lie on it.
fn capsule_body() -> Brep {
    use crate::math::{Frame, Vec2, Vec3};
    use crate::profile::{NamedSegment, Profile, Segment};
    let (r, half) = (0.4, 0.35);
    let quarter = std::f64::consts::FRAC_PI_2;
    let axis = Vec3::new(1.0, 1.0, 0.0).unit_or_zero();
    let frame = Frame {
        origin: Point3::new(3.0, 0.0, 2.0),
        x: Vec3::Z,
        y: axis,
        z: Vec3::Z.cross(axis),
    };
    let line = |a: Vec2, b: Vec2, name: &str| NamedSegment::new(Segment::Line { a, b }, name);
    let sides = vec![
        NamedSegment::arc(Vec2::new(0.0, -half), r, -quarter, quarter, "low"),
        line(Vec2::new(r, -half), Vec2::new(r, half), "side"),
        NamedSegment::arc(Vec2::new(0.0, half), r, 0.0, quarter, "high"),
        line(Vec2::new(0.0, half + r), Vec2::new(0.0, -half - r), "axis"),
    ];
    let whole = std::f64::consts::TAU;
    let origin = frame.origin;
    crate::sweep::revolve(
        &Profile::outline(sides),
        &frame,
        origin,
        axis,
        whole,
        "pill",
    )
    .unwrap()
}

/// The cube with the edge between two of its sides rounded.
fn rounded_block(a: &str, b: &str) -> Brep {
    crate::blend::fillet(&cube(), &[(a, b)], 0.4, "round").unwrap()
}

/// The body carved at two resolutions is one solid, bounded by the body's reach, that holds the
/// body at each of `taus`.
fn proved(body: &Brep, taus: &[f64]) -> Report {
    proved_along(body, &tumble(40.0), taus)
}

fn proved_along(body: &Brep, motion: &Motion, taus: &[f64]) -> Report {
    proved_at([32.0, 64.0], body, motion, taus)
}

/// The solid carved at two shares `1/div` of the root cube's side, one as the other, held against the
/// body at `taus`.
pub(super) fn proved_at(divs: [f64; 2], body: &Brep, motion: &Motion, taus: &[f64]) -> Report {
    let [(a, coarse), (b, fine)] = divs.map(|div| built(body, motion, div));
    assert_eq!(made_of(&coarse), made_of(&fine));
    let (v, w) = (measure::volume(&a), measure::volume(&b));
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&a), "{v} {w}");
    bounds_the_reach(&a, body, motion);
    holds_the_body(&a, body, motion, taus);
    fine
}

/// How many wall curves run along a smooth edge between the grazing sheets of its two faces. One that is
/// cut where a face's grazing set goes over from one chart to the next is one still.
fn joins(rep: &Report) -> usize {
    let mut chains: Vec<(&String, Vec<usize>)> = Vec::new();
    for (name, ends) in rep.curves.iter().zip(&rep.ends) {
        if !(name.contains("smooth") && name.contains("Rate")) {
            continue;
        }
        let (own, rest) =
            (chains.into_iter()).partition(|c| c.0 == name && ends.iter().any(|v| c.1.contains(v)));
        let own: Vec<(&String, Vec<usize>)> = own;
        chains = rest;
        let all = own.into_iter().flat_map(|c| c.1).chain(*ends).collect();
        chains.push((name, all));
    }
    chains.len()
}

#[test]
#[ignore = "about 1 min on one core: the cube with a dome, carved at 1/32 and 1/64"]
fn a_carved_tumbling_domed_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&domed_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 1 min on one core: the cube with a dimple, carved at 1/32 and 1/64; the dimple's \
            rim is a curve of the wall that closes on itself"]
fn a_carved_tumbling_dimpled_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&dimpled_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 1 min on one core: the cube with a cone, carved at 1/32 and 1/64"]
fn a_carved_tumbling_coned_block_holds_it_and_is_bounded_by_its_reach() {
    proved(&coned_block(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 2 min on one core: a quarter of a ring, carved at 1/32 and 1/64; its grazing \
            sheet crosses itself from a swallowtail"]
fn a_carved_tumbling_ring_quarter_holds_it_and_is_bounded_by_its_reach() {
    proved(&ring_quarter(), &[0.0, 0.3, 0.5, 1.0]);
}

#[test]
#[ignore = "about 10 s on one core: a capsule, carved at 1/32 and 1/64"]
fn a_carved_tumbling_capsule_holds_it_and_is_bounded_by_its_reach() {
    // Two rulings of the cylinder graze, each going on into both balls' circles.
    assert_eq!(joins(&proved(&capsule_body(), &[0.0, 0.3, 0.5, 1.0])), 4);
}

#[test]
#[ignore = "about 80 s on one core: the cube with a rounded edge, two ways, at 1/32 and 1/64"]
fn a_carved_tumbling_rounded_block_holds_it_and_is_bounded_by_its_reach() {
    // Beside two sides that the tumble leaves or runs into, and between two it grazes.
    let on = |a, b| joins(&proved(&rounded_block(a, b), &[0.0, 0.3, 0.5, 1.0]));
    assert_eq!(on("cube.end", "cube.v_min"), 0);
    assert_eq!(on("cube.start", "cube.u_min"), 2);
}

#[test]
#[ignore = "about 50 s on one core: a bar with a spline side, carved at 1/32 and 1/64"]
fn a_carved_tumbling_wavy_bar_holds_it_and_is_bounded_by_its_reach() {
    let rep = proved(&super::wavy_bar(), &[0.0, 0.3, 0.5, 1.0]);
    // Its spline side grazes in two places, and its two curved edges sweep.
    assert_eq!(
        rep.faces
            .iter()
            .filter(|f| f.starts_with("graze f3"))
            .count(),
        2
    );
}

// A grazing sheet solved in its boxes: its points are where the face does not move along its
// normal, on the face and a little past its border, and its derivatives, from the rate's own, are
// those its points show, to the second order.
#[test]
fn a_solved_grazing_sheets_derivatives_are_those_of_its_points() {
    use crate::math::Vec2;
    use crate::sweep::solid::{
        moving::{ClosedForm, all_sheets},
        trim::sheets::SheetMap,
    };
    let (body, motion) = (super::wavy_bar(), tumble(40.0));
    let mut read = 0;
    for sh in all_sheets(&body, &motion).unwrap().unwrap() {
        let SheetMap::Graze {
            surface,
            form: ClosedForm::Solved(_),
            ..
        } = &sh.map
        else {
            continue;
        };
        for i in 0..=12 {
            for j in 0..=12 {
                let q = Vec2::new(-0.02 + 0.09 * f64::from(i), -0.02 + 0.07 * f64::from(j));
                let Some((_, u, v)) = sh.d1(q) else { continue };
                let uv = sh.face_uv(q).unwrap();
                // A knot's own jump in the third derivative is no error, and none lies near.
                assert!((uv.x - 0.5).abs() > 0.1);
                let y = surface.eval(uv.x, uv.y);
                if (0.0..=1.0).contains(&uv.x) {
                    let rate = surface.normal(uv.x, uv.y).dot(motion.body_twist(q.x).at(y));
                    assert!(rate.abs() <= 1e-13, "{rate:e} at {q:?}");
                }
                let h = 1e-6;
                for (d, way) in [(u, Vec2::new(h, 0.0)), (v, Vec2::new(0.0, h))] {
                    let (Some(a), Some(b)) = (sh.d1(q + way), sh.d1(q - way)) else {
                        continue;
                    };
                    let shown = (a.0 - b.0) / (2.0 * h);
                    assert!(
                        shown.dist(d) <= 1e-6 * (1.0 + d.norm()),
                        "{shown:?} {d:?} at {q:?}"
                    );
                    let jet = sh.jet(q).unwrap();
                    let k = usize::from(way.x == 0.0);
                    let (dd, shown) = (jet.diff(k).d1(0), (a.1 - b.1) / (2.0 * h));
                    assert!(
                        shown.dist(dd) <= 1e-5 * (1.0 + dd.norm()),
                        "{shown:?} {dd:?} at {q:?}"
                    );
                    read += 1;
                }
            }
        }
    }
    assert!(read > 300, "{read}");
}

// The condition that a contact stands on its face again with the contact itself divided out: over a
// plane its product with the instants between is the point's height, and its slopes are those its
// values show, on either way it is read and where the two instants are one.
#[test]
fn a_contact_divided_out_leaves_its_faces_height_and_its_slopes() {
    use super::super::walk::Net;
    use crate::{
        geom::Surface,
        math::{Vec2, Vec3},
        sweep::solid::moving::all_sheets,
    };
    let (body, motion) = (cube(), tumble(75.0));
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
    let mut read = 0;
    for s in 0..net.sheets.len() {
        let faces: Vec<(usize, i32)> = match (net.edge_of(s), net.face_of(s)) {
            (Some(e), _) => net.edges[e].faces.map(|f| (f, 1)).to_vec(),
            (_, Some(f))
                if net.cap_sheet(f, 0.0) != Some(s) && net.cap_sheet(f, 1.0) != Some(s) =>
            {
                vec![(f, 2)]
            }
            _ => continue,
        };
        let q = Vec2::new(0.4, 0.3);
        let Some(p) = net.sheets[s].point(q) else {
            continue;
        };
        for (f, order) in faces {
            let Surface::Plane(plane) = &net.faces[f].surface else {
                panic!("a cube's face");
            };
            let n = plane.frame.z * net.faces[f].out;
            for a in [0.0, 1e-9, -1e-4, 0.01, 0.3] {
                let at = q.x + a;
                let (v, g, end) = net.quotient(s, q, f, at, order).unwrap();
                let y = motion.rate(at).0.inverse().point(p);
                let height = n.dot(y - plane.frame.origin);
                let off = (v * a.powi(order) - height).abs();
                assert!(off <= 1e-14, "{off:e} at {a}");
                let h = 1e-4;
                let value = |d: Vec2, e: f64| net.quotient(s, q + d, f, at + e, order).unwrap().0;
                let slope =
                    |d: Vec2, e: f64| (value(d * h, e * h) - value(d * -h, e * -h)) / (2.0 * h);
                let shown = Vec3::new(
                    slope(Vec2::new(1.0, 0.0), 0.0),
                    slope(Vec2::new(0.0, 1.0), 0.0),
                    slope(Vec2::ZERO, 1.0),
                );
                let off = shown.dist(Vec3::new(g.x, g.y, end));
                assert!(off <= 1e-6 * (1.0 + shown.norm()), "{off:e} at {a}");
                read += 1;
            }
        }
    }
    assert!(read > 100, "{read}");
}

/// A block whose top is flat to one side of the line `y = 0` across it and to the other the patch
/// `ruled` between that line, along `u`, and its far border; that border's ends and the curve
/// between them are the patch's own.
pub(super) fn topped_block(ruled: crate::geom::NurbsSurface) -> Brep {
    use crate::geom::{Curve, NurbsCurve, Plane, Surface};
    use crate::sew::{Piece, Span, sew};
    let p = Point3::new;
    let (nu, _) = ruled.counts();
    let far: Vec<Point3> = (0..nu).map(|i| ruled.control_points()[2 * i + 1]).collect();
    let border = NurbsCurve::new(
        ruled.degrees().0,
        ruled.knots().0.to_vec(),
        far.clone(),
        None,
    );
    let border = Curve::Nurbs(Box::new(border.unwrap()));
    let (e, f) = (far[0], far[nu - 1]);
    let low = [
        p(0.0, -1.0, 0.0),
        p(1.0, -1.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
    ];
    let top = [p(0.0, -1.0, 1.0), p(1.0, -1.0, 1.0)];
    let (a, b) = (p(0.0, 0.0, 1.0), p(1.0, 0.0, 1.0));
    let flat = |spans: Vec<Span>, z: Vec3, name: &str| {
        let frame = Frame::from_axis(spans[0].curve.eval(spans[0].t0), z).unwrap();
        Piece::bounded(Surface::Plane(Plane { frame }), vec![spans], name)
    };
    let lines = |pts: &[Point3]| -> Vec<Span> {
        (0..pts.len() - 1)
            .map(|i| Span::line(pts[i], pts[i + 1]).unwrap())
            .collect()
    };
    let mut back = lines(&[f, low[2], low[3], e]);
    back.push(Span::new(border, 0.0, 1.0));
    let pieces = [
        flat(
            lines(&[low[3], low[2], low[1], low[0], low[3]]),
            -Vec3::Z,
            "low",
        ),
        flat(lines(&[top[0], top[1], b, a, top[0]]), Vec3::Z, "flat"),
        flat(
            lines(&[low[0], low[1], top[1], top[0], low[0]]),
            -Vec3::Y,
            "front",
        ),
        flat(back, Vec3::Y, "back"),
        flat(
            lines(&[low[1], low[2], f, b, top[1], low[1]]),
            Vec3::X,
            "right",
        ),
        flat(
            lines(&[low[3], low[0], top[0], a, e, low[3]]),
            -Vec3::X,
            "left",
        ),
        Piece::whole(ruled, "ruled").unwrap(),
    ];
    sew(&pieces, 1e-9, "topped").unwrap()
}

/// [`topped_block`] whose patch falls away from the line at its one end and rises at its other:
/// along the line the body is convex, smooth at one place a third along, and concave.
fn twisted_block() -> Brep {
    use crate::geom::NurbsSurface;
    let knots = || vec![0.0, 0.0, 1.0, 1.0];
    let net = [(0.0, -0.2), (1.0, 0.4)];
    let net = (net.iter())
        .flat_map(|&(x, z)| [Point3::new(x, 0.0, 1.0), Point3::new(x, 1.0, 1.0 + z)])
        .collect();
    topped_block(NurbsSurface::new((1, 1), (knots(), knots()), (2, 2), net, None).unwrap())
}

/// [`topped_block`] whose patch is flat up to two fifths along the line and falls away after: along
/// the line the body is smooth up to there, and then convex. Its flat part falls away by `short`, as
/// a round's may that is tangent to its wall to within what it was fitted to.
fn feathered_block(short: f64) -> Brep {
    use crate::geom::NurbsSurface;
    let ku = cubic_knots(&[0.4]);
    let kv = vec![0.0, 0.0, 1.0, 1.0];
    // The control values' places along the line are their knots' means.
    let net = [
        (0.0, -short),
        (0.4 / 3.0, -short),
        (1.4 / 3.0, -short),
        (0.8, -short),
        (1.0, -0.3),
    ];
    let net = (net.iter())
        .flat_map(|&(x, z)| [Point3::new(x, 0.0, 1.0), Point3::new(x, 1.0, 1.0 + z)])
        .collect();
    topped_block(NurbsSurface::new((3, 1), (ku, kv), (5, 2), net, None).unwrap())
}

/// An edge convex in part and concave in part, or smooth in part, is split where the one goes over
/// into the other.
#[test]
fn an_edge_is_split_where_its_turn_changes_kind() {
    let near = 1e-2 * tol::TANGENT;
    for (body, x) in [
        (twisted_block(), 1.0 / 3.0),
        (feathered_block(0.0), 0.4),
        (feathered_block(near), 0.4),
    ] {
        assert!(crate::check::check(&body).is_empty());
        let parted = super::super::turn::parted(&body).unwrap().unwrap();
        assert!(crate::check::check(&parted).is_empty());
        assert_eq!(parted.edge_ids().count(), body.edge_ids().count() + 1);
        let at = Point3::new(x, 0.0, 1.0);
        let near = |v| parted.vertex(v).point.dist(at);
        let off = parted.vertex_ids().map(near).fold(f64::INFINITY, f64::min);
        assert!(off <= 1e-12, "{off:e}");
    }
    assert!(super::super::turn::parted(&cube()).unwrap().is_none());
}

/// Where the faces' height and bend are said to keep a point out over a span of the motion, reads
/// of the depth all through the span find it out; and they do say so beside a graze, over spans a
/// slope alone would halve again and again.
#[test]
fn a_span_cleared_by_the_faces_bend_holds_the_point_nowhere() {
    use super::super::walk::{Net, SAME};
    use crate::sweep::solid::{moving::all_sheets, trim::sheets::ExactSheet};
    for body in [cube(), super::wavy_bar(), slotted_rod(), ring_quarter()] {
        let motion = tumble(75.0);
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
        let mut spans = 0;
        let places = |s: &ExactSheet| -> Vec<(f64, Point3)> {
            let ways = (1..8).flat_map(|i| (1..8).map(move |j| (i as f64 / 8.0, j as f64 / 8.0)));
            let at =
                |(i, j)| s.lo + crate::math::Vec2::new((s.hi - s.lo).x * i, (s.hi - s.lo).y * j);
            let sheet = |q| Some((s.generator(q)?.0, s.point(q)?));
            ways.filter_map(|w| sheet(at(w))).collect()
        };
        let points: Vec<_> = net.sheets.iter().flat_map(places).collect();
        for (k, (tau, p)) in points.into_iter().enumerate() {
            let s = carve.speed(p);
            for h in [3e-5, 1e-3, 1e-2] {
                for off in [-0.9, 0.0, 0.9] {
                    let (x, z) = (tau + (off - 1.0) * h, tau + (off + 1.0) * h);
                    if x < 0.0 || z > 1.0 {
                        continue;
                    }
                    let top = carve.depth(p, x).max(carve.depth(p, z));
                    if !net.clear(p, (x, z), top, s) {
                        continue;
                    }
                    spans += usize::from(top + s * h > SAME);
                    for i in 0..=16 {
                        let d = carve.depth(p, x + (z - x) * i as f64 / 16.0);
                        assert!(d <= SAME + 1e-12, "{d:e} deep, span {h}, point {k}");
                    }
                }
            }
        }
        assert!(spans > 30, "{spans}");
    }
}

/// Where the face across an edge of a held one is said to keep what that covers off a point over a
/// span of the motion, reads all through the span find the point covered nowhere; and it does say
/// so beside the instants the point is on the edge, over spans a slope alone would halve again.
#[test]
fn a_span_cleared_beside_a_held_faces_edge_covers_the_point_nowhere() {
    use super::super::walk::{Net, SAME};
    use crate::sweep::solid::moving::all_sheets;
    let round = cylinder(&Frame::WORLD, 1.0, 2.0, "round").unwrap();
    let slide = Motion::Slide(Vec3::new(3.0, 1.0, 0.0));
    let turn = Motion::Turn {
        origin: Point3::new(4.0, 0.0, 0.0),
        axis: Vec3::Z,
        from: 0.0,
        to: 2.0,
    };
    for (body, motion) in [(round, slide), (cube(), turn)] {
        let carve = super::Carve::new(&body, &motion).unwrap();
        let sheets = all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
        let mut spans = 0;
        for ed in &net.edges {
            let Some(h) = ed.faces.into_iter().find(|&f| net.faces[f].held) else {
                continue;
            };
            for i in 1..16 {
                let y = ed
                    .curve
                    .eval(ed.range.0 + (ed.range.1 - ed.range.0) * i as f64 / 16.0);
                let (tau, h0) = (0.5, 1e-5);
                let p = motion.rate(tau).0.point(y);
                let s = carve.speed(p);
                for k in 0..12 {
                    let w = h0 * 2f64.powi(k);
                    for (x, z) in [(tau - w, tau + w), (tau + w, tau + 2.0 * w)] {
                        if !net.beside_held(h, p, (x, z), s) {
                            continue;
                        }
                        let top = net.within(h, p, x).max(net.within(h, p, z));
                        spans += usize::from(top + 0.5 * s * (z - x) > SAME);
                        for i in 0..=16 {
                            let d = net.within(h, p, x + (z - x) * i as f64 / 16.0);
                            assert!(d <= SAME + 1e-12, "{d:e} covered, {x} to {z}");
                        }
                    }
                }
            }
        }
        assert!(spans > 30, "{spans}");
    }
}

/// A spline face's bound on its bend is no less than its curvature anywhere, nor far above it.
#[test]
fn a_spline_faces_bend_is_bounded() {
    use super::super::bend::Bend;
    use crate::geom::Surface;
    let body = super::wavy_bar();
    let mut read = 0;
    for f in body.face_ids() {
        let s = &body.face(f).surface;
        let Surface::Extrusion(e) = s else { continue };
        let bend = Bend::of(s, crate::measure::face_uv_bounds(&body, f)).unwrap();
        let (a, b) = crate::measure::face_uv_bounds(&body, f);
        for i in 1..200 {
            let u = a.x + (b.x - a.x) * i as f64 / 200.0;
            let (p, d1, d2) = e.curve.d2(u);
            let own = d1.cross(d2).norm() / d1.norm().powi(3);
            let most = bend.most(p, 1e-6);
            assert!(own <= most * (1.0 + 1e-9), "{own} over {most} at {u}");
            assert!(most <= 3.0 * own.max(1.0), "{most} for {own} at {u}");
            read += 1;
        }
    }
    assert!(read > 0);
}

/// The bound on the third derivative of the height over a surface, along straight ways, is no less than
/// what differences of the height read, and just that where a cylinder or a sphere turns the most.
#[test]
fn a_heights_third_derivative_is_bounded() {
    use super::super::bend::{self, Bend};
    use crate::geom::{Cone, Cylinder, Sphere, Torus};
    let frame = Frame::WORLD;
    let (r, step) = (0.02, 5e-3);
    let round = |u: f64, v: f64| Vec3::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin());
    // The most of what is read over what it is bounded by, over places and ways all about.
    let most = |s: &Surface, own: &Option<std::sync::Arc<Bend>>, (lo, hi): (Vec2, Vec2)| {
        let height = |p: Point3| {
            let q = s.project(p);
            (p - s.eval(q.x, q.y)).dot(s.normal(q.x, q.y))
        };
        let mut most = 0.0f64;
        for i in 1..12 {
            let (u, v) = (i as f64 / 12.0, (i * 5 % 12) as f64 / 12.0);
            let q = lo + Vec2::new((hi.x - lo.x) * u, (hi.y - lo.y) * v);
            let c = s.eval(q.x, q.y);
            let bend = bend::greatest(s, own, c, r);
            assert!(bend * r <= 0.5);
            let bound = bend::third(s, own, c, r, bend);
            for k in 0..400 {
                let way = round((k % 20) as f64 * 0.314, (k / 20) as f64 * 0.157 - 1.5);
                let at = |x: f64| height(c + way * (x * step));
                let own = at(2.0) - 2.0 * at(1.0) + 2.0 * at(-1.0) - at(-2.0);
                let own = (own / (2.0 * step.powi(3))).abs();
                // What the differences themselves are known to.
                assert!(
                    own <= bound * (1.0 + 1e-3) + 1e-3,
                    "{own} over {bound}, {s:?}"
                );
                most = most.max(own / bound);
            }
        }
        most
    };
    let turn = (Vec2::new(0.0, -1.0), Vec2::new(TAU, 1.0));
    let (radius, half_angle) = (1.0, 0.4);
    let cylinder = Surface::Cylinder(Cylinder { frame, radius });
    let sphere = Surface::Sphere(Sphere { frame, radius });
    let cone = Surface::Cone(Cone {
        frame,
        radius,
        half_angle,
    });
    let torus = Surface::Torus(Torus {
        frame,
        major: 2.0,
        minor: 0.7,
    });
    for s in [&cylinder, &sphere] {
        assert!(most(s, &None, turn) > 0.9, "{s:?}");
    }
    for s in [&cone, &torus] {
        assert!(most(s, &None, turn) > 0.0, "{s:?}");
    }
    let body = super::wavy_bar();
    let mut read = 0;
    for f in body.face_ids() {
        if let s @ Surface::Extrusion(_) = &body.face(f).surface {
            let uv = crate::measure::face_uv_bounds(&body, f);
            assert!(most(s, &Bend::of_face(&body, f), uv) > 0.0);
            read += 1;
        }
    }
    assert!(read > 0);
}

#[test]
#[ignore = "builds two solids at two resolutions and holds the bodies against them, about 1 min"]
fn carved_tumbling_blocks_with_an_edge_of_two_kinds_hold_them_and_are_bounded_by_their_reach() {
    proved(&twisted_block(), &[0.0, 0.3, 0.5, 1.0]);
    proved(&feathered_block(0.0), &[0.0, 0.3, 0.5, 1.0]);
}

/// The body `CARVE_BODY` names and its motion: a tumble, or a slide where `CARVE_SLIDE` is set.
fn chosen() -> (Brep, Motion) {
    let which = std::env::var("CARVE_BODY").unwrap_or("holed".into());
    let (body, deg) = match which.as_str() {
        "cube" => (cube(), 75.0),
        "rod" => (slotted_rod(), 40.0),
        "ell" => (super::ell(), 40.0),
        "twisted" => (twisted_block(), 40.0),
        "feathered" => (feathered_block(0.0), 40.0),
        "dome" => (domed_block(), 40.0),
        "dimple" => (dimpled_block(), 40.0),
        "cone" => (coned_block(), 40.0),
        "ring" => (ring_quarter(), 40.0),
        "capsule" => (capsule_body(), 40.0),
        "round" => (rounded_block("cube.end", "cube.v_min"), 40.0),
        "round2" => (rounded_block("cube.start", "cube.u_min"), 40.0),
        "thread" => (super::cored_thread(), 40.0),
        "wavy" => (super::wavy_bar(), 40.0),
        "slab" => (super::slab_and_post(), 40.0),
        _ => (super::holed_block(), 40.0),
    };
    let motion = match std::env::var("CARVE_SLIDE").is_ok() {
        true => Motion::Slide(crate::math::Vec3::new(8.0, 3.0, 0.0)),
        false => tumble(deg),
    };
    (body, motion)
}

/// Each body of this file at each resolution, what it says: a measurement, nothing asserted.
#[test]
#[ignore = "a measurement; CARVE_BODY and CARVE_DIVS choose what is run"]
fn carved_at() {
    let divs = std::env::var("CARVE_DIVS").unwrap_or("16,32,64".into());
    let (body, motion) = chosen();
    if std::env::var("CARVE_LIST").is_ok() {
        use crate::sweep::solid::{moving, trim::sheets::SheetMap};
        for s in moving::all_sheets(&body, &motion).unwrap().unwrap() {
            if let SheetMap::Graze { form, .. } = &s.map {
                eprintln!("{:?} {form:?}", s.owner);
            }
        }
    }
    let size = super::Carve::new(&body, &motion).unwrap().size;
    // Each a division, or a coarse and a finest one, as `16-128`.
    for d in divs.split(',') {
        let (a, b) = d.split_once('-').unwrap_or((d, d));
        let [a, b] = [a, b].map(|x| size / x.parse::<f64>().unwrap());
        if let (Ok(b), _) = run_between(&body, &motion, (a, b)) {
            eprintln!("volume {:.10}", measure::volume(&b));
        }
    }
}

#[test]
fn a_cube_carved_in_cells_sized_by_itself_is_the_trimmed_sweep() {
    let (body, motion) = (cube(), tumble(75.0));
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!((v - TUMBLED_CUBE).abs() <= 1e-6 * TUMBLED_CUBE, "{v}");
}

#[test]
fn a_carve_canceled_at_any_stage_says_so() {
    let (body, motion) = (cube(), tumble(75.0));
    let whole = Ctx::canceling_at(u64::MAX);
    sized::sweep(&whole, &body, &motion, "sw").unwrap();
    for share in [0.0, 0.1, 0.3, 0.5, 0.9] {
        let at = 1 + (share * whole.polls() as f64) as u64;
        let got = sized::sweep(&Ctx::canceling_at(at), &body, &motion, "sw");
        assert!(matches!(got, Err(crate::Error::Canceled)), "at {at}");
    }
}

/// The bodies whose sweeps carved at a stated resolution are proved elsewhere in this file, each
/// carved in cells sized by itself: the same solids, at whatever sizes it came to.
#[test]
#[ignore = "about 1 min: eight bodies, each carved at two sizes or more and at 1/64"]
fn bodies_carved_in_cells_sized_by_themselves_are_those_carved_finely() {
    let motion = tumble(40.0);
    for body in [
        slotted_rod(),
        super::holed_block(),
        super::ell(),
        super::slab_and_post(),
        super::wavy_bar(),
        coned_block(),
        ring_quarter(),
        twisted_block(),
    ] {
        let mut rep = Report::default();
        let a = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
        eprintln!("{}", told(&rep));
        let (b, fine) = built(&body, &motion, 64.0);
        assert_eq!(made_of(&rep), made_of(&fine));
        let (v, w) = (measure::volume(&a), measure::volume(&b));
        assert!((v - w).abs() <= tol::LINEAR * measure::area(&b), "{v} {w}");
    }
}

/// What a slab with a post on it sweeps, tumbling: the edge between them is concave, so the sweep is
/// carved.
#[test]
fn a_sweep_of_a_body_that_is_not_convex_is_carved() {
    let (body, motion) = (super::slab_and_post(), tumble(40.0));
    assert!(super::super::first(&body) && !super::super::first(&cube()));
    let swept = crate::sweep::solid(&body, &motion, "sw").unwrap();
    assert!(check::check(&swept).is_empty());
    let (at, _) = built(&body, &motion, 32.0);
    let (v, w) = (measure::volume(&swept), measure::volume(&at));
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&at), "{v} {w}");
}

/// The body [`carved_at`] is asked for, carved in cells sized by itself: a measurement.
#[test]
#[ignore = "a measurement; CARVE_BODY chooses what is run"]
fn carved_unsized() {
    let (body, motion) = chosen();
    let (mut rep, start) = (Report::default(), std::time::Instant::now());
    let got = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false);
    eprintln!("{} in {:.1} s", told(&rep), start.elapsed().as_secs_f64());
    match got {
        Ok(b) => eprintln!("volume {:.10}, {:?}", measure::volume(&b), check::check(&b)),
        Err(e) => eprintln!("{e}"),
    }
}

/// Every bit of what a solid is drawn from that its mesh shows.
fn drawn(b: &Brep) -> Vec<[u64; 3]> {
    points_on(b)
        .iter()
        .map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
        .collect()
}

/// Parting only the cells whose labels differ or are missing gives the solid all cells parted
/// give, to the bit where the curves are come to in one order, else within the tolerance.
fn parted_by_labels(body: &Brep, motion: &Motion, coarse: f64, finest: f64) {
    let size = super::Carve::new(body, motion).unwrap().size;
    let (a, some) = run_between(body, motion, (size / coarse, size / finest));
    let (b, all) = run(body, motion, size / finest);
    let (a, b) = (a.unwrap(), b.unwrap());
    assert_eq!(made_of(&some), made_of(&all));
    assert!(some.cells.0 < all.cells.0);
    let (v, w) = (measure::volume(&a), measure::volume(&b));
    eprintln!(
        "volumes {:.1e} apart, the same to the bit {}",
        v - w,
        drawn(&a) == drawn(&b)
    );
    assert!((v - w).abs() <= tol::LINEAR * measure::area(&b), "{v} {w}");
}

#[test]
fn a_cube_carved_finely_only_where_labels_differ_is_the_one_carved_finely_everywhere() {
    parted_by_labels(&cube(), &tumble(75.0), 16.0, 64.0);
}

#[test]
#[ignore = "about 3 min on one core: the rod and the holed block at 1/128, some cells and all"]
fn bodies_carved_finely_only_where_labels_differ_are_those_carved_finely_everywhere() {
    for body in [slotted_rod(), super::holed_block()] {
        parted_by_labels(&body, &tumble(40.0), 32.0, 128.0);
    }
}

#[test]
fn a_carve_too_coarse_to_follow_the_holes_opening_is_refused_by_its_own_cells() {
    let (body, motion) = (super::holed_block(), tumble(40.0));
    let size = super::Carve::new(&body, &motion).unwrap().size;
    // Its curves close into a valid solid without the opening, 0.04 too large.
    let (got, rep) = run(&body, &motion, size / 16.0);
    assert!(matches!(got, Err(crate::Error::Unsupported(_))));
    assert!(rep.witness.points.off > 0 && rep.witness.centers.off > 0);
    assert!(rep.witness.points.worst > 0.1);
}

#[test]
#[ignore = "about 65 s on one core: the block with a round hole, carved at 1/64 and 1/128"]
fn a_carved_tumbling_holed_block_is_bounded_by_its_reach() {
    let (body, motion) = (super::holed_block(), tumble(40.0));
    let (a, coarse) = built(&body, &motion, 64.0);
    let (_, fine) = built(&body, &motion, 128.0);
    assert_eq!(made_of(&coarse), made_of(&fine));
    bounds_the_reach(&a, &body, &motion);
}

#[test]
#[ignore = "about 1 min on one core: a thread on its core slid across its axis, carved at 1/32 and \
            1/64"]
fn a_carved_thread_slid_across_holds_it_and_is_bounded_by_its_reach() {
    let motion = Motion::Slide(crate::math::Vec3::new(8.0, 3.0, 0.0));
    proved_along(&super::cored_thread(), &motion, &[0.0, 0.3, 0.5, 1.0]);
}

/// Its own screw slides a thread's flanks along their parameter lines, so they are continued past
/// their ends, with the parameters they had: on the face the surface is the face's, and moved on it is
/// the face as the motion carries it. On a screw of another pitch they do not slide.
#[test]
fn a_threads_flanks_are_continued_along_its_own_screw_alone() {
    let body = super::cored_thread();
    let (own, other) = (super::screw(5.0), super::screw(8.0));
    let mut flanks = 0;
    for f in body.face_ids() {
        let Surface::Nurbs(n) = &body.face(f).surface else {
            continue;
        };
        flanks += 1;
        let uv = measure::face_uv_bounds(&body, f);
        assert!(slid::continued(n, &other, uv).is_none());
        let more = slid::continued(n, &own, uv).unwrap();
        let ahead = more.flow.ahead;
        assert!(more.flow.along_u && more.lo.x <= uv.0.x && more.hi.x >= uv.1.x + ahead);
        for (i, j) in (0..=20).flat_map(|i| (0..=4).map(move |j| (i, j))) {
            let (x, y) = (i as f64 / 20.0, j as f64 / 4.0);
            let q = uv.0 + Vec2::new((uv.1.x - uv.0.x) * x, (uv.1.y - uv.0.y) * y);
            let p = n.eval(q.x, q.y);
            for tau in [0.0, 0.4, 1.0] {
                let there = own.rate(tau).0.point(p);
                let on = more.surface.eval(q.x + ahead * tau, q.y);
                assert!(on.dist(there) <= tol::LINEAR, "{q:?} at {tau}");
            }
        }
    }
    assert_eq!(flanks, 2);
}

/// The thread on its own screw, alone and on its core: every face but its ends slides in itself, the
/// flanks among them, and so do the edges between those. It sweeps the thread it is, longer by the
/// turn: the ridge's section, `w(r) = 0.7 + 0.56·(r − 9.5)` high, times `3π + 1`.
#[test]
#[ignore = "about 2 min on 20 cores: two threads, each carved at two sizes"]
fn a_thread_on_its_own_screw_is_the_thread_longer() {
    let ridge = |a: f64, b: f64| {
        let own = (0.7 - 0.56 * 9.5) * 0.5 * (b * b - a * a) + 0.56 * (b.powi(3) - a.powi(3)) / 3.0;
        (3.0 * PI + 1.0) * own
    };
    let core = PI * 100.0 * (13.5 + 5.0 / TAU);
    for (body, want) in [
        (super::cored_thread(), core + ridge(10.0, 12.0)),
        (super::thread(), ridge(9.5, 12.0)),
    ] {
        let b = sized::sweep(&Ctx::NONE, &body, &super::screw(5.0), "sw").unwrap();
        assert!(check::check(&b).is_empty());
        has_volume(&b, want);
    }
}

/// A drum of radius 1 with a lug on its side that ends in a cylinder about the drum's axis, on a
/// screw about it: both cylinders slide in themselves, and what is left of the drum's in the wall
/// winds round it. At the distance `r` from the axis the lug is a rectangle of the angle and the
/// height, `2α(r)` by `h`, and sweeps its area, and the turn and the rise times the sides across
/// them.
#[test]
fn a_lugged_drum_on_its_own_screw_has_the_volume_its_sections_sweep() {
    let (w, h, far, turn, rise) = (0.4, 0.8, 1.5, 1.0, 0.5);
    let at = |x: f64, y: f64, z: f64| Frame::WORLD.translated(Vec3::new(x, y, z));
    let bar = block(&at(0.0, -w, 0.6), Vec3::new(2.0, 2.0 * w, h), "bar").unwrap();
    let round = cylinder(&at(0.0, 0.0, 0.0), far, 2.0, "round").unwrap();
    let lug = crate::boolean::intersection(&bar, &round).unwrap();
    let drum = cylinder(&at(0.0, 0.0, 0.0), 1.0, 2.0, "drum").unwrap();
    let body = crate::boolean::union(&drum, &lug).unwrap();
    let motion = Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Point3::ZERO,
            axis: Vec3::Z,
            rise: rise / turn,
            sign: 1.0,
        },
        from: 0.0,
        to: turn,
    };
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    // `∫ r·α(r) dr` for `α = asin(w/r)`.
    let angle = |r: f64| 0.5 * r * r * (w / r).asin() + 0.5 * w * (r * r - w * w).sqrt();
    let want = PI * (2.0 + rise)
        + 2.0 * (h + rise) * (angle(far) - angle(1.0))
        + turn * h * 0.5 * (far * far - 1.0);
    has_volume(&b, want);
}

/// The thread on a screw of another pitch, alone and on its core: its crest, its root and its core
/// slide in themselves, and its ridge sweeps between two helices. At the distance `r` from the axis
/// the ridge is a slanting strip, `w(r)` high and `3π` round, and sweeps its own area, `w` times
/// the turn, and its length times what the one pitch rises past the other.
#[test]
#[ignore = "about 90 s on 20 cores: two threads, each carved at two sizes"]
fn a_thread_on_another_screw_has_the_volume_its_sections_sweep() {
    let round = 3.0 * PI;
    let past = (8.0 - 5.0) / TAU;
    // `w(r) = 0.7 + 0.56·(r − 9.5)`.
    let ridge = |a: f64, b: f64| {
        let square = 0.5 * (b * b - a * a);
        let own = (0.7 - 0.56 * 9.5) * square + 0.56 * (b.powi(3) - a.powi(3)) / 3.0;
        (round + 1.0) * own + round * past * square
    };
    let core = PI * 100.0 * (13.5 + 8.0 / TAU);
    for (body, want) in [
        (super::thread(), ridge(9.5, 12.0)),
        (super::cored_thread(), core + ridge(10.0, 12.0)),
    ] {
        let b = sized::sweep(&Ctx::NONE, &body, &super::screw(8.0), "sw").unwrap();
        assert!(check::check(&b).is_empty());
        has_volume(&b, want);
    }
}

/// A block carried without turning over the top of a circle's arc, by two turns against each other:
/// the motion holds its top in its own plane at the instant between the two halves, and that face as
/// it stands then is part of the wall; its bottom is held then too, but dips to it from below and
/// is none. Its front and back slide in their planes throughout. The block is longer than the arc is
/// wide, so along the arc's chord the wall stands above as high as the arc on its one side, then as
/// its top for the block's length, then as the arc on its other side; and below as its lower end for
/// that length, then as the arc up to the height of its higher end, then as that.
fn over_an_arc(low: f64, high: f64) {
    let (w, d, h) = (4.0, 1.0, 1.0);
    let r = 2.0;
    let body = block(&Frame::WORLD, Vec3::new(w, d, h), "block").unwrap();
    let turn = |origin: Point3, way: f64| Motion::Turn {
        origin,
        axis: Vec3::Y,
        from: way * low,
        to: -way * high,
    };
    let motion = Motion::Then(
        Box::new(turn(Point3::ZERO, 1.0)),
        Box::new(turn(Point3::new(0.0, 0.0, -r), -1.0)),
    );
    let mut rep = Report::default();
    let got = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false);
    eprintln!("{}", told(&rep));
    let b = got.unwrap();
    assert!(check::check(&b).is_empty());
    // Between the two places as high as the higher end, under the arc: `r²(θ + sin θ cos θ)`.
    let under = r * r * (high + high.sin() * high.cos());
    let above = under + w * r - w * r * low.cos() - 2.0 * r * high.sin() * r * high.cos();
    let want = d * (above + h * (w + r * (low.sin() + high.sin())));
    has_volume(&b, want);
}

#[test]
fn a_block_over_the_top_of_an_arc_has_the_volume_under_it() {
    over_an_arc(0.8, 0.7);
}

/// The same with the arc's two ends as high as each other: the block's bottom ends in the plane it
/// starts in, and the two places overlap. The motion is cut in two between.
#[test]
fn a_block_over_an_arc_with_its_ends_as_high_as_each_other_has_the_volume_under_it() {
    over_an_arc(0.7, 0.7);
}

/// A wall curve of a face's grazing sheet that ends beside the sheet's fold, less than a thousandth
/// from an edge of the face, where the fold is hidden by far less than the tolerance.
#[test]
#[ignore = "about 15 s on 20 cores: the block swept, and its reach searched at the solid's points"]
fn a_block_whose_grazing_sheet_folds_beside_its_edge_is_bounded_by_its_reach() {
    let (body, motion) = super::hard::case("block / crossed / turned 37°");
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!(rep.removed <= v && v <= rep.removed + rep.wall, "{v}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// Held against the motion alone: a bevel pinion's tooth, whose two end faces the motion holds in
/// their planes for an instant and whose edges cross its axis of the instant; a hypoid pinion's,
/// whose grazing sheets fold along its edges; and a grinding wheel, whose sweep comes to thin
/// wedges, turned about a line across it and tumbled.
#[test]
#[ignore = "about 3.5 min on 20 cores: four bodies swept, and their reach searched at the solids' points"]
fn rolled_teeth_and_turned_wheels_are_bounded_by_their_reach() {
    for name in [
        "bevel tooth",
        "hypoid tooth",
        "wheel turned",
        "wheel tumbling",
    ] {
        let (body, motion) = super::hard::case(name);
        let mut rep = Report::default();
        let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
        assert!(check::check(&b).is_empty(), "{name}");
        let v = measure::volume(&b);
        let (least, most) = (rep.removed, rep.removed + rep.wall);
        assert!(
            least <= v && v <= most,
            "{name}: {v} not in {least} to {most}"
        );
        bounds_the_reach(&b, &body, &motion);
        holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 1.0]);
    }
}

/// A rod whose axis runs along the way its own middle goes, on a screw: its rate is a product at
/// every instant, a circle's and two rulings', and its middle's way bends out of a plane, so that
/// where these cross is inside the solid between the motion's ends.
#[test]
#[ignore = "about 10 s on 20 cores: the rod swept, and its reach searched at the solid's points"]
fn a_rod_along_its_own_helix_is_bounded_by_its_reach() {
    let (body, motion) = super::hard::case("rod along its helix");
    let mut sides = body.face_ids().map(|f| &body.face(f).surface);
    let side = sides.find(|s| matches!(s, Surface::Cylinder(_))).unwrap();
    assert!(ruled::apart(&motion, side, 10.0));
    assert!(!ruled::apart(&tumble(40.0), side, 10.0));
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    assert!(rep.removed <= v && v <= rep.removed + rep.wall, "{v}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_body(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// Turned about a line square to it, the rod's middle goes in a plane and its grazing rulings cover
/// theirs twice: it is built in two, cut at the circle they are folded on.
///
/// At a height where it is `2w` wide its section is the box `[5 - w, 5 + w] × [-2, 2]`. At the radius
/// `ρ` that holds the angles from `a₀` to `a₁` either side of the x axis, `sin a = y/ρ` where the circle
/// leaves the box; turned by 1.2 they cover `2a₁ + 1.2`, as `2a₀` is less than that. The volume is that
/// times `ρ` over the section's radii, by Gauss's rule between the corners' radii.
#[test]
fn a_rod_round_a_circle_it_touches_is_built_of_its_two_halves() {
    let (body, motion) = super::hard::case("rod round a circle");
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false).unwrap();
    assert!(check::check(&b).is_empty());
    let v = measure::volume(&b);
    let want = 38.02020250136643;
    assert!((v - want).abs() <= 1e-8 * want, "{v} against {want}");
    // The bracket told is that of the carve of the whole rod the solid was held against last, not of
    // the half built last.
    assert_eq!(
        rep.cells,
        (rep.witness.centers.all, rep.witness.settled.all)
    );
    let (least, most) = (rep.removed, rep.removed + rep.wall);
    assert!(least <= want && want <= most, "{want} of {least} to {most}");
    bounds_the_reach(&b, &body, &motion);
    holds_the_points(&b, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

/// The ball's sweep crosses itself along two curves that end at swallowtails: the face round each is
/// parted, so that a curve's two sides lie on two faces.
#[test]
fn a_face_round_a_swallowtail_is_parted_there() {
    let (body, motion) = super::hard::case("ball turning tightly");
    let mut rep = Report::default();
    let creases = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
        let cut = stock.cut((0.2, 0.2), &mut rep)?.unwrap();
        let plan = stock.plan(&cut, &[], &mut rep).map_err(Refusal::error)?;
        plan.creases()
    });
    assert_eq!(creases.unwrap(), [2, 0]);
}

/// What a solid joined of two is held to, a carve of the whole body and motion, on a rod built in
/// one: it takes the rod's sweep, and refuses that of one half of the rod and one with a ball left
/// out inside.
#[test]
fn a_solid_that_lacks_a_part_does_not_hold_against_the_whole() {
    let (body, motion) = super::hard::case("rod from its circle");
    let sweep = |b: &Brep| sized::sweep(&Ctx::NONE, b, &motion, "sw").unwrap();
    let whole = sweep(&body);
    let (half, _) = crate::boolean::split(&body, Point3::new(5.0, 2.0, 0.0), Vec3::Y).unwrap();
    let at = Frame::new(Point3::new(5.0, 2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = crate::primitive::sphere(&at, 0.7, "ball").unwrap();
    let hollow = crate::boolean::difference(&whole, &ball).unwrap();
    let held = |solid: &Brep| {
        let mut rep = Report::default();
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            stock.hold(solid, 0.5, &mut rep)
        })
    };
    held(&whole).unwrap();
    assert!(held(&sweep(&half)).is_err());
    assert!(held(&hollow).is_err());
}

/// The rod whose end stands where it touches the circle: its grazing circle is the edge of its end at
/// every instant, a border of the face and no curve in it.
///
/// Its section at a height where it is `2w` wide is the box `[5 − w, 5 + w] × [0, 4]` turned about
/// the origin, which at each distance from it lies in one stretch of angles: turned by `a` that
/// grows by `a`, so the box covers `8w + a·(4² + (5 + w)² − (5 − w)²)/2`, and those add up over the
/// heights to `4π + a·(16 + 5π)`.
#[test]
fn a_rod_from_where_it_touches_a_circle_grazes_along_its_end() {
    let (body, motion) = super::hard::case("rod from its circle");
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let want = 4.0 * PI + 1.2 * (16.0 + 5.0 * PI);
    volume_within(&b, want, 1e-4);
}

/// A wedge that rolls off one of its edges, which sets out from a cusp of the cycloid it draws: the
/// curves its ends draw have no way there, and come to it from their other ends.
///
/// The wedge is an upright prism one high that moves in its own plane, so its volume is the area its
/// section covers. That is read here on the lines `x = const` through the middles of strips, as the
/// union of what the section at instants evenly apart covers of each, which falls short of the area
/// as the instants' distance does: twice what half as many instants more add is what is left, to the
/// second order.
#[test]
fn a_wedge_rolling_off_its_edge_covers_what_its_section_does() {
    let (body, motion) = super::hard::case("wedge rolling off its edge");
    let b = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert!(check::check(&b).is_empty());
    let section = [(0.0, 0.0), (-2.0, -0.6), (-0.6, -2.0)].map(|(x, y)| Point3::new(x, y, 0.0));
    let area = |instants: usize| {
        let at: Vec<[Point3; 3]> = (0..=instants)
            .map(|k| motion.rate(k as f64 / instants as f64).0)
            .map(|pose| section.map(|p| pose.point(p)))
            .collect();
        let (lo, hi) = extent(at.iter().flatten().map(|p| p.x));
        let strips = 1000;
        let wide = (hi - lo) / strips as f64;
        let covered = |x: f64| {
            let mut spans: Vec<(f64, f64)> = Vec::new();
            for t in &at {
                let sides = [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])].into_iter();
                let met = sides.filter(|(p, q)| (p.x <= x) != (q.x <= x));
                let (a, b) = extent(met.map(|(p, q)| p.lerp(q, (x - p.x) / (q.x - p.x)).y));
                if a < b {
                    spans.push((a, b));
                }
            }
            super::covered(spans)
        };
        (0..strips)
            .map(|i| covered(lo + (i as f64 + 0.5) * wide) * wide)
            .sum::<f64>()
    };
    let (half, whole) = (area(400), area(800));
    let want = 2.0 * whole - half;
    volume_within(&b, want, 1e-4);
}

/// A drum tumbling evenly to either side of upright: its first place and its last are two drums of
/// one radius whose axes meet, tangent at two points where the curves they cross in cross too, and
/// two whole circles of it graze, each for an instant.
fn drum_through_upright() -> (Brep, Motion, Brep) {
    let base = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -3.0));
    let body = cylinder(&base, 10.0, 13.5, "core").unwrap();
    let motion = tumble(40.0);
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    assert_eq!(swept.face_ids().count(), 18);
    super::crossed::has_none(&swept);
    super::domain::has_none(&swept);
    let long = |e| crate::measure::edge_length(&swept, e);
    let least = swept.edge_ids().map(long).fold(f64::INFINITY, f64::min);
    assert!(least >= 1e-4, "{least:e}");
    let sag = 1e-4 * measure::bbox(&swept).diagonal();
    let mesh = crate::mesh::tessellate(&swept, &crate::mesh::MeshOptions::new(sag, 0.1)).unwrap();
    assert!(!mesh.triangles.is_empty());
    (body, motion, swept)
}

#[test]
fn a_drum_tumbling_through_upright_goes_through_where_its_ends_places_touch() {
    let v = measure::volume(&drum_through_upright().2);
    assert!((v - 7090.620770834).abs() < 1e-8 * v, "{v}");
}

#[test]
#[ignore = "about 1 min: a drum tumbled through upright, its reach at the solid's points"]
fn a_drum_tumbling_through_upright_is_held_and_bounded_by_its_reach() {
    let (body, motion, swept) = drum_through_upright();
    bounds_the_reach(&swept, &body, &motion);
    holds_the_body(&swept, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
}

// The rim of the dimple, and the mouth of the hole, are curves joined to no other: with them left out
// every ring still closes. The plane round either then has a face, that runs on over what is hollow.
#[test]
fn a_carve_that_missed_a_curve_joined_to_no_other_is_refused() {
    let motion = tumble(40.0);
    for (body, lost) in [
        (dimpled_block(), "edge e10 at Tau(0.0)"),
        (super::holed_block(), "cap0 f6 x edge e4"),
    ] {
        let size = super::Carve::new(&body, &motion).unwrap().size / 32.0;
        let (whole, rep) = run(&body, &motion, size);
        assert!(whole.is_ok() && rep.curves.iter().any(|c| c == lost));
        let mut rep = Report {
            lose: Some(lost.into()),
            ..Report::default()
        };
        let got = sweep_between(&body, &motion, (size, size), "sw", &mut rep);
        assert!(matches!(got, Err(crate::Error::Unsupported(_))));
        assert!(
            rep.search.open > 0 && !rep.faces.is_empty(),
            "{}",
            told(&rep)
        );
    }
}

// A wall point of these cells lies between a curve and the chord of its step, off its region by its
// chords alone. No curve is missed beside it, and none is said to be.
#[test]
fn a_wall_point_between_a_curve_and_its_chord_is_in_the_curves_region() {
    let (body, motion) = (slotted_rod(), tumble(40.0));
    let side = super::Carve::new(&body, &motion).unwrap().size / 64.0;
    let mut rep = Report::default();
    let corners = moved(&Ctx::NONE, &body, &motion, &mut |stock| {
        let cut = stock.cut((side, side), &mut rep)?.unwrap();
        let plan = stock.plan(&cut, &[], &mut rep).map_err(Refusal::error)?;
        Ok(plan.corners().len())
    });
    assert_eq!((corners.unwrap(), rep.search.open), (35, 0));
}

// A band a third of a turn wide that runs round by two turns as it goes along leans to its own width; one
// within a turn stays as it is, and one wider than a turn across has no lean.
#[test]
fn a_band_that_runs_round_leans_to_its_own_width() {
    let band = |wide: f64, round: f64| {
        let ring = [
            (0.0, 0.0),
            (0.4, 0.0),
            (1.0, 0.0),
            (1.0, wide),
            (0.3, wide),
            (0.0, wide),
        ];
        ring.map(|(x, y)| Vec2::new(x, y + round * x))
    };
    let wound = band(TAU / 3.0, 2.0 * TAU);
    let lean = Lean::of(&wound, TAU).unwrap();
    let ys = || wound.iter().map(|&q| lean.to(q).y);
    assert!(ys().all(|y| y > -1e-12 && y < TAU / 3.0 + 1e-12));
    assert_eq!(Lean::of(&band(TAU / 3.0, 0.5), TAU), Some(Lean::default()));
    assert_eq!(Lean::of(&band(1.1 * TAU, 2.0 * TAU), TAU), None);
    // One that fills its box takes no lean: leaning it fills less of it.
    assert_eq!(
        lean.or(Lean::default(), &band(TAU / 3.0, 0.0)),
        Lean::default()
    );
    assert_eq!(lean.or(Lean::default(), &wound), lean);
}

/// Each stretch of a motion places the body as the motion does, where every kind of one is in it.
#[test]
fn a_stretch_of_a_motion_places_the_body_as_the_whole_does() {
    let along = super::hard::case("ring along a bend").1;
    assert!(matches!(along, Motion::Along { .. }));
    let turn = Motion::Turn {
        origin: Vec3::new(1.0, 2.0, 3.0),
        axis: Vec3::new(1.0, 1.0, 0.0),
        from: 0.2,
        to: 1.9,
    };
    let screw = Motion::Screw {
        screw: crate::sweep::Helix {
            origin: Vec3::new(0.0, 4.0, 1.0),
            axis: Vec3::new(0.0, 1.0, 2.0),
            rise: 0.3,
            sign: -1.0,
        },
        from: 0.1,
        to: 2.0,
    };
    let then = |a: Motion, b: Motion| Motion::Then(Box::new(a), Box::new(b));
    let slide = Motion::Slide(Vec3::new(1.0, -2.0, 0.5));
    let whole = then(then(slide, turn), then(along, screw));
    let (a, b) = (0.3, 0.8);
    let (placed, part) = whole.part(a, b);
    for t in [0.0, 0.25, 0.6, 1.0] {
        let want = whole.rate(a + (b - a) * t).0;
        let got = placed.then(&part.rate(t).0);
        for p in [Vec3::ZERO, Vec3::X, Vec3::Y, Vec3::Z] {
            assert!(got.point(p).dist(want.point(p)) <= tol::LINEAR, "{t}");
        }
    }
}
