//! Blends of the top rim of a double-D shaft (issue #675). Two flats x = h₀ and x = −h₁ cut a shaft
//! of radius `R`, leaving two arcs of the rim, each ending on both flats. With one flat (issue
//! #676), one arc is left, ending on it at both ends, and h₁ = `R` takes nothing.
//!
//! Where `q > h` a flat takes the angle `2·acos(h/q)` from the circle of radius `q`, and where
//! `q ≤ h` it takes nothing. A blend of both arcs that cuts `t(q)` deep at radius `q` takes the
//! integral of `t(q)·q·(2π − 2·acos(min(1, h₀/q)) − 2·acos(min(1, h₁/q)))` over the radii it
//! reaches.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    rays::Rays,
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const TOP: f64 = 12.0;

/// A shaft of radius `r` and height [`TOP`] with flats at x = `h[0]` and x = −`h[1]`.
fn double_d(r: f64, h: [f64; 2]) -> Brep {
    let t = h.map(|h| (h / r).acos());
    let p = |a: f64| Vec2::new(r * a.cos(), r * a.sin());
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, r, t[0], PI - t[0] - t[1], "north"),
        NamedSegment::line(p(PI - t[1]), p(PI + t[1]), "left"),
        NamedSegment::arc(Vec2::ZERO, r, PI + t[1], PI - t[0] - t[1], "south"),
        NamedSegment::line(p(-t[0]), p(t[0]), "right"),
    ]);
    extrude(&outline, &Frame::WORLD, TOP, "d").unwrap()
}

/// A shaft of radius `r` and height [`TOP`] with one flat at x = `h`.
fn d_shaft(r: f64, h: f64) -> Brep {
    let t = (h / r).acos();
    let y = r * t.sin();
    let outline = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, r, t, 2.0 * (PI - t), "arc"),
        NamedSegment::line(Vec2::new(h, -y), Vec2::new(h, y), "flat"),
    ]);
    extrude(&outline, &Frame::WORLD, TOP, "d").unwrap()
}

fn arcs(body: &Brep, r: f64) -> [EdgeId; 2] {
    [r, -r].map(|y| edge_at(body, Vec3::new(0.0, y, TOP)).unwrap().0)
}

/// What a chamfer `d` wide of both arcs takes: it cuts `q − a` deep, where `a = R − d`. With
/// `s = √(q² − h²)`, `∫ q·acos(h/q) = q²/2·acos(h/q) − h·s/2` and
/// `∫ q²·acos(h/q) = q³/3·acos(h/q) − h/6·(q·s + h²·ln(q + s))`.
fn chamfer_takes(r: f64, h: [f64; 2], d: f64) -> f64 {
    let a = r - d;
    let poly = |q: f64| q.powi(3) / 3.0 - a * q * q / 2.0;
    let acos = |h: f64, q: f64| {
        let s = (q * q - h * h).sqrt();
        poly(q) * (h / q).acos() - h / 6.0 * (q * s + h * h * (q + s).ln()) + a * h * s / 2.0
    };
    let flats: f64 = h.iter().map(|&h| acos(h, r) - acos(h, h.max(a))).sum();
    2.0 * PI * (poly(r) - poly(a)) - 2.0 * flats
}

/// What a fillet of radius `f` of both arcs takes: it cuts `f − √(f² − (q − a)²)` deep, where
/// `a = R − f`, integrated by the midpoint rule.
fn fillet_takes(r: f64, h: [f64; 2], f: f64) -> f64 {
    const STEPS: usize = 200_000;
    let a = r - f;
    let dq = f / STEPS as f64;
    (0..STEPS)
        .map(|i| {
            let q = a + (i as f64 + 0.5) * dq;
            let flats: f64 = h.iter().map(|&h| 2.0 * (h / q).min(1.0).acos()).sum();
            let x = q - a;
            (f - (f * f - x * x).sqrt()) * q * (2.0 * PI - flats) * dq
        })
        .sum()
}

fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

fn under_its_end(out: springrep::Result<Brep>) {
    let Err(Error::InvalidInput(why)) = out else {
        panic!("{:?}", out.map(|b| volume(&b)));
    };
    assert_eq!(
        why,
        "a blend on a circle whose section runs on round it under the face it ends on"
    );
}

// Blended nearer the axis than a flat, both arcs make one ring, and each half of it ends on the
// other along the plane through the axis square to that flat. The section nearer the axis than
// the flat never reaches it, and the two arcs were refused together.
#[test]
fn a_chamfer_of_both_arcs_meets_inside_the_flats() {
    assert!((chamfer_takes(10.0, [9.75; 2], 1.5) - 65.072015).abs() <= 1e-6);
    for (h, d) in [
        ([9.75; 2], 0.5),
        ([9.75; 2], 1.5),
        ([9.75; 2], 3.0),
        ([9.75, 9.0], 1.5),
    ] {
        let body = double_d(10.0, h);
        let out = chamfer_edges(&body, &arcs(&body, 10.0), d, "c").unwrap();
        took(&body, &out, chamfer_takes(10.0, h, d));
    }
}

#[test]
fn a_fillet_of_both_arcs_meets_inside_the_flats() {
    let body = double_d(10.0, [9.75; 2]);
    let out = fillet_edges(&body, &arcs(&body, 10.0), 1.5, "f").unwrap();
    took(&body, &out, fillet_takes(10.0, [9.75; 2], 1.5));
}

// With one arc picked, the other stays sharp and nothing ends the chamfer inside the flats. A
// flat milled 1 down from the top leaves a shoulder under it within the chamfer's 1.5, which a
// ring run on past the flat would cut.
#[test]
fn a_chamfer_past_a_flat_with_no_arc_or_no_air_beyond_it_is_refused() {
    let body = double_d(10.0, [9.75; 2]);
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0)[..1], 1.5, "c"));
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for x in [9.75, -29.75] {
        let at = Frame::WORLD.translated(Vec3::new(x, -20.0, TOP - 1.0));
        let cut = block(&at, Vec3::new(20.0, 40.0, 2.0), "flat").unwrap();
        body = difference(&body, &cut).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));
}

// Past the flats the ring runs on only through air. A wall standing 0.1 clear of a flat, and a lug
// on a flat below where the chamfer meets it, keep all their material.
#[test]
fn a_chamfer_of_both_arcs_leaves_what_stands_past_the_flats() {
    let shaft = double_d(10.0, [9.75; 2]);
    let at = Frame::WORLD.translated(Vec3::new(-15.0, -15.0, -2.0));
    let base = block(&at, Vec3::new(30.0, 30.0, 2.0), "base").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(9.85, -5.0, -2.0));
    let wall = block(&at, Vec3::new(3.0, 10.0, TOP + 2.0), "wall").unwrap();
    let body = union(&union(&shaft, &base).unwrap(), &wall).unwrap();
    let out = chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c").unwrap();
    took(&body, &out, chamfer_takes(10.0, [9.75; 2], 1.5));
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.92, 0.0, TOP - 0.5)), Some(true));

    let shaft = double_d(10.0, [7.0; 2]);
    let at = Frame::WORLD.translated(Vec3::new(7.0, -2.0, 0.0));
    let lug = block(&at, Vec3::new(4.0, 4.0, TOP - 1.5), "lug").unwrap();
    let body = union(&shaft, &lug).unwrap();
    let out = chamfer_edges(&body, &arcs(&body, 10.0), 4.0, "c").unwrap();
    took(&body, &out, chamfer_takes(10.0, [7.0; 2], 4.0));
    let rays = Rays::new(&out).unwrap();
    assert_eq!(rays.holds(Vec3::new(9.5, 0.0, TOP - 2.0)), Some(true));
}

// Walls rising past the flats from the shaft's top hold material on the far side of the flats'
// plane, and a corner edge picked at one end of a flat ends the far arc there with it, not on the
// plane between the arcs. Either way the arcs do not make one ring, and each is refused as if
// alone.
#[test]
fn arcs_that_do_not_both_end_across_a_flat_into_air_are_refused() {
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for x in [9.75, -14.75] {
        let at = Frame::WORLD.translated(Vec3::new(x, -5.0, 0.0));
        let wall = block(&at, Vec3::new(5.0, 10.0, TOP + 6.0), "wall").unwrap();
        body = union(&body, &wall).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));

    let body = double_d(10.0, [9.75; 2]);
    let y = (10.0_f64 * 10.0 - 9.75 * 9.75).sqrt();
    let corner = edge_at(&body, Vec3::new(9.75, -y, TOP / 2.0)).unwrap().0;
    let [north, south] = arcs(&body, 10.0);
    under_its_end(chamfer_edges(&body, &[north, south, corner], 1.5, "c"));
}

// Flats milled down to the chamfer's depth from the top of a turned shaft meet its section only
// at their corners, and the chamfer takes what it takes between full flats; milled 0.001 short of
// it they leave a shoulder within the section, and it is refused. Either way, wherever the shaft
// is turned about its axis.
#[test]
fn flats_milled_to_the_chamfers_depth_take_it_wherever_the_shaft_is_turned() {
    let z = Vec3::new(0.27, -0.43, 0.86).unit().unwrap();
    for turn in [1.13_f64, 3.89] {
        let x = Vec3::new(turn.cos(), turn.sin(), 0.13);
        let frame = Frame::new(Vec3::new(13.7, -41.3, 27.1), z, x).unwrap();
        for depth in [1.5, 1.499] {
            let mut body = cylinder(&frame, 10.0, TOP, "s").unwrap();
            for x in [9.75, -29.75] {
                let at = frame.translated(frame.x * x + frame.y * -20.0 + frame.z * (TOP - depth));
                let cut = block(&at, Vec3::new(20.0, 40.0, 3.5), "flat").unwrap();
                body = difference(&body, &cut).unwrap();
            }
            let arcs = [10.0, -10.0].map(|y| {
                edge_at(&body, frame.to_world(Vec3::new(0.0, y, TOP)))
                    .unwrap()
                    .0
            });
            let out = chamfer_edges(&body, &arcs, 1.5, "c");
            if depth == 1.5 {
                took(&body, &out.unwrap(), chamfer_takes(10.0, [9.75; 2], 1.5));
            } else {
                under_its_end(out);
            }
        }
    }
}

// A flat milled 1 down leaves a shoulder within the chamfer's 1.5, and a slot cut in from the other
// flat ends on a wall on that flat's plane, facing the axis. The step the shoulder would leave on
// that plane joins the slot's wall, so it adds no face there, only area.
#[test]
fn a_shoulder_past_a_flat_beside_a_wall_on_its_plane_is_refused() {
    let mut body = cylinder(&Frame::WORLD, 10.0, TOP, "s").unwrap();
    for (at, size) in [
        (
            Vec3::new(-29.75, -20.0, -1.0),
            Vec3::new(20.0, 40.0, TOP + 2.0),
        ),
        (
            Vec3::new(9.75, -20.0, TOP - 1.0),
            Vec3::new(20.0, 40.0, 2.0),
        ),
        (Vec3::new(-12.0, -1.5, 5.0), Vec3::new(21.75, 3.0, 5.8)),
    ] {
        let cut = block(&Frame::WORLD.translated(at), size, "cut").unwrap();
        body = difference(&body, &cut).unwrap();
    }
    under_its_end(chamfer_edges(&body, &arcs(&body, 10.0), 1.5, "c"));
}

// One flat takes 0.5 off a shaft of radius 5, and a blend of the one arc left reaches nearer the
// axis than the flat. Its two ends make one ring, which runs round under the flat to meet itself.
// The arc was refused, since part of its section never reaches the flat it ends on.
#[test]
fn one_arc_meets_itself_across_a_d_shafts_flat() {
    let h = [4.5, 5.0];
    assert!((chamfer_takes(5.0, h, 1.0) - 13.483199).abs() <= 1e-6);
    assert!((fillet_takes(5.0, h, 1.0) - 5.776570).abs() <= 1e-6);
    let body = d_shaft(5.0, 4.5);
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    for d in [1.0, 2.5] {
        let out = chamfer_edges(&body, &[arc], d, "c").unwrap();
        took(&body, &out, chamfer_takes(5.0, h, d));
    }
    let out = fillet_edges(&body, &[arc], 1.0, "f").unwrap();
    took(&body, &out, fillet_takes(5.0, h, 1.0));
}

// A flat milled 1 down leaves a shoulder under it within the chamfer's 1.5, which the ring would
// cut.
#[test]
fn one_arc_past_a_shoulder_under_its_flat_is_refused() {
    let shaft = cylinder(&Frame::WORLD, 5.0, TOP, "s").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(4.5, -10.0, TOP - 1.0));
    let cut = block(&at, Vec3::new(10.0, 20.0, 2.0), "flat").unwrap();
    let body = difference(&shaft, &cut).unwrap();
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    under_its_end(chamfer_edges(&body, &[arc], 1.5, "c"));
}

// A blend 5 wide reaches the axis, where its ring has no hole to close round, and is not built.
#[test]
fn one_arc_reaching_the_axis_is_unsupported() {
    let body = d_shaft(5.0, 4.5);
    let arc = edge_at(&body, Vec3::new(-5.0, 0.0, TOP)).unwrap().0;
    for out in [
        chamfer_edges(&body, &[arc], 5.0, "c"),
        fillet_edges(&body, &[arc], 5.0, "f"),
    ] {
        let Err(Error::Unsupported(why)) = out else {
            panic!("{:?}", out.map(|b| volume(&b)));
        };
        assert_eq!(
            why,
            "a blend reaching its circular edge's axis that ends on another face"
        );
    }
}
