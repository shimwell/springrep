//! Imprints of parts modelled separately, whose faces meant to touch each carry their own fit of
//! the shape they share, within a contact tolerance, against closed forms and figures the tests
//! derive from the exact shapes the fits are fitted to.

use std::f64::consts::{PI, TAU};

use springrep::{
    Error,
    boolean::{Glue, Imprinted, difference_all, imprint, imprint_within},
    check,
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, slab},
    profile::{NamedSegment, Profile, Segment},
    sweep::{extrude, revolve},
    topo::Brep,
};

/// How far the wave's parts are extruded.
const DEPTH: f64 = 50.0;
/// The contact tolerance the fits of the wave lie within.
const TOLERANCE: f64 = 1e-3;

/// The wave the parts' faces are fitted to, a sine of amplitude 10 and wavelength 100.
fn wave_y(x: f64) -> f64 {
    10.0 * (TAU * x / 100.0).sin()
}

fn wave_slope(x: f64) -> f64 {
    10.0 * TAU / 100.0 * (TAU * x / 100.0).cos()
}

/// The spline through `n` evenly spaced points of `f` over `[x0, x1]`.
fn fit(f: impl Fn(f64) -> f64, n: usize, x0: f64, x1: f64) -> BSpline {
    let points: Vec<Vec3> = (0..n)
        .map(|i| {
            let x = x0 + (x1 - x0) * i as f64 / (n - 1) as f64;
            Vec3::new(x, f(x), 0.0)
        })
        .collect();
    BSpline::interpolate(&points).unwrap()
}

/// The profile under the wave over `[0, 100]`, down to y = -30, its top the fit through `n` of
/// the wave's points, and the profile over it from `x0` to `x1`, up to y = 30, its bottom the fit
/// through `m`.
fn wave_profiles(n: usize, m: usize, x0: f64, x1: f64) -> (Profile, Profile) {
    let lower = Profile::outline(vec![
        NamedSegment::line(Vec2::new(0.0, -30.0), Vec2::new(100.0, -30.0), "base"),
        NamedSegment::line(
            Vec2::new(100.0, -30.0),
            Vec2::new(100.0, wave_y(100.0)),
            "right",
        ),
        NamedSegment::new(
            Segment::Spline {
                curve: fit(wave_y, n, 0.0, 100.0),
                reversed: true,
            },
            "top",
        ),
        NamedSegment::line(Vec2::new(0.0, wave_y(0.0)), Vec2::new(0.0, -30.0), "left"),
    ]);
    let upper = Profile::outline(vec![
        NamedSegment::new(
            Segment::Spline {
                curve: fit(wave_y, m, x0, x1),
                reversed: false,
            },
            "bottom",
        ),
        NamedSegment::line(Vec2::new(x1, wave_y(x1)), Vec2::new(x1, 30.0), "right"),
        NamedSegment::line(Vec2::new(x1, 30.0), Vec2::new(x0, 30.0), "top"),
        NamedSegment::line(Vec2::new(x0, 30.0), Vec2::new(x0, wave_y(x0)), "left"),
    ]);
    (lower, upper)
}

/// The two wave profiles extruded `DEPTH` along z.
fn wave_blocks(n: usize, m: usize, x0: f64, x1: f64) -> [Brep; 2] {
    let (lower, upper) = wave_profiles(n, m, x0, x1);
    [
        extrude(&lower, &Frame::WORLD, DEPTH, "lower").unwrap(),
        extrude(&upper, &Frame::WORLD, DEPTH, "upper").unwrap(),
    ]
}

/// `∫ g(x) ds` along the graph of `f` (slope `df`) over `[x0, x1]`, by Simpson's rule.
fn along(
    f: impl Fn(f64) -> f64,
    df: impl Fn(f64) -> f64,
    g: impl Fn(f64, f64) -> f64,
    x0: f64,
    x1: f64,
) -> f64 {
    let n = 4000;
    let h = (x1 - x0) / n as f64;
    let at = |x: f64| g(x, f(x)) * (1.0 + df(x) * df(x)).sqrt();
    let inner: f64 = (1..n)
        .map(|k| {
            let w = if k % 2 == 1 { 4.0 } else { 2.0 };
            w * at(x0 + h * k as f64)
        })
        .sum();
    h / 3.0 * (at(x0) + inner + at(x1))
}

fn close_to(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{got} vs {want}, off by {:.2e}",
        (got - want).abs() / want.abs()
    );
}

/// Checks each part of `out`, imprinted from `inputs` within `tolerance`: it is valid, each face
/// comes from an input face with that face's names, and its volume is its input's, give or take
/// the tolerance over its whole area. Imprinting the parts again, without a tolerance, finds the
/// same contacts and changes no face: their faces lie on one surface. Gives the contacts' total
/// area, each contact's two faces having the same area.
fn verify(inputs: &[&Brep], out: &Imprinted, tolerance: f64) -> f64 {
    assert_eq!(out.parts.len(), inputs.len());
    for (i, b) in out.parts.iter().enumerate() {
        assert!(check::check(b).is_empty(), "{:?}", check::check(b));
        assert_eq!(out.sources[i].len(), b.face_count());
        for f in b.face_ids() {
            let source = inputs[i].face(out.sources[i][f.index()]);
            assert_eq!(b.face(f).names, source.names);
        }
        let moved = (measure::volume(b) - measure::volume(inputs[i])).abs();
        assert!(moved <= tolerance * measure::area(inputs[i]), "{moved}");
    }
    let mut shared = 0.0;
    for c in &out.contacts {
        let a = measure::face_area(&out.parts[c.a.0], c.a.1);
        close_to(measure::face_area(&out.parts[c.b.0], c.b.1), a, 1e-9);
        shared += a;
    }
    let parts: Vec<&Brep> = out.parts.iter().collect();
    let again = imprint(&parts, Glue::Partial).unwrap();
    assert_eq!(again.contacts.len(), out.contacts.len());
    for (a, b) in again.parts.iter().zip(&out.parts) {
        assert_eq!(a.face_count(), b.face_count());
    }
    shared
}

/// The wave's fits through 300 and 301, 60 and 61, 30 and 31, and 100 and 51 points lie from
/// 9e-9 to 1.3e-4 apart, each pair within the tolerance: the two blocks meet over the whole
/// wave, as long as the wave is and as deep as the blocks.
#[test]
fn fits_of_one_wave_within_the_tolerance_meet_over_all_of_it() {
    let want = DEPTH * along(wave_y, wave_slope, |_, _| 1.0, 0.0, 100.0);
    for (n, m) in [(300, 301), (60, 61), (30, 31), (100, 51)] {
        let parts = wave_blocks(n, m, 0.0, 100.0);
        let refs: Vec<&Brep> = parts.iter().collect();
        for glue in [Glue::Partial, Glue::Full] {
            let out = imprint_within(&refs, glue, TOLERANCE).unwrap();
            assert_eq!(out.contacts.len(), 1, "{n} and {m} points");
            close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
        }
    }
}

/// A block over part of the wave, or overhanging it at either end or both, meets the block under
/// it over the stretch of the wave both span: the face that runs on past the other's end is cut
/// where the other ends.
#[test]
fn a_block_over_part_of_the_wave_meets_over_the_stretch_both_span() {
    for (x0, x1) in [(20.0, 80.0), (50.0, 150.0), (-50.0, 50.0), (-50.0, 150.0)] {
        let parts = wave_blocks(60, 61, x0, x1);
        let refs: Vec<&Brep> = parts.iter().collect();
        let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
        assert_eq!(out.contacts.len(), 1, "over [{x0}, {x1}]");
        let (a, b) = (x0.max(0.0), x1.min(100.0));
        let want = DEPTH * along(wave_y, wave_slope, |_, _| 1.0, a, b);
        close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
    }
}

/// The wave profiles turned half a turn about the line x = -200 along y: by Pappus, the contact
/// is the wave's moment about the axis, `∫ (x + 200) ds`, times the angle turned.
#[test]
fn half_turns_of_the_wave_meet_over_the_stretch_both_span() {
    let axis = Point3::new(-200.0, 0.0, 0.0);
    for (x0, x1) in [(0.0, 100.0), (20.0, 80.0), (50.0, 150.0)] {
        let (lower, upper) = wave_profiles(60, 61, x0, x1);
        let parts = [
            revolve(&lower, &Frame::WORLD, axis, Vec3::Y, PI, "lower").unwrap(),
            revolve(&upper, &Frame::WORLD, axis, Vec3::Y, PI, "upper").unwrap(),
        ];
        let refs: Vec<&Brep> = parts.iter().collect();
        let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
        assert_eq!(out.contacts.len(), 1, "over [{x0}, {x1}]");
        let (a, b) = (x0.max(0.0), x1.min(100.0));
        let want = PI * along(wave_y, wave_slope, |x, _| x + 200.0, a, b);
        close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
    }
}

/// A part whose top is a flat run on into a quarter-turn arc of radius 100, tangent at x = 50,
/// two faces, and over it a part whose bottom is one fit of both from x = 0 to 100. The fit's
/// face is cut where the flat face meets the arc, and the mate's faces where the fit's face ends:
/// two contacts, over 50 of the flat and the arc's first 100·asin(1/2), each as deep as the parts.
#[test]
fn a_face_fitted_over_two_faces_of_its_mate_meets_each() {
    let r = 100.0;
    let top = |x: f64| {
        if x <= 50.0 {
            0.0
        } else {
            (r * r - (x - 50.0) * (x - 50.0)).sqrt() - r
        }
    };
    let (end_x, end_y) = (50.0 + r * (PI / 3.0).sin(), r * (PI / 3.0).cos() - r);
    let lower = Profile::outline(vec![
        NamedSegment::line(Vec2::new(-50.0, -150.0), Vec2::new(end_x, -150.0), "base"),
        NamedSegment::line(Vec2::new(end_x, -150.0), Vec2::new(end_x, end_y), "right"),
        NamedSegment::arc(Vec2::new(50.0, -r), r, PI / 6.0, PI / 3.0, "arc"),
        NamedSegment::line(Vec2::new(50.0, 0.0), Vec2::new(-50.0, 0.0), "flat"),
        NamedSegment::line(Vec2::new(-50.0, 0.0), Vec2::new(-50.0, -150.0), "left"),
    ]);
    let upper = Profile::outline(vec![
        NamedSegment::new(
            Segment::Spline {
                curve: fit(top, 1001, 0.0, 100.0),
                reversed: false,
            },
            "bottom",
        ),
        NamedSegment::line(
            Vec2::new(100.0, top(100.0)),
            Vec2::new(100.0, 60.0),
            "right",
        ),
        NamedSegment::line(Vec2::new(100.0, 60.0), Vec2::new(0.0, 60.0), "top"),
        NamedSegment::line(Vec2::new(0.0, 60.0), Vec2::new(0.0, 0.0), "left"),
    ]);
    let parts = [
        extrude(&lower, &Frame::WORLD, DEPTH, "lower").unwrap(),
        extrude(&upper, &Frame::WORLD, DEPTH, "upper").unwrap(),
    ];
    let refs: Vec<&Brep> = parts.iter().collect();
    let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
    assert_eq!(out.contacts.len(), 2);
    let want = DEPTH * (50.0 + r * (0.5f64).asin());
    close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
}

/// Two blocks, one on the other but 2e-5 above it and overhanging it by 2 along x and y: within
/// a tolerance of 1e-4 the 8 by 8 that both cover is a contact; within 1e-5, or without a
/// tolerance, they do not meet.
#[test]
fn parallel_faces_within_the_tolerance_meet_over_what_both_cover() {
    let gap = 2e-5;
    let below = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "below").unwrap();
    let at = Frame::new(Vec3::new(2.0, 2.0, 10.0 + gap), Vec3::Z, Vec3::X).unwrap();
    let above = block(&at, Vec3::new(10.0, 10.0, 5.0), "above").unwrap();
    let refs = [&below, &above];
    let out = imprint_within(&refs, Glue::Partial, 1e-4).unwrap();
    assert_eq!(out.contacts.len(), 1);
    close_to(verify(&refs, &out, 1e-4), 64.0, 1e-12);
    for out in [
        imprint_within(&refs, Glue::Partial, 1e-5).unwrap(),
        imprint(&refs, Glue::Partial).unwrap(),
    ] {
        assert!(out.contacts.is_empty());
    }
}

/// A block 100 wide whose underside is a bicubic spline, flat but for a bump of the given height,
/// 4 wide, at its middle: one coefficient off the rest, over uniform knots 1 apart, whose basis
/// function is (2/3)² there.
fn bumped(height: f64) -> Brep {
    let knots = [
        0.0, 0.0, 0.0, 0.0, 0.48, 0.49, 0.5, 0.51, 0.52, 1.0, 1.0, 1.0, 1.0,
    ];
    let mut heights = vec![vec![50.0; 9]; 9];
    heights[4][4] -= height * 9.0 / 4.0;
    let down = Frame::new(Vec3::new(0.0, 100.0, 50.0), -Vec3::Z, Vec3::X).unwrap();
    slab(&down, [100.0; 2], (&knots, &knots), &heights, "bumped").unwrap()
}

/// A face with a bump higher than the tolerance is not laid on its flat mate, which would take
/// the bump away, however narrow the bump is and whichever part comes first. One a hundredth
/// lower than the tolerance is: the bound over the face is no looser than that.
#[test]
fn a_face_with_a_narrow_bump_past_the_tolerance_is_refused() {
    let flat = block_at([0.0, 0.0, -50.0], [100.0, 100.0, 50.0], "flat");
    for height in [1.0, -1.0, 1.01 * TOLERANCE, -1.01 * TOLERANCE] {
        let bumped = bumped(height);
        for refs in [[&flat, &bumped], [&bumped, &flat]] {
            let err = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap_err();
            assert!(matches!(err, Error::Unsupported(_)), "{height}: {err}");
        }
    }
    for height in [0.99 * TOLERANCE, -0.99 * TOLERANCE] {
        let bumped = bumped(height);
        for refs in [[&flat, &bumped], [&bumped, &flat]] {
            let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
            assert_eq!(out.contacts.len(), 1);
            close_to(verify(&refs, &out, TOLERANCE), 1e4, 1e-6);
        }
    }
}

/// Two blocks that meet along a face waved along both its sides, each a bicubic spline of its own
/// with control points on the wave, over 40 and 41 spans. A spline so made stands off the wave by
/// about h²/6 of its second derivatives for spans h, at most 0.0083 here and to the same side in
/// both: with a tolerance of 0.01 they meet over all of it.
#[test]
fn two_fits_of_a_face_curved_both_ways_meet_over_all_of_it() {
    let wave = |x: f64, y: f64| 50.0 + (TAU * x).sin() * (TAU * y).cos();
    let part = |spans: usize, up: bool| {
        let mut knots = vec![0.0; 3];
        knots.extend((0..=spans).map(|k| k as f64 / spans as f64));
        knots.extend([1.0; 3]);
        // Each control point stands over the mean of its three inner knots.
        let at: Vec<f64> = knots
            .windows(3)
            .skip(1)
            .map(|k| k.iter().sum::<f64>() / 3.0)
            .collect();
        let n = spans + 3;
        let heights: Vec<Vec<f64>> = at[..n]
            .iter()
            .map(|&x| {
                let height = |y: f64| {
                    if up {
                        wave(x, y)
                    } else {
                        100.0 - wave(x, 1.0 - y)
                    }
                };
                at[..n].iter().map(|&y| height(y)).collect()
            })
            .collect();
        let frame = if up {
            Frame::WORLD
        } else {
            Frame::new(Vec3::new(0.0, 100.0, 100.0), -Vec3::Z, Vec3::X).unwrap()
        };
        slab(&frame, [100.0; 2], (&knots, &knots), &heights, "part").unwrap()
    };
    let (below, above) = (part(40, true), part(41, false));
    for refs in [[&below, &above], [&above, &below]] {
        let out = imprint_within(&refs, Glue::Partial, 0.01).unwrap();
        assert_eq!(out.contacts.len(), 1);
        // Each side's face has the area its own spline has, to within the gap between them.
        let area = |b: &Brep| {
            let curved = |f: &springrep::topo::FaceId| b.face(*f).surface.kind() == "nurbs";
            measure::face_area(b, b.face_ids().find(curved).unwrap())
        };
        close_to(verify(&refs, &out, 0.01), area(&below), 1e-4);
    }
}

/// Two blocks 100 wide, one 1e-5 above the other and overhanging it so that they overlap by a strip
/// along one side: the strip is a contact however it falls between the samples of the faces, along
/// either of their sides, and whichever part comes first.
#[test]
fn blocks_overlapping_by_a_narrow_strip_meet_over_it() {
    let below = block_at([0.0, 0.0, -100.0], [100.0; 3], "below");
    for width in [6.0, 5.0, 1.0, 0.1] {
        for at in [
            [100.0 - width, 0.0, 1e-5],
            [0.0, 100.0 - width, 1e-5],
            [100.0 - width, 30.0, 1e-5],
        ] {
            let above = block_at(at, [100.0; 3], "above");
            for refs in [[&below, &above], [&above, &below]] {
                let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
                assert_eq!(out.contacts.len(), 1, "{width} wide, at {at:?}");
                let want = (100.0 - at[0]) * (100.0 - at[1]);
                close_to(verify(&refs, &out, TOLERANCE), want, 1e-9);
            }
        }
    }
}

/// A pin standing 1e-5 over a square plate, its foot running past one side by little or by half, so
/// that its rim crosses that side twice, close together beside the lengths of the two: the contact
/// is the disc's segment over the plate, whichever part comes first.
#[test]
fn a_pin_over_the_side_of_a_plate_meets_it_whichever_comes_first() {
    for (side, radius, at) in [
        (100.0, 5.6139, [104.7440, 70.4894]),
        (100.0, 4.2071, [38.0092, 95.8794]),
        (1000.0, 10.0, [1000.0, 500.0]),
        (1000.0, 10.0, [500.0, 1000.0]),
        (1000.0, 10.0, [0.0, 500.0]),
        (1000.0, 10.0, [500.0, 0.0]),
    ] {
        let plate = block_at([0.0, 0.0, -10.0], [side, side, 10.0], "plate");
        let foot = Frame::new(Vec3::new(at[0], at[1], 1e-5), Vec3::Z, Vec3::X).unwrap();
        let pin = cylinder(&foot, radius, 20.0, "pin").unwrap();
        // How far the centre lies inside the nearest side.
        let d: f64 = [at[0], at[1], side - at[0], side - at[1]]
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        let want = radius * radius * (-d / radius).acos() + d * (radius * radius - d * d).sqrt();
        for refs in [[&plate, &pin], [&pin, &plate]] {
            let out = imprint_within(&refs, Glue::Partial, TOLERANCE)
                .unwrap_or_else(|e| panic!("radius {radius} at {at:?}: {e}"));
            assert_eq!(out.contacts.len(), 1, "radius {radius} at {at:?}");
            close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
        }
    }
}

/// A block of the given size with its least corner at `at`.
fn block_at(at: [f64; 3], size: [f64; 3], name: &str) -> Brep {
    let frame = Frame::new(Vec3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    block(&frame, Vec3::new(size[0], size[1], size[2]), name).unwrap()
}

/// The parts of the pairs in contact, by name rather than by index, in order.
fn meetings(names: &[&'static str], out: &Imprinted) -> Vec<(&'static str, &'static str)> {
    let mut pairs: Vec<_> = out
        .contacts
        .iter()
        .map(|c| {
            let (a, b) = (names[c.a.0], names[c.b.0]);
            if a < b { (a, b) } else { (b, a) }
        })
        .collect();
    pairs.sort_unstable();
    pairs
}

/// A slab over two blocks side by side, whose tops lie at heights `left` and `right` from its
/// underside, meets both over their whole tops of 10 by 10, whichever order the parts come in.
/// So it does where one top is on the underside exactly, a contact that laying the slab on the
/// other alone would lose, and where the tops are within the tolerance of the slab but not of each
/// other. No edge takes more than the tolerance and the quarter over it.
#[test]
fn a_slab_over_two_blocks_meets_both_in_every_order() {
    for (left, right) in [(0.0, 1e-4), (-2e-5, -1e-5), (0.9e-3, -0.9e-3)] {
        let parts = [
            ("left", block_at([0.0, 0.0, left - 10.0], [10.0; 3], "left")),
            (
                "right",
                block_at([10.5, 0.0, right - 10.0], [10.0; 3], "right"),
            ),
            ("slab", block_at([0.0, 0.0, 0.0], [20.5, 10.0, 5.0], "slab")),
        ];
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let names = order.map(|i| parts[i].0);
            let refs = order.map(|i| &parts[i].1);
            let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
            assert_eq!(
                meetings(&names, &out),
                [("left", "slab"), ("right", "slab")],
                "{names:?}, tops at {left} and {right}"
            );
            close_to(verify(&refs, &out, TOLERANCE), 200.0, 1e-12);
            for b in &out.parts {
                for e in b.edge_ids() {
                    assert!(b.edge_tolerance(e) <= 1.25 * TOLERANCE + 1e-7);
                }
            }
        }
    }
}

/// Two blocks under two, each a little apart in height from the next, the second of each row over
/// or under the joint of the other row: three contacts in a chain, all on one surface, the faces
/// of one contact on either side of it. They are found whichever order the parts come in.
#[test]
fn faces_that_touch_in_a_chain_within_the_tolerance_meet_in_every_order() {
    let gap = 1e-4;
    let parts = [
        ("a", block_at([0.0, 0.0, -10.0], [10.0; 3], "a")),
        (
            "b",
            block_at([0.0, 0.0, -gap / 2.0], [20.0, 10.0, 10.0], "b"),
        ),
        (
            "c",
            block_at([10.5, 0.0, -10.0 - gap], [19.5, 10.0, 10.0], "c"),
        ),
        ("d", block_at([20.5, 0.0, 0.0], [9.5, 10.0, 10.0], "d")),
    ];
    // Lengths along x of a on b, b on c and c on d, each 10 deep.
    let want = 10.0 * (10.0 + 9.5 + 9.5);
    let mut orders = 0;
    for code in 0..256usize {
        let order = [code % 4, code / 4 % 4, code / 16 % 4, code / 64];
        if (0..4).any(|i| !order.contains(&i)) {
            continue;
        }
        orders += 1;
        let names = order.map(|i| parts[i].0);
        let refs = order.map(|i| &parts[i].1);
        let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
        assert_eq!(
            meetings(&names, &out),
            [("a", "b"), ("b", "c"), ("c", "d")],
            "{names:?}"
        );
        close_to(verify(&refs, &out, TOLERANCE), want, 1e-12);
    }
    assert_eq!(orders, 24);
}

/// Four blocks whose faces each lie within the tolerance of the next, but every one further than it
/// from some other: no one surface holds them all, which is refused rather than moving a face
/// further than the tolerance.
#[test]
fn faces_that_touch_in_a_chain_longer_than_the_tolerance_are_refused() {
    let parts = [
        block_at([0.0, 0.0, -10.0], [10.0; 3], "first"),
        block_at([5.0, 0.0, 0.9e-3], [10.0; 3], "second"),
        block_at([10.5, 0.0, 1.8e-3 - 10.0], [10.0; 3], "third"),
        block_at([15.5, 0.0, 2.7e-3], [10.0; 3], "fourth"),
    ];
    let refs: Vec<&Brep> = parts.iter().collect();
    let err = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap_err();
    assert!(matches!(err, Error::Unsupported(_)), "{err}");
}

/// The wave's blocks staggered along the wave and in depth: the corner of each that lies on the
/// other, or the end of one within the other's sides, is cut out along both its sides.
#[test]
fn blocks_staggered_both_ways_meet_over_the_corner_both_cover() {
    let (lower, upper) = wave_profiles(60, 61, 50.0, 150.0);
    let below = extrude(&lower, &Frame::WORLD, DEPTH, "lower").unwrap();
    // The upper block's depths from and to, the lower's being 0 to 50.
    for (z0, z1) in [
        (0.0, 40.0),
        (10.0, 60.0),
        (-10.0, 40.0),
        (10.0, 40.0),
        (-10.0, 60.0),
    ] {
        let at = Frame::new(Vec3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X).unwrap();
        let above = extrude(&upper, &at, z1 - z0, "upper").unwrap();
        let depth = z1.min(DEPTH) - z0.max(0.0);
        let want = depth * along(wave_y, wave_slope, |_, _| 1.0, 50.0, 100.0);
        for refs in [[&below, &above], [&above, &below]] {
            let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
            assert_eq!(out.contacts.len(), 1, "depths {z0} to {z1}");
            close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
        }
    }
}

/// The lower wave block with two notches 10 wide cut 20 deep into one side of it: the upper
/// block's side, 10 into the notched depth and past an end of the wave, crosses the notches, and
/// is no part of a cut there.
#[test]
fn a_cut_across_a_notched_face_keeps_out_of_the_notches() {
    let (lower, upper) = wave_profiles(60, 61, 50.0, 150.0);
    let whole = extrude(&lower, &Frame::WORLD, DEPTH, "lower").unwrap();
    let notches = [60.0, 80.0].map(|x| block_at([x, -40.0, -5.0], [10.0, 80.0, 25.0], "notch"));
    let below = difference_all(&whole, &[&notches[0], &notches[1]]).unwrap();
    let at = Frame::new(Vec3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let above = extrude(&upper, &at, DEPTH, "upper").unwrap();
    let length = |x0, x1| along(wave_y, wave_slope, |_, _| 1.0, x0, x1);
    let want = 40.0 * length(50.0, 100.0) - 10.0 * (length(60.0, 70.0) + length(80.0, 90.0));
    for refs in [[&below, &above], [&above, &below]] {
        let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
        close_to(verify(&refs, &out, TOLERANCE), want, 1e-6);
    }
}

/// A pin in a half-round groove 1e-4 wider: the pin's side has a seam and cannot be laid, so the
/// groove's is, whichever part comes first. They meet over half the pin's side.
#[test]
fn a_face_without_a_seam_is_laid_on_one_with_a_seam() {
    let r = 5.0001;
    let groove = Profile::outline(vec![
        NamedSegment::arc(Vec2::new(0.0, 0.0), r, PI, -PI, "groove"),
        NamedSegment::line(Vec2::new(r, 0.0), Vec2::new(20.0, 0.0), "right rim"),
        NamedSegment::line(Vec2::new(20.0, 0.0), Vec2::new(20.0, 20.0), "right"),
        NamedSegment::line(Vec2::new(20.0, 20.0), Vec2::new(-20.0, 20.0), "top"),
        NamedSegment::line(Vec2::new(-20.0, 20.0), Vec2::new(-20.0, 0.0), "left"),
        NamedSegment::line(Vec2::new(-20.0, 0.0), Vec2::new(-r, 0.0), "left rim"),
    ]);
    let groove = extrude(&groove, &Frame::WORLD, 20.0, "groove").unwrap();
    let pin = cylinder(&Frame::WORLD, 5.0, 20.0, "pin").unwrap();
    for refs in [[&groove, &pin], [&pin, &groove]] {
        let out = imprint_within(&refs, Glue::Partial, TOLERANCE).unwrap();
        assert_eq!(out.contacts.len(), 1);
        // The groove's rims lie 1e-4 out from the pin along a radius: on it at the same angle.
        close_to(verify(&refs, &out, TOLERANCE), PI * 5.0 * 20.0, 1e-9);
    }
}

/// Under [`Glue::Full`] faces that lie on each other over part of each are no contact, and are not
/// cut or moved.
#[test]
fn glue_full_cuts_no_face_within_a_tolerance() {
    let parts = wave_blocks(60, 61, 50.0, 150.0);
    let refs: Vec<&Brep> = parts.iter().collect();
    let out = imprint_within(&refs, Glue::Full, TOLERANCE).unwrap();
    assert!(out.contacts.is_empty());
    assert_eq!(out.parts, parts);
}

/// Parts that already share their surfaces where they touch, and a tolerance at or below the
/// modelling tolerance, imprint as without a tolerance: the same faces and contacts.
#[test]
fn parts_already_on_one_surface_imprint_as_without_a_tolerance() {
    let base = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "base").unwrap();
    let at = Frame::new(Vec3::new(2.5, 2.5, 10.0), Vec3::Z, Vec3::X).unwrap();
    let seat = block(&at, Vec3::new(5.0, 5.0, 5.0), "seat").unwrap();
    let blocks = [base, seat];
    let waves = wave_blocks(60, 60, 0.0, 100.0);
    for parts in [&blocks, &waves] {
        let refs: Vec<&Brep> = parts.iter().collect();
        let exact = imprint(&refs, Glue::Partial).unwrap();
        assert_eq!(exact.contacts.len(), 1);
        for tolerance in [0.0, 1e-7, TOLERANCE] {
            let out = imprint_within(&refs, Glue::Partial, tolerance).unwrap();
            assert_eq!(out.contacts.len(), exact.contacts.len());
            assert_eq!(out.sources, exact.sources);
            for (a, b) in out.parts.iter().zip(&exact.parts) {
                assert_eq!(a.face_count(), b.face_count());
                close_to(measure::volume(a), measure::volume(b), 1e-12);
            }
        }
    }
}

/// Fits through 30 and 31 points of the wave lie up to 1.3e-4 apart: within 1e-5 of each other
/// over part of what they share and not the rest, with no edge across either, which is refused.
#[test]
fn faces_within_the_tolerance_over_only_part_of_what_they_share_are_refused() {
    let parts = wave_blocks(30, 31, 0.0, 100.0);
    let refs: Vec<&Brep> = parts.iter().collect();
    let err = imprint_within(&refs, Glue::Partial, 1e-5).unwrap_err();
    assert!(matches!(err, Error::Unsupported(_)), "{err}");
}

/// A contact tolerance allows overlaps up to it, which the test for shared material would find,
/// and is a finite distance at least zero.
#[test]
fn a_contact_tolerance_needs_glue_and_a_finite_distance() {
    let parts = wave_blocks(60, 61, 0.0, 100.0);
    let refs: Vec<&Brep> = parts.iter().collect();
    for (glue, tolerance) in [
        (Glue::Off, TOLERANCE),
        (Glue::Partial, -TOLERANCE),
        (Glue::Partial, f64::NAN),
        (Glue::Partial, f64::INFINITY),
    ] {
        let err = imprint_within(&refs, glue, tolerance).unwrap_err();
        assert!(matches!(err, Error::InvalidInput(_)), "{err}");
    }
}
