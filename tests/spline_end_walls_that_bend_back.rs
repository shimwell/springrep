//! A plate 4 thick whose top front rim, a straight edge along y = 0 drawn as a quadratic Bézier,
//! ends at x = e on a wall drawn as the cubic y = w(x) = c − x²(1 + 0.4x), with the plate above it
//! in plan, and a fillet of 1 on that rim. The round fits in 0 ≤ y ≤ 1 and 3 ≤ z ≤ 4. Its top
//! contact, y = 1, reaches the wall where w = 1, and from there the wall stands past the whole
//! strip up to its peak at x = 0. Beyond the peak the wall falls back, and where it comes below
//! y = 1 again before the plate's back, the plate there lies past a gap from the rim. Rounding it
//! would start the round again away from the picked edge.
//!
//! Where the round is built, it takes the unit square less a quarter disc from x = e to the right
//! end x = 6, and towards the wall, where its section is cut at y = w, the part of that above the
//! wall: `u − (u√(1 − u²) + asin u)/2` with `u = 1 − w`.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::fillet_edges,
    check,
    math::{Frame, Point3, Vec2},
    measure,
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

fn wall(c: f64, x: f64) -> f64 {
    c - x * x * (1.0 + 0.4 * x)
}

/// Where `wall(c, x)` is `y`, on 0 < x < 2, by bisection: the wall falls all along there.
fn wall_at(c: f64, y: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 2.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if wall(c, mid) > y {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The plate with its wall's peak `c` above the rim and its back at x = `back`. Where `stepped`,
/// its right end runs on 2 further in front of the rim's end, from y = −2 to 2, so the rim ends
/// there in a concave corner.
fn plate(c: f64, back: f64, stepped: bool) -> Brep {
    let end = wall_at(c, 0.0);
    let (a, b) = (Vec2::new(end, 0.0), Vec2::new(6.0, 0.0));
    let (rear, e) = (Vec2::new(back, 2.0), Vec2::new(back, wall(c, back)));
    let tangent = |x: f64| Vec2::new(1.0, -2.0 * x - 1.2 * x * x) * ((end - back) / 3.0);
    let bezier = |ctrl: Vec<Vec2>| Segment::Bezier {
        weights: vec![1.0; ctrl.len()],
        ctrl,
    };
    let mut corners = vec![b];
    if stepped {
        corners.extend([
            Vec2::new(6.0, -2.0),
            Vec2::new(8.0, -2.0),
            Vec2::new(8.0, 2.0),
        ]);
    } else {
        corners.push(Vec2::new(6.0, 2.0));
    }
    corners.push(rear);
    let mut segments = vec![NamedSegment::new(
        bezier(vec![a, a + (b - a) * 0.51, b]),
        "front",
    )];
    for (k, pair) in corners.windows(2).enumerate() {
        segments.push(NamedSegment::line(pair[0], pair[1], &format!("right_{k}")));
    }
    segments.push(NamedSegment::line(rear, e, "back"));
    segments.push(NamedSegment::new(
        bezier(vec![e, e + tangent(back), a - tangent(end), a]),
        "wall",
    ));
    let outline = Profile::outline(segments);
    extrude(&outline, &Frame::WORLD, 4.0, "p").unwrap()
}

fn round_rim(body: &Brep) -> Result<Brep, Error> {
    let (rim, off) = measure::edge_at(body, Point3::new(3.0, 0.0, 4.0)).unwrap();
    assert!(off <= 1e-9);
    fillet_edges(body, &[rim], 1.0, "f")
}

/// Composite Simpson's rule over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 20_000;
    let h = (b - a) / N as f64;
    let inner: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// The plate's volume less the round's.
fn rounded_volume(c: f64, back: f64) -> f64 {
    let end = wall_at(c, 0.0);
    let under = |x: f64| c * x - x.powi(3) / 3.0 - 0.1 * x.powi(4);
    let plate = 4.0 * (2.0 * (6.0 - back) - (under(end) - under(back)));
    let cut = |x: f64| {
        let u = 1.0 - wall(c, x);
        u - 0.5 * (u * (1.0 - u * u).sqrt() + u.asin())
    };
    let round = (1.0 - PI / 4.0) * (6.0 - end) + simpson(cut, wall_at(c, 1.0), end);
    plate - round
}

#[test]
fn a_fillet_stops_at_its_spline_end_wall_short_of_a_gap_past_which_the_wall_comes_back() {
    // With the peak 0.005 above the round's top, the gap runs from x = 0.06974 to −0.07175, and
    // the wall is back at y = 0.83895 at x = −0.45. With 0.0001, it is about 0.02 wide. The round
    // stops where its top contact first meets the wall and leaves the plate past the gap as it
    // is, taking its section. Stepped, the rim's other end is a concave corner, which another way
    // of rolling the round takes, and the plate holds the step's 2 by 4 more, 4 thick.
    for c in [1.005, 1.0001] {
        for stepped in [false, true] {
            let out = round_rim(&plate(c, -0.5, stepped))
                .unwrap_or_else(|e| panic!("{c}, {stepped}: {e}"));
            assert!(check::check(&out).is_empty());
            let want = rounded_volume(c, -0.5) + if stepped { 32.0 } else { 0.0 };
            let got = measure::volume(&out);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "{c}, {stepped}: {got} {want}"
            );
        }
    }
}

#[test]
fn a_fillet_that_stops_at_its_spline_end_wall_takes_its_section() {
    // The plate's back cut off at x = −0.05, short of where the wall comes back across the strip,
    // and a peak 0.02 above the round's top, whose wall comes back across it from x = −0.14573.
    for (c, back) in [(1.005, -0.05), (1.02, -0.5)] {
        let out = round_rim(&plate(c, back, false)).unwrap();
        assert!(check::check(&out).is_empty());
        let want = rounded_volume(c, back);
        let got = measure::volume(&out);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{c}, {back}: {got} {want}"
        );
    }
}
