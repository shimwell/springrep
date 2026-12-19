//! Fills along the floor of a pocket whose round wall, radius `R` about the z axis, ends on two
//! short bevels down to a flat (issue #683). The pocket is cut 6 deep into a plate whose top is at
//! z = 6, and only the floor's arc is picked. The bevels' planes lie farther from the axis than the
//! fill's contact on the floor, so the contact never reaches them and the fill's section never
//! wholly clears them, and the walls past each bevel end it instead.
//!
//! At `u` in from the arc the fill follows the circle of radius `q = R − u` from `(−q, 0)` both
//! ways to the first wall it meets, at the angles `α₊` above and `α₋` below the x axis, so it is
//! `L(q) = q·(2π − α₊ − α₋)` long there. A chamfer `d` wide is `d − u` high at `u` and a round of
//! radius `d` is `d − √(2du − u²)` high, so a fill adds the integral of `L` times its height from
//! `u = 0` to `d`. It is taken by Simpson's rule between the depths where a wall gives way to the
//! next, for the round in the angle `φ` with `u = d(1 − cos φ)`, where its height's square root
//! eases.

use std::f64::consts::TAU;

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile},
    sweep::extrude,
    topo::Brep,
};

/// Simpson's rule for `f` from `a` to `b`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 2000;
    let step = (b - a) / N as f64;
    (0..=N)
        .map(|k| {
            let weight = match k {
                0 | N => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(a + k as f64 * step)
        })
        .sum::<f64>()
        * step
        / 3.0
}

/// What a fill `d` wide on the arc of radius `r` adds, `length` its length at each radius and
/// `kinks` the radii where that turns from one wall to the next.
fn gain(r: f64, d: f64, round: bool, length: impl Fn(f64) -> f64, kinks: &[f64]) -> f64 {
    let mut cuts: Vec<f64> = kinks
        .iter()
        .map(|&q| r - q)
        .filter(|&u| u > 0.0 && u < d)
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.insert(0, 0.0);
    cuts.push(d);
    cuts.windows(2)
        .map(|w| {
            if round {
                let phi = |u: f64| (1.0 - u / d).acos();
                simpson(
                    |p| length(r - d * (1.0 - p.cos())) * d * (1.0 - p.sin()) * d * p.sin(),
                    phi(w[0]),
                    phi(w[1]),
                )
            } else {
                simpson(|u| length(r - u) * (d - u), w[0], w[1])
            }
        })
        .sum()
}

/// The angle above the x axis at which the circle of radius `q` crosses the line from `p` to the
/// arc's end `e`, on the side of `p` toward `e`.
fn crossing(q: f64, p: (f64, f64), e: (f64, f64)) -> f64 {
    let (dx, dy) = (e.0 - p.0, e.1 - p.1);
    let (b, dd) = (p.0 * dx + p.1 * dy, dx * dx + dy * dy);
    let t = (-b + (b * b - dd * (p.0 * p.0 + p.1 * p.1 - q * q)).sqrt()) / dd;
    (p.1 + t * dy).atan2(p.0 + t * dx)
}

/// A plate with a pocket whose outline runs round the arc of radius `r` from its end at angle `a`
/// through 2π − 2a, then straight from the arc's end at −a through `corners` back to it.
fn pocket(r: f64, a: f64, corners: &[(f64, f64)]) -> Brep {
    pocket_in(20.0, r, a, corners)
}

/// [`pocket`] in a plate that ends at x = `back`.
fn pocket_in(back: f64, r: f64, a: f64, corners: &[(f64, f64)]) -> Brep {
    let mut outline = vec![(r * a.cos(), -r * a.sin())];
    outline.extend_from_slice(corners);
    outline.push((r * a.cos(), r * a.sin()));
    let mut sides = vec![NamedSegment::arc(Vec2::ZERO, r, a, TAU - 2.0 * a, "arc")];
    for (i, p) in outline.windows(2).enumerate() {
        let [s, e] = [p[0], p[1]].map(|(x, y)| Vec2::new(x, y));
        sides.push(NamedSegment::line(s, e, &format!("side{i}")));
    }
    let tool = extrude(&Profile::outline(sides), &Frame::WORLD, 12.0, "tool").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-20.0, -20.0, -2.0));
    difference(
        &block(&at, Vec3::new(20.0 + back, 40.0, 8.0), "plate").unwrap(),
        &tool,
    )
    .unwrap()
}

/// The body as built, and turned and moved off the axes, each with its floor arc.
fn placed(body: Brep, r: f64) -> Vec<(Brep, springrep::topo::EdgeId)> {
    let (s, c) = 0.7_f64.sin_cos();
    let (u, v) = 1.1_f64.sin_cos();
    let turn = [[c, -s * v, s * u], [s, c * v, -c * u], [0.0, u, v]];
    let shift = Vec3::new(3.1, -7.2, 11.5);
    let mut moved = body.clone();
    moved.transform_similar(turn, shift).unwrap();
    let on = turn.map(|row| -r * row[0]);
    [
        (body, Vec3::new(-r, 0.0, 0.0)),
        (moved, Vec3::new(on[0], on[1], on[2]) + shift),
    ]
    .map(|(b, p)| {
        let arc = edge_at(&b, p).unwrap().0;
        (b, arc)
    })
    .into()
}

/// Both fills `d` wide on the floor arc add what `chamfer` and `round` say, wherever it lies.
fn fills(body: Brep, r: f64, d: f64, [chamfer, round]: [f64; 2]) {
    for (b, arc) in placed(body, r) {
        for (out, want) in [
            (chamfer_edges(&b, &[arc], d, "fill"), chamfer),
            (fillet_edges(&b, &[arc], d, "fill"), round),
        ] {
            let out = out.unwrap();
            let issues = check::check(&out);
            assert!(issues.is_empty(), "{issues:?}");
            let got = volume(&out) - volume(&b);
            assert!((got - want).abs() < 1e-6, "added {got}, want {want}");
            assert_eq!(out.face_ids().count(), b.face_ids().count() + 1);
        }
    }
}

const RIB: [(f64, f64); 5] = [
    (4.04, -2.69),
    (4.04, 1.9),
    (3.54, 1.9),
    (3.54, 2.69),
    (4.04, 2.69),
];

/// What fills 0.6 wide add along the floor of the pocket with [`RIB`], a chamfer's and a round's.
fn past_rib() -> [f64; 2] {
    // A rib stands on the flat x = 4.04 from y = 1.9 to the bevel's foot at y = 2.69, out to
    // x = 3.54. Past the bevels the fill's lower end meets the flat, and its upper end the rib's
    // top, then its side once q drops below √(3.54² + 2.69²). Even at q = 4.4 that is at
    // y = 2.613, above the rib's foot, so the fill never needs a full turn.
    let a = 0.652_f64;
    let end = (5.0 * a.cos(), 5.0 * a.sin());
    let (foot, tip) = (4.04_f64.hypot(2.69), 3.54_f64.hypot(2.69));
    let length = |q: f64| {
        let (above, below) = if q > foot {
            let bevel = crossing(q, (4.04, 2.69), end);
            (bevel, bevel)
        } else if q > tip {
            ((2.69 / q).asin(), (4.04 / q).acos())
        } else {
            ((3.54 / q).acos(), (4.04 / q).acos())
        };
        q * (TAU - above - below)
    };
    [false, true].map(|round| gain(5.0, 0.6, round, length, &[foot, tip]))
}

#[test]
fn a_pocket_floor_fill_stops_at_a_rib_past_the_bevel() {
    let want = past_rib();
    assert!((want[0] - 4.401459).abs() < 1e-6 && (want[1] - 1.904794).abs() < 1e-6);
    fills(pocket(5.0, 0.652, &RIB), 5.0, 0.6, want);
}

#[test]
fn a_pocket_floor_fill_runs_past_both_bevels_to_the_flat() {
    let a = 0.652_f64;
    let end = (5.0 * a.cos(), 5.0 * a.sin());
    let foot = 4.04_f64.hypot(2.69);
    let length = |q: f64| {
        let wall = if q > foot {
            crossing(q, (4.04, 2.69), end)
        } else {
            (4.04 / q).acos()
        };
        q * (TAU - 2.0 * wall)
    };
    let want = [false, true].map(|round| gain(5.0, 0.6, round, length, &[foot]));
    fills(
        pocket(5.0, a, &[(4.04, -2.69), (4.04, 2.69)]),
        5.0,
        0.6,
        want,
    );
}

#[test]
fn a_pocket_floor_fill_meets_the_flat_short_of_a_keyway() {
    // A keyway 5.6 wide runs out from the flat x = 5.6 to x = 10. The fill's contact, 6.8 from the
    // axis, meets the flat at y = √(6.8² − 5.6²), above the keyway.
    let a = 0.8523_f64;
    let end = (8.0 * a.cos(), 8.0 * a.sin());
    let foot = 5.6_f64.hypot(5.486);
    let length = |q: f64| {
        let wall = if q > foot {
            crossing(q, (5.6, 5.486), end)
        } else {
            (5.6 / q).acos()
        };
        q * (TAU - 2.0 * wall)
    };
    let want = [false, true].map(|round| gain(8.0, 1.2, round, length, &[foot]));
    let corners = [
        (5.6, -5.486),
        (5.6, -2.8),
        (10.0, -2.8),
        (10.0, 2.8),
        (5.6, 2.8),
        (5.6, 5.486),
    ];
    fills(pocket(8.0, a, &corners), 8.0, 1.2, want);
}

#[test]
fn a_pocket_floor_fill_leaves_what_lies_behind_the_walls_past_the_bevel() {
    // The fill turns on into the walls past each bevel. Behind them lie the back of a plate 0.27
    // behind a flat at x = 4.38, or a second pocket there, or holes through the rib of the first
    // test, and the fill takes nothing of them.
    let a = 0.652_f64;
    let end = (5.0 * a.cos(), 5.0 * a.sin());
    let flat = [(4.38, -2.0), (4.38, 2.0)];
    let foot = 4.38_f64.hypot(2.0);
    let length = |q: f64| {
        let wall = if q > foot {
            crossing(q, (4.38, 2.0), end)
        } else {
            (4.38 / q).acos()
        };
        q * (TAU - 2.0 * wall)
    };
    let want = [false, true].map(|round| gain(5.0, 0.6, round, length, &[foot]));
    let at = |x, y, z| Frame::WORLD.translated(Vec3::new(x, y, z));
    let second = block(&at(4.65, -2.0, 0.0), Vec3::new(4.0, 4.0, 12.0), "second").unwrap();
    fills(pocket_in(4.65, 5.0, a, &flat), 5.0, 0.6, want);
    fills(
        difference(&pocket(5.0, a, &flat), &second).unwrap(),
        5.0,
        0.6,
        want,
    );
    for (x, y, r) in [(3.8, 2.4, 0.15), (3.85, 2.62, 0.05)] {
        let hole = cylinder(&at(x, y, -5.0), r, 15.0, "hole").unwrap();
        let body = difference(&pocket(5.0, a, &RIB), &hole).unwrap();
        fills(body, 5.0, 0.6, past_rib());
    }
}

#[test]
fn a_pocket_floor_fill_is_refused_past_a_keyway_mouth_or_over_a_low_wall() {
    // The fill's contact passes the mouth of a keyway before it meets the flat, so the fill would
    // dam the keyway.
    let corners = [
        (7.0, -5.1),
        (7.0, 0.5),
        (12.0, 0.5),
        (12.0, 2.85),
        (7.0, 2.85),
        (7.0, 5.1),
    ];
    let dam = pocket(10.0, 0.94, &corners);
    // The rib of the first test stands only 0.3 high, under the fill's top.
    let a = 0.652_f64;
    let bevels = || pocket(5.0, a, &[(4.04, -2.69), (4.04, 2.69)]);
    let at = |x, y, z| Frame::WORLD.translated(Vec3::new(x, y, z));
    let rib = block(&at(3.54, 1.9, -1.0), Vec3::new(0.6, 0.79, 1.3), "rib").unwrap();
    let low = union(&bevels(), &rib).unwrap();
    // A well 1.5 deep, or through the plate, beside the flat from y = −2 to 2: past the lower
    // bevel the floor's edge drops into it, and the fill would hang over it.
    let wells = [1.5, 4.0].map(|deep| {
        let well = block(&at(3.54, -2.0, -deep), Vec3::new(0.5, 4.0, 12.0), "well").unwrap();
        difference(&bevels(), &well).unwrap()
    });
    // A wedge on the flat from y = −2 to 2 whose top falls from 1 high at x = 3.54 to the floor at
    // the flat: its wall stands on the floor's edge, but lower than the fill where the fill meets it.
    let side = Frame::new(Vec3::new(0.0, -2.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let points =
        [(3.54, -1.0), (4.3, -1.0), (4.3, -0.52), (3.54, 1.0)].map(|(x, z)| Vec2::new(x, -z));
    let wedge = extrude(&Profile::polygon(&points, &["wedge"]), &side, 4.0, "wedge").unwrap();
    let sloped = union(&bevels(), &wedge).unwrap();
    let [deep, through] = wells;
    for (body, r, sizes) in [
        (dam, 10.0, &[2.46, 2.7][..]),
        (low, 5.0, &[0.6]),
        (deep, 5.0, &[0.6]),
        (through, 5.0, &[0.6]),
        (sloped, 5.0, &[0.6]),
    ] {
        for (b, arc) in placed(body, r) {
            for &d in sizes {
                assert!(chamfer_edges(&b, &[arc], d, "fill").is_err(), "chamfer {d}");
                assert!(fillet_edges(&b, &[arc], d, "fill").is_err(), "fillet {d}");
            }
        }
    }
}
