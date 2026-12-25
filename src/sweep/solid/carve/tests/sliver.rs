//! Bodies with an edge far shorter than all else of them, which no carve could have cells as narrow as.

use super::super::{
    Carve, Fine,
    build::{Report, moved, sweep_between},
    shared::carve_labeled,
    sized,
};
use super::{corner, cube, tumble};
use crate::{
    check,
    ctx::Ctx,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::Profile,
    sweep::{Motion, solid::trim::Body},
    tol,
    topo::Brep,
};

/// The upright prism as high as [`cube`] over the polygon `at`.
fn prism(at: &[(f64, f64)]) -> Brep {
    let mut points = Vec::with_capacity(at.len());
    for &(x, y) in at {
        points.push(Vec2::new(x, y));
    }
    let names: Vec<String> = (0..at.len()).map(|k| format!("s{k}")).collect();
    let names: Vec<&str> = names.iter().map(|s| &s[..]).collect();
    let base = Frame::WORLD.translated(Vec3::new(0.0, 0.0, corner().origin.z));
    crate::sweep::extrude(&Profile::polygon(&points, &names), &base, 1.2, "prism").unwrap()
}

/// [`cube`] with half its side a step of `w` lower.
fn stepped(w: f64) -> Brep {
    let low = 0.6 - w;
    prism(&[
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, low),
        (3.0, low),
        (3.0, 0.6),
        (2.4, 0.6),
    ])
}

/// [`cube`] with a cube of `w` on its top that touches none of its edges.
fn pinned(w: f64) -> Brep {
    let at = Frame::WORLD.translated(Vec3::new(3.0, 0.1, 2.5));
    let pin = block(&at, Vec3::new(w, w, 0.1 + w), "pin").unwrap();
    crate::boolean::union(&cube(), &pin).unwrap()
}

fn swept(body: &Brep, motion: &Motion) -> (Brep, Report) {
    let mut rep = Report::default();
    let b = sized::sweep_told(&Ctx::NONE, body, motion, "sw", &mut rep, false).unwrap();
    assert_eq!(check::check(&b), []);
    (b, rep)
}

/// How far out of `b` the farthest of the corners of the pin's top comes, as `motion` carries them.
fn out_of(b: &Brep, motion: &Motion, w: f64) -> f64 {
    let solid = Body::of(b).unwrap();
    let ends = |k: usize| {
        Point3::new(
            3.0 + 0.3 * (k & 1) as f64,
            0.1 + w * (k >> 1) as f64,
            2.6 + w,
        )
    };
    (0..=32)
        .map(|i| motion.rate(f64::from(i) / 32.0).0)
        .flat_map(|pose| (0..4).map(move |k| pose.point(ends(k))))
        .map(|p| -solid.nearest_within(p, 1.0).0)
        .fold(0.0, f64::max)
}

/// The stepped block's section, 4 long and 1 high, `w` lower from its middle on, carried without turning
/// along an arc of radius 2 over its top, from `low` before it to `high` after. Over each `x` stands what
/// its top comes to: `z(c)`, the arc's height, is greatest at the `c` nearest the arc's top of those that
/// bring the one half of the section over `x`, or the other. Its bottom comes lowest at the ends.
#[test]
fn a_block_with_a_step_far_lower_than_a_cell_has_the_volume_under_its_arc() {
    let (w, r, low, high) = (1e-5, 2.0, 0.8f64, 0.7f64);
    let points = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0 - w),
        (2.0, 1.0 - w),
        (2.0, 1.0),
        (0.0, 1.0),
    ];
    let points = points.map(|(x, z)| Vec2::new(x, z));
    let front = Frame::new(
        Point3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let section = Profile::polygon(&points, &["a", "b", "c", "d", "e", "f"]);
    let body = crate::sweep::extrude(&section, &front, 1.0, "block").unwrap();
    let turn = |origin: Point3, way: f64| Motion::Turn {
        origin,
        axis: Vec3::Y,
        from: way * low,
        to: -way * high,
    };
    let (over, back) = (
        turn(Point3::ZERO, 1.0),
        turn(Point3::new(0.0, 0.0, -r), -1.0),
    );
    let motion = Motion::Then(Box::new(over), Box::new(back));
    let path: Vec<Point3> = (0..2)
        .map(|t| motion.rate(f64::from(t)).0.point(Point3::ZERO))
        .collect();
    let top = motion.rate(low / (low + high)).0.point(Point3::ZERO);
    let (b, _) = swept(&body, &motion);
    let (from, to) = (path[0].x.min(path[1].x), path[0].x.max(path[1].x));
    let z = |c: f64| top.z - r + (r * r - (c - top.x).powi(2)).sqrt();
    // The arc's highest and lowest place that brings some of the section from `a` to `b` over `x`.
    let over = |x: f64, a: f64, b: f64| {
        let (lo, hi) = ((x - b).max(from), (x - a).min(to));
        (lo <= hi).then(|| (z(top.x.clamp(lo, hi)), z(lo).min(z(hi))))
    };
    let n = 400_000;
    let step = (to - from + 4.0) / f64::from(n);
    let want: f64 = (0..n)
        .map(|k| from + (f64::from(k) + 0.5) * step)
        .map(|x| {
            let up = [(0.0, 2.0, 1.0), (2.0, 4.0, 1.0 - w)]
                .map(|(a, b, h)| over(x, a, b).map(|z| z.0 + h));
            let up = up.into_iter().flatten().fold(f64::NEG_INFINITY, f64::max);
            step * over(x, 0.0, 4.0).map_or(0.0, |z| up - z.1)
        })
        .sum();
    let v = measure::volume(&b);
    // A step left out is ten times as much.
    assert!(
        (v - want).abs() <= tol::LINEAR * measure::area(&b),
        "{v} against {want}"
    );
}

/// A step, a corner cut off and a side that all but runs on, each by a millionth, tumbling: what each
/// sweeps differs from what the body without it does by no more than that over its boundary.
#[test]
fn bodies_with_a_sliver_sweep_what_they_do_without_it() {
    let (w, motion) = (1e-6, tumble(40.0));
    let ell = |m: f64| {
        [
            (2.4, -0.6),
            (3.6, -0.6),
            (3.6, 0.0),
            (m, 0.0),
            (3.0, w),
            (3.0, 0.6),
            (2.4, 0.6),
        ]
    };
    let cut = [
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, 0.6 - w),
        (3.6 - w, 0.6),
        (2.4, 0.6),
    ];
    let plain = prism(&[
        (2.4, -0.6),
        (3.6, -0.6),
        (3.6, 0.0),
        (3.0, 0.0),
        (3.0, 0.6),
        (2.4, 0.6),
    ]);
    let [cube, plain] = [cube(), plain].map(|b| measure::volume(&swept(&b, &motion).0));
    for (body, want) in [
        (stepped(w), cube),
        (prism(&cut), cube),
        (prism(&ell(3.0 + w)), plain),
    ] {
        let (b, rep) = swept(&body, &motion);
        assert!(rep.witness.tracks.all > 0);
        let v = measure::volume(&b);
        assert!(
            (v - want).abs() <= (w + tol::LINEAR) * measure::area(&b),
            "{v} against {want}"
        );
    }
}

/// No cell leads to a pin a thousandth wide that hangs on no other edge of the body, and none tells that a
/// solid lacks it. What is read along its edges does both.
#[test]
fn a_pin_no_cell_sees_is_found_along_its_edges() {
    let (w, motion) = (1e-3, tumble(40.0));
    let body = pinned(w);
    let size = 1.2 / 3f64.sqrt();
    let lacks = sweep_between(
        &body,
        &motion,
        (0.5 * size, 0.5 * size),
        "sw",
        &mut Report::default(),
    )
    .unwrap();
    assert!(out_of(&lacks, &motion, w) > 0.5 * w);
    let (b, rep) = swept(&body, &motion);
    assert!(rep.witness.tracks.all > 0 && rep.cells.0 < 10_000);
    assert!(out_of(&b, &motion, w) <= 2.0 * tol::LINEAR);

    let held = |read: bool| {
        moved(&Ctx::NONE, &body, &motion, &mut |stock| {
            let mut stock = stock.clone();
            if read {
                stock.tracks = stock.read_tracks(1.2, 0.5 * size)?;
            }
            stock.hold(&lacks, 0.5 * size, &mut Report::default())
        })
    };
    held(false).unwrap();
    let e = held(true).unwrap_err().to_string();
    assert!(e.contains("narrower than the cells"), "{e}");
}

/// Where cells as narrow as its narrowest edge are within reach, a body is carved in those and none of
/// its edges is read.
#[test]
fn a_body_with_no_sliver_is_carved_in_cells_of_its_narrowest_edge() {
    let (_, rep) = swept(&super::slab_and_post(), &tumble(40.0));
    assert_eq!(rep.witness.tracks.all, 0);
    // The second carve's.
    assert!(rep.side <= 0.5 * 0.6 / 3f64.sqrt());
}

/// A box thin all over, slid: its area over the way it is slid square to them, each of its three sides'
/// own, and its volume.
#[test]
fn a_box_a_millionth_thin_slid_any_way_has_the_volume_its_sides_sweep() {
    let thin = 1e-6;
    let way = Vec3::new(1.5, 0.7, 0.9);
    for (l, w, h) in [(thin, 1.2, 0.8), (1.2, thin, 0.8), (1.2, 0.8, thin)] {
        let body = block(&Frame::WORLD, Vec3::new(l, w, h), "box").unwrap();
        let (b, rep) = swept(&body, &Motion::Slide(way));
        assert!(rep.witness.tracks.all > 0 && rep.cells.0 < 10_000);
        let want = l * w * h + w * h * way.x + l * h * way.y + l * w * way.z;
        let v = measure::volume(&b);
        assert!(
            (v - want).abs() <= tol::LINEAR * measure::area(&b),
            "{v} against {want}"
        );
    }
}

/// However small the cells asked for, a carve ends once a level of it comes to as many wall cells as one
/// may have, and holds no more: here those of a speck slid a million times its size.
#[test]
fn a_carve_stops_at_as_many_cells_as_it_may_have() {
    let most = 1000;
    let label = |carve: &Carve, f: &Fine, r: f64| carve.label(f, r);
    let made = |body: &Brep, size: f64| {
        let motion = Motion::Slide(Vec3::new(1.5, 0.7, 0.9));
        let carve = Carve::new(body, &motion).unwrap();
        carve_labeled(&Ctx::NONE, (body, &motion), &carve, (size, most), &label).unwrap()
    };
    let speck = block(&Frame::WORLD, Vec3::new(1e-6, 1e-6, 1e-6), "speck").unwrap();
    assert!(made(&speck, 1e-6).is_none());
    assert!(made(&cube(), 1e-6).is_none());
    let (out, labels) = made(&cube(), 0.5).unwrap();
    assert!(out.fine.len() == labels.len() && labels.len() < most);
}

/// Whatever the cells a carve may have, the span its first are sized for is one whose own count says that
/// cells half as wide come to fewer, and the more it may have the narrower that is.
#[test]
fn the_first_cells_are_sized_for_the_narrowest_span_within_reach() {
    let sides = [1e-6, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.2];
    let body = block(&corner(), Vec3::new(1.2, 1.2, 1.2), "cube").unwrap();
    let mut taken = Vec::new();
    for most in [300, 1000, 3000, 10_000, 30_000, 100_000] {
        moved(&Ctx::NONE, &body, &tumble(40.0), &mut |stock| {
            let (w, cut) = sized::begun(stock, &sides, most, &mut Report::default())?;
            let half =
                |s: f64| stock.cells_at((cut.cells(), w / 3f64.sqrt()), 0.5 * s / 3f64.sqrt());
            assert!(w == 1.2 || half(w) < most as f64, "{w} for {most}");
            taken.push(w);
            Ok(())
        })
        .unwrap();
    }
    assert!(
        taken.is_sorted_by(|a, b| a >= b) && taken[0] > taken[5],
        "{taken:?}"
    );
}
