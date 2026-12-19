//! A plate whose top rim runs along an arc R about the origin into a smaller arc R₂ at a real
//! corner, the small arc's tangent turned 15° in toward the plate, and only the big arc's rim
//! rounded. The round runs on past the kink, a torus about the origin, until the small arc's wall
//! cuts it. That wall's circle, continued round, comes back across the big rim a little before
//! the kink, where the rim is a real edge with material all along it: the round is whole there.
//!
//! The volume is the plate's, by Green's theorem round its outline of lines and arcs, less the
//! round's run along the big arc, `S(R − x̄)φ` by Pappus with `S = r²(1 − π/4)` and
//! `x̄ = r(10 − 3π)/(12 − 3π)`, less what it takes past the kink. At depth `u` below the rim, at
//! radius `ρ = R − u`, the run reaches round to where the circle of ρ about the origin leaves the
//! small arc's disc, and the section there is `w(u) = r − √(2ru − u²)` high, so it takes
//! `∫ w(u)·(φ(ρ) − turn)·ρ du` more, integrated here in `u = t²` where `w` turns fast at the wall.

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean, check,
    math::{Frame, Point3, Transform, Vec2, Vec3},
    measure, primitive,
    profile::{NamedSegment, Profile, Segment},
    rays::Rays,
    step,
    sweep::extrude,
    tol,
    topo::{Brep, EdgeId},
};

/// Composite Simpson's rule over `[a, b]`.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: usize = 4000;
    let h = (b - a) / N as f64;
    let inner: f64 = (1..N)
        .map(|i| f(a + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + inner) * h / 3.0
}

/// Adaptive Simpson's rule over `[a, b]`: each piece is halved until its halves agree with it to
/// within `tol`.
fn adaptive_simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    fn piece(
        f: &dyn Fn(f64) -> f64,
        (a, b): (f64, f64),
        (fa, fm, fb): (f64, f64, f64),
        whole: f64,
        tol: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (fl, fr) = (f(0.5 * (a + m)), f(0.5 * (m + b)));
        let left = (m - a) / 6.0 * (fa + 4.0 * fl + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * fr + fb);
        let delta = left + right - whole;
        if depth == 0 || delta.abs() <= 15.0 * tol {
            return left + right + delta / 15.0;
        }
        piece(f, (a, m), (fa, fl, fm), left, 0.5 * tol, depth - 1)
            + piece(f, (m, b), (fm, fr, fb), right, 0.5 * tol, depth - 1)
    }
    let (fa, fm, fb) = (f(a), f(0.5 * (a + b)), f(b));
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    piece(f, (a, b), (fa, fm, fb), whole, tol, 50)
}

#[test]
fn a_straight_blend_refuses_to_run_past_a_hollow_its_section_misses() {
    use springrep::{blend::chamfer_edges, boolean::difference, primitive};
    let frame = |x, y| Frame::WORLD.translated(Point3::new(x, y, -10.0));
    let block = primitive::block(&frame(-20.0, 0.0), Point3::new(60.0, 30.0, 10.0), "b").unwrap();
    let a = 6.0_f64.to_radians();
    let at = frame(15.0 * a.sin(), -15.0 * a.cos());

    // At the rim each hole's radius is 15 and it reaches only 15(1 − cos 6°) mm into the block.
    // Neither 1 mm strip ends on its wall.
    for hole in [
        primitive::cylinder(&at, 15.0, 20.0, "h"),
        primitive::cone(&at, 16.0, 14.0, 20.0, "h"),
    ] {
        let body = difference(&block, &hole.unwrap()).unwrap();
        let (rim, _) = measure::edge_at(&body, Point3::new(-10.0, 0.0, 0.0)).unwrap();
        for blend in [chamfer_edges, fillet_edges] {
            assert!(matches!(
                blend(&body, &[rim], 1.0, "f"),
                Err(springrep::Error::Unsupported(_))
            ));
        }
    }
}

#[test]
fn a_chamfer_filling_under_a_boss_cap_refuses_to_run_past_its_rim() {
    // A cylinder of radius 4 along y from y = 5, its axis at x = 17 and z = h, stands 1 mm out of
    // the block's side x = 20, and its cap meets that side along a line. A chamfer of setback d
    // there fills x − 20 + 5 − y ≤ d out to the cylinder continued past the cap: at t = x − 17,
    // within s = √(16 − t²) of z = h. Past d = 1 its contact on the cap misses the cap's rim.
    let r: f64 = 4.0;
    let base = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "b").unwrap();
    let filled = |h: f64, seam: Vec3, d: f64| {
        let at = Frame::new(Point3::new(17.0, 5.0, h), Vec3::Y, seam).unwrap();
        let boss = primitive::cylinder(&at, r, 10.0, "t").unwrap();
        let body = boolean::union(&base, &boss).unwrap();
        let edge = measure::edge_at(&body, Point3::new(20.0, 5.0, h - 1.0))
            .unwrap()
            .0;
        chamfer_edges(&body, &[edge], d, "c")
            .map(|out| (measure::volume(&out) - measure::volume(&body), out))
    };
    // ∫(d + 3 − t)·s dt.
    let s = |t: f64| (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0;
    let m = |t: f64| (r * r - t * t).powf(1.5) / 3.0;
    let f = |d: f64, t: f64| (d + 3.0) * s(t) + m(t);
    let d = 2.5;

    // With h = 5 the edge ends on the cylinder at both ends, and the fill lies within s of z = 5.
    let (got, out) = filled(5.0, -Vec3::X, d).unwrap();
    let want = 2.0 * (f(d, 4.0) - f(d, 3.0));
    assert!((got - want).abs() < 1e-6, "added {got}, want {want}");
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));

    // With h = 8 the edge runs up from the cylinder to the block's top, which the fill stops on
    // where 8 + s passes it, for t < √12. The seam at x = 21 splits the cap's rim there, and the
    // strip runs over the arc past it.
    let (got, out) = filled(8.0, Vec3::X, d).unwrap();
    let k = 12.0_f64.sqrt();
    let want = 2.0 * f(d, 4.0) - f(d, 3.0) - f(d, k) + 2.0 * (d + 3.0) * (k - 3.0) - (k * k - 9.0);
    assert!((got - want).abs() < 1e-6, "added {got}, want {want}");
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));

    // With the seam at x = 13 the cap's rim runs from the vertex back past the strip in one edge.
    for d in [1.5, 2.5] {
        assert!(
            matches!(filled(8.0, -Vec3::X, d), Err(Error::Unsupported(_))),
            "d {d}"
        );
    }

    // A cone and a cylinder tilted across the block's front corner, each with its cap's rim
    // within 2.5 of where the cap meets the block's side.
    let tilted = |c: Vec3, axis: Vec3| {
        let n = axis.unit().unwrap();
        Frame::from_axis(c - n * 15.0, n).unwrap()
    };
    let f = tilted(
        Vec3::new(3.7269228647515096, 8.875110552995094, 4.5647081050145),
        Vec3::new(-0.30968177494242677, 0.675552462098763, 0.20776478523199327),
    );
    let g = tilted(
        Vec3::new(7.041957221462653, 16.555875509784578, 7.798931600620369),
        Vec3::new(-0.4511816157009374, 0.5466164446063686, 0.29085004173412266),
    );
    for (boss, y, z) in [
        (
            primitive::cone(&f, 11.350441249632585, 10.781262438588488, 30.0, "t"),
            0.294392,
            1.010139,
        ),
        (
            primitive::cylinder(&g, 6.874042826071718, 30.0, "t"),
            8.36052,
            3.790907,
        ),
    ] {
        let body = boolean::union(&base, &boss.unwrap()).unwrap();
        let edge = measure::edge_at(&body, Point3::new(20.0, y, z)).unwrap().0;
        assert!(matches!(
            chamfer_edges(&body, &[edge], 2.5, "c"),
            Err(Error::Unsupported(_))
        ));
    }
}

#[test]
fn a_chamfer_filling_under_a_boss_cap_is_trimmed_back_to_the_plane_through_the_axis() {
    // As above, with a cylinder of radius r whose axis lies at x = 20 − c and z = h: at
    // t = x − 20 + c the fill lies within s = √(r² − t²) of z = h, below the block's top at z = 10.
    // Each plane through the axis lies farther behind its vertex than the chamfer reaches past it,
    // and the cylinder ends the fill all along the edge.
    let base = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "b").unwrap();
    for (r, c, h, d) in [
        (4.0_f64, 3.0, 5.0, 1.05),
        (10.0, 9.0, 5.0, 1.5),
        (10.0, 9.0, 10.0, 1.5),
        (50.0, 49.5, 13.0, 1.0),
    ] {
        // ∫(d + c − t)·s dt and ∫(d + c − t) dt.
        let fs = |t: f64| {
            (d + c) * (t * (r * r - t * t).sqrt() + r * r * (t / r).asin()) / 2.0
                + (r * r - t * t).powf(1.5) / 3.0
        };
        let fl = |t: f64| (d + c) * t - t * t / 2.0;
        // With the axis below the top, h + s stays below it and the edge ends on the cylinder at
        // both ends. Otherwise the fill runs from h − s up to the top while h − s lies below it.
        let e = 10.0 - h;
        let want = if e > 0.0 {
            2.0 * (fs(r) - fs(c))
        } else {
            let k = (r * r - e * e).sqrt();
            fs(k) - fs(c) + e * (fl(k) - fl(c))
        };
        let foot = h - (r * r - c * c).sqrt();
        for seam in [Vec3::X, -Vec3::X] {
            let at = Frame::new(Point3::new(20.0 - c, 5.0, h), Vec3::Y, seam).unwrap();
            let boss = primitive::cylinder(&at, r, 10.0, "t").unwrap();
            let body = boolean::union(&base, &boss).unwrap();
            let mid = Point3::new(20.0, 5.0, (foot + h.min(10.0)) / 2.0);
            let edge = measure::edge_at(&body, mid).unwrap().0;
            let out = chamfer_edges(&body, &[edge], d, "c").unwrap();
            let got = measure::volume(&out) - measure::volume(&body);
            assert!(
                (got - want).abs() < 1e-6,
                "r {r}, h {h}, seam {seam:?}: added {got}, want {want}"
            );
            assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        }
    }
}

#[test]
fn a_blend_on_the_cap_of_a_steep_cone_still_ends_on_it_short_of_the_apex() {
    // A cone of radius 10 along y from y = 5, narrowing at 45° to radius 1 at y = 14, its axis at
    // x = 15 and z = 10. Its cap crosses the block's side x = 20 along a chord whose ends lie
    // √75 either side of the plane through the axis, and blends of either kind on that chord,
    // filled at the union or cut at the intersection, reach the cone well short of its apex.
    let base = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 20.0), "b").unwrap();
    let at = Frame::new(Point3::new(15.0, 5.0, 10.0), Vec3::Y, -Vec3::X).unwrap();
    let boss = primitive::cone(&at, 10.0, 1.0, 9.0, "t").unwrap();
    for body in [
        boolean::union(&base, &boss).unwrap(),
        boolean::intersection(&base, &boss).unwrap(),
    ] {
        let edge = measure::edge_at(&body, Point3::new(20.0, 5.0, 10.0))
            .unwrap()
            .0;
        for blend in [chamfer_edges, fillet_edges] {
            let out = blend(&body, &[edge], 0.5, "c").unwrap();
            assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        }
    }
}

#[test]
fn a_straight_blend_refuses_to_run_across_a_notch_centred_on_its_rim() {
    let plate = primitive::block(&Frame::WORLD, Vec3::new(60.0, 40.0, 10.0), "p").unwrap();

    // Each notch is centred on the rim, so the 3 mm strip's top contact at y = 3 misses it, and the
    // front faces either side of it are coplanar: nothing past the notch ends the strip.
    for r in [1.0, 1.5, 2.0, 2.5] {
        let at = Frame::WORLD.translated(Vec3::new(30.0, 0.0, -1.0));
        let notch = primitive::cylinder(&at, r, 12.0, "h").unwrap();
        let body = boolean::difference(&plate, &notch).unwrap();
        let (rim, _) = measure::edge_at(&body, Point3::new(10.0, 0.0, 10.0)).unwrap();
        for blend in [chamfer_edges, fillet_edges] {
            assert!(
                matches!(blend(&body, &[rim], 3.0, "f"), Err(Error::Unsupported(_))),
                "r {r}"
            );
        }
    }
}

#[test]
fn a_straight_blend_refuses_to_run_across_a_notch_centred_inside_the_plate() {
    let plate = primitive::block(&Frame::WORLD, Vec3::new(60.0, 40.0, 10.0), "p").unwrap();

    // The notch reaches 2.5 mm into the plate, so the 3 mm strip's top contact misses it on the far
    // side of its axis from the rim. Its seam faces away from the plate, leaving the far rim whole.
    let at = Frame::new(Point3::new(30.0, 0.5, -1.0), Vec3::Z, -Vec3::Y).unwrap();
    let notch = primitive::cylinder(&at, 2.0, 12.0, "h").unwrap();
    let body = boolean::difference(&plate, &notch).unwrap();
    let (rim, _) = measure::edge_at(&body, Point3::new(10.0, 0.0, 10.0)).unwrap();
    for blend in [chamfer_edges, fillet_edges] {
        assert!(matches!(
            blend(&body, &[rim], 3.0, "f"),
            Err(Error::Unsupported(_))
        ));
    }
}

#[test]
fn a_round_run_on_past_an_inward_kink_is_cut_only_by_the_small_wall_past_it() {
    let (big, small, h) = (30.0_f64, 6.0_f64, 10.0);
    let (start, turn, sweep) = (-PI / 9.0, PI / 9.0, 5.0 * PI / 18.0);
    let kink = 15.0_f64.to_radians();
    for r in [1.0, 1.4] {
        // The kink's vertex, the small arc's centre to the left of its tangent there.
        let v = Vec2::new(big * turn.cos(), big * turn.sin());
        let a2 = turn + kink;
        let c2 = v - Vec2::new(a2.cos(), a2.sin()) * small;
        let s0 = Vec2::new(big * start.cos(), big * start.sin());
        let q = c2 + Vec2::new((a2 + sweep).cos(), (a2 + sweep).sin()) * small;
        let profile = Profile::outline(vec![
            NamedSegment::line(Vec2::ZERO, s0, "s0"),
            NamedSegment::arc(Vec2::ZERO, big, start, turn - start, "big"),
            NamedSegment::arc(c2, small, a2, sweep, "small"),
            NamedSegment::line(q, c2, "s1"),
            NamedSegment::line(c2, Vec2::ZERO, "s2"),
        ]);
        let plate = extrude(&profile, &Frame::WORLD, h, "p").unwrap();

        // Twice the area by Green's theorem: `a × b` along a line; along an arc about `c` of
        // radius ρ from α₀ through Δ, `ρ²Δ + ρ(c.x(sin α₁ − sin α₀) − c.y(cos α₁ − cos α₀))`.
        let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
        let arc = |c: Vec2, rho: f64, a0: f64, d: f64| {
            let a1 = a0 + d;
            rho * rho * d + rho * (c.x * (a1.sin() - a0.sin()) - c.y * (a1.cos() - a0.cos()))
        };
        let twice = cross(Vec2::ZERO, s0)
            + arc(Vec2::ZERO, big, start, turn - start)
            + arc(c2, small, a2, sweep)
            + cross(q, c2)
            + cross(c2, Vec2::ZERO);
        let bare = 0.5 * twice * h;

        let section = r * r * (1.0 - PI / 4.0);
        let xbar = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let run = section * (big - xbar) * (turn - start);
        let d = c2.x.hypot(c2.y);
        let al = c2.y.atan2(c2.x);
        let leaves = |rho: f64| {
            let c = (rho * rho + d * d - small * small) / (2.0 * d * rho);
            al + c.clamp(-1.0, 1.0).acos() - turn
        };
        let w = |u: f64| r - (2.0 * r * u - u * u).max(0.0).sqrt();
        let more = simpson(
            |t| {
                let u = t * t;
                w(u) * leaves(big - u) * (big - u) * 2.0 * t
            },
            0.0,
            r.sqrt(),
        );
        let want = bare - run - more;

        let at = (start + turn) / 2.0;
        let (e, _) =
            measure::edge_at(&plate, Point3::new(big * at.cos(), big * at.sin(), h)).unwrap();
        let out = fillet_edges(&plate, &[e], r, "f").unwrap();
        assert!(
            check::check(&out).is_empty(),
            "r {r}: {:?}",
            check::check(&out)
        );
        let got = measure::volume(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "r {r}: volume {got}, want {want}"
        );
        let rounds = out
            .face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "f"))
            .count();
        assert_eq!(rounds, 1, "r {r}: the round in one piece");
    }
}

/// A straight rim up to the origin, then an arc turning through the rest of a right angle.
fn line_and_arc(kink: f64) -> Brep {
    let c = Vec2::new(-kink.sin(), kink.cos()) * 5.0;
    let left = Vec2::new(-20.0, 0.0);
    let back = Vec2::new(left.x, c.y);
    let start = kink - PI / 2.0;
    let profile = Profile::outline(vec![
        NamedSegment::line(left, Vec2::ZERO, "line"),
        NamedSegment::arc(c, 5.0, start, -start, "arc"),
        NamedSegment::line(c + Vec2::new(5.0, 0.0), back, "back"),
        NamedSegment::line(back, left, "left"),
    ]);
    extrude(&profile, &Frame::WORLD, 10.0, "p").unwrap()
}

#[test]
fn a_bevel_wider_than_the_chord_runs_on_to_the_near_side_of_the_cylinder() {
    let kink = 6.0_f64.to_radians();
    let plate = line_and_arc(kink);
    let p = Point3::new(-0.5, 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    let d = 1.5;
    let out = chamfer_edges(&plate, &[edge], d, "c").unwrap();

    // At u below the circle's centre the bevel is u − b deep and runs from x = −20
    // to the right side of the circle. Integrate (u − b)√(25 − u²) from b to h.
    let h = 5.0 * kink.cos();
    let b = h - d;
    let integral = |u: f64| {
        let x = (25.0 - u * u).sqrt();
        -x.powi(3) / 3.0 - b * (u * x + 25.0 * (u / 5.0).asin()) / 2.0
    };
    let want = (20.0 - 5.0 * kink.sin()) * d * d / 2.0 + integral(h) - integral(b);
    let got = measure::volume(&plate) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn a_round_refuses_to_leave_the_arc_sharp_past_the_straight_walls_plane() {
    let kink = -6.0_f64.to_radians();
    let plate = line_and_arc(kink);
    let p = Point3::new(-10.0 * kink.sin(), 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    assert!(matches!(
        fillet_edges(&plate, &[edge], 0.5, "f"),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn a_bevel_stops_on_a_tapered_hole() {
    // A hole through the block's front rim, its radius 5 at the top and 4 at the bottom.
    let block = primitive::block(&Frame::WORLD, Vec3::new(20.0, 10.0, 10.0), "b").unwrap();
    let axis = Frame::WORLD.translated(Vec3::new(20.0, 0.0, 0.0));
    let hole = primitive::cone(&axis, 4.0, 5.0, 10.0, "h").unwrap();
    let plate = boolean::difference(&block, &hole).unwrap();
    let p = Point3::new(5.0, 0.0, 10.0);
    let edge = measure::edge_at(&plate, p).unwrap().0;
    let out = chamfer_edges(&plate, &[edge], 1.0, "c").unwrap();

    // At w below the top the bevel is b = 1 − w wide and runs up to the circle of radius r.
    let want = simpson(
        |w| {
            let (b, r) = (1.0 - w, 5.0 - 0.1 * w);
            20.0 * b - (b * (r * r - b * b).sqrt() + r * r * (b / r).asin()) / 2.0
        },
        0.0,
        1.0,
    );
    let got = measure::volume(&plate) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn a_bevel_ends_on_a_boss_that_bulges_back_across_its_end() {
    // A boss of radius 2.25 about x = c overhangs the block's side, its foot level with the bevel's
    // bottom or below it. Where c ≤ 0.5 its wall meets the rim at x = 0 and still bulges back
    // over the bevel, on 0 < x < 2c and most at x = c, where it stands at y = 18.75.
    let r: f64 = 2.25;
    let base = primitive::block(&Frame::WORLD, Vec3::new(39.0, 26.0, 18.0), "base").unwrap();
    for (c, foot) in [(0.5, 17.0), (0.5, 16.5), (0.3, 17.0), (0.03, 17.0)] {
        let at = Frame::WORLD.translated(Vec3::new(c, 16.5, foot));
        let boss = primitive::cylinder(&at, r, 5.0, "boss").unwrap();
        let body = boolean::union(&base, &boss).unwrap();
        let edge = measure::edge_at(&body, Point3::new(0.0, 22.0, 18.0))
            .unwrap()
            .0;
        let out = chamfer_edges(&body, &[edge], 1.0, "c").unwrap();

        // At x the bevel is 1 − x deep and runs from y = 26 back to the wall at
        // 16.5 + √(r² − (x − c)²). With u = x − c, the wall takes ∫(1 − c − u)√(r² − u²) du
        // over [−c, 1 − c] off the 9.5 mm run.
        let s = |u: f64| (u * (r * r - u * u).sqrt() + r * r * (u / r).asin()) / 2.0;
        let m = |u: f64| (r * r - u * u).powf(1.5) / 3.0;
        let want = 9.5 / 2.0 - (1.0 - c) * (s(1.0 - c) - s(-c)) - (m(1.0 - c) - m(-c));
        let got = measure::volume(&body) - measure::volume(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "c {c}, foot {foot}: removed {got}, want {want}"
        );
        // Halfway between the vertex and the wall at x = c.
        let under = Point3::new(c, 16.5 + (r + (r * r - c * c).sqrt()) / 2.0, 17.8);
        assert_eq!(
            Rays::new(&out).unwrap().holds(under),
            Some(true),
            "c {c}, foot {foot}"
        );
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    }
}

#[test]
fn a_round_wider_than_the_chord_runs_on_to_the_near_side_of_the_plane() {
    // The rim of a hole shaped as the plate. The arc's round runs on to the straight wall's plane,
    // which crosses the arc again 2·5·sin 6° from the corner.
    let kink = -6.0_f64.to_radians();
    let slab = Frame::WORLD.translated(Vec3::new(-40.0, -20.0, 0.0));
    let slab = primitive::block(&slab, Vec3::new(60.0, 40.0, 10.0), "s").unwrap();
    let body = boolean::difference(&slab, &line_and_arc(kink)).unwrap();
    let p = Point3::new(-10.0 * kink.sin(), 0.0, 10.0);
    let edge = measure::edge_at(&body, p).unwrap().0;
    let r = 3.0_f64;
    let out = fillet_edges(&body, &[edge], r, "f").unwrap();

    // At u outside the arc the round is r − √(2ru − u²) deep, and the circle of radius 5 + u runs
    // from the far end's plane, through the arc's centre, to the straight wall's. Integrated in u = t².
    let want = simpson(
        |t| {
            let u = t * t;
            let (deep, rho) = (r - (2.0 * r * u - u * u).max(0.0).sqrt(), 5.0 + u);
            deep * rho * (PI - (5.0 * kink.cos() / rho).asin()) * 2.0 * t
        },
        0.0,
        r.sqrt(),
    );
    let got = measure::volume(&body) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

#[test]
fn an_arc_bevel_stops_at_the_first_crossing_of_the_straight_wall() {
    let (a, b) = (0.1_f64, 0.35_f64);
    let radial = |t: f64| Vec2::new(t.sin(), -t.cos()) * 40.0;
    let c = Vec2::ZERO - radial(a);
    let p = Vec2::new(-24.0, 0.0);
    let profile = Profile::outline(vec![
        NamedSegment::line(p, Vec2::ZERO, "wall"),
        NamedSegment::arc(c, 40.0, a - PI / 2.0, b - a, "arc"),
        NamedSegment::line(c + radial(b), c, "right"),
        NamedSegment::line(c, p, "left"),
    ]);
    let boss = extrude(&profile, &Frame::WORLD, 8.0, "b").unwrap();
    let slab = Frame::WORLD.translated(Vec3::new(-60.0, -60.0, -10.0));
    let slab = primitive::block(&slab, Vec3::new(120.0, 140.0, 10.0), "s").unwrap();
    let body = boolean::union(&slab, &boss).unwrap();
    let m = c + radial(0.2);
    let edge = measure::edge_at(&body, Point3::new(m.x, m.y, 0.0))
        .unwrap()
        .0;
    let out = chamfer_edges(&body, &[edge], 3.0, "c").unwrap();

    // The end walls' planes meet at radius h/cos b. Up to there the bevel sweeps b − acos(h/r)
    // at radius r and is 43 − r high.
    let h = c.y;
    let integral = |r: f64| {
        let x = (r * r - h * h).sqrt();
        r * r * (21.5 - r / 3.0) * (b - (h / r).acos())
            + h * (21.5 * x - (r * x + h * h * (r / h).acosh()) / 6.0)
    };
    let want = integral(h / b.cos()) - integral(40.0);
    let got = measure::volume(&out) - measure::volume(&body);
    assert!((got - want).abs() < 1e-6, "added {got}, want {want}");
}

#[test]
fn an_arc_blend_refuses_to_run_past_a_notch_its_section_misses() {
    // Half a disc of radius 8 with a round notch 0.3 deep in the middle of its rim.
    let frame = |x, y, z| Frame::WORLD.translated(Vec3::new(x, y, z));
    let disc = primitive::cylinder(&Frame::WORLD, 8.0, 4.0, "d").unwrap();
    let half = primitive::block(&frame(-10.0, 0.0, -1.0), Vec3::new(20.0, 10.0, 6.0), "h").unwrap();
    let notch = primitive::cylinder(&frame(0.0, 11.2, -1.0), 3.5, 6.0, "n").unwrap();
    let body = boolean::intersection(&disc, &half).unwrap();
    let body = boolean::difference(&body, &notch).unwrap();
    let p = Point3::new(32.0_f64.sqrt(), 32.0_f64.sqrt(), 4.0);
    let top = measure::edge_at(&body, p).unwrap().0;
    let bottom = measure::edge_at(&body, p - Vec3::Z * 4.0).unwrap().0;
    for blend in [chamfer_edges, fillet_edges] {
        // A second pick on the other rim cannot finish the first one's cut.
        for edges in [&[top][..], &[top, bottom]] {
            assert!(matches!(
                blend(&body, edges, 1.0, "f"),
                Err(Error::Unsupported(_))
            ));
        }
    }
}

#[test]
fn the_two_runs_on_a_split_rim_must_meet_across_a_shallow_notch() {
    // The seam splits the rim. Each piece runs 0.167 radians past its end, short of
    // the middle of the notch at acos((20² + 34.2² − 15²) / (2·20·34.2)) = 0.185.
    let disc = primitive::cylinder(&Frame::WORLD, 20.0, 4.0, "d").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(0.0, 34.2, -1.0));
    let notch = primitive::cylinder(&at, 15.0, 6.0, "n").unwrap();
    let body = boolean::difference(&disc, &notch).unwrap();
    let p = Point3::new(0.0, -20.0, 4.0);
    let rim = measure::edge_at(&body, p).unwrap().0;
    for blend in [chamfer_edges, fillet_edges] {
        assert!(matches!(
            blend(&body, &[rim], 1.0, "f"),
            Err(Error::Unsupported(_))
        ));
    }
}

#[test]
fn a_blend_runs_on_past_the_start_of_a_bezier_wall_to_a_sloping_cut() {
    // A plate whose wall is a Bézier of degree 6, cut by a plane through the wall 0.05 above its
    // start. The top contact runs back before the curve's start to meet the cut, where the wall
    // is the curve's polynomial run on.
    let ctrl = [
        Vec2::new(10.0, 0.0),
        Vec2::new(10.0, 2.0),
        Vec2::new(14.0, 4.0),
        Vec2::new(4.0, 6.0),
        Vec2::new(8.0, 8.0),
        Vec2::new(2.0, 10.0),
        Vec2::new(0.0, 10.0),
    ];
    let profile = Profile::outline(vec![
        NamedSegment::line(Vec2::new(0.0, -5.0), Vec2::new(10.0, -5.0), "base"),
        NamedSegment::line(Vec2::new(10.0, -5.0), Vec2::new(10.0, 0.0), "right"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: ctrl.to_vec(),
                weights: vec![1.0; 7],
            },
            "arc",
        ),
        NamedSegment::line(Vec2::new(0.0, 10.0), Vec2::new(0.0, -5.0), "left"),
    ]);
    let plate = extrude(&profile, &Frame::WORLD, 6.0, "p").unwrap();
    let hit = 10.001015832234177;
    let (part, _) = boolean::split(
        &plate,
        Point3::new(hit, 0.05, 0.0),
        Vec3::new(-0.8, 1.0, 0.0),
    )
    .unwrap();
    let rim = measure::edge_at(&part, Point3::new(7.6875, 5.96875, 6.0))
        .unwrap()
        .0;

    // The curve at t by de Casteljau on its points, and its derivatives on their differences.
    let at = |pts: &[Vec2], t: f64| {
        let mut p = pts.to_vec();
        for k in (1..p.len()).rev() {
            for i in 0..k {
                p[i] = p[i] * (1.0 - t) + p[i + 1] * t;
            }
        }
        p[0]
    };
    let diff = |pts: &[Vec2]| -> Vec<Vec2> {
        let n = (pts.len() - 1) as f64;
        pts.windows(2).map(|w| (w[1] - w[0]) * n).collect()
    };
    let (d1, d2) = (diff(&ctrl), diff(&diff(&ctrl)));
    let d = 1.2_f64;
    // At distance u in along the left normal N the section is `depth(u)` deep. Its strip at t
    // takes `∫ depth(u)·|C′|(1 − κu) du` over the u that keep x ≥ 0 and stay above the cut,
    // `section(κ, u)` giving that integral's antiderivative.
    let removed = |section: &dyn Fn(f64, f64) -> f64| {
        let strip = |t: f64| {
            let (c, c1, c2) = (at(&ctrl, t), at(&d1, t), at(&d2, t));
            let speed = c1.x.hypot(c1.y);
            let n = Vec2::new(-c1.y, c1.x) * (1.0 / speed);
            let kappa = (c1.x * c2.y - c1.y * c2.x) / speed.powi(3);
            // Each condition is `a + b·u ≥ 0`.
            let (mut lo, mut hi) = (0.0_f64, d);
            for (a, b) in [
                (c.x, n.x),
                (c.y - 0.05 - 0.8 * (c.x - hit), n.y - 0.8 * n.x),
            ] {
                if b > 0.0 {
                    lo = lo.max(-a / b);
                } else if b < 0.0 {
                    hi = hi.min(-a / b);
                } else if a < 0.0 {
                    hi = lo;
                }
            }
            if hi <= lo {
                return 0.0;
            }
            speed * (section(kappa, hi) - section(kappa, lo))
        };
        adaptive_simpson(&strip, -0.15, 1.0, 1e-12)
    };
    // A chamfer d − u deep, and a fillet d − s deep with s = √(d² − w²), w = d − u, whose
    // `∫ s du = −m` and `∫ u·s du = −d·m − s³/3` with m = (w·s + d²·asin(w/d))/2.
    let chamfer = removed(&|k, u| d * u - (1.0 + d * k) * u * u / 2.0 + k * u.powi(3) / 3.0);
    let fillet = removed(&|k, u| {
        let w = d - u;
        let s = (d * d - w * w).max(0.0).sqrt();
        let m = (w * s + d * d * (w / d).clamp(-1.0, 1.0).asin()) / 2.0;
        d * (u - k * u * u / 2.0) + m - k * (d * m + s.powi(3) / 3.0)
    });

    for (out, want) in [
        (chamfer_edges(&part, &[rim], d, "c"), chamfer),
        (fillet_edges(&part, &[rim], d, "f"), fillet),
    ] {
        let out = out.unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let got = measure::volume(&part) - measure::volume(&out);
        assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
    }
}

#[test]
fn a_bevel_on_a_bezier_wall_that_starts_almost_still_folds_back_at_its_start() {
    // The wall's second point lies 1e-6 above its first, so the curve leaves its start at a speed
    // of 3e-6 and bends there as x − 10 = −10·(y/15)^(3/2), tighter than any radius: a bevel of 1
    // folds back past the centre of curvature.
    let p = Vec2::new;
    let profile = Profile::outline(vec![
        NamedSegment::line(p(0.0, -5.0), p(10.0, -5.0), "base"),
        NamedSegment::line(p(10.0, -5.0), p(10.0, 0.0), "right"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![p(10.0, 0.0), p(10.0, 1e-6), p(10.0, 5.0), p(0.0, 10.0)],
                weights: vec![1.0; 4],
            },
            "arc",
        ),
        NamedSegment::line(p(0.0, 10.0), p(0.0, -5.0), "left"),
    ]);
    let plate = extrude(&profile, &Frame::WORLD, 6.0, "p").unwrap();
    let rim = measure::edge_at(&plate, Point3::new(8.125, 5.0, 6.0))
        .unwrap()
        .0;
    assert!(matches!(
        chamfer_edges(&plate, &[rim], 1.0, "c"),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn a_straight_bevel_reaches_the_wall_after_a_short_hollow() {
    let frame = |x, y| Frame::WORLD.translated(Vec3::new(x, y, 0.0));
    let block = primitive::block(&frame(-20.0, 0.0), Vec3::new(27.0, 30.0, 10.0), "b").unwrap();
    let hole = primitive::cylinder(&frame(7.0, -24.0), 25.0, 10.0, "h").unwrap();
    let body = boolean::difference(&block, &hole).unwrap();
    let edge = measure::edge_at(&body, Point3::new(-10.0, 0.0, 10.0))
        .unwrap()
        .0;
    let d = 1.25;
    let out = chamfer_edges(&body, &[edge], d, "c").unwrap();

    // The hollow takes √(25² − y²) from the 27 mm run at height y above its centre,
    // from y = 24 to 25. The bevel there is 24 + d − y deep.
    let area = (625.0 * (7.0_f64 / 25.0).asin() - 24.0 * 7.0) / 2.0;
    let want = 27.0 * d * d / 2.0 - (24.0 + d) * area + 7.0_f64.powi(3) / 3.0;
    let got = measure::volume(&body) - measure::volume(&out);
    assert!((got - want).abs() < 1e-6, "removed {got}, want {want}");
}

/// A shaft of radius 5 and 12 high with a flat at x = 4 and, `twin`, its mirror at x = −4, the
/// upright edges of each flat bevelled by `b`; with the arc rim through (−5, 0, 12), or through
/// (0, 5, 12) between twin flats.
fn bevelled_shaft(b: f64, twin: bool) -> (Brep, EdgeId) {
    let a = 0.8_f64.acos();
    let (y, x) = (Vec2::new(0.0, 3.0), Vec2::new(4.0, 0.0));
    let outline = if twin {
        vec![
            NamedSegment::arc(Vec2::ZERO, 5.0, a, PI - 2.0 * a, "top"),
            NamedSegment::line(y - x, -y - x, "left"),
            NamedSegment::arc(Vec2::ZERO, 5.0, PI + a, PI - 2.0 * a, "bottom"),
            NamedSegment::line(x - y, x + y, "right"),
        ]
    } else {
        vec![
            NamedSegment::arc(Vec2::ZERO, 5.0, a, 2.0 * (PI - a), "arc"),
            NamedSegment::line(x - y, x + y, "flat"),
        ]
    };
    let shaft = extrude(&Profile::outline(outline), &Frame::WORLD, 12.0, "d").unwrap();
    let sides: &[f64] = if twin { &[4.0, -4.0] } else { &[4.0] };
    let uprights: Vec<EdgeId> = sides
        .iter()
        .flat_map(|&x| [3.0, -3.0].map(|y| Point3::new(x, y, 6.0)))
        .map(|p| measure::edge_at(&shaft, p).unwrap().0)
        .collect();
    let body = chamfer_edges(&shaft, &uprights, b, "upright").unwrap();
    let on_rim = if twin {
        Point3::new(0.0, 5.0, 12.0)
    } else {
        Point3::new(-5.0, 0.0, 12.0)
    };
    let rim = measure::edge_at(&body, on_rim).unwrap().0;
    (body, rim)
}

/// What a blend `d` deep on the rim of [`bevelled_shaft`] takes, `deep(u)` high at depth u in from
/// the rim. Each bevel runs from 3 − b up the flat to the point of the rim a chord of b from the
/// flat's corner, and its plane lies h from the axis. The circle of radius q = 5 − u holds
/// material round from the first wall it meets on the upper half, at polar angle θ, to its mirror
/// in y = 0, or in x = 0 between twin flats: the bevel's plane where q reaches the bevel's end on
/// the flat, past that end the flat.
fn bevelled_rim_takes(b: f64, twin: bool, deep: &dyn Fn(f64) -> f64, d: f64) -> f64 {
    let tip = 0.8_f64.acos() + 2.0 * (b / 10.0).asin();
    let (dx, dy) = (5.0 * tip.cos() - 4.0, 5.0 * tip.sin() - (3.0 - b));
    let (nx, ny) = (dy / dx.hypot(dy), -dx / dx.hypot(dy));
    let (h, phi) = (4.0 * nx + (3.0 - b) * ny, ny.atan2(nx));
    let end = 4.0_f64.hypot(3.0 - b);
    let f = |u: f64| {
        let q = 5.0 - u;
        let theta = if q >= end {
            phi + (h / q).acos()
        } else {
            (4.0 / q).acos()
        };
        let arc = if twin {
            PI - 2.0 * theta
        } else {
            2.0 * (PI - theta)
        };
        q * arc * deep(u)
    };
    let kink = (5.0 - end).min(d);
    adaptive_simpson(&f, 0.0, kink, 1e-12) + adaptive_simpson(&f, kink, d, 1e-12)
}

/// Blends `round` or not, `d` deep, on the rim of [`bevelled_shaft`] with bevels of `b`, each
/// checked against [`bevelled_rim_takes`].
fn rim_blends_past_bevels(twin: bool, cases: &[(f64, bool, f64)]) {
    for &(b, round, d) in cases {
        let (body, rim) = bevelled_shaft(b, twin);
        let (out, want) = if round {
            let want = bevelled_rim_takes(b, twin, &|u| d - (2.0 * d * u - u * u).sqrt(), d);
            (fillet_edges(&body, &[rim], d, "rim"), want)
        } else {
            let want = bevelled_rim_takes(b, twin, &|u| d - u, d);
            (chamfer_edges(&body, &[rim], d, "rim"), want)
        };
        let what = format!("bevel {b}, round {round}, d {d}");
        let out = out.unwrap_or_else(|e| panic!("{what}: {e}"));
        assert!(
            check::check(&out).is_empty(),
            "{what}: {:?}",
            check::check(&out)
        );
        let got = measure::volume(&body) - measure::volume(&out);
        assert!(
            (got - want).abs() < 1e-6,
            "{what}: removed {got}, want {want}"
        );
    }
}

#[test]
fn a_rim_blend_runs_on_past_short_bevels_to_the_flat() {
    // With bevels of 1 the bevel's plane lies 4.4533 from the axis, nearer than the circle of the
    // top contact of a blend deeper than 0.5467, while the flat past the bevel's end still meets
    // that circle. A blend a little shallower meets the bevel's plane only past the bevel's end,
    // after the flat. Smaller bevels leave the section far from their planes.
    rim_blends_past_bevels(
        false,
        &[
            (1.0, false, 0.75),
            (1.0, true, 0.75),
            (1.0, false, 0.546),
            (0.05, false, 0.75),
            (0.5, true, 0.95),
        ],
    );
}

#[test]
fn a_rim_blend_between_two_flats_runs_on_past_small_bevels() {
    // The top arc alone, between flats at x = ±4. Each end stops on its own flat, short of y = 0,
    // and leaves the bottom arc's rim sharp.
    rim_blends_past_bevels(true, &[(0.1, false, 0.95), (0.02, true, 0.9)]);
}

#[test]
fn a_rim_blend_past_a_bevel_is_refused_where_no_one_flat_ends_it() {
    let refused = |r: springrep::Result<Brep>, what: &str| {
        assert!(
            matches!(r, Err(Error::InvalidInput(_))),
            "{what}: {:?}",
            r.map(|b| measure::volume(&b))
        );
    };

    // The concave rim of a hole of radius 3.5 that breaks out of a plate's side and its end. A
    // blend of 1.5 on its floor runs on under the side it ends on.
    let plate = primitive::block(&Frame::WORLD, Vec3::new(19.0, 19.0, 11.0), "p").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(1.0, 16.0, 5.5));
    let hole = primitive::cylinder(&at, 3.5, 11.0, "h").unwrap();
    let body = boolean::difference(&plate, &hole).unwrap();
    let edge = measure::edge_at(&body, Point3::new(4.5, 16.0, 5.5))
        .unwrap()
        .0;
    refused(chamfer_edges(&body, &[edge], 1.5, "c"), "cove chamfer");
    refused(fillet_edges(&body, &[edge], 1.5, "f"), "cove fillet");

    // A shaft of radius 5 with a shallow flat at x = 4.5, one of its uprights bevelled, and a
    // deeper flat at x = −3. The top contact of a blend of 0.75 on the top arc passes under the
    // whole shallow flat and the bottom arc's rim, which it is not to take.
    let (a1, a2) = ((4.5_f64 / 5.0).acos(), (3.0_f64 / 5.0).acos());
    let (y1, y2) = (5.0 * a1.sin(), 5.0 * a2.sin());
    let outline = vec![
        NamedSegment::arc(Vec2::ZERO, 5.0, a1, PI - a2 - a1, "top"),
        NamedSegment::line(Vec2::new(-3.0, y2), Vec2::new(-3.0, -y2), "left"),
        NamedSegment::arc(Vec2::ZERO, 5.0, PI + a2, PI - a2 - a1, "bottom"),
        NamedSegment::line(Vec2::new(4.5, -y1), Vec2::new(4.5, y1), "right"),
    ];
    let shaft = extrude(&Profile::outline(outline), &Frame::WORLD, 12.0, "d").unwrap();
    let upright = measure::edge_at(&shaft, Point3::new(4.5, y1, 6.0))
        .unwrap()
        .0;
    let body = chamfer_edges(&shaft, &[upright], 0.3, "u").unwrap();
    let top = measure::edge_at(&body, Point3::new(0.0, 5.0, 12.0))
        .unwrap()
        .0;
    refused(
        chamfer_edges(&body, &[top], 0.75, "c"),
        "under a shallow flat",
    );

    // Long bevels from the rim's ends at (−3, ±4) to a flat at x = 2. The bevel's plane comes
    // nearest the axis on the bevel itself, so the circles of the top contact of a blend of 1.7 or
    // more meet it twice, and the flat is not the one face past it that ends the section.
    let (p, q) = (Vec2::new(-3.0, 4.0), Vec2::new(2.0, 3.0));
    let flip = |v: Vec2| Vec2::new(v.x, -v.y);
    let start = p.y.atan2(p.x);
    let outline = vec![
        NamedSegment::arc(Vec2::ZERO, 5.0, start, 2.0 * (PI - start), "arc"),
        NamedSegment::line(flip(p), flip(q), "lower"),
        NamedSegment::line(flip(q), q, "flat"),
        NamedSegment::line(q, p, "upper"),
    ];
    let shaft = extrude(&Profile::outline(outline), &Frame::WORLD, 12.0, "s").unwrap();
    let rim = measure::edge_at(&shaft, Point3::new(-5.0, 0.0, 12.0))
        .unwrap()
        .0;
    for d in [1.7, 2.5] {
        refused(
            chamfer_edges(&shaft, &[rim], d, "c"),
            &format!("long bevels, {d}"),
        );
    }
}

/// A quarter disc of radius `r` about the origin, `h` high, its rim the circle's arc or the
/// rational quadratic Bézier with middle weight cos 45°, the same arc.
fn quarter_disc(r: f64, h: f64, spline: bool) -> Brep {
    let (x, y) = (Vec2::new(r, 0.0), Vec2::new(0.0, r));
    let rim = if spline {
        let arc = Segment::Bezier {
            ctrl: vec![x, x + y, y],
            weights: vec![1.0, FRAC_1_SQRT_2, 1.0],
        };
        NamedSegment::new(arc, "rim")
    } else {
        NamedSegment::arc(Vec2::ZERO, r, 0.0, PI / 2.0, "rim")
    };
    let outline = vec![
        NamedSegment::line(Vec2::ZERO, x, "x"),
        rim,
        NamedSegment::line(y, Vec2::ZERO, "y"),
    ];
    extrude(&Profile::outline(outline), &Frame::WORLD, h, "p").unwrap()
}

/// What a bevel of `d` takes off `body` along the edge through `at`, as built and read back from
/// STEP where `both`, each result checked; `what` names it in a failure.
fn bevelled(body: &Brep, at: Point3, d: f64, both: bool, what: &str) -> Vec<f64> {
    let text = step::write(body, "disc").unwrap();
    let back = step::read(text.as_bytes(), "disc").unwrap().brep;
    let inputs = if both { vec![body, &back] } else { vec![body] };
    inputs
        .into_iter()
        .map(|b| {
            let edge = measure::edge_at(b, at).unwrap().0;
            let out = chamfer_edges(b, &[edge], d, "c").unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(
                check::check(&out).is_empty(),
                "{what}: {:?}",
                check::check(&out)
            );
            measure::volume(b) - measure::volume(&out)
        })
        .collect()
}

#[test]
fn a_bevel_on_a_rational_quadratic_rim_ends_where_its_contact_touches_a_hole() {
    // A quarter disc of radius R, 5·d high, less an upright hole of radius d about (R, 0), read
    // back from STEP too. Bevelled by d along its top rim, the top contact, the circle of radius R − d,
    // touches the hole at (R − d, 0), where the hole's top edge meets the flat side, past the
    // rim's start. At radius q the bevel is q − (R − d) deep, and it runs from where the circle
    // of q leaves the hole, at the angle θ with cos θ = (q² + R² − d²)/(2Rq), to π/2. The
    // integral is taken in q = R − d + d·t², which eases the square root at the touch. A hole
    // about (0, R) instead, past the rim's end, and the bottom rim beside the hole about (R, 0),
    // take the same by symmetry; holes about both take what both take from the whole bevel
    // `π/2·∫ q·(q − R + d) dq`. The fit holds the bevel to a tenth of the tolerance, so the volume
    // to that times the bevel's area.
    for (r, d) in [(10.0, 1.0), (50.0, 5.0), (100.0, 1.0)] {
        let h = 5.0 * d;
        let hole = |c: Vec2, id: &str| {
            let frame = Frame::WORLD.translated(-Vec3::Z);
            extrude(&Profile::circle(c, 2.0 * d), &frame, h + 2.0, id).unwrap()
        };
        let (x, y) = (Vec2::new(r, 0.0), Vec2::new(0.0, r));
        let removed = |t: f64| {
            let q = r - d + d * t * t;
            let cos = ((q * q + r * r - d * d) / (2.0 * r * q)).min(1.0);
            q * (PI / 2.0 - cos.acos()) * (q - (r - d)) * 2.0 * d * t
        };
        let one = adaptive_simpson(&removed, 0.0, 1.0, 1e-13);
        let lo = r - d;
        let whole = PI / 2.0 * ((r.powi(3) - lo.powi(3)) / 3.0 - lo * (r * r - lo * lo) / 2.0);
        let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * d * PI / 2.0 * (r - d / 2.0);
        let mid = FRAC_1_SQRT_2 * r;
        let (top, bottom) = (Point3::new(mid, mid, h), Point3::new(mid, mid, 0.0));
        for spline in [false, true] {
            let disc = quarter_disc(r, h, spline);
            let at_x = boolean::difference(&disc, &hole(x, "h")).unwrap();
            let at_y = boolean::difference(&disc, &hole(y, "h")).unwrap();
            let at_both = boolean::difference(&at_x, &hole(y, "g")).unwrap();
            for (scene, body, edge, want) in [
                ("hole at the start", &at_x, top, one),
                ("hole at the end", &at_y, top, one),
                ("bottom rim", &at_x, bottom, one),
                ("holes at both ends", &at_both, top, 2.0 * one - whole),
            ] {
                let what = format!("R {r} spline {spline} {scene}");
                for got in bevelled(body, edge, d, true, &what) {
                    assert!(
                        (got - want).abs() < allowed,
                        "{what}: removed {got}, want {want}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_bevel_ends_where_its_contact_touches_a_hole_a_few_millionths_from_the_origin() {
    // The rational quadratic disc of radius R = 50 less its hole of radius d = 5 about (R, 0), as
    // above, moved so that the touch at (R − d, 0, h) lies a few millionths from the origin. The
    // point's coordinates round far finer there than the hole's radius, and the bevel takes the
    // same as where it was.
    let (r, d) = (50.0, 5.0);
    let h = 5.0 * d;
    let frame = Frame::WORLD.translated(-Vec3::Z);
    let hole = extrude(
        &Profile::circle(Vec2::new(r, 0.0), 2.0 * d),
        &frame,
        h + 2.0,
        "h",
    )
    .unwrap();
    let mut body = boolean::difference(&quarter_disc(r, h, true), &hole).unwrap();
    let shift = Vec3::new(1e-6 - (r - d), 2e-6, -3e-6 - h);
    body.transform(&Transform::translation(shift));
    let removed = |t: f64| {
        let q = r - d + d * t * t;
        let cos = ((q * q + r * r - d * d) / (2.0 * r * q)).min(1.0);
        q * (PI / 2.0 - cos.acos()) * (q - (r - d)) * 2.0 * d * t
    };
    let want = adaptive_simpson(&removed, 0.0, 1.0, 1e-13);
    let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * d * PI / 2.0 * (r - d / 2.0);
    let mid = FRAC_1_SQRT_2 * r;
    let at = Point3::new(mid, mid, h) + shift;
    for got in bevelled(&body, at, d, false, "moved") {
        assert!((got - want).abs() < allowed, "removed {got}, want {want}");
    }
}

#[test]
fn a_bevel_ends_where_its_contact_touches_a_hole_moved_by_less_than_its_rounding() {
    // The rational quadratic disc of radius R = 10 less its hole of radius d = 1 about (R, 0), as
    // above, the hole moved along x by a few hundredths of a femtometre, under the rounding of the
    // touch's coordinates. Moved out, the top contact passes the hole that far off; moved in, it
    // crosses it twice that close. Either way it touches the hole as far as the arithmetic can
    // tell, and the bevel takes what it takes where the two touch.
    let (r, d) = (10.0, 1.0);
    let h = 5.0 * d;
    let removed = |t: f64| {
        let q = r - d + d * t * t;
        let cos = ((q * q + r * r - d * d) / (2.0 * r * q)).min(1.0);
        q * (PI / 2.0 - cos.acos()) * (q - (r - d)) * 2.0 * d * t
    };
    let want = adaptive_simpson(&removed, 0.0, 1.0, 1e-13);
    let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * d * PI / 2.0 * (r - d / 2.0);
    let mid = FRAC_1_SQRT_2 * r;
    for moved in [-4e-14, 1e-14, 4e-14] {
        let frame = Frame::WORLD.translated(-Vec3::Z);
        let circle = Profile::circle(Vec2::new(r + moved, 0.0), 2.0 * d);
        let hole = extrude(&circle, &frame, h + 2.0, "h").unwrap();
        let body = boolean::difference(&quarter_disc(r, h, true), &hole).unwrap();
        let what = format!("hole moved {moved}");
        for got in bevelled(&body, Point3::new(mid, mid, h), d, true, &what) {
            assert!(
                (got - want).abs() < allowed,
                "{what}: removed {got}, want {want}"
            );
        }
    }
}

#[test]
fn a_bevel_on_a_rational_quadratic_rim_ends_where_its_side_contact_touches_a_cross_bore() {
    // The quarter disc of radius R = 10, 5 high, less a bore of radius d = 1 along x about the
    // line y = 0 at the top, or along y about x = 0, read back from STEP too. Bevelled by d along
    // the top rim, the contact on the side, the circle of radius R at height 5 − d, touches the
    // bore at the rim's start, or its end. At radius q and angle φ from the bore the bevel is
    // q − (R − d) deep, and the bore has taken `√(d² − q² sin² φ)` of that off the top where
    // q sin φ < d. So the bevel takes `∫ q·((q − R + d)·π/2 − ∫ min(q − R + d, √(d² − q² sin² φ))
    // dφ) dq`: the inner integral is q − R + d out to φ₂, where the root falls to it, and the root
    // from there to φ₁ = asin(d/q), taken in φ = φ₁ − (φ₁ − φ₂)·w², which eases it at φ₁; the
    // outer one in q = R − d + d·t².
    let (r, d, h) = (10.0, 1.0, 5.0);
    let removed = |t: f64| {
        let q = r - d + d * t * t;
        let deep = q - (r - d);
        let (far, near) = ((d / q).asin(), ((d * d - deep * deep).sqrt() / q).asin());
        let root = |w: f64| {
            let phi = far - (far - near) * w * w;
            (d * d - (q * phi.sin()).powi(2)).max(0.0).sqrt() * 2.0 * (far - near) * w
        };
        let taken = deep * near + adaptive_simpson(&root, 0.0, 1.0, 1e-14);
        q * (deep * PI / 2.0 - taken) * 2.0 * d * t
    };
    let want = adaptive_simpson(&removed, 0.0, 1.0, 1e-12);
    let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * d * PI / 2.0 * (r - d / 2.0);
    let mid = FRAC_1_SQRT_2 * r;
    for spline in [false, true] {
        let disc = quarter_disc(r, h, spline);
        for (end, origin, axis) in [
            ("start", Point3::new(r - 3.0, 0.0, h), Vec3::X),
            ("end", Point3::new(0.0, r - 3.0, h), Vec3::Y),
        ] {
            let frame = Frame::from_axis(origin, axis).unwrap();
            let bore = primitive::cylinder(&frame, d, 6.0, "b").unwrap();
            let body = boolean::difference(&disc, &bore).unwrap();
            let what = format!("spline {spline} bore at the {end}");
            for got in bevelled(&body, Point3::new(mid, mid, h), d, true, &what) {
                assert!(
                    (got - want).abs() < allowed,
                    "{what}: removed {got}, want {want}"
                );
            }
        }
    }
}

#[test]
fn a_bevel_on_a_rational_quadratic_rim_ends_where_its_contact_crosses_a_hole_twice_close_by() {
    // The discs above, the hole's radius ρ = d + 1e-9: the top contact crosses the hole twice,
    // about 1e-4 apart either side of (R − d, 0), and the bevel ends on the crossing in the disc.
    // It takes the same integral, with cos θ = (q² + R² − ρ²)/(2Rq).
    for (r, d) in [(10.0, 1.0), (50.0, 5.0)] {
        let (h, rho) = (5.0 * d, d + 1e-9);
        let frame = Frame::WORLD.translated(-Vec3::Z);
        let hole = extrude(
            &Profile::circle(Vec2::new(r, 0.0), 2.0 * rho),
            &frame,
            h + 2.0,
            "h",
        )
        .unwrap();
        let removed = |t: f64| {
            let q = r - d + d * t * t;
            let cos = (q * q + r * r - rho * rho) / (2.0 * r * q);
            q * (PI / 2.0 - cos.acos()) * (q - (r - d)) * 2.0 * d * t
        };
        let want = adaptive_simpson(&removed, 0.0, 1.0, 1e-13);
        let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * d * PI / 2.0 * (r - d / 2.0);
        let mid = FRAC_1_SQRT_2 * r;
        for spline in [false, true] {
            let body = boolean::difference(&quarter_disc(r, h, spline), &hole).unwrap();
            let what = format!("R {r} spline {spline}");
            for got in bevelled(&body, Point3::new(mid, mid, h), d, true, &what) {
                assert!(
                    (got - want).abs() < allowed,
                    "{what}: removed {got}, want {want}"
                );
            }
        }
    }
}

/// A quarter disc of radius 10, 6 high, its rim the circle's arc or the rational quadratic,
/// standing on a 4 high slab, less an upright hole of radius `rho` about (10, 0).
fn boss_by_a_hole(spline: bool, rho: f64) -> Brep {
    let slab = extrude(
        &Profile::rect(Vec2::new(15.0, 15.0), 30.0, 30.0),
        &Frame::WORLD,
        4.0,
        "b",
    )
    .unwrap();
    let mut disc = quarter_disc(10.0, 6.0, spline);
    disc.transform(&Transform::translation(Vec3::Z * 4.0));
    let frame = Frame::WORLD.translated(-Vec3::Z);
    let circle = Profile::circle(Vec2::new(10.0, 0.0), 2.0 * rho);
    let hole = extrude(&circle, &frame, 12.0, "h").unwrap();
    boolean::difference(&boolean::union(&slab, &disc).unwrap(), &hole).unwrap()
}

/// The angle round the origin the hole of radius `rho` about (10, 0) leaves of the quarter
/// circle of radius `q` about it.
fn left_by_the_hole(q: f64, rho: f64) -> f64 {
    PI / 2.0 - ((q * q + 100.0 - rho * rho) / (20.0 * q)).acos()
}

#[test]
fn bevels_on_a_rational_quadratic_rim_and_foot_end_where_their_contacts_cross_a_hole_close_by() {
    // The boss of radius 10 on its slab, less a hole of radius ρ a little over 1 about (10, 0),
    // built and read back from STEP. Bevelled by 1 along the boss's top rim, the top contact, the
    // circle of radius 9, crosses the hole twice close by (9, 0); along its foot, the contact on
    // the slab, the circle of radius 11, crosses it twice close by (11, 0). At radius q the angle
    // the hole leaves is A(q) = π/2 − acos((q² + 100 − ρ²)/(20q)), and the bevel is
    // 1 − |q − 10| deep: the rim's takes `∫ q·A(q)·(q − 9) dq` over 9 to 10, and the foot's adds
    // `∫ q·A(q)·(11 − q) dq` over 10 to 11, integrated in q = 10 ∓ (1 − t²), which eases the
    // crossings' near touch. The fit holds each bevel to a tenth of the tolerance, so the volume
    // to that times the bevel's area.
    let mid = FRAC_1_SQRT_2 * 10.0;
    for rho in [1.0 + 1e-7, 1.0 + 1e-6, 1.0 + 1e-3, 1.1] {
        let rim = |t: f64| {
            let q = 9.0 + t * t;
            q * left_by_the_hole(q, rho) * t * t * 2.0 * t
        };
        let foot = |t: f64| {
            let q = 11.0 - t * t;
            q * left_by_the_hole(q, rho) * t * t * 2.0 * t
        };
        let rim = adaptive_simpson(&rim, 0.0, 1.0, 1e-13);
        let foot = -adaptive_simpson(&foot, 0.0, 1.0, 1e-13);
        for (spline, kind) in [(false, "arc"), (true, "rational quadratic")] {
            let body = boss_by_a_hole(spline, rho);
            for (name, z, want, area) in [("rim", 10.0, rim, 9.5), ("foot", 4.0, foot, 10.5)] {
                let what = format!("{kind} ρ {rho} {name}");
                let allowed = 0.1 * tol::LINEAR * 2f64.sqrt() * PI / 2.0 * area;
                for got in bevelled(&body, Point3::new(mid, mid, z), 1.0, true, &what) {
                    assert!(
                        (got - want).abs() < allowed,
                        "{what}: removed {got}, want {want}"
                    );
                }
            }
        }
    }
}

#[test]
fn rounds_on_a_rational_quadratic_rim_and_foot_end_where_their_contacts_cross_a_hole_close_by() {
    // The same bosses rounded by 1 along their rim and foot. The rim's round has its centres on
    // the circle of radius 9 at height 9, and at radius q = 9 + sin φ takes 1 − cos φ off the
    // top; the foot's has them on the circle of radius 11 at height 5, and at q = 11 − sin φ adds
    // 1 − cos φ to the slab. So each takes or adds `∫ q·A(q)·(1 − cos φ)·cos φ dφ` over a
    // quarter turn, integrated in φ = πt²/2, which eases the crossings' near touch at φ = 0.
    let mid = FRAC_1_SQRT_2 * 10.0;
    for rho in [1.0 + 1e-6, 1.0 + 1e-3] {
        let round = |from: f64, way: f64| {
            let f = |t: f64| {
                let phi = PI / 2.0 * t * t;
                let q = from + way * phi.sin();
                q * left_by_the_hole(q, rho) * (1.0 - phi.cos()) * phi.cos() * PI * t
            };
            adaptive_simpson(&f, 0.0, 1.0, 1e-13)
        };
        let (rim, foot) = (round(9.0, 1.0), -round(11.0, -1.0));
        for (spline, kind) in [(false, "arc"), (true, "rational quadratic")] {
            let body = boss_by_a_hole(spline, rho);
            for (name, z, want, area) in [("rim", 10.0, rim, 9.5), ("foot", 4.0, foot, 10.5)] {
                let what = format!("{kind} ρ {rho} {name}");
                let edge = measure::edge_at(&body, Point3::new(mid, mid, z)).unwrap().0;
                let out = fillet_edges(&body, &[edge], 1.0, "f")
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                assert!(check::check(&out).is_empty(), "{what}");
                let got = measure::volume(&body) - measure::volume(&out);
                let allowed = 0.1 * tol::LINEAR * PI / 2.0 * PI / 2.0 * area;
                assert!(
                    (got - want).abs() < allowed,
                    "{what}: removed {got}, want {want}"
                );
            }
        }
    }
}

/// A plate on `frame` whose straight rim, `len` long up to the origin, turns `kink` away from the
/// plate into a hollow of radius `r`, and the hollow's centre.
fn rim_into_a_hollow(frame: &Frame, kink: f64, r: f64, len: f64) -> (Brep, Vec2) {
    let radial = |t: f64| Vec2::new(t.cos(), t.sin()) * r;
    let start = PI / 2.0 - kink;
    let c = -radial(start);
    let end = c + radial(start - 0.6);
    let (a, b) = (Vec2::new(-len, 0.0), Vec2::new(-len, 40.0));
    let corner = Vec2::new(end.x + 1.0, 40.0);
    let profile = Profile::outline(vec![
        NamedSegment::line(a, Vec2::ZERO, "rim"),
        NamedSegment::arc(c, r, start, -0.6, "wall"),
        NamedSegment::line(end, corner, "right"),
        NamedSegment::line(corner, b, "back"),
        NamedSegment::line(b, a, "left"),
    ]);
    (extrude(&profile, frame, 10.0, "p").unwrap(), c)
}

/// What a bevel of setback `d` on that rim takes when it ends on the hollow's wall through the
/// vertex. At y in from the rim the bevel is d − y deep and runs from x = −len to
/// x = c.x + √(r² − (y − c.y)²). Integrated in u = y − c.y from −c.y to d − c.y.
fn bevel_into_a_hollow(c: Vec2, r: f64, len: f64, d: f64) -> f64 {
    let top = d - c.y;
    let integral = |u: f64| {
        let s = (r * r - u * u).sqrt();
        (len + c.x) * (top * u - u * u / 2.0)
            + top * (u * s + r * r * (u / r).asin()) / 2.0
            + s.powi(3) / 3.0
    };
    integral(top) - integral(-c.y)
}

/// Bevels each `(kink, r, len, d)` rim on `frame` and checks what it takes.
fn bevels_into_hollows(frame: &Frame, cases: &[(f64, f64, f64, f64)]) {
    for &(kink, r, len, d) in cases {
        let (plate, c) = rim_into_a_hollow(frame, kink.to_radians(), r, len);
        let at = frame.to_world(Vec3::new(-len / 2.0, 0.0, 10.0));
        let edge = measure::edge_at(&plate, at).unwrap().0;
        let out = chamfer_edges(&plate, &[edge], d, "c").unwrap();
        assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
        let got = measure::volume(&plate) - measure::volume(&out);
        let want = bevel_into_a_hollow(c, r, len, d);
        assert!(
            (got - want).abs() < 1e-6,
            "{kink}° r {r} d {d}: removed {got}, want {want}"
        );
    }
}

#[test]
fn a_straight_bevel_ending_on_a_hollow_stops_on_the_wall_through_its_vertex() {
    // The rim turns 30° away from the plate into a hollow of radius 15. The hollow's cylinder,
    // continued back over the rim, crosses each line along the strip twice, and the bevel ends on
    // the crossing on the vertex's side of its axis.
    bevels_into_hollows(
        &Frame::WORLD,
        &[(30.0, 15.0, 20.0, 1.5), (30.0, 15.0, 20.0, 2.0)],
    );
}

#[test]
fn a_straight_bevel_turned_across_the_trim_ends_on_the_hollow_alike() {
    // The same plates turned 45° about the vertical, square to neither side of the box the end is
    // trimmed within. The second hollow's axis lies just beyond the box's side behind the vertex,
    // its far crossings within the box's corner.
    let x = Vec3::new(1.0, 1.0, 0.0);
    let frame = Frame::new(Point3::ZERO, Vec3::Z, x).unwrap();
    bevels_into_hollows(&frame, &[(30.0, 15.0, 20.0, 2.0), (6.0, 100.0, 30.0, 0.51)]);
}

/// A quarter disc of radius 10, 12 high, grooved across its top by a cylinder of radius 7 along
/// x whose axis lies 18 up over y = 0, the volume left once the groove's edge on the round wall
/// is filleted `r`. A ball touching the wall from inside and the groove from outside has its
/// centre at y = t at `C = (√(a² − t²), t, 18 − √(b² − t²))`, with `a = 10 − r` and `b = 7 + r`,
/// out to `t = √(b² − 36)`, where its wall contact reaches the top.
///
/// By the divergence theorem the volume is `∮ x·n_x dA`, and only the wall and the fillet add to
/// it. The wall at angle ψ is kept up to the wall contact there, `t = a·sin ψ`, and to the top
/// past where that reaches it. The fillet at `t` is the shorter arc of the ball from
/// `u₀ = (C_x, t, 0)/a` to `u₁ = (0, −t, 18 − C_z)/b`, the angle φ apart, in the plane square to
/// `C′`; at `u` its area element is `r·φ·(|C′| − r·u·C″/|C′|) dθ dt`. It is kept below the top,
/// where `sin θφ ≤ k = (12 − C_z)·sin φ/(r·u₁_z)`: θ up to `asin k/φ`, and from `(π − asin k)/φ`.
/// The integral over `t` is split where `k` comes down to 1 and where the groove contact
/// reaches the top, `t = b·√13/7`.
fn grooved_and_filleted(r: f64) -> f64 {
    let (a, b) = (10.0 - r, 7.0 + r);
    let end = (b * b - 36.0).sqrt();
    let reach = (end / a).asin();
    let wall = adaptive_simpson(
        &|p: f64| 100.0 * p.cos().powi(2) * (18.0 - (b * b - (a * p.sin()).powi(2)).sqrt()),
        0.0,
        reach,
        1e-12,
    ) + 600.0 * (PI / 2.0 - reach - reach.sin() * reach.cos());
    let ball = |t: f64| {
        let (cx, d) = ((a * a - t * t).sqrt(), (b * b - t * t).sqrt());
        let (u0, u1) = (Vec3::new(cx / a, t / a, 0.0), Vec3::new(0.0, -t / b, d / b));
        let phi = u0.dot(u1).acos();
        let k = (d - 6.0) * phi.sin() / (r * u1.z);
        (cx, d, u0, u1, phi, k)
    };
    let arc = |t: f64, from: f64, to: f64| {
        let (cx, d, u0, u1, phi, _) = ball(t);
        let speed = Vec3::new(-t / cx, 1.0, t / d).norm();
        let bend = Vec3::new(-a * a / cx.powi(3), 0.0, b * b / d.powi(3));
        let along = |th: f64| {
            let u = (u0 * ((1.0 - th) * phi).sin() + u1 * (th * phi).sin()) / phi.sin();
            (cx + r * u.x) * u.x * r * phi * (speed - r * u.dot(bend) / speed)
        };
        adaptive_simpson(&along, from, to, 1e-13)
    };
    let kept = |t: f64| {
        let (.., phi, k) = ball(t);
        if k >= 1.0 {
            return arc(t, 0.0, 1.0);
        }
        let past = (PI - k.asin()) / phi;
        arc(t, 0.0, k.asin() / phi) + if past < 1.0 { arc(t, past, 1.0) } else { 0.0 }
    };
    let top = b * 13f64.sqrt() / 7.0;
    let (mut lo, mut hi) = (0.0, top);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if ball(mid).5 >= 1.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let sweep = [(0.0, lo), (lo, top), (top, end)]
        .into_iter()
        .map(|(p, q)| adaptive_simpson(&kept, p, q, 1e-11))
        .sum::<f64>();
    wall + sweep
}

#[test]
fn a_fillet_where_a_groove_meets_a_round_wall_runs_on_to_the_top_past_the_groove() {
    // From 2.31 the balls do not settle run on along the edge's curve, which turns back 7 across,
    // and the fillet runs on straight instead, cut at both ends of the edge: at the one on the
    // plane y = 0, square to the edge, the plane trims it along that cut. Turned 30° about x, the
    // trim lies only within the tolerance of the cut, a little past it here and short of it
    // there: the round ends on it all the same, one edge shared with the plane.
    let turn = Transform::rotation(Point3::ZERO, Vec3::X, PI / 6.0);
    for turned in [false, true] {
        let mut disc = quarter_disc(10.0, 12.0, false);
        let at = Frame::new(Point3::new(-2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let mut groove =
            extrude(&Profile::circle(Vec2::new(0.0, 18.0), 14.0), &at, 20.0, "g").unwrap();
        let mut on_edge = Point3::new(96f64.sqrt(), 2.0, 18.0 - 45f64.sqrt());
        if turned {
            disc.transform(&turn);
            groove.transform(&turn);
            on_edge = turn.point(on_edge);
        }
        let body = boolean::difference(&disc, &groove).unwrap();
        let edge = measure::edge_at(&body, on_edge).unwrap().0;
        for r in [2.3, 2.4, 2.5] {
            let out = fillet_edges(&body, &[edge], r, "f")
                .unwrap_or_else(|e| panic!("{turned} {r}: {e}"));
            assert!(
                check::check(&out).is_empty(),
                "{turned} {r}: {:?}",
                check::check(&out)
            );
            // The disc's six faces and the round, whole or cut at the edge's end on the top.
            let counts = (out.face_count(), out.edge_ids().count());
            assert!(
                matches!(counts, (7, 15) | (8, 18)),
                "{turned} {r}: {counts:?}"
            );
            let (got, want) = (measure::volume(&out), grooved_and_filleted(r));
            assert!(
                (got - want).abs() < 1e-7,
                "{turned} {r}: {got}, want {want}"
            );
        }
    }
}
