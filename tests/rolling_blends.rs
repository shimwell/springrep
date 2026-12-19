//! Fillets along edges no exact surface rounds, built round the rolling ball: the rim a rod, a
//! slot, a D and a bitten boss make on a sloping plane. Every point of each blend is held to its
//! radius from the curve the ball's centre runs on, worked by hand.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use springrep::{
    blend::{fillet, fillet_edges},
    boolean::{difference, unify, union},
    check,
    edit::draft,
    geom::{Curve, Surface},
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::faces_named,
    profile::{NamedSegment, PointsInterp, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

fn up(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn line(a: (f64, f64), b: (f64, f64), name: &str) -> NamedSegment {
    NamedSegment::line(Vec2::new(a.0, a.1), Vec2::new(b.0, b.1), name)
}

fn arc(center: (f64, f64), radius: f64, start: f64, sweep: f64, name: &str) -> NamedSegment {
    NamedSegment::arc(Vec2::new(center.0, center.1), radius, start, sweep, name)
}

/// A 20 × 20 block, its top cut to the plane z = 7.5 − x/4.
fn sloped_block() -> Brep {
    let block = extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let sections = [(4.0, 14.0, 16.0), (11.0, -14.0, 16.0)].map(|(z, x0, x1): (f64, f64, f64)| {
        Section::new(
            Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0),
            up(z),
        )
    });
    difference(&block, &loft(&sections, true, "slope").unwrap()).unwrap()
}

/// `profile` standing 14 high from the xy plane through the sloped block's top.
fn standing(profile: &Profile, id: &str) -> Brep {
    union(
        &sloped_block(),
        &extrude(profile, &up(0.0), 14.0, id).unwrap(),
    )
    .unwrap()
}

/// The sloped block with a ⌀6 hole up z through the slope, or a ⌀6 boss 14 high standing through
/// it: the rim on the slope is an ellipse.
fn sloped_rod(boss: bool) -> Brep {
    let circle = Profile::circle(Vec2::ZERO, 6.0);
    if boss {
        standing(&circle, "rod")
    } else {
        let rod = extrude(&circle, &up(0.0), 12.0, "rod").unwrap();
        difference(&sloped_block(), &rod).unwrap()
    }
}

/// How far `p` is from the circle ρ = 4 about the z axis lifted onto the plane z = 7.5 − x/4 +
/// `offset`, searched either side of `p`'s own angle.
fn from_lifted_circle(p: Vec3, offset: f64) -> f64 {
    let centre = |phi: f64| {
        let (x, y) = (4.0 * phi.cos(), 4.0 * phi.sin());
        Vec3::new(x, y, 7.5 - x / 4.0 + offset)
    };
    let (mut lo, mut hi) = (p.y.atan2(p.x) - 0.6, p.y.atan2(p.x) + 0.6);
    for _ in 0..200 {
        let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if centre(a).dist(p) < centre(c).dist(p) {
            hi = c;
        } else {
            lo = a;
        }
    }
    centre(0.5 * (lo + hi)).dist(p)
}

/// The points of edge `e` at 17 even steps of its parameter.
fn along(b: &Brep, e: EdgeId) -> Vec<Vec3> {
    let x = b.edge(e);
    let curve = x.curve.as_ref().unwrap();
    (0..=16)
        .map(|k| curve.eval(x.range.0 + (x.range.1 - x.range.0) * k as f64 / 16.0))
        .collect()
}

/// Points of a rolled face `f` in `along` steps along its chain, each row `across` steps from one
/// contact to the other: a fitted face's runs along `u` and across `v`; a cylinder built outright
/// runs along its `v` and across its `u`, a torus along its `u` and across its `v`, each over the
/// rectangle of parameters between its corners, its edges on parameter lines. A pipe built about
/// its centres' curve is stored as the pipe's B-spline surface, its circles whole in `v` (nine
/// control points round each): along all its `u`, across the `v` its contacts span, each row's
/// ends on its two contact edges.
fn rows(b: &Brep, f: FaceId, along: usize, across: usize) -> Vec<Vec<Vec3>> {
    let s = &b.face(f).surface;
    let corners = || -> Vec<Vec2> {
        let points: Vec<Vec3> = b
            .face(f)
            .loops
            .iter()
            .flat_map(|&lp| b.lp(lp).coedges.clone())
            .map(|c| b.vertex(b.coedge_start(c)).point)
            .collect();
        let first = s.project(points[0]);
        points.iter().map(|&p| s.project_near(p, first)).collect()
    };
    let span = |uv: &[Vec2], g: fn(&Vec2) -> f64| {
        let lo = uv.iter().map(g).fold(f64::INFINITY, f64::min);
        (lo, uv.iter().map(g).fold(f64::NEG_INFINITY, f64::max))
    };
    let ((u0, u1), (v0, v1)) = match s {
        Surface::Nurbs(n) if n.counts().1 == 9 => (n.domain().0, span(&corners(), |q| q.y)),
        Surface::Nurbs(n) => n.domain(),
        Surface::Cylinder(_) | Surface::Torus(_) => {
            let uv = corners();
            (span(&uv, |q| q.x), span(&uv, |q| q.y))
        }
        other => panic!(
            "a rolled face is fitted, a cylinder or a torus, not {}",
            other.kind()
        ),
    };
    let swap = matches!(s, Surface::Cylinder(_));
    // A pipe's contacts run along no parameter line: each row's ends are its two contact edges,
    // the ellipses, each at the same step along its own range.
    let ellipses: Vec<(&Curve, (f64, f64))> = b
        .face(f)
        .loops
        .iter()
        .flat_map(|&lp| b.lp(lp).coedges.clone())
        .map(|c| b.edge(b.coedge(c).edge))
        .filter_map(|x| match &x.curve {
            Some(c @ Curve::Ellipse(_)) => Some((c, x.range)),
            _ => None,
        })
        .collect();
    let pipe = matches!(s, Surface::Nurbs(n) if n.counts().1 == 9) && ellipses.len() == 2;
    (0..=along)
        .map(|i| {
            (0..=across)
                .map(|j| {
                    let (x, y) = (i as f64 / along as f64, j as f64 / across as f64);
                    if pipe && (j == 0 || j == across) {
                        let (c, (t0, t1)) = ellipses[usize::from(j == across)];
                        return c.eval(t0 + (t1 - t0) * x);
                    }
                    let (x, y) = if swap { (y, x) } else { (x, y) };
                    s.eval(u0 + (u1 - u0) * x, v0 + (v1 - v0) * y)
                })
                .collect()
        })
        .collect()
}

#[test]
fn a_rolling_ball_rounds_a_rod_through_a_slope() {
    // The ball rolls round the ellipse where the rod meets the plane z + x/4 = 7.5, so its centre
    // stays on the cylinder ρ = 3 + r, offset r from the plane: into the block round the hole,
    // above the slope round the boss. Every point of the blend lies r from that centre curve, and
    // each edge of the blend lies on its face.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    for boss in [false, true] {
        let b = fillet(&sloped_rod(boss), &[("rod.side", "slope.side")], r, "rim").unwrap();
        let b = unify(&b).unwrap();
        assert!(check::check(&b).is_empty());
        let plain = measure::volume(&unify(&sloped_rod(boss)).unwrap());
        let filled = measure::volume(&b);
        assert!(if boss { filled > plain } else { filled < plain });

        let offset = if boss { r * lean } else { -r * lean };
        let f = b
            .face_ids()
            .find(|&f| b.face(f).names.iter().any(|n| n.feature == "rim"))
            .expect("the blend face");
        let on_plane = |p: Vec3| ((p.z + p.x / 4.0 - 7.5) / lean).abs() < 1e-8;
        let on_rod = |p: Vec3| (p.x.hypot(p.y) - 3.0).abs() < 1e-8;
        for row in rows(&b, f, 200, 8) {
            for &p in &row {
                assert!(
                    (from_lifted_circle(p, offset) - r).abs() < 1e-8,
                    "boss {boss}: {p:?}"
                );
            }
            let (a, c) = (row[0], row[8]);
            assert!(
                on_plane(a) && on_rod(c) || on_rod(a) && on_plane(c),
                "boss {boss}: {a:?} {c:?}"
            );
        }
    }
}

#[test]
fn a_rolling_ball_rounds_a_rod_through_a_slope_in_one_face_run_on_round_its_whole_rim() {
    // The rod as above with its seam at +y, where the rim climbs. The section through the rim's
    // one vertex leans across the seam, so the rod's contact crosses it a little way along: the
    // loop's one cut. The round runs on through the vertex in the centres' path's length, all the
    // way round from that crossing back to it, in one face. Every point of it lies r from the
    // centre curve, its edges lie on the plane and the rod, and it takes the material and skin the
    // round with the seam at +x, where the rim runs level and the vertex is the cut, takes.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let on_plane = |p: Vec3| ((p.z + p.x / 4.0 - 7.5) / lean).abs() < 1e-8;
    let on_rod = |p: Vec3| (p.x.hypot(p.y) - 3.0).abs() < 1e-8;
    for boss in [false, true] {
        let rounded = |x: Vec3| {
            let rod = Profile::circle(Vec2::ZERO, 6.0);
            let base = Frame::new(Vec3::ZERO, Vec3::Z, x).unwrap();
            let body = if boss {
                union(&sloped_block(), &extrude(&rod, &base, 14.0, "rod").unwrap()).unwrap()
            } else {
                difference(&sloped_block(), &extrude(&rod, &base, 12.0, "rod").unwrap()).unwrap()
            };
            let b = fillet(&body, &[("rod.side", "slope.side")], r, "rim").unwrap();
            assert!(check::check(&b).is_empty(), "boss {boss}");
            b
        };
        let b = rounded(Vec3::Y);
        let blends: Vec<_> = b
            .face_ids()
            .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "rim"))
            .collect();
        assert_eq!(blends.len(), 1, "boss {boss}");
        let offset = if boss { r * lean } else { -r * lean };
        for row in rows(&b, blends[0], 400, 8) {
            for &p in &row {
                let d = from_lifted_circle(p, offset);
                assert!(
                    (d - r).abs() < 1e-8,
                    "boss {boss}: {p:?} lies {d} from the centres"
                );
            }
            let (a, c) = (row[0], row[8]);
            assert!(
                on_plane(a) && on_rod(c) || on_rod(a) && on_plane(c),
                "boss {boss}: {a:?} {c:?}"
            );
        }
        let level = rounded(Vec3::X);
        let (va, vb) = (measure::volume(&b), measure::volume(&level));
        assert!(
            (va - vb).abs() < 1e-9 * vb,
            "boss {boss}: volume {va} against {vb}"
        );
        let (aa, ab) = (measure::area(&b), measure::area(&level));
        assert!(
            (aa - ab).abs() < 1e-9 * ab,
            "boss {boss}: area {aa} against {ab}"
        );
    }
}

/// The sloped block with a slot 14 × 6 standing 14 high through it: flat sides y = ±3 for |x| ≤ 4
/// and round ends of radius 3 about (±4, 0).
fn sloped_slot() -> Brep {
    let slot = Profile::outline(vec![
        line((-4.0, -3.0), (4.0, -3.0), "mid_v_min"),
        arc((4.0, 0.0), 3.0, -FRAC_PI_2, PI, "e2_side"),
        line((4.0, 3.0), (-4.0, 3.0), "mid_v_max"),
        arc((-4.0, 0.0), 3.0, FRAC_PI_2, PI, "e1_side"),
    ]);
    standing(&slot, "slot")
}

#[test]
fn a_rolling_ball_rounds_a_slot_through_a_slope_across_its_tangent_faces() {
    // Round the slot's foot the ball touches the slope and, by turns, each flat side and each
    // round end, sliding from one onto the next where they meet tangentially. Its centre runs on
    // the slot's outline offset by r (half-width 4, ends of radius 4), lifted onto the plane r
    // above the slope; every point of the blend lies r from that curve.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let b = fillet(
        &sloped_slot(),
        &[("slot.mid_v_min", "slope.side")],
        r,
        "foot",
    )
    .unwrap();
    let b = unify(&b).unwrap();
    assert!(check::check(&b).is_empty());
    let plain = measure::volume(&unify(&sloped_slot()).unwrap());
    assert!(measure::volume(&b) > plain);

    let lift = |x: f64, y: f64| Vec3::new(x, y, 7.5 - x / 4.0 + r * lean);
    let to_segment = |p: Vec3, a: Vec3, c: Vec3| {
        let d = c - a;
        let t = ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
        (a + d * t).dist(p)
    };
    let to_arc = |p: Vec3, cx: f64, from: f64| {
        let at = |phi: f64| lift(cx + 4.0 * phi.cos(), 4.0 * phi.sin());
        let (mut lo, mut hi) = (from, from + PI);
        for _ in 0..200 {
            let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if at(a).dist(p) < at(c).dist(p) {
                hi = c;
            } else {
                lo = a;
            }
        }
        at(0.5 * (lo + hi)).dist(p)
    };
    let from_centres = |p: Vec3| {
        to_segment(p, lift(-4.0, 4.0), lift(4.0, 4.0))
            .min(to_segment(p, lift(-4.0, -4.0), lift(4.0, -4.0)))
            .min(to_arc(p, 4.0, -FRAC_PI_2))
            .min(to_arc(p, -4.0, FRAC_PI_2))
    };
    let on_slope = |p: Vec3| ((p.z + p.x / 4.0 - 7.5) / lean).abs() < 1e-8;
    let on_slot = |p: Vec3| {
        let wall = if p.x.abs() <= 4.0 {
            p.y.abs() - 3.0
        } else {
            (p.x.abs() - 4.0).hypot(p.y) - 3.0
        };
        wall.abs() < 1e-8
    };
    let blends: Vec<_> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "foot"))
        .collect();
    assert!(blends.len() >= 4, "{} blend faces", blends.len());
    for f in blends {
        for row in rows(&b, f, 40, 8) {
            for &p in &row {
                assert!((from_centres(p) - r).abs() < 1e-8, "{p:?}");
            }
            let (a, c) = (row[0], row[8]);
            assert!(
                on_slot(a) && on_slope(c) || on_slope(a) && on_slot(c),
                "{a:?} {c:?}"
            );
        }
    }
}

/// The sloped block with a D 14 high standing through it: the ⌀6 circle less its half x > 0, so
/// its round wall meets a flat back on the plane x = 0.
fn sloped_d() -> Brep {
    let d = Profile::outline(vec![
        arc((0.0, 0.0), 3.0, FRAC_PI_2, PI, "round_side"),
        line((0.0, -3.0), (0.0, 3.0), "back_u_min"),
    ]);
    standing(&d, "d")
}

#[test]
fn a_rolling_ball_round_an_open_curved_edge_is_trimmed_by_the_face_at_each_end() {
    // The D's round wall meets the slope in half an ellipse, ending at y = ±3 on its flat back,
    // which it leaves at about 14°. Past each end the ball rolls on between the same two surfaces,
    // so every point of the blend still lies r from the circle ρ = 4 lifted r above the slope;
    // the flat back trims it, so its trim curves lie on x = 0.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let b = fillet(&sloped_d(), &[("d.round_side", "slope.side")], r, "foot").unwrap();
    let b = unify(&b).unwrap();
    assert!(check::check(&b).is_empty());
    let plain = measure::volume(&unify(&sloped_d()).unwrap());
    assert!(measure::volume(&b) > plain);

    let blends: Vec<_> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "foot"))
        .collect();
    assert!(!blends.is_empty());
    let mut on_back = 0;
    for f in blends {
        let Surface::Nurbs(s) = &b.face(f).surface else {
            panic!("the blend is a NURBS surface");
        };
        // Sample the face itself: points of its surface inside its loops lie on the kept side.
        let ((u0, u1), (v0, v1)) = s.domain();
        for i in 0..=40 {
            let u = u0 + (u1 - u0) * i as f64 / 40.0;
            for j in 0..=8 {
                let p = s.eval(u, v0 + (v1 - v0) * j as f64 / 8.0);
                if p.x <= 0.0 {
                    assert!((from_lifted_circle(p, r * lean) - r).abs() < 1e-8, "{p:?}");
                }
            }
        }
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.coedge(c).edge;
                let points = along(&b, e);
                let on_plane = points.iter().all(|p| p.x.abs() < 1e-8);
                let at_back = points.iter().any(|p| p.x.abs() < 1e-3);
                let spline = matches!(b.edge(e).curve, Some(Curve::BSpline(_)));
                if at_back && !spline {
                    continue;
                }
                if on_plane {
                    on_back += 1;
                }
            }
        }
    }
    assert!(on_back >= 2, "{on_back} trim edges on the back");
}

/// The sloped block with a boss 14 high standing through it: the ⌀6 circle less the ⌀8 circle
/// about (5, 0), so its round wall meets a hollow back, the cylinder of radius 4 about x = 5, at
/// (1.8, ±2.4).
fn sloped_bitten() -> Brep {
    let (round, bite) = (2.4f64.atan2(1.8), 2.4f64.atan2(3.2));
    let boss = Profile::outline(vec![
        arc((0.0, 0.0), 3.0, round, TAU - 2.0 * round, "round_side"),
        arc((5.0, 0.0), 4.0, bite - PI, -2.0 * bite, "bite_side"),
    ]);
    standing(&boss, "boss")
}

#[test]
fn a_rolling_ball_round_an_open_curved_edge_ends_on_a_cylinder() {
    // The boss's round wall meets the slope in an arc of ellipse ending on its hollow back. The
    // ball rolls round it as round a full rod, its centre on the circle ρ = 4 lifted r above the
    // slope, and the back's cylinder trims it at each end: the trim curves lie on that cylinder.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let b = fillet(
        &sloped_bitten(),
        &[("boss.round_side", "slope.side")],
        r,
        "foot",
    )
    .unwrap();
    let b = unify(&b).unwrap();
    assert!(check::check(&b).is_empty());
    let plain = measure::volume(&unify(&sloped_bitten()).unwrap());
    assert!(measure::volume(&b) > plain);

    let off_back = |p: Vec3| (p.x - 5.0).hypot(p.y) - 4.0;
    let mut on_back = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == "foot") {
            continue;
        }
        let Surface::Nurbs(s) = &b.face(f).surface else {
            panic!("the blend is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        for i in 0..=40 {
            let u = u0 + (u1 - u0) * i as f64 / 40.0;
            for j in 0..=8 {
                let p = s.eval(u, v0 + (v1 - v0) * j as f64 / 8.0);
                if off_back(p) >= 0.0 {
                    assert!((from_lifted_circle(p, r * lean) - r).abs() < 1e-8, "{p:?}");
                }
            }
        }
        for &lp in &b.face(f).loops {
            for &c in &b.lp(lp).coedges {
                let e = b.coedge(c).edge;
                if !matches!(b.edge(e).curve, Some(Curve::BSpline(_))) {
                    continue;
                }
                if along(&b, e).iter().all(|&p| off_back(p).abs() < 1e-8) {
                    on_back += 1;
                }
            }
        }
    }
    assert!(on_back >= 2, "{on_back} trim edges on the back");
}

#[test]
fn a_rolling_ball_round_a_rim_whose_seam_lies_where_it_climbs_matches_one_where_it_is_level() {
    // The ⌀6 hole and boss through the slope z = 7.5 − x/4, the rod's seam at +x, where the rim
    // runs level and the section through its vertex stands square to the seam, or at +y, where
    // the rim climbs and the section through its vertex leans across the seam: there the
    // contact on the rod crosses the seam off the vertex. The round is the same solid both ways.
    let r = 1.0;
    for boss in [false, true] {
        let rounded = |x: Vec3| {
            let rod = Profile::circle(Vec2::ZERO, 6.0);
            let base = Frame::new(Vec3::ZERO, Vec3::Z, x).unwrap();
            let body = if boss {
                union(&sloped_block(), &extrude(&rod, &base, 14.0, "rod").unwrap()).unwrap()
            } else {
                difference(&sloped_block(), &extrude(&rod, &base, 12.0, "rod").unwrap()).unwrap()
            };
            let b = fillet(&body, &[("rod.side", "slope.side")], r, "rim").unwrap();
            assert!(check::check(&b).is_empty());
            (measure::volume(&b), measure::area(&b))
        };
        let (level, climbing) = (rounded(Vec3::X), rounded(Vec3::Y));
        assert!(
            (level.0 - climbing.0).abs() < 1e-9 * level.0,
            "boss {boss}: {level:?} {climbing:?}"
        );
        assert!(
            (level.1 - climbing.1).abs() < 1e-9 * level.1,
            "boss {boss}: {level:?} {climbing:?}"
        );
    }
}

#[test]
fn a_rolling_ball_round_a_closed_junction_across_a_seam_matches_one_clear_of_it() {
    use springrep::primitive::cylinder;
    // A tee: the bar of radius 6 along x joined by the stem of radius 3 up z, the saddle junction
    // rounded 1. With the bar's seam along its top the junction crosses it twice and the bar's
    // loop meets the chain in two runs; with the seam along its side the junction stays clear of
    // it. The round is the same solid both ways.
    let rounded = |bar_frame: Frame| {
        let bar = cylinder(&bar_frame, 6.0, 40.0, "bar").unwrap();
        let stem = cylinder(&Frame::WORLD, 3.0, 15.0, "stem").unwrap();
        let tee = union(&bar, &stem).unwrap();
        let b = fillet(&tee, &[("bar.side", "stem.side")], 1.0, "r").unwrap();
        assert!(check::check(&b).is_empty());
        (measure::volume(&b), measure::area(&b))
    };
    let start = Vec3::new(-20.0, 0.0, 0.0);
    let across = rounded(Frame::new(start, Vec3::X, Vec3::Z).unwrap());
    let clear = rounded(Frame::new(start, Vec3::X, Vec3::Y).unwrap());
    assert!(
        (across.0 - clear.0).abs() < 1e-9 * clear.0,
        "{across:?} {clear:?}"
    );
    assert!(
        (across.1 - clear.1).abs() < 1e-9 * clear.1,
        "{across:?} {clear:?}"
    );
}

#[test]
fn an_unequal_bevel_on_two_cones_meets_both_generators_at_the_seam() {
    use springrep::primitive::cone;
    let a = cone(&Frame::WORLD, 5., 0., 10., "a").unwrap();
    let axis = Vec3::new(3_f64.sqrt() / 2., 0., 0.5);
    let radial = Vec3::new(0.5000000000000002, 0., -axis.x);
    let tip = Vec3::new(0., 0., 3.);
    let tool = cone(
        &Frame::new(tip + axis * 10., -axis, radial).unwrap(),
        5.,
        0.,
        10.,
        "b",
    )
    .unwrap();
    let s = difference(&a, &tool).unwrap();
    let f = measure::face_at(&s, Vec3::new(-2.5, 0., 5.)).unwrap().0;
    // At the lower crossing in y=0 the outer generator is 2x+z=10,
    // the cutter's ray from its tip is axis + radial/2.
    let ray = axis + radial * 0.5;
    let at = tip + ray * (7. / (2. * ray.x + ray.z));
    let outer = at + Vec3::new(1., 0., -2.) / 5_f64.sqrt();
    let inner = at - ray.unit().unwrap() * 0.5;
    let mut picks = 0;
    for e in s
        .edge_ids()
        .filter(|&e| matches!(s.edge(e).curve, Some(Curve::Intersection(_))))
    {
        let b = springrep::blend::chamfer_two_edges(&s, e, f, 1., 0.5, "bevel").unwrap();
        assert!(check::check(&b).is_empty());
        for p in [outer, inner] {
            let (_, d) = measure::edge_at(&b, p).unwrap();
            assert!(d < 1e-7, "{p:?}: {d}");
        }
        picks += 1;
    }
    assert_eq!(picks, 2);
}

#[test]
fn a_tee_bevel_stands_square_to_the_cylinders_junction() {
    use springrep::primitive::cylinder;
    let bar = cylinder(
        &Frame::new(
            Vec3::new(-15., 0., 0.),
            Vec3::X,
            Vec3::new(0., FRAC_PI_2.cos(), -1.),
        )
        .unwrap(),
        6.,
        30.,
        "bar",
    )
    .unwrap();
    let r = 0.8 * 6.;
    for seam in [
        Vec3::X,
        Vec3::new(0.2841700787311104, -0.9587738869795915, 0.),
    ] {
        let stem = cylinder(
            &Frame::new(Vec3::ZERO, Vec3::Z, seam).unwrap(),
            r,
            14.,
            "stem",
        )
        .unwrap();
        let tee = union(&bar, &stem).unwrap();
        let junction = measure::edge_at(&tee, Vec3::new(r, 0., 6.)).unwrap().0;
        let b = springrep::blend::chamfer_edges(&tee, &[junction], 1., "bevel").unwrap();
        assert!(check::check(&b).is_empty());
        // At y = 0 the section is the xz plane. The contacts
        // are one unit out along the bar and one up the stem.
        for sign in [-1., 1.] {
            for p in [
                Vec3::new(sign * (r + 1.), 0., 6.),
                Vec3::new(sign * r, 0., 7.),
            ] {
                let (_, d) = measure::edge_at(&b, p).unwrap();
                assert!(d < 1e-7, "{p:?}: {d}");
            }
        }
    }
}

#[test]
fn a_rolling_ball_round_a_junction_from_where_a_seam_crosses_it_is_the_same_at_any_turn() {
    use springrep::primitive::cylinder;
    // A tee: the bar of radius 6 along x joined by the stem of radius 4.8 up z, the saddle
    // junction rounded 1. The junction's chain starts where the stem's seam crosses it, and the
    // ball's contact crosses the seam there, found a hair before the chain's end or after its
    // start as the arithmetic falls: either is the start. Turning the stem about its axis turns
    // only its seam, so every turn gives the same solid. The bar lies on its side as a quarter
    // turn about y in double precision leaves it, and the last turn is the one the conformance
    // suite's pipe tee draws.
    let rounded = |x: Vec3| {
        let bar = cylinder(
            &Frame::new(
                Vec3::new(-15.0, 0.0, 0.0),
                Vec3::X,
                Vec3::new(0.0, (FRAC_PI_2).cos(), 1.0),
            )
            .unwrap(),
            6.0,
            30.0,
            "bar",
        )
        .unwrap();
        let stem = cylinder(
            &Frame::new(Vec3::ZERO, Vec3::Z, x).unwrap(),
            0.8 * 6.0,
            14.0,
            "stem",
        )
        .unwrap();
        let tee = union(&bar, &stem).unwrap();
        // (−4.8, 0, 6) lies on both sides.
        let (junction, _) = measure::edge_at(&tee, Vec3::new(-4.8, 0.0, 6.0)).unwrap();
        let b = fillet_edges(&tee, &[junction], 1.0, "r").unwrap();
        assert!(check::check(&b).is_empty(), "{x:?}");
        (measure::volume(&b), measure::area(&b))
    };
    let clear = rounded(Vec3::new(1.0f64.cos(), 1.0f64.sin(), 0.0));
    let turns = [
        Vec3::X,
        Vec3::new(0.05f64.cos(), -0.05f64.sin(), 0.0),
        Vec3::new(0.9984183824565981, -0.05622040174838792, 0.0),
    ];
    for x in turns {
        let got = rounded(x);
        assert!(
            (got.0 - clear.0).abs() < 1e-9 * clear.0,
            "{x:?}: {got:?} {clear:?}"
        );
        assert!(
            (got.1 - clear.1).abs() < 1e-9 * clear.1,
            "{x:?}: {got:?} {clear:?}"
        );
    }
}

#[test]
fn a_rolling_ball_past_the_edge_of_a_spline_face_rolls_on_its_continuation() {
    use springrep::primitive::slab;
    // A slab on the square 20 × 20 whose spline top is the plane z = 5 + x/10 + y/20, its edge on
    // the front y = 0 rounded 1. The round is the cylinder along d = (1, 0, 1/10)/√1.01 whose
    // section turns through the angle φ between the faces' normals, of area tan(φ/2) − φ/2 past
    // the arc; the sides x = 0 and x = 20 trim it on a slant, each losing that section stretched
    // by √1.01. Past each side the ball rolls on the top's continuation beyond its parameters.
    let heights: Vec<Vec<f64>> = (0..4)
        .map(|i| (0..4).map(|j| 5.0 + (2 * i + j) as f64 / 3.0).collect())
        .collect();
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let body = slab(&Frame::WORLD, [20.0, 20.0], (&knots, &knots), &heights, "s").unwrap();
    let b = fillet(&body, &[("s.top", "s.front")], 1.0, "r").unwrap();
    assert!(check::check(&b).is_empty());
    // The round runs on past each side to its trim there in one face: the six faces and it.
    let rounds = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "r"))
        .count();
    assert_eq!((rounds, b.face_count()), (1, 7));
    assert_eq!((b.edge_ids().count(), b.vertex_ids().count()), (15, 10));
    let phi = (0.05 / 1.0125f64.sqrt()).acos();
    let section = (phi / 2.0).tan() - phi / 2.0;
    let length = 20.0 * 1.01f64.sqrt();
    let volume = 2600.0 - section * length;
    let area = 400.0 * 1.0125f64.sqrt() + 120.0 + 140.0 + 110.0 + 150.0 + 400.0
        - 2.0 * (phi / 2.0).tan() * length
        + phi * length
        - 2.0 * section * 1.01f64.sqrt();
    let (v, a) = (measure::volume(&b), measure::area(&b));
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() < 1e-9 * area, "area {a} against {area}");
}

/// A ternary search for the least of `f` over `[lo, hi]`, where it falls and then rises.
fn least(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if f(a) < f(c) {
            hi = c;
        } else {
            lo = a;
        }
    }
    f(0.5 * (lo + hi))
}

/// The sloped block with a U 14 high standing through it: flat sides y = ±3 for −4 ≤ x ≤ 4, a
/// round end of radius 3 about (−4, 0) and a flat back on the plane x = 4.
fn sloped_u() -> Brep {
    let u = Profile::outline(vec![
        line((-4.0, -3.0), (4.0, -3.0), "side"),
        line((4.0, -3.0), (4.0, 3.0), "back"),
        line((4.0, 3.0), (-4.0, 3.0), "side"),
        arc((-4.0, 0.0), 3.0, FRAC_PI_2, PI, "side"),
    ]);
    standing(&u, "u")
}

#[test]
fn a_rolling_ball_round_an_open_chain_runs_on_through_its_tangent_vertices() {
    // The U's foot is an open chain, a flat side, the round end and the other flat side, ending
    // on its flat back. Where a flat side meets the round end the chain is tangent, and the
    // ball's contact on the wall slides from the flat onto the round a little way from that
    // vertex: the blend is cut there, and runs on through the vertex itself. Its faces are one a
    // side and one round the end, each trimmed by the back or ending at a cut. The ball's centre
    // runs on the U's outline offset by r (the sides' lines carried on past the back, where the
    // blend runs on to its trim), lifted onto the plane r above the slope; every point of the
    // blend lies r from that curve.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let b = fillet(&sloped_u(), &[("u.side", "slope.side")], r, "foot").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(measure::volume(&b) > measure::volume(&sloped_u()));

    let lift = |x: f64, y: f64| Vec3::new(x, y, 7.5 - x / 4.0 + r * lean);
    let from_centres = |p: Vec3| {
        let side = |y: f64| least(|x| lift(x, y).dist(p), -4.0, 20.0);
        let end = least(
            |phi| lift(-4.0 + 4.0 * phi.cos(), 4.0 * phi.sin()).dist(p),
            FRAC_PI_2,
            FRAC_PI_2 + PI,
        );
        side(4.0).min(side(-4.0)).min(end)
    };
    let on_slope = |p: Vec3| ((p.z + p.x / 4.0 - 7.5) / lean).abs() < 1e-8;
    let on_u = |p: Vec3| {
        let wall = if p.x >= -4.0 {
            p.y.abs() - 3.0
        } else {
            (p.x + 4.0).hypot(p.y) - 3.0
        };
        wall.abs() < 1e-8
    };
    let blends: Vec<_> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "foot"))
        .collect();
    assert_eq!(blends.len(), 3, "{} blend faces", blends.len());
    for f in blends {
        for row in rows(&b, f, 40, 8) {
            for &p in &row {
                assert!((from_centres(p) - r).abs() < 1e-8, "{p:?}");
            }
            let (a, c) = (row[0], row[8]);
            assert!(
                on_u(a) && on_slope(c) || on_slope(a) && on_u(c),
                "{a:?} {c:?}"
            );
        }
    }
}

/// A disc of radius 100 whose top is a spherical crown of radius 800 rising to its middle, its
/// rim 3 high, with an obround vane 4 wide standing on it from x = 20 to x = 90: the vane's foot
/// on the crown is one tangent chain of two flat runs and two half rounds.
fn vane_on_a_crown() -> (Brep, f64) {
    let p = |x: f64, y: f64| Vec2::new(x, y);
    let c = 3.0 - 100.0 * 63f64.sqrt();
    let up_from = (3.0 - c).atan2(100.0);
    let plane = Frame::new(Vec3::ZERO, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let disc = springrep::sweep::revolve(
        &Profile::outline(vec![
            NamedSegment::line(p(0.0, 0.0), p(100.0, 0.0), "bottom"),
            NamedSegment::line(p(100.0, 0.0), p(100.0, 3.0), "rim"),
            NamedSegment::arc(p(0.0, c), 800.0, up_from, FRAC_PI_2 - up_from, "crown"),
            NamedSegment::line(p(0.0, c + 800.0), p(0.0, 0.0), "axis"),
        ]),
        &plane,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "disc",
    )
    .unwrap();
    let vane = Profile::outline(vec![
        line((22.0, -2.0), (88.0, -2.0), "side"),
        arc((88.0, 0.0), 2.0, -FRAC_PI_2, PI, "side"),
        line((88.0, 2.0), (22.0, 2.0), "side"),
        arc((22.0, 0.0), 2.0, FRAC_PI_2, PI, "side"),
    ]);
    let vane = extrude(&vane, &up(1.0), 30.0, "vane").unwrap();
    (union(&disc, &vane).unwrap(), c)
}

#[test]
fn a_rolling_ball_round_a_vane_on_a_crown_is_a_face_a_side_and_end() {
    // The ball rolls round the vane's foot touching the crown and, by turns, each flat side and
    // each round end of the vane. Where a flat side meets a round end the foot is tangent, and the
    // contact on the wall slides from one onto the other a little way from that vertex: the round
    // is cut there and runs on through the vertex. It is cut too where its contact on the crown
    // crosses the crown's seam, the half plane y = 0, x > 0, at each end: six faces. The ball's
    // centre lies 802 from the crown's centre (0, 0, c) and 2 out from the vane's wall, on the
    // obround of half-width 4 and ends of radius 4 about (22, 0) and (88, 0); every point of the
    // round lies 2 from that curve, and its edges on the crown and the wall.
    let r = 2.0;
    let (body, c) = vane_on_a_crown();
    let b = fillet(&body, &[("disc.crown", "vane.side")], r, "round").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(measure::volume(&b) > measure::volume(&body));
    let rounds: Vec<_> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "round"))
        .collect();
    assert_eq!(rounds.len(), 6, "{} round faces", rounds.len());
    // The crown's pole has an edge of no curve, which counts with the edges.
    assert_eq!(
        (b.face_count(), b.edge_ids().count(), b.vertex_ids().count()),
        (14, 32, 19)
    );

    let centre = Vec3::new(0.0, 0.0, c);
    let lift = |x: f64, y: f64| Vec3::new(x, y, c + (802.0f64.powi(2) - x * x - y * y).sqrt());
    let from_centres = |p: Vec3| {
        let side = |y: f64| least(|x| lift(x, y).dist(p), 22.0, 88.0);
        let end = |cx: f64, from: f64| {
            least(
                |phi| lift(cx + 4.0 * phi.cos(), 4.0 * phi.sin()).dist(p),
                from,
                from + PI,
            )
        };
        side(4.0)
            .min(side(-4.0))
            .min(end(88.0, -FRAC_PI_2))
            .min(end(22.0, FRAC_PI_2))
    };
    let on_crown = |p: Vec3| (p.dist(centre) - 800.0).abs() < 1e-8;
    let on_vane = |p: Vec3| {
        let wall = if (22.0..=88.0).contains(&p.x) {
            p.y.abs() - 2.0
        } else {
            (p.x - p.x.clamp(22.0, 88.0)).hypot(p.y) - 2.0
        };
        wall.abs() < 1e-8
    };
    for f in rounds {
        for row in rows(&b, f, 40, 8) {
            for &p in &row {
                assert!((from_centres(p) - r).abs() < 1e-8, "{p:?}");
            }
            let (a, e) = (row[0], row[8]);
            assert!(
                on_crown(a) && on_vane(e) || on_vane(a) && on_crown(e),
                "{a:?} {e:?}"
            );
        }
    }
}

/// The bean outline: one closed C² cubic through ten points of `(14 cos t, 8 sin t + 5 cos 2t)`,
/// two lobes either side of a dent, the cubic's third derivative jumping at each knot.
fn bean() -> Profile {
    let points: Vec<Vec2> = (0..10)
        .map(|k| {
            let t = TAU * k as f64 / 10.0;
            Vec2::new(14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos())
        })
        .collect();
    Profile::points(&points, PointsInterp::PeriodicSpline, "side").unwrap()
}

/// The `n` nodes and weights of Gauss–Legendre quadrature on [−1, 1], each node by Newton steps
/// on the Legendre polynomial from the usual cosine estimate (Abramowitz and Stegun 1964, 25.4.29).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                // P_n(x) and P_{n−1}(x) by the three-term recurrence, then P_n'(x).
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

/// The bean outline's enclosed area, its length and its least radius of curvature, by
/// 16-point Gauss–Legendre quadrature over each of its cubic pieces cut into `parts`.
fn bean_measures(parts: usize) -> (f64, f64, f64) {
    let Segment::Spline { curve, .. } = &bean().loops[0].segments[0].segment else {
        panic!("the bean is one spline");
    };
    let (a, b) = curve.domain();
    let mut knots = vec![a];
    knots.extend(curve.breakpoints(a, b));
    knots.push(b);
    let rule = gauss_legendre(16);
    let (mut area, mut length, mut least) = (0.0, 0.0, f64::INFINITY);
    for w in knots.windows(2) {
        let h = (w[1] - w[0]) / parts as f64;
        for p in 0..parts {
            let (t0, t1) = (w[0] + h * p as f64, w[0] + h * (p + 1) as f64);
            for &(x, wt) in &rule {
                // Nodes lie strictly inside the piece, so each derivative is the piece's own.
                let t = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * x;
                let [c, d, dd] = curve.eval_ders(t, 2);
                let jw = 0.5 * (t1 - t0) * wt;
                area += 0.5 * (c.x * d.y - c.y * d.x) * jw;
                length += d.norm() * jw;
                let bend = (d.x * dd.y - d.y * dd.x).abs() / d.norm().powi(3);
                least = least.min(1.0 / bend);
            }
        }
    }
    (area.abs(), length, least)
}

/// The bean's area and length, each checked against a quadrature twice as fine.
fn bean_area_length() -> (f64, f64) {
    let (a, l, least) = bean_measures(4);
    let (a2, l2, _) = bean_measures(8);
    // The area's integrand is a polynomial of degree 5 on each piece, which 16 points integrate
    // exactly; the length's is smooth on each piece, and the finer rule agrees to rounding.
    assert!(
        (a - a2).abs() < 1e-13 * a && (l - l2).abs() < 1e-13 * l,
        "{a} {a2} {l} {l2}"
    );
    // The offsets the rounds below take, of radius 1 either way, are regular: no point of the
    // outline bends to a radius below twice that, nor is the outline anywhere near 2 across.
    assert!(least > 2.0, "least radius of curvature {least}");
    (a, l)
}

// A ball of radius r rolling round a right-angled edge between a plane and a wall extruded square
// to it from a closed outline of length L cuts the same section everywhere: the r × r corner less
// a quarter disc, of area r²(1 − π/4) and first moment about the wall r³(5/6 − π/4) (the square's
// r³/2 less the quarter disc's πr²/4 times its centroid's r − 4r/(3π) from the wall). At distance
// x inward of the outline the area element is (1 − κx)·ds·dx, κ the outline's curvature (Steiner's
// formula for parallel curves), and outward (1 + κx)·ds·dx; and over a simple closed outline
// ∫κ ds = 2π, whatever its shape (Hopf's Umlaufsatz). So a convex rim's round removes
// L·r²(1 − π/4) − 2π·r³(5/6 − π/4) and a concave foot's round adds L·r²(1 − π/4) +
// 2π·r³(5/6 − π/4). The strips the round takes off the plane and the wall have areas L·r ∓ πr²
// and L·r, and the round's own area is L·πr/2 ∓ 2π·r²(π/2 − 1), its arc's first moment about the
// wall being r²(π/2 − 1): the area changes by L·r(π/2 − 2) ∓ πr²(π − 3). The upper sign is the
// rim's, the lower the foot's.

#[test]
fn a_rolling_ball_rounds_the_rim_of_a_spline_prism() {
    // The bean stood 6 high, its top rim rounded 1: the rim a closed periodic cubic, its curvature
    // turning at every knot, the round a removal on the convex side.
    let (area0, length) = bean_area_length();
    let (h, r) = (6.0, 1.0);
    let prism = extrude(&bean(), &up(0.0), h, "bean").unwrap();
    let b = fillet(&prism, &[("bean.end", "bean.side")], r, "rim").unwrap();
    assert!(check::check(&b).is_empty());
    let removed = length * r * r * (1.0 - PI / 4.0) - TAU * r.powi(3) * (5.0 / 6.0 - PI / 4.0);
    let volume = area0 * h - removed;
    let area = 2.0 * area0 + length * h + length * r * (FRAC_PI_2 - 2.0) - PI * r * r * (PI - 3.0);
    let (v, a) = (measure::volume(&b), measure::area(&b));
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() < 1e-9 * area, "area {a} against {area}");
    // One blend face all round, beside the prism's three: it is fitted piece by piece between the
    // outline's knots, and the pieces are joined into one spline with knots where they meet.
    assert_eq!(b.face_count(), 4);
}

#[test]
fn a_rolling_ball_rounds_the_foot_of_a_spline_boss() {
    // The bean standing on a 40 × 40 × 4 plate from z = 2 to 10, its foot on the plate rounded 1:
    // the same closed cubic as a concave edge, the round adding material outside the bean.
    let (area0, length) = bean_area_length();
    let r = 1.0;
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 40.0, 40.0),
        &up(0.0),
        4.0,
        "plate",
    )
    .unwrap();
    let boss = extrude(&bean(), &up(2.0), 8.0, "bean").unwrap();
    let body = union(&plate, &boss).unwrap();
    let b = fillet(&body, &[("plate.end", "bean.side")], r, "foot").unwrap();
    assert!(check::check(&b).is_empty());
    let added = length * r * r * (1.0 - PI / 4.0) + TAU * r.powi(3) * (5.0 / 6.0 - PI / 4.0);
    let volume = 1600.0 * 4.0 + area0 * 6.0 + added;
    let area = 2.0 * 1600.0
        + 4.0 * 160.0
        + length * 6.0
        + length * r * (FRAC_PI_2 - 2.0)
        + PI * r * r * (PI - 3.0);
    let (v, a) = (measure::volume(&b), measure::area(&b));
    assert!(
        (v - volume).abs() < 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!((a - area).abs() < 1e-9 * area, "area {a} against {area}");
    // One blend face all round, its pieces joined, beside the plate's six faces and the bean's wall
    // and top.
    assert_eq!(b.face_count(), 9);
}

#[test]
fn a_rolling_ball_rounds_a_spline_prism_cut_by_a_slope() {
    // The bean stood 14 high and cut by the plane z = 7.5 − x/4, its rim on the slope rounded 1.
    // The ball touches the wall r inside the bean's outline and the slope r below it, so its
    // centre runs on the outline's inward offset by r lifted onto the plane r below the slope.
    // Each section stands square to the rim, which climbs, so the wall's contact crosses the
    // wall's knot lines a little way from where the rim does. Every point of the blend lies r
    // from that centre curve.
    let r = 1.0;
    let lean = (1.0f64 + 1.0 / 16.0).sqrt();
    let prism = extrude(&bean(), &up(0.0), 14.0, "bean").unwrap();
    let sections = [(2.5, 20.0, 22.0), (12.5, -20.0, 22.0)].map(|(z, x0, x1): (f64, f64, f64)| {
        Section::new(
            Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 40.0),
            up(z),
        )
    });
    let body = difference(&prism, &loft(&sections, true, "slope").unwrap()).unwrap();
    let b = fillet(&body, &[("bean.side", "slope.side")], r, "rim").unwrap();
    assert!(check::check(&b).is_empty());

    let Segment::Spline { curve, .. } = &bean().loops[0].segments[0].segment else {
        panic!("the bean is one spline");
    };
    let (t0, t1) = curve.domain();
    // The centre curve at the outline's parameter t: inward is to the left of the
    // counter-clockwise outline.
    let centre = |t: f64| {
        let [p, d, _] = curve.eval_ders(t, 2);
        let inward = Vec3::new(-d.y, d.x, 0.0) / d.x.hypot(d.y);
        let q = p + inward * r;
        Vec3::new(q.x, q.y, 7.5 - q.x / 4.0 - r * lean)
    };
    let from_centres = |p: Vec3| {
        let n = 2000;
        let k = (0..n)
            .min_by(|&i, &j| {
                let at = |i: usize| centre(t0 + (t1 - t0) * i as f64 / n as f64).dist(p);
                at(i).total_cmp(&at(j))
            })
            .unwrap();
        let h = (t1 - t0) / n as f64;
        let (mut lo, mut hi) = (t0 + h * (k as f64 - 1.0), t0 + h * (k as f64 + 1.0));
        for _ in 0..200 {
            let (a, c) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if centre(a).dist(p) < centre(c).dist(p) {
                hi = c;
            } else {
                lo = a;
            }
        }
        centre(0.5 * (lo + hi)).dist(p)
    };
    let mut blends = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == "rim") {
            continue;
        }
        blends += 1;
        let Surface::Nurbs(s) = &b.face(f).surface else {
            panic!("the blend is a NURBS surface");
        };
        let ((u0, u1), (v0, v1)) = s.domain();
        for i in 0..=16 {
            let u = u0 + (u1 - u0) * i as f64 / 16.0;
            for j in 0..=4 {
                let p = s.eval(u, v0 + (v1 - v0) * j as f64 / 4.0);
                let d = from_centres(p);
                assert!((d - r).abs() < 1e-8, "{p:?} lies {d} from the centres");
            }
        }
    }
    // The wall's contact crosses the wall's seam off the rim's vertex, so the round runs on through
    // the vertex in the centres' path's length, where the rim's own knots kink nothing: one blend
    // face, fitted piece by piece where the wall's contact crosses its knot lines and joined.
    assert_eq!(blends, 1);
}

/// The solid turned about y from a cylinder of radius 6 and height 12 round which runs a groove:
/// its side drops at h = 4.5 into the half ellipse (6 + 3 cos t, 6 + 1.5 sin t), 3 deep and 3
/// wide, the groove's face a surface of revolution of no closed form.
fn grooved_cylinder() -> Brep {
    let p = |x: f64, y: f64| Vec2::new(x, y);
    let groove = Segment::Ellipse {
        center: p(6.0, 6.0),
        rotation: 0.0,
        major: 3.0,
        minor: 1.5,
        start: -FRAC_PI_2,
        sweep: -PI,
    };
    springrep::sweep::revolve(
        &Profile::outline(vec![
            NamedSegment::line(p(0.0, 0.0), p(6.0, 0.0), "bottom"),
            NamedSegment::line(p(6.0, 0.0), p(6.0, 4.5), "low"),
            NamedSegment::new(groove, "groove"),
            NamedSegment::line(p(6.0, 7.5), p(6.0, 12.0), "high"),
            NamedSegment::line(p(6.0, 12.0), p(0.0, 12.0), "top"),
            NamedSegment::line(p(0.0, 12.0), p(0.0, 0.0), "axis"),
        ]),
        &Frame::WORLD,
        Vec3::ZERO,
        Vec3::Y,
        TAU,
        "turned",
    )
    .unwrap()
}

#[test]
fn a_rolling_ball_rounds_a_groove_s_mouths_in_tori() {
    // The side's two circles where it meets the groove, at h = 4.5 and h = 7.5, each between the
    // cylinder and the groove's face. A ball touching both, each turned about the axis, is the
    // same in every half plane through the axis: its centre runs on a circle about the axis and
    // the round is the torus of that circle, built outright rather than fitted. In the half plane
    // the lower centre lies r in from the side, at ρ = 6 − r, and r from the ellipse along its
    // normal ν = (1.5 cos t, 3 sin t)/|…| into the solid: 6 + 3 cos t + r ν_x(t) = 6 − r, which
    // bisection settles near t = −π/2; the upper is its mirror in h = 6. Each round's area is
    // Pappus's, 2π r ∫ (ρ + r cos v) dv between the contacts' angles round the tube.
    let r = 0.5;
    let nu = |t: f64| {
        let (s, c) = t.sin_cos();
        let n = Vec2::new(1.5 * c, 3.0 * s);
        n / n.norm()
    };
    let g = |t: f64| 3.0 * t.cos() + r * nu(t).x + r;
    let (mut lo, mut hi) = (-FRAC_PI_2 - 1.0, -FRAC_PI_2);
    assert!(g(lo) < 0.0 && g(hi) > 0.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if g(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t = 0.5 * (lo + hi);
    let foot = Vec2::new(6.0 + 3.0 * t.cos(), 6.0 + 1.5 * t.sin());
    let centre = foot + nu(t) * r;
    let tube = (foot.y - centre.y).atan2(foot.x - centre.x);
    let rho = centre.x;
    let area = TAU * r * (rho * tube.abs() + r * tube.sin().abs());

    let part = grooved_cylinder();
    let b = fillet(&part, &[("turned.low", "turned.groove")], r, "mouth").unwrap();
    assert!(check::check(&b).is_empty());
    let mut heights = Vec::new();
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == "mouth") {
            continue;
        }
        let Surface::Torus(torus) = &b.face(f).surface else {
            panic!("the round is a torus");
        };
        assert!(
            (torus.major - rho).abs() < 1e-12,
            "{} against {rho}",
            torus.major
        );
        assert!((torus.minor - r).abs() < 1e-15);
        heights.push(torus.frame.origin.y);
        let got = measure::face_area(&b, f);
        assert!((got - area).abs() < 1e-12 * area, "{got} against {area}");
    }
    heights.sort_by(f64::total_cmp);
    assert_eq!(heights.len(), 2);
    assert!((heights[0] - centre.y).abs() < 1e-12, "{heights:?}");
    assert!(
        (heights[1] - (12.0 - centre.y)).abs() < 1e-12,
        "{heights:?}"
    );
    // Each round takes away its corner's ring: the region between the side from the cylinder's
    // contact to the corner, the ellipse from the corner on to its contact, and the arc back,
    // turned about the axis, π∮ρ² dh round it by Gauss–Legendre.
    let rule = gauss_legendre(24);
    let integral = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        rule.iter()
            .map(|&(x, w)| 0.5 * (b - a) * w * f(0.5 * (a + b) + 0.5 * (b - a) * x))
            .sum::<f64>()
    };
    let side = PI * 36.0 * (4.5 - centre.y);
    let ellipse = integral(-FRAC_PI_2, t, &|s| {
        let rho = 6.0 + 3.0 * s.cos();
        PI * rho * rho * 1.5 * s.cos()
    });
    let back = integral(tube, 0.0, &|v| {
        let rho = centre.x + r * v.cos();
        PI * rho * rho * r * v.cos()
    });
    let ring = (side + ellipse + back).abs();
    let cut = measure::volume(&part) - measure::volume(&b);
    assert!(
        (cut - 2.0 * ring).abs() < 1e-11 * ring,
        "{cut} against {ring} twice"
    );
}

/// The box 200 × 120 from z = −100 up to its top at z = 0, its four walls drafted `degrees` about
/// the top, narrowing downward.
fn drafted_box(degrees: f64) -> Brep {
    let walls = ["a", "b", "c", "d"];
    let corners = [
        (-100.0, -60.0),
        (100.0, -60.0),
        (100.0, 60.0),
        (-100.0, 60.0),
    ];
    let outline = corners.map(|(x, y)| Vec2::new(x, y));
    let b = extrude(
        &Profile::polygon(&outline, &walls),
        &up(-100.0),
        100.0,
        "box",
    )
    .unwrap();
    let faces: Vec<_> = walls
        .iter()
        .flat_map(|w| faces_named(&b, &format!("box.{w}")))
        .collect();
    let top = Frame::new(Vec3::ZERO, -Vec3::Z, Vec3::X).unwrap();
    draft(&b, &faces, &top, degrees.to_radians()).unwrap()
}

#[test]
fn a_rolling_ball_rounds_a_drafted_box_s_rims_stopping_at_corners_rounded_as_it_is() {
    // The drafted box's upright edges rounded 25, then its bottom rim and its top rim 25 each. At
    // each corner the rim's ball has its centre on the corner round's axis, where it touches the
    // whole of a circle of the round: it stops there and turns, and its round is a piece of the
    // ball. Every edge rounded alike, the box is the box shrunk by 25, each face moved in, grown
    // by 25 (Steiner): V' + S'r + M'r² + 4πr³/3 and S' + 2M'r + 4πr², M' each edge's length times
    // half the angle between its faces' normals. And every point of a rim's round lies 25 from
    // the shrunk box's bottom or top rectangle's sides, along which its ball's centre runs.
    let (r, degrees) = (25.0, 2.0);
    let rim_of = |b: &Brep, end: &str, name: &str| -> Brep {
        let mut pairs: Vec<(String, String)> = ["a", "b", "c", "d"]
            .iter()
            .map(|w| (format!("box.{end}"), format!("box.{w}")))
            .collect();
        pairs.extend((0..4).map(|i| (format!("box.{end}"), format!("corner.round_{i}"))));
        let pairs: Vec<(&str, &str)> = pairs
            .iter()
            .map(|(a, c)| (a.as_str(), c.as_str()))
            .collect();
        let made = fillet(b, &pairs, r, name).unwrap();
        assert!(check::check(&made).is_empty(), "{name}");
        made
    };
    let corners = [
        ("box.a", "box.b"),
        ("box.b", "box.c"),
        ("box.c", "box.d"),
        ("box.d", "box.a"),
    ];
    let b = fillet(&drafted_box(degrees), &corners, r, "corner").unwrap();
    let b = rim_of(&b, "start", "rim");
    let b = rim_of(&b, "end", "lid");

    // The shrunk box: at height z its section is the rectangle of half-widths d − r/cos α +
    // z·tan α, from z = −100 + r up to z = −r.
    let alpha = degrees.to_radians();
    let (sa, ca, ta) = (alpha.sin(), alpha.cos(), alpha.tan());
    let half = |d: f64, z: f64| d - r / ca + z * ta;
    let (z0, z1) = (-100.0 + r, -r);
    let corner = |z: f64, sx: f64, sy: f64| Vec3::new(sx * half(100.0, z), sy * half(60.0, z), z);
    let signs = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let bottom = signs.map(|(sx, sy)| corner(z0, sx, sy));
    let top = signs.map(|(sx, sy)| corner(z1, sx, sy));
    let area = |z: f64| 4.0 * half(100.0, z) * half(60.0, z);
    let h = z1 - z0;
    // A section quadratic in z: the prismatoid's volume is exact.
    let v_in = h / 6.0 * (area(z0) + 4.0 * area(0.5 * (z0 + z1)) + area(z1));
    // Each wall a trapezoid, its outward normal (h cos α, −sin α) for its outward direction h.
    let normals = [(0.0, -1.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)]
        .map(|(x, y)| Vec3::new(x * ca, y * ca, -sa));
    let mut s_in = area(z0) + area(z1);
    let mut m_in = 0.0;
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (b0, b1, t0, t1) = (bottom[i], bottom[j], top[i], top[j]);
        s_in += 0.5 * (b0.dist(b1) + t0.dist(t1)) * h / ca;
        let n = normals[i];
        m_in += 0.5 * b0.dist(b1) * n.dot(-Vec3::Z).acos();
        m_in += 0.5 * t0.dist(t1) * n.dot(Vec3::Z).acos();
        // The upright edge from bottom[j] to top[j], between walls i and j.
        m_in += 0.5 * b1.dist(t1) * n.dot(normals[j]).acos();
    }
    let volume = v_in + s_in * r + m_in * r * r + 4.0 * PI * r.powi(3) / 3.0;
    let surface = s_in + 2.0 * m_in * r + 4.0 * PI * r * r;
    let (v, a) = (measure::volume(&b), measure::area(&b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} against {volume}"
    );
    assert!(
        (a - surface).abs() <= 1e-9 * surface,
        "area {a} against {surface}"
    );

    let from_sides = |p: Vec3, sides: &[Vec3; 4]| -> f64 {
        (0..4)
            .map(|i| {
                let (a, c) = (sides[i], sides[(i + 1) % 4]);
                let t = ((p - a).dot(c - a) / (c - a).dot(c - a)).clamp(0.0, 1.0);
                p.dist(a + (c - a) * t)
            })
            .fold(f64::INFINITY, f64::min)
    };
    // Where the ball turns at a corner, its round is the ball: a sphere of radius 25 about the
    // corner of the shrunk box's rectangle.
    let mut seen = [[0, 0], [0, 0]];
    let mut cylinders = [0, 0];
    for f in b.face_ids() {
        let names = &b.face(f).names;
        let Some(k) = ["rim", "lid"]
            .iter()
            .position(|n| names.iter().any(|x| x.feature == *n))
        else {
            continue;
        };
        let sides = if k == 0 { &bottom } else { &top };
        match &b.face(f).surface {
            Surface::Sphere(ball) => {
                seen[k][1] += 1;
                assert!((ball.radius - r).abs() < 1e-12, "{}", ball.radius);
                let off = sides
                    .iter()
                    .map(|&c| c.dist(ball.frame.origin))
                    .fold(f64::INFINITY, f64::min);
                assert!(off < 1e-9, "{:?} lies {off} off", ball.frame.origin);
            }
            // A stretch whose section is the same all along is its cylinder outright: its edges,
            // on the face, held to the ball as a fitted face's points are.
            Surface::Cylinder(c) => {
                seen[k][0] += 1;
                cylinders[k] += 1;
                assert!((c.radius - r).abs() < 1e-12, "{}", c.radius);
                for &lp in &b.face(f).loops {
                    for &co in &b.lp(lp).coedges {
                        let x = b.edge(b.coedge(co).edge);
                        let Some(cv) = &x.curve else { continue };
                        for i in 0..=8 {
                            let p = cv.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 8.0);
                            let d = from_sides(p, sides);
                            assert!(
                                (d - r).abs() < 1e-8,
                                "{}: {p:?} lies {d} off",
                                ["rim", "lid"][k]
                            );
                        }
                    }
                }
            }
            Surface::Nurbs(s) => {
                seen[k][0] += 1;
                let ((u0, u1), (v0, v1)) = s.domain();
                for i in 0..=32 {
                    for j in 0..=8 {
                        let p = s.eval(
                            u0 + (u1 - u0) * i as f64 / 32.0,
                            v0 + (v1 - v0) * j as f64 / 8.0,
                        );
                        let d = from_sides(p, sides);
                        assert!(
                            (d - r).abs() < 1e-8,
                            "{}: {p:?} lies {d} off",
                            ["rim", "lid"][k]
                        );
                    }
                }
            }
            other => panic!("a rim's round on {}", other.kind()),
        }
    }
    // On each rim, a face along each wall and one about each corner. The round is fitted in
    // three segments about a corner, cut at the chain's vertices either side of the corner's
    // round: below, the ball rolls on along the wall past each vertex before it stops, and only
    // the middle one is the ball; above, where the walls lean out, it stops before it reaches
    // the vertex, and all three are. A cut at a vertex is for the blend's parameter and no
    // face's edge, so each segment is one face with its neighbour that touches the same two
    // faces: the wall's cylinder below, the ball above.
    assert_eq!(seen, [[4, 4], [4, 4]]);
    // Each face along is its cylinder outright: along a straight wall the ball's section is the
    // same all along, square to the centres' path as to the chain.
    assert_eq!(cylinders, [4, 4]);
}

/// The lines of the closed polygon `pts` each moved `d` to its left, inward for an anticlockwise
/// one, meeting at new corners.
fn inset(pts: &[Vec2], d: f64) -> Vec<Vec2> {
    let n = pts.len();
    let line = |i: usize| {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        let t = (b - a) * (1.0 / (b - a).norm());
        (a + Vec2::new(-t.y, t.x) * d, t)
    };
    (0..n)
        .map(|i| {
            let (a, t) = line((i + n - 1) % n);
            let (b, u) = line(i);
            a + t * ((b - a).cross(u) / t.cross(u))
        })
        .collect()
}

#[test]
fn a_rolling_ball_rounds_a_drafted_tub_s_floor_stopping_at_its_convex_corners() {
    // A tub of eight walls, its outline a rectangle 500 wide whose back is narrowed by slants to
    // 350 (two convex corners at each slant, a concave one where each slant meets the neck),
    // moved in 40 square to its walls, standing from z = −290 to 10, its walls drafted 2° about
    // z = 0. Its upright edges rounded 25, the convex ones at once and each concave one alone,
    // then its floor's rim rounded 25 along the walls and all eight rounds. At each convex corner
    // the ball stops on the round's axis and turns: its round there is the ball, centred on the
    // corner of the outline moved in as far as the balls' centres, 25 above the floor.
    let outline = [
        (-250.0, 0.0),
        (250.0, 0.0),
        (250.0, 400.0),
        (175.0, 530.0),
        (175.0, 780.0),
        (-175.0, 780.0),
        (-175.0, 530.0),
        (-250.0, 400.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let walls = [
        "front", "side_r", "slant_r", "neck_r", "back", "neck_l", "slant_l", "side_l",
    ];
    let (r, alpha, z0, z1) = (25.0, 2f64.to_radians(), -290.0, 10.0);
    let pts = inset(&outline, 40.0 / alpha.cos());
    let prism = extrude(&Profile::polygon(&pts, &walls), &up(z0), z1 - z0, "tub").unwrap();
    let w: Vec<String> = walls.iter().map(|s| format!("tub.{s}")).collect();
    let faces: Vec<_> = w.iter().flat_map(|s| faces_named(&prism, s)).collect();
    let top = Frame::new(Vec3::ZERO, -Vec3::Z, Vec3::X).unwrap();
    let prism = draft(&prism, &faces, &top, alpha).unwrap();
    let convex = [(0, 1), (1, 2), (3, 4), (4, 5), (6, 7), (7, 0)];
    let pairs: Vec<(&str, &str)> = convex.iter().map(|&(a, c)| (&*w[a], &*w[c])).collect();
    let mut b = fillet(&prism, &pairs, r, "corner").unwrap();
    for (i, (a, c)) in [(2, 3), (6, 5)].into_iter().enumerate() {
        b = fillet(&b, &[(&*w[a], &*w[c])], r, &format!("inner{i}")).unwrap();
    }
    let mut sides: Vec<String> = w.clone();
    sides.extend((0..6).map(|i| format!("corner.round_{i}")));
    sides.extend((0..2).map(|i| format!("inner{i}.round_0")));
    let rim: Vec<(&str, &str)> = sides.iter().map(|s| ("tub.start", s.as_str())).collect();
    let b = fillet(&b, &rim, r, "floor").unwrap();
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{issues:?}");

    // A wall moved in r square to itself lies r/cos α + (z − 0)·tan α in from its line on z = 0
    // at height z (the walls narrow downward).
    let zc = z0 + r;
    let centres = inset(&pts, r / alpha.cos() - zc * alpha.tan());
    let corners = [0, 1, 2, 4, 5, 7].map(|i| Vec3::new(centres[i].x, centres[i].y, zc));
    let mut balls = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|n| n.feature == "floor") {
            continue;
        }
        if let Surface::Sphere(ball) = &b.face(f).surface {
            balls += 1;
            assert!((ball.radius - r).abs() < 1e-12, "{}", ball.radius);
            let off = corners
                .iter()
                .map(|c| c.dist(ball.frame.origin))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-9, "{:?} lies {off} off", ball.frame.origin);
        }
    }
    // One at each convex corner: the floor's walls lean in, and each ball rolls on past the chain's
    // vertex before it stops.
    assert_eq!(balls, 6);
}

/// A 200 × 120 box with upright walls, its floor tilted `degrees` about the y axis to the plane
/// z = −100 + x·tan(degrees), and its top the plane z = 0. Its walls are `box.start` and
/// `box.end` at y = ±60, and `box.b` and `box.d` at x = ±100.
fn tilted_floor_box(degrees: f64) -> Brep {
    let t = degrees.to_radians().tan();
    // In the plane y = 60, x along x and up along z, swept to y = −60.
    let outline = [
        Vec2::new(-100.0, -100.0 - 100.0 * t),
        Vec2::new(100.0, -100.0 + 100.0 * t),
        Vec2::new(100.0, 0.0),
        Vec2::new(-100.0, 0.0),
    ];
    let frame = Frame::new(Vec3::new(0.0, 60.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    extrude(
        &Profile::polygon(&outline, &["floor", "b", "top", "d"]),
        &frame,
        120.0,
        "box",
    )
    .unwrap()
}

/// The tilted-floor box's upright edges rounded 5, then its floor's rim rounded 5, checked.
///
/// The rim's ball is as large as the corner rounds, so at each corner it stops with its centre on
/// the round's axis and only turns there. The walls are upright and the floor tilted, so the
/// centres' path is sloped along `box.start` and `box.end` and level along `box.b` and `box.d`:
/// it kinks where the ball stops, which is a little way into the round's link at two corners and
/// a little way into the wall's at the other two.
///
/// Every edge but the top's rounded alike, the solid is the box moved in by r on its walls and
/// floor, K, grown by r and cut back to the top's plane. Below that plane the parallel body of
/// the convex K holds a slab of depth r over each wall and the floor, a wedge of radius r about
/// each edge but the top's, as wide as the angle between its faces' normals, and a piece of the
/// ball of radius r at each bottom corner, the four of them the lower half of the ball: the
/// normals at K's bottom corners fill the lower half of the sphere of directions (Steiner's
/// formula, the pieces over the top dropped). Its area is likewise the top's rectangle grown by
/// r, K's walls and floor, each wedge's side, r times its angle times its edge's length, and half
/// the sphere.
fn tilted_floor_rim(degrees: f64) {
    let r = 5.0;
    let corners = [
        ("box.start", "box.b"),
        ("box.b", "box.end"),
        ("box.end", "box.d"),
        ("box.d", "box.start"),
    ];
    let b = fillet(&tilted_floor_box(degrees), &corners, r, "corner").unwrap();
    let mut pairs: Vec<(String, String)> = ["start", "b", "end", "d"]
        .iter()
        .map(|w| ("box.floor".to_string(), format!("box.{w}")))
        .collect();
    pairs.extend((0..4).map(|i| ("box.floor".to_string(), format!("corner.round_{i}"))));
    let pairs: Vec<(&str, &str)> = pairs
        .iter()
        .map(|(a, c)| (a.as_str(), c.as_str()))
        .collect();
    let b = fillet(&b, &pairs, r, "rim").unwrap();
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{degrees}°: {issues:?}");
    let m = mesh::tessellate(&b, &MeshOptions::new(0.5, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(&b, &m, s).watertight(), "{degrees}°");
    }

    // K: x within ±a, y within ±w, from its floor, the box's moved up r along its normal, to z = 0.
    let alpha = degrees.to_radians();
    let (c, t) = (alpha.cos(), alpha.tan());
    let (a, w) = (95.0, 55.0);
    let floor = |x: f64| -100.0 + x * t + r / c;
    // Its depth at x = 0, its mean depth: the floor's height is linear in x.
    let h = -floor(0.0);
    let v_k = 4.0 * a * w * h;
    // Its floor, and its walls: those at y = ±w each 2a wide and h deep on average, those at
    // x = ±a 2w wide, their depths h ∓ a·tan α summing to 2h.
    let floor_area = 4.0 * a * w / c;
    let walls = 2.0 * (2.0 * a * h) + 2.0 * (2.0 * w * h);
    // Each of the floor's edges' length times the angle between its faces' normals: along y = ±w,
    // 2a/cos α long, the walls' normals (0, ∓1, 0) square to the floor's (sin α, 0, −cos α); along
    // x = ±a, 2w long, the angle between (±1, 0, 0) and the floor's π/2 ∓ α, the two π together.
    // The upright edges' likewise, π/2 each, 4h long in all.
    let floor_edges = 2.0 * (2.0 * a / c) * FRAC_PI_2 + 2.0 * w * PI;
    let upright = 4.0 * h * FRAC_PI_2;
    let volume = v_k
        + r * (floor_area + walls)
        + 0.5 * r * r * (floor_edges + upright)
        + 2.0 * PI * r.powi(3) / 3.0;
    let top = 4.0 * a * w + 2.0 * r * (2.0 * a + 2.0 * w) + PI * r * r;
    let area = top + floor_area + walls + r * (floor_edges + upright) + 2.0 * PI * r * r;
    let (v, s) = (measure::volume(&b), measure::area(&b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{degrees}°: volume {v} against {volume}"
    );
    assert!(
        (s - area).abs() <= 1e-9 * area,
        "{degrees}°: area {s} against {area}"
    );

    // The balls' centres run round K's floor's rectangle: every point of the rim's round lies r
    // from it, and where the ball turns its round is a sphere of radius r about a corner of it.
    let rect = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .map(|(sx, sy): (f64, f64)| Vec3::new(sx * a, sy * w, floor(sx * a)));
    let from_rect = |p: Vec3| -> f64 {
        (0..4)
            .map(|i| {
                let (p0, p1) = (rect[i], rect[(i + 1) % 4]);
                let u = ((p - p0).dot(p1 - p0) / (p1 - p0).dot(p1 - p0)).clamp(0.0, 1.0);
                p.dist(p0 + (p1 - p0) * u)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let mut seen = [0, 0];
    let mut cylinders = 0;
    for f in b.face_ids() {
        if !b.face(f).names.iter().any(|x| x.feature == "rim") {
            continue;
        }
        match &b.face(f).surface {
            Surface::Sphere(ball) => {
                seen[1] += 1;
                assert!((ball.radius - r).abs() < 1e-12, "{}", ball.radius);
                let off = rect
                    .iter()
                    .map(|&q| q.dist(ball.frame.origin))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    off < 1e-9,
                    "{degrees}°: {:?} lies {off} off",
                    ball.frame.origin
                );
            }
            // A stretch whose section is the same all along is its cylinder outright: its edges,
            // on the face, held to the ball as a fitted face's points are.
            Surface::Cylinder(c) => {
                seen[0] += 1;
                cylinders += 1;
                assert!((c.radius - r).abs() < 1e-12, "{}", c.radius);
                for &lp in &b.face(f).loops {
                    for &co in &b.lp(lp).coedges {
                        let x = b.edge(b.coedge(co).edge);
                        let Some(cv) = &x.curve else { continue };
                        for i in 0..=8 {
                            let p = cv.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 8.0);
                            let d = from_rect(p);
                            assert!((d - r).abs() < 1e-8, "{degrees}°: {p:?} lies {d} off");
                        }
                    }
                }
            }
            Surface::Nurbs(n) => {
                seen[0] += 1;
                let ((u0, u1), (v0, v1)) = n.domain();
                for i in 0..=32 {
                    for j in 0..=8 {
                        let p = n.eval(
                            u0 + (u1 - u0) * i as f64 / 32.0,
                            v0 + (v1 - v0) * j as f64 / 8.0,
                        );
                        let d = from_rect(p);
                        assert!((d - r).abs() < 1e-8, "{degrees}°: {p:?} lies {d} off");
                    }
                }
            }
            other => panic!("a rim's round on {}", other.kind()),
        }
    }
    // A face along each wall and one ball at each corner. The round is fitted in more
    // segments than that: one more along the round before the ball stops at the two corners
    // where it stops a little way into the round's link, and two where the ball turns at the
    // others, cut at the chain's vertex, where it turns on into the wall's link and stops
    // turning a little way along it. A cut at a vertex is for the blend's parameter and no
    // face's edge, so the segments either side of it that touch the same two faces are one face.
    assert_eq!(seen, [4, 4], "{degrees}°");
    // Each face along is its cylinder outright: along a straight wall the ball's section is the
    // same all along, square to the centres' path as to the chain.
    assert_eq!(cylinders, 4, "{degrees}°");
}

#[test]
fn a_rolling_ball_rounds_a_tilted_floor_s_rim_stopping_at_corners_rounded_as_it_is() {
    tilted_floor_rim(3.0);
}

#[test]
fn a_rolling_ball_rounds_a_steeply_tilted_floor_s_rim_stopping_at_corners_rounded_as_it_is() {
    tilted_floor_rim(10.0);
}

/// A post R1.75 standing on a floor (z = 10) and sunk into a wall that leans back from it, the
/// post's axis leaning with the wall, 0.8 in front of it along x at the floor; the wall's top edge
/// is rounded first so its face runs on into its top. Rounded R0.5 into the floor and the wall
/// together, the round turns an inner corner at each side where floor and wall meet the post:
/// each run is rolled on past it into the other's wall, and the two rounds cross on the post. They
/// are tangent to each other there, both being tangent to the post, so the curve they cross along
/// is traced to that point only to within the reach its gap's curvature allows (some 1e-5 here),
/// where it runs into the point the two rounds' contacts with the post cross at: the corner of the
/// round, where the ball touching the post, floor and wall at once touches the post.
#[test]
fn a_rolling_ball_round_a_posts_foot_turns_the_inner_corners_where_floor_and_wall_meet_it() {
    let (big, rho, ahead, lean, tilt) = (1.75, 0.5, 0.8, -0.287, -0.29);
    let block = extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    // The wall's face x = −5 + lean·(z − 10), drawn on the xz plane and run along y.
    let q = |x: f64, z: f64| Vec2::new(x, -z);
    let wall = extrude(
        &Profile::outline(vec![
            NamedSegment::line(q(-10.0, 9.0), q(-5.0 - lean, 9.0), "foot"),
            NamedSegment::line(q(-5.0 - lean, 9.0), q(-5.0 + 6.0 * lean, 16.0), "face"),
            NamedSegment::line(q(-5.0 + 6.0 * lean, 16.0), q(-10.0, 16.0), "top"),
            NamedSegment::line(q(-10.0, 16.0), q(-10.0, 9.0), "back"),
        ]),
        &Frame::new(Vec3::new(0.0, -10.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        20.0,
        "wall",
    )
    .unwrap();
    let body = union(&block, &wall).unwrap();
    let body = fillet(&body, &[("wall.face", "wall.top")], 1.0, "brow").unwrap();
    let axis = Vec3::new(tilt, 0.0, 1.0).unit().unwrap();
    let at_floor = Vec3::new(-5.0 + ahead, 0.0, 10.0);
    let frame = Frame::new(at_floor - axis * (1.0 / axis.z), axis, -Vec3::Y).unwrap();
    let post = springrep::primitive::cylinder(&frame, big, 9.0, "post").unwrap();
    let body = union(&body, &post).unwrap();
    let out = fillet(
        &body,
        &[("post.side", "block.end"), ("post.side", "wall.face")],
        rho,
        "foot",
    )
    .unwrap();
    assert!(check::check(&out).is_empty());
    assert!(measure::volume(&out) > measure::volume(&body));
    // The ball in each corner: its centre ρ above the floor, ρ in front of the wall, R + ρ from the
    // post's axis; it touches the post at the point on the line from the axis to it, R out.
    let x = -5.0 + lean * rho + rho * (1.0 + lean * lean).sqrt();
    let d = Vec3::new(x, 0.0, 10.0 + rho) - at_floor;
    let along = d.x * axis.x + d.z * axis.z;
    let y = ((big + rho).powi(2) - d.x * d.x - d.z * d.z + along * along).sqrt();
    for side in [1.0, -1.0] {
        let centre = Vec3::new(x, side * y, 10.0 + rho);
        let foot = at_floor + axis * (centre - at_floor).dot(axis);
        let touch = foot + (centre - foot).unit().unwrap() * big;
        let (gap, v) = out
            .vertex_ids()
            .map(|v| (out.vertex(v).point.dist(touch), v))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap();
        assert!(
            gap < 1e-6,
            "the corner {gap:e} off the ball's touch {touch:?}"
        );
        // The post and both rounds meet there.
        let mut names = std::collections::BTreeSet::new();
        for e in out.edge_ids() {
            if out.edge(e).start != v && out.edge(e).end != v {
                continue;
            }
            for &u in out.edge_uses(e) {
                for n in &out.face(out.coedge_face(u)).names {
                    names.insert(format!("{}.{}", n.feature, n.face));
                }
            }
        }
        let rounds = names.iter().filter(|n| n.starts_with("foot.")).count();
        assert!(
            names.contains("post.side") && rounds == 2,
            "{names:?} meet at the corner"
        );
    }
}

/// A floor, flat and then rising up a 30° ramp through a valley round R1, against a wall bowed in
/// plan (a spline through points of y = 5 + x²/500, symmetric about the valley), and an end wall
/// across the floor's flat. Rounded R1 along the wall and into the end wall, the ball is as big as
/// the valley round: it stops in it and only turns there, touching the wall at one point, and
/// the round's face there is a piece of the ball. Run on into the end wall, the round is made as
/// a solid of its own, whose faces behind that point close up.
#[test]
fn a_rolling_ball_as_big_as_a_valley_round_run_on_into_an_end_wall_is_the_ball_in_the_valley() {
    let (vr, a) = (1.0f64, 30f64.to_radians());
    let (sx, cz) = (vr * a.sin(), vr - vr * a.cos());
    let top = cz + (8.0 - sx) * a.tan();
    // The floor's section, x along and z up, drawn on the xz plane and run along y.
    let q = |x: f64, z: f64| Vec2::new(x, -z);
    let floor = extrude(
        &Profile::outline(vec![
            NamedSegment::line(q(-10.0, -5.0), q(-10.0, 0.0), "back"),
            NamedSegment::line(q(-10.0, 0.0), q(0.0, 0.0), "flat"),
            NamedSegment::arc(q(0.0, vr), vr, FRAC_PI_2, -a, "valley"),
            NamedSegment::line(q(sx, cz), q(8.0, top), "ramp"),
            NamedSegment::line(q(8.0, top), q(8.0, -5.0), "front"),
            NamedSegment::line(q(8.0, -5.0), q(-10.0, -5.0), "under"),
        ]),
        &Frame::new(Vec3::new(0.0, -10.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        20.0,
        "floor",
    )
    .unwrap();
    let mut pts: Vec<Vec2> = (-11..=11)
        .map(|i| Vec2::new(i as f64, 5.0 + (i * i) as f64 / 500.0))
        .collect();
    pts.extend([Vec2::new(11.0, 12.0), Vec2::new(-11.0, 12.0)]);
    let outline = Profile::points(&pts, PointsInterp::Smooth { corner: 0.5 }, "face").unwrap();
    let wall = extrude(&outline, &up(-6.0), 20.0, "wall").unwrap();
    let end = extrude(
        &Profile::rect(Vec2::new(-9.0, 0.0), 6.0, 20.0),
        &up(-6.0),
        20.0,
        "end",
    )
    .unwrap();
    let body = union(&union(&floor, &wall).unwrap(), &end).unwrap();
    let out = fillet(
        &body,
        &[
            ("wall.face", "floor.flat"),
            ("wall.face", "floor.valley"),
            ("wall.face", "floor.ramp"),
            ("end.u_max", "floor.flat"),
        ],
        vr,
        "round",
    )
    .unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    // The ball in the valley: its centre on the valley's axis, R1 off the wall at its nearest.
    let balls: Vec<_> = out
        .face_ids()
        .filter_map(|f| match &out.face(f).surface {
            Surface::Sphere(s) => Some(s.clone()),
            _ => None,
        })
        .collect();
    assert_eq!(balls.len(), 1);
    let centre = balls[0].frame.origin;
    assert!((balls[0].radius - vr).abs() < 1e-12);
    assert!(
        centre.dist(Vec3::new(0.0, 4.0, vr)) < 1e-6,
        "the ball stops at {centre:?}"
    );
    assert!(measure::volume(&out) > measure::volume(&body));
}

/// A floor against a wall bowed in plan (a spline through points of y = 5 + `bow`·x²) and an end
/// wall whose face leans by `lean` a unit of height (back from the floor where negative), the
/// floor rounded `r` into both: the two
/// rounds run on into each other's walls and meet in a crease down to the floor. Then the walls'
/// corner is rounded 0.6, smaller than the floor's round, on down that crease: along the corner
/// edge, the short edge where the wall meets the end wall's round, and the crease between the two
/// rounds, where it dies out at the floor, the two rounds tangent to each other there.
fn corner_round_run_down_a_floor_crease(bow: f64, r: f64, lean: f64) {
    let base = extrude(
        &Profile::rect(Vec2::new(-1.0, 0.0), 22.0, 24.0),
        &up(-5.0),
        5.0,
        "base",
    )
    .unwrap();
    let mut pts: Vec<Vec2> = (-13..=11)
        .map(|i| Vec2::new(i as f64, 5.0 + bow * (i * i) as f64))
        .collect();
    pts.extend([Vec2::new(11.0, 12.0), Vec2::new(-13.0, 12.0)]);
    let outline = Profile::points(&pts, PointsInterp::Smooth { corner: 0.5 }, "face").unwrap();
    let wall = extrude(&outline, &up(-1.0), 12.0, "wall").unwrap();
    // The end wall's face x = −6 + lean·z, drawn on the xz plane and run along y.
    let q = |x: f64, z: f64| Vec2::new(x, -z);
    let end = extrude(
        &Profile::outline(vec![
            NamedSegment::line(q(-12.0, -1.0), q(-6.0 - lean, -1.0), "foot"),
            NamedSegment::line(q(-6.0 - lean, -1.0), q(-6.0 + 11.0 * lean, 11.0), "face"),
            NamedSegment::line(q(-6.0 + 11.0 * lean, 11.0), q(-12.0, 11.0), "top"),
            NamedSegment::line(q(-12.0, 11.0), q(-12.0, -1.0), "back"),
        ]),
        &Frame::new(Vec3::new(0.0, -12.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        24.0,
        "end",
    )
    .unwrap();
    let body = union(&union(&base, &wall).unwrap(), &end).unwrap();
    let floored = fillet(
        &body,
        &[("wall.face", "base.end"), ("end.face", "base.end")],
        r,
        "floor",
    )
    .unwrap();
    assert!(check::check(&floored).is_empty());
    // The creases at the corner: where two of the walls' faces and the floor's rounds meet at an
    // angle. (The wall's outline's other faces share its face's name, away from the corner.)
    let side = |f: FaceId| {
        floored.face(f).names.iter().any(|n| {
            (n.feature == "wall" && n.face == "face")
                || (n.feature == "end" && n.face == "face")
                || n.feature == "floor"
        })
    };
    let normal = |f: FaceId, p: Vec3| {
        let s = &floored.face(f).surface;
        let uv = s.project(p);
        s.normal(uv.x, uv.y) * if floored.face(f).reversed { -1.0 } else { 1.0 }
    };
    let creases: Vec<EdgeId> = floored
        .edge_ids()
        .filter(|&k| {
            let x = floored.edge(k);
            let Some(c) = &x.curve else { return false };
            let fs: Vec<FaceId> = floored
                .edge_uses(k)
                .iter()
                .map(|&u| floored.coedge_face(u))
                .collect();
            let m = c.eval(0.5 * (x.range.0 + x.range.1));
            fs.len() == 2
                && side(fs[0])
                && side(fs[1])
                && [x.start, x.end]
                    .iter()
                    .all(|&v| (floored.vertex(v).point.x + 5.5).abs() < 2.5)
                && normal(fs[0], m).cross(normal(fs[1], m)).norm() > 1e-3
        })
        .collect();
    // The crease's end on the floor, where the round dies out.
    let foot = creases
        .iter()
        .flat_map(|&k| [floored.edge(k).start, floored.edge(k).end])
        .map(|v| floored.vertex(v).point)
        .min_by(|a, b| a.z.total_cmp(&b.z))
        .unwrap();
    assert!(
        foot.z.abs() < 1e-9,
        "the crease ends on the floor, at {foot:?}"
    );
    let out = fillet_edges(&floored, &creases, 0.6, "corner").unwrap();
    assert!(check::check(&out).is_empty(), "{:?}", check::check(&out));
    // The corner's round adds material, and no crease is left at the corner: every edge there
    // between two of those faces and the round's is smooth, to the tangency its fit holds.
    assert!(measure::volume(&out) > measure::volume(&floored));
    let round = |f: FaceId| out.face(f).names.iter().any(|n| n.feature == "corner");
    assert!(out.face_ids().any(round));
    let died = out
        .face_ids()
        .filter(|&f| round(f))
        .flat_map(|f| out.face(f).loops.clone())
        .flat_map(|lp| out.lp(lp).coedges.clone())
        .map(|c| out.vertex(out.coedge_start(c)).point.dist(foot))
        .fold(f64::INFINITY, f64::min);
    assert!(
        died < 1e-6,
        "the round ends {died:e} from the crease's foot"
    );
}

#[test]
fn a_corner_round_smaller_than_the_floor_s_runs_on_down_the_crease_between_its_rounds() {
    corner_round_run_down_a_floor_crease(0.002, 1.0, -0.29);
}

#[test]
fn a_corner_round_dies_out_where_a_wider_floor_s_rounds_come_tangent() {
    corner_round_run_down_a_floor_crease(0.003, 1.5, -0.29);
}

/// The end wall upright: the corner's edge is a straight line, and the crease between the floor's
/// rounds leaves its foot along it and curls away, tighter than the corner's ball rolls. Square to
/// that chain the sections lean back as it curls, the ball they hold goes back up the walls and
/// comes down again, and the round folds over itself; square to the centres' path they do not, and
/// the round dies out at the floor so too, its plane turning to the chain's as the faces close.
#[test]
fn a_corner_round_down_a_floor_crease_that_curls_tighter_than_its_ball_does_not_fold() {
    corner_round_run_down_a_floor_crease(0.002, 1.0, 0.0);
}

/// The end wall leaning forward over the floor.
#[test]
fn a_corner_round_runs_down_the_floor_crease_under_a_wall_that_leans_over_it() {
    corner_round_run_down_a_floor_crease(0.002, 1.0, 0.29);
}
