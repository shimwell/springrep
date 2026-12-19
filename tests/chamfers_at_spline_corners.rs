use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, SQRT_2};

use springrep::{
    Error,
    blend::{chamfer, chamfer_edges, chamfer_two_edges, fillet},
    boolean::{difference, intersection, union},
    check,
    geom::{BSpline, Surface},
    loft::{Section, loft},
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, sphere},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::Brep,
};

const QUARTER_HEIGHT: f64 = 5.0;
const PRISM_HEIGHT: f64 = 10.0;
const X_EDGE: [(&str, &str); 1] = [("quarter.end", "quarter.x")];
const RIM: [(&str, &str); 3] = [
    X_EDGE[0],
    ("quarter.end", "quarter.wall"),
    ("quarter.end", "quarter.y"),
];

fn quarter_profile(radius: f64, wall: Segment) -> Profile {
    Profile::outline(vec![
        NamedSegment::line(Vec2::ZERO, Vec2::new(radius, 0.0), "x"),
        NamedSegment::new(wall, "wall"),
        NamedSegment::line(Vec2::new(0.0, radius), Vec2::ZERO, "y"),
    ])
}

fn quarter(radius: f64, wall: Segment) -> Brep {
    let profile = quarter_profile(radius, wall);
    extrude(&profile, &Frame::WORLD, QUARTER_HEIGHT, "quarter").unwrap()
}

fn circular_wall(radius: f64) -> Segment {
    Segment::Arc {
        center: Vec2::ZERO,
        radius,
        start: 0.0,
        sweep: FRAC_PI_2,
    }
}

fn rational_wall(radius: f64, control: f64) -> Segment {
    Segment::Bezier {
        ctrl: vec![
            Vec2::new(radius, 0.0),
            Vec2::new(control, control),
            Vec2::new(0.0, radius),
        ],
        weights: vec![1.0, FRAC_1_SQRT_2, 1.0],
    }
}

fn quarter_discs(radius: f64) -> [(Segment, &'static str); 2] {
    [
        (circular_wall(radius), "circle"),
        (rational_wall(radius, radius), "rational quadratic"),
    ]
}

// Five-point Gauss–Legendre on each of 16 equal panels.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const RULE: [(f64, f64); 5] = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let half = (b - a) / 32.0;
    (0..16)
        .map(|i| {
            let mid = a + (2.0 * f64::from(i) + 1.0) * half;
            half * RULE
                .iter()
                .map(|&(x, w)| w * f(mid + half * x))
                .sum::<f64>()
        })
        .sum()
}

// ∫₀ˣ √(r² − y²) dy.
fn under_circle(r: f64, x: f64) -> f64 {
    0.5 * (x * (r * r - x * x).sqrt() + r * r * (x / r).asin())
}

fn quarter_volume(radius: f64) -> f64 {
    PI * radius * radius / 4.0 * QUARTER_HEIGHT
}

fn volume_after_x_chamfer(radius: f64, d: f64) -> f64 {
    // At depth d − s the chamfer removes the strip y ≤ s: ∫₀ᵈ (d − y)√(R² − y²) dy.
    let removed =
        d * under_circle(radius, d) - (radius.powi(3) - (radius * radius - d * d).powf(1.5)) / 3.0;
    quarter_volume(radius) - removed
}

fn assert_volume(body: &Brep, want: f64, tolerance: f64, case: &str) {
    let problems = check::check(body);
    assert!(problems.is_empty(), "{case}: {problems:?}");
    let got = measure::volume(body);
    assert!(
        (got - want).abs() < tolerance,
        "{case}: {got:.12} vs {want:.12}"
    );
}

#[test]
fn a_blend_can_end_on_a_spline_wall_that_bends_away() {
    let radius: f64 = 2.0;
    let disc_radius = 2.0 * radius;
    let prism = quarter(disc_radius, rational_wall(disc_radius, disc_radius));
    let rounded = fillet(&prism, &X_EDGE, radius, "round").expect("spline wall fillet");
    // At y from the x edge the cut is radius − √(y(2 radius − y)) deep and
    // √(disc_radius² − y²) wide. With disc_radius = 2 radius the product of the
    // roots becomes (2 radius − y)√(y(y + 2 radius)), whose integral from 0 to radius is curved_part.
    let sqrt3 = 3.0_f64.sqrt();
    let curved_part = radius.powi(3) * (2.0 * sqrt3 - 1.5 * (2.0 + sqrt3).ln());
    let removed = radius * under_circle(disc_radius, radius) - curved_part;
    assert_volume(
        &rounded,
        quarter_volume(disc_radius) - removed,
        1e-7,
        "spline wall fillet",
    );
    assert_eq!(rounded.face_count(), 6, "spline wall fillet faces");

    let (r, d) = (10.0, 1.0);
    let want = volume_after_x_chamfer(r, d);
    for (wall, case) in quarter_discs(r) {
        let body = chamfer(&quarter(r, wall), &X_EDGE, d, "bevel")
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, case);
        assert_eq!(body.face_count(), 6, "{case}");
    }

    let top = 9.0;
    let top_frame = Frame::new(Vec3::Z * QUARTER_HEIGHT, Vec3::Z, Vec3::X).unwrap();
    let sections = [
        Section::new(quarter_profile(r, circular_wall(r)), Frame::WORLD),
        Section::new(quarter_profile(top, circular_wall(top)), top_frame),
    ];
    let cone = loft(&sections, true, "quarter").unwrap();
    assert!(
        cone.face_ids()
            .any(|f| matches!(cone.face(f).surface, Surface::Nurbs(_)))
    );
    let frustum = PI / 4.0 * QUARTER_HEIGHT / 3.0 * (r * r + r * top + top * top);
    // At depth u the radius grows, and the chamfer removes the strip y ≤ d − u.
    let slope = (r - top) / QUARTER_HEIGHT;
    let want = frustum - integral(0.0, d, |u| under_circle(top + slope * u, d - u));
    let body = chamfer(&cone, &X_EDGE, d, "bevel").expect("lofted quarter cone");
    assert_volume(&body, want, 1e-7, "lofted quarter cone");
}

#[test]
fn a_pocket_round_reaches_the_spline_without_leaving_a_cap_beyond_it() {
    let knots = [0., 0., 0., 0., 1., 1., 1., 1.];
    let heights: Vec<_> = (0..4)
        .map(|i| (0..4).map(|j| 5. + f64::from(2 * i + j) / 3.).collect())
        .collect();
    let slab = springrep::primitive::slab(
        &Frame::WORLD,
        [20., 20.],
        (&knots, &knots),
        &heights,
        "slab",
    )
    .unwrap();
    let frame = Frame::WORLD.translated(Vec3::new(8., 8., 2.));
    let cutter = block(&frame, Vec3::new(4., 4., 18.), "pit").unwrap();
    let pocket = difference(&slab, &cutter).unwrap();
    let edge = measure::edge_at(&pocket, Vec3::new(8., 12., 3.)).unwrap().0;
    let rounded = springrep::blend::fillet_edges(&pocket, &[edge], 1.8, "round").unwrap();
    let edge = measure::edge_at(&cutter, Vec3::new(8., 12., 3.)).unwrap().0;
    let cut = springrep::blend::fillet_edges(&cutter, &[edge], 1.8, "round").unwrap();
    let expected = difference(&slab, &cut).unwrap();
    assert_volume(&rounded, measure::volume(&expected), 1e-6, "pit");
}

#[test]
fn straight_rounds_stop_on_a_wall_that_bows_past_its_tangent_plane() {
    // An L whose uprights end at z = 6 + (x - 3)² / 20. The inside round
    // adds material up to the wall, the outside round takes it away.
    let points =
        [(0., 0.), (6., 0.), (6., 3.), (3., 3.), (3., 6.), (0., 6.)].map(|(x, y)| Vec2::new(x, y));
    let profile = Profile::polygon(&points, &["a", "b", "c", "d", "e", "f"]);
    let l = extrude(&profile, &Frame::WORLD, 9., "l").unwrap();
    let roof = Profile::outline(vec![
        NamedSegment::line(Vec2::new(-1., -1.), Vec2::new(7., -1.), "base"),
        NamedSegment::line(Vec2::new(7., -1.), Vec2::new(7., 6.8), "right"),
        NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![Vec2::new(7., 6.8), Vec2::new(3., 5.2), Vec2::new(-1., 6.8)],
                weights: vec![1.; 3],
            },
            "wall",
        ),
        NamedSegment::line(Vec2::new(-1., 6.8), Vec2::new(-1., -1.), "left"),
    ]);
    let frame = Frame::new(Vec3::new(0., 7., 0.), -Vec3::Y, Vec3::X).unwrap();
    let roof = extrude(&roof, &frame, 8., "roof").unwrap();
    let cut = intersection(&l, &roof).unwrap();
    for pair in [("l.c", "l.d"), ("l.a", "l.b")] {
        let before = intersection(&fillet(&l, &[pair], 1., "round").unwrap(), &roof).unwrap();
        let after = fillet(&cut, &[pair], 1., "round").unwrap();
        assert_volume(&after, measure::volume(&before), 1e-6, pair.0);
        assert_eq!(after.face_count(), before.face_count());
    }
}

#[test]
fn a_chamfer_round_a_quarter_disc_turns_from_a_spline_into_straight_edges() {
    let (r, d) = (10.0, 1.0);
    // At depth d − s, keep x > s, y > s and r < ρ = R − s.
    let kept = |s: f64| {
        let rho = r - s;
        let far = (rho * rho - s * s).sqrt();
        under_circle(rho, far) - under_circle(rho, s) - s * (far - s)
    };
    let want = quarter_volume(r) * (1.0 - d / QUARTER_HEIGHT) + integral(0.0, d, kept);
    for (wall, case) in quarter_discs(r) {
        let body = chamfer(&quarter(r, wall), &RIM, d, "bevel")
            .unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, case);
        assert_eq!(body.face_count(), 8, "{case}");
    }
}

#[test]
fn a_chamfer_named_by_the_spline_cannot_leave_the_straight_rim_sharp() {
    // The straight rim turns 4° into the spline, within the 5° chain angle.
    let (s, c) = 4.0_f64.to_radians().sin_cos();
    let start = Vec2::new(-20.0 * c, 20.0 * s);
    let p = [(0.0, 0.0), (8.0, 0.0), (16.0, -0.8), (23.92, -2.4)].map(|(x, y)| Vec2::new(x, y));
    let back = start + Vec2::new(s, c) * 15.0;
    let right = p[3] + Vec2::new(0.2, 0.99) * 15.0;
    let spline = Segment::Bezier {
        ctrl: p.to_vec(),
        weights: vec![1.0; 4],
    };
    let profile = Profile::outline(vec![
        NamedSegment::line(start, p[0], "line"),
        NamedSegment::new(spline, "spline"),
        NamedSegment::line(p[3], right, "right"),
        NamedSegment::line(right, back, "back"),
        NamedSegment::line(back, start, "left"),
    ]);
    let plate = extrude(&profile, &Frame::WORLD, PRISM_HEIGHT, "plate").unwrap();
    // The bottom rim leaves the second pass an edge to pick, which is not the straight rim.
    let pairs = [("plate.end", "plate.spline"), ("plate.start", "plate.back")];
    for pairs in [&pairs[..1], &pairs] {
        let bevel = chamfer(&plate, pairs, 0.2, "bevel");
        assert!(matches!(bevel, Err(Error::Unsupported(_))), "{pairs:?}");
    }
}

#[test]
fn chamfers_refuse_three_edges_at_a_spline_corner() {
    let body = quarter(10.0, rational_wall(10.0, 10.0));
    let mut edges = RIM.to_vec();
    edges.extend([
        ("quarter.x", "quarter.wall"),
        ("quarter.wall", "quarter.y"),
        ("quarter.y", "quarter.x"),
    ]);
    assert!(matches!(
        chamfer(&body, &edges, 1.0, "bevel"),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn a_chamfer_stops_on_a_wall_that_bows_forward() {
    let (r, d) = (1000.0, 0.5);
    let concave = quarter(r, rational_wall(r, 400.0));
    let body = chamfer(&concave, &X_EDGE, d, "bevel").unwrap();
    // The chamfer removes a strip of width x(y) and depth d - y.
    let wall = |t: f64| {
        let mid = 2. * FRAC_1_SQRT_2 * t * (1. - t);
        let weight = (1. - t).powi(2) + mid + t * t;
        Vec2::new(r * (1. - t).powi(2) + 400. * mid, r * t * t + 400. * mid) / weight
    };
    let removed = integral(0., d, |y| {
        let t = crossing(0., 1., |t| wall(t).y - y);
        wall(t).x * (d - y)
    });
    assert_volume(
        &body,
        measure::volume(&concave) - removed,
        1e-6,
        "concave wall",
    );
    let convex = quarter(r, rational_wall(r, r));
    let body = chamfer(&convex, &X_EDGE, d, "bevel").expect("the convex twin");
    assert_volume(&body, volume_after_x_chamfer(r, d), 1e-6, "convex twin");
}

#[test]
fn a_chamfer_ends_where_its_contact_touches_a_hole_at_either_end_of_the_rim() {
    // A quarter disc r/20 high less a hole of radius d = r/100 about the rim's end (r, 0), its top
    // rim bevelled by d. The bevel's top contact, at radius r − d, touches the hole at (r − d, 0).
    // At radius q the hole takes the angle θ(q) by the cosine rule, and the cut is q − (r − d)
    // deep, so the bevel removes ∫ q·(π/2 − θ(q))·(q − r + d) dq from r − d to r, taken in
    // q = r − d + t², where θ turns as the square root. The disc is symmetric about the plane
    // x = y, so a hole about the rim's other end, (0, r), takes the same.
    for r in [500.0, 50.0, 1000.0] {
        let (d, h) = (r / 100.0, r / 20.0);
        let theta = |q: f64| ((q * q + r * r - d * d) / (2.0 * r * q)).acos();
        let removed = integral(0.0, d.sqrt(), |t| {
            let q = r - d + t * t;
            q * (FRAC_PI_2 - theta(q)) * t * t * 2.0 * t
        });
        let at = Frame::WORLD.translated(-Vec3::Z);
        for end in [Vec2::new(r, 0.0), Vec2::new(0.0, r)] {
            let hole = extrude(&Profile::circle(end, 2.0 * d), &at, h + 2.0, "hole").unwrap();
            for (wall, case) in quarter_discs(r) {
                let case = format!("{case} {r} about {end:?}");
                assert_rim_bevel(r, wall, &hole, removed, &case);
            }
        }
    }
}

/// Bevels the top rim of a quarter disc of radius `r`, r/20 high, with `wall`, less `tool`, by
/// d = r/100, and checks that it takes `removed`, to 1e-8 mm over the bevel's face, d√2 wide round
/// a quarter turn.
fn assert_rim_bevel(r: f64, wall: Segment, tool: &Brep, removed: f64, case: &str) {
    let (d, h) = (r / 100.0, r / 20.0);
    let disc = extrude(&quarter_profile(r, wall), &Frame::WORLD, h, "quarter").unwrap();
    let body = difference(&disc, tool).unwrap();
    let mid = Vec3::new(r * FRAC_1_SQRT_2, r * FRAC_1_SQRT_2, h);
    let rim = measure::edge_at(&body, mid).unwrap().0;
    let out = chamfer_edges(&body, &[rim], d, "bevel").unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let tolerance = 1e-8 * d * SQRT_2 * FRAC_PI_2 * r;
    assert_volume(&out, measure::volume(&body) - removed, tolerance, case);
}

#[test]
fn a_chamfer_ends_where_its_wall_contact_touches_a_cylinder_along_either_straight_edge() {
    // The rational quadratic disc above less a cylinder of radius d about the top of its x edge,
    // the line y = 0, z = h, in place of the hole. The bevel's wall contact touches it at
    // (r, 0, h − d), and its top contact crosses it. At depth u the cylinder takes the band
    // y < ρ = √(d² − u²), the angle asin(ρ/q) at radius q, so the bevel removes
    // ∬ q·(π/2 − asin(ρ/q)) dq du over r − d + u ≤ q ≤ r, taken in u = d − w², where ρ turns as
    // the square root. A cylinder about the top of the y edge takes the same.
    for r in [500.0_f64, 50.0, 1000.0] {
        let d = r / 100.0;
        let removed = integral(0.0, d.sqrt(), |w| {
            let rho = w * (2.0 * d - w * w).sqrt();
            2.0 * w * integral(r - w * w, r, |q| q * (FRAC_PI_2 - (rho / q).asin()))
        });
        for edge in [Vec3::X, Vec3::Y] {
            let at = Frame::new(Vec3::Z * (r / 20.0) - edge, edge, Vec3::Z).unwrap();
            let tool = cylinder(&at, d, r + 2.0, "tool").unwrap();
            let case = format!("cylinder {r} along {edge:?}");
            assert_rim_bevel(r, rational_wall(r, r), &tool, removed, &case);
        }
    }
}

#[test]
fn a_chamfer_ends_where_both_its_contacts_touch_a_ball_at_either_end_of_the_rim() {
    // The rational quadratic disc above less a ball of radius d about the top of the rim's end,
    // (r, 0, h), in place of the hole. Both of the bevel's contacts touch it, the top one at
    // (r − d, 0, h) and the wall one at (r, 0, h − d). At depth u it takes the disc of radius
    // ρ = √(d² − u²) about (r, 0), whose edge lies at the angle 2·asin(√((ρ² − (r − q)²)/(4rq)))
    // at radius q by the half-angle rule. So the bevel removes ∬ q·(π/2 − that angle) dq du over
    // r − d + u ≤ q ≤ r, taken in q = r − ρ + t², where ρ² − (r − q)² = t²(2ρ − t²), and in
    // u = d·s²(3 − 2s), which eases both ends. A ball about the top of the rim's other end,
    // (0, r, h), takes the same.
    for r in [500.0_f64, 1000.0] {
        let d = r / 100.0;
        let removed = integral(0.0, 1.0, |s| {
            let u = d * s * s * (3.0 - 2.0 * s);
            let rho = (d * d - u * u).sqrt();
            let strip = integral((rho - d + u).sqrt(), rho.sqrt(), |t| {
                let q = r - rho + t * t;
                let taken = 2.0 * (t * ((2.0 * rho - t * t) / (4.0 * r * q)).sqrt()).asin();
                2.0 * t * q * (FRAC_PI_2 - taken)
            });
            6.0 * d * s * (1.0 - s) * strip
        });
        for end in [Vec3::X * r, Vec3::Y * r] {
            let at = Frame::WORLD.translated(end + Vec3::Z * (r / 20.0));
            let tool = sphere(&at, d, "tool").unwrap();
            let case = format!("ball {r} about {end:?}");
            assert_rim_bevel(r, rational_wall(r, r), &tool, removed, &case);
        }
    }
}

// Interpolate at chord lengths and add the two natural end conditions C″ = 0.
// Evaluating a spline with one unit control point gives a column of the collocation matrix.
fn natural_cubic(fit: &[(f64, f64)]) -> BSpline {
    let points: Vec<_> = fit.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect();
    let mut params = vec![0.0];
    for pair in points.windows(2) {
        params.push(params.last().unwrap() + pair[0].dist(pair[1]));
    }
    let end = *params.last().unwrap();
    let mut knots = vec![0.0; 4];
    knots.extend_from_slice(&params[1..params.len() - 1]);
    knots.extend([end; 4]);

    let n = points.len() + 2;
    let mut matrix = vec![vec![0.0; n]; n];
    for j in 0..n {
        let mut poles = vec![Vec3::ZERO; n];
        poles[j] = Vec3::X;
        let basis = BSpline::new(3, knots.clone(), poles).unwrap();
        for (i, &t) in params.iter().enumerate() {
            matrix[i][j] = basis.eval(t).x;
        }
        matrix[n - 2][j] = basis.eval_ders(0.0, 2)[2].x;
        matrix[n - 1][j] = basis.eval_ders(end, 2)[2].x;
    }

    let mut poles = points;
    poles.extend([Vec3::ZERO; 2]);
    for i in 0..n {
        let pivot = (i..n)
            .max_by(|&a, &b| matrix[a][i].abs().total_cmp(&matrix[b][i].abs()))
            .unwrap();
        matrix.swap(i, pivot);
        poles.swap(i, pivot);
        let diagonal = matrix[i][i];
        assert_ne!(diagonal, 0.0);
        for value in &mut matrix[i][i..] {
            *value /= diagonal;
        }
        poles[i] = poles[i] / diagonal;
        let (row, pole) = (matrix[i].clone(), poles[i]);
        for (j, (other, rhs)) in matrix.iter_mut().zip(&mut poles).enumerate() {
            if j != i {
                let factor = other[i];
                for (value, &coefficient) in other[i..].iter_mut().zip(&row[i..]) {
                    *value -= factor * coefficient;
                }
                *rhs -= pole * factor;
            }
        }
    }
    BSpline::new(3, knots, poles).unwrap()
}

fn crossing(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let positive = f(a) > 0.0;
    assert_ne!(
        positive,
        f(b) > 0.0,
        "the offset meets the chord on this span"
    );
    for _ in 0..50 {
        let mid = a.midpoint(b);
        if (f(mid) > 0.0) == positive {
            a = mid;
        } else {
            b = mid;
        }
    }
    a.midpoint(b)
}

fn inset_area(curve: &BSpline, s: f64) -> f64 {
    let inset = |t| {
        let [p, v, a] = curve.eval_ders(t, 2);
        let speed = v.norm();
        let tangent = v / speed;
        let turn = (a - tangent * tangent.dot(a)) / speed;
        let y = p.y - s * tangent.x;
        let dx = v.x + s * turn.y;
        (y, dx)
    };
    let (start, end) = curve.domain();
    let knots = curve.breakpoints(start, end);
    let (lo, hi) = if s == 0.0 {
        (start, end)
    } else {
        let above_chord = |t| inset(t).0 - s;
        (
            crossing(start, knots[0], above_chord),
            crossing(knots[knots.len() - 1], end, above_chord),
        )
    };
    let breaks: Vec<_> = [lo].into_iter().chain(knots).chain([hi]).collect();
    // Green's theorem along the offset from left to right. The return chord at y = s contributes zero.
    breaks
        .windows(2)
        .map(|w| {
            integral(w[0], w[1], |t| {
                let (y, dx) = inset(t);
                (y - s) * dx
            })
        })
        .sum()
}

#[test]
fn chamfers_follow_the_whole_top_rim_of_natural_cubic_prisms() {
    let fits: [&[(f64, f64)]; 2] = [
        &[
            (0.0, 0.0),
            (7.0, 9.0),
            (15.0, 5.0),
            (22.0, 11.0),
            (30.0, 0.0),
        ],
        &[(0.0, 0.0), (10.0, 6.0), (20.0, 7.0), (30.0, 0.0)],
    ];
    let d = 0.7;
    for fit in fits {
        let curve = natural_cubic(fit);
        // At depth d − s every wall has moved in by s, leaving area A(s).
        let want = inset_area(&curve, 0.0) * (PRISM_HEIGHT - d)
            + integral(0.0, d, |s| inset_area(&curve, s));
        let profile = Profile::outline(vec![
            NamedSegment::new(
                Segment::Spline {
                    curve,
                    reversed: true,
                },
                "spline",
            ),
            NamedSegment::line(Vec2::ZERO, Vec2::new(30.0, 0.0), "chord"),
        ]);
        let prism = extrude(&profile, &Frame::WORLD, PRISM_HEIGHT, "prism").unwrap();
        let rim = [("prism.end", "prism.spline"), ("prism.end", "prism.chord")];
        let case = format!("{} fit points", fit.len());
        let body = chamfer(&prism, &rim, d, "bevel").unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_volume(&body, want, 1e-7, &case);
    }
}

fn lens(z: f64) -> (Brep, Brep, BSpline) {
    // Start the periodic cubic away from the arc the lens keeps.
    let poles: Vec<_> = (4..14)
        .map(|k| {
            let t = PI * f64::from(k % 10) / 5.0;
            Vec3::new(14.0 * t.cos(), 8.0 * t.sin() + 5.0 * (2.0 * t).cos(), 0.0)
        })
        .collect();
    let curve = BSpline::periodic_uniform(3, &poles).unwrap();
    let profile = Profile::outline(vec![NamedSegment::new(
        Segment::Spline {
            curve: curve.clone(),
            reversed: false,
        },
        "wall",
    )]);
    let frame = |x, y, z, axis| Frame::new(Vec3::new(x, y, z), Vec3::Z, axis).unwrap();
    let a = extrude(&profile, &frame(0.0, 0.0, z, Vec3::X), 4.0, "a").unwrap();
    let b = extrude(&profile, &frame(10.0, 0.0, z, -Vec3::X), 4.0, "b").unwrap();
    let base = block(
        &frame(-8.0, -10.0, -8.0, Vec3::X),
        Vec3::new(26.0, 20.0, 8.0),
        "base",
    )
    .unwrap();
    (base, intersection(&a, &b).unwrap(), curve)
}

// Green's theorem along the two arcs offset inward by a and b. The second arc is
// the first turned half a turn about (5, 0), which we use as the origin.
fn lens_area(curve: &BSpline, a: f64, b: f64) -> f64 {
    let offset = |t, s: f64| {
        let [p, v, acc] = curve.eval_ders(t, 2);
        let normal = Vec3::Z.cross(v) / v.norm();
        let curvature = normal.dot(acc) / v.dot(v);
        (p - Vec3::X * 5.0 + normal * s, v * (1.0 - s * curvature))
    };
    // Newton steps for the two tip parameters where the offsets sum to zero.
    let tip = |mut u, mut v| {
        for _ in 0..8 {
            let (p, du) = offset(u, a);
            let (q, dv) = offset(v, b);
            let det = du.cross(dv).z;
            u -= (p + q).cross(dv).z / det;
            v -= du.cross(p + q).z / det;
        }
        (u, v)
    };
    let (a0, b1) = tip(4.0, 7.5);
    let (a1, b0) = tip(7.5, 4.0);
    let arc = |lo, hi, s| {
        let mut t = lo;
        let mut area = 0.0;
        for end in curve.breakpoints(lo, hi).into_iter().chain([hi]) {
            area += integral(t, end, |u| {
                let (p, v) = offset(u, s);
                p.cross(v).z / 2.0
            });
            t = end;
        }
        area
    };
    arc(a0, a1, a) + arc(b0, b1, b)
}

#[test]
fn lens_boss_chamfers_meet_at_both_tips() {
    let (base, prism, curve) = lens(0.0);
    let boss = union(&base, &prism).unwrap();
    let p = curve.eval(6.0);
    let edges =
        [p, Vec3::X * 10.0 - p].map(|q| measure::edge_at(&boss, q + Vec3::Z * 4.0).unwrap().0);
    let out = chamfer_edges(&boss, &edges, 1.0, "bevel").unwrap();
    let want = 26.0 * 20.0 * 8.0
        + 3.0 * lens_area(&curve, 0.0, 0.0)
        + integral(0.0, 1.0, |s| lens_area(&curve, s, s));
    assert_volume(&out, want, 1e-7, "boss");
    assert_eq!(out.face_count(), 11);
}

#[test]
fn lens_pocket_rounds_miter_at_both_tips() {
    let (base, prism, curve) = lens(-4.0);
    let pocket = difference(&base, &prism).unwrap();
    let p = curve.eval(6.0);
    let edges = [p, Vec3::X * 10.0 - p].map(|q| measure::edge_at(&pocket, q).unwrap().0);
    for r in [0.75, 1.0] {
        let out = springrep::blend::fillet_edges(&pocket, &edges, r, "round").unwrap();
        // At height r sin(t) above the wall contact the horizontal cut
        // is the lens bounded by the two outward offsets r(1-cos(t)).
        let want = 26.0 * 20.0 * 8.0
            - (4.0 - r) * lens_area(&curve, 0.0, 0.0)
            - integral(0.0, PI / 2.0, |t| {
                let s = r * (t.cos() - 1.0);
                r * t.cos() * lens_area(&curve, s, s)
            });
        assert_volume(&out, want, 1e-7, "mitered pocket");
    }
}

#[test]
fn lens_pocket_chamfer_ends_on_the_other_wall_continued() {
    let (base, prism, curve) = lens(-4.0);
    let pocket = difference(&base, &prism).unwrap();
    let p = curve.eval(6.0);
    let edge = measure::edge_at(&pocket, p).unwrap().0;
    let wall = measure::face_at(&pocket, p - Vec3::Z).unwrap().0;
    let out = chamfer_two_edges(&pocket, edge, wall, 1.0, 0.5, "bevel").unwrap();
    let want = 26.0 * 20.0 * 8.0
        - 3.0 * lens_area(&curve, 0.0, 0.0)
        - integral(0.0, 1.0, |s| lens_area(&curve, -0.5 * s, 0.0));
    assert_volume(&out, want, 1e-7, "pocket");
    assert_eq!(out.face_count(), 10);
}
