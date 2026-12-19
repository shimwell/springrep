//! Section blends on ring edges, circles between faces turned about one axis: each blend is its
//! section turned about the axis, so its volume and area follow by Pappus from the section's.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{fillet_conic, fillet_g2},
    boolean::difference,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cone, cylinder, sphere, torus},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

fn edge(b: &Brep, at: Point3) -> EdgeId {
    let (e, d) = measure::edge_at(b, at).unwrap();
    assert!(d < 1e-9, "no edge at {at:?}");
    e
}

fn valid(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
}

/// The relative error of `got` against `want`, printed, and held under `rel`.
fn near(what: &str, got: f64, want: f64, rel: f64) {
    let err = (got - want).abs() / want.abs();
    println!("{what}: {got} against {want}, relative error {err:.1e}");
    assert!(err < rel, "{what}: {got} against {want}");
}

/// A parabolic section, `rho` ½: the rational quadratic of middle weight 1 from `corner + a` over
/// the corner to `corner + b`, `a` and `b` square to each other and `d` long, in the half plane
/// `x` from the axis and `y` along it. What the blend takes from that corner turned about the axis,
/// and the area of the blend face, both by Pappus:
///
/// - Seen from the corner, the arc `(B₀(t)·a + B₂(t)·b)/W(t)` sweeps the fan `½|a×b|∫(αβ' − α'β)`,
///   which for the parabola, with `s = t/(1 − t)`, is `|a×b|·∫₀^∞ s/(1 + s)⁴ ds = |a×b|/6`; its
///   first moment about the corner is `|a×b|/3·(a + b)·∫₀^∞ s/(1 + s)⁶ ds = |a×b|(a + b)/30`,
///   so its centroid lies `(a + b)/5` from the corner.
/// - The arc is `corner + (1 − t)²a + t²b`, its speed `2d·√((1 − t)² + t²)`; with `u = t − ½` the
///   speed is `2√2·d·√(u² + ¼)` and the distance from the axis, less its odd part, is
///   `x_c + (¼ + u²)(a_x + b_x)`, integrated in closed form.
fn parabola_rim(corner: Vec2, a: Vec2, b: Vec2) -> (f64, f64) {
    let d = a.norm();
    let fan = d * d / 6.0;
    let centroid = corner.x + (a.x + b.x) / 5.0;
    let taken = 2.0 * PI * centroid * fan;
    // ∫ √(u² + q²) and ∫ u²√(u² + q²) over [−½, ½], q = ½.
    let q: f64 = 0.5;
    let f0 = |u: f64| 0.5 * (u * (u * u + q * q).sqrt() + q * q * (u / q).asinh());
    let f2 = |u: f64| {
        u * (2.0 * u * u + q * q) * (u * u + q * q).sqrt() / 8.0 - q.powi(4) * (u / q).asinh() / 8.0
    };
    let i0 = f0(0.5) - f0(-0.5);
    let i2 = f2(0.5) - f2(-0.5);
    let sum = a.x + b.x;
    let face = 2.0 * PI * 2.0 * 2f64.sqrt() * d * ((corner.x + 0.25 * sum) * i0 + sum * i2);
    (taken, face)
}

#[test]
fn a_cylinder_s_rim_takes_a_conic_turned_about_its_axis() {
    // The cylinder of radius 5, 10 tall, its top rim blended by the conic of rho ½ set back 2:
    // in the half plane through the axis the corner is (5, 10) and the legs run to (3, 10) and
    // (5, 8). The top loses the ring from 3 to 5, the side a band 2 tall.
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let rim = edge(&c, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_conic(&c, &[rim], 2.0, 0.5, "k").unwrap();
    valid(&out);
    let (taken, face) = parabola_rim(
        Vec2::new(5.0, 10.0),
        Vec2::new(-2.0, 0.0),
        Vec2::new(0.0, -2.0),
    );
    near("volume", measure::volume(&out), 250.0 * PI - taken, 1e-12);
    let area = 50.0 * PI + 100.0 * PI - PI * (25.0 - 9.0) - 2.0 * PI * 5.0 * 2.0 + face;
    near("area", measure::area(&out), area, 1e-12);
    let names = out.name_counts();
    assert_eq!(names.get("k.round"), Some(&1), "{names:?}");
    assert_eq!(names.len(), 4, "{names:?}");
    // Both rims at once: the bottom's section is the top's mirrored, taking as much.
    let foot = edge(&c, Point3::new(5.0, 0.0, 0.0));
    let both = fillet_conic(&c, &[rim, foot], 2.0, 0.5, "k").unwrap();
    valid(&both);
    near(
        "volume of both",
        measure::volume(&both),
        250.0 * PI - 2.0 * taken,
        1e-12,
    );
}

#[test]
fn a_hole_s_rim_takes_the_conic_on_the_inside_of_its_ring() {
    // A 20 × 20 plate 4 thick with a hole of radius 3 through it, the hole's top rim blended by
    // the conic of rho ½ set back 1: the face of the hole faces the axis, so the section's corner
    // (3, 4) has its legs to (4, 4) and (3, 3), and the blend turns inside its ring.
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 4.0), "p").unwrap();
    let below = Frame::new(Point3::new(10.0, 10.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let bore = cylinder(&below, 3.0, 6.0, "h").unwrap();
    let holed = difference(&plate, &bore).unwrap();
    let rim = edge(&holed, Point3::new(13.0, 10.0, 4.0));
    let out = fillet_conic(&holed, &[rim], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (taken, face) = parabola_rim(
        Vec2::new(3.0, 4.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(0.0, -1.0),
    );
    near(
        "volume",
        measure::volume(&out),
        1600.0 - 36.0 * PI - taken,
        1e-12,
    );
    let before = 2.0 * (400.0 - 9.0 * PI) + 4.0 * 20.0 * 4.0 + 2.0 * PI * 3.0 * 4.0;
    let area = before - PI * (16.0 - 9.0) - 2.0 * PI * 3.0 * 1.0 + face;
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn an_arc_of_a_ring_takes_its_share_of_the_turned_section() {
    // A half cylinder, the half disc of radius 5 on y ≥ 0 drawn 10 tall, its top arc blended as
    // the whole cylinder's rim is: half of everything the whole rim's blend leaves, and the flat
    // side, 10 × 10, loses the section's fan at each of its two top corners.
    let half = Profile {
        loops: vec![ProfileLoop {
            segments: vec![
                NamedSegment::new(
                    Segment::Arc {
                        center: Vec2::ZERO,
                        radius: 5.0,
                        start: 0.0,
                        sweep: PI,
                    },
                    "round",
                ),
                NamedSegment::new(
                    Segment::Line {
                        a: Vec2::new(-5.0, 0.0),
                        b: Vec2::new(5.0, 0.0),
                    },
                    "flat",
                ),
            ],
        }],
    };
    let d = extrude(&half, &Frame::WORLD, 10.0, "d").unwrap();
    let rim = edge(&d, Point3::new(0.0, 5.0, 10.0));
    let out = fillet_conic(&d, &[rim], 2.0, 0.5, "k").unwrap();
    valid(&out);
    let (taken, face) = parabola_rim(
        Vec2::new(5.0, 10.0),
        Vec2::new(-2.0, 0.0),
        Vec2::new(0.0, -2.0),
    );
    near(
        "volume",
        measure::volume(&out),
        (250.0 * PI - taken) / 2.0,
        1e-10,
    );
    let round = 50.0 * PI + 100.0 * PI - PI * (25.0 - 9.0) - 2.0 * PI * 5.0 * 2.0 + face;
    let flat = 100.0 - 2.0 * (4.0 / 6.0);
    near("area", measure::area(&out), round / 2.0 + flat, 1e-10);
}

#[test]
fn a_g2_section_turns_about_a_rim_between_straight_sections() {
    // The G2 section on the cylinder's top rim: the same tool as on a block's edge, turned. Its
    // contacts are where a ball of radius 1 touches, 1 from the corner on each face, so the top
    // keeps the disc of radius 4 and the side all but its top 1. The section's area is what the
    // same blend takes from a block's square edge 10 long, a tenth of it; turned, its centroid
    // lies between the contacts' distances from the axis, 4 and 5.
    let cube = block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "b").unwrap();
    let top = edge(&cube, Point3::new(10.0, 5.0, 10.0));
    let straight = fillet_g2(&cube, &[top], 1.0, 0.9, "k").unwrap();
    let section = (1000.0 - measure::volume(&straight)) / 10.0;
    assert!(section > 0.0 && section < 0.5, "{section}");
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let rim = edge(&c, Point3::new(5.0, 0.0, 10.0));
    let out = fillet_g2(&c, &[rim], 1.0, 0.9, "k").unwrap();
    valid(&out);
    let taken = 250.0 * PI - measure::volume(&out);
    let (lo, hi) = (2.0 * PI * 4.0 * section, 2.0 * PI * 5.0 * section);
    assert!(taken > lo && taken < hi, "{taken} not in ({lo}, {hi})");
    for p in [Point3::new(3.999, 0.0, 10.0), Point3::new(5.0, 0.0, 8.999)] {
        assert!(measure::face_at(&out, p).unwrap().1 < 1e-9, "{p:?}");
    }
}

/// A piece of a section's outline in the half plane through the axis.
enum Piece {
    Line(Vec2, Vec2),
    /// The circle about `c` of radius `r` from the angle `from` to `to`.
    Arc {
        c: Vec2,
        r: f64,
        from: f64,
        to: f64,
    },
    /// The parabola `(1 − t)²p₀ + 2t(1 − t)p₁ + t²p₂`, a conic of rho ½.
    Parabola([Vec2; 3]),
}

/// Five-point Gauss–Legendre nodes and weights on [−1, 1].
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

fn parabola(p: &[Vec2; 3], t: f64) -> (Vec2, Vec2) {
    let at = p[0] * ((1.0 - t) * (1.0 - t)) + p[1] * (2.0 * t * (1.0 - t)) + p[2] * (t * t);
    let d = (p[1] - p[0]) * (2.0 * (1.0 - t)) + (p[2] - p[1]) * (2.0 * t);
    (at, d)
}

/// The volume the closed outline `pieces` sweeps turned once about the axis, `2π∬x dA`, by
/// Green's theorem `2π|∮ x²/2 dy|`: on a line and an arc in closed form, on the parabola, where
/// `x²·y'` is a polynomial of degree five, exactly by five-point Gauss.
fn turned(pieces: &[Piece]) -> f64 {
    let mut sum = 0.0;
    for piece in pieces {
        sum += match *piece {
            Piece::Line(a, b) => (b.y - a.y) * (a.x * a.x + a.x * b.x + b.x * b.x) / 6.0,
            Piece::Arc { c, r, from, to } => {
                // x = cₓ + r cos φ, dy = r cos φ dφ.
                let f = |p: f64| {
                    c.x * c.x * r * p.sin()
                        + 2.0 * c.x * r * r * (p / 2.0 + (2.0 * p).sin() / 4.0)
                        + r.powi(3) * (p.sin() - p.sin().powi(3) / 3.0)
                };
                (f(to) - f(from)) / 2.0
            }
            Piece::Parabola(ref p) => GAUSS
                .iter()
                .map(|&(x, w)| {
                    let (q, d) = parabola(p, 0.5 + 0.5 * x);
                    0.5 * w * q.x * q.x / 2.0 * d.y
                })
                .sum(),
        };
    }
    2.0 * PI * sum.abs()
}

/// The area of the parabola `p` turned once about the axis, `2π∫x ds`, by five-point Gauss on
/// 400 panels: the integrand is analytic on the arc, so this is the integral to rounding.
fn turned_arc(p: &[Vec2; 3]) -> f64 {
    let n = 400;
    let mut sum = 0.0;
    for k in 0..n {
        for &(x, w) in &GAUSS {
            let t = (k as f64 + 0.5 + 0.5 * x) / n as f64;
            let (q, d) = parabola(p, t);
            sum += w * 0.5 / n as f64 * q.x * d.norm();
        }
    }
    2.0 * PI * sum
}

/// The section of a conic of rho ½ set back `d` on a rim at `p` between the plane through it
/// square to the axis, the face running in toward the axis, and the circle about `c` of radius `r`
/// through it running down: the contact `d` in along the plane, the contact a chord `d` down the
/// circle, and the apex where the two faces' tangents there meet. The outline of what the blend
/// takes, and the parabola.
fn plane_and_circle(p: Vec2, c: Vec2, r: f64, d: f64) -> (Vec<Piece>, [Vec2; 3]) {
    let ta = p - Vec2::new(d, 0.0);
    let from = (p.y - c.y).atan2(p.x - c.x);
    let to = from - 2.0 * (d / (2.0 * r)).asin();
    let tb = c + Vec2::new(to.cos(), to.sin()) * r;
    // Down the circle, clockwise, the tangent at the contact; back along it to the plane.
    let u = Vec2::new(to.sin(), -to.cos());
    let apex = tb - u * ((tb.y - p.y) / u.y);
    let conic = [ta, apex, tb];
    let pieces = vec![
        Piece::Line(p, ta),
        Piece::Parabola(conic),
        Piece::Arc {
            c,
            r,
            from: to,
            to: from,
        },
    ];
    (pieces, conic)
}

#[test]
fn a_ball_s_rim_takes_a_conic_on_its_sphere() {
    // The ball of radius 5 below the plane z = 3, its rim of radius 4 blended by the conic of rho
    // ½ set back 1: along the top to (3, 3), a chord 1 down the sphere, the conic tangent to
    // both there. The top loses the ring from 3 to 4, the sphere the zone above the contact.
    let ball = sphere(&Frame::WORLD, 5.0, "s").unwrap();
    let above = Frame::new(Point3::new(-10.0, -10.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let cut = difference(
        &ball,
        &block(&above, Vec3::new(20.0, 20.0, 10.0), "a").unwrap(),
    )
    .unwrap();
    let rim = edge(&cut, Point3::new(4.0, 0.0, 3.0));
    let out = fillet_conic(&cut, &[rim], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let (pieces, conic) = plane_and_circle(Vec2::new(4.0, 3.0), Vec2::ZERO, 5.0, 1.0);
    let whole = 4.0 / 3.0 * PI * 125.0 - PI * 4.0 * 13.0 / 3.0;
    near(
        "volume",
        measure::volume(&out),
        whole - turned(&pieces),
        1e-12,
    );
    let area =
        16.0 * PI + 80.0 * PI - 7.0 * PI - 2.0 * PI * 5.0 * (3.0 - conic[2].y) + turned_arc(&conic);
    near("area", measure::area(&out), area, 1e-12);
}

/// `∫ f` over [a, b] by Gauss–Legendre's five points on each of `n` equal spans (M. Abramowitz and
/// I. A. Stegun, *Handbook of Mathematical Functions*, 1964, 25.4.29).
fn gauss(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let x = [
        0.0,
        0.538_469_310_105_683_1,
        -0.538_469_310_105_683_1,
        0.906_179_845_938_664,
        -0.906_179_845_938_664,
    ];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
        0.236_926_885_056_189_1,
    ];
    let h = (b - a) / n as f64;
    (0..n)
        .map(|i| {
            let m = a + h * (i as f64 + 0.5);
            (0..5).map(|k| w[k] * f(m + 0.5 * h * x[k])).sum::<f64>() * 0.5 * h
        })
        .sum()
}

#[test]
fn a_hole_s_rim_in_a_ball_takes_only_its_own_arc_of_the_ring() {
    // A ball of radius 10 with a square hole down from its top, x from −2 to 2 and y from −3 to 1,
    // its rim on the wall x = −2 blended by the conic of rho 0.3 set back 1. The rim is an arc of
    // the circle the wall's plane cuts from the ball, ending on the walls y = −3 and y = 1; the
    // circle's far side, under the ball, runs between those walls too but is no edge of it, and
    // the blend takes nothing there.
    let ball = sphere(&Frame::WORLD, 10.0, "s").unwrap();
    let hole = block(
        &Frame::new(Point3::new(-2.0, -3.0, 4.0), Vec3::Z, Vec3::X).unwrap(),
        Vec3::new(4.0, 4.0, 8.0),
        "h",
    )
    .unwrap();
    let holed = difference(&ball, &hole).unwrap();
    let rim = edge(&holed, Point3::new(-2.0, -1.0, 95f64.sqrt()));
    let (rho, d) = (0.3, 1.0);
    let out = fillet_conic(&holed, &[rim], d, rho, "k").unwrap();
    valid(&out);
    let blends = out
        .face_ids()
        .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "k"))
        .count();
    assert_eq!(blends, 1);
    // The section in the half plane about the x axis, (ρ, h) its distance from the axis and its
    // x: the corner on the rim, the contact 1 from it along the wall h = −2, the contact a chord 1
    // from it down the sphere, the conic between over the meeting of the faces' tangents there.
    let corner = Vec2::new(96f64.sqrt(), -2.0);
    let on_wall = corner - Vec2::new(d, 0.0);
    let a = corner.y.atan2(corner.x);
    let b = a - 2.0 * (d / 20.0).asin();
    let on_ball = Vec2::new(b.cos(), b.sin()) * 10.0;
    let tangent = Vec2::new(-b.sin(), b.cos());
    let apex = on_ball + tangent * ((-2.0 - on_ball.y) / tangent.y);
    let w = rho / (1.0 - rho);
    // The section turned about the axis between the planes y = −3 and y = 1, on the ball's top:
    // at ρ from the axis through Θ(ρ) = acos(−3/ρ) − acos(1/ρ), whatever the height. What it takes
    // is ∬ ρ·Θ(ρ) dA, by Green's theorem ∮ G(ρ) dh round the section with
    // G(ρ) = ½ρ²·Θ(ρ) − ½(−3·√(ρ² − 9) − √(ρ² − 1)), ∂G/∂ρ = ρ·Θ(ρ). Along the wall h is fixed.
    let g = |r: f64| {
        0.5 * r * r * ((-3.0 / r).acos() - (1.0 / r).acos())
            - 0.5 * (-3.0 * (r * r - 9.0).sqrt() - (r * r - 1.0).sqrt())
    };
    let conic = |u: f64| {
        let (b0, b1, b2) = ((1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u);
        let (d0, d1, d2) = (-2.0 * (1.0 - u), 2.0 - 4.0 * u, 2.0 * u);
        let num = on_wall * b0 + apex * (w * b1) + on_ball * b2;
        let den = b0 + w * b1 + b2;
        let dnum = on_wall * d0 + apex * (w * d1) + on_ball * d2;
        let dden = d0 + w * d1 + d2;
        (
            num * (1.0 / den),
            (dnum * den - num * dden) * (1.0 / (den * den)),
        )
    };
    let along_conic = gauss(
        &|u| {
            let (q, dq) = conic(u);
            g(q.x) * dq.y
        },
        0.0,
        1.0,
        64,
    );
    let along_ball = gauss(&|t| g(10.0 * t.cos()) * 10.0 * t.cos(), b, a, 64);
    let taken = (along_conic + along_ball).abs();
    near(
        "volume",
        measure::volume(&out),
        measure::volume(&holed) - taken,
        1e-10,
    );
}

#[test]
fn a_torus_s_rim_takes_a_conic_on_its_tube() {
    // The torus about z, its tube of radius 3 round the circle of radius 10, below z = 1: the
    // outer rim, at 10 + √8, blended by the conic of rho ½ set back ½. The solid less the outline
    // turned about the axis.
    let ring = torus(&Frame::WORLD, 10.0, 3.0, "t").unwrap();
    let above = Frame::new(Point3::new(-20.0, -20.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    let cut = difference(
        &ring,
        &block(&above, Vec3::new(40.0, 40.0, 10.0), "a").unwrap(),
    )
    .unwrap();
    let outer = 10.0 + 8f64.sqrt();
    let rim = edge(&cut, Point3::new(outer, 0.0, 1.0));
    let before = measure::volume(&cut);
    let out = fillet_conic(&cut, &[rim], 0.5, 0.5, "k").unwrap();
    valid(&out);
    let (pieces, _) = plane_and_circle(Vec2::new(outer, 1.0), Vec2::new(10.0, 0.0), 3.0, 0.5);
    near(
        "volume taken",
        before - measure::volume(&out),
        turned(&pieces),
        1e-9,
    );
}

#[test]
fn a_frustum_s_rim_takes_a_conic_between_plane_and_cone() {
    // The frustum from radius 6 at the bottom to 4 at the top, 5 tall, its top rim blended by the
    // conic of rho ½ set back 1: along the top to (3, 5), down the cone's slant, (2, −5)/√29, to
    // the other contact, the corner the apex.
    let f = cone(&Frame::WORLD, 6.0, 4.0, 5.0, "f").unwrap();
    let rim = edge(&f, Point3::new(4.0, 0.0, 5.0));
    let out = fillet_conic(&f, &[rim], 1.0, 0.5, "k").unwrap();
    valid(&out);
    let p = Vec2::new(4.0, 5.0);
    let slant = Vec2::new(2.0, -5.0) * (1.0 / 29f64.sqrt());
    let (ta, tb) = (p - Vec2::new(1.0, 0.0), p + slant);
    let conic = [ta, p, tb];
    let pieces = [
        Piece::Line(p, ta),
        Piece::Parabola(conic),
        Piece::Line(tb, p),
    ];
    let whole = PI * 5.0 * (36.0 + 24.0 + 16.0) / 3.0;
    near(
        "volume",
        measure::volume(&out),
        whole - turned(&pieces),
        1e-12,
    );
    let side = PI * (6.0 + 4.0) * 29f64.sqrt();
    let band = PI * (4.0 + tb.x) * 1.0;
    let area = 36.0 * PI + 16.0 * PI + side - 7.0 * PI - band + turned_arc(&conic);
    near("area", measure::area(&out), area, 1e-12);
}

#[test]
fn ring_section_blends_refuse_what_they_cannot_build() {
    let c = cylinder(&Frame::WORLD, 5.0, 10.0, "c").unwrap();
    let rim = edge(&c, Point3::new(5.0, 0.0, 10.0));
    let refused = |r: Result<Brep, Error>, why: &str| match r {
        Err(Error::InvalidInput(m)) => assert!(m.contains(why), "{m}"),
        other => panic!("{why}: {:?}", other.map(|b| measure::volume(&b))),
    };
    // Across the top to the axis, and past it.
    refused(fillet_conic(&c, &[rim], 5.0, 0.5, "k"), "axis");
    refused(fillet_conic(&c, &[rim], 7.0, 0.5, "k"), "axis");
    // Down the side of a disc 5 thick further than it is tall.
    let disc = cylinder(&Frame::WORLD, 20.0, 5.0, "c").unwrap();
    let rim = edge(&disc, Point3::new(20.0, 0.0, 5.0));
    refused(fillet_conic(&disc, &[rim], 6.0, 0.5, "k"), "runs past");
    // Round a boss's foot, a concave ring, set back further up the boss than it stands.
    let plate = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 4.0), "p").unwrap();
    let on = Frame::new(Point3::new(10.0, 10.0, 4.0), Vec3::Z, Vec3::X).unwrap();
    let boss = springrep::boolean::union(&plate, &cylinder(&on, 3.0, 5.0, "b").unwrap()).unwrap();
    let foot = edge(&boss, Point3::new(13.0, 10.0, 4.0));
    refused(fillet_conic(&boss, &[foot], 6.0, 0.5, "k"), "runs past");
    // A hole of radius 3 in the middle of a 20 × 20 block 10 thick, its rim set back 7.5: down
    // the hole that fits, but across the top it runs past the block's sides, 7 from the rim at
    // their nearest.
    let thick = block(&Frame::WORLD, Vec3::new(20.0, 20.0, 10.0), "p").unwrap();
    let below = Frame::new(Point3::new(10.0, 10.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let holed = difference(&thick, &cylinder(&below, 3.0, 12.0, "h").unwrap()).unwrap();
    let rim = edge(&holed, Point3::new(13.0, 10.0, 10.0));
    refused(fillet_conic(&holed, &[rim], 7.5, 0.5, "k"), "runs past");
    assert!(fillet_conic(&holed, &[rim], 6.5, 0.5, "k").is_ok());
    // On the ball's rim, a conic so full it is flatter at its contact than the sphere it leaves
    // would pass outside the sphere there.
    let ball = sphere(&Frame::WORLD, 5.0, "s").unwrap();
    let above = Frame::new(Point3::new(-10.0, -10.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let cut = difference(
        &ball,
        &block(&above, Vec3::new(20.0, 20.0, 10.0), "a").unwrap(),
    )
    .unwrap();
    let rim = edge(&cut, Point3::new(4.0, 0.0, 3.0));
    refused(fillet_conic(&cut, &[rim], 2.0, 0.95, "k"), "leaves a face");
    // A G2 section must instead bend with the sphere at that end.
    // Its sizing ball's centre is on the radius 4.5 sphere at z = 2.5.
    let out = fillet_g2(&cut, &[rim], 0.5, 0.6, "k").unwrap();
    valid(&out);
    let x = 14_f64.sqrt();
    let plane = Vec3::new(x, 0., 3.);
    let skin = Vec3::new(x, 0., 2.5) * (5. / 4.5);
    let f = out
        .face_ids()
        .find(|&f| out.face(f).names.iter().any(|n| n.feature == "k"))
        .unwrap();
    let s = &out.face(f).surface;
    let [a, b] = [plane, skin].map(|p| {
        let uv = s.project(p);
        assert!(s.eval(uv.x, uv.y).dist(p) < 1e-7);
        uv
    });
    let curvature = |v| {
        let (_, _, d) = s.d1(a.x, v);
        let (_, _, dd) = s.d2(a.x, v);
        d.cross(dd).norm() / d.norm().powi(3)
    };
    assert!(curvature(a.y) < 1e-7);
    near("sphere curvature", curvature(b.y), 1. / 5., 1e-7);
    near(
        "middle curvature",
        curvature((a.y + b.y) * 0.5),
        1. / 0.6,
        1e-7,
    );
}
