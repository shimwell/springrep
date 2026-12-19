//! A chamfer and a fillet on the top rim of a prism whose outline is one closed cubic spline (issue
//! #674). The spline's two ends meet at a right-angled corner at (10, 0), so it is periodic but not
//! smooth there, and a cut that keeps x − y ≤ `cut` takes that corner off. The rim left is curved
//! all along and ends on the cut's plane at both ends, short of the corner.
//!
//! Write `C(t)` for the spline, `N` for its left unit normal and `κ` for its signed curvature. The
//! blend's sides lie on the faces' own surfaces, and the wall's surface follows the spline on past
//! both ends of the rim. Its section lies in the plane square to the curve, where at `u` in from
//! the wall it cuts `D(u)` deep: `d − u` for a chamfer `d` wide, `r − √(r² − (r − u)²)` for a fillet
//! of radius `r`. A length `ds` of the curve is `(1 − κu)·ds` long there. So the blend takes the
//! integral of `D(u)(1 − κu)|C′(t)|` over its width and the spline's whole parameter range, keeping
//! the points `C(t) + u·N(t)` the cut keeps. The cut is linear in `u`, so the integral in `u` is a
//! closed form; the one in `t` is taken by Simpson's rule on each stretch between the knots and the
//! places where the section's two ends meet the cut's plane.

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::split,
    check,
    geom::NurbsCurve,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId},
};

const HEIGHT: f64 = 5.0;

fn spline() -> NurbsCurve {
    let poles = [
        (10.0, 0.0),
        (10.0, 10.0),
        (0.0, 12.0),
        (-4.0, 4.0),
        (0.0, 0.0),
        (10.0, 0.0),
    ];
    NurbsCurve::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0],
        poles.map(|(x, y)| Vec3::new(x, y, 0.0)).to_vec(),
        None,
    )
    .unwrap()
}

/// The root of `g` in `[a, b]`, across which it changes sign, by bisection.
fn root(g: impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> f64 {
    for _ in 0..100 {
        let m = 0.5 * (a + b);
        if (g(m) < 0.0) == (g(a) < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// What a blend `width` wide on the rim of `c` takes where the cut keeps x − y ≤ `cut`, given
/// `taken(κ, u)`, the integral of `D(u)(1 − κu)` in `u`.
fn takes(c: &NurbsCurve, cut: f64, width: f64, taken: impl Fn(f64, f64) -> f64) -> f64 {
    // At `t` the cut keeps `C + u·N` where `f + u·g ≤ 0`.
    let across = |t: f64| {
        let (p, d1, d2) = c.d2(t);
        let speed = d1.norm();
        let n = Vec3::new(-d1.y, d1.x, 0.0) / speed;
        let bend = d1.cross(d2).z / speed.powi(3);
        (p.x - p.y - cut, n.x - n.y, speed, bend)
    };
    let slice = |t: f64| {
        let (f, g, speed, bend) = across(t);
        let (lo, hi) = if g > 0.0 {
            (0.0, width.min(-f / g))
        } else if g < 0.0 {
            ((-f / g).max(0.0), width)
        } else if f <= 0.0 {
            (0.0, width)
        } else {
            return 0.0;
        };
        if hi > lo {
            (taken(bend, hi) - taken(bend, lo)) * speed
        } else {
            0.0
        }
    };
    let mut breaks = vec![0.0, 1.0, 2.0, 3.0];
    let grid = 3000;
    for u in [0.0, width] {
        let g = |t: f64| {
            let (f, g, ..) = across(t);
            f + u * g
        };
        for i in 0..grid {
            let (a, b) = (
                3.0 * i as f64 / grid as f64,
                3.0 * (i + 1) as f64 / grid as f64,
            );
            if (g(a) < 0.0) != (g(b) < 0.0) {
                breaks.push(root(g, a, b));
            }
        }
    }
    breaks.sort_by(f64::total_cmp);
    let n = 2000;
    breaks
        .windows(2)
        .map(|w| {
            let h = (w[1] - w[0]) / n as f64;
            let inner: f64 = (1..n)
                .map(|i| slice(w[0] + h * i as f64) * if i % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            (slice(w[0]) + inner + slice(w[1])) * h / 3.0
        })
        .sum()
}

fn chamfer_takes(c: &NurbsCurve, cut: f64, d: f64) -> f64 {
    takes(c, cut, d, |k, u| {
        d * u - (1.0 + d * k) * u * u / 2.0 + k * u.powi(3) / 3.0
    })
}

/// With `v = r − u` and `s = √(r² − v²)`, `∫ s = (v·s + r²·asin(v/r))/2` and `∫ v·s = −s³/3`.
fn fillet_takes(c: &NurbsCurve, cut: f64, r: f64) -> f64 {
    takes(c, cut, r, |k, u| {
        let v = r - u;
        let s = (r * r - v * v).max(0.0).sqrt();
        let a = 1.0 - k * r;
        -(r * a * v + r * k * v * v / 2.0 - a * (v * s + r * r * (v / r).asin()) / 2.0
            + k * s.powi(3) / 3.0)
    })
}

/// The prism cut to keep x − y ≤ `cut`, and its curved top rim.
fn cut_prism(c: &NurbsCurve, cut: f64) -> (Brep, EdgeId) {
    let rim = NamedSegment::new(
        Segment::Nurbs {
            curve: c.clone(),
            reversed: false,
        },
        "rim",
    );
    let prism = extrude(&Profile::outline(vec![rim]), &Frame::WORLD, HEIGHT, "p").unwrap();
    let (body, _) = split(&prism, Vec3::new(cut, 0.0, 0.0), Vec3::new(-1.0, 1.0, 0.0)).unwrap();
    let edge = edge_at(&body, c.eval(1.5) + Vec3::Z * HEIGHT).unwrap().0;
    (body, edge)
}

fn took(body: &Brep, out: &Brep, want: f64) {
    let issues = check::check(out);
    assert!(issues.is_empty(), "{issues:?}");
    let got = volume(body) - volume(out);
    assert!((got - want).abs() <= 1e-7, "{got} vs {want}");
}

// The chamfer runs on past each end of the rim along the spline, out to the cut's plane. It ran
// on past the corner where the spline closes, onto the spline's other end, gave up there, and ran
// on straight along the rim's end tangents instead, leaving about 0.0012 too much.
#[test]
fn a_chamfer_runs_on_along_a_closed_spline_short_of_its_corner() {
    let c = spline();
    let (body, edge) = cut_prism(&c, 5.0);
    let out = chamfer_edges(&body, &[edge], 1.0, "c").unwrap();
    took(&body, &out, chamfer_takes(&c, 5.0, 1.0));
}

// The fillets ran on through the corner the same way and gave up; run on straight, they passed
// through themselves, and they were refused.
#[test]
fn a_fillet_runs_on_along_a_closed_spline_short_of_its_corner() {
    let c = spline();
    for (cut, r) in [(5.0, 1.0), (6.0, 1.0), (7.0, 1.0), (7.0, 0.5)] {
        let (body, edge) = cut_prism(&c, cut);
        let out = fillet_edges(&body, &[edge], r, "f").unwrap();
        took(&body, &out, fillet_takes(&c, cut, r));
    }
}
