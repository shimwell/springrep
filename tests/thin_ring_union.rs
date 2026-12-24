//! A nearly horizontal push sweeps the shaft's shoulder into a thin
//! ring. Its inner seam runs close to the rim of the neck.

use springrep::{
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    profile::Profile,
    sweep::{Motion, revolve, solid},
};
use std::f64::consts::{PI, TAU};

#[test]
fn a_stepped_shaft_is_pushed_a_millionth_off_square() {
    let (r, far, lean) = (0.6_f64, 5., 1e-6);
    let outline = [(0., 0.), (1., 0.), (1., 1.), (r, 1.), (r, 2.), (0., 2.)];
    let corners = outline.map(|(x, z)| Vec2::new(x, z));
    let profile = Profile::polygon(&corners, &["a", "b", "c", "d", "e", "f"]);
    let push = Motion::Slide(Vec3::new(1., 0., lean) * far);

    // At height 1 + lean·s the shoulder disc is centred at x = s.
    // At y = r sin θ the neck protrudes on the left by max(0, s − g),
    // where g is the difference of the two half chords. Integrate
    // first in s from 0 to far, then in θ with dy = r cos θ dθ.
    let n = 20_000;
    let beyond: f64 = (0..n)
        .map(|k| {
            let t = PI * ((k as f64 + 0.5) / n as f64 - 0.5);
            let g = (1. - (r * t.sin()).powi(2)).sqrt() - r * t.cos();
            (far - g).powi(2) * 0.5 * r * t.cos() * PI / n as f64
        })
        .sum();
    // Each cylindrical step sweeps its own volume plus the push
    // through its projected silhouette. In the shared layer the
    // shoulder disc and the neck beyond it are counted only once.
    let path = |radius: f64| PI * radius * radius + 2. * radius * far;
    let expected = path(1.) + path(r) + lean * (PI * far + beyond - r * far * far);
    for angle in [1e-3_f64, 1e-2] {
        let (sin, cos) = angle.sin_cos();
        let half = Frame::new(
            Vec3::ZERO,
            Vec3::new(cos, sin, 0.),
            Vec3::new(-sin, cos, 0.),
        )
        .unwrap();
        let shaft = revolve(&profile, &half, Vec3::ZERO, Vec3::Z, TAU, "shaft").unwrap();
        let swept = solid(&shaft, &push, "swept").unwrap();
        assert_eq!(check::check(&swept), []);
        assert!(check::self_crossings(&swept).is_empty());
        let got = measure::volume(&swept);
        assert!(
            (got - expected).abs() < 1e-10,
            "{angle}: {got} for {expected}"
        );
    }
}
