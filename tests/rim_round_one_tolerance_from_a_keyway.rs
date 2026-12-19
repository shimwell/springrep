//! Blends of the top rim of a shaft with one keyway, sized so that their contact on the top face
//! passes the keyway's inner corners exactly one linear tolerance away (issue #696).
//!
//! The shaft has radius 3, and the keyway's walls y = ±0.5 meet its floor x = −1 at corners
//! `√(1 + 0.25)` from the axis. At `u` in from the rim the radius is `q = 3 − u`, and the keyway
//! takes the angle `2·asin(0.5/q)` from the turn. A round of radius `r` cuts `r − √(2ru − u²)` deep
//! there, and a chamfer `d` wide cuts `d − u`. So the volume a blend takes is the integral of
//! `q·(2π − 2·asin(0.5/q))` times its depth from `u = 0` to its width, taken by Simpson's rule; for
//! the round in the angle `φ` with `u = r(1 − cos φ)`, where the depth's square root eases.

use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    blend::{chamfer_edges, fillet_edges},
    boolean::difference,
    check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    tol,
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

/// The turn that holds material at `u` in from the rim, times its radius.
fn ring(u: f64) -> f64 {
    let q = 3.0 - u;
    q * (2.0 * PI - 2.0 * (0.5 / q).asin())
}

/// The shaft and its rim's arc through the seam.
fn shaft() -> (Brep, springrep::topo::EdgeId) {
    let shaft = cylinder(&Frame::WORLD, 3.0, 30.0, "c").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(-10.0, -0.5, 14.0));
    let key = block(&at, Vec3::new(9.0, 1.0, 17.0), "g").unwrap();
    let body = difference(&shaft, &key).unwrap();
    let rim = edge_at(&body, Vec3::new(3.0, 0.0, 30.0)).unwrap().0;
    (body, rim)
}

// The corners lie on the contact's circle to the tolerance, read with a few ulps to spare, however
// the shaft is turned about x. Turned 0.4, 0.7 or 2 rad, the cut along the round's contact did not
// take the corner as on it and left the contact's crossing of the wall just short of it as a vertex
// of its own, and the round was refused: the check found it meeting the keyway's floor at the
// corner. Turned 2.8 rad, the walk past the end did not take the contact as ending on the corner
// either, and the round and the chamfer were returned with that same fault.
#[test]
fn blends_one_tolerance_short_of_the_keyway_corners_build_turned() {
    let (body, rim) = shaft();
    let r = 3.0 - 1.0_f64.hypot(0.5) - tol::LINEAR;
    let round = simpson(
        |phi| ring(r * (1.0 - phi.cos())) * r * (1.0 - phi.sin()) * r * phi.sin(),
        0.0,
        FRAC_PI_2,
    );
    let bevel = simpson(|u| ring(u) * (r - u), 0.0, r);
    for angle in [0.0_f64, 0.4, 0.7, 2.0, 2.8] {
        let mut part = body.clone();
        let (s, c) = angle.sin_cos();
        part.transform_similar([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], Vec3::ZERO)
            .unwrap();
        let made = [
            (fillet_edges(&part, &[rim], r, "f").unwrap(), round),
            (chamfer_edges(&part, &[rim], r, "f").unwrap(), bevel),
        ];
        for (out, want) in made {
            let issues = check::check(&out);
            assert!(issues.is_empty(), "{angle}: {issues:?}");
            let got = volume(&part) - volume(&out);
            assert!((got - want).abs() <= 1e-6, "{angle}: {got} vs {want}");
        }
    }
}
