//! Solids whose faces meet through a cone's apex: two spherical sectors of one ball, their cones
//! sharing the apex, meet along two rulings that run into it, where neither cone has a tangent
//! plane. The common part's measures are worked by hand.

use std::f64::consts::{PI, TAU};

use springrep::{
    boolean::{difference, intersection, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    profile::{NamedSegment, Profile},
    sweep::revolve,
    topo::Brep,
};

fn assert_solid(b: &Brep, volume: f64, area: f64, what: &str) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{what}: {issues:?}");
    let (v, a) = (measure::volume(b), measure::area(b));
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "{what}: volume {v} vs {volume}"
    );
    assert!(
        (a - area).abs() <= 1e-9 * area,
        "{what}: area {a} vs {area}"
    );
    let size = volume.cbrt();
    let m = mesh::tessellate(b, &MeshOptions::new(0.01 * size, 0.3)).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight(), "{what}");
    }
}

/// The part of the ball of radius `r` about the origin within `half` of `axis`: the cone's ruling
/// out from the apex, the arc of the sphere up to the axis and the axis back down, turned a whole
/// turn about the axis.
fn sector(r: f64, half: f64, axis: Vec3) -> Brep {
    let up = Frame::from_axis(Vec3::ZERO, axis).unwrap();
    sector_in(r, half, up)
}

fn sector_in(r: f64, half: f64, up: Frame) -> Brep {
    // The meridian plane holds the axis: its x runs out from it, its y along it.
    let plane = Frame::new(up.origin, -up.y, up.x).unwrap();
    let rim = Vec2::new(r * half.sin(), r * half.cos());
    let meridian = Profile::outline(vec![
        NamedSegment::line(Vec2::ZERO, rim, "cone"),
        NamedSegment::arc(Vec2::ZERO, r, PI / 2.0 - half, half, "cap"),
        NamedSegment::line(Vec2::new(0.0, r), Vec2::ZERO, "axis"),
    ]);
    revolve(&meridian, &plane, up.origin, up.z, TAU, "sector").unwrap()
}

#[test]
fn unequal_sectors_with_a_translated_apex_meet_on_two_rays() {
    let p = Vec3::new(3.370071432186675, -0.39325548947028466, 1.0218598007819368);
    let f = Frame::new(
        p,
        Vec3::new(-0.4749953471235765, 0.6992507112649413, -0.5342544927339652),
        Vec3::new(-0.4889955599031788, 0.2950156274957938, 0.8208831353659541),
    )
    .unwrap();
    let tilt = 1.3f64;
    let (s, c) = tilt.sin_cos();
    let g = Frame::new(p, f.z * c + f.x * s, f.x * c - f.z * s).unwrap();
    let (a, b) = (sector_in(5., 1., f), sector_in(5., 0.6, g));
    let (v, area) = common(5., 1., 0.6, tilt);
    let (va, aa) = whole(5., 1.);
    let (vb, ab) = whole(5., 0.6);
    assert_solid(&intersection(&a, &b).unwrap(), v, area, "intersection");
    assert_solid(
        &union(&a, &b).unwrap(),
        va + vb - v,
        aa + ab - area,
        "union",
    );
}

/// The volume and area of the sector of the ball of radius `r` within `half` of its axis: the cone
/// of directions over a cap of solid angle 2π·(1 − cos half), under its cap and the cone's side,
/// which unrolls to a sector of slant `r` over the rim's length 2π·r·sin half.
fn whole(r: f64, half: f64) -> (f64, f64) {
    let omega = TAU * (1.0 - half.cos());
    (
        r.powi(3) * omega / 3.0,
        r * r * omega + PI * r * r * half.sin(),
    )
}

/// The solid angle Ω of the common part of two sectors of one ball, within `h1` and `h2` of axes
/// `apart` from each other, their rims crossing (|h1 − h2| < apart < h1 + h2), and the angles ψ1
/// and ψ2 each rim runs inside the other sector, either way from the plane of the axes.
///
/// On the unit sphere of directions each sector is a cap, and the common part is a lens between
/// two arcs of their rims meeting at two corners. The spherical triangle of the two axes and a
/// corner has sides `h1`, `h2` and `apart`; by the spherical law of cosines its angle at the first
/// axis has cos ψ1 = (cos h2 − cos h1·cos apart) / (sin h1·sin apart), and its angle δ at the
/// corner cos δ = (cos apart − cos h1·cos h2) / (sin h1·sin h2). The first rim's arc runs 2ψ1
/// about its axis, a length 2ψ1·sin h1 of geodesic curvature cot h1; the lens turns by δ at each
/// corner, where the rims cross at the angle the sides to the axes make. By Gauss–Bonnet,
/// Ω = 2π − 2ψ1·cos h1 − 2ψ2·cos h2 − 2δ.
fn lens(h1: f64, h2: f64, apart: f64) -> (f64, f64, f64) {
    let (s1, c1) = h1.sin_cos();
    let (s2, c2) = h2.sin_cos();
    let (sa, ca) = apart.sin_cos();
    let psi1 = ((c2 - c1 * ca) / (s1 * sa)).acos();
    let psi2 = ((c1 - c2 * ca) / (s2 * sa)).acos();
    let delta = ((ca - c1 * c2) / (s1 * s2)).acos();
    (
        TAU - 2.0 * psi1 * c1 - 2.0 * psi2 * c2 - 2.0 * delta,
        psi1,
        psi2,
    )
}

/// The volume and area of the common part of the two sectors of [`lens`] in the ball of radius
/// `r`: the cone of directions over the lens, r³Ω/3, under r²Ω of the sphere and, of each cone's
/// side, the part of its unrolled sector over its arc, ψ·r²·sin h.
fn common(r: f64, h1: f64, h2: f64, apart: f64) -> (f64, f64) {
    let (omega, psi1, psi2) = lens(h1, h2, apart);
    let sides = psi1 * h1.sin() + psi2 * h2.sin();
    (r.powi(3) * omega / 3.0, r * r * (omega + sides))
}

#[test]
fn two_sectors_sharing_an_apex_keep_the_lens_between_them() {
    // Two sectors of a ball of radius 10, within 45° of their axes, the second's axis turned 60°
    // about y: their cones meet in the rulings along (1, ±√2, √3), through the apex. Here
    // cos ψ = 1/√3, δ = π/2, Ω = π − 2√2·ψ: the closed form r³Ω/3 and r²(π − √2·ψ).
    let psi = (1.0 / 3f64.sqrt()).acos();
    let omega = PI - 2.0 * 2f64.sqrt() * psi;
    for r in [10.0, 100.0] {
        let tilt = PI / 3.0;
        let a = sector(r, PI / 4.0, Vec3::Z);
        let b = sector(r, PI / 4.0, Vec3::new(tilt.sin(), 0.0, tilt.cos()));
        let both = intersection(&a, &b).unwrap();
        let (v, s) = (r.powi(3) * omega / 3.0, r * r * (PI - 2f64.sqrt() * psi));
        let (gv, gs) = common(r, PI / 4.0, PI / 4.0, tilt);
        assert!((gv - v).abs() <= 1e-12 * v && (gs - s).abs() <= 1e-12 * s);
        assert_solid(&both, v, s, &format!("radius {r}"));
    }
}

#[test]
fn sectors_sharing_an_apex_at_several_angles_meet_cut_and_join() {
    // Sectors of a ball of radius 7 within `h1` and `h2` of axes `apart` from each other, the pair
    // turned to lie any way. Their common part is as [`common`] gives it. The first less the
    // second keeps its sector less the common part's volume, and of its area its cap less the
    // lens, its cone's side outside the second and the second's inside it: its own area less r²Ω,
    // less ψ1·r²·sin h1 and plus ψ2·r²·sin h2. The two joined keep the two sectors' volumes and
    // areas less the common part's.
    let r = 7.0;
    let frames = [
        Frame::WORLD,
        Frame::new(Vec3::ZERO, Vec3::new(0.3, -0.5, 1.0), Vec3::X).unwrap(),
        Frame::new(Vec3::ZERO, Vec3::new(-0.8, 0.1, 0.6), Vec3::Y).unwrap(),
    ];
    let pairs = [
        (PI / 6.0, PI / 6.0),
        (PI / 4.0, PI / 4.0),
        (0.3 * PI, 0.3 * PI),
        (PI / 6.0, 0.35 * PI),
        (0.4 * PI, PI / 8.0),
    ];
    for (i, (h1, h2)) in pairs.into_iter().enumerate() {
        let (least, most) = ((h1 - h2).abs(), h1 + h2);
        for (j, part) in [0.1, 0.5, 0.85].into_iter().enumerate() {
            let apart = least + (most - least) * part;
            let f = frames[(i + j) % frames.len()];
            let a = sector(r, h1, f.z);
            let b = sector(r, h2, f.z * apart.cos() + f.x * apart.sin());
            let what = format!("halves {h1}, {h2} apart {apart}");
            let (v, s) = common(r, h1, h2, apart);
            let (omega, psi1, psi2) = lens(h1, h2, apart);
            let (v1, s1) = whole(r, h1);
            let (v2, s2) = whole(r, h2);
            let both = intersection(&a, &b).unwrap();
            assert_solid(&both, v, s, &format!("{what}, common"));
            let cut = difference(&a, &b).unwrap();
            let cut_s = s1 - r * r * (omega + psi1 * h1.sin() - psi2 * h2.sin());
            assert_solid(&cut, v1 - v, cut_s, &format!("{what}, cut"));
            let joined = union(&a, &b).unwrap();
            assert_solid(
                &joined,
                v1 + v2 - v,
                s1 + s2 - s,
                &format!("{what}, joined"),
            );
        }
    }
}
