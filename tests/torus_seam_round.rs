use springrep::{
    blend::fillet,
    boolean::union,
    check,
    math::{Frame, Vec3},
    measure,
    primitive::{cylinder, torus},
};

#[test]
fn the_lower_contact_crosses_the_equator_of_a_pierced_ring() {
    let (major, minor, high, rod, r) = (16., 6., 0.6, 2.3, 0.5);
    let ring = torus(&Frame::WORLD, major, minor, "ring").unwrap();
    let theta = 1_f64.atan2(3.);
    let axis = Vec3::new(theta.cos(), 0., theta.sin());
    let start = Vec3::new(major, 0., high);
    let bar = cylinder(&Frame::new(start, axis, Vec3::Y).unwrap(), rod, 14., "bar").unwrap();
    let body = union(&ring, &bar).unwrap();
    // In the symmetry plane, the sizing circle's centre is on the
    // enlarged tube circle and the rod's lower parallel at rod+r.
    let angle = |d: f64| theta + ((high * theta.cos() - rod - d) / (minor + d)).asin();
    assert!(angle(0.) > 0. && angle(r) < 0.);
    let out = fillet(&body, &[("ring.tube", "bar.side")], r, "f").unwrap();
    assert!(check::check(&out).is_empty());
    let radial = Vec3::new(angle(r).cos(), 0., angle(r).sin());
    let foot = Vec3::X * major + radial * minor;
    let other = foot + radial * r + Vec3::new(-theta.sin(), 0., theta.cos()) * r;
    for p in [foot, other] {
        assert!(measure::edge_at(&out, p).unwrap().1 < 1e-7);
    }
}
