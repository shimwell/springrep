//! An end moving across a bore splits into two faces on either side of the notch.
use springrep::{
    boolean::{difference, union},
    check, edit,
    math::{Frame, Transform, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick::faces_named,
    primitive::{block, cylinder},
    step,
    topo::Brep,
};

fn drilled() -> Brep {
    let stock = block(&Frame::WORLD, Vec3::new(40., 30., 10.), "stock").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(30., 15., -1.));
    let drill = cylinder(&at, 5., 12., "bore").unwrap();
    difference(&stock, &drill).unwrap()
}

fn shorten(body: &Brep, distance: f64) -> springrep::Result<Brep> {
    let end = faces_named(body, "stock.u_max");
    assert_eq!(end.len(), 1);
    edit::offset_faces(body, &[(*end.first().unwrap(), -distance)].into())
}

#[test]
fn the_end_splits_on_either_side_of_the_bore_axis() {
    let stock = drilled();
    for x in [28., 32.] {
        let end = *faces_named(&stock, "stock.u_max").first().unwrap();
        let shift = Transform::translation(Vec3::X * (x - 40.));
        for body in [
            shorten(&stock, 40. - x).unwrap(),
            edit::move_faces_by(&stock, &[end], &shift).unwrap(),
        ] {
            // The notch removes a circular segment of angle 2 alpha and half-chord h.
            let d = 30. - x;
            let alpha = (d / 5.).acos();
            let h = (25. - d * d).sqrt();
            let base = 30. * x - (25. * alpha - d * h);
            let perimeter = 2. * (30. + x) - 2. * h + 10. * alpha;
            let ends = faces_named(&body, "stock.u_max");
            assert_eq!(ends.len(), 2);
            for f in ends {
                assert!((measure::face_area(&body, f) - 10. * (15. - h)).abs() < 1e-7);
            }
            for name in ["stock.start", "stock.end"] {
                let faces = faces_named(&body, name);
                assert_eq!(faces.len(), 1);
                assert_eq!(body.face(*faces.first().unwrap()).loops.len(), 1);
            }
            let text = step::write(&body, "notch").unwrap();
            let back = step::read_part(text.as_bytes(), "back").unwrap();
            for b in [&body, &back] {
                assert!(check::check(b).is_empty());
                assert_eq!(b.solid_ids().count(), 1);
                let (a, v) = measure::area_and_volume(b);
                assert!((v - 10. * base).abs() < 1e-6);
                assert!((a - (2. * base + 10. * perimeter)).abs() < 1e-6);
                let mesh = mesh::tessellate(b, &MeshOptions::new(0.01, 0.2)).unwrap();
                assert!(mesh::report(b, &mesh, b.solid_ids().next().unwrap()).watertight());
            }
        }
    }
}

#[test]
fn stopping_before_the_bore_keeps_the_hole() {
    let body = shorten(&drilled(), 3.).unwrap();
    assert_eq!(faces_named(&body, "stock.u_max").len(), 1);
    let top = faces_named(&body, "stock.end");
    assert_eq!(body.face(*top.first().unwrap()).loops.len(), 2);
    let volume = 10. * (37. * 30. - 25. * std::f64::consts::PI);
    assert!((measure::volume(&body) - volume).abs() < 1e-6);
}

#[test]
fn a_boss_foot_is_not_a_hole_and_the_far_end_is_still_a_limit() {
    let stock = block(&Frame::WORLD, Vec3::new(40., 30., 10.), "stock").unwrap();
    let at = Frame::WORLD.translated(Vec3::new(30., 15., 10.));
    let boss = cylinder(&at, 5., 6., "boss").unwrap();
    let raised = union(&stock, &boss).unwrap();
    assert!(matches!(
        shorten(&raised, 12.),
        Err(springrep::Error::InvalidInput(_))
    ));
    assert!(matches!(
        shorten(&drilled(), 41.),
        Err(springrep::Error::InvalidInput(_))
    ));
}
