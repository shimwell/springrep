use super::SheetMap;
use crate::{
    math::{Frame, Point3, Vec2, Vec3},
    primitive::block,
    sweep::solid::motion::Motion,
    topo::Brep,
};

/// The tumbling cube's motion, `trimmed_tumbling_cube`'s, turned `±deg` about x.
fn tumble(deg: f64) -> Motion {
    let (from, to) = (-deg.to_radians(), deg.to_radians());
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Vec3::new(2.0, 0.0, 0.0),
            axis: Vec3::Z,
            from: 0.25 * from,
            to: 0.25 * to,
        }),
        Box::new(Motion::Turn {
            origin: Vec3::new(0.0, 0.5, 0.5),
            axis: Vec3::X,
            from: -from,
            to: -to,
        }),
    )
}

fn cube() -> Brep {
    block(
        &Frame::WORLD.translated(Vec3::new(2.4, -0.6, 1.4)),
        Vec3::new(1.2, 1.2, 1.2),
        "cube",
    )
    .unwrap()
}

// Each grazing sheet's point is the body point carried to its instant, the body point's normal
// square to its velocity there; each edge's and each end's point is the body point carried.
#[test]
fn an_exact_sheet_carries_its_body_point_where_the_face_grazes() {
    let (body, motion) = (cube(), tumble(75.0));
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion)
        .unwrap()
        .expect("the sheets are read");
    let mut kinds = [0; 3];
    for s in &sheets {
        kinds[match s.map {
            SheetMap::Graze { .. } => 0,
            SheetMap::Cap { .. } => 1,
            SheetMap::Edge { .. } => 2,
        }] += 1;
    }
    assert_eq!(kinds, [6, 12, 12]);
    for s in &sheets {
        for (i, j) in [(1, 1), (1, 3), (3, 2)] {
            let q = Vec2::new(
                s.lo.x + (s.hi.x - s.lo.x) * i as f64 / 4.0,
                s.lo.y + (s.hi.y - s.lo.y) * j as f64 / 4.0,
            );
            let (tau, b) = s.generator(q).unwrap();
            let p = s.point(q).unwrap();
            assert!(p.dist(motion.rate(tau).0.point(b)) <= 1e-12);
            if let SheetMap::Graze { surface, out, .. } = &s.map {
                let uv = s.face_uv(q).unwrap();
                let n = surface.normal(uv.x, uv.y) * *out;
                let w = motion.body_twist(tau).at(b);
                assert!(n.dot(w).abs() <= 1e-12 * w.norm().max(1.0), "{}", n.dot(w));
            }
        }
    }
}

// The bounds on the placement undone hold the derivatives the jets carry, at instants all along
// the tumble, for points about the cube.
#[test]
fn the_back_bounds_hold_the_derivatives_of_the_placement_undone() {
    use crate::numeric::jet::{Jet, Jet3};
    let motion = tumble(75.0);
    let b = motion.back_bounds().unwrap();
    for i in 0..=64 {
        let tau = i as f64 / 64.0;
        let pose = motion.pose_jet(Jet::var(0, tau)).unwrap();
        let tw = motion.body_twist_jet(Jet::var(0, tau)).unwrap();
        let (w, v) = (tw.0.d1(0), tw.1.d1(0));
        assert!(
            tw.0.value().norm() <= b.omega[0] && w.norm() <= b.omega[1],
            "{tau}"
        );
        assert!(tw.1.value().norm() <= b.v[0] && v.norm() <= b.v[1]);
        for p in [
            Point3::new(2.4, -0.6, 1.4),
            Point3::new(3.6, 0.6, 2.6),
            Point3::new(-1.0, 2.0, 0.5),
        ] {
            let y = pose.back_vector(Jet3::constant(p) - pose.t);
            for k in 1..=3u8 {
                let d = Vec3::new(y.x.d([k, 0, 0]), y.y.d([k, 0, 0]), y.z.d([k, 0, 0]));
                assert!(d.norm() <= b.of(k as usize, p.norm()), "{k} at {tau}");
                // And so do those along the point's own path, about instants beside it.
                for (m, h) in [(tau, 0.0), (tau - 0.03, 0.03), (tau + 0.2, 0.2), (0.5, 0.5)] {
                    let own = motion.back_path(p, m, h).unwrap()[k as usize - 1];
                    assert!(d.norm() <= own * (1.0 + 1e-12), "{k} at {tau} about {m}");
                }
            }
        }
    }
}
