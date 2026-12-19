//! A 20 mm slab 10 high with a wall standing on it from y = 12, and past x = 12 a step in front of
//! the wall's foot: a shelf on the floor, or the wall jogged forward. The floor's edge along the
//! wall, from x = 0 to 12, blended 1 mm, ends on the step's end plane x = 12, which is lower or
//! narrower than the blend: the part of the blend clear of the step is left open there. The blend
//! adds its section the whole 12 mm: a chamfer 12 × 1 × 1 / 2 = 6 mm³, a fillet 12 × (1 − π/4).
//! Where the step comes back over the strip behind its end face, or that face leans, the blend is
//! refused.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, fillet_edges},
    boolean::union,
    check,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::block,
    profile::Profile,
    rays::Rays,
    sweep::extrude,
    topo::Brep,
};

/// The box from `(x, y, z)` with sides `size`.
fn boxed((x, y, z): (f64, f64, f64), size: (f64, f64, f64), name: &str) -> Brep {
    let frame = Frame::WORLD.translated(Vec3::new(x, y, z));
    block(&frame, Vec3::new(size.0, size.1, size.2), name).unwrap()
}

/// The prism under the wall's front, from y = 12 to 0, on the outline `xz` in x and z.
fn under_the_wall(xz: &[(f64, f64)], name: &str) -> Brep {
    let points: Vec<Vec2> = xz.iter().map(|&(x, z)| Vec2::new(x, z)).collect();
    let names: Vec<String> = (0..points.len()).map(|i| format!("s{i}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let frame = Frame::new(Vec3::new(0.0, 12.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    extrude(&Profile::polygon(&points, &names), &frame, 12.0, name).unwrap()
}

/// The slab and the wall, `wall_len` long from x = 0, with `step` on them.
fn stepped(wall_len: f64, step: Brep) -> Brep {
    let slab = boxed((0.0, 0.0, 0.0), (20.0, 20.0, 10.0), "base");
    let wall = boxed((0.0, 12.0, 10.0), (wall_len, 8.0, 10.0), "wall");
    union(&union(&slab, &wall).unwrap(), &step).unwrap()
}

#[test]
fn a_floor_blend_ending_at_a_shelf_or_a_jog_fills_its_whole_edge() {
    let scenes = [
        (
            "a 0.5 mm shelf",
            stepped(20.0, boxed((12.0, 0.0, 10.0), (8.0, 12.0, 0.5), "shelf")),
        ),
        (
            "a shelf short of the slab's end",
            stepped(20.0, boxed((12.0, 0.0, 10.0), (5.0, 12.0, 0.5), "shelf")),
        ),
        (
            "the wall jogged forward 0.5 mm",
            stepped(12.0, boxed((12.0, 11.5, 10.0), (8.0, 8.5, 10.0), "jog")),
        ),
        (
            "a 0.5 mm shelf before a 5 mm one",
            stepped(
                20.0,
                union(
                    &boxed((12.0, 0.0, 10.0), (1.0, 12.0, 0.5), "low"),
                    &boxed((13.0, 0.0, 10.0), (7.0, 12.0, 5.0), "high"),
                )
                .unwrap(),
            ),
        ),
    ];
    for (name, body) in scenes {
        let edge = measure::edge_at(&body, Point3::new(6.0, 12.0, 10.0))
            .unwrap()
            .0;
        for (kind, out, added, inside) in [
            (
                "chamfer",
                chamfer_edges(&body, &[edge], 1.0, "c"),
                6.0,
                Point3::new(11.5, 11.9, 10.75),
            ),
            (
                "fillet",
                fillet_edges(&body, &[edge], 1.0, "f"),
                12.0 * (1.0 - PI / 4.0),
                Point3::new(11.5, 11.98, 10.6),
            ),
        ] {
            let out = out.unwrap_or_else(|e| panic!("{name}, {kind}: {e}"));
            assert!(check::check(&out).is_empty(), "{name}, {kind}");
            let got = measure::volume(&out) - measure::volume(&body);
            assert!(
                (got - added).abs() < 1e-9,
                "{name}, {kind}: added {got}, want {added}"
            );
            assert_eq!(
                Rays::new(&out).unwrap().holds(inside),
                Some(true),
                "{name}, {kind}"
            );
        }
    }
}

#[test]
fn a_floor_blend_is_refused_where_its_step_comes_back_over_it_or_leans() {
    // Behind a 0.5 mm shelf an overhang comes back over the wall's strip, its underside below
    // z = 11 from x = 5.8 to 12: the blend does not fit on the wall.
    let overhang = stepped(
        20.0,
        under_the_wall(
            &[
                (12.0, 10.0),
                (20.0, 10.0),
                (20.0, 12.0),
                (1.0, 12.0),
                (1.0, 11.2),
                (13.0, 10.7),
                (13.0, 10.5),
                (12.0, 10.5),
            ],
            "overhang",
        ),
    );
    // A shelf whose end face slopes back from x = 12 to 12.5, beside a wall that ends at x = 12.7:
    // the blend, ended by that slope, would run on past the wall's end into the open.
    let ramp = stepped(
        12.7,
        under_the_wall(
            &[(12.0, 10.0), (20.0, 10.0), (20.0, 10.5), (12.5, 10.5)],
            "ramp",
        ),
    );
    // The same shelf beside a wall that ends at x = 12.5 up to z = 10.8 and steps back to 12.2
    // above: the wall's end edge below the step lies inside the strip, but the blend would still
    // run on past the wall above it.
    let stepped_back = union(
        &union(
            &boxed((0.0, 0.0, 0.0), (20.0, 20.0, 10.0), "base"),
            &union(
                &boxed((0.0, 12.0, 10.0), (12.5, 8.0, 0.8), "foot"),
                &boxed((0.0, 12.0, 10.8), (12.2, 8.0, 9.2), "wall"),
            )
            .unwrap(),
        )
        .unwrap(),
        &under_the_wall(
            &[(12.0, 10.0), (20.0, 10.0), (20.0, 10.5), (12.5, 10.5)],
            "ramp",
        ),
    )
    .unwrap();
    let edge = |b: &Brep| measure::edge_at(b, Point3::new(6.0, 12.0, 10.0)).unwrap().0;
    for blend in [chamfer_edges, fillet_edges] {
        let out = blend(&stepped_back, &[edge(&stepped_back)], 1.0, "b");
        assert!(
            matches!(out, Err(Error::Unsupported(_))),
            "stepped back: {:?}",
            out.map(|o| measure::volume(&o) - measure::volume(&stepped_back))
        );
        let out = blend(&overhang, &[edge(&overhang)], 1.0, "b");
        assert!(
            matches!(out, Err(Error::InvalidInput(_))),
            "overhang: {:?}",
            out.map(|o| measure::volume(&o) - measure::volume(&overhang))
        );
        let out = blend(&ramp, &[edge(&ramp)], 1.0, "b");
        assert!(
            matches!(out, Err(Error::Unsupported(_))),
            "ramp: {:?}",
            out.map(|o| measure::volume(&o) - measure::volume(&ramp))
        );
    }
}
