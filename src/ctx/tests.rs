//! What holds across the modules of [`crate::ctx`]: every public function of the crate has a twin
//! there, every twin has its function, and a twin marks its context done when it returns, and only
//! then.

use std::fmt::Debug;

use super::{Ctx, Progress, Stage, boolean, edit, mesh, step, sweep};
use crate::{
    Error, Result,
    boolean::Glue,
    math::{Frame, Transform, Vec2, Vec3},
    primitive,
    profile::Profile,
    sheet::Corners,
    sweep::Motion,
    sweep::extrude,
    topo::{Brep, FaceId},
};

/// Whether `ctx` reads done: the outermost operation under it has returned.
fn done(ctx: &Ctx) -> bool {
    ctx.progress()
        == Progress {
            stage: Stage::Done,
            done: 1,
            total: Some(1),
        }
}

/// Two overlapping cylinders, written as one file.
fn two_cylinders() -> String {
    let at = |x: f64| Frame::new(Vec3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mut both = primitive::cylinder(&at(0.0), 2.0, 5.0, "c").unwrap();
    both.append(&primitive::cylinder(&at(1.0), 2.0, 5.0, "c").unwrap());
    crate::step::write(&both, "two").unwrap()
}

#[test]
fn a_function_marks_its_context_done_when_it_returns_and_not_when_it_fails() {
    let text = two_cylinders();
    let ctx = Ctx::new();
    step::read(&ctx, text.as_bytes(), "r").unwrap();
    assert!(done(&ctx));
    let ctx = Ctx::new();
    assert!(step::read(&ctx, b"not a STEP file", "r").is_err());
    assert_eq!(ctx.progress().stage, Stage::Reading);
    ctx.cancel();
    assert!(matches!(
        step::read(&ctx, text.as_bytes(), "r"),
        Err(Error::Canceled)
    ));
    assert_eq!(ctx.progress().stage, Stage::Reading);
}

#[test]
fn a_read_of_a_part_is_done_once_at_the_end() {
    // Reading as one part reads the file, then unites its solids: the read inside does not mark
    // the context done.
    let text = two_cylinders();
    let ctx = Ctx::new();
    let part = step::read_part(&ctx, text.as_bytes(), "p").unwrap();
    assert_eq!(part.solid_ids().count(), 1);
    assert!(done(&ctx));
    ctx.cancel();
    assert!(matches!(
        step::read_part(&ctx, text.as_bytes(), "p"),
        Err(Error::Canceled)
    ));
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// A plate and a bore through it.
fn plate_and_bore() -> (Brep, Brep) {
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 40.0),
        &at(0.0, 0.0, 0.0),
        8.0,
        "plate",
    )
    .unwrap();
    let bore = extrude(
        &Profile::circle(Vec2::ZERO, 12.0),
        &at(0.0, 0.0, -1.0),
        10.0,
        "bore",
    )
    .unwrap();
    (plate, bore)
}

/// Cylinders in a row, each overlapping every other: their union takes one boolean for each after
/// the first.
fn chain() -> Vec<Brep> {
    (0..4)
        .map(|k| primitive::cylinder(&at(f64::from(k), 0.0, 0.0), 2.0, 5.0, "c").unwrap())
        .collect()
}

/// Runs `run` under contexts canceled at each of its polls, or a spread of them where they are
/// many, and holds each result to be [`Error::Canceled`] or the result with no context.
fn canceled_anywhere<T: PartialEq + Debug>(name: &str, run: impl Fn(&Ctx) -> Result<T>) {
    let plain = run(&Ctx::NONE).unwrap();
    let counting = Ctx::canceling_at(u64::MAX);
    assert_eq!(run(&counting).unwrap(), plain, "{name}");
    let polls = counting.polls();
    assert!(polls >= 2, "{name}: {polls} polls");
    let stride = (polls / 120).max(1) as usize;
    let mut ns: Vec<u64> = (1..=polls).step_by(stride).collect();
    ns.extend([polls, polls + 1]);
    for n in ns {
        match run(&Ctx::canceling_at(n)) {
            Err(Error::Canceled) => assert!(n <= polls, "{name}: canceled at {n} of {polls}"),
            Ok(out) => assert_eq!(out, plain, "{name}, poll {n}"),
            Err(e) => panic!("{name}, poll {n}: {e}"),
        }
    }
    assert!(
        matches!(run(&Ctx::canceling_at(1)), Err(Error::Canceled)),
        "{name}"
    );
}

#[test]
fn a_boolean_canceled_at_any_poll_is_canceled_or_the_plain_boolean() {
    let (plate, bore) = plate_and_bore();
    canceled_anywhere("difference", |ctx| boolean::difference(ctx, &plate, &bore));
    let ball = primitive::sphere(&at(30.0, 20.0, 4.0), 9.0, "ball").unwrap();
    canceled_anywhere("intersection", |ctx| {
        boolean::intersection(ctx, &plate, &ball)
    });
    canceled_anywhere("union", |ctx| boolean::union(ctx, &plate, &ball));
    let post = primitive::cylinder(&at(0.0, 0.0, 8.0), 3.0, 5.0, "post").unwrap();
    // The post is seated on part of the plate's top, and the stand is under the whole plate.
    let mut stand = plate.clone();
    stand.transform(&Transform::translation(Vec3::Z * -8.0));
    for glue in [Glue::Off, Glue::Partial, Glue::Full] {
        canceled_anywhere(&format!("imprint {glue:?}"), |ctx| {
            boolean::imprint(ctx, &[&plate, &post, &stand], glue)
        });
    }
    let parts = chain();
    let parts: Vec<&Brep> = parts.iter().collect();
    canceled_anywhere("union_all", |ctx| boolean::union_all(ctx, &parts));
    let holes: Vec<Brep> = [-20.0, -16.0, 0.0, 20.0]
        .into_iter()
        .map(|x| primitive::cylinder(&at(x, 0.0, -1.0), 3.0, 10.0, "hole").unwrap())
        .collect();
    let holes: Vec<&Brep> = holes.iter().collect();
    canceled_anywhere("difference_all", |ctx| {
        boolean::difference_all(ctx, &plate, &holes)
    });
}

#[test]
fn a_quick_function_returns_what_its_namesake_does() {
    let (plate, bore) = plate_and_bore();
    let ctx = Ctx::new();
    let p = crate::math::Point3::new(30.0, 20.0, 4.0);
    assert_eq!(
        super::measure::volume(&ctx, &plate),
        Ok(crate::measure::volume(&plate))
    );
    assert_eq!(
        super::measure::bbox(&ctx, &bore),
        Ok(crate::measure::bbox(&bore))
    );
    assert_eq!(
        super::measure::face_at(&ctx, &plate, p),
        Ok(crate::measure::face_at(&plate, p))
    );
    assert_eq!(
        super::check::check(&ctx, &plate),
        Ok(crate::check::check(&plate))
    );
    assert_eq!(
        super::boolean::solids_of(&ctx, &plate, &[]),
        Ok(crate::boolean::solids_of(&plate, &[]))
    );
}

#[test]
fn a_boolean_reports_its_stages_and_ends_with_every_face_counted() {
    let (plate, bore) = plate_and_bore();
    let ctx = Ctx::new();
    let facts = crate::topo::Facts::default();
    crate::boolean::boolean_in(&ctx, &plate, &bore, crate::boolean::Op::Difference, &facts)
        .unwrap();
    let p = ctx.progress();
    assert_eq!(p.stage, Stage::Sewing);
    assert_eq!(p.total, Some(p.done));
    assert_eq!(p.done as usize, plate.face_count() + bore.face_count());
}

#[test]
fn a_union_of_several_booleans_counts_them_and_one_of_one_reports_its_own_stages() {
    let parts = chain();
    let refs: Vec<&Brep> = parts.iter().collect();
    let ctx = Ctx::new();
    crate::boolean::twins::union_all_in(&ctx, &refs).unwrap();
    let p = ctx.progress();
    assert_eq!(p.stage, Stage::Combining);
    assert_eq!(p.total, Some(p.done));
    assert_eq!(p.done, 3, "{p:?}");
    let ctx = Ctx::new();
    crate::boolean::twins::union_all_in(&ctx, &refs[..2]).unwrap();
    assert_eq!(ctx.progress().stage, Stage::Sewing);
    let ctx = Ctx::new();
    boolean::union_all(&ctx, &refs).unwrap();
    assert!(done(&ctx));
}

#[test]
fn a_mesh_canceled_at_any_poll_is_canceled_or_the_plain_mesh() {
    let opt = crate::mesh::MeshOptions::within(0.05);
    let torus = primitive::torus(&at(0.0, 0.0, 0.0), 5.0, 1.5, "torus").unwrap();
    canceled_anywhere("torus", |ctx| mesh::tessellate(ctx, &torus, &opt));
    let (plate, bore) = plate_and_bore();
    let drilled = crate::boolean::difference(&plate, &bore).unwrap();
    canceled_anywhere("drilled", |ctx| mesh::tessellate(ctx, &drilled, &opt));
}

#[test]
fn a_mesh_reports_each_face() {
    let (plate, bore) = plate_and_bore();
    let drilled = crate::boolean::difference(&plate, &bore).unwrap();
    let ctx = Ctx::new();
    let opt = crate::mesh::MeshOptions::within(0.1);
    crate::mesh::tessellate_on(&ctx, 4, &drilled, &opt).unwrap();
    let p = ctx.progress();
    let faces = drilled.face_count() as u32;
    assert_eq!(
        (p.stage, p.done, p.total),
        (Stage::Meshing, faces, Some(faces))
    );
}

/// The module a source file's public functions are reached by, `None` for one outside the tree the
/// twins mirror. Every module flattens its submodules' functions into itself, but for
/// `mesh::display`.
fn module_of(rel: &str) -> Option<String> {
    let top = rel.split('/').next()?.trim_end_matches(".rs");
    if ["ctx", "lib", "error", "threads", "numeric"].contains(&top) || rel.contains("tests") {
        return None;
    }
    Some(if rel.starts_with("mesh/display") {
        "mesh::display".to_string()
    } else {
        top.to_string()
    })
}

/// The name of a `pub fn` declared at the start of `line`, after `indent` spaces, and whether its
/// first parameter is `ctx: &Ctx`, on that line or, where the parameters go one to a line, `next`.
fn declared(line: &str, next: &str, indent: usize) -> Option<(String, bool)> {
    let rest = line
        .strip_prefix(&" ".repeat(indent))?
        .strip_prefix("pub fn ")?;
    let (name, after) = rest.split_once('(')?;
    let first = if after.is_empty() {
        next.trim_start()
    } else {
        after
    };
    Some((name.to_string(), first.starts_with("ctx: &Ctx")))
}

#[test]
// It reads the crate's sources, which a WebAssembly host gives the test no files to reach; the
// sources are the same on every target, so the other targets' runs check them.
#[cfg_attr(target_os = "wasi", ignore = "reads the sources from disk")]
fn every_public_function_has_a_twin() {
    use std::collections::BTreeSet;
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    let mut dirs = vec![src.clone()];
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|e| e == "rs") {
                let rel = path
                    .strip_prefix(&src)
                    .unwrap()
                    .to_string_lossy()
                    .replace('\\', "/");
                files.push((rel, std::fs::read_to_string(&path).unwrap()));
            }
        }
    }
    let (mut plain, mut twins) = (BTreeSet::new(), BTreeSet::new());
    for (rel, text) in &files {
        // Only a `pub fn` at the start of a line is counted: one inside a module of tests, at the
        // end of a file or anywhere, is indented.
        let lines: Vec<&str> = text.lines().collect();
        for (k, line) in lines.iter().enumerate() {
            let next = lines.get(k + 1).copied().unwrap_or("");
            if let Some(m) = module_of(rel) {
                match declared(line, next, 0) {
                    Some((name, false)) => {
                        plain.insert((m.clone(), name));
                    }
                    Some((name, true)) => {
                        twins.insert((m.clone(), name));
                    }
                    None => {}
                }
                // Twins declared in a module inside the module they mirror, as `mesh::twins`.
                if let Some((name, true)) = declared(line, next, 4) {
                    twins.insert((m.clone(), name));
                }
            }
            if let Some(m) = rel.strip_prefix("ctx/").map(|m| m.trim_end_matches(".rs")) {
                if let Some((name, true)) = declared(line, next, 0) {
                    twins.insert((m.to_string(), name));
                }
                if let Some((name, true)) = declared(line, next, 4) {
                    twins.insert((format!("{m}::display"), name));
                }
            }
        }
    }
    // Every module's: a module new to the crate needs its twins as much as one already here.
    assert!(plain.len() > 100, "{} public functions found", plain.len());
    let missing: Vec<_> = plain.difference(&twins).collect();
    assert!(missing.is_empty(), "no twin in crate::ctx: {missing:?}");
    let orphans: Vec<_> = twins.difference(&plain).collect();
    assert!(orphans.is_empty(), "a twin of nothing: {orphans:?}");
}

/// A part 9 by 6 by 4 with a slot 1 wide cut 4 deep into one side, its walls `u.e3` to `u.e6`.
/// Grown by 1 the slot closes, and shrunk by 1.5 the part thins to bars; either way the offset
/// takes its booleans.
fn slotted() -> Brep {
    let pts = [
        (0.0, 0.0),
        (9.0, 0.0),
        (9.0, 6.0),
        (5.0, 6.0),
        (5.0, 2.0),
        (4.0, 2.0),
        (4.0, 6.0),
        (0.0, 6.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let names = ["e0", "e1", "e2", "e3", "e4", "e5", "e6", "e7"];
    extrude(
        &Profile::polygon(&pts, &names),
        &at(0.0, 0.0, 0.0),
        4.0,
        "u",
    )
    .unwrap()
}

fn faces_named(b: &Brep, names: &[&str]) -> Vec<FaceId> {
    names
        .iter()
        .map(|n| {
            b.face_ids()
                .find(|&f| b.face(f).names.iter().any(|m| m.face == *n))
                .unwrap()
        })
        .collect()
}

#[test]
fn a_bore_closed_by_its_floor_or_its_rim_can_be_canceled() {
    let b = primitive::block(&at(-5., -5., 0.), Vec3::new(10., 10., 5.), "base").unwrap();
    let tool = primitive::cylinder(&at(0., 0., 4.), 2., 3., "tool").unwrap();
    let cut = crate::boolean::difference(&b, &tool).unwrap();
    for d in [1.5, 3.] {
        canceled_anywhere("closing bore", |ctx| edit::offset(ctx, &cut, d, "grow"));
    }
}

#[test]
fn an_offset_canceled_at_any_poll_is_canceled_or_the_plain_offset() {
    let u = slotted();
    canceled_anywhere("grown", |ctx| edit::offset(ctx, &u, 1.0, "o"));
    assert!(crate::edit::offset(&u, -1.5, "o").unwrap().face_count() > 0);
    canceled_anywhere("shrunk", |ctx| edit::offset(ctx, &u, -1.5, "o"));
    let thin = primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(10.0, 10.0, 2.0), "t").unwrap();
    canceled_anywhere("shrunk through", |ctx| edit::offset(ctx, &thin, -1.5, "o"));
    let wall = faces_named(&u, &["e4"]);
    canceled_anywhere("thickened", |ctx| edit::thicken(ctx, &u, &wall, 2.0));
    let sheet = crate::sheet::from_faces(&u, &faces_named(&u, &["e3", "e4", "e5", "e6"])).unwrap();
    canceled_anywhere("sheet thickened", |ctx| {
        super::sheet::thicken(ctx, &sheet, 1.5, 0.5, Corners::Rounded, "s")
    });
}

/// Two holes of radius 3 with axes 10 apart, in a plate 40 by 30 by 8, widened by 3 until they
/// merge: the offset gets there only on its retry through the holes' slabs.
#[test]
#[allow(clippy::disallowed_types)]
fn holes_widened_until_they_merge_canceled_at_any_poll_are_canceled_or_the_plain_offset() {
    let holes = [15.0, 25.0].map(|x| Profile::circle(Vec2::new(x, 15.0), 6.0).loops.remove(0));
    let plate = Profile::rect(Vec2::new(20.0, 15.0), 40.0, 30.0).with_holes(holes);
    let b = extrude(&plate, &Frame::WORLD, 8.0, "b").unwrap();
    let by: std::collections::HashMap<FaceId, f64> = b
        .face_ids()
        .filter(|&f| matches!(b.face(f).surface, crate::geom::Surface::Cylinder(_)))
        .map(|f| (f, -3.0))
        .collect();
    canceled_anywhere("merged", |ctx| edit::offset_faces(ctx, &b, &by));
}

#[test]
fn an_offset_reports_offsetting_and_ends_done_once() {
    let u = slotted();
    let ctx = Ctx::new();
    edit::offset(&ctx, &u, 1.0, "o").unwrap();
    assert!(done(&ctx));
    // A closed form takes no boolean, and still ends done.
    let block = primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(3.0, 2.0, 1.0), "b").unwrap();
    edit::offset(&ctx, &block, 1.0, "o").unwrap();
    assert!(done(&ctx));
    // Its booleans run without progress of their own: the stage stays the offset's.
    let watched = Ctx::canceling_at(u64::MAX);
    let ok = edit::offset(&watched, &u, -1.5, "o");
    assert!(ok.is_ok() && done(&watched));
    let stopped = Ctx::canceling_at(watched.polls() / 2);
    assert!(matches!(
        edit::offset(&stopped, &u, -1.5, "o"),
        Err(Error::Canceled)
    ));
    assert_eq!(stopped.progress().stage, Stage::Offsetting);
}

/// A whole turn joins two half turns by a Boolean, giving cancellation
/// points inside the sweep and its union without a costly oblique sweep.
fn whole_turn() -> (Brep, Motion) {
    let cube = primitive::block(&at(2.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0), "cube").unwrap();
    let motion = Motion::Turn {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        from: 0.0,
        to: std::f64::consts::TAU,
    };
    (cube, motion)
}

#[test]
fn a_solid_sweep_canceled_at_any_poll_is_canceled_or_the_plain_sweep() {
    let (cube, whole) = whole_turn();
    canceled_anywhere("whole turn", |ctx| sweep::solid(ctx, &cube, &whole, "sw"));
}

#[test]
fn a_solid_sweep_reports_sweeping_and_ends_done() {
    let (cube, whole) = whole_turn();
    let counting = Ctx::canceling_at(u64::MAX);
    let plain = sweep::solid(&counting, &cube, &whole, "sw").unwrap();
    assert!(done(&counting));
    let polls = counting.polls();
    assert!(polls > 100, "{polls} polls");
    for n in [2, polls / 2, polls - 1] {
        let stopped = Ctx::canceling_at(n);
        let got = sweep::solid(&stopped, &cube, &whole, "sw");
        assert!(matches!(got, Err(Error::Canceled)), "poll {n}");
        assert_eq!(stopped.progress().stage, Stage::Sweeping, "poll {n}");
    }
    assert_eq!(
        sweep::solid(&Ctx::canceling_at(polls + 1), &cube, &whole, "sw").unwrap(),
        plain
    );
}

#[test]
fn thin_places_canceled_at_any_poll_are_canceled_or_the_plain_ones() {
    let u = slotted();
    // The slot is 1 wide.
    let plain = crate::probe::thin_places(&u, 1.5).unwrap();
    assert!(!plain.is_empty());
    canceled_anywhere("thin places", |ctx| super::probe::thin_places(ctx, &u, 1.5));
    let ctx = Ctx::new();
    super::probe::thin_places(&ctx, &u, 1.5).unwrap();
    assert!(done(&ctx));
    let counting = Ctx::canceling_at(u64::MAX);
    super::probe::thin_places(&counting, &u, 1.5).unwrap();
    // The last poll is in the probe, after every face is meshed.
    let last = Ctx::canceling_at(counting.polls());
    assert!(matches!(
        super::probe::thin_places(&last, &u, 1.5),
        Err(Error::Canceled)
    ));
    let p = last.progress();
    assert_eq!(p.stage, Stage::Probing);
    assert_eq!(p.total, Some(u.face_count() as u32));
}

/// A ball of radius 5 cut flat at z = 3, and its flat: deleting the flat takes the general way,
/// its booleans closing the gap with the ball's own surface.
fn cut_ball() -> (Brep, Vec<FaceId>) {
    let ball = primitive::sphere(&Frame::WORLD, 5.0, "ball").unwrap();
    let above = crate::boolean::half_space(&ball, crate::math::Point3::new(0.0, 0.0, 3.0), Vec3::Z)
        .unwrap();
    let cut = crate::boolean::difference(&ball, &above).unwrap();
    let flat = cut
        .face_ids()
        .filter(|&f| cut.face(f).names.iter().any(|n| n.feature == "half"))
        .collect();
    (cut, flat)
}

#[test]
fn a_deletion_canceled_at_any_poll_is_canceled_or_the_plain_deletion() {
    let (cut, flat) = cut_ball();
    canceled_anywhere("deleted", |ctx| edit::delete_faces(ctx, &cut, &flat));
    let counting = Ctx::canceling_at(u64::MAX);
    edit::delete_faces(&counting, &cut, &flat).unwrap();
    assert!(done(&counting));
    let stopped = Ctx::canceling_at(counting.polls() / 2);
    assert!(matches!(
        edit::delete_faces(&stopped, &cut, &flat),
        Err(Error::Canceled)
    ));
    assert_eq!(stopped.progress().stage, Stage::Deleting);
}

#[test]
fn a_measure_canceled_at_any_poll_is_canceled_or_the_plain_measure() {
    let (plate, bore) = plate_and_bore();
    let drilled = crate::boolean::difference(&plate, &bore).unwrap();
    canceled_anywhere("area", |ctx| super::measure::area(ctx, &drilled));
    canceled_anywhere("volume", |ctx| super::measure::volume(ctx, &drilled));
    canceled_anywhere("area and volume", |ctx| {
        super::measure::area_and_volume(ctx, &drilled)
    });
    canceled_anywhere("mass properties", |ctx| {
        super::measure::mass_properties(ctx, &drilled)
    });
}

#[test]
fn a_measure_counts_each_face() {
    let (plate, bore) = plate_and_bore();
    let drilled = crate::boolean::difference(&plate, &bore).unwrap();
    let faces = drilled.face_count() as u32;
    let counting = Ctx::canceling_at(u64::MAX);
    super::measure::volume(&counting, &drilled).unwrap();
    assert!(done(&counting));
    // The last poll is before the last face, which is then counted no more.
    let last = Ctx::canceling_at(counting.polls());
    assert!(matches!(
        super::measure::volume(&last, &drilled),
        Err(Error::Canceled)
    ));
    let p = last.progress();
    assert_eq!(
        (p.stage, p.done, p.total),
        (Stage::Measuring, faces - 1, Some(faces))
    );
}

#[test]
fn sewing_canceled_at_any_poll_is_canceled_or_the_plain_sewing() {
    // A block's faces as a STEP file's: sewn, its points and edges become one again.
    let block = primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(4.0, 3.0, 2.0), "b").unwrap();
    let text = crate::step::write(&block, "b").unwrap();
    canceled_anywhere("step sew", |ctx| step::sew(ctx, text.as_bytes(), 1e-6));
    // The same block from its six faces as pieces.
    use crate::sew::{Piece, Span};
    let p = |x: f64, y: f64, z: f64| crate::math::Point3::new(4.0 * x, 3.0 * y, 2.0 * z);
    let quad = |c: [crate::math::Point3; 4], name: &str| {
        let lp = (0..4)
            .map(|k| Span::line(c[k], c[(k + 1) % 4]).unwrap())
            .collect();
        Piece::planar(vec![lp], name).unwrap()
    };
    let pieces = [
        quad(
            [p(0., 0., 0.), p(0., 1., 0.), p(1., 1., 0.), p(1., 0., 0.)],
            "bottom",
        ),
        quad(
            [p(0., 0., 1.), p(1., 0., 1.), p(1., 1., 1.), p(0., 1., 1.)],
            "top",
        ),
        quad(
            [p(0., 0., 0.), p(1., 0., 0.), p(1., 0., 1.), p(0., 0., 1.)],
            "front",
        ),
        quad(
            [p(0., 1., 0.), p(0., 1., 1.), p(1., 1., 1.), p(1., 1., 0.)],
            "back",
        ),
        quad(
            [p(0., 0., 0.), p(0., 0., 1.), p(0., 1., 1.), p(0., 1., 0.)],
            "left",
        ),
        quad(
            [p(1., 0., 0.), p(1., 1., 0.), p(1., 1., 1.), p(1., 0., 1.)],
            "right",
        ),
    ];
    let sewn = crate::sew::sew(&pieces, 1e-6, "s").unwrap();
    assert!((crate::measure::volume(&sewn) - 24.0).abs() < 1e-9);
    canceled_anywhere("sew", |ctx| super::sew::sew(ctx, &pieces, 1e-6, "s"));
}

/// A 20 by 20 block with its top cut to the plane z = 7.5 − x/4, and a D, its round side of
/// radius 3 and its flat back on x = 0, standing 14 high through the slope: the D's round side
/// meets the slope along an open curve, half an ellipse, whose round the rolling ball fits and
/// trims by the flat back at each end.
fn sloped_d() -> Brep {
    use crate::{
        loft::{Section, loft},
        profile::NamedSegment,
    };
    let up = |z: f64| at(0.0, 0.0, z);
    let block = extrude(
        &Profile::rect(Vec2::ZERO, 20.0, 20.0),
        &up(0.0),
        10.0,
        "block",
    )
    .unwrap();
    let sections = [(4.0, 14.0, 16.0), (11.0, -14.0, 16.0)].map(|(z, x0, x1): (f64, f64, f64)| {
        Section::new(
            Profile::rect(Vec2::new(0.5 * (x0 + x1), 0.0), x1 - x0, 30.0),
            up(z),
        )
    });
    let sloped =
        crate::boolean::difference(&block, &loft(&sections, true, "slope").unwrap()).unwrap();
    let half = std::f64::consts::FRAC_PI_2;
    let d = Profile::outline(vec![
        NamedSegment::arc(Vec2::ZERO, 3.0, half, std::f64::consts::PI, "round_side"),
        NamedSegment::line(Vec2::new(0.0, -3.0), Vec2::new(0.0, 3.0), "back"),
    ]);
    crate::boolean::union(&sloped, &extrude(&d, &up(0.0), 14.0, "d").unwrap()).unwrap()
}

#[test]
fn a_blend_canceled_at_any_poll_is_canceled_or_the_plain_blend() {
    // Chamfered, the block's edges are cut by booleans.
    let block = primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
    let edges: Vec<_> = block.edge_ids().collect();
    canceled_anywhere("chamfered", |ctx| {
        super::blend::chamfer_edges(ctx, &block, &edges, 1.0, "c")
    });
    // Rounded, the D's foot is fitted by the rolling ball, polling as it fits each end's trim.
    let d = sloped_d();
    let foot = [("d.round_side", "slope.side")];
    let counting = Ctx::canceling_at(u64::MAX);
    let plain = super::blend::fillet(&counting, &d, &foot, 1.0, "foot").unwrap();
    assert!(done(&counting));
    let polls = counting.polls();
    assert!(polls > 20, "{polls} polls");
    for n in [polls / 3, 2 * polls / 3, polls] {
        let stopped = Ctx::canceling_at(n);
        let got = super::blend::fillet(&stopped, &d, &foot, 1.0, "foot");
        assert!(matches!(got, Err(Error::Canceled)), "poll {n}");
        assert_eq!(stopped.progress().stage, Stage::Blending, "poll {n}");
    }
    assert_eq!(
        super::blend::fillet(&Ctx::canceling_at(polls + 1), &d, &foot, 1.0, "foot").unwrap(),
        plain
    );
}

#[test]
fn a_canceled_trace_is_not_kept_for_the_next_boolean() {
    // A torus off a cylinder's axis meets it in curves only a trace finds, which the cylinder's
    // face keeps for a boolean that asks again. One canceled within the trace keeps nothing.
    let cyl = primitive::cylinder(&at(0.0, 0.0, -5.0), 3.0, 10.0, "c").unwrap();
    let ring = primitive::torus(&at(1.0, 0.5, 0.0), 3.0, 1.0, "r").unwrap();
    let forget = || {
        crate::boolean::ssi::forget(&cyl);
        crate::boolean::ssi::forget(&ring);
    };
    forget();
    let plain = crate::boolean::union(&cyl, &ring).unwrap();
    let counting = Ctx::canceling_at(u64::MAX);
    forget();
    boolean::union(&counting, &cyl, &ring).unwrap();
    assert_eq!(
        crate::boolean::ssi::kept(&cyl),
        1,
        "the meeting is traced and kept"
    );
    let polls = counting.polls();
    for n in (1..=polls).step_by((polls / 40).max(1) as usize) {
        forget();
        let _ = boolean::union(&Ctx::canceling_at(n), &cyl, &ring);
        assert_eq!(
            crate::boolean::union(&cyl, &ring).unwrap(),
            plain,
            "canceled at poll {n}"
        );
    }
}

/// `run` canceled at `count` polls spread through it: each is [`Error::Canceled`] at
/// [`Stage::Blending`], and past the last poll the result is the plain one.
fn canceled_at_some(name: &str, count: u64, run: impl Fn(&Ctx) -> Result<Brep>) {
    let counting = Ctx::canceling_at(u64::MAX);
    let plain = run(&counting).unwrap();
    assert!(done(&counting), "{name}");
    let polls = counting.polls();
    assert!(polls > count, "{name}: {polls} polls");
    for k in 1..=count {
        let n = k * polls / count;
        let stopped = Ctx::canceling_at(n);
        assert!(
            matches!(run(&stopped), Err(Error::Canceled)),
            "{name}, poll {n}"
        );
        assert_eq!(
            stopped.progress().stage,
            Stage::Blending,
            "{name}, poll {n}"
        );
    }
    assert_eq!(run(&Ctx::canceling_at(polls + 1)).unwrap(), plain, "{name}");
}

#[test]
fn a_shaped_blend_canceled_as_it_goes_is_canceled_or_the_plain_blend() {
    // A 10 cube's three edges at its corner (10, 10, 10).
    let b = extrude(
        &Profile::rect(Vec2::new(5.0, 5.0), 10.0, 10.0),
        &Frame::WORLD,
        10.0,
        "p",
    )
    .unwrap();
    let at = |x, y, z| {
        crate::measure::edge_at(&b, crate::math::Point3::new(x, y, z))
            .unwrap()
            .0
    };
    let corner = [
        at(5.0, 10.0, 10.0),
        at(10.0, 5.0, 10.0),
        at(10.0, 10.0, 5.0),
    ];
    let sizes = [(corner[0], 1.0), (corner[1], 2.0), (corner[2], 1.0)];
    canceled_anywhere("chamfer distances", |ctx| {
        super::blend::chamfer_distances(ctx, &b, &sizes, "f")
    });
    canceled_anywhere("conic", |ctx| {
        super::blend::fillet_conic(ctx, &b, &corner, 1.0, 0.5, "f")
    });
    canceled_at_some("setback", 8, |ctx| {
        super::blend::fillet_setback(ctx, &b, &corner, 1.0, 3.0, "f")
    });
    canceled_at_some("curvature-continuous setback", 4, |ctx| {
        super::blend::fillet_setback_g2(ctx, &b, &corner, 1.0, 3.0, "f")
    });
}

#[test]
fn every_other_blend_canceled_at_any_poll_is_canceled_or_the_plain_blend() {
    // A block's top edge and faces, and a D standing on its flat, whose top rim is an arc: the
    // variable blends sweep the rolling ball's machinery along it.
    let b = primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
    let face = |n: &str| faces_named(&b, &[n])[0];
    let top = face("end");
    let edge = b
        .edge_ids()
        .find(|&e| {
            let ends = [b.edge(e).start, b.edge(e).end].map(|v| b.vertex(v).point);
            ends.iter().all(|p| p.z > 5.9) && (ends[0].x - ends[1].x).abs() > 1.0
        })
        .unwrap();
    let from = b.vertex(b.edge(edge).start).point;
    let first = b
        .coedge_ids()
        .filter(|&c| b.coedge(c).edge == edge)
        .map(|c| b.coedge_face(c))
        .find(|&f| f == top)
        .unwrap();
    use crate::profile::NamedSegment;
    let d = Profile::outline(vec![
        NamedSegment::arc(
            Vec2::ZERO,
            3.0,
            std::f64::consts::FRAC_PI_2,
            std::f64::consts::PI,
            "round_side",
        ),
        NamedSegment::line(Vec2::new(0.0, -3.0), Vec2::new(0.0, 3.0), "back"),
    ]);
    let dd = extrude(&d, &at(0.0, 0.0, 0.0), 5.0, "d").unwrap();
    let arc = dd
        .edge_ids()
        .find(|&e| {
            matches!(dd.edge(e).curve, Some(crate::geom::Curve::Circle(_)))
                && dd.vertex(dd.edge(e).start).point.z > 4.9
        })
        .unwrap();
    let dfrom = dd.vertex(dd.edge(arc).start).point;
    let dtop = dd
        .coedge_ids()
        .filter(|&c| dd.coedge(c).edge == arc)
        .map(|c| dd.coedge_face(c))
        .find(|&f| dd.face(f).names.iter().any(|n| n.face == "end"))
        .unwrap();
    type Run<'a> = Box<dyn Fn(&Ctx) -> Result<Brep> + 'a>;
    let cases: Vec<(&str, Run)> = vec![
        (
            "faces",
            Box::new(|c| super::blend::fillet_faces(c, &b, top, face("u_max"), 1.0, "f")),
        ),
        (
            "full round",
            Box::new(|c| super::blend::full_round(c, &b, face("v_min"), top, face("v_max"), "f")),
        ),
        (
            "variable",
            Box::new(|c| super::blend::fillet_variable(c, &b, edge, from, 1.0, 2.0, "f")),
        ),
        (
            "variable section",
            Box::new(|c| super::blend::fillet_variable_section(c, &b, edge, from, 1.0, 2.0, "f")),
        ),
        (
            "chamfer variable",
            Box::new(|c| {
                super::blend::chamfer_variable(
                    c,
                    &b,
                    edge,
                    from,
                    first,
                    [1.0, 2.0],
                    [1.0, 1.5],
                    "f",
                )
            }),
        ),
        (
            "arc variable section",
            Box::new(|c| super::blend::fillet_variable_section(c, &dd, arc, dfrom, 0.5, 1.0, "f")),
        ),
        (
            "arc chamfer variable",
            Box::new(|c| {
                super::blend::chamfer_variable(
                    c,
                    &dd,
                    arc,
                    dfrom,
                    dtop,
                    [0.5, 1.0],
                    [0.5, 0.8],
                    "f",
                )
            }),
        ),
    ];
    for (name, run) in &cases {
        canceled_anywhere(name, run);
    }
}

/// A solid as bytes: its STEP file, then its volume and area to the last bit.
fn bytes_of(b: Result<Brep>) -> Result<String> {
    let b = b?;
    Ok(format!(
        "{}\n{:?} {:?}",
        crate::step::write(&b, "r")?,
        crate::measure::volume(&b).to_bits(),
        crate::measure::area(&b).to_bits()
    ))
}

/// One slow operation over inputs it made once, giving what it built as bytes.
type Slow = Box<dyn Fn(&Ctx) -> Result<String>>;

/// How one slow operation makes its inputs and runs on them.
type Make = fn() -> Slow;

/// Each slow operation a caller can cancel, by name, and how it makes its inputs and runs on them.
fn slow() -> Vec<(&'static str, Make)> {
    vec![
        ("traced union", || {
            // A torus off a cylinder's axis meets it in curves only a trace finds.
            let can = primitive::cylinder(&at(0.0, 0.0, -5.0), 3.0, 10.0, "c").unwrap();
            let ring = primitive::torus(&at(1.0, 0.5, 0.0), 3.0, 1.0, "r").unwrap();
            Box::new(move |ctx| bytes_of(boolean::union(ctx, &can, &ring)))
        }),
        ("traced difference", || {
            let can = primitive::cylinder(&at(0.0, 0.0, -5.0), 3.0, 10.0, "c").unwrap();
            let ring = primitive::torus(&at(1.0, 0.5, 0.0), 3.0, 1.0, "r").unwrap();
            Box::new(move |ctx| bytes_of(boolean::difference(ctx, &ring, &can)))
        }),
        ("mesh", || {
            let (plate, bore) = plate_and_bore();
            let drilled = crate::boolean::difference(&plate, &bore).unwrap();
            let opt = crate::mesh::MeshOptions::within(0.05);
            Box::new(move |ctx| Ok(format!("{:?}", mesh::tessellate(ctx, &drilled, &opt)?)))
        }),
        ("offset", || {
            let u = slotted();
            Box::new(move |ctx| bytes_of(edit::offset(ctx, &u, -1.5, "o")))
        }),
        ("thicken", || {
            let u = slotted();
            let wall = faces_named(&u, &["e4"]);
            Box::new(move |ctx| bytes_of(edit::thicken(ctx, &u, &wall, 2.0)))
        }),
        ("solid sweep", || {
            let (cube, whole) = whole_turn();
            Box::new(move |ctx| bytes_of(sweep::solid(ctx, &cube, &whole, "sw")))
        }),
        ("thin places", || {
            let u = slotted();
            Box::new(move |ctx| Ok(format!("{:?}", super::probe::thin_places(ctx, &u, 1.5)?)))
        }),
        ("deletion", || {
            let (cut, flat) = cut_ball();
            Box::new(move |ctx| bytes_of(edit::delete_faces(ctx, &cut, &flat)))
        }),
        ("measure", || {
            let (plate, bore) = plate_and_bore();
            let drilled = crate::boolean::difference(&plate, &bore).unwrap();
            Box::new(move |ctx| {
                Ok(format!(
                    "{:?}",
                    super::measure::mass_properties(ctx, &drilled)?
                ))
            })
        }),
        ("sewing", || {
            let block =
                primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(4.0, 3.0, 2.0), "b").unwrap();
            let text = crate::step::write(&block, "b").unwrap();
            Box::new(move |ctx| bytes_of(step::sew(ctx, text.as_bytes(), 1e-6)))
        }),
        ("chamfer", || {
            let block =
                primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
            let edges: Vec<_> = block.edge_ids().collect();
            Box::new(move |ctx| {
                bytes_of(super::blend::chamfer_edges(ctx, &block, &edges, 1.0, "c"))
            })
        }),
        ("fillet", || {
            let d = sloped_d();
            let foot = [("d.round_side", "slope.side")];
            Box::new(move |ctx| bytes_of(super::blend::fillet(ctx, &d, &foot, 1.0, "foot")))
        }),
    ]
}

/// Where a child process puts what it gave, between these lines.
const BEGIN: &str = "<<< springrep canceled: begin >>>";
const END: &str = "<<< springrep canceled: end >>>";

/// Set in a child process to the operation it runs alone.
const CHILD: &str = "SPRINGREP_CANCELED_CHILD";

// What a canceled run worked out and kept on its inputs' memos, it worked out from them alone,
// and a cancel keeps nothing it did not finish: run again on the same inputs with no context,
// each operation gives what it gives alone in a fresh process, after a cancel at any of some two
// dozen polls through it.
#[test]
fn an_operation_canceled_part_way_then_run_again_gives_what_it_gives_alone() {
    const TEST: &str =
        "ctx::tests::an_operation_canceled_part_way_then_run_again_gives_what_it_gives_alone";
    if let Ok(name) = std::env::var(CHILD) {
        let (_, make) = slow().into_iter().find(|(n, _)| *n == name).unwrap();
        let got = make()(&Ctx::NONE).unwrap();
        println!("{BEGIN}\n{got}\n{END}");
        return;
    }
    // A WebAssembly host runs no other process: each is held to a run on inputs made for it
    // alone in this process.
    let alone = |name: &str, make: Make| -> String {
        if cfg!(target_family = "wasm") {
            return make()(&Ctx::NONE).unwrap();
        }
        let exe = std::env::current_exe().unwrap();
        let out = std::process::Command::new(exe)
            .args(["--exact", TEST, "--nocapture", "--test-threads=1"])
            .env(CHILD, name)
            .output()
            .unwrap();
        assert!(out.status.success(), "{name}: {out:?}");
        let stdout = String::from_utf8(out.stdout).unwrap();
        stdout
            .split_once(&format!("{BEGIN}\n"))
            .and_then(|(_, rest)| rest.split_once(&format!("\n{END}")))
            .map(|(got, _)| got.to_string())
            .unwrap_or_else(|| panic!("{name} printed no result: {stdout}"))
    };
    for (name, make) in slow() {
        let want = alone(name, make);
        let counting = Ctx::canceling_at(u64::MAX);
        assert!(make()(&counting).unwrap() == want, "{name}");
        let polls = counting.polls();
        assert!(polls >= 4, "{name}: {polls} polls");
        // Some two dozen polls spread over the run, so a cancel falls in each of its stages:
        // within a boolean's traces, its fits, its checks. Each is made on inputs made afresh,
        // so the run canceled works out what it keeps from nothing kept, as a first run does.
        let stride = (polls / 24).max(1) as usize;
        for n in (1..=polls).step_by(stride).chain([polls]) {
            let run = make();
            assert!(
                matches!(run(&Ctx::canceling_at(n)), Err(Error::Canceled)),
                "{name}: poll {n} of {polls}"
            );
            assert!(
                run(&Ctx::NONE).unwrap() == want,
                "{name}: canceled at poll {n} of {polls}, then run again"
            );
        }
    }
}
