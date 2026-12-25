//! The foot of a boss blended beside an opening in the plate it stands on (issue #1049). The boss
//! stands on z = 5 with a wall along x = 10, from y = 4 to 16. The ball of radius `r` rolled along
//! that wall's foot has its centre `r` out from the wall, and touches the plate straight below.
//! Where the plate is open there the ball drops until it meets the opening's rim: a pocket up to
//! x = 9 leaves the ball of 2 at (8, y, 5 + √3), 2 from the wall and 2 from the rim, with
//! (8.8, y, 5.1) √(0.8² + (√3 − 0.1)²) = 1.82 from its centre. So nothing may be filled there, and
//! a fillet run straight on over the pocket is wrong. It is refused, as the chamfer is.
//!
//! A mouth the ball never reaches is another matter: its contact stays on the plate all along,
//! and the round is the one of the bare foot, `12·r²(1 − π/4)`, or `12·r²/2` for the chamfer.

use std::f64::consts::PI;

use springrep::{
    Error, Result,
    blend::{
        Edges, Fallback, FilletOptions, Radius, chamfer_edges, fillet, fillet_edges, fillet_with,
    },
    boolean::{difference, union},
    check::check,
    math::{Frame, Transform, Vec3},
    measure::{edge_at, volume},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId},
};

const FOOT: Vec3 = Vec3::new(10.0, 15.0, 5.0);

fn boxed(lo: [f64; 3], hi: [f64; 3], name: &str) -> Brep {
    let corner = Frame::WORLD.translated(Vec3::new(lo[0], lo[1], lo[2]));
    let size = Vec3::new(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
    block(&corner, size, name).unwrap()
}

/// The plate and the boss.
fn bossed() -> Brep {
    let plate = boxed([0.0; 3], [20.0, 20.0, 5.0], "plate");
    let boss = boxed([10.0, 4.0, 4.0], [16.0, 16.0, 12.0], "boss");
    union(&plate, &boss).unwrap()
}

/// The plate and the boss with a pocket 3 deep, open at the top, over `lo` to `hi` in x and y.
fn pocketed(lo: [f64; 2], hi: [f64; 2]) -> Brep {
    let pocket = boxed([lo[0], lo[1], 2.0], [hi[0], hi[1], 7.0], "pocket");
    difference(&bossed(), &pocket).unwrap()
}

fn edge(body: &Brep, at: Vec3) -> EdgeId {
    let (e, off) = edge_at(body, at).unwrap();
    assert!(off < 1e-9, "{off} from an edge");
    e
}

/// The blend is refused as one this kernel does not make, by the names of its edge's faces.
fn refused(got: Result<Brep>, faces: [&str; 2]) {
    assert!(
        matches!(&got, Err(Error::Unsupported(why))
            if why.contains("the edge between faces") || why.contains("the picked edge between"))
            && faces.iter().all(|f| format!("{got:?}").contains(f)),
        "{:?}",
        got.map(|b| volume(&b))
    );
}

/// Both blends of the foot of the boss are refused.
fn both_refused(body: &Brep, size: f64) {
    let (foot, faces) = (edge(body, FOOT), ["plate.end", "boss.u_min"]);
    refused(fillet_edges(body, &[foot], size, "f"), faces);
    refused(chamfer_edges(body, &[foot], size, "c"), faces);
}

fn adds(body: &Brep, got: Result<Brep>, want: f64) {
    let got = got.unwrap();
    assert!(check(&got).is_empty(), "{:?}", check(&got));
    let added = volume(&got) - volume(body);
    assert!((added - want).abs() < 1e-9, "added {added}, not {want}");
}

fn bare_fillet(r: f64) -> f64 {
    12.0 * r * r * (1.0 - PI / 4.0)
}

/// Both blends of the foot are those of the foot with no pocket.
fn both_as_with_no_pocket(body: &Brep, size: f64) {
    let foot = edge(body, FOOT);
    adds(
        body,
        fillet_edges(body, &[foot], size, "f"),
        bare_fillet(size),
    );
    let bevel = 12.0 * size * size / 2.0;
    adds(body, chamfer_edges(body, &[foot], size, "c"), bevel);
}

#[test]
fn a_foot_beside_a_closed_pocket_is_refused() {
    let body = pocketed([5.0, 8.0], [9.0, 12.0]);
    for size in [1.25, 2.0, 2.5] {
        both_refused(&body, size);
    }
    let by_name = fillet(&body, &[("boss.u_min", "plate.end")], 2.0, "f");
    refused(by_name, ["plate.end", "boss.u_min"]);
    // At 1 the strip ends on the rim itself.
    both_as_with_no_pocket(&body, 1.0);
}

#[test]
fn a_foot_beside_a_pocket_open_to_one_side_or_two_is_refused() {
    both_refused(&pocketed([-1.0, 8.0], [9.0, 12.0]), 2.0);
    both_refused(&pocketed([-1.0, -1.0], [9.0, 12.0]), 2.0);
}

#[test]
fn a_slot_across_the_foot_s_strip_is_refused() {
    both_refused(&pocketed([-1.0, 9.0], [9.5, 10.0]), 2.0);
}

#[test]
fn a_foot_and_the_pocket_s_upright_corner_in_one_call_are_refused() {
    let body = pocketed([5.0, 8.0], [9.0, 12.0]);
    let edges = [edge(&body, Vec3::new(9.0, 12.0, 3.0)), edge(&body, FOOT)];
    let faces = ["plate.end", "boss.u_min"];
    refused(fillet_edges(&body, &edges, 2.0, "f"), faces);
    refused(chamfer_edges(&body, &edges, 2.0, "c"), faces);
}

#[test]
fn a_turned_foot_is_refused_and_built_alike() {
    let axis = Vec3::new(1.0, -2.0, 0.5).unit().unwrap();
    let turn = Transform::rotation(Vec3::new(3.0, 1.0, -4.0), axis, 0.7);
    let turned = |mut body: Brep| {
        body.transform(&turn);
        let foot = edge(&body, turn.point(FOOT));
        (body, foot)
    };
    let (open, foot) = turned(pocketed([5.0, 8.0], [9.0, 12.0]));
    let faces = ["plate.end", "boss.u_min"];
    refused(fillet_edges(&open, &[foot], 2.0, "f"), faces);
    refused(chamfer_edges(&open, &[foot], 2.0, "c"), faces);
    let (clear, foot) = turned(pocketed([4.0, 8.0], [7.9, 12.0]));
    let round = fillet_edges(&clear, &[foot], 2.0, "f");
    adds(&clear, round, bare_fillet(2.0));
}

#[test]
fn a_pocket_that_touches_the_blend_or_is_just_clear_of_it_changes_nothing() {
    for near in [8.0, 7.999] {
        both_as_with_no_pocket(&pocketed([5.0, 8.0], [near, 12.0]), 2.0);
    }
    both_refused(&pocketed([5.0, 8.0], [8.001, 12.0]), 2.0);
}

#[test]
fn a_mouth_the_ball_never_reaches_is_covered() {
    let body = pocketed([8.5, 8.0], [9.5, 12.0]);
    let round = fillet_edges(&body, &[edge(&body, FOOT)], 2.0, "f");
    adds(&body, round, bare_fillet(2.0));
}

#[test]
fn a_hole_that_turns_more_tightly_than_the_ball_is_still_run_past() {
    // Over the middle of the hole of radius 1 the ball would rest on the whole rim at once, so it
    // cannot ride it, and `Fallback` says what is made of it. It could ride the hole of radius 3.
    let holed = |radius: f64| {
        let axis = Frame::WORLD.translated(Vec3::new(9.0 - radius, 10.0, 2.0));
        let hole = cylinder(&axis, radius, 5.0, "hole").unwrap();
        difference(&bossed(), &hole).unwrap()
    };
    let round = |body: &Brep, fallback| {
        let options = FilletOptions::default().fallback(fallback);
        let foot = [edge(body, FOOT)];
        let radius = Radius::Constant(2.0);
        fillet_with(body, Edges::Ids(&foot), radius, &options, "f")
    };
    let tight = holed(1.0);
    adds(&tight, round(&tight, Fallback::Cut), bare_fillet(2.0));
    let got = round(&tight, Fallback::Refuse);
    assert!(matches!(got, Err(Error::InvalidInput(_))), "{got:?}");
    let wide = round(&holed(3.0), Fallback::Cut);
    refused(wide, ["plate.end", "boss.u_min"]);
}

#[test]
fn a_foot_under_a_window_in_its_wall_is_refused() {
    // The window's sill is 1 above the foot, half the ball's radius.
    let window = boxed([9.0, 8.0, 6.0], [17.0, 12.0, 9.0], "window");
    let body = difference(&bossed(), &window).unwrap();
    let round = fillet_edges(&body, &[edge(&body, FOOT)], 2.0, "f");
    refused(round, ["plate.end", "boss.u_min"]);
}

#[test]
fn a_rim_beside_a_post_is_refused() {
    // The same scene turned inside out: the ball rolls inside the plate, and the post's foot is
    // the edge it would ride. Run straight on, the round would cut under the post.
    let plate = boxed([0.0; 3], [20.0, 20.0, 5.0], "plate");
    let post = boxed([1.0, 8.0, 4.0], [5.0, 12.0, 9.0], "post");
    let body = union(&plate, &post).unwrap();
    let rim = edge(&body, Vec3::new(0.0, 15.0, 5.0));
    let round = fillet_edges(&body, &[rim], 2.0, "f");
    refused(round, ["plate.u_min", "plate.end"]);
}

#[test]
fn a_plate_with_no_names_is_told_from_a_roof() {
    // As for a solid read from a file: the round ends on a face with no name all along its foot.
    let nameless = |mut body: Brep| {
        let faces: Vec<_> = body.face_ids().collect();
        for f in faces {
            body.set_face_names(f, Default::default());
        }
        body
    };
    both_as_with_no_pocket(&nameless(pocketed([5.0, 8.0], [7.5, 12.0])), 2.0);
    let open = nameless(pocketed([5.0, 8.0], [9.0, 12.0]));
    let round = fillet_edges(&open, &[edge(&open, FOOT)], 2.0, "f");
    refused(round, ["", ""]);
}
