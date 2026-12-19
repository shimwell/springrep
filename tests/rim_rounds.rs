//! A round along the foot of a wall that a bore has been cut through, low enough that the ball
//! would touch the wall inside the bore's mouth. There no wall stops the ball: it leans into the
//! mouth until it touches the bore's rim, the edge where the bore meets the wall, and its contact
//! rides that edge until the wall begins again. The round runs from the floor to the rim itself,
//! and adds nothing to the bore.
//!
//! The tub is the room turned inside out: a block less the room, its foot along the wall a concave
//! edge whose round adds material, the ball rolling in the room outside the solid and riding the
//! bore's rim from that side. Its round fills just what the room's takes away.
//!
//! Each is built on a gently curved wall and on a plane one, whose foot is a straight edge between
//! planes that a round of one fixed section would otherwise take.

use springrep::{
    blend::fillet_edges,
    boolean::{difference, union},
    check,
    math::{Frame, Vec2, Vec3},
    measure,
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

const R: f64 = 1.0;
const BORE: f64 = 2.0;

#[test]
fn a_turned_wall_rides_through_the_vertex_on_its_seam() {
    let frame = |p| Frame::new(p, Vec3::Z, Vec3::X).unwrap();
    let drum = cylinder(&frame(Vec3::ZERO), 8., 9., "drum").unwrap();
    let bar = cylinder(
        &Frame::new(Vec3::new(-12., 0., 3.25), Vec3::X, Vec3::Y).unwrap(),
        2.5,
        24.,
        "bar",
    )
    .unwrap();
    let plate = block(
        &frame(Vec3::new(-12., -12., -4.)),
        Vec3::new(24., 24., 4.),
        "plate",
    )
    .unwrap();
    for (body, side) in [
        (
            difference(&union(&plate, &drum).unwrap(), &bar).unwrap(),
            1.,
        ),
        (union(&drum, &bar).unwrap(), -1.),
    ] {
        let e = measure::edge_at(&body, Vec3::Y * 8.).unwrap().0;
        let out = fillet_edges(&body, &[e], 1.5, "round").unwrap();
        assert!(check::check(&out).is_empty());
        // In the symmetry plane the ball centre is 1.5 above the floor
        // and 1.5 from the rim's low point. Away from the transverse
        // cylinder it stays the full radius from the upright wall.
        let shift = (1.5_f64.powi(2) - (1.5_f64 - 0.75).powi(2)).sqrt();
        for x in [-8., 8.] {
            let p = Vec3::new(x, 0., 3.25 - 2.5);
            assert!(measure::edge_at(&out, p).unwrap().1 < 1e-7);
            let floor = Vec3::X * (x + x.signum() * side * shift);
            assert!(measure::edge_at(&out, floor).unwrap().1 < 1e-7);
        }
        let floor = Vec3::Y * (8. + side * 1.5);
        assert!(measure::edge_at(&out, floor).unwrap().1 < 1e-7);
    }
}

/// The wall the bore runs through.
#[derive(Clone, Copy)]
enum Wall {
    /// A cubic bulging 0.45 out of the plane x = 10 between y = 0 and y = 10.
    Cubic,
    /// The plane x = 10.
    Plane,
}

impl Wall {
    /// The wall's x at `y`.
    fn x(self, y: f64) -> f64 {
        match self {
            Wall::Cubic => {
                let s = y / 10.0;
                10.0 + 1.8 * s * (1.0 - s)
            }
            Wall::Plane => 10.0,
        }
    }

    /// A point of the bore's axis on the wall, at the middle of its bulge.
    fn at(self) -> Vec3 {
        Vec3::new(self.x(5.0), 5.0, 2.5)
    }
}

/// A room 8 high on the floor z = 0, its wall toward x the [`Wall`] stood upright, with a bore of
/// radius 2 out through that wall along `axis`: where the bore stands square to the wall its
/// lowest point there is half the ball's radius above the floor.
fn room(w: Wall, axis: Vec3) -> Brep {
    let axis = axis.unit().unwrap();
    let q = Vec2::new;
    let side = match w {
        Wall::Cubic => NamedSegment::new(
            Segment::Bezier {
                ctrl: vec![
                    q(10.0, 0.0),
                    q(10.6, 10.0 / 3.0),
                    q(10.6, 20.0 / 3.0),
                    q(10.0, 10.0),
                ],
                weights: vec![1.0; 4],
            },
            "wall",
        ),
        Wall::Plane => NamedSegment::line(q(10.0, 0.0), q(10.0, 10.0), "wall"),
    };
    let plan = Profile::outline(vec![
        NamedSegment::line(q(0.0, 0.0), q(10.0, 0.0), "front"),
        side,
        NamedSegment::line(q(10.0, 10.0), q(0.0, 10.0), "back"),
        NamedSegment::line(q(0.0, 10.0), q(0.0, 0.0), "left"),
    ]);
    let frame = Frame::new(Vec3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let room = extrude(&plan, &frame, 8.0, "room").unwrap();
    let from = Frame::from_axis(w.at() - axis * 3.0, axis).unwrap();
    union(&room, &cylinder(&from, BORE, 7.0, "bore").unwrap()).unwrap()
}

/// The block (−2, −2, −3) to (14, 12, 8) less [`room`]: open at the room's top, the bore running
/// out through its side x = 14, and 2 thick behind the room's front and back, less than the round
/// runs on past the wall's ends.
fn tub(w: Wall, axis: Vec3) -> Brep {
    let corner = Frame::new(Vec3::new(-2.0, -2.0, -3.0), Vec3::Z, Vec3::X).unwrap();
    let outer = block(&corner, Vec3::new(16.0, 14.0, 11.0), "tub").unwrap();
    difference(&outer, &room(w, axis)).unwrap()
}

fn faces(b: &Brep, k: EdgeId) -> Vec<FaceId> {
    b.edge_uses(k).iter().map(|&u| b.coedge_face(u)).collect()
}

fn named(b: &Brep, f: FaceId, feature: &str) -> bool {
    b.face(f).names.iter().any(|n| n.feature == feature)
}

/// `k`'s points at 65 even steps of its parameter.
fn along(b: &Brep, k: EdgeId) -> Vec<Vec3> {
    let x = b.edge(k);
    let c = x.curve.as_ref().unwrap();
    (0..=64)
        .map(|i| c.eval(x.range.0 + (x.range.1 - x.range.0) * i as f64 / 64.0))
        .collect()
}

/// The room's edge along the foot of its wall.
fn foot(w: Wall, b: &Brep) -> EdgeId {
    b.edge_ids()
        .find(|&k| {
            b.edge(k).curve.is_some()
                && along(b, k)
                    .iter()
                    .all(|p| p.z.abs() < 1e-9 && (p.x - w.x(p.y)).abs() < 1e-9)
        })
        .expect("the wall's foot")
}

/// How far `c` lies from the bore's rim, the curve where the bore's cylinder about `axis` meets
/// the wall: the least over the rim's points, each a point of the cylinder at an angle about the
/// axis, carried along the axis onto the wall.
fn from_rim(w: Wall, c: Vec3, axis: Vec3) -> f64 {
    let axis = axis.unit().unwrap();
    let u = axis.any_perpendicular().unit().unwrap();
    let v = axis.cross(u);
    let on = |t: f64| {
        let p = w.at() + (u * t.cos() + v * t.sin()) * BORE;
        // Along the axis to the wall, by the secant rule.
        let off = |l: f64| {
            let q = p + axis * l;
            q.x - w.x(q.y)
        };
        let (mut a, mut b) = (0.0, 0.1);
        for _ in 0..40 {
            let (fa, fb) = (off(a), off(b));
            if (fb - fa).abs() < 1e-300 {
                break;
            }
            (a, b) = (b, b - fb * (b - a) / (fb - fa));
        }
        p + axis * b
    };
    let n = 720;
    let step = std::f64::consts::TAU / n as f64;
    let t0 = (0..n)
        .map(|i| step * i as f64)
        .min_by(|&a, &b| on(a).dist(c).total_cmp(&on(b).dist(c)))
        .unwrap();
    // Then by golden section about the nearest of those.
    let (mut a, mut b) = (t0 - step, t0 + step);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (x, y) = (b - g * (b - a), a + g * (b - a));
        if on(x).dist(c) < on(y).dist(c) {
            b = y;
        } else {
            a = x;
        }
    }
    on(0.5 * (a + b)).dist(c)
}

/// The round along the wall's foot of a room bored along `axis`. It checks; it meets the bore
/// along edges that lie on the bore and on the wall; and every point of a face of it that does
/// is a point of a ball of the round's radius that touches the floor and the rim.
fn rides(w: Wall, axis: Vec3) -> Brep {
    rides_in(w, &room(w, axis), axis, -1.0)
}

/// [`rides`] on `body`, the ball's centre lying `side` times the radius along each face's outward
/// normal: in from the face where the ball rolls inside the solid, out where it rolls outside.
fn rides_in(w: Wall, body: &Brep, axis: Vec3, side: f64) -> Brep {
    let out = fillet_edges(body, &[foot(w, body)], R, "r").unwrap();
    assert!(
        check::check(&out).is_empty(),
        "{:?}",
        check::check(&out).first()
    );
    let unit = axis.unit().unwrap();
    let rim: Vec<EdgeId> = out
        .edge_ids()
        .filter(|&k| {
            let fs = faces(&out, k);
            fs.len() == 2
                && fs.iter().any(|&f| named(&out, f, "r"))
                && fs.iter().any(|&f| named(&out, f, "bore"))
        })
        .collect();
    assert!(!rim.is_empty(), "the round meets the bore");
    let mut riding: Vec<FaceId> = Vec::new();
    for &k in &rim {
        for p in along(&out, k) {
            let q = p - w.at();
            let off = (q - unit * q.dot(unit)).norm();
            assert!((off - BORE).abs() <= 1e-6, "{off} from the bore's axis");
            assert!(
                (p.x - w.x(p.y)).abs() <= 1e-6,
                "{} off the wall",
                p.x - w.x(p.y)
            );
        }
        for f in faces(&out, k) {
            if named(&out, f, "r") && !riding.contains(&f) {
                riding.push(f);
            }
        }
    }
    // The ball's centre lies the radius in from each point along the normal there: the radius
    // above the floor, and the radius from the rim.
    for &f in &riding {
        for (p, n) in measure::face_samples(&out, f, 12) {
            let c = p + n * (side * R);
            assert!((c.z - R).abs() <= 1e-6, "centre {} above the floor", c.z);
            let d = from_rim(w, c, axis);
            assert!((d - R).abs() <= 1e-6, "centre {d} from the rim");
        }
    }
    out
}

/// Under the bore's lowest point, half the radius above the floor, the ball leans in until its
/// centre stands √(1 − ¼) from the wall: the round of a bore square to the wall begins that far
/// out on the floor.
fn leans_in(w: Wall, out: &Brep) {
    let lean = w.x(5.0) - (R * R - 0.25 * R * R).sqrt();
    let nearest = out
        .edge_ids()
        .filter(|&k| {
            out.edge(k).curve.is_some() && faces(out, k).iter().any(|&f| named(out, f, "r"))
        })
        .flat_map(|k| along(out, k))
        .filter(|p| p.z.abs() < 1e-9)
        .min_by(|a, b| (a.y - 5.0).abs().total_cmp(&(b.y - 5.0).abs()))
        .expect("the round's edge on the floor");
    assert!((nearest.y - 5.0).abs() < 0.05, "{}", nearest.y);
    // (Across y = 5 the edge runs level: 0.05 along it moves x by less than 1e-3.)
    assert!(
        (nearest.x - lean).abs() < 1e-3,
        "{} against {lean}",
        nearest.x
    );
}

/// The tub's round along the foot of its wall rides the bore's rim from outside the solid, and
/// adds to the tub what the room's round takes from the room: as much volume, and the same change
/// in area, the round's own face less the strips of the floor and the wall it covers.
fn tub_rides(w: Wall, axis: Vec3) -> Brep {
    let body = tub(w, axis);
    let out = rides_in(w, &body, axis, 1.0);
    let room = room(w, axis);
    let rounded = fillet_edges(&room, &[foot(w, &room)], R, "r").unwrap();
    let added = measure::volume(&out) - measure::volume(&body);
    let taken = measure::volume(&room) - measure::volume(&rounded);
    assert!((added - taken).abs() <= 1e-6, "{added} against {taken}");
    let grown = measure::area(&out) - measure::area(&body);
    let lost = measure::area(&rounded) - measure::area(&room);
    assert!((grown - lost).abs() <= 1e-6, "{grown} against {lost}");
    out
}

#[test]
fn a_floor_round_rides_the_rim_of_a_bore_square_to_its_wall() {
    leans_in(Wall::Cubic, &rides(Wall::Cubic, Vec3::X));
}

#[test]
fn a_floor_round_rides_the_rim_of_a_bore_that_leans_through_its_wall() {
    rides(Wall::Cubic, Vec3::new(0.8, 0.5, -0.15));
}

#[test]
fn a_tub_s_floor_round_rides_the_rim_of_a_bore_square_to_its_wall() {
    leans_in(Wall::Cubic, &tub_rides(Wall::Cubic, Vec3::X));
}

#[test]
fn a_tub_s_floor_round_rides_the_rim_of_a_bore_that_leans_through_its_wall() {
    tub_rides(Wall::Cubic, Vec3::new(0.8, 0.5, -0.15));
}

#[test]
fn a_floor_round_rides_the_rim_of_a_bore_square_to_a_plane_wall() {
    leans_in(Wall::Plane, &rides(Wall::Plane, Vec3::X));
}

#[test]
fn a_floor_round_rides_the_rim_of_a_bore_that_leans_through_a_plane_wall() {
    rides(Wall::Plane, Vec3::new(0.8, 0.5, -0.15));
}

#[test]
fn a_tub_s_floor_round_rides_the_rim_of_a_bore_square_to_a_plane_wall() {
    leans_in(Wall::Plane, &tub_rides(Wall::Plane, Vec3::X));
}

#[test]
fn a_tub_s_floor_round_rides_the_rim_of_a_bore_that_leans_through_a_plane_wall() {
    tub_rides(Wall::Plane, Vec3::new(0.8, 0.5, -0.15));
}
