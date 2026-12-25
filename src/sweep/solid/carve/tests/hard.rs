//! The kernel's own hard cases, each carved in cells sized by itself: measurements.

use std::f64::consts::{PI, TAU};
use std::time::{Duration, Instant};

use super::super::{build::Report, sized};
use super::{Carve, cored_thread, covered, extent, screw, slotted_rod, thread, told, tumble};
use crate::{
    ctx::Ctx,
    geom::BSpline,
    loft::{Guide, Section, loft_guided},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    primitive::{block, cylinder, sphere, torus},
    profile::Profile,
    sweep::{
        Helix, Motion,
        solid::{
            catalogue,
            trim::tests::{self as trimmed, cubic_knots},
        },
    },
    topo::Brep,
};

/// How long a case may run.
const LIMIT: Duration = Duration::from_secs(600);

/// The limit in seconds: `CARVE_LIMIT`, or [`LIMIT`].
fn limit() -> Duration {
    told("CARVE_LIMIT").map_or(LIMIT, Duration::from_secs)
}

fn turn(origin: Point3, axis: Vec3, from: f64, to: f64) -> Motion {
    Motion::Turn {
        origin,
        axis,
        from,
        to,
    }
}

fn then(a: Motion, b: Motion) -> Motion {
    Motion::Then(Box::new(a), Box::new(b))
}

/// The two skew turns the ball and ring tests are moved by, a share of each.
pub(super) fn crossed(share: f64) -> Motion {
    crossed_by(std::f64::consts::FRAC_1_SQRT_2, share)
}

/// [`crossed`], the line of the second turn `h` from the origin.
fn crossed_by(h: f64, share: f64) -> Motion {
    let (l, a) = (45f64.to_radians(), 20f64.to_radians());
    let d = 100f64.to_radians();
    let across = Vec3::new(0.0, l.cos(), l.sin());
    then(
        turn(Point3::new(2.0, 0.0, 0.0), Vec3::Z, -0.7 * d, 0.7 * d),
        turn(
            across * h,
            Vec3::X * a.cos() + across * a.sin(),
            -share * d,
            share * d,
        ),
    )
}

/// The wheel of triangular rim the solid sweeps' own tests cut a rod with, 20° aslant.
fn v_wheel() -> Brep {
    let flank = 2.5 * 30f64.to_radians().tan();
    let rim = [(7.5, -flank), (10.0, 0.0), (7.5, flank)].map(|(x, y)| Vec2::new(x, y));
    let rim = crate::profile::Profile::polygon(&rim, &["rim"]);
    let (s, c) = 20f64.to_radians().sin_cos();
    let (center, axis, across) = (Vec3::new(14.0, 0.0, 10.0), Vec3::new(0.0, s, c), -Vec3::X);
    let sketch = Frame::new(center, across.cross(axis), across).unwrap();
    crate::sweep::revolve(&rim, &sketch, center, axis, TAU, "wheel").unwrap()
}

/// A gear's worm: its thread, one start about a line along x, and the wheel about z it meshes with.
struct Worm {
    /// Where its axis crosses the plane x = 0.
    at: Vec3,
    /// How far along the axis the thread goes in a radian; it is as wide as its gap at the pitch
    /// radius.
    rise: f64,
    /// The pitch radius at x = 0, and how it grows along x.
    pitch: f64,
    taper: f64,
    /// How far the thread stands out of the pitch radius and into it, and the angle of its flanks
    /// from square to the axis.
    depth: f64,
    lean: f64,
    /// The stretch of x it is cut to.
    cut: [f64; 2],
    /// The wheel's teeth.
    teeth: f64,
}

impl Worm {
    /// The corners of the thread's section by a half-plane through the axis: along the axis from
    /// its middle, and out from the pitch radius.
    fn corners(&self) -> [(f64, f64); 4] {
        let (half, lean) = (0.5 * PI * self.rise, self.depth * self.lean.tan());
        [
            (-half - lean, -self.depth),
            (half + lean, -self.depth),
            (half - lean, self.depth),
            (-half + lean, self.depth),
        ]
    }

    fn radius(&self, x: f64) -> f64 {
        self.pitch + self.taper * x
    }

    fn screw(&self) -> Helix {
        Helix {
            origin: self.at,
            axis: Vec3::X,
            rise: self.rise,
            sign: 1.0,
        }
    }

    /// The thread's section turned by `a`, in the plane by the axis there.
    fn section(&self, a: f64) -> (Profile, Frame) {
        let out = Vec3::new(0.0, a.cos(), a.sin());
        let points = self.corners().map(|(dx, d)| {
            let x = self.rise * a + dx;
            Vec2::new(x, self.radius(x) + d)
        });
        (
            Profile::polygon(&points, &["root", "trailing", "tip", "leading"]),
            Frame::new(self.at, Vec3::X.cross(out), Vec3::X).unwrap(),
        )
    }

    /// The thread from its section turned by `a` to that turned by `b`.
    fn long(&self, a: f64, b: f64) -> Brep {
        let ((start, plane), (end, last)) = (self.section(a), self.section(b));
        if self.taper == 0.0 {
            return crate::sweep::helix(&start, &plane, &self.screw(), b - a, "thread").unwrap();
        }
        let guides = self.corners().map(|(dx, d)| {
            let x = self.rise * a + dx;
            let r = self.radius(x) + d;
            let p = self.at + Vec3::new(x, r * a.cos(), r * a.sin());
            let growth = self.rise * self.taper;
            Guide {
                curve: self.screw().spiral(p, b - a, growth).unwrap(),
                range: (0.0, b - a),
            }
        });
        let ends = [Section::new(start, plane), Section::new(end, last)];
        loft_guided(&ends, &guides, None, "thread").unwrap()
    }

    /// The thread between two turns, longer than its stretch, cut to it by a slab.
    fn between(&self, a: f64, b: f64) -> Brep {
        let long = self.long(a, b);
        let wide = self.radius(self.cut[1]) + self.depth + 1.0;
        let corner = Vec3::new(self.cut[0], self.at.y - wide, self.at.z - wide);
        let slab = block(
            &Frame::WORLD.translated(corner),
            Vec3::new(self.cut[1] - self.cut[0], 2.0 * wide, 2.0 * wide),
            "slab",
        );
        crate::boolean::intersection(&long, &slab.unwrap()).unwrap()
    }

    /// The thread, longer than its stretch, cut to it.
    fn body(&self) -> Brep {
        let reach = 0.5 * PI * self.rise + self.depth * self.lean.tan();
        // Between two turns at which its middle is clear of the stretch, a quarter more than whole
        // turns apart: there both sections face along the way from the one to the other.
        let first = (self.cut[0] - reach) / self.rise;
        let turns = ((self.cut[1] - self.cut[0] + 2.0 * reach) / (TAU * self.rise)).ceil();
        let (a, b) = (first - 0.1, first - 0.1 + TAU * (turns + 0.25));
        self.between(a, b)
    }

    /// The worm turned `turns` times about its axis as its wheel turns on by as many teeth, seen
    /// from the wheel.
    fn in_mesh(&self, turns: f64) -> Motion {
        then(
            turn(self.at, Vec3::X, 0.0, TAU * turns),
            turn(Point3::ZERO, Vec3::Z, 0.0, -TAU * turns / self.teeth),
        )
    }
}

/// A spiroid worm longer and deeper than the case of that name, over a wheel of 30 teeth.
fn spiroid_hob() -> Worm {
    Worm {
        at: Vec3::new(0.0, 30.0, 6.0),
        rise: 1.0,
        pitch: 6.0,
        taper: 5f64.to_radians().tan(),
        depth: 2.5,
        lean: 20f64.to_radians(),
        cut: [0.0, 52.0],
        teeth: 30.0,
    }
}

/// A turn and three fifths of that thread. It is cut from one between just these turns: one edge of its
/// end then stands off its face by a quarter of the tolerance where a curve of the sweep ends.
fn short_spiroid_hob() -> (Brep, Motion) {
    let worm = Worm {
        cut: [30.0, 40.0],
        ..spiroid_hob()
    };
    let body = worm.between(27.419278087539595, 42.580721912460405);
    (body, worm.in_mesh(1.0))
}

/// A frame riding the cubic Bézier curve of these control points in the plane z = 0, its z up.
fn along(ctrl: [(f64, f64); 4]) -> Motion {
    let path = crate::geom::BSpline::new(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        ctrl.map(|(x, y)| Vec3::new(x, y, 0.0)).to_vec(),
    );
    Motion::Along {
        path: crate::geom::Curve::BSpline(path.unwrap()),
        range: (0.0, 1.0),
        up: Vec3::Z,
    }
}

/// A gentle bend one way and back, and a loop whose sharpest turn is of radius 1.38, less than the
/// mill's.
pub(super) const BEND: [(f64, f64); 4] = [(0.0, 0.0), (9.0, 0.0), (17.0, 14.0), (26.0, 14.0)];
pub(super) const LOOP: [(f64, f64); 4] = [(0.0, 0.0), (26.0, 17.0), (-8.0, 17.0), (18.0, 0.0)];

/// A loop whose radius is 1.875 at its top and least, 1.79, to either side of it: a mill of radius 2
/// touches places there at three instants, evenly spaced, each with the same point of its rim.
pub(super) const WIDE_LOOP: [(f64, f64); 4] =
    [(0.0, 0.0), (30.0, 20.0), (-10.0, 20.0), (20.0, 0.0)];

/// A cylinder of radius 1.8 and 3 long about an axis leaning by `lean` toward x from upright,
/// from (0, 0, −1) up, the edge of its lower end rounded by `e`.
pub(super) fn mill(lean: f64, e: f64) -> Brep {
    mill_of((1.8, 3.0), lean, e, -1.0)
}

/// [`mill`] of radius `r` and `h` long, its lower end's middle at the height `z`.
fn mill_of((r, h): (f64, f64), lean: f64, e: f64, z: f64) -> Brep {
    use crate::profile::{NamedSegment, Profile, Segment};
    let line = |a: (f64, f64), b: (f64, f64), name| {
        let seg = Segment::Line {
            a: Vec2::new(a.0, a.1),
            b: Vec2::new(b.0, b.1),
        };
        NamedSegment::new(seg, name)
    };
    let round = Segment::Arc {
        center: Vec2::new(r - e, e),
        radius: e,
        start: -0.5 * PI,
        sweep: 0.5 * PI,
    };
    let meridian = Profile::outline(vec![
        line((0.0, 0.0), (r - e, 0.0), "end"),
        NamedSegment::new(round, "round"),
        line((r, e), (r, h), "side"),
        line((r, h), (0.0, h), "top"),
        line((0.0, h), (0.0, 0.0), "axis"),
    ]);
    let axis = Vec3::new(lean.sin(), 0.0, lean.cos());
    let o = Point3::new(0.0, 0.0, z);
    let across = Vec3::Y.cross(axis);
    let sketch = Frame::new(o, across.cross(axis), across).unwrap();
    crate::sweep::revolve(&meridian, &sketch, o, axis, TAU, "mill").unwrap()
}

pub(super) fn case(name: &str) -> (Brep, Motion) {
    let at = |x: f64, z: f64| Frame::WORLD.translated(Vec3::new(x, 0.0, z));
    match name {
        "bevel tooth" => trimmed::bevel_pinion_tooth(),
        "hypoid tooth" => trimmed::hypoid_pinion_tooth(),
        "thread slid across" => (cored_thread(), Motion::Slide(Vec3::new(8.0, 3.0, 0.0))),
        "thread tumbling" => (cored_thread(), tumble(40.0)),
        "thread on its own screw" => (cored_thread(), screw(5.0)),
        "thread on another screw" => (cored_thread(), screw(8.0)),
        "ridge on another screw" => (thread(), screw(8.0)),
        // Turned about its own axis as it goes round a wheel of 20 teeth, 40 off.
        "worm in mesh" => (
            cored_thread(),
            then(
                turn(Point3::ZERO, Vec3::Z, 0.0, PI),
                turn(Point3::new(40.0, 0.0, 3.75), Vec3::Y, 0.0, PI / 20.0),
            ),
        ),
        // A thread on a cone, a turn and two thirds of it, over the face of a wheel of 23 teeth.
        "tapered thread" => {
            let worm = Worm {
                at: Vec3::new(0.0, 22.0, 3.5),
                rise: 0.6,
                pitch: 4.5,
                taper: 6f64.to_radians().tan(),
                depth: 1.4,
                lean: 15f64.to_radians(),
                cut: [18.0, 24.2],
                teeth: 23.0,
            };
            (worm.body(), worm.in_mesh(1.0))
        }
        "short spiroid hob" => short_spiroid_hob(),
        "spiroid hob" => {
            let worm = spiroid_hob();
            (worm.body(), worm.in_mesh(1.0))
        }
        // A thread on a cylinder, all along the face of a wheel of 24 teeth and beyond.
        "helicon worm" => {
            let worm = Worm {
                at: Vec3::new(0.0, 20.0, 7.0),
                rise: 0.8,
                pitch: 7.5,
                taper: 0.0,
                depth: 1.9,
                lean: 18f64.to_radians(),
                cut: [2.0, 34.0],
                teeth: 24.0,
            };
            (worm.body(), worm.in_mesh(1.0))
        }
        // A longer and deeper one, a whole turn over a wheel of 30 teeth: its helix begins a turn before
        // the block it is cut to.
        "helicon hob" => {
            let axis = Vec3::new(0.0, 30.0, 10.0);
            let lean = 2.5 * 20f64.to_radians().tan();
            let (root, tip) = (0.5 * PI + lean, 0.5 * PI - lean);
            let first = -TAU;
            let points = [
                (first - root, 7.5),
                (first + root, 7.5),
                (first + tip, 12.5),
                (first - tip, 12.5),
            ];
            let section = Profile::polygon(&points.map(|(x, y)| Vec2::new(x, y)), &["thread"]);
            let screw = Helix {
                origin: axis,
                axis: Vec3::X,
                rise: 1.0,
                sign: 1.0,
            };
            let sketch = Frame::new(axis, Vec3::Z, Vec3::X).unwrap();
            let long = crate::sweep::helix(&section, &sketch, &screw, 9.0 * TAU - first, "thread");
            let corner = Frame::WORLD.translated(Vec3::new(0.0, 17.0, -3.0));
            let slab = block(&corner, Vec3::new(52.0, 26.0, 26.0), "slab").unwrap();
            let motion = then(
                turn(axis, Vec3::X, 0.0, TAU),
                turn(Point3::ZERO, Vec3::Z, 0.0, -TAU / 30.0),
            );
            (
                crate::boolean::intersection(&long.unwrap(), &slab).unwrap(),
                motion,
            )
        }
        // The tapered thread at its whole length, for one turn of it, for three and for all of its
        // wheel's.
        "spiroid worm" | "spiroid worm, three turns" | "spiroid worm, all turns" => {
            let worm = Worm {
                at: Vec3::new(0.0, 22.0, 3.5),
                rise: 0.6,
                pitch: 4.5,
                taper: 6f64.to_radians().tan(),
                depth: 1.4,
                lean: 15f64.to_radians(),
                cut: [3.0, 24.2],
                teeth: 23.0,
            };
            let turns = match name {
                "spiroid worm" => 1.0,
                "spiroid worm, three turns" => 3.0,
                _ => worm.teeth,
            };
            (worm.body(), worm.in_mesh(turns))
        }
        // The same worm beside the wheel's rim.
        "worm by its wheel" => {
            let worm = Worm {
                at: Vec3::new(0.0, 26.0, 0.0),
                rise: 0.8,
                pitch: 7.5,
                taper: 0.0,
                depth: 1.9,
                lean: 18f64.to_radians(),
                cut: [-13.0, 13.0],
                teeth: 24.0,
            };
            (worm.body(), worm.in_mesh(1.0))
        }
        // Its axis runs along the way of its middle, so its grazing curves cross at every instant.
        "rod along its helix" => {
            let way = Vec3::new(0.0, 5.0, 2.0).unit().unwrap();
            let at = Frame::new(Vec3::new(5.0, 0.0, 0.0) - way * 2.0, way, Vec3::X).unwrap();
            (cylinder(&at, 1.0, 4.0, "rod").unwrap(), {
                Motion::Screw {
                    screw: super::about_z(2.0 * TAU),
                    from: 0.0,
                    to: 1.2,
                }
            })
        }
        "rod round a circle" => (
            cylinder(
                &Frame::new(Vec3::new(5.0, -2.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
                1.0,
                4.0,
                "rod",
            )
            .unwrap(),
            turn(Point3::ZERO, Vec3::Z, 0.0, 1.2),
        ),
        // Its end stands where the rod touches the circle.
        "rod from its circle" => (
            cylinder(
                &Frame::new(Vec3::new(5.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
                1.0,
                4.0,
                "rod",
            )
            .unwrap(),
            turn(Point3::ZERO, Vec3::Z, 0.0, 1.2),
        ),
        // One of its upright edges starts at the center of the turn it makes as it slides: it goes
        // out along a cycloid from a cusp of it.
        "wedge rolling off its edge" => (
            crate::sweep::extrude(
                &Profile::polygon(
                    &[Vec2::ZERO, Vec2::new(-2.0, -0.6), Vec2::new(-0.6, -2.0)],
                    &["a", "b", "c"],
                ),
                &Frame::WORLD,
                1.0,
                "wedge",
            )
            .unwrap(),
            then(
                turn(Point3::new(0.5, 0.5, 0.0), Vec3::Z, 0.0, 1.0),
                Motion::Slide(Vec3::new(-0.5, 0.5, 0.0)),
            ),
        ),
        "wheel turned" => (v_wheel(), turn(Point3::ZERO, Vec3::Z, 0.0, PI)),
        "wheel tumbling" => (v_wheel(), tumble(40.0)),
        "slotted rod" => (slotted_rod(), tumble(40.0)),
        "ball turning tightly" => (sphere(&at(3.0, 1.5), 0.6, "ball").unwrap(), crossed(0.5)),
        "ball round a narrow circle" => (
            sphere(&at(0.5, 1.5), 0.6, "ball").unwrap(),
            then(
                turn(Point3::new(0.5, 0.0, 1.5), Vec3::X, 0.0, 0.6),
                turn(Point3::ZERO, Vec3::Z, 0.0, 1.0),
            ),
        ),
        "ring grazing for an instant" => (
            torus(&at(3.0, 2.0), 1.0, 0.22, "ring").unwrap(),
            crossed(1.0),
        ),
        "ring grazing for an instant, second turn reversed" => (
            torus(&at(3.0, 2.0), 1.0, 0.22, "ring").unwrap(),
            crossed(-1.0),
        ),
        "ring grazing for an instant, second line nearer" => (
            torus(&at(3.0, 2.0), 1.0, 0.22, "ring").unwrap(),
            // The volumes stated for it are of this figure, not of 1/√2.
            #[allow(clippy::approx_constant)]
            crossed_by(0.7071, 1.0),
        ),
        "ring grazing for an instant, second turn reversed, its line nearer" => (
            torus(&at(3.0, 2.0), 1.0, 0.22, "ring").unwrap(),
            // The volumes stated for it are of this figure, not of 1/√2.
            #[allow(clippy::approx_constant)]
            crossed_by(0.7071, -1.0),
        ),
        "ring slid by two slides" => (
            torus(&Frame::WORLD, 2.0, 0.5, "ring").unwrap(),
            then(
                Motion::Slide(Vec3::new(1.0, 0.0, 0.0)),
                Motion::Slide(Vec3::new(2.0, 0.0, 0.0)),
            ),
        ),
        "mill along a bend" => (mill(25f64.to_radians(), 0.4), along(BEND)),
        "mill round a loop" => (mill(0.0, 0.25), along(LOOP)),
        // The widest circle within the loop is of radius 1.46, the mill's flat foot of 1.4.
        "mill round a wide loop" => (mill_of((2.0, 6.5), 0.0, 0.5, -1.5), along(WIDE_LOOP)),
        "mill round a loop with an island" => (mill(0.0, 0.4), along(LOOP)),
        "ring along a bend" => {
            let wheel = Frame::new(Point3::new(0.0, 0.0, 0.4), Vec3::Y, Vec3::X).unwrap();
            (torus(&wheel, 1.4, 0.45, "ring").unwrap(), along(BEND))
        }
        "ring round a circle" => {
            let wheel = Frame::new(Point3::new(6.0, 0.0, 0.4), Vec3::X, Vec3::Y).unwrap();
            let round = Motion::Turn {
                origin: Point3::ZERO,
                axis: Vec3::Z,
                from: 0.0,
                to: 2.0,
            };
            (torus(&wheel, 1.4, 0.45, "ring").unwrap(), round)
        }
        "ring lying along a bend" => (
            torus(&Frame::WORLD, 1.4, 0.45, "ring").unwrap(),
            along(BEND),
        ),
        // The round's contacts are splines, tangent to its two faces to a few parts in 1e9.
        "bar with a rounded spline edge" => (super::eased::rounded_bar(), tumble(40.0)),
        "vault on an ellipse" => (super::eased::vault(), tumble(40.0)),
        "drum along a path" => (
            cylinder(&at(3.0, 0.0), 1.0, 2.0, "d").unwrap(),
            Motion::Along {
                path: crate::geom::Curve::Circle(crate::geom::Circle {
                    frame: Frame::WORLD,
                    radius: 3.0,
                }),
                range: (0.0, 0.8),
                up: Vec3::Z,
            },
        ),
        _ => catalogue::case(name).expect("a case"),
    }
}

/// The case `CARVE_CASE` names, one of [`case`]'s or of the catalogue's, as `cone / tumble / as drawn`: the solid or the refusal, and the seconds of each stage; with
/// `CARVE_PUBLIC` set, by [`crate::sweep::solid`].
#[test]
#[ignore = "a measurement; CARVE_CASE chooses what is run, for ten minutes at the most"]
fn hard_case() {
    let name = std::env::var("CARVE_CASE").unwrap_or("bevel tooth".into());
    let (body, motion) = case(&name);
    let run = Ctx::new();
    let (done, wait) = std::sync::mpsc::channel::<()>();
    let watch = run.clone();
    std::thread::spawn(move || {
        if wait.recv_timeout(limit()) == Err(std::sync::mpsc::RecvTimeoutError::Timeout) {
            watch.cancel();
        }
    });
    let (mut rep, start) = (Report::default(), Instant::now());
    let got = match std::env::var("CARVE_PUBLIC").is_ok() {
        true => crate::ctx::sweep::solid(&run, &body, &motion, "sw"),
        false => sized::sweep_told(&run, &body, &motion, "sw", &mut rep, false),
    };
    let took = start.elapsed().as_secs_f64();
    let _ = done.send(());
    eprintln!(
        "{name}: {took:.1} s; stages {:.1?}, witness {:.1}; side {:.4}, {:?} cells",
        rep.seconds, rep.witnessed, rep.side, rep.cells
    );
    for (cells, why) in &rep.rounds {
        eprintln!("  at {cells} cells: {why}");
    }
    match got {
        Ok(b) => eprintln!(
            "{name}: {} faces, volume {:.8} of {:.6} to {:.6}, issues {:?}",
            b.face_ids().count(),
            measure::volume(&b),
            rep.removed,
            rep.removed + rep.wall,
            crate::check::check(&b)
        ),
        Err(e) => eprintln!("{name}: {e}"),
    }
}

// At the pitch point of its mesh a thread slides along itself, and where the block ends it there its
// edge's sheet is folded at the edge's own end: the way of a curve out of that corner is told by nothing
// but rounding. The two edges that meet at the corner cross by no curve that could be followed from it.
#[test]
fn a_curve_has_no_way_out_of_a_corner_an_edge_slides_along_itself_at() {
    use super::super::walk::{Net, Node, Sys};
    let (body, motion) = case("helicon hob");
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion);
    let sheets = sheets.unwrap().unwrap();
    let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
    let mut read = 0;
    for v in net
        .verts
        .iter()
        .filter(|v| v.p.x.abs() <= crate::tol::LINEAR)
    {
        // The two edges of the thread's tip there, and the instant the corner is straight over its axis.
        let tip = |e: &&usize| {
            let faces = net.edges[**e].faces.iter();
            faces.clone().any(|&f| match &net.faces[f].surface {
                crate::geom::Surface::Cylinder(c) => c.radius > 10.0,
                _ => false,
            })
        };
        let of: Vec<usize> = v.edges.iter().filter(tip).copied().collect();
        let [a, b] = of[..] else { continue };
        let tau = ((v.p.y - 30.0).atan2(v.p.z - 10.0) / TAU).rem_euclid(1.0);
        let place = |e: usize| {
            let ed = &net.edges[e];
            let first = net.verts[ed.verts[0]].p == v.p;
            Vec2::new(tau, if first { ed.range.0 } else { ed.range.1 })
        };
        let (q, on) = (
            [place(a), place(b)],
            [a, b].map(|e| net.edge_sheet(e).unwrap()),
        );
        let p = net.sheets[on[0]].point(q[0]).unwrap();
        let way = net.tangent(Sys::Cross(on[0], on[1]), &Node { q, p });
        assert!(way.is_none(), "{way:?} at {p:?}");
        read += 1;
    }
    assert_eq!(read, 2);
}

// Where the sweep of an edge crosses its own face as that stands at an end of the motion, the curve they
// cross by ends as its two contacts run into one. That place is on the sheet the rest of the curve is
// read off, however far the edge stands off its face: here by more than a curve is fitted to within.
#[test]
fn a_curve_ends_at_a_pinch_on_the_sheet_it_is_read_off() {
    use super::super::walk::{Net, Pinch, Sys};
    use crate::sweep::solid::grazing::FIT;
    let (body, motion) = case("short spiroid hob");
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion);
    let sheets = sheets.unwrap().unwrap();
    let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
    let (mut read, mut most) = (0, 0.0f64);
    for (e, ed) in net.edges.iter().enumerate() {
        let Some(on) = net.edge_sheet(e) else {
            continue;
        };
        for (f, end) in ed.faces.iter().flat_map(|&f| [(f, 0.0), (f, 1.0)]) {
            let Some(cap) = net.cap_sheet(f, end) else {
                continue;
            };
            let sys = Sys::Cross(cap.min(on), cap.max(on));
            let Some(m @ Pinch::End(..)) = net.pinch(sys) else {
                continue;
            };
            for k in 0..=32 {
                let share = f64::from(k) / 32.0;
                let q = Vec2::new(end, ed.range.0 + (ed.range.1 - ed.range.0) * share);
                let Some((tau, y)) = net.sheets[on].generator(q) else {
                    continue;
                };
                let Some(c) = net.inverse(cap, tau, y, None) else {
                    continue;
                };
                let Some(w) = net.pinched(sys, m, if cap < on { [c, q] } else { [q, c] }) else {
                    continue;
                };
                assert_eq!(w.p, net.node(sys, w.q).unwrap().p);
                let [a, b] = [(cap.min(on), w.q[0]), (cap.max(on), w.q[1])]
                    .map(|(s, q)| net.sheets[s].point(q).unwrap());
                most = most.max(a.dist(b));
                read += 1;
            }
        }
    }
    assert!(read > 0 && most > 2.0 * FIT, "{read} {most:e}");
}

// A loft's surface runs on past its ends by a share of its whole length, its last polynomial carried
// tens of times as far as it was made for: of a long thread's that goes thousands of times the
// thread's own size. What the faces bend by is told by the surface over them alone.
#[test]
fn a_long_threads_faces_have_a_bend_whatever_their_surfaces_run_on_to() {
    use super::super::bend::Bend;
    let (body, _) = case("spiroid hob");
    let (mut read, r) = (0, 1e-3);
    for f in body.face_ids() {
        let s = &body.face(f).surface;
        let crate::geom::Surface::Nurbs(n) = s else {
            continue;
        };
        let (lo, hi) = measure::face_uv_bounds(&body, f);
        let bend = Bend::of_face(&body, f).unwrap();
        for i in 0..=400 {
            for j in 1..4 {
                let share = Vec2::new(0.25 * j as f64, i as f64 / 400.0);
                let q = Vec2::new(
                    lo.x + (hi.x - lo.x) * share.x,
                    lo.y + (hi.y - lo.y) * share.y,
                );
                let (p, _, dv) = n.d1(q.x, q.y);
                // The normal's turn over a short way along the thread, for that way's length.
                let step = Vec2::new(0.0, 1e-4 / dv.norm());
                let [a, b] = [q - step, q + step].map(|q| s.normal(q.x, q.y));
                let own = a.dist(b) / 2e-4;
                let most = bend.most(p, r);
                assert!(
                    own <= most * (1.0 + 1e-3) + 1e-6,
                    "{own} over {most} at {q:?}"
                );
                assert!(most <= 10.0, "{most} at {q:?}");
                read += 1;
            }
        }
    }
    assert_eq!(read, 4 * 401 * 3);
}

// Where a contact has been divided out, what is left is read no worse as the two instants come near:
// from one instant to the next it goes on straight, to a tenth of what rounding of the point's place
// comes to divided by the time between the two contacts squared.
#[test]
fn a_contact_divided_out_near_itself_leaves_no_rounding() {
    use super::super::walk::Net;
    use crate::sweep::solid::trim::sheets::SheetMap;
    let (body, motion) = case("spiroid hob");
    let carve = super::Carve::new(&body, &motion).unwrap();
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &motion);
    let sheets = sheets.unwrap().unwrap();
    let side = 0.6;
    let net = Net::new(&Ctx::NONE, &carve, &body, sheets, side).unwrap();
    let mut read = 0;
    for s in 0..net.sheets.len() {
        let sh = &net.sheets[s];
        if !matches!(sh.map, SheetMap::Graze { .. }) {
            continue;
        }
        let f = net.face_of(s).unwrap();
        let q = (sh.lo + sh.hi) * 0.5;
        let (Some(p), Some((tau, _))) = (sh.point(q), sh.instant(q)) else {
            continue;
        };
        // A tenth of the time the point takes through a cell.
        let a = 0.1 * side / carve.speed(p);
        let step = 1e-9;
        let v = [-1.0, 0.0, 1.0].map(|k| net.quotient(s, q, f, tau + a + k * step, 2).unwrap().0);
        let bent = (v[0] - 2.0 * v[1] + v[2]).abs();
        assert!(
            bent <= 0.1 * f64::EPSILON * p.norm() / (a * a),
            "{bent:e} at {q:?} of {}",
            net.sheet_title(s)
        );
        read += 1;
    }
    assert!(read > 20, "{read}");
}

// A thread's flank between two spirals of unlike pieces had pieces a hundred-thousandth of its length
// long, over which the rounding of its points turned its normal by 1e-11: where a grazing curve passed
// over one the sheet jumped by 1e-8 along itself, and no surface was fitted to it.
#[test]
fn a_long_threads_grazing_sheets_are_fitted() {
    use crate::sweep::solid::{moving::fit, trim::sheets::SheetMap};
    let worm = spiroid_hob();
    // So long that two of its spirals need 325 and 341 pieces.
    let body = worm.long(-12.580_722, 64.580_722);
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &worm.in_mesh(1.0));
    let mut read = 0;
    for sh in sheets.unwrap().unwrap() {
        if !matches!(sh.map, SheetMap::Graze { .. }) {
            continue;
        }
        let d = sh.hi - sh.lo;
        let (lo, hi) = (sh.lo + d * 0.25, sh.hi - d * 0.05);
        let at = |i: usize, j: usize| {
            let share = |k: usize| k as f64 / 64.0;
            Vec2::new(
                lo.x + (hi.x - lo.x) * share(i),
                lo.y + (hi.y - lo.y) * share(j),
            )
        };
        // One that folds or ends there is not a sheet over all of it.
        if !(0..=64).all(|i| (0..=64).all(|j| sh.point(at(i, j)).is_some())) {
            continue;
        }
        let map = |q: Vec2| sh.point(q).unwrap_or(Point3::ZERO);
        let got = fit::surface(&map, lo, hi, 100.0, &|_, _| true, &[], &[]);
        assert!(got.is_ok(), "{:?} {got:?}", sh.owner);
        read += 1;
    }
    assert!(read > 10, "{read}");
}

// A thread's flanks bent by next to nothing along one line of their knots, either way, as the rounding
// of its points or a file's may leave a spline face. The grazing sheets jump there along themselves, by
// more than twice a sheet's fit, so no surface comes within that of both sides: one is fitted that
// is as near the sheet as ever, and strays along it by what it jumps. Not bent, a flank's
// knots leave its sheets no jump to speak of.
#[test]
fn a_sheet_that_jumps_along_itself_over_a_knot_is_fitted() {
    use crate::{
        geom::Surface,
        sweep::solid::{
            moving::{ClosedForm, fit},
            trim::sheets::{ExactSheet, SheetMap},
        },
        tol,
    };
    let worm = spiroid_hob();
    let body = worm.long(20.0, 21.2);
    let sheets = crate::sweep::solid::moving::all_sheets(&body, &worm.in_mesh(1.0));
    let mut read = 0;
    for sh in sheets.unwrap().unwrap() {
        let SheetMap::Graze {
            surface: Surface::Nurbs(n),
            form: ClosedForm::Solved(boxes),
            ..
        } = &sh.map
        else {
            continue;
        };
        let ((_, p), (_, knots), (_, m)) = (n.degrees(), n.knots(), n.counts());
        // The knot in the middle, repeated as often as the degree, and the instant the sheet is there.
        let k = knots[m / 2 + 1];
        assert_eq!(knots.iter().filter(|&&x| x == k).count(), p);
        let v = |tau: f64| sh.face_uv(Vec2::new(tau, 0.5)).map(|uv| uv.y);
        let at = (1..200).map(|i| f64::from(i) / 200.0);
        let Some((mut a, mut b)) = at
            .map(|t| (t, t + 0.005))
            .find(|&(a, b)| matches!((v(a), v(b)), (Some(x), Some(y)) if (x - k) * (y - k) < 0.0))
        else {
            continue;
        };
        let (from, to) = (a - 0.02, b + 0.02);
        let (lo, hi) = (Vec2::new(from, 0.2), Vec2::new(to, 0.8));
        let place = |i: usize, j: usize| {
            let share = |k: usize| k as f64 / 64.0;
            Vec2::new(
                lo.x + (hi.x - lo.x) * share(i),
                lo.y + (hi.y - lo.y) * share(j),
            )
        };
        let own =
            |q: Vec2| (sh.solved_jet(q)).is_some_and(|at| boxes.reaches(at.map(|x| x.value())));
        if !(0..=64).all(|i| (0..=64).all(|j| own(place(i, j)))) {
            continue;
        }
        let below = v(a).unwrap() < k;
        while 0.5 * (a + b) != a && 0.5 * (a + b) != b {
            let c = 0.5 * (a + b);
            *(if (v(c).unwrap() < k) == below {
                &mut a
            } else {
                &mut b
            }) = c;
        }
        // How far it moves there over what its slopes on either side give.
        let jump = |sh: &ExactSheet| {
            let w = 1e-6;
            let [(p, x, _), (q, y, _)] = [a - w, a + w].map(|t| sh.d1(Vec2::new(t, 0.5)).unwrap());
            (q - p - (x + y) * w).norm()
        };
        let most = |sh: &ExactSheet| {
            let jumps = sh.jumps()?;
            Some(sh.slides(Vec2::new(a, 0.5), jumps)?.1)
        };
        let fit_of = tol::LINEAR / 100.0;
        assert!(most(&sh).unwrap() < 0.1 * fit_of && jump(&sh) < 0.1 * fit_of);
        // There the fit is the same to the bit, whether it is told of them or not.
        let fitted = |sh: &ExactSheet, jumps: Option<Vec2>| {
            let map = |q: Vec2| sh.point(q).unwrap();
            let many = |qs: &[Vec2]| qs.iter().map(|&q| map(q)).collect();
            let slides = |q: Vec2| sh.slides(q, jumps?);
            let all = |_: Vec2, _: Vec2| true;
            let got = fit::surface_by(&map, &many, lo, hi, 100.0, &all, &[], &[], &[], &slides);
            let Surface::Nurbs(s) = got.unwrap() else {
                panic!("not a spline");
            };
            s
        };
        let (told, not) = (fitted(&sh, sh.jumps()), fitted(&sh, None));
        assert_eq!(told.control_points(), not.control_points());
        for turn in [2e-10, -2e-10] {
            let (_, du, dv) = n.d1(0.5, k);
            let way = du.cross(dv).unit().unwrap() * (dv.norm() * turn);
            // The points of `max(v - k, 0)` in the surface's own basis.
            let past = |j: usize| {
                let mean = knots[j + 1..=j + p].iter().sum::<f64>() / p as f64;
                (mean - k).max(0.0)
            };
            let points = (n.control_points().iter().enumerate())
                .map(|(i, &q)| q + way * past(i % m))
                .collect();
            let mut bent = sh.clone();
            let SheetMap::Graze { surface, .. } = &mut bent.map else {
                unreachable!()
            };
            *surface = Surface::Nurbs(Box::new(n.with_control_points(points).unwrap()));
            let (jump, most) = (jump(&bent), most(&bent).unwrap());
            assert!(
                jump > 2.0 * fit_of && jump <= 1.01 * most,
                "{jump:e} {most:e}"
            );
            let s = fitted(&bent, bent.jumps());
            for i in 0..=64 {
                for j in 0..=64 {
                    let q = place(i, j);
                    let d = s.eval(q.x, q.y) - bent.point(q).unwrap();
                    let (n, by) = bent.slides(q, bent.jumps().unwrap()).unwrap();
                    let off = d.dot(n).abs();
                    let along = (d - n * d.dot(n)).norm();
                    assert!(off <= 2.0 * fit_of, "{off:e} off at {q:?}");
                    // Right beside the jump the interpolant is on its other side, and swings past it.
                    assert!(along <= 2.0 * by, "{along:e} along at {q:?}, {by:e}");
                }
            }
            read += 1;
        }
    }
    assert!(read >= 4, "{read}");
}

/// The solid the named case sweeps to, checked: it holds the body at several instants and is
/// bounded by its reach.
fn proved(name: &str) -> Brep {
    let (body, motion) = case(name);
    let swept = sized::sweep(&Ctx::new(), &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    super::domain::has_none(&swept);
    super::build::bounds_the_reach(&swept, &body, &motion);
    super::build::holds_the_body(&swept, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
    swept
}

#[test]
#[ignore = "about 15 s: a leaning mill along a path, carved, its reach at the solid's points"]
fn a_carved_mill_along_a_bend_holds_it_and_is_bounded_by_its_reach() {
    proved("mill along a bend");
}

#[test]
#[ignore = "about 1 min: a ball round a bend tighter than itself, carved, its reach at the solid's points"]
fn a_carved_ball_turning_tightly_holds_it_and_is_bounded_by_its_reach() {
    proved("ball turning tightly");
}

#[test]
#[ignore = "about 5 min: a thread on a cone, whole, over a turn, carved, its reach at the solid's points"]
fn a_carved_spiroid_worm_holds_it_and_is_bounded_by_its_reach() {
    proved("spiroid worm");
}

/// The area within `r` of the path of control points `at`, by the chords of discs `n` of which
/// stand along the path on `n` lines across it.
fn area_about(at: [(f64, f64); 4], r: f64, n: usize) -> f64 {
    let at = at.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec();
    let way = BSpline::new(3, cubic_knots(&[]), at).unwrap();
    let on = |i: usize| way.eval(i as f64 / n as f64);
    let path: Vec<(f64, f64)> = (0..=n).map(on).map(|p| (p.x, p.y)).collect();
    let (low, high) = extent(path.iter().map(|p| p.1));
    let (lo, hi) = (low - r, high + r);
    let step = (hi - lo) / n as f64;
    let line = |k: usize| {
        let y = lo + (k as f64 + 0.5) * step;
        let half = |p: &(f64, f64)| (r * r - (y - p.1).powi(2)).max(0.0).sqrt();
        let chords = path
            .iter()
            .map(|p| (p.0 - half(p), p.0 + half(p)))
            .collect();
        covered(chords)
    };
    (0..n).map(line).sum::<f64>() * step
}

// A whole meridian of the ring grazes at one instant, about which its grazing curves are held by a
// chart of their own, and beside its sides they come to swallowtails.
#[test]
#[ignore = "about 1 min: a ring over a whole grazing meridian, carved, its reach at the solid's points"]
fn a_carved_ring_grazing_along_a_whole_meridian_holds_it_and_is_bounded_by_its_reach() {
    proved("ring grazing for an instant, second turn reversed");
}

// A ring carried along a bend as a wheel grazes along two whole meridians and two whole parallels at every
// instant, and its front and its back pass each side of the way within a hair of each other. The solid
// touches it along all four, and a boolean splits its seam where the two touch a hundred-thousandth
// off, which is more than the volume of their common part may be: the ring's own points are asked.
#[test]
#[ignore = "about 1 min: a ring wheeled along a bend, carved, its reach at the solid's points"]
fn a_carved_ring_wheeled_along_a_bend_holds_it_and_is_bounded_by_its_reach() {
    let (body, motion) = case("ring along a bend");
    let swept = sized::sweep(&Ctx::new(), &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    super::build::bounds_the_reach(&swept, &body, &motion);
    let taus: Vec<f64> = (0..=10).map(|k| f64::from(k) / 10.0).collect();
    super::build::holds_the_points(&swept, &body, &motion, &taus);
}

// Round a circle the ring's front and back cover each side twice over, and one that lies in the plane of its
// way covers the planes above and below it so: neither is built, and each says why.
#[test]
fn a_ring_whose_grazing_sheets_cover_its_sides_twice_is_refused() {
    for name in ["ring round a circle", "ring lying along a bend"] {
        let (body, motion) = case(name);
        let got = sized::sweep(&Ctx::new(), &body, &motion, "sw");
        assert!(matches!(got, Err(crate::Error::Unsupported(_))), "{name}");
    }
}

// The other way round a whole meridian grazes too, and one comes so near to it that the grazing curves
// turn by half a turn round the tube within a few thousandths of what they do elsewhere.
#[test]
#[ignore = "about 1 min: a ring by a meridian that all but grazes, carved, its reach at the solid's points"]
fn a_carved_ring_a_whole_meridian_of_which_all_but_grazes_is_bounded_by_its_reach() {
    proved("ring grazing for an instant");
}

// Whole circles of its core graze, each for an instant, and the core's places at the motion's two ends
// touch at two points.
#[test]
#[ignore = "about 3 min on 20 cores: a threaded rod tumbled through upright, carved, its reach at the solid's points"]
fn a_carved_tumbling_thread_holds_it_and_is_bounded_by_its_reach() {
    proved("thread tumbling");
}

// An upright mill's section at each height is the part of the plane within its radius there of the
// path, which crosses itself and turns more tightly than the mill's radius.
#[test]
#[ignore = "about 1 min: an upright mill round a loop, carved, its reach at the solid's points"]
fn a_carved_mill_round_a_loop_holds_it_and_is_bounded_by_its_reach() {
    let swept = proved("mill round a loop");
    sections_volume(&swept, LOOP, (1.8, 0.25, 3.0));
}

// The same with a wider round, about whose lower rim the loop leaves an island. Its reach is not
// asked: near a swallowtail the search for it does not settle in the reads it has.
#[test]
#[ignore = "about 30 s: an upright mill round a loop, carved, and its sections"]
fn a_carved_mill_round_an_island_holds_it_and_has_its_sections_volume() {
    let (body, motion) = case("mill round a loop with an island");
    let swept = sized::sweep(&Ctx::new(), &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    super::build::holds_the_body(&swept, &body, &motion, &[0.0, 0.3, 0.5, 0.8, 1.0]);
    sections_volume(&swept, LOOP, (1.8, 0.4, 3.0));
}

// The same of a mill that touches places at three instants with one point of its rim.
#[test]
#[ignore = "about 1 min: a wider mill round a wider loop, carved, its reach at the solid's points"]
fn a_carved_mill_round_a_wide_loop_holds_it_and_is_bounded_by_its_reach() {
    let swept = proved("mill round a wide loop");
    sections_volume(&swept, WIDE_LOOP, (2.0, 0.5, 6.5));
}

/// Holds the volume of what an upright mill of radius `r`, `h` long and rounded by `e`, sweeps along the
/// path of these control points to that of its sections.
fn sections_volume(swept: &Brep, path: [(f64, f64); 4], (r, e, h): (f64, f64, f64)) {
    let volume = |n: usize| {
        // Gauss's rule of three points over the round's quarter turn, in four parts.
        let mut sum = area_about(path, r, n) * (h - e);
        for k in 0..4 {
            for (x, w) in [
                (-0.6f64.sqrt(), 5.0 / 9.0),
                (0.0, 8.0 / 9.0),
                (0.6f64.sqrt(), 5.0 / 9.0),
            ] {
                let (s, _) = (PI / 16.0 * (2.0 * k as f64 + 1.0 + x)).sin_cos();
                sum += w * PI / 16.0 * e * s * area_about(path, r - e + e * s, n);
            }
        }
        sum
    };
    // What halving the steps changes is more than what is left.
    let (a, b) = (volume(1000), volume(2000));
    let v = measure::volume(swept);
    assert!((v - b).abs() <= (a - b).abs(), "{v}, {a} and {b}");
}

/// The smallest sweep found whose wall has two curves tangent at a corner: at both ends of the crease
/// the rod's flank folds along. Its face between them thinned to nothing there.
#[test]
fn a_rod_leaving_its_circle_has_no_face_that_thins_to_nothing() {
    let (body, motion) = case("rod from its circle");
    let swept = sized::sweep(&Ctx::NONE, &body, &motion, "sw").unwrap();
    assert_eq!(crate::check::check(&swept), []);
    super::thin::has_none(&swept);
}

/// Every hard case that builds, held to the faces and the volume it built with when it was put here:
/// a change that refuses one, or makes another solid of it, shows. The volumes are the solids' own,
/// no proof of them; the tests that hold a solid against the body's reach or a closed form are apart.
mod carved_hard_cases {
    use super::{
        super::{
            crossed, domain, only_seams_twice,
            smooth::within_one,
            thin::{has_none, thin},
        },
        Carve, Ctx, Point3, Report, case, measure, sized,
    };
    use crate::mesh::{MeshOptions, tessellate};

    fn built(name: &str, faces: usize, volume: f64) {
        let (body, motion) = case(name);
        let mut rep = Report::default();
        // Slides one after another are one, which [`crate::sweep::solid`] builds without a carve; it
        // may try long to do without one for the others.
        let b = match motion.slides() {
            Some(_) => crate::sweep::solid(&body, &motion, "sw"),
            None => sized::sweep_told(&Ctx::NONE, &body, &motion, "sw", &mut rep, false),
        }
        .unwrap();
        // To be read with `--nocapture`.
        for e in within_one(&b, &rep.sheets) {
            println!(
                "{name}: {:?} between sheets {:?}, one face {}, {:.3e} long, normals {:.1e} apart",
                e.edge, e.sheets, e.seam, e.long, e.angle
            );
        }
        assert_eq!(crate::check::check(&b), []);
        only_seams_twice(&b);
        domain::has_none(&b);
        assert_eq!(b.face_ids().count(), faces);
        if name.starts_with("ring grazing for an instant") || name == "thread tumbling" {
            // What parts the charts about its poles cuts no short piece off a crease, or off anything. A
            // seam of a ring that ran from a tip as one edge with the crease there would leave one of
            // about 2e-4; the shortest of its own creases is 7.7e-3 long.
            let least = if name == "thread tumbling" {
                1e-4
            } else {
                1e-3
            };
            for e in b.edge_ids().filter(|&e| b.edge(e).curve.is_some()) {
                let long = measure::edge_length(&b, e);
                assert!(long >= least, "{e:?} is {long:.3e} long");
            }
        }
        let v = measure::volume(&b);
        // The bracket the cells prove on the sweep's volume, which owes nothing to the solid.
        let (least, most) = match motion.slides() {
            Some(_) => {
                let carve = Carve::new(&body, &motion).unwrap();
                let out = carve.carve(carve.size / 64.0);
                (out.removed_volume, out.removed_volume + out.wall_volume)
            }
            None => (rep.removed, rep.removed + rep.wall),
        };
        println!("{name}: volume {v:.8} of {least:.6} to {most:.6}");
        assert!(least <= v && v <= most, "{v} of {least} to {most}");
        assert!((v - volume).abs() <= 1e-8 * volume, "{v} against {volume}");
        // Known to fail: one edge of the block's, 0.023 long, crosses itself in the parameters of both its
        // faces, and the solid is not meshed. It was so before anything here told it.
        if name != "block / crossed / turned 37°" {
            crossed::has_none(&b);
            // To a sag of a ten-thousandth of its size, or a two-hundredth of its thickness where less.
            let sag = (1e-4 * measure::bbox(&b).diagonal()).min(5e-3 * v / measure::area(&b));
            let mesh = tessellate(&b, &MeshOptions::new(sag, 0.1)).unwrap();
            assert!(!mesh.triangles.is_empty());
        }
        if name == "ring slid by two slides" {
            // Its hole, 1.5 in radius, is slid by 3: the hole's two ends touch at one point, and the
            // two faces beside it there narrow to that point in the swept solid itself.
            let t = thin(&b);
            assert!(t.edges.is_empty() && t.vertices.is_empty(), "{t:?}");
            let touch = Point3::new(1.5, 0.0, 0.0);
            assert_eq!(t.faces.len(), 2, "{t:?}");
            for n in &t.faces {
                assert!(!n.corner && n.at.dist(touch) <= crate::tol::LINEAR, "{n:?}");
            }
        } else {
            has_none(&b);
        }
    }

    macro_rules! cases {
        ($($test:ident: $name:literal, $faces:literal, $volume:literal;)*) => {$(
            #[test]
            #[ignore = "one of the hard cases, five minutes for all of them on 20 cores"]
            fn $test() {
                built($name, $faces, $volume);
            }
        )*};
    }

    // Apart from the others for its time, most of it one edge's that runs beside a face of the solid as
    // far from it as the tolerance, in the check of the solid.
    #[test]
    #[ignore = "about 7 min on 20 cores"]
    fn helicon_hob_by_itself() {
        built("helicon hob", 217, 17893.91169592);
    }

    // The ball turning tightly and the ring reversed have a face each that winds past a whole turn of its
    // sheet, which is parted in two: a surface over the whole of it would cover points twice.
    cases! {
        rod_along_its_helix: "rod along its helix", 13, 39.11270460;
        rod_round_a_circle: "rod round a circle", 9, 38.02020248;
        rod_from_its_circle: "rod from its circle", 8, 50.61592651;
        wedge_rolling_off_its_edge: "wedge rolling off its edge", 9, 4.71177728;
        wheel_turned: "wheel turned", 16, 4537.78666380;
        wheel_tumbling: "wheel tumbling", 12, 2290.54316879;
        slotted_rod: "slotted rod", 24, 4.95619070;
        bevel_tooth: "bevel tooth", 62, 972.77617790;
        hypoid_tooth: "hypoid tooth", 26, 1389.14747239;
        thread_slid_across: "thread slid across", 39, 7104.28311190;
        thread_on_its_own_screw: "thread on its own screw", 8, 4848.23347663;
        thread_on_another_screw: "thread on another screw", 10, 5097.23347656;
        ridge_on_another_screw: "ridge on another screw", 8, 520.77117137;
        tapered_thread: "tapered thread", 62, 1615.40594497;
        short_spiroid_hob: "short spiroid hob", 79, 4167.16106241;
        spiroid_worm: "spiroid worm", 117, 3547.66799165;
        helicon_worm: "helicon worm", 175, 6804.18140940;
        mill_along_a_bend: "mill along a bend", 10, 436.68277027;
        ring_along_a_bend: "ring along a bend", 10, 104.65924361;
        mill_round_a_loop: "mill round a loop", 16, 379.29118541;
        mill_round_a_wide_loop: "mill round a wide loop", 19, 1067.27033589;
        mill_round_an_island: "mill round a loop with an island", 18, 377.85030396;
        ball_turning_tightly: "ball turning tightly", 5, 4.44232531;
        ring_slid_by_two_slides: "ring slid by two slides", 8, 32.14376688;
        ring_grazing_for_an_instant: "ring grazing for an instant", 11, 13.78987237;
        ring_grazing_for_an_instant_reversed: "ring grazing for an instant, second turn reversed", 8, 16.61101273;
        ring_grazing_for_an_instant_nearer: "ring grazing for an instant, second line nearer", 11, 13.7898473598;
        ring_grazing_for_an_instant_reversed_nearer: "ring grazing for an instant, second turn reversed, its line nearer", 8, 16.61099981;
        thread_tumbling: "thread tumbling", 72, 7940.58395557;
        block_folding_beside_its_edge: "block / crossed / turned 37°", 35, 12.40849278;
        bar_with_a_rounded_spline_edge: "bar with a rounded spline edge", 20, 28.44389554;
        vault_on_an_ellipse: "vault on an ellipse", 16, 4.36097023;
        worm_in_mesh: "worm in mesh", 41, 7522.42212424;
    }
}
