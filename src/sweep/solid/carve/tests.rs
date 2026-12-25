use std::f64::consts::{PI, TAU};
use std::time::Instant;

use super::{Carve, Class, Fine, Kind, Outcome};

mod build;
mod crossed;
mod domain;
mod eased;
mod exact;
mod fitted;
mod graze;
mod groups;
mod hard;
mod patches;
mod skin;
mod sliver;
mod smooth;
mod tally;
mod thin;
use crate::{
    math::{Frame, Point3, Vec2, Vec3},
    primitive::{block, cylinder, sphere},
    sweep::{Helix, Motion},
    tol,
    topo::Brep,
};

/// What the environment variable `name` says, where it says such a thing.
fn told<T: std::str::FromStr>(name: &str) -> Option<T> {
    std::env::var(name).ok()?.parse().ok()
}

/// The share of the root cube's side the measures carve at: `CARVE_DIV`, or 128.
fn div() -> f64 {
    told("CARVE_DIV").unwrap_or(128.0)
}

/// The least and the greatest of `values`.
fn extent(values: impl IntoIterator<Item = f64>) -> (f64, f64) {
    (values.into_iter().map(|x| (x, x)))
        .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
        .unwrap_or((f64::INFINITY, f64::NEG_INFINITY))
}

/// The cells up to `n` away each way from the cell at `ijk`, it among them.
fn around(ijk: [i64; 3], n: i64) -> impl Iterator<Item = [i64; 3]> {
    let wide = 2 * n + 1;
    (0..wide.pow(3)).map(move |k| {
        let step = [k / (wide * wide), k / wide % wide, k % wide];
        [0, 1, 2].map(|a| ijk[a] + step[a] - n)
    })
}

/// How long `spans` are together, where they overlap counted once.
fn covered(mut spans: Vec<(f64, f64)>) -> f64 {
    let (mut long, mut done) = (0.0, f64::NEG_INFINITY);
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (from, to) in spans {
        long += (to - done.max(from)).max(0.0);
        done = done.max(to);
    }
    long
}

/// The tumbling motion of the sheets tests, turned `±deg` about x.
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

fn corner() -> Frame {
    Frame::WORLD.translated(Vec3::new(2.4, -0.6, 1.4))
}

fn cube() -> Brep {
    block(&corner(), Vec3::new(1.2, 1.2, 1.2), "cube").unwrap()
}

fn slab_and_post() -> Brep {
    let slab = block(&corner(), Vec3::new(1.2, 1.2, 0.6), "slab").unwrap();
    let post = block(&corner(), Vec3::new(0.6, 0.6, 1.2), "post").unwrap();
    crate::boolean::union(&slab, &post).unwrap()
}

fn ell() -> Brep {
    let long = block(&corner(), Vec3::new(1.2, 0.6, 1.2), "long").unwrap();
    let wide = block(&corner(), Vec3::new(0.6, 1.2, 1.2), "wide").unwrap();
    crate::boolean::union(&long, &wide).unwrap()
}

fn holed_block() -> Brep {
    let hole = cylinder(
        &Frame::WORLD.translated(Vec3::new(3.0, 0.0, 1.2)),
        0.3,
        1.6,
        "hole",
    )
    .unwrap();
    crate::boolean::difference(&cube(), &hole).unwrap()
}

fn slotted_rod() -> Brep {
    let axis = Frame::from_axis(Point3::new(2.4, 0.0, 2.0), Vec3::X).unwrap();
    let rod = cylinder(&axis, 0.6, 1.2, "rod").unwrap();
    let cutter = block(
        &Frame::WORLD.translated(Vec3::new(2.85, -0.8, 2.2)),
        Vec3::new(0.3, 1.6, 0.6),
        "slot",
    )
    .unwrap();
    crate::boolean::difference(&rod, &cutter).unwrap()
}

/// The trim tests' bar with a spline side, at the cube's corner, two fifths its size.
fn wavy_bar() -> Brep {
    wavy_bar_of(0.4)
}

/// [`wavy_bar`], `scale` the trim tests' size.
fn wavy_bar_of(scale: f64) -> Brep {
    use crate::geom::NurbsCurve;
    use crate::profile::{NamedSegment, Profile, Segment};
    let ctrl = [(3.0, 0.0), (3.0, 1.5), (1.5, 0.6), (0.0, 1.6), (0.0, 0.0)]
        .iter()
        .map(|&(x, y)| Point3::new(scale * x, scale * y, 0.0))
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let top = NurbsCurve::new(3, knots, ctrl, None).unwrap();
    let sides = vec![
        NamedSegment::new(
            Segment::Line {
                a: Vec2::new(0.0, 0.0),
                b: Vec2::new(3.0 * scale, 0.0),
            },
            "side0",
        ),
        NamedSegment::new(
            Segment::Nurbs {
                curve: top,
                reversed: false,
            },
            "closing",
        ),
    ];
    crate::sweep::extrude(&Profile::outline(sides), &corner(), 2.0 * scale, "wavy").unwrap()
}

fn about_z(pitch: f64) -> Helix {
    Helix {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        rise: pitch / TAU,
        sign: 1.0,
    }
}

/// A thread ridge of leaning flanks, a turn and a half of a screw of pitch 5 about z, 10 out.
fn thread() -> Brep {
    let meridian = Frame::new(Vec3::new(10.0, 0.0, 0.0), Vec3::Y, -Vec3::X).unwrap();
    let leaning = crate::profile::Profile::polygon(
        &[
            Vec2::new(-2.0, -1.2),
            Vec2::new(0.5, -0.3),
            Vec2::new(0.5, 0.4),
            Vec2::new(-2.0, 0.9),
        ],
        &["flank"],
    );
    crate::sweep::helix(&leaning, &meridian, &about_z(5.0), 1.5 * TAU, "thread").unwrap()
}

fn screw(pitch: f64) -> Motion {
    Motion::Screw {
        screw: about_z(pitch),
        from: 0.0,
        to: 1.0,
    }
}

/// A ball of radius 1 at the origin, and its slide.
fn ball() -> Brep {
    sphere(&Frame::WORLD, 1.0, "ball").unwrap()
}

const SLIDE: Vec3 = Vec3 {
    x: 3.0,
    y: 1.0,
    z: 0.5,
};

/// How far `p` lies outside the capsule the ball sweeps along `SLIDE`, less than zero inside.
fn capsule(p: Point3) -> f64 {
    let d = SLIDE;
    let t = (p.dot(d) / d.dot(d)).clamp(0.0, 1.0);
    p.dist(d * t) - 1.0
}

fn capsule_volume() -> f64 {
    4.0 / 3.0 * PI + PI * SLIDE.norm()
}

fn bracketed(out: &Outcome, want: f64) {
    assert!(
        out.removed_volume <= want && want <= out.removed_volume + out.wall_volume,
        "{} ≤ {want} ≤ {}",
        out.removed_volume,
        out.removed_volume + out.wall_volume
    );
}

// The ball's carve at a sixteenth of the sweep's size brackets the capsule's volume, and each
// wall point its cells slide onto lies on the capsule to the slide's tolerance.
#[test]
fn a_slid_balls_carve_brackets_the_capsule_and_its_wall_points_lie_on_it() {
    let (body, motion) = (ball(), Motion::Slide(SLIDE));
    let carve = Carve::new(&body, &motion).unwrap();
    let out = carve.carve(carve.size / 16.0);
    bracketed(&out, capsule_volume());
    let (tally, labels) = carve.tally(&out);
    assert!(tally.cells > 100, "{tally:?}");
    let mut worst: f64 = 0.0;
    for l in &labels {
        if let Some(w) = l.wall {
            worst = worst.max(capsule(w.p).abs());
        }
    }
    assert!(worst <= 10.0 * crate::tol::LINEAR, "{worst}");
    assert!(tally.near.cells * 10 < tally.cells, "{tally:?}");
}

// The tumbling cube's carve brackets the sweep's volume the sheets build.
#[test]
fn the_tumbling_cubes_carve_brackets_its_sweeps_volume() {
    let (body, motion) = (cube(), tumble(75.0));
    let carve = Carve::new(&body, &motion).unwrap();
    let out = carve.carve(carve.size / 16.0);
    bracketed(&out, 11.0993);
}

// The carve on three threads, each with a carve of its own, finds the cells and labels the one
// thread finds.
#[test]
fn a_carve_on_threads_finds_what_one_thread_finds() {
    let (body, motion) = (ell(), tumble(40.0));
    let carve = Carve::new(&body, &motion).unwrap();
    let res = carve.size / 16.0;
    let one = carve.carve(res);
    let (_, labels) = carve.tally(&one);
    let make = || Carve::new(&body, &motion).unwrap();
    let (many, many_labels, _, _) = tally::carve_parallel(&make, res, 3);
    for (a, b) in one.levels.iter().zip(&many.levels) {
        assert_eq!(a.cells, b.cells);
    }
    assert!((one.removed_volume - many.removed_volume).abs() < 1e-9);
    let key = |f: &super::Fine, l: &super::Label| (f.ijk, l.wall.map(|w| format!("{:?}", w.part)));
    let mut a: Vec<_> = one
        .fine
        .iter()
        .zip(&labels)
        .map(|(f, l)| key(f, l))
        .collect();
    let mut b: Vec<_> = many
        .fine
        .iter()
        .zip(&many_labels)
        .map(|(f, l)| key(f, l))
        .collect();
    a.sort();
    b.sort();
    assert!(a == b);
}

/// Translated along the Bézier curve of the four control points `ctrl`.
fn along_bezier(ctrl: [Point3; 4]) -> Motion {
    let path = crate::geom::BSpline::new(
        3,
        crate::sweep::solid::trim::tests::cubic_knots(&[]),
        ctrl.to_vec(),
    )
    .unwrap();
    Motion::Translate {
        path: crate::geom::Curve::BSpline(path),
        range: (0.0, 1.0),
    }
}

// A ball translated along a Bézier curve of evenly spaced control points on a line, which runs along
// it at a steady speed, carves the capsule of the ball slid along it.
#[test]
fn a_ball_translated_along_a_straight_bezier_carves_the_capsule() {
    let body = ball();
    let motion = along_bezier([0, 1, 2, 3].map(|k| Point3::ZERO + SLIDE * (k as f64 / 3.0)));
    let carve = Carve::meshed(&body, &motion).unwrap();
    assert!(
        carve
            .pose(0.5)
            .point(Point3::ZERO)
            .dist(Point3::ZERO + SLIDE * 0.5)
            < 1e-12
    );
    let out = carve.carve(carve.size / 16.0);
    bracketed(&out, capsule_volume());
}

/// The most of the depth of `p` read at `n + 1` even instants.
fn sampled(carve: &Carve, p: Point3, n: usize) -> f64 {
    (0..=n)
        .map(|k| carve.depth(p, k as f64 / n as f64))
        .fold(f64::NEG_INFINITY, f64::max)
}

// Golden section asks the depth alone, no slope: no top it finds in a cell's runs stands higher
// than the one climbed to, and a wall point stands where its label's body point is carried to, and
// is held deeper than the tolerance at no instant golden section finds. A top between two reads
// may still be passed over where the depth slopes the same way at both, as in one cell of the thread;
// the solid's witness tells such a point.
#[test]
fn climbed_labels_reach_the_tops_golden_section_finds_and_stand_on_the_wall() {
    let slid = Motion::Slide(Vec3::new(8.0, 3.0, 0.0));
    for (body, motion, missed) in [
        (cube(), tumble(75.0), 0),
        (ell(), tumble(40.0), 0),
        (slotted_rod(), tumble(40.0), 0),
        (wavy_bar(), tumble(40.0), 0),
        (cored_thread(), slid, 1),
    ] {
        let carve = Carve::new(&body, &motion).unwrap();
        let out = carve.carve(carve.size / 16.0);
        // The most golden section finds of a point's reach over a cell's runs.
        let found = |cell: &Fine, p: Point3| {
            let s = carve.speed(p);
            (cell.runs.iter())
                .flat_map(|run| {
                    let tops = carve.peaks(cell.center, run, 3.0 * out.radius);
                    tops.into_iter().map(move |x| (run, x.bracket))
                })
                .map(|(run, x)| carve.search(p, s, x, (run.a, run.b), 3.0 * out.radius).f)
                .fold(f64::NEG_INFINITY, f64::max)
        };
        let (mut walls, mut buried) = (0, 0);
        for cell in &out.fine {
            let l = carve.label(cell, out.radius);
            assert!(l.top >= found(cell, cell.center) - tol::LINEAR);
            let Some(w) = l.wall.filter(|w| w.off.abs() <= tol::LINEAR) else {
                continue;
            };
            walls += 1;
            assert!(w.p.dist(cell.center) <= out.radius);
            let stood = carve.pose(w.tau).point(w.foot);
            assert!(stood.dist(w.p) <= w.off.abs() + tol::LINEAR);
            buried += usize::from(found(cell, w.p) > tol::LINEAR);
        }
        assert!(buried <= missed, "{buried} of {walls}");
        assert!(walls * 5 > out.fine.len() * 4, "{walls}");
    }
}

// A wall point may be held deep at an instant its cell's center has no top near: at none sampled over
// the cell's runs is one held deeper than the tolerance, read for itself where the center was.
#[test]
fn a_wall_point_is_held_deep_at_no_instant_its_own_reads_show() {
    for (body, motion) in [(cube(), tumble(75.0)), (ell(), tumble(40.0))] {
        let carve = Carve::new(&body, &motion).unwrap();
        let out = carve.carve(carve.size / 8.0);
        for cell in &out.fine {
            let Some(w) = carve.label(cell, out.radius).wall else {
                continue;
            };
            for run in &cell.runs {
                for k in 0..=1000 {
                    let t = run.a + (run.b - run.a) * k as f64 / 1000.0;
                    assert!(carve.exact(w.p, t, 3.0 * out.radius).0 <= tol::LINEAR);
                }
            }
        }
    }
}

// A body tumbling along a curved path: its velocity is what its place's difference quotient
// tends to, and each label's wall point stands where its body point is carried to by both, held
// deeper than the tolerance at none of the instants sampled.
#[test]
fn labels_of_a_tumbling_body_follow_its_path() {
    let path = along_bezier([
        Point3::ZERO,
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 3.0, 0.0),
        Point3::new(2.0, 3.0, 4.0),
    ]);
    let motion = Motion::Then(Box::new(tumble(40.0)), Box::new(path));
    let body = cube();
    let carve = Carve::meshed(&body, &motion).unwrap();
    let y = Point3::new(0.3, -0.7, 1.1);
    for t in [0.1, 0.5, 0.8] {
        let (pose, twist) = carve.rate(t);
        let h = 1e-5;
        let quotient = (carve.pose(t + h).point(y) - carve.pose(t - h).point(y)) / (2.0 * h);
        assert!((quotient - twist.at(pose.point(y))).norm() < 1e-6);
    }
    let out = carve.carve(carve.size / 8.0);
    let mut walls = 0;
    for cell in &out.fine {
        let Some(w) = carve.label(cell, out.radius).wall else {
            continue;
        };
        walls += 1;
        assert!(carve.pose(w.tau).point(w.foot).dist(w.p) <= w.off.abs() + tol::LINEAR);
        assert!(sampled(&carve, w.p, 200) <= tol::LINEAR);
    }
    assert!(walls * 5 > out.fine.len() * 4, "{walls}");
}

// Bodies turning about two lines through a point that traces a cubic, as [`crate::sweep::solid`] builds
// them: a cube, and a slab with a post on it, which is not convex. Each solid's volume lies in what the
// cells of a carve of its own prove of the sweep.
#[test]
fn a_body_turning_about_a_point_that_translates_a_cubic_is_swept_to_its_carves_bracket() {
    let pivot = Point3::new(2.9, 0.13, 1.9);
    let turn = |axis: Vec3, angle: f64| Motion::Turn {
        origin: pivot,
        axis,
        from: 0.0,
        to: angle,
    };
    let turns = Motion::Then(Box::new(turn(Vec3::X, 1.0)), Box::new(turn(Vec3::Z, 0.7)));
    let ctrl = [
        (0.0, 0.0, 0.0),
        (2.0, 0.5, 0.3),
        (3.0, 2.0, 1.0),
        (5.0, 2.0, 2.5),
    ];
    let path = along_bezier(ctrl.map(|(x, y, z)| pivot + Vec3::new(x, y, z)));
    let motion = Motion::Then(Box::new(turns), Box::new(path));
    for body in [cube(), slab_and_post()] {
        let b = crate::sweep::solid(&body, &motion, "sw").unwrap();
        assert_eq!(crate::check::check(&b), []);
        let carve = Carve::new(&body, &motion).unwrap();
        let out = carve.carve(carve.size / 64.0);
        let v = crate::measure::volume(&b);
        bracketed(&out, v);
    }
}

/// Points spread through the cube of center `c` and side `side`, the same every run.
fn spread(c: Point3, side: f64, n: usize) -> Vec<Point3> {
    let frac = |x: f64| x - x.floor();
    (1..=n)
        .map(|k| {
            let k = k as f64;
            c + Vec3::new(
                frac(k * 0.754_877_666) - 0.5,
                frac(k * 0.569_840_291) - 0.5,
                frac(k * 0.431_337_428) - 0.5,
            ) * side
        })
        .collect()
}

// Down three levels of the tumbling ell's carve: each child's runs lie within its parent's, the
// child's depth stays under its own `−r` at every sampled instant outside them, and no point of a
// removed cell or an untouched one, sampled, is of the other class.
#[test]
fn a_childs_runs_lie_in_its_parents_and_no_cell_holds_the_other_class() {
    let (body, motion) = (ell(), tumble(40.0));
    let carve = Carve::new(&body, &motion).unwrap();
    let n = 2000;
    let slack = carve.speed(Point3::new(8.0, 8.0, 8.0)) / n as f64;
    let mut cells = vec![([0i64; 3], vec![(0.0, 1.0)])];
    let (mut removed, mut untouched, mut outside) = (0, 0, 0);
    for level in 0..5 {
        let side = carve.size / (1u64 << level) as f64;
        let mut next = Vec::new();
        for (ijk, within) in cells {
            let (c, r) = carve.cell(level, ijk);
            let w = carve.walk(c, r, &within);
            match w.class {
                Class::Removed => {
                    removed += 1;
                    for p in spread(c, side, 6) {
                        assert!(sampled(&carve, p, n) > -slack, "{p:?} in a removed cell");
                    }
                }
                Class::Untouched => {
                    untouched += 1;
                    for p in spread(c, side, 6) {
                        assert!(sampled(&carve, p, n) < 0.0, "{p:?} in an untouched cell");
                    }
                }
                Class::Wall => {
                    let kept = super::instants(&w.runs);
                    for run in &w.runs {
                        assert!(within.iter().any(|&(a, b)| a <= run.a && run.b <= b));
                    }
                    for k in 0..8 {
                        let child = [
                            2 * ijk[0] + (k & 1),
                            2 * ijk[1] + ((k >> 1) & 1),
                            2 * ijk[2] + ((k >> 2) & 1),
                        ];
                        let (cc, rc) = carve.cell(level + 1, child);
                        for j in 0..=200 {
                            let t = j as f64 / 200.0;
                            if kept.iter().any(|&(a, b)| a <= t && t <= b) {
                                continue;
                            }
                            outside += 1;
                            assert!(carve.depth(cc, t) < -rc, "{cc:?} at {t}");
                        }
                        next.push((child, kept.clone()));
                    }
                }
            }
        }
        cells = next;
    }
    assert!(removed > 0 && untouched > 0 && outside > 0);
}

/// One body's carve at each resolution, printed.
fn measure(name: &str, body: &Brep, motion: &Motion, want: Option<f64>, wall_check: bool) {
    measure_carve(name, &Carve::new(body, motion).unwrap(), want, wall_check);
}

fn measure_carve(name: &str, carve: &Carve, want: Option<f64>, wall_check: bool) {
    measure_at(
        name,
        carve,
        want,
        wall_check,
        &[32.0, 64.0, 128.0, 256.0],
        true,
    );
}

/// One carve at each of `divs`, printed; `skip` drops /256 where /128 took 20 s or more.
fn measure_at(
    name: &str,
    carve: &Carve,
    want: Option<f64>,
    wall_check: bool,
    divs: &[f64],
    skip: bool,
) {
    // The depth's cost per read, at spread points over the motion.
    let probe = spread(
        carve.lo + Vec3::new(1.0, 1.0, 1.0) * (carve.size * 0.5),
        carve.size,
        2000,
    );
    let t0 = Instant::now();
    let mut sink = 0.0;
    for (k, p) in probe.iter().enumerate() {
        sink += carve.depth(*p, k as f64 / 2000.0);
    }
    let per = t0.elapsed().as_secs_f64() / 2000.0 * 1e6;
    // Which way the depth is read.
    use super::Shape;
    let way = match &carve.shape {
        Shape::Meshed(_) => "meshed".into(),
        Shape::Prism(_) => "prism".into(),
        Shape::Convex(planes) => format!("convex, {} planes", planes.len()),
        Shape::Revolved(_) => "revolved".into(),
    };
    println!(
        "== {name}: depth {way}, box side {:.3}, body radius {:.3}, {per:.2} µs a read (sum {sink:.1})",
        carve.size, carve.rho
    );
    let mut patches = Vec::new();
    for &div in divs {
        if skip
            && div == 256.0
            && patches
                .last()
                .is_some_and(|&(_, _, s): &(f64, usize, f64)| s >= 20.0)
        {
            println!("  /256 skipped: /128 took 20 s or more");
            break;
        }
        let start = Instant::now();
        let before = carve.reads();
        let out = carve.carve(carve.size / div);
        let carve_s = start.elapsed().as_secs_f64();
        let carve_reads = carve.reads() - before;
        let (tally, labels) = carve.tally(&out);
        let all_s = start.elapsed().as_secs_f64();
        println!(
            "  /{div}: carve {carve_s:.2} s, {carve_reads} reads ({:.1} µs a read), with labels {all_s:.2} s",
            carve_s / carve_reads as f64 * 1e6
        );
        for (k, l) in out.levels.iter().enumerate() {
            let [removed, untouched, wall] = l.cells;
            println!(
                "    level {k}: removed {removed} untouched {untouched} wall {wall} reads {}",
                l.reads
            );
        }
        let total = out.removed_volume + out.wall_volume;
        match want {
            Some(v) => println!(
                "    volume: removed {:.4} ≤ {v:.4} ≤ {:.4}: {}",
                out.removed_volume,
                total,
                out.removed_volume <= v && v <= total
            ),
            None => println!(
                "    volume: removed {:.4}, with wall {:.4}",
                out.removed_volume, total
            ),
        }
        let w = tally.cells.max(1) as f64;
        println!(
            "    finest wall {}: carve reads/cell {:.1}, label reads/cell {:.1}; simple {:.3} crossing {:.3} sliding {:.3} near-wall {:.3} unsettled {:.3}",
            tally.cells,
            out.levels.last().unwrap().reads as f64 / w,
            tally.label_reads as f64 / w,
            tally.runs[0] as f64 / w,
            tally.runs[1] as f64 / w,
            tally.slides.within as f64 / w,
            tally.near.cells as f64 / w,
            tally.slides.unsettled as f64 / w,
        );
        let tally::Patches {
            by_kind: [caps, edges, faces],
            singletons,
            cover90,
            cover99,
            ..
        } = tally.patches;
        let (removed, untouched) = (tally.near.removed, tally.near.untouched);
        println!(
            "    features {}, keys {}, patches {} (caps {caps}, edges {edges}, faces {faces})",
            tally.named.features, tally.named.keys, tally.patches.count
        );
        println!(
            "    patches of one cell {singletons}, largest patches holding 90% {cover90} and 99% {cover99}; near-wall found removed {removed} untouched {untouched}"
        );
        // The patches of each key, and how many cells each key has.
        let mut per_key: std::collections::BTreeMap<String, usize> = Default::default();
        for l in &labels {
            if let Some(wp) = l.wall {
                let k = match wp.kind {
                    Kind::Cap(e) => format!("cap{} {:?}", e as u8, wp.part),
                    Kind::Edge => format!("edge {:?}", wp.part),
                    Kind::Face => format!("face {:?}", wp.part),
                };
                *per_key.entry(k).or_default() += 1;
            }
        }
        println!(
            "    near-wall by stop (at once, Newton, false position, false position spent, past 2r, steps spent, no way, out of reach): {:?}",
            tally.near.why
        );
        println!("    cells by key: {per_key:?}");
        if wall_check {
            let (mut worst, mut off): (f64, f64) = (0.0, 0.0);
            for l in &labels {
                if let Some(wp) = l.wall {
                    worst = worst.max(capsule(wp.p).abs());
                    off = off.max(wp.off.abs());
                }
            }
            println!("    wall points: most off the capsule {worst:.3e}, most |D| left {off:.3e}");
        }
        patches.push((div, tally.patches.count, all_s));
    }
}

#[test]
#[ignore = "measures; about 2 s on one core"]
fn measure_the_slid_ball() {
    measure(
        "ball slid",
        &ball(),
        &Motion::Slide(SLIDE),
        Some(capsule_volume()),
        true,
    );
}

#[test]
#[ignore = "measures; about 50 s on one core"]
fn measure_the_flat_bodies() {
    measure(
        "cube tumble 75",
        &cube(),
        &tumble(75.0),
        Some(11.0993),
        false,
    );
    measure("ell tumble 40", &ell(), &tumble(40.0), Some(5.8943), false);
    measure(
        "slab and post tumble 40",
        &slab_and_post(),
        &tumble(40.0),
        Some(4.7298),
        false,
    );
}

#[test]
#[ignore = "measures; about 4 min on one core"]
fn measure_the_cylinder_bodies() {
    measure(
        "slotted rod tumble 40",
        &slotted_rod(),
        &tumble(40.0),
        None,
        false,
    );
    measure(
        "holed block tumble 40",
        &holed_block(),
        &tumble(40.0),
        None,
        false,
    );
}

#[test]
#[ignore = "measures; about 2 min on one core"]
fn measure_the_wavy_bar() {
    measure(
        "wavy bar tumble 40",
        &wavy_bar(),
        &tumble(40.0),
        None,
        false,
    );
}

#[test]
#[ignore = "measures; about 6 min on one core"]
fn measure_the_thread() {
    measure(
        "thread, screw of another pitch",
        &thread(),
        &screw(8.0),
        None,
        false,
    );
    measure(
        "thread, screw of its own pitch",
        &thread(),
        &screw(5.0),
        None,
        false,
    );
}

#[test]
#[ignore = "measures; about 2 min on one core"]
fn measure_the_flat_bodies_meshed() {
    let (cube, ell) = (cube(), ell());
    let (m75, m40) = (tumble(75.0), tumble(40.0));
    measure_carve(
        "cube tumble 75",
        &Carve::meshed(&cube, &m75).unwrap(),
        Some(11.0993),
        false,
    );
    measure_carve(
        "ell tumble 40",
        &Carve::meshed(&ell, &m40).unwrap(),
        Some(5.8943),
        false,
    );
}

const EXACT_DIVS: [f64; 3] = [64.0, 128.0, 256.0];

fn measure_exact(name: &str, b: &Brep, m: &Motion, want: Option<f64>) {
    measure_at(
        name,
        &Carve::new(b, m).unwrap(),
        want,
        false,
        &EXACT_DIVS,
        false,
    );
}

#[test]
#[ignore = "measures; about 30 s on one core"]
fn measure_exact_labels_cube() {
    measure_exact("cube tumble 75", &cube(), &tumble(75.0), Some(11.0993));
}

#[test]
#[ignore = "measures; about 55 s on one core"]
fn measure_exact_labels_slab_and_post() {
    measure_exact(
        "slab and post tumble 40",
        &slab_and_post(),
        &tumble(40.0),
        Some(4.7298),
    );
}

#[test]
#[ignore = "measures; about 2 min on one core"]
fn measure_exact_labels_slotted_rod() {
    measure_exact("slotted rod tumble 40", &slotted_rod(), &tumble(40.0), None);
}

#[test]
#[ignore = "measures; about 90 s on one core"]
fn measure_exact_labels_holed_block() {
    measure_exact("holed block tumble 40", &holed_block(), &tumble(40.0), None);
}

#[test]
#[ignore = "measures; about 3.5 min on one core"]
fn measure_exact_labels_wavy_bar() {
    measure_exact("wavy bar tumble 40", &wavy_bar(), &tumble(40.0), None);
}

/// The thread ridge of [`thread`] on its core: a cylinder of radius 10 about z, through the
/// ridge's whole height, united with it.
pub(in crate::sweep::solid) fn cored_thread() -> Brep {
    let base = Frame::WORLD.translated(Vec3::new(0.0, 0.0, -3.0));
    let core = cylinder(&base, 10.0, 13.5, "core").unwrap();
    crate::boolean::union(&core, &thread()).unwrap()
}

#[test]
#[ignore = "measures; prints the cored thread's checks, under a second"]
fn measure_the_cored_thread_body() {
    let (ridge, b) = (thread(), cored_thread());
    let (rb, bb) = (crate::measure::bbox(&ridge), crate::measure::bbox(&b));
    println!(
        "ridge box {:?} .. {:?}, volume {:.4}",
        rb.min,
        rb.max,
        crate::measure::volume(&ridge)
    );
    println!(
        "cored box {:?} .. {:?}, volume {:.4}",
        bb.min,
        bb.max,
        crate::measure::volume(&b)
    );
    println!("core alone {:.4}", PI * 100.0 * 13.5);
    println!(
        "faces {}, issues {:?}",
        b.face_ids().count(),
        crate::check::check(&b)
    );
}

#[test]
#[ignore = "measures; the cored thread slid across its axis, about 5.5 min on one core"]
fn measure_the_cored_thread_slid() {
    let m = Motion::Slide(Vec3::new(8.0, 3.0, 0.0));
    measure_exact("cored thread slid across", &cored_thread(), &m, None);
}

#[test]
#[ignore = "measures; the cored thread tumbling, about 6.5 min on one core"]
fn measure_the_cored_thread_tumbling() {
    measure_exact(
        "cored thread tumble 40",
        &cored_thread(),
        &tumble(40.0),
        None,
    );
}

#[test]
#[ignore = "measures; the cored thread screwed at its own pitch, about 3.5 min on one core"]
fn measure_the_cored_thread_own_pitch() {
    measure_exact("cored thread own pitch", &cored_thread(), &screw(5.0), None);
}

/// The tumbling boat's motion: about the lines through `o = (0, 0, 15)` along x, y and z in turn
/// by 360°·t, 180°·t and 90°·t, then carried so that `o` traces the cubic Bézier curve from
/// `o` through (80, 0, 15) and (120, 80, 75) to (200, 80, 75).
fn tumbling_boat() -> Motion {
    let o = Point3::new(0.0, 0.0, 15.0);
    let turn = |axis: Vec3, angle: f64| Motion::Turn {
        origin: o,
        axis,
        from: 0.0,
        to: angle,
    };
    let turns = Motion::Then(
        Box::new(Motion::Then(
            Box::new(turn(Vec3::X, TAU)),
            Box::new(turn(Vec3::Y, PI)),
        )),
        Box::new(turn(Vec3::Z, 0.5 * PI)),
    );
    let path = along_bezier([
        o,
        Point3::new(80.0, 0.0, 15.0),
        Point3::new(120.0, 80.0, 75.0),
        Point3::new(200.0, 80.0, 75.0),
    ]);
    Motion::Then(Box::new(turns), Box::new(path))
}

/// The tumbling boat's pose at `t` from its definition, by matrices written out.
fn tumbling_boat_by_hand(t: f64, p: Point3) -> Point3 {
    let mul = |a: [[f64; 3]; 3], v: [f64; 3]| {
        [0, 1, 2].map(|i| a[i][0] * v[0] + a[i][1] * v[1] + a[i][2] * v[2])
    };
    let (ax, ay, az) = (TAU * t, PI * t, 0.5 * PI * t);
    let rx = [
        [1.0, 0.0, 0.0],
        [0.0, ax.cos(), -ax.sin()],
        [0.0, ax.sin(), ax.cos()],
    ];
    let ry = [
        [ay.cos(), 0.0, ay.sin()],
        [0.0, 1.0, 0.0],
        [-ay.sin(), 0.0, ay.cos()],
    ];
    let rz = [
        [az.cos(), -az.sin(), 0.0],
        [az.sin(), az.cos(), 0.0],
        [0.0, 0.0, 1.0],
    ];
    let v = [p.x, p.y, p.z - 15.0];
    let w = mul(rz, mul(ry, mul(rx, v)));
    let s = 1.0 - t;
    let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
    let ctrl = [
        [0.0, 0.0, 15.0],
        [80.0, 0.0, 15.0],
        [120.0, 80.0, 75.0],
        [200.0, 80.0, 75.0],
    ];
    let c = [0, 1, 2].map(|i| (0..4).map(|k| b[k] * ctrl[k][i]).sum::<f64>());
    Point3::new(w[0] + c[0], w[1] + c[1], w[2] + c[2])
}

/// A number in `[0, 1)` from `k`, the same every run.
fn unit(k: usize, a: f64) -> f64 {
    let x = k as f64 * a;
    x - x.floor()
}

/// A point of the cube of center `c` and side `side`, the `k`th of a spread, the same every run.
fn in_cube(c: Point3, side: f64, k: usize) -> Point3 {
    c + Vec3::new(
        unit(k, 0.754_877_666) - 0.5,
        unit(k, 0.569_840_291) - 0.5,
        unit(k, 0.431_337_428) - 0.5,
    ) * side
}

// The carve of a boat of 1,385 faces tumbling, read from the STEP file whose path the variable
// `SPRINGREP_BOAT_STEP` holds; skipped where it is unset. `SPRINGREP_BOAT_DIVS` lists the
// resolutions as parts of the sweep's size (default 32,64,128), and `SPRINGREP_BOAT_THREADS` the
// threads of the parallel carve (default none: one core).
#[test]
#[ignore = "measures; reads a file from outside the repository; about 10 min on one core to /128, 32 min to /256"]
fn measure_the_tumbling_boat() {
    use super::super::trim::{Body, Part};

    let Ok(path) = std::env::var("SPRINGREP_BOAT_STEP") else {
        println!("SPRINGREP_BOAT_STEP unset: skipped");
        return;
    };
    let divs: Vec<f64> = std::env::var("SPRINGREP_BOAT_DIVS")
        .unwrap_or_else(|_| "32,64,128".into())
        .split(',')
        .map(|x| x.trim().parse().unwrap())
        .collect();
    let threads: usize = std::env::var("SPRINGREP_BOAT_THREADS")
        .ok()
        .map_or(0, |x| x.parse().unwrap());
    let skip_sanity = std::env::var("SPRINGREP_BOAT_NO_SANITY").is_ok();

    // 1. Loading and preparation.
    let start = Instant::now();
    let text = std::fs::read(&path).unwrap();
    let import = crate::step::read(&text, "boat").unwrap();
    let read_s = start.elapsed().as_secs_f64();
    let brep = import.brep;
    use std::collections::BTreeMap;
    let mut kinds = BTreeMap::<&str, usize>::new();
    for f in brep.face_ids() {
        *kinds.entry(brep.face(f).surface.kind()).or_insert(0) += 1;
    }
    let bb = crate::measure::bbox(&brep);
    println!(
        "read {read_s:.2} s: {} faces {kinds:?}, {} edges, rejected {:?}, box {:?} to {:?}",
        brep.face_ids().count(),
        brep.edge_ids().count(),
        import.rejected,
        bb.min,
        bb.max
    );
    let start = Instant::now();
    let seed = match crate::mesh::seed_mesh(&brep) {
        Ok(s) => s,
        Err(e) => panic!("the mesher refuses the boat: {e}"),
    };
    let mesh_s = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let body = Body::of(&brep).expect("a body");
    let body_s = start.elapsed().as_secs_f64();
    println!(
        "mesh {mesh_s:.2} s: {} triangles, deflection {}; Body {body_s:.2} s more; closes {}",
        seed.mesh.triangles.len(),
        seed.options.linear,
        body.closed()
    );
    let delta = seed.options.linear;

    // 2. The depth's cost per read: far, near (within a few δ of a mesh vertex), inside.
    let size = bb.max - bb.min;
    let mid = bb.min + size * 0.5;
    let (mut far, mut near, mut inside) = (Vec::new(), Vec::new(), Vec::new());
    let pos = &seed.mesh.positions;
    for k in 1..=4000 {
        let dir = (in_cube(Point3::ZERO, 1.0, k) - Point3::ZERO).unit_or_zero();
        far.push(mid + dir * (size.norm() * (0.6 + unit(k, 0.618_034))));
        near.push(
            pos[(k * 7919) % pos.len()] + dir * (3.0 * delta * (2.0 * unit(k, 0.618_034) - 1.0)),
        );
    }
    let mut k = 0;
    while inside.len() < 2000 && k < 400_000 {
        k += 1;
        let p = bb.min
            + Vec3::new(
                size.x * unit(k, 0.754_877_666),
                size.y * unit(k, 0.569_840_291),
                size.z * unit(k, 0.431_337_428),
            );
        if body.depth(p) > 3.0 * delta {
            inside.push(p);
        }
    }
    for (name, pts) in [("far", &far), ("near", &near), ("inside", &inside)] {
        let t0 = Instant::now();
        let mut sink = 0.0;
        for _ in 0..3 {
            for p in pts.iter() {
                sink += body.depth(*p);
            }
        }
        let per = t0.elapsed().as_secs_f64() / (3 * pts.len()) as f64 * 1e6;
        let t1 = Instant::now();
        let mut held = 0;
        for p in pts.iter() {
            held += (body.meshed(*p) == Some(true)) as usize;
        }
        let wind = t1.elapsed().as_secs_f64() / pts.len() as f64 * 1e6;
        println!(
            "  depth {name}: {} points, {per:.2} µs a read; the mesh's winding alone {wind:.2} µs ({held} held; sum {sink:.1})",
            pts.len()
        );
    }

    // The motion, checked against its definition.
    let motion = tumbling_boat();
    let carve = Carve::meshed(&brep, &motion).unwrap();
    for t in [0.0, 0.5, 1.0] {
        for p in [bb.min, bb.max] {
            let (got, want) = (carve.pose(t).point(p), tumbling_boat_by_hand(t, p));
            assert!(got.dist(want) < 1e-9, "at {t}: {got:?} against {want:?}");
        }
    }
    let middle = carve.lo + Vec3::new(1.0, 1.0, 1.0) * (0.5 * carve.size);
    println!(
        "carve: box side {:.3} from {:?}, body radius {:.3}, speed bound at the box's middle {:.1}",
        carve.size,
        carve.lo,
        carve.rho,
        carve.speed(middle)
    );
    let t0 = Instant::now();
    let mut sink = 0.0;
    for (k, p) in spread(middle, carve.size, 2000).iter().enumerate() {
        sink += carve.depth(*p, k as f64 / 2000.0);
    }
    println!(
        "  carve depth at spread points over the motion: {:.2} µs a read (sum {sink:.1})",
        t0.elapsed().as_secs_f64() / 2000.0 * 1e6
    );
    let make = || Carve::meshed(&brep, &motion).unwrap();
    let t0 = Instant::now();
    drop(make());
    println!(
        "  a carve of its own, built: {:.2} s",
        t0.elapsed().as_secs_f64()
    );

    // 3–5. The carve at each resolution.
    for &div in &divs {
        let res = carve.size / div;
        let (out, labels, carve_reads, label_reads, carve_s, label_s) = if threads == 0 {
            let before = carve.reads();
            let start = Instant::now();
            let out = carve.carve(res);
            let carve_s = start.elapsed().as_secs_f64();
            let carve_reads = carve.reads() - before;
            let start = Instant::now();
            let (t, labels) = carve.tally(&out);
            let label_s = start.elapsed().as_secs_f64();
            (out, labels, carve_reads, t.label_reads, carve_s, label_s)
        } else {
            let start = Instant::now();
            let (out, labels, cr, lr) = tally::carve_parallel(&make, res, threads);
            (out, labels, cr, lr, start.elapsed().as_secs_f64(), 0.0)
        };
        let tally = carve.tally_of(&out, &labels, label_reads);
        println!(
            "/{div} ({} threads): carve {carve_s:.1} s, labels {label_s:.1} s{}; {carve_reads} carve reads, {label_reads} label reads",
            threads.max(1),
            if threads > 0 {
                " (carve, labels and each thread's own carve built, together)"
            } else {
                ""
            },
        );
        for (k, l) in out.levels.iter().enumerate() {
            let [removed, untouched, wall] = l.cells;
            println!(
                "    level {k}: removed {removed} untouched {untouched} wall {wall} reads {}",
                l.reads
            );
        }
        println!(
            "    finest side {:.3}; volume: removed {:.1}, with wall {:.1}",
            out.side,
            out.removed_volume,
            out.removed_volume + out.wall_volume,
        );
        let w = tally.cells.max(1) as f64;
        println!(
            "    finest wall {}: carve reads/cell {:.1}, label reads/cell {:.1}; simple {:.3} crossing {:.3} sliding {:.3} near-wall {:.3} unsettled {:.3}",
            tally.cells,
            out.levels.last().unwrap().reads as f64 / w,
            label_reads as f64 / w,
            tally.runs[0] as f64 / w,
            tally.runs[1] as f64 / w,
            tally.slides.within as f64 / w,
            tally.near.cells as f64 / w,
            tally.slides.unsettled as f64 / w,
        );
        let mut faces = std::collections::BTreeSet::new();
        let mut edges = std::collections::BTreeSet::new();
        let mut kind = [0usize; 4];
        for l in &labels {
            if let Some(wp) = l.wall {
                match wp.part {
                    Part::Face(f) => {
                        faces.insert(f.index());
                    }
                    Part::Edge(e) => {
                        edges.insert(format!("{e:?}"));
                    }
                }
                kind[match wp.kind {
                    Kind::Cap(false) => 0,
                    Kind::Cap(true) => 1,
                    Kind::Edge => 2,
                    Kind::Face => 3,
                }] += 1;
            }
        }
        println!(
            "    distinct faces {} edges {}; cells by kind: start cap {} end cap {} edge {} face {}",
            faces.len(),
            edges.len(),
            kind[0],
            kind[1],
            kind[2],
            kind[3]
        );
        let (found, near) = (&tally.patches, &tally.near);
        println!(
            "    patches {} (caps {}, edges {}, faces {}); of one cell {}, under 10 cells {}, largest {}; 90% in {}, 99% in {}; near-wall found removed {} untouched {}",
            found.count,
            found.by_kind[0],
            found.by_kind[1],
            found.by_kind[2],
            found.singletons,
            found.under10,
            found.largest,
            found.cover90,
            found.cover99,
            near.removed,
            near.untouched
        );
        // 5. Creases: the outward normal at each wall point, the depth's gradient at its body
        // point turned out to the world, compared across face-neighbor cells.
        let h = crate::tol::LINEAR;
        let mut normal: crate::hash::HashMap<[i64; 3], Vec3> = Default::default();
        for (l, f) in labels.iter().zip(&out.fine) {
            let Some(wp) = l.wall else { continue };
            let q = carve.pose(wp.tau).inverse().point(wp.p);
            let diff = |e: Vec3| carve.body_depth(q + e * h) - carve.body_depth(q - e * h);
            let g = Vec3::new(diff(Vec3::X), diff(Vec3::Y), diff(Vec3::Z));
            if let Some(u) = g.unit() {
                normal.insert(f.ijk, -carve.pose(wp.tau).vector(u));
            }
        }
        let (mut pairs, mut bins) = (0usize, [0usize; 3]);
        for (ijk, n) in &normal {
            for d in 0..3 {
                let mut m = *ijk;
                m[d] += 1;
                if let Some(o) = normal.get(&m) {
                    pairs += 1;
                    let angle = n.dot(*o).clamp(-1.0, 1.0).acos().to_degrees();
                    for (b, lim) in [10.0, 30.0, 60.0].iter().enumerate() {
                        bins[b] += (angle > *lim) as usize;
                    }
                }
            }
        }
        let p = pairs.max(1) as f64;
        println!(
            "    creases: {} cells with a normal, {pairs} face-neighbor pairs; over 10° {:.3}, over 30° {:.3}, over 60° {:.3}",
            normal.len(),
            bins[0] as f64 / p,
            bins[1] as f64 / p,
            bins[2] as f64 / p
        );
        if threads == 0 && carve_s > 180.0 {
            println!("  stopped: this level took over 3 min");
            break;
        }
    }
    if skip_sanity {
        return;
    }

    // 6. Sanity: points of removed and untouched cells at the level of /64, against a scan of the
    // motion with the kernel's own point-in-solid test.
    let rays = crate::rays::Rays::new(&brep).unwrap();
    let level = 6;
    let mut cells = vec![([0i64; 3], vec![(0.0, 1.0)])];
    let (mut removed, mut untouched) = (Vec::new(), Vec::new());
    for lv in 0..=level {
        let side = carve.size / (1u64 << lv) as f64;
        let mut next = Vec::new();
        for (ijk, within) in cells {
            let (c, r) = carve.cell(lv, ijk);
            let w = carve.walk(c, r, &within);
            match w.class {
                Class::Removed if lv == level => removed.push((c, side, w.witness)),
                Class::Untouched if lv == level => untouched.push((c, side, 0.0)),
                Class::Wall if lv < level => {
                    let kept = super::instants(&w.runs);
                    for k in 0..8 {
                        let child = [
                            2 * ijk[0] + (k & 1),
                            2 * ijk[1] + ((k >> 1) & 1),
                            2 * ijk[2] + ((k >> 2) & 1),
                        ];
                        next.push((child, kept.clone()));
                    }
                }
                _ => {}
            }
        }
        cells = next;
    }
    let n = 20_000;
    // A point outside the body's box grown by a unit is not held: the scan asks no rays there.
    let (lo, hi) = (
        bb.min - Vec3::new(1.0, 1.0, 1.0),
        bb.max + Vec3::new(1.0, 1.0, 1.0),
    );
    let in_box = |q: Point3| {
        (lo.x..=hi.x).contains(&q.x) && (lo.y..=hi.y).contains(&q.y) && (lo.z..=hi.z).contains(&q.z)
    };
    let start = Instant::now();
    let (mut wrong_removed, mut wrong_untouched, mut at_witness) = (0, 0, 0);
    for (list, is_removed) in [(&removed, true), (&untouched, false)] {
        let m = 200.min(list.len());
        for j in 0..m {
            let (c, side, witness) = list[j * list.len() / m];
            let p = in_cube(c, side, j + 1);
            if is_removed {
                let q = carve.pose(witness).inverse().point(p);
                at_witness += (rays.holds(q) == Some(true)) as usize;
            }
            let held = (0..=n).any(|k| {
                let q = carve.pose(k as f64 / n as f64).inverse().point(p);
                in_box(q) && rays.holds(q) == Some(true)
            });
            if held != is_removed {
                if is_removed {
                    wrong_removed += 1;
                } else {
                    wrong_untouched += 1;
                }
                println!(
                    "    disagreement: {p:?}, carved {}",
                    if is_removed { "removed" } else { "untouched" }
                );
            }
        }
    }
    println!(
        "sanity at level {level}: {} removed and {} untouched cells; of 200 points each, removed held at their witness instant {at_witness}; the scan of {n} instants disagrees on removed {wrong_removed}, on untouched {wrong_untouched} ({:.1} s)",
        removed.len(),
        untouched.len(),
        start.elapsed().as_secs_f64()
    );
}

/// Every edge that bounds one face on both its sides is a seam of it: its two uses run a whole period
/// of the face's surface apart.
fn only_seams_twice(b: &Brep) {
    let short = |x: f64, period: Option<f64>| period.map_or(x, |p| x - (x / p).round() * p);
    for f in b.face_ids() {
        let surface = &b.face(f).surface;
        let uses: Vec<_> = (b.face(f).loops.iter())
            .flat_map(|&l| b.lp(l).coedges.clone())
            .collect();
        for (i, &c) in uses.iter().enumerate() {
            let e = b.coedge(c).edge;
            let same = |d: &&_| b.coedge(**d).edge == e && b.edge(e).curve.is_some();
            for &d in uses[i + 1..].iter().filter(same) {
                let (lo, hi) = b.edge(e).range;
                let at = [lo, 0.5 * (lo + hi), hi];
                for (p, q) in b.coedge_uvs(c, &at).into_iter().zip(b.coedge_uvs(d, &at)) {
                    let across = p - q;
                    let u = short(across.x, surface.u_period());
                    let v = short(across.y, surface.v_period());
                    assert!(
                        p != q && u.hypot(v) <= tol::LINEAR,
                        "{f:?} lies on both sides of {e:?}, at {p:?} and {q:?}"
                    );
                }
            }
        }
    }
}
