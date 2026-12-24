//! A catalogue of solid sweeps, bodies by motions, each judged against what a swept solid is: a
//! point lies in it exactly when the body covers it at some instant of the motion. Run by hand:
//!
//! ```text
//! cargo test --release --lib -- --ignored sweep_catalogue --nocapture
//! ```
//!
//! Each body and motion is also swept in variants, which a fixed setup can hide wrong answers from:
//! the body turned about the vertical line through its middle (for a body of revolution, its seam
//! moved off the line a motion may start grazing along), the first and the second half of the
//! motion, and, where the motion is two turns at once, the second at half its speed.
//!
//! Each case is one outcome: a solid that passes, a refusal and its reason, a wrong solid and
//! which check it failed, an invalid one, a timeout, or a panic. A solid is checked four ways:
//! `check::check`; at points on each face, the motion covers a point just inside and none just
//! outside; at points through the box the body passes through, the solid holds exactly those the
//! motion covers; and its volume against the share of those points the motion covers.
//!
//! Where the body's depth has a closed form, a point's cover is the deepest it lies inside the body
//! over the motion, read at 1024 instants and refined about the three deepest by golden section;
//! where it has none, whether the body's own classifier holds it at any of 512 instants, which can
//! miss a cover shorter than one step.

use std::sync::Mutex;
use std::sync::mpsc;
use std::time::{Duration, Instant};

use crate::math::{Frame, Point3, Transform, Vec3};
use crate::rays::{Rays, Side};
use crate::sweep::{Helix, Motion};
use crate::topo::Brep;

/// How long a sweep may run before it is canceled and reported as a timeout.
const LIMIT: Duration = Duration::from_secs(120);

/// How deep a point lies inside a body, positive inside, or the body to classify it with.
enum Depth {
    Exact(Box<dyn Fn(Point3) -> f64 + Send + Sync>),
    Classified,
}

struct Case {
    body: &'static str,
    motion: &'static str,
    variant: Variant,
}

/// How a body and motion are changed from as they are drawn.
#[derive(Clone, Copy, PartialEq)]
enum Variant {
    Drawn,
    /// The body turned about the vertical line through its middle.
    Turned,
    /// The motion over the first half of its span.
    FirstHalf,
    /// The motion over the second half of its span.
    SecondHalf,
    /// Of two turns at once, the second at half its speed.
    SecondSlower,
}

impl Variant {
    fn all() -> [Variant; 5] {
        [
            Variant::Drawn,
            Variant::Turned,
            Variant::FirstHalf,
            Variant::SecondHalf,
            Variant::SecondSlower,
        ]
    }

    fn name(self) -> &'static str {
        match self {
            Variant::Drawn => "as drawn",
            Variant::Turned => "turned 37°",
            Variant::FirstHalf => "first half",
            Variant::SecondHalf => "second half",
            Variant::SecondSlower => "second slower",
        }
    }
}

/// Where the body's middle is drawn.
const MIDDLE: Point3 = Point3::new(3.0, 0.0, 1.5);

fn bodies() -> Vec<&'static str> {
    vec![
        "block",
        "cylinder",
        "sphere",
        "cone",
        "torus",
        "rounded block",
    ]
}

fn motions() -> Vec<&'static str> {
    vec![
        "slide",
        "turn 90",
        "turn 300",
        "tilted turn 120",
        "tumble",
        "crossed",
        "screw",
    ]
}

fn body(name: &str) -> (Brep, Depth) {
    let at = MIDDLE;
    match name {
        "block" => {
            let (lo, s) = (at - Vec3::new(0.6, 0.6, 0.6), 1.2);
            let b = crate::primitive::block(
                &Frame::WORLD.translated(lo - Point3::ZERO),
                Vec3::new(s, s, s),
                "block",
            )
            .unwrap();
            let d = move |p: Point3| {
                let q = p - lo;
                q.x.min(q.y).min(q.z).min(s - q.x).min(s - q.y).min(s - q.z)
            };
            (b, Depth::Exact(Box::new(d)))
        }
        "cylinder" => {
            let (base, r, h) = (at - Vec3::new(0.0, 0.0, 0.8), 0.5, 1.6);
            let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
            let b = crate::primitive::cylinder(&frame, r, h, "cylinder").unwrap();
            let d = move |p: Point3| {
                let q = p - base;
                (r - q.x.hypot(q.y)).min(q.z).min(h - q.z)
            };
            (b, Depth::Exact(Box::new(d)))
        }
        "sphere" => {
            let r = 0.6;
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let b = crate::primitive::sphere(&frame, r, "sphere").unwrap();
            (
                b,
                Depth::Exact(Box::new(move |p: Point3| r - (p - at).norm())),
            )
        }
        "cone" => {
            let (base, r0, r1, h) = (at - Vec3::new(0.0, 0.0, 0.75), 0.6, 0.2, 1.5);
            let frame = Frame::new(base, Vec3::Z, Vec3::X).unwrap();
            let b = crate::primitive::cone(&frame, r0, r1, h, "cone").unwrap();
            let slope = (r0 - r1) / h;
            let d = move |p: Point3| {
                let q = p - base;
                let side = (r0 - slope * q.z - q.x.hypot(q.y)) / slope.hypot(1.0);
                side.min(q.z).min(h - q.z)
            };
            (b, Depth::Exact(Box::new(d)))
        }
        "torus" => {
            let (big, small) = (1.0, 0.22);
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            let b = crate::primitive::torus(&frame, big, small, "ring").unwrap();
            let d = move |p: Point3| {
                let q = p - at;
                small - (q.x.hypot(q.y) - big).hypot(q.z)
            };
            (b, Depth::Exact(Box::new(d)))
        }
        "rounded block" => {
            let lo = at - Vec3::new(0.6, 0.6, 0.6);
            let b = crate::primitive::block(
                &Frame::WORLD.translated(lo - Point3::ZERO),
                Vec3::new(1.2, 1.2, 1.2),
                "block",
            )
            .unwrap();
            let edges: Vec<_> = b.edge_ids().collect();
            let b = crate::blend::fillet_edges(&b, &edges, 0.2, "round").unwrap();
            (b, Depth::Classified)
        }
        _ => unreachable!("no body {name}"),
    }
}

fn motion(name: &str) -> Motion {
    motion_as(name, Variant::Drawn)
        .expect("every motion is drawn")
        .0
}

/// The motion of `name` as `variant` changes it, and where the body is placed before it moves;
/// `None` where the variant does not apply.
fn motion_as(name: &str, variant: Variant) -> Option<(Motion, Transform)> {
    let deg = |x: f64| x.to_radians();
    let (span, slow) = match variant {
        Variant::Drawn | Variant::Turned => ((0.0, 1.0), 1.0),
        Variant::FirstHalf => ((0.0, 0.5), 1.0),
        Variant::SecondHalf => ((0.5, 1.0), 1.0),
        Variant::SecondSlower => ((0.0, 1.0), 0.5),
    };
    // A stretch `from..to` read over the span, and over the span at the second turn's speed.
    let part = |from: f64, to: f64| (from + (to - from) * span.0, from + (to - from) * span.1);
    let turn = |origin: Point3, axis: Vec3, (from, to): (f64, f64)| Motion::Turn {
        origin,
        axis,
        from,
        to,
    };
    let then = |first: Motion, second: Motion| Motion::Then(Box::new(first), Box::new(second));
    let placed = match variant {
        Variant::Turned => Transform::rotation(MIDDLE, Vec3::Z, deg(37.0)),
        _ => Transform::IDENTITY,
    };
    let one = |m: Motion| (variant != Variant::SecondSlower).then_some((m, placed));
    match name {
        "slide" => {
            let v = Vec3::new(1.5, 1.0, 0.5);
            let start = Transform::translation(v * span.0);
            (variant != Variant::SecondSlower)
                .then(|| (Motion::Slide(v * (span.1 - span.0)), placed.then(&start)))
        }
        "turn 90" => one(turn(Point3::ZERO, Vec3::Z, part(0.0, deg(90.0)))),
        "turn 300" => one(turn(Point3::ZERO, Vec3::Z, part(0.0, deg(300.0)))),
        "tilted turn 120" => one(turn(
            Point3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, 0.2, 1.0),
            part(0.0, deg(120.0)),
        )),
        "tumble" => Some((
            then(
                turn(Point3::ZERO, Vec3::Z, part(0.0, 1.0)),
                turn(Point3::new(0.0, 0.0, 1.0), Vec3::X, part(0.0, 0.7 * slow)),
            ),
            placed,
        )),
        "crossed" => {
            let (l, a, h) = (deg(45.0), deg(20.0), std::f64::consts::FRAC_1_SQRT_2);
            let second = (deg(-100.0) * slow, deg(100.0) * slow);
            Some((
                then(
                    turn(
                        Point3::new(2.0, 0.0, 0.0),
                        Vec3::Z,
                        part(0.7 * deg(-100.0), 0.7 * deg(100.0)),
                    ),
                    turn(
                        Point3::new(0.0, h * l.cos(), h * l.sin()),
                        Vec3::new(a.cos(), a.sin() * l.cos(), a.sin() * l.sin()),
                        part(second.0, second.1),
                    ),
                ),
                placed,
            ))
        }
        "screw" => {
            let (from, to) = part(0.0, 4.0);
            one(Motion::Screw {
                screw: Helix {
                    origin: Point3::ZERO,
                    axis: Vec3::Z,
                    rise: 0.15,
                    sign: 1.0,
                },
                from,
                to,
            })
        }
        _ => unreachable!("no motion {name}"),
    }
}

/// The body of `name` placed by `placed`, and its depth read back through the placement.
fn placed_body(name: &str, placed: &Transform) -> (Brep, Depth) {
    let (mut b, depth) = body(name);
    b.transform(placed);
    let back = placed.inverse();
    let depth = match depth {
        Depth::Exact(d) => Depth::Exact(Box::new(move |p: Point3| d(back.point(p)))),
        Depth::Classified => Depth::Classified,
    };
    (b, depth)
}

/// The case `name`, its body, motion and variant parted by slashes, as the table names them.
pub(super) fn case(name: &str) -> Option<(Brep, Motion)> {
    let mut parts = name.split('/').map(str::trim);
    let (b, m, v) = (parts.next()?, parts.next()?, parts.next()?);
    let v = Variant::all().into_iter().find(|x| x.name() == v)?;
    let (m, placed) = motion_as(m, v)?;
    Some((placed_body(b, &placed).0, m))
}

/// A fixed sequence of numbers in [0, 1): the same points every run.
struct Seq(u64);

impl Seq {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Whether the motion covers points: by depth where it has a closed form, `Some(depth)`, or by the
/// body's classifier, `Some(±1)` held or not and `None` on its boundary.
struct Cover<'a> {
    depth: &'a Depth,
    rays: Option<Rays<'a>>,
    backs: Vec<crate::math::Transform>,
    motion: &'a Motion,
}

impl<'a> Cover<'a> {
    fn new(body: &'a Brep, depth: &'a Depth, motion: &'a Motion) -> Cover<'a> {
        let n = match depth {
            Depth::Exact(_) => 1024,
            Depth::Classified => 512,
        };
        let backs = (0..=n)
            .map(|k| motion.rate(k as f64 / n as f64).0.inverse())
            .collect();
        let rays = match depth {
            Depth::Exact(_) => None,
            Depth::Classified => Some(Rays::new(body).unwrap()),
        };
        Cover {
            depth,
            rays,
            backs,
            motion,
        }
    }

    fn at(&self, p: Point3) -> Option<f64> {
        match self.depth {
            Depth::Exact(d) => {
                let n = self.backs.len() - 1;
                let mut samples: Vec<(f64, usize)> = self
                    .backs
                    .iter()
                    .enumerate()
                    .map(|(k, b)| (d(b.point(p)), k))
                    .collect();
                samples.sort_by(|x, y| y.0.total_cmp(&x.0));
                let at = |t: f64| d(self.motion.rate(t).0.inverse().point(p));
                let mut best = samples[0].0;
                for &(_, k) in samples.iter().take(3) {
                    let g = 0.5 * (5f64.sqrt() - 1.0);
                    let (mut a, mut c) = (
                        (k.max(1) - 1) as f64 / n as f64,
                        (k + 1).min(n) as f64 / n as f64,
                    );
                    for _ in 0..60 {
                        let (x1, x2) = (c - g * (c - a), a + g * (c - a));
                        if at(x1) > at(x2) {
                            c = x2;
                        } else {
                            a = x1;
                        }
                    }
                    best = best.max(at(0.5 * (a + c)));
                }
                Some(best)
            }
            Depth::Classified => {
                let rays = self.rays.as_ref().expect("a classified body has its rays");
                let mut on = false;
                for b in &self.backs {
                    match rays.side(b.point(p)) {
                        Side::Inside => return Some(1.0),
                        Side::On => on = true,
                        Side::Outside => {}
                    }
                }
                (!on).then_some(-1.0)
            }
        }
    }
}

enum Outcome {
    Pass,
    Refused(String),
    Wrong(String),
    Invalid(String),
    Timeout,
    Panic(String),
}

/// The sweep of the case's body by its motion, under a run canceled after [`LIMIT`].
fn sweep(body: &Brep, motion: &Motion) -> Result<crate::Result<Brep>, String> {
    let ctx = crate::ctx::Ctx::new();
    let (done, wait) = mpsc::channel::<()>();
    let watch = ctx.clone();
    let dog = std::thread::spawn(move || {
        if wait.recv_timeout(LIMIT).is_err() {
            watch.cancel();
        }
    });
    let out = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::ctx::sweep::solid(&ctx, body, motion, "sw")
    }));
    let _ = done.send(());
    let _ = dog.join();
    out.map_err(|e| {
        e.downcast_ref::<String>()
            .cloned()
            .or_else(|| e.downcast_ref::<&str>().map(|s| (*s).to_string()))
            .unwrap_or_default()
    })
}

fn judge(case: &Case) -> (Outcome, Duration) {
    let (m, placed) = motion_as(case.motion, case.variant).expect("a case's variant applies");
    let (b, depth) = placed_body(case.body, &placed);
    let start = Instant::now();
    let swept = sweep(&b, &m);
    let took = start.elapsed();
    let swept = match swept {
        Err(p) => return (Outcome::Panic(p), took),
        Ok(Err(crate::Error::Canceled)) => return (Outcome::Timeout, took),
        Ok(Err(e)) => return (Outcome::Refused(e.to_string()), took),
        Ok(Ok(s)) => s,
    };
    (verdict(&b, &depth, &m, &swept), took)
}

/// The checks of a returned solid `swept` against what `body` swept by `m` covers.
fn verdict(b: &Brep, depth: &Depth, m: &Motion, swept: &Brep) -> Outcome {
    let (b, depth, m, swept) = (b, depth, m, swept.clone());
    let issues = crate::check::check(&swept);
    if let Some(first) = issues.first() {
        return Outcome::Invalid(format!("{} issues, first {first:?}", issues.len()));
    }
    let cover = Cover::new(b, depth, m);
    let exact = matches!(depth, Depth::Exact(_));
    let bb = crate::measure::bbox(&swept);
    let size = (bb.max - bb.min).norm();
    let off = 1e-4 * size;

    // Faces: the motion covers a point just inside each face and none just outside.
    let mut bad_faces = Vec::new();
    for f in swept.face_ids() {
        let face = swept.face(f);
        let out = if face.reversed { -1.0 } else { 1.0 };
        let mut bad = 0;
        let pts = crate::boolean::face_domain(&swept, f).interior_points();
        for uv in &pts {
            let p = face.surface.eval(uv.x, uv.y);
            let n = face.surface.normal(uv.x, uv.y) * out;
            let (o, i) = (cover.at(p + n * off), cover.at(p - n * off));
            if o.is_some_and(|d| d > 0.0) || i.is_some_and(|d| d < 0.0) {
                bad += 1;
            }
        }
        if bad > 0 {
            bad_faces.push(format!(
                "{}/{} on {:?}",
                bad,
                pts.len(),
                face.surface.kind()
            ));
        }
    }

    // Through the box the body passes through: the solid holds what the motion covers.
    let (mut lo, mut hi) = (bb.min, bb.max);
    for k in 0..=64 {
        let place = m.rate(k as f64 / 64.0).0;
        let body_box = crate::measure::bbox(b);
        for c in 0..8 {
            let corner = Point3::new(
                if c & 1 == 0 {
                    body_box.min.x
                } else {
                    body_box.max.x
                },
                if c & 2 == 0 {
                    body_box.min.y
                } else {
                    body_box.max.y
                },
                if c & 4 == 0 {
                    body_box.min.z
                } else {
                    body_box.max.z
                },
            );
            let q = place.point(corner);
            lo = Point3::new(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
            hi = Point3::new(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
        }
    }
    let pad = (hi - lo) * 0.02;
    let (lo, hi) = (lo - pad, hi + pad);
    let rays = match Rays::new(&swept) {
        Ok(r) => r,
        Err(e) => return Outcome::Invalid(format!("no classifier: {e}")),
    };
    let n = if exact { 3000 } else { 400 };
    let mut seq = Seq(0x5eed);
    let (mut covered, mut counted, mut disagree) = (0usize, 0usize, Vec::new());
    for _ in 0..n {
        let p = Point3::new(
            lo.x + (hi.x - lo.x) * seq.next(),
            lo.y + (hi.y - lo.y) * seq.next(),
            lo.z + (hi.z - lo.z) * seq.next(),
        );
        let Some(d) = cover.at(p) else { continue };
        if exact && d.abs() <= off {
            continue;
        }
        let held = match rays.side(p) {
            Side::On => continue,
            Side::Inside => true,
            Side::Outside => false,
        };
        counted += 1;
        if d > 0.0 {
            covered += 1;
        }
        if held != (d > 0.0) {
            disagree.push(p);
        }
    }
    let box_volume = (hi.x - lo.x) * (hi.y - lo.y) * (hi.z - lo.z);
    let share = covered as f64 / counted.max(1) as f64;
    let estimate = share * box_volume;
    let sigma = box_volume * (share * (1.0 - share) / counted.max(1) as f64).sqrt();
    let volume = crate::measure::volume(&swept);
    let volume_off = (volume - estimate).abs() > 4.0 * sigma + 1e-3 * volume;

    let mut wrong = Vec::new();
    if !bad_faces.is_empty() {
        wrong.push(format!("faces off the boundary: {}", bad_faces.join(", ")));
    }
    if !disagree.is_empty() {
        wrong.push(format!(
            "{} of {counted} points held wrongly, e.g. {:?}",
            disagree.len(),
            disagree[0]
        ));
    }
    if volume_off {
        wrong.push(format!(
            "volume {volume:.4} against {estimate:.4} ± {sigma:.4}"
        ));
    }
    if wrong.is_empty() {
        Outcome::Pass
    } else {
        Outcome::Wrong(wrong.join("; "))
    }
}

#[test]
#[ignore = "a catalogue run by hand: some minutes"]
fn sweep_catalogue() {
    let cases: Vec<Case> = bodies()
        .into_iter()
        .flat_map(|b| {
            motions().into_iter().flat_map(move |m| {
                Variant::all()
                    .into_iter()
                    .filter(move |&v| motion_as(m, v).is_some())
                    .map(move |v| Case {
                        body: b,
                        motion: m,
                        variant: v,
                    })
            })
        })
        .collect();
    let next = Mutex::new(0usize);
    let results: Mutex<Vec<(usize, Outcome, Duration)>> = Mutex::new(Vec::new());
    let workers = std::thread::available_parallelism().map_or(4, |n| n.get());
    std::thread::scope(|s| {
        for _ in 0..workers.min(cases.len()) {
            s.spawn(|| {
                loop {
                    let k = {
                        let mut n = next.lock().unwrap();
                        let k = *n;
                        *n += 1;
                        k
                    };
                    let Some(case) = cases.get(k) else { break };
                    let (outcome, took) = judge(case);
                    results.lock().unwrap().push((k, outcome, took));
                }
            });
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by_key(|r| r.0);
    let mut counts = std::collections::BTreeMap::<&str, usize>::new();
    let mut reasons = std::collections::BTreeMap::<String, Vec<String>>::new();
    eprintln!(
        "\n{:<14} {:<16} {:<14} {:>7}  outcome",
        "body", "motion", "variant", "seconds"
    );
    for (k, outcome, took) in &results {
        let case = &cases[*k];
        let (word, detail) = match outcome {
            Outcome::Pass => ("pass", String::new()),
            Outcome::Refused(r) => ("refused", r.clone()),
            Outcome::Wrong(w) => ("WRONG", w.clone()),
            Outcome::Invalid(i) => ("INVALID", i.clone()),
            Outcome::Timeout => ("timeout", String::new()),
            Outcome::Panic(p) => ("PANIC", p.clone()),
        };
        *counts.entry(word).or_default() += 1;
        if let Outcome::Refused(r) = outcome {
            reasons.entry(r.clone()).or_default().push(format!(
                "{} / {} / {}",
                case.body,
                case.motion,
                case.variant.name()
            ));
        }
        eprintln!(
            "{:<14} {:<16} {:<14} {:>7.1}  {word} {detail}",
            case.body,
            case.motion,
            case.variant.name(),
            took.as_secs_f64()
        );
    }
    eprintln!("\n{} cases: {counts:?}", results.len());
    eprintln!("\nrefusals by reason:");
    for (r, list) in &reasons {
        eprintln!("  {} × {r}\n      {}", list.len(), list.join(", "));
    }
}

// The judge itself: solids known to be wrong are reported wrong. The block unswept, and the block
// swept through half the turn, are each judged against the whole turn.
#[test]
fn the_catalogue_judge_reports_a_wrong_solid() {
    let (b, depth) = body("block");
    let m = motion("turn 90");
    let half = Motion::Turn {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        from: 0.0,
        to: 45f64.to_radians(),
    };
    let short = crate::sweep::solid(&b, &half, "sw").unwrap();
    for (what, solid) in [("unswept", &b), ("half the turn", &short)] {
        let v = verdict(&b, &depth, &m, solid);
        assert!(matches!(v, Outcome::Wrong(_)), "{what}: not reported wrong");
    }
    let whole = crate::sweep::solid(&b, &m, "sw").unwrap();
    assert!(matches!(verdict(&b, &depth, &m, &whole), Outcome::Pass));
}
