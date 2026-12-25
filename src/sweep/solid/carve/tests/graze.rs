//! Spline faces whose grazing curves are no graph over either of their parameters.

use super::super::{
    Carve,
    build::Report,
    sized,
    walk::{Con, Net, Sys},
};
use crate::{
    ctx::Ctx as Run,
    geom::{BSpline, NurbsSurface},
    loft::{LoftOptions, Section, loft_with},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    numeric::jet::Jet,
    profile::{NamedSegment, Profile, Segment},
    sew::{Piece, Span, sew},
    sweep::{
        Motion,
        solid::{
            funnel::{self, Charted},
            moving::{all_sheets, parted_sheets},
            trim::tests::cubic_knots,
        },
    },
    topo::Brep,
};

/// A block 6 by 6 by 1 whose top bears a bell `high` in its middle: a bicubic over the square whose
/// control points, seven each way over knots of even spacing, all lie in a plane but the middle one's.
pub(super) fn bell(high: f64) -> Brep {
    let knots = cubic_knots(&[0.25, 0.5, 0.75]);
    // Their knots' means, by which the net is the square's own parameters.
    let at: Vec<f64> = (1..8)
        .map(|i| 2.0 * (knots[i] + knots[i + 1] + knots[i + 2]) - 3.0)
        .collect();
    let net = (0..49)
        .map(|k| Point3::new(at[k / 7], at[k % 7], if k == 24 { high } else { 0.0 }))
        .collect();
    let top = NurbsSurface::new((3, 3), (knots.clone(), knots), (7, 7), net, None).unwrap();
    let p = |x: f64, y: f64, z: f64| Point3::new(3.0 * x, 3.0 * y, z);
    let ring = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let mut pieces = vec![Piece::whole(top, "bell").unwrap()];
    let lines = |pts: &[Point3]| -> Vec<Span> {
        (0..pts.len())
            .map(|i| Span::line(pts[i], pts[(i + 1) % pts.len()]).unwrap())
            .collect()
    };
    let next = ring.iter().cycle().skip(1);
    for (&(a, b), &(c, d)) in ring.iter().zip(next) {
        let side = lines(&[p(a, b, -1.0), p(c, d, -1.0), p(c, d, 0.0), p(a, b, 0.0)]);
        pieces.push(Piece::planar(vec![side], "side").unwrap());
    }
    let low: Vec<Point3> = ring.iter().rev().map(|&(x, y)| p(x, y, -1.0)).collect();
    pieces.push(Piece::planar(vec![lines(&low)], "low").unwrap());
    sew(&pieces, 1e-9, "bell").unwrap()
}

/// Up by 12 and tipped over by `deg` as it goes, about a line askew of the bell's own.
pub(super) fn tipped(deg: f64) -> Motion {
    Motion::Then(
        Box::new(Motion::Turn {
            origin: Point3::new(0.2, 0.1, 0.0),
            axis: Vec3::new(1.0, 0.3, 0.1),
            from: 0.0,
            to: deg.to_radians(),
        }),
        Box::new(Motion::Slide(Vec3::new(0.0, 0.0, 12.0))),
    )
}

// The bell's grazing curves turn back along both its parameters, so that a graph along either is refused
// at a fold where the funnel is as smooth as elsewhere. Read by its steepest coordinate it takes boxes
// no smaller than its gradient's turning asks for, a sixty-fourth of the prism's sides here.
#[test]
fn a_bells_funnel_is_read_by_its_steepest_coordinate() {
    let (body, motion) = (bell(3.0), tipped(75.0));
    let top = &body.face(body.face_ids().next().unwrap()).surface;
    let uv = (Vec2::ZERO, Vec2::new(1.0, 1.0));
    let one = funnel::solve_either(&Run::NONE, top, uv, &motion, (0.0, 1.0), false);
    assert!(one.is_err_and(|e| e.to_string().contains("may be singular")));
    let Charted::Steepest(read) =
        funnel::charted(&Run::NONE, top, uv, &motion, (0.0, 1.0)).unwrap()
    else {
        panic!("a graph along one parameter");
    };
    let sides = read
        .sheets
        .iter()
        .flat_map(|s| (0..3).map(|k| s.hi[k] - s.lo[k]));
    let least = sides.fold(f64::INFINITY, f64::min);
    assert!(least >= 1.0 / 64.0, "{least}");
}

// The parts of a bell's grazing set where its rate is steepest along `u`, `v` or `τ`, each over the
// other two: every point of one grazes, its derivatives and those of its sides are what they show, and at
// a side where it goes over into another part the other has the same point.
#[test]
fn a_bells_grazing_sheets_go_over_into_each_other() {
    let (body, motion) = (bell(3.0), tipped(75.0));
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let (mut parts, mut along) = (Vec::new(), Vec::new());
    for sh in &sheets {
        if let Some(solved) = sh.solved() {
            parts.push(sh);
            along.push(solved.0.along);
        }
    }
    along.dedup();
    assert_eq!(along, [0, 1, 2]);
    let near = |a: f64, b: f64, size: f64| assert!((a - b).abs() <= 1e-5 * (1.0 + size), "{a} {b}");
    let (mut read, mut crossed) = (0, 0);
    let n = 40;
    for sh in &parts {
        let (boxes, surface) = sh.solved().unwrap();
        let at = |q: Vec2| Some(sh.solved_jet(q)?.map(|x| x.value()));
        let past = |at: [f64; 3]| boxes.past(surface, &motion, at, None).unwrap();
        let size = sh.hi - sh.lo;
        let place = |i: usize, j: usize| {
            sh.lo + Vec2::new(size.x * (i as f64 + 0.5), size.y * (j as f64 + 0.5)) / n as f64
        };
        for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
            let q = place(i, j);
            let Some(jet) = sh.solved_jet(q) else {
                continue;
            };
            let c = jet.map(|x| x.value());
            let y = surface.eval(c[0], c[1]);
            let rate = surface
                .normal(c[0], c[1])
                .dot(motion.body_twist(c[2]).at(y));
            assert!(rate.abs() <= 1e-12, "{rate:e} at {q:?}");
            if past(c) > 0.0 {
                continue;
            }
            read += 1;
            let h = 1e-6;
            for (k, way) in [Vec2::new(h, 0.0), Vec2::new(0.0, h)]
                .into_iter()
                .enumerate()
            {
                let (Some(a), Some(b)) = (at(q - way), at(q + way)) else {
                    continue;
                };
                for m in 0..3 {
                    let d = jet[m].grad()[k];
                    near((b[m] - a[m]) / (2.0 * h), d, d.abs());
                }
                let (Some(a), Some(b)) = (sh.d1(q - way), sh.d1(q + way)) else {
                    continue;
                };
                let (_, u, v) = sh.d1(q).unwrap();
                let shown = (b.0 - a.0) / (2.0 * h);
                near(shown.dist([u, v][k]), 0.0, shown.norm());
            }
            for side in boxes.sides() {
                let (value, slopes) = boxes.side(surface, &motion, c, side).unwrap();
                for k in 0..3 {
                    let read = |by: f64| {
                        let mut c = c;
                        c[k] += by;
                        boxes.side(surface, &motion, c, side).unwrap().0
                    };
                    near((read(h) - read(-h)) / (2.0 * h), slopes[k], slopes[k].abs());
                }
                assert_eq!(value > 0.0, !side.1);
            }
            // The next place along, where that is another's.
            let next = place(i + 1, j);
            let Some(there) = at(next).filter(|&c| past(c) > 0.0 && c[2] < 1.0 && boxes.reaches(c))
            else {
                continue;
            };
            let holds = parts.iter().filter(|o| {
                let (b, s) = o.solved().unwrap();
                let q = b.place(Vec2::new(there[0], there[1]), there[2]);
                let same = |c: [Jet; 3]| (0..3).all(|k| (c[k].value() - there[k]).abs() <= 1e-9);
                b.past(s, &motion, there, None) == Some(0.0) && o.solved_jet(q).is_some_and(same)
            });
            assert_eq!(holds.count(), 1, "{there:?}");
            crossed += 1;
        }
    }
    assert!(read > 500 && crossed > 20, "{read} {crossed}");
}

// Where the fold of a grazing sheet crosses a knot of its face the fold's turn jumps, here from under zero
// to over it: a swallowtail with no place at which the turn is zero. The sheet's crossing with
// itself starts there.
#[test]
fn a_swallowtail_on_a_knot_is_found() {
    let (body, motion) = (bell(3.0), tipped(80.0));
    let carve = Carve::new(&body, &motion).unwrap();
    let sheets = all_sheets(&body, &motion).unwrap().unwrap();
    let net = Net::new(&Run::NONE, &carve, &body, sheets, 0.4).unwrap();
    let steepest_u = |s: &usize| {
        let of = net.sheets[*s].solved();
        of.is_some_and(|(b, _)| {
            b.along == 0 && b.rising && b.past_knots([0.78, 0.25, 0.87], None) == 0.0
        })
    };
    let s = (0..net.sheets.len()).find(steepest_u).unwrap();
    let f = net.face_of(s).unwrap();
    let sys = Sys::Cross(s, s);
    let m = net.pinch(sys).unwrap();
    // Two places either side of the knot at 0.25, whose middle is off it.
    let from = [Vec2::new(0.869, 0.246), Vec2::new(0.870, 0.258)];
    let w = net.pinched(sys, m, from).unwrap().q[0];
    assert!(
        (w.y - 0.25).abs() <= 1e-9 && (w.x - 0.87).abs() <= 1e-3,
        "{w:?}"
    );
    let read = |c: Con, by: f64| net.con(s, w + Vec2::new(0.0, by), c).unwrap().0;
    assert!(read(Con::Bend(f), 0.0).abs() <= 1e-6 * read(Con::Bend(f), 1e-3).abs());
    assert!(read(Con::Turn(f), -1e-4) * read(Con::Turn(f), 1e-4) < 0.0);
}

// What a carve needs of a body's grazing curves is their sheets. The first two were refused where the body was
// also cut along the curves at the motion's ends, for a curve that left its face, and the third for one
// whose fit did not come near it; the others where the funnel is no graph along one parameter.
#[test]
fn a_bar_with_a_rounded_spline_edge_has_its_grazing_sheets() {
    for (scale, radius, deg) in [
        (1.0, 0.2, 10.0),
        (1.0, 0.24, 10.0),
        (1.4, 0.3, 55.0),
        (1.0, 0.2, 120.0),
        (1.4, 0.24, 75.0),
    ] {
        let body = super::eased::rounded_bar_of(scale, radius);
        let sheets = all_sheets(&body, &super::tumble(deg));
        assert!(sheets.is_ok_and(|s| s.is_some()), "{scale} {radius} {deg}");
    }
}

/// A keel: a loft between two outlines, each a line and a spline whose inner knots are double, so that its
/// curvature jumps there.
fn keel() -> Brep {
    let section = |z: f64, by: f64| {
        let ctrl = [
            (-3.0, 0.0),
            (-3.0, 1.2),
            (-1.6, 1.8),
            (0.4, 1.7),
            (1.8, 1.5),
            (3.0, 0.9),
            (3.0, 0.0),
        ];
        // The control points either side of a double knot lie on one line through it.
        let ctrl = ctrl.map(|(x, y)| Vec3::new(x * by, y * by, 0.0)).to_vec();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
        let curve = BSpline::new(3, knots, ctrl).unwrap();
        let outline = vec![
            NamedSegment::new(
                Segment::Spline {
                    curve,
                    reversed: true,
                },
                "side",
            ),
            NamedSegment::line(Vec2::new(-3.0 * by, 0.0), Vec2::new(3.0 * by, 0.0), "flat"),
        ];
        let plane = Frame::WORLD.translated(Vec3::new(0.0, 0.0, z));
        Section::new(Profile::outline(outline), plane)
    };
    let sections = [section(0.0, 1.0), section(2.0, 1.2), section(4.0, 1.1)];
    loft_with(&sections, None, false, &LoftOptions::default(), "keel").unwrap()
}

// Across a double knot the keel's grazing sheet has a crease, which no fit goes over: refused whole, it is
// parted there.
#[test]
#[ignore = "about 15 s: a loft whose curvature jumps at its knots, carved twice"]
fn a_keel_whose_curvature_jumps_is_carved() {
    let body = keel();
    // Along its flat side, turning as it goes, so that the grazing curve crosses the knots.
    let turn = Motion::Turn {
        origin: Point3::new(0.5, 0.2, 1.0),
        axis: Vec3::new(0.1, 0.2, 1.0),
        from: 0.0,
        to: 20f64.to_radians(),
    };
    let motion = Motion::Then(
        Box::new(turn),
        Box::new(Motion::Slide(Vec3::new(8.0, 2.0, 1.0))),
    );
    let whole = all_sheets(&body, &motion).unwrap().unwrap().len();
    let parted = parted_sheets(&body, &motion).unwrap().unwrap().len();
    assert!(parted > whole, "{whole} {parted}");
    carved(&body, &motion, 13);
}

/// The body carved: of so many faces, valid, bounded by the body's reach, and holding the body.
fn carved(body: &Brep, motion: &Motion, faces: usize) {
    let mut rep = Report::default();
    let swept = sized::sweep_told(&Run::new(), body, motion, "sw", &mut rep, false).unwrap();
    assert_eq!(crate::check::check(&swept), []);
    let v = measure::volume(&swept);
    assert!(rep.removed <= v && v <= rep.removed + rep.wall, "{v}");
    assert_eq!(swept.face_ids().count(), faces);
    super::build::bounds_the_reach(&swept, body, motion);
    super::build::holds_the_body(&swept, body, motion, &[0.0, 0.3, 0.6, 0.8, 1.0]);
}

#[test]
fn a_carved_bar_barely_turned_holds_it_and_is_bounded_by_its_reach() {
    let body = super::eased::rounded_bar_of(1.0, 0.2);
    carved(&body, &super::tumble(10.0), 17);
}

#[test]
#[ignore = "about 15 s: a bell whose grazing set takes parts along all three coordinates, either side of a \
            knot, and crosses itself, carved"]
fn a_carved_bell_tipped_over_holds_it_and_is_bounded_by_its_reach() {
    carved(&bell(3.0), &tipped(70.0), 24);
}
