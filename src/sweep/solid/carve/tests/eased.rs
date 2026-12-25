//! Bodies whose faces go over into each other smoothly along an edge that is no line and no circle,
//! and edges tangent to within the tolerance and no better.

use super::{
    Carve,
    build::{proved_at, run, topped_block},
    corner, tumble, wavy_bar_of,
};
use crate::{
    blend,
    ctx::Ctx,
    geom::{Curve, NurbsCurve, NurbsSurface, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    sweep::solid::{
        carve::{
            turn,
            walk::{Con, Net},
        },
        moving,
    },
    tol,
    topo::{Brep, EdgeId},
};

/// The bar with a spline side, the edge between that and its end rounded by the kernel's own rolling
/// ball: the round's contacts are splines, fitted.
pub(super) fn rounded_bar() -> Brep {
    rounded_bar_of(1.0, 0.3)
}

/// [`rounded_bar`], `scale` the trim tests' size and rounded by a ball of the radius `radius`.
pub(super) fn rounded_bar_of(scale: f64, radius: f64) -> Brep {
    let bar = wavy_bar_of(scale);
    let end = |e: &EdgeId| {
        let (e, z) = (bar.edge(*e), corner().origin.z);
        !matches!(e.curve, Some(Curve::Line(_))) && bar.vertex(e.start).point.z > z + 1.0
    };
    let edges: Vec<EdgeId> = bar.edge_ids().filter(end).collect();
    assert_eq!(edges.len(), 1);
    blend::fillet_edges(&bar, &edges, radius, "round").unwrap()
}

/// A sector of an upright cylinder on an ellipse, its wall going over into a vault that leans in to
/// its flat top: the edge between the two is an arc of the ellipse, tangent to both all along.
pub(super) fn vault() -> Brep {
    use crate::geom::{Ellipse, Plane};
    use crate::sew::{Piece, Span, sew};
    let o = corner().origin;
    let (major, minor) = (1.2, 0.8);
    let (from, to) = (0.3f64, 1.5f64);
    let (mid, half) = (0.5 * (from + to), 0.5 * (to - from));
    // At `z` over the ellipse drawn in by `s` to its axis.
    let at = |t: f64, r: f64, s: f64, z: f64| {
        o + Vec3::new(major * s * r * t.cos(), minor * s * r * t.sin(), z)
    };
    // The arc's own three control points, the middle one of the weight cos(half).
    let row = |s: f64, z: f64| {
        [
            at(from, 1.0, s, z),
            at(mid, 1.0 / half.cos(), s, z),
            at(to, 1.0, s, z),
        ]
    };
    let bezier = |p: usize| [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let patch = |rows: &[[Point3; 3]]| {
        let n = rows.len();
        let net = (0..3)
            .flat_map(|i| rows.iter().map(move |r| r[i]))
            .collect();
        let weights = [1.0, half.cos(), 1.0]
            .into_iter()
            .flat_map(|w| vec![w; n])
            .collect();
        let knots = (bezier(2), bezier(n - 1));
        NurbsSurface::new((2, n - 1), knots, (3, n), net, Some(weights)).unwrap()
    };
    let rows = [(1.0, 0.0), (1.0, 0.7), (1.0, 1.0), (0.7, 1.2)].map(|(s, z)| row(s, z));
    let arc = |s: f64, z: f64, back: bool| {
        let e = Curve::Ellipse(Ellipse {
            frame: Frame::WORLD.translated(o + Vec3::new(0.0, 0.0, z)),
            major: major * s,
            minor: minor * s,
        });
        if back {
            Span::new(e, to, from)
        } else {
            Span::new(e, from, to)
        }
    };
    let line = |a: Point3, b: Point3| Span::line(a, b).unwrap();
    let flat = |spans: Vec<Span>, z: Vec3, name: &str| {
        let frame = Frame::from_axis(spans[0].curve.eval(spans[0].t0), z).unwrap();
        Piece::bounded(Surface::Plane(Plane { frame }), vec![spans], name)
    };
    let axis = |z: f64| o + Vec3::new(0.0, 0.0, z);
    let profile = |i: usize, back: bool| {
        let c =
            NurbsCurve::new(2, bezier(2), vec![rows[1][i], rows[2][i], rows[3][i]], None).unwrap();
        let c = Curve::Nurbs(Box::new(c));
        if back {
            Span::new(c, 1.0, 0.0)
        } else {
            Span::new(c, 0.0, 1.0)
        }
    };
    let side = |i: usize| {
        vec![
            line(axis(0.0), rows[0][i]),
            line(rows[0][i], rows[1][i]),
            profile(i, false),
            line(rows[3][i], axis(1.2)),
            line(axis(1.2), axis(0.0)),
        ]
    };
    let out = |t: f64| {
        Vec3::new(major * t.cos(), minor * t.sin(), 0.0)
            .cross(Vec3::Z)
            .unit()
            .unwrap()
    };
    let wall = vec![
        arc(1.0, 0.0, false),
        line(rows[0][2], rows[1][2]),
        arc(1.0, 0.7, true),
        line(rows[1][0], rows[0][0]),
    ];
    let vault = vec![
        arc(1.0, 0.7, false),
        profile(2, false),
        arc(0.7, 1.2, true),
        profile(0, true),
    ];
    let pieces = [
        Piece::bounded(
            Surface::Nurbs(Box::new(patch(&rows[..2]))),
            vec![wall],
            "wall",
        ),
        Piece::bounded(
            Surface::Nurbs(Box::new(patch(&rows[1..]))),
            vec![vault],
            "vault",
        ),
        flat(
            vec![
                line(axis(0.0), rows[0][0]),
                arc(1.0, 0.0, false),
                line(rows[0][2], axis(0.0)),
            ],
            -Vec3::Z,
            "low",
        ),
        flat(
            vec![
                line(axis(1.2), rows[3][0]),
                arc(0.7, 1.2, false),
                line(rows[3][2], axis(1.2)),
            ],
            Vec3::Z,
            "top",
        ),
        flat(side(0), out(from), "from"),
        flat(side(2), -out(to), "to"),
    ];
    sew(&pieces, 1e-9, "vault").unwrap()
}

const TAUS: [f64; 4] = [0.0, 0.3, 0.5, 1.0];

/// The greatest angle between the normals of the two faces of `e`, of a thousand read along it.
fn turned(b: &Brep, e: EdgeId) -> f64 {
    let &[c, d] = b.edge_uses(e) else {
        return 0.0;
    };
    let (lo, hi) = b.edge(e).range;
    let curve = b.edge(e).curve.as_ref().unwrap();
    let normal = |c, p: Point3| {
        let f = b.face(b.coedge_face(c));
        let q = f.surface.project(p);
        f.surface.normal(q.x, q.y) * if f.reversed { -1.0 } else { 1.0 }
    };
    (0..=1000)
        .map(|k| curve.eval(lo + (hi - lo) * f64::from(k) / 1000.0))
        .map(|p| (normal(c, p), normal(d, p)))
        .map(|(m, n)| m.cross(n).norm().atan2(m.dot(n)))
        .fold(0.0, f64::max)
}

/// A round the kernel rolls is tangent to its faces to within what it is fitted to, and no edge of it is
/// taken to be smooth over a part alone.
#[test]
fn a_rolled_rounds_contacts_are_smooth_all_along() {
    let b = rounded_bar();
    let turns: Vec<f64> = b.edge_ids().map(|e| turned(&b, e)).collect();
    let short = |t: &&f64| **t > tol::ANGULAR && **t <= tol::TANGENT;
    assert_eq!(turns.iter().filter(short).count(), 2, "{turns:?}");
    assert!(turn::parted(&b).unwrap().is_none());
}

/// The height over a smooth edge's side is nothing on the edge, more on the one face and less on the
/// other, and its slope is what its differences say, on a spline and on an ellipse.
#[test]
fn a_smooth_edges_side_parts_its_faces() {
    for (body, kind) in [(rounded_bar(), "bspline"), (vault(), "ellipse")] {
        let motion = tumble(40.0);
        let carve = Carve::new(&body, &motion).unwrap();
        let sheets = moving::all_sheets(&body, &motion).unwrap().unwrap();
        let net = Net::new(&Ctx::NONE, &carve, &body, sheets, carve.size / 32.0).unwrap();
        let mut read = 0;
        for (e, ed) in net.edges.iter().enumerate() {
            if ed.side.is_none() {
                continue;
            }
            assert_eq!(ed.curve.kind(), kind);
            for k in 1..20 {
                let t = ed.range.0 + (ed.range.1 - ed.range.0) * f64::from(k) / 20.0;
                let y = ed.curve.eval(t);
                let signs = ed.faces.map(|f| {
                    let s = net.cap_sheet(f, 0.0).unwrap();
                    let at = |y: Point3| net.inverse(s, 0.0, y, None).unwrap();
                    let height = |q: Vec2| net.con(s, q, Con::Side(e)).unwrap();
                    assert!(height(at(y)).0.abs() <= tol::LINEAR);
                    let far = 1e-2;
                    let q = at(y + Net::into(&net, f, e, y).unit().unwrap() * far);
                    let (h, slope) = height(q);
                    // The way across is as long as the height is, but for how the face bends.
                    assert!((h.abs() - far).abs() <= 0.05 * far, "{h}");
                    // Long enough that what the nearest place is found to does not tell.
                    let step = 1e-4;
                    for (d, own) in [
                        (Vec2::new(step, 0.0), slope.x),
                        (Vec2::new(0.0, step), slope.y),
                    ] {
                        let told = (height(q + d).0 - height(q - d).0) / (2.0 * step);
                        assert!((told - own).abs() <= 1e-6, "{told} and {own}");
                    }
                    read += 1;
                    h > 0.0
                });
                assert_ne!(signs[0], signs[1]);
            }
        }
        assert!(read >= 2 * 19, "{read}");
    }
}

/// [`topped_block`] whose patch is flat, and falls away from the line by the angle `turn`.
fn creased(turn: f64) -> Brep {
    let knots = || vec![0.0, 0.0, 1.0, 1.0];
    let net = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)]
        .map(|(x, y)| Point3::new(x, y, 1.0 - y * turn))
        .to_vec();
    topped_block(NurbsSurface::new((1, 1), (knots(), knots()), (2, 2), net, None).unwrap())
}

/// A crease the carve takes for smooth, just under the tolerance, changes the swept solid by what one it
/// takes for a crease, just over it, does, each for its angle: what the edge's own sheet adds is nothing
/// beside it.
#[test]
fn a_crease_within_the_tolerance_is_swept_as_one_past_it_is() {
    let volume = |share: f64| {
        let (body, motion) = (creased(share * tol::TANGENT), tumble(40.0));
        let side = Carve::new(&body, &motion).unwrap().size / 64.0;
        measure::volume(&run(&body, &motion, side).0.unwrap())
    };
    let flat = volume(0.0);
    let [under, over] = [0.9, 1.1].map(|share| (volume(share) - flat) / share);
    assert!(
        over < 0.0 && (under / over - 1.0).abs() <= 1e-2,
        "{under:e} {over:e}"
    );
}

/// A spline turns a corner where its control polygon does at a point it passes through, and at its ends
/// where it closes; a round's straight run into it is none.
#[test]
fn a_splines_corners_are_found_with_their_mean_ways() {
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let spline = |points: Vec<Point3>| {
        let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
        Curve::Nurbs(Box::new(NurbsCurve::new(2, knots, points, None).unwrap()))
    };
    let corners = |points, closed| turn::corners(&spline(points), (0.0, 1.0), closed).unwrap();
    let along = vec![
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(2.0, 0.0),
        p(3.0, 0.0),
        p(4.0, 1.0),
    ];
    assert_eq!(corners(along, false), []);
    let bent = vec![
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(2.0, 0.0),
        p(2.0, 1.0),
        p(3.0, 2.0),
    ];
    let mean = Vec3::new(1.0, 1.0, 0.0).unit().unwrap();
    let [(t, way)] = corners(bent, false)[..] else {
        panic!("one corner");
    };
    assert_eq!(t, 0.5);
    assert!((way - mean).norm() <= 1e-15);
    // Out along x, back along -y.
    let drop = vec![
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(1.0, 1.0),
        p(1.0, 2.0),
        p(0.0, 2.0),
    ];
    assert_eq!(corners(drop, false), []);
    let shut = vec![
        p(0.0, 0.0),
        p(1.0, 0.0),
        p(1.0, 1.0),
        p(1.0, 2.0),
        p(0.0, 1.0),
    ];
    let ends = corners(shut, true);
    assert_eq!(ends.iter().map(|c| c.0).collect::<Vec<_>>(), [0.0, 1.0]);
}

#[test]
#[ignore = "about 12 s: a bar with a rounded spline edge, carved at 1/64 and 1/128"]
fn a_carved_bar_with_a_rounded_spline_edge_holds_it_and_is_bounded_by_its_reach() {
    proved_at([64.0, 128.0], &rounded_bar(), &tumble(40.0), &TAUS);
}

#[test]
#[ignore = "about 1 s: a vault on an elliptic wall, carved at 1/32 and 1/64"]
fn a_carved_vault_on_an_ellipse_holds_it_and_is_bounded_by_its_reach() {
    proved_at([32.0, 64.0], &vault(), &tumble(40.0), &TAUS);
}
