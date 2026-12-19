//! Chamfers and fillets on small swept solids against closed-form volume and area, each result
//! checked valid and watertight, with the blend faces named by the operation.

mod common;
use std::f64::consts::{FRAC_PI_2, PI};

use springrep::{
    Error,
    blend::{chamfer, fillet, fillet_edges, fillet_variable},
    boolean::{difference, union},
    check,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::{self, sphere},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    tol,
    topo::Brep,
};

const COARSE: MeshOptions = MeshOptions::new(0.2, 0.5);

fn at_z(z: f64) -> Frame {
    Frame::new(Vec3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn block(id: &str, w: f64, d: f64, h: f64) -> Brep {
    extrude(
        &Profile::rect(Vec2::new(w / 2.0, d / 2.0), w, d),
        &at_z(0.0),
        h,
        id,
    )
    .unwrap()
}

fn disc(id: &str, z: f64, diameter: f64, h: f64) -> Brep {
    extrude(&Profile::circle(Vec2::ZERO, diameter), &at_z(z), h, id).unwrap()
}

fn assert_solid(b: &Brep, volume: f64, area: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    let a = measure::area(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert!((a - area).abs() <= 1e-9 * area, "area {a} vs {area}");
    let m = mesh::tessellate(b, &COARSE).unwrap();
    for s in b.solid_ids() {
        assert!(mesh::report(b, &m, s).watertight());
    }
}

fn names(b: &Brep, name: &str) -> usize {
    b.name_counts().get(name).copied().unwrap_or(0)
}

fn kinds(b: &Brep, kind: &str) -> usize {
    b.face_ids()
        .filter(|&f| b.face(f).surface.kind() == kind)
        .count()
}

#[test]
fn a_straight_convex_edge_takes_a_cylinder_fillet() {
    let b = fillet(
        &block("box", 40.0, 30.0, 20.0),
        &[("box.end", "box.v_min")],
        5.0,
        "f",
    )
    .unwrap();
    let spandrel = 25.0 * (1.0 - PI / 4.0);
    let area = 5200.0 - 2.0 * 5.0 * 40.0 - 2.0 * spandrel + PI / 2.0 * 5.0 * 40.0;
    assert_solid(&b, 24000.0 - spandrel * 40.0, area);
    assert_eq!(b.face_count(), 7);
    assert_eq!(kinds(&b, "cylinder"), 1);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "box.end"), 1);
}

#[test]
fn a_straight_concave_edge_takes_a_fillet_that_adds_material() {
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(40.0, 0.0),
        Vec2::new(40.0, 10.0),
        Vec2::new(10.0, 10.0),
        Vec2::new(10.0, 30.0),
        Vec2::new(0.0, 30.0),
    ];
    let names_in = ["e0", "e1", "e2", "e3", "e4", "e5"];
    let ell = extrude(&Profile::polygon(&pts, &names_in), &at_z(0.0), 20.0, "l").unwrap();
    let b = fillet(&ell, &[("l.e2", "l.e3")], 4.0, "f").unwrap();
    let spandrel = 16.0 * (1.0 - PI / 4.0);
    let area = 2.0 * (600.0 + spandrel) + 20.0 * (140.0 - 8.0 + 2.0 * PI);
    assert_solid(&b, 600.0 * 20.0 + spandrel * 20.0, area);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "l.e2"), 1);
}

#[test]
fn a_circular_edge_takes_a_cone_chamfer() {
    let b = chamfer(
        &disc("c", 0.0, 40.0, 20.0),
        &[("c.end", "c.side")],
        2.0,
        "ch",
    )
    .unwrap();
    let volume = PI * 400.0 * 18.0 + PI * 2.0 / 3.0 * (400.0 + 360.0 + 324.0);
    let area = 400.0 * PI + 2.0 * PI * 20.0 * 18.0 + 324.0 * PI + PI * 38.0 * 2.0 * 2f64.sqrt();
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "cone"), 1);
    assert_eq!(names(&b, "ch.bevel_0"), 1);
}

#[test]
fn a_concave_circular_edge_takes_a_torus_fillet() {
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 60.0),
        &at_z(0.0),
        10.0,
        "plate",
    )
    .unwrap();
    let body = union(&plate, &disc("boss", 10.0, 20.0, 10.0)).unwrap();
    let b = fillet(&body, &[("plate.end", "boss.side")], 3.0, "f").unwrap();
    // Pappus: the spandrel's centroid sits 3·(10 − 3π)/(12 − 3π) from the corner, in ρ and z.
    let spandrel = 9.0 * (1.0 - PI / 4.0);
    let offset = 3.0 * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let volume = 36000.0 + PI * 1000.0 + 2.0 * PI * (10.0 + offset) * spandrel;
    let area = (3600.0 - PI * 169.0)
        + 3600.0
        + 2400.0
        + 2.0 * PI * 70.0
        + PI * 100.0
        + 2.0 * PI * (13.0 - 6.0 / PI) * (1.5 * PI);
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "torus"), 1);
    assert_eq!(names(&b, "f.round_0"), 1);
}

#[test]
fn three_fillets_at_a_corner_close_with_a_sphere() {
    let pairs = [
        ("box.end", "box.u_max"),
        ("box.end", "box.v_max"),
        ("box.u_max", "box.v_max"),
    ];
    let b = fillet(&block("box", 20.0, 20.0, 20.0), &pairs, 4.0, "f").unwrap();
    let spandrel = 16.0 * (1.0 - PI / 4.0);
    let volume = 8000.0 - 3.0 * 16.0 * spandrel - (64.0 - PI * 64.0 / 6.0);
    let area = 2400.0 - 3.0 * 4.0 * 16.0 * 2.0 - 3.0 * 16.0 - 3.0 * spandrel
        + 3.0 * PI / 2.0 * 4.0 * 16.0
        + PI * 16.0 / 2.0;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "sphere"), 1);
    assert_eq!(names(&b, "f.corner"), 1);
    for i in 0..3 {
        assert_eq!(names(&b, &format!("f.round_{i}")), 1);
    }
}

#[test]
fn a_plate_rounded_at_half_its_thickness_is_a_full_round() {
    // Every edge of a plate filleted at half its thickness: the side faces shrink to nothing, and
    // each corner's two balls are one, so its upright edge keeps no round. The solid is every
    // point within r of the rectangle r in from the sides at mid-height.
    let (w, d, h) = (40.0, 30.0, 6.0);
    let r = h / 2.0;
    let plate = springrep::primitive::block(&Frame::WORLD, Vec3::new(w, d, h), "plate").unwrap();
    let sides = ["plate.v_min", "plate.u_max", "plate.v_max", "plate.u_min"];
    let mut pairs = Vec::new();
    for (i, side) in sides.iter().enumerate() {
        pairs.push(("plate.start", *side));
        pairs.push(("plate.end", *side));
        pairs.push((*side, sides[(i + 1) % 4]));
    }
    let b = fillet(&plate, &pairs, r, "f").unwrap();
    let (core, rim) = ((w - 2.0 * r) * (d - 2.0 * r), 2.0 * (w + d - 4.0 * r));
    let volume = 2.0 * r * core + PI * r * r / 2.0 * rim + 4.0 / 3.0 * PI * r.powi(3);
    let area = 2.0 * core + PI * r * rim + 4.0 * PI * r * r;
    assert_solid(&b, volume, area);
    assert_eq!(b.face_count(), 10);
    assert_eq!(kinds(&b, "cylinder"), 4);
    assert_eq!(kinds(&b, "sphere"), 4);
    for side in sides {
        assert_eq!(names(&b, side), 0, "{side}");
    }
    for i in 0..12 {
        let upright = i % 3 == 2;
        assert_eq!(names(&b, &format!("f.round_{i}")), usize::from(!upright));
    }
    // A ball larger than half the thickness does not fit.
    assert!(fillet(&plate, &pairs, r + 1e-3, "f").is_err());
}

#[test]
fn a_rib_rounded_at_half_its_width_is_a_full_round() {
    // The top and upright edges of a rib filleted at half its width: the top face and the end
    // faces shrink to nothing, and the top edge across each end keeps no round. In plan the rib
    // is a stadium; above its rounds' axis it is the half cylinder and the two quarter balls.
    let (l, h, r) = (40.0, 10.0, 3.0);
    let rib = springrep::primitive::block(&Frame::WORLD, Vec3::new(l, 2.0 * r, h), "rib").unwrap();
    let sides = ["rib.v_min", "rib.u_max", "rib.v_max", "rib.u_min"];
    let mut pairs = Vec::new();
    for (i, side) in sides.iter().enumerate() {
        pairs.push(("rib.end", *side));
        pairs.push((*side, sides[(i + 1) % 4]));
    }
    let b = fillet(&rib, &pairs, r, "f").unwrap();
    let c = l - 2.0 * r;
    let (plan, rim) = (2.0 * r * c + PI * r * r, 2.0 * c + 2.0 * PI * r);
    let volume = plan * (h - r) + PI * r * r / 2.0 * c + 2.0 / 3.0 * PI * r.powi(3);
    let area = plan + rim * (h - r) + PI * r * c + 2.0 * PI * r * r;
    assert_solid(&b, volume, area);
    for gone in ["rib.end", "rib.u_min", "rib.u_max"] {
        assert_eq!(names(&b, gone), 0, "{gone}");
    }
    for i in 0..8 {
        let across = i == 2 || i == 6;
        assert_eq!(names(&b, &format!("f.round_{i}")), usize::from(!across));
    }
}

/// The pairs of faces every edge of a prism lies between: its `sides` in order round it, and its
/// two `caps`.
fn prism_edges<'a>(sides: &[&'a str; 4], caps: [&'a str; 2]) -> Vec<(&'a str, &'a str)> {
    let mut pairs = Vec::new();
    for (i, side) in sides.iter().enumerate() {
        pairs.push((caps[0], *side));
        pairs.push((caps[1], *side));
        pairs.push((*side, sides[(i + 1) % 4]));
    }
    pairs
}

/// The volume and area of every point within `r` of an a × b × c box: the box, a slab `r` thick on
/// each face, a quarter cylinder along each edge and an eighth of a ball at each corner.
fn grown_box(a: f64, b: f64, c: f64, r: f64) -> (f64, f64) {
    let (faces, edges) = (2.0 * (a * b + b * c + c * a), a + b + c);
    (
        a * b * c + r * faces + PI * r * r * edges + 4.0 / 3.0 * PI * r.powi(3),
        faces + 2.0 * PI * r * edges + 4.0 * PI * r * r,
    )
}

/// The volume and area of every point within `r` of a flat convex polygon of area `core` and
/// perimeter `rim`: a slab 2r thick, half a cylinder along each side, and a lune of the ball at
/// each corner, whose angles add up to the whole ball.
fn grown_flat(core: f64, rim: f64, r: f64) -> (f64, f64) {
    (
        2.0 * r * core + PI * r * r / 2.0 * rim + 4.0 / 3.0 * PI * r.powi(3),
        2.0 * core + PI * r * rim + 4.0 * PI * r * r,
    )
}

fn assert_full_round(b: &Brep, volume: f64, area: f64) {
    assert_solid(b, volume, area);
    assert_eq!(b.face_count(), 10);
    assert_eq!(kinds(b, "plane"), 2);
    assert_eq!(kinds(b, "cylinder"), 4);
    assert_eq!(kinds(b, "sphere"), 4);
}

#[test]
fn a_plate_within_the_tolerance_of_half_its_thickness_is_the_full_round() {
    // A radius within the tolerance of half the thickness leaves a side strip, or an overlap, no
    // wider than the tolerance: the strip is no face, and the solid is the full round at half the
    // thickness itself, not one within the tolerance of it.
    let (w, d, h) = (40.0, 30.0, 6.0);
    let plate = springrep::primitive::block(&Frame::WORLD, Vec3::new(w, d, h), "plate").unwrap();
    let sides = ["plate.v_min", "plate.u_max", "plate.v_max", "plate.u_min"];
    let pairs = prism_edges(&sides, ["plate.start", "plate.end"]);
    let (volume, area) = grown_box(w - h, d - h, 0.0, h / 2.0);
    for dr in [-0.5 * tol::LINEAR, -1e-9, 1e-9, 0.5 * tol::LINEAR] {
        let b = fillet(&plate, &pairs, h / 2.0 + dr, "f").unwrap_or_else(|e| panic!("{dr}: {e}"));
        assert_full_round(&b, volume, area);
        let v = measure::volume(&b);
        assert!(
            (v - volume).abs() <= 1e-12 * volume,
            "{dr}: {v} vs {volume}"
        );
    }
}

#[test]
fn a_plate_just_outside_the_tolerance_of_a_full_round_keeps_its_strip_or_is_refused() {
    // Under half the thickness by more than the tolerance, each side keeps a strip h − 2r high
    // and each upright edge a round as long: every point within r of the box r in from each face.
    let (w, d, h) = (40.0, 30.0, 6.0);
    let plate = springrep::primitive::block(&Frame::WORLD, Vec3::new(w, d, h), "plate").unwrap();
    let sides = ["plate.v_min", "plate.u_max", "plate.v_max", "plate.u_min"];
    let pairs = prism_edges(&sides, ["plate.start", "plate.end"]);
    for under in [2e-7, 1e-6, 1e-5] {
        let r = h / 2.0 - under;
        let b = fillet(&plate, &pairs, r, "f").unwrap_or_else(|e| panic!("{under}: {e}"));
        let (volume, area) = grown_box(w - 2.0 * r, d - 2.0 * r, h - 2.0 * r, r);
        assert_solid(&b, volume, area);
        assert_eq!(b.face_count(), 26, "{under}");
        assert_eq!(kinds(&b, "cylinder"), 12, "{under}");
        assert_eq!(kinds(&b, "sphere"), 8, "{under}");
    }
    // Over it by more, the ball does not fit between the top and the bottom.
    for over in [2e-7, 1e-6] {
        let out = fillet(&plate, &pairs, h / 2.0 + over, "f");
        assert!(
            matches!(out, Err(Error::InvalidInput(_) | Error::Unsupported(_))),
            "{over}: {:?}",
            out.map(|b| b.face_count())
        );
    }
}

#[test]
fn a_plate_of_slanted_sides_rounded_at_half_its_thickness_is_a_full_round() {
    // A plate 6 thick whose long sides lean in at 60° and 45°, every edge filleted at 3. The
    // edges up its ends are not square to the top and bottom: the ball at the foot of the 60°
    // side stands 3·cot 30° back along the edge and the ball at its head 3·tan 30°, which together
    // are the edge's whole length 6/sin 60°, and likewise at the 45° side. So all four sides
    // shrink to nothing, and the solid is every point within 3 of the rectangle at mid-thickness
    // that lies 3 inside each side: 3·cot(α/2) in from where a side leaning at α meets the bottom.
    let (base, l, h) = (30.0, 40.0, 6.0);
    let r = h / 2.0;
    let (alpha, beta) = (PI / 3.0, PI / 4.0);
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(base, 0.0),
        Vec2::new(base - h / beta.tan(), h),
        Vec2::new(h / alpha.tan(), h),
    ];
    let sides = ["p.bottom", "p.right", "p.top", "p.left"];
    let plate = extrude(
        &Profile::polygon(&pts, &["bottom", "right", "top", "left"]),
        &at_z(0.0),
        l,
        "p",
    )
    .unwrap();
    let b = fillet(&plate, &prism_edges(&sides, ["p.start", "p.end"]), r, "f").unwrap();
    let across = base - r / (alpha / 2.0).tan() - r / (beta / 2.0).tan();
    let (volume, area) = grown_flat(across * (l - h), 2.0 * (across + l - h), r);
    assert_full_round(&b, volume, area);
    for gone in ["p.left", "p.right", "p.start", "p.end"] {
        assert_eq!(names(&b, gone), 0, "{gone}");
    }
}

#[test]
fn a_plate_on_a_parallelogram_rounded_at_half_its_thickness_is_a_full_round() {
    // A plate 6 thick on a parallelogram of sides 40 and 30 at 60°, every edge filleted at 3. The
    // balls at a corner of plan angle θ stand 3·cot(θ/2) back along the top and bottom edges, a
    // different length at each end of every one of them, and 3 back along the upright edge, which
    // they take whole. The solid is every point within 3 of the parallelogram 3 inside each side
    // at mid-thickness, whose sides are 2·3/sin 60° shorter.
    let (p, q, h, theta) = (40.0, 30.0, 6.0, PI / 3.0);
    let r = h / 2.0;
    let lean = Vec2::new(q * theta.cos(), q * theta.sin());
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(p, 0.0),
        Vec2::new(p, 0.0) + lean,
        lean,
    ];
    let sides = ["p.a", "p.b", "p.c", "p.d"];
    let plate = extrude(
        &Profile::polygon(&pts, &["a", "b", "c", "d"]),
        &at_z(0.0),
        h,
        "p",
    )
    .unwrap();
    let b = fillet(&plate, &prism_edges(&sides, ["p.start", "p.end"]), r, "f").unwrap();
    let cut = 2.0 * r / theta.sin();
    let (volume, area) = grown_flat(
        (p - cut) * (q - cut) * theta.sin(),
        2.0 * (p + q - 2.0 * cut),
        r,
    );
    assert_full_round(&b, volume, area);
    for gone in sides {
        assert_eq!(names(&b, gone), 0, "{gone}");
    }
}

#[test]
fn a_blend_wider_than_its_face_is_refused() {
    let r = chamfer(
        &block("box", 40.0, 30.0, 4.0),
        &[("box.end", "box.v_min")],
        5.0,
        "ch",
    );
    assert!(matches!(r, Err(Error::InvalidInput(_))), "{r:?}");
}

/// Fillets of `r` on the top edge of `body`'s side y = `side`, from x = `from` to 60, whose end at
/// `from` dies into a curved face: a point w in from the side at x lies past that face where
/// w > `w0(x)`, which reaches r at `x1`. The round takes the part of its spandrel short of w₀,
/// S(u) = r·u − ∫_{r−u}^{r} √(r² − v²) dv, and the whole S(r) = r²(1 − π/4) from x₁ to 60.
fn assert_dies_into(body: &Brep, side: f64, r: f64, from: f64, x1: f64, w0: impl Fn(f64) -> f64) {
    use springrep::{blend::fillet_edges, measure::edge_at};
    let (edge, _) = edge_at(body, Vec3::new(30.0, side, 4.0)).unwrap();
    let b = fillet_edges(body, &[edge], r, "f").unwrap();
    let g = |v: f64| v / 2.0 * (r * r - v * v).max(0.0).sqrt() + r * r / 2.0 * (v / r).asin();
    let s = |u: f64| r * u - (g(r) - g(r - u));
    let n = 4000;
    let h = (x1 - from) / n as f64;
    let simpson: f64 = (0..=n)
        .map(|i| {
            let weight = if i == 0 || i == n {
                1.0
            } else {
                [2.0, 4.0][i % 2]
            };
            weight * s(w0(from + h * i as f64).clamp(0.0, r))
        })
        .sum::<f64>()
        * h
        / 3.0;
    let removed = simpson + (60.0 - x1) * s(r);
    let issues = check::check(&b);
    assert!(issues.is_empty(), "{issues:?}");
    let taken = measure::volume(body) - measure::volume(&b);
    assert!(
        (taken - removed).abs() <= 1e-6 * removed,
        "took {taken} vs {removed}"
    );
    assert_eq!(b.face_count(), body.face_count() + 1);
    assert_eq!(names(&b, "f.round_0"), 1);
}

#[test]
fn a_fillet_ending_on_a_hub_it_meets_at_a_glancing_angle_dies_into_it() {
    // A hub of radius 25 and a bar out to x = 60, both 4 thick, the bar's side on the line y = −d
    // with d = √616: the side leaves the hub at x = 3, asin(3/25) ≈ 6.9° from its tangent, past the
    // 5° within which the hub's rim would run on in the chain. A fillet of 2 on the side's top edge
    // ends on the hub, and leaves the hub's own edge sharp.
    let d = 616f64.sqrt();
    let bar = extrude(
        &Profile::rect(Vec2::new(30.0, 0.0), 60.0, 2.0 * d),
        &at_z(0.0),
        4.0,
        "bar",
    )
    .unwrap();
    let body = union(&disc("hub", 0.0, 50.0, 4.0), &bar).unwrap();
    let x1 = (625.0 - (d - 2.0) * (d - 2.0)).sqrt();
    assert_dies_into(&body, -d, 2.0, 3.0, x1, |x| d - (625.0 - x * x).sqrt());
}

#[test]
fn a_fillet_runs_on_round_a_rim_that_bows_out_behind_its_edge_within_the_chain_angle() {
    // A plate 4 thick whose side y = 0 runs from x = 0 to 60. At x = 0 its rim turns onto an arc
    // about (−1, 50) through the origin, atan(1/50) ≈ 1.1° from the side, which bows out below
    // y = 0 and comes back to it short of x = −2, ending 5e-8 above it, in a reflex corner with
    // the toe, which leaves the arc some 20° from it. The kink at the origin lies within the
    // chain's 5°, both edges convex, so a fillet of 2 on the side's top edge runs on round the arc
    // and ends at the toe, a real corner: the same round, to the bit, as the one the side and the
    // arc named make.
    let (c, radius, lift) = (Vec2::new(-1.0, 50.0), 2501f64.sqrt(), 5e-8);
    let end = Vec2::new(c.x - (radius * radius - (c.y - lift).powi(2)).sqrt(), lift);
    let at = |p: Vec2| (p.y - c.y).atan2(p.x - c.x);
    let line = |a: Vec2, b: Vec2, name: &str| seg(Segment::Line { a, b }, name);
    let corners = [
        Vec2::new(0.0, 0.0),
        Vec2::new(60.0, 0.0),
        Vec2::new(60.0, 20.0),
        Vec2::new(-10.0, 20.0),
        Vec2::new(-10.0, -3.0),
    ];
    let mut segments = vec![seg(
        Segment::Arc {
            center: c,
            radius,
            start: at(end),
            sweep: at(corners[0]) - at(end),
        },
        "rim",
    )];
    for (i, name) in ["side", "end", "back", "heel"].iter().enumerate() {
        segments.push(line(corners[i], corners[i + 1], name));
    }
    segments.push(line(corners[4], end, "toe"));
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let body = extrude(&profile, &at_z(0.0), 4.0, "p").unwrap();
    use springrep::{
        blend::{CornerOther, Edges, FilletOptions, Radius, fillet_with},
        measure::edge_at,
    };
    let at_top = |x: f64, y: f64| edge_at(&body, Vec3::new(x, y, 4.0)).unwrap().0;
    let side = at_top(30.0, 0.0);
    let half = 0.5 * (at(end) + at(corners[0]));
    let mid = c + Vec2::new(half.cos(), half.sin()) * radius;
    let chain = [side, at_top(mid.x, mid.y)];
    let options = FilletOptions::default().corner_other(CornerOther::Sweep);
    let make =
        |ids| fillet_with(&body, Edges::Ids(ids), Radius::Constant(2.), &options, "f").unwrap();
    let one = make(&chain[..1]);
    let all = make(&chain);
    let issues = check::check(&one);
    assert!(issues.is_empty(), "{issues:?}");
    assert_eq!(measure::volume(&one), measure::volume(&all));
    assert_eq!(measure::area(&one), measure::area(&all));
    assert_eq!(one.face_count(), all.face_count());
    let rounds = |b: &Brep| {
        b.face_ids()
            .filter(|&f| b.face(f).names.iter().any(|n| n.feature == "f"))
            .count()
    };
    assert_eq!(rounds(&one), 3);
    // The toe cuts the circular strip before its top contact reaches
    // the toe plane. Between the two end sections the miter still fits.
    // At offset w, intersect y=w with the circle of radius R-w:
    // (x+1)²=1-2w(R-50). The straight strip gains -x and the arc
    // gains its change of angle times R-w. Subtract the sweep's w·phi.
    let phi = (1_f64 / 50.).atan();
    let extra = gauss(0., PI / 2., |t| {
        let w = 2. * (1. - t.cos());
        let u = (1. - 2. * w * (radius - 50.)).sqrt();
        let turn = u.atan2(50. - w) - phi;
        (1. - u + (radius - w) * turn - w * phi) * 2. * (1. - t.sin()) * 2. * t.sin()
    });
    let tip = Vec3::new((1. - 4. * (radius - 50.)).sqrt() - 1., 2., 4.);
    let seed = fillet_edges(&body, &[side], 2., "f").unwrap();
    let both = fillet_with(
        &body,
        Edges::Ids(&chain),
        Radius::Constant(2.),
        &FilletOptions::default(),
        "f",
    )
    .unwrap();
    assert_eq!(measure::volume(&seed), measure::volume(&both));
    assert_eq!(measure::area(&seed), measure::area(&both));
    for b in [
        seed,
        both,
        fillet_edges(&body, &[chain[1], chain[0]], 2., "f").unwrap(),
    ] {
        assert!(check::check(&b).is_empty());
        assert_eq!(rounds(&b), 2);
        assert!(b.edge_ids().any(|e| {
            let uses = b.edge_uses(e);
            uses.len() == 2
                && uses.iter().all(|&c| {
                    b.face(b.coedge_face(c))
                        .names
                        .iter()
                        .any(|n| n.feature == "f")
                })
        }));
        assert!(
            b.vertex_ids()
                .any(|v| b.vertex(v).point.dist(tip) < tol::LINEAR)
        );
        assert!((measure::volume(&one) - measure::volume(&b) - extra).abs() < 1e-8);
    }
}

/// The section a fillet of 3 fills at the foot of a wall standing on a ledge 2 wide, whose ball,
/// outside the solid, rides the ledge's rim: its centre 3 from the wall and 3 from the rim, `h` =
/// √8 above the ledge. With `w` out from the wall the section runs up to h − √(9 − (3 − w)²) for
/// w up to 2, so it holds S = 2h + √2 + 4.5·asin(1/3) − 9π/4 and its moment about the wall is
/// ∫₀² w·(h − √(9 − (3 − w)²)) dw = 3S − 4h + 16√2/3. Also h.
fn ridden_ledge() -> (f64, f64, f64) {
    let h = 8f64.sqrt();
    let s = 2.0 * h + 2f64.sqrt() + 4.5 * (1.0f64 / 3.0).asin() - 9.0 * PI / 4.0;
    (s, 3.0 * s - 4.0 * h + 16.0 * 2f64.sqrt() / 3.0, h)
}

#[test]
fn a_boss_fillet_wider_than_its_ledge_rides_the_ledge_s_rim() {
    // A disc of radius 10 and height 4 with a boss of radius 8 and height 6 on it: the ledge is 2
    // wide and the ball of a fillet of 3 at the boss's foot, outside the solid, leans over until
    // it touches the ledge's rim, which it rides all round. The ledge goes.
    let body = union(&disc("base", 0.0, 20.0, 4.0), &disc("boss", 4.0, 16.0, 6.0)).unwrap();
    let b = fillet(&body, &[("base.end", "boss.side")], 3.0, "f").unwrap();
    // By Pappus about the axis, the section's moment taken from the boss's side at 8. The arc
    // turns acos(1/3) from the boss down to the rim about its centre 11 out, its moment about
    // the axis 3·(11·acos(1/3) − √8).
    let (kept, moment, h) = ridden_ledge();
    let turn = (1.0f64 / 3.0).acos();
    let volume = 784.0 * PI + 2.0 * PI * (8.0 * kept + moment);
    let area = (100.0 + 80.0 + 64.0) * PI
        + 16.0 * PI * (6.0 - h)
        + 2.0 * PI * 3.0 * (11.0 * turn - 8f64.sqrt());
    assert_solid(&b, volume, area);
    assert_eq!(b.face_count(), 5);
    assert_eq!(kinds(&b, "torus"), 1);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "base.end"), 0);
}

#[test]
fn a_concave_fillet_wider_than_its_ledge_rides_the_ledge_s_rim() {
    // A ledge 10 deep (u), 4 high (v) and 30 long (z), and on it a wall 4 thick and 6 high standing
    // 2 back from the ledge's front (u = 0), running 20 of its length from the ledge's end. A
    // fillet of 3 where the ledge's top meets the wall needs 3 of ledge and finds 2: its ball,
    // outside the solid, leans over until it touches the ledge's front edge, which it rides.
    let ledge = extrude(
        &Profile::rect(Vec2::new(5.0, 2.0), 10.0, 4.0),
        &at_z(0.0),
        30.0,
        "ledge",
    )
    .unwrap();
    let wall = extrude(
        &Profile::rect(Vec2::new(4.0, 7.0), 4.0, 6.0),
        &at_z(0.0),
        20.0,
        "wall",
    )
    .unwrap();
    let body = union(&ledge, &wall).unwrap();
    let b = fillet(&body, &[("ledge.v_max", "wall.u_min")], 3.0, "f").unwrap();
    // The arc's centre is at (−1, 4 + √8): it turns acos(1/3) from the wall down to the rim. The
    // round takes the 2 of ledge and √8 of the wall, and each end shows the section. The body's
    // area is 1208.
    let (kept, _, h) = ridden_ledge();
    let area = 1208.0 + 2.0 * kept - 40.0 - 20.0 * h + 60.0 * (1.0f64 / 3.0).acos();
    assert_solid(&b, 1680.0 + 20.0 * kept, area);
    assert_eq!(b.face_count(), 11);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "ledge.u_min"), 1);
}

#[test]
fn a_pair_that_names_no_edge_is_invalid() {
    let r = fillet(
        &block("box", 4.0, 4.0, 4.0),
        &[("box.end", "box.start")],
        1.0,
        "f",
    );
    assert!(matches!(r, Err(Error::InvalidInput(_))), "{r:?}");
}

fn seg(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

/// A `w × d` rectangle centred on the origin with corners of radius `r`: sides `s0..s3`
/// counter-clockwise from the bottom, each followed by its corner arc `c0..c3`.
fn rounded(w: f64, d: f64, r: f64) -> Profile {
    let (x, y) = (w / 2.0 - r, d / 2.0 - r);
    let (hw, hd) = (w / 2.0, d / 2.0);
    let arc = |cx: f64, cy: f64, start: f64, name: &str| {
        let center = Vec2::new(cx, cy);
        let sweep = PI / 2.0;
        seg(
            Segment::Arc {
                center,
                radius: r,
                start,
                sweep,
            },
            name,
        )
    };
    let line = |a: (f64, f64), b: (f64, f64), name: &str| {
        let (a, b) = (Vec2::new(a.0, a.1), Vec2::new(b.0, b.1));
        seg(Segment::Line { a, b }, name)
    };
    let segments = vec![
        line((-x, -hd), (x, -hd), "s0"),
        arc(x, -y, -PI / 2.0, "c0"),
        line((hw, -y), (hw, y), "s1"),
        arc(x, y, 0.0, "c1"),
        line((x, hd), (-x, hd), "s2"),
        arc(-x, y, PI / 2.0, "c2"),
        line((-hw, y), (-hw, -y), "s3"),
        arc(-x, -y, PI, "c3"),
    ];
    Profile {
        loops: vec![ProfileLoop { segments }],
    }
}

#[test]
fn a_chamfer_follows_a_tangent_chain_round_a_pocket() {
    // A rounded-rectangle pocket through a plate: picking two opposite sides takes the corner arcs
    // and the other sides with them, so the whole rim is bevelled, the arcs as cones.
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 40.0),
        &at_z(0.0),
        10.0,
        "plate",
    );
    let slot = extrude(&rounded(30.0, 12.0, 5.0), &at_z(0.0), 10.0, "slot");
    let body = difference(&plate.unwrap(), &slot.unwrap()).unwrap();
    let d = 1.0;
    let pairs = [("plate.end", "slot.s0"), ("plate.end", "slot.s2")];
    let b = chamfer(&body, &pairs, d, "ch").unwrap();
    // The band a hole's chamfer takes grows as the outline's outward offset: perimeter L + 2πw.
    let l = 2.0 * 20.0 + 2.0 * 2.0 + 2.0 * PI * 5.0;
    let hole = 30.0 * 12.0 - (4.0 - PI) * 25.0;
    let volume = (2400.0 - hole) * 10.0 - (l * d * d / 2.0 + PI * d * d * d / 3.0);
    let area = 2.0 * (2400.0 - hole) + 10.0 * (200.0 + l) - (l * d + PI * d * d) - l * d
        + 2f64.sqrt() * (l * d + PI * d * d);
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "cone"), 4);
    assert_eq!(names(&b, "ch.bevel_0") + names(&b, "ch.bevel_1"), 8);
}

#[test]
fn an_edge_two_pairs_pick_is_blended_once() {
    let pairs = [("box.end", "box.v_min"), ("box.v_min", "box.end")];
    let b = fillet(&block("box", 40.0, 30.0, 20.0), &pairs, 5.0, "f").unwrap();
    let spandrel = 25.0 * (1.0 - PI / 4.0);
    assert!((measure::volume(&b) - (24000.0 - spandrel * 40.0)).abs() <= 1e-9 * 24000.0);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "f.round_1"), 1);
    assert_eq!(kinds(&b, "cylinder"), 1);
}

#[test]
fn chamfers_meeting_at_corners_are_mitered() {
    let (w, d, h, c) = (20.0, 12.0, 8.0, 1.5);
    let pairs = [
        ("box.end", "box.u_min"),
        ("box.end", "box.u_max"),
        ("box.end", "box.v_min"),
        ("box.end", "box.v_max"),
    ];
    let b = chamfer(&block("box", w, d, h), &pairs, c, "ch").unwrap();
    // A hipped top: at depth z the section is the rectangle inset by c − z on every side.
    let volume = w * d * h - (c * c * (w + d) - 4.0 * c * c * c / 3.0);
    let area = (w - 2.0 * c) * (d - 2.0 * c)
        + w * d
        + 2.0 * (w + d) * (h - c)
        + 2.0 * 2f64.sqrt() * c * (w - c + d - c);
    assert_solid(&b, volume, area);
    assert_eq!(b.face_count(), 10);
}

#[test]
fn a_chamfer_ending_under_an_overhang_stops_at_its_end_face() {
    // A bar 14 × 20 × 40 with a web 14 × 19 × 10 on top, flush with it at x = 0, x = 14 and
    // y = 0, which leaves a strip of the bar's top 1 wide along y = 20. A chamfer of 4 on the bar's
    // edge at x = 14, y = 20 runs past that strip's 1 mm edge, under the web, and into the concave
    // corner where the strip meets the web's side; it ends square on the strip's plane, z = 40.
    let rect = |id: &str, w: f64, d: f64, z: f64, h: f64| {
        extrude(
            &Profile::rect(Vec2::new(w / 2.0, d / 2.0), w, d),
            &at_z(z),
            h,
            id,
        )
        .unwrap()
    };
    let body = union(
        &rect("bar", 14.0, 20.0, 0.0, 40.0),
        &rect("web", 14.0, 19.0, 40.0, 10.0),
    )
    .unwrap();
    let b = chamfer(&body, &[("bar.u_max", "bar.v_max")], 4.0, "ch").unwrap();
    // The bevel takes the triangle x + y ≥ 30 off the bar's 40 height: 8 × 40 of volume, 4 of each
    // wall and 4√2 of bevel across, and 8 off the bottom. At z = 40 it takes 3.5 off the strip,
    // and leaves the web's underside over (14, 16), (14, 19), (11, 19) bare: 4.5. The body's area
    // is 3940.
    let area = 3940.0 - 320.0 + 160.0 * 2f64.sqrt() - 8.0 - 3.5 + 4.5;
    assert_solid(&b, 13860.0 - 320.0, area);
    assert_eq!(b.face_count(), 10);
    assert_eq!(names(&b, "ch.bevel_0"), 1);
}

#[test]
fn a_chamfer_ending_on_a_slanted_face_is_trimmed_by_it() {
    // A trapezoid prism whose right end leans back; the chamfered edge between its top and its
    // end cap runs from the square left end into that slant.
    let (l, s, hh, t, d) = (30.0, 6.0, 10.0, 8.0, 1.0);
    let pts = [
        Vec2::new(0.0, 0.0),
        Vec2::new(l, 0.0),
        Vec2::new(l - s, hh),
        Vec2::new(0.0, hh),
    ];
    let outline = Profile::polygon(&pts, &["bottom", "slant", "top", "left"]);
    let body = extrude(&outline, &at_z(0.0), t, "p").unwrap();
    let b = chamfer(&body, &[("p.top", "p.end")], d, "ch").unwrap();
    // Each line along x through the bevel's section ends on the slant x = l − s·y/hh.
    let tri = d * d / 2.0;
    let reach = |y: f64| l - s * y / hh;
    let volume = (l + l - s) / 2.0 * hh * t - tri * reach(hh - d / 3.0);
    let slant = (s * s + hh * hh).sqrt();
    let a0 = (l + l - s) * hh + t * (l + (l - s) + hh + slant);
    let cap_strip = d * l - s * (hh * hh - (hh - d) * (hh - d)) / (2.0 * hh);
    let area = a0 - d * (l - s) - cap_strip - tri * slant / hh - tri
        + d * 2f64.sqrt() * reach(hh - d / 2.0);
    assert_solid(&b, volume, area);
    assert_eq!(names(&b, "ch.bevel_0"), 1);
}

/// The area `½∮(x dy − y dx)` contributes along the shorter arc about `o` from `a` to `b`, and
/// that arc's length.
fn arc_green(o: Vec2, r: f64, a: Vec2, b: Vec2) -> (f64, f64) {
    let (sa, sb) = ((a - o).y.atan2((a - o).x), (b - o).y.atan2((b - o).x));
    let sw = (sb - sa + PI).rem_euclid(2.0 * PI) - PI;
    let chord = o.x * (sb.sin() - sa.sin()) - o.y * (sb.cos() - sa.cos());
    (0.5 * (r * r * sw + r * chord), r * sw.abs())
}

#[test]
fn a_straight_edge_between_a_plane_and_a_bore_takes_a_fillet() {
    // A key standing in a bore: the root of each side is filleted against the bore's wall.
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 60.0),
        &at_z(0.0),
        10.0,
        "plate",
    );
    let bore = extrude(&Profile::circle(Vec2::ZERO, 40.0), &at_z(0.0), 10.0, "bore");
    let key = extrude(
        &Profile::rect(Vec2::new(18.0, 0.0), 6.0, 6.0),
        &at_z(0.0),
        10.0,
        "key",
    );
    let body = union(
        &difference(&plate.unwrap(), &bore.unwrap()).unwrap(),
        &key.unwrap(),
    )
    .unwrap();
    let r = 1.0;
    let pairs = [("key.v_max", "bore.side"), ("key.v_min", "bore.side")];
    let b = fillet(&body, &pairs, r, "f").unwrap();
    // The round's centre is 1 off the side y = 3 and 1 inside the bore of radius 20.
    let p = Vec2::new(391f64.sqrt(), 3.0);
    let c = Vec2::new(345f64.sqrt(), 4.0);
    let (t0, t1) = (Vec2::new(c.x, 3.0), c * (20.0 / 19.0));
    let (g_round, round_len) = arc_green(c, r, t0, t1);
    let (g_bore, bore_len) = arc_green(Vec2::ZERO, 20.0, t1, p);
    let spandrel = (0.5 * p.cross(t0) + g_round + g_bore).abs();
    let in_bore = |y: f64| y / 2.0 * (400.0 - y * y).sqrt() + 200.0 * (y / 20.0).asin();
    let key_in_bore = in_bore(3.0) - in_bore(-3.0) - 15.0 * 6.0;
    let volume = 10.0 * (3600.0 - 400.0 * PI + key_in_bore + 2.0 * spandrel);
    let area =
        measure::area(&body) + 4.0 * spandrel + 20.0 * (round_len - (t0 - p).norm() - bore_len);
    assert_solid(&b, volume, area);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "f.round_1"), 1);
    assert_eq!(kinds(&b, "cylinder"), 3);
}

#[test]
fn a_fillet_as_round_as_its_corners_closes_them_with_spheres() {
    // Every corner of the outline has the fillet's own radius, so each corner's round is an eighth
    // of a sphere; picking one side takes the whole tangent rim.
    let (w, d, h, r) = (20.0, 12.0, 6.0, 2.0);
    let body = extrude(&rounded(w, d, r), &at_z(0.0), h, "b").unwrap();
    let b = fillet(&body, &[("b.end", "b.s1")], r, "f").unwrap();
    let straight = 2.0 * (w - 2.0 * r) + 2.0 * (d - 2.0 * r);
    let spandrel = r * r * (1.0 - PI / 4.0);
    // Pappus: the spandrel's centroid sits r·(10 − 3π)/(12 − 3π) in from the rim.
    let off = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let top = w * d - (4.0 - PI) * r * r;
    let volume = top * h - spandrel * straight - 2.0 * PI * (r - off) * spandrel;
    let perimeter = straight + 2.0 * PI * r;
    let area = 2.0 * top + perimeter * h - (straight * r + PI * r * r) - perimeter * r
        + PI / 2.0 * r * straight
        + 2.0 * PI * r * r;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "sphere"), 4);
    assert_eq!(names(&b, "f.round_0"), 8);
}

#[test]
fn a_chamfer_as_wide_as_its_corner_arcs_narrows_them_to_points() {
    // Each corner arc's bevel is a cone whose apex lies on the arc's axis, where the top face keeps
    // only a sharp rectangle.
    let (w, d, h, r) = (40.0, 20.0, 10.0, 5.0);
    let body = extrude(&rounded(w, d, r), &at_z(0.0), h, "rr").unwrap();
    let b = chamfer(&body, &[("rr.end", "rr.s0")], r, "c").unwrap();
    let straight = 2.0 * (w - 2.0 * r) + 2.0 * (d - 2.0 * r);
    let section = w * d - (4.0 - PI) * r * r;
    // Pappus: the bevel's triangle has its centroid r/3 in from the rim.
    let volume = section * h - r * r / 2.0 * (straight + 2.0 * PI * (r - r / 3.0));
    let area = section
        + (w - 2.0 * r) * (d - 2.0 * r)
        + (straight + 2.0 * PI * r) * (h - r)
        + 2f64.sqrt() * r * (straight + PI * r);
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "cone"), 4);
}

#[test]
fn a_chamfer_of_two_distances_sets_the_first_back_on_the_face_named() {
    use springrep::{
        blend::chamfer_two_edges,
        measure::{edge_at, face_at},
        primitive,
    };
    // A block 10 by 8 by 6; its edge along y where the top meets the side x = 10. Set back 2 on
    // the top and 1 on the side, the top keeps 8 of its 10 across and the side 5 of its 6.
    let b = primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "blk").unwrap();
    let (edge, _) = edge_at(&b, Vec3::new(10.0, 4.0, 6.0)).unwrap();
    let (top, _) = face_at(&b, Vec3::new(5.0, 4.0, 6.0)).unwrap();
    let (side, _) = face_at(&b, Vec3::new(10.0, 4.0, 3.0)).unwrap();
    for (first, on_top, on_side) in [(top, 2.0, 1.0), (side, 1.0, 2.0)] {
        let cut = chamfer_two_edges(&b, edge, first, 2.0, 1.0, "cha").unwrap();
        assert!(check::check(&cut).is_empty());
        let volume = 480.0 - 0.5 * 2.0 * 1.0 * 8.0;
        assert!((measure::volume(&cut) - volume).abs() < 1e-9);
        // Where each face now ends: a point just inside the kept part is on it, one just past
        // the chamfer's edge is not.
        let on = |p: Vec3| face_at(&cut, p).is_some_and(|(_, d)| d < 1e-9);
        assert!(on(Vec3::new(10.0 - on_top - 0.01, 4.0, 6.0)));
        assert!(!on(Vec3::new(10.0 - on_top + 0.01, 4.0, 6.0)));
        assert!(on(Vec3::new(10.0, 4.0, 6.0 - on_side - 0.01)));
        assert!(!on(Vec3::new(10.0, 4.0, 6.0 - on_side + 0.01)));
    }
    // A face that is not one of the edge's is refused.
    let (bottom, _) = face_at(&b, Vec3::new(5.0, 4.0, 0.0)).unwrap();
    assert!(chamfer_two_edges(&b, edge, bottom, 2.0, 1.0, "cha").is_err());
}

#[test]
fn a_chamfer_of_two_distances_takes_its_first_face_from_anywhere_along_the_chain() {
    use springrep::{
        blend::chamfer_two_edges,
        measure::{edge_at, face_at},
    };
    // A slab 5 high on the rectangle 20 by 12 with its corners rounded to radius 3. Its top rim is
    // one tangent chain of four lines and four arcs, and a chamfer of one edge of it runs round
    // the whole rim. The first distance's face may be any face beside the chain: the top, the
    // wall under the edge named, or the wall across the slab. Set back 2 on the top and 1 on the
    // wall, the chamfer takes the triangle of area 1 swept round the rim, its centroid 2/3 in
    // from the wall: by Pappus, 1 · (40 + 2π(3 − 2/3)) of the straight runs' 40 and the arcs'
    // turn. Set back 1 on the top and 2 on the wall, its centroid is 1/3 in.
    let (r, h) = (3.0, 5.0);
    let arc = |cx: f64, cy: f64, start: f64, name: &str| {
        NamedSegment::arc(Vec2::new(cx, cy), r, start, FRAC_PI_2, name)
    };
    let line = |a: (f64, f64), b: (f64, f64), name: &str| {
        NamedSegment::line(Vec2::new(a.0, a.1), Vec2::new(b.0, b.1), name)
    };
    let outline = Profile::outline(vec![
        line((-7.0, -6.0), (7.0, -6.0), "s0"),
        arc(7.0, -3.0, -FRAC_PI_2, "a0"),
        line((10.0, -3.0), (10.0, 3.0), "s1"),
        arc(7.0, 3.0, 0.0, "a1"),
        line((7.0, 6.0), (-7.0, 6.0), "s2"),
        arc(-7.0, 3.0, FRAC_PI_2, "a2"),
        line((-10.0, 3.0), (-10.0, -3.0), "s3"),
        arc(-7.0, -3.0, PI, "a3"),
    ]);
    let slab = extrude(&outline, &at_z(0.0), h, "slab").unwrap();
    let whole = (240.0 - (4.0 - PI) * r * r) * h;
    let (edge, _) = edge_at(&slab, Vec3::new(0.0, -6.0, h)).unwrap();
    let face = |p: Vec3| face_at(&slab, p).unwrap().0;
    let (top, under, across) = (
        face(Vec3::new(0.0, 0.0, h)),
        face(Vec3::new(0.0, -6.0, 2.5)),
        face(Vec3::new(0.0, 6.0, 2.5)),
    );
    let side = face(Vec3::new(10.0, 0.0, 2.5));
    for (first, inward) in [(top, 2.0), (under, 1.0), (across, 1.0), (side, 1.0)] {
        let cut = chamfer_two_edges(&slab, edge, first, 2.0, 1.0, "cha").unwrap();
        assert!(check::check(&cut).is_empty());
        let taken = 40.0 + 2.0 * PI * (r - inward / 3.0);
        let v = measure::volume(&cut);
        assert!(
            (v - (whole - taken)).abs() < 1e-9 * whole,
            "{v} vs {}",
            whole - taken
        );
    }
    // The bottom lies beside no edge of the chain.
    let bottom = face(Vec3::new(0.0, 0.0, 0.0));
    assert!(chamfer_two_edges(&slab, edge, bottom, 2.0, 1.0, "cha").is_err());
}

#[test]
fn a_chamfer_round_a_closed_edge_is_whole_where_its_contacts_cross_a_hair_apart() {
    use springrep::{
        blend::chamfer_two_edges,
        measure::{edge_at, face_at},
        primitive,
    };
    // A rod of radius 2 standing through a ring's tube, of radii 10 and 3: where it leaves the
    // tube's top it meets it in one closed edge. A chamfer round that edge crosses each face's
    // seam where the edge does, both contacts and the edge's own vertex within a hair of each
    // other along it: one place, where the chamfer's band is cut once.
    let ring = primitive::torus(&Frame::WORLD, 10.0, 3.0, "ring").unwrap();
    let rod_frame = Frame::new(Vec3::new(10.0, 0.0, -6.0), Vec3::Z, Vec3::X).unwrap();
    let rod = primitive::cylinder(&rod_frame, 2.0, 12.0, "rod").unwrap();
    let body = union(&ring, &rod).unwrap();
    let (edge, _) = edge_at(
        &body,
        Vec3::new(11.135235568916716, -1.646584405084155, 2.724272975610068),
    )
    .unwrap();
    let (first, _) = face_at(&body, Vec3::new(-10.0, 0.0, 3.0)).unwrap();
    let (d1, d2) = (1.0, 0.5);
    let cut = chamfer_two_edges(&body, edge, first, d1, d2, "cha").unwrap();
    let issues = check::check(&cut);
    assert!(issues.is_empty(), "{issues:?}");
    // The groove's triangle, of legs `d1` and `d2`, is no more than half their product across,
    // swept round an edge on the rod that, rising and falling over the tube, is shorter than twice
    // the rod's circumference.
    let added = measure::volume(&cut) - measure::volume(&body);
    assert!(
        added > 0.0 && added < 0.5 * d1 * d2 * 2.0 * 2.0 * PI * 2.0,
        "{added}"
    );
}

#[test]
fn a_chamfer_sets_back_along_a_ball_by_the_chord() {
    use springrep::{
        blend::chamfer_two_edges,
        measure::{edge_at, face_at},
        primitive,
    };
    // The upper half of the ball of radius 5, its rim set back 2 on the flat and 1 on the ball. The
    // chord 1 from the rim turns 2·asin(1/10) about the centre, to the circle of radius 4.9 at
    // height h = 3√11/10; the cone runs from there to the circle of radius 3 on the flat.
    let ball = primitive::sphere(&Frame::WORLD, 5.0, "ball").unwrap();
    let corner = Frame::new(Vec3::new(-6.0, -6.0, -6.0), Vec3::Z, Vec3::X).unwrap();
    let below = primitive::block(&corner, Vec3::new(12.0, 12.0, 6.0), "cut").unwrap();
    let half = difference(&ball, &below).unwrap();
    let (edge, _) = edge_at(&half, Vec3::new(5.0, 0.0, 0.0)).unwrap();
    let (flat, _) = face_at(&half, Vec3::new(1.0, 1.0, 0.0)).unwrap();
    let b = chamfer_two_edges(&half, edge, flat, 2.0, 1.0, "cha").unwrap();
    let h = 3.0 * 11f64.sqrt() / 10.0;
    let (r0, r1) = (3.0, 4.9);
    let volume = 250.0 * PI / 3.0 - PI * (25.0 * h - h.powi(3) / 3.0)
        + PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0;
    let slant = ((r1 - r0).powi(2) + h * h).sqrt();
    let area = PI * r0 * r0 + 2.0 * PI * 5.0 * (5.0 - h) + PI * (r0 + r1) * slant;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "cone"), 1);
}

#[test]
fn a_chamfer_by_a_distance_and_an_angle_runs_to_where_its_bevel_meets_the_other_face() {
    use springrep::{
        blend::chamfer_distance_angle,
        measure::{edge_at, face_at},
        primitive,
    };
    // The upper half of the ball of radius 5, its rim set back 1 on the flat at 45° to it: the
    // bevel z = ρ − 4 meets the ball where (4 + u)² + u² = 25, u = (√34 − 4)/2. The ring it takes
    // has, at height z below u, the radii from z + 4 out to √(25 − z²).
    let ball = primitive::sphere(&Frame::WORLD, 5.0, "ball").unwrap();
    let corner = Frame::new(Vec3::new(-6.0, -6.0, -6.0), Vec3::Z, Vec3::X).unwrap();
    let below = primitive::block(&corner, Vec3::new(12.0, 12.0, 6.0), "cut").unwrap();
    let half = difference(&ball, &below).unwrap();
    let (edge, _) = edge_at(&half, Vec3::new(5.0, 0.0, 0.0)).unwrap();
    let (flat, _) = face_at(&half, Vec3::new(1.0, 1.0, 0.0)).unwrap();
    let b = chamfer_distance_angle(&half, edge, flat, 1.0, PI / 4.0, "cha").unwrap();
    let u = (34f64.sqrt() - 4.0) / 2.0;
    let ring = PI * (9.0 * u - 4.0 * u * u - 2.0 * u.powi(3) / 3.0);
    let area = 16.0 * PI + 50.0 * PI - 10.0 * PI * u + PI * (8.0 + u) * 2f64.sqrt() * u;
    assert_solid(&b, 250.0 * PI / 3.0 - ring, area);
    // An angle of a half turn or more leaves no bevel.
    assert!(chamfer_distance_angle(&half, edge, flat, 1.0, PI, "cha").is_err());
}

#[test]
fn a_chamfer_of_one_rim_of_a_bore_leaves_the_other_sharp() {
    use springrep::{
        blend::chamfer_two_edges,
        measure::{edge_at, face_at},
        primitive,
    };
    // A ball of radius 5 bored through by radius 2; its rims are circles of radius 2 at
    // z = ±√21, both between the same two faces. Only the upper one is set back, 2 down the bore
    // and 1 on the ball, to the circle of radius ρ₁ at z₁ that the chord 1 reaches.
    let ball = primitive::sphere(&Frame::WORLD, 5.0, "ball").unwrap();
    let bore = primitive::cylinder(&at_z(-6.0), 2.0, 12.0, "bore").unwrap();
    let body = difference(&ball, &bore).unwrap();
    let top = 21f64.sqrt();
    let (edge, _) = edge_at(&body, Vec3::new(2.0, 0.0, top)).unwrap();
    let (wall, _) = face_at(&body, Vec3::new(2.0, 0.0, 0.0)).unwrap();
    let b = chamfer_two_edges(&body, edge, wall, 2.0, 1.0, "cha").unwrap();
    // The rim (2, √21) turned by 2·asin(1/10) away from the bore, about the ball's centre.
    let turn = 2.0 * (0.1f64).asin();
    let (rho1, z1) = (
        2.0 * turn.cos() + top * turn.sin(),
        top * turn.cos() - 2.0 * turn.sin(),
    );
    // The bored ball, πH³/6 for its bore's length H = 2√21, less the ring between the bore, the
    // ball and the cone: the ball's zone over the frustum's and the bore's cylinder.
    let zone = |a: f64, b: f64| PI * (25.0 * (b - a) - (b.powi(3) - a.powi(3)) / 3.0);
    let (za, zb) = (top - 2.0, z1);
    let frustum = PI * (zb - za) * (4.0 + 2.0 * rho1 + rho1 * rho1) / 3.0;
    let ring = zone(za, top) - PI * 4.0 * (top - za) - (zone(za, zb) - frustum);
    let volume = PI * (2.0 * top).powi(3) / 6.0 - ring;
    let slant = ((rho1 - 2.0).powi(2) + (zb - za).powi(2)).sqrt();
    let area = 2.0 * PI * 5.0 * (2.0 * top) + 2.0 * PI * 2.0 * (2.0 * top)
        - 2.0 * PI * 5.0 * (top - z1)
        - 2.0 * PI * 2.0 * 2.0
        + PI * (2.0 + rho1) * slant;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "cone"), 1);
}

#[test]
fn a_blend_that_takes_a_whole_end_closes_it_to_a_point_on_the_axis() {
    use springrep::primitive;
    // A cylinder of radius 5 and height 10. A chamfer of 5 takes the whole top: a cone of height 5
    // stands on the cylinder's lower half, its apex the top's centre. A fillet of 5 rolls a ball
    // centred on the axis: a hemisphere stands there instead.
    let c = primitive::cylinder(&Frame::WORLD, 5.0, 10.0, "cyl").unwrap();
    let base = (125.0 * PI, 25.0 * PI + 50.0 * PI);
    let b = chamfer(&c, &[("cyl.end", "cyl.side")], 5.0, "c").unwrap();
    let cone = (125.0 * PI / 3.0, 25.0 * 2f64.sqrt() * PI);
    assert_solid(&b, base.0 + cone.0, base.1 + cone.1);
    assert_eq!((b.face_count(), kinds(&b, "cone")), (3, 1));
    let b = fillet(&c, &[("cyl.end", "cyl.side")], 5.0, "f").unwrap();
    let dome = (2.0 * PI * 125.0 / 3.0, 50.0 * PI);
    assert_solid(&b, base.0 + dome.0, base.1 + dome.1);
    assert_eq!((b.face_count(), kinds(&b, "sphere")), (3, 1));
}

/// The octahedron |x| + |y| + |z| ≤ `a`, its eight faces planes.
fn octahedron(a: f64) -> Brep {
    let p = [
        Vec3::new(a, 0.0, 0.0),
        Vec3::new(-a, 0.0, 0.0),
        Vec3::new(0.0, a, 0.0),
        Vec3::new(0.0, -a, 0.0),
        Vec3::new(0.0, 0.0, a),
        Vec3::new(0.0, 0.0, -a),
    ];
    let mut tris = Vec::new();
    for (x, y, z) in [(0, 2, 4), (1, 3, 4), (0, 3, 5), (1, 2, 5)] {
        tris.push([x, y, z]);
    }
    for (x, y, z) in [(1, 2, 4), (0, 3, 4), (0, 2, 5), (1, 3, 5)] {
        tris.push([y, x, z]);
    }
    mesh::solid(&p, &tris).unwrap()
}

#[test]
fn edges_chamfered_one_after_another_meet_at_each_corner_in_a_point() {
    use springrep::{blend::chamfer_edges, measure::edge_at, primitive};
    // A cube of side 10, its edges chamfered 2 one at a time: each later chamfer ends on the
    // earlier ones' faces. Twelve prisms of section 2 along the edges, and in each corner's cube
    // of side 2 all but the points whose distances from the faces pair up to at least 2, which
    // fill a quarter of it: 1000 − 12·2·(10 − 4) − 8·3·8/4. Each face keeps its 6 × 6 square and
    // each chamfer is a rectangle 6 by 2√2 with a triangle of base 2√2 and height 1 at each end.
    let cube = primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
    let sides = ["cube.v_min", "cube.u_max", "cube.v_max", "cube.u_min"];
    let mut b = cube;
    for (i, side) in sides.iter().enumerate() {
        for pair in [
            (*side, sides[(i + 1) % 4]),
            ("cube.start", *side),
            ("cube.end", *side),
        ] {
            b = chamfer(&b, &[pair], 2.0, "c").unwrap();
        }
    }
    let sqrt2 = 2f64.sqrt();
    assert_solid(&b, 1000.0 - 144.0 - 48.0, 216.0 + 12.0 * 14.0 * sqrt2);
    assert_eq!(b.face_count(), 18);
    // The octahedron |x| + |y| + |z| ≤ 10, its edges chamfered √6 across each face one at a time:
    // four faces meet at each corner. In each octant the three wedges past the chamfers
    // x + y ≤ 8, ..., each ∫ s(10 − s) ds over 8 ≤ s ≤ 10 = 52/3, less the three regions two of
    // them share, each 8/3. Each face keeps the triangle of side 4√2 and each chamfer is a
    // rectangle 4√2 by 4 with a triangle of base 4 and height 2√2 at each end.
    let mut b = octahedron(10.0);
    let mids = [
        (5.0, 5.0, 0.0),
        (5.0, -5.0, 0.0),
        (-5.0, 5.0, 0.0),
        (-5.0, -5.0, 0.0),
        (5.0, 0.0, 5.0),
        (5.0, 0.0, -5.0),
        (-5.0, 0.0, 5.0),
        (-5.0, 0.0, -5.0),
        (0.0, 5.0, 5.0),
        (0.0, 5.0, -5.0),
        (0.0, -5.0, 5.0),
        (0.0, -5.0, -5.0),
    ];
    for (x, y, z) in mids {
        let (e, _) = edge_at(&b, Vec3::new(x, y, z)).unwrap();
        b = chamfer_edges(&b, &[e], 6f64.sqrt(), "c").unwrap();
    }
    let volume = 4000.0 / 3.0 - 8.0 * (3.0 * 52.0 / 3.0 - 8.0);
    let area = 8.0 * 3f64.sqrt() / 4.0 * 32.0 + 12.0 * (4.0 * sqrt2 * 4.0 + 4.0 * 2.0 * sqrt2);
    assert_solid(&b, volume, area);
    assert_eq!(b.face_count(), 20);
}

#[test]
fn chamfers_meeting_at_a_corner_close_it_with_the_plane_of_their_contacts() {
    use springrep::{blend::chamfer_edges, primitive, topo::EdgeId};
    // A cube of side 10, all edges chamfered 2 at once. The contact lines on each face cross 2 in
    // from the corner, and the plane through the three crossings cuts it: in each corner's cube of
    // side 2 the tetrahedron (2, 2, 2), (2, 2, 0), (2, 0, 2), (0, 2, 2) stays, 1/6 of it. Each
    // corner face is the equilateral triangle of side 2√2.
    let cube = primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
    let edges: Vec<EdgeId> = cube.edge_ids().collect();
    let b = chamfer_edges(&cube, &edges, 2.0, "c").unwrap();
    let (sqrt2, sqrt3) = (2f64.sqrt(), 3f64.sqrt());
    assert_solid(
        &b,
        1000.0 - 144.0 - 8.0 * (8.0 - 8.0 / 6.0),
        216.0 + 144.0 * sqrt2 + 8.0 * sqrt3 / 4.0 * 8.0,
    );
    assert_eq!((b.face_count(), names(&b, "c.corner")), (26, 8));
    // The octahedron |x| + |y| + |z| ≤ 10, all edges chamfered √6 at once: four chamfers at each
    // corner, whose contact crossings lie on the plane 4 in from it, |x| = 6. Past the mitered
    // corners (as chamfered one at a time) each corner loses the square pyramid of height 2 on
    // the square of side 4.
    let o = octahedron(10.0);
    let edges: Vec<EdgeId> = o.edge_ids().collect();
    let b = chamfer_edges(&o, &edges, 6f64.sqrt(), "c").unwrap();
    let mitered = 4000.0 / 3.0 - 8.0 * (3.0 * 52.0 / 3.0 - 8.0);
    let area = 8.0 * sqrt3 / 4.0 * 32.0 + 12.0 * 4.0 * sqrt2 * 4.0 + 6.0 * 16.0;
    assert_solid(&b, mitered - 6.0 * 16.0 * 2.0 / 3.0, area);
    assert_eq!((b.face_count(), names(&b, "c.corner")), (26, 6));
}

#[test]
fn chamfers_at_one_concave_corner_fill_it_flat() {
    use springrep::primitive;
    let pairs = [
        ("notch.u_min", "notch.v_min"),
        ("notch.v_min", "notch.start"),
        ("notch.start", "notch.u_min"),
    ];
    for (floor, d) in [(10.0, 1.0f64), (10.0, 2.0), (0.25, 1.0)] {
        let at = Frame::new(Vec3::new(10.0, 10.0, floor), Vec3::Z, Vec3::X).unwrap();
        let notch = primitive::block(&at, Vec3::new(10.0, 10.0, 10.0), "notch").unwrap();
        let stock = block("cube", 20.0, 20.0, floor + 10.0);
        let body = difference(&stock, &notch).unwrap();
        let b = chamfer(&body, &pairs, d, "c").unwrap();
        let d3 = d.powi(3);
        // Three wedges, less their pairwise overlaps, plus the overlap of all three.
        let wedges = 3.0 * 10.0 * d * d / 2.0 - 3.0 * d3 / 3.0 + d3 / 4.0;
        // The plane x + y + z = 2d bounds a tetrahedron. Each wedge occupies 2d³/3 of it,
        // and the overlaps lie entirely inside it.
        let fill = (2.0 * d).powi(3) / 6.0 - (3.0 * 2.0 * d3 / 3.0 - d3 + d3 / 4.0);
        let volume = 20.0 * 20.0 * (floor + 10.0) - 10.0f64.powi(3) + wedges + fill;
        let actual = measure::volume(&b);
        assert!(
            (actual - volume).abs() <= tol::LINEAR,
            "floor {floor}, d {d}: {actual} vs {volume}"
        );
        assert_eq!(names(&b, "c.corner"), 1);
        let issues = check::check(&b);
        assert!(issues.is_empty(), "{issues:?}");
    }
}

#[test]
fn fillets_at_a_corner_of_more_planes_or_concave_close_with_their_ball() {
    use springrep::{blend::fillet_edges, primitive, topo::EdgeId};
    // The octahedron |x| + |y| + |z| ≤ 10, every edge rounded 2: four planes meet at each corner,
    // and the planes 2 in from them meet in one point, so one ball touches all four. The result is
    // the octahedron shrunk by 2, |x| + |y| + |z| ≤ s = 10 − 2√3, grown by 2 (Steiner): its edges
    // s√2 long each turn through arccos(1/3).
    let o = octahedron(10.0);
    let edges: Vec<EdgeId> = o.edge_ids().collect();
    let b = fillet_edges(&o, &edges, 2.0, "f").unwrap();
    let s = 10.0 - 2.0 * 3f64.sqrt();
    let (v_in, s_in) = (4.0 * s.powi(3) / 3.0, 4.0 * 3f64.sqrt() * s * s);
    let m_in = 12.0 * 2f64.sqrt() * s * (1.0f64 / 3.0).acos() / 2.0;
    assert_solid(
        &b,
        v_in + 2.0 * s_in + 4.0 * m_in + 32.0 * PI / 3.0,
        s_in + 4.0 * m_in + 16.0 * PI,
    );
    assert_eq!(kinds(&b, "sphere"), 6);
    // A cube of side 20 with the cube of side 10 cut from one corner; the notch's three concave
    // edges rounded 3. Along each edge a strip of section (1 − π/4)·9, and at the inside corner
    // the cube of side 3 less an eighth of the ball of radius 3.
    let cube = primitive::block(&Frame::WORLD, Vec3::new(20.0, 20.0, 20.0), "cube").unwrap();
    let at = Frame::new(Vec3::new(10.0, 10.0, 10.0), Vec3::Z, Vec3::X).unwrap();
    let notch = primitive::block(&at, Vec3::new(10.0, 10.0, 10.0), "notch").unwrap();
    let body = difference(&cube, &notch).unwrap();
    let pairs = [
        ("notch.u_min", "notch.v_min"),
        ("notch.v_min", "notch.start"),
        ("notch.start", "notch.u_min"),
    ];
    let b = fillet(&body, &pairs, 3.0, "f").unwrap();
    let r: f64 = 3.0;
    let spandrel = (1.0 - PI / 4.0) * r * r;
    let volume = 7000.0 + r.powi(3) * (1.0 - PI / 6.0) + 3.0 * spandrel * (10.0 - r);
    let area = 2400.0 - 300.0
        + 3.0 * (10.0 - r).powi(2)
        + 1.5 * PI * r * (10.0 - r)
        + PI * r * r / 2.0
        + 3.0 * spandrel;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "sphere"), 1);
}

#[test]
fn fillets_at_an_apex_no_ball_fits_split_it_along_a_ridge() {
    use springrep::{blend::fillet_edges, boolean::unify, topo::EdgeId};
    // The pyramid on the rectangle (±10, ±6, 0) with its apex at (0, 0, 12), every edge rounded
    // 3/2. No ball touches all four planes at the apex: the long sides' planes 3/2 in meet lower
    // than the short ends'. The result is the pyramid shrunk by 3/2, a hip roof on the rectangle
    // 2a × 2b at z = 3/2 with its ridge along x from −x' to x' at H above that, grown by 3/2
    // (Steiner): V' + S'r + M'r² + 4πr³/3, M' each edge's length times half the angle between its
    // faces' normals.
    let p = [
        Vec3::new(-10.0, -6.0, 0.0),
        Vec3::new(10.0, -6.0, 0.0),
        Vec3::new(10.0, 6.0, 0.0),
        Vec3::new(-10.0, 6.0, 0.0),
        Vec3::new(0.0, 0.0, 12.0),
    ];
    let tris = [
        [0, 2, 1],
        [0, 3, 2],
        [0, 1, 4],
        [1, 2, 4],
        [2, 3, 4],
        [3, 0, 4],
    ];
    let pyramid = unify(&mesh::solid(&p, &tris).unwrap()).unwrap();
    assert_eq!(pyramid.face_count(), 5);
    let edges: Vec<EdgeId> = pyramid.edge_ids().collect();
    let r = 1.5;
    let b = fillet_edges(&pyramid, &edges, r, "f").unwrap();
    let (s5, s61) = (5f64.sqrt(), 61f64.sqrt());
    let (a, bb, x) = (
        (35.0 - s61) / 4.0,
        (21.0 - 3.0 * s5) / 4.0,
        (5.0 * s5 - s61) / 4.0,
    );
    let h = (21.0 - 3.0 * s5) / 2.0;
    let v_in = 2.0 / 3.0 * h * bb * (2.0 * a + x);
    let s_in = 4.0 * a * bb
        + 2.0 * bb * ((a - x).powi(2) + h * h).sqrt()
        + 2.0 * (a + x) * (bb * bb + h * h).sqrt();
    let hip = ((a - x).powi(2) + bb * bb + h * h).sqrt();
    let m_in = 0.5
        * (2.0 * 2.0 * a * (-1.0 / s5).acos()
            + 2.0 * 2.0 * bb * (-5.0 / s61).acos()
            + 4.0 * hip * (5.0 / 305f64.sqrt()).acos()
            + 2.0 * x * (-0.6f64).acos());
    let volume = v_in + s_in * r + m_in * r * r + 4.0 * PI * r.powi(3) / 3.0;
    let area = s_in + 2.0 * m_in * r + 4.0 * PI * r * r;
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "sphere"), 6);
}

#[test]
fn a_straight_edge_between_a_plane_and_a_bore_takes_a_chamfer_by_the_chord() {
    // The key standing in a bore, as above, the root of each side chamfered 1 on both faces: 1
    // along the side, and a chord 1 long on the bore's wall, which turns 2·asin(1/40) about its
    // axis.
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 60.0),
        &at_z(0.0),
        10.0,
        "plate",
    );
    let bore = extrude(&Profile::circle(Vec2::ZERO, 40.0), &at_z(0.0), 10.0, "bore");
    let key = extrude(
        &Profile::rect(Vec2::new(18.0, 0.0), 6.0, 6.0),
        &at_z(0.0),
        10.0,
        "key",
    );
    let body = union(
        &difference(&plate.unwrap(), &bore.unwrap()).unwrap(),
        &key.unwrap(),
    )
    .unwrap();
    let pairs = [("key.v_max", "bore.side"), ("key.v_min", "bore.side")];
    let b = chamfer(&body, &pairs, 1.0, "c").unwrap();
    let p = Vec2::new(391f64.sqrt(), 3.0);
    let t0 = Vec2::new(p.x - 1.0, 3.0);
    let turn = 2.0 * (1.0f64 / 40.0).asin();
    let t1 = Vec2::new(
        p.x * turn.cos() - p.y * turn.sin(),
        p.x * turn.sin() + p.y * turn.cos(),
    );
    let (g_bore, bore_len) = arc_green(Vec2::ZERO, 20.0, t1, p);
    let spandrel = (0.5 * (p.cross(t0) + t0.cross(t1)) + g_bore).abs();
    let in_bore = |y: f64| y / 2.0 * (400.0 - y * y).sqrt() + 200.0 * (y / 20.0).asin();
    let key_in_bore = in_bore(3.0) - in_bore(-3.0) - 15.0 * 6.0;
    let volume = 10.0 * (3600.0 - 400.0 * PI + key_in_bore + 2.0 * spandrel);
    let area = measure::area(&body) + 4.0 * spandrel + 20.0 * ((t1 - t0).norm() - 1.0 - bore_len);
    assert_solid(&b, volume, area);
    assert_eq!(names(&b, "c.bevel_0"), 1);
    assert_eq!(names(&b, "c.bevel_1"), 1);
}

/// A ball of radius `BALL` about the origin with a post standing on it up to `TOP`, `POST` square
/// unless a test says otherwise.
const BALL: f64 = 41.23;
const POST: Vec2 = Vec2::new(28.5, 28.5);
const TOP: f64 = 60.0;

/// The post's sides in the order of [`Profile::rect`]'s edges, each with its outward normal.
const WALLS: [(&str, Vec3); 4] = [
    ("post.v_min", Vec3::new(0.0, -1.0, 0.0)),
    ("post.u_max", Vec3::new(1.0, 0.0, 0.0)),
    ("post.v_max", Vec3::new(0.0, 1.0, 0.0)),
    ("post.u_min", Vec3::new(-1.0, 0.0, 0.0)),
];

fn post_on_ball(centre: Vec2, size: Vec2) -> Brep {
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let foot = Profile::rect(centre, size.x, size.y);
    let post = extrude(&foot, &at_z(0.0), TOP, "post").unwrap();
    union(&ball, &post).unwrap()
}

/// Wall `w`'s distance from the ball's centre, and where the post's middle and half its width
/// lie along the wall.
fn wall_place(centre: Vec2, size: Vec2, w: usize) -> (f64, f64, f64) {
    let n = WALLS[w].1;
    let along = Vec3::Z.cross(n);
    let c = Vec3::new(centre.x, centre.y, 0.0);
    let half = |v: Vec3| 0.5 * (v.x.abs() * size.x + v.y.abs() * size.y);
    (c.dot(n) + half(n), c.dot(along), half(along))
}

/// Gauss-Legendre quadrature of `f` over `[a, b]`, five points on each of 64 panels: exact for
/// degree 9 on each panel, so far below 1e-12 for the smooth integrands here.
fn gauss(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let inner = (5.0 - 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let outer = (5.0 + 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0;
    let (wi, wo) = (
        (322.0 + 13.0 * 70f64.sqrt()) / 900.0,
        (322.0 - 13.0 * 70f64.sqrt()) / 900.0,
    );
    let rule = [
        (0.0, 128.0 / 225.0),
        (inner, wi),
        (-inner, wi),
        (outer, wo),
        (-outer, wo),
    ];
    let panels = 64;
    let h = (b - a) / panels as f64;
    (0..panels)
        .map(|k| {
            let mid = a + (k as f64 + 0.5) * h;
            let sum: f64 = rule.iter().map(|(x, w)| w * f(mid + 0.5 * h * x)).sum();
            sum * 0.5 * h
        })
        .sum()
}

/// Where a foot blend stops along its wall, as the coordinate `y` along the wall of its end at
/// the distance `x` from the ball's centre square to the wall: on the plane of the wall beside
/// it, with a flat end there; on that plane under the blend of that wall, which it crosses past
/// the corner, with no end of its own; on the plane through the ball's centre between the two
/// walls, `y = ±x`; or, for a round whose ball swings round the post's edge at `y` to the next
/// wall's ([`Swing`]), on the plane through the line from the ball's centre square to the wall
/// and the rolling ball's centre where it reaches the edge, which turns about that line by
/// `asin(y/ρc)`, `ρc` the round's spine.
#[derive(Clone, Copy)]
enum Stop {
    Wall(f64),
    Under(f64),
    Miter(f64),
    Swing(f64),
}

impl Stop {
    fn at(self, x: f64) -> f64 {
        match self {
            Stop::Wall(y) | Stop::Under(y) | Stop::Swing(y) => y,
            Stop::Miter(sign) => sign * x,
        }
    }
}

/// A foot blend's size: a fillet's radius, or a chamfer's setback on the wall and the ball; or
/// the radius of the round of a hole's rim, whose ball rolls inside the ball it rounds.
#[derive(Clone, Copy)]
enum Size {
    Round(f64),
    Bevel(f64),
    Rim(f64),
}

/// One foot blend, worked by hand in the half plane through the line from the ball's centre
/// square to the wall: `x` along that line and `ρ` the distance from it. The wall is the line
/// `x = a` and the ball the circle `x² + ρ² = R²`, meeting at the edge. A fillet's rolling ball of
/// radius `r` touches both with its centre at `(ρc, a + r)`, `ρc² = (R + r)² − (a + r)²`; a
/// chamfer runs straight from the wall `d` up from the edge to the ball a chord `d` from it. The
/// blend's material is the spandrel between the three, turned about the line: a point of it at
/// `(ρ, x)` lies between the two stops over the angle `asin(hi/ρ) − asin(lo/ρ)`.
struct Foot {
    /// The wall's distance from the ball's centre.
    a: f64,
    size: Size,
    stops: [Stop; 2],
}

impl Foot {
    fn edge(&self) -> f64 {
        (BALL * BALL - self.a * self.a).sqrt()
    }

    /// A fillet's spine: its ball's distance from the line. A rim's ball rolls inside the
    /// ball, its centre `R − r` from the middle.
    fn spine(&self, r: f64) -> f64 {
        let reach = match self.size {
            Size::Rim(_) => BALL - r,
            _ => BALL + r,
        };
        (reach.powi(2) - (self.a + r).powi(2)).sqrt()
    }

    /// The elevation above the `ρ` axis, seen from the ball's centre, of the blend's contact
    /// with the wall, of the edge, and of its contact with the ball.
    fn elevations(&self) -> [f64; 3] {
        let edge = (self.a / BALL).asin();
        match self.size {
            Size::Round(r) => [
                self.a.atan2(self.spine(r)),
                edge,
                ((self.a + r) / (BALL + r)).asin(),
            ],
            Size::Bevel(d) => [
                self.a.atan2(self.edge() + d),
                edge,
                edge + 2.0 * (d / (2.0 * BALL)).asin(),
            ],
            Size::Rim(r) => [
                self.a.atan2(self.spine(r)),
                edge,
                ((self.a + r) / (BALL - r)).asin(),
            ],
        }
    }

    /// The blend's section from the wall to the ball, as `(ρ, x)` and its speed `(ρ′, x′)`, over
    /// `t` from 0 to [`Foot::last`]: a fillet's arc by the angle its ball has turned from the
    /// wall's contact, a chamfer's line by the fraction of it.
    fn section(&self, t: f64) -> [f64; 4] {
        match self.size {
            Size::Round(r) => [
                self.spine(r) - r * t.sin(),
                self.a + r - r * t.cos(),
                -r * t.cos(),
                r * t.sin(),
            ],
            // A rim's ball turns the other way, from the wall out to the ball round it.
            Size::Rim(r) => [
                self.spine(r) + r * t.sin(),
                self.a + r - r * t.cos(),
                r * t.cos(),
                r * t.sin(),
            ],
            Size::Bevel(d) => {
                let ball = self.elevations()[2];
                let (w, b) = (self.edge() + d, Vec2::new(ball.cos(), ball.sin()) * BALL);
                let run = Vec2::new(b.x - w, b.y - self.a);
                [w + t * run.x, self.a + t * run.y, run.x, run.y]
            }
        }
    }

    fn last(&self) -> f64 {
        match self.size {
            Size::Round(r) => ((self.a + r) / (BALL + r)).acos(),
            Size::Bevel(_) => 1.0,
            Size::Rim(r) => (-(self.a + r) / (BALL - r)).acos(),
        }
    }

    /// The angle about the line from the ball's centre square to the wall at which the blend
    /// stops at `stop`, at the point `(ρ, x)`.
    fn angle(&self, stop: Stop, rho: f64, x: f64) -> f64 {
        match (stop, self.size) {
            (Stop::Swing(y), Size::Round(r)) => (y / self.spine(r)).asin(),
            (Stop::Swing(_), _) => panic!("only a round's ball swings"),
            _ => (stop.at(x) / rho).asin(),
        }
    }

    fn turn(&self, rho: f64, x: f64) -> f64 {
        self.angle(self.stops[1], rho, x) - self.angle(self.stops[0], rho, x)
    }

    /// The integral of `f(ρ, x)` over the spandrel, by lines square to the wall: at the height
    /// `x` of each point of the blend's section, from the ball out to that point. This holds
    /// for a wall on either side of the ball's centre. A rim's spandrel lies inside the ball,
    /// from its section out to the ball.
    fn over_spandrel(&self, f: impl Fn(f64, f64) -> f64) -> f64 {
        let out = gauss(0.0, self.last(), |t| {
            let [rho, x, _, d_x] = self.section(t);
            gauss((BALL * BALL - x * x).sqrt(), rho, |q| f(q, x)) * d_x
        });
        match self.size {
            Size::Rim(_) => -out,
            _ => out,
        }
    }

    fn volume(&self) -> f64 {
        self.over_spandrel(|rho, x| rho * self.turn(rho, x))
    }

    /// The area the blend adds: its own face, less the strips of the wall and the ball it
    /// covers, and the flat end it leaves on each wall it stops on.
    fn area(&self) -> f64 {
        let [_, edge, ball] = self.elevations();
        let swept = |rho: f64, x: f64| rho * self.turn(rho, x);
        let face = gauss(0.0, self.last(), |t| {
            let [rho, x, d_rho, d_x] = self.section(t);
            d_rho.hypot(d_x) * swept(rho, x)
        });
        let on_wall = gauss(self.edge(), self.section(0.0)[0], |rho| swept(rho, self.a)).abs();
        let on_ball = gauss(edge, ball, |psi| {
            BALL * swept(BALL * psi.cos(), BALL * psi.sin())
        });
        let ends: f64 = self
            .stops
            .iter()
            .map(|stop| match *stop {
                Stop::Wall(y) => self.over_spandrel(|rho, _| rho / (rho * rho - y * y).sqrt()),
                Stop::Under(_) | Stop::Miter(_) | Stop::Swing(_) => 0.0,
            })
            .sum();
        face - on_wall - on_ball + ends
    }
}

/// The volume and area of the post on the ball before any blend: the ball, and the post above
/// it, whose foot is the ball's surface over the post's rectangle.
fn post_on_ball_measures(centre: Vec2, size: Vec2) -> (f64, f64) {
    let (lo, hi) = (centre - size * 0.5, centre + size * 0.5);
    let over_foot = |f: &dyn Fn(f64) -> f64| {
        gauss(lo.x, hi.x, |x| {
            gauss(lo.y, hi.y, |y| f(BALL * BALL - x * x - y * y))
        })
    };
    let volume =
        4.0 / 3.0 * PI * BALL.powi(3) + size.x * size.y * TOP - over_foot(&|zz: f64| zz.sqrt());
    // A wall at the distance `a` meets the ball in a circle of radius `c`, c² = R² − a².
    let under = |a: f64, lo: f64, hi: f64| {
        let c = (BALL * BALL - a * a).sqrt();
        let to = |y: f64| 0.5 * (y * (c * c - y * y).sqrt() + c * c * (y / c).asin());
        to(hi) - to(lo)
    };
    let walls = 2.0 * (size.x + size.y) * TOP
        - under(hi.x, lo.y, hi.y)
        - under(lo.x, lo.y, hi.y)
        - under(hi.y, lo.x, hi.x)
        - under(lo.y, lo.x, hi.x);
    let area =
        4.0 * PI * BALL * BALL - over_foot(&|zz: f64| BALL / zz.sqrt()) + size.x * size.y + walls;
    (volume, area)
}

/// The corner two foot blends cross past, worked by hand: their walls stand square to each
/// other, `far` the one farther from the ball's centre, and `x` and `y` run square to them. Over
/// the point `(x, y)` the far wall's blend, about the `x` axis at the distance `ρ(x)` from it,
/// stands `√(ρ(x)² − y²)` high, the near wall's the same with the two exchanged, and the ball
/// `√(R² − x² − y²)`; the lower blend bounds the corner. The far wall's blend is the lower along
/// its own wall up to where the near wall's surface comes down to its contact there, the near
/// end of the crease; from there the two cross once on every line square to either wall, out to
/// where both contacts on the ball meet.
struct Crossing<'a> {
    far: &'a Foot,
    near: &'a Foot,
}

impl Crossing<'_> {
    /// How much higher the far blend stands than the near one over the sections `tx` and `ty`.
    fn over(&self, tx: f64, ty: f64) -> f64 {
        let ([rho_x, x, ..], [rho_y, y, ..]) = (self.far.section(tx), self.near.section(ty));
        (rho_x * rho_x - y * y).sqrt() - (rho_y * rho_y - x * x).sqrt()
    }

    /// The heights of the far blend, the near blend and the ball over the sections `tx`, `ty`.
    fn heights(&self, tx: f64, ty: f64) -> [f64; 3] {
        let ([rho_x, x, ..], [rho_y, y, ..]) = (self.far.section(tx), self.near.section(ty));
        [
            (rho_x * rho_x - y * y).sqrt(),
            (rho_y * rho_y - x * x).sqrt(),
            (BALL * BALL - x * x - y * y).sqrt(),
        ]
    }

    /// Where `f` changes sign over `[lo, hi]`; `hi` where it keeps the sign it starts with all
    /// the way, as where a large round of a hole's rim stays the higher over a whole line across
    /// the other's strip.
    fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
        let rising = f(hi) > 0.0;
        if f(lo) * f(hi) >= 0.0 {
            return hi;
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if (f(mid) < 0.0) == rising {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The near blend's section the crease lies on over the far blend's section `tx`.
    fn across_near(&self, tx: f64) -> f64 {
        Self::bisect(|ty| self.over(tx, ty), 0.0, self.near.last())
    }

    /// The far blend's section the crease lies on over the near blend's section `ty`, past the
    /// crease's near end.
    fn across_far(&self, ty: f64) -> f64 {
        Self::bisect(|tx| -self.over(tx, ty), 0.0, self.far.last())
    }

    /// The volume by columns: the lower blend's height above the ball over every `(x, y)`.
    fn volume_by_columns(&self) -> f64 {
        gauss(0.0, self.far.last(), |tx| {
            let column = |ty: f64| {
                let [over_far, over_near, ball] = self.heights(tx, ty);
                (over_far.min(over_near) - ball) * self.near.section(ty)[3]
            };
            let crease = self.across_near(tx);
            let low = gauss(0.0, crease, column) + gauss(crease, self.near.last(), column);
            low * self.far.section(tx)[3]
        })
    }

    /// The patch of the far blend's surface up to the crease, `f(ρ, x, ρ′, x′)` summed over it:
    /// at the section `tx` it turns about the `x` axis from the near wall's plane to the crease.
    fn on_far(&self, f: impl Fn([f64; 4]) -> f64) -> f64 {
        gauss(0.0, self.far.last(), |tx| {
            let s = self.far.section(tx);
            let crease = self.near.section(self.across_near(tx))[1];
            f(s) * s[0] * ((crease / s[0]).asin() - (self.near.a / s[0]).asin())
        })
    }

    /// The same for the near blend's surface, which starts at the crease's near end.
    fn on_near(&self, f: impl Fn([f64; 4]) -> f64) -> f64 {
        gauss(self.across_near(0.0), self.near.last(), |ty| {
            let s = self.near.section(ty);
            let crease = self.far.section(self.across_far(ty))[1];
            f(s) * s[0] * ((crease / s[0]).asin() - (self.far.a / s[0]).asin())
        })
    }

    /// The ball's surface under the corner, `f(z)` summed over it.
    fn on_ball(&self) -> f64 {
        let (x1, y1) = (
            self.far.section(self.far.last())[1],
            self.near.section(self.near.last())[1],
        );
        gauss(self.far.a, x1, |x| {
            gauss(self.near.a, y1, |y| {
                BALL / (BALL * BALL - x * x - y * y).sqrt()
            })
        })
    }

    /// The corner's flat sides on the far wall's plane and the near wall's, and on the far
    /// wall's the step left above the far blend's contact, under the near blend's end.
    fn flats(&self) -> [f64; 3] {
        let start = self.across_near(0.0);
        let on_far_wall = |pick: fn([f64; 3]) -> f64| {
            move |ty: f64| pick(self.heights(0.0, ty)) * self.near.section(ty)[3]
        };
        let far_wall = gauss(0.0, start, on_far_wall(|h| h[0] - h[2]))
            + gauss(start, self.near.last(), on_far_wall(|h| h[1] - h[2]));
        let step = gauss(0.0, start, on_far_wall(|h| h[1] - h[0]));
        let near_wall = gauss(0.0, self.far.last(), |tx| {
            let [over_far, over_near, ball] = self.heights(tx, 0.0);
            assert!(over_far <= over_near);
            (over_far - ball) * self.far.section(tx)[3]
        });
        [far_wall, near_wall, step]
    }

    /// The volume by the divergence theorem: a third of the flux of position out through the
    /// corner's five sides. Position dotted with the outward normal is `−R` on the ball, minus
    /// the wall's distance on each flat side, and `(ρx′ − xρ′)` over the section's speed on a
    /// blend's surface.
    fn volume_by_flux(&self) -> f64 {
        let flux = |[rho, x, d_rho, d_x]: [f64; 4]| rho * d_x - x * d_rho;
        let [far_wall, near_wall, _] = self.flats();
        (self.on_far(flux) + self.on_near(flux)
            - BALL * self.on_ball()
            - self.far.a * far_wall
            - self.near.a * near_wall)
            / 3.0
    }

    /// The area the corner adds: the two patches and the step, less the ball it covers.
    fn area(&self) -> f64 {
        let speed = |[_, _, d_rho, d_x]: [f64; 4]| d_rho.hypot(d_x);
        self.on_far(speed) + self.on_near(speed) + self.flats()[2] - self.on_ball()
    }

    /// What two rounds of a hole's rim take off at the hole's corner, where the higher of the
    /// two bounds the solid: the ball's height above it over every `(x, y)` between the two
    /// walls' planes and the rounds' contacts on the ball.
    fn rim_volume(&self) -> f64 {
        gauss(0.0, self.far.last(), |tx| {
            let column = |ty: f64| {
                let [over_far, over_near, ball] = self.heights(tx, ty);
                (ball - over_far.max(over_near)) * self.near.section(ty)[3]
            };
            let crease = self.across_near(tx);
            let low = gauss(0.0, crease, column) + gauss(crease, self.near.last(), column);
            low * self.far.section(tx)[3]
        })
    }

    /// The area that corner adds: each round's patch where it is the higher, and the upright
    /// step on each wall's plane where the round past it stands above the one coming to it,
    /// less the ball they cover.
    fn rim_area(&self) -> f64 {
        let speed = |[_, _, d_rho, d_x]: [f64; 4]| d_rho.hypot(d_x);
        let (x1, y1) = (
            self.far.section(self.far.last())[1],
            self.near.section(self.near.last())[1],
        );
        let turned = |s: [f64; 4], lo: f64, hi: f64| {
            speed(s) * s[0] * ((hi / s[0]).asin() - (lo / s[0]).asin())
        };
        let far = gauss(0.0, self.far.last(), |tx| {
            let crease = self.near.section(self.across_near(tx))[1];
            let (lo, hi) = if self.over(tx, 0.0) > 0.0 {
                (self.near.a, crease)
            } else {
                (crease, y1)
            };
            turned(self.far.section(tx), lo, hi)
        });
        let start = self.across_near(0.0);
        let whole = if self.over(0.0, 0.5 * start) < 0.0 {
            gauss(0.0, start, |ty| {
                turned(self.near.section(ty), self.far.a, x1)
            })
        } else {
            0.0
        };
        let near = gauss(start, self.near.last(), |ty| {
            let crease = self.far.section(self.across_far(ty))[1];
            let (lo, hi) = if self.over(0.0, ty) < 0.0 {
                (self.far.a, crease)
            } else {
                (crease, x1)
            };
            turned(self.near.section(ty), lo, hi)
        });
        let on_far_wall = |ty: f64| {
            let [over_far, over_near, _] = self.heights(0.0, ty);
            (over_far - over_near).max(0.0) * self.near.section(ty)[3]
        };
        let on_near_wall = |tx: f64| {
            let [over_far, over_near, _] = self.heights(tx, 0.0);
            (over_near - over_far).max(0.0) * self.far.section(tx)[3]
        };
        let steps = gauss(0.0, start, on_far_wall)
            + gauss(start, self.near.last(), on_far_wall)
            + gauss(0.0, self.far.last(), on_near_wall);
        far + whole + near + steps - self.on_ball()
    }

    /// The crease's two ends as `(x, y, z)`: where the near blend's surface comes down to the
    /// far blend's contact on its wall, and where the two contacts on the ball meet.
    fn ends(&self) -> [[f64; 3]; 2] {
        let at = |tx: f64, ty: f64| {
            let (x, y) = (self.far.section(tx)[1], self.near.section(ty)[1]);
            [x, y, self.heights(tx, ty)[0]]
        };
        [
            at(0.0, self.across_near(0.0)),
            at(self.far.last(), self.near.last()),
        ]
    }
}

/// The fillet face named `name` rolls along wall `n`: it is the torus a ball of the fillet's
/// radius sweeps touching the wall and the ball, every point of its boundary lies on that torus,
/// on the wall's plane where it is tangent to the wall, on the ball where it is tangent to the
/// ball, on one of the two planes it stops on, or on the torus of a fillet it crosses, one of
/// `crossed`; and it has a boundary of each of the first two kinds.
fn assert_rolls(b: &Brep, name: &str, n: Vec3, foot: &Foot, crossed: &[(Vec3, Foot)]) {
    let Size::Round(r) = foot.size else {
        panic!("a fillet's face");
    };
    // A swing's patch is named as both rounds it joins; the round itself is the torus.
    let faces: Vec<_> = b
        .face_ids()
        .filter(|&f| b.face(f).names.iter().any(|x| x.to_string() == name))
        .filter(|&f| b.face(f).surface.kind() == "torus")
        .collect();
    assert_eq!(faces.len(), 1, "{name}");
    let face = b.face(faces[0]);
    let Surface::Torus(torus) = &face.surface else {
        panic!("{name} is a {}", face.surface.kind());
    };
    let exact = 1e-12 * BALL;
    assert!(
        (torus.frame.origin - n * (foot.a + r)).norm() <= exact,
        "{name}"
    );
    assert!(torus.frame.z.cross(n).norm() <= 1e-12, "{name}");
    assert!((torus.major - foot.spine(r)).abs() <= exact, "{name}");
    assert!((torus.minor - r).abs() <= exact, "{name}");

    let along = Vec3::Z.cross(n);
    let near = |x: f64| x.abs() <= 1e-9 * BALL;
    let on_torus = |q: Vec3, n: Vec3, foot: &Foot| {
        let x = q.dot(n);
        let rho = (q - n * x).norm();
        near((rho - foot.spine(r)).hypot(x - foot.a - r) - r)
    };
    let normal = |q: Vec3| {
        let uv = face.surface.project(q);
        face.surface.normal(uv.x, uv.y)
    };
    let mut seen = [0usize; 3];
    for &lp in &face.loops {
        for &c in &b.lp(lp).coedges {
            let edge = b.edge(b.coedge(c).edge);
            let curve = edge.curve.as_ref().expect("a fillet's edges are curves");
            let points: Vec<Vec3> = (0..=8)
                .map(|k| curve.eval(edge.range.0 + (edge.range.1 - edge.range.0) * k as f64 / 8.0))
                .collect();
            assert!(points.iter().all(|&q| on_torus(q, n, foot)), "{name}");
            // An end on the plane of the wall beside it may lie along the post's edge, on its own
            // wall's plane too: it is an end first.
            let stops = |stop: Stop| {
                let on = |q: &Vec3| match stop {
                    Stop::Swing(y) => {
                        let rho = foot.spine(r);
                        let height = (rho * rho - y * y).sqrt();
                        near((q.dot(along) * height - q.z * y) / rho)
                    }
                    _ => near(q.dot(along) - stop.at(q.dot(n))),
                };
                points.iter().all(on)
            };
            if stops(foot.stops[0]) || stops(foot.stops[1]) {
                seen[2] += 1;
            } else if points.iter().all(|q| near(q.dot(n) - foot.a)) {
                assert!(points.iter().all(|&q| normal(q).cross(n).norm() <= 1e-9));
                seen[0] += 1;
            } else if points.iter().all(|q| near(q.norm() - BALL)) {
                let radial = |q: Vec3| normal(q).cross(q).norm() <= 1e-9 * BALL;
                assert!(points.iter().all(|&q| radial(q)), "{name}");
                seen[1] += 1;
            } else {
                let crosses =
                    |(m, other): &(Vec3, Foot)| points.iter().all(|&q| on_torus(q, *m, other));
                assert!(crossed.iter().any(crosses), "{name}");
                seen[2] += 1;
            }
        }
    }
    assert!(
        seen[0] >= 1 && seen[1] >= 1 && seen[2] >= 2,
        "{name}: {seen:?}"
    );
}

/// The crease between the blend faces of walls `i` and `j`, the far and the near one, has the
/// hand-worked ends, and two rounds touch the ball there where their contacts on it meet.
fn assert_crease(b: &Brep, (i, far): (usize, Vec3), (j, near): (usize, Vec3), hand: &Crossing) {
    let face = |k: usize| {
        let name = match hand.far.size {
            Size::Round(_) | Size::Rim(_) => format!("foot.round_{k}"),
            Size::Bevel(_) => format!("foot.bevel_{k}"),
        };
        b.face_ids()
            .find(|&f| b.face(f).names.iter().any(|x| x.to_string() == name))
            .expect("a blend face")
    };
    let (fi, fj) = (face(i), face(j));
    let edges_of = |f| -> Vec<_> {
        let loops = b.face(f).loops.iter();
        loops
            .flat_map(|&lp| b.lp(lp).coedges.iter().map(|&c| b.coedge(c).edge))
            .collect()
    };
    let shared: Vec<_> = edges_of(fi)
        .into_iter()
        .filter(|e| edges_of(fj).contains(e))
        .collect();
    assert_eq!(shared.len(), 1, "one crease between {i} and {j}");
    let edge = b.edge(shared[0]);
    let ends = [edge.start, edge.end].map(|v| b.vertex(v).point);
    let round = matches!(hand.far.size, Size::Round(_));
    // Two blends that come to the post's edge within the tolerance of one height share one
    // corner there, within the tolerance of either's own.
    let level = (hand.far.a - hand.near.a).abs() < 1e-5;
    let within = if level { 1.5e-7 } else { 1e-9 * BALL };
    let hand = hand
        .ends()
        .map(|[x, y, z]| far * x + near * y + Vec3::Z * z);
    for (k, h) in hand.iter().enumerate() {
        let off = ends
            .iter()
            .map(|p| p.dist(*h))
            .fold(f64::INFINITY, f64::min);
        assert!(off <= within, "the crease's end {k} is {off} off");
    }
    if round {
        for f in [fi, fj] {
            let s = &b.face(f).surface;
            let uv = s.project(hand[1]);
            assert!(s.normal(uv.x, uv.y).cross(hand[1]).norm() <= 1e-9 * BALL);
        }
    }
}

/// A fillet's ball swinging round the post's edge between two walls of outward normals `ni` and
/// `nj`, worked by hand. The edge is the vertical line through `h`; the ball touches it and the
/// ball of radius `R`, so its centre is `c(ψ) = h + r·m(ψ) + z(ψ)·ẑ`, `m = cos ψ·nᵢ + sin ψ·nⱼ`
/// over the quarter turn from the one wall's side to the other's, with `|c| = R + r`: `z² = (R +
/// r)² − |h + r·m|²`. The rounds along the walls end on the planes through the ball's centre at
/// either end and the lines from the ball's centre square to their walls ([`Stop::Swing`]), and
/// between them the solid takes the corner `W`: bounded by the strip of the ball's circles from
/// the edge to the ball (a canal surface; G. Monge, *Application de l'analyse à la géométrie*,
/// 1807), the ball, the two walls and those two planes, through the ball's centre.
struct Swing {
    h: Vec3,
    ni: Vec3,
    nj: Vec3,
    r: f64,
}

impl Swing {
    fn new((centre, size): (Vec2, Vec2), wi: usize, wj: usize, r: f64) -> Swing {
        let (ni, nj) = (WALLS[wi].1, WALLS[wj].1);
        let half = |v: Vec3| 0.5 * (v.x.abs() * size.x + v.y.abs() * size.y);
        let h = Vec3::new(centre.x, centre.y, 0.0) + ni * half(ni) + nj * half(nj);
        Swing { h, ni, nj, r }
    }

    fn reach(&self) -> f64 {
        BALL + self.r
    }

    /// The ball's centre at the turn `ψ` and its first two derivatives: `z′ = −r·(h·m′)/z` from
    /// `z·z′ = −r·(h·m′)`, and `z″ = (r·(h·m) − z′²)/z` from its derivative.
    fn centre(&self, psi: f64) -> [Vec3; 3] {
        let (sn, cs) = psi.sin_cos();
        let m = self.ni * cs + self.nj * sn;
        let dm = self.nj * cs - self.ni * sn;
        let flat = self.h + m * self.r;
        let z = (self.reach().powi(2) - flat.dot(flat)).sqrt();
        let dz = -self.r * self.h.dot(dm) / z;
        let ddz = (self.r * self.h.dot(m) - dz * dz) / z;
        [
            flat + Vec3::Z * z,
            dm * self.r + Vec3::Z * dz,
            -m * self.r + Vec3::Z * ddz,
        ]
    }

    /// The integral of `f(q, d)` over the strip, `q = c + r·d` its point and `d` the direction
    /// from the ball's centre, turned by `α` from `−m`, toward the edge, to `−c/|c|`, toward the
    /// ball. Every `d` is square to `c′`, and the strip's area element is `r·|c′|·(1 −
    /// r·(d·c″)/|c′|²) dψ dα`.
    fn over_strip(&self, f: impl Fn(Vec3, Vec3) -> f64) -> f64 {
        gauss(0.0, FRAC_PI_2, |psi| {
            let [c, dc, ddc] = self.centre(psi);
            let (sn, cs) = psi.sin_cos();
            let d1 = -(self.ni * cs + self.nj * sn);
            let d2 = c * (-1.0 / self.reach());
            let k = d1.dot(d2);
            let across = (1.0 - k * k).sqrt();
            let e2 = (d2 - d1 * k) * (1.0 / across);
            let speed = dc.dot(dc);
            gauss(0.0, across.atan2(k), |alpha| {
                let d = d1 * alpha.cos() + e2 * alpha.sin();
                let fac = 1.0 - self.r * d.dot(ddc) / speed;
                f(c + d * self.r, d) * self.r * speed.sqrt() * fac
            })
        })
    }

    /// Where the edge comes down to the ball.
    fn foot(&self) -> Vec3 {
        self.h + Vec3::Z * (BALL * BALL - self.h.dot(self.h)).sqrt()
    }

    /// The wall of normal `n` that the ball leaves at the end `psi`, the other wall's normal
    /// `other`: the piece of it `W` takes, its area, and the end's line across it meeting the
    /// ball. That line runs from the ball's contact on the edge, `e = c − r·n`, toward the point
    /// `a·n` of the wall nearest the ball's centre, and meets the circle of radius `√(R² − a²)`
    /// about that point at `k`; the piece between it, the edge and the circle is the triangle of
    /// `a·n`, `e` and the edge's foot less the sector of that circle between `k` and the foot.
    /// Where `k` lies past the edge, off the wall, toward `other`, the round turned up to its end
    /// covers that piece of the wall's plane beyond the edge, and `W` gives it back: its area
    /// counts against `W`.
    fn wall(&self, n: Vec3, other: Vec3, psi: f64) -> (f64, Vec3) {
        let a = self.h.dot(n);
        let middle = n * a;
        let e = self.centre(psi)[0] - n * self.r;
        let circle = (BALL * BALL - a * a).sqrt();
        let to = e - middle;
        let k = middle + to * (circle / to.norm());
        let foot = self.foot() - middle;
        let sector = (k - middle)
            .cross(foot)
            .norm()
            .atan2((k - middle).dot(foot));
        let area = 0.5 * to.cross(foot).norm() - 0.5 * circle * circle * sector;
        let side = if (k - self.foot()).dot(other) > 0.0 {
            -1.0
        } else {
            1.0
        };
        (side * area, k)
    }

    /// The area of the ball `W` covers, by Gauss and Bonnet on the unit sphere: round its
    /// boundary, from the contact at the start along the end's great circle to the first wall's
    /// foot, along the two walls' feet, small circles, through the edge's foot, along the other
    /// end's great circle to the contact there, and back along the contact `c/|c|`.
    fn on_ball(&self, ki: Vec3, kj: Vec3) -> f64 {
        let dir = |v: Vec3| v * (1.0 / v.norm());
        let rho = self.reach();
        let (start, end) = (self.centre(0.0), self.centre(FRAC_PI_2));
        let (fi, fj) = (dir(start[0]), dir(end[0]));
        let (ki, kj, e) = (dir(ki), dir(kj), dir(self.foot()));
        // Along a great circle from `x` to `y`: the tangent leaving `x` and arriving at `y`.
        let great = |x: Vec3, y: Vec3| (dir(y - x * x.dot(y)), dir(y * x.dot(y) - x));
        // Along the small circle about `n` from `x` to `y`: the tangents there, and the turn
        // its geodesic curvature adds, `cos β` over the angle it sweeps.
        let small = |n: Vec3, x: Vec3, y: Vec3| {
            let (px, py) = (x - n * n.dot(x), y - n * n.dot(y));
            let sweep = n.dot(px.cross(py)).atan2(px.dot(py));
            let way = sweep.signum();
            (
                dir(n.cross(x)) * way,
                dir(n.cross(y)) * way,
                n.dot(x) * sweep,
            )
        };
        let (fi_out, ki_in) = great(fi, ki);
        let (ki_out, ei_in, turn_i) = small(self.ni, ki, e);
        let (ej_out, kj_in, turn_j) = small(self.nj, e, kj);
        let (kj_out, fj_in) = great(kj, fj);
        // Back along the contact, `ψ` falling: `κ_g ds = −det(c, c′, c″)/(ρ·|c′|²) dψ`.
        let turn_contact = -gauss(0.0, FRAC_PI_2, |psi| {
            let [c, dc, ddc] = self.centre(psi);
            c.dot(dc.cross(ddc)) / (rho * dc.dot(dc))
        });
        let (fj_out, fi_in) = (dir(-end[1]), dir(-start[1]));
        let corner = |p: Vec3, tin: Vec3, tout: Vec3| p.dot(tin.cross(tout)).atan2(tin.dot(tout));
        let corners = corner(fi, fi_in, fi_out)
            + corner(ki, ki_in, ki_out)
            + corner(e, ei_in, ej_out)
            + corner(kj, kj_in, kj_out)
            + corner(fj, fj_in, fj_out);
        let left = 2.0 * PI - corners - turn_i - turn_j - turn_contact;
        // Run the other way round, the sum is the rest of the sphere's.
        let area = if left > 2.0 * PI {
            4.0 * PI - left
        } else {
            left
        };
        BALL * BALL * area
    }

    /// The volume and area `W` adds: by the divergence theorem about the ball's centre, the end
    /// planes through it adding nothing, the strip `−(q·d)` over its area (`W`'s outward normal
    /// there is `−d`), the ball `−R` over the area it gives up and each wall `−a` over its piece;
    /// and the strip less the ball and the walls it covers.
    fn measures(&self) -> (f64, f64) {
        let (wall_i, ki) = self.wall(self.ni, self.nj, 0.0);
        let (wall_j, kj) = self.wall(self.nj, self.ni, FRAC_PI_2);
        let ball = self.on_ball(ki, kj);
        let strip = self.over_strip(|_, _| 1.0);
        let flux = self.over_strip(|q, d| -q.dot(d));
        let (ai, aj) = (self.h.dot(self.ni), self.h.dot(self.nj));
        let volume = (flux - BALL * ball - ai * wall_i - aj * wall_j) / 3.0;
        (volume, strip - ball - wall_i - wall_j)
    }

    /// The distance from `q` to the path of the ball's centre.
    fn off_path(&self, q: Vec3) -> f64 {
        let d = |psi: f64| self.centre(psi)[0].dist(q);
        let n = 400;
        let step = FRAC_PI_2 / n as f64;
        let best = (0..=n).min_by(|&a, &b| d(a as f64 * step).total_cmp(&d(b as f64 * step)));
        let mid = best.unwrap() as f64 * step;
        let (mut lo, mut hi) = ((mid - step).max(0.0), (mid + step).min(FRAC_PI_2));
        for _ in 0..100 {
            let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
            if d(a) < d(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        d(0.5 * (lo + hi))
    }

    /// Whether the ball's circles along the strip keep clear of their neighbours', so that the
    /// strip bounds the balls: its area element's factor `1 − r·(d·c″)/|c′|²` positive over it
    /// ([`Swing::over_strip`]), sampled. Where the contact climbs to a peak inside the turn, the
    /// balls either side hide the strip beside the edge there.
    fn clear(&self) -> bool {
        let n = 256;
        (0..=n).all(|i| {
            let psi = FRAC_PI_2 * i as f64 / n as f64;
            let [c, dc, ddc] = self.centre(psi);
            let (sn, cs) = psi.sin_cos();
            let d1 = -(self.ni * cs + self.nj * sn);
            let d2 = c * (-1.0 / self.reach());
            let across = (d2 - d1 * d1.dot(d2)).unit().expect("contacts apart");
            let arc = d1.dot(d2).clamp(-1.0, 1.0).acos();
            (1..=64).all(|k| {
                let (sa, ca) = (arc * k as f64 / 64.0).sin_cos();
                let d = d1 * ca + across * sa;
                dc.dot(dc) - self.r * d.dot(ddc) > 0.0
            })
        })
    }

    /// Whether the edge's contact dips strictly within the turn, so that the strip folds over
    /// the edge in two faces: where `m` points along `h`, `h·nᵢ` and `h·nⱼ` both positive. A dip
    /// as near an end as the tolerance still folds: the ball turns through it by more.
    fn folds(&self) -> bool {
        self.h.dot(self.ni) > 0.0 && self.h.dot(self.nj) > 0.0
    }
}

/// Every face of `b` that is no wall, ball or round lies on the strip of one of `swings`: each
/// point of it at the ball's radius from that swing's path of centres.
fn assert_swings(b: &Brep, swings: &[Swing]) {
    for f in b.face_ids() {
        let Surface::Nurbs(n) = &b.face(f).surface else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = n.domain();
        let points: Vec<Vec3> = (0..=6)
            .flat_map(|i| (0..=6).map(move |j| (i, j)))
            .map(|(i, j)| {
                let (u, v) = (i as f64 / 6.0, j as f64 / 6.0);
                b.face(f)
                    .surface
                    .eval(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v)
            })
            .collect();
        let on = |sw: &Swing| {
            points
                .iter()
                .all(|&q| (sw.off_path(q) - sw.r).abs() <= tol::LINEAR)
        };
        assert!(swings.iter().any(on), "face {f:?} on no swing's strip");
    }
}

/// The post of `size` on the ball at `centre` with the foot of each wall of `walls` blended at
/// `blend`, each blend stopping as `stops` gives for it, and each two of `crossing`, by their
/// places in `walls`, crossing past the corner between them: every fillet face held to the
/// hand-worked torus, every crease to its hand-worked ends, and the solid to the hand-worked
/// volume and area. A crossing corner's volume is worked two ways, which must agree.
fn assert_foot(
    post: (Vec2, Vec2),
    blend: Size,
    walls: &[usize],
    stops: &[[Stop; 2]],
    crossing: &[[usize; 2]],
) -> Brep {
    let miter = assert_foot_with(post, blend, walls, stops, crossing, false);
    if matches!(blend, Size::Round(_)) && walls.len() > 1 {
        assert_foot_with(post, blend, walls, stops, crossing, true)
    } else {
        miter
    }
}

fn assert_foot_with(
    (centre, size): (Vec2, Vec2),
    blend: Size,
    walls: &[usize],
    stops: &[[Stop; 2]],
    crossing: &[[usize; 2]],
    sweep: bool,
) -> Brep {
    let body = post_on_ball(centre, size);
    let pairs: Vec<(&str, &str)> = walls.iter().map(|&w| (WALLS[w].0, "ball.skin")).collect();
    let b = match blend {
        Size::Round(r) if sweep => common::swept(&body, &pairs, r, "foot"),
        Size::Round(r) | Size::Rim(r) => fillet(&body, &pairs, r, "foot"),
        Size::Bevel(d) => chamfer(&body, &pairs, d, "foot"),
    }
    .unwrap();
    // With Sweep the ball swings round every corner between two walls both blended, where its
    // circles keep clear along the swing ([`Swing::clear`]): its stops there are the swing's,
    // whatever crossing or miter a chamfer takes, and the corner is the swing's. Where one
    // corner's do not, the rounds cross past at every corner, as a chamfer's do.
    let swings: Vec<(usize, usize)> = match blend {
        Size::Round(_) if sweep => (0..walls.len())
            .flat_map(|k| (0..walls.len()).map(move |l| (k, l)))
            .filter(|&(k, l)| (walls[k] + 1) % 4 == walls[l])
            .collect(),
        _ => Vec::new(),
    };
    let clear = |&(i, j): &(usize, usize)| match blend {
        Size::Round(r) => Swing::new((centre, size), walls[i], walls[j], r).clear(),
        _ => false,
    };
    let swings = if swings.iter().all(clear) {
        swings
    } else {
        Vec::new()
    };
    let crossing: &[[usize; 2]] = if swings.is_empty() { crossing } else { &[] };
    let stops: Vec<[Stop; 2]> = (0..walls.len())
        .map(|k| {
            let mut own = stops[k];
            for &(i, j) in &swings {
                if k != i && k != j {
                    continue;
                }
                let Size::Round(r) = blend else { continue };
                let sw = Swing::new((centre, size), walls[i], walls[j], r);
                let n = WALLS[walls[k]].1;
                let y = sw.h.dot(Vec3::Z.cross(n));
                let middle = wall_place(centre, size, walls[k]).1;
                own[usize::from(y > middle)] = Stop::Swing(y);
            }
            own
        })
        .collect();
    let foot = |k: usize| {
        let a = wall_place(centre, size, walls[k]).0;
        let stops = stops[k];
        (
            WALLS[walls[k]].1,
            Foot {
                a,
                size: blend,
                stops,
            },
        )
    };
    let (mut volume, mut area) = post_on_ball_measures(centre, size);
    for k in 0..walls.len() {
        let (n, f) = foot(k);
        let crossed: Vec<(Vec3, Foot)> = crossing
            .iter()
            .filter(|pair| pair.contains(&k))
            .map(|pair| foot(pair[0] + pair[1] - k))
            .collect();
        if let Size::Round(_) = blend {
            assert_rolls(&b, &format!("foot.round_{k}"), n, &f, &crossed);
        }
        volume += f.volume();
        area += f.area();
    }
    for &[i, j] in crossing {
        let [(i, (ni, fi)), (j, (nj, fj))] = if foot(i).1.a > foot(j).1.a {
            [(i, foot(i)), (j, foot(j))]
        } else {
            [(j, foot(j)), (i, foot(i))]
        };
        let hand = Crossing {
            far: &fi,
            near: &fj,
        };
        let (columns, flux) = (hand.volume_by_columns(), hand.volume_by_flux());
        assert!(
            (columns - flux).abs() <= 1e-9 * columns,
            "the corner by columns {columns} and by flux {flux}"
        );
        volume += columns;
        area += hand.area();
        assert_crease(&b, (i, ni), (j, nj), &hand);
    }
    let swung: Vec<Swing> = swings
        .iter()
        .map(|&(i, j)| {
            let Size::Round(r) = blend else {
                unreachable!("only rounds swing")
            };
            Swing::new((centre, size), walls[i], walls[j], r)
        })
        .collect();
    let mut patches = 0;
    for sw in &swung {
        let (v, a) = sw.measures();
        volume += v;
        area += a;
        patches += if sw.folds() { 2 } else { 1 };
    }
    assert_swings(&b, &swung);
    assert_solid(&b, volume, area);
    assert_eq!(b.face_count(), 6 + walls.len() + patches);
    assert_eq!(kinds(&b, "nurbs"), patches);
    let surface = match blend {
        Size::Round(_) | Size::Rim(_) => "torus",
        Size::Bevel(_) => "cone",
    };
    assert_eq!(kinds(&b, surface), walls.len());
    assert_eq!(kinds(&b, "sphere"), 1);
    b
}

const FILLET: Size = Size::Round(5.92);
const MITERED: [Stop; 2] = [Stop::Miter(-1.0), Stop::Miter(1.0)];

const SQUARE: (Vec2, Vec2) = (Vec2::ZERO, POST);

/// The stops of a blend on wall `w` of the post that ends on the planes of both walls beside it.
fn free(centre: Vec2, size: Vec2, w: usize) -> [Stop; 2] {
    let (_, middle, half) = wall_place(centre, size, w);
    [Stop::Wall(middle - half), Stop::Wall(middle + half)]
}

/// The same where the walls beside it are blended too, and it crosses their blends.
fn under(centre: Vec2, size: Vec2, w: usize) -> [Stop; 2] {
    let (_, middle, half) = wall_place(centre, size, w);
    [Stop::Under(middle - half), Stop::Under(middle + half)]
}

#[test]
fn a_square_post_on_a_ball_has_four_mitered_foot_rounds_by_default() {
    let (c, s) = SQUARE;
    let body = post_on_ball(c, s);
    // The two tori at each upright are mirror images in the diagonal plane.
    // Integrate each strip up to y = ±x, with no swept patch between them.
    let foot = Foot {
        a: s.x / 2.,
        size: FILLET,
        stops: MITERED,
    };
    let (v, a) = post_on_ball_measures(c, s);
    let want = (v + 4. * foot.volume(), a + 4. * foot.area());
    let pairs = WALLS.map(|(name, _)| (name, "ball.skin"));
    let ids = WALLS.map(|(_, n)| {
        let xy = n * (s.x / 2.) + Vec3::Z.cross(n);
        let p = xy + Vec3::Z * (BALL * BALL - xy.dot(xy)).sqrt();
        measure::edge_at(&body, p).unwrap().0
    });
    for out in [
        fillet(&body, &pairs, 5.92, "foot"),
        fillet_edges(&body, &ids, 5.92, "foot"),
    ] {
        let b = out.unwrap();
        assert_solid(&b, want.0, want.1);
        assert_eq!(kinds(&b, "torus"), 4);
    }
}

#[test]
fn a_square_post_on_a_ball_takes_fillets_swung_round_its_corners() {
    // Each corner's two walls are mirror images in a plane through the ball's centre, and the
    // ball swings round the post's edge between them: its contact there dips to that plane and
    // climbs back, so each corner's patch folds into two faces, and each torus ends on the plane
    // through the ball's centre where its contact on the wall comes to the edge.
    let b = assert_foot(SQUARE, FILLET, &[0, 1, 2, 3], &[MITERED; 4], &[]);
    assert_eq!(kinds(&b, "plane"), 5);
    for k in 0..4 {
        let name = format!("foot.round_{k}");
        let tori = b.face_ids().filter(|&f| {
            b.face(f).surface.kind() == "torus"
                && b.face(f).names.iter().any(|x| x.to_string() == name)
        });
        assert_eq!(tori.count(), 1);
    }
}

#[test]
fn a_foot_round_the_seam_of_the_ball_parts_is_built_as_one_face() {
    // The ball's seam meets the foot of the wall `u_max` at its middle, y = 0, and parts that
    // edge in two. The round along both is one face of the solid as it is sewn: one edge along
    // the wall, where nothing else ends, and two along the ball, which meet where the seam now
    // ends, on the round's section through the seam.
    for (c, s) in [SQUARE, (Vec2::new(5.0, 3.0), POST)] {
        let pairs: Vec<(&str, &str)> = WALLS.iter().map(|w| (w.0, "ball.skin")).collect();
        let b = fillet(&post_on_ball(c, s), &pairs, 5.92, "foot").unwrap();
        let round = b
            .face_ids()
            .find(|&f| {
                b.face(f).surface.kind() == "torus"
                    && b.face(f)
                        .names
                        .iter()
                        .any(|x| x.to_string() == "foot.round_1")
            })
            .unwrap();
        let wall = wall_place(c, s, 1).0;
        let (mut on_wall, mut on_ball, mut seam_ends) = (0, 0, 0);
        for &lp in &b.face(round).loops {
            for &co in &b.lp(lp).coedges {
                let edge = b.edge(b.coedge(co).edge);
                let curve = edge.curve.as_ref().unwrap();
                let points: Vec<Vec3> = (0..=4)
                    .map(|k| {
                        curve.eval(edge.range.0 + (edge.range.1 - edge.range.0) * k as f64 / 4.0)
                    })
                    .collect();
                if points.iter().all(|q| (q.x - wall).abs() <= 1e-9) {
                    on_wall += 1;
                } else if points.iter().all(|q| (q.norm() - BALL).abs() <= 1e-9) {
                    on_ball += 1;
                    let ends = [edge.start, edge.end].map(|v| b.vertex(v).point);
                    seam_ends += ends.iter().filter(|q| q.y.abs() <= 1e-9).count();
                }
            }
        }
        assert_eq!((on_wall, on_ball, seam_ends), (1, 2, 2));
    }
}

#[test]
fn a_square_post_on_a_ball_takes_chamfers_mitered_at_its_corners() {
    let b = assert_foot(SQUARE, Size::Bevel(3.0), &[0, 1, 2, 3], &[MITERED; 4], &[]);
    for k in 0..4 {
        assert_eq!(names(&b, &format!("foot.bevel_{k}")), 1);
    }
}

#[test]
fn a_foot_fillet_on_a_ball_ends_on_the_walls_beside_it() {
    let (c, s) = SQUARE;
    assert_foot(SQUARE, FILLET, &[1], &[free(c, s, 1)], &[]);
    assert_foot(
        SQUARE,
        FILLET,
        &[1, 3],
        &[free(c, s, 1), free(c, s, 3)],
        &[],
    );
    // Off the ball's centre the two ends differ.
    let c = Vec2::new(5.0, 3.0);
    assert_foot((c, s), FILLET, &[1], &[free(c, s, 1)], &[]);
    assert_foot((c, s), FILLET, &[0], &[free(c, s, 0)], &[]);
}

#[test]
fn foot_fillets_on_a_ball_miter_where_they_meet_and_end_on_a_wall_where_they_do_not() {
    let (c, s) = SQUARE;
    let ([lo, _], [_, hi]) = (free(c, s, 0), free(c, s, 2));
    let two = [
        [lo, Stop::Miter(1.0)],
        [Stop::Miter(-1.0), free(c, s, 1)[1]],
    ];
    assert_foot(SQUARE, FILLET, &[0, 1], &two, &[]);
    let three = [[lo, Stop::Miter(1.0)], MITERED, [Stop::Miter(-1.0), hi]];
    assert_foot(SQUARE, FILLET, &[0, 1, 2], &three, &[]);
}

#[test]
fn foot_fillets_miter_at_the_corners_whose_mirror_plane_holds_the_centre_of_the_ball() {
    // Moved along its diagonal, the post keeps the plane x = y through the ball's centre as the
    // mirror of the corners between `u_max` and `v_max` and between `u_min` and `v_min`; no plane
    // mirrors the other two, where the blends cross.
    let (c, s) = (Vec2::new(4.0, 4.0), POST);
    let at = |w: usize, k: usize| under(c, s, w)[k];
    let stops = [
        [Stop::Miter(-1.0), at(0, 1)],
        [at(1, 0), Stop::Miter(1.0)],
        [Stop::Miter(-1.0), at(2, 1)],
        [at(3, 0), Stop::Miter(1.0)],
    ];
    assert_foot((c, s), FILLET, &[0, 1, 2, 3], &stops, &[[0, 1], [2, 3]]);
    let ([lo, _], [_, hi]) = (free(c, s, 1), free(c, s, 2));
    let two = [[lo, Stop::Miter(1.0)], [Stop::Miter(-1.0), hi]];
    assert_foot((c, s), FILLET, &[1, 2], &two, &[]);
}

#[test]
fn foot_blends_of_a_post_off_the_centre_of_a_ball_cross_past_its_corners() {
    // Off the ball's centre no plane mirrors a corner's two blends: their surfaces differ, and
    // reach the post's edge at different heights. Each blend ends on the plane of the wall beside
    // it, and past the corner the lower of the two bounds the solid, up to the curve they cross
    // on.
    let (c, s) = (Vec2::new(5.0, 3.0), POST);
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    let two = [
        [free(c, s, 0)[0], under(c, s, 0)[1]],
        [under(c, s, 1)[0], free(c, s, 1)[1]],
    ];
    assert_foot((c, s), FILLET, &[0, 1], &two, &round[..1]);
    for size in [
        Size::Round(0.5),
        FILLET,
        Size::Round(12.0),
        Size::Bevel(3.0),
    ] {
        assert_foot((c, s), size, &[0, 1, 2, 3], &all, &round);
    }
}

#[test]
fn a_post_wall_through_the_pole_rounds_across_it() {
    // The west wall lies on x = 0, from y = -2 to 14, so the pole
    // splits its foot into two arcs of the same great circle.
    let (c, s) = (Vec2::new(8., 6.), Vec2::new(16., 16.));
    let stops = [0, 1, 2, 3].map(|w| under(c, s, w));
    assert_foot_with(
        (c, s),
        Size::Round(1.5),
        &[0, 1, 2, 3],
        &stops,
        &[[0, 1], [1, 2], [2, 3], [3, 0]],
        false,
    );
}

#[test]
fn foot_fillets_a_hair_off_the_centre_of_a_ball_build_on_both_sides_of_one_level() {
    // A post ε off the ball's centre brings two foot rounds of 5.92 to its edge 0.147·ε apart.
    // Within 1.5e-7 of each other they share one corner on the edge; farther apart the higher
    // round has an end of its own between the two. Either way the solid is the one worked by
    // hand, the corner of two rounds that cross.
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    for offset in [5e-7, 6.9e-7, 9e-7, 1.1e-6, 2e-6, 1e-5] {
        let (c, s) = (Vec2::new(offset, 0.0), POST);
        let all = [0, 1, 2, 3].map(|w| under(c, s, w));
        assert_foot((c, s), FILLET, &[0, 1, 2, 3], &all, &round);
    }
}

#[test]
fn chamfers_so_wide_that_their_feet_on_a_ball_pass_each_other_are_refused_by_name() {
    // Far off the ball's centre and 12 wide, the chamfers of two walls reach the ball on the
    // planes x = 34.3 and y = −27.3, which meet outside it: their contacts on the ball never
    // cross, and the corner has no far end.
    let (c, s, wide) = (Vec2::new(12.0, -3.0), POST, Size::Bevel(12.0));
    let reach = |w: usize| {
        let foot = Foot {
            a: wall_place(c, s, w).0,
            size: wide,
            stops: free(c, s, w),
        };
        foot.section(1.0)[1]
    };
    assert!(reach(0).hypot(reach(1)) > BALL);
    let pairs: Vec<(&str, &str)> = WALLS.iter().map(|w| (w.0, "ball.skin")).collect();
    let Err(Error::Unsupported(why)) = chamfer(&post_on_ball(c, s), &pairs, 12.0, "foot") else {
        panic!("chamfers whose feet pass each other");
    };
    assert!(
        why.starts_with("chamfers that cross past the corner at"),
        "{why}"
    );
    assert!(why.ends_with("pass without meeting"), "{why}");
}

#[test]
fn foot_fillets_of_a_post_longer_than_it_is_wide_cross_past_its_corners() {
    // In the middle of the ball, but no square: the long walls stand nearer the centre than the
    // short ones, and no plane through a corner mirrors one onto the other.
    let (c, s) = (Vec2::ZERO, Vec2::new(20.0, 34.0));
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    assert_foot((c, s), Size::Round(4.0), &[0, 1, 2, 3], &all, &round);
    assert_foot((c, s), Size::Bevel(2.5), &[0, 1, 2, 3], &all, &round);
}

#[test]
fn foot_blends_that_reach_over_the_pole_of_a_ball_take_it_and_its_seam_with_them() {
    // A post 8 by 30 at (5, 3): its wall `u_min` stands at x = 1, past the ball's centre from
    // its own side, and the ball's seam runs from that wall's foot 1 mm on to the pole. A round
    // of 0.5 stops short of the pole, at x = 0.49; one of 2 touches the ball at x = −0.95, and
    // the larger ones farther out, so the pole and that stretch of the seam lie under the blend.
    let (c, s) = (Vec2::new(5.0, 3.0), Vec2::new(8.0, 30.0));
    let reach = |r: f64| (1.0 - r) * BALL / (BALL + r);
    assert!(reach(0.5) > 0.0 && reach(2.0) < 0.0);
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    for size in [
        Size::Round(0.5),
        Size::Round(2.0),
        FILLET,
        Size::Round(12.0),
        Size::Bevel(2.0),
        Size::Bevel(5.92),
    ] {
        assert_foot((c, s), size, &[0, 1, 2, 3], &all, &round);
    }
    // The wall alone, ending on the walls beside it, and with one neighbour.
    assert_foot((c, s), FILLET, &[3], &[free(c, s, 3)], &[]);
    let two = [
        [free(c, s, 3)[0], under(c, s, 3)[1]],
        [under(c, s, 0)[0], free(c, s, 0)[1]],
    ];
    assert_foot((c, s), FILLET, &[3, 0], &two, &[[0, 1]]);
    // The same post turned a quarter turn, its short wall beside the pole.
    let (c, s) = (Vec2::new(16.0, 1.0), Vec2::new(30.0, 8.0));
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    assert_foot((c, s), FILLET, &[0, 1, 2, 3], &all, &round);
}

#[test]
fn a_round_on_a_dents_rim_takes_the_pole_of_its_ball_and_the_seam_to_it_when_it_passes_them() {
    // A cone 22.87 across its foot and 50 high, its point up, with a ball of radius 3.94 taken
    // out of its side; the ball's centre sits on the cone's seam, 1.75 outside it. The ball's
    // south pole lies in the dent, 0.048 from its rim, and the ball's seam runs from the pole to
    // the rim, to the vertex where the cone's seam meets the rim. A round of 0.57 on the rim
    // touches the ball about half a millimetre in from the rim: past the pole, so the pole and
    // that seam lie under the round, which crosses the cone's seam but not the ball's. The
    // round is the same whichever way the ball's parameters run: with its poles turned onto the
    // y axis, out of the dent, no seam or pole lies under the round, and its solid is the same
    // to the tolerance of the surfaces each is fitted to.
    let axis = Frame::new(Point3::ZERO, Vec3::Z, Vec3::X).unwrap();
    let cone = primitive::cone(&axis, 22.874136765706847, 0.0, 50.0, "cone").unwrap();
    let centre = Point3::new(14.170266928104247, 0.0, 22.86008664117978);
    let on_rim = Point3::new(13.517375091490502, -2.5530764593458257, 19.930303849721163);
    let radius = 0.5686534185979539;
    let rounded = |pole: Vec3| {
        let ball = sphere(
            &Frame::new(centre, pole, Vec3::X).unwrap(),
            3.940570309321953,
            "ball",
        )
        .unwrap();
        let dent = difference(&cone, &ball).unwrap();
        let (rim, off) = measure::edge_at(&dent, on_rim).unwrap();
        assert!(off <= tol::LINEAR);
        let b = fillet_edges(&dent, &[rim], radius, "round").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        b
    };
    let (seamed, plain) = (rounded(Vec3::Z), rounded(Vec3::Y));
    // The ball's face keeps no seam and no pole: each edge of it bounds the round.
    let ball_face = seamed
        .face_ids()
        .find(|&f| matches!(seamed.face(f).surface, Surface::Sphere(_)))
        .unwrap();
    for &lp in &seamed.face(ball_face).loops {
        for &c in &seamed.lp(lp).coedges {
            let e = seamed.coedge(c).edge;
            assert!(seamed.edge(e).curve.is_some(), "a pole is left");
            let faces: Vec<_> = seamed
                .edge_uses(e)
                .iter()
                .map(|&u| seamed.coedge_face(u))
                .collect();
            assert!(!faces.iter().all(|&f| f == ball_face), "a seam is left");
        }
    }
    assert_eq!(seamed.face_count(), plain.face_count());
    let area = measure::area(&plain);
    let (v, w) = (measure::volume(&seamed), measure::volume(&plain));
    assert!((v - w).abs() <= area * tol::LINEAR, "{v} against {w}");
    assert!((measure::area(&seamed) - area).abs() <= area * tol::LINEAR);
}

#[test]
fn a_foot_blend_that_reaches_over_a_seam_its_edge_does_not_meet_takes_that_stretch_of_it() {
    // The post 8 by 30 at (5, 16) stands 1 mm beside the ball's seam, which runs along its wall
    // `v_min` and meets none of its edges. A round of 2 at that wall's foot touches the ball at
    // y = −0.95, past the seam: its end on the plane of `u_min` crosses the seam at (1, 0), and
    // its end on the plane of `u_max`, or the round of `u_max` beside it, crosses it again. The
    // seam between lies under the blend, and the hole the blends leave in the ball's face runs
    // on along the seam's two sides in its parameters. The walls `u_min` and `v_min`, each 1 mm
    // past the centre, are mirror images in the plane x = y, and their blends miter there.
    let (c, s) = (Vec2::new(5.0, 16.0), Vec2::new(8.0, 30.0));
    let at = |w: usize, k: usize| under(c, s, w)[k];
    let all = [
        [Stop::Miter(-1.0), at(0, 1)],
        [at(1, 0), at(1, 1)],
        [at(2, 0), at(2, 1)],
        [at(3, 0), Stop::Miter(1.0)],
    ];
    let two = [[free(c, s, 0)[0], at(0, 1)], [at(1, 0), free(c, s, 1)[1]]];
    for size in [Size::Round(2.0), FILLET, Size::Bevel(2.0)] {
        assert_foot((c, s), size, &[0], &[free(c, s, 0)], &[]);
        assert_foot((c, s), size, &[0, 1], &two, &[[0, 1]]);
        assert_foot((c, s), size, &[0, 1, 2, 3], &all, &[[0, 1], [1, 2], [2, 3]]);
    }
}

#[test]
fn a_foot_round_whose_contact_passes_through_the_pole_of_its_ball_is_built() {
    // The post 8 by 30 at (−6, −2) has its wall `u_max` at x = −2, and a round of 2 there
    // touches the ball on the plane x = 0, a meridian through the pole: the contact meets the
    // seam's end at the pole, where a face may touch itself, and crosses nothing.
    let (c, s) = (Vec2::new(-6.0, -2.0), Vec2::new(8.0, 30.0));
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    assert_foot((c, s), Size::Round(2.0), &[0, 1, 2, 3], &all, &round);
}

#[test]
fn a_hole_rim_round_must_reach_the_upright_on_both_walls() {
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let foot = Profile::rect(Vec2::new(12., -2.), POST.x, POST.y);
    let post = extrude(&foot, &at_z(0.), TOP, "post").unwrap();
    let body = difference(&ball, &post).unwrap();
    let pairs = [("post.u_max", "ball.skin"), ("post.v_min", "ball.skin")];
    // At the upright the centre on the x wall would have to lie
    // at (26.25+r, -16.25, z), outside the offset sphere for every z.
    for r in [5.92, 6.5] {
        assert!((26.25_f64 + r).hypot(16.25) > BALL - r);
        assert!(
            matches!(fillet(&body,&pairs,r,"rim"),Err(Error::InvalidInput(m)) if m.contains("cannot reach"))
        );
    }
    let small = fillet(&body, &pairs, 1., "rim").unwrap();
    assert!(check::check(&small).is_empty());
}

#[test]
fn rim_rounds_whose_crease_leaves_no_room_between_its_ends_are_built_or_refused() {
    // A hole 28.5 square at (−6, −2) through the ball, its rim rounded at 5.92: at one corner a
    // line across the lower round's strip leaves the box between the crease's two ends at the
    // very point it enters it, within rounding, and there is no stretch of it to look along.
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let foot = Profile::rect(Vec2::new(-6.0, -2.0), POST.x, POST.y);
    let post = extrude(&foot, &at_z(0.0), TOP, "post").unwrap();
    let body = difference(&ball, &post).unwrap();
    let pairs: Vec<(&str, &str)> = WALLS.iter().map(|w| (w.0, "ball.skin")).collect();
    match fillet(&body, &pairs, 5.92, "rim") {
        Ok(b) => assert!(check::check(&b).is_empty()),
        Err(Error::Unsupported(why)) => {
            assert!(
                why.starts_with("fillets that cross past the corner at"),
                "{why}"
            )
        }
        Err(other) => panic!("{other:?}"),
    }
}

#[test]
fn a_foot_blend_over_the_pole_from_the_side_the_seam_leaves_it_takes_that_end_of_the_seam() {
    // The post 8 by 30 at (−5, 3) has its wall `u_max` at x = −1, facing the pole 1 mm away,
    // and the ball's seam runs on from the pole away from the post. A blend of 2 at that wall's
    // foot reaches over the pole, which is a point of the ball like any other and bounds
    // nothing: the blend fits. Its contact crosses the seam where no edge of the post meets it,
    // and the seam from there to the pole lies under the blend. Alone it is built, on a round
    // of 2 and of 5.92 and a chamfer, and with its neighbours'.
    let (c, s) = (Vec2::new(-5.0, 3.0), Vec2::new(8.0, 30.0));
    assert!(wall_place(c, s, 1).0 == -1.0);
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    for size in [Size::Round(2.0), FILLET, Size::Bevel(2.0)] {
        assert_foot((c, s), size, &[1], &[free(c, s, 1)], &[]);
        assert_foot((c, s), size, &[0, 1, 2, 3], &all, &round);
    }
}

/// The volume and area of the ball with a hole of the post's outline cut down to its middle
/// plane: the ball less what of the post lies in it, with the hole's walls and floor.
fn hole_in_ball_measures(centre: Vec2, size: Vec2) -> (f64, f64) {
    let (lo, hi) = (centre - size * 0.5, centre + size * 0.5);
    let over = |f: &dyn Fn(f64) -> f64| {
        gauss(lo.x, hi.x, |x| {
            gauss(lo.y, hi.y, |y| f(BALL * BALL - x * x - y * y))
        })
    };
    let under = |a: f64, lo: f64, hi: f64| {
        let c = (BALL * BALL - a * a).sqrt();
        let to = |y: f64| 0.5 * (y * (c * c - y * y).sqrt() + c * c * (y / c).asin());
        to(hi) - to(lo)
    };
    let walls = under(hi.x, lo.y, hi.y)
        + under(lo.x, lo.y, hi.y)
        + under(hi.y, lo.x, hi.x)
        + under(lo.y, lo.x, hi.x);
    (
        4.0 / 3.0 * PI * BALL.powi(3) - over(&|zz: f64| zz.sqrt()),
        4.0 * PI * BALL * BALL - over(&|zz: f64| BALL / zz.sqrt()) + size.x * size.y + walls,
    )
}

/// The hole of the post's outline at `c` cut into the ball, its rim rounded at `r` all round,
/// against the hand-worked volume and area: the rounds take off a spandrel along each wall and,
/// at each corner, what lies above the higher of the two. Returns the hole, its rim's pairs and
/// the rounded volume.
fn assert_rims(c: Vec2, s: Vec2, r: f64) -> (Brep, Vec<(&'static str, &'static str)>, f64) {
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let post = extrude(&Profile::rect(c, s.x, s.y), &at_z(0.0), TOP, "post").unwrap();
    let body = difference(&ball, &post).unwrap();
    let foot = |w: usize| Foot {
        a: wall_place(c, s, w).0,
        size: Size::Rim(r),
        stops: under(c, s, w),
    };
    let (mut volume, mut area) = hole_in_ball_measures(c, s);
    for w in 0..4 {
        volume -= foot(w).volume();
        area += foot(w).area();
        let (i, j) = (foot(w), foot((w + 1) % 4));
        // Of two rims' rounds the one nearer the ball's centre stands the higher at the
        // corner, and takes the part the farther wall's blend takes at a post's foot.
        let (far, near) = if i.a < j.a { (&i, &j) } else { (&j, &i) };
        let corner = Crossing { far, near };
        volume -= corner.rim_volume();
        area += corner.rim_area();
    }
    let pairs: Vec<(&str, &str)> = WALLS.iter().map(|w| (w.0, "ball.skin")).collect();
    let b = fillet(&body, &pairs, r, "foot").unwrap();
    assert_solid(&b, volume, area);
    assert_eq!(kinds(&b, "torus"), 4);
    (body, pairs, volume)
}

#[test]
fn rim_rounds_of_a_hole_whose_contact_passes_through_the_pole_of_its_ball_are_built() {
    // A hole 8 by 30 at (−6, −2) cut into the ball, its rim rounded at 2: the round of the
    // wall `u_max`, at x = −2, touches the ball on the plane x = 0, a meridian through the
    // pole. Its contact turns half a turn of longitude at the pole at once, and must turn the
    // way that leaves the ball's face on its left, or the outline of the hole in that face
    // goes once round the pole and does not close.
    let (c, s, r) = (Vec2::new(-6.0, -2.0), Vec2::new(8.0, 30.0), 2.0);
    let rim = Foot {
        a: wall_place(c, s, 1).0,
        size: Size::Rim(r),
        stops: under(c, s, 1),
    };
    assert!((rim.section(rim.last())[1]).abs() <= 1e-12);
    let (body, pairs, volume) = assert_rims(c, s, r);
    // Three of the rounds, and two, are built as well, taking off less.
    for n in [3, 2] {
        let some = fillet(&body, &pairs[..n], r, "foot").unwrap();
        assert!(check::check(&some).is_empty());
        assert!(measure::volume(&some) > volume && measure::volume(&some) < measure::volume(&body));
    }
}

#[test]
fn rim_rounds_of_a_hole_whose_contact_crosses_the_seam_of_its_ball_take_its_end_to_the_pole() {
    // A hole 8 by 30 at (−5, 3), its wall `u_max` at x = −1: the round of 2 there reaches over
    // the pole and crosses the seam beyond it, and the seam from there to the pole goes with it.
    assert_rims(Vec2::new(-5.0, 3.0), Vec2::new(8.0, 30.0), 2.0);
}

#[test]
fn wall_and_round_post_feet_miter_inside_the_groove() {
    let slab = |y, z, depth, h, name| {
        let frame = Frame::new(Vec3::new(-10., y, z), Vec3::Z, Vec3::X).unwrap();
        primitive::block(&frame, Vec3::new(20., depth, h), name).unwrap()
    };
    let plate = slab(-10., -3., 16., 3., "plate");
    let wall = slab(0., -1., 3., 11., "wall");
    let frame = Frame::new(Vec3::new(0., -1., -1.), Vec3::Z, Vec3::X).unwrap();
    let post = primitive::cylinder(&frame, 2., 11., "post").unwrap();
    let body = union(&union(&plate, &wall).unwrap(), &post).unwrap();
    let edges =
        [Vec3::X * 5., -Vec3::X * 5., -Vec3::Y * 3.].map(|p| measure::edge_at(&body, p).unwrap().0);
    let r = 0.8;
    let out = fillet_edges(&body, &edges, r, "foot").unwrap();
    assert!(check::check(&out).is_empty());
    // Horizontal section: wall widened by d and the segment of the
    // enlarged disc below y=-d. The quarter circle gives d at height z.
    let area = |d: f64| {
        let radius = 2. + d;
        let h = 1. - d;
        20. * (3. + d)
            + radius * radius * (-h / radius).acos()
            + h * (radius * radius - h * h).sqrt()
    };
    let volume = 20. * 16. * 3.
        + (10. - r) * area(0.)
        + gauss(0., FRAC_PI_2, |t| r * t.sin() * area(r * (1. - t.sin())));
    assert!((measure::volume(&out) - volume).abs() < 1e-9 * volume);
}

#[test]
fn fillets_at_the_foot_of_a_leaning_wall_and_an_upright_one_cross_past_their_corner() {
    // A post on a plate, 20 square at its foot, whose wall `lean` leans in by 0.1 for each 1 up
    // while its other walls stand upright, with the feet of `lean` and of the upright wall
    // `start` beside it rounded at 3. The upright wall's round is a quarter circle; the leaning
    // wall's ball touches the plate `t` from the foot, where t = r·(1 − sin β)/cos β for the lean
    // β, and the wall r·(1 − sin β) up. No plane mirrors one round onto the other.
    let (r, slope, side, height) = (3.0, 0.1f64, 20.0, 30.0);
    let plate = extrude(
        &Profile::rect(Vec2::ZERO, 60.0, 60.0),
        &at_z(0.0),
        10.0,
        "plate",
    )
    .unwrap();
    let outline = [
        Vec2::new(-10.0, 10.0),
        Vec2::new(10.0, 10.0),
        Vec2::new(10.0 - slope * height, 10.0 + height),
        Vec2::new(-10.0, 10.0 + height),
    ];
    let upright = Frame::new(Vec3::new(0.0, 10.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let post = extrude(
        &Profile::polygon(&outline, &["foot", "lean", "top", "left"]),
        &upright,
        side,
        "post",
    )
    .unwrap();
    let body = union(&plate, &post).unwrap();
    let pairs = [("post.lean", "plate.end"), ("post.start", "plate.end")];
    let b = fillet(&body, &pairs, r, "f").unwrap();

    let lean = slope.atan();
    let slant = (1.0 + slope * slope).sqrt();
    let t = r * (1.0 - lean.sin()) / lean.cos();
    let top = FRAC_PI_2 - lean;
    // The leaning round's section: the kite of the two tangents less the ball's sector. It runs
    // the whole wall, ending square on the upright wall `end`.
    let kite = r * t - 0.5 * r * r * top;
    // The upright round's section, a square less a quarter disc, and its first moment in z: it
    // ends on the leaning wall's plane, which takes z·tan β off its length at the height z.
    let quarter = r * r * (1.0 - PI / 4.0);
    let moment = r.powi(3) * (5.0 / 6.0 - PI / 4.0);
    // Past the corner the two rounds cross. The leaning round's section is run by the angle φ its
    // ball has turned from the plate's contact: r·(1 − cos φ) high and as wide as from the wall's
    // plane to the arc. The upright round stands that high r·(1 − sin φ) from its wall.
    let width = |phi: f64| t - r * phi.sin() + r * (1.0 - phi.cos()) * slope;
    let reach = |phi: f64| r * (1.0 - phi.sin());
    // The corner's volume by slices square to the upright wall: the leaning section below the
    // height the upright round stands at there.
    let below = |turned: f64| gauss(0.0, turned.min(top), |phi| width(phi) * r * phi.sin());
    let across = |a: f64, b: f64| gauss(a, b, |psi| below(psi) * r * psi.cos());
    let by_walls = across(0.0, top) + across(top, FRAC_PI_2);
    // And by level slices: at each height the leaning section's width by the upright's reach.
    let by_levels = gauss(0.0, top, |phi| width(phi) * reach(phi) * r * phi.sin());
    assert!((by_walls - by_levels).abs() <= 1e-12 * by_walls);
    let post_volume = 0.5 * (side + side - slope * height) * height * side;
    let volume = 36000.0 + post_volume + kite * side + quarter * side - slope * moment + by_walls;

    let plain = 2.0 * 3600.0 + 4.0 * 600.0 - side * side
        + (side - slope * height) * side
        + side * height
        + (side + side - slope * height) * height
        + side * height * slant;
    // Each round's face and flat end, less the strips of the plate and the wall it covers.
    let leaning = top * r * side - 2.0 * t * side + kite;
    let standing = r * (side * FRAC_PI_2 - slope * r * (FRAC_PI_2 - 1.0))
        - r * side
        - (side * r - 0.5 * slope * r * r)
        + quarter;
    // The corner: each round's patch up to the crease, less the plate beneath, and the step of
    // the upright round's end left on the leaning wall's plane above the leaning round.
    let step = gauss(top, FRAC_PI_2, |psi| {
        r * (top.cos() - psi.cos()) * r * psi.cos()
    }) * slant;
    let corner = gauss(0.0, top, |phi| width(phi) * r) + gauss(0.0, top, |phi| reach(phi) * r)
        - r * t
        + step;
    assert_solid(&b, volume, plain + leaning + standing + corner);
    assert_eq!(kinds(&b, "cylinder"), 2);
    assert_eq!(names(&b, "f.round_0"), 1);
    assert_eq!(names(&b, "f.round_1"), 1);
}

#[test]
fn foot_rounds_whose_contact_lies_along_the_seam_of_their_ball_take_that_stretch_of_it() {
    // The post 30 by 8 at (16, 6) has its wall `v_min` at y = 2, and a round of 2 there touches
    // the ball on the plane y = 0: past the wall `u_min`, at x = 1, its contact lies along the
    // ball's seam, and with the round of `u_min` beside it runs on through the pole. Where the
    // two coincide the contact is the seam's edge, and the seam from there to the pole goes.
    let (c, s, r) = (Vec2::new(16.0, 6.0), Vec2::new(30.0, 8.0), Size::Round(2.0));
    let reach = Foot {
        a: wall_place(c, s, 0).0,
        size: r,
        stops: free(c, s, 0),
    };
    assert!(reach.section(reach.last())[1].abs() <= 1e-12);
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    assert_foot((c, s), r, &[0], &[free(c, s, 0)], &[]);
    assert_foot((c, s), r, &[0, 1, 2, 3], &all, &round);
    // Mirrored, the wall `v_max` at y = −2.
    let c = Vec2::new(16.0, -6.0);
    let all = [0, 1, 2, 3].map(|w| under(c, s, w));
    assert_foot((c, s), r, &[2], &[free(c, s, 2)], &[]);
    assert_foot((c, s), r, &[0, 1, 2, 3], &all, &round);
}

#[test]
fn rim_rounds_of_a_hole_whose_contact_lies_along_the_seam_of_its_ball_are_built() {
    assert_rims(Vec2::new(16.0, 6.0), Vec2::new(30.0, 8.0), 2.0);
    assert_rims(Vec2::new(16.0, -6.0), Vec2::new(30.0, 8.0), 2.0);
}

#[test]
fn a_rim_round_whose_strip_runs_off_its_wall_below_the_floor_of_its_hole_is_refused_by_name() {
    // A hole 28.5 square at (−12, −6) cut down to the ball's middle plane, its rim rounded at
    // 5.92: the round of the wall `v_min`, at y = −20.25, touches that wall 23.7 from the line
    // through the ball's centre square to it, so at the wall's end x = −26.25 its contact would lie
    // 11 below the hole's floor, off the wall. No ball rolls there; the round is refused, alone
    // and where it crosses the round of `u_max` past their corner, rather than cut on into the
    // solid under the floor.
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let post = extrude(
        &Profile::rect(Vec2::new(-12.0, -6.0), POST.x, POST.y),
        &at_z(0.0),
        TOP,
        "post",
    )
    .unwrap();
    let body = difference(&ball, &post).unwrap();
    let rim = Foot {
        a: wall_place(Vec2::new(-12.0, -6.0), POST, 0).0,
        size: Size::Rim(5.92),
        stops: [Stop::Wall(0.0); 2],
    };
    assert!(rim.section(0.0)[0] < 26.25);
    for walls in [&[0][..], &[0, 1]] {
        let pairs: Vec<(&str, &str)> = walls.iter().map(|&w| (WALLS[w].0, "ball.skin")).collect();
        // Its contact on the wall, 23.7 from the line through the ball's centre square to it,
        // never reaches the end wall's plane 26.25 out either: said either way, it is true. That
        // the section runs on under the face it ends on puts the input past its limit.
        match fillet(&body, &pairs, 5.92, "rim") {
            Err(Error::InvalidInput(why)) => assert!(
                why.ends_with(
                    "a blend on a circle whose section runs on round it under the face it ends on"
                ),
                "{why}"
            ),
            Err(Error::Unsupported(why)) => assert!(
                why.ends_with(
                    "a blend whose strip runs off the face it rolls on, past the edges beyond its \
                     end"
                ),
                "{why}"
            ),
            other => panic!("a rim round off its wall, walls {walls:?}: {other:?}"),
        }
    }
}

#[test]
fn blends_crossing_past_a_corner_beside_an_end_over_an_overhang_are_cut_as_tools() {
    // The post 28.5 square at (16, 16) overhangs the ball at its far corner: the foot of its wall
    // `u_max` runs down to the ball's middle plane at y = 28.0, where a chamfer of 5.92, or a
    // round of 12, runs on past that short edge and over the corner onto `v_max`. No blend face
    // can be sewn there, so the pieces are cut as tools, and so is the corner they cross past at
    // (30.25, 1.75): what the two, run on past each other's wall, share. The solid gains the
    // hand-worked strip of `v_min`, the strip of `u_max` as cut alone, and the hand-worked corner.
    // The round's crease ends where both rounds are tangent to the ball, and is fitted to end
    // exactly on the vertex where their contacts meet (#155).
    let (c, s) = (Vec2::new(16.0, 16.0), POST);
    let body = post_on_ball(c, s);
    let pairs = |w: &[usize]| -> Vec<(&str, &str)> {
        w.iter().map(|&w| (WALLS[w].0, "ball.skin")).collect()
    };
    for size in [Size::Bevel(5.92), Size::Round(12.0)] {
        let blend = |w: &[usize]| match size {
            Size::Bevel(d) => chamfer(&body, &pairs(w), d, "foot"),
            Size::Round(r) | Size::Rim(r) => fillet(&body, &pairs(w), r, "foot"),
        };
        let alone = blend(&[1]).unwrap();
        assert!(check::check(&alone).is_empty());
        let both = blend(&[0, 1]).unwrap();
        assert!(check::check(&both).is_empty(), "{:?}", check::check(&both));
        let m = mesh::tessellate(&both, &COARSE).unwrap();
        for sl in both.solid_ids() {
            assert!(mesh::report(&both, &m, sl).watertight());
        }
        let foot = |w: usize, stops| Foot {
            a: wall_place(c, s, w).0,
            size,
            stops,
        };
        let near = foot(0, [free(c, s, 0)[0], under(c, s, 0)[1]]);
        let far = foot(1, [under(c, s, 1)[0], free(c, s, 1)[1]]);
        let corner = Crossing {
            far: &far,
            near: &near,
        }
        .volume_by_columns();
        let v0 = measure::volume(&body);
        let volume = v0 + near.volume() + (measure::volume(&alone) - v0) + corner;
        let v = measure::volume(&both);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "volume {v} vs {volume}"
        );
    }
}

/// The hole of the post's outline at `c` cut into the ball, the rims of `walls` rounded at `r`,
/// each pair of them beside each other crossing past their corner, against the hand-worked volume
/// and area.
fn assert_some_rims(c: Vec2, s: Vec2, r: f64, walls: &[usize]) {
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let post = extrude(&Profile::rect(c, s.x, s.y), &at_z(0.0), TOP, "post").unwrap();
    let body = difference(&ball, &post).unwrap();
    let crossed = |w: usize, k: usize| {
        let other = if k == 0 { (w + 3) % 4 } else { (w + 1) % 4 };
        walls.contains(&other)
    };
    let foot = |w: usize| Foot {
        a: wall_place(c, s, w).0,
        size: Size::Rim(r),
        stops: [0, 1].map(|k| {
            if crossed(w, k) {
                under(c, s, w)[k]
            } else {
                free(c, s, w)[k]
            }
        }),
    };
    let (mut volume, mut area) = hole_in_ball_measures(c, s);
    let mut corners = false;
    for &w in walls {
        volume -= foot(w).volume();
        area += foot(w).area();
        if crossed(w, 1) {
            let (i, j) = (foot(w), foot((w + 1) % 4));
            let (far, near) = if i.a < j.a { (&i, &j) } else { (&j, &i) };
            volume -= Crossing { far, near }.rim_volume();
            corners = true;
        }
    }
    let pairs: Vec<(&str, &str)> = walls.iter().map(|&w| (WALLS[w].0, "ball.skin")).collect();
    let b = fillet(&body, &pairs, r, "rim").unwrap();
    if !corners {
        assert_solid(&b, volume, area);
        return;
    }
    // Where the higher round stays the higher across the whole of the other's strip, the corner's
    // patches and steps are not the ones [`Crossing::rim_area`] works by hand. The area is
    // checked against meshes instead: a mesh's shortfall shrinks with its deflection, in
    // proportion where the deflection and not the turn sets the steps, as an angle of half a
    // radian leaves it to on these rounds, so two of them extrapolate to the exact area well
    // within 1e-5.
    let meshed = |linear: f64| -> f64 {
        let m = mesh::tessellate(&b, &MeshOptions::new(linear, 0.5)).unwrap();
        m.triangles
            .iter()
            .map(|t| {
                let [p, q, w] = t.map(|k| m.positions[k as usize]);
                0.5 * (q - p).cross(w - p).norm()
            })
            .sum()
    };
    let (coarse, fine) = (meshed(0.01), meshed(0.002));
    let area = fine + (fine - coarse) / 4.0;
    assert_solid(&b, volume, measure::area(&b));
    let exact = measure::area(&b);
    assert!(
        (exact - area).abs() <= 1e-5 * area,
        "area {exact} vs meshed {area}"
    );
    assert!(
        (exact - area).abs() <= 1e-5 * area,
        "area {exact} vs meshed {area}"
    );
}

#[test]
fn large_rim_rounds_whose_section_nears_its_axis_run_past_their_ends_only_as_far_as_they_need() {
    // A hole 30 by 8 at (0, ±6), its rim rounded at 12: the round of the wall `u_max`, at x = 15,
    // rolls a ball whose centre is 11.2 from the line through the ball's centre square to the
    // wall, so its section comes within 11.2 of the axis of its circle. Run on past each end by
    // its reach over that, it would go most of the way round; it need only turn until each point
    // of its section is past the end's plane.
    for cy in [-6.0, 6.0] {
        let (c, s) = (Vec2::new(0.0, cy), Vec2::new(30.0, 8.0));
        assert_some_rims(c, s, 12.0, &[1]);
    }
    assert_some_rims(Vec2::new(0.0, 6.0), Vec2::new(30.0, 8.0), 12.0, &[0, 1]);
    assert_some_rims(Vec2::new(-6.0, 0.0), Vec2::new(8.0, 30.0), 12.0, &[0, 1]);
    // Past the corner a strip runs on as far as its section can go past the other's wall, so its
    // contact reaches the other's where the two meet, 3 above the hole's floor, though the
    // section nearest its axis cannot get as far past the wall as its reach.
    assert_some_rims(Vec2::new(-5.0, 0.0), Vec2::new(8.0, 30.0), 12.0, &[0, 1]);
}

#[test]
fn a_large_rim_round_whose_section_never_reaches_its_end_walls_is_refused_by_name() {
    // A hole 8 by 30 at (12, 0), its rim rounded at 12: the round of the wall `u_max`, at x = 16,
    // touches that wall on a circle of radius 8.4, inside the hole's walls at y = ±15. Nearer the
    // axis than 15 its section never reaches their planes: the round would run on round its
    // circle down the wall to the floor.
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let post = extrude(
        &Profile::rect(Vec2::new(12.0, 0.0), 8.0, 30.0),
        &at_z(0.0),
        TOP,
        "post",
    )
    .unwrap();
    let body = difference(&ball, &post).unwrap();
    let Err(Error::InvalidInput(why)) = fillet(&body, &[("post.u_max", "ball.skin")], 12.0, "rim")
    else {
        panic!("a rim round under its end walls");
    };
    assert_eq!(
        why,
        "a blend on a circle whose section runs on round it under the face it ends on"
    );
}
#[test]
fn rim_rounds_whose_crease_bows_out_beside_a_second_one_follow_their_own() {
    // Where two rounds of a hole's rim cross past a corner, a line across one's strip can meet
    // the other's surface three times near the crease's end: the crease bows out of the box its
    // two ends span, and a second curve runs through the far end. Each point of the crease is
    // the crossing nearest the one before, so the fit follows the crease alone. Volumes are
    // hand-worked, areas hand-worked or meshed.
    // The hole's middle, its size, the radius and the walls rounded.
    type Case = (f64, f64, f64, f64, f64, &'static [usize]);
    let cases: [Case; 17] = [
        (-12.0, -6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (-12.0, 6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (-2.0, 16.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (-5.0, -2.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (-6.0, 6.0, 28.5, 28.5, 12.0, &[0, 1]),
        (0.0, 16.0, 30.0, 8.0, 5.92, &[0, 1, 2, 3]),
        (12.0, -6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (12.0, -6.0, 28.5, 28.5, 2.0, &[0, 1]),
        (12.0, 6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (16.0, -2.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (16.0, -2.0, 28.5, 28.5, 2.0, &[0, 1]),
        (16.0, 0.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (16.0, 0.0, 8.0, 30.0, 5.92, &[0, 1]),
        (16.0, 16.0, 30.0, 8.0, 2.0, &[0, 1]),
        (3.0, 3.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (5.0, -2.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (5.0, -2.0, 28.5, 28.5, 5.92, &[0, 1]),
    ];
    for (x, y, w, h, r, walls) in cases {
        assert_some_rims(Vec2::new(x, y), Vec2::new(w, h), r, walls);
    }
}
#[test]
fn rim_rounds_whose_crease_leaves_its_end_along_the_strip_are_fitted_through_their_points() {
    // A crease between two rim rounds that leaves its end nearly along the lines across the
    // strip, by which its points are taken, moves far for little change of their place: the fit
    // by those places does not settle there. The points, refined onto both rounds, are fitted
    // instead. Volumes hand-worked, areas hand-worked or meshed.
    // The hole's middle, its size, the radius and the walls rounded.
    type Case = (f64, f64, f64, f64, f64, &'static [usize]);
    let cases: [Case; 25] = [
        (-12.0, -6.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (-12.0, 16.0, 30.0, 8.0, 2.0, &[0, 1, 2, 3]),
        (-12.0, 16.0, 8.0, 30.0, 2.0, &[0, 1, 2, 3]),
        (-12.0, 6.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (-2.0, -6.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (-2.0, 16.0, 28.5, 28.5, 5.92, &[0, 1]),
        (-2.0, 16.0, 30.0, 8.0, 5.92, &[0, 1, 2, 3]),
        (-2.0, 6.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (-5.0, 3.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (-6.0, -2.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (-6.0, 3.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (12.0, -6.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (12.0, -6.0, 8.0, 30.0, 5.92, &[0, 1]),
        (12.0, 16.0, 30.0, 8.0, 2.0, &[0, 1, 2, 3]),
        (12.0, 16.0, 8.0, 30.0, 2.0, &[0, 1, 2, 3]),
        (12.0, 6.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (16.0, -2.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (16.0, -2.0, 8.0, 30.0, 5.92, &[0, 1]),
        (16.0, 16.0, 8.0, 30.0, 2.0, &[0, 1]),
        (16.0, 3.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (3.0, -6.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (3.0, -6.0, 28.5, 28.5, 5.92, &[0, 1]),
        (3.0, 16.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (3.0, 6.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
        (5.0, 3.0, 28.5, 28.5, 5.92, &[0, 1, 2, 3]),
    ];
    for (x, y, w, h, r, walls) in cases {
        assert_some_rims(Vec2::new(x, y), Vec2::new(w, h), r, walls);
    }
}

#[test]
fn rim_rounds_whose_contacts_pass_without_meeting_are_refused_so_however_far_one_runs_on() {
    // Both balls can reach the upright, unlike the 5.92 case above.
    // Their contacts run past one another: the two contact planes meet
    // outside the ball, so crossing the two pieces cannot close the corner.
    let (c, r) = (Vec2::new(12.0, -2.0), 5.3);
    assert!((26.25_f64 + r).hypot(16.25) < BALL - r);
    assert!(26.25_f64.hypot(16.25 + r) < BALL - r);
    let plane = |w: usize| (wall_place(c, POST, w).0 + r) * BALL / (BALL - r);
    assert!(plane(0).hypot(plane(1)) > BALL);
    let ball = sphere(&at_z(0.0), BALL, "ball").unwrap();
    let post = extrude(&Profile::rect(c, POST.x, POST.y), &at_z(0.0), TOP, "post").unwrap();
    let body = difference(&ball, &post).unwrap();
    let pairs = [(WALLS[0].0, "ball.skin"), (WALLS[1].0, "ball.skin")];
    let Err(Error::Unsupported(why)) = fillet(&body, &pairs, r, "rim") else {
        panic!("rims whose contacts pass");
    };
    assert!(why.ends_with("pass without meeting"), "{why}");
}
#[test]
fn rim_rounds_whose_crease_sampling_follows_another_curve_trace_the_crease_from_its_start() {
    // Where two rim rounds cross past a corner, a second curve of their two surfaces leaves the
    // crease's near end and runs down past the hole's floor, while the crease bends out to its far
    // end, where the two rounds turn tangent and lines across the strip lose it. The crease is
    // traced along the two rounds from its near end, and fitted through the branch that reaches
    // the far one, ending there exactly. Volumes hand-worked, areas meshed.
    // The hole's middle, its size, the radius and the walls rounded.
    type Case = (f64, f64, f64, f64, f64, &'static [usize]);
    let cases: [Case; 8] = [
        (16.0, -6.0, 28.5, 28.5, 2.0, &[0, 1]),
        (16.0, -6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (-6.0, 16.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (-5.0, 16.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (5.0, 16.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (16.0, 6.0, 28.5, 28.5, 2.0, &[0, 1, 2, 3]),
        (16.0, 3.0, 8.0, 30.0, 5.92, &[0, 1, 2, 3]),
        (3.0, 16.0, 30.0, 8.0, 5.92, &[0, 1, 2, 3]),
    ];
    for (x, y, w, h, r, walls) in cases {
        assert_some_rims(Vec2::new(x, y), Vec2::new(w, h), r, walls);
    }
}
#[test]
fn rounds_whose_contact_meets_their_pieces_at_the_pole_are_sewn_onto_it() {
    // The post 8 by 30 at (16, 0): the ball's seam parts the foot of its wall `u_min`, at x = 12,
    // and a round of 12 there touches the ball on the plane x = 0, through the pole, where the
    // section between its two pieces meets it. That vertex is the ball's pole: the seam from the
    // foot to it goes under the round, and the pole keeps only the longitudes on the ball's side
    // of the contact. The ball swings round the corner with `v_min`.
    let (c, s) = (Vec2::new(16.0, 0.0), Vec2::new(8.0, 30.0));
    assert!(wall_place(c, s, 3).0 + 12.0 == 0.0);
    let two = [
        [under(c, s, 0)[0], free(c, s, 0)[1]],
        [free(c, s, 3)[0], under(c, s, 3)[1]],
    ];
    let b = assert_foot((c, s), Size::Round(12.0), &[0, 3], &two, &[[0, 1]]);
    // The top pole keeps the half turn of longitudes on the side x < 0, away from the post.
    let ball = b
        .face_ids()
        .find(|&f| b.face(f).surface.kind() == "sphere")
        .unwrap();
    let poles: Vec<_> = b
        .face(ball)
        .loops
        .iter()
        .flat_map(|&lp| b.lp(lp).coedges.clone())
        .filter(|&co| {
            let e = b.edge(b.coedge(co).edge);
            e.curve.is_none() && b.vertex(e.start).point.z > 0.0
        })
        .collect();
    assert_eq!(poles.len(), 1);
    let pole = b.edge(b.coedge(poles[0]).edge);
    assert!(
        (pole.range.1 - pole.range.0 - PI).abs() <= 1e-9,
        "{:?}",
        pole.range
    );
    let middle = b.coedge_uvs(poles[0], &[0.5 * (pole.range.0 + pole.range.1)])[0];
    let toward = b.face(ball).surface.eval(middle.x, middle.y - 0.01);
    assert!(toward.x < 0.0, "{toward:?}");
    // A chamfer at that wall's foot whose contact on the ball runs through the pole, `d` along
    // the ball's chord from the edge at elevation `asin(a/R)` up to elevation nought.
    let a = wall_place(c, s, 3).0;
    let d = 2.0 * BALL * ((a / BALL).asin().abs() / 2.0).sin();
    assert_foot((c, s), Size::Bevel(d), &[3], &[free(c, s, 3)], &[]);
}

#[test]
fn a_foot_round_whose_contact_never_reaches_the_wall_it_ends_on_is_refused_by_name() {
    // The post 28.5 square at (12, 16): a round of 5.92 or 12 at the foot of its wall `u_max`, at
    // x = 26.25, touches the ball on the plane x = 28.1 or 29.6, where the ball is 30.1 or 28.7
    // across, short of the wall `v_max` at y = 30.25 it would end on. No ball rolls to that end;
    // the round is refused, alone, rather than cut where its section never reaches.
    let (c, s) = (Vec2::new(12.0, 16.0), POST);
    let body = post_on_ball(c, s);
    for r in [5.92, 12.0] {
        let plane = (wall_place(c, s, 1).0 + r) * BALL / (BALL + r);
        assert!((BALL * BALL - plane * plane).sqrt() < 30.25);
        let Err(Error::InvalidInput(why)) =
            fillet(&body, &[("post.u_max", "ball.skin")], r, "foot")
        else {
            panic!("a round that never reaches its end, at {r}");
        };
        assert_eq!(
            why,
            "a blend on a circle whose section runs on round it under the face it ends on"
        );
    }
}
#[test]
fn rounds_all_round_posts_whose_round_meets_the_pole_between_its_pieces_are_sewn_onto_it() {
    // The posts 8 by 30 at (16, y) rounded at 12 all round: each wall `u_min`'s round touches
    // the ball through its pole, where the section between its two pieces meets it, and is sewn
    // onto the pole there. The ball swings round every corner. Given in either order, the two
    // walls of one corner give the same solid.
    let round = [[0, 1], [1, 2], [2, 3], [3, 0]];
    for y in [-6.0, -2.0, 0.0, 3.0, 6.0] {
        let (c, s) = (Vec2::new(16.0, y), Vec2::new(8.0, 30.0));
        let all = [0, 1, 2, 3].map(|w| under(c, s, w));
        assert_foot((c, s), Size::Round(12.0), &[0, 1, 2, 3], &all, &round);
    }
    let (c, s) = (Vec2::new(16.0, 0.0), Vec2::new(8.0, 30.0));
    let two = [
        [free(c, s, 3)[0], under(c, s, 3)[1]],
        [under(c, s, 0)[0], free(c, s, 0)[1]],
    ];
    assert_foot((c, s), Size::Round(12.0), &[3, 0], &two, &[[0, 1]]);
}

#[test]
fn rounds_all_round_a_post_that_overhangs_its_ball_are_cut_beside_its_overhangs() {
    // The post 28.5 square at (16, 16) rounded at 12 all round: `v_min` and `u_min` miter on the
    // plane x = y; each crosses past its corner with the wall beside it, whose far end runs on
    // past the short edge where the post overhangs the ball. The solid gains those two strips as
    // cut alone, the hand-worked strips of `v_min` and `u_min`, and the two hand-worked corners.
    let (c, s, r) = (Vec2::new(16.0, 16.0), POST, 12.0);
    let body = post_on_ball(c, s);
    let pairs = |w: &[usize]| -> Vec<(&str, &str)> {
        w.iter().map(|&w| (WALLS[w].0, "ball.skin")).collect()
    };
    let v0 = measure::volume(&body);
    let alone = |w: usize| measure::volume(&fillet(&body, &pairs(&[w]), r, "foot").unwrap()) - v0;
    let all = fillet(&body, &pairs(&[0, 1, 2, 3]), r, "foot").unwrap();
    assert!(check::check(&all).is_empty());
    let m = mesh::tessellate(&all, &COARSE).unwrap();
    for sl in all.solid_ids() {
        assert!(mesh::report(&all, &m, sl).watertight());
    }
    let foot = |w: usize, stops| Foot {
        a: wall_place(c, s, w).0,
        size: Size::Round(r),
        stops,
    };
    let v_min = foot(0, [Stop::Miter(-1.0), under(c, s, 0)[1]]);
    let u_min = foot(3, [under(c, s, 3)[0], Stop::Miter(1.0)]);
    let u_max = foot(1, [under(c, s, 1)[0], free(c, s, 1)[1]]);
    let v_max = foot(2, [free(c, s, 2)[0], under(c, s, 2)[1]]);
    let corner = |f: &Foot, g: &Foot| {
        let (far, near) = if f.a > g.a { (f, g) } else { (g, f) };
        Crossing { far, near }.volume_by_columns()
    };
    let volume = v0
        + alone(1)
        + alone(2)
        + v_min.volume()
        + u_min.volume()
        + corner(&v_min, &u_max)
        + corner(&v_max, &u_min);
    let v = measure::volume(&all);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
}

#[test]
fn a_ribs_end_rounded_a_hair_under_half_its_width_keeps_its_two_rounds_apart() {
    // The rib 4 wide, 8 long and 5 tall, the two upright edges of its end y = 8 rounded to 5e-8
    // under half its width: the end's strip between the rounds is 1e-7 wide, the kernel's
    // tolerance, and closes up. The rounds' axes are 1e-7 apart, so their cylinders are one
    // domain, but each round's edges lie on its own cylinder and only within 1e-7 of the other's:
    // merged into one face, the far round's edges were 1.0005e-7 off it.
    let (w, l, h) = (4.0, 8.0, 5.0);
    let r = w / 2.0 - 5e-8;
    let rib = springrep::primitive::block(&at_z(0.0), Vec3::new(w, l, h), "rib").unwrap();
    let edges = [("rib.v_max", "rib.u_min"), ("rib.v_max", "rib.u_max")];
    let b = fillet(&rib, &edges, r, "round").unwrap();
    assert!(check::check(&b).is_empty());
    let rounds = b
        .face_ids()
        .filter(|&f| matches!(b.face(f).surface, Surface::Cylinder(_)))
        .count();
    assert_eq!(rounds, 2);
    // Each round takes the corner square r by r less its quarter disc off the rib's plan; the end
    // keeps its strip w − 2r wide, and each round is a quarter cylinder πr/2 round.
    let corner = (1.0 - PI / 4.0) * r * r;
    let volume = w * l * h - 2.0 * corner * h;
    let area =
        2.0 * (w * l - 2.0 * corner) + 2.0 * (l - r) * h + w * h + (w - 2.0 * r) * h + PI * r * h;
    let (a, v) = measure::area_and_volume(&b);
    assert!(
        (v - volume).abs() <= 1e-12 * volume,
        "volume {v} vs {volume}"
    );
    assert!((a - area).abs() <= 1e-12 * area, "area {a} vs {area}");
}

/// The rib 4 wide, 8 long and 5 tall, the two upright edges of its end y = 8 rounded to `r`.
fn rib_end_rounded(r: f64) -> springrep::Result<Brep> {
    let rib = springrep::primitive::block(&at_z(0.0), Vec3::new(4.0, 8.0, 5.0), "rib").unwrap();
    fillet(
        &rib,
        &[("rib.v_max", "rib.u_min"), ("rib.v_max", "rib.u_max")],
        r,
        "round",
    )
}

/// The volume and area of the rib 4 by 8 by 5 whose end's upright edges are rounded to `r`: each
/// round takes the corner square r by r less its quarter disc off the plan, the end keeps a strip
/// w − 2r wide, and each round is a quarter cylinder πr/2 round.
fn rib_end(r: f64) -> (f64, f64) {
    let (w, l, h) = (4.0, 8.0, 5.0);
    let corner = (1.0 - PI / 4.0) * r * r;
    (
        w * l * h - 2.0 * corner * h,
        2.0 * (w * l - 2.0 * corner) + 2.0 * (l - r) * h + w * h + (w - 2.0 * r) * h + PI * r * h,
    )
}

/// The double `k` steps from `r`.
fn ulps(r: f64, k: i64) -> f64 {
    f64::from_bits(r.to_bits().wrapping_add_signed(k))
}

#[test]
fn a_ribs_end_rounded_near_half_its_width_keeps_its_strip_only_past_the_tolerance() {
    // What lies at exactly the tolerance is within it, however its coordinates round
    // (`tol::within`). So the end keeps its strip while the strip is wider than the tolerance;
    // once it is no wider, its two edges are one edge and the rounds meet along it; they meet too
    // where they would overlap by no more than the tolerance; and past that the ball does not fit
    // across the rib. Radius 2 − 5e-8 (#248) leaves a strip 1e-7 wide as written, 9.99999998e-8 as
    // computed, and 2 + 5e-8 an overlap of 1e-7 as written, 1.0000000003e-7 as computed: both are
    // the tolerance.
    let (w, l, h) = (4.0, 8.0, 5.0);
    let corner = Vec3::new(w, l, h);
    let (under, over) = (w / 2.0 - 5e-8, w / 2.0 + 5e-8);
    let exact = |b: &Brep, r: f64, what: &str| {
        let issues = check::check(b);
        assert!(issues.is_empty(), "{what}: {issues:?}");
        let (volume, area) = rib_end(r);
        let (a, v) = measure::area_and_volume(b);
        assert!(
            (v - volume).abs() <= 1e-12 * volume,
            "{what}: volume {v} vs {volume}"
        );
        assert!(
            (a - area).abs() <= 1e-12 * area,
            "{what}: area {a} vs {area}"
        );
    };

    // Under by more than the tolerance, from 1e-13 past #248 to a micrometre: the end is a strip
    // w − 2r wide between two quarter rounds.
    for r in [
        under - 1e-13,
        w / 2.0 - 6e-8,
        w / 2.0 - 1e-7,
        w / 2.0 - 2e-7,
        w / 2.0 - 1e-6,
    ] {
        let width = w - 2.0 * r;
        assert!(!tol::within(width, tol::LINEAR, corner), "{r}");
        let b = rib_end_rounded(r).unwrap_or_else(|e| panic!("{r}: {e}"));
        exact(&b, r, &format!("{r} under"));
        assert_eq!(b.face_count(), 8, "{r}");
        assert_eq!(kinds(&b, "cylinder"), 2, "{r}");
        let strip: Vec<_> = b
            .face_ids()
            .filter(|&f| b.face(f).names.iter().any(|n| n.to_string() == "rib.v_max"))
            .collect();
        assert_eq!(strip.len(), 1, "{r}");
        let across = measure::face_area(&b, strip[0]) / h;
        assert!(
            (across - width).abs() <= 64.0 * f64::EPSILON * w,
            "{r}: strip {across} wide, not {width}"
        );
    }

    // At the tolerance, under or over by it to a few steps of the doubles: no strip, and the two
    // rounds meet along one edge, each a quarter cylinder of its own, the far one carried across
    // the strip or cut short by the overlap, which w − 2r, below nought, takes off the area.
    let mut at = vec![under - 1e-14, under + 1e-14, over - 1e-14, over + 1e-14];
    for k in -3..=3 {
        at.extend([ulps(under, k), ulps(over, k)]);
    }
    for r in at {
        assert!(tol::within((w - 2.0 * r).abs(), tol::LINEAR, corner), "{r}");
        let b = rib_end_rounded(r).unwrap_or_else(|e| panic!("{r}: {e}"));
        exact(&b, r, &format!("{r} at the tolerance"));
        assert_eq!(b.face_count(), 7, "{r}");
        assert_eq!(kinds(&b, "cylinder"), 2, "{r}");
        assert_eq!(names(&b, "rib.v_max"), 0, "{r}");
    }

    // Exactly half: one half cylinder across the end.
    let b = rib_end_rounded(w / 2.0).unwrap();
    exact(&b, w / 2.0, "half");
    assert_eq!(b.face_count(), 6);
    assert_eq!(kinds(&b, "cylinder"), 1);
    assert_eq!(names(&b, "rib.v_max"), 0);

    // Over by more than the tolerance, from 1e-13 past it: the ball does not fit across the rib.
    // Up to 1.5e-14 past 2 + 5e-8 these made rounds that crossed, which the boolean refused as
    // invalid.
    for r in [over + 1e-13, w / 2.0 + 1e-7, w / 2.0 + 1e-6] {
        assert!(!tol::within(2.0 * r - w, tol::LINEAR, corner), "{r}");
        let out = rib_end_rounded(r);
        assert!(
            matches!(out, Err(Error::InvalidInput(_) | Error::Unsupported(_))),
            "{r}: {:?}",
            out.map(|b| b.face_count())
        );
    }
}

#[test]
fn a_fillet_ending_where_its_rim_bows_out_past_the_chain_angle_dies_into_the_rim_and_no_further() {
    // A plate 4 thick whose side y = 0 runs from x = 0 to 60. At x = 0 its rim turns onto an arc
    // about (−5, 50) through the origin, atan(5/50) ≈ 5.7° from the side, past the 5° within which
    // the arc would run on in the chain. The arc bows out below y = 0 and comes back to it at
    // x = −10, ending 5e-8 above it in a reflex corner with the toe. The fillet of 2 on the side's
    // top edge dies into the arc's cylinder carried on past the origin, and runs past the origin
    // only as far as the cylinder takes in its whole section: not on to where the circle, past
    // the arc's far end, comes back above y = 0 and the plate's top over the toe is material.
    let (c, radius, lift) = (Vec2::new(-5.0, 50.0), 2525f64.sqrt(), 5e-8);
    let end = Vec2::new(c.x - (radius * radius - (c.y - lift).powi(2)).sqrt(), lift);
    let at = |p: Vec2| (p.y - c.y).atan2(p.x - c.x);
    let line = |a: Vec2, b: Vec2, name: &str| seg(Segment::Line { a, b }, name);
    let corners = [
        Vec2::new(0.0, 0.0),
        Vec2::new(60.0, 0.0),
        Vec2::new(60.0, 20.0),
        Vec2::new(-20.0, 20.0),
        Vec2::new(-20.0, -0.5),
    ];
    let mut segments = vec![seg(
        Segment::Arc {
            center: c,
            radius,
            start: at(end),
            sweep: at(corners[0]) - at(end),
        },
        "rim",
    )];
    for (i, name) in ["side", "end", "back", "heel"].iter().enumerate() {
        segments.push(line(corners[i], corners[i + 1], name));
    }
    segments.push(line(corners[4], end, "toe"));
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let body = extrude(&profile, &at_z(0.0), 4.0, "p").unwrap();
    let x1 = (2525.0f64 - 48.0 * 48.0).sqrt() - 5.0;
    assert_dies_into(&body, 0.0, 2.0, 0.0, x1, |x| {
        50.0 - (2525.0 - (x + 5.0) * (x + 5.0)).sqrt()
    });
}

#[test]
fn a_rim_fillet_whose_ball_would_pass_the_axis_is_refused_as_invalid() {
    // A disc of radius 5 and height 12, its top rim rounded. The ball's centres run round a
    // circle of radius 5 − r: a round of 4.9 is made, by Pappus its spandrel r²(1 − π/4) taken
    // at its centroid r(10 − 3π)/(12 − 3π) in from the rim. One a hair over 5 would put the
    // centres past the axis, and no ball rolls there.
    let body = disc("d", 0.0, 10.0, 12.0);
    let r = 4.9;
    let b = fillet(&body, &[("d.end", "d.side")], r, "f").unwrap();
    assert!(check::check(&b).is_empty());
    let spandrel = r * r * (1.0 - PI / 4.0);
    let x = 5.0 - r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let volume = 300.0 * PI - 2.0 * PI * x * spandrel;
    let v = measure::volume(&b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    match fillet(&body, &[("d.end", "d.side")], 5.0 + 2e-5, "f") {
        Err(Error::InvalidInput(m)) => assert!(m.contains("passes the axis"), "{m}"),
        other => panic!(
            "a ball past the axis: {:?}",
            other.map(|b| measure::volume(&b))
        ),
    }
}

fn round_below_post(r_to: f64) -> Brep {
    let cube = block("b", 10.0, 10.0, 10.0);
    let top = Frame::WORLD.translated(Vec3::new(4.0, 2.0, 10.0));
    let post = springrep::primitive::block(&top, Vec3::new(2.0, 2.0, 10.0), "p").unwrap();
    let body = union(&cube, &post).unwrap();
    let rim = measure::edge_at(&body, Vec3::new(5.0, 0.0, 10.0))
        .unwrap()
        .0;
    fillet_variable(&body, rim, Vec3::ZERO, 1.0, r_to, "f").unwrap()
}

#[test]
fn a_variable_fillet_leaves_the_post_above_its_rim_whole() {
    // Each end loses a unit square less a quarter disc. The post adds 40 in volume and
    // its four sides add 80 in area.
    let end = 1.0 - PI / 4.0;
    let out = round_below_post(1.0);
    assert_solid(&out, 1040.0 - 10.0 * end, 680.0 - 22.0 * end);
}

#[test]
fn a_growing_fillet_leaves_the_post_above_its_rim_whole() {
    // The feet reach at most 1.6 under the post's span. The cut is the same as on the cube alone.
    let cube = block("b", 10.0, 10.0, 10.0);
    let rim = measure::edge_at(&cube, Vec3::new(5.0, 0.0, 10.0))
        .unwrap()
        .0;
    let bare = fillet_variable(&cube, rim, Vec3::ZERO, 1.0, 2.0, "f").unwrap();
    assert_solid(
        &round_below_post(2.0),
        measure::volume(&bare) + 40.0,
        measure::area(&bare) + 80.0,
    );
}

#[test]
fn a_variable_fillet_stops_at_a_post_overhanging_its_rim() {
    // The post stands 1 proud of the front wall, its underside flush with the top. The rim to its
    // left is 4 long.
    let cube = block("b", 10.0, 10.0, 10.0);
    let top = Frame::WORLD.translated(Vec3::new(4.0, -1.0, 10.0));
    let post = springrep::primitive::block(&top, Vec3::new(2.0, 3.0, 10.0), "p").unwrap();
    let body = union(&cube, &post).unwrap();
    let rim = measure::edge_at(&body, Vec3::new(2.0, 0.0, 10.0))
        .unwrap()
        .0;
    let out = fillet_variable(&body, rim, Vec3::ZERO, 1.0, 1.0, "f").unwrap();
    let end = 1.0 - PI / 4.0;
    assert_solid(&out, 1060.0 - 4.0 * end, 704.0 - 8.0 * end);
}

#[test]
fn a_variable_fillet_that_would_run_on_under_a_round_slot_is_refused() {
    // The slot is 0.5 deep where it crosses the rim, the round 1: below the slot the wedge
    // joins the rim beyond it.
    let cube = block("b", 10.0, 10.0, 10.0);
    let across = Frame::from_axis(Vec3::new(5.0, -1.0, 10.0), Vec3::Y).unwrap();
    let slot = springrep::primitive::cylinder(&across, 0.5, 12.0, "s").unwrap();
    let body = difference(&cube, &slot).unwrap();
    let rim = measure::edge_at(&body, Vec3::new(2.0, 0.0, 10.0))
        .unwrap()
        .0;
    let out = fillet_variable(&body, rim, Vec3::ZERO, 1.0, 1.0, "f");
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}

#[test]
fn a_variable_fillet_that_would_run_on_under_a_round_slot_to_a_lower_rim_is_refused() {
    // As above, but the rim beyond the slot is lower, by 0.2 or by 0.6, below the slot's floor:
    // the wedge still joins it below the slot.
    let cube = block("b", 10.0, 10.0, 10.0);
    let across = Frame::from_axis(Vec3::new(5.0, -1.0, 10.0), Vec3::Y).unwrap();
    let slot = springrep::primitive::cylinder(&across, 0.5, 12.0, "s").unwrap();
    for drop in [0.2, 0.6] {
        let step = Frame::WORLD.translated(Vec3::new(5.0, -1.0, 10.0 - drop));
        let lower = springrep::primitive::block(&step, Vec3::new(6.0, 12.0, 1.0), "l").unwrap();
        let body = difference(&difference(&cube, &slot).unwrap(), &lower).unwrap();
        let rim = measure::edge_at(&body, Vec3::new(2.0, 0.0, 10.0))
            .unwrap()
            .0;
        let out = fillet_variable(&body, rim, Vec3::ZERO, 1.0, 1.0, "f");
        assert!(matches!(out, Err(Error::Unsupported(_))), "{drop}: {out:?}");
    }
}

/// The integral of `f(t)` over the section a unit round takes from a right-angled corner, the
/// unit square less a quarter disc, `t` the distance from either wall: the section is its own
/// mirror image. With `t = 1 − cos θ` the integrand is smooth, and Simpson's rule in θ is split
/// where `f` may kink, at `t = ½`.
fn under_unit_round(f: impl Fn(f64) -> f64) -> f64 {
    let g = |th: f64| f(1.0 - th.cos()) * (1.0 - th.sin()) * th.sin();
    let simpson = |a: f64, b: f64| {
        const N: usize = 400;
        let h = (b - a) / N as f64;
        let sum: f64 = (0..=N)
            .map(|i| {
                let w = match i {
                    0 => 1.0,
                    i if i == N => 1.0,
                    i if i % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                w * g(a + h * i as f64)
            })
            .sum();
        sum * h / 3.0
    };
    simpson(0.0, PI / 3.0) + simpson(PI / 3.0, FRAC_PI_2)
}

fn assert_volume(b: &Brep, volume: f64) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
    let v = measure::volume(b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
}

#[test]
fn a_variable_fillet_from_a_round_slot_runs_across_a_bevel_onto_the_end_wall() {
    // A 2 deep slot ends the rim on the left. On the right a 0.5 bevel ends it, and the round of 1
    // runs on across the bevel onto the end wall. Across the round at `t` from a wall, the slot
    // leaves material from x = √(4 − t²) and the bevel keeps it to x = min(9.5 + t, 10).
    let pts = [
        (0.0, 0.0),
        (9.5, 0.0),
        (10.0, 0.5),
        (10.0, 10.0),
        (0.0, 10.0),
    ]
    .map(|(x, y)| Vec2::new(x, y));
    let bevelled = extrude(
        &Profile::polygon(&pts, &["s0", "s1", "s2", "s3", "s4"]),
        &at_z(0.0),
        10.0,
        "b",
    )
    .unwrap();
    let across = Frame::from_axis(Vec3::new(0.0, -1.0, 10.0), Vec3::Y).unwrap();
    let slot = primitive::cylinder(&across, 2.0, 12.0, "s").unwrap();
    let body = difference(&bevelled, &slot).unwrap();
    let rim = measure::edge_at(&body, Vec3::new(5.0, 0.0, 10.0))
        .unwrap()
        .0;
    let out = fillet_variable(&body, rim, Vec3::new(2.0, 0.0, 10.0), 1.0, 1.0, "f").unwrap();
    let cut = under_unit_round(|t| (9.5 + t).min(10.0) - (4.0 - t * t).sqrt());
    assert_volume(&out, 1000.0 - 1.25 - 10.0 * PI - cut);
}

#[test]
fn a_variable_fillet_runs_on_round_a_curved_corner_onto_the_end_wall() {
    // The front right corner is an arc about (9, 1) from (9.5, 0) to (10, 0.5), meeting neither
    // wall tangent. The round of 1 crosses it onto the end wall. The arc keeps the material to
    // x = 9 + √(5/4 − (1 − t)²) at `t` from the front, up to t = ½. Off the block the corner loses
    // the triangle less the segment of the arc, whose angle at the centre has cosine 0.8.
    let (center, radius) = (Vec2::new(9.0, 1.0), 1.25_f64.sqrt());
    let (start, end) = ((-1.0_f64).atan2(0.5), (-0.5_f64).atan2(1.0));
    let line = |a: (f64, f64), b: (f64, f64), name: &str| {
        let (a, b) = (Vec2::new(a.0, a.1), Vec2::new(b.0, b.1));
        seg(Segment::Line { a, b }, name)
    };
    let arc = Segment::Arc {
        center,
        radius,
        start,
        sweep: end - start,
    };
    let segments = vec![
        line((0.0, 0.0), (9.5, 0.0), "s0"),
        seg(arc, "c"),
        line((10.0, 0.5), (10.0, 10.0), "s1"),
        line((10.0, 10.0), (0.0, 10.0), "s2"),
        line((0.0, 10.0), (0.0, 0.0), "s3"),
    ];
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let body = extrude(&profile, &at_z(0.0), 10.0, "b").unwrap();
    let rim = measure::edge_at(&body, Vec3::new(5.0, 0.0, 10.0))
        .unwrap()
        .0;
    let out = fillet_variable(&body, rim, Vec3::ZERO, 1.0, 1.0, "f").unwrap();
    let corner = 0.125 - 0.625 * (0.8_f64.acos() - 0.6);
    let cut = under_unit_round(|t| {
        if t < 0.5 {
            9.0 + (1.25 - (1.0 - t).powi(2)).sqrt()
        } else {
            10.0
        }
    });
    assert_volume(&out, 1000.0 - 10.0 * corner - cut);
}

#[test]
fn a_variable_fillet_on_a_closed_edge_is_the_fillet_or_refused() {
    // A closed edge has no end for a variable fillet's radius to change between: with its two
    // radii one it is the fillet of that radius; with them unequal it is refused as invalid.
    let body = disc("d", 0.0, 10.0, 12.0);
    let rim = body
        .edge_ids()
        .find(|&e| {
            let x = body.edge(e);
            x.start == x.end && (body.vertex(x.start).point.z - 12.0).abs() <= tol::LINEAR
        })
        .expect("the top rim");
    let from = body.vertex(body.edge(rim).start).point;
    let plain = fillet(&body, &[("d.end", "d.side")], 1.5, "f").unwrap();
    let same = fillet_variable(&body, rim, from, 1.5, 1.5, "f").unwrap();
    assert!(check::check(&same).is_empty());
    let (v, w) = (measure::volume(&same), measure::volume(&plain));
    assert!((v - w).abs() <= 1e-9 * w, "volume {v} vs {w}");
    match fillet_variable(&body, rim, from, 1.0, 1.5, "f") {
        Err(Error::InvalidInput(m)) => assert!(m.contains("closed edge"), "{m}"),
        other => panic!("radii that change round a closed edge: {:?}", other.err()),
    }
}

#[test]
fn a_convex_fillet_taller_than_its_wall_rides_the_wall_s_foot() {
    // A slab 12 × 30 × 6 and on it a block 8 × 20 × 1.5, flush with the slab's back (u = 0)
    // and 5 in from its ends. A fillet of 3 on the block's top front edge, the ball inside the
    // solid, finds a front face only 1.5 tall: it leans down until it touches the concave edge
    // where that face meets the slab, which it rides, the front face gone. Its centre is 3 under
    // the top and h = √(9 − 1.5²) = 1.5√3 back from the front. Of the corner h along the top and
    // 1.5 down the front, the ball's disc holds ∫₀ʰ (√(9 − u²) − 1.5) du, so the round takes
    // S = 2.25h − 4.5·asin(h/3) = 3.375√3 − 1.5π along the block's 20.
    let slab = block("slab", 12.0, 30.0, 6.0);
    let step = extrude(
        &Profile::rect(Vec2::new(4.0, 15.0), 8.0, 20.0),
        &at_z(6.0),
        1.5,
        "step",
    )
    .unwrap();
    let body = union(&slab, &step).unwrap();
    let b = fillet(&body, &[("step.end", "step.u_max")], 3.0, "f").unwrap();
    assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
    let s = 3.375 * 3f64.sqrt() - 1.5 * PI;
    let volume = 2160.0 + 160.0 * 1.5 - 20.0 * s;
    let v = measure::volume(&b);
    assert!(
        (v - volume).abs() <= 1e-9 * volume,
        "volume {v} vs {volume}"
    );
    assert_eq!(names(&b, "step.u_max"), 0);
    assert_eq!(names(&b, "f.round_0"), 1);
}

/// A block `2R` wide and `h` tall grooved along its top by a cylinder of radius `R` about the
/// top's centre line, extruded `depth`: each side wall meets the groove tangentially at its top,
/// an edge at 0°.
fn grooved(big: f64, h: f64, depth: f64, at: &Frame) -> Brep {
    let line = |a: (f64, f64), b: (f64, f64), name: &str| {
        let (a, b) = (Vec2::new(a.0, a.1), Vec2::new(b.0, b.1));
        seg(Segment::Line { a, b }, name)
    };
    let segments = vec![
        line((0.0, 0.0), (2.0 * big, 0.0), "floor"),
        line((2.0 * big, 0.0), (2.0 * big, h), "right"),
        seg(
            Segment::Arc {
                center: Vec2::new(big, h),
                radius: big,
                start: 0.0,
                sweep: -PI,
            },
            "groove",
        ),
        line((0.0, h), (0.0, 0.0), "left"),
    ];
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    extrude(&profile, at, depth, "g").unwrap()
}

#[test]
fn a_fillet_rounds_a_knife_edge_where_a_wall_meets_a_groove_at_zero_degrees() {
    // The wall x = 0 meets the groove of radius R = 10 about (10, 15) along their tangent line at
    // its top, the solid between them a knife. A ball of r = 1 inside it touches the wall, its
    // centre at x = r, and the groove from outside, R + r from the groove's axis: its centre lies
    // 2√(Rr) down the wall. The round takes the trapezoid between the wall's foot point, the
    // groove's and the two centres, (R + r)√(Rr), less the groove's sector ½R²α and the ball's
    // ½r²(π − α), α = acos((R − r)/(R + r)) the turn about the groove's axis.
    // The same in place and turned and moved off the axes, where the two centres tangent to both
    // traces lie as near the edge as each other to rounding.
    let (big, h, depth, r) = (10.0, 15.0, 10.0, 1.0);
    let tilted = Frame::new(
        Vec3::new(3.0, -2.0, 7.0),
        Vec3::new(0.3, -0.5, 0.8).unit().unwrap(),
        Vec3::new(0.6, 0.7, 0.2).unit().unwrap(),
    )
    .unwrap();
    for at in [at_z(0.0), tilted] {
        let body = grooved(big, h, depth, &at);
        let b = fillet(&body, &[("g.left", "g.groove")], r, "f").unwrap();
        assert!(check::check(&b).is_empty(), "{:?}", check::check(&b));
        let alpha = ((big - r) / (big + r)).acos();
        let taken =
            (big + r) * (big * r).sqrt() - 0.5 * big * big * alpha - 0.5 * r * r * (PI - alpha);
        let volume = (2.0 * big * h - 0.5 * PI * big * big - taken) * depth;
        let v = measure::volume(&b);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "volume {v} vs {volume}"
        );
        assert_eq!(names(&b, "f.round_0"), 1);
        // A chamfer of 1.5 cuts from the point 1.5 down the wall to the groove's point 1.5 straight
        // from the edge, x = d²/2R in: the triangle ½·d·x less the groove's segment between the
        // chord from the edge and its arc, ½R²(φ − sin φ) with φ = 2·asin(d/2R).
        let d = 1.5;
        let c = chamfer(&body, &[("g.left", "g.groove")], d, "c").unwrap();
        assert!(check::check(&c).is_empty(), "{:?}", check::check(&c));
        let phi = 2.0 * (d / (2.0 * big)).asin();
        let taken = 0.5 * d * d * d / (2.0 * big) - 0.5 * big * big * (phi - phi.sin());
        let volume = (2.0 * big * h - 0.5 * PI * big * big - taken) * depth;
        let v = measure::volume(&c);
        assert!(
            (v - volume).abs() <= 1e-9 * volume,
            "volume {v} vs {volume}"
        );
    }
}

#[test]
fn rounds_across_a_slight_kink_toward_their_material_cross_on_a_crease() {
    // A plate 10 tall whose rim runs along an arc of radius 30 about the origin and then, kinked
    // toward the plate by `kink` at the vertex between them, along an arc of radius 6; each arc
    // ends on a line through its own center. Both rims are rounded in one call. Their end
    // sections part by about `kink·r`, more than the tolerance, so they meet at a corner, where
    // they are sewn on the crease they cross on.
    let (r1, r2, h, r) = (30.0, 6.0, 10.0, 1.25);
    let (from, at, sweep) = (-0.3_f64, 0.375_f64, 1.0_f64);
    for kink in [1e-5, 1e-7] {
        let v = Vec2::new(r1 * at.cos(), r1 * at.sin());
        let polar = |c: Vec2, rad: f64, a: f64| c + Vec2::new(a.cos(), a.sin()) * rad;
        let center = v - Vec2::new((at + kink).cos(), (at + kink).sin()) * r2;
        let end = polar(center, r2, at + kink + sweep);
        let start = polar(Vec2::ZERO, r1, from);
        let profile = Profile::outline(vec![
            NamedSegment::line(Vec2::ZERO, start, "s0"),
            NamedSegment::arc(Vec2::ZERO, r1, from, at - from, "rim1"),
            NamedSegment::arc(center, r2, at + kink, sweep, "rim2"),
            NamedSegment::line(end, center, "s3"),
            NamedSegment::line(center, Vec2::ZERO, "s4"),
        ]);
        let body = extrude(&profile, &at_z(0.0), h, "b").unwrap();
        let out = fillet(&body, &[("b.rim1", "b.end"), ("b.rim2", "b.end")], r, "f").unwrap();
        assert!(
            check::check(&out).is_empty(),
            "{kink}: {:?}",
            check::check(&out)
        );
        // The plan by Green's theorem: half the integral of x dy - y dx round it.
        let line = |a: Vec2, b: Vec2| 0.5 * (a.x * b.y - b.x * a.y);
        let arc = |c: Vec2, rad: f64, a0: f64, a1: f64| {
            0.5 * (rad * rad * (a1 - a0) + rad * c.x * (a1.sin() - a0.sin())
                - rad * c.y * (a1.cos() - a0.cos()))
        };
        let plan = line(Vec2::ZERO, start)
            + arc(Vec2::ZERO, r1, from, at)
            + arc(center, r2, at + kink, at + kink + sweep)
            + line(end, center)
            + line(center, Vec2::ZERO);
        // Each round takes the spandrel between its rim and its arc, of area r²(1 - π/4) and
        // centroid (10 - 3π)/(3(4 - π))·r in from the rim, swept round its rim's center
        // through its arc (Pappus). Both run to their own sections at the vertex, and what the
        // corner between them adds or takes lies in the wedge about the upright edge between
        // those two sections, which the kink turns apart, within 2r of the edge: no more than
        // ½(2r)²·kink·r of material. (Where the cutting tools build the corner too, the sewn one
        // is theirs: see the sewing's own tests.)
        let spandrel = r * r * (1.0 - PI / 4.0);
        let inset = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)) * r;
        let taken = spandrel * ((r1 - inset) * (at - from) + (r2 - inset) * sweep);
        let volume = plan * h - taken;
        let corner = 2.0 * r * r * r * kink;
        let got = measure::volume(&out);
        assert!(
            (got - volume).abs() <= corner,
            "{kink}: volume {got} vs {volume} within {corner}"
        );
        // The crease the two rounds cross on runs from where both wall contacts come to the
        // upright edge, r below the top, to where both contacts on the top meet: where the circles
        // of radii r1 - r and r2 - r about the two centers cross, the crossing on the vertex's
        // side of the line of centers, which grows out of the rims' crossing there as r does.
        let (a1, a2) = (r1 - r, r2 - r);
        let d = center.norm();
        let along = (d * d + a1 * a1 - a2 * a2) / (2.0 * d);
        let off = (a1 * a1 - along * along).max(0.0).sqrt();
        let (e, n) = (
            center * (1.0 / d),
            Vec2::new(-center.y, center.x) * (1.0 / d),
        );
        let far = e * along + n * (off * v.dot(n).signum());
        for (what, p) in [
            ("near", Vec3::new(v.x, v.y, h - r)),
            ("far", Vec3::new(far.x, far.y, h)),
        ] {
            let nearest = out
                .vertex_ids()
                .map(|w| out.vertex(w).point.dist(p))
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest <= tol::LINEAR,
                "{kink}: the crease's {what} end is {nearest} off"
            );
        }
        let rounds = out
            .face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "f"));
        assert_eq!(rounds.count(), 2, "{kink}");
    }
}

#[test]
fn a_kink_within_the_chain_angle_miters_even_from_one_seed() {
    // Two straight rims of length L, with square ends, turn away from
    // the plate by phi. The unrounded plan is two trapezoids.
    let (l, h, depth, r, phi) = (12., 5., 8., 2_f64, 4_f64.to_radians());
    let d = Vec2::new(phi.cos(), -phi.sin());
    let n = Vec2::new(phi.sin(), phi.cos());
    let points = [
        Vec2::new(-l, 0.),
        Vec2::ZERO,
        d * l,
        d * l + n * depth,
        Vec2::new(depth * (phi / 2.).tan(), depth),
        Vec2::new(-l, depth),
    ];
    let profile = Profile::polygon(
        &points,
        &["left", "right", "cap1", "back1", "back2", "cap2"],
    );
    let body = extrude(&profile, &Frame::WORLD, h, "p").unwrap();
    let pairs = [("p.left", "p.end"), ("p.right", "p.end")];
    // At distance x from a wall the cut is r-√(2rx-x²) deep.
    // ∫ x(r-√(2rx-x²)) dx from 0 to r = r³/2 - (πr³/4-r³/3)
    // by shifting the quarter disk by r. Each offset line extends
    // x tan(phi/2) to the bisector; the sweep adds arc length x phi.
    // The difference is only m phi³/12 to leading order, so count
    // the faces as well: a sweep leaves a third patch at small angles.
    let m = r.powi(3) * (5. / 6. - PI / 4.);
    let base =
        h * (2. * l * depth + depth * depth * (phi / 2.).tan()) - 2. * l * r * r * (1. - PI / 4.);
    let ids = [Vec3::new(-6., 0., h), Vec3::new(6. * d.x, 6. * d.y, h)]
        .map(|p| measure::edge_at(&body, p).unwrap().0);
    for count in [1, 2] {
        let named = &pairs[..count];
        for (out, extra, faces) in [
            (
                fillet(&body, named, r, "f").unwrap(),
                2. * (phi / 2.).tan(),
                2,
            ),
            (
                fillet_edges(&body, &ids[..count], r, "f").unwrap(),
                2. * (phi / 2.).tan(),
                2,
            ),
            (common::swept(&body, named, r, "f").unwrap(), phi, 3),
        ] {
            assert!(check::check(&out).is_empty());
            assert_eq!(
                out.face_ids()
                    .filter(|&f| out.face(f).names.iter().any(|name| name.feature == "f"))
                    .count(),
                faces
            );
            let got = measure::volume(&out);
            assert!(
                (got - (base - extra * m)).abs() < 1e-8,
                "{got} vs {}",
                base - extra * m
            );
        }
    }
}

#[test]
fn rounds_across_a_slight_kink_away_from_their_material_meet_halfway_round() {
    // The plate of the test above with its rim kinked away from the plate instead: the upright
    // edge at the vertex is concave, and the ball, rolling from one rim's round to the other's,
    // swings round it through the kink. So slight a swing parts from the two rounds, each run on
    // to the plane halfway round, by about r·kink²/8, far within the tolerance, so the two meet
    // on that plane, with no patch between them. Their own end sections part by about `kink·r`,
    // more than the tolerance, so they do meet at a corner. At a kink of 0.01 the swing parts
    // from them by about 1.6e-5, far past the tolerance, and is a patch of its own.
    let (r1, r2, h, r) = (30.0, 6.0, 10.0, 1.25);
    let (from, at, sweep) = (-0.3_f64, 0.375_f64, 1.0_f64);
    for (kink, patch) in [(-1e-6, false), (-1e-7, false), (-0.01, true)] {
        let v = Vec2::new(r1 * at.cos(), r1 * at.sin());
        let polar = |c: Vec2, rad: f64, a: f64| c + Vec2::new(a.cos(), a.sin()) * rad;
        let center = v - Vec2::new((at + kink).cos(), (at + kink).sin()) * r2;
        let end = polar(center, r2, at + kink + sweep);
        let start = polar(Vec2::ZERO, r1, from);
        let profile = Profile::outline(vec![
            NamedSegment::line(Vec2::ZERO, start, "s0"),
            NamedSegment::arc(Vec2::ZERO, r1, from, at - from, "rim1"),
            NamedSegment::arc(center, r2, at + kink, sweep, "rim2"),
            NamedSegment::line(end, center, "s3"),
            NamedSegment::line(center, Vec2::ZERO, "s4"),
        ]);
        let body = extrude(&profile, &at_z(0.0), h, "b").unwrap();
        let pairs = [("b.rim1", "b.end"), ("b.rim2", "b.end")];
        let out = common::swept(&body, &pairs, r, "f").unwrap();
        let mitered = fillet(&body, &pairs, r, "f").unwrap();
        assert!(check::check(&mitered).is_empty());
        assert_eq!(
            mitered
                .face_ids()
                .filter(|&f| mitered.face(f).names.iter().any(|n| n.feature == "f"))
                .count(),
            2
        );
        assert!(
            check::check(&out).is_empty(),
            "{kink}: {:?}",
            check::check(&out)
        );
        // The plan by Green's theorem, and each round's spandrel swept round its rim (Pappus),
        // as above; the swing adds no more than the wedge about the upright edge it turns
        // through, within 2r of the edge.
        let line = |a: Vec2, b: Vec2| 0.5 * (a.x * b.y - b.x * a.y);
        let arc = |c: Vec2, rad: f64, a0: f64, a1: f64| {
            0.5 * (rad * rad * (a1 - a0) + rad * c.x * (a1.sin() - a0.sin())
                - rad * c.y * (a1.cos() - a0.cos()))
        };
        let plan = line(Vec2::ZERO, start)
            + arc(Vec2::ZERO, r1, from, at)
            + arc(center, r2, at + kink, at + kink + sweep)
            + line(end, center)
            + line(center, Vec2::ZERO);
        let spandrel = r * r * (1.0 - PI / 4.0);
        let inset = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)) * r;
        let taken = spandrel * ((r1 - inset) * (at - from) + (r2 - inset) * sweep);
        let volume = plan * h - taken;
        // Offset both circles inward by x. Their centers stay fixed, so
        // a b sin²(psi/2) = r1 r2 sin²(phi/2) by the cosine rule. The
        // two extra arcs turn through psi-phi in total. The first turn
        // is the change in angle between the first radius and the line
        // of centers. Integrate the extra length times the cut depth.
        let phi = kink.abs();
        let alpha = |a: f64, b: f64, p: f64| (b * p.sin()).atan2(a - b * p.cos());
        let extra = gauss(0., PI / 2., |t| {
            let x = r * (1. - t.cos());
            let (a, b) = (r1 - x, r2 - x);
            let psi = 2. * ((r1 * r2 / (a * b)).sqrt() * (phi / 2.).sin()).asin();
            let first = alpha(r1, r2, phi) - alpha(a, b, psi);
            let length = a * first + b * (psi - phi - first);
            length * r * (1. - t.sin()) * r * t.sin()
        });
        let got = measure::volume(&mitered);
        assert!(
            (got - (volume - extra)).abs() < 4e-7,
            "{kink}: {got} vs {}",
            volume - extra
        );
        let corner = 2.0 * r * r * r * kink.abs();
        let got = measure::volume(&out);
        assert!(
            (got - volume).abs() <= corner,
            "{kink}: volume {got} vs {volume} within {corner}"
        );
        // The two meet on the plane through the upright edge halfway round the kink: their
        // section there runs from the edge, r below the top, to r in from the vertex on the top.
        let rounds = out
            .face_ids()
            .filter(|&f| out.face(f).names.iter().any(|n| n.feature == "f"));
        assert_eq!(rounds.count(), if patch { 3 } else { 2 }, "{kink}");
        if patch {
            continue;
        }
        let mid = Vec2::new((at + 0.5 * kink).cos(), (at + 0.5 * kink).sin());
        let far = v - mid * r;
        for (what, p) in [
            ("near", Vec3::new(v.x, v.y, h - r)),
            ("far", Vec3::new(far.x, far.y, h)),
        ] {
            let nearest = out
                .vertex_ids()
                .map(|w| out.vertex(w).point.dist(p))
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest <= tol::LINEAR,
                "{kink}: the section's {what} end is {nearest} off"
            );
        }
    }
}

#[test]
fn a_ball_swung_round_a_corner_whose_contact_dips_as_near_an_end_as_the_tolerance_still_folds() {
    // The post 10 square with its corner `u_max`–`v_max` at (10, off), rounded at 2: the line
    // through the ball's center along that edge passes it on the ball's side of both walls by
    // `off`, so the contact on the edge dips within the turn, by an angle of about `off` from
    // its end on `v_max`. However near that end the dip lies, the ball turns through it, so the
    // strip folds in two faces, and a crease shorter than the tolerance is one point of both.
    let s = Vec2::new(10.0, 10.0);
    for off in [1e-5, 3e-4, 3e-3, 0.03, 0.1, 0.2] {
        let c = Vec2::new(5.0, off - 5.0);
        let two = [
            [free(c, s, 1)[0], under(c, s, 1)[1]],
            [under(c, s, 2)[0], free(c, s, 2)[1]],
        ];
        let b = assert_foot((c, s), Size::Round(2.0), &[1, 2], &two, &[[0, 1]]);
        let patches = b
            .face_ids()
            .filter(|&f| b.face(f).surface.kind() == "nurbs")
            .count();
        assert_eq!(patches, 2, "off {off}");
    }
}

#[test]
fn a_chamfer_that_leaves_part_of_a_picked_edge_sharp_names_where() {
    // A plate's top at z = 13 with a pocket 3 deep over x 7.75 to 10.25 and y 14.75 to 18.5, and
    // a boss standing on it from x = 11, 0.75 past the pocket's side, its foot along x = 11 from
    // y = 13.5 to 22.5. A 2 mm chamfer of the foot, alone or with the pocket's corner nearest it,
    // is refused as leaving part of the foot sharp, across the pocket's width. The refusal names
    // the foot by its faces and gives a point of it there.
    use springrep::{blend::chamfer_edges, measure::edge_at};
    let v = Vec3::new;
    let plate = springrep::primitive::block(&Frame::WORLD, v(20.0, 39.0, 13.0), "b").unwrap();
    let corner = Frame::WORLD.translated(v(7.75, 14.75, 10.0));
    let pocket = springrep::primitive::block(&corner, v(2.5, 3.75, 5.0), "p").unwrap();
    let corner = Frame::WORLD.translated(v(11.0, 13.5, 9.0));
    let boss = springrep::primitive::block(&corner, v(6.0, 9.0, 7.0), "r").unwrap();
    let body = union(&difference(&plate, &pocket).unwrap(), &boss).unwrap();
    let [pocket, foot] = [v(10.25, 18.5, 11.5), v(11.0, 18.0, 13.0)].map(|p| {
        let (e, d) = edge_at(&body, p).unwrap();
        assert!(d < 1e-9);
        e
    });
    for picks in [&[pocket, foot][..], &[foot]] {
        let why = match chamfer_edges(&body, picks, 2.0, "c") {
            Err(Error::Unsupported(why)) => why,
            other => panic!("{:?}", other.map(|b| measure::volume(&b))),
        };
        assert!(
            why.contains("picked edge between faces b.end and r.u_min sharp"),
            "{why}"
        );
        let at: Vec<f64> = why
            .rsplit_once("at (")
            .and_then(|(_, p)| p.strip_suffix(')'))
            .map(|p| p.split(", ").filter_map(|c| c.parse().ok()).collect())
            .unwrap_or_default();
        assert!(
            matches!(at[..], [x, y, z] if x == 11.0 && z == 13.0 && (14.75..=18.5).contains(&y)),
            "{why}"
        );
    }
}
