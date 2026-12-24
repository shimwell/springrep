//! Contacts of separately meshed parts, against closed forms.

use std::{collections::BTreeSet, f64::consts::PI};

use springrep::{
    Error,
    boolean::{Glue, Imprinted, difference, imprint, unify},
    check,
    geom::BSpline,
    geom::Surface,
    math::{Frame, Transform, Vec3},
    measure,
    mesh::{self, MeshOptions},
    pick,
    primitive::{block, cone, cylinder, slab, sphere, torus},
    profile::{NamedSegment, Profile, Segment},
    sweep::{extrude, revolve},
    topo::{Brep, EdgeId, FaceId},
};

const GLUES: [Glue; 3] = [Glue::Off, Glue::Partial, Glue::Full];

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn base() -> Brep {
    block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "base").unwrap()
}

fn seat(z: f64) -> Brep {
    block(&at(2.5, 2.5, z), Vec3::new(5.0, 5.0, 5.0), "seat").unwrap()
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-8, "{got} vs {want}");
}

fn boundary(b: &Brep, f: FaceId) -> BTreeSet<EdgeId> {
    b.face(f)
        .loops
        .iter()
        .flat_map(|&l| &b.lp(l).coedges)
        .map(|&c| b.coedge(c).edge)
        .collect()
}

/// Check each part and contact of `out`, imprinted from `inputs` under `glue`, and that
/// imprinting it again changes nothing. Gives the areas of the contacts, least first.
fn verify(inputs: &[&Brep], out: &Imprinted, glue: Glue) -> Vec<f64> {
    assert_eq!(out.parts.len(), inputs.len());
    for (i, b) in out.parts.iter().enumerate() {
        assert_eq!(out.sources[i].len(), b.face_count());
        assert!(check::check(b).is_empty());
        close(measure::volume(b), measure::volume(inputs[i]));
        assert_eq!(unify(b).unwrap().face_count(), inputs[i].face_count());
        for f in b.face_ids() {
            let source = inputs[i].face(out.sources[i][f.index()]);
            assert_eq!(b.face(f).names, source.names);
        }
        let mesh = mesh::tessellate(b, &MeshOptions::new(0.1, 0.4)).unwrap();
        for s in b.solid_ids() {
            assert!(mesh::report(b, &mesh, s).watertight());
        }
    }
    let mut got = Vec::new();
    for c in &out.contacts {
        let ((i, f), (j, g)) = (c.a, c.b);
        let (a, b) = (&out.parts[i], &out.parts[j]);
        // The earlier part's face keeps its own surface, and the later one takes it.
        assert!(i < j);
        let source = inputs[i].face(out.sources[i][f.index()]);
        assert_eq!(a.face(f).surface, source.surface);
        assert_eq!(a.face(f).surface, b.face(g).surface);
        assert_ne!(a.face(f).reversed, b.face(g).reversed);
        let area = measure::face_area(a, f);
        close(measure::face_area(b, g), area);
        got.push(area);
        let (mut left, mut right) = (boundary(a, f), boundary(b, g));
        for &(e, h) in &c.edges {
            assert!(left.remove(&e) && right.remove(&h));
            let (p, q) = (a.edge(e), b.edge(h));
            let uses = if p.is_degenerate() { 1 } else { 2 };
            assert_eq!(a.edge_uses(e).len(), uses);
            assert_eq!(b.edge_uses(h).len(), uses);
            assert_eq!(p.curve, q.curve);
            assert_eq!(p.range, q.range);
            assert_eq!(a.vertex(p.start), b.vertex(q.start));
            assert_eq!(a.vertex(p.end), b.vertex(q.end));
        }
        assert!(left.is_empty() && right.is_empty());
    }
    got.sort_by(f64::total_cmp);
    let again = imprint(&out.parts.iter().collect::<Vec<_>>(), glue).unwrap();
    assert_eq!(again.contacts, out.contacts);
    for (a, b) in out.parts.iter().zip(&again.parts) {
        assert_eq!(a.face_count(), b.face_count());
        assert_eq!(a.edge_ids().count(), b.edge_ids().count());
    }
    got
}

fn areas_are(got: Vec<f64>, want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (area, &want) in got.into_iter().zip(want) {
        close(area, want);
    }
}

/// Imprint `inputs` under each glue. Without shared material, [`Glue::Partial`] gives what
/// [`Glue::Off`] gives, and [`Glue::Full`] the contacts of that where neither face was cut.
fn assembly(inputs: &[&Brep], counts: &[usize], areas: &[f64]) -> Imprinted {
    let out = imprint(inputs, Glue::Off).unwrap();
    for (b, &n) in out.parts.iter().zip(counts) {
        assert_eq!(b.face_count(), n);
    }
    areas_are(verify(inputs, &out, Glue::Off), areas);
    assert_eq!(imprint(inputs, Glue::Partial).unwrap(), out);
    whole(inputs, &out);
    out
}

/// The imprint of `inputs` under [`Glue::Full`], against the contacts in `out` of faces that
/// are whole input faces.
fn whole(inputs: &[&Brep], out: &Imprinted) -> Imprinted {
    let uncut = |(i, f): (usize, FaceId)| {
        let source = out.sources[i][f.index()];
        out.sources[i].iter().filter(|&&s| s == source).count() == 1
    };
    let mut want: Vec<f64> = out
        .contacts
        .iter()
        .filter(|c| uncut(c.a) && uncut(c.b))
        .map(|c| measure::face_area(&out.parts[c.a.0], c.a.1))
        .collect();
    want.sort_by(f64::total_cmp);
    let full = imprint(inputs, Glue::Full).unwrap();
    for (b, input) in full.parts.iter().zip(inputs) {
        assert_eq!(b.face_count(), input.face_count());
    }
    areas_are(verify(inputs, &full, Glue::Full), &want);
    if full.contacts.is_empty() {
        assert!(full.parts.iter().zip(inputs).all(|(b, &a)| b == a));
    }
    full
}

#[test]
fn a_seated_block_leaves_a_ring_and_each_piece_keeps_its_name() {
    let (a, b) = (base(), seat(10.0));
    let out = assembly(&[&a, &b], &[7, 6], &[25.0]);
    let plate = &out.parts[0];
    close(measure::volume(plate), 1000.0);
    close(measure::volume(&out.parts[1]), 125.0);
    assert_eq!(plate.name_counts()["base.end"], 2);
    let ring = plate
        .face_ids()
        .find(|&f| plate.face(f).loops.len() == 2)
        .unwrap();
    close(measure::face_area(plate, ring), 75.0);

    let drill = cylinder(&at(5.0, 5.0, 9.0), 2.0, 7.0, "bore").unwrap();
    let bored = difference(&b, &drill).unwrap();
    let out = assembly(&[&a, &bored], &[8, 7], &[25.0 - 4.0 * PI]);
    assert_eq!(out.contacts[0].edges.len(), 5);
    close(measure::volume(&out.parts[1]), 125.0 - 20.0 * PI);
}

#[test]
fn the_smaller_part_first_keeps_its_plane() {
    assembly(&[&seat(10.0), &base()], &[6, 7], &[25.0]);
}

#[test]
fn whole_overlapping_and_crossing_outlines() {
    let size = Vec3::new(10.0, 10.0, 10.0);
    let mut a = base();
    let top = |x, y| block(&at(x, y, 10.0), size, "top").unwrap();
    assembly(&[&a, &top(0.0, 0.0)], &[6, 6], &[100.0]);
    assembly(&[&a, &top(5.0, 0.0)], &[7, 7], &[50.0]);

    let mut b = top(5.0, 5.0);
    let turn = Transform::rotation(Vec3::ZERO, Vec3::new(1.0, 2.0, 3.0), 0.7);
    a.transform(&turn);
    b.transform(&turn);
    assembly(&[&a, &b], &[7, 7], &[25.0]);
}

#[test]
fn a_post_over_the_edge_is_cut_where_its_circle_crosses_the_outline() {
    let post = cylinder(&at(9.0, 5.0, 10.0), 3.0, 5.0, "post").unwrap();
    // The disc less the segment beyond the chord 1 from its centre.
    let segment = 9.0 * (1.0f64 / 3.0).acos() - 8.0f64.sqrt();
    assembly(&[&base(), &post], &[7, 4], &[9.0 * PI - segment]);
}

#[test]
fn stacked_cylinders_with_seams_apart_split_both_circles_at_both_seams() {
    let low = cylinder(&at(0.0, 0.0, 0.0), 3.0, 10.0, "low").unwrap();
    let turned = Frame::new(Vec3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::Y).unwrap();
    let high = cylinder(&turned, 3.0, 10.0, "high").unwrap();
    let out = assembly(&[&low, &high], &[3, 3], &[9.0 * PI]);
    assert_eq!(out.contacts[0].edges.len(), 2);
}

fn sleeve() -> Brep {
    let blank = cylinder(&at(0.0, 0.0, 5.0), 5.0, 10.0, "blank").unwrap();
    let bore = cylinder(&Frame::WORLD, 3.0, 20.0, "bore").unwrap();
    difference(&blank, &bore).unwrap()
}

fn one_seam(out: &Imprinted, x: Vec3, top: f64) {
    let c = &out.contacts[0];
    // Two unbroken circles and one seam, used twice by each band but paired just once.
    assert_eq!(c.edges.len(), 3);
    for (i, f) in [c.a, c.b] {
        let b = &out.parts[i];
        let mut open = boundary(b, f)
            .into_iter()
            .filter(|&e| b.edge(e).start != b.edge(e).end);
        let seam = open.next().unwrap();
        assert!(open.next().is_none());
        assert!(b.edge_uses(seam).iter().all(|&u| b.coedge_face(u) == f));
        let e = b.edge(seam);
        let mut ends = [e.start, e.end].map(|v| b.vertex(v).point);
        ends.sort_by(|p, q| p.z.total_cmp(&q.z));
        assert!([Vec3::X, x].iter().any(|&r| {
            (ends[0] - r * 3.0 - Vec3::Z * 5.0).norm() < 1e-8
                && (ends[1] - r * 3.0 - Vec3::Z * top).norm() < 1e-8
        }));
    }
}

#[test]
fn a_shaft_fitting_a_sleeve_has_three_bands_and_one_seam_angle_at_the_contact() {
    let sleeve = sleeve();
    for x in [Vec3::X, Vec3::Y, -Vec3::X] {
        let frame = Frame::new(Vec3::ZERO, Vec3::Z, x).unwrap();
        let shaft = cylinder(&frame, 3.0, 20.0, "shaft").unwrap();
        let out = assembly(&[&shaft, &sleeve], &[5, 4], &[60.0 * PI]);
        one_seam(&out, x, 15.0);
        let rod = &out.parts[0];
        close(measure::volume(rod), 180.0 * PI);
        close(measure::volume(&out.parts[1]), 160.0 * PI);
        let mut free = pick::faces_named(rod, "shaft.side");
        assert!(free.remove(&out.contacts[0].a.1));
        assert_eq!(free.len(), 2);
        for f in free {
            close(measure::face_area(rod, f), 30.0 * PI);
        }
        let reversed = assembly(&[&sleeve, &shaft], &[4, 5], &[60.0 * PI]);
        one_seam(&reversed, x, 15.0);
    }
}

#[test]
fn whole_and_overlapping_bands_and_a_shaft_meeting_only_the_rim() {
    let sleeve = sleeve();
    let shaft = |z, h| cylinder(&at(0.0, 0.0, z), 3.0, h, "shaft").unwrap();
    let whole = assembly(&[&shaft(5.0, 10.0), &sleeve], &[3, 4], &[60.0 * PI]);
    one_seam(&whole, Vec3::X, 15.0);
    let overlap = assembly(&[&shaft(0.0, 10.0), &sleeve], &[4, 5], &[30.0 * PI]);
    one_seam(&overlap, Vec3::X, 10.0);

    let loose = cylinder(&Frame::WORLD, 2.5, 20.0, "loose").unwrap();
    for (b, glue) in [loose, shaft(0.0, 5.0)]
        .into_iter()
        .flat_map(|b| GLUES.map(|g| (b.clone(), g)))
    {
        let out = imprint(&[&b, &sleeve], glue).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(out.parts[0], b);
        assert_eq!(out.parts[1], sleeve);
    }
}

#[test]
fn an_inclined_rim_alone_needs_no_common_seam() {
    // The seams meet the same ellipse at different heights.
    let f = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::Y).unwrap();
    let shaft = cylinder(&f, 3.0, 20.0, "shaft").unwrap();
    let mut cut = block(&at(-20.0, -20.0, 10.0), Vec3::new(40.0, 40.0, 25.0), "cut").unwrap();
    cut.transform(&Transform::rotation(Vec3::Z * 10.0, Vec3::Y, 0.3));
    let lower = difference(&shaft, &cut).unwrap();
    let upper = springrep::boolean::intersection(&sleeve(), &cut).unwrap();
    for (parts, glue) in [[&lower, &upper], [&upper, &lower]]
        .into_iter()
        .flat_map(|p| GLUES.map(|g| (p, g)))
    {
        let out = imprint(&parts, glue).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(&out.parts[0], parts[0]);
        assert_eq!(&out.parts[1], parts[1]);
    }
    // The uncut shaft meets the same sleeve over a band of mean height 5.
    assembly(&[&shaft, &upper], &[5, 4], &[30.0 * PI]);
}

#[test]
fn a_conical_seat_with_turned_seams() {
    let rod = cone(&Frame::WORLD, 4.0, 2.0, 20.0, "rod").unwrap();
    let blank = cylinder(&at(0.0, 0.0, 5.0), 5.0, 10.0, "blank").unwrap();
    let mut seat = difference(&blank, &rod).unwrap();
    seat.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 0.7));
    // The frustum tapers from 3.5 to 2.5 over a height of 10.
    let out = assembly(&[&rod, &seat], &[5, 4], &[6.0 * PI * 101.0f64.sqrt()]);
    assert_eq!(out.contacts[0].edges.len(), 3);
}

#[test]
fn one_shaft_fits_two_sleeves_with_different_seams() {
    let mut low = sleeve();
    let mut high = sleeve();
    low.transform(&Transform::translation(Vec3::Z * -5.0));
    high.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 0.4));
    high.transform(&Transform::translation(Vec3::Z * 5.0));
    let frame = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::Y).unwrap();
    let mut shaft = cylinder(&frame, 3.0, 20.0, "shaft").unwrap();
    let tilt = Transform::rotation(Vec3::ZERO, Vec3::new(1.0, 2.0, 3.0), 0.7);
    for b in [&mut low, &mut high, &mut shaft] {
        b.transform(&tilt);
    }
    let out = assembly(
        &[&low, &high, &shaft],
        &[4, 4, 4],
        &[16.0 * PI, 60.0 * PI, 60.0 * PI],
    );
    // The inner circle of the annular contact is also the rim of both bands.
    for c in &out.contacts[1..] {
        assert_eq!(c.edges.len(), 3);
    }
}

#[test]
fn a_seam_inside_a_half_sleeve_bounds_both_quarters() {
    let lower = block(&at(-10.0, -10.0, 0.0), Vec3::new(20.0, 10.0, 20.0), "lower").unwrap();
    let half = difference(&sleeve(), &lower).unwrap();
    let frame = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::Y).unwrap();
    let shaft = cylinder(&frame, 3.0, 20.0, "shaft").unwrap();
    assembly(&[&shaft, &half], &[5, 7], &[15.0 * PI; 2]);
}

#[test]
fn an_inclined_socket_rim_stays_in_its_plane() {
    let mut blank = block(&at(-8.0, -8.0, 0.0), Vec3::new(16.0, 16.0, 8.0), "blank").unwrap();
    blank.transform(&Transform::rotation(Vec3::ZERO, Vec3::Y, 0.4));
    let tool = sphere(&Frame::WORLD, 3.0, "tool").unwrap();
    let socket = difference(&blank, &tool).unwrap();
    let turned = Frame::new(Vec3::ZERO, Vec3::Z, Vec3::Y).unwrap();
    let ball = sphere(&turned, 3.0, "ball").unwrap();
    assembly(&[&ball, &socket], &[2, 7], &[18.0 * PI]);
    assembly(&[&socket, &ball], &[7, 2], &[18.0 * PI]);
}

#[test]
fn a_ball_and_a_ring_fit_voids_with_different_seams_and_poles() {
    let host = block(&at(-8.0, -8.0, -8.0), Vec3::new(16.0, 16.0, 16.0), "host").unwrap();
    let ball = sphere(&Frame::WORLD, 3.0, "ball").unwrap();
    let tipped = Frame::new(Vec3::ZERO, Vec3::Y, Vec3::X).unwrap();
    let socket = difference(&host, &sphere(&tipped, 3.0, "tool").unwrap()).unwrap();
    assembly(&[&ball, &socket], &[1, 7], &[36.0 * PI]);

    let ring = torus(&Frame::WORLD, 4.0, 1.0, "ring").unwrap();
    let mut slot = difference(&host, &ring).unwrap();
    slot.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 0.7));
    assembly(&[&slot, &ring], &[7, 1], &[16.0 * PI * PI]);
}

#[test]
fn a_ring_meets_its_turned_seat_in_one_band() {
    let host = block(&at(-8.0, -8.0, 0.0), Vec3::new(16.0, 16.0, 16.0), "host").unwrap();
    let ring = torus(&Frame::WORLD, 4.0, 1.0, "ring").unwrap();
    let mut slot = difference(&host, &ring).unwrap();
    slot.transform(&Transform::rotation(Vec3::ZERO, Vec3::Z, 0.4));
    // The upper half of the torus, with one seam and two whole circles.
    let out = assembly(&[&ring, &slot], &[2, 8], &[8.0 * PI * PI]);
    assert_eq!(out.contacts[0].edges.len(), 3);
    assembly(&[&slot, &ring], &[8, 2], &[8.0 * PI * PI]);
}

#[test]
fn a_ball_and_an_open_socket_with_different_polar_axes_are_refused() {
    let host = block(&at(-8.0, -8.0, 0.0), Vec3::new(16.0, 16.0, 16.0), "host").unwrap();
    let socket = difference(&host, &sphere(&Frame::WORLD, 3.0, "tool").unwrap()).unwrap();
    let tipped = Frame::new(Vec3::ZERO, Vec3::Y, Vec3::X).unwrap();
    let ball = sphere(&tipped, 3.0, "ball").unwrap();
    for parts in [[&ball, &socket], [&socket, &ball]] {
        for glue in [Glue::Off, Glue::Partial] {
            assert!(matches!(imprint(&parts, glue), Err(Error::Unsupported(_))));
        }
        // The socket holds only half the ball, which is no contact under full glue.
        let out = imprint(&parts, Glue::Full).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(out.parts, parts.map(Brep::clone));
    }
}

#[test]
fn a_parabolic_roof_cuts_neither_one_or_both_slabs() {
    // At 0 ≤ x ≤ 2 the roof is z = 2 + x(2 − x)/2. The cap runs down from z = 4,
    // with its y parameter reversed and its heights complementary to the base's.
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let heights = |mid| [vec![2.0; 2], vec![mid; 2], vec![2.0; 2]];
    let base = slab(&Frame::WORLD, [2.0, 2.0], (&u, &v), &heights(3.0), "base").unwrap();
    for (y, depth, width, counts) in [
        (2.0, 2.0, 2.0, [6, 6]),
        (2.0, 0.5, 0.5, [7, 6]),
        (3.5, 2.0, 0.5, [7, 7]),
    ] {
        let above = Frame::new(Vec3::new(0.0, y, 4.0), -Vec3::Z, Vec3::X).unwrap();
        let cap = slab(&above, [2.0, depth], (&u, &v), &heights(1.0), "cap").unwrap();
        // Across x, the arc length is the integral of √(1 + (1 − x)²).
        let area = width * (2.0f64.sqrt() + 1.0f64.asinh());
        let out = assembly(&[&base, &cap], &counts, &[area]);
        let f = out.contacts[0].a.1;
        assert!(matches!(out.parts[0].face(f).surface, Surface::Nurbs(_)));
        close(measure::volume(&out.parts[0]), 28.0 / 3.0);
        close(measure::volume(&out.parts[1]), depth * 10.0 / 3.0);
        assembly(&[&cap, &base], &[counts[1], counts[0]], &[area]);
    }
}

#[test]
fn staggered_spline_patches_meet_over_what_they_share() {
    // Both roofs are z = 2 + x(2 − x)/2. The base covers x in [0,2] and
    // the cap [1/4,9/4], so neither spline covers the other's whole window.
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let heights = |a, b, c| [vec![a; 2], vec![b; 2], vec![c; 2]];
    let base = slab(
        &Frame::WORLD,
        [2.0, 2.0],
        (&u, &v),
        &heights(2.0, 3.0, 2.0),
        "base",
    )
    .unwrap();
    // The plane at the crown meets the same roof along a line alone.
    let tangent = block(&at(0.0, 0.0, 2.5), Vec3::new(2.0, 2.0, 1.0), "tangent").unwrap();
    for glue in GLUES {
        let out = imprint(&[&base, &tangent], glue).unwrap();
        assert!(out.contacts.is_empty());
    }
    let above = Frame::new(Vec3::new(0.25, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let cap = slab(
        &above,
        [2.0, 2.0],
        (&u, &v),
        &heights(1.78125, 1.03125, 2.28125),
        "cap",
    )
    .unwrap();
    // They meet over x in [1/4,2] and y in [0,2]: twice the integral of √(1 + (1 − x)²) there.
    let area = 15.0 / 16.0 + 2.0f64.ln() + 2.0f64.sqrt() + 1.0f64.asinh();
    assembly(&[&base, &cap], &[7, 7], &[area]);
    assembly(&[&cap, &base], &[7, 7], &[area]);
}

#[test]
fn two_slabs_meet_on_a_paraboloid() {
    // z = 2 + ((x − 1)² + (y − 1)²)/2 over [0,2]².
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let above = Frame::new(Vec3::new(0.0, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let make = |frame, sign, name| {
        let heights = [
            vec![2.0 + sign, 2.0, 2.0 + sign],
            vec![2.0, 2.0 - sign, 2.0],
            vec![2.0 + sign, 2.0, 2.0 + sign],
        ];
        slab(frame, [2.0; 2], (&knots, &knots), &heights, name).unwrap()
    };
    let a = make(&Frame::WORLD, 1.0, "base");
    let b = make(&above, -1.0, "cap");
    // Integral of √(1 + x² + y²) over [−1,1]².
    let area = 4.0 / 3.0 * (3.0f64.sqrt() + 4.0 * (0.5f64.sqrt()).asinh() - PI / 6.0);
    assembly(&[&a, &b], &[6, 6], &[area]);
}

#[test]
fn a_shared_outline_does_not_make_a_spline_recess_flat() {
    let lower = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "lower").unwrap();
    let above = Frame::new(Vec3::new(0.0, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let u = [0.0, 0.0, 0.0, 0.03, 0.06, 0.09, 0.12, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let mut heights = vec![vec![2.0; 3]; 7];
    heights[3][1] = 1.0;
    let cap = slab(&above, [2.0, 2.0], (&u, &v), &heights, "cap").unwrap();
    for parts in [[&lower, &cap], [&cap, &lower]] {
        for glue in GLUES {
            assert!(matches!(imprint(&parts, glue), Err(Error::Unsupported(_))));
        }
    }
}

#[test]
fn an_extruded_profile_leaves_a_gap_or_shares_material_in_one_short_stretch() {
    use springrep::{
        geom::NurbsCurve,
        math::Vec2,
        profile::{NamedSegment, Profile, Segment},
        sweep::extrude,
    };
    let base = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "base").unwrap();
    let xz = Frame::new(Vec3::new(0.0, 2.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    for height in [0.5, -0.5] {
        // Only the fourth basis function lifts the bottom off z = 2.
        // Its integral in x is 2(0.06 − 0.015)/3, and the extrusion is 2 deep.
        let knots = vec![0.0, 0.0, 0.0, 0.015, 0.03, 0.045, 0.06, 1.0, 1.0, 1.0];
        let ctrl = (0..7)
            .map(|i| {
                let z = if i == 3 { 2.0 + height } else { 2.0 };
                Vec3::new(knots[i + 1] + knots[i + 2], z, 0.0)
            })
            .collect();
        let curve = NurbsCurve::new(2, knots, ctrl, None).unwrap();
        let a = Vec2::new(0.0, 2.0);
        let b = Vec2::new(2.0, 2.0);
        let c = Vec2::new(2.0, 4.0);
        let d = Vec2::new(0.0, 4.0);
        let profile = Profile::outline(vec![
            NamedSegment::new(
                Segment::Nurbs {
                    curve,
                    reversed: false,
                },
                "bottom",
            ),
            NamedSegment::line(b, c, "right"),
            NamedSegment::line(c, d, "top"),
            NamedSegment::line(d, a, "left"),
        ]);
        let cap = extrude(&profile, &xz, 2.0, "cap").unwrap();
        close(measure::volume(&cap), 8.0 - 0.06 * height);
        for (parts, glue) in [[&base, &cap], [&cap, &base]]
            .into_iter()
            .flat_map(|p| GLUES.map(|g| (p, g)))
        {
            let err = imprint(&parts, glue).unwrap_err();
            if height > 0.0 {
                assert!(matches!(err, Error::Unsupported(_)), "{err}");
            } else {
                assert!(
                    matches!(&err, Error::InvalidInput(s) if s.contains("0 and 1")),
                    "{err}"
                );
            }
        }
    }
}

#[test]
fn a_weighted_patch_parts_from_a_plane_at_an_interior_knot() {
    use springrep::{edit::move_faces, geom::NurbsSurface};
    let base = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "base").unwrap();
    let above = Frame::new(Vec3::new(0.0, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let u = [0.0, 0.0, 0.02, 0.04, 0.06, 1.0, 1.0];
    let mut heights = vec![vec![2.0; 5]; 5];
    heights[2][2] = 1.99;
    let cap = slab(&above, [2.0; 2], (&u, &u), &heights, "cap").unwrap();
    let (f, spline) = cap
        .face_ids()
        .find_map(|f| match &cap.face(f).surface {
            Surface::Nurbs(s) => Some((f, s)),
            _ => None,
        })
        .unwrap();
    // With this small weight the samples inside the spans miss the 0.01 mm gap.
    let mut weights = vec![1.0; 25];
    weights[12] = 1e-5;
    let patch = NurbsSurface::new(
        (1, 1),
        (u.to_vec(), u.to_vec()),
        (5, 5),
        spline.control_points().to_vec(),
        Some(weights),
    )
    .unwrap();
    let cap = move_faces(&cap, &[(f, Surface::Nurbs(Box::new(patch)))].into()).unwrap();
    close(cap.face(f).surface.eval(0.04, 0.04).z, 2.01);
    for parts in [[&base, &cap], [&cap, &base]] {
        for glue in GLUES {
            assert!(matches!(imprint(&parts, glue), Err(Error::Unsupported(_))));
        }
    }
}

/// A quarter turn of the cylinder of radius `r` about z from the angle `start`, over heights
/// `-h/2..h/2`: along u one rational quadratic arc, its middle control point where the arc's end
/// tangents meet and weighted `1/√2`, and a line along v, as a cylinder converted to a spline is
/// written.
fn spline_quarter(r: f64, h: f64, start: f64) -> Surface {
    use springrep::{geom::NurbsSurface, math::Point3};
    let rows = [
        (r, start, 1.0),
        (r * 2f64.sqrt(), start + PI / 4.0, 0.5f64.sqrt()),
        (r, start + PI / 2.0, 1.0),
    ];
    let ctrl = rows
        .iter()
        .flat_map(|&(reach, angle, _)| {
            [-h / 2.0, h / 2.0].map(|z| Point3::new(reach * angle.cos(), reach * angle.sin(), z))
        })
        .collect();
    let weights = rows.iter().flat_map(|&(_, _, w)| [w, w]).collect();
    let knots = (
        vec![0.0, 0.0, 0.0, PI / 2.0, PI / 2.0, PI / 2.0],
        vec![0.0, 0.0, h, h],
    );
    let s = NurbsSurface::new((2, 1), knots, (3, 2), ctrl, Some(weights)).unwrap();
    Surface::Nurbs(Box::new(s))
}

#[test]
fn spline_quarter_turns_of_one_cylinder_from_other_angles_meet_where_they_overlap() {
    // A quarter cylinder of radius 5 from 0 to 90 degrees, and a quarter shell from 5 to 7 from 45
    // to 135, both 10 high: they meet on the cylinder of radius 5 from 45 to 90 degrees. With the
    // faces on that cylinder written as rational spline arcs, each from its own angle, the two
    // splines' parameters follow each other by a Möbius map, not an affine one.
    use springrep::math::Vec2;
    let (r, t, h) = (5.0, 2.0, 10.0);
    let polar = |reach: f64, angle: f64| Vec2::new(reach * angle.cos(), reach * angle.sin());
    let frame = Frame::new(Vec3::new(0.0, 0.0, -h / 2.0), Vec3::Z, Vec3::X).unwrap();
    let core = Profile::outline(vec![
        NamedSegment::line(Vec2::new(0.0, 0.0), polar(r, 0.0), "start"),
        NamedSegment::arc(Vec2::new(0.0, 0.0), r, 0.0, PI / 2.0, "round"),
        NamedSegment::line(polar(r, PI / 2.0), Vec2::new(0.0, 0.0), "end"),
    ]);
    let (q, three_q) = (PI / 4.0, 3.0 * PI / 4.0);
    let shell = Profile::outline(vec![
        NamedSegment::line(polar(r, q), polar(r + t, q), "start"),
        NamedSegment::arc(Vec2::new(0.0, 0.0), r + t, q, PI / 2.0, "outer"),
        NamedSegment::line(polar(r + t, three_q), polar(r, three_q), "end"),
        NamedSegment::arc(Vec2::new(0.0, 0.0), r, three_q, -PI / 2.0, "inner"),
    ]);
    // Each solid with its face on the cylinder of radius `r` put on the spline quarter turn from
    // `start`, the same cylinder.
    let on_spline = |profile: &Profile, start: f64, name: &str| {
        let b = extrude(profile, &frame, h, name).unwrap();
        let f = b
            .face_ids()
            .find(|&f| matches!(&b.face(f).surface, Surface::Cylinder(c) if (c.radius - r).abs() < 1e-12))
            .unwrap();
        springrep::edit::move_faces(&b, &[(f, spline_quarter(r, h, start))].into()).unwrap()
    };
    let core = on_spline(&core, 0.0, "core");
    let shell = on_spline(&shell, q, "shell");
    close(measure::volume(&core), PI * r * r * h / 4.0);
    close(
        measure::volume(&shell),
        PI * ((r + t) * (r + t) - r * r) * h / 4.0,
    );
    // One contact, over the quarter of the turn they share: r·(π/4)·h. The shell's two pieces
    // of its face on the cylinder are not unified again: its contact piece takes the core's
    // spline, another form of the same cylinder.
    let area = r * q * h;
    for (parts, counts) in [([&core, &shell], [6, 7]), ([&shell, &core], [7, 6])] {
        for glue in [Glue::Off, Glue::Partial] {
            let out = imprint(&parts, glue).unwrap();
            for (k, b) in out.parts.iter().enumerate() {
                assert_eq!(b.face_count(), counts[k]);
                assert_eq!(out.sources[k].len(), counts[k]);
                assert!(check::check(b).is_empty());
                close(measure::volume(b), measure::volume(parts[k]));
            }
            let [c] = &out.contacts[..] else {
                panic!("{:?}", out.contacts)
            };
            close(measure::face_area(&out.parts[c.a.0], c.a.1), area);
            close(measure::face_area(&out.parts[c.b.0], c.b.1), area);
        }
        // Neither face meets the other whole.
        let out = imprint(&parts, Glue::Full).unwrap();
        assert!(out.contacts.is_empty());
    }
}

#[test]
fn roofs_that_part_past_a_knot_are_refused() {
    // The base follows z = 2 + x(2 − x)/2 up to its knot at x = 1 and bends down after it: with
    // x = 2u its coefficients are the blossom 2 + (s + t) − 2st at the knot pairs, 2, 5/2, 5/2,
    // 2, and the last, whose basis function lives on the second span alone, is lowered to 3/2.
    // The cap is the parabola itself over x in [1/4, 9/4], as in the staggered patches above:
    // the two lie on each other over x in [1/4, 1] and apart over (1, 2].
    let u = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let rows = |c: [f64; 4]| c.map(|h| vec![h; 2]).to_vec();
    let base = slab(
        &Frame::WORLD,
        [2.0, 2.0],
        (&u, &v),
        &rows([2.0, 2.5, 2.5, 1.5]),
        "base",
    )
    .unwrap();
    let whole = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let above = Frame::new(Vec3::new(0.25, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let heights = [1.78125, 1.03125, 2.28125].map(|h| vec![h; 2]);
    let cap = slab(&above, [2.0, 2.0], (&whole, &v), &heights, "cap").unwrap();
    for parts in [[&base, &cap], [&cap, &base]] {
        for glue in [Glue::Off, Glue::Partial] {
            let err = imprint(&parts, glue).unwrap_err();
            assert!(
                matches!(&err, Error::Unsupported(s) if s.contains("apart elsewhere")),
                "{err}"
            );
        }
    }
}

#[test]
fn one_roof_with_other_knots_and_turned_parameters_meets_itself() {
    // The roof z = 2 + x(2 − x)/2 of the staggered patches above, but the cap from above has
    // its parameters swapped (u along y, v along x), u scaled to run over [0,4], and a knot
    // inside v that the base has not. Its heights from z = 4 are h(t) = 2 − X + X²/2 at
    // X = 1/4 + t, which as a quadratic B-spline has the blossom of h at each pair of knots
    // for its coefficients.
    let u = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 1.0, 1.0];
    let heights = |a, b, c| [vec![a; 2], vec![b; 2], vec![c; 2]];
    let base = slab(
        &Frame::WORLD,
        [2.0, 2.0],
        (&u, &v),
        &heights(2.0, 3.0, 2.0),
        "base",
    )
    .unwrap();
    let blossom = |s: f64, t: f64| 1.78125 - 0.75 * (s + t) / 2.0 + 0.5 * s * t;
    let across = [0.0, 0.0, 4.0, 4.0];
    let along = [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0];
    let row: Vec<f64> = (0..4)
        .map(|j| blossom(along[j + 1], along[j + 2]))
        .collect();
    let swapped = Frame::new(Vec3::new(0.25, 0.0, 4.0), -Vec3::Z, Vec3::Y).unwrap();
    let cap = slab(
        &swapped,
        [0.5, 1.0],
        (&across, &along),
        &[row.clone(), row],
        "cap",
    )
    .unwrap();
    let area = 15.0 / 16.0 + 2.0f64.ln() + 2.0f64.sqrt() + 1.0f64.asinh();
    assembly(&[&base, &cap], &[7, 7], &[area]);
    assembly(&[&cap, &base], &[7, 7], &[area]);
}

#[test]
fn a_flat_spline_roof_lies_on_a_block_top() {
    // A spline that is a plane, with knots inside, under a block's planar top: the two are
    // different surfaces, and the contact is proven by bounding the spline's patches.
    let lower = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "lower").unwrap();
    let above = Frame::new(Vec3::new(0.0, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let u = [0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0];
    let v = [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let cap = slab(&above, [2.0, 2.0], (&u, &v), &vec![vec![2.0; 4]; 5], "cap").unwrap();
    assembly(&[&lower, &cap], &[6, 6], &[4.0]);
    assembly(&[&cap, &lower], &[6, 6], &[4.0]);
}

#[test]
fn a_bump_between_every_sample_is_not_a_contact() {
    // The cap's underside is z = 2 + D(u)·4v(1 − v) over the block's top, at x = 2u and
    // y = 2 − 2v, with D of degree 15 the product of (u − r) over the roots r: both ends, and
    // 13 of the 16 parameters k/17 inside the span. Its heights from z = 4 are its Bernstein
    // coefficients, D's times 4v(1 − v)'s, which are 0, 2, 0.
    //
    // A contact was checked at samples alone before: the plane's side not at all, and the
    // spline's at degree + 1 parameters inside each span, here k/17 across u and j/4 across v.
    // D is zero at 13 of them and scaled to 0.4 of the tolerance at the other three, so every
    // sample lies on the block's top. A polynomial held that small at those parameters still
    // swings out between them, most near the ends: past the first sample it rises to more than
    // ten times the tolerance.
    let lower = block(&Frame::WORLD, Vec3::new(2.0, 2.0, 2.0), "lower").unwrap();
    let above = Frame::new(Vec3::new(0.0, 2.0, 4.0), -Vec3::Z, Vec3::X).unwrap();
    let free = [5, 9, 11];
    let roots: Vec<f64> = [0.0, 1.0]
        .into_iter()
        .chain(
            (1..17)
                .filter(|k| !free.contains(k))
                .map(|k| k as f64 / 17.0),
        )
        .collect();
    let binomial =
        |n: usize, k: usize| (0..k).fold(1.0, |b, i| b * (n - i) as f64 / (i + 1) as f64);
    // The product in Bernstein form, one factor (u − r) = −r·(1 − u) + (1 − r)·u at a time.
    let mut d = vec![1.0];
    for &r in &roots {
        let n = d.len() - 1;
        d = (0..=n + 1)
            .map(|i| {
                let left = if i <= n {
                    d[i] * -r * binomial(n, i)
                } else {
                    0.0
                };
                let right = if i >= 1 {
                    d[i - 1] * (1.0 - r) * binomial(n, i - 1)
                } else {
                    0.0
                };
                (left + right) / binomial(n + 1, i)
            })
            .collect();
    }
    let value = |u: f64| roots.iter().map(|r| u - r).product::<f64>();
    let small = free
        .iter()
        .map(|&k| value(k as f64 / 17.0).abs())
        .fold(0.0, f64::max);
    let scale = 0.4e-7 / small;
    let heights: Vec<Vec<f64>> = d
        .iter()
        .map(|&c| vec![2.0, 2.0 - 2.0 * scale * c, 2.0])
        .collect();
    let knots_u: Vec<f64> = [0.0; 16].into_iter().chain([1.0; 16]).collect();
    let knots_v = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let cap = slab(&above, [2.0, 2.0], (&knots_u, &knots_v), &heights, "cap").unwrap();
    let under = cap
        .face_ids()
        .find_map(|f| match &cap.face(f).surface {
            s @ Surface::Nurbs(_) => Some(s.clone()),
            _ => None,
        })
        .unwrap();
    let lift = |u: f64, v: f64| under.eval(u, v).z - 2.0;
    for k in 1..17 {
        for j in 1..4 {
            assert!(lift(k as f64 / 17.0, j as f64 / 4.0).abs() <= 0.5e-7);
        }
    }
    let peak = (1..100)
        .map(|k| lift(k as f64 / 1700.0, 0.5).abs())
        .fold(0.0, f64::max);
    assert!(peak > 1e-6, "{peak}");
    for parts in [[&lower, &cap], [&cap, &lower]] {
        // The test for shared material finds where the roof dips into the block.
        assert!(imprint(&parts, Glue::Off).is_err());
        // Promised none, the contact is refused: a point of the roof is proven off the plane,
        // inside the block or above it.
        for glue in [Glue::Partial, Glue::Full] {
            let err = imprint(&parts, glue).unwrap_err();
            assert!(
                matches!(&err, Error::InvalidInput(s) if s.contains("0 and 1"))
                    || matches!(&err, Error::Unsupported(s) if s.contains("disagree")),
                "{err}"
            );
        }
    }
}

#[test]
fn a_diamond_whose_corners_touch_the_outline_cuts_off_four_corners() {
    let side = 5.0 * 2.0f64.sqrt();
    let frame = Frame::new(Vec3::new(5.0, 0.0, 10.0), Vec3::Z, Vec3::new(1.0, 1.0, 0.0)).unwrap();
    let diamond = block(&frame, Vec3::new(side, side, 5.0), "diamond").unwrap();
    assembly(&[&base(), &diamond], &[10, 6], &[50.0]);
}

#[test]
fn the_edge_between_three_parts_is_split_everywhere_a_fourth_part_reaches_it() {
    let (a, b) = (
        base(),
        block(&at(0.0, 0.0, 10.0), Vec3::new(5.0, 10.0, 5.0), "left").unwrap(),
    );
    let right = |y, h| block(&at(5.0, y, 10.0), Vec3::new(5.0, h, 5.0), "right").unwrap();
    assembly(&[&a, &b, &right(0.0, 10.0)], &[7, 6, 6], &[50.0; 3]);

    let out = assembly(
        &[&a, &b, &right(0.0, 4.0), &right(4.0, 6.0)],
        &[8, 7, 6, 6],
        &[20.0, 20.0, 25.0, 30.0, 30.0, 50.0],
    );
    let edges = |i, j| {
        &out.contacts
            .iter()
            .find(|c| (c.a.0, c.b.0) == (i, j))
            .unwrap()
            .edges
    };
    assert_eq!(edges(0, 1).len(), 5);
    for k in [2, 3] {
        // The same local edge id occurs in both contacts of each of the three parts.
        assert!(edges(0, 1).iter().any(|&(e, f)| {
            edges(0, k)
                .iter()
                .any(|&(a, g)| a == e && edges(1, k).contains(&(f, g)))
        }));
    }
}

#[test]
fn the_joint_of_two_blocks_crosses_the_joint_of_the_two_above() {
    // None of the four inputs has the vertex in the middle of the stack.
    let below = |x| block(&at(x, 0.0, 0.0), Vec3::new(5.0, 10.0, 10.0), "below").unwrap();
    let above = |y| block(&at(0.0, y, 10.0), Vec3::new(10.0, 5.0, 10.0), "above").unwrap();
    assembly(
        &[&below(0.0), &below(5.0), &above(0.0), &above(5.0)],
        &[7; 4],
        &[25.0, 25.0, 25.0, 25.0, 100.0, 100.0],
    );
}

#[test]
fn a_gap_an_edge_a_point_and_a_tangent_rod_leave_the_parts_alone() {
    let a = base();
    let size = Vec3::new(5.0, 5.0, 5.0);
    let edge = block(&at(10.0, 2.0, 10.0), size, "edge").unwrap();
    let corner = block(&at(10.0, 10.0, 10.0), size, "corner").unwrap();
    let frame = Frame::from_axis(Vec3::new(2.0, 5.0, 12.0), Vec3::X).unwrap();
    let rod = cylinder(&frame, 2.0, 6.0, "rod").unwrap();
    for (b, glue) in [&seat(11.0), &edge, &corner, &rod]
        .into_iter()
        .flat_map(|b| GLUES.map(|g| (b, g)))
    {
        let out = imprint(&[&a, b], glue).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(&out.parts[0], &a);
        assert_eq!(&out.parts[1], b);
    }
    let out = assembly(&[&a, &edge, &seat(10.0)], &[7, 6, 6], &[25.0]);
    assert_eq!(out.parts[0].edge_ids().count(), 16);
    assert_eq!(out.parts[1], edge);

    // A corner of a third part just touches the middle of a contact edge.
    let top = block(&at(0.0, 0.0, 10.0), Vec3::new(10.0, 10.0, 10.0), "top").unwrap();
    let turned = Frame::new(Vec3::new(10.0, 5.0, 10.0), Vec3::Z, Vec3::X - Vec3::Y).unwrap();
    let tip = block(&turned, size, "tip").unwrap();
    let out = assembly(&[&a, &top, &tip], &[6, 6, 6], &[100.0]);
    assert_eq!(out.contacts[0].edges.len(), 4);
}

#[test]
fn shared_material_names_the_pair_even_when_one_is_buried() {
    let far = seat(100.0);
    for b in [seat(9.0), seat(2.5), base()] {
        let e = imprint(&[&far, &base(), &b], Glue::Off).unwrap_err();
        assert!(matches!(e, Error::InvalidInput(m) if m.contains("1 and 2")));
    }
}

#[test]
fn a_part_fitting_a_void_meets_its_six_faces_but_shares_no_material() {
    let insert = seat(2.5);
    let host = difference(&base(), &insert).unwrap();
    let far = seat(100.0);
    let out = assembly(&[&far, &host, &insert], &[6, 12, 6], &[25.0; 6]);
    assert_eq!(out.parts[0], far);
    assert!(out.contacts.iter().all(|c| (c.a.0, c.b.0) == (1, 2)));
    close(measure::volume(&out.parts[1]), 875.0);
}

#[test]
fn full_glue_pairs_only_faces_that_meet_whole() {
    let a = base();
    let half = |x| block(&at(x, 0.0, 10.0), Vec3::new(5.0, 10.0, 5.0), "half").unwrap();
    let (left, right) = (half(0.0), half(5.0));
    let out = imprint(&[&a, &left, &right], Glue::Full).unwrap();
    // The two halves meet whole. Each meets the base over only part of its top.
    assert_eq!(out.contacts.len(), 1);
    assert_eq!((out.contacts[0].a.0, out.contacts[0].b.0), (1, 2));
    assert_eq!(out.contacts[0].edges.len(), 4);
    close(measure::face_area(&out.parts[1], out.contacts[0].a.1), 50.0);
    assert_eq!(out.parts[0], a);

    for b in [seat(10.0), half(5.0)] {
        let out = imprint(&[&a, &b], Glue::Full).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(out.parts, [a.clone(), b]);
    }

    // A shaft fits the whole bore of a sleeve, or runs on past both ends of it.
    let sleeve = sleeve();
    let fits = cylinder(&at(0.0, 0.0, 5.0), 3.0, 10.0, "shaft").unwrap();
    let out = imprint(&[&fits, &sleeve], Glue::Full).unwrap();
    assert_eq!(out.contacts.len(), 1);
    close(
        measure::face_area(&out.parts[0], out.contacts[0].a.1),
        60.0 * PI,
    );
    let long = cylinder(&Frame::WORLD, 3.0, 20.0, "shaft").unwrap();
    let out = imprint(&[&long, &sleeve], Glue::Full).unwrap();
    assert!(out.contacts.is_empty());
    assert_eq!(out.parts, [long, sleeve]);
}

#[test]
fn full_glue_splits_a_contact_edge_where_its_mate_has_a_vertex() {
    // A wedge off the front of the base for x ≥ 5, below the plane y + z = 10, leaves its top
    // whole with a vertex halfway along the front edge.
    let mut wedge = block(&at(5.0, -30.0, -20.0), Vec3::new(10.0, 60.0, 30.0), "wedge").unwrap();
    wedge.transform(&Transform::rotation(Vec3::Z * 10.0, Vec3::X, -PI / 4.0));
    let notched = difference(&base(), &wedge).unwrap();
    close(measure::volume(&notched), 750.0);
    let top = block(&at(0.0, 0.0, 10.0), Vec3::new(10.0, 10.0, 10.0), "top").unwrap();
    let out = assembly(&[&notched, &top], &[8, 6], &[100.0]);
    let full = whole(&[&notched, &top], &out);
    assert_eq!(full.contacts[0].edges.len(), 5);
    assert_eq!(full.parts[0].edge_ids().count(), notched.edge_ids().count());
    assert_eq!(full.parts[1].edge_ids().count(), 13);
}

#[test]
fn a_false_promise_is_no_contact_or_an_error() {
    // A seat sunk into the base lies on none of its faces.
    let (a, b) = (base(), seat(9.0));
    for glue in [Glue::Partial, Glue::Full] {
        let out = imprint(&[&a, &b], glue).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(out.parts, [a.clone(), b.clone()]);
    }

    // Two blocks that share material stand on the same part of the base's top, which then
    // has two mates. Neither covers the whole top, so full glue pairs none of them.
    let wide = |x, w| block(&at(x, 0.0, 10.0), Vec3::new(w, 10.0, 5.0), "wide").unwrap();
    let (p, q) = (wide(0.0, 6.0), wide(4.0, 6.0));
    for parts in [[&a, &p, &q], [&p, &q, &a]] {
        let err = imprint(&parts, Glue::Partial).unwrap_err();
        assert!(matches!(err, Error::Numerical(_)), "{err}");
        let out = imprint(&parts, Glue::Full).unwrap();
        assert!(out.contacts.is_empty());
        assert_eq!(out.parts, parts.map(Brep::clone));
    }
    let p = wide(0.0, 10.0);
    for (parts, glue) in [[&a, &p, &p], [&p, &p, &a]]
        .into_iter()
        .flat_map(|p| [Glue::Partial, Glue::Full].map(|g| (p, g)))
    {
        let err = imprint(&parts, glue).unwrap_err();
        assert!(matches!(err, Error::Numerical(_)), "{err}");
    }
}

/// The quadratic B-spline whose parameter runs with the sketch coordinate `t` and whose other
/// coordinate is the polynomial `c0 + c1·t + c2·t²`, over `knots`: each control point the
/// blossom of that pair at the knots it rests on, `place(value, t)` putting it in the sketch.
fn quadratic(knots: &[f64], c: [f64; 3], place: impl Fn(f64, f64) -> Vec3) -> BSpline {
    let n = knots.len() - 3;
    let ctrl = (0..n)
        .map(|i| {
            let (s, t) = (knots[i + 1], knots[i + 2]);
            place(c[0] + c[1] * (s + t) / 2.0 + c[2] * s * t, (s + t) / 2.0)
        })
        .collect();
    BSpline::new(2, knots.to_vec(), ctrl).unwrap()
}

fn spline(curve: BSpline, name: &str) -> NamedSegment {
    NamedSegment::new(
        Segment::Spline {
            curve,
            reversed: false,
        },
        name,
    )
}

fn p2(x: f64, y: f64) -> springrep::math::Vec2 {
    springrep::math::Vec2::new(x, y)
}

/// The radius `f(y) = 2 + y − y²/4` of the turned profiles below, at height `y`.
fn radius(y: f64) -> f64 {
    2.0 + y - y * y / 4.0
}

/// Two parts turned about the y axis of the sketch: one inside the profile `x = f(y)` for `y`
/// over `lower`, written with a knot at its middle, turned through `turns.0` from the sketch;
/// one outside it over `upper`, one Bézier piece, turned through `turns.1` and then on by
/// `turns.2`.
fn turned_pair(lower: (f64, f64), upper: (f64, f64), turns: (f64, f64, f64)) -> (Brep, Brep) {
    let f = [2.0, 1.0, -0.25];
    let place = |x: f64, y: f64| Vec3::new(x, y, 0.0);
    let (a0, a1) = lower;
    let (b0, b1) = upper;
    let mid = 0.5 * (a0 + a1);
    let inner = quadratic(&[a0, a0, a0, mid, a1, a1, a1], f, place);
    let outer = quadratic(&[b0, b0, b0, b1, b1, b1], f, place);
    let a = Profile::outline(vec![
        NamedSegment::line(p2(1.0, a0), p2(radius(a0), a0), "a0"),
        spline(inner, "a1"),
        NamedSegment::line(p2(radius(a1), a1), p2(1.0, a1), "a2"),
        NamedSegment::line(p2(1.0, a1), p2(1.0, a0), "a3"),
    ]);
    let b = Profile::outline(vec![
        spline(outer, "b0"),
        NamedSegment::line(p2(radius(b1), b1), p2(6.0, b1), "b1"),
        NamedSegment::line(p2(6.0, b1), p2(6.0, b0), "b2"),
        NamedSegment::line(p2(6.0, b0), p2(radius(b0), b0), "b3"),
    ]);
    let inside = revolve(&a, &Frame::WORLD, Vec3::ZERO, Vec3::Y, turns.0, "inside").unwrap();
    let mut outside = revolve(&b, &Frame::WORLD, Vec3::ZERO, Vec3::Y, turns.1, "outside").unwrap();
    outside.transform(&Transform::rotation(Vec3::ZERO, Vec3::Y, turns.2));
    (inside, outside)
}

/// `∫ f(y)·√(1 + f′(y)²) dy` from `y0` to `y1` for the profile [`radius`]: with `s = f′ =
/// 1 − y/2`, `f = 3 − s²` and `dy = −2 ds`, it is `2·∫ (3 − s²)·√(1 + s²) ds` from `s1` to `s0`,
/// whose antiderivative is `3·(s·√(1+s²) + asinh s)/2 − (s·(2s² + 1)·√(1+s²) − asinh s)/8`.
fn turned_length(y0: f64, y1: f64) -> f64 {
    let g = |s: f64| {
        let r = (1.0 + s * s).sqrt();
        1.5 * (s * r + s.asinh()) - (s * (2.0 * s * s + 1.0) * r - s.asinh()) / 8.0
    };
    2.0 * (g(1.0 - y0 / 2.0) - g(1.0 - y1 / 2.0))
}

#[test]
fn turned_spline_profiles_meet_over_staggered_turns_and_windows() {
    // One profile, written with a knot inside by one part and as one Bézier piece by the other,
    // each part turned through three quarters, the outer one a quarter on: they meet over the
    // half turn both cover, and the surface there has area π·∫ f·√(1 + f′²) dy.
    let (inside, outside) = turned_pair((0.0, 3.0), (0.0, 3.0), (1.5 * PI, 1.5 * PI, 0.5 * PI));
    let area = PI * turned_length(0.0, 3.0);
    assembly(&[&inside, &outside], &[7, 7], &[area]);
    assembly(&[&outside, &inside], &[7, 7], &[area]);
    // Whole turns, the profiles' windows staggered: they meet where both run, y in [1, 3], in
    // two pieces either side of the turned seam.
    let (inside, outside) = turned_pair((0.0, 3.0), (1.0, 4.0), (2.0 * PI, 2.0 * PI, 0.5));
    let parts = [&inside, &outside];
    let out = imprint(&parts, Glue::Partial).unwrap();
    let got: f64 = verify(&parts, &out, Glue::Partial).iter().sum();
    close(got, 2.0 * PI * turned_length(1.0, 3.0));
}

#[test]
fn extruded_spline_profiles_meet_with_offset_windows() {
    // Below the parabola y = x(2 − x)/2 over x in [0, 2], with a knot at its middle, extruded
    // from z = 0 to 3; above it over x in [1/2, 5/2], one Bézier piece, from z = 1 to 4. They
    // meet over x in [1/2, 2] and z in [1, 3]: twice the arc length ∫ √(1 + s²) ds over s = 1 − x
    // from −1 to 1/2, with ∫ √(1 + s²) ds = (s·√(1 + s²) + asinh s)/2.
    let g = [0.0, 1.0, -0.5];
    let gy = |x: f64| g[0] + g[1] * x + g[2] * x * x;
    let flat = |y: f64, x: f64| Vec3::new(x, y, 0.0);
    let below = Profile::outline(vec![
        spline(
            quadratic(&[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0], g, flat),
            "a0",
        ),
        NamedSegment::line(p2(2.0, 0.0), p2(0.0, 0.0), "a1"),
    ]);
    let above = Profile::outline(vec![
        spline(quadratic(&[0.5, 0.5, 0.5, 2.5, 2.5, 2.5], g, flat), "b0"),
        NamedSegment::line(p2(2.5, gy(2.5)), p2(2.5, 2.0), "b1"),
        NamedSegment::line(p2(2.5, 2.0), p2(0.5, 2.0), "b2"),
        NamedSegment::line(p2(0.5, 2.0), p2(0.5, gy(0.5)), "b3"),
    ]);
    let low = extrude(&below, &Frame::WORLD, 3.0, "low").unwrap();
    let mut high = extrude(&above, &Frame::WORLD, 3.0, "high").unwrap();
    high.transform(&Transform::translation(Vec3::Z));
    let half = |s: f64| (s * (1.0 + s * s).sqrt() + s.asinh()) / 2.0;
    let area = 2.0 * (half(0.5) + half(1.0));
    assembly(&[&low, &high], &[5, 7], &[area]);
    assembly(&[&high, &low], &[7, 5], &[area]);
}

#[test]
fn turned_splines_lie_on_a_cone_and_a_torus() {
    // A straight spline from (3, 0) to (1, 2) in a plane through the z axis, turned a whole
    // turn about it, fits round a cone of radii 3 and 1 and height 2: they meet on the cone's
    // side, of area π·(3 + 1)·√8.
    let side = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let straight = BSpline::new(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![
            Vec3::new(3.0, 0.0, 0.0),
            Vec3::new(2.0, 1.0, 0.0),
            Vec3::new(1.0, 2.0, 0.0),
        ],
    )
    .unwrap();
    let shell = Profile::outline(vec![
        spline(straight, "s0"),
        NamedSegment::line(p2(1.0, 2.0), p2(4.0, 2.0), "s1"),
        NamedSegment::line(p2(4.0, 2.0), p2(4.0, 0.0), "s2"),
        NamedSegment::line(p2(4.0, 0.0), p2(3.0, 0.0), "s3"),
    ]);
    let shell = revolve(&shell, &side, Vec3::ZERO, Vec3::Z, 2.0 * PI, "shell").unwrap();
    let core = cone(&Frame::WORLD, 3.0, 1.0, 2.0, "core").unwrap();
    let area = PI * 4.0 * 8.0f64.sqrt();
    assembly(&[&core, &shell], &[3, 4], &[area]);
    assembly(&[&shell, &core], &[4, 3], &[area]);
    // A rational quarter circle, weights 1, √2/2, 1, from the inner equator of a torus of radii
    // 5 and 1 down to its bottom, turned a whole turn: it cradles that quarter of the tube, of
    // area ∫ 2π·(5 + cos φ) dφ over φ from π to 3π/2, 5π² − 2π.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let quarter = Segment::Bezier {
        ctrl: vec![p2(4.0, 0.0), p2(4.0, -1.0), p2(5.0, -1.0)],
        weights: vec![1.0, w, 1.0],
    };
    let cradle = Profile::outline(vec![
        NamedSegment::new(quarter, "c0"),
        NamedSegment::line(p2(5.0, -1.0), p2(5.0, -2.0), "c1"),
        NamedSegment::line(p2(5.0, -2.0), p2(3.0, -2.0), "c2"),
        NamedSegment::line(p2(3.0, -2.0), p2(3.0, 0.0), "c3"),
        NamedSegment::line(p2(3.0, 0.0), p2(4.0, 0.0), "c4"),
    ]);
    let cradle = revolve(&cradle, &side, Vec3::ZERO, Vec3::Z, 2.0 * PI, "cradle").unwrap();
    let ring = torus(&Frame::WORLD, 5.0, 1.0, "ring").unwrap();
    let area = 5.0 * PI * PI - 2.0 * PI;
    // Only the torus first: the other way the torus's piece takes the turned surface, and the
    // torus's pieces no longer join into one face when unified, which [`verify`] asks of them.
    assembly(&[&ring, &cradle], &[3, 5], &[area]);
}
