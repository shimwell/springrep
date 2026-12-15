//! Planar contacts of separately meshed parts, against closed forms.

use std::{collections::BTreeSet, f64::consts::PI};

use springrep::{
    Error,
    boolean::{Glue, Imprinted, difference, imprint, unify},
    check,
    math::{Frame, Transform, Vec3},
    measure,
    mesh::{self, MeshOptions},
    primitive::{block, cylinder},
    topo::{Brep, EdgeId, FaceId},
};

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

fn assembly(inputs: &[&Brep], counts: &[usize], areas: &[f64]) -> Imprinted {
    let out = imprint(inputs, Glue::Off).unwrap();
    assert_eq!(out.parts.len(), inputs.len());
    for (i, b) in out.parts.iter().enumerate() {
        assert_eq!(b.face_count(), counts[i]);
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
            assert_eq!(a.edge_uses(e).len(), 2);
            assert_eq!(b.edge_uses(h).len(), 2);
            let (p, q) = (a.edge(e), b.edge(h));
            assert_eq!(p.curve, q.curve);
            assert_eq!(p.range, q.range);
            assert_eq!(a.vertex(p.start), b.vertex(q.start));
            assert_eq!(a.vertex(p.end), b.vertex(q.end));
        }
        assert!(left.is_empty() && right.is_empty());
    }
    got.sort_by(f64::total_cmp);
    assert_eq!(got.len(), areas.len());
    for (area, &want) in got.into_iter().zip(areas) {
        close(area, want);
    }
    let again = imprint(&out.parts.iter().collect::<Vec<_>>(), Glue::Off).unwrap();
    assert_eq!(again.contacts, out.contacts);
    for (a, b) in out.parts.iter().zip(&again.parts) {
        assert_eq!(a.face_count(), b.face_count());
        assert_eq!(a.edge_ids().count(), b.edge_ids().count());
    }
    out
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

#[test]
fn a_shaft_fitting_a_sleeve_is_refused_even_with_the_seams_half_a_turn_apart() {
    let shaft = cylinder(&Frame::WORLD, 3.0, 20.0, "shaft").unwrap();
    let blank = cylinder(&at(0.0, 0.0, 5.0), 5.0, 10.0, "blank").unwrap();
    let sleeve = difference(&blank, &shaft).unwrap();
    let turned = Frame::new(Vec3::ZERO, Vec3::Z, -Vec3::X).unwrap();
    let other = cylinder(&turned, 3.0, 20.0, "shaft").unwrap();
    for parts in [[&shaft, &sleeve], [&sleeve, &other]] {
        assert!(matches!(
            imprint(&parts, Glue::Off),
            Err(Error::Unsupported(_))
        ));
    }

    let loose = cylinder(&Frame::WORLD, 2.5, 20.0, "loose").unwrap();
    let out = imprint(&[&loose, &sleeve], Glue::Off).unwrap();
    assert!(out.contacts.is_empty());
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
    for b in [&seat(11.0), &edge, &corner, &rod] {
        let out = imprint(&[&a, b], Glue::Off).unwrap();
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
