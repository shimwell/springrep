use std::f64::consts::{PI, TAU};

use super::*;
use crate::measure;

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The xz plane through the point 10 mm out along x, its normal along y: a meridian of the z axis.
fn meridian() -> Frame {
    Frame::new(Vec3::new(10.0, 0.0, 0.0), Vec3::Y, -Vec3::X).unwrap()
}

fn about_z(pitch: f64, sign: f64) -> Helix {
    Helix {
        origin: Vec3::ZERO,
        axis: Vec3::Z,
        rise: pitch / TAU,
        sign,
    }
}

#[test]
fn a_pipe_just_past_a_whole_turn_keeps_the_full_rise() {
    let screw = about_z(1., 1.);
    let tangent = Vec3::new(0., 1., screw.rise);
    let start = Frame::new(Vec3::X, tangent, Vec3::X).unwrap();
    let disk = Profile::circle(Vec2::ZERO, 0.2);
    for turns in [1.000000002, 4.000000004] {
        let angle = turns * TAU;
        let pipe = helix(&disk, &start, &screw, angle, "pipe").unwrap();
        let length = angle * tangent.norm();
        assert!(rel(measure::volume(&pipe), PI * 0.01 * length) < 1e-10);
        assert!(rel(measure::area(&pipe), TAU * 0.1 * (length + 0.1)) < 1e-10);
    }
}

#[test]
fn a_thin_pipe_holds_its_section_times_its_length() {
    let screw = about_z(5., 1.);
    let tangent = Vec3::new(0., 10., screw.rise);
    let start = Frame::new(Vec3::X * 10., tangent, Vec3::X).unwrap();
    for r in [1.2460608401879114e-6, 2e-6, 1e-5] {
        let p = Profile::circle(Vec2::ZERO, 2. * r);
        let b = helix(&p, &start, &screw, 3. * TAU, "pipe").unwrap();
        let want = PI * r * r * 3. * TAU * tangent.norm();
        let err = rel(measure::volume(&b), want);
        assert!(err < 1e-6, "radius {r}, relative error {err:e}");
    }
}

// A meridian section screwed about an axis sweeps the volume it would turned the same angle
// (Pappus): area · angle · centroid radius. A 2 mm circle 10 mm out, a quarter turn rising 2 mm:
// π · π/2 · 10, from 1 mm below the start plane to 1 mm over the rise.
#[test]
fn a_circle_screwed_a_quarter_turn_holds_pappus_volume() {
    let p = Profile::circle(Vec2::ZERO, 2.0);
    let b = helix(&p, &meridian(), &about_z(8.0, 1.0), PI / 2.0, "coil").unwrap();
    assert_eq!(b.face_count(), 3);
    assert!(rel(measure::volume(&b), 5.0 * PI * PI) < 1e-9);
    let bb = measure::bbox(&b);
    assert!((bb.min.z + 1.0).abs() < 1e-6 && (bb.max.z - 3.0).abs() < 1e-6);
    let names = b.name_counts();
    assert_eq!(names["coil.start"], 1);
    assert_eq!(names["coil.end"], 1);
}

// A 2 × 2 mm square, its centre 10 mm out, a quarter turn left-handed: 4 · π/2 · 10. Each side
// is its own face.
#[test]
fn a_profile_drawn_on_a_frame_at_the_axis_is_screwed() {
    // The circle above, its frame's origin on the axis and the circle drawn 10 mm out along the
    // frame's x (world -x, so at world +x 10).
    let at_axis = Frame::new(Vec3::ZERO, Vec3::Y, -Vec3::X).unwrap();
    let p = Profile::circle(Vec2::new(-10.0, 0.0), 2.0);
    let b = helix(&p, &at_axis, &about_z(8.0, 1.0), PI / 2.0, "coil").unwrap();
    assert!(
        rel(measure::volume(&b), 5.0 * PI * PI) < 1e-9,
        "{}",
        measure::volume(&b)
    );
}

#[test]
fn a_square_screwed_left_handed_keeps_its_sides() {
    let p = Profile::rect(Vec2::ZERO, 2.0, 2.0);
    let b = helix(&p, &meridian(), &about_z(8.0, -1.0), PI / 2.0, "thread").unwrap();
    assert_eq!(b.face_count(), 6);
    assert!(rel(measure::volume(&b), 20.0 * PI) < 1e-9);
}

#[test]
fn a_profile_on_the_axis_is_refused() {
    let p = Profile::circle(Vec2::new(10.0, 0.0), 2.0);
    let e = helix(&p, &meridian(), &about_z(5.0, 1.0), TAU, "coil");
    assert!(matches!(e, Err(Error::InvalidInput(_))));
}

// Each side face's orientation is read at the start turn, so it holds at any turn count: half a
// turn, a whole one and three used to be refused as a face running the wrong way.
#[test]
fn whole_and_half_turns_keep_their_faces_outward() {
    let p = Profile::circle(Vec2::ZERO, 2.0);
    for turns in [0.5, 1.0, 3.0] {
        let b = helix(&p, &meridian(), &about_z(5.0, 1.0), turns * TAU, "coil").unwrap();
        let want = PI * turns * TAU * 10.0;
        assert!(rel(measure::volume(&b), want) < 1e-9, "{turns}");
    }
}

// A 2 mm wire wound at a 1.5 mm pitch runs into its own last turn; at a 2 mm pitch it touches it
// along a line. Either would be a solid that meets itself.
#[test]
fn coils_that_meet_are_refused() {
    let p = Profile::circle(Vec2::ZERO, 2.0);
    for pitch in [1.5, 2.0, 2.0 + 1e-7] {
        let e = helix(&p, &meridian(), &about_z(pitch, 1.0), 2.0 * TAU, "coil");
        assert!(matches!(e, Err(Error::InvalidInput(_))), "{pitch}");
    }
    // Under a whole turn the copy a pitch along never comes round.
    assert!(helix(&p, &meridian(), &about_z(1.5, 1.0), 0.9 * TAU, "coil").is_ok());
    let b = helix(&p, &meridian(), &about_z(2.1, 1.0), 2.0 * TAU, "coil").unwrap();
    assert!(rel(measure::volume(&b), PI * 2.0 * TAU * 10.0) < 1e-9);
}

// A 2 mm wire 0.8 mm from the axis crosses it between the profile's sample points.
#[test]
fn a_profile_across_the_axis_is_refused() {
    let frame = Frame::new(Vec3::new(0.8, 0.0, 0.0), Vec3::Y, -Vec3::X).unwrap();
    let p = Profile::circle(Vec2::ZERO, 2.0);
    let e = helix(&p, &frame, &about_z(5.0, 1.0), PI, "coil");
    assert!(matches!(e, Err(Error::InvalidInput(_))));
}

// A 2 × 3 rectangle about the z axis and a disc off it, each risen 5 while turning 0.6: a twisted
// extrusion keeps its section's area at every level, so its volume is the area times the rise.
#[test]
fn a_twisted_extrusion_holds_its_section_s_area_all_the_way_up() {
    let rise = 5.0;
    let twist = 0.6;
    let motion = about_z(rise / twist * TAU, 1.0);
    let rect = Profile::rect(Vec2::ZERO, 2.0, 3.0);
    let b = helix(&rect, &Frame::WORLD, &motion, twist, "tw").unwrap();
    assert!(check::check(&b).is_empty());
    assert!(rel(measure::volume(&b), 6.0 * rise) < 1e-7);
    let disc = Profile::circle(Vec2::new(3.0, 1.0), 2.0);
    let b = helix(
        &disc,
        &Frame::WORLD,
        &about_z(rise / twist * TAU, -1.0),
        twist,
        "tw",
    )
    .unwrap();
    assert!(check::check(&b).is_empty());
    assert!(rel(measure::volume(&b), PI * rise) < 1e-7);
}

// A tooth 18 out whose side bends off a long edge through six steps of 0.04, as a gear's flank
// runs through narrow conic pieces, risen 10 while turning as a 15° helical gear does there. Faces
// two steps apart run side by side 0.04 apart all the way up; the solid still checks clean, and
// as a twisted extrusion its volume is its section's area times the rise.
#[test]
fn a_twisted_tooth_with_narrow_faces_side_by_side_checks_clean() {
    let mut pts = vec![Vec2::new(16.0, -1.0)];
    pts.extend((0..=6).map(|k| {
        let a = 0.04 / 3.0 * k as f64;
        Vec2::new(19.0 + 3.0 * a.sin(), 2.0 - 3.0 * a.cos())
    }));
    pts.extend([Vec2::new(19.5, 1.5), Vec2::new(16.0, 1.5)]);
    let area = 0.5
        * (0..pts.len())
            .map(|i| pts[i].cross(pts[(i + 1) % pts.len()]))
            .sum::<f64>();
    let (rise, twist) = (10.0, 10.0 * 15f64.to_radians().tan() / 18.0);
    let p = Profile::polygon(&pts, &["side"]);
    let b = helix(
        &p,
        &Frame::WORLD,
        &about_z(rise / twist * TAU, 1.0),
        twist,
        "tooth",
    )
    .unwrap();
    assert!(check::check(&b).is_empty());
    assert!(rel(measure::volume(&b), area * rise) < 1e-7);
}

// A screw is rigid, so a region it carries across its own plane at the rate `v·n` sweeps
// `v·n dA dt`; `v·n` is affine over the plane, so the volume is the angle times the area times
// the rate at the centroid. A disc 10 out on a plane leaning toward the axis and a quarter turn:
// its rate at the centre, v = (0, ±10, ρ) on n = (1, 1, 1)/√3, is |ρ ± 10|/√3.
#[test]
fn an_oblique_disc_screwed_sweeps_its_area_times_its_crossing_rate() {
    let rho = 8.0 / TAU;
    let n = Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3f64.sqrt());
    let frame = Frame::from_axis(Vec3::new(10.0, 0.0, 0.0), n).unwrap();
    let p = Profile::circle(Vec2::ZERO, 2.0);
    let b = helix(&p, &frame, &about_z(8.0, 1.0), PI / 2.0, "coil").unwrap();
    assert!(check::check(&b).is_empty());
    let want = PI / 2.0 * PI * (10.0 + rho) / 3f64.sqrt();
    assert!(
        rel(measure::volume(&b), want) < 1e-7,
        "{}",
        measure::volume(&b)
    );
    let b = helix(&p, &frame, &about_z(8.0, -1.0), PI / 2.0, "coil").unwrap();
    assert!(check::check(&b).is_empty());
    let want = PI / 2.0 * PI * (10.0 - rho) / 3f64.sqrt();
    assert!(
        rel(measure::volume(&b), want) < 1e-7,
        "{}",
        measure::volume(&b)
    );
}

// The triangle (5, 1, 1), (5, −1, −1), (3, 1, −1), area 2√3 on n = (1, 1, −1)/√3, its centroid
// (13/3, 1/3, −1/3) crossing at (4 − ρ)/√3, screwed one and a half turns rising 5 a turn. Each
// turn clears the last: the triangle is 2 high.
#[test]
fn an_oblique_triangle_screwed_one_and_a_half_turns_sweeps_its_area_times_its_crossing_rate() {
    let rho = 5.0 / TAU;
    let (a, b, c) = (
        Vec3::new(5.0, 1.0, 1.0),
        Vec3::new(5.0, -1.0, -1.0),
        Vec3::new(3.0, 1.0, -1.0),
    );
    let frame = Frame::new(a, (b - a).cross(c - a), b - a).unwrap();
    let local = |p: Vec3| {
        let l = frame.to_local(p);
        Vec2::new(l.x, l.y)
    };
    let p = Profile::polygon(&[local(a), local(b), local(c)], &["ab", "bc", "ca"]);
    let s = helix(&p, &frame, &about_z(5.0, 1.0), 3.0 * PI, "tri").unwrap();
    assert!(check::check(&s).is_empty());
    let want = 3.0 * PI * 2.0 * (4.0 - rho);
    assert!(
        rel(measure::volume(&s), want) < 1e-7,
        "{}",
        measure::volume(&s)
    );
}

// A disc of radius 2 square to the helix of its centre, 1.5 from the axis: the rate it crosses
// its plane, |v| at the centre, falls by 1.5/|v| a millimetre toward the axis, so it is 0 on the
// line |v|²/1.5 = (1.5² + ρ²)/1.5 ≈ 1.65 from the centre, inside the disc: the sweep folds.
#[test]
fn an_oblique_profile_the_motion_runs_along_is_refused() {
    let screw = about_z(3.0, 1.0);
    let c = Vec3::new(1.5, 0.0, 0.0);
    let frame = Frame::from_axis(c, screw.d3(c, 0.0)[1]).unwrap();
    let p = Profile::circle(Vec2::ZERO, 4.0);
    let e = helix(&p, &frame, &screw, TAU, "tube");
    assert!(matches!(e, Err(Error::InvalidInput(_))), "{e:?}");
}

// A disc 2 across, 10 out and nearly square to the helix of its centre, wound three turns: at a
// 3 mm pitch each turn clears the last, and at 1.5 mm the next turn comes back across it.
#[test]
fn an_oblique_profile_its_next_turn_comes_back_across_is_refused() {
    let p = Profile::circle(Vec2::ZERO, 2.0);
    let c = Vec3::new(10.0, 0.0, 0.0);
    let n = Vec3::new(0.0, 1.0, 0.05);
    let frame = Frame::from_axis(c, n).unwrap();
    let b = helix(&p, &frame, &about_z(3.0, 1.0), 3.0 * TAU, "coil").unwrap();
    assert!(check::check(&b).is_empty());
    let rate = (10.0 + 0.05 * 3.0 / TAU) / n.norm();
    assert!(rel(measure::volume(&b), 3.0 * TAU * PI * rate) < 1e-7);
    let e = helix(&p, &frame, &about_z(1.5, 1.0), 3.0 * TAU, "coil");
    assert!(matches!(e, Err(Error::Unsupported(_))), "{e:?}");
}

/// A metric thread's ridge on its shank where it runs out, as a screw's: the shank a cylinder at
/// the major radius, a cone down to the minor over the runout, the minor cylinder; the ridge the
/// ISO basic profile (crest flat P/8 on the major radius, 60° flanks) reaching 0.1P below the
/// minor, cut square at the cylinder's edge with the cone and 4 pitches past the cone. So the
/// crest lies on the plain cylinder and runs across that edge. Each height's slice of the overlap
/// covers the fraction w(ρ)/P of each circle of the ridge inside the shank, w the profile's width
/// at ρ, so the overlap is ∫ 2π/P ∫ ρ w(ρ) dρ dz.
fn runout() -> (Brep, Brep, f64) {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    let (p, major) = (1.25, 4.0);
    let depth = 5.0 / 8.0 * 3f64.sqrt() / 2.0 * p;
    let minor = major - depth;
    let base = minor - 0.1 * p;
    let flank = 2.0 / 3f64.sqrt();
    let width = |rho: f64| p / 8.0 + (major - rho) * flank;
    let (top, runout) = (6.0 * p, 2.5 * p);
    let len = top + runout + 6.0 * p;
    let (lo, hi) = (top, top + runout + 4.0 * p);
    let sketch = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let poly = |pts: &[[f64; 2]], name: &str| {
        let n = pts.len();
        Profile {
            loops: vec![ProfileLoop {
                segments: (0..n)
                    .map(|i| {
                        NamedSegment::new(
                            Segment::Line {
                                a: Vec2::new(pts[i][0], pts[i][1]),
                                b: Vec2::new(pts[(i + 1) % n][0], pts[(i + 1) % n][1]),
                            },
                            format!("{name}{i}"),
                        )
                    })
                    .collect(),
            }],
        }
    };
    let shank_pts = [
        [0.0, 0.0],
        [major, 0.0],
        [major, top],
        [minor, top + runout],
        [minor, len],
        [0.0, len],
    ];
    let shank = crate::sweep::revolve(
        &poly(&shank_pts, "shank"),
        &sketch,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "shank",
    )
    .unwrap();
    let from = lo - p;
    let (wb, wc) = (width(base), width(major));
    let ridge_profile = poly(
        &[
            [base, from - wb / 2.0],
            [major, from - wc / 2.0],
            [major, from + wc / 2.0],
            [base, from + wb / 2.0],
        ],
        "ridge",
    );
    let turns = (hi + p - from) / p;
    let ridge = helix(
        &ridge_profile,
        &sketch,
        &about_z(p, 1.0),
        TAU * turns,
        "ridge",
    )
    .unwrap();
    let band = crate::sweep::extrude(
        &Profile::circle(Vec2::ZERO, 2.0 * (major + 1.0)),
        &Frame::new(Vec3::new(0.0, 0.0, lo), Vec3::Z, Vec3::X).unwrap(),
        hi - lo,
        "band",
    )
    .unwrap();
    let ridge = crate::boolean::intersection(&ridge, &band).unwrap();
    // ∫ 2π/P ρ (α + βρ) dρ from the base to the shank's radius, by height; Gauss–Legendre on each
    // piece is exact for the cubic it is.
    let slice = |r: f64| {
        let (alpha, beta) = (p / 8.0 + major * flank, -flank);
        let f = |x: f64| alpha * x * x / 2.0 + beta * x.powi(3) / 3.0;
        TAU / p * (f(r) - f(base))
    };
    let core = |z: f64| major - (major - minor) * ((z - top) / runout).clamp(0.0, 1.0);
    let gauss = |a: f64, b: f64| {
        let (m, h) = ((a + b) / 2.0, (b - a) / 2.0);
        let (x, w) = ((3.0f64 / 5.0).sqrt(), [5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0]);
        h * [-x, 0.0, x]
            .iter()
            .zip(w)
            .map(|(t, w)| w * slice(core(m + h * t)))
            .sum::<f64>()
    };
    let overlap = gauss(lo, top + runout) + gauss(top + runout, hi);
    (shank, ridge, overlap)
}

#[test]
fn a_thread_running_out_onto_its_shank_meets_it_in_its_overlap() {
    let (shank, ridge, overlap) = runout();
    let both = crate::boolean::intersection(&shank, &ridge).unwrap();
    assert!(check::check(&both).is_empty());
    assert!(
        rel(measure::volume(&both), overlap) < 1e-7,
        "{}",
        measure::volume(&both)
    );
}

// Where the ridge is cut, at the circle the shank's cylinder meets its cone on, the crest runs on
// from the cylinder as one surface with it and the cut's plane lies inside the shank: of the four
// faces round that arc the join keeps the two cylinders, as one face.
#[test]
fn a_thread_running_out_onto_its_shank_joins_it() {
    let (shank, ridge, overlap) = runout();
    let joined = crate::boolean::union(&shank, &ridge).unwrap();
    assert!(check::check(&joined).is_empty());
    let want = measure::volume(&shank) + measure::volume(&ridge) - overlap;
    assert!(
        rel(measure::volume(&joined), want) < 1e-7,
        "{}",
        measure::volume(&joined)
    );
}

// A heat-set insert's lower knurl on its sleeve: the sleeve turned, 2.05 in radius between a
// pilot and a groove; the knurl 18 flat-topped teeth out to 2.3 on arcs of the sleeve's own
// circle, risen 1.55 from z = 1 while turning 30° at the sleeve's radius, reaching 0.15 into it.
// The arcs sweep the sleeve's cylinder itself, and the join adds the teeth: their area by 1.55.
#[test]
fn a_knurl_twisted_round_its_sleeve_joins_it() {
    use crate::profile::{NamedSegment, ProfileLoop, Segment};
    let (rv, peak, n) = (2.05, 2.3, 18usize);
    let named = |segment: Segment, name: String| NamedSegment::new(segment, name);
    let poly = |pts: &[[f64; 2]]| ProfileLoop {
        segments: (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                named(
                    Segment::Line {
                        a: Vec2::new(a[0], a[1]),
                        b: Vec2::new(b[0], b[1]),
                    },
                    format!("s{i}"),
                )
            })
            .collect(),
    };
    let sketch = Frame::new(Vec3::ZERO, -Vec3::Y, Vec3::X).unwrap();
    let sleeve = crate::sweep::revolve(
        &Profile {
            loops: vec![poly(&[
                [1.5, 0.0],
                [1.8, 0.0],
                [1.95, 0.15],
                [1.95, 1.0],
                [rv, 1.0],
                [rv, 2.55],
                [1.9, 2.55],
                [1.9, 3.15],
                [rv, 3.15],
                [rv, 5.55],
                [1.9, 5.7],
                [1.5, 5.7],
            ])],
        },
        &sketch,
        Vec3::ZERO,
        Vec3::Z,
        TAU,
        "sleeve",
    )
    .unwrap();
    let step = TAU / n as f64;
    let at = |r: f64, a: f64| Vec2::new(r * a.cos(), r * a.sin());
    let mut outline = Vec::new();
    let mut teeth = 0.0;
    for k in 0..n {
        let a = step * k as f64;
        outline.push(named(
            Segment::Arc {
                center: Vec2::ZERO,
                radius: rv,
                start: a,
                sweep: step / 2.0,
            },
            format!("arc{k}"),
        ));
        let pts = [
            at(rv, a + 0.5 * step),
            at(peak, a + 0.625 * step),
            at(peak, a + 0.875 * step),
            at(rv, a + step),
        ];
        for (i, w) in pts.windows(2).enumerate() {
            outline.push(named(
                Segment::Line { a: w[0], b: w[1] },
                format!("t{k}{i}"),
            ));
        }
        // The tooth beyond the sleeve's circle: its fan from the axis less the sector under it.
        let fan: f64 = pts.windows(2).map(|w| 0.5 * w[0].cross(w[1])).sum();
        teeth += fan - 0.5 * rv * rv * (step / 2.0);
    }
    let hole = ProfileLoop {
        segments: vec![named(
            Segment::Circle {
                center: Vec2::ZERO,
                radius: rv - 0.15,
                ccw: false,
            },
            "hole".into(),
        )],
    };
    let (h, twist) = (1.55, 1.55 * (PI / 6.0).tan() / rv);
    let band = helix(
        &Profile {
            loops: vec![ProfileLoop { segments: outline }, hole],
        },
        &Frame::new(Vec3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
        &about_z(h / twist * TAU, 1.0),
        twist,
        "knurl",
    )
    .unwrap();
    let joined = crate::boolean::union(&sleeve, &band).unwrap();
    assert!(check::check(&joined).is_empty());
    let want = measure::volume(&sleeve) + teeth * h;
    assert!(
        rel(measure::volume(&joined), want) < 1e-7,
        "{} against {want}",
        measure::volume(&joined)
    );
}

fn swept_of(b: &Brep, f: crate::topo::FaceId) -> Option<&crate::geom::Swept> {
    match &b.face(f).surface {
        Surface::Nurbs(n) => n.swept(),
        _ => None,
    }
}

// Each face a segment askew to the axis screws is the segment carried along the screw, and keeps
// both; a segment along the axis screws a strip of a cylinder, which has no need of them.
#[test]
fn a_screwed_face_keeps_its_segment_and_its_screw() {
    let lean = Profile::polygon(
        &[
            Vec2::new(-1.0, -1.0),
            Vec2::new(1.0, -0.4),
            Vec2::new(1.0, 0.4),
            Vec2::new(-1.0, 1.0),
        ],
        &["side"],
    );
    let round = Profile::circle(Vec2::ZERO, 1.2);
    for (profile, sheets, sign) in [(&lean, 2, 1.0), (&lean, 2, -1.0), (&round, 1, 1.0)] {
        let screw = about_z(5.0, sign);
        let mut b = helix(profile, &meridian(), &screw, 1.5 * TAU, "coil").unwrap();
        // Moved rigidly, a face's segment and screw move with it.
        for moved in [false, true] {
            if moved {
                b.transform(
                    &Transform::rotation(Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.0, 0.6, 0.8), 1.1)
                        .then(&Transform::translation(Vec3::new(4.0, -2.0, 1.0))),
                );
            }
            let mut found = 0;
            for f in b.face_ids() {
                let Surface::Nurbs(s) = &b.face(f).surface else {
                    continue;
                };
                let swept = s.swept().expect("a screwed face");
                found += 1;
                let ((u0, u1), (v0, v1)) = s.domain();
                for i in 0..=40 {
                    for j in 0..=8 {
                        let u = u0 + (u1 - u0) * i as f64 / 40.0;
                        let v = v0 + (v1 - v0) * j as f64 / 8.0;
                        let carried = swept.motion.pose(u).point(swept.generator.eval(v));
                        assert!(carried.dist(s.eval(u, v)) <= 2.0 * SCREW_FIT);
                    }
                }
                // A surface made again from its control points may be any shape.
                let again = s.with_control_points(s.control_points().to_vec()).unwrap();
                assert!(again.swept().is_none());
            }
            assert_eq!(found, sheets);
        }
    }
}

/// Two threads of one screw, the second a part turn further along it: the first's level sides
/// and the cylinders at its root and crest cross the second's leaning flanks.
fn threads_of_one_screw() -> (Brep, Brep) {
    let screw = about_z(5.0, 1.0);
    let square = Profile::rect(Vec2::ZERO, 2.0, 1.5);
    let leaning = Profile::polygon(
        &[
            Vec2::new(-2.0, -1.2),
            Vec2::new(0.5, -0.3),
            Vec2::new(0.5, 0.4),
            Vec2::new(-2.0, 0.9),
        ],
        &["flank"],
    );
    let a = helix(&square, &meridian(), &screw, 1.5 * TAU, "square").unwrap();
    let mut b = helix(&leaning, &meridian(), &screw, 1.5 * TAU, "leaning").unwrap();
    b.transform(&screw.transform(0.7));
    (a, b)
}

// A boolean of the two meets their screwed faces along helices of the screw, each at one distance
// from the axis all along, and builds what tracing every pair builds.
#[test]
fn threads_of_one_screw_meet_along_its_helices() {
    use crate::boolean::{self, Op, ssi::TRACE_ONLY};
    let (a, b) = threads_of_one_screw();
    let faces = |s: &Brep| {
        let mut out: Vec<(&'static str, f64)> = s
            .face_ids()
            .map(|f| (s.face(f).surface.kind(), measure::face_area(s, f)))
            .collect();
        out.sort_by(|x, y| x.0.cmp(y.0).then(x.1.total_cmp(&y.1)));
        out
    };
    for op in [Op::Union, Op::Intersection, Op::Difference] {
        let built = boolean::boolean(&a, &b, op).unwrap();
        assert!(check::check(&built).is_empty());
        TRACE_ONLY.set(true);
        let traced = boolean::boolean(&a, &b, op);
        TRACE_ONLY.set(false);
        let traced = traced.unwrap();
        assert_eq!(built.name_counts(), traced.name_counts());
        let (fa, fb) = (faces(&built), faces(&traced));
        assert_eq!(fa.len(), fb.len());
        let size = measure::area(&built);
        for (x, y) in fa.iter().zip(&fb) {
            assert!(
                x.0 == y.0 && (x.1 - y.1).abs() <= 1e-7 * size,
                "{x:?} {y:?}"
            );
        }
        assert!(rel(measure::area(&built), measure::area(&traced)) <= 1e-7);
        assert!(rel(measure::volume(&built), measure::volume(&traced)) <= 1e-7);
        // An edge between two screwed faces is where one thread's face crosses the other's.
        let spreads = |s: &Brep| -> Vec<f64> {
            let screwed = |c: &crate::topo::CoedgeId| swept_of(s, s.coedge_face(*c)).is_some();
            s.edge_ids()
                .filter(|&e| s.edge_uses(e).len() == 2 && s.edge_uses(e).iter().all(screwed))
                .filter_map(|e| {
                    let edge = s.edge(e);
                    let curve = edge.curve.as_ref()?;
                    let radius = |k: usize| {
                        let t = edge.range.0 + (edge.range.1 - edge.range.0) * k as f64 / 32.0;
                        let p = curve.eval(t);
                        p.x.hypot(p.y)
                    };
                    let spread = (0..=32).map(|k| (radius(k) - radius(0)).abs());
                    Some(spread.fold(0.0, f64::max))
                })
                .collect()
        };
        let crossings = spreads(&built);
        assert!(!crossings.is_empty() && crossings.iter().all(|&x| x <= 1e-10));
    }
}

#[test]
fn assemble_polls_before_cloning_each_turn_piece() {
    use crate::{ctx::Ctx, error::Error};
    let screw = Helix {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        rise: 1.2 / TAU,
        sign: 1.0,
    };
    let frame = Frame::new(Point3::ZERO, Vec3::Y, Vec3::X).unwrap();
    let p0 = frame.at(5.0, 0.0);
    let p1 = frame.at(5.2, 0.2);
    let dir0 = (p1 - p0).unit().unwrap();
    let len0 = p0.dist(p1);
    let r0 = Rail::of_curve(
        &Curve::Line(crate::geom::Line {
            origin: p0,
            dir: dir0,
        }),
        0.0,
        len0,
    )
    .unwrap();
    let r1 = Rail::of_curve(
        &Curve::Line(crate::geom::Line {
            origin: p1,
            dir: -dir0,
        }),
        0.0,
        len0,
    )
    .unwrap();
    let loops = vec![vec![
        Seg {
            rail: r0,
            name: std::collections::BTreeSet::from(["a".into()]),
        },
        Seg {
            rail: r1,
            name: std::collections::BTreeSet::from(["b".into()]),
        },
    ]];
    let turns = 10usize;
    let angle = turns as f64 * TAU;
    let nodes = nodes(angle, 6.0);
    let ku = knots(&nodes);
    let make_motion = || Motion {
        degree: DEGREE,
        knots: ku.clone(),
        range: (0.0, angle),
        // Corner 0 produces a valid helix curve; corner 1 produces an empty point vector so
        // `assemble` stops immediately after corner 0's piece-cloning loop.
        column: Box::new(|p| {
            if p.dist(p0) < 1e-9 {
                column(&screw, p, &nodes)
            } else {
                Vec::new()
            }
        }),
        at_end: Box::new(|p| screw.at(p, angle)),
        velocity: Box::new(|p| screw.d3(p, 0.0)[1]),
        end_frame: frame.transformed(&screw.transform(angle)),
        periodic: false,
        screw: Some(screw),
    };
    let counting = Ctx::canceling_at(u64::MAX);
    let plain = assemble(&counting, &loops, frame, &make_motion(), "h");
    assert!(
        matches!(plain, Err(Error::InvalidInput(_))),
        "expected corner 1 error, got {plain:?}"
    );
    let polls = counting.polls();
    assert!(
        polls >= (4 + turns) as u64,
        "expected per-piece polls (>= {}), got {polls}",
        4 + turns
    );
    for n in [4, 4 + turns as u64 / 2, (3 + turns) as u64] {
        assert!(
            matches!(
                assemble(&Ctx::canceling_at(n), &loops, frame, &make_motion(), "h"),
                Err(Error::Canceled)
            ),
            "poll {n} of {polls}"
        );
    }
}

#[test]
fn assemble_skips_remaining_spline_columns_after_cancellation() {
    use crate::{ctx::Ctx, error::Error, profile::PointsInterp};
    let screw = Helix {
        origin: Point3::ZERO,
        axis: Vec3::Z,
        rise: 1.2 / TAU,
        sign: 1.0,
    };
    let frame = Frame::new(Point3::ZERO, Vec3::Y, Vec3::X).unwrap();
    let pts: Vec<Vec2> = (0..12)
        .map(|k| {
            let a = TAU * k as f64 / 12.0;
            Vec2::new(5.0 + 0.2 * a.cos(), 0.2 * a.sin())
        })
        .collect();
    let prof = Profile::points(&pts, PointsInterp::PeriodicSpline, "wall")
        .unwrap()
        .normalized()
        .unwrap();
    let seg = &prof.loops[0].segments[0];
    let placed = seg.segment.place(&frame);
    let rail = Rail::of_curve(&placed.curve, placed.range.0, placed.range.1).unwrap();
    let nv = rail.pw.len();
    assert!(nv >= 12, "expected >= 12 control points, got {nv}");
    let loops = vec![vec![Seg {
        rail,
        name: std::collections::BTreeSet::from(["wall".into()]),
    }]];

    let angle = TAU;
    let nodes = nodes(angle, 6.0);
    let ku = knots(&nodes);
    let ctx = Ctx::new();
    let calls = std::cell::Cell::new(0usize);
    // Call 1 builds the corner helix in `rings`; calls 2..=1+nv build the spline surface columns.
    // Canceling on call 3 must skip the remaining columns instead of evaluating all `1 + nv`.
    let motion = Motion {
        degree: DEGREE,
        knots: ku,
        range: (0.0, angle),
        column: Box::new(|p| {
            let n = calls.get() + 1;
            calls.set(n);
            if n == 3 {
                ctx.cancel();
            }
            column(&screw, p, &nodes)
        }),
        at_end: Box::new(|p| screw.at(p, angle)),
        velocity: Box::new(|p| screw.d3(p, 0.0)[1]),
        end_frame: frame.transformed(&screw.transform(angle)),
        periodic: false,
        screw: Some(screw),
    };
    let res = assemble(&ctx, &loops, frame, &motion, "h");
    assert!(matches!(res, Err(Error::Canceled)), "got {res:?}");
    assert_eq!(
        calls.get(),
        3,
        "expected remaining spline columns to be skipped after cancel on call 3 (total nv={nv})"
    );
}

// The corners of a thread on a cone run on spirals of their own radii, and a loft between two of them has
// the nodes of both: the one's are the other's to the bit, so no piece of it is shorter than theirs.
#[test]
fn spirals_through_one_angle_have_their_nodes_in_common() {
    let screw = about_z(TAU, 1.0);
    for (angle, growth) in [(56.0, 0.1), (56.0, 0.0), (1.0, -0.5)] {
        let nodes = |r: f64| {
            let c = screw.spiral(Vec3::X * r, angle, growth).unwrap();
            let Curve::Nurbs(c) = c else {
                panic!("not a spline");
            };
            // No piece strays from the path farther than a screw sweep's columns do.
            for k in 0..=1000 {
                let t = angle * f64::from(k) / 1000.0;
                let (s, c0) = t.sin_cos();
                let want = Vec3::new(c0, s, 0.0) * (r + growth * t) + Vec3::Z * t;
                assert!(c.eval(t).dist(want) <= 2.0 * SCREW_FIT, "{r} at {t}");
            }
            let mut own = c.knots().to_vec();
            own.dedup();
            own
        };
        let mut counts = Vec::new();
        let mut last: Option<Vec<f64>> = None;
        for r in [1.0, 4.0, 9.0, 30.0] {
            let own = nodes(r);
            if let Some(last) = last {
                let shared = last.iter().all(|t| own.contains(t));
                assert!(shared, "{angle} {growth} at {r}");
            }
            counts.push(own.len());
            last = Some(own);
        }
        assert!(counts[0] < counts[3], "{counts:?}");
    }
}
