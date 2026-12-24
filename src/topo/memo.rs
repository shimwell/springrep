use crate::hash::{HashMap, HashSet};
use std::fmt;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use crate::{
    error::Result,
    math::{Aabb, Point3, Vec2, Vec3},
    mesh::SeedMesh,
};

/// A foot kept in a face's memo: the bits of the point it is the foot of, and the foot, the outward
/// normal there and its parameters.
pub(crate) type KeptFoot = ([u64; 3], (Point3, Vec3, Vec2));

/// What the checker and booleans derive from one face's geometry, kept while that geometry is
/// unchanged. A boolean that passes a face through uncut gives the result's face the same memo, so
/// a part built by many features measures and samples each face once rather than once a feature.
#[derive(Debug)]
pub(crate) struct FaceMemo {
    /// Names this memo, and so one face's geometry, for as long as the process runs: no two memos
    /// are given one id.
    pub id: u64,
    pub volume: OnceLock<FaceVolume>,
    /// Each coedge's edge range and sense, loop by loop, of the first face the memo was handed
    /// on from: what is kept here by a coedge's place holds only for a face laid out the same.
    #[cfg(debug_assertions)]
    pub layout: OnceLock<Vec<Vec<(u64, u64, bool)>>>,
    /// The face's last area and volume share, and its last moments with its area, each with the
    /// centre, size, tolerance and sense they were integrated for: a solid measured for its
    /// volume, then its area, then its centre, asks for each face's again with the same ones.
    pub integrals: Mutex<Option<(IntegralKey, (f64, f64))>>,
    pub moments: Mutex<Option<(IntegralKey, [f64; 11])>>,
    /// Each projected coedge's parameters along its edge, loop by loop, that seed the integrals'
    /// projections (see `measure::pcurve_tables`).
    pub pcurves: OnceLock<Vec<Vec<Vec<Vec2>>>>,
    /// Each coedge's parameters where its foot starts or stops being held to a side of its
    /// spline, loop by loop, where it was looked for (see `measure::side_holds`).
    pub holds: OnceLock<Vec<Vec<Option<Vec<f64>>>>>,
    /// What [`crate::topo::Brep::coedge_uvs`] gave for the face's projected coedges.
    pub uvs: Mutex<KeptUvs>,
    /// The face's own loops lie on its surface, close in its parameters and run its way.
    pub clean: OnceLock<()>,
    pub images: OnceLock<crate::boolean::FaceImages>,
    /// The face's share of [`crate::measure::loose_bbox`].
    pub loose_box: OnceLock<Aabb>,
    /// The memos of faces the checker found this one does not meet away from their shared edges
    /// and vertices.
    pub apart: Mutex<HashSet<u64>>,
    /// Those of [`FaceMemo::apart`] found so with nothing left unsearched: the two faces' surfaces
    /// stand clear of each other there, or every curve they meet in is known and none runs
    /// inside both faces.
    pub clear: Mutex<HashSet<u64>>,
    /// The memos of faces sharing edges with this one that the checker found meeting it nowhere
    /// else, each with a hash of which coedges of the two the shared edges are.
    pub beside: Mutex<HashSet<(u64, u64)>>,
    /// What a boolean traced this face's surface to meet another face's in, by that face's memo
    /// (see [`crate::boolean::ssi::Meetings`]): for the builder alone, never read by the checker.
    pub meetings: Mutex<crate::boolean::ssi::Meetings>,
    /// The last discs of the face's parameters found clear of its boundary, each its centre, its
    /// radius and whether it lies in the face ([`crate::boolean::domain::DomainOf::within_clear`]):
    /// every point of the surface that projects into one has that answer, with no winding summed.
    pub within: Mutex<Vec<(Vec2, f64, bool)>>,
    /// The last feet found on the face's surface for a rolling ball, each with the bits of the
    /// point it is the foot of: the foot, the outward normal there and its parameters
    /// (`blend::rolling::Roll::foot_on_at`). Given only for that point, to the bit.
    pub feet: Mutex<Vec<KeptFoot>>,
    /// How much the face's surface bends, a sweep by carving's bounds on it, with the bytes of the
    /// surface and the parameters they were worked out from: given only for those, to the bit.
    pub bend: Mutex<Option<KeptBend>>,
}

/// [`FaceMemo::bend`]'s bounds, `None` for a surface that has none, and what they are of.
pub(crate) type KeptBend = (Vec<u8>, Option<Arc<crate::sweep::Bend>>);

impl Drop for FaceMemo {
    fn drop(&mut self) {
        self.meetings
            .get_mut()
            .unwrap_or_else(PoisonError::into_inner)
            .drop_memo();
    }
}

impl Default for FaceMemo {
    fn default() -> FaceMemo {
        // The count that names each memo: it holds nothing about any input, only how many memos
        // the process has made, and no answer is read from it. It only grows, so an id is never
        // given twice, and the checker's sets keyed by other memos' ids rely on that.
        static NEXT: AtomicU64 = AtomicU64::new(0);
        FaceMemo {
            id: NEXT.fetch_add(1, Ordering::Relaxed),
            volume: OnceLock::new(),
            #[cfg(debug_assertions)]
            layout: OnceLock::new(),
            integrals: Mutex::new(None),
            moments: Mutex::new(None),
            pcurves: OnceLock::new(),
            holds: OnceLock::new(),
            uvs: Mutex::new(KeptUvs::default()),
            clean: OnceLock::new(),
            images: OnceLock::new(),
            loose_box: OnceLock::new(),
            apart: Mutex::new(HashSet::default()),
            clear: Mutex::new(HashSet::default()),
            beside: Mutex::new(HashSet::default()),
            meetings: Mutex::default(),
            within: Mutex::default(),
            feet: Mutex::default(),
            bend: Mutex::default(),
        }
    }
}

/// A face's projected coedges' parameters at the edge parameters asked for, and how finely each
/// coedge's run between two parameters is followed. Each is kept with the bytes of everything it
/// was worked out from (see [`crate::topo::Brep::coedge_uvs`]), and given only where those are
/// the same to the bit: a memo handed on to a face a hair away from its own keeps answers that
/// face does not take.
#[derive(Debug, Default)]
pub(crate) struct KeptUvs {
    pub coedges: Vec<KeptCoedge>,
    /// The places in `coedges` of the entries by a hash of their keys, once there are more than
    /// [`KeptUvs::FEW`] of them, so a face of many loops finds one without comparing its key with
    /// every other.
    at: HashMap<u64, Vec<usize>>,
    /// How many bytes the keys and answers take, which stops growing at [`KeptUvs::room`].
    pub held: usize,
    /// [`KeptUvs::PER_COEDGE`] bytes for each coedge of the face, once the first answer is kept.
    pub by_coedges: usize,
}

impl KeptUvs {
    /// The most bytes kept for one face of few coedges.
    pub(crate) const MOST: usize = 1 << 16;
    /// The bytes kept for each coedge of a face of many: room for its key and a few answers, so
    /// that a face of many loops is not sampled anew wherever it is asked for again.
    pub(crate) const PER_COEDGE: usize = 2048;

    /// The most bytes kept for this face.
    pub(crate) fn room(&self) -> usize {
        Self::MOST.max(self.by_coedges)
    }
    /// The bytes an answer takes for each parameter asked for: its bits and its point.
    pub(crate) const PER_PARAMETER: usize = 24;

    fn hash_of(key: &[u8]) -> u64 {
        use std::hash::{Hash, Hasher};
        let mut h = std::hash::DefaultHasher::new();
        key.hash(&mut h);
        h.finish()
    }

    /// How many entries are searched one by one, which costs less than hashing a key.
    const FEW: usize = 16;

    /// The place of the entry with `key`: the one a search of `coedges` in order finds, as no two
    /// entries have one key.
    pub(crate) fn position(&self, key: &[u8]) -> Option<usize> {
        if self.coedges.len() <= Self::FEW {
            return self.coedges.iter().position(|x| *x.key == *key);
        }
        self.at
            .get(&Self::hash_of(key))?
            .iter()
            .copied()
            .find(|&i| *self.coedges[i].key == *key)
    }

    /// Keeps a new entry for `key`, which none has, and gives its place.
    pub(crate) fn push(&mut self, key: &[u8]) -> usize {
        let i = self.coedges.len();
        self.coedges.push(KeptCoedge {
            key: key.into(),
            answers: Vec::new(),
            scans: Vec::new(),
        });
        if i == Self::FEW {
            for (j, x) in self.coedges.iter().enumerate() {
                self.at.entry(Self::hash_of(&x.key)).or_default().push(j);
            }
        } else if i > Self::FEW {
            self.at.entry(Self::hash_of(key)).or_default().push(i);
        }
        i
    }
}

/// What is kept for one coedge: the bytes it is worked out from, and its answers and scans.
#[derive(Debug)]
pub(crate) struct KeptCoedge {
    pub key: Box<[u8]>,
    pub answers: Vec<KeptAnswer>,
    pub scans: Vec<KeptScan>,
}

/// A set of edge parameters asked for, by their bits, with the parameters given.
pub(crate) type KeptAnswer = (Box<[u64]>, Box<[Vec2]>);

/// How finely a coedge's run from one edge parameter to another, by their bits, is followed: the
/// steps its length allows for, and, once worked out, the steps how fast it turns calls for.
#[derive(Clone, Copy, Debug)]
pub(crate) struct KeptScan {
    pub ends: (u64, u64),
    pub steps: usize,
    pub needed: Option<f64>,
}

/// The solid with each face spanning more than a turn of its surface cut into pieces within one
/// turn each (with face names stripped, since face names are not part of the arena memo), and the
/// source face of each piece ([`crate::step::turns::within_turns`]).
pub(crate) type WithinTurns = Arc<(crate::topo::Brep, Vec<crate::topo::FaceId>)>;

/// What queries derive from a whole arena, kept for as long as the arena stays as it is.
#[derive(Default)]
pub(crate) struct ArenaMemo {
    /// The mesh that seeds exact searches (see [`crate::mesh::seed_mesh`]).
    pub seed: OnceLock<Result<Arc<SeedMesh>>>,
    /// That mesh's triangles and the tree over them, for rays.
    pub rays: OnceLock<Result<Arc<crate::rays::Seeds>>>,
    /// Each face's trimmed domain, for rays, made when a ray or a point first asks about the face.
    pub domains: OnceLock<Box<[OnceLock<crate::boolean::domain::Frozen>]>>,
    /// The mesh pieces of every solid, and of every face, for distances.
    pub solids: OnceLock<Result<Arc<crate::distance::Meshed>>>,
    pub faces: OnceLock<Result<Arc<crate::distance::Meshed>>>,
    /// The solid the arena is an affine image of, where [`crate::edit::affine`] built it so.
    pub preimage: OnceLock<crate::rays::Preimage>,
    /// `step::turns::within_turns` cut geometry and piece-to-source map, kept so repeated writes
    /// cut and check once while taking current face names from the solid being written.
    pub within_turns: OnceLock<Option<WithinTurns>>,
}

/// The vertices of each face's pole edges, in the order of its loops and coedges, for faces of
/// many loops whose keys ask for them (see [`crate::topo::Brep::uv_key`]).
pub(crate) type PoleMap = Mutex<HashMap<crate::topo::FaceId, Arc<[Point3]>>>;

/// Lightweight metadata kept for an arena independently of [`ArenaMemo`], so checking a solid or
/// caching multi-loop face poles does not initialise heavy query caches before a query runs.
#[derive(Default)]
pub(crate) struct LightMemo {
    /// The checker's record of the flags it found the arena sound with, a bit for each (see
    /// `check::remembered`): written and read by the checker alone.
    pub sound: AtomicU64,
    /// The vertices of each multi-loop face's pole edges, initialised lazily.
    pub poles: OnceLock<PoleMap>,
}

/// One arena's memos: a separate heavy query memo ([`ArenaMemo`]) and a lightweight record
/// (`sound`, `poles`). Copies share the lightweight record once a check, multi-loop pole lookup, or
/// heavy query has run, and share the heavy memo only if it was already initialised before
/// cloning; any change detaches both. Never part of equality.
///
/// Field order matters: `Brep::arena` publishes `light` before `heavy`, and `#[derive(Clone)]`
/// reads fields in declaration order. Reading `heavy` first ensures any clone that observes a
/// populated `heavy` also observes the `light` already published ahead of it.
#[derive(Clone, Default)]
pub(crate) struct Arena {
    pub heavy: OnceLock<Arc<ArenaMemo>>,
    pub light: OnceLock<Arc<LightMemo>>,
}

impl PartialEq for Arena {
    fn eq(&self, _: &Arena) -> bool {
        true
    }
}

impl fmt::Debug for Arena {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Arena")
    }
}

/// What a face's exact integrals depend on besides its geometry, compared bit for bit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct IntegralKey([u64; 5], bool);

impl IntegralKey {
    pub(crate) fn new(c: Point3, scale: f64, rel: f64, reversed: bool) -> IntegralKey {
        IntegralKey([c.x, c.y, c.z, scale, rel].map(f64::to_bits), reversed)
    }
}

/// A face's volume contribution `⅓∬ (p − anchor)·n dA` at the rough tolerance, and `∬ n dA`, which
/// moves it to any other centre.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FaceVolume {
    pub anchor: Point3,
    pub volume: f64,
    pub vector_area: Vec3,
}

/// One memo per face of an arena. Never part of equality: two arenas with the same entities are
/// equal whatever either has worked out about them.
#[derive(Clone, Default)]
pub(crate) struct Memos(pub Vec<Arc<FaceMemo>>);

impl PartialEq for Memos {
    fn eq(&self, _: &Memos) -> bool {
        true
    }
}

impl fmt::Debug for Memos {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Memos({})", self.0.len())
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        geom::{Curve, Line, Plane, Surface},
        math::{Frame, Point3, Transform, Vec3},
        mesh, primitive,
        rays::{Rays, Side},
        topo::{Brep, CoedgeId, EdgeId, FaceId, VertexId},
    };
    use std::sync::Arc;

    fn block() -> Brep {
        primitive::block(&Frame::WORLD, Vec3::new(4.0, 3.0, 2.0), "b").unwrap()
    }

    type Change = (&'static str, fn(&mut Brep));

    #[test]
    fn every_change_to_an_arena_drops_what_was_kept_about_it() {
        let changes: Vec<Change> = vec![
            ("add_vertex", |b| {
                let _ = b.add_vertex(Point3::ZERO);
            }),
            ("add_edge", |b| {
                let (v, e) = (VertexId::at(0), VertexId::at(1));
                let line = Curve::Line(Line {
                    origin: Point3::ZERO,
                    dir: Vec3::X,
                });
                b.add_edge(line, (0.0, 1.0), v, e);
            }),
            ("add_degenerate_edge", |b| {
                b.add_degenerate_edge(VertexId::at(0), (0.0, 1.0));
            }),
            ("add_face", |b| {
                b.add_face(
                    Surface::Plane(Plane {
                        frame: Frame::WORLD,
                    }),
                    false,
                    [],
                );
            }),
            ("add_loop", |b| {
                let _ = b.add_loop(FaceId::at(0), Vec::new());
            }),
            ("add_shell", |b| {
                let _ = b.add_shell(Vec::new());
            }),
            ("add_solid", |b| {
                let _ = b.add_solid(Vec::new());
            }),
            ("pair", |b| b.pair(CoedgeId::at(0), CoedgeId::at(1))),
            ("set_beside", |b| {
                b.set_beside(CoedgeId::at(0), CoedgeId::at(1))
            }),
            ("pair_radial", |b| b.pair_radial()),
            ("face_mut", |b| {
                let _ = b.face_mut(FaceId::at(0));
            }),
            ("share_memo", |b| {
                b.share_memo(FaceId::at(0), Arc::default())
            }),
            ("set_vertex_tolerance", |b| {
                b.set_vertex_tolerance(VertexId::at(0), 1e-3)
            }),
            ("set_edge_tolerance", |b| {
                b.set_edge_tolerance(EdgeId::at(0), 1e-3)
            }),
            ("transform", |b| {
                b.transform(&Transform::translation(Vec3::X))
            }),
            ("mirror", |b| {
                let m = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                b.transform_similar(m, Vec3::ZERO).unwrap();
            }),
            ("scale", |b| {
                let m = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
                b.transform_similar(m, Vec3::ZERO).unwrap();
            }),
            ("append", |b| {
                let _ = b.append(&block());
            }),
        ];
        let whole = block();
        assert!(crate::check::check(&whole).is_empty());
        assert_ne!(whole.sound().load(super::Ordering::Acquire), 0);
        let _ = whole.poles();
        let kept = mesh::seed_mesh(&whole).unwrap();
        let kept_light = whole.arena.light.get().unwrap().clone();
        for (name, change) in changes {
            let mut b = whole.clone();
            assert!(Arc::ptr_eq(&mesh::seed_mesh(&b).unwrap(), &kept), "{name}");
            assert!(
                Arc::ptr_eq(b.arena.light.get().unwrap(), &kept_light),
                "{name}"
            );
            assert_ne!(b.sound().load(super::Ordering::Acquire), 0, "{name}");
            assert!(b.arena.light.get().unwrap().poles.get().is_some(), "{name}");
            change(&mut b);
            assert!(b.arena.heavy.get().is_none(), "{name}");
            assert!(b.arena.light.get().is_none(), "{name}");
            // The solid it was copied from stays as it was, and so does what is kept about it.
            assert!(
                Arc::ptr_eq(&mesh::seed_mesh(&whole).unwrap(), &kept),
                "{name}"
            );
            assert!(
                Arc::ptr_eq(whole.arena.light.get().unwrap(), &kept_light),
                "{name}"
            );
            assert_ne!(whole.sound().load(super::Ordering::Acquire), 0, "{name}");
            assert!(
                whole.arena.light.get().unwrap().poles.get().is_some(),
                "{name}"
            );
        }
    }

    #[test]
    fn an_arena_and_what_is_kept_about_it_cross_threads() {
        fn crosses<T: Send + Sync>() {}
        crosses::<Brep>();
        crosses::<crate::distance::Nearest>();
    }

    #[test]
    fn a_solid_asked_then_moved_answers_for_where_it_now_stands() {
        let mut b = block();
        let p = Point3::new(1.0, 1.0, 1.0);
        let side = |b: &Brep, p: Point3| Rays::new(b).unwrap().side(p);
        assert_eq!(side(&b, p), Side::Inside);
        let before = b.clone();
        // Slid 10 along x.
        b.transform(&Transform::translation(Vec3::new(10.0, 0.0, 0.0)));
        assert_eq!(side(&b, p), Side::Outside);
        assert_eq!(side(&b, Point3::new(11.0, 1.0, 1.0)), Side::Inside);
        // Mirrored in the plane x = 0: from x in [10, 14] to [-14, -10].
        let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        b.transform_similar(mirror, Vec3::ZERO).unwrap();
        assert_eq!(side(&b, Point3::new(11.0, 1.0, 1.0)), Side::Outside);
        assert_eq!(side(&b, Point3::new(-11.0, 1.0, 1.0)), Side::Inside);
        // Doubled about the origin: x in [-28, -20], y in [0, 6], z in [0, 4].
        let double = [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]];
        b.transform_similar(double, Vec3::ZERO).unwrap();
        assert_eq!(side(&b, Point3::new(-11.0, 1.0, 1.0)), Side::Outside);
        assert_eq!(side(&b, Point3::new(-24.0, 5.0, 3.0)), Side::Inside);
        assert_eq!(side(&b, Point3::new(-20.0, 5.0, 3.0)), Side::On);
        // The copy taken before any of it still stands where the solid did.
        assert_eq!(side(&before, p), Side::Inside);
        let d = crate::distance::closest(
            &before,
            &crate::distance::Selection::body(&before),
            &b,
            &crate::distance::Selection::body(&b),
        );
        assert!((d.unwrap().distance - 20.0).abs() <= 1e-9);
    }

    fn assert_post_query_clone_shares_arena(body: &Brep, probes: &[(Point3, Side)]) {
        let rays = Rays::new(body).unwrap();
        for &(p, want) in probes {
            assert_eq!(rays.side(p), want);
        }
        let shared = body.clone();
        assert!(Arc::ptr_eq(
            body.arena.heavy.get().unwrap(),
            shared.arena.heavy.get().unwrap()
        ));
        assert!(Arc::ptr_eq(
            body.arena.light.get().unwrap(),
            shared.arena.light.get().unwrap()
        ));
        let shared_rays = Rays::new(&shared).unwrap();
        for &(p, want) in probes {
            assert_eq!(shared_rays.side(p), want);
        }
    }

    #[test]
    fn checked_solid_clone_does_not_pin_rays_cache_on_original() {
        use std::f64::consts::PI;

        let b = primitive::block(&Frame::WORLD, Vec3::new(40.0, 20.0, 15.0), "box").unwrap();
        let edges: Vec<_> = b.edge_ids().collect();
        let fb = crate::blend::fillet_edges(&b, &edges, 3.0, "f").unwrap();
        let hole = primitive::cylinder(
            &Frame::new(Point3::new(20.0, 10.0, -2.0), Vec3::Z, Vec3::X).unwrap(),
            4.0,
            20.0,
            "h",
        )
        .unwrap();
        let body = crate::boolean::difference(&fb, &hole).unwrap();
        assert!(crate::check::check(&body).is_empty());
        assert!(
            body.arena.heavy.get().is_none(),
            "check must not initialise ArenaMemo before a query runs"
        );

        let probe = Point3::new(20.0, 10.0, 7.5);
        let (clone_side, clone_content) = {
            let clone = body.clone();
            assert!(crate::check::check(&clone).is_empty());
            let rays = Rays::new(&clone).unwrap();
            let s = rays.side(probe);
            assert!(clone.arena.heavy.get().is_some());
            (s, clone.content())
        };
        assert!(
            body.arena.heavy.get().is_none(),
            "dropping a queried clone must not leave ArenaMemo populated on an unqueried original"
        );
        assert_eq!(body.content(), clone_content);
        assert_eq!(body.face_count(), 27);
        assert_eq!(clone_side, Side::Outside);
        // Steiner volume of (34 x 14 x 9) + ball(r=3), less the through cylinder(r=4, h=15).
        let expected_vol = 9732.0 + 309.0 * PI;
        assert!((crate::measure::volume(&body) - expected_vol).abs() <= 1e-5);

        assert_post_query_clone_shares_arena(&body, &[(probe, clone_side)]);
    }

    #[test]
    fn multi_loop_face_poles_do_not_pin_rays_cache_on_original() {
        use crate::math::Vec2;
        use crate::profile::{NamedSegment as S, Profile, ProfileLoop};
        use std::f64::consts::PI;

        let mut loops = Vec::with_capacity(101);
        let corners = [
            Vec2::new(0.0, 0.0),
            Vec2::new(100.0, 0.0),
            Vec2::new(100.0, 100.0),
            Vec2::new(0.0, 100.0),
        ];
        loops.push(ProfileLoop {
            segments: (0..4)
                .map(|i| S::line(corners[i], corners[(i + 1) % 4], &format!("e{i}")))
                .collect(),
        });
        for iy in 0..10 {
            for ix in 0..10 {
                let c = Vec2::new(5.0 + ix as f64 * 10.0, 5.0 + iy as f64 * 10.0);
                loops.push(ProfileLoop {
                    segments: vec![
                        S::arc(c, 2.0, 0.0, -PI, &format!("h_{ix}_{iy}_a")),
                        S::arc(c, 2.0, -PI, -PI, &format!("h_{ix}_{iy}_b")),
                    ],
                });
            }
        }
        let mut body =
            crate::sweep::extrude(&Profile { loops }, &Frame::WORLD, 4.0, "plate").unwrap();
        assert!(body.arena.heavy.get().is_none());
        let multi = body
            .face_ids()
            .find(|&f| body.face(f).loops.len() > 8)
            .unwrap();
        // Reset caches so this check isolates `face_poles` from `extrude`'s internal `check`.
        body.changed();
        assert!(body.face_poles(multi).is_empty());
        assert!(body.arena.light.get().is_some());
        assert!(
            body.arena.heavy.get().is_none(),
            "face_poles on a multi-loop face must not initialise ArenaMemo"
        );

        let probe_in = Point3::new(50.0, 50.0, 2.0);
        let probe_out = Point3::new(5.0, 5.0, 2.0);
        let (clone_sides, clone_content) = {
            let clone = body.clone();
            let rays = Rays::new(&clone).unwrap();
            let s = (rays.side(probe_in), rays.side(probe_out));
            assert!(clone.arena.heavy.get().is_some());
            (s, clone.content())
        };
        assert!(
            body.arena.heavy.get().is_none(),
            "dropping a queried clone of a multi-loop solid must not populate original's ArenaMemo"
        );
        assert_eq!(body.content(), clone_content);
        assert_eq!(body.face_count(), 206);
        assert_eq!(clone_sides, (Side::Inside, Side::Outside));
        let expected_vol = 4.0 * (10000.0 - 400.0 * PI);
        assert!((crate::measure::volume(&body) - expected_vol).abs() <= 1e-5);

        assert_post_query_clone_shares_arena(
            &body,
            &[(probe_in, Side::Inside), (probe_out, Side::Outside)],
        );
    }
}
