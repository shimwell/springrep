//! Hidden-line drawings: a solid's edges and the outlines of its curved faces seen along a
//! direction, each cut into the stretches the viewer sees and those the solid hides.
//!
//! Visibility along a curve changes only where, seen from the viewer, it passes behind another
//! edge or outline, or meets one. So every stroke (an edge between faces that meet at an angle,
//! or an outline where the line of sight grazes a curved face, trimmed to the face) is cut where
//! its projection crosses another's, directly for a circle and a line or two circles in parallel planes,
//! and by Newton's method from the crossing chords. It is also cut where
//! another stroke ends on it. Each piece between cuts is then seen or hidden throughout, and the
//! exact ray caster decides which at its middle, far from where the line of sight grazes anything.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::{
    ctx::Ctx,
    error::{Error, Result},
    geom::{
        Circle, Curve, Extrusion, Line, Revolution, Surface, Torus,
        bernstein::{bernstein_roots, binomial},
    },
    math::{Frame, Point3, Transform, Vec2, Vec3},
    measure::{bbox, in_face, uv_bounds, uv_polygons},
    numeric::solve_dense,
    rays::Rays,
    tol,
    topo::{Brep, EdgeId, FaceId},
};

/// A drawing's polylines, in space: the stretches seen and the stretches hidden.
#[derive(Clone, Debug, Default)]
#[non_exhaustive]
pub struct Drawing {
    pub visible: Vec<Vec<Point3>>,
    pub hidden: Vec<Vec<Point3>>,
}

/// What a piece of a scene's drawing comes from, in its body.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Source {
    Edge(EdgeId),
    /// The curved face whose outline it is.
    Outline(FaceId),
}

/// The role a stroke plays in the drawing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kind {
    /// An edge between faces that meet at an angle, or on a sheet's boundary.
    Sharp,
    /// An edge between faces that meet smoothly.
    Smooth,
    /// A face outline or a smooth edge grazed along its whole length.
    Outline,
}

/// A stretch of one stroke of [`scene`], seen or hidden throughout. Its points are always given,
/// and its curve wherever a kernel curve represents the stroke.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Piece {
    /// The index of its body in the bodies passed in; `source` names an entity of that body.
    pub body: usize,
    pub source: Source,
    pub kind: Kind,
    pub visible: bool,
    pub points: Vec<Point3>,
    /// The kernel curve and the parameters the stroke runs between: every edge's, and every
    /// outline's but a torus's seen off its axis and off square to it.
    pub curve: Option<(Curve, f64, f64)>,
}

/// One curve of the drawing over `[t0, t1]`, and the faces it lies on: an edge's two, or the one
/// an outline grazes.
struct Stroke {
    curve: StrokeCurve,
    t0: f64,
    t1: f64,
    faces: Vec<FaceId>,
    source: Source,
    kind: Kind,
}

#[derive(Clone, Debug)]
enum StrokeCurve {
    Kernel(Curve),
    TorusOutline(TorusOutline),
}

impl StrokeCurve {
    fn eval(&self, t: f64) -> Point3 {
        match self {
            StrokeCurve::Kernel(c) => c.eval(t),
            StrokeCurve::TorusOutline(o) => o.d1(t).0,
        }
    }

    fn d1(&self, t: f64) -> (Point3, Vec3) {
        match self {
            StrokeCurve::Kernel(c) => c.d1(t),
            StrokeCurve::TorusOutline(o) => o.d1(t),
        }
    }
}

/// Where the line of sight grazes a ring torus seen off its axis and off square to it: the points
/// `(u, v)` of `torus` with `tan v = −slope·sin(u − u0)`, the radial at `u0` square to the view.
#[derive(Clone, Debug)]
struct TorusOutline {
    torus: Surface,
    u0: f64,
    slope: f64,
    parameter: OutlineParameter,
}

#[derive(Clone, Copy, Debug)]
enum OutlineParameter {
    /// The spine angle `u`, with `v` on the outer or the inner half of the tube.
    SpineAngle { inner: bool },
    /// The tube angle `v`, near `u0`, where the outline turns round the tube faster than `u` turns.
    TubeAngle,
}

impl TorusOutline {
    fn d1(&self, t: f64) -> (Point3, Vec3) {
        let ((u, du), (v, dv)) = match self.parameter {
            OutlineParameter::SpineAngle { inner } => {
                let (sin, cos) = (t - self.u0).sin_cos();
                let tan_v = -self.slope * sin;
                let half = if inner { PI } else { 0.0 };
                let dv = -self.slope * cos / (1.0 + tan_v * tan_v);
                ((t, 1.0), (tan_v.atan() + half, dv))
            }
            OutlineParameter::TubeAngle => {
                let sin = -t.tan() / self.slope;
                let du = -1.0 / (self.slope * t.cos().powi(2) * (1.0 - sin * sin).sqrt());
                ((self.u0 + sin.asin(), du), (t, 1.0))
            }
        };
        let (p, su, sv) = self.torus.d1(u, v);
        (p, su * du + sv * dv)
    }
}

/// The drawing of `b` looking along `direction`, every chord within `tolerance` of its curve.
pub fn hidden_lines(b: &Brep, direction: Vec3, tolerance: f64) -> Result<Drawing> {
    let d = direction
        .unit()
        .ok_or_else(|| Error::InvalidInput("a view needs a direction".into()))?;
    let mut out = Drawing::default();
    if b.solid_ids().next().is_none() {
        return Ok(out);
    }
    draw(
        &Ctx::NONE,
        b,
        d,
        tolerance,
        None,
        |_, visible, _, _, points| {
            if visible {
                out.visible.push(points);
            } else {
                out.hidden.push(points);
            }
        },
    )?;
    Ok(out)
}

/// The drawing of `bodies` together looking along `direction`, each solid or sheet hiding what
/// lies behind it in any of them, as pieces that name the edge or face of their own body they
/// come from. With `smooth`, smooth edges that are not outlines are drawn too.
/// The bodies may touch but must not intersect: union intersecting bodies first.
pub fn scene(
    bodies: &[&Brep],
    direction: Vec3,
    tolerance: f64,
    smooth: bool,
) -> Result<Vec<Piece>> {
    scene_in(&Ctx::NONE, bodies, direction, tolerance, smooth)
}

pub(crate) fn scene_in(
    ctx: &Ctx,
    bodies: &[&Brep],
    direction: Vec3,
    tolerance: f64,
    smooth: bool,
) -> Result<Vec<Piece>> {
    let d = direction
        .unit()
        .ok_or_else(|| Error::InvalidInput("a view needs a direction".into()))?;
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(Error::InvalidInput(
            "a drawing's tolerance must be finite and above 0".into(),
        ));
    }
    let mut all = Brep::new();
    let mut scene = Scene {
        edges: Vec::new(),
        faces: Vec::new(),
        scales: Vec::new(),
        smooth,
    };
    for (i, b) in bodies.iter().enumerate() {
        ctx.poll()?;
        all.append(b);
        scene.edges.extend(b.edge_ids().map(|e| (i, e)));
        scene.faces.extend(b.face_ids().map(|f| (i, f)));
        scene.scales.push(bbox(b).diagonal().max(1.0));
    }
    let mut out = Vec::new();
    draw(
        ctx,
        &all,
        d,
        tolerance,
        Some(&scene),
        |s, visible, a, z, points| {
            let (body, source) = scene.source(s.source);
            out.push(Piece {
                body,
                source,
                kind: s.kind,
                visible,
                points,
                curve: match &s.curve {
                    StrokeCurve::Kernel(c) => Some((c.clone(), a, z)),
                    StrokeCurve::TorusOutline(_) => None,
                },
            });
        },
    )?;
    Ok(out)
}

struct Scene {
    edges: Vec<(usize, EdgeId)>,
    faces: Vec<(usize, FaceId)>,
    scales: Vec<f64>,
    smooth: bool,
}

impl Scene {
    fn source(&self, source: Source) -> (usize, Source) {
        match source {
            Source::Edge(edge) => {
                let (body, edge) = self.edges[edge.index()];
                (body, Source::Edge(edge))
            }
            Source::Outline(face) => {
                let (body, face) = self.faces[face.index()];
                (body, Source::Outline(face))
            }
        }
    }
}

fn draw(
    ctx: &Ctx,
    b: &Brep,
    d: Vec3,
    tolerance: f64,
    scene: Option<&Scene>,
    mut emit: impl FnMut(&Stroke, bool, f64, f64, Vec<Point3>),
) -> Result<()> {
    if b.face_count() == 0 {
        return Ok(());
    }
    let scale = bbox(b).diagonal().max(1.0);
    let view = Frame::new(Point3::ZERO, d, d.any_perpendicular())?;
    let flat = |p: Point3| {
        let l = view.to_local(p);
        Vec2::new(l.x, l.y)
    };
    let strokes = strokes(
        ctx,
        b,
        d,
        tolerance,
        scene.is_some_and(|scene| scene.smooth),
    )?;

    // Each stroke's samples, close enough for the tolerance, and their projections.
    let mut samples = Vec::with_capacity(strokes.len());
    let mut flats: Vec<Vec<Vec2>> = Vec::with_capacity(strokes.len());
    for s in &strokes {
        ctx.poll()?;
        let mut ts = Vec::new();
        sample(&|t| s.curve.eval(t), s.t0, s.t1, tolerance, 0, &mut ts);
        ts.push(s.t1);
        flats.push(ts.iter().map(|&t| flat(s.curve.eval(t))).collect());
        samples.push(ts);
    }

    // Where each stroke is cut: crossings with the others' projections, and their ends on it.
    let mut cuts: Vec<Vec<f64>> = vec![Vec::new(); strokes.len()];
    let near = 1e-9 * scale;
    for i in 0..strokes.len() {
        ctx.poll()?;
        for j in 0..strokes.len() {
            if i == j {
                continue;
            }
            ctx.poll()?;
            let (a, b) = (&strokes[i], &strokes[j]);
            if let Some(crossings) = circle_line_crossings(a, b, &view) {
                for (circle, line) in crossings {
                    cuts[i].push(circle);
                    cuts[j].push(line);
                }
            } else if let Some(crossings) = parallel_circle_crossings(a, b, &view) {
                cuts[i].extend(crossings);
            }
            for (k, w) in flats[i].windows(2).enumerate() {
                ctx.poll()?;
                for (l, x) in flats[j].windows(2).enumerate() {
                    if let Some((sa, _)) = chords_cross(w[0], w[1], x[0], x[1]) {
                        let ta = samples[i][k] + (samples[i][k + 1] - samples[i][k]) * sa;
                        let tb = samples[j][l] + (samples[j][l + 1] - samples[j][l]) * 0.5;
                        if let Some(t) = pin_crossing(&strokes[i], &strokes[j], ta, tb, &flat) {
                            cuts[i].push(t);
                        }
                    }
                }
            }
            let sj = &strokes[j];
            for end in [sj.curve.eval(sj.t0), sj.curve.eval(sj.t1)] {
                if let Some(t) = foot(&strokes[i], &samples[i], end, &flat)
                    && flat(strokes[i].curve.eval(t)).dist(flat(end)) <= near
                {
                    cuts[i].push(t);
                }
            }
        }
    }

    let rays = Rays::new(b)?;
    let far = 1e3 * scale;
    let on_sheet = |f: FaceId| b.face(f).shell.is_none_or(|sh| b.shell(sh).solid.is_none());
    let hidden = |s: &Stroke, p: Point3| {
        let body = scene.map_or(0, |scene| scene.source(s.source).0);
        let eps = 1e-9 * scene.map_or(scale, |scene| scene.scales[body]);
        let advance = 100.0 * eps;
        let off = s
            .faces
            .iter()
            .filter(|&&f| scene.is_none() || !on_sheet(f))
            .map(|&f| outward(b, f, p))
            .fold(Vec3::ZERO, |a, n| a + n)
            .unit_or_zero();
        let origin = p + (off - d) * advance;
        let Some(scene) = scene else {
            return Some(
                rays.cast(origin, -d, (0.0, far))
                    .is_ok_and(|hits| hits.iter().any(|h| h.normal.dot(-d) > 1e-9)),
            );
        };

        let own_body = |f: FaceId| scene.faces[f.index()].0 == body;
        // Solid exits are found beside the stroke. Sheets and other bodies use its sightline.
        let own_exit = rays
            .crossings(origin, -d, (0.0, far))
            .into_iter()
            .any(|h| own_body(h.face) && !on_sheet(h.face) && h.normal.dot(-d) > 1e-9);
        if own_exit {
            return Some(true);
        }
        let mut grazes = false;
        for h in rays.crossings(p, -d, (tol::LINEAR, far)) {
            if own_body(h.face) && (!on_sheet(h.face) || h.t < advance) {
                continue;
            }
            if h.normal.dot(d).abs() > tol::TANGENT {
                return Some(true);
            }
            grazes = true;
        }
        (!grazes).then_some(false)
    };

    for (i, s) in strokes.iter().enumerate() {
        ctx.poll()?;
        let span = s.t1 - s.t0;
        let mut ts: Vec<f64> = cuts[i]
            .iter()
            .copied()
            .filter(|&t| (t - s.t0) * span.signum() > 1e-9 * span.abs())
            .filter(|&t| (s.t1 - t) * span.signum() > 1e-9 * span.abs())
            .collect();
        ts.push(s.t0);
        ts.push(s.t1);
        ts.sort_by(|x, y| ((x - s.t0) / span).total_cmp(&((y - s.t0) / span)));
        ts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * span.abs().max(1.0));
        // Consecutive pieces of one visibility join.
        let mut runs: Vec<(bool, f64, f64)> = Vec::new();
        for w in ts.windows(2) {
            ctx.poll()?;
            let mid = s.curve.eval(0.5 * (w[0] + w[1]));
            // A ray through an isolated projected touch does not hide the span around it.
            let h = hidden(s, mid).unwrap_or_else(|| {
                [0.25, 0.75].into_iter().all(|u| {
                    let p = s.curve.eval(w[0] + u * (w[1] - w[0]));
                    hidden(s, p).unwrap_or(true)
                })
            });
            match runs.last_mut() {
                Some(last) if last.0 == h => last.2 = w[1],
                _ => runs.push((h, w[0], w[1])),
            }
        }
        for (h, a, z) in runs {
            ctx.poll()?;
            let mut pts: Vec<f64> = samples[i]
                .iter()
                .copied()
                .filter(|&t| ((t - a) / span) > 1e-12 && ((z - t) / span) > 1e-12)
                .collect();
            pts.insert(0, a);
            pts.push(z);
            emit(s, !h, a, z, pts.iter().map(|&t| s.curve.eval(t)).collect());
        }
    }
    Ok(())
}

/// Edges other than seams and unrequested smooth edges, and the outlines that lie on each face
/// between the edges already drawn there.
fn strokes(ctx: &Ctx, b: &Brep, d: Vec3, tolerance: f64, all_smooth: bool) -> Result<Vec<Stroke>> {
    let mut edges = Vec::new();
    for e in b.edge_ids() {
        ctx.poll()?;
        let edge = b.edge(e);
        let Some(c) = &edge.curve else { continue };
        let faces: Vec<FaceId> = b
            .coedge_ids()
            .filter(|&co| b.coedge(co).edge == e)
            .map(|co| b.coedge_face(co))
            .collect();
        if faces.len() == 2 && faces[0] == faces[1] {
            continue;
        }
        let (t0, t1) = edge.range;
        let mid = c.eval(0.5 * (t0 + t1));
        let is_smooth = faces.len() == 2 && smooth(b, faces[0], faces[1], mid);
        let grazed =
            is_smooth && grazed_all_along(b, [faces[0], faces[1]], c, t0, t1, d, tolerance);
        if is_smooth && !grazed && !all_smooth {
            continue;
        }
        edges.push(Stroke {
            curve: StrokeCurve::Kernel(c.clone()),
            t0,
            t1,
            faces,
            source: Source::Edge(e),
            kind: match (is_smooth, grazed) {
                (false, _) => Kind::Sharp,
                (true, true) => Kind::Outline,
                (true, false) => Kind::Smooth,
            },
        });
    }
    let mut out = Vec::new();
    for f in b.face_ids() {
        ctx.poll()?;
        let s = &b.face(f).surface;
        let polys = uv_polygons(b, f);
        let face_edges: Vec<&Stroke> = edges.iter().filter(|e| e.faces.contains(&f)).collect();
        for (curve, t0, t1) in outlines(b, f, &polys, d) {
            let on = |t: f64| {
                let (p, along) = curve.d1(t);
                (matches!(s, Surface::Revolution(_)) || in_face(s, &polys, s.project(p)).is_some())
                    && !runs_along(p, along, &face_edges)
            };
            let mut ts = Vec::new();
            sample(&|t| curve.eval(t), t0, t1, tolerance, 0, &mut ts);
            ts.push(t1);
            let inside: Vec<bool> = ts.iter().map(|&t| on(t)).collect();
            // Each change of membership pinned by bisection.
            let pin = |mut a: f64, mut z: f64, la: bool| {
                for _ in 0..80 {
                    let m = 0.5 * (a + z);
                    if on(m) == la {
                        a = m;
                    } else {
                        z = m;
                    }
                }
                0.5 * (a + z)
            };
            let mut start = inside[0].then_some(ts[0]);
            for k in 0..ts.len() - 1 {
                if inside[k] != inside[k + 1] {
                    let t = pin(ts[k], ts[k + 1], inside[k]);
                    match start.take() {
                        Some(a) => out.push(Stroke {
                            curve: curve.clone(),
                            t0: a,
                            t1: t,
                            faces: vec![f],
                            source: Source::Outline(f),
                            kind: Kind::Outline,
                        }),
                        None => start = Some(t),
                    }
                }
            }
            if let Some(a) = start {
                out.push(Stroke {
                    curve: curve.clone(),
                    t0: a,
                    t1: ts[ts.len() - 1],
                    faces: vec![f],
                    source: Source::Outline(f),
                    kind: Kind::Outline,
                });
            }
        }
    }
    edges.extend(out);
    edges.retain(|s| (s.t1 - s.t0).abs() > 0.0);
    Ok(edges)
}

/// Whether the line of sight along `d` grazes both faces at every sample of `c` over `[t0, t1]`.
/// An edge seen end on would draw a point, and one between two planes would lie along their other
/// edges, so neither counts.
fn grazed_all_along(
    b: &Brep,
    faces: [FaceId; 2],
    c: &Curve,
    t0: f64,
    t1: f64,
    d: Vec3,
    tolerance: f64,
) -> bool {
    let seen_end_on = matches!(c, Curve::Line(l) if l.dir.cross(d).norm() <= tol::TANGENT);
    let between_planes = faces
        .iter()
        .all(|&f| matches!(b.face(f).surface, Surface::Plane(_)));
    if seen_end_on || between_planes {
        return false;
    }
    let mut ts = Vec::new();
    sample(&|t| c.eval(t), t0, t1, tolerance, 0, &mut ts);
    ts.push(t1);
    ts.into_iter().all(|t| {
        let p = c.eval(t);
        faces
            .iter()
            .all(|&f| outward(b, f, p).dot(d).abs() <= tol::TANGENT)
    })
}

fn runs_along(p: Point3, along: Vec3, edges: &[&Stroke]) -> bool {
    let Some(along) = along.unit() else {
        return false;
    };
    edges.iter().any(|e| {
        let StrokeCurve::Kernel(curve) = &e.curve else {
            return false;
        };
        let t = curve.project(p, e.t0.min(e.t1), e.t0.max(e.t1));
        let (q, tangent) = curve.d1(t);
        q.dist(p) <= tol::LINEAR
            && tangent
                .unit()
                .is_some_and(|u| u.cross(along).norm() <= tol::TANGENT)
    })
}

/// Face `f`'s outward unit normal at its point nearest `p`.
fn outward(b: &Brep, f: FaceId, p: Point3) -> Vec3 {
    let s = &b.face(f).surface;
    let uv = crate::measure::face_params(b, f, p);
    let n = s.normal(uv.x, uv.y);
    if b.face(f).reversed { -n } else { n }
}

/// Whether faces `f` and `g` meet smoothly at `p`: their outward normals agree there.
fn smooth(b: &Brep, f: FaceId, g: FaceId, p: Point3) -> bool {
    let (n, m) = (outward(b, f, p), outward(b, g, p));
    n.cross(m).norm() <= 1e-7 && n.dot(m) > 0.0
}

fn grazing_angles(view: Vec3, half_angle: f64) -> Option<[f64; 2]> {
    // In the surface frame, n(u)·view vanishes where x cos(u) + y sin(u) = axial.
    let (sin, cos) = half_angle.sin_cos();
    let (x, y, axial) = (view.x * cos, view.y * cos, view.z * sin);
    let amplitude = x.hypot(y);
    if amplitude <= axial.abs() + tol::ANGULAR {
        return None;
    }
    let phase = y.atan2(x);
    let spread = (axial / amplitude).acos();
    Some([phase - spread, phase + spread])
}

/// The curves on face `f`'s surface where the line of sight along `d` grazes it, each over a
/// parameter range that covers the face: generators of a cylinder, cone or extrusion cut where
/// the face's loops cross them, the great circle of a ball, circles of a ring torus seen along or
/// square to its axis within `tol::ANGULAR` and its two branches from any other view, and
/// parallels and meridians of a revolution seen along or square to its axis. Spindle and horn tori
/// and other surfaces have none drawn.
fn outlines(b: &Brep, f: FaceId, polys: &[Vec<Vec2>], d: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
    let s = &b.face(f).surface;
    let us = match s {
        Surface::Cylinder(c) => grazing_angles(c.frame.dir_to_local(d), 0.0).map(Vec::from),
        Surface::Cone(c) => grazing_angles(c.frame.dir_to_local(d), c.half_angle).map(Vec::from),
        Surface::Extrusion(e) => {
            let (lo, hi) = uv_bounds(polys);
            Some(extrusion_grazing(e, d, lo.x, hi.x))
        }
        Surface::Sphere(sp) => {
            let Ok(frame) = Frame::new(sp.frame.origin, d, d.any_perpendicular()) else {
                return Vec::new();
            };
            let circle = Circle {
                frame,
                radius: sp.radius,
            };
            return vec![(StrokeCurve::Kernel(Curve::Circle(circle)), 0.0, TAU)];
        }
        Surface::Torus(t) if t.major > t.minor => return torus_outlines(t, d),
        Surface::Revolution(r) => return revolution_outlines(s, r, polys, d),
        _ => return Vec::new(),
    };
    us.into_iter()
        .flatten()
        .flat_map(|u| generator_on_face(s, polys, u))
        .collect()
}

/// The stretches of the generator at `u` that lie on the face bounded by `polys`, cut where the
/// loops cross it so a hole shorter than a sampling step is not bridged.
fn generator_on_face(s: &Surface, polys: &[Vec<Vec2>], u: f64) -> Vec<(StrokeCurve, f64, f64)> {
    parameter_line_on_face(s, polys, u, true)
        .into_iter()
        .filter_map(|(v0, v1)| {
            let (line, len) = Line::through(s.eval(u, v0), s.eval(u, v1))?;
            Some((StrokeCurve::Kernel(Curve::Line(line)), 0.0, len))
        })
        .collect()
}

/// The ranges on a face where `fixed` is its constant u or v parameter.
fn parameter_line_on_face(
    s: &Surface,
    polys: &[Vec<Vec2>],
    fixed: f64,
    fixed_u: bool,
) -> Vec<(f64, f64)> {
    let coordinates = |uv: Vec2| if fixed_u { uv } else { Vec2::new(uv.y, uv.x) };
    let (lo, hi) = uv_bounds(polys);
    let (lo, hi) = (coordinates(lo), coordinates(hi));
    let period = if fixed_u { s.u_period() } else { s.v_period() };
    let positions: Vec<f64> = match period {
        Some(period) => {
            let k0 = ((lo.x - fixed) / period).floor() as i64;
            let k1 = ((hi.x - fixed) / period).ceil() as i64;
            (k0..=k1).map(|k| fixed + k as f64 * period).collect()
        }
        None => vec![fixed],
    };
    let mut cuts = vec![lo.y, hi.y];
    for poly in polys {
        for (&a, &b) in poly.iter().zip(poly.iter().cycle().skip(1)) {
            let (a, b) = (coordinates(a), coordinates(b));
            for &x in &positions {
                if (a.x <= x) != (b.x <= x) {
                    cuts.push(a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x));
                }
            }
        }
    }
    cuts.sort_by(f64::total_cmp);
    let on_face_or_boundary = |t: f64| {
        [fixed, fixed - tol::ANGULAR, fixed + tol::ANGULAR]
            .iter()
            .any(|&x| in_face(s, polys, coordinates(Vec2::new(x, t))).is_some())
    };
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in cuts
        .windows(2)
        .filter(|w| w[1] > w[0] && on_face_or_boundary(0.5 * (w[0] + w[1])))
    {
        match runs.last_mut() {
            Some(run) if run.1 == w[0] => run.1 = w[1],
            _ => runs.push((w[0], w[1])),
        }
    }
    runs
}

fn extrusion_grazing(e: &Extrusion, d: Vec3, u0: f64, u1: f64) -> Vec<f64> {
    // (c′ × dir) · d = c′ · (dir × d).
    let across = e.dir.cross(d);
    let magnitude = across.norm();
    if magnitude <= tol::ANGULAR || u1 <= u0 {
        return Vec::new();
    }
    turning_points(&e.curve, across / magnitude, u0, u1)
}

/// The parameters of `c` in `[u0, u1]` where its slope along the unit vector `across` changes
/// sign, a closed curve searched over one period from `u0`.
fn turning_points(c: &Curve, across: Vec3, u0: f64, u1: f64) -> Vec<f64> {
    let full_period = c.period().filter(|&p| u1 - u0 >= p * (1.0 - tol::ANGULAR));
    let u1 = full_period.map_or(u1, |p| u0 + p);

    let mut ends = vec![u0];
    ends.extend(c.breakpoints(u0, u1));
    ends.push(u1);
    let mut cuts = vec![u0];
    for span in ends.windows(2) {
        cuts.extend(slope_roots(c, across, span[0], span[1]));
        cuts.push(span[1]);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let side = |u| {
        let tangent = c.d1(u).1;
        let slope = tangent.dot(across) / tangent.norm();
        if slope.abs() > tol::ANGULAR {
            slope.signum()
        } else {
            0.0
        }
    };
    let sides: Vec<_> = cuts
        .windows(2)
        .map(|w| {
            let mid = w[0].midpoint(w[1]);
            // The middle can itself be a stationary inflection.
            match side(mid) {
                0.0 => match side(w[0].midpoint(mid)) {
                    0.0 => side(mid.midpoint(w[1])),
                    sign => sign,
                },
                sign => sign,
            }
        })
        .collect();
    // A root rounded beside a knot leaves a stretch too short to have a side between them.
    let signed: Vec<_> = sides
        .iter()
        .zip(&cuts)
        .filter(|(s, _)| **s != 0.0)
        .collect();
    let mut roots: Vec<_> = signed
        .windows(2)
        .filter_map(|w| (w[0].0 * w[1].0 < 0.0).then_some(*w[1].1))
        .collect();
    if full_period.is_some()
        && signed
            .first()
            .zip(signed.last())
            .is_some_and(|((a, _), (b, _))| *a * *b < 0.0)
    {
        roots.push(u0);
    }
    roots
}

fn slope_roots(curve: &Curve, across: Vec3, a: f64, b: f64) -> Vec<f64> {
    let (degree, rational) = match curve {
        Curve::BSpline(s) => (s.degree() - 1, None),
        Curve::Nurbs(r) if r.weights().is_some() => (2 * r.degree() - 2, Some(r)),
        Curve::Nurbs(r) => (r.degree() - 1, None),
        _ => return curve.extremes(across, a, b),
    };
    // The slope times the squared denominator has degree at most 2p − 2. Sampling inside
    // the span avoids taking the derivative of the adjoining span at a knot.
    let count = degree + 1;
    let nodes: Vec<_> = (0..count)
        .map(|j| (j as f64 + 0.5) / count as f64)
        .collect();
    let parameters: Vec<_> = nodes.iter().map(|&s| a + (b - a) * s).collect();
    let weights: Vec<_> = parameters
        .iter()
        .map(|&t| rational.map_or(1.0, |r| r.weight(t)))
        .collect();
    // The common scale keeps the squares finite without changing the roots.
    let scale = weights.iter().copied().fold(0.0_f64, f64::max);
    let values: Vec<_> = parameters
        .iter()
        .zip(&weights)
        .map(|(&t, &w)| curve.d1(t).1.dot(across) * (w / scale).powi(2))
        .collect();
    let basis = nodes
        .iter()
        .flat_map(|&s| {
            (0..count).map(move |k| {
                binomial(degree, k) * s.powi(k as i32) * (1.0 - s).powi((degree - k) as i32)
            })
        })
        .collect();
    let mut roots = Vec::new();
    if let Ok(coefficients) = solve_dense(basis, values, count, 1) {
        bernstein_roots(&coefficients, a, b, 32, &mut roots);
    }
    roots
}

fn revolution_outlines(
    s: &Surface,
    r: &Revolution,
    polys: &[Vec<Vec2>],
    d: Vec3,
) -> Vec<(StrokeCurve, f64, f64)> {
    let a = r.axis;
    let axial = a.cross(d).norm() <= tol::ANGULAR;
    if !axial && a.dot(d).abs() > tol::ANGULAR {
        return Vec::new();
    }
    let (lo, hi) = uv_bounds(polys);
    if lo.y >= hi.y {
        return Vec::new();
    }
    let Some(mut radial) = r.meridian_radial() else {
        return Vec::new();
    };
    let off_axis = |p: Point3| {
        let q = p - r.origin;
        q - a * q.dot(a)
    };
    let signed_radius = |p| off_axis(p).dot(radial);
    match &r.curve {
        Curve::BSpline(b)
            if b.control_points()
                .iter()
                .any(|&p| signed_radius(p) < -tol::LINEAR) =>
        {
            return Vec::new();
        }
        Curve::Nurbs(n)
            if n.control_points()
                .iter()
                .any(|&p| signed_radius(p) < -tol::LINEAR) =>
        {
            return Vec::new();
        }
        Curve::BSpline(_) | Curve::Nurbs(_) => (),
        _ => {
            let (min, max) = [lo.y, hi.y]
                .into_iter()
                .chain(r.curve.extremes(radial, lo.y, hi.y))
                .map(|v| signed_radius(r.curve.eval(v)))
                .fold((0.0_f64, 0.0_f64), |(min, max), x| (min.min(x), max.max(x)));
            if min < -tol::LINEAR {
                if max > tol::LINEAR {
                    return Vec::new();
                }
                radial = -radial;
            }
        }
    }
    let azimuth = a.cross(radial);
    let levels = turning_points(&r.curve, if axial { radial } else { a }, lo.y, hi.y);
    let mut out = Vec::new();
    for &v in &levels {
        let p = r.curve.eval(v);
        let off = off_axis(p);
        let radius = off.norm();
        if radius > tol::LINEAR {
            let x = off / radius;
            let frame = Frame {
                origin: p - off,
                x,
                y: a.cross(x),
                z: a,
            };
            let circle = StrokeCurve::Kernel(Curve::Circle(Circle { frame, radius }));
            for (start, end) in parameter_line_on_face(s, polys, v, false) {
                out.push((circle.clone(), start, end));
            }
        }
    }
    if !axial {
        let facing = (-radial.dot(d)).atan2(azimuth.dot(d));
        for u in [facing, facing + PI] {
            let turned =
                StrokeCurve::Kernel(r.curve.transformed(&Transform::rotation(r.origin, a, u)));
            for (start, end) in parameter_line_on_face(s, polys, u, true) {
                let mut from = start;
                // The parallels touch the meridians in projection without crossing.
                for cut in levels.iter().copied().filter(|&v| v > start && v < end) {
                    out.push((turned.clone(), from, cut));
                    from = cut;
                }
                out.push((turned.clone(), from, end));
            }
        }
    }
    out
}

fn torus_outlines(t: &Torus, d: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
    let axis = t.frame.z;
    let whole = |frame, radius| {
        let circle = Curve::Circle(Circle { frame, radius });
        (StrokeCurve::Kernel(circle), 0.0, TAU)
    };
    if axis.cross(d).norm() <= tol::ANGULAR {
        return vec![
            whole(t.frame, t.major + t.minor),
            whole(t.frame, t.major - t.minor),
        ];
    }
    if axis.dot(d).abs() > tol::ANGULAR {
        return oblique_torus_outlines(t, d);
    }
    let across = axis.cross(d).unit_or_zero();
    let mut out = Vec::new();
    for side in [-1.0, 1.0] {
        out.push(whole(t.frame.translated(axis * (side * t.minor)), t.major));
        let tube = Curve::Circle(Circle {
            frame: Frame {
                origin: t.frame.origin + across * (side * t.major),
                x: axis,
                y: across,
                z: axis.cross(across),
            },
            radius: t.minor,
        });
        // Split where the tube touches the offset circles, which in projection is tangential, so
        // no crossing would cut it there.
        out.push((StrokeCurve::Kernel(tube.clone()), 0.0, PI));
        out.push((StrokeCurve::Kernel(tube), PI, TAU));
    }
    out
}

fn oblique_torus_outlines(t: &Torus, d: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
    let view = t.frame.dir_to_local(d);
    let slope = view.x.hypot(view.y) / view.z;
    let u0 = view.y.atan2(view.x) - FRAC_PI_2;
    // `ψ = u − u0`. Along the outline `dv/dψ = −slope·cos ψ / (1 + slope²·sin²ψ)`, which is ±1
    // where `sin²ψ = (√(5 + 4·slope²) − 3) / (2·slope²)`, and steeper nearer `ψ = 0` and `π`.
    let turning_reach = (slope.abs() > 1.0).then(|| {
        let slope2 = slope * slope;
        (((5.0 + 4.0 * slope2).sqrt() - 3.0) / (2.0 * slope2))
            .sqrt()
            .asin()
    });
    // Seen along `d`, the spine is an ellipse of semi-axes `a` and `b`, and the inner branch its
    // inward offset by `minor`. That has a cusp where the ellipse's radius of curvature
    // `(a²·sin²ψ + b²·cos²ψ)^(3/2) / (a·b)` equals `minor`.
    let (a, b) = (t.major, t.major * view.z.abs());
    let cusp_sin2 = ((a * b * t.minor).cbrt().powi(2) - b * b) / (a * a - b * b);
    let cusp = (cusp_sin2 > 0.0 && cusp_sin2 < 1.0).then(|| cusp_sin2.sqrt().asin());
    let torus = Surface::Torus(t.clone());
    let piece = |u0, slope, parameter, t0, t1| {
        let outline = TorusOutline {
            torus: torus.clone(),
            u0,
            slope,
            parameter,
        };
        (StrokeCurve::TorusOutline(outline), t0, t1)
    };
    let mut out = Vec::new();
    for inner in [false, true] {
        let spine_angle = OutlineParameter::SpineAngle { inner };
        let tube_angle = |psi: f64| (-slope * psi.sin()).atan() + if inner { PI } else { 0.0 };
        let mut cuts: Vec<f64> = turning_reach
            .into_iter()
            .chain(cusp.filter(|_| inner))
            .flat_map(|psi| [-psi, psi, PI - psi, PI + psi])
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let Some(&first) = cuts.first() else {
            out.push(piece(u0, slope, spine_angle, u0, u0 + TAU));
            continue;
        };
        cuts.push(first + TAU);
        for w in cuts.windows(2) {
            let middle = 0.5 * (w[0] + w[1]);
            let turn = PI * (middle / PI).round();
            if turning_reach.is_some_and(|reach| (middle - turn).abs() < reach) {
                // The same curve, written about the nearer of `u0` and `u0 + π`.
                let slope = if turn == 0.0 { slope } else { -slope };
                let (t0, t1) = (tube_angle(w[0]), tube_angle(w[1]));
                out.push(piece(u0 + turn, slope, OutlineParameter::TubeAngle, t0, t1));
            } else {
                out.push(piece(u0, slope, spine_angle, u0 + w[0], u0 + w[1]));
            }
        }
    }
    out
}

/// The parameters on a circle and a line segment where their projections cross.
fn circle_line_crossings(circle: &Stroke, line: &Stroke, view: &Frame) -> Option<Vec<(f64, f64)>> {
    let (StrokeCurve::Kernel(Curve::Circle(c)), StrokeCurve::Kernel(Curve::Line(line_curve))) =
        (&circle.curve, &line.curve)
    else {
        return None;
    };
    let flat = |v: Vec3| Vec2::new(v.dot(view.x), v.dot(view.y));
    let dir = flat(line_curve.dir);
    let speed = dir.norm();
    if speed * (line.t1 - line.t0).abs() <= tol::LINEAR {
        return Some(Vec::new());
    }
    let along = dir / speed;
    let origin = flat(c.frame.origin - line.curve.eval(line.t0));
    let x = flat(c.frame.x * c.radius);
    let y = flat(c.frame.y * c.radius);
    // Signed distance to the line is origin × along + a cos(t) + b sin(t).
    let (a, b) = (x.cross(along), y.cross(along));
    let (distance, amplitude) = (along.cross(origin), a.hypot(b));
    if amplitude - distance.abs() <= tol::LINEAR {
        return Some(Vec::new());
    }
    let phase = b.atan2(a);
    let spread = (distance / amplitude).acos();
    let (line_lo, line_hi) = (line.t0.min(line.t1), line.t0.max(line.t1));
    let crossings = [phase - spread, phase + spread]
        .into_iter()
        .filter_map(|angle| {
            let t = circle_parameter(circle, angle)?;
            let point = origin + x * t.cos() + y * t.sin();
            let u = line.t0 + point.dot(along) / speed;
            (u >= line_lo - tol::param(speed) && u <= line_hi + tol::param(speed)).then_some((t, u))
        })
        .collect();
    Some(crossings)
}

fn circle_parameter(stroke: &Stroke, angle: f64) -> Option<f64> {
    let (lo, hi) = (stroke.t0.min(stroke.t1), stroke.t0.max(stroke.t1));
    let t = lo + (angle - lo).rem_euclid(TAU);
    (t <= hi).then_some(t)
}

/// The projected crossings of circles in parallel planes seen from off those planes.
fn parallel_circle_crossings(a: &Stroke, b: &Stroke, view: &Frame) -> Option<Vec<f64>> {
    let (StrokeCurve::Kernel(Curve::Circle(first)), StrokeCurve::Kernel(Curve::Circle(second))) =
        (&a.curve, &b.curve)
    else {
        return None;
    };
    let normal = first.frame.z;
    let incidence = normal.dot(view.z);
    if incidence.abs() <= tol::ANGULAR
        || normal.cross(second.frame.z).norm() * second.radius > tol::LINEAR * incidence.abs()
    {
        return None;
    }
    // Looking along the view direction puts both circles in the same plane without distorting either.
    let between = second.frame.origin - first.frame.origin;
    let centres = between - view.z * (between.dot(normal) / incidence);
    let (r1, r2) = (first.radius, second.radius);
    let distance = centres.norm();
    if r1 + r2 - distance <= tol::LINEAR || distance - (r1 - r2).abs() <= tol::LINEAR {
        return Some(Vec::new());
    }
    // Subtract the two circle equations to find the common chord's distance along the centre line.
    let along = (distance + (r1 - r2) * (r1 + r2) / distance) * 0.5;
    let height = ((r1 - along) * (r1 + along)).max(0.0).sqrt();
    let dir = centres / distance;
    let middle = dir * along;
    let half_chord = normal.cross(dir) * height;
    let parameter = |s: &Stroke, circle: &Circle, offset: Vec3| {
        let angle = offset.dot(circle.frame.y).atan2(offset.dot(circle.frame.x));
        circle_parameter(s, angle)
    };
    Some(
        [middle - half_chord, middle + half_chord]
            .into_iter()
            .filter_map(|point| {
                parameter(b, second, point - centres)?;
                parameter(a, first, point)
            })
            .collect(),
    )
}

/// Where chords `ab` and `cd` cross, as fractions along each, if they do.
fn chords_cross(a: Vec2, b: Vec2, c: Vec2, d: Vec2) -> Option<(f64, f64)> {
    let (r, s) = (b - a, d - c);
    let den = r.cross(s);
    if den.abs() <= 1e-300 {
        return None;
    }
    let q = c - a;
    let (t, u) = (q.cross(s) / den, q.cross(r) / den);
    ((0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u)).then_some((t, u))
}

/// The parameter on `a` where its projection crosses `b`'s, by Newton's method on the two
/// parameters from `(ta, tb)`; `None` where it does not settle within both strokes.
fn pin_crossing(
    a: &Stroke,
    b: &Stroke,
    mut ta: f64,
    mut tb: f64,
    flat: &dyn Fn(Point3) -> Vec2,
) -> Option<f64> {
    let flat_d = |v: Vec3| flat(v + Point3::ZERO) - flat(Point3::ZERO);
    for _ in 0..50 {
        let (pa, da) = a.curve.d1(ta);
        let (pb, db) = b.curve.d1(tb);
        let r = flat(pa) - flat(pb);
        let (ja, jb) = (flat_d(da), -flat_d(db));
        let det = ja.cross(jb);
        if det.abs() <= 1e-300 {
            return None;
        }
        // Solve ja·x + jb·y = −r.
        let (x, y) = ((-r).cross(jb) / det, ja.cross(-r) / det);
        ta += x;
        tb += y;
        if x.abs() <= 1e-15 * (1.0 + ta.abs()) && y.abs() <= 1e-15 * (1.0 + tb.abs()) {
            break;
        }
    }
    let within = |s: &Stroke, t: f64| {
        let (lo, hi) = (s.t0.min(s.t1), s.t0.max(s.t1));
        t >= lo - 1e-12 && t <= hi + 1e-12
    };
    let gap = flat(a.curve.eval(ta)).dist(flat(b.curve.eval(tb)));
    (within(a, ta) && within(b, tb) && gap <= 1e-9 * (1.0 + flat(a.curve.eval(ta)).norm()))
        .then_some(ta)
}

/// The parameter of the point of stroke `s` nearest `p` seen along the view: the nearest sample,
/// refined by Newton's method on the projected distance.
fn foot(s: &Stroke, ts: &[f64], p: Point3, flat: &dyn Fn(Point3) -> Vec2) -> Option<f64> {
    let q = flat(p);
    let mut t = *ts.iter().min_by(|&&x, &&y| {
        flat(s.curve.eval(x))
            .dist(q)
            .total_cmp(&flat(s.curve.eval(y)).dist(q))
    })?;
    let flat_d = |v: Vec3| flat(v + Point3::ZERO) - flat(Point3::ZERO);
    let (lo, hi) = (s.t0.min(s.t1), s.t0.max(s.t1));
    for _ in 0..30 {
        let (c, d1) = s.curve.d1(t);
        let h = 1e-6 * (1.0 + t.abs());
        let d2 = (flat_d(s.curve.d1(t + h).1) - flat_d(s.curve.d1(t - h).1)) * (0.5 / h);
        let (r, g) = (flat(c) - q, flat_d(d1));
        let df = g.dot(g) + r.dot(d2);
        if df <= 0.0 {
            break;
        }
        let step = r.dot(g) / df;
        t = (t - step).clamp(lo, hi);
        if step.abs() <= 1e-15 * (1.0 + t.abs()) {
            break;
        }
    }
    Some(t)
}

/// Parameters from `t0` toward `t1`, `t1` left out, close enough that each chord's middle and
/// quarter points lie within half the tolerance of it; at least sixteen.
fn sample(
    at: &dyn Fn(f64) -> Point3,
    t0: f64,
    t1: f64,
    tolerance: f64,
    depth: u32,
    out: &mut Vec<f64>,
) {
    let (a, b) = (at(t0), at(t1));
    let off = |t: f64| {
        let p = at(t);
        match (b - a).unit() {
            Some(u) => (p - a).cross(u).norm(),
            None => p.dist(a),
        }
    };
    let worst = [0.25, 0.5, 0.75]
        .iter()
        .map(|&f| off(t0 + (t1 - t0) * f))
        .fold(0.0, f64::max);
    if depth >= 4 && (worst <= 0.5 * tolerance || depth >= 24) {
        out.push(t0);
        return;
    }
    let m = 0.5 * (t0 + t1);
    sample(at, t0, m, tolerance, depth + 1, out);
    sample(at, m, t1, tolerance, depth + 1, out);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitive;

    #[test]
    fn each_closed_extrusion_outline_is_drawn_once_from_the_face_start() {
        let curve = crate::geom::NurbsCurve::new(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
            vec![Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y, Vec3::X],
            None,
        )
        .unwrap();
        let mut body = Brep::default();
        let face = body.add_face(
            Surface::Extrusion(Box::new(crate::geom::Extrusion {
                curve: Curve::Nurbs(Box::new(curve)),
                dir: Vec3::Z,
            })),
            false,
            [],
        );
        // The diamond's y extrema are its two tips. Start the face at the positive tip.
        for end in [5.0, 7.0] {
            let polys = [vec![
                Vec2::new(1.0, 0.0),
                Vec2::new(end, 0.0),
                Vec2::new(end, 2.0),
                Vec2::new(1.0, 2.0),
            ]];
            let strokes = outlines(&body, face, &polys, Vec3::X);
            assert_generators(&strokes, [FRAC_PI_2, -FRAC_PI_2], 1.0, 1.0);
        }
    }

    #[test]
    fn a_meridian_across_the_axis_or_off_its_plane_draws_no_outline() {
        let ellipse = crate::geom::Ellipse {
            frame: Frame::new(Point3::new(2.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
            major: 4.0,
            minor: 1.0,
        };
        // Every sample at a multiple of 1/8 is in the XZ plane, the middle control point is not.
        let ctrl = [
            (3.0, 0.0, 0.0),
            (3.0, 0.0, 0.25),
            (3.0, 0.5, 0.3125),
            (3.0, 0.0, 0.375),
            (3.0, 0.0, 1.0),
        ]
        .map(|(x, y, z)| Point3::new(x, y, z));
        let knots = vec![0.0, 0.0, 0.25, 0.3125, 0.375, 1.0, 1.0];
        let spline = crate::geom::BSpline::new(1, knots, ctrl.to_vec()).unwrap();
        for (curve, top, d) in [
            (Curve::Ellipse(ellipse), TAU, -Vec3::Z),
            (Curve::BSpline(spline), 1.0, Vec3::Y),
        ] {
            let mut body = Brep::default();
            let surface = crate::geom::Revolution {
                curve,
                origin: Point3::ZERO,
                axis: Vec3::Z,
            };
            let face = body.add_face(Surface::Revolution(Box::new(surface)), false, []);
            let polys = [vec![
                Vec2::new(0.0, 0.0),
                Vec2::new(TAU, 0.0),
                Vec2::new(TAU, top),
                Vec2::new(0.0, top),
            ]];
            assert!(outlines(&body, face, &polys, d).is_empty());
        }
    }

    fn lateral_face(body: &Brep) -> FaceId {
        body.face_ids()
            .find(|&f| {
                matches!(
                    body.face(f).surface,
                    Surface::Cylinder(_) | Surface::Cone(_)
                )
            })
            .unwrap()
    }

    fn lateral_outlines(body: &Brep, direction: Vec3) -> Vec<(StrokeCurve, f64, f64)> {
        let face = lateral_face(body);
        outlines(body, face, &uv_polygons(body, face), direction)
    }

    fn assert_generators(
        outlines: &[(StrokeCurve, f64, f64)],
        angles: [f64; 2],
        bottom: f64,
        top: f64,
    ) {
        assert_eq!(outlines.len(), angles.len(), "{outlines:?}");
        for angle in angles {
            let radial = Frame::WORLD.radial(angle);
            let foot = radial * bottom;
            let tip = radial * top + Vec3::Z * 2.0;
            assert!(
                outlines.iter().any(|(curve, lo, hi)| {
                    let (a, b) = (curve.eval(*lo), curve.eval(*hi));
                    (a.dist(foot) <= tol::LINEAR && b.dist(tip) <= tol::LINEAR)
                        || (b.dist(foot) <= tol::LINEAR && a.dist(tip) <= tol::LINEAR)
                }),
                "missing generator at {angle}: {outlines:?}"
            );
        }
    }

    #[test]
    fn a_cylinder_draws_a_generator_at_an_interior_sample() {
        let body = primitive::cylinder(&Frame::WORLD, 5.0, 2.0, "post").unwrap();
        let angle = TAU * 120.0 / 720.0;
        let direction = Frame::WORLD.radial(angle).cross(Vec3::Z);
        assert_generators(
            &lateral_outlines(&body, direction),
            [angle, angle + TAU / 2.0],
            5.0,
            5.0,
        );
    }

    #[test]
    fn a_cone_draws_both_generators_at_adjacent_samples() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let step = TAU / 720.0;
        // Along this view the slope-one cone grazes at 0 and at step.
        let direction = Vec3::new(1.0, (step / 2.0).tan(), 1.0).unit().unwrap();
        assert_generators(&lateral_outlines(&body, direction), [0.0, step], 2.0, 4.0);
    }

    #[test]
    fn an_oblique_view_of_a_cone_draws_its_two_grazing_generators() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let angle = TAU / 6.0;
        assert_generators(
            &lateral_outlines(&body, Vec3::new(1.0, 0.0, 0.5).unit().unwrap()),
            [-angle, angle],
            2.0,
            4.0,
        );
    }

    #[test]
    fn a_view_along_a_cone_generator_draws_no_lateral_outline() {
        let body = primitive::cone(&Frame::WORLD, 2.0, 4.0, 2.0, "cone").unwrap();
        let direction = body.face(lateral_face(&body)).surface.d1(0.0, 0.0).2;
        assert!(lateral_outlines(&body, direction).is_empty());
    }

    #[test]
    fn a_scene_canceled_at_its_second_poll_is_canceled() {
        let cube = primitive::block(&Frame::WORLD, Vec3::new(10.0, 10.0, 10.0), "cube").unwrap();
        let drawn = crate::ctx::draw::scene(
            &crate::ctx::Ctx::canceling_at(2),
            &[&cube],
            -Vec3::Z,
            0.01,
            false,
        );
        assert!(matches!(drawn, Err(Error::Canceled)));
    }

    #[test]
    fn an_axial_view_of_a_tilted_cylinder_draws_no_generators() {
        let frame = Frame::new(Vec3::ZERO, Vec3::new(1.0, 2.0, 3.0), Vec3::X).unwrap();
        let body = primitive::cylinder(&frame, 5.0, 2.0, "post").unwrap();
        assert!(lateral_outlines(&body, frame.z).is_empty());
    }
}
