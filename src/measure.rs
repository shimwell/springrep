//! Area, volume, mass properties and tight bounding box, from the exact geometry rather than a
//! mesh.
//!
//! A face integral `∬ F du dv` over the trimmed parameter domain becomes a boundary integral by
//! Green's theorem: `∮ G dv` with `G(u, v) = ∫ F(s, v) ds` from a fixed `u`, or `−∮ H du` with the
//! inner integral along `v`. The inner integral runs along the parameter in which the flux and the
//! moments are a low-order polynomial or trigonometric polynomial, so a fixed Gauss rule is exact
//! to rounding for them. The area's integrand, `|su × sv|`, is neither on a spline or a ruled
//! surface, nor along the curve a surface is turned from, and there the rule's pieces are halved
//! until the area settles. The boundary integral is adaptive.

mod sample;
mod section;
mod slice;
pub(crate) mod twins;

pub(crate) use sample::edge_length_in;
pub use sample::{
    edge_length, extent, face_extent, face_samples, face_uv_bounds, solid_area, solid_bbox,
};
pub use section::{SectionEdge, section, section_area, section_curves};
pub use slice::{SliceCurve, slice, slices};

use std::{
    f64::consts::{FRAC_PI_2, TAU},
    sync::atomic::{AtomicUsize, Ordering},
};

use crate::{
    Error, Result,
    check::coedge_params,
    ctx::{Ctx, Stage},
    geom::{Curve, IsoLine, NurbsSurface, Patch, Surface, revolution_poles},
    math::{Aabb, Frame, Point3, Vec2, Vec3},
    numeric::{KRONROD_7, KRONROD_15, gauss, solve2},
    threads, tol,
    topo::{
        Brep, CoedgeId, EdgeId, FaceId, FaceVolume, IntegralKey, LoopId, PCurve, SolidId, VertexId,
        pcurve::{spline_rate, spline_uv},
    },
};

/// Whether a face's inner integral runs along v, the lowest value its loops reach along that
/// parameter, where every inner integral starts, and the span they reach along the other; `None`
/// for a face without loops.
fn inner_start(b: &Brep, f: FaceId) -> Option<(bool, f64, (f64, f64))> {
    let face = b.face(f);
    let inner_v = match &face.surface {
        Surface::Extrusion(_) | Surface::Ruled(_) => true,
        // The inner rule runs once per knot span, so it runs along the parameter with fewer.
        Surface::Nurbs(n) => n.span_counts().1 < n.span_counts().0,
        _ => false,
    };
    // Any start serves, since the inner integral from one start differs from that from another by
    // a function of the outer parameter alone, which integrates to nothing round a closed loop.
    // The lowest the loops reach keeps the inner integrals short.
    let (mut lo, mut has) = (f64::INFINITY, false);
    let (mut out_lo, mut out_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let tables = pcurve_tables(b, f);
    for (&lp, tables) in face.loops.iter().zip(tables) {
        for (&co, table) in b.lp(lp).coedges.iter().zip(tables) {
            let uvs = if table.is_empty() {
                b.coedge_uvs(co, &coedge_params(b, co, 4))
            } else {
                table.clone()
            };
            for uv in uvs {
                let (inner, outer) = if inner_v { (uv.y, uv.x) } else { (uv.x, uv.y) };
                lo = lo.min(inner);
                (out_lo, out_hi) = (out_lo.min(outer), out_hi.max(outer));
                has = true;
            }
        }
    }
    has.then_some((inner_v, lo, (out_lo, out_hi)))
}

/// `∫ F` along the inner parameter from `lo` to `to` at the other parameter `at`, by a Gauss rule
/// of `order` on each smooth piece no longer than a turn, `F` given the point and `su × sv`.
///
/// The rule is exact to rounding for an integrand that is a polynomial or a trigonometric
/// polynomial along the piece, as the flux and the moments are. The area's, `|su × sv|`, is
/// neither on a spline, along a ruled surface's rulings or along the curve a surface is turned
/// from, and there `settle` names it: its place in `F` and the tolerance, per unit of the other
/// parameter, the integral is wanted to. Each piece is then settled to its share ([`settled`]).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn inner_rule<const K: usize>(
    s: &Surface,
    iso: Option<&IsoLine<'_>>,
    inner_v: bool,
    order: usize,
    (lo, at, to): (f64, f64, f64),
    density: &dyn Fn(Point3, Vec3) -> [f64; K],
    settle: Option<Settle<'_>>,
) -> [f64; K] {
    let (a, z) = (lo.min(to), lo.max(to));
    let bp = if inner_v {
        s.v_breakpoints(a, z)
    } else {
        s.u_breakpoints(a, z)
    };
    // The pieces run from `lo` through the breakpoints in the direction of travel to `to`; most
    // surfaces have none, and the cuts are walked without a list of their own.
    let nb = bp.len();
    let cut = |k: usize| match k {
        0 => lo,
        _ if k > nb => to,
        _ if to >= lo => bp[k - 1],
        _ => bp[nb - k],
    };
    // Only an angle needs pieces no longer than a turn. A plane's parameters, the v of an
    // extrusion, a ruled surface, a cylinder or a cone and a spline's are lengths or arbitrary,
    // and the integrand is one polynomial piece between cuts however long that is: a part metres
    // across is not thousands of turns.
    let turns = match s {
        Surface::Plane(_) | Surface::Nurbs(_) => false,
        Surface::Extrusion(_) | Surface::Ruled(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
            !inner_v
        }
        Surface::Revolution(r) => {
            !inner_v || matches!(r.curve, Curve::Circle(_) | Curve::Ellipse(_))
        }
        _ => true,
    };
    debug_assert!(settle.is_none_or(|st| st.tail.len() == order));
    // The rule over `(x0, x1)`, and where an area is to be settled, what the last two Legendre
    // coefficients of the polynomial through its values there add to the integral at most.
    let rule = |x0: f64, x1: f64| -> ([f64; K], f64) {
        let (m, h) = ((x0 + x1) * 0.5, (x1 - x0) * 0.5);
        let mut sum = [0.0; K];
        let mut last = [0.0; 2];
        for (k, &(x, wt)) in gauss(order).iter().enumerate() {
            let q = m + h * x;
            let (p, su, sv) = match iso {
                Some(line) => line.d1(q),
                None if inner_v => s.d1(at, q),
                None => s.d1(q, at),
            };
            let d = density(p, su.cross(sv));
            for i in 0..K {
                sum[i] += wt * h * d[i];
            }
            if let Some(st) = settle {
                last[0] += st.tail[k][0] * d[st.area];
                last[1] += st.tail[k][1] * d[st.area];
            }
        }
        (sum, h * (last[0].abs() + last[1].abs()))
    };
    let mut sum = [0.0; K];
    for piece in 0..=nb {
        let w = [cut(piece), cut(piece + 1)];
        let n_chunks = if turns {
            ((w[1] - w[0]).abs() / TAU).ceil().max(1.0) as usize
        } else {
            1
        };
        for k in 0..n_chunks {
            let x0 = w[0] + (w[1] - w[0]) * k as f64 / n_chunks as f64;
            let x1 = w[0] + (w[1] - w[0]) * (k + 1) as f64 / n_chunks as f64;
            let whole = rule(x0, x1);
            let part = match settle {
                // Each piece has the share of the tolerance that it has of the way.
                Some(st) if to != lo => {
                    let tol = st.tol * ((x1 - x0) / (to - lo)).abs();
                    settled(&rule, st.area, (x0, x1), whole, tol, 0)
                }
                _ => whole.0,
            };
            for i in 0..K {
                sum[i] += part[i];
            }
        }
    }
    sum
}

/// What [`inner_rule`] settles: the area's place among the values, the tolerance per unit of the
/// other parameter that it is wanted to, and [`tail_weights`] for the rule's order.
#[derive(Clone, Copy)]
struct Settle<'a> {
    area: usize,
    tol: f64,
    tail: &'a [[f64; 2]],
}

/// For each point of the Gauss rule of `n` points, its weight `w` times `(2k + 1)·Pₖ` at it for
/// `k` = `n − 2` and `n − 1`: summed against the values of `F` there, they give `2cₖ`, the
/// coefficients of `Pₖ` in the polynomial of degree `n − 1` through those values, which is all
/// the rule sees of `F` (`cₖ = (2k + 1)/2 ∫ F Pₖ` over `(−1, 1)`, and the rule is exact for that
/// polynomial times `Pₖ`). `Pₖ` is by Bonnet's recursion, `kPₖ = (2k − 1)x Pₖ₋₁ − (k − 1)Pₖ₋₂`.
fn tail_weights(n: usize) -> Vec<[f64; 2]> {
    gauss(n)
        .iter()
        .map(|&(x, w)| {
            let (mut below, mut at) = (1.0, x);
            for k in 2..n {
                let next = ((2 * k - 1) as f64 * x * at - (k - 1) as f64 * below) / k as f64;
                (below, at) = (at, next);
            }
            [w * (2 * n - 3) as f64 * below, w * (2 * n - 1) as f64 * at]
        })
        .collect()
}

/// How many times over an adaptive rule halves a piece before it takes what it has: a piece is
/// then a millionth of the one it began with.
const DEEPEST: u32 = 20;

/// `∫ F` over `(a, b)`, `whole` by `rule` over all of it, with its value at `area` settled to
/// `tol`.
///
/// The `n` values of a Gauss rule fix the polynomial of degree `n − 1` through them, and the
/// rule integrates `F` exactly where `F` is a polynomial of degree `2n − 1`. Written in Legendre
/// polynomials, `F = Σ cₖ Pₖ`, the rule's error is that of the terms past `2n − 1`. Where `F` is
/// analytic about the piece the coefficients fall geometrically, so where the last two the rule
/// sees, `cₙ₋₂` and `cₙ₋₁`, add at most `tol` over the piece, `2h·(|cₙ₋₂| + |cₙ₋₁|)` with `h` its
/// half-length, the terms past `2n − 1` add far less, and `whole` is taken as it is (Gonnet, "A
/// review of error estimation in adaptive quadrature", ACM Computing Surveys 44, 2012, surveys
/// such estimates). Beside a point where `su × sv` nearly vanishes those two stay large.
///
/// Otherwise the rule is taken on each half of the piece, and where the two halves' sum agrees
/// with `whole`, that miss bounds the error of `whole` and, the rule's error falling fast as its
/// piece shrinks, more than bounds the halves'. Their sum is taken, exact as `whole` is for the
/// polynomials among the other values. Otherwise each half is settled to half of `tol`. Rounding
/// is allowed for as [`adapt_k`] allows for it.
fn settled<const K: usize>(
    rule: &dyn Fn(f64, f64) -> ([f64; K], f64),
    area: usize,
    (a, b): (f64, f64),
    (whole, tail): ([f64; K], f64),
    tol: f64,
    depth: u32,
) -> [f64; K] {
    let floor = ROUNDING * whole[area].abs();
    if tail <= tol.max(floor) {
        return whole;
    }
    let m = 0.5 * (a + b);
    let (l, r) = (rule(a, m), rule(m, b));
    if (l.0[area] + r.0[area] - whole[area]).abs() <= tol.max(floor) || depth >= DEEPEST {
        return std::array::from_fn(|i| l.0[i] + r.0[i]);
    }
    let x = settled(rule, area, (a, m), l, 0.5 * tol, depth + 1);
    let y = settled(rule, area, (m, b), r, 0.5 * tol, depth + 1);
    std::array::from_fn(|i| x[i] + y[i])
}

/// `∬ F du dv` over the face's trimmed parameter domain, through Green's theorem, each value to
/// its own tolerance in `tol`. `inner` is the integral along the inner parameter, from `lo` to
/// `to` at `at`. Once `halted` says so, the coedges left are not integrated, and the sum means
/// nothing.
#[allow(clippy::too_many_arguments)]
fn face_sum<const K: usize>(
    b: &Brep,
    f: FaceId,
    inner_v: bool,
    inner: &dyn Fn(f64, f64) -> [f64; K],
    polar: Option<&Polar<'_, K>>,
    tol: [f64; K],
    rel: f64,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    let mut total = [0.0; K];
    let (tables, holds) = (pcurve_tables(b, f), face_side_holds(b, f));
    for ((&lp, tables), holds) in b.face(f).loops.iter().zip(tables).zip(holds) {
        for ((&co, table), held) in b.lp(lp).coedges.iter().zip(tables).zip(holds) {
            if halted() {
                return total;
            }
            let held = held.as_deref();
            let v = coedge_integral(b, co, table, inner, inner_v, polar, tol, rel, held, halted);
            for i in 0..K {
                total[i] += v[i];
            }
        }
    }
    total
}

/// The face's area and its contribution `⅓∬ (p − c)·n dA` to the volume of its solid.
fn face_integrals(b: &Brep, f: FaceId, c: Point3, scale: f64, rel: f64) -> (f64, f64) {
    face_integrals_in(&Ctx::NONE, b, f, c, scale, rel).expect("a context never canceled")
}

/// [`face_integrals`] under `ctx`: [`Error::Canceled`] once it is canceled, and nothing kept.
fn face_integrals_in(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    c: Point3,
    scale: f64,
    rel: f64,
) -> Result<(f64, f64)> {
    let key = IntegralKey::new(c, scale, rel, b.face(f).reversed);
    if let Some((k, v)) = *b.memo(f).integrals.lock().unwrap()
        && k == key
    {
        return Ok(v);
    }
    let v = face_integrals_anew(ctx, b, f, c, scale, rel)?;
    *b.memo(f).integrals.lock().unwrap() = Some((key, v));
    Ok(v)
}

fn face_integrals_anew(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    c: Point3,
    scale: f64,
    rel: f64,
) -> Result<(f64, f64)> {
    // The rules along each coedge poll before each piece and each halving, a few dozen values
    // apart. Once the run is canceled no piece is integrated further, and the integral unwinds in
    // a moment, to be thrown away. Its parameter curves' tables are worked out before any value is
    // asked for.
    ctx.poll()?;
    let stopped = std::cell::Cell::new(false);
    let halted = || {
        if !stopped.get() && ctx.poll().is_err() {
            stopped.set(true);
        }
        stopped.get()
    };
    let face = b.face(f);
    let s = &face.surface;
    let sigma = if face.reversed { -1.0 } else { 1.0 };
    let Some((inner_v, lo, v_span)) = inner_start(b, f) else {
        return Ok((0.0, 0.0));
    };
    // Along the inner parameter a plane's and an extrusion's integrands are at most linear.
    // A rough integral settles only a sign, which a shorter rule along a smooth piece cannot flip.
    let order = if matches!(s, Surface::Plane(_) | Surface::Extrusion(_)) {
        8
    } else if rel > EXACT {
        12
    } else {
        24
    };
    let density = |p: Point3, n: Vec3| [n.norm(), (p - c).dot(n) / 3.0];
    // A rough integral's area is not asked for, and its rule stays as it is.
    let area_tol = rel.max(noise_floor(c, scale)) * scale * scale;
    let tail = tail_weights(24);
    let settle = |outer: f64| {
        (rel <= EXACT).then_some(Settle {
            area: 0,
            tol: area_tol / outer,
            tail: &tail,
        })
    };
    let along = settle(v_span.1 - v_span.0).filter(|_| unsettled_area(s));
    let inner = |at: f64, to: f64| -> [f64; 2] {
        let h = to - lo;
        match (s, inner_v) {
            // Along a plane's u and an extrusion's generators the normal is constant and the
            // point linear, so the inner integral has a closed form.
            (Surface::Plane(_), false) | (Surface::Extrusion(_), true) => {
                let (p, su, sv) = if inner_v { s.d1(at, lo) } else { s.d1(lo, at) };
                let n = su.cross(sv);
                let along = if inner_v { sv } else { su };
                let vol = ((p - c).dot(n) * h + along.dot(n) * h * h * 0.5) / 3.0;
                return [n.norm() * h, vol];
            }
            // Round a cylinder the normal is r·(a cos u + b sin u), a trigonometric polynomial
            // of degree one, as is the point.
            (Surface::Cylinder(cy), false) => {
                let f = &cy.frame;
                let r = cy.radius;
                let (a, b) = (f.y.cross(f.z), f.z.cross(f.x));
                let w = f.origin + f.z * at - c;
                let m = 0.5 * (lo + to);
                let (sm, cm) = m.sin_cos();
                let (s2m, c2m) = (2.0 * m).sin_cos();
                let sh2 = (0.5 * h).sin();
                let sh = h.sin();
                let int_cos = 2.0 * cm * sh2;
                let int_sin = 2.0 * sm * sh2;
                let int_cos2 = 0.5 * h + 0.5 * c2m * sh;
                let int_sin2 = 0.5 * h - 0.5 * c2m * sh;
                let int_sc = 0.5 * s2m * sh;
                let vol = r
                    * (w.dot(a) * int_cos
                        + w.dot(b) * int_sin
                        + r * (f.x.dot(a) * int_cos2
                            + (f.x.dot(b) + f.y.dot(a)) * int_sc
                            + f.y.dot(b) * int_sin2))
                    / 3.0;
                return [r * h, vol];
            }
            (Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_), false) => {
                if let Some(turned) = round_axis(s, at, (lo, to), c) {
                    return turned;
                }
            }
            _ => {}
        }
        let line = match s {
            Surface::Nurbs(n) => Some(n.iso(inner_v, at)),
            _ => None,
        };
        inner_rule(
            s,
            line.as_ref(),
            inner_v,
            order,
            (lo, at, to),
            &density,
            along,
        )
    };
    // A cone, sphere or torus in closed form; a surface turned from any other curve by the rules
    // along `v`, and then `u`, that its moments take.
    let across = |pole: f64, u: f64, v: f64| match meridian_from(s, pole, v) {
        Some((f, j)) => {
            let (su, cu) = u.sin_cos();
            axial(f, c, [1.0, cu, su, cu * cu, su * cu, su * su], j)
        }
        // Along the curve the surface is turned from, for a boundary that runs at most a turn
        // round the axis.
        None => inner_rule(s, None, true, 24, (pole, u, v), &density, settle(TAU)),
    };
    let corner = |pole: f64, u: f64, v: f64| match meridian_from(s, pole, v) {
        Some((f, j)) => axial(f, c, round_terms(lo, u), j),
        None => turn_rule(lo, u, 24, &|x| across(pole, x, v)),
    };
    let polar = Polar {
        poles: near_poles(s, v_span),
        across: &across,
        corner: &corner,
    };
    let rel = rel.max(noise_floor(c, scale));
    let tol = [rel * scale * scale, rel * scale * scale * scale];
    let [a, v] = face_sum(b, f, inner_v, &inner, Some(&polar), tol, rel, &halted);
    if stopped.get() {
        return Err(Error::Canceled);
    }
    Ok((sigma * a, v))
}

/// The circle a cylinder, cone, sphere or torus turns round its axis at the parameter `v`: its
/// frame, and `[ρ, ζ, ρ′, ζ′]`, its radius `ρ(v)` from the axis, its height `ζ(v)` along it and
/// their derivatives in `v`, so that the surface is `o + ρ·e(u) + ζ·z`, `e = x cos u + y sin u`;
/// `None` for any other surface.
fn meridian_point(s: &Surface, v: f64) -> Option<(&Frame, [f64; 4])> {
    Some(match s {
        Surface::Cylinder(k) => (&k.frame, [k.radius, v, 0.0, 1.0]),
        Surface::Cone(k) => {
            let (sa, ca) = k.half_angle.sin_cos();
            (&k.frame, [k.radius + v * sa, v * ca, sa, ca])
        }
        Surface::Sphere(k) => {
            let (sv, cv) = v.sin_cos();
            let r = k.radius;
            (&k.frame, [r * cv, r * sv, -r * sv, r * cv])
        }
        Surface::Torus(k) => {
            let (sv, cv) = v.sin_cos();
            let r = k.minor;
            (&k.frame, [k.major + r * cv, r * sv, -r * sv, r * cv])
        }
        _ => return None,
    })
}

/// `∫ |n| du` and `⅓∫ (p − c)·n du` round the axis of a cone, sphere or torus from `lo` to `to`
/// at the parameter `v`, `n = su × sv`, in closed form. Each is a circle `ρ(v)` from the axis at
/// the height `ζ(v)` turned through `u`: `p = o + ρ·e(u) + ζ·z` with `e = x cos u + y sin u`, so
/// `n = ρ·(ζ′·(a cos u + b sin u) − ρ′·x × y)` with `a = y × z` and `b = z × x`. The point and the
/// normal are trigonometric polynomials of degree one in `u`, and their product of degree two.
fn round_axis(s: &Surface, v: f64, (lo, to): (f64, f64), c: Point3) -> Option<[f64; 2]> {
    let (f, [rho, zeta, d_rho, d_zeta]) = match s {
        Surface::Cylinder(_) => return None,
        _ => meridian_point(s, v)?,
    };
    let (a, b, w) = (f.y.cross(f.z), f.z.cross(f.x), f.x.cross(f.y));
    let from = f.origin + f.z * zeta - c;
    let h = to - lo;
    let m = 0.5 * (lo + to);
    let (sm, cm) = m.sin_cos();
    let (s2m, c2m) = (2.0 * m).sin_cos();
    let (sh2, sh) = ((0.5 * h).sin(), h.sin());
    let (int_cos, int_sin) = (2.0 * cm * sh2, 2.0 * sm * sh2);
    let int_cos2 = 0.5 * h + 0.5 * c2m * sh;
    let int_sin2 = 0.5 * h - 0.5 * c2m * sh;
    let int_sc = 0.5 * s2m * sh;
    let along = d_zeta
        * (from.dot(a) * int_cos
            + from.dot(b) * int_sin
            + rho
                * (f.x.dot(a) * int_cos2
                    + (f.x.dot(b) + f.y.dot(a)) * int_sc
                    + f.y.dot(b) * int_sin2));
    let across = d_rho * (from.dot(w) * h + rho * (f.x.dot(w) * int_cos + f.y.dot(w) * int_sin));
    Some([
        rho.abs() * d_rho.hypot(d_zeta) * h,
        rho * (along - across) / 3.0,
    ])
}

/// A face's integrals past the poles of its surface, the points where `v` reaches the axis and
/// `u` is undefined. An edge passing a pole a small distance `d` away turns through half a turn of
/// `u` along a stretch of length about `d`, and the inner integral along `u` turns with it: a
/// feature in the boundary integrand far narrower than any rule spaces its points. Along `v` from
/// the pole instead, `H(u, v) = ∫ F dv` vanishes at the pole like `ρ²`, and `H du` is a smooth
/// form there (the radial primitive of Poincaré's lemma). A piece of a coedge near a pole takes
/// `∫ G dv = [Φ] − ∫ H du`, `Φ(u, v) = ∬ F` over `[lo, u] × [pole, v]`, since `dΦ = G dv + H du`.
struct Polar<'a, const K: usize> {
    /// The poles near enough the face to take, as values of `v`, ascending; with two, each piece
    /// takes the one on its side of their middle.
    poles: Vec<f64>,
    /// `H`: the integral along `v` from the pole, the first argument, at `u` to `v`.
    across: &'a dyn Fn(f64, f64, f64) -> [f64; K],
    /// `Φ`: `H` integrated along `u` from the face's inner start.
    corner: &'a dyn Fn(f64, f64, f64) -> [f64; K],
}

/// The poles of a face's surface no farther from the span of `v` the face's loops reach than that
/// span is long. Farther off, `u` turns along the boundary no faster than across the face, and the
/// inner integral along `u` serves.
fn near_poles(s: &Surface, (lo, hi): (f64, f64)) -> Vec<f64> {
    let mut poles = match s {
        Surface::Sphere(_) => vec![-FRAC_PI_2, FRAC_PI_2],
        Surface::Cone(k) if k.half_angle.sin() != 0.0 => vec![-k.radius / k.half_angle.sin()],
        Surface::Torus(k) if k.major.abs() <= k.minor => {
            let p = (-k.major / k.minor).acos();
            let mid = 0.5 * (lo + hi);
            [-p, p]
                .map(|p| p + TAU * ((mid - p) / TAU).round())
                .to_vec()
        }
        Surface::Revolution(r) => {
            let mid = 0.5 * (lo + hi);
            let period = r.curve.period();
            let shift = |p: f64| period.map_or(p, |w| p + w * ((mid - p) / w).round());
            revolution_poles(r).into_iter().map(shift).collect()
        }
        _ => Vec::new(),
    };
    poles.retain(|&p| (lo - p).max(p - hi) <= hi - lo);
    poles.sort_by(f64::total_cmp);
    poles.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    poles
}

/// The integrals along `v` from `from` to `v` of what the area and volume integrands of a cone,
/// sphere or torus weigh their terms in `u` by, as [`axial`] takes them, with the frame they are
/// in; `None` for any other surface. With `ρ(v)` and `ζ(v)` as in [`round_axis`]: `|ρ|·√(ρ′² +
/// ζ′²)`, then `ρρ′`, `ρρ′ζ`, `ρζ′`, `ρζζ′`, `ρ²ρ′` and `ρ²ζ′`. Between a pole and any `v` short of
/// the next, `ρ` keeps its sign.
fn meridian_from(s: &Surface, from: f64, v: f64) -> Option<(&Frame, [f64; 7])> {
    // A sphere is a torus about a centre circle of no radius.
    let round = |big: f64, r: f64, v: f64| {
        let (sv, cv) = v.sin_cos();
        let rho = big + r * cv;
        let half = 0.5 * (v + sv * cv);
        [
            r * (big * v + r * sv),
            0.5 * rho * rho,
            -big * r * r * (v - half) - r.powi(3) * sv.powi(3) / 3.0,
            big * r * sv + r * r * half,
            0.5 * big * r * r * sv * sv - r.powi(3) * cv.powi(3) / 3.0,
            rho.powi(3) / 3.0,
            big * big * r * sv + 2.0 * big * r * r * half + r.powi(3) * (sv - sv.powi(3) / 3.0),
        ]
    };
    let (frame, rho, at, start) = match s {
        Surface::Sphere(k) => {
            let r = k.radius;
            (&k.frame, r * v.cos(), round(0.0, r, v), round(0.0, r, from))
        }
        Surface::Torus(k) => {
            let (big, r) = (k.major, k.minor);
            (
                &k.frame,
                big + r * v.cos(),
                round(big, r, v),
                round(big, r, from),
            )
        }
        Surface::Cone(k) => {
            let (sa, ca) = k.half_angle.sin_cos();
            let cone = |v: f64| {
                let rho = k.radius + v * sa;
                let lean = k.radius * v * v / 2.0 + sa * v.powi(3) / 3.0;
                [
                    rho * rho / (2.0 * sa),
                    0.5 * rho * rho,
                    sa * ca * lean,
                    ca * rho * rho / (2.0 * sa),
                    ca * ca * lean,
                    rho.powi(3) / 3.0,
                    ca * rho.powi(3) / (3.0 * sa),
                ]
            };
            (&k.frame, k.radius + v * sa, cone(v), cone(from))
        }
        _ => return None,
    };
    let mut j: [f64; 7] = std::array::from_fn(|i| at[i] - start[i]);
    j[0] *= rho.signum();
    Some((frame, j))
}

/// `[∫ |n|, ⅓∫ (p − c)·n]` over a region of a cone's, sphere's or torus's parameter plane whose
/// integrand is a sum of products of a function of `u` and one of `v`: `t` holds what the region
/// makes of 1, `cos u`, `sin u`, `cos² u`, `sin u cos u` and `sin² u`, `j` what it makes of the
/// functions of `v` [`meridian_from`] lists. Expanding `n` as in [`round_axis`], `(p − c)·n` is
/// `ρζ′·q·g + ρ²ζ′·e·g + ρζζ′·z·g − ρρ′·q·w − ρ²ρ′·e·w − ρρ′ζ·z·w`, with `q = o − c` and
/// `g = a cos u + b sin u`.
fn axial(f: &Frame, c: Point3, t: [f64; 6], j: [f64; 7]) -> [f64; 2] {
    let (a, b, w) = (f.y.cross(f.z), f.z.cross(f.x), f.x.cross(f.y));
    let q = f.origin - c;
    let vol = t[0] * (-q.dot(w) * j[1] - f.z.dot(w) * j[2])
        + t[1] * (q.dot(a) * j[3] + f.z.dot(a) * j[4] - f.x.dot(w) * j[5])
        + t[2] * (q.dot(b) * j[3] + f.z.dot(b) * j[4] - f.y.dot(w) * j[5])
        + j[6] * (f.x.dot(a) * t[3] + (f.x.dot(b) + f.y.dot(a)) * t[4] + f.y.dot(b) * t[5]);
    [t[0] * j[0], vol / 3.0]
}

/// The integrals from `lo` to `to` of 1, `cos u`, `sin u`, `cos² u`, `sin u cos u` and `sin² u`.
fn round_terms(lo: f64, to: f64) -> [f64; 6] {
    let h = to - lo;
    let m = 0.5 * (lo + to);
    let (sm, cm) = m.sin_cos();
    let (s2m, c2m) = (2.0 * m).sin_cos();
    let (sh2, sh) = ((0.5 * h).sin(), h.sin());
    [
        h,
        2.0 * cm * sh2,
        2.0 * sm * sh2,
        0.5 * h + 0.5 * c2m * sh,
        0.5 * s2m * sh,
        0.5 * h - 0.5 * c2m * sh,
    ]
}

/// `∫ g` from `lo` to `to` by a Gauss rule of `order` on pieces no longer than a turn, `g` a
/// trigonometric polynomial of low degree.
fn turn_rule<const K: usize>(
    lo: f64,
    to: f64,
    order: usize,
    g: &dyn Fn(f64) -> [f64; K],
) -> [f64; K] {
    let n = ((to - lo).abs() / TAU).ceil().max(1.0) as usize;
    let mut sum = [0.0; K];
    for k in 0..n {
        let x0 = lo + (to - lo) * k as f64 / n as f64;
        let x1 = lo + (to - lo) * (k + 1) as f64 / n as f64;
        let (m, h) = ((x0 + x1) * 0.5, (x1 - x0) * 0.5);
        for &(x, wt) in gauss(order) {
            let d = g(m + h * x);
            for i in 0..K {
                sum[i] += wt * h * d[i];
            }
        }
    }
    sum
}

/// The face's contributions to the volume, first and second moments of its solid about `c`:
/// `⅓∬ x·n`, `¼∬ xᵢ (x·n)` and `⅕∬ xᵢxⱼ (x·n) dA` with `x = p − c`, by the divergence theorem,
/// in the order 1, x, y, z, xx, yy, zz, xy, yz, zx.
fn face_moments(b: &Brep, f: FaceId, c: Point3, scale: f64) -> [f64; 10] {
    let m = face_moments_and_area(b, f, c, scale);
    std::array::from_fn(|i| m[i])
}

/// [`face_moments`] with the face's area after them. One pass gives both, so a solid measured for
/// its volume and area and then its centre integrates each of these faces once.
fn face_moments_and_area(b: &Brep, f: FaceId, c: Point3, scale: f64) -> [f64; 11] {
    let key = IntegralKey::new(c, scale, EXACT, b.face(f).reversed);
    if let Some((k, v)) = *b.memo(f).moments.lock().unwrap()
        && k == key
    {
        return v;
    }
    let v = face_moments_anew(b, f, c, scale);
    *b.memo(f).moments.lock().unwrap() = Some((key, v));
    v
}

/// The face's area and volume share about `c` to the exact tolerance: by [`face_integrals`] where
/// its inner integral has a closed form, which the moments have not, and with the moments
/// otherwise, whose pass costs the same.
fn face_exact(b: &Brep, f: FaceId, c: Point3, scale: f64) -> (f64, f64) {
    let face = b.face(f);
    if matches!(
        face.surface,
        Surface::Plane(_)
            | Surface::Extrusion(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    ) {
        return face_integrals(b, f, c, scale, EXACT);
    }
    let m = face_moments_and_area(b, f, c, scale);
    (if face.reversed { -m[10] } else { m[10] }, m[0])
}

/// The integrands of [`face_moments_anew`] at the point `p` with normal `n` (`su × sv`), about
/// `c`, in its order.
fn moment_density(c: Point3, p: Point3, n: Vec3) -> [f64; 11] {
    let x = p - c;
    let flux = x.dot(n);
    [
        flux / 3.0,
        x.x * flux / 4.0,
        x.y * flux / 4.0,
        x.z * flux / 4.0,
        x.x * x.x * flux / 5.0,
        x.y * x.y * flux / 5.0,
        x.z * x.z * flux / 5.0,
        x.x * x.y * flux / 5.0,
        x.y * x.z * flux / 5.0,
        x.z * x.x * flux / 5.0,
        n.norm(),
    ]
}

/// Where the area stands among [`moment_density`]'s values.
const AREA: usize = 10;

/// Whether the area's integrand along the surface's inner parameter is something a fixed rule is
/// not exact for: `|su × sv|` on a spline, and along a ruled surface's rulings, where it is the
/// root of a quadratic.
fn unsettled_area(s: &Surface) -> bool {
    matches!(s, Surface::Nurbs(_) | Surface::Ruled(_))
}

fn face_moments_anew(b: &Brep, f: FaceId, c: Point3, scale: f64) -> [f64; 11] {
    let s = &b.face(f).surface;
    let Some((inner_v, lo, v_span)) = inner_start(b, f) else {
        return [0.0; 11];
    };
    // Along a plane's u the integrands are polynomials of degree at most three.
    let order = if matches!(s, Surface::Plane(_) | Surface::Extrusion(_)) {
        8
    } else {
        24
    };
    let density = |p: Point3, n: Vec3| moment_density(c, p, n);
    let (s3, s4, s5) = (scale.powi(3), scale.powi(4), scale.powi(5));
    let rel = EXACT.max(noise_floor(c, scale));
    let s2 = scale * scale;
    let tol = [s3, s4, s4, s4, s5, s5, s5, s5, s5, s5, s2].map(|x| rel * x);
    let tail = tail_weights(24);
    let settle = |outer: f64| Settle {
        area: AREA,
        tol: tol[AREA] / outer,
        tail: &tail,
    };
    let along = unsettled_area(s).then(|| settle(v_span.1 - v_span.0));
    let inner = |at: f64, to: f64| {
        match (s, inner_v) {
            (Surface::Plane(_), false) | (Surface::Extrusion(_), true) => {
                return straight_moments(s, inner_v, (lo, at, to), c);
            }
            (
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_),
                false,
            ) => {
                if let Some(m) = round_moments(s, (lo, at, to), c) {
                    return m;
                }
            }
            _ => {}
        }
        let line = match s {
            Surface::Nurbs(n) => Some(n.iso(inner_v, at)),
            _ => None,
        };
        inner_rule(
            s,
            line.as_ref(),
            inner_v,
            order,
            (lo, at, to),
            &density,
            along,
        )
    };
    // From a pole a piece keeps to its own side of the poles' middle, so the integrands along
    // `v`, polynomials of degree five in `v` on a cone and trigonometric ones of degree five on a
    // sphere or torus, span at most about half a turn.
    let along_v = match s {
        Surface::Cone(_) => 8,
        Surface::Revolution(_) => 24,
        _ => 16,
    };
    // As [`face_integrals_anew`] takes a turned surface from a pole.
    let turned = matches!(s, Surface::Revolution(_)).then(|| settle(TAU));
    let across = |pole, u, v| inner_rule(s, None, true, along_v, (pole, u, v), &density, turned);
    let corner = |pole, u, v| turn_rule(lo, u, 24, &|x| across(pole, x, v));
    let polar = Polar {
        poles: near_poles(s, v_span),
        across: &across,
        corner: &corner,
    };
    face_sum(b, f, inner_v, &inner, Some(&polar), tol, rel, &|| false)
}

/// [`face_moments_anew`]'s inner integrals, `∫ F` from `lo` to `to` at `at`, along a straight
/// line of the surface: a plane's `u` or an extrusion's generators. Along it the point is
/// `p₀ + s·d` and the normal `n` is constant, so with `x = p₀ − c`, `φ₀ = x·n` and `φ₁ = d·n` the
/// flux is `φ₀ + s·φ₁` and every integrand a polynomial in `s` of degree at most three, which
/// this integrates term by term. [`inner_rule`]'s Gauss rule of eight points is exact for
/// polynomials of degree fifteen, so the two differ by rounding alone.
fn straight_moments(
    s: &Surface,
    inner_v: bool,
    (lo, at, to): (f64, f64, f64),
    c: Point3,
) -> [f64; 11] {
    let (p, su, sv) = if inner_v { s.d1(at, lo) } else { s.d1(lo, at) };
    let n = su.cross(sv);
    let d = if inner_v { sv } else { su };
    let x = (p - c).to_array();
    let dd = d.to_array();
    let (f0, f1) = ((p - c).dot(n), d.dot(n));
    let h = to - lo;
    // ∫ sᵏ ds from 0 to h, k = 0 … 3.
    let w = [h, h * h / 2.0, h * h * h / 3.0, h * h * h * h / 4.0];
    let first =
        |i: usize| (x[i] * f0 * w[0] + (x[i] * f1 + dd[i] * f0) * w[1] + dd[i] * f1 * w[2]) / 4.0;
    let second = |i: usize, j: usize| {
        let (a0, a1, a2) = (x[i] * x[j], x[i] * dd[j] + dd[i] * x[j], dd[i] * dd[j]);
        (a0 * f0 * w[0] + (a1 * f0 + a0 * f1) * w[1] + (a2 * f0 + a1 * f1) * w[2] + a2 * f1 * w[3])
            / 5.0
    };
    [
        (f0 * w[0] + f1 * w[1]) / 3.0,
        first(0),
        first(1),
        first(2),
        second(0, 0),
        second(1, 1),
        second(2, 2),
        second(0, 1),
        second(1, 2),
        second(2, 0),
        n.norm() * h,
    ]
}

/// `∫ kᵃ sᵇ dt` over `(−h, h)` for every `a + b` up to four, indexed `[a][b]`, with `k = 1 − cos t`
/// and `s = sin t`. Those with `b` odd are nothing over a span about its middle. The rest are
/// sums of positive terms, `k = 2 sin²(t/2)` and `s² = k (2 − k)`, by a Gauss rule on pieces of
/// `(0, h)` no longer than half a turn: 16 points integrate a trigonometric polynomial of degree
/// four over half a turn to rounding. A closed form in `h` would be a difference of terms far
/// larger than itself over a short span, as `∫ k = 2 (h − sin h)` is.
fn middle_integrals(h: f64) -> [[f64; 5]; 5] {
    let pieces = (h.abs() / std::f64::consts::PI).ceil().max(1.0) as usize;
    let step = h / pieces as f64;
    let mut j = [[0.0; 5]; 5];
    for piece in 0..pieces {
        let mid = step * (piece as f64 + 0.5);
        for &(x, wt) in gauss(16) {
            let half = (0.5 * (mid + 0.5 * step * x)).sin();
            let k = 2.0 * half * half;
            let s2 = k * (2.0 - k);
            // Both halves of the span, by the half above the middle.
            let mut ka = wt * step;
            for (a, row) in j.iter_mut().enumerate() {
                row[0] += ka;
                if a <= 2 {
                    row[2] += ka * s2;
                }
                if a == 0 {
                    row[4] += ka * s2 * s2;
                }
                ka *= k;
            }
        }
    }
    j
}

/// [`face_moments_anew`]'s inner integrals round the axis of a cylinder, cone, sphere or torus,
/// `∫ F du` from `lo` to `to` at the parameter `at`; `None` for any other surface.
///
/// The point and the normal are written about the middle `m` of the span, in `t = u − m`, by
/// `k = 1 − cos t` and `s = sin t`. With [`meridian_point`]'s circle at `at`, and `x′` and `y′`
/// the frame's `x` and `y` turned by `m`, `x = p − c = x₀ + k·P + s·Q` (`x₀` from `c` to the
/// surface's point at `m`, `P = −ρ·x′`, `Q = ρ·y′`) and the normal `su × sv = n₀ + k·A + s·B`
/// (`n₀` the normal at `m`, `A = −ρζ′·y′ × z`, `B = ρζ′·z × x′`). The flux `x·n` is then a sum of
/// `kᵃ sᵇ`, `a + b` at most two, and each integrand a product of at most two of `1`, `k` and `s`
/// with the flux: a sum of such terms with `a + b` at most four, which [`middle_integrals`]
/// integrates. [`inner_rule`]'s Gauss rule of 24 points on pieces no longer than a turn
/// integrates such a polynomial to rounding, so the two differ by rounding.
///
/// Written about the axis instead, `x = w + ρ·x cos u + ρ·y sin u`, every term is the size of the
/// radius whatever the size of `x`, and over a face far smaller than its surface's radius, as a
/// hair-thin solid's are, the second moments are what is left of terms many orders larger. Here
/// `x₀`, `k` and `s` are as small as the face.
fn round_moments(s: &Surface, (lo, at, to): (f64, f64, f64), c: Point3) -> Option<[f64; 11]> {
    let (f, [rho, zeta, d_rho, d_zeta]) = meridian_point(s, at)?;
    let (m, h) = (0.5 * (lo + to), 0.5 * (to - lo));
    let (sm, cm) = m.sin_cos();
    let (x, y) = (f.x * cm + f.y * sm, f.y * cm - f.x * sm);
    let x0 = f.origin + f.z * zeta + x * rho - c;
    let (p, q) = (x * -rho, y * rho);
    let (a, b) = (
        y.cross(f.z) * (-rho * d_zeta),
        f.z.cross(x) * (rho * d_zeta),
    );
    let n0 = f.x.cross(f.y) * (-rho * d_rho) - a;
    // The flux's terms in 1, k, s, k², k·s and s².
    let phi = [
        x0.dot(n0),
        x0.dot(a) + p.dot(n0),
        x0.dot(b) + q.dot(n0),
        p.dot(a),
        p.dot(b) + q.dot(a),
        q.dot(b),
    ];
    let j = middle_integrals(h);
    // ∫ kᵃ sᵇ · flux, term by term of the flux.
    let with_flux = |a: usize, b: usize| {
        phi[0] * j[a][b]
            + phi[1] * j[a + 1][b]
            + phi[2] * j[a][b + 1]
            + phi[3] * j[a + 2][b]
            + phi[4] * j[a + 1][b + 1]
            + phi[5] * j[a][b + 2]
    };
    let [m1, mk, ms, mkk, mks, mss] = [
        with_flux(0, 0),
        with_flux(1, 0),
        with_flux(0, 1),
        with_flux(2, 0),
        with_flux(1, 1),
        with_flux(0, 2),
    ];
    let (w, p, q) = (x0.to_array(), p.to_array(), q.to_array());
    let first = |i: usize| (w[i] * m1 + p[i] * mk + q[i] * ms) / 4.0;
    let second = |i: usize, k: usize| {
        (w[i] * w[k] * m1
            + (w[i] * p[k] + p[i] * w[k]) * mk
            + (w[i] * q[k] + q[i] * w[k]) * ms
            + p[i] * p[k] * mkk
            + (p[i] * q[k] + q[i] * p[k]) * mks
            + q[i] * q[k] * mss)
            / 5.0
    };
    Some([
        m1 / 3.0,
        first(0),
        first(1),
        first(2),
        second(0, 0),
        second(1, 1),
        second(2, 2),
        second(0, 1),
        second(1, 2),
        second(2, 0),
        rho.abs() * d_rho.hypot(d_zeta) * (to - lo),
    ])
}

/// How many even steps along a coedge its table of parameters takes.
const TABLE: usize = 64;

/// Each projected coedge's surface parameters at [`TABLE`] + 1 even steps along its edge in its
/// own direction, loop by loop; empty for a straight pcurve. They seed every projection the face's
/// integrals make, and its memo keeps them for each later integral.
fn pcurve_tables(b: &Brep, f: FaceId) -> &[Vec<Vec<Vec2>>] {
    b.memo(f).pcurves.get_or_init(|| {
        b.face(f)
            .loops
            .iter()
            .map(|&lp| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .map(|&co| pcurve_table(b, co))
                    .collect()
            })
            .collect()
    })
}

/// One coedge's entry of [`pcurve_tables`].
fn pcurve_table(b: &Brep, co: CoedgeId) -> Vec<Vec2> {
    let coedge = b.coedge(co);
    if matches!(coedge.pcurve, PCurve::Affine { .. }) || b.edge(coedge.edge).curve.is_none() {
        return Vec::new();
    }
    b.coedge_uvs(co, &coedge_params(b, co, TABLE))
}

/// Between the two entries of `table`, a coedge's from `a` to `z`, either side of `t`: Newton
/// starts nearer its foot than from either. A straight blend stays between them, so a periodic
/// parameter keeps their period; a cubic through their rates can overshoot by one beside a pole.
fn table_hint(table: &[Vec2], (a, z): (f64, f64), t: f64) -> Vec2 {
    let x = ((t - a) / (z - a) * TABLE as f64).clamp(0.0, TABLE as f64);
    let k = (x.floor() as usize).min(TABLE - 1);
    let s = x - k as f64;
    table[k] * (1.0 - s) + table[k + 1] * s
}

/// Whether a projected coedge of a spline, with `table` its [`pcurve_tables`] entry, ends on a
/// pole. Its foot there is no function of its point, every parameter along the pole being the
/// same point, so neither the foot's rate nor the sides it is held to say anything there: the
/// rate from the first fundamental form, which its integrals have always taken, is kept along all
/// of it.
fn ends_on_pole(pcurve: &PCurve, surface: &Surface, table: &[Vec2]) -> bool {
    match (pcurve, surface) {
        (PCurve::Projected { .. }, Surface::Nurbs(_)) => [table.first(), table.last()]
            .into_iter()
            .flatten()
            .any(|&uv| surface.line_is_point(uv, true) || surface.line_is_point(uv, false)),
        _ => false,
    }
}

/// Each coedge's [`side_holds`], loop by loop, kept in the face's memo beside its
/// [`pcurve_tables`]: every integral of the face cuts at the same ones.
fn face_side_holds(b: &Brep, f: FaceId) -> &[Vec<Option<Vec<f64>>>] {
    b.memo(f).holds.get_or_init(|| {
        let tables = pcurve_tables(b, f);
        b.face(f)
            .loops
            .iter()
            .zip(tables)
            .map(|(&lp, tables)| {
                b.lp(lp)
                    .coedges
                    .iter()
                    .zip(tables)
                    .map(|(&co, table)| side_holds(b, co, table))
                    .collect()
            })
            .collect()
    })
}

/// Where coedge `co`'s foot starts or stops being held to a side of its spline, `table` its
/// [`pcurve_tables`] entry. Where a curve just off a spline's side puts its nearest points on the
/// side for a stretch, the foot's rate jumps where the stretch starts and ends: the parameter
/// across the side stops, and the one along it moves by its own row of the Hessian. Across such a
/// jump the adaptive rules' halves disagree by its size at every depth, and near it the foot's
/// hold turns on rounding, so a halving takes some points from either side of it: the rules
/// settled on the hull face's deck as much as 1e-10 of its area off at each jump. The jumps are
/// cut at, each found between two of [`SIDE_STEPS`] even steps where the hold changes, by
/// bisection; the pieces between them are smooth.
///
/// `None` where they are not looked for: a coedge that is not projected onto a spline, ends on a
/// pole, runs along a side, or has neither a table entry on a side nor an end held to one.
fn side_holds(b: &Brep, co: CoedgeId, table: &[Vec2]) -> Option<Vec<f64>> {
    let coedge = b.coedge(co);
    let edge = b.edge(coedge.edge);
    let surface = &b.face(b.coedge_face(co)).surface;
    let (t0, t1) = edge.range;
    let (a, z) = if coedge.reversed { (t1, t0) } else { (t0, t1) };
    let hint = |t: f64| table_hint(table, (a, z), t);
    if let (PCurve::Projected { .. }, Surface::Nurbs(n)) = (&coedge.pcurve, surface) {
        let ((u0, u1), (v0, v1)) = n.domain();
        let side = |p: &Vec2| {
            (n.u_period().is_none() && (p.x <= u0 || p.x >= u1))
                || (n.v_period().is_none() && (p.y <= v0 || p.y >= v1))
        };
        if !table.is_empty()
            && !ends_on_pole(&coedge.pcurve, surface, table)
            && iso_line(surface, table).is_none()
        {
            let curve = edge.curve.as_ref().expect("projected pcurves have curves");
            let hold = |t: f64| {
                let p = curve.eval(t);
                let uv = surface.project_near(p, hint(t));
                let (q, su, sv) = n.d1(uv.x, uv.y);
                held_sides(n, uv, su.dot(q - p), sv.dot(q - p))
            };
            // A table end can round just inside the patch. A hold shorter
            // than the first table step then leaves no entry on the side,
            // and even the first point of the quadrature can miss it.
            let mut last = hold(t0);
            if !table.iter().any(side) && last == (false, false) && hold(t1) == (false, false) {
                return None;
            }
            let at = |k: usize| {
                if k == SIDE_STEPS {
                    t1
                } else {
                    t0 + (t1 - t0) * k as f64 / SIDE_STEPS as f64
                }
            };
            let mut cuts = Vec::new();
            for k in 1..=SIDE_STEPS {
                let now = hold(at(k));
                if now != last {
                    let (mut lo, mut hi) = (at(k - 1), at(k));
                    for _ in 0..60 {
                        let m = 0.5 * (lo + hi);
                        if hold(m) == last {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    if lo > t0 && lo < t1 {
                        cuts.push(lo);
                    }
                }
                last = now;
            }
            return Some(cuts);
        }
    }
    None
}

/// How fast the parameters move along a curve with derivative `dp` on a surface with partial
/// derivatives `su` and `sv`.
fn uv_rate(su: Vec3, sv: Vec3, dp: Vec3) -> Vec2 {
    solve2(
        su.dot(su),
        su.dot(sv),
        su.dot(sv),
        sv.dot(sv),
        su.dot(dp),
        sv.dot(dp),
    )
    .map(|(a, b)| Vec2::new(a, b))
    .unwrap_or(Vec2::ZERO)
}

/// How fast the foot `uv` on a spline of a point `p` of a curve moves as the point moves at `dp`:
/// the derivative of the foot by the implicit function theorem on its condition `S_u·(S − p) =
/// S_v·(S − p) = 0`, `H·(u′, v′) = (S_u·dp, S_v·dp)` with `H` the Hessian of half the squared
/// distance, the first fundamental form plus `(S − p)` against the second derivatives, `d2` the
/// surface's `(S, Su, Sv, Suu, Suv, Svv)` at `uv`. On a side
/// of the domain that the foot is held to, as a curve that runs just off it puts its nearest
/// points there, the parameter across the side stays put and the one along it moves by its own
/// row of `H`. `None` where `H`, or that row, is singular.
///
/// [`uv_rate`] drops the second derivatives, and so is the foot's rate only where the curve lies
/// on the surface. A curve off it by its tolerance turns the foot by that distance against the
/// surface's curvature, and where the two rates nearly run together, on a spline whose parameter
/// lines lie within a fraction of a degree of each other, the first fundamental form is nearly
/// singular across them and that turn is no longer small beside it: the rate from it drifts off
/// the foot's own, there by half, and an integral along it runs round some other region than
/// the one its points bound.
fn foot_rate(n: &NurbsSurface, p: Point3, uv: Vec2, dp: Vec3, d2: [Vec3; 6]) -> Option<Vec2> {
    let [q, su, sv, suu, suv, svv] = d2;
    let r = q - p;
    let (a, b, d) = (
        su.dot(su) + suu.dot(r),
        su.dot(sv) + suv.dot(r),
        sv.dot(sv) + svv.dot(r),
    );
    let (gu, gv) = (su.dot(dp), sv.dot(dp));
    match held_sides(n, uv, su.dot(r), sv.dot(r)) {
        (false, false) => solve2(a, b, b, d, gu, gv).map(|(du, dv)| Vec2::new(du, dv)),
        (true, false) => (d > 0.0).then(|| Vec2::new(0.0, gv / d)),
        (false, true) => (a > 0.0).then(|| Vec2::new(gu / a, 0.0)),
        (true, true) => Some(Vec2::ZERO),
    }
}

/// Whether the foot `uv` on a spline is held to a side of the domain across `u`, and across `v`,
/// as the projection holds it: on a side with the nearer points beyond it, the gradient of half
/// the squared distance, `(gu, gv)`, pointing out across it.
fn held_sides(n: &NurbsSurface, uv: Vec2, gu: f64, gv: f64) -> (bool, bool) {
    let ((u0, u1), (v0, v1)) = n.domain();
    let held = |x: f64, lo: f64, hi: f64, g: f64, period: Option<f64>| {
        period.is_none() && ((x <= lo && g > 0.0) || (x >= hi && g < 0.0))
    };
    (
        held(uv.x, u0, u1, gu, n.u_period()),
        held(uv.y, v0, v1, gv, n.v_period()),
    )
}

/// Near a fold, a short step to the vertex can be long in parameters.
/// Check the entire step, one polynomial span at a time. The deviation
/// from the chord is at most one eighth the largest second derivative
/// with respect to the fraction of the step.
fn short_step(n: &NurbsSurface, a: Vec2, b: Vec2, vertex: Point3) -> bool {
    if n.weights().is_some() {
        return false;
    }
    let mut cuts = vec![0., 1.];
    for (x, y, knots) in [
        (a.x, b.x, n.u_breakpoints(a.x.min(b.x), a.x.max(b.x))),
        (a.y, b.y, n.v_breakpoints(a.y.min(b.y), a.y.max(b.y))),
    ] {
        cuts.extend(knots.into_iter().map(|t| (t - x) / (y - x)));
    }
    cuts.sort_by(f64::total_cmp);
    let point = |t| a + (b - a) * t;
    cuts.windows(2)
        .all(|w| short_span(n, point(w[0]), point(w[1]), vertex))
}

fn short_span(n: &NurbsSurface, a: Vec2, b: Vec2, vertex: Point3) -> bool {
    use crate::geom::bernstein::Net;
    let Some(patch) = n.beziers().iter().find(|p| {
        [a, b]
            .into_iter()
            .all(|q| (p.lo.x..=p.hi.x).contains(&q.x) && (p.lo.y..=p.hi.y).contains(&q.y))
    }) else {
        return false;
    };
    let (rows, cols) = patch.shape();
    let u = (b.x - a.x) / (patch.hi.x - patch.lo.x);
    let v = (b.y - a.y) / (patch.hi.y - patch.lo.y);
    let bound = |i: usize| {
        let net = Net {
            rows,
            cols,
            c: patch.points().iter().map(|p| p[i]).collect(),
        };
        let max = |(l, h): (f64, f64)| l.abs().max(h.abs());
        let du = net.derivative(true);
        u * u * max(du.derivative_range(true))
            + 2. * (u * v).abs() * max(du.derivative_range(false))
            + v * v * max(net.derivative(false).derivative_range(false))
    };
    let bend = Vec3::new(bound(0), bound(1), bound(2)).norm();
    n.eval(a.x, a.y)
        .dist(vertex)
        .max(n.eval(b.x, b.y).dist(vertex))
        + bend / 8.
        <= tol::LINEAR
}

/// The steps a side-held foot is looked for at along a projected pcurve on a spline, where its
/// table has an entry on a side of the domain.
const SIDE_STEPS: usize = 1024;

/// How near a surface's two rates come to running together, as the squared sine of the angle
/// between them, below which a projected pcurve's rate is not taken from them ([`chords`]), and
/// below which the STEP writer takes an edge's end to lie on a fold of its face's surface.
pub(crate) const FOLD: f64 = 1e-4;

/// How near a surface's two rates come to running together at a coedge's end, as the squared sine
/// of the angle between them, for the end to lie on a fold, where [`chords`] takes the stretch
/// from it. A projected pcurve's rate is solved from the rates' products, by a determinant that is
/// that squared sine of their sizes, and the rounding in it, a few ε of their sizes, is above
/// [`NOISE`] of the rate below it: the rate is then a quotient of two roundings. Above it, however
/// near together the rates run, as on a regular spline whose parameter lines all lie within a
/// fraction of a degree of each other, the rate is good to within what the adaptive rules take as
/// noise, and a coedge whose ends lie there is integrated as any other.
const ON_FOLD: f64 = f64::EPSILON / NOISE;

/// `∮ G dv` (or `−∮ H du`) along the stretch `(from, to)` of an edge's parameter, by chords
/// between its parameter-plane points `uv`, the number of them doubled until the sum moves by no
/// more than `tol`.
///
/// Along a fold of its surface, where the two rates run together (the edge of an envelope's sheet,
/// where a swept body's face stops), a projected pcurve's rate, the curve's direction resolved
/// along them, is a quotient of two roundings, and its points are found only to within as much
/// across the fold, where the surface barely moves. Taken between the points themselves, the
/// integral runs round the region they bound, which differs from the face's by slivers where
/// `|su × sv|` vanishes, and so not in its measures.
fn chords<const K: usize>(
    uv: &dyn Fn(f64) -> Vec2,
    g: &dyn Fn(Vec2) -> [f64; K],
    inner_v: bool,
    (from, to): (f64, f64),
    tol: [f64; K],
) -> [f64; K] {
    let sum = |n: usize| -> [f64; K] {
        let mut out = [0.0; K];
        let mut prev = (uv(from), g(uv(from)));
        for k in 1..=n {
            let at = uv(from + (to - from) * k as f64 / n as f64);
            let next = g(at);
            let d = if inner_v {
                prev.0.x - at.x
            } else {
                at.y - prev.0.y
            };
            for i in 0..K {
                out[i] += 0.5 * (prev.1[i] + next[i]) * d;
            }
            prev = (at, next);
        }
        out
    };
    let mut n = 64;
    let mut last = sum(n);
    while n < 1 << 16 {
        n *= 2;
        let next = sum(n);
        let settled = (0..K).all(|i| (next[i] - last[i]).abs() <= tol[i]);
        last = next;
        if settled {
            break;
        }
    }
    last
}

/// Integrate G dx on a projected trim leaving a side near a fold, where
/// x is v or −u. A small error in the integrated rate can be large beside
/// the area of a thin face. On each half span take the linear interpolants
/// L of G and X of x out of the rule:
///
/// ∫ G dx = mean(L) Δx + ∫ (G−L) dx − ∫ (x−X) dL.
///
/// The last term follows by parts since x−X vanishes at both ends.
/// Only the residual G−L multiplies the ill-conditioned rate.
fn held_integral<const K: usize>(
    uv_and_rate: &dyn Fn(f64) -> (Vec2, Vec2),
    g: &dyn Fn(Vec2) -> [f64; K],
    inner_v: bool,
    cuts: &[f64],
    tol: [f64; K],
    rel: f64,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    let x = |p: Vec2| if inner_v { -p.x } else { p.y };
    let mut sum = [0.; K];
    let mut a = cuts[0];
    let mut start = uv_and_rate(a).0;
    let mut left = g(start);
    for &end in &cuts[1..] {
        for b in [0.5 * (a + end), end] {
            if halted() {
                return sum;
            }
            if b == a {
                continue;
            }
            let finish = uv_and_rate(b).0;
            let right = g(finish);
            let residual = |t| {
                let (p, rate) = uv_and_rate(t);
                let value = g(p);
                let f = (t - a) / (b - a);
                let bow = x(p - start.lerp(finish, f));
                std::array::from_fn(|i| {
                    let d = right[i] - left[i];
                    (value[i] - left[i] - d * f) * x(rate) - d * bow / (b - a)
                })
            };
            let part = integrate_pieces(&residual, &[a, b], tol, rel, halted);
            for i in 0..K {
                sum[i] += part[i] + 0.5 * (left[i] + right[i]) * x(finish - start);
            }
            (a, start, left) = (b, finish, right);
        }
    }
    sum
}

/// `∮ G dv` (or `−∮ H du`) along one coedge, in its direction, each value to its own tolerance.
/// `table` is its entry of [`pcurve_tables`], and `holds` of [`side_holds`]; `polar` takes it past
/// its surface's poles.
#[allow(clippy::too_many_arguments)]
fn coedge_integral<const K: usize>(
    b: &Brep,
    co: CoedgeId,
    table: &[Vec2],
    inner: &dyn Fn(f64, f64) -> [f64; K],
    inner_v: bool,
    polar: Option<&Polar<'_, K>>,
    tol: [f64; K],
    rel: f64,
    holds: Option<&[f64]>,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    let coedge = b.coedge(co);
    let edge = b.edge(coedge.edge);
    let surface = &b.face(b.coedge_face(co)).surface;
    let (t0, t1) = edge.range;
    let (a, z) = if coedge.reversed { (t1, t0) } else { (t0, t1) };
    let iso = iso_line(surface, table);
    let hint = |t: f64| table_hint(table, (a, z), t);
    let to_pole = ends_on_pole(&coedge.pcurve, surface, table);
    let uv_and_rate = |t: f64| -> (Vec2, Vec2) {
        match &coedge.pcurve {
            PCurve::Affine { origin, dir } => (*origin + *dir * t, *dir),
            PCurve::Spline { uv } => (spline_uv(uv, t), spline_rate(uv, t)),
            PCurve::Projected { .. } => {
                let curve = edge.curve.as_ref().expect("projected pcurves have curves");
                let (p, dp) = curve.d1(t);
                match surface {
                    Surface::Nurbs(n) if !to_pole => {
                        // The hint is the coedge's own image from its table, which the walk
                        // there keeps on the curve's track, so the foot found from it is the
                        // curve's: no integrand searches the surface.
                        let (uv, d2) = surface.project_near_d2(n, p, hint(t));
                        let rate = foot_rate(n, p, uv, dp, d2);
                        (uv, rate.unwrap_or_else(|| uv_rate(d2[1], d2[2], dp)))
                    }
                    _ => {
                        let (uv, su, sv) = surface.project_near_d1(p, hint(t));
                        (uv, uv_rate(su, sv, dp))
                    }
                }
            }
        }
    };
    let f = |t: f64| -> [f64; K] {
        let (uv, rate) = uv_and_rate(t);
        if inner_v {
            inner(uv.x, uv.y).map(|g| -g * rate.x)
        } else {
            inner(uv.y, uv.x).map(|g| g * rate.y)
        }
    };
    let mut cuts = vec![t0];
    // A fitted intersection curve has hundreds of breakpoints. A short rule settles the smooth
    // piece between two of them, where the halving below takes far more points to find each one.
    if let Some(c) = &edge.curve {
        cuts.extend(c.breakpoints(t0, t1));
    }
    if let PCurve::Spline { uv } = &coedge.pcurve {
        cuts.extend(uv.breakpoints(t0, t1));
        cuts.sort_by(f64::total_cmp);
    }
    // Where a straight pcurve crosses the surface's knot lines the inner integral has a kink too:
    // along a pole, which has no curve of its own, the adaptive rule would have to find them.
    if let PCurve::Affine { origin, dir } = &coedge.pcurve {
        let (a, b) = (*origin + *dir * t0, *origin + *dir * t1);
        let knots = |lo: f64, hi: f64, u: bool| {
            if u {
                surface.u_breakpoints(lo.min(hi), lo.max(hi))
            } else {
                surface.v_breakpoints(lo.min(hi), lo.max(hi))
            }
        };
        for (u, d, o) in [(true, dir.x, origin.x), (false, dir.y, origin.y)] {
            if d.abs() <= f64::EPSILON {
                continue;
            }
            let (lo, hi) = if u { (a.x, b.x) } else { (a.y, b.y) };
            for k in knots(lo, hi, u) {
                let t = (k - o) / d;
                if t > t0 && t < t1 {
                    cuts.push(t);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
    }
    if let Some(held) = holds {
        cuts.extend_from_slice(held);
        cuts.sort_by(f64::total_cmp);
    }
    cuts.push(t1);
    let mut sum = match iso {
        Some((v_fixed, at)) => {
            // Along a parameter line of the surface the integral runs along that parameter
            // between the edge's two ends, and no point of the edge is projected. Beside a cusp of
            // the line the edge's points have two feet within its tolerance, on either side of
            // the cusp, and a projection's pick between them is noise no rule can settle.
            let (start, end) = if coedge.reversed {
                (table[TABLE], table[0])
            } else {
                (table[0], table[TABLE])
            };
            let (s0, s1) = if v_fixed {
                (start.x, end.x)
            } else {
                (start.y, end.y)
            };
            let g = |s: f64| -> [f64; K] {
                match (inner_v, v_fixed) {
                    (true, true) => inner(s, at).map(|g| -g),
                    (false, false) => inner(s, at),
                    _ => [0.0; K],
                }
            };
            let mut cuts = vec![s0];
            if inner_v == v_fixed {
                let (lo, hi) = (s0.min(s1), s0.max(s1));
                let mut knots = if v_fixed {
                    surface.u_breakpoints(lo, hi)
                } else {
                    surface.v_breakpoints(lo, hi)
                };
                knots.retain(|&k| k > lo && k < hi);
                if s1 < s0 {
                    knots.reverse();
                }
                cuts.extend(knots);
            }
            cuts.push(s1);
            integrate_pieces(&g, &cuts, tol, rel, halted)
        }
        // A straight or spline pcurve turns `u` no faster past a pole than along its own pieces;
        // a projected one turns it by about the step over its distance from the pole at each
        // step of its table. Turning less than a quarter radian a step, it passes the pole at
        // four steps or more, and the turn spreads over an eighth of the edge, which the rules
        // resolve. One that ends on a pole has no `u` of its own there, only the one its way in
        // gives it, and the inner integral along `u` takes that as exact.
        None => match polar.filter(|p| {
            let at_pole =
                |uv: Option<&Vec2>| uv.is_some_and(|&uv| surface.line_is_point(uv, false));
            !inner_v
                && !p.poles.is_empty()
                && matches!(coedge.pcurve, PCurve::Projected { .. })
                && (table.windows(2).any(|w| (w[1].x - w[0].x).abs() > 0.25)
                    || at_pole(table.first())
                    || at_pole(table.last()))
        }) {
            Some(polar) => past_poles(polar, &uv_and_rate, table, (a, z), cuts, tol, rel, halted),
            None => {
                let projected = matches!(coedge.pcurve, PCurve::Projected { .. });
                let below = |t: f64, share: f64| {
                    let uv = uv_and_rate(t).0;
                    let (_, su, sv) = surface.d1(uv.x, uv.y);
                    let n = su.cross(sv);
                    n.dot(n) < share * su.dot(su) * sv.dot(sv)
                };
                let folded = |t: f64| below(t, FOLD);
                // A curve that lies off its spline, as a fitted one does by its tolerance, has a
                // foot that is a smooth function of its point only while the Hessian of half the
                // squared distance, the first fundamental form plus the miss against the second
                // derivatives, stays positive definite. Toward a fold the form's least eigenvalue
                // falls to nothing, and where it is within twice the largest miss along the
                // coedge times the second derivatives' size the Hessian may have lost that: the
                // foot there can leap along the map's kernel, its rate with it, at a rounding of
                // the point. Such an end lies on the fold for this curve, however far its rates
                // are from running together by rounding alone.
                let unsure = |t: f64| {
                    let (Surface::Nurbs(n), Some(curve)) = (surface, &edge.curve) else {
                        return false;
                    };
                    if !folded(t) {
                        return false;
                    }
                    // The miss at the table's entries, and through the table's step at this end,
                    // where a curve fitted through its end's vertex leaves the surface again.
                    let step = (z - a) / TABLE as f64;
                    let toward = if (t - a).abs() <= (t - z).abs() {
                        step
                    } else {
                        -step
                    };
                    let near_end = (1..16).map(|k| {
                        let at = t + toward * k as f64 / 16.0;
                        let uv = uv_and_rate(at).0;
                        n.eval(uv.x, uv.y).dist(curve.eval(at))
                    });
                    let miss = table
                        .iter()
                        .enumerate()
                        .map(|(k, uv)| {
                            let at = a + step * k as f64;
                            n.eval(uv.x, uv.y).dist(curve.eval(at))
                        })
                        .chain(near_end)
                        .fold(0.0, f64::max);
                    let uv = uv_and_rate(t).0;
                    let [_, su, sv, suu, suv, svv] = n.d2(uv.x, uv.y);
                    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
                    let least = 0.5 * (e + g) - (0.5 * (e - g)).hypot(f);
                    least <= 2.0 * miss * (suu.norm() + 2.0 * suv.norm() + svv.norm())
                };
                let g = |uv: Vec2| {
                    if inner_v {
                        inner(uv.x, uv.y)
                    } else {
                        inner(uv.y, uv.x)
                    }
                };
                let mut sum = [0.0; K];
                let (mut lo, mut hi) = (t0, t1);
                for at_start in [true, false] {
                    let (end, toward) = if at_start { (t0, hi) } else { (t1, lo) };
                    if !projected || end == toward || !(below(end, ON_FOLD) || unsure(end)) {
                        continue;
                    }
                    // Where the stretch from the end that lies along the fold stops, by bisection.
                    let (mut inside, mut outside) = (end, toward);
                    for _ in 0..60 {
                        let m = 0.5 * (inside + outside);
                        if folded(m) {
                            inside = m;
                        } else {
                            outside = m;
                        }
                    }
                    let part = chords(&|t| uv_and_rate(t).0, &g, inner_v, (end, outside), tol);
                    for i in 0..K {
                        sum[i] += if at_start { part[i] } else { -part[i] };
                    }
                    if at_start {
                        lo = outside;
                    } else {
                        hi = outside;
                    }
                }
                if lo < hi {
                    let mut pieces = vec![lo];
                    pieces.extend(cuts.into_iter().filter(|&c| c > lo && c < hi));
                    pieces.push(hi);
                    let rest = if holds.is_some_and(|h| !h.is_empty()) && (folded(lo) || folded(hi))
                    {
                        held_integral(&uv_and_rate, &g, inner_v, &pieces, tol, rel, halted)
                    } else {
                        integrate_pieces(&f, &pieces, tol, rel, halted)
                    };
                    for i in 0..K {
                        sum[i] += rest[i];
                    }
                }
                sum
            }
        },
    };
    // A fitted curve ends within the tolerance of its vertices, not on them, and the feet of its
    // ends miss the vertices' feet, where the coedges beside it end, by as much: the straight
    // steps between them close the loop the face's integral runs round, through the same points
    // for every face and every solid that shares the vertex.
    // An edge along a parameter line of its surface, or one whose parameter curve is given, ends
    // as near its vertices and no nearer, and takes the same steps: a circle round a cylinder,
    // beside a fitted curve that stops half the tolerance below it, would else leave the loop
    // open by that, and Green's theorem over an open loop is off by the gap times its distance
    // from where the inner integral starts, a ten-thousandth of a square millimetre on a
    // cylinder a metre round. Such an edge's ends are read where its integral runs, with no
    // projection, and its step is taken only where it is as short as a tolerance is: at a pole
    // or a cusp of the parameter lines a vertex's foot is no one point.
    let plain = matches!(coedge.pcurve, PCurve::Projected { .. }) && iso.is_none();
    if let Some(curve) = &edge.curve {
        let step = |p: Vec2, q: Vec2| -> [f64; K] {
            let d = q - p;
            let mut out = [0.0; K];
            for s in [0.5 - 0.5 / 3f64.sqrt(), 0.5 + 0.5 / 3f64.sqrt()] {
                let uv = p + d * s;
                let g = if inner_v {
                    inner(uv.x, uv.y).map(|g| -g * d.x)
                } else {
                    inner(uv.y, uv.x).map(|g| g * d.y)
                };
                for i in 0..K {
                    out[i] += 0.5 * g[i];
                }
            }
            out
        };
        // A curve that ends on its vertex has the vertex's foot there already.
        let gap = |t: f64, v: VertexId| -> Option<(Vec2, Vec2)> {
            let (p, q) = (curve.eval(t), b.vertex(v).point);
            if p == q {
                return None;
            }
            if plain {
                let at = uv_and_rate(t).0;
                return Some((at, surface.project_near(q, at)));
            }
            let at = match (iso, &coedge.pcurve) {
                (None, _) | (_, PCurve::Affine { .. } | PCurve::Spline { .. }) => uv_and_rate(t).0,
                (Some(_), PCurve::Projected { .. }) => {
                    if (t == t0) != coedge.reversed {
                        table[0]
                    } else {
                        table[TABLE]
                    }
                }
            };
            let foot = surface.project_near(q, at);
            let near = 1e-6 * (1.0 + at.x.abs().max(at.y.abs()));
            let d = foot - at;
            if d.x.abs() <= near && d.y.abs() <= near {
                return Some((at, foot));
            }
            if let (Surface::Nurbs(n), PCurve::Spline { .. }) = (surface, &coedge.pcurve)
                && short_step(n, at, foot, q)
            {
                return Some((at, foot));
            }
            None
        };
        let into = gap(t0, edge.start).map(|(at, foot)| step(foot, at));
        let out_of = gap(t1, edge.end).map(|(at, foot)| step(at, foot));
        for g in [into, out_of].into_iter().flatten() {
            for i in 0..K {
                sum[i] += g[i];
            }
        }
    }
    if coedge.reversed {
        sum.map(|x| -x)
    } else {
        sum
    }
}

/// `∫ G dv` along a coedge from the first of `cuts` to the last, in its edge's direction, by
/// [`Polar`]: each run of pieces takes the pole on its side, and `Φ` is taken where a run ends.
/// `uv_and_rate` gives the parameters and their rate at an edge parameter, and `table` the
/// coedge's entries from `a` to `z`. `halted` is as [`integrate_pieces`] takes it.
#[allow(clippy::too_many_arguments)]
fn past_poles<const K: usize>(
    polar: &Polar<'_, K>,
    uv_and_rate: &dyn Fn(f64) -> (Vec2, Vec2),
    table: &[Vec2],
    (a, z): (f64, f64),
    mut cuts: Vec<f64>,
    tol: [f64; K],
    rel: f64,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    let (t0, t1) = (cuts[0], cuts[cuts.len() - 1]);
    let mid = polar.poles.iter().sum::<f64>() / polar.poles.len() as f64;
    let north = |t: f64| uv_and_rate(t).0.y > mid;
    if polar.poles.len() == 2 {
        // A step of the table that crosses the poles' middle is a piece of its own, so the pieces
        // either side keep away from the far pole.
        let at = |k: usize| a + (z - a) * k as f64 / TABLE as f64;
        let sides: Vec<bool> = (0..=TABLE)
            .map(|k| table.get(k).map_or_else(|| north(at(k)), |uv| uv.y > mid))
            .collect();
        for k in 0..TABLE {
            if sides[k] != sides[k + 1] {
                cuts.extend([at(k), at(k + 1)]);
            }
        }
        cuts.retain(|&t| t >= t0 && t <= t1);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
    }
    let pole_of = |w: &[f64]| match polar.poles[..] {
        [south, _] if !north(0.5 * (w[0] + w[1])) => south,
        _ => polar.poles[polar.poles.len() - 1],
    };
    let mut sum = [0.0; K];
    let mut start = 0;
    while start + 1 < cuts.len() {
        let pole = pole_of(&cuts[start..start + 2]);
        let mut end = start + 1;
        while end + 1 < cuts.len() && pole_of(&cuts[end..end + 2]) == pole {
            end += 1;
        }
        let h = |t: f64| {
            let (uv, rate) = uv_and_rate(t);
            (polar.across)(pole, uv.x, uv.y).map(|x| -x * rate.x)
        };
        let run = integrate_pieces(&h, &cuts[start..=end], tol, rel, halted);
        let (p, q) = (uv_and_rate(cuts[start]).0, uv_and_rate(cuts[end]).0);
        let (from, to) = (
            (polar.corner)(pole, p.x, p.y),
            (polar.corner)(pole, q.x, q.y),
        );
        for i in 0..K {
            sum[i] += run[i] + to[i] - from[i];
        }
        start = end;
    }
    sum
}

/// Whether a projected coedge's table runs along one parameter line of its surface: `v` the same
/// at every entry (`true`) or `u`, and that value.
///
/// Or, on a spline, both ends lie on one side of its domain and the point on that side at each
/// entry's other parameter is within [`tol::LINEAR`](crate::tol::LINEAR) of the entry's own. A curve running
/// along a side, within its tolerance of it, has feet on the side and just inside it by turns,
/// and where the surface nearly drops rank, as toward a corner its side shrinks into, the feet
/// just inside it wander across by far more in the parameter than in space. Their rate then
/// jumps from the side's along it to the inside's, a quotient of two small numbers, at every
/// turn, and an adaptive rule can settle it only by halving to rounding. The region along the
/// side differs from the one the feet bound by a sliver within the tolerance.
fn iso_line(surface: &Surface, table: &[Vec2]) -> Option<(bool, f64)> {
    let first = *table.first()?;
    let same = |x: f64, y: f64| (x - y).abs() <= 1e-12 * (1.0 + y.abs());
    if table.iter().all(|p| same(p.y, first.y)) {
        return Some((true, first.y));
    }
    if table.iter().all(|p| same(p.x, first.x)) {
        return Some((false, first.x));
    }
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let ((u0, u1), (v0, v1)) = n.domain();
    let sides = [
        (true, v0, n.v_period()),
        (true, v1, n.v_period()),
        (false, u0, n.u_period()),
        (false, u1, n.u_period()),
    ];
    sides.into_iter().find_map(|(v_fixed, at, period)| {
        // Moving either end onto the side leaves a gap to the next
        // coedge in parameter space, even when the gap in space is tiny.
        let fixed = |p: &Vec2| if v_fixed { p.y } else { p.x };
        if !same(fixed(&first), at) || !same(fixed(table.last()?), at) {
            return None;
        }
        let on = |p: &Vec2| {
            let q = if v_fixed {
                Vec2::new(p.x, at)
            } else {
                Vec2::new(at, p.y)
            };
            (n.eval(q.x, q.y) - n.eval(p.x, p.y)).norm() <= crate::tol::LINEAR
        };
        (period.is_none() && table.iter().all(on)).then_some((v_fixed, at))
    })
}

/// `∫ f` over the pieces between successive `cuts`, each value to its own tolerance in `tol`.
/// `halted` is asked before each piece and each halving: once it says so, nothing more is
/// integrated, and the sum means nothing.
fn integrate_pieces<const K: usize>(
    f: &dyn Fn(f64) -> [f64; K],
    cuts: &[f64],
    tol: [f64; K],
    rel: f64,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    let order = if rel > EXACT { 8 } else { 16 };
    let mut sum = [0.0; K];
    for w in cuts.windows(2) {
        if halted() {
            break;
        }
        // Most pieces are short and smooth, and a pair of nested low rules settles them with a
        // third of the points the halving below takes to accept one. To a rough tolerance the
        // shorter pair settles most of them with half as many again.
        let short = (rel > EXACT)
            .then(|| kronrod_k(f, w[0], w[1], tol, &KRONROD_7))
            .flatten();
        let r = match short.or_else(|| kronrod_k(f, w[0], w[1], tol, &KRONROD_15)) {
            Some(r) => r,
            None => {
                let (whole, _) = gauss_k(f, w[0], w[1], order);
                adapt_k(f, (w[0], w[1]), whole, tol, order, 0, f64::INFINITY, halted)
            }
        };
        for i in 0..K {
            sum[i] += r[i];
        }
    }
    sum
}

/// How many rounding errors of a rule's own sum two rules may differ by and still agree: halving
/// cannot settle a difference that small, since each half's sum is rounded as coarsely.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The share of its last miss a halving must cut an adaptive rule's miss to, below which the miss
/// is the rule's error and above which it is noise in the integrand.
const STALL: f64 = 0.75;

/// The largest share of the size of an integrand's values that its noise is taken to reach. A face
/// integral's boundary integrand is itself an inner integral. A rough one is by a fixed rule on
/// each knot span the inner parameter crosses, with no halving, so it jumps by that rule's error
/// on `|su × sv|` each time the boundary crosses a knot. An exact one is settled to the face's
/// tolerance ([`settled`]), and jumps by no more than that. The rate of a projected parameter
/// curve is noisy too, and [`ON_FOLD`] is sized by this.
const NOISE: f64 = 1e-6;

/// `∫ f` over `[a, b]` by a Kronrod rule where the Gauss rule inside it agrees to `tol`: the Gauss
/// rule is then that accurate itself, and the Kronrod rule more so.
fn kronrod_k<const K: usize>(
    f: &dyn Fn(f64) -> [f64; K],
    a: f64,
    b: f64,
    tol: [f64; K],
    rule: &[(f64, f64, f64)],
) -> Option<[f64; K]> {
    let (m, h) = ((a + b) * 0.5, (b - a) * 0.5);
    let (mut kr, mut ga, mut size) = ([0.0; K], [0.0; K], [0.0; K]);
    for &(x, wk, wg) in rule {
        let (l, r) = if x == 0.0 {
            (f(m), [0.0; K])
        } else {
            (f(m - h * x), f(m + h * x))
        };
        for i in 0..K {
            kr[i] += wk * (l[i] + r[i]);
            ga[i] += wg * (l[i] + r[i]);
            size[i] += wk * (l[i].abs() + r[i].abs());
        }
    }
    let ok = (0..K).all(|i| {
        let floor = (1e-14 * kr[i].abs()).max(ROUNDING * size[i]);
        ((kr[i] - ga[i]) * h).abs() <= tol[i].max(floor * h.abs())
    });
    ok.then(|| kr.map(|x| x * h))
}

/// The rule's sum, and the sum of its terms' sizes, which its rounding error is a share of.
fn gauss_k<const K: usize>(
    f: &dyn Fn(f64) -> [f64; K],
    a: f64,
    b: f64,
    order: usize,
) -> ([f64; K], [f64; K]) {
    let (m, h) = ((a + b) * 0.5, (b - a) * 0.5);
    let (mut s, mut size) = ([0.0; K], [0.0; K]);
    for &(x, w) in gauss(order) {
        let v = f(m + h * x);
        for i in 0..K {
            s[i] += w * v[i];
            size[i] += w * v[i].abs();
        }
    }
    (s.map(|x| x * h), size.map(|x| x * h.abs()))
}

/// `∫ f` over `[a, b]`, halved until the rule over the halves agrees with `whole`, the rule over
/// the whole, to `tol`. `last` is how many times its tolerance the halves of the piece this one was
/// cut from missed by. The tolerance halves with the piece, so where the rules differ by noise in
/// `f` (small jumps where an inner rule changes) and not by the rule's error, which shrinks by
/// orders with each halving, they miss by about as many times at every depth: once a halving no
/// longer cuts the miss to below `STALL` of the last, and the miss is within `NOISE` of the size
/// of `f` there, the halves are as near as `f` allows and are taken (the round-off test of
/// Piessens et al. 1983). Across a kink the miss halves each time. Once `halted` says so, `whole`
/// is taken.
#[allow(clippy::too_many_arguments)]
fn adapt_k<const K: usize>(
    f: &dyn Fn(f64) -> [f64; K],
    (a, b): (f64, f64),
    whole: [f64; K],
    tol: [f64; K],
    order: usize,
    depth: u32,
    last: f64,
    halted: &dyn Fn() -> bool,
) -> [f64; K] {
    if halted() {
        return whole;
    }
    let m = 0.5 * (a + b);
    let ((l, ls), (r, rs)) = (gauss_k(f, a, m, order), gauss_k(f, m, b, order));
    let mut both = [0.0; K];
    for i in 0..K {
        both[i] = l[i] + r[i];
    }
    let miss = (0..K)
        .map(|i| {
            let floor = (1e-14 * both[i].abs()).max(ROUNDING * (ls[i] + rs[i]));
            (both[i] - whole[i]).abs() / tol[i].max(floor)
        })
        .fold(0.0, f64::max);
    // A miss larger than `NOISE` of the size of `f` is the rule's error, however slowly it shrinks.
    let small = (0..K).all(|i| (both[i] - whole[i]).abs() <= NOISE * (ls[i] + rs[i]));
    if miss <= 1.0 || depth >= DEEPEST || (small && miss >= STALL * last) {
        return both;
    }
    let half = tol.map(|t| t * 0.5);
    let x = adapt_k(f, (a, m), l, half, order, depth + 1, miss, halted);
    let y = adapt_k(f, (m, b), r, half, order, depth + 1, miss, halted);
    let mut out = [0.0; K];
    for i in 0..K {
        out[i] = x[i] + y[i];
    }
    out
}

/// A centre and size for conditioning the integrals. The vertices' box serves: it costs no
/// surface search, which matters when every solid of a large arena is measured in turn. Fewer than
/// four vertices span no volume (a ring has one), and a tolerance sized to them is unreachable.
///
/// The size is the box's own however small: the tolerances are shares of it, so a solid a
/// thousandth across is measured to as many digits as one a thousand across.
fn reference(b: &Brep) -> (Point3, f64) {
    if b.vertex_ids().nth(3).is_none() {
        return moment_reference(b);
    }
    let mut bb = Aabb::EMPTY;
    for v in b.vertex_ids() {
        bb.add(b.vertex(v).point);
    }
    sized(&bb)
}

/// A box's middle and diagonal, the reference it gives the integrals; the origin and 1 for a box
/// that holds nothing or a single point, which has no size to give.
fn sized(bb: &Aabb) -> (Point3, f64) {
    if bb.is_empty() || bb.diagonal() == 0.0 {
        (Vec3::ZERO, 1.0)
    } else {
        (bb.center(), bb.diagonal())
    }
}

/// The signed area loop `lp` encloses in its face's parameter plane, `∮ u dv` integrated on its
/// coedges' exact parameter curves. The checker's sampled outline cannot settle the sign of a sliver
/// narrower than its chords' sag, and this can.
pub(crate) fn loop_area(b: &Brep, lp: LoopId) -> f64 {
    // About the loop's own corner and to its own size: about the plane's origin a sliver's area
    // is the small difference of large terms, below a tolerance sized to the whole model. A
    // billionth of its box settles a sliver's sign; tighter, the quadrature splits to its limit.
    let uvs: Vec<Vec2> = b
        .lp(lp)
        .coedges
        .iter()
        .flat_map(|&co| b.coedge_uvs(co, &coedge_params(b, co, 8)))
        .collect();
    let Some(&corner) = uvs.first() else {
        return 0.0;
    };
    let mut bb = Aabb::EMPTY;
    for uv in &uvs {
        bb.add(Point3::new(uv.x, uv.y, 0.0));
    }
    let size = bb.diagonal();
    let tol = [ROUGH * size * size];
    b.lp(lp)
        .coedges
        .iter()
        .map(|&co| {
            let table = pcurve_table(b, co);
            let inner = |_, to| [to - corner.x];
            let held = side_holds(b, co, &table);
            let held = held.as_deref();
            coedge_integral(
                b,
                co,
                &table,
                &inner,
                false,
                None,
                tol,
                EXACT,
                held,
                &|| false,
            )[0]
        })
        .sum()
}

pub fn face_area(b: &Brep, f: FaceId) -> f64 {
    face_area_in(&Ctx::NONE, b, f).expect("a context never canceled")
}

/// [`face_area`] under `ctx`, using the exact face integral.
pub(crate) fn face_area_in(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<f64> {
    ctx.poll()?;
    let (c, scale) = reference(b);
    Ok(face_integrals_in(ctx, b, f, c, scale, EXACT)?.0)
}

/// The signed volume of the cone from `apex` over face `f`: `⅓∬ (p − apex)·n dA`, `n` the face's
/// outward normal. It is negative where the face faces `apex`. Over the faces of a closed shell
/// the shares sum to the volume it encloses, whatever the apex.
pub fn face_volume(b: &Brep, f: FaceId, apex: Point3) -> f64 {
    // Not kept in the face's memo, which holds its share about the arena's own reference point.
    let (_, scale) = reference(b);
    face_integrals_anew(&Ctx::NONE, b, f, apex, scale, EXACT)
        .expect("a context never canceled")
        .1
}

/// The area of every face in the arena.
pub fn area(b: &Brep) -> f64 {
    twins::area(&Ctx::NONE, b).expect("a context never canceled")
}

/// `work` on each of `faces`, in their order, spread over the machine's threads where there is
/// enough of it to pay for them, heaviest first so that no long face starts last.
///
/// Each face's integrals are its own and are summed in the caller's order, so the totals are the
/// same to the last bit on any number of threads. A face's cost is about its boundary integral's
/// smooth pieces, one per span of each edge's curve: an assembly's few fitted sheets can hold
/// tens of thousands of them, and its hundreds of planes and cylinders a handful each.
fn each_face<T: Send>(b: &Brep, faces: &[FaceId], work: impl Fn(FaceId) -> T + Sync) -> Vec<T> {
    let order: Vec<(usize, usize)> = faces
        .iter()
        .enumerate()
        .map(|(k, &f)| (pieces(b, f), k))
        .collect();
    // A small solid is measured on the calling thread alone: its few pieces take less time
    // than starting threads would.
    let most = (order.iter().map(|w| w.0).sum::<usize>() / PIECES_PER_THREAD).min(faces.len());
    each_face_on(most, faces, order, work)
}

/// [`each_face`] under `ctx`, reporting [`Stage::Measuring`] and counting faces as they are
/// done; [`Error::Canceled`] where `ctx` is canceled before the last face. Unwatched, it is
/// [`each_face`] itself, with no poll in its loop.
fn each_face_in<T: Send>(
    ctx: &Ctx,
    b: &Brep,
    faces: &[FaceId],
    work: impl Fn(FaceId) -> T + Sync,
) -> Result<Vec<T>> {
    if !ctx.is_watched() {
        return Ok(each_face(b, faces, work));
    }
    ctx.enter(Stage::Measuring, Some(faces.len()));
    let out = each_face(b, faces, |f| {
        ctx.poll().ok()?;
        let r = work(f);
        ctx.advance();
        Some(r)
    });
    out.into_iter()
        .collect::<Option<Vec<T>>>()
        .ok_or(Error::Canceled)
}

/// How many smooth pieces face `f`'s boundary integrals take at the least: one per span of each
/// of its edges' curves.
fn pieces(b: &Brep, f: FaceId) -> usize {
    b.face(f)
        .loops
        .iter()
        .flat_map(|&lp| &b.lp(lp).coedges)
        .map(|&co| {
            let edge = b.edge(b.coedge(co).edge);
            let (t0, t1) = edge.range;
            1 + edge
                .curve
                .as_ref()
                .map_or(0, |c| c.breakpoints(t0, t1).len())
        })
        .sum()
}

/// [`each_face`] on at most `most` threads, `order` each face's weight and place in `faces`.
fn each_face_on<T: Send>(
    most: usize,
    faces: &[FaceId],
    mut order: Vec<(usize, usize)>,
    work: impl Fn(FaceId) -> T + Sync,
) -> Vec<T> {
    if most <= 1 {
        return faces.iter().map(|&f| work(f)).collect();
    }
    order.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
    let next = AtomicUsize::new(0);
    let runs = threads::spread(most, || {
        let mut mine = Vec::new();
        while let Some(&(_, k)) = order.get(next.fetch_add(1, Ordering::Relaxed)) {
            mine.push((k, work(faces[k])));
        }
        mine
    });
    let mut done: Vec<(usize, T)> = runs.into_iter().flatten().collect();
    done.sort_by_key(|d| d.0);
    done.into_iter().map(|d| d.1).collect()
}

/// How many smooth boundary pieces, summed over an arena's faces, are worth a thread of their own
/// in [`each_face`].
const PIECES_PER_THREAD: usize = 512;

/// The boundary integrals' tolerance relative to the model's size: area to `EXACT·size²`, volume
/// to `EXACT·size³`.
const EXACT: f64 = 1e-14;
/// The tolerance that settles only a volume's sign.
const ROUGH: f64 = 1e-9;

/// The least relative tolerance a model `scale` across about `c` can be integrated to: every point
/// it evaluates is rounded to the last digits of its coordinates, `ε·|c|`, so far from the origin
/// [`EXACT`] is below that noise and refinement never stops.
fn noise_floor(c: Point3, scale: f64) -> f64 {
    64.0 * f64::EPSILON * c.norm() / scale
}

fn solid_volume_to(b: &Brep, s: SolidId, rel: f64) -> f64 {
    let (c, scale) = reference(b);
    b.solid_faces(s)
        .into_iter()
        .map(|f| face_integrals(b, f, c, scale, rel).1)
        .sum()
}

/// The enclosed volume: positive for an outward-oriented solid.
pub fn solid_volume(b: &Brep, s: SolidId) -> f64 {
    solid_volume_to(b, s, EXACT)
}

/// [`solid_volume`] under `ctx`, using the exact face integrals in face order.
pub(crate) fn solid_volume_in(ctx: &Ctx, b: &Brep, s: SolidId) -> Result<f64> {
    let (c, scale) = reference(b);
    let mut total = 0.0;
    for f in b.solid_faces(s) {
        ctx.poll()?;
        total += face_integrals_in(ctx, b, f, c, scale, EXACT)?.1;
    }
    Ok(total)
}

/// The enclosed volume where its sign is all that matters: a rough integral when that is far
/// from zero, the exact one otherwise. It costs a fraction of [`solid_volume`] on a solid with
/// many spline faces, and each face's rough share is worked out once for its geometry, so a
/// face a boolean passes through costs nothing the next time.
pub fn solid_volume_sign(b: &Brep, s: SolidId) -> f64 {
    let (c, scale) = reference(b);
    // Over a closed shell the vector areas sum to zero, so each face's share may be taken about
    // its own anchor and moved to `c` by its vector area.
    let rough: f64 = b
        .solid_faces(s)
        .into_iter()
        .map(|f| {
            let fv = rough_volume(b, f);
            fv.volume + (fv.anchor - c).dot(fv.vector_area) / 3.0
        })
        .sum();
    if rough.abs() > 1e4 * ROUGH * scale * scale * scale {
        rough
    } else {
        solid_volume(b, s)
    }
}

/// The volume the closed surface of `faces` encloses, outward normals positive, where its sign is
/// all that matters: [`solid_volume_sign`] for any set of faces.
pub(crate) fn enclosed_volume_sign(b: &Brep, faces: &[FaceId]) -> f64 {
    enclosed_volume_sign_in(&Ctx::NONE, b, faces).expect("a context never canceled")
}

/// [`enclosed_volume_sign`] under `ctx`: [`Error::Canceled`] once it is canceled, with no face's
/// memo given a share the cancellation cut short.
pub(crate) fn enclosed_volume_sign_in(ctx: &Ctx, b: &Brep, faces: &[FaceId]) -> Result<f64> {
    let (c, scale) = reference(b);
    let mut rough = 0.0;
    for fv in each_face(b, faces, |f| rough_volume_in(ctx, b, f)) {
        let fv = fv?;
        rough += fv.volume + (fv.anchor - c).dot(fv.vector_area) / 3.0;
    }
    if rough.abs() > 1e4 * ROUGH * scale * scale * scale {
        return Ok(rough);
    }
    let mut exact = 0.0;
    for &f in faces {
        ctx.poll()?;
        exact += face_integrals_in(ctx, b, f, c, scale, EXACT)?.1;
    }
    Ok(exact)
}

/// Works out face `f`'s rough volume share now, in its memo: a copy moved rigidly keeps it.
pub(crate) fn prime_face_volume(b: &Brep, f: FaceId) {
    rough_volume(b, f);
}

fn rough_volume(b: &Brep, f: FaceId) -> FaceVolume {
    rough_volume_in(&Ctx::NONE, b, f).expect("a context never canceled")
}

/// [`rough_volume`] under `ctx`, kept in the face's memo only when worked out whole.
fn rough_volume_in(ctx: &Ctx, b: &Brep, f: FaceId) -> Result<FaceVolume> {
    let memo = &b.memo(f).volume;
    if let Some(v) = memo.get() {
        return Ok(*v);
    }
    let (anchor, scale) = face_reference(b, f);
    let v = FaceVolume {
        anchor,
        volume: face_integrals_in(ctx, b, f, anchor, scale, ROUGH)?.1,
        vector_area: vector_area(b, f, anchor, scale),
    };
    Ok(*memo.get_or_init(|| v))
}

/// [`reference`] for one face, from the vertices its edges end at and three points along each
/// edge: a disc's rim is one edge from a vertex back to it, and a tolerance sized to that one
/// point is unreachable however large the disc.
fn face_reference(b: &Brep, f: FaceId) -> (Point3, f64) {
    let mut bb = Aabb::EMPTY;
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let e = b.edge(b.coedge(co).edge);
            bb.add(b.vertex(e.start).point);
            bb.add(b.vertex(e.end).point);
            if let Some(c) = &e.curve {
                let (t0, t1) = e.range;
                for k in 1..4 {
                    bb.add(c.eval(t0 + (t1 - t0) * k as f64 / 4.0));
                }
            }
        }
    }
    sized(&bb)
}

/// `∬ n dA` over the face, as `½∮ (p − a) × dp` round its loops (Stokes), to the rough tolerance.
fn vector_area(b: &Brep, f: FaceId, a: Point3, scale: f64) -> Vec3 {
    let tol = ROUGH * scale * scale;
    let mut sum = Vec3::ZERO;
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let coedge = b.coedge(co);
            let edge = b.edge(coedge.edge);
            let Some(c) = &edge.curve else { continue };
            let g = |t: f64| {
                let (p, dp) = c.d1(t);
                (p - a).cross(dp) * 0.5
            };
            let (t0, t1) = edge.range;
            let mut cuts = vec![t0];
            cuts.extend(c.breakpoints(t0, t1));
            cuts.push(t1);
            let mut along = Vec3::ZERO;
            for w in cuts.windows(2) {
                along += integrate_vec(&g, w[0], w[1], tol);
            }
            sum = if coedge.reversed {
                sum - along
            } else {
                sum + along
            };
        }
    }
    sum
}

fn gauss_vec(g: &dyn Fn(f64) -> Vec3, a: f64, b: f64) -> Vec3 {
    let (m, h) = ((a + b) * 0.5, (b - a) * 0.5);
    let mut s = Vec3::ZERO;
    for &(x, w) in gauss(8) {
        s += g(m + h * x) * w;
    }
    s * h
}

/// `∫ g` over `[a, b]`, halved until two levels agree to `tol`.
fn integrate_vec(g: &dyn Fn(f64) -> Vec3, a: f64, b: f64, tol: f64) -> Vec3 {
    fn rec(g: &dyn Fn(f64) -> Vec3, a: f64, b: f64, whole: Vec3, tol: f64, depth: u32) -> Vec3 {
        let m = 0.5 * (a + b);
        let (l, r) = (gauss_vec(g, a, m), gauss_vec(g, m, b));
        let both = l + r;
        if (both - whole).norm() <= tol || depth >= 20 {
            return both;
        }
        rec(g, a, m, l, 0.5 * tol, depth + 1) + rec(g, m, b, r, 0.5 * tol, depth + 1)
    }
    rec(g, a, b, gauss_vec(g, a, b), tol, 0)
}

/// The volume of every solid in the arena.
pub fn volume(b: &Brep) -> f64 {
    twins::volume(&Ctx::NONE, b).expect("a context never canceled")
}

/// [`volume`] to `rel` of the model's size cubed rather than to the last digits: each face's
/// integral stops refining once two levels agree that well.
pub fn volume_to(b: &Brep, rel: f64) -> f64 {
    b.solid_ids().map(|s| solid_volume_to(b, s, rel)).sum()
}

/// [`area`] and [`volume`] together, integrating each face once.
pub fn area_and_volume(b: &Brep) -> (f64, f64) {
    twins::area_and_volume(&Ctx::NONE, b).expect("a context never canceled")
}

/// Volume, centre and inertia of solids at unit density, in mm: `inertia` is the tensor
/// `∭ (|r|²·I − r rᵀ) dV` about the centre, so its diagonal holds the moments about axes through
/// the centre and its off-diagonal the negated products.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct MassProperties {
    pub volume: f64,
    pub centre: Point3,
    pub inertia: [[f64; 3]; 3],
}

/// The mass properties of every solid in the arena together.
pub fn mass_properties(b: &Brep) -> MassProperties {
    twins::mass_properties(&Ctx::NONE, b).expect("a context never canceled")
}

/// The mass properties of one solid.
pub fn solid_mass_properties(b: &Brep, s: SolidId) -> MassProperties {
    let (c, scale) = moment_reference(b);
    let mut m = [0.0; 10];
    for f in b.solid_faces(s) {
        let fm = face_moments(b, f, c, scale);
        for i in 0..10 {
            m[i] += fm[i];
        }
    }
    from_moments(m, c)
}

/// [`reference`] from the geometry's loose box rather than its vertices: a moment that symmetry
/// makes zero settles only to a tolerance in the model's size, and a torus or a ball has one
/// vertex or none to give it.
fn moment_reference(b: &Brep) -> (Point3, f64) {
    sized(&loose_bbox(b))
}

/// Mass properties from the volume and the first and second moments about `c`, in
/// [`face_moments`]' order: the second moments move to the centre by `S − V d dᵀ`.
fn from_moments(m: [f64; 10], c: Point3) -> MassProperties {
    let v = m[0];
    let d = if v == 0.0 {
        [0.0; 3]
    } else {
        [m[1] / v, m[2] / v, m[3] / v]
    };
    let about_c = [[m[4], m[7], m[9]], [m[7], m[5], m[8]], [m[9], m[8], m[6]]];
    let mut s = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            s[i][j] = about_c[i][j] - v * d[i] * d[j];
        }
    }
    let trace = s[0][0] + s[1][1] + s[2][2];
    let mut inertia = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            inertia[i][j] = if i == j { trace } else { 0.0 } - s[i][j];
        }
    }
    MassProperties {
        volume: v,
        centre: c + Vec3::new(d[0], d[1], d[2]),
        inertia,
    }
}

/// The Betti numbers of the arena's point set: its separate pieces, the tunnels through them and
/// the voids they enclose, where pieces of a solid that touch are one piece.
///
/// The point set is its interior and its boundary complex `B`, so its Euler characteristic is
/// `χ(B) − χ(M)/2`, `M` the closed surface `B` becomes with every contact pulled apart: an edge
/// that `k` pairs of faces use becomes `k` edges, and a vertex `m` fans of faces meet at becomes
/// `m`. Each solid is one piece. Faces' outer sides joined across each edge's empty wedges bound
/// the regions of empty space; a group whose faces, with their outward normals, enclose negative
/// volume faces into the region it bounds, a void, and one enclosing positive volume is the
/// outside of the material it wraps. Tunnels are what is left: `b1 = b0 + b2 − χ`.
/// How many regions of material the fans of faces `fans` at `v`, a point where pieces touch and no
/// edge they share, bound round it: each fan's faces cut a small sphere round `v` along a circle,
/// and the circles part the sphere into regions, material and empty by turns. Two fans bound one
/// region of material when each lies on the other's material side and no fan parts them, read
/// from a point of each fan's faces `scale` from `v`.
fn material_regions(b: &Brep, v: VertexId, fans: &[Vec<FaceId>], scale: f64) -> usize {
    let p = b.vertex(v).point;
    let near: Vec<Option<Point3>> = fans.iter().map(|fs| point_near(b, fs, p, scale)).collect();
    let n = fans.len();
    // side[i][j]: whether fan j lies on fan i's material side.
    let side: Vec<Vec<Option<bool>>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| near[j].and_then(|q| material_side(b, &fans[i], v, q)))
                .collect()
        })
        .collect();
    let mut parent: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            i = p[i];
        }
        i
    }
    for i in 0..n {
        for j in i + 1..n {
            let mutual = side[i][j] == Some(true) && side[j][i] == Some(true);
            let parted = (0..n).any(|k| k != i && k != j && side[k][i] != side[k][j]);
            if mutual && !parted {
                let (x, y) = (root(&mut parent, i), root(&mut parent, j));
                parent[x.max(y)] = x.min(y);
            }
        }
    }
    (0..n).filter(|&i| root(&mut parent, i) == i).count()
}

/// A point inside one of the faces `faces`, about `step` from their vertex at `p`.
fn point_near(b: &Brep, faces: &[FaceId], p: Point3, step: f64) -> Option<Point3> {
    for &f in faces {
        let dom = crate::boolean::face_domain(b, f);
        let uv0 = dom.surface.project(p);
        let (_, su, sv) = dom.surface.d1(uv0.x, uv0.y);
        let speed = su.norm().max(sv.norm());
        if speed <= 0.0 {
            continue;
        }
        for k in 0..16 {
            let a = TAU * (k as f64 + 0.5) / 16.0;
            let uv = uv0 + Vec2::new(a.cos(), a.sin()) * (step / speed);
            let q = dom.surface.eval(uv.x, uv.y);
            if let crate::boolean::domain::Where::Inside(_) = dom.locate(q) {
                return Some(q);
            }
        }
    }
    None
}

/// Whether `q`, near vertex `v`, lies on the material side of the fan of `faces` there: behind
/// the nearest of the faces, or, nearest an edge of theirs at `v`, behind the faces either side.
fn material_side(b: &Brep, faces: &[FaceId], v: VertexId, q: Point3) -> Option<bool> {
    use crate::boolean::domain::Where;
    let mut best: Option<(f64, Point3, Vec3)> = None;
    fn keep(best: &mut Option<(f64, Point3, Vec3)>, d: f64, r: Point3, n: Vec3) {
        if best.is_none_or(|x| d < x.0) {
            *best = Some((d, r, n));
        }
    }
    for &f in faces {
        let dom = crate::boolean::face_domain(b, f);
        // The face's own pair: a surface of revolution whose meridian crosses its axis gives the
        // point the other half's too, where the normal is the other way.
        let uv = face_params(b, f, q);
        let r = dom.surface.eval(uv.x, uv.y);
        if dom.locate(r) != Where::Outside {
            keep(&mut best, r.dist(q), r, dom.outward(uv));
        }
    }
    if best.is_none() {
        let outward = |g: FaceId, r: Point3| {
            let face = b.face(g);
            let uv = face_params(b, g, r);
            let n = face.surface.normal(uv.x, uv.y);
            if face.reversed { -n } else { n }
        };
        for &f in faces {
            for &lp in &b.face(f).loops {
                for &c in &b.lp(lp).coedges {
                    let id = b.coedge(c).edge;
                    let e = b.edge(id);
                    let Some(curve) = &e.curve else { continue };
                    if e.start != v && e.end != v {
                        continue;
                    }
                    let r = curve.eval(curve.project(q, e.range.0, e.range.1));
                    let n = b
                        .edge_uses(id)
                        .iter()
                        .map(|&d| b.coedge_face(d))
                        .filter(|g| faces.contains(g))
                        .fold(Vec3::ZERO, |a, g| a + outward(g, r));
                    keep(&mut best, r.dist(q), r, n);
                }
            }
        }
    }
    let (_, r, n) = best?;
    let d = (q - r).dot(n);
    (d.abs() > 1e-3 * crate::tol::LINEAR).then_some(d < 0.0)
}

pub fn betti(b: &Brep) -> [u64; 3] {
    use crate::hash::{HashMap, HashSet};
    let mut verts: HashSet<VertexId> = HashSet::default();
    let (mut edges, mut pulled) = (0i64, 0i64);
    for e in b.edge_ids() {
        let edge = b.edge(e);
        let us = b.edge_uses(e);
        if us.is_empty() {
            continue;
        }
        verts.insert(edge.start);
        verts.insert(edge.end);
        if edge.is_degenerate() {
            continue;
        }
        edges += 1;
        pulled += (us.len() as i64 / 2 - 1).max(0);
    }
    let faces: i64 = b.face_ids().map(|f| 2 - b.face(f).loops.len() as i64).sum();
    let chi_b = verts.len() as i64 - edges + faces;
    // Resolving each vertex where fans meet into the manifold boundary of the interior replaces
    // it by its link, the material on a small sphere round it. Where the vertex ends an edge
    // pieces share, that is one piece of link per fan, and the edge's own term splits them.
    let on_radial: HashSet<VertexId> = b
        .radial_edges()
        .flat_map(|e| [b.edge(e).start, b.edge(e).end])
        .collect();
    let scale = 1e-3 * bbox(b).diagonal();
    let fans: i64 = crate::check::fans_at_vertices(b)
        .into_iter()
        .filter(|(_, fs)| fs.len() > 1)
        .map(|(v, fs)| {
            let f = fs.len() as i64;
            if on_radial.contains(&v) {
                return f - 1;
            }
            let faces: Vec<Vec<FaceId>> = fs
                .iter()
                .map(|fan| fan.iter().map(|&c| b.coedge_face(c)).collect())
                .collect();
            2 * material_regions(b, v, &faces, scale) as i64 - f - 1
        })
        .sum();
    let chi_m = chi_b + fans - pulled;
    let chi = chi_b - chi_m / 2;
    // Faces' outer sides joined across the empty wedges at each edge.
    let ids: Vec<FaceId> = b.face_ids().collect();
    let at: HashMap<FaceId, usize> = ids.iter().enumerate().map(|(i, &f)| (f, i)).collect();
    let mut parent: Vec<usize> = (0..ids.len()).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    for c in b.coedge_ids() {
        if let Some(o) = b.beside(c) {
            let (x, y) = (
                root(&mut parent, at[&b.coedge_face(c)]),
                root(&mut parent, at[&b.coedge_face(o)]),
            );
            if x != y {
                parent[x.max(y)] = x.min(y);
            }
        }
    }
    let mut groups: HashMap<usize, Vec<FaceId>> = HashMap::default();
    for (i, &f) in ids.iter().enumerate() {
        groups.entry(root(&mut parent, i)).or_default().push(f);
    }
    let voids = groups
        .values()
        .filter(|fs| enclosed_volume_sign(b, fs) < 0.0)
        .count() as u64;
    let pieces = b.solid_ids().count() as u64;
    let tunnels = pieces as i64 + voids as i64 - chi;
    [pieces, u64::try_from(tunnels).unwrap_or(0), voids]
}

/// The face's loops as parameter-plane polygons, for point classification.
/// The parameters of the point of face `f`'s surface nearest `p`, from the half of the meridian
/// the face uses where the surface is one of revolution whose meridian crosses its axis: there
/// each point has a pair from either half ([`Surface::project_all`]), whose natural normals are
/// opposite, and the face's is the pair its outline holds. Elsewhere [`Surface::project`].
pub(crate) fn face_params(b: &Brep, f: FaceId, p: Point3) -> Vec2 {
    let s = &b.face(f).surface;
    if !matches!(s, Surface::Revolution(_)) {
        return s.project(p);
    }
    let all = s.project_all(p);
    if all.len() < 2 {
        return all[0];
    }
    face_pair(s, &uv_polygons(b, f), all)
}

/// Of the pairs of parameters `all` of one point on `s`, the one in the face whose outline
/// polygons are `polys`, or else the one from the half of the meridian the face uses.
fn face_pair(s: &Surface, polys: &[Vec<Vec2>], all: Vec<Vec2>) -> Vec2 {
    if let Some(uv) = all.iter().find_map(|&uv| in_face(s, polys, uv)) {
        return uv;
    }
    // Off the face, or on its boundary, where the polygon's winding is moot: the pairs from the
    // face's half of the meridian, the side of the axis its outline lies on. Nearness to the
    // outline alone cannot tell them off the face: a point past a cut not square to the axis can
    // lie nearer the outline in the other half's parameters than in its own.
    let own: Vec<Vec2> = match own_half(s, polys) {
        Some(on_own) => all.iter().copied().filter(|uv| on_own(uv.y)).collect(),
        None => Vec::new(),
    };
    // Among those, or at a pole where neither half is the face's own, the nearest its outline.
    nearest_outline(s, polys, if own.is_empty() { all } else { own })
}

/// Of the pairs of parameters `all` of one point on `s`, the one nearest the outline polygons
/// `polys`: on the face's boundary, the face's own pair lies on it and the other half's is a
/// meridian's length from it.
fn nearest_outline(s: &Surface, polys: &[Vec<Vec2>], all: Vec<Vec2>) -> Vec2 {
    let wrap = |d: f64, period: Option<f64>| match period {
        Some(t) => d - (d / t).round() * t,
        None => d,
    };
    let gap = |uv: Vec2| {
        polys
            .iter()
            .flatten()
            .map(|q| {
                Vec2::new(
                    wrap(q.x - uv.x, s.u_period()),
                    wrap(q.y - uv.y, s.v_period()),
                )
                .norm()
            })
            .fold(f64::INFINITY, f64::min)
    };
    all.into_iter()
        .min_by(|&a, &b| gap(a).total_cmp(&gap(b)))
        .expect("at least one pair")
}

/// On a surface of revolution `s` whose face has the outline polygons `polys`, whether the
/// meridian's point at `v` lies off the axis on the side the face's half of the meridian does, in
/// the meridian's plane: the side of the outline's point farthest from the axis. `None` for
/// another surface, or a face whose outline lies on its axis.
fn own_half<'a>(s: &'a Surface, polys: &[Vec<Vec2>]) -> Option<impl Fn(f64) -> bool + 'a> {
    let Surface::Revolution(r) = s else {
        return None;
    };
    let z = r.axis.unit()?;
    let radial = move |v: f64| {
        let d = r.curve.eval(v) - r.origin;
        d - z * d.dot(z)
    };
    let far = (polys.iter().flatten())
        .map(|q| radial(q.y))
        .max_by(|a, b| a.norm().total_cmp(&b.norm()))
        .filter(|d| d.norm() > crate::tol::LINEAR)?;
    Some(move |v: f64| {
        let at = radial(v);
        at.norm() > crate::tol::LINEAR && at.dot(far) > 0.0
    })
}

/// The sides [`uv_polygons`] draws for each edge.
const POLYGON_SIDES: usize = 64;

pub(crate) fn uv_polygons(b: &Brep, f: FaceId) -> Vec<Vec<Vec2>> {
    uv_polygons_at(b, f, POLYGON_SIDES)
}

/// The edge that side `k` of the polygon [`uv_polygons`] draws for face `f`'s loop `l` is a chord
/// of, and the edge's parameters at the side's ends.
pub(crate) fn uv_polygon_side(b: &Brep, f: FaceId, l: usize, k: usize) -> (EdgeId, f64, f64) {
    let co = b.lp(b.face(f).loops[l]).coedges[k / POLYGON_SIDES];
    let ts = coedge_params(b, co, POLYGON_SIDES);
    let k = k % POLYGON_SIDES;
    (b.coedge(co).edge, ts[k], ts[k + 1])
}

fn uv_polygons_at(b: &Brep, f: FaceId, n: usize) -> Vec<Vec<Vec2>> {
    b.face(f)
        .loops
        .iter()
        .map(|&lp| {
            let mut pts = Vec::new();
            for &co in &b.lp(lp).coedges {
                let uv = b.coedge_uvs(co, &coedge_params(b, co, n));
                pts.extend_from_slice(&uv[..uv.len() - 1]);
            }
            pts
        })
        .collect()
}

/// How many times the loops turn round `p`: the edges that cross `p`'s level to its right,
/// counted up for one rising and down for one falling. An edge owns its lower end and not its
/// upper, so a vertex on the level is counted once.
fn winding(polys: &[Vec<Vec2>], p: Vec2) -> i32 {
    let mut turns = 0;
    for poly in polys {
        for (k, &from) in poly.iter().enumerate() {
            let to = poly[(k + 1) % poly.len()];
            let rising = from.y <= p.y && p.y < to.y;
            let falling = to.y <= p.y && p.y < from.y;
            // `p` lies left of a rising edge, or right of a falling one, when the edge passes
            // on its right.
            let left = (to - from).cross(p - from);
            if rising && left > 0.0 {
                turns += 1;
            } else if falling && left < 0.0 {
                turns -= 1;
            }
        }
    }
    turns
}

/// A face's outline, for telling whether a point of its surface lies on the face.
pub(crate) struct Outline {
    /// Its loops as polygons in its surface's parameters.
    polys: Vec<Vec<Vec2>>,
    /// How far those polygons stray from its edges.
    sag: f64,
    /// Points along each edge, and how far the chords between them stray from the edge.
    rim: Vec<Vec<Point3>>,
    rim_sag: f64,
}

impl Outline {
    pub(crate) fn of(b: &Brep, f: FaceId) -> Outline {
        let mut rim = Vec::new();
        let mut rim_sag: f64 = 0.0;
        for &lp in &b.face(f).loops {
            for &co in &b.lp(lp).coedges {
                let Some(c) = &b.edge(b.coedge(co).edge).curve else {
                    continue;
                };
                let ts = coedge_params(b, co, 64);
                let pts: Vec<Point3> = ts.iter().map(|&t| c.eval(t)).collect();
                for k in 0..ts.len() - 1 {
                    let m = c.eval(0.5 * (ts[k] + ts[k + 1]));
                    rim_sag = rim_sag.max(chord_distance(m, pts[k], pts[k + 1]));
                }
                rim.push(pts);
            }
        }
        Outline {
            polys: uv_polygons(b, f),
            sag: outline_sag(b, f),
            rim,
            rim_sag,
        }
    }

    /// [`Outline::holds`] for `p`, a point of face `f`'s surface, at the parameters the face gives
    /// it. A surface of revolution whose meridian crosses its axis gives each point a pair from
    /// either half of the meridian ([`Surface::project_all`]), whose natural normals are opposite,
    /// and a face uses one half: its pair is the one its polygon holds.
    pub(crate) fn locate(&self, b: &Brep, f: FaceId, p: Point3, within: f64) -> Option<Vec2> {
        let s = &b.face(f).surface;
        let uv = match s {
            Surface::Revolution(_) => face_pair(s, &self.polys, s.project_all(p)),
            _ => s.project(p),
        };
        self.holds(b, f, uv, p, within)
    }

    /// The mean of the outer loop's polygon's corners: parameters on the face's side of any pole
    /// on its boundary, the face's parameters lying wholly on one side of each.
    pub(crate) fn middle(&self) -> Vec2 {
        let Some(outer) = self.polys.first().filter(|p| !p.is_empty()) else {
            return Vec2::ZERO;
        };
        outer.iter().fold(Vec2::ZERO, |s, &q| s + q) * (1.0 / outer.len() as f64)
    }

    /// Where `p`, the point at `uv` of face `f`'s surface, lies on the face: its parameters
    /// there. The polygon decides, except within its chord sag of the boundary, where a polygon
    /// cuts inside a curved edge: there the nearest edge decides by its own side, and a point
    /// within `within` of an edge is on each face it bounds. The edges are asked only where `p`
    /// is that near the chords along them.
    pub(crate) fn holds(
        &self,
        b: &Brep,
        f: FaceId,
        uv: Vec2,
        p: Point3,
        within: f64,
    ) -> Option<Vec2> {
        let polygon = in_face(&b.face(f).surface, &self.polys, uv);
        let near = within.max(2.0 * self.sag) + self.rim_sag;
        let by_rim = self
            .rim
            .iter()
            .flat_map(|pts| pts.windows(2))
            .any(|w| chord_distance(p, w[0], w[1]) <= near);
        if !by_rim {
            return polygon;
        }
        match boundary_side(b, f, p) {
            Some((d, _)) if d <= within => Some(polygon.unwrap_or(uv)),
            Some((d, Some(side))) if d <= 2.0 * self.sag => side.then_some(polygon.unwrap_or(uv)),
            _ => polygon,
        }
    }
}

/// The distance from `p` to the chord from `a` to `b`.
fn chord_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(ab);
    let t = if l2 > 0.0 {
        ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p.dist(a + ab * t)
}

/// How far, in mm, the outline polygons of [`uv_polygons`] stray from face `f`'s edges: a point
/// nearer its boundary than this may lie between a chord and its arc, where a polygon's answer is
/// not the face's.
pub(crate) fn outline_sag(b: &Brep, f: FaceId) -> f64 {
    let s = &b.face(f).surface;
    let mut sag: f64 = 0.0;
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let Some(c) = &b.edge(b.coedge(co).edge).curve else {
                continue;
            };
            let ts = coedge_params(b, co, 64);
            let uv = b.coedge_uvs(co, &ts);
            for k in 0..ts.len() - 1 {
                let m = (uv[k] + uv[k + 1]) * 0.5;
                sag = sag.max(s.eval(m.x, m.y).dist(c.eval(0.5 * (ts[k] + ts[k + 1]))));
            }
        }
    }
    sag
}

/// The distance from `p`, a point on face `f`'s surface, to the face's nearest edge, and which
/// side of that edge it lies on by the edge itself: a loop has the face's material on its left
/// seen from outside, so `p` is on the face where the outward normal crossed with the coedge's
/// direction points towards it. `None` for the side where the nearest point is an edge's end,
/// whose two edges need not agree.
pub(crate) fn boundary_side(b: &Brep, f: FaceId, p: Point3) -> Option<(f64, Option<bool>)> {
    let face = b.face(f);
    let uv = face_params(b, f, p);
    let n = face.surface.normal(uv.x, uv.y);
    let n = if face.reversed { -n } else { n };
    let mut best: Option<(f64, Option<bool>)> = None;
    for &lp in &face.loops {
        for &co in &b.lp(lp).coedges {
            let coedge = b.coedge(co);
            let edge = b.edge(coedge.edge);
            let Some(c) = &edge.curve else {
                continue;
            };
            let (t0, t1) = edge.range;
            let t = c.project(p, t0, t1);
            let (q, d1) = c.d1(t);
            let dist = q.dist(p);
            if best.is_some_and(|(d, _)| d <= dist) {
                continue;
            }
            let end = (t - t0).abs() <= 1e-9 * (1.0 + t0.abs())
                || (t1 - t).abs() <= 1e-9 * (1.0 + t1.abs());
            let along = if coedge.reversed { -d1 } else { d1 };
            // A seam, or a slit the face runs along and back, has the face on both sides.
            let twice = b
                .edge_uses(coedge.edge)
                .iter()
                .filter(|&&u| b.coedge_face(u) == f)
                .count()
                > 1;
            let side = (!end).then(|| twice || n.cross(along).dot(p - q) > 0.0);
            best = Some((dist, side));
        }
    }
    best
}

/// Whether `uv`, or a whole period away from it, lies inside the face.
/// The edge nearest `p`, and how far: of edges equally near, one between two faces before a seam,
/// whose two sides are one face, as where a seam's end meets a rim.
pub fn edge_at(b: &Brep, p: Point3) -> Option<(crate::topo::EdgeId, f64)> {
    let seam = |e: crate::topo::EdgeId| {
        let fs: Vec<FaceId> = b
            .coedge_ids()
            .filter(|&c| b.coedge(c).edge == e)
            .map(|c| b.coedge_face(c))
            .collect();
        fs.len() == 2 && fs[0] == fs[1]
    };
    b.edge_ids()
        .filter_map(|e| {
            let x = b.edge(e);
            let c = x.curve.as_ref()?;
            let (t0, t1) = (x.range.0.min(x.range.1), x.range.0.max(x.range.1));
            Some((e, c.eval(c.project(p, t0, t1)).dist(p)))
        })
        .min_by(|x, y| {
            let key = |z: &(crate::topo::EdgeId, f64)| (z.1 > 10.0 * crate::tol::LINEAR, seam(z.0));
            key(x).cmp(&key(y)).then(x.1.total_cmp(&y.1))
        })
}

/// The outward normal of the boundary at `p`, a point on it: every face holding `p`, within
/// `within`, gives its normal, and where they agree (a face's inside, or a smooth seam such as a
/// fillet's) that is it; at a crease, where they do not, there is none.
pub fn normal_at(b: &Brep, p: Point3, within: f64) -> Option<Vec3> {
    Outlines::new(b).normal_at(p, within)
}

/// A solid's faces, each with its outline in its surface's parameters: drawn once, to ask about
/// many points of its boundary.
pub struct Outlines<'a> {
    b: &'a Brep,
    faces: Vec<(FaceId, Outline)>,
}

impl<'a> Outlines<'a> {
    pub fn new(b: &'a Brep) -> Outlines<'a> {
        Outlines {
            b,
            faces: b.face_ids().map(|f| (f, Outline::of(b, f))).collect(),
        }
    }

    /// Where `p`, a point of the surface of the face `held` names, lies on that face.
    fn on_face(&self, (f, outline): &(FaceId, Outline), p: Point3, within: f64) -> Option<Vec2> {
        outline.locate(self.b, *f, p, within)
    }

    /// As [`normal_at`]. Each face's surface is projected onto once, its nearest point both
    /// measured against `within` and asked of the face's outline.
    pub fn normal_at(&self, p: Point3, within: f64) -> Option<Vec3> {
        let b = self.b;
        let found: Vec<Vec3> = self
            .faces
            .iter()
            .filter_map(|held| {
                let (f, outline) = held;
                let face = b.face(*f);
                let s = &face.surface;
                let near = s.project(p);
                if s.eval(near.x, near.y).dist(p) > within {
                    return None;
                }
                let uv = outline.locate(b, *f, p, within)?;
                let n = s.normal_from(uv.x, uv.y, outline.middle());
                Some(if face.reversed { -n } else { n })
            })
            .collect();
        let first = *found.first()?;
        found
            .iter()
            .all(|n| (*n - first).norm() <= 1e-6)
            .then_some(first)
    }

    /// As [`curvature`].
    pub fn curvature(&self, p: Point3) -> Option<[f64; 2]> {
        let b = self.b;
        // Each surface's point nearest `p`, nearest first: the first its face holds is the
        // nearest point of the faces.
        let mut near: Vec<(f64, usize, Point3)> = self
            .faces
            .iter()
            .enumerate()
            .map(|(k, held)| {
                let s = &b.face(held.0).surface;
                let uv = s.project(p);
                let q = s.eval(uv.x, uv.y);
                (q.dist(p), k, q)
            })
            .collect();
        near.sort_by(|x, y| x.0.total_cmp(&y.0));
        let face = near.into_iter().find_map(|(d, k, q)| {
            let held = &self.faces[k];
            self.on_face(held, q, 0.0).map(|uv| (d, held.0, uv))
        });
        let edge = b
            .edge_ids()
            .filter_map(|e| {
                let edge = b.edge(e);
                let c = edge.curve.as_ref()?;
                let (t0, t1) = (
                    edge.range.0.min(edge.range.1),
                    edge.range.0.max(edge.range.1),
                );
                let q = c.eval(c.project(p, t0, t1));
                Some((q.dist(p), e, q))
            })
            .min_by(|x, y| x.0.total_cmp(&y.0));
        let (f, uv) = match (face, edge) {
            (Some((df, f, uv)), Some((de, ..))) if df <= de + crate::tol::LINEAR => (f, uv),
            (_, Some((_, e, q))) => {
                // On an edge: a crease unless its faces share their tangent plane there, as a
                // fillet and the face it meets do, where either face's curvature answers.
                let faces: Vec<FaceId> = b
                    .coedge_ids()
                    .filter(|&c| b.coedge(c).edge == e)
                    .map(|c| b.coedge_face(c))
                    .collect();
                let normal = |f: FaceId| {
                    let s = &b.face(f).surface;
                    let uv = face_params(b, f, q);
                    let n = s.normal(uv.x, uv.y);
                    (if b.face(f).reversed { -n } else { n }, uv)
                };
                let (&f0, &f1) = (faces.first()?, faces.get(1)?);
                let ((n0, uv0), (n1, _)) = (normal(f0), normal(f1));
                if n0.cross(n1).norm() > 1e-9 || n0.dot(n1) < 0.0 {
                    return None;
                }
                (f0, uv0)
            }
            (Some((_, f, uv)), None) => (f, uv),
            (None, None) => return None,
        };
        let face = b.face(f);
        principal(&face.surface, uv, face.reversed)
    }
}

/// The face nearest `p` among those whose own region, not just their surface, holds the point of
/// their surface nearest `p`; with that distance.
pub fn face_at(b: &Brep, p: Point3) -> Option<(FaceId, f64)> {
    use std::sync::OnceLock;

    use crate::boolean::{domain::Where, face_domain};

    let point_box_gap = |bb: Aabb| {
        Vec3::new(
            (bb.min.x - p.x).max(p.x - bb.max.x).max(0.0),
            (bb.min.y - p.y).max(p.y - bb.max.y).max(0.0),
            (bb.min.z - p.z).max(p.z - bb.max.z).max(0.0),
        )
        .norm()
    };
    let domains = b
        .arena()
        .domains
        .get_or_init(|| b.face_ids().map(|_| OnceLock::new()).collect());
    // Search faces whose box is nearer `p` first so farther ones skip projection and domain checks.
    let mut order: Vec<(f64, FaceId)> = b
        .face_ids()
        .map(|f| (point_box_gap(face_box(b, f)), f))
        .collect();
    order.sort_by(|x, y| x.0.total_cmp(&y.0).then_with(|| x.1.cmp(&y.1)));
    let mut best: Option<(FaceId, f64)> = None;
    for (_, f) in order {
        let s = &b.face(f).surface;
        // Every point of a spline surface lies in the convex hull of its control points, so a
        // surface whose whole control box stands strictly farther than `best` cannot improve it.
        if let (Some((_, bd)), Surface::Nurbs(n)) = (best, s) {
            let mut hull = Aabb::EMPTY;
            for &q in n.control_points() {
                hull.add(q);
            }
            let lb = point_box_gap(hull);
            if lb > bd + 1e-9 * (1.0 + lb + bd) {
                continue;
            }
        }
        let uv = s.project(p);
        let foot = s.eval(uv.x, uv.y);
        let d = foot.dist(p);
        if let Some((bf, bd)) = best
            && d.total_cmp(&bd).then_with(|| f.cmp(&bf)).is_ge()
        {
            continue;
        }
        // By the face's exact domain: a polygon of its outline cuts inside a curved edge, and
        // takes a point of a hole's opening for the face round it.
        let dom = domains[f.index()].get_or_init(|| face_domain(b, f).frozen());
        if !matches!(dom.locate(foot), Where::Outside) {
            best = Some((f, d));
        }
    }
    best
}

/// The principal curvatures `[k1, k2]`, `k1 ≥ k2`, 1/mm, of the boundary at its point nearest
/// `p`: positive where the boundary bends away from its outward normal, as on a ball. `None` where
/// that point lies on a crease, an edge whose faces meet at an angle there.
pub fn curvature(b: &Brep, p: Point3) -> Option<[f64; 2]> {
    Outlines::new(b).curvature(p)
}

/// The principal curvatures of `s` at `uv` against its outward normal, `k1 ≥ k2`: the shape
/// operator from the first and second fundamental forms, the second derivatives by central
/// differences of the exact first ones. Where the parameters degenerate (a ball's pole), a point
/// a hair away answers for it.
fn principal(s: &Surface, uv: Vec2, reversed: bool) -> Option<[f64; 2]> {
    let at = |u: f64, v: f64| {
        let (_, su, sv) = s.d1(u, v);
        let n = su.cross(sv).unit()?;
        let n = {
            let natural = s.normal(u, v);
            let n = if n.dot(natural) < 0.0 { -n } else { n };
            if reversed { -n } else { n }
        };
        let (hu, hv) = (1e-5 * (1.0 + u.abs()), 1e-5 * (1.0 + v.abs()));
        let (_, su1, sv1) = s.d1(u + hu, v);
        let (_, su0, sv0) = s.d1(u - hu, v);
        let (_, su3, sv3) = s.d1(u, v + hv);
        let (_, su2, sv2) = s.d1(u, v - hv);
        let suu = (su1 - su0) * (0.5 / hu);
        let svv = (sv3 - sv2) * (0.5 / hv);
        let suv = ((sv1 - sv0) * (0.5 / hu) + (su3 - su2) * (0.5 / hv)) * 0.5;
        let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = e * g - f * f;
        if det <= 1e-24 * (e * g).max(1e-300) {
            return None;
        }
        let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
        // Bending toward the outward normal is negative.
        let h = -(e * nn + g * l - 2.0 * f * m) / (2.0 * det);
        let k = (l * nn - m * m) / det;
        let r = (h * h - k).max(0.0).sqrt();
        Some([h + r, h - r])
    };
    at(uv.x, uv.y).or_else(|| {
        let nudge = 1e-7 * (1.0 + uv.y.abs());
        at(uv.x, uv.y + nudge).or_else(|| at(uv.x, uv.y - nudge))
    })
}

pub(crate) fn in_face(s: &Surface, polys: &[Vec<Vec2>], uv: Vec2) -> Option<Vec2> {
    // Every whole-period shift that lands within the outline's own extent: a face can wind round
    // its surface several times (a bore's wall left between a thread's turns), its outline
    // running on across the parameter plane.
    let (mut lo, mut hi) = (
        Vec2::new(f64::INFINITY, f64::INFINITY),
        Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for q in polys.iter().flatten() {
        lo = Vec2::new(lo.x.min(q.x), lo.y.min(q.y));
        hi = Vec2::new(hi.x.max(q.x), hi.y.max(q.y));
    }
    let shifts = |p: Option<f64>, x: f64, lo: f64, hi: f64| match p {
        Some(t) if lo.is_finite() => {
            let (k0, k1) = (((lo - x) / t).floor() as i64, ((hi - x) / t).ceil() as i64);
            let mut out: Vec<f64> = (k0..=k1).map(|k| k as f64 * t).collect();
            out.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
            out
        }
        _ => vec![0.0],
    };
    for du in shifts(s.u_period(), uv.x, lo.x, hi.x) {
        for dv in shifts(s.v_period(), uv.y, lo.y, hi.y) {
            let q = Vec2::new(uv.x + du, uv.y + dv);
            if winding(polys, q) != 0 {
                return Some(q);
            }
        }
    }
    None
}

/// [`in_face`] with the parameter box `(lo, hi)` of `polys` already computed, avoiding per-call
/// shift vectors and skipping `winding` outside `[lo - tol::LINEAR, hi + tol::LINEAR]`.
pub(crate) fn in_face_in_bounds(
    s: &Surface,
    polys: &[Vec<Vec2>],
    (lo, hi): (Vec2, Vec2),
    uv: Vec2,
) -> Option<Vec2> {
    if !lo.x.is_finite() || !hi.x.is_finite() || !lo.y.is_finite() || !hi.y.is_finite() {
        return None;
    }
    if !uv.x.is_finite() || !uv.y.is_finite() {
        return None;
    }
    let range = |period: Option<f64>, x: f64, lo: f64, hi: f64| match period {
        Some(t) if t.is_finite() && t > 0.0 => (
            t,
            ((lo - x) / t).floor() as i64,
            ((hi - x) / t).ceil() as i64,
        ),
        _ => (0.0, 0, 0),
    };
    let (pu, u0, u1) = range(s.u_period(), uv.x, lo.x, hi.x);
    let (pv, v0, v1) = range(s.v_period(), uv.y, lo.y, hi.y);
    let u_box = (lo.x - tol::LINEAR)..=(hi.x + tol::LINEAR);
    let v_box = (lo.y - tol::LINEAR)..=(hi.y + tol::LINEAR);
    if pv == 0.0 && !v_box.contains(&uv.y) {
        return None;
    }
    for ku in shifts_by_magnitude(u0, u1) {
        let x = uv.x + ku as f64 * pu;
        if !u_box.contains(&x) {
            continue;
        }
        for kv in shifts_by_magnitude(v0, v1) {
            let y = uv.y + kv as f64 * pv;
            if !v_box.contains(&y) {
                continue;
            }
            let q = Vec2::new(x, y);
            if winding(polys, q) != 0 {
                return Some(q);
            }
        }
    }
    None
}

fn shifts_by_magnitude(k0: i64, k1: i64) -> impl Iterator<Item = i64> {
    let (lo, hi) = if k0 <= k1 {
        let min_mag = if k0 > 0 {
            k0.unsigned_abs()
        } else if k1 < 0 {
            k1.unsigned_abs()
        } else {
            0
        };
        (min_mag, k0.unsigned_abs().max(k1.unsigned_abs()))
    } else {
        (1, 0)
    };
    (lo..=hi).flat_map(move |mag| {
        let neg = (mag != 0).then(|| mag.wrapping_neg() as i64);
        let pos = i64::try_from(mag).ok();
        [neg, pos]
            .into_iter()
            .flatten()
            .filter(move |&k| k >= k0 && k <= k1)
    })
}

/// Points of the face where its coordinate along `e` is stationary and that a boundary need not
/// reach: the critical sets of planes, cylinders, cones and extrusions are lines that always meet
/// the boundary or a seam, so only the remaining surfaces have candidates.
fn stationary(s: &Surface, polys: &[Vec<Vec2>], e: Vec3, starts: Option<Vec<Vec2>>) -> Vec<Vec2> {
    let mut cands = Vec::new();
    match s {
        Surface::Sphere(sp) => {
            for d in [e, -e] {
                cands.push(s.project(sp.frame.origin + d * sp.radius));
            }
        }
        Surface::Torus(t) => {
            let l = t.frame.dir_to_local(e);
            let perp = l.x.hypot(l.y);
            if perp > 1e-12 {
                let u0 = l.y.atan2(l.x);
                for (u, r) in [(u0, perp), (u0 + std::f64::consts::PI, -perp)] {
                    let v = l.z.atan2(r);
                    cands.push(Vec2::new(u, v));
                    cands.push(Vec2::new(u, v + std::f64::consts::PI));
                }
            }
        }
        Surface::Revolution(_) | Surface::Ruled(_) | Surface::Nurbs(_) => {
            let (lo, hi) = uv_bounds(polys);
            if let Surface::Revolution(r) = s
                && let Some(found) = revolution_stationary(r, lo, hi, e)
            {
                cands.extend(found);
            } else {
                let n = 12;
                let starts = starts.unwrap_or_else(|| {
                    (0..=n)
                        .flat_map(|i| {
                            (0..=n).map(move |j| {
                                Vec2::new(
                                    lo.x + (hi.x - lo.x) * i as f64 / n as f64,
                                    lo.y + (hi.y - lo.y) * j as f64 / n as f64,
                                )
                            })
                        })
                        .collect()
                });
                for start in starts {
                    let mut uv = start;
                    let grad = |uv: Vec2| {
                        let (_, su, sv) = s.d1(uv.x, uv.y);
                        Vec2::new(su.dot(e), sv.dot(e))
                    };
                    let mut ok = false;
                    for _ in 0..40 {
                        let g = grad(uv);
                        let h = 1e-6;
                        let gu = (grad(Vec2::new(uv.x + h, uv.y))
                            - grad(Vec2::new(uv.x - h, uv.y)))
                            / (2.0 * h);
                        let gv = (grad(Vec2::new(uv.x, uv.y + h))
                            - grad(Vec2::new(uv.x, uv.y - h)))
                            / (2.0 * h);
                        let Some((du, dv)) = solve2(gu.x, gv.x, gu.y, gv.y, -g.x, -g.y) else {
                            break;
                        };
                        uv = Vec2::new(uv.x + du, uv.y + dv);
                        // Converged once the step is lost in the rounding of the parameters
                        // themselves. A profile parametrised by its length runs to hundreds or
                        // thousands, where a step never falls below a fixed 1e-13.
                        if du.abs() + dv.abs() < 1e-13 * (1.0 + uv.x.abs() + uv.y.abs()) {
                            ok = true;
                            break;
                        }
                    }
                    if ok {
                        cands.push(uv);
                    }
                }
            }
        }
        _ => {}
    }
    cands
        .into_iter()
        .filter_map(|uv| in_face(s, polys, uv))
        .collect()
}

/// Closed-form stationary points of `S(u, v)·e` on an off-plane analytic revolution (`Line`,
/// `Circle` or `Ellipse` in a plane parallel to, and strictly offset from, the axis) when `e` is
/// exactly along or square to the axis; returns `None` to keep the general 2D search otherwise.
///
/// With `e = e_a·a + perp·e_hat` (`e_hat ⊥ a`), an axial query (`perp == 0`) depends only on
/// `h(v) = (C(v) − O)·a`, and an axis-square query (`e_a == 0`) with `x(v) = (C(v) − O)·m_rad`
/// strictly away from zero satisfies `ρ(v)² = x(v)² + offset²`, so `ρ′(v) = 0` iff `x′(v) = 0`,
/// with `u = −φ(v)` and `π − φ(v)` in closed form.
fn revolution_stationary(
    r: &crate::geom::Revolution,
    lo: Vec2,
    hi: Vec2,
    e: Vec3,
) -> Option<Vec<Vec2>> {
    if !lo.y.is_finite() || !hi.y.is_finite() || lo.y >= hi.y {
        return Some(Vec::new());
    }
    let a = r.axis.unit()?;
    let pad = 0.05 * (hi.y - lo.y);
    let (v0, v1) = if r.curve.period().is_some() {
        (lo.y - pad, hi.y + pad)
    } else {
        let (d0, d1) = r.curve.domain();
        ((lo.y - pad).max(d0), (hi.y + pad).min(d1))
    };
    let m_rad = off_plane_analytic_radial(r, a, (v0, v1))?;
    let e_a = e.dot(a);
    let e_perp = e - a * e_a;
    let perp = e_perp.norm();
    if perp == 0.0 {
        let mut out = Vec::new();
        for v in r.curve.extremes(a, v0, v1) {
            for k in 0..4 {
                let u = lo.x + (hi.x - lo.x) * (k as f64 + 0.5) / 4.0;
                out.push(Vec2::new(u, v));
            }
        }
        return Some(out);
    }
    if e_a != 0.0 {
        return None;
    }
    let e_hat = e_perp * (1.0 / perp);
    let b_hat = a.cross(e_hat);
    let mut out = Vec::new();
    for v in r.curve.extremes(m_rad, v0, v1) {
        let q = r.curve.eval(v) - r.origin;
        let (x, y) = (q.dot(e_hat), q.dot(b_hat));
        if x.hypot(y) <= tol::LINEAR {
            continue;
        }
        let phi = y.atan2(x);
        out.push(Vec2::new(-phi, v));
        out.push(Vec2::new(std::f64::consts::PI - phi, v));
    }
    Some(out)
}

/// For a `Line`, `Circle` or `Ellipse` lying in a plane parallel to, and strictly offset from,
/// unit axis `a`, staying clear of `(p − r.origin)·m_rad = 0` over `(v0, v1)`, returns the unit
/// direction `m_rad` in that plane square to `a`.
fn off_plane_analytic_radial(
    r: &crate::geom::Revolution,
    a: Vec3,
    (v0, v1): (f64, f64),
) -> Option<Vec3> {
    match &r.curve {
        Curve::Line(l) => {
            let side = a.cross(l.dir).unit()?;
            if (l.origin - r.origin).dot(side).abs() <= tol::LINEAR {
                return None;
            }
            let m_rad = a.cross(side);
            let x0 = (l.origin + l.dir * v0 - r.origin).dot(m_rad);
            let x1 = (l.origin + l.dir * v1 - r.origin).dot(m_rad);
            ((x0 > tol::LINEAR && x1 > tol::LINEAR) || (x0 < -tol::LINEAR && x1 < -tol::LINEAR))
                .then_some(m_rad)
        }
        Curve::Circle(c) => {
            if c.frame.z.dot(a).abs() > tol::ANGULAR {
                return None;
            }
            let side = (c.frame.z - a * c.frame.z.dot(a)).unit()?;
            if (c.frame.origin - r.origin).dot(side).abs() <= tol::LINEAR {
                return None;
            }
            let m_rad = a.cross(side);
            ((c.frame.origin - r.origin).dot(m_rad).abs() > c.radius + tol::LINEAR).then_some(m_rad)
        }
        Curve::Ellipse(c) => {
            if c.frame.z.dot(a).abs() > tol::ANGULAR {
                return None;
            }
            let side = (c.frame.z - a * c.frame.z.dot(a)).unit()?;
            if (c.frame.origin - r.origin).dot(side).abs() <= tol::LINEAR {
                return None;
            }
            let m_rad = a.cross(side);
            ((c.frame.origin - r.origin).dot(m_rad).abs() > c.major.max(c.minor) + tol::LINEAR)
                .then_some(m_rad)
        }
        _ => None,
    }
}

/// Where to look for a B-spline face's stationary points along axis `i`: a few points in each
/// patch that the face's parameter box reaches and whose box pokes out of `bb` on that axis.
fn nurbs_starts(n: &NurbsSurface, polys: &[Vec<Vec2>], bb: &Aabb, i: usize) -> Vec<Vec2> {
    let (lo, hi) = uv_bounds(polys);
    let mut out = Vec::new();
    for q in reached_patches(n, polys) {
        if q.bbox.min[i] >= bb.min[i] && q.bbox.max[i] <= bb.max[i] {
            continue;
        }
        let (u0, u1, v0, v1) = if n.u_period().is_none() && n.v_period().is_none() {
            (
                q.lo.x.max(lo.x),
                q.hi.x.min(hi.x),
                q.lo.y.max(lo.y),
                q.hi.y.min(hi.y),
            )
        } else {
            (q.lo.x, q.hi.x, q.lo.y, q.hi.y)
        };
        for a in 0..3 {
            for c in 0..3 {
                out.push(Vec2::new(
                    u0 + (u1 - u0) * (a as f64 + 0.5) / 3.0,
                    v0 + (v1 - v0) * (c as f64 + 0.5) / 3.0,
                ));
            }
        }
    }
    out
}

pub(crate) fn uv_bounds(polys: &[Vec<Vec2>]) -> (Vec2, Vec2) {
    let (mut lo, mut hi) = (
        Vec2::new(f64::INFINITY, f64::INFINITY),
        Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for p in polys.iter().flatten() {
        lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    (lo, hi)
}

/// The patches of `n` that the parameter box of a face's loops `polys` reaches. A periodic
/// parameter's face may sit a period away from the knot domain; every patch along it counts.
fn reached_patches<'a>(
    n: &'a NurbsSurface,
    polys: &[Vec<Vec2>],
) -> impl Iterator<Item = &'a Patch> + 'a {
    let (lo, hi) = uv_bounds(polys);
    patches_in(n, lo, hi)
}

/// The patches of `n` that the parameter box `lo`–`hi` reaches.
fn patches_in<'a>(n: &'a NurbsSurface, lo: Vec2, hi: Vec2) -> impl Iterator<Item = &'a Patch> + 'a {
    let (pu, pv) = (n.u_period().is_some(), n.v_period().is_some());
    n.patches().iter().filter(move |q| {
        (pu || (q.lo.x <= hi.x && lo.x <= q.hi.x)) && (pv || (q.lo.y <= hi.y && lo.y <= q.hi.y))
    })
}

/// A box that holds every face in the arena, cheaper than [`bbox`] and at most a little larger:
/// a B-spline face counts with the boxes of the patches its parameter box reaches.
pub fn loose_bbox(b: &Brep) -> Aabb {
    tight_or_loose_bbox(b, false)
}

/// A box holding face `f`: the smallest for every surface but a B-spline, where it may be a
/// little larger.
pub fn face_bbox(b: &Brep, f: FaceId) -> Aabb {
    face_box(b, f)
}

/// One face's share of [`loose_bbox`], from its memo.
pub(crate) fn face_box(b: &Brep, f: FaceId) -> Aabb {
    *b.memo(f).loose_box.get_or_init(|| face_loose_box(b, f))
}

/// One face's share of [`loose_bbox`]: its edges' extremes, and for a B-spline face the boxes of
/// the patches it reaches, for any other curved surface its stationary points.
fn face_loose_box(b: &Brep, f: FaceId) -> Aabb {
    let mut bb = Aabb::EMPTY;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let edge = b.edge(b.coedge(co).edge);
            bb.add(b.vertex(edge.start).point);
            bb.add(b.vertex(edge.end).point);
            if let Some(c) = &edge.curve {
                for ax in axes {
                    for t in c.extremes(ax, edge.range.0, edge.range.1) {
                        bb.add(c.eval(t));
                    }
                }
            }
        }
    }
    let s = &b.face(f).surface;
    match s {
        Surface::Nurbs(n) => {
            // A sparse outline, its parameter box widened by a quarter each way, still holds
            // the face's parameters: a pcurve does not bulge that far between samples.
            let (lo, hi) = uv_bounds(&uv_polygons_at(b, f, 8));
            let pad = (hi - lo) * 0.25;
            for q in patches_in(n, lo - pad, hi + pad) {
                bb.union(&q.bbox);
            }
        }
        Surface::Sphere(_) | Surface::Torus(_) | Surface::Revolution(_) | Surface::Ruled(_) => {
            let polys = uv_polygons(b, f);
            for ax in axes {
                for uv in stationary(s, &polys, ax, None) {
                    bb.add(s.eval(uv.x, uv.y));
                }
            }
        }
        _ => {}
    }
    bb
}

/// A box that holds [`face_box`]'s, from control points and closed forms alone: a spline edge or
/// face counts with its control points' box, a sphere or torus with its whole extent. It costs a
/// pass over the face's edges, where [`face_box`] finds extremes, so it rules out faces far from
/// something before their [`face_box`] is worked out.
pub(crate) fn face_hull_box(b: &Brep, f: FaceId) -> Aabb {
    if let Some(bb) = b.memo(f).loose_box.get() {
        return *bb;
    }
    let mut bb = Aabb::EMPTY;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    for &lp in &b.face(f).loops {
        for &co in &b.lp(lp).coedges {
            let edge = b.edge(b.coedge(co).edge);
            bb.add(b.vertex(edge.start).point);
            bb.add(b.vertex(edge.end).point);
            match &edge.curve {
                None | Some(crate::geom::Curve::Line(_)) => {}
                Some(crate::geom::Curve::BSpline(s)) => {
                    s.control_points().iter().for_each(|&p| bb.add(p))
                }
                Some(crate::geom::Curve::Nurbs(n)) => {
                    n.control_points().iter().for_each(|&p| bb.add(p))
                }
                Some(c) => {
                    for ax in axes {
                        for t in c.extremes(ax, edge.range.0, edge.range.1) {
                            bb.add(c.eval(t));
                        }
                    }
                }
            }
        }
    }
    match &b.face(f).surface {
        Surface::Nurbs(n) => bb.union(&n.hull_box()),
        Surface::Sphere(s) => {
            let r = Vec3::new(s.radius, s.radius, s.radius);
            bb.add(s.frame.origin - r);
            bb.add(s.frame.origin + r);
        }
        Surface::Torus(t) => {
            let r = t.major + t.minor;
            let r = Vec3::new(r, r, r);
            bb.add(t.frame.origin - r);
            bb.add(t.frame.origin + r);
        }
        Surface::Revolution(_) | Surface::Ruled(_) => bb.union(&face_box(b, f)),
        _ => {}
    }
    // Knot insertion and the rational division round; the box gives that rounding room.
    let pad = 1e-9 * (1.0 + bb.diagonal());
    Aabb {
        min: bb.min - Vec3::new(pad, pad, pad),
        max: bb.max + Vec3::new(pad, pad, pad),
    }
}

/// The tight axis-aligned box of every face in the arena.
pub fn bbox(b: &Brep) -> Aabb {
    tight_or_loose_bbox(b, true)
}

fn tight_or_loose_bbox(b: &Brep, tight: bool) -> Aabb {
    if !tight {
        // Every edge of a solid bounds a face, so the faces' own loose boxes cover the arena.
        let mut bb = Aabb::EMPTY;
        for f in b.face_ids() {
            bb.union(&face_box(b, f));
        }
        for e in b.edge_ids() {
            let edge = b.edge(e);
            bb.add(b.vertex(edge.start).point);
            bb.add(b.vertex(edge.end).point);
        }
        return bb;
    }
    let mut bb = Aabb::EMPTY;
    let axes = [Vec3::X, Vec3::Y, Vec3::Z];
    for e in b.edge_ids() {
        let edge = b.edge(e);
        bb.add(b.vertex(edge.start).point);
        bb.add(b.vertex(edge.end).point);
        if let Some(c) = &edge.curve {
            for ax in axes {
                for t in c.extremes(ax, edge.range.0, edge.range.1) {
                    bb.add(c.eval(t));
                }
            }
        }
    }
    for f in b.face_ids() {
        let s = &b.face(f).surface;
        if matches!(
            s,
            Surface::Sphere(_)
                | Surface::Torus(_)
                | Surface::Revolution(_)
                | Surface::Ruled(_)
                | Surface::Nurbs(_)
        ) {
            let polys = uv_polygons(b, f);
            for (i, ax) in axes.into_iter().enumerate() {
                // A B-spline lies inside its patches' boxes: only a patch the face reaches into
                // that pokes out of the box on this axis can widen it, and only there is a
                // stationary point searched for.
                let starts = match s {
                    Surface::Nurbs(n) => {
                        let starts = nurbs_starts(n, &polys, &bb, i);
                        if starts.is_empty() {
                            continue;
                        }
                        Some(starts)
                    }
                    _ => None,
                };
                for uv in stationary(s, &polys, ax, starts) {
                    bb.add(s.eval(uv.x, uv.y));
                }
            }
        }
    }
    bb
}

/// The face's area centroid, `∬ p dA / ∬ dA`, by the boundary integrals over its exact
/// parameter-plane loops that its area takes, about the face's own box.
pub fn face_centroid(b: &Brep, f: FaceId) -> Point3 {
    let s = &b.face(f).surface;
    let Some((inner_v, lo, v_span)) = inner_start(b, f) else {
        return Vec3::ZERO;
    };
    let (c, scale) = face_reference(b, f);
    let rel = EXACT.max(noise_floor(c, scale));
    let (s2, s3) = (scale * scale, scale * scale * scale);
    let tol = [s2, s3, s3, s3].map(|x| rel * x);
    let density = |p: Point3, n: Vec3| {
        let a = n.norm();
        let x = (p - c) * a;
        [a, x.x, x.y, x.z]
    };
    let tail = tail_weights(24);
    let settle = |outer: f64| Settle {
        area: 0,
        tol: tol[0] / outer,
        tail: &tail,
    };
    let along = unsettled_area(s).then(|| settle(v_span.1 - v_span.0));
    let inner = |at: f64, to: f64| {
        // Along a plane's u and an extrusion's generators the area element is constant and the
        // point linear.
        if let (Surface::Plane(_), false) | (Surface::Extrusion(_), true) = (s, inner_v) {
            let (p, su, sv) = if inner_v { s.d1(at, lo) } else { s.d1(lo, at) };
            let d = if inner_v { sv } else { su };
            let h = to - lo;
            let a = su.cross(sv).norm() * h;
            let x = (p - c + d * (0.5 * h)) * a;
            return [a, x.x, x.y, x.z];
        }
        let line = match s {
            Surface::Nurbs(n) => Some(n.iso(inner_v, at)),
            _ => None,
        };
        inner_rule(s, line.as_ref(), inner_v, 24, (lo, at, to), &density, along)
    };
    // As [`face_integrals_anew`] takes a turned surface from a pole.
    let turned = matches!(s, Surface::Revolution(_)).then(|| settle(TAU));
    let across = |pole, u, v| inner_rule(s, None, true, 24, (pole, u, v), &density, turned);
    let corner = |pole, u, v| turn_rule(lo, u, 24, &|x| across(pole, x, v));
    let polar = Polar {
        poles: near_poles(s, v_span),
        across: &across,
        corner: &corner,
    };
    let [area, x, y, z] = face_sum(b, f, inner_v, &inner, Some(&polar), tol, rel, &|| false);
    if area == 0.0 {
        // A face of no area is its outline, any point of which serves.
        let first = b
            .face(f)
            .loops
            .first()
            .and_then(|&lp| b.lp(lp).coedges.first());
        return first.map_or(c, |&co| {
            let uv = b.coedge_uvs(co, &coedge_params(b, co, 1))[0];
            s.eval(uv.x, uv.y)
        });
    }
    c + Vec3::new(x, y, z) / area
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        math::Frame,
        profile::{NamedSegment, Profile, ProfileLoop, Segment},
        sweep::extrude,
    };

    #[test]
    fn a_short_edge_beside_a_squeezed_side_leaves_the_faces_loop_closed() {
        use crate::geom::NurbsSurface;
        use crate::sew::{Piece, Span, sew};

        // On this plane x_u falls to e at (1,1). The next corner is 0.002
        // away in u but less than 5e-8 mm from the side u = 1.
        let e = 1e-5;
        let x = |u: f64, v: f64| (1.0 + e - v) * u - (1.0 - u).powi(3);
        let knots = vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.];
        let mut net = Vec::new();
        for w in knots[1..8].windows(3) {
            let u = (w[0] + w[1] + w[2]) / 3.0;
            let cube = (1.0 - w[0]) * (1.0 - w[1]) * (1.0 - w[2]);
            for v in [0.0, 1.0] {
                net.push(Vec3::new((1.0 + e - v) * u - cube, v, 1.0));
            }
        }
        let ends = vec![0.0, 0.0, 1.0, 1.0];
        let top = NurbsSurface::new((3, 1), (knots, ends), (5, 2), net, None).unwrap();
        let (h, k) = (2e-3, 1e-5);
        let ring = [
            Vec2::new(-1.0, 0.0),
            Vec2::new(0.5, 0.0),
            Vec2::new(x(1.0 - h, 1.0 - k), 1.0 - k),
            Vec2::new(x(1.0, 1.0), 1.0),
            Vec2::new(-1.0, 1.0),
        ];
        // Straight sides and unit height: the shoelace sum gives both measures.
        let next = |i: usize| ring[(i + 1) % ring.len()];
        let area = 0.5 * (0..ring.len()).map(|i| ring[i].cross(next(i))).sum::<f64>();
        let at = |p: Vec2, z: f64| Vec3::new(p.x, p.y, z);
        let round = |pts: &[Vec3]| -> Vec<Span> {
            (0..pts.len())
                .map(|i| Span::line(pts[i], pts[(i + 1) % pts.len()]).unwrap())
                .collect()
        };
        let level = |z: f64| round(&ring.map(|p| at(p, z)));
        let mut pieces = vec![
            Piece::bounded(Surface::Nurbs(Box::new(top)), vec![level(1.0)], "top"),
            Piece::planar(vec![level(0.0)], "low").unwrap(),
        ];
        for (i, &p) in ring.iter().enumerate() {
            let q = next(i);
            let side = round(&[at(p, 0.0), at(q, 0.0), at(q, 1.0), at(p, 1.0)]);
            pieces.push(Piece::planar(vec![side], &format!("side{i}")).unwrap());
        }
        let b = sew(&pieces, crate::tol::LINEAR, "prism").unwrap();
        assert!(crate::check::check(&b).is_empty());
        let top = b
            .face_ids()
            .find(|&f| matches!(b.face(f).surface, Surface::Nurbs(_)))
            .unwrap();
        assert!((face_area(&b, top) - area).abs() < 1e-7);
        assert!((volume(&b) - area).abs() < 1e-7);
    }

    // x² + 1e-9·sin(1e7·x) on [0, 1]: no rule settles the ripple until its pieces are shorter
    // than its wavelength, 23 halvings down, so to a tolerance of 1e-14 its rules differ by about
    // as much at every depth. The integral is 1/3 + 1e-16·(1 − cos 1e7), and it is found to within
    // the ripple's own size after a few halvings, not the millions to depth 20.
    /// A square 100 across whose side up from (100, 0) stops half the tolerance short of the
    /// vertex it ends at, as an edge may: the next side starts at the vertex, so the boundary's
    /// image is open by that much, a tenth of a metre from where the integral along `u` starts.
    /// Walked edge by edge alone, the area would come out 100 times the gap short, 5e-6; closed
    /// straight across the gap it is the square's.
    #[test]
    fn a_face_whose_edge_stops_short_of_its_vertex_within_the_tolerance_has_its_whole_area() {
        use crate::{
            geom::{Curve, Line, Plane},
            topo::{CoedgeSpec, PCurve},
        };
        let gap = 0.5 * crate::tol::LINEAR;
        let corners = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]]
            .map(|[x, y]| Point3::new(x, y, 0.0));
        let mut b = Brep::new();
        let vs = corners.map(|p| b.add_vertex(p));
        let plane = Plane {
            frame: Frame::WORLD,
        };
        let f = b.add_face(
            Surface::Plane(plane),
            false,
            Vec::<crate::topo::FaceName>::new(),
        );
        let mut specs = Vec::new();
        for i in 0..4 {
            let (p, q) = (corners[i], corners[(i + 1) % 4]);
            let (line, len) = Line::through(p, q).unwrap();
            let short = if i == 1 { gap } else { 0.0 };
            let e = b.add_edge(
                Curve::Line(line),
                (0.0, len - short),
                vs[i],
                vs[(i + 1) % 4],
            );
            specs.push(CoedgeSpec {
                edge: e,
                reversed: false,
                pcurve: PCurve::Projected {
                    seed: Vec2::new(p.x, p.y),
                },
            });
        }
        b.add_loop(f, specs);
        let area = face_area(&b, f);
        assert!((area - 1e4).abs() < 1e-9, "{area}");
    }

    #[test]
    fn an_integrand_noisier_than_its_tolerance_is_integrated_to_its_noise_in_few_steps() {
        let calls = std::cell::Cell::new(0usize);
        let f = |x: f64| {
            calls.set(calls.get() + 1);
            [x * x, x * x + 1e-9 * (1e7 * x).sin()]
        };
        let got = integrate_pieces(&f, &[0.0, 1.0], [1e-14, 1e-14], EXACT, &|| false);
        let want = 1.0 / 3.0 + 1e-16 * (1.0 - 1e7f64.cos());
        assert!((got[0] - 1.0 / 3.0).abs() <= 1e-15, "{}", got[0]);
        assert!((got[1] - want).abs() <= 1e-9, "{}", got[1]);
        assert!(calls.get() <= 10_000, "{} calls", calls.get());
    }

    /// The moments' inner integrals in closed form along a plane's `u`, an extrusion's
    /// generators and round the axis of a cylinder, cone, sphere or torus against the Gauss rules the faces of other
    /// surfaces take, on random frames, references and spans, both ways and past a turn.
    #[test]
    fn the_moments_inner_integrals_in_closed_form_are_the_rule_s() {
        use crate::geom::{Circle, Cone, Cylinder, Extrusion, Line, Plane, Sphere, Torus};
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for trial in 0..200 {
            let mut v3 = |k: f64| Vec3::new(next() * k, next() * k, next() * k);
            let frame = Frame::new(v3(20.0), v3(1.0), v3(1.0)).unwrap();
            let c = v3(30.0);
            let dir = v3(3.0);
            let line = Curve::Line(Line {
                origin: v3(10.0),
                dir: v3(2.0),
            });
            let circle = Curve::Circle(Circle {
                frame: Frame::new(v3(10.0), v3(1.0), v3(1.0)).unwrap(),
                radius: 1.0 + 5.0 * next().abs(),
            });
            let surfaces = [
                (Surface::Plane(Plane { frame }), false, 8),
                (
                    Surface::Extrusion(Box::new(Extrusion { curve: line, dir })),
                    true,
                    8,
                ),
                (
                    Surface::Extrusion(Box::new(Extrusion { curve: circle, dir })),
                    true,
                    8,
                ),
                (
                    Surface::Cylinder(Cylinder {
                        frame,
                        radius: 0.5 + 8.0 * next().abs(),
                    }),
                    false,
                    24,
                ),
                (
                    Surface::Cone(Cone {
                        frame,
                        radius: 0.5 + 8.0 * next().abs(),
                        half_angle: 1.2 * next(),
                    }),
                    false,
                    24,
                ),
                (
                    Surface::Sphere(Sphere {
                        frame,
                        radius: 0.5 + 8.0 * next().abs(),
                    }),
                    false,
                    24,
                ),
                (
                    Surface::Torus(Torus {
                        frame,
                        major: 4.0 + 8.0 * next().abs(),
                        minor: 0.5 + 3.0 * next().abs(),
                    }),
                    false,
                    24,
                ),
            ];
            let (lo, at) = (next() * 4.0, next() * 4.0);
            // Short, long, backwards and past a whole turn.
            let to = lo + next() * [1e-3, 1.0, 4.0, 15.0][trial % 4];
            let density = |p: Point3, n: Vec3| moment_density(c, p, n);
            // What rounding is a share of in each term: `x = p − c` is rounded to the size of
            // the coordinates it is taken from, and each term is a product of up to three of
            // them with the normal.
            let sizes = |p: Point3, n: Vec3| {
                let r = p.norm() + c.norm();
                let n = n.norm();
                [
                    r * n,
                    r * r * n,
                    r * r * n,
                    r * r * n,
                    r * r * r * n,
                    r * r * r * n,
                    r * r * r * n,
                    r * r * r * n,
                    r * r * r * n,
                    r * r * r * n,
                    n,
                ]
            };
            for (s, inner_v, order) in &surfaces {
                let closed = match s {
                    Surface::Plane(_) | Surface::Extrusion(_) => {
                        straight_moments(s, *inner_v, (lo, at, to), c)
                    }
                    _ => round_moments(s, (lo, at, to), c).unwrap(),
                };
                let rule = inner_rule(s, None, *inner_v, *order, (lo, at, to), &density, None);
                let size = inner_rule(s, None, *inner_v, *order, (lo, at, to), &sizes, None);
                for k in 0..11 {
                    assert!(
                        (closed[k] - rule[k]).abs() <= 1e-12 * size[k].abs().max(1e-300),
                        "{} trial {trial}, term {k}: {} vs the rule's {}",
                        s.kind(),
                        closed[k],
                        rule[k]
                    );
                }
            }
        }
    }

    #[test]
    fn the_integral_round_an_axis_in_closed_form_is_the_rule_s_and_a_zone_s_by_hand() {
        use crate::geom::{Cone, Sphere, Torus};
        // A frame off the origin and tilted, the volume taken about a point off its axis.
        let frame = Frame::new(
            Vec3::new(3.0, -2.0, 5.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, 1.0, -2.0),
        )
        .unwrap();
        let c = Vec3::new(-7.0, 4.0, 1.5);
        let surfaces = [
            Surface::Cone(Cone {
                frame,
                radius: 4.0,
                half_angle: 0.3,
            }),
            Surface::Sphere(Sphere { frame, radius: 9.0 }),
            Surface::Torus(Torus {
                frame,
                major: 11.0,
                minor: 3.0,
            }),
        ];
        let density = |p: Point3, n: Vec3| [n.norm(), (p - c).dot(n) / 3.0];
        for s in &surfaces {
            for (v, lo, to) in [(0.4, -1.0, 2.5), (-1.1, 0.3, -4.0), (2.0, 0.0, TAU)] {
                let closed = round_axis(s, v, (lo, to), c).unwrap();
                let rule = inner_rule(s, None, false, 24, (lo, v, to), &density, None);
                for k in 0..2 {
                    let scale = rule[k].abs().max(1.0);
                    assert!(
                        (closed[k] - rule[k]).abs() <= 1e-13 * scale,
                        "{} at {v}: {} vs the rule's {}",
                        s.kind(),
                        closed[k],
                        rule[k]
                    );
                }
            }
        }
        // By hand: the zone of a sphere of radius 9 at the latitude v is a circle 2π·9·cos v
        // round, and `n` there is 81·cos v long, pointing out, so about the sphere's centre
        // the volume's share is a third of 9·(2π·81·cos v).
        let v = 0.4f64;
        let zone = round_axis(&surfaces[1], v, (0.0, TAU), frame.origin).unwrap();
        assert!((zone[0] - TAU * 81.0 * v.cos()).abs() <= 1e-12);
        assert!((zone[1] - TAU * 243.0 * v.cos()).abs() <= 1e-12);
    }

    #[test]
    fn the_integrals_from_a_pole_in_closed_form_are_the_rule_s() {
        use crate::geom::{Cone, Sphere, Torus};
        let frame = Frame::new(
            Vec3::new(3.0, -2.0, 5.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(2.0, 1.0, -2.0),
        )
        .unwrap();
        let c = Vec3::new(-7.0, 4.0, 1.5);
        let surfaces = [
            Surface::Cone(Cone {
                frame,
                radius: 4.0,
                half_angle: 0.3,
            }),
            Surface::Sphere(Sphere { frame, radius: 9.0 }),
            Surface::Torus(Torus {
                frame,
                major: 3.0,
                minor: 5.0,
            }),
            Surface::Torus(Torus {
                frame,
                major: 4.0,
                minor: 4.0,
            }),
        ];
        let density = |p: Point3, n: Vec3| [n.norm(), (p - c).dot(n) / 3.0];
        for s in &surfaces {
            let poles = near_poles(s, (-20.0, 20.0));
            assert!(!poles.is_empty(), "{}", s.kind());
            for &pole in &poles {
                // Short of the next pole, on the side of the surface's own meridian.
                let towards = if pole > 0.0 { -1.0 } else { 1.0 };
                for (lo, u, step) in [(-1.0, 2.5, 0.01), (0.3, -4.0, 0.7), (0.0, TAU, 1.4)] {
                    let v = pole + towards * step;
                    let (f, j) = meridian_from(s, pole, v).unwrap();
                    let (su, cu) = u.sin_cos();
                    let across = axial(f, c, [1.0, cu, su, cu * cu, su * cu, su * su], j);
                    let corner = axial(f, c, round_terms(lo, u), j);
                    let rule = |u| inner_rule(s, None, true, 24, (pole, u, v), &density, None);
                    let swept = turn_rule(lo, u, 24, &rule);
                    for (closed, rule) in [(across, rule(u)), (corner, swept)] {
                        for k in 0..2 {
                            let scale = rule[k].abs().max(1.0);
                            assert!(
                                (closed[k] - rule[k]).abs() <= 1e-12 * scale,
                                "{} from {pole} to {v}: {} vs the rule's {}",
                                s.kind(),
                                closed[k],
                                rule[k]
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_hold_near_a_fold_keeps_the_projected_ends() {
        // u=t², v=t³. Integrating 1+u against dv gives 1+3/5;
        // integrating 1+v against −du gives −1−2/5.
        let uv = |t: f64| (Vec2::new(t * t, t * t * t), Vec2::new(2. * t, 3. * t * t));
        for (inner_v, expected) in [(false, 1.6), (true, -1.4)] {
            let g = |p: Vec2| [1. + if inner_v { p.y } else { p.x }];
            let [got] = held_integral(
                &uv,
                &g,
                inner_v,
                &[0., 0.3, 0.3, 1.],
                [1e-12],
                EXACT,
                &|| false,
            );
            assert!((got - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn a_spline_trim_near_a_fold_reaches_its_vertex_in_the_integral() {
        use crate::{geom::BSpline, topo::CoedgeSpec};

        // S(u,v)=(u+v,u²,0), u>=0. The edge starts at (a,a²,0)
        // but its vertex is (a,b²,0), whose unique foot is (b,a-b).
        // The edge ends at (1,1,0), so ∫dv from vertex to vertex is b-a.
        let (a, b) = (4e-5, 7e-5);
        // Insert a knot between the two ends of the step.
        let k = 5e-5;
        let net = [(0., 0.), (k / 2., 0.), ((1. + k) / 2., k), (1., 1.)]
            .into_iter()
            .flat_map(|(u, y)| [-1., 1.].map(move |v| Vec3::new(u + v, y, 0.)))
            .collect();
        let knots = (vec![0., 0., 0., k, 1., 1., 1.], vec![-1., -1., 1., 1.]);
        let patch = NurbsSurface::new((2, 1), knots, (4, 2), net, None).unwrap();
        let mut body = Brep::new();
        let face = body.add_face(Surface::Nurbs(Box::new(patch)), false, []);
        let start = body.add_vertex(Vec3::new(a, b * b, 0.));
        let end = body.add_vertex(Vec3::new(1., 1., 0.));
        let curve = BSpline::new(
            2,
            vec![0., 0., 0., 1., 1., 1.],
            vec![Vec3::ZERO, Vec3::X * 0.5, Vec3::X + Vec3::Y],
        )
        .unwrap();
        let edge = body.add_edge(Curve::BSpline(curve), (a, 1.), start, end);
        for reversed in [false, true] {
            let uv = BSpline::new(1, vec![0., 0., 1., 1.], vec![Vec3::ZERO, Vec3::X]).unwrap();
            let lp = body.add_loop(
                face,
                vec![CoedgeSpec {
                    edge,
                    reversed,
                    pcurve: PCurve::Spline { uv },
                }],
            );
            let co = body.lp(lp).coedges[0];
            let table = pcurve_table(&body, co);
            let [got] = coedge_integral(
                &body,
                co,
                &table,
                &|_, _| [1.],
                false,
                None,
                [1e-12],
                EXACT,
                None,
                &|| false,
            );
            let want = if reversed { a - b } else { b - a };
            assert!((got - want).abs() < 1e-10, "{got} vs {want}");
        }
    }

    #[test]
    fn a_step_between_two_images_of_a_vertex_can_leave_it() {
        // S(u,v)=(u+v,u²,0). Both ends map to (0,1,0), but
        // the straight step between them passes through the origin.
        let net = [(-1., 1.), (0., -1.), (1., 1.)]
            .into_iter()
            .flat_map(|(u, y)| [-1., 1.].map(move |v| Vec3::new(u + v, y, 0.)))
            .collect();
        let knots = (vec![-1., -1., -1., 1., 1., 1.], vec![-1., -1., 1., 1.]);
        let patch = NurbsSurface::new((2, 1), knots, (3, 2), net, None).unwrap();
        let a = Vec2::new(-1., 1.);
        assert!(!short_step(&patch, a, -a, Vec3::Y));
    }

    #[test]
    fn a_foot_held_for_a_short_stretch_is_found_despite_a_rounded_table_end() {
        use crate::geom::{Line, NurbsSurface};
        use crate::topo::CoedgeSpec;

        // S(u,v) = (u,v,0). The foot of (80+t,1-d+t,0) stays on v=1
        // until t=d. Its contribution to ∮ u dv is ∫[d,1] (80+t) dt.
        let d = 3e-8;
        let knots = (vec![0.0, 0.0, 100.0, 100.0], vec![1.0, 1.0, 2.0, 2.0]);
        let net = [0.0, 100.0]
            .into_iter()
            .flat_map(|x| [1.0, 2.0].map(|y| Vec3::new(x, y, 0.0)))
            .collect();
        let patch = NurbsSurface::new((1, 1), knots, (2, 2), net, None).unwrap();
        let mut b = Brep::new();
        let face = b.add_face(Surface::Nurbs(Box::new(patch)), false, []);
        let origin = Vec3::new(80.0, 1.0 - d, 0.0);
        let dir = Vec3::new(1.0, 1.0, 0.0);
        let start = b.add_vertex(origin);
        let end = b.add_vertex(origin + dir);
        let edge = b.add_edge(Curve::Line(Line { origin, dir }), (0.0, 1.0), start, end);
        for reversed in [false, true] {
            let seed = if reversed {
                Vec2::new(81.0, 2.0 - d)
            } else {
                Vec2::new(80.0, 1.0)
            };
            let lp = b.add_loop(
                face,
                vec![CoedgeSpec {
                    edge,
                    reversed,
                    pcurve: PCurve::Projected { seed },
                }],
            );
            let co = b.lp(lp).coedges[0];
            let mut table = pcurve_table(&b, co);
            table[if reversed { TABLE } else { 0 }].y = 1.0 + f64::EPSILON;
            let held = side_holds(&b, co, &table);
            let got = coedge_integral(
                &b,
                co,
                &table,
                &|_, u| [u],
                false,
                None,
                [1e-12],
                EXACT,
                held.as_deref(),
                &|| false,
            );
            let want = 80.0 * (1.0 - d) + 0.5 * (1.0 - d * d);
            let signed = if reversed { -want } else { want };
            assert!((got[0] - signed).abs() < 1e-10, "{got:?}");
        }
    }

    #[test]
    fn a_face_whose_edges_run_through_a_cusp_of_its_parameter_lines_has_its_closed_form_area() {
        // S(u, v) = (v², v³, u) over [0, 1] × [−1, 1]: each line u = const is a cuspidal cubic,
        // and the two edges along such lines pass the cusp at v = 0, where an edge point near it
        // has a foot on either branch within the tolerance. The area is
        // ∫∫ |v| √(4 + 9v²) dv du = 2 (13√13 − 8) / 27.
        use crate::geom::{Curve, Line, NurbsCurve, NurbsSurface};
        use crate::topo::{CoedgeSpec, PCurve};
        let row = |u: f64| {
            [
                (1.0, -1.0),
                (-1.0 / 3.0, 1.0),
                (-1.0 / 3.0, -1.0),
                (1.0, 1.0),
            ]
            .map(|(x, y)| Point3::new(x, y, u))
        };
        let cubic = vec![-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
        let net: Vec<Point3> = row(0.0).into_iter().chain(row(1.0)).collect();
        let surface = NurbsSurface::new(
            (1, 3),
            (vec![0.0, 0.0, 1.0, 1.0], cubic.clone()),
            (2, 4),
            net,
            None,
        )
        .unwrap();
        let mut b = Brep::new();
        let corner = |u: f64, v: f64| Point3::new(v * v, v * v * v, u);
        let [a, c, d, e] = [(0.0, -1.0), (1.0, -1.0), (1.0, 1.0), (0.0, 1.0)]
            .map(|(u, v)| b.add_vertex(corner(u, v)));
        let line = |from: Point3, dir: Vec3| Curve::Line(Line { origin: from, dir });
        let cusp = |u: f64| {
            let c = NurbsCurve::new(3, cubic.clone(), row(u).to_vec(), None).unwrap();
            Curve::Nurbs(Box::new(c))
        };
        let e0 = b.add_edge(line(corner(0.0, -1.0), Vec3::Z), (0.0, 1.0), a, c);
        let e1 = b.add_edge(cusp(1.0), (-1.0, 1.0), c, d);
        let e2 = b.add_edge(line(corner(1.0, 1.0), -Vec3::Z), (0.0, 1.0), d, e);
        let e3 = b.add_edge(cusp(0.0), (-1.0, 1.0), a, e);
        let f = b.add_face(Surface::Nurbs(Box::new(surface)), false, []);
        let spec = |edge, reversed, pcurve| CoedgeSpec {
            edge,
            reversed,
            pcurve,
        };
        b.add_loop(
            f,
            vec![
                spec(
                    e0,
                    false,
                    PCurve::Affine {
                        origin: Vec2::new(0.0, -1.0),
                        dir: Vec2::new(1.0, 0.0),
                    },
                ),
                spec(
                    e1,
                    false,
                    PCurve::Projected {
                        seed: Vec2::new(1.0, -1.0),
                    },
                ),
                spec(
                    e2,
                    false,
                    PCurve::Affine {
                        origin: Vec2::new(1.0, 1.0),
                        dir: Vec2::new(-1.0, 0.0),
                    },
                ),
                spec(
                    e3,
                    true,
                    PCurve::Projected {
                        seed: Vec2::new(0.0, 1.0),
                    },
                ),
            ],
        );
        let (area, _) = face_integrals(&b, f, Point3::ZERO, 2.0, EXACT);
        let want = 2.0 * (13.0 * 13f64.sqrt() - 8.0) / 27.0;
        assert!((area - want).abs() < 1e-12, "{area} against {want}");
    }

    /// The strip a conic sweeps along z from 0 to 1, as one spline face: the conic of the control
    /// points (−a, ½), (0, −½), (a, ½) with the weight `w` on the middle one, over v from −1 to
    /// 1, and two spans along `u`, so that the inner integral runs along `v`, down the conic.
    fn conic_strip(a: f64, w: f64) -> (Brep, FaceId) {
        use crate::geom::{Curve, Line, NurbsCurve, NurbsSurface};
        use crate::topo::{CoedgeSpec, PCurve};
        let row = |u: f64| [(-a, 0.5), (0.0, -0.5), (a, 0.5)].map(|(x, y)| Point3::new(x, y, u));
        let quadratic = vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0];
        let net: Vec<Point3> = [0.0, 0.5, 1.0].into_iter().flat_map(row).collect();
        let surface = NurbsSurface::new(
            (1, 2),
            (vec![0.0, 0.0, 0.5, 1.0, 1.0], quadratic.clone()),
            (3, 3),
            net,
            Some([1.0, w, 1.0].repeat(3)),
        )
        .unwrap();
        let mut b = Brep::new();
        let [p, q, r, s] = [(0.0, 0), (1.0, 0), (1.0, 2), (0.0, 2)].map(|(u, k)| row(u)[k]);
        let [vp, vq, vr, vs] = [p, q, r, s].map(|x| b.add_vertex(x));
        let line = |from: Point3, dir: Vec3| Curve::Line(Line { origin: from, dir });
        let conic = |u: f64| {
            let weights = Some(vec![1.0, w, 1.0]);
            let c = NurbsCurve::new(2, quadratic.clone(), row(u).to_vec(), weights).unwrap();
            Curve::Nurbs(Box::new(c))
        };
        let e0 = b.add_edge(line(p, Vec3::Z), (0.0, 1.0), vp, vq);
        let e1 = b.add_edge(conic(1.0), (-1.0, 1.0), vq, vr);
        let e2 = b.add_edge(line(r, -Vec3::Z), (0.0, 1.0), vr, vs);
        let e3 = b.add_edge(conic(0.0), (-1.0, 1.0), vp, vs);
        let f = b.add_face(Surface::Nurbs(Box::new(surface)), false, []);
        let spec = |edge, reversed, origin: (f64, f64), dir: (f64, f64)| CoedgeSpec {
            edge,
            reversed,
            pcurve: PCurve::Affine {
                origin: Vec2::new(origin.0, origin.1),
                dir: Vec2::new(dir.0, dir.1),
            },
        };
        b.add_loop(
            f,
            vec![
                spec(e0, false, (0.0, -1.0), (1.0, 0.0)),
                spec(e1, false, (1.0, 0.0), (0.0, 1.0)),
                spec(e2, false, (1.0, 1.0), (-1.0, 0.0)),
                spec(e3, true, (0.0, 0.0), (0.0, 1.0)),
            ],
        );
        (b, f)
    }

    /// The strip's area by both passes that give one, about a point and to a size of its own.
    fn strip_areas(b: &Brep, f: FaceId) -> [f64; 2] {
        let c = Point3::new(0.0, 0.0, 0.5);
        let (area, _) = face_integrals(b, f, c, 2.0, EXACT);
        [area, face_moments_anew(b, f, c, 2.0)[AREA]]
    }

    #[test]
    fn a_spline_face_whose_normal_nearly_vanishes_has_its_closed_form_area() {
        // Without a weight the conic is the parabola (a·v, v²/2), whose speed is √(a² + v²): it
        // comes within a of nothing at its tip, where a rule of 24 points over the span is off in
        // the fourth digit. The strip is 1 long, so its area is the parabola's length,
        // ∫ √(a² + v²) dv over (−1, 1) = √(1 + a²) + a²·asinh(1/a).
        let a = 1.0 / 16.0;
        let (b, f) = conic_strip(a, 1.0);
        let want = (1.0 + a * a).sqrt() + a * a * (1.0 / a).asinh();
        for area in strip_areas(&b, f) {
            assert!((area - want).abs() < 1e-12 * want, "{area} against {want}");
        }
    }

    #[test]
    fn a_rational_spline_face_has_the_area_a_fine_rule_gives() {
        // With a weight of ¼ the conic is an arc of an ellipse, whose length has no closed form.
        // The strip is 1 long, so its area is that length: the speed of the conic, from its
        // homogeneous form, by the rule of 24 points on equal pieces, twice as many each time
        // until the sum no longer moves.
        let (a, w) = (1.0 / 16.0, 0.25);
        let (b, f) = conic_strip(a, w);
        let speed = |v: f64| {
            let t = 0.5 * (v + 1.0);
            // The Bernstein polynomials in t and their rates in v.
            let n = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
            let dn = [t - 1.0, 1.0 - 2.0 * t, t];
            let ctrl = [(-a, 0.5, 1.0), (0.0, -0.5, w), (a, 0.5, 1.0)];
            let sum = |n: [f64; 3], of: &dyn Fn((f64, f64, f64)) -> f64| {
                (0..3).map(|i| n[i] * ctrl[i].2 * of(ctrl[i])).sum::<f64>()
            };
            let (x, y, h) = (sum(n, &|p| p.0), sum(n, &|p| p.1), sum(n, &|_| 1.0));
            let (dx, dy, dh) = (sum(dn, &|p| p.0), sum(dn, &|p| p.1), sum(dn, &|_| 1.0));
            ((dx * h - x * dh) / (h * h)).hypot((dy * h - y * dh) / (h * h))
        };
        let length = |pieces: usize| -> f64 {
            let h = 1.0 / pieces as f64;
            (0..pieces)
                .flat_map(|k| gauss(24).iter().map(move |&(x, wt)| (k, x, wt)))
                .map(|(k, x, wt)| wt * h * speed(-1.0 + h * (2 * k + 1) as f64 + h * x))
                .sum()
        };
        let mut want = length(1);
        let mut pieces = 1;
        loop {
            pieces *= 2;
            let next = length(pieces);
            let moved = (next - want).abs();
            want = next;
            if moved <= 1e-14 * want {
                break;
            }
            assert!(pieces < 1 << 12, "the test's own rule does not settle");
        }
        for area in strip_areas(&b, f) {
            assert!((area - want).abs() < 1e-10 * want, "{area} against {want}");
        }
    }

    /// `k` prisms 5 tall side by side, each on the regular 48-gon of circumradius 3 drawn as a
    /// closed spline of degree one, so each of its edges has 48 spans.
    fn spline_prisms(k: usize) -> Brep {
        let mut arena = Brep::new();
        for i in 0..k {
            let corners: Vec<Vec3> = (0..48)
                .map(|j| {
                    let t = TAU * j as f64 / 48.0;
                    Vec3::new(3.0 * t.cos(), 3.0 * t.sin(), 0.0)
                })
                .collect();
            let curve = crate::geom::BSpline::periodic_uniform(1, &corners).unwrap();
            let side = Segment::Spline {
                curve,
                reversed: false,
            };
            let at = Frame::new(Vec3::new(7.0 * i as f64, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let outline = Profile::outline(vec![NamedSegment::new(side, "side")]);
            arena.append(&extrude(&outline, &at, 5.0, "prism").unwrap());
        }
        arena
    }

    // Each face's integrals are its own and summed in the caller's order, so the faces measured
    // on many threads, heaviest first, give the same values to the bit as one after another. Two
    // arenas built alike keep the second from reading the first's memos.
    #[test]
    fn faces_measured_on_many_threads_match_those_measured_on_one_to_the_bit() {
        let (one, many) = (spline_prisms(12), spline_prisms(12));
        let faces: Vec<FaceId> = one.face_ids().collect();
        assert_eq!(faces, many.face_ids().collect::<Vec<_>>());
        let (c, scale) = moment_reference(&one);
        let order: Vec<(usize, usize)> = faces
            .iter()
            .enumerate()
            .map(|(k, &f)| (pieces(&one, f), k))
            .collect();
        // Enough pieces that the arena's own measures are spread too.
        let total: usize = order.iter().map(|w| w.0).sum();
        assert!(total >= 2 * PIECES_PER_THREAD, "{total} pieces");
        let bits = |b: &Brep, most: usize| -> Vec<[u64; 2]> {
            each_face_on(most, &faces, order.clone(), |f| {
                let (a, v) = face_exact(b, f, c, scale);
                [a.to_bits(), v.to_bits()]
            })
        };
        assert_eq!(bits(&one, 1), bits(&many, 8));
    }

    // A volume's sign worked out under a context canceled at any of its polls is canceled, and
    // leaves no face's memo holding a share it cut short: worked out again whole afterwards, it is
    // to the bit what it is in an arena that was never canceled. A cancel at the first poll leaves
    // every memo empty.
    #[test]
    fn a_volume_sign_canceled_at_any_poll_keeps_nothing_it_cut_short() {
        // Built, the prism is checked, which measures it: each face is given an empty memo.
        let fresh = || {
            let mut b = spline_prisms(1);
            for f in b.face_ids().collect::<Vec<_>>() {
                b.share_memo(f, std::sync::Arc::default());
            }
            b
        };
        let plain = fresh();
        let faces: Vec<FaceId> = plain.face_ids().collect();
        let counting = Ctx::canceling_at(u64::MAX);
        let whole = enclosed_volume_sign_in(&counting, &plain, &faces).unwrap();
        assert!(whole > 0.0, "{whole}");
        let polls = counting.polls();
        assert!(polls >= 8, "{polls} polls");
        for n in 1..=polls {
            let b = fresh();
            let ctx = Ctx::canceling_at(n);
            assert!(
                matches!(
                    enclosed_volume_sign_in(&ctx, &b, &faces),
                    Err(Error::Canceled)
                ),
                "poll {n}"
            );
            if n == 1 {
                for &f in &faces {
                    assert!(b.memo(f).volume.get().is_none(), "face {f:?}");
                    assert!(b.memo(f).integrals.lock().unwrap().is_none(), "face {f:?}");
                }
            }
            let again = enclosed_volume_sign(&b, &faces);
            assert_eq!(again.to_bits(), whole.to_bits(), "poll {n}");
        }
    }

    #[test]
    fn a_face_moved_keeps_its_box_moved() {
        // An assembly measures a part against another moved before each boolean: a slid part's
        // faces keep their boxes, slid, rather than finding each spline edge's extremes again.
        let rod = extrude(
            &Profile::circle(Vec2::ZERO, 20.0),
            &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            20.0,
            "r",
        )
        .unwrap();
        let boxes: Vec<Aabb> = rod.face_ids().map(|f| face_box(&rod, f)).collect();
        let shift = Vec3::new(3.5, -120.0, 7.25);
        let mut slid = rod.clone();
        slid.transform(&crate::math::Transform::translation(shift));
        for (f, before) in slid.face_ids().zip(boxes) {
            let kept = slid.memo(f).loose_box.get().copied();
            assert_eq!(
                kept.map(|b| (b.min, b.max)),
                Some((before.min + shift, before.max + shift))
            );
        }
        // Turned, a box is found again: the turned box's own would be looser.
        let mut turned = rod.clone();
        turned.transform(&crate::math::Transform::rotation(Vec3::ZERO, Vec3::X, 0.3));
        assert!(
            turned
                .face_ids()
                .all(|f| turned.memo(f).loose_box.get().is_none())
        );
    }

    #[test]
    fn a_rods_end_just_inside_its_rim_is_flat() {
        // A rod of radius 10: its end's outline, drawn as chords, cuts up to 0.012 inside the
        // rim, and a point of the end between a chord and the rim is still a point of the end.
        let rod = extrude(
            &Profile::circle(Vec2::ZERO, 20.0),
            &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            20.0,
            "r",
        )
        .unwrap();
        for k in 0..256 {
            let a = std::f64::consts::TAU * k as f64 / 256.0;
            let p = Point3::new(9.999 * a.cos(), 9.999 * a.sin(), 20.0);
            let n = normal_at(&rod, p, 1e-6).unwrap_or_else(|| panic!("no normal at {p:?}"));
            assert!((n - Vec3::Z).norm() < 1e-12, "{n:?} at {p:?}");
            let bend = curvature(&rod, p).unwrap_or_else(|| panic!("no curvature at {p:?}"));
            assert!(
                bend[0].abs() < 1e-9 && bend[1].abs() < 1e-9,
                "{bend:?} at {p:?}"
            );
        }
    }

    #[test]
    fn a_drilled_rods_side_bends_away_its_hole_toward_and_its_rim_is_a_crease() {
        // A rod of radius 10, 20 long, drilled through along its axis at radius 4.
        let circle = |radius: f64, ccw: bool, name: &str| ProfileLoop {
            segments: vec![NamedSegment::new(
                Segment::Circle {
                    center: Vec2::ZERO,
                    radius,
                    ccw,
                },
                name,
            )],
        };
        let p = Profile {
            loops: vec![circle(10.0, true, "out"), circle(4.0, false, "in")],
        };
        let rod = extrude(
            &p,
            &Frame::new(Vec3::ZERO, Vec3::Z, Vec3::X).unwrap(),
            20.0,
            "r",
        )
        .unwrap();
        let near =
            |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9;
        let side = curvature(&rod, Point3::new(11.0, 1.0, 7.0)).unwrap();
        assert!(near(side, [0.1, 0.0]), "{side:?}");
        let hole = curvature(&rod, Point3::new(0.5, 3.0, 13.0)).unwrap();
        assert!(near(hole, [0.0, -0.25]), "{hole:?}");
        let end = curvature(&rod, Point3::new(6.0, 2.0, 20.5)).unwrap();
        assert!(near(end, [0.0, 0.0]), "{end:?}");
        assert!(curvature(&rod, Point3::new(10.5, 0.0, 20.5)).is_none());
    }

    /// A spheroid, its half ellipse turned about the axis, less a block above a plane not square to
    /// the axis. The ellipse crosses the axis, so the zone left covers each of its points twice.
    /// Points of the flat face the cut leaves lie inside the spheroid, and their nearest points on
    /// the zone's surface lie past the zone, in the cap the block took. Their parameters must come
    /// from the zone's own half of the meridian, where the zone's outward normal points away from
    /// them; the pair nearest the zone's outline is, for some of them, the other half's.
    #[test]
    fn a_point_off_a_face_of_revolution_takes_the_pair_of_its_own_half() {
        use std::f64::consts::{FRAC_PI_2, PI, TAU};
        let (a, c) = (3.0, 2.0);
        let f = Frame::new(Point3::ZERO, Vec3::new(0.0, 0.2, 1.0), Vec3::X).unwrap();
        let arc = Segment::Ellipse {
            center: Vec2::ZERO,
            rotation: 0.0,
            major: a,
            minor: c,
            start: -FRAC_PI_2,
            sweep: PI,
        };
        let axis = Segment::Line {
            a: Vec2::new(0.0, c),
            b: Vec2::new(0.0, -c),
        };
        let outline = Profile {
            loops: vec![ProfileLoop {
                segments: vec![
                    NamedSegment::new(arc, "skin"),
                    NamedSegment::new(axis, "axis"),
                ],
            }],
        };
        let xz = Frame::new(f.origin, -f.y, f.x).unwrap();
        let body = crate::sweep::revolve(&outline, &xz, f.origin, f.z, TAU, "s").unwrap();
        let up = f.dir_to_world(Vec3::new(0.3, -0.2, 1.0).unit().unwrap());
        let cut = Frame::new(f.to_world(Vec3::new(0.0, 0.0, 0.8)), up, f.x).unwrap();
        let corner = Frame {
            origin: cut.to_world(Vec3::new(-10.0, -10.0, 0.0)),
            ..cut
        };
        let lid = crate::primitive::block(&corner, Vec3::new(20.0, 20.0, 20.0), "lid").unwrap();
        let out = crate::boolean::difference(&body, &lid).unwrap();
        let zone = (out.face_ids())
            .find(|&g| matches!(out.face(g).surface, Surface::Revolution(_)))
            .unwrap();
        let flat = (out.face_ids())
            .find(|&g| matches!(out.face(g).surface, Surface::Plane(_)))
            .unwrap();
        let face = out.face(zone);
        let s = &face.surface;
        let polys = uv_polygons(&out, zone);
        // How far `p` lies along the zone's outward normal at `uv`.
        let height = |p: Point3, uv: Vec2| {
            let n = s.normal(uv.x, uv.y) * if face.reversed { -1.0 } else { 1.0 };
            (p - s.eval(uv.x, uv.y)).dot(n)
        };
        let mut wrong = 0;
        for (p, _) in face_samples(&out, flat, 9) {
            let all = s.project_all(p);
            if all.len() < 2 || all.iter().any(|uv| in_face(s, &polys, *uv).is_some()) {
                continue;
            }
            let uv = face_params(&out, zone, p);
            assert!(height(p, uv) < 0.0, "{p:?} read outside the zone at {uv:?}");
            if height(p, nearest_outline(s, &polys, all)) > 0.0 {
                wrong += 1;
            }
        }
        assert!(
            wrong > 0,
            "the nearest pair was the zone's own for every point"
        );
    }

    /// A face of a boat's hull as read from a STEP file (brep-bench's `benchy`, CC0): a bicubic
    /// patch of 11 × 4 poles over [0, 1]², whose parameter lines run within a sixth of a degree
    /// of each other across its first knot spans in `u` and come together at the corner (0, 1),
    /// bounded by six edges. Its keel and deck run up to 3.5e-5 off the patch's sides `v = 0`
    /// and `v = 1`, so their nearest points lie on the sides for stretches and just inside them
    /// between; its bow runs along the side `u = 0`, and two short edges cut a notch off the
    /// corner.
    fn hull_face() -> (Brep, FaceId) {
        use crate::geom::{Circle, Line, NurbsCurve, NurbsSurface};
        use crate::topo::{CoedgeSpec, PCurve};
        let knots = |s: &str| -> Vec<f64> { s.split(' ').map(|x| x.parse().unwrap()).collect() };
        let p = |q: &[(f64, f64, f64)]| -> Vec<Point3> {
            q.iter().map(|&(x, y, z)| Point3::new(x, y, z)).collect()
        };
        let net = p(&[
            (-2.835095494304, -14.31810013521, 10.917261992121),
            (-2.199024714055, -14.42862043123, 11.042524707423),
            (-1.564263859337, -14.54088215734, 11.173663659373),
            (-0.930807666435, -14.65486787054, 11.310665232757),
            (-2.743543690611, -14.33374547595, 10.935291866655),
            (-2.115055629052, -14.44317898948, 11.059509354642),
            (-1.487876555134, -14.55435268625, 11.189598871966),
            (-0.86200120891, -14.66724913576, 11.325546813158),
            (-2.37749176224, -14.39678630069, 11.007885937125),
            (-1.779399340507, -14.50163511997, 11.128394386675),
            (-1.182493125776, -14.60806089648, 11.254224079975),
            (-0.586768351472, -14.71604783468, 11.38536268773),
            (-1.920421269206, -14.47496098272, 11.10107498729),
            (-1.359959524282, -14.5728295125, 11.215771005483),
            (-0.800719979843, -14.67232284969, 11.335949731753),
            (-0.242697724682, -14.77342471944, 11.461598462685),
            (-1.463960414819, -14.5537085323, 11.196678318685),
            (-0.941155840319, -14.64352378417, 11.306317214749),
            (-0.419370208542, -14.73469363023, 11.420527018413),
            (0.101400574962, -14.82720450222, 11.539297138907),
            (-1.098921979292, -14.61576067775, 11.274155122144),
            (-0.606160770973, -14.69892266517, 11.379452845888),
            (-0.114291871722, -14.78327089853, 11.488753407293),
            (0.376688304054, -14.86879349584, 11.6020475318),
            (-0.09450117923035, -14.77125532391, 11.491523612362),
            (0.315693917133, -14.83889993467, 11.583232011997),
            (0.725117698374, -14.90756994063, 11.678400478701),
            (1.133773263891, -14.97725507097, 11.777020995516),
            (1.734297686663, -14.97008707208, 11.913000044694),
            (1.993517381354, -15.02568539859, 11.976459978816),
            (2.252251420195, -15.08192936159, 12.04209853198),
            (2.510501754711, -15.13881249405, 12.109910656334),
            (3.566957186609, -15.02429628179, 12.382319012663),
            (3.674301896404, -15.09454549008, 12.409118521417),
            (3.781136846232, -15.16547237915, 12.438204778644),
            (3.887464084475, -15.23707016102, 12.469572485958),
            (4.667818706535, -15.00035092776, 12.6836501377),
            (4.683263938916, -15.09033771544, 12.687112681851),
            (4.698540309527, -15.1805489899, 12.691332728395),
            (4.71364849691, -15.27098250258, 12.696308522204),
            (4.851423891399, -14.9946427433, 12.734079001094),
            (4.851423891399, -15.08841309693, 12.734079001094),
            (4.851423891399, -15.18218345057, 12.734079001094),
            (4.851423891399, -15.2759538042, 12.734079001094),
        ]);
        let surface = NurbsSurface::new(
            (3, 3),
            (
                knots(
                    "0.0 0.0 0.0 0.0 0.03571428571429 0.142857142857 0.178571428571 \
                     0.214285714286 0.285714285714 0.571428571429 0.928571428571 1.0 1.0 1.0 1.0",
                ),
                vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            ),
            (11, 4),
            net,
            None,
        )
        .unwrap();
        let spline = |k: Vec<f64>, poles: &[(f64, f64, f64)]| {
            Curve::Nurbs(Box::new(NurbsCurve::new(3, k, p(poles), None).unwrap()))
        };
        let mut b = Brep::new();
        let [v0, v1, v2, v3, v4, v5] = [
            (-2.835095494296, -14.31810013521, 10.917261992122),
            (4.851423891399, -14.9946427433, 12.734079001094),
            (4.851423891399, -15.2759538042, 12.734079001094),
            (-0.929191814597, -14.65515859759, 11.311014716609),
            (-0.930807666449, -14.65486787055, 11.310665232753),
            (-0.931575496911, -14.65472970388, 11.310499169489),
        ]
        .map(|(x, y, z)| b.add_vertex(Point3::new(x, y, z)));
        let keel = spline(
            knots(
                "0.02454015336405 0.02454015336405 0.02454015336405 0.02454015336405 \
                 0.02553189385887 0.02577982898258 0.02577982898258 0.02602776410628 \
                 0.02602776410628 0.0265236343537 0.02751537484852 0.02751537484852 \
                 0.02850711534335 0.02850711534335 0.02949885583817 0.030490596333 \
                 0.03148233682782 0.03148233682782 0.03197820707524 0.03197820707524 \
                 0.03222614219894 0.03222614219894 0.03247407732265 0.03247407732265 \
                 0.03247407732265 0.03247407732265",
            ),
            &[
                (-2.835095494304, -14.31810013521, 10.917261992121),
                (-2.514684702096, -14.37307168972, 10.980361142546),
                (-2.114597122578, -14.44179675198, 11.061096212594),
                (-1.715031315964, -14.51042998607, 11.144158251921),
                (-1.55524651686, -14.53787376775, 11.17756923858),
                (-1.475375705911, -14.55159938339, 11.194367642345),
                (-1.235820228274, -14.59270740463, 11.245043187824),
                (-0.756574697892, -14.67093880861, 11.347588862926),
                (-0.276952305376, -14.73742635983, 11.453741919309),
                (0.362844352185, -14.81592400939, 11.598510273758),
                (0.682893553341, -14.85009540975, 11.672506940147),
                (1.323267228131, -14.90849527331, 11.823746339663),
                (1.963915603179, -14.95695221052, 11.978234307924),
                (2.925649931157, -15.00024711885, 12.219788810156),
                (3.567283844412, -15.00969206309, 12.387427083991),
                (4.048680971477, -15.00951965396, 12.515652593041),
                (4.209175334824, -15.00825242625, 12.558810574007),
                (4.449959270291, -15.00453661991, 12.624174498438),
                (4.53022777287, -15.00299225487, 12.646067878433),
                (4.690778342173, -14.99931121164, 12.690060427013),
                (4.771085266828, -14.99714175595, 12.712065370998),
                (4.851423891399, -14.9946427433, 12.734079001094),
            ],
        );
        let stern = Curve::Line(Line {
            origin: Point3::new(4.851423891399, -14.9946427433, 12.734079001094),
            dir: Vec3::new(0.0, -1.0, 0.0),
        });
        let deck = spline(
            knots(
                "0.0 0.0 0.0 0.0 0.0001870986637221 0.0001870986637221 0.0003741973274443 \
                 0.0003741973274443 0.0007483946548886 0.001496789309777 0.002993578619554 \
                 0.002993578619554 0.004490367929331 0.004490367929331 0.00598548340249 \
                 0.00598548340249 0.00598548340249 0.00598548340249",
            ),
            &[
                (4.851423891399, -15.2759538042, 12.734079001094),
                (4.791145028175, -15.2737813928, 12.717561957085),
                (4.73087962221, -15.27147566973, 12.701048600508),
                (4.610375702456, -15.26659782161, 12.668029256092),
                (4.550136839302, -15.26403045556, 12.65152260402),
                (4.369407245835, -15.25592876409, 12.602230507931),
                (4.007949511411, -15.2381261452, 12.50434080964),
                (3.164562830953, -15.18537793357, 12.2807807314),
                (2.441701420356, -15.12089442934, 12.097429071956),
                (1.477957587366, -15.01763233373, 11.860239761825),
                (0.996121049368, -14.9573594334, 11.745286075465),
                (0.03310049169091, -14.81938797994, 11.522706383671),
                (-0.448084416543, -14.74171038107, 11.415074812725),
                (-0.929191814597, -14.65515859759, 11.311014716609),
            ],
        );
        let step = spline(
            knots(
                "0.00598548340249 0.00598548340249 0.00598548340249 0.00598548340249 \
                 0.005987157239109 0.005987157239109 0.005987157239109 0.005987157239109",
            ),
            &[
                (-0.929191814597, -14.65515859759, 11.311014716609),
                (-0.929730431978, -14.6550616997, 11.310898217514),
                (-0.930269049261, -14.65496479068, 11.310781722895),
                (-0.930807666448, -14.65486787054, 11.310665232753),
            ],
        );
        let notch = spline(
            knots(
                "-6.033967004295e-5 -6.033967004295e-5 -6.033967004295e-5 -6.033967004295e-5 \
                 -5.93537385556e-5 -5.93537385556e-5 -5.598867770018e-5 -5.598867770018e-5 \
                 -4.609417958163e-5 -4.609417958163e-5 0.0 0.0 0.0 0.0",
            ),
            &[
                (-0.931575498572, -14.65472970583, 11.31049917186),
                (-0.931564760654, -14.65473163802, 11.310501494134),
                (-0.931554023978, -14.65473356997, 11.31050381614),
                (-0.931506642048, -14.65474209589, 11.310514063373),
                (-0.931469993456, -14.65474869045, 11.310521989341),
                (-0.931325584334, -14.6547746755, 11.310553220691),
                (-0.931207697944, -14.6547958881, 11.310578716324),
                (-0.931116495285, -14.65481229923, 11.310598440942),
                (-0.930955571416, -14.65484125614, 11.310633244412),
                (-0.930807666378, -14.65486787055, 11.310665232769),
            ],
        );
        let bow = Curve::Circle(Circle {
            frame: Frame {
                origin: Point3::new(-26.84367692263, -42.65686971931, 107.82269529807),
                x: Vec3::new(
                    0.24969187415702018,
                    0.26982239028174804,
                    -0.9299730349223029,
                ),
                y: Vec3::new(
                    0.9626248956488677,
                    -0.17322281841735032,
                    0.20819982098108641,
                ),
                z: Vec3::new(
                    -0.10491557680802947,
                    -0.9472009991982662,
                    -0.30299008046608517,
                ),
            },
            radius: 103.77938546723,
        });
        let edges = [
            b.add_edge(keel, (0.02454015336405, 0.03247407732265), v0, v1),
            b.add_edge(stern, (0.0, 0.28131106090000024), v1, v2),
            b.add_edge(deck, (0.0, 0.00598548340249), v2, v3),
            b.add_edge(step, (0.00598548340249, 0.005987157239109), v3, v4),
            b.add_edge(notch, (-6.033967004295e-5, 0.0), v5, v4),
            b.add_edge(bow, (6.26416923631446, 6.283177621253591), v0, v5),
        ];
        let seeds = [
            (false, 0.0, 0.0),
            (false, 1.0, 0.0),
            (false, 1.0, 1.0),
            (false, 0.00028295816477045583, 0.9999896961264231),
            (true, 9.843252673090296e-12, 1.0),
            (true, 0.0, 0.9995959569270721),
        ];
        let f = b.add_face(Surface::Nurbs(Box::new(surface)), false, []);
        let coedges = edges
            .iter()
            .zip(seeds)
            .map(|(&edge, (reversed, u, v))| CoedgeSpec {
                edge,
                reversed,
                pcurve: PCurve::Projected {
                    seed: Vec2::new(u, v),
                },
            })
            .collect();
        b.add_loop(f, coedges);
        (b, f)
    }

    // The hull face's area took minutes and was 2.2e-7 off. Every end of its edges lay where the
    // two rates run within half a degree of each other, the threshold for a fold, so each edge was
    // integrated by chords, doubled to their limit; thousands of their points' projections
    // stalled beside a side of the patch and went to the global search. It now takes
    // milliseconds.
    //
    // The area is found again here by Green's theorem with the inner integral along `u` where
    // measure's runs along `v`: `∮ A dv`, `A(u, v) = ∫ |S_u × S_v| ds` from `s = 0` to `u` by a
    // 24-point Gauss rule on each knot span, the boundary by the trapezoid rule on chords between
    // the coedges' own points, 4096 to an edge, closed by straight steps to the vertices' feet.
    // No rate of a pcurve is taken, and no point is integrated past. Its own error, from the
    // trapezoid rule, is about 1e-10 (with 16384 chords to an edge, and each span cut in eight,
    // it moves by that and no more).
    #[test]
    fn a_face_whose_parameter_lines_nearly_run_together_has_the_area_its_outline_bounds() {
        let (b, f) = hull_face();
        let s = &b.face(f).surface;
        let Surface::Nurbs(n) = s else {
            unreachable!("the hull face is a spline")
        };
        let area = face_area(&b, f);
        let mut knots = n.knots().0.to_vec();
        knots.dedup();
        let a = |u: f64, v: f64| -> f64 {
            let mut sum = 0.0;
            for w in knots.windows(2) {
                let (lo, hi) = (w[0], w[1].min(u));
                if hi <= lo {
                    break;
                }
                let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
                for &(x, wt) in gauss(24) {
                    let (_, su, sv) = s.d1(m + h * x, v);
                    sum += wt * h * su.cross(sv).norm();
                }
            }
            sum
        };
        let chord = |p: Vec2, q: Vec2| 0.5 * (a(p.x, p.y) + a(q.x, q.y)) * (q.y - p.y);
        let steps = 4096;
        let mut want = 0.0;
        for &co in &b.lp(b.face(f).loops[0]).coedges {
            let (e, reversed) = (b.edge(b.coedge(co).edge), b.coedge(co).reversed);
            let ((t0, t1), (v0, v1)) = if reversed {
                ((e.range.1, e.range.0), (e.end, e.start))
            } else {
                (e.range, (e.start, e.end))
            };
            let ts: Vec<f64> = (0..=steps)
                .map(|k| t0 + (t1 - t0) * k as f64 / steps as f64)
                .collect();
            let uvs = b.coedge_uvs(co, &ts);
            let (first, last) = (uvs[0], uvs[steps]);
            want += chord(s.project_near(b.vertex(v0).point, first), first);
            want += uvs.windows(2).map(|w| chord(w[0], w[1])).sum::<f64>();
            want += chord(last, s.project_near(b.vertex(v1).point, last));
        }
        assert!((area - want).abs() <= 1e-9, "{area} against {want}");
    }

    #[test]
    fn face_at_matches_unpruned_scan_to_the_bit() {
        use crate::boolean::{domain::Where, face_domain};
        let b = crate::primitive::block(&Frame::WORLD, Vec3::new(10.0, 8.0, 6.0), "b").unwrap();
        let tilt = Frame::new(
            Vec3::new(5.0, 4.0, -1.0),
            Vec3::new(0.25, 0.0, 1.0),
            Vec3::Y,
        )
        .unwrap();
        let hole = crate::primitive::cylinder(&tilt, 1.5, 9.0, "h").unwrap();
        let part = crate::boolean::difference(&b, &hole).unwrap();
        let part = crate::blend::fillet(&part, &[("b.end", "h.side")], 0.4, "f").unwrap();
        assert!(
            part.face_ids()
                .any(|f| matches!(part.face(f).surface, Surface::Nurbs(_)))
        );
        let naive = |p: Point3| {
            part.face_ids()
                .filter_map(|f| {
                    let s = &part.face(f).surface;
                    let uv = s.project(p);
                    let foot = s.eval(uv.x, uv.y);
                    let on = !matches!(face_domain(&part, f).locate(foot), Where::Outside);
                    on.then(|| (f, foot.dist(p)))
                })
                .min_by(|x, y| x.1.total_cmp(&y.1))
        };
        for k in 0..80 {
            let x = k as f64 * 0.618;
            let p = Point3::new(
                (x * 1.3).sin() * 8.0 + 5.0,
                (x * 0.9).cos() * 7.0 + 4.0,
                (x * 1.7).sin() * 5.0 + 3.0,
            );
            let got = face_at(&part, p).map(|(f, d)| (f, d.to_bits()));
            let want = naive(p).map(|(f, d)| (f, d.to_bits()));
            assert_eq!(got, want, "case {k}: {p:?}");
        }
    }

    #[test]
    fn in_face_in_bounds_selects_smallest_period_shift_with_negative_tie_break() {
        use crate::geom::{Cylinder, Plane, Torus};
        use std::f64::consts::TAU;

        let rect = |u0: f64, u1: f64, v0: f64, v1: f64| {
            vec![
                Vec2::new(u0, v0),
                Vec2::new(u1, v0),
                Vec2::new(u1, v1),
                Vec2::new(u0, v1),
            ]
        };
        let to_bits = |q: Option<Vec2>| q.map(|v| (v.x.to_bits(), v.y.to_bits()));
        let check = |s: &Surface, polys: &[Vec<Vec2>], uv: Vec2, want: Option<Vec2>| {
            let got = in_face_in_bounds(s, polys, uv_bounds(polys), uv);
            assert_eq!(to_bits(got), to_bits(want));
            assert_eq!(to_bits(got), to_bits(in_face(s, polys, uv)));
        };

        let plane = Surface::Plane(Plane {
            frame: Frame::WORLD,
        });
        let square = vec![rect(1.0, 3.0, 2.0, 4.0)];
        check(
            &plane,
            &square,
            Vec2::new(2.0, 3.0),
            Some(Vec2::new(2.0, 3.0)),
        );
        check(&plane, &square, Vec2::new(0.5, 3.0), None);
        check(&plane, &square, Vec2::new(2.0, 4.5), None);

        // Periodic cylinder: tie between -1 and +1 shifts picks -1; distant positive and
        // negative shift ranges both pick the shift of smallest magnitude.
        let cyl = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 5.0,
        });
        let twin_bands = vec![
            rect(-1.25 * TAU, -0.75 * TAU, 0.0, 2.0),
            rect(0.75 * TAU, 1.25 * TAU, 0.0, 2.0),
        ];
        check(
            &cyl,
            &twin_bands,
            Vec2::new(0.0, 1.0),
            Some(Vec2::new(-TAU, 1.0)),
        );
        check(
            &cyl,
            &twin_bands,
            Vec2::new(-5.0 * TAU, 1.0),
            Some(Vec2::new(-TAU, 1.0)),
        );
        check(
            &cyl,
            &twin_bands,
            Vec2::new(5.0 * TAU, 1.0),
            Some(Vec2::new(TAU, 1.0)),
        );
        check(&cyl, &twin_bands, Vec2::new(0.5 * TAU, 1.0), None);
        check(&cyl, &twin_bands, Vec2::new(0.0, 3.0), None);

        // Two-periodic torus: smallest |k| on both axes, negative before positive on ties.
        let tor = Surface::Torus(Torus {
            frame: Frame::WORLD,
            major: 10.0,
            minor: 3.0,
        });
        let tor_patches = vec![
            rect(-1.2 * TAU, -0.8 * TAU, -1.2 * TAU, -0.8 * TAU),
            rect(0.8 * TAU, 1.2 * TAU, 0.8 * TAU, 1.2 * TAU),
            rect(-1.2 * TAU, -0.8 * TAU, 0.8 * TAU, 1.2 * TAU),
        ];
        check(
            &tor,
            &tor_patches,
            Vec2::new(0.0, 0.0),
            Some(Vec2::new(-TAU, -TAU)),
        );
        check(
            &tor,
            &tor_patches,
            Vec2::new(3.0 * TAU, 4.0 * TAU),
            Some(Vec2::new(TAU, TAU)),
        );
        check(&tor, &tor_patches, Vec2::new(0.5 * TAU, 0.5 * TAU), None);
    }
}
