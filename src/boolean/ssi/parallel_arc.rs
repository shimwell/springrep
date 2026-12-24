//! Tangent iso-curves shared by a spline patch and a torus or cylinder.

use super::{Curve, Frame, Point3, SsiCurve, Surface, Vec3, tol};
use crate::geom::{NurbsCurve, NurbsSurface, bernstein::Net, bezier_runs};

/// Group seeds by latitude to propose iso-curves. Only remove seeds
/// actually on a certified arc: the same pair can also cross elsewhere.
pub(super) fn take(
    a: &Surface,
    b: &Surface,
    seeds: &mut std::borrow::Cow<'_, [Point3]>,
) -> Vec<SsiCurve> {
    let (wall, patch, ring, torus) = match (a, b) {
        (Surface::Nurbs(n), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Nurbs(n)) => {
            return cylinder_edges(n, c, seeds);
        }
        (Surface::Nurbs(n), Surface::Torus(t)) => (a, n, b, t),
        (Surface::Torus(t), Surface::Nurbs(n)) => (b, n, a, t),
        _ => return Vec::new(),
    };
    if seeds.len() < 2 || patch.weights().is_some() || torus.major <= torus.minor {
        return Vec::new();
    }
    let mut sites: Vec<_> = seeds
        .iter()
        .copied()
        .filter_map(|p| {
            let q = ring.project(p);
            (ring.eval(q.x, q.y).dist(p) <= tol::LINEAR).then_some((q.y, p))
        })
        .collect();
    sites.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut arcs = Vec::new();
    let mut rest = sites.as_slice();
    while let Some(&(latitude, _)) = rest.first() {
        let count = rest.partition_point(|&(v, _)| (v - latitude) * torus.minor <= tol::LINEAR);
        let (group, tail) = rest.split_at(count);
        rest = tail;
        if count < 2 {
            continue;
        }
        let (sin, cos) = latitude.sin_cos();
        let frame = torus.frame.translated(torus.frame.z * (torus.minor * sin));
        let radius = torus.major + torus.minor * cos;
        // Near the ends projection can pick the other sheet of a fold.
        // Start in the mean radial direction, even for just two ends.
        let sum = group
            .iter()
            .fold(Vec3::ZERO, |v, &(_, p)| v + (p - frame.origin));
        let Some(radial) = (sum - frame.z * sum.dot(frame.z)).unit() else {
            continue;
        };
        let uv = wall.project(frame.origin + radial * radius);
        for (along_v, fixed) in [(true, uv.x), (false, uv.y)] {
            let iso = patch.iso_curve(along_v, fixed);
            let (lo, hi) = iso.domain();
            if !certified(patch, &iso, along_v, fixed, frame, radius, Some(latitude)) {
                continue;
            }
            let curve = Curve::Nurbs(Box::new(iso));
            let before = seeds.len();
            seeds
                .to_mut()
                .retain(|&p| curve.eval(curve.project(p, lo, hi)).dist(p) > tol::LINEAR);
            if seeds.len() < before {
                arcs.push(SsiCurve {
                    closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                    curve,
                    range: (lo, hi),
                    tangent: true,
                });
                break;
            }
        }
    }
    // Edge hits near the fold can all lie on separate latitudes.
    // Look for a stationary distance to the core across the middle
    // of the patch. A proposal must pass the same whole-arc tests.
    // Keep every seed for tracing the other branches.
    if arcs.is_empty() && sites.len() >= 2 {
        let mean = sites.iter().fold(crate::math::Vec2::ZERO, |sum, &(_, p)| {
            sum + wall.project(p)
        }) * (1. / sites.len() as f64);
        let (u, v) = patch.domain();
        for (along_v, start, range, free) in [(true, mean.x, u, v), (false, mean.y, v, u)] {
            let mid = 0.5 * (free.0 + free.1);
            let fixed = stationary(patch, torus, along_v, mid, start, range);
            let iso = patch.iso_curve(along_v, fixed);
            let latitude = ring.project(iso.eval(mid)).y;
            let (sin, cos) = latitude.sin_cos();
            let frame = torus.frame.translated(torus.frame.z * (torus.minor * sin));
            let radius = torus.major + torus.minor * cos;
            if certified(patch, &iso, along_v, fixed, frame, radius, Some(latitude)) {
                let range = iso.domain();
                arcs.push(SsiCurve {
                    closed: iso.eval(range.0).dist(iso.eval(range.1)) <= tol::LINEAR,
                    curve: Curve::Nurbs(Box::new(iso)),
                    range,
                    tangent: true,
                });
                break;
            }
        }
    }
    arcs
}

/// Newton on half the squared distance to the core circle. Its
/// derivative is (q − R r)·d where r is the radial unit vector.
fn stationary(
    patch: &NurbsSurface,
    torus: &crate::geom::Torus,
    along_v: bool,
    mid: f64,
    mut fixed: f64,
    range: (f64, f64),
) -> f64 {
    for _ in 0..12 {
        let (p, d, dd) = if along_v {
            let [p, d, _, dd, ..] = patch.d2(fixed, mid);
            (p, d, dd)
        } else {
            let [p, _, d, _, _, dd] = patch.d2(mid, fixed);
            (p, d, dd)
        };
        let q = p - torus.frame.origin;
        let z = torus.frame.z;
        let radial = q - z * q.dot(z);
        let Some(r) = radial.unit() else { break };
        let delta = q - r * torus.major;
        let slope =
            delta.dot(dd) + d.norm2() - torus.major * z.cross(r).dot(d).powi(2) / radial.norm();
        let next = fixed - delta.dot(d) / slope;
        if !(range.0..=range.1).contains(&next) || next == fixed {
            break;
        }
        fixed = next;
    }
    fixed
}

/// A spline can end tangentially along a cylinder at varying heights.
/// The start only rules out work; every span has to pass both bounds.
fn cylinder_edges(
    patch: &NurbsSurface,
    cylinder: &crate::geom::Cylinder,
    seeds: &mut std::borrow::Cow<'_, [Point3]>,
) -> Vec<SsiCurve> {
    if seeds.is_empty() || patch.weights().is_some() {
        return Vec::new();
    }
    let ((u0, u1), (v0, v1)) = patch.domain();
    let mut arcs = Vec::new();
    for (along_v, fixed) in [(true, u0), (true, u1), (false, v0), (false, v1)] {
        if seeds.is_empty() {
            break;
        }
        if (along_v && patch.u_period().is_some()) || (!along_v && patch.v_period().is_some()) {
            continue;
        }
        let frame = cylinder.frame;
        let r = cylinder.radius;
        let start = if along_v {
            patch.eval(fixed, v0)
        } else {
            patch.eval(u0, fixed)
        };
        let q = frame.to_local(start);
        if (q.x.hypot(q.y) - r).abs() > tol::LINEAR {
            continue;
        }
        let iso = patch.iso_curve(along_v, fixed);
        let (lo, hi) = iso.domain();
        if !certified(patch, &iso, along_v, fixed, frame, r, None) {
            continue;
        }
        let curve = Curve::Nurbs(Box::new(iso));
        let before = seeds.len();
        seeds
            .to_mut()
            .retain(|&p| curve.eval(curve.project(p, lo, hi)).dist(p) > tol::LINEAR);
        if seeds.len() < before {
            arcs.push(SsiCurve {
                closed: curve.eval(lo).dist(curve.eval(hi)) <= tol::LINEAR,
                curve,
                range: (lo, hi),
                tangent: true,
            });
        }
    }
    arcs
}

/// A roll's sections run along v. Its known contact with the wall
/// can lie at either end. Check the whole side and exclude a second
/// contact band before telling the boolean about it.
pub(crate) fn rolled_contact(
    patch: &NurbsSurface,
    c: &crate::geom::Cylinder,
) -> Option<NurbsCurve> {
    let (v0, v1) = patch.domain().1;
    for v in [v0, v1] {
        let iso = patch.iso_curve(false, v);
        if certified(patch, &iso, false, v, c.frame, c.radius, None)
            && only_contact(patch, c.frame, c.radius, v)
        {
            return Some(iso);
        }
    }
    None
}

/// Bound the whole patch in homogeneous coordinates. In each transverse
/// section the first two coefficients of squared radial gap are within
/// the contact band and all others strictly outside on the same side.
/// By variation diminution the section leaves the band exactly once.
fn only_contact(patch: &NurbsSurface, frame: Frame, r: f64, fixed: f64) -> bool {
    let mut sign = 0.;
    patch.beziers().iter().all(|b| {
        let (rows, cols) = b.shape();
        let net = |axis: Vec3| Net {
            rows,
            cols,
            c: b.points()
                .iter()
                .map(|&[x, y, z, h]| (Vec3::new(x, y, z) - frame.origin * h).dot(axis))
                .collect(),
        };
        let x = net(frame.x);
        let y = net(frame.y);
        let h = Net {
            rows,
            cols,
            c: b.points().iter().map(|p| p[3]).collect(),
        };
        let d = x.times(&x).plus(&y.times(&y));
        let w = h.times(&h);
        d.c.iter().zip(w.c).enumerate().all(|(k, (a, w))| {
            let i = k % d.cols;
            let gap = a - r * r * w;
            if (fixed == b.lo.y && i < 2) || (fixed == b.hi.y && i >= d.cols - 2) {
                gap.abs() <= tol::LINEAR * r * w
            } else {
                if sign == 0. {
                    sign = gap.signum();
                }
                sign * gap > tol::LINEAR * (2. * r + tol::LINEAR) * w
            }
        })
    })
}

/// Restrict the net and its transverse derivative to the proposed
/// parameter. Both use the free direction's basis, so knot insertion
/// gives their Bernstein coefficients over exactly the same spans.
fn certified(
    patch: &NurbsSurface,
    iso: &NurbsCurve,
    along_v: bool,
    fixed: f64,
    frame: Frame,
    r: f64,
    latitude: Option<f64>,
) -> bool {
    use crate::geom::{MAX_NURBS_DEGREE, basis_derivatives};
    let (nu, nv) = patch.counts();
    let (pu, pv) = patch.degrees();
    let (ku, kv) = patch.knots();
    let (p, k, n, free) = if along_v {
        (pu, ku, nu, nv)
    } else {
        (pv, kv, nv, nu)
    };
    let Some(mut i) = k.partition_point(|&x| x <= fixed).checked_sub(1) else {
        return false;
    };
    // At the upper end take the derivative from inside the patch.
    if latitude.is_none() && fixed == k[n] {
        i = n - 1;
    }
    // At an interior knot of multiplicity p a one-sided derivative
    // says nothing about the other side of the crease.
    if i < p || i >= n || (fixed == k[i] && fixed > k[p] && k[i + 1 - p] == fixed) {
        return false;
    }
    let basis = basis_derivatives::<{ MAX_NURBS_DEGREE + 1 }>(p, k, i, fixed, 1);
    let (lo, hi) = iso.domain();
    let mut cuts = vec![lo];
    cuts.extend(iso.breakpoints(lo, hi));
    cuts.push(hi);
    let runs = |order: usize| {
        let ctrl: Vec<_> = (0..free)
            .map(|j| {
                let mut sum = Vec3::ZERO;
                let mut denom = 0.;
                for (h, &weight) in basis[order][..=p].iter().enumerate() {
                    let index = if along_v {
                        (i - p + h) * nv + j
                    } else {
                        j * nv + i - p + h
                    };
                    let h = weight * patch.weights().map_or(1., |w| w[index]);
                    sum += frame.to_local(patch.control_points()[index]) * h;
                    denom += h;
                }
                [sum.x, sum.y, sum.z, denom]
            })
            .collect();
        bezier_runs(iso.degree(), iso.knots(), &ctrl, &cuts)
    };
    let (Some((points, _)), Some((across, _))) = (runs(0), runs(1)) else {
        return false;
    };
    let nets = |row: &[[f64; 4]]| {
        [0, 1, 2].map(|j| Net {
            rows: 1,
            cols: row.len(),
            c: row.iter().map(|q| q[j]).collect(),
        })
    };
    points
        .iter()
        .zip(across.iter())
        .all(|(a, b)| match latitude {
            Some(lat) => span(nets(a), nets(b), r, lat),
            None => {
                let weight = |row: &[[f64; 4]]| Net {
                    rows: 1,
                    cols: row.len(),
                    c: row.iter().map(|q| q[3]).collect(),
                };
                cylinder_span(nets(a), nets(b), weight(a), weight(b), r)
            }
        })
}

/// With R = (x,y,0) and N the patch normal, bound |R × N| by
/// TANGENT times a positive lower bound on |R · N|. This also
/// excludes a singular patch anywhere along the span.
fn cylinder_span(pos: [Net; 3], across: [Net; 3], h: Net, dh: Net, r: f64) -> bool {
    let [x, y, _] = &pos;
    let d = x.times(x).plus(&y.times(y));
    if h.range().0 <= 0.
        || !d
            .c
            .iter()
            .zip(h.times(&h).c)
            .all(|(a, b)| (a - r * r * b).abs() <= tol::LINEAR * r * b)
    {
        return false;
    }
    // The numerators of the quotient rule share the same positive
    // denominator, which cancels from the angle test.
    let along = pos.each_ref().map(|n| n.derivative(false));
    let polynomial = h.range() == (1., 1.) && dh.range() == (0., 0.);
    let ([u, v, w], [dx, dy, dz]) = if polynomial {
        (across, along)
    } else {
        let partial =
            |dp: [Net; 3], dw: &Net| [0, 1, 2].map(|i| dp[i].times(&h).minus(&pos[i].times(dw)));
        (partial(across, &dh), partial(along, &h.derivative(false)))
    };
    let nx = v.times(&dz).minus(&w.times(&dy));
    let ny = w.times(&dx).minus(&u.times(&dz));
    let nz = u.times(&dy).minus(&v.times(&dx));
    let radial = x.times(&nx).plus(&y.times(&ny));
    let (lo, hi) = radial.range();
    let bound = lo.max(-hi);
    let max = |n: Net| n.c.iter().map(|v| v.abs()).fold(0., f64::max);
    let axial = if polynomial { nz } else { h.times(&nz) };
    bound > 0.
        && max(x.times(&ny).minus(&y.times(&nx))).hypot((r + tol::LINEAR) * max(axial))
            <= tol::TANGENT * bound
}

/// Bound the distance to the parallel and each partial's component
/// normal to the torus by the convex hulls of Bernstein products.
fn span([x, y, z]: [Net; 3], across: [Net; 3], r: f64, latitude: f64) -> bool {
    let (sin, cos) = latitude.sin_cos();
    let radial = x.times(&x).plus(&y.times(&y));
    // |ρ-r| = |ρ²-r²|/(ρ+r) ≤ |ρ²-r²|/r. Replacing ρ by r in
    // the radial unit vector costs at most |ρ-r|/r in the dot test.
    let err = radial
        .c
        .iter()
        .map(|v| (v - r * r).abs() / r)
        .fold(0., f64::max);
    if !z.c.iter().all(|v| v.hypot(err) <= tol::LINEAR) {
        return false;
    }
    let normal_z = Net {
        rows: 1,
        cols: x.cols,
        c: vec![sin; x.cols],
    };
    let tangent = |[dx, dy, dz]: [Net; 3]| {
        let dot = x
            .times(&dx)
            .plus(&y.times(&dy))
            .scaled(cos / r)
            .plus(&normal_z.times(&dz));
        let speed2 = dx.times(&dx).plus(&dy.times(&dy)).plus(&dz.times(&dz));
        let lower = speed2.range().0;
        lower > 0.
            && dot
                .c
                .iter()
                .all(|v| v.abs() <= (tol::TANGENT - err / r) * lower.sqrt())
    };
    tangent(across)
        && tangent([
            x.derivative(false),
            y.derivative(false),
            z.derivative(false),
        ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Cylinder;

    #[test]
    fn touching_the_cylinder_at_both_ends_is_not_enough() {
        let cylinder = Cylinder {
            frame: Frame::WORLD,
            radius: 1.0,
        };
        for (bulge, slope) in [(1e-4, 0.0), (0.0, 1e-3)] {
            // At u=0 the boundary either bows away from x=1 between
            // the ends, or lies on it but crosses the cylinder.
            let net: Vec<_> = [0.0, 1.0]
                .into_iter()
                .flat_map(|u| {
                    [-1.0, 0.0, 1.0]
                        .map(|z| Vec3::new(1.0 + slope * u + bulge * (1.0 - z * z), u, z))
                })
                .collect();
            for weights in [None, Some(vec![1., 2., 4., 3., 6., 12.])] {
                let patch = NurbsSurface::new(
                    (1, 2),
                    (
                        vec![0.0, 0.0, 1.0, 1.0],
                        vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0],
                    ),
                    (2, 3),
                    net.clone(),
                    weights,
                )
                .unwrap();
                let side = patch.iso_curve(true, 0.);
                assert!(!certified(&patch, &side, true, 0., Frame::WORLD, 1., None));
                let mut seeds = std::borrow::Cow::Owned(vec![Vec3::X - Vec3::Z, Vec3::X + Vec3::Z]);
                assert!(cylinder_edges(&patch, &cylinder, &mut seeds).is_empty());
                assert_eq!(seeds.len(), 2);
            }
        }
    }

    #[test]
    fn a_rational_tangent_side_is_certified_over_the_whole_ruling() {
        // A rationally parameterized plane x=1 touches the cylinder
        // only at y=0. A seed inside the contact band need not be
        // within LINEAR of the ruling.
        let patch = NurbsSurface::new(
            (1, 1),
            (vec![0., 0., 1., 1.], vec![0., 0., 1., 1.]),
            (2, 2),
            vec![
                Vec3::X,
                Vec3::X + Vec3::Y,
                Vec3::X + Vec3::Z,
                Vec3::X + Vec3::Y + Vec3::Z,
            ],
            Some(vec![1., 2., 3., 6.]),
        )
        .unwrap();
        let cylinder = Cylinder {
            frame: Frame::WORLD,
            radius: 1.,
        };
        let c = rolled_contact(&patch, &cylinder).unwrap();
        assert!(c.eval(0.).dist(Vec3::X) <= tol::LINEAR);
        assert!(c.eval(1.).dist(Vec3::X + Vec3::Z) <= tol::LINEAR);
    }

    #[test]
    fn a_roll_with_another_crossing_does_not_supply_a_contact() {
        // (1-t²,t,z) has the same tangent ruling at t=0 as the
        // plane x=1, but also crosses at t=1. Geometric progressions
        // of weights only change the parameterization.
        let net = [-1., 1.]
            .into_iter()
            .flat_map(|z| [(1., 0.), (1., 1.), (-3., 2.)].map(|(x, y)| Vec3::new(x, y, z)))
            .collect();
        let patch = NurbsSurface::new(
            (1, 2),
            (vec![0., 0., 1., 1.], vec![0., 0., 0., 1., 1., 1.]),
            (2, 3),
            net,
            Some(vec![1., 2., 4., 3., 6., 12.]),
        )
        .unwrap();
        let cylinder = Cylinder {
            frame: Frame::WORLD,
            radius: 1.,
        };
        let side = patch.iso_curve(false, 0.);
        assert!(certified(&patch, &side, false, 0., Frame::WORLD, 1., None));
        assert!(rolled_contact(&patch, &cylinder).is_none());
    }

    #[test]
    fn a_tangent_boundary_leaves_the_other_cylinder_crossing_to_trace() {
        // (1-t²,t,z), t=2-u, meets the unit cylinder where t²(t²-1)=0:
        // it touches along u=2 and crosses along u=1.
        let net = [(-3.0, 2.0), (1.0, 1.0), (1.0, 0.0)]
            .into_iter()
            .flat_map(|(x, y)| [-1.0, 1.0].map(|z| Vec3::new(x, y, z)))
            .collect();
        let patch = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (2, 1),
                (
                    vec![0.0, 0.0, 0.0, 2.0, 2.0, 2.0],
                    vec![-1.0, -1.0, 1.0, 1.0],
                ),
                (3, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let cylinder = Surface::Cylinder(Cylinder {
            frame: Frame::WORLD,
            radius: 1.0,
        });
        let region = crate::math::Aabb {
            min: Vec3::new(-3.0, -1.0, -1.0),
            max: Vec3::new(1.0, 2.0, 1.0),
        };
        for (a, b) in [(&patch, &cylinder), (&cylinder, &patch)] {
            let super::super::Ssi::Curves { curves, .. } =
                super::super::intersect(a, b, &region, &mut || vec![Vec3::X, Vec3::Y]).unwrap()
            else {
                panic!("expected two curves")
            };
            assert_eq!(curves.len(), 2);
            for (p, tangent) in [(Vec3::X, true), (Vec3::Y, false)] {
                let c = curves.iter().find(|c| c.tangent == tangent).unwrap();
                for z in [-1.0, 0.0, 1.0] {
                    let q = p + Vec3::Z * z;
                    let t = c.curve.project(q, c.range.0, c.range.1);
                    assert!(c.curve.eval(t).dist(q) <= tol::LINEAR);
                }
            }
        }
    }
}
