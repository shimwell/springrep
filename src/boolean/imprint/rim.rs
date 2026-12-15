use crate::{
    boolean::domain::Domain,
    geom::{Curve, Surface},
    math::Vec3,
    tol,
};

/// Two bands ending at an inclined rim can have overlapping seams at different
/// angles. If the rim's plane separates the bands, the seams need not move.
/// Signed distance to the plane varies strictly along each generator, so its
/// extrema on either face lie on that face's boundary.
pub(super) fn edge_only(a: &Domain, b: &Domain) -> bool {
    let (Surface::Cylinder(x), Surface::Cylinder(y)) = (&a.surface, &b.surface) else {
        return false;
    };
    a.trims().chain(b.trims()).any(|rim| {
        let Some(Curve::Ellipse(e)) = rim.curve.as_deref() else {
            return false;
        };
        let n = e.frame.z;
        let slope = n.dot(x.frame.z).abs().min(n.dot(y.frame.z).abs());
        if slope <= tol::ANGULAR {
            return false;
        }
        // Allow at most one linear tolerance of overlap measured along the axis.
        let below = |face: &Domain, normal: Vec3| {
            face.trims().all(|t| {
                let Some(c @ (Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))) =
                    t.curve.as_deref()
                else {
                    return false;
                };
                let (lo, hi) = (t.t0.min(t.t1), t.t0.max(t.t1));
                [lo, hi]
                    .into_iter()
                    .chain(c.extremes(normal, lo, hi))
                    .all(|u| (c.eval(u) - e.frame.origin).dot(normal) <= 0.5 * slope * tol::LINEAR)
            })
        };
        (below(a, n) && below(b, -n)) || (below(a, -n) && below(b, n))
    })
}
