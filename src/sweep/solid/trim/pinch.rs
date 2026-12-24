//! How far about a pinch of a swept sheet an edge through it meets the sheet nowhere else.
//!
//! At a pinch the sheet's derivative drops to rank one and the sheet is a cross-cap (Whitney,
//! "The singularities of a smooth n-manifold in (2n−1)-space", Ann. of Math. 45, 1944): its two
//! branches leave along the kernel `k` and lie within the tolerance of each other over a
//! neighborhood, not a point, so a search that tells meetings apart by distance cannot settle
//! there. The neighborhood is cleared instead. Two parameters `a ≠ b` near the pinch `w` with one
//! point, their middle `w + μ` and `a − b = h·d`, satisfy, by Taylor's theorem along the segment
//! and from `w`,
//!
//! `S'(w)·d + S''(w)[μ, d] = O(|D³S|·r²)`,  r = max(|a − w|, |b − w|),
//!
//! whose left side, with `d = cos θ·k + sin θ·n`, is `[B C e]·(cos θ·μ, sin θ) + …` for
//! `B = S''[n, k]`, `C = S''[k, k]`, `e = S'·n`: invertible exactly when the pinch is a cross-cap.
//! So `sin θ` and `μ` are `O(r²)`, and both parameters lie in a cusp `|xₙ| ≤ c·|x|²` about the
//! kernel line. An edge leaving the pinch across that line meets it again nowhere within the
//! radius where its own bend keeps it out; nearer the pinch than where the sheet moves by the
//! tolerance, a meeting is the pinch itself. Norms of the symmetric derivatives are those of
//! their values on one vector (Banach, "Über homogene Polynome in (L²)", Studia Math. 7, 1938),
//! bounded over a region by the patches' difference nets.

use crate::{
    geom::{
        NurbsSurface,
        nets::{cut, elevate, partial},
    },
    math::{Point3, Vec2, Vec3},
    tol,
};

/// An edge of a face on the sheet, from the pinch: its parameters there, its first derivative
/// there along its own parameter, a bound on its second derivative, and how far from `end` the
/// edge lies once that derivative may have turned it back.
pub(super) struct Edge {
    pub end: Vec2,
    pub tangent: Vec2,
    pub bend: f64,
    pub clear: f64,
}

/// The disc about a pinch within which an edge through it meets no other sheet, in coordinates
/// `z` with `uv = w + A·z`: `A`'s first column runs along the derivative's kernel, so the cusp the
/// pairs keep to is measured without the stretch a sheet moving much faster along one parameter
/// puts on it.
pub(super) struct Disc {
    pub(super) w: Vec2,
    /// The edge's place within `near` of the pinch and the other within `far`: a meeting is the
    /// pinch.
    pub(super) near: f64,
    pub(super) far: f64,
    a: [Vec2; 2],
    inv: [Vec2; 2],
    kernel: Vec2,
}

impl Disc {
    pub(super) fn z(&self, x: Vec2) -> Vec2 {
        let d = x - self.w;
        Vec2::new(self.inv[0].dot(d), self.inv[1].dot(d))
    }

    /// Whether `x` lies within `r` of the pinch.
    pub(super) fn holds(&self, x: Vec2, r: f64) -> bool {
        self.z(x).norm() <= r
    }

    /// Whether the box from `lo` to `hi` lies within `r` of the pinch: its corners do.
    pub(super) fn holds_box(&self, lo: Vec2, hi: Vec2, r: f64) -> bool {
        [lo, hi, Vec2::new(lo.x, hi.y), Vec2::new(hi.x, lo.y)]
            .into_iter()
            .all(|x| self.holds(x, r))
    }

    /// Whether any of the box from `lo` to `hi` lies within `r` of the pinch: the distance from
    /// the pinch to the parallelogram its corners make in `z`.
    pub(super) fn meets_box(&self, lo: Vec2, hi: Vec2, r: f64) -> bool {
        let c = [lo, Vec2::new(hi.x, lo.y), hi, Vec2::new(lo.x, hi.y)].map(|x| self.z(x));
        let cross = |a: Vec2, b: Vec2| a.x * b.y - a.y * b.x;
        let sides: [f64; 4] = std::array::from_fn(|i| cross(c[(i + 1) % 4] - c[i], -c[i]));
        if sides.iter().all(|&x| x >= 0.0) || sides.iter().all(|&x| x <= 0.0) {
            return true;
        }
        (0..4).any(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            let d = b - a;
            let t = if d.dot(d) > 0.0 {
                (-a.dot(d) / d.dot(d)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (a + d * t).norm() <= r
        })
    }

    /// The step in the parameters along the kernel line that is one unit of `z`.
    pub(super) fn along(&self) -> Vec2 {
        self.a[0] * self.kernel.x + self.a[1] * self.kernel.y
    }
}

/// The pinch of `n` nearest `guess`, solved, and the disc about it within which `edge` meets no
/// other sheet of `n`: a pair of places there, one on the edge, with one point, is the pinch,
/// within the tolerance of `vertex`. `None` where that is not proved.
pub(super) fn reach(n: &NurbsSurface, guess: Vec2, vertex: Point3, edge: &Edge) -> Option<Disc> {
    if n.weights().is_some() {
        return None;
    }
    let w = solve(n, guess)?;
    let (_, su, sv) = n.d1(w.x, w.y);
    let [_, _, _, suu, suv, svv] = n.d2(w.x, w.y);
    // `A = [k̂/√|S''[k̂, k̂]|, m̂/σ₁]` for `k̂` the kernel, `m̂` the direction across it and `σ₁`
    // how fast the sheet moves along that: the columns equilibrated, so the sheet moves at unit
    // speed across the kernel and bends at unit rate along it.
    let kh = kernel(su, sv)?;
    let mh = Vec2::new(-kh.y, kh.x);
    let sigma = (su * mh.x + sv * mh.y).norm();
    let bend_k = (suu * (kh.x * kh.x) + suv * (2.0 * kh.x * kh.y) + svv * (kh.y * kh.y)).norm();
    if !(sigma > 0.0 && bend_k > 0.0) {
        return None;
    }
    let a = [kh * (1.0 / bend_k.sqrt()), mh * (1.0 / sigma)];
    let det = a[0].x * a[1].y - a[1].x * a[0].y;
    let inv = [
        Vec2::new(a[1].y, -a[1].x) * (1.0 / det),
        Vec2::new(-a[0].y, a[0].x) * (1.0 / det),
    ];
    let norm_a = a[0].norm().hypot(a[1].norm());
    let norm_inv = inv[0].norm().hypot(inv[1].norm());
    let to_z = |x: Vec2| Vec2::new(inv[0].dot(x), inv[1].dot(x));
    let uv1 = |x: Vec2| su * x.x + sv * x.y;
    let uv2 =
        |x: Vec2, y: Vec2| suu * (x.x * y.x) + suv * (x.x * y.y + x.y * y.x) + svv * (x.y * y.y);
    let (tu, tv) = (uv1(a[0]), uv1(a[1]));
    let (tuu, tuv, tvv) = (uv2(a[0], a[0]), uv2(a[0], a[1]), uv2(a[1], a[1]));
    let k = kernel(tu, tv)?;
    let nn = Vec2::new(-k.y, k.x);
    let d1 = |x: Vec2| tu * x.x + tv * x.y;
    let d2 =
        |x: Vec2, y: Vec2| tuu * (x.x * y.x) + tuv * (x.x * y.y + x.y * y.x) + tvv * (x.y * y.y);
    let (e, eps) = (d1(nn), d1(k).norm());
    let (b, c) = (d2(nn, k), d2(k, k));
    let k2 = (tuu.norm2() + 2.0 * tuv.norm2() + tvv.norm2()).sqrt();
    let k2n = (d2(nn, nn).norm2() + d2(nn, k).norm2()).sqrt();
    let lam = least_singular([b, c, e]);
    if lam.is_nan() || lam <= 0.0 {
        return None;
    }
    // The cusp's offset from the kernel line where `S'k` drives it, `z₀ = −[B C e]⁻¹·S'k` (Cramer),
    // in place of its bound `ε/λ`: `|z| ≤ (λ|z₀| + |E|)/(λ − K₂ₙ|μ|)`, so `λ|z₀|` stands for `ε`.
    let det = b.dot(c.cross(e));
    let rhs = d1(k) * -1.0;
    let z0 = Vec3::new(
        rhs.dot(c.cross(e)),
        b.dot(rhs.cross(e)),
        b.dot(c.cross(rhs)),
    ) * (1.0 / det);
    let drive = (lam * z0.norm()).min(eps);
    let ((u0, u1), (v0, v1)) = n.domain();
    let span = (u1 - u0).hypot(v1 - v0) * norm_inv;
    // How far the sheet at the edge's own end, the vertex's parameters, lies from the vertex: the
    // fit may move the pinch it solves off that end, but not the end off the vertex.
    let off = n.eval(edge.end.x, edge.end.y).dist(vertex);
    // The edge in `z`: its end and direction mapped, its bend by at most `|A⁻¹|`, its clearance
    // by at least `1/|A|`.
    let end = to_z(edge.end - w);
    let tangent = to_z(edge.tangent);
    let w_end = end.norm();
    let clear = edge.clear / norm_a - w_end;
    let tau = tangent.norm();
    let none = |x: f64| x.is_nan() || x <= 0.0;
    if off >= tol::LINEAR || none(tau) || none(clear) {
        return None;
    }
    let sin = tangent.dot(nn).abs() / tau;
    let bend = 4.0 * edge.bend * norm_inv / (tau * tau);
    // The edge's signed distance from the kernel line, toward the side it leaves for, at a place
    // `t` from its end, from below: the end's, `t·sin`, less the bend. That place lies within
    // `t + |end − w|` of the pinch.
    let across = tangent.dot(nn).signum() * end.dot(nn);
    let side = |t: f64| across + sin * t - bend * t * t;
    // Within `lo` of its end along it the edge stays within the tolerance of the vertex, so a
    // meeting there is the vertex. At `t` along it the edge runs within `2·bend·t` of its end's
    // direction, so across the kernel at most `sin + 2·bend·t`, and lies within `w_end + t` of
    // the pinch; the sheet's speed along it is then at most `(sin + 2·bend·t)·|e| + ε` and
    // `K₂ρ + K₃ρ²/2` more at `ρ`. Its mean over `[0, x]` bounds the run to `x`, and each `x`
    // whose bound is past the tolerance bounds `lo` from above.
    let lo = |rho: f64, k3: f64| {
        let slow = |x: f64| {
            let r = w_end + x;
            sin * e.norm() + eps + bend * x * e.norm() + k2 * r + 0.5 * k3 * r * r
        };
        let room = tol::LINEAR - off;
        let mut x = rho;
        let mut best = room / slow(rho);
        for _ in 0..60 {
            let next = room / slow(x);
            if next <= x {
                best = best.max(next);
            }
            x *= 0.5;
        }
        best
    };
    // The pairs are taken within `far` of the pinch, and the edge's place within `near` of it;
    // the far radius trades room for the pairs against the cusp's width, so each of a few is
    // proved and the one leaving the edge the most room kept.
    let third = |r: f64| third(n, w, r, a);
    let mut best: Option<(f64, f64)> = None;
    let widest = (lam / k2n.max(f64::MIN_POSITIVE)).min(span);
    let top = lam / (0.5 * third(widest) + k2n);
    for j in 1..=6 {
        let far = (1.0 - 0.5_f64.powi(j)) * top.min(widest);
        let k3 = third(far);
        let Some(cusp) = Cusp::new(lam, drive, k2n, k3, far) else {
            continue;
        };
        // An edge place within `reach` of the pinch; its partner lies within `far`, below the
        // greater root of `2·bq·r² − r + y = 0` at `y = reach + 2·aq`, so within `cusp.far(x)`.
        let reach = [
            0.125 / cusp.bq - 2.0 * cusp.aq - w_end,
            sin / (2.0 * (bend + 4.0 * (cusp.bq + far * cusp.bs))),
            clear * (1.0 - f64::EPSILON),
            far - w_end,
        ]
        .into_iter()
        .fold(f64::INFINITY, f64::min);
        let y = reach + 2.0 * cusp.aq;
        let greater = (1.0 + (1.0 - 8.0 * cusp.bq * y).max(0.0).sqrt()) / (4.0 * cusp.bq);
        // Each edge place within `reach` of the pinch is within `hi` of the end along it.
        let (lo, hi) = (lo(far, k3).min(far - w_end), reach + w_end);
        let f = |t: f64| side(t) - cusp.at(cusp.far(t + w_end));
        let ok = reach > 0.0 && far < greater && (lo >= hi || (f(lo) > 0.0 && f(hi) > 0.0));
        if ok && best.is_none_or(|(n0, _)| reach > n0) {
            best = Some((reach, far));
        }
    }
    best.map(|(near, far)| Disc {
        w,
        near,
        far,
        a,
        inv,
        kernel: k,
    })
}

/// Where the two places of a pair within `rho` of the pinch with one point can lie: their middle
/// within `aq + bq·r²` of the pinch and their direction within `asn + bs·r²` of the kernel, both
/// a second pass that puts the first's bound on the middle back into its own terms.
struct Cusp {
    aq: f64,
    bq: f64,
    asn: f64,
    bs: f64,
    rho: f64,
}

impl Cusp {
    fn new(lam: f64, eps: f64, k2n: f64, k3: f64, rho: f64) -> Option<Cusp> {
        // [B C e + S''[μ, n]]·z = −cos θ·S'k − E with |E| ≤ K₃h²/24 + K₃|μ|²/2, h ≤ 2r, and
        // z = (cos θ·μ, sin θ); its least singular value is at least λ − K₂ₙ|μ| (Weyl), so
        // (λ − K₂ₙ|μ|)·max(cos θ·|μ|, |sin θ|) ≤ ε + K₃r²/6 + K₃|μ|²/2.
        let rhs = |m2: (f64, f64)| (eps + 0.5 * k3 * m2.0, k3 / 6.0 + 0.5 * k3 * m2.1);
        // First with |μ| ≤ r ≤ ρ for the angle; then |μ| ≤ ρ lies below the greater root of
        // (K₃/2 + K₂ₙ cos θ)|μ|² − λ cos θ·|μ| + C ≥ 0, so below the lesser.
        let l = lam - k2n * rho;
        let s1 = (eps + 2.0 / 3.0 * k3 * rho * rho) / l;
        if !(l > 0.0 && s1 < 1.0) {
            return None;
        }
        let c1 = (1.0 - s1 * s1).sqrt();
        let (qa, beta) = (0.5 * k3 + c1 * k2n, c1 * lam);
        let top_c = eps + k3 * rho * rho / 6.0;
        let disc = beta * beta - 4.0 * qa * top_c;
        if disc.is_nan() || disc < 0.0 || 2.0 * qa * rho >= beta + disc.sqrt() {
            return None;
        }
        let den = beta + disc.sqrt();
        let mut mu = (2.0 * eps / den, k3 / (3.0 * den));
        let mut best: Option<Cusp> = None;
        for _ in 0..64 {
            let (a, b) = mu;
            let top = a + b * rho * rho;
            let d = lam - k2n * top;
            if d.is_nan() || d <= 0.0 {
                break;
            }
            // |μ|² ≤ a² + (2ab + b²ρ²)·r² for r ≤ ρ.
            let (ra, rb) = rhs((a * a, 2.0 * a * b + b * b * rho * rho));
            let (asn, bs) = (ra / d, rb / d);
            let s2 = asn + bs * rho * rho;
            if s2.is_nan() || s2 >= 1.0 {
                break;
            }
            let c2 = (1.0 - s2 * s2).sqrt();
            let (aq, bq) = (asn / c2, bs / c2);
            if best.as_ref().is_some_and(|c| bq >= c.bq) {
                break;
            }
            mu = (aq, bq);
            best = Some(Cusp {
                aq,
                bq,
                asn,
                bs,
                rho,
            });
        }
        best
    }

    /// How far from the kernel line either place lies, for pairs within `r` of the pinch:
    /// `|μ| + (h/2)·|sin θ|`.
    fn at(&self, r: f64) -> f64 {
        self.aq + self.bq * r * r + r * (self.asn + self.bs * r * r)
    }

    /// How far from the pinch the farther place lies when the nearer is `x` from it: `r ≤ x +
    /// 2|μ|`, solved for `r`, valid while `8·bq·(x + 2·aq) ≤ 1`.
    fn far(&self, x: f64) -> f64 {
        let y = x + 2.0 * self.aq;
        if self.bq == 0.0 {
            return y.min(self.rho);
        }
        let g = 2.0 * self.bq;
        (2.0 * y / (1.0 + (1.0 - 4.0 * g * y).max(0.0).sqrt())).min(self.rho)
    }
}

/// The least singular value of the 3 × 3 matrix with columns `m`: the root of the least
/// eigenvalue of `mᵀm`, by the cubic's trigonometric solution (Smith, "Eigenvalues of a symmetric
/// 3 × 3 matrix", Comm. ACM 4, 1961).
fn least_singular(m: [Vec3; 3]) -> f64 {
    let g = |i: usize, j: usize| m[i].dot(m[j]);
    let (a, b, c, d, e, f) = (g(0, 0), g(1, 1), g(2, 2), g(0, 1), g(0, 2), g(1, 2));
    let p1 = d * d + e * e + f * f;
    let q = (a + b + c) / 3.0;
    let p2 = (a - q).powi(2) + (b - q).powi(2) + (c - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    if p == 0.0 {
        return q.max(0.0).sqrt();
    }
    let (ba, bb, bc) = ((a - q) / p, (b - q) / p, (c - q) / p);
    let (bd, be, bf) = (d / p, e / p, f / p);
    let det = ba * (bb * bc - bf * bf) - bd * (bd * bc - bf * be) + be * (bd * bf - bb * be);
    let phi = (0.5 * det).clamp(-1.0, 1.0).acos() / 3.0;
    let least = q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos();
    least.max(0.0).sqrt()
}

/// The parameter where `n`'s derivative drops rank near `w`: where `S_u × S_v` vanishes, by
/// Newton's method on its two components across the direction the sheet moves along there.
pub(in crate::sweep::solid) fn solve(n: &NurbsSurface, mut w: Vec2) -> Option<Vec2> {
    let (_, su, sv) = n.d1(w.x, w.y);
    let e = (if su.norm2() >= sv.norm2() { su } else { sv }).unit()?;
    let p1 = e
        .cross(if e.x.abs() < 0.9 { Vec3::X } else { Vec3::Y })
        .unit()?;
    let p2 = e.cross(p1);
    let ((u0, u1), (v0, v1)) = n.domain();
    for _ in 0..40 {
        let (_, su, sv) = n.d1(w.x, w.y);
        let [_, _, _, suu, suv, svv] = n.d2(w.x, w.y);
        let c = su.cross(sv);
        let cu = suu.cross(sv) + su.cross(suv);
        let cv = suv.cross(sv) + su.cross(svv);
        let (a, b, cc, d) = (cu.dot(p1), cv.dot(p1), cu.dot(p2), cv.dot(p2));
        let det = a * d - b * cc;
        if det == 0.0 {
            return None;
        }
        let (f1, f2) = (c.dot(p1), c.dot(p2));
        let step = Vec2::new((d * f1 - b * f2) / det, (a * f2 - cc * f1) / det);
        w = Vec2::new((w.x - step.x).clamp(u0, u1), (w.y - step.y).clamp(v0, v1));
        if step.norm() <= 1e-15 * (1.0 + w.norm()) {
            break;
        }
    }
    Some(w)
}

/// The lesser right singular vector of `[su sv]`.
fn kernel(su: Vec3, sv: Vec3) -> Option<Vec2> {
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let least = 0.5 * (a + c) - (0.25 * (a - c) * (a - c) + b * b).sqrt();
    let k = if (a - least).abs() >= (c - least).abs() {
        Vec2::new(-b, a - least)
    } else {
        Vec2::new(c - least, -b)
    };
    let len = k.norm();
    (len > 0.0).then(|| k * (1.0 / len))
}

/// A bound on `|D³T[x, x, x]|` over unit `x`, for `T(z) = S(w + A·z)`, over the square of
/// half-side `r` about 0: by Cauchy–Schwarz against the binomial weights of `(x² + y²)³ = 1`, the
/// root of the weighted squares of `T`'s third partials' bounds. Each partial is a signed sum of
/// `S`'s through `A`'s columns, so its net over the box holding the square is that sum of theirs,
/// each cut to the box and raised to one degree (Farin, "Curves and Surfaces for CAGD", §5.9),
/// and its largest point bounds it with what cancels cancelled.
fn third(n: &NurbsSurface, w: Vec2, r: f64, a: [Vec2; 2]) -> f64 {
    let h = Vec2::new(
        r * (a[0].x.abs() + a[1].x.abs()),
        r * (a[0].y.abs() + a[1].y.abs()),
    );
    let choose = |n: usize, k: usize| -> f64 {
        [
            [1.0, 0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0, 0.0],
            [1.0, 2.0, 1.0, 0.0],
            [1.0, 3.0, 3.0, 1.0],
        ][n][k]
    };
    // `big[p]`: a bound on `∂ₚ_s ∂₃₋ₚ_t T` over the box.
    let mut big = [0.0_f64; 4];
    for b in n.beziers().iter().filter(|b| {
        b.lo.x <= w.x + h.x && w.x - h.x <= b.hi.x && b.lo.y <= w.y + h.y && w.y - h.y <= b.hi.y
    }) {
        let local = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
        let s = (
            local(w.x - h.x, b.lo.x, b.hi.x),
            local(w.x + h.x, b.lo.x, b.hi.x),
        );
        let t = (
            local(w.y - h.y, b.lo.y, b.hi.y),
            local(w.y + h.y, b.lo.y, b.hi.y),
        );
        // `S`'s third partials `∂ᵢ_u ∂₃₋ᵢ_v` cut to the box, raised to one shape.
        let nets: Vec<(usize, usize, Vec<Vec3>)> = (0..4)
            .map(|i| {
                let (rows, cols, net) = partial(b, i, 3 - i);
                (rows, cols, cut(rows, cols, &net, s, t))
            })
            .collect();
        let rows = nets.iter().map(|x| x.0).max().unwrap_or(0);
        let cols = nets.iter().map(|x| x.1).max().unwrap_or(0);
        if rows == 0 || cols == 0 {
            continue;
        }
        let raised: Vec<Option<Vec<Vec3>>> = nets
            .iter()
            .map(|(r0, c0, net)| (*r0 > 0 && *c0 > 0).then(|| elevate(*r0, *c0, net, rows, cols)))
            .collect();
        for (p, slot) in big.iter_mut().enumerate() {
            let q = 3 - p;
            let mut sum = vec![Vec3::ZERO; rows * cols];
            for al in 0..=p {
                for be in 0..=q {
                    let Some(net) = &raised[al + be] else {
                        continue;
                    };
                    let f = choose(p, al)
                        * choose(q, be)
                        * a[0].x.powi(al as i32)
                        * a[0].y.powi((p - al) as i32)
                        * a[1].x.powi(be as i32)
                        * a[1].y.powi((q - be) as i32);
                    for (o, x) in sum.iter_mut().zip(net) {
                        *o += *x * f;
                    }
                }
            }
            *slot = slot.max(sum.iter().map(|x| x.norm()).fold(0.0, f64::max));
        }
    }
    (big[3] * big[3] + 3.0 * big[2] * big[2] + 3.0 * big[1] * big[1] + big[0] * big[0]).sqrt()
}
