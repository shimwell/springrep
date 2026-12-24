//! Truncated Taylor series in three variables to the third order: a function's value and every
//! derivative of it up to the third, carried through arithmetic exactly to rounding (automatic
//! differentiation in forward mode by truncated power series; Griewank and Walther, *Evaluating
//! Derivatives*, 2nd ed., ch. 13). A jet is `Σ c[i,j,k]·xⁱ·yʲ·zᵏ` over `i + j + k ≤ 3`, the
//! variables measured from the point it is taken at.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// How many of Newton's steps on jets bring a value found to rounding, or nearly, to rounding, and
/// every term of a jet with it: one for the value and one for each of the jet's three orders.
pub(crate) const ORDERS: usize = 4;

/// The number of monomials of total degree at most 3 in three variables.
const N: usize = 20;

/// The exponents of each monomial, ordered by total degree.
const POWERS: [[u8; 3]; N] = powers();

const fn powers() -> [[u8; 3]; N] {
    let mut out = [[0u8; 3]; N];
    let mut n = 0;
    let mut d = 0;
    while d <= 3 {
        let mut i = d;
        loop {
            let mut j = d - i;
            loop {
                let k = d - i - j;
                out[n] = [i as u8, j as u8, k as u8];
                n += 1;
                if j == 0 {
                    break;
                }
                j -= 1;
            }
            if i == 0 {
                break;
            }
            i -= 1;
        }
        d += 1;
    }
    out
}

/// The monomial with exponents `p`, where their total is at most 3.
const fn index(p: [u8; 3]) -> Option<usize> {
    let mut n = 0;
    while n < N {
        if POWERS[n][0] == p[0] && POWERS[n][1] == p[1] && POWERS[n][2] == p[2] {
            return Some(n);
        }
        n += 1;
    }
    None
}

/// For each pair of monomials whose product is of degree at most 3, the product's index; `N`
/// where it is past the third order.
const PRODUCT: [[usize; N]; N] = products();

const fn products() -> [[usize; N]; N] {
    let mut out = [[N; N]; N];
    let mut a = 0;
    while a < N {
        let mut b = 0;
        while b < N {
            let p = [
                POWERS[a][0] + POWERS[b][0],
                POWERS[a][1] + POWERS[b][1],
                POWERS[a][2] + POWERS[b][2],
            ];
            if let Some(k) = index(p) {
                out[a][b] = k;
            }
            b += 1;
        }
        a += 1;
    }
    out
}

/// A function of three variables near a point, to the third order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Jet {
    c: [f64; N],
}

impl Jet {
    pub(crate) const fn constant(x: f64) -> Jet {
        let mut c = [0.0; N];
        c[0] = x;
        Jet { c }
    }

    /// Variable `i` (0, 1 or 2), taking `x` at the point.
    pub(crate) const fn var(i: usize, x: f64) -> Jet {
        let mut c = [0.0; N];
        c[0] = x;
        c[1 + i] = 1.0;
        Jet { c }
    }

    /// The value at the point.
    pub(crate) fn value(&self) -> f64 {
        self.c[0]
    }

    /// The partial derivative with orders `p` (each at most 3, their total at most 3) at the point.
    pub(crate) fn d(&self, p: [u8; 3]) -> f64 {
        let k = index(p).expect("a derivative of order at most three");
        let fact = |n: u8| (1..=n).map(f64::from).product::<f64>();
        self.c[k] * fact(p[0]) * fact(p[1]) * fact(p[2])
    }

    /// The first derivatives at the point.
    pub(crate) fn grad(&self) -> [f64; 3] {
        [self.c[1], self.c[2], self.c[3]]
    }

    /// The jet of the derivative along variable `i`, one order lower: its terms of third order are
    /// unknown and left out.
    pub(crate) fn diff(&self, i: usize) -> Jet {
        let mut c = [0.0; N];
        for (k, p) in POWERS.iter().enumerate() {
            if p[i] == 0 {
                continue;
            }
            let mut q = *p;
            q[i] -= 1;
            let j = index(q).expect("a lower monomial");
            c[j] += self.c[k] * f64::from(p[i]);
        }
        Jet { c }
    }

    pub(crate) fn scale(self, s: f64) -> Jet {
        Jet {
            c: self.c.map(|x| x * s),
        }
    }

    /// `f(self)`, where `f`, `f′`, `f″` and `f‴` take the values `d` at the point.
    fn compose(self, d: [f64; 4]) -> Jet {
        let mut h = self;
        h.c[0] = 0.0;
        let h2 = h * h;
        let h3 = h2 * h;
        let mut out = h.scale(d[1]) + h2.scale(d[2] / 2.0) + h3.scale(d[3] / 6.0);
        out.c[0] = d[0];
        out
    }

    pub(crate) fn sin(self) -> Jet {
        let (s, c) = self.c[0].sin_cos();
        self.compose([s, c, -s, -c])
    }

    pub(crate) fn cos(self) -> Jet {
        let (s, c) = self.c[0].sin_cos();
        self.compose([c, -s, -c, s])
    }

    pub(crate) fn sqrt(self) -> Jet {
        let r = self.c[0].sqrt();
        self.compose([
            r,
            0.5 / r,
            -0.25 / (r * self.c[0]),
            0.375 / (r * self.c[0] * self.c[0]),
        ])
    }

    pub(crate) fn recip(self) -> Jet {
        let x = self.c[0];
        let r = 1.0 / x;
        self.compose([r, -r * r, 2.0 * r * r * r, -6.0 * r * r * r * r])
    }

    pub(crate) fn acos(self) -> Jet {
        let x = self.c[0];
        let s = 1.0 - x * x;
        let r = s.sqrt();
        self.compose([
            x.acos(),
            -1.0 / r,
            -x / (s * r),
            -(1.0 + 2.0 * x * x) / (s * s * r),
        ])
    }

    /// The angle of the point `(x, y)`, as [`f64::atan2`] gives it at the point: that angle plus
    /// `atan` of the turn from the point's direction, which is zero there.
    pub(crate) fn atan2(y: Jet, x: Jet) -> Jet {
        let (y0, x0) = (y.c[0], x.c[0]);
        let z = (y * x0 - x * y0) / (x * x0 + y * y0);
        let mut out = z.compose([0.0, 1.0, 0.0, -2.0]);
        out.c[0] = y0.atan2(x0);
        out
    }
}

impl Add for Jet {
    type Output = Jet;
    fn add(self, o: Jet) -> Jet {
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x += y;
        }
        Jet { c }
    }
}

impl Sub for Jet {
    type Output = Jet;
    fn sub(self, o: Jet) -> Jet {
        self + (-o)
    }
}

impl Neg for Jet {
    type Output = Jet;
    fn neg(self) -> Jet {
        self.scale(-1.0)
    }
}

impl Mul for Jet {
    type Output = Jet;
    fn mul(self, o: Jet) -> Jet {
        let mut c = [0.0; N];
        for (&ca, row) in self.c.iter().zip(&PRODUCT) {
            if ca == 0.0 {
                continue;
            }
            for (&cb, &k) in o.c.iter().zip(row) {
                if k < N {
                    c[k] += ca * cb;
                }
            }
        }
        Jet { c }
    }
}

impl Div for Jet {
    type Output = Jet;
    fn div(self, o: Jet) -> Jet {
        Mul::mul(self, o.recip())
    }
}

impl Add<f64> for Jet {
    type Output = Jet;
    fn add(mut self, x: f64) -> Jet {
        self.c[0] += x;
        self
    }
}

impl Mul<f64> for Jet {
    type Output = Jet;
    fn mul(self, s: f64) -> Jet {
        self.scale(s)
    }
}

/// A point or vector whose coordinates are jets.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Jet3 {
    pub x: Jet,
    pub y: Jet,
    pub z: Jet,
}

impl Jet3 {
    pub(crate) const fn new(x: Jet, y: Jet, z: Jet) -> Jet3 {
        Jet3 { x, y, z }
    }

    pub(crate) const fn constant(v: crate::math::Vec3) -> Jet3 {
        Jet3::new(Jet::constant(v.x), Jet::constant(v.y), Jet::constant(v.z))
    }

    /// Adds `v` as many times as `s` says.
    pub(crate) fn add_along(&mut self, v: crate::math::Vec3, s: &Jet) {
        for (own, v) in [(&mut self.x, v.x), (&mut self.y, v.y), (&mut self.z, v.z)] {
            for (own, s) in own.c.iter_mut().zip(&s.c) {
                *own += v * s;
            }
        }
    }

    pub(crate) fn dot(self, o: Jet3) -> Jet {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    pub(crate) fn cross(self, o: Jet3) -> Jet3 {
        Jet3::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    pub(crate) fn scale(self, s: Jet) -> Jet3 {
        Jet3::new(self.x * s, self.y * s, self.z * s)
    }

    pub(crate) fn value(&self) -> crate::math::Vec3 {
        crate::math::Vec3::new(self.x.value(), self.y.value(), self.z.value())
    }

    pub(crate) fn diff(&self, i: usize) -> Jet3 {
        Jet3::new(self.x.diff(i), self.y.diff(i), self.z.diff(i))
    }

    /// The coordinates' first derivatives along variable `i` at the point.
    pub(crate) fn d1(&self, i: usize) -> crate::math::Vec3 {
        crate::math::Vec3::new(self.x.grad()[i], self.y.grad()[i], self.z.grad()[i])
    }

    pub(crate) fn times(self, s: f64) -> Jet3 {
        Jet3::new(self.x * s, self.y * s, self.z * s)
    }
}

impl Add for Jet3 {
    type Output = Jet3;
    fn add(self, o: Jet3) -> Jet3 {
        Jet3::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }
}

impl Sub for Jet3 {
    type Output = Jet3;
    fn sub(self, o: Jet3) -> Jet3 {
        Jet3::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }
}

impl Neg for Jet3 {
    type Output = Jet3;
    fn neg(self) -> Jet3 {
        Jet3::new(-self.x, -self.y, -self.z)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // f(x, y, z) = sin(x)·cos(y)·sqrt(z) / (1 + x·z), against its derivatives in closed form at a
    // point: the value, a first, a second and a third mixed derivative.
    #[test]
    fn a_jet_carries_derivatives_to_the_third_order() {
        let (x0, y0, z0) = (0.3, -0.7, 1.9);
        let (x, y, z) = (Jet::var(0, x0), Jet::var(1, y0), Jet::var(2, z0));
        let f = x.sin() * y.cos() * z.sqrt() / ((x * z) + 1.0);
        let g = |x: f64, y: f64, z: f64| x.sin() * y.cos() * z.sqrt() / (1.0 + x * z);
        assert!((f.value() - g(x0, y0, z0)).abs() < 1e-15);
        // ∂/∂y = −sin x·sin y·√z/(1 + xz).
        let fy = -x0.sin() * y0.sin() * z0.sqrt() / (1.0 + x0 * z0);
        assert!((f.d([0, 1, 0]) - fy).abs() < 1e-14);
        // ∂²/∂y² = −f; ∂³/∂y³ = −∂/∂y.
        assert!((f.d([0, 2, 0]) + g(x0, y0, z0)).abs() < 1e-14);
        assert!((f.d([0, 3, 0]) + fy).abs() < 1e-14);
        // ∂²/∂x∂y = −cos y·√z·d/dx[sin x/(1 + xz)].
        let dsx = (x0.cos() * (1.0 + x0 * z0) - x0.sin() * z0) / (1.0 + x0 * z0).powi(2);
        assert!((f.d([1, 1, 0]) + y0.sin() * z0.sqrt() * dsx).abs() < 1e-14);
        // The derivative jet along y agrees with the jet's own derivatives to the second order.
        let dy = f.diff(1);
        assert!((dy.value() - fy).abs() < 1e-14);
        assert!((dy.d([1, 0, 0]) - f.d([1, 1, 0])).abs() < 1e-14);
        assert!((dy.d([0, 2, 0]) - f.d([0, 3, 0])).abs() < 1e-14);
    }

    // atan2 and acos against their closed-form derivatives: d/dx atan2(y, x) = −y/(x² + y²),
    // d/dy = x/(x² + y²); acos′ = −1/√(1 − x²), acos″ = −x/(1 − x²)^{3/2}.
    #[test]
    fn atan2_and_acos_carry_their_derivatives() {
        // The value is the library's, but a compiler may work out the one it is checked against
        // itself, which on some targets differs in the last place.
        let near = |a: f64, b: f64| (a - b).abs() <= 4.0 * f64::EPSILON * b.abs();
        let (x0, y0) = (-0.4, 1.3);
        let (x, y) = (Jet::var(0, x0), Jet::var(1, y0));
        let a = Jet::atan2(y, x);
        let r2 = x0 * x0 + y0 * y0;
        assert!(near(a.value(), y0.atan2(x0)), "{}", a.value());
        assert!((a.d([1, 0, 0]) + y0 / r2).abs() < 1e-14);
        assert!((a.d([0, 1, 0]) - x0 / r2).abs() < 1e-14);
        // ∂²/∂x² atan2 = 2xy/(x² + y²)²; ∂³/∂x³ = 2y(y² − 3x²)/(x² + y²)³.
        assert!((a.d([2, 0, 0]) - 2.0 * x0 * y0 / (r2 * r2)).abs() < 1e-14);
        let third = 2.0 * y0 * (y0 * y0 - 3.0 * x0 * x0) / (r2 * r2 * r2);
        assert!((a.d([3, 0, 0]) - third).abs() < 1e-13);
        let c = Jet::var(0, 0.3).acos();
        assert!(near(c.value(), 0.3f64.acos()), "{}", c.value());
        assert!((c.d([1, 0, 0]) + 1.0 / (1.0 - 0.09f64).sqrt()).abs() < 1e-14);
        assert!((c.d([2, 0, 0]) + 0.3 / (1.0 - 0.09f64).powf(1.5)).abs() < 1e-14);
    }
}
