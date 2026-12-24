//! What the fits of the wall's patches share: the cubic B-spline basis and the banded normal
//! equations.

use std::ops::{Div, Mul, Sub};

use crate::{geom::basis_derivatives, hash::HashMap, math::Vec2};

/// The uniform clamped cubic B-spline basis of `spans + 3` functions over `[0, 1]` at `x`, by the
/// span's place `t = x·spans`: the first function that is not zero there, and of the four that are
/// not, the values, then their first and second derivatives in `t`.
pub(super) fn basis(spans: usize, x: f64) -> (usize, [[f64; 4]; 4]) {
    let t = x.clamp(0.0, 1.0) * spans as f64;
    let first = (t as usize).min(spans - 1);
    // The knots the span's functions stand on, three before it and three after.
    let knots: [f64; 8] = std::array::from_fn(|k| (first + k).saturating_sub(3).min(spans) as f64);
    (first, basis_derivatives::<4>(3, &knots, 3, t, 2))
}

/// The basis functions of two parameters that are not zero at a place, `rows` those of the first and
/// `cols` those of the second, `n` in all along the second: each one's number and its value.
pub(super) fn products(
    (i, rows): (usize, &[f64; 4]),
    (j, cols): (usize, &[f64; 4]),
    n: usize,
) -> [(usize, f64); 16] {
    std::array::from_fn(|k| ((i + k / 4) * n + j + k % 4, rows[k / 4] * cols[k % 4]))
}

/// A symmetric matrix that is zero off a band about its diagonal, by the lower half's rows.
pub(super) struct Band {
    width: usize,
    /// Of row `k`, the columns from `k − width`, or from the first, to `k`.
    rows: Vec<Vec<f64>>,
}

impl Band {
    pub(super) fn zero(size: usize, width: usize) -> Band {
        let rows = (0..size).map(|k| vec![0.0; k.min(width) + 1]).collect();
        Band { width, rows }
    }

    /// The first column row `k` holds.
    fn first(&self, k: usize) -> usize {
        k.saturating_sub(self.width)
    }

    /// Adds `v` to the entry of row `r` and column `c`, and so to the one across the diagonal.
    pub(super) fn add(&mut self, r: usize, c: usize, v: f64) {
        let row = r.max(c);
        let at = r.min(c) - self.first(row);
        self.rows[row][at] += v;
    }

    /// Adds the products of a data point's basis values with one another.
    pub(super) fn add_squares(&mut self, own: &[(usize, f64)]) {
        for &(r, a) in own {
            for &(c, b) in own.iter().filter(|x| x.0 <= r) {
                self.add(r, c, a * b);
            }
        }
    }

    /// The solution for `rhs`, by Cholesky's factor in the band's place; `None` where the matrix is
    /// not positive.
    pub(super) fn solve<T>(mut self, mut rhs: Vec<T>) -> Option<Vec<T>>
    where
        T: Copy + Sub<Output = T> + Mul<f64, Output = T> + Div<f64, Output = T>,
    {
        for k in 0..self.rows.len() {
            let start = self.first(k);
            let mut own = std::mem::take(&mut self.rows[k]);
            for c in start..k {
                let from = start.max(self.first(c));
                let above = &self.rows[c][from - self.first(c)..];
                let (pivot, above) = above.split_last()?;
                let dot: f64 = (own[from - start..].iter().zip(above))
                    .map(|(a, b)| a * b)
                    .sum();
                own[c - start] = (own[c - start] - dot) / pivot;
            }
            let (left, before) = own.split_last_mut()?;
            *left -= before.iter().map(|a| a * a).sum::<f64>();
            if *left <= 0.0 {
                return None;
            }
            *left = left.sqrt();
            self.rows[k] = own;
        }
        for (k, row) in self.rows.iter().enumerate() {
            let (pivot, before) = row.split_last()?;
            for (m, &a) in (self.first(k)..k).zip(before) {
                rhs[k] = rhs[k] - rhs[m] * a;
            }
            rhs[k] = rhs[k] / *pivot;
        }
        for (k, row) in self.rows.iter().enumerate().rev() {
            let (pivot, before) = row.split_last()?;
            rhs[k] = rhs[k] / *pivot;
            for (m, &a) in (self.first(k)..k).zip(before) {
                rhs[m] = rhs[m] - rhs[k] * a;
            }
        }
        Some(rhs)
    }
}

/// Places in the plane, by the square of a grid each lies in.
pub(super) struct Grid {
    side: f64,
    squares: HashMap<[i64; 2], Vec<usize>>,
}

impl Grid {
    pub(super) fn of(places: impl IntoIterator<Item = Vec2>, side: f64) -> Grid {
        let mut grid = Grid {
            side,
            squares: HashMap::default(),
        };
        for (k, q) in places.into_iter().enumerate() {
            grid.squares.entry(grid.square(q)).or_default().push(k);
        }
        grid
    }

    fn square(&self, q: Vec2) -> [i64; 2] {
        [q.x, q.y].map(|x| (x / self.side).floor() as i64)
    }

    /// The numbers of the places in the square of `q` and the eight about it.
    pub(super) fn beside(&self, q: Vec2) -> impl Iterator<Item = usize> + '_ {
        let [x, y] = self.square(q);
        (0..9)
            .filter_map(move |k| self.squares.get(&[x + k / 3 - 1, y + k % 3 - 1]))
            .flatten()
            .copied()
    }
}
