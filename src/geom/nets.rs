//! Bézier nets of a polynomial patch's derivatives, cut to part of it and raised in degree: their
//! largest points bound the derivatives there (the convex hull property).

use crate::{geom::Bezier, math::Vec3};

/// A tensor Bézier net cut to `[s.0, s.1] × [t.0, t.1]` of its unit square (de Casteljau).
pub(crate) fn cut(
    rows: usize,
    cols: usize,
    net: &[Vec3],
    s: (f64, f64),
    t: (f64, f64),
) -> Vec<Vec3> {
    if rows == 0 || cols == 0 {
        return Vec::new();
    }
    let mut out = net[..rows * cols].to_vec();
    for r in 0..rows {
        cut_line(&mut out, r * cols, 1, cols, t);
    }
    for c in 0..cols {
        cut_line(&mut out, c, cols, rows, s);
    }
    out
}

/// The `n` control points of a line of `net`, from `at` on and `step` apart, of the polynomial over
/// `[a, b]` of its parameter: cut at `b` and what is left at `a/b`, each by de Casteljau's corner cuts.
fn cut_line(net: &mut [Vec3], at: usize, step: usize, n: usize, (a, b): (f64, f64)) {
    let k = |i: usize| at + i * step;
    for level in 1..n {
        for i in (level..n).rev() {
            net[k(i)] = net[k(i - 1)] * (1.0 - b) + net[k(i)] * b;
        }
    }
    if b > 0.0 {
        let x = a / b;
        for level in 1..n {
            for i in 0..n - level {
                net[k(i)] = net[k(i)] * (1.0 - x) + net[k(i + 1)] * x;
            }
        }
    }
}

/// The net of `∂ᵢ_u ∂ⱼ_v` of a polynomial patch, per unit of the surface's parameters: its steps
/// scaled by the degree over the patch's side, `i` times across u and `j` times across v.
pub(crate) fn partial(b: &Bezier, i: usize, j: usize) -> (usize, usize, Vec<Vec3>) {
    let (mut rows, mut cols) = b.shape();
    let mut net: Vec<Vec3> = b
        .points()
        .iter()
        .map(|q| Vec3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]))
        .collect();
    let (lu, lv) = (b.hi.x - b.lo.x, b.hi.y - b.lo.y);
    for _ in 0..i {
        if rows < 2 {
            return (0, 0, Vec::new());
        }
        let f = (rows - 1) as f64 / lu;
        net = (0..rows - 1)
            .flat_map(|r| (0..cols).map(move |c| (r, c)))
            .map(|(r, c)| (net[(r + 1) * cols + c] - net[r * cols + c]) * f)
            .collect();
        rows -= 1;
    }
    for _ in 0..j {
        if cols < 2 {
            return (0, 0, Vec::new());
        }
        let f = (cols - 1) as f64 / lv;
        net = (0..rows)
            .flat_map(|r| (0..cols - 1).map(move |c| (r, c)))
            .map(|(r, c)| (net[r * cols + c + 1] - net[r * cols + c]) * f)
            .collect();
        cols -= 1;
    }
    (rows, cols, net)
}

/// A tensor Bézier net at `(s, t)` of its unit square (de Casteljau).
pub(crate) fn at(rows: usize, cols: usize, net: &[Vec3], s: f64, t: f64) -> Vec3 {
    if rows == 0 || cols == 0 {
        return Vec3::ZERO;
    }
    let reduce = |mut level: Vec<Vec3>, x: f64| {
        while level.len() > 1 {
            level = level
                .windows(2)
                .map(|p| p[0] * (1.0 - x) + p[1] * x)
                .collect();
        }
        level[0]
    };
    let along: Vec<Vec3> = (0..rows)
        .map(|r| reduce(net[r * cols..(r + 1) * cols].to_vec(), t))
        .collect();
    reduce(along, s)
}

/// A tensor Bézier net raised in degree to `rows × cols` points.
pub(crate) fn elevate(
    rows: usize,
    cols: usize,
    net: &[Vec3],
    to_rows: usize,
    to_cols: usize,
) -> Vec<Vec3> {
    let raise = |line: &[Vec3]| -> Vec<Vec3> {
        let m = line.len();
        (0..=m)
            .map(|k| {
                let f = k as f64 / m as f64;
                let lo = if k > 0 { line[k - 1] * f } else { Vec3::ZERO };
                let hi = if k < m {
                    line[k] * (1.0 - f)
                } else {
                    Vec3::ZERO
                };
                lo + hi
            })
            .collect()
    };
    let (mut r, mut c, mut out) = (rows, cols, net.to_vec());
    while c < to_cols {
        out = (0..r)
            .flat_map(|i| raise(&out[i * c..(i + 1) * c]))
            .collect();
        c += 1;
    }
    while r < to_rows {
        let columns: Vec<Vec<Vec3>> = (0..c)
            .map(|j| raise(&(0..r).map(|i| out[i * c + j]).collect::<Vec<_>>()))
            .collect();
        r += 1;
        out = (0..r)
            .flat_map(|i| columns.iter().map(move |col| col[i]))
            .collect();
    }
    out
}
