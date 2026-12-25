//! Where two curves pass within a distance of each other, found by bounds on how far apart they
//! are rather than from samples, so that no two places are too close together to tell apart.

use crate::{
    geom::Curve,
    math::{Point3, Vec3},
};

/// A stretch of a curve: its range, its ends, and the farthest it lies from the chord between
/// them.
#[derive(Clone, Copy)]
struct Stretch {
    range: (f64, f64),
    ends: (Point3, Point3),
    sag: f64,
}

impl Stretch {
    fn new(c: &Curve, range: (f64, f64)) -> Stretch {
        let (a, b) = (c.eval(range.0), c.eval(range.1));
        let sag = if matches!(c, Curve::Line(_)) {
            0.0
        } else {
            // Along the chord, how far the curve runs past its ends, and to either side of it, how
            // far the curve strays: each greatest where the curve's coordinate is stationary.
            let along = (b - a).unit().unwrap_or(Vec3::X);
            let side = along.any_perpendicular();
            let most = |dir: Vec3, len: f64| {
                c.extremes(dir, range.0, range.1)
                    .into_iter()
                    .map(|t| (c.eval(t) - a).dot(dir))
                    .fold(0.0, |m: f64, x| m.max(-x).max(x - len))
            };
            Vec3::new(
                most(along, a.dist(b)),
                most(side, 0.0),
                most(along.cross(side), 0.0),
            )
            .norm()
        };
        Stretch {
            range,
            ends: (a, b),
            sag,
        }
    }

    /// The parameter a fraction `f` of the way along.
    fn at(&self, f: f64) -> f64 {
        self.range.0 + (self.range.1 - self.range.0) * f
    }

    /// Whether both ends lie within `reach` of the line through `o`'s.
    fn beside(&self, o: &Stretch, reach: f64) -> bool {
        let (p, along) = (o.ends.0, (o.ends.1 - o.ends.0).unit_or_zero());
        [self.ends.0, self.ends.1]
            .iter()
            .all(|&q| (q - p).cross(along).norm() <= reach && along != Vec3::ZERO)
    }
}

/// A curve's stretches, each halved once however many of the other curve's it is tried against:
/// each with the index of the first of its halves, which follow each other, once it has them.
struct Halved<'a> {
    curve: &'a Curve,
    nodes: Vec<(Stretch, Option<usize>)>,
}

impl<'a> Halved<'a> {
    fn new(curve: &'a Curve, range: (f64, f64)) -> Halved<'a> {
        Halved {
            curve,
            nodes: vec![(Stretch::new(curve, range), None)],
        }
    }

    /// The halves of stretch `i`; `None` where no parameter lies between its ends.
    fn halves(&mut self, i: usize) -> Option<[usize; 2]> {
        let (x, kids) = self.nodes[i];
        let first = match kids {
            Some(k) => k,
            None => {
                let ((a, b), m) = (x.range, x.at(0.5));
                if !(a < m && m < b) {
                    return None;
                }
                let k = self.nodes.len();
                for r in [(a, m), (m, b)] {
                    self.nodes.push((Stretch::new(self.curve, r), None));
                }
                self.nodes[i].1 = Some(k);
                k
            }
        };
        Some([first, first + 1])
    }
}

/// Where a search may go on a curve: the range it keeps to, and whether each end of that is an end
/// of the whole curve, where a place may be, rather than one the search gives up past.
struct Bounds {
    range: (f64, f64),
    ends: (bool, bool),
}

impl Bounds {
    /// `r` and its own length again to either side of it, within `whole`.
    fn about(r: (f64, f64), whole: (f64, f64)) -> Bounds {
        let (a, b) = (2.0 * r.0 - r.1, 2.0 * r.1 - r.0);
        Bounds {
            range: (a.max(whole.0), b.min(whole.1)),
            ends: (a <= whole.0, b >= whole.1),
        }
    }

    /// `t` kept in the range; `None` past an end that is not the curve's.
    fn keep(&self, t: f64) -> Option<f64> {
        let ((a, b), (first, last)) = (self.range, self.ends);
        ((t >= a || first) && (t <= b || last)).then(|| t.clamp(a, b))
    }
}

/// A stretch of each curve on which the two may pass near each other: their ranges, where the
/// chords come nearest, and how near.
struct Near {
    ranges: [(f64, f64); 2],
    at: (f64, f64),
    apart: f64,
}

/// The parameters on `c` and `e` of every place where the two pass nearest each other within
/// `within`, in order along `c`. A place may be given more than once, and places farther apart than
/// `within`, or at an end of a range, may be among them. Two places between which the curves stay
/// within twice `within` of each other are one, so a stretch they run along together gives one or
/// none.
///
/// Two stretches are no nearer than their chords less how far each lies from its chord. Pairs
/// farther apart than `within` by that are dropped, and of the others the stretch farther from its
/// chord is halved, until both lie within a quarter of `within` of their chords. Were there two
/// places on one pair left, the chords would be within 1.5 times `within` of each other at both, so
/// all the way between them, their distance being convex, and the curves within twice `within`: a
/// pair holds one place, and one search from where its chords are nearest finds it. The search is
/// given up where it goes far off the pair, since what lies past it is on another pair. Pairs whose
/// chords lie along one line, each following on from the last, are a stretch the curves run along
/// together, and take one search among them.
pub(super) fn approaches(
    c: &Curve,
    rc: (f64, f64),
    e: &Curve,
    re: (f64, f64),
    within: f64,
) -> Vec<(f64, f64)> {
    // Circles as near as this all the way round, as rims in contact are, run along together.
    if let (Curve::Circle(a), Curve::Circle(b)) = (c, e)
        && a.frame.origin.dist(b.frame.origin)
            + (a.radius - b.radius).abs()
            + a.radius * a.frame.z.cross(b.frame.z).norm()
            <= within
    {
        return Vec::new();
    }
    let (mut on_c, mut on_e) = (Halved::new(c, rc), Halved::new(e, re));
    let (mut single, mut along) = (Vec::new(), Vec::new());
    let mut stack = vec![(0, 0)];
    while let Some((i, j)) = stack.pop() {
        let (x, y) = (on_c.nodes[i].0, on_e.nodes[j].0);
        let (f, g, apart) = nearest(x.ends, y.ends);
        if apart > within + x.sag + y.sag {
            continue;
        }
        if x.sag.max(y.sag) > 0.25 * within {
            let halves = if x.sag >= y.sag {
                on_c.halves(i).map(|h| h.map(|i| (i, j)))
            } else {
                on_e.halves(j).map(|h| h.map(|j| (i, j)))
            };
            if let Some(halves) = halves {
                stack.extend(halves);
                continue;
            }
        }
        let near = Near {
            ranges: [x.range, y.range],
            at: (x.at(f), y.at(g)),
            apart,
        };
        if x.beside(&y, 1.5 * within) && y.beside(&x, 1.5 * within) {
            along.push(near);
        } else {
            single.push(near);
        }
    }
    along.sort_unstable_by(|a, b| a.ranges[0].0.total_cmp(&b.ranges[0].0));
    // The stretches run along together that the next pair may follow on from, and those ended.
    let mut open: Vec<Near> = Vec::new();
    for x in along {
        let touch = |a: (f64, f64), b: (f64, f64)| a.0 <= b.1 && b.0 <= a.1;
        single.extend(open.extract_if(.., |o| o.ranges[0].1 < x.ranges[0].0));
        match open.iter_mut().find(|o| touch(o.ranges[1], x.ranges[1])) {
            Some(o) => {
                for (r, q) in o.ranges.iter_mut().zip(x.ranges) {
                    *r = (r.0.min(q.0), r.1.max(q.1));
                }
                if x.apart < o.apart {
                    (o.at, o.apart) = (x.at, x.apart);
                }
            }
            None => open.push(x),
        }
    }
    single.extend(open);
    let mut found: Vec<(f64, f64)> = single
        .into_iter()
        .filter_map(|n| {
            let [x, y] = n.ranges;
            closest_approach(c, Bounds::about(x, rc), e, Bounds::about(y, re), n.at)
        })
        .collect();
    found.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    found.dedup();
    found
}

/// How far along each of two segments, as fractions of them, the two are nearest, and the distance
/// between them there (Ericson, *Real-Time Collision Detection*, 2005, 5.1.9).
fn nearest((a, b): (Point3, Point3), (p, q): (Point3, Point3)) -> (f64, f64, f64) {
    let (u, v, r) = (b - a, q - p, a - p);
    let (uu, uv, vv, ur, vr) = (u.dot(u), u.dot(v), v.dot(v), u.dot(r), v.dot(r));
    // A segment of no length is its start.
    let over = |n: f64, d: f64| {
        if d > 0.0 {
            (n / d).clamp(0.0, 1.0)
        } else {
            0.0
        }
    };
    let f = over(uv * vr - ur * vv, uu * vv - uv * uv);
    let g = over(uv * f + vr, vv);
    let f = over(uv * g - ur, uu);
    (f, g, (r + u * f - v * g).norm())
}

/// The parameters on `c` and `e` where they pass nearest each other, by Gauss-Newton steps on
/// both from `s` and `t`: `None` where the steps cannot be solved, as on curves running together,
/// or leave `rc` or `re`.
fn closest_approach(
    c: &Curve,
    rc: Bounds,
    e: &Curve,
    re: Bounds,
    (mut s, mut t): (f64, f64),
) -> Option<(f64, f64)> {
    for _ in 0..40 {
        let ((a, da), (b, db)) = (c.d1(s), e.d1(t));
        let r = a - b;
        let (aa, ab, bb) = (da.dot(da), -da.dot(db), db.dot(db));
        let (ds, dt) = crate::numeric::solve2(aa, ab, ab, bb, -da.dot(r), db.dot(r))?;
        let (ns, nt) = (rc.keep(s + ds)?, re.keep(t + dt)?);
        let still =
            (ns - s).abs() <= 1e-15 * (1.0 + s.abs()) && (nt - t).abs() <= 1e-15 * (1.0 + t.abs());
        (s, t) = (ns, nt);
        if still {
            break;
        }
    }
    Some((s, t))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        geom::{BSpline, Circle, Line},
        math::Frame,
    };

    /// Whether some place found lies at each of `want`, on both curves.
    fn finds(c: &Curve, rc: (f64, f64), e: &Curve, re: (f64, f64), want: &[Point3]) {
        let near = |found: Vec<(f64, f64)>, c: &Curve, e: &Curve| {
            for w in want {
                assert!(
                    found
                        .iter()
                        .any(|&(s, t)| c.eval(s).dist(*w) < 2e-5 && e.eval(t).dist(*w) < 2e-5),
                    "{w:?} not among {found:?}"
                );
            }
        };
        near(approaches(c, rc, e, re, 1e-3), c, e);
        near(approaches(e, re, c, rc, 1e-3), e, c);
    }

    /// A circle reaching past a line 1e-5 below it by from a hundredth to half its size crosses it
    /// twice, `√(2rh − h²)` to either side of the middle, wherever that falls along the line.
    #[test]
    fn a_line_near_a_circle_meets_it_twice_however_close_together() {
        let (line, len) = Line::through(Vec3::ZERO, Vec3::X * 1000.0).unwrap();
        for r in [1.0, 10.0] {
            for h in [0.01, 0.1, 0.5 * r] {
                for x in [20.0, 333.3, 500.0, 901.7] {
                    let frame = Frame::new(Vec3::new(x, r - h, 1e-5), Vec3::Z, Vec3::X).unwrap();
                    let circle = Curve::Circle(Circle { frame, radius: r });
                    let w = (2.0 * r * h - h * h).sqrt();
                    let want = [x - w, x + w].map(|x| Vec3::new(x, 0.0, 0.0));
                    let turn = (0.0, std::f64::consts::TAU);
                    finds(&Curve::Line(line.clone()), (0.0, len), &circle, turn, &want);
                }
            }
        }
    }

    /// A spline through points of `10 − (x − 40)²/50`, which it follows exactly, and a line just
    /// under its top.
    #[test]
    fn a_line_near_the_top_of_a_spline_meets_it_twice() {
        let points: Vec<Vec3> = (0..=100)
            .map(|i| Vec3::new(i as f64, 10.0 - (i as f64 - 40.0).powi(2) / 50.0, 1e-5))
            .collect();
        let spline = BSpline::interpolate(&points).unwrap();
        let range = spline.domain();
        for h in [0.01, 0.1, 1.0] {
            let (line, len) = Line::through(
                Vec3::new(0.0, 10.0 - h, 0.0),
                Vec3::new(100.0, 10.0 - h, 0.0),
            )
            .unwrap();
            let w = (50.0 * h).sqrt();
            let want = [40.0 - w, 40.0 + w].map(|x| Vec3::new(x, 10.0 - h, 0.0));
            finds(
                &Curve::BSpline(spline.clone()),
                range,
                &Curve::Line(line),
                (0.0, len),
                &want,
            );
        }
    }
}
