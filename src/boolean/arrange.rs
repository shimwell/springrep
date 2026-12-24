//! Splitting a face by cuts in its parameter plane: the boundary trims and both directions of every
//! cut form a planar graph, whose regions, traced with the face's material on the left, are the
//! pieces of the face.

use std::f64::consts::TAU;

use super::domain::{Domain, Sampler, Trim, UvMap, direction_angle, polygon_area, wrap_angle};
use crate::hash::{HashMap, HashSet};
use crate::{Error, Result, geom::Surface, math::Vec2};

/// How far apart, in mm along the surface, two parameter-plane images of one vertex may be and
/// still be one node of the graph, or twice the vertex's local tolerance where that is wider: the
/// edges of an imported vertex end anywhere in its sphere. Images of a vertex at different nodes
/// (across a seam) are a period apart.
const NODE_GAP: f64 = 1e-5;

/// The direction a trim leaves its start in, as an exact tangent angle and, to order trims that
/// leave tangentially, the angle of a chord a little way along; and the oriented vector to its far
/// end, which orders trims whose tangents and chords agree to the last bit (two edges of solids
/// a hair apart leaving a shared corner a hair off parallel).
#[derive(Clone, Copy, Debug)]
struct Departure {
    tangent: f64,
    chord: f64,
    far: Vec2,
}

struct Graph<'a> {
    surface: &'a Surface,
    sigma: f64,
    scale: Vec2,
}

impl Graph<'_> {
    fn oriented(&self, d: Vec2) -> Vec2 {
        Vec2::new(self.sigma * d.x * self.scale.x, d.y * self.scale.y)
    }

    /// The departure, its chord reaching `reach` mm along the trim, or the whole trim if shorter;
    /// `node` is where the trim's node is, which its far end is measured from. The chord ends on
    /// the trim's own image ([`Trim::uv_along`]): a trim leaving a seam beside a pole turns about
    /// it by most of a period within a short reach, and the image nearest its start lies a period
    /// off, across the seam, which turns the chord round. Where that image cannot be told, the
    /// chord is taken along the tangent, which then orders the trim alone.
    fn departure(&self, tr: &Trim, reach: f64, node: Vec2) -> Departure {
        let tangent = direction_angle(self.oriented(tr.start_tangent(self.surface)));
        let chord_uv = match tr.map {
            UvMap::Affine { .. } => Some(tr.uv1),
            UvMap::Projected | UvMap::Spline(_) => {
                tr.uv_along(self.surface, tr.param(fraction_at(tr, reach)))
            }
        };
        // Read from the trim's own start where that lies within a node's gap of its node: an end
        // merged into a vertex a hair off it would turn a short chord by the hair.
        let start = Some(tr.uv(self.surface, tr.t0, tr.uv0))
            .filter(|&uv| self.metric(uv, tr.uv0) <= NODE_GAP)
            .unwrap_or(tr.uv0);
        let chord = chord_uv
            .and_then(|uv| direction_angle(self.oriented(uv - start)))
            .or(tangent)
            .unwrap_or(0.0);
        let tangent = tangent.unwrap_or(chord);
        Departure {
            tangent,
            chord,
            far: self.oriented(tr.uv1 - node),
        }
    }

    /// What the trim adds to its loop's signed area, ½∫(u dv − v du) in the oriented plane: by
    /// Gauss–Legendre along the curve with the exact parameter-plane rate. Chords would sag from a
    /// curved trim by more than a sliver between two such trims is wide, and turn its sign. The
    /// rule is applied on halves of the range until halving no longer changes the sum: beside a
    /// pole the angle about it turns half round over a short stretch of the trim, which one rule
    /// over the whole trim does not resolve.
    fn swept_area(&self, tr: &Trim) -> f64 {
        let chord = |a: Vec2, b: Vec2| {
            let (p, q) = (self.oriented(a), self.oriented(b));
            0.5 * (p.x * q.y - p.y * q.x)
        };
        if matches!(tr.map, UvMap::Affine { .. }) || tr.curve.is_none() {
            return chord(tr.uv0, tr.uv1);
        }
        let mut nodes: Vec<(f64, f64)> = crate::numeric::gauss(24).to_vec();
        nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
        // The rule over [a, b], each point's parameters found from the one before, from `hint` at
        // `a`; and the parameters at `b`, which the next piece starts from.
        let rule = |a: f64, b: f64, mut hint: Vec2| -> (f64, Vec2) {
            let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
            let mut sum = 0.0;
            for &(x, w) in &nodes {
                let t = m + h * x;
                let uv = tr.uv(self.surface, t, hint);
                hint = uv;
                let rate = tr.uv_rate_at(self.surface, t, uv);
                let (p, d) = (self.oriented(uv), self.oriented(rate));
                sum += w * (p.x * d.y - p.y * d.x);
            }
            (0.5 * sum * h, tr.uv(self.surface, b, hint))
        };
        fn adapt(
            rule: &dyn Fn(f64, f64, Vec2) -> (f64, Vec2),
            (a, b): (f64, f64),
            hint: Vec2,
            whole: f64,
            depth: usize,
        ) -> (f64, Vec2) {
            let m = 0.5 * (a + b);
            let (left, at_m) = rule(a, m, hint);
            let (right, at_b) = rule(m, b, at_m);
            if depth == 0 || (left + right - whole).abs() <= 1e-13 * (1.0 + whole.abs()) {
                return (left + right, at_b);
            }
            let (left, at_m) = adapt(rule, (a, m), hint, left, depth - 1);
            let (right, at_b) = adapt(rule, (m, b), at_m, right, depth - 1);
            (left + right, at_b)
        }
        let (whole, _) = rule(tr.t0, tr.t1, tr.uv0);
        adapt(&rule, (tr.t0, tr.t1), tr.uv0, whole, 20).0
    }

    fn metric(&self, a: Vec2, b: Vec2) -> f64 {
        (a.x - b.x).abs() * self.scale.x + (a.y - b.y).abs() * self.scale.y
    }

    /// Whether parameters `a` and `b` name the same node of a vertex. Near a fold the two
    /// derivatives nearly line up, so [`Graph::metric`] can put two images far apart even
    /// when they are close in space. Check the ends and the middle first, then bound the
    /// whole path on a spline: the images can belong to distinct sheets.
    ///
    /// Only beside a fold ([`folded`]): by a pole, the images of a point along the pole's circle
    /// are nodes of their own, which the curves into the point come to at angles of their own.
    fn same_node(&self, a: Vec2, b: Vec2, vertex_tol: f64, held_end: bool) -> bool {
        let gap = NODE_GAP.max(2.0 * vertex_tol);
        if self.metric(a, b) <= gap {
            return true;
        }
        let at = |w: Vec2| self.surface.eval(w.x, w.y);
        let (x, y, m) = (at(a), at(b), at(a.lerp(b, 0.5)));
        let s = self.surface;
        x.dist(y) <= gap
            && x.dist(m) <= gap
            && y.dist(m) <= gap
            && folded(s, a)
            && folded(s, b)
            && match s {
                // NODE_GAP absorbs parameter noise, not an excursion
                // between sheets. Use the vertex's own tolerance here.
                Surface::Nurbs(n) => super::fold::within_vertex(n, a, b, vertex_tol),
                // A rim can run beside a seam within tolerance. At an
                // edge the face uses twice, keep the distant images
                // separate unless the spline test above joins them.
                _ => !held_end,
            }
    }
}

/// Whether `s` at `uv` is beside a fold rather than a pole, where its two derivatives come near to
/// spanning no plane: whether they lie nearer parallel (the sine between them) than they are
/// unequal in length (the shorter's length over the longer's). Beside the line along which a swept
/// sheet folds back, they keep their lengths and turn parallel; by a pole one shrinks, square to
/// the other, and at the pole it is rounding, which has no direction to be parallel in.
pub(super) fn folded(s: &Surface, uv: Vec2) -> bool {
    let (_, du, dv) = s.d1(uv.x, uv.y);
    let (lu, lv) = (du.norm(), dv.norm());
    lu.min(lv) > 64.0 * f64::EPSILON * lu.max(lv)
        && du.cross(dv).norm() * lu.max(lv) < lu.min(lv) * lu * lv
}

/// A trim's length along its curve, from a few chords.
fn trim_length(tr: &Trim) -> f64 {
    let n = 16;
    (0..n)
        .map(|k| {
            let (a, b) = (k as f64 / n as f64, (k + 1) as f64 / n as f64);
            tr.point(tr.param(a)).dist(tr.point(tr.param(b)))
        })
        .sum()
}

/// The fraction of the trim at which it is first `reach` mm from its start, or 1 if it never is.
/// Chord angles grow with chord length, so two trims bending alike are compared at exactly equal
/// distances: a fraction from the trim's length alone is off by its parameter's unevenness.
fn fraction_at(tr: &Trim, reach: f64) -> f64 {
    let start = tr.point(tr.t0);
    let away = |f: f64| tr.point(tr.param(f)).dist(start);
    let guess = (reach / trim_length(tr).max(1e-300)).min(1.0);
    let mut hi = guess;
    while away(hi) < reach {
        if hi >= 1.0 {
            return 1.0;
        }
        hi = (2.0 * hi).min(1.0);
    }
    let mut lo = 0.0;
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if away(mid) < reach {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    hi
}

fn signed_angle(a: f64) -> f64 {
    let w = wrap_angle(a);
    if w > TAU / 2.0 { w - TAU } else { w }
}

/// Second-order weight of a departure's bend: it orders departures whose tangents agree, and is
/// too small to reorder any whose tangents differ by more than a few 1e-7 rad.
const BEND: f64 = 1e-7;

/// The clockwise turn from `back` to `c`, in (0, 2π]. Of departures along one tangent, the one
/// bending further counter-clockwise is met first.
fn clockwise_turn(back: Departure, c: Departure) -> f64 {
    let d = wrap_angle(back.tangent - c.tangent);
    // A fitted curve's tangent is good only to its fit, so tangents closer than the trims bend
    // over their chords are a tie that the chords decide.
    let eps = 1e-9_f64.max(bend(back) + bend(c));
    if signed_angle(d).abs() > eps {
        return d - BEND * signed_angle(c.chord - c.tangent);
    }
    let d2 = signed_angle(back.chord - c.chord);
    if d2.abs() <= 1e-13 && signed_angle(d).abs() <= 1e-13 {
        // `c` a hair counter-clockwise of `back` is the last turn, a hair clockwise the first.
        let cross = back.far.x * c.far.y - back.far.y * c.far.x;
        return if cross > 0.0 {
            TAU - BEND * 1e-9
        } else {
            BEND * 1e-9
        };
    }
    if d2.abs() <= 1e-13 {
        // Chords that agree to the last bits, as two that run just past the edge of the surface's
        // domain and both project onto it, say nothing of the order: the tangents decide it.
        return d;
    }
    if d2 > 0.0 { d2 * BEND } else { TAU + d2 * BEND }
}

/// How far a departure's chord turns from its tangent.
fn bend(x: Departure) -> f64 {
    signed_angle(x.chord - x.tangent).abs()
}

/// The clockwise turn from the arrival's chord to `x`'s, both of one reach, in (0, 2π]. The ends
/// of all the trims' chords at one reach lie on one curve round the node, which trims that do
/// not cross meet in the order they leave it: so the chords order trims whose tangents, good only
/// to their fit, do not, as beside a point where the surface's map drops rank, where a fitted
/// cut's tangent is carried far off its chord.
fn chord_turn(back: Departure, x: Departure) -> f64 {
    let d = signed_angle(back.chord - x.chord);
    if d.abs() <= 1e-13 {
        // `x` a hair counter-clockwise of the arrival is the last turn, a hair clockwise the first.
        let cross = back.far.x * x.far.y - back.far.y * x.far.x;
        return if cross > 0.0 { TAU } else { f64::MIN_POSITIVE };
    }
    if d > 0.0 { d } else { TAU + d }
}

/// Which of two departures is met first turning clockwise from the arrival `back`, their turns
/// from it being `ka` and `kb`. Two whose turns are closer than they bend over their chords are
/// ordered by the chords of `ab`, all three taken at one reach.
fn turn_order(
    back: Departure,
    ka: f64,
    kb: f64,
    ab: impl Fn() -> (Departure, Departure),
) -> std::cmp::Ordering {
    let (a, b) = ab();
    if (ka - kb).abs() > 1e-6_f64.max(bend(a) + bend(b)) {
        return ka.total_cmp(&kb);
    }
    let same = |x: f64, y: f64| signed_angle(x - y).abs() <= 1e-13;
    if same(ka, kb) && same(a.tangent, b.tangent) && same(a.chord, b.chord) {
        // Of two leaving along one line to the last bit, the further counter-clockwise is met
        // first turning clockwise.
        let cross = a.far.x * b.far.y - a.far.y * b.far.x;
        return cross.total_cmp(&0.0);
    }
    if (ka - kb).abs() <= bend(a) + bend(b) {
        return chord_turn(back, a).total_cmp(&chord_turn(back, b));
    }
    ka.total_cmp(&kb)
}

/// Whether `b` runs back along `a`: the same piece the other way, between the same images.
fn retraces(a: &Trim, b: &Trim, g: &Graph) -> bool {
    a.piece == b.piece
        && a.forward != b.forward
        && a.v0 == b.v1
        && a.v1 == b.v0
        && g.metric(a.uv0, b.uv1) <= NODE_GAP
        && g.metric(a.uv1, b.uv0) <= NODE_GAP
}

/// `lp` without the spikes in it: trims that run out along a piece and straight back. A boundary
/// tangent to itself at a corner (a circle meeting a line it touches) bounds a sliver no wider than
/// the tolerance between them; once a vertex of the other solid lands in that sliver, the line and
/// the circle up to it are one edge, and the loop runs out along it and back. A piece `held`
/// names is no spike: the face came with an edge there that it uses on both sides, a contact it
/// holds, and its loop runs out along it and back to keep holding it.
fn without_spikes(lp: Vec<Trim>, g: &Graph, held: &dyn Fn(usize) -> bool) -> Vec<Trim> {
    let spike = |a: &Trim, b: &Trim| retraces(a, b, g) && !held(a.piece);
    let mut out: Vec<Trim> = Vec::with_capacity(lp.len());
    for t in lp {
        if out.last().is_some_and(|l| spike(l, &t)) {
            out.pop();
        } else {
            out.push(t);
        }
    }
    while out.len() >= 2 && spike(&out[out.len() - 1], &out[0]) {
        out.pop();
        out.remove(0);
    }
    out
}

/// The pieces of a face with `boundary` loops cut by `cuts` (each given in one direction), each as
/// its loops, outer first. A cut `slit` names may end where nothing else does: a contact, where
/// another solid touches the face along a curve. The face's loop then runs along it and back, or
/// it is a loop of its own inside the face, both ways along it. A boundary piece `held` names is
/// a contact the face already held, which its loop keeps running along and back.
pub(crate) fn split(
    surface: &Surface,
    reversed: bool,
    boundary: Vec<Vec<Trim>>,
    cuts: Vec<Trim>,
    vertex_tol: &dyn Fn(usize) -> f64,
    slit: &dyn Fn(usize) -> bool,
    held: &dyn Fn(usize) -> bool,
) -> Result<Vec<Vec<Vec<Trim>>>> {
    let sampler = Sampler::default();
    split_sampled(
        surface, reversed, boundary, cuts, vertex_tol, slit, held, &sampler,
    )
}

/// The graph's nodes, each a vertex at a place, and the node of each end given in turn: the first
/// node made of the same vertex that `near` holds the end's place near (`near(v, node, end)`), or
/// a new one. Each vertex's nodes are kept apart, in the order made: the first of them `near`
/// holds is the first of all the nodes it holds and that are the vertex's, which is what a search
/// of all the nodes in order finds.
fn node_ids(
    ends: impl Iterator<Item = (usize, Vec2)>,
    near: &dyn Fn(usize, Vec2, Vec2) -> bool,
) -> (Vec<(usize, Vec2)>, Vec<usize>) {
    let mut nodes: Vec<(usize, Vec2)> = Vec::new();
    let mut of_vertex: HashMap<usize, Vec<usize>> = HashMap::default();
    let mut out = Vec::new();
    for (v, uv) in ends {
        let mine = of_vertex.entry(v).or_default();
        match mine.iter().find(|&&i| near(v, nodes[i].1, uv)) {
            Some(&i) => out.push(i),
            None => {
                nodes.push((v, uv));
                mine.push(nodes.len() - 1);
                out.push(nodes.len() - 1);
            }
        }
    }
    (nodes, out)
}

/// As [`split`], the domains it builds built with `sampler`, which the caller builds the pieces'
/// domains with too.
#[allow(clippy::too_many_arguments)]
pub(crate) fn split_sampled(
    surface: &Surface,
    reversed: bool,
    boundary: Vec<Vec<Trim>>,
    cuts: Vec<Trim>,
    vertex_tol: &dyn Fn(usize) -> f64,
    slit: &dyn Fn(usize) -> bool,
    held: &dyn Fn(usize) -> bool,
    sampler: &Sampler,
) -> Result<Vec<Vec<Vec<Trim>>>> {
    if cuts.is_empty() {
        return Ok(vec![boundary]);
    }
    let g = Graph {
        surface,
        sigma: if reversed { -1.0 } else { 1.0 },
        scale: Domain::sampled_scale(surface, &boundary, sampler),
    };
    let boundary: Vec<Vec<Trim>> = boundary
        .into_iter()
        .map(|lp| without_spikes(lp, &g, held))
        .filter(|lp| !lp.is_empty())
        .collect();
    let mut held_ends = HashSet::default();
    let mut hs: Vec<Trim> = Vec::new();
    let mut twin: Vec<Option<usize>> = Vec::new();
    for tr in boundary.into_iter().flatten() {
        if !matches!(surface, Surface::Nurbs(_)) && held(tr.piece) {
            held_ends.extend([tr.v0, tr.v1]);
        }
        hs.push(tr);
        twin.push(None);
    }
    for c in cuts {
        let i = hs.len();
        hs.push(c.reversed());
        hs.push(c);
        twin.push(Some(i + 1));
        twin.push(Some(i));
    }
    let mut alive = vec![true; hs.len()];

    // Nodes: a vertex at one place in the parameter plane, or at one place on the surface.
    let (nodes, ends) = node_ids(
        hs.iter().flat_map(|h| [(h.v0, h.uv0), (h.v1, h.uv1)]),
        &|v, p, uv| g.same_node(p, uv, vertex_tol(v), held_ends.contains(&v)),
    );
    let start: Vec<usize> = ends.iter().step_by(2).copied().collect();
    let end: Vec<usize> = ends.iter().skip(1).step_by(2).copied().collect();

    // A cut that ends where nothing else does bounds no region, unless it is a slit.
    loop {
        let mut degree = vec![0usize; nodes.len()];
        for h in 0..hs.len() {
            if alive[h] {
                degree[start[h]] += 1;
                degree[end[h]] += 1;
            }
        }
        let mut changed = false;
        for h in 0..hs.len() {
            if let Some(t) = twin[h]
                && alive[h]
                && !slit(hs[h].piece)
                && start[h] != end[h]
                && (degree[start[h]] == 2 || degree[end[h]] == 2)
            {
                alive[h] = false;
                alive[t] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }

    let mut out_of: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    for h in 0..hs.len() {
        if alive[h] {
            out_of[start[h]].push(h);
        }
    }
    // Chords compared reach equally far, so departures along one tangent are ordered by how they
    // bend, not by how long they are; a straight trim's chord is the whole of it. Each is
    // measured when a node with more than one way on first asks for it.
    let measured: Vec<std::cell::OnceCell<f64>> =
        hs.iter().map(|_| std::cell::OnceCell::new()).collect();
    let length = |h: usize| {
        *measured[h].get_or_init(|| match hs[h].map {
            UvMap::Projected | UvMap::Spline(_) => trim_length(&hs[h]),
            UvMap::Affine { .. } => f64::INFINITY,
        })
    };
    let next = |h: usize| -> Option<usize> {
        let outs = &out_of[end[h]];
        // A boundary only turns straight back along the edge it came by at a dead end: a cut's
        // other side, or the face's own loop running back down a contact it already holds,
        // which leaves at exactly the arrival's tangent and so would read as the sharpest turn.
        let back = |o: usize| {
            Some(o) == twin[h]
                || (hs[o].piece == hs[h].piece
                    && hs[o].forward != hs[h].forward
                    && start[o] == end[h]
                    && end[o] == start[h])
        };
        let others: Vec<usize> = outs.iter().copied().filter(|&o| !back(o)).collect();
        let pool = if others.is_empty() {
            outs.clone()
        } else {
            others
        };
        // One way on needs no turn read.
        if let [only] = pool[..] {
            return Some(only);
        }
        // Each turn from the arrival is read with chords a twentieth of the shorter of the two
        // trims, so a sliver trim elsewhere at the node cannot shorten them until rounding
        // outweighs how two trims leaving along nearly one tangent part. Turns that come out
        // close are read again with one reach, a twentieth of the shortest of the three.
        let at = nodes[end[h]].1;
        let dep = |t: &Trim, r: f64| g.departure(t, r.min(1e300), at);
        let back_of_h = hs[h].reversed();
        let own: Vec<(usize, f64, f64)> = pool
            .into_iter()
            .map(|c| {
                let r = 0.05 * length(h).min(length(c));
                let dc = dep(&hs[c], r);
                (c, clockwise_turn(dep(&back_of_h, r), dc), bend(dc))
            })
            .collect();
        own.into_iter()
            .min_by(|&(a, ka, ba), &(b, kb, bb)| {
                // A fitted cut's tangent is good only to its fit, so turns closer than the two
                // departures bend over their chords are read again by the chords.
                if (ka - kb).abs() > 1e-6_f64.max(ba + bb) {
                    return ka.total_cmp(&kb);
                }
                // Two turning well away from the arrival are ordered between themselves; the
                // arrival's length has no say in their reach.
                let clear = |k: f64| k > 1e-3 && k < TAU - 1e-3;
                let pair = 0.05 * length(a).min(length(b));
                let r = if clear(ka) && clear(kb) {
                    pair
                } else {
                    pair.min(0.05 * length(h))
                };
                let back_h = dep(&back_of_h, r);
                let (la, lb) = (dep(&hs[a], r), dep(&hs[b], r));
                turn_order(
                    back_h,
                    clockwise_turn(back_h, la),
                    clockwise_turn(back_h, lb),
                    || (la, lb),
                )
            })
            .map(|x| x.0)
    };

    let mut seen = vec![false; hs.len()];
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    for h0 in 0..hs.len() {
        if !alive[h0] || seen[h0] {
            continue;
        }
        let mut cyc = Vec::new();
        let mut h = h0;
        loop {
            if seen[h] {
                if h == h0 {
                    break;
                }
                return Err(Error::Numerical(
                    "face split: a region's boundary does not close".into(),
                ));
            }
            seen[h] = true;
            cyc.push(h);
            h = next(h).ok_or_else(|| {
                Error::Numerical("face split: a boundary ends at a node with no way on".into())
            })?;
        }
        cycles.push(cyc);
    }

    // A loop's area from 16 chords a trim, with its error judged against 8: where that error is
    // a fair share of the area (a sliver between two curved trims, which chords sag across), the
    // exact integral decides the sign instead. Chords follow a curve a hair from a pole, where a
    // fixed rule's points would not.
    let area = |cyc: &[usize]| -> f64 {
        let (mut fine, mut coarse) = (Vec::new(), Vec::new());
        for &h in cyc {
            let n = match hs[h].map {
                UvMap::Affine { .. } => 1,
                UvMap::Projected | UvMap::Spline(_) => 16,
            };
            let pl = hs[h].polyline(surface, n);
            for (k, &p) in pl[..pl.len() - 1].iter().enumerate() {
                fine.push(g.oriented(p));
                if k % 2 == 0 {
                    coarse.push(g.oriented(p));
                }
            }
        }
        let a = polygon_area(&fine);
        if a.abs() > 4.0 * (a - polygon_area(&coarse)).abs() / 3.0 {
            return a;
        }
        cyc.iter().map(|&h| g.swept_area(&hs[h])).sum()
    };
    // A cycle running only along slits and back, each trim's twin in it too, encloses nothing: a
    // slit inside the face, a loop of its own.
    let only_slits = |cyc: &[usize]| {
        cyc.iter()
            .all(|&h| twin[h].is_some_and(|t| cyc.contains(&t)))
    };
    let areas: Vec<f64> = cycles
        .iter()
        .map(|c| if only_slits(c) { 0.0 } else { area(c) })
        .collect();
    let loops_of = |cyc: &[usize]| -> Vec<Trim> { cyc.iter().map(|&h| hs[h].clone()).collect() };
    let outers: Vec<usize> = (0..cycles.len()).filter(|&i| areas[i] > 0.0).collect();
    // Only a hole asks which region holds it.
    let outer_domains: Vec<std::cell::OnceCell<Domain>> =
        outers.iter().map(|_| std::cell::OnceCell::new()).collect();
    let outer_domain = |k: usize| {
        outer_domains[k].get_or_init(|| {
            Domain::sampled(
                surface.clone(),
                reversed,
                vec![loops_of(&cycles[outers[k]])],
                sampler,
            )
        })
    };
    let mut pieces: Vec<Vec<Vec<Trim>>> =
        outers.iter().map(|&i| vec![loops_of(&cycles[i])]).collect();
    for (i, cyc) in cycles.iter().enumerate() {
        if areas[i] > 0.0 {
            continue;
        }
        let first = &hs[cyc[0]];
        let probe = first.mid_uv(surface);
        // A region on the other side of any of the hole's pieces cannot hold it.
        let pieces_of = |c: &[usize]| -> Vec<usize> { c.iter().map(|&h| hs[h].piece).collect() };
        let mine = pieces_of(cyc);
        let host = (0..outers.len())
            .filter(|&k| {
                !pieces_of(&cycles[outers[k]])
                    .iter()
                    .any(|p| mine.contains(p))
            })
            // A region winding past a period holds the probe at one of its images.
            .filter(|&k| outer_domain(k).inside_image(probe).is_some())
            .min_by(|&a, &b| areas[outers[a]].total_cmp(&areas[outers[b]]));
        match host {
            Some(k) => pieces[k].push(loops_of(cyc)),
            None => {
                return Err(Error::Numerical(
                    "face split: a hole lies in no region".into(),
                ));
            }
        }
    }
    Ok(pieces)
}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;
    use std::f64::consts::PI;

    use super::*;

    #[test]
    fn a_rim_and_a_seam_beside_it_keep_separate_nodes() {
        use crate::{
            geom::{Circle, Curve, Extrusion},
            math::{Frame, Vec3},
        };
        let radius = 0.6;
        let wall = Surface::Extrusion(Box::new(Extrusion {
            curve: Curve::Circle(Circle {
                frame: Frame::WORLD,
                radius,
            }),
            dir: Vec3::new(1., 0., 1e-6).unit().unwrap(),
        }));
        let g = Graph {
            surface: &wall,
            sigma: 1.,
            scale: Vec2::new(radius, 1.),
        };
        // At π/2 the rim runs along −x. Going t farther round it
        // and radius·t along the ruling leaves only radius·t²/2
        // of radial separation, about 1.2e−8 mm.
        let a = Vec2::new(PI / 2., 0.);
        let at = |t| Vec2::new(a.x + t, radius * t);
        let tol = crate::tol::LINEAR;
        assert!(g.same_node(a, at(2e-4), tol, false));
        assert!(!g.same_node(a, at(2e-4), tol, true));
        assert!(g.same_node(a, at(1e-6), tol, true));
    }

    #[test]
    fn a_rational_fold_joins_nearby_images_but_not_separate_sheets() {
        use crate::{geom::NurbsSurface, math::Vec3};
        // S = (u/w + v, u²/w, 4e-5 u/w), w = 1 + u/10.
        // At v = -u/w the endpoints agree in x. At t=1e-4
        // the path stays within 3e-8 mm; at t=1e-3 the middle
        // is more than 9e-7 mm away in y alone.
        let mut net = Vec::new();
        let mut weights = Vec::new();
        for (u, square) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
            let w = 1.0 + u / 10.0;
            // Close the patch in v with two more spans, of period 4 in all.
            for (v, z) in [(-1.0, 0.0), (1.0, 0.0), (0.0, 1.0), (-1.0, 0.0)] {
                net.push(Vec3::new(u / w + v, square / w, 4e-5 * u / w + z));
                weights.push(w);
            }
        }
        let knots = (
            vec![-1., -1., -1., 1., 1., 1.],
            vec![-1., -1., 1., 2., 3., 3.],
        );
        let n = NurbsSurface::new((2, 1), knots, (3, 4), net, Some(weights)).unwrap();
        assert_eq!(n.v_period(), Some(4.0));
        let surface = Surface::Nurbs(Box::new(n));
        let g = Graph {
            surface: &surface,
            sigma: 1.0,
            scale: Vec2::new(1.0, 1.0),
        };
        for shift in [0.0, 4.0, -8.0] {
            let at = |u: f64| Vec2::new(u, shift - u / (1.0 + u / 10.0));
            for sign in [-1.0, 1.0] {
                let joined =
                    |t: f64| g.same_node(at(sign * t), at(-sign * t), crate::tol::LINEAR, false);
                assert!(joined(1e-4));
                assert!(!joined(1e-3));
            }
        }
        // Even the midpoint agrees after two full turns.
        assert!(!g.same_node(Vec2::ZERO, Vec2::new(0.0, 8.0), crate::tol::LINEAR, false));
    }

    #[test]
    fn a_rational_path_can_leave_the_vertex_between_the_end_and_the_middle() {
        use crate::{geom::NurbsSurface, math::Vec3};
        // On v=-u the two ends and the middle are at the origin.
        // At the intervening knot the path rises by 2e-6 in y.
        let t = 1e-3;
        let mut net = Vec::new();
        let mut weights = Vec::new();
        for (u, y, w) in [
            (-t, 0.0, 1.0),
            (-0.5 * t, 2e-6, 1.5),
            (0.0, 0.0, 1.0),
            (t, 0.0, 1.0),
        ] {
            for v in [-t, t] {
                net.push(Vec3::new(u + v, y, 0.0));
                weights.push(w);
            }
        }
        let knots = (vec![-t, -t, -0.5 * t, 0.0, t, t], vec![-t, -t, t, t]);
        let n = NurbsSurface::new((1, 1), knots, (4, 2), net, Some(weights)).unwrap();
        let surface = Surface::Nurbs(Box::new(n));
        let g = Graph {
            surface: &surface,
            sigma: 1.0,
            scale: Vec2::new(1.0, 1.0),
        };
        assert!(!g.same_node(
            Vec2::new(-t, t),
            Vec2::new(t, -t),
            crate::tol::LINEAR,
            false
        ));
    }

    #[test]
    fn a_short_excursion_between_sheets_is_not_one_node() {
        use crate::{geom::NurbsSurface, math::Vec3};
        // (u+v, u², 4e-5 u) at (±t, ∓t): the ends are 8e-5 t
        // apart, while the path passes t² below both at its middle.
        let net = [(-1., 1.), (0., -1.), (1., 1.)]
            .into_iter()
            .flat_map(|(u, y)| [-1., 1.].map(|v| Vec3::new(u + v, y, 4e-5 * u)))
            .collect();
        let surface = Surface::Nurbs(Box::new(
            NurbsSurface::new(
                (2, 1),
                (vec![-1., -1., -1., 1., 1., 1.], vec![-1., -1., 1., 1.]),
                (3, 2),
                net,
                None,
            )
            .unwrap(),
        ));
        let g = Graph {
            surface: &surface,
            sigma: 1.,
            scale: Vec2::new(1., 1.),
        };
        let joined = |t: f64| {
            g.same_node(
                Vec2::new(t, -t),
                Vec2::new(-t, t),
                crate::tol::LINEAR,
                false,
            )
        };
        assert!(!joined(1e-3));
        assert!(joined(1e-4));
        // At t=4e-4 the middle is 1.6e-7 below the ends. The
        // derivative along the segment bounds its length by 6.5e-7.
        assert!(!joined(4e-4));
        assert!(g.same_node(Vec2::new(4e-4, -4e-4), Vec2::new(-4e-4, 4e-4), 1e-6, false));
    }

    // Nodes found through each vertex's own list are those a search of every node in order finds:
    // random ends of a few vertices, near when within a random reach of each other.
    #[test]
    fn nodes_by_vertex_are_the_nodes_a_search_of_all_finds() {
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut next = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..200 {
            let n = 1 + (next() * 60.0) as usize;
            let vertices = 1 + (next() * 8.0) as usize;
            let reach = 0.05 + next() * 0.3;
            let ends: Vec<(usize, Vec2)> = (0..n)
                .map(|_| {
                    let v = (next() * vertices as f64) as usize;
                    (v, Vec2::new(next(), next()))
                })
                .collect();
            let near = |_: usize, p: Vec2, q: Vec2| p.dist(q) <= reach;
            let (nodes, ids) = node_ids(ends.iter().copied(), &near);
            let mut want_nodes: Vec<(usize, Vec2)> = Vec::new();
            let mut want = Vec::new();
            for &(v, uv) in &ends {
                match want_nodes
                    .iter()
                    .position(|&(w, p)| w == v && near(v, p, uv))
                {
                    Some(i) => want.push(i),
                    None => {
                        want_nodes.push((v, uv));
                        want.push(want_nodes.len() - 1);
                    }
                }
            }
            assert_eq!(ids, want);
            assert_eq!(nodes.len(), want_nodes.len());
            assert!(nodes.iter().zip(&want_nodes).all(|(a, b)| a.0 == b.0
                && a.1.x.to_bits() == b.1.x.to_bits()
                && a.1.y.to_bits() == b.1.y.to_bits()));
        }
    }

    // A great circle of the unit sphere from (0, −1, 0) to (0, 1, 0) that passes 0.01 rad from the
    // south pole: its longitude turns half round within a few hundredths of its length there. What
    // it adds to a loop's area, ½∫(u dv − v du), is the sum of the chords of 2·10⁵ points read in
    // closed form, u = atan2(y, x) followed round and v = asin z.
    #[test]
    fn a_trim_passing_beside_a_pole_adds_its_area_exactly() {
        use crate::geom::{Circle, Curve, Sphere};
        use crate::math::{Frame, Vec3};
        let eps: f64 = 0.01;
        let surface = Surface::Sphere(Sphere {
            frame: Frame::WORLD,
            radius: 1.0,
        });
        let frame = Frame::new(
            Vec3::ZERO,
            Vec3::new(eps.cos(), 0.0, eps.sin()),
            Vec3::new(eps.sin(), 0.0, -eps.cos()),
        )
        .unwrap();
        let curve = Curve::Circle(Circle { frame, radius: 1.0 });
        let (t0, t1) = (-PI / 2.0, PI / 2.0);
        let lon_lat = |t: f64| {
            let p = curve.eval(t);
            Vec2::new(p.y.atan2(p.x), p.z.clamp(-1.0, 1.0).asin())
        };
        let n = 200_000;
        let mut want = 0.0;
        let mut last = lon_lat(t0);
        for k in 1..=n {
            let mut uv = lon_lat(t0 + (t1 - t0) * k as f64 / n as f64);
            uv.x += ((last.x - uv.x) / TAU).round() * TAU;
            want += 0.5 * (last.x * uv.y - last.y * uv.x);
            last = uv;
        }
        let tr = Trim {
            piece: 0,
            forward: true,
            curve: Some(std::rc::Rc::new(curve.clone())),
            pole: Vec3::ZERO,
            t0,
            t1,
            map: UvMap::Projected,
            uv0: lon_lat(t0),
            uv1: last,
            v0: 0,
            v1: 1,
        };
        let g = Graph {
            surface: &surface,
            sigma: 1.0,
            scale: Vec2::new(1.0, 1.0),
        };
        let got = g.swept_area(&tr);
        assert!((got - want).abs() < 1e-6, "{got} {want}");
    }

    fn order(back: Departure, a: Departure, b: Departure) -> Ordering {
        turn_order(
            back,
            clockwise_turn(back, a),
            clockwise_turn(back, b),
            || (a, b),
        )
    }

    fn dep(tangent: f64, chord: f64) -> Departure {
        Departure {
            tangent,
            chord,
            far: Vec2::ZERO,
        }
    }

    #[test]
    fn near_tangent_departures_are_ordered_by_their_chords() {
        // Arriving from below: a straight cut leaving along -x, and a fitted curve whose tangent
        // is a hair above -x but whose chord bends below it, so it is the first clockwise.
        let back = dep(1.5 * PI, 1.5 * PI);
        let line = dep(PI, PI);
        let curve = dep(PI - 3e-8, PI + 2e-3);
        assert_eq!(order(back, curve, line), Ordering::Less);
        assert_eq!(order(back, line, curve), Ordering::Greater);
        // Tangents apart by more than the bends still decide.
        let apart = dep(PI - 0.1, PI - 0.1 + 2e-3);
        assert_eq!(order(back, apart, line), Ordering::Greater);
        // A curve leaving along the arrival's own line, bending away below it, is met just after
        // it rather than a full turn later.
        let back = dep(0.0, 0.0);
        let along = dep(7e-7, -0.04);
        assert!(clockwise_turn(back, along) < 1e-6);
    }

    #[test]
    fn a_fitted_tangent_off_by_more_than_a_micro_radian_yields_to_its_chord() {
        // A cut leaving a corner tangent to the boundary edge it bends away from (a handle's end
        // touching a body at one point): its fitted tangent lies 1.6e-6 rad on the wrong side of
        // the edge, but its chord bends 9e-3 rad inside the face, so it is met first.
        let back = dep(PI, PI);
        let edge = dep(0.5 * PI, 0.5 * PI);
        let cut = dep(0.5 * PI - 1.6e-6, 0.5 * PI + 9e-3);
        assert_eq!(order(back, cut, edge), Ordering::Less);
        assert_eq!(order(back, edge, cut), Ordering::Greater);
    }

    #[test]
    fn departures_whose_chords_agree_with_the_arrival_s_are_ordered_by_their_tangents() {
        // Each runs along the arrival's chord, bent 0.1 rad either way off its tangent, as two
        // that run just past the edge of the surface's domain both project onto it: a tangent a
        // hair clockwise of the arrival's is met first and a hair counter-clockwise last, each
        // turn within (0, 2π].
        let across = dep(PI, PI);
        for chord in [0.1, -0.1] {
            let back = dep(0.0, chord);
            let (cw, ccw) = (dep(-1e-10, chord), dep(1e-10, chord));
            let (first, last) = (clockwise_turn(back, cw), clockwise_turn(back, ccw));
            assert!(first > 0.0 && first < 1e-9, "{chord}: {first}");
            assert!(last <= TAU && last > TAU - 1e-9, "{chord}: {last}");
            assert_eq!(order(back, cw, across), Ordering::Less);
            assert_eq!(order(back, ccw, across), Ordering::Greater);
        }
    }

    #[test]
    fn a_cut_whose_tangent_is_carried_past_the_arrival_is_ordered_by_its_chord() {
        // Beside a corner where the surface's map nearly drops rank, a fitted cut's tangent is
        // carried round to a hair clockwise of the boundary edge, while its chord leaves well
        // counter-clockwise of that edge, between it and the arrival: it is met first. The tie
        // reaches round past the edge, so the chords are measured from the arrival's own.
        let back = dep(PI, PI);
        let edge = dep(0.5 * PI, 0.5 * PI);
        let cut = dep(0.0662, 2.5354);
        assert_eq!(order(back, cut, edge), Ordering::Less);
        assert_eq!(order(back, edge, cut), Ordering::Greater);
    }
}
