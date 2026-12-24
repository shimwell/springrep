//! Where the sides of the rooms about a grazing set's near misses stand, and the line along which the
//! chart about a pole meets itself, once the wall's curves are known.
//!
//! A room ([`Room`]) is as large as its charts are good for, which tells nothing of the wall. Its
//! sides are edges of the solid only because the chart changes there, and a crease, along which the
//! grazing set crosses itself, is parted wherever one of its two contacts crosses a side. A crease
//! ends at a swallowtail, where its two contacts run into one, and grows from there with the square of
//! how far they are apart: so a side a little way from the tip, in the instants and the places of the
//! face, parts a piece off the crease that is shorter by far.
//!
//! Any smaller rectangle about the near miss, here its pole, serves as well. So the curves are followed
//! with the rooms as they are, and each room is then given the sides that keep the farthest off all of:
//!
//! - the pole;
//! - the ends of the wall's curves, those aside that only a side makes;
//! - the other contact of a crease, where the one crosses a side: the crease would be parted twice
//!   beside there;
//! - the room's own corners, where a curve crosses a side: a short piece of the side would be left.
//!
//! How far is told in shares of the room's half sides, along whichever of the two is the more: so the
//! room as it was made has its sides at one from the pole. Between an end and the pole, or between two
//! ends, a side stands the farthest off both in the middle, and with none beyond, where it was: those
//! are the places tried. Of the rectangles that keep equally far the largest is taken.
//!
//! The chart about a true pole of a torus with no other meets itself across from the pole, along a line
//! of one place `x` ([`Room::wraps`]). Any will do: it is given the one that keeps, in `x`, the farthest
//! off the pole, the ends of the curves, the other contact of a crease it crosses, and the sides of the
//! rooms, and that lies in no room. Those tried are midway between two neighbors of all these.
//!
//! The curves are read by their nodes and the chords between, which is near enough to choose by; and
//! whatever is chosen, the curves are followed again from there, and held to the same as before.

use super::walk::{Con, Net, Sys};
use crate::{
    math::{Point3, Vec2},
    numeric::jet::Jet3,
    sweep::solid::{
        moving,
        trim::sheets::{ExactSheet, Room, SheetMap},
    },
};

/// A room whose sides are moved in: the pole, the half sides it was made with, and the shares of these
/// its sides now stand at, for each of its two coordinates the lesser side's first.
#[derive(Clone)]
struct Rim {
    at: Vec2,
    half: Vec2,
    period: Option<f64>,
    shares: [[f64; 2]; 2],
}

impl Rim {
    fn of(r: &Room) -> Rim {
        Rim {
            at: r.lo.lerp(r.hi, 0.5),
            half: (r.hi - r.lo) * 0.5,
            period: r.period,
            shares: [[1.0; 2]; 2],
        }
    }

    fn room(&self) -> Room {
        let [t, x] = self.shares;
        Room {
            lo: self.at - Vec2::new(t[0] * self.half.x, x[0] * self.half.y),
            hi: self.at + Vec2::new(t[1] * self.half.x, x[1] * self.half.y),
            period: self.period,
            tile: false,
        }
    }

    /// The instant and the place `q` from the pole, in half sides, the place by the period nearest `to`.
    fn local(&self, q: Vec2, to: f64) -> [f64; 2] {
        let x = (q.y - self.at.y) / self.half.y;
        let up = (self.period).map_or(0.0, |p| p / self.half.y);
        let turns = if up > 0.0 {
            ((to - x) / up).round()
        } else {
            0.0
        };
        [(q.x - self.at.x) / self.half.x, x + turns * up]
    }

    /// How far `q` stands from its sides.
    fn off(&self, q: Vec2) -> f64 {
        let u = self.local(q, 0.0);
        let past = |k: usize| (-self.shares[k][0] - u[k]).max(u[k] - self.shares[k][1]);
        past(0).max(past(1)).abs()
    }

    /// Where the way from `a` to `b` crosses its sides: how far along, and how far from its nearest
    /// corner.
    fn crossed(&self, a: Vec2, b: Vec2) -> impl Iterator<Item = (f64, f64)> + '_ {
        let u = self.local(a, 0.0);
        let v = self.local(b, u[1]);
        (0..4).filter_map(move |i| {
            let (k, more) = (i / 2, i % 2);
            let side = self.shares[k][more] * if more == 1 { 1.0 } else { -1.0 };
            let (from, to) = (u[k] - side, v[k] - side);
            if (from > 0.0) == (to > 0.0) {
                return None;
            }
            let t = from / (from - to);
            let j = 1 - k;
            let on = u[j] + t * (v[j] - u[j]);
            let corner = (on + self.shares[j][0]).min(self.shares[j][1] - on);
            (corner >= 0.0).then_some((t, corner))
        })
    }

    fn area(&self) -> f64 {
        self.shares.iter().map(|s| s[0] + s[1]).product()
    }
}

/// The wall's curves over one face's instants and places.
struct Drawn {
    /// Where curves end other than at a room's side.
    ends: Vec<Vec2>,
    /// Each curve's contacts on the face, one after another.
    ways: Vec<Vec<Vec<Vec2>>>,
}

impl Drawn {
    /// How far the sides of `rims` keep off all they should; no more than told where that is under
    /// `least`.
    fn clear(&self, rims: &[Rim], least: f64) -> f64 {
        let off = |q: Vec2| rims.iter().map(|r| r.off(q)).fold(f64::INFINITY, f64::min);
        let poles = rims.iter().flat_map(|r| r.shares.into_iter().flatten());
        let mut far = poles.fold(f64::INFINITY, f64::min);
        for &q in &self.ends {
            far = far.min(off(q));
        }
        for contacts in &self.ways {
            if far < least {
                break;
            }
            for (i, way) in contacts.iter().enumerate() {
                for (k, w) in way.windows(2).enumerate() {
                    for (t, corner) in rims.iter().flat_map(|r| r.crossed(w[0], w[1])) {
                        far = far.min(corner);
                        for (_, o) in contacts.iter().enumerate().filter(|o| o.0 != i) {
                            far = far.min(off(o[k].lerp(o[k + 1], t)));
                        }
                    }
                }
            }
        }
        far
    }

    /// How far the line of places `at` keeps, round the face by `period`, off the places `off`, the ends
    /// of the curves, and a crease's other contact where the one crosses it.
    fn clear_of(&self, at: f64, period: f64, off: &[f64]) -> f64 {
        let to = |x: f64| x - at - period * ((x - at) / period).round();
        let places = off.iter().copied().chain(self.ends.iter().map(|q| q.y));
        let mut far = places.map(|x| to(x).abs()).fold(f64::INFINITY, f64::min);
        for contacts in &self.ways {
            for (i, way) in contacts.iter().enumerate() {
                for (k, w) in way.windows(2).enumerate() {
                    let (a, b) = (to(w[0].y), to(w[1].y));
                    // One that goes over the line, and not over the one across from it.
                    if (a > 0.0) == (b > 0.0) || (a - b).abs() > 0.5 * period {
                        continue;
                    }
                    for (_, o) in contacts.iter().enumerate().filter(|o| o.0 != i) {
                        far = far.min(to(o[k].lerp(o[k + 1], a / (a - b)).y).abs());
                    }
                }
            }
        }
        far
    }

    /// Where the line along which a chart about the pole `pole` meets itself round the face keeps the
    /// farthest off all it should, the other rooms among them: midway between two of those.
    fn seam(&self, pole: f64, period: f64, rooms: &[Room]) -> f64 {
        let mut off = vec![pole];
        off.extend(rooms.iter().flat_map(|r| [r.lo.y, r.hi.y]));
        // From the pole on, once round.
        let past = |x: f64| (x - pole).rem_euclid(period);
        let mut at: Vec<f64> = (off.iter().copied())
            .chain(self.ends.iter().map(|q| q.y))
            .map(past)
            .collect();
        at.push(period);
        at.sort_by(f64::total_cmp);
        let inside = |x: f64| {
            let holds = |r: &Room| past(x) > past(r.lo.y) && past(x) < past(r.hi.y);
            rooms.iter().any(holds)
        };
        (at.windows(2).map(|w| pole + 0.5 * (w[0] + w[1])))
            .filter(|&x| !inside(x))
            .map(|x| (self.clear_of(x, period, &off), x))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map_or(pole + 0.5 * period, |x| x.1)
    }

    /// The places tried for each of `rim`'s sides, as shares of its half sides.
    fn places(&self, rim: &Rim) -> [Vec<f64>; 4] {
        // One farther than this leaves every place of a side nearer the pole than itself.
        let near: Vec<[f64; 2]> = (self.ends.iter())
            .map(|&q| rim.local(q, 0.0))
            .filter(|u| u[0].abs().max(u[1].abs()) < 2.0)
            .collect();
        std::array::from_fn(|i| {
            let (k, way) = (i / 2, if i % 2 == 1 { 1.0 } else { -1.0 });
            let mut at: Vec<f64> = near.iter().map(|u| way * u[k]).collect();
            at.retain(|&u| u > 0.0);
            at.push(0.0);
            at.sort_by(f64::total_cmp);
            let mut to: Vec<f64> = at.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
            to.retain(|&u| 0.0 < u && u < 1.0);
            to.push(1.0);
            to.dedup();
            to
        })
    }

    /// Moves the sides of `rims[k]` to where they keep the farthest off, the others as they stand.
    fn place(&self, rims: &mut [Rim], k: usize) {
        let [a, b, c, d] = self.places(&rims[k]);
        let mut best: Option<(f64, f64, Rim)> = None;
        for &a in &a {
            for &b in &b {
                for &c in &c {
                    for &d in &d {
                        rims[k].shares = [[a, b], [c, d]];
                        let least = best.as_ref().map_or(0.0, |b| b.0);
                        let (far, area) = (self.clear(rims, least), rims[k].area());
                        if best.as_ref().is_none_or(|b| (far, area) > (b.0, b.1)) {
                            best = Some((far, area, rims[k].clone()));
                        }
                    }
                }
            }
        }
        if let Some((.., rim)) = best {
            rims[k] = rim;
        }
    }
}

impl Net<'_> {
    /// The sheets, the rooms about their poles as the curves followed ask for: see the module's words.
    /// `None` where they are so already.
    pub(super) fn roomed(&self) -> Option<Vec<ExactSheet>> {
        let mut sheets = self.sheets.clone();
        let mut moved = false;
        for f in 0..self.faces.len() {
            let of_face = |s: usize| self.face_of(s) == Some(f);
            let of = (0..sheets.len()).filter(|&s| of_face(s));
            let Some(rooms) = of.filter_map(|s| self.over(s)).map(|o| &o.rooms).next() else {
                continue;
            };
            let drawn = self.over_face(f);
            let mut rims: Vec<Rim> = rooms.iter().filter(|r| !r.tile).map(Rim::of).collect();
            for k in 0..rims.len() {
                drawn.place(&mut rims, k);
            }
            // The tiles come first, as they were made.
            let mut made: Vec<Room> = rooms.iter().filter(|r| r.tile).copied().collect();
            let first = made.len();
            made.extend(rims.iter().map(Rim::room));
            let (tiles, left) = made.split_at_mut(first);
            for (k, tile) in tiles.iter_mut().enumerate().filter(|x| x.1.wraps()) {
                let own = |s: usize| of_face(s) && self.over(s).is_some_and(|o| o.room == Some(k));
                let pole = (0..sheets.len()).filter(|&s| own(s));
                let pole = pole.filter_map(|s| Some(self.sheets[s].round()?.0.at().y));
                if let (Some(pole), Some(p)) = (pole.last(), tile.period) {
                    tile.hi.y = drawn.seam(pole, p, left);
                    tile.lo.y = tile.hi.y - p;
                }
            }
            let stays = |(a, b): (&Room, &Room)| (a.lo, a.hi) == (b.lo, b.hi);
            if made.iter().zip(rooms.iter()).all(stays) {
                continue;
            }
            moved = true;
            let rooms: std::sync::Arc<[Room]> = made.into();
            for (_, sh) in sheets.iter_mut().enumerate().filter(|(s, _)| of_face(*s)) {
                if let SheetMap::Graze { over: Some(o), .. } = &mut sh.map {
                    o.rooms = rooms.clone();
                }
            }
        }
        moved.then_some(sheets)
    }

    /// The curves followed, but for the rooms' sides, over the instants and the places of the face `f`.
    fn over_face(&self, f: usize) -> Drawn {
        let side = |sys: Sys| matches!(sys, Sys::On(_, Con::Cut(..)));
        let mut parted = vec![false; self.corners.len()];
        for v in (self.curves.iter().filter(|c| side(c.sys))).flat_map(|c| c.ends) {
            parted[v] = true;
        }
        let (mut ends, mut ways) = (Vec::new(), Vec::new());
        for c in self.curves.iter().filter(|c| !side(c.sys)) {
            let on: Vec<usize> = (self.sheets_of(c.sys).iter().enumerate())
                .filter(|&(_, &s)| self.face_of(s) == Some(f) && self.over(s).is_some())
                .map(|x| x.0)
                .collect();
            if on.is_empty() {
                continue;
            }
            let places = |z| -> Option<Vec<Vec2>> {
                let contacts = self.contacts(c.sys, z)?;
                (on.iter())
                    .map(|&i| {
                        let y = Jet3::constant(contacts[i].y - Point3::ZERO);
                        let x = moving::place(&self.faces[f].surface, y)?;
                        Some(Vec2::new(contacts[i].tau, x.value()))
                    })
                    .collect()
            };
            let at: Vec<Vec<Vec2>> = c.nodes.iter().filter_map(places).collect();
            for (v, at) in [(c.ends[0], at.first()), (c.ends[1], at.last())] {
                if !parted[v] {
                    ends.extend(at.into_iter().flatten());
                }
            }
            ways.push(
                (0..on.len())
                    .map(|i| at.iter().map(|p| p[i]).collect())
                    .collect(),
            );
        }
        Drawn { ends, ways }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A room about `(0.5, 1)`, half as long in the instants as in the places.
    fn room() -> Room {
        Room {
            lo: Vec2::new(0.4, 0.8),
            hi: Vec2::new(0.6, 1.2),
            period: Some(std::f64::consts::TAU),
            tile: false,
        }
    }

    fn placed(drawn: &Drawn) -> (Rim, f64) {
        let mut rims = [Rim::of(&room())];
        drawn.place(&mut rims, 0);
        let far = drawn.clear(&rims, 0.0);
        let [rim] = rims;
        (rim, far)
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-12, "{a} and {b}");
    }

    // A crease whose tip lies four fifths of the way from the pole to a side, a turn on: the side moves
    // to halfway, and the others, which nothing is near, stay.
    #[test]
    fn a_side_stands_midway_between_the_pole_and_a_tip() {
        let turn = std::f64::consts::TAU;
        let tip = Vec2::new(0.5, 1.16 + turn);
        let ways = [-0.6, 0.6].map(|d| vec![tip, tip + Vec2::new(0.0, d)]);
        let drawn = Drawn {
            ends: vec![tip],
            ways: vec![ways.to_vec()],
        };
        let (rim, far) = placed(&drawn);
        assert_eq!(rim.shares[0], [1.0; 2]);
        near(rim.shares[1][0], 1.0);
        near(rim.shares[1][1], 0.4);
        near(far, 0.4);
        near(rim.room().hi.y, 1.08);
        near(rim.room().lo.y, 0.8);
        // As it was made, the side is a fifth from the tip.
        near(drawn.clear(&[Rim::of(&room())], 0.0), 0.2);
    }

    // An end twice as far out as a side, or farther, is no nearer any side than the pole is.
    #[test]
    fn a_room_nothing_comes_near_stays() {
        let drawn = Drawn {
            ends: vec![Vec2::new(0.7, 1.0), Vec2::new(0.5, 3.0)],
            ways: vec![],
        };
        let (rim, far) = placed(&drawn);
        assert_eq!(rim.shares, [[1.0; 2]; 2]);
        near(far, 1.0);
    }

    // The one contact comes to a side as the other comes to the one across, or to a corner.
    #[test]
    fn both_contacts_and_the_corners_are_told() {
        let rims = [Rim::of(&room())];
        let way = |a: (f64, f64), b: (f64, f64)| vec![Vec2::new(a.0, a.1), Vec2::new(b.0, b.1)];
        // Midway the first is on the side at 0.6 and the second a tenth of a half side inside that at 0.4.
        let both = Drawn {
            ends: vec![],
            ways: vec![vec![
                way((0.55, 1.0), (0.65, 1.0)),
                way((0.41, 1.0), (0.41, 1.0)),
            ]],
        };
        near(both.clear(&rims, 0.0), 0.1);
        // Over the side at 0.6, a quarter of a half side from the corner.
        let corner = Drawn {
            ends: vec![],
            ways: vec![vec![way((0.55, 1.15), (0.65, 1.15))]],
        };
        near(corner.clear(&rims, 0.0), 0.25);
    }

    // Round the face from a pole at 1, with an end at 2 and one at 5: midway between those is the widest,
    // unless a room lies there or a crease crosses there with its other contact beside.
    #[test]
    fn a_chart_meets_itself_midway_in_the_widest_gap() {
        let turn = std::f64::consts::TAU;
        let mut drawn = Drawn {
            ends: vec![Vec2::new(0.5, 2.0), Vec2::new(0.1, 5.0 - turn)],
            ways: vec![],
        };
        near(drawn.seam(1.0, turn, &[]), 3.5);
        let over = Room {
            lo: Vec2::new(0.4, 2.5),
            hi: Vec2::new(0.6, 4.5),
            period: Some(turn),
            tile: false,
        };
        near(drawn.seam(1.0, turn, &[over]), 3.0 + 0.5 * turn);
        // The one contact on the line where the other is a tenth past it.
        let way = |a: f64, b: f64| vec![Vec2::new(0.2, a), Vec2::new(0.3, b)];
        drawn.ways = vec![vec![way(3.4, 3.6), way(3.6, 3.6)]];
        near(drawn.clear_of(3.5, turn, &[]), 0.1);
        near(drawn.seam(1.0, turn, &[]), 3.0 + 0.5 * turn);
    }
}
