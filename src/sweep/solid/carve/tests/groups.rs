//! Things told apart by number, joined two at a time into groups (Tarjan, "Efficiency of a good but
//! not linear set union algorithm", Journal of the ACM 22(2), 1975).

use crate::hash::HashMap;

/// The groups `0..n` fall into as pairs of them are joined. Each group goes by one of its members.
pub(super) struct Groups {
    /// Of each member, itself where its group goes by it, else one nearer to the one it goes by.
    toward: Vec<usize>,
}

impl Groups {
    /// Each of `0..n` by itself.
    pub(super) fn apart(n: usize) -> Groups {
        Groups {
            toward: (0..n).collect(),
        }
    }

    /// The member the group of `i` goes by.
    pub(super) fn of(&mut self, i: usize) -> usize {
        let next = self.toward[i];
        if next == i {
            return i;
        }
        let name = std::iter::successors(Some(next), |&k| Some(self.toward[k]))
            .find(|&k| self.toward[k] == k)
            .unwrap_or(next);
        // All passed on the way go straight there from now on.
        let mut k = i;
        while k != name {
            k = std::mem::replace(&mut self.toward[k], name);
        }
        name
    }

    /// Joins the group of `i` to that of `j`, whose name the two then go by.
    pub(super) fn join(&mut self, i: usize, j: usize) {
        let (from, to) = (self.of(i), self.of(j));
        self.toward[from] = to;
    }

    /// The members of each group among `some`, by its name, in the order of `some`.
    pub(super) fn members(
        &mut self,
        some: impl IntoIterator<Item = usize>,
    ) -> HashMap<usize, Vec<usize>> {
        let mut out = HashMap::default();
        for i in some {
            out.entry(self.of(i)).or_insert_with(Vec::new).push(i);
        }
        out
    }
}
