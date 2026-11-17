//! Dyads of an undirected network without self-loops.

use std::fmt;

/// An unordered pair of distinct nodes, stored with the smaller id first.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Dyad {
    low: u32,
    high: u32,
}

impl Dyad {
    /// The dyad of nodes `i` and `j` (distinct), in either order.
    ///
    /// # Panics
    ///
    /// In a debug build, if `i == j`: a network has no self-loop. A release
    /// build does not check here; the checked constructors that take dyads
    /// (such as [`CompiledStergm::new`](crate::CompiledStergm::new)) then
    /// refuse it with [`Error::SelfLoop`](crate::Error::SelfLoop).
    pub fn new(i: u32, j: u32) -> Self {
        debug_assert!(i != j, "no loops: Dyad::new({i}, {j})");
        if i < j {
            Self { low: i, high: j }
        } else {
            Self { low: j, high: i }
        }
    }

    /// The smaller node id.
    pub fn low(self) -> u32 {
        self.low
    }

    /// The larger node id.
    pub fn high(self) -> u32 {
        self.high
    }

    /// The two nodes, smaller first.
    pub fn nodes(self) -> (u32, u32) {
        (self.low, self.high)
    }

    /// A 64-bit key, never 0 (`high` > 0): the edge index's key.
    pub(crate) fn key(self) -> u64 {
        u64::from(self.low) | (u64::from(self.high) << 32)
    }
}

impl From<(u32, u32)> for Dyad {
    /// [`Dyad::new`] of the two nodes, which must be distinct.
    ///
    /// # Panics
    ///
    /// As [`Dyad::new`]: in a debug build, if the two nodes are the same.
    fn from((i, j): (u32, u32)) -> Self {
        Self::new(i, j)
    }
}

impl From<Dyad> for (u32, u32) {
    /// The two nodes, smaller first ([`Dyad::nodes`]).
    fn from(dyad: Dyad) -> Self {
        dyad.nodes()
    }
}

impl fmt::Display for Dyad {
    /// `(i, j)`, smaller id first.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}, {})", self.low, self.high)
    }
}
