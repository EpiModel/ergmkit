//! Undirected networks without self-loops.
//!
//! [`Network`] keeps its edges in an array (so that a uniform edge is one
//! random index) with an index from dyad to position, and optionally the node
//! degrees. Removal swaps the last edge into the freed position: the order of
//! the array, and so every random edge pick, follows from the network's
//! history. [`Degrees`] is not a network: one degree per node of a network
//! whose edges are not stored, all the change statistics of degree terms need.

mod index;

use crate::{Dyad, Error};
use index::EdgeIndex;
use rand::{Rng, RngExt};

/// An undirected network without self-loops (an edge joins two distinct
/// nodes), on nodes `0..n_nodes`.
#[derive(Clone, Debug)]
pub struct Network {
    n_nodes: u32,
    edges: Vec<Dyad>,
    index: EdgeIndex,
    degrees: Option<Vec<u32>>,
}

impl Network {
    /// A network without edges.
    pub(crate) fn new(n_nodes: u32) -> Self {
        Self::with_capacity(n_nodes, 0)
    }

    /// A network without edges, with room for `capacity` edges.
    pub(crate) fn with_capacity(n_nodes: u32, capacity: usize) -> Self {
        Self {
            n_nodes,
            edges: Vec::with_capacity(capacity),
            index: EdgeIndex::with_capacity(capacity),
            degrees: None,
        }
    }

    /// A network with `edges` (distinct dyads), added in order.
    pub(crate) fn from_edges(n_nodes: u32, edges: impl IntoIterator<Item = Dyad>) -> Self {
        let edges = edges.into_iter();
        let mut network = Self::with_capacity(n_nodes, edges.size_hint().0);
        for dyad in edges {
            network.insert(dyad);
        }
        network
    }

    /// A network with `edges`, checked: nodes below `n_nodes`, no self-loop,
    /// no edge twice.
    ///
    /// # Errors
    ///
    /// [`Error::InvalidNode`] for a node outside the network,
    /// [`Error::SelfLoop`] for a dyad of one node (which only a release build
    /// can make: see [`Dyad::new`]), [`Error::DuplicateEdge`] for an edge given
    /// twice.
    pub(crate) fn checked(
        n_nodes: u32,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<Self, Error> {
        let edges = edges.into_iter();
        let mut network = Self::with_capacity(n_nodes, edges.size_hint().0);
        for dyad in edges {
            if dyad.low() == dyad.high() {
                return Err(Error::SelfLoop(dyad.high()));
            }
            if dyad.high() >= n_nodes {
                return Err(Error::InvalidNode(dyad.high()));
            }
            if network.contains(dyad) {
                return Err(Error::DuplicateEdge(dyad));
            }
            network.insert(dyad);
        }
        Ok(network)
    }

    /// Computes the degrees and keeps them up to date from now on.
    pub(crate) fn track_degrees(&mut self) {
        let mut degrees = vec![0; self.n_nodes as usize];
        for dyad in &self.edges {
            degrees[dyad.low() as usize] += 1;
            degrees[dyad.high() as usize] += 1;
        }
        self.degrees = Some(degrees);
    }

    /// Number of nodes.
    pub fn n_nodes(&self) -> u32 {
        self.n_nodes
    }

    /// Number of edges.
    pub fn n_edges(&self) -> usize {
        self.edges.len()
    }

    /// The edges, in storage order.
    pub fn edges(&self) -> &[Dyad] {
        &self.edges
    }

    /// The degrees, if tracked.
    pub fn degrees(&self) -> Option<&[u32]> {
        self.degrees.as_deref()
    }

    /// Whether `dyad` is an edge.
    pub fn contains(&self, dyad: Dyad) -> bool {
        self.index.get(dyad.key()).is_some()
    }

    /// Adds `dyad`, which must not be an edge.
    pub(crate) fn insert(&mut self, dyad: Dyad) {
        debug_assert!(!self.contains(dyad), "{dyad:?} is already an edge");
        debug_assert!(
            dyad.high() < self.n_nodes,
            "{dyad:?} is outside the network"
        );
        let position = u32::try_from(self.edges.len()).expect("fewer than 2^32 edges");
        self.edges.push(dyad);
        self.index.insert(dyad.key(), position);
        if let Some(degrees) = &mut self.degrees {
            degrees[dyad.low() as usize] += 1;
            degrees[dyad.high() as usize] += 1;
        }
    }

    /// Removes `dyad`; false (and no change) if it is not an edge.
    pub(crate) fn remove(&mut self, dyad: Dyad) -> bool {
        let Some(position) = self.index.remove(dyad.key()) else {
            return false;
        };
        self.edges.swap_remove(position as usize);
        if let Some(&moved) = self.edges.get(position as usize) {
            self.index.set_position(moved.key(), position);
        }
        if let Some(degrees) = &mut self.degrees {
            degrees[dyad.low() as usize] -= 1;
            degrees[dyad.high() as usize] -= 1;
        }
        true
    }

    /// Removes `dyad` if `is_edge`, adds it otherwise.
    pub(crate) fn toggle(&mut self, dyad: Dyad, is_edge: bool) {
        if is_edge {
            self.remove(dyad);
        } else {
            self.insert(dyad);
        }
    }

    /// Removes and returns the first edge of the array, if any.
    pub(crate) fn pop_first(&mut self) -> Option<Dyad> {
        let dyad = *self.edges.first()?;
        self.remove(dyad);
        Some(dyad)
    }

    /// A uniform dyad (two distinct uniform nodes). Needs 2 nodes or more,
    /// which `CompiledStergm` guarantees: with fewer, this would never return.
    /// The draws are in a fixed order: the recorded chains
    /// (src/tests/golden.rs) depend on it.
    pub(crate) fn random_dyad(&self, rng: &mut (impl Rng + ?Sized)) -> Dyad {
        debug_assert!(self.n_nodes >= 2, "a dyad needs 2 nodes");
        loop {
            let i = rng.random_range(0..self.n_nodes);
            let j = rng.random_range(0..self.n_nodes);
            if i != j {
                return Dyad::new(i, j);
            }
        }
    }

    /// A uniform edge. Needs at least one edge.
    pub(crate) fn random_edge(&self, rng: &mut (impl Rng + ?Sized)) -> Dyad {
        self.edges[rng.random_range(0..self.edges.len())]
    }

    /// Removes every edge, keeping the node set.
    pub(crate) fn clear(&mut self) {
        self.edges.clear();
        self.index.clear();
        if let Some(degrees) = &mut self.degrees {
            degrees.fill(0);
        }
    }

    /// Adds `n_add` nodes without edges, ids `n_nodes..n_nodes + n_add`.
    ///
    /// # Panics
    ///
    /// If the network would have 2^32 nodes or more: `CompiledStergm` checks
    /// it first ([`Error::TooManyNodes`]).
    pub(crate) fn add_nodes(&mut self, n_add: u32) {
        self.n_nodes = self
            .n_nodes
            .checked_add(n_add)
            .expect("fewer than 2^32 nodes");
        if let Some(degrees) = &mut self.degrees {
            degrees.resize(self.n_nodes as usize, 0);
        }
    }
}

/// One degree per node of a network whose edges are not stored. A step keeps
/// two, for y | y0 and y & y0: their edges follow from y and the discord set,
/// and the supported terms need only their degrees.
#[derive(Clone, Debug)]
pub(crate) struct Degrees {
    degrees: Vec<u32>,
}

impl Degrees {
    /// The degrees of `network`.
    ///
    /// # Panics
    ///
    /// If `network` does not track its degrees.
    pub(crate) fn of(network: &Network) -> Self {
        Self {
            degrees: network.degrees().expect("degrees tracked").to_vec(),
        }
    }

    /// Takes the degrees of `network`.
    ///
    /// # Panics
    ///
    /// If `network` does not track its degrees, or has another number of nodes.
    pub(crate) fn copy_from(&mut self, network: &Network) {
        self.degrees
            .copy_from_slice(network.degrees().expect("degrees tracked"));
    }

    /// The degrees.
    pub(crate) fn degrees(&self) -> &[u32] {
        &self.degrees
    }

    /// Removes `dyad` if `is_edge`, adds it otherwise.
    pub(crate) fn toggle(&mut self, dyad: Dyad, is_edge: bool) {
        let (i, j) = (dyad.low() as usize, dyad.high() as usize);
        if is_edge {
            self.degrees[i] -= 1;
            self.degrees[j] -= 1;
        } else {
            self.degrees[i] += 1;
            self.degrees[j] += 1;
        }
    }

    /// Adds `n_add` nodes of degree 0.
    pub(crate) fn add_nodes(&mut self, n_add: u32) {
        self.degrees.resize(self.degrees.len() + n_add as usize, 0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_xoshiro::Xoshiro256StarStar;
    use std::collections::HashSet;

    #[test]
    fn matches_a_set_under_random_toggles() {
        let n = 30;
        let mut network = Network::new(n);
        network.track_degrees();
        let mut set = HashSet::new();
        let mut rng = Xoshiro256StarStar::seed_from_u64(3);
        for _ in 0..20_000 {
            let dyad = network.random_dyad(&mut rng);
            let is_edge = set.contains(&dyad);
            assert_eq!(network.contains(dyad), is_edge);
            network.toggle(dyad, is_edge);
            if is_edge {
                set.remove(&dyad);
            } else {
                set.insert(dyad);
            }
        }
        assert_eq!(network.n_edges(), set.len());
        let stored: HashSet<Dyad> = network.edges().iter().copied().collect();
        assert_eq!(stored, set);
        let mut degrees = vec![0; n as usize];
        for d in &set {
            degrees[d.low() as usize] += 1;
            degrees[d.high() as usize] += 1;
        }
        assert_eq!(network.degrees().unwrap(), degrees.as_slice());
    }

    #[test]
    fn removal_swaps_the_last_edge_in() {
        let mut network = Network::from_edges(5, [(0, 1), (1, 2), (2, 3), (3, 4)].map(Dyad::from));
        assert!(network.remove(Dyad::new(0, 1)));
        assert_eq!(network.edges(), &[(3, 4), (1, 2), (2, 3)].map(Dyad::from));
        assert!(!network.remove(Dyad::new(0, 1)));
        assert_eq!(network.pop_first(), Some(Dyad::new(3, 4)));
        assert_eq!(network.edges(), &[(2, 3), (1, 2)].map(Dyad::from));
    }
}
