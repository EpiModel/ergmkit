//! Two nodes and no edges: the change statistics of a dyad-independent term
//! for a dyad between nodes of given attributes.
//!
//! A term computes its change statistics at a dyad of a population
//! ([`Term::add_change`]). Those of a dyad-independent term depend only on the
//! attributes of the dyad's two nodes, so its change for a pair of nodes of
//! given attributes is its change at the dyad of a [`NodePair`] with these
//! attributes. The parts' constant and table, and the draw by types, are
//! computed this way: a term has one formula, the one the chains use.

use crate::compile::term::{NetworkView, Term};
use crate::{Attributes, CategoricalId, Dyad, Model};

/// A population of two nodes without edges, with the attribute columns of a
/// population: set the two nodes' attributes, then read the change statistics
/// of the dyad between them.
#[derive(Clone, Debug)]
pub(crate) struct NodePair {
    attributes: Attributes,
    degrees: [u32; 2],
}

impl NodePair {
    /// Two nodes with the columns of `attributes`, every code and value 0.
    pub fn new(attributes: &Attributes) -> Self {
        Self {
            attributes: attributes.with_nodes(2),
            degrees: [0, 0],
        }
    }

    /// Node `end` (0 or 1) takes the codes `codes` of the categorical columns
    /// `ids`.
    pub fn set_codes(&mut self, end: usize, ids: &[CategoricalId], codes: &[u32]) {
        for (&id, &code) in ids.iter().zip(codes) {
            self.attributes.set_code(id, end, code);
        }
    }

    /// Node `end` (0 or 1) takes every attribute of `node` of `from`, a table
    /// with the same columns.
    pub fn set_node(&mut self, end: usize, from: &Attributes, node: u32) {
        self.attributes.copy_node(end, from, node as usize);
    }

    /// Adds the change statistics of `term` at the dyad to `out`.
    pub fn add_change(&self, term: &impl Term, out: &mut [f64]) {
        term.add_change(&self.network_view(), Dyad::new(0, 1), false, out);
    }

    /// Adds the change statistics of every term of `model` at the dyad to
    /// `out` (`model.len()` entries).
    pub fn add_model_change(&self, model: &Model, out: &mut [f64]) {
        model.add_change(&self.network_view(), Dyad::new(0, 1), false, out);
    }

    fn network_view(&self) -> NetworkView<'_> {
        NetworkView {
            degrees: &self.degrees,
            attributes: &self.attributes,
        }
    }
}
