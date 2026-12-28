//! Dyad-independent terms: their change statistics depend only on the two
//! nodes' attributes.

use super::{NetworkView, Split, Term, largest_coef};
use crate::{Attributes, Categorical, CategoricalId, Dyad};

/// ergm's `edges`: the number of edges.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Edges;

impl Term for Edges {
    fn len(&self) -> usize {
        1
    }

    fn add_change(&self, _: &NetworkView<'_>, _: Dyad, _: bool, out: &mut [f64]) {
        out[0] += 1.0;
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        true
    }

    fn can_decrease(&self, _: &Attributes) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Constant)
    }
}

/// ergm's `nodematch(attr)`: edges between nodes of the same level; with
/// `diff = TRUE`, one statistic per level.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeMatch {
    attr: Categorical,
    diff: bool,
    /// the levels whose matches count (bit l for level l), for `diff = FALSE`;
    /// `None` for every level
    keep: Option<u64>,
}

impl NodeMatch {
    /// `nodematch(attr)`: one statistic.
    pub fn new(attr: Categorical) -> Self {
        Self {
            attr,
            diff: false,
            keep: None,
        }
    }

    /// `nodematch(attr, diff = TRUE)`: one statistic per level.
    pub fn diff(attr: Categorical) -> Self {
        Self {
            attr,
            diff: true,
            keep: None,
        }
    }

    /// `nodematch(attr, levels = ...)` with `diff = FALSE`: one statistic, the
    /// matches on `levels` only.
    ///
    /// # Panics
    ///
    /// If a level is 64 or more.
    pub fn among(attr: Categorical, levels: &[u32]) -> Self {
        let keep = levels.iter().fold(0u64, |m, &l| {
            assert!(l < 64, "nodematch levels: 64 at most");
            m | 1 << l
        });
        Self {
            attr,
            diff: false,
            keep: Some(keep),
        }
    }
}

impl Term for NodeMatch {
    fn len(&self) -> usize {
        if self.diff {
            self.attr.levels as usize
        } else {
            1
        }
    }

    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let codes = view.attributes.codes(self.attr.id);
        let a = codes[dyad.low() as usize];
        if a == codes[dyad.high() as usize] && self.keep.is_none_or(|m| a < 64 && m >> a & 1 == 1) {
            out[if self.diff { a as usize } else { 0 }] += 1.0;
        }
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        true
    }

    fn can_decrease(&self, _: &Attributes) -> bool {
        false
    }

    fn attribute_ids(&self) -> Vec<CategoricalId> {
        vec![self.attr.id]
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Dyadic)
    }

    fn eta_bound(&self, _: &Attributes, coefs: &[f64]) -> f64 {
        largest_coef(coefs)
    }
}

/// ergm's `nodemix(attr, levels2 = TRUE)` on an undirected network: per
/// unordered pair of levels `a <= b`, the number of edges between them, in
/// ergm's order (by `b`, then `a`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeMix {
    attr: Categorical,
}

impl NodeMix {
    /// `nodemix(attr, levels2 = TRUE)`: one statistic per pair of levels.
    pub fn new(attr: Categorical) -> Self {
        Self { attr }
    }
}

impl Term for NodeMix {
    fn len(&self) -> usize {
        let k = self.attr.levels as usize;
        k * (k + 1) / 2
    }

    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let codes = view.attributes.codes(self.attr.id);
        let (a, b) = (
            codes[dyad.low() as usize] as usize,
            codes[dyad.high() as usize] as usize,
        );
        let (a, b) = if a <= b { (a, b) } else { (b, a) };
        out[b * (b + 1) / 2 + a] += 1.0;
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        true
    }

    fn can_decrease(&self, _: &Attributes) -> bool {
        false
    }

    fn attribute_ids(&self) -> Vec<CategoricalId> {
        vec![self.attr.id]
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Dyadic)
    }

    fn eta_bound(&self, _: &Attributes, coefs: &[f64]) -> f64 {
        largest_coef(coefs)
    }
}

/// ergm's `nodefactor(attr, levels = TRUE)`: per level, the number of edge
/// ends at nodes of that level.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeFactor {
    attr: Categorical,
}

impl NodeFactor {
    /// `nodefactor(attr, levels = TRUE)`: one statistic per level.
    pub fn new(attr: Categorical) -> Self {
        Self { attr }
    }
}

impl Term for NodeFactor {
    fn len(&self) -> usize {
        self.attr.levels as usize
    }

    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let codes = view.attributes.codes(self.attr.id);
        out[codes[dyad.low() as usize] as usize] += 1.0;
        out[codes[dyad.high() as usize] as usize] += 1.0;
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        true
    }

    fn can_decrease(&self, _: &Attributes) -> bool {
        false
    }

    fn attribute_ids(&self) -> Vec<CategoricalId> {
        vec![self.attr.id]
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Nodal)
    }

    fn add_node_etas(&self, attributes: &Attributes, coefs: &[f64], out: &mut [f64]) {
        for (o, &c) in out.iter_mut().zip(attributes.codes(self.attr.id)) {
            *o += coefs[c as usize];
        }
    }
}
