//! Dyad-independent terms: their change statistics depend only on the two
//! nodes' attributes.

use super::{Context, Term};
use crate::{AttrId, Attributes, Categorical, Dyad};

/// ergm's `edges`: the number of edges.
#[derive(Clone, Copy, Debug, Default)]
pub struct Edges;

impl Term for Edges {
    fn len(&self) -> usize {
        1
    }

    fn add_change(&self, _: &Context<'_>, _: Dyad, _: bool, out: &mut [f64]) {
        out[0] += 1.0;
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn labels(&self, _: &Attributes) -> Vec<String> {
        vec!["edges".to_owned()]
    }
}

/// ergm's `nodematch(attr)`: edges between nodes of the same level; with
/// `diff = TRUE`, one statistic per level.
#[derive(Clone, Copy, Debug)]
pub struct NodeMatch {
    attr: Categorical,
    diff: bool,
}

impl NodeMatch {
    /// `nodematch(attr)`: one statistic.
    pub fn new(attr: Categorical) -> Self {
        Self { attr, diff: false }
    }

    /// `nodematch(attr, diff = TRUE)`: one statistic per level.
    pub fn diff(attr: Categorical) -> Self {
        Self { attr, diff: true }
    }
}

impl Term for NodeMatch {
    fn len(&self) -> usize {
        if self.diff { self.attr.levels as usize } else { 1 }
    }

    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let codes = ctx.attrs.codes(self.attr.id);
        let a = codes[dyad.low() as usize];
        if a == codes[dyad.high() as usize] {
            out[if self.diff { a as usize } else { 0 }] += 1.0;
        }
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn attributes(&self) -> Vec<AttrId> {
        vec![self.attr.id]
    }

    fn labels(&self, attrs: &Attributes) -> Vec<String> {
        let name = attrs.name(self.attr.id);
        if self.diff {
            (0..self.attr.levels).map(|l| format!("nodematch.{name}.{l}")).collect()
        } else {
            vec![format!("nodematch.{name}")]
        }
    }
}

/// ergm's `nodefactor(attr, levels = TRUE)`: per level, the number of edge
/// ends at nodes of that level.
#[derive(Clone, Copy, Debug)]
pub struct NodeFactor {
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

    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let codes = ctx.attrs.codes(self.attr.id);
        out[codes[dyad.low() as usize] as usize] += 1.0;
        out[codes[dyad.high() as usize] as usize] += 1.0;
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn attributes(&self) -> Vec<AttrId> {
        vec![self.attr.id]
    }

    fn labels(&self, attrs: &Attributes) -> Vec<String> {
        let name = attrs.name(self.attr.id);
        (0..self.attr.levels).map(|l| format!("nodefactor.{name}.{l}")).collect()
    }
}
