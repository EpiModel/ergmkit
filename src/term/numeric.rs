//! Terms on numeric attributes. Both are dyad-independent, but their change
//! statistics depend on values, not on a few codes, so the exact draw by node
//! types cannot group them; the draw by thinning can.

use super::{Context, Split, Term};
use crate::{Attributes, Dyad, Numeric};

/// ergm's `nodecov(attr)`: the sum of the attribute over the edges' ends.
#[derive(Clone, Copy, Debug)]
pub struct NodeCov {
    attr: Numeric,
}

impl NodeCov {
    /// `nodecov(attr)`.
    pub fn new(attr: Numeric) -> Self {
        Self { attr }
    }
}

impl Term for NodeCov {
    fn len(&self) -> usize {
        1
    }

    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let x = ctx.attrs.values(self.attr.id);
        out[0] += x[dyad.low() as usize] + x[dyad.high() as usize];
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn labels(&self, attrs: &Attributes) -> Vec<String> {
        vec![format!("nodecov.{}", attrs.numeric_name(self.attr.id))]
    }

    fn is_categorical(&self) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Nodal)
    }

    fn node_eta(&self, attrs: &Attributes, coefs: &[f64], node: u32) -> f64 {
        coefs[0] * attrs.values(self.attr.id)[node as usize]
    }

    /// The part is 0 or -Inf with a -Inf coefficient (the only case where
    /// it is not a nodal value: see [`Plan`](crate::Plan)).
    fn eta_bound(&self, _: &Attributes, coefs: &[f64]) -> f64 {
        if coefs[0] == f64::NEG_INFINITY { 0.0 } else { f64::INFINITY }
    }

    fn add_node_etas(&self, attrs: &Attributes, coefs: &[f64], out: &mut [f64]) {
        for (o, &x) in out.iter_mut().zip(attrs.values(self.attr.id)) {
            *o += coefs[0] * x;
        }
    }
}

/// ergm's `absdiff(attr, pow)`: the sum over edges of `|x_i - x_j|^pow`.
#[derive(Clone, Copy, Debug)]
pub struct AbsDiff {
    attr: Numeric,
    pow: f64,
}

impl AbsDiff {
    /// `absdiff(attr, pow)`; ergm's default `pow` is 1.
    pub fn new(attr: Numeric, pow: f64) -> Self {
        Self { attr, pow }
    }
}

impl Term for AbsDiff {
    fn len(&self) -> usize {
        1
    }

    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let x = ctx.attrs.values(self.attr.id);
        out[0] += (x[dyad.low() as usize] - x[dyad.high() as usize]).abs().powf(self.pow);
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn labels(&self, attrs: &Attributes) -> Vec<String> {
        #[allow(clippy::float_cmp)] // ergm's own test: the default is exactly 1
        let pow = if self.pow == 1.0 { String::new() } else { crate::spec::r_number(self.pow) };
        vec![format!("absdiff{pow}.{}", attrs.numeric_name(self.attr.id))]
    }

    fn is_categorical(&self) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Dyadic)
    }

    /// The largest `|x_i - x_j|^pow` is the range's; a negative coefficient (as
    /// fitted, usually) makes the bound 0.
    fn eta_bound(&self, attrs: &Attributes, coefs: &[f64]) -> f64 {
        if !(coefs[0].is_finite() && coefs[0] > 0.0) {
            return 0.0;
        }
        let x = attrs.values(self.attr.id);
        let (lo, hi) =
            x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
        coefs[0] * (hi - lo).max(0.0).powf(self.pow)
    }
}
