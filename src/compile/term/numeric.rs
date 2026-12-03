//! Terms on numeric attributes. Both are dyad-independent, but their change
//! statistics depend on values, not on a few codes, so the exact draw by node
//! types cannot group them; the draw by thinning can.

use super::{NetworkView, Split, Term};
use crate::{Attributes, Dyad, Numeric};

/// ergm's `nodecov(attr)`: the sum of the attribute over the edges' ends.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NodeCov {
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

    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let x = view.attributes.values(self.attr.id);
        out[0] += x[dyad.low() as usize] + x[dyad.high() as usize];
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Nodal)
    }

    fn node_eta(&self, attributes: &Attributes, coefs: &[f64], node: u32) -> f64 {
        coefs[0] * attributes.values(self.attr.id)[node as usize]
    }

    fn add_node_etas(&self, attributes: &Attributes, coefs: &[f64], out: &mut [f64]) {
        for (o, &x) in out.iter_mut().zip(attributes.values(self.attr.id)) {
            *o += coefs[0] * x;
        }
    }

    /// The part is 0 or -Inf with a -Inf coefficient (the only case where
    /// it is not a nodal value: see
    /// [`EtaDecomposition`](crate::compile::parts::EtaDecomposition)).
    fn eta_bound(&self, _: &Attributes, coefs: &[f64]) -> f64 {
        if coefs[0] == f64::NEG_INFINITY {
            0.0
        } else {
            f64::INFINITY
        }
    }
}

/// The exponent of an [`AbsDiff`], told apart when the term is made: 1 and 2
/// are exact and need no call; any other is std's `powf`, as `exp` and `ln`
/// are elsewhere (see `math.rs`).
#[derive(Clone, Copy, Debug)]
enum Pow {
    One,
    Two,
    Other(f64),
}

impl Pow {
    fn new(pow: f64) -> Self {
        // exactly 1 or 2, by their bits: any other value takes the general case
        if pow.to_bits() == 1f64.to_bits() {
            Self::One
        } else if pow.to_bits() == 2f64.to_bits() {
            Self::Two
        } else {
            Self::Other(pow)
        }
    }

    /// `d` to the exponent, for `d >= 0`.
    #[inline]
    fn of(self, d: f64) -> f64 {
        match self {
            Self::One => d,
            Self::Two => d * d,
            Self::Other(p) => d.powf(p),
        }
    }
}

/// ergm's `absdiff(attr, pow)`: the sum over edges of `|x_i - x_j|^pow`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct AbsDiff {
    attr: Numeric,
    pow: Pow,
}

impl AbsDiff {
    /// `absdiff(attr, pow)`; ergm's default `pow` is 1.
    pub fn new(attr: Numeric, pow: f64) -> Self {
        Self {
            attr,
            pow: Pow::new(pow),
        }
    }
}

impl Term for AbsDiff {
    fn len(&self) -> usize {
        1
    }

    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, _: bool, out: &mut [f64]) {
        let x = view.attributes.values(self.attr.id);
        out[0] += self
            .pow
            .of((x[dyad.low() as usize] - x[dyad.high() as usize]).abs());
    }

    fn is_dyad_independent(&self) -> bool {
        true
    }

    fn is_categorical(&self) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Dyadic)
    }

    /// The largest `|x_i - x_j|^pow` is the range's; a negative coefficient (as
    /// fitted, usually) makes the bound 0.
    fn eta_bound(&self, attributes: &Attributes, coefs: &[f64]) -> f64 {
        if !(coefs[0].is_finite() && coefs[0] > 0.0) {
            return 0.0;
        }
        let x = attributes.values(self.attr.id);
        let (lo, hi) = x
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
                (lo.min(v), hi.max(v))
            });
        coefs[0] * self.pow.of((hi - lo).max(0.0))
    }
}
