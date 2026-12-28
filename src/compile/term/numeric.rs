//! Terms on numeric attributes. Both are dyad-independent, but their change
//! statistics depend on values, not on a few codes, so the exact draw by node
//! types cannot group them; the draw by thinning can.

use super::{NetworkView, Split, Term};
use crate::{Attributes, Dyad, Numeric};

/// Whether a coefficient leaves the term's part of eta at 0 or -Inf whatever
/// its statistic: 0 is skipped, and -Inf is a structural zero.
fn is_inert(coef: f64) -> bool {
    coef == 0.0 || coef == f64::NEG_INFINITY
}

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

    /// A dyad's change is the sum of its values: the lowest is that of the two smallest.
    fn can_decrease(&self, attributes: &Attributes) -> bool {
        let (smallest, second) = attributes.values(self.attr.id).iter().fold(
            (f64::INFINITY, f64::INFINITY),
            |(smallest, second), &x| {
                if x < smallest {
                    (x, smallest)
                } else {
                    (smallest, second.min(x))
                }
            },
        );
        smallest + second < 0.0
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Nodal)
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

    /// A dyad's part is the coefficient times two values: at most twice the
    /// coefficient times the largest value, in magnitude.
    fn eta_magnitude(&self, attributes: &Attributes, coefs: &[f64]) -> f64 {
        if is_inert(coefs[0]) {
            return 0.0;
        }
        let (lo, hi) = attributes.range(self.attr.id);
        2.0 * (coefs[0].abs() * lo.abs().max(hi.abs()))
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

    /// The largest change of any dyad: that of the range's two ends.
    fn largest_change(&self, attributes: &Attributes) -> f64 {
        let (lo, hi) = attributes.range(self.attr.id);
        self.pow.of((hi - lo).max(0.0))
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

    fn can_decrease(&self, _: &Attributes) -> bool {
        false
    }

    fn split(&self) -> Option<Split> {
        Some(Split::Dyadic)
    }

    /// A negative coefficient (as fitted, usually) makes the bound 0.
    fn eta_bound(&self, attributes: &Attributes, coefs: &[f64]) -> f64 {
        if !(coefs[0].is_finite() && coefs[0] > 0.0) {
            return 0.0;
        }
        coefs[0] * self.largest_change(attributes)
    }

    /// Infinite if the range's power overflows.
    fn eta_magnitude(&self, attributes: &Attributes, coefs: &[f64]) -> f64 {
        if is_inert(coefs[0]) {
            return 0.0;
        }
        coefs[0].abs() * self.largest_change(attributes)
    }
}
