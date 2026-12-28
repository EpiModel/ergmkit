//! ERGM terms.
//!
//! A [`Term`] is a block of statistics of a model, and what a sampler needs of
//! it is its change statistics: g(y + ij) - g(y - ij) for a dyad ij. A model is
//! a list of terms ([`Model`](crate::Model)), so a new model needs no new code,
//! and a new term is one `impl Term`.
//!
//! A model keeps its terms as [`AnyTerm`], an enum of the built-in terms, so
//! their change statistics are dispatched statically and inlined in the hot
//! loop. A new term is a new variant, and a new term of the specs
//! ([`TermSpec`](crate::TermSpec)).
//!
//! Terms see the network through a [`NetworkView`]: the degrees of the network
//! the statistics are evaluated on (in a STERGM step, y | y0 or y & y0) and
//! the node attributes. Terms that need more of the network (shared partners,
//! triangles) would extend the view with neighbourhoods; see
//! `docs/wiki/09-Extending.md`.

mod degree;
mod dyadic;
mod numeric;

pub(crate) use degree::{DegRange, Isolates};
pub(crate) use dyadic::{Edges, NodeFactor, NodeMatch, NodeMix};
pub(crate) use numeric::{AbsDiff, NodeCov};

use crate::{Attributes, CategoricalId, Dyad};
use std::fmt::Debug;

/// What a term reads of the network its statistics are evaluated on (y,
/// y | y0 or y & y0): its degrees and its node attributes, which statnet
/// keeps on the network (`nw %v% "age"`) and the crate in `Attributes`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct NetworkView<'a> {
    /// The degrees of the network the statistics are evaluated on.
    pub degrees: &'a [u32],
    /// The node attributes.
    pub attributes: &'a Attributes,
}

/// The shape of a dyad-independent term's part of the linear predictor
/// `eta_ij = coefs . change(ij)`: where
/// [`EtaDecomposition`](crate::compile::parts::EtaDecomposition) puts the term
/// (constant, nodal, or the table or remainder for a dyadic one), and how the
/// draw by thinning bounds it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Split {
    /// The same for every dyad (`edges`).
    Constant,
    /// One part per node, summed over the two ends: `a_i + a_j`
    /// (`nodefactor`, `nodecov`).
    Nodal,
    /// Anything else, bounded above over all dyads by `eta_bound` (`nodematch`,
    /// `nodemix`, `absdiff`).
    Dyadic,
}

/// A block of statistics of an ERGM.
pub(crate) trait Term: Debug + Send + Sync {
    /// Number of statistics of the term.
    #[allow(clippy::len_without_is_empty)] // a term has at least one statistic
    fn len(&self) -> usize;

    /// Adds to `out` (one entry per statistic) the change of the statistics
    /// from the network without `dyad` to the network with it. `is_edge` says
    /// which of the two the view's network is.
    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]);

    /// Whether the change statistics of a dyad depend only on the attributes
    /// of its two nodes. Exact draws need every term to be.
    fn is_dyad_independent(&self) -> bool;

    /// The ids of the categorical attributes the term reads: a table's node
    /// types are made of them, and the draw by types groups nodes by them.
    fn attribute_ids(&self) -> Vec<CategoricalId> {
        Vec::new()
    }

    /// Whether the change statistics read categorical attributes only. The
    /// exact draw by node types needs that; numeric terms say no.
    fn is_categorical(&self) -> bool;

    /// Whether adding an edge can lower one of the term's statistics, with the
    /// values of `attributes`.
    fn can_decrease(&self, attributes: &Attributes) -> bool;

    /// The term's [`Split`]; `None` for a dyad-dependent term, which goes to
    /// the remainder and cannot be drawn by thinning.
    fn split(&self) -> Option<Split> {
        None
    }

    /// For a [`Split::Nodal`] term: adds the part of eta of every node to
    /// `out` (one value per node), with the term's coefficients `coefs` (its
    /// slice of the model's).
    fn add_node_etas(&self, _attributes: &Attributes, _coefs: &[f64], _out: &mut [f64]) {
        unreachable!("a Split::Nodal term implements add_node_etas")
    }

    /// For a term that can end in the remainder: an upper bound of its part of
    /// eta over every dyad, 0 or more, with the term's coefficients `coefs`.
    fn eta_bound(&self, _attributes: &Attributes, _coefs: &[f64]) -> f64 {
        f64::INFINITY
    }

    /// A sufficient check that the term's part of eta is finite at every dyad
    /// of `attributes` with `coefs` (or -Inf where a -Inf coefficient puts a
    /// structural zero): true certifies it, false may only mean a conservative
    /// bound overflowed.
    fn is_representable(&self, _attributes: &Attributes, _coefs: &[f64]) -> bool {
        true
    }
}

/// The largest finite coefficient, or 0 if larger: the bound of a term that
/// adds one coefficient (or none) to each dyad's eta.
pub(crate) fn largest_coef(coefs: &[f64]) -> f64 {
    coefs
        .iter()
        .copied()
        .filter(|c| c.is_finite())
        .fold(0.0, f64::max)
}

/// The built-in terms, each named once: writes [`AnyTerm`] (one variant per
/// term), the `From` impls and the `dispatch!` macro.
macro_rules! built_in {
    ($($variant:ident),*) => {
        /// A term of a [`Model`](crate::Model), dispatched statically. The
        /// terms convert into it (`Model::new().with(Edges)`).
        #[derive(Clone, Debug)]
        pub(crate) enum AnyTerm {
            $(
                #[doc = concat!("[`", stringify!($variant), "`].")]
                $variant($variant),
            )*
        }

        $(impl From<$variant> for AnyTerm {
            fn from(term: $variant) -> Self {
                Self::$variant(term)
            }
        })*

        /// `$term.$call` on whichever term `$self` holds.
        macro_rules! dispatch {
            ($self:expr, $term:ident => $call:expr) => {
                match $self {
                    $(AnyTerm::$variant($term) => $call,)*
                }
            };
        }
    };
}

built_in!(
    Edges, NodeMatch, NodeFactor, DegRange, Isolates, NodeMix, NodeCov, AbsDiff
);

impl Term for AnyTerm {
    fn len(&self) -> usize {
        dispatch!(self, t => t.len())
    }

    #[inline]
    fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        dispatch!(self, t => t.add_change(view, dyad, is_edge, out));
    }

    fn is_dyad_independent(&self) -> bool {
        dispatch!(self, t => t.is_dyad_independent())
    }

    fn attribute_ids(&self) -> Vec<CategoricalId> {
        dispatch!(self, t => t.attribute_ids())
    }

    fn is_categorical(&self) -> bool {
        dispatch!(self, t => t.is_categorical())
    }

    fn can_decrease(&self, attributes: &Attributes) -> bool {
        dispatch!(self, t => t.can_decrease(attributes))
    }

    fn split(&self) -> Option<Split> {
        dispatch!(self, t => t.split())
    }

    fn add_node_etas(&self, attributes: &Attributes, coefs: &[f64], out: &mut [f64]) {
        dispatch!(self, t => t.add_node_etas(attributes, coefs, out));
    }

    fn eta_bound(&self, attributes: &Attributes, coefs: &[f64]) -> f64 {
        dispatch!(self, t => t.eta_bound(attributes, coefs))
    }

    fn is_representable(&self, attributes: &Attributes, coefs: &[f64]) -> bool {
        dispatch!(self, t => t.is_representable(attributes, coefs))
    }
}
