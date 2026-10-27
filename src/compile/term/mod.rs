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
//! Terms see the network through a [`Context`]: the degrees of the network
//! the statistics are evaluated on (in a STERGM step, y | y0 or y & y0) and
//! the node attributes. Terms that need more of the network (shared partners,
//! triangles) would extend the context with a neighbourhood view; see the
//! crate's `DESIGN.md`.

mod degree;
mod dyadic;
mod numeric;

pub(crate) use degree::{DegRange, Isolates};
pub(crate) use dyadic::{Edges, NodeFactor, NodeMatch, NodeMix};
pub(crate) use numeric::{AbsDiff, NodeCov};

use crate::{Attributes, CatId, Dyad};
use std::fmt::Debug;

/// What a term can read to compute its change statistics.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Context<'a> {
    /// The degrees of the network the statistics are evaluated on.
    pub degrees: &'a [u32],
    /// The node attributes.
    pub attrs: &'a Attributes,
}

/// The shape of a dyad-independent term's part of the linear predictor
/// `log_odds_ij = coefs . change(ij)`: where
/// [`Plan`](crate::compile::parts::Plan) puts the term (constant, nodal, or the
/// table or remainder for a dyadic one), and how the draw by thinning bounds
/// it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Split {
    /// The same for every dyad (`edges`).
    Constant,
    /// One part per node, summed over the two ends (`nodefactor`, `nodecov`):
    /// `node_log_odds(i) + node_log_odds(j)`.
    Nodal,
    /// Anything else, bounded above over all dyads by `log_odds_bound`
    /// (`nodematch`, `nodemix`, `absdiff`).
    Dyadic,
}

/// A block of statistics of an ERGM.
pub(crate) trait Term: Debug + Send + Sync {
    /// Number of statistics of the term.
    #[allow(clippy::len_without_is_empty)] // a term has at least one statistic
    fn len(&self) -> usize;

    /// Adds to `out` (one entry per statistic) the change of the statistics
    /// from the network without `dyad` to the network with it. `is_edge` says
    /// which of the two the context's network is.
    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]);

    /// Whether the change statistics of a dyad depend only on the attributes
    /// of its two nodes. Exact draws need every term to be.
    fn is_dyad_independent(&self) -> bool;

    /// The attributes the term reads.
    fn attributes(&self) -> Vec<CatId> {
        Vec::new()
    }

    /// Whether the change statistics read categorical attributes only. The
    /// exact draw by node types needs that; numeric terms say no.
    fn is_categorical(&self) -> bool {
        true
    }

    /// The term's [`Split`]; `None` for a dyad-dependent term, which goes to
    /// the remainder and cannot be drawn by thinning.
    fn split(&self) -> Option<Split> {
        None
    }

    /// For a [`Split::Nodal`] term: the part of the log-odds of `node`, with
    /// the term's coefficients `coefs` (its slice of the model's).
    fn node_log_odds(&self, _attrs: &Attributes, _coefs: &[f64], _node: u32) -> f64 {
        0.0
    }

    /// For a [`Split::Nodal`] term: adds the part of the log-odds of every node
    /// to `out` (one value per node), as [`node_log_odds`](Self::node_log_odds)
    /// node by node.
    fn add_node_log_odds(&self, attrs: &Attributes, coefs: &[f64], out: &mut [f64]) {
        for (v, o) in out.iter_mut().enumerate() {
            *o += self.node_log_odds(attrs, coefs, v as u32);
        }
    }

    /// For a [`Split::Dyadic`] term: an upper bound of its part of the log-odds
    /// over every dyad, 0 or more, with the term's coefficients `coefs`.
    fn log_odds_bound(&self, _attrs: &Attributes, _coefs: &[f64]) -> f64 {
        f64::INFINITY
    }
}

/// The largest finite coefficient, or 0 if larger: the bound of a term that
/// adds one coefficient (or none) to each dyad's log-odds.
pub(crate) fn largest_coef(coefs: &[f64]) -> f64 {
    coefs.iter().copied().filter(|c| c.is_finite()).fold(0.0, f64::max)
}

/// A term of a [`Model`](crate::Model), dispatched statically. The terms
/// convert into it (`Model::new().with(Edges)`).
#[derive(Debug)]
pub(crate) enum AnyTerm {
    /// [`Edges`].
    Edges(Edges),
    /// [`NodeMatch`].
    NodeMatch(NodeMatch),
    /// [`NodeFactor`].
    NodeFactor(NodeFactor),
    /// [`DegRange`].
    DegRange(DegRange),
    /// [`Isolates`].
    Isolates(Isolates),
    /// [`NodeMix`].
    NodeMix(NodeMix),
    /// [`NodeCov`].
    NodeCov(NodeCov),
    /// [`AbsDiff`].
    AbsDiff(AbsDiff),
}

macro_rules! built_in {
    ($($variant:ident),*) => {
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

built_in!(Edges, NodeMatch, NodeFactor, DegRange, Isolates, NodeMix, NodeCov, AbsDiff);

impl Term for AnyTerm {
    fn len(&self) -> usize {
        dispatch!(self, t => t.len())
    }

    #[inline]
    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        dispatch!(self, t => t.add_change(ctx, dyad, is_edge, out));
    }

    fn is_dyad_independent(&self) -> bool {
        dispatch!(self, t => t.is_dyad_independent())
    }

    fn attributes(&self) -> Vec<CatId> {
        dispatch!(self, t => t.attributes())
    }

    fn is_categorical(&self) -> bool {
        dispatch!(self, t => t.is_categorical())
    }

    fn split(&self) -> Option<Split> {
        dispatch!(self, t => t.split())
    }

    fn node_log_odds(&self, attrs: &Attributes, coefs: &[f64], node: u32) -> f64 {
        dispatch!(self, t => t.node_log_odds(attrs, coefs, node))
    }

    fn add_node_log_odds(&self, attrs: &Attributes, coefs: &[f64], out: &mut [f64]) {
        dispatch!(self, t => t.add_node_log_odds(attrs, coefs, out));
    }

    fn log_odds_bound(&self, attrs: &Attributes, coefs: &[f64]) -> f64 {
        dispatch!(self, t => t.log_odds_bound(attrs, coefs))
    }
}
