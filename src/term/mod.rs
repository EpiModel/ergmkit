//! ERGM terms.
//!
//! A [`Term`] is a block of statistics of a model, and what a sampler needs of
//! it is its change statistics: g(y + ij) - g(y - ij) for a dyad ij. A model is
//! a list of terms ([`Model`](crate::Model)), so a new model needs no new code,
//! and a new term is one `impl Term`.
//!
//! A model keeps its terms as [`AnyTerm`]: the built-in terms are enum
//! variants, so their change statistics are dispatched statically and inlined
//! in the hot loop; any other term is `AnyTerm::Dyn`, behind the trait.
//!
//! Terms see the network through a [`Context`]: the degrees of the network
//! the statistics are evaluated on (in a STERGM step, y | y0 or y & y0) and
//! the node attributes. Terms that need more of the network (shared partners,
//! triangles) would extend the context with a neighbourhood view; see the
//! crate's `DESIGN.md`.

mod degree;
mod dyadic;

pub use degree::{DegRange, Isolates};
pub use dyadic::{Edges, NodeFactor, NodeMatch, NodeMix};

use crate::{AttrId, Attributes, Dyad};
use std::fmt::Debug;

/// What a term can read to compute its change statistics.
#[derive(Clone, Copy, Debug)]
pub struct Context<'a> {
    /// The degrees of the network the statistics are evaluated on.
    pub degrees: &'a [u32],
    /// The node attributes.
    pub attrs: &'a Attributes,
}

/// A block of statistics of an ERGM.
pub trait Term: Debug + Send + Sync {
    /// Number of statistics of the term.
    fn len(&self) -> usize;

    /// Whether the term has no statistics.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Adds to `out` (one entry per statistic) the change of the statistics
    /// from the network without `dyad` to the network with it. `is_edge` says
    /// which of the two the context's network is.
    fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]);

    /// Whether the change statistics of a dyad depend only on the attributes
    /// of its two nodes. Exact draws need every term to be.
    fn is_dyad_independent(&self) -> bool;

    /// The attributes the term reads.
    fn attributes(&self) -> Vec<AttrId> {
        Vec::new()
    }

    /// The names of its statistics, as ergm names them.
    fn labels(&self, attrs: &Attributes) -> Vec<String>;
}

/// A term of a [`Model`](crate::Model): a built-in term, dispatched
/// statically, or any other [`Term`] through the trait.
///
/// The built-in terms convert into it (`Model::new().with(Edges)`); another
/// term goes in with [`AnyTerm::custom`].
#[derive(Debug)]
pub enum AnyTerm {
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
    /// Any other term.
    Dyn(Box<dyn Term>),
}

impl AnyTerm {
    /// A term that is not built in.
    pub fn custom(term: impl Term + 'static) -> Self {
        Self::Dyn(Box::new(term))
    }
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
                    AnyTerm::Dyn($term) => $call,
                }
            };
        }
    };
}

built_in!(Edges, NodeMatch, NodeFactor, DegRange, Isolates, NodeMix);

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

    fn attributes(&self) -> Vec<AttrId> {
        dispatch!(self, t => t.attributes())
    }

    fn labels(&self, attrs: &Attributes) -> Vec<String> {
        dispatch!(self, t => t.labels(attrs))
    }
}
