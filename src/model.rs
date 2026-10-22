//! ERGM models: lists of terms, and their coefficients.

use crate::term::{AnyTerm, Context, Term};
use crate::{AttrId, Attributes, Dyad, Error};
use std::ops::Range;

/// An ERGM's statistics: its terms, in order.
///
/// ```
/// use ergmkit::{Attributes, Model, term::{DegRange, Edges, NodeFactor}};
/// let mut attrs = Attributes::new(4);
/// let race = attrs.insert("race", 3, vec![0, 1, 2, 1]).unwrap();
/// let model = Model::new().with(Edges).with(NodeFactor::new(race)).with(DegRange::concurrent());
/// assert_eq!(model.len(), 5);
/// ```
#[derive(Debug, Default)]
pub struct Model {
    pub(crate) terms: Vec<AnyTerm>,
    // where each term's statistics are
    pub(crate) ranges: Vec<Range<usize>>,
    len: usize,
}

impl Model {
    /// A model without terms.
    pub fn new() -> Self {
        Self::default()
    }

    /// The model with `term` appended: a built-in term, or
    /// [`AnyTerm::custom`]`(term)`.
    #[must_use]
    pub fn with(mut self, term: impl Into<AnyTerm>) -> Self {
        self.push(term.into());
        self
    }

    /// Appends a term.
    pub fn push(&mut self, term: AnyTerm) {
        let end = self.len + term.len();
        self.ranges.push(self.len..end);
        self.len = end;
        self.terms.push(term);
    }

    /// Number of statistics.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the model has no statistics.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The terms.
    pub fn terms(&self) -> impl Iterator<Item = &AnyTerm> {
        self.terms.iter()
    }

    /// Adds the change statistics of `dyad` to `out` (`len()` entries).
    #[inline]
    pub fn add_change(&self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        for (term, range) in self.terms.iter().zip(&self.ranges) {
            term.add_change(ctx, dyad, is_edge, &mut out[range.clone()]);
        }
    }

    /// Whether every term is dyad-independent.
    pub fn is_dyad_independent(&self) -> bool {
        self.terms.iter().all(super::term::Term::is_dyad_independent)
    }

    /// The attributes the terms read, in order of first use.
    pub fn attributes(&self) -> Vec<AttrId> {
        let mut ids = Vec::new();
        for id in self.terms.iter().flat_map(super::term::Term::attributes) {
            if !ids.contains(&id) {
                ids.push(id);
            }
        }
        ids
    }

    /// The names of the statistics.
    pub fn labels(&self, attrs: &Attributes) -> Vec<String> {
        self.terms.iter().flat_map(|t| t.labels(attrs)).collect()
    }
}

/// The coefficients of a model, checked and split for the linear predictor.
///
/// -Inf marks a structural zero: a dyad whose change is nonzero on such a
/// statistic can never be an edge.
#[derive(Clone, Debug, PartialEq)]
pub struct Coefs {
    values: Vec<f64>,
    finite: Vec<f64>,
    zero_terms: Vec<usize>,
}

impl Coefs {
    /// The coefficients of `model`: one per statistic, finite or -Inf.
    ///
    /// # Errors
    ///
    /// If there is not one coefficient per statistic, or one is NaN or +Inf.
    pub fn new(model: &Model, values: &[f64]) -> Result<Self, Error> {
        if values.len() != model.len() {
            return Err(Error::CoefLength { expected: model.len(), found: values.len() });
        }
        if let Some((index, &value)) =
            values.iter().enumerate().find(|&(_, v)| v.is_nan() || *v == f64::INFINITY)
        {
            return Err(Error::InvalidCoef { index, value });
        }
        Ok(Self {
            values: values.to_vec(),
            finite: values.iter().map(|&v| if v.is_finite() { v } else { 0.0 }).collect(),
            zero_terms: (0..values.len()).filter(|&i| values[i] == f64::NEG_INFINITY).collect(),
        })
    }

    /// The coefficients.
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// The linear predictor of change statistics `changes`: -Inf if one of
    /// the structural zeros changes, the dot product with the finite
    /// coefficients otherwise (summed in statistic order, for reproducible
    /// chains).
    #[inline]
    pub fn eta(&self, changes: &[f64]) -> f64 {
        if self.zero_terms.iter().any(|&i| changes[i] != 0.0) {
            return f64::NEG_INFINITY;
        }
        let mut eta = 0.0;
        for (c, x) in self.finite.iter().zip(changes) {
            eta += c * x;
        }
        eta
    }
}
