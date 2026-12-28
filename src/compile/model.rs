//! ERGM models: lists of terms, and their coefficients.

use crate::compile::term::{AnyTerm, NetworkView, Term};
use crate::{Attributes, CategoricalId, Dyad, Error};
use std::ops::Range;

/// An ERGM's statistics: its terms, in order. A spec builds it
/// ([`ModelSpec::build`](crate::ModelSpec::build)); tests build one by hand:
/// `Model::new().with(Edges).with(NodeFactor::new(race))`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Model {
    terms: Vec<AnyTerm>,
    // where each term's statistics are
    ranges: Vec<Range<usize>>,
    len: usize,
}

impl Model {
    /// A model without terms.
    pub fn new() -> Self {
        Self::default()
    }

    /// The model with `term` appended.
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

    /// Number of terms.
    pub fn n_terms(&self) -> usize {
        self.terms.len()
    }

    /// The terms.
    pub fn terms(&self) -> impl Iterator<Item = &AnyTerm> {
        self.terms.iter()
    }

    /// The terms with the positions of their statistics.
    pub(crate) fn terms_with_ranges(&self) -> impl Iterator<Item = (&AnyTerm, Range<usize>)> {
        self.terms
            .iter()
            .zip(&self.ranges)
            .map(|(t, r)| (t, r.clone()))
    }

    /// Term `k` with the positions of its statistics.
    #[inline]
    pub(crate) fn term(&self, k: usize) -> (&AnyTerm, Range<usize>) {
        (&self.terms[k], self.ranges[k].clone())
    }

    /// Adds the change statistics of `dyad` to `out` (`len()` entries).
    #[inline]
    pub fn add_change(&self, view: &NetworkView<'_>, dyad: Dyad, is_edge: bool, out: &mut [f64]) {
        for (term, range) in self.terms.iter().zip(&self.ranges) {
            term.add_change(view, dyad, is_edge, &mut out[range.clone()]);
        }
    }

    /// Whether every term is dyad-independent.
    pub fn is_dyad_independent(&self) -> bool {
        self.terms.iter().all(Term::is_dyad_independent)
    }

    /// The ids of the categorical attributes the terms read, in order of
    /// first use.
    pub fn attribute_ids(&self) -> Vec<CategoricalId> {
        distinct(self.terms.iter().flat_map(Term::attribute_ids))
    }
}

/// The distinct `ids`, in order of first use.
pub(crate) fn distinct(ids: impl Iterator<Item = CategoricalId>) -> Vec<CategoricalId> {
    let mut distinct = Vec::new();
    for id in ids {
        if !distinct.contains(&id) {
            distinct.push(id);
        }
    }
    distinct
}

/// The coefficients of a model, checked: one per statistic, finite or -Inf.
///
/// -Inf marks a structural zero: a dyad whose change is nonzero on such a
/// statistic can never be an edge. [`check_structural_zeros`] refuses it on a
/// statistic that an added edge can lower.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Coefs {
    values: Vec<f64>,
}

impl Coefs {
    /// The coefficients of `model`: one per statistic, finite or -Inf.
    ///
    /// # Errors
    ///
    /// If there is not one coefficient per statistic, or one is NaN or +Inf.
    pub fn new(model: &Model, values: &[f64]) -> Result<Self, Error> {
        if values.len() != model.len() {
            return Err(Error::CoefLength {
                expected: model.len(),
                found: values.len(),
            });
        }
        if let Some((index, &value)) = values
            .iter()
            .enumerate()
            .find(|&(_, v)| v.is_nan() || *v == f64::INFINITY)
        {
            return Err(Error::InvalidCoef { index, value });
        }
        Ok(Self {
            values: values.to_vec(),
        })
    }

    /// The coefficients.
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

/// Checks the -Inf coefficients of `model` against the nodes' `attributes`.
///
/// # Errors
///
/// [`Error::StructuralZero`] if a term with a -Inf coefficient has a statistic
/// that an added edge can lower: the dyad's eta would have to be +Inf.
pub(crate) fn check_structural_zeros(
    model: &Model,
    attributes: &Attributes,
    coefs: &Coefs,
) -> Result<(), Error> {
    for (term, mut range) in model.terms_with_ranges() {
        let structural_zero = range.find(|&k| coefs.values()[k] == f64::NEG_INFINITY);
        if let Some(index) = structural_zero.filter(|_| term.can_decrease(attributes)) {
            return Err(Error::StructuralZero { index });
        }
    }
    Ok(())
}

/// Checks that no linear predictor of `model` on the nodes' `attributes` can
/// overflow, in any sampler. It does not scan the nodes.
///
/// # Errors
///
/// [`Error::PredictorOverflow`] if twice the sum of the terms'
/// [`eta_magnitude`](Term::eta_magnitude) is not finite.
pub(crate) fn check_predictor_overflow(
    model: &Model,
    attributes: &Attributes,
    coefs: &Coefs,
) -> Result<(), Error> {
    // no partial sum exceeds the sum of the magnitudes; twice it leaves room for rounding
    let magnitude: f64 = model
        .terms_with_ranges()
        .map(|(term, range)| term.eta_magnitude(attributes, &coefs.values()[range]))
        .sum();
    if (2.0 * magnitude).is_finite() {
        Ok(())
    } else {
        Err(Error::PredictorOverflow)
    }
}

/// A STERGM: a formation model and, unless the network has duration 1, a
/// persistence model.
#[derive(Clone, Debug)]
pub(crate) struct StergmModel {
    /// Statistics of y | y0 (or of y, without persistence).
    pub formation: Model,
    /// Statistics of y & y0.
    pub persistence: Option<Model>,
}

/// The coefficients of a [`StergmModel`].
#[derive(Clone, Debug)]
pub(crate) struct StergmCoefs {
    formation: Coefs,
    persistence: Option<Coefs>,
}

impl StergmModel {
    /// Checked coefficients: `persistence` exactly when the model has one.
    ///
    /// # Errors
    ///
    /// If persistence coefficients are given without a persistence model or
    /// the reverse, or as [`Coefs::new`].
    pub fn coefs(
        &self,
        formation: &[f64],
        persistence: Option<&[f64]>,
    ) -> Result<StergmCoefs, Error> {
        let persistence = match (&self.persistence, persistence) {
            (Some(model), Some(values)) => Some(Coefs::new(model, values)?),
            (None, None) => None,
            _ => return Err(Error::PersistenceMismatch),
        };
        Ok(StergmCoefs {
            formation: Coefs::new(&self.formation, formation)?,
            persistence,
        })
    }

    /// The formation model, then the persistence model if any.
    pub fn models(&self) -> impl Iterator<Item = &Model> {
        std::iter::once(&self.formation).chain(self.persistence.as_ref())
    }
}

impl StergmCoefs {
    /// The formation model's coefficients.
    pub fn formation(&self) -> &Coefs {
        &self.formation
    }

    /// The persistence model's coefficients, if any.
    pub fn persistence(&self) -> Option<&Coefs> {
        self.persistence.as_ref()
    }

    /// The formation coefficients, then the persistence ones if any.
    pub fn each(&self) -> impl Iterator<Item = &Coefs> {
        std::iter::once(&self.formation).chain(self.persistence.as_ref())
    }
}
