//! The score of a proposed toggle, from a STERGM's parts.

use super::{DynamicNetwork, Toggle};
use crate::compile::parts::StergmEtaParts;
use crate::compile::term::NetworkView;
use crate::{Attributes, Model, StergmModel};

/// The log acceptance odds of a toggle, before its proposal ratio, from a
/// STERGM's parts: the linear predictor of its change statistics, on y & y0
/// with the persistence model for a dyad of y0, on y | y0 with the formation
/// model otherwise (on y without persistence), negated when it removes an
/// edge.
pub(crate) struct PartsScorer<'a> {
    model: &'a StergmModel,
    parts: &'a StergmEtaParts,
    attributes: &'a Attributes,
    // zero between calls
    changes: Vec<f64>,
}

impl<'a> PartsScorer<'a> {
    /// The scorer of `model` with its `parts`, on the population of
    /// `attributes`: made for a step, it borrows them.
    pub(crate) fn new(
        model: &'a StergmModel,
        parts: &'a StergmEtaParts,
        attributes: &'a Attributes,
    ) -> Self {
        let len = model
            .formation
            .len()
            .max(model.persistence.as_ref().map_or(0, Model::len));
        Self {
            model,
            parts,
            attributes,
            changes: vec![0.0; len],
        }
    }

    /// The log odds of `toggle` on `dynamic_network`.
    #[inline]
    pub(crate) fn score(&mut self, dynamic_network: &DynamicNetwork, toggle: &Toggle) -> f64 {
        let formation = (&self.model.formation, self.parts.formation());
        let ((model, parts), degrees) = match (&self.model.persistence, self.parts.persistence()) {
            (Some(m), Some(p)) => {
                if toggle.in_y0() {
                    ((m, p), dynamic_network.persistence_degrees())
                } else {
                    (formation, dynamic_network.formation_degrees())
                }
            }
            (None, None) => (
                formation,
                dynamic_network
                    .network()
                    .degrees()
                    .expect("degrees tracked"),
            ),
            _ => unreachable!("StergmEtaParts::new pairs them"),
        };
        let view = NetworkView {
            degrees,
            attributes: self.attributes,
        };
        let eta = parts.eta(
            model,
            &view,
            toggle.dyad,
            toggle.in_network,
            &mut self.changes[..model.len()],
        );
        if toggle.in_network { -eta } else { eta }
    }
}
