//! Tests of the crate's internals: reference chains as recorded digests,
//! exact distributions of small networks, the parts against per-term change
//! statistics, the exact draws, and the compiled model against the engine.
//! The public API's tests are in `tests/`.

mod calibration;
mod compiled;
mod distribution;
mod golden;
mod magnitude;
mod parts;
mod spec;
mod thinning;
mod weighted;

use crate::engine::{Proposal, Stop};
use crate::{
    Attributes, Dyad, DynamicNetwork, Error, Network, StergmCoefs, StergmEtaParts, StergmModel,
    StopControl, TergmControl,
};
use rand_xoshiro::Xoshiro256StarStar;

/// The engine's steps on parts built for the call, from a model and its
/// coefficients: what the tests compare the compiled model with.
pub(crate) trait StepFresh {
    /// One step of tergm's chain.
    fn step(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attributes: &Attributes,
        proposal: &impl Proposal,
        stop: &mut Stop,
        rng: &mut Xoshiro256StarStar,
    ) -> u32;

    /// One separable step.
    fn step_separable_fresh(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attributes: &Attributes,
        stop: &mut Stop,
        rng: &mut Xoshiro256StarStar,
    ) -> u32;
}

impl StepFresh for DynamicNetwork {
    fn step(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attributes: &Attributes,
        proposal: &impl Proposal,
        stop: &mut Stop,
        rng: &mut Xoshiro256StarStar,
    ) -> u32 {
        let parts = StergmEtaParts::new(model, coefs, attributes);
        self.step_chain(model, &parts, attributes, proposal, stop, rng)
    }

    fn step_separable_fresh(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attributes: &Attributes,
        stop: &mut Stop,
        rng: &mut Xoshiro256StarStar,
    ) -> u32 {
        let parts = StergmEtaParts::new(model, coefs, attributes);
        self.step_separable(model, &parts, attributes, stop, rng)
            .expect("the test models' rates do not overflow")
    }
}

/// A fixed number of proposals per step.
pub(crate) fn fixed(proposals: u32) -> Stop {
    Stop::new(StopControl::Fixed(proposals)).unwrap()
}

/// Proposals per node.
pub(crate) fn per_node(k: f64) -> Result<Stop, Error> {
    Stop::new(StopControl::PerNode(k))
}

/// tergm's rule.
pub(crate) fn tergm(control: TergmControl) -> Stop {
    Stop::new(StopControl::Tergm(control)).unwrap()
}

/// The edges of `network` between nodes other than `deleted`, in its order,
/// renumbered as EpiModel's `delete_vertices()` does: node k becomes
/// k - #{deleted nodes < k}.
pub(crate) fn surviving_edges(network: &Network, deleted: &[u32]) -> Vec<Dyad> {
    let mut new_id: Vec<Option<u32>> = vec![None; network.n_nodes() as usize];
    let mut next = 0;
    for (v, id) in new_id.iter_mut().enumerate() {
        if !deleted.contains(&(v as u32)) {
            *id = Some(next);
            next += 1;
        }
    }
    network
        .edges()
        .iter()
        .filter_map(|d| {
            Some(Dyad::new(
                new_id[d.low() as usize]?,
                new_id[d.high() as usize]?,
            ))
        })
        .collect()
}
