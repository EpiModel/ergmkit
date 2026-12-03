//! Tests of the crate's internals: reference chains as recorded digests,
//! exact distributions of small networks, the parts against per-term change
//! statistics, the exact draws, and the compiled model against the engine.
//! The public API's tests are in `tests/`.

mod calibration;
mod compiled;
mod distribution;
mod golden;
mod parts;
mod spec;
mod thinning;
mod weighted;

use crate::engine::{Proposal, Stop};
use crate::{
    Attributes, DynamicNetwork, Error, StergmCoefs, StergmEtaParts, StergmModel, StopControl,
    TergmControl,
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
