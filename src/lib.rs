//! Simulation of ERGMs and separable temporal ERGMs (STERGMs).
//!
//! It runs tergm's time step (discordTNT proposals, `Form(formation) +
//! Persist(persistence)`, tergm's adaptive number of Metropolis-Hastings
//! proposals), a separable variant of it, and exact draws from
//! dyad-independent ERGMs: statnet's simulations, for the terms it supports.
//! On one platform, with the same versions, the same seed gives the same
//! chain; across platforms and versions, chains sample the same distributions.
//!
//! The crate has one way in, as Stan does:
//! - **the language:** a model is data, a [`ModelSpec`] (its terms, the
//!   attributes they read, its structural zeros), which bindings build from a
//!   formula (JSON with the `serde` feature);
//! - **the compiled model:** [`CompiledStergm::new`] turns the specs and their
//!   coefficients ([`ModelInput`]), the nodes' attributes and a network into a
//!   model kept from step to step, and [`CompiledStergm::step`] runs a time
//!   step. Between steps it takes new coefficients and the population (its
//!   nodes' attributes and the network). How it steps is its [`Control`]:
//!   tergm's chain, the separable step, or an exact draw ([`Sampler`]), and
//!   how many proposals ([`StopControl`]).
//!   [`CompiledStergm::calibrate`] measures how many proposals per node its
//!   steps need ([`Calibration`]);
//! - **the support types:** [`Dyad`], the read-only [`Network`] and
//!   [`Error`]. A step takes any [`rand::Rng`], passed explicitly: the caller
//!   picks the generator and seeds it.
//!
//! Which sampler fits which model, with c from
//! [`CompiledStergm::calibrate`] (the wiki's "Choosing a sampler" says why):
//!
//! | case | [`Sampler`] | [`StopControl`] |
//! |---|---|---|
//! | parity with tergm | `Chain` | `Tergm` (the default) |
//! | a dyad-independent persistence model | `Separable` | `PerNode(c)`; none if formation is dyad-independent too |
//! | a dyad-dependent persistence model | `Chain` | `PerNode(c)` |
//! | duration 1 (no persistence), dyad-independent formation | `Exact(Draw::Thinning)` | none |
//! | the same, categorical attributes making few node types | `Exact(Draw::Types)` (faster) | none |
//! | duration 1, dyad-dependent formation | `Chain`, `discordance_fraction` 0 | `PerNode(c)`, large |
//!
//! Any generator that implements the re-exported [`rand::Rng`] works. The
//! example uses `rand_xoshiro`'s, which you add as a dependency (`rand_xoshiro
//! = "0.8"`, which shares `rand_core` with ergmkit's `rand` 0.10); it names
//! `SeedableRng` through ergmkit's re-export, so `rand` need not be a
//! dependency of its own.
//!
//! ```
//! use ergmkit::{
//!     AttributeColumn, AttributeSpec, CompiledStergm, Control, ModelInput, ModelSpec, TermSpec,
//! };
//! use ergmkit::rand::SeedableRng;
//! use rand_xoshiro::Xoshiro256StarStar;
//!
//! // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
//! // persistence: ~ edges
//! let age = AttributeSpec::categorical("age.grp", &["1", "2", "3", "4", "5"]);
//! let formation = ModelSpec::new(
//!     vec![age],
//!     vec![
//!         TermSpec::Edges,
//!         TermSpec::nodematch("age.grp"),
//!         TermSpec::nodefactor("age.grp"),
//!         TermSpec::Concurrent,
//!     ],
//! );
//! let persistence = ModelSpec::new(vec![], vec![TermSpec::Edges]);
//!
//! let n = 200;
//! let codes = AttributeColumn::Codes((0..n).map(|v| v % 5).collect());
//! let mut model = CompiledStergm::new(
//!     ModelInput::new(&formation, &[-5.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, -0.5]),
//!     Some(ModelInput::new(&persistence, &[3.0])),
//!     n,
//!     vec![("age.grp".into(), codes)],
//!     [],
//!     Control::default(),
//! )
//! .unwrap();
//! let mut rng = Xoshiro256StarStar::seed_from_u64(1);
//! let n_mh = model.step(&mut rng).unwrap();
//! assert!(n_mh >= 1_000); // tergm's MCMC.burnin.min
//! ```
//!
//! Inside, `compile` holds what a model is made of (the attribute table, the
//! terms and their change statistics, the linear predictor's precomputed
//! parts) and `engine` the algorithms that run on it (the within-step chain,
//! its proposals and stopping rules, the separable step, the exact draws).
//! The [wiki](https://github.com/EpiModel/ergmkit/tree/main/docs/wiki) walks
//! through both.
//!
//! The enums that may grow ([`Error`], [`TermSpec`], [`Sampler`], [`Draw`],
//! [`StopControl`]) are non-exhaustive: a `match` on one needs a wildcard arm.
//! With the `serde` feature, the specs, the controls and the calibration's
//! settings read and write as data, and its report writes.

pub mod calibration;
mod compile;
mod compiled;
mod dyad;
mod engine;
mod error;
mod math;
mod network;
pub mod spec;
#[cfg(test)]
mod tests;

pub use calibration::{Calibration, CalibrationReport, Candidate, Flow, FlowDirection};
pub use compiled::{CompiledStergm, Control, Draw, ModelInput, Sampler};
pub use dyad::Dyad;
pub use engine::{StopControl, TergmControl};
pub use error::Error;
pub use network::Network;
pub use spec::{
    AttributeColumn, AttributeSpec, BlockSpec, Columns, ModelSpec, SPEC_VERSION, TermSpec,
};

/// The `rand` crate ergmkit is built with. The caller's generator must
/// implement this `rand` major's `Rng`: [`CompiledStergm::step`] and
/// [`CompiledStergm::calibrate`] take an `impl rand::Rng`, which a generator
/// of another major version does not implement. Name `rand` through this
/// re-export or depend on the same version.
pub use rand;

/// The README's Rust examples, compiled and run as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

pub(crate) use compile::attributes::{Attributes, Categorical, CategoricalId, Numeric};
pub(crate) use compile::model::{Coefs, Model, StergmCoefs, StergmModel};
pub(crate) use compile::parts::{EtaParts, StergmEtaParts};
pub(crate) use engine::DynamicNetwork;
