//! Simulation of ERGMs and separable temporal ERGMs (STERGMs).
//!
//! It runs tergm's time step (discordTNT proposals, `Form(formation) +
//! Persist(persistence)`, tergm's adaptive number of Metropolis-Hastings
//! proposals), a separable variant of it, and exact draws from
//! dyad-independent ERGMs: statnet's simulations, for the terms it supports.
//! The same seed gives the same chain on Linux, macOS and Windows.
//!
//! The crate has one way in, as Stan does:
//! - **the language:** a model is data, a [`ModelSpec`] (its terms, the
//!   attributes they read, its structural zeros), which bindings build from a
//!   formula (JSON with the `serde` feature);
//! - **the compiled model:** [`CompiledStergm::new`] turns the specs, their
//!   coefficients, the nodes' attributes and a network into a model kept from
//!   step to step, and [`CompiledStergm::step`] runs a time step. Between
//!   steps it takes new coefficients, attributes, departures and arrivals.
//!   How it steps is its [`Control`]: tergm's chain, the separable step, or an
//!   exact draw ([`Mode`]), and how many proposals ([`StopControl`]).
//!   [`CompiledStergm::calibrate`] measures how many proposals per node its
//!   steps need ([`Calibration`]);
//! - **the support types:** [`Dyad`], the read-only [`Network`], [`Error`],
//!   and [`Rng`], the generator of the recorded chains (a step takes any
//!   `rand::Rng`, passed explicitly).
//!
//! Which sampler fits which model, with c from
//! [`CompiledStergm::calibrate`] (the wiki's "Choosing a sampler" says why):
//!
//! | case | [`Mode`] | [`StopControl`] |
//! |---|---|---|
//! | parity with tergm | `Chain` | `Tergm` (the default) |
//! | a dyad-independent persistence model | `Separable` | `PerNode(c)`; none if formation is dyad-independent too |
//! | a dyad-dependent persistence model | `Chain` | `PerNode(c)` |
//! | duration 1 (no persistence), dyad-independent formation | `Exact(Draw::Thinning)` | none |
//! | the same, categorical attributes making few node types | `Exact(Draw::Types)` (faster) | none |
//! | duration 1, dyad-dependent formation | `Chain`, `discordance_fraction` 0 | `PerNode(c)`, large |
//!
//! ```
//! use ergmkit::{AttrColumn, AttrSpec, CompiledStergm, Control, ModelSpec, Rng, SeedableRng, TermSpec};
//!
//! // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
//! // persistence: ~ edges
//! let age = AttrSpec::categorical("age.grp", &["1", "2", "3", "4", "5"]);
//! let formation = ModelSpec::new(
//!     vec![age],
//!     vec![
//!         TermSpec::Edges,
//!         TermSpec::NodeMatch { attr: "age.grp".into(), diff: false, levels: None },
//!         TermSpec::NodeFactor { attr: "age.grp".into() },
//!         TermSpec::Concurrent,
//!     ],
//! );
//! let persistence = ModelSpec::new(vec![], vec![TermSpec::Edges]);
//!
//! let n = 200;
//! let codes = AttrColumn::Codes((0..n).map(|v| v % 5).collect());
//! let mut model = CompiledStergm::new(
//!     (&formation, &[-5.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, -0.5]),
//!     Some((&persistence, &[3.0])),
//!     n,
//!     vec![("age.grp".into(), codes)],
//!     [],
//!     Control::default(),
//! )
//! .unwrap();
//! let mut rng = Rng::seed_from_u64(1);
//! let n_mh = model.step(&mut rng).unwrap();
//! assert!(n_mh >= 1_000); // tergm's MCMC.burnin.min
//! ```
//!
//! Inside, `compile` holds what a model is made of (the attribute table, the
//! terms and their change statistics, the linear predictor's precomputed
//! parts) and `engine` the algorithms that run on it (the within-step chain,
//! its proposals and stopping rules, the separable step, the exact draws).
//! The wiki (`docs/wiki`) walks through both.

pub mod calibration;
mod compile;
mod compiled;
mod dyad;
mod engine;
mod error;
mod math;
mod network;
mod rng;
pub mod spec;
#[cfg(test)]
mod tests;

pub use calibration::{Calibration, CalibrationReport};
pub use compiled::{CompiledStergm, Control, Draw, Mode};
pub use dyad::Dyad;
pub use engine::{StopControl, TergmControl};
pub use error::Error;
pub use network::Network;
pub use rng::{Rng, SeedableRng};
pub use spec::{AttrColumn, AttrSpec, BlockSpec, Columns, ModelSpec, TermSpec};

pub(crate) use compile::attrs::{Attributes, CatId, Categorical, Numeric};
pub(crate) use compile::model::{Coefs, Model, StergmCoefs, StergmModel};
pub(crate) use compile::parts::{Parts, StergmParts};
pub(crate) use engine::DynNet;
