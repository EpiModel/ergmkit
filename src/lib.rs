//! Simulation of ERGMs and separable temporal ERGMs (STERGMs).
//!
//! It runs tergm's time step (discordTNT proposals, `Form(formation) +
//! Persist(persistence)`, tergm's adaptive number of Metropolis-Hastings
//! proposals) and exact draws from dyad-independent ERGMs: statnet's
//! simulations, for the terms it supports. The same seed gives the same chain
//! on every platform (`tests/golden.rs`).
//!
//! The pieces:
//! - [`Network`]: an undirected network without loops, with uniform edge picks;
//! - [`Attributes`]: the node attributes the terms read;
//! - [`term::Term`]: a block of change statistics; a [`Model`] is a list of
//!   them, and [`Coefs`] its coefficients (-Inf for structural zeros);
//! - [`DynNet`]: a network evolving in time, and [`DynNet::step`], driven by a
//!   [`Proposal`] and a [`StopRule`] (tergm's rule or [`PerNode`]), and
//!   [`DynNet::step_separable`], persistence drawn exactly;
//! - [`Plan`] and [`Parts`]: a toggle's linear predictor split into a constant,
//!   a value per node and a table over node types, precomputed, plus the terms
//!   evaluated at each toggle; the step builds them at every call;
//! - [`CompiledStergm`]: a STERGM compiled for a simulation, its parts kept and
//!   updated in place between steps;
//! - [`draw_dyadindep`], [`draw_dyadindep_thinned`]: exact draws, by node
//!   types or by Poisson thinning;
//! - [`ModelSpec`]: a model as data, the language-agnostic description
//!   bindings build (JSON with the `serde` feature);
//! - [`Rng`]: the random number generator, passed explicitly.
//!
//! ```
//! use ergmkit::term::{DegRange, Edges, NodeFactor, NodeMatch};
//! use ergmkit::{Attributes, DiscordTnt, DynNet, Model, Rng, StergmModel, TergmControl, TergmStop};
//!
//! let n = 200;
//! let mut attrs = Attributes::new(n);
//! let age = attrs.insert("age.grp", 5, (0..n as u32).map(|v| v % 5).collect()).unwrap();
//! // formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
//! // persistence: ~ edges
//! let model = StergmModel {
//!     formation: Model::new()
//!         .with(Edges)
//!         .with(NodeMatch::new(age))
//!         .with(NodeFactor::new(age))
//!         .with(DegRange::concurrent()),
//!     persistence: Some(Model::new().with(Edges)),
//! };
//! let coefs = model.coefs(&[-5.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, -0.5], Some(&[3.0])).unwrap();
//!
//! let mut rng = Rng::seed_from(1);
//! let mut dn = DynNet::new(n as u32, []);
//! let proposal = DiscordTnt::new(0.5).unwrap();
//! let mut stop = TergmStop::new(TergmControl::default()).unwrap();
//! let n_mh = dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);
//! assert!(n_mh >= 1_000); // tergm's MCMC.burnin.min
//! ```

mod alias;
mod attrs;
mod compiled;
mod dyad;
mod dyadindep;
mod error;
mod math;
mod model;
mod network;
mod parts;
mod rng;
pub mod spec;
mod stergm;
pub mod term;
mod thinning;

pub use attrs::{AttrId, Attributes, Categorical, NumId, Numeric};
pub use compiled::CompiledStergm;
pub use dyad::Dyad;
pub use dyadindep::{DrawCache, draw_dyadindep, draw_dyadindep_cached};
pub use error::Error;
pub use model::{Coefs, Model};
pub use network::Network;
pub use parts::{MAX_TYPES, Part, Parts, Plan, StergmParts, TableAttr};
pub use rng::Rng;
pub use spec::{AttrColumn, AttrSpec, BlockSpec, ModelSpec, TermSpec};
pub use stergm::{
    AnyStop, DiscordTnt, DynNet, FixedSteps, PerNode, Proposal, Score, StergmCoefs, StergmModel, StopControl,
    StopRule, TergmControl, TergmStop, Toggle, WeightedTnt,
};
pub use thinning::draw_dyadindep_thinned;
