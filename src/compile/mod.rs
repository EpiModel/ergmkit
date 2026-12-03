//! What a compiled model is made of: the attribute table, the terms and their
//! change statistics, models and their coefficients, and the linear
//! predictor's precomputed parts (computed on a two-node population, `pair`).
//!
//! [`ModelSpec`](crate::ModelSpec) builds these from data;
//! [`CompiledStergm`](crate::CompiledStergm) keeps them up to date between
//! steps, and the engine reads them.

pub(crate) mod attributes;
pub(crate) mod model;
pub(crate) mod pair;
pub(crate) mod parts;
pub(crate) mod term;
