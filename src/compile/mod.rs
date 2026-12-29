//! What a compiled model is made of: the attribute table, the terms and their
//! change statistics, models and their coefficients, and the linear
//! predictor's precomputed parts (computed on a two-node population, `pair`).
//!
//! [`ModelSpec`](crate::ModelSpec) builds these from data;
//! [`CompiledStergm`](crate::CompiledStergm) keeps them up to date between
//! steps, and the engine reads them.

/// The largest magnitude of a finite coefficient and of a numeric value, 2^32.
pub(crate) const MAX_INPUT_MAGNITUDE: f64 = 4_294_967_296.0;

/// The largest change statistic a term may compute from accepted values, 2^128.
pub(crate) const MAX_CHANGE: f64 =
    MAX_INPUT_MAGNITUDE * MAX_INPUT_MAGNITUDE * MAX_INPUT_MAGNITUDE * MAX_INPUT_MAGNITUDE;

pub(crate) mod attributes;
pub(crate) mod model;
pub(crate) mod pair;
pub(crate) mod parts;
pub(crate) mod term;
