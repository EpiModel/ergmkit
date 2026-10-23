//! Exact draws from a dyad-independent ERGM by Poisson thinning.
//!
//! The method of EpiModelHIV-p's `simulate_dyadindep()` (EpiModel/EpiModelHIV-p
//! PR #417). Every dyad is an edge independently with probability
//! `p_ij = logistic(eta_ij)`, and:
//! - `eta_ij = c + a_i + a_j + g_ij`, from the model's [`Parts`]: `c` the
//!   constant, `a_i` the nodal values (`nodefactor`, `nodecov`), `g_ij` the
//!   table and the remainder (`nodematch`, `nodemix`, `absdiff`), bounded above
//!   by `B` (the table's largest cell plus the remainder terms' bounds);
//! - an edge with probability `p` is a Poisson count of rate
//!   `mu = -ln(1 - p) = ln(1 + exp(eta))` being at least 1, and
//!   `mu <= exp(eta) <= exp(c + B) w_i w_j` with `w = exp(a)`;
//! - so candidates arrive as a Poisson process of rate `exp(c + B) W^2 / 2`
//!   over ordered pairs drawn proportionally to `w_i w_j` (`W` the sum of `w`),
//!   which gives each dyad a `Poisson(exp(c + B) w_i w_j)` count of candidates;
//!   each is kept with probability `mu_ij / (exp(c + B) w_i w_j)`, leaving each
//!   dyad a `Poisson(mu_ij)` count, independently. A dyad with a kept candidate
//!   is an edge, which happens with probability `1 - exp(-mu_ij) = p_ij`.
//!
//! Cost: `O(n_nodes + candidates)`, the candidates about
//! `exp(B) / mean(exp(g))` times the edges. There is no grouping of the nodes
//! by all their attributes, so numeric attributes (`nodecov`, `absdiff` on age)
//! cost nothing extra, unlike the draw by types ([`crate::draw_dyadindep`]),
//! whose cost grows with the square of the number of attribute tuples.

use crate::alias::Alias;
use crate::math::log1p_exp;
use crate::network::Network;
use crate::parts::{Part, Parts};
use crate::term::{Context, Term};
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};

/// Replaces the edges of `nw` with an exact draw from the dyad-independent
/// `model` with `coefs`, by Poisson thinning (see the module docs). Returns the
/// number of candidate pairs drawn.
///
/// # Errors
///
/// If a term has no [`Split`](crate::term::Split) (a dyad-dependent term), or
/// the coefficients are so large that the rate of candidates overflows.
#[allow(clippy::many_single_char_names)] // the module docs' notation
pub fn draw_dyadindep_thinned(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
) -> Result<u64, Error> {
    if model.terms().any(|t| t.split().is_none()) {
        return Err(Error::NotDyadIndependent);
    }
    let parts = Parts::new(model, attrs, coefs);
    // the bound of g: the table's largest cell, and the remainder's bounds
    let table = parts.table();
    let mut bound =
        if table.is_empty() { 0.0 } else { table.iter().copied().fold(f64::NEG_INFINITY, f64::max) };
    for (term, range) in parts.terms_of(model, Part::Residual) {
        bound += term.eta_bound(attrs, &coefs.values()[range]);
    }
    nw.clear();
    let n = nw.n_nodes();
    let constant = parts.constant();
    if n < 2 || constant == f64::NEG_INFINITY || bound == f64::NEG_INFINITY {
        return Ok(0);
    }
    let nodal = parts.nodal();
    let w: Vec<f64> = nodal.iter().map(|&a| a.exp()).collect();
    let total: f64 = w.iter().sum();
    // no node can have an edge (every weight 0), or the weights overflowed
    if total.is_nan() || total <= 0.0 {
        return Ok(0);
    }
    let log_c = constant + bound;
    let rate = log_c.exp() * total * total / 2.0;
    if !rate.is_finite() {
        return Err(Error::Unsupported("thinning: the candidate rate overflows (coefficients too large)"));
    }
    let alias = Alias::new(&w);
    let zero_degrees = vec![0; n as usize];
    let ctx = Context { degrees: &zero_degrees, attrs };
    let mut scratch = vec![0.0; model.len()];

    // the candidates are the arrivals of a Poisson process on [0, rate]
    let mut candidates = 0;
    let mut t = -rng.unif().ln();
    while t <= rate {
        candidates += 1;
        let (i, j) = (alias.sample(rng), alias.sample(rng));
        t -= rng.unif().ln();
        if i == j {
            continue;
        }
        let dyad = Dyad::new(i, j);
        let eta = parts.eta(model, &ctx, dyad, false, &mut scratch);
        if eta == f64::NEG_INFINITY {
            continue;
        }
        let log_bound = log_c + nodal[i as usize] + nodal[j as usize];
        if rng.unif().ln() < log1p_exp(eta).ln() - log_bound && !nw.contains(dyad) {
            nw.insert(dyad);
        }
    }
    Ok(candidates)
}
