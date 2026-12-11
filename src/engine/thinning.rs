//! Exact draws from a dyad-independent ERGM by Poisson thinning.
//!
//! The method of EpiModelHIV-p's `simulate_dyadindep()` (EpiModel/EpiModelHIV-p
//! PR #417). Every dyad is an edge independently with probability
//! `p_ij = logistic(eta_ij)`, and:
//! - `eta_ij = c + a_i + a_j + T[t_i, t_j] + r(i, j)`, from the model's
//!   [`EtaParts`], in their module's notation: `c` the constant, `a_i` the
//!   nodal values (`nodefactor`, `nodecov`), `T + r` the table and the
//!   remainder (`nodematch`, `nodemix`, `absdiff`), bounded above by `B` (the
//!   table's largest cell plus the remainder terms' bounds);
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
//! The weights are computed as `exp(a_i - max a)`, the factor `exp(2 max a)`
//! moved into `exp(c + B)`, and the rate in log space: a large constant that
//! cancels large nodal values leaves every weight representable. A draw in
//! which a node of finite `a_i` would still get a weight of 0 is refused. The
//! scale `c + B + 2 max a` is raised by a bound on the rounding error of these
//! sums, so that it stays above every dyad's eta as computed: coefficients so
//! large that the error would matter make the rate too large, and are refused.
//!
//! Cost: `O(n_nodes + candidates)`, the candidates about
//! `exp(B) / mean(exp(T + r))` times the edges. There is no grouping of the
//! nodes by all their attributes, so numeric attributes (`nodecov`, `absdiff`
//! on age) cost nothing extra, unlike the draw by types (`dyadindep`), whose
//! cost grows with the square of the number of attribute tuples.

#[cfg(test)]
use crate::Coefs;
use crate::compile::parts::{EtaParts, Part};
use crate::compile::term::{NetworkView, Term};
use crate::math::log1p_exp;
use crate::network::Network;
use crate::{Attributes, Dyad, Error, Model};
use rand::{Rng, RngExt};
use rand_distr::weighted::WeightedAliasIndex;
use rand_distr::{Distribution, Exp1};

/// The most candidates per dyad a draw may expect. The rate is the expected
/// number of candidates, one loop turn each, so a finite but huge rate would
/// never end. Per dyad, it is about exp of eta's upper bound: 1e6 is a bound
/// near 14, where every dyad is an edge but a few in a million, or looser
/// than the model by as much; the draw then costs a million passes over the
/// dyads. The tests' models stay below 4. A large network is slow well below
/// this: it only refuses what cannot be meant.
const MAX_CANDIDATES_PER_DYAD: f64 = 1e6;

/// Whether every term of `model` splits into parts (constant, nodal, table or
/// a bounded remainder), so that it can be drawn by thinning: every
/// dyad-independent term does.
pub(crate) fn can_draw(model: &Model) -> bool {
    model.terms().all(|t| t.split().is_some())
}

/// Replaces the edges of `network` with an exact draw from the dyad-independent
/// `model` with `coefs`, by Poisson thinning: [`draw_thinned`] on parts built
/// for the call.
///
/// # Errors
///
/// As [`draw_thinned`].
#[cfg(test)]
pub(crate) fn draw_dyadindep_thinned(
    network: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    rng: &mut (impl Rng + ?Sized),
) -> Result<u64, Error> {
    if !can_draw(model) {
        return Err(Error::NotDyadIndependent);
    }
    draw_thinned(
        network,
        model,
        &EtaParts::new(model, attributes, coefs),
        attributes,
        rng,
    )
}

/// Replaces the edges of `network` with an exact draw from the dyad-independent
/// `model`, by Poisson thinning on its `parts` (see the module docs). Returns
/// the number of candidate pairs drawn.
///
/// # Errors
///
/// If a term has no [`Split`](crate::compile::term::Split) (a dyad-dependent
/// term); if a numeric term's statistic times its coefficient overflows, or a
/// part of the predictor overflowed to NaN; if the coefficients
/// are so large that the rate of candidates overflows or passes
/// [`MAX_CANDIDATES_PER_DYAD`] per dyad, or the nodal values so far apart that
/// a node's scaled weight underflows to 0 (both include coefficients so large
/// that the sums' rounding error, added to the bound, makes the rate too
/// large). `network` is then left as it was.
#[allow(clippy::many_single_char_names)] // the module docs' notation
pub(crate) fn draw_thinned(
    network: &mut Network,
    model: &Model,
    parts: &EtaParts,
    attributes: &Attributes,
    rng: &mut (impl Rng + ?Sized),
) -> Result<u64, Error> {
    if !can_draw(model) {
        return Err(Error::NotDyadIndependent);
    }
    let coefs = parts.coefs();
    if !model
        .terms_with_ranges()
        .all(|(term, range)| term.is_representable(attributes, &coefs.values()[range]))
    {
        return Err(Error::Unsupported(
            "thinning: a numeric term's statistic times its coefficient overflows",
        ));
    }
    // the bound of T + r: the table's largest cell, and the remainder's bounds
    let table = parts.table();
    let mut bound = if table.is_empty() {
        0.0
    } else {
        table.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    };
    for (term, range) in parts.terms_of(model, Part::Residual) {
        bound += term.eta_bound(attributes, &coefs.values()[range]);
    }
    let n = network.n_nodes();
    let constant = parts.constant();
    let nodal = parts.nodal();
    // a part that overflowed to NaN (+Inf minus +Inf) has no predictor to draw
    // from; f64::max would skip it below and read the rest as -Inf
    if constant.is_nan() || bound.is_nan() || nodal.iter().chain(table).any(|x| x.is_nan()) {
        return Err(Error::Unsupported(
            "thinning: the linear predictor overflows (coefficients times attributes too large)",
        ));
    }
    if n < 2 || constant == f64::NEG_INFINITY || bound == f64::NEG_INFINITY {
        network.clear();
        return Ok(0);
    }
    // the weights are scaled by exp(-max a): the largest is 1, none underflows
    // because a large constant cancels large nodal values
    let max_nodal = nodal.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // no node can have an edge: every nodal value is -Inf
    if max_nodal == f64::NEG_INFINITY {
        network.clear();
        return Ok(0);
    }
    if max_nodal == f64::INFINITY {
        return Err(Error::Unsupported(
            "thinning: the node weights are not valid",
        ));
    }
    let w: Vec<f64> = nodal.iter().map(|&a| (a - max_nodal).exp()).collect();
    // a finite nodal value whose weight rounds to 0 would never be proposed
    if nodal
        .iter()
        .zip(&w)
        .any(|(&a, &weight)| a.is_finite() && weight == 0.0)
    {
        return Err(Error::Unsupported(
            "thinning: the nodal values span too wide a range to draw every node",
        ));
    }
    let total: f64 = w.iter().sum();
    // log of the scale of the candidates' rates, exp(c + B) exp(2 max a): a
    // large constant cancels the nodal scale first, so B is not rounded away,
    // and the bound is raised by the rounding error any order of these sums
    // can make, so that it stays above every dyad's eta as computed
    let log_c = ((constant + max_nodal) + max_nodal)
        + bound
        + rounding_slack(model, parts, attributes, max_nodal);
    let log_rate = log_c + 2.0 * total.ln() - std::f64::consts::LN_2;
    // before the network is cleared: the error leaves it as it was
    let n_dyads = f64::from(n) * (f64::from(n) - 1.0) / 2.0;
    if log_rate.is_nan() || log_rate > (MAX_CANDIDATES_PER_DYAD * n_dyads).ln() {
        return Err(Error::Unsupported(
            "thinning: the candidate rate overflows or is too large (coefficients too large)",
        ));
    }
    let rate = log_rate.exp();
    let alias = WeightedAliasIndex::new(w)
        .map_err(|_| Error::Unsupported("thinning: the node weights are not valid"))?;
    network.clear();
    // no degrees: the terms that read them have no split, so never get here
    let network_view = NetworkView {
        degrees: &[],
        attributes,
    };
    let mut changes = vec![0.0; model.len()];

    // the candidates are the arrivals of a Poisson process on [0, rate]
    let mut candidates = 0;
    let mut t: f64 = rng.sample(Exp1);
    while t <= rate {
        candidates += 1;
        let (i, j) = (alias.sample(rng) as u32, alias.sample(rng) as u32);
        t += rng.sample::<f64, _>(Exp1);
        if i == j {
            continue;
        }
        let dyad = Dyad::new(i, j);
        let eta = parts.eta(model, &network_view, dyad, false, &mut changes);
        if eta == f64::NEG_INFINITY {
            continue;
        }
        // the log of the dyad's rate of candidates, as the rate's scale and weights give it
        let log_bound = log_c + (nodal[i as usize] - max_nodal) + (nodal[j as usize] - max_nodal);
        // the bound is at least the hazard, up to rounding
        let accept = (log1p_exp(eta).ln() - log_bound).exp().min(1.0);
        if rng.random_bool(accept) && !network.contains(dyad) {
            network.insert(dyad);
        }
    }
    Ok(candidates)
}

/// An upper bound on the rounding error of a dyad's eta, or of the scale of
/// the candidates' rates, summed in any order, for the dyads whose eta can
/// come near the bound. Let `M` be the magnitude of the bound's own terms: the
/// constant, twice the largest nodal value, the table's largest cell and the
/// remainder's finite bounds. A dyad with a term much larger than `M` in
/// magnitude has an eta far below the bound, so a near dyad's terms sum to at
/// most a few `M` in magnitude: a very negative cell or nodal value, which
/// cannot raise the bound, does not widen it. Each sum rounds once per term
/// added, and the two sums compared make it twice.
fn rounding_slack(model: &Model, parts: &EtaParts, attributes: &Attributes, max_nodal: f64) -> f64 {
    let coefs = parts.coefs();
    let table_largest = parts
        .table()
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let table_magnitude = if table_largest.is_finite() {
        table_largest.abs()
    } else {
        0.0
    };
    let residual_magnitude: f64 = parts
        .terms_of(model, Part::Residual)
        .map(|(term, range)| term.eta_bound(attributes, &coefs.values()[range]).abs())
        .filter(|magnitude| magnitude.is_finite())
        .sum();
    let magnitude =
        parts.constant().abs() + 2.0 * max_nodal.abs() + table_magnitude + residual_magnitude;
    let n_additions = (model.len() + 4) as f64;
    // a near dyad's terms: at most about 4 M in magnitude
    2.0 * n_additions * f64::EPSILON * 4.0 * magnitude
}
