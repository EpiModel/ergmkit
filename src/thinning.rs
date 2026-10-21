//! Exact draws from a dyad-independent ERGM by Poisson thinning.
//!
//! The method of EpiModelHIV-p's `simulate_dyadindep()` (EpiModel/EpiModelHIV-p
//! PR #417). Every dyad is an edge independently with probability
//! `p_ij = logistic(eta_ij)`, and:
//! - `eta_ij = c + a_i + a_j + g_ij`, from the terms' [`Split`]: `c` from the
//!   constant terms (`edges`), `a_i` from the nodal ones (`nodefactor`,
//!   `nodecov`), `g_ij` from the others (`nodematch`, `nodemix`, `absdiff`),
//!   bounded above by `B`;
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
//! by type, so numeric attributes (`nodecov`, `absdiff` on age) cost nothing
//! extra, unlike the draw by types ([`crate::draw_dyadindep`]), whose cost grows
//! with the square of the number of attribute tuples.

use crate::network::Network;
use crate::term::{Context, Split, Term};
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};

/// Walker's alias table: draws index k with probability `weights[k] / sum`.
/// Each slot holds its probability and its alias together: one cache line per
/// draw.
struct Alias {
    slots: Vec<(f64, u32)>,
}

impl Alias {
    fn new(weights: &[f64]) -> Self {
        let n = weights.len();
        let scale = n as f64 / weights.iter().sum::<f64>();
        // slot k: its scaled weight for now, its probability at the end
        let mut slots: Vec<(f64, u32)> = Vec::with_capacity(n);
        let mut small: Vec<u32> = Vec::with_capacity(n);
        let mut large: Vec<u32> = Vec::with_capacity(n);
        for (k, &w) in weights.iter().enumerate() {
            let p = w * scale;
            slots.push((p, k as u32));
            if p < 1.0 { small.push(k as u32) } else { large.push(k as u32) }
        }
        while let (Some(&s), Some(&l)) = (small.last(), large.last()) {
            small.pop();
            slots[s as usize].1 = l;
            let left = slots[l as usize].0 - (1.0 - slots[s as usize].0);
            slots[l as usize].0 = left;
            if left < 1.0 {
                large.pop();
                small.push(l);
            }
        }
        // what is left is 1 up to rounding
        for &k in small.iter().chain(&large) {
            slots[k as usize].0 = 1.0;
        }
        Self { slots }
    }

    fn sample(&self, rng: &mut Rng) -> u32 {
        let k = rng.below(self.slots.len() as u32);
        let (prob, alias) = self.slots[k as usize];
        if rng.unif() < prob { k } else { alias }
    }
}

/// Replaces the edges of `nw` with an exact draw from the dyad-independent
/// `model` with `coefs`, by Poisson thinning (see the module docs). Returns the
/// number of candidate pairs drawn.
///
/// # Errors
///
/// If a term has no [`Split`] (a dyad-dependent term), or the coefficients are
/// so large that the rate of candidates overflows.
#[allow(clippy::many_single_char_names)] // the module docs' notation
pub fn draw_dyadindep_thinned(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
) -> Result<u64, Error> {
    let n = nw.n_nodes();
    let values = coefs.values();
    let mut constant = 0.0;
    let mut nodal = vec![0.0; n as usize];
    let mut bound = 0.0;
    let zero_degrees = vec![0; n as usize];
    let ctx = Context { degrees: &zero_degrees, attrs };
    let mut start = 0;
    let mut changes = vec![0.0; model.len()];
    // the dyadic terms, the only ones evaluated per candidate (the nodal parts
    // are in `nodal`): fewer attribute lookups at random nodes
    let mut dyadic = Vec::new();
    for term in model.terms() {
        let range = start..start + term.len();
        start = range.end;
        let theta = &values[range.clone()];
        match term.split().ok_or(Error::NotDyadIndependent)? {
            Split::Constant if n >= 2 => {
                term.add_change(&ctx, Dyad::new(0, 1), false, &mut changes[range.clone()]);
                for (c, &t) in changes[range].iter().zip(theta) {
                    if *c != 0.0 {
                        constant += t * c;
                    }
                }
            }
            Split::Constant => {}
            Split::Nodal => {
                for (v, a) in nodal.iter_mut().enumerate() {
                    *a += term.node_eta(attrs, theta, v as u32);
                }
            }
            Split::Dyadic => {
                bound += term.eta_bound(attrs, theta);
                dyadic.push((term, range));
            }
        }
    }
    nw.clear();
    if n < 2 || constant == f64::NEG_INFINITY {
        return Ok(0);
    }

    let w: Vec<f64> = nodal.iter().map(|&a| a.exp()).collect();
    let total: f64 = w.iter().sum();
    // no node can have an edge (every weight 0), or the weights overflowed
    if total.is_nan() || total <= 0.0 {
        return Ok(0);
    }
    let log_c = constant + bound;
    let rate = log_c.exp() * total * total / 2.0;
    if !rate.is_finite() {
        return Err(Error::InvalidControl("thinning: the candidate rate overflows (coefficients too large)"));
    }
    let alias = Alias::new(&w);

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
        let mut eta = constant + nodal[i as usize] + nodal[j as usize];
        for (term, range) in &dyadic {
            let out = &mut changes[range.clone()];
            out.fill(0.0);
            term.add_change(&ctx, dyad, false, out);
            for (&c, &t) in out.iter().zip(&values[range.clone()]) {
                if c != 0.0 {
                    eta += t * c;
                }
            }
        }
        if eta == f64::NEG_INFINITY {
            continue;
        }
        let mu = if eta > 35.0 { eta } else { eta.exp().ln_1p() };
        let log_bound = log_c + nodal[i as usize] + nodal[j as usize];
        if rng.unif().ln() < mu.ln() - log_bound && !nw.contains(dyad) {
            nw.insert(dyad);
        }
    }
    Ok(candidates)
}
