//! A TNT proposal whose non-edges are drawn by propensity (experiment).
//!
//! TNT proposes a non-edge uniformly among all D dyads. In a sparse model whose
//! dyads differ widely in edge probability, the dyads that hold most edges are
//! then proposed rarely: a dyad of probability p relaxes in about 2 D p
//! proposals, millions in EpiModelHIV-p's one-off network at 100k nodes
//! (epimodel-libergm's `R/experiments/ooff-mixing-theory.R`). [`WeightedTnt`] keeps TNT's edge
//! branch (half the time, an edge drawn uniformly) and draws the dyad of the
//! other branch from weights per pair of node types: the expected edges of the
//! pair under the model's dyad-independent terms, mixed with a uniform dyad so
//! that every dyad can be proposed. The MH ratio uses the exact forward and
//! backward proposal probabilities, so the chain's target is unchanged. Every
//! edge is then proposed for removal at 0.5 / E per proposal, and every dyad
//! relaxes in about 2E proposals, whatever its propensity.
//!
//! ergm's stratified TNT (the `strat` hint) is different: it draws a pair of
//! types first, then an edge *of that pair*. With pairs fine enough to capture
//! the propensities, most pairs expect far less than one edge, and an edge in
//! such a pair is proposed for removal only when its pair is drawn.

use super::DynNet;
use super::proposal::{Proposal, Toggle};
use crate::dyadindep::Types;
use crate::network::Network;
use crate::term::{Context, Term};
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};

/// Walker's alias table: draws index k with probability `weights[k] / sum`.
#[derive(Clone, Debug)]
struct Alias {
    prob: Vec<f64>,
    alias: Vec<u32>,
}

impl Alias {
    fn new(weights: &[f64]) -> Self {
        let n = weights.len();
        let total: f64 = weights.iter().sum();
        let mut scaled: Vec<f64> = weights.iter().map(|w| w * n as f64 / total).collect();
        let mut prob = vec![1.0; n];
        let mut alias: Vec<u32> = (0..n as u32).collect();
        let (mut small, mut large): (Vec<usize>, Vec<usize>) = (0..n).partition(|&k| scaled[k] < 1.0);
        while let (Some(s), Some(&l)) = (small.pop(), large.last()) {
            prob[s] = scaled[s];
            alias[s] = l as u32;
            scaled[l] -= 1.0 - scaled[s];
            if scaled[l] < 1.0 {
                large.pop();
                small.push(l);
            }
        }
        Self { prob, alias }
    }

    fn sample(&self, rng: &mut Rng) -> usize {
        let k = rng.below(self.prob.len() as u32) as usize;
        if rng.unif() < self.prob[k] { k } else { self.alias[k] as usize }
    }
}

/// TNT with the non-edge branch drawn by propensity; see the module docs.
#[derive(Clone, Debug)]
pub struct WeightedTnt {
    type_of: Vec<u32>,
    members: Vec<Vec<u32>>,
    n_types: usize,
    /// the pairs of types (a <= b) with a positive weight
    pairs: Vec<(u32, u32)>,
    alias: Alias,
    /// per pair of types (both orders), the probability of each of its dyads
    /// in the weighted branch, and its edge probability under the weights' model
    q_dyad: Vec<f64>,
    p_dyad: Vec<f64>,
    uniform: f64,
    n_dyads: f64,
    expected_edges: f64,
}

impl WeightedTnt {
    /// The weights of the pairs of node types from the dyad-independent terms
    /// of `model` with `coefs` (their expected edges; the dyad-dependent terms
    /// are left out), mixed with a uniform dyad with probability `uniform`.
    ///
    /// # Errors
    ///
    /// If `uniform` is not in (0, 1], or no pair of types has a positive weight.
    pub fn new(model: &Model, coefs: &Coefs, attrs: &Attributes, uniform: f64) -> Result<Self, Error> {
        if !(uniform > 0.0 && uniform <= 1.0) {
            return Err(Error::InvalidControl("uniform must be in (0, 1]"));
        }
        let types = Types::of(attrs, model);
        let n_types = types.len();
        // representatives: node t has the attributes of type t, and so does
        // node n_types + t (the other end of a dyad within type t)
        let reps: Vec<u32> = (0..2 * n_types).map(|t| types.members(t % n_types)[0]).collect();
        let rep_attrs = attrs.subset(&reps);
        let zero_degrees = vec![0; 2 * n_types];
        let ctx = Context { degrees: &zero_degrees, attrs: &rep_attrs };
        let mut changes = vec![0.0; model.len()];
        let values = coefs.values();
        let n = attrs.n_nodes() as f64;
        let n_dyads = n * (n - 1.0) / 2.0;

        let mut pairs = Vec::new();
        let mut weights = Vec::new();
        let mut p_dyad = vec![0.0; n_types * n_types];
        for a in 0..n_types {
            let size_a = types.members(a).len() as f64;
            for b in a..n_types {
                let size_b = types.members(b).len() as f64;
                let pair_dyads = if a == b { size_a * (size_a - 1.0) / 2.0 } else { size_a * size_b };
                if pair_dyads == 0.0 {
                    continue;
                }
                let rep = Dyad::new(a as u32, if a == b { (n_types + a) as u32 } else { b as u32 });
                changes.fill(0.0);
                let mut eta = 0.0;
                let mut start = 0;
                for term in model.terms() {
                    let range = start..start + term.len();
                    start = range.end;
                    if !term.is_dyad_independent() {
                        continue;
                    }
                    term.add_change(&ctx, rep, false, &mut changes[range.clone()]);
                    for s in range {
                        if changes[s] != 0.0 {
                            eta += values[s] * changes[s];
                        }
                    }
                }
                let p = if eta == f64::NEG_INFINITY { 0.0 } else { 1.0 / (1.0 + (-eta).exp()) };
                p_dyad[a * n_types + b] = p;
                p_dyad[b * n_types + a] = p;
                if p > 0.0 {
                    pairs.push((a as u32, b as u32));
                    weights.push(pair_dyads * p);
                }
            }
        }
        let expected_edges: f64 = weights.iter().sum();
        if pairs.is_empty() || expected_edges <= 0.0 {
            return Err(Error::InvalidControl("no pair of node types has a positive weight"));
        }
        let mut q_dyad = vec![0.0; n_types * n_types];
        for (&(a, b), &w) in pairs.iter().zip(&weights) {
            let (a, b) = (a as usize, b as usize);
            let (size_a, size_b) = (types.members(a).len() as f64, types.members(b).len() as f64);
            let pair_dyads = if a == b { size_a * (size_a - 1.0) / 2.0 } else { size_a * size_b };
            let q = (1.0 - uniform) * w / expected_edges / pair_dyads;
            q_dyad[a * n_types + b] = q;
            q_dyad[b * n_types + a] = q;
        }
        Ok(Self {
            type_of: types.type_of().to_vec(),
            members: (0..n_types).map(|t| types.members(t).to_vec()).collect(),
            n_types,
            alias: Alias::new(&weights),
            pairs,
            q_dyad,
            p_dyad,
            uniform,
            n_dyads,
            expected_edges,
        })
    }

    /// The probability of proposing `dyad` in the non-edge branch.
    fn q(&self, dyad: Dyad) -> f64 {
        let (i, j) = dyad.nodes();
        let pair = self.type_of[i as usize] as usize * self.n_types + self.type_of[j as usize] as usize;
        self.uniform / self.n_dyads + self.q_dyad[pair]
    }

    /// The edge probability of `dyad` under the weights' model (the
    /// dyad-independent terms).
    pub fn dyad_prob(&self, dyad: Dyad) -> f64 {
        let (i, j) = dyad.nodes();
        self.p_dyad[self.type_of[i as usize] as usize * self.n_types + self.type_of[j as usize] as usize]
    }

    /// The expected number of edges under the weights' model.
    pub fn expected_edges(&self) -> f64 {
        self.expected_edges
    }

    /// The number of node types.
    pub fn n_types(&self) -> usize {
        self.n_types
    }

    fn sample(&self, nw: &Network, rng: &mut Rng) -> Dyad {
        if rng.unif() < self.uniform {
            return nw.random_dyad(rng);
        }
        let (a, b) = self.pairs[self.alias.sample(rng)];
        let mem_a = &self.members[a as usize];
        if a == b {
            let m = mem_a.len() as u32;
            let r1 = rng.below(m);
            let mut r2 = rng.below(m - 1);
            if r2 >= r1 {
                r2 += 1;
            }
            Dyad::new(mem_a[r1 as usize], mem_a[r2 as usize])
        } else {
            let mem_b = &self.members[b as usize];
            Dyad::new(
                mem_a[rng.below(mem_a.len() as u32) as usize],
                mem_b[rng.below(mem_b.len() as u32) as usize],
            )
        }
    }
}

impl Proposal for WeightedTnt {
    fn propose(&self, dn: &DynNet, rng: &mut Rng) -> Toggle {
        let nw = &dn.y;
        let edges = nw.n_edges() as f64;
        let (dyad, in_network) = if nw.n_edges() == 0 || rng.unif() < 0.5 {
            let dyad = self.sample(nw, rng);
            (dyad, nw.contains(dyad))
        } else {
            (nw.random_edge(rng), true)
        };
        let q = self.q(dyad);
        let (forward, backward) = if in_network {
            (0.5 / edges + 0.5 * q, if nw.n_edges() == 1 { q } else { 0.5 * q })
        } else {
            (if nw.n_edges() == 0 { q } else { 0.5 * q }, 0.5 / (edges + 1.0) + 0.5 * q)
        };
        Toggle {
            dyad,
            in_network,
            in_discord: dn.discord.contains(dyad),
            logratio: (backward / forward).ln(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alias_draws_in_proportion() {
        let weights = [1.0, 0.0, 3.0, 6.0];
        let alias = Alias::new(&weights);
        let mut rng = Rng::seed_from(1);
        let mut counts = [0u32; 4];
        for _ in 0..100_000 {
            counts[alias.sample(&mut rng)] += 1;
        }
        assert_eq!(counts[1], 0);
        for (k, &w) in weights.iter().enumerate() {
            let expected = 100_000.0 * w / 10.0;
            assert!((f64::from(counts[k]) - expected).abs() < 5.0 * expected.sqrt().max(1.0), "{counts:?}");
        }
    }
}
