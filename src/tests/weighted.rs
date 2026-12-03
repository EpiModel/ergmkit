//! A TNT proposal whose non-edges are drawn by propensity (experiment).
//!
//! TNT proposes a non-edge uniformly among all D dyads. In a sparse model whose
//! dyads differ widely in edge probability, the dyads that hold most edges are
//! then proposed rarely: a dyad of probability p relaxes in about 2 D p
//! proposals, millions in an EpiModel HIV model's one-off network at 100k
//! nodes. [`WeightedTnt`] keeps TNT's edge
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

use crate::DynamicNetwork;
use crate::compile::pair::NodePair;
use crate::compile::term::Term;
use crate::engine::dyadindep::Types;
use crate::engine::{Proposal, Toggle};
use crate::math::{eta_from, logistic};
use crate::network::Network;
use crate::{Attributes, Coefs, Dyad, Error, Model};
use rand::{Rng, RngExt};
use rand_distr::Distribution;
use rand_distr::weighted::WeightedAliasIndex;

/// TNT with the non-edge branch drawn by propensity; see the module docs.
#[derive(Clone, Debug)]
pub(crate) struct WeightedTnt {
    type_of: Vec<u32>,
    members: Vec<Vec<u32>>,
    n_types: usize,
    /// the pairs of types (a <= b) with a positive weight
    pairs: Vec<(u32, u32)>,
    alias: WeightedAliasIndex<f64>,
    /// per pair of types (both orders), the probability of each of its dyads
    /// in the weighted branch
    q_dyad: Vec<f64>,
    uniform: f64,
    n_dyads: f64,
}

impl WeightedTnt {
    /// The weights of the pairs of node types from the dyad-independent terms
    /// of `model` with `coefs` (their expected edges; the dyad-dependent terms
    /// are left out), mixed with a uniform dyad with probability `uniform`.
    ///
    /// # Errors
    ///
    /// If `uniform` is not in (0, 1], no pair of types has a positive weight,
    /// or as [`Types::of`].
    pub fn new(
        model: &Model,
        coefs: &Coefs,
        attributes: &Attributes,
        uniform: f64,
    ) -> Result<Self, Error> {
        if !(uniform > 0.0 && uniform <= 1.0) {
            return Err(Error::InvalidControl("uniform must be in (0, 1]"));
        }
        let types = Types::of(attributes, model)?;
        let n_types = types.len();
        let mut pair = NodePair::new(attributes);
        let mut changes = vec![0.0; model.len()];
        let values = coefs.values();
        let n = attributes.n_nodes() as f64;
        let n_dyads = n * (n - 1.0) / 2.0;

        let mut pairs = Vec::new();
        let mut weights = Vec::new();
        for a in 0..n_types {
            for b in a..n_types {
                let pair_dyads = types.pair_dyads(a, b) as f64;
                if pair_dyads == 0.0 {
                    continue;
                }
                pair.set_node(0, attributes, types.representative(a));
                pair.set_node(1, attributes, types.representative(b));
                changes.fill(0.0);
                let mut eta = 0.0;
                for (term, range) in model
                    .terms_with_ranges()
                    .filter(|(t, _)| t.is_dyad_independent())
                {
                    pair.add_change(term, &mut changes[range.clone()]);
                    eta = eta_from(eta, &changes[range.clone()], &values[range]);
                }
                let p = logistic(eta);
                if p > 0.0 {
                    pairs.push((a as u32, b as u32));
                    weights.push(pair_dyads * p);
                }
            }
        }
        let expected_edges: f64 = weights.iter().sum();
        if pairs.is_empty() || expected_edges <= 0.0 {
            return Err(Error::Unsupported(
                "no pair of node types has a positive weight",
            ));
        }
        let mut q_dyad = vec![0.0; n_types * n_types];
        for (&(a, b), &w) in pairs.iter().zip(&weights) {
            let (a, b) = (a as usize, b as usize);
            let q = (1.0 - uniform) * w / expected_edges / types.pair_dyads(a, b) as f64;
            q_dyad[a * n_types + b] = q;
            q_dyad[b * n_types + a] = q;
        }
        Ok(Self {
            type_of: types.type_of().to_vec(),
            members: (0..n_types).map(|t| types.members(t).to_vec()).collect(),
            n_types,
            alias: WeightedAliasIndex::new(weights)
                .map_err(|_| Error::Unsupported("the pair weights are not valid"))?,
            pairs,
            q_dyad,
            uniform,
            n_dyads,
        })
    }

    /// The probability of proposing `dyad` in the non-edge branch.
    fn q(&self, dyad: Dyad) -> f64 {
        let (i, j) = dyad.nodes();
        let pair =
            self.type_of[i as usize] as usize * self.n_types + self.type_of[j as usize] as usize;
        self.uniform / self.n_dyads + self.q_dyad[pair]
    }

    fn sample(&self, network: &Network, rng: &mut (impl Rng + ?Sized)) -> Dyad {
        if rng.random_bool(self.uniform) {
            return network.random_dyad(rng);
        }
        let (a, b) = self.pairs[self.alias.sample(rng)];
        let mem_a = &self.members[a as usize];
        if a == b {
            let m = mem_a.len() as u32;
            let r1 = rng.random_range(0..m);
            let mut r2 = rng.random_range(0..m - 1);
            if r2 >= r1 {
                r2 += 1;
            }
            Dyad::new(mem_a[r1 as usize], mem_a[r2 as usize])
        } else {
            let mem_b = &self.members[b as usize];
            Dyad::new(
                mem_a[rng.random_range(0..mem_a.len())],
                mem_b[rng.random_range(0..mem_b.len())],
            )
        }
    }
}

impl Proposal for WeightedTnt {
    fn propose(&self, dynamic_network: &DynamicNetwork, rng: &mut (impl Rng + ?Sized)) -> Toggle {
        let y = dynamic_network.network();
        let edges = y.n_edges() as f64;
        let (dyad, in_network) = if y.n_edges() == 0 || rng.random_bool(0.5) {
            let dyad = self.sample(y, rng);
            (dyad, y.contains(dyad))
        } else {
            (y.random_edge(rng), true)
        };
        let q = self.q(dyad);
        let (forward, backward) = if in_network {
            (
                0.5 / edges + 0.5 * q,
                if y.n_edges() == 1 { q } else { 0.5 * q },
            )
        } else {
            (
                if y.n_edges() == 0 { q } else { 0.5 * q },
                0.5 / (edges + 1.0) + 0.5 * q,
            )
        };
        Toggle {
            dyad,
            in_network,
            in_discord: dynamic_network.discord().contains(dyad),
            logratio: (backward / forward).ln(),
        }
    }
}
