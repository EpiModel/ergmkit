//! Exact draws from a dyad-independent ERGM.
//!
//! Every dyad ij is an edge independently, with probability `logistic(eta_ij)`.
//! The change statistics of a dyad-independent model depend only on the
//! attributes of i and j, so the nodes are grouped into types (distinct
//! tuples of the attributes the model reads), eta is computed once per pair
//! of types, and the edges of each pair of types are drawn with exponential
//! skips over its dyads. Cost: `O(n_nodes + n_types^2 + n_edges)`, one random
//! number per edge plus one per draw.
//!
//! [`DrawCache`] keeps the hazards of pairs of node codes across draws: a
//! step's `DynamicNetwork::draw_exact` passes the compiled model's cache to
//! [`draw_dyadindep_cached`] for `Draw::Types` (the test-only
//! `draw_dyadindep` draws without one). Given the same history of calls, the
//! draws are the same, cached or not. After a shift of the coefficients, a
//! cached predictor is the old one plus the shift, which can differ from a
//! fresh one in its last bits: a cache made anew then may draw differently.

use crate::compile::pair::NodePair;
use crate::compile::term::Term;
use crate::math::log1p_exp;
use crate::network::Network;
use crate::{Attributes, Coefs, Dyad, Error, Model};
use rand::{Rng, RngExt};
use rand_distr::Exp1;

/// The most node codes a draw by types handles: its hazard tables have one
/// cell per pair of codes, two tables of 32 MiB at 2048 codes.
pub(crate) const MAX_CODES: usize = 2048;

/// The code space of `model`'s node codes: the number of levels of each
/// attribute it reads (the radix of a code), and their product.
///
/// # Errors
///
/// [`Error::Unsupported`] if the product passes [`MAX_CODES`].
fn code_space(attributes: &Attributes, model: &Model) -> Result<(Vec<usize>, usize), Error> {
    let radix: Vec<usize> = model
        .attribute_ids()
        .iter()
        .map(|&id| attributes.levels(id) as usize)
        .collect();
    let n_codes = radix.iter().fold(1usize, |n, &r| n.saturating_mul(r));
    if n_codes > MAX_CODES {
        return Err(Error::Unsupported(
            "draw by types: the attributes the model reads have more than 2048 combinations \
             of levels; draw by thinning instead (Draw::Thinning)",
        ));
    }
    Ok((radix, n_codes))
}

/// The nodes grouped by type, types in order of first appearance; the
/// members of each type in node order. Unlike the node types of
/// `EtaParts` (the table terms' attributes only, in mixed radix),
/// these tuple every attribute the model reads, and their order fixes the
/// order of the drawn edges. The code of a node is its tuple of the
/// attributes the model reads, in mixed radix with radix the number of levels
/// of each attribute; `n_codes` is the size of that code space, the same for
/// every population of a compiled model.
pub(crate) struct Types {
    offsets: Vec<usize>,
    members: Vec<u32>,
    // read by the tests' `WeightedTnt` only
    #[cfg(test)]
    type_of: Vec<u32>,
    codes: Vec<u16>,
    radix: Vec<usize>,
    n_codes: usize,
}

impl Types {
    /// The types of the nodes of `attributes` for `model`.
    ///
    /// # Errors
    ///
    /// As [`can_draw`], for the code space.
    pub(crate) fn of(attributes: &Attributes, model: &Model) -> Result<Self, Error> {
        let (radix, n_codes) = code_space(attributes, model)?;
        let mut node_codes = vec![0usize; attributes.n_nodes()];
        for (&id, &r) in model.attribute_ids().iter().zip(&radix) {
            for (code, &x) in node_codes.iter_mut().zip(attributes.codes(id)) {
                *code = *code * r + x as usize;
            }
        }
        // type ids in order of first appearance, by a table over the code space
        let mut codes = Vec::new();
        let mut type_of_code = vec![usize::MAX; n_codes];
        let type_of: Vec<usize> = node_codes
            .iter()
            .map(|&c| {
                let slot = &mut type_of_code[c];
                if *slot == usize::MAX {
                    *slot = codes.len();
                    // below MAX_CODES
                    codes.push(c as u16);
                }
                *slot
            })
            .collect();
        // counting sort of the nodes by type
        let n_types = codes.len();
        let mut offsets = vec![0; n_types + 1];
        for &t in &type_of {
            offsets[t + 1] += 1;
        }
        for t in 0..n_types {
            offsets[t + 1] += offsets[t];
        }
        let mut next = offsets.clone();
        let mut members = vec![0; type_of.len()];
        for (v, &t) in type_of.iter().enumerate() {
            members[next[t]] = v as u32;
            next[t] += 1;
        }
        Ok(Self {
            offsets,
            members,
            #[cfg(test)]
            type_of: type_of.into_iter().map(|t| t as u32).collect(),
            codes,
            radix,
            n_codes,
        })
    }

    pub(crate) fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    pub(crate) fn members(&self, t: usize) -> &[u32] {
        &self.members[self.offsets[t]..self.offsets[t + 1]]
    }

    /// The type of each node.
    #[cfg(test)]
    pub(crate) fn type_of(&self) -> &[u32] {
        &self.type_of
    }

    /// A member of type `t`, whose attributes are those of the type.
    pub(crate) fn representative(&self, t: usize) -> u32 {
        self.members(t)[0]
    }

    /// The number of dyads between types `a` and `b` (within the type if equal).
    pub(crate) fn pair_dyads(&self, a: usize, b: usize) -> u64 {
        let (size_a, size_b) = (self.members(a).len() as u64, self.members(b).len() as u64);
        if a == b {
            size_a * size_a.saturating_sub(1) / 2
        } else {
            size_a * size_b
        }
    }
}

/// The hazards of pairs of node codes, kept across draws.
///
/// Valid while the coefficients and the code space (the attributes' levels) are
/// unchanged, so the attributes and the population can change freely between
/// draws. When only the coefficients of constant terms change (terms whose
/// change is the same for every pair, like edges under EpiModel's
/// `edges_correct()`), the cached linear predictors are shifted instead of
/// recomputed; any other change resets the cache. At most [`MAX_CODES`] codes:
/// two tables of `n_codes^2` doubles, 32 MiB each.
#[derive(Clone, Debug, Default)]
pub(crate) struct DrawCache {
    state: Option<CacheState>,
    /// How many times the cache started empty, the first draw included.
    #[cfg(test)]
    n_restarts: u32,
}

#[derive(Clone, Debug)]
struct CacheState {
    coefs: Vec<f64>,
    radix: Vec<usize>,
    table: HazardTable,
}

/// The hazards `DrawCache` keeps, so that a pair of node codes is evaluated
/// once rather than at every draw.
///
/// - `hazards` and `eta`, per pair of codes in both orders
///   (`n_codes x n_codes`): the hazard and the linear predictor (-Inf for
///   structural zeros), NaN until the pair is evaluated.
/// - `change0` and `constant`, per statistic, once `any_pair_evaluated`: the
///   change at the first pair evaluated, and whether every pair evaluated
///   since had the same one. A change of the coefficients of constant
///   statistics alone shifts the table rather than resetting it.
#[derive(Clone, Debug)]
struct HazardTable {
    n_codes: usize,
    hazards: Vec<f64>,
    eta: Vec<f64>,
    change0: Vec<f64>,
    constant: Vec<bool>,
    any_pair_evaluated: bool,
}

impl HazardTable {
    /// An empty table over `n_codes` codes (at most [`MAX_CODES`]), for
    /// `n_coefs` coefficients.
    fn new(n_codes: usize, n_coefs: usize) -> Self {
        debug_assert!(n_codes <= MAX_CODES, "a code space checked by code_space");
        Self {
            n_codes,
            hazards: vec![f64::NAN; n_codes * n_codes],
            eta: vec![f64::NAN; n_codes * n_codes],
            change0: vec![0.0; n_coefs],
            constant: vec![false; n_coefs],
            any_pair_evaluated: false,
        }
    }

    /// The shift of the linear predictors from `old` to `new` coefficients, if
    /// only constant terms changed (and stay finite).
    #[allow(clippy::float_cmp)] // exact comparisons: the cache serves exactly the same inputs only
    fn shift(&self, old: &[f64], new: &[f64]) -> Option<f64> {
        let mut shift = 0.0;
        for (i, (&o, &c)) in old.iter().zip(new).enumerate() {
            if c == o {
                continue;
            }
            if !self.any_pair_evaluated || !self.constant[i] || !c.is_finite() || !o.is_finite() {
                return None;
            }
            shift += (c - o) * self.change0[i];
        }
        Some(shift)
    }

    /// Adds `shift` to the cached linear predictors: equal to fresh ones up
    /// to rounding, not bit for bit.
    fn apply_shift(&mut self, shift: f64) {
        let n = self.n_codes;
        for i in 0..n {
            for j in i..n {
                let eta = self.eta[i * n + j];
                if eta.is_nan() || eta == f64::NEG_INFINITY {
                    continue;
                }
                let eta = eta + shift;
                let h = log1p_exp(eta);
                self.eta[i * n + j] = eta;
                self.eta[j * n + i] = eta;
                self.hazards[i * n + j] = h;
                self.hazards[j * n + i] = h;
            }
        }
    }

    /// The cell of the pair of codes `a` and `b`, in that order.
    fn cell(&self, a: u16, b: u16) -> usize {
        usize::from(a) * self.n_codes + usize::from(b)
    }

    /// Records a newly evaluated pair's changes in the constant-term flags.
    #[allow(clippy::float_cmp)] // exact comparisons: the cache serves exactly the same inputs only
    fn note_changes(&mut self, changes: &[f64]) {
        if self.any_pair_evaluated {
            for ((constant, &c0), &c) in self.constant.iter_mut().zip(&self.change0).zip(changes) {
                *constant &= c == c0;
            }
        } else {
            self.change0.copy_from_slice(changes);
            self.constant.fill(true);
            self.any_pair_evaluated = true;
        }
    }
}

impl DrawCache {
    /// How many times the cache started empty, the first draw included.
    #[cfg(test)]
    pub(crate) fn n_restarts(&self) -> u32 {
        self.n_restarts
    }

    /// The table for a draw with `coefs` over the code space `radix`, after
    /// keeping, shifting or resetting the cache.
    fn prepare(&mut self, coefs: &[f64], radix: &[usize], n_codes: usize) -> &mut HazardTable {
        let same_bits =
            |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits());
        let keep = match &mut self.state {
            Some(CacheState {
                coefs: old,
                radix: old_radix,
                table,
            }) if old.len() == coefs.len() && *old_radix == radix => {
                if same_bits(old, coefs) {
                    true
                } else if let Some(shift) = table.shift(old, coefs) {
                    table.apply_shift(shift);
                    old.copy_from_slice(coefs);
                    true
                } else {
                    false
                }
            }
            _ => false,
        };
        if !keep {
            #[cfg(test)]
            {
                self.n_restarts += 1;
            }
            self.state = Some(CacheState {
                coefs: coefs.to_vec(),
                radix: radix.to_vec(),
                table: HazardTable::new(n_codes, coefs.len()),
            });
        }
        &mut self.state.as_mut().expect("the state set above").table
    }
}

/// The k-th dyad (0-based) of the m(m - 1)/2 pairs r < c among m members,
/// row by row: row r starts at r(2m - r - 1)/2.
fn triangle_pair(k: u64, m: u64) -> (u64, u64) {
    let b = 2.0 * m as f64 - 1.0;
    let mut row = ((b - (b * b - 8.0 * k as f64).sqrt()) / 2.0).floor() as u64;
    // fix floating-point rounding
    while row > 0 && row * (2 * m - row - 1) / 2 > k {
        row -= 1;
    }
    while (row + 1) * (2 * m - row - 2) / 2 <= k {
        row += 1;
    }
    (row, k - row * (2 * m - row - 1) / 2 + row + 1)
}

/// Whether `model` (built on `attributes`) can be drawn by types:
/// dyad-independent, with categorical attributes only, whose levels make at
/// most [`MAX_CODES`] combinations.
///
/// # Errors
///
/// [`Error::NotDyadIndependent`], [`Error::NumericAttributes`], or
/// [`Error::Unsupported`] for too many combinations of levels.
pub(crate) fn can_draw(model: &Model, attributes: &Attributes) -> Result<(), Error> {
    if !model.is_dyad_independent() {
        return Err(Error::NotDyadIndependent);
    }
    if !model.terms().all(Term::is_categorical) {
        return Err(Error::NumericAttributes);
    }
    code_space(attributes, model).map(|_| ())
}

/// Replaces the edges of `network` with an exact draw from the dyad-independent
/// `model` with `coefs`; `attributes` has the network's nodes. Degrees stay up
/// to date if tracked. Returns the number of node types.
///
/// # Errors
///
/// As [`can_draw`].
#[cfg(test)]
pub(crate) fn draw_dyadindep(
    network: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    rng: &mut (impl Rng + ?Sized),
) -> Result<u32, Error> {
    draw(network, model, coefs, attributes, rng, None)
}

/// `draw_dyadindep` with the hazards of `cache`, updated for the next draws.
///
/// # Errors
///
/// As [`can_draw`]. `network` is then left as it was.
pub(crate) fn draw_dyadindep_cached(
    network: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    rng: &mut (impl Rng + ?Sized),
    cache: &mut DrawCache,
) -> Result<u32, Error> {
    draw(network, model, coefs, attributes, rng, Some(cache))
}

#[allow(clippy::many_single_char_names)] // the notation of the walk
fn draw(
    network: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attributes: &Attributes,
    rng: &mut (impl Rng + ?Sized),
    cache: Option<&mut DrawCache>,
) -> Result<u32, Error> {
    can_draw(model, attributes)?;
    let types = Types::of(attributes, model)?;
    network.clear();
    let n_types = types.len();
    let mut table = cache.map(|c| c.prepare(coefs.values(), &types.radix, types.n_codes));

    // the change statistics of a pair of types: at a dyad between nodes with
    // the attributes of a member of each
    let mut pair = NodePair::new(attributes);
    let mut changes = vec![0.0; model.len()];
    let mut hazard_of = |a: usize, b: usize| {
        let (code_a, code_b) = (types.codes[a], types.codes[b]);
        if let Some(t) = table.as_deref() {
            let h = t.hazards[t.cell(code_a, code_b)];
            if !h.is_nan() {
                return h;
            }
        }
        pair.set_node(0, attributes, types.representative(a));
        pair.set_node(1, attributes, types.representative(b));
        pair.add_model_change(model, &mut changes);
        let eta = coefs.eta(&changes);
        let h = log1p_exp(eta);
        if let Some(t) = table.as_deref_mut() {
            t.note_changes(&changes);
            let (ab, ba) = (t.cell(code_a, code_b), t.cell(code_b, code_a));
            t.eta[ab] = eta;
            t.eta[ba] = eta;
            t.hazards[ab] = h;
            t.hazards[ba] = h;
        }
        changes.fill(0.0);
        h
    };

    // The dyads of all pairs of types, one after the other, form a Bernoulli
    // sequence: dyad k is an edge when an Exp(1) variable falls in its slot of
    // width h_k. An exponential either ends in a pair of types (an edge, then
    // a fresh exponential) or carries over to the next pair minus that pair's
    // total hazard (memoryless).
    let mut e: f64 = rng.sample(Exp1);
    for a in 0..n_types {
        let mem_a = types.members(a);
        let size_a = mem_a.len() as u64;
        for b in a..n_types {
            let mem_b = types.members(b);
            let size_b = mem_b.len() as u64;
            let n_dyads = types.pair_dyads(a, b);
            if n_dyads == 0 {
                continue;
            }
            let h = hazard_of(a, b);
            if h == 0.0 {
                continue;
            }
            let mut k = 0;
            while e < (n_dyads - k) as f64 * h {
                // at most the pair's last dyad, whatever the rounding of e / h
                k += ((e / h) as u64).min(n_dyads - k - 1);
                let dyad = if a == b {
                    let (r, c) = triangle_pair(k, size_a);
                    Dyad::new(mem_a[r as usize], mem_a[c as usize])
                } else {
                    Dyad::new(mem_a[(k / size_b) as usize], mem_b[(k % size_b) as usize])
                };
                network.insert(dyad);
                k += 1;
                e = rng.sample(Exp1);
            }
            e -= (n_dyads - k) as f64 * h;
        }
    }
    Ok(n_types as u32)
}

#[cfg(test)]
mod tests {
    use super::triangle_pair;

    #[test]
    fn triangle_pairs_enumerate_the_pairs_in_order() {
        for m in 2..40u64 {
            let mut k = 0;
            for r in 0..m {
                for c in r + 1..m {
                    assert_eq!(triangle_pair(k, m), (r, c), "k = {k}, m = {m}");
                    k += 1;
                }
            }
        }
    }
}
