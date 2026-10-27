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
//! [`DrawCache`] keeps the hazards of pairs of node codes across draws
//! (`DynNet::draw_dyadindep` uses one). Cached or not, the draws are the same,
//! draw for draw.

use crate::compile::term::{Context, Term};
use crate::math::log1p_exp;
use crate::network::Network;
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};
use std::collections::HashMap;

/// The nodes grouped by type, types in order of first appearance; the
/// members of each type in node order. Unlike the node types of
/// `Parts` (the table terms' attributes only, in mixed radix),
/// these tuple every attribute the model reads, and their order fixes the
/// order of the drawn edges. The code of a node is its tuple of the
/// attributes the model reads, in mixed radix with radix the range (largest
/// code + 1) of each attribute; `n_codes` is the size of that code space.
pub(crate) struct Types {
    offsets: Vec<usize>,
    members: Vec<u32>,
    #[cfg_attr(not(test), allow(dead_code))] // read by `WeightedTnt`
    type_of: Vec<u32>,
    codes: Vec<u64>,
    radix: Vec<u64>,
    n_codes: u64,
}

impl Types {
    pub(crate) fn of(attrs: &Attributes, model: &Model) -> Self {
        let ids = model.attributes();
        let radix: Vec<u64> = ids
            .iter()
            .map(|&id| u64::from(attrs.codes(id).iter().copied().max().unwrap_or(0)) + 1)
            .collect();
        let n_codes = radix.iter().product::<u64>();
        let mut node_codes = vec![0u64; attrs.n_nodes()];
        for (&id, &r) in ids.iter().zip(&radix) {
            for (code, &x) in node_codes.iter_mut().zip(attrs.codes(id)) {
                *code = *code * r + u64::from(x);
            }
        }
        // type ids in order of first appearance: a table over the code space if
        // small, a hash map otherwise
        let mut codes = Vec::new();
        let mut new_type = |slot: &mut usize, code: u64| {
            if *slot == usize::MAX {
                *slot = codes.len();
                codes.push(code);
            }
            *slot
        };
        let type_of: Vec<usize> = if n_codes <= 1 << 20 {
            let mut table = vec![usize::MAX; n_codes as usize];
            node_codes
                .iter()
                .map(|&c| new_type(&mut table[c as usize], c))
                .collect()
        } else {
            let mut map = HashMap::new();
            node_codes
                .iter()
                .map(|&c| new_type(map.entry(c).or_insert(usize::MAX), c))
                .collect()
        };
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
        let type_of = type_of.into_iter().map(|t| t as u32).collect();
        Self {
            offsets,
            members,
            type_of,
            codes,
            radix,
            n_codes,
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    pub(crate) fn members(&self, t: usize) -> &[u32] {
        &self.members[self.offsets[t]..self.offsets[t + 1]]
    }

    /// The type of each node.
    #[cfg_attr(not(test), allow(dead_code))] // read by `WeightedTnt`
    pub(crate) fn type_of(&self) -> &[u32] {
        &self.type_of
    }

    /// Representatives of the types, to evaluate a pair of types' change
    /// statistics on an empty network: `2 * len()` nodes, node t and node
    /// `len() + t` both of type t (the two ends of a dyad within a type).
    pub(crate) fn representatives(&self, attrs: &Attributes) -> Attributes {
        let n = self.len();
        let reps: Vec<u32> = (0..2 * n).map(|t| self.members(t % n)[0]).collect();
        attrs.subset(&reps)
    }

    /// The dyad of representatives of types `a <= b`.
    pub(crate) fn rep_dyad(&self, a: usize, b: usize) -> Dyad {
        Dyad::new(
            a as u32,
            if a == b {
                (self.len() + a) as u32
            } else {
                b as u32
            },
        )
    }

    /// The number of dyads between types `a` and `b` (within the type if equal).
    #[cfg_attr(not(test), allow(dead_code))] // read by `WeightedTnt`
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
/// Valid while the coefficients and the code space (the attribute ranges) are
/// unchanged, so the attributes and the population can change freely between
/// draws. When only the coefficients of constant terms change (terms whose
/// change is the same for every pair, like edges under EpiModel's
/// `edges_correct()`), the cached linear predictors are shifted instead of
/// recomputed; any other change resets the cache. Kept only for at most 2048
/// codes (two tables of `n_codes^2` doubles, 32 MiB each).
#[derive(Clone, Debug, Default)]
pub(crate) struct DrawCache {
    state: Option<CacheState>,
}

#[derive(Clone, Debug)]
struct CacheState {
    coefs: Vec<f64>,
    radix: Vec<u64>,
    table: Option<HazardTable>,
}

/// Per pair of codes, in both orders (`n_codes x n_codes`): the hazard and the
/// linear predictor (-Inf for structural zeros), NaN until computed. Per
/// statistic: the change of the first pair evaluated, and whether every pair
/// evaluated since had the same one.
#[derive(Clone, Debug)]
struct HazardTable {
    n_codes: usize,
    h: Vec<f64>,
    eta: Vec<f64>,
    change0: Vec<f64>,
    constant: Vec<bool>,
    any: bool,
}

impl HazardTable {
    const MAX_ENTRIES: u64 = 1 << 22;

    fn new(n_codes: u64, n_coefs: usize) -> Option<Self> {
        if n_codes == 0 || n_codes > Self::MAX_ENTRIES / n_codes {
            return None;
        }
        let n = n_codes as usize;
        Some(Self {
            n_codes: n,
            h: vec![f64::NAN; n * n],
            eta: vec![f64::NAN; n * n],
            change0: vec![0.0; n_coefs],
            constant: vec![false; n_coefs],
            any: false,
        })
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
            if !self.any || !self.constant[i] || !c.is_finite() || !o.is_finite() {
                return None;
            }
            shift += (c - o) * self.change0[i];
        }
        Some(shift)
    }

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
                self.h[i * n + j] = h;
                self.h[j * n + i] = h;
            }
        }
    }

    /// Records a newly evaluated pair's changes in the constant-term flags.
    #[allow(clippy::float_cmp)] // exact comparisons: the cache serves exactly the same inputs only
    fn note_changes(&mut self, changes: &[f64]) {
        if self.any {
            for ((constant, &c0), &c) in self.constant.iter_mut().zip(&self.change0).zip(changes) {
                *constant &= c == c0;
            }
        } else {
            self.change0.copy_from_slice(changes);
            self.constant.fill(true);
            self.any = true;
        }
    }
}

impl DrawCache {
    /// The table for a draw with `coefs` over the code space `radix`, after
    /// keeping, shifting or resetting the cache; `None` if the code space is
    /// too large.
    fn prepare(&mut self, coefs: &[f64], radix: &[u64], n_codes: u64) -> Option<&mut HazardTable> {
        let same_bits =
            |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits());
        let keep = match &mut self.state {
            Some(st)
                if st.table.is_some() && st.coefs.len() == coefs.len() && st.radix == radix =>
            {
                let table = st.table.as_mut().expect("checked");
                if same_bits(&st.coefs, coefs) {
                    true
                } else if let Some(shift) = table.shift(&st.coefs, coefs) {
                    table.apply_shift(shift);
                    st.coefs.copy_from_slice(coefs);
                    true
                } else {
                    false
                }
            }
            _ => false,
        };
        if !keep {
            self.state = Some(CacheState {
                coefs: coefs.to_vec(),
                radix: radix.to_vec(),
                table: HazardTable::new(n_codes, coefs.len()),
            });
        }
        self.state.as_mut().and_then(|st| st.table.as_mut())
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

/// Whether `model` can be drawn by types: dyad-independent, with categorical
/// attributes only.
///
/// # Errors
///
/// [`Error::NotDyadIndependent`] or [`Error::NumericAttributes`].
pub(crate) fn can_draw(model: &Model) -> Result<(), Error> {
    if !model.is_dyad_independent() {
        return Err(Error::NotDyadIndependent);
    }
    if !model.terms().all(Term::is_categorical) {
        return Err(Error::NumericAttributes);
    }
    Ok(())
}

/// Replaces the edges of `nw` with an exact draw from the dyad-independent
/// `model` with `coefs`; `attrs` has the network's nodes. Degrees stay up to
/// date if tracked. Returns the number of node types.
///
/// # Errors
///
/// If `model` is not dyad-independent.
#[cfg(test)]
pub(crate) fn draw_dyadindep(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
) -> Result<u32, Error> {
    draw(nw, model, coefs, attrs, rng, None)
}

/// `draw_dyadindep` with the hazards of `cache`, updated for the next draws.
///
/// # Errors
///
/// If `model` is not dyad-independent.
pub(crate) fn draw_dyadindep_cached(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
    cache: &mut DrawCache,
) -> Result<u32, Error> {
    draw(nw, model, coefs, attrs, rng, Some(cache))
}

#[allow(clippy::many_single_char_names)] // the notation of the walk
fn draw(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
    cache: Option<&mut DrawCache>,
) -> Result<u32, Error> {
    can_draw(model)?;
    nw.clear();
    let types = Types::of(attrs, model);
    let n_types = types.len();
    let mut table = cache.and_then(|c| c.prepare(coefs.values(), &types.radix, types.n_codes));

    // The change statistics are evaluated on 2 * n_types representatives on
    // an empty network: node t has the attributes of type t, and so does
    // node n_types + t (the other end of a dyad within type t)
    let rep_attrs = types.representatives(attrs);
    let zero_degrees = vec![0; 2 * n_types];
    let ctx = Context {
        degrees: &zero_degrees,
        attrs: &rep_attrs,
    };
    let mut changes = vec![0.0; model.len()];
    let mut hazard_of = |a: usize, b: usize| {
        let ab = (types.codes[a] * types.n_codes + types.codes[b]) as usize;
        if let Some(h) = table.as_ref().map(|t| t.h[ab]).filter(|h| !h.is_nan()) {
            return h;
        }
        let rep = types.rep_dyad(a, b);
        model.add_change(&ctx, rep, false, &mut changes);
        let eta = coefs.eta(&changes);
        let h = log1p_exp(eta);
        if let Some(t) = table.as_deref_mut() {
            t.note_changes(&changes);
            let ba = (types.codes[b] * types.n_codes + types.codes[a]) as usize;
            t.eta[ab] = eta;
            t.eta[ba] = eta;
            t.h[ab] = h;
            t.h[ba] = h;
        }
        changes.fill(0.0);
        h
    };

    // The dyads of all pairs of types, one after the other, form a Bernoulli
    // sequence: dyad k is an edge when an Exp(1) variable falls in its slot of
    // width h_k. An exponential either ends in a pair of types (an edge, then
    // a fresh exponential) or carries over to the next pair minus that pair's
    // total hazard (memoryless).
    let mut e = -rng.unif().ln();
    for a in 0..n_types {
        let mem_a = types.members(a);
        let size_a = mem_a.len() as u64;
        for b in a..n_types {
            let mem_b = types.members(b);
            let size_b = mem_b.len() as u64;
            let n_dyads = if a == b {
                size_a * (size_a - 1) / 2
            } else {
                size_a * size_b
            };
            if n_dyads == 0 {
                continue;
            }
            let h = hazard_of(a, b);
            if h == 0.0 {
                continue;
            }
            let mut k = 0;
            while e < (n_dyads - k) as f64 * h {
                k += (e / h) as u64;
                let dyad = if a == b {
                    let (r, c) = triangle_pair(k, size_a);
                    Dyad::new(mem_a[r as usize], mem_a[c as usize])
                } else {
                    Dyad::new(mem_a[(k / size_b) as usize], mem_b[(k % size_b) as usize])
                };
                nw.insert(dyad);
                k += 1;
                e = -rng.unif().ln();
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
