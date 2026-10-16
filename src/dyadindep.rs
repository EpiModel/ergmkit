//! Exact draws from a dyad-independent ERGM.
//!
//! Every dyad ij is an edge independently, with probability `logistic(eta_ij)`.
//! The change statistics of a dyad-independent model depend only on the
//! attributes of i and j, so the nodes are grouped into types (distinct
//! tuples of the attributes the model reads), eta is computed once per pair
//! of types, and the edges of each pair of types are drawn with exponential
//! skips over its dyads. Cost: `O(n_nodes + n_types^2 + n_edges)`, one random
//! number per edge plus one per draw. The C engine's draw (without its
//! hazard cache), draw for draw.

use crate::network::Network;
use crate::term::Context;
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};
use std::collections::HashMap;

/// The nodes grouped by type, types in order of first appearance; the
/// members of each type in node order.
struct Types {
    offsets: Vec<usize>,
    members: Vec<u32>,
}

impl Types {
    fn of(attrs: &Attributes, model: &Model) -> Self {
        // the code of a node: its attribute tuple in mixed radix
        let ids = model.attributes();
        let mut codes = vec![0u64; attrs.n_nodes()];
        let mut n_codes = 1u64;
        for &id in &ids {
            let levels = u64::from(attrs.levels(id));
            n_codes = n_codes.saturating_mul(levels);
            for (code, &x) in codes.iter_mut().zip(attrs.codes(id)) {
                *code = *code * levels + u64::from(x);
            }
        }
        // type ids in order of first appearance: a table over the code space if
        // small, a hash map otherwise
        let mut n_types = 0;
        let mut new_type = |slot: &mut usize| {
            if *slot == usize::MAX {
                *slot = n_types;
                n_types += 1;
            }
            *slot
        };
        let type_of: Vec<usize> = if n_codes <= 1 << 20 {
            let mut table = vec![usize::MAX; n_codes as usize];
            codes.iter().map(|&c| new_type(&mut table[c as usize])).collect()
        } else {
            let mut map = HashMap::new();
            codes.iter().map(|&c| new_type(map.entry(c).or_insert(usize::MAX))).collect()
        };
        // counting sort of the nodes by type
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
        Self { offsets, members }
    }

    fn len(&self) -> usize {
        self.offsets.len() - 1
    }

    fn members(&self, t: usize) -> &[u32] {
        &self.members[self.offsets[t]..self.offsets[t + 1]]
    }
}

/// The hazard of a dyad: p = 1 - exp(-h) is its edge probability.
fn hazard(eta: f64) -> f64 {
    if eta == f64::NEG_INFINITY {
        0.0
    } else if eta > 35.0 {
        eta
    } else {
        eta.exp().ln_1p()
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

/// Replaces the edges of `nw` with an exact draw from the dyad-independent
/// `model` with `coefs`; `attrs` has the network's nodes. Degrees stay up to
/// date if tracked. Returns the number of node types.
///
/// # Errors
///
/// If `model` is not dyad-independent.
#[allow(clippy::many_single_char_names)] // the notation of the walk
pub fn draw_dyadindep(
    nw: &mut Network,
    model: &Model,
    coefs: &Coefs,
    attrs: &Attributes,
    rng: &mut Rng,
) -> Result<u32, Error> {
    if !model.is_dyad_independent() {
        return Err(Error::NotDyadIndependent);
    }
    nw.clear();
    let types = Types::of(attrs, model);
    let n_types = types.len();

    // The change statistics are evaluated on 2 * n_types representatives on
    // an empty network: node t has the attributes of type t, and so does
    // node n_types + t (the other end of a dyad within type t)
    let reps: Vec<u32> = (0..2 * n_types).map(|t| types.members(t % n_types)[0]).collect();
    let rep_attrs = attrs.subset(&reps);
    let zero_degrees = vec![0; 2 * n_types];
    let ctx = Context { degrees: &zero_degrees, attrs: &rep_attrs };
    let mut changes = vec![0.0; model.len()];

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
            let n_dyads = if a == b { size_a * (size_a - 1) / 2 } else { size_a * size_b };
            if n_dyads == 0 {
                continue;
            }
            let rep = Dyad::new(a as u32, if a == b { (n_types + a) as u32 } else { b as u32 });
            model.add_change(&ctx, rep, false, &mut changes);
            let h = hazard(coefs.eta(&changes));
            changes.fill(0.0);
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
