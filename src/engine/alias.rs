//! Walker's alias method: draws from a discrete distribution in O(1).

use crate::{Rng, UniformDraws};

/// Walker's alias table: draws index k with probability `weights[k] / sum`.
/// Each slot holds its probability and its alias together: one cache line per
/// draw.
#[derive(Clone, Debug)]
pub(crate) struct Alias {
    slots: Vec<(f64, u32)>,
}

impl Alias {
    /// The table of `weights` (non-negative, not all zero).
    pub(crate) fn new(weights: &[f64]) -> Self {
        let n = weights.len();
        let scale = n as f64 / weights.iter().sum::<f64>();
        // slot k: its scaled weight for now, its probability at the end
        let mut slots: Vec<(f64, u32)> = Vec::with_capacity(n);
        let mut small: Vec<u32> = Vec::with_capacity(n);
        let mut large: Vec<u32> = Vec::with_capacity(n);
        for (k, &w) in weights.iter().enumerate() {
            let p = w * scale;
            slots.push((p, k as u32));
            if p < 1.0 {
                small.push(k as u32);
            } else {
                large.push(k as u32);
            }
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

    /// An index drawn with probability proportional to its weight.
    pub(crate) fn sample(&self, rng: &mut Rng) -> u32 {
        let k = rng.below(self.slots.len() as u32);
        let (prob, alias) = self.slots[k as usize];
        if rng.unif() < prob { k } else { alias }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SeedableRng;

    #[test]
    fn draws_in_proportion() {
        let weights = [1.0, 0.0, 3.0, 6.0];
        let alias = Alias::new(&weights);
        let mut rng = Rng::seed_from_u64(1);
        let mut counts = [0u32; 4];
        for _ in 0..100_000 {
            counts[alias.sample(&mut rng) as usize] += 1;
        }
        assert_eq!(counts[1], 0);
        for (k, &w) in weights.iter().enumerate() {
            let expected = 100_000.0 * w / 10.0;
            assert!(
                (f64::from(counts[k]) - expected).abs() < 5.0 * expected.sqrt().max(1.0),
                "{counts:?}"
            );
        }
    }
}
