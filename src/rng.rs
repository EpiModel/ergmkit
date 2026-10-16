//! libergm's random number generator.
//!
//! xoshiro256\*\* 1.0, seeded with splitmix64, after the public-domain
//! reference implementations by David Blackman and Sebastiano Vigna
//! (<https://prng.di.unimi.it>). The same seed gives the same sequence as the
//! C engine, on every platform. Unlike the C engine, the state is a value
//! passed explicitly: independent streams are independent `Rng`s.

/// A xoshiro256\*\* generator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rng {
    state: [u64; 4],
}

/// 2^-53, the spacing of the uniform doubles of [`Rng::unif`].
const TWO_POW_MINUS_53: f64 = 1.0 / 9_007_199_254_740_992.0;

fn splitmix64(x: &mut u64) -> u64 {
    *x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

impl Rng {
    /// A generator seeded with `seed` (splitmix64 fills the state).
    pub fn seed_from(seed: u64) -> Self {
        let mut x = seed;
        Self { state: std::array::from_fn(|_| splitmix64(&mut x)) }
    }

    /// The next 64 random bits.
    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.state;
        let result = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    /// A uniform double in (0, 1): the top 53 bits, centered in their
    /// interval of width 2^-53. Never 0, so its logarithm is finite.
    pub fn unif(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * TWO_POW_MINUS_53
    }

    /// A uniform integer in `0..n`, unbiased (Lemire, "Fast random integer
    /// generation in an interval", 2019). `n` must be positive.
    pub fn below(&mut self, n: u32) -> u32 {
        debug_assert!(n > 0, "Rng::below(0)");
        let draw = |rng: &mut Self| u64::from((rng.next_u64() >> 32) as u32) * u64::from(n);
        let mut m = draw(self);
        if (m as u32) < n {
            let threshold = n.wrapping_neg() % n;
            while (m as u32) < threshold {
                m = draw(self);
            }
        }
        (m >> 32) as u32
    }
}

impl Default for Rng {
    /// The generator seeded with 0, the C engine's initial state.
    fn default() -> Self {
        Self::seed_from(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_is_the_c_initial_state() {
        // the C engine's `state` before any rng_seed() call
        let c = [0xe220_a839_7b1d_cdaf, 0x6e78_9e6a_a1b9_65f4, 0x06c4_5d18_8009_454f, 0xf88b_b8a8_724c_81ec];
        assert_eq!(Rng::default().state, c);
    }

    #[test]
    fn unif_is_in_the_open_interval() {
        let mut rng = Rng::seed_from(1);
        for _ in 0..10_000 {
            let u = rng.unif();
            assert!(u > 0.0 && u < 1.0);
        }
    }

    #[test]
    fn below_covers_its_range() {
        let mut rng = Rng::seed_from(2);
        let mut seen = [0u32; 7];
        for _ in 0..7_000 {
            seen[rng.below(7) as usize] += 1;
        }
        assert!(seen.iter().all(|&c| c > 800 && c < 1_200), "{seen:?}");
    }
}
