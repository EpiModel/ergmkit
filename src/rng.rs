//! The random number generator, and the uniform draws the samplers are made of.
//!
//! The generator is `rand_xoshiro`'s xoshiro256\*\* 1.0, seeded from a `u64` by
//! splitmix64 ([`SeedableRng::seed_from_u64`]), after the public-domain
//! reference implementations by David Blackman and Sebastiano Vigna
//! (<https://prng.di.unimi.it>); `rand_xoshiro` tests it against their
//! vectors. The same seed gives the same sequence on every platform. The state
//! is a value passed explicitly: independent streams are independent `Rng`s.
//!
//! The uniform draws ([`UniformDraws`]) are ergmkit's own, not `rand`'s: the
//! recorded chains (`src/tests/golden.rs`) are made of them, and `rand` may
//! change the values of its draws in a minor release.

/// The generator: `rand_xoshiro`'s xoshiro256\*\*. Seed it with
/// [`SeedableRng::seed_from_u64`].
pub type Rng = rand_xoshiro::Xoshiro256StarStar;

pub use rand_core::SeedableRng;

/// 2^-53, the spacing of the uniform doubles of [`UniformDraws::unif`].
const TWO_POW_MINUS_53: f64 = 1.0 / 9_007_199_254_740_992.0;

/// ergmkit's uniform draws, from any generator.
pub trait UniformDraws: rand_core::Rng {
    /// A uniform double in (0, 1): the top 53 bits, centered in their
    /// interval of width 2^-53. Never 0, so its logarithm is finite.
    fn unif(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * TWO_POW_MINUS_53
    }

    /// A uniform integer in `0..n`, unbiased (Lemire, "Fast random integer
    /// generation in an interval", 2019). `n` must be positive.
    fn below(&mut self, n: u32) -> u32 {
        debug_assert!(n > 0, "below(0)");
        let mut m = u64::from((self.next_u64() >> 32) as u32) * u64::from(n);
        if (m as u32) < n {
            let threshold = n.wrapping_neg() % n;
            while (m as u32) < threshold {
                m = u64::from((self.next_u64() >> 32) as u32) * u64::from(n);
            }
        }
        (m >> 32) as u32
    }
}

impl<R: rand_core::Rng + ?Sized> UniformDraws for R {}

#[cfg(test)]
mod tests {
    use super::*;

    /// The first three draws from seed 0 of ergmkit's own xoshiro256**
    /// (splitmix64 seeding), before `rand_xoshiro`.
    const SEED_ZERO: [u64; 3] = [
        0x99ec_5f36_cb75_f2b4,
        0xbf6e_1f78_4956_452a,
        0x1a5f_849d_4933_e6e0,
    ];

    #[test]
    fn seed_zero_gives_the_reference_stream() {
        // xoshiro256** from splitmix64's expansion of seed 0, as ergmkit's
        // own implementation drew it before `rand_xoshiro`
        let mut rng = Rng::seed_from_u64(0);
        let first: [u64; 3] = std::array::from_fn(|_| rand_core::Rng::next_u64(&mut rng));
        assert_eq!(first, SEED_ZERO);
    }

    #[test]
    fn unif_is_in_the_open_interval() {
        let mut rng = Rng::seed_from_u64(1);
        for _ in 0..10_000 {
            let u = rng.unif();
            assert!(u > 0.0 && u < 1.0);
        }
    }

    #[test]
    fn below_covers_its_range() {
        let mut rng = Rng::seed_from_u64(2);
        let mut seen = [0u32; 7];
        for _ in 0..7_000 {
            seen[rng.below(7) as usize] += 1;
        }
        assert!(seen.iter().all(|&c| c > 800 && c < 1_200), "{seen:?}");
    }
}
