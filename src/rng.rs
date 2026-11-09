//! The random number generator.
//!
//! The generator is `rand_xoshiro`'s xoshiro256\*\* 1.0, seeded from a `u64` by
//! splitmix64 ([`SeedableRng::seed_from_u64`]), after the public-domain
//! reference implementations by David Blackman and Sebastiano Vigna
//! (<https://prng.di.unimi.it>); `rand_xoshiro` tests it against their
//! vectors. The same seed gives the same sequence on every platform. The state
//! is a value passed explicitly: independent streams are independent `Rng`s.
//!
//! The draws on it are `rand`'s and `rand_distr`'s (`random_range`,
//! `random_bool`, `Exp1`, `WeightedAliasIndex`). `rand` may change their
//! values in a minor release: the recorded chains (`src/tests/golden.rs`) hold
//! for the versions in `Cargo.lock`.

/// The generator: `rand_xoshiro`'s xoshiro256\*\*. Seed it with
/// [`SeedableRng::seed_from_u64`].
pub type Rng = rand_xoshiro::Xoshiro256StarStar;

pub use rand::SeedableRng;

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
        let mut rng = Rng::seed_from_u64(0);
        let first: [u64; 3] = std::array::from_fn(|_| rand::Rng::next_u64(&mut rng));
        assert_eq!(first, SEED_ZERO);
    }
}
