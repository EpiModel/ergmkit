# Reproducibility and tests

**Concept.** Two promises, of different strength:
- **On one platform**, the same seed, inputs, ergmkit version and dependency versions give the same chain. The
  code is deterministic: no threads, nothing that depends on the order of a hash map, and a fixed order of
  draws. A refactor meant to leave the chains alone is then checked by equality, against recorded digests.
- **Across platforms, ergmkit versions and dependency updates**, chains are statistically equivalent: they
  sample the same distributions, and the statistical tests check it. They are not bit-identical: std's `exp`,
  `ln` and `powf` call the platform's math library, and a new `rand` or `rand_distr` may change the values of
  its draws. One flipped acceptance changes the rest of a chain.

## What fixes a chain on one build

1. **The same random numbers in the same order.** The generator is the caller's (any `rand::Rng`), a value
   passed explicitly, never a global; the tests and examples use `rand_xoshiro`'s `Xoshiro256StarStar`,
   seeded with `seed_from_u64`. The proposal, the acceptance test (`cutoff ≥ 0 || random_bool(exp(cutoff))`,
   so a number is drawn only when needed), the stopping rule's `random::<bool>()` and the exact draws consume
   numbers in a fixed order. The draws are `rand`'s and `rand_distr`'s.
2. **The same floating-point operations in the same order:**
   - the linear predictor adds the nonzero changes in statistic order, from 0.0, with explicit loops (`math::
     eta_from`);
   - the parts add `c + aᵢ + aⱼ + T`, then each remainder term;
   - the proposal ratios, the stopping rule's decayed sums and the hazards are written in a fixed order;
   - `ln`, `exp`, `ln_1p` and `powf` are std's, which call the platform's math library: every sampler uses
     `ln` and `exp` (discordTNT's ratio, the acceptance test), the exact draws `exp` and `ln_1p`, and `absdiff`
     `powf` (`pow` 1 and 2 are exact, without a call); `rand_distr`'s `Exp1` reads its own tables. (`sqrt` too,
     but IEEE rounds it exactly everywhere.)
   - `erfc` has no stable version in Rust's std, so `math.rs` takes the `libm` crate's, a Rust port of musl's
     libm. Only tergm's stopping rule uses it, and the calibration's critical value: another implementation, or
     a `libm` release that changed it, could differ in the last bit and change the rule's decision when z is
     within 1e-6 of the threshold. `PerNode`, `Fixed` and the exact draws do not use it.
   - `libm` serves for nothing else: its README advises depending on it only for what std lacks.

   These orders make a chain reproducible on one build, not across platforms. The golden digests are recorded
   on Linux x86-64 and are ignored elsewhere (a `cfg_attr(..., ignore)` on each digest test): another
   platform's math library may round differently in the last bits. CI (`.github/workflows/ci.yml`) runs the
   statistical tests on Linux (x86-64), macOS (arm64) and Windows (x86-64), and the digest tests on Linux.
3. **The same data-structure order:** edge arrays with swap-remove; nodes grouped by type in order of first
   appearance; members in node order.

## Tests

The internals are tested inside the crate (`src/tests/`, which reach crate-private items); the public API in
`tests/`. CI runs them on Linux, macOS and Windows (the digest tests on Linux x86-64 only), with the lints
(fmt, clippy and docs, warnings as errors) and a check with Rust 1.85, the declared minimum.

| file | what |
|---|---|
| `src/tests/golden.rs` | recorded digests of chains (MH proposal counts and edges in storage order), regression tests on Linux x86-64; the generator's reference stream |
| `src/tests/distribution.rs` | exact distributions on a 4-node network, against a chi-square: tergm's chain, the separable step, `WeightedTnt`, a structural zero; proposals per node |
| `src/tests/weighted.rs` | `WeightedTnt`, an experiment no control reaches: TNT whose non-edges are drawn by propensity |
| `src/tests/thinning.rs` | every dyad's probability under thinning, thinning against the draw by types, a numeric structural zero |
| `src/tests/parts.rs` | decompositions from specs; the chain on parts against the per-term chain |
| `src/tests/compiled.rs` | a compiled model, built from specs, against the per-term chain on models built term by term, through coefficient changes and new populations (attribute changes, departures and arrivals), and separably; a replaced population's parts against a fresh compile's; the draw by types' hazards kept across a replacement |
| `src/tests/spec.rs` | a model from a spec against the same model built term by term |
| `src/tests/calibration.rs` | a calibration's flows against the statistics' changes counted by hand; its decision on made-up replicates |
| `tests/compiled.rs` | through the public API: specs give the golden digests of `src/tests/golden.rs`; the controls and inputs a compiled model refuses; exact draws across population changes; a replaced population against a fresh compile, with every sampler, and the populations it refuses; a clone against its original; the controls as JSON |
| `tests/step_law.rs` | every sampler against a step's exact distribution on 4 nodes, from five starting networks, the statistics enumerated from the terms' definitions: tergm's chain with dyad-dependent, dyad-independent and no persistence model, the separable step with attributes on both sides, both exact draws |
| `tests/spec.rs` | specs: the order of the statistics and of the coefficients, change statistics, blocks, validation, JSON, the example file |
| `tests/calibration.rs` | a calibration on a small network at equilibrium: too few proposals fail, the reference's dissolutions match their exact expectation; each flow's direction and statistic, with and without a persistence model; the steps and settings it refuses |

`src/tests/mod.rs` holds the tests' helpers: a step on parts built for the call (the reference a compiled model
is compared with), and the stopping rules by name.

**Golden digests** are regression tests. They cover:
- tergm's chain (discordTNT, tergm's rule) on three networks, with the edges coefficient moving and nodes
  deleted and added; `tests/compiled.rs` gets the same digests from specs, through `CompiledStergm`;
- the draw by types through every cache path, including a cache kept across rebuilt networks.

The main and casual chains were checked against an independent reference implementation, draw for draw, when
first recorded. The digests catch any change to the chains; they do not show that a chain is right, which is
the statistical tests' job.

They do **not** cover thinning, the separable step, proposals per node or `WeightedTnt`; exact-distribution and
statistical tests check those. A change that alters the chains is allowed when it is meant and the statistical
tests pass: its author records the new digests on Linux x86-64 (a failing test prints the one it got).
`tests/compiled.rs` carries a copy of the digest helper and of three recorded digests, so the new digests go in
both files, and the change in `CHANGELOG.md` ([CONTRIBUTING.md](../../CONTRIBUTING.md)).

The tests are compiled with `opt-level = 2` (`[profile.test]` in `Cargo.toml`), debug assertions on: the
statistical tests run about 7 times faster, and the digests are the same at every optimization level.
