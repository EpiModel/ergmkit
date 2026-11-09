# Reproducibility and tests

**Concept.** The same seed and inputs give the same chain, draw for draw, on Linux, macOS and Windows
and across versions. A change can then be checked by equality, on top of statistical tests.

## What fixes a chain

1. **The same random numbers in the same order.** `Rng` (`rand_xoshiro`'s xoshiro256**, seeded by splitmix64) is a value passed
   explicitly, never a global. The proposal, the acceptance test (`cutoff ≥ 0 || random_bool(exp(cutoff))`, so a
   number is drawn only when needed), the stopping rule's `random::<bool>()` and the exact draws consume numbers
   in a fixed order. The draws are `rand`'s and `rand_distr`'s, whose values may change in a minor release: the
   chains hold for the versions in `Cargo.lock`.
2. **The same floating-point operations in the same order:**
   - the linear predictor adds the nonzero changes in statistic order, from 0.0, with explicit loops (`math::
     eta_from`);
   - the parts add `c + aᵢ + aⱼ + T`, then each remainder term;
   - the proposal ratios, the stopping rule's decayed sums and the hazards are written in a fixed order;
   - `ln`, `exp`, `ln_1p` and `powf` are std's, which call the platform's math library: every sampler uses
     `ln` and `exp` (discordTNT's ratio, the acceptance test), the exact draws `exp` and `ln_1p`, and `absdiff`
     `powf`; `rand_distr`'s `Exp1` reads its own tables. (`sqrt` too, but IEEE rounds it exactly everywhere.)
   - `erfc` is not in Rust's std, so `math.rs` takes the `libm` crate's, a Rust port of musl's libm: the same
     code, so the same bits, on every platform. Only tergm's stopping rule uses it, and the calibration's
     critical value: another implementation, or a `libm` release that changed it, could differ in the last bit
     and change the rule's decision when z is within 1e-6 of the threshold. `PerNode`, `Fixed` and the exact
     draws do not use it.

   CI (`.github/workflows/ci.yml`) runs the golden digests on Linux (x86-64, glibc), macOS (arm64) and Windows
   (x86-64, MSVC): their math libraries give the same chains. A platform whose library rounds differently could
   give other chains, and its digest tests would fail.
3. **The same data-structure order:** edge arrays with swap-remove; nodes grouped by type in order of first
   appearance; members in node order.

## Tests

The internals are tested inside the crate (`src/tests/`, which reach crate-private items); the public API in
`tests/`. CI runs them on Linux, macOS and Windows, with the lints (fmt, clippy and docs, warnings as errors) and a check
with Rust 1.85, the declared minimum.

| file | what |
|---|---|
| `src/tests/golden.rs` | recorded digests of chains (MH proposal counts and edges in storage order) |
| `src/tests/distribution.rs` | exact distributions on a 4-node network, against a chi-square: tergm's chain, the separable step, `WeightedTnt`, a structural zero; proposals per node |
| `src/tests/thinning.rs` | every dyad's probability under thinning, thinning against the draw by types, a numeric structural zero |
| `src/tests/parts.rs` | plans from specs; the chain on parts against the per-term chain |
| `src/tests/compiled.rs` | a compiled model, built from specs, against the per-term chain on models built term by term, through coefficient changes, attribute changes, departures and arrivals, and separably |
| `src/tests/spec.rs` | a model from a spec against the same model built term by term |
| `src/tests/calibration.rs` | a calibration's flows against the statistics' changes counted by hand; its decision on made-up replicates |
| `tests/compiled.rs` | through the public API: specs give the golden digests of `src/tests/golden.rs`; the controls and inputs a compiled model refuses; exact draws across population changes |
| `tests/spec.rs` | specs: names, coefficients by name, change statistics, blocks, validation, JSON, the example file |
| `tests/calibration.rs` | a calibration on a small network at equilibrium: too few proposals fail, the reference's dissolutions match their exact expectation; the steps and settings it refuses |

`src/tests/mod.rs` holds the tests' helpers: a step on parts built for the call (the reference a compiled model
is compared with), and the stopping rules by name.

**Golden digests** cover:
- tergm's chain (discordTNT, tergm's rule) on three networks, with the edges coefficient moving and nodes
  deleted and added; `tests/compiled.rs` gets the same digests from specs, through `CompiledStergm`;
- the draw by types through every cache path, including a cache kept across rebuilt networks.

They were checked against an independent reference implementation, draw for draw.

They do **not** cover thinning, the separable step, proposals per node or `WeightedTnt`; exact-distribution and
statistical tests check those. A change meant to change the recorded chains needs new digests, after checking
the new chains statistically or against a reference.
