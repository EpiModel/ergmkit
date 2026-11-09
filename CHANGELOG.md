# Changelog

ergmkit follows semantic versioning. Before 1.0, a minor version (0.1 → 0.2) may break the API or the model
spec, and a patch version does not. A change to the recorded chains (`src/tests/golden.rs`) is listed here.

## 0.1.0 (unreleased)

The first release.

- **Models as data:** `ModelSpec` lists a model's terms and the attributes they read, every level kept. It is
  JSON with the `serde` feature, format version 1.
  - Terms: `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`),
    `concurrent`, `degrange(from)` and `isolates`, in undirected networks.
  - Structural zeros, as -Inf coefficients or blocks.
  - ergm's names for the statistics, coefficients by name, and change statistics.
- **Compiled models:** `CompiledStergm` compiles the formation and persistence specs with their coefficients,
  the nodes' attributes and a network, then steps. Between steps it takes new coefficients, attributes,
  departures, arrivals and networks.
- **Samplers** (`Control`):
  - tergm's chain, with discordTNT proposals;
  - the separable step;
  - exact draws from dyad-independent models, by thinning or by node types.
- **Stopping rules** (`StopControl`): tergm's adaptive rule, a number of proposals per node, or a fixed number.
- **Calibration:** `CompiledStergm::calibrate` measures how many proposals per node a model's steps need. Each
  reference step is read at every candidate on the way (a step with fewer proposals is the start of one with
  more), with paired equivalence tests: 31% less time than separate candidate steps, with the same
  decisions.
- **Steps that can fail:** `CompiledStergm::step` returns `Result<u32, Error>`. A draw by thinning (exact, or
  a separable step's formation) whose rate of candidates overflows is an error, checked before any change: the
  network stays as it was. It panicked before, and an exact draw had already cleared the network.
- **`erfc` from the `libm` crate:** the stopping rule's `erfc` comes from the `libm` crate (pure Rust, no
  dependencies of its own) instead of a binding to the platform's math library: the same bits on every
  platform, and no `unsafe` (`unsafe_code` is now `forbid`). The recorded chains are unchanged.
- **`rand`:** `Rng` is `rand_xoshiro::Xoshiro256StarStar`, seeded with `SeedableRng::seed_from_u64` (was
  `Rng::seed_from`), the same stream as ergmkit's own xoshiro256\*\*. The draws are `rand`'s and `rand_distr`'s
  (`random_range`, `random_bool`, `Exp1`, `WeightedAliasIndex`). Recorded chains: main and casual unchanged;
  the one-off chain and the exact draws changed. `step` and `calibrate` take any `rand::Rng`.
- **Refused inputs** (no silent behaviour): a population of fewer than 2 nodes, at compilation or after
  departures (`Error::TooFewNodes`), and `absdiff` with a negative `pow`.
