# Changelog

ergmkit follows semantic versioning. Before 1.0, a minor version (0.1 → 0.2) may break the API or the model
spec, and a patch version does not. A change to the chains, which re-records the digests (`src/tests/golden.rs`
and `tests/compiled.rs`), is listed here.

## Unreleased

The chains are unchanged.

- **A -Inf coefficient is refused where an added edge can lower the statistic** (`Error::StructuralZero`): on
  `isolates`, and on `nodecov` when two nodes' values sum to less than 0, by `CompiledStergm::new` and
  `replace_population`. It used to give the opposite of what it asks, without an error (`isolates = -Inf` gave the
  empty network). Use a large negative finite coefficient instead.
- **Coefficients and numeric attribute values are limited to ±2^32** (4294967296). `CompiledStergm::new` and
  `set_coefs` refuse a larger finite coefficient (`Error::InvalidCoef`); `new`, `replace_population` and
  `ModelSpec::change_stats` refuse a larger value, whatever the coefficients (`Error::ValueOutOfRange`), and an
  `absdiff` whose change between its attribute's smallest and largest values passes 2^128
  (`Error::AbsDiffOutOfRange`, only possible with `pow` above 3). -Inf coefficients are still structural zeros. To
  [rescale an attribute](docs/wiki/03-Terms-and-models.md#rescaling-an-attribute), divide its values by k and
  multiply each of its coefficients, in both models, by k (k^pow for `absdiff`). Very large numbers used to
  overflow, which gave a wrong draw without an error, a panic, or a calibration recommending too few proposals.
- **`calibrate` checks the number of proposals it recommends, on a finer default ladder.** The ladder is now every
  1/8 from 1/8 to 4, instead of doubling. Each step is also read at every candidate times the safety factor, when
  that is below the reference, at no extra proposal (new field of the report, `products`). The threshold is now
  the smallest candidate from which every number read, up to that candidate times the safety factor, passes.
  Failures above the initial recommendation are retested once, on `replicates` more steps and the flows first
  tested (new field `Candidate::passes_retest`): a pass there counts, and the threshold must exceed every repeated
  failure. A retest about doubles the time and draws more random numbers. The recommendation is still the
  threshold times the safety factor, now a number that passed, or one making the reference's number of proposals;
  above the reference there is none, where 0.1.1 recommended a number it had not measured. `calibrate` now refuses
  a candidate that makes as many proposals as the reference on the network (`Error::InvalidControl`). A
  recommendation can be higher or lower than 0.1.1's.
- **Faster loading of edges,** when a model is compiled and at every `replace_population`: each edge is looked up
  once in the edge index instead of twice, and the index's slots take 12 bytes instead of 16. At 100,000 nodes,
  `replace_population` takes about 30% less time.
- **Faster separable steps:** drawing which edges persist no longer looks each edge up among those just formed,
  and computes a probability again only when the linear predictor changes. A step with an exact formation draw
  takes about a fifth less time at 100,000 nodes.
- **Documentation:** before a larger run, calibrate at its size, or at a smaller one with similar dynamics per
  node and enough replicates; a calibration compares mean flows only, and its margin does not bound the long-run
  error; `blocks` give their dyads probability 0, where ergm's `blocks()` holds them at their current state; the
  README's ergm formula now has the example spec's 21 statistics.

## 0.1.1 (2026-12-28)

- **Faster draws by types when only the edges coefficient changes,** as when it follows the population's size at
  every step: the cache keeps each pair of types' predictor without the edges term and adds the new coefficient
  to it, instead of evaluating every pair again. An updated model still draws as a fresh compile with the same
  coefficients. The cache takes up to 64 MiB, from 32.
  - The edges term is now added last to the predictor in the draw by types, which can change its last bit, and
    so, rarely, a chain. The recorded digests are unchanged.

## 0.1.0 (2026-12-15)

The first release.

- **Models as data:** `ModelSpec` lists a model's terms and the attributes they read, every level kept. It is
  JSON with the `serde` feature, format version 1 (`SPEC_VERSION`).
  - Terms: `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`),
    `concurrent`, `degrange(from)` and `isolates`, in undirected networks. The terms with arguments have
    constructors (`TermSpec::nodematch("race")`, `TermSpec::absdiff("age", 1.0)`).
  - Structural zeros, as -Inf coefficients or blocks.
  - One coefficient per statistic, in the order of the terms and of each term's levels (`n_stats` counts
    them; the blocks take none), and change statistics in that order. The crate does not name statistics or
    read a fit's coefficient names: the caller, whose language decides how a name is written, puts its fit's
    coefficients in that order.
- **Compiled models:** `CompiledStergm` compiles the formation and persistence specs with their coefficients
  (each a `ModelInput`: a spec and its coefficients, named fields rather than a tuple), the nodes' attributes and
  a network, then steps. Between steps it takes new coefficients and the population (`replace_population`: the
  nodes' attributes and the network). It is `Clone`: replicates fork from one compiled state.
- **Samplers** (`Sampler`, in a `Control`):
  - tergm's chain, with discordTNT proposals;
  - the separable step;
  - exact draws from dyad-independent models, by thinning or by node types.
- **Stopping rules** (`StopControl`): tergm's adaptive rule, a number of proposals per node, or a fixed number.
- **Calibration:** `CompiledStergm::calibrate` measures how many proposals per node a model's steps need. Each
  reference step is read at every candidate on the way (a step with fewer proposals is the start of one with
  more), with paired equivalence tests. A flow is identified by its `direction` (`FlowDirection`: formation or
  dissolution) and `statistic_index`, its statistic's zero-based position in the formation or the persistence
  spec (the formation spec's without one). `Calibration::validate` checks the settings alone. In the separable
  step, the dissolutions are reported but never tested (every candidate shares the reference's): with no
  tested formation flow, there is no threshold or recommendation.
- **Checked inputs, one `Error`:** inputs are checked when a model is compiled or changed, and nothing changes
  when one is refused. Among the variants:
  - columns: `MissingAttribute`, `UnknownAttribute`, `DuplicateAttribute`, `AttributeKind` (codes for a
    numeric attribute, or the reverse), `AttributeLength`, `CodeOutOfRange`, `NonFiniteValue`;
  - coefficients: `CoefLength`, `InvalidCoef` (with a zero-based index);
  - the population and its edges: `TooFewNodes` (fewer than 2 nodes), `InvalidNode`, `SelfLoop`,
    `DuplicateEdge`;
  - specs and controls: `InvalidSpec` (`absdiff` with a negative `pow`, for instance), `InvalidControl`,
    `Unsupported`, `NotDyadIndependent`, `NumericAttributes`.
- **Steps that can fail:** `CompiledStergm::step` returns `Result<u32, Error>`. tergm's chain and the draw by
  types never fail. A draw by thinning (exact, or a separable step's formation) whose rate of candidates
  overflows, or passes a million per dyad, is an error, checked before any change: the network stays as it was.
  The node weights are scaled by the largest nodal value and the rate is computed in log space, so a large
  intercept that cancels large nodal values is drawn at its probability; nodal values so far apart that a
  node's weight is still subnormal or 0 are refused the same way. The bound is raised by the sums' rounding error,
  so coefficients large enough for it to matter (near 1e18) are refused rather than drawn short; a predictor
  part that overflows to NaN is refused too, rather than read as -Inf, as is a numeric term whose statistic
  times its coefficient overflows. A zero coefficient is skipped in every sampler's linear predictor, so a term
  at 0 plays no part however large its statistic.
- **The draw by types' code space** is the levels of the attributes the model reads, at most 2,048
  combinations (`Error::Unsupported` beyond, when the model is compiled or its control set), so its hazard
  cache holds whatever the population. Any change of the coefficients resets the cache, so an updated model
  draws as a fresh compile with the same coefficients.
- **Room to grow:** `Error`, `TermSpec`, `Sampler`, `Draw` and `StopControl` are non-exhaustive, as are the
  calibration's report types (`CalibrationReport`, `Flow`, `Candidate`): a new variant or field is not a
  breaking change.
- **Controls as data:** with the `serde` feature, `Control`, `Sampler`, `Draw`, `StopControl`, `TergmControl`
  and `Calibration` read and write (a field left out takes its default, an unknown one is an error), and a
  calibration's report writes: `flows` (`"direction": "formation"` or `"dissolution"`, `"statistic_index"`,
  then the flow's distribution), `candidates` (one per number of the ladder), `threshold` and `per_node`.
- **Reproducible chains:** on one platform, the same seed, inputs, ergmkit version and dependency versions
  give the same chain. Across platforms, versions and dependency updates, chains are statistically equivalent:
  they sample the same distributions, which the statistical tests check on Linux, macOS and Windows. They are
  not bit-identical there.
  - `step` and `calibrate` take any `rand::Rng`: the crate does not pick a generator. `rand` is re-exported,
    since the caller's generator must implement its major version's `Rng`. The draws are `rand`'s and
    `rand_distr`'s.
  - The golden digests are regression tests, recorded on Linux x86-64 with `rand_xoshiro`'s
    `Xoshiro256StarStar` (a dev-dependency) and ignored on other platforms. A change meant to alter the chains
    re-records them once the statistical tests pass, and is listed here.
  - `exp`, `ln` and `powf` are std's, which call the platform's math library. `absdiff` with `pow` 1 or 2 makes
    no call.
  - `erfc`, for tergm's stopping rule, comes from the `libm` crate (pure Rust). It is the crate's only use of
    `libm`, since std has no stable `erfc`.
  - No `unsafe` (`unsafe_code` is `forbid`).
- **Citing:** `CITATION.cff`, with the author (Adrien Le Guillou, ORCID) also in `Cargo.toml`.
