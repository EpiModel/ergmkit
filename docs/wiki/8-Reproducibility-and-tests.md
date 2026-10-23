# Reproducibility and tests

**Concept.** The same seed and inputs give the same chain, draw for draw, on every platform and across
versions. A change can then be checked by equality, on top of statistical tests.

## What fixes a chain

1. **The same random numbers in the same order.** `Rng` (xoshiro256**, seeded by splitmix64) is a value passed
   explicitly, never a global. The proposal, the acceptance test (`cutoff ≥ 0 || ln(u) < cutoff`, so u is drawn
   only when needed), the stopping rule's `round(unif())` and the exact draws consume numbers in a fixed order.
2. **The same floating-point operations in the same order:**
   - the linear predictor adds the nonzero changes in statistic order, from 0.0, with explicit loops (`math::
     eta_from`);
   - the parts add `c + aᵢ + aⱼ + T`, then each remainder term;
   - the proposal ratios, the stopping rule's decayed sums and the hazards are written in a fixed order;
   - `ln`, `exp`, `ln_1p` and `sqrt` are the platform's libm. `erfc` is not in Rust's std, so `math.rs` binds
     libm's: another implementation could differ in the last bit and change a decision when z is within 1e-6
     of the threshold.
3. **The same data-structure order:** edge arrays with swap-remove; nodes grouped by type in order of first
   appearance; members in node order.

## Tests

| file | what |
|---|---|
| `tests/golden.rs` | recorded digests of chains (MH proposal counts and edges in storage order) |
| `tests/distribution.rs` | exact distributions on a 4-node network, against a chi-square |
| `tests/thinning.rs` | every dyad's probability under thinning, thinning against the draw by types, a numeric structural zero |
| `tests/parts.rs` | plans from specs (and JSON), parts from outside, the step on parts against the per-term step |
| `tests/compiled.rs` | a compiled model's chains against the per-term step, through coefficient changes, attribute changes, departures and arrivals, and separably |
| `tests/spec.rs` | specs: names, coefficients by name, a model from a spec against a hand-built one, JSON, the example file |

**Golden digests** cover:
- `DynNet::step` with discordTNT and tergm's rule;
- the draw by types through every cache path;
- `sync_edges` and node churn.

They were checked against an independent reference implementation, draw for draw.

They do **not** cover thinning, the separable step, `PerNode` or `WeightedTnt`; exact-distribution and
statistical tests check those. A change meant to change the recorded chains needs new digests, after checking
the new chains statistically or against a reference.
