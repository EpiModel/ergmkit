# Exact draws

**Concept.** A model of dyad-independent terms makes every dyad an edge independently, with probability
logistic(η). Such a network can be drawn exactly, without MCMC, in time proportional to the nodes and the
edges, not the n²/2 dyads.

**For users:** a model compiled without persistence and with `Control { sampler: Sampler::Exact(draw), .. }`
replaces its network with a fresh exact draw at every `step` (which returns 0 proposals): `Draw::Thinning` (the
default) or `Draw::Types`. The formation model must be dyad-independent (`Error::NotDyadIndependent`), and for
a draw by types read categorical attributes only (`Error::NumericAttributes`) whose levels make at most 2,048
combinations (`Error::Unsupported`). The separable step uses the thinning draw for its formation part when the
formation model allows it.

## By node types: `Draw::Types`

- **Grouping:** nodes are grouped into types, distinct tuples of the attributes the model reads, in order of
  first appearance.
- **η once per pair of types,** at a dyad between two nodes with the attributes of a member of each (a
  `NodePair`).
- **Each pair's edges** are drawn by exponential skips over its dyads.

Cost: O(n + types² + edges). It needs categorical attributes, since a continuous one makes every node its own
type (`Error::NumericAttributes`). A **`DrawCache`** (internal) keeps the hazards of pairs of attribute codes
across draws, valid while the coefficients are unchanged: the code space is the attributes' levels, fixed when
the model is compiled. Given the same history of calls, the draws are the same, cached or not; after a shift of
the coefficients (`set_coefs` moving only constant terms such as `edges`), a cached predictor is the old one
plus the shift, so a cache made anew then may differ in the last bits. The compiled model keeps one, so it
survives `replace_population` (`src/engine/dyadindep.rs`). Its two tables have one cell per pair of codes, so
the levels of the attributes the model reads may make at most 2,048 combinations (32 MiB per table); more are
refused when the model is compiled and by `set_control` (`Error::Unsupported`): draw by thinning instead. Above
that size a draw without the cache would evaluate every pair of types at every step, far slower than thinning.

## By Poisson thinning: `Draw::Thinning`

The method of EpiModelHIV-p's `simulate_dyadindep()`, built on the model's [parts](04-Linear-predictor-parts.md):
- η = c + aᵢ + aⱼ + T[τᵢ, τⱼ] + r(i, j), where T + r, the table and the remainder, is bounded by B (the largest
  table cell plus the remainder terms' `eta_bound`);
- candidate pairs arrive as a Poisson process of rate exp(c + B) W²/2, the nodes drawn in proportion to
  wᵢ = exp(aᵢ) (an alias table);
- each candidate is kept with probability μᵢⱼ / (exp(c + B) wᵢ wⱼ), where μ = ln(1 + e^η).

Each dyad is then an edge with probability exactly logistic(ηᵢⱼ). Cost: O(n + candidates). Numeric attributes
cost nothing extra, which makes it the draw for models with `nodecov` or `absdiff` on age.

## Which one

| | by types | by thinning |
|---|---|---|
| attributes | categorical only | any |
| cost | grows with types² | grows with candidates (about exp(B) / mean(exp(T + r)) per edge) |
| kept state | a hazard cache, kept by the compiled model | none (the compiled model's parts) |
| time, one-off model of an EpiModel HIV model, 100k nodes | 2.25 ms | 4.19 ms |

Both draw the same distribution (`src/tests/thinning.rs` checks every dyad's probability, and compares the
two). In
a time step, the separable step uses thinning for a dyad-independent formation model
([The time step](05-Time-step.md)). For duration-1 networks (one-off contacts), an exact draw at every step
reaches the model's distribution, which tergm's chain does not.
