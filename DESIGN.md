# Design of ergmkit

The goals:
- reproducible chains: on one platform, with the same versions, the same seed gives the same chain, so a
  change meant to leave the chains alone is checked by equality (`src/tests/golden.rs`); across platforms and
  versions, chains sample the same distributions, which the statistical tests check;
- code that reads like the method;
- room to grow: new terms, attribute kinds, proposals, stopping rules and bindings, without touching the
  engine's core;
- one way in, as in Stan: a language (the model spec), a compiled model, and bindings that only call it.

The [wiki](docs/wiki/Home.md) explains each part, concepts first, then the technical choices, and walks
through the code ([Code walkthrough](docs/wiki/11-Code-walkthrough.md)). The main ones:

| choice | why | where |
|---|---|---|
| one public way in: `ModelSpec` → `CompiledStergm` → `step` | Stan's layout: the spec is the language, the compiled model the one entry point; `compile/` (attributes, terms, models, parts) and `engine/` (chain, proposals, stopping rules, draws) are crate-private, so they change freely | [Concepts](docs/wiki/1-Concepts.md), [Code walkthrough](docs/wiki/11-Code-walkthrough.md) |
| an edge array with an index, swap-remove | a uniform edge is one random index; the order follows from the history | [Networks and attributes](docs/wiki/2-Networks-and-attributes.md) |
| `u32` codes, `f64` values | narrower storage gained a few % of a step, measured at 100k | [Performance](docs/wiki/10-Performance.md) |
| terms as an enum, no custom terms | static dispatch in the hot loop; a new term is a new spec term, as a new function is a new language feature in Stan | [Terms and models](docs/wiki/3-Terms-and-models.md) |
| -Inf coefficients as structural zeros | a zero-probability dyad is never formed, and no NaN | [Terms and models](docs/wiki/3-Terms-and-models.md) |
| the linear predictor in precomputed parts (`Plan`, `Parts`, internal) | 17–40% faster steps; one decomposition for steps, thinning and the separable step | [The linear predictor in parts](docs/wiki/4-Linear-predictor-parts.md) |
| compiled models only, parts kept and updated in place | one path to test and document; a binding never re-sends or re-codes the attributes; a one-call simulation is compile, step, drop | [The time step](docs/wiki/5-Time-step.md) |
| proposals behind a crate-private trait, stopping rules one enum, no scorer trait | static dispatch in the hot loop; the mode and the stopping rule are chosen at run time from the `Control` | [The time step](docs/wiki/5-Time-step.md) |
| tergm's rule, proposals per node, or a fixed number (`StopControl`) | tergm's rule takes too few proposals at large sizes | [The time step](docs/wiki/5-Time-step.md) |
| the number per node calibrated once per model, offline (`calibrate`), not tested inside the step | a test on the chain's own path is biased (it stops when the path looks done); how many proposals a step needs is a property of the model, about constant per node across sizes | [Stopping rules](docs/wiki/12-Stopping-rules.md) |
| the separable step and exact draws beside tergm's chain (`Mode`) | exact persistence, half the formation proposals; exact turnover for duration-1 networks; tergm's chain stays the parity mode | [The time step](docs/wiki/5-Time-step.md), [Choosing a sampler](docs/wiki/13-Choosing-a-sampler.md) |
| models as data (`ModelSpec`), names as ergm's, columns by name | bindings build specs and re-implement nothing; the crate checks every input | [Specs and bindings](docs/wiki/7-Specs-and-bindings.md) |
| inputs checked once, when compiled or changed | the step carries no checks; a control that needs a model of some shape says why it cannot run | [The time step](docs/wiki/5-Time-step.md) |
| a generator passed explicitly (any `rand::Rng`, the caller's), fixed operation orders | the same chain from the same seed on one build, so a refactor is checked by equality | [Reproducibility and tests](docs/wiki/8-Reproducibility-and-tests.md) |
| std's `exp`, `ln` and `powf`; the `libm` crate for `erfc` only | std has no stable `erfc`; the platform's math library may change the last bits, so across platforms only the distributions are promised | [Reproducibility and tests](docs/wiki/8-Reproducibility-and-tests.md) |

Not implemented: estimation, directed and bipartite networks, shared-partner terms, an MCMC sampler for static
ERGMs with dyad-dependent terms ([Extending](docs/wiki/9-Extending.md)).
