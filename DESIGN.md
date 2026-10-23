# Design of ergmkit

The goals:
- reproducible chains: the same seed gives the same chain on every platform and across versions, so changes
  are checked by equality (`tests/golden.rs`) on top of the statistical tests;
- code that reads like the method;
- room to grow: new terms, attribute kinds, proposals, stopping rules and bindings, without touching the
  engine's core.

The [wiki](docs/wiki/Home.md) explains each part, concepts first, then the technical choices. The main ones:

| choice | why | where |
|---|---|---|
| an edge array with an index, swap-remove | a uniform edge is one random index; the order follows from the history | [Networks and attributes](docs/wiki/2-Networks-and-attributes.md) |
| `u32` codes, `f64` values | narrower storage gained a few % of a step, measured at 100k | [Performance](docs/wiki/10-Performance.md) |
| built-in terms as an enum, others behind the trait | static dispatch in the hot loop, custom terms still possible | [Terms and models](docs/wiki/3-Terms-and-models.md) |
| -Inf coefficients as structural zeros | a zero-probability dyad is never formed, and no NaN | [Terms and models](docs/wiki/3-Terms-and-models.md) |
| the linear predictor in precomputed parts (`Plan`, `Parts`) | 17–40% faster steps; one decomposition for steps, thinning and the separable step | [The linear predictor in parts](docs/wiki/4-Linear-predictor-parts.md) |
| stateless calls and compiled models, the same chains | stateless is simple and serializable; compiled avoids re-sending attributes | [The linear predictor in parts](docs/wiki/4-Linear-predictor-parts.md) |
| the step generic over proposal, stopping rule and scorer | no virtual call in the hot loop | [The time step](docs/wiki/5-Time-step.md) |
| tergm's rule or proposals per node | tergm's rule takes too few proposals at large sizes | [The time step](docs/wiki/5-Time-step.md) |
| the separable step beside tergm's chain | exact persistence, half the formation proposals; tergm's chain stays the parity mode | [The time step](docs/wiki/5-Time-step.md) |
| models as data (`ModelSpec`), names as ergm's | bindings build specs and re-implement nothing | [Specs and bindings](docs/wiki/7-Specs-and-bindings.md) |
| inputs checked once, at construction | the step carries no checks; methods that need a model of some shape say why they cannot run | [Terms and models](docs/wiki/3-Terms-and-models.md) |
| an explicit `Rng`, fixed operation orders, libm's `erfc` | reproducible chains | [Reproducibility and tests](docs/wiki/8-Reproducibility-and-tests.md) |

Not implemented: estimation, directed and bipartite networks, shared-partner terms, an MCMC sampler for static
ERGMs with dyad-dependent terms ([Extending](docs/wiki/9-Extending.md)).
