# ergmkit wiki

ergmkit simulates exponential-family random graph models (ERGMs) and their separable temporal version
(STERGMs). It does what statnet's `simulate()` does for the terms it supports, without R: one seed gives one
chain on one platform, and the same distributions on every platform. It is a Rust library with one way in: a
model is a spec (data, JSON with the `serde` feature); the crate compiles it with its coefficients, one per
statistic in the spec's order, the nodes' attributes and a network, and steps it.

## How to read this wiki

Start with **[Concepts](01-Concepts.md)**: one page, no code, what each piece is and why it exists. Every
concept there links to the page that explains it technically. Then **[Choosing a sampler](13-Choosing-a-sampler.md)**
says which sampler fits which model. You only need the pages of the parts you work on.

### For users: building and running models

| page | concept | technical |
|---|---|---|
| [Concepts](01-Concepts.md) | everything, briefly | — |
| [Choosing a sampler](13-Choosing-a-sampler.md) | which sampler to use in which case, and why | `Control`: `Sampler`, `StopControl`, `discordance_fraction` |
| [Networks and attributes](02-Networks-and-attributes.md) | the graph, node attributes | `Dyad`, the read-only `Network`, columns by name |
| [Terms and models](03-Terms-and-models.md) | statistics, change statistics, coefficients | the terms of the specs, structural zeros |
| [The time step](05-Time-step.md) | one step of a STERGM | `CompiledStergm`, `Control`, `Sampler`, `StopControl`, the separable step |
| [Stopping rules](12-Stopping-rules.md) | how many proposals a step needs: a tutorial | tergm's rule, `PerNode`, `Fixed`; calibrating with `CompiledStergm::calibrate` |
| [Exact draws](06-Exact-draws.md) | dyad-independent models without MCMC | `Sampler::Exact`: thinning, draw by node types |
| [Model specs](07-Model-specs.md) | models as data, statistic order and coefficients, other languages | `ModelSpec`, `n_stats`, `change_stats`, JSON |
| [Reproducibility and tests](08-Reproducibility-and-tests.md) | the same chain from the same seed on one platform, the same distributions across platforms | what fixes a chain, golden digests as regression tests, exact distributions |
| [Performance](10-Performance.md) | where the time goes | measurements at 100k and 1M nodes |
| [Case study](15-Case-study.md) | the model most measurements come from | its networks, sizes and machines; what its numbers cannot show |

### For developers: how the crate works inside

| page | what |
|---|---|
| [Code walkthrough](11-Code-walkthrough.md) | what happens in the code when a model is compiled, stepped with each sampler, changed between steps and calibrated |
| [Data structures](14-Data-structures.md) | each structure, what it holds and what owns it, with diagrams and links to the source |
| [Terms and models](03-Terms-and-models.md) | the `Term` trait, `AnyTerm`, `Model`, `Coefs` (internal) |
| [The linear predictor in parts](04-Linear-predictor-parts.md) | `EtaDecomposition`, `EtaParts`: the precomputation behind every step (internal) |
| [The time step](05-Time-step.md) | `DynamicNetwork`, discordTNT, the stopping rules' state (internal) |
| [Reproducibility and tests](08-Reproducibility-and-tests.md) | which tests guard which chains |
| [Extending](09-Extending.md) | the steps to add a term; new attribute kinds, estimation, a cross-sectional draw: what each touches; the statnet terms not yet supported |

The format of the model spec is in the [README](../../README.md#the-model-spec-json); the choices behind
the design, in short, in [DESIGN.md](../../DESIGN.md).
