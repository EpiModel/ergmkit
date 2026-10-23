# ergmkit wiki

ergmkit simulates exponential-family random graph models (ERGMs) and their separable temporal version
(STERGMs). It does what statnet's `simulate()` does for the terms it supports, without R, from one seed to the
same chain on every platform. It is a library: applications build their models from its terms, or from a model
spec (JSON) that bindings such as the R package produce from ergm formulas.

## How to read this wiki

Start with **[Concepts](1-Concepts.md)**: one page, no code, what each piece is and why it exists. Every
concept there links to the page that explains it technically. You only need the pages of the parts you work on.

| page | concept | technical |
|---|---|---|
| [Concepts](1-Concepts.md) | everything, briefly | — |
| [Networks and attributes](2-Networks-and-attributes.md) | the graph, node attributes | edge array and index, degrees, codes and values |
| [Terms and models](3-Terms-and-models.md) | statistics, change statistics, coefficients | `Term`, `AnyTerm`, `Model`, `Coefs`, structural zeros |
| [The linear predictor in parts](4-Linear-predictor-parts.md) | precomputing what does not depend on the network | `Plan`, `Parts`, stateless and compiled |
| [The time step](5-Time-step.md) | one step of a STERGM | `DynNet`, discordTNT, stopping rules, the separable step, `CompiledStergm` |
| [Exact draws](6-Exact-draws.md) | dyad-independent models without MCMC | thinning, draw by node types |
| [Specs and bindings](7-Specs-and-bindings.md) | models as data, other languages | `ModelSpec`, `Plan` as JSON, the R package |
| [Reproducibility and tests](8-Reproducibility-and-tests.md) | the same chain from the same seed | what fixes a chain, golden digests, exact distributions |
| [Extending](9-Extending.md) | new terms, attribute kinds, estimation | what each extension touches |
| [Performance](10-Performance.md) | where the time goes | measurements at 100k and 1M nodes |

The format of the model spec is in the [README](../../README.md#the-model-spec-json); the choices behind
the design, in short, in [DESIGN.md](../../DESIGN.md).
