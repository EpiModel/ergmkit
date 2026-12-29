# Design of ergmkit

The goals:
- reproducible chains: on one platform, with the same versions, the same seed gives the same chain, so a
  change meant to leave the chains alone is checked by equality (`src/tests/golden.rs`); across platforms and
  versions, chains sample the same distributions, which the statistical tests check;
- code that reads like the method;
- room to grow: new terms, attribute kinds, proposals, stopping rules and bindings, without touching the
  engine's core;
- one way in, as in Stan: a language (the model spec), a compiled model, and bindings that only call it.

The code reads like the method by keeping its notation. The names below may be short at any scope: the
method's symbols, and the domain's words that read like abbreviations but are the names of the things. Any
other short name that outlives a few lines is an abbreviation, and takes a full name ([AGENTS.md](AGENTS.md)).

| symbol | what it is | where |
|---|---|---|
| `y` | a network, the one the statistics are evaluated on; in a step, the current network: the chain's network so far | `DynamicNetwork` (`engine/mod.rs`), `compile/term/`, `compile/parts.rs` |
| `y0` | the network at the start of the step | `engine/`, `calibration.rs` |
| `y1` | the network at the end of the step: a step moves y0 to y1 | `calibration.rs` (a step's flows) |
| `y \| y0`, `y & y0` | the union and the intersection of y and y0 (`y0 \| y1`, `y0 & y1` over a whole step): formation statistics are evaluated on the first, persistence statistics on the second | `DynamicNetwork`'s degrees, a term's `NetworkView`, `calibration.rs` |
| `discord` | the discord set y xor y0: the dyads toggled an odd number of times in the step | `DynamicNetwork`, `DiscordTnt` |
| `i`, `j` | a dyad's two nodes; a subscript `ij` is per dyad (`eta_ij`), a subscript `i` per node (`a_i`) | `Dyad::new`, the docs' formulas |
| `theta` | θ, a model's coefficients, one per statistic | `theta` in `math::eta_from`; elsewhere `coefs`, a `Coefs` once checked |
| `g`, Δg | g(y), a model's statistics of network y; Δg, a toggle's change statistics: g with the dyad as an edge minus g without it | `changes`, `Term::add_change` (`compile/term/`) |
| `eta` | η, the linear predictor of a toggle, θ · Δg, as in a generalized linear model: the dyad's log-odds of being an edge, given the rest of the network. Not ergm's η(θ), a curved model's canonical parameters, which the crate does not have ([Extending](docs/wiki/09-Extending.md) writes them map(θ)) | `Coefs::eta`, `EtaParts::eta`, `add_node_etas`, `eta_bound`; `Eta` in types: `EtaDecomposition`, `EtaParts`, `StergmEtaParts` |
| `mu` | μ, a dyad's hazard, ln(1 + e^η): its edge probability is 1 − e^−μ = logistic(η), so a Poisson count of mean μ is nonzero with exactly that probability | the thinning draw's docs (`engine/thinning.rs`), [Exact draws](docs/wiki/06-Exact-draws.md) |
| `tau` | τ, a node's type: its codes of the attributes the table's terms read, combined into one number; the code spells it `types` | `EtaParts` (`compile/parts.rs`), the wiki's formulas |
| `alpha` | α, the calibration's significance level, for each one-sided test | `Calibration::alpha` |
| `delta` | δ, the calibration's margin in a flow's own units: `margin` times the reference's mean | `Calibration::report` (`calibration.rs`) |
| `pval` | tergm's `MCMC.burnin.pval`: tergm's stopping rule passes its test once Pr(Z > z) > pval, Z standard normal and z the weighted mean of the discord set's growth over its standard error | `TergmControl::pval`, `TergmStop` (`engine/stop.rs`) |
| `flow` | what a step's formations, or its dissolutions, change a statistic by: a formation statistic's change from y0 to y0 \| y1, or a persistence statistic's (a formation statistic's, without a persistence model) from y0 & y1 to y0. EpiModel's word: its `si.flow` is a step's number of infections, as the `edges` flows are a step's numbers of formations and dissolutions; other statistics weigh them otherwise (`nodecov` sums an attribute over their ends, `isolates` gives 0 or less) | `Flow`, `CalibrationReport::flows` (`calibration.rs`) |
| `sd` | a standard deviation, R's `sd()` | `Flow::sd` (`calibration.rs`) |
| `m2` | M2, Welford's running sum of squared deviations from the mean: the sample variance is M2 / (n − 1) | `Moments` (`calibration.rs`) |
| `chi2` | χ², Pearson's chi-square statistic: it compares many steps' outcomes with their exact distribution | `src/tests/distribution.rs` |
| `dyad`, `Dyad` | an unordered pair of distinct nodes, a possible edge: n(n − 1)/2 of them on n nodes | `dyad.rs`, throughout |
| `n_nodes`, `n_edges`, `n_dyads` | the numbers of nodes, edges and dyads; in any name, `n_` reads "the number of" (`n_types`, `n_proposals`), and the rest of the name follows the rule | `Network`, the proposals and draws |
| `mh`, `n_mh` | Metropolis-Hastings (MH), the algorithm of the within-step chain; `n_mh`, a step's number of MH proposals, which `CompiledStergm::step` returns | `engine/mod.rs`, the crate docs' example, the tests |
| `tnt`, `Tnt` | ergm's tie / no tie (TNT) proposal: half the time an edge, half the time any dyad; tergm's discordTNT sometimes proposes a dyad of the discord set instead | `DiscordTnt`, `FormationTnt`, `tnt_probs` (`engine/proposal.rs`) |
| `mple` | maximum pseudo-likelihood estimation (MPLE): a logistic regression on the dyads' change statistics; not implemented | [Extending](docs/wiki/09-Extending.md) |
| `absdiff`, `nodecov`, `degrange`, ... | ergm's term names, spelled as ergm spells them, also in the types (`AbsDiff`, `NodeCov`) | `TermSpec` (`spec.rs`), `compile/term/`; [Terms and models](docs/wiki/03-Terms-and-models.md) |
| `attr` | ergm's term argument naming the node attribute a term reads (`nodematch(attr = "race")`), and the `blocks()` constraint's: in a spec, the attribute's name, also the JSON key; in a compiled term, its handle into the attribute table. Elsewhere an attribute is `attribute`, and a list of them `attributes`: a spec's (`ModelSpec::attributes`, also a JSON key) or the attribute table | `TermSpec`, `BlockSpec` (`spec.rs`), the terms of `compile/term/` |
| `Stergm`, `Tergm` | a separable temporal exponential-family random graph model (STERGM): a formation and a persistence model; tergm, the R package whose time step ergmkit runs | `CompiledStergm`, `StergmModel`, `TergmControl` |
| `rng` | a random number generator, rand's name for one: any `rand::Rng`, the caller's, passed to everything that draws | `CompiledStergm::step`, the proposals, the stopping rules, the draws |

The [wiki](docs/wiki/Home.md) explains each part, concepts first, then the technical choices, and walks
through the code ([Code walkthrough](docs/wiki/11-Code-walkthrough.md)). The main ones:

| choice | why | where |
|---|---|---|
| one public way in: `ModelSpec` → `CompiledStergm` → `step` | Stan's layout: the spec is the language, the compiled model the one entry point; `compile/` (attributes, terms, models, parts) and `engine/` (chain, proposals, stopping rules, draws) are crate-private, so they change freely | [Concepts](docs/wiki/01-Concepts.md), [Code walkthrough](docs/wiki/11-Code-walkthrough.md) |
| an edge array with an index, swap-remove | a uniform edge is one random index; the order follows from the history | [Networks and attributes](docs/wiki/02-Networks-and-attributes.md) |
| `u32` codes, `f64` values | narrower storage gained a few % of a step, measured at 100k, while steps were a small part of an epidemic simulation; `f32` values would leave the `f64` chains after a few hundred steps ([#3](https://github.com/EpiModel/ergmkit/issues/3)) | [#72](https://github.com/EpiModel/ergmkit/issues/72) |
| terms as an enum, no custom terms | static dispatch in the hot loop; a new term is a new spec term, as a new function is a new language feature in Stan | [Terms and models](docs/wiki/03-Terms-and-models.md) |
| -Inf coefficients as structural zeros | a zero-probability dyad is never formed, and no NaN | [Terms and models](docs/wiki/03-Terms-and-models.md) |
| the linear predictor in precomputed parts (`EtaDecomposition`, `EtaParts`, internal) | 17–40% faster steps; one decomposition for steps, thinning and the separable step | [The linear predictor in parts](docs/wiki/04-Linear-predictor-parts.md) |
| compiled models only, given the whole population at each step | one path to test and document; the model, coefficients, controls and cached hazards stay, and every node's parts are recomputed, which costs about as much as tracking which nodes changed and needs no node identity; a one-call simulation is compile, step, drop | [The time step](docs/wiki/05-Time-step.md) |
| proposals behind a crate-private trait, stopping rules one enum, no scorer trait | static dispatch in the hot loop; the sampler and the stopping rule are chosen at run time from the `Control` | [The time step](docs/wiki/05-Time-step.md) |
| tergm's rule, proposals per node, or a fixed number (`StopControl`) | tergm's rule takes too few proposals at large sizes | [The time step](docs/wiki/05-Time-step.md) |
| the number per node calibrated once per model, offline (`calibrate`), not tested inside the step | a test on the chain's own path is biased (it stops when the path looks done); how many proposals a step needs is a property of the model; per node, what a flow needs is about constant across sizes with similar dynamics per node | [Stopping rules](docs/wiki/12-Stopping-rules.md) |
| the recommendation is the threshold times a safety factor, every number read between them passing; a failure above it is retested once | a lone pass does not show that a candidate is enough, and one unlucky failure far above should not override it; no failure inside the initial range gets a second chance | [Stopping rules](docs/wiki/12-Stopping-rules.md) |
| the separable step and exact draws beside tergm's chain (`Sampler`) | exact persistence and no proposals spent on it (measured: half or as many formation proposals as tergm's chain); exact turnover for duration-1 networks; tergm's chain stays the sampler for parity | [The time step](docs/wiki/05-Time-step.md), [Choosing a sampler](docs/wiki/13-Choosing-a-sampler.md) |
| models as data (`ModelSpec`), coefficients by position, columns by name | bindings build specs and re-implement no statistic; the crate checks every input; a statistic's name depends on the caller's language (how R writes a number, for one), so the caller names the statistics and orders its coefficients | [Model specs](docs/wiki/07-Model-specs.md) |
| inputs checked once, when compiled or changed | the step carries no checks; a control that needs a model of some shape says why it cannot run | [The time step](docs/wiki/05-Time-step.md) |
| a generator passed explicitly (any `rand::Rng`, the caller's), fixed operation orders | the same chain from the same seed on one build, so a refactor is checked by equality | [Reproducibility and tests](docs/wiki/08-Reproducibility-and-tests.md) |
| std's `exp`, `ln` and `powf`; the `libm` crate for `erfc` only | std has no stable `erfc`; the platform's math library may change the last bits, so across platforms only the distributions are promised | [Reproducibility and tests](docs/wiki/08-Reproducibility-and-tests.md) |

Not implemented: estimation, directed and bipartite networks, shared-partner terms, a dedicated sampler for
static ERGMs (a burn-in, then draws an interval apart; one draw is a step without persistence)
([Extending](docs/wiki/09-Extending.md)).
