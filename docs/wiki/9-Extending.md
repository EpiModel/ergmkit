# Extending

What each extension touches, from the smallest to the largest.

## A statnet term

A term is a term of the language: it lives in the crate, with its spec. The [Code
walkthrough](11-Code-walkthrough.md#5-adding-a-term) follows the same steps through the code. [Statnet terms not
yet supported](#statnet-terms-not-yet-supported) says which terms could come next, and what each takes.

**A dyad-independent term** (another `nodemix` variant, `attrcov`, `smalldiff`):
1. **The term** in `src/compile/term/`: a struct with `impl Term`: `len()`, `add_change()`,
   `is_dyad_independent() → true`, `attribute_ids()` (the ids of the categorical columns it reads),
   `is_categorical()`, and `split()` with `node_eta`/`add_node_etas` or `eta_bound`. That is enough for the
   parts, both exact draws and the separable step. `attribute_ids()` must list every categorical column the term
   reads: the parts follow it, so a missing one gives a stale table, and a stale `reads()` (the parts are not
   refreshed when that column changes).
2. **The enum:** its name in the `built_in!` list, so that it is dispatched statically (the macro writes the
   `AnyTerm` variant, the dispatch and the `From` impl).
3. **The spec,** in `src/spec.rs`: a `TermSpec` variant, with a constructor if it has arguments
   (`TermSpec::nodematch`); its JSON form (`RawTerm`'s fields, `TryFrom<RawTerm>` and `From<TermSpec>`); its
   checks (`validate`); its statistics' names, as ergm writes them (`names`), and their number (`n_stats_of`,
   which counts without writing the names); and its construction (`build`). `TermSpec` is non-exhaustive, so
   a new variant breaks no caller.
4. **The binding:** the formula parser (ergmkit-R's `compile_term()` in `R/spec.R`) maps ergm's arguments to the
   spec's fields.
5. **Tests:** its change statistics against ergm's (`summary()` differences, in the R package), the names
   against ergm's, and its exact draw's probabilities. `src/tests/parts.rs` (the parts against
   `EtaDecomposition::residual`, every term evaluated at every toggle) is the test that catches a wrong
   `split`, `node_eta` or `attributes`: add the term to its models.

**A degree term** (`degree(k)`, `gwdegree`): `NetworkView::degrees` already holds what it needs. `split()`
stays `None`, so it goes to the remainder.

## A new kind of attribute

Categorical (`u32` codes) and numeric (`f64`) columns exist. A new kind, a matrix for `edgecov` say, needs a
column type in `Attributes` with a handle, a kind in the spec (`AttributeSpec`, an `AttributeColumn` variant,
and its place in `spec::GivenColumns`, the intake of columns that `spec::attribute_table` and
`CompiledStergm`'s arrivals share), and the terms that read it. The parts work unchanged if the terms say
their `split()`.

## Shared-partner terms (triangles, `gwesp`)

These need the neighbourhoods of the network a statistic is evaluated on (y ∪ y₀ or y ∩ y₀ within a step), and
the step keeps only their degrees. Two ways:
- keep those two networks in full (memory, and some speed);
- derive their neighbourhoods from y and the discord set: N_{y∪y₀}(i) = N_y(i) ∪ (i's discord partners not in
  y), and likewise for y ∩ y₀.

Either way, `NetworkView` gains neighbourhoods, and `Network` an adjacency structure, since its edge array
cannot list a node's partners. Such terms are dyad-dependent, so they go to the remainder.

## Directed and bipartite networks

`Dyad` is unordered and `Network` undirected. Directed networks need ordered dyads, in- and out-degrees, and
directed terms. Bipartite ones need a split of the node set and proposals within the allowed pairs. Both touch
the network, the proposals and the terms, though not the parts, the stopping rules or the specs' framework.

## An estimation engine

ergmkit simulates; it fits nothing. What estimation would need, in order of use for EpiModel, which fits a
cross-sectional ERGM (the formation model, with a dissolution offset):
1. **Network statistics g(y).** The terms only give change statistics. g(y) is the sum of the changes as y's
   edges are added one by one, or a `summary` method per term.
2. **A sampler for static ERGMs with dyad-dependent terms.** It is the step's machinery without the temporal
   parts: TNT, no discord set, a burn-in and an interval. Exact draws already cover dyad-independent models.
3. **An optimizer:**
   - **MPLE:** a logistic regression on the change statistics of the dyads. It is exact for dyad-independent
     models, and with the parts it reduces to counts per pair of node types, which is very fast;
   - **MCMLE:** Geyer–Thompson importance sampling from the sampler's networks, Newton steps with the
     sample's covariance;
   - or stochastic approximation.

   EpiModel fits to target statistics, which also needs a way to build a starting network that matches them
   (ergm's SAN).
4. **For temporal models:** with a separable model, conditional MLE splits into two ERGMs given y₀; EGMME
   (fitting to equilibrium statistics) needs the time step itself.

What is there to build on: change statistics for every term, the parts, the exact draws, the MCMC machinery, an
explicit RNG and specs. An `estimate` module would sit beside `engine`, on the same `Model` and `Coefs`, with a
public entry point that takes specs, as `CompiledStergm` does.

## A starting network (a reset)

A reset replaces a network's edges with a fresh draw from its cross-sectional model, independent of the current
edges. A simulation needs one at its start. Other uses could need one at any time.

**What EpiModel does at t0** (`sim_nets_t1()`):
- **The draw.** Each network is drawn by ergm from its formation model at the cross-sectional coefficients
  (`coef.form.crude`), starting from the fit's network: `simulate(formula, coef = coef.form.crude, basis = <fit's
  network>, dynamic = FALSE)`. An HIV model on EpiModel, for example, uses a burn-in of 2e5 proposals.
- **The order.** The networks are drawn in turn, with a `dat.updates` hook between them. A network whose terms
  read the others' degrees (`nodefactor("deg.casl")` in a main network, say) sees the degrees of the networks
  already drawn.
- **Then step 1**, the first dynamic step.

**What is chosen for now: no reset in the crate.** EpiModel keeps its own t0, and ergmkit steps the networks
from step 1. Each network's model is compiled on its t0 network.
- **Skipping the draw is not an option.** The fits' own networks look like a natural start, but they fail when
  networks read each other's degrees.
  - Each network is fitted on its own, with degree attributes assigned to match the targets. At t0 the hook
    replaces those attributes with the other fits' realized degrees, which are unrelated to them.
  - In the HIV model at 10k nodes, the fits' networks are then far off target. Main ties on nodes with two
    casual partners are +49% (z +10); casual ties on nodes with a main partner are +34% (z +11).

**The alternative: a reset with the API as it is.** A separate model per network is compiled once with the
cross-sectional coefficients and no persistence model, then stepped once. Without a persistence model, the
formation model is scored on the network itself, so the step is an ERGM chain.
- **A dyad-independent model** is drawn exactly (`Sampler::Exact`, [Exact draws](6-Exact-draws.md)).
- **A dyad-dependent model** runs a chain from the empty network, so no old edge survives. It uses
  `discordance_fraction` 0 and `StopControl::PerNode`.
- **The check, against ergm.** At 10k, the draws were compared with ergm's long chain from each model (1000
  networks, 10 proposals per node apart). There were 50 draws per setting, with Hotelling's T² on the formation
  statistics.

  | Model | Proposals per node | p |
  |---|---:|---:|
  | main (`concurrent`, `degrange`) | 20 | 0.04 |
  | main | 50 | 0.56 |
  | casual | 20 | 0.11 |
  | one-off (dyad-independent, exact) | — | 0.68 |

  The number of proposals per node a start from empty needs does not depend on the size. At 10 per node, main's
  mean degree falls short by the same share at 10k and at 100k (−1.6% and −1.3%).
- **In the HIV model**, drawing the three networks this way in EpiModel's order matched EpiModel's t0 for main
  and casual over 30 simulations (|z| < 1.8 on 39 statistics). The one-off is where they differed.
  - At t0's attributes, the one-off's equilibrium is 430–434 edges: the exact draw and an ergm chain of 2e6
    proposals agree.
  - EpiModel's 2e5 proposals from the fit's network reach only 400 edges.
- **The runtime cost:**

  | Nodes | Compile | Chain, 50 proposals per node, per network | Exact draw | ergm's t0 draw (2e5 proposals), per network |
  |---:|---:|---:|---:|---:|
  | 10k | 2 ms | 150–165 ms | 1 ms | 256–527 ms |
  | 100k | 12–15 ms | 2.2–2.5 s (measured at 10 per node, scaled) | 12 ms | |
  | 1M | | about 25–30 s (extrapolated) | | |

  A step costs about 3.3 ms per proposal per node at 10k. ergmkit makes ergm's 2e5 proposals in about 70 ms.
  - **In a 70-year run of the HIV model at 100k** (30–42 minutes), a reset of its three networks costs about 5 s,
    under 0.3% of the run.
  - **Against EpiModel's fixed 2e5 proposals,** the work per node falls as the population grows. That draw keeps
    2%, 42% and 88% of the start's main edges at 10k, 100k and 1M. A reset at a number of proposals per node
    scales with the population instead.

**If it comes back:**
- give the cross-sectional coefficients when the model is compiled, and add a `reset` that replaces the network
  (exact or a chain from empty, by the model's terms);
- every tie's age becomes 0, which only matters for models whose dynamics depend on tie age (none in ergmkit);
- when networks feed each other's attributes, the order of resets is the caller's;
- a population-size rule for the coefficients applies to both coefficient sets.

## Bindings

Any language with a foreign-function interface can bind the crate: PyO3 for Python, or a small `ergmkit-capi`
crate exporting a C ABI for Julia and others. A binding builds `ModelSpec`s (JSON) from its own syntax, codes
its attribute values with the spec's levels, and calls a compiled model
([Specs and bindings](7-Specs-and-bindings.md)).

## Statnet terms not yet supported

This section lists the statnet terms that ergmkit could add, cheapest first. It draws on the term documentation
of ergm 4.13 and tergm 4.2 (155 terms and operators) and on EpiModel's three terms of its own. The supported
terms are in [Terms and models](3-Terms-and-models.md#for-users-the-terms-of-a-spec). ergm's level selections
(`levels = -1`, `levels2 = -1`) already work: the spec keeps every level, and the statistics a fit dropped get
coefficient 0.

**Scope.** ergmkit's networks are binary, undirected and one-mode. That leaves about 75 of the 155. The
directed, bipartite and valued terms are listed [at the end](#out-of-scope).

### What a term costs

What a term's change statistic reads decides two things: the work it takes, and which samplers can run it. The
parts are explained in [Terminology](1-Concepts.md#terminology-a-terms-shape-and-its-part).

| The change statistic of dyad ij reads | Part | Samplers | Work |
|---|---|---|---|
| categorical attributes of i and j | constant, nodal or table | all: chain, separable, draw by thinning, draw by types | one term |
| numeric attributes of i and j | nodal or remainder | all but the draw by types | one term |
| the degrees of i and j | remainder | the chain; also the separable step, when in the formation model | one term |
| more of the network: partners, shared partners, edge ages, totals | remainder | the chain, as for degrees | new state in the step |

"One term" means the five steps of [A statnet term](#a-statnet-term).

### 1. Binding only

These need changes to ergmkit-R only, not the crate.

| Term | What it takes |
|---|---|
| `nodemain(attr)` | An alias of `nodecov`. |
| `nodematch(keep = )` | ergm's old name for `levels` (by position). |
| Attribute expressions: `nodecov(~ age^2)`, `nodefactor(~ race > 2)`, `nodematch(function(nw) ...)`, `nodefactor(c("race", "sex"))` | ergm's nodal attribute specs. The binding evaluates the expression into a column of its own. A compiled model keeps the expression and recomputes the column at each sync. This covers every term at once. |
| Grouped levels: `nodefactor(levels = list(...))`, `nodemix(levels2 = <matrix>)` | A group's statistic is the sum of its cells' statistics. So the model is the ungrouped term, with each cell given its group's coefficient. `spec_coefs` must then map one coefficient to several statistics. |
| `Sum(formulas, label)` | The same mechanism. If the sum's statistics are A g, its coefficients θ act as Aᵀθ on g. |
| `Label`, `I()`, `For()` | Parser only: rename, substitute, expand. |
| `Offset(formula, coef, which)` | The inner terms, with the given coefficients merged into the coefficient vector. |
| `~ Form(~ f) + Persist(~ g)`, `Diss(~ g)` | A tergm formula, split into the formation and persistence specs. `Diss` is `Persist` with its coefficients negated. A term outside the operators is evaluated on y itself ([section 4](#4-more-state-per-node)). |

Two more become binding work later:
- `hamming`, once `edgecov` exists ([section 2](#2-dyad-independent-terms));
- the curved terms, once `degree` exists ([section 3](#3-degree-terms)).

### 2. Dyad-independent terms

One term each. The statistic in the second column is summed over the edges.

| Term | Statistic | Part | New in the crate | Note |
|---|---|---|---|---|
| `attrcov(attr, mat)` | mat[a_i, a_j] | table | the matrix in the spec | ergm's lighter form of a large `nodemix` |
| `smalldiff(attr, cutoff)` | 1 if \|x_i − x_j\| ≤ cutoff | remainder | | |
| `absdiffcat(attr, levels)` | one statistic per nonzero value of \|x_i − x_j\| | remainder | the spec lists the differences | ergm takes the differences from the data, which change as attributes change |
| `absdiffby(attr, by, offset)` (EpiModel) | \|x_i − x_j ∓ offset\|; the sign comes from `by` of the end with the lower index | remainder | a term reading a numeric and a binary attribute | age gaps by sex |
| `absdiffnodemix(attr, by)` (EpiModel) | \|x_i − x_j\|, one statistic per mixing cell of `by` | remainder | a term reading a numeric and a categorical attribute | |
| `meandeg`, `density` | 2/n and 1/C(n, 2) per edge | constant | n in `NetworkView`, and the constant part recomputed when n changes | Low value: `edges` does the same. See (a). |
| `sociality(nodes)` | one statistic per node: its degree | nodal | coefficients per node | Fixed populations only: the number of statistics is the population size. |
| `mm(A ~ B)` | mixing cells: A at one end, B at the other | table (joint types) | a term reading two attributes | See (b). |
| `fuzzynodematch(attr, split, binary)` (EpiModel) | the number of venues the two ends share | remainder | a set-valued attribute, a new kind of column | venue-based mixing |
| `edgecov(x)`, `dyadcov(x)` | x_ij | remainder | a dyadic covariate, a new kind of column ([above](#a-new-kind-of-attribute)) | `dyadcov` is `edgecov` on undirected networks. The column must be sparse, with a default value, and kept through departures and arrivals. |
| `hamming(x, cov)` | cov_ij (1 − 2 x_ij) | | none: two `edgecov` terms with linked coefficients, in the binding | |
| `F(~ f, ~ filter)`, `NodematchFilter(~ f, attr)`, `S(~ f, attrs)`, with a dyad-independent `f` | f, on the dyads the filter keeps | f's part if f and the filter are categorical, else the remainder | a term holding other terms, boxed in `AnyTerm` | |
| `diff(attr, pow, dir, sign.action)` | x_i − x_j, by the ends' order | remainder | | See (c). |

Notes:
- **(a)** The constant part is computed on a two-node population ([`compute_constant`](../../src/compile/parts.rs)).
- **(b)** `mm(~ A)` is `nodemix` and `mm(A ~ .)` is `nodefactor`: these two are binding only. With A ≠ B, ergm does
  not symmetrize on undirected networks, so a cell depends on which end has the lower index.
- **(c)** On undirected networks, `diff` depends on which end has the lower index, and ergm warns about it.
  `sign.action = "abs"` is `absdiff`.

### 3. Degree terms

One term each. [`NetworkView::degrees`](../../src/compile/term/mod.rs) already holds what they need. Within a
step, it holds the degrees of y ∪ y₀ for the formation model and of y ∩ y₀ for the persistence model. A change
reads the two ends' degrees, so it costs O(1) per proposal.

The table gives the change at one end, of degree d without the dyad, when the dyad is added. Removing the dyad
negates it.

| Term | Change at an end of degree d | Note |
|---|---|---|
| `degree(d)`, `degrange(from, to)` with a finite `to` | −1 if d is in the range, +1 if d + 1 is | `degree(d)` is `degrange(d, d + 1)`, so `DegRange` gains `to` and the spec takes a vector. EpiModel's most-used missing term (`degree(0:5)`, `degree(1)`). |
| `by = attr` on `degree`, `degrange`, `concurrent`, `concurrentties`; `gwdegree(attr)` | the same, added to the statistic of the end's level | The term reads the end's code. |
| `kstar(k)`, `twopath` | C(d, k − 1) | `twopath` is `kstar(2)`. |
| `degree1.5` | (d + 1)^1.5 − d^1.5 | |
| `concurrentties` | 1 if d ≥ 1 | |
| `gwdegree(decay, fixed = TRUE)` | (1 − e^−decay)^d | |
| `altkstar(lambda, fixed = TRUE)` | λ (1 − (1 − 1/λ)^d) | |
| `gwdegree`, `altkstar` with `fixed = FALSE`; `Curve()` | | Curved terms. ergm's statistics are degree counts, `degree(1:cutoff)`, with canonical parameters map(θ) (ergm's η(θ), not the crate's η). Binding only, once `degree` exists. |

### 4. More state per node

These terms need state that a step does not keep now.

**Degrees counted on some of the edges:**
- `degree(d, by, homophily = TRUE)`, `degrange(..., homophily = TRUE)`, `kstar(k, attr)`: on the edges whose two
  ends have the same value of the attribute;
- `F(~ f, ~ filter)` and `S(~ f, attrs)`, with a degree term f (concurrency within same-race partnerships, say):
  on the edges the filter keeps.

One mechanism serves them all. [`DynamicNetwork`](../../src/engine/mod.rs) keeps one pair of `Degrees` per
filter (y ∪ y₀ and y ∩ y₀). It updates them as it updates the full pair, but only on toggles that pass the
filter, and rebuilds them from the edges at sync.

**Models on other networks:**
- **Terms on y itself.** These are cross-sectional terms, outside `Form`/`Persist` in a tergm formula, or
  `Cross(~ f)`.
- **Terms on the discord set:** `Change(~ f)`.

Either takes a third model beside formation and persistence, evaluated at every proposal, with the degrees of y
or of the discord set. Such a model cannot be stepped separably.

**`Lag(~ f)`** adds the change statistics of f on y₀ as an edge covariate. They are fixed within a step. For a
degree term f, that means y₀'s degrees as they were at the start of the step. Low value.

### 5. Neighbourhoods

**Infrastructure first** ([Shared-partner terms](#shared-partner-terms-triangles-gwesp)):
1. Each node's partners in y and in the discord set. That is an adjacency per node, which `Network`'s edge array
   cannot give.
2. A view of the partners in y ∪ y₀ and in y ∩ y₀, derived from those two lists.
3. `NetworkView` gains that view.

The step's memory grows by about one partner entry per edge end. After that, each term is one term again:

| Reads | Terms | Cost per proposal |
|---|---|---|
| partners' degrees or attributes | `isolatededges`, `nodefactordistinct`, `nodecovrange` | O(d_i + d_j) |
| shared partners | `triangle(attr, diff)`, `esp(d)`, `dsp(d)`, `nsp(d)`, `gwesp`, `gwdsp`, `gwnsp`, `transitiveties`, `cyclicalties`, `localtriangle(x)`, `threetrail`, `opentriad`, `balance`, `triadcensus` | O(d_i + d_j) with sorted partner lists |
| paths | `cycle(k)` | grows quickly with k |

The curved `gwesp`, `gwdsp` and `gwnsp` (`fixed = FALSE`) are `esp(1:cutoff)` and its kin with canonical
parameters map(θ), as for `gwdegree`.

### 6. Beyond the network

**Totals of the statistics:** `Exp`, `Log`, `Prod`, `tripercent`, `degcor`, `degcrossprod`.
- They are not linear in a sum over edges: a change needs the current g(y).
- So the step would keep g(y) up to date. g(y) is also what [estimation](#an-estimation-engine) needs first.
- `degcor` and `degcrossprod` also need neighbourhoods.

**Edge ages (tergm):**
- The terms: `edges.ageinterval`, `edge.ages`, `mean.age`, `edgecov.ages`, `edgecov.mean.age`,
  `nodefactor.mean.age`, `nodemix.mean.age`, `degree.mean.age`, `degrange.mean.age`, `EdgeAges()`.
- Each edge's start time would be kept with y, through departures and arrivals. The mean ages also need totals.
- `edges.ageinterval` is the one with clear modelling use: dissolution that depends on a partnership's duration.

### Out of scope

- **Directed:**
  - `mutual`, `asymmetric`, `sender`, `receiver`;
  - `nodeicov`, `nodeocov`, `nodeifactor`, `nodeofactor`, and their `range`, `distinct` and `covar` variants;
  - `idegree`, `odegree`, `idegrange`, `odegrange`, `idegree1.5`, `odegree1.5`;
  - `gwidegree`, `gwodegree`, `istar`, `ostar`, `m2star`;
  - `ttriple`, `ctriple`, `transitive`, `intransitive`, `simmelian`, `simmelianties`, `nearsimmelian`;
  - `Symmetrize`.
- **Bipartite:** `b1*` and `b2*` (`b1factor`, `b1degree`, `b1concurrent` and so on), `gwb1degree`, `gwb2degree`,
  `gwb1dsp`, `gwb2dsp`, `coincidence`, `Project`.
- **Valued:** `B`, `atleast`, `atmost`, `cdf`, `equalto`, `greaterthan`, `smallerthan`, `ininterval`, `sum`,
  `nodecovar`, `transitiveweights`, `cyclicalweights`.

### Suggested order

1. **`degree(d)` and `degrange(from, to)` with a finite `to`, and `by` on the degree terms.** EpiModel models use
   them most. Across EpiModel's package, gallery and templates, `degree(d)` appears in 53 files, `concurrent` in
   26, `isolates` in 23 and `gwesp` in none. They also make the curved terms binding work.
2. **The binding-only items:** attribute expressions, grouped levels and `Sum` (a coefficient map), `Offset`, and
   `Form`/`Persist` formulas.
3. **The other degree terms:** `kstar`, `gwdegree`, `concurrentties`, `degree1.5`, `altkstar`.
4. **The dyad-independent terms:** EpiModel's `absdiffby` and `absdiffnodemix`, then `attrcov`, `smalldiff`,
   `absdiffcat`.
5. **Filtered degrees:** `homophily = TRUE`, and `F`/`S` over degree terms.
6. **`edgecov`** (dyadic covariates), then `hamming`.
7. **Neighbourhoods,** if a user needs `gwesp` or triangles. Such terms rule out the exact draws and slow every
   proposal.
