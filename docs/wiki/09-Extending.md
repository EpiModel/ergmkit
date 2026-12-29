# Extending

What each extension touches, from the smallest to the largest.

## A statnet term

A term is a term of the language: it lives in the crate, with its spec. The
[Code walkthrough](11-Code-walkthrough.md) follows a model from its spec to a step, through the code these
steps touch. [Statnet terms not yet supported](#statnet-terms-not-yet-supported) says which terms could come
next, and what each takes.

**A dyad-independent term** (another `nodemix` variant, `attrcov`, `smalldiff`):
1. **The term,** in `src/compile/term/` (`dyadic.rs`, `degree.rs` or `numeric.rs`): a struct with
   `impl Term`: `len()` and `add_change(view, dyad, is_edge, out)`, which adds its change statistics to its
   slice; `is_dyad_independent() → true`, `attribute_ids()` (the ids of the categorical columns it reads),
   `is_categorical()`, `can_decrease()` (whether an added edge can lower a statistic), and `split()` with
   `add_node_etas` (nodal) or `eta_bound` (dyadic). That is enough for
   the parts, both exact draws and the separable step. `attribute_ids()` must list every categorical column
   the term reads: the parts and the draw by types follow it, so a missing one gives a wrong table and wrong
   node types.
2. **The bound on its changes.** No sum is checked for overflow, so on every accepted population each change
   statistic of a dyad must be at most 2¹²⁸ in magnitude
   ([Limits](03-Terms-and-models.md#limits-on-coefficients-and-values)). Counts of nodes and edges, and sums or
   products of two numeric values, stay below it. A change that can pass it (a power, as `absdiff`'s) needs a
   refusal where the population comes in, `spec::attribute_table`.
3. **The enum,** in `src/compile/term/mod.rs`: its name in the `built_in!` list, so that it is dispatched
   statically (the macro writes the `AnyTerm` variant, the dispatch and the `From` impl).
4. **The spec,** in `src/spec.rs`: a `TermSpec` variant, documented with the ergm term it is, with a
   constructor if it has arguments (`TermSpec::nodematch`); its JSON form (`RawTerm`'s fields,
   `TryFrom<RawTerm>` and `From<TermSpec>`); its checks (`ModelSpec::validate`: the attribute's kind, the
   arguments' ranges); its number of statistics (`n_stats_of`) and their order, ergm's, stated in the
   variant's documentation: it is the order of their coefficients; and its construction (`ModelSpec::build`).
   `TermSpec` is non-exhaustive, so a new variant breaks no caller. A binding that names statistics names
   the new ones too.
5. **Tests,** in the crate: a spec with the term against the same model built by hand (`src/tests/spec.rs`),
   its number and order of statistics (`tests/spec.rs`), its change statistics on small
   networks (`ModelSpec::change_stats`, with expected values computed by hand or taken from ergm's
   `summary()` differences, the compatibility target), and its exact draw's probabilities
   (`src/tests/thinning.rs`). `src/tests/parts.rs` (the parts against `EtaDecomposition::residual`, every
   term evaluated at every toggle) is the test that catches a wrong `split`, `add_node_etas` or `attributes`:
   add the term to its models.

**A degree term** (`degree(k)`, `gwdegree`): `NetworkView::degrees` already holds what it needs. `split()`
stays `None`, so it goes to the remainder. `can_decrease()` is true if an added edge can take a node out of what
the term counts, as for `degree(k)`. Its changes must be at most 2¹²⁸ too, as above.

## A new kind of attribute

Categorical (`u32` codes) and numeric (`f64`) columns exist. A new kind, a matrix for `edgecov` say, needs a
column type in `Attributes` with a handle, a kind in the spec (`AttributeSpec`, an `AttributeColumn` variant,
and its place in `spec::GivenColumns`, the intake of columns of `spec::attribute_table`), and the terms that
read it. The parts work unchanged if the terms say their `split()`.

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

ergmkit simulates; it fits nothing. What estimation would build on is there: change statistics for every term,
the parts, the exact draws, the MCMC machinery, an explicit generator and specs. What it would need, and in
which order, is in [#70](https://github.com/EpiModel/ergmkit/issues/70).

## A cross-sectional draw

A network drawn from an ERGM, independent of any earlier network (a simulation's start, say), needs no new
code. Compile the model without a persistence model and step it once: without persistence, the formation model
is scored on the network itself, so the step is an ERGM chain.
- **A dyad-independent model** is drawn exactly (`Sampler::Exact`, [Exact draws](06-Exact-draws.md)).
- **A dyad-dependent model** runs tergm's chain from the empty network, so no old edge survives, with
  `discordance_fraction` 0 and `StopControl::PerNode(c)`. The number per node a start from empty needs does not
  depend on the size: at 10 per node, the [case study](15-Case-study.md)'s main network falls short of its mean
  degree by the same share at 10k and at 100k (−1.6% and −1.3%).

**Checked against ergm** on the [case study](15-Case-study.md)'s networks at 10k: 50 draws per setting against
ergm's long chain from each model (1,000 networks, 10 proposals per node apart), Hotelling's T² on the
formation statistics.

| network | proposals per node | p |
|---|---:|---:|
| main (`concurrent`, `degrange`) | 20 | 0.04 |
| main | 50 | 0.56 |
| casual | 20 | 0.11 |
| one-off (dyad-independent, exact) | — | 0.68 |

**The cost:** about 3.3 ms per proposal per node at 10k, so 150–165 ms per network at 50 per node; an exact
draw takes 1 ms at 10k and 12 ms at 100k.

A `reset` inside a compiled model would:
- take the cross-sectional coefficients when the model is compiled, and replace the network: exact or a chain
  from empty, by the model's terms;
- make every tie's age 0, which only matters for models whose dynamics depend on tie age (none in ergmkit);
- leave the order of resets to the caller, when networks feed each other's attributes;
- apply a population-size rule for the coefficients to both coefficient sets.

## Statnet terms not yet supported

This section lists the statnet terms that ergmkit could add, cheapest first. It draws on the term documentation
of ergm 4.13 and tergm 4.2 (155 terms and operators) and on EpiModel's three terms of its own. The supported
terms are in [Terms and models](03-Terms-and-models.md#for-users-the-terms-of-a-spec). ergm's level selections
(`levels = -1`, `levels2 = -1`) already work: the spec keeps every level, and the statistics a fit dropped get
coefficient 0.

**Scope.** ergmkit's networks are binary, undirected and one-mode. That leaves about 75 of the 155; the
others are directed (`mutual`, `idegree`, ...), bipartite (`b1factor`, ...) or valued (`atleast`, ...). The
order proposed for adding them is in [#71](https://github.com/EpiModel/ergmkit/issues/71).

### What a term costs

What a term's change statistic reads decides two things: the work it takes, and which samplers can run it. The
parts are explained in [Terminology](01-Concepts.md#terminology-a-terms-shape-and-its-part).

| The change statistic of dyad ij reads | Part | Samplers | Work |
|---|---|---|---|
| categorical attributes of i and j | constant, nodal or table | all: chain, separable, draw by thinning, draw by types | one term |
| numeric attributes of i and j | nodal or remainder | all but the draw by types | one term |
| the degrees of i and j | remainder | the chain; also the separable step, when in the formation model | one term |
| more of the network: partners, shared partners, edge ages, totals | remainder | the chain, as for degrees | new state in the step |

"One term" means the four steps of [A statnet term](#a-statnet-term).

### 1. No crate change

Some statnet syntax is a rewriting of terms the crate has, done by whatever builds the spec and the
coefficient vector: aliases (`nodemain` for `nodecov`), attribute expressions computed into a column of their
own, grouped levels and `Sum` (the ungrouped term, each statistic given its group's coefficient), `Offset`,
labels, and tergm's `Form`/`Persist`/`Diss` operators (the formation and persistence specs). The crate needs
nothing new for them. Two more join them later:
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
| `edgecov(x)`, `dyadcov(x)` | x_ij | remainder | a dyadic covariate, a new kind of column ([above](#a-new-kind-of-attribute)) | `dyadcov` is `edgecov` on undirected networks. The column must be sparse, with a default value, and come with each population. |
| `hamming(x, cov)` | cov_ij (1 − 2 x_ij) | | none: two `edgecov` terms with linked coefficients | |
| `F(~ f, ~ filter)`, `NodematchFilter(~ f, attr)`, `S(~ f, attrs)`, with a dyad-independent `f` | f, on the dyads the filter keeps | f's part if f and the filter are categorical, else the remainder | a term holding other terms, boxed in `AnyTerm` | |
| `diff(attr, pow, dir, sign.action)` | x_i − x_j, by the ends' order | remainder | | See (c). |

Notes:
- **(a)** The constant part is computed on a two-node population ([`compute_constant`](../../src/compile/parts.rs)).
- **(b)** `mm(~ A)` is `nodemix` and `mm(A ~ .)` is `nodefactor`: these two need no crate change. With A ≠ B, ergm does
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
| `gwdegree`, `altkstar` with `fixed = FALSE`; `Curve()` | | Curved terms. ergm's statistics are degree counts, `degree(1:cutoff)`, with canonical parameters map(θ) (ergm's η(θ), not the crate's η). No crate change once `degree` exists. |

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
- Each edge's start time would be kept with y, and come with each population's edgelist. The mean ages also
  need totals.
- `edges.ageinterval` is the one with clear modelling use: dissolution that depends on a partnership's duration.
