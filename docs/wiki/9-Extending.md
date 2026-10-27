# Extending

What each extension touches, from the smallest to the largest.

## A statnet term

A term is a term of the language: it lives in the crate, with its spec. The [Code
walkthrough](11-Code-walkthrough.md#5-adding-a-term) follows the same steps through the code.

**A dyad-independent term** (another `nodemix` variant, `nodeifactor`, `edgecov` on a fixed matrix):
1. **The term** in `src/compile/term/`: a struct with `impl Term`: `len()`, `add_change()`, `is_dyad_independent()
   → true`, `attributes()` (the categorical columns it reads), `is_categorical()`, and `split()` with
   `node_log_odds`/`add_node_log_odds` or `log_odds_bound`. That is enough for the parts, both exact draws and the
   separable step.
2. **The enum:** one `AnyTerm` variant, and its name in the `built_in!` list, so that it is dispatched
   statically (the macro writes the dispatch and the `From` impl).
3. **The spec,** in `src/spec.rs`: a `TermSpec` variant; its JSON form (`RawTerm`'s fields, `TryFrom<RawTerm>`
   and `From<TermSpec>`); its checks (`validate`); its statistics' names, as ergm writes them (`names`); and its
   construction (`build`).
4. **The binding:** the formula parser (ergmkit-R's `compile_term()` in `R/spec.R`) maps ergm's arguments to the
   spec's fields.
5. **Tests:** its change statistics against ergm's (`summary()` differences, in the R package), the names
   against ergm's, and its exact draw's probabilities.

**A degree term** (`degree(k)`, `gwdegree`): `Context::degrees` already holds what it needs. `split()` stays
`None`, so it goes to the remainder.

## A new kind of attribute

Categorical (`u32` codes) and numeric (`f64`) columns exist. A new kind, a matrix for `edgecov` say, needs a
column type in `Attributes` with a handle, a kind in the spec (`AttrSpec`, an `AttrColumn` variant, and its
place in `spec::attribute_table` and in `CompiledStergm`'s arrivals), and the terms that read it. The parts
work unchanged if the terms say their `split()`.

## Shared-partner terms (triangles, `gwesp`)

These need the neighbourhoods of the network a statistic is evaluated on (y ∪ y₀ or y ∩ y₀ within a step), and
the step keeps only their degrees. Two ways:
- keep those two networks in full (memory, and some speed);
- derive their neighbourhoods from y and the discord set: N_{y∪y₀}(i) = N_y(i) ∪ (i's discord partners not in
  y), and likewise for y ∩ y₀.

Either way, `Context` gains a neighbourhood view, and `Network` an adjacency structure, since its edge array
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

## Bindings

Any language with a foreign-function interface can bind the crate: PyO3 for Python, or a small `ergmkit-capi`
crate exporting a C ABI for Julia and others. A binding builds `ModelSpec`s (JSON) from its own syntax, codes
its attribute values with the spec's levels, and calls a compiled model
([Specs and bindings](7-Specs-and-bindings.md)).
