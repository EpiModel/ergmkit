# Extending

What each extension touches, from the smallest to the largest.

## A statnet term

**A dyad-independent term** (another `nodemix` variant, `nodeifactor`, `edgecov` on a fixed matrix):
1. **The term** in `src/term/`: `impl Term`, with `is_dyad_independent() → true`, `attributes()` (the
   categorical columns it reads), `is_categorical()`, and `split()` with `node_eta`/`add_node_etas` or
   `eta_bound`. That is enough for the parts, both exact draws and the separable step.
2. **The enum:** one `AnyTerm` variant, so that it is dispatched statically (a macro writes the dispatch and
   the `From` impl).
3. **The spec,** in `src/spec.rs`: its JSON form (fields, checks), its statistics' count and ergm's names, and
   its construction.
4. **The binding:** the formula parser (ergmkit-R's `compile_term()` in `R/spec.R`) maps ergm's arguments to the
   spec's fields.
5. **Tests:** its change statistics against ergm's (`summary()` differences, in the R package), the names
   against ergm's, and its exact draw's probabilities.

**A degree term** (`degree(k)`, `gwdegree`): `Context::degrees` already holds what it needs. `split()` stays
`None`, so it goes to the remainder.

**A custom term outside the crate:** `impl Term` and `Model::with(AnyTerm::custom(term))`, with no change to
the crate, at the cost of one virtual call per toggle.

## A new kind of attribute

Categorical (`u32` codes) and numeric (`f64`) columns exist. A new kind, a matrix for `edgecov` say, needs a
column type in `Attributes` with a handle, and the terms that read it. The parts work unchanged if the terms
say their `split()`.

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
explicit RNG and specs. An `estimate` module would sit beside `stergm`, on the same `Model` and `Coefs`.

## Bindings

Any language with a foreign-function interface can bind the crate: PyO3 for Python, or a small `ergmkit-capi`
crate exporting a C ABI for Julia and others. A binding builds `ModelSpec`s (JSON) from its own syntax, codes
its attribute values with the spec's levels, and calls the stateless functions or a compiled model
([Specs and bindings](7-Specs-and-bindings.md)).
