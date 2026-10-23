# Design of ergmkit

The goals:
- reproducible chains: the same seed gives the same chain on every platform and across versions, so changes
  are checked by equality (`tests/golden.rs`) on top of the statistical tests;
- code that reads like the method;
- room to grow: new terms, attribute kinds, proposals, stopping rules and bindings, without touching the
  engine's core.

## The main types

```
Attributes ── Categorical ──┐
                            ▼
Term (trait) ──► Model ──► Coefs                Proposal (trait)   StopRule (trait)   Observer (trait)
                   │                              DiscordTnt         TergmStop          () / Trace
                   ▼                                   │              FixedSteps             │
              StergmModel ── StergmCoefs ──────────────┴───────────────┴─────────────────────┘
                                         ▼
                                  DynNet::step(...)  ──► Network, DegreeNetwork, Rng
```

- **`Network`** is an edge array, so a uniform edge is one random index; an open-addressing index from dyad to
  position; and the degrees if asked for. Removal swaps the last edge into the hole, so the array order, and
  every random edge pick, follows from the network's history.
- **`Rng`** is a value, not a global. Two chains on two threads have two generators, and nothing hidden
  changes between calls.
- **`DynNet`** holds y, the discord set y xor y0, and the degrees of y | y0 and y & y0 (`DegreeNetwork`): the
  supported terms need those networks' degrees, not their edges.

## Traits, and where each one is the extension point

| trait | what implements it | dispatch | to add |
|---|---|---|---|
| `Term` | `Edges`, `NodeMatch`, `NodeFactor`, `NodeMix`, `DegRange`, `Isolates`, `NodeCov`, `AbsDiff` | static for these (enum `AnyTerm`), dynamic for any other | a term: one `impl Term`, then `Model::with(AnyTerm::custom(term))` |
| `Proposal` | `DiscordTnt`, `WeightedTnt` (experiment) | static (generic `step`) | e.g. a proposal that respects degree bounds |
| `StopRule` | `TergmStop`, `FixedSteps`, `PerNode`; `AnyStop` from a `StopControl` | static | a better rule for duration-1 networks |
| `Observer` | `()` (nothing, compiled away), `Trace` | static | other diagnostics |

**Built-in terms as an enum, others behind the trait.** A model is built at run time from a formula, so
its terms are a list, and the hot loop calls each term's `add_change` once per proposal.
- With `Box<dyn Term>` alone, that is one virtual call per term: the one-off model (8 terms) ran 10–20%
  slower than a hand-inlined model function, and its exact draw 1.4 times slower.
- A model now keeps `AnyTerm`, an enum of the built-in terms plus `AnyTerm::Dyn(Box<dyn Term>)`. The
  built-ins are dispatched by a `match` and inlined. A term defined anywhere else still works through the
  trait, at the old cost.
- Adding a built-in term means one enum variant (a macro writes the `From` impl and the dispatch). Adding a
  term outside the crate needs no change to it.

**Why the step is generic.** `DynNet::step(model, coefs, attrs, proposal, stop, rng)` takes the proposal and
the stopping rule as type parameters. The hot loop is monomorphised, with no virtual call for them, and
`step_observed` with `()` as the observer compiles to the same code as `step`.

**Checked once, then trusted.** In types:
- the constructors check their inputs and return `Result<_, Error>`: `Attributes::insert` (codes in range),
  `Coefs::new` (lengths; NaN and +Inf rejected), `TergmStop::new`, `DiscordTnt::new`;
- the step and the draw take only checked types, so they cannot fail and carry no checks.

## Precomputed parts (`parts`, `compiled`)

A toggle's linear predictor splits, for the dyad-independent terms, into parts that do not depend on the
network: `eta(i, j) = c + a_i + a_j + T[t_i, t_j] + r(i, j; y)`, with `c` the constant terms (`edges`), `a`
a value per node (`nodefactor`, `nodecov`), `T` a value per pair of node types (`nodematch`, `nodemix`; a
node's type is its codes of the attributes they read) and `r` the rest, evaluated per toggle (degree terms,
`absdiff`, custom terms).
- A **`Plan`** says which part each term goes to. It depends on the model and on which coefficients are -Inf,
  not on the population, so `ModelSpec::plan` makes it from a spec alone, and it serializes. Tables stop at
  `MAX_TYPES` types; beyond, their terms go to `r`.
- **`Parts`** are a plan's values for a population and coefficients: `O(n)` and `types^2` to build. Other
  code can supply them (`Parts::from_values`, checked against the plan's shape).
- **The stateless step builds them at every call** (`DynNet::step`); `step_parts` takes them prebuilt. A
  **`CompiledStergm`** keeps them and updates them in place: coefficients (only the parts that use them),
  changed nodes, departures and arrivals.
- Either way the chains are those of the per-term predictor (`Plan::residual`), up to the order of
  floating-point additions: the golden digests did not change when the step moved to parts, and
  `tests/compiled.rs` and `tests/parts.rs` compare the two.
- At 100k nodes (an EpiModel HIV model), the step is 17–40% faster on parts. Built per call they cost about
  what building the attribute table does, so most of the gain needs no kept state.

## Two ways to step: tergm's chain, or separable draws

`DynNet::step` is tergm's: one chain over formation and persistence (discordTNT), for as many proposals as the
stopping rule says. It is the parity mode: the same chains as tergm's algorithm.
- **How many proposals.** tergm's rule (`TergmStop`) takes fewer proposals per node as the population grows
  (an EpiModel HIV model's main network: 0.28 per node at 100k, 0.08 at 1M), and the networks then thin at
  size. `PerNode` makes the work grow with the population; `StopControl` chooses between the two.
- **`DynNet::step_separable`** uses that, given y0, formation acts on the non-edges of y0 and persistence on
  its edges, so the two parts are independent:
  - persistence, if dyad-independent, is drawn exactly: each edge of y0 persists with probability
    `logistic(eta)`;
  - formation is drawn exactly by Poisson thinning if every term can be (the draw kept off y0's edges), and
    otherwise by MCMC over the non-edges of y0 alone (TNT on that subspace, `FormationTnt`), for as long as
    the stopping rule says.

  Its target is the step's distribution (`tests/distribution.rs` checks it exactly on a 4-node network), the
  one tergm's chain reaches when it runs long enough; its draws are not tergm's. `CompiledStergm::set_separable`
  makes a compiled model step this way.

## Models as data (`spec`)

A binding should not re-implement what a model is. `ModelSpec` is the one description every binding builds:
- **terms with every level kept** (ergm's `levels = TRUE`), so a spec does not depend on which levels a fit
  dropped;
- **attributes with their levels in code order**, explicit, so every language codes nodes the same way (R's
  string sort depends on the locale, Python's does not);
- **blocks** (`blocks()` constraints) as structural zeros, built into the model as a `nodemix` with fixed
  coefficients, outside the spec's statistics.

The crate gives what bindings would otherwise each write: validation, ergm's names of the statistics
(`names()`), the mapping of a fit's named coefficients (`coef_index()`, `coefs_by_name()`), attribute tables and
the model (`attributes()`, `build()`, `model_coefs()`). With the `serde` feature a spec is JSON, each term
taking only its own fields (a misspelt or unsupported argument is an error, not dropped). The crate is the
format's reference: `examples/spec-example.json` is its example, documented in the README, and
`tests/spec.rs` checks it. The front ends stay
in their languages: the R package parses ergm formulas into specs; it has no ergm logic beyond that.

## Reproducible chains

The same chain from the same seed means:
1. The same random numbers in the same order. The proposal, the acceptance test (`cutoff >= 0 || ln(u) <
   cutoff`, so u is drawn only when needed), the stopping rule's `round(unif())` and the exact draw consume
   them in a fixed order.
2. The same floating-point operations in the same order. The linear predictor sums in statistic order, from
   0.0, with an explicit loop: `Iterator::sum` starts from -0.0. The proposal ratio, the decayed sums of the
   stopping rule and the hazards of the exact draw are written in a fixed order. `ln`, `exp`, `ln_1p` and
   `sqrt` are the platform's libm calls. `erfc` is not in Rust's std, so `math.rs` binds libm's: another
   implementation could differ in the last bit, and change a decision when z is within 1e-6 of the threshold.
3. The same data-structure order: edge arrays with swap-remove, nodes grouped by type in order of first
   appearance, members in node order.

`tests/golden.rs` records digests of chains from fixed seeds (MH proposal counts and edges in storage order):
24 steps of three STERGMs (an EpiModel HIV model's main, casual and one-off networks), with the edges
coefficient moving and nodes deleted and added between steps, and exact draws through every path of the hazard
cache. The recorded chains were checked against an independent reference implementation, draw for draw. A
change meant to change the chains needs new digests, checked the same way or statistically.

## Extending

**A new dyad-independent term:** `impl Term`, with `is_dyad_independent() -> true` and `attributes()` listing
the columns it reads, so that the exact draw by types groups nodes by them. For the draw by thinning, also
`split()` (constant, nodal or dyadic) and `node_eta()` or `eta_bound()`: see `NodeFactor`, `NodeMatch` and
`AbsDiff`.

**Numeric attributes.** `Attributes::insert_numeric` adds a column of `f64`, read through a `Numeric`
handle (`NodeCov`, `AbsDiff`). The draw by types refuses them (`Error::NumericAttributes`): a continuous
attribute makes every node its own type. `draw_dyadindep_thinned` draws them exactly, by Poisson thinning
(the method of EpiModelHIV-p PR #417): candidates from an upper bound on eta, each kept with probability
mu / mu_bound. It costs about 3 candidates per edge.

**Degree terms** (`degree(k)`, `gwdegree`): `Context::degrees` is enough.

**Shared partners and triangles** (`gwesp`).
- These need the neighbourhoods of the evaluation network: y | y0 or y & y0 in a step. `DegreeNetwork`
  keeps no edges.
- Two options:
  - keep those two networks in full again (memory, and some speed);
  - derive their neighbourhoods from y and the discord set: N_{y|y0}(i) = N_y(i) ∪ (discord partners of i
    not in y), and likewise for y & y0.
- Either way, `Context` gains a neighbourhood view, e.g. a `&dyn Neighbors` or an enum over the three
  networks, and `Network` an adjacency structure, since its edge array alone cannot list a node's partners.

**Another stopping rule.** `impl StopRule`. tergm's rule ends the chains of duration-1 networks early: it
cannot see the slow replacement of the previous step's edges. A rule sized by the network (proposals ∝ edges
/ acceptance) is one `impl` and needs no change to the step.

**Bindings.**
- R: the R package `ergmkit` (repository ergmkit-R, extendr, this crate as a subtree), the statnet side only: formulas and fits to specs, simulation
  on edgelists. Stateless: specs go to Rust as JSON at every call, so nothing can go stale. Simulators built
  on it (EpiModel's network step) live outside it.
- Python: PyO3 + maturin, taking specs as JSON (or dicts through serde).
- Julia, or any language with a foreign-function interface: a small `ergmkit-capi` crate exporting a stable
  ABI (`extern` functions and a generated header).

## Not implemented (yet)

- **An MCMC sampler for static ERGMs with dyad-dependent terms** (ergm's `simulate()` beyond the exact draws
  of dyad-independent models).

## Where the time goes, and what to try

Per proposal: a random dyad or edge, two index lookups, the precomputed parts (two node values, two types,
a table cell), the remaining terms' `add_change` and dot product, and a `ln`. What could make it faster:
- **Bounds checks.** Every `out[k]` and attribute read is checked. Unchecked access in the terms' hot paths
  (safe by construction from the checked handles) would remove them; measure first.
- **Attribute access.** `Attributes::code` goes through two vectors. See the next section.
- **Dispatch.** See "Built-in terms as an enum" above.
- **Hashing.** The index is open addressing with linear probing and the murmur3 finalizer. A Swiss table
  (`hashbrown`) with a fast hasher may beat it at 100k nodes; measure on networks that large first.

## To study: attribute storage

Categorical codes are `u32` and numeric values `f64`. Narrower or differently laid out storage was measured once
(2026-10-22), on an EpiModel HIV model's three networks at 100k nodes, 30 paired rounds on one exclusive node.
Each variant gave the same chains as the current storage. Time relative to the current storage:

| variant | steps | exact draw by types | building the table |
|---|---|---|---|
| codes as `u16` | −1.7 to −2.0% (−3.6% with numeric terms) | −2.7% | −9% |
| codes as `u8` (at most 256 levels) | −3.8 to −4.6% (−7.1%) | −10% | −10% |
| per attribute, the narrowest of u8/u16/u32, chosen at each read | −1.5 to −2.7% | +8% | −7% |
| node-major rows (a node's codes together), `u32` | −1.4 to −4.6% | +32% | +311% |
| node-major rows of `u8` | −5.4 to −11.3% | +15% | +236% |
| numeric values as `f32` | none measurable | — | −10% |

At that size the network steps are a small part of an epidemic simulation (3 of 30 minutes), so none was
adopted. Worth studying when network steps come to dominate:
- **The width chosen once per model, not per read:** make `Attributes`, `Context`, `Term`, `Model` and the step
  generic over the code type, and pick u8, u16 or u32 from the model's largest number of levels, with one
  dispatch per step. That should give `u8`'s gain without its cap, at the cost of a type parameter through the
  API (`Term<C>` for custom terms).
- **Node-major rows built in one pass** (not column by column, with relayouts) and reused across steps while
  the attributes do not change. These were the largest step gains, for models that read many attributes per
  node.
- **Where the steps spend their time otherwise:** the edge index, the degrees and the random numbers. Profile
  before choosing.
