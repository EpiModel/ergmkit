# Design of ergmkit

ergmkit started as the Rust port of libergm, the C engine of epimodel-libergm. The goals were:
- the C engine's results, draw for draw, so the port is checked by equality instead of by statistics;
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

- **`Network`** is the C network: an edge array, so a uniform edge is one random index; an open-addressing
  index from dyad to position; and the degrees if asked for. Removal swaps the last edge into the hole, as in
  C, so the array order, and every random edge pick, is the same.
- **`Rng`** is a value, not a global. Two chains on two threads have two generators, and nothing hidden
  changes between calls.
- **`DynNet`** holds y, the discord set y xor y0, and the degrees of y | y0 and y & y0 (`DegreeNetwork`), as
  in C after its optimization O1.

## Traits, and where each one is the extension point

| trait | what implements it | dispatch | to add |
|---|---|---|---|
| `Term` | `Edges`, `NodeMatch`, `NodeFactor`, `NodeMix`, `DegRange`, `Isolates`, `NodeCov`, `AbsDiff` | static for these (enum `AnyTerm`), dynamic for any other | a term: one `impl Term`, then `Model::with(AnyTerm::custom(term))` |
| `Proposal` | `DiscordTnt`, `WeightedTnt` (experiment) | static (generic `step`) | e.g. a proposal that respects degree bounds |
| `StopRule` | `TergmStop`, `FixedSteps` | static | a better rule for duration-1 networks (TODO item 2) |
| `Observer` | `()` (nothing, compiled away), `Trace` | static | other diagnostics |

**Built-in terms as an enum, others behind the trait.** A model is built at run time from a formula, so
its terms are a list, and the hot loop calls each term's `add_change` once per proposal.
- With `Box<dyn Term>` alone, that is one virtual call per term: the one-off model (8 terms) ran 10–20%
  slower than C's hand-inlined function, and its exact draw 1.4 times slower.
- A model now keeps `AnyTerm`, an enum of the built-in terms plus `AnyTerm::Dyn(Box<dyn Term>)`. The
  built-ins are dispatched by a `match` and inlined. A term defined anywhere else still works through the
  trait, at the old cost.
- Adding a built-in term means one enum variant (a macro writes the `From` impl and the dispatch). Adding a
  term outside the crate needs no change to it.

**Why the step is generic.** `DynNet::step(model, coefs, attrs, proposal, stop, rng)` takes the proposal and
the stopping rule as type parameters. The hot loop is monomorphised, with no virtual call for them, and
`step_observed` with `()` as the observer compiles to the same code as `step`.

**Checked once, then trusted.** The project's "lean wrappers" rule, in types:
- the constructors check their inputs and return `Result<_, Error>`: `Attributes::insert` (codes in range),
  `Coefs::new` (lengths; NaN and +Inf rejected), `TergmStop::new`, `DiscordTnt::new`;
- the step and the draw take only checked types, so they cannot fail and carry no checks.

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
taking only its own fields (a misspelt or unsupported argument is an error, not dropped). The front ends stay
in their languages: the R package parses ergm formulas into specs; it has no ergm logic beyond that.

## Draw-for-draw parity

Same draws means:
1. The same random numbers in the same order. The RNG is the same algorithm. The proposal, the acceptance
   test (`cutoff >= 0 || ln(u) < cutoff`, so u is drawn only when needed), the stopping rule's
   `round(unif())` and the exact draw consume them in C's order.
2. The same floating-point operations in the same order. The linear predictor sums in statistic order, from
   0.0, with an explicit loop: `Iterator::sum` starts from -0.0. The proposal ratio, the decayed sums of the
   stopping rule and the hazards of the exact draw are written as in C. `ln`, `exp`, `ln_1p` and `sqrt`
   are the platform's libm calls, as in C. `erfc` is not in Rust's std, so `math.rs` binds libm's: a pure
   Rust `erfc` could differ in the last bit, and change a decision when z is within 1e-6 of the threshold.
3. The same data-structure order: edge arrays with swap-remove, nodes grouped by type in order of first
   appearance, members in node order.

epimodel-libergm's `rust/checks/tests/c_parity.rs` checks all three against the C code: 24 steps of each
EpiModelHIV-p network from the same seed in both engines, with the edges coefficient moving and nodes deleted
and added between steps, and exact draws through every path of the hazard cache. Its `bench_emhiv` checks it
again at 10k and 100k nodes. Here, `tests/golden.rs` runs the same scenarios and compares digests of the
chains (MH proposal counts and edges in storage order) with those both engines gave.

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
  keeps no edges, as in C since O1.
- Two options:
  - keep those two networks in full again (memory, and some speed);
  - derive their neighbourhoods from y and the discord set: N_{y|y0}(i) = N_y(i) ∪ (discord partners of i
    not in y), and likewise for y & y0.
- Either way, `Context` gains a neighbourhood view, e.g. a `&dyn Neighbors` or an enum over the three
  networks, and `Network` an adjacency structure, since its edge array alone cannot list a node's partners.
- See epimodel-libergm's `docs/extending.md` for the C side of the same question.

**Another stopping rule.** `impl StopRule`. epimodel-libergm's TODO item 2 found that tergm's rule ends
duration-1 chains early. A rule sized by the network (proposals ∝ edges / acceptance) is one `impl` and needs
no change to the step.

**Bindings.**
- R: the R package `ergmkit` (repository ergmkit-R, extendr, this crate as a subtree), the statnet side only: formulas and fits to specs, simulation
  on edgelists. Stateless: specs go to Rust as JSON at every call, so nothing can go stale. Simulators built
  on it (EpiModel's network step) live outside it.
- R, for epimodel-libergm's experiments: its `rust/r` is the R package `libergmrs`, the C engine's R API on
  this crate.
  - It exposes `libergmr`'s functions with the same arguments: `dn_new`, `stergm_step`,
    `dn_draw_dyadindep`, `set_seed`, ...
  - Its models are named as in `libergmr` and built from terms, in a table (`SPECS`) of attribute names,
    levels and a builder, or defined from R (`define_model`).
  - The RNG is one stream per R session, seeded like the C engine's, so a caller can swap engines and get
    the same chains.
- Python: PyO3 + maturin, taking specs as JSON (or dicts through serde).
- Julia, or anything that speaks C: a small `ergmkit-capi` crate with `extern "C"` functions and a cbindgen
  header.

## Not ported (yet)

- **libergm's older ERGM path** (`sample_model`, the Hamming / OU stopping rule): not used by the STERGM
  engine.

## Where the time goes, and what to try

Per proposal: a random dyad or edge, two index lookups, one `Model::add_change` (a virtual call per term),
the dot product, and a `ln`. Against C:
- **Bounds checks.** Every `out[k]` and attribute read is checked. Unchecked access in the terms' hot paths
  (safe by construction from the checked handles) would remove them; measure first.
- **Attribute access.** `Attributes::code` goes through two vectors. A dense per-node row of the codes a
  model reads, built once per step, is one cache line per node.
- **Dispatch.** See "Why `dyn Term`" above.
- **Hashing.** The index uses the C hash and probing. A Swiss table (`hashbrown`) with a fast hasher may beat
  it at 100k nodes. Benchmark with epimodel-libergm's `bench_emhiv`.
