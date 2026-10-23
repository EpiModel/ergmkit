# ergmkit

Simulation of ERGMs and separable temporal ERGMs (STERGMs) in Rust:
- **tergm's time step** (`simulate(..., dynamic = TRUE)` on `~ Form(formation) + Persist(persistence)`):
  discordTNT proposals and tergm's adaptive number of Metropolis-Hastings proposals, or a number of proposals
  per node, which keeps large networks at their model's distribution;
- **a separable step:** persistence drawn exactly, formation exactly or by MCMC over the previous network's
  non-edges, the same distribution with half the proposals;
- **exact draws from dyad-independent ERGMs**, the distribution ergm's `simulate()` targets for these models,
  without MCMC: by node types, with a hazard cache for repeated draws, or by Poisson thinning, which also
  handles continuous attributes (`nodecov`, `absdiff`);
- **stateless calls or compiled models:** a toggle's linear predictor is computed from precomputed parts,
  built at every call or kept and updated between steps.

The [wiki](docs/wiki/Home.md) explains what the crate does and how, concepts first.

ergmkit is meant as a drop-in replacement for these statnet simulations, in the cases it supports: the same
terms, the coefficients of an ergm or tergm fit mapped by name, the same distribution. Its STERGM step matches
tergm's statistically (formation statistics, degree distributions, partnership durations, formation and
dissolution counts, over many replicates), in a fraction of the time.

Supported terms: `edges`, `nodematch` (with `diff` and levels), `nodefactor`, `nodemix`, `concurrent` and
`degrange`, `isolates`, `nodecov`, `absdiff`, in undirected networks. Coefficients come from fits made with
ergm or tergm: there is no estimation. Structural zeros are -Inf coefficients.

**Models as data** (`spec`): a `ModelSpec` lists the terms, every level kept, and the attributes they read with
their levels in code order. It is the language-agnostic description bindings build, JSON with the `serde`
feature (see [The model spec](#the-model-spec-json) below), and it gives ergm's names of its statistics, so a
fit's coefficients map onto it by name.

**The R package** is [ergmkit-R](https://github.com/AdrienLeGuillou/ergmkit-R) (package `ergmkit`): ergm
formulas and fits become specs, and the simulations take and return edgelists. It stops at statnet:
applications built on it live elsewhere.

**Applications.** For example, epidemic models on networks: EpiModel resimulates its partnership networks
at every time step with tergm, and ergmkit can produce each network's next edgelist instead. In EpiModel HIV
models, the network steps then run 8 to 9 times faster than with tergm.

**Reproducible chains.** The same seed gives the same chain on every platform: the same random numbers, the
same floating-point operations and the same edge order. `tests/golden.rs` records digests of tergm's step and of
the draw by types, so a change to their chains fails the tests; the other draws have exact-distribution
tests.

No dependencies (`serde` is optional), no `unsafe` but one binding to libm's `erfc`.

```sh
cargo test -j1 --features serde                  # unit, distribution, digest and spec tests
cargo clippy -j1 --all-targets --features serde  # pedantic lints, clean
cargo doc --open                # API documentation
```

Use `-j1` on small machines.

## Example

`examples/stergm.rs`, one year of weekly steps:

```rust
use ergmkit::term::{DegRange, Edges, NodeFactor, NodeMatch};
use ergmkit::{Attributes, DiscordTnt, DynNet, Model, Rng, StergmModel, TergmControl, TergmStop};

let n = 1_000;
let mut attrs = Attributes::new(n);
let age = attrs.insert("age.grp", 5, (0..n as u32).map(|v| v % 5).collect()).unwrap();

// formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
// persistence: ~ edges
let model = StergmModel {
    formation: Model::new()
        .with(Edges)
        .with(NodeMatch::new(age))
        .with(NodeFactor::new(age))
        .with(DegRange::concurrent()),
    persistence: Some(Model::new().with(Edges)),
};
// nodefactor keeps every level (5 statistics): a level the fit drops gets 0
let coefs = model.coefs(&[-10.0, 1.0, 0.0, 0.1, -0.2, 0.0, 0.1, -1.0], Some(&[3.0])).unwrap();

let mut rng = Rng::seed_from(1);
let mut dn = DynNet::new(n as u32, []);
let proposal = DiscordTnt::new(0.5).unwrap();
let mut stop = TergmStop::new(TergmControl::default()).unwrap();
for _ in 0..52 {
    dn.step(&model, &coefs, &attrs, &proposal, &mut stop, &mut rng);
}
println!("{} edges", dn.network().n_edges());
```

The crate holds no particular project's models: an application builds its own the same way, from terms or
from a `ModelSpec`.

## The model spec (JSON)

The format bindings exchange models in; this crate is its reference (`src/spec.rs`). Bindings provide specs
from their own model syntax, as the R package does from ergm formulas, and the crate validates them, names
their statistics and builds the models.

`examples/spec-example.json` is the reference example: the spec of the ergm formula

```r
~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") + nodematch("race", levels = c("B", "H")) +
  nodemix("role.class") + nodecov("age") + absdiff("age", pow = 0.5) + concurrent + degrange(from = 3) +
  isolates
```

with the constraint `~blocks("role.class", levels2 = c(1, 3))`, for nodes whose `age.grp` takes the values 1 to
5, `race` B, H and W, and `role.class` I, R and V:

```json
{
  "ergmkit": 1,
  "attributes": [
    {"name": "age.grp", "levels": ["1", "2", "3", "4", "5"]},
    {"name": "race", "levels": ["B", "H", "W"]},
    {"name": "role.class", "levels": ["I", "R", "V"]},
    {"name": "age", "numeric": true}
  ],
  "terms": [
    {"term": "edges"},
    {"term": "nodematch", "attr": "age.grp", "diff": true},
    {"term": "nodefactor", "attr": "race"},
    {"term": "nodematch", "attr": "race", "levels": ["B", "H"]},
    {"term": "nodemix", "attr": "role.class"},
    {"term": "nodecov", "attr": "age"},
    {"term": "absdiff", "attr": "age", "pow": 0.5},
    {"term": "concurrent"},
    {"term": "degrange", "from": 3},
    {"term": "isolates"}
  ],
  "blocks": [
    {"attr": "role.class", "pairs": [["I", "I"], ["R", "R"]]}
  ]
}
```

| field | what |
|---|---|
| `ergmkit` | the format's version, 1 |
| `attributes` | the attributes the terms read, in the order their values are given: a categorical one with `levels`, the labels of its levels in code order (a node with code k has level `levels[k]`); a numeric one with `"numeric": true` |
| `terms` | the terms, in the order of the statistics; each takes only its own fields (anything else is an error) |
| `blocks` | optional: pairs of levels of an attribute whose dyads cannot be edges (structural zeros, not statistics) |

| term | fields | statistics | names |
|---|---|---|---|
| `edges`, `concurrent`, `isolates` | none | 1 | `edges`, `concurrent`, `isolates` |
| `nodematch` | `attr`; `diff: true`, or `levels` (labels) | 1 (matches on every level, or on the given `levels`); one per level with `diff` | `nodematch.race`; `nodematch.race.B`, ... |
| `nodefactor` | `attr` | one per level | `nodefactor.race.B`, ... |
| `nodemix` | `attr` | one per pair of levels a ≤ b, ordered by b then a | `mix.role.class.I.R`, ... |
| `nodecov` | `attr`, numeric | 1 | `nodecov.age` |
| `absdiff` | `attr`, numeric; `pow` (1 by default) | 1 | `absdiff.age`, `absdiff0.5.age` |
| `degrange` | `from` (at least 1; `to` is infinite) | 1 | `deg3+` |

Every level is kept, so the example has 21 statistics. A fit's coefficients map onto them by name
(`ModelSpec::coefs_by_name`, `offset()` stripped), and the levels it dropped get 0. `examples/spec.rs` reads the
file, maps coefficients by name and simulates a year of steps (`cargo run --example spec --features serde`);
`tests/spec.rs` checks the file's names.

## Layout

```
src/
  lib.rs          crate docs, re-exports
  error.rs        Error: everything the checked constructors reject
  rng.rs          Rng (xoshiro256**, splitmix64 seeding), a value passed explicitly
  dyad.rs         Dyad (unordered pair, smaller id first)
  network/        Network (+ index.rs, the edge index), the degree-only networks of a step
  attrs.rs        Attributes: Categorical and Numeric columns
  term/           the Term trait and AnyTerm; dyadic.rs (edges, nodematch, nodefactor, nodemix),
                  degree.rs (degrange, isolates), numeric.rs (nodecov, absdiff)
  model.rs        Model (a list of terms), Coefs (with structural zeros)
  parts.rs        Plan and Parts: the linear predictor's precomputed parts, and the scorer on them
  stergm/         DynNet, tergm's step and the separable step; Proposal + DiscordTnt, FormationTnt,
                  WeightedTnt (experiment); StopRule + TergmStop, PerNode, FixedSteps, StopControl; Score
  compiled.rs     CompiledStergm: a STERGM's parts kept and updated between steps
  spec.rs         ModelSpec: models as data, ergm's names, coefficients by name (JSON with `serde`)
  dyadindep.rs    draw_dyadindep(), by node types, and its DrawCache
  thinning.rs     draw_dyadindep_thinned(), by Poisson thinning, on the parts
  alias.rs        Walker's alias table
  math.rs         the libm erfc; the linear predictor's arithmetic (eta, logistic, hazard)
tests/
  distribution.rs exact distributions on a 4-node network: tergm's step, the separable step, WeightedTnt,
                  a structural zero; PerNode's proposal count
  thinning.rs     exact per-dyad probabilities of the thinned draw; same law as the draw by types; a
                  numeric structural zero
  golden.rs       reference chains, as digests
  spec.rs         specs: names, coefficients, the hand-written model's chain from a spec, JSON, the example file
  parts.rs        plans (from specs, JSON), parts given from outside, the step on parts = the per-term step
  compiled.rs     a compiled STERGM's chains = the per-term step's, through population and coefficient
                  changes, also separably
examples/
  stergm.rs          the example above
  spec-example.json  the reference example of the model spec (JSON)
  spec.rs            a model from that file: names, coefficients by name, a year of steps
```

`docs/wiki/` explains each part; `DESIGN.md` lists the main choices.

## Status

- **Undirected networks only.** No directed or bipartite networks, and no triangle terms (`gwesp`) yet.
- **Simulation only:** no estimation, and no MCMC sampler for static ERGMs with dyad-dependent terms
  ([Extending](docs/wiki/9-Extending.md) says what they would need).
- **The separable step and `PerNode`** are validated one step at a time on an EpiModel HIV model's networks
  (10k and 100k nodes); their draws are not tergm's, so parity with tergm is statistical.
- **`WeightedTnt` is an experiment:** a TNT proposal whose non-edges are drawn by propensity. It keeps the
  model's distribution (`tests/distribution.rs`) and mixes about 100 times faster on large duration-1
  networks (an EpiModel HIV model's one-off partnerships, at 100k nodes), but tergm has no counterpart.
- **R:** the package ergmkit, in its own repository (ergmkit-R).

## License

GPL-3.0 (`LICENSE`), as ergm and tergm.
