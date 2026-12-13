# ergmkit

Simulation of ERGMs and separable temporal ERGMs (STERGMs) in Rust:
- **tergm's time step** (`simulate(..., dynamic = TRUE)` on `~ Form(formation) + Persist(persistence)`):
  discordTNT proposals and tergm's adaptive number of Metropolis-Hastings proposals, or a number of proposals
  per node, which keeps large networks at their model's distribution;
- **a separable step**, which targets the same distribution: persistence drawn exactly given the previous
  network, and formation drawn exactly when its model is dyad-independent, otherwise by a chain whose proposals
  touch only the previous network's non-edges. It spends no proposals on persistence, so it can need fewer;
  how many it needs is measured per model ([Choosing a sampler](docs/wiki/13-Choosing-a-sampler.md));
- **exact draws from dyad-independent ERGMs**, the distribution ergm's `simulate()` targets for these models,
  without MCMC, at every step of a duration-1 network: by Poisson thinning, which also handles continuous
  attributes (`nodecov`, `absdiff`), or by node types, with hazards kept between draws;
- **a calibration of the number of proposals per node** a model's steps need, once per model: independent
  steps of a long reference, each read at a ladder of smaller numbers on the way, compared on their
  formations and dissolutions by paired equivalence tests ([Stopping rules](docs/wiki/12-Stopping-rules.md)).

## Quick start

`examples/stergm.rs`, one year of weekly steps. Any generator that implements ergmkit's re-exported
`rand::Rng` works; the example uses `rand_xoshiro`'s, which you add as a dependency. `rand_xoshiro` 0.8 shares
`rand_core` with ergmkit's `rand` 0.10. ergmkit is not on crates.io yet, so depend on the repository, or on a
checkout with `ergmkit = { path = "../ergmkit" }`:

```toml
[dependencies]
ergmkit = { git = "https://github.com/EpiModel/ergmkit" }
rand_xoshiro = "0.8"
```

Once 0.1.0 is released, `ergmkit = "0.1"` replaces the first line.

`SeedableRng` comes through ergmkit's re-export of `rand`, so `rand` need not be a dependency of its own:

```rust
use ergmkit::{
    AttributeColumn, AttributeSpec, CompiledStergm, Control, ModelInput, ModelSpec, TermSpec,
};
use ergmkit::rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

let n = 1_000;
let age = AttributeSpec::categorical("age.grp", &["1", "2", "3", "4", "5"]);

// formation: ~ edges + nodematch("age.grp") + nodefactor("age.grp") + concurrent
// persistence: ~ edges
let formation = ModelSpec::new(
    vec![age],
    vec![
        TermSpec::Edges,
        TermSpec::nodematch("age.grp"),
        TermSpec::nodefactor("age.grp"),
        TermSpec::Concurrent,
    ],
);
let persistence = ModelSpec::new(Vec::new(), vec![TermSpec::Edges]);
// nodefactor keeps every level (5 statistics): a level the fit drops gets 0
let formation_coefs = [-10.0, 1.0, 0.0, 0.1, -0.2, 0.0, 0.1, -1.0];

let codes = AttributeColumn::Codes((0..n).map(|v| v % 5).collect());
let mut model = CompiledStergm::new(
    ModelInput::new(&formation, &formation_coefs),
    Some(ModelInput::new(&persistence, &[3.0])),
    n,
    vec![("age.grp".into(), codes)],
    [],
    Control::default(),
)
.expect("a valid model");
let mut rng = Xoshiro256StarStar::seed_from_u64(1);
for _ in 0..52 {
    model.step(&mut rng).expect("a step");
}
println!("{} edges", model.network().n_edges());
```

The crate holds no particular project's models: an application writes its own specs, in Rust or as JSON.

## Overview

**One way in**, as in Stan: a model is data, a `ModelSpec`; `CompiledStergm::new` compiles the specs of the
formation and persistence models with their coefficients, the nodes' attributes and a network; `step` runs a
time step. Between steps, the compiled model takes new coefficients and the population (its nodes' attributes
and the network), and recomputes the precomputed parts that depend on them. How it steps is its `Control`:

| setting | values |
|---|---|
| `sampler` (`Sampler`) | `Chain` (tergm's chain), `Separable`, `Exact(Draw::Thinning)` or `Exact(Draw::Types)` |
| `stop` (`StopControl`) | `Tergm(TergmControl)` (tergm's rule), `PerNode(c)` (c from `calibrate`), `Fixed(k)` |
| `discordance_fraction` | discordTNT's, 0.5 by default (0 for duration-1 networks, as EpiModel does) |

[Choosing a sampler](docs/wiki/13-Choosing-a-sampler.md) says which to use in which case, and why:

| case | `sampler` | `stop` |
|---|---|---|
| parity with tergm | `Chain` | `Tergm` (the default) |
| a dyad-independent persistence model | `Separable` | `PerNode(c)`; none if formation is dyad-independent too |
| a dyad-dependent persistence model | `Chain` | `PerNode(c)` |
| duration 1 (no persistence), dyad-independent formation | `Exact(Draw::Thinning)`, or `Exact(Draw::Types)` for categorical attributes making few node types | none |
| duration 1, dyad-dependent formation | `Chain`, `discordance_fraction` 0 | `PerNode(c)`, large |

c is a number of proposals per node from `calibrate`, once per model, with the sampler the simulation uses.

The [wiki](docs/wiki/Home.md) explains what the crate does and how, concepts first, and walks developers
through the code.

ergmkit is meant as a drop-in replacement for these statnet simulations, in the cases it supports: the same
terms, the coefficients of an ergm or tergm fit (one per statistic, in the spec's order), the same
distribution. Its STERGM step matches tergm's statistically (formation statistics, degree distributions,
partnership durations, formation and dissolution counts, over many replicates), in a fraction of the time.

Supported terms: `edges`, `nodematch` (with `diff` and levels), `nodefactor`, `nodemix`, `concurrent` and
`degrange`, `isolates`, `nodecov`, `absdiff`, in undirected networks. Coefficients come from fits made with
ergm or tergm: there is no estimation. Structural zeros are -Inf coefficients.

**Models as data** (`spec`): a `ModelSpec` lists the terms, every level kept, and the attributes they read with
their levels in code order; JSON with the `serde` feature (see [The model spec](#the-model-spec-json) below).
Its statistics come in the order of its terms, and a model takes one coefficient per statistic, in that order
(`ModelInput`). It also gives ergm's names of its statistics (`names`, and `coefs_by_name` to look
coefficients up by them) and its change statistics on a network (`change_stats`). The `Control` and the
calibration's settings are data too with that feature, and its report writes, so a run can be saved with how
it was made.

**Applications.** For example, epidemic models on networks: EpiModel resimulates its partnership networks
at every time step with tergm, and ergmkit can produce each network's next edgelist instead. In EpiModel HIV
models, the network steps then run 8 to 9 times faster than with tergm.

**Reproducible chains.** On one platform, the same seed, inputs, ergmkit version and dependency versions give
the same chain: the code runs no threads, nothing depends on the order of a hash map, and the draws come in a
fixed order. Across platforms, ergmkit versions and dependency updates, chains are statistically equivalent, not
bit-identical: they sample the same distributions. Logarithms, exponentials and powers are std's, which call the
platform's math library, and a new `rand` or `rand_distr` may change the values of its draws. The statistical
tests (exact distributions on small networks, the exact draws' edge probabilities) check the distributions on
Linux, macOS and Windows.

`src/tests/golden.rs` and `tests/compiled.rs` record digests of tergm's step and of the draw by types, on Linux
x86-64. They are regression tests: a refactor meant to leave the chains alone is checked by equality, and a
change meant to alter them records new digests once the statistical tests pass
([CONTRIBUTING.md](CONTRIBUTING.md)). Other platforms skip them.

`erfc`, which std has no stable version of, comes from the `libm` crate. `libm` serves for nothing else: its
README advises depending on it only for what std lacks.

Three dependencies, `rand` and `rand_distr` (the draws), which bring `rand_core` and `num-traits`, and `libm`
(for `erfc`); `serde` optional. The generator is the caller's: any `rand::Rng`. No `unsafe`.

```sh
cargo test -j1 --features serde                  # internal, distribution, digest and public-API tests
cargo clippy -j1 --all-targets --features serde  # pedantic lints, clean
cargo doc --open                                 # the public API
cargo doc --open --document-private-items        # with the internals
```

Use `-j1` on small machines. [CONTRIBUTING.md](CONTRIBUTING.md) lists every check CI runs, and what a change
to the recorded chains needs.

## The model spec (JSON)

The format in which models are exchanged as data, and the only way to define a model; this crate is its
reference (`src/spec.rs`). A spec built in Rust and one read from JSON are the same `ModelSpec`: the crate
validates it, orders and names its statistics, and compiles it.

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
| `attributes` | the attributes the terms read, whose values a compiled model takes by name: a categorical one with `levels`, the labels of its levels in code order (a node with code k has level `levels[k]`); a numeric one with `"numeric": true` |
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

Every level is kept, so the example has 21 statistics, in the order of its terms and, within a term, of the
table above. A model takes one coefficient per statistic, in that order. ergm's names help read and map a fit's
coefficients: `ModelSpec::coefs_by_name` looks them up by name (`offset()` stripped), and the levels the fit
dropped get 0. `examples/spec.rs` reads the
file, maps coefficients by name and simulates a year of steps (`cargo run --example spec --features serde`);
`tests/spec.rs` checks the file's names, its change statistics and its JSON round trip.

## Layout

```text
src/
  lib.rs          crate docs, the public API (re-exports)
  spec.rs         the language: ModelSpec, AttributeSpec, TermSpec, BlockSpec, AttributeColumn and Columns;
                  ergm's names, coefficients by name, change statistics, JSON with `serde`; the attribute
                  table from named columns (GivenColumns: the one intake of columns)
  compiled.rs     CompiledStergm, the one entry point, its ModelInput, Control, Sampler and Draw
  calibration.rs  Calibration and its report: the flows of a step, the equivalence tests, the decision
  error.rs        Error: everything the checks reject
  dyad.rs         Dyad (unordered pair, smaller id first)
  network/        Network (+ index.rs, the edge index), read-only outside the crate; Degrees, one degree
                  per node of a step's y | y0 and y & y0, whose edges are not stored
  math.rs         the normal tail (`libm`'s erfc) and quantile; the linear predictor's arithmetic (eta, logistic, hazard)
  compile/        what a compiled model is made of (crate-private):
    attributes.rs   Attributes: categorical and numeric columns
    term/           the Term trait and AnyTerm; dyadic.rs (edges, nodematch, nodefactor, nodemix),
                    degree.rs (degrange, isolates), numeric.rs (nodecov, absdiff)
    model.rs        Model (a list of terms), Coefs (with structural zeros), StergmModel, StergmCoefs
    pair.rs         NodePair: two nodes without edges, a term's change statistics for given attributes
    parts.rs        EtaDecomposition and EtaParts: the linear predictor's precomputed parts
  engine/         the algorithms that run on it (crate-private):
    mod.rs          DynamicNetwork: tergm's chain, the separable step, the exact draw in place of a step
    proposal.rs     DiscordTnt, FormationTnt (the separable step's formation chain)
    scorer.rs       PartsScorer: a toggle's score, from the parts
    stop.rs         StopControl and TergmControl (public); Stop, TergmStop
    thinning.rs     the exact draw by Poisson thinning, on the parts
    dyadindep.rs    the exact draw by node types, and its DrawCache
  tests/          tests of the internals:
    golden.rs       reference chains, as digests
    distribution.rs exact distributions on a 4-node network: tergm's step, the separable step,
                    WeightedTnt, a structural zero; proposals per node
    weighted.rs     WeightedTnt (experiment): TNT with non-edges drawn by propensity
    thinning.rs     exact per-dyad probabilities of the thinned draw; same law as the draw by types; a
                    numeric structural zero
    parts.rs        decompositions from specs; the chain on parts = the per-term chain
    compiled.rs     a compiled STERGM's chains = the per-term chains, through population and coefficient
                    changes, also separably; a replaced population's parts = a fresh compile's;
                    the draw by types' hazards kept
    spec.rs         a model from a spec = the model built term by term
    calibration.rs  the flows against the statistics' changes; the decision on made-up replicates
tests/            tests of the public API:
  compiled.rs     specs give the recorded reference chains; controls and inputs that are refused; exact
                  draws across population changes; a replaced population against a fresh compile, and
                  the populations it refuses; clones; the controls as JSON
  spec.rs         specs: names, coefficients by name, change statistics, blocks, validation, JSON, the
                  example file
  calibration.rs  a calibration on a small network; the steps and settings it refuses
examples/
  stergm.rs          the example above
  spec-example.json  the reference example of the model spec (JSON)
  spec.rs            a model from that file: names, coefficients by name, a year of steps
scripts/
  check-quickstart.sh  the quick-starts, built in a crate with only the documented dependencies
```

`docs/wiki/` explains each part, and walks through the code ([Code walkthrough](docs/wiki/11-Code-walkthrough.md));
`DESIGN.md` lists the main choices.

## Status

- **Undirected networks only.** No directed or bipartite networks, and no triangle terms (`gwesp`) yet.
- **Simulation only:** no estimation, and no MCMC sampler for static ERGMs with dyad-dependent terms
  ([Extending](docs/wiki/09-Extending.md) says what they would need).
- **The separable step and proposals per node** are validated one step at a time on an EpiModel HIV model's
  networks (10k and 100k nodes) and in EpiModel HIV simulations at 100k and 1M nodes; their draws are not
  tergm's, so parity with tergm is statistical.
- **`WeightedTnt` is an experiment, test-only:** a TNT proposal whose non-edges are drawn by propensity. It
  keeps the model's distribution (`src/tests/distribution.rs`) and mixes about 100 times faster on large
  duration-1 networks, but no control reaches it. It stays until it is either made a sampler (a fallback for
  dyad-dependent duration-1 models) or dropped.
- **Other languages:** ergmkit is also usable from R, through [ergmkit-R](https://github.com/EpiModel/ergmkit-R).
- **Changes** between versions: `CHANGELOG.md`.

## Citing

Cite ergmkit with `CITATION.cff` (GitHub's "Cite this repository" button reads it).

## License

GPL-3.0 (`LICENSE`), as ergm and tergm.

Copyright (C) 2026 Adrien Le Guillou

ergmkit is written from scratch. It reimplements simulations of statnet's ergm and tergm (statnet.org) and is
tested against them: their terms and change statistics, and tergm's time step (discordTNT proposals and tergm's
adaptive number of proposals).
