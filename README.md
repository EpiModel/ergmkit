# ergmkit

Simulation of ERGMs and separable temporal ERGMs (STERGMs) in Rust:
- **tergm's time step** (`simulate(..., dynamic = TRUE)` on `~ Form(formation) + Persist(persistence)`):
  discordTNT proposals and tergm's adaptive number of Metropolis-Hastings proposals;
- **exact draws from dyad-independent ERGMs**, the distribution ergm's `simulate()` targets for these models,
  without MCMC: by node types, with a hazard cache for repeated draws, or by Poisson thinning, which also
  handles continuous attributes (`nodecov`, `absdiff`).

ergmkit is meant as a drop-in replacement for these statnet simulations, in the cases it supports: the same
terms, the coefficients of an ergm or tergm fit mapped by name, the same distribution. Its STERGM step matches
tergm's statistically (formation statistics, degree distributions, partnership durations, formation and
dissolution counts, over many replicates), in a fraction of the time.

Supported terms: `edges`, `nodematch` (with `diff` and levels), `nodefactor`, `nodemix`, `concurrent` and
`degrange`, `isolates`, `nodecov`, `absdiff`, in undirected networks. Coefficients come from fits made with
ergm or tergm: there is no estimation. Structural zeros are -Inf coefficients.

**Models as data** (`spec`): a `ModelSpec` lists the terms, every level kept, and the attributes they read with
their levels in code order. It is the language-agnostic description bindings build (JSON with the `serde`
feature: `{"ergmkit": 1, "attributes": [...], "terms": [{"term": "nodefactor", "attr": "race"}, ...]}`), and it
gives ergm's names of its statistics, so a fit's coefficients map onto it by name.

**The R package** is [ergmkit-R](https://github.com/AdrienLeGuillou/ergmkit-R) (package `ergmkit`): ergm
formulas and fits become specs, and the simulations take and return edgelists. It stops at statnet:
applications built on it live elsewhere.

**Applications.** For example, epidemic models on networks: EpiModel resimulates its partnership networks
at every time step with tergm, and ergmkit can produce each network's next edgelist instead. In EpiModel HIV
models, the network steps then run 8 to 9 times faster than with tergm.

**Reproducible chains.** The same seed gives the same chain on every platform: the same random numbers, the
same floating-point operations and the same edge order. `tests/golden.rs` records digests of reference
chains, so a change to any draw fails the tests.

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

## Layout

```
src/
  lib.rs          crate docs, re-exports
  error.rs        Error: everything the checked constructors reject
  rng.rs          Rng (xoshiro256**, splitmix64 seeding), a value passed explicitly
  dyad.rs         Dyad (unordered pair, smaller id first)
  network/        Network (+ index.rs, the edge index), DegreeNetwork
  attrs.rs        Attributes: Categorical and Numeric columns
  term/           the Term trait and AnyTerm; dyadic.rs (edges, nodematch, nodefactor, nodemix),
                  degree.rs (degrange, isolates), numeric.rs (nodecov, absdiff)
  model.rs        Model (a list of terms), Coefs (with structural zeros)
  stergm/         DynNet and its step; Proposal + DiscordTnt, WeightedTnt (experiment);
                  StopRule + TergmStop, FixedSteps; Observer + Trace
  spec.rs         ModelSpec: models as data, ergm's names, coefficients by name (JSON with `serde`)
  dyadindep.rs    draw_dyadindep(), by node types, and its DrawCache
  thinning.rs     draw_dyadindep_thinned(), by Poisson thinning
  math.rs         the libm erfc
tests/
  distribution.rs exact distribution of a step on a 4-node network
  thinning.rs     exact per-dyad probabilities of the thinned draw; same law as the draw by types
  golden.rs       reference chains, as digests
  spec.rs         specs: names, coefficients, the hand-written model's chain from a spec, JSON
examples/
  stergm.rs          the example above
```

See `DESIGN.md` for the choices behind this and what is left.

## Status

- **Undirected networks only.** No directed or bipartite networks, and no triangle terms (`gwesp`) yet.
- **Simulation only:** no estimation, and no MCMC sampler for static ERGMs with dyad-dependent terms.
- **`WeightedTnt` is an experiment:** a TNT proposal whose non-edges are drawn by propensity. It keeps the
  model's distribution (`tests/distribution.rs`) and mixes about 100 times faster on large duration-1
  networks (an EpiModel HIV model's one-off partnerships, at 100k nodes), but tergm has no counterpart.
- **R:** the package ergmkit, in its own repository (ergmkit-R).

## License

GPL-3.0 (`LICENSE`), as ergm and tergm.
