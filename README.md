# ergmkit

Simulation of ERGMs and separable temporal ERGMs (STERGMs) in Rust:
- **tergm's time step:** discordTNT proposals, `Form(formation) + Persist(persistence)`, and tergm's adaptive
  number of Metropolis-Hastings proposals;
- **exact draws from dyad-independent ERGMs:** by node types, with a hazard cache for repeated draws, or by
  Poisson thinning, which also handles continuous attributes (`nodecov`, `absdiff`).

Models are lists of terms, built at run time: `edges`, `nodematch` (with `diff` and levels), `nodefactor`,
`nodemix`, `concurrent` and `degrange`, `isolates`, `nodecov`, `absdiff`. Coefficients come from fits made
elsewhere (ergm, EpiModel's `netest`): there is no estimation. Structural zeros are -Inf coefficients.

**Models as data** (`spec`): a `ModelSpec` lists the terms, every level kept, and the attributes they read with
their levels in code order. It is the language-agnostic description bindings build (JSON with the `serde`
feature: `{"ergmkit": 1, "attributes": [...], "terms": [{"term": "nodefactor", "attr": "race"}, ...]}`), and it
gives ergm's names of its statistics, so a fit's coefficients map onto it by name.

**The R package** is [ergmkit-R](https://github.com/AdrienLeGuillou/ergmkit-R) (package `ergmkit`): ergm
formulas and fits become specs, and the simulations take and return edgelists. It stops at statnet: simulators
built on it (EpiModel's) live elsewhere. It carries this crate as a git subtree.

ergmkit started as the Rust port of libergm, the C engine of
[epimodel-libergm](https://github.com/AdrienLeGuillou/epimodel-libergm), and gives that engine's chains **draw for draw**: the same
seed gives the same proposal counts and the same edges, in the same storage order. The C engine matches tergm
statistically (formation statistics, degree distributions, durations, formation and dissolution counts).

No dependencies, no `unsafe` (but one libm binding, `erfc`, so that the stopping rule decides as C does).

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

The crate holds no particular project's models: epimodel-libergm's `rust/emhiv`, for one, builds
EpiModelHIV-p's three networks the same way.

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
  golden.rs       the C engine's chains, as digests
  spec.rs         specs: names, coefficients, the hand-written model's chain from a spec, JSON
examples/
  stergm.rs          the example above
```

See `DESIGN.md` for the choices behind this and what is left.

## Status

- **Undirected networks only.** No directed or bipartite networks, and no triangle terms (`gwesp`) yet.
- **`WeightedTnt` is an experiment:** a TNT proposal whose non-edges are drawn by propensity. It keeps the
  model's distribution (`tests/distribution.rs`) and mixes about 100 times faster on EpiModelHIV-p's one-off
  network, but tergm has no counterpart.
- **Parity with the C engine** is checked against the C code in epimodel-libergm (`rust/checks`:
  `tests/c_parity.rs` and `bench_emhiv`, on its `rust/emhiv` models); `tests/golden.rs` keeps that check
  here, as digests, with a copy of those models.
- **R:** the package ergmkit, in its own repository (ergmkit-R). epimodel-libergm also has `libergmrs`
  (`rust/r`), the C engine's R API on this crate, for swapping engines in its experiments.
- **In epimodel-libergm** this crate is a git subtree (`rust/ergmkit`); changes made there come back here with
  `git subtree push`.

## License

GPL-3.0 (`LICENSE`), as ergm, tergm and EpiModel.
