# Choosing a sampler

**Concept.** A compiled model's `Control` says how it steps. It has three parts:
- the `sampler`: tergm's chain, the separable step, or an exact draw;
- the `stop` rule: how many Metropolis–Hastings proposals, for the samplers that make them;
- discordTNT's `discordance_fraction`, used by tergm's chain only.

The right sampler depends on three questions:
- does the network have a persistence model?
- are its models dyad-independent?
- must the simulation follow tergm's algorithm?

This page says which sampler to use in each case, and why. The evidence comes from the crate's exact tests and
from measurements on the [case study](15-Case-study.md)'s three networks (main, casual and one-off
partnerships), at 10k to 1M nodes.

## In short

| case | `sampler` | `stop` |
|---|---|---|
| parity with tergm | `Chain` | `Tergm` (the default) |
| persistence and formation dyad-independent | `Separable` | none: the step is exact |
| persistence dyad-independent, formation dyad-dependent | `Separable` | `PerNode(c)` |
| persistence dyad-dependent | `Chain` | `PerNode(c)` |
| duration 1, formation dyad-independent | `Exact(Draw::Thinning)` | none: drawn afresh |
| the same, categorical attributes making few node types | `Exact(Draw::Types)`, faster | none: drawn afresh |
| duration 1, formation dyad-dependent | `Chain`, `discordance_fraction` 0 | `PerNode(c)`, large |

- **"Persistence"** means the network's relations can last more than one step. **"Duration 1"** means there is
  no persistence model: one-off contacts.
- **c** comes from `calibrate`, run once per model with the sampler the simulation uses (section 4).

```rust
use ergmkit::{Control, Draw, Sampler, StopControl};

let c = 1.0; // from `calibrate`
let parity = Control::default();
let separable = Control { sampler: Sampler::Separable, stop: StopControl::PerNode(c), ..Control::default() };
let chain = Control { stop: StopControl::PerNode(c), ..Control::default() };
let exact = Control { sampler: Sampler::Exact(Draw::Thinning), ..Control::default() };
let duration_one = Control { stop: StopControl::PerNode(c), discordance_fraction: 0.0, ..Control::default() };
```

**Which models are dyad-independent.** A term is dyad-independent when its change statistics at a dyad depend
only on the two nodes' attributes:
- dyad-independent: `edges`, `nodematch`, `nodefactor`, `nodemix`, `nodecov`, `absdiff`, and structural zeros;
- dyad-dependent: `concurrent`, `degrange` and `isolates`.

A model is dyad-independent when all of its terms are ([Concepts](01-Concepts.md#dyad-independence)).
Persistence models built from mean durations, such as `offset(edges)` plus offsets on `nodematch` in EpiModel,
are dyad-independent.

The crate checks the sampler: `CompiledStergm::new` and `set_control` refuse a sampler that does not fit the
model, with an error that says why. A program can therefore ask for the separable step and fall back to tergm's
chain.

## 1. Parity with tergm: tergm's chain and rule

**When:** the simulation must follow tergm, to compare with tergm's runs or to reproduce results made with it.

`Control::default()` is tergm's `simulate(..., dynamic = TRUE)` on `~ Form(formation) + Persist(persistence)`:
- discordTNT proposals;
- tergm's adaptive rule, with tergm's defaults.

`TergmControl`'s fields are tergm's `MCMC.burnin.*` settings
([Stopping rules](12-Stopping-rules.md#tergms-rule-stopcontroltergmtergmcontrol-the-default)), so a tergm
control list maps onto it. Its steps match tergm's statistically, not draw for draw.

**Its limit is size.** tergm's rule makes fewer proposals per node as the population grows. On the main
network:
- **proposals per node:** 1.13 at 10k, 0.28 at 100k and 0.08 at 1M, where the calibrations at 10k and 100k
  give a threshold of 1;
- **at 100k,** each step forms 8% fewer partnerships than the model says;
- **at 1M,** the network thins: after 10 simulated years, its mean degree is 0.396, against 0.434 with
  steps that reach their distribution.

**Check it:** `step` returns its number of proposals. Divide it by the number of nodes and compare with the
threshold from a calibration of tergm's chain. Below the threshold, the simulation follows tergm, not the model.

## 2. Relations that last: the separable step

**When:** the network has a persistence model, and that model is dyad-independent.

Given y₀, formation acts on y₀'s non-edges and persistence on its edges. `Sampler::Separable` draws the two
apart:
- **persistence** exactly, one Bernoulli per edge of y₀;
- **formation** exactly if its model is dyad-independent too, with no proposals and no stopping rule.
  Otherwise, formation runs by MCMC over y₀'s non-edges, with `PerNode(c)` proposals.

**Why.** Its target is the step's distribution, the same one tergm's chain reaches when it runs long enough.
`src/tests/distribution.rs` checks this exactly on a 4-node network, for both kinds of formation. The
separable step spends no proposals on persistence or on y₀'s edges, so it can need fewer proposals than
tergm's chain. Sharing the target distribution sets no bound on how many fewer: that is measured, per model.
The typical calibrated thresholds on the [case study](15-Case-study.md)'s networks, in proposals per node (the
value most of 8 seeds gave, at the calibration's default settings; [Stopping rules](12-Stopping-rules.md) has
every run). They were measured with an earlier rule, which took the first candidate that passed as the
threshold:

| network | tergm's chain | separable |
|---|---:|---:|
| main, 10k | 1 | 0.5 |
| main, 100k, 4,000 replicates | 1 | 1 |
| casual, 10k and 100k | 0.5 | 0.25 |

The separable step typically needed half of tergm's chain's proposals for main at 10k and for casual, and the
same for main at 100k. The seeds did not all agree: for casual at 10k, tergm's chain gave 0.5 in 7 seeds and 1
in the eighth, so the ratio was a half in 7 runs and a quarter in one.

Calibrate your own model with the sampler it will use (section 4) rather than assume these ratios.

At 1M nodes, inside a simulation of the [case study](15-Case-study.md), a main network step took:
- 151 ms with the separable step at 0.5 per node;
- 281 ms with tergm's chain at 1 per node.

Its draws are not tergm's, so for parity use tergm's chain.

**With a dyad-dependent persistence model,** an edge's survival depends on which other edges survive, so the
persistence part has no exact draw. Use tergm's chain with `PerNode(c)`, calibrated with that sampler.

## 3. Duration 1: an exact draw

**When:** the network has no persistence model, and its formation model is dyad-independent.

Without persistence, the model says nothing about y₀: each step is a fresh draw from the formation model.
`Sampler::Exact` makes that draw exactly, without MCMC.

**Why.** tergm's chain starts from y₀ and must dissolve nearly all of its edges in one step. On the one-off
network, the model keeps 0.004% of y₀'s edges, by chance alone. Steps of tergm's chain keep:

| proposals | 10k | 100k |
|---|---:|---:|
| tergm's rule | 12% | 51% |
| 16 per node | 6% | 6% |
| 64 per node | 1.0% | 0.7% |

The calibration gives no number for this network: even at 4 proposals per node, its flows fall a third short.

**Which draw** ([Exact draws](06-Exact-draws.md)). Both give the same distribution:
- **`Draw::Thinning`, the default:** any attributes, numeric ones included, and no kept state;
- **`Draw::Types`:** categorical attributes only, whose levels make at most 2,048 combinations. It is faster
  when they make few node types: on the one-off network at 100k, 2.25 ms against 4.19 ms. Its cost grows with
  the square of the number of types.

**With a dyad-dependent formation model,** there is no exact draw. Use tergm's chain with
`discordance_fraction` 0, as EpiModel does, and `PerNode(c)` with a large c. Calibrate it with a longer
ladder, up to 64 per node, and a reference of at least 128 (the safety factor times the largest candidate),
and check that the largest candidates pass. This is the one case for which the crate has no fast sampler.

## 4. How many proposals

These rules apply to the samplers that make proposals: tergm's chain, and the separable step with a
dyad-dependent formation model.
- **`PerNode(c)`, with c from `calibrate`.** Run it once per model, with the sampler the simulation uses, on a
  network at equilibrium such as the fit's. The work grows with the population. Calibrate again for new
  coefficients, a new sampler or a new model. Before a larger run, calibrate at its size, or at a smaller one
  with similar dynamics per node and enough replicates
  ([when to calibrate again](12-Stopping-rules.md#when-to-calibrate-again)).
  [Stopping rules](12-Stopping-rules.md) is the tutorial.
- **`Tergm`** for parity only (section 1).
- **`Fixed(k)`** for tests and benchmarks, or for a population that never changes.

The calibration recommends the smallest number it measured that is at least twice its threshold (the
`safety` factor): with the default ladder, the next candidate up, or the reference (16) when the threshold is
4. On the [case study](15-Case-study.md)'s networks, the recommendations, measured with an earlier rule which
took the first candidate that passed as the threshold, were:
- **main:** 2 per node with both samplers;
- **casual:** 1 per node in tergm's chain and 0.5 in the separable step.

Other models can need more. What costs proposals is fast, constrained turnover: in that model, the youngest
age group's partnerships.

## 5. discordTNT's fraction

Only tergm's chain uses `discordance_fraction`:
- with a persistence model, keep tergm's 0.5;
- for a duration-1 network, use 0, as EpiModel does.

## What the choice does not change

- **The target:** every sampler aims at the step's distribution. They differ in how close they get within a
  step, and at what cost.
- **Reproducibility:** every sampler gives the same chain from the same seed on one platform, with the same
  versions, and the same distributions across platforms and versions
  ([Reproducibility and tests](08-Reproducibility-and-tests.md)).
