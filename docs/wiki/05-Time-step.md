# The time step

**Concept.** A separable temporal ERGM moves y₀ to y₁ with a formation model, evaluated on y₀ ∪ y₁, and a
persistence model, evaluated on y₀ ∩ y₁. A duration-1 network has only a formation model, simulated on its own
from the previous network, or drawn afresh.

## `CompiledStergm`

A STERGM compiled once for a simulation: its specs and models, their precomputed parts, the attributes, the
network, and the step's controls. It is the crate's one entry point.

- **Compiled** with `CompiledStergm::new(formation, persistence, n_nodes, columns, edges, control)`:
  - `formation`: the formation model's spec and its coefficients, one per statistic of the spec, as a
    `ModelInput::new(&spec, &coefs)`;
  - `persistence`: the same for the persistence model, or `None` for a duration-1 network;
  - `columns`: the nodes' attributes by name ([Networks and attributes](02-Networks-and-attributes.md));
  - `edges`: the network at the start, distinct dyads;
  - `control`: how it steps (below).

  Everything is checked here: the specs, the coefficients, the attributes, the edges, and whether the control
  fits the model. The step itself carries no checks.
- **Stepped** with `step(&mut rng)`, which returns the number of MH proposals (of formation for a separable
  step, 0 for an exact draw). `network()` is the network after it. tergm's chain and the draw by types never
  fail. A draw by thinning (exact, or a separable step's formation) fails (`Error::Unsupported`) when its rate
  of candidates overflows or passes a million per dyad (the draw would not end): coefficients too large for the
  nodes. That depends on the coefficients and the nodes, which change after `set_control`, so the step checks
  it; the error comes before any change, and the network stays as it was. Coefficients and values beyond their
  limits are refused earlier, when they come in
  ([Terms and models](03-Terms-and-models.md#limits-on-coefficients-and-values)). `PerNode` makes at most `u32::MAX`
  proposals, and a separable step's formation chain makes none from a complete network (no dyad is left to
  form).
- **Cloned** (`clone()`) to fork replicates from one compiled state: each copy is independent, and steps as
  the original would with the same generator.
- **Updated between steps:** `set_coefs` (spec coefficients; which ones are −∞ is fixed; only the parts they
  enter are recomputed), `replace_population` (every node, their attributes and the network; every node's
  parts are computed from its attributes), and `set_control`.
- **Read:** `network()`, `n_nodes()`, `control()`, `formation()` and `persistence()` (the specs), and
  `n_types()` (the node types of each model's table).

## `Control`: how a step is drawn

| field | what |
|---|---|
| `sampler: Sampler` | `Chain`: tergm's single chain; `Separable`: the separable step; `Exact(Draw)`: a fresh exact draw ([Exact draws](06-Exact-draws.md)) |
| `stop: StopControl` | how many MH proposals: tergm's chain, and the separable step's formation chain |
| `discordance_fraction` | discordTNT's share of proposals among the dyads toggled earlier in the step, in [0, 1); tergm's chain only |

`Control::default()` is tergm's chain with tergm's defaults and fraction 0.5. EpiModel uses fraction 0 for
duration-1 networks. A sampler that does not fit the model is refused, by `new` and by `set_control`
(`Error::Unsupported`, or `Error::NotDyadIndependent` and `Error::NumericAttributes` for an exact draw):
- `Separable` needs a persistence model, dyad-independent;
- `Exact` needs no persistence model and a dyad-independent formation model; by types, its attributes must be
  categorical, and their levels make at most 2,048 combinations.

Which sampler and rule fit which model, and why: [Choosing a sampler](13-Choosing-a-sampler.md).

## How many proposals: `StopControl`

| control | what |
|---|---|
| `Tergm(TergmControl)` | tergm's adaptive rule: an exponentially weighted mean of the discord set's growth, tested against 0 (`pval`); once it passes, `add` times as many proposals again, between `min_proposals` and `max_proposals` |
| `PerNode(c)` | c proposals per node of the population at the start of the step, rounded (at least one) |
| `Fixed(k)` | k proposals per step |

`TergmControl::default()` is tergm's `control.simulate.formula.tergm()`: `min_proposals` 1,000, `max_proposals`
100,000, `pval` 0.5, `add` 1.

**Why `PerNode`.** tergm's rule takes fewer proposals per node as the population grows. On the
[case study](15-Case-study.md)'s main network, it takes 0.28 per node at 100k and 0.08 at 1M. Steps then fall
short of their distribution: at 100k, main forms 8% fewer partnerships per step than a long chain. One
proposal per node is enough at 10k and 100k (validated in ergmkit #2). With it, the per-node dynamics are the
same at 100k, 500k and 1M. `PerNode` and `Fixed` stop at a number fixed at the start of the step, so where
they stop never depends on the chain's path.

**Which c.** `calibrate(&Calibration, &mut rng)` measures it for a compiled model, with its sampler: many
independent steps from its network at a ladder of numbers per node, against a long reference, compared on
their formations and dissolutions. [Stopping rules](12-Stopping-rules.md) is a tutorial on the three rules and
the calibration.

## The separable step

Given y₀, formation acts only on y₀'s non-edges and persistence only on its edges, so the two parts are
independent. `Sampler::Separable` draws them apart:
- **formation**, exactly by thinning if every term allows it (the draw kept off y₀'s edges); otherwise by MCMC
  over y₀'s non-edges alone (TNT on that subspace), for as long as `stop` says;
- **persistence** (dyad-independent), exactly: each edge of y₀ persists with probability logistic(η), one
  Bernoulli per edge, from the parts.

Its target is the step's distribution. `src/tests/distribution.rs` checks it exactly on a 4-node network, with
MCMC formation and with exact formation. Its draws are not tergm's: parity with tergm becomes statistical, and
tergm's chain stays the sampler for parity.

**Validated** one step at a time from the [case study](15-Case-study.md)'s networks at 10k and 100k,
400–1,000 steps per method:
- dissolutions match their exact expectation for every method, tergm's chain included;
- on the main network at 10k, formation needed half the proposals of tergm's chain (0.5 per node against
  1); at 100k with more replicates, the same (1 per node). A calibration measures it for a given model.

## Node churn

Between steps, `replace_population` takes the population as the simulation has it: its number of nodes, every
node's attributes and the network as an edgelist, node k being row k of each column. Departures, arrivals,
attribute changes and edits to the network made between steps all arrive this way. The model keeps nothing of
a node from one step to the next: a node's parts are computed from its attributes, and the network is built
from the edgelist.

## One-off networks

Without persistence, tergm's chain starts from the previous network and runs the formation model alone. Its
rule stops long before the network turns over: on the [case study](15-Case-study.md)'s one-off network at 100k
nodes, about half of last step's edges survive, where the model says almost none should. More proposals help
only slowly: 64 per node still keeps 0.7%, against 0.004% for the exact draw. `Sampler::Exact` draws the
network afresh at every step ([Exact draws](06-Exact-draws.md)), the direct way to the model's distribution.

## Inside: `DynamicNetwork` and tergm's chain

*Internals ([Code walkthrough](11-Code-walkthrough.md)).*

A `DynamicNetwork` (in `src/engine/mod.rs`) holds:
- y, the current network, with its degrees;
- the discord set y ⊕ y₀, the dyads toggled an odd number of times in the step;
- the degrees of y ∪ y₀ and y ∩ y₀ (two `Degrees`, one degree per node): the edges of these two networks are
  never stored, since they follow from y and the discord set, and the degree terms need only their degrees.

Between steps, the discord set is empty.

**`DynamicNetwork::step_chain`** runs tergm's within-step MCMC (`MCMCDyn1Step`):
1. the proposal draws a toggle;
2. it is scored on the parts: a dyad of y₀ by the persistence model on y ∩ y₀, any other by the formation model
   on y ∪ y₀ (without persistence, the formation model on y);
3. it is accepted if `cutoff ≥ 0 || random_bool(exp(cutoff))`, with `cutoff = ±η + log proposal ratio` (−η for a removal);
4. the stopping rule decides whether to go on.

At the end, the two `Degrees` catch up with y.

**`DiscordTnt`** is tergm's discordTNT. With probability `discordance_fraction`, it proposes a dyad already
toggled in the step; otherwise it proposes TNT, half the time a random edge and half the time a random dyad.
**`FormationTnt`** is TNT on y₀'s non-edges, the separable step's formation chain. Proposals sit behind a
crate-private trait, so the chain is compiled once per proposal, with no virtual call.

**`Stop`** is the state of a `StopControl` during a step: `TergmStop` (tergm's decayed sums and its tail), or a
count fixed at the start of the step. One enum, chosen at run time from the control.

`WeightedTnt` is an experiment, test-only: TNT whose non-edges are drawn by their dyad-independent propensity.
It keeps the model's distribution and mixes about 100 times faster on duration-1 networks, but no control
reaches it and tergm has no counterpart.
