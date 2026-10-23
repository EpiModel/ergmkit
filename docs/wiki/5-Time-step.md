# The time step

**Concept.** A separable temporal ERGM moves y₀ to y₁ with a formation model, evaluated on y₀ ∪ y₁, and a
persistence model, evaluated on y₀ ∩ y₁. A duration-1 network has only a formation model, simulated on its own
from the previous network.

## `DynNet` and tergm's chain

A `DynNet` holds:
- y, the current network, with its degrees;
- the discord set y ⊕ y₀, the dyads toggled an odd number of times in the step;
- the degrees of y ∪ y₀ and y ∩ y₀.

Between steps, the discord set is empty.

**`DynNet::step(model, coefs, attrs, proposal, stop, rng)`** runs tergm's within-step MCMC (`MCMCDyn1Step`):
1. the proposal draws a toggle;
2. it is scored: a dyad of y₀ by the persistence model on y ∩ y₀, any other by the formation model on y ∪ y₀
   (without persistence, the formation model on y);
3. it is accepted if `cutoff ≥ 0 || ln(u) < cutoff`, with `cutoff = ±η + log proposal ratio` (−η for a removal);
4. the stopping rule decides whether to go on.

At the end, the degree networks catch up with y.

**`DiscordTnt`** is tergm's discordTNT. With probability `discordance_fraction`, it proposes a dyad already
toggled in the step; otherwise it proposes TNT, half the time a random edge and half the time a random dyad.
EpiModel uses fraction 0 for duration-1 networks.

## How many proposals: stopping rules

| rule | what |
|---|---|
| `TergmStop` (`TergmControl`) | tergm's adaptive rule: an exponentially weighted mean of the discord set's growth, tested against 0 (`pval`); once it passes, `add` times as many proposals again, between `min_steps` and `max_steps` |
| `PerNode(c)` | c proposals per node of the population at the start of the step |
| `FixedSteps(k)` | k proposals, for tests |

`StopControl` chooses between tergm's rule and `PerNode`; `AnyStop` is the rule built from it.

**Why `PerNode`.** tergm's rule takes fewer proposals per node as the population grows. On an EpiModel HIV
model's main network, it takes 0.28 per node at 100k and 0.08 at 1M. Steps then fall short of their
distribution: at 100k, main forms 8% fewer partnerships per step than a long chain. One proposal per node is
enough at 10k and 100k (validated in ergmkit #2). With it, the per-node dynamics are the same at 100k, 500k
and 1M.

## The separable step

Given y₀, formation acts only on y₀'s non-edges and persistence only on its edges, so the two parts are
independent. **`DynNet::step_separable`** draws them apart:
- **persistence** (dyad-independent), exactly: each edge of y₀ persists with probability logistic(η), one
  Bernoulli per edge, from the parts;
- **formation**, exactly by thinning if every term allows it (the draw kept off y₀'s edges); otherwise by MCMC
  over y₀'s non-edges alone (`FormationTnt`, TNT on that subspace), for as long as the stopping rule says.

Its target is the step's distribution. `tests/distribution.rs` checks it exactly on a 4-node network, with MCMC
formation and with exact formation. Its draws are not tergm's: parity with tergm becomes statistical, and
tergm's chain stays the parity mode.

**Validated** one step at a time from an EpiModel HIV model's networks at 10k and 100k, 400–1,000 steps per
method:
- dissolutions match their exact expectation for every method, tergm's chain included;
- formation needs half the proposals of tergm's chain: 0.5 per node is enough.

## `CompiledStergm`

A STERGM compiled once for a simulation: the model, its parts, the attributes, the network, the proposal and
the stopping rule.
- **Created** with `CompiledStergm::new(model, attrs, formation, persistence, control, discordance_fraction,
  edges)`, where `control` is a `TergmControl` or any `StopControl`.
- **Updated between steps:** `set_coefs`, `set_codes` and `update_codes`, `set_values`, `delete_nodes` and
  `add_nodes`, or `rebuild` (departures, arrivals and a new network at once).
- **`set_separable(true)`** makes it step separably.

Its chains are those of the stateless step with the same inputs.

## Node churn

Between steps:
- `delete_nodes` removes nodes, and the other ids shift down to stay contiguous, as EpiModel does;
- `add_nodes` appends nodes without edges;
- `sync_edges` makes the network another edgelist with as few changes as possible.

## One-off networks

Without persistence, tergm's chain starts from the previous network and runs the formation model alone. Its
rule stops long before the network turns over: at 100k nodes, about half of last step's one-off edges survive,
where the model says almost none should. More proposals help only slowly: 64 per node still keeps 0.7%, against
0.004% for the exact draw. Drawing the network exactly at every step ([Exact draws](6-Exact-draws.md)) is the
direct way to the model's distribution.

`WeightedTnt` is an experiment: TNT whose non-edges are drawn by their dyad-independent propensity. It keeps the
model's distribution and mixes about 100 times faster on such networks, but tergm has no counterpart.
