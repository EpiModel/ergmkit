# Stopping rules

**Concept.** A STERGM time step is drawn by a Markov chain that starts at the previous network. The stopping
rule says when that chain ends. This page is a tutorial: what goes wrong when a chain stops too early, the
three rules, and how to measure the number of proposals a model needs. The examples use the crate's API.

## 1. What a step needs

Within a step, the chain proposes toggles and accepts some of them. Each accepted toggle forms an edge or
dissolves one, relative to y₀, the network at the start of the step. The chain starts at y₀, and P(y₁ | y₀),
the step's distribution, is what it reaches if it runs long enough. A chain stopped too early leaves y₁ too
close to y₀: fewer formations and fewer dissolutions than the model says. Over many steps, the network drifts
away from its model: partnerships last longer, and the degrees shift.

For example, on the [case study](15-Case-study.md)'s main network, a single step from the fit's network, with
tergm's chain, forms this many partnerships, relative to a chain of 16 proposals per node:

| proposals per node | 10k nodes | 100k nodes |
|---:|---:|---:|
| 0.25 | −8.6% | −9.0% |
| 0.5 | −3.6% | −3.2% |
| 1 | +0.4% | 0.0% |
| 2 | +0.1% | +0.1% |

Two things to take from it:
- **here, the shortfall depends on proposals per node, not on the size:** the same at 10k and 100k;
- **past what the step needs, more proposals change nothing** but the time: they never bias the step.

## 2. The three rules

A compiled model's `Control` has a `stop: StopControl`.

### tergm's rule: `StopControl::Tergm(TergmControl)`, the default

**What it does.** After each proposal, it records how the discord set changed: the dyads toggled an odd number
of times since the start of the step (+1, −1 or 0). It keeps an exponentially weighted mean of these
increments, with decay 1 − 1/`min_proposals`. From `min_proposals` proposals on, it tests whether the mean is
still positive: whether the discord set is still growing. Once it is not (Pr(Z > z) > `pval`), the chain runs
`add` times as many proposals again, then stops. `max_proposals` caps it. The defaults are tergm's
(`control.simulate.formula.tergm()`, where they are `MCMC.burnin.min` and `MCMC.burnin.max`): `min_proposals`
1,000, `max_proposals` 100,000, `pval` 0.5, `add` 1.

**When to use it:** for parity with tergm. It is tergm's rule, so it gives tergm's kind of chain.

**Its limit is size.** The test looks at one proposal at a time. In a large network, one toggle barely moves
the discord set compared with its noise, so the number of proposals before the test passes grows much more
slowly than the population: fewer per node as it grows. On the [case study](15-Case-study.md)'s main network
it makes 1.13 proposals per node at 10k (11,300), 0.28 at 100k (28,000) and 0.08 at 1M (80,000). At 100k, main
then forms 8% fewer partnerships per step than a long chain.

```rust
use ergmkit::{Control, StopControl, TergmControl};

let tergm = Control::default(); // tergm's chain and rule
let longer = Control {
    stop: StopControl::Tergm(TergmControl { min_proposals: 5_000, ..TergmControl::default() }),
    ..Control::default()
};
```

These four fields are tergm's control parameters `MCMC.burnin.min`, `MCMC.burnin.max`, `MCMC.burnin.pval`
and `MCMC.burnin.add`.

### A number per node: `StopControl::PerNode(c)`

**What it does:** round(c × n) proposals, where n is the number of nodes at the start of the step (at least
one). There is no test, so where the chain stops never depends on its path. The work grows with the
population. One proposal per node keeps the [case study](15-Case-study.md)'s networks at their fit at 100k,
500k and 1M nodes.

**When to use it:** for large populations, and whenever the number of proposals should not depend on the
size. The question is which c: section 3 measures it.

```rust
let per_node = Control { stop: StopControl::PerNode(1.0), ..Control::default() };
```

### A fixed number: `StopControl::Fixed(k)`

**What it does:** k proposals per step, whatever the size. **When to use it:** tests and benchmarks, or a
population that does not change.

### Which chain the rule stops

| `Sampler` | the chain the rule stops |
|---|---|
| `Chain` | tergm's chain, over formation and persistence |
| `Separable` | the formation chain over y₀'s non-edges (persistence is drawn exactly); none if every formation term is dyad-independent (formation is drawn exactly too) |
| `Exact(_)` | none: the network is drawn afresh |

The separable step can need fewer proposals than tergm's chain: it spends none on y₀'s edges, and persistence
is exact. How many fewer depends on the model and is measured: on the main network above, half as many at
10k, and as many at 100k with 4,000 replicates (section 3).

## 3. Measuring c: the calibration

How many proposals a step needs depends on the model: its density, its degree terms, how fast its edges turn
over. It can be measured once per model, from its network at equilibrium, and used at every step
([when to calibrate again](#when-to-calibrate-again)).

### Running it

Compile the model on its fit's network, with the sampler the simulation will use, then calibrate it:

Any `rand::Rng` works; this uses `rand_xoshiro`'s generator, which you add as a dependency.

```rust
use ergmkit::{Calibration, Control, StopControl};
use rand::SeedableRng;
use rand_xoshiro::Xoshiro256StarStar;

// `model`: a CompiledStergm on the fit's network
let report = model.calibrate(&Calibration::default(), &mut Xoshiro256StarStar::seed_from_u64(1))?;
if let Some(c) = report.per_node {
    model.set_control(Control { stop: StopControl::PerNode(c), ..model.control() })?;
}
```

The model itself does not change: every step of the calibration runs on a copy of its network.

### What it does

1. **The reference:** `replicates` independent steps from the model's network, each with `reference`
   proposals per node (16 by default).
2. **The candidates,** read on the way: each number of the `ladder` (every 1/8 from 1/8 to 4 by default;
   below the reference; on the model's network, none may make as many proposals as the reference), and each of
   them times `safety` where that is below the reference (with the defaults, 4.25 to 8 by 0.25 are added).
   With a fixed number of proposals, a step with fewer is exactly the start of one with more: the same random
   numbers in the same order. So each reference step's state after c proposals per node is a step at c, and
   one run per replicate gives the reference and every number read; the added ones cost no proposal. A product
   equal to a candidate or to the reference up to rounding (0.1 × 3 and 0.3) is that number. In the separable
   step, persistence is drawn after the formation chain and the same way whatever its length, so the
   candidates share the reference's dissolutions.
3. **Flows.** Each step is summarized by its flows, one per statistic of each spec:
   - formation: the formations a formation statistic counts, its change from y₀ to y₀ ∪ y₁. The `edges`
     flow is the number of edges formed, the flow of `nodematch(age.grp, diff = TRUE)`'s first level the
     number formed within age group 1, the `concurrent` flow the nodes that became concurrent;
   - dissolution: the dissolutions a persistence statistic counts, its change from y₀ ∩ y₁ to y₀. Without a
     persistence model, the formation statistics count them: a duration-1 network must turn over too.

   These are what the step's distribution is made of, since tergm evaluates formation on y₀ ∪ y₁ and
   persistence on y₀ ∩ y₁. A chain stopped too early forms and dissolves too little.
4. **Equivalence tests.** For each candidate and each flow, two one-sided tests (TOST) on the differences
   within each replicate (a paired test): the candidate is equivalent if the (1 − 2α) confidence interval of
   the mean difference lies within ± `margin` × the reference's mean. The test is paired because a
   candidate and the reference come from the same steps, but the chain forgets its path quickly: on the
   [case study](15-Case-study.md)'s networks, the intervals are as wide as for independent steps.
5. **Which flows count.** A flow is tested only if the replicates can resolve it: its mean is not 0, and the
   interval of a candidate as good as the reference would take at most a third of the margin on each side,
   for independent steps (the paired interval is narrower, so the rule is conservative).
   Such a candidate then fails the flow by chance with probability about 0.1%, so tens of tested flows
   rarely move the decision. Rare flows (a small age group's formations) are reported, with the replicates
   they would need (`needed`), but left out of the decision. In the separable step, the dissolutions are
   reported but never tested, since every candidate shares the reference's: the decision rests on the
   formation flows alone, and with none tested there is no threshold and no recommendation.
6. **The decision.** The threshold is the smallest candidate of the ladder from which every number read, up
   to that candidate times `safety`, passes on every tested flow (candidates and products alike). That product
   is the recommendation: a number read and seen to pass, or the reference. A product on a small network that
   makes the reference's number of proposals is as good as the reference, and not read. When the product
   exceeds the reference, the range ends at the last number read, and the report has a threshold and no
   recommendation: raise `reference`. Numbers above the range do not count.

   Why a range and not the first pass: more proposals need not bring each mean flow closer to the reference's
   (on two nodes with `edges` at 0, every proposal is accepted, and the formations alternate with the number
   of proposals), so a lone pass does not show that a candidate is enough. Why not every larger number: a
   candidate large enough can still fail by chance (point 5), the more so as every number read shares the
   reference's own sampling error, and with a fine ladder one unlucky failure far above would override the
   answer. For a fixed number and flow on one set, `alpha` is the nominal level of each one-sided test against
   the equivalence margin. It does not bound the risk of a too-small recommendation after selection and
   retesting.
7. **The retest.** Failures above the initial recommendation are retested once: `replicates` more steps are
   run from the same network, with fresh random numbers, and each of those numbers is judged on them alone,
   on the flows the first set tested, against the second set's own reference (a flow whose mean is 0 there
   fails). A pass there counts as a pass when deciding again. The threshold must exceed every repeated
   failure, and there may then be none. Failures at or below the initial recommendation are not retested.

### Reading the report

A `CalibrationReport` holds:
- `flows`: per flow, its `direction` (`Formation` or `Dissolution`) and `statistic_index`, the reference's
  mean and standard deviation, whether it is `tested`, and the replicates it would need (`needed`). The
  formation flows come first, in the formation spec's order, then the dissolution flows in the persistence
  spec's, or again the formation spec's without one; `statistic_index` is the statistic's position in that
  spec, from 0, the position of its coefficient. The crate does not name statistics: the caller labels a flow
  with its own name of that statistic;
- `candidates`: per candidate, in the ladder's order, its `per_node`, the flows' means, the intervals of the
  differences relative to the reference's mean (`lower`, `upper`), which flows are `equivalent`, whether it
  `passes` (on the first set), and `passes_retest`: for a failure above the initial recommendation, whether
  it passed on the second set;
- `products`: the same for each candidate times `safety` that was read besides the ladder, increasing;
- `threshold`: the smallest candidate from which every number read up to its recommendation passes, above
  every repeated failure, if any (there is none when no flow is tested);
- `per_node`: the recommendation, the threshold times `safety`; none without a threshold, or above the
  reference.

With the `serde` feature the report writes as JSON, a flow as
`{"direction": "formation", "statistic_index": 1, "mean": 18.4, "sd": 4.2, "tested": true, "needed": 1015}`,
its `direction` `"formation"` or `"dissolution"`.

The [case study](15-Case-study.md)'s main network at 10k nodes, tergm's chain: `threshold` 1, `per_node` 2.
This run was made with an earlier rule and ladder: the first candidate that passed was the threshold, the
ladder doubled from 1/8 to 4, and no product was read. Each candidate's farthest tested flow, with its
interval (a flow labelled by its direction and ergm's name of its statistic):

| candidate `per_node` | `passes` | farthest tested flow | `lower` | `upper` |
|---:|:---:|---|---:|---:|
| 0.125 | no | formation: nodefactor.age.grp.1 | −36.6% | −33.7% |
| 0.25 | no | formation: nodefactor.age.grp.1 | −18.7% | −15.7% |
| 0.5 | no | formation: nodefactor.age.grp.1 | −7.9% | −4.7% |
| 1 | yes | formation: nodefactor.race.1 | −0.3% | +2.7% |
| 2 | yes | dissolution: edges | −2.4% | +0.1% |
| 4 | yes | dissolution: edges | −3.1% | −0.6% |

23 of the 30 flows are not tested (too noisy for the margin, or of mean 0). The closest to being tested, with
their `needed` replicates:

| flow | `needed` |
|---|---:|
| formation: nodematch.age.grp.1 | 4,225 |
| dissolution: nodematch.age.grp.1 | 4,850 |
| formation: nodefactor.deg.casl.1 | 5,631 |
| formation: nodematch.role.class.2 | 5,844 |
| formation: nodefactor.age.grp.2 | 6,991 |

- Each row of the first table is a candidate and its farthest tested flow. At 0.5 per node, the youngest age
  group forms 4.7% to 7.9% fewer partnerships than with the reference, beyond the 5% margin. At 1 per node,
  every tested flow is within it.
- The flows that fail first are the fastest ones: the youngest age group turns over the most, so its chain
  needs the most proposals. The total of formations alone would have passed at 0.5.
- The threshold, 1, is what the single-step comparisons above found. With the safety factor, the
  recommendation is 2.
- 7 of the 30 flows are tested: the totals (about 10.6 formations and 8.6 dissolutions per step), the
  youngest age group's, race, and casual degree 0. The others are too rare at 10k for 4,000 replicates.

The same on the model's three networks, from their fits' networks, 8 seeds each (the thresholds, and how
many seeds gave each). They were measured with an earlier rule, which took the first candidate that passed
as the threshold, on a ladder doubling from 1/8 to 4:

| network | sampler | 10k, 4,000 replicates | 100k, 400 replicates | 100k, 4,000 replicates |
|---|---|---|---|---|
| main | tergm's chain | 1 (8 of 8) | 1 (7), 2 (1) | 1 |
| main | separable | 0.5 (8 of 8) | 0.5 (8 of 8) | 1 |
| casual | tergm's chain | 0.5 (7), 1 (1) | 0.5 (8 of 8) | 0.5 |
| casual | separable | 0.25 (8 of 8) | 0.25 (7), 0.125 (1) | 0.25 |
| one-off | tergm's chain | none | | |

A calibration took about 2 minutes on a recent core at both sizes with these replicates (about 5 on a
laptop), and 15 to 18 minutes at 100k with 4,000. These runs read each candidate from steps of its own; read
on the way of the reference's steps, as now, the same calibrations take 31% less time, with the same
thresholds.

- **The decision is stable:** with the earlier, doubling ladder, the same threshold in nearly every seed, and
  one candidate off (a factor of 2) at most. The typical threshold is also the same at 10k with 4,000
  replicates and 100k with 400.
- **Casual turns over faster than main, yet needs fewer proposals:** what costs proposals is the youngest
  age group's fast and constrained partnerships.
- **More replicates test more flows.** At 100k with 4,000 replicates, 20 of main's 30 flows are tested, and
  one more needs proposals: race 2's formations, 4% short at 0.5 per node in the separable step and 2% at 1.
  The separable step's threshold for main then becomes 1. A calibration answers for the flows it tests.
- **The one-off network** has no persistence model: its chain must dissolve almost every edge of y₀ in each
  step. Even at 4 proposals per node its flows are a third short of the reference's, and the reference itself
  (16 per node) keeps 6% of y₀'s edges. The calibration rightly gives no number. This network is
  dyad-independent, so it is better drawn exactly.

### Settings and cost

| setting | default | what |
|---|---|---|
| `ladder` | every 1/8 from 1/8 to 4 | the candidates, increasing, below the reference |
| `reference` | 16 | must have converged: check that the largest numbers read pass |
| `replicates` | 4,000 | steps of the reference, each read at every number; as many again for a retest |
| `margin` | 0.05 | relative to the reference's mean flow |
| `alpha` | 0.05 | nominal level of each one-sided test, on one flow at one number |
| `safety` | 2 | the recommendation is the threshold times this (at least 1) |

**The safety factor.** On a synthetic model (2,000 nodes, three age groups, `concurrent`; 6 calibrations of
6,000 replicates per sampler), the worst flow fell 3.8% short of the reference's at the threshold, 1.8% at
1.25 times it, 0.8 to 1.0% at 1.5 times, and at most 0.2% at twice. So `safety: 1.5` trades about 1% for a
quarter fewer proposals than the default, 2.

**Cost:** `replicates` × `reference` proposals per node: 4,000 × 16 × n with the defaults, plus the flows
read at each number (a pass over the network's edges each). A second set doubles the time, and is run only
when a number above the initial recommendation fails. The main network above took 2 minutes at 10k nodes on
a recent core with the earlier, doubling ladder; on the synthetic model, the default ladder takes 3 to 6%
longer than that one.

**Replicates.** A flow of mean m per step, with Poisson-like noise, needs about 18 z² / (margin² × m)
replicates to be tested (z = 1.645 at α = 0.05): about 19,500 / m at a 5% margin, 122,000 / m at 2%. The
flows grow with the population, so the replicates needed shrink as it grows: at 100k, 400 replicates test
what 4,000 test at 10k, for the same cost. Calibrate at the fit's size with replicates to match, or at a
smaller size with the same dynamics per node.

### When to calibrate again

- **Yes:** for new coefficients (a new fit), a new sampler, or a different model.
- **Before a larger run,** calibrate at the new size. A larger network can resolve more flows, which may
  raise the threshold. A smaller network works if it has similar dynamics per node and enough replicates to
  test the flows you care about (`needed`).

### Limits

- **One starting network:** the model's equilibrium. A simulation drifts from it (aging, arrivals), and the
  safety factor covers small drifts.
- **The reference must have converged.** If the largest numbers read fail on both sets, the reference may be
  too short: raise `reference`, and extend the ladder. Duration-1 networks without persistence show the
  extreme case: the chain from y₀ must dissolve nearly every edge of y₀, and even 16 proposals per node keep
  some (see below). For them, a dyad-independent model is better drawn exactly (`Sampler::Exact`).

  A calibration **cannot detect** a reference that is too short when a candidate is close to it: both fall
  short alike. To check, run it again with twice the reference. On one extreme model (400 nodes in 10 groups,
  `concurrent` at -30), candidates of 64, 128 and 256 per node against a reference of 512 recommend 128, where
  the formations within the groups are 12.7 per step at 512, 20.8 at 4,096 and 46.1 at 16,384. A ladder up to
  4 per node rightly gave no recommendation.
- **Rare flows are not tested** unless the replicates resolve them: see `needed`.
- **Means only.** The decision compares the flows' means, not their variances, and no statistic outside the
  specs.
- **Long-run effects.** The margin does not bound the long-run error: errors in formation and in dissolution
  can add up or cancel. For example, with independent dyads sharing the same rates in a sparse network, 5% less
  formation alone lowers the mean degree by about 5%, and 5% less dissolution alone raises the mean degree and
  duration by about 5%.

## 4. Why not stop on a test inside the step

tergm's rule tests the chain's own increments. A variant can test equivalence instead (TOST), after every
proposal. Both have two problems:
- **optional stopping:** the test watches the path it stops, so it stops where the path happens to look done.
  The increments are anti-correlated (a toggle often undoes an earlier one), and the statistic ends up
  measuring the discord set's level rather than its convergence;
- **scale:** in a large network, the increments of single proposals are tiny compared with their noise, so
  the number of proposals before such a test passes grows much more slowly than the population.

The calibration moves the test out of the step: independent replicates, a variance estimated from them, a
margin in the units of the flows, and one decision per model.

## 5. Which rule, in short

- `Tergm` for parity with tergm;
- `PerNode(c)`, calibrated, outside parity, with any sampler that makes proposals;
- `Fixed(k)` for tests and benchmarks.

Which sampler fits which model is on [Choosing a sampler](13-Choosing-a-sampler.md).
