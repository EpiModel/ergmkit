# Stopping rules

**Concept.** A STERGM time step is drawn by a Markov chain that starts at the previous network. The stopping
rule says when that chain ends. This page is a tutorial: what goes wrong when a chain stops too early, the
three rules, and how to measure the number of proposals a model needs. The examples are in Rust and in R
(the R package ergmkit).

## 1. What a step needs

Within a step, the chain proposes toggles and accepts some of them. Each accepted toggle forms an edge or
dissolves one, relative to y₀, the network at the start of the step. The chain starts at y₀, and P(y₁ | y₀),
the step's distribution, is what it reaches if it runs long enough. A chain stopped too early leaves y₁ too
close to y₀: fewer formations and fewer dissolutions than the model says. Over many steps, the network drifts
away from its model: partnerships last longer, and the degrees shift.

For example, on an EpiModel HIV model's main network, a single step from the fit's network, with tergm's
chain, forms this many partnerships, relative to a chain of 16 proposals per node:

| proposals per node | 10k nodes | 100k nodes |
|---:|---:|---:|
| 0.25 | −8.6% | −9.0% |
| 0.5 | −3.6% | −3.2% |
| 1 | +0.4% | 0.0% |
| 2 | +0.1% | +0.1% |

Two things to take from it:
- **the shortfall depends on proposals per node, not on the size:** the same at 10k and 100k;
- **past what the step needs, more proposals change nothing** but the time: they never bias the step.

## 2. The three rules

A compiled model's `Control` has a `stop: StopControl`. In R, it is in `stergm_control()`.

### tergm's rule: `StopControl::Tergm(TergmControl)`, the default

**What it does.** After each proposal, it records how the discord set changed: the dyads toggled an odd number
of times since the start of the step (+1, −1 or 0). It keeps an exponentially weighted mean of these
increments, with decay 1 − 1/`min_steps`. From `min_steps` on, it tests whether the mean is still positive:
whether the discord set is still growing. Once it is not (Pr(Z > z) > `pval`), the chain runs `add` times as
many proposals again, then stops. `max_steps` caps it. The defaults are tergm's
(`control.simulate.formula.tergm()`): `min_steps` 1,000, `max_steps` 100,000, `pval` 0.5, `add` 1.

**When to use it:** for parity with tergm. It is tergm's rule, so it gives tergm's kind of chain.

**Its limit is size.** The test looks at one proposal at a time. In a large network, one toggle barely moves
the discord set compared with its noise, so the test passes after about the same number of proposals at any
size: fewer per node as the population grows. On the EpiModel HIV model's main network it makes 1.13
proposals per node at 10k, 0.28 at 100k and 0.08 at 1M. At 100k, main then forms 8% fewer partnerships per
step than a long chain.

```rust
use ergmkit::{Control, StopControl, TergmControl};

let tergm = Control::default(); // tergm's chain and rule
let longer = Control {
    stop: StopControl::Tergm(TergmControl { min_steps: 5_000, ..TergmControl::default() }),
    ..Control::default()
};
```

```r
stergm_control()                    # tergm's rule
stergm_control(min_steps = 5000)
as_stergm_control(tergm::control.simulate.formula.tergm())  # from a tergm control list
```

### A number per node: `StopControl::PerNode(c)`

**What it does:** round(c × n) proposals, where n is the number of nodes at the start of the step (at least
one). There is no test, so where the chain stops never depends on its path. The work grows with the
population, so the dynamics per node stay the same at every size: one proposal per node keeps the EpiModel HIV
model's networks at their fit at 100k, 500k and 1M nodes.

**When to use it:** for large populations, and whenever the number of proposals should not depend on the
size. The question is which c: section 3 measures it.

```rust
let per_node = Control { stop: StopControl::PerNode(1.0), ..Control::default() };
```

```r
stergm_control(per_node = 1)
```

### A fixed number: `StopControl::Fixed(k)`

**What it does:** k proposals per step, whatever the size. **When to use it:** tests and benchmarks, or a
population that does not change.

### Which chain the rule stops

| `Mode` | the chain the rule stops |
|---|---|
| `Chain` | tergm's chain, over formation and persistence |
| `Separable` | the formation chain over y₀'s non-edges (persistence is drawn exactly); none if every formation term is dyad-independent (formation is drawn exactly too) |
| `Exact(_)` | none: the network is drawn afresh |

The separable step needs fewer proposals than tergm's chain: it spends none on y₀'s edges, and persistence is
exact. On the main network above, 0.5 per node is enough for it.

## 3. Measuring c: the calibration

How many proposals a step needs depends on the model: its density, its degree terms, how fast its edges turn
over. Per node, it is about the same at every size. So it can be measured once per model, from its network at
equilibrium, and used at every step.

### Running it

Compile the model on its fit's network, in the mode the simulation will use, then calibrate it:

```rust
use ergmkit::{Calibration, Control, Rng, StopControl};

// `model`: a CompiledStergm on the fit's network
let report = model.calibrate(&Calibration::default(), &mut Rng::seed_from(1))?;
if let Some(c) = report.per_node {
    model.set_control(Control { stop: StopControl::PerNode(c), ..model.control() })?;
}
```

```r
model <- compile_stergm(el, n, formation, persistence, coef_form, coef_pers, attrs,
                        control = stergm_control(separable = TRUE))
cal <- calibrate_proposals(model)
cal
compiled_set_control(model, stergm_control(per_node = cal$per_node, separable = TRUE))
```

The model itself does not change: every step of the calibration runs on a copy of its network.

### What it does

1. **The reference:** `replicates` independent steps from the model's network, each with `reference`
   proposals per node (16 by default).
2. **The candidates:** the same with each number of the `ladder` (1/8 to 4 by default, doubling).
3. **Flows.** Each step is summarized by its flows:
   - `formation: <statistic>`: the formations a formation statistic counts, its change from y₀ to y₀ ∪ y₁.
     `formation: edges` is the number of edges formed, `formation: nodematch.age.grp.1` the number formed
     within age group 1, `formation: concurrent` the nodes that became concurrent;
   - `dissolution: <statistic>`: the dissolutions a persistence statistic counts, its change from y₀ ∩ y₁ to
     y₀. Without a persistence model, the formation statistics count them: a duration-1 network must turn
     over too.

   These are what the step's distribution is made of, since tergm evaluates formation on y₀ ∪ y₁ and
   persistence on y₀ ∩ y₁. A chain stopped too early forms and dissolves too little.
4. **Equivalence tests.** For each candidate and each flow, two one-sided tests (TOST): the candidate is
   equivalent if the (1 − 2α) confidence interval of the difference of the means lies within ± `margin` × the
   reference's mean.
5. **Which flows count.** A flow is tested only if the replicates can resolve it: its mean is not 0, and the
   interval of a candidate as good as the reference would take at most a third of the margin on each side.
   Such a candidate then fails the flow by chance with probability about 0.1%, so tens of tested flows
   rarely move the decision. Rare flows (a small age group's formations) are reported, with the replicates
   they would need (`needed`), but left out of the decision.
6. **The decision.** The threshold is the smallest candidate that passes on every tested flow, even if one
   above it does not. The TOST bounds the chance that a candidate too small passes (at most `alpha` for a
   flow it shortens). A candidate large enough, on the other hand, can fail by chance: the more flows are
   tested, the more likely, and every candidate shares the reference's own sampling error. Since more
   proposals never take a step further from its distribution, a failure above a pass means the replicates
   are few, not that the passing candidate is short. The recommendation is the threshold times `safety` (2
   by default: the next rung up).

### Reading the report

The EpiModel HIV model's main network at 10k nodes, tergm's chain, the defaults, in R:

```
ergmkit calibration: 2 proposals per node (threshold 1, safety factor 2)
2000 steps per candidate against 16 per node; margin 5%, tests at 0.05

The farthest tested flow of each candidate (interval of the difference, relative):
 per_node passes                            flow  lower  upper
    0.125  FALSE  formation: nodematch.age.grp.1 -40.2% -35.8%
    0.250  FALSE  formation: nodematch.age.grp.1 -23.5% -19.0%
    0.500  FALSE  formation: nodematch.age.grp.1  -8.4%  -3.6%
    1.000   TRUE formation: nodefactor.age.grp.1  -4.4%  -0.0%
    2.000   TRUE  formation: nodematch.age.grp.1  -0.5%  +4.3%
    4.000   TRUE              dissolution: edges  -3.4%  +0.1%

Not tested: 22 of 30 flows (too noisy for the margin, or of mean 0); the closest to being tested:
  dissolution: nodematch.age.grp.1 (needs 2,103 replicates)
  formation: nodefactor.deg.casl.1 (needs 2,349 replicates)
  formation: nodematch.role.class.2 (needs 2,597 replicates)
  formation: nodefactor.age.grp.2 (needs 3,191 replicates)
  formation: nodefactor.age.grp.3 (needs 4,319 replicates)
```

- Each row is a candidate and its farthest tested flow. At 0.5 per node, the youngest age group's
  partnerships form 3.6% to 8.4% less often than with the reference, outside the 5% margin. At 1 per node,
  every tested flow is within it.
- The flows that fail first are the fastest ones: the youngest age group turns over the most, so its chain
  needs the most proposals. The total of formations alone would have passed at 0.5.
- The threshold, 1, is what the single-step comparisons above found. With the safety factor, the
  recommendation is 2.
- 8 of the 30 flows are tested: the totals (about 10.6 formations and 8.7 dissolutions per step), the
  youngest age group's, race, and casual degree 0. The others are too rare at 10k for 2,000 replicates.

The same on the model's three networks at 10k nodes, from their fits' networks, with the defaults:

| network | mode | threshold | recommendation | time |
|---|---|---:|---:|---:|
| main | tergm's chain | 1 | 2 | 154 s |
| main | separable | 1 | 2 | 138 s |
| casual | tergm's chain | 0.5 | 1 | 194 s |
| casual | separable | 0.25 | 0.5 | 166 s |
| one-off | tergm's chain | none | none | 122 s |

- Casual turns over faster than main, yet needs fewer proposals: what costs proposals is the youngest age
  group's fast and constrained partnerships.
- The separable step needs half of tergm's chain for casual. For main, it gains less: the step's flows are
  equivalent at 0.5 except the youngest age group's formations, 4% short.
- The one-off network has no persistence model: its chain must dissolve almost every edge of y₀ in each step.
  Even at 4 proposals per node its flows are a third short of the reference's, and the reference itself (16
  per node) keeps 6% of y₀'s edges. The calibration rightly gives no number. This network is
  dyad-independent, so it is better drawn exactly.

In Rust, the same is in the `CalibrationReport`: `flows` (each flow's name, the reference's mean and standard
deviation, whether it is tested, the replicates it needs), `rungs` (per candidate: the means, the intervals
relative to the reference's mean, which flows are equivalent, whether it passes), `threshold` and `per_node`.
In R, `cal$flows`, `cal$rungs` (one row per candidate and flow) and `cal$candidates`.

### Settings and cost

| setting | default | what |
|---|---|---|
| `ladder` | 1/8, 1/4, 1/2, 1, 2, 4 | the candidates, increasing |
| `reference` | 16 | must have converged: check that the largest candidates pass |
| `replicates` | 2,000 | steps of the reference and of each candidate |
| `margin` | 0.05 | relative to the reference's mean flow |
| `alpha` | 0.05 | level of each one-sided test |
| `safety` | 2 | the recommendation is the threshold times this |

**Cost:** `replicates` × (`reference` + the ladder's sum) proposals per node: 2,000 × 24 × n with the
defaults. The main network above took 2.5 minutes at 10k nodes.

**Replicates.** A flow of mean m per step, with Poisson-like noise, needs about 8 z² / (margin² × m)
replicates to be tested (z = 1.645 at α = 0.05): about 8,700 / m at a 5% margin, 54,000 / m at 2%. The flows
grow with the population, so the replicates needed shrink as it grows, and the cost is about the same at
every size. Calibrate at the fit's size, or at a smaller one with the same dynamics per node.

### When to calibrate again

- **Yes:** for new coefficients (a new fit), a new mode, or a different model.
- **No:** for a different size. Per node, c holds: the EpiModel HIV model's thresholds are the same at 10k
  and 100k, and one proposal per node kept its fit at 1M.

### Limits

- **One starting network:** the model's equilibrium. A simulation drifts from it (aging, arrivals), and the
  safety factor covers small drifts.
- **The reference must have converged.** If the largest candidate fails, the reference may be too short:
  raise `reference`, and extend the ladder. Duration-1 networks without persistence show the extreme case:
  the chain from y₀ must dissolve nearly every edge of y₀, and even 16 proposals per node keep some (see
  below). For them, a dyad-independent model is better drawn exactly (`Mode::Exact`).
- **Rare flows are not tested** unless the replicates resolve them: see `needed`.

## 4. Why not stop on a test inside the step

tergm's rule tests the chain's own increments. A variant can test equivalence instead (TOST), after every
proposal. Both have two problems:
- **optional stopping:** the test watches the path it stops, so it stops where the path happens to look done.
  The increments are anti-correlated (a toggle often undoes an earlier one), and the statistic ends up
  measuring the discord set's level rather than its convergence;
- **scale:** in a large network, the increments of single proposals are tiny compared with their noise, so
  such a test passes after about the same number of proposals at any size.

The calibration moves the test out of the step: independent replicates, a variance estimated from them, a
margin in the units of the flows, and one decision per model.

## 5. Which rule, in short

| network | mode | rule |
|---|---|---|
| parity with tergm | `Chain` | `Tergm` (the default) |
| large populations, with a persistence model | `Chain` | `PerNode(c)`, calibrated |
| a dyad-independent persistence model | `Separable` | `PerNode(c)`, calibrated; none needed if formation is dyad-independent too |
| duration 1, dyad-independent | `Exact` | none |
| duration 1, dyad-dependent | `Chain`, `discordance_fraction` 0 | `PerNode(c)`, large; calibrate and check that the largest candidates pass |
