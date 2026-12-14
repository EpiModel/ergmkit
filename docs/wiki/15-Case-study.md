# Case study: an EpiModel HIV model

**Concept.** Most measurements in this wiki come from one application: the partnership networks of an HIV
epidemic model built on EpiModel. This page describes that model once; the pages that use its numbers link
here.

## The model

EpiModelHIV-p, an HIV transmission model on EpiModel, with three networks fitted by EpiModelHIV-Template
(`R/A-networks/model_*.R`) to target statistics from the ARTnet study. Each is a STERGM fitted with EpiModel's
`netest()`: formation by ergm, persistence from mean partnership durations.

| network | formation | persistence |
|---|---|---|
| main | `edges + nodematch("age.grp", diff = TRUE) + nodefactor("age.grp") + nodematch("race") + nodefactor("race") + nodefactor("deg.casl") + concurrent + degrange(from = 3) + nodematch("role.class", diff = TRUE, levels = c(1, 2))` | `offset(edges) + offset(nodematch("age.grp", diff = TRUE))`, from mean durations by age group |
| casual | as main, with `nodefactor("deg.main")` in place of `nodefactor("deg.casl")` and `degrange(from = 4)` | as main |
| one-off | `edges + nodematch("age.grp") + nodefactor("age.grp") + nodematch("race") + nodefactor("race") + nodefactor("risk.grp") + nodefactor("deg.tot") + nodematch("role.class", diff = TRUE, levels = c(1, 2))` | none: duration 1 |

The fits drop a reference level of each `nodefactor` (`levels = -1`); a spec keeps every level, with
coefficient 0 for the dropped ones. The formulas have not changed since March 2026, before any measurement here.

What makes it a test of the crate:
- **main and casual** have dyad-dependent formation (`concurrent`, `degrange`) and dyad-independent
  persistence: tergm's chain, or the separable step;
- **the one-off network** is dyad-independent, of duration 1, with categorical attributes only: the exact
  draws;
- **the population changes at every step:** arrivals, departures and aging, and `deg.casl`, `deg.main` and
  `deg.tot`, each node's degree in the other networks, follow those networks.

## Where and when

- **Sizes:** 10k nodes, the fits' size, then 100k, 500k and 1M.
- **Dates:** the numbers were recorded in October 2026; the pages' history gives each one's date.
- **Machines:** the step times at 100k and 1M ([Performance](10-Performance.md),
  [The linear predictor in parts](04-Linear-predictor-parts.md)) on one exclusive node of a cluster, an Intel
  Xeon Gold; the calibrations ([Stopping rules](12-Stopping-rules.md)) on one core.

## What it shows, and what it cannot

- **One model.** Another model's numbers can differ: how many proposals per node a step needs, and how much
  faster a sampler is. Calibrate your own model ([Stopping rules](12-Stopping-rules.md)).
- **Not reproducible from this repository.** EpiModelHIV-p and EpiModelHIV-Template are private.
  Reproducible comparisons on synthetic models are planned: with statnet
  ([#67](https://github.com/EpiModel/ergmkit/issues/67)), and benchmarks
  ([#68](https://github.com/EpiModel/ergmkit/issues/68)). The crate's own evidence of correctness is its
  exact-distribution tests ([Reproducibility and tests](08-Reproducibility-and-tests.md)).
- **Whole simulations,** their run times and how the samplers change the epidemic, are documented with the R
  package ([ergmkit-R](https://github.com/EpiModel/ergmkit-R), `docs/`).

## Where its numbers appear

| page | what |
|---|---|
| [The linear predictor in parts](04-Linear-predictor-parts.md) | step times with and without the parts, at 100k |
| [The time step](05-Time-step.md) | tergm's rule's proposals per node by size; the separable step validated one step at a time |
| [Exact draws](06-Exact-draws.md) | the two exact draws' times on the one-off network, at 100k |
| [Extending](09-Extending.md#a-cross-sectional-draw) | cross-sectional draws against ergm's, at 10k |
| [Performance](10-Performance.md) | step times at 100k and 1M |
| [Stopping rules](12-Stopping-rules.md) | the shortfall of steps stopped early; calibrations at 10k and 100k |
| [Choosing a sampler](13-Choosing-a-sampler.md) | thresholds per sampler, step times at 1M, the edges a one-off step keeps |
