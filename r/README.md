# ergmkit (R)

R package for the Rust crate [ergmkit](../README.md), its statnet side: tergm's STERGM time step and exact
draws from dyad-independent ERGMs, from ergm formulas and fits, with the engine's speed.

- **Formulas and fits become model specs** (`ergm_spec()`, `from_ergm()`). A spec is the
  language-agnostic description the engine builds its model from: the terms, every level kept, and each
  attribute's levels in code order. It is JSON (`spec_json()`, `read_spec()`), the same in every binding.
- **Coefficients map by name** (`spec_coefs()`): ergm's names, `offset()` stripped; the levels a fit dropped
  get 0.
- **Simulation on edgelists** (`simulate_stergm()`, `simulate_exact()`, `change_stats()`). Nothing is kept
  between calls; the engine's random numbers are seeded from R's, so `set.seed()` makes runs reproducible.

```sh
R CMD INSTALL r        # from the ergmkit repository: needs cargo (rustc >= 1.85)
```

Install from the directory, not from a tarball: the package's Rust crate reaches the engine by a relative
path (`../../..`). `CARGO_BUILD_JOBS` sets cargo's jobs (1 by default).

## Example

```r
library(ergmkit)
n <- 1000
attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), age = runif(n, 18, 65))

form <- ergm_spec(~ edges + nodematch("race") + nodefactor("race") + absdiff("age") + concurrent, attrs)
pers <- ergm_spec(~ edges, attrs)
form$names
#> "edges" "nodematch.race" "nodefactor.race.B" "nodefactor.race.H" "nodefactor.race.W" "absdiff.age" "concurrent"

coef_form <- spec_coefs(form, c(edges = -10, nodematch.race = 0.5, nodefactor.race.H = 0.2, absdiff.age = -0.05,
                                concurrent = -0.5))
el <- NULL
for (week in 1:52) el <- simulate_stergm(el, n, form, pers, coef_form, coef_pers = log(25), attrs = attrs)
nrow(el)
```

## Simulators built on it

The package stops at statnet and the engine: specs from formulas and fits, and simulations that take and
return edgelists. A simulator that steps networks as part of a larger model calls these functions with its own
state; for EpiModel, that layer lives outside this package (epimodel-libergm's `R/epimodel/ergmkit.R`, meant
to move into EpiModel). For a caller that maps a fit's coefficients at every step (they change, their names
do not), `spec_coef_index()` gives the positions once.

## What is supported

| | |
|---|---|
| terms | `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`, `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)`, `isolates`, in `offset()` or not |
| attributes | named by a string, or a formula of one variable (`~race`) |
| level selections | `levels`, `levels2`, `base`: the spec keeps every level; the statistics a fit dropped get 0 |
| constraints | `blocks(attr, levels, levels2)`, as structural zeros. In a STERGM step they are -Inf terms, so blocked dyads are proposed and rejected, where tergm's proposal skips them: the same target, other dynamics within a step |
| networks | undirected, not bipartite |

Anything else is an error that names the term, argument or constraint.

## Checks

- `tests/testthat`: names and change statistics equal ergm's for every term; coefficients by name, ergm fits;
  exact draws on target, by thinning and by types; blocks; reproducible STERGM steps; input errors.
- epimodel-libergm's `R/experiments/ergmkit-r-parity.R`: EpiModelHIV-p's three fits, compiled from their
  formulas by this package, give the same chains draw for draw as libergmrs's hand-written models (steps and
  exact draws).
