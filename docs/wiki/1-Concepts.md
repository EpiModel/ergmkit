# Concepts

What ergmkit's pieces are, without code. Each section ends with the page that explains it technically. The
last two say what each Greek letter of the wiki and the code stands for ([Notation](#notation-the-greek-letters)),
and what the words for the parts of the linear predictor mean
([Terminology](#terminology-a-terms-shape-and-its-part)).

## A network and its nodes

An undirected network without self-loops: nodes 0 to n−1, and edges between pairs of distinct nodes (dyads),
never from a node to itself. Cycles are allowed: A–B, B–C and A–C can all be edges. Nodes carry attributes:
categorical ones (age group, race), given as codes into a list of levels, and numeric ones (age).
→ [Networks and attributes](2-Networks-and-attributes.md)

## ERGMs: statistics and coefficients

An ERGM gives a network y the probability P(y) ∝ exp(θ · g(y)). The statistics g count features of the network
(edges, edges within an age group, nodes with two or more partners), and the coefficients θ weigh them. A
sampler never needs g itself, only how it changes when one dyad is toggled: the **change statistics**. The
**linear predictor** of a toggle, η = θ · Δg, decides whether the sampler accepts it. A coefficient of −∞ is a
**structural zero**: a dyad whose change on that statistic is not 0 can never be an edge.
→ [Terms and models](3-Terms-and-models.md)

## Dyad independence

A term is **dyad-independent** when its change statistics at a dyad depend only on the two nodes' attributes
(edges, nodematch, nodefactor, absdiff), not on the rest of the network (concurrent, degree terms). A model of
such terms makes every dyad an edge independently, with probability logistic(η). Two things follow:
- the network can be drawn exactly, without MCMC (→ [Exact draws](6-Exact-draws.md));
- the dyad-independent part of η can be computed before the chain runs: a constant, a value per node, a table
  over pairs of node types (→ [The linear predictor in parts](4-Linear-predictor-parts.md)).

## STERGMs: one time step

A separable temporal ERGM moves a network y₀ to y₁ in one step, with two models:
- **formation**, on the network y₀ ∪ y₁: which new edges form;
- **persistence**, on y₀ ∩ y₁: which of y₀'s edges survive.

The two parts act on different dyads (non-edges and edges of y₀), so given y₀ they are independent. A network
whose relations last one step (one-off contacts) has only a formation model, simulated on its own.
→ [The time step](5-Time-step.md)

## The within-step chain

tergm draws y₁ by Metropolis–Hastings: from y₀, propose toggles (**discordTNT**: half the time an edge, half the
time any dyad, sometimes a dyad already toggled in the step) and accept each with probability
min(1, exp(η) × proposal ratio). A **stopping rule** decides how many proposals a step makes: tergm's adaptive
rule, a number per node, or a fixed number. How many per node a model needs can be measured once, by a
**calibration** ([Stopping rules](12-Stopping-rules.md)). ergmkit can also draw the two parts separately (the **separable
step**): persistence exactly, formation exactly or by MCMC over y₀'s non-edges alone. A duration-1 network can
instead be drawn afresh at every step (an **exact draw**).
→ [The time step](5-Time-step.md); which to use when: [Choosing a sampler](13-Choosing-a-sampler.md)

## One way in: specs, compiled once

A model is **compiled** once for a simulation: its specs, their coefficients, the nodes' attributes and a
network become a model that keeps its precomputed parts, attributes and network between steps. Between steps
it is updated with what changed (coefficients, some nodes' attributes, departures and arrivals, a new network),
and its **controls** say how it steps: tergm's chain, the separable step or an exact draw, and how many
proposals. This is Stan's layout: a language (the spec), a compiled model, and bindings that only call it. A
one-call simulation is a model compiled, stepped and dropped.
→ [The time step](5-Time-step.md); inside: [The linear predictor in parts](4-Linear-predictor-parts.md),
[Code walkthrough](11-Code-walkthrough.md)

## Models as data

A **model spec** describes a model without data: its attributes and their levels, its terms, its structural
zeros. It is the only way to define a model. Bindings build specs from their own syntax (the R package from
ergm formulas); ergmkit validates them, names their statistics as ergm does, and compiles them.
→ [Specs and bindings](7-Specs-and-bindings.md)

## Reproducible chains

On one platform, the same seed, inputs and versions give the same chain, draw for draw. That lets a refactor
be checked by equality. Across platforms, ergmkit versions and dependency updates, chains are statistically
equivalent, not bit-identical: they sample the same distributions, which statistical tests check.
→ [Reproducibility and tests](8-Reproducibility-and-tests.md)

## What is not there

Estimation (fitting θ), directed and bipartite networks, shared-partner terms (triangles, gwesp), and an MCMC
sampler for static ERGMs with dyad-dependent terms. [Extending](9-Extending.md) says what each would touch.

## Notation: the Greek letters

The wiki and the code keep the usual statistical names. Each stands for:

| letter | in the code | what it is |
|---|---|---|
| θ, theta | `theta`; a model's checked coefficients are `Coefs` | the coefficients, one per statistic, which weigh the statistics |
| Δg | `changes`, `add_change` | a toggle's change statistics: the statistics with the dyad as an edge, minus without it |
| η, eta | `eta` (`Coefs::eta`, `Parts::eta`, `math::eta_from`), `node_eta`, `eta_bound` | the linear predictor of a toggle, θ · Δg: the dyad's log-odds of being an edge, given the rest of the network. Under a dyad-independent model, the dyad is an edge with probability logistic(η) = 1 / (1 + e^−η) |
| μ, mu | `mu`, `mu_ij`, in the thinning draw's docs | a dyad's hazard, ln(1 + e^η). The edge probability is 1 − e^−μ = logistic(η), so a Poisson count of mean μ is nonzero with exactly that probability |
| τ, tau | `types` | a node's type: its codes of the attributes the table terms read, combined into one number |
| α, alpha | `Calibration::alpha`; `alpha` in R's `calibrate_proposals()` | the calibration's significance level, for each one-sided test (0.05 by default) |
| δ, delta | `delta`, in the calibration | the margin in a flow's own units: `margin` times the reference's mean |
| χ², chi2 | `chi2`, in the exact-distribution tests | Pearson's chi-square statistic, which compares many steps' outcomes with their exact distribution |

## Terminology: a term's shape and its part

Two sets of words describe a dyad-independent term's contribution to η. They name different things, which is
why a term can be dyadic and still not go to the table.
- **A term's shape** (`Split` in the code) belongs to the term alone: how its contribution varies over the
  dyads.
- **A term's part** (`Part`) is where a compiled model stores that contribution. It follows from the shape, and
  also from whether the term reads categorical attributes, from its coefficients and from how many node types
  the model has.

| word | in the code | what it is |
|---|---|---|
| constant | `Split::Constant`, `Part::Constant`, `c` | a shape and a part: the same for every dyad (`edges`), stored as one number |
| nodal | `Split::Nodal`, `Part::Nodal`, `a` | a shape and a part: one value per node, a dyad's contribution being the sum of its two nodes' (`nodefactor`, `nodecov`), stored as one number per node |
| dyadic | `Split::Dyadic` | a shape only: a contribution that depends on the two nodes together (`nodematch`, `nodemix`, `absdiff`). A dyadic term goes to the table or to the remainder |
| node type | `types`, τ | a node's codes of the attributes the table's terms read, combined into one number (in mixed radix, the first attribute varying fastest) |
| table | `Part::Table`, `T`, `TableAttr` | the part of the categorical dyadic terms: one value per pair of node types, stored as a types × types table. `TableAttr` lists the attributes that make up the types (name, number of levels), and only those: an attribute read only by `nodefactor` is not in it |
| remainder | `Part::Residual`, `r` | the terms evaluated at each toggle from their change statistics: the dyad-dependent ones (`concurrent`, the degree terms), and those the other parts cannot hold |

A term the other parts cannot hold goes to the remainder:
- a numeric dyadic term (`absdiff`): its values do not come in levels, so they cannot index a table;
- the categorical dyadic terms, when their attributes would make more than 1,024 node types (`MAX_TYPES`);
- a numeric nodal term (`nodecov`) with a coefficient of −∞, since −∞ × 0 would be NaN.

So "dyadic" says how a term's contribution varies, and "table" how it is stored.
→ [The linear predictor in parts](4-Linear-predictor-parts.md)
