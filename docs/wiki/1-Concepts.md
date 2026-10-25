# Concepts

What ergmkit's pieces are, without code. Each section ends with the page that explains it technically.

## A network and its nodes

An undirected network without self-loops: nodes 0 to n−1, and edges between pairs of distinct nodes (dyads),
never from a node to itself. Cycles are allowed: A–B, B–C and A–C can all be edges. Nodes carry attributes:
categorical ones (age group, race), given as codes into a list of levels, and numeric ones (age).
→ [Networks and attributes](2-Networks-and-attributes.md)

## ERGMs: statistics and coefficients

An ERGM gives a network y the probability P(y) ∝ exp(θ · g(y)). The statistics g count features of the network
(edges, edges within an age group, nodes with two or more partners), and the coefficients θ weigh them. A
sampler never needs g itself, only how it changes when one dyad is toggled: the **change statistics**. The
**linear predictor** of a toggle, θ · Δg, decides whether the sampler accepts it. A coefficient of −∞ is a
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
rule, or a number per node. ergmkit can also draw the two parts separately (the **separable step**):
persistence exactly, formation exactly or by MCMC over y₀'s non-edges alone.
→ [The time step](5-Time-step.md)

## Stateless or compiled

A **stateless** call takes everything (network, attributes, coefficients) and returns the next network; nothing
is kept, so calls can be repeated, saved and sent elsewhere. A **compiled** model keeps its precomputed parts,
attributes and network between steps, and is updated with what changed (coefficients, some nodes' attributes,
departures and arrivals). Both give the same chains.
→ [The linear predictor in parts](4-Linear-predictor-parts.md), [The time step](5-Time-step.md)

## Models as data

A **model spec** describes a model without data: its attributes and their levels, its terms, its structural
zeros. Bindings build specs from their own syntax (the R package from ergm formulas); ergmkit validates them,
names their statistics as ergm does, and builds the models. A spec's **plan** (which term goes to which part of
η) is data too.
→ [Specs and bindings](7-Specs-and-bindings.md)

## Reproducible chains

The same seed and inputs give the same chain, draw for draw, on every platform and across versions. That
lets changes be checked by equality, on top of statistical tests.
→ [Reproducibility and tests](8-Reproducibility-and-tests.md)

## What is not there

Estimation (fitting θ), directed and bipartite networks, shared-partner terms (triangles, gwesp), and an MCMC
sampler for static ERGMs with dyad-dependent terms. [Extending](9-Extending.md) says what each would touch.
