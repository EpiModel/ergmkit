# The linear predictor in parts

*Internals: nothing on this page is public. A user sees its effect, the speed of a step and what a compiled
model fixes. [Code walkthrough](11-Code-walkthrough.md) shows where it runs.*

**Concept.** For the dyad-independent terms, a toggle's linear predictor depends only on the two nodes'
attributes. Its parts can therefore be computed once, before the chain runs:

`η(i, j) = c + aᵢ + aⱼ + T[τᵢ, τⱼ] + r(i, j; y)`

| part | terms | stored as |
|---|---|---|
| `c`, a constant | `edges` | one number |
| `a`, a value per node | `nodefactor`, `nodecov` | one `f64` per node |
| `T`, a value per pair of node types | `nodematch`, `nodemix` (a node's type: its codes of the attributes these terms read, in mixed radix) | one `u16` type per node, a `types × types` table |
| `r`, the remainder, evaluated per toggle | degree terms, `absdiff` | — |

A toggle then costs two node values, two types and a table cell, plus the remainder's change statistics,
instead of every term's.

## `EtaDecomposition` and `EtaParts`

- **An `EtaDecomposition`** says which part each term goes to (`Part::{Constant, Nodal, Table, Residual}`),
  and which attributes make up the node types (`TableAttribute`: name, levels).
  - The part follows from the term's shape (`Split::{Constant, Nodal, Dyadic}`, the term's alone): a dyadic
    term goes to the table if it is categorical, to the remainder if not. The words are defined in
    [Concepts](1-Concepts.md#terminology-a-terms-shape-and-its-part).
  - It depends on the model and on which coefficients are −∞, not on the population. The tests make it from a
    spec alone (`ModelSpec::eta_decomposition`, test-only).
  - A table stops at `MAX_TYPES` (1,024) types; beyond, its terms go to the remainder.
  - A numeric nodal term with a −∞ coefficient goes to the remainder, since −∞ × 0 would be NaN.
  - `EtaDecomposition::residual` puts every term in the remainder: the per-term predictor, the tests'
    reference.
- **`EtaParts`** are a decomposition's values for a population and coefficients:
  `EtaParts::new(model, attributes, coefs)`.
  - Building them costs O(n × nodal terms) plus O(types² × table terms): about 1–2 ms at 100k nodes, with the
    attribute table and the network.
  - The constant and the table come from the terms' own change statistics, at the dyad of a `NodePair`
    (*src/compile/pair.rs*): two nodes without edges, taking the codes of each pair of types. A term has one
    formula, the one the chains use.
  - `EtaParts::with_decomposition` builds them for another decomposition, such as
    `EtaDecomposition::residual` (test-only).
- **`StergmEtaParts`** holds the formation and persistence parts of a `StergmModel`.

## Built once, kept

A `CompiledStergm` builds its parts once (`StergmEtaParts::new`) and updates them in place:
- new coefficients recompute only the parts that use them (the edges correction touches `c` alone:
  `EtaParts::set_coefs`);
- changed attributes recompute the changed nodes' `a` and `τ`, in the parts that read the attribute
  (`EtaParts::refresh`);
- departures and arrivals renumber the nodes and compute the new ones (`EtaParts::renumber`).

What a compiled model fixes: its terms, its attributes and their levels, and which coefficients are −∞.

**The chains are those of the per-term predictor.** The parts sum in a different order, so they could in
principle differ in the last bit. When the step moved to parts, the recorded chains (`src/tests/golden.rs`) did
not change; `src/tests/compiled.rs` and `src/tests/parts.rs` compare the two, through coefficient, attribute and
population changes.

**Measured** on an EpiModel HIV model's networks at 100k nodes (one exclusive node, 20 rounds), per step with
everything included, when the crate still had a per-call path, and before `replace_population` (the kept
model was updated node by node):

| network | per-term (before) | parts, built per call | kept |
|---|---:|---:|---:|
| main | 5.12 ms | 4.41 (−14%) | 4.68 (−9%) |
| casual | 7.10 | 6.78 (−5%) | 6.38 (−10%) |
| one-off | 15.22 | 9.98 (−34%) | 9.53 (−37%) |

Most of the gain came from the parts themselves. What keeping adds is all that does not depend on the nodes:
the model, `c`, `T` and the draw by types' hazards are built once, not at every call, and only the nodes'
parts follow the population. That, and one path to test, is why only the compiled model remains.

The same parts serve the exact draw by thinning ([Exact draws](6-Exact-draws.md)) and the separable step's
formation and persistence draws ([The time step](5-Time-step.md)).
