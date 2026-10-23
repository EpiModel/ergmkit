# The linear predictor in parts

**Concept.** For the dyad-independent terms, a toggle's linear predictor depends only on the two nodes'
attributes. Its parts can therefore be computed once, before the chain runs:

`η(i, j) = c + aᵢ + aⱼ + T[τᵢ, τⱼ] + r(i, j; y)`

| part | terms | stored as |
|---|---|---|
| `c`, a constant | `edges` | one number |
| `a`, a value per node | `nodefactor`, `nodecov` | one `f64` per node |
| `T`, a value per pair of node types | `nodematch`, `nodemix` (a node's type: its codes of the attributes these terms read, in mixed radix) | one `u16` type per node, a `types × types` table |
| `r`, the remainder, evaluated per toggle | degree terms, `absdiff`, custom terms | — |

A toggle then costs two node values, two types and a table cell, plus the remainder's change statistics,
instead of every term's.

## `Plan` and `Parts`

- **A `Plan`** says which part each term goes to (`Part::{Constant, Nodal, Table, Residual}`), and which
  attributes make up the node types (`TableAttr`: name, levels).
  - It depends on the model and on which coefficients are −∞, not on the population. `ModelSpec::plan` makes
    it from a spec alone, and it serializes to JSON.
  - A table stops at `MAX_TYPES` (1,024) types; beyond, its terms go to the remainder.
  - A numeric nodal term with a −∞ coefficient goes to the remainder, since −∞ × 0 would be NaN.
  - `Plan::residual` puts every term in the remainder: the per-term predictor, the tests' reference.
- **`Parts`** are a plan's values for a population and coefficients: `Parts::new(model, attrs, coefs)`.
  - Building them costs O(n × nodal terms) plus O(types² × table terms): about 1–2 ms at 100k nodes, with the
    attribute table and the network.
  - `Parts::from_values` takes parts computed elsewhere, checked against the plan's shape: lengths, type
    ranges, no NaN or +∞. Whether the values are right is the caller's responsibility.
- **`StergmParts`** holds the formation and persistence parts of a `StergmModel`.

## Stateless or kept

- **Stateless:** `DynNet::step` builds the parts at every call; `DynNet::step_parts` takes them prebuilt.
  Nothing outlives the call.
- **Kept:** a `CompiledStergm` owns its parts and updates them in place:
  - new coefficients recompute only the parts that use them (the edges correction touches `c` alone);
  - changed attributes recompute the changed nodes' `a` and `τ`;
  - departures and arrivals renumber the nodes and compute the new ones.

  What a compiled model fixes: its terms, its attributes and their levels, and which coefficients are −∞.

**The chains are those of the per-term predictor.** The parts sum in a different order, so they could in
principle differ in the last bit. When the stateless step moved to parts, the recorded chains
(`tests/golden.rs`) did not change; `tests/compiled.rs` and `tests/parts.rs` compare the two.

**Measured** on an EpiModel HIV model's networks at 100k nodes (one exclusive node, 20 rounds), per step with
everything included:

| network | per-term (before) | parts, built per call | kept |
|---|---:|---:|---:|
| main | 5.12 ms | 4.41 (−14%) | 4.68 (−9%) |
| casual | 7.10 | 6.78 (−5%) | 6.38 (−10%) |
| one-off | 15.22 | 9.98 (−34%) | 9.53 (−37%) |

Most of the gain needs no kept state. What keeping adds is that a binding need not re-send and re-code the
attributes at every call; in R that also avoids allocations and garbage collection.

The same parts serve the exact draw by thinning ([Exact draws](6-Exact-draws.md)) and the separable step's
persistence draw ([The time step](5-Time-step.md)).
