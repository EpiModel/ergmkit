# Networks and attributes

**Concept.** An undirected network without self-loops (no edge from a node to itself) on nodes `0..n`, and the
node attributes the terms read: categorical ones as codes into a list of levels, numeric ones as numbers.

## `Network` and `Dyad`

A user sees a compiled model's network read-only: `n_nodes`, `n_edges`, `edges` (in storage order),
`degrees` and `contains`. Edges go in as `Dyad`s (an unordered pair of distinct nodes, `Dyad::new(i, j)` in
either order, stored with the smaller id first: `low()`, `high()`, `nodes()`). They are checked when a model is
compiled or rebuilt: a node outside the population is `Error::InvalidNode`, a self-loop `Error::SelfLoop` (a
debug build's `Dyad::new` panics on one first), an edge given twice `Error::DuplicateEdge`.

Inside:
- **An edge array plus an index.** The edges sit in an array, so a uniform random edge is one random index.
  An open-addressing index (linear probing, murmur3's finalizer as the hash) maps a dyad to its position.
- **Removal swaps the last edge into the hole.** The array's order, and so every random edge pick, follows from
  the network's history alone. This is one of the things that make chains reproducible
  ([Reproducibility](8-Reproducibility-and-tests.md)).
- **Degrees on request** (`track_degrees`, internal): the degree terms need them at every toggle.

Inside the time step, the crate also keeps two `Degrees` (crate-internal). They are not networks: each is one
degree per node, of y ∪ y₀ and of y ∩ y₀, whose edges are never stored. Those follow from y and the discord set,
and the supported change statistics need only the degrees
([Data structures](14-Data-structures.md#a-steps-state-dynamicnetwork)).

## Attributes: columns by name

A user gives the nodes' attributes as **`Columns`**, a list of `(name, AttributeColumn)`:
`AttributeColumn::Codes`, one `u32` per node into the spec's levels, for a categorical attribute;
`AttributeColumn::Values`, one finite `f64` per node, for a numeric one. Every attribute the specs read must
be there (`Error::MissingAttribute`), once (`Error::DuplicateAttribute`), of its kind
(`Error::AttributeKind`), and only those (`Error::UnknownAttribute`); lengths, code ranges and finiteness are
checked (`AttributeLength`, `CodeOutOfRange`, `NonFiniteValue`). An attribute that both the formation and
persistence specs read must be the same in both. Between steps a compiled model takes new codes (`set_codes`,
every node; `update_codes`, some nodes) and values (`set_values`), and the arrivals' columns (`add_nodes`,
`rebuild`; none without arrivals), all by name, or a whole new population (`replace_population`). `set_codes`
and `set_values` update only what changed, so a binding can pass every column at every step.

**Inside, `Attributes`** is a table of columns, one row per node:
- **categorical columns:** a name, a number of levels, one `u32` code per node (0 to levels − 1);
- **numeric columns:** a name, one finite `f64` per node.

**Checked once, used freely.** `insert_categorical`, `insert_numeric`, `set_codes`, `set_codes_at` and `push_nodes`
check lengths, code ranges and finiteness. They hand back handles (`Categorical`, `Numeric`) that terms keep. A
term then reads `codes(id)` or `values(id)` without checks.

**The population can change.** `subset(nodes)` keeps some nodes (departures); `push_nodes` appends new ones
(arrivals, with their codes and values). `with_nodes` builds a table with the same columns for the two nodes of
a `NodePair`, on which the parts and the draw by types evaluate their terms for given attributes.

## Choices

- **Codes are `u32`, values `f64`.** Narrower storage was measured at 100k nodes (2026-10-22), as `u8`/`u16`
  codes, per-attribute widths, node-major rows and `f32` values. The best variant saved 4–11% of a step, but
  steps were a small part of an epidemic simulation, so none was adopted ([Performance](10-Performance.md)).
  `f32` for floats was rejected separately (ergmkit #3): no speed gain, and the chains would leave the `f64`
  ones after a few hundred steps.
- **Levels are positions, not values.** A binding maps its values to codes with the levels in the spec
  ([Specs and bindings](7-Specs-and-bindings.md)), so every language codes nodes the same way.
