# Model specs

**Concept.** A model spec describes a model as data: its attributes and their levels, its terms, its structural
zeros. It is the crate's language, and the only way to define a model. Whoever builds a spec, Rust code or
another language through JSON, leaves the rest to the crate: the statistics, the parts and the draws exist
once, here.

## `ModelSpec`

The format is documented in the [README](../../README.md#the-model-spec-json), with
`examples/spec-example.json` as its reference example. Its parts:
- **attributes** with their levels in code order, explicit, so that every caller codes nodes the same way,
  whatever its own sort order;
- **terms**, each with its own fields only; anything else is an error, not dropped;
- **blocks**: structural zeros, built into the model as a `nodemix` with fixed coefficients, outside the
  spec's statistics. ergm's `blocks()` constraint instead holds a blocked dyad at its current state: the two
  agree when the formation spec has the blocks and no edge is on a blocked pair.

## Statistics and coefficients

A spec's statistics come in the order of its terms, each term's statistics in the order the README's table
gives (a `nodefactor` one per level, a `nodemix` one per pair of levels, and so on). That order is the crate's
contract: a `ModelInput` takes one coefficient per statistic, in that order, and `n_stats()` says how many. The
blocks take none: their coefficients are appended inside. A coefficient of −∞ makes its statistic a structural
zero.

For example, with `race` of levels `B`, `H`, `W` in that order, `edges + nodefactor(race) + nodemix(race)` has
10 statistics, and its coefficient vector reads:

| position | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| term | `edges` | `nodefactor` | | | `nodemix` | | | | | |
| level | | B | H | W | B-B | B-H | H-H | B-W | H-W | W-W |

The crate does not name statistics or read coefficient names. A statistic's name depends on the caller's
language (ergm's `absdiff1e-04.age`, for one, is how R writes the number), so the caller names the statistics
and puts its fit's coefficients in this order, 0 for a level the fit dropped. A calibration's flows are
identified the same way, by their direction and the position of their statistic
([Stopping rules](12-Stopping-rules.md#reading-the-report)).

Beside that contract, the spec gives:
- `validate()`;
- the spec's change statistics for some dyads of a network (`change_stats(n_nodes, columns, edges, dyads)`),
  to check a term against another implementation, ergm's `summary()` for instance;
- the compiled model: [`CompiledStergm::new`](05-Time-step.md) takes the specs, their coefficients and the
  attributes by name.

## As data

With the `serde` feature a spec is JSON. Reading one checks its format only (the fields, each term's own
arguments); the model is validated when the spec is used. The same feature makes the `Control` and the
calibration's settings data, and writes a calibration's report, so a run can be saved with how it was made:

```json
{"stop": {"per_node": 2.0}, "discordance_fraction": 0.5, "sampler": {"exact": "types"}}
```

`sampler` is `"chain"`, `"separable"` or `{"exact": "thinning" | "types"}`; `stop` is `{"tergm": {...}}`,
`{"per_node": c}` or `{"fixed": k}`. A field left out takes its default, an unknown one is an error, and the
values are checked when the control is given to a model (`new`, `set_control`).

The enums that may grow (`TermSpec`, `Sampler`, `Draw`, `StopControl`, `Error`) are non-exhaustive: a `match`
on one needs a wildcard arm.

## Other languages

Any language with a foreign-function interface can call the crate: it builds specs (JSON) from its own syntax,
codes its attribute values with the spec's levels, passes one coefficient per statistic in the spec's order,
and calls `CompiledStergm` and its methods, the whole surface. The coding of raw values and the statistics'
names belong to that caller, since value types and the spelling of names are language specific. The
statistics, parts and draws do not, and should never be re-implemented there.

## Why the crate computes everything

A caller could in principle compute the parts of η itself (one gather of coefficients by code per nodal term).
The crate keeps that inside, and takes no externally computed parts:
- the gathers over n-long columns cost nothing in Rust, and may allocate in the caller's language;
- ergm's level rules (`levels =`, `diff =`, `nodemix`'s pairs), −∞ handling and the type coding then exist
  once;
- the crate checks every input against the spec; it could not check externally computed values, only their
  shape.
