# Specs and bindings

**Concept.** A model spec describes a model as data: its attributes and their levels, its terms, its structural
zeros. It is the crate's language, and the only way to define a model. A binding builds specs from its own
syntax and leaves the rest to the crate, so no binding re-implements what a model is.

## `ModelSpec`

The format is documented in the [README](../../README.md#the-model-spec-json), with
`examples/spec-example.json` as its reference example. Its parts:
- **attributes** with their levels in code order, explicit, so every language codes nodes the same way (R's
  string sort depends on the locale, Python's does not);
- **terms**, each with its own fields only; anything else is an error, not dropped;
- **blocks**: `blocks()` constraints as structural zeros, built into the model as a `nodemix` with fixed
  coefficients, outside the spec's statistics.

The crate gives what bindings would otherwise each write:
- `validate()`;
- ergm's statistic names (`names()`, `n_stats()`);
- a fit's coefficients mapped by name (`coef_index`, `coefs_by_name`): a level the fit dropped gets 0, and a
  name that matches no statistic, several, or comes twice is `Error::CoefNames`;
- the spec's change statistics for some dyads of a network (`change_stats(n_nodes, columns, edges, dyads)`),
  to check a binding's terms against another implementation;
- the compiled model: [`CompiledStergm::new`](5-Time-step.md) takes the specs, their coefficients (one per
  statistic of the spec; the blocks' are appended inside) and the attributes by name.

With the `serde` feature a spec is JSON. Reading one checks its format only (the fields, each term's own
arguments); the model is validated when the spec is used. The same feature makes the `Control` and the
calibration's settings data, and writes a calibration's report, so a binding can save how a run was made:

```json
{"stop": {"per_node": 2.0}, "discordance_fraction": 0.5, "sampler": {"exact": "types"}}
```

`sampler` is `"chain"`, `"separable"` or `{"exact": "thinning" | "types"}`; `stop` is `{"tergm": {...}}`,
`{"per_node": c}` or `{"fixed": k}`. A field left out takes its default, an unknown one is an error, and the
values are checked when the control is given to a model (`new`, `set_control`).

The enums that may grow (`TermSpec`, `Sampler`, `Draw`, `StopControl`, `Error`) are non-exhaustive: a binding's
`match` on one needs a wildcard arm.

## Bindings

**R (the package ergmkit, repository ergmkit-R)** carries the crate as a git subtree and stays on the statnet
side:
- it parses ergm formulas into specs (`ergm_spec`) and maps fits;
- it compiles a model behind an external pointer (`compile_stergm`) and steps it (`compiled_step`), with
  `stergm_control(per_node =, separable =)`; between steps, `compiled_sync` passes the population and network
  now and the crate updates what changed. The pointer is invalid after `saveRDS()`, so callers compile again;
- its one-call simulations (`simulate_stergm`, `simulate_exact`) compile a model, step it and drop it.

Attributes go to Rust as R vectors, with each categorical attribute's levels; they are numbers, as the crate
takes (integers, doubles, logicals as 0 and 1; strings and factors are refused), coded there by value, so no
call allocates codes in R. Simulators built on it, such as EpiModel's network step, live outside the package.

**Other languages.** Python (PyO3) or Julia (a C ABI) would take specs as JSON and call the same Rust code:
`CompiledStergm` and its methods are the whole surface. The coding of raw values belongs in each binding, since value types are language
specific. The statistics, names, parts and draws do not, and should never be re-implemented there.

## Why the crate computes everything

A binding could in principle compute the parts of η itself (`a <- coef[codes + 1]` per nodal term, in R). The
crate keeps that inside, and takes no externally computed parts:
- the gathers over n-long columns cost nothing in Rust and allocate in R;
- ergm's level rules (`levels =`, `diff =`, `nodemix`'s pairs), −∞ handling and the type coding then exist
  once;
- the crate checks every input against the spec; it could not check externally computed values, only their
  shape.
