# Specs and bindings

**Concept.** A model spec describes a model as data: its attributes and their levels, its terms, its structural
zeros. A binding builds specs from its own syntax and leaves the rest to the crate, so no binding re-implements
what a model is.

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
- ergm's statistic names (`names()`);
- a fit's coefficients mapped by name (`coef_index`, `coefs_by_name`): a level the fit dropped gets 0;
- the attribute table and the model (`attributes`, `build`);
- the full coefficient vector with the blocks' (`model_coefs`, `coefs`);
- the [plan](4-Linear-predictor-parts.md) (`plan(values)`).

With the `serde` feature a spec, and a plan, are JSON.

## Bindings

**R (the package ergmkit, repository ergmkit-R)** carries the crate as a git subtree and stays on the statnet
side:
- it parses ergm formulas into specs (`ergm_spec`) and maps fits;
- it simulates on edgelists, stateless (`simulate_stergm`, `simulate_exact`), with `stergm_control(per_node =,
  separable =)`;
- it offers a compiled model behind an external pointer (`compile_stergm`, `compiled_sync`), invalid after
  `saveRDS()`, so callers compile again.

Attributes go to Rust raw, with each categorical attribute's levels; they are coded there as R's `match()`
would (numbers, strings, logicals, factors), so no call allocates codes in R. Simulators built on it, such as
EpiModel's network step, live outside the package.

**Other languages.** Python (PyO3) or Julia (a C ABI) would take specs as JSON and call the same Rust code to
build parts and step. The coding of raw values belongs in each binding, since value types are language
specific. The statistics, names, parts and draws do not, and should never be re-implemented there.

## Converters

A plan says exactly what to compute for c, a, τ and T, so another language could compute the parts itself
(`a <- coef[codes + 1]` per nodal term in R) and hand them to `Parts::from_values`. Rust should still be the
converter:
- the gathers over n-long columns cost nothing in Rust and allocate in R;
- ergm's level rules (`levels =`, `diff =`, `nodemix`'s pairs), −∞ handling and the type coding then exist
  once;
- the engine cannot check externally computed values against the spec, only their shape.
