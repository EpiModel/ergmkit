# Code walkthrough

**Concept.** What happens in the code when a model is compiled, stepped and changed between steps, call by
call. The public API is the spec and the compiled model (`src/spec.rs`, `src/compiled.rs`); everything they
call is crate-private: `src/compile/` holds what a model is made of, `src/engine/` the algorithms that run on
it. Paths are relative to the crate; the R side is in the R package ergmkit (repository ergmkit-R).
[Data structures](14-Data-structures.md) draws what these calls build.

The example: an EpiModel-like main network, `~ edges + nodematch("age.grp", diff = TRUE) +
nodefactor("race") + concurrent` for formation and `~ edges` for persistence, compiled from R, stepped once a
week.

## 1. Compiling a model

### From R to Rust

- `ergm_spec(formula, attrs)` in *R/spec.R* (R package)
  - parses the formula's terms (`compile_term()`) into a spec list: the terms, every level kept, and each
    attribute's levels (its sorted unique values, as ergm takes them);
  - `spec$json` is the same spec as JSON, `spec$values` the levels as R values.
- `compile_stergm(el, n, formation, persistence, coef_form, coef_pers, attrs, control, ids)` in *R/compiled.R*
  - `spec_attrs(spec, attrs)` in *R/simulate.R*: for each attribute of a spec, in the spec's order, its raw R
    vector and its levels;
  - `.Call(wrap__rs_compile, ...)`: the edgelist, both specs as JSON, their coefficients, raw attributes and
    levels, the control vector, the nodes' ids.
- `rs_compile` in *src/rust/src/lib.rs* (R package)
  - `control(v)`: the 7-number control vector becomes a `Control`: `per_node` 0 means `StopControl::Tergm`,
    otherwise `StopControl::PerNode`; the last number, 0–3, becomes `Sampler::Chain`, `Separable`,
    `Exact(Draw::Thinning)`, `Exact(Draw::Types)`;
  - `parse(json)`: serde reads the JSON into a `ModelSpec` (`TermSpec` goes through `RawTerm`, which refuses
    unknown fields), then `ModelSpec::validate`;
  - `columns(spec, attrs, levels)`: per attribute, `spec_levels` builds a `Levels` encoder from the R levels,
    and `column` codes the raw values as R's `match()` would (`Levels::encode`: numbers, strings, logicals,
    factors) into an `AttributeColumn::Codes`, or reads a numeric one into `AttributeColumn::Values`. The
    result is `Columns`: `(name, column)` pairs. The persistence spec's columns are added unless the formation
    spec already has them;
  - `edges(n, tails, heads)`: 1-based pairs become `Dyad`s, checked for range, self-loops and duplicates, so
    errors name R's ids;
  - `CompiledStergm::new(...)`, kept behind an `ExternalPtr` with the ids and the attributes' levels (for
    later syncs).

Everything after this point is the crate.

### `CompiledStergm::new` in *src/compiled.rs*

`new(formation, persistence, n_nodes, columns, edges, control)`, with `formation` a `ModelInput` (a `&ModelSpec` and its `&[f64]` coefficients):

1. `spec::attribute_table(&specs, n_nodes, columns)` in *src/spec.rs*
   - validates each spec;
   - lists the attributes the specs declare, in order of first appearance; an attribute in both specs must be
     the same;
   - matches the columns by name (`spec::GivenColumns`, which the arrivals of `add_nodes` and `rebuild` go
     through too): a missing one is `Error::MissingAttribute`, an extra one `Error::UnknownAttribute`, one given
     twice `Error::DuplicateAttribute`, a column of the wrong kind `Error::AttributeKind`;
   - fills an `Attributes` table (*src/compile/attributes.rs*): `insert_categorical` (name, number of levels,
     codes, checked against the levels) and `insert_numeric` (finite values).
2. `ModelSpec::build(&attributes)` in *src/spec.rs*, for each spec
   - one `AnyTerm` per `TermSpec`: `TermSpec::NodeMatch { diff: true }` becomes `NodeMatch::diff(age)`,
     `Concurrent` becomes `DegRange::concurrent()`, and so on (*src/compile/term/*);
   - then one `NodeMix` per block;
   - into a `Model` (*src/compile/model.rs*): the terms, and the range of each term's statistics.
3. The coefficients
   - `ModelSpec::model_coefs(values)`: one per statistic of the spec, checked for length, then the blocks'
     (−∞ on the blocked pairs, 0 elsewhere) appended;
   - `StergmModel::coefs` → `Coefs::new`: one per statistic of the model, no NaN or +∞.
4. The network
   - `Network::checked(n_nodes, edges)` in *src/network/mod.rs*: ids in range (`Error::InvalidNode`), no
     self-loop (`Error::SelfLoop`), no edge twice (`Error::DuplicateEdge`);
   - `DynamicNetwork::of(network)` in *src/engine/mod.rs*: y (the checked network, then `track_degrees`), an
     empty discord set, and two `Degrees` (one degree per node, no edges): those of y ∪ y₀ and y ∩ y₀, both
     equal to y's between steps.
5. The parts: `StergmEtaParts::new(&model, &coefs, &attributes)` in *src/compile/parts.rs*, one
   `EtaParts` per model
   - `EtaDecomposition::new(model, attributes, coefs)`: each term's `split()` says where it goes:

     | term | `split()` | part |
     |---|---|---|
     | `edges` | `Constant` | `c` |
     | `nodefactor`, `nodecov` | `Nodal` | `a`, one value per node (a numeric one at −∞ goes to the remainder) |
     | `nodematch`, `nodemix` | `Dyadic`, categorical | `T`, a table over node types |
     | `absdiff` | `Dyadic`, numeric | remainder |
     | `concurrent`, `degrange`, `isolates` | `None` | remainder |

     The table's attributes are those the table terms read; a node's type is its codes of them in mixed radix
     (the first attribute varies fastest). Beyond `MAX_TYPES` (1,024) types, the table terms go to the
     remainder.
   - `EtaParts::with_decomposition`: `compute_constant` and `compute_table`, by `pair_eta` at the dyad of a
     `NodePair` (*src/compile/pair.rs*: two nodes without edges): the constant terms with every code 0, then
     the table terms for every pair of types, the two nodes taking their codes
     (`EtaDecomposition::codes_of_type`); `all_nodal` (`add_node_etas`, term by term), `all_types`.
6. `check_control(&model, control)`
   - `DiscordTnt::new(discordance_fraction)` in *src/engine/proposal.rs*: in [0, 1);
   - `Stop::new(control.stop)` in *src/engine/stop.rs*: `TergmStop::new` checks tergm's controls and finds,
     once, by bisection, the z below which Pr(Z > z) > pval; `PerNode` and `Fixed` become a count;
   - the sampler against the model: `engine::can_step_separably` (a dyad-independent persistence model),
     `engine::can_draw` (no persistence; dyad-independent; for `Draw::Types`, categorical only).
7. The model keeps the specs (to map coefficients later), the `StergmModel`, the parts, the attributes, the
   `DynamicNetwork`, the control, the proposal, the `Stop`, and an empty `DrawCache`.

## 2. A step

`compiled_step(model, nsteps, seed)` in *R/compiled.R* → `rs_compiled_step` in *src/rust/src/lib.rs*:
`rng(seed)` makes a `Xoshiro256StarStar` (`rand_xoshiro`'s, a dependency of the binding: ergmkit takes any
`rand::Rng`), `CompiledStergm::step(&mut rng)` runs once per step, and `edgelist` returns the network sorted and
1-based, with the proposal counts. `CompiledStergm::step` dispatches on `control.sampler`.

### `Sampler::Chain`: tergm's chain

- `DynamicNetwork::step_chain(model, parts, attributes, proposal, stop, rng)` in *src/engine/mod.rs*
  - `PartsScorer::new` in *src/engine/scorer.rs*: the models, the parts, the attributes, and `changes`, a
    vector for the remainder's change statistics;
  - `chain(scorer, proposal, stop, rng)`:
    - `Stop::start(n_nodes)`: resets tergm's sums, or fixes the count (`PerNode`: round(c × n), at least 1);
    - then, until the rule says stop:
      1. `DiscordTnt::propose(dynamic_network, rng)` in *src/engine/proposal.rs* → a `Toggle { dyad,
         in_network, in_discord, logratio }`. With probability 1 − `discordance_fraction` (always, if nothing
         was toggled yet): TNT, half the time `Network::random_dyad`, half the time `Network::random_edge`;
         otherwise a random dyad of the discord set. `tnt_probs` gives the forward and backward probabilities,
         so `logratio` is the log proposal ratio;
      2. `PartsScorer::score(dynamic_network, toggle)`: a dyad of y₀ (`Toggle::in_y0`) is scored by the
         persistence model on the degrees of y ∩ y₀, any other by the formation model on y ∪ y₀ (on y without
         persistence). `EtaParts::eta` sums `c + a_i + a_j + T[type_i, type_j]`, then each remainder term's
         `add_change` dotted with its coefficients (`math::eta_from`, in statistic order). The score is −η for
         a removal;
      3. accept if `cutoff ≥ 0 || random_bool(exp(cutoff))`, with `cutoff = score + logratio`: a number is
         drawn only when needed;
      4. `DynamicNetwork::toggle`: y, the discord set, and one of the two `Degrees` (y ∩ y₀ for a dyad of y₀,
         y ∪ y₀ otherwise);
      5. `Stop::after(proposal, increment, rng)`, with the change in the discord set's size.
         `TergmStop::after` keeps exponentially weighted sums of the increments (decay 1 − 1/`min_proposals`);
         from `min_proposals` on it tests their mean against 0 (`z() < critical_z`); once that passes at
         proposal s, it runs s × `add` + `random::<bool>()` more proposals, as tergm does, and stops then or
         at `max_proposals`. A count stops at the count.
  - `end_step`: the discord set empties; a dyad formed in the step joins y ∩ y₀, a dyad dissolved leaves
    y ∪ y₀. The three degree vectors are equal again.

The returned count is the number of proposals.

### `Sampler::Separable`

- `DynamicNetwork::step_separable(model, parts, attributes, stop, rng)` in *src/engine/mod.rs*
  1. **Formation.** If `thinning::can_draw(&model.formation)` (every term splits), an exact draw
     (`form_exactly`): `thinning::draw_thinned` into a `Network` kept for that, on the formation parts, and
     each drawn dyad that is not an edge of y₀ is toggled in as formed. Otherwise (`form_by_chain`) the chain
     above with `FormationTnt` in *src/engine/proposal.rs*: half the time a uniform dyad among y₀'s non-edges
     (formed or not), half the time a formed edge, with TNT's ratio on that subspace. The persistence model
     never scores a toggle here. If y₀ has no non-edge, there is nothing to form and no proposal is made.
  2. **Persistence** (`dissolve_exactly`). For each edge of y₀ (an edge of y not in the discord set),
     `EtaParts::eta` of the persistence model gives p = logistic(η); the edge dissolves if `!random_bool(p)`.
     One Bernoulli per edge, in edge order.
  3. `end_step`.

The returned count is the formation chain's (0 for an exact formation draw).

### `Sampler::Exact(draw)`

- `DynamicNetwork::draw_exact(model, parts, attributes, draw, cache, rng)` in *src/engine/mod.rs*, on the
  formation model
  - `Draw::Types` → `draw_dyadindep_cached` in *src/engine/dyadindep.rs*:
    - `Types::of`: nodes grouped by their tuple of every attribute the model reads, types in order of first
      appearance;
    - `DrawCache::prepare`: the hazards of pairs of attribute codes are kept while the coefficients and the
      code space stay the same; a change to a constant term's coefficient (the edges correction) shifts them,
      anything else resets them;
    - per pair of types, the hazard ln(1 + e^η), at the dyad of a `NodePair` whose nodes take the attributes
      of a member of each type (`Types::representative`);
    - one exponential walk over all pairs' dyads: a dyad is an edge when an Exp(1) variable falls in its slot,
      so each pair gets its edges by skips, without visiting the others.
  - `Draw::Thinning` → `thinning::draw_thinned` in *src/engine/thinning.rs*, on the formation parts:
    - the bound B: the table's largest cell plus each remainder term's `eta_bound`;
    - an alias table (`rand_distr`'s `WeightedAliasIndex`) over the nodes, weights exp(a_i);
    - Poisson candidates of rate exp(c + B) W² / 2; each kept with probability ln(1 + e^η) / (exp(c + B) w_i
      w_j).
  - `reset_degrees`: both `Degrees` become the new y's degrees.

The step returns 0 proposals. The cache lives in the compiled model, not in the `DynamicNetwork`, so it
survives `rebuild` and `replace_population`.

## 3. Between steps

A simulation changes the population and the coefficients between steps; each update recomputes only what
changed.

| call | what runs |
|---|---|
| `set_coefs(formation, persistence)` | `ModelSpec::model_coefs`, `StergmModel::coefs`; refused if the −∞ pattern changed; `EtaParts::set_coefs` per model recomputes only the parts whose coefficients moved (`compute_constant`, `compute_table`, `all_nodal`) |
| `set_codes(name, codes)` | `Attributes::set_codes`; the nodes whose code changed; `refresh` → `EtaParts::refresh` on those nodes (their `a` and type), in the parts that read the attribute (`EtaParts::reads`) |
| `update_codes(name, nodes, codes)` | `Attributes::set_codes_at`, then the same refresh on those nodes |
| `set_values(name, values)` | nothing if equal; else `Attributes::insert_numeric` and `EtaParts::refresh_nodal` (every node's `a`; the types read no numeric attribute) |
| `delete_nodes(ids)` | `engine::kept_nodes` (checked ids); `DynamicNetwork::keep_nodes` (y rebuilt from the surviving edges, renumbered, in y's order); `Attributes::subset`; `EtaParts::renumber` |
| `add_nodes(n_new, columns)` | `arrivals`: the columns by name, in the table's order (none needed without arrivals); `Attributes::push_nodes`; `DynamicNetwork::add_nodes`; `EtaParts::renumber` computes the new nodes |
| `rebuild(deleted, n_new, columns, edges)` | the two above in one go, then `Network::checked` and a new `DynamicNetwork` on it (`DynamicNetwork::of`) |
| `replace_population(n_nodes, columns, edges)` | `spec::attribute_table` as in `new`, and `Network::checked`, both before anything changes; `EtaParts::refresh_all_nodes` per model (every node's `a` and type: `all_nodal`, `all_types`); a new `DynamicNetwork`. The coefficients, `c`, `T` and the `DrawCache` stay, and no node is matched to an old one |
| `set_control(control)` | `check_control`; nothing changes if it does not fit |

From R, `compiled_sync(model, n_nodes, node_attributes, edgelist)` → `rs_compiled_sync` in
*src/rust/src/compiled.rs* codes every column (`Compiled::columns`) and calls `replace_population` with them and
the new network.

## 4. Calibrating the number of proposals

A calibration steps copies of the model many times from its current state and compares the steps' flows
([Stopping rules](12-Stopping-rules.md)).

- `calibrate_proposals(model, ladder, reference, replicates, margin, alpha, safety)` in *R/compiled.R* (R
  package) → `rs_compiled_calibrate` in *src/rust/src/lib.rs*, which returns the report as vectors that the R
  side makes data frames.
- `CompiledStergm::calibrate(calibration, rng)` in *src/compiled.rs*:
  - `Calibration::validate` in *src/calibration.rs*: the settings' ranges;
  - refuses a sampler without proposals: an exact draw, or a separable step whose formation model
    `thinning::can_draw`;
  - `Flows::of` in *src/calibration.rs*: the flows' names, `formation: <name>` for each statistic of the
    formation spec and `dissolution: <name>` for each of the persistence spec (the formation spec's without
    one), and the models whose statistics count them;
  - `Steps`: the compiled model's state and step (its `DynamicNetwork`, parts, attributes and proposal, chain
    or separable), handed to `Calibration::run`.
- `Calibration::run` in *src/calibration.rs*:
  - the checkpoints: each candidate c of the ladder as round(c × n) proposals, and `Stop::new(Fixed(...))`
    for the reference's number;
  - `replicates` times, `Steps::replicate`:
    - a clone of the `DynamicNetwork`, stepped with the model's sampler (`step_chain_observed` or
      `step_separable_observed`) with the reference's proposals: the compiled model's own network never
      moves;
    - after each checkpoint's number of proposals, then at the end, `Flows::add` → `add_flows`: from y₀'s
      degrees, each edge formed (in y₁, not in y₀) is added one at a time, summing `Model::add_change` of the
      formation model (y₀ → y₀ ∪ y₁); then from y₀'s degrees again, each edge dissolved is removed, summing
      the persistence model's (y₀ ∩ y₁ → y₀). Block statistics are left out;
  - `Tally::add`: the reference's flows, each candidate's, and each candidate's differences with the
    reference, into `Moments` (Welford's running means and variances). In the separable step the candidates
    take the reference's dissolutions: persistence is drawn after the formation chain, whatever its length;
  - `Calibration::report`: z = `math::normal_upper_quantile(alpha)`; per flow, whether it is tested (`needed`
    replicates: its interval must take at most a third of the margin); per candidate and flow, the interval of
    the paired difference relative to the reference's mean; the threshold: the first candidate that passes.

## 5. Adding a term

A term is a term of the language: it goes in the spec and in the crate together.

1. **The spec**, in *src/spec.rs*:
   - a `TermSpec` variant, documented with the ergm term it is;
   - its JSON form: the fields `RawTerm` accepts for it, in `TryFrom<RawTerm> for TermSpec` (the allowed
     fields, then the construction) and `From<TermSpec> for RawTerm`;
   - its checks in `ModelSpec::validate` (the attribute's kind, the arguments' ranges);
   - its statistics' names, as ergm writes them, in `ModelSpec::names` (they also give `n_stats` and the
     coefficients by name);
   - its construction in `ModelSpec::build`.
2. **The term**, in *src/compile/term/* (`dyadic.rs`, `degree.rs` or `numeric.rs`): a struct with
   `impl Term`:
   - `len()` and `add_change(view, dyad, is_edge, out)`, which adds its change statistics to its slice;
   - `is_dyad_independent()`, `attribute_ids()`, `is_categorical()`;
   - for a dyad-independent term, `split()`, and `node_eta`/`add_node_etas` (nodal) or `eta_bound` (dyadic):
     the parts, both exact draws and the separable step then take it with no other change.
3. **The enum**, in *src/compile/term/mod.rs*: its name in the `built_in!` list, which writes the `AnyTerm`
   variant, the static dispatch and the `From` impl.
4. **The tests:**
   - a spec with the term against the same model built by hand (*src/tests/spec.rs*), and its names in
     *tests/spec.rs*;
   - for a dyad-independent term, every dyad's probability under thinning (*src/tests/thinning.rs*);
   - its change statistics against ergm's, in the R package (`change_stats()` against `summary()`
     differences).

## 6. What guards the chains

| test | guards |
|---|---|
| *src/tests/golden.rs* | recorded digests, regression tests on Linux x86-64: tergm's chain on three networks with coefficients moving and nodes churning; the draw by types through every cache path |
| *tests/compiled.rs* | the same digests from specs, through `CompiledStergm`: the spec path builds the same models and the compiled model runs the same chains |
| *src/tests/compiled.rs* | a compiled model against the per-term chain (`EtaDecomposition::residual`, parts rebuilt every step), through every update, with tergm's chain and with the separable step |
| *src/tests/distribution.rs* | exact step distributions on a 4-node network: tergm's chain, the separable step, `WeightedTnt` |
| *src/tests/parts.rs*, *src/tests/thinning.rs* | the parts against the per-term predictor; the exact draws' per-dyad probabilities |
| *src/tests/calibration.rs*, *tests/calibration.rs* | the calibration's flows and decision; a calibration end to end |

*src/tests/mod.rs* holds the helpers: `StepFresh`, a step on parts built for the call (the reference), and
the stopping rules by name (`fixed`, `per_node`, `tergm`). Any change to a chain changes a digest. A change
meant to alter a chain is allowed once the statistical tests pass; its author then records the new digests on
Linux x86-64 ([Reproducibility and tests](8-Reproducibility-and-tests.md)).
