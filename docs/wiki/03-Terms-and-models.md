# Terms and models

**Concept.** A term is a block of statistics (edges; edges within an age group; nodes with two partners or
more). A model is a list of terms, with one coefficient per statistic. Samplers use only the **change
statistics** of a toggle, its effect on each statistic.

## For users: the terms of a spec

A model is written as a spec ([Model specs](07-Model-specs.md)), a list of `TermSpec`s:

| `TermSpec` | ergm term | statistics |
|---|---|---|
| `Edges` | `edges` | 1 |
| `NodeMatch { attr, diff, levels }` | `nodematch(attr)`, with `diff = TRUE`, or with `levels` | 1, or one per level with `diff` |
| `NodeFactor { attr }` | `nodefactor(attr, levels = TRUE)` | one per level |
| `NodeMix { attr }` | `nodemix(attr, levels2 = TRUE)` | one per pair of levels |
| `NodeCov { attr }` | `nodecov(attr)`, numeric | 1 |
| `AbsDiff { attr, pow }` | `absdiff(attr, pow)`, numeric | 1 |
| `Concurrent` | `concurrent` | 1 |
| `DegRange { from }` | `degrange(from)`, `to = Inf` | 1 |
| `Isolates` | `isolates` | 1 |

**Every level is kept**, as ergm's `levels = TRUE`, so a model does not depend on which levels a fit dropped. A
dropped level's coefficient is 0: the caller puts its fit's coefficients in the spec's order
([Model specs](07-Model-specs.md#statistics-and-coefficients)).

**Coefficients** are one per statistic of the spec (`ModelSpec::n_stats`), finite or −∞; NaN and +∞ are
refused (`Error::InvalidCoef`). **−∞ marks a structural zero**: if a toggle changes such a statistic, its η is
−∞, whatever the other terms, so a dyad of zero probability is never formed and the arithmetic never forms NaN.
A spec's `blocks` add structural zeros outside its statistics. A compiled model keeps which coefficients are
−∞: `set_coefs` refuses to change them.

**−∞ is refused on a statistic that an added edge can lower** (`Error::StructuralZero`): `isolates`, and
`nodecov` when two nodes' values sum to less than 0. There η would have to be +∞, and two opposite infinite terms
have no sum. A large negative finite coefficient does the job. `new` checks this, and `replace_population`
checks it again on the new values.

**A linear predictor that could overflow is refused** (`Error::PredictorOverflow`). No partial sum of η, in any
order, is larger than the sum of its terms' magnitudes |θ × Δg|, so a model is refused when twice the sum of its
terms' `eta_magnitude` is not finite. A powered difference (`absdiff`) can itself overflow. `new`, `set_coefs` and
`replace_population` check it, without scanning the nodes.

## Inside: the `Term` trait

Everything below is crate-internal ([Code walkthrough](11-Code-walkthrough.md)).

| method | what |
|---|---|
| `len()` | number of statistics |
| `add_change(view, dyad, is_edge, out)` | adds the toggle's change statistics to `out` (the term's slice) |
| `is_dyad_independent()` | whether the changes depend only on the two nodes' attributes |
| `attribute_ids()` | the ids of the categorical columns it reads (node types group by them) |
| `is_categorical()` | whether it reads only categorical attributes |
| `can_decrease(attributes)` | whether adding an edge can lower one of its statistics (then −∞ is refused) |
| `split()` | for a dyad-independent term: `Constant`, `Nodal` or `Dyadic` (where its part of η goes) |
| `add_node_etas` | a nodal term's value at every node |
| `eta_bound(attributes, coefs)` | for a term that can end in the remainder: an upper bound of its part of η, for thinning |
| `eta_magnitude(attributes, coefs)` | an upper bound, over every dyad, of the sum of \|coefficient × change\|, for the overflow check; the default is for changes of at most 2 |

`NetworkView` gives the term the degrees of the network the statistics are evaluated on (y, y ∪ y₀ or y ∩ y₀)
and the attributes.

**The terms:**
- `Edges`;
- `NodeMatch` (all levels together, `diff`, or chosen `levels`), `NodeFactor`, `NodeMix`;
- `DegRange` (`concurrent` is `degrange(from = 2)`), `Isolates`;
- `NodeCov` and `AbsDiff` (`pow`), on numeric attributes.

A term has no names for its statistics, and neither has the spec: a statistic is its position.

## Dispatch: an enum of the terms

A model is built at run time, so its terms are a list, and the hot loop calls each term once per toggle.
- **Through `Box<dyn Term>` alone**, a one-off model of 8 terms ran 10–20% slower than a hand-written function,
  one virtual call per term.
- **So `Model` holds `AnyTerm`**, an enum of the terms, dispatched by a `match` and inlined (the `built_in!`
  macro writes the enum, the dispatch and the `From` impls).
- **There are no custom terms.** A term is a term of the language: a new one is a `TermSpec`, an `AnyTerm`
  variant and a `Term` impl, inside the crate ([Extending](09-Extending.md)).

## `Model` and `Coefs`

- **`Model`** keeps its terms and the range of each term's statistics (`terms_with_ranges`).
  `Model::add_change` fills a whole change vector. `ModelSpec::build` makes one from a spec (the terms, then a
  `nodemix` per block); the tests also build models term by term (`Model::new().with(Edges)`), to check that a
  spec gives the same model.
- **`Coefs`** are checked coefficients: one per statistic of the model (the spec's, then the blocks',
  `ModelSpec::model_coefs`); NaN and +∞ are refused. `Coefs::eta` sums the nonzero changes in statistic
  order, from 0.0, for reproducible chains.
- **`StergmModel`** pairs a formation model with an optional persistence model; `StergmCoefs` their
  coefficients.

See [Extending](09-Extending.md) for adding a term.
