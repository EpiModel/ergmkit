# Terms and models

**Concept.** A term is a block of statistics (edges; edges within an age group; nodes with two partners or
more). A model is a list of terms, with one coefficient per statistic. Samplers use only the **change
statistics** of a toggle, its effect on each statistic.

## The `Term` trait

| method | what |
|---|---|
| `len()` | number of statistics |
| `add_change(ctx, dyad, is_edge, out)` | adds the toggle's change statistics to `out` (the term's slice) |
| `labels(attrs)` | ergm's statistic names |
| `is_dyad_independent()` | whether the changes depend only on the two nodes' attributes |
| `attributes()` | the categorical columns it reads (node types group by them) |
| `is_categorical()` | whether it reads only categorical attributes |
| `split()` | for a dyad-independent term: `Constant`, `Nodal` or `Dyadic` (where its part of η goes) |
| `node_eta`, `add_node_etas` | a nodal term's value at one node, or at every node |
| `eta_bound(attrs, coefs)` | an upper bound of a dyadic term's part of η, for thinning |

`Context` gives the term the degrees of the network the statistics are evaluated on (y, y ∪ y₀ or y ∩ y₀) and
the attributes.

**The built-in terms:**
- `Edges`;
- `NodeMatch` (all levels together, `diff`, or chosen `levels`), `NodeFactor`, `NodeMix`;
- `DegRange` (`concurrent` is `degrange(from = 2)`), `Isolates`;
- `NodeCov` and `AbsDiff` (`pow`), on numeric attributes.

**Every level is kept**, as ergm's `levels = TRUE`, so a model does not depend on which levels a fit dropped. A
dropped level's coefficient is 0.

## Dispatch: an enum for the built-ins, the trait for the rest

A model is built at run time, so its terms are a list, and the hot loop calls each term once per toggle.
- **Through `Box<dyn Term>` alone**, a one-off model of 8 terms ran 10–20% slower than a hand-written function,
  one virtual call per term.
- **So `Model` holds `AnyTerm`**, an enum of the built-in terms plus `AnyTerm::Dyn(Box<dyn Term>)`:
  - the built-ins are dispatched by a `match` and inlined;
  - a term defined outside the crate still works, through the trait (`Model::with(AnyTerm::custom(term))`).

A spec-built model runs as fast as a hand-built one.

## `Model` and `Coefs`

- **`Model`** keeps its terms and the range of each term's statistics (`terms_with_ranges`).
  `Model::add_change` fills a whole change vector.
- **`Coefs`** are checked coefficients: one per statistic; NaN and +∞ are refused. **−∞ marks a structural
  zero**: if a toggle changes such a statistic, its η is −∞, whatever the other terms. A dyad of zero
  probability is never formed, and the arithmetic never forms NaN. `Coefs::eta` sums the nonzero changes in
  statistic order, from 0.0, for reproducible chains.
- **`StergmModel`** pairs a formation model with an optional persistence model; `StergmCoefs` their
  coefficients.

See [Extending](9-Extending.md) for adding a term.
