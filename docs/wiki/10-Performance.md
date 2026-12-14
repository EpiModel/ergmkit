# Performance

**Concept.** A step's cost is its number of MH proposals times the cost of one, plus rebuilding the network
when a simulation hands over a new edgelist. At large sizes the number of proposals matters more than their
cost: tergm's rule takes too few of them ([The time step](05-Time-step.md)).

## Per proposal

A random dyad or edge, two index lookups, two node values, two types and a table cell, the remainder's change
statistics and their dot product, and a `ln`. About 0.16 µs at 100k nodes and 0.24 µs at 1M, on a Xeon Gold:
the per-node arrays outgrow the caches.

## Measured

On the [case study](15-Case-study.md)'s networks (main, casual, one-off):

| size | network | proposals per step | compiled | per-term (before the parts) |
|---|---|---:|---:|---:|
| 100k | main, tergm's rule | 27,600 | 6.3 ms | 7.9 ms |
| 100k | one-off, 1 per node | 100,000 | 13.9 | 24.5 |
| 1M | main, tergm's rule | 76,000 | 45 | 49 |
| 1M | main, 1 per node | 1,000,000 | 269 | — |
| 1M | casual, 1 per node | 1,000,000 | 293 | — |
| 1M | one-off, 1 per node | 1,000,000 | 174 | 326 |

Times are per step, the network rebuilt from an edgelist and returned sorted, on one exclusive node
(2026-10-22). The per-term column is the crate's step before it computed the linear predictor in parts.

Rebuilding the network around each step costs about 2 ms per network at 100k and 27 ms at 1M.

Run times of whole simulations are documented with the R package
([ergmkit-R](https://github.com/EpiModel/ergmkit-R), `docs/`). Leads not taken yet, with the study of narrower
attribute storage, are in [#72](https://github.com/EpiModel/ergmkit/issues/72); repeatable benchmarks are
planned in [#68](https://github.com/EpiModel/ergmkit/issues/68).
