# Performance

**Concept.** A step's cost is its number of MH proposals times the cost of one, plus rebuilding the network
when a simulation hands over a new edgelist. At large sizes the number of proposals matters more than their
cost: tergm's rule takes too few of them ([The time step](05-Time-step.md)).

## Per proposal

A random dyad or edge, two index lookups, two node values, two types and a table cell, the remainder's change
statistics and their dot product, and a `ln`. About 0.16 µs at 100k nodes and 0.24 µs at 1M, on a Xeon Gold:
the per-node arrays outgrow the caches.

## Measured

On an EpiModel HIV model's networks (main, casual, one-off):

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

Rebuilding the network around each step costs about 2 ms per network at 100k and 27 ms at 1M. In an EpiModel
HIV simulation at 1M nodes:
- a week takes 5.5–6.1 s and network steps 11–18% of it; the rest is the epidemic model's own modules;
- memory peaks at 3.9 GiB, of which the engine is at most 0.2 GiB.

## Attribute storage (studied 2026-10-22)

Time relative to `u32` codes and `f64` values, 100k nodes, 30 paired rounds; every variant gave the same
chains:

| variant | steps | draw by types | building the table |
|---|---|---|---|
| codes as `u16` | −1.7 to −2.0% (−3.6% with numeric terms) | −2.7% | −9% |
| codes as `u8` (at most 256 levels) | −3.8 to −4.6% (−7.1%) | −10% | −10% |
| narrowest width per attribute, chosen at each read | −1.5 to −2.7% | +8% | −7% |
| node-major rows, `u32` | −1.4 to −4.6% | +32% | +311% |
| node-major rows of `u8` | −5.4 to −11.3% | +15% | +236% |
| numeric values as `f32` | none measurable | — | −10% |

None was adopted, since network steps were a small part of an epidemic simulation. Worth studying if steps come
to dominate:
- **the width chosen once per model**, with one dispatch per step instead of per read: `u8`'s gain without its
  cap, at the cost of a type parameter through the API;
- **node-major rows built in one pass** and reused while the attributes do not change: the largest step gains,
  for models that read many attributes per node.

## What else to try

- **Bounds checks:** every change-statistic write and attribute read is checked. Unchecked access in the hot
  paths, safe by construction from the checked handles, would remove them; measure first.
- **Hashing:** the edge index is open addressing with linear probing. A Swiss table with a fast hasher may win
  at 100k nodes and beyond.
- **Keeping the network between steps** gains nothing while departures renumber every node (O(edges) anyway).
  It would need stable internal ids.
