# Data structures

*Mostly internals: the types marked **public** are the crate's API, the others are crate-private and can
change. Each section links to its source files. [Code walkthrough](11-Code-walkthrough.md) follows the calls
that build and use these structures.*

**Concept.** A compiled model is a few flat arrays indexed by node, edge, statistic or node type. Names are
resolved when the model is compiled, so a toggle reads everything by position. Between steps, new coefficients
update their parts in place, and a new population rebuilds the per-node arrays and the network.

## Map

```mermaid
classDiagram
    direction LR
    CompiledStergm *-- ModelSpec : formation, persistence
    CompiledStergm *-- StergmModel : model
    CompiledStergm *-- StergmEtaParts : parts
    CompiledStergm *-- Attributes : attributes
    CompiledStergm *-- DynamicNetwork : dynamic_network
    CompiledStergm *-- Control : control
    CompiledStergm *-- DiscordTnt : proposal
    CompiledStergm *-- Stop : stop
    CompiledStergm *-- DrawCache : cache
    StergmModel *-- Model : formation, persistence
    StergmEtaParts *-- EtaParts : formation, persistence
    Model *-- AnyTerm : terms
    EtaParts *-- EtaDecomposition : decomposition
    EtaParts *-- Coefs : coefs
    DynamicNetwork *-- Network : y, discord, drawn
    DynamicNetwork *-- Degrees : formation, persistence
    Network *-- Dyad : edges
    Network *-- EdgeIndex : index
    AnyTerm ..> Attributes : reads by CategoricalId, NumericId
```

| structure | what it holds | source |
|---|---|---|
| `CompiledStergm` (public) | everything below, from step to step | [`src/compiled.rs`](../../src/compiled.rs) |
| `ModelSpec`, `AttributeSpec`, `TermSpec`, `BlockSpec`, `Columns`, `AttributeColumn` (public) | a model as data, and the nodes' attributes by name | [`src/spec.rs`](../../src/spec.rs) |
| `Attributes`, `Categorical`, `Numeric`, `CategoricalId`, `NumericId` | the attribute table, and the handles terms keep into it | [`src/compile/attributes.rs`](../../src/compile/attributes.rs) |
| `Model`, `Coefs`, `StergmModel`, `StergmCoefs` | the terms and their statistics' positions; the coefficients | [`src/compile/model.rs`](../../src/compile/model.rs) |
| `AnyTerm`, `NetworkView`, `Split`, the terms | each term's settings and handles | [`src/compile/term/`](../../src/compile/term/mod.rs) |
| `NodePair` | two nodes without edges: a term's change statistics for given attributes | [`src/compile/pair.rs`](../../src/compile/pair.rs) |
| `EtaDecomposition`, `Part`, `TableAttribute`, `EtaParts`, `StergmEtaParts` | the linear predictor's precomputed parts | [`src/compile/parts.rs`](../../src/compile/parts.rs) |
| `Network` (public, read-only), `Degrees` | a network's edges; one degree per node of a network whose edges are not stored | [`src/network/mod.rs`](../../src/network/mod.rs) |
| `EdgeIndex` | dyad → position in the edge array | [`src/network/index.rs`](../../src/network/index.rs) |
| `Dyad` (public) | an unordered pair of distinct nodes | [`src/dyad.rs`](../../src/dyad.rs) |
| `DynamicNetwork` | a step's state: y, the discord set, two degree sequences; the network the separable step draws its exact formation into | [`src/engine/mod.rs`](../../src/engine/mod.rs) |
| `Toggle`, `DiscordTnt`, `FormationTnt` | a proposed toggle; the proposals | [`src/engine/proposal.rs`](../../src/engine/proposal.rs) |
| `PartsScorer` | a toggle's score, from the parts | [`src/engine/scorer.rs`](../../src/engine/scorer.rs) |
| `Control`, `Sampler`, `Draw` (public) | how a step is drawn | [`src/compiled.rs`](../../src/compiled.rs) |
| `StopControl`, `TergmControl` (public), `Stop`, `TergmStop` | how many proposals a step makes, and the rule's state | [`src/engine/stop.rs`](../../src/engine/stop.rs) |
| `Types`, `DrawCache` | the draw by types: nodes grouped by type, hazards kept between draws | [`src/engine/dyadindep.rs`](../../src/engine/dyadindep.rs) |
| `Calibration`, `CalibrationReport`, `Flow`, `FlowDirection`, `Candidate` (public); `Flows`, `Steps`, `Tally`, `Moments` | a calibration's settings, its stages and its results | [`src/calibration.rs`](../../src/calibration.rs) |
| `Error` (public) | one enum for every invalid input | [`src/error.rs`](../../src/error.rs) |

## From specs to a compiled model

`CompiledStergm::new` ([`src/compiled.rs`](../../src/compiled.rs)) turns its inputs into the structures below:

```mermaid
flowchart LR
    specs["ModelSpec: formation, persistence"]
    cols["Columns: name, AttributeColumn"]
    values["coefficients: one per statistic of each spec"]
    edges["edges: Dyad"]
    control["Control"]
    specs --> at["spec::attribute_table"]
    cols --> at
    at --> attributes["Attributes"]
    specs --> build["ModelSpec::build"]
    attributes --> build
    build --> model["StergmModel"]
    values --> mc["ModelSpec::model_coefs, StergmModel::coefs"]
    mc --> coefs["StergmCoefs"]
    model --> sp["StergmEtaParts::new"]
    coefs --> sp
    attributes --> sp
    sp --> parts["StergmEtaParts"]
    edges --> checked["Network::checked, DynamicNetwork::of"]
    checked --> dynamic_network["DynamicNetwork"]
    control --> cc["check_control"]
    model --> cc
    cc --> rule["DiscordTnt, Stop"]
```

- The compiled model keeps a copy of each spec: for its number of statistics (the calibration's flows), and
  to map new coefficients (`set_coefs` goes through `model_coefs` again).
- The coefficients live in the parts (`EtaParts::coefs`); the compiled model keeps no other copy.

## Specs and columns (public)

[`src/spec.rs`](../../src/spec.rs). A spec is the model as data, without the nodes; the README documents its
JSON form.

```mermaid
classDiagram
    class ModelSpec {
        version: u32
        attributes: Vec~AttributeSpec~
        terms: Vec~TermSpec~
        blocks: Vec~BlockSpec~
    }
    class AttributeSpec {
        name: String
        levels: Vec~String~
        numeric: bool
    }
    class TermSpec {
        <<enumeration>>
        Edges
        NodeMatch: attr, diff, levels
        NodeFactor: attr
        NodeMix: attr
        NodeCov: attr
        AbsDiff: attr, pow
        Concurrent
        DegRange: from
        Isolates
    }
    class BlockSpec {
        attr: String
        pairs: pairs of level labels
    }
    ModelSpec *-- AttributeSpec
    ModelSpec *-- TermSpec
    ModelSpec *-- BlockSpec
```

- `AttributeSpec::levels` lists a categorical attribute's labels in code order: a node with code k has level
  `levels[k]`. A numeric attribute has none.
- The nodes' attributes come separately, by name: `Columns` is a list of `(name, AttributeColumn)`, and an
  `AttributeColumn` is `Codes(Vec<u32>)` for a categorical attribute or `Values(Vec<f64>)` for a numeric one.
- A block becomes a `NodeMix` term with fixed coefficients: −∞ on the blocked pairs, 0 elsewhere. Its
  coefficients follow the spec's own in the model (`model_coefs`).

## Attributes

[`src/compile/attributes.rs`](../../src/compile/attributes.rs). One column per attribute, one row per node:

```text
Attributes { n_nodes: 6 }                            node    0     1     2     3     4     5
  categorical  CategoricalId(0)  "age.grp"  5 levels codes   0     3     1     4     2     0     u32 in 0..levels
               CategoricalId(1)  "race"     3 levels codes   2     0     1     1     0     2
  numeric      NumericId(0)      "age"               values  23.5  41.0  30.2  58.9  35.0  19.8  f64 in ±2^32

  Categorical { id: CategoricalId(1), levels: 3 }    the handle NodeFactor("race") keeps
```

- **Columns, not rows:** a `CategoricalColumn` is a name, a number of levels and a `Vec<u32>` of codes; a
  `NumericColumn` a name, a `Vec<f64>` and the smallest and largest of the values (`range`), which `absdiff`'s
  limit and thinning's bound read without scanning the nodes. A term reads one column for many nodes.
- **Handles:** `CategoricalId` and `NumericId` are positions in the table. `insert_categorical` and
  `get_categorical` return a `Categorical` (the id and the number of levels), `insert_numeric` and `get_numeric`
  a `Numeric`. Terms keep the handles, so a toggle reads `codes(id)[node]` without a name or a check.
- **Order:** the attributes the specs declare, in order of first appearance (`spec::attribute_table`).
- **One table per population:** a new population is a new table. `with_nodes` makes a table with the same
  columns (and ranges) and every code and value 0, the two nodes of a `NodePair`, which `set_code` and
  `copy_node` then set.

## Terms and models

[`src/compile/model.rs`](../../src/compile/model.rs), [`src/compile/term/`](../../src/compile/term/mod.rs).

```mermaid
classDiagram
    class Model {
        terms: Vec~AnyTerm~
        ranges: Vec~Range~
        len: usize
    }
    class AnyTerm {
        <<enumeration>>
        Edges
        NodeMatch
        NodeFactor
        NodeMix
        NodeCov
        AbsDiff
        DegRange
        Isolates
    }
    class NodeMatch {
        attr: Categorical
        diff: bool
        keep: u64
    }
    class AbsDiff {
        attr: Numeric
        pow: Pow
    }
    class DegRange {
        from: u32
    }
    class Coefs {
        values: Vec~f64~
    }
    class NetworkView {
        degrees: slice of u32
        attributes: Attributes
    }
    Model *-- AnyTerm
    AnyTerm *-- NodeMatch
    AnyTerm *-- AbsDiff
    AnyTerm *-- DegRange
    Coefs .. Model : one per statistic
    AnyTerm ..> NetworkView : add_change reads
```

A `Model` is its terms, in order, and where each term's statistics are. For the formation model
`~ edges + nodematch("age.grp", diff = TRUE) + nodefactor("race") + concurrent`:

```text
statistics  [ 0 | 1  2  3  4  5 | 6  7  8 | 9 ]
              │   │               │         └ DegRange(from 2), concurrent: 9..10
              │   │               └ NodeFactor(race), one per level: 6..9
              │   └ NodeMatch(age.grp, diff), one per level: 1..6
              └ Edges: 0..1
```

- `Coefs` and a change vector (`changes`) have `Model::len()` entries each, in this order. A term
  writes its change statistics into its own range (`Term::add_change`), and the linear predictor sums them in
  statistic order (`math::eta_from`), so the chains are reproducible.
- `AnyTerm` is an enum, one variant per built-in term, so the hot loop dispatches statically. Each term holds
  its settings and handles: `NodeMatch` a `Categorical`, `diff`, and `keep`, a bit per level whose matches count;
  `NodeMix`, `NodeFactor` a `Categorical`; `NodeCov` a `Numeric`; `AbsDiff` a `Numeric` and `pow`;
  `DegRange` `from` (`concurrent` is `from = 2`); `Edges` and `Isolates` nothing.
- A term sees the network through a `NetworkView`: the degrees of the network its statistics are evaluated on
  (y ∪ y₀ for formation, y ∩ y₀ for persistence) and the attributes.
- `Coefs` holds one coefficient per statistic, finite within ±2³² or −∞ (a structural zero). `StergmModel` and
  `StergmCoefs` pair a formation model, or its coefficients, with an optional persistence one.

## Parts

[`src/compile/parts.rs`](../../src/compile/parts.rs). The words (shape, part, table, remainder) are defined
in [Concepts](01-Concepts.md#terminology-a-terms-shape-and-its-part); why the parts exist, in
[The linear predictor in parts](04-Linear-predictor-parts.md).

```mermaid
classDiagram
    class EtaDecomposition {
        parts: Vec~Part~
        table: Vec~TableAttribute~
    }
    class Part {
        <<enumeration>>
        Constant
        Nodal
        Table
        Residual
    }
    class TableAttribute {
        name: String
        levels: u32
    }
    class EtaParts {
        decomposition: EtaDecomposition
        ids: Vec~CategoricalId~
        coefs: Coefs
        constant: f64
        nodal: Vec~f64~
        types: Vec~u16~
        table: Vec~f64~
    }
    class StergmEtaParts {
        formation: EtaParts
        persistence: Option~EtaParts~
    }
    EtaDecomposition *-- Part : one per term
    EtaDecomposition *-- TableAttribute : the table's attributes
    EtaParts *-- EtaDecomposition
    StergmEtaParts *-- EtaParts
```

An `EtaDecomposition` has one `Part` per term and lists the table's attributes; `EtaParts` hold its values for
a population and coefficients:

```text
η(i, j) = constant + nodal[i] + nodal[j] + table[types[i] · t + types[j]] + the remainder's θ · Δg
          c          aᵢ         aⱼ         T[τᵢ, τⱼ]                         r, at each toggle

constant  f64
nodal     [ a₀  a₁  a₂  …  aₙ₋₁ ]     one f64 per node
types     [ τ₀  τ₁  τ₂  …  τₙ₋₁ ]     one u16 per node; empty without a table
table     t × t f64, row by row       t node types, at most 1,024
```

- **A node's type** is its codes of the table's attributes in mixed radix, the first attribute varying fastest.
  With `nodematch("age.grp")` (5 levels) and `nodemix("race")` (3 levels), the type is age.grp + 5 × race:
  15 types and a table of 225 cells. A node of age group 3 and race 2 has type 3 + 5 × 2 = 13.
  `EtaDecomposition::codes_of_type` is the inverse: type 13 has the codes (3, 2).
- **The constant and the table** come from the terms' change statistics at the dyad of a `NodePair`, two nodes
  without edges: cell (k, l) with the nodes' codes those of types k and l. A term has one formula, the one the
  chains use.
- **`ids`** are the table attributes' positions in the attribute table, found by `TableAttribute::name`.
- **`StergmEtaParts`** holds the formation and persistence parts. **`PartsScorer`**
  ([`src/engine/scorer.rs`](../../src/engine/scorer.rs)), made for a step, borrows the model, the parts and
  the attributes, and keeps `changes`, a vector for the remainder's change statistics (zero between calls). It
  scores a toggle with the persistence parts for a dyad of y₀ and the formation parts otherwise.

## Network and dyads

[`src/network/mod.rs`](../../src/network/mod.rs), [`src/network/index.rs`](../../src/network/index.rs),
[`src/dyad.rs`](../../src/dyad.rs). More in [Networks and attributes](02-Networks-and-attributes.md).

```text
Network { n_nodes: 5 }
  edges: Vec<Dyad>     index: EdgeIndex                               degrees: Option<Vec<u32>>
   0  (0,1)            2^k slots, at most half full                   node     0  1  2  3  4
   1  (1,2)            Slot { key: low | high << 32, position: u32 }  degree   1  2  2  2  1
   2  (2,3)            key 0 = an empty slot (high is never 0)
   3  (3,4)

remove (0,1): the last edge moves into its position, and the index learns its new position
   0  (3,4)
   1  (1,2)
   2  (2,3)
```

- **`Dyad`** is `{ low, high }`, the smaller node first, whatever order it was made in.
- **The edge array** makes a uniform edge one random index. Removal swaps the last edge in, so the array's
  order, and every random edge pick, follows from the network's history alone.
- **`EdgeIndex`** maps a dyad's key to its position: open addressing with linear probing, key and position in
  one 16-byte slot, deletion by backward shift (no tombstones).
- **`degrees`** are kept only on request (`track_degrees`): a step's network keeps them, the discord set does
  not.
- **`Degrees`**, in the same file, is not a network but one degree per node: see
  [A step's state](#a-steps-state-dynamicnetwork).

## A step's state: `DynamicNetwork`

[`src/engine/mod.rs`](../../src/engine/mod.rs), [`src/engine/proposal.rs`](../../src/engine/proposal.rs).
More in [The time step](05-Time-step.md).

```text
DynamicNetwork                               y₀, the network at the start of the step, is not stored
  y            Network, degrees tracked      the current network
  discord      Network                       y xor y₀: the dyads toggled an odd number of times in the step
  formation    Degrees                       one degree per node of y ∪ y₀, which formation statistics read
  persistence  Degrees                       one degree per node of y ∩ y₀, which persistence statistics read
  drawn        Network                       where the separable step draws its exact formation:
                                             kept between steps for its allocation, its edges mean nothing
```

**`Degrees` is not a network.** It is a `Vec<u32>`, one degree per node, for a network whose edges are never
stored. The two networks it stands for need no edges of their own: a dyad is in y ∪ y₀ if it is in y or in the
discord set, and in y ∩ y₀ if it is in y and not in the discord set. What the supported terms read of them
(`concurrent`, `degrange`, `isolates`) is degrees, so a toggle adds or subtracts 1 at its two ends
(`Degrees::toggle`), with no edge array and no index. A step from y₀ = {0–1, 1–2} that dissolves 1–2 and forms
2–3:

```text
                       edges            0 1 2 3    ← the degrees of nodes 0 to 3
y₀                     0–1  1–2                    not stored
y                      0–1       2–3    1 1 1 1    the Network's own (track_degrees)
discord                     1–2  2–3               a Network without degrees
y ∪ y₀  (formation)    0–1  1–2  2–3    1 2 2 1    Degrees: the degrees alone, no edges
y ∩ y₀  (persistence)  0–1              1 1 0 0    Degrees
```

A proposal returns a **`Toggle`**: the dyad, whether it is in y (`in_network`), whether it is in the discord set
(`in_discord`), and log q(y | y′) / q(y′ | y). The two flags say whether the dyad is in y₀, which decides the
model that scores it and the degrees it changes:

| in y | in discord | in y₀ (`in_y0`) | the toggle | `DynamicNetwork::toggle` changes |
|---|---|---|---|---|
| no | no | no | forms an edge | y, discord gains it, `formation` +1 |
| yes | yes | no | undoes a formation | y, discord loses it, `formation` −1 |
| yes | no | yes | dissolves an edge of y₀ | y, discord gains it, `persistence` −1 |
| no | yes | yes | restores it | y, discord loses it, `persistence` +1 |

At the end of the step (`end_step`), y₀ becomes y: each dyad of the discord set leaves it, `persistence` gains
the formed edges and `formation` loses the dissolved ones. Between steps the discord set is empty and the three
degree sequences are equal.

In the separable step, the formation chain (`FormationTnt`) runs first, so the discord set holds the edges
formed so far; the persistence draw then takes y's other edges, those of y₀.

## Controls and their state

[`src/compiled.rs`](../../src/compiled.rs), [`src/engine/stop.rs`](../../src/engine/stop.rs). Which to choose:
[Choosing a sampler](13-Choosing-a-sampler.md).

```mermaid
classDiagram
    class Control {
        stop: StopControl
        discordance_fraction: f64
        sampler: Sampler
    }
    class Sampler {
        <<enumeration>>
        Chain
        Separable
        Exact: Draw
    }
    class Draw {
        <<enumeration>>
        Thinning
        Types
    }
    class StopControl {
        <<enumeration>>
        Tergm: TergmControl
        PerNode: f64
        Fixed: u32
    }
    class TergmControl {
        min_proposals: u32
        max_proposals: u32
        pval: f64
        add: f64
    }
    class DiscordTnt {
        discordance_fraction: f64
    }
    class Stop {
        <<enumeration>>
        Tergm: TergmStop
        Count: per_node, proposals
    }
    Control *-- Sampler
    Control *-- StopControl
    Sampler *-- Draw
    StopControl *-- TergmControl
    Control ..> DiscordTnt : set_control
    Control ..> Stop : set_control
```

`Control` is what a user sets. `set_control` checks it against the model and makes the state a step uses: the
proposal (`DiscordTnt`) and the stopping rule (`Stop`). `Stop::Count` turns proposals per node into a count at
the start of each step; `TergmStop` keeps tergm's decayed sums of the discord set's growth, reset at each step.

## Exact draws

[`src/engine/thinning.rs`](../../src/engine/thinning.rs),
[`src/engine/dyadindep.rs`](../../src/engine/dyadindep.rs). More in [Exact draws](06-Exact-draws.md).

- **By thinning:** nothing is kept between draws. Each draw reads the parts, weighs each node by w = exp(aᵢ),
  and builds `rand_distr`'s `WeightedAliasIndex` over the weights (Walker's alias table: a probability array
  and an alias array), so a weighted node is one random slot.
- **By types:** **`Types`** groups the nodes by type, here every attribute the model reads (not only the
  table's), types numbered in order of first appearance. The members are stored by type, as offsets into one
  array:

  ```text
  node       0  1  2  3  4  5
  type_of    0  1  0  2  1  0
  offsets    0  3  5  6           type t's members: members[offsets[t] .. offsets[t + 1]]
  members    0  2  5 | 1  4 | 3
  ```

- **`DrawCache`**, kept by the compiled model, holds, for every pair of node codes, the hazard and η without the
  edges term (`HazardTable`: two n_codes × n_codes tables, at most 2,048 codes, `MAX_CODES`). The code space is
  the attributes' levels, fixed when the model is compiled, so the cache stays valid while the coefficients are
  unchanged. A change of the edges coefficient alone empties the hazards and keeps the η; any other change of
  the coefficients resets both.

## Calibration (public)

[`src/calibration.rs`](../../src/calibration.rs). How to use it: [Stopping rules](12-Stopping-rules.md).

```mermaid
classDiagram
    class Calibration {
        ladder: Vec~f64~
        reference: f64
        replicates: u32
        margin: f64
        alpha: f64
        safety: f64
    }
    class CalibrationReport {
        flows: Vec~Flow~
        candidates: Vec~Candidate~
        threshold: Option~f64~
        per_node: Option~f64~
    }
    class Flow {
        direction: FlowDirection
        statistic_index: usize
        mean: f64
        sd: f64
        tested: bool
        needed: Option~u64~
    }
    class Candidate {
        per_node: f64
        mean: Vec~f64~
        lower: Vec~f64~
        upper: Vec~f64~
        equivalent: Vec~bool~
        passes: bool
    }
    Calibration ..> CalibrationReport : calibrate
    CalibrationReport *-- Flow : one per flow
    CalibrationReport *-- Candidate : one per candidate
```

Each replicate steps a clone of the model's `DynamicNetwork`, so the compiled model does not change. The flows
of the replicates are summed into `Moments` (Welford's running means and variances), one per candidate and one
for the reference.

## The generator and `Error` (public)

- **The generator** is the caller's: any `rand::Rng` (the major version `ergmkit::rand` re-exports). The crate
  defines and exports none; its tests and examples use `rand_xoshiro`'s `Xoshiro256StarStar`, a
  dev-dependency. The draws on it are `rand`'s and `rand_distr`'s. It is passed explicitly to every call that
  draws: a clone of the generator repeats the original's draws, and independent streams are independent
  generators.
- **`Error`** ([`src/error.rs`](../../src/error.rs)) is one enum for every invalid input. Inputs are checked
  once, when a model is compiled or changed, so the structures above hold valid data and the step does not
  check them.

## Footprint

What the structures take, from their types:

| structure | per node | per edge |
|---|---|---|
| `Attributes` | 4 B per categorical attribute, 8 B per numeric one | — |
| `EtaParts`, per model | 8 B (`nodal`), plus 2 B with a table (`types`) | — |
| `DynamicNetwork`'s degrees | 12 B: y, y ∪ y₀, y ∩ y₀ | — |
| `DynamicNetwork`'s y | — | 8 B in the edge array, plus 2 to 4 index slots of 16 B |

The discord set costs the same per dyad toggled in a step. A table takes t² × 8 B per model (8 MiB at 1,024
types), and the draw by types' cache up to 64 MiB.
