# Working on ergmkit

The checks a change passes, the recorded chains and what a new term needs are in
[CONTRIBUTING.md](CONTRIBUTING.md); the design's choices and their reasons are in [DESIGN.md](DESIGN.md), and
the [wiki](docs/wiki/Home.md) explains each part. This file holds the conventions those do not state.

## Names

- A name's length follows its scope, with one exception: the symbols of the method. Outside that exception,
  short names (`i`, `n`, a temporary) are for loop indices, closure arguments and values that live a few
  lines.

- The method's symbols are allowed at any scope, spelled as the literature spells them: `y`, `y0`, `y1`,
  `eta`, `i` and `j` for a dyad's nodes. The goal is code that can be checked against a paper, so the paper's
  notation survives. Each symbol is defined once, in the notation table of `DESIGN.md`. A short name that is
  not in the table is not a symbol, it is an abbreviation, and takes a full name.

- The domain's vocabulary is not an abbreviation either: `n_edges`, `n_dyads`, `dyad`, `tnt`, `mple` are the
  names of the things. Use them, and give each one line in the notation table.

- Everything else that outlives a few lines reads without its declaration in front of you: `persistence`, not
  `pers`; `formation`, not `form` (which also reads as a verb); `hazards`, not `h`. Struct fields above all:
  they are read far from where they are declared.

- A public or crate-public type's name states the domain concept it carries, not the shape of its contents.
  `Plan`, `Parts`, `Context`, `Mode`, `State`, `Info`, `Data` and `Config` name a container and leave the
  meaning in the doc comment, which a reader meeting the type in a signature three files away does not have.
  A private type used inside one module may be generic: `Slot` in `network/index.rs` is a hash table's slot
  and never leaves it.

- Two names in one scope never differ only by a shortening or a plural, unless one is a collection and the
  other its element (`for edge in edges`). `differences` and `diff` as two fields of one struct are two
  unrelated things wearing one name. Clippy's `similar_names` is on but does not enforce this: it compares
  only the `let`, match-arm and parameter bindings of one function, and only names that start with the same
  letter and are one edit apart, letting an extra final letter through on purpose. So it never catches a
  plural, catches a shortening only when one inner letter is dropped, and otherwise flags lookalikes such as
  `modes`/`model`.

- A function's name says what it returns or what it does to its receiver, and a predicate reads as a
  question: `is_categorical`, not `categorical`.
