# Contributing to ergmkit

## Checks

CI (`.github/workflows/ci.yml`) runs these, and a change passes them all:

```sh
cargo fmt --check
cargo clippy --all-targets --features serde -- -D warnings   # pedantic lints
cargo clippy --all-targets -- -D warnings                    # without serde
cargo test --features serde                                  # internal, distribution, digest and public-API tests
cargo test --no-default-features
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo package --locked                                       # what a release would upload builds on its own
./scripts/check-quickstart.sh                                # the quick-starts, in a crate of their own
```

The doctests and examples see ergmkit's own dependencies, so they compile an import a user could not make
(`use rand::...` without `rand` as a dependency). `scripts/check-quickstart.sh` builds the README's and the
crate docs' quick-starts in a fresh crate with only the dependencies the README documents.

`cargo package --locked` warns when `Cargo.lock` holds a yanked version, and CI fails on that warning: refresh
the entry with `cargo update -p <crate>` rather than releasing against a version users can no longer resolve.

Add `-j1` on small machines. The tests are compiled with optimizations (`[profile.test]` in `Cargo.toml`) and
run in about half a minute once built. The minimum supported Rust version is `rust-version` in `Cargo.toml`, 1.85, the first with edition 2024; CI's `msrv` job reads it from there (`cargo check --all-targets --features serde`
with that toolchain).

Lints are not silenced to pass: an `#[allow]` needs a reason, written beside it.

## The package

`include` in `Cargo.toml` lists what the crate's archive on crates.io holds: `src/`, `tests/` and `examples/`
(with `examples/spec-example.json`, which the tests and the `spec` example read), the README, `LICENSE`,
`CHANGELOG.md`, `CITATION.cff` and the Cargo files. Everything else is the repository's: the wiki (`docs/`),
the design notes (`DESIGN.md`, `dev/`), this file, `AGENTS.md`, CI and its scripts (`.github/`, `scripts/`),
the lint and format settings, `SECURITY.md` and `.mailmap`. A new file is left out until `include` lists it;
`cargo package --locked --list` shows the archive.

## Recorded chains

`src/tests/golden.rs` records digests of reference chains, and `tests/compiled.rs` carries a copy of the
digest helper and of three of the digests, which it gets through the public API. They are regression tests:
they catch any change to the chains, so a refactor meant to leave them alone is checked by equality. A change
that keeps the order of the random draws and of the floating-point operations leaves them as they are.

Only statistical equivalence is promised across platforms and versions, so a change that alters the chains is
allowed when it is meant and the statistical tests pass. It must:
- say so, in its description and in `CHANGELOG.md`;
- record the new digests (a failing test prints the one it got) in both files.

The digests are recorded on Linux x86-64: std's `exp`, `ln` and `powf` call the platform's math library, so
other platforms may differ in the last bits, and the digest tests are ignored there. Re-record them on Linux
x86-64. The statistical tests run on Linux, macOS and Windows.

[Reproducibility and tests](https://github.com/EpiModel/ergmkit/blob/main/docs/wiki/08-Reproducibility-and-tests.md)
says what fixes a chain and what each test file covers.

## Adding a term

[Extending](https://github.com/EpiModel/ergmkit/blob/main/docs/wiki/09-Extending.md) lists the steps, all in this
crate: the term and its change statistics, the enum, the spec (variant, JSON, checks, its number and order of
statistics) and the tests. It also says what a new kind of attribute, a proposal or a sampler would need.
[Code walkthrough](https://github.com/EpiModel/ergmkit/blob/main/docs/wiki/11-Code-walkthrough.md) follows a model
from its spec to a step.

## License

ergmkit is licensed under GPL-3.0-only (`LICENSE`). Contributions are made under the same license.
