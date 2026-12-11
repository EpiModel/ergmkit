#!/usr/bin/env bash
# Builds the quick-start of README.md and of the crate docs (src/lib.rs) in a
# crate of their own, with only the dependencies the README documents: the
# doctests see ergmkit's own dependencies, so they cannot catch an import of
# one a user does not have.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

cargo new --quiet --bin --vcs none "$work/consumer"
cd "$work/consumer"
cat >> Cargo.toml <<EOF
ergmkit = { path = "$root" }
rand_xoshiro = "0.8"
EOF

# the first rust block after the README's "## Example" heading
{
  echo "fn main() {"
  awk '/^## Example/ { found = 1 } found && /^```rust$/ { inside = 1; next } inside && /^```$/ { exit } inside' \
    "$root/README.md"
  echo "}"
} > src/main.rs

# the crate docs' first example, without its `//! ` prefix
mkdir -p src/bin
{
  echo "fn main() {"
  awk '/^\/\/! ```$/ { if (inside) exit; inside = 1; next } inside { sub(/^\/\/! ?/, ""); print }' \
    "$root/src/lib.rs"
  echo "}"
} > src/bin/crate_docs.rs

cargo build --quiet
echo "the quick-starts build with ergmkit and rand_xoshiro alone"
