#!/usr/bin/env bash
# Build both quick starts as an external consumer.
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

# Print the requested fenced block; fail if it is missing, unclosed, or blank.
extract() {
  awk "$1"'
    END {
      if (!closed || n_lines == 0) {
        print "no complete, nonempty quick-start block in " FILENAME > "/dev/stderr"
        exit 1
      }
    }' "$2"
}

# the first rust block of the README's "## Quick start" section
readme_block=$(extract '
  /^## Quick start$/ { found = 1; next }
  found && !inside && /^## / { exit }
  found && !inside && /^```rust$/ { inside = 1; next }
  inside && /^```$/ { closed = 1; exit }
  inside { if (/[^[:space:]]/) n_lines++; print }' "$root/README.md")

# the crate docs' first example, without its `//! ` prefix
crate_docs_block=$(extract '
  /^\/\/! ```$/ { if (inside) { closed = 1; exit } inside = 1; next }
  inside { sub(/^\/\/! ?/, ""); if (/[^[:space:]]/) n_lines++; print }' "$root/src/lib.rs")

printf '%s\n' "$readme_block" > src/main.rs
cargo run --quiet
mkdir -p src/bin
printf 'fn main() {\n%s\n}\n' "$crate_docs_block" > src/bin/crate_docs.rs

cargo build --quiet --bin crate_docs
echo "the README example runs and the crate docs example builds with ergmkit and rand_xoshiro alone"
