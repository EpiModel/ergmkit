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

# Prints a block found by the awk program $1 in file $2, and fails unless the
# block was found, closed and holds a line that is not blank: a renamed
# heading, a changed fence or an emptied block must fail the check.
extract() {
  awk "$1"'
    END {
      if (!closed || n_lines == 0) {
        print "no complete, nonempty quick-start block in " FILENAME > "/dev/stderr"
        exit 1
      }
    }' "$2"
}

# the first rust block of the README's "## Example" section
readme_block=$(extract '
  /^## Example$/ { found = 1; next }
  found && !inside && /^## / { exit }
  found && !inside && /^```rust$/ { inside = 1; next }
  inside && /^```$/ { closed = 1; exit }
  inside { if (/[^[:space:]]/) n_lines++; print }' "$root/README.md")

# the crate docs' first example, without its `//! ` prefix
crate_docs_block=$(extract '
  /^\/\/! ```$/ { if (inside) { closed = 1; exit } inside = 1; next }
  inside { sub(/^\/\/! ?/, ""); if (/[^[:space:]]/) n_lines++; print }' "$root/src/lib.rs")

printf 'fn main() {\n%s\n}\n' "$readme_block" > src/main.rs
mkdir -p src/bin
printf 'fn main() {\n%s\n}\n' "$crate_docs_block" > src/bin/crate_docs.rs

cargo build --quiet
echo "the quick-starts build with ergmkit and rand_xoshiro alone"
