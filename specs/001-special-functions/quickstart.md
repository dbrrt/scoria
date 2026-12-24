# Quickstart Validation

Prerequisite: Rust 1.96 or newer. Regenerating data also needs `uv` and network access.

```sh
cargo test --workspace                    # reference, edge-case, random-input and doc tests
cargo clippy --workspace --all-targets -- -D warnings
cargo doc --workspace --no-deps
cargo bench -p scoria-special              # baseline timings
uv run --script tools/benchmark/compare.py    # speed and accuracy next to SciPy
uv run --script tools/reference/generate.py   # should leave `git diff` empty
```

Expected: all tests pass. To print the worst error per function:

```sh
cargo test -p scoria-special --test reference -- --nocapture
```

See [the scalar contract](./contracts/scalar-api.md) and [the data model](./data-model.md).
