# Contributing to rustree

Read [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) first if you are new to the
codebase — it explains the two tree representations, the `RecTree`
reconciliation model, and how the binding layers relate to `bindings_common`.
[docs/KNOWN_ISSUES.md](docs/KNOWN_ISSUES.md) tracks what is currently open.

## Getting Started

```bash
# Build the library
cargo build

# Run tests
cargo test

# Run clippy
cargo clippy -- -D warnings

# Check the docs build cleanly (CI gate)
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps

# Build with Python bindings
cargo build --features python

# Build with R bindings (needs R installed; set LD_LIBRARY_PATH to $(R RHOME)/lib)
cargo build --features r
```

Note the Python feature split: use `--features python` for Rust-side builds and
tests, and `--features extension-module` (or its alias
`python-extension-module`) only for maturin wheel builds. The latter enables
`pyo3/extension-module`, which stops `libpython` being linked and breaks plain
`cargo test` on some platforms.

## Module Structure

```
src/
  lib.rs              # Crate root, re-exports
  error.rs            # RustreeError unified error type
  debug.rs            # Side-by-side FlatTree diff table for debugging
  topology.rs         # Unrooted topology / shape keys and hashes
  node/               # Tree data structures, traversal, conversion, RecTree, GeneForest
  newick/             # Newick parser + serializer (pest grammar)
  io/                 # RecPhyloXML read/write, CSV export
  simulation/
    utils.rs          # Shared exponential waiting-time draw
    bd/               # Birth-death tree simulation
    dtl/              # DTL gene tree simulation (Gillespie)
  sampling.rs         # Induced subtree extraction, LCA
  comparison.rs       # Tree topology/reconciliation comparison
  metric_functions.rs # Pairwise distances, depth assignment, LCA tables
  robinson_foulds.rs  # Robinson-Foulds distance
  surgery.rs          # SPR moves, ancestry checks
  induced_transfers.rs# Ghost length / induced transfer analysis
  bindings_common/    # Shared validation for Python + R
  python/             # PyO3 bindings
    training/         # ML tensor pipeline (extraction, tensors, collation)
  r/                  # extendr bindings (subfiles are include!()d into mod.rs)
  external/           # External tool integration (ALERax)
```

## Module Size Limits

Keep individual source files under **1500 lines**. When a module grows beyond this:

1. Split into a directory module (`mod.rs` + submodules)
2. Use `pub(crate)` or `pub(super)` for internal contracts between submodules
3. Re-export public items from `mod.rs` to preserve the external API

Two files are currently over the limit and should be split before taking on
significant new code:

- `induced_transfers.rs` (~2160 lines)
- `external/alerax.rs` (~1610 lines)

Approaching the limit: `python/species_tree.rs` (~1480 lines).

## Ownership Boundaries

| Area | Description |
|------|-------------|
| `node/` | Core data structures. Changes here affect everything -- test thoroughly. |
| `simulation/` | BD and DTL algorithms. Must maintain deterministic output for given seeds. |
| `python/`, `r/` | Language bindings. Must maintain API parity (see `tests/api_parity.rs`). |
| `bindings_common/` | Shared binding logic. Changes must work for both Python and R. |
| `io/` | File format parsing/writing. Preserve round-trip fidelity. |

## Coding Conventions

### Error Handling

- **Public functions** return `Result<_, RustreeError>`. Some modules still
  return `Result<_, String>`; see `docs/KNOWN_ISSUES.md` for which. New code
  should use `RustreeError`, and touching an unmigrated function is a good
  moment to migrate it.
- **Never panic** in library code. Use `Result` instead of `unwrap()`, `expect()`, or `assert!()`.
  Where a checked `try_*` constructor exists (`RecTree::try_new`,
  `LcaTable::try_new`), prefer it over the panicking variant.
- Input validation uses `RustreeError::Validation`.
- Tree structure errors use `RustreeError::Tree`.
- Parse failures use `RustreeError::Parse`.
- See `src/error.rs` for the full variant list.

### Python / R Binding Parity

Both bindings should expose the same core features. When adding a new feature:

1. Implement the core logic in a non-binding module
2. Add a shared validator/helper to `bindings_common/` if needed
3. Expose in both `python/` and `r/`
4. Add a test case to `tests/api_parity.rs`

### Performance

- Run benchmarks before and after changes to comparison/sampling hotspots:
  ```bash
  cargo bench --bench comparison_sampling_benchmarks
  ```
- Use `criterion` for benchmarks (see `benches/`).
- Avoid O(n^2) or worse algorithms for operations that may run on trees with 1000+ nodes.

### Testing

- All public functions need tests.
- Use deterministic seeds for simulation tests to ensure reproducibility.
- Edge cases (single-node trees, empty inputs) are covered in `tests/edge_cases.rs`.
- Seeded reproducibility is covered in `tests/snapshot_tests.rs`.
- API parity between Python and R is verified in `tests/api_parity.rs`.
- Tests must write to `tempfile::tempdir()`, never to the repository root.
- Prefer a fixed seed that guarantees the condition you want over
  `pytest.skip(...)` when a simulated outcome is not what the test needed — a
  skipped test asserts nothing.

`cargo test` does not run everything. The Python suite (`pytest tests/python/`)
needs a wheel built with `maturin build --features extension-module` and
installed first. The R scripts in `tests/r/` need a release shared library and
are run manually, e.g. `Rscript tests/r/test_species_tree.R`.

## Pull Request Checklist

- [ ] `cargo test` passes
- [ ] `cargo clippy -- -D warnings` passes
- [ ] `cargo check --features python` passes
- [ ] `cargo check --features r` passes
- [ ] `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps` passes
- [ ] New public functions have doc comments
- [ ] No new file exceeds 1500 lines, and no existing file is pushed further over
- [ ] If adding a binding feature, both Python and R are updated
