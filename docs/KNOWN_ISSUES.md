# Known Issues

Open items in the rustree codebase, with the source locations that justify them.

This file replaces the sprint-tracking documents that used to live in `docs/`
(`CODE_REVIEW_ACTION_PLAN.md`, `ROBUSTNESS_TEST_COVERAGE_PLAN.md`, and the
superseded reviews under `docs/archive/`). Everything those documents recorded
as *fixed* has been dropped; everything recorded as *open* was re-checked
against the current source, and the items that turned out to already be fixed
were dropped too. What follows is what is genuinely still open.

Line and file references are accurate as of the commit that introduced this
file; treat them as starting points, not guarantees.

---

## Correctness and robustness

### Panicking constructors are still the default at internal call sites

Checked constructors exist but are not what the code actually calls.

- `RecTree::try_new` / `RecTree::try_with_dtl_events` (`src/node/rectree.rs`)
  return `Result<_, RustreeError>`. The panicking `RecTree::new` /
  `RecTree::with_dtl_events` (which `.expect("invalid RecTree mappings")`) are
  still used by `src/comparison.rs`, `src/python/gene_tree.rs`,
  `src/python/training/collation.rs`, `src/node/gene_forest.rs`, and
  `src/induced_transfers.rs`.
- `LcaTable::try_new` exists in `src/metric_functions.rs`; `LcaTable::new` still
  `.expect(...)`s on an empty tree.

Migrating the call sites is the remaining work. This matters more than usual
here: a panic in a `#[pymethods]` or `#[extendr]` body crashes the host
interpreter with no chance to recover.

### Public metric APIs still have panic-based preconditions

In `src/metric_functions.rs`, several public functions panic where a `try_`
twin already exists: `depths_to_lengths` (vs `try_depths_to_lengths`),
`find_contemporaneity` (vs `try_find_contemporaneity`), and `assign_depths`.
`floor_log2` uses a bare `assert!`.

The messages are descriptive (they name `assign_depths()` as the remedy), so
these are documented invariants rather than silent failures — but they are still
panics reachable from binding code.

### `RustreeError` migration is incomplete

Migrated: `src/newick/parser.rs`, `src/sampling.rs`, `src/comparison.rs`,
`src/node/rectree.rs`, `src/node/conversion.rs`, `src/bindings_common/mod.rs`,
`src/induced_transfers.rs`, `src/io/rectree_xml.rs`, `src/simulation/bd/events.rs`,
and all of `src/simulation/dtl/`.

Still returning `Result<_, String>`:

| Module | Scope |
|---|---|
| `src/external/alerax.rs` | ~17 functions |
| `src/metric_functions.rs` | ~10 functions |
| `src/node/gene_forest.rs` | ~5 functions |
| `src/surgery.rs` | 3 functions |
| `src/simulation/bd/simulation.rs` | `simulate_bd_tree_bwd` |

Separately, `src/io/recphyloxml.rs` keeps its own `ParseError` enum with a
`From` conversion into `RustreeError`.

### Missing sample names are silently ignored

`find_leaf_indices_by_names` (`src/sampling.rs`) intersects the requested names
with the tree's leaf names and never reports names that matched nothing.
`extract_induced_subtree_by_names` inherits this, returning `None` only when the
resulting keep-set is empty overall. A typo in one name out of fifty produces a
smaller tree with no diagnostic.

The behaviour needs a decision — strict (error on any unmatched name) or
explicitly permissive (return the unmatched names to the caller) — and then
consistent application across the Rust, Python, and R entry points.

### Visualization uses fixed temporary filenames

Hardcoded names inside the system temp directory, so concurrent calls collide
and failed calls leave stale files:

- `src/r/viz.rs`: `rustree_temp.recphyloxml`, `rustree_temp.svg`
- `src/python/gene_tree.rs`: same two names
- `src/python/species_tree.rs`: `rustree_species_temp.nwk`, `rustree_species_temp.svg`

`tempfile::NamedTempFile` or a per-call `tempdir()` would fix it.

### No `FlatTree::validate()`

There is no way to assert a `FlatTree`'s structural invariants (single root,
consistent parent/child links, no cycles, in-bounds indices). The only related
helper is the private `validate_nonempty` in `src/topology.rs`. Trees arriving
from bindings or from external files are not structurally checked.

---

## API design

### Polytomies are unsupported

`src/newick/newick.pest` accepts an internal node with any number of children,
but `src/newick/parser.rs` rejects more than two with an explicit
`Non-binary node detected` error. The restriction is structural, not syntactic:
`Node` and `FlatNode` hard-code `left_child` / `right_child`, so real polytomy
support means changing those structs and everything that pattern-matches on
them.

`[...]` comments in Newick are also unsupported.

### All struct fields are public

`TreeEvent` (`src/simulation/bd/types.rs`) and `RecTree`
(`src/node/rectree.rs`) expose every field, which fixes their in-memory layout
as part of the public API and blocks future evolution. Accessor methods would
give room to change representation.

### Two modules exceed the documented size limit

`CONTRIBUTING.md` sets a 1500-line ceiling per file. Currently over it:

- `src/induced_transfers.rs` (~2160 lines)
- `src/external/alerax.rs` (~1610 lines)

Approaching it: `src/python/species_tree.rs` (~1480).

### Python bindings expose a subset of the Rust API

Roughly 40% of the Rust surface is reachable from Python. Simulation and
reconciliation coverage is essentially complete; the gaps are in low-level tree
manipulation — `src/surgery.rs` (SPR moves), most of `src/comparison.rs`,
the traversal iterators in `src/node/iter.rs`, the conversion helpers in
`src/node/conversion.rs`, and `src/debug.rs`.

This is partly deliberate — the Python API favours a small ergonomic surface —
so treat it as a design question rather than a straightforward gap to close.

---

## Simulation

### DTL entry points repeat their setup sequence

`src/simulation/dtl/per_gene.rs` and `src/simulation/dtl/per_species.rs` each
re-derive the same preamble: validate rates, generate species events, compute
the time subdivision and contemporaneity, optionally precompute LCA depths, and
construct the iterator. Shared helpers exist (`prepare_simulation`, the
`bindings_common` validators); the entry points should route through them
instead of re-implementing individual steps.

---

## Tests and CI

### No coverage measurement

`.github/workflows/ci.yml` has no coverage job — no `cargo llvm-cov`, no
`pytest-cov`, no baseline. Without one, coverage regressions are invisible.

### R tests do not run in CI

CI runs `cargo test --features r`, which exercises the Rust-side `#[extendr]`
unit tests, but never invokes the standalone scripts in `tests/r/`
(`test_ape_conversion.R`, `test_dtl_batch_entrypoints.R`, `test_gene_tree.R`,
`test_species_tree.R`). Those need a built shared library and are currently
easy to skip unintentionally.

Related: there are no R-specific edge-case or error-path tests — invalid seeds,
invalid DTL rates, RecPhyloXML parse errors, sampling with missing names.

### Python sampling tests skip instead of asserting

All 32 `pytest.skip(...)` calls in `tests/python/` sit in
`tests/python/test_tree_sampling.py`, every one guarding "Not enough extant
genes" / "No extant genes". The tests depend on random simulation outcomes, so
they silently no-op instead of failing. Deterministic fixtures with seeds known
to produce enough extant genes would turn them into real assertions.

### Edge-case coverage gaps

`tests/edge_cases.rs` covers single-node trees, sampling edge cases, malformed
Newick, conversion round-trips, and depth-assignment idempotency.
`tests/bd_tests.rs` covers NaN / infinite *rate* rejection.

Not covered anywhere:

- Very deep trees (recursive traversal and comparison are recursive — stack
  overflow is plausible).
- SPR moves applied to the root.
- All-species-extinct scenarios.
- NaN *depths* (as opposed to NaN input rates).

### Snapshot tests do not use stored fixtures

`tests/snapshot_tests.rs` seeds an RNG, runs a simulation twice, and asserts the
two runs match. That catches nondeterminism but not behavioural drift: a change
to the algorithm still passes, because both sides of the comparison change
together. Golden files committed under `testdata/` would catch drift.

### Tests write into the repository root

`tests/bd_tests.rs` writes `bd_tree_basic.nwk`, `bd_tree_basic_events.csv`,
`bd_tree_pure_birth.nwk`, and `bd_tree_pure_birth_events.csv` into the working
directory. They are removed afterwards, but a failing test leaves them behind
and parallel runs can collide. `tempfile::tempdir()` is the fix.

---

## Lower priority

- **`.expect()` on invariants in production code** (~11 sites:
  `src/node/rectree.rs`, `src/metric_functions.rs`, `src/newick/parser.rs`,
  `src/comparison.rs`, `src/topology.rs`, `src/sampling.rs`,
  `src/simulation/dtl/state.rs`, `src/r/conversions.rs`). All carry descriptive
  messages naming the remedy. Worth converting opportunistically when touching
  the surrounding code.
- **`.unwrap_or()` defaults** (~40 sites). Most are legitimate — the bulk are
  `Option` → `Rint::na()` / `Rfloat::na()` conversions in `src/r/conversions.rs`
  for R's FFI. The ones worth auditing are the fallback family names and
  identity-rename defaults in `src/python/alerax.rs` and
  `src/external/alerax.rs`, where a silent default can look like real data.
- **`.unwrap()` in production code** (~10 sites, concentrated in
  `src/python/gene_tree.rs`, `src/python/training/tensors.rs`, and
  `src/external/alerax.rs`). Each is guarded by a local invariant
  (pre-seeded `HashMap` key, non-empty collection, valid path).
- **O(n²) pairwise outputs.** `pairwise_distances` and the LCA maps are
  inherently quadratic in *output* size, independent of algorithmic efficiency.
  Large trees need either a documented warning or a streaming alternative.
