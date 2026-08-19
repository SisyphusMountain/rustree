# Rustree Architecture

Rustree is a phylogenetic tree simulation and reconciliation library written in
Rust, with optional Python (PyO3) and R (extendr) bindings. This document
describes how the crate is laid out and the handful of concepts a newcomer needs
before reading the source.

## Contents

- [Core concepts](#core-concepts)
- [Module map](#module-map)
- [Feature flags](#feature-flags)
- [Data flow](#data-flow)
- [Binding layers](#binding-layers)
- [Error handling](#error-handling)
- [Key design decisions](#key-design-decisions)
- [Known limitations](#known-limitations)

---

## Core concepts

### Two tree representations

The crate carries a single representation of a phylogenetic tree, and every API
takes it.

`FlatTree` / `FlatNode` (`src/node/mod.rs`) is the **index-based** form: all
nodes live in one `Vec`, and parent/child links are `Option<usize>` indices into
that vector.

```rust
pub struct FlatTree {
    nodes: Vec<FlatNode>,
    root: usize,
}

pub struct FlatNode {
    pub name: String,
    pub left_child: Option<usize>,
    pub right_child: Option<usize>,
    pub parent: Option<usize>,
    pub depth: Option<f64>,
    pub length: f64,
    pub bd_event: Option<BDEvent>,
}
```

`FlatTree::try_new` is the construction boundary. It rejects zero-node trees,
out-of-range roots, and unnamed singleton leaves. Callers inspect the arena via
`nodes()`, `node(index)`, and `root()`; topology mutation remains internal so
these invariants cannot be bypassed through the public API.

**Why an arena.** Everything — parsing, simulation, sampling, comparison,
metrics, reconciliation, I/O, and both binding layers — works on `FlatTree`.
`FlatNode` carries a `parent` index, which is what makes upward traversal (LCA,
ancestry checks, depth accumulation) possible without a separate parent map.

A recursive `Node` type existed until the Newick reader was rewritten to build
the arena directly. It was removed: every traversal over a `Box`-linked tree
consumes call stack proportional to depth, which put a hard ceiling on tree size
and turned malformed input into a process abort rather than an error. All
traversals in the crate are now iterative.

**Depths are optional and can be invalidated.** `depth` is `None` until
`assign_depths()` is called (`src/metric_functions.rs`). Operations that restructure a tree — notably induced
subtree extraction in `src/sampling.rs` — deliberately reset `depth` to `None`,
because collapsing intermediate nodes changes distances from the root. Callers
that need depths must re-run `assign_depths()` on the result.

### The reconciliation model: `RecTree`

`RecTree` (`src/node/rectree.rs`) is a gene tree reconciled against a species
tree. It is the central type for DTL simulation, RecPhyloXML I/O, and ALERax
integration.

```rust
pub struct RecTree {
    pub species_tree: Arc<FlatTree>,
    pub gene_tree: FlatTree,
    pub node_mapping: Vec<Option<usize>>,
    pub event_mapping: Vec<Event>,
    pub dtl_events: Option<Vec<DTLEvent>>,
}
```

`node_mapping` and `event_mapping` are **parallel vectors indexed by gene-tree
node index**, both the same length as `gene_tree.nodes`:

- `node_mapping[i]` is the species-tree node index that gene node `i` sits on.
  It is `Option<usize>` because the mapping can be genuinely unknown — e.g. after
  pruning or sampling operations that drop species-tree nodes.
- `event_mapping[i]` is the `Event` at gene node `i`: `Speciation`,
  `Duplication`, `Transfer`, `Loss`, or `Leaf`.

Constructors validate that both vectors match the gene tree's node count and
that every `Some(species_idx)` is in bounds for the species tree.

The species tree is held behind `Arc`, so a batch of gene trees simulated on one
species tree shares a single copy of it. `GeneForest`
(`src/node/gene_forest.rs`) formalises that: one `Arc<FlatTree>` species tree
plus a `Vec<RecTree>` that all point at it, which makes cloning a forest O(n) in
gene trees and O(1) in the species tree.

`dtl_events` holds the detailed event log when the tree came from simulation;
it is `None` for trees parsed from files or produced by sampling.

---

## Module map

```
src/
├── lib.rs                      # Crate root: module declarations + core re-exports
├── error.rs                    # RustreeError enum and From conversions
├── debug.rs                    # diffed_flat_tree_table: side-by-side FlatTree diff for debugging
├── topology.rs                 # UnrootedTopologyKey / UnrootedShapeKey + hashes
│
├── node/                       # Core tree data structures
│   ├── mod.rs                  # FlatNode, FlatTree, TraversalOrder + re-exports
│   ├── lookup.rs               # Read-only FlatTree lookup helpers
│   ├── naming.rs               # Internal-name generation and topology-based name transfer
│   ├── iter.rs                 # FlatTreeIter, FlatTreeIndexIter, FlatTreeState
│   ├── traits.rs               # HasName trait; read-only Index impl for FlatTree
│   ├── rectree.rs              # Event enum, RecTree + checked constructors
│   └── gene_forest.rs          # GeneForest (one species tree, many gene trees)
│
├── newick/                     # Newick format (hand-written, non-recursive)
│   ├── mod.rs                  # re-exports parse_newick
│   ├── scanner.rs              # parse_newick: iterative reader -> FlatTree
│   └── writer.rs               # FlatTree::to_newick / to_newick_record
│
├── simulation/
│   ├── mod.rs
│   ├── utils.rs                # draw_waiting_time (shared by BD and DTL)
│   ├── bd/                     # Birth-death process
│   │   ├── mod.rs
│   │   ├── simulation.rs       # simulate_bd_tree_bwd
│   │   ├── events.rs           # generate_events_from_tree, generate_events_with_extinction
│   │   └── types.rs            # BDEvent, TreeEvent
│   └── dtl/                    # Duplication-Transfer-Loss
│       ├── mod.rs              # DTLConfig, BranchDTLRates, public entry-point re-exports
│       ├── gillespie.rs        # DTLMode; the single shared Gillespie loop
│       ├── utils.rs            # Simulation preparation, transfer-recipient selection,
│       │                       #   finalization, count_events / count_extant_genes
│       ├── entry.rs            # simulate_dtl: the single entry point
│       ├── stream.rs           # DtlSimIter (lazy, one gene tree at a time)
│       ├── state.rs            # SimulationState (mutable state during a run)
│       └── event.rs            # DTLEvent + CSV row formatting
│
├── io/                         # Serialization
│   ├── mod.rs
│   ├── csv.rs                  # save_bd_events_to_csv, save_dtl_events_to_csv
│   ├── recphyloxml.rs          # RecPhyloXML reading (+ local ParseError type)
│   ├── rectree_xml.rs          # RecPhyloXML writing + RecTree::from_xml_file
│   ├── rectree_newick.rs       # RecTree::from_newick_annotations (+ ReconciliationError)
│   └── rectree_csv.rs          # RecTreeColumns + RecTree CSV export
│
├── sampling.rs                 # Induced subtree extraction, leaf lookup, LCA, LCA maps
├── comparison.rs               # Topology equality + clade-based reconciliation comparison
├── metric_functions.rs         # DistanceType, assign_depths, pairwise distances, LCA tables
├── robinson_foulds.rs          # Unrooted Robinson-Foulds distance
├── surgery.rs                  # is_ancestor, spr_topology (SPR moves)
├── induced_transfers.rs        # Ghost lengths, transfer projection onto sampled trees
│
├── bindings_common/            # Shared validation/helpers for Python and R
│   └── mod.rs
│
├── python/                     # PyO3 bindings (feature = "python")
│   ├── mod.rs                  # Module registration + PyResult-converting helpers
│   ├── species_tree.rs         # PySpeciesTree, PySpeciesNode, PySpeciesTreeIter
│   ├── gene_tree.rs            # PyGeneTree, PyInducedTransfer, from_reconciliation
│   ├── forest.rs               # PyGeneForest, PyAleRaxForestResult, PySkippedAleRaxFamily
│   ├── reconciliation.rs       # PyReconciliationComparison, PyMultiSampleComparison
│   ├── alerax.rs               # PyAleRaxResult, reconcile_with_alerax
│   ├── sim_iter.rs             # PyDtlSimIter
│   └── types.rs                # PyEventCounts, PyReconciliationStatistics
│
├── r/                          # extendr bindings (feature = "r")
│   ├── mod.rs                  # extendr_module! + include!() of the subfiles below
│   ├── conversions.rs          # R <-> Rust data conversion (regular `mod`, not include!)
│   ├── species.rs              # Species/gene tree operations, ape interop
│   ├── dtl.rs                  # DTL simulation entry points
│   ├── io.rs                   # File export
│   ├── viz.rs                  # SVG visualization via thirdkind
│   ├── sampling.rs             # Sampling operations
│   ├── analysis.rs             # Pairwise distances, RecPhyloXML parsing, induced transfers
│   ├── streaming.rs            # Streaming DTL simulation directly to files
│   └── helpers.rs              # Internal helpers (RNG, parsing, branch-rate construction)
│
└── external/                   # External tool integration
    ├── mod.rs
    └── alerax.rs               # ALERax process invocation + result parsing
```

---

## Feature flags

| Feature                   | Enables                                              |
|---------------------------|------------------------------------------------------|
| (default)                 | Core library only                                    |
| `python`                  | PyO3 + NumPy; compiles the Rust-side binding code    |
| `extension-module`        | `python` + `pyo3/extension-module`                   |
| `python-extension-module` | Alias for `extension-module`; used by maturin        |
| `r`                       | extendr (`extendr-api` + `extendr-engine`)           |

The crate type is `["cdylib", "rlib"]` unconditionally.

The `python` / `extension-module` split matters: `pyo3/extension-module` tells
PyO3 not to link `libpython`, which is correct for a Python extension but breaks
plain `cargo test` on platforms that need those symbols resolved in the test
binary. So Rust-side tests use `--features python`, and maturin builds use
`--features python-extension-module` (see `pyproject.toml`).

---

## Data flow

```
Newick text ──parse_newick()─────────────────────────────────> FlatTree
                                                                 │
simulate_bd_tree_bwd() ─────────────> (FlatTree, Vec<TreeEvent>) ┤
                                                                 │
                                                assign_depths() ─┤
                                                                 │
                       simulate_dtl(&tree, &DTLConfig)│
                                                                 ▼
                                                (RecTree, Vec<DTLEvent>)
                                                                 │
RecPhyloXML file ──parse_recphyloxml()──> (species FlatTree,     │
                                           gene FlatTree,        │
                                           node_mapping,         │
                                           event_mapping) ───────┤
                                                                 │
ALERax ──alerax::reconcile()──> RecTree samples ─────────────────┤
                                                                 │
2 Newick strings + node->species / node->event maps              │
        ──RecTree::from_newick_annotations()──> RecTree ─────────┤
                                                                 │
                                     ┌───────────────────────────┴─────────┐
                                     ▼                    ▼                ▼
                              to_newick()          RecPhyloXML         CSV export
                                                   (rectree_xml)     (io/csv, rectree_csv)
```

Note that `parse_recphyloxml` returns the four `RecTree` components as a tuple
rather than a `RecTree`, so callers assemble the `RecTree` (via a checked
constructor) themselves. `RecTree::from_newick_annotations` (in
`io/rectree_newick.rs`) does that assembly itself — it is the entry point for
callers holding an event trace rather than an XML document, and it backs the
`rustree.from_reconciliation` Python function.

### DTL simulation internals

Both DTL models — per-gene-copy and per-species — share one chronological
Gillespie event loop in `dtl/gillespie.rs`, selected by the `DTLMode` enum:

- **`PerGene`**: the total event rate is summed over gene copies, so it scales
  with the number of copies; a copy is then drawn uniformly.
- **`PerSpecies`** (Zombi-style): the total event rate is summed over alive
  species; a species is drawn first, then a gene copy within it. The proposed
  event fails if the drawn species currently holds no gene copies.

Everything derivable from the species tree and the rate table — origin start
times, per-branch total rates, per-interval sums, optional LCA depth tables for
assortative transfer — is computed once by `prepare_simulation` in `dtl/utils.rs`
and handed to the loop as a `PreparedDtlRuntime`, so repeated simulations on the
same species tree pay that cost once. `dtl/utils.rs` also owns transfer-recipient
selection (uniform and assortative) and `finalize_simulation`, which turns the
finished `SimulationState` into a `RecTree`.

Rates come from `DTLConfig` (`dtl/mod.rs`), either as three scalars applied
tree-wide or as a `BranchDTLRates` table with per-species-branch duplication,
transfer, and loss rates plus a categorical origination distribution over
branches. Both are validated on construction.

`DtlSimIter` (`dtl/stream.rs`) wraps all of this in a lazy iterator that yields
one gene tree at a time, so batch runs never hold every tree in memory.

---

## Binding layers

Both binding layers are thin. The rule is that **algorithms live in the core
modules, argument validation lives in `bindings_common`, and the binding files
only translate types and errors.**

`bindings_common/mod.rs` holds the logic that would otherwise be written twice:

| Helper                          | Purpose                                                |
|---------------------------------|--------------------------------------------------------|
| `validate_dtl_rates`            | Non-negative D/T/L rates (delegates to `DTLConfig`)     |
| `validate_replacement_transfer` | `replacement_transfer` probability within `[0, 1]`      |
| `parse_distance_type`           | `"topological"` / `"metric"` string → `DistanceType`    |
| `extract_extant_gene_tree`      | Strip loss nodes, keep `Event::Leaf` leaves             |
| `is_leaf`                       | Childless-node predicate                                |
| `digit_width`                   | Zero-padding width for generated filenames              |
| `init_rng`                      | `StdRng` from an optional seed                          |

All of these return `Result<_, RustreeError>`.

**Python** (`src/python/`) wraps each `bindings_common` function in a
`pub(crate)` shim in `python/mod.rs` that maps `RustreeError` to `PyValueError`,
so the `#[pymethods]` bodies stay free of error-conversion noise. PyO3 imposes
no module-scope constraint, so `python/` is a normal Rust module tree with real
submodules; `mod.rs` only registers classes and free functions on the
`#[pymodule]`.

**R** (`src/r/`) cannot do that. The `extendr_module!` macro requires every
`#[extendr]` item to be visible in one module scope, so `r/mod.rs` pulls the
per-topic files in with `include!()` rather than `mod`. They are therefore *not*
independent modules — they are textual fragments of `r/mod.rs`, which is why
they carry no `mod.rs`-style headers and share `r/mod.rs`'s imports.
`r/conversions.rs` is the exception: it is a real `mod` because it exports plain
helper functions rather than `#[extendr]` items. R-side errors are converted
through `From<RustreeError> for extendr_api::Error`.

Feature-gated `From<RustreeError>` impls for `PyErr` and `extendr_api::Error`
live in `src/error.rs`.

---

## Error handling

`RustreeError` (`src/error.rs`) is the crate's error type. Variants:

| Variant                                            | Used for                                    |
|----------------------------------------------------|---------------------------------------------|
| `Parse`                                            | Newick / RecPhyloXML parse failures          |
| `Validation`                                       | Invalid parameters or input values           |
| `Index`                                            | Out-of-bounds node index or missing mapping  |
| `Tree`                                             | Structural problems (missing root, bad topology) |
| `Simulation`                                       | DTL failures (no valid recipient, retries exhausted) |
| `Io`                                               | Wraps `std::io::Error`                       |
| `Xml`                                              | quick-xml failures                           |
| `ExternalTool`                                     | ALERax and other subprocess failures         |
| `MissingDepth` / `InvalidDepth` / `InvalidLength`  | Operations needing usable depths or lengths; carry the operation name, node index, and node name |

Migration to `RustreeError` is **incomplete**. Some modules still return
`Result<_, String>`, and `io/recphyloxml.rs` has its own `ParseError` enum with a
`From` conversion into `RustreeError`. New code should return `RustreeError`.
See [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for the current migration status.

---

## Key design decisions

- **`FlatTree` is the only representation.** Contiguous storage, cheap index
  arithmetic, and a `parent` index for upward traversal. There is no recursive
  tree type: the Newick reader builds the arena directly.
- **No traversal recurses on tree depth.** Reading, writing, comparing and
  measuring trees all use an explicit stack. Depth is bounded by heap, not by
  the call stack, and a malformed arena yields an error rather than a crash.
- **Species trees are shared via `Arc`.** `RecTree` and `GeneForest` both hold
  `Arc<FlatTree>`, so simulating a thousand gene trees on one species tree does
  not clone the species tree a thousand times.
- **`Option<f64>` depths, not sentinel values.** An unassigned depth is `None`,
  and structural edits reset depths to `None` rather than leaving a stale number
  behind.
- **One Gillespie loop, two modes.** Per-gene and per-species DTL differ only in
  how the total rate is computed and how the affected gene copy is chosen, so
  they share a single loop parameterised by `DTLMode`.
- **Simulation setup is precomputed once.** `prepare_simulation` hoists all
  species-tree-derived work out of the event loop into a `PreparedDtlRuntime`.
- **R bindings use `include!()`** because `extendr_module!` requires one module
  scope; Python bindings are ordinary submodules because PyO3 does not.
- **Library code does not print.** Diagnostics go through the `log` crate.

---

## Known limitations

These are the significant gaps a contributor should know about before planning
work. Item-level tracking with source references lives in
[KNOWN_ISSUES.md](KNOWN_ISSUES.md).

**Birth-death simulation.** Only constant birth and death rates are supported,
via the backward-time algorithm of Stadler. There is no forward-time simulator
and no time-varying or rate-shift model. Adding algorithms in the style of
TreeSim or Tapestree.jl, plus species-tree analysis tooling (maximum-likelihood
birth-death parameter estimation, lineage-through-time plots), is the natural
next step.

**Newick support is a useful subset, not the full format.** The grammar handles
named and unnamed leaves, optional branch lengths, and quoted labels, but
rejects every whitespace character. It does **not** support polytomies: the grammar accepts an internal node
with any number of children, but the parser rejects more than two with an
explicit `Non-binary node detected` error, because `Node` and `FlatNode`
hard-code `left_child` / `right_child`. Supporting polytomies means changing
those structs, not just the grammar. `[...]` comments are also unsupported.

**DTL helper consolidation is unfinished.** The per-gene and per-species entry
points still repeat their setup sequence (validate rates, generate species
events, compute the time subdivision and contemporaneity, optionally precompute
LCA depths, build the iterator). New code should route through the existing
shared helpers — `prepare_simulation`, the `bindings_common` validators — rather
than re-implementing a step ad hoc.

**Error-type migration is partial.** See [Error handling](#error-handling).

**Panicking constructors remain the default at some call sites.** Checked
`try_*` constructors exist for `RecTree` and `LcaTable`, but the panicking
`new` variants are still what most internal callers use.
