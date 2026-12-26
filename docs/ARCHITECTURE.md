# Rustree Architecture

## Overview

Rustree is a phylogenetic tree simulation and reconciliation library written in Rust, with Python (PyO3) and R (extendr) bindings.

## Module Map

```
src/
├── lib.rs                    # Public API facade
│
├── node/                     # Core tree data structures
│   ├── mod.rs                # FlatTree, FlatNode, Node
│   ├── iter.rs               # Tree traversal iterators
│   ├── traits.rs             # Shared traits (TreeNode)
│   ├── conversion.rs         # FlatNode <-> Node, remapping
│   ├── view.rs               # Shared traversal of stored trees and histories
│   ├── rectree.rs            # RecTree (reconciled gene tree)
│   └── gene_forest.rs        # GeneForest (multi-gene-tree container)
│
├── newick/                   # Newick format parsing (pest grammar)
│   ├── parser.rs             # parse_newick()
│   └── newick.pest           # PEG grammar
│
├── simulation/               # Tree generation
│   ├── bd/                   # Birth-Death process
│   │   ├── simulation.rs     # simulate_bd_tree(), simulate_bd_tree_bwd()
│   │   ├── events.rs         # Event extraction
│   │   └── types.rs          # BDEvent, TreeEvent
│   └── dtl/                  # DTL (Duplication-Transfer-Loss)
│       ├── gillespie.rs      # Shared Gillespie loop
│       ├── copies.rs         # Live copies and integer rank selection
│       ├── weights.rs        # Branch-rate sums and weighted selection
│       ├── timeline.rs       # Species intervals and transfer recipients
│       ├── per_gene.rs       # Per-gene-copy model
│       ├── per_species.rs    # Per-species model (Zombi-style)
│       ├── stream.rs         # DtlSimIter (lazy iterator)
│       ├── parallel.rs       # Seeded Rayon batches
│       ├── state.rs          # SimulationState and completed DtlHistory
│       ├── state/view.rs     # Gene topology from a history
│       ├── event.rs          # DTLEvent
│       └── utils.rs          # Preparation and event counting
│
├── io/                       # I/O and serialization
│   ├── csv.rs                # CSV event export
│   ├── recphyloxml.rs        # RecPhyloXML parsing
│   ├── rectree_xml.rs        # RecTree XML serialization
│   └── rectree_csv.rs        # RecTree CSV I/O
│
├── error.rs                  # RustreeError, the crate's error type
├── debug.rs                  # Flat-tree table printing, for diagnosing tests
├── sampling.rs               # Induced subtree extraction, LCA
├── comparison.rs             # Reconciliation comparison metrics
├── metric_functions.rs       # Pairwise distances, depths, LCA tables
├── robinson_foulds.rs        # RF distance
├── topology.rs               # Canonical topology keys and hashes
├── surgery.rs                # SPR topology operations
├── induced_transfers.rs      # Transfer projection onto sampled trees
│
├── bindings_common/          # Shared validation for Python/R
│
├── python/                   # PyO3 bindings
│   ├── mod.rs                # Module registration
│   ├── species_tree.rs       # SpeciesTree
│   ├── species_tree/simulation.rs # Prepared simulations and batches
│   ├── gene_tree.rs          # GeneTree
│   ├── shared_tree.rs        # Shared immutable history or named RecTree
│   ├── compact_forest.rs     # CompactGeneForest
│   ├── from_reconciliation.rs # GeneTree from Newick trees + per-node annotations
│   ├── reconciliation.rs     # Comparison bindings
│   ├── alerax.rs             # ALERax bindings
│   ├── forest.rs             # GeneForest bindings
│   ├── sim_iter.rs           # Streaming DTL iterator
│   └── types.rs              # Type wrappers
│
├── r/                        # extendr R bindings
│   ├── mod.rs                # Module + extendr_module! macro + tests
│   ├── conversions.rs        # R <-> Rust data conversion
│   ├── species.rs            # Species/gene tree operations
│   ├── dtl.rs                # DTL simulation
│   ├── io.rs                 # File I/O
│   ├── viz.rs                # SVG visualization
│   ├── sampling.rs           # Sampling operations
│   ├── analysis.rs           # Metrics, parsing, induced transfers
│   ├── streaming.rs          # Streaming DTL to files
│   └── helpers.rs            # Internal helpers (RNG, parsing)
│
└── external/                 # External tool integration
    ├── alerax.rs             # ALERax reconciliation
    └── thirdkind.rs          # Running thirdkind to draw SVGs
```

## Feature Flags

| Feature   | Enables           | Crate Type |
|-----------|-------------------|------------|
| (default) | Core library only | `rlib`     |
| `python`  | PyO3              | `cdylib`   |
| `r`       | extendr           | `cdylib`   |

## Data Flow

```
Newick ──parse_newick()──> Node ──to_flat_tree()──> FlatTree
simulate_bd_tree_bwd() ──assign_depths()───────────> FlatTree + BD log
simulate_bd_tree() ────────────────────────────────> FlatTree

FlatTree ──prepare once──> calendar ──Gillespie draw──> DtlHistory
    DtlHistory ──> counts, sampling, names, Newick, XML
    DtlHistory ──into_parts()──> RecTree + event log
    DtlHistory ──into_tree()───> RecTree with events and transfer recipients
RecPhyloXML ──parse_recphyloxml()──> RecTree
```

### Preparing a species tree

The calendar stores the times when branches begin and end. Each draw
advances a cursor over those changes and keeps a bit set of living species.
Calendar storage is linear in the species node count. Only distance-weighted
transfers need clade ranges. Sparse or deep queries can also build a shared
lowest-common-ancestor table, which takes `O(n log n)` space.

Scalar rates reuse the same calendar across both models. Branch-specific
rates also specify a distribution for the origin branch. In the per-species
model their interval totals preserve species-index order. Unequal totals
can take quadratic preparation time in the worst case. Equal totals need
only one prefix sum per distinct number of living species.

### Drawing families

The per-gene model draws a living copy by rank. A Fenwick tree tracks
copy counts, with short copy lists stored inline. For sufficiently large
trees with branch rates, a separate sum tree accelerates weighted choices.
The ordered scan resolves draws close to floating-point boundaries.
Per-species proposals choose a living species first and ignore an empty
one. Distance-weighted recipient sampling shares an exponential across
species with a common ancestor relative to the donor, then accumulates
weights in species order. It may still scan every eligible recipient.

Each split assigns the next two gene IDs. The chronological event log
therefore determines the complete topology. Only empty copy buffers are
reused. A draw abandoned at a ceiling discards its unfinished population.
Parallel draws each use their own seed and return in input order.

### Consuming histories

Python shares the immutable species tree and caches its scalar-rate
calendar. A batch releases the GIL during simulation. Each `GeneTree` holds
its own shared reference, so retaining one gene tree allows the rest of the
forest to be freed. Named nodes are constructed once on demand. Counts use
stored totals, and direct exports and pruning can operate on the history.
R batches convert one completed history at a time into the requested list
or `ape` representation. See [performance notes](PERFORMANCE.md) for
workloads that exercise these paths separately.

## Error Handling

`src/error.rs` defines `RustreeError`, the crate's error type. It converts into
both bindings' error types (`pyo3::PyErr` and `extendr_api::Error`), so a failure
raised in the core surfaces as a normal exception in Python and R.

Most of the crate returns `Result<T, RustreeError>`. A minority of functions
still return `Result<T, String>`, including the birth–death entry points.

## Key Design Decisions

- **FlatTree** is the primary representation: contiguous memory, cache-friendly traversal
- **Node** is used for parsing/construction, then converted to FlatTree
- **DTL simulation** uses a shared Gillespie loop with mode dispatch (per-gene vs per-species)
- **R bindings** use `include!()` to keep all `#[extendr]` items in one module scope (required by `extendr_module!` macro)
- **Python bindings** are proper submodules since PyO3 doesn't have this constraint
