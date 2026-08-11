# rustree Source Map

This directory contains the Rust library implementation. Public APIs are exposed from `lib.rs`; optional language bindings are feature-gated.

For the concepts behind these modules — the two tree representations, the
`RecTree` reconciliation model, and how the binding layers fit together — see
[docs/ARCHITECTURE.md](../docs/ARCHITECTURE.md).

## Core Types

- `node/`: tree data structures (`Node`, `FlatTree`, `RecTree`, `GeneForest`), traversal helpers, and `Node`/`FlatTree` conversion. RecPhyloXML parsing lives in `io/` and is re-exported here.
- `newick/`: Newick parser and serializer.
- `topology.rs`: unrooted topology and shape keys, with hashes.
- `error.rs`: shared `RustreeError` type.

## Simulation

- `simulation/bd/`: birth-death species tree simulation and event extraction.
- `simulation/dtl/`: duplication-transfer-loss gene tree simulation, including per-gene-copy and per-species rate models.

## Analysis and Tree Operations

- `comparison.rs`: tree comparison utilities.
- `metric_functions.rs`: pairwise distance and LCA-based metrics.
- `robinson_foulds.rs`: Robinson-Foulds topology distance.
- `sampling.rs`: species tree and reconciled gene tree sampling.
- `surgery.rs`: clade removal and related tree editing helpers.
- `topology.rs`: rooted/unrooted topology keys and shape hashing.
- `induced_transfers.rs`: induced transfer projection and summary helpers.

## I/O and External Tools

- `io/`: CSV and RecPhyloXML writers.
- `external/alerax.rs`: ALERax process integration and result parsing.

## Bindings

- `bindings_common/`: shared conversion and validation helpers for language bindings.
- `python/`: PyO3 bindings, enabled with the `python` feature for Rust-side checks and the `python-extension-module` feature for Python extension builds.
- `r/`: extendr bindings, enabled with the `r` feature.
