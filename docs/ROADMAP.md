# Roadmap and working notes

The author's own notes on what each part of the library still needs. These were
previously scattered as `README.md` files inside `src/`, where they read like
documentation but were really a to-do list. They are collected here unchanged in
substance, so `src/` holds code and this holds intentions.

These are aspirations, not commitments, and not a description of what the code
does today. For that, see [ARCHITECTURE.md](ARCHITECTURE.md).

## AleRax integration (`src/external/alerax.rs`)

Make sure it works properly and that reconciled scenarios come back in the right
format, including all mappings, and that original names can be restored for the
species tree and every gene tree.

Consider the relationship with ale-gpu: possibly integrate the components that
generate the data structures AleRax needs.

## Reconciliation comparison (`src/comparison.rs`)

Not in use yet, so possibly leave alone for now.

## Induced transfers (`src/induced_transfers.rs`)

Needs testing, and R bindings. Worth comparing the number of expected induced
transfers against the number AleRax actually infers.

## Distances and depths (`src/metric_functions.rs`)

The Euler-tour lowest-common-ancestor machinery has not been tested. Note the
file currently holds two separate lowest-common-ancestor implementations
(`LcaTable::lca` and `FlatTree::find_lca`), which should be reconciled into one.

## Sampling (`src/sampling.rs`)

Needs thorough testing. In particular, confirm a species tree and all its gene
trees can be sampled together even when there is no reconciliation.

## Tree surgery (`src/surgery.rs`)

Make sure it works properly and that the Python bindings behave roughly like
ete3. The target workflow is: remove a clade from the species tree and all
associated gene trees, reconcile with AleRax, then get summary statistics easily.

## Newick (`src/newick/`)

Parsing is adequate. Possible improvement: handle more Newick dialects.

## Birth-death simulation (`src/simulation/bd/`)

Only constant rates are supported, using the backward algorithm published by
Tanja Stadler.

Later: implement other algorithms from TreeSim or Tapestree.jl, and add species
tree analysis tools — maximum-likelihood birth-death parameter estimation,
lineage-through-time plots, and similar.

## DTL simulation (`src/simulation/dtl/`)

Both rate models use one Gillespie loop. The [simulation benchmarks](PERFORMANCE.md)
cover the common rate and output combinations. Remaining costs include
scanning distance-weighted recipients and summing heterogeneous per-species
rates in species order. Future changes can use the seeded checks and the
wheel comparison to measure these cases.

## R bindings

Coordinate with Damien.
