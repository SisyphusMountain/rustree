# rustree

Fast simulation and analysis of phylogenetic trees, written in Rust, usable from
Rust, Python and R.

rustree simulates species trees under a birth–death process, evolves gene
families inside them under duplication, transfer and loss, and gives you the
reconciled gene tree — the gene tree together with the record of which species
each gene lived in and which event produced each node. It also reads and writes
the standard reconciliation exchange format (RecPhyloXML), compares
reconciliations against one another, and runs the external
[AleRax](https://github.com/BenoitMorel/AleRax) reconciliation program.

## What it does

- **Species trees** — birth–death simulation, backwards in time to an exact
  number of present-day species. Newick input and output.
- **Gene families** — duplication / transfer / loss simulation inside a species
  tree, with either one rate set for the whole tree or a separate rate set per
  branch. Transfers can optionally replace the recipient's copy.
- **Reconciled gene trees** — every gene node carries the species it belongs to
  and its event type (speciation, duplication, transfer, loss, or a present-day
  gene).
- **Sampling** — cut a tree down to the present-day species, to a named subset,
  or to a random fraction, and carry the reconciliation along with it.
- **Comparison** — Robinson–Foulds distances, topology hashes, and
  node-by-node scoring of an inferred reconciliation against the true one.
- **Formats** — Newick, RecPhyloXML, CSV event tables, NumPy arrays and Arrow tables.
- **Ghost lineages and induced transfers** — work out what a transfer looks like
  after the species that carried it have been dropped from the tree.

## Install

### Python

The Python distribution is named `rustree-phylo`. Import it as `rustree`.
For a release available on your package index, use

```bash
pip install rustree-phylo
pip install "rustree-phylo[dataframe]"    # labeled pandas tables
pip install "rustree-phylo[numpy]"        # numeric arrays
pip install "rustree-phylo[arrow]"        # NumPy and PyArrow
pip install "rustree-phylo[all]"          # also pandas and matplotlib
```

```python
import rustree
```

From a checkout, with [maturin](https://www.maturin.rs/):

```bash
pip install maturin
maturin develop --release
```

### Rust

The Cargo package name is `rustree-phylo` and the library name is `rustree`.
For a registry release, use

```toml
[dependencies]
rustree-phylo = "0.1"
```

```rust
use rustree::dtl::simulate_dtl;
```

### R

Build the shared library, then load it in R and source the wrapper functions.

```bash
cargo build --release --features r
```

```r
dyn.load("target/release/librustree.so")   # .dylib on macOS, .dll on Windows
source("R/rustree.R")
```

Build with `--features r` specifically. A library built with `--features python`
exports Python symbols and R will refuse to load it.

## Quick start

### Python

```python
import rustree

# 10 present-day species, speciation rate 1.0, extinction rate 0.3
sp = rustree.simulate_species_tree(n=10, lambda_=1.0, mu=0.3, seed=42)

# Evolve one gene family inside it: duplication, transfer, loss rates
gt = sp.simulate_dtl(lambda_d=0.5, lambda_t=0.2, lambda_l=0.3, seed=123)

print(gt.count_events())
# {'speciations': 22, 'duplications': 12, 'transfers': 4, 'losses': 7, 'leaves': 32}

print(sp.to_newick()[:40])
```

Read event counts by key in the dictionary returned by `count_events()`.

```python
counts = gt.count_events()
print(counts["duplications"], counts["transfers"])
```

The simulated species tree is the *complete* tree, so it contains the lineages
that went extinct as well as the ones that survived. Ask for the present-day
tree explicitly:

```python
sp.num_leaves()               # 12 — includes 2 extinct lineages
sp.sample_extant().num_leaves()  # 10 — exactly the n you asked for
```

Reuse `sp` across families. A batch returns a `GeneForest` and completes
every random draw before returning. For a large run, the iterator keeps
only one family at a time if the caller releases each tree.

```python
forest = sp.simulate_dtl_batch(100, 0.2, 0.2, 0.1, max_alive_copies=None, seed=7)
print(forest[0].count_events())

stream = sp.simulate_dtl_iter(0.2, 0.2, 0.1, n=100, seed=7)
print(sum(tree.num_extant() for tree in stream))
```

For [bulk analysis](docs/PYTHON_API.md#bulk-exports), select columns once
for the whole forest. NumPy returns a dictionary of contiguous arrays.
Arrow uses the same IDs and represents missing values as nulls.

```python
counts = forest.to_numpy(["duplications", "transfers", "losses"], level="family")
print(counts["transfers"].mean())
nodes = forest.to_arrow(["family_id", "node_id", "parent", "event", "depth"])
```

By default, NumPy and Arrow use numeric IDs and event codes. Request
`name` to include gene labels. For a human-readable table, `to_csv()`
returns a pandas DataFrame with all 14 columns. Use `save_csv()` when
you only need the file. It works with the base installation.

```python
gene = forest[0]
nodes = gene.to_numpy(["name", "event", "species_node"])
gene.save_csv("gene.csv")
```

### R

```r
dyn.load("target/release/librustree.so")
source("R/rustree.R")

sp <- simulate_species_tree(10L, 1.0, 0.3, seed = 42L)
gt <- simulate_dtl(sp, 0.5, 0.2, 0.3, seed = 123L)

tree_num_leaves(sp)
tree_to_newick(sp)

# Convert to an ape phylo object for plotting and downstream analysis
library(ape)
plot(as_ape_phylo(sp))
```

### Rust

```rust
use rand::{rngs::StdRng, SeedableRng};
use rustree::bd::simulate_bd_tree;
use rustree::dtl::simulate_dtl;

let mut rng = StdRng::seed_from_u64(42);

// 10 present-day species; speciation rate 1.0, extinction rate 0.3
let species_tree = simulate_bd_tree(10, 1.0, 0.3, &mut rng)?;

// One gene family inside it: duplication, transfer and loss rates
let origin = species_tree.root;
let (rec_tree, events) = simulate_dtl(
    &species_tree, origin, 0.5, 0.2, 0.3, None, None, false, &mut rng,
)?;
println!("{} gene nodes, {} events", rec_tree.gene_tree.nodes.len(), events.len());
```

`simulate_bd_tree` returns a tree with root-relative depths. To keep the
birth–death event log too, use `simulate_bd_tree_bwd` and call
`assign_depths()` on its tree to convert backward ages to depths.

For many families, use `simulate_dtl_iter`. Its `next_history()` method
returns a complete event history that can be counted, sampled or exported
directly. `into_parts()` gives the same tree and separate events as `next()`.
`into_tree()` attaches the event log and transfer recipients to the tree.

## Documentation

| Document | What it covers |
|---|---|
| [docs/PYTHON_TUTORIAL.md](docs/PYTHON_TUTORIAL.md) | Worked walkthrough of the Python API |
| [docs/PYTHON_API.md](docs/PYTHON_API.md) | Python reference |
| [docs/R_TUTORIAL.md](docs/R_TUTORIAL.md) | Worked walkthrough of the R API |
| [docs/RECPHYLOXML.md](docs/RECPHYLOXML.md) | Reading and writing RecPhyloXML |
| [docs/ALERAX_INTEGRATION.md](docs/ALERAX_INTEGRATION.md) | Running AleRax from rustree |
| [docs/LTT_PLOTS.md](docs/LTT_PLOTS.md) | Lineage-through-time plots |
| [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) | How the crate is laid out |
| [docs/PERFORMANCE.md](docs/PERFORMANCE.md) | Choosing a simulation API, timings and reproducible benchmarks |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development workflow and house rules |
| [examples/README.md](examples/README.md) | Runnable examples in Rust, Python and R |
| [docs/ROADMAP.md](docs/ROADMAP.md) | What each part of the library still needs |

`rustree.pyi` carries a docstring for every Python class and method, so editors
and type checkers show the reference inline.

## Development

```bash
cargo test                                  # Rust tests
cargo clippy -- -D warnings                 # lints, as CI runs them
cargo fmt --all --check                     # check formatting
pytest tests/python/                        # Python tests (after maturin develop --release)
```

CI runs the Rust suite against three feature sets (none, `python`, `r`), the
formatter, clippy as an error, a documentation build, and the Python tests.

## License

MIT. See [LICENSE](LICENSE).
