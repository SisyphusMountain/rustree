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
- **Formats** — Newick, RecPhyloXML, CSV event tables.
- **Ghost lineages and induced transfers** — work out what a transfer looks like
  after the species that carried it have been dropped from the tree.

## Install

### Python

The package is published as `rustree-phylo` (the name `rustree` was already
taken on PyPI) and imported as `rustree`:

```bash
pip install rustree-phylo                 # numpy is installed with it
pip install "rustree-phylo[all]"          # also pandas (tables) and matplotlib (plots)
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

The crate is `rustree-phylo` on crates.io; its library is still named `rustree`:

```toml
[dependencies]
rustree-phylo = "0.1"
```

```rust
use rustree::dtl::simulate_dtl;
```

### R

The R side is a set of wrapper functions, not a formal R package. Build the
shared library, then load it and source the wrappers:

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

`count_events()` returns a **dictionary**, not a tuple. Read it by key:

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
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::simulate_dtl;

let mut rng = StdRng::seed_from_u64(42);

// 10 present-day species; speciation rate 1.0, extinction rate 0.3
let (mut species_tree, _bd_events) = simulate_bd_tree_bwd(10, 1.0, 0.3, &mut rng)?;
species_tree.assign_depths();

// One gene family inside it: duplication, transfer and loss rates
let origin = species_tree.root;
let (rec_tree, events) = simulate_dtl(
    &species_tree, origin, 0.5, 0.2, 0.3, None, None, false, &mut rng,
)?;
println!("{} gene nodes, {} events", rec_tree.gene_tree.nodes.len(), events.len());
```

Both simulation entry points return the tree together with the list of events
that produced it. `assign_depths()` must be called before anything that reads
node depths or branch lengths.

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
| [CONTRIBUTING.md](CONTRIBUTING.md) | Development workflow and house rules |
| [examples/README.md](examples/README.md) | Runnable examples in Rust, Python and R |
| [docs/ROADMAP.md](docs/ROADMAP.md) | What each part of the library still needs |

`rustree.pyi` carries a docstring for every Python class and method, so editors
and type checkers show the reference inline.

## Development

```bash
cargo test                                  # Rust tests
cargo clippy --all-targets -- -D warnings   # lints, as CI runs them
cargo fmt --all                             # formatting, as CI checks it
pytest tests/python/                        # Python tests (after maturin develop --release)
```

CI runs the Rust suite against three feature sets (none, `python`, `r`), the
formatter, clippy as an error, a documentation build, and the Python tests.

## License

MIT. See [LICENSE](LICENSE).
