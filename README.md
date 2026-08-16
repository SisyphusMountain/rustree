# rustree

rustree is a Rust library for phylogenetic tree simulation, reconciliation, sampling, and export. The crate is library-first, with optional Python bindings via PyO3/maturin and contributed R bindings via extendr.

## Status

The current release line is `0.1.x`. Core Rust APIs are usable but still evolving; Python and R bindings are source-build oriented until packaging is published. Treat public APIs as pre-1.0 and pin exact versions for reproducible workflows.

## Install and Build Matrix

| Target | Command |
| --- | --- |
| Rust library | `cargo build --release` |
| Rust tests | `cargo test` |
| Python binding checks | `cargo check --features python` |
| Python editable install | `maturin develop --release --features python-extension-module` |
| Python wheel | `maturin build --release --features python-extension-module` |
| R shared library | `cargo build --release --no-default-features --features r` |

Notes:

- The `python` feature is for compiling Rust-side Python binding code.
- The `python-extension-module` feature is for packaging/importable Python extension modules with maturin.
- The R bindings are contributed scripts in `R/`, not a formal R package.
- Avoid combining Python extension and R builds unless you have checked the target platform's dynamic-linking requirements.

## Quick Rust Example

```rust
use rand::SeedableRng;
use rand::rngs::StdRng;
use rustree::{bd, dtl};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut rng = StdRng::seed_from_u64(42);
    let (species_tree, _bd_events) = bd::simulate_bd_tree_bwd(10, 1.0, 0.3, &mut rng)?;

    let config = dtl::DTLConfig::per_gene(0.5, 0.2, 0.3)?;
    let (gene_tree, _dtl_events) =
        dtl::simulate_dtl_with_config(&species_tree, &config, 1, true, &mut rng)?.single()?;

    println!("species nodes: {}", species_tree.len());
    println!("extant genes: {}", dtl::count_extant_genes(&gene_tree));
    Ok(())
}
```

## Quick Python Example

```python
import rustree

species_tree = rustree.simulate_species_tree(n=10, lambda_=1.0, mu=0.3, seed=42)
gene_tree = species_tree.simulate_dtl(
    lambda_d=0.5,
    lambda_t=0.2,
    lambda_l=0.3,
    require_extant=True,
    seed=43,
)

print(species_tree.num_leaves())
print(gene_tree.count_events())
gene_tree.save_xml("gene_tree.recphyloxml")
```

## Quick R Example

```r
dyn.load("target/release/librustree.so") # use .dylib on macOS, .dll on Windows
source("R/rustree.R")

sp_tree <- simulate_species_tree(10L, 1.0, 0.3, seed = 42L)
gene_tree <- simulate_dtl(
  sp_tree,
  lambda_d = 0.5,
  lambda_t = 0.2,
  lambda_l = 0.3,
  require_extant = TRUE,
  seed = 43L
)

tree_num_leaves(sp_tree)
gene_tree_num_extant(gene_tree)
```

## External Tools

- ALERax integration is available for reconciliation workflows that call an installed `alerax` executable. See [docs/ALERAX_INTEGRATION.md](docs/ALERAX_INTEGRATION.md).
- SVG rendering helpers use the external `thirdkind` command when visualization methods are called. Install it with `cargo install thirdkind`.

## Test Commands

```bash
cargo test                      # core library
cargo test --features python    # Rust-side Python binding tests
cargo test --features r         # Rust-side R binding tests (needs R installed)
```

The Python and R test suites are not run by Cargo:

```bash
# Python: build and install the extension first
maturin build --release --features python-extension-module
pip install --force-reinstall target/wheels/*.whl
pytest tests/python/

# R: build the shared library first
cargo build --release --no-default-features --features r
Rscript tests/r/test_species_tree.R
```

Some tests depend on optional tools, language runtimes, or external datasets. Tests marked `#[ignore]` are either long-running benchmarks (run them with `-- --ignored --nocapture`) or need external WP2 data, located through the `RUSTREE_WP2_DATA` environment variable.

## Documentation

**Users**

- [Python API reference](docs/PYTHON_API.md)
- [Python tutorial](docs/PYTHON_TUTORIAL.md)
- [R tutorial](docs/R_TUTORIAL.md)
- [RecPhyloXML format](docs/RECPHYLOXML.md)
- [ALERax integration](docs/ALERAX_INTEGRATION.md)
- [Lineage-through-time plots](docs/LTT_PLOTS.md)

**Contributors**

- [Architecture](docs/ARCHITECTURE.md) -- core concepts and module map
- [Contributing](CONTRIBUTING.md)
- [Known issues](docs/KNOWN_ISSUES.md)
- [Source module map](src/README.md)
- [Performance profiling](docs/PERFORMANCE_PROFILING.md)
- [Newick serialization performance](docs/NEWICK_SERIALIZATION_PERFORMANCE.md)

## License

MIT. See [LICENSE](LICENSE).
