# Examples

Laid out by language. Only the `.rs` files at this level are compiled by Cargo;
everything else lives in a subdirectory so `cargo run --example` shows a usable
list rather than a mix of four languages.

## Rust — run with `cargo run --release --example <name>`

| Example | What it shows |
|---|---|
| `tree_traversal.rs` | Walking a tree in the different traversal orders |
| `dtl_to_xml.rs` | Simulating a gene family and writing RecPhyloXML |
| `parse_recphyloxml.rs` | Reading a reconciliation back in |
| `parse_separate_files.rs` | Reading a Newick species tree plus a gene-tree XML |
| `max_throughput_with_xml.rs` | Streaming many families straight to files |
| `profile_simple.rs` | A minimal workload to run a profiler against |
| `bd_million_benchmark.rs` | Birth-death simulation scaled to a million leaves |
| `topology_hash_benchmark.rs` | Timing the canonical topology hash |
| `dtl_benchmark.rs` | Per-gene against per-species DTL timing |
| `paper_benchmark.rs` | The measurements used in the manuscript |

Repeatable timing sweeps belong in `benches/` (`cargo bench`), not here. These
are for showing how the API is used, and for having something concrete to
profile.

## Python — `examples/python/`

Requires the module to be importable:

```bash
maturin develop --features python
python examples/python/bd_events_example.py
```

## R — `examples/r/`

Requires the shared library, built with the `r` feature specifically:

```bash
cargo build --release --features r
Rscript examples/r/ape_conversion_example.R
```

`full_pipeline.R` and `r_walkthrough.R` load the library by a path relative to
the working directory, so run them from the repository root.

## Notebooks — `examples/notebooks/`

Committed without cell outputs, so a re-run does not produce a large diff. Run
them yourself to see the figures.
