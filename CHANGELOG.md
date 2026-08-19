# Changelog

All notable user-facing changes for the `0.1.x` release line are tracked here.

## Unreleased

### Newick reader and writer rewritten; the recursive `Node` type is gone

Trees nest arbitrarily deeply now. The previous reader was a recursive-descent
PEG parser, so parse depth was bounded by the call stack: a tree nested past
roughly 4,800 levels aborted the process, and inside the Python extension module
it did so as a bare `SIGSEGV` with no catchable exception. The reader is now a
single-pass iterative scanner and the writer walks the arena with an explicit
stack, so depth is bounded only by heap. Parsing is also substantially faster on
deep input, since the old path built and discarded a recursive intermediate.

Breaking:

- **`parse_newick` returns `FlatTree`, not `Vec<Node>`.** Replace
  `parse_newick(s)?.pop().unwrap().to_flat_tree()` with `parse_newick(s)?`.
- **`Node` is removed**, along with `Node::to_flat_tree`, `FlatTree::to_node`,
  `Node::iter` / `NodeIter`, `HasName for Node`, and the `Node` inherent methods
  `total_length`, `zero_root_length`, `assign_depths`, `depths_to_lengths` and
  `try_depths_to_lengths`. Every one has a `FlatTree` equivalent except
  `depths_to_lengths` / `try_depths_to_lengths`, which had no callers.
  `FlatTree::assign_depths()` takes no argument, where `Node::assign_depths(d)`
  took a starting depth; all former callers passed `0.0`, which is what the
  no-argument form computes.
- **`comparison::compare_nodes` / `compare_nodes_topology` are now
  `compare_trees` / `compare_trees_topology`**, taking `&FlatTree`. Behaviour is
  unchanged on well-formed trees.
- **The `pest` and `pest_derive` dependencies are dropped**, along with
  `src/newick/newick.pest`. Parse error messages changed text and now carry a
  line and column; anything matching on the old pest message strings will break.

Added:

- `FlatTree::to_newick_record()` and `write_newick_record()`, which include the
  terminating `;`. `to_newick()` still returns a fragment without it.

Fixed:

- `DtlSimIter::save_newick` wrote `.nwk` files with no trailing `;`, which
  rustree's own parser rejected. Reachable from Rust and from the R binding
  (`simulate_dtl_stream_newick`); the Python path was unaffected because it
  appended the terminator separately. All writers now go through the record API.
- Negative branch lengths are accepted on input. The writer could already emit
  them, so trees carrying negative lengths previously serialised to something
  that would not parse back.
- Branch lengths that overflow to infinity (`1e400`) are rejected at parse time
  rather than becoming `inf` and serialising to invalid Newick.
- `-0.0` now serialises as `-0.000000`, matching `format!("{:.6}", -0.0)`. The
  fast formatter previously emitted `0.000000` for it.
- Serialising a `FlatTree` whose child indices form a cycle reports an error
  instead of looping until memory is exhausted.

### ALERax integration

Breaking — one silent-wrong-answer case now returns an error.

- **A partial ALERax run no longer under-reports every statistic.**
  Reconciliation statistics are means across samples, and the numerator used to
  be summed over however many `_eventCounts_N.txt` files happened to exist while
  the denominator counted the `_sample_N.xml` files. A run that wrote 100 XML
  samples but only 60 eventCounts files — a crash mid-write, a full disk, a
  `--gene-tree-samples` disagreement — reported every statistic 40% too low with
  no warning. The three per-sample artefacts (`_sample_N.xml`,
  `_eventCounts_N.txt`, `_transfers_N.txt`) are now read in one pass, and a
  sample missing any of them, or carrying a zero-byte eventCounts file, is
  excluded from **both** the totals and the divisor. ALERax legitimately emits
  fewer samples than requested, so an incomplete set is logged as a warning and
  the means are taken over the complete samples; only a run with no complete
  sample at all is an error.

- **`check_alerax_installed` no longer accepts any binary that happens to share
  the name.** It ignored ALERax's exit status, so a same-named executable passed
  the check and the failure surfaced much later as unexplained missing output.
  The status is now checked, and stdin is closed explicitly so a binary that
  ignores `--help` and reads stdin cannot block the caller.
- **A failed `reconcile_forest` keeps its working directory.** The temporary
  directory was dropped — and so deleted — on every early return, including the
  error path whose message names paths inside it ("ALERax completed but output
  directory does not exist: …"). On failure the directory is now kept regardless
  of `keep_output` and its location is logged; the caller is responsible for
  removing it. Successful runs are unchanged: the directory is kept only when
  `keep_output` is set.
- `run_alerax` now runs ALERax through the same streaming path as
  `reconcile_forest`, so it gets the same progress logging and no longer buffers
  the whole of ALERax's stdout and stderr in memory. Parse errors from that
  function no longer carry a copy of the captured stdout/stderr.

### Other changes

Breaking — this is a pre-1.0 crate and the removed items were all deprecated
shims or dead API.

- Removed the 14 deprecated pre-`DTLConfig` DTL entry points (`simulate_dtl`,
  `simulate_dtl_batch`, `simulate_dtl_iter`, their `_per_species`,
  `_with_config` and `_with_branch_rates` variants).
- Renamed `dtl::simulate_dtl_with_config` to `dtl::simulate_dtl`. It is the
  only DTL entry point; `.single()`, `.collect_all()` and iteration on the
  returned `DtlSimIter` cover the one-shot, batch and streaming shapes.
- Removed `DTLConfig::new`, `DTLConfig::with_branch_rates` and
  `DTLConfig::with_mode`. Use `DTLConfig::per_gene`, `per_species`,
  `per_gene_branch_rates` or `per_species_branch_rates` plus the builder
  methods. Added `dtl::validate_dtl_rates` and
  `dtl::validate_replacement_transfer` for validation without building a
  config.
- Removed the six deprecated Python `PySpeciesTree.simulate_dtl*_with_branch_rates`
  methods. Pass `origination_probability=` to the corresponding `simulate_dtl*`
  method instead.
- Registered `PyInducedTransfer` on the Python module, so `isinstance` checks
  and type annotations against `rustree.PyInducedTransfer` now work.
- Documented `PyGeneTree.find_node_index`, `PySpeciesTree.find_node_index`,
  `PySpeciesTree.robinson_foulds` and `PySpeciesTree.unrooted_robinson_foulds`
  in `rustree.pyi`; they already existed at runtime.
- Removed dead public API: `io::recphyloxml::parse_xml_gene_annotations`
  (and `_file`), `RustreeError::from_string_error`,
  `robinson_foulds::true_unrooted_robinson_foulds` and
  `external::alerax::validate_inputs`.

### Build and CI

- Dropped `rayon` from `[dependencies]`. It had no uses in `src/`; the benches
  that do use it already declare it under `[dev-dependencies]`.
- Declared `rust-version = "1.87"` in `Cargo.toml`, matching the MSRV job that
  already enforced it. The MSRV job now also checks `--features r`.
- `cargo fmt --check` never saw `src/r/*.rs`, because `src/r/mod.rs` pulls those
  files in with `include!()` and rustfmt only walks the module tree — roughly
  1,600 lines, about 8% of the crate, were exempt from the format gate. CI now
  runs `rustfmt --check` over them directly.

<!-- PLACEHOLDER: entries from the other in-flight fixes go here.
     Deliberately left empty — this section is filled in by hand rather than
     guessed at. Remove this comment once it is written. -->

## 0.1.1

- Added crates.io metadata, root README, MIT license file, and package exclusions for generated/local artifacts.
- Split Python binding features so Rust-side tests use `python` and maturin extension builds use `extension-module` / `python-extension-module`.
- Fixed Newick parsing to reject trailing content after the terminating semicolon.
- Added Newick label quoting/escaping so accepted quoted labels round-trip through serialization.
- Added safer Result-returning APIs for RecTree construction and selected metric helpers.
- Fixed the ALERax partition helper type complexity lint.

## 0.1.0

- Initial Rust library release for phylogenetic tree simulation and reconciliation.
- Added birth-death species tree simulation and DTL gene tree simulation.
- Added Newick, CSV, and RecPhyloXML parsing/export support.
- Added optional Python bindings through PyO3/maturin.
- Added contributed R bindings through extendr wrapper scripts.
- Added optional ALERax and thirdkind integrations for reconciliation and visualization workflows.
