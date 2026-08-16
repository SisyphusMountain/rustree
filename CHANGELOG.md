# Changelog

All notable user-facing changes for the `0.1.x` release line are tracked here.

## Unreleased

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
