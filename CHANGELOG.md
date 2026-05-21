# Changelog

All notable user-facing changes for the `0.1.x` release line are tracked here.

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
