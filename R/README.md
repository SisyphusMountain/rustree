# R Bindings for rustree

The R bindings in this directory are contributed scripts, not a formal R package. Build them from source with the `r` feature only.

`rustree.R` provides wrapper functions that call into the compiled Rust shared library.

## Usage

1. Compile rustree with R support: `cargo build --release --no-default-features --features r`
2. Load the shared library in R with `dyn.load("target/release/librustree.so")` on Linux, `dyn.load("target/release/librustree.dylib")` on macOS, or `dyn.load("target/release/rustree.dll")` on Windows.
3. Source the wrapper: `source("R/rustree.R")`

The Python extension build uses a separate `python-extension-module` feature for maturin packaging. Do not combine it with the R build unless you have checked the target platform's dynamic-linking requirements.

For detailed usage instructions and examples, see [docs/R_TUTORIAL.md](../docs/R_TUTORIAL.md).
