# R Bindings for rustree

The R bindings in this directory are contributed scripts, not a formal R package.

`rustree.R` provides wrapper functions that call into the compiled Rust shared library.

## Usage

1. Compile rustree with R support: `cargo build --release --features r`
2. Load the shared library in R with `dyn.load("target/release/librustree.so")`
3. Source the wrapper: `source("R/rustree.R")`

For detailed usage instructions and examples, see [docs/R_TUTORIAL.md](../docs/R_TUTORIAL.md).

## Known limitation: error messages

When a rustree call fails, R reports:

```
Error: user function panicked: simulate_dtl_r
```

instead of saying what went wrong. **The real message is printed to stderr just
above that line**, so look there:

```
thread '<unnamed>' panicked at ...:
called `Result::unwrap()` on an `Err` value:
  Other("Validation error: Speciation rate (1) must be strictly greater than extinction rate (1)")
```

This affects every R entry point equally, including ones that only report bad
input. It is not specific to any function.

The cause is in the binding layer, not in rustree: extendr 0.6 converts a
`Result` into an R value by calling `.unwrap()` on it
(`extendr-api-0.6.0/src/robj/into_robj.rs:64`), so any `Err` becomes a Rust
panic, and R only sees that a panic happened. extendr offers two alternative
modes, `result_condition` and `result_list`, but both fail to compile in 0.6.0:
their bodies reference an `extendr_api` path that does not resolve when the
crate builds itself.

Fixing this properly means upgrading to a newer extendr (0.9 is current), which
changes the API across all 48 binding functions and the R conversion layer. That
is worth doing and is tracked separately; it is too large to bolt onto an
unrelated change.

Python is unaffected: it raises normal exceptions, and since this cleanup they
are typed (`ValueError` for bad arguments, `IndexError` for out-of-range nodes,
`OSError` for file problems).
