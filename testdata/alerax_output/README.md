# AleRax output samples

Three small output files copied out of a real AleRax run, kept so the parser
tests in `src/external/alerax.rs` have something to parse on a fresh clone.

They previously read from `testdata/test_data_3/`, a 4.7 MB directory that
`.gitignore` excludes, so the tests hit `if !path.exists() { return; }` and
passed without testing anything — including in CI, where the directory has
never existed.
