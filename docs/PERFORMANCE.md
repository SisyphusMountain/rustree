# Simulation performance

## Choosing a simulation API

* **Species trees.** Rust's `simulate_bd_tree` returns root-relative depths
  and skips the event log. Use `simulate_bd_tree_bwd` when you need the
  backward event record. Python's `simulate_species_tree` uses the tree-only
  path and retains the annotations needed by `sample_extant()`.
* **Many families on one species tree.** Keep the same Python `SpeciesTree`.
  Scalar-rate calls share a species calendar. Calls with branch-specific
  rates share the most recent compatible [branch calendar](PYTHON_API.md#branch-specific-dtl-rates).
  A serial batch returns a `GeneForest` in draw order and releases the GIL
  during simulation. A batch
  with fixed origin and all rates zero shares one immutable result across
  families. Branch-specific rates and family-specific rates keep their own
  draws.
* **Bounded memory.** Consume `simulate_dtl_iter` or
  `simulate_dtl_per_species_iter` one family at a time. In Rust, use
  `next_history()` for counts, sampling, Newick, CSV or XML. The ordinary
  iterator yields a named `RecTree` and the separate event log. The first
  call to `DtlHistory::events()` expands the chronological log, releases the
  compact records and returns a slice. Further calls borrow that slice.
  Python can calculate counts and export histories before constructing named nodes.
  Node lookup constructs the full tree once. R batches convert one family
  at a time into their final representation, including direct `ape` output.
* **Independent seeds.** Parallel batches take one seed per family and
  preserve seed order across thread counts. Each calling thread keeps
  its most recent worker pool and reuses it for the same worker count.
  A serial batch and an iterator with identical settings share the same
  single-stream semantics. A list of
  consecutive seeds gives a different stream.
* **Python analysis.** Use [bulk exports](PYTHON_API.md#bulk-exports) to
  read only the fields you need. For counts, `level="family"` skips the
  node table. On an iterator, it also skips logging individual events
  for complete histories. `limit` controls the number of families consumed
  by one call. Use a forest if you also need those trees later.
* **Labeled output.** `gene.to_csv()` returns all 14 columns as a pandas
  DataFrame. `gene.to_csv(path)` also writes a file. If you only need the
  file, `gene.save_csv(path)` skips pandas and writes in 64 KiB chunks.
* **Pairwise distances.** `save_pairwise_distances_csv` streams the rows
  using one ancestor index for the tree. Each pair takes constant time
  for topological distance. Metric distance adds the branch lengths on
  both paths to their common ancestor in the original order. This avoids
  losing short branches when the shared path is long. Both formats still
  produce a quadratic number of rows.
* **Large populations.** `max_alive_copies` abandons a draw once its live
  copy count exceeds the limit. Inspect `abandoned_draws` when using it.
  A ceiling changes the sample and can change later serial draws. Leave it
  at `None` for an unrestricted run. `require_extant=True` retries until
  success or the attempt limit and can be costly at high loss rates.

## Simulation and analysis benchmarks

The [throughput measurements](benchmarks/history_throughput.csv) compare
release wheels at `93ba00e` and `ff02731`. These are medians from nine
alternating runs on a shared Linux x86-64 Intel Core i9-13900K using
CPython 3.12.12, Rust 1.94.1 and NumPy 2.5.5. Each row uses one logical CPU
and includes result destruction. The table reports families per CPU
second for simulation and complete files per CPU second for CSV.

| Workload | Extant species | Before | After | Speedup |
|---|---:|---:|---:|---:|
| Per-gene batch, 10 histories | 1,000 | 563 | 1,080 | 1.92× |
| Same batch, materialize every named node | 1,000 | 213 | 218 | 1.03× |
| Per-gene iterator, family summaries | 1,000 | 1,014 | 1,508 | 1.49× |
| Distance-weighted histories | 1,000 | 146 | 199 | 1.37× |
| Distance-weighted summaries | 1,000 | 148 | 217 | 1.47× |
| Per-species, repeated branch rates, one family | 10,000 | 12.96 | 166.60 | 12.85× |
| Metric CSV, 499,500 pairs | 1,000 | 2.73 | 26.17 | 9.59× |
| Topological CSV, 499,500 pairs | 1,000 | 2.46 | 118.85 | 48.31× |

The per-species benchmark reuses the same tree and rate table after a
warm-up. Alternating the total on one branch forces fresh interval sums.
Setup alone then improved from 14.33 to 54.10 calls per CPU second at
10,000 species. The new implementation adds rates for 32 time intervals
at once in the original species order. Distance-weighted transfers compute
weights once per donor ancestor and preserve the original candidate order.

**Memory and tradeoffs.** On this 64-bit build a chronological record uses
24 bytes, plus 24 more for a transfer. An expanded Rust `DTLEvent` uses
72 bytes. When a Rust caller requests the full slice, the two forms briefly
coexist. For small trees this conversion can make the first request slower.
The [memory results](benchmarks/history_memory.csv) give peak resident
memory for five fresh Python processes per case, including imports.
For 50 families with 2,107,814 nodes, median peak memory fell from
176.6 to 84.6 MiB when retaining the forest and from 44.6 to 31.5 MiB
when streaming family summaries. Materializing all nodes for the smaller
10-family workload used about 109 MiB in both builds.

Results depend on tree shape and output. At 100 species some small batches
were slightly slower, including the per-species batch at 0.96×. The
`lookup_100` case measures 100 queries after the first named access.
The CSV files were written to memory-backed temporary storage.

To repeat these measurements, set `BEFORE` and `AFTER` to the two wheel
paths. Use an available CPU in place of each example CPU number. Run
`benches/memory.py` once per fresh process and installed wheel.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
compare=(python benches/compare_wheels.py "$BEFORE" "$AFTER" --threads 0 --clock cpu --repeats 9 --seconds .07)
taskset -c 14 "${compare[@]}" --sizes 100 1000 --cases birth_death per_gene per_species \
  per_gene_batch per_species_batch batch_nodes batch_counts batch_newick batch_sample \
  stream distance_batch near_batch ceiling early_loss retry zero_rates
taskset -c 14 "${compare[@]}" --sizes 100 1000 --cases stream_summary distance_stream \
  distance_summary pairs_metric_csv pairs_topological_csv lookup_100
taskset -c 10 "${compare[@]}" --sizes 1000 10000 --cases species_varying_branch_batch changing_branch_setup
python benches/memory.py batch_summary
python benches/memory.py stream_summary
```

## Labeled gene tables and CSV files

The [timing results](benchmarks/python_csv.csv) compare release wheels from
`d343680` and `3f3527e`. Each row gives the median elapsed time per call.
The [file-only method](PYTHON_API.md#save_csvfilepath-str---none) took
**0.090 ms** for 791 nodes and **9.86 ms** for 77,719 nodes. The earlier
wheel always built a DataFrame when writing a file.

| Output | Nodes | pandas string storage | Before | After | Speedup |
|---|---:|---|---:|---:|---:|
| `to_csv()` | 791 | Python | 0.670 ms | 0.260 ms | 2.58× |
| `to_csv()` | 791 | PyArrow | 1.060 ms | 0.303 ms | 3.49× |
| `to_csv()` | 77,719 | Python | 64.73 ms | 22.02 ms | 2.94× |
| `to_csv()` | 77,719 | PyArrow | 86.83 ms | 11.35 ms | 7.65× |
| `to_csv(path)` | 77,719 | Python | 88.68 ms | 29.43 ms | 3.01× |
| `to_csv(path)` | 77,719 | PyArrow | 109.36 ms | 20.38 ms | 5.36× |
| `transfers()` | 77,719 | PyArrow | 7.24 ms | 1.68 ms | 4.30× |
| `transfers_by_clade()` | 77,719 | PyArrow | 8.45 ms | 3.70 ms | 2.28× |

Rustree builds packed UTF-8 columns for pandas with PyArrow strings.
With Python strings it can reuse an immutable label across columns.
The benchmark sets each storage mode explicitly. Normal calls follow
pandas' defaults and the caller's settings. Both file writers produce the
same 6,745,332-byte file for the larger tree. Names containing commas,
double quotes or line breaks now have proper CSV quoting.

After a node lookup, both builds use named nodes. In a separate
[nine-repeat run](benchmarks/python_csv_named.csv) with 60 ms minimum per
case, `to_csv()` on 77,719 nodes went from 86.10 to 9.48 ms with PyArrow
strings and from 68.19 to 20.17 ms with Python strings.

The [memory measurements](benchmarks/python_csv_memory.csv) cover five
fresh processes per case for the larger tree. Median peak memory when
writing the file and returning the DataFrame fell from 195.2 MiB to
127.1 MiB with Python strings, or from 200.8 to 124.7 MiB with PyArrow
strings. Writing the file alone used **25.9 MiB**. These figures include
the interpreter, imported packages and tree.

The timing run used one logical CPU on a shared Linux x86-64 Intel Core
i9-13900K, Rust 1.94.1, CPython 3.12.12, pandas 3.1.2, NumPy 2.5.5 and
PyArrow 26.0.0. The order of the wheels alternated over 11 repeats. Each
case ran for at least 80 ms after warm-up. Timings include result
destruction and exclude imports and simulation. The earlier wheel
constructs named nodes at warm-up. The new one can use the history on
every call. Files were on a temporary filesystem in memory, without
`fsync`. Storage speed and machine load affect elapsed time.

To reproduce, use a Python environment with pandas 3, PyArrow and NumPy.
Point `BEFORE` and `AFTER` at local wheel files. Add `--materialized` to
look up a node in both builds before the warm-up.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 6 python benches/csv_export.py "$BEFORE" "$AFTER" --repeats 11 --seconds .08
python benches/compare_wheels.py "$BEFORE" "$AFTER" --verify-only
# With each wheel installed in turn, use a fresh process for every measurement.
python benches/memory.py csv_python
python benches/memory.py csv_pyarrow
python benches/memory.py csv_file  # requires save_csv
```

## Python bulk exports

These are median elapsed times per call for release build `5aac660` on a
shared Linux x86-64 Intel Core i9-13900K, pinned to one logical CPU. The
run used Python 3.12.12, Rust 1.94.1, NumPy 2.5.5, PyArrow 26.0.0 and pandas
3.1.2. The [full results](benchmarks/python_arrays.csv) give timings in
microseconds including minimum and maximum elapsed times and median CPU
time. Local timings depend on CPU load, cache state and the allocator.

| Output | Rows | NumPy | Arrow |
|---|---:|---:|---:|
| Gene tree, nine numeric columns | 791 | 0.006 ms | 0.025 ms |
| Gene tree, nine numeric columns | 77,719 | 0.609 ms | 0.875 ms |
| Same tree with node names | 77,719 | 2.940 ms | 1.676 ms |
| Forest, eleven numeric columns | 396,262 | 7.785 ms | 9.528 ms |
| One summary per family | 10,000 | 0.173 ms | 0.192 ms |

For the larger gene tree, selecting only `event` took 0.123 ms in NumPy.
At `5aac660`, `to_csv()` took 105.8 ms to build a pandas DataFrame with
14 columns including text labels. See the [subsequent CSV measurements](#labeled-gene-tables-and-csv-files)
for the optimized pandas path. For an equivalent numeric output the
benchmark converted that DataFrame using precomputed label lookups and
checked every column against the direct export before timing. The pandas
route took 141.7 ms for the nine NumPy arrays and 117.9 ms for the Arrow
table. The two routes were timed independently. The pandas route used
an already materialized copy of the tree and the direct exporters read
the compact history.

For 10,000 small families, building five event-count arrays from Python
calls to `count_events()` took 6.45 ms. One `to_numpy` call with
`level="family"` and the same five columns took 0.130 ms. To measure
memory separately, a 50-family run on 1,000 species produced 2,107,814
nodes and 744,765 surviving copies. Returning all family summaries from
the iterator used **43.3 MiB** peak resident memory, compared with **175.1
MiB** when retaining the whole forest. Both figures include Python and
NumPy and are medians of [five fresh processes](benchmarks/python_arrays_memory.csv).

To reproduce, install the release wheel with NumPy, pandas and PyArrow.
The timing script alternates case order for 11 repeats with a minimum
of 80 ms per case per repeat, after a warm-up. It includes result
destruction. Only the `simulate_*` rows include simulation time. The
memory script uses Linux `ru_maxrss` in KiB.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Choose a logical CPU available on this machine.
taskset -c 14 python benches/python_arrays.py --repeats 11 --seconds .08
for repeat in 1 2 3 4 5
do
  python benches/memory.py batch_summary
  python benches/memory.py stream_summary
done
```

## Release comparison

The reference is `1383b71`, immediately after the training code was split
off. The optimized simulation and export code is `1d36a13`. Both were built
in release mode with their locked dependencies. These are local comparisons
on a shared Intel Core i9-13900K running Linux x86-64, Rust 1.94.1, CPython
3.12.12, maturin 1.16.0 and R 4.6.1. Timings depend on tree shape, rates,
the number of surviving copies, allocator and machine load.

### Python elapsed time

Each cell shows median trees per wall second before and after the change,
then the ratio of those medians. A DTL tree here is one simulated family.
The first five rows use one CPU. The last row uses four CPUs and different
random streams, so read each row across versions.

| Workload | 100 extant species | 1,000 extant species |
|---|---:|---:|
| Birth–death tree | 36,706 → 45,481 (1.24×) | 2,988 → 4,776 (1.60×) |
| Per-gene batch | 3,234 → 15,549 (4.81×) | 43.8 → 306.3 (7.00×) |
| Per-species batch | 6,253 → 35,443 (5.67×) | 214.8 → 1,713.3 (7.98×) |
| Per-gene batch with all named nodes | 1,758 → 4,760 (2.71×) | 28.3 → 120.1 (4.24×) |
| Per-gene batch with every Newick string | 1,511 → 6,124 (4.05×) | 28.0 → 171.3 (6.11×) |
| Four-thread per-gene batch | 3,203 → 15,109 (4.72×) | 57.3 → 298.2 (5.20×) |

Simulation completes the entire stochastic history before returning.
The reference built named nodes eagerly. The named-node and Newick rows
include consuming every returned tree. The named-node workload looks up
the initial gene copy in each tree, forcing all names and annotations
into memory. Timings include Python calls and destruction of the results.

The [complete Python results](benchmarks/python.csv) include single draws
on new and reused species trees, counts, streaming, sampling, early loss,
retries, near and distance-weighted transfers, branch rates, parsing,
event tables and XML. The `clock` column distinguishes wall time from
process CPU time, which reduces scheduling noise for single-threaded runs.
`before` and `after` are median trees per second, `speedup` is their ratio,
and `median_paired_speedup` is the median of individual repeat ratios.
The minimum and maximum show the range across five runs. The ceiling case
counts attempted draws, including any abandoned histories.

At 1,000 species the distance-weighted batch was 6.31× faster per CPU
second, the batch with varying branch rates 8.27× faster and the streaming
iterator 11.08× faster. Exporting an existing tree to XML improved by
2.44×. The unusually large `early_loss` ratio belongs to a stress test
where only ten families share the setup and most die at the origin.
Reusing the species calendar dominates that result. Compare ordinary
workloads with the rates and outputs closest to your own use case.

### Native Rust and R

The one-thread Rust example produced 500 fully constructed families with
554,700 gene nodes, including separate event logs. Median process CPU time
fell from 231 to 147 ms (1.58×). Median elapsed time fell from 235 to
150 ms (1.57×). These measurements include startup and teardown, with one
warm-up and eleven alternating runs per build. A separate Callgrind run
over 300 families (327,050 nodes) went from 678.5 million to 309.9 million
instructions, a 54% reduction.

For 1,000 species the R per-gene batch went from 11.35 to 21.28 families
per CPU second (1.87×). The per-species batch went from 42.64 to 163.93
(3.84×). Direct `ape` output improved by 2.50× and 6.08× respectively.
The [R measurements](benchmarks/r.csv) include both tree sizes, output
formats and ranges. R used five repeats of four calls per case in each
build, with garbage collection before each repeat.

### Peak memory

Median peak resident memory in MiB from three fresh Python processes per
case and version, including the interpreter. Each version returned the
same number of families, gene nodes and extant copies. See the
[individual measurements](benchmarks/memory.csv).

| Workload | Species | Families | Gene nodes | Before | After |
|---|---:|---:|---:|---:|---:|
| Distance-weighted, full tree and Newick | 2,000 | 1 | 23,887 | 310.4 | 24.4 |
| All named nodes retained | 1,000 | 10 | 396,262 | 231.4 | 107.0 |
| Only counts read | 1,000 | 10 | 396,262 | 231.3 | 43.8 |
| Early loss | 1,000 | 5,000 | 5,000 | 100.5 | 23.2 |
| Extant-only retries | 1,000 | 200 | 26,038 | 35.5 | 18.5 |
| Deterministic zero-rate control | 1,000 | 500 | 1,447,500 | 689.4 | 16.3 |

The calendar stores two changes per nonempty species branch. Long runs
can still be dominated by the histories being retained. Weighted transfers
can scan all eligible species per event. Trees with heterogeneous
per-species rate totals can require quadratic preparation time to preserve
the original floating-point summation order. See [architecture](ARCHITECTURE.md).

## Reproducing the comparison

From a checkout with Python, maturin and the Rust toolchain, build two
wheels. For a future comparison substitute the desired reference in the
`git archive` command and use the same benchmark script for both versions.

```bash
run=$(mktemp -d)
mkdir "$run/reference"
git archive 1383b71 | tar -x -C "$run/reference"
(cd "$run/reference" && maturin build --release --locked --out "$run/before")
maturin build --release --locked --out "$run/after"
before=$(echo "$run"/before/*.whl)
after=$(echo "$run"/after/*.whl)
# With pandas installed, compare seeded outputs before collecting timings.
python benches/compare_wheels.py "$before" "$after" --verify-only
python benches/compare_wheels.py "$before" "$after" --clock cpu --threads 0
python benches/compare_wheels.py "$before" "$after" --threads 0 --seconds .23 \
  --cases birth_death per_gene_batch per_species_batch batch_nodes batch_newick
python benches/compare_wheels.py "$before" "$after" --threads 4 --seconds .24 --cases parallel_4
# The two table workloads also need pandas.
python benches/compare_wheels.py "$before" "$after" --clock cpu --threads 0 --seconds .16 \
  --cases dataframe transfers
```

The driver extracts each wheel into its own temporary directory. Verification
compares labelled digests of the same simulations across both versions.
The release comparison matched 1,714 records covering models, rate settings,
parallel seeds, abandoned draws, sampled subtrees, tables, Newick and XML.
Run both versions with the same Python and pandas on one machine.

For timing, the driver
alternates build order, launches fresh Python processes, warms each case
and replays the same seed sequence. Default sizes are 100 and 1,000,
with 100 and 10 families per serial batch respectively. Parallel batches
use four times as many families. Species trees use seed 123, speciation
rate 1 and extinction rate 0.3. The common DTL rates are 0.2, 0.2 and 0.1.
See [simulation.py](../benches/simulation.py) for the other rate settings.
On Linux, prefix the commands with `taskset -c` and a CPU list. These runs
used CPUs 26 for serial CPU, 18 for serial wall, 22 for tables and
22,24,28,30 for four threads.

For memory on Linux, run each case in a fresh process for each wheel.

```bash
python -m zipfile -e "$after" "$run/unpacked"
for case in weighted full counts loss retry zero
do
  PYTHONPATH="$run/unpacked" python benches/memory.py "$case"
done
```

For Rust and R, build each revision separately, then run the same example
and the current R benchmark script. Run from the repository root with R
and its development libraries installed for the last two commands.

```bash
cargo build --locked --release --example profile_dtl_100
target/release/examples/profile_dtl_100 500
valgrind --tool=callgrind target/release/examples/profile_dtl_100 300
cargo build --locked --release --features r
Rscript benches/simulation.R target/release/librustree.so 5
```
