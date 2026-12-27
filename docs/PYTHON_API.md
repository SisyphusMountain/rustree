# Rustree Python API Reference

Rustree is a high-performance Rust library for phylogenetic tree simulation and analysis, with Python bindings via PyO3. It provides:

- **Birth-Death (BD) species tree simulation** with speciation and extinction
- **DTL gene tree simulation** with Duplication, Transfer, and Loss events
- **RecPhyloXML parsing and export** for reconciled trees
- **Tree sampling and subtree extraction**
- **Pairwise distance computation** (topological and metric)
- **ALERax integration** for phylogenetic reconciliation

## Installation

```bash
# From the rustree directory, with a Python virtualenv active:
pip install maturin
maturin develop --release
```

The base package can simulate trees and write CSV files without any Python
dependencies. Install `rustree-phylo[dataframe]` for pandas tables,
`rustree-phylo[numpy]` for NumPy arrays, `rustree-phylo[arrow]` for NumPy
and PyArrow, or `rustree-phylo[all]` for all of these and plotting.
For a local development build, use `maturin develop --release --extras all`.

## Quick Start

```python
import rustree

# 1. Simulate a species tree (10 extant species)
species_tree = rustree.simulate_species_tree(n=10, lambda_=1.0, mu=0.3, seed=42)

# 2. Simulate a gene tree along the species tree
gene_tree = species_tree.simulate_dtl(lambda_d=0.5, lambda_t=0.3, lambda_l=0.2, seed=42)

# 3. Inspect the results
print(f"Species: {species_tree.num_leaves()} leaves, {species_tree.num_nodes()} nodes")
print(f"Gene tree: {gene_tree.num_extant()} extant genes, {gene_tree.num_nodes()} nodes")
print(f"Events: {gene_tree.count_events()}")

# 4. Export
species_tree.save_newick("species.nwk")
gene_tree.save_newick("gene.nwk")
gene_tree.save_xml("reconciled.recphyloxml")
gene_tree.save_csv("gene_tree.csv")
```

## Bulk exports

`to_numpy()` returns a dictionary with one contiguous, writable, one-dimensional
array per column. `to_arrow()` returns a `pyarrow.Table`. Both methods build
only the requested columns, in the order you specify. Omit `columns` to get
all numeric columns. Use a nonempty sequence of distinct names to select
columns, including optional labels.

For example, `gene.to_numpy()` includes the integer `event` and
`species_node` columns. A transfer has event code `2`, and a species ID
of `17` refers to row 17 of the associated species tree. Requesting
`name` adds the gene label. It leaves the other fields numeric.

```python
data = gene_tree.to_numpy(["name", "event", "species_node"])
species_names = gene_tree.species_tree.to_numpy(["name"])["name"]
i = 0
event = rustree.EVENT_NAMES[data["event"][i]]
node = data["species_node"][i]
species = species_names[node] if node >= 0 else None
print(data["name"][i], event, species)
```

| Object | Methods | Rows |
|---|---|---|
| `SpeciesTree`, `GeneTree` | `to_numpy(columns=None)`, `to_arrow(columns=None)` | One per node, ordered by node ID |
| `GeneForest` | Same methods with keyword `level="node"` or `level="family"` | All retained families in order |
| `DtlSimIter` | Same as `GeneForest` with keyword `limit=None` | Consumes the next `limit` families, or all remaining families |

Rust fills the numeric buffers while the Python GIL is released. NumPy
takes ownership of the buffers and Arrow can reuse them. The results are
independent of the source tree. You can release the tree or change a NumPy
array without affecting other exports. For a simulated tree, the exporter
can read the history directly and skip building named nodes. Neither method
requires pandas.

### Node columns

| Column | NumPy dtype | Meaning |
|---|---|---|
| `node_id` | `int64` | Zero-based node index within this tree |
| `parent`, `left_child`, `right_child` | `int64` | Local node indices, with `-1` for missing links |
| `length`, `depth` | `float64` | Incoming branch length and node time. Unknown depths are `NaN` |
| `event` | `int8` | Event code, with `-1` for an unannotated species node |
| `species_node`, `recipient` | `int64` | Gene trees only. Species node indices of the mapped species and transfer destination, with `-1` for missing values |
| `family_id`, `draw_id` | `int64` | Forests and streams only. Family position in this result and original draw position |
| `name` | `object` | Optional node label |
| `family_name` | `object` | Optional family label for forests and streams |

Arrow uses the same numeric types, native nulls for missing values, and
`large_string` for labels. In NumPy, mask missing indices before indexing
an array. Python interprets `-1` as its last element.

Use `rustree.EVENT_NAMES[code]` for a nonnegative event code. The gene
codes match `from_reconciliation`. A species tree uses codes 0, 3 and 5.

| Code | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| Event | Speciation | Duplication | Transfer | Leaf | Loss | Extinction |

The `species_tree` property on a gene or forest gives the tree indexed by
`species_node` and `recipient`, including after sampling. A transfer's
recipient may differ from the species of its surviving right child.

```python
import rustree

sp = rustree.simulate_species_tree(100, 1.0, 0.3, seed=123)
forest = sp.simulate_dtl_batch(100, 0.2, 0.2, 0.1, max_alive_copies=None, seed=7)
gene = forest[0]
species_names = gene.species_tree.to_numpy(["name"])["name"]
recipient = gene.to_numpy(["recipient"])["recipient"]
destinations = species_names[recipient[recipient >= 0]]
```

### Family summaries and offsets

`level="family"` returns one row per retained family. The numeric columns
are all `int64`. `family_id` and `draw_id` are zero-based. In a capped
batch, `draw_id` skips `forest.abandoned_draws`. A new forest created by
sampling, pruning or manual construction has its own numbering. Request
`family_name` explicitly to keep labels across pruning.

- `node_offset` is the first row for this family in the corresponding node
  export. `num_nodes` is the number of rows for the family.
- `num_extant` matches `GeneTree.num_extant()`.
- `speciations`, `duplications`, `transfers`, `losses` and `leaves` match
  `GeneTree.count_events()`. Simulated families already store these counts.

Node links remain local to each family. Add the family's offset to a
valid link to index the combined columns.

```python
summary = forest.to_numpy(level="family")
nodes = forest.to_numpy(["family_id", "parent", "depth"])
has_parent = nodes["parent"] >= 0
base = summary["node_offset"][nodes["family_id"][has_parent]]
parent_rows = base + nodes["parent"][has_parent]
parent_depths = nodes["depth"][parent_rows]
```

### Streaming in chunks

For node tables, an iterator releases each history after appending its
selected values. With `level="family"`, it tracks the number of live copies
in each species and skips building the event log. If simultaneous branch
endings leave a node unresolved, the iterator replays that draw with its
full history. Both paths use the same seeded stream as `next()`.

Each summary consumes its draw. To inspect the corresponding trees later,
keep a `GeneForest` and request the summary from the forest.

`limit` counts families and must be positive when supplied. Each returned
chunk starts its `family_id` and `node_offset` at zero. `draw_id` keeps
counting across chunks and calls to `next()`, and names follow `family_{draw_id}`.
Exhausted iterators and empty forests return typed, empty columns.

```python
stream = sp.simulate_dtl_iter(0.2, 0.2, 0.1, n=1000, seed=7)
while stream.remaining:
    chunk = stream.to_arrow(["draw_id", "transfers"], level="family", limit=100)
    print(chunk.num_rows)
```

---

## Module-Level Functions

### `simulate_species_tree(n, lambda_, mu, seed=None)`

Simulate a species tree under a birth-death process conditioned on `n` extant species.

| Parameter | Type | Description |
|-----------|------|-------------|
| `n` | `int` | Number of extant species (must be > 0) |
| `lambda_` | `float` | Speciation (birth) rate (must be > 0) |
| `mu` | `float` | Extinction (death) rate (must be >= 0 and < `lambda_`) |
| `seed` | `int`, optional | Random seed for reproducibility |

**Returns:** `SpeciesTree`

```python
tree = rustree.simulate_species_tree(n=20, lambda_=1.0, mu=0.5, seed=42)
```

### `parse_species_tree(newick_str)`

Parse a Newick string or file into a species tree.

| Parameter | Type | Description |
|-----------|------|-------------|
| `newick_str` | `str` | Newick-formatted string, or path to a `.nwk` file |

**Returns:** `SpeciesTree`

```python
# From string
tree = rustree.parse_species_tree("((A:1,B:1):0.5,C:1.5):0;")

# From file
tree = rustree.parse_species_tree("species.nwk")
```

### `parse_recphyloxml(filepath)`

Parse a RecPhyloXML file into a gene tree with reconciliation information.

| Parameter | Type | Description |
|-----------|------|-------------|
| `filepath` | `str` | Path to a RecPhyloXML file |

**Returns:** `GeneTree`

```python
gene_tree = rustree.parse_recphyloxml("reconciliation.xml")
print(gene_tree.count_events())
```

### `reconcile_with_alerax(...)`

Run ALERax to reconcile gene trees with a species tree. See [ALERax Integration](#alerax-integration) for details.

---

## `SpeciesTree`

Represents a species tree, either simulated via birth-death or parsed from Newick.

### Tree Information

#### `num_nodes() -> int`
Total number of nodes (internal + leaves).

#### `num_leaves() -> int`
Number of extant species (leaf nodes).

#### `tree_height() -> float`
Total tree height (depth of the deepest leaf from the root).

#### `root_index() -> int`
Index of the root node in the internal node array.

#### `leaf_names() -> list[str]`
Names of all leaf (extant species) nodes.

```python
tree = rustree.simulate_species_tree(n=10, lambda_=1.0, mu=0.3, seed=42)
print(f"Leaves: {tree.leaf_names()}")
print(f"Height: {tree.tree_height():.4f}")
```

### Newick Export

#### `to_newick() -> str`
Convert to Newick format string.

#### `save_newick(filepath: str)`
Save the tree to a Newick file.

```python
newick = tree.to_newick()
tree.save_newick("species_tree.nwk")
```

### Subtree Extraction

#### `extract_induced_subtree_by_names(names: list[str]) -> SpeciesTree`

Extract the induced subtree containing only the specified leaf names and their MRCAs. Branch lengths are preserved.

| Parameter | Type | Description |
|-----------|------|-------------|
| `names` | `list[str]` | Leaf names to keep |

**Returns:** A new `SpeciesTree` containing only the selected species.

```python
tree = rustree.simulate_species_tree(n=10, lambda_=1.0, mu=0.3, seed=42)
leaves = tree.leaf_names()
subtree = tree.extract_induced_subtree_by_names(leaves[:5])
print(f"Subtree: {subtree.num_leaves()} leaves")
```

### Birth-Death Events

#### `save_bd_events_csv(filepath: str)`
Save birth-death events to a CSV file with columns: `time`, `node_name`, `event_type`, `child1_name`, `child2_name`.

#### `get_bd_events() -> dict`
Get birth-death events as a dictionary (suitable for `pd.DataFrame()`).

Keys: `time`, `node_name`, `event_type`, `child1_name`, `child2_name`.

```python
import pandas as pd
events = tree.get_bd_events()
df = pd.DataFrame(events)
print(df.head())
```

### Lineages Through Time (LTT)

#### `get_ltt_data() -> dict`
Get LTT data as a dictionary with keys `times` and `lineages`.

#### `plot_ltt(filepath=None, title=None, xlabel=None, ylabel=None)`
Plot LTT curve using matplotlib. If `filepath` is given, saves to file; otherwise displays interactively.

```python
tree.plot_ltt(filepath="ltt.png", title="My LTT Plot")
```

### Pairwise Distances

#### `pairwise_distances(distance_type: str, leaves_only=True) -> pd.DataFrame`

Compute pairwise distances between nodes.

| Parameter | Type | Description |
|-----------|------|-------------|
| `distance_type` | `str` | `"topological"` (edge count) or `"metric"` (sum of branch lengths) |
| `leaves_only` | `bool` | If `True`, only compute between leaves (default: `True`) |

**Returns:** pandas DataFrame with columns `node1`, `node2`, `distance`.

#### `save_pairwise_distances_csv(filepath, distance_type, leaves_only=True)`
Save pairwise distances directly to CSV with the same columns and order.
The writer quotes labels containing commas, quotes or line breaks and
streams the rows without building a DataFrame. For `n` selected nodes the
file contains `n * (n - 1) / 2` data rows.

```python
df = tree.pairwise_distances("metric", leaves_only=True)
tree.save_pairwise_distances_csv("distances.csv", "topological")
```

### Visualization (requires `thirdkind`)

#### `to_svg(filepath=None, open_browser=False, internal_names=True) -> str`
Generate SVG visualization using thirdkind. Returns SVG content as string.

#### `display(internal_names=True)`
Display the tree in a Jupyter notebook (requires IPython).

```python
# Save to file
tree.to_svg("species_tree.svg")

# In Jupyter
tree.display()
```

### DTL Gene Tree Simulation

#### `simulate_dtl(lambda_d, lambda_t, lambda_l, ...) -> GeneTree`

Simulate a gene tree along this species tree using the **per-gene-copy** DTL model. Event rates scale with the number of gene copies.

| Parameter | Type | Description |
|-----------|------|-------------|
| `lambda_d` | `float` | Duplication rate per gene copy per unit time |
| `lambda_t` | `float` | Transfer rate per gene copy per unit time |
| `lambda_l` | `float` | Loss rate per gene copy per unit time |
| `transfer_alpha` | `float`, optional | Distance decay parameter for assortative transfers. `None` = uniform random recipient (default). Higher values = prefer closer species. |
| `replacement_transfer` | `float`, optional | Probability that a transfer replaces the recipient gene (0.0-1.0). `None` or `0.0` = additive transfers only. `1.0` = all transfers are replacements. |
| `require_extant` | `bool` | If `True`, retry simulation until at least one gene survives to present (default: `False`) |
| `seed` | `int`, optional | Random seed |
| `near_transfer_rate`, `near_transfer_alpha`, `near_transfer_replacement` | `float`, optional | A second kind of transfer (all three or none), on top of `lambda_t`, with its own rate per gene copy per unit time, distance decay and replacement probability. With a large alpha: frequent exchange between close relatives only. |

**Returns:** `GeneTree`

```python
gene = tree.simulate_dtl(
    lambda_d=0.5, lambda_t=0.3, lambda_l=0.2,
    transfer_alpha=1.0,        # assortative transfers
    replacement_transfer=0.5,  # 50% replacement transfers
    require_extant=True,
    seed=42
)
```

#### `simulate_dtl_batch(n, lambda_d, lambda_t, lambda_l, max_alive_copies, ...) -> GeneForest`

Run `n` draws on the same species tree. Each DTL rate can be a number or a list
of `n` values. Pass `max_alive_copies=None` for unrestricted draws. A ceiling
stops each draw that exceeds it and records its zero-based index in
`forest.abandoned_draws`. The forest contains the completed families in order.
A ceiling is incompatible with `require_extant=True`.

```python
gene_trees = tree.simulate_dtl_batch(n=100, lambda_d=0.5, lambda_t=0.3, lambda_l=0.2, max_alive_copies=None, seed=42)

# One transfer rate per gene tree
gene_trees = tree.simulate_dtl_batch(n=3, lambda_d=0.5, lambda_t=[0.1, 0.3, 0.9], lambda_l=0.2, max_alive_copies=None, seed=42)
```

#### `simulate_dtl_iter(lambda_d, lambda_t, lambda_l, ..., n=1, ...) -> DtlSimIter`

Draw one tree per iteration. With the same seed and scalar rates, an unrestricted
serial batch and its iterator use the same random stream. Process each result
as it arrives to bound memory. The per-species equivalent is
`simulate_dtl_per_species_iter`.

#### `simulate_dtl_batch_parallel(seeds, lambda_d, lambda_t, lambda_l, transfer_alpha, replacement_transfer, max_alive_copies, per_species, n_threads) -> GeneForest`

Supply one integer seed per draw. Each seed starts its own random stream.
Results stay in seed order for any positive `n_threads`. Set `per_species`
to select the rate model. The serial batch and the parallel batch both
release the Python GIL during simulation.

For repeated calls, each calling thread retains one pool of workers.
The pool size is `min(n_threads, len(seeds))`. A different parallel size
replaces the pool. Single-thread and single-seed calls run inline.
When using Python multiprocessing, prefer the `spawn` start method so
each process starts with its own workers.

```python
forest = tree.simulate_dtl_batch_parallel(
    list(range(100)), 0.2, 0.2, 0.1, None, None, None, False, 4
)
```

#### `simulate_dtl_per_species(lambda_d, lambda_t, lambda_l, ...) -> GeneTree`

In the **per-species** DTL model (Zombi-style), each living species contributes
to the proposal rate. A duplication leaves that rate unchanged. The optional
arguments are `transfer_alpha`, `replacement_transfer`, `require_extant` and
`seed`.

```python
# Per-species model typically produces fewer events than per-gene-copy
gene_per_species = tree.simulate_dtl_per_species(0.5, 0.3, 0.2, seed=42)
```

#### `simulate_dtl_per_species_batch(n, lambda_d, lambda_t, lambda_l, ...) -> GeneForest`

Batch version of `simulate_dtl_per_species`. Same parameters plus `n`.

---

## `GeneTree`

At return time, simulation has completed every random draw for this family.
Counts, extant names, extant sampling, Newick and XML can use the event
history directly. Operations such as `find_node_index` construct the full
named tree on first use. For simulated genes, subsequent lookups use the
node ID suffix and check the whole label. Parsed and sampled trees retain
first-match lookup for arbitrary or repeated labels. Multiple references
share the immutable tree.
Keeping one family from a forest lets the others be freed.

Represents a reconciled gene tree with its mapping to a species tree and event annotations.

### Tree Information

#### `num_nodes() -> int`
Total number of nodes (internal + leaves, including loss nodes).

#### `num_extant() -> int`
Number of extant genes (leaf nodes with `Leaf` events, excluding losses).

#### `count_events() -> dict[str, int]`
Count events by type. Returns a dictionary with the keys `speciations`,
`duplications`, `transfers`, `losses` and `leaves`. It is a dictionary, not a
tuple: read it by key.

#### `extant_gene_names() -> list[str]`
Names of all extant genes (format: `"speciesname_N"`).

```python
gene = tree.simulate_dtl(0.5, 0.3, 0.2, seed=42)
counts = gene.count_events()
print(f"S={counts['speciations']}, D={counts['duplications']}, "
      f"T={counts['transfers']}, L={counts['losses']}, Leaves={counts['leaves']}")
print(f"Extant genes: {gene.extant_gene_names()}")
```

### Export

#### `to_newick() -> str`
Convert the gene tree to Newick format.

#### `save_newick(filepath: str)`
Save gene tree to a Newick file.

#### `to_xml() -> str`
Export the reconciled tree (species + gene + reconciliation) to RecPhyloXML format.

#### `save_xml(filepath: str)`
Save RecPhyloXML to a file.

#### `to_csv(filepath=None) -> pd.DataFrame`

Return a pandas DataFrame with all gene and species labels in node ID
order. Passing a filename also writes the table to disk. Each call returns
an independent DataFrame and respects pandas' string storage setting.
Use `save_csv(filepath)` to write the same file without building a DataFrame.

| Parameter | Type | Description |
|-----------|------|-------------|
| `filepath` | `str`, optional | Path to save CSV file |

The returned pandas DataFrame includes the following 14 columns.

| Column | Description |
|--------|-------------|
| `node_id` | Node index |
| `name` | Node name |
| `parent` | Parent index as text, empty for the root |
| `left_child` | Left child index as text, empty for leaves |
| `left_child_name` | Name of the left child node |
| `right_child` | Right child index as text, empty for leaves |
| `right_child_name` | Name of the right child node |
| `length` | Branch length |
| `depth` | Time from the species tree's origin, missing if unknown |
| `species_node` | Name of the mapped species tree node |
| `species_node_left` | Species node of the left child |
| `species_node_right` | Species node of the right child |
| `event` | Event type: `Speciation`, `Duplication`, `Transfer`, `Loss`, or `Leaf` |
| `recipient` | Transfer destination species name, empty if absent or unknown |

```python
df = gene.to_csv("gene_tree_data.csv")
print(df[['name', 'species_node', 'event']].head(10))
```

#### `save_csv(filepath: str) -> None`

Write the same 14 columns directly from Rust. This method requires no
pandas, NumPy or PyArrow installation. It returns `None` and raises
`ValueError` if the file cannot be written.

```python
gene.save_csv("gene_tree_data.csv")
```

Both file writers use UTF-8. They quote labels containing commas, double
quotes or line breaks and double any embedded quotes. Lengths have six
decimal places in the file and full precision in the DataFrame. Depths
retain full precision in both. Missing depths are blank in the file.

### Pairwise Distances

#### `pairwise_distances(distance_type, leaves_only=True) -> pd.DataFrame`
Same as `SpeciesTree.pairwise_distances()` but for the gene tree.

#### `save_pairwise_distances_csv(filepath, distance_type, leaves_only=True)`
Same as `SpeciesTree.save_pairwise_distances_csv()` but for the gene tree.

### Sampling

#### `sample_extant() -> GeneTree`

Extract the induced subtree of extant genes only (removes loss nodes and dead lineages). Internal nodes after sampling have `None` species mapping.

```python
full_tree = tree.simulate_dtl(0.5, 0.3, 0.2, seed=42)
extant_tree = full_tree.sample_extant()
print(f"Full: {full_tree.num_nodes()} nodes -> Extant: {extant_tree.num_nodes()} nodes")
```

#### `sample_by_names(names: list[str]) -> GeneTree`

Extract the induced subtree containing only genes with the given names.

| Parameter | Type | Description |
|-----------|------|-------------|
| `names` | `list[str]` | Gene names to keep |

```python
all_genes = full_tree.extant_gene_names()
subset = full_tree.sample_by_names(all_genes[:3])
```

#### `sample_by_species_names(species_names: list[str]) -> GeneTree`

Sample a subset of species and filter the gene tree accordingly. Both the species tree and gene tree are reduced. Reconciliation mappings are preserved via LCA-based remapping.

| Parameter | Type | Description |
|-----------|------|-------------|
| `species_leaf_names` | `list[str]` | Species leaf names to keep |

```python
species_names = tree.leaf_names()[:5]
sampled = gene.sample_by_species_names(species_names)
print(f"Sampled gene tree: {sampled.num_nodes()} nodes")
```

### Visualization (requires `thirdkind`)

#### `to_svg(filepath=None, open_browser=False) -> str`
Generate SVG visualization of the reconciled tree (gene tree embedded in species tree).

#### `display()`
Display in Jupyter notebook.

```python
gene.to_svg("reconciled.svg")
gene.display()  # in Jupyter
```

---

## ALERax Integration

### `reconcile_with_alerax(...) -> dict[str, AleRaxResult]`

Reconcile gene trees with a species tree using [ALERax](https://github.com/BenoitMorel/AleRax). Requires ALERax to be installed and available in PATH.

| Parameter | Type | Description |
|-----------|------|-------------|
| `species_tree` | `SpeciesTree` or `str` | Species tree (object, Newick string, or file path) |
| `gene_trees` | `str`, `list[str]`, or `dict[str, str]` | Gene tree(s) as Newick strings or file paths. Dict maps family names to trees. |
| `output_dir` | `str`, optional | Output directory (default: temp dir) |
| `num_samples` | `int` | Number of reconciliation samples (default: 100) |
| `model` | `str` | Model parametrization: `"PER-FAMILY"` or `"GLOBAL"` (default: `"PER-FAMILY"`) |
| `seed` | `int`, optional | Random seed |
| `keep_output` | `bool` | Preserve ALERax output files (default: `False`) |
| `alerax_path` | `str` | Path to ALERax executable (default: `"alerax"`) |

**Returns:** `dict[str, AleRaxResult]` mapping family names to results.

```python
species = rustree.parse_species_tree("species.nwk")
results = rustree.reconcile_with_alerax(
    species_tree=species,
    gene_trees="gene_family.nwk",
    seed=42
)

result = results["gene_family"]
print(f"D={result.duplication_rate:.4f}, T={result.transfer_rate:.4f}, L={result.loss_rate:.4f}")
print(f"Log-likelihood: {result.likelihood:.2f}")
print(f"Samples: {len(result.gene_trees)}")
```

### `AleRaxResult`

| Attribute | Type | Description |
|-----------|------|-------------|
| `gene_trees` | `list[GeneTree]` | Reconciliation samples (typically 100) |
| `duplication_rate` | `float` | Estimated duplication rate |
| `loss_rate` | `float` | Estimated loss rate |
| `transfer_rate` | `float` | Estimated transfer rate |
| `likelihood` | `float` | Log-likelihood of the reconciliation |
| `statistics` | `ReconciliationStatistics` | Summary statistics |

### `ReconciliationStatistics`

| Attribute | Type | Description |
|-----------|------|-------------|
| `mean_event_counts` | `EventCounts` | Mean counts across all samples |
| `mean_transfers` | `dict[str, dict[str, float]]` | Mean transfers between species pairs: `{source: {dest: count}}` |
| `events_per_species` | `dict[str, EventCounts]` | Mean events per species node |

#### `transfers_df() -> pd.DataFrame`
Mean transfers as DataFrame with columns: `source`, `destination`, `mean_count`.

#### `events_df() -> pd.DataFrame`
Per-species events as DataFrame with columns: `species`, `speciations`, `speciation_losses`, `duplications`, `duplication_losses`, `transfers`, `transfer_losses`, `losses`, `leaves`.

### `EventCounts`

| Attribute | Type | Description |
|-----------|------|-------------|
| `speciations` | `float` | Mean speciation count |
| `speciation_losses` | `float` | Mean speciation-loss count |
| `duplications` | `float` | Mean duplication count |
| `duplication_losses` | `float` | Mean duplication-loss count |
| `transfers` | `float` | Mean transfer count |
| `transfer_losses` | `float` | Mean transfer-loss count |
| `losses` | `float` | Mean loss count |
| `leaves` | `float` | Mean leaf count |

---

## DTL Model Details

### Per-Gene-Copy Model (`simulate_dtl`)

Events occur at a rate proportional to the **number of gene copies**. If there are `k` copies of a gene across species, the total event rate is `k * (lambda_d + lambda_t + lambda_l)`. Duplications create new copies, increasing the rate.

### Per-Species Model (`simulate_dtl_per_species`)

With scalar rates and `s` living species, the proposal rate is
`s * (lambda_d + lambda_t + lambda_l)`. Each proposal chooses a living
species uniformly. An empty species leaves the population unchanged.
Otherwise the simulator chooses one of its copies uniformly.

### Assortative Transfers (`transfer_alpha`)

When `transfer_alpha` is set, transfer recipients are chosen with probability weighted by phylogenetic distance:

```
P(recipient) ~ exp(-alpha * distance(donor, recipient))
```

- `alpha = 0`: Equivalent to uniform (no preference)
- `alpha > 0`: Prefer closer species
- Higher alpha = stronger preference for close relatives

### Replacement Transfers (`replacement_transfer`)

When `replacement_transfer` is set (0.0 to 1.0), each transfer has a probability of being a **replacement transfer**: the transferred gene replaces an existing copy in the recipient species (causing a loss in the recipient), rather than being added alongside existing copies.

- `None` or `0.0`: All transfers are additive
- `1.0`: All transfers are replacements
- `0.5`: 50% chance of replacement per transfer

---

## CSV Formats

### Gene Tree CSV (`to_csv` and `save_csv`)

The [gene tree export](#to_csvfilepathnone---pddataframe) includes 14 columns.
For numeric node IDs and event codes see [bulk exports](#bulk-exports).

### BD Events CSV (`save_bd_events_csv`)

5 columns: `time`, `node_name`, `event_type`, `child1_name`, `child2_name`

### Pairwise Distances CSV (`save_pairwise_distances_csv`)

3 columns: `node1`, `node2`, `distance`

---

## External Dependencies

| Tool | Purpose | Installation |
|------|---------|-------------|
| `thirdkind` | SVG tree visualization | `cargo install thirdkind` |
| `ALERax` | Phylogenetic reconciliation | See [ALERax GitHub](https://github.com/BenoitMorel/AleRax) |
| `pandas` | DataFrame creation | `pip install pandas` |
| `numpy` | Bulk numeric columns | `pip install numpy` |
| `pyarrow` and `numpy` | Arrow tables | `pip install numpy pyarrow` |
| `matplotlib` | LTT plotting | `pip install matplotlib` |
| `IPython` | Jupyter notebook display | `pip install ipython` |

## Branch-specific DTL rates

Branch-specific DTL simulation is available with the `*_with_branch_rates` methods on `SpeciesTree`:

```python
n = species_tree.num_nodes()
lambda_d = [0.1] * n
lambda_t = [0.0] * n
lambda_l = [0.05] * n
origination_probability = [0.0] * n
origination_probability[species_tree.root_index()] = 1.0

gene_tree = species_tree.simulate_dtl_with_branch_rates(
    lambda_d, lambda_t, lambda_l, origination_probability, seed=42
)
```

Each vector must contain exactly one value per species-tree node. Node indices identify branches; the root node index represents the root stem branch. `origination_probability` is a categorical distribution and must sum to `1.0`, so each simulated family has one sampled origin branch.

Batch, iterator, and per-species variants are also available as `simulate_dtl_batch_with_branch_rates`, `simulate_dtl_iter_with_branch_rates`, `simulate_dtl_per_species_with_branch_rates`, `simulate_dtl_per_species_batch_with_branch_rates`, and `simulate_dtl_per_species_iter_with_branch_rates`.

Reuse the same `SpeciesTree` for repeated calls. It keeps the last branch
calendar, separate from the calendar for scalar rates. Per-gene calls
can reuse the calendar across rate changes. Per-species calls also need
the same total rate on each branch. Every call uses its own event rates,
origin probabilities and seed. Changing the calendar leaves existing
iterators unchanged.
