# rustree Python tests

Pytest suite for the PyO3 bindings. This file replaces the earlier
`tests/python/docs/` directory, whose per-feature summaries and checklists
duplicated each other and drifted out of date as tests were added.

## Running

Build the extension module first — the tests import `rustree`, so it has to be
installed into the active environment:

```bash
maturin develop --release
pytest tests/python/ -v
```

Useful selections:

```bash
pytest tests/python/test_tree_sampling.py -v      # one file
pytest tests/python/ -k "error" -v                # by name substring
pytest tests/python/ -v -s                        # show print output
pytest tests/python/ --cov=rustree --cov-report=html
```

Tests call `pytest.skip()` when a randomly generated tree doesn't meet a
precondition (for example, too few extant genes to sample a subset), so SKIPPED
results are expected and not failures.

If you get `ModuleNotFoundError: No module named 'rustree'`, the extension
module was not built or not installed into the environment running pytest.

## Test files

| File | Covers |
| --- | --- |
| `test_species_tree.py` | Birth-death species tree simulation, Newick round-trips, tree properties |
| `test_species_tree_extant.py` | Extant-only species tree construction |
| `test_gene_tree.py` | DTL gene tree simulation, gene tree properties, XML/CSV export, `from_reconciliation()` |
| `test_tree_sampling.py` | `sample_by_names()` / induced subtrees: leaf sets, topology preservation, error handling, nested sampling |
| `test_sample_extant_species.py` | Sampling extant species subsets |
| `test_bd_events.py` | `save_bd_events_csv()` and `get_bd_events()` |
| `test_event_types.py` | Event type enumeration and mapping |
| `test_extant_check.py`, `test_extant_vs_extinct.py` | `require_extant` behaviour and extant/extinct classification |
| `test_pairwise_distances.py` | `pairwise_distances()` and `save_pairwise_distances_csv()` |
| `test_induced_transfers.py` | Induced transfer inference |
| `test_alerax_statistics.py` | ALERax reconciliation summary statistics |

## Output-format reference

The two areas below have an output contract that the tests assert against, so
the format is documented here rather than only in the test source.

### Birth-death events

`save_bd_events_csv(filepath)` writes, and `get_bd_events()` returns as a dict
of parallel lists, these columns:

| Column | Meaning |
| --- | --- |
| `time` | Event time, measured backward from the present at 0 |
| `node_name` | Node at which the event occurred |
| `event_type` | `Speciation`, `Extinction`, or `Leaf` |
| `child1_name` | First child (speciation only, otherwise empty) |
| `child2_name` | Second child (speciation only, otherwise empty) |

Event semantics:

- **Speciation** — internal node where a lineage splits; has two children;
  occurs at time > 0.
- **Extinction** — lineage that died before the present; no children; only
  produced by simulated trees with `mu > 0`.
- **Leaf** — extant species; no children; always at time 0.0. The number of
  `Leaf` events equals the number of extant species.

Events are always sorted oldest to most recent, and all times are non-negative.
Trees parsed from Newick yield only `Speciation` and `Leaf` events — a parsed
tree carries no record of extinct lineages.

### Pairwise distances

```python
import rustree

tree = rustree.simulate_species_tree(10, 1.0, 0.3, seed=42)

# "metric" sums branch lengths; "topological" counts edges.
distances = tree.pairwise_distances("metric", leaves_only=True)
topological = tree.pairwise_distances("topological", leaves_only=True)
all_nodes = tree.pairwise_distances("metric", leaves_only=False)

tree.save_pairwise_distances_csv("distances.csv", "metric", leaves_only=True)
```

Returns a pandas DataFrame with columns `node1`, `node2`, `distance`. Self
distances are 0 and the matrix is symmetric. Metric distances are generally
greater than or equal to the corresponding topological distances, and both are
non-negative. `leaves_only=False` includes internal nodes, giving `num_nodes()**2`
rows instead of `num_leaves()**2`.

Complexity is O(n²) in the number of nodes, so prefer `leaves_only=True` on
large trees.
