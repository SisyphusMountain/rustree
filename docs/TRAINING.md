# Neural-network training data (not in published builds)

`src/python/training/` builds the arrays a graph neural network reads when it learns to
reconcile gene trees: training samples, per-sample tensors, whole training batches simulated on
the fly, and inference batches. It is research code for one project, so the published package
(`pip install rustree-phylo`, crate `rustree-phylo`) does not contain it.

Build it with the `training` feature (it also turns on `python`):

```bash
maturin develop --release --features training
pytest tests/python_training/
```

Functions it adds to the `rustree` module, with their signatures and docstrings:

```python
def create_training_sample(
    sp_newick_path: str,
    g_newick_path: str,
    xml_path: str,
) -> dict:
    """Create a training sample from species tree, pruned gene tree, and reconciliation XML.

    Replaces the Python ``create_sample()`` function with a fast Rust
    implementation.  The Zombi-format XML (containing ``<recGeneTree>``
    without ``<spTree>``) is parsed for event annotations.

    Args:
        sp_newick_path: Path to species tree Newick file.
        g_newick_path: Path to pruned gene tree Newick file.
        xml_path: Path to reconciliation XML file (Zombi format).

    Returns:
        A dict with keys: ``species_names``, ``g_root_name``,
        ``_gene_root_name``, ``gene_names``, ``g_neighbors``,
        ``g_leaves_names``, ``sp_children``, ``sp_parents``,
        ``true_states``, ``true_events``, ``true_root``,
        ``nb_sp_leaves``, ``nb_g_leaves``, ``sp_tree_path``,
        ``g_tree_path``, ``xml_g_tree_path``.

    Raises:
        ValueError: If files cannot be read or parsed.
    """
    ...

def create_training_sample_from_sim(
    gene_tree: GeneTree,
) -> dict:
    """Create a training sample dict directly from simulated tree objects.

    Equivalent to ``create_training_sample`` but takes a GeneTree (after
    ``sample_extant()``) instead of file paths.

    Args:
        gene_tree: A GeneTree returned by ``sample_extant()``.

    Returns:
        A dict with the same keys as ``create_training_sample`` (minus the
        three ``*_path`` keys which are set to empty strings).

    Raises:
        ValueError: If gene tree data is incomplete.
    """
    ...

def build_training_tensors(
    base_sample: dict,
    seed: int,
    force_mask_last_added: bool,
    predict_root_position: bool,
    sample_order: str = "random",
) -> dict:
    """Build all tensors needed for a training sample in one Rust call.

    Replaces the Python functions: ``unroot_tree``, ``sample_gene_coloring``,
    ``_build_species_tensors``, ``_build_gene_edges``,
    ``_build_gene_event_types``, and the masking/assembly logic in
    ``get_sample``.

    Args:
        base_sample: A dict as returned by ``create_training_sample`` or
            ``create_training_sample_from_sim``.
        seed: RNG seed for sampling.
        force_mask_last_added: Whether to mask the last added node's event.
        predict_root_position: Whether to predict root position.
        sample_order: ``"random"`` or ``"bottom_up"``.

    Returns:
        A dict of numpy arrays ready to be wrapped into ``HeteroData``.
        Keys include: ``x_sp``, ``x_gene``, ``g_true_sp``, ``event_true``,
        ``event_input``, ``frontier_mask``, ``is_leaf``, ``mask_label_node``,
        ``last_added_index``, ``mask_last_added_event``, ``sp_child_edge``,
        ``sp_parent_edge``, ``g_edge``, ``g_dir_edge``, ``root_edge_target``.

    Raises:
        ValueError: If base_sample is missing required keys.
    """
    ...

def build_otf_batch(
    n_sp: int,
    lambda_birth: float,
    mu_death: float,
    sp_seed: int,
    n_gene_trees: int,
    gt_seeds: List[int],
    lambda_d: List[float],
    lambda_t: List[float],
    lambda_l: List[float],
    enable_event: bool,
    enable_root: bool,
    sample_order: str,
    map_coloring_seeds: List[int],
    evt_coloring_seeds: List[int],
    root_coloring_seeds: List[int],
    min_gene_leaves: int,
    max_gene_nodes: int,
    max_retries: int,
) -> dict:
    """Build a complete batched dict of numpy arrays for on-the-fly training.

    Simulates one species tree and *n_gene_trees* gene trees, builds all
    three task tensors (map / evt / root), collates them, and returns flat
    numpy arrays ready for ``batch_to_heterodata()`` in Python.

    The GIL is released during the Rust computation for true parallelism.

    Args:
        n_sp: Target number of extant species.
        lambda_birth: Speciation rate (must be > mu_death).
        mu_death: Extinction rate (must be >= 0).
        sp_seed: Seed for species tree simulation.
        n_gene_trees: Number of gene trees per batch.
        gt_seeds: Per-gene-tree simulation seeds (length ``n_gene_trees``).
        lambda_d: Per-gene-tree duplication rates (length ``n_gene_trees``).
        lambda_t: Per-gene-tree transfer rates (length ``n_gene_trees``).
        lambda_l: Per-gene-tree loss rates (length ``n_gene_trees``).
        enable_event: Include ``evt_*`` keys in the returned dict.
        enable_root: Include ``root_*`` keys in the returned dict.
        sample_order: ``"random"`` or ``"bottom_up"``.
        map_coloring_seeds: Per-sample RNG seeds for map tensors.
        evt_coloring_seeds: Per-sample RNG seeds for event tensors.
        root_coloring_seeds: Per-sample RNG seeds for root tensors.
        min_gene_leaves: Minimum extant gene leaves required.
        max_gene_nodes: Maximum total gene nodes (0 = no limit).
        max_retries: Retry attempts per gene tree slot on simulation failure.

    Returns:
        A dict of numpy arrays for species and gene tensor data.

    Raises:
        ValueError: If inputs are invalid or simulation fails.
    """
    ...

def build_batch_from_samples(
    base_samples: List[Dict[str, Any]],
    enable_event: bool,
    enable_root: bool,
    sample_order: str,
    map_coloring_seeds: List[int],
    evt_coloring_seeds: List[int],
    root_coloring_seeds: List[int],
) -> Dict[str, Any]:
    """Build a training batch from given base samples, in exactly the format of ``build_otf_batch``.

    For gene trees simulated elsewhere: each base sample is the dict
    ``create_training_sample_from_sim`` returns for one reconciled gene tree, all on the same
    species tree. Everything ``build_otf_batch`` does after its simulation is shared, so a batch
    built from the samples ``build_otf_batch`` simulated, with the same seeds, equals its batch.

    Args:
        base_samples: One base sample per gene tree (same ``species_names`` and ``sp_children``).
        enable_event: Include ``evt_*`` keys in the returned dict.
        enable_root: Include ``root_*`` keys in the returned dict.
        sample_order: ``"random"`` or ``"bottom_up"``.
        map_coloring_seeds: Per-sample seeds of the mapping task's tensors.
        evt_coloring_seeds: Per-sample seeds of the event task (read only with ``enable_event``).
        root_coloring_seeds: Per-sample seeds of the root task (read only with ``enable_root``).
    """
    ...

def compute_gcn_norm(
    edge_index: np.ndarray,
    num_nodes: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute GCN normalization on edge indices.

    Adds self-loops and computes D^{-1/2} A D^{-1/2} edge weights.
    Matches PyG's ``gcn_norm(edge_index, None, num_nodes, improved=False,
    add_self_loops=True, flow="source_to_target")``.

    Args:
        edge_index: numpy array of shape ``(2, E)``, dtype ``int32``.
        num_nodes: Number of nodes in the graph.

    Returns:
        Tuple of ``(edge_index_with_self_loops, edge_weights)`` as numpy
        arrays.

    Raises:
        ValueError: If edge_index shape is invalid.
    """
    ...

def build_inference_batch(
    base_sample: dict,
    n_copies: int,
    seed: int,
    sample_order: str,
) -> dict:
    """Build a batched dict of numpy arrays for inference from a base_sample dict.

    Replaces the Python ``get_sample()`` + ``collate()`` path.  Builds task
    tensors, collates *n_copies*, applies GCN norm and computes varlen
    metadata.  Only mapping task tensors are returned.

    Args:
        base_sample: A dict as returned by ``create_training_sample``.
        n_copies: Number of copies to collate into the batch.
        seed: RNG seed.
        sample_order: ``"random"`` or ``"bottom_up"``.

    Returns:
        A dict of numpy arrays in the same format as ``build_otf_batch()``
        (mapping task only).

    Raises:
        ValueError: If base_sample is missing required keys.
    """
    ...
```
