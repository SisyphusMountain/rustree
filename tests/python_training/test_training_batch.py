"""Tests for the batched training/inference tensor builders.

These two functions had no test coverage at all, which was uncomfortable
because both replicate the one species tree across every sample in the batch,
and that replication was written out twice, identically, in the two of them.
The duplicated block is now a single helper, and these tests pin down the
invariants it has to keep.
"""

import numpy as np
import pytest

import rustree

N_SP = 8
N_GENE_TREES = 4


def _otf_batch(n_gene_trees=N_GENE_TREES):
    seeds = list(range(1, n_gene_trees + 1))
    return rustree.build_otf_batch(
        n_sp=N_SP,
        lambda_birth=1.0,
        mu_death=0.3,
        sp_seed=42,
        n_gene_trees=n_gene_trees,
        gt_seeds=seeds,
        lambda_d=[0.3] * n_gene_trees,
        lambda_t=[0.2] * n_gene_trees,
        lambda_l=[0.2] * n_gene_trees,
        enable_event=True,
        enable_root=True,
        sample_order="cladewise",
        map_coloring_seeds=[10 + s for s in seeds],
        evt_coloring_seeds=[20 + s for s in seeds],
        root_coloring_seeds=[30 + s for s in seeds],
        min_gene_leaves=2,
        max_gene_nodes=5000,
        max_retries=50,
    )


def test_otf_batch_returns_arrays():
    batch = _otf_batch()
    assert isinstance(batch, dict)
    for key in ("sp_x", "sp_batch", "sp_sizes", "sp_ptr", "sp_child_ei", "sp_child_ew"):
        assert key in batch, f"missing key {key}"
        assert isinstance(batch[key], np.ndarray)


def test_species_tree_is_replicated_once_per_gene_tree():
    """Every sample shares one species tree, copied n_gene_trees times."""
    batch = _otf_batch()

    # sp_sizes holds one entry per sample, all the same node count.
    assert len(batch["sp_sizes"]) == N_GENE_TREES
    n_sp_nodes = int(batch["sp_sizes"][0])
    assert all(int(s) == n_sp_nodes for s in batch["sp_sizes"])

    # Node features are the single tree's features, repeated.
    assert len(batch["sp_x"]) == N_GENE_TREES * n_sp_nodes
    first = batch["sp_x"][:n_sp_nodes]
    for i in range(1, N_GENE_TREES):
        chunk = batch["sp_x"][i * n_sp_nodes : (i + 1) * n_sp_nodes]
        assert np.array_equal(chunk, first), f"copy {i} differs from copy 0"

    # sp_batch labels each node with the sample it belongs to.
    expected = np.repeat(np.arange(N_GENE_TREES), n_sp_nodes)
    assert np.array_equal(batch["sp_batch"], expected)

    # sp_ptr is the running offset, with one extra entry at the end.
    assert len(batch["sp_ptr"]) == N_GENE_TREES + 1
    assert np.array_equal(
        batch["sp_ptr"], np.arange(N_GENE_TREES + 1) * n_sp_nodes
    )


def test_replicated_edges_are_shifted_by_the_node_offset():
    """Each copy's edges point inside that copy, not into its neighbour."""
    batch = _otf_batch()
    n_sp_nodes = int(batch["sp_sizes"][0])
    src, dst = batch["sp_child_ei"]

    n_edges_per_copy = len(src) // N_GENE_TREES
    base_src = src[:n_edges_per_copy]
    base_dst = dst[:n_edges_per_copy]
    for i in range(1, N_GENE_TREES):
        offset = i * n_sp_nodes
        s = src[i * n_edges_per_copy : (i + 1) * n_edges_per_copy]
        d = dst[i * n_edges_per_copy : (i + 1) * n_edges_per_copy]
        assert np.array_equal(s, base_src + offset)
        assert np.array_equal(d, base_dst + offset)

    # No edge may reference a node outside the batch.
    assert src.min() >= 0 and src.max() < N_GENE_TREES * n_sp_nodes
    assert dst.min() >= 0 and dst.max() < N_GENE_TREES * n_sp_nodes


@pytest.mark.parametrize("n_gene_trees", [1, 2, 5])
def test_batch_size_is_respected(n_gene_trees):
    batch = _otf_batch(n_gene_trees)
    assert len(batch["sp_sizes"]) == n_gene_trees
    assert len(batch["sp_ptr"]) == n_gene_trees + 1
    assert len(batch["sp_x"]) == n_gene_trees * int(batch["sp_sizes"][0])


def test_otf_batch_rejects_mismatched_seed_count():
    with pytest.raises(ValueError):
        rustree.build_otf_batch(
            n_sp=N_SP,
            lambda_birth=1.0,
            mu_death=0.3,
            sp_seed=42,
            n_gene_trees=4,
            gt_seeds=[1, 2],  # too few
            lambda_d=[0.3] * 4,
            lambda_t=[0.2] * 4,
            lambda_l=[0.2] * 4,
            enable_event=False,
            enable_root=False,
            sample_order="cladewise",
            map_coloring_seeds=[1, 2, 3, 4],
            evt_coloring_seeds=[1, 2, 3, 4],
            root_coloring_seeds=[1, 2, 3, 4],
            min_gene_leaves=2,
            max_gene_nodes=5000,
            max_retries=10,
        )


def test_otf_batch_is_deterministic_for_a_seed():
    a = _otf_batch()
    b = _otf_batch()
    assert a.keys() == b.keys()
    for key in a:
        assert np.array_equal(a[key], b[key]), f"{key} differs between runs"


def test_otf_batch_rejects_rate_lists_of_the_wrong_length():
    seeds = list(range(1, N_GENE_TREES + 1))
    with pytest.raises(ValueError, match="lambda_t length"):
        rustree.build_otf_batch(
            n_sp=N_SP,
            lambda_birth=1.0,
            mu_death=0.3,
            sp_seed=42,
            n_gene_trees=N_GENE_TREES,
            gt_seeds=seeds,
            lambda_d=[0.3] * N_GENE_TREES,
            lambda_t=[0.2] * (N_GENE_TREES - 1),
            lambda_l=[0.2] * N_GENE_TREES,
            enable_event=True,
            enable_root=True,
            sample_order="cladewise",
            map_coloring_seeds=[10 + s for s in seeds],
            evt_coloring_seeds=[20 + s for s in seeds],
            root_coloring_seeds=[30 + s for s in seeds],
            min_gene_leaves=2,
            max_gene_nodes=5000,
            max_retries=50,
        )


# build_batch_from_samples: the second half of build_otf_batch, from given samples.

BFS_N_SP = 20
BFS_N_GENE_TREES = 6
BFS_SP_SEED = 7
BFS_RATES = (0.3, 0.2, 0.25)
BFS_MIN_LEAVES = 3
BFS_MAX_NODES = 5000
BFS_MAX_RETRIES = 50


def _bfs_seeds():
    gt = [1000 + 17 * i for i in range(BFS_N_GENE_TREES)]
    return gt, [10 + i for i in gt], [20 + i for i in gt], [30 + i for i in gt]


def _bfs_otf_batch(sample_order):
    gt, m, e, r = _bfs_seeds()
    d, t, l = BFS_RATES
    return rustree.build_otf_batch(
        n_sp=BFS_N_SP, lambda_birth=1.0, mu_death=0.3, sp_seed=BFS_SP_SEED,
        n_gene_trees=BFS_N_GENE_TREES, gt_seeds=gt,
        lambda_d=[d] * BFS_N_GENE_TREES, lambda_t=[t] * BFS_N_GENE_TREES, lambda_l=[l] * BFS_N_GENE_TREES,
        enable_event=True, enable_root=True, sample_order=sample_order,
        map_coloring_seeds=m, evt_coloring_seeds=e, root_coloring_seeds=r,
        min_gene_leaves=BFS_MIN_LEAVES, max_gene_nodes=BFS_MAX_NODES, max_retries=BFS_MAX_RETRIES,
    )


def _bfs_same_samples():
    """The gene trees build_otf_batch simulates, simulated again one by one from Python:
    same species tree (extant part of the same birth-death tree), same per-species simulation,
    same seeds, same retry rule."""
    species = rustree.simulate_species_tree(n=BFS_N_SP, lambda_=1.0, mu=0.3, seed=BFS_SP_SEED).sample_extant()
    gt, _, _, _ = _bfs_seeds()
    d, t, l = BFS_RATES
    samples = []
    for seed in gt:
        for attempt in range(BFS_MAX_RETRIES + 1):
            full = species.simulate_dtl_per_species(lambda_d=d, lambda_t=t, lambda_l=l, require_extant=False,
                                                    seed=seed + attempt)
            if full.num_extant() < BFS_MIN_LEAVES:
                continue
            extant = full.sample_extant()
            if extant.num_nodes() > BFS_MAX_NODES:
                continue
            samples.append(rustree.create_training_sample_from_sim(extant))
            break
        else:
            raise AssertionError(f"gene tree seed {seed}: no tree after {BFS_MAX_RETRIES} retries")
    return samples


@pytest.mark.parametrize("sample_order", ["random", "bottom_up"])
def test_batch_from_samples_equals_otf_batch(sample_order):
    """Built from the very samples build_otf_batch simulated, with the same seeds, the batch is
    identical to build_otf_batch's, array by array (same keys, dtypes, shapes and values)."""
    otf = _bfs_otf_batch(sample_order)
    _, m, e, r = _bfs_seeds()
    built = rustree.build_batch_from_samples(_bfs_same_samples(), True, True, sample_order, m, e, r)
    assert sorted(built) == sorted(otf)
    for key, value in otf.items():
        if isinstance(value, np.ndarray):
            assert built[key].dtype == value.dtype, key
            assert built[key].shape == value.shape, key
            assert np.array_equal(built[key], value), key
        else:
            assert built[key] == value, key


def test_batch_from_samples_without_event_and_root_tasks():
    _, m, _, _ = _bfs_seeds()
    built = rustree.build_batch_from_samples(_bfs_same_samples(), False, False, "random", m, [], [])
    assert not any(k.startswith(("evt_", "root_")) for k in built)
    assert "map_gene_x" in built


def test_batch_from_samples_rejects_wrong_seed_count():
    _, m, e, r = _bfs_seeds()
    with pytest.raises(ValueError, match="map_coloring_seeds length"):
        rustree.build_batch_from_samples(_bfs_same_samples(), True, True, "random", m[:-1], e, r)


def test_batch_from_samples_rejects_two_species_trees():
    samples = _bfs_same_samples()
    other_species = rustree.simulate_species_tree(n=BFS_N_SP, lambda_=1.0, mu=0.3, seed=BFS_SP_SEED + 1).sample_extant()
    other = other_species.simulate_dtl(lambda_d=0.3, lambda_t=0.2, lambda_l=0.25, require_extant=True, seed=5)
    samples[-1] = rustree.create_training_sample_from_sim(other.sample_extant())
    _, m, e, r = _bfs_seeds()
    with pytest.raises(ValueError, match="another species tree"):
        rustree.build_batch_from_samples(samples, True, True, "random", m, e, r)


def test_batch_from_samples_rejects_empty_list():
    with pytest.raises(ValueError, match="no base samples"):
        rustree.build_batch_from_samples([], True, True, "random", [], [], [])


def test_compute_gcn_norm_invalid_shape():
    """Test compute_gcn_norm rejects arrays that are not shape (2, E)."""
    bad_edge_index = np.array([[0, 1, 2]], dtype=np.int32)

    try:
        rustree.compute_gcn_norm(bad_edge_index, 3)
        assert False, "compute_gcn_norm should reject non-(2, E) arrays"
    except ValueError as e:
        assert "shape (2, E)" in str(e)
