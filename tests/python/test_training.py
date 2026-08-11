"""
Tests for the ``python/training`` subsystem of rustree.

Covers the seven Python entry points registered in ``src/python/mod.rs``:

* ``create_training_sample``            (file-path / RecPhyloXML path)
* ``create_training_sample_from_sim``   (in-memory ``PyGeneTree`` path)
* ``from_reconciliation``               (hand-built reconciled gene trees)
* ``build_training_tensors``            (per-sample numpy tensors)
* ``compute_gcn_norm``                  (symmetric GCN normalization)
* ``build_inference_batch``             (collation of N copies of one sample)
* ``build_otf_batch``                   (simulate + collate a whole batch)

The tests assert exact shapes/dtypes derived from input sizes, verify
``compute_gcn_norm`` against an independent NumPy reimplementation, and check
that batching does not corrupt, reorder, or mis-offset per-sample content.

Tests marked ``xfail`` document real defects found in the Rust code; see the
``reason`` string on each mark.
"""

import os
import sys

import numpy as np
import pytest

sys.path.insert(
    0,
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "target", "release"),
)
import rustree  # noqa: E402


# =============================================================================
# Fixtures / helpers
# =============================================================================

# A balanced 4-leaf species tree: 7 nodes (4 leaves, 3 internal).
SP_NEWICK = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;"
SP_NODES = 7
SP_LEAVES = 4

# A balanced 4-leaf gene tree perfectly matching the species tree: 7 nodes.
G_NEWICK = "((a1:1,b1:1)n1:1,(c1:1,d1:1)n2:1)groot:0;"
G_NODES = 7
G_LEAVES = 4

NODE_SPECIES = {
    "a1": "A",
    "b1": "B",
    "c1": "C",
    "d1": "D",
    "n1": "AB",
    "n2": "CD",
    "groot": "root",
}
NODE_EVENTS = {"a1": 3, "b1": 3, "c1": 3, "d1": 3, "n1": 0, "n2": 0, "groot": 0}

# Species order is preorder of SP_NEWICK.
SPECIES_PREORDER = ["root", "AB", "A", "B", "CD", "C", "D"]


def make_gene_tree(g_newick=G_NEWICK, node_species=None, node_events=None):
    """Build a reconciled PyGeneTree from the fixed species tree."""
    return rustree.from_reconciliation(
        SP_NEWICK,
        g_newick,
        NODE_SPECIES if node_species is None else node_species,
        NODE_EVENTS if node_events is None else node_events,
    )


def make_base_sample(**kwargs):
    """Build the base_sample dict for the fixed 4-leaf gene tree."""
    return rustree.create_training_sample_from_sim(make_gene_tree(**kwargs))


@pytest.fixture(scope="module")
def base_sample():
    return make_base_sample()


@pytest.fixture(scope="module")
def big_base_sample():
    """A larger, simulated sample (18 gene leaves) for sampling-path coverage."""
    sp = rustree.simulate_species_tree(12, 1.0, 0.3, seed=7)
    gt = sp.simulate_dtl(0.3, 0.2, 0.2, seed=11).sample_extant()
    return rustree.create_training_sample_from_sim(gt)


def gcn_norm_numpy(src, dst, num_nodes):
    """Independent NumPy reimplementation of D^-1/2 (A+I) D^-1/2 edge weights.

    Mirrors PyG's ``gcn_norm(..., improved=False, add_self_loops=True,
    flow="source_to_target")``: degree is the *in*-degree (count over dst).
    """
    src = np.asarray(src, dtype=np.int64)
    dst = np.asarray(dst, dtype=np.int64)
    loops = np.arange(num_nodes, dtype=np.int64)
    new_src = np.concatenate([src, loops])
    new_dst = np.concatenate([dst, loops])
    deg = np.bincount(new_dst, minlength=num_nodes).astype(np.float64)
    inv_sqrt = np.zeros(num_nodes, dtype=np.float64)
    nz = deg > 0
    inv_sqrt[nz] = deg[nz] ** -0.5
    w = inv_sqrt[new_src] * inv_sqrt[new_dst]
    return new_src, new_dst, w


def as_arrays(d):
    """Materialize a returned dict, keeping numpy arrays as-is."""
    return {k: d[k] for k in d}


OTF_BASE_KWARGS = dict(
    n_sp=6,
    lambda_birth=1.0,
    mu_death=0.3,
    sp_seed=42,
    n_gene_trees=3,
    gt_seeds=[1, 2, 3],
    lambda_d=0.3,
    lambda_t=0.2,
    lambda_l=0.2,
    enable_event=True,
    enable_root=True,
    sample_order="random",
    map_coloring_seeds=[10, 11, 12],
    evt_coloring_seeds=[20, 21, 22],
    root_coloring_seeds=[30, 31, 32],
    min_gene_leaves=2,
    max_gene_nodes=0,
    max_retries=20,
)


def otf(**overrides):
    kw = dict(OTF_BASE_KWARGS)
    kw.update(overrides)
    return rustree.build_otf_batch(**kw)


@pytest.fixture(scope="module")
def otf_batch():
    return otf()


# =============================================================================
# from_reconciliation
# =============================================================================


def test_from_reconciliation_builds_tree():
    gt = make_gene_tree()
    assert gt.num_nodes() == G_NODES
    nw = gt.to_newick()
    for name in NODE_SPECIES:
        assert name in nw


def test_from_reconciliation_defaults_missing_events():
    """Nodes absent from node_events default to Leaf (no children) / Speciation."""
    gt = make_gene_tree(node_events={})
    sample = rustree.create_training_sample_from_sim(gt)
    events = dict(sample["true_events"])
    assert events["a1"] == 3 and events["d1"] == 3  # leaves -> Leaf
    assert events["n1"] == 0 and events["groot"] == 0  # internal -> Speciation


def test_from_reconciliation_all_event_codes_accepted():
    for code in (0, 1, 2, 3, 4):
        ev = dict(NODE_EVENTS)
        ev["n1"] = code
        gt = make_gene_tree(node_events=ev)
        assert gt.num_nodes() == G_NODES


def test_from_reconciliation_invalid_event_code():
    ev = dict(NODE_EVENTS)
    ev["n1"] = 99
    with pytest.raises(ValueError):
        make_gene_tree(node_events=ev)


def test_from_reconciliation_unknown_species():
    """A gene node mapped to a species absent from the species tree is rejected."""
    ns = dict(NODE_SPECIES)
    ns["a1"] = "NOT_A_SPECIES"
    with pytest.raises(ValueError):
        make_gene_tree(node_species=ns)


def test_from_reconciliation_bad_newick():
    with pytest.raises(ValueError):
        rustree.from_reconciliation(SP_NEWICK, "(((", NODE_SPECIES, NODE_EVENTS)
    with pytest.raises(ValueError):
        rustree.from_reconciliation("(((", G_NEWICK, NODE_SPECIES, NODE_EVENTS)


def test_from_reconciliation_missing_mapping_detected_downstream():
    """Unmapped gene nodes are allowed at build time but rejected at extraction."""
    ns = dict(NODE_SPECIES)
    del ns["a1"]
    gt = make_gene_tree(node_species=ns)
    with pytest.raises(ValueError):
        rustree.create_training_sample_from_sim(gt)


# =============================================================================
# create_training_sample_from_sim
# =============================================================================


def test_base_sample_keys(base_sample):
    expected = {
        "species_names",
        "g_root_name",
        "_gene_root_name",
        "gene_names",
        "g_neighbors",
        "g_leaves_names",
        "sp_children",
        "sp_parents",
        "true_states",
        "true_events",
        "true_root",
        "nb_sp_leaves",
        "nb_g_leaves",
        "sp_tree_path",
        "g_tree_path",
        "xml_g_tree_path",
    }
    assert set(base_sample.keys()) == expected


def test_base_sample_species_preorder(base_sample):
    assert list(base_sample["species_names"]) == SPECIES_PREORDER
    assert base_sample["nb_sp_leaves"] == SP_LEAVES
    assert dict(base_sample["sp_children"]) == {
        "root": ["AB", "CD"],
        "AB": ["A", "B"],
        "CD": ["C", "D"],
    }
    assert dict(base_sample["sp_parents"]) == {
        "AB": ["root"],
        "A": ["AB"],
        "B": ["AB"],
        "CD": ["root"],
        "C": ["CD"],
        "D": ["CD"],
    }


def test_base_sample_gene_structure(base_sample):
    assert base_sample["g_root_name"] == "groot"
    assert base_sample["_gene_root_name"] == base_sample["g_root_name"]
    assert base_sample["nb_g_leaves"] == G_LEAVES
    assert sorted(base_sample["g_leaves_names"]) == ["a1", "b1", "c1", "d1"]
    # gene_names is every node except the root
    assert base_sample["g_root_name"] not in base_sample["gene_names"]
    assert len(base_sample["gene_names"]) == G_NODES - 1
    assert base_sample["true_root"] == ["n1", "n2"]


def test_base_sample_neighbors_are_symmetric(base_sample):
    nbrs = {k: list(v) for k, v in base_sample["g_neighbors"].items()}
    assert len(nbrs) == G_NODES
    for u, vs in nbrs.items():
        for v in vs:
            assert v in nbrs, f"neighbor {v} of {u} is not a key"
            assert u in nbrs[v], f"adjacency not symmetric for ({u}, {v})"
    # a tree on G_NODES nodes has G_NODES - 1 undirected edges
    total_half_edges = sum(len(v) for v in nbrs.values())
    assert total_half_edges == 2 * (G_NODES - 1)


def test_base_sample_states_and_events(base_sample):
    assert dict(base_sample["true_states"]) == NODE_SPECIES
    events = dict(base_sample["true_events"])
    assert set(events) == set(NODE_SPECIES)
    assert all(v in (0, 1, 2, 3) for v in events.values())


def test_base_sample_paths_empty_for_sim(base_sample):
    assert base_sample["sp_tree_path"] == ""
    assert base_sample["g_tree_path"] == ""
    assert base_sample["xml_g_tree_path"] == ""


# =============================================================================
# create_training_sample (file / XML path)
# =============================================================================


@pytest.fixture(scope="module")
def sample_files(tmp_path_factory):
    d = tmp_path_factory.mktemp("training")
    sp_path = d / "sp.nwk"
    g_path = d / "g.nwk"
    xml_path = d / "g.xml"
    sp_path.write_text(SP_NEWICK)
    g_path.write_text(G_NEWICK)
    make_gene_tree().save_xml(str(xml_path))
    return str(sp_path), str(g_path), str(xml_path)


def test_create_training_sample_matches_from_sim(sample_files, base_sample):
    sp_path, g_path, xml_path = sample_files
    sample = rustree.create_training_sample(sp_path, g_path, xml_path)
    assert set(sample.keys()) == set(base_sample.keys())
    for key in sample:
        if key.endswith("_path"):
            continue
        assert sample[key] == base_sample[key], f"key {key} differs"
    assert sample["sp_tree_path"] == sp_path
    assert sample["g_tree_path"] == g_path
    assert sample["xml_g_tree_path"] == xml_path


@pytest.mark.parametrize("which", [0, 1, 2])
def test_create_training_sample_missing_file(sample_files, which):
    paths = list(sample_files)
    paths[which] = "/definitely/does/not/exist.txt"
    with pytest.raises(ValueError):
        rustree.create_training_sample(*paths)


def test_create_training_sample_mismatched_gene_tree(sample_files, tmp_path):
    """A gene tree whose node names are absent from the XML must raise."""
    sp_path, _, xml_path = sample_files
    other = tmp_path / "other.nwk"
    other.write_text("((x1:1,y1:1)m1:1,(z1:1,w1:1)m2:1)mroot:0;")
    with pytest.raises(ValueError):
        rustree.create_training_sample(sp_path, str(other), xml_path)


def test_create_training_sample_mismatched_species_tree(sample_files, tmp_path):
    """A species tree lacking the species referenced by the XML must raise."""
    _, g_path, xml_path = sample_files
    other = tmp_path / "other_sp.nwk"
    other.write_text("((X:1,Y:1)XY:1,(Z:1,W:1)ZW:1)sroot:0;")
    with pytest.raises(ValueError):
        rustree.create_training_sample(str(other), g_path, xml_path)


# =============================================================================
# build_training_tensors -- shapes and dtypes
# =============================================================================

INT32_KEYS = ["x_sp", "x_gene", "g_true_sp", "event_true", "event_input"]
UINT8_KEYS = ["frontier_mask", "is_leaf", "mask_label_node"]
EDGE_KEYS = ["sp_child_edge", "sp_parent_edge", "g_edge", "g_dir_edge"]
SCALAR_KEYS = ["last_added_index", "mask_last_added_event", "root_edge_target"]


def test_build_training_tensors_keys_and_dtypes(base_sample):
    t = rustree.build_training_tensors(base_sample, 0, False, False, "random")
    assert set(t.keys()) == set(INT32_KEYS + UINT8_KEYS + EDGE_KEYS + SCALAR_KEYS)
    for k in INT32_KEYS:
        assert t[k].dtype == np.int32, k
        assert t[k].ndim == 1, k
    for k in UINT8_KEYS:
        assert t[k].dtype == np.uint8, k
        assert t[k].ndim == 1, k
    for k in EDGE_KEYS:
        assert t[k].dtype == np.int32, k
        assert t[k].ndim == 2 and t[k].shape[0] == 2, k
    assert isinstance(t["last_added_index"], int)
    assert isinstance(t["mask_last_added_event"], bool)
    assert isinstance(t["root_edge_target"], int)


def test_build_training_tensors_exact_shapes_root_task(base_sample):
    """predict_root_position=True: the tree is unrooted, so root node is dropped."""
    t = rustree.build_training_tensors(base_sample, 0, False, True, "random")
    n_gene = G_NODES - 1  # 6 unrooted gene nodes
    n_edges = n_gene - 1  # 5 undirected edges in a tree
    for k in ["x_gene", "g_true_sp", "event_true", "event_input"] + UINT8_KEYS:
        assert t[k].shape == (n_gene,), k
    assert t["x_sp"].shape == (SP_NODES,)
    assert t["sp_child_edge"].shape == (2, SP_NODES - 1)
    assert t["sp_parent_edge"].shape == (2, SP_NODES - 1)
    assert t["g_dir_edge"].shape == (2, n_edges)
    assert t["g_edge"].shape == (2, 2 * n_edges)


def test_build_training_tensors_shape_relations(big_base_sample):
    for seed in range(6):
        for fmla, prp in [(False, False), (True, False), (False, True)]:
            t = rustree.build_training_tensors(big_base_sample, seed, fmla, prp, "random")
            n_gene = t["x_gene"].shape[0]
            for k in ["g_true_sp", "event_true", "event_input"] + UINT8_KEYS:
                assert t[k].shape == (n_gene,), (k, seed, fmla, prp)
            e = t["g_dir_edge"].shape[1]
            assert e == n_gene - 1  # spanning tree
            assert t["g_edge"].shape == (2, 2 * e)
            assert t["x_sp"].shape[0] == len(big_base_sample["species_names"])


def test_build_training_tensors_x_sp_is_one_based_identity(base_sample):
    t = rustree.build_training_tensors(base_sample, 0, False, True, "random")
    np.testing.assert_array_equal(t["x_sp"], np.arange(1, SP_NODES + 1, dtype=np.int32))


def test_build_training_tensors_species_edges_are_reversed_pairs(base_sample):
    t = rustree.build_training_tensors(base_sample, 3, False, True, "random")
    child, parent = t["sp_child_edge"], t["sp_parent_edge"]
    np.testing.assert_array_equal(child[0], parent[1])
    np.testing.assert_array_equal(child[1], parent[0])
    # every (parent, child) pair from sp_children must appear exactly once
    names = list(base_sample["species_names"])
    idx = {n: i for i, n in enumerate(names)}
    expected = {
        (idx[p], idx[c]) for p, cs in base_sample["sp_children"].items() for c in cs
    }
    got = set(zip(child[0].tolist(), child[1].tolist()))
    assert got == expected


def test_build_training_tensors_gene_edges_symmetric(base_sample):
    t = rustree.build_training_tensors(base_sample, 0, False, True, "random")
    d = t["g_dir_edge"]
    u = t["g_edge"]
    # g_edge interleaves (a,b),(b,a) for each directed edge
    np.testing.assert_array_equal(u[0][0::2], d[0])
    np.testing.assert_array_equal(u[1][0::2], d[1])
    np.testing.assert_array_equal(u[0][1::2], d[1])
    np.testing.assert_array_equal(u[1][1::2], d[0])
    # canonical direction: src < dst, sorted lexicographically
    assert np.all(d[0] < d[1])
    pairs = list(zip(d[0].tolist(), d[1].tolist()))
    assert pairs == sorted(pairs)


def test_build_training_tensors_species_ids_match_names(base_sample):
    t = rustree.build_training_tensors(base_sample, 0, False, True, "random")
    names = list(base_sample["species_names"])
    sp_id = {n: i + 1 for i, n in enumerate(names)}
    # gene node order is the sorted list of unrooted node names
    g_names = sorted(n for n in base_sample["g_neighbors"] if n != base_sample["g_root_name"])
    expected = np.array([sp_id[base_sample["true_states"][n]] for n in g_names], dtype=np.int32)
    np.testing.assert_array_equal(t["g_true_sp"], expected)


# =============================================================================
# build_training_tensors -- masking semantics
# =============================================================================


def test_root_task_selects_every_node(base_sample):
    """predict_root_position=True colours the entire tree (nothing masked)."""
    t = rustree.build_training_tensors(base_sample, 5, False, True, "random")
    np.testing.assert_array_equal(t["x_gene"], t["g_true_sp"])
    np.testing.assert_array_equal(t["event_input"], t["event_true"])
    assert t["frontier_mask"].sum() == 0
    assert t["mask_label_node"].sum() == 0
    assert t["last_added_index"] == -1
    assert t["mask_last_added_event"] is False


def test_root_task_root_edge_target_points_at_true_root(base_sample):
    t = rustree.build_training_tensors(base_sample, 5, False, True, "random")
    tgt = t["root_edge_target"]
    assert 0 <= tgt < t["g_dir_edge"].shape[1]
    g_names = sorted(n for n in base_sample["g_neighbors"] if n != base_sample["g_root_name"])
    idx = {n: i for i, n in enumerate(g_names)}
    want = sorted(idx[n] for n in base_sample["true_root"])
    got = sorted(t["g_dir_edge"][:, tgt].tolist())
    assert got == want


def test_masked_nodes_have_zero_x_gene_and_event_4(big_base_sample):
    """x_gene == 0 exactly on unselected nodes, which also carry event_input == 4."""
    for seed in range(8):
        t = rustree.build_training_tensors(big_base_sample, seed, False, False, "random")
        masked = t["x_gene"] == 0
        np.testing.assert_array_equal(masked, t["event_input"] == 4)
        # selected nodes carry the true species id and the true event
        sel = ~masked
        np.testing.assert_array_equal(t["x_gene"][sel], t["g_true_sp"][sel])
        np.testing.assert_array_equal(t["event_input"][sel], t["event_true"][sel])


def test_leaves_always_selected_and_labelled_leaf(big_base_sample):
    for seed in range(6):
        t = rustree.build_training_tensors(big_base_sample, seed, False, False, "random")
        leaf = t["is_leaf"].astype(bool)
        assert leaf.sum() > 0
        assert np.all(t["event_true"][leaf] == 3)
        assert np.all(t["x_gene"][leaf] != 0)


def test_force_mask_last_added_marks_exactly_one_node(big_base_sample):
    """When mask_last_added_event is set, that node's event is masked and labelled."""
    seen_masked = False
    for seed in range(20):
        t = rustree.build_training_tensors(big_base_sample, seed, True, False, "random")
        if not t["mask_last_added_event"]:
            assert t["mask_label_node"].sum() == 0
            continue
        seen_masked = True
        idx = t["last_added_index"]
        assert idx >= 0
        assert t["mask_label_node"].sum() == 1
        assert t["mask_label_node"][idx] == 1
        assert t["event_input"][idx] == 4
        # the species label of the masked node is still provided
        assert t["x_gene"][idx] == t["g_true_sp"][idx]
    assert seen_masked, "force_mask_last_added never triggered across 20 seeds"


def test_frontier_and_leaf_masks_are_disjoint(big_base_sample):
    for seed in range(8):
        t = rustree.build_training_tensors(big_base_sample, seed, False, False, "random")
        assert not np.any(t["frontier_mask"] & t["is_leaf"])


def test_event_values_in_range(big_base_sample):
    for seed in range(6):
        t = rustree.build_training_tensors(big_base_sample, seed, False, False, "random")
        assert np.all((t["event_true"] >= 0) & (t["event_true"] <= 3))
        assert np.all((t["event_input"] >= 0) & (t["event_input"] <= 4))
        assert np.all((t["g_true_sp"] >= 1) & (t["g_true_sp"] <= t["x_sp"].shape[0]))


def test_bottom_up_sample_order_runs(big_base_sample):
    t = rustree.build_training_tensors(big_base_sample, 3, False, False, "bottom_up")
    assert t["x_gene"].shape == t["g_true_sp"].shape


def test_unknown_sample_order_is_silently_treated_as_random(big_base_sample):
    """Documented current behaviour: only "bottom_up" is special-cased."""
    t = rustree.build_training_tensors(big_base_sample, 3, False, True, "not-an-order")
    ref = rustree.build_training_tensors(big_base_sample, 3, False, True, "random")
    np.testing.assert_array_equal(t["g_true_sp"], ref["g_true_sp"])


# =============================================================================
# build_training_tensors -- error paths
# =============================================================================


@pytest.mark.parametrize(
    "missing",
    [
        "g_root_name",
        "nb_g_leaves",
        "species_names",
        "g_leaves_names",
        "true_root",
        "g_neighbors",
        "sp_children",
        "true_states",
        "true_events",
    ],
)
def test_build_training_tensors_missing_key(base_sample, missing):
    d = dict(base_sample)
    del d[missing]
    with pytest.raises(ValueError):
        rustree.build_training_tensors(d, 0, False, False, "random")


def test_build_training_tensors_unknown_species(base_sample):
    d = dict(base_sample)
    d["true_states"] = {k: ("GHOST" if k == "a1" else v) for k, v in base_sample["true_states"].items()}
    with pytest.raises(ValueError):
        rustree.build_training_tensors(d, 0, False, True, "random")


def test_build_training_tensors_node_missing_from_true_states(base_sample):
    d = dict(base_sample)
    states = dict(base_sample["true_states"])
    del states["a1"]
    d["true_states"] = states
    with pytest.raises(ValueError):
        rustree.build_training_tensors(d, 0, False, True, "random")


def test_build_training_tensors_empty_base_sample():
    with pytest.raises(ValueError):
        rustree.build_training_tensors({}, 0, False, False, "random")


def test_build_training_tensors_two_leaf_tree():
    """Smallest tree that still has a bifurcating root works."""
    gt = rustree.from_reconciliation(
        SP_NEWICK,
        "(a1:1,c1:1)groot:0;",
        {"a1": "A", "c1": "C", "groot": "root"},
        {"a1": 3, "c1": 3, "groot": 0},
    )
    bs = rustree.create_training_sample_from_sim(gt)
    t = rustree.build_training_tensors(bs, 0, False, True, "random")
    assert t["x_gene"].shape == (2,)
    assert t["g_dir_edge"].shape == (2, 1)
    assert t["root_edge_target"] == 0


@pytest.mark.xfail(
    reason=(
        "BUG: build_training_tensors indexes true_root[0]/true_root[1] unconditionally "
        "(src/python/training/tensors.rs:805-811). A single-leaf gene tree has an empty "
        "true_root, so the call panics with 'index out of bounds: the len is 0 but the "
        "index is 0' and surfaces as pyo3_runtime.PanicException (a BaseException, not "
        "an Exception) instead of a ValueError. build_task_tensors_internal handles this "
        "correctly with .first()/.get(1), so build_otf_batch/build_inference_batch are "
        "unaffected."
    ),
    raises=BaseException,
    strict=False,
)
def test_build_training_tensors_single_leaf_tree_raises_value_error():
    gt = rustree.from_reconciliation(SP_NEWICK, "a1:1;", {"a1": "A"}, {"a1": 3})
    bs = rustree.create_training_sample_from_sim(gt)
    assert list(bs["true_root"]) == []
    with pytest.raises(ValueError):
        rustree.build_training_tensors(bs, 0, False, False, "random")


# =============================================================================
# build_training_tensors -- determinism
# =============================================================================


def test_build_training_tensors_deterministic_structure(big_base_sample):
    """The parts of the output that do not depend on node ordering are stable."""
    runs = [
        rustree.build_training_tensors(big_base_sample, 3, False, False, "random")
        for _ in range(8)
    ]
    for r in runs[1:]:
        np.testing.assert_array_equal(r["g_true_sp"], runs[0]["g_true_sp"])
        np.testing.assert_array_equal(r["event_true"], runs[0]["event_true"])
        np.testing.assert_array_equal(r["is_leaf"], runs[0]["is_leaf"])
        np.testing.assert_array_equal(r["g_edge"], runs[0]["g_edge"])
        np.testing.assert_array_equal(r["g_dir_edge"], runs[0]["g_dir_edge"])
        # the *number* of coloured nodes is drawn from the seeded RNG, so it is stable
        assert int((r["x_gene"] != 0).sum()) == int((runs[0]["x_gene"] != 0).sum())


def test_build_training_tensors_root_task_is_deterministic(base_sample, big_base_sample):
    """predict_root_position=True never consults the RNG, so it must be stable."""
    for sample in (base_sample, big_base_sample):
        runs = [
            rustree.build_training_tensors(sample, 0, False, True, "random") for _ in range(5)
        ]
        for r in runs[1:]:
            for k in INT32_KEYS + UINT8_KEYS + ["g_edge", "g_dir_edge"]:
                np.testing.assert_array_equal(r[k], runs[0][k], err_msg=k)


@pytest.mark.xfail(
    reason=(
        "BUG: seeded calls to build_training_tensors are NOT reproducible. The frontier "
        "sampler builds node_list from g_neighbors_unrooted.keys() (a std HashMap with a "
        "per-instance RandomState, src/python/training/tensors.rs:530), so the order the "
        "RNG indexes into differs between calls. Identical (base_sample, seed) inputs "
        "therefore colour different gene nodes: x_gene / event_input / frontier_mask "
        "change run to run. Same root cause in build_task_tensors_internal:130."
    ),
    strict=False,
)
def test_build_training_tensors_seeded_calls_are_reproducible(big_base_sample):
    for seed in range(6):
        runs = [
            rustree.build_training_tensors(big_base_sample, seed, False, False, "random")
            for _ in range(12)
        ]
        for r in runs[1:]:
            np.testing.assert_array_equal(r["x_gene"], runs[0]["x_gene"])
            np.testing.assert_array_equal(r["event_input"], runs[0]["event_input"])
            np.testing.assert_array_equal(r["frontier_mask"], runs[0]["frontier_mask"])


@pytest.mark.xfail(
    reason=(
        "BUG: the species edge tensors are emitted in HashMap iteration order "
        "(`for (p, children) in &sp_children`, src/python/training/tensors.rs:666), so "
        "sp_child_edge / sp_parent_edge columns are permuted differently on every call "
        "even for identical inputs and seeds. The edge *set* is correct, but any "
        "consumer that caches or compares edge_index positionally (or pairs it with "
        "separately-computed edge weights) will see different tensors run to run. "
        "build_inference_batch has the same issue (collation.rs:816); build_otf_batch "
        "does not, because it walks the species tree in preorder."
    ),
    strict=False,
)
def test_build_training_tensors_species_edge_order_is_stable(base_sample):
    runs = [
        rustree.build_training_tensors(base_sample, 12345, False, True, "random")
        for _ in range(20)
    ]
    for r in runs[1:]:
        np.testing.assert_array_equal(r["sp_child_edge"], runs[0]["sp_child_edge"])
        np.testing.assert_array_equal(r["sp_parent_edge"], runs[0]["sp_parent_edge"])


# =============================================================================
# compute_gcn_norm
# =============================================================================


def test_gcn_norm_shapes_and_dtypes():
    ei = np.array([[0, 1, 1, 2], [1, 0, 2, 1]], dtype=np.int32)
    out_ei, out_ew = rustree.compute_gcn_norm(ei, 3)
    assert out_ei.dtype == np.int32
    assert out_ew.dtype == np.float32
    assert out_ei.shape == (2, 4 + 3)  # original edges + one self-loop per node
    assert out_ew.shape == (4 + 3,)


def test_gcn_norm_appends_self_loops_in_node_order():
    ei = np.array([[0, 1, 1, 2], [1, 0, 2, 1]], dtype=np.int32)
    n = 3
    out_ei, _ = rustree.compute_gcn_norm(ei, n)
    np.testing.assert_array_equal(out_ei[:, :4], ei)
    np.testing.assert_array_equal(out_ei[0, 4:], np.arange(n))
    np.testing.assert_array_equal(out_ei[1, 4:], np.arange(n))


def test_gcn_norm_matches_numpy_reference():
    """Hand-built path graph 0-1-2 plus a disconnected edge 3->4."""
    src = np.array([0, 1, 1, 2, 3], dtype=np.int32)
    dst = np.array([1, 0, 2, 1, 4], dtype=np.int32)
    n = 5
    out_ei, out_ew = rustree.compute_gcn_norm(np.vstack([src, dst]), n)
    exp_src, exp_dst, exp_w = gcn_norm_numpy(src, dst, n)
    np.testing.assert_array_equal(out_ei[0], exp_src)
    np.testing.assert_array_equal(out_ei[1], exp_dst)
    np.testing.assert_allclose(out_ew, exp_w, rtol=1e-6, atol=1e-7)


def test_gcn_norm_matches_dense_symmetric_formula():
    """For a symmetric edge set, weights equal D^-1/2 (A+I) D^-1/2 entries."""
    edges = [(0, 1), (1, 2), (2, 3), (1, 3)]
    src = np.array([a for a, b in edges] + [b for a, b in edges], dtype=np.int32)
    dst = np.array([b for a, b in edges] + [a for a, b in edges], dtype=np.int32)
    n = 4
    a = np.zeros((n, n))
    for u, v in edges:
        a[u, v] = a[v, u] = 1.0
    a_hat = a + np.eye(n)
    deg = a_hat.sum(axis=0)
    d_inv = np.diag(deg**-0.5)
    dense = d_inv @ a_hat @ d_inv

    out_ei, out_ew = rustree.compute_gcn_norm(np.vstack([src, dst]), n)
    for j in range(out_ei.shape[1]):
        s, d = int(out_ei[0, j]), int(out_ei[1, j])
        np.testing.assert_allclose(out_ew[j], dense[s, d], rtol=1e-6, atol=1e-7)


def test_gcn_norm_isolated_node_has_no_nan():
    """A node touched by no edge still gets its self-loop -> weight exactly 1.0."""
    ei = np.array([[0, 1], [1, 0]], dtype=np.int32)
    n = 4  # nodes 2 and 3 are isolated
    out_ei, out_ew = rustree.compute_gcn_norm(ei, n)
    assert np.all(np.isfinite(out_ew))
    assert not np.any(np.isnan(out_ew))
    loops = {int(out_ei[0, j]): float(out_ew[j]) for j in range(2, out_ei.shape[1])}
    assert loops[2] == pytest.approx(1.0)
    assert loops[3] == pytest.approx(1.0)


def test_gcn_norm_empty_edge_index():
    out_ei, out_ew = rustree.compute_gcn_norm(np.zeros((2, 0), dtype=np.int32), 4)
    assert out_ei.shape == (2, 4)
    assert out_ew.shape == (4,)
    np.testing.assert_allclose(out_ew, np.ones(4), rtol=1e-6)


def test_gcn_norm_zero_nodes_and_zero_edges():
    out_ei, out_ew = rustree.compute_gcn_norm(np.zeros((2, 0), dtype=np.int32), 0)
    assert out_ei.shape == (2, 0)
    assert out_ew.shape == (0,)


def test_gcn_norm_duplicate_and_self_edges_are_kept():
    """Existing self-loops are not deduplicated; they add to the degree."""
    ei = np.array([[0, 0], [0, 1]], dtype=np.int32)
    out_ei, out_ew = rustree.compute_gcn_norm(ei, 2)
    exp_src, exp_dst, exp_w = gcn_norm_numpy(ei[0], ei[1], 2)
    np.testing.assert_array_equal(out_ei[0], exp_src)
    np.testing.assert_array_equal(out_ei[1], exp_dst)
    np.testing.assert_allclose(out_ew, exp_w, rtol=1e-6, atol=1e-7)


def test_gcn_norm_handles_fortran_order_input():
    ei = np.asfortranarray(np.array([[0, 1, 1, 2], [1, 0, 2, 1]], dtype=np.int32))
    out_ei, out_ew = rustree.compute_gcn_norm(ei, 3)
    ref_ei, ref_ew = rustree.compute_gcn_norm(np.ascontiguousarray(ei), 3)
    np.testing.assert_array_equal(out_ei, ref_ei)
    np.testing.assert_allclose(out_ew, ref_ew)


def test_gcn_norm_is_deterministic():
    ei = np.array([[0, 1, 1, 2], [1, 0, 2, 1]], dtype=np.int32)
    runs = [rustree.compute_gcn_norm(ei, 3) for _ in range(5)]
    for e, w in runs[1:]:
        np.testing.assert_array_equal(e, runs[0][0])
        np.testing.assert_array_equal(w, runs[0][1])


def test_gcn_norm_rejects_wrong_first_dim():
    with pytest.raises(ValueError):
        rustree.compute_gcn_norm(np.array([[0], [1], [2]], dtype=np.int32), 3)


@pytest.mark.parametrize(
    "ei",
    [
        np.array([[0], [9]], dtype=np.int32),  # dst out of range
        np.array([[9], [0]], dtype=np.int32),  # src out of range
        np.array([[0], [-1]], dtype=np.int32),  # negative index
        np.array([[0], [3]], dtype=np.int32),  # == num_nodes
    ],
)
def test_gcn_norm_rejects_out_of_range_indices(ei):
    with pytest.raises(ValueError):
        rustree.compute_gcn_norm(ei, 3)


@pytest.mark.parametrize(
    "bad",
    [
        np.array([[0, 1], [1, 0]], dtype=np.int64),
        np.array([[0, 1], [1, 0]], dtype=np.float32),
        np.array([0, 1], dtype=np.int32),  # 1-D
    ],
)
def test_gcn_norm_rejects_wrong_dtype_or_rank(bad):
    with pytest.raises(TypeError):
        rustree.compute_gcn_norm(bad, 2)


def test_gcn_norm_on_real_gene_edges(base_sample):
    t = rustree.build_training_tensors(base_sample, 0, False, True, "random")
    ei = t["g_edge"]
    n = t["x_gene"].shape[0]
    out_ei, out_ew = rustree.compute_gcn_norm(ei, n)
    exp_src, exp_dst, exp_w = gcn_norm_numpy(ei[0], ei[1], n)
    np.testing.assert_array_equal(out_ei[0], exp_src)
    np.testing.assert_array_equal(out_ei[1], exp_dst)
    np.testing.assert_allclose(out_ew, exp_w, rtol=1e-6, atol=1e-7)
    assert np.all(np.isfinite(out_ew))
    assert np.all(out_ew > 0)


# =============================================================================
# build_inference_batch
# =============================================================================

MAP_KEYS = [
    "map_gene_x",
    "map_gene_y",
    "map_event",
    "map_event_true",
    "map_is_leaf",
    "map_frontier_mask",
    "map_mask_label_node",
    "map_gene_ei",
    "map_gene_ew",
    "map_g_dir_edge",
    "map_true_root_index",
    "map_g_ptr",
    "map_g_sizes",
    "map_g_batch",
    "map_root_edges_ptr",
    "map_cu_g",
    "map_max_g",
]
SP_KEYS = [
    "sp_x",
    "sp_child_ei",
    "sp_child_ew",
    "sp_parent_ei",
    "sp_parent_ew",
    "sp_ptr",
    "sp_sizes",
    "sp_batch",
    "cu_sp",
    "max_sp",
]


def test_inference_batch_keys(base_sample):
    b = rustree.build_inference_batch(base_sample, 3, 7, "random")
    assert set(b.keys()) == set(MAP_KEYS + SP_KEYS)


def test_inference_batch_shapes(base_sample):
    copies = 3
    n_gene = G_NODES - 1  # inference always unroots
    n_edges = n_gene - 1
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")

    for k in ["map_gene_x", "map_gene_y", "map_event", "map_event_true"]:
        assert b[k].shape == (copies * n_gene,), k
        assert b[k].dtype == np.int32, k
    for k in ["map_is_leaf", "map_frontier_mask", "map_mask_label_node"]:
        assert b[k].shape == (copies * n_gene,), k
        assert b[k].dtype == np.uint8, k
    assert b["map_g_dir_edge"].shape == (2, copies * n_edges)
    # GCN-normalized: 2 directed copies of each undirected edge + one self-loop/node
    assert b["map_gene_ei"].shape == (2, copies * 2 * n_edges + copies * n_gene)
    assert b["map_gene_ew"].shape == (copies * 2 * n_edges + copies * n_gene,)
    assert b["map_gene_ew"].dtype == np.float32
    assert b["map_g_sizes"].shape == (copies,)
    assert b["map_g_ptr"].shape == (copies + 1,)
    assert b["map_cu_g"].shape == (copies + 1,)
    assert b["map_g_batch"].shape == (copies * n_gene,)
    assert b["map_root_edges_ptr"].shape == (copies + 1,)
    assert b["map_true_root_index"].shape == (copies,)
    assert isinstance(b["map_max_g"], int)

    assert b["sp_x"].shape == (copies * SP_NODES,)
    assert b["sp_batch"].shape == (copies * SP_NODES,)
    assert b["sp_sizes"].shape == (copies,)
    assert b["sp_ptr"].shape == (copies + 1,)
    assert b["cu_sp"].shape == (copies + 1,)
    sp_e = (SP_NODES - 1) + SP_NODES  # edges + self-loops, per copy
    assert b["sp_child_ei"].shape == (2, copies * sp_e)
    assert b["sp_child_ew"].shape == (copies * sp_e,)
    assert b["sp_parent_ei"].shape == (2, copies * sp_e)
    assert b["sp_parent_ew"].shape == (copies * sp_e,)


def test_inference_batch_pointer_metadata(base_sample):
    copies = 4
    n_gene = G_NODES - 1
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")
    np.testing.assert_array_equal(b["map_g_sizes"], np.full(copies, n_gene))
    np.testing.assert_array_equal(b["map_g_ptr"], np.arange(copies + 1) * n_gene)
    np.testing.assert_array_equal(b["map_cu_g"], b["map_g_ptr"])
    assert b["map_max_g"] == n_gene
    np.testing.assert_array_equal(b["map_g_batch"], np.repeat(np.arange(copies), n_gene))
    np.testing.assert_array_equal(
        b["map_root_edges_ptr"], np.arange(copies + 1) * (n_gene - 1)
    )
    np.testing.assert_array_equal(b["sp_sizes"], np.full(copies, SP_NODES))
    np.testing.assert_array_equal(b["sp_ptr"], np.arange(copies + 1) * SP_NODES)
    np.testing.assert_array_equal(b["cu_sp"], b["sp_ptr"])
    assert b["max_sp"] == SP_NODES
    np.testing.assert_array_equal(b["sp_batch"], np.repeat(np.arange(copies), SP_NODES))


def test_inference_batch_copies_are_identical(base_sample):
    """Every copy must carry the same per-sample content (inference is RNG-free)."""
    copies = 3
    n_gene = G_NODES - 1
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")
    for k in [
        "map_gene_x",
        "map_gene_y",
        "map_event",
        "map_event_true",
        "map_is_leaf",
        "map_frontier_mask",
        "map_mask_label_node",
    ]:
        blocks = b[k].reshape(copies, n_gene)
        for c in range(1, copies):
            np.testing.assert_array_equal(blocks[c], blocks[0], err_msg=f"{k} copy {c}")
    assert len(set(b["map_true_root_index"].tolist())) == 1


def test_inference_batch_matches_single_sample(base_sample):
    """Collating N copies must reproduce build_training_tensors(predict_root=True)."""
    copies = 3
    seed = 7
    single = rustree.build_training_tensors(base_sample, seed, False, True, "random")
    b = rustree.build_inference_batch(base_sample, copies, seed, "random")
    n_gene = single["x_gene"].shape[0]
    n_dir = single["g_dir_edge"].shape[1]

    for c in range(copies):
        sl = slice(c * n_gene, (c + 1) * n_gene)
        np.testing.assert_array_equal(b["map_gene_x"][sl], single["x_gene"])
        np.testing.assert_array_equal(b["map_gene_y"][sl], single["g_true_sp"] - 1)
        np.testing.assert_array_equal(b["map_event"][sl], single["event_input"])
        np.testing.assert_array_equal(b["map_event_true"][sl], single["event_true"])
        np.testing.assert_array_equal(b["map_is_leaf"][sl], single["is_leaf"])
        np.testing.assert_array_equal(b["map_frontier_mask"][sl], single["frontier_mask"])
        np.testing.assert_array_equal(
            b["map_mask_label_node"][sl], single["mask_label_node"]
        )
        esl = slice(c * n_dir, (c + 1) * n_dir)
        np.testing.assert_array_equal(
            b["map_g_dir_edge"][:, esl] - c * n_gene, single["g_dir_edge"]
        )
        np.testing.assert_array_equal(b["sp_x"][c * SP_NODES : (c + 1) * SP_NODES], single["x_sp"])
        assert b["map_true_root_index"][c] == single["root_edge_target"]


def test_inference_batch_gene_edges_are_offset_into_their_own_block(base_sample):
    """A node index in block k must land inside block k, never block 0."""
    copies = 3
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")
    batch = b["map_g_batch"]
    ei = b["map_gene_ei"]
    assert ei.min() >= 0 and ei.max() < batch.shape[0]
    np.testing.assert_array_equal(batch[ei[0]], batch[ei[1]])
    dir_ei = b["map_g_dir_edge"]
    np.testing.assert_array_equal(batch[dir_ei[0]], batch[dir_ei[1]])
    # every block must be touched
    assert set(batch[ei[0]].tolist()) == set(range(copies))
    # and each block's edges must reference at least one node above its own base
    ptr = b["map_g_ptr"]
    for c in range(copies):
        block_edges = dir_ei[:, b["map_root_edges_ptr"][c] : b["map_root_edges_ptr"][c + 1]]
        assert block_edges.min() >= ptr[c]
        assert block_edges.max() < ptr[c + 1]


def test_inference_batch_gcn_weights_match_per_block(base_sample):
    """Block-diagonal graphs: batch GCN weights == per-sample GCN weights."""
    copies = 3
    seed = 7
    single = rustree.build_training_tensors(base_sample, seed, False, True, "random")
    b = rustree.build_inference_batch(base_sample, copies, seed, "random")
    n_gene = single["x_gene"].shape[0]
    n_und = single["g_edge"].shape[1]

    _, _, ref_w = gcn_norm_numpy(single["g_edge"][0], single["g_edge"][1], n_gene)
    ref_edge_w, ref_loop_w = ref_w[:n_und], ref_w[n_und:]

    ei, ew = b["map_gene_ei"], b["map_gene_ew"]
    total_edges = copies * n_und
    for c in range(copies):
        sl = slice(c * n_und, (c + 1) * n_und)
        np.testing.assert_array_equal(ei[:, sl] - c * n_gene, single["g_edge"])
        np.testing.assert_allclose(ew[sl], ref_edge_w, rtol=1e-6, atol=1e-7)
        lsl = slice(total_edges + c * n_gene, total_edges + (c + 1) * n_gene)
        np.testing.assert_allclose(ew[lsl], ref_loop_w, rtol=1e-6, atol=1e-7)
    # self-loops are appended last, in global node order
    np.testing.assert_array_equal(ei[0, total_edges:], np.arange(copies * n_gene))
    np.testing.assert_array_equal(ei[1, total_edges:], np.arange(copies * n_gene))
    assert np.all(np.isfinite(ew))


def test_inference_batch_true_root_index_is_block_local(base_sample):
    """true_root_index is a *local* offset into the block's g_dir_edge segment."""
    copies = 3
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")
    g_names = sorted(n for n in base_sample["g_neighbors"] if n != base_sample["g_root_name"])
    local = {n: i for i, n in enumerate(g_names)}
    want = sorted(local[n] for n in base_sample["true_root"])
    ptr = b["map_root_edges_ptr"]
    n_gene = b["map_g_sizes"][0]
    for c in range(copies):
        col = ptr[c] + b["map_true_root_index"][c]
        assert ptr[c] <= col < ptr[c + 1]
        got = sorted((b["map_g_dir_edge"][:, col] - c * n_gene).tolist())
        assert got == want


def test_inference_batch_species_blocks_are_replicated(base_sample):
    copies = 3
    b = rustree.build_inference_batch(base_sample, copies, 7, "random")
    sp_x = b["sp_x"].reshape(copies, SP_NODES)
    for c in range(1, copies):
        np.testing.assert_array_equal(sp_x[c], sp_x[0])
    per_copy = b["sp_child_ei"].shape[1] // copies
    base = b["sp_child_ei"][:, :per_copy]
    for c in range(1, copies):
        block = b["sp_child_ei"][:, c * per_copy : (c + 1) * per_copy]
        np.testing.assert_array_equal(block - c * SP_NODES, base)
    ew = b["sp_child_ew"].reshape(copies, per_copy)
    for c in range(1, copies):
        np.testing.assert_allclose(ew[c], ew[0])
    # child and parent edge sets are exact reverses of each other
    child = set(zip(b["sp_child_ei"][0].tolist(), b["sp_child_ei"][1].tolist()))
    parent = set(zip(b["sp_parent_ei"][1].tolist(), b["sp_parent_ei"][0].tolist()))
    assert child == parent


def test_inference_batch_species_gcn_matches_reference(base_sample):
    b = rustree.build_inference_batch(base_sample, 1, 0, "random")
    ei, ew = b["sp_child_ei"], b["sp_child_ew"]
    n_edges = SP_NODES - 1
    _, _, ref = gcn_norm_numpy(ei[0, :n_edges], ei[1, :n_edges], SP_NODES)
    np.testing.assert_allclose(ew, ref, rtol=1e-6, atol=1e-7)
    assert np.all(np.isfinite(ew))


def test_inference_batch_is_seed_independent(base_sample):
    """predict_root_position=True never draws from the RNG."""
    a = rustree.build_inference_batch(base_sample, 2, 0, "random")
    c = rustree.build_inference_batch(base_sample, 2, 987654321, "random")
    for k in ["map_gene_x", "map_gene_y", "map_event", "map_event_true", "map_g_dir_edge"]:
        np.testing.assert_array_equal(a[k], c[k], err_msg=k)


def test_inference_batch_zero_copies(base_sample):
    b = rustree.build_inference_batch(base_sample, 0, 0, "random")
    assert b["map_gene_x"].shape == (0,)
    assert b["sp_x"].shape == (0,)
    assert b["map_g_sizes"].shape == (0,)
    np.testing.assert_array_equal(b["map_g_ptr"], np.zeros(1, dtype=np.int32))
    assert b["map_max_g"] == 0
    assert b["max_sp"] == 0


def test_inference_batch_single_copy_shapes(base_sample):
    b = rustree.build_inference_batch(base_sample, 1, 0, "random")
    n_gene = G_NODES - 1
    assert b["map_gene_x"].shape == (n_gene,)
    np.testing.assert_array_equal(b["map_g_batch"], np.zeros(n_gene, dtype=np.int32))


@pytest.mark.parametrize(
    "missing",
    ["species_names", "g_root_name", "g_leaves_names", "true_root", "g_neighbors",
     "sp_children", "true_states", "true_events"],
)
def test_inference_batch_missing_key(base_sample, missing):
    d = dict(base_sample)
    del d[missing]
    with pytest.raises(ValueError):
        rustree.build_inference_batch(d, 1, 0, "random")


def test_inference_batch_unknown_species(base_sample):
    d = dict(base_sample)
    d["true_states"] = {
        k: ("GHOST" if k == "a1" else v) for k, v in base_sample["true_states"].items()
    }
    with pytest.raises(ValueError):
        rustree.build_inference_batch(d, 1, 0, "random")


def test_inference_batch_empty_base_sample():
    with pytest.raises(ValueError):
        rustree.build_inference_batch({}, 1, 0, "random")


# =============================================================================
# build_otf_batch
# =============================================================================


def test_otf_batch_keys(otf_batch):
    for prefix in ("map", "evt", "root"):
        for k in MAP_KEYS:
            assert k.replace("map_", prefix + "_", 1) in otf_batch
    for k in SP_KEYS:
        assert k in otf_batch


def test_otf_batch_task_keys_are_gated():
    b = otf(enable_event=False, enable_root=False)
    assert not any(k.startswith("evt_") for k in b)
    assert not any(k.startswith("root_") for k in b)
    assert any(k.startswith("map_") for k in b)

    b = otf(enable_event=True, enable_root=False)
    assert any(k.startswith("evt_") for k in b)
    assert not any(k.startswith("root_") for k in b)


@pytest.mark.parametrize("prefix", ["map", "evt", "root"])
def test_otf_batch_internal_shape_consistency(otf_batch, prefix):
    b = otf_batch
    n_batch = OTF_BASE_KWARGS["n_gene_trees"]
    sizes = b[f"{prefix}_g_sizes"]
    ptr = b[f"{prefix}_g_ptr"]
    total = int(sizes.sum())

    assert sizes.shape == (n_batch,)
    assert ptr.shape == (n_batch + 1,)
    np.testing.assert_array_equal(ptr, np.concatenate([[0], np.cumsum(sizes)]))
    np.testing.assert_array_equal(b[f"{prefix}_cu_g"], ptr)
    assert b[f"{prefix}_max_g"] == int(sizes.max())

    for k in ["gene_x", "gene_y", "event", "event_true"]:
        assert b[f"{prefix}_{k}"].shape == (total,)
        assert b[f"{prefix}_{k}"].dtype == np.int32
    for k in ["is_leaf", "frontier_mask", "mask_label_node"]:
        assert b[f"{prefix}_{k}"].shape == (total,)
        assert b[f"{prefix}_{k}"].dtype == np.uint8

    np.testing.assert_array_equal(
        b[f"{prefix}_g_batch"], np.repeat(np.arange(n_batch), sizes)
    )
    # each sample is a tree: n-1 undirected edges
    re_ptr = b[f"{prefix}_root_edges_ptr"]
    np.testing.assert_array_equal(
        re_ptr, np.concatenate([[0], np.cumsum(sizes - 1)])
    )
    n_dir = int(re_ptr[-1])
    assert b[f"{prefix}_g_dir_edge"].shape == (2, n_dir)
    assert b[f"{prefix}_gene_ei"].shape == (2, 2 * n_dir + total)
    assert b[f"{prefix}_gene_ew"].shape == (2 * n_dir + total,)
    assert b[f"{prefix}_gene_ew"].dtype == np.float32
    assert b[f"{prefix}_true_root_index"].shape == (n_batch,)


@pytest.mark.parametrize("prefix", ["map", "evt", "root"])
def test_otf_batch_edges_stay_inside_their_block(otf_batch, prefix):
    b = otf_batch
    batch = b[f"{prefix}_g_batch"]
    ptr = b[f"{prefix}_g_ptr"]
    ei = b[f"{prefix}_gene_ei"]
    assert ei.min() >= 0 and ei.max() < batch.shape[0]
    # an edge never crosses samples
    np.testing.assert_array_equal(batch[ei[0]], batch[ei[1]])
    dir_ei = b[f"{prefix}_g_dir_edge"]
    np.testing.assert_array_equal(batch[dir_ei[0]], batch[dir_ei[1]])
    re_ptr = b[f"{prefix}_root_edges_ptr"]
    for c in range(OTF_BASE_KWARGS["n_gene_trees"]):
        seg = dir_ei[:, re_ptr[c] : re_ptr[c + 1]]
        assert seg.min() >= ptr[c], "block edges must not point into an earlier block"
        assert seg.max() < ptr[c + 1]
        # a non-trivial block really is offset away from block 0
        if c > 0:
            assert seg.min() >= ptr[c] > 0


@pytest.mark.parametrize("prefix", ["map", "evt", "root"])
def test_otf_batch_gcn_weights_match_reference(otf_batch, prefix):
    b = otf_batch
    ei, ew = b[f"{prefix}_gene_ei"], b[f"{prefix}_gene_ew"]
    total = int(b[f"{prefix}_g_sizes"].sum())
    n_und = ei.shape[1] - total
    _, _, ref = gcn_norm_numpy(ei[0, :n_und], ei[1, :n_und], total)
    np.testing.assert_allclose(ew, ref, rtol=1e-6, atol=1e-7)
    assert np.all(np.isfinite(ew))
    assert np.all(ew > 0)
    # self-loops occupy the tail, in global node order
    np.testing.assert_array_equal(ei[0, n_und:], np.arange(total))
    np.testing.assert_array_equal(ei[1, n_und:], np.arange(total))


def test_otf_batch_species_block_replication(otf_batch):
    b = otf_batch
    n_batch = OTF_BASE_KWARGS["n_gene_trees"]
    n_sp = b["sp_sizes"][0]
    np.testing.assert_array_equal(b["sp_sizes"], np.full(n_batch, n_sp))
    np.testing.assert_array_equal(b["sp_ptr"], np.arange(n_batch + 1) * n_sp)
    np.testing.assert_array_equal(b["cu_sp"], b["sp_ptr"])
    assert b["max_sp"] == n_sp
    np.testing.assert_array_equal(b["sp_batch"], np.repeat(np.arange(n_batch), n_sp))
    sp_x = b["sp_x"].reshape(n_batch, n_sp)
    np.testing.assert_array_equal(sp_x[0], np.arange(1, n_sp + 1))
    for c in range(1, n_batch):
        np.testing.assert_array_equal(sp_x[c], sp_x[0])
    per_copy = b["sp_child_ei"].shape[1] // n_batch
    base = b["sp_child_ei"][:, :per_copy]
    for c in range(1, n_batch):
        block = b["sp_child_ei"][:, c * per_copy : (c + 1) * per_copy]
        np.testing.assert_array_equal(block - c * n_sp, base)
    sp_batch = b["sp_batch"]
    np.testing.assert_array_equal(sp_batch[b["sp_child_ei"][0]], sp_batch[b["sp_child_ei"][1]])
    np.testing.assert_array_equal(sp_batch[b["sp_parent_ei"][0]], sp_batch[b["sp_parent_ei"][1]])


def test_otf_batch_species_gcn_matches_reference(otf_batch):
    b = otf_batch
    n_batch = OTF_BASE_KWARGS["n_gene_trees"]
    n_sp = int(b["sp_sizes"][0])
    per_copy = b["sp_child_ei"].shape[1] // n_batch
    n_edges = per_copy - n_sp  # self-loops make up the rest
    ei = b["sp_child_ei"][:, :per_copy]
    _, _, ref = gcn_norm_numpy(ei[0, :n_edges], ei[1, :n_edges], n_sp)
    np.testing.assert_allclose(b["sp_child_ew"][:per_copy], ref, rtol=1e-6, atol=1e-7)
    assert np.all(np.isfinite(b["sp_child_ew"]))


@pytest.mark.parametrize("prefix", ["map", "evt", "root"])
def test_otf_batch_labels_in_range(otf_batch, prefix):
    b = otf_batch
    n_sp = int(b["sp_sizes"][0])
    y = b[f"{prefix}_gene_y"]
    assert y.min() >= 0 and y.max() < n_sp  # gene_y is 0-based
    x = b[f"{prefix}_gene_x"]
    assert x.min() >= 0 and x.max() <= n_sp  # gene_x is 1-based, 0 == masked
    assert np.all((b[f"{prefix}_event_true"] >= 0) & (b[f"{prefix}_event_true"] <= 3))
    assert np.all((b[f"{prefix}_event"] >= 0) & (b[f"{prefix}_event"] <= 4))
    # An uncoloured node (x == 0) always has its event masked. The converse holds
    # except on the deliberately event-masked "last added" node, which keeps its
    # species id so that only the event has to be predicted.
    event_masked = b[f"{prefix}_event"] == 4
    label_node = b[f"{prefix}_mask_label_node"].astype(bool)
    np.testing.assert_array_equal(x == 0, event_masked & ~label_node)
    assert np.all(event_masked[label_node])


def test_otf_batch_root_task_selects_everything(otf_batch):
    b = otf_batch
    np.testing.assert_array_equal(b["root_gene_x"] - 1, b["root_gene_y"])
    np.testing.assert_array_equal(b["root_event"], b["root_event_true"])
    assert b["root_frontier_mask"].sum() == 0
    assert np.all(b["root_true_root_index"] >= 0)


def test_otf_batch_root_true_root_index_is_block_local(otf_batch):
    b = otf_batch
    re_ptr = b["root_root_edges_ptr"]
    for c in range(OTF_BASE_KWARGS["n_gene_trees"]):
        tri = int(b["root_true_root_index"][c])
        assert 0 <= tri < re_ptr[c + 1] - re_ptr[c], (
            "true_root_index must be a local index into the block's edge segment"
        )
        col = re_ptr[c] + tri
        pair = b["root_g_dir_edge"][:, col]
        assert b["root_g_batch"][pair[0]] == c
        assert b["root_g_batch"][pair[1]] == c


def test_otf_batch_evt_task_masks_one_node_per_sample(otf_batch):
    b = otf_batch
    ptr = b["evt_g_ptr"]
    for c in range(OTF_BASE_KWARGS["n_gene_trees"]):
        block = b["evt_mask_label_node"][ptr[c] : ptr[c + 1]]
        assert block.sum() <= 1
        if block.sum() == 1:
            i = int(np.argmax(block)) + ptr[c]
            assert b["evt_event"][i] == 4


def test_otf_batch_block_content_is_independent_of_batch_size():
    """Sample 0's deterministic content must not change when more samples are added."""
    one = otf(n_gene_trees=1, gt_seeds=[1], map_coloring_seeds=[10],
              evt_coloring_seeds=[20], root_coloring_seeds=[30])
    three = otf()
    n0 = int(one["map_g_sizes"][0])
    assert int(three["map_g_sizes"][0]) == n0
    for prefix in ("map", "evt", "root"):
        for k in ["gene_y", "event_true", "is_leaf"]:
            np.testing.assert_array_equal(
                three[f"{prefix}_{k}"][:n0], one[f"{prefix}_{k}"][:n0], err_msg=k
            )
        e0 = int(one[f"{prefix}_root_edges_ptr"][1])
        np.testing.assert_array_equal(
            three[f"{prefix}_g_dir_edge"][:, :e0], one[f"{prefix}_g_dir_edge"][:, :e0]
        )
        assert three[f"{prefix}_true_root_index"][0] == one[f"{prefix}_true_root_index"][0]
    np.testing.assert_array_equal(one["sp_x"], three["sp_x"][: one["sp_x"].shape[0]])


def test_otf_batch_zero_gene_trees():
    b = otf(n_gene_trees=0, gt_seeds=[], map_coloring_seeds=[], evt_coloring_seeds=[],
            root_coloring_seeds=[])
    assert b["map_gene_x"].shape == (0,)
    assert b["sp_x"].shape == (0,)
    np.testing.assert_array_equal(b["map_g_ptr"], np.zeros(1, dtype=np.int32))
    assert b["map_max_g"] == 0


def test_otf_batch_single_species():
    b = otf(n_sp=1, n_gene_trees=2, gt_seeds=[1, 2], map_coloring_seeds=[1, 2],
            evt_coloring_seeds=[3, 4], root_coloring_seeds=[5, 6])
    assert b["sp_sizes"][0] >= 1
    assert b["map_g_sizes"].shape == (2,)


@pytest.mark.parametrize(
    "override",
    [
        dict(gt_seeds=[1, 2]),  # too short
        dict(map_coloring_seeds=[1]),
        dict(evt_coloring_seeds=[1]),
        dict(root_coloring_seeds=[1]),
    ],
)
def test_otf_batch_seed_length_mismatch(override):
    with pytest.raises(ValueError):
        otf(**override)


@pytest.mark.parametrize(
    "override",
    [
        dict(lambda_d=-1.0),
        dict(lambda_t=-1.0),
        dict(lambda_l=-1.0),
        dict(lambda_d=float("nan")),
        dict(n_sp=0),
        dict(lambda_birth=0.3, mu_death=1.0),  # mu >= lambda
        dict(mu_death=-1.0),
    ],
)
def test_otf_batch_invalid_parameters(override):
    with pytest.raises(ValueError):
        otf(**override)


def test_otf_batch_unsatisfiable_filters_raise():
    with pytest.raises(ValueError):
        otf(min_gene_leaves=10**6, max_retries=1)
    with pytest.raises(ValueError):
        otf(max_gene_nodes=1, max_retries=1)


def test_otf_batch_min_gene_leaves_is_enforced():
    b = otf(min_gene_leaves=4, max_retries=200)
    for prefix in ("map",):
        ptr = b[f"{prefix}_g_ptr"]
        for c in range(OTF_BASE_KWARGS["n_gene_trees"]):
            leaves = b[f"{prefix}_is_leaf"][ptr[c] : ptr[c + 1]].sum()
            assert leaves >= 4


def test_otf_batch_max_gene_nodes_is_enforced():
    b = otf(max_gene_nodes=25, max_retries=200)
    assert np.all(b["map_g_sizes"] <= 25)


def test_otf_batch_deterministic_structure():
    """Topology and labels (the RNG-free parts) repeat exactly."""
    a, c = otf(), otf()
    for prefix in ("map", "evt", "root"):
        for k in ["g_sizes", "g_ptr", "gene_y", "event_true", "is_leaf", "gene_ei",
                  "gene_ew", "g_dir_edge", "true_root_index"]:
            np.testing.assert_array_equal(a[f"{prefix}_{k}"], c[f"{prefix}_{k}"],
                                          err_msg=f"{prefix}_{k}")
    for k in ["sp_x", "sp_child_ei", "sp_child_ew", "sp_parent_ei", "sp_parent_ew",
              "sp_ptr", "sp_sizes", "sp_batch"]:
        np.testing.assert_array_equal(a[k], c[k], err_msg=k)


@pytest.mark.xfail(
    reason=(
        "BUG: build_otf_batch is not reproducible for a fixed set of seeds. "
        "build_task_tensors_internal derives node_list from "
        "g_neighbors_unrooted.keys() (src/python/training/tensors.rs:130), a std "
        "HashMap whose iteration order is randomised per instance, so the seeded "
        "frontier sampler visits nodes in a different order on every call. "
        "map_gene_x / map_event / map_frontier_mask (and the evt equivalents) differ "
        "between two calls made with identical arguments, which breaks reproducible "
        "training runs."
    ),
    strict=False,
)
def test_otf_batch_is_reproducible_for_fixed_seeds():
    runs = [otf() for _ in range(4)]
    for r in runs[1:]:
        for prefix in ("map", "evt"):
            for k in ["gene_x", "event", "frontier_mask", "mask_label_node"]:
                np.testing.assert_array_equal(
                    r[f"{prefix}_{k}"], runs[0][f"{prefix}_{k}"], err_msg=f"{prefix}_{k}"
                )
