"""Bulk columns agree with the public tree, forest, annotation and pandas APIs."""

import gc
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
import rustree as rt


TREE = ["node_id", "parent", "left_child", "right_child", "length", "depth", "event"]
GENE = [*TREE, "species_node", "recipient"]
FAMILY = ["family_id", "draw_id"]
COUNTS = ["speciations", "duplications", "transfers", "losses", "leaves"]
SUMMARY = [*FAMILY, "node_offset", "num_nodes", "num_extant", *COUNTS]
DTYPES = {
    "event": np.int8, "length": np.float64, "depth": np.float64,
    "name": object, "family_name": object,
}


def species():
    return rt.simulate_species_tree(25, 1.0, 0.3, seed=7)


def check_schema(arrays, fields, size):
    assert list(arrays) == fields
    for field, a in arrays.items():
        assert isinstance(a, np.ndarray)
        assert a.flags.c_contiguous and a.flags.writeable
        assert a.shape == (size,)
        assert a.dtype == np.dtype(DTYPES.get(field, np.int64))


def same_columns(actual, expected):
    assert list(actual) == list(expected)
    for key in expected:
        np.testing.assert_array_equal(actual[key], expected[key], err_msg=key)


def check_pandas(gene):
    # Both exports can use the history. Force a named tree before comparing again.
    before = gene.to_numpy([*GENE, "name"])
    check_schema(before, [*GENE, "name"], gene.num_nodes())
    frame = gene.to_csv()
    gene.find_node_index(frame["name"].iloc[0])
    same_columns(gene.to_numpy([*GENE, "name"]), before)
    for field in ("name", "node_id", "length"):
        np.testing.assert_array_equal(before[field], frame[field].to_numpy())
    np.testing.assert_array_equal(before["depth"], frame["depth"].to_numpy(dtype=float))
    for field in ("parent", "left_child", "right_child"):
        assert before[field].tolist() == [int(x) if x else -1 for x in frame[field]]
    assert [rt.EVENT_NAMES[i] for i in before["event"]] == frame["event"].tolist()
    labels = gene.species_tree.to_numpy(["name"])["name"]
    for field in ("species_node", "recipient"):
        assert [labels[i] if i >= 0 else "" for i in before[field]] == frame[field].tolist()


def test_species_columns_match_individual_nodes():
    assert rt.EVENT_NAMES == ("Speciation", "Duplication", "Transfer", "Leaf", "Loss", "Extinction")
    for sp in (species(), species().sample_extant(), rt.parse_species_tree("((A,B)ab,C)r;")):
        check_schema(sp.to_numpy(), TREE, sp.num_nodes())
        columns = sp.to_numpy([*TREE, "name"])
        for i in range(sp.num_nodes()):
            node = sp.get_node(i)
            assert columns["node_id"][i] == node.index == i
            for field in ("name", "length", "depth"):
                assert columns[field][i] == getattr(node, field)
            for field in ("parent", "left_child", "right_child"):
                idx = getattr(node, field)
                assert columns[field][i] == (-1 if idx is None else idx)
            event = columns["event"][i]
            assert (None if event == -1 else rt.EVENT_NAMES[event]) == node.bd_event


@pytest.mark.parametrize("per_species", [False, True])
def test_simulated_genes_before_and_after_node_access(per_species):
    sp = species()
    method = sp.simulate_dtl_per_species if per_species else sp.simulate_dtl
    gene = method(0.2, 0.45, 0.1, transfer_alpha=2.0, replacement_transfer=0.8,
                  require_extant=True, seed=619)
    check_schema(gene.to_numpy(), GENE, gene.num_nodes())
    assert gene.count_events()["transfers"] > 0
    check_pandas(gene)
    check_pandas(gene.sample_extant())
    check_pandas(gene.sample_by_names(gene.extant_gene_names()[::2]))

    # The root edge can start part-way down the species tree.
    n = sp.num_nodes()
    origin = [0.0] * n
    origin[0] = 1.0
    branch = (sp.simulate_dtl_per_species_with_branch_rates if per_species
              else sp.simulate_dtl_with_branch_rates)
    gene = branch([0.1] * n, [0.2] * n, [0.3] * n, origin, seed=17)
    assert gene.to_numpy(["species_node"])["species_node"][0] == 0
    check_pandas(gene)


def test_user_annotations_and_missing_mappings():
    gene = rt.from_reconciliation(
        "(A,B)R;", "((gA,gB)d,gC)Root;", {"gB": "B", "gC": "A", "Root": "R"},
        {"Root": 1, "d": 2, "gB": 4},
    )
    a = gene.to_numpy()
    assert a["species_node"].tolist() == [0, -1, -1, 2, 1]
    assert a["event"].tolist() == [1, 2, 3, 4, 3]
    assert (a["recipient"] == -1).all()
    check_pandas(gene)


def test_unicode_and_unknown_depths(tmp_path):
    gene = rt.from_reconciliation(
        "(A,B)R;", "(gA,gB)Root;", {"gA": "A", "gB": "B", "Root": "R"}, {}
    )
    xml = tmp_path / "tree.xml"
    xml.write_text(gene.to_xml().replace("gA", "δ_鱼"), encoding="utf-8")
    gene = rt.parse_recphyloxml(str(xml))
    assert "δ_鱼" in gene.to_numpy(["name"])["name"]
    assert np.isnan(gene.to_numpy()["depth"]).all()
    check_pandas(gene)
    pytest.importorskip("pyarrow")
    arrow = gene.to_arrow(["name", "depth"])
    assert arrow["name"].to_pylist() == ["Root", "δ_鱼", "gB"]
    assert arrow["depth"].null_count == 3


@pytest.mark.parametrize("newick", ["A:0;", "((A:0,B:0)I:0,C:0)R:0;"])
def test_shared_deterministic_families_with_zero_length_branches(newick):
    sp = rt.parse_species_tree(newick)
    forest = sp.simulate_dtl_batch(3, 0.0, 0.0, 0.0, None, seed=3)
    nodes = forest.to_numpy()
    fields = ["node_id", "family_id", "draw_id"]
    same_columns(forest.to_numpy(fields), {k: nodes[k] for k in fields})
    assert (nodes["length"] == 0).all()
    assert sum(nodes["parent"] == -1) == 3
    check_pandas(forest[0])
    same_columns(forest.to_numpy(), nodes)


@pytest.mark.parametrize("parallel", [False, True])
def test_forest_draws_offsets_and_projections(parallel):
    sp = species()
    if parallel:
        forest = sp.simulate_dtl_batch_parallel(
            list(range(40)), 0.25, 0.25, 0.25, None, None, 30, False, 4
        )
    else:
        forest = sp.simulate_dtl_batch(40, 0.25, 0.25, 0.25, 30, seed=6800)
    assert 0 < len(forest) < 40
    draws = [i for i in range(40) if i not in forest.abandoned_draws]
    summary = forest.to_numpy(level="family")
    check_schema(summary, SUMMARY, len(forest))
    assert summary["draw_id"].tolist() == draws
    check_schema(forest.to_numpy(), [*FAMILY, *GENE], sum(t.num_nodes() for t in forest))
    names = forest.to_numpy(["family_name"], level="family")["family_name"]
    assert names.tolist() == forest.family_names
    fields = [*FAMILY, *GENE, "name", "family_name"]
    all_nodes = forest.to_numpy(fields)
    offset = 0
    for family, gene in enumerate(forest):
        size = gene.num_nodes()
        rows = slice(offset, offset + size)
        assert summary["family_id"][family] == family
        assert summary["node_offset"][family] == offset
        assert summary["num_nodes"][family] == size
        assert summary["num_extant"][family] == gene.num_extant()
        for kind, count in gene.count_events().items():
            assert summary[kind][family] == count
        assert (all_nodes["family_id"][rows] == family).all()
        assert (all_nodes["draw_id"][rows] == draws[family]).all()
        assert (all_nodes["family_name"][rows] == names[family]).all()
        tree_fields = [*GENE, "name"]
        same_columns(gene.to_numpy(tree_fields), {k: all_nodes[k][rows] for k in tree_fields})
        offset += size
    for field in fields:
        same_columns(forest.to_numpy([field]), {field: all_nodes[field]})
    for field in SUMMARY:
        same_columns(forest.to_numpy([field], level="family"), {field: summary[field]})
    # Mixed lazy and fully constructed trees in the same forest.
    forest[0].to_csv()
    same_columns(forest.to_numpy(fields), all_nodes)
    sampled = forest.sample_extant()
    assert sampled.to_numpy(["family_name"], level="family")["family_name"].tolist() == sampled.family_names


def test_empty_forests_keep_their_types():
    sp = species()
    for f in (rt.GeneForest(sp, []), sp.simulate_dtl_batch(8, 0.0, 0.0, 0.0, 1, seed=42)):
        assert len(f) == 0
        check_schema(f.to_numpy(), [*FAMILY, *GENE], 0)
        check_schema(f.to_numpy(level="family"), SUMMARY, 0)
        check_schema(f.to_numpy(["name", "family_name"]), ["name", "family_name"], 0)


def test_arrow_buffers_nulls_strings_and_lifetimes():
    pa = pytest.importorskip("pyarrow")
    sp = species()
    forest = sp.simulate_dtl_batch(8, 0.3, 0.3, 0.2, None, seed=42)
    skipped = sp.simulate_dtl_batch(5, 0.0, 0.0, 0.0, 1, seed=42)
    parsed = rt.parse_species_tree("(A,B)r;")
    unmapped = rt.from_reconciliation("(A,B)r;", "(g1,g2)d;", {}, {})
    for obj, options in [
        (sp, {}), (parsed, {}), (unmapped, {}), (forest[0], {}), (forest, {}),
        (forest, {"level": "family"}), (forest, {"columns": ("family_name", "name", "parent")}),
        (skipped, {}), (skipped, {"level": "family"}), (skipped, {"columns": ["name"]}),
    ]:
        arrays = obj.to_numpy(**options)
        table = obj.to_arrow(**options)
        assert isinstance(table, pa.Table)
        table.validate(full=True)
        assert table.column_names == list(arrays)
        for field, a in arrays.items():
            expected = []
            for value in a.tolist():
                missing = (field == "depth" and np.isnan(value)) or (a.dtype.kind == "i" and value < 0)
                expected.append(None if missing else value)
            assert table[field].to_pylist() == expected
            dtype = pa.large_string() if a.dtype.kind == "O" else pa.from_numpy_dtype(a.dtype)
            assert table[field].type == dtype

    table = species().simulate_dtl(0.2, 0.3, 0.1, seed=18).to_arrow(["parent", "name"])
    gc.collect()
    table.validate(full=True)
    assert table["parent"][0].as_py() is None
    assert table["name"][0].as_py().endswith("_0")


def test_projections_validation_and_independent_storage():
    sp = species()
    original = sp.to_numpy(["name", "parent"])
    other = sp.to_numpy(["name", "parent"])
    assert list(original) == ["name", "parent"]
    original["name"][0] = "changed"
    original["parent"][0] = -9
    same_columns(sp.to_numpy(("name", "parent")), other)
    assert other["parent"][0] >= 0
    with pytest.raises(ValueError, match="unknown column"):
        sp.to_numpy(["recipient"])
    with pytest.raises(ValueError, match="duplicate"):
        sp.to_arrow(["length", "length"])
    with pytest.raises(ValueError, match="at least one"):
        sp.to_numpy([])
    with pytest.raises(TypeError):
        sp.to_numpy("parent")
    with pytest.raises(ValueError, match="level"):
        rt.GeneForest(sp, []).to_arrow(level="tree")
    with pytest.raises(ValueError, match="unknown column"):
        rt.GeneForest(sp, []).to_numpy(["parent"], level="family")
    del sp
    gc.collect()
    assert original["name"][0] == "changed"
    assert original["parent"][0] == -9


def test_optional_imports(monkeypatch):
    sp = species()
    monkeypatch.setitem(sys.modules, "pyarrow", None)
    with pytest.raises(ImportError, match=r"rustree-phylo\[arrow\]"):
        sp.to_arrow()
    assert sp.to_numpy()["node_id"].size == sp.num_nodes()
    monkeypatch.setitem(sys.modules, "numpy", None)
    with pytest.raises(ImportError, match=r"rustree-phylo\[numpy\]"):
        sp.to_numpy()
    assert sp.to_newick()


def test_export_while_full_tree_is_constructed():
    gene = species().simulate_dtl(0.3, 0.5, 0.2, seed=3)
    fields = [*GENE, "name"]
    before = gene.to_numpy(fields)

    def export(i):
        if i % 3 == 1:
            gene.find_node_index(before["name"][0])
        return gene.to_numpy(fields)

    with ThreadPoolExecutor(max_workers=4) as pool:
        for arrays in pool.map(export, range(16)):
            same_columns(arrays, before)


@pytest.mark.parametrize("per_species", [False, True])
def test_streaming_exports_match_individual_draws(per_species):
    sp = species()
    simulate = sp.simulate_dtl_per_species_iter if per_species else sp.simulate_dtl_iter
    args = dict(n=16, seed=82, transfer_alpha=2.0, replacement_transfer=0.4, require_extant=True)
    it = simulate(0.1, 0.3, 0.4, **args)
    reference = list(simulate(0.1, 0.3, 0.4, **args))
    assert next(it).to_xml() == reference[0].to_xml()
    for level, fields, limit in [
        ("node", [*FAMILY, *GENE, "name", "family_name"], 4),
        ("family", [*SUMMARY, "family_name"], 7),
        ("node", ["event", "depth", "draw_id"], 1000),
    ]:
        start = it.completed
        trees = reference[start:start + limit]
        expected = rt.GeneForest(sp, trees).to_numpy(fields, level=level)
        expected["draw_id"] += start
        if "family_name" in expected:
            expected["family_name"] = np.array([f"family_{i}" for i in expected["draw_id"]])
        same_columns(it.to_numpy(fields, level=level, limit=limit), expected)
        assert it.completed == start + len(trees)
        assert it.remaining == len(reference) - it.completed
        if it.remaining:
            assert next(it).to_xml() == reference[it.completed - 1].to_xml()
    assert it.remaining == 0
    check_schema(it.to_numpy(level="family"), SUMMARY, 0)
    check_schema(it.to_numpy(), [*FAMILY, *GENE], 0)


@pytest.mark.parametrize("per_species", [False, True])
@pytest.mark.parametrize("tied", [False, True])
def test_family_counts_and_next_history_match_branch_draws(per_species, tied):
    sp = rt.parse_species_tree("((A:0,B:0)Y:0,Z:0)X:0;") if tied else species()
    size = sp.num_nodes()
    simulate = (sp.simulate_dtl_per_species_iter_with_branch_rates if per_species
                else sp.simulate_dtl_iter_with_branch_rates)
    rates = ([0.05 * (i % 5) for i in range(size)], [0.2] * size,
             [0.3] * size, [0.0] * (size - 1) + [1.0])
    kwargs = dict(n=9, seed=13, transfer_alpha=2.0, replacement_transfer=0.8)
    it = simulate(*rates, **kwargs)
    reference = simulate(*rates, **kwargs)
    for limit in (2, 5):
        start = it.completed
        trees = [next(reference) for _ in range(limit)]
        expected = rt.GeneForest(sp, trees).to_numpy(level="family")
        expected["draw_id"] += start
        same_columns(it.to_numpy(level="family", limit=limit), expected)
        assert it.completed == start + limit
        assert next(it).to_xml() == next(reference).to_xml()
    assert it.remaining == 0


def test_streaming_arrow_and_validation_do_not_skip_draws(monkeypatch):
    pytest.importorskip("pyarrow")
    sp = species()
    it = sp.simulate_dtl_iter(0.1, 0.3, 0.4, n=9, seed=82)
    reference = sp.simulate_dtl_batch(9, 0.1, 0.3, 0.4, None, seed=82)
    with pytest.raises(ValueError, match="limit"):
        it.to_numpy(limit=0)
    with pytest.raises(ValueError, match="level"):
        it.to_arrow(level="trees")
    with pytest.raises(ValueError, match="unknown column"):
        it.to_arrow(["event"], level="family")
    with monkeypatch.context() as m:
        m.setitem(sys.modules, "pyarrow", None)
        with pytest.raises(ImportError):
            it.to_arrow()
    assert it.completed == 0
    first = it.to_arrow(limit=3)
    assert first.equals(rt.GeneForest(sp, reference.gene_trees[:3]).to_arrow())
    rest = it.to_arrow(["draw_id", "num_nodes", "transfers"], level="family")
    assert rest.equals(reference.to_arrow(rest.column_names, level="family").slice(3))
    assert it.remaining == 0 and it.to_arrow().num_rows == 0
