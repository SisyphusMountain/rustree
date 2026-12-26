"""Compatibility of labeled exports from histories and named trees."""

import csv
import sys
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import pytest
import rustree as rt


HEADER = (
    "node_id,name,parent,left_child,left_child_name,right_child,right_child_name,"
    "length,depth,species_node,species_node_left,species_node_right,event,recipient"
).split(",")
EVENTS = {
    "Speciation": "speciations", "Duplication": "duplications",
    "Transfer": "transfers", "Leaf": "leaves", "Loss": "losses",
}


def draw():
    sp = rt.simulate_species_tree(100, 1.0, 0.3, seed=123)
    return sp.simulate_dtl_batch(1, 0.2, 0.2, 0.1, None, require_extant=True, seed=42)[0]


def check_exports(gene, tmp_path):
    pd = pytest.importorskip("pandas")
    file_only = tmp_path / "nodes.csv"
    both = tmp_path / "both.csv"
    assert gene.save_csv(str(file_only)) is None
    frame = gene.to_csv(str(both))
    assert file_only.read_bytes() == both.read_bytes()
    pd.testing.assert_frame_equal(frame, gene.to_csv(), check_exact=True)
    assert list(frame) == HEADER
    assert len(frame) == gene.num_nodes()

    # Check every label and pandas' original inference from lists. The file
    # uses fixed precision for lengths and preserves every bit of depth.
    with both.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == HEADER
        rows = list(reader)
    assert len(rows) == len(frame)
    for row, length in zip(rows, frame.length):
        assert row["length"] == f"{length:.6f}"
        row["length"] = length
        row["depth"] = float(row["depth"]) if row["depth"] else None
        row["node_id"] = int(row["node_id"])
    pd.testing.assert_frame_equal(frame, pd.DataFrame(rows), check_exact=True)
    for event, method in EVENTS.items():
        # An empty result has the same dtypes as a dict of empty lists.
        selected = [row for row in rows if row["event"] == event]
        expected = pd.DataFrame({key: [row[key] for row in selected] for key in HEADER})
        pd.testing.assert_frame_equal(getattr(gene, method)(), expected, check_exact=True)
    return frame


@pytest.mark.parametrize("storage", ["python", "pyarrow"])
def test_labels_files_and_event_tables(storage, tmp_path):
    pd = pytest.importorskip("pandas")
    if storage == "pyarrow":
        pytest.importorskip("pyarrow")
    with pd.option_context("mode.string_storage", storage):
        gene = draw()
        before = check_exports(gene, tmp_path)
        gene.find_node_index(gene.extant_gene_names()[0])
        after = check_exports(gene, tmp_path)
        pd.testing.assert_frame_equal(before, after, check_exact=True)
        before.loc[0, "name"] = "changed"
        before.loc[0, "length"] = -1.0
        pd.testing.assert_frame_equal(gene.to_csv(), after, check_exact=True)
        check_exports(gene.sample_extant(), tmp_path)


def test_missing_mappings_and_unicode_without_depths(tmp_path):
    partial = rt.from_reconciliation(
        "(A,B)R;", "((gA,gB)d,gC)Root;", {"gB": "B", "gC": "A", "Root": "R"},
        {"Root": 1, "d": 2, "gB": 4},
    )
    frame = check_exports(partial, tmp_path)
    assert frame.species_node.tolist() == ["R", "", "", "B", "A"]
    assert frame.recipient.tolist() == [""] * 5

    gene = rt.from_reconciliation(
        "(A,B)R;", "(gA,gB)Root;", {"gA": "A", "gB": "B", "Root": "R"}, {}
    )
    xml = tmp_path / "tree.xml"
    xml.write_text(gene.to_xml().replace("gA", "δ_鱼"), encoding="utf-8")
    frame = check_exports(rt.parse_recphyloxml(str(xml)), tmp_path)
    assert frame.name.tolist() == ["Root", "δ_鱼", "gB"]
    assert frame.depth.tolist() == [None] * 3


def test_quoted_labels_preserve_columns_and_line_breaks(tmp_path):
    gene = rt.from_reconciliation(
        """('A,B','C"D')R;""", """('a,b','quote"\r\nsecond line')root;""",
        {"a,b": "A,B", 'quote"\r\nsecond line': 'C"D', "root": "R"}, {}
    )
    frame = check_exports(gene, tmp_path)
    assert frame.name.tolist() == ["root", "a,b", 'quote"\r\nsecond line']
    assert frame.species_node.tolist() == ["R", "A,B", 'C"D']
    raw = (tmp_path / "nodes.csv").read_bytes()
    assert b'"a,b"' in raw
    assert b'"quote""\r\nsecond line"' in raw


def test_file_only_needs_no_python_table_libraries(tmp_path, monkeypatch):
    gene = draw()
    for module in ("pandas", "numpy", "pyarrow"):
        monkeypatch.setitem(sys.modules, module, None)
    first, second = tmp_path / "first.csv", tmp_path / "second.csv"
    gene.save_csv(str(first))
    assert first.read_text().splitlines()[0] == ",".join(HEADER)
    # to_csv(path) historically saves the file before trying to import pandas.
    with pytest.raises(ValueError, match="pandas"):
        gene.to_csv(str(second))
    assert first.read_bytes() == second.read_bytes()
    for write in (gene.to_csv, gene.save_csv):
        with pytest.raises(ValueError, match="Failed to write CSV"):
            write(str(tmp_path))


def test_transfer_clades_preserve_gene_order_and_both_child_orientations():
    pd = pytest.importorskip("pandas")
    gene = draw()
    before = gene.transfers_by_clade()
    transfers = gene.transfers()
    assert before.donor_species.tolist() == transfers.species_node.tolist()
    assert before.recipient_species.tolist() == transfers.recipient.tolist()
    by_id, by_name = {}, {}
    for node in gene.species_tree.iter("postorder"):
        children = [by_id[i] for i in (node.left_child, node.right_child) if i is not None]
        clade = frozenset().union(*children) if children else frozenset([node.name])
        by_id[node.index] = by_name[node.name] = clade
    for row in before.itertuples():
        assert row.donor_clade == by_name[row.donor_species]
        assert row.recipient_clade == by_name[row.recipient_species]
    gene.find_node_index(gene.extant_gene_names()[0])
    pd.testing.assert_frame_equal(before, gene.transfers_by_clade())

    def custom(root, event=2):
        return rt.from_reconciliation(
            "(A,B)R;", "(a,b)r;", {"a": "A", "b": "B", "r": root}, {"r": event}
        )

    assert custom("B").transfers_by_clade().recipient_species.tolist() == ["A"]
    assert custom("R", 0).transfers_by_clade().empty
    with pytest.raises(ValueError, match="malformed transfer"):
        custom("R").transfers_by_clade()


def test_concurrent_export_and_node_lookup(tmp_path):
    pd = pytest.importorskip("pandas")
    gene = draw()
    name = gene.extant_gene_names()[0]
    start = Barrier(3)

    def run(method, arg):
        start.wait(timeout=10)
        return method(str(arg))

    with ThreadPoolExecutor(max_workers=3) as pool:
        table = pool.submit(run, gene.to_csv, tmp_path / "frame.csv")
        file = pool.submit(run, gene.save_csv, tmp_path / "direct.csv")
        index = pool.submit(run, gene.find_node_index, name)
        assert table.result().loc[index.result(), "name"] == name
        assert file.result() is None
    pd.testing.assert_frame_equal(gene.to_csv(), table.result(), check_exact=True)
    assert (tmp_path / "frame.csv").read_bytes() == (tmp_path / "direct.csv").read_bytes()
