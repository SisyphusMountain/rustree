"""The table and streaming writer visit the same ordered upper triangle."""

import csv

import pytest
import rustree


@pytest.mark.parametrize("kind", ["topological", "metric", "topo", "patristic"])
@pytest.mark.parametrize("leaves_only", [True, False])
def test_pairwise_distance_csv_matches_table(tmp_path, kind, leaves_only):
    tree = rustree.parse_species_tree("""(('a,b':1,'B"2':2)X:0.25,C:3)R:0;""")
    gene = tree.simulate_dtl(0.0, 0.0, 0.0, seed=13)
    for source in (tree, gene, rustree.parse_species_tree("tip:0;")):
        path = tmp_path / "distances.csv"
        source.save_pairwise_distances_csv(str(path), kind, leaves_only=leaves_only)
        frame = source.pairwise_distances(kind, leaves_only=leaves_only)
        with path.open(newline="") as stream:
            rows = csv.reader(stream)
            assert next(rows) == list(frame) == ["node1", "node2", "distance"]
            expected = frame.itertuples(index=False, name=None)
            for row, (a, b, d) in zip(rows, expected, strict=True):
                assert row[:2] == [a, b]
                assert len(row) == 3 and float(row[2]).hex() == d.hex()
        n = (source.num_nodes() + 1) // 2 if leaves_only else source.num_nodes()
        assert len(frame) == n * (n - 1) // 2


def test_pairwise_distance_csv_errors(tmp_path):
    tree = rustree.simulate_species_tree(5, 1.0, 0.5, seed=42)
    path = tmp_path / "distances.csv"
    with pytest.raises(ValueError, match="distance_type"):
        tree.save_pairwise_distances_csv(str(path), "invalid_type")
    assert not path.exists()
    with pytest.raises(ValueError, match="write CSV"):
        tree.save_pairwise_distances_csv(str(tmp_path), "metric")
