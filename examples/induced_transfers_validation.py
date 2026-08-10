"""Validate rustree's induced transfers on a ghost-containing fixture.

This checks that rustree's ``DamienStyle`` induced-transfer mode (a Rust port of
D.M. de Vienne's ``PredictTransfers`` algorithm) reproduces the induced
transfers expected for a small, ghost-containing case whose answer is derived
*by hand* from the definition of an induced transfer -- an oracle independent of
rustree's implementation.

The fixture (``testdata/induced_tr/``) and its hand-derived
``expected_induced.tsv`` are written by ``generate_fixture.py`` (see that file
for the worked derivation). The same fixture backs the Rust golden test
``induced_transfers::tests::test_damien_style_matches_expected_fixture``. To
rewrite it:

    python testdata/induced_tr/generate_fixture.py
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import pandas as pd
import rustree

DATA_DIR = Path(__file__).resolve().parents[1] / "testdata" / "induced_tr"
COMPLETE_TREE_FILE = DATA_DIR / "complete_tree.nwk"
SAMPLED_TREE_FILE = DATA_DIR / "sampled_tree.nwk"
EVENTS_FILE = DATA_DIR / "complete_events.tsv"
EXPECTED_FILE = DATA_DIR / "expected_induced.tsv"


def read_transfer_tuples(path: Path) -> list[tuple[float, int, str, str]]:
    """Parse the Zombi-style transfer (``T``) rows into rustree tuples.

    ``NODES = donor_sp;gene_id;c1_sp;c1_g;recipient_sp;c2_g`` -> fields 0, 1, 4.
    Returns ``(time, gene_id, donor_species, recipient_species)`` tuples.
    """
    tuples: list[tuple[float, int, str, str]] = []
    with path.open() as f:
        header = next(f).rstrip("\n").split("\t")
        assert header == ["TIME", "EVENT", "NODES"], f"unexpected header: {header}"
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            time_s, event, nodes_s = line.split("\t")
            if event != "T":
                continue
            p = nodes_s.split(";")
            tuples.append((float(time_s), int(p[1]), p[0], p[4]))
    return tuples


def main() -> None:
    for f in (COMPLETE_TREE_FILE, SAMPLED_TREE_FILE, EVENTS_FILE, EXPECTED_FILE):
        assert f.exists(), f"missing fixture file: {f}"

    complete_tree = rustree.parse_species_tree(COMPLETE_TREE_FILE.read_text().strip())
    sampled_tree = rustree.parse_species_tree(SAMPLED_TREE_FILE.read_text().strip())
    sampled_species = sorted(sampled_tree.leaf_names())

    print("complete tree:", complete_tree.num_leaves(), "leaves")
    print("sampled tree :", sampled_tree.num_leaves(), "leaves")
    print("sampled species:", sampled_species)

    transfers = read_transfer_tuples(EVENTS_FILE)
    print("transfer events:", len(transfers))

    induced_df: pd.DataFrame = complete_tree.compute_induced_transfers(
        sampled_species, transfers, mode="damien", remove_undetectable=False
    )
    print("induced transfer rows:", induced_df.shape[0])
    print(induced_df.to_string(index=False))

    expected_df = pd.read_csv(EXPECTED_FILE, sep="\t").dropna(how="all")
    expected_pairs = Counter(
        zip(expected_df["from"].astype(str), expected_df["to"].astype(str))
    )
    computed_pairs = Counter(
        zip(induced_df["from_species_complete"], induced_df["to_species_complete"])
    )

    missing = expected_pairs - computed_pairs
    extra = computed_pairs - expected_pairs
    print("expected rows:", sum(expected_pairs.values()))
    print("computed rows:", sum(computed_pairs.values()))
    if missing:
        print("missing pairs:", dict(missing))
    if extra:
        print("extra pairs  :", dict(extra))

    assert computed_pairs == expected_pairs, (
        "rustree DamienStyle induced transfers do not match the hand-derived "
        "oracle (expected_induced.tsv)"
    )
    print(
        "\n✅ Validation passed: rustree DamienStyle matches the hand-derived "
        "ghost-fixture oracle (multiset equality)."
    )


if __name__ == "__main__":
    main()
