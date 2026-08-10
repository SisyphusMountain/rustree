"""Write the induced-transfer validation fixture (deterministic, hand-derived).

The fixture is a small, ghost-containing case whose induced transfers are
derived BY HAND from the definition of an induced transfer, so it is an
*independent* oracle (it does not depend on rustree's implementation). Both the
Rust golden test (``test_damien_style_matches_expected_fixture``) and the Python
validation (``examples/induced_transfers_validation.py``) check that rustree's
``DamienStyle`` mode reproduces it.

Complete species tree (G is the single ghost = unsampled lineage)::

            root
           /    \\
         ABG     CD
        /   \\    / \\
       AB    G  C   D
      /  \\
     A    B

Sampled species = {A, B, C, D};  ghost = {G}.

Transfers (complete tree) and their hand-derived induced (sampled-tree) form:

  * ``G -> C`` : the ghost donor G has no sampled descendant, so it projects onto
    its sibling AB; the recipient C is sampled. Induced transfer **AB -> C**.
    AB and C are neither sisters nor in a parent--child relation in the sampled
    tree, so it is *detectable* (survives ``remove_undetectable``).
  * ``A -> B`` : both endpoints are sampled leaves, so the induced transfer is
    **A -> B**; but A and B are sisters in the sampled tree, so it is
    *undetectable* and is dropped when ``remove_undetectable=True``.

Hence:  DamienStyle, keep-all  -> {AB->C, A->B};
        DamienStyle, remove_undetectable -> {AB->C}.

Run from the repo root:  python testdata/induced_tr/generate_fixture.py
"""

from __future__ import annotations

from pathlib import Path

OUT = Path(__file__).resolve().parent

COMPLETE_TREE = "(((A:1,B:1)AB:1,G:2)ABG:1,(C:1,D:1)CD:1)root:0;"
SAMPLED_TREE = "((A:1,B:1)AB:2,(C:1,D:1)CD:1)root:0;"
GHOSTS = ["G"]

# Zombi-style NODES = donor_sp;gene_id;c1_sp;c1_g;recipient_sp;c2_g
# (only fields 0/1/4 are read; the rest are placeholders).
EVENTS = [
    (0.500000, "T", "G;0;x;x;C;x"),
    (0.700000, "T", "A;1;x;x;B;x"),
]

# Hand-derived induced transfers (DamienStyle, remove_undetectable=False),
# in event order.
EXPECTED = [("AB", "C"), ("A", "B")]


def main() -> None:
    (OUT / "complete_tree.nwk").write_text(COMPLETE_TREE + "\n")
    (OUT / "sampled_tree.nwk").write_text(SAMPLED_TREE + "\n")
    (OUT / "ghosts.txt").write_text("\n".join(GHOSTS) + "\n")

    event_lines = ["TIME\tEVENT\tNODES"]
    for t, ev, nodes in EVENTS:
        event_lines.append(f"{t:.6f}\t{ev}\t{nodes}")
    (OUT / "complete_events.tsv").write_text("\n".join(event_lines) + "\n")

    expected_lines = ["from\tto"]
    for frm, to in EXPECTED:
        expected_lines.append(f"{frm}\t{to}")
    (OUT / "expected_induced.tsv").write_text("\n".join(expected_lines) + "\n")

    print("Wrote fixture to", OUT)
    for name in (
        "complete_tree.nwk",
        "sampled_tree.nwk",
        "complete_events.tsv",
        "ghosts.txt",
        "expected_induced.tsv",
    ):
        print(f"  {name}")


if __name__ == "__main__":
    main()
