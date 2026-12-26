"""Print labelled digests for comparing two wheels with the same Python and pandas.

The digests are for pairwise checks on one machine. Output formatting and
floating-point math may differ across platforms or dependency versions.
"""

import hashlib
from pathlib import Path
import tempfile

import rustree


def record(label, *values):
    digest = hashlib.sha256()
    for value in values:
        digest.update(str(value).encode())
        digest.update(b"\0")
    print(label, digest.hexdigest())


def check_tree(label, tree, tables=False):
    if tree is None:
        record(label, None)
        return
    record(label, tree.num_nodes(), tree.num_extant(), sorted(tree.count_events().items()),
           repr(tree), tree.to_newick(), tree.to_xml(), tree.extant_gene_names())
    if tables:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "tree.csv"
            frame = tree.to_csv(str(path))
            csv_bytes = path.read_bytes()
            if hasattr(tree, "save_csv"):
                direct = Path(directory) / "direct.csv"
                tree.save_csv(str(direct))
                if direct.read_bytes() != csv_bytes:
                    raise ValueError(f"{label}: save_csv and to_csv disagree")
        frames = [frame, tree.transfers(), tree.losses(), tree.duplications(),
                  tree.leaves(), tree.speciations()]
        record(f"{label}/tables", csv_bytes,
               *(repr(table.dtypes.tolist()) for table in frames),
               *(table.to_csv(index=False) for table in frames))


def check_forest(label, forest):
    record(label, forest.abandoned_draws, forest.family_names, forest.species_tree.to_newick())
    for i, tree in enumerate(forest):
        check_tree(f"{label}/{i}", tree, tables=i == 0)
    subset = forest.species_tree.leaf_names()[::2]
    for sample, partial in (("extant", forest.sample_extant()),
                            ("subset", forest.sample_leaves(subset))):
        record(f"{label}/{sample}", partial.family_names, partial.species_tree.to_newick())
        for i, tree in enumerate(partial):
            check_tree(f"{label}/{sample}/{i}", tree)


def check_species(n, seed, mu):
    sp = rustree.simulate_species_tree(n, 1.0, mu, seed=seed)
    key = f"n={n}/seed={seed}"
    record(key, sp.to_newick(), sp.sample_extant().to_newick())
    for model in (sp.simulate_dtl, sp.simulate_dtl_per_species):
        for alpha in (None, 0.0, 2.0):
            label = f"{key}/{model.__name__}/alpha={alpha}"
            gene = model(0.25, 0.3, 0.2, transfer_alpha=alpha, replacement_transfer=0.7,
                         seed=seed + 3, require_extant=True)
            check_tree(label, gene, tables=alpha == 2.0)
            check_tree(f"{label}/extant", gene.sample_extant(), tables=alpha == 2.0)
            selected = gene.sample_by_names(gene.extant_gene_names()[::3])
            check_tree(f"{label}/subset", selected, tables=alpha == 2.0)
            check_tree(f"{label}/species", gene.sample_by_species_names(sp.leaf_names()))
    check_forest(f"{key}/ceiling", sp.simulate_dtl_batch(
        12, 0.1, [0.02 * i for i in range(12)], 0.15, n, transfer_alpha=2.0, seed=seed
    ))
    check_forest(f"{key}/parallel", sp.simulate_dtl_batch_parallel(
        list(range(10)), 0.1, 0.2, 0.3, None, 0.3, None, False, 2
    ))


def main():
    for n in (1, 2, 9, 50, 201):
        for seed, mu in enumerate((0.0, 0.2, 0.3, 0.55)):
            check_species(n, seed, mu)
    for source in ("A:1;", "((A_q:2,B:2)AB:1,Z:3)R:0.1;", "((D:0,C:0)Y:0,Z:0)X:0;"):
        sp = rustree.parse_species_tree(source)
        for i, gene in enumerate(sp.simulate_dtl_batch(10, 0.2, 0.5, 0.15, None, seed=13)):
            check_tree(f"{source}/{i}", gene, tables=True)

    sp = rustree.simulate_species_tree(200, 1.0, 0.3, seed=123)
    size = sp.num_nodes()
    varying = [0.1 + (i % 5) * 0.05 for i in range(size)]
    origin = [0.0] * (size - 1) + [1.0]
    for model in (sp.simulate_dtl_batch_with_branch_rates,
                  sp.simulate_dtl_per_species_batch_with_branch_rates):
        check_forest(model.__name__, model(6, varying, [0.1] * size, [0.2] * size,
                                           origin, seed=13))
    check_forest("near", sp.simulate_dtl_batch(
        6, 0.2, 0.1, 0.1, None, near_transfer_rate=0.1, near_transfer_alpha=2.0,
        near_transfer_replacement=0.5, seed=13
    ))


if __name__ == "__main__":
    main()
