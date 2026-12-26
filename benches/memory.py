"""Peak resident memory for a single Python simulation workload on Linux.

Run each case in a fresh process. Output includes the interpreter, species
tree and all the live families. Compare node counts as well as memory.
"""

import argparse
from pathlib import Path
import resource
import sys
import tempfile

import rustree


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=[
        "weighted", "counts", "full", "loss", "retry", "zero", "batch_summary", "stream_summary",
        "csv_file", "csv_python", "csv_pyarrow",
    ])
    case = parser.parse_args().case
    if not sys.platform.startswith("linux"):
        parser.error("this benchmark reports Linux ru_maxrss in KiB")

    n = 2000 if case == "weighted" else 1000
    sp = rustree.simulate_species_tree(n, 1.0, 0.3, seed=123)
    if case.startswith("csv_"):
        gene = sp.simulate_dtl_batch(1, 0.2, 0.2, 0.1, None, require_extant=True, seed=42)[0]
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "tree.csv"
            if case == "csv_file":
                gene.save_csv(str(path))
            else:
                import pandas as pd

                with pd.option_context("mode.string_storage", case.removeprefix("csv_")):
                    frame = gene.to_csv(str(path))
                    assert len(frame) == gene.num_nodes()
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            print("case,species,nodes,file_bytes,peak_kib")
            print(case, n, gene.num_nodes(), path.stat().st_size, peak, sep=",")
        return
    if case in ("batch_summary", "stream_summary"):
        if case == "batch_summary":
            source = sp.simulate_dtl_batch(50, 0.2, 0.2, 0.1, None, seed=0)
        else:
            source = sp.simulate_dtl_iter(0.2, 0.2, 0.1, n=50, seed=0)
        summary = source.to_numpy(level="family")
        nodes = summary["num_nodes"]
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print("case,species,families,nodes,extant,peak_kib")
        print(case, n, len(nodes), nodes.sum(), summary["num_extant"].sum(), peak, sep=",")
        return
    if case == "weighted":
        forest = [sp.simulate_dtl(0.0, 0.2, 0.1, transfer_alpha=2.0, require_extant=True, seed=42)]
    elif case == "loss":
        forest = sp.simulate_dtl_batch(5000, 0.0, 0.0, 20.0, None, seed=0)
    elif case == "retry":
        forest = sp.simulate_dtl_batch(200, 0.05, 0.05, 0.9, None, require_extant=True, seed=0)
    elif case == "zero":
        forest = sp.simulate_dtl_batch(500, 0.0, 0.0, 0.0, None, seed=42)
    else:
        forest = sp.simulate_dtl_batch(10, 0.2, 0.2, 0.1, None, seed=0)

    if case in ("weighted", "full"):
        for tree in forest:
            tree.find_node_index(f"{sp.num_nodes() - 1}_0")
    if case == "weighted":
        forest[0].to_newick()
    nodes = sum(tree.num_nodes() for tree in forest)
    extant = sum(tree.num_extant() for tree in forest)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("case,species,families,nodes,extant,peak_kib")
    print(case, n, len(forest), nodes, extant, peak, sep=",")


if __name__ == "__main__":
    main()
