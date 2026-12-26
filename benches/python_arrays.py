"""Time bulk exports from a release wheel with NumPy, pandas and PyArrow.

Single-threaded. Calls include destruction of their results. Simulation is
outside the timed section, except for cases prefixed with 'simulate_'.
"""

import argparse
import csv
import statistics
import sys
import time

import numpy as np
import pandas as pd
import pyarrow as pa
import rustree as rt


def verify(actual, expected):
    assert list(actual) == list(expected)
    for field in actual:
        np.testing.assert_array_equal(actual[field], expected[field], err_msg=field)


def tree_cases(tips):
    sp = rt.simulate_species_tree(tips, 1.0, 0.3, seed=123)

    def draw():
        return sp.simulate_dtl_batch(1, 0.2, 0.2, 0.1, None, require_extant=True, seed=42)[0]

    # Keep one simulation as a history. Use a pre-materialized tree for
    # the pandas comparison, as in the original benchmark.
    gene, named = draw(), draw()
    named.find_node_index(named.extant_gene_names()[0])
    n = gene.num_nodes()
    ids = pd.Index([str(i) for i in range(n)])
    names = pd.Index(sp.to_numpy(["name"])["name"])
    events = pd.Index(rt.EVENT_NAMES)

    def via_pandas():
        # Reuse precomputed lookups for the simulated trees' unique labels.
        # Index.get_indexer maps missing links (empty strings) to -1.
        df = named.to_csv()
        return {
            "node_id": df.node_id.to_numpy(dtype=np.int64),
            "parent": ids.get_indexer(df.parent),
            "left_child": ids.get_indexer(df.left_child),
            "right_child": ids.get_indexer(df.right_child),
            "length": df.length.to_numpy(),
            "depth": df.depth.to_numpy(),
            "event": events.get_indexer(df.event).astype(np.int8),
            "species_node": names.get_indexer(df.species_node),
            "recipient": names.get_indexer(df.recipient),
        }

    def via_pandas_arrow():
        cols = via_pandas()
        return pa.table({
            k: pa.array(v, mask=(v < 0) if v.dtype.kind == "i" else None)
            for k, v in cols.items()
        })

    verify(gene.to_numpy(), via_pandas())
    assert gene.to_arrow().equals(via_pandas_arrow())
    labels = [*gene.to_numpy(), "name"]
    yield "pandas_labeled", n, named.to_csv
    yield "pandas_to_numeric", n, via_pandas
    yield "pandas_to_arrow", n, via_pandas_arrow
    yield "gene_numpy", n, gene.to_numpy
    yield "gene_arrow", n, gene.to_arrow
    yield "gene_numpy_name", n, lambda: gene.to_numpy(labels)
    yield "gene_arrow_name", n, lambda: gene.to_arrow(labels)
    yield "gene_numpy_event", n, lambda: gene.to_numpy(["event"])
    yield "species_numpy", sp.num_nodes(), sp.to_numpy
    yield "species_arrow", sp.num_nodes(), sp.to_arrow

    forest = sp.simulate_dtl_batch(min(100, 10000 // tips), 0.2, 0.2, 0.1, None, seed=0)
    rows = sum(tree.num_nodes() for tree in forest)
    yield "forest_numpy", rows, forest.to_numpy
    yield "forest_arrow", rows, forest.to_arrow
    yield "forest_numpy_event", rows, lambda: forest.to_numpy(["event"])


def family_cases():
    sp = rt.simulate_species_tree(15, 1.0, 0.3, seed=123)
    n = 10000
    rates = (0.1, 0.1, 0.3)
    forest = sp.simulate_dtl_batch(n, *rates, None, seed=0)
    count_fields = ["speciations", "duplications", "transfers", "losses", "leaves"]

    def loop():
        rows = [tree.count_events() for tree in forest]
        return {key: np.fromiter((r[key] for r in rows), np.int64, n) for key in count_fields}

    def batch():
        return sp.simulate_dtl_batch(n, *rates, None, seed=0).to_numpy(level="family")

    def stream():
        return sp.simulate_dtl_iter(*rates, n=n, seed=0).to_numpy(level="family")

    verify(forest.to_numpy(count_fields, level="family"), loop())
    verify(batch(), stream())
    yield "counts_python", n, loop
    yield "counts_numpy", n, lambda: forest.to_numpy(count_fields, level="family")
    yield "family_numpy", n, lambda: forest.to_numpy(level="family")
    yield "family_arrow", n, lambda: forest.to_arrow(level="family")
    yield "simulate_batch_summary", n, batch
    yield "simulate_stream_summary", n, stream


def measure(call, seconds):
    start = time.perf_counter_ns()
    cpu = time.process_time_ns()
    calls = 0
    while True:
        call()
        calls += 1
        elapsed = time.perf_counter_ns() - start
        if elapsed >= seconds * 1e9:
            return elapsed / calls / 1000, (time.process_time_ns() - cpu) / calls / 1000


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--seconds", type=float, default=0.05, help="minimum time per repeat")
    args = parser.parse_args()
    if args.repeats < 1 or args.seconds < 0:
        parser.error("repeats must be positive and seconds nonnegative")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["species", "case", "rows", "wall_us", "cpu_us", "wall_min_us", "wall_max_us"])
    for tips, group in ((100, tree_cases(100)), (1000, tree_cases(1000)), (15, family_cases())):
        cases = list(group)
        samples = {case: [] for case, _, _ in cases}
        for _, _, call in cases:
            call()
        # Alternate order so short periods of contention affect fewer repeats
        # of any individual workload on a shared machine.
        for i in range(args.repeats):
            for case, _, call in (cases if i % 2 == 0 else reversed(cases)):
                samples[case].append(measure(call, args.seconds))
        for case, rows, _ in cases:
            wall, cpu = zip(*samples[case])
            times = [statistics.median(wall), statistics.median(cpu), min(wall), max(wall)]
            writer.writerow([tips, case, rows, *(round(t, 2) for t in times)])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
