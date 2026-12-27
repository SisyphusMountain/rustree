"""End-to-end simulation throughput from an installed release wheel.

Run the same script against both wheels. Each repeat replays the same seeds.
Timings include Python calls and destruction of all returned objects. Single
calls and batches use the same species tree but different random streams.
On wheels with lazy node construction, simulation alone produces complete
event histories. The batch_nodes workload forces every named node into memory.
The *_newick and *_xml workloads serialize every node.
Standalone exports and sampling use an already materialized tree.
Select stream_summary and distance_summary explicitly to include NumPy.
For pairs_*_csv a call writes the complete upper triangle for the sampled
species tree. lookup_100 does 100 queries on one named gene tree per call.
"""

import argparse
import csv
from pathlib import Path
import statistics
import sys
import tempfile
import time

import rustree


def workloads(n, threads, cases=None):
    yield "birth_death", 1, lambda i: rustree.simulate_species_tree(n, 1.0, 0.3, seed=i)
    if cases == ["birth_death"]:
        return
    sp = rustree.simulate_species_tree(n, 1.0, 0.3, seed=123)
    rates = (0.2, 0.2, 0.1)
    # Keep peak memory bounded on larger trees.
    batch = min(100, max(1, 10000 // n))
    yield "cold_per_gene", 1, lambda i: rustree.simulate_species_tree(
        n, 1.0, 0.3, seed=123
    ).simulate_dtl(*rates, seed=i)
    yield "per_gene", 1, lambda i: sp.simulate_dtl(*rates, seed=i)
    yield "per_species", 1, lambda i: sp.simulate_dtl_per_species(*rates, seed=i)
    yield "per_gene_newick", 1, lambda i: sp.simulate_dtl(*rates, seed=i).to_newick()
    yield "per_gene_xml", 1, lambda i: sp.simulate_dtl(*rates, seed=i).to_xml()
    yield "per_gene_names", 1, lambda i: sp.simulate_dtl(*rates, seed=i).extant_gene_names()
    yield "per_gene_batch", batch, lambda i: sp.simulate_dtl_batch(batch, *rates, None, seed=i)
    yield "per_species_batch", batch, lambda i: sp.simulate_dtl_per_species_batch(batch, *rates, seed=i)
    yield "batch_counts", batch, lambda i: [
        t.count_events() for t in sp.simulate_dtl_batch(batch, *rates, None, seed=i)
    ]
    # Backward birth-death labels the root with the last species index.
    # Looking up its initial copy requires the fully materialized tree.
    root = f"{sp.num_nodes() - 1}_0"
    yield "batch_nodes", batch, lambda i: [
        t.find_node_index(root) for t in sp.simulate_dtl_batch(batch, *rates, None, seed=i)
    ]
    yield "batch_newick", batch, lambda i: sum(
        len(t.to_newick()) for t in sp.simulate_dtl_batch(batch, *rates, None, seed=i)
    )
    yield "batch_sample", batch, lambda i: sp.simulate_dtl_batch(
        batch, *rates, None, seed=i
    ).sample_extant()
    # Throughput counts all attempted histories, including abandoned ones.
    yield "ceiling", batch, lambda i: sp.simulate_dtl_batch(batch, *rates, n, seed=i)
    yield "zero_rates", 1, lambda i: sp.simulate_dtl(0.0, 0.0, 0.0, seed=i)
    yield "early_loss", batch, lambda i: sp.simulate_dtl_batch(
        batch, 0.0, 0.0, 20.0, None, seed=i
    )
    yield "retry", batch, lambda i: sp.simulate_dtl_batch(
        batch, 0.05, 0.05, 0.9, None, require_extant=True, seed=i
    )
    yield "distance", 1, lambda i: sp.simulate_dtl(*rates, transfer_alpha=2.0, seed=i)
    yield "distance_batch", batch, lambda i: sp.simulate_dtl_batch(
        batch, *rates, None, transfer_alpha=2.0, replacement_transfer=0.5, seed=i
    )
    yield "near_batch", batch, lambda i: sp.simulate_dtl_batch(
        batch, 0.2, 0.1, 0.1, None, near_transfer_rate=0.1,
        near_transfer_alpha=2.0, near_transfer_replacement=0.5, seed=i
    )
    size = sp.num_nodes()
    branch = [[r] * size for r in rates]
    # In a backward birth-death tree the last node is the root.
    origin = [0.0] * (size - 1) + [1.0]
    yield "branch_batch", batch, lambda i: sp.simulate_dtl_batch_with_branch_rates(
        batch, *branch, origin, seed=i
    )
    yield "species_branch_batch", batch, lambda i: sp.simulate_dtl_per_species_batch_with_branch_rates(
        batch, *branch, origin, seed=i
    )
    varying = [0.1 + (i % 5) * 0.05 for i in range(size)]
    yield "varying_branch_batch", batch, lambda i: sp.simulate_dtl_batch_with_branch_rates(
        batch, varying, branch[1], branch[2], origin, seed=i
    )
    yield "species_varying_branch_batch", batch, lambda i: sp.simulate_dtl_per_species_batch_with_branch_rates(
        batch, varying, branch[1], branch[2], origin, seed=i
    )
    if cases and "changing_branch_setup" in cases:
        # Alternate one branch total on every call, including after warm-up.
        other = varying.copy()
        other[0] += 0.125
        changed = False

        def setup(i):
            nonlocal changed
            changed = not changed
            return sp.simulate_dtl_per_species_iter_with_branch_rates(
                other if changed else varying, branch[1], branch[2], origin, seed=i
            )

        yield "changing_branch_setup", 1, setup
    yield "stream", batch, lambda i: sum(
        t.num_nodes() for t in sp.simulate_dtl_iter(*rates, n=batch, seed=i)
    )
    if cases:
        for name, alpha in (("stream", None), ("distance", 2.0)):
            def draw(i, alpha=alpha):
                return sp.simulate_dtl_iter(*rates, n=batch, seed=i, transfer_alpha=alpha)

            if alpha is not None:
                yield "distance_stream", batch, lambda i, draw=draw: sum(t.num_nodes() for t in draw(i))
            yield f"{name}_summary", batch, lambda i, draw=draw: draw(i).to_numpy(level="family")
    if cases and {"pairs_metric_csv", "pairs_topological_csv"}.intersection(cases):
        sampled = sp.sample_extant()
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "distances.csv")
            for kind in ("metric", "topological"):
                yield f"pairs_{kind}_csv", 1, lambda _, kind=kind: (
                    sampled.save_pairwise_distances_csv(path, kind)
                )
    if threads:
        seeds = list(range(4 * batch))
        yield f"parallel_{threads}", len(seeds), lambda i: sp.simulate_dtl_batch_parallel(
            [x + i * len(seeds) for x in seeds], *rates, None, None, None, False, threads
        )
    if cases is None or "parse_newick" in cases:
        newick = sp.to_newick()
        yield "parse_newick", 1, lambda _: rustree.parse_species_tree(newick)
    standalone = {"sample_extant", "newick", "xml", "dataframe", "transfers", "lookup_100"}
    if cases and not standalone.intersection(cases):
        return
    tree = sp.simulate_dtl(*rates, require_extant=True, seed=42)
    tree.find_node_index(tree.extant_gene_names()[0])
    yield "sample_extant", 1, lambda _: tree.sample_extant()
    yield "newick", 1, lambda _: tree.to_newick()
    yield "xml", 1, lambda _: tree.to_xml()
    # Keep pandas optional for the main benchmark.
    if cases:
        yield "dataframe", 1, lambda _: tree.to_csv()
        yield "transfers", 1, lambda _: tree.transfers()
        if "lookup_100" in cases:
            names = tree.to_numpy(["name"])["name"]
            queries = [names[i * (len(names) - 1) // 99] for i in range(100)]
            yield "lookup_100", 1, lambda _: [tree.find_node_index(q) for q in queries]


def measure(run, calls, seconds, clock):
    cycles = 0
    start = clock()
    while True:
        for i in range(calls):
            run(i)
        cycles += 1
        elapsed = clock() - start
        if elapsed >= seconds:
            return cycles * calls / elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", nargs="+", type=int, default=[100, 1000])
    parser.add_argument("--threads", type=int, default=1, help="0 skips parallel batches")
    parser.add_argument("--clock", choices=["wall", "cpu"], default="wall",
                        help="elapsed time or process CPU time for single-threaded cases")
    parser.add_argument("--cases", nargs="+", help="run only the named workloads, including optional exports")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--seconds", type=float, default=0.2, help="minimum seconds per repeat")
    args = parser.parse_args()
    if min(args.sizes) < 1 or args.repeats < 1 or args.seconds < 0 or args.threads < 0:
        parser.error("sizes and repeats must be positive, seconds and threads nonnegative")
    if args.clock == "cpu" and args.threads > 1:
        parser.error("use the wall clock for multithreaded batches")
    clock = time.process_time if args.clock == "cpu" else time.perf_counter
    missing = set(args.cases or [])
    writer = csv.writer(sys.stdout)
    writer.writerow(["species", "case", "trees_per_call", "median_trees_s", "min_trees_s", "max_trees_s"])
    for n in args.sizes:
        for name, count, run in workloads(n, args.threads, args.cases):
            if args.cases and name not in args.cases:
                continue
            missing.discard(name)
            calls = 1 if name.startswith("pairs_") else max(4, 10000 // (n * count))
            measure(run, calls, 0, clock)
            rates = [measure(run, calls, args.seconds, clock) * count for _ in range(args.repeats)]
            writer.writerow([n, name, count, round(statistics.median(rates), 2),
                             round(min(rates), 2), round(max(rates), 2)])
            sys.stdout.flush()
    if missing:
        parser.error(f"unknown or disabled workloads: {', '.join(sorted(missing))}")


if __name__ == "__main__":
    main()
