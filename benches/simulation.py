"""End-to-end simulation throughput from an installed release wheel.

Run the same script against both wheels. Each repeat replays the same seeds.
Timings include Python calls and destruction of all returned objects. Single
calls and batches use the same species tree but different random streams.
"""

import argparse
import csv
import statistics
import sys
import time

import rustree


def workloads(n, threads):
    sp = rustree.simulate_species_tree(n, 1.0, 0.3, seed=123)
    rates = (0.2, 0.2, 0.1)
    # Keep peak memory bounded on larger trees.
    batch = min(100, max(1, 10000 // n))
    yield "birth_death", 1, lambda i: rustree.simulate_species_tree(n, 1.0, 0.3, seed=i)
    yield "per_gene", 1, lambda i: sp.simulate_dtl(*rates, seed=i)
    yield "per_species", 1, lambda i: sp.simulate_dtl_per_species(*rates, seed=i)
    yield "per_gene_batch", batch, lambda i: sp.simulate_dtl_batch(batch, *rates, None, seed=i)
    yield "per_species_batch", batch, lambda i: sp.simulate_dtl_per_species_batch(batch, *rates, seed=i)
    yield "distance", 1, lambda i: sp.simulate_dtl(*rates, transfer_alpha=2.0, seed=i)
    yield "distance_batch", batch, lambda i: sp.simulate_dtl_batch(
        batch, *rates, None, transfer_alpha=2.0, replacement_transfer=0.5, seed=i
    )
    size = sp.num_nodes()
    branch = [[r] * size for r in rates]
    # In a backward birth-death tree the last node is the root.
    origin = [0.0] * (size - 1) + [1.0]
    yield "branch_batch", batch, lambda i: sp.simulate_dtl_batch_with_branch_rates(
        batch, *branch, origin, seed=i
    )
    yield "stream", batch, lambda i: sum(
        t.num_nodes() for t in sp.simulate_dtl_iter(*rates, n=batch, seed=i)
    )
    if threads:
        seeds = list(range(4 * batch))
        yield f"parallel_{threads}", len(seeds), lambda i: sp.simulate_dtl_batch_parallel(
            [x + i * len(seeds) for x in seeds], *rates, None, None, None, False, threads
        )
    tree = sp.simulate_dtl(*rates, require_extant=True, seed=42)
    yield "sample_extant", 1, lambda _: tree.sample_extant()
    yield "newick", 1, lambda _: tree.to_newick()
    yield "xml", 1, lambda _: tree.to_xml()


def measure(run, calls, seconds):
    cycles = 0
    start = time.perf_counter()
    while True:
        for i in range(calls):
            run(i)
        cycles += 1
        elapsed = time.perf_counter() - start
        if elapsed >= seconds:
            return cycles * calls / elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", nargs="+", type=int, default=[100, 1000])
    parser.add_argument("--threads", type=int, default=1, help="0 skips parallel batches")
    parser.add_argument("--cases", nargs="+", help="only run these workloads")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--seconds", type=float, default=0.2, help="minimum seconds per repeat")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout)
    writer.writerow(["species", "case", "trees_per_call", "median_trees_s", "min_trees_s", "max_trees_s"])
    for n in args.sizes:
        for name, count, run in workloads(n, args.threads):
            if args.cases and name not in args.cases:
                continue
            calls = max(4, 10000 // (n * count))
            measure(run, calls, 0)
            rates = [measure(run, calls, args.seconds) * count for _ in range(args.repeats)]
            writer.writerow([n, name, count, round(statistics.median(rates), 2),
                             round(min(rates), 2), round(max(rates), 2)])
            sys.stdout.flush()


if __name__ == "__main__":
    main()
