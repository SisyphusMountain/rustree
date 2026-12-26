"""Compare labeled tables and real CSV files from two local release wheels.

Run with pandas 3, PyArrow and NumPy. Both wheels get the same seeded trees,
temporary filesystem and warm-up. Alternate the order of the two builds
across repeats. Use a single logical CPU for more consistent comparisons.
"""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import zipfile


def measure_wheel(seconds, materialized):
    from python_arrays import measure
    import pandas as pd
    import rustree as rt

    observations = []
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "tree.csv"
        for tips in (100, 1000):
            sp = rt.simulate_species_tree(tips, 1.0, 0.3, seed=123)
            gene = sp.simulate_dtl_batch(
                1, 0.2, 0.2, 0.1, None, require_extant=True, seed=42
            )[0]
            if materialized:
                gene.find_node_index(gene.extant_gene_names()[0])

            def both():
                return gene.to_csv(str(path))

            both()
            expected = hashlib.sha256(path.read_bytes()).hexdigest()

            def time_case(storage, case, call):
                call()
                wall, cpu = measure(call, seconds)
                observations.append(
                    [tips, gene.num_nodes(), storage, case, expected, wall, cpu]
                )

            for storage in ("python", "pyarrow"):
                with pd.option_context("mode.string_storage", storage):
                    if getattr(pd.Series(["x"]).dtype, "storage", None) != storage:
                        raise RuntimeError(f"pandas did not select {storage} strings")
                    time_case(storage, "to_csv", gene.to_csv)
                    time_case(storage, "to_csv(path)", both)
                    time_case(storage, "transfers", gene.transfers)
                    time_case(storage, "transfers_by_clade", gene.transfers_by_clade)
            if hasattr(gene, "save_csv"):
                time_case("none", "save_csv(path)", lambda: gene.save_csv(str(path)))
                if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                    raise ValueError("save_csv and to_csv wrote different files")
    print(json.dumps(observations))


def compare(args):
    samples, checksums = {}, {}
    with tempfile.TemporaryDirectory() as directory:
        paths = {}
        for label, wheel in (("before", args.before), ("after", args.after)):
            paths[label] = Path(directory) / label
            with zipfile.ZipFile(wheel) as archive:
                archive.extractall(paths[label])
            if not (paths[label] / "rustree" / "__init__.py").is_file():
                raise ValueError(f"{wheel} does not contain rustree")
        command = [sys.executable, __file__, "--worker", "--seconds", str(args.seconds)]
        if args.materialized:
            command.append("--materialized")
        for i in range(args.repeats):
            for label in (paths if i % 2 == 0 else reversed(paths)):
                print(f"Repeat {i + 1}/{args.repeats} {label}", file=sys.stderr)
                env = os.environ.copy()
                env["PYTHONPATH"] = os.pathsep.join(
                    filter(None, [str(paths[label]), env.get("PYTHONPATH")])
                )
                output = subprocess.check_output(command, text=True, env=env)
                for tips, nodes, storage, case, digest, wall, cpu in json.loads(output):
                    if checksums.setdefault(tips, digest) != digest:
                        raise ValueError(f"CSV output differs for {tips} species")
                    key = (tips, nodes, storage, case, label)
                    samples.setdefault(key, []).append((wall, cpu))

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["species", "nodes", "string_storage", "case", "build",
                     "wall_us", "cpu_us", "wall_min_us", "wall_max_us"])
    for key, times in sorted(samples.items()):
        wall, cpu = zip(*times)
        summary = [statistics.median(wall), statistics.median(cpu), min(wall), max(wall)]
        writer.writerow([*key, *(round(t, 2) for t in summary)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", nargs="?")
    parser.add_argument("after", nargs="?")
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--seconds", type=float, default=0.05)
    parser.add_argument("--materialized", action="store_true", help="look up a node first")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.repeats < 1 or args.seconds < 0:
        parser.error("repeats must be positive and seconds nonnegative")
    if args.worker:
        measure_wheel(args.seconds, args.materialized)
    elif not args.before or not args.after:
        parser.error("specify two wheels")
    else:
        compare(args)


if __name__ == "__main__":
    main()
