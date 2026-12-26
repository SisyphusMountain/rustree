"""Compare two local release wheels without installing them.

Run this with the Python interpreter you want to measure. Other options
such as --clock, --sizes, --threads and --cases pass through to simulation.py.
Both builds run the same workload in fresh processes, alternating order.
"""

import argparse
import csv
import io
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
import zipfile


def run(directory, script, options):
    result = subprocess.run(
        [sys.executable, str(Path(__file__).with_name(script)), *options],
        env=dict(os.environ, PYTHONPATH=str(directory), OMP_NUM_THREADS="1",
                 OPENBLAS_NUM_THREADS="1"),
        stdout=subprocess.PIPE, text=True, check=True,
    )
    return result.stdout


def verify(paths):
    before, after = [run(path, "verify_simulations.py", []).splitlines() for path in paths]
    if not before or len(before) != len(after):
        raise ValueError(f"Unexpected record counts {len(before)} and {len(after)}")
    for expected, actual in zip(before, after):
        if expected != actual:
            raise ValueError(f"Seeded output differs\nbefore {expected}\nafter  {actual}")
    print(f"Matched {len(before)} seeded output records")


def measure(directory, options):
    output = run(directory, "simulation.py", ["--repeats", "1", *options])
    return {
        (row["species"], row["case"], row["trees_per_call"]): float(row["median_trees_s"])
        for row in csv.DictReader(io.StringIO(output))
    }


def compare(wheels, repeats, options, verify_only):
    results = [{}, {}]
    with tempfile.TemporaryDirectory() as tmp:
        paths = [Path(tmp) / name for name in ("before", "after")]
        for path, wheel in zip(paths, wheels):
            with zipfile.ZipFile(wheel) as archive:
                archive.extractall(path)
            if not (path / "rustree" / "__init__.py").is_file():
                raise ValueError(f"{wheel} does not contain the rustree package")

        if verify_only:
            verify(paths)
            return

        for i in range(repeats):
            for idx in ((0, 1) if i % 2 == 0 else (1, 0)):
                print(f"Repeat {i + 1}/{repeats} {paths[idx].name}", file=sys.stderr)
                sample = measure(paths[idx], options)
                if not sample or (results[0] and sample.keys() != results[0].keys()):
                    raise ValueError("Both runs must produce the same nonempty set of workloads")
                for key, value in sample.items():
                    results[idx].setdefault(key, []).append(value)

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["species", "case", "trees_per_call", "before", "after", "speedup",
                     "before_min", "before_max", "after_min", "after_max", "median_paired_speedup"])
    for key, before in results[0].items():
        after = results[1][key]
        a, b = median(before), median(after)
        paired = median(y / x for x, y in zip(before, after))
        writer.writerow([*key, round(a, 2), round(b, 2), round(b / a, 2),
                         min(before), max(before), min(after), max(after), round(paired, 2)])


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--verify-only", action="store_true",
                        help="compare seeded trees, exports and tables without timing (needs pandas)")
    args, options = parser.parse_known_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    if args.verify_only and options:
        parser.error("--verify-only runs a fixed workload without timing options")
    compare([args.before, args.after], args.repeats, options, args.verify_only)


if __name__ == "__main__":
    main()
