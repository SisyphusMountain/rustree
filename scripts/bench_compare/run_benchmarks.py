#!/usr/bin/env python3
"""Benchmark and statistical comparison harness for rustree.

The harness writes all generated data under target/bench_compare/<run-id>/.
It intentionally keeps installation-heavy external tools as availability
records when they cannot run on the current machine.
"""

from __future__ import annotations

import argparse
import csv
import importlib
import json
import math
import os
import platform
import random
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable

import numpy as np
import pandas as pd
from ete3 import Tree as EteTree
from scipy import stats


ROOT = Path(__file__).resolve().parents[2]
TARGET_ROOT = ROOT / "target" / "bench_compare"
R_HELPER = ROOT / "scripts" / "bench_compare" / "r_species_bench.R"
R_SERIALIZATION_HELPER = ROOT / "scripts" / "bench_compare" / "r_serialization_bench.R"
R_LIB = ROOT / "target" / "r_libs"
ZOMBI_DIR = ROOT / "Zombi"
SIMPHY_DIR = ROOT / "target" / "external_tools" / "SimPhy"
SAGEPHY_DIR = ROOT / "target" / "external_tools" / "SaGePhy"


@dataclass(frozen=True)
class Scenario:
    name: str
    n: int
    lambda_: float
    mu: float
    dtl_d: float
    dtl_t: float
    dtl_l: float


SCENARIOS = [
    Scenario(
        name="moderate_extinction_n50",
        n=50,
        lambda_=1.0,
        mu=0.3,
        dtl_d=0.10,
        dtl_t=0.05,
        dtl_l=0.10,
    )
]


def run_id() -> str:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    try:
        sha = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except Exception:
        sha = "nogit"
    return f"{stamp}-{sha}"


def command_status(cmd: list[str], cwd: Path = ROOT) -> dict:
    start = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            cwd=cwd,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=20,
        )
        return {
            "cmd": cmd,
            "returncode": proc.returncode,
            "elapsed_s": time.perf_counter() - start,
            "stdout": proc.stdout.strip()[:4000],
            "stderr": proc.stderr.strip()[:4000],
        }
    except Exception as exc:
        return {
            "cmd": cmd,
            "returncode": None,
            "elapsed_s": time.perf_counter() - start,
            "error": repr(exc),
        }


def package_version(module_name: str) -> str | None:
    try:
        mod = importlib.import_module(module_name)
    except Exception:
        return None
    return getattr(mod, "__version__", "installed")


def capture_environment(out_dir: Path) -> dict:
    env = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "python": sys.version,
        "python_executable": sys.executable,
        "packages": {
            "rustree": package_version("rustree"),
            "numpy": package_version("numpy"),
            "pandas": package_version("pandas"),
            "scipy": package_version("scipy"),
            "dendropy": package_version("dendropy"),
            "ete3": package_version("ete3"),
            "asymmetree": package_version("asymmetree"),
            "networkx": package_version("networkx"),
            "pyvolve": package_version("pyvolve"),
        },
        "commands": {
            "rustc": command_status(["rustc", "--version"]),
            "cargo": command_status(["cargo", "--version"]),
            "R": command_status(["Rscript", "--version"]),
            "java": command_status(["java", "-version"]),
            "simphy": command_status([str(SIMPHY_DIR / "bin" / "simphy"), "--help"])
            if (SIMPHY_DIR / "bin" / "simphy").exists()
            else {"available": False, "reason": "not downloaded"},
            "sagephy": command_status(
                ["java", "-jar", str(SAGEPHY_DIR / "sagephy-1.0.0.jar"), "--help"]
            )
            if (SAGEPHY_DIR / "sagephy-1.0.0.jar").exists()
            else {"available": False, "reason": "not downloaded"},
            "zombi": command_status(
                [sys.executable, str(ZOMBI_DIR / "Zombi.py"), "--help"],
                cwd=ROOT,
            )
            if (ZOMBI_DIR / "Zombi.py").exists()
            else {"available": False, "reason": "not downloaded"},
        },
    }
    (out_dir / "env.json").write_text(json.dumps(env, indent=2), encoding="utf-8")
    return env


def ete_metrics(newick: str) -> dict[str, float | int]:
    if newick.startswith("[&R]"):
        newick = newick[4:].lstrip()
    tree = EteTree(newick, format=1)
    leaves = tree.get_leaves()
    nodes = list(tree.traverse("preorder"))
    leaf_distances = [tree.get_distance(tree, leaf) + tree.dist for leaf in leaves]
    pairwise = []
    for i, left in enumerate(leaves):
        for right in leaves[i + 1 :]:
            pairwise.append(tree.get_distance(left, right))

    cherry_count = 0
    sackin = 0
    for node in tree.traverse("preorder"):
        if node.children and len(node.children) == 2 and all(child.is_leaf() for child in node.children):
            cherry_count += 1
    for leaf in leaves:
        depth_edges = 0
        current = leaf
        while current.up is not None:
            depth_edges += 1
            current = current.up
        sackin += depth_edges

    return {
        "leaves": len(leaves),
        "nodes": len(nodes),
        "height": max(leaf_distances) if leaf_distances else 0.0,
        "total_length": sum(node.dist for node in nodes),
        "mean_pairwise_distance": float(np.mean(pairwise)) if pairwise else 0.0,
        "cherry_count": cherry_count,
        "sackin_index": sackin,
    }


def append_status(row: dict, status: str = "ok", message: str = "") -> dict:
    row = dict(row)
    row["status"] = status
    row["message"] = message
    return row


def rustree_species_rows(scenario: Scenario, reps: int, seed: int) -> list[dict]:
    import rustree

    rows = []
    for rep in range(reps):
        start = time.perf_counter()
        try:
            sp = rustree.simulate_species_tree(
                scenario.n,
                scenario.lambda_,
                scenario.mu,
                seed=seed + rep,
            ).sample_extant()
            elapsed = time.perf_counter() - start
            metrics = ete_metrics(sp.to_newick())
            rows.append(
                append_status(
                    {
                        "tool": "rustree",
                        "replicate": rep,
                        "elapsed_s": elapsed,
                        **metrics,
                    }
                )
            )
        except Exception as exc:
            rows.append(
                append_status(
                    {
                        "tool": "rustree",
                        "replicate": rep,
                        "elapsed_s": time.perf_counter() - start,
                    },
                    "error",
                    repr(exc),
                )
            )
    return rows


def dendropy_species_rows(scenario: Scenario, reps: int, seed: int) -> list[dict]:
    from dendropy.simulate import treesim

    rows = []
    for rep in range(reps):
        start = time.perf_counter()
        try:
            rng = random.Random(seed + rep)
            tree = treesim.birth_death_tree(
                birth_rate=scenario.lambda_,
                death_rate=scenario.mu,
                num_extant_tips=scenario.n,
                is_retain_extinct_tips=False,
                repeat_until_success=True,
                rng=rng,
            )
            newick = tree.as_string(schema="newick").strip()
            elapsed = time.perf_counter() - start
            rows.append(
                append_status(
                    {
                        "tool": "dendropy",
                        "replicate": rep,
                        "elapsed_s": elapsed,
                        **ete_metrics(newick),
                    }
                )
            )
        except Exception as exc:
            rows.append(
                append_status(
                    {
                        "tool": "dendropy",
                        "replicate": rep,
                        "elapsed_s": time.perf_counter() - start,
                    },
                    "error",
                    repr(exc),
                )
            )
    return rows


def asymmetree_species_rows(scenario: Scenario, reps: int, seed: int) -> list[dict]:
    import asymmetree  # noqa: F401
    from asymmetree.treeevolve import species

    rows = []
    for rep in range(reps):
        start = time.perf_counter()
        try:
            random.seed(seed + rep)
            np.random.seed(seed + rep)
            tree = species.species_tree_n(
                scenario.n,
                model="BDP",
                planted=False,
                birth_rate=scenario.lambda_,
                death_rate=scenario.mu,
                remove_extinct=True,
            )
            elapsed = time.perf_counter() - start
            rows.append(
                append_status(
                    {
                        "tool": "asymmetree",
                        "replicate": rep,
                        "elapsed_s": elapsed,
                        **ete_metrics(tree.to_newick()),
                    }
                )
            )
        except Exception as exc:
            rows.append(
                append_status(
                    {
                        "tool": "asymmetree",
                        "replicate": rep,
                        "elapsed_s": time.perf_counter() - start,
                    },
                    "error",
                    repr(exc),
                )
            )
    return rows


def run_r_species(scenario: Scenario, reps: int, seed: int, out_dir: Path) -> pd.DataFrame:
    r_out = out_dir / "r_species_raw.csv"
    cmd = [
        "Rscript",
        str(R_HELPER),
        f"--out={r_out}",
        f"--reps={reps}",
        f"--n={scenario.n}",
        f"--lambda={scenario.lambda_}",
        f"--mu={scenario.mu}",
        f"--seed={seed}",
        f"--r-lib={R_LIB}",
    ]
    proc = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (out_dir / "r_species_stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (out_dir / "r_species_stderr.txt").write_text(proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        return pd.DataFrame(
            [
                {
                    "tool": "r_packages",
                    "replicate": 0,
                    "status": "error",
                    "message": proc.stderr.strip()[:1000],
                }
            ]
        )
    return pd.read_csv(r_out)


def write_csv(path: Path, rows: Iterable[dict]) -> None:
    rows = list(rows)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = sorted({key for row in rows for key in row.keys()})
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def assign_tralda_times_from_newick(newick: str):
    from tralda.datastructures import Tree

    tree = Tree.parse_newick(newick)
    tree.root.dist = 0.0

    def visit(node, depth: float) -> None:
        node._rustree_depth = depth
        for child in node.children:
            visit(child, depth + child.dist)

    visit(tree.root, 0.0)
    height = max(node._rustree_depth for node in tree.preorder() if not node.children)
    for node in tree.preorder():
        node.tstamp = max(0.0, height - node._rustree_depth)
        node.event = "S"
    return tree


def rustree_dtl_metrics(sp, scenario: Scenario, seed: int, model: str) -> dict:
    if model == "per_gene":
        gt = sp.simulate_dtl(
            scenario.dtl_d,
            scenario.dtl_t,
            scenario.dtl_l,
            require_extant=True,
            seed=seed,
        )
    elif model == "per_species":
        gt = sp.simulate_dtl_per_species(
            scenario.dtl_d,
            scenario.dtl_t,
            scenario.dtl_l,
            require_extant=True,
            seed=seed,
        )
    else:
        raise ValueError(model)
    events = gt.count_events()
    return {
        "tool": f"rustree_{model}",
        "gene_nodes": gt.num_nodes(),
        "extant_genes": gt.num_extant(),
        "speciations": events.get("speciations", 0),
        "duplications": events.get("duplications", 0),
        "transfers": events.get("transfers", 0),
        "losses": events.get("losses", 0),
    }


def asymmetree_dtl_metrics(newick: str, scenario: Scenario, seed: int) -> dict:
    from asymmetree.treeevolve import genes

    random.seed(seed)
    np.random.seed(seed)
    species_tree = assign_tralda_times_from_newick(newick)
    gene_tree = genes.dated_gene_tree(
        species_tree,
        dupl_rate=scenario.dtl_d,
        hgt_rate=scenario.dtl_t,
        loss_rate=scenario.dtl_l,
        prohibit_extinction="per_family",
    )
    events = [getattr(node, "event", None) for node in gene_tree.preorder()]
    leaves = [node for node in gene_tree.preorder() if not node.children and getattr(node, "event", None) != "L"]
    branching_speciations = [
        node for node in gene_tree.preorder() if getattr(node, "event", None) == "S" and node.children
    ]
    return {
        "tool": "asymmetree_gene",
        "gene_nodes": sum(1 for _ in gene_tree.preorder()),
        "extant_genes": len(leaves),
        "speciations": len(branching_speciations),
        "duplications": sum(1 for event in events if event == "D"),
        "transfers": sum(1 for event in events if event == "H"),
        "losses": sum(1 for event in events if event == "L"),
    }


def dtl_rows(scenario: Scenario, reps: int, seed: int) -> list[dict]:
    import rustree

    rows = []
    for rep in range(reps):
        sp_seed = seed + rep
        base_seed = seed * 10_000 + rep
        try:
            sp = rustree.simulate_species_tree(
                scenario.n,
                scenario.lambda_,
                scenario.mu,
                seed=sp_seed,
            ).sample_extant()
            newick = sp.to_newick()
        except Exception as exc:
            rows.append(
                append_status(
                    {"tool": "species_setup", "replicate": rep},
                    "error",
                    repr(exc),
                )
            )
            continue

        for model in ("per_gene", "per_species"):
            start = time.perf_counter()
            try:
                metrics = rustree_dtl_metrics(sp, scenario, base_seed + (1 if model == "per_gene" else 2), model)
                rows.append(
                    append_status(
                        {
                            "replicate": rep,
                            "elapsed_s": time.perf_counter() - start,
                            **metrics,
                        }
                    )
                )
            except Exception as exc:
                rows.append(
                    append_status(
                        {
                            "tool": f"rustree_{model}",
                            "replicate": rep,
                            "elapsed_s": time.perf_counter() - start,
                        },
                        "error",
                        repr(exc),
                    )
                )

        start = time.perf_counter()
        try:
            metrics = asymmetree_dtl_metrics(newick, scenario, base_seed + 3)
            rows.append(
                append_status(
                    {
                        "replicate": rep,
                        "elapsed_s": time.perf_counter() - start,
                        **metrics,
                    }
                )
            )
        except Exception as exc:
            rows.append(
                append_status(
                    {
                        "tool": "asymmetree_gene",
                        "replicate": rep,
                        "elapsed_s": time.perf_counter() - start,
                    },
                    "error",
                    repr(exc),
                )
            )
    return rows


def zombi_param_files(param_dir: Path, scenario: Scenario, seed: int) -> tuple[Path, Path]:
    param_dir.mkdir(parents=True, exist_ok=True)
    species_path = param_dir / "SpeciesTreeParameters.tsv"
    genome_path = param_dir / "GenomeParameters.tsv"
    species_path.write_text(
        "\n".join(
            [
                f"SPECIATION\tf:{scenario.lambda_}",
                f"EXTINCTION\tf:{scenario.mu}",
                "STOPPING_RULE\t1",
                "TOTAL_TIME\t1",
                f"TOTAL_LINEAGES\t{scenario.n}",
                "MIN_LINEAGES\t1",
                f"MAX_LINEAGES\t{scenario.n * 100}",
                "VERBOSE 0",
                "SCALE_TREE 0",
                "TURNOVER f:0.0002",
                "LINEAGE_PROFILE 100-100;300-15000;500-50",
                "MASS_EXTINCTION 0.8-0.5",
                "SHIFT_SPECIATION_RATE_FREQUENCY f:1",
                "NUM_SPECIATION_RATE_CATEGORIES 7",
                "BASE_SPECIATION l:1",
                "SHIFT_EXTINCTION_RATE_FREQUENCY f:1",
                "NUM_EXTINCTION_RATE_CATEGORIES 7",
                "BASE_EXTINCTION l:1",
                f"SEED {seed}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    genome_path.write_text(
        "\n".join(
            [
                f"DUPLICATION f:{scenario.dtl_d}",
                f"TRANSFER f:{scenario.dtl_t}",
                f"LOSS f:{scenario.dtl_l}",
                "INVERSION f:0",
                "TRANSPOSITION f:0",
                "ORIGINATION f:0",
                "DUPLICATION_EXTENSION g:1",
                "TRANSFER_EXTENSION g:1",
                "LOSS_EXTENSION g:1",
                "INVERSION_EXTENSION g:0.05",
                "TRANSPOSITION_EXTENSION g:0.3",
                "REPLACEMENT_TRANSFER 0",
                "ASSORTATIVE_TRANSFER False",
                "ALPHA 100",
                "INITIAL_GENOME_SIZE\t10",
                "MIN_GENOME_SIZE\t0",
                "EVENTS_PER_BRANCH 1",
                "PROFILES 0",
                "GENE_TREES 1",
                "RECONCILED_TREES 1",
                "VERBOSE 0",
                "SCALE_TREE 0",
                "GENE_LENGTH f:100",
                "INTERGENE_LENGTH 100",
                "PSEUDOGENIZATION 0.5",
                "RATE_FILE False",
                "SCALE_RATES True",
                f"SEED {seed + 1}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return species_path, genome_path


def run_zombi_smoke(scenario: Scenario, out_dir: Path, seed: int) -> dict:
    if not (ZOMBI_DIR / "Zombi.py").exists():
        return {"tool": "zombi", "status": "unavailable", "message": "Zombi directory is absent"}

    param_dir = out_dir / "zombi_params"
    experiment = out_dir / "zombi_smoke"
    species_path, genome_path = zombi_param_files(param_dir, scenario, seed)
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ZOMBI_DIR)

    start = time.perf_counter()
    t_proc = subprocess.run(
        [sys.executable, str(ZOMBI_DIR / "Zombi.py"), "T", str(species_path), str(experiment)],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
        timeout=120,
    )
    if t_proc.returncode != 0:
        return {
            "tool": "zombi",
            "status": "error",
            "stage": "T",
            "elapsed_s": time.perf_counter() - start,
            "message": (t_proc.stderr or t_proc.stdout).strip()[:1000],
        }
    g_proc = subprocess.run(
        [sys.executable, str(ZOMBI_DIR / "Zombi.py"), "G", str(genome_path), str(experiment)],
        cwd=ROOT,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
        timeout=120,
    )
    elapsed = time.perf_counter() - start
    if g_proc.returncode != 0:
        return {
            "tool": "zombi",
            "status": "error",
            "stage": "G",
            "elapsed_s": elapsed,
            "message": (g_proc.stderr or g_proc.stdout).strip()[:1000],
        }

    rec_files = list((experiment / "G" / "Gene_trees").glob("*_rec.xml"))
    events = list((experiment / "G" / "Gene_families").glob("*_events.tsv"))
    return {
        "tool": "zombi",
        "status": "ok",
        "elapsed_s": elapsed,
        "species_newick": str(experiment / "T" / "ExtantTree.nwk"),
        "recphyloxml_files": len(rec_files),
        "gene_family_event_files": len(events),
    }


def holm_adjust(pairs: list[tuple[int, float]]) -> dict[int, float]:
    ordered = sorted(pairs, key=lambda item: item[1])
    adjusted: dict[int, float] = {}
    running = 0.0
    m = len(ordered)
    for rank, (idx, p_value) in enumerate(ordered, start=1):
        value = min(1.0, (m - rank + 1) * p_value)
        running = max(running, value)
        adjusted[idx] = running
    return adjusted


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) == 0 or len(y) == 0:
        return float("nan")
    gt = 0
    lt = 0
    for value in x:
        gt += int(np.sum(value > y))
        lt += int(np.sum(value < y))
    return (gt - lt) / (len(x) * len(y))


def compare_distributions(
    df: pd.DataFrame,
    reference: str,
    metrics: list[str],
    out_path: Path,
    alpha: float = 0.05,
) -> pd.DataFrame:
    ok = df[df["status"].fillna("ok") == "ok"].copy()
    tools = sorted(tool for tool in ok["tool"].dropna().unique() if tool != reference)
    rows = []
    for metric in metrics:
        ref = pd.to_numeric(ok[ok["tool"] == reference][metric], errors="coerce").dropna().to_numpy()
        for tool in tools:
            obs = pd.to_numeric(ok[ok["tool"] == tool][metric], errors="coerce").dropna().to_numpy()
            if len(ref) < 2 or len(obs) < 2:
                rows.append(
                    {
                        "reference": reference,
                        "tool": tool,
                        "metric": metric,
                        "n_reference": len(ref),
                        "n_tool": len(obs),
                        "ks_p": math.nan,
                        "mw_p": math.nan,
                        "status": "insufficient_data",
                    }
                )
                continue
            ks = stats.ks_2samp(ref, obs, method="auto")
            mw = stats.mannwhitneyu(ref, obs, alternative="two-sided")
            rows.append(
                {
                    "reference": reference,
                    "tool": tool,
                    "metric": metric,
                    "n_reference": len(ref),
                    "n_tool": len(obs),
                    "reference_mean": float(np.mean(ref)),
                    "tool_mean": float(np.mean(obs)),
                    "mean_ratio_tool_over_reference": float(np.mean(obs) / np.mean(ref)) if np.mean(ref) else math.nan,
                    "ks_statistic": float(ks.statistic),
                    "ks_p": float(ks.pvalue),
                    "mw_p": float(mw.pvalue),
                    "cliffs_delta": cliffs_delta(ref, obs),
                }
            )

    result = pd.DataFrame(rows)
    p_entries = [(idx, min(row["ks_p"], row["mw_p"])) for idx, row in result.dropna(subset=["ks_p", "mw_p"]).iterrows()]
    adjusted = holm_adjust(p_entries)
    result["holm_min_p"] = [adjusted.get(idx, math.nan) for idx in result.index]
    result["indistinguishable_at_alpha"] = result["holm_min_p"].apply(
        lambda p: bool(p >= alpha) if pd.notna(p) else False
    )
    result.to_csv(out_path, index=False)
    return result


def summarize_runtime(df: pd.DataFrame, out_path: Path) -> pd.DataFrame:
    ok = df[df["status"].fillna("ok") == "ok"].copy()
    ok["elapsed_s"] = pd.to_numeric(ok["elapsed_s"], errors="coerce")
    summary = (
        ok.groupby("tool", dropna=False)
        .agg(
            successful_replicates=("elapsed_s", "count"),
            mean_elapsed_s=("elapsed_s", "mean"),
            median_elapsed_s=("elapsed_s", "median"),
            trees_per_second=("elapsed_s", lambda x: 1.0 / float(np.mean(x)) if np.mean(x) else math.nan),
        )
        .reset_index()
    )
    summary.to_csv(out_path, index=False)
    return summary


def reset_dir(path: Path) -> None:
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)


def output_stats(path: Path) -> tuple[int, int]:
    files = [item for item in path.rglob("*") if item.is_file()]
    return len(files), sum(item.stat().st_size for item in files)


def ensure_newick_terminated(newick: str) -> str:
    stripped = newick.strip()
    return stripped if stripped.endswith(";") else f"{stripped};"


def serialization_result(
    *,
    benchmark: str,
    tool: str,
    object_type: str,
    fmt: str,
    model: str,
    successful_replicates: int,
    elapsed_s: float,
    bytes_written: int,
    output_dir: Path,
    status: str = "ok",
    message: str = "",
) -> dict:
    return {
        "benchmark": benchmark,
        "tool": tool,
        "object": object_type,
        "format": fmt,
        "model": model,
        "successful_replicates": successful_replicates,
        "elapsed_s": elapsed_s,
        "items_per_second": successful_replicates / elapsed_s if elapsed_s > 0 else math.nan,
        "bytes_written": bytes_written,
        "bytes_per_second": bytes_written / elapsed_s if elapsed_s > 0 else math.nan,
        "output_dir": str(output_dir),
        "status": status,
        "message": message,
    }


def rustree_species_serialization(
    scenario: Scenario,
    reps: int,
    seed: int,
    out_base: Path,
) -> dict:
    import rustree

    out_dir = out_base / "species" / "rustree_newick"
    reset_dir(out_dir)
    successful = 0
    message = ""
    start = time.perf_counter()
    for rep in range(reps):
        try:
            tree = rustree.simulate_species_tree(
                scenario.n,
                scenario.lambda_,
                scenario.mu,
                seed=seed + rep,
            ).sample_extant()
            tree.save_newick(str(out_dir / f"species_{rep:05d}.nwk"))
            successful += 1
        except Exception as exc:
            message = repr(exc)
            break
    elapsed = time.perf_counter() - start
    _, bytes_written = output_stats(out_dir)
    return serialization_result(
        benchmark="species_newick_files",
        tool="rustree",
        object_type="species_tree",
        fmt="newick",
        model="fixed_extant_bd",
        successful_replicates=successful,
        elapsed_s=elapsed,
        bytes_written=bytes_written,
        output_dir=out_dir,
        status="ok" if successful == reps else "error",
        message=message,
    )


def dendropy_species_serialization(
    scenario: Scenario,
    reps: int,
    seed: int,
    out_base: Path,
) -> dict:
    from dendropy.simulate import treesim

    out_dir = out_base / "species" / "dendropy_newick"
    reset_dir(out_dir)
    successful = 0
    message = ""
    start = time.perf_counter()
    for rep in range(reps):
        try:
            rng = random.Random(seed + rep)
            tree = treesim.birth_death_tree(
                birth_rate=scenario.lambda_,
                death_rate=scenario.mu,
                num_extant_tips=scenario.n,
                is_retain_extinct_tips=False,
                repeat_until_success=True,
                rng=rng,
            )
            tree.write(path=str(out_dir / f"species_{rep:05d}.nwk"), schema="newick")
            successful += 1
        except Exception as exc:
            message = repr(exc)
            break
    elapsed = time.perf_counter() - start
    _, bytes_written = output_stats(out_dir)
    return serialization_result(
        benchmark="species_newick_files",
        tool="dendropy",
        object_type="species_tree",
        fmt="newick",
        model="forward_bd_extant_stop",
        successful_replicates=successful,
        elapsed_s=elapsed,
        bytes_written=bytes_written,
        output_dir=out_dir,
        status="ok" if successful == reps else "error",
        message=message,
    )


def asymmetree_species_serialization(
    scenario: Scenario,
    reps: int,
    seed: int,
    out_base: Path,
) -> dict:
    import asymmetree  # noqa: F401
    from asymmetree.treeevolve import species

    out_dir = out_base / "species" / "asymmetree_newick"
    reset_dir(out_dir)
    successful = 0
    message = ""
    start = time.perf_counter()
    for rep in range(reps):
        try:
            random.seed(seed + rep)
            np.random.seed(seed + rep)
            tree = species.species_tree_n(
                scenario.n,
                model="BDP",
                planted=False,
                birth_rate=scenario.lambda_,
                death_rate=scenario.mu,
                remove_extinct=True,
            )
            (out_dir / f"species_{rep:05d}.nwk").write_text(
                ensure_newick_terminated(tree.to_newick()) + "\n",
                encoding="utf-8",
            )
            successful += 1
        except Exception as exc:
            message = repr(exc)
            break
    elapsed = time.perf_counter() - start
    _, bytes_written = output_stats(out_dir)
    return serialization_result(
        benchmark="species_newick_files",
        tool="asymmetree",
        object_type="species_tree",
        fmt="newick",
        model="bdp_extant",
        successful_replicates=successful,
        elapsed_s=elapsed,
        bytes_written=bytes_written,
        output_dir=out_dir,
        status="ok" if successful == reps else "error",
        message=message,
    )


def run_r_serialization(
    scenario: Scenario,
    reps: int,
    seed: int,
    out_dir: Path,
    out_base: Path,
) -> pd.DataFrame:
    r_out = out_dir / "r_serialization_raw.csv"
    cmd = [
        "Rscript",
        str(R_SERIALIZATION_HELPER),
        f"--out={r_out}",
        f"--output-dir={out_base / 'species' / 'r_packages'}",
        f"--reps={reps}",
        f"--n={scenario.n}",
        f"--lambda={scenario.lambda_}",
        f"--mu={scenario.mu}",
        f"--seed={seed}",
        f"--r-lib={R_LIB}",
    ]
    proc = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (out_dir / "r_serialization_stdout.txt").write_text(proc.stdout, encoding="utf-8")
    (out_dir / "r_serialization_stderr.txt").write_text(proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        return pd.DataFrame(
            [
                serialization_result(
                    benchmark="species_newick_files",
                    tool="r_packages",
                    object_type="species_tree",
                    fmt="newick",
                    model="r_helper",
                    successful_replicates=0,
                    elapsed_s=math.nan,
                    bytes_written=0,
                    output_dir=out_base / "species" / "r_packages",
                    status="error",
                    message=proc.stderr.strip()[:1000],
                )
            ]
        )
    return pd.read_csv(r_out)


def rustree_gene_stream_serialization(
    sp,
    scenario: Scenario,
    reps: int,
    seed: int,
    out_base: Path,
    *,
    model: str,
    fmt: str,
) -> dict:
    method = {
        "per_gene": sp.simulate_dtl_iter,
        "per_species": sp.simulate_dtl_per_species_iter,
    }[model]
    saver = {
        "newick": "save_newick",
        "recphyloxml": "save_xml",
    }[fmt]
    extension = "newick" if fmt == "newick" else "xml"
    out_dir = out_base / "gene" / f"rustree_{model}_{extension}"
    reset_dir(out_dir)

    start = time.perf_counter()
    message = ""
    try:
        iterator = method(
            scenario.dtl_d,
            scenario.dtl_t,
            scenario.dtl_l,
            n=reps,
            require_extant=True,
            seed=seed,
        )
        getattr(iterator, saver)(str(out_dir))
    except Exception as exc:
        message = repr(exc)
    elapsed = time.perf_counter() - start
    file_count, bytes_written = output_stats(out_dir)
    status = "ok" if file_count == reps else "error"
    return serialization_result(
        benchmark="gene_tree_stream_files",
        tool=f"rustree_{model}",
        object_type="gene_tree",
        fmt=fmt,
        model=model,
        successful_replicates=file_count,
        elapsed_s=elapsed,
        bytes_written=bytes_written,
        output_dir=out_dir,
        status=status,
        message=message,
    )


def asymmetree_gene_serialization(
    host_newick: str,
    scenario: Scenario,
    reps: int,
    seed: int,
    out_base: Path,
) -> dict:
    from asymmetree.treeevolve import genes

    species_tree = assign_tralda_times_from_newick(host_newick)
    out_dir = out_base / "gene" / "asymmetree_newick"
    reset_dir(out_dir)
    successful = 0
    message = ""
    random.seed(seed)
    np.random.seed(seed)
    start = time.perf_counter()
    for rep in range(reps):
        try:
            gene_tree = genes.dated_gene_tree(
                species_tree,
                dupl_rate=scenario.dtl_d,
                hgt_rate=scenario.dtl_t,
                loss_rate=scenario.dtl_l,
                prohibit_extinction="per_family",
            )
            (out_dir / f"gene_{rep:05d}.nwk").write_text(
                ensure_newick_terminated(gene_tree.to_newick()) + "\n",
                encoding="utf-8",
            )
            successful += 1
        except Exception as exc:
            message = repr(exc)
            break
    elapsed = time.perf_counter() - start
    _, bytes_written = output_stats(out_dir)
    return serialization_result(
        benchmark="gene_tree_stream_files",
        tool="asymmetree_gene",
        object_type="gene_tree",
        fmt="newick",
        model="dated_gene_tree",
        successful_replicates=successful,
        elapsed_s=elapsed,
        bytes_written=bytes_written,
        output_dir=out_dir,
        status="ok" if successful == reps else "error",
        message=message,
    )


def serialization_rows(
    scenario: Scenario,
    reps: int,
    seed: int,
    out_dir: Path,
) -> pd.DataFrame:
    import rustree

    out_base = out_dir / "serialization_outputs"
    rows = [
        rustree_species_serialization(scenario, reps, seed, out_base),
        dendropy_species_serialization(scenario, reps, seed + 100_000, out_base),
        asymmetree_species_serialization(scenario, reps, seed + 200_000, out_base),
    ]
    r_df = run_r_serialization(scenario, reps, seed + 300_000, out_dir, out_base)
    if not r_df.empty:
        rows.extend(r_df.to_dict(orient="records"))

    host = rustree.simulate_species_tree(
        scenario.n,
        scenario.lambda_,
        scenario.mu,
        seed=seed + 400_000,
    ).sample_extant()
    host_newick = host.to_newick()
    (out_base / "gene").mkdir(parents=True, exist_ok=True)
    (out_base / "gene" / "host_species_tree.nwk").write_text(host_newick + "\n", encoding="utf-8")

    for model in ("per_gene", "per_species"):
        for fmt in ("newick", "recphyloxml"):
            rows.append(
                rustree_gene_stream_serialization(
                    host,
                    scenario,
                    reps,
                    seed + 500_000 + (0 if model == "per_gene" else 10_000) + (0 if fmt == "newick" else 1_000),
                    out_base,
                    model=model,
                    fmt=fmt,
                )
            )
    rows.append(
        asymmetree_gene_serialization(
            host_newick,
            scenario,
            reps,
            seed + 600_000,
            out_base,
        )
    )

    df = pd.DataFrame(rows)
    df.insert(0, "scenario", scenario.name)
    df.to_csv(out_dir / "serialization_runtime_summary.csv", index=False)
    return df


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reps", type=int, default=200)
    parser.add_argument("--dtl-reps", type=int, default=200)
    parser.add_argument("--serialization-reps", type=int, default=0)
    parser.add_argument("--serialization-only", action="store_true")
    parser.add_argument("--seed", type=int, default=1729)
    parser.add_argument("--run-zombi", action="store_true")
    parser.add_argument("--run-dir", type=Path, default=None)
    args = parser.parse_args()

    out_dir = args.run_dir or (TARGET_ROOT / run_id())
    out_dir.mkdir(parents=True, exist_ok=True)
    capture_environment(out_dir)

    scenario = SCENARIOS[0]
    (out_dir / "scenario.json").write_text(json.dumps(scenario.__dict__, indent=2), encoding="utf-8")

    serialization_path = None
    if args.serialization_only and args.serialization_reps <= 0:
        args.serialization_reps = args.reps
    if args.serialization_reps > 0:
        serialization_rows(scenario, args.serialization_reps, args.seed + 700_000, out_dir)
        serialization_path = out_dir / "serialization_runtime_summary.csv"

    if args.serialization_only:
        manifest = {
            "run_dir": str(out_dir),
            "serialization_runtime_summary": str(serialization_path),
        }
        (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        print(json.dumps(manifest, indent=2))
        return 0

    species_rows = []
    species_rows.extend(rustree_species_rows(scenario, args.reps, args.seed))
    species_rows.extend(dendropy_species_rows(scenario, args.reps, args.seed + 100_000))
    species_rows.extend(asymmetree_species_rows(scenario, args.reps, args.seed + 200_000))
    r_df = run_r_species(scenario, args.reps, args.seed + 300_000, out_dir)
    if not r_df.empty:
        species_rows.extend(r_df.to_dict(orient="records"))

    species_df = pd.DataFrame(species_rows)
    species_df.insert(0, "scenario", scenario.name)
    species_path = out_dir / "species_tree_metrics.csv"
    species_df.to_csv(species_path, index=False)
    summarize_runtime(species_df, out_dir / "species_tree_runtime_summary.csv")
    compare_distributions(
        species_df,
        reference="rustree",
        metrics=["height", "total_length", "mean_pairwise_distance", "cherry_count", "sackin_index"],
        out_path=out_dir / "species_tree_stat_tests.csv",
    )

    dtl_df = pd.DataFrame(dtl_rows(scenario, args.dtl_reps, args.seed + 400_000))
    dtl_df.insert(0, "scenario", scenario.name)
    dtl_df.to_csv(out_dir / "dtl_metrics.csv", index=False)
    summarize_runtime(dtl_df, out_dir / "dtl_runtime_summary.csv")
    compare_distributions(
        dtl_df,
        reference="rustree_per_gene",
        metrics=["gene_nodes", "extant_genes", "speciations", "duplications", "transfers", "losses"],
        out_path=out_dir / "dtl_stat_tests.csv",
    )

    zombi_status = run_zombi_smoke(scenario, out_dir, args.seed + 500_000) if args.run_zombi else {
        "tool": "zombi",
        "status": "not_run",
        "message": "use --run-zombi to execute the smoke benchmark",
    }
    (out_dir / "zombi_status.json").write_text(json.dumps(zombi_status, indent=2), encoding="utf-8")

    manifest = {
        "run_dir": str(out_dir),
        "species_metrics": str(species_path),
        "dtl_metrics": str(out_dir / "dtl_metrics.csv"),
        "serialization_runtime_summary": str(serialization_path) if serialization_path else None,
        "zombi_status": zombi_status,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
