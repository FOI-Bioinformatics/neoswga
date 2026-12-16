"""The optimization methods compared across pairs, sizes and seeds.

Task 7 of `docs/superpowers/plans/2026-12-16-audit-followups.md`. An audit
compared four methods on one design at one size and found `dominating-set`
faster and more specific at nearly the same coverage as `hybrid`. One instance
is not a result. This script runs the comparison over a grid and writes one
JSON row per cell. It decides nothing and changes no product code.

THE GRID. pair x size x seed x method. Every cell runs `neoswga optimize`
through its CLI, in its own data directory (two runs sharing one directory
collide on the HDF5 lock, Known Issue 21), with `max_sets: 1` so the figure is
the primary search. Cells run strictly one at a time. Each cell's directory is
removed after its row is written unless `--keep` is given, because a prepared
pool is about 0.5 GB and a grid keeps no use for 72 of them.

THE POOLS. Steps 1 to 3 (`count-kmers`, `filter`, `prepare-candidates`) do not
read the panel size or the method, so one prepared pool per pair serves every
cell. `--prepare` builds them; a pool whose `step3_df.csv` exists is reused.
`--template NAME=DIR` names an existing prepared directory instead of building.

THE SEED. `optimize --seed` exists. Whether a method is stochastic is not
assumed: pass several seeds and the rows say. A seed that changes nothing gives
identical rows. The script does not test for that; identical rows are to be read
as repeats of one result, not as independent replicates.

UNKNOWN IS NOT ZERO. A cell that fails, times out or delivers nothing is a row
carrying its outcome and `None` for every figure; a figure absent from the
summary is `None`. A method that delivers fewer primers than requested is
recorded with both sizes.

THE COUNTER. Counting uses whichever counter is on PATH and the row records
which, so a timing is read against the right one.

Usage:

    python scripts/benchmarking/method_comparison.py --prepare --workdir W
    python scripts/benchmarking/method_comparison.py --workdir W \
        --out W/rows.jsonl --pairs wmel_drosophila --sizes 12 \
        --seeds 1 --methods hybrid
"""

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GENOMES = os.path.join(REPO_ROOT, "tests", "validation", "genomes")
EXAMPLE_INPUT = os.path.join(REPO_ROOT, "examples", "wolbachia_pool_design", "input")

K = 12

# name -> (foreground prefix and FASTA, background prefix and FASTA)
PAIRS = {
    "wmel_drosophila": (
        ("wmel", os.path.join(EXAMPLE_INPUT, "wmel.fna")),
        ("drosophila", os.path.join(EXAMPLE_INPUT, "drosophila.fna")),
    ),
    "prevotella_chr21": (
        ("prevotella", os.path.join(GENOMES, "prevotella.fna")),
        ("human_chr21", os.path.join(GENOMES, "human_chr21.fna")),
    ),
}
DEFAULT_PAIRS = tuple(PAIRS)
DEFAULT_SIZES = (6, 12, 24)
DEFAULT_SEEDS = (1, 2, 3)
DEFAULT_METHODS = ("hybrid", "dominating-set", "network", "clique")

# Settings of the pool the project's recorded figures were measured on
# (examples/wolbachia_pool_design/params.template.json). The GC window is the
# genome's GC plus and minus gc_tolerance, which is what that template holds
# for wMel (0.2 to 0.5).
BASE_PARAMS = {
    "schema_version": 2,
    "polymerase": "phi29",
    "reaction_temp": 30.0,
    "min_k": K,
    "max_k": K,
    "gc_tolerance": 0.15,
    "dmso_percent": 0.0,
    "betaine_m": 0.0,
    "trehalose_m": 0.0,
    "na_conc": 50.0,
    "mg_conc": 10.0,
    "min_fg_freq": 1e-06,
    "max_bg_freq": 5e-06,
    "max_gini": 0.7,
    "max_primer": 2000,
    "min_tm": 25.0,
    "max_tm": 55.0,
    "max_dimer_bp": 3,
    "max_self_dimer_bp": 4,
    "iterations": 8,
    "max_sets": 1,
    "cpus": 4,
    "verbose": True,
    "fg_circular": True,
    "bg_circular": False,
}

# Files that make up a prepared pool. Everything else in a template directory
# (logs, earlier step 4 output, exports) is not copied into a cell.
POOL_SUFFIXES = (
    "_all.txt",
    "_positions.h5",
    ".provenance.json",
)
POOL_FILES = (
    "step2_df.csv",
    "step3_df.csv",
    "filter_stats.json",
    "candidate_inventory.sqlite",
    "run_manifest.json",
)

CELL_TIMEOUT_S = 1800


def cli(step, params_path, *extra):
    return [sys.executable, "-m", "neoswga.cli_unified", step, "-j", params_path, *extra]


def fasta_stats(path):
    """(length, GC fraction of ACGT, record count) from one pass over a FASTA."""
    length = gc = acgt = records = 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                records += 1
                continue
            line = line.strip().upper()
            length += len(line)
            g = line.count("G") + line.count("C")
            gc += g
            acgt += g + line.count("A") + line.count("T")
    return length, (gc / acgt if acgt else None), records


def pair_params(name, data_dir):
    (fg_key, fg_fa), (bg_key, bg_fa) = PAIRS[name]
    fg_len, fg_gc, _ = fasta_stats(fg_fa)
    bg_len, _, _ = fasta_stats(bg_fa)
    params = dict(BASE_PARAMS)
    params.update(
        {
            "fg_genomes": [fg_fa],
            "fg_prefixes": [os.path.join(data_dir, fg_key)],
            "bg_genomes": [bg_fa],
            "bg_prefixes": [os.path.join(data_dir, bg_key)],
            "data_dir": data_dir,
            "genome_gc": round(fg_gc, 4),
            "gc_min": round(max(0.0, fg_gc - 0.15), 2),
            "gc_max": round(min(1.0, fg_gc + 0.15), 2),
            "fg_seq_lengths": [fg_len],
            "bg_seq_lengths": [bg_len],
            "num_primers": 12,
            "target_set_size": 12,
            "optimization_method": "hybrid",
        }
    )
    return params


def write_params(params, path):
    with open(path, "w") as handle:
        json.dump(params, handle, indent=2)
        handle.write("\n")


def timed(cmd, log_path, cwd=REPO_ROOT, timeout=None):
    """Run a command under /usr/bin/time -l; return (rc, wall_s, peak_rss_bytes)."""
    start = time.monotonic()
    with open(log_path, "w") as log:
        try:
            proc = subprocess.run(
                ["/usr/bin/time", "-l", *cmd],
                cwd=cwd,
                stdout=log,
                stderr=subprocess.STDOUT,
                timeout=timeout,
            )
            rc = proc.returncode
        except subprocess.TimeoutExpired:
            rc = "timeout"
    wall = time.monotonic() - start
    peak = None
    with open(log_path) as handle:
        for line in handle:
            m = re.match(r"\s*(\d+)\s+maximum resident set size", line)
            if m:
                peak = int(m.group(1))
    return rc, wall, peak


def prepare(name, template_dir):
    """Steps 1 to 3 for one pair. Returns a record of each step."""
    os.makedirs(template_dir, exist_ok=True)
    if os.path.exists(os.path.join(template_dir, "step3_df.csv")):
        return {"reused": True}
    params_path = os.path.join(template_dir, "params.json")
    write_params(pair_params(name, template_dir), params_path)
    steps = {}
    for step in ("count-kmers", "filter", "prepare-candidates"):
        rc, wall, peak = timed(
            cli(step, params_path), os.path.join(template_dir, f"{step}.log")
        )
        steps[step] = {"rc": rc, "wall_s": round(wall, 1), "peak_rss_mb": peak and round(peak / 1e6)}
        print(f"prepare {name} {step}: {steps[step]}", flush=True)
        if rc != 0:
            raise SystemExit(f"{name}: {step} failed (rc={rc}); see {template_dir}/{step}.log")
    with open(os.path.join(template_dir, "prepare_record.json"), "w") as handle:
        json.dump(steps, handle, indent=2)
    return steps


def copy_pool(template_dir, cell_dir):
    os.makedirs(cell_dir)
    for entry in os.listdir(template_dir):
        if entry in POOL_FILES or entry.endswith(POOL_SUFFIXES):
            shutil.copy2(os.path.join(template_dir, entry), os.path.join(cell_dir, entry))


def counter_in_use():
    for name in ("kmc", "jellyfish"):
        if shutil.which(name):
            return name
    return None


def cell_row(pair, template_dir, size, seed, method, workdir, keep):
    cell_dir = os.path.join(workdir, "cells", f"{pair}_n{size}_s{seed}_{method}")
    if os.path.exists(cell_dir):
        shutil.rmtree(cell_dir)
    copy_pool(template_dir, cell_dir)
    params = pair_params(pair, cell_dir)
    params.update(
        {"num_primers": size, "target_set_size": size, "optimization_method": method, "max_sets": 1}
    )
    params_path = os.path.join(cell_dir, "params.json")
    write_params(params, params_path)

    rc, wall, peak = timed(
        cli("optimize", params_path, "--seed", str(seed)),
        os.path.join(cell_dir, "optimize.log"),
        timeout=CELL_TIMEOUT_S,
    )
    row = {
        "pair": pair,
        "size_requested": size,
        "seed": seed,
        "method": method,
        "rc": rc,
        "wall_s": round(wall, 2),
        "peak_rss_mb": peak and round(peak / 1e6),
        "outcome": None,
        "size_delivered": None,
        "fg_coverage": None,
        "selectivity_density": None,
        "worst_target_coverage": None,
        "max_gap": None,
        "primers": None,
        "failure": None,
    }
    failure = os.path.join(cell_dir, "design_failure.json")
    if os.path.exists(failure):
        with open(failure) as handle:
            row["failure"] = json.load(handle)
    summary_path = os.path.join(cell_dir, "step4_improved_df_summary.json")
    if rc == 0 and os.path.exists(summary_path):
        with open(summary_path) as handle:
            summary = json.load(handle)
        metrics = summary.get("metrics") or {}
        primers = summary.get("primers") or []
        row.update(
            {
                "outcome": summary.get("status"),
                "size_delivered": len(primers),
                "fg_coverage": metrics.get("fg_coverage"),
                "selectivity_density": metrics.get("selectivity_density"),
                "worst_target_coverage": metrics.get("worst_target_coverage"),
                "max_gap": metrics.get("max_gap"),
                "primers": primers,
            }
        )
    else:
        row["outcome"] = "timeout" if rc == "timeout" else (
            "design_failed" if row["failure"] else f"no_summary (rc={rc})"
        )
    if not keep:
        shutil.rmtree(cell_dir, ignore_errors=True)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", help="JSON lines file; one row is appended per cell")
    ap.add_argument("--pairs", nargs="+", default=list(DEFAULT_PAIRS), choices=list(PAIRS))
    ap.add_argument("--sizes", nargs="+", type=int, default=list(DEFAULT_SIZES))
    ap.add_argument("--seeds", nargs="+", type=int, default=list(DEFAULT_SEEDS))
    ap.add_argument("--methods", nargs="+", default=list(DEFAULT_METHODS))
    ap.add_argument("--prepare", action="store_true", help="build the pools, then stop")
    ap.add_argument("--template", action="append", default=[], metavar="PAIR=DIR")
    ap.add_argument("--keep", action="store_true", help="keep each cell's directory")
    args = ap.parse_args(argv)

    workdir = os.path.abspath(args.workdir)
    os.makedirs(workdir, exist_ok=True)
    templates = {p: os.path.join(workdir, "pools", p) for p in args.pairs}
    for spec in args.template:
        pair, _, path = spec.partition("=")
        templates[pair] = os.path.abspath(path)

    if args.prepare:
        for pair in args.pairs:
            prepare(pair, templates[pair])
        return 0
    if not args.out:
        ap.error("--out is required unless --prepare is given")

    for pair in args.pairs:
        if not os.path.exists(os.path.join(templates[pair], "step3_df.csv")):
            ap.error(f"{pair}: no step3_df.csv in {templates[pair]}; run --prepare first")

    context = {
        "machine": platform.platform(),
        "python": platform.python_version(),
        "counter": counter_in_use(),
    }
    for pair in args.pairs:
        for size in args.sizes:
            for seed in args.seeds:
                for method in args.methods:
                    row = cell_row(pair, templates[pair], size, seed, method, workdir, args.keep)
                    row["context"] = context
                    with open(args.out, "a") as handle:
                        handle.write(json.dumps(row) + "\n")
                    print(
                        f"{pair} n={size} seed={seed} {method}: {row['outcome']} "
                        f"wall={row['wall_s']}s cov={row['fg_coverage']} "
                        f"dens={row['selectivity_density']} rss={row['peak_rss_mb']}MB",
                        flush=True,
                    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
