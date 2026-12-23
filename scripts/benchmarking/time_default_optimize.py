#!/usr/bin/env python
"""Time a default `neoswga optimize` on a prepared design, from a clean copy each run.

Usage:
    python time_default_optimize.py <prepared_dir> <params.json> <runs> <out.jsonl>

`<prepared_dir>` is a data_dir after `prepare-candidates` (it holds
step3_df.csv and the position indexes). `<params.json>` must name that
directory as `data_dir`; each run copies it to `<prepared_dir>.run`, points a
temporary params file at the copy, runs `optimize` as a child process, and
appends one JSON line: wall seconds, peak child RSS, every stage's seconds,
evaluations and stop reason, the set-0 primers, and the coverage line the log
prints. The copy keeps one run's outputs from becoming the next run's inputs.

This produced docs/validation/2026-12-23-stage2-and-coverage-without-copies.md.
"""

import csv
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time


def _one_run(prepared, params):
    work = prepared.rstrip("/") + ".run"
    shutil.rmtree(work, ignore_errors=True)
    shutil.copytree(prepared, work)
    config = json.load(open(params))
    config["data_dir"] = work
    for key in ("fg_prefixes", "bg_prefixes"):
        config[key] = [os.path.join(work, os.path.basename(p)) for p in config.get(key, [])]
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as handle:
        json.dump(config, handle)
    started = time.perf_counter()
    completed = subprocess.run(
        [sys.executable, "-m", "neoswga.cli_unified", "optimize", "-j", handle.name],
        capture_output=True,
        text=True,
    )
    wall = time.perf_counter() - started
    os.unlink(handle.name)
    if completed.returncode != 0:
        raise SystemExit(completed.stderr[-2000:])
    summary = json.load(open(os.path.join(work, "step4_improved_df_summary.json")))
    rows = list(csv.DictReader(open(os.path.join(work, "step4_improved_df.csv"))))
    coverage_line = re.search(r"Coverage geometry at .*", completed.stdout + completed.stderr)
    return {
        "wall_seconds": round(wall, 2),
        "stages": [
            {
                "stage": s.get("stage"),
                "seconds": round(s.get("seconds") or 0.0, 2),
                "evaluations": s.get("evaluations"),
                "stop_reason": s.get("stop_reason"),
                "changed": s.get("changed"),
            }
            for s in summary.get("stage_history", [])
        ],
        "set0": sorted(r["primer"] for r in rows if r.get("set_index", "0") == "0"),
        "coverage_line": coverage_line.group(0) if coverage_line else None,
    }


def main():
    prepared, params, runs, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    with open(out, "a") as sink:
        for _ in range(runs):
            before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            record = _one_run(prepared, params)
            peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
            # ru_maxrss is bytes on macOS and kilobytes on Linux; it is the
            # largest child so far, so it only rises across runs.
            record["peak_child_rss_raw"] = max(before, peak)
            sink.write(json.dumps(record) + "\n")
            print(json.dumps(record))


if __name__ == "__main__":
    main()
