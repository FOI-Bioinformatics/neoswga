"""How recorded runs' swap refinement stopped, and what the clock cut short.

Usage:
    python scripts/benchmarking/refinement_stops_in_recorded_runs.py [root]

Reads every `step4_improved_df_summary.json` under ``root`` (default
`tests/validation/genomes/diversity_baseline`, which is gitignored and present
only where the baseline was run), counts the refinement stage's
`stop_reason`, and prints a Markdown row per run that stopped on
`time_limit`: evaluations reached, seconds, the time 10,000 evaluations would
take at that rate, and the file's modification date as the recording date.
"""

from __future__ import annotations

import collections
import glob
import json
import os
import sys
import time


def main() -> None:
    root = sys.argv[1] if len(sys.argv) > 1 else "tests/validation/genomes/diversity_baseline"
    reasons: collections.Counter[str] = collections.Counter()
    rows = []
    pattern = os.path.join(root, "**", "step4_improved_df_summary.json")
    for path in sorted(glob.glob(pattern, recursive=True)):
        with open(path) as fh:
            summary = json.load(fh)
        for stage in summary.get("stage_history", []):
            if stage.get("stage") != "refinement":
                continue
            reasons[stage.get("stop_reason")] += 1
            if stage.get("stop_reason") == "time_limit" and stage.get("evaluations"):
                name = os.path.relpath(os.path.dirname(path), root).replace("/sets/", " ")
                day = time.strftime("%Y-%m-%d", time.localtime(os.path.getmtime(path)))
                rate = 10_000 * stage["seconds"] / stage["evaluations"]
                rows.append(
                    f"| `{name}` | {stage['evaluations']:,} | {stage['seconds']:.1f} "
                    f"| {rate:,.0f} s | {day} |"
                )
    print(dict(reasons))
    print("| run | evaluations | seconds | 10,000 at that rate | recorded |")
    print("|---|---|---|---|---|")
    print("\n".join(rows))


if __name__ == "__main__":
    main()
