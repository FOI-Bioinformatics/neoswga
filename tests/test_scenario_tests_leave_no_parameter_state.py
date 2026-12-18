"""The polymerase scenario tests must not leave `parameter` pointing at their tmpdir.

`tests/integration/test_polymerase_scenarios_e2e.py` runs the real step-2 path,
which sets `parameter.data_dir` (and the pipeline module's prefixes) to a
temporary directory its fixture then deletes. Nothing restored them, so
`tests/test_ensemble_survives_minimize_primers.py`, run after it, wrote its
validation report into the deleted directory and failed with
`FileNotFoundError` -- while passing alone. CI's default order happened to put
the two the other way round, which is why it stayed hidden
(defect 4 of 2026-10-02, still present on 2026-12-18).

The test runs the two files in the failing order in a child process, because
the defect IS the order.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import plasmid_example_ready

REPO = Path(__file__).resolve().parent.parent
LEAKER = "tests/integration/test_polymerase_scenarios_e2e.py"
VICTIM = "tests/test_ensemble_survives_minimize_primers.py"


@pytest.mark.integration
def test_the_victim_passes_after_the_scenario_tests():
    if not plasmid_example_ready():
        pytest.skip("examples/plasmid_example not primed, so the scenario tests skip")

    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-p",
            "no:randomly",
            "-p",
            "no:xdist",
            "-p",
            "no:cacheprovider",
            "-q",
            "-rs",
            LEAKER,
            VICTIM,
        ],
        cwd=REPO,
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        timeout=600,
    )
    output = completed.stdout + completed.stderr
    # A skipped scenario test sets nothing, so a pass would prove nothing.
    assert "SKIPPED" not in output, output[-3000:]
    assert completed.returncode == 0, output[-3000:]
