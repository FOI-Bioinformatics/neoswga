"""`design --preset` configures the whole design, or is refused.

`design` had no `--preset`, deliberately: `filter` applies a preset, and the
tier-3 bug sweep (2026-11-24) recorded that a preset "reaches step 2 only", so
on a one-shot command it would read as configuring the whole design.

Measured in one process, that is not what happens. `pipeline._initialize()`
runs `get_params` once per params file, so the reaction globals step 2 sets
from a preset are the ones steps 3 and 4 read, and the run manifest records the
preset's reaction for all three. What does reach nothing is a preset on a run
that skips step 2: the pool was filtered under params.json, and a preset given
to steps 3 and 4 alone would score and screen it under another reaction. That
case is refused, before any step runs.
"""

import json
import logging
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from neoswga.cli_unified import create_parser

_EXAMPLE_DIR = Path(__file__).resolve().parent.parent / "examples" / "plasmid_example"

# `low_temp` keeps phi29, so the example's 6-12 nt window is in range, and it
# sets DMSO and SSB, which params.json does not and GC-adaptive never does.
PRESET = "low_temp"
STEPS_IT_MUST_REACH = ("filter", "prepare-candidates", "optimize")


def _choices(command, dest):
    parser = create_parser()
    sub = next(a for a in parser._actions if a.dest == "command")
    return next(a.choices for a in sub.choices[command]._actions if a.dest == dest)


def test_design_accepts_a_preset():
    args = create_parser().parse_args(["design", "-j", "params.json", "--preset", PRESET])
    assert args.preset == PRESET


def test_design_offers_the_presets_filter_offers():
    assert list(_choices("design", "preset")) == list(_choices("filter", "preset"))


def test_design_without_a_preset_sets_none():
    args = create_parser().parse_args(["design", "-j", "params.json"])
    assert args.preset is None


@pytest.fixture
def no_steps(monkeypatch):
    """Record the steps `design` would run instead of running them."""
    from neoswga.cli import commands

    ran = []
    monkeypatch.setattr(commands, "check_kmer_counter_available", lambda *a, **k: None)
    for number in (1, 2, 3, 4):
        monkeypatch.setattr(
            commands, f"run_step{number}", lambda args, n=number: ran.append((n, args.preset))
        )
    monkeypatch.setattr(commands, "_design_step_begins", _always_begins)
    monkeypatch.setattr(commands, "_design_step_ends", lambda args: None)
    return ran


def _always_begins(args, number, name, start_step, stop_step):
    return start_step <= number <= stop_step


@pytest.mark.parametrize(
    "bounds",
    [["--start-from", "3"], ["--start-from", "4"], ["--stop-at", "1"]],
    ids=["from-3", "from-4", "stop-at-1"],
)
def test_a_preset_on_a_run_without_step_2_is_refused(no_steps, caplog, bounds):
    from neoswga.cli.commands import run_design

    args = create_parser().parse_args(
        ["design", "-j", "params.json", "--preset", PRESET, *bounds]
    )
    with caplog.at_level(logging.ERROR), pytest.raises(SystemExit) as exit_info:
        run_design(args)

    assert exit_info.value.code == 1
    assert no_steps == [], "a refused preset must stop the run before any step"
    message = caplog.text
    assert "--preset" in message and "step 2" in message
    assert "params.json" in message, "the refusal names the route that works"


def test_a_preset_on_a_run_with_step_2_is_not_refused(no_steps):
    from neoswga.cli.commands import run_design

    args = create_parser().parse_args(
        ["design", "-j", "params.json", "--preset", PRESET, "--start-from", "2"]
    )
    run_design(args)
    assert no_steps == [(2, PRESET), (3, PRESET), (4, PRESET)]


def test_a_run_without_a_preset_skipping_step_2_is_not_refused(no_steps):
    from neoswga.cli.commands import run_design

    args = create_parser().parse_args(["design", "-j", "params.json", "--start-from", "4"])
    run_design(args)
    assert no_steps == [(4, None)]


@pytest.mark.usefixtures("primed_plasmid_example")
def test_the_preset_reaches_every_step_of_one_design(tmp_path):
    workdir = tmp_path / "plasmid"
    shutil.copytree(_EXAMPLE_DIR, workdir)
    params_path = workdir / "params.json"
    params = json.loads(params_path.read_text())
    params["max_sets"] = 1  # set 0 is what the manifest describes; skip the alternatives
    params_path.write_text(json.dumps(params, indent=2))

    completed = subprocess.run(
        [
            sys.executable,
            "-m",
            "neoswga.cli_unified",
            "design",
            "-j",
            "params.json",
            "--start-from",
            "2",
            "--preset",
            PRESET,
        ],
        cwd=workdir,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr[-2000:]

    entries = json.loads((workdir / "run_manifest.json").read_text())["steps"]
    last = {entry["step"]: entry for entry in entries}
    for step in STEPS_IT_MUST_REACH:
        conditions = last[step]["effective_conditions"]
        assert conditions["dmso_percent"] == 3.0, (step, conditions)
        assert conditions["ssb"] is True, (step, conditions)
        assert conditions["mg_conc"] == 10.0, (step, conditions)


# ----------------------------------------------------------------------
# An absent flag must not beat the preset (Known Issue 8)
# ----------------------------------------------------------------------
#
# `run_step2` applies a preset key unless `getattr(args, key)` is not None, in
# which case the flag wins. `--ssb` was `store_true`, whose default is False,
# so an absent `--ssb` beat every preset that sets SSB: `filter --preset
# low_temp` recorded and ran `ssb: False`. Inside `design` the subparser has no
# `--ssb`, so the same preset ran with SSB on -- one preset, two reactions.


def _preset_names():
    from neoswga.cli._common import PRESET_NAMES

    return list(PRESET_NAMES)


@pytest.mark.parametrize("command", ["filter", "design"])
@pytest.mark.parametrize("preset", _preset_names())
def test_no_absent_flag_carries_a_value_for_a_preset_key(command, preset):
    from neoswga.cli._common import load_preset_conditions

    args = create_parser().parse_args([command, "-j", "params.json", "--preset", preset])
    beaten = {
        key: getattr(args, key)
        for key in load_preset_conditions(preset)
        if getattr(args, key, None) is not None
    }
    assert beaten == {}, f"absent flags would override preset {preset!r}: {beaten}"


def test_an_explicit_ssb_flag_is_still_read():
    args = create_parser().parse_args(["filter", "-j", "params.json", "--ssb"])
    assert args.ssb is True


@pytest.mark.usefixtures("primed_plasmid_example")
def test_filter_runs_the_presets_ssb(tmp_path):
    workdir = tmp_path / "plasmid"
    shutil.copytree(_EXAMPLE_DIR, workdir)

    completed = subprocess.run(
        [sys.executable, "-m", "neoswga.cli_unified", "filter", "-j", "params.json",
         "--preset", PRESET],
        cwd=workdir,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr[-2000:]

    entries = json.loads((workdir / "run_manifest.json").read_text())["steps"]
    conditions = [e for e in entries if e["step"] == "filter"][-1]["effective_conditions"]
    assert conditions["ssb"] is True, conditions
    assert conditions["dmso_percent"] == 3.0, conditions
