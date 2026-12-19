"""`optimize --polymerase` either configures the whole step or is refused.

The flag reached the coverage reach and `--auto-size`, while step 4 built its
reaction conditions -- the Tm model and the dimer screen at the reaction
temperature -- from params.json. `optimize --polymerase bst` on a phi29 params
file therefore scored coverage for bst and screened Tm and dimers for phi29,
with no warning (recorded as "not done" in
docs/validation/2026-11-24-tier3-bug-sweep.md).

Applying the flag to step 4 alone cannot make that consistent: the candidate
pool was filtered for an enzyme, and retuning to another moves the Tm window
and primer length range away from what `filter` used. So the flag is compared
with the enzyme the pool was filtered for -- the recorded `filter` step, else
params.json. A different enzyme is refused, naming the route that works. The
same enzyme is applied through `apply_polymerase_choice`, as `filter` applies
it, so step 4's reaction conditions follow it.
"""

from __future__ import annotations

import json

import pytest

import neoswga.core.pipeline as core_pipeline
from neoswga.core import parameter
from neoswga.core.exceptions import InvalidDesignRequest


class _Args:
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    def __getattr__(self, name):
        return None


@pytest.fixture
def configured(tmp_path, monkeypatch):
    """`parameter` as `get_params` leaves it for a phi29 params.json."""
    snapshot = dict(vars(parameter))
    monkeypatch.setattr(core_pipeline, "_initialize", lambda: None)
    parameter.data_dir = str(tmp_path)
    parameter.polymerase = "phi29"
    parameter.polymerase_derived_fields = set(parameter.POLYMERASE_DERIVED_FIELDS)
    for name, value in parameter.polymerase_defaults("phi29").items():
        setattr(parameter, name, value)

    def record_filter(polymerase):
        (tmp_path / "run_manifest.json").write_text(
            json.dumps(
                {"steps": [{"step": "filter", "effective_conditions": {"polymerase": polymerase}}]}
            )
        )

    yield record_filter
    current = vars(parameter)
    for key in [k for k in current if k not in snapshot]:
        del current[key]
    current.update(snapshot)


def _settle(args):
    from neoswga.cli._params_preread import settle_optimize_polymerase

    return settle_optimize_polymerase(parameter, args)


def _step4_conditions():
    from neoswga.core.reaction_conditions import build_reaction_conditions

    return build_reaction_conditions()


def test_the_flag_matching_the_filtered_pool_reaches_step4_conditions(configured):
    """`filter --polymerase bst` then `optimize --polymerase bst`, params.json phi29."""
    configured("bst")

    _settle(_Args(polymerase="bst"))

    conditions = _step4_conditions()
    assert conditions.polymerase == "bst"
    assert conditions.temp == parameter.default_reaction_temp("bst")


@pytest.mark.parametrize("recorded", ["phi29", None])
def test_a_flag_that_differs_from_the_filtered_pool_is_refused(configured, recorded):
    if recorded:
        configured(recorded)

    with pytest.raises(InvalidDesignRequest) as excinfo:
        _settle(_Args(polymerase="bst"))

    message = str(excinfo.value)
    assert "phi29" in message and "bst" in message
    assert "filter" in message, "the refusal must name the step to re-run"


def test_the_same_enzyme_as_the_pool_changes_nothing(configured):
    configured("phi29")
    before = {name: getattr(parameter, name) for name in parameter.POLYMERASE_DERIVED_FIELDS}

    _settle(_Args(polymerase="phi29"))

    assert {
        name: getattr(parameter, name) for name in parameter.POLYMERASE_DERIVED_FIELDS
    } == before


def test_no_flag_does_nothing(configured, monkeypatch):
    def fail():
        raise AssertionError("no flag must not initialise anything")

    monkeypatch.setattr(core_pipeline, "_initialize", fail)

    _settle(_Args())

    assert _step4_conditions().polymerase == "phi29"


def test_the_optimize_handler_settles_the_flag(configured, monkeypatch):
    """The path, not just the helper: `run_step4` refuses before any search."""
    from neoswga.cli import pipeline as cli_pipeline

    configured("phi29")
    reached = []
    monkeypatch.setattr(
        "neoswga.core.unified_optimizer.optimize_step4",
        lambda *a, **kw: reached.append(True) or ([], [], None),
    )

    with pytest.raises(InvalidDesignRequest):
        cli_pipeline.run_step4(
            _Args(polymerase="bst", json_file=None, quiet=True, use_position_cache=True)
        )
    assert reached == [], "the search ran before the conflict was refused"
