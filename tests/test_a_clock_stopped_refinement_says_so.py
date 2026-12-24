"""A swap refinement that stops on its clock says so.

Swap refinement is bounded by `swap_max_evaluations` (10,000) and by
`swap_max_seconds` (10 s). When the clock stops it first, the delivered panel
depends on how many evaluations this machine managed in that time: a faster or
slower machine, or a busier one, can deliver a different panel from the same
input. 14 of the 45 recorded diversity-baseline runs stopped this way, the
two-host D3 runs after only 251-532 evaluations
(`docs/validation/2026-12-24-a-clock-stopped-refinement-says-so.md`).

The bound itself is unchanged; whether the count alone should decide is open.
The stop used to be visible only as `stop_reason: time_limit` in the summary's
stage history. It is now a warning at the point it happens, naming the key
that lifts it.
"""

from __future__ import annotations

import logging

from neoswga.core.swap_refinement import refine_by_swaps

LOGGER = "neoswga.core.swap_refinement"


class _NoDimers:
    def dimerises(self, primer, others):
        return False


def _run(**kwargs):
    bins = {"A": {0, 1}, "B": {1, 2}, "C": {2, 3}, "D": {4}}
    return refine_by_swaps(
        ("A", "B"), list(bins), bins, {b: 10 for b in range(5)}, _NoDimers(), **kwargs
    )


def _warnings(caplog):
    return [r.getMessage() for r in caplog.records if r.name == LOGGER and r.levelno >= 30]


def test_a_stop_on_the_clock_is_a_warning_naming_the_key(caplog):
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        result = _run(max_seconds=0, max_evaluations=10_000)

    assert result.stop_reason == "time_limit"
    (message,) = _warnings(caplog)
    assert "swap_max_seconds" in message
    assert "0 of 10,000 evaluations" in message
    assert "machine" in message


def test_a_stop_on_the_evaluation_count_is_not_a_warning(caplog):
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        result = _run(max_seconds=60, max_evaluations=1)

    assert result.stop_reason == "evaluation_limit"
    assert _warnings(caplog) == []


def test_a_search_that_converges_is_not_a_warning(caplog):
    with caplog.at_level(logging.WARNING, logger=LOGGER):
        result = _run(max_seconds=60, max_evaluations=10_000)

    assert result.stop_reason == "local_optimum"
    assert _warnings(caplog) == []
