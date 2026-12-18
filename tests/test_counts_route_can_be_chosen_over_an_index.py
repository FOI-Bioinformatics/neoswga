"""A caller can ask for the counts route on a reference that has an index.

Defect 2 of 2026-10-02. `evaluate_reference_panel` uses the positions route
whenever a position index exists for the prefix, and `scan=False` only forbids
scanning the FASTA, so a reference with an index could not be measured through
`kmer_tables.counts_for` at all. An agreement check that set `scan=False` to
compare the two routes therefore compared positions with positions and agreed
with itself.

The fixture makes the two routes give different answers on purpose. The index
records ONE site and the genome holds TWO, so a site count says which route
answered without relying on the `source` label alone.
"""

from __future__ import annotations

import random

import pytest

from neoswga.core import position_index
from neoswga.core.reference_panel_evaluation import (
    ROLE_TARGET,
    ReferenceSpec,
    evaluate_reference_panel,
)

K = 12
PRIMER = "GACTTCAGGTCA"


def _genome(tmp_path):
    rng = random.Random(7)
    sequence = list("".join(rng.choice("ACGT") for _ in range(5_000)))
    for offset in (100, 2_500):
        sequence[offset : offset + K] = list(PRIMER)
    sequence = "".join(sequence)
    path = tmp_path / "target.fasta"
    path.write_text(">t\n" + "\n".join(sequence[i : i + 70] for i in range(0, 5_000, 70)) + "\n")
    return str(path), sequence


def _indexed_reference(tmp_path, **spec_kwargs):
    genome, sequence = _genome(tmp_path)
    prefix = str(tmp_path / "target")
    # One site where the genome has two, so the routes disagree measurably.
    position_index.write_entries(
        position_index.index_path(prefix, K), {PRIMER: [100]}, record_starts=[0]
    )
    return ReferenceSpec(
        prefix=prefix,
        genome=genome,
        length=len(sequence),
        role=ROLE_TARGET,
        scan=False,
        **spec_kwargs,
    )


def test_an_indexed_reference_can_be_measured_by_counts(tmp_path):
    spec = _indexed_reference(tmp_path, route="counts")
    record = evaluate_reference_panel([PRIMER], [spec]).targets[0]

    assert record.source == "counts"
    assert record.status == "measured"
    assert record.sites.value == 2, "the counts route reads the genome, not the index"
    assert record.coverage.value is None, "counts carry no positions, so no coverage"


def test_by_default_the_index_still_answers(tmp_path):
    """The control: the same reference without the route asked for.

    Using the index when scanning is not allowed is deliberate -- reading an
    index holds no genome in memory, and it is the only route that yields
    coverage -- so the default is unchanged.
    """
    spec = _indexed_reference(tmp_path)
    record = evaluate_reference_panel([PRIMER], [spec]).targets[0]

    assert record.source == "positions"
    assert record.sites.value == 1
    assert record.coverage.value is not None


def test_counts_are_used_even_when_scanning_is_allowed(tmp_path):
    """`route` decides the route; `scan` only decides whether a FASTA may be read
    for positions, and the counts route never reads one for positions."""
    genome, sequence = _genome(tmp_path)
    spec = ReferenceSpec(
        prefix=str(tmp_path / "scanned"),
        genome=genome,
        length=len(sequence),
        role=ROLE_TARGET,
        scan=True,
        route="counts",
    )
    record = evaluate_reference_panel([PRIMER], [spec]).targets[0]

    assert record.source == "counts"
    assert record.sites.value == 2


def test_an_unknown_route_is_refused():
    with pytest.raises(ValueError, match="route"):
        ReferenceSpec(prefix="p", genome=None, length=10, role=ROLE_TARGET, route="index")
