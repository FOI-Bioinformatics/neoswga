"""Stage 2 prices a removal on the bins the REMAINING primers cover.

`HybridOptimizer._network_refine` drops one primer at a time. The cost of a
removal is the number of bins only that primer covers, read from a per-bin
count. The count is keyed on the bin's coordinates (`_bin_key`), and the
decrement after a removal used the region object instead: it created a key the
count did not hold and deleted it again, so no count ever went down. After the
first removal every primer was priced on the opening panel, and a primer whose
only partner had just been removed still looked free to drop.

Audit finding O1, docs/validation/2026-12-29-chemistry-and-optimisation-audit.md.
"""

import h5py
import numpy as np
import pytest

from neoswga.core import stage2_connectivity
from neoswga.core.hybrid_optimizer import HybridOptimizer
from neoswga.core.position_cache import PositionCache

GENOME_LENGTH = 200_000

# Two pairs. Within each pair both primers bind the same two sites, so either
# one alone covers that region and the other is redundant. Reducing four to two
# should keep one from each pair.
REGION_X = [10_000, 14_000]
REGION_Y = [150_000, 154_000]
PRIMERS = {
    "AAAACCCCGG": REGION_X,
    "AAAAGGGGCC": REGION_X,
    "ACACACGTGT": REGION_Y,
    "AGAGAGTCTC": REGION_Y,
}


@pytest.fixture
def optimizer(tmp_path):
    prefix = str(tmp_path / "t")
    with h5py.File(f"{prefix}_10mer_positions.h5", "w") as handle:
        for primer, sites in PRIMERS.items():
            handle.create_dataset(primer, data=np.array(sites, dtype=np.int64))
    cache = PositionCache([prefix], list(PRIMERS))
    return HybridOptimizer(
        position_cache=cache,
        fg_prefixes=[prefix],
        fg_seq_lengths=[GENOME_LENGTH],
        bin_size=1_000,
        coverage_reach=3_000,
    )


@pytest.fixture
def network_axis_neutral(monkeypatch):
    """Every subgraph scores the same, so the coverage cost alone decides."""
    monkeypatch.setattr(
        stage2_connectivity.InducedSubgraphSpectra,
        "measure",
        lambda self, nodes: (0.0, 0),
    )


def test_reduction_keeps_one_primer_per_region(optimizer, network_axis_neutral):
    kept = optimizer._network_refine(
        list(PRIMERS), target_count=2, verbose=False, coverage_floor_set=None
    )

    in_x = [p for p in kept if PRIMERS[p] is REGION_X]
    in_y = [p for p in kept if PRIMERS[p] is REGION_Y]
    assert len(in_x) == 1 and len(in_y) == 1, kept


def test_reduction_loses_no_binned_coverage(optimizer, network_axis_neutral):
    everything = optimizer._calculate_coverage(list(PRIMERS))
    kept = optimizer._network_refine(
        list(PRIMERS), target_count=2, verbose=False, coverage_floor_set=None
    )

    assert optimizer._calculate_coverage(kept) == pytest.approx(everything)
