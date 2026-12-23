"""`union_coverage` counts covered bases from merged intervals, not a bitmap.

It marked every span into a boolean array the length of the sequence and summed
it. Against a 144 Mb host that is a 144 MB allocation and a 28 ms sum per call;
one default `optimize` on wMel against *Drosophila* made about 200 such calls,
and the sums were 8.4 s of a 43.5 s profile (2026-12-23).

The answer must not move: every coverage figure in this repository was produced
by the bitmap. The reference below is that implementation, kept verbatim, and
the new one is compared against it for exact float equality, including spans
that wrap, overhang both ends, or fall outside the sequence.
"""

import tracemalloc

import numpy as np
from hypothesis import given, settings
from hypothesis import strategies as st

from neoswga.core.coverage import mark_span, site_spans, union_coverage


def _bitmap_union_coverage(positions, total_length, reach, circular, *, reverse=(), geometry):
    """The implementation before 2026-12-23, as the reference."""
    forward = list(positions or ())
    backward = list(reverse or ())
    if not forward and not backward:
        return 0.0
    if total_length == 0:
        return 0.0
    width = 2 * reach if geometry == "symmetric" else reach
    if circular and width >= total_length:
        return 1.0
    occupied = np.zeros(total_length, dtype=bool)
    for low, high in site_spans(forward, backward, reach, geometry):
        mark_span(occupied, low, high, total_length, circular)
    return float(occupied.sum()) / total_length


@st.composite
def _cases(draw):
    total_length = draw(st.integers(min_value=0, max_value=5000))
    span = max(total_length, 1)
    # Out-of-range sites included on purpose: equality must not depend on the
    # caller having clipped them.
    site = st.integers(min_value=-span, max_value=2 * span)
    positions = draw(st.lists(site, max_size=40))
    reverse = draw(st.lists(site, max_size=40))
    reach = draw(st.integers(min_value=0, max_value=6000))
    circular = draw(st.booleans())
    geometry = draw(st.sampled_from(["symmetric", "directional"]))
    return positions, total_length, reach, circular, reverse, geometry


@settings(max_examples=3000, deadline=None)
@given(_cases())
def test_the_interval_count_equals_the_bitmap(case):
    positions, total_length, reach, circular, reverse, geometry = case
    expected = _bitmap_union_coverage(
        positions, total_length, reach, circular, reverse=reverse, geometry=geometry
    )
    got = union_coverage(
        positions, total_length, reach, circular, reverse=reverse, geometry=geometry
    )
    assert got == expected


def test_a_realistic_panel_matches_exactly():
    rng = np.random.default_rng(7)
    length = 1_267_782
    for circular in (False, True):
        for geometry in ("symmetric", "directional"):
            fwd = rng.integers(0, length, size=900).tolist()
            rev = rng.integers(0, length, size=900).tolist()
            assert union_coverage(
                fwd, length, 3000, circular, reverse=rev, geometry=geometry
            ) == _bitmap_union_coverage(fwd, length, 3000, circular, reverse=rev, geometry=geometry)


def test_a_host_length_sequence_is_not_materialised():
    """No allocation the length of the sequence: 144 Mb must cost kilobytes."""
    length = 143_726_002
    positions = list(range(1_000, length, 400_000))
    tracemalloc.start()
    try:
        union_coverage(positions, length, 3000, False)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert peak < 5_000_000, f"peak {peak:,} bytes"
