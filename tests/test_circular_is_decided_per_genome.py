"""A position cache scans each genome under that genome's own geometry.

`PositionCache` took one `circular` flag for every prefix, while a design has
two: `fg_circular` (default True) and `bg_circular` (default False). And
`design_position_cache` -- what `expand-primers`, `analyze-coverage` and BED
export build -- passed none at all, so a circular target was scanned as a
linear one and a binding site across its origin was reported as absent.
Recorded as not done in docs/validation/2026-11-24-tier3-bug-sweep.md.

The fixture plants one primer across the origin of a sequence and nowhere
else, so it has exactly one site on a circular molecule and none on a linear
one. The same sequence is written twice, so only the geometry differs.
"""

from __future__ import annotations

import json
import random

import pytest

from neoswga.core.position_cache import PositionCache

PRIMER = "GACTTCAGGTCA"


def _across_the_origin(tmp_path, name):
    """A sequence whose only occurrence of PRIMER spans the end and the start."""
    rng = random.Random(11)
    body = "".join(rng.choice("ACGT") for _ in range(3_000))
    sequence = PRIMER[5:] + body + PRIMER[:5]
    assert PRIMER not in sequence and PRIMER not in sequence + sequence[:0]
    path = tmp_path / f"{name}.fasta"
    path.write_text(
        f">{name}\n" + "\n".join(sequence[i : i + 70] for i in range(0, len(sequence), 70)) + "\n"
    )
    return str(path)


def _sites(cache, prefix):
    return len(cache.get_positions(prefix, PRIMER))


def test_each_prefix_is_scanned_under_its_own_geometry(tmp_path):
    genomes = [_across_the_origin(tmp_path, "target"), _across_the_origin(tmp_path, "host")]
    prefixes = [str(tmp_path / "target"), str(tmp_path / "host")]

    cache = PositionCache(
        prefixes, [PRIMER], genome_paths=genomes, circular=[True, False], on_missing="scan"
    )

    assert _sites(cache, prefixes[0]) == 1, "the circular target lost its site across the origin"
    assert _sites(cache, prefixes[1]) == 0, "the linear host gained a site across its ends"


def test_one_flag_still_means_every_prefix(tmp_path):
    genomes = [_across_the_origin(tmp_path, "a"), _across_the_origin(tmp_path, "b")]
    prefixes = [str(tmp_path / "a"), str(tmp_path / "b")]

    cache = PositionCache(
        prefixes, [PRIMER], genome_paths=genomes, circular=True, on_missing="scan"
    )

    assert [_sites(cache, p) for p in prefixes] == [1, 1]


def test_a_flag_list_that_does_not_align_is_refused(tmp_path):
    with pytest.raises(ValueError, match="circular"):
        PositionCache([str(tmp_path / "a"), str(tmp_path / "b")], [PRIMER], circular=[True])


class _Run:
    def __init__(self, fg_prefixes, bg_prefixes, fg_genomes, bg_genomes, fg_circular, bg_circular):
        self.fg_prefixes, self.bg_prefixes = fg_prefixes, bg_prefixes
        self.fg_genomes, self.bg_genomes = fg_genomes, bg_genomes
        self.fg_circular, self.bg_circular = fg_circular, bg_circular


def test_the_design_cache_takes_each_genomes_geometry_from_the_run(tmp_path):
    """The path `expand-primers` and `analyze-coverage` build their cache on."""
    from neoswga.cli._common import design_circular, design_genomes, design_position_cache

    run = _Run(
        [str(tmp_path / "target")],
        [str(tmp_path / "host")],
        [_across_the_origin(tmp_path, "target")],
        [_across_the_origin(tmp_path, "host")],
        fg_circular=True,
        bg_circular=False,
    )
    prefixes = run.fg_prefixes + run.bg_prefixes

    cache = design_position_cache(prefixes, [PRIMER], design_genomes(run), design_circular(run))

    assert _sites(cache, prefixes[0]) == 1
    assert _sites(cache, prefixes[1]) == 0


@pytest.mark.parametrize("configured, expected", [({}, 1), ({"fg_circular": False}, 0)])
def test_bed_export_reads_the_targets_geometry(tmp_path, configured, expected):
    """`fg_circular` defaults to True in `get_params`, so an absent key is circular."""
    from neoswga.cli.report import _load_primer_positions

    params = {
        "fg_prefixes": [str(tmp_path / "target")],
        "fg_genomes": [_across_the_origin(tmp_path, "target")],
        **configured,
    }
    params_file = tmp_path / "params.json"
    params_file.write_text(json.dumps(params))

    positions = _load_primer_positions(str(tmp_path), [PRIMER], str(params_file))

    assert len(positions[PRIMER]) == expected
