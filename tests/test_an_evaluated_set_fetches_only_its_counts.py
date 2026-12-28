"""Commands that weigh one primer set fetch that set's counts, not whole tables.

Known Issue 3, the callers `optimize` did not cover. `optimize` and `plan-pool`
reach the occupancy path through `run_panel_search`, which fetches its pool's
background counts since 2026-12-24. Two commands weigh a set without it:

- `evaluate-set`, twice: the pooled occupancy selectivity
  (`cli.evaluate._occupancy_selectivity`) and each reference's weighted load
  (`PanelSources.weighted_load`);
- `optimize-conditions` with a set and a background, through
  `condition_sweep.sweep_conditions`, which weighs the same set at every grid
  point.

Each loaded the whole table of every prefix it read. On wMel/*Drosophila* that
was 3.5-3.8 s and an 8.3 million-entry dict for a six-primer set, nearly the
whole run. The fix fetches the set's forms first. These tests pin that the
answers do not change and that no whole table is read.
"""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from neoswga.core import mismatch_counts as mc
from neoswga.core.mismatch_counts import canonical_kmer
from neoswga.core.reaction_conditions import ReactionConditions

K = 8
_WHOLE_TABLE = mc.load_kmer_counts  # the cached loader, kept for cache_clear


def _genome_table(path_prefix: Path, seed: int, length: int = 20_000) -> str:
    rng = random.Random(seed)
    genome = "".join(rng.choice("ACGT") for _ in range(length))
    counts: dict[str, int] = {}
    for i in range(len(genome) - K + 1):
        form = canonical_kmer(genome[i : i + K])
        counts[form] = counts.get(form, 0) + 1
    with open(f"{path_prefix}_{K}mer_all.txt", "w") as fh:
        for form, count in sorted(counts.items()):
            fh.write(f"{form} {count}\n")
    return str(path_prefix)


def _primers(seed: int, n: int) -> list[str]:
    rng = random.Random(seed)
    return ["".join(rng.choice("ACGT") for _ in range(K)) for _ in range(n)]


def _reset():
    mc.forget_pool_counts()
    _WHOLE_TABLE.cache_clear()


@pytest.fixture
def tables(tmp_path):
    _reset()
    yield _genome_table(tmp_path / "target", 1), _genome_table(tmp_path / "host", 2)
    _reset()


@pytest.fixture
def whole_table_reads(monkeypatch):
    reads = []

    def recording(prefix, k):
        reads.append((prefix, k))
        return _WHOLE_TABLE(prefix, k)

    monkeypatch.setattr(mc, "load_kmer_counts", recording)
    return reads


def _from_whole_tables(monkeypatch, compute):
    """``compute()`` with no fetch, so every count comes from a whole table."""
    _reset()
    with monkeypatch.context() as patch:
        patch.setattr(mc, "prefetch_pool_counts", lambda *args, **kwargs: None)
        expected = compute()
    _reset()
    return expected


def test_the_condition_sweep_reads_no_whole_table(tables, whole_table_reads, monkeypatch):
    from neoswga.core.condition_sweep import sweep_conditions

    fg, bg = tables
    primers = _primers(3, 6)

    def sweep():
        return sweep_conditions(primers, [fg], [bg], temperatures=[30.0, 35.0])

    expected = _from_whole_tables(monkeypatch, sweep)
    assert whole_table_reads, "the baseline must read whole tables to be one"
    whole_table_reads.clear()

    assert sweep() == expected
    assert whole_table_reads == []


def test_the_evaluate_set_occupancy_selectivity_reads_no_whole_table(
    tables, whole_table_reads, monkeypatch
):
    from neoswga.cli.evaluate import _occupancy_selectivity

    fg, bg = tables
    primers = _primers(4, 6)
    conditions = ReactionConditions(temp=30.0, polymerase="phi29")

    def selectivity():
        return _occupancy_selectivity(primers, [fg], [bg], conditions)

    expected = _from_whole_tables(monkeypatch, selectivity)
    assert expected is not None
    whole_table_reads.clear()

    assert selectivity() == expected
    assert whole_table_reads == []


@pytest.mark.parametrize("max_mismatches", [0, 1, 2])
def test_a_reference_weighted_load_reads_no_whole_table(
    tables, whole_table_reads, monkeypatch, max_mismatches
):
    from neoswga.core.reference_panel_evaluation import PanelSources

    _, bg = tables
    primers = _primers(5, 6)
    conditions = ReactionConditions(temp=30.0, polymerase="phi29")

    def load():
        return PanelSources().weighted_load(primers, bg, conditions, max_mismatches)

    expected = _from_whole_tables(monkeypatch, load)
    whole_table_reads.clear()

    assert load() == expected
    assert whole_table_reads == []


def test_a_missing_table_still_raises_where_it_did(tmp_path):
    """The fetch skips a table that is not there; the lookup still refuses."""
    from neoswga.cli.evaluate import _occupancy_selectivity

    _reset()
    missing = str(tmp_path / "absent")
    conditions = ReactionConditions(temp=30.0, polymerase="phi29")

    # `_occupancy_selectivity` turns the error into None, its documented
    # answer for a design with no count files.
    assert _occupancy_selectivity(_primers(6, 3), [missing], [missing], conditions) is None
    _reset()


# ----------------------------------------------------------------------
# improve-set: many panels, one fetch per reference
# ----------------------------------------------------------------------

IMPROVE_K = 12


def _sequence(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _plant(sequence: str, primer: str, offsets) -> str:
    seq = list(sequence)
    for offset in offsets:
        seq[offset : offset + len(primer)] = list(primer)
    return "".join(seq)


def _reference(tmp_path: Path, name: str, sequence: str, role: str):
    """A reference given by FASTA with a text k-mer table beside it."""
    from neoswga.core.reference_panel_evaluation import ReferenceSpec

    fasta = tmp_path / f"{name}.fasta"
    fasta.write_text(f">{name}\n{sequence}\n")
    counts: dict[str, int] = {}
    for i in range(len(sequence) - IMPROVE_K + 1):
        form = canonical_kmer(sequence[i : i + IMPROVE_K])
        counts[form] = counts.get(form, 0) + 1
    prefix = tmp_path / name
    with open(f"{prefix}_{IMPROVE_K}mer_all.txt", "w") as fh:
        for form, count in sorted(counts.items()):
            fh.write(f"{form} {count}\n")
    return ReferenceSpec(prefix=str(prefix), genome=str(fasta), length=len(sequence), role=role)


@pytest.fixture
def improvement_case(tmp_path):
    """Two targets and a host; candidates that fill a hole on either target."""
    from neoswga.core.reference_panel_evaluation import ROLE_HOST, ROLE_TARGET

    _reset()
    in_set, fills_b, helps_a, also_b = (_sequence(IMPROVE_K, 10_000 + s) for s in (1, 2, 3, 4))
    a = _plant(_sequence(20_000, 101), in_set, range(200, 10_000, 400))
    a = _plant(a, helps_a, range(10_200, 19_800, 400))
    b = _plant(_sequence(20_000, 202), in_set, range(200, 5_000, 400))
    b = _plant(b, fills_b, range(5_200, 8_000, 400))
    b = _plant(b, also_b, range(8_200, 12_000, 400))
    host = _plant(_sequence(30_000, 303), in_set, (1_000, 7_000))
    specs = [
        _reference(tmp_path, "target_a", a, ROLE_TARGET),
        _reference(tmp_path, "target_b", b, ROLE_TARGET),
        _reference(tmp_path, "host", host, ROLE_HOST),
    ]
    yield specs, [in_set], [helps_a, fills_b, also_b]
    _reset()


def test_improve_set_fetches_each_reference_once(improvement_case, whole_table_reads, monkeypatch):
    """`full` runs on the set and on each proposal it finishes; none fetches again."""
    from neoswga.core import kmer_tables
    from neoswga.core.set_improvement import ImprovementSettings, improve_set

    specs, panel, pool = improvement_case
    conditions = ReactionConditions(temp=30.0, polymerase="phi29")
    settings = ImprovementSettings(extension=500, max_dimer_bp=7, min_tm=-100.0, max_tm=200.0)

    def improve():
        return improve_set(panel, specs, conditions, settings, pool)

    expected = _from_whole_tables(monkeypatch, improve)
    whole_table_reads.clear()

    fetches: list[str] = []
    real_prefetch, real_counts_for = mc.prefetch_pool_counts, kmer_tables.counts_for
    inside = []

    def prefetch(*args, **kwargs):
        inside.append(True)
        try:
            return real_prefetch(*args, **kwargs)
        finally:
            inside.pop()

    def counts_for(prefix, k, kmers, *args, **kwargs):
        if inside:
            fetches.append(prefix)
        return real_counts_for(prefix, k, kmers, *args, **kwargs)

    monkeypatch.setattr(mc, "prefetch_pool_counts", prefetch)
    monkeypatch.setattr(kmer_tables, "counts_for", counts_for)

    report = improve()

    assert report == expected
    assert whole_table_reads == []
    # The premise: weighted loads were measured, and more than one panel
    # was fully evaluated, or one fetch per reference would be trivial.
    assert all(r.weighted_load.value is not None for r in report.current.references)
    assert sum(len(s.proposals) for s in report.sections) >= 1
    assert sorted(fetches) == sorted(s.prefix for s in specs)
