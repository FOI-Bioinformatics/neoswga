"""The occupancy path reads the counts its pool needs, not the whole table.

Known Issue 3. `mismatch_counts.load_kmer_counts` materialised every k-mer of
a table as a dict so the occupancy-weighted site load could look up a primer's
exact match and its mismatch neighbours. A design reads about 0.2% of that
(`docs/validation/2026-11-02-what-a-design-reads-of-a-background-table.md`).
On the wMel/*Drosophila* default run it was an 8.3 million-entry dict, about
4 s to build and most of a gigabyte.

`prefetch_pool_counts` asks the table once per (prefix, k), in one batched
`kmer_tables.counts_for`, for every canonical form the pool can need: each
candidate's own form and its neighbours up to `max_mismatches`. `site_counts`
then serves those. Two properties make that safe, and both are pinned here:

- **It is exact.** Every load computed from the fetched counts equals the
  load computed from the whole table.
- **An unfetched form is never zero.** `counts_for` answers 0 for a form the
  table does not hold, which is a measurement; a form nobody asked for is not.
  A lookup outside the fetched set loads the whole table, which is what every
  lookup did before, so a primer outside the pool costs time and not accuracy.
"""

from __future__ import annotations

import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from neoswga.core import mismatch_counts as mc
from neoswga.core.mismatch_counts import (
    canonical_kmer,
    mismatch_class_counts,
    prefetch_pool_counts,
)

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


@pytest.fixture
def tables(tmp_path):
    mc.forget_pool_counts()
    _WHOLE_TABLE.cache_clear()
    prefixes = [_genome_table(tmp_path / "host_a", 1), _genome_table(tmp_path / "host_b", 2)]
    yield prefixes
    mc.forget_pool_counts()
    _WHOLE_TABLE.cache_clear()


@pytest.fixture
def whole_table_reads(monkeypatch):
    reads = []
    real = mc.load_kmer_counts

    def recording(prefix, k):
        reads.append((prefix, k))
        return real(prefix, k)

    monkeypatch.setattr(mc, "load_kmer_counts", recording)
    return reads


def _expected(primers, prefixes, max_mismatches):
    mc.forget_pool_counts()
    _WHOLE_TABLE.cache_clear()
    out = {p: mismatch_class_counts(p, prefixes, max_mismatches) for p in primers}
    _WHOLE_TABLE.cache_clear()
    return out


@pytest.mark.parametrize("max_mismatches", [0, 1, 2])
def test_counts_from_the_fetched_pool_equal_the_whole_table(
    tables, whole_table_reads, max_mismatches
):
    pool = _primers(3, 40)
    expected = _expected(pool, tables, max_mismatches)
    whole_table_reads.clear()

    prefetch_pool_counts(tables, pool, max_mismatches)
    got = {p: mismatch_class_counts(p, tables, max_mismatches) for p in pool}

    assert got == expected
    assert whole_table_reads == []


def test_a_primer_outside_the_pool_is_counted_from_the_whole_table(tables, whole_table_reads):
    pool, outsider = _primers(4, 20), _primers(5, 1)[0]
    expected = _expected([outsider], tables, 1)[outsider]
    whole_table_reads.clear()

    prefetch_pool_counts(tables, pool, 1)
    got = mismatch_class_counts(outsider, tables, 1)

    assert got == expected
    assert sorted(whole_table_reads) == sorted((p, K) for p in tables)


def test_a_deeper_lookup_than_was_fetched_is_counted_from_the_whole_table(tables):
    pool = _primers(6, 10)
    expected = _expected(pool, tables, 2)

    prefetch_pool_counts(tables, pool, 1)
    got = {p: mismatch_class_counts(p, tables, 2) for p in pool}

    assert got == expected


def test_the_position_dependent_load_is_unchanged_by_the_fetch(tables, whole_table_reads):
    from neoswga.core.mismatch_model import position_dependent_site_load
    from neoswga.core.reaction_conditions import ReactionConditions

    conditions = ReactionConditions(temp=30.0, na_conc=50.0)
    pool = _primers(7, 15)
    _WHOLE_TABLE.cache_clear()
    expected = position_dependent_site_load(pool, tables, conditions, 1)
    _WHOLE_TABLE.cache_clear()
    whole_table_reads.clear()

    prefetch_pool_counts(tables, pool, 1)
    got = position_dependent_site_load(pool, tables, conditions, 1)

    assert got == expected
    assert whole_table_reads == []


def test_a_missing_table_is_left_for_the_lookup_to_refuse(tables, tmp_path):
    missing = str(tmp_path / "never_counted")
    pool = _primers(8, 5)

    prefetch_pool_counts(tables + [missing], pool, 1)

    with pytest.raises(FileNotFoundError):
        mismatch_class_counts(pool[0], tables + [missing], 1)


def test_the_fetched_counts_are_a_small_part_of_the_table(tables):
    pool = _primers(9, 10)
    prefetch_pool_counts(tables, pool, 1)

    held = mc.pool_counts_held()
    whole = sum(len(mc.load_kmer_counts(p, K)) for p in tables)
    assert 0 < held <= 2 * 10 * (1 + 3 * K)
    assert held < whole


# ----------------------------------------------------------------------
# End to end: `optimize` fetches for its pool
# ----------------------------------------------------------------------

_DRIVER = """
import json, sys
from neoswga.core import mismatch_counts as mc
reads = []
real = mc.load_kmer_counts
def recording(prefix, k):
    reads.append([prefix, k])
    return real(prefix, k)
mc.load_kmer_counts = recording
if sys.argv[1] == "without-fetch":
    mc.prefetch_pool_counts = lambda *a, **k: None
sys.argv = ["neoswga", "optimize", "-j", "params.json"]
from neoswga.cli_unified import main
try:
    main()
except SystemExit as e:
    code = e.code
else:
    code = 0
json.dump({"code": code, "reads": reads}, open("whole_table_reads.json", "w"))
"""


def _optimize(example: Path, workdir: Path, mode: str) -> tuple[dict, pd.DataFrame]:
    shutil.copytree(example, workdir)
    # One set: the alternatives search adds minutes and no other kind of lookup.
    params = json.loads((workdir / "params.json").read_text())
    params["max_sets"] = 1
    (workdir / "params.json").write_text(json.dumps(params))
    driver = workdir / "_driver.py"
    driver.write_text(_DRIVER)
    completed = subprocess.run(
        [sys.executable, str(driver), mode],
        cwd=workdir,
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parent.parent)},
        timeout=600,
    )
    assert completed.returncode == 0, completed.stderr[-2000:]
    record = json.loads((workdir / "whole_table_reads.json").read_text())
    assert record["code"] in (0, None), completed.stderr[-2000:]
    return record, pd.read_csv(workdir / "step4_improved_df.csv")


@pytest.mark.usefixtures("primed_plasmid_example")
def test_optimize_reads_no_whole_table_and_delivers_the_same_panel(tmp_path):
    example = Path(__file__).resolve().parent.parent / "examples" / "plasmid_example"

    fetched, with_fetch = _optimize(example, tmp_path / "with", "with-fetch")
    control, without_fetch = _optimize(example, tmp_path / "without", "without-fetch")

    # The run widens its frontier several times, so the fetch has to follow
    # the pool rather than happen once (it did, first, and missed 1,110 times).
    assert control["reads"], "the control run read no table, so the comparison shows nothing"
    assert fetched["reads"] == []
    pd.testing.assert_frame_equal(with_fetch, without_fetch)
