"""`count-kmers` reuses a genome-library table only if it was counted from this genome.

Defect 3 of 2026-10-02. Step 1 looked a genome up in the library by its file
name without the extension and symlinked the entry's tables into the data
directory. Nothing compared the entry's genome with the configured one, so a
different assembly saved under the same file name reused the other genome's
counts. The linked tables also had no provenance record, so step 2's check
(`_tables_counted_from_another_genome`) treated them as unknown and passed
them. And `link_table` leaves an existing destination alone, so a stale table
already in the data directory stayed in place under a library hit.

These tests drive `step1` against a library in a temporary HOME, with the
counter replaced by a recorder: whether it was called is the question.
"""

from __future__ import annotations

import os
import random

import pytest

import neoswga.core.pipeline as pipeline_mod
from neoswga.core import kmer_tables, parameter
from neoswga.core.genome_library import GenomeLibrary, GenomeLibraryEntry
from neoswga.core.kmer_counter import (
    _write_table_provenance,
    table_provenance_is_comparable,
    table_provenance_path,
)

MIN_K, MAX_K = 6, 7


def _fasta(path, seed):
    rng = random.Random(seed)
    sequence = "".join(rng.choice("ACGT") for _ in range(3_000))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">r\n" + "\n".join(sequence[i : i + 70] for i in range(0, 3_000, 70)) + "\n")
    return str(path)


def _fake_tables(prefix, marker, genome=None):
    """A text table per k, with a provenance record naming `genome` if given."""
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    for k in range(MIN_K, MAX_K + 1):
        with open(kmer_tables.text_table_path(prefix, k), "w") as fh:
            fh.write(f"{marker * k} 1\n")
        if genome is not None:
            _write_table_provenance(prefix, genome, k, counter="jellyfish")


@pytest.fixture
def library_run(tmp_path, monkeypatch):
    """Run step 1 on one target named genome.fna, with a library in tmp HOME."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    library = GenomeLibrary()
    lib_prefix = os.path.join(library.library_dir, "genome", "genome")

    calls = []
    monkeypatch.setattr(
        pipeline_mod, "run_jellyfish", lambda genome, prefix, *a, **kw: calls.append(prefix)
    )
    monkeypatch.setattr(pipeline_mod, "_initialize", lambda: None)
    monkeypatch.setattr(parameter, "min_k", MIN_K, raising=False)
    monkeypatch.setattr(parameter, "max_k", MAX_K, raising=False)

    def run(configured_genome, *, register=True):
        if register:
            library._save_entry(
                GenomeLibraryEntry(
                    name="genome",
                    species="",
                    fasta_path=str(tmp_path / "library_copy.fna"),
                    genome_size=3_000,
                    gc_content=0.5,
                    kmer_dir=os.path.dirname(lib_prefix),
                    kmer_prefix=lib_prefix,
                    computed_k_ranges=[(MIN_K, MAX_K)],
                )
            )
        prefix = str(tmp_path / "data" / "fg")
        monkeypatch.setattr(pipeline_mod, "fg_genomes", [configured_genome], raising=False)
        monkeypatch.setattr(pipeline_mod, "bg_genomes", [], raising=False)
        monkeypatch.setattr(pipeline_mod, "fg_prefixes", [prefix], raising=False)
        monkeypatch.setattr(pipeline_mod, "bg_prefixes", [], raising=False)
        pipeline_mod.step1()
        return prefix

    return run, lib_prefix, calls, tmp_path


def test_a_different_genome_under_the_same_name_is_counted(library_run):
    run, lib_prefix, calls, tmp_path = library_run
    _fake_tables(lib_prefix, "A", genome=_fasta(tmp_path / "library_copy.fna", seed=1))
    configured = _fasta(tmp_path / "input" / "genome.fna", seed=2)

    prefix = run(configured)

    assert calls == [prefix], "the library's table was counted from another genome"
    assert not os.path.islink(kmer_tables.text_table_path(prefix, MIN_K))


def test_the_same_genome_is_linked_and_carries_provenance(library_run):
    run, lib_prefix, calls, tmp_path = library_run
    library_copy = _fasta(tmp_path / "library_copy.fna", seed=1)
    _fake_tables(lib_prefix, "A", genome=library_copy)
    # Same bytes, different path: identity is the content, not the path.
    configured = _fasta(tmp_path / "input" / "genome.fna", seed=1)

    prefix = run(configured)

    assert calls == [], "a library table counted from this genome was recounted"
    for k in range(MIN_K, MAX_K + 1):
        assert os.path.islink(kmer_tables.text_table_path(prefix, k))
        assert os.path.exists(table_provenance_path(prefix, k)), (
            "a linked table with no provenance record is UNKNOWN to step 2, "
            "which then cannot catch a later change of genome"
        )
        assert table_provenance_is_comparable(prefix, k)
    assert (
        pipeline_mod._tables_counted_from_another_genome([prefix], [configured], MIN_K, MAX_K) == []
    )


def test_a_library_table_without_provenance_is_not_trusted(library_run):
    """An entry written before provenance existed is unknown, and step 1's rule
    for an unknown table is to count it."""
    run, lib_prefix, calls, tmp_path = library_run
    _fake_tables(lib_prefix, "A", genome=None)
    configured = _fasta(tmp_path / "input" / "genome.fna", seed=1)

    prefix = run(configured)

    assert calls == [prefix]


def test_a_stale_table_in_the_data_directory_is_replaced(library_run):
    """`link_table` leaves an existing destination alone, so a table from an
    earlier genome survived a library hit and step 2 read it."""
    run, lib_prefix, calls, tmp_path = library_run
    library_copy = _fasta(tmp_path / "library_copy.fna", seed=1)
    _fake_tables(lib_prefix, "A", genome=library_copy)
    configured = _fasta(tmp_path / "input" / "genome.fna", seed=1)
    old_genome = _fasta(tmp_path / "old.fna", seed=3)
    _fake_tables(str(tmp_path / "data" / "fg"), "C", genome=old_genome)

    prefix = run(configured)

    assert calls == []
    for k in range(MIN_K, MAX_K + 1):
        path = kmer_tables.text_table_path(prefix, k)
        assert os.path.islink(path), "the stale table was left in place"
        with open(path) as fh:
            assert fh.read().startswith("A" * k)
    assert (
        pipeline_mod._tables_counted_from_another_genome([prefix], [configured], MIN_K, MAX_K) == []
    )


def test_no_library_entry_counts_as_before(library_run):
    run, _lib_prefix, calls, tmp_path = library_run
    configured = _fasta(tmp_path / "input" / "genome.fna", seed=1)

    prefix = run(configured, register=False)

    assert calls == [prefix]
