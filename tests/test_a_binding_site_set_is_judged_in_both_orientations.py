"""A binding-site set is judged in both orientations, not in the stored one.

Audit finding B1 (2026-12-29). The k-mer counter stores each k-mer in its
canonical form, the lexicographic minimum of the k-mer and its reverse
complement. Both spellings bind the same sites, one on each strand, with the
same duplex Tm and the same GC, but their 3' ends differ, and two of the
sequence rules in `filter.filter_extra` read only the 3' end (the GC clamp and
the no-three-G/C rule). Step 2 applied those rules to the stored spelling only,
so whether a set of binding sites survived depended on an alphabetical
tie-break. On random 10-mers about 19% of sets failed only because of it.

The rule now: keep the stored spelling when it passes, otherwise deliver its
reverse complement when that passes, otherwise reject. The stored spelling is
preferred so that every candidate that passed before is delivered unchanged.

A delivered reverse complement is not the spelling a canonical table stores,
so `kmer_tables.counts_for` answers every spelling with its canonical count.
Before, it answered 0 for the unstored spelling, which the position scan reads
as "binds nowhere" and the background gate reads as "absent".

The three example 10-mers below were found by evaluating `filter_extra` on
random sequences under the default parameters (Tm window 20-50 C, GC
0.375-0.625, five-base clamp window).
"""

import pandas as pd
import pytest

from neoswga.core import filter as filter_module
from neoswga.core import kmer_tables
from neoswga.core.thermodynamics import reverse_complement

# Canonical spelling fails the 3' rules; its reverse complement passes.
RC_ONLY = "TATCAGGCGA"
# Both spellings pass.
BOTH = "AACCGACTCG"
# Only the canonical spelling passes.
CANONICAL_ONLY = "GCGGTGTTAA"
# Fails an orientation-independent rule (homopolymer), so neither passes.
NEITHER = "AAAAAAGCGC"


def _canonical(kmer):
    return min(kmer, reverse_complement(kmer))


def test_the_examples_are_what_they_claim():
    """Guards the fixtures: if a default moves, the rest of this file says why."""
    for kmer in (RC_ONLY, BOTH, CANONICAL_ONLY):
        assert kmer == _canonical(kmer)
    assert not filter_module.filter_extra(RC_ONLY)
    assert filter_module.filter_extra(reverse_complement(RC_ONLY))
    assert filter_module.filter_extra(BOTH)
    assert filter_module.filter_extra(reverse_complement(BOTH))
    assert filter_module.filter_extra(CANONICAL_ONLY)
    assert not filter_module.filter_extra(reverse_complement(CANONICAL_ONLY))
    assert not filter_module.filter_extra(NEITHER)
    assert not filter_module.filter_extra(reverse_complement(NEITHER))


def test_a_set_whose_reverse_complement_passes_is_delivered_reverse_complemented():
    assert filter_module.deliverable_orientation(RC_ONLY) == reverse_complement(RC_ONLY)


def test_a_set_that_passes_as_stored_is_delivered_as_stored():
    assert filter_module.deliverable_orientation(BOTH) == BOTH
    assert filter_module.deliverable_orientation(CANONICAL_ONLY) == CANONICAL_ONLY


def test_a_set_that_fails_both_ways_is_rejected():
    assert filter_module.deliverable_orientation(NEITHER) is None


def test_the_sequence_stage_keeps_the_row_and_its_counts_under_the_new_spelling():
    """The counts were measured on the stored spelling; they are the same
    quantity under the other one, so they travel with the row unchanged."""
    rates = pd.DataFrame(
        {
            "primer": [RC_ONLY, BOTH, CANONICAL_ONLY, NEITHER],
            "fg_count": [11, 12, 13, 14],
            "bg_count": [1, 2, 3, 4],
        }
    )
    kept = filter_module.apply_sequence_rules(rates)
    assert list(kept["primer"]) == [reverse_complement(RC_ONLY), BOTH, CANONICAL_ONLY]
    assert list(kept["fg_count"]) == [11, 12, 13]
    assert list(kept["bg_count"]) == [1, 2, 3]


def test_a_table_answers_the_unstored_spelling_with_the_canonical_count(tmp_path):
    (tmp_path / "g_10mer_all.txt").write_text(f"{RC_ONLY} 5\n{BOTH} 9\n")
    other = reverse_complement(RC_ONLY)
    counts = kmer_tables.counts_for(str(tmp_path / "g"), 10, [other, RC_ONLY, "TTTTTTTTTT"])
    assert counts == {other: 5, RC_ONLY: 5, "TTTTTTTTTT": 0}


def test_a_database_answers_the_unstored_spelling_with_the_canonical_count(tmp_path):
    from neoswga.core.kmer_backend import KmcBackend

    backend = KmcBackend()
    if not backend.available():
        pytest.skip("KMC is not installed")
    fasta = tmp_path / "g.fna"
    fasta.write_text(">g\n" + ("ACGT" * 5 + RC_ONLY + "ACGT" * 5) * 3 + "\n")
    backend.count(str(fasta), 10, str(tmp_path / "g"))
    other = reverse_complement(RC_ONLY)
    counts = kmer_tables.counts_for(str(tmp_path / "g"), 10, [RC_ONLY, other])
    assert counts[RC_ONLY] == 3
    assert counts[other] == 3


@pytest.mark.usefixtures("primed_plasmid_example")
def test_step2_delivers_reverse_complements_and_indexes_them(tmp_path, monkeypatch):
    """End to end on the plasmid example: the shortlist now holds spellings a
    canonical table does not store, and each one has foreground positions."""
    import json
    import os
    import shutil
    from pathlib import Path

    import neoswga.core.pipeline as pipeline
    from neoswga.core import parameter, string_search
    from neoswga.core.position_index import open_index

    example = Path(__file__).resolve().parent.parent / "examples" / "plasmid_example"
    for name in os.listdir(example):
        if (example / name).is_file():
            shutil.copy2(example / name, tmp_path / name)
    for stale in tmp_path.glob("*_positions.h5"):
        stale.unlink()
    params_path = tmp_path / "params.json"

    def reset():
        pipeline._initialized = False
        for name in (
            "fg_prefixes",
            "bg_prefixes",
            "fg_genomes",
            "bg_genomes",
            "fg_seq_lengths",
            "bg_seq_lengths",
            "fg_circular",
            "bg_circular",
        ):
            setattr(pipeline, name, None)
        string_search.clear_genome_cache()

    before = getattr(parameter, "json_file", None)
    monkeypatch.chdir(tmp_path)
    reset()
    parameter.json_file = str(params_path)
    try:
        pipeline.step2()
    finally:
        reset()
        parameter.json_file = before

    shortlist = pd.read_csv(tmp_path / "step2_df.csv")["primer"].tolist()
    unstored = [p for p in shortlist if p != _canonical(p)]
    assert unstored, "no candidate was delivered in its reverse-complement spelling"

    fg_prefix = json.loads(params_path.read_text())["fg_prefixes"][0]
    for k in {len(p) for p in unstored}:
        with open_index(f"{fg_prefix}_{k}mer_positions.h5") as index:
            for primer in (p for p in unstored if len(p) == k):
                entry = index.get(primer)
                assert entry is not None, f"{primer} was never scanned"
                assert len(entry) > 0, f"{primer} passed the frequency gate but binds nowhere"
