"""Checking a genome before counting holds one record, not the genome.

`check_genome_inputs` runs before `count-kmers` starts the counter, and it
needs a length, an N count and nothing else. It called `load_genome`, which
keeps every record and their concatenation alive at once: counting hg38 peaked
at 6.21 GiB inside neoswga before jellyfish started (0.168 GiB), and on
*E. coli* the check peaked at 3.66 bytes per base (defect 1 of 2026-10-02,
re-measured on main 2026-12-18). The GC auto-compute in `get_params` had the
same shape. Both now go through `GenomeLoader.measure_genome`, which streams.
"""

import gzip
import random
import tracemalloc

import pytest

from neoswga.core.genome_io import GenomeLoader

RECORDS = 20
RECORD_LENGTH = 500_000


def _write_genome(path, records=RECORDS, length=RECORD_LENGTH, seed=7):
    rng = random.Random(seed)
    with open(path, "w") as handle:
        for index in range(records):
            handle.write(f">chr{index} test record\n")
            bases = "".join(rng.choice("ACGTNacgtn") for _ in range(length))
            for start in range(0, length, 80):
                handle.write(bases[start : start + 80] + "\n")
    return path


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    return _write_genome(tmp_path_factory.mktemp("genome") / "genome.fna")


def _peak_bytes(func, *args):
    tracemalloc.start()
    try:
        func(*args)
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


class TestTheMeasurementMatchesTheLoader:
    def test_every_statistic_agrees(self, tmp_path):
        path = tmp_path / "mixed.fna"
        path.write_text(">a\nACGTNnacgt\nGGCC\n>b empty\n>c\nnnnnNNNNat\n")
        loader = GenomeLoader()
        loader.load_genome(path, return_stats=True)
        expected = loader.last_stats
        measured = GenomeLoader().measure_genome(path)
        assert measured == expected

    def test_a_gzipped_genome_agrees(self, tmp_path):
        plain = tmp_path / "g.fna"
        plain.write_text(">a\nACGTNNacgt\n>b\nGGGGCCCCAT\n")
        packed = tmp_path / "g.fna.gz"
        packed.write_bytes(gzip.compress(plain.read_bytes()))
        loader = GenomeLoader()
        loader.load_genome(packed, return_stats=True)
        measured = GenomeLoader().measure_genome(packed)
        assert measured.total_length == loader.last_stats.total_length
        assert measured.n_count == loader.last_stats.n_count
        assert measured.gc_content == loader.last_stats.gc_content
        assert measured.file_format == "fasta.gz"

    def test_no_record_is_an_error_as_before(self, tmp_path):
        path = tmp_path / "empty.fna"
        path.write_text("")
        with pytest.raises(ValueError, match="No sequences found"):
            GenomeLoader().measure_genome(path)

    def test_text_before_the_first_header_is_an_error_as_before(self, tmp_path):
        """A saved HTML error page must still be reported as unreadable."""
        path = tmp_path / "page.fna"
        path.write_text("<html><body>404</body></html>\n")
        with pytest.raises(ValueError):
            GenomeLoader().measure_genome(path)


class TestTheChecksHoldOneRecord:
    """The bound: well under the genome's size, which a whole load exceeds."""

    BOUND = 0.25 * RECORDS * RECORD_LENGTH

    def test_the_whole_load_exceeds_the_bound(self, genome):
        """The control: without it, a passing bound could be a broken probe."""
        peak = _peak_bytes(GenomeLoader().load_genome, genome, True)
        assert peak > self.BOUND

    def test_the_pre_count_check_stays_under_it(self, genome):
        from neoswga.core.pipeline import check_genome_inputs

        assert _peak_bytes(check_genome_inputs, [str(genome)]) < self.BOUND

    def test_the_gc_auto_compute_stays_under_it(self, genome, tmp_path):
        from neoswga.core.parameter import _measure_genome_gc

        peak = _peak_bytes(_measure_genome_gc, [str(genome)])
        assert peak < self.BOUND

    def test_the_gc_auto_compute_gives_the_loader_figure(self, genome):
        from neoswga.core.parameter import _measure_genome_gc

        sequence = GenomeLoader().load_genome(genome, return_stats=False)
        expected = (sequence.count("G") + sequence.count("C")) / len(sequence)
        assert _measure_genome_gc([str(genome)]) == pytest.approx(expected, rel=0, abs=0)
