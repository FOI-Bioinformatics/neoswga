"""
Genome library for reusable pre-calculated k-mer data.

Stores pre-computed Jellyfish k-mer counts and optional Bloom filters
in a central directory (~/.neoswga/genomes/) so they can be reused
across projects. This avoids recomputing expensive k-mer data for
large genomes such as human.

Usage:
    from neoswga.core.genome_library import GenomeLibrary

    library = GenomeLibrary()

    # Pre-calculate k-mers for human genome
    library.add('human-grch38', '/path/to/human.fna', role='bg')

    # List available genomes
    for entry in library.list():
        print(f"{entry.name}: {entry.genome_size} bp")

    # Use in pipeline (resolves name to prefix)
    prefix = library.get_kmer_prefix('human-grch38')
"""

import contextlib
import json
import logging
import os
import shutil
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from neoswga.core import kmer_tables

logger = logging.getLogger(__name__)


def _recorded_counter(prefix: str, k: int) -> str | None:
    """The counter a table's provenance record names, or None if unreadable."""
    from neoswga.core.kmer_counter import table_provenance_path

    try:
        with open(table_provenance_path(prefix, k)) as fh:
            return json.load(fh).get("counter")
    except (OSError, ValueError):
        return None


@dataclass
class GenomeLibraryEntry:
    """Metadata for a pre-calculated genome in the library."""

    name: str
    species: str
    fasta_path: str
    genome_size: int
    gc_content: float
    role: str = "bg"  # "bg" or "bl"
    kmer_dir: str = ""
    kmer_prefix: str = ""
    computed_k_ranges: list[tuple[int, int]] = field(default_factory=list)
    bloom_path: str | None = None
    created_date: str = ""

    def __post_init__(self) -> None:
        if not self.created_date:
            self.created_date = datetime.now().isoformat()

    def to_dict(self) -> dict:
        """Serialize to dictionary."""
        return {
            "name": self.name,
            "species": self.species,
            "fasta_path": self.fasta_path,
            "genome_size": self.genome_size,
            "gc_content": self.gc_content,
            "role": self.role,
            "kmer_dir": self.kmer_dir,
            "kmer_prefix": self.kmer_prefix,
            "computed_k_ranges": [list(r) for r in self.computed_k_ranges],
            "bloom_path": self.bloom_path,
            "created_date": self.created_date,
        }

    @classmethod
    def from_dict(cls, data: dict) -> "GenomeLibraryEntry":
        """Deserialize from dictionary."""
        ranges = [tuple(r) for r in data.get("computed_k_ranges", [])]
        return cls(
            name=data["name"],
            species=data.get("species", ""),
            fasta_path=data["fasta_path"],
            genome_size=data.get("genome_size", 0),
            gc_content=data.get("gc_content", 0.0),
            role=data.get("role", "bg"),
            kmer_dir=data.get("kmer_dir", ""),
            kmer_prefix=data.get("kmer_prefix", ""),
            computed_k_ranges=ranges,
            bloom_path=data.get("bloom_path"),
            created_date=data.get("created_date", ""),
        )


class GenomeLibrary:
    """Central library for pre-calculated genome k-mer data.

    Stores Jellyfish k-mer counts and optional Bloom filters in
    ~/.neoswga/genomes/ for reuse across projects.
    """

    def __init__(self, library_dir: str | None = None) -> None:
        """Initialize genome library.

        Args:
            library_dir: Library directory path. Defaults to
                ~/.neoswga/genomes/.
        """
        if library_dir is None:
            library_dir = str(Path.home() / ".neoswga" / "genomes")
        self.library_dir = library_dir
        os.makedirs(self.library_dir, exist_ok=True)

    def _metadata_path(self, name: str) -> str:
        """Path to metadata JSON for a genome entry."""
        return os.path.join(self.library_dir, name, "metadata.json")

    def _load_entry(self, name: str) -> GenomeLibraryEntry | None:
        """Load a single entry from its metadata file."""
        meta_path = self._metadata_path(name)
        if not os.path.exists(meta_path):
            return None
        try:
            with open(meta_path) as f:
                data = json.load(f)
            return GenomeLibraryEntry.from_dict(data)
        except Exception as e:
            logger.warning(f"Failed to load metadata for '{name}': {e}")
            return None

    def _save_entry(self, entry: GenomeLibraryEntry) -> None:
        """Save entry metadata to disk."""
        entry_dir = os.path.join(self.library_dir, entry.name)
        os.makedirs(entry_dir, exist_ok=True)
        meta_path = self._metadata_path(entry.name)
        with open(meta_path, "w") as f:
            json.dump(entry.to_dict(), f, indent=2)

    def add(
        self,
        name: str,
        fasta_path: str,
        role: str = "bg",
        species: str = "",
        k_ranges: list[tuple[int, int]] | None = None,
        build_bloom: str = "auto",
    ) -> GenomeLibraryEntry:
        """Add a genome to the library and pre-calculate k-mer data.

        Args:
            name: Human-readable identifier (e.g., 'human-grch38').
            fasta_path: Path to genome FASTA file.
            role: 'bg' for background, 'bl' for blacklist.
            species: Species name (optional).
            k_ranges: List of (min_k, max_k) tuples to compute.
                Defaults to [(6, 12), (12, 18)].
            build_bloom: 'auto' builds Bloom filter for genomes > 50 Mbp,
                'yes' always builds, 'no' never builds.

        Returns:
            The created GenomeLibraryEntry.
        """
        if k_ranges is None:
            k_ranges = [(6, 12), (12, 18)]

        fasta_path = os.path.abspath(fasta_path)
        if not os.path.exists(fasta_path):
            raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

        entry_dir = os.path.join(self.library_dir, name)
        os.makedirs(entry_dir, exist_ok=True)

        # Symlink FASTA into library directory
        link_path = os.path.join(entry_dir, "genome.fna")
        if os.path.exists(link_path) or os.path.islink(link_path):
            os.remove(link_path)
        os.symlink(fasta_path, link_path)

        # Calculate genome stats
        genome_size, gc_content = self._calculate_genome_stats(fasta_path)
        logger.info(f"Genome '{name}': {genome_size:,} bp, GC={gc_content:.1%}")

        # K-mer prefix
        kmer_prefix = os.path.join(entry_dir, name)

        # Run Jellyfish for each k-range
        computed_ranges: list[tuple[int, int]] = []
        for min_k, max_k in k_ranges:
            logger.info(f"Computing k-mers for {name} (k={min_k}-{max_k})...")
            try:
                from neoswga.core.kmer_counter import run_jellyfish

                run_jellyfish(fasta_path, kmer_prefix, min_k, max_k)
                computed_ranges.append((min_k, max_k))
            except Exception as e:
                logger.error(f"Jellyfish failed for k={min_k}-{max_k}: {e}")

        # Optional Bloom filter
        bloom_path: str | None = None
        should_bloom = build_bloom == "yes" or (build_bloom == "auto" and genome_size > 50_000_000)
        if should_bloom and not computed_ranges:
            logger.warning(
                "Skipping Bloom filter for %s: no k-mer range was counted, so "
                "there is no range for the filter to cover.",
                name,
            )
            should_bloom = False
        if should_bloom:
            bloom_path = os.path.join(entry_dir, "bloom.pkl")
            logger.info(f"Building Bloom filter for {name}...")
            try:
                from neoswga.core.background_filter import (
                    BackgroundBloomFilter,
                    distinct_kmer_capacity,
                )

                # Cover the lengths jellyfish actually counted, and size the
                # filter to the distinct k-mers they hold. The default capacity
                # this used to take was 3e9, a 3.6 GB allocation that is both
                # far more than a k 6-12 filter needs and far less than a
                # k 6-18 filter holds -- and this path's default ranges are
                # exactly 6-12 and 12-18. pybloom raises at capacity, and the
                # `except` below turned that into "Bloom filter build failed"
                # with no filter registered.
                bloom_min_k = min(lo for lo, _ in computed_ranges)
                bloom_max_k = max(hi for _, hi in computed_ranges)
                capacity = distinct_kmer_capacity(genome_size, bloom_min_k, bloom_max_k)
                logger.info(
                    "Bloom filter for %s: k=%d-%d, capacity %s, about %.1f MB",
                    name,
                    bloom_min_k,
                    bloom_max_k,
                    f"{capacity:,}",
                    capacity * 9.59 / 8 / 1e6,
                )

                bloom = BackgroundBloomFilter(capacity=capacity)
                bloom.add_genome(fasta_path, min_k=bloom_min_k, max_k=bloom_max_k)
                bloom.save(bloom_path)
            except Exception as e:
                logger.warning(f"Bloom filter build failed: {e}")
                bloom_path = None

        entry = GenomeLibraryEntry(
            name=name,
            species=species,
            fasta_path=fasta_path,
            genome_size=genome_size,
            gc_content=gc_content,
            role=role,
            kmer_dir=entry_dir,
            kmer_prefix=kmer_prefix,
            computed_k_ranges=computed_ranges,
            bloom_path=bloom_path,
        )
        self._save_entry(entry)
        logger.info(f"Added genome '{name}' to library")
        return entry

    def list(self) -> list[GenomeLibraryEntry]:
        """List all genomes in the library.

        Returns:
            List of GenomeLibraryEntry objects.
        """
        entries: list[GenomeLibraryEntry] = []
        if not os.path.exists(self.library_dir):
            return entries
        for item in sorted(os.listdir(self.library_dir)):
            entry = self._load_entry(item)
            if entry is not None:
                entries.append(entry)
        return entries

    def get(self, name: str) -> GenomeLibraryEntry | None:
        """Get a genome entry by name.

        Args:
            name: Genome identifier.

        Returns:
            GenomeLibraryEntry or None if not found.
        """
        return self._load_entry(name)

    def remove(self, name: str) -> bool:
        """Remove a genome and its data from the library.

        Args:
            name: Genome identifier.

        Returns:
            True if removed, False if not found.
        """
        entry_dir = os.path.join(self.library_dir, name)
        if not os.path.exists(entry_dir):
            return False
        shutil.rmtree(entry_dir)
        logger.info(f"Removed genome '{name}' from library")
        return True

    def get_kmer_prefix(self, name: str) -> str | None:
        """Get the k-mer file prefix for a genome.

        Args:
            name: Genome identifier.

        Returns:
            Prefix path for k-mer files, or None if not found.
        """
        entry = self.get(name)
        if entry is None:
            return None
        return entry.kmer_prefix

    def has_kmers_for_range(self, name: str, min_k: int, max_k: int) -> bool:
        """Check whether pre-calculated k-mers cover a given range.

        Args:
            name: Genome identifier.
            min_k: Minimum k-mer length needed.
            max_k: Maximum k-mer length needed.

        Returns:
            True if all k-mer files exist for the range.
        """
        entry = self.get(name)
        if entry is None:
            return False
        # Verify actual files exist for every k in range
        for k in range(min_k, max_k + 1):
            if not kmer_tables.table_exists(entry.kmer_prefix, k):
                return False
        return True

    def link_counted_tables(
        self, genome_path: str, dst_prefix: str, min_k: int, max_k: int
    ) -> bool:
        """Link this genome's library tables to `dst_prefix`, if the library has them.

        The entry is looked up by the genome's file name without its extension,
        and then trusted only if every table in the range carries a provenance
        record naming THIS genome's content (`kmer_counter._table_is_current`).
        Before this check a different assembly saved under the same file name
        reused the other genome's counts (defect 3 of 2026-10-02). An entry
        whose tables have no record, which is every entry added before the
        record existed, is unknown, and step 1's rule for an unknown table is
        to count it.

        Each linked table gets its own provenance record at `dst_prefix`, so
        step 2's check can read it; a link with no record was unknown to that
        check and passed it. A table already at `dst_prefix` that was not
        counted from this genome is removed first, because `link_table` leaves
        an existing destination alone.

        Returns True when every k in the range is now served from a table
        counted from this genome, and False when the caller must count.
        """
        from neoswga.core.kmer_counter import (
            _table_is_current,
            _write_table_provenance,
            table_provenance_path,
        )

        name = os.path.splitext(os.path.basename(genome_path))[0]
        entry = self.get(name)
        if entry is None or not self.has_kmers_for_range(name, min_k, max_k):
            return False
        if not all(
            _table_is_current(entry.kmer_prefix, genome_path, k) for k in range(min_k, max_k + 1)
        ):
            logger.info(
                "Genome library entry %r was not counted from %s; counting it instead.",
                name,
                genome_path,
            )
            return False

        for k in range(min_k, max_k + 1):
            if os.path.exists(table_provenance_path(dst_prefix, k)) and _table_is_current(
                dst_prefix, genome_path, k
            ):
                continue
            for stale in kmer_tables.table_files(dst_prefix, k):
                with contextlib.suppress(FileNotFoundError):
                    os.remove(stale)
            kmer_tables.link_table(entry.kmer_prefix, dst_prefix, k)
            _write_table_provenance(
                dst_prefix, genome_path, k, counter=_recorded_counter(entry.kmer_prefix, k)
            )
        return True

    def _calculate_genome_stats(self, fasta_path: str) -> tuple[int, float]:
        """Calculate genome size and GC content from FASTA.

        Args:
            fasta_path: Path to FASTA file.

        Returns:
            Tuple of (genome_size, gc_content).
        """
        try:
            from neoswga.core.genome_io import GenomeLoader

            loader = GenomeLoader()
            sequence = loader.load_genome(fasta_path, return_stats=False)
            seq_upper = sequence.upper()
            gc_count = seq_upper.count("G") + seq_upper.count("C")
            total = len(seq_upper)
            gc = gc_count / total if total > 0 else 0.0
            return total, gc
        except Exception as e:
            logger.warning(f"Could not calculate genome stats: {e}")
            # Fallback: estimate from file size
            file_size = os.path.getsize(fasta_path)
            return file_size, 0.5
