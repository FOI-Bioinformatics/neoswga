"""`count-kmers` names the counter that ran, not always jellyfish.

KMC3 is preferred when installed (Known Issue 24), and the tables it writes are
KMC databases. Until 2026-12-23 every progress line still read "Running
jellyfish for foreground...", so a log could not say which counter produced a
table: the one thing that differs between the two in a run is memory and time,
which is what someone reading a log after a slow or failed count is looking at.
"""

from __future__ import annotations

import logging

import pytest

import neoswga.core.pipeline as pipeline_mod
from neoswga.core import parameter


@pytest.fixture
def step1_run(tmp_path, monkeypatch):
    genome = tmp_path / "target.fna"
    genome.write_text(">t\n" + "ACGTTGCAAGGCTTAACCGT" * 50 + "\n")
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setattr(pipeline_mod, "_initialize", lambda: None)
    monkeypatch.setattr(pipeline_mod, "run_jellyfish", lambda *a, **k: None)
    monkeypatch.setattr(pipeline_mod, "fg_genomes", [str(genome)], raising=False)
    monkeypatch.setattr(pipeline_mod, "bg_genomes", [str(genome)], raising=False)
    monkeypatch.setattr(pipeline_mod, "fg_prefixes", [str(tmp_path / "fg")], raising=False)
    monkeypatch.setattr(pipeline_mod, "bg_prefixes", [str(tmp_path / "bg")], raising=False)
    monkeypatch.setattr(parameter, "min_k", 6, raising=False)
    monkeypatch.setattr(parameter, "max_k", 6, raising=False)

    def run(counter):
        monkeypatch.setattr(parameter, "kmer_counter", counter, raising=False)
        pipeline_mod.step1()

    return run


@pytest.mark.parametrize("counter, other", [("kmc", "jellyfish"), ("jellyfish", "kmc")])
def test_the_log_names_the_counter_in_use(step1_run, caplog, counter, other):
    with caplog.at_level(logging.INFO, logger=pipeline_mod.logger.name):
        step1_run(counter)

    lines = [r.getMessage() for r in caplog.records if r.name == pipeline_mod.logger.name]
    counting = [line for line in lines if "foreground" in line or "background" in line]
    assert counting, lines
    assert all(counter in line for line in counting), counting
    assert not any(other in line for line in lines), lines
