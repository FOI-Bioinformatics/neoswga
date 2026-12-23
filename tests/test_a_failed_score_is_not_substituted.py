"""A score that could not be computed is an error, not a stand-in value.

Two places substituted for a failed calculation:

- `rf_preprocessing.predict_new_primers` (the `--amp-model` score and the ML
  component of `predict-efficiency`) replaced a model that failed to load, or
  failed its integrity check, with `_heuristic_primer_score`, logging a warning
  that advised retraining. The `min_amp_pred` gate then ran on a different
  quantity from the one requested.
- `EfficiencyPredictor` replaced every failed component with a constant (ML
  0.5, network 0.5, coverage 0.5, dimer risk 0.1 "default low risk") and still
  issued a SYNTHESIZE / CAUTION / DO_NOT_SYNTHESIZE recommendation from them.
  A simulation that was requested but had no genome was skipped with a
  warning.

Each now raises a `DesignError` naming the quantity.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from neoswga.core import rf_preprocessing as rf
from neoswga.core.efficiency_predictor import EfficiencyPredictor
from neoswga.core.exceptions import InvalidDesignRequest, ModelEvaluationError

PRIMERS = ["ATCGATCGATCG", "GCTAGCTAGCTA", "ACGTACGTACGT"]


def _feature_frame(primers=PRIMERS):
    rows = []
    for primer in primers:
        row = {"sequence": primer}
        row.update(
            dict(zip(rf.base_features, rf.get_features(primer, target=True)[2:], strict=True))
        )
        for col in rf.delta_g_on_features:
            row[col] = 0.0
        rows.append(row)
    return pd.DataFrame(rows)


def _fail_load(exc):
    def _load(*args, **kwargs):
        raise exc

    return _load


@pytest.mark.parametrize(
    "exc",
    [
        rf.ModelIntegrityError("Model file hash mismatch for random_forest_filter.skops"),
        ValueError("contains types this loader does not trust: ['builtins.eval']"),
    ],
    ids=["integrity", "load"],
)
def test_a_model_that_cannot_be_loaded_refuses(monkeypatch, exc):
    monkeypatch.setattr(rf, "load_model_safely", _fail_load(exc))
    with pytest.raises(ModelEvaluationError) as info:
        rf.predict_new_primers(_feature_frame())
    message = str(info.value)
    assert str(exc).splitlines()[0] in message
    assert info.value.__cause__ is exc


def test_the_refusal_sends_people_to_reinstall_not_retrain(monkeypatch):
    monkeypatch.setattr(rf, "load_model_safely", _fail_load(ValueError("broken archive")))
    with pytest.raises(ModelEvaluationError) as info:
        rf.predict_new_primers(_feature_frame())
    message = str(info.value).lower()
    assert "reinstall" in message
    assert "retrain" not in message


def test_no_heuristic_stand_in_remains():
    """The substitute is gone, so nothing can reach for it again."""
    assert not hasattr(rf, "_heuristic_primer_score")


def test_a_loadable_model_still_scores():
    scored = rf.predict_new_primers(_feature_frame())
    assert np.isfinite(scored["on.target.pred"]).all()


# --------------------------------------------------------------------------
# EfficiencyPredictor (`neoswga predict-efficiency`)
# --------------------------------------------------------------------------


class _StubCache:
    def __init__(self, positions):
        self._positions = positions

    def get_positions(self, prefix, primer, strand):
        if strand == "both":
            fwd = self._positions.get((prefix, "forward"), [])
            rev = self._positions.get((prefix, "reverse"), [])
            return np.asarray(sorted(fwd + rev), dtype=np.int64)
        return np.asarray(self._positions.get((prefix, strand), []), dtype=np.int64)


@pytest.fixture
def predictor():
    return EfficiencyPredictor(
        position_cache=_StubCache(
            {("fg", "forward"): [100, 4000, 8000], ("fg", "reverse"): [2000, 6000]}
        ),
        fg_prefixes=["fg"],
        fg_seq_lengths=[10000],
        bg_prefixes=[],
        bg_seq_lengths=[],
    )


def _raise(*args, **kwargs):
    raise RuntimeError("induced failure")


def test_the_baseline_prediction_completes(predictor):
    result = predictor.predict(PRIMERS, verbose=False)
    assert 0.0 <= result.confidence_score <= 1.0


def test_a_failed_ml_score_refuses(monkeypatch, predictor):
    monkeypatch.setattr(rf, "load_model_safely", _fail_load(ValueError("broken archive")))
    with pytest.raises(ModelEvaluationError) as info:
        predictor.predict(PRIMERS, verbose=False)
    assert "amplification score" in str(info.value)


@pytest.mark.parametrize(
    "module, attribute, quantity",
    [
        ("neoswga.core.network_optimizer", "AmplificationNetwork.build_edges", "network score"),
        (
            "neoswga.core.dominating_set_optimizer",
            "BipartiteGraph.add_primer_coverage",
            "coverage",
        ),
        ("neoswga.core.dimer", "is_dimer_fast", "dimer risk"),
    ],
    ids=["network", "coverage", "dimer"],
)
def test_a_failed_component_refuses(monkeypatch, predictor, module, attribute, quantity):
    import importlib

    target = importlib.import_module(module)
    owner_name, _, name = attribute.rpartition(".")
    owner = getattr(target, owner_name) if owner_name else target
    monkeypatch.setattr(owner, name, _raise)

    with pytest.raises(ModelEvaluationError) as info:
        predictor.predict(PRIMERS, verbose=False)
    assert quantity in str(info.value)
    assert "induced failure" in str(info.value)


def test_a_failed_simulation_refuses(monkeypatch, predictor):
    import neoswga.core.simulation_fitness as simulation_fitness

    class _FailingEvaluator:
        def __init__(self, *args, **kwargs):
            pass

        def evaluate(self, *args, **kwargs):
            raise RuntimeError("induced failure")

    monkeypatch.setattr(simulation_fitness, "SimulationBasedEvaluator", _FailingEvaluator)
    with pytest.raises(ModelEvaluationError) as info:
        predictor.predict(
            PRIMERS, run_simulation=True, genome_sequence="ACGT" * 2500, verbose=False
        )
    assert "simulation score" in str(info.value)


def test_a_requested_simulation_without_a_genome_refuses(predictor):
    with pytest.raises(InvalidDesignRequest) as info:
        predictor.predict(PRIMERS, run_simulation=True, genome_sequence=None, verbose=False)
    assert "genome" in str(info.value)


# --------------------------------------------------------------------------
# End to end: `prepare-candidates --amp-model` with a model that will not load
# --------------------------------------------------------------------------

_EXAMPLE_DIR = Path(__file__).resolve().parent.parent / "examples" / "plasmid_example"

# A subprocess, so the patched loader and the step's module globals stay out of
# this test session.
_RUN_WITH_A_BROKEN_MODEL = """
import sys
from neoswga.core import rf_preprocessing

def _broken(*args, **kwargs):
    raise ValueError("induced model load failure")

rf_preprocessing.load_model_safely = _broken
sys.argv = ["neoswga", "prepare-candidates", "-j", "params.json", "--amp-model"]
from neoswga.cli_unified import main
main()
"""


@pytest.mark.usefixtures("primed_plasmid_example")
def test_amp_model_with_a_broken_model_fails_the_step(tmp_path):
    workdir = tmp_path / "plasmid"
    shutil.copytree(_EXAMPLE_DIR, workdir)
    (workdir / "step3_df.csv").unlink(missing_ok=True)

    completed = subprocess.run(
        [sys.executable, "-c", _RUN_WITH_A_BROKEN_MODEL],
        cwd=workdir,
        capture_output=True,
        text=True,
    )
    output = completed.stdout + completed.stderr
    assert completed.returncode == 1, output[-2000:]
    assert "induced model load failure" in output
    assert "heuristic" not in output.lower()
    assert not (workdir / "step3_df.csv").exists()

    record = json.loads((workdir / "design_failure.json").read_text())
    assert "amplification score" in json.dumps(record)
