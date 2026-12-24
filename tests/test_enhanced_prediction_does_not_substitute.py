"""The enhanced random-forest path reports a failure instead of substituting.

`predict_new_primers_enhanced` is the Python entry point
`docs/guides/training_amp_pred_on_real_data.md` (Step 4) documents for a model
trained on laboratory measurements. Until 2026-12-23 it substituted in three
places, each of which returned a number the caller could not tell apart from a
prediction:

- a feature the model was trained on but the feature engineer did not produce
  was set to 0.0 and the model run on it;
- an enhanced model that was absent, or failed to load, made
  `predict_with_enhanced_features` return None;
- `predict_new_primers_enhanced` then ran the bundled synthetic-trained model
  on `df` and returned its score, a different quantity, under the same call.

The standard path stopped substituting on the same date (PR #165,
`tests/test_a_failed_score_is_not_substituted.py`). A separate defect in the
standard path is pinned here too: `predict_new_primers` called
`warnings.filterwarnings("ignore")`, which silenced every warning for the rest
of the process, not only its own.
"""

from __future__ import annotations

import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from neoswga.core import rf_preprocessing as rf
from neoswga.core.exceptions import ModelEvaluationError

PRIMERS = ["ACGTACGTAC", "TTGACCATGA"]


class _Engineer:
    """Produces two features, `a` and `b`, for every primer."""

    def __init__(self, *args, **kwargs):
        pass

    def engineer_features(self, primer_list):
        return pd.DataFrame(
            {"a": np.arange(len(primer_list), dtype=float), "b": 1.0},
            index=primer_list,
        )


class _Model:
    def predict(self, X):
        return X.sum(axis=1).to_numpy()


@pytest.fixture
def engineer(monkeypatch):
    import neoswga.core.advanced_features as advanced_features

    monkeypatch.setattr(advanced_features, "AdvancedFeatureEngineer", _Engineer)


@pytest.fixture
def model_file(tmp_path):
    path = tmp_path / "enhanced_rf_model.pkl"
    path.write_bytes(b"placeholder")
    return str(path)


def _serve(monkeypatch, feature_names):
    monkeypatch.setattr(
        rf,
        "load_model_safely",
        lambda path, verify_hash=True: {"model": _Model(), "feature_names": feature_names},
    )


def test_a_feature_the_model_needs_and_was_not_produced_is_an_error(
    engineer, model_file, monkeypatch
):
    _serve(monkeypatch, ["a", "b", "gc_skew_window"])

    with pytest.raises(ModelEvaluationError) as excinfo:
        rf.predict_with_enhanced_features(PRIMERS, "ACGT" * 50, model_path=model_file)

    assert "gc_skew_window" in str(excinfo.value)


def test_an_absent_enhanced_model_is_an_error_not_none(engineer, tmp_path):
    missing = str(tmp_path / "no_such_model.pkl")

    with pytest.raises(ModelEvaluationError) as excinfo:
        rf.predict_with_enhanced_features(PRIMERS, "ACGT" * 50, model_path=missing)

    assert "no_such_model.pkl" in str(excinfo.value)


def test_an_enhanced_model_that_will_not_load_is_an_error_not_none(
    engineer, model_file, monkeypatch
):
    def broken(path, verify_hash=True):
        raise ValueError("pickle truncated")

    monkeypatch.setattr(rf, "load_model_safely", broken)

    with pytest.raises(ModelEvaluationError) as excinfo:
        rf.predict_with_enhanced_features(PRIMERS, "ACGT" * 50, model_path=model_file)

    assert "pickle truncated" in str(excinfo.value)


def test_a_failed_enhanced_model_is_not_replaced_by_the_standard_one(
    engineer, tmp_path, monkeypatch
):
    standard_calls = []
    monkeypatch.setattr(rf, "predict_new_primers", lambda df: standard_calls.append(df) or df)

    with pytest.raises(ModelEvaluationError):
        rf.predict_new_primers_enhanced(
            df=pd.DataFrame({"x": [1.0]}),
            primer_list=PRIMERS,
            fg_genome_sequence="ACGT" * 50,
            model_path=str(tmp_path / "no_such_model.pkl"),
        )

    assert standard_calls == []


def test_a_complete_feature_set_is_predicted(engineer, model_file, monkeypatch):
    _serve(monkeypatch, ["b", "a"])

    out = rf.predict_with_enhanced_features(PRIMERS, "ACGT" * 50, model_path=model_file)

    assert list(out["enhanced_prediction"]) == [1.0, 2.0]


def test_use_enhanced_false_still_runs_the_standard_model(monkeypatch):
    sentinel = SimpleNamespace()
    monkeypatch.setattr(rf, "predict_new_primers", lambda df: sentinel)

    assert rf.predict_new_primers_enhanced(df=pd.DataFrame(), use_enhanced=False) is sentinel


def test_a_warning_raised_after_a_standard_prediction_still_reaches_the_caller():
    df = pd.DataFrame(
        np.random.RandomState(0).rand(3, len(rf.regression_features)),
        columns=rf.regression_features,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        rf.predict_new_primers(df)
        warnings.warn("raised by the caller after scoring", UserWarning)

    assert any("raised by the caller after scoring" in str(w.message) for w in caught)
