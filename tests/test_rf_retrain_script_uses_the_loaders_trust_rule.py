"""`scripts/retrain_rf_model.py` ships under the rule the loader applies.

The script refused any archive with an untrusted type. Under skops 0.16 a
random forest always reports one, `sklearn.tree._tree.Tree`, so on
scikit-learn 1.10 the script trained a model and then refused to write it
(run 2026-12-21). The loader and `scripts/migrate_rf_model_sklearn.py` already
trust exactly the types a forest needs, `rf_preprocessing._TRUSTED_MODEL_TYPES`,
and refuse anything else; the script now asks the same question.
"""

import importlib.util
import pathlib

import pytest

pytest.importorskip("skops")
pytest.importorskip("sklearn")

_SCRIPT = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "retrain_rf_model.py"


@pytest.fixture(scope="module")
def retrain():
    spec = importlib.util.spec_from_file_location("_retrain_trust_under_test", _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def small_training_set(retrain):
    return retrain.generate_training_data(200)


def test_a_retrained_archive_is_written_and_passes_the_loaders_rule(
    retrain, small_training_set, tmp_path
):
    from skops.io import get_untrusted_types

    from neoswga.core.rf_preprocessing import unexpected_model_types

    out = tmp_path / "model.skops"
    retrain.train_model(small_training_set, str(out))

    assert out.exists()
    assert unexpected_model_types(get_untrusted_types(file=str(out))) == []


def test_a_type_outside_the_loaders_rule_is_still_refused(
    retrain, small_training_set, tmp_path, monkeypatch
):
    import skops.io

    real = skops.io.get_untrusted_types
    monkeypatch.setattr(
        skops.io,
        "get_untrusted_types",
        lambda **kwargs: [*real(**kwargs), "builtins.eval"],
    )
    with pytest.raises(SystemExit, match="builtins.eval"):
        retrain.train_model(small_training_set, str(tmp_path / "model.skops"))
