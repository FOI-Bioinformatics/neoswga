#!/usr/bin/env python3
"""Carry the bundled random forest across scikit-learn's 1.10 tree layout.

scikit-learn 1.10 added categorical splits. ``sklearn.tree._tree.Tree`` takes
a fourth constructor argument (``n_categories``) and each node gained two
fields (``left_cat_bitset``, ``split_kind``). An archive written under 1.9 or
earlier fails to load under 1.10 with ``__cinit__() takes exactly 4 positional
arguments (3 given)``, and 1.10 does not upgrade an older node array: its
``_check_node_ndarray`` accepts the same fields in another byte order and
nothing else. The forest therefore has to be rebuilt in the new layout.

This runs in two environments, because no single scikit-learn can both read
the old file and write the new one:

  export DIR   under a scikit-learn that reads the shipped file (<= 1.9).
               Writes the forest to DIR as plain arrays and JSON, with a set
               of reference inputs and every tree's leaf index and output on
               them. DIR holds no pickle.
  import DIR   under scikit-learn >= 1.10. Rebuilds the forest, refuses
               unless every tree assigns every reference row to the same
               leaf and returns the same value, compares the rebuilt objects
               against a native 1.10 fit, then writes the skops archive and
               prints its SHA-256 for ``models/checksums.json``.

Usage:
    python scripts/migrate_rf_model_sklearn.py export DIR
    python scripts/migrate_rf_model_sklearn.py import DIR [--out PATH]

Record: docs/validation/2026-12-17-the-model-across-sklearn-1-10.md
"""

import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SHIPPED = os.path.join(HERE, "..", "neoswga", "core", "models", "random_forest_filter.skops")

# Node fields present in both layouts. 1.10 adds left_cat_bitset and split_kind.
SHARED_NODE_FIELDS = (
    "left_child",
    "right_child",
    "feature",
    "threshold",
    "impurity",
    "n_node_samples",
    "weighted_n_node_samples",
    "missing_go_to_left",
)
TREE_LEAF = -1
SPLIT_LEAF = -1
SPLIT_NUMERIC = 0
NO_CATEGORIES = -1  # what a native 1.10 fit stores for a numeric feature

# Every attribute the shipped estimators carry. An attribute outside these
# sets is refused rather than dropped, since dropping it could change what the
# rebuilt model does.
FOREST_FITTED = ("_n_samples", "_n_samples_bootstrap", "n_features_in_", "n_outputs_")
TREE_FITTED = ("max_features_", "n_features_in_", "n_outputs_")
# class_weight is set by the shared forest and tree constructors without
# being a regressor parameter, so the rebuild sets it the same way.
FOREST_KNOWN = set(FOREST_FITTED) | {
    "class_weight",
    "estimator",
    "estimator_",
    "estimator_params",
    "estimators_",
    "feature_names_in_",
}
TREE_KNOWN = set(TREE_FITTED) | {"class_weight", "tree_"}

# Fitted in 1.10 and absent before; None on a native all-numeric fit.
NEW_FITTED_IN_110 = (
    "is_categorical_",
    "_categorical_counts",
    "_categorical_encoder",
    "_preprocessor",
)

# Fitted on the forest since 1.9 (weighted bootstrap); absent from a 1.8 fit.
# Read only by the out-of-bag score and estimators_samples_, never by predict.
# None means a uniform bootstrap draw, which is the draw 1.8 made, and is what
# a native fit without sample weights stores.
FOREST_NEW_SINCE_19 = ("_sample_weight",)

N_RANDOM_ROWS = 10000
N_THRESHOLD_ROWS = 10000
NAN_FRACTION = 0.05
SEED = 20261217


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def _sklearn_version():
    import sklearn

    return sklearn.__version__


def _has_110_layout():
    from sklearn.tree._tree import NODE_DTYPE

    return "split_kind" in NODE_DTYPE.names


def _params_json(est):
    params = est.get_params(deep=False)
    for key, value in params.items():
        if not (value is None or isinstance(value, (bool, int, float, str))):
            sys.exit(f"Refusing: parameter {key}={value!r} is not a plain value")
    return params


def _plain(value):
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    return value


def _reference_inputs(forest):
    """Rows that exercise both sides of every split, and the missing-value path.

    Three kinds: the five primers the test suite scores; rows whose every
    value sits exactly on, or one float32 step either side of, a threshold the
    forest uses for that feature; and uniform rows spanning each feature's
    threshold range. A fraction of entries is NaN so that every node's
    missing-value routing is taken.
    """
    import pandas as pd

    from neoswga.core.rf_preprocessing import (
        base_features,
        delta_g_on_features,
        get_features,
        regression_features,
    )

    n_features = forest.n_features_in_
    thresholds = [[] for _ in range(n_features)]
    for est in forest.estimators_:
        state = est.tree_.__getstate__()
        nodes = state["nodes"]
        internal = nodes["left_child"] != TREE_LEAF
        for f, t in zip(nodes["feature"][internal], nodes["threshold"][internal], strict=True):
            thresholds[f].append(t)
    thresholds = [np.unique(np.asarray(t, dtype=np.float32)) for t in thresholds]

    rng = np.random.RandomState(SEED)
    on_threshold = np.zeros((N_THRESHOLD_ROWS, n_features), dtype=np.float32)
    uniform = np.zeros((N_RANDOM_ROWS, n_features), dtype=np.float32)
    for f, t in enumerate(thresholds):
        if t.size == 0:
            continue
        picked = t[rng.randint(t.size, size=N_THRESHOLD_ROWS)]
        step = rng.randint(-1, 2, size=N_THRESHOLD_ROWS)
        picked = np.where(step < 0, np.nextafter(picked, np.float32(-np.inf)), picked)
        picked = np.where(step > 0, np.nextafter(picked, np.float32(np.inf)), picked)
        on_threshold[:, f] = picked
        lo, hi = float(t.min()), float(t.max())
        span = max(hi - lo, 1.0)
        uniform[:, f] = rng.uniform(lo - 0.1 * span, hi + 0.1 * span, N_RANDOM_ROWS)

    rows = []
    for primer in ("ATCGATCG", "GCGCGCGC", "AAAATTTT", "ATCGATCGATCG", "GCTAGCTAGC"):
        feats = get_features(primer, target=True)
        row = dict(zip(base_features, feats[2:], strict=True))
        for name in delta_g_on_features:
            row[name] = 0.0
        rows.append(row)
    primers = pd.DataFrame(rows)[regression_features].to_numpy(dtype=np.float32)

    X = np.vstack([primers, on_threshold, uniform])
    nan_mask = rng.rand(*X.shape) < NAN_FRACTION
    nan_mask[: len(primers)] = False
    X[nan_mask] = np.nan
    return X


def export(out_dir):
    if _has_110_layout():
        sys.exit(f"export needs scikit-learn <= 1.9; this is {_sklearn_version()}")
    from neoswga.core.rf_preprocessing import load_model_safely

    forest = load_model_safely(SHIPPED)  # digest checked against checksums.json
    unknown = set(vars(forest)) - FOREST_KNOWN - set(_params_json(forest))
    if unknown:
        sys.exit(f"Refusing: forest attributes this script does not carry: {sorted(unknown)}")

    os.makedirs(out_dir, exist_ok=True)
    arrays = {}
    trees = []
    for i, est in enumerate(forest.estimators_):
        unknown = set(vars(est)) - TREE_KNOWN - set(_params_json(est))
        if unknown:
            sys.exit(f"Refusing: tree {i} attributes not carried: {sorted(unknown)}")
        tree = est.tree_
        state = tree.__getstate__()
        for field in SHARED_NODE_FIELDS:
            arrays[f"t{i}_{field}"] = np.ascontiguousarray(state["nodes"][field])
        arrays[f"t{i}_values"] = state["values"]
        trees.append(
            {
                "params": _params_json(est),
                "fitted": {k: _plain(getattr(est, k)) for k in TREE_FITTED},
                "n_features": int(tree.n_features),
                "n_outputs": int(tree.n_outputs),
                "n_classes": [int(c) for c in tree.n_classes],
                "max_depth": int(state["max_depth"]),
                "node_count": int(state["node_count"]),
            }
        )

    X = _reference_inputs(forest)
    arrays["X"] = X
    arrays["ref_apply"] = np.stack([est.apply(X) for est in forest.estimators_])
    arrays["ref_tree_pred"] = np.stack([est.predict(X) for est in forest.estimators_])
    np.savez(os.path.join(out_dir, "forest.npz"), **arrays)

    meta = {
        "exported_under_sklearn": _sklearn_version(),
        "source_sha256": _sha256(SHIPPED),
        "forest_params": _params_json(forest),
        "forest_fitted": {k: _plain(getattr(forest, k)) for k in FOREST_FITTED},
        "feature_names_in": [str(n) for n in forest.feature_names_in_],
        "template_params": _params_json(forest.estimator_),
        "trees": trees,
    }
    with open(os.path.join(out_dir, "forest.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(
        f"Exported {len(trees)} trees, {X.shape[0]} reference rows "
        f"({int(np.isnan(X).sum())} NaN entries) to {out_dir}"
    )


def _rebuild(meta, arrays):
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.tree import DecisionTreeRegressor
    from sklearn.tree._tree import NODE_DTYPE, Tree

    estimators = []
    for i, spec in enumerate(meta["trees"]):
        n = spec["node_count"]
        nodes = np.zeros(n, dtype=NODE_DTYPE)
        for field in SHARED_NODE_FIELDS:
            nodes[field] = arrays[f"t{i}_{field}"]
        is_leaf = nodes["left_child"] == TREE_LEAF
        nodes["split_kind"] = np.where(is_leaf, SPLIT_LEAF, SPLIT_NUMERIC)
        # left_cat_bitset stays zero: no feature is categorical.

        tree = Tree(
            spec["n_features"],
            np.asarray(spec["n_classes"], dtype=np.intp),
            spec["n_outputs"],
            np.full(spec["n_features"], NO_CATEGORIES, dtype=np.intp),
        )
        tree.__setstate__(
            {
                "max_depth": spec["max_depth"],
                "node_count": n,
                "nodes": nodes,
                "values": np.ascontiguousarray(arrays[f"t{i}_values"]),
            }
        )
        est = DecisionTreeRegressor(**spec["params"])
        for key, value in spec["fitted"].items():
            setattr(est, key, value)
        for key in NEW_FITTED_IN_110:
            setattr(est, key, None)
        est.tree_ = tree
        estimators.append(est)

    forest = RandomForestRegressor(**meta["forest_params"])
    for key, value in meta["forest_fitted"].items():
        setattr(forest, key, value)
    forest.feature_names_in_ = np.asarray(meta["feature_names_in"], dtype=object)
    forest.estimator_ = DecisionTreeRegressor(**meta["template_params"])
    forest.estimators_ = estimators
    for key in NEW_FITTED_IN_110 + FOREST_NEW_SINCE_19:
        setattr(forest, key, None)
    return forest


def _compare_with_native(forest):
    """The rebuilt objects carry the attributes a native 1.10 fit carries."""
    import pandas as pd
    from sklearn.ensemble import RandomForestRegressor

    rng = np.random.RandomState(0)
    params = dict(forest.get_params(deep=False), n_estimators=2, n_jobs=1)
    names = list(forest.feature_names_in_)
    X = pd.DataFrame(rng.rand(200, len(names)), columns=names)
    native = RandomForestRegressor(**params).fit(X, rng.rand(200))
    for label, built, ref in (
        ("forest", forest, native),
        ("tree", forest.estimators_[0], native.estimators_[0]),
    ):
        missing = set(vars(ref)) - set(vars(built))
        extra = set(vars(built)) - set(vars(ref))
        if missing or extra:
            sys.exit(
                f"Refusing: {label} differs from a native fit: missing {missing}, extra {extra}"
            )
        expected_none = NEW_FITTED_IN_110 + (FOREST_NEW_SINCE_19 if label == "forest" else ())
        for key in expected_none:
            if getattr(ref, key) is not None:
                sys.exit(f"Refusing: a native {label} sets {key}={getattr(ref, key)!r}, not None")
    n_cat = native.estimators_[0].tree_._n_categories
    if not np.all(n_cat == NO_CATEGORIES):
        sys.exit(f"Refusing: a native tree stores n_categories {n_cat}, not {NO_CATEGORIES}")


def _verify(forest, arrays):
    """Identical leaf and output for every tree on every reference row."""
    X = arrays["X"]
    for i, est in enumerate(forest.estimators_):
        if not np.array_equal(est.apply(X), arrays["ref_apply"][i]):
            sys.exit(f"Refusing: tree {i} assigns some rows to a different leaf")
        if not np.array_equal(est.predict(X), arrays["ref_tree_pred"][i]):
            sys.exit(f"Refusing: tree {i} returns a different value for some rows")
    import pandas as pd

    expected = arrays["ref_tree_pred"].mean(axis=0)
    got = forest.predict(pd.DataFrame(X, columns=forest.feature_names_in_))
    worst = float(np.max(np.abs(got - expected) / np.abs(expected)))
    if worst > 1e-12:
        sys.exit(f"Refusing: forest prediction differs by up to {worst:.3e} relative")
    return worst


def import_(in_dir, out_path):
    if not _has_110_layout():
        sys.exit(f"import needs scikit-learn >= 1.10; this is {_sklearn_version()}")
    from skops.io import dump, get_untrusted_types
    from skops.io import load as skops_load

    from neoswga.core.rf_preprocessing import unexpected_model_types

    with open(os.path.join(in_dir, "forest.json")) as f:
        meta = json.load(f)
    with np.load(os.path.join(in_dir, "forest.npz"), allow_pickle=False) as data:
        arrays = {k: data[k] for k in data.files}

    forest = _rebuild(meta, arrays)
    _compare_with_native(forest)
    _verify(forest, arrays)

    with tempfile.TemporaryDirectory() as tmp:
        staged = os.path.join(tmp, "random_forest_filter.skops")
        dump(forest, staged)
        untrusted = list(get_untrusted_types(file=staged))
        unexpected = unexpected_model_types(untrusted)
        if unexpected:
            sys.exit(f"Refusing: the archive needs types the loader does not trust: {unexpected}")
        reloaded = skops_load(staged, trusted=untrusted)
        worst = _verify(reloaded, arrays)
        shutil.copyfile(staged, out_path)

    X = arrays["X"]
    report = {
        "exported_under_sklearn": meta["exported_under_sklearn"],
        "imported_under_sklearn": _sklearn_version(),
        "source_sha256": meta["source_sha256"],
        "written_sha256": _sha256(out_path),
        "written_bytes": os.path.getsize(out_path),
        "trees": len(meta["trees"]),
        "nodes": int(sum(t["node_count"] for t in meta["trees"])),
        "reference_rows": int(X.shape[0]),
        "nan_entries": int(np.isnan(X).sum()),
        "untrusted_types": sorted(untrusted),
        "tree_leaf_and_value_identical": True,
        "forest_max_relative_difference": worst,
    }
    with open(os.path.join(in_dir, "report.json"), "w") as f:
        json.dump(report, f, indent=1)
    print(json.dumps(report, indent=1))
    print(f'  "random_forest_filter.skops": "{report["written_sha256"]}"')


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="phase", required=True)
    p_export = sub.add_parser("export", help="under scikit-learn <= 1.9")
    p_export.add_argument("dir")
    p_import = sub.add_parser("import", help="under scikit-learn >= 1.10")
    p_import.add_argument("dir")
    p_import.add_argument("--out", default=os.path.abspath(SHIPPED))
    args = parser.parse_args()
    if args.phase == "export":
        export(args.dir)
    else:
        import_(args.dir, args.out)


if __name__ == "__main__":
    main()
