# The bundled random forest across scikit-learn 1.10

2026-12-17. Script: `scripts/migrate_rf_model_sklearn.py`. Test:
`tests/test_rf_model.py::TestPredictionRegression::test_a_format_migration_changes_no_prediction`.

## What happened

CI on `main` went red on 2026-12-17: 5 failed and 11 errors on both
ubuntu-latest and macos-latest, every one of them

```
sklearn/tree/_tree.pyx:821 in Tree.__cinit__
TypeError: __cinit__() takes exactly 4 positional arguments (3 given)
```

raised while loading `neoswga/core/models/random_forest_filter.skops`. The
same commit (`49a16d9`) passed on 2026-11-24. The model file, the loader, the
tests and `pyproject.toml` were byte-identical between the two runs; the run
that failed had resolved scikit-learn 1.10.0 where the passing one had 1.9.1,
which `scikit-learn>=1.7,<2` allowed.

## Cause

scikit-learn 1.10 added categorical splits to its decision trees:

- `Tree.__cinit__` takes a fourth argument, `n_categories`.
- Each node gained `left_cat_bitset` (32 bytes) and `split_kind` (1 byte); the
  node struct grew from 64 to 96 bytes.

A skops archive stores each tree's constructor arguments and node array, so
an archive written before 1.10 carries three arguments and the old node
layout. 1.10 does not upgrade it: `_check_node_ndarray` accepts the expected
fields in another byte order and refuses anything else.

Loaded in scratch environments, the original file (written by 1.8.0):

| scikit-learn | original file | migrated file |
|---|---|---|
| 1.9.1 | loads (with `InconsistentVersionWarning`) | `TypeError: ... exactly 3 positional arguments (4 given)` |
| 1.10.0 | `TypeError: ... exactly 4 positional arguments (3 given)` | loads, no warning |

No single file loads on both sides of 1.10, so the dependency floor moved to
`scikit-learn>=1.10`.

## What the migration does

No one scikit-learn can read the old file and write the new one, so the
script runs twice:

1. `export`, under 1.9.1: loads the shipped file through
   `load_model_safely` (digest checked), writes every tree's node fields,
   values and attributes as plain arrays and JSON (no pickle), and writes a
   set of reference rows with every tree's leaf index and output on them.
2. `import`, under 1.10.0: builds each node array in the new layout -- the
   eight shared fields copied, `split_kind` -1 on leaves and 0 (numeric) on
   internal nodes, the bitset zero, `n_categories` -1 per feature as a
   native all-numeric 1.10 fit stores it -- and rebuilds the estimators.

It refuses to write the file unless:

- the old estimators carry no attribute the script does not account for;
- the rebuilt forest and trees carry exactly the attributes a native 1.10 fit
  carries, and each attribute 1.10 or 1.9 introduced (`is_categorical_`,
  `_categorical_counts`, `_categorical_encoder`, `_preprocessor`,
  `_sample_weight`) is `None` on a native fit, as it is set here;
- every tree assigns every reference row to the same leaf and returns the
  same value, compared exactly, on the rebuilt object and again on the
  archive reloaded from disk;
- the archive needs no type outside `rf_preprocessing._TRUSTED_MODEL_TYPES`.

`_sample_weight` needs a note. It is read only by the out-of-bag score (off on
this model) and by `estimators_samples_`; prediction never reads it. `None`
gives a uniform bootstrap draw, which is the draw 1.8 made, since weighted
bootstrap arrived in 1.9.

## Results

| Quantity | Value |
|---|---|
| Trees | 100 |
| Nodes | 170,442 |
| Internal nodes that send a missing value left | 45,984 |
| Reference rows | 20,005 |
| Missing (NaN) entries among them | 52,887 |
| Trees with any row in a different leaf | 0 |
| Trees with any row given a different value | 0 |
| Largest relative difference in the forest prediction | 6.4e-16 |
| Types the archive needs beyond skops' defaults | `sklearn.tree._tree.Tree` |
| File size | 13,804,183 to 19,623,401 bytes |
| SHA-256 | `87202f5f...` to `cbfec798...` |

The reference rows are the five primers the test suite scores; 10,000 rows in
which every value sits on, or one float32 step either side of, a threshold the
forest uses for that feature; and 10,000 uniform rows spanning each feature's
threshold range. Five percent of entries outside the five primers are NaN, so
the missing-value routing is taken throughout.

The forest-level difference is not a difference in the model. The forest
predicts with `n_jobs=-1` and sums the trees in thread-completion order, so
three identical calls on the original file under 1.9.1 already returned
`16.260995292382805`, `...802` and `...802` for one primer.

The size increase is the new per-node fields: 170,442 nodes times 32 bytes of
bitset is 5.45 MB, and the remainder is `split_kind` and alignment.

## The test

`test_a_format_migration_changes_no_prediction` pins the five primers' scores
to the values the original file gave under 1.9.1, at 1e-12 relative. It fails
under 1.10 against the original file (the model does not load) and passes
against the migrated one.

To check that it can detect a change, one tree's leaf values were scaled by
(1 + 1e-9) and the digest registered: the five new tests failed and the five
existing `test_score_approximate_stability` tests, which allow +/-4.0, passed.
The older tests could not have detected a migration that moved predictions by
an amount of that size.

The five primers contain no missing values, so the test does not cover the
missing-value routing; the 20,005-row comparison in the script does.

## Reproducibility

Two runs of `import` from one export give archives that hold the same model
-- every named field of every node, the values, depth, node count,
`n_categories` and every estimator attribute are identical -- but not the
same bytes, for two reasons outside this script:

- skops names archive members after Python object ids, so the names differ
  between runs.
- skops writes the 6 bytes of struct padding after `split_kind` with
  whatever is in memory. Padding is zero in memory after the rebuild and in a
  native 1.10 fit, and nonzero on disk after skops writes either (20 of 20
  trees for a native fit). Nothing reads it.

The checksum in `models/checksums.json` therefore identifies this file, not
the migration's output in general.

## What this does not show

- The model itself is unchanged, including its limits: it was trained on
  synthetic labels from a hand-written rule (see the `rf_preprocessing`
  module docstring), and is reached only through
  `prepare-candidates --amp-model`.
- Only scikit-learn 1.9.1 and 1.10.0 were tested. The floor assumes later 1.x
  releases read the 1.10 layout; a further layout change would need this
  again.

## Reproduce

```bash
# under scikit-learn 1.9.x, with the original file checked out
python scripts/migrate_rf_model_sklearn.py export /tmp/rf
# under scikit-learn 1.10.x
python scripts/migrate_rf_model_sklearn.py import /tmp/rf
```
