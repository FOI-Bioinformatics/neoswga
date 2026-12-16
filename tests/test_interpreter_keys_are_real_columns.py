"""No consumer lookup may drift from what a producer writes.

`ResultsInterpreter._calculate_uniformity` and `_calculate_enrichment` searched
key names the pipeline never wrote, returned None on every real run, and
silently dropped two of four quality axes, so `interpret` said to order a panel
that `report` graded D. It survived because the unit-test fixtures carried the
same invented column names, which made the broken lookups succeed.

Three producers feed the interpreter, and a lookup is real if any of them
writes the key:

* step 4: `step4_improved_df.csv`, the canonical columns pinned by
  `tests/integration/test_output_column_parity.py`;
* the run summary: the `metrics` object of `step4_improved_df_summary.json`,
  written by `PrimerSetMetrics.to_dict`;
* step 3: `step3_df.csv`, whose carried columns are fixed by
  `step3_ordering._candidate_carry_columns`. `_load_step3_results` serves a run
  that stopped before `optimize`, so `gini` is a live key.

Keys are read from the source with `ast`, so a docstring or comment cannot
satisfy the check. The shapes covered are: a `for` over a list, tuple or set
literal, `self._summary_metrics().get("key")`, and string arguments to
`self._measured(...)`, all inside `_calculate_*` methods. A lookup written in
another shape is not seen.
"""

import ast
import csv
import inspect
import textwrap

from neoswga.core import base_optimizer, results_interpreter, step3_ordering
from tests.integration.test_output_column_parity import STEP4_REQUIRED_COLUMNS
from tests.test_interpret_and_report_agree_with_export import _finished_run

PRODUCERS = "step 4 columns, the run summary `metrics`, step 3 columns"

# Fallback names kept from older or other producers that nothing in this
# repository writes today. The set may only shrink: a new lookup key must be
# one a producer writes. Two checks hold it to that: it must contain nothing
# a producer now writes or nothing no longer looked up, and its size is capped
# by LEGACY_KEY_CAP. The cap may only fall; raising it is a visible edit that
# a reviewer must justify, so a new invented key cannot ride in with its own
# allowlist entry.
LEGACY_KEY_CAP = 12
UNPRODUCED_LEGACY_KEYS = frozenset(
    {
        "fg_freq",
        "bg_freq",
        "genome_coverage",
        "set_coverage",
        "enrichment",
        "enrichment_ratio",
        "fg_bg_ratio",
        "gini_index",
        "uniformity",
        "dimer_score",
        "dimer_risk",
        "heterodimer_score",
    }
)


def _strings(node):
    return {
        n.value
        for n in ast.walk(node)
        if isinstance(n, ast.Constant) and isinstance(n.value, str)
    }


def _summary_metric_keys():
    """Keys of the dict `PrimerSetMetrics.to_dict` returns."""
    tree = ast.parse(textwrap.dedent(inspect.getsource(base_optimizer.PrimerSetMetrics.to_dict)))
    keys = set()
    for ret in (n for n in ast.walk(tree) if isinstance(n, ast.Return)):
        if isinstance(ret.value, ast.Dict):
            keys |= {
                k.value
                for k in ret.value.keys
                if isinstance(k, ast.Constant) and isinstance(k.value, str)
            }
    assert keys, "could not read the keys PrimerSetMetrics.to_dict returns"
    return keys


def _step3_columns():
    """The columns `_candidate_carry_columns` keeps, plus `primer`."""
    tree = ast.parse(textwrap.dedent(inspect.getsource(step3_ordering._candidate_carry_columns)))
    columns = {"primer"}
    for node in (n for n in ast.walk(tree) if isinstance(n, ast.Tuple)):
        columns |= _strings(node)
    assert len(columns) > 1, "could not read the columns step 3 carries"
    return columns


def _lookup_keys(source):
    """Per `_calculate_*` method, every key it searches.

    Keys come from list literals a `for` iterates, and from `.get("key")` on
    the run summary's metrics.
    """
    found = {}
    for cls in (n for n in ast.parse(source).body if isinstance(n, ast.ClassDef)):
        for fn in (n for n in cls.body if isinstance(n, ast.FunctionDef)):
            if not fn.name.startswith("_calculate_"):
                continue
            keys = set()
            for node in ast.walk(fn):
                if isinstance(node, ast.For) and isinstance(
                    node.iter, (ast.List, ast.Tuple, ast.Set)
                ):
                    keys |= _strings(node.iter)
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "_measured"
                ):
                    for arg in node.args:
                        if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                            keys.add(arg.value)
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "get"
                    and isinstance(node.func.value, ast.Call)
                    and getattr(node.func.value.func, "attr", "") == "_summary_metrics"
                    and node.args
                    and isinstance(node.args[0], ast.Constant)
                ):
                    keys.add(node.args[0].value)
            found[fn.name] = keys
    return found


def _produced():
    return set(STEP4_REQUIRED_COLUMNS) | _summary_metric_keys() | _step3_columns()


def _stray(lookups):
    """Per function, the keys no producer writes and no legacy entry covers."""
    allowed = _produced() | UNPRODUCED_LEGACY_KEYS
    return {fn: keys - allowed for fn, keys in lookups.items() if keys - allowed}


REAL = _lookup_keys(inspect.getsource(results_interpreter))


def test_the_extraction_finds_the_four_lookups():
    assert {
        "_calculate_coverage",
        "_calculate_enrichment",
        "_calculate_uniformity",
        "_calculate_dimer_score",
    } <= set(REAL)
    assert all(REAL.values())


def test_every_interpreter_lookup_names_something_the_pipeline_produces():
    produced = _produced()
    for function, keys in REAL.items():
        assert keys & produced, (
            f"{function} looks up {sorted(keys)}, none of which any producer "
            f"writes ({PRODUCERS}), so it returns None on every real run"
        )


def test_no_lookup_key_is_added_that_no_producer_writes():
    assert not _stray(REAL), (
        f"lookup keys that no producer writes ({PRODUCERS}) and that are not a "
        f"recorded legacy fallback: {_stray(REAL)}"
    )


def test_the_legacy_allowlist_names_only_unproduced_keys():
    stale = UNPRODUCED_LEGACY_KEYS & _produced()
    assert not stale, f"now produced; remove from the allowlist: {sorted(stale)}"
    gone = UNPRODUCED_LEGACY_KEYS - set().union(*REAL.values())
    assert not gone, f"no longer looked up; remove from the allowlist: {sorted(gone)}"


def test_the_legacy_allowlist_is_within_its_cap():
    assert len(UNPRODUCED_LEGACY_KEYS) <= LEGACY_KEY_CAP, (
        "the legacy allowlist grew; the cap may only fall"
    )
    assert len(UNPRODUCED_LEGACY_KEYS) == LEGACY_KEY_CAP, (
        "the allowlist shrank; lower LEGACY_KEY_CAP to match"
    )


def test_gini_is_live_through_step3():
    assert "gini" in _step3_columns()
    assert "gini" not in _stray(REAL).get("_calculate_uniformity", set())


def test_a_lookup_no_producer_writes_is_caught():
    invented = textwrap.dedent(
        """
        class R:
            def _calculate_invented(self, primers):
                for key in ["made_up_a", "made_up_b"]:
                    pass
        """
    )
    lookups = _lookup_keys(invented)
    assert _stray(lookups) == {"_calculate_invented": {"made_up_a", "made_up_b"}}
    assert not (lookups["_calculate_invented"] & _produced())


def test_the_shared_fixture_uses_the_columns_step4_writes(tmp_path):
    _finished_run(tmp_path)
    with open(tmp_path / "step4_improved_df.csv", newline="") as handle:
        written = set(csv.DictReader(handle).fieldnames)
    assert written <= set(STEP4_REQUIRED_COLUMNS), sorted(written - STEP4_REQUIRED_COLUMNS)
