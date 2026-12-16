"""The report shows unmeasured figures and sentinels as what they are.

Three defects (2026-11-23 sweep, tier 2):
- A missing or NaN per-primer Gini became 0.0, the best evenness, so the
  primer's uniformity score was 1.0. Known Issue 9: Gini is NaN below
  `min_gini_sites`.
- The technical report printed the `MAX_SELECTIVITY` sentinel (1e6, "no
  background binding") as "1000000x" enrichment, where the executive summary
  and the grade already say "no background binding".
- The strand section showed the genome-length placeholder as a measured gap for
  a host with no sites, where the strand ratio is None rather than 0.0.
"""

from neoswga.core.report.metrics import PipelineMetrics, PrimerMetrics, SpecificityMetrics
from neoswga.core.report.quality import calculate_quality_grade
from neoswga.core.report.strand_section import _notes
from neoswga.core.report.technical_report import _contribution_score, _render_summary_metrics
from neoswga.core.selectivity import MAX_SELECTIVITY


def test_a_nan_gini_is_unknown():
    primer = PrimerMetrics.from_row({"primer": "ACGTACGTAC", "gini": "nan"})
    assert primer.gini is None
    assert PrimerMetrics.from_row({"primer": "ACGTACGTAC"}).gini is None
    assert PrimerMetrics.from_row({"primer": "ACGTACGTAC", "gini": "0.0"}).gini == 0.0


def test_an_unknown_gini_does_not_score_as_perfectly_even():
    measured_even = PrimerMetrics.from_row({"primer": "ACGTACGTAC", "gini": "0.0"})
    unknown = PrimerMetrics.from_row({"primer": "ACGTACGTAC", "gini": "nan"})
    assert _contribution_score(unknown, amp_available=False) != _contribution_score(
        measured_even, amp_available=False
    )


def test_the_sentinel_is_not_printed_as_an_enrichment():
    metrics = PipelineMetrics(primer_count=6)
    metrics.specificity = SpecificityMetrics(enrichment_ratio=MAX_SELECTIVITY)
    html = _render_summary_metrics(calculate_quality_grade(metrics))
    assert "1000000x" not in html
    assert "no background binding" in html


def test_a_host_with_no_sites_gets_no_gap_note():
    stats = {"pLTR": {"strand_coverage_ratio": None, "strand_alternation_gap_max": 6258}}
    assert _notes(stats, {"pLTR": "host"}, 3000) == ""


def test_a_measured_gap_still_gets_its_note():
    stats = {"pcDNA": {"strand_coverage_ratio": 0.5, "strand_alternation_gap_max": 9000}}
    assert "widest stretch" in _notes(stats, {"pcDNA": "target"}, 3000)


def _unmeasured_uniformity_metrics():
    from neoswga.core.report.metrics import _calculate_uniformity_metrics

    primers = [
        PrimerMetrics.from_row({"primer": "ACGTACGTAC", "gini": "nan"}),
        PrimerMetrics.from_row({"primer": "TTGACCATGA", "gini": "nan"}),
    ]
    metrics = PipelineMetrics(primer_count=2)
    metrics.primers = primers
    metrics.uniformity = _calculate_uniformity_metrics(primers)
    return metrics


def test_the_set_gini_is_unknown_when_no_primer_measured_one():
    """Deferred tier-2 minor: the set's mean and max Gini fell to 0.0, the
    perfectly even value, when no primer had enough sites for one."""
    uniformity = _unmeasured_uniformity_metrics().uniformity
    assert uniformity.mean_gini is None and uniformity.max_gini is None


def test_the_grade_leaves_an_unmeasured_uniformity_out():
    quality = calculate_quality_grade(_unmeasured_uniformity_metrics())
    uniformity = next(c for c in quality.components if c.name == "Uniformity")
    assert uniformity.rating == "Not measured"
    measured = [c for c in quality.components if c.measured]
    expected = sum(c.weight * c.normalized_score for c in measured) / sum(
        c.weight for c in measured
    )
    assert abs(quality.composite_score - expected) < 1e-9


def test_both_reports_render_an_unmeasured_uniformity():
    from neoswga.core.report.executive_summary import ExecutiveSummary, render_executive_summary
    from neoswga.core.report.technical_report import TechnicalReportData, render_technical_report

    metrics = _unmeasured_uniformity_metrics()
    quality = calculate_quality_grade(metrics)
    summary = render_executive_summary(ExecutiveSummary(metrics, quality, "now"))
    technical = render_technical_report(
        TechnicalReportData(generated_at="now", metrics=metrics, quality=quality)
    )
    for html in (summary, technical):
        assert "nan" not in html.lower().replace("nanomolar", "")
        assert "not measured" in html.lower()


def test_the_json_report_writes_an_unmeasured_figure_as_null():
    """Final review: the JSON report wrote NaN, which `jq` and JSON.parse
    reject, beside a normalized score of 0.0 that read as a measured zero."""
    import json

    from neoswga.cli.report import _component_record

    quality = calculate_quality_grade(_unmeasured_uniformity_metrics())
    records = [_component_record(c) for c in quality.components]
    json.dumps(records, allow_nan=False)
    uniformity = next(r for r in records if r["name"] == "Uniformity")
    assert uniformity["raw_value"] is None and uniformity["measured"] is False
    assert uniformity["normalized_score"] is None


# --- Coverage with no optimizer summary (audit follow-up, task 5) -----------
#
# The fallback used to return n_primers x 30 kb / genome_length, which on a
# real design was 0.284 where the measured figure was 0.733: an Acceptable
# against a Critical grade, with coverage carrying 35% of the composite.


def _run_without_summary(tmp_path):
    """A results directory with primers and params but no optimizer summary."""
    import shutil
    from pathlib import Path

    source = Path(__file__).parent / "fixtures" / "example_results"
    run = tmp_path / "run"
    shutil.copytree(source, run)
    assert not list(run.glob("*summary*.json"))
    return run


def test_coverage_without_a_summary_is_unmeasured(tmp_path):
    from neoswga.core.report.metrics import collect_pipeline_metrics

    metrics = collect_pipeline_metrics(str(_run_without_summary(tmp_path)))
    assert metrics.coverage.overall_coverage is None
    assert metrics.coverage.from_optimizer is False
    assert metrics.coverage.total_bases > 0


def test_the_grade_leaves_unmeasured_coverage_out(tmp_path):
    from neoswga.core.report.metrics import collect_pipeline_metrics

    metrics = collect_pipeline_metrics(str(_run_without_summary(tmp_path)))
    assessment = calculate_quality_grade(metrics)
    coverage = next(c for c in assessment.components if c.name == "Coverage")
    assert coverage.measured is False  # stays in the list, out of the composite
    assert coverage.rating == "Not measured"
    others = [c for c in assessment.components if c.measured]
    expected = sum(c.weight * c.normalized_score for c in others) / sum(c.weight for c in others)
    assert abs(assessment.composite_score - expected) < 1e-9
    assert 0.0 <= assessment.composite_score <= 1.0


def test_the_report_says_not_measured_rather_than_a_number(tmp_path):
    from types import SimpleNamespace

    from neoswga.cli.report import run_report
    from neoswga.core.report.metrics import collect_pipeline_metrics

    run = _run_without_summary(tmp_path)
    metrics = collect_pipeline_metrics(str(run))
    estimate = metrics.primer_count * 30000 / metrics.coverage.total_bases * 100
    for level, name in (("summary", "report.html"), ("full", "technical_report.html")):
        args = SimpleNamespace(
            dir=str(run),
            output=None,
            format="html",
            level=level,
            quiet=True,
            check=False,
            interactive=False,
        )
        run_report(args)
        html = (run / name).read_text().lower()
        assert "not measured" in html, level
        assert f"{estimate:.1f}%" not in html, level
        assert "estimated (30 kb/primer)" not in html, level
        assert "nan" not in html.replace("nanomolar", "").replace("nanopore", ""), level


def _components(unmeasured=()):
    from neoswga.core.report.quality import GradeComponent

    return [
        GradeComponent(
            name=name,
            weight=0.2,
            raw_value=float("nan") if name in unmeasured else 0.8,
            normalized_score=0.0 if name in unmeasured else 0.8,
            rating="Not measured" if name in unmeasured else "Good",
            description="",
            measured=name not in unmeasured,
        )
        for name in ("Coverage", "Specificity", "Uniformity", "Thermodynamics", "Dimer Risk")
    ]


def test_the_radar_leaves_an_unmeasured_component_out():
    from neoswga.core.report.visualizations import render_component_radar

    html = render_component_radar(_components(unmeasured=("Coverage",)))
    assert html
    assert "Specificity" in html
    # Plotly JSON-escapes "<" as \u003c in the embedded hover text, so the
    # literal "<br>" never appears; assert on the escaped spelling, with a
    # positive control so a change in serialisation cannot make this vacuous.
    assert "Specificity\\u003cbr\\u003eScore" in html
    assert "Coverage\\u003cbr\\u003eScore" not in html  # no hover entry
    assert '"Coverage"' not in html  # no spoke
    assert "unmeasured components omitted" in html.lower()


def test_the_radar_with_nothing_measured_is_empty():
    from neoswga.core.report.visualizations import render_component_radar

    names = [c.name for c in _components()]
    assert render_component_radar(_components(unmeasured=tuple(names))) == ""
    # Too few measured spokes make a degenerate polygon.
    assert render_component_radar(_components(unmeasured=tuple(names[:3]))) == ""


# Final review, 2026-12-16: the grade text and the badge spoke for an axis
# nobody measured.


def _good_metrics_without_coverage():
    from neoswga.core.report.metrics import (
        CoverageMetrics,
        SpecificityMetrics,
        ThermodynamicMetrics,
    )

    metrics = PipelineMetrics(primer_count=6)
    metrics.coverage = CoverageMetrics(overall_coverage=None)
    metrics.specificity = SpecificityMetrics(enrichment_ratio=900.0)
    metrics.thermodynamics = ThermodynamicMetrics(tm_range=2.0)
    return metrics


def test_an_unmeasured_axis_is_named_in_the_considerations():
    quality = calculate_quality_grade(_good_metrics_without_coverage())
    unmeasured = [c for c in quality.components if not c.measured]
    assert unmeasured, "fixture must leave at least one axis unmeasured"
    text = " ".join(quality.considerations)
    for comp in unmeasured:
        assert comp.name in text
        assert f"{comp.weight:.0%}" in text


def test_the_grade_detail_does_not_claim_all_metrics_when_one_is_missing():
    quality = calculate_quality_grade(_good_metrics_without_coverage())
    detail = quality.recommendation_details.lower()
    assert "across all metrics" not in detail
    assert "predicted coverage" not in detail
    assert "measured components only" in detail


def test_a_fully_measured_grade_has_no_unmeasured_consideration():
    quality = calculate_quality_grade(_unmeasured_uniformity_metrics())
    assert any("Uniformity" in c for c in quality.considerations)
    metrics = _good_metrics_without_coverage()
    from neoswga.core.report.metrics import CoverageMetrics

    metrics.coverage = CoverageMetrics(overall_coverage=0.9, from_optimizer=True)
    full = calculate_quality_grade(metrics)
    assert not any("not measured" in c.lower() for c in full.considerations)
    assert "measured components only" not in full.recommendation_details.lower()


def test_the_coverage_badge_follows_the_value_not_the_flag():
    from neoswga.core.report.executive_summary import ExecutiveSummary, render_executive_summary
    from neoswga.core.report.metrics import CoverageMetrics

    metrics = _good_metrics_without_coverage()
    metrics.coverage = CoverageMetrics(
        overall_coverage=None, from_optimizer=True, extension_reach=3000
    )
    html = render_executive_summary(
        ExecutiveSummary(metrics, calculate_quality_grade(metrics), "now")
    )
    assert "not measured" in html
    assert "coverage-badge badge-measured" not in html
    assert "coverage-badge badge-not-measured" in html
    assert "Measured (3,000 bp reach)" not in html
