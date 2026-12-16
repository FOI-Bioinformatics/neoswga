"""Tests for neoswga.core.results_interpreter module."""

import csv
import json

import pytest

from neoswga.core.report import QualityGrade, calculate_quality_grade, collect_pipeline_metrics
from neoswga.core.results_interpreter import (
    COVERAGE_THRESHOLDS,
    DIMER_SCORE_THRESHOLDS,
    ENRICHMENT_THRESHOLDS,
    UNIFORMITY_THRESHOLDS,
    MetricAssessment,
    QualityRating,
    ResultsInterpreter,
    ResultsReport,
    interpret_results,
    rate_metric,
)

# ---------------------------------------------------------------------------
# QualityRating enum
# ---------------------------------------------------------------------------


class TestQualityRating:
    def test_enum_values(self):
        assert QualityRating.EXCELLENT.value == "EXCELLENT"
        assert QualityRating.GOOD.value == "GOOD"
        assert QualityRating.ACCEPTABLE.value == "ACCEPTABLE"
        assert QualityRating.POOR.value == "POOR"
        assert QualityRating.CRITICAL.value == "CRITICAL"

    def test_enum_member_count(self):
        assert len(QualityRating) == 5


# ---------------------------------------------------------------------------
# Dataclass construction
# ---------------------------------------------------------------------------


class TestDataclasses:
    def test_metric_assessment_creation(self):
        ma = MetricAssessment(
            name="Coverage",
            value=0.9,
            rating=QualityRating.GOOD,
            unit="%",
            context="test context",
            threshold_info="test thresholds",
        )
        assert ma.name == "Coverage"
        assert ma.value == 0.9
        assert ma.rating == QualityRating.GOOD

    def test_results_report_creation(self):
        report = ResultsReport(
            primer_count=8,
            assessments=[],
            overall_rating=QualityRating.GOOD,
            recommendation="Go ahead",
            next_steps=["Order primers"],
            warnings=[],
        )
        assert report.primer_count == 8
        assert report.enrichment_estimate is None

    def test_results_report_with_enrichment_estimate(self):
        report = ResultsReport(
            primer_count=6,
            assessments=[],
            overall_rating=QualityRating.EXCELLENT,
            recommendation="Ready",
            next_steps=[],
            warnings=[],
            enrichment_estimate={"estimated_fold_enrichment": 500},
        )
        assert report.enrichment_estimate["estimated_fold_enrichment"] == 500


# ---------------------------------------------------------------------------
# rate_metric (higher-is-better and lower-is-better)
# ---------------------------------------------------------------------------


class TestRateMetric:
    # Coverage thresholds: EXCELLENT >= 0.95, GOOD >= 0.85, ACCEPTABLE >= 0.70, POOR >= 0.50
    def test_higher_is_better_excellent(self):
        assert rate_metric(0.96, COVERAGE_THRESHOLDS) == QualityRating.EXCELLENT

    def test_higher_is_better_good(self):
        assert rate_metric(0.90, COVERAGE_THRESHOLDS) == QualityRating.GOOD

    def test_higher_is_better_acceptable(self):
        assert rate_metric(0.75, COVERAGE_THRESHOLDS) == QualityRating.ACCEPTABLE

    def test_higher_is_better_poor(self):
        assert rate_metric(0.55, COVERAGE_THRESHOLDS) == QualityRating.POOR

    def test_higher_is_better_critical(self):
        assert rate_metric(0.30, COVERAGE_THRESHOLDS) == QualityRating.CRITICAL

    def test_higher_is_better_boundary_excellent(self):
        assert rate_metric(0.95, COVERAGE_THRESHOLDS) == QualityRating.EXCELLENT

    # `rate_metric` is a pure banding function, so these use their own scale.
    # Binding it to the shipped constants meant recalibrating the thresholds
    # broke tests of the arithmetic, which is the wrong coupling: the shipped
    # numbers are pinned by tests/test_quality_thresholds_are_calibrated.py.
    LOWER_IS_BETTER = {
        QualityRating.EXCELLENT: 0.3,
        QualityRating.GOOD: 0.45,
        QualityRating.ACCEPTABLE: 0.6,
        QualityRating.POOR: 0.75,
    }

    def test_lower_is_better_excellent(self):
        assert (
            rate_metric(0.2, self.LOWER_IS_BETTER, lower_is_better=True) == QualityRating.EXCELLENT
        )

    def test_lower_is_better_good(self):
        assert rate_metric(0.4, self.LOWER_IS_BETTER, lower_is_better=True) == QualityRating.GOOD

    def test_lower_is_better_acceptable(self):
        assert (
            rate_metric(0.55, self.LOWER_IS_BETTER, lower_is_better=True)
            == QualityRating.ACCEPTABLE
        )

    def test_lower_is_better_poor(self):
        assert rate_metric(0.7, self.LOWER_IS_BETTER, lower_is_better=True) == QualityRating.POOR

    def test_lower_is_better_critical(self):
        assert (
            rate_metric(0.9, self.LOWER_IS_BETTER, lower_is_better=True) == QualityRating.CRITICAL
        )

    def test_lower_is_better_boundary_excellent(self):
        assert (
            rate_metric(0.3, self.LOWER_IS_BETTER, lower_is_better=True) == QualityRating.EXCELLENT
        )

    # Enrichment thresholds
    def test_enrichment_excellent(self):
        assert rate_metric(250, ENRICHMENT_THRESHOLDS) == QualityRating.EXCELLENT

    def test_enrichment_critical(self):
        # Below the "poor" bar of 2x, which is where the published failures sat.
        assert rate_metric(1.5, ENRICHMENT_THRESHOLDS) == QualityRating.CRITICAL

    # Dimer score thresholds (lower is better)
    def test_dimer_excellent(self):
        assert (
            rate_metric(0.05, DIMER_SCORE_THRESHOLDS, lower_is_better=True)
            == QualityRating.EXCELLENT
        )

    def test_dimer_poor(self):
        assert rate_metric(0.45, DIMER_SCORE_THRESHOLDS, lower_is_better=True) == QualityRating.POOR


# ---------------------------------------------------------------------------
# Helper: create a step4 CSV file with controllable columns
# ---------------------------------------------------------------------------


def _write_step4_csv(path, rows):
    """Write a step4_improved_df.csv with given rows (list of dicts)."""
    if not rows:
        path.write_text("")
        return
    fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _make_primer_rows(
    n=6,
    coverage=0.92,
    fg_freq=1e-3,
    bg_freq=1e-5,
    gini=0.35,
    dimer_score=0.1,
    primer_prefix="ATCGATCG",
):
    """Generate n primer rows with sensible defaults."""
    rows = []
    for i in range(n):
        rows.append(
            {
                "primer": f"{primer_prefix}{i:02d}"[-len(primer_prefix) :],
                "fg_freq": str(fg_freq),
                "bg_freq": str(bg_freq),
                "gini": str(gini),
                "dimer_score": str(dimer_score),
                "coverage": str(coverage),
            }
        )
    return rows


# ---------------------------------------------------------------------------
# ResultsInterpreter with synthetic data
# ---------------------------------------------------------------------------


class TestResultsInterpreter:
    def test_analyze_with_step4(self, tmp_path):
        rows = _make_primer_rows(n=6, coverage=0.92, gini=0.35, dimer_score=0.1)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        interpreter = ResultsInterpreter(str(tmp_path))
        report = interpreter.analyze()

        assert report.primer_count == 6
        assert isinstance(report.overall_rating, QualityRating)
        assert len(report.assessments) > 0

    def test_analyze_with_step3_fallback(self, tmp_path):
        rows = _make_primer_rows(n=4, coverage=0.80)
        # Write as step3_df.csv (no step4 present)
        _write_step4_csv(tmp_path / "step3_df.csv", rows)

        interpreter = ResultsInterpreter(str(tmp_path))
        report = interpreter.analyze()

        assert report.primer_count == 4

    def test_analyze_no_files_raises(self, tmp_path):
        interpreter = ResultsInterpreter(str(tmp_path))
        with pytest.raises(FileNotFoundError, match="No results found"):
            interpreter.analyze()

    def test_coverage_assessment(self, tmp_path):
        rows = _make_primer_rows(coverage=0.98)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        cov = [a for a in report.assessments if a.name == "Genome Coverage"]
        assert len(cov) == 1
        assert cov[0].rating == QualityRating.EXCELLENT
        assert cov[0].value == pytest.approx(0.98)

    def test_enrichment_from_fg_bg_freq(self, tmp_path):
        rows = _make_primer_rows(fg_freq=1e-3, bg_freq=1e-5)
        # Remove explicit coverage/enrichment so enrichment is calculated from freq
        for r in rows:
            r.pop("coverage", None)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        enr = [a for a in report.assessments if a.name == "Enrichment Ratio"]
        assert len(enr) == 1
        assert enr[0].value == pytest.approx(100.0)  # 1e-3 / 1e-5

    def test_uniformity_assessment(self, tmp_path):
        rows = _make_primer_rows(gini=0.55)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        uni = [a for a in report.assessments if a.name == "Binding Uniformity"]
        assert len(uni) == 1
        # Gini 0.55 sits just inside the "good" band, whose 0.56 bar is the cut
        # between the Prevotella sets that worked and the four that did not.
        assert uni[0].rating == QualityRating.GOOD

    def test_dimer_assessment(self, tmp_path):
        rows = _make_primer_rows(dimer_score=0.4)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        dim = [a for a in report.assessments if a.name == "Dimer Risk"]
        assert len(dim) == 1
        assert dim[0].rating == QualityRating.POOR

    def test_overall_excellent(self, tmp_path):
        rows = _make_primer_rows(
            coverage=0.98, gini=0.2, dimer_score=0.05, fg_freq=1e-2, bg_freq=1e-5
        )
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.overall_rating == QualityRating.EXCELLENT

    def test_overall_poor(self, tmp_path):
        rows = _make_primer_rows(
            coverage=0.40, gini=0.8, dimer_score=0.6, fg_freq=1e-5, bg_freq=1e-5
        )
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.overall_rating in (QualityRating.POOR, QualityRating.CRITICAL)

    def test_warnings_generated_for_poor_metrics(self, tmp_path):
        rows = _make_primer_rows(coverage=0.40, gini=0.8, dimer_score=0.6)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert len(report.warnings) > 0
        warning_text = " ".join(report.warnings)
        assert "coverage" in warning_text.lower() or "gap" in warning_text.lower()

    def test_no_assessments_yield_poor_overall(self, tmp_path):
        """If CSV has no recognized metric columns, overall should be POOR."""
        rows = [{"primer": "ATCGATCG", "other_col": "123"}]
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.overall_rating == QualityRating.POOR
        assert report.primer_count == 1


# ---------------------------------------------------------------------------
# Recommendation generation
# ---------------------------------------------------------------------------


class TestRecommendations:
    def test_excellent_recommendation(self, tmp_path):
        rows = _make_primer_rows(
            coverage=0.98, gini=0.2, dimer_score=0.05, fg_freq=1e-2, bg_freq=1e-5
        )
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert (
            "synthesis" in report.recommendation.lower() or "ready" in report.recommendation.lower()
        )

    def test_critical_recommendation(self, tmp_path):
        rows = _make_primer_rows(
            coverage=0.10, gini=0.9, dimer_score=0.8, fg_freq=1e-6, bg_freq=1e-5
        )
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert (
            "not proceed" in report.recommendation.lower()
            or "issues" in report.recommendation.lower()
        )

    def test_next_steps_not_empty(self, tmp_path):
        rows = _make_primer_rows()
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert len(report.next_steps) > 0


# ---------------------------------------------------------------------------
# print_report (capsys)
# ---------------------------------------------------------------------------


class TestPrintReport:
    def test_print_report_does_not_crash(self, tmp_path, capsys):
        rows = _make_primer_rows(coverage=0.92, gini=0.4, dimer_score=0.15)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        interpreter = ResultsInterpreter(str(tmp_path))
        report = interpreter.analyze()
        interpreter.print_report(report)

        captured = capsys.readouterr()
        assert "PRIMER SET QUALITY ASSESSMENT" in captured.out
        assert "Overall rating:" in captured.out
        assert "Recommendation" in captured.out

    def test_print_report_with_warnings(self, tmp_path, capsys):
        rows = _make_primer_rows(coverage=0.30, gini=0.85, dimer_score=0.7)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        interpreter = ResultsInterpreter(str(tmp_path))
        report = interpreter.analyze()
        interpreter.print_report(report)

        captured = capsys.readouterr()
        assert "Warnings" in captured.out

    def test_print_report_with_enrichment_estimate(self, tmp_path, capsys):
        """Print a report that has an enrichment estimate dict."""
        report = ResultsReport(
            primer_count=6,
            assessments=[],
            overall_rating=QualityRating.GOOD,
            recommendation="Ready",
            next_steps=["Order"],
            warnings=[],
            enrichment_estimate={
                "estimated_fold_enrichment": 350.0,
                "mean_amplification_factor": 0.55,
                "polymerase": "phi29",
                "reaction_temp": 30.0,
                "confidence": "moderate",
            },
        )
        interpreter = ResultsInterpreter(str(tmp_path))
        interpreter.print_report(report)

        captured = capsys.readouterr()
        assert "Predicted Enrichment" in captured.out
        assert "350" in captured.out


# ---------------------------------------------------------------------------
# interpret_results convenience function
# ---------------------------------------------------------------------------


class TestInterpretResults:
    def test_interpret_results_verbose(self, tmp_path, capsys):
        rows = _make_primer_rows()
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = interpret_results(str(tmp_path), verbose=True)
        assert isinstance(report, ResultsReport)
        captured = capsys.readouterr()
        assert "PRIMER SET QUALITY ASSESSMENT" in captured.out

    def test_interpret_results_quiet(self, tmp_path, capsys):
        rows = _make_primer_rows()
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = interpret_results(str(tmp_path), verbose=False)
        assert isinstance(report, ResultsReport)
        captured = capsys.readouterr()
        assert captured.out == ""


# ---------------------------------------------------------------------------
# Graceful handling of edge cases
# ---------------------------------------------------------------------------


class TestEdgeCases:
    def test_empty_csv_file(self, tmp_path):
        """Empty CSV (header only, no rows) should yield primer_count 0."""
        csv_path = tmp_path / "step4_improved_df.csv"
        csv_path.write_text("primer,fg_freq,bg_freq,gini\n")

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.primer_count == 0
        assert report.overall_rating == QualityRating.POOR

    def test_missing_columns(self, tmp_path):
        """CSV with no recognized metric columns still produces a report."""
        rows = [{"primer": "ATCG", "name": "test"}]
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.primer_count == 1
        assert len(report.assessments) == 0

    def test_zero_bg_freq_enrichment(self, tmp_path):
        """Zero background frequency should not cause division-by-zero crash."""
        rows = [{"primer": "ATCG", "fg_freq": "0.001", "bg_freq": "0"}]
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        enr = [a for a in report.assessments if a.name == "Enrichment Ratio"]
        # Should handle gracefully (either inf or skip)
        if enr:
            assert enr[0].value == float("inf")

    def test_enrichment_estimate_without_params_json(self, tmp_path):
        """No params.json => enrichment_estimate is None."""
        rows = _make_primer_rows()
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.enrichment_estimate is None

    def test_enrichment_estimate_with_params_json(self, tmp_path):
        """With a valid params.json, enrichment estimate may be produced."""
        rows = _make_primer_rows()
        _write_step4_csv(tmp_path / "step4_improved_df.csv", rows)

        params = {
            "polymerase": "phi29",
            "reaction_temp": 30.0,
            "na_conc": 50.0,
            "mg_conc": 2.5,
            "fg_gc": 0.5,
        }
        with open(tmp_path / "params.json", "w") as f:
            json.dump(params, f)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        # May or may not succeed depending on MechanisticModel availability;
        # at minimum it should not crash.
        if report.enrichment_estimate is not None:
            assert "estimated_fold_enrichment" in report.enrichment_estimate
            assert report.enrichment_estimate["polymerase"] == "phi29"

    def test_step4_preferred_over_step3(self, tmp_path):
        """When both step3 and step4 exist, step4 is used."""
        step4_rows = _make_primer_rows(n=5, coverage=0.95)
        step3_rows = _make_primer_rows(n=10, coverage=0.60)
        _write_step4_csv(tmp_path / "step4_improved_df.csv", step4_rows)
        _write_step4_csv(tmp_path / "step3_df.csv", step3_rows)

        report = ResultsInterpreter(str(tmp_path)).analyze()
        assert report.primer_count == 5  # step4 used, not step3


class TestPercentMetricRendering:
    """A coverage fraction must print as a percentage.

    `value` is the fraction the thresholds are compared against (0.95 for
    "excellent"), but it was printed with `:.2f` and a "%" glued on, so a
    fully covered genome read "1.00%" directly above a line saying
    ">95% excellent". The rating was right and the number was wrong by 100x.
    """

    def _report(self, coverage: float, rating: QualityRating) -> ResultsReport:
        return ResultsReport(
            primer_count=12,
            assessments=[
                MetricAssessment(
                    name="Genome Coverage",
                    value=coverage,
                    rating=rating,
                    unit="%",
                    context="Percentage of target genome covered by primer binding",
                    threshold_info=">95% excellent",
                )
            ],
            overall_rating=rating,
            recommendation="",
            next_steps=[],
            warnings=[],
        )

    def _render(self, tmp_path, coverage, rating) -> str:
        import io
        from contextlib import redirect_stdout

        interpreter = ResultsInterpreter(str(tmp_path))
        buf = io.StringIO()
        with redirect_stdout(buf):
            interpreter.print_report(self._report(coverage, rating))
        return buf.getvalue()

    def test_full_coverage_prints_as_one_hundred_percent(self, tmp_path):
        out = self._render(tmp_path, 1.0, QualityRating.EXCELLENT)

        assert "100.0%" in out
        assert "1.00%" not in out

    def test_half_coverage_prints_as_fifty_percent(self, tmp_path):
        out = self._render(tmp_path, 0.5048, QualityRating.POOR)

        assert "50.5%" in out
        assert "0.50%" not in out

    def test_non_percent_metrics_are_unchanged(self, tmp_path):
        """Enrichment is a raw multiplier, not a fraction; leave it alone."""
        import io
        from contextlib import redirect_stdout

        report = ResultsReport(
            primer_count=12,
            assessments=[
                MetricAssessment(
                    name="Enrichment Ratio",
                    value=73.55,
                    rating=QualityRating.GOOD,
                    unit="x",
                    context="",
                    threshold_info="",
                )
            ],
            overall_rating=QualityRating.GOOD,
            recommendation="",
            next_steps=[],
            warnings=[],
        )
        buf = io.StringIO()
        with redirect_stdout(buf):
            ResultsInterpreter(str(tmp_path)).print_report(report)

        assert "73.55x" in buf.getvalue()


# ---------------------------------------------------------------------------
# Metrics read from the columns step 4 really writes
# ---------------------------------------------------------------------------

_STEP4_COLUMNS = [
    "primer", "set_index", "score", "normalized_score", "coverage", "bg_coverage",
    "selectivity", "mean_gap", "max_gap", "coverage_uniformity", "gap_gini",
    "gap_entropy", "dimer_risk_score", "strand_alternation",
    "strand_coverage_ratio", "mean_tm", "optimizer",
]  # fmt: skip


def _real_run(
    tmp_path,
    coverage=0.7334,
    gap_gini=0.727,
    selectivity_density=25.6,
    total_bg_sites=None,
    summary=True,
):
    """Write a step-4 directory with the columns the pipeline writes.

    A `None` gini is written as an empty cell, which is how an unmeasured value
    reaches the CSV. No `gini`, `dimer_score`, `fg_freq` or `bg_freq` column
    exists here because the pipeline never writes one.
    """
    cell = "" if gap_gini is None else gap_gini
    with open(tmp_path / "step4_improved_df.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=_STEP4_COLUMNS)
        writer.writeheader()
        for seq in ("ATCGGCGTCTTA", "GATGTCTTGTAA", "CCGATTGACGTA"):
            writer.writerow(
                {
                    "primer": seq, "set_index": 0, "score": 0.44,
                    "normalized_score": 0.44, "coverage": coverage,
                    "bg_coverage": 0.003, "selectivity": 0.3, "mean_gap": 2088.6,
                    "max_gap": 112799, "coverage_uniformity": cell,
                    "gap_gini": cell, "gap_entropy": 1.35, "dimer_risk_score": 0.0,
                    "strand_alternation": 0.49, "strand_coverage_ratio": 0.95,
                    "mean_tm": 46.2, "optimizer": "hybrid",
                }
            )  # fmt: skip
    if summary:
        metrics = {"coverage": coverage}
        if selectivity_density is not None:
            metrics["selectivity_density"] = selectivity_density
        if total_bg_sites is not None:
            metrics["total_bg_sites"] = total_bg_sites
        (tmp_path / "step4_improved_df_summary.json").write_text(
            json.dumps({"primers": [], "status": "ok", "metrics": metrics})
        )


def _rows(tmp_path):
    with open(tmp_path / "step4_improved_df.csv", newline="") as handle:
        return list(csv.DictReader(handle))


def test_uniformity_comes_from_the_column_step4_writes(tmp_path):
    _real_run(tmp_path, gap_gini=0.727)
    assert ResultsInterpreter(str(tmp_path))._calculate_uniformity(_rows(tmp_path)) == 0.727


def test_a_measured_zero_gini_is_not_an_absent_one(tmp_path):
    _real_run(tmp_path, gap_gini=0.0)
    assert ResultsInterpreter(str(tmp_path))._calculate_uniformity(_rows(tmp_path)) == 0.0


def test_enrichment_comes_from_the_summary_density(tmp_path):
    _real_run(tmp_path, selectivity_density=25.6)
    assert ResultsInterpreter(str(tmp_path))._calculate_enrichment(_rows(tmp_path)) == 25.6


def test_an_unmeasured_gini_is_not_rated(tmp_path):
    _real_run(tmp_path, gap_gini=None)
    report = ResultsInterpreter(str(tmp_path)).analyze()
    assert "Binding Uniformity" not in {a.name for a in report.assessments}
    assert report.overall_rating is not QualityRating.EXCELLENT


def test_no_summary_means_enrichment_is_not_rated(tmp_path):
    _real_run(tmp_path, summary=False)
    assert ResultsInterpreter(str(tmp_path))._calculate_enrichment(_rows(tmp_path)) is None


def test_an_unparseable_summary_means_enrichment_is_not_rated(tmp_path):
    _real_run(tmp_path)
    (tmp_path / "step4_improved_df_summary.json").write_text("{not json")
    assert ResultsInterpreter(str(tmp_path))._calculate_enrichment(_rows(tmp_path)) is None


def test_a_zero_background_is_not_rated_as_a_fold_enrichment(tmp_path):
    from neoswga.core.selectivity import MAX_SELECTIVITY

    _real_run(tmp_path, selectivity_density=MAX_SELECTIVITY, total_bg_sites=0)
    report = ResultsInterpreter(str(tmp_path)).analyze()
    assert "Enrichment Ratio" not in {a.name for a in report.assessments}
    assert any("No background binding" in n for n in report.notes)


def test_the_two_commands_do_not_contradict_each_other(tmp_path):
    # The audit case: coverage 0.733, Gini 0.727, density 25.6 graded D by report.
    _real_run(tmp_path, coverage=0.7334, gap_gini=0.727, selectivity_density=25.6)
    interpreted = ResultsInterpreter(str(tmp_path)).analyze()
    graded = calculate_quality_grade(collect_pipeline_metrics(tmp_path))
    assert not (
        interpreted.recommendation.startswith("Ready for synthesis")
        and graded.grade in (QualityGrade.D, QualityGrade.F)
    )


def test_an_unmeasured_axis_is_announced_not_dropped(tmp_path, capsys):
    _real_run(tmp_path, gap_gini=None, summary=False)
    interpreter = ResultsInterpreter(str(tmp_path))
    report = interpreter.analyze()
    names = {a.name for a in report.assessments}
    assert "Binding Uniformity" not in names
    assert "Enrichment Ratio" not in names
    notes = " ".join(report.notes)
    assert "Binding uniformity was not measured" in notes
    assert "Enrichment was not measured" in notes
    assert f"{len(report.assessments)} of 4" in report.recommendation
    interpreter.print_report(report)
    assert "Binding uniformity was not measured" in capsys.readouterr().out


def test_a_fully_measured_run_has_no_unmeasured_note(tmp_path):
    _real_run(tmp_path)
    report = ResultsInterpreter(str(tmp_path)).analyze()
    assert not any("not measured" in n for n in report.notes)
