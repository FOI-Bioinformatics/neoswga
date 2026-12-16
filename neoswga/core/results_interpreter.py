"""
Results interpretation for neoswga primer design output.

Analyzes pipeline output files and provides:
1. Quality ratings for coverage, enrichment, uniformity
2. Comparison to typical SWGA performance
3. Actionable recommendations
4. Go/no-go decision support
"""

import csv
import json
import logging
import math
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any

from neoswga.core import quality_thresholds as _thresholds
from neoswga.core.delivered_set import DEFAULT_SET_INDEX, read_delivered_set
from neoswga.core.selectivity import MAX_SELECTIVITY

logger = logging.getLogger(__name__)


def processivity_bonus(polymerase: str) -> float:
    """How much an enzyme's reach is worth in the enrichment estimate.

    This was `log2(processivity / 1000)`, which is negative below 1 kb. Klenow's
    processivity is 40 bp and bsu's is 50 -- both correct, both distributive --
    so the term went negative, the estimate went negative with it, and the
    `max(1.0, ...)` floor downstream clamped every klenow and bsu design to
    "no enrichment" whatever its primer set did. The floor hid the sign error
    rather than containing it.

    Anchoring the logarithm at the shortest reach in the registry keeps the term
    positive and monotone in processivity, which is all the estimate needs from
    it. The estimate remains a rough heuristic, not a prediction.
    """
    import math

    from neoswga.core.reaction_conditions import get_polymerase_processivity
    from neoswga.core.registry import views as _views

    try:
        processivity = get_polymerase_processivity(polymerase)
    except (ValueError, KeyError):
        logger.debug(
            f"Unknown polymerase {polymerase!r}; using phi29 processivity "
            f"for the enrichment estimate"
        )
        processivity = 70000

    floor = min(_views.processivity_map().values())
    return math.log2(2.0 * processivity / floor)


class QualityRating(Enum):
    """Quality rating levels."""

    EXCELLENT = "EXCELLENT"
    GOOD = "GOOD"
    ACCEPTABLE = "ACCEPTABLE"
    POOR = "POOR"
    CRITICAL = "CRITICAL"


@dataclass
class MetricAssessment:
    """Assessment of a single metric."""

    name: str
    value: float
    rating: QualityRating
    unit: str
    context: str
    threshold_info: str


@dataclass
class ResultsReport:
    """Complete results interpretation report."""

    primer_count: int
    assessments: list[MetricAssessment]
    overall_rating: QualityRating
    recommendation: str
    next_steps: list[str]
    warnings: list[str]
    enrichment_estimate: dict[str, Any] | None = None
    # Facts shown beside the metrics that are not rated (not problems).
    notes: list[str] = field(default_factory=list)


def _blurb(thresholds, fmt):
    """The threshold line printed under a metric, built from the numbers used.

    It was a hand-written string, so it kept saying ">200x excellent" after the
    table it described had moved.
    """
    return ", ".join(
        f">{fmt.format(thresholds[label])} {label}" for label in ("excellent", "good", "acceptable")
    )


def _by_rating(thresholds):
    """Shared string-keyed thresholds, keyed by QualityRating for this module.

    Derived rather than restated: this module and `report/quality.py` each kept
    their own copy and drifted to 200x against 500x at "excellent", so the two
    commands graded one result differently.
    """
    return {
        QualityRating.EXCELLENT: thresholds["excellent"],
        QualityRating.GOOD: thresholds["good"],
        QualityRating.ACCEPTABLE: thresholds["acceptable"],
        QualityRating.POOR: thresholds["poor"],
    }


# Thresholds for quality ratings, all from the shared calibrated source.
COVERAGE_THRESHOLDS = _by_rating(_thresholds.COVERAGE)

ENRICHMENT_THRESHOLDS = _by_rating(_thresholds.ENRICHMENT)

UNIFORMITY_THRESHOLDS = _by_rating(_thresholds.GINI)  # Gini index (lower is better)

DIMER_SCORE_THRESHOLDS = _by_rating(_thresholds.DIMER_RISK)  # Lower is better


def rate_metric(
    value: float, thresholds: dict[QualityRating, float], lower_is_better: bool = False
) -> QualityRating:
    """
    Rate a metric value against thresholds.

    Args:
        value: The metric value
        thresholds: Dictionary mapping ratings to threshold values
        lower_is_better: If True, lower values get better ratings

    Returns:
        QualityRating for the value
    """
    if lower_is_better:
        if value <= thresholds[QualityRating.EXCELLENT]:
            return QualityRating.EXCELLENT
        elif value <= thresholds[QualityRating.GOOD]:
            return QualityRating.GOOD
        elif value <= thresholds[QualityRating.ACCEPTABLE]:
            return QualityRating.ACCEPTABLE
        elif value <= thresholds[QualityRating.POOR]:
            return QualityRating.POOR
        else:
            return QualityRating.CRITICAL
    else:
        if value >= thresholds[QualityRating.EXCELLENT]:
            return QualityRating.EXCELLENT
        elif value >= thresholds[QualityRating.GOOD]:
            return QualityRating.GOOD
        elif value >= thresholds[QualityRating.ACCEPTABLE]:
            return QualityRating.ACCEPTABLE
        elif value >= thresholds[QualityRating.POOR]:
            return QualityRating.POOR
        else:
            return QualityRating.CRITICAL


class ResultsInterpreter:
    """
    Interprets neoswga pipeline results.

    Usage:
        interpreter = ResultsInterpreter('results/')
        report = interpreter.analyze()
        interpreter.print_report(report)
    """

    def __init__(self, results_dir: str, set_index: int | None = DEFAULT_SET_INDEX):
        """
        Initialize interpreter with results directory.

        Args:
            results_dir: Path to directory containing pipeline output
            set_index: Which of the alternative primer sets to assess.
                Default 0, the set the run summary describes.
        """
        self.results_dir = Path(results_dir)
        self.set_index = set_index
        self.step4_file = self.results_dir / "step4_improved_df.csv"
        self.step3_file = self.results_dir / "step3_df.csv"
        # The optimizer's own findings about the set it just produced. This
        # command read neither this file nor the summary, so it happily rated a
        # run EXCELLENT and told the user to order primers while the optimizer
        # had already recorded that the headline coverage was saturation-bounded
        # and unreliable, and that the pool broke its own dimer threshold.
        # `neoswga report` reads it and renders the warnings; this did not.
        self.validation_file = self.results_dir / "step4_improved_df_validation.json"
        # The optimizer's measured set-level metrics. `neoswga report` grades
        # enrichment from `selectivity_density` in this file's `metrics`
        # object, so this command reads the same source.
        self.summary_file = self.results_dir / "step4_improved_df_summary.json"

    def _summary_metrics(self) -> dict[str, Any]:
        """The `metrics` object of the run summary; empty when unavailable."""
        if not self.summary_file.exists():
            return {}
        try:
            with open(self.summary_file, encoding="utf-8") as handle:
                payload = json.load(handle)
        except (OSError, ValueError) as exc:
            logger.debug(f"Could not read {self.summary_file}: {exc}")
            return {}
        metrics = payload.get("metrics") if isinstance(payload, dict) else None
        return metrics if isinstance(metrics, dict) else {}

    def _validator_warnings(self) -> list[str]:
        """Human-readable findings the optimizer recorded about this set."""
        if not self.validation_file.exists():
            return []
        try:
            import json

            with open(self.validation_file) as handle:
                payload = json.load(handle)
        except (OSError, ValueError) as exc:
            logger.debug(f"Could not read {self.validation_file}: {exc}")
            return []

        messages = []
        for issue in payload.get("issues", []) or []:
            detail = str(issue.get("detail", "")).strip()
            code = str(issue.get("code", "")).strip()
            if detail:
                messages.append(detail)
            elif code:
                messages.append(code)
        return messages

    def _blocks_synthesis(self) -> bool:
        """Whether a recorded finding makes "ready to order" the wrong verdict.

        A pool that breaks the dimer threshold the user configured is not ready
        to synthesise whatever the composite rating says.

        Deliberately narrow. `coverage_saturated_on_small_genome` is reported as
        a warning but does not block: it says a metric is untrustworthy on a
        small target, which is inherent to plasmid-scale design rather than a
        fault in the pool, and blocking on it would refuse every such design.
        """
        if not self.validation_file.exists():
            return False
        try:
            import json

            with open(self.validation_file) as handle:
                payload = json.load(handle)
        except (OSError, ValueError):
            # A record that exists and cannot be read blocks, matching
            # `design_result.blocking_validator_findings`. `interpret` and
            # `export` are the two commands that tell a user a pool is ready,
            # and they must not disagree about the same directory. Absent is
            # the other case and is handled above.
            return True
        if not isinstance(payload, dict):
            return True

        from neoswga.core.design_result import BLOCKING_VALIDATOR_CODES

        return any(
            issue.get("code") in BLOCKING_VALIDATOR_CODES
            for issue in payload.get("issues", []) or []
        )

    def _synthesis_block_reason(self) -> str | None:
        """Why this set must not be called ready, or None.

        The gate `export` applies, first: a failure record from the last run,
        an unassessed alternative set, or a validator defect. This command read
        only the last of the three until 2026-11-23, so it called a set ready
        that `export` refused to write. `_blocks_synthesis` stays as the
        fallback for a validator record `export` does not consult.
        """
        from neoswga.core.export import export_is_blocked

        reason = export_is_blocked(str(self.results_dir), self.set_index or 0)
        if reason is None and self._blocks_synthesis():
            reason = (
                "The optimizer recorded findings about this set that have to be resolved first."
            )
        return reason

    def analyze(self) -> ResultsReport:
        """
        Analyze pipeline results and generate report.

        Returns:
            ResultsReport with quality assessments
        """
        # Load results
        if self.step4_file.exists():
            primers = self._load_step4_results()
        elif self.step3_file.exists():
            primers = self._load_step3_results()
            logger.warning("Using step3 results (optimize step not run)")
        else:
            raise FileNotFoundError(
                f"No results found in {self.results_dir}. " "Run the pipeline first."
            )

        assessments = []
        warnings = []

        # Assess coverage
        coverage = self._calculate_coverage(primers)
        if coverage is not None:
            rating = rate_metric(coverage, COVERAGE_THRESHOLDS)
            assessments.append(
                MetricAssessment(
                    name="Genome Coverage",
                    value=coverage,
                    rating=rating,
                    unit="%",
                    context=f"Percentage of target genome covered by primer binding",
                    threshold_info=_blurb(_thresholds.COVERAGE, "{:.0%}"),
                )
            )
            if rating in (QualityRating.POOR, QualityRating.CRITICAL):
                warnings.append("Low coverage may result in amplification gaps")

        # An axis that could not be measured is announced, not dropped, and
        # stays out of the rating (same convention as `report`).
        notes: list[str] = []
        n_axes = 4  # coverage, enrichment, uniformity, dimer risk
        if coverage is None:
            notes.append("Genome coverage was not measured; it is not part of the rating.")

        # Assess enrichment
        enrichment = self._calculate_enrichment(primers)
        if enrichment is not None and enrichment >= MAX_SELECTIVITY:
            # MAX_SELECTIVITY stands in for "unbounded" when no background
            # binding was found. It is not a measured fold-enrichment, so it
            # is stated as a fact and kept out of the rating (same convention
            # as condition_sweep).
            notes.append("No background binding detected; enrichment ratio is undefined")
        elif enrichment is not None:
            rating = rate_metric(enrichment, ENRICHMENT_THRESHOLDS)
            assessments.append(
                MetricAssessment(
                    name="Enrichment Ratio",
                    value=enrichment,
                    rating=rating,
                    unit="x",
                    context="Expected fold-enrichment of target vs background",
                    threshold_info=_blurb(_thresholds.ENRICHMENT, "{:.0f}x"),
                )
            )
            if rating in (QualityRating.POOR, QualityRating.CRITICAL):
                warnings.append("Low enrichment may result in high background")

        if enrichment is None:
            notes.append(
                "Enrichment was not measured (no optimizer summary with a "
                "background figure); it is not part of the rating."
            )

        # Assess uniformity
        uniformity = self._calculate_uniformity(primers)
        if uniformity is None:
            notes.append(
                "Binding uniformity was not measured because no primer has enough "
                "sites for a Gini index; it is not part of the rating."
            )
        else:
            rating = rate_metric(uniformity, UNIFORMITY_THRESHOLDS, lower_is_better=True)
            assessments.append(
                MetricAssessment(
                    name="Binding Uniformity",
                    value=uniformity,
                    rating=rating,
                    unit="Gini",
                    context="Evenness of primer binding across genome (0=uniform, 1=clustered)",
                    threshold_info="<0.3 excellent, <0.45 good, <0.6 acceptable",
                )
            )
            if rating in (QualityRating.POOR, QualityRating.CRITICAL):
                warnings.append("Uneven binding may cause amplification bias")

        # Assess dimer score
        dimer_score = self._calculate_dimer_score(primers)
        if dimer_score is not None:
            rating = rate_metric(dimer_score, DIMER_SCORE_THRESHOLDS, lower_is_better=True)
            assessments.append(
                MetricAssessment(
                    name="Dimer Risk",
                    value=dimer_score,
                    rating=rating,
                    unit="score",
                    context="Risk of primer-dimer formation (lower is better)",
                    threshold_info="<0.1 excellent, <0.2 good, <0.35 acceptable",
                )
            )
            if rating in (QualityRating.POOR, QualityRating.CRITICAL):
                warnings.append("High dimer risk may reduce amplification efficiency")

        # Findings the optimizer recorded about this set, verbatim. They are
        # more specific than anything derivable from the CSV -- they name the
        # offending pair, or the reason a coverage figure cannot be trusted.
        warnings.extend(self._validator_warnings())

        # Calculate overall rating
        if not assessments:
            overall = QualityRating.POOR
        else:
            rating_scores = {
                QualityRating.EXCELLENT: 5,
                QualityRating.GOOD: 4,
                QualityRating.ACCEPTABLE: 3,
                QualityRating.POOR: 2,
                QualityRating.CRITICAL: 1,
            }
            avg_score = sum(rating_scores[a.rating] for a in assessments) / len(assessments)
            if avg_score >= 4.5:
                overall = QualityRating.EXCELLENT
            elif avg_score >= 3.5:
                overall = QualityRating.GOOD
            elif avg_score >= 2.5:
                overall = QualityRating.ACCEPTABLE
            elif avg_score >= 1.5:
                overall = QualityRating.POOR
            else:
                overall = QualityRating.CRITICAL

        # Estimate enrichment from mechanistic model
        enrichment_estimate = self._estimate_enrichment_fold(primers)

        # Generate recommendation and next steps
        recommendation, next_steps = self._generate_recommendation(overall, warnings)
        if len(assessments) < n_axes:
            recommendation += (
                f" The rating was formed from {len(assessments)} of {n_axes} axes; "
                "see the notes for what was not measured."
            )

        return ResultsReport(
            primer_count=len(primers),
            assessments=assessments,
            overall_rating=overall,
            recommendation=recommendation,
            next_steps=next_steps,
            warnings=warnings,
            enrichment_estimate=enrichment_estimate,
            notes=notes,
        )

    def _load_step4_results(self) -> list[dict]:
        """The delivered set, not every alternative in the file.

        This read every row until 2026-09-21, so a run that found alternatives
        was assessed as one panel that is the union of several mutually
        exclusive ones -- reporting a primer count nobody will order and a
        dimer verdict over pairs that cannot meet. See `core/delivered_set.py`.
        """
        delivered = read_delivered_set(self.step4_file, self.set_index)
        return list(delivered.rows)

    def _load_step3_results(self) -> list[dict]:
        """Load results from step3 output file."""
        primers = []
        with open(self.step3_file) as f:
            reader = csv.DictReader(f)
            for row in reader:
                primers.append(row)
        return primers

    def _calculate_coverage(self, primers: list[dict]) -> float | None:
        """Calculate genome coverage from primer data."""
        # Look for coverage field
        for key in ["coverage", "genome_coverage", "fg_coverage"]:
            values = [float(p.get(key, 0)) for p in primers if key in p]
            if values:
                return max(values)  # Return best coverage

        # Calculate from set_coverage if available
        for key in ["set_coverage"]:
            values = [float(p.get(key, 0)) for p in primers if key in p]
            if values:
                return values[0]  # First set's coverage

        return None

    @staticmethod
    def _measured(primers: list[dict], key: str) -> list[float]:
        """Finite numeric values of `key`; absent, empty and non-numeric cells
        are unmeasured and skipped, while a measured 0.0 is kept."""
        values = []
        for p in primers:
            raw = p.get(key)
            if raw is None or (isinstance(raw, str) and not raw.strip()):
                continue
            try:
                value = float(raw)
            except (TypeError, ValueError):
                continue
            if math.isfinite(value):
                values.append(value)
        return values

    def _calculate_enrichment(self, primers: list[dict]) -> float | None:
        """Enrichment as `neoswga report` grades it: the site-density ratio.

        Producers: the run summary (`selectivity_density`, step 4) first; the
        row keys below serve other producers, e.g. step 3 rows when `optimize`
        has not run. A value at or above MAX_SELECTIVITY means no background
        binding and is returned as is; the caller must not rate it.

        Step 4 writes no enrichment column; `selectivity_density` lives in the
        run summary. The row keys are a fallback for other producers. A zero
        background gives an undefined ratio, which is `None`, not infinity.
        """
        density = self._summary_metrics().get("selectivity_density")
        if density is not None and not isinstance(density, bool):
            try:
                value = float(density)
            except (TypeError, ValueError):
                value = None
            if value is not None and math.isfinite(value):
                return value

        for key in ["enrichment", "enrichment_ratio", "fg_bg_ratio"]:
            values = self._measured(primers, key)
            if values:
                return sum(values) / len(values)  # Average enrichment

        # Calculate from fg_freq and bg_freq. Rows with no measured background
        # frequency are not a ratio at all.
        ratios = []
        for p in primers:
            fg = self._measured([p], "fg_freq")
            bg = self._measured([p], "bg_freq")
            if fg and bg and bg[0] > 1e-10:
                ratios.append(fg[0] / bg[0])
        if ratios:
            return sum(ratios) / len(ratios)
        return None

    def _calculate_uniformity(self, primers: list[dict]) -> float | None:
        """Calculate binding uniformity (Gini index) from primer data.

        Step 4 writes `gap_gini` and `coverage_uniformity` (the same Gini of
        gap sizes). The older names are kept as a fallback.
        """
        # gap_gini and coverage_uniformity hold the same value (step 4 writes
        # one Gini under two names), so falling through is safe. `gini` is the
        # step 3 column, read when `optimize` has not run.
        for key in ["gap_gini", "coverage_uniformity", "gini", "gini_index", "uniformity"]:
            values = self._measured(primers, key)
            if values:
                # Higher Gini indicates more uneven binding, so worst-case matters
                return max(values)
        return None

    def _calculate_dimer_score(self, primers: list[dict]) -> float | None:
        """Calculate dimer risk score from primer data."""
        # `dimer_risk_score` is the column step 4 actually writes, and is pinned
        # as canonical by tests/integration/test_output_column_parity.py. It was
        # absent from this list, and the lookup is an exact match, so the
        # function returned None on every real run and the dimer assessment
        # below it never executed. The unit tests did not catch that because
        # their fixture rows carry a `dimer_score` column the pipeline never
        # produces.
        for key in ["dimer_risk_score", "dimer_score", "dimer_risk", "heterodimer_score"]:
            values = [float(p.get(key, 0)) for p in primers if key in p]
            if values:
                return max(values)  # Worst case dimer risk
        return None

    def _estimate_enrichment_fold(self, primers: list[dict]) -> dict[str, Any] | None:
        """Estimate enrichment fold-change using mechanistic model.

        Uses the four-pathway mechanistic model to predict amplification
        efficiency under the configured reaction conditions.

        Returns:
            Dictionary with enrichment estimate details, or None if unavailable.
        """
        try:
            import json

            from neoswga.core.mechanistic_model import MechanisticModel
        except ImportError:
            return None

        # Try to load params.json
        params_path = self.results_dir / "params.json"
        if not params_path.exists():
            # Try parent directory
            params_path = self.results_dir.parent / "params.json"
            if not params_path.exists():
                return None

        try:
            with open(params_path) as f:
                params = json.load(f)
        except (OSError, json.JSONDecodeError):
            return None

        # The reaction the report reconstructs: the recorded optimize-step
        # conditions over params.json, every additive and buffer component, and
        # the polymerase's own Mg2+ default. This built its own with 50 mM Na+
        # and 2.5 mM Mg2+ substituted and the run manifest unread until
        # 2026-11-24.
        from neoswga.core.report.metrics import _conditions_from_params

        conditions = _conditions_from_params(params, self.results_dir)
        if conditions is None:
            return None
        polymerase = conditions.polymerase

        # Get template GC
        template_gc = params.get("fg_gc", 0.5)

        # Calculate amplification factors for each primer
        try:
            model = MechanisticModel(conditions)
            primer_seqs = []
            for row in primers:
                seq = row.get("primer", row.get("sequence", ""))
                if seq:
                    primer_seqs.append(seq)

            if not primer_seqs:
                return None

            factors = []
            for seq in primer_seqs:
                effects = model.calculate_effects(seq, template_gc)
                factors.append(effects.predicted_amplification_factor)

            mean_factor = sum(factors) / len(factors)

            # Estimate fold enrichment:
            # Each primer contributes to exponential amplification.
            # With N primers, overall enrichment scales roughly as
            # mean_amplification_factor ^ (N * coverage_efficiency).
            # We use a simplified estimate: mean_factor * num_primers * processivity_scaling
            # Read processivity from reaction_conditions rather than keeping a
            # hand copy here; this table had already gone stale once.
            # get_polymerase_processivity raises on an unknown polymerase, but
            # this is a best-effort interpretation of an existing result, so keep
            # the previous phi29 fallback rather than failing the whole report.
            bonus = processivity_bonus(polymerase)

            # Enrichment estimate: exponential scaling with primer count
            # Conservative estimate based on amplification factor and primer count
            estimated_enrichment = mean_factor * len(primer_seqs) * bonus
            # Cap at reasonable range
            estimated_enrichment = max(1.0, min(estimated_enrichment, 10000.0))

            return {
                "estimated_fold_enrichment": estimated_enrichment,
                "mean_amplification_factor": mean_factor,
                "num_primers": len(primer_seqs),
                "polymerase": polymerase,
                "reaction_temp": conditions.temp,
                "confidence": "moderate" if 0.3 < mean_factor < 0.9 else "low",
            }
        except Exception as e:
            logger.debug(f"Enrichment estimation failed: {e}")
            return None

    def _generate_recommendation(
        self, overall: QualityRating, warnings: list[str]
    ) -> tuple[str, list[str]]:
        """Generate recommendation and next steps based on assessment."""
        # A finding the optimizer recorded about this very set outranks the
        # composite rating. Telling someone to order oligos that break the
        # threshold they configured is the one verdict this command must not
        # give, and it used to give it.
        block_reason = self._synthesis_block_reason()
        if block_reason:
            return (
                f"Not ready for synthesis. {block_reason}",
                [
                    "Read the findings above and fix what they name",
                    "For a dimerising pair, re-run with "
                    "--optimization-method clique, which constrains the set "
                    "structurally, or break the pair by hand",
                    "Re-run `neoswga interpret` once the findings are cleared",
                ],
            )
        if overall == QualityRating.EXCELLENT:
            recommendation = "Ready for synthesis. Excellent primer set quality."
            next_steps = [
                "Order primers for experimental validation",
                "Consider running simulation for additional confidence",
                "Prepare SWGA reaction with recommended conditions",
            ]
        elif overall == QualityRating.GOOD:
            recommendation = "Ready for synthesis. Good primer set quality."
            next_steps = [
                "Order primers for experimental validation",
                "Monitor coverage uniformity during amplification",
                "Consider backup primer designs if results are variable",
            ]
        elif overall == QualityRating.ACCEPTABLE:
            recommendation = "Consider optimization before synthesis."
            next_steps = [
                "Re-run optimization with different parameters",
                "Try background-aware optimization for better specificity",
                "Consider increasing primer pool size",
                "If time-critical, proceed with caution",
            ]
        elif overall == QualityRating.POOR:
            recommendation = "Optimization recommended before synthesis."
            next_steps = [
                "Review parameter settings (GC bounds, Tm range)",
                "Try different optimization method (dominating-set, background-aware)",
                "Increase max_primer to expand candidate pool",
                "Check if genome is suitable for SWGA (run analyze-genome)",
            ]
        else:  # CRITICAL
            recommendation = "Do not proceed. Significant issues detected."
            next_steps = [
                "Review genome suitability with analyze-genome",
                "Check parameter configuration with validate-params",
                "Consider if target genome is appropriate for SWGA",
                "Contact support if issues persist",
            ]

        return recommendation, next_steps

    def print_report(self, report: ResultsReport) -> None:
        """Print formatted report to console."""
        print("\n" + "=" * 60)
        print("PRIMER SET QUALITY ASSESSMENT")
        print("=" * 60)

        print(f"\nPrimer count: {report.primer_count}")
        print(f"Overall rating: {report.overall_rating.value}")

        if report.assessments:
            print("\n--- Metrics ---")
            for assessment in report.assessments:
                # `value` is the fraction the thresholds are stated in, so a
                # "%" metric has to be scaled to print. Gluing "%" onto
                # `:.2f` reported a fully covered genome as "1.00%" under a
                # line reading ">95% excellent".
                if assessment.unit == "%":
                    shown = f"{assessment.value:.1%}"
                elif len(assessment.unit) > 1 and assessment.unit.isalpha():
                    # A word-like unit ("score", "Gini") needs a separator;
                    # gluing it on printed "0.47score". A single-letter suffix
                    # ("x" for a ratio) is written closed up, as "73.55x".
                    shown = f"{assessment.value:.2f} {assessment.unit}"
                else:
                    shown = f"{assessment.value:.2f}{assessment.unit}"
                print(f"\n{assessment.name}: {shown}")
                print(f"  Rating: {assessment.rating.value}")
                print(f"  Context: {assessment.context}")
                print(f"  Thresholds: {assessment.threshold_info}")

        for note in report.notes:
            print(f"\nNote: {note}")

        if report.warnings:
            print("\n--- Warnings ---")
            for warning in report.warnings:
                print(f"  - {warning}")

        if report.enrichment_estimate:
            est = report.enrichment_estimate
            print(f"\n--- Predicted Enrichment ---")
            print(f"  Expected enrichment: {est['estimated_fold_enrichment']:.0f}-fold")
            print(f"  Mean amplification factor: {est['mean_amplification_factor']:.2f}")
            print(f"  Polymerase: {est['polymerase']} at {est['reaction_temp']}C")
            print(f"  Confidence: {est['confidence']}")
            print(f"  (Based on mechanistic model prediction)")

        print(f"\n--- Recommendation ---")
        print(f"  {report.recommendation}")

        print(f"\n--- Next Steps ---")
        for i, step in enumerate(report.next_steps, 1):
            print(f"  {i}. {step}")

        print()


def interpret_results(
    results_dir: str, verbose: bool = True, set_index: int | None = DEFAULT_SET_INDEX
) -> ResultsReport:
    """
    Interpret pipeline results.

    Args:
        results_dir: Path to results directory
        verbose: Print report to console

    Returns:
        ResultsReport with assessments and recommendations
    """
    interpreter = ResultsInterpreter(results_dir, set_index=set_index)
    report = interpreter.analyze()

    if verbose:
        interpreter.print_report(report)

    return report


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2:
        print("Usage: python results_interpreter.py <results_dir>")
        sys.exit(1)

    try:
        interpret_results(sys.argv[1])
    except FileNotFoundError as e:
        print(f"Error: {e}")
        sys.exit(1)
