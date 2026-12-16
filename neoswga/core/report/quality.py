"""
Quality grading system for SWGA primer sets.

Grades pipeline RESULTS using weighted metrics that emphasize experimental
outcome quality (coverage, specificity, uniformity):
- Coverage (35%) - fraction of target genome covered
- Specificity (30%) - target/background enrichment ratio
- Uniformity (20%) - evenness of primer binding distribution
- Thermodynamics (10%) - Tm consistency across primers
- Dimer Risk (5%) - worst primer-primer interaction energy

Note: This is distinct from the individual primer quality scorer
(integrated_quality_scorer.py) which uses different weights optimized
for evaluating primer candidates during selection (dimer=35%, 3'=25%,
strand=20%, thermo=15%, complexity=5%). The different weight profiles
reflect the different evaluation contexts: primer selection prioritizes
dimer avoidance, while result grading prioritizes coverage and specificity.
"""

import logging
from dataclasses import dataclass
from enum import Enum

from neoswga.core import quality_thresholds as _thresholds
from neoswga.core.report.metrics import PipelineMetrics

logger = logging.getLogger(__name__)


class QualityGrade(Enum):
    """Quality grade levels A-F."""

    A = "A"  # Excellent - ready for synthesis
    B = "B"  # Good - minor concerns
    C = "C"  # Acceptable - consider optimization
    D = "D"  # Poor - optimization recommended
    F = "F"  # Critical - do not proceed


@dataclass
class GradeComponent:
    """A single component of the quality grade."""

    name: str
    weight: float
    raw_value: float
    normalized_score: float  # 0-1 scale
    rating: str  # "Excellent", "Good", etc.
    description: str
    # False for a figure nothing measured. It is left out of the composite,
    # whose weights are renormalised over what was measured.
    measured: bool = True


@dataclass
class QualityAssessment:
    """Complete quality assessment with grade and components."""

    grade: QualityGrade
    composite_score: float  # 0-1 scale
    components: list[GradeComponent]
    recommendation: str
    recommendation_details: str
    considerations: list[str]


# Thresholds for each metric (values that achieve each rating level).
#
# Derived from `core.quality_thresholds` rather than restated here. This module
# and `results_interpreter` each carried their own copy and drifted: enrichment
# "excellent" was 500x here against 200x there, so `neoswga report` and
# `neoswga interpret` could grade one result differently. Both copies were also
# miscalibrated -- every published set in the validation suite, including the
# 120x winner, graded "poor" or "critical" on uniformity.
COVERAGE_THRESHOLDS = dict(_thresholds.COVERAGE)
ENRICHMENT_THRESHOLDS = dict(_thresholds.ENRICHMENT)

# Uniformity is measured by Gini (lower is better); this module reports
# `1 - Gini` as a uniformity score, so the shared Gini scale is inverted here.
UNIFORMITY_THRESHOLDS = _thresholds.as_uniformity_score(_thresholds.GINI)

TM_RANGE_THRESHOLDS = dict(_thresholds.TM_RANGE)

# Dimer risk thresholds (lower is better)
DIMER_THRESHOLDS = dict(_thresholds.DIMER_RISK)


def _safe_divide(numerator: float, denominator: float, default: float = 0.0) -> float:
    """Safe division that returns default on zero denominator."""
    if abs(denominator) < 1e-10:
        return default
    return numerator / denominator


def _rate_value(
    value: float, thresholds: dict[str, float], lower_is_better: bool = False
) -> tuple[str, float]:
    """
    Rate a value against thresholds.

    Returns:
        Tuple of (rating string, normalized score 0-1)
    """
    if lower_is_better:
        if value <= thresholds["excellent"]:
            return "Excellent", 1.0
        elif value <= thresholds["good"]:
            # Interpolate between excellent and good
            denom = thresholds["good"] - thresholds["excellent"]
            score = 0.75 + 0.25 * _safe_divide(thresholds["good"] - value, denom, 0.0)
            return "Good", score
        elif value <= thresholds["acceptable"]:
            denom = thresholds["acceptable"] - thresholds["good"]
            score = 0.50 + 0.25 * _safe_divide(thresholds["acceptable"] - value, denom, 0.0)
            return "Acceptable", score
        elif value <= thresholds["poor"]:
            denom = thresholds["poor"] - thresholds["acceptable"]
            score = 0.25 + 0.25 * _safe_divide(thresholds["poor"] - value, denom, 0.0)
            return "Poor", score
        else:
            # Critical range: score decreases as value exceeds poor threshold
            denom = thresholds["poor"] if thresholds["poor"] != 0 else 1.0
            excess_ratio = _safe_divide(value - thresholds["poor"], denom, 0.0)
            return "Critical", max(0.0, 0.25 * (1.0 - excess_ratio))
    else:
        if value >= thresholds["excellent"]:
            return "Excellent", 1.0
        elif value >= thresholds["good"]:
            denom = thresholds["excellent"] - thresholds["good"]
            score = 0.75 + 0.25 * _safe_divide(value - thresholds["good"], denom, 0.0)
            return "Good", score
        elif value >= thresholds["acceptable"]:
            denom = thresholds["good"] - thresholds["acceptable"]
            score = 0.50 + 0.25 * _safe_divide(value - thresholds["acceptable"], denom, 0.0)
            return "Acceptable", score
        elif value >= thresholds["poor"]:
            denom = thresholds["acceptable"] - thresholds["poor"]
            score = 0.25 + 0.25 * _safe_divide(value - thresholds["poor"], denom, 0.0)
            return "Poor", score
        else:
            # Critical range: score based on how far below poor threshold
            denom = thresholds["poor"] if thresholds["poor"] != 0 else 1.0
            return "Critical", max(0.0, 0.25 * _safe_divide(value, denom, 0.0))


def _score_to_grade(score: float) -> QualityGrade:
    """Convert composite score to letter grade."""
    if score >= 0.90:
        return QualityGrade.A
    elif score >= 0.75:
        return QualityGrade.B
    elif score >= 0.60:
        return QualityGrade.C
    elif score >= 0.40:
        return QualityGrade.D
    else:
        return QualityGrade.F


def _generate_recommendation(
    grade: QualityGrade,
    components: list[GradeComponent],
) -> tuple[str, str, list[str]]:
    """
    Generate recommendation based on grade and components.

    Returns:
        Tuple of (short recommendation, detailed recommendation, considerations)
    """
    considerations = []

    # Find weakest components
    weak_components = [c for c in components if c.measured and c.normalized_score < 0.6]

    for comp in weak_components:
        if comp.name == "Coverage":
            considerations.append(
                f"Coverage ({comp.raw_value:.1%}) is below target. "
                "Consider adding more primers or adjusting parameters."
            )
        elif comp.name == "Specificity":
            considerations.append(
                f"Enrichment ({comp.raw_value:.0f}x) could be improved. "
                "Consider background-aware optimization."
            )
        elif comp.name == "Uniformity":
            considerations.append(
                f"Binding uniformity (Gini={1-comp.raw_value:.2f}) shows clustering. "
                "Some regions may be under-amplified."
            )
        elif comp.name == "Thermodynamics":
            considerations.append(
                f"Tm range ({comp.raw_value:.1f}C) is wide. " "Consider tighter Tm filtering."
            )
        elif comp.name == "Dimer Risk":
            considerations.append(
                "Primer-dimer interactions detected. " "Monitor amplification efficiency."
            )

    # An axis nobody measured must not be spoken for. The composite is formed
    # over the measured components only (the renormalisation is correct), and
    # the text says so and names what is missing.
    unmeasured = [c for c in components if not c.measured]
    for comp in unmeasured:
        considerations.append(
            f"{comp.name} was not measured ({comp.weight:.0%} of the weight); "
            "the grade does not reflect it."
        )

    if grade == QualityGrade.A and unmeasured:
        short_rec = "PROCEED TO SYNTHESIS"
        detailed = (
            "The measured components of this primer set perform well. "
            "Specificity and the other measured properties suggest efficient "
            "selective amplification of target DNA."
        )
    elif grade == QualityGrade.A:
        short_rec = "PROCEED TO SYNTHESIS"
        detailed = (
            "This primer set demonstrates excellent performance across all metrics. "
            "The predicted coverage and specificity suggest efficient selective "
            "amplification of target DNA."
        )
    elif grade == QualityGrade.B:
        short_rec = "PROCEED WITH MONITORING"
        detailed = (
            "This primer set shows good overall quality with minor areas for "
            "potential improvement. Suitable for experimental validation."
        )
    elif grade == QualityGrade.C:
        short_rec = "CONSIDER OPTIMIZATION"
        detailed = (
            "This primer set has acceptable quality but shows moderate concerns. "
            "Consider re-running optimization or adjusting parameters before synthesis."
        )
    elif grade == QualityGrade.D:
        short_rec = "OPTIMIZATION RECOMMENDED"
        detailed = (
            "This primer set has significant quality issues. Optimization is "
            "strongly recommended before proceeding with synthesis."
        )
    else:  # F
        short_rec = "DO NOT PROCEED"
        detailed = (
            "This primer set has critical quality issues and is not suitable "
            "for SWGA. Review parameters and genome suitability."
        )

    if unmeasured:
        excluded = sum(c.weight for c in unmeasured)
        detailed += (
            " The composite was formed over the measured components only "
            f"({', '.join(c.name for c in unmeasured)} excluded, "
            f"{excluded:.0%} of the weight)."
        )

    return short_rec, detailed, considerations


def enrichment_display(enrichment: float) -> str:
    """An enrichment for display: the ratio, or what the sentinel means.

    `MAX_SELECTIVITY` (1e6) stands for "no background binding detected". The
    grade, the executive summary and this function say so; the technical
    report printed "1000000x" until 2026-11-24.
    """
    from neoswga.core.base_optimizer import MAX_SELECTIVITY

    if enrichment >= MAX_SELECTIVITY:
        return "no background binding detected"
    return f"{enrichment:.0f}x"


def uniformity_display(metrics) -> tuple[str, str, str]:
    """(Gini, uniformity score, assessment) as the report prints them.

    "not measured" when no primer has a measured Gini (Known Issue 9); it
    rendered as 0.000, perfectly even, until 2026-11-24.
    """
    gini = metrics.uniformity.max_gini if metrics.uniformity else None
    if gini is None:
        return (
            "not measured",
            "not measured",
            "Not measured - no primer has enough sites for a Gini index",
        )
    score = 1 - gini
    if score >= 0.85:
        assessment = "Excellent - highly uniform binding"
    elif score >= 0.7:
        assessment = "Good - mostly uniform binding"
    elif score >= 0.55:
        assessment = "Acceptable - some clustering"
    else:
        assessment = "Poor - significant clustering"
    return f"{gini:.3f}", f"{score:.1%}", assessment


def calculate_quality_grade(metrics: PipelineMetrics) -> QualityAssessment:
    """
    Calculate quality grade for a primer set.

    Uses weighted scoring:
    - Coverage: 35%
    - Specificity: 30%
    - Uniformity: 20%
    - Thermodynamics: 10%
    - Dimer Risk: 5%

    Args:
        metrics: PipelineMetrics from collect_pipeline_metrics()

    Returns:
        QualityAssessment with grade, score, and recommendations
    """
    components = []

    # Coverage (35%)
    coverage = metrics.coverage.overall_coverage if metrics.coverage else None
    if coverage is None:
        # No optimizer summary: nothing measured coverage. It stays in the
        # list, out of the composite.
        components.append(
            GradeComponent(
                name="Coverage",
                weight=0.35,
                raw_value=float("nan"),
                normalized_score=0.0,
                rating="Not measured",
                description="Not measured: no optimizer summary (run `neoswga optimize`)",
                measured=False,
            )
        )
    else:
        rating, score = _rate_value(coverage, COVERAGE_THRESHOLDS)
        components.append(
            GradeComponent(
                name="Coverage",
                weight=0.35,
                raw_value=coverage,
                normalized_score=score,
                rating=rating,
                description=f"{coverage:.1%} of target genome covered",
            )
        )

    # Specificity (30%)
    enrichment = metrics.specificity.enrichment_ratio if metrics.specificity else 0
    # Cap enrichment for scoring (very high values all get perfect score)
    capped_enrichment = min(enrichment, 1000)
    rating, score = _rate_value(capped_enrichment, ENRICHMENT_THRESHOLDS)

    # `MAX_SELECTIVITY` (1e6) is a sentinel meaning "no background binding was
    # detected", and `base_optimizer` says so where it is defined. Printing it
    # as "1000000x target/background enrichment" states a measurement nobody
    # made, and one no reaction could produce. `condition_sweep` already renders
    # the same sentinel as "no bg binding"; this now agrees with it.
    #
    # The GRADE is unchanged: no detectable host binding is the best available
    # outcome and still scores as such. Only the wording changes.
    from neoswga.core.base_optimizer import MAX_SELECTIVITY

    if enrichment >= MAX_SELECTIVITY:
        description = "no background binding detected"
    else:
        description = f"{enrichment:.0f}x target/background enrichment"

    components.append(
        GradeComponent(
            name="Specificity",
            weight=0.30,
            raw_value=enrichment,
            normalized_score=score,
            rating=rating,
            description=description,
        )
    )

    # Uniformity (20%)
    # Convert Gini to uniformity score (1 - Gini).
    #
    # Prefer the set-level Gini the optimizer measured. UNIFORMITY_THRESHOLDS
    # is derived from `quality_thresholds.GINI`, which is read off published
    # SETS; `max_gini` is the worst single primer in the set, which is a
    # different quantity and always the more pessimistic one.
    gini = 0.5
    if metrics.uniformity:
        if metrics.uniformity.measured_gini is not None:
            gini = metrics.uniformity.measured_gini
        else:
            gini = metrics.uniformity.max_gini
    if gini is None:
        # No primer had enough sites for a Gini (Known Issue 9). It read as
        # 0.0, perfectly even, and graded Excellent (2026-11-24).
        components.append(
            GradeComponent(
                name="Uniformity",
                weight=0.20,
                raw_value=float("nan"),
                normalized_score=0.0,
                rating="Not measured",
                description="Not measured: no primer has enough sites for a Gini index",
                measured=False,
            )
        )
    else:
        uniformity = 1.0 - gini
        rating, score = _rate_value(uniformity, UNIFORMITY_THRESHOLDS)
        components.append(
            GradeComponent(
                name="Uniformity",
                weight=0.20,
                raw_value=uniformity,
                normalized_score=score,
                rating=rating,
                description=f"Gini index {gini:.2f} (lower is more uniform)",
            )
        )

    # Thermodynamics (10%)
    tm_range = metrics.thermodynamics.tm_range if metrics.thermodynamics else 10.0
    rating, score = _rate_value(tm_range, TM_RANGE_THRESHOLDS, lower_is_better=True)
    components.append(
        GradeComponent(
            name="Thermodynamics",
            weight=0.10,
            raw_value=tm_range,
            normalized_score=score,
            rating=rating,
            description=f"Tm range {tm_range:.1f}C across primers",
        )
    )

    # Dimer Risk (5%)
    #
    # `dimer_score` is a POSITIVE 0-1 risk score, higher being worse. It is
    # filled from the `dimer_risk_score` column of step4_improved_df.csv by
    # report/metrics.py, and DIMER_THRESHOLDS is calibrated on that same 0-1
    # scale (excellent < 0.1 ... poor < 0.5).
    #
    # It used to be read as a free energy: the worst case was taken with min()
    # -- which on a positive scale selects the LEAST risky primer -- and then
    # divided by 10.0 on the assumption that -10 kcal/mol was significant risk.
    # Both errors pushed the same way, so every report understated dimer risk by
    # an order of magnitude. A set whose measured risk was 0.4667, which rates
    # "poor", was graded 0.0467 and printed "Excellent"; that set contained a
    # 10 bp heterodimer against a configured max_dimer_bp of 3.
    #
    # Clamped to [0, 1] rather than trusted: the column is produced on that
    # scale by every pipeline path (free energies travel separately, as
    # `hairpin_dg` and `self_dimer_dg`), so anything outside it is out of
    # contract and must not be able to grade well by accident.
    dimer_risk = 0.0
    if metrics.primers:
        worst = max((p.dimer_score for p in metrics.primers), default=0.0)
        dimer_risk = min(max(worst, 0.0), 1.0)
    rating, score = _rate_value(dimer_risk, DIMER_THRESHOLDS, lower_is_better=True)
    components.append(
        GradeComponent(
            name="Dimer Risk",
            weight=0.05,
            raw_value=dimer_risk,
            normalized_score=score,
            rating=rating,
            description="Primer-primer interaction risk",
        )
    )

    # Calculate composite score
    measured = [c for c in components if c.measured]
    composite = sum(c.weight * c.normalized_score for c in measured) / sum(
        c.weight for c in measured
    )

    # Get grade
    grade = _score_to_grade(composite)

    # Generate recommendation
    short_rec, detailed_rec, considerations = _generate_recommendation(grade, components)
    # The grade describes the panel; whether it may be ordered is `export`'s
    # gate, and the recommendation must not contradict it.
    blocked_reason = getattr(metrics, "blocked_reason", None)
    if blocked_reason:
        short_rec = "DO NOT ORDER"
        detailed_rec = f"Export refuses this directory: {blocked_reason}"

    return QualityAssessment(
        grade=grade,
        composite_score=composite,
        components=components,
        recommendation=short_rec,
        recommendation_details=detailed_rec,
        considerations=considerations,
    )


def format_grade_display(grade: QualityGrade) -> str:
    """Format grade for display with description."""
    descriptions = {
        QualityGrade.A: "Excellent",
        QualityGrade.B: "Good",
        QualityGrade.C: "Acceptable",
        QualityGrade.D: "Poor",
        QualityGrade.F: "Critical",
    }
    return f"{grade.value} ({descriptions[grade]})"
