"""Remaining standalone CLI handlers: start (workflow selector), suggest
(reaction conditions), analyze-coverage, predict-efficiency, and design (the
unified count-kmers -> filter -> score -> optimize runner).

Extracted from cli_unified.py. run_design composes the pipeline-step handlers,
which now live in neoswga.cli.pipeline.
"""

import json
import logging
import os
import sys

from neoswga.cli._common import (
    check_kmer_counter_available,
    collect_primers_from_args,
    design_circular,
    design_genomes,
    design_position_cache,
    merge_args_to_parameter,
    validate_params_json_file,
)
from neoswga.cli.pipeline import run_step1, run_step2, run_step3, run_step4
from neoswga.core.registry import polymerase_names as _polymerase_names
from neoswga.core.registry import views as _registry_views

logger = logging.getLogger(__name__)


def run_start(args):
    """Run interactive workflow selector"""
    from neoswga.core.workflow_selector import run_workflow_selector

    run_workflow_selector()


def _default_primer_length_for(polymerase: str) -> int:
    """Midpoint of the enzyme's primer-length range, from the registry.

    This read `get_polymerase_params(polymerase)["primer_length_range"]`, which
    returns the *mechanistic enzyme* parameters and has never carried that key,
    so `neoswga suggest --polymerase bst` exited 1 with "Missing required
    parameter". The range lives in the registry, which is where `parameter`,
    `param_validator` and the hybrid optimizer all read it.
    """
    from neoswga.core.registry import views as _views

    low, high = _views.primer_length_ranges().get((polymerase or "").lower(), (6, 12))
    return int((low + high) / 2)


def run_suggest(args):
    """Suggest optimal reaction conditions"""
    genome_gc = args.genome_gc

    # Calculate GC from genome file if provided
    if args.genome and not genome_gc:
        from neoswga.core.genome_analysis import calculate_genome_gc

        try:
            genome_gc = calculate_genome_gc(args.genome)
            logger.info(f"Calculated GC content: {genome_gc:.1%}")
        except FileNotFoundError:
            logger.error(f"Genome file not found: {args.genome}")
            sys.exit(1)

    # K-mer range suggestion: emit a recommended (min_k, max_k) based on
    # genome size + GC + polymerase, then exit. Complements the warning in
    # get_params() by giving the user a direct answer.
    if getattr(args, "kmer_range", False):
        from neoswga.core.condition_suggester import suggest_kmer_range
        from neoswga.core.genome_io import GenomeLoader

        genome_size = getattr(args, "genome_size", None)
        if genome_size is None and getattr(args, "genome", None):
            try:
                sequence = GenomeLoader().load_genome(args.genome, return_stats=False)
                genome_size = len(sequence)
            except Exception as e:
                logger.error(f"Could not read genome size from {args.genome}: {e}")
                sys.exit(1)
        if genome_size is None:
            logger.error("--kmer-range requires --genome-size or --genome")
            sys.exit(1)

        polymerase = getattr(args, "polymerase", "phi29")
        min_k, max_k = suggest_kmer_range(
            genome_size,
            gc=genome_gc,
            polymerase=polymerase,
        )
        print(
            f"Recommended k-mer range for {genome_size:,} bp, "
            f"GC={genome_gc if genome_gc is not None else 'unknown'}, "
            f"polymerase={polymerase}:"
        )
        print(f"  min_k = {min_k}")
        print(f"  max_k = {max_k}")
        print(f"\nAdd to params.json:")
        print(f'  "min_k": {min_k},')
        print(f'  "max_k": {max_k}')
        return

    # Condition sweep mode
    if getattr(args, "sweep", False):
        from neoswga.core.condition_suggester import sweep_conditions

        primer_length = args.primer_length
        if primer_length is None:
            # Default primer length by polymerase type
            polymerase = getattr(args, "polymerase", "phi29")
            # Scalar suggested length - distinct from the (min_k, max_k) design
            # window in POLYMERASE_PRIMER_LENGTHS.
            primer_length_defaults = _registry_views.default_primer_lengths()
            primer_length = primer_length_defaults.get(polymerase, 10)
        if genome_gc is None:
            genome_gc = 0.5
            logger.info("No GC content provided, using default 50%")
        sweep_conditions(
            genome_gc=genome_gc,
            primer_length=primer_length,
            polymerase=getattr(args, "polymerase", "phi29"),
            output_path=getattr(args, "output", None),
            verbose=True,
        )
        return

    if genome_gc is None and args.primer_length is None:
        logger.error("Provide at least --genome-gc or --genome or --primer-length")
        sys.exit(1)

    # Use advanced optimizer if requested or if polymerase/optimize-for specified
    use_optimizer = getattr(args, "use_optimizer", False)
    polymerase = getattr(args, "polymerase", "phi29")
    optimize_for = getattr(args, "optimize_for", "amplification")

    if use_optimizer or polymerase != "phi29" or optimize_for != "amplification":
        # Use new AdditiveOptimizer
        from neoswga.core.additive_optimizer import AdditiveOptimizer

        # Determine primer length if not provided
        primer_length = args.primer_length
        if primer_length is None:
            primer_length = _default_primer_length_for(polymerase)
            logger.info(f"Using default primer length for {polymerase}: {primer_length}bp")

        # Default GC if not provided
        if genome_gc is None:
            genome_gc = 0.5
            logger.info("No GC content provided, using default 50%")

        optimizer = AdditiveOptimizer(polymerase=polymerase)
        recommendation = optimizer.optimize(
            primer_length=primer_length,
            template_gc=genome_gc,
            optimize_for=optimize_for,
        )

        # Print detailed recommendation
        print(recommendation.summary())

    else:
        # Use original suggest_conditions for backward compatibility
        from neoswga.core.condition_suggester import suggest_conditions

        suggest_conditions(
            genome_gc=genome_gc,
            primer_length=args.primer_length,
            context=args.context,
            verbose=True,
        )


# Analysis handlers live in neoswga.cli.analysis (re-exported for dispatch).

# Simulation handlers live in neoswga.cli.simulate (re-exported for dispatch).

# =========================================================================
# CATEGORY 3: Handler functions for pipeline orphaned features
# =========================================================================


def _no_contig_matched_advice(fg_prefixes):
    """What to tell a user whose prefixes matched no BAM contig.

    The old text said only "Map one explicitly with --contig-alias
    FG=BAMCONTIG", and for a MULTI-RECORD reference following that advice
    walked the user into a worse place than the one they were in. A prefix is
    a FASTA file and `fg_seq_lengths` is the concatenated total across all its
    records, so an alias binding the file to one contig then asked for depth
    over the whole concatenation. On the shipped
    `tests/validation/genomes/params.json` -- Prevotella, two chromosomes,
    3,168,282 bp total -- `--contig-alias prevotella=NC_014370.1` bound
    (a length disagreement only warns) and produced 1,796,408 real values
    followed by 1,371,874 fabricated zeros, 43.3% of the array.

    `_require_contig_covers` now refuses that, so the advice leads to a
    refusal rather than a wrong answer. This makes it lead to neither:
    `calibrate-reach` matches a prefix to ONE contig and cannot describe a
    multi-record reference at all, so say that instead of suggesting a flag
    that cannot help.

    Record counting reads header lines only.
    """
    from neoswga.core import parameter
    from neoswga.core.reference_layout import read_layout

    multi = []
    # The truncation is deliberate. These are parallel in a well-formed
    # config, but this runs while REPORTING a failure and the config may be
    # the thing that is wrong; `fg_genomes` can also be absent, which the
    # `or []` turns into a shorter sequence. Pairing as far as both go and
    # saying nothing about the rest is right here, because raising would
    # replace a useful message with a traceback about the message.
    genomes = getattr(parameter, "fg_genomes", None) or []
    for prefix, genome in zip(fg_prefixes, genomes, strict=False):
        try:
            layout = read_layout(genome, prefix=prefix)
        except Exception:  # unreadable here is reported by the steps that need it
            continue
        if len(layout.records) > 1:
            multi.append(f"{os.path.basename(genome)} ({len(layout.records)} records)")

    if multi:
        return (
            "No BAM contig could be matched to a foreground prefix, and these "
            "references hold more than one record: " + ", ".join(multi) + ".\n"
            "calibrate-reach matches a prefix -- a FASTA FILE -- to a single "
            "BAM contig, so it cannot describe a multi-record reference: the "
            "configured length is the concatenation of every record, while a "
            "contig is one of them. --contig-alias will not help here and is "
            "refused rather than padding the difference with zero depth.\n"
            "Fit the reach against a single-record reference instead."
        )
    return (
        "No BAM contig could be matched to a foreground prefix. "
        "Map one explicitly with --contig-alias FG=BAMCONTIG."
    )


def run_calibrate_reach(args):
    """Estimate the per-primer coverage reach from real sequencing depth.

    The reach decides both what coverage is reported and which primers get
    selected, and neither published convention is measured: swga 2.0 uses
    phi29's ~70 kb single-molecule processivity, and NeoSWGA's ~3 kb default is
    derived from inter-primer spacings that designers chose. A BAM from an SWGA
    run using these primers contains the answer, because depth falls away from
    binding sites on the length scale of the reach.

    Read-only. Prints the whole grid rather than one number, because a flat
    optimum means the data cannot separate 3 kb from 20 kb and should not be
    reported as though it could.
    """
    import json as json_module
    import os

    from neoswga.core import parameter
    from neoswga.core import pipeline as core_pipeline
    from neoswga.core.bam_coverage import compute_bam_depth, match_contigs, open_alignment
    from neoswga.core.position_cache import PositionCache
    from neoswga.core.reach_calibration import fit_reach, format_reach_table

    primers = collect_primers_from_args(
        getattr(args, "primers", None),
        getattr(args, "primers_file", None),
        name="primer",
    )

    validate_params_json_file(args.json_file)
    merge_args_to_parameter(args, parameter, ["json_file"])
    core_pipeline._initialize()

    fg_prefixes = core_pipeline.fg_prefixes
    fg_seq_lengths = core_pipeline.fg_seq_lengths

    aliases = {}
    for item in getattr(args, "contig_alias", None) or []:
        if "=" in item:
            key, value = item.split("=", 1)
            aliases[key] = value

    # Through `open_alignment` like every other read, so a missing file, a
    # FASTQ handed to --bam or an unresolvable CRAM reference all say the same
    # actionable thing here as they do elsewhere. Header only, so no index.
    with open_alignment(args.bam, require_index=False, reference=args.reference) as bam:
        contig_map = match_contigs(
            list(bam.references),
            list(bam.lengths),
            fg_prefixes,
            fg_seq_lengths,
            aliases=aliases or None,
        )
    if not contig_map:
        raise SystemExit(_no_contig_matched_advice(fg_prefixes))

    # Fit on the longest matched contig: the estimate is a length-scale, and a
    # short contig cannot distinguish reaches comparable to its own size.
    prefix = max(contig_map, key=lambda p: fg_seq_lengths[fg_prefixes.index(p)])
    contig = contig_map[prefix]
    length = fg_seq_lengths[fg_prefixes.index(prefix)]

    cache = PositionCache([prefix], list(dict.fromkeys(primers)))
    positions = sorted(
        {int(x) for p in primers for x in cache.get_positions(prefix, p, strand="both")}
    )
    if not positions:
        raise SystemExit(
            f"None of the {len(primers)} primers bind {prefix}. Reach cannot be "
            f"fitted without binding sites; check the primers and params.json."
        )

    logger.info(f"Fitting reach on {prefix} ({contig}, {length:,} bp, {len(positions)} sites)")
    depth = compute_bam_depth(args.bam, contig, length, reference=args.reference)
    # A prefix is one FASTA file, so its coordinate space may concatenate
    # several records. Bins must not straddle a join, and the kernel may only
    # wrap when there is exactly one molecule for it to wrap around.
    record_starts = cache.get_record_starts(prefix)
    fit = fit_reach(
        depth,
        positions,
        contig=contig,
        record_starts=record_starts,
        circular=bool(getattr(parameter, "fg_circular", False)) and len(record_starts) <= 1,
    )

    print(format_reach_table(fit))

    output = getattr(args, "output", None)
    if output:
        os.makedirs(os.path.dirname(output) or ".", exist_ok=True)
        with open(output, "w") as handle:
            json_module.dump(fit.to_dict(), handle, indent=2)
        logger.info(f"Wrote {output}")
    return 0 if fit.informative else 1


def run_analyze_coverage(args):
    """Read-only coverage-gap report from in-silico binding sites + optional BAM.

    Computes in-silico gaps for the given primer set, optionally merges low
    sequencing-depth regions from a mapped BAM, and writes the merged gaps as
    BED + JSON (plus an in-silico binding-density BedGraph). No optimizer runs.
    """
    import json as json_module

    from neoswga.core import parameter
    from neoswga.core import pipeline as core_pipeline
    from neoswga.core.export import export_gaps_to_bed
    from neoswga.core.primer_expansion import PrimerExpander

    quiet = getattr(args, "quiet", False)

    primers = collect_primers_from_args(
        getattr(args, "primers", None),
        getattr(args, "primers_file", None),
        name="primer",
        allow_empty=True,
    )

    validate_params_json_file(args.json_file)
    merge_args_to_parameter(args, parameter, ["json_file"])
    core_pipeline._initialize()

    fg_prefixes = core_pipeline.fg_prefixes
    fg_seq_lengths = core_pipeline.fg_seq_lengths
    bg_prefixes = core_pipeline.bg_prefixes
    bg_seq_lengths = core_pipeline.bg_seq_lengths

    # Built over the background prefixes too. `get_positions` answers a
    # prefix the cache was not built over with an empty array, silently, so an
    # fg-only cache made every background lookup below read zero -- which is
    # indistinguishable downstream from a perfectly specific panel.
    # Scans primers the index does not hold; see `design_position_cache`.
    cache = design_position_cache(
        fg_prefixes + bg_prefixes,
        list(set(primers)),
        design_genomes(parameter),
        design_circular(parameter),
    )
    expander = PrimerExpander(
        position_cache=cache,
        fg_prefixes=fg_prefixes,
        fg_seq_lengths=fg_seq_lengths,
        bg_prefixes=bg_prefixes,
        bg_seq_lengths=bg_seq_lengths,
    )

    bam_gaps_list = None
    if getattr(args, "bam", None):
        from neoswga.core.bam_coverage import bam_gaps
        from neoswga.core.depth_policy import DepthPolicy

        # One object, passed to the measurement and then recorded. Built
        # fresh at the record site it asserted what ran rather than reporting
        # it, which is true only while nothing can configure a policy.
        depth_policy = DepthPolicy()

        aliases = {}
        for item in getattr(args, "contig_alias", None) or []:
            if "=" in item:
                k, v = item.split("=", 1)
                aliases[k] = v
        fg_circular = bool(getattr(parameter, "fg_circular", False))
        try:
            bam_gaps_list = bam_gaps(
                args.bam,
                fg_prefixes,
                fg_seq_lengths,
                min_depth=args.min_depth,
                min_gap_size=args.min_gap_size,
                circular=fg_circular,
                contig_aliases=aliases or None,
                reference=getattr(args, "reference", None),
                policy=depth_policy,
                # Finding F8: a prefix is a FASTA file, not a contig, so
                # without the layout a multi-record reference matches nothing.
                fg_genomes=getattr(parameter, "fg_genomes", None),
            )
        except RuntimeError as e:
            logger.error(str(e))
            sys.exit(1)
        if not quiet:
            logger.info(f"BAM low-depth gaps: {len(bam_gaps_list)}")

    gaps = expander.identify_gaps(
        primers,
        min_gap_size=args.min_gap_size,
        extra_gaps=bam_gaps_list,
        merge=True,
    )

    os.makedirs(args.output, exist_ok=True)
    export_gaps_to_bed(gaps, os.path.join(args.output, "coverage_gaps.bed"))
    with open(os.path.join(args.output, "coverage_gaps.json"), "w") as f:
        json_module.dump(
            {
                "n_gaps": len(gaps),
                "min_depth": args.min_depth,
                "min_gap_size": args.min_gap_size,
                "used_bam": bool(getattr(args, "bam", None)),
                # A breadth figure means nothing without the rule that
                # produced it, and two runs under different rules are not
                # comparable. See `core/depth_policy.py`.
                "depth_policy": (depth_policy.to_dict() if getattr(args, "bam", None) else None),
                "gaps": [
                    {"chromosome": g.chromosome, "start": g.start, "end": g.end, "size": g.size}
                    for g in gaps
                ],
            },
            f,
            indent=2,
        )

    # In-silico binding-density BedGraph (per foreground prefix) so the primer
    # binding distribution can be inspected alongside the gaps in a browser.
    if primers:
        from neoswga.core.export import export_to_bedgraph

        for prefix, length in zip(fg_prefixes, fg_seq_lengths, strict=True):
            positions = {}
            for p in primers:
                sites = []
                for pos in cache.get_positions(prefix, p, "forward"):
                    sites.append((int(pos), "forward"))
                for pos in cache.get_positions(prefix, p, "reverse"):
                    sites.append((int(pos), "reverse"))
                positions[p] = sites
            base = os.path.basename(prefix) or "genome"
            export_to_bedgraph(
                primers,
                positions,
                base,
                length,
                os.path.join(args.output, f"{base}_binding_density.bedgraph"),
            )

    if not quiet:
        logger.info(f"Found {len(gaps)} coverage gap(s); wrote BED + JSON to {args.output}")
        for g in gaps[:10]:
            logger.info(f"  {g.chromosome}: {g.start:,}-{g.end:,} ({g.size:,} bp)")


# Set-editing handlers live in neoswga.cli.iterate (re-exported for dispatch).


def run_predict_efficiency(args):
    """
    Predict efficiency of primer set before synthesis.

    Provides unified confidence score with SYNTHESIZE/CAUTION/DO_NOT_SYNTHESIZE
    recommendation.
    """
    import json as json_module

    from neoswga.core import parameter
    from neoswga.core import pipeline as core_pipeline
    from neoswga.core.efficiency_predictor import EfficiencyPredictor
    from neoswga.core.experimental_tracker import ExperimentalTracker
    from neoswga.core.position_cache import PositionCache

    quiet = getattr(args, "quiet", False)

    if not quiet:
        logger.info("Primer Set Efficiency Prediction")
        logger.info("=" * 60)

    # Load and validate primers using consolidated helper
    primers = collect_primers_from_args(
        cli_primers=args.primers,
        primers_file=args.primers_file,
        name="primer",
        allow_empty=False,  # Must provide at least one primer
    )

    if not quiet:
        logger.info(f"Evaluating {len(primers)} primers")

    # Set json_file for pipeline initialization
    merge_args_to_parameter(args, parameter, ["json_file"])

    try:
        # Initialize pipeline to get genome info
        if not quiet:
            logger.info("Initializing pipeline...")
        core_pipeline._initialize()

        fg_prefixes = core_pipeline.fg_prefixes
        bg_prefixes = core_pipeline.bg_prefixes
        fg_seq_lengths = core_pipeline.fg_seq_lengths
        bg_seq_lengths = core_pipeline.bg_seq_lengths

        # Initialize position cache
        if not quiet:
            logger.info("Loading position data...")
        # Built over the background prefixes too. `get_positions` answers a
        # prefix the cache was not built over with an empty array, silently, so an
        # fg-only cache made every background lookup below read zero -- which is
        # indistinguishable downstream from a perfectly specific panel.
        cache = PositionCache(fg_prefixes + bg_prefixes, primers)

        # Load genome sequence if simulation requested
        genome_sequence = None
        if args.run_simulation:
            fg_genomes = getattr(parameter, "fg_genomes", [])
            if fg_genomes:
                if not quiet:
                    logger.info("Loading genome for simulation...")
                from neoswga.core.genome_io import read_genome

                genome_sequence = read_genome(fg_genomes[0])

        # Create predictor
        predictor = EfficiencyPredictor(
            position_cache=cache,
            fg_prefixes=fg_prefixes,
            fg_seq_lengths=fg_seq_lengths,
            bg_prefixes=bg_prefixes,
            bg_seq_lengths=bg_seq_lengths,
        )

        # Run prediction
        result = predictor.predict(
            primers=primers,
            run_simulation=args.run_simulation,
            genome_sequence=genome_sequence,
            verbose=not quiet,
        )

        # Track prediction if requested
        if args.track:
            tracker = ExperimentalTracker()
            exp_id = tracker.record_prediction(
                primer_set=primers,
                prediction=result,
            )
            if not quiet:
                logger.info(f"\nPrediction tracked: {exp_id}")
                logger.info("Record experimental outcomes manually for future reference.")

        # Save result if output specified
        if args.output:
            with open(args.output, "w") as f:
                json_module.dump(result.to_dict(), f, indent=2)
            if not quiet:
                logger.info(f"\nResults saved to: {args.output}")

        # Print summary
        if not quiet:
            logger.info("")
            logger.info("=" * 60)
            logger.info("PREDICTION RESULT")
            logger.info("=" * 60)
            logger.info(
                f"Confidence: {result.confidence_score:.2f} ({result.recommendation.value})"
            )
            logger.info(f"")
            logger.info(f"Predicted enrichment: {result.predicted_enrichment:.0f}x")
            logger.info(
                f"  95% CI: {result.enrichment_ci_low:.0f}x - {result.enrichment_ci_high:.0f}x"
            )
            logger.info(f"Predicted coverage: {result.predicted_coverage:.1%}")
            logger.info(f"")
            logger.info(f"Component scores:")
            logger.info(f"  ML score: {result.ml_score:.2f}")
            logger.info(f"  Network score: {result.network_score:.2f}")
            if result.simulation_score is not None:
                logger.info(f"  Simulation score: {result.simulation_score:.2f}")

            if result.limiting_factors:
                logger.info(f"")
                logger.info("Limiting factors:")
                for factor in result.limiting_factors:
                    logger.info(f"  - {factor}")

            if result.improvement_suggestions:
                logger.info(f"")
                logger.info("Suggestions:")
                for suggestion in result.improvement_suggestions:
                    logger.info(f"  - {suggestion}")

    except Exception as e:
        logger.error(f"Prediction failed: {e}")
        import traceback

        traceback.print_exc()
        sys.exit(1)


# Registry / library handlers live in neoswga.cli.registry (re-exported for
# the dispatch table and external importers).

# =========================================================================
# UNIFIED: Complete pipeline handler
# =========================================================================


def _apply_design_defaults(args):
    """Back-fill the step-4 attributes the `design` subparser does not define.

    Every value here must be what `optimize` resolves when the matching flag is
    absent. A real value where `optimize` has None is a default that beats
    params.json (Known Issue 8).
    """
    # Ensure optimize-specific attributes exist on args namespace
    # (the design subparser doesn't define these but run_step4 needs them)
    optimize_defaults = {
        # None, so `resolve_optimization_method` falls through to
        # params.json. Hardcoding "hybrid" here pinned the one-shot
        # `design` path to it from a second, independent direction.
        "optimization_method": None,
        "num_primers": None,
        "iterations": None,
        "max_sets": None,
        "no_background": False,
        "use_mechanistic_model": False,
        # None, as on `optimize`. `run_step4` reads any weight above zero as a
        # request for the mechanistic model, so 0.3 here switched it on for
        # every `design` run and left it off for `optimize` on the same file.
        "mechanistic_weight": None,
        # The name `run_step4` reads; `validate_with_simulation` was read by
        # nothing on this path.
        "validate_simulation": False,
        "method_guide": False,
        "no_bg_prefilter": False,
        "strategy": None,
        "use_position_cache": True,
        "use_background_filter": False,
        "enable_qa": False,
        # The set-size flags are registered on the design subparser, so a user
        # who passes one gets it and the `hasattr` guard below leaves it alone.
        # These remain for a caller that builds an args namespace by hand.
        "show_frontier": False,
        "quick_estimate": False,
        "min_fg_bg_ratio": None,
        "template_gc": None,
    }
    for attr, default in optimize_defaults.items():
        if not hasattr(args, attr):
            setattr(args, attr, default)


def _design_step_begins(args, number, name, start_step, stop_step):
    """Whether `design` runs step `number`; if so, name it and check upstream.

    A step starting mid-pipeline refuses after an upstream failure, as the
    standalone command does.
    """
    if not start_step <= number <= stop_step:
        return False
    from neoswga.cli._failure import refuse_after_upstream_failure, refuse_stale_candidates

    args.current_step = name
    if number >= 3:
        refuse_after_upstream_failure(args, name)
    if number == 4:
        refuse_stale_candidates(args)
    logger.info("=" * 80)
    logger.info(f"{name.upper()}: design step {number} of 4")
    logger.info("=" * 80)
    return True


def _design_step_ends(args):
    """Clear a failure record this step left in an earlier run."""
    from neoswga.cli._failure import _pipeline_directory, clear_failure_artifact

    directory = _pipeline_directory(getattr(args, "json_file", None))
    clear_failure_artifact(directory, stage=args.current_step)


def _refuse_preset_without_filter(args, start_step, stop_step):
    """Refuse `--preset` on a `design` run that does not include step 2.

    Step 2 applies the preset, and steps 3 and 4 of the same run read the
    reaction it set. Without step 2 the preset would reach nothing, or, from
    step 3 on, would score and screen a pool that `filter` built under the
    reaction in params.json.
    """
    preset = getattr(args, "preset", None)
    if not preset or start_step <= 2 <= stop_step:
        return
    logger.error(
        "`design --preset %s` needs step 2 in the run: the preset configures "
        "filtering, and this run covers steps %d to %d. Run from step 2 or "
        "earlier, or put the preset's values in params.json "
        "(`neoswga show-presets` lists them).",
        preset,
        start_step,
        stop_step,
    )
    sys.exit(1)


def run_design(args):
    """Run complete primer design pipeline (all 4 steps)"""
    check_kmer_counter_available(getattr(args, "json_file", None))
    logger.info("Running complete primer design pipeline")

    # `--multi-genome` called `multi_genome_pipeline.design_pan_genome_primers`,
    # which has never existed in this package: the call site was its only
    # occurrence. Run on 2026-10-02 against the bundled plasmid example, the
    # flag printed an AttributeError traceback and exited 1, after the handler
    # had already logged "Multi-genome mode enabled for 2 genomes".
    #
    # It is a refusal rather than a repair because the supported route exists and
    # is the one the four steps implement: several foreground genomes in
    # params.json, aggregated as `core/filter.py` aggregates them (counts summed
    # over summed length) and reported per target by `optimize`. Building a
    # second pan-genome path on `multi_genome_pipeline` would aggregate
    # differently again -- it takes the mean over targets and the maximum over
    # backgrounds, reads no params.json, and reaches no optimizer or position
    # cache.
    if getattr(args, "multi_genome", None):
        logger.error(
            "`design --multi-genome` is not implemented: it called a pan-genome "
            "entry point that does not exist in this package, and it never ran.\n"
            "The supported route for several target genomes is params.json:\n"
            '    "fg_genomes": [%s]\n'
            "with one `fg_prefixes` entry per genome. Then run `neoswga design "
            "-j params.json`; `optimize` reports `per_target_coverage` for each "
            "target separately, and `neoswga evaluate-set --from-results DIR` "
            "measures a delivered set against each target and host on its own.",
            ", ".join(repr(str(path)) for path in args.multi_genome),
        )
        sys.exit(1)

    # Determine which steps to run
    start_step = getattr(args, "start_from", None) or 1
    stop_step = getattr(args, "stop_at", None) or 4

    if start_step > stop_step:
        logger.error("--start-from must be <= --stop-at")
        sys.exit(1)

    _refuse_preset_without_filter(args, start_step, stop_step)

    logger.info(f"Running steps {start_step} through {stop_step}")

    _apply_design_defaults(args)

    # Each step runs under its own name, so a failure record says which step
    # failed. The calls stay explicit: `test_every_cli_option_has_an_effect`
    # follows handlers by name.
    try:
        if _design_step_begins(args, 1, "count-kmers", start_step, stop_step):
            run_step1(args)
            _design_step_ends(args)
        if _design_step_begins(args, 2, "filter", start_step, stop_step):
            run_step2(args)
            _design_step_ends(args)
        if _design_step_begins(args, 3, "prepare-candidates", start_step, stop_step):
            run_step3(args)
            _design_step_ends(args)
        if _design_step_begins(args, 4, "optimize", start_step, stop_step):
            run_step4(args)  # clears every record itself on success

        logger.info("=" * 80)
        logger.info("Pipeline complete!")
        logger.info("=" * 80)

    except Exception as e:
        # Re-raised, not exited: the command boundary writes the failure record
        # under `args.current_step`. Exiting here, as this did until 2026-11-23,
        # left no record, and `export` then shipped the previous run's panel.
        logger.error(f"Pipeline failed at step {getattr(args, 'current_step', '?')}: {e}")
        raise


def _add_calibrate_reach_parser(subparsers):
    """Parser for `calibrate-reach`, extracted to keep `add_parsers` in budget."""
    parser = subparsers.add_parser(
        "calibrate-reach",
        help="Estimate the per-primer coverage reach from real sequencing "
        "depth (BAM), instead of assuming the polymerase default. Read-only.",
    )
    parser.add_argument("-j", "--json-file", required=True, help="Parameters JSON file")
    parser.add_argument(
        "--primers", nargs="+", help="Primers used in the reaction that produced the BAM."
    )
    parser.add_argument("--primers-file", help="File with those primers (one per line).")
    parser.add_argument(
        "--bam",
        required=True,
        help="BAM from an SWGA reaction using these primers, mapped to the "
        "target genome. Requires the [bam] extra.",
    )
    parser.add_argument(
        "--reference",
        help="FASTA the reads were aligned to. Required only for a CRAM, which stores differences from a reference rather than sequence and cannot be decoded without it.",
    )
    parser.add_argument(
        "--contig-alias",
        action="append",
        default=None,
        metavar="FG=BAMCONTIG",
        help="Map a foreground reference to a BAM contig when their names differ. The key is a FASTA RECORD name, or the prefix/basename when the reference holds one record. Repeatable.",
    )
    parser.add_argument("--output", "-o", help="Write the fit as JSON to this path.")
    parser.add_argument("--quiet", "-q", action="store_true", help="Suppress progress output")


def _add_design_parser(subparsers):
    """Register the one-shot `design` command.

    Extracted from ``add_parsers`` unchanged, to keep that function inside
    its length budget. `design` is the largest single parser block there.
    """
    from neoswga.cli._common import add_common_options

    design_parser = subparsers.add_parser(
        "design", help="Run complete primer design pipeline (all 4 steps sequentially)"
    )
    add_common_options(design_parser)

    # Kept only so the refusal can name the supported route; see `run_design`.
    # `--min-coverage` went with it: it fed the same absent entry point and
    # nothing else on this path ever read it, so it is gone rather than accepted
    # and ignored (Known Issue 8).
    design_parser.add_argument(
        "--multi-genome",
        nargs="+",
        metavar="GENOME",
        help="Not implemented; refuses and names the supported route. Several "
        "target genomes go in params.json as fg_genomes with one fg_prefixes "
        "entry each.",
    )

    # Step control
    design_parser.add_argument(
        "--start-from",
        type=int,
        choices=[1, 2, 3, 4],
        help="Start from step: 1=count-kmers, 2=filter, 3=score, 4=optimize",
    )
    design_parser.add_argument(
        "--stop-at",
        type=int,
        choices=[1, 2, 3, 4],
        help="Stop at step: 1=count-kmers, 2=filter, 3=score, 4=optimize",
    )

    # The reaction, as on `filter`. Step 2 applies it, and steps 3 and 4 read
    # the reaction globals it set: `_initialize` loads params.json once per
    # process. A run that skips step 2 is refused in `run_design`.
    from neoswga.cli._common import PRESET_NAMES

    design_parser.add_argument(
        "--preset",
        choices=PRESET_NAMES,
        help="Reaction conditions preset, as on filter. Applied at step 2 and "
        "used by steps 3 and 4 of the same run; refused when the run does not "
        "include step 2.",
    )

    # Size, method and seed, as on `optimize`. `run_step4` reads all three off
    # the shared namespace and `design_request_for_run` overlays them, so a
    # `design` run records the same request as the equivalent `optimize` one.
    # The method choices are copied from the optimize parser so the two lists
    # cannot drift (2026-11-24).
    from neoswga.cli._common import positive_int

    optimize_methods = next(
        a.choices
        for a in subparsers.choices["optimize"]._actions
        if a.dest == "optimization_method"
    )
    design_select_group = design_parser.add_argument_group("Selection")
    design_select_group.add_argument(
        "-m",
        "--optimization-method",
        choices=optimize_methods,
        default=None,
        help="Optimization method (default: params.json, else hybrid); as on optimize",
    )
    design_select_group.add_argument(
        "-n",
        "--num-primers",
        type=positive_int,
        help="Number of primers to select (default: from params.json or 6)",
    )
    design_select_group.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Random seed for steps 3 and 4 (default: params.json seed, else unseeded)",
    )

    # Set size. These reach `run_step4`, which is what `design` calls for step
    # 4, but the design subparser did not define them and the defaults
    # namespace below fixed auto_size False, so a one-shot user had no route to
    # either. Registering them here is sufficient: that loop guards on
    # `hasattr`, so a flag the user passed is left alone.
    design_size_group = design_parser.add_argument_group("Set Size & Application")
    design_size_group.add_argument(
        "--auto-size",
        action="store_true",
        help="Estimate the primer count needed to reach the application "
        "profile's target coverage under the configured chemistry, and use "
        "it instead of num_primers. This is a coverage estimate: it does not "
        "read the candidate pool and does not weigh specificity. Capped at 20.",
    )
    design_size_group.add_argument(
        "--show-frontier",
        action="store_true",
        help="Build a coverage against fg/bg ratio frontier over the candidate "
        "pool from 4 to 20 primers and report where the trade-off sits.",
    )
    design_size_group.add_argument(
        "--quick-estimate",
        action="store_true",
        help="Use quick estimation only for --auto-size (skip full "
        "optimization at multiple sizes)",
    )
    design_size_group.add_argument(
        "--application",
        type=str,
        choices=["balanced", "discovery", "clinical", "enrichment", "metagenomics"],
        default="enrichment",
        help="Application profile: balanced, discovery (maximize sensitivity), "
        "clinical (minimize false positives), enrichment (balanced, the "
        "default), metagenomics (capture diversity). Drives --auto-size and "
        "tunes normalized_score weights.",
    )
    design_size_group.add_argument(
        "--min-fg-bg-ratio",
        type=float,
        help="Minimum foreground/background binding site ratio. Overrides the "
        "application profile default.",
    )
    design_size_group.add_argument(
        "--template-gc",
        type=float,
        help="Template genome GC content (0-1). Auto-detected if not specified.",
    )


def add_parsers(subparsers):
    """Register this group's subcommands on the shared subparsers object.

    Called by neoswga.cli_unified.create_parser(). Extracted from the former
    monolithic create_parser() so each command group owns its argparse setup
    next to its handlers.
    """
    import argparse  # noqa: F401  (used by some command blocks)

    from neoswga.cli._common import add_common_options  # noqa: F401

    _add_design_parser(subparsers)

    # =========================================================================
    # UTILITY: Build background filter
    # =========================================================================

    subparsers.add_parser(
        "start",
        help="Interactive menu to discover and launch neoswga features. "
        "If you already know you want to create a params.json for a "
        "specific genome, use `neoswga init -g GENOME` directly.",
    )

    # =========================================================================
    # SETUP: Suggest reaction conditions
    # =========================================================================

    suggest_parser = subparsers.add_parser(
        "suggest", help="Suggest optimal reaction conditions based on genome and primer length"
    )
    suggest_parser.add_argument(
        "--genome-gc", type=float, help="Target genome GC content (0-1, e.g., 0.65 for 65%%)"
    )
    suggest_parser.add_argument(
        "--genome", type=str, help="Target genome FASTA file (calculates GC automatically)"
    )
    suggest_parser.add_argument(
        "--primer-length", "-l", type=int, help="Target primer length in bp"
    )
    suggest_parser.add_argument(
        "--context",
        "-c",
        choices=["standard", "clinical", "high_throughput", "low_input"],
        default="standard",
        help="Application context (default: standard)",
    )
    suggest_parser.add_argument(
        "--polymerase",
        choices=_polymerase_names(),
        default="phi29",
        help="Polymerase type (default: phi29)",
    )
    suggest_parser.add_argument(
        "--optimize-for",
        choices=["amplification", "specificity", "coverage", "processivity"],
        default="amplification",
        help="Optimization goal (default: amplification)",
    )
    suggest_parser.add_argument(
        "--use-optimizer",
        action="store_true",
        help="Use advanced multi-additive optimizer (grid search)",
    )
    suggest_parser.add_argument(
        "--sweep",
        action="store_true",
        help="Sweep a grid of reaction conditions and rank by " "predicted amplification factor",
    )
    suggest_parser.add_argument(
        "--kmer-range",
        action="store_true",
        help="Print a recommended (min_k, max_k) range based on genome size, "
        "GC, and polymerase, then exit",
    )
    suggest_parser.add_argument(
        "--genome-size",
        type=int,
        help="Target genome size in bp (for --kmer-range). Auto-derived from --genome if that flag is given.",
    )
    suggest_parser.add_argument(
        "--output", "-o", type=str, help="Output CSV path for condition sweep results"
    )

    # =========================================================================
    # ADVANCED: Optimize conditions
    # =========================================================================

    _add_calibrate_reach_parser(subparsers)

    cov_parser = subparsers.add_parser(
        "analyze-coverage",
        help="Report coverage gaps for a primer set, from in-silico binding "
        "sites and (optionally) real sequencing depth (BAM). Read-only.",
    )
    cov_parser.add_argument("-j", "--json-file", required=True, help="Parameters JSON file")
    cov_parser.add_argument(
        "--primers", nargs="+", help="Current primer set (the primers to assess)."
    )
    cov_parser.add_argument("--primers-file", help="File with current primers (one per line).")
    cov_parser.add_argument(
        "--bam", help="Mapped BAM of real reads vs the target genome. " "Requires the [bam] extra."
    )
    cov_parser.add_argument(
        "--reference",
        help="FASTA the reads were aligned to. Required only for a CRAM, which stores differences from a reference rather than sequence and cannot be decoded without it.",
    )
    cov_parser.add_argument(
        "--min-depth",
        type=int,
        default=5,
        help="Depth below which a base is a BAM gap (default: 5).",
    )
    cov_parser.add_argument(
        "--min-gap-size",
        type=int,
        default=10000,
        help="Minimum gap length to report, bp (default: 10000).",
    )
    cov_parser.add_argument(
        "--contig-alias",
        action="append",
        default=None,
        metavar="FG=BAMCONTIG",
        help="Map a foreground reference to a BAM contig when their names differ. The key is a FASTA RECORD name, or the prefix/basename when the reference holds one record. Repeatable.",
    )
    cov_parser.add_argument(
        "--output", "-o", required=True, help="Output directory for gap BED/JSON."
    )
    cov_parser.add_argument("--quiet", "-q", action="store_true", help="Suppress progress output")

    # Swap primer: replace worst performers with better candidates

    predict_parser = subparsers.add_parser(
        "predict-efficiency", help="Predict efficiency of primer set before synthesis"
    )
    predict_parser.add_argument("-j", "--json-file", required=True, help="Parameters JSON file")
    predict_parser.add_argument(
        "--primers", nargs="+", required=True, help="Primer sequences to evaluate"
    )
    predict_parser.add_argument("--primers-file", help="File with primers (one per line)")
    predict_parser.add_argument(
        "--run-simulation",
        action="store_true",
        help="Run simulation for more accurate prediction (slower)",
    )
    predict_parser.add_argument(
        "--track", action="store_true", help="Record prediction for later outcome tracking"
    )
    predict_parser.add_argument("--output", "-o", help="Output JSON file for prediction results")
    predict_parser.add_argument(
        "--quiet", "-q", action="store_true", help="Suppress progress output"
    )

    # Background registry - list available pre-computed backgrounds
