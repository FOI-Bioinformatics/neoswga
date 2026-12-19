"""Iterative set-editing CLI handlers: ``expand-primers``, ``swap-primer``,
``contract-set``, ``rescore-set``, ``improve-set`` (and their private
primer/candidate loaders).

Extracted from cli_unified.py. Shared helpers come from neoswga.cli._common.
"""

import json
import logging
import os
import sys

from neoswga.cli._common import (
    _apply_seed,
    _record_run_manifest,
    collect_primers_from_args,
    design_circular,
    design_genomes,
    design_position_cache,
    merge_args_to_parameter,
    params_command,
    validate_params_json_file,
)
from neoswga.core.position_cache import MissingPositionsError
from neoswga.core.registry import polymerase_names as _polymerase_names

logger = logging.getLogger(__name__)


def _resolve_expansion_candidates(candidates_file, data_dir, quiet=False):
    """Load the candidate pool for expand-primers.

    Prefers an explicit --candidates-file, falling back to the scored
    ``step3_df.csv``. Before --candidates-file existed, step3 was a hard
    precondition, so expanding a set required re-running the whole pipeline
    even when the caller already had a candidate list.
    """
    import pandas as _pd

    from neoswga.core.io_utils import primer_column

    if candidates_file:
        if not os.path.exists(candidates_file):
            logger.error(f"Candidates file not found: {candidates_file}")
            sys.exit(1)
        source = candidates_file
        logger.info(f"Using candidate pool from {candidates_file}")
    else:
        source = os.path.join(data_dir, "step3_df.csv")
        if not os.path.exists(source):
            logger.error(f"Step 3 output not found: {source}")
            logger.error(
                "Run 'neoswga prepare-candidates' first, or pass --candidates-file with your "
                "own candidate list."
            )
            sys.exit(1)

    if not quiet:
        logger.info(f"Loading candidates from {source}...")

    df = _pd.read_csv(source)
    try:
        primer_col = primer_column(df)
    except KeyError:
        logger.error(
            f"Invalid candidates file: missing 'primer' or 'seq' column. "
            f"Found: {list(df.columns)}"
        )
        sys.exit(1)
    return df[primer_col].tolist()


def _open_expansion_source(parameter, args, candidates):
    """Resolve the reaction and the candidate universe an expansion searches.

    Extracted from `run_expand_primers` on 2026-09-21. It is the same pair of
    decisions a new design makes -- which chemistry, and which pool -- so it
    reads better beside them than inline in a 240-line command, and the
    function-length ratchet had gone red without it.

    Returns the resolved context, the opened source, and the frontier the
    source hands back, which is not necessarily the list that was passed in.
    """
    from neoswga.core.candidate_source import open_design_source
    from neoswga.core.design_context import design_context_from_params

    context = design_context_from_params(vars(parameter))
    source = open_design_source(
        getattr(parameter, "data_dir", "."),
        context.conditions.fingerprint(),
        sorted({len(primer) for primer in candidates}),
        candidates,
        explicit=bool(getattr(args, "candidates_file", None)),
    )
    return context, source, source.initial()


def _alias_keys(fg_prefixes):
    """The names `--contig-alias` must be keyed on, for this path.

    `ReferenceLayout.bind` keys on FASTA RECORD names, and
    `_record_keyed_aliases` translates a prefix only when the reference holds
    exactly one record. So the useful thing to print is the record names, and
    the prefix only where that is what a prefix means here.
    """
    from neoswga.core import parameter
    from neoswga.core.reference_layout import read_layout

    keys = []
    # The truncation is deliberate: these are parallel in a well-formed config,
    # but this runs while explaining a failure and the config may be what is
    # wrong, so pair as far as both go rather than raising over the message.
    genomes = getattr(parameter, "fg_genomes", None) or []
    for prefix, genome in zip(fg_prefixes, genomes, strict=False):
        try:
            layout = read_layout(genome, prefix=prefix)
        except Exception:
            keys.append(os.path.basename(prefix))
            continue
        keys.extend(layout.names if len(layout.records) > 1 else [os.path.basename(prefix)])
    return keys or [os.path.basename(p) for p in fg_prefixes]


def _bam_gaps_for_expansion(args, fg_prefixes, fg_seq_lengths, quiet):
    """Low-depth regions from a mapped BAM, or None when no BAM was given.

    Extracted from `run_expand_primers` when threading `--reference` through
    pushed that function one line past its budget. It is a self-contained unit:
    parse the aliases, ask `bam_gaps`, and explain an empty result.

    A `DesignError` is deliberately NOT caught. `except RuntimeError` here is
    for a missing pysam; a `ReferenceDataError` -- an unreadable BAM, an
    unindexed one, a CRAM whose reference cannot be resolved -- must reach the
    command boundary, which is what writes the failure record and stops a later
    `export` treating a stale directory as current.
    """
    if not getattr(args, "bam", None):
        return None

    from neoswga.core import parameter

    try:
        from neoswga.core.bam_coverage import bam_gaps, open_alignment
    except Exception as e:
        logger.error(str(e))
        sys.exit(1)

    aliases = {}
    for item in getattr(args, "contig_alias", None) or []:
        if "=" in item:
            k, v = item.split("=", 1)
            aliases[k] = v
    reference = getattr(args, "reference", None)

    try:
        gaps = bam_gaps(
            args.bam,
            fg_prefixes,
            fg_seq_lengths,
            min_depth=args.min_depth,
            min_gap_size=args.min_gap_size,
            circular=bool(getattr(parameter, "fg_circular", False)),
            contig_aliases=aliases or None,
            reference=reference,
            # Finding F8: a prefix is a FASTA file, not a contig, so without
            # the layout a multi-record reference matches nothing and the gap
            # list is silently empty.
            fg_genomes=getattr(parameter, "fg_genomes", None),
        )
    except RuntimeError as e:  # pysam missing
        logger.error(str(e))
        sys.exit(1)

    if not quiet:
        logger.info(f"BAM low-depth gaps: {len(gaps)}")
    if not gaps:
        # The commonest real BAM failure: header contig names (say 'chr1') not
        # matching the reference. Reading the header needs no index.
        #
        # This lists the names the BINDING uses, which are FASTA record names
        # here, not prefixes. `fg_genomes` is passed above, so this is the
        # record-keyed path through `ReferenceLayout.bind`, and a prefix alias
        # is translated only for a single-record reference. Printing prefixes
        # and saying "map them" handed the user a key that binds nothing --
        # they would re-run, get zero gaps again, and expansion would proceed
        # on in-silico gaps having ignored the BAM.
        with open_alignment(args.bam, require_index=False, reference=reference) as bam:
            contigs = list(bam.references)
        logger.warning(
            "No BAM gaps produced. If this is unexpected, the BAM "
            "contig names may not match the reference.\n"
            f"  BAM contigs: {contigs[:10]}\n"
            f"  reference names to map: {_alias_keys(fg_prefixes)[:10]}\n"
            "  Map them with --contig-alias NAME=BAMCONTIG (repeatable). The "
            "key is a FASTA record name, or the prefix when the reference "
            "holds one record."
        )
    return gaps


def _report_expansion_summary(result, args, quiet):
    """Log the human-readable expand-primers summary (no-op when quiet).

    Extracted from run_expand_primers to keep it under the function-length
    ratchet; it is also where the BAM caveat lives.
    """
    if quiet:
        return
    logger.info("")
    logger.info("=" * 60)
    logger.info("EXPANSION COMPLETE")
    logger.info("=" * 60)
    logger.info(f"Fixed primers: {result.n_fixed}")
    logger.info(f"New primers: {result.n_new}")
    logger.info(f"Total set: {result.n_total}")
    logger.info("")
    logger.info(f"Coverage: {result.coverage_before:.1%} -> {result.coverage_after:.1%}")
    logger.info(f"Improvement: {result.predicted_improvement:.2f}x")
    logger.info(f"Gaps remaining: {result.gaps_remaining}")
    if getattr(args, "bam", None):
        # Coverage/Improvement are in-silico: computed from where the oligos
        # bind the reference under the reach model (`_calculate_coverage`), NOT
        # from the BAM's sequencing depth. A supplied BAM informs only WHERE
        # expansion looked (its low-depth regions are merged into the gaps,
        # written to merged_gaps.bed), so these numbers predict the new set
        # rather than measure the run that produced the BAM. A BAM run invites
        # exactly the opposite reading, so say so.
        logger.info("")
        logger.info(
            "Note: Coverage/Improvement are in-silico predictions for the "
            "expanded set, not measured from the BAM. The BAM contributed "
            "the low-depth target regions only (see merged_gaps.bed)."
        )
    logger.info("")
    logger.info("New primers:")
    for primer in result.new_primers:
        logger.info(f"  {primer}")
    logger.info("")
    logger.info(f"Results saved to: {args.output}")
    logger.info("")
    # interpret, report and export read an `optimize` result
    # (step4_improved_df.csv), which this command does not write; suggesting
    # them sent the user to three commands that fail here (2026-11-24).
    primer_list = os.path.join(args.output, "expanded_primers.txt")
    params = getattr(args, "json_file", None) or "params.json"
    logger.info("Next steps:")
    logger.info(f"  neoswga evaluate-set -j {params} --primers-file {primer_list}")
    logger.info(
        "  (interpret, report and export read an optimize result; this set is "
        f"listed one oligo per line in {primer_list})"
    )


def _save_expanded_primers(result, output):
    """Write the expanded set as a table and as a list; return the list's path.

    The list (one oligo per line) is what `--primers-file` reads. The table's
    `primer,type` rows are not, so it was a file no next step could take.
    """
    import pandas as pd

    pd.DataFrame(
        {
            "primer": result.combined_set,
            "type": ["fixed"] * result.n_fixed + ["new"] * result.n_new,
        }
    ).to_csv(os.path.join(output, "expanded_primers.csv"), index=False)
    path = os.path.join(output, "expanded_primers.txt")
    with open(path, "w") as handle:
        handle.write("\n".join(result.combined_set) + "\n")
    return path


def run_expand_primers(args):
    """
    Expand existing primer set with additional primers.

    Useful for iterative design where some primers have been validated
    experimentally and user wants to add more to fill coverage gaps.
    """
    import json as json_module

    from neoswga.core import parameter
    from neoswga.core import pipeline as core_pipeline
    from neoswga.core.primer_expansion import PrimerExpander

    quiet = getattr(args, "quiet", False)
    _apply_seed(args)

    if not quiet:
        logger.info("Primer Set Expansion")
        logger.info("=" * 60)

    # The same gate `optimize` and `plan-pool` apply. Expansion adds to a
    # delivered panel, so it must accept exactly the configurations that
    # produced one; a command that accepts what another refuses is how one
    # params file came to mean different chemistry depending on which command
    # was run.
    from neoswga.core.design_request import design_request_for_run

    request = design_request_for_run(args, None)
    if request is not None and not quiet:
        logger.info("Design request %s", request.request_hash[:12])

    # Load and validate primers using consolidated helper
    fixed_primers = collect_primers_from_args(
        cli_primers=args.fixed_primers,
        primers_file=args.fixed_primers_file,
        name="fixed primer",
        allow_empty=True,  # Fixed primers can be empty for initial design
    )

    failed_primers = collect_primers_from_args(
        cli_primers=args.failed_primers,
        primers_file=args.failed_primers_file,
        name="failed primer",
        allow_empty=True,  # Failed primers are optional
    )

    if not quiet:
        logger.info(f"Fixed primers: {len(fixed_primers)}")
        logger.info(f"Failed primers (excluded): {len(failed_primers)}")
        logger.info(f"Target new primers: {args.num_new}")

    # Set json_file for pipeline initialization
    merge_args_to_parameter(args, parameter, ["json_file"])

    # Create output directory
    os.makedirs(args.output, exist_ok=True)

    try:
        # Initialize pipeline to get genome info
        if not quiet:
            logger.info("Initializing pipeline...")
        core_pipeline._initialize()

        fg_prefixes = core_pipeline.fg_prefixes
        bg_prefixes = core_pipeline.bg_prefixes
        fg_seq_lengths = core_pipeline.fg_seq_lengths
        bg_seq_lengths = core_pipeline.bg_seq_lengths

        candidates = _resolve_expansion_candidates(
            getattr(args, "candidates_file", None),
            getattr(parameter, "data_dir", "."),
            quiet=quiet,
        )

        if not quiet:
            logger.info(f"Candidate pool: {len(candidates)} primers")

        # Initialize position cache with candidates and fixed primers
        all_primers = list(set(candidates + fixed_primers))
        if not quiet:
            logger.info("Loading position data...")

        # Built over the background prefixes too. `get_positions` answers a
        # prefix the cache was not built over with an empty array, silently, so an
        # fg-only cache made every background lookup below read zero -- which is
        # indistinguishable downstream from a perfectly specific panel.
        # Scans fixed primers the index does not hold; see `design_position_cache`.
        cache = design_position_cache(
            fg_prefixes + bg_prefixes,
            all_primers,
            design_genomes(parameter),
            design_circular(parameter),
        )

        context, candidate_source, candidates = _open_expansion_source(parameter, args, candidates)
        # Create expander
        expander = PrimerExpander(
            position_cache=cache,
            fg_prefixes=fg_prefixes,
            fg_seq_lengths=fg_seq_lengths,
            bg_prefixes=bg_prefixes,
            bg_seq_lengths=bg_seq_lengths,
            context=context,
            candidate_source=candidate_source,
        )

        # Build target gaps: in-silico gaps from the fixed set, optionally
        # merged with low sequencing-depth regions from a mapped BAM.
        bam_gaps_list = _bam_gaps_for_expansion(args, fg_prefixes, fg_seq_lengths, quiet)

        target_gaps = expander.identify_gaps(
            fixed_primers,
            min_gap_size=args.min_gap_size,
            extra_gaps=bam_gaps_list,
            merge=True,
        )

        os.makedirs(args.output, exist_ok=True)
        if target_gaps:
            from neoswga.core.export import export_gaps_to_bed

            export_gaps_to_bed(target_gaps, os.path.join(args.output, "merged_gaps.bed"))

        # Run expansion (focus candidates on the gaps when we have any)
        from neoswga.cli.pipeline import resolve_optimization_method

        result = expander.expand(
            candidates=candidates,
            fixed_primers=fixed_primers,
            failed_primers=failed_primers,
            target_new=args.num_new,
            optimization_method=resolve_optimization_method(args),
            verbose=not quiet,
            target_gaps=target_gaps or None,
        )

        # Save results
        result_file = os.path.join(args.output, "expansion_result.json")
        with open(result_file, "w") as f:
            json_module.dump(result.to_dict(), f, indent=2)

        _save_expanded_primers(result, args.output)

        _report_expansion_summary(result, args, quiet)

        _record_run_manifest(
            "expand-primers",
            args,
            parameter,
            input_files=[os.path.join(args.output, "expanded_primers.csv")],
        )

    except SystemExit:
        raise
    except (FileNotFoundError, KeyError) as e:
        logger.error(f"Primer expansion failed: {e}")
        logger.error("Check that 'neoswga prepare-candidates' has run and params.json is valid.")
        sys.exit(1)
    except RuntimeError as e:
        logger.error(f"Primer expansion failed: {e}")
        sys.exit(1)
    except Exception as e:
        logger.error(f"Primer expansion failed: {e}")
        if logger.level <= logging.DEBUG:
            import traceback

            traceback.print_exc()
        else:
            logger.error("Run with --verbose for the full traceback.")
        sys.exit(1)


def _load_primer_list(cli_primers, primers_file, name="primer"):
    """Collect primers from --primers or --primers-file."""
    primers = list(cli_primers or [])
    if primers_file:
        with open(primers_file) as fh:
            for line in fh:
                p = line.strip().split()[0] if line.strip() else ""
                if p and not p.startswith("#"):
                    primers.append(p)
    # Validated and de-duplicated, as `collect_primers_from_args` does; this
    # only upper-cased until 2026-11-24, so a duplicate was analysed twice and
    # a non-DNA string was scored.
    from neoswga.cli._common import validate_primer_sequence

    validated = [validate_primer_sequence(p, name) for p in primers if p.strip()]
    # A, C, G, T only: an ambiguity code matches nothing in the position index
    # or an exact scan, so such a primer would score as zero sites.
    for primer in validated:
        if set(primer) - set("ACGT"):
            raise ValueError(f"{name} {primer!r} contains a base other than A, C, G or T")
    primers = list(dict.fromkeys(validated))
    if len(primers) < len(validated):
        logger.warning(f"Dropped {len(validated) - len(primers)} duplicate {name}(s)")
    if not primers:
        logger.error(f"No {name} sequences provided")
        sys.exit(1)
    return primers


def _load_candidate_pool(candidates_file, data_dir):
    """Load a candidate-pool primer list from --candidates-file or data_dir/step2_df.csv."""
    import pandas as pd

    candidates = []
    if candidates_file and os.path.exists(candidates_file):
        with open(candidates_file) as fh:
            for line in fh:
                p = line.strip().split()[0] if line.strip() else ""
                if p and not p.startswith("#"):
                    candidates.append(p)
    else:
        step2 = os.path.join(data_dir or ".", "step2_df.csv")
        if os.path.isfile(step2):
            df = pd.read_csv(step2)
            if "primer" in df.columns:
                candidates = df["primer"].astype(str).tolist()
    return [c.upper().strip() for c in candidates if c.strip()]


@params_command(seed=True)
def run_swap_primer(args):
    """Swap under-performing primers in a set with better candidates."""
    import json as _json

    # Ensure parameter globals are populated from params.json
    import neoswga.core.pipeline as pipeline_mod
    from neoswga.core import parameter
    from neoswga.core.dimer_network_analyzer import create_dimer_network_analyzer
    from neoswga.core.reaction_conditions import build_reaction_conditions

    pipeline_mod._initialized = False
    pipeline_mod._initialize()

    current = _load_primer_list(args.primers, args.primers_file, name="current primer")
    data_dir = getattr(parameter, "data_dir", ".")
    candidates = _load_candidate_pool(args.candidates_file, data_dir)
    if not candidates:
        logger.error(
            "No candidate pool available. Provide --candidates-file or "
            "run 'neoswga filter' first to generate step2_df.csv."
        )
        sys.exit(1)

    # Blacklist guard (review I4): when params.json carries bl_genomes,
    # double-check the candidate pool has no primer that k-mer-hits the
    # blacklist. Prevents swap-primer from re-injecting primers a user
    # loads from an external --candidates-file that was not passed through
    # the neoswga filter step.
    bl_prefixes = list(getattr(parameter, "bl_prefixes", []) or [])
    bl_lengths = list(getattr(parameter, "bl_seq_lengths", []) or [])
    forbidden_primers: set = set()
    if bl_prefixes and bl_lengths:
        try:
            from neoswga.core.pipeline import _filter_blacklist_penalty

            _, bl_freqs = _filter_blacklist_penalty(
                candidates,
                bl_prefixes,
                bl_lengths,
                max_bl_freq=getattr(parameter, "max_bl_freq", 0.0) or 0.0,
            )
            forbidden_primers = {
                p
                for p, f in zip(candidates, bl_freqs, strict=True)
                if f > (getattr(parameter, "max_bl_freq", 0.0) or 0.0)
            }
            if forbidden_primers:
                logger.warning(
                    f"Excluded {len(forbidden_primers)} blacklist-hitting "
                    f"primer(s) from the swap-primer candidate pool. "
                    f"Pass --candidates-file with a filtered pool to avoid "
                    f"this at load time."
                )
                candidates = [c for c in candidates if c not in forbidden_primers]
        except Exception as e:
            logger.debug(f"Blacklist guard skipped: {e}")

    conditions = build_reaction_conditions()
    analyzer = create_dimer_network_analyzer(conditions)

    # Snapshot "before" state: analyze_primer_set returns (metrics, profiles, matrix)
    before_metrics, _before_profiles, _before_matrix = analyzer.analyze_primer_set(current)
    # Greedy swap
    improved, after_metrics = analyzer.optimize_set_greedy(
        list(current),
        candidates,
        max_iterations=args.max_swaps,
    )

    swapped_in = [p for p in improved if p not in current]
    swapped_out = [p for p in current if p not in improved]
    result = {
        "before_set": list(current),
        "after_set": list(improved),
        "swapped_in": swapped_in,
        "swapped_out": swapped_out,
        "num_swaps": len(swapped_in),
        "metrics_before": {
            "total_interactions": before_metrics.total_interactions,
            "mean_severity": before_metrics.mean_severity,
            "max_severity": before_metrics.max_severity,
            "num_hubs": before_metrics.num_hub_primers,
        },
        "metrics_after": {
            "total_interactions": after_metrics.total_interactions,
            "mean_severity": after_metrics.mean_severity,
            "max_severity": after_metrics.max_severity,
            "num_hubs": after_metrics.num_hub_primers,
        },
    }

    output_json = _json.dumps(result, indent=2)
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(output_json + "\n")
        if not args.quiet:
            logger.info(f"swap-primer results written to {args.output}")
    else:
        print(output_json)


def _rescore_reach(polymerase):
    """Per-primer coverage reach for rescore-set: `coverage_reach`, else realistic.

    The realistic per-primer reach (~3 kb for phi29), not single-molecule
    processivity (~70 kb), which let one site cover much of a genome. And the
    configured `coverage_reach` when there is one, so this command scores a set
    at the reach `optimize` selected it at; it ignored the key until 2026-11-23.
    Uses `coverage.polymerase_extension_reach` through `resolve_coverage_reach`.
    """
    from neoswga.core import parameter
    from neoswga.core.coverage import resolve_coverage_reach

    return resolve_coverage_reach(polymerase, override=getattr(parameter, "coverage_reach", None))


def _selectivity_ratio(fg_cov, bg_cov, has_background):
    """Target over host coverage; None with no host, the sentinel at zero host.

    It was `fg_cov * 1000` whenever host coverage was zero, including with no
    host configured: a figure nothing measured. `MAX_SELECTIVITY` is the
    optimizer's own "no background binding" sentinel, so the two agree.
    """
    if not has_background:
        return None
    if bg_cov <= 1e-12:
        from neoswga.core.selectivity import MAX_SELECTIVITY

        return float(MAX_SELECTIVITY)
    return float(fg_cov / bg_cov)


def _prefix_lengths(parameter, kind):
    """Resolve (prefixes, sequence lengths) for 'fg' or 'bg' from module state.

    `get_params` publishes `<kind>_seq_lengths` as a module global, deriving it
    from the FASTAs when params.json omits the key. The `_json_data` fallback is
    kept only for a caller that populated the raw JSON without running
    get_params.

    That fallback used to be the PRIMARY path, which was the bug: the derived
    value never lands in `_json_data`, so a params.json without an explicit
    `fg_seq_lengths` -- which is every config `neoswga init` writes -- made
    contract-set and rescore-set exit with "fg_seq_lengths missing from params;
    cannot compute coverage" while the pipeline itself ran fine. Only the two
    shipped examples declare the key by hand, which is why it went unseen.
    """
    prefixes = list(getattr(parameter, f"{kind}_prefixes", []) or [])
    lengths = list(getattr(parameter, f"{kind}_seq_lengths", []) or [])
    if not lengths:
        raw = getattr(parameter, "_json_data", {}) or {}
        lengths = list(raw.get(f"{kind}_seq_lengths", []) or [])
    return prefixes, lengths


@params_command(seed=True)
def run_contract_set(args):
    """Greedy leave-one-out contraction that keeps coverage above threshold."""
    import json as _json

    import neoswga.core.pipeline as pipeline_mod
    from neoswga.core import parameter

    pipeline_mod._initialized = False
    pipeline_mod._initialize()

    current = _load_primer_list(args.primers, args.primers_file, name="primer")
    fg_prefixes, fg_lengths = _prefix_lengths(parameter, "fg")
    if not fg_prefixes:
        logger.error("No fg_prefixes available; cannot compute coverage.")
        sys.exit(1)
    if not fg_lengths:
        logger.error("fg_seq_lengths missing from params; cannot compute coverage.")
        sys.exit(1)

    from neoswga.core.design_context import design_context_from_params
    from neoswga.core.dominating_set_adapter import DominatingSetAdapter
    from neoswga.core.panel_contraction import contract_panel, scan_panel_positions

    current = list(dict.fromkeys(current))
    if any(set(p) - set("ACGT") for p in current):
        raise ValueError("Primers must contain only A, C, G and T")
    context = design_context_from_params(vars(parameter))
    bg_prefixes, bg_lengths = _prefix_lengths(parameter, "bg")
    references = []
    for group, prefixes, lengths in (
        ("fg", fg_prefixes, fg_lengths),
        ("bg", bg_prefixes, bg_lengths),
    ):
        genomes = list(getattr(parameter, f"{group}_genomes", []) or [])
        if len(genomes) != len(prefixes) or len(lengths) != len(prefixes):
            raise ValueError(f"{group} reference FASTAs, prefixes and lengths must align")
        references.extend(
            zip(
                prefixes,
                genomes,
                lengths,
                [bool(getattr(parameter, f"{group}_circular", False))] * len(prefixes),
                # The guard above already refuses a mismatch, so this can only
                # fire if that check is ever removed. Kept so the guarantee is
                # local to the pairing rather than two lines away.
                strict=True,
            )
        )
    cache = scan_panel_positions(current, references)
    optimizer = DominatingSetAdapter(
        cache,
        fg_prefixes,
        fg_lengths,
        bg_prefixes,
        bg_lengths,
        config=context.optimizer_config(verbose=False),
        conditions=context.conditions,
    )
    result = contract_panel(
        optimizer, current, args.min_coverage, context.constraints, positions_source="fasta_scan"
    )

    output_json = _json.dumps(result, indent=2)
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(output_json + "\n")
        if not args.quiet:
            logger.info(f"contract-set results written to {args.output}")
    else:
        print(output_json)


@params_command()
def run_rescore_set(args):
    """Rescore an existing primer set under arbitrary reaction conditions."""
    import json as _json

    import neoswga.core.pipeline as pipeline_mod
    from neoswga.core import parameter
    from neoswga.core.integrated_quality_scorer import IntegratedQualityScorer
    from neoswga.core.reaction_conditions import build_reaction_conditions

    pipeline_mod._initialized = False
    pipeline_mod._initialize()

    primers = _load_primer_list(args.primers, args.primers_file, name="primer")

    def _pick(attr, fallback):
        cli_val = getattr(args, attr, None)
        if cli_val is not None:
            return cli_val
        pv = getattr(parameter, attr, None)
        return pv if pv is not None else fallback

    # A temperature configured for one polymerase is not meaningful for another:
    # params.json carrying phi29's 30 C makes `--polymerase bst` fail validation
    # outright (bst runs 50-72 C), which is the most obvious use of a command
    # whose purpose is rescoring under a different chemistry. When the
    # polymerase is overridden on the command line and the temperature is not,
    # take the new polymerase's optimum rather than the old one's setting.
    polymerase = _pick("polymerase", "phi29")
    if getattr(args, "polymerase", None) and getattr(args, "reaction_temp", None) is None:
        reaction_temp = parameter.default_reaction_temp(polymerase)
        logger.info(
            "Using %s's optimal temperature %.1f C (params.json specifies %s C, "
            "which belongs to the previous polymerase). Pass --reaction-temp to override.",
            polymerase,
            reaction_temp,
            getattr(parameter, "reaction_temp", None),
        )
    else:
        reaction_temp = _pick("reaction_temp", 30.0) or 30.0

    conditions = build_reaction_conditions(args, polymerase=polymerase, temp=reaction_temp)

    scorer = IntegratedQualityScorer(conditions=conditions)
    per_primer = []
    for p in primers:
        q = scorer.score_primer(p)
        per_primer.append(
            {
                "primer": p,
                "overall_score": float(q.overall_score),
                "strand_bias_score": float(q.strand_bias_score),
                "dimer_score": float(q.dimer_score),
                "three_prime_score": float(q.three_prime_score),
                "complexity_score": float(q.complexity_score),
                "thermo_score": float(q.thermo_score),
                "passes_all": bool(q.passes_all),
                "failure_reasons": [str(r) for r in q.failure_reasons],
                "tm_effective_c": float(
                    scorer._primer_tm(
                        p,
                        sum(1 for b in p if b in "GC") / max(len(p), 1),
                        len(p),
                    )
                ),
            }
        )

    _, set_score = scorer.analyze_primer_set(primers)

    # Coverage + background computation under the chosen reaction conditions
    # (Phase 12D). Extension reach follows polymerase processivity, so the
    # same set can look 90% covered under phi29 (70 kb reach) and 78% under
    # klenow (10 kb reach). Per-target coverage is reported separately so a
    # multi-target user can see uneven distribution.
    coverage_block: dict = {}
    try:
        from neoswga.core.coverage import compute_per_prefix_coverage
        from neoswga.core.position_cache import PositionCache

        # Realistic per-primer reach, matching how the optimizer scores
        # fg_coverage. This used single-molecule processivity (~70 kb), which
        # overstated coverage by roughly an order of magnitude.
        extension = _rescore_reach(conditions.polymerase)

        fg_prefixes, fg_lengths = _prefix_lengths(parameter, "fg")

        bg_prefixes, bg_lengths = _prefix_lengths(parameter, "bg")

        all_prefixes = fg_prefixes + bg_prefixes
        cache = PositionCache(all_prefixes, primers) if all_prefixes else None

        # One implementation of the per-prefix loop, not two. The copy that
        # stood here caught a bare `Exception` per primer and carried on, so a
        # cache failure -- including the HDF5 and I/O errors
        # `compute_per_prefix_coverage` deliberately lets through -- became a
        # confident 0.0 coverage. It also ignored record starts and the circular
        # flag, so a window crossing a record join covered bases no polymerase
        # reaches. The emitted field names are unchanged.
        def _coverage_across(prefix_list, length_list, circular):
            if not prefix_list or not length_list or cache is None:
                return 0.0, {}
            return compute_per_prefix_coverage(
                cache,
                primers,
                prefix_list,
                length_list,
                extension=extension,
                circular=circular,
            )

        fg_cov, fg_per_target = _coverage_across(
            fg_prefixes, fg_lengths, bool(getattr(parameter, "fg_circular", False))
        )
        bg_cov, bg_per_prefix = _coverage_across(
            bg_prefixes, bg_lengths, bool(getattr(parameter, "bg_circular", False))
        )

        coverage_block = {
            "fg_coverage": float(fg_cov),
            "per_target_coverage": {k: float(v) for k, v in fg_per_target.items()},
            "bg_coverage": float(bg_cov),
            "per_background_coverage": {k: float(v) for k, v in bg_per_prefix.items()},
            "selectivity_ratio": _selectivity_ratio(fg_cov, bg_cov, bool(bg_prefixes)),
            "extension_reach_bp": int(extension),
        }
    except MissingPositionsError as e:
        # Never swallow this one. It means the coverage number would be a
        # meaningless zero rather than a low result, which is exactly the
        # failure this command is used to diagnose.
        logger.error(
            "Cannot compute coverage: %s\n"
            "Pass --genome to scan for these primers directly, or run "
            "'neoswga count-kmers' so they are indexed.",
            e,
        )
        raise
    except Exception as e:
        logger.error(
            "rescore-set coverage block failed: %s. Reported coverage is " "incomplete.",
            e,
            exc_info=True,
        )
        coverage_block = {"error": str(e)}

    result = {
        "conditions": {
            "temp": float(conditions.temp),
            "polymerase": conditions.polymerase,
            "na_conc": float(conditions.na_conc),
            "mg_conc": float(conditions.mg_conc),
            "dmso_percent": float(conditions.dmso_percent),
            "betaine_m": float(conditions.betaine_m),
            "trehalose_m": float(conditions.trehalose_m),
            "formamide_percent": float(conditions.formamide_percent),
            "ethanol_percent": float(conditions.ethanol_percent),
            "urea_m": float(conditions.urea_m),
            "tmac_m": float(conditions.tmac_m),
        },
        "primers": per_primer,
        "set_summary": {
            "mean_overall_score": float(set_score.mean_overall_score),
            "min_overall_score": float(set_score.min_overall_score),
            "set_dimer_score": float(set_score.set_dimer_score),
            "passes": bool(set_score.passes),
        },
        "coverage": coverage_block,
    }

    output_json = _json.dumps(result, indent=2)
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(output_json + "\n")
        if not args.quiet:
            logger.info(f"rescore-set results written to {args.output}")
    else:
        print(output_json)


def _improvement_candidates(parameter, context):
    """The pool `improve-set` draws an add from, or why there is none.

    The same question `expand-primers` asks, through the same door:
    `candidate_source.open_design_source` over `step3_df.csv`, so a directory
    holding an inventory is searched at the frontier that file names and a
    directory without one is searched as the file gives it.

    Returns `(candidates, why_not)`. `candidates` is None when there is no pool,
    and `why_not` then says so in terms of what to run. No pool is not an
    error here: the diagnosis and the drops need none.
    """
    import pandas as _pd

    from neoswga.core.candidate_source import open_design_source
    from neoswga.core.io_utils import primer_column

    data_dir = getattr(parameter, "data_dir", None) or "."
    path = os.path.join(data_dir, "step3_df.csv")
    if not os.path.exists(path):
        return None, (
            f"no candidate pool: {path} does not exist. Run 'neoswga filter' and "
            f"'neoswga prepare-candidates' to build one; drops are proposed without it"
        )
    frame = _pd.read_csv(path)
    listed = [str(p).strip().upper() for p in frame[primer_column(frame)].tolist()]
    listed = [p for p in listed if p]
    if not listed:
        return None, f"no candidate pool: {path} lists no candidate"
    source = open_design_source(
        data_dir,
        context.conditions.fingerprint(),
        sorted({len(primer) for primer in listed}),
        listed,
    )
    return list(source.initial()), ""


def _limit_cache(oligos, references, scan, circular):
    """Positions for one set over the configured references, or why not.

    Returns `(cache, why_not)`. An oligo the index does not hold, on a reference
    that may not be scanned, leaves the limits unevaluated with that as the
    reason: a limit judged on positions nobody looked up would pass or fail on
    an absence.

    `circular` is the geometry a scan uses for matches across the origin. It is
    the evaluation's, so the limits and the figures beside them describe the
    same molecule.
    """
    from neoswga.core.position_cache import PositionCache

    prefixes = [prefix for prefix, _genome in references]
    cache = PositionCache(
        prefixes,
        list(oligos),
        genome_paths=[genome for _prefix, genome in references] if scan else None,
        circular=circular,
        on_missing="scan" if scan else "warn",
    )
    unresolved = sorted({primer for _prefix, primer in cache.missing_primers})
    if unresolved:
        return None, (
            f"{len(unresolved)} oligo(s) are absent from the position index of a "
            f"configured reference ({', '.join(unresolved[:5])}); a host is scanned "
            f"only with --scan-background, so the configured limits were not evaluated"
        )
    return cache, ""


def _panel_limit_check(args, parameter, context):
    """A function judging a set against the configured panel limits, or None.

    None when params.json configures no limit, which is the default. Otherwise
    the limits are evaluated the way `optimize` evaluates them, through
    `panel_acceptance.enforce_constraints` with no repair budget, against the
    references params.json names. They are advisory in `improve-set`: the
    outcome is attached to a proposal and removes none.

    A set whose limits cannot be evaluated is reported as not evaluated with
    the reason, never as meeting them. A `DesignError` is not caught.
    """
    constraints = context.constraints
    if constraints is None:
        return None

    fg_prefixes, fg_lengths = _prefix_lengths(parameter, "fg")
    bg_prefixes, bg_lengths = _prefix_lengths(parameter, "bg")
    fg_genomes = list(getattr(parameter, "fg_genomes", []) or [])
    bg_genomes = list(getattr(parameter, "bg_genomes", []) or [])
    prefixes = fg_prefixes + bg_prefixes
    genomes = fg_genomes + bg_genomes
    # One cache has one policy for a primer the index lacks, so scanning is
    # all or nothing: every reference needs its FASTA, and a configured host is
    # scanned only when the user asked for that.
    scan = (
        len(genomes) == len(prefixes)
        and all(os.path.exists(str(g)) for g in genomes)
        and (not bg_prefixes or bool(getattr(args, "scan_background", False)))
    )
    references = (
        list(zip(prefixes, genomes, strict=True)) if scan else [(p, None) for p in prefixes]
    )
    # The evaluation's geometry, not params.json's `fg_circular`: the targets
    # are circular unless --linear was given, exactly as the per-reference
    # figures beside these limits were measured. The limit evaluator has ONE
    # circular flag for every reference, where the evaluation gives hosts
    # their own (`bg_circular`). Where that difference can change a figure the
    # limits are reported as not evaluated instead of evaluated on a geometry
    # the report does not describe.
    circular = not args.linear
    host_differs = bool(bg_prefixes) and bool(getattr(parameter, "bg_circular", False)) != circular
    geometry_conflict = ""
    if host_differs and (scan or constraints.max_host_coverage is not None):
        geometry_conflict = (
            "the targets are evaluated as "
            + ("circular" if circular else "linear")
            + " and the configured host as "
            + ("linear" if circular else "circular")
            + ", and the limit evaluator applies one geometry to every reference, "
            "so the configured limits were not evaluated"
        )

    def check(oligos):
        from neoswga.core.dominating_set_adapter import DominatingSetAdapter
        from neoswga.core.exceptions import DesignError
        from neoswga.core.panel_acceptance import enforce_constraints

        def not_evaluated(reason):
            return {"evaluated": False, "unavailable": reason, "violations": None, "values": []}

        if geometry_conflict:
            return not_evaluated(geometry_conflict)
        try:
            cache, why_not = _limit_cache(oligos, references, scan, circular)
            if cache is None:
                return not_evaluated(why_not)
            optimizer = DominatingSetAdapter(
                cache,
                fg_prefixes,
                fg_lengths,
                bg_prefixes,
                bg_lengths,
                config=context.optimizer_config(verbose=False, fg_circular=circular),
                conditions=context.conditions,
            )
            report = enforce_constraints(
                list(oligos), optimizer, candidates=[], constraints=constraints, config=None
            )
        except DesignError:
            raise
        except (OSError, ValueError, KeyError, RuntimeError) as exc:
            return not_evaluated(f"the configured limits could not be evaluated: {exc}")
        return {
            "evaluated": True,
            "unavailable": None,
            "violations": list(report.violations),
            "values": [
                {"limit": name, "panel": value, "configured": limit}
                for name, value, limit in report.values
            ],
        }

    return check


def _improvement_references(args, parameter, foreground):
    """One `ReferenceSpec` per target and host, as `evaluate-set` builds them.

    The configured hosts and the ones given by `--background` are both
    evaluated, each on its own. Built by the Phase 2 helper rather than here,
    so the two commands cannot disagree about what a reference is.
    """
    from neoswga.cli._common import background_references_from_genomes
    from neoswga.cli.evaluate import _reference_specs

    prefixes, genomes, lengths = foreground
    bg_prefixes = list(getattr(parameter, "bg_prefixes", []) or [])
    bg_genomes = list(getattr(parameter, "bg_genomes", []) or [])
    bg_lengths = list(getattr(parameter, "bg_seq_lengths", []) or [])
    if len(bg_genomes) != len(bg_prefixes):
        # Kept aligned here, so a host given by path below keeps its own FASTA
        # whatever the configured lists look like.
        bg_genomes = [None] * len(bg_prefixes)
    extra = []
    if getattr(args, "background", None):
        extra = background_references_from_genomes(args.background, args.output)
    return _reference_specs(
        args,
        prefixes,
        genomes,
        lengths,
        bg_prefixes + [host["prefix"] for host in extra],
        bg_genomes + [host["genome"] for host in extra],
        bg_lengths + [host["length"] for host in extra],
    )


@params_command
def run_improve_set(args):
    """Diagnose an existing oligo set and propose edits. Reports; applies nothing."""
    from neoswga.cli.evaluate import _resolve_primers, _resolve_sources
    from neoswga.core import parameter
    from neoswga.core.design_context import design_context_from_params
    from neoswga.core.design_request import design_request_for_run
    from neoswga.core.set_improvement import ImprovementSettings, improve_set, report_lines

    if not getattr(args, "json_file", None) and not getattr(args, "genome", None):
        # Said here, so the message names this command and what each route
        # gives, instead of the one `evaluate-set` words for itself.
        raise ValueError(
            "improve-set needs either -j params.json or --genome FASTA. With "
            "--genome alone the set is diagnosed and drops are proposed; adds and "
            "swaps need the candidate pool that -j names."
        )

    # Resolved from the params FILE, before anything is read: it is what
    # carries `fixed_oligos`, and a file the design commands would refuse is
    # refused here by name too.
    request = design_request_for_run(args, None)
    primers = _resolve_primers(args)
    os.makedirs(args.output, exist_ok=True)
    foreground = _resolve_sources(args)

    configured = request is not None
    # With no params.json the limits are the documented defaults, and the
    # report says which they were. `vars(parameter)` is the resolved file.
    context = design_context_from_params(vars(parameter) if configured else {})
    specs = _improvement_references(args, parameter, foreground)

    candidates, why_no_pool = None, "no candidate pool: pass -j params.json to name one"
    limit_check = None
    if configured:
        candidates, why_no_pool = _improvement_candidates(parameter, context)
        limit_check = _panel_limit_check(args, parameter, context)

    settings = ImprovementSettings(
        extension=context.coverage_reach,
        max_dimer_bp=context.max_dimer_bp,
        max_dimer_dg=context.max_dimer_dg,
        min_tm=context.min_tm,
        max_tm=context.max_tm,
        fixed_oligos=request.fixed_oligos if configured else (),
        excluded_oligos=request.excluded_oligos if configured else (),
        max_edits=args.max_edits,
    )
    report = improve_set(
        primers,
        specs,
        context.conditions,
        settings,
        candidates,
        limit_check=limit_check,
        pool_unavailable=why_no_pool,
    )

    result = report.as_dict()
    result["settings"]["source"] = "params.json" if configured else "defaults (no params.json)"
    result["design_request"] = request.request_hash if configured else None
    absent = sorted(set(settings.fixed_oligos) - set(result["primers"]))
    if absent:
        result["notes"].append(
            "fixed_oligos names oligo(s) that are not in this set: " + ", ".join(absent)
        )

    out_path = os.path.join(args.output, "improvement_report.json")
    with open(out_path, "w") as handle:
        json.dump(result, handle, indent=2)
    print("\n".join(report_lines(result)))
    print(f"\nWrote {out_path}")
    print("Nothing was applied. To act on a proposal use swap-primer or")
    print("expand-primers, or edit the oligo list and run evaluate-set on it.")
    return result


def _add_improve_set_parser(subparsers):
    """`improve-set`. Kept out of `add_parsers`, which is near its length budget.

    Only options the handler reads are declared. `add_common_options` is not
    used: it brings flags (`--data-dir`, the GPU flags, `--enable-qa`) this
    command has no reader for, and an option nothing reads is the defect
    `tests/test_every_cli_option_has_an_effect.py` exists to keep out.
    """
    from neoswga.cli._common import add_position_source_options

    p = subparsers.add_parser(
        "improve-set",
        help="Diagnose an existing oligo set per target and host, and propose "
        "edits to it (reports; applies nothing)",
        description=(
            "Start from a primer set you already have. Reports each oligo's "
            "contribution on every target and host, then proposes single edits "
            "(drop, add, swap), each checked against the dimer limit and the Tm "
            "window before it is listed. Writes improvement_report.json and "
            "changes no primer set."
        ),
    )
    p.add_argument(
        "-j",
        "--json-file",
        type=str,
        help="Parameters JSON file: the candidate pool (data_dir/step3_df.csv), "
        "the reaction, max_dimer_bp, the Tm window, panel limits and "
        "fixed_oligos. Optional with --genome, in which case only drops can be "
        "proposed.",
    )
    p.add_argument("--primers", nargs="+", help="Primer sequences")
    p.add_argument("--primers-file", help="File with one primer per line")
    p.add_argument(
        "--from-results",
        metavar="DIR",
        help="Read the oligo set from a finished run's step4_improved_df.csv "
        "instead of --primers. One set, not the union of the alternatives.",
    )
    p.add_argument(
        "--set",
        dest="set_index",
        type=int,
        default=0,
        help="Which of the alternative primer sets --from-results reads (default: 0).",
    )
    p.add_argument(
        "--background",
        nargs="+",
        metavar="FASTA",
        help="Host genome FASTA(s) to report against, needing no params.json "
        "entry. Sites come from k-mer counts unless --scan-background is given.",
    )
    p.add_argument(
        "--max-edits",
        type=int,
        default=5,
        help="How many ranked proposals to report in EACH section of the report "
        "(drops that cost nothing, adds, swaps, trade-off drops; default: 5). "
        "Each section states how many it shows of how many were considered.",
    )
    p.add_argument("-o", "--output", default="improvement", help="Output directory")
    p.add_argument(
        "--linear",
        action="store_true",
        help="Treat targets as linear (default: circular, as evaluate-set does)",
    )
    add_position_source_options(p)
    return p


def add_parsers(subparsers):
    """Register this group's subcommands on the shared subparsers object.

    Called by neoswga.cli_unified.create_parser(). Extracted from the former
    monolithic create_parser() so each command group owns its argparse setup
    next to its handlers.
    """
    import argparse  # noqa: F401  (used by some command blocks)

    from neoswga.cli._common import add_common_options  # noqa: F401

    expand_parser = subparsers.add_parser(
        "expand-primers",
        help="Expand existing primer set with additional primers to fill coverage gaps",
    )
    expand_parser.add_argument("-j", "--json-file", required=True, help="Parameters JSON file")
    expand_parser.add_argument(
        "--fixed-primers",
        nargs="+",
        required=True,
        help="Primer sequences to keep (already validated)",
    )
    expand_parser.add_argument(
        "--fixed-primers-file", help="File with fixed primers (one per line)"
    )
    expand_parser.add_argument(
        "--failed-primers", nargs="+", help="Primer sequences to exclude (failed in wet lab)"
    )
    expand_parser.add_argument(
        "--candidates-file",
        help="CSV of candidate primers to draw new ones from. Without this, "
        "expand-primers requires data_dir/step3_df.csv from a prior 'prepare-candidates' run; "
        "with it, that becomes a fallback rather than a precondition.",
    )
    expand_parser.add_argument(
        "--failed-primers-file", help="File with failed primers to exclude (one per line)"
    )
    expand_parser.add_argument(
        "--num-new", type=int, default=6, help="Number of new primers to add (default: 6)"
    )
    expand_parser.add_argument(
        "--optimization-method",
        # The None sentinel, as on `optimize`. "hybrid" is both the sensible
        # default and a legitimate explicit choice, so a real default cannot
        # tell "the user typed hybrid" from "the user said nothing", and a
        # configured method must lose to the first and win against the second.
        default=None,
        # Only what `PrimerExpander.expand` implements. This listed all six
        # methods `optimize` offers, and the three it does not implement fell
        # through to a branch that ran hybrid and logged a warning, so
        # `--optimization-method network` on this command was a no-op that
        # looked like a choice. `expand` now raises on an unsupported method;
        # argparse rejecting it here turns that into a message before the run
        # rather than after the cache is built.
        choices=["hybrid", "background-aware", "dominating-set"],
        help="Optimization method (default: hybrid)",
    )
    expand_parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Random seed for reproducible expansion.",
    )
    expand_parser.add_argument(
        "--bam",
        help="Mapped BAM of real sequencing reads against the "
        "target genome. Low-depth regions are merged with "
        "in-silico coverage gaps and the candidate pool is "
        "focused on primers that bind inside the gaps. "
        "Requires the [bam] extra (pip install 'neoswga[bam]').",
    )
    expand_parser.add_argument(
        "--reference",
        help="FASTA the reads were aligned to. Required only for a CRAM, which stores differences from a reference rather than sequence and cannot be decoded without it.",
    )
    expand_parser.add_argument(
        "--min-depth",
        type=int,
        default=5,
        help="Sequencing depth below which a base counts as a " "BAM coverage gap (default: 5).",
    )
    expand_parser.add_argument(
        "--min-gap-size",
        type=int,
        default=10000,
        help="Minimum gap length to act on, bp (default: 10000).",
    )
    expand_parser.add_argument(
        "--contig-alias",
        action="append",
        default=None,
        metavar="FG=BAMCONTIG",
        help="Map a foreground reference to a BAM contig when their names differ. The key is a FASTA RECORD name, or the prefix/basename when the reference holds one record. Repeatable.",
    )
    expand_parser.add_argument(
        "--output", "-o", required=True, help="Output directory for expanded primer set"
    )
    expand_parser.add_argument(
        "--quiet", "-q", action="store_true", help="Suppress progress output"
    )

    # Analyze coverage - read-only inspection of in-silico + BAM gaps

    swap_parser = subparsers.add_parser(
        "swap-primer",
        help="Replace under-performing primers in an existing set with better "
        "candidates from a pool (greedy dimer-aware optimization).",
    )
    swap_parser.add_argument("-j", "--json-file", required=True, help="Parameters JSON file")
    swap_parser.add_argument("--primers", nargs="+", required=True, help="Current primer set")
    swap_parser.add_argument("--primers-file", help="File with current primers (one per line)")
    swap_parser.add_argument(
        "--candidates-file",
        help="File with candidate pool for replacement, "
        "one primer per line. Defaults to step2_df.csv "
        "primers if present in data_dir.",
    )
    swap_parser.add_argument(
        "--max-swaps", type=int, default=3, help="Maximum replacements to attempt (default: 3)"
    )
    swap_parser.add_argument(
        "--output",
        "-o",
        help="Output JSON with before/after set and per-swap " "deltas (default: stdout)",
    )
    swap_parser.add_argument("--quiet", "-q", action="store_true")
    swap_parser.add_argument(
        "--seed", type=int, default=None, help="Random seed for reproducible swaps."
    )

    # Contract set: remove redundant primers while keeping coverage above threshold

    contract_parser = subparsers.add_parser(
        "contract-set",
        help="Remove redundant primers from a set while keeping coverage above "
        "--min-coverage. Greedy leave-one-out.",
    )
    contract_parser.add_argument("-j", "--json-file", required=True)
    contract_parser.add_argument("--primers", nargs="+", required=True)
    contract_parser.add_argument("--primers-file")
    contract_parser.add_argument(
        "--min-coverage",
        type=float,
        default=0.70,
        help="Minimum chemistry-adjusted foreground coverage to keep (default: 0.70)",
    )
    contract_parser.add_argument("--output", "-o")
    contract_parser.add_argument(
        "--seed", type=int, default=None, help="Random seed for reproducible contraction."
    )
    contract_parser.add_argument("--quiet", "-q", action="store_true")

    # Rescore set under arbitrary conditions

    rescore_parser = subparsers.add_parser(
        "rescore-set",
        help="Rescore an existing primer set under arbitrary reaction "
        "conditions (polymerase + additives) without re-optimizing.",
    )
    rescore_parser.add_argument("-j", "--json-file", required=True)
    rescore_parser.add_argument("--primers", nargs="+", required=True)
    rescore_parser.add_argument("--primers-file")
    rescore_parser.add_argument("--polymerase", choices=_polymerase_names())
    rescore_parser.add_argument("--reaction-temp", type=float)
    rescore_parser.add_argument("--mg-conc", type=float)
    rescore_parser.add_argument("--na-conc", type=float)
    rescore_parser.add_argument("--dmso-percent", type=float)
    rescore_parser.add_argument("--betaine-m", type=float)
    rescore_parser.add_argument("--trehalose-m", type=float)
    rescore_parser.add_argument("--formamide-percent", type=float)
    rescore_parser.add_argument("--ethanol-percent", type=float)
    rescore_parser.add_argument("--urea-m", type=float)
    rescore_parser.add_argument("--tmac-m", type=float)
    rescore_parser.add_argument("--output", "-o")
    rescore_parser.add_argument("--quiet", "-q", action="store_true")

    _add_improve_set_parser(subparsers)

    # Predict efficiency - unified confidence score for primer set
