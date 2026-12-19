"""Shared CLI helpers extracted from cli_unified.py.

Pure leaf utilities (input validation, params loading, GPU setup, reaction
presets, RNG seeding, run-manifest writing). Handler submodules and
cli_unified both import from here, so this module must not import either of
them (no circular dependency).
"""

import argparse
import functools
import json
import logging
import os
import sys

from neoswga.core.registry import polymerase_names as _polymerase_names

logger = logging.getLogger(__name__)


def params_command(_func=None, *, merge=("json_file",), seed=False, validate=True):
    """Decorator for params.json-based CLI handlers' common entry preamble.

    Runs, in order, before the wrapped handler body:
      1. ``validate_params_json_file(args.json_file)`` -- when ``validate`` and
         ``args`` carries a non-None ``json_file``;
      2. ``merge_args_to_parameter(args, parameter, merge)`` -- when ``merge`` is
         truthy (default: just the standard ``["json_file"]`` merge);
      3. ``_apply_seed(args)`` -- when ``seed`` is True.

    Handler-specific extras (additional ``merge_args_to_parameter`` calls,
    ``_record_run_manifest`` writes, timing, try/except) stay in the body; this
    only factors out the mechanical, zero-variation opener. Validating before
    seeding means a bad params path fails fast (the previous hand-written order
    seeded first, which was wasted work on the error path).
    """

    def decorator(func):
        @functools.wraps(func)
        def wrapper(args):
            if validate and getattr(args, "json_file", None) is not None:
                validate_params_json_file(args.json_file)
            if merge:
                from neoswga.core import parameter

                merge_args_to_parameter(args, parameter, list(merge))
            if seed:
                _apply_seed(args)
            return func(args)

        return wrapper

    return decorator(_func) if _func is not None else decorator


def check_jellyfish_available():
    """Require jellyfish itself. Kept for importers; see the function below."""
    check_kmer_counter_available(None, need_jellyfish=True)


def check_kmer_counter_available(json_file=None, need_jellyfish=False):
    """Exit with install advice unless the counter this run will use is present.

    Called before `count-kmers` and `design`. It asked for jellyfish alone until
    2026-11-23, so a machine with only KMC3 was refused even though
    `kmer_backend.select_backend` prefers KMC. The counter is resolved the way
    counting resolves it: `kmer_counter` in the params FILE (this runs before
    `get_params`) names one strictly; otherwise KMC, then jellyfish.

    `need_jellyfish` is for the exclusion and blacklist genomes, which
    `run_step1` still counts with `run_jellyfish` directly.
    """
    import json

    from neoswga.core.kmer_backend import JellyfishBackend, select_backend
    from neoswga.core.kmer_counter import get_jellyfish_version

    name = None
    if json_file:
        try:
            with open(json_file) as handle:
                name = json.load(handle).get("kmer_counter")
        except (OSError, ValueError, AttributeError):
            name = None  # the params validation that follows reports it
    backend = select_backend(name or None)
    backends = [backend]
    if need_jellyfish and backend.name != "jellyfish":
        backends.append(JellyfishBackend())
    for required in backends:
        if required.available():
            continue
        if not name and required is backend:
            # Nothing was requested, so either counter would do; say so.
            logger.error(
                "No k-mer counter found in PATH. Install either KMC3 "
                "(conda install -c bioconda kmc) or jellyfish "
                "(conda install -c bioconda jellyfish)."
            )
        else:
            logger.error(
                f"The {required.name} k-mer counter is required but not found in "
                f"PATH. {required.install_hint}"
            )
        sys.exit(1)
    if any(b.name == "jellyfish" for b in backends):
        version = get_jellyfish_version()
        if version and version.split(".")[0] == "1":
            logger.error(
                f"Jellyfish version {version} detected. NeoSWGA requires Jellyfish 2.x.\n"
                "Please upgrade: https://github.com/gmarcais/Jellyfish"
            )
            sys.exit(1)


# =============================================================================
# Input Validation Utilities
# =============================================================================

# =============================================================================
# Validation Constants
# =============================================================================

# Valid DNA bases (IUPAC nucleotide codes)
VALID_DNA_BASES = frozenset("ACGTRYSWKMBDHVN")

# Primer length bounds
MAX_PRIMER_LENGTH = 50
MIN_PRIMER_LENGTH = 4

# Forbidden characters in file paths (shell metacharacters, null bytes)
FORBIDDEN_PATH_CHARS = frozenset(";&|`$\x00")


def validate_primer_sequence(primer: str, name: str = "primer") -> str:
    """
    Validate a primer sequence for safety and correctness.

    Args:
        primer: The primer sequence to validate
        name: Name for error messages (e.g., "fixed primer")

    Returns:
        Validated and normalized (uppercase) primer sequence

    Raises:
        ValueError: If primer is invalid
    """
    if not primer:
        raise ValueError(f"Empty {name} sequence")

    # Normalize to uppercase
    primer = primer.strip().upper()

    # Check length
    if len(primer) < MIN_PRIMER_LENGTH:
        raise ValueError(
            f"Invalid {name} '{primer}': too short " f"(minimum {MIN_PRIMER_LENGTH} bp)"
        )
    if len(primer) > MAX_PRIMER_LENGTH:
        raise ValueError(
            f"Invalid {name} '{primer}': too long " f"(maximum {MAX_PRIMER_LENGTH} bp)"
        )

    # Check for valid DNA bases only
    invalid_chars = set(primer) - VALID_DNA_BASES
    if invalid_chars:
        raise ValueError(
            f"Invalid {name} '{primer}': contains invalid characters "
            f"{invalid_chars}. Only IUPAC nucleotide codes allowed."
        )

    return primer


def validate_path_security(path: str, context: str = "path") -> None:
    """
    Validate a path for security issues (traversal, injection).

    This is the shared validation logic used by both primer file
    and log file path validation.

    Args:
        path: The path string to validate (before normalization)
        context: Description for error messages (e.g., "primer file", "log")

    Raises:
        ValueError: If path contains security issues
    """
    # Check for path traversal BEFORE normalization (normpath resolves '..')
    if ".." in path:
        raise ValueError(f"Invalid {context}: directory traversal not allowed")

    # Check for forbidden characters (shell metacharacters, null bytes)
    if FORBIDDEN_PATH_CHARS.intersection(path):
        raise ValueError(f"Invalid {context}: contains suspicious characters")


def validate_primer_file(filepath: str) -> str:
    """
    Validate a primer file path for safety.

    Args:
        filepath: Path to validate

    Returns:
        Validated absolute path

    Raises:
        ValueError: If path is invalid or suspicious
    """
    validate_path_security(filepath, "primer file path")

    # Now safe to normalize
    filepath = os.path.expanduser(filepath)
    filepath = os.path.normpath(filepath)
    filepath = os.path.abspath(filepath)

    return filepath


def load_primers_from_file(filepath: str, name: str = "primer") -> list:
    """
    Safely load and validate primers from a file.

    Args:
        filepath: Path to primer file (one primer per line)
        name: Name for error messages

    Returns:
        List of validated primer sequences
    """
    filepath = validate_primer_file(filepath)

    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Primer file not found: {filepath}")

    primers = []
    with open(filepath) as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            # Skip empty lines and comments
            if not line or line.startswith("#"):
                continue
            try:
                primer = validate_primer_sequence(line, f"{name} (line {line_num})")
                if primer not in primers:
                    primers.append(primer)
            except ValueError as e:
                logger.warning(f"Skipping invalid line {line_num}: {e}")

    return primers


def collect_primers_from_args(
    cli_primers: list,
    primers_file: str,
    name: str = "primer",
    allow_empty: bool = False,
) -> list:
    """
    Collect and validate primers from CLI arguments and/or file.

    Consolidates the repeated pattern of loading primers from both
    command-line arguments and files, with deduplication.

    Args:
        cli_primers: List of primer sequences from CLI arguments (or None)
        primers_file: Path to primer file (or None)
        name: Name for error messages (e.g., "fixed primer")
        allow_empty: If False, raises error when no primers found

    Returns:
        List of validated, deduplicated primer sequences

    Raises:
        SystemExit: On validation errors (logs error and exits)
    """
    primers = []

    # Load from CLI arguments
    if cli_primers:
        for primer in cli_primers:
            try:
                validated = validate_primer_sequence(primer, name)
                if validated not in primers:
                    primers.append(validated)
            except ValueError as e:
                logger.error(str(e))
                sys.exit(1)

    # Load from file
    if primers_file:
        try:
            file_primers = load_primers_from_file(primers_file, name)
            for primer in file_primers:
                if primer not in primers:
                    primers.append(primer)
        except (ValueError, FileNotFoundError) as e:
            logger.error(str(e))
            sys.exit(1)

    # Check if we got any primers
    if not allow_empty and not primers:
        logger.error(f"No {name}s provided")
        sys.exit(1)

    return primers


# =============================================================================
# Parameter File Validation
# =============================================================================


def validate_params_json_file(path):
    """Validate that a parameter file exists and contains valid JSON.

    Prints a user-friendly error and exits if the file is missing or malformed.
    """
    if path is None:
        print("Error: -j/--json-file is required.", file=sys.stderr)
        print("Usage: neoswga <command> -j params.json", file=sys.stderr)
        print("To create a params.json: neoswga init --genome target.fasta", file=sys.stderr)
        sys.exit(1)
    if not os.path.isfile(path):
        print(f"Error: parameter file '{path}' not found.", file=sys.stderr)
        sys.exit(1)
    try:
        with open(path) as f:
            data = json.load(f)
    except json.JSONDecodeError as e:
        print(f"Error: '{path}' is not valid JSON: {e}", file=sys.stderr)
        sys.exit(1)

    # Validate that essential fields are present
    if not data:
        print(
            f"Error: '{path}' is empty. At minimum, provide 'fg_genome' and 'data_dir'.",
            file=sys.stderr,
        )
        print(
            "Run 'neoswga init --genome target.fasta' to create a valid configuration.",
            file=sys.stderr,
        )
        sys.exit(1)
    # Check for data_dir
    if "data_dir" not in data:
        print(f"Error: '{path}' is missing required field 'data_dir'.", file=sys.stderr)
        print(
            "Run 'neoswga init --genome target.fasta' to create a valid configuration.",
            file=sys.stderr,
        )
        sys.exit(1)
    # Validate data_dir exists (create if needed)
    data_dir = data["data_dir"]
    if data_dir and data_dir != "./" and data_dir != ".":
        if not os.path.isdir(data_dir):
            os.makedirs(data_dir, exist_ok=True)
            logger.info(f"Created data directory: {data_dir}")
    # Check for fg_prefixes (common missing field — #1 new-user crash)
    if "fg_genomes" in data and "fg_prefixes" not in data:
        logger.warning(
            f"'{path}' is missing 'fg_prefixes'. "
            "Consider running 'neoswga init --genome target.fasta' for a complete config."
        )
    # Check for genome specification (multiple accepted conventions)
    has_genome = any(k in data for k in ("fg_genome", "fg_genomes", "fg_prefixes"))
    if not has_genome:
        print(f"Error: '{path}' is missing genome specification.", file=sys.stderr)
        print(
            "Provide 'fg_genome', 'fg_genomes', or 'fg_prefixes' in your params.json.",
            file=sys.stderr,
        )
        print(
            "Run 'neoswga init --genome target.fasta' to create a valid configuration.",
            file=sys.stderr,
        )
        sys.exit(1)

    # Run automatic parameter validation (ERROR-level issues only)
    try:
        from neoswga.core.param_validator import ParamValidator, ValidationLevel

        validator = ParamValidator()
        results = validator.validate_params(data)
        # Skip errors already handled by the checks above (required keys, file existence)
        # to avoid false positives — only catch value/type errors (ranges, polymerase, method)
        already_checked = {"fg_genomes", "bg_genomes", "fg_prefixes", "data_dir", "params_file"}
        errors = [
            r
            for r in results
            if r.level == ValidationLevel.ERROR
            and r.parameter not in already_checked
            and "File not found" not in r.message
        ]
        if errors:
            print(
                f"\nParameter validation found {len(errors)} error(s) in '{path}':", file=sys.stderr
            )
            for err in errors:
                print(f"  - {err.message}", file=sys.stderr)
            print(f"\nRun 'neoswga validate-params -j {path}' for full details.", file=sys.stderr)
            sys.exit(1)
    except ImportError:
        pass  # ParamValidator not available — skip validation
    except Exception as e:
        # Don't block pipeline on validator bugs
        logger.debug(f"Parameter validation skipped: {e}")


# =============================================================================
# Parameter Merger Utility
# =============================================================================


def merge_args_to_parameter(args, parameter, param_names, mapping=None):
    """
    Merge CLI arguments to the parameter module.

    Reduces repetitive hasattr/setattr patterns by handling parameter
    transfer in a generic way.

    Args:
        args: argparse Namespace with CLI arguments
        parameter: The parameter module to update
        param_names: List of parameter names to transfer
        mapping: Optional dict mapping arg names to parameter names
                 (e.g., {'bsa': 'bsa_ug_ml'})

    Example:
        merge_args_to_parameter(args, parameter, [
            'gc_min', 'gc_max', 'min_tm', 'max_tm',
            'min_fg_freq', 'max_bg_freq', 'max_gini'
        ])

        # With mapping
        merge_args_to_parameter(args, parameter, ['bsa'], {'bsa': 'bsa_ug_ml'})
    """
    if mapping is None:
        mapping = {}

    for param in param_names:
        if hasattr(args, param):
            value = getattr(args, param)
            if value is not None:
                target_name = mapping.get(param, param)
                setattr(parameter, target_name, value)


UNIMPLEMENTED_MESSAGE = (
    "{flag} is accepted but not implemented: {detail}. "
    "The run continues with the option ignored."
)

# Options the parsers accept that no module consumes. They stay in the
# interface because removing a published argument turns a working script into a
# parse error, which is the repository owner's call; what they no longer do is
# log a message that reads as confirmation. An entry here is a promise the tool
# does not keep, so wiring an option means deleting its entry, not editing it.
UNIMPLEMENTED_OPTIONS = {
    "use_enhanced_features": (
        "--use-enhanced-features",
        "the scoring step runs the standard random-forest model in "
        "neoswga/core/models/, and rf_preprocessing.predict_with_enhanced_"
        "features has no caller in the pipeline",
    ),
    "enhanced_model_path": (
        "--enhanced-model-path",
        "no scoring path loads an enhanced model file",
    ),
    "use_background_filter": (
        "--use-background-filter",
        "optimize builds no Bloom filter; candidates are screened against the "
        "background by the separate pre-filter that --no-bg-prefilter disables. "
        "To screen against a pre-built Bloom filter, run "
        "'neoswga filter --use-bloom-filter --bloom-filter-path <file>' before "
        "optimizing",
    ),
    "background_bloom_path": (
        "--background-bloom-path",
        "a pre-built Bloom filter is read only by improved_pipeline, which the "
        "optimize command does not use; see --no-bg-prefilter for the screening "
        "optimize does perform. A Bloom filter screens CANDIDATES, so it is "
        "consumed earlier: run 'neoswga filter --use-bloom-filter "
        "--bloom-filter-path <file>'",
    ),
    "background_sampled_path": (
        "--background-sampled-path",
        "a pre-built sampled index is read only by improved_pipeline, which the "
        "optimize command does not use; see --no-bg-prefilter for the screening "
        "optimize does perform. The index is found beside the filter it was "
        "built with, so run 'neoswga filter --use-bloom-filter "
        "--bloom-filter-path <file>'",
    ),
    "max_optimization_time": (
        "--max-optimization-time",
        "no optimizer enforces a wall-clock budget, so a long run is not " "interrupted",
    ),
}


def report_unimplemented_options(args):
    """Warn about each unconsumed option the caller actually set.

    Returns the flags reported, so a caller can act on the list rather than
    parse the log. An option left at its default is silent: only a request the
    tool cannot honour is worth interrupting the user for.
    """
    reported = []

    for attr, (flag, detail) in UNIMPLEMENTED_OPTIONS.items():
        value = getattr(args, attr, None)
        if value is None or value is False:
            continue
        logger.warning(UNIMPLEMENTED_MESSAGE.format(flag=flag, detail=detail))
        reported.append(flag)

    return reported


def setup_gpu_acceleration(args, parameter, quiet=False):
    """Record the GPU request and report that it does not change the run.

    `neoswga.core.gpu_acceleration` exists, but no pipeline stage dispatches to
    it: neither `--use-gpu` nor CuPy being importable changes a result or a
    runtime. The attributes are still written because they are part of the
    parameter object's surface and cost nothing to keep.

    `quiet` is accepted for call-site compatibility and does not suppress the
    warning -- an option that cannot do what it says is not routine output.
    """
    no_gpu = getattr(args, "no_gpu", False)
    use_gpu = getattr(args, "use_gpu", False)

    if no_gpu:
        parameter.use_gpu = False
        return

    if use_gpu:
        parameter.use_gpu = True
        parameter.gpu_device = getattr(args, "gpu_device", 0)
        logger.warning(
            UNIMPLEMENTED_MESSAGE.format(
                flag="--use-gpu",
                detail=(
                    "no pipeline stage dispatches to neoswga.core.gpu_acceleration, "
                    "so results and runtime are unchanged whether or not CuPy is "
                    "installed"
                ),
            )
        )
        return

    parameter.use_gpu = False
    logger.debug("GPU acceleration is not connected to any pipeline stage")


# Preset configurations for reaction conditions
# The named presets, each an optimizer-facing config derived from the SAME
# reaction-conditions factory that `--preset` applies (see PRESET_FACTORIES and
# load_preset_conditions below). It used to be a hand-maintained literal that had
# drifted: `show-presets` printed 37 C / 0 mM Mg for standard_phi29 while
# `--preset standard_phi29` applied 30 C / 2.5 mM, and long_primers_15mer
# advertised 7% DMSO / 1.5 M betaine while applying 5% / 1.0 M. Three of four
# presets described something the tool would not do. Deriving them removes the
# divergence by construction.
# Every name `--preset` accepts, in the order `show-presets` lists them. The
# filter parser takes its choices from here. `--preset` applies a reaction and
# nothing else: the display table also carried an optimization method and a set
# size, which `show-presets` printed and no command applied (2026-11-24).
PRESET_NAMES = (
    "standard_phi29",
    "enhanced_equiphi29",
    "high_gc_genome",
    "long_primers_15mer",
    "q_solution",
    "gc_melt",
    "crude_sample",
    "low_temp",
    "bst",
    "klenow",
    "extreme_gc",
)


def _build_presets():
    out = {}
    for name in PRESET_NAMES[:4]:
        applied = load_preset_conditions(name)
        out[name] = {
            "temperature": applied["reaction_temp"],
            "polymerase": applied["polymerase"],
            "dmso_percent": applied["dmso_percent"],
            "betaine_m": applied["betaine_m"],
            "na_conc": applied["na_conc"],
            "mg_conc": applied["mg_conc"],
            "ssb": applied["ssb"],
        }
    return out


# Command groups for organized help display


# Concentration additives carried by a reaction-conditions preset. Kept as an
# explicit tuple rather than introspected so the set is greppable and reviewable;
# tests/test_preset_round_trip.py asserts it stays complete against
# ReactionConditions.__init__.
PRESET_ADDITIVE_FIELDS = (
    "dmso_percent",
    "betaine_m",
    "trehalose_m",
    "formamide_percent",
    "glycerol_percent",
    "bsa_ug_ml",
    "peg_percent",
    "ethanol_percent",
    "urea_m",
    "tmac_m",
    "propanediol_m",
    # Buffer species added with the schema v2 chemistry work. Defaults of 0
    # preserve behaviour; presets may set them to describe a real buffer.
    "k_conc",
    "nh4_conc",
    "dntp_conc",
    "dtt_mm",
)


def load_preset_conditions(preset_name):
    """
    Load predefined reaction conditions preset.

    Args:
        preset_name: Name of preset to load

    Returns:
        Dictionary of reaction condition parameters
    """
    from neoswga.core import reaction_conditions as rc

    preset_map = {
        "standard_phi29": rc.get_standard_conditions(),
        "enhanced_equiphi29": rc.get_enhanced_conditions(),
        "high_gc_genome": rc.get_high_gc_conditions(),
        "long_primers_15mer": rc.get_enhanced_conditions(),  # Same as enhanced but user intent is longer primers
        "q_solution": rc.get_q_solution_equivalent(),
        "gc_melt": rc.get_gc_melt_conditions(),
        "crude_sample": rc.get_crude_sample_conditions(),
        "low_temp": rc.get_low_temp_conditions(),
        "bst": rc.get_bst_conditions(),
        "klenow": rc.get_klenow_conditions(),
        "extreme_gc": rc.get_extreme_gc_conditions(),
    }

    if preset_name not in preset_map:
        logger.error(f"Unknown preset: {preset_name}")
        return {}

    conditions = preset_map[preset_name]

    # Convert ReactionConditions to dict.
    #
    # Every concentration knob on ReactionConditions must appear here. This list
    # previously omitted urea_m, tmac_m, ethanol_percent and formamide_percent, so
    # `--preset extreme_gc` silently dropped the two additives that define it
    # (urea_m=0.5, tmac_m=0.05) and applied a preset that was no longer that preset.
    # tests/test_preset_round_trip.py enforces coverage against the dataclass.
    out = {
        "reaction_temp": conditions.temp,
        "polymerase": conditions.polymerase,
        "na_conc": conditions.na_conc,
        "mg_conc": conditions.mg_conc,
        "ssb": conditions.ssb,
    }
    # An additive a design refuses is left OUT of the preset rather than
    # carried silently.
    #
    # `resolve_design_request` reads the params FILE, and a preset reaches the
    # `parameter` globals instead, so its additives never passed that refusal.
    # `crude_sample` and `q_solution` both set `glycerol_percent`, whose duplex
    # model the evidence registry records as `absent`: the value was accepted,
    # range-checked, written into the run manifest's `effective_conditions`,
    # and contributed exactly nothing to any Tm. The same number written into
    # params.json is refused outright, so one chemistry had two answers
    # depending on which door it came through.
    #
    # Dropped and named rather than refused: the rest of these presets is
    # sound -- betaine, BSA and PEG for `crude_sample` -- and refusing the
    # whole preset would withdraw a recommended configuration over one
    # unmodelled component.
    from neoswga.core.model_evidence import refuses_additive

    for name in PRESET_ADDITIVE_FIELDS:
        value = getattr(conditions, name)
        if value and refuses_additive(name):
            logger.warning(
                "Preset %r sets %s=%s, which is left out: no term models its "
                "melting-temperature effect (evidence status 'absent'), and a "
                "design refuses it. Every other setting in the preset is "
                "applied.",
                preset_name,
                name,
                value,
            )
            continue
        out[name] = value
    return out


# Built after load_preset_conditions so the two cannot disagree.
PRESETS = _build_presets()


def add_common_options(parser):
    """Add options common to all steps"""
    parser.add_argument("-j", "--json-file", type=str, help="Parameters JSON file")
    parser.add_argument("-z", "--data-dir", type=str, help="Data directory")
    parser.add_argument(
        "--polymerase",
        choices=_polymerase_names(),
        help="Polymerase type: phi29 (30-40C), equiphi29 (42-45C), bst (60-65C), klenow (25-40C)",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    parser.add_argument("-q", "--quiet", action="store_true", help="Minimal output")

    # GPU acceleration. Accepted, and not implemented: see
    # UNIMPLEMENTED_OPTIONS and setup_gpu_acceleration.
    parser.add_argument(
        "--use-gpu",
        action="store_true",
        help="Not implemented: no pipeline stage dispatches to the CuPy "
        "backend, so this changes neither results nor runtime",
    )
    parser.add_argument(
        "--no-gpu",
        action="store_true",
        help="Accepted for compatibility. No stage uses a GPU, so this is " "already the behaviour",
    )
    parser.add_argument(
        "--gpu-device",
        type=int,
        default=0,
        help="GPU device ID. Recorded and not used; see --use-gpu",
    )

    # Quality assurance (Category 3)
    parser.add_argument(
        "--enable-qa", action="store_true", help="Enable quality assurance checks at each step"
    )


def _apply_seed(args):
    """Seed all RNGs from --seed for the post-optimize set-producing commands.

    The `optimize` step seeds inside unified_optimizer.run_optimization, but
    expand-primers / swap-primer / contract-set / multi-genome run their
    greedy/stochastic logic directly, so seed here for reproducibility.
    """
    seed = getattr(args, "seed", None)
    if seed is None:
        return
    import random

    import numpy as np

    random.seed(seed)
    np.random.seed(seed)
    try:
        from neoswga.core.rf_preprocessing import set_kmer_sampling_seed

        set_kmer_sampling_seed(seed)
    except Exception as e:  # pragma: no cover - defensive
        logger.debug(f"k-mer sampling seed skipped: {e}")
    logger.info(f"Random seed set to {seed} for reproducibility")


def validate_effective_chemistry(parameter, preset_name=None):
    """Refuse an EFFECTIVE configuration outside a recorded model domain.

    `resolve_design_request` validates the params FILE, which is right: a
    request has to be a function of its input. But `--preset` reaches the
    `parameter` globals and never the file, so none of the four guards in
    `model_evidence.require_model_support` ever saw a preset's chemistry. The
    additive guard was the instance found first -- glycerol, fixed 2026-11-01
    by dropping it from the preset -- and it was not the only one.

    The live one is oligo length. A preset sets the POLYMERASE while `min_k`
    and `max_k` come from the file, and eight of the eleven presets name an
    enzyme whose parameter range excludes the documented 6-12 window:
    equiphi29 covers 10-18, bst 15-25, klenow 8-15. `--preset bst` therefore
    computed Tm for 7-12mers at 63 C from a parameter set covering 15-25 nt,
    and delivered a different shortlist -- which is the defect
    `_require_length_support` was written for, word for word: "A Bst design
    filtered through phi29's 6-12 bp window is a recorded defect in this
    project."

    The GC-adaptive clamp into the enzyme's own range would normally catch it,
    and is skipped exactly when the user sets `min_k`/`max_k`, which the
    documented workflow does.

    Validated from the RESOLVED state rather than the file, because that is
    what the step is about to compute with. Only called when a preset was
    applied: without one the effective configuration IS the file, which
    `optimize` already resolves, so no run that works today starts failing.

    Raises:
        DesignError subclass, from `resolve_design_request`, naming the field.

    `docs/validation/2026-11-01-the-preset-path-bypassed-every-guard.md`.
    """
    from neoswga.core.design_request import resolve_design_request

    effective = dict(getattr(parameter, "_json_data", None) or {})
    effective.update(_effective_conditions(parameter) or {})
    for key in ("min_k", "max_k"):
        value = getattr(parameter, key, None)
        if value is not None:
            effective[key] = value

    try:
        resolve_design_request(effective)
    except Exception as exc:
        if preset_name:
            logger.error(
                "Preset %r produces a configuration this model cannot "
                "evaluate: %s. The preset sets the polymerase; the oligo "
                "length window comes from params.json, so set min_k/max_k to "
                "the enzyme's range, or drop the preset.",
                preset_name,
                exc,
            )
        raise


def _effective_conditions(parameter):
    """The reaction the run is actually using, read off the parameter module.

    params.json is not the answer: `retune_for_polymerase` and the GC-adaptive
    strategy both write back here, so a GC-rich target designed with 2 M
    betaine leaves no trace in the file the user wrote. Snapshotting the
    resolved state is what lets `export` and `report` correct a Tm for the
    buffer the design was optimized under instead of a different one.
    """
    from neoswga.core.background_aggregate import resolve_background_aggregate
    from neoswga.core.mismatch_model import resolve_mismatch_model
    from neoswga.core.parameter import REACTION_PARAM_DEFAULTS

    fields = ("polymerase", "reaction_temp", "na_conc", "mg_conc", *REACTION_PARAM_DEFAULTS)
    conditions = {}
    for name in fields:
        value = getattr(parameter, name, None)
        if value is not None:
            conditions[name] = value

    # Recorded here, with the reaction, because it decides how every
    # background site is weighted and so is part of what the step ran under.
    # The RESOLVED value, never None, so a manifest always says which model
    # produced its numbers. It also earns drift detection for free:
    # `filter` under one model and `optimize` under another is exactly what
    # `warn_on_condition_drift` is for, and nothing said so before.
    conditions["mismatch_model"] = resolve_mismatch_model(
        getattr(parameter, "mismatch_model", None)
    )

    # Recorded for the same two reasons: it decides what the background IS, so
    # it is part of what the step ran under, and `filter` under one reading with
    # `optimize` under another is drift worth naming. The RESOLVED value, never
    # None, so a manifest always says which reading produced its numbers.
    conditions["background_aggregate"] = resolve_background_aggregate(
        getattr(parameter, "background_aggregate", None)
    )
    return conditions or None


def warn_on_condition_drift(parameter, reference_step: str = "filter"):
    """Warn when this step's reaction differs from an earlier step's.

    The `filter` subparser registers sixteen chemistry flags plus `--preset`;
    `optimize` registers none and inherits only `--polymerase`. So
    `filter --preset high_gc_genome` followed by a plain `optimize` filters
    under one reaction and scores under another, with nothing said. The
    candidate pool was then selected under a Tm model the optimizer does not
    share.

    Returns the names of the fields that differ, empty when they agree or when
    the reference step has no recorded conditions.
    """
    data_dir = getattr(parameter, "data_dir", None)
    if not data_dir:
        return []

    try:
        from neoswga.core.run_manifest import read_effective_conditions

        recorded = read_effective_conditions(str(data_dir), step=reference_step)
    except Exception as e:  # pragma: no cover - defensive
        logger.debug(f"condition-drift check skipped: {e}")
        return []

    if not recorded:
        return []

    current = _effective_conditions(parameter) or {}
    differing = sorted(name for name, value in recorded.items() if current.get(name) != value)
    if not differing:
        return []

    logger.warning(
        "Reaction conditions differ from the recorded '%s' step: %s. "
        "Chemistry flags (--preset, --betaine-m, --dmso-percent and the rest) "
        "exist on `filter` and not on this step, so a preset applied there does "
        "not carry over. The candidate pool was selected under one Tm model and "
        "is being scored under another.",
        reference_step,
        ", ".join(
            f"{name}: {reference_step}={recorded[name]!r} now={current.get(name)!r}"
            for name in differing
        ),
    )
    return differing


def _record_run_manifest(
    step: str, args, parameter, input_files=None, output_files=None, extra=None
):
    """Best-effort wrapper around run_manifest.write_manifest.

    Failures are swallowed so manifest issues never break a pipeline that
    otherwise succeeded.

    ``output_files`` is separate from ``input_files`` because every step
    handler used to pass its own output as an input, so an entry could not be
    matched to the file it wrote. ``extra`` carries the step's wall time and,
    for optimize, the set size actually used -- ``resolved_params`` is a
    verbatim copy of params.json, so a run invoked with ``-n 160`` was recorded
    there as whatever number the file happened to hold.
    """
    try:
        from neoswga.core.run_manifest import write_manifest

        write_manifest(
            effective_conditions=_effective_conditions(parameter),
            step=step,
            data_dir=getattr(parameter, "data_dir", None),
            params_path=getattr(args, "json_file", None),
            input_files=input_files,
            output_files=output_files,
            extra=extra,
            # The CLI seed lives on args (--seed), not parameter; the previous
            # getattr(parameter, "seed") recorded None even when --seed was set.
            seed=manifest_seed(args, parameter),
        )
    except Exception as e:
        logger.debug(f"run_manifest write skipped: {e}")


def bootstrap_params_from_genome(genome_paths, output_dir, circular=True):
    """Populate the parameter module from bare genome FASTAs.

    The iterative commands all require a params.json carrying `fg_prefixes`,
    `fg_genomes` and `fg_seq_lengths`, which in practice means a prior
    `neoswga init` plus `count-kmers`. Someone holding an oligo list and a
    reference genome has none of that, and the missing piece is bookkeeping
    rather than anything scientific -- so synthesise it.

    K-mer index files are NOT created here. Commands that need binding
    positions should pass `genome_paths` with `on_missing='scan'` so
    PositionCache finds the primers by scanning the FASTA directly.

    Args:
        genome_paths: One or more foreground FASTA paths.
        output_dir: Directory used for `data_dir` and as the k-mer prefix root.
        circular: Whether the targets are circular.

    Returns:
        The dict of parameters that were applied.
    """
    import os

    from neoswga.core import parameter
    from neoswga.core import utility as _utility

    genome_paths = [genome_paths] if isinstance(genome_paths, str) else list(genome_paths)
    for path in genome_paths:
        if not os.path.exists(path):
            raise FileNotFoundError(f"Genome file not found: {path}")

    os.makedirs(output_dir, exist_ok=True)
    prefixes = [
        os.path.join(output_dir, os.path.splitext(os.path.basename(g))[0]) for g in genome_paths
    ]
    lengths = _utility.get_all_seq_lengths(
        fname_genomes=genome_paths, cpus=getattr(parameter, "cpus", 1) or 1
    )

    applied = {
        "fg_genomes": genome_paths,
        "fg_prefixes": prefixes,
        "fg_seq_lengths": lengths,
        "data_dir": output_dir,
        "src_dir": output_dir,
        "fg_circular": circular,
    }
    for key, value in applied.items():
        setattr(parameter, key, value)

    logger.info(
        "Bootstrapped parameters from %d genome(s): %s bp total",
        len(genome_paths),
        f"{sum(lengths):,}",
    )
    return applied


def background_references_from_genomes(genome_paths, output_dir):
    """The bookkeeping for host genomes given by path, with nothing configured.

    The foreground sibling above synthesises `fg_prefixes` / `fg_seq_lengths`
    for someone who has an oligo list and a reference and none of the pipeline's
    artifacts. A host had no such route at all: the background came only from
    `parameter.bg_prefixes` / `bg_genomes`, so no command could score a
    delivered set against a host that was not in the design.

    Two deliberate differences from `bootstrap_params_from_genome`.

    It does NOT write to the `parameter` module. A host supplied for evaluation
    is not a host the design used, and the pooled background fields read those
    globals; setting them would make an evaluation host indistinguishable from a
    configured one. The prefix and the genome are returned together and travel
    together to the call that measures them, which is what
    `kmer_tables.counts_for` documents as its requirement.

    It creates no k-mer table. Counts come from `counts_for`, which reads a
    table at this prefix if one is already there and otherwise scans the genome
    through `query_scan`. Positions, and therefore coverage, need the genome
    held in memory, so they are the caller's opt-in rather than a default --
    `docs/validation/query_scan_2026-09-25.md` has the measured cost.

    Args:
        genome_paths: one or more host FASTA paths.
        output_dir: where the synthesised prefixes are rooted.

    Returns:
        A list of ``{"prefix": str, "genome": str, "length": int}``, in the
        order given.
    """
    import os

    from neoswga.core import parameter
    from neoswga.core import utility as _utility

    genome_paths = [genome_paths] if isinstance(genome_paths, str) else list(genome_paths)
    for path in genome_paths:
        if not os.path.exists(path):
            raise FileNotFoundError(f"Background genome file not found: {path}")

    os.makedirs(output_dir, exist_ok=True)
    lengths = _utility.get_all_seq_lengths(
        fname_genomes=genome_paths, cpus=getattr(parameter, "cpus", 1) or 1
    )
    references = [
        {
            "prefix": os.path.join(output_dir, os.path.splitext(os.path.basename(path))[0]),
            "genome": path,
            "length": int(length),
        }
        for path, length in zip(genome_paths, lengths, strict=True)
    ]
    logger.info(
        "Background references given by path: %s",
        ", ".join(f"{r['genome']} ({r['length']:,} bp)" for r in references),
    )
    return references


def add_position_source_options(parser):
    """Add the flags that let a command find binding positions without an index.

    Shared so `--genome` means the same thing everywhere: scan this FASTA for
    any primer that is not already in the HDF5 position files, instead of
    silently reporting zero coverage for it.
    """
    parser.add_argument(
        "--genome",
        nargs="+",
        metavar="FASTA",
        help="Target genome FASTA(s). Primers missing from the k-mer index are "
        "found by scanning these directly, so an externally-designed oligo set "
        "can be evaluated without a prior count-kmers run. Also lets -j be "
        "omitted entirely.",
    )
    parser.add_argument(
        "--scan-background",
        action="store_true",
        help="Also scan background genomes for missing primers. Off by default: "
        "background specificity is a frequency question the k-mer counts already "
        "answer, and scanning a host-sized genome holds it in memory.",
    )
    return parser


def set_size_shortfall_advice(num_found, target_size, method=None):
    """What to say when fewer primers came back than were asked for.

    This check compares two integers. It cannot see why they differ, and it
    used to assert one: "PARTIAL result: insufficient candidates", followed by
    four remedies all about enlarging the pool.

    At least one common cause is not that, and the advice points away from it.
    Stage 1 stops once coverage is satisfied, so a set-cover that reaches the
    coverage target with fewer primers than requested returns early -- the
    optimizer succeeding, reported as a partial failure. Loosening filters in
    response degrades a design that was not deficient. The same misdirection is
    on record in docs/validation/additive_specificity.md, where the advice was
    followed from a different root cause.

    So the shortfall is stated, the benign explanation is offered first, and
    the pool remedies are kept but demoted to what they are: possibilities.

    A second benign cause was added on 2026-09-14, when `num_primers` was
    settled as a REQUEST rather than a guarantee: dimer relaxation defaults
    off, so the greedy stops rather than admitting a pair above `max_dimer_bp`.
    On a pool that cannot supply enough mutually compatible primers that is the
    binding constraint, and none of the pool remedies below addresses it --
    raising `max_dimer_bp` or passing `--allow-dimer-relaxation` does, at a
    cost the caller should choose deliberately.
    """
    lines = [
        f"Found {num_found} primers but the target was {target_size}.",
        "num_primers is a request, not a guarantee. Two benign causes come "
        "before any deficiency in the pool.",
        "  - Stage 1 stops once the coverage target is met, so a set that "
        "covers the genome with fewer primers returns early. Check the "
        "reported coverage first.",
        "  - Selection stops rather than admitting a pair above max_dimer_bp. "
        "Check the reported dimer limit; --allow-dimer-relaxation trades that "
        "constraint for panel size.",
        "If coverage is also below target, the pool may genuinely be too small:",
        "  - Relaxing filter thresholds (max_bg_freq, max_gini)",
        "  - Widening k-mer range (min_k / max_k)",
        "  - Increasing candidate pool (max_primer)",
    ]
    if method:
        lines.append(f"  - Trying a different optimizer (current: {method})")
    return lines


def design_position_cache(prefixes, primers, genomes, circular=False):
    """A position cache that answers for every primer, or refuses.

    The position index holds the filtered shortlist. A primer a user brings is
    usually outside it, and the default cache read such a primer as binding
    nowhere: `analyze-coverage` reported the whole genome as one gap and
    `expand-primers` proposed a primer to fill it. With the genomes aligned to
    the prefixes the cache scans for what the index lacks (as `evaluate-set`
    does); without them it raises `MissingPositionsError` rather than answer
    zero.

    `circular` is one bool or one per prefix (`design_circular`). It decides
    whether a scan finds a site across the origin, so a circular target and a
    linear host each need their own; this passed none, and every scan was
    linear.
    """
    from neoswga.core.position_cache import PositionCache

    prefixes, genomes = list(prefixes), list(genomes or [])
    if not isinstance(circular, bool):
        circular = list(circular)
    if genomes and len(genomes) == len(prefixes):
        return PositionCache(
            prefixes, list(primers), genome_paths=genomes, circular=circular, on_missing="scan"
        )
    return PositionCache(prefixes, list(primers), circular=circular, on_missing="error")


def design_circular(parameter):
    """One geometry per prefix, aligned with `design_genomes`: targets then hosts.

    `fg_circular` defaults to True and `bg_circular` to False, as in
    `get_params`. None is read as the default rather than as False, which is
    how a circular target was once scanned as linear (see `get_params`).
    """
    fg = getattr(parameter, "fg_circular", None)
    bg = getattr(parameter, "bg_circular", None)
    fg = True if fg is None else bool(fg)
    bg = False if bg is None else bool(bg)
    return [fg] * len(getattr(parameter, "fg_prefixes", []) or []) + [bg] * len(
        getattr(parameter, "bg_prefixes", []) or []
    )


def design_genomes(parameter):
    """The run's foreground then background FASTAs, aligned with its prefixes."""
    return list(getattr(parameter, "fg_genomes", []) or []) + list(
        getattr(parameter, "bg_genomes", []) or []
    )


def resolve_seed(args):
    """The run's random seed: `--seed`, else params.json's `seed`, else None.

    `resolve_design_request` hashes the file's `seed` into the request, and
    `optimize` seeded from the flag alone until 2026-11-24, so a file declaring
    a seed recorded it in the request identity and ran unseeded.
    """
    flag = getattr(args, "seed", None)
    if flag is not None:
        return flag
    json_file = getattr(args, "json_file", None)
    if not json_file:
        return None
    try:
        with open(json_file) as handle:
            value = json.load(handle).get("seed")
    except (OSError, ValueError, AttributeError):
        return None
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, int):
        # Hashed into the request but unusable as a seed: refusing is the
        # alternative to recording a seed the run did not use.
        raise ValueError(f"params.json seed must be an integer, got {value!r}")
    return value


def manifest_seed(args, parameter):
    """The seed a step ran under, for its manifest entry: flag, then file."""
    try:
        seed = resolve_seed(args)
    except ValueError:
        seed = None
    return seed if seed is not None else getattr(parameter, "seed", None)


def positive_int(text):
    """argparse type: an integer of at least 1.

    `-n 0` read as "no flag" and `-n -3` reached the parameter module; the
    params-file path already refused a size below 1.
    """
    import argparse

    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"not an integer: {text!r}") from None
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be a positive integer, got {value}")
    return value
