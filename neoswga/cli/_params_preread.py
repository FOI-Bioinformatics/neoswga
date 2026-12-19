"""Reading params.json before ``get_params()`` has run.

`neoswga.core.parameter` is a module of globals, populated lazily: `get_params()`
runs deep inside the step it belongs to, not when the command starts. Every
global therefore carries a module-level default until then -- `num_primers` is
6, `polymerase` is "phi29" -- and a command handler that reads one *before* that
point silently gets the default rather than what the user wrote.

That is not a hypothetical. It has now happened twice in `run_step4`, twenty
lines apart:

- `num_primers`: a params.json asking for 8 primers got 6, and the completion
  check then compared the 6 produced against the 8 it read later and advised
  relaxing the filters for a shortfall that did not exist.
- `polymerase`: a params.json asking for bst was optimized with phi29's presets,
  Tm window and coverage reach, changing which primers were selected.

Both are the same defect, and the fix is the same: read params.json here, and
prefer the module global only once `get_params()` has populated it -- at which
point it is authoritative, because it carries any adaptation applied on top of
the file (the GC-adaptive path can swap the enzyme, for instance).

These helpers deliberately never raise. `get_params()` and `param_validator`
report a malformed or invalid file far better than a pre-read can, and
pre-empting them with a partial failure names the wrong problem.

New entries belong here rather than in the command module, so the pattern stays
visible; `tests/test_cli_optimize_target_size.py` and
`tests/test_cli_optimize_polymerase.py` pin the two that exist.
"""

import logging
import os

logger = logging.getLogger(__name__)


def _preread(parameter, field):
    """Return ``(already_loaded, json_data)`` for a params.json lookup.

    `already_loaded` says whether `get_params()` has run. It is the load-bearing
    half: only then does a module global carry the user's value rather than its
    own default, and only then may a caller prefer the global over the file.
    """
    loaded = dict(getattr(parameter, "_json_data", None) or {})
    if loaded:
        return True, loaded

    json_file = getattr(parameter, "json_file", None)
    if json_file and os.path.isfile(json_file):
        from neoswga.core.parameter import read_args_from_json

        try:
            return False, read_args_from_json(json_file)
        except (OSError, ValueError) as exc:
            logger.debug(f"Could not pre-read {json_file} for {field}: {exc}")

    return False, {}


def target_size_from_params(parameter, default=6):
    """Resolve the requested set size from params.json, at optimize time.

    Reading the file here rather than waiting for `_json_data` keeps params.json
    authoritative for the set size, which is what a user editing it expects.
    `--num-primers` still wins; this is the no-flag path.
    """
    _, json_data = _preread(parameter, "num_primers")

    size = json_data.get("num_primers", json_data.get("target_set_size", default))
    if not isinstance(size, int) or isinstance(size, bool) or size < 1:
        logger.warning(
            f"Ignoring num_primers={size!r} from params.json: expected a "
            f"positive integer. Using {default}."
        )
        return default
    return size


def apply_polymerase_choice(parameter, args):
    """Honour `--polymerase` / `--preset` on a command that has already inited.

    `filter` runs `pipeline._initialize()` first, so `get_params` has already
    derived the Tm window, primer-length range and buffer from whatever
    params.json named. Setting the enzyme afterwards without re-deriving them
    filtered a bst design through phi29's 20-50 C window and 6-12 bp lengths.

    Anything the flags merged is the user's and must survive the retune;
    `get_params` could not see those, having run with its own args object.
    """
    from neoswga.cli._common import load_preset_conditions

    requested = getattr(args, "polymerase", None)
    if not requested and getattr(args, "preset", None):
        requested = load_preset_conditions(args.preset).get("polymerase")
    if not requested:
        return

    parameter.mark_user_set(
        parameter,
        [
            name
            for name in parameter.POLYMERASE_DERIVED_FIELDS
            if getattr(args, name, None) is not None
        ],
    )
    parameter.retune_for_polymerase(parameter, requested)


def settle_optimize_polymerase(parameter, args):
    """Apply `optimize --polymerase` to the whole step, or refuse it.

    The flag used to reach only the coverage reach and `--auto-size`, while
    step 4 built its reaction conditions -- the Tm model and the dimer screen
    at the reaction temperature -- from params.json. `--polymerase bst` on a
    phi29 params file scored coverage for one enzyme and screened for another.

    Applying it to step 4 alone cannot be made consistent: the candidate pool
    was filtered for an enzyme, and retuning to another moves the Tm window and
    the primer length range away from what `filter` used. So the flag is
    compared with the enzyme the pool was filtered for -- the recorded `filter`
    step, else the configured one. A different enzyme is refused, naming the
    route that works; the same enzyme is applied as `filter` applies it.

    No flag does nothing, and in particular initialises nothing.
    """
    from neoswga.core.registry.polymerases import resolve_polymerase_name

    flag = getattr(args, "polymerase", None)
    requested = resolve_polymerase_name(flag) if isinstance(flag, str) else None
    if requested is None:
        return

    from neoswga.core import pipeline as core_pipeline

    # `_initialize` takes no path; it reads this global, and an unset one
    # loads nothing (tests/test_params_reach_the_command.py).
    json_file = getattr(args, "json_file", None)
    if json_file:
        parameter.json_file = json_file
    core_pipeline._initialize()
    pool, source = _pool_polymerase(parameter)
    if pool is not None and requested != pool:
        from neoswga.core.exceptions import InvalidDesignRequest

        raise InvalidDesignRequest(
            "polymerase",
            f"--polymerase {requested} differs from {pool}, the enzyme the "
            f"candidate pool was filtered for ({source}). Step 4 cannot change "
            f"the enzyme on its own: the Tm window and primer lengths the pool "
            f'was selected under belong to {pool}. Set "polymerase": '
            f'"{requested}" in params.json and re-run from `neoswga filter`, '
            f"or drop the flag",
            value=requested,
        )
    apply_polymerase_choice(parameter, args)


def _pool_polymerase(parameter):
    """The enzyme the candidate pool was filtered for, and where that was read.

    The recorded `filter` step first: `filter --polymerase` and the GC-adaptive
    strategy both change the enzyme without changing params.json, and the
    manifest records what the step ran under. With no record, the configured
    enzyme, which is what `filter` would have used.
    """
    from neoswga.core.registry.polymerases import resolve_polymerase_name

    data_dir = getattr(parameter, "data_dir", None)
    if data_dir:
        from neoswga.core.run_manifest import read_effective_conditions

        recorded = read_effective_conditions(str(data_dir), step="filter") or {}
        enzyme = recorded.get("polymerase")
        resolved = resolve_polymerase_name(enzyme) if isinstance(enzyme, str) else None
        if resolved is not None:
            return resolved, "the recorded filter step"
    configured = getattr(parameter, "polymerase", None)
    resolved = resolve_polymerase_name(configured) if isinstance(configured, str) else None
    return resolved, "params.json"


def polymerase_from_params(parameter, default="phi29", args=None):
    """Resolve the polymerase for a command, at command time.

    Precedence: an explicit `--polymerase` flag, then -- once `get_params()` has
    run -- `parameter.polymerase`, because it carries any GC-adaptive adaptation
    applied on top of params.json, and before that params.json itself. An
    unknown name falls back to `default`.

    The flag has to be handled here rather than by the usual merge because
    `run_step4` is decorated `@params_command(merge=None)`: the subparser offered
    all six enzymes and nothing ever read the value.
    """
    from neoswga.core.registry.polymerases import resolve_polymerase_name

    already_loaded, json_data = _preread(parameter, "polymerase")

    flag = getattr(args, "polymerase", None) if args is not None else None
    if flag is not None:
        resolved = resolve_polymerase_name(flag) if isinstance(flag, str) else None
        if resolved is not None:
            return resolved
        logger.warning(
            f"Ignoring --polymerase {flag!r}: not a known enzyme. "
            f"Using the configured polymerase instead."
        )

    if already_loaded:
        adapted = resolve_polymerase_name(getattr(parameter, "polymerase", None))
        if adapted:
            return adapted

    raw = json_data.get("polymerase")
    if raw is None:
        return default

    resolved = resolve_polymerase_name(raw) if isinstance(raw, str) else None
    if resolved is None:
        if raw:
            logger.warning(
                f"Ignoring polymerase={raw!r} from params.json: not a known "
                f"enzyme. Using {default}."
            )
        return default
    return resolved


def optimization_method_from_params(parameter, default="hybrid", args=None):
    """Which optimizer to run: the flag, then params.json, then the default.

    Sits beside the other pre-read resolvers because it has the same problem
    they do: `run_step4` builds its argument list BEFORE `optimize_step4`
    triggers `get_params`, so reading the module global at that point sees the
    value from the previous run or nothing at all. `_preread` answers from the
    file when the globals are not yet populated.

    The flag's sentinel is load-bearing. `"hybrid"` is both the sensible default
    and a legitimate explicit choice, so `--optimization-method` defaults to
    None; comparing against a default of `"hybrid"` could not tell "the user
    typed hybrid", which must beat a configured `dominating-set`, from "the user
    said nothing", which must not.
    """
    chosen = getattr(args, "optimization_method", None) if args is not None else None
    if chosen:
        return chosen

    loaded, json_data = _preread(parameter, "optimization_method")
    if loaded:
        configured = getattr(parameter, "optimization_method", None)
        if configured:
            return configured
    configured = json_data.get("optimization_method")
    return configured or default
