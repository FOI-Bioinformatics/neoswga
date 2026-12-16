"""`max_sets` defaults to the one set every consumer reads.

`export`, `interpret` and `report` read set 0 by default. On one measured
design, five sets took 82.3 s against 22.9 s for one, with set 0 identical, so
the default asks for one and a larger value is an explicit request that still
works.
"""

import json
import pathlib

from neoswga.core import parameter, parameter_config
from neoswga.core.design_request import resolve_design_request

SCHEMA = pathlib.Path(parameter.__file__).parent / "schema" / "params.schema.json"


def _params(**extra):
    params = {
        "fg_prefixes": ["target"],
        "fg_genomes": ["target.fna"],
        "polymerase": "phi29",
        "reaction_temp": 30.0,
        "min_k": 8,
        "max_k": 12,
        "num_primers": 12,
    }
    params.update(extra)
    return params


def _schema_default():
    return json.loads(SCHEMA.read_text())["properties"]["max_sets"]["default"]


def test_the_default_asks_for_one_set():
    assert parameter_config.PipelineParameters().max_sets == 1
    assert _schema_default() == 1


def test_params_json_still_wins():
    # Request value only; that alternatives are still produced is covered by
    # tests/test_alternative_primer_sets.py.
    assert resolve_design_request(_params(max_sets=5)).max_sets == 5


def test_every_reader_agrees_on_the_default():
    assert {
        parameter_config.PipelineParameters().max_sets,
        resolve_design_request(_params()).max_sets,
        _schema_default(),
    } == {1}


def test_parameter_module_default_is_one(tmp_path, monkeypatch):
    class _Args:
        def __getattr__(self, name):
            return None

    (tmp_path / "fg.fna").write_text(">fg\n" + "ACGT" * 50 + "\n")
    params_file = tmp_path / "params.json"
    params_file.write_text(
        json.dumps({"fg_genomes": ["fg.fna"], "fg_prefixes": ["fg"], "data_dir": "./"})
    )
    monkeypatch.chdir(tmp_path)
    args = _Args()
    args.json_file = str(params_file)
    assert parameter.get_params(args)["max_sets"] == 1
