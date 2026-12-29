import logging; logging.disable(logging.CRITICAL)
from neoswga.cli._common import load_preset_conditions, PRESET_NAMES
from neoswga.core.registry import views as v
from neoswga.core.registry.polymerases import POLYMERASES
for n in PRESET_NAMES:
    d=load_preset_conditions(n)
    p=d["polymerase"]; s=POLYMERASES[p]
    adds={k:d[k] for k in d if k not in("reaction_temp","polymerase","na_conc","mg_conc","ssb") and d[k]}
    print(f"{n:20s} {p:10s} T={d['reaction_temp']:5} opt={s.temp_optimal_range} k={s.primer_length_range} Mg={d['mg_conc']} Na={d['na_conc']} ssb={d['ssb']} {adds}")
