import json, random
from neoswga.core import reaction_conditions as rc
random.seed(1)
for gc in (0.25,0.5,0.7):
    seq="".join(random.choices("GC",k=int(1000*gc))+random.choices("AT",k=1000-int(1000*gc)))
    r=rc.recommend_conditions(seq)
    print(gc, r["mg_conc"], r["polymerase"], r["temperature"], r["max_primer_length"])
try:
    json.dumps(r)
except TypeError as e: print("json.dump fails:", e)
