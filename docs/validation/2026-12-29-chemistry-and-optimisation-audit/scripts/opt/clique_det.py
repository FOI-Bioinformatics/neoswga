import random, hashlib
from neoswga.core.clique_optimizer import build_compatibility_graph, enumerate_dimer_free_sets
rng = random.Random(7)
pool = sorted({"".join(rng.choice("ACGT") for _ in range(10)) for _ in range(80)})
G = build_compatibility_graph(pool, max_dimer_bp=3, max_self_dimer_bp=4)
sets = enumerate_dimer_free_sets(G, 6, max_cliques=500)
print(len(sets), hashlib.md5(repr([sorted(s) for s in sets]).encode()).hexdigest()[:10],
      hashlib.md5(repr(sorted(sorted(s) for s in sets)).encode()).hexdigest()[:10])
