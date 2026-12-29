import numpy as np
from neoswga.core.position_cache import PositionCache
class Stub(PositionCache):
    def __init__(self, d): self.d=d
    def get_positions(self, prefix, primer, strand="both"):
        return np.array(self.d[(primer,strand)], dtype=np.int64)
# Case A: forward sites spanning 200 kb, one reverse site at the end
d={("P","forward"):[0,100_000,200_000],("P","reverse"):[200_100]}
print("A", {k:v for k,v in Stub(d).compute_strand_alternation_stats("g",["P"],1_000_000).items() if 'gap' in k})
# Case B: divergent only: reverse at 1000 (extends left), forward at 2000 (extends right)
d={("P","forward"):[2000],("P","reverse"):[1000]}
print("B", {k:v for k,v in Stub(d).compute_strand_alternation_stats("g",["P"],1_000_000).items() if 'gap' in k})
