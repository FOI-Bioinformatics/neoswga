import warnings, random, itertools; warnings.filterwarnings("ignore")
import logging; logging.disable(logging.CRITICAL)
from neoswga.core import thermodynamics as th
from neoswga.core.lazy_dimer import LazyDimerCompatibility
from neoswga.core import dimer_matrix
from neoswga.core.dimer import is_dimer_fast, is_dimer_thermodynamic, max_complementary_run
from neoswga.core.secondary_structure import StructurePrediction
from neoswga.core.reaction_conditions import ReactionConditions
# 1) 5-mer dG range at 30C (3' stability energy bins)
vals=[th.calculate_free_energy("".join(p),30.0) for p in itertools.product("ACGT",repeat=5)]
print("5-mer dG(30C) incl. init, 1M: min %.2f max %.2f; fraction in [-12,-8]: %.3f"%(min(vals),max(vals),sum(-12<=v<=-8 for v in vals)/len(vals)))
# 2) most stable run of length <=max_dimer_bp at 30C and 63C
for L in (3,4,5,6,7):
    m30=min(th.calculate_free_energy("".join(p),30.0) for p in itertools.product("ACGT",repeat=L))
    print(f"most negative dG of a {L}-bp run (calculate_free_energy) at 30C: {m30:.2f}")
# 3) lazy vs dense equivalence, mixed lengths
random.seed(7)
pool=["".join(random.choice("ACGT") for _ in range(random.randint(6,12))) for _ in range(600)]
pool=list(dict.fromkeys(pool))
for bp in (2,3,4,5,6,7):
    dm=dimer_matrix.build(pool,bp); lz=LazyDimerCompatibility(bp)
    bad=0
    for i in range(0,len(pool),3):
        for j in range(i+1,len(pool),7):
            a,b=pool[i],pool[j]
            if dm.dimerises(a,[b])!=lz.dimerises(a,[b]) or lz.dimerises(a,[b])!=(max_complementary_run(a,b)>bp): bad+=1
    print(f"max_dimer_bp={bp}: dense/lazy/run disagreements: {bad}")
# 4) hairpin search range for a 9-mer
sp=StructurePrediction(ReactionConditions(temp=30.0,polymerase="phi29"))
print("9-mer GCGTTTCGC hairpins found:",len(sp.predict_hairpin("GCGTTTCGC")), "; 10-mer GCGTTTTCGC:",len(sp.predict_hairpin("GCGTTTTCGC")))
# 5) symmetry rule in compute_free_energy_for_two_strings
from neoswga.core.utility import complement
for x in ["ACGT","ATTA","ACGCGT","ACGTTGCA"]:
    y=complement(x)
    a=th.compute_free_energy_for_two_strings(x,y)
    print(x,"selfcomp" if x==th.reverse_complement(x) else "not-selfcomp","dG=%.2f"%a, "sym applied:", complement(x)==y[::-1])
