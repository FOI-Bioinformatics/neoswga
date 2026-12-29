import warnings; warnings.filterwarnings("ignore")
from neoswga.core import thermodynamics as th
from neoswga.core.secondary_structure import check_heterodimer, check_homodimer, check_hairpins, StructurePrediction
from neoswga.core.reaction_conditions import ReactionConditions
c30=ReactionConditions(temp=30.0,polymerase="phi29")
def dg_true(s,T):  # perfect duplex, 1 M, NN incl init
    dh,ds=th.calculate_enthalpy_entropy(s); return dh-(T+273.15)*ds/1000
# perfect complement pair
for s in ["ACGTCAGTGA","GCTTAGCATC","ATTGCAGTCATG"]:
    r=check_heterodimer(s, th.reverse_complement(s), c30)
    print(s,"full duplex: predictor %.2f  NN(1M,30C) %.2f  binding_len %d"%(r["energy"],dg_true(s,30),r["binding_length"]))
# 4-bp complementary run embedded
a="AAAAGCGCAAAA"; b="TTTTGCGCTTTT"
r=check_heterodimer("ATTAGCGCATTA","TATTGCGCTATT",c30); print("4bp GCGC run pair: predictor %.2f, NN dG of GCGC duplex at 30C %.2f"%(r["energy"],dg_true("GCGC",30)))
# stack energy used in DP for one step
sp=StructurePrediction(c30)
dh,ds=th.calculate_enthalpy_entropy("GC"+"GC"); print("DP per-step 'stack' energy for GC step: %.2f (true single GC/CG stack at 30C: %.2f)"%(dh-303.15*ds/1000, -9.8-303.15*-24.4/1000))
# hairpin stem doubling
hp=check_hairpins("GCGAAAACGC",c30); 
print("hairpin GCG-AAAA-CGC best:",hp[0] if hp else None)
print("stem used = 'GCG'+'GCG' duplex dG at 30C %.2f ; 3bp stem 2 stacks only: %.2f"%(dg_true("GCGGCG",30), (-9.8-10.6)-303.15*(-24.4-27.2)/1000))
