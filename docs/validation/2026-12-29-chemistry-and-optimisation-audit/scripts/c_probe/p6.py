import warnings, random; warnings.filterwarnings("ignore")
from neoswga.core.reaction_conditions import ReactionConditions
from neoswga.core.mechanistic_model import MechanisticModel
from neoswga.core.condition_sweep import DEFAULT_TEMPERATURES, DEFAULT_DMSO
random.seed(3)
for k in (8,10,12):
    prim=["".join(random.choice("ACGT") for _ in range(k)) for _ in range(12)]
    print("k=",k)
    for T in DEFAULT_TEMPERATURES:
        row=[]
        for d in DEFAULT_DMSO:
            try: c=ReactionConditions(temp=T,polymerase="phi29",dmso_percent=d)
            except ValueError: row.append("  -   "); continue
            m=MechanisticModel(c)
            a=sum(m.calculate_effects(p,0.5).predicted_amplification_factor for p in prim)/len(prim)
            row.append("%.4f"%a)
        print("  T=%4.0f"%T, " ".join(row))
