import warnings; warnings.filterwarnings("ignore")
from neoswga.core.reaction_conditions import ReactionConditions
from neoswga.core.mechanistic_model import MechanisticModel
gc_primer="GCGCGGCCGCGC"; mid="ATGCATGCATGC"
for label,kw in [("none",{}),("betaine1",dict(betaine_m=1.0)),("bet1+dmso5",dict(betaine_m=1.0,dmso_percent=5)),("prop1",dict(propanediol_m=1.0)),("ssb",dict(ssb=True)),("peg5",dict(peg_percent=5))]:
    c=ReactionConditions(temp=30,polymerase="phi29",**kw)
    m=MechanisticModel(c)
    for p in (gc_primer,mid):
        e=m.calculate_effects(p,0.6)
        print(label,p,"rc_corr=%.3f"%c.calculate_tm_correction(sum(x in'GC' for x in p)/len(p),len(p)),"mm_corr=%.3f"%e.tm_correction,"eff_tm=%.2f"%e.effective_tm,"kon=%.3f"%e.kon_factor,"bind=%.3f"%e.effective_binding_rate,"amp=%.3f"%e.predicted_amplification_factor)
