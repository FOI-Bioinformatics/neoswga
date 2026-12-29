import warnings; warnings.filterwarnings("ignore")
from neoswga.core.reaction_conditions import ReactionConditions
from neoswga.core.additives import AdditiveConcentrations
from neoswga.core.mechanistic_model import MechanisticModel
s="GCGATGCGTCGC"; gc=sum(x in"GC" for x in s)/len(s); L=len(s)
cases=[dict(dmso_percent=5),dict(betaine_m=1.0),dict(betaine_m=1.0,tmac_m=0.05),dict(urea_m=1.0),dict(propanediol_m=1.0),dict(trehalose_m=0.5)]
print("gc",gc)
for kw in cases:
    rc=ReactionConditions(temp=30,**kw)
    a=AdditiveConcentrations(**kw)
    out=[rc.calculate_tm_correction(gc,L,True), rc.calculate_tm_correction(gc,L,False), a.calculate_tm_correction(gc,L), MechanisticModel(rc)._calculate_tm_correction(gc,L)]
    print(kw, ["%.3f"%x for x in out])
for T,p in ((30,"phi29"),(42,"equiphi29"),(63,"bst")):
    rc=ReactionConditions(temp=T,polymerase=p,dmso_percent=1.0); print(T, "%.4f C per %% DMSO"%rc.calculate_tm_correction(0.5,12))
