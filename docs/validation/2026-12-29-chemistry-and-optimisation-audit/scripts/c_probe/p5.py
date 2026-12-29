import random
from neoswga.core.reaction_conditions import ReactionConditions
random.seed(0)
seqs=["".join(random.choice("ACGT") for _ in range(k)) for k in (8,10,12) for _ in range(200)]
import numpy as np
base=ReactionConditions(temp=30)
for label,kw in [("dNTP 1.6 mM total",dict(dntp_conc=1.6)),("dNTP 4 mM total",dict(dntp_conc=4.0)),("NEB buffer: Na0 NH4 20, dNTP 4",dict(na_conc=0.0,nh4_conc=20.0,dntp_conc=4.0)),("primer 3.5uM/6",dict(primer_conc=3.5e-6/6))]:
    c=ReactionConditions(temp=30,**kw)
    d=np.array([c.calculate_effective_tm(s)-base.calculate_effective_tm(s) for s in seqs])
    print(f"{label:35s} mean dTm {d.mean():+.2f}  min {d.min():+.2f} max {d.max():+.2f}")
t=np.array([base.calculate_effective_tm(s) for s in seqs])
for k,sl in ((8,slice(0,200)),(10,slice(200,400)),(12,slice(400,600))):
    print(k,"default Tm range %.1f-%.1f, frac in [20,50]: %.2f"%(t[sl].min(),t[sl].max(),((t[sl]>=20)&(t[sl]<=50)).mean()))
c=ReactionConditions(temp=30,na_conc=0.0,nh4_conc=20.0,dntp_conc=4.0)
for k,sl in ((10,slice(200,400)),(12,slice(400,600))):
    a=np.array([(20<=base.calculate_effective_tm(s)<=50) for s in seqs[sl]]); b=np.array([(20<=c.calculate_effective_tm(s)<=50) for s in seqs[sl]])
    print(k,"pass default",a.mean(),"pass buffer",b.mean(),"changed",(a!=b).mean())
