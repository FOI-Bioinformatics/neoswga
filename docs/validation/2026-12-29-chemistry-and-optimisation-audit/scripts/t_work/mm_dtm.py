import warnings, random, statistics as st; warnings.filterwarnings("ignore")
from neoswga.core import thermodynamics as th
from neoswga.core.mismatch_sites import _read
from neoswga.core.mismatch_model import mismatch_delta_tm
from neoswga.core.occupancy import site_occupancy
from neoswga.core.reaction_conditions import ReactionConditions
c=ReactionConditions(temp=30.0,polymerase="phi29")
random.seed(3)
for L in (8,10,12):
    shifts=[];th4=[];thnn=[];th0=[]
    for _ in range(300):
        p="".join(random.choice("ACGT") for _ in range(L))
        dh,_=th.calculate_enthalpy_entropy(p); tm=c.calculate_effective_tm(p)
        for i in range(1,L-1):
            for b in "ACGT":
                if b==p[i]: continue
                nb=p[:i]+b+p[i+1:]
                r=_read(p,nb)
                s=mismatch_delta_tm(p,r,dh_kcal=dh,tm=tm,uniform_penalty=4.0)
                shifts.append(s)
                th0.append(site_occupancy(dh,tm,30.0)); th4.append(site_occupancy(dh,tm-4,30.0)); thnn.append(site_occupancy(dh,tm+s,30.0))
    q=sorted(shifts)
    print(f"L={L}: internal 1-mm dTm (code NN path) median {st.median(q):.1f} C, 10-90% [{q[len(q)//10]:.1f}, {q[9*len(q)//10]:.1f}]; mean occupancy at 30C: perfect {st.mean(th0):.3f}, uniform-4C {st.mean(th4):.3f}, NN-shift {st.mean(thnn):.3f}")
