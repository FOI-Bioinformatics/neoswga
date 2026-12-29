import warnings, random; warnings.filterwarnings("ignore")
import logging; logging.disable(logging.CRITICAL)
from neoswga.core import thermodynamics as th
from neoswga.core.secondary_structure import check_homodimer, check_hairpins
from neoswga.core.reaction_conditions import ReactionConditions
from neoswga.core.dimer import max_complementary_run
random.seed(1)
c=ReactionConditions(temp=42.0,polymerase="equiphi29")
T=42+273.15
def stack_dg(s):  # stacks only at T, no init
    tot=0
    for i in range(len(s)-1):
        dh,ds=th.ENTHALPY_NN[s[i:i+2]+"/"+th.reverse_complement(s[i:i+2])[::-1]] if False else (None,None)
    return tot
def nn_stack_sum(s):
    dh=ds=0
    for i in range(len(s)-1):
        top=s[i:i+2]; bot=th.reverse_complement(top)[::-1]
        k=f"{top}/{bot}"
        dh+=th.ENTHALPY_NN[k]; ds+=th.ENTROPY_NN[k]
    return dh-T*ds/1000
DNA_LOOP={3:3.5,4:3.5,5:3.3,6:4.0,7:4.2,8:4.3}  # SantaLucia & Hicks 2004 Table 4, from memory
n=400; hp_code=hd_code=hp_alt=0; both=0
for _ in range(n):
    L=random.choice([12,13,14,15])
    s="".join(random.choice("ACGT") for _ in range(L))
    hps=check_hairpins(s,c); hpdg=min([h["energy"] for h in hps],default=0)
    hd=check_homodimer(s,c)["energy"]
    if hpdg < -3.0: hp_code+=1
    if hd < -10.0: hd_code+=1
    # alternative hairpin: perfect stems only, stacks only + DNA loop
    alt=0
    for h in hps:
        st=s[h["position"]:h["position"]+h["stem_length"]]
        st3=s[h["position"]+h["stem_length"]+h["loop_size"]:h["position"]+2*h["stem_length"]+h["loop_size"]]
        if th.reverse_complement(st3)==st:
            alt=min(alt,nn_stack_sum(st)+DNA_LOOP[h["loop_size"]])
    if alt < -3.0: hp_alt+=1
print(f"{n} random 12-15mers at 42C: code hairpin<-3: {hp_code}, homodimer<-10: {hd_code}; perfect-stem stacks+DNA loop hairpin<-3: {hp_alt}")
