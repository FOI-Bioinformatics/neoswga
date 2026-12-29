import warnings, random, math; warnings.filterwarnings("ignore")
import importlib.util, sys
spec=importlib.util.spec_from_file_location("tc","tm_compare.py")
src=open("tm_compare.py").read().split("seqs=[")[0]
ns={}; exec(src,ns)
from neoswga.core.reaction_conditions import ReactionConditions
rc=ReactionConditions(temp=30.0,polymerase="phi29")
random.seed(11)
C=0.5e-6
for L in (6,8,10,12):
    n=4000; code_in=o_in=o1_in=flip=flip1=0; diffs=[]
    for _ in range(n):
        s="".join(random.choice("ACGT") for _ in range(L))
        if s==ns["rc"](s): continue
        t=rc.calculate_effective_tm(s)
        o=ns["owc2008"](s,ns["tm1M"](s,C,2),0.05,0.010)
        o1=ns["owc2008"](s,ns["tm1M"](s,C,1),0.05,0.010)
        a=20<=t<=50; b=20<=o<=50; b1=20<=o1<=50
        code_in+=a; o_in+=b; o1_in+=b1; flip+=(a!=b); flip1+=(a!=b1); diffs.append(o-t)
    diffs.sort()
    print(f"k={L}: in [20,50]: code {code_in/n:.3f}, Owczarzy08(CT/4) {o_in/n:.3f}, Owczarzy08(primer excess) {o1_in/n:.3f}; gate verdict differs {flip/n:.3f} / {flip1/n:.3f}; Owc08-code median {diffs[len(diffs)//2]:.2f} C")
