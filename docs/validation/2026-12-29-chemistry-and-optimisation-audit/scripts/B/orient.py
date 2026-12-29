import random, collections
from neoswga.core import filter as F
from neoswga.core.thermodynamics import reverse_complement as rc
random.seed(1)
def orient_rules(p):
    # orientation-dependent rules only: GC clamp window and last-3 rule
    if F._fails_gc_clamp(p): return False
    if F._count_gc(p[-3:]) > F.MAX_GC_AT_3PRIME_END: return False
    return True
for k in (8,10,12):
    n=0; canon_fail_rc_pass=0; canon_pass_rc_fail=0; both_pass=0; last=collections.Counter()
    seen=set()
    while n<20000:
        s=''.join(random.choice('ACGT') for _ in range(k))
        c=min(s, rc(s))
        if c==rc(c): continue
        n+=1
        last[c[-1]]+=1
        a=orient_rules(c); b=orient_rules(rc(c))
        if a and b: both_pass+=1
        elif (not a) and b: canon_fail_rc_pass+=1
        elif a and not b: canon_pass_rc_fail+=1
    print(k, "n",n,"both pass",both_pass,"canon fails/rc passes",canon_fail_rc_pass,"canon passes/rc fails",canon_pass_rc_fail, "3' base of canonical", dict(last))
