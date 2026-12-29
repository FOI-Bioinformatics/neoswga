from neoswga.core.primer_attributes import get_gini_from_txt_for_one_k
from neoswga.core.thermodynamics import reverse_complement as rc
p="ACGTTGCAAC"; q="AACCGGTTAG"
cache={("g",p):[100,200,300],("g",rc(p)):[], ("g",q):[100,200,300], ("g",rc(q)):[150,250,350]}
for circ in (False, True):
    print("circular",circ, get_gini_from_txt_for_one_k([p,q],"g",None,1_000_000,circ,cache,min_sites=3))
