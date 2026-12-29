from Bio.SeqUtils import MeltingTemp as mt
from neoswga.core import thermodynamics as th
for name in ("DNA_NN3","DNA_NN4"):
    t=getattr(mt,name); bad=[]
    for k,(dh,ds) in th.ENTHALPY_NN.items() and [(k,(th.ENTHALPY_NN[k],th.ENTROPY_NN[k])) for k in th.ENTHALPY_NN]:
        key=k if k in t else None
        if key is None:
            # rotate
            top,bot=k.split("/"); key=f"{bot[::-1]}/{top[::-1]}"
        bdh,bds=t[key]
        if abs(bdh-dh)>1e-9 or abs(bds-ds)>1e-9: bad.append((k,dh,ds,bdh,bds))
    print(name,"init",t.get("init"),"init_A/T",t.get("init_A/T"),"init_G/C",t.get("init_G/C"),"init_oneG/C",t.get("init_oneG/C"),"sym",t.get("sym"),"| stack mismatches vs code:",bad)
imm=mt.DNA_IMM1; bad=[]; n=0
T=310.15
for k,v in th.DELTA_G_MISMATCH.items():
    top,bot=k.split("/")
    wc = th.reverse_complement(top)[::-1]==bot
    if wc: continue
    key=k if k in imm else f"{bot[::-1]}/{top[::-1]}"
    if key not in imm: bad.append((k,"absent")); continue
    dh,ds=imm[key]; g=dh-T*ds/1000; n+=1
    if abs(g-v)>0.02: bad.append((k,v,round(g,2)))
print(f"DNA_IMM1 compared {n} mismatch doublets; |diff|>0.02 kcal/mol:",bad)
