import math, warnings
warnings.filterwarnings("ignore")
from Bio.SeqUtils import MeltingTemp as mt
from neoswga.core import thermodynamics as th
from neoswga.core.melting_temp import temp as melt_temp
from neoswga.core.reaction_conditions import ReactionConditions

R=1.987
# independent SantaLucia & Hicks 2004 implementation
NN={"AA":(-7.9,-22.2),"TT":(-7.9,-22.2),"AT":(-7.2,-20.4),"TA":(-7.2,-21.3),
"CA":(-8.5,-22.7),"TG":(-8.5,-22.7),"GT":(-8.4,-22.4),"AC":(-8.4,-22.4),
"CT":(-7.8,-21.0),"AG":(-7.8,-21.0),"GA":(-8.2,-22.2),"TC":(-8.2,-22.2),
"CG":(-10.6,-27.2),"GC":(-9.8,-24.4),"GG":(-8.0,-19.9),"CC":(-8.0,-19.9)}
def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
def hs(s):
    dh,ds=0.2,-5.7
    for i in range(len(s)-1):
        a,b=NN[s[i:i+2]]; dh+=a; ds+=b
    for e in (s[0],s[-1]):
        if e in "AT": dh+=2.2; ds+=6.9
    if s==rc(s): ds-=1.4
    return dh,ds
def tm1M(s,C,x):
    dh,ds=hs(s); return dh*1000/(ds+R*math.log(C/x))-273.15
def owc2008(s,tm_1M_C,mon_M,mg_M):
    # Owczarzy 2008 eq 16 with ratio rule (my own implementation)
    T=tm_1M_C+273.15; L=len(s); f=sum(c in "GC" for c in s)/L
    if mg_M<=0: R_=0
    else: R_=math.sqrt(mg_M)/mon_M if mon_M>0 else 1e9
    if R_<0.22:
        ln=math.log(mon_M)
        inv=1/T+((4.29*f-3.95)*ln+0.94*ln**2)*1e-5
    else:
        a,b,c,d,e,f_,g=3.92,-0.911,6.26,1.42,-48.2,52.5,8.31
        if R_<6:
            ln=math.log(mon_M)
            a=3.92*(0.843-0.352*math.sqrt(mon_M)*ln)
            d=1.42*(1.279-4.03e-3*ln-8.03e-3*ln**2)
            g=8.31*(0.486-0.258*ln+5.25e-3*ln**3)
        lm=math.log(mg_M)
        inv=1/T+(a+b*lm+f*(c+d*lm)+1/(2*(L-1))*(e+f_*lm+g*lm**2))*1e-5
    return 1/inv-273.15

seqs=["ATCGATGC","GACTTCAG","AATGCTAG","ACGTCAGTGA","ATTCGGACTA","GCTTAGCATC","ACTGATCGTACG","ATTGCAGTCATG","GACCTAGTTAGC","ACGTACGT"]
rcnd=ReactionConditions(temp=30.0, polymerase="phi29")
print("conditions: na=%s mg=%s nh4=%s dntp=%s primer=%s"%(rcnd.na_conc,rcnd.mg_conc,rcnd.nh4_conc,rcnd.dntp_conc,rcnd.primer_conc))
C=0.5e-6
print(f"{'seq':14s} {'pal':3s} {'dH':>6s} {'dS':>7s} | {'code1M':>6s} {'ind1M(x=2)':>9s} | {'code_eff':>8s} {'code_add':>8s} {'bio_s7':>7s} {'ind_o08':>7s} {'ind_o08_x1':>9s} {'melt_shim':>9s}")
for s in seqs:
    dh,ds=th.calculate_enthalpy_entropy(s); dhi,dsi=hs(s)
    assert abs(dh-dhi)<1e-9 and abs(ds-dsi)<1e-9,(s,dh,dhi,ds,dsi)
    pal = s==rc(s)
    code1M=th.calculate_tm_basic(s,C)
    ind1M=tm1M(s,C,2 if not pal else 1)
    eff=rcnd.calculate_effective_tm(s)
    add=th.calculate_tm_with_salt(s,50,10,C,method="additive")
    bio=mt.Tm_NN(s,nn_table=mt.DNA_NN4,dnac1=C*1e9,dnac2=C*1e9,Na=50,Mg=10,dNTPs=0,saltcorr=7) if True else 0
    o08=owc2008(s,ind1M,0.05,0.010)
    o08x1=owc2008(s,tm1M(s,C,1),0.05,0.010)
    print(f"{s:14s} {str(pal)[0]:3s} {dh:6.1f} {ds:7.1f} | {code1M:6.2f} {ind1M:9.2f} | {eff:8.2f} {add:8.2f} {bio:7.2f} {o08:7.2f} {o08x1:9.2f} {melt_temp(s):9.2f}")
