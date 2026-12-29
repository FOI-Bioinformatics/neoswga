import math
from neoswga.core.thermodynamics import calculate_enthalpy_entropy, calculate_tm_basic, R
from neoswga.core.occupancy import site_occupancy
C=0.5e-6
for p in ["ACGTTGCAAC","GATCCAGTTGCA","ATTGCAGTCA"]:
    dh,ds=calculate_enthalpy_entropy(p); tm=calculate_tm_basic(p,C)
    for T in (tm-8, tm, tm+4, 30.0):
        Tk=T+273.15
        KC=math.exp(-(dh*1000-Tk*ds)/(R*Tk))*C
        exact=KC/(1+KC)
        print(p, f"Tm={tm:.1f} T={T:.1f} code={site_occupancy(dh,tm,T):.3f} primer-excess exact={exact:.3f}")
