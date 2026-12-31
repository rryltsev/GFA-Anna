"""Diagnostic replay of Yadav et al. 2015 eqs. 5-6 at xTl=xNa=0.5. No parameter fitted."""
from pathlib import Path
from math import log
import csv
T0=673.0
R=8.314
K0=0.0347
# J/mol and J/mol/K. w12, w13, w23 (1=Tl, 2=Na, 3=TlNa).
SLOPES=(8.,13.67,7.)
INPUTS={'Yadav2015':tuple(R*T0*w for w in (-1.68,-2.31,-.986)),
        'Yadav2017_table1':(-9400.14,-12925.20,-5516.99)}

def equilibrium(T,base,heat):
    # Local continuation giving exactly RT^2 dlnK/dT=heat at T0.
    lk=log(K0)+heat/R*(1/T0-1/T)
    u,v,w=[p+s*(T-T0)for p,s in zip(base,SLOPES)]
    # q is the fraction of associated species, not the number per mole of atoms.
    def evalq(q):
        a=(1-q)/2
        F=R*T*(2*a*log(a)+q*(log(q)+lk))+u*a*a+(v+w)*a*q
        dF=R*T*(log(q/a)+lk)-u*a+(v+w)*(a-q/2)
        return F/(1+q),(1+q)*dF-F
    # derivative numerator increases since F'' > 0
    assert R*T*4+u/2-(v+w)>0
    lo=0.;hi=1.
    for _ in range(64):
        q=(lo+hi)/2
        if evalq(q)[1]>0:hi=q
        else:lo=q
    g,res=evalq(q)
    assert abs(res)<1.e-8
    a=(1-q)/2
    h=(a*a*(u-T*SLOPES[0])+a*q*(v+w-T*(SLOPES[1]+SLOPES[2]))-q*heat)/(1+q)
    return g,h,q

def main():
    if not __debug__:raise RuntimeError()
    data=[]
    for source,base in INPUTS.items():
        for heat in (16000.,20500.,25000.):
            g,h,q=equilibrium(T0,base,heat)
            dt=.01
            dg=(equilibrium(T0+dt,base,heat)[0]-equilibrium(T0-dt,base,heat)[0])/(2*dt)
            check=g-T0*dg-h
            assert abs(check)<1.e-4
            data.append(dict(id=419,status='RAS_diagnostic_only',source=source,T_K=T0,x_Tl=.5,
                             RT2_dlnk_dT_J_mol=heat,q_TlNa=q,n_TlNa_per_mol_atoms=q/(1+q),
                             G_kJ_mol=g/1000,H_kJ_mol=h/1000,G_RT=g/(R*T0),H_RT=h/(R*T0),
                             G_RT_2015_reported=-2.1569,H_RT_2015_reported=-1.9975,
                             H_minus_reported_kJ_mol=(h+1.9975*R*T0)/1000,check_J_mol=check))
    with Path(__file__).with_suffix('.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator='\n')
        w.writeheader()
        for r in data:w.writerow({k:format(v,'.10g')if isinstance(v,float)else v for k,v in r.items()})
if __name__=='__main__':main()
