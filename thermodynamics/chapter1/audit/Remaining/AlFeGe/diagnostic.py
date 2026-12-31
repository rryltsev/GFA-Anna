"""Sensitivity only. No Gibbs assessment or phase equilibria for Fe-Ge."""
from itertools import product
from statistics import mean
from check import read, save, OUT

# Kanibolotsky et al., 2003, DOI 10.1023/A:1022816229045.
# Table 1. Entries as transcribed under headers -H_Fe, -H_Ge, -H.
# Preserve the ambiguous sign of the Ge column separately.
OBS = [(19.3,0.,0.), (20.1,.08,1.9), (23.2,.6,4.1), (26.2,1.6,6.7),
       (27.6,2.3,9.6), (26.4,1.3,12.6), (22.5,-3.7,15.)]

def f(x):
    return -19.31 - 12.98*x - 97.81*x*x  # Eq. (9), x = x_Fe

def verify():
    rows=[]
    for i,(fe,ge,h) in enumerate(OBS):
        x=i/10
        integral=x*(1-x)*f(x)
        slope=(1-2*x)*f(x)+x*(1-x)*(-12.98-195.62*x)
        pfe=integral+(1-x)*slope
        pge=integral-x*slope
        assert abs(integral+h)<.05 and abs(pfe+fe)<.05
        assert abs(pge-ge)<(.005 if i==1 else .05)
        assert abs(pfe-(1-x)**2*(-19.31-25.96*x-293.42*x*x))<.002
        rows.append(dict(x_Fe=x,table_minus_H=h,eq9_H=round(integral,7),
                         table_minus_H_Fe=fe,eq9_H_Fe=round(pfe,7),
                         table_Ge_as_printed=ge,eq9_H_Ge=round(pge,7),
                         H_from_literal_headers=round(-x*fe-(1-x)*ge,5),
                         H_if_Ge_is_signed=round(-x*fe+(1-x)*ge,5)))
    save(OUT/'FeGe_check.csv',rows)

def main():
    verify()
    inp=read(OUT/'archive17.csv')
    pairs={'AL-FE':{},'AL-GE':{}}
    for r in read(OUT/'pair_terms.csv'):
        pairs[r['pair']].setdefault(r['origin'],{})[r['id']]=float(r['H_pair_kJ_mol'])
    scores=[]
    for p,q in product(sorted(pairs['AL-FE']), sorted(pairs['AL-GE'])):
        points=[]
        for r in inp:
            k=r['id']
            y,z=float(r['x_Fe']),float(r['x_Ge'])
            x=(1+y-z)/2
            assert 0<=x<=.6
            comp=y*z*f(x)
            d=y-z
            assert abs(comp-y*z*(-50.2525-55.395*d-24.4525*d*d))<1e-10
            h=pairs['AL-FE'][p][k]+pairs['AL-GE'][q][k]+comp
            exp=float(r['H_C53'])
            points.append(dict(id=k,T_K=1740,model='hybrid_H_only',x_Fe_effective=round(x,6),
                               H_AlFe=pairs['AL-FE'][p][k], H_AlGe=pairs['AL-GE'][q][k],
                               H_FeGe_eq9=round(comp,9),H_hybrid=round(h,9),
                               reference=exp,error=round(h-exp,9)))
        base=(p,q)==('18Zie','06Isl')
        if base: save(OUT/'diagnostic17.csv',points)
        e=[a['error'] for a in points]
        scores.append(dict(AlFe=p,AlGe=q,FeGe='eq9_H_only',example=int(base),n=len(e),
                           MAE=round(mean(map(abs,e)),8),bias=round(mean(e),8)))
    assert len(scores)==18 and sum(a['example'] for a in scores)==1
    save(OUT/'diagnostic_scores.csv',scores)
    print([a for a in scores if a['example']],min(a['MAE'] for a in scores),
          max(a['MAE'] for a in scores))

if __name__=='__main__':
    main()
