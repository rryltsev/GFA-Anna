"""Check analytic H against pycalphad and solve phase equilibria with all 19 phases."""
from calculate import EL, ROOT, OUT, read, write, parts
import numpy as np
import pycalphad as pc
from pycalphad import variables as v
from collections import Counter, defaultdict
from functools import lru_cache

P=101325.
source='\n'.join((ROOT/'input'/file).read_text(encoding='utf-8-sig')
                 for file in ['author_liquid.tdb','solids.tdb'])
db=pc.Database(source)
# Sensitivity only. Change two signs from the preprint, not the entire phase model.
assert source.count(' -39500;')==source.count(' +.259*T;')==1
variant=pc.Database(source.replace(' -39500;', ' +39500;').replace(' +.259*T;', ' -.259*T;'))
assert len(db.phases)==19
comps=['AU','GA','IN','VA']
model=pc.Model(db,comps,'LIQUID')
assert [str(y.species) for y in model.site_fractions]==comps[:3]
def rows():
    for name in ('published120.csv','cross_section.csv'):
        f=OUT/name
        if not f.exists():
            assert name=='cross_section.csv' and not (ROOT/'input'/name).exists()
            continue
        for r in read(f):
            yield r['id'],'table3' if name=='published120.csv' else 'table4',int(r['T_K']),tuple(float(r['x_'+e]) for e in EL)
    for r in read(OUT/'archive20.csv'):
        yield r['id'],'archive',int(r['T_K']),tuple(float(r['x_'+e]) for e in EL)
        yield r['id'],'cell800',int(r['T_K']),tuple(int(r['N_'+e])/800 for e in EL)

@lru_cache(None)
def solve(T,x,sensitivity=False):
    q={v.P:P,v.T:T,v.N:1.,v.X('AU'):x[0],v.X('GA'):x[1]}
    e=pc.equilibrium(variant if sensitivity else db,comps,sorted(db.phases),q)
    ids=e.Phase.values.ravel()
    vals=e.NP.values.ravel()
    assert np.isfinite(e.GM.values).all()
    active=[(name,float(a)) for name,a in zip(ids,vals) if name and a>1e-9]
    assert active and abs(sum(k[1] for k in active)-1)<1.e-7
    amounts=np.nan_to_num(vals)
    X=np.nan_to_num(e.X.values.reshape(-1,3))
    assert list(e.component.values)==comps[:3]
    mx=float(np.max(np.abs(amounts@X-np.asarray(x))))
    assert mx<1e-6
    return dict(phases='+'.join(k[0] for k in active),liquid_fraction=sum(n for name,n in active if name=='LIQUID'),
                max_composition_error=mx,G_equilibrium_J_mol=float(e.GM.values.item()))

def main():
    data=list(rows());res=[]
    for T in sorted({r[2] for r in data}):
        sel=[r for r in data if r[2]==T]
        # Add controls away from symmetric sections to catch odd-order sign errors.
        ctr=[('ctrl'+str(i),'test',T,x) for i,x in
             enumerate([(.2,.3,.5),(.61,.31,.08),(.15,.77,.08),(.1,.9,0),(.6,0,.4),(0,.3,.7)])]
        q=np.array([r[3] for r in sel+ctr])
        hm=pc.calculate(db,comps,'LIQUID',T=T,P=P,output='HM_MIX',points=q).HM_MIX.values.ravel()
        gm=pc.calculate(db,comps,'LIQUID',T=T,P=P,output='GM',points=q).GM.values.ravel()
        assert len(hm)==len(q)==len(gm)
        for (sid,src,t,x),h,g in zip(sel+ctr,hm,gm):
            value=sum(parts(x,T)[:2])
            assert abs(h/1000-value)<1.e-7,(x,T,h/1000,value)
            row=dict(id=sid,grid=src,T_K=T,x_Au=x[0],x_Ga=x[1],x_In=x[2],H_TDB=h/1000,
                     error_kJ_mol=h/1000-value,version=pc.__version__,pressure_Pa=int(P))
            if src!='test':
                eq=solve(T,x)
                gap=float(g)-eq['G_equilibrium_J_mol']
                if eq['phases']=='LIQUID':assert abs(gap)<0.005,(sid,x,gap)
                alt=solve(T,x,True)
                row.update(**eq,G_liquid_minus_eq_J_mol=gap,phases_two_signs=alt['phases'],
                           liquid_fraction_two_signs=alt['liquid_fraction'])
            res.append(row)
        print(T,Counter(r.get('phases') for r in res if r['T_K']==T),flush=True)
    write('phase_check.csv',res)
    print('Max |delta H| (kJ/mol):',max(abs(r['error_kJ_mol']) for r in res))
    print('Unique equilibria per variant:',solve.cache_info().misses//2)
if __name__=='__main__':main()
