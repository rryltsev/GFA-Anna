"""Independent pycalphad check of Hmix and binary-extrapolated phase screen."""
from collections import Counter
from pathlib import Path
import csv,re,math
import numpy as np
import pycalphad as pc
from pycalphad import variables as v
from merge import BASE,OUT,main

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
P=101325.
def run(extra=False):
    if not __debug__:raise RuntimeError()
    pts=read(OUT/('section85.csv' if extra else 'observations.csv'))
    old={i['code']:i for i in read(BASE.parents[1]/'ChapterComparison/results/archive427.csv')}
    result=[]
    for sys in main:
        if extra and sys!='Y-Ga-Ge':continue
        db=pc.Database((OUT/(sys+'.tdb')).read_text('ascii'))
        el=sorted(sys.split('-'))
        comps=[v.upper() for v in el]+['VA']
        model=pc.Model(db,comps,'LIQUID')
        assert [str(v.species) for v in model.site_fractions]==comps[:-1]
        phases=sorted(db.phases)
        states=[r for r in pts if r['system']==sys]
        T=int(states[0]['T_K'])
        grids=[]
        for s in states:
            assert T==int(s['T_K'])
            x=dict(zip(*[iter(s['x'].split())]*2))
            if extra:
                grids.append((s['id'],'exp',np.array([float(x[k]) for k in el])))
                continue
            a=dict(re.findall(r'([A-Z][a-z]?)([\d.]+)',s['form_A']))
            c=dict(i.split('=')for i in old[s['id']]['counts'].split())
            for grid,y in [('exp',x),('archive',a),('cell',c)]:
                xx=np.array([float(y[k]) for k in el]); xx/=xx.sum()
                grids.append((s['id'],grid,xx))
        points=np.array([x for i,g,x in grids])
        kwargs=dict(T=T,P=P,points=points)
        def calc(prop):return pc.calculate(db,comps,'LIQUID',output=prop,**kwargs)[prop].values.ravel()
        h=calc('HM_MIX');g=calc('GM')
        assert np.isfinite(h).all() and np.isfinite(g).all()
        assert len(h)==len(g)==len(grids)
        for (i,grid,x),hm,gm in zip(grids,h,g):
            row=dict(id=i,system=sys,T_K=T,grid=grid,version=pc.__version__,P_Pa=int(P),n_phases=len(phases),
                     H_pycalphad_kJ_mol=hm/1000,liquid_fraction='',assemblage='',dG_J_mol='',balance_error='')
            if grid=='exp':
                q={v.T:T,v.P:P,v.N:1,v.X(comps[0]):x[0],v.X(comps[1]):x[1]}
                e=pc.equilibrium(db,comps,phases,q)
                amounts=np.nan_to_num(e.NP.values.ravel())
                pairs=[(str(p),float(a)) for p,a in zip(e.Phase.values.ravel(),amounts) if p and a>1e-8]
                gap=float(gm-e.GM.values.item())
                assert list(e.component.values)==comps[:-1]
                delta=max(abs(amounts@np.nan_to_num(e.X.values.reshape(-1,3))-x))
                assert pairs and abs(amounts.sum()-1)<1.e-7 and float(delta)<1.e-6 and math.isfinite(gap) and gap>-.01,(i,gap,pairs,delta)
                if len(pairs)==1 and pairs[0][0]=='LIQUID':assert gap<.01
                row.update(liquid_fraction=sum(a for k,a in pairs if k=='LIQUID'),
                           assemblage='+'.join(k for k,a in sorted(pairs)),dG_J_mol=gap,balance_error=delta)
            result.append(row)
        print(sys,Counter(s['assemblage']for s in result if s['system']==sys and s['grid']=='exp'),flush=True)
    p=BASE/'results';p.mkdir(exist_ok=True)
    with (p/('extra_equilibria.csv' if extra else 'equilibria.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(result[0]),lineterminator='\n')
        w.writeheader();w.writerows(result)
if __name__=='__main__':
    import sys
    if '--extra' not in sys.argv:run()
    run(extra=True)
