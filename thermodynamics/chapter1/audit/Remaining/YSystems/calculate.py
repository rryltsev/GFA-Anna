"""Liquid binary extrapolations for C51 and C52. All enthalpies in kJ/mol atoms."""
from merge import BASE, OUT, main, names
from pathlib import Path
from itertools import product,combinations
from collections import defaultdict, Counter
from statistics import fmean
import csv, re, math, sys

chapter=BASE.parents[1]/'ChapterComparison'
sys.path.insert(0,str(chapter))
from liquid import miedema
dest=BASE/'results'

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(name,records):
    with (dest/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(records[0]),lineterminator='\n')
        w.writeheader()
        for r in records:w.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})
coeff=defaultdict(list)
for r in read(OUT/'parameters.csv'):
    coeff[r['model']].append((r['first'],r['second'],int(r['order']),*[float(r[k]) for k in 'ABC']))
rk={r['System']:[float(r['a'+str(k)])/1000 for k in range(4)] for r in read(chapter/'input/rk.csv')}
def D(x):
    return sum(x[i]*x[j]*sum(a*(x[i]-x[j])**k for k,a in enumerate(rk[i+'-'+j]))
               for i,j in combinations(sorted(x),2))

def calc(x,t,models):
    assert len(x)==3 and min(x.values())>=0 and abs(sum(x.values())-1)<1e-10
    assert {tuple(sorted(p[0:2])) for m in models for p in coeff[m]}==set(combinations(sorted(x),2))
    # G_ex/kJ = a + b*T + c*T**2. Ideal mixing and pure-liquid contributions cancel.
    a,b,c=[sum(x[p[0]]*x[p[1]]*(x[p[0]]-x[p[1]])**p[2]*p[k] for m in models for p in coeff[m])/1000
           for k in (3,4,5)]
    def g(T):return a+b*T+c*T*T+8.3145e-3*T*sum(u*math.log(u)for u in x.values()if u)
    h=a-c*t*t;dt=.02
    delta=g(t)-t*(g(t+dt)-g(t-dt))/(2*dt)-h
    assert abs(delta)<1e-7
    return h,-2*c*t*1000,abs(delta)
def score(selection,group,method):
    errors=[r[method]-r['H_exp'] for r in group]
    return dict(selection=selection,system=group[0]['system'],n=len(group),method=method,
                MAE=fmean(map(abs,errors)),bias=fmean(errors),RMSE=math.sqrt(fmean(i*i for i in errors)),
                max_abs=max(map(abs,errors)))
def run():
    if not __debug__:raise ValueError('Assertions required')
    obs=read(OUT/'observations.csv')
    old={r['code']:r for r in read(chapter/'results/archive427.csv')}
    checks={(r['id'],r['grid']):r for r in read(dest/'equilibria.csv')}
    assert len(obs)==59 and len(checks)==177 and set(names)==set(coeff)
    out=[];totals=[];sens=[];allmodels=defaultdict(list)
    for r in obs:
        i=r['id'];t=int(r['T_K']);sid=r['system'];v=old[i]
        x={k:float(y)for k,y in re.findall(r'([A-Z][a-z]?) ([\d.]+)',r['x'])}
        assert sorted(x)==sorted(sid.split('-')) and r['form_A']==v['form'] and t==int(v['T'])==int(v['T_md'])
        assert float(r['H_kJ_mol'])==float(v['reference'])
        n={k:int(y) for k,y in re.findall(r'([A-Z][a-z]?)=(\d+)',v['counts'])}
        assert sum(n.values())==800
        cell={k:u/800 for k,u in n.items()}
        orig={k:float(y)for k,y in re.findall(r'([A-Z][a-z]?)([\d.]+)',v['form'])}
        arch={k:u/sum(orig.values()) for k,u in orig.items()}
        assert abs(miedema(cell)-float(v['M']))<1e-7 and abs(D(cell)-float(v['RK']))<1.e-7
        models=main[sid]
        h,cp,dh=calc(x,t,models)
        ha=calc(arch,t,models)[0]; hc=calc(cell,t,models)[0]
        delta=max(abs(val-float(checks[i,key]['H_pycalphad_kJ_mol'])) for val,key in [(h,'exp'),(ha,'archive'),(hc,'cell')])
        assert delta<1.e-7,(i,delta)
        ref=float(r['H_kJ_mol'])
        q=checks[i,'exp']
        flags=[]
        if q['assemblage']!='LIQUID':flags.append('model_two_phase')
        if i in ('739','746','753'):flags.append('near_break')
        if i=='760':flags.append('experimental_boundary')
        vals=[]
        for sel in product(*[[m for m in names if m.split('-')[0]==p.split('-')[0]] for p in models]):
            hv=calc(x,t,sel)[0];vals.append(hv)
            key=' + '.join(sel)
            allmodels[sid,key].append(hv-ref)
            sens.append(dict(id=i,system=sid,models=key,H_calc=hv,error=hv-ref))
        out.append(dict(id=i,system=sid,T_K=t,source=r['source'],x=r['x'],H_exp=ref,reported_pm=float(r['plusminus']),
                        M_V2=miedema(x),D_V2_RK=D(x),C2_exp=h,err_C2=h-ref,Cp_ex_J_mol_K=cp,
                        C2_nominal=ha,archive_sum=sum(orig.values()),C2_cell=hc,counts=v['counts'],
                        GRACE_archive_unverified=float(v['GRACE_cell']),phase_C2=q['assemblage'],
                        f_liquid=float(q['liquid_fraction']),status='|'.join(flags) or 'screened',
                        min_C2=min(vals),max_C2=max(vals),max_TDB_diff=delta,derivative_error=dh))
    assert [int(r['id'])for r in out]==list(range(702,761))
    assert [r['id']for r in out if r['status']!='screened']==['738','739','746','753','760']
    for sid in main:
        g=[r for r in out if r['system']==sid]
        for label,sel in [('all',g),('phase_only',[r for r in g if r['phase_C2']=='LIQUID']),
                          ('screened',[r for r in g if r['status']=='screened'])]:
            for method in ('C2_exp','M_V2','D_V2_RK'):
                stat=score(label,sel,method)
                totals.append(stat)
                if label!='phase_only':print(label,sid,len(sel),method,round(stat['MAE'],4),round(stat['bias'],4))
    save('calc.csv',out);save('scores.csv',totals);save('sensitivity.csv',sens)
    save('variants.csv',[dict(system=sid,models=key,n=len(errors),MAE=fmean(map(abs,errors)),bias=fmean(errors))
                         for (sid,key),errors in allmodels.items()])
def extra():
    eq={r['id']:r for r in read(dest/'extra_equilibria.csv')}
    res=[]
    for r in read(OUT/'section85.csv'):
        x=dict(zip(*[iter(r['x'].split())]*2))
        x={k:float(v) for k,v in x.items()}
        assert abs(x['Ga']/(1-x['Y'])-.85)<1.e-10
        h,cp,err=calc(x,int(r['T_K']),main[r['system']])
        q=eq[r['id']]
        assert abs(h-float(q['H_pycalphad_kJ_mol']))<1.e-7
        res.append(dict(**r,H_exp=float(r['H_kJ_mol']),C2_exp=h,M_V2=miedema(x),D_V2_RK=D(x),
                        phase=q['assemblage'],status='boundary' if x['Y']>=.4 else 'screened'))
    assert len(res)==8 and all(r['phase']=='LIQUID' for r in res)
    save('extra.csv',res)
    save('extra_scores.csv',[score(s,g,m)for s,g in [('all',res),('screened',[r for r in res if r['status']=='screened'])]
                             for m in ('C2_exp','M_V2','D_V2_RK')])
if __name__=='__main__':
    run()
    extra()
