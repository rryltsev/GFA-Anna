"""Read-only evaluation of physical scores with controlled radii and heat tables."""
from pathlib import Path
from itertools import combinations
from types import FunctionType
from collections import Counter
from hashlib import sha256
from fractions import Fraction
import sys,argparse,os,csv,json

HERE=Path(__file__).resolve().parent
CU='Cu-Mg-Yb'
YB=('Ag-Mg-Yb','Cu-Mg-Yb','Mg-Pd-Yb','Mg-Yb-Zn')
BC=('Al-C-La','B-Co-W')
MODEL='H W delta B_delta_Hmix negP PHS PHS_Gallego PHSS_Gallego APE_mean APE_cluster LMF15_dev LMF15_mask G20 G20_mask'.split()
SCENARIOS=('native','common','miracle','yb190','yb194','metalloids','article','text','gab_heat')
def read(f,sep=','):
    with f.open(encoding='utf-8-sig',newline='') as file:return list(csv.DictReader(file,delimiter=sep))
def check(ok,what):
    if not ok:raise ValueError(what)
def write(path,rows,verify):
    if verify:
        old=read(path)
        check(len(old)==len(rows) and old[0].keys()==rows[0].keys(),path.name)
        for r,t in zip(rows,old):
            for k,v in r.items():
                if isinstance(v,str):check(t[k]==v,(path.name,k,v))
                else:check(abs(float(t[k])-v)<1e-9,(path.name,k,v,t[k]))
    else:
        with path.open('x',encoding='utf8',newline='') as fp:
            w=csv.DictWriter(fp,list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
def matrix(rows,scenario):
    out=[]
    for t in rows:
        q=list(map(Fraction,t['key'].split('|')[1:]))
        if scenario=='text' and t['formula']=='Mg40.8Cu36.4Yb22.9':
            q=list(map(Fraction,['36.36','40.8','22.9']))
        out.append([float(a/sum(q)) for a in q])
    return out
def bind(fn,**values):
    # Give the local function its own lookup names, without changing project modules or data files.
    return FunctionType(fn.__code__,{**fn.__globals__,**values},fn.__name__,fn.__defaults__,fn.__closure__)
def registry(project,labels):
    raw=[r for r in read(project/'expansion/rare/all_mg.tsv','\t') if r['source']=='Shamlaye17']
    kept=[r for r in raw if r['decision']=='keep']
    check(len(raw)==32 and len(kept)==28,'registry')
    check({t['location'] for t in raw if t['Dmm']=='-'}=={'T3.1','T3.9','T3.12'},'missing diameter')
    check({r['location'] for r in kept if r['flags']=='rounded_100.1'}=={'T1.5','T1.8','T1.9'},'rounding')
    rec={r['location']:r for r in raw}
    bad=rec['T2.6']
    check(bad['formula']=='Cu40.4Mg27.3Yb31.8' and bad['decision']=='exclude'
          and bad['formula_sum']=='99.5' and float(bad['Dmm'])==1 and float(bad['Zc_published'])==.7,'T2.6')
    check(rec['T1.8']['formula']=='Mg40.8Cu36.4Yb22.9' and float(rec['T1.8']['Dmm'])==3.5,'T1.8')
    target=[r for r in labels if r['system']==CU]
    check(Counter((r['formula'],float(r['Dmm'])) for r in kept)==
          Counter((r['formula'],float(r['low'])) for r in target),'registry versus R9')
    return [dict(record=k,rows=n) for k,n in [('reviewed',len(raw)),('accepted',len(kept)),
            ('missing_diameter',sum(t['Dmm']=='-' for t in raw)),('bad_sum',sum(t['location']=='T2.6' for t in raw)),
            ('rounded_100_1',sum(t['flags']=='rounded_100.1' for t in kept))]]
def main(root,lit,out,verify):
    if not verify:out.mkdir(exist_ok=False,parents=True)
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
    lib=[lit/'src',lit/'third/physics',lit.parent/'local_lib',lit/'packages',lit.parent]
    sys.path[:0]=[str(p) for p in lib]
    import numpy as np
    from gfa_bench.physics import predict_system,score_compositions
    import physical as p
    import criteria as c
    labels=read(root/'results/labels.csv')
    checks=registry(lit.parent,labels)
    old=lit/'runs/R9/lit01'
    frozen={k:h for h,k in (v.split('  ',1) for v in (old/'manifest.sha256').read_text('utf-8-sig').splitlines() if v)}
    for name in ('centres.json','reference_properties.csv'):
        check(sha256((old/name).read_bytes()).hexdigest()==frozen[name],name)
    ref=json.loads((old/'centres.json').read_text('utf8'))
    for t in read(old/'reference_properties.csv'):
        k=t['parameter']
        a=c.R9[k] if t['units']=='pm' else c.HEAT[tuple(sorted(k.split('-')))]
        check(abs(a-float(t['value']))<1e-10,k)
    check([c.R9[k] for k in ('Yb','B','C')]==[170,82,77.3],'baseline')
    check([p.MIRACLE[k] for k in ('Yb','B','C')]==[190,88,77],'alternative')
    saved={(t['obs_id'],t['model_id']):t['score'] for t in read(root/'all_rounds/predictions.csv')
           if t['variant']=='strict' and t['model_id'] in MODEL}
    scores=[];centres=[];worst=0.;verified=0
    for system in sorted({r['system'] for r in labels}):
        e=tuple(system.split('-'))
        rows=sorted([t for t in labels if t['system']==system],key=lambda r:r['obs_id'])
        np.random.default_rng(20261228).shuffle(rows)
        pairs=list(combinations(e,2))
        original=p.GAB
        gab_ok=all(saved[t['obs_id'],'G20'] for t in rows)
        check(gab_ok==all(k in original['atomicRadii'] for k in e),system)
        if gab_ok:
            for k in e:check(abs(100*original['atomicRadii'][k]-c.R9[k])<1e-10,'G20 radii')
        for scenario in SCENARIOS:
            if scenario in ('yb190','yb194') and system not in YB:continue
            if scenario=='metalloids' and system not in BC:continue
            if scenario in ('article','text') and system!=CU:continue
            if scenario=='gab_heat' and not gab_ok:continue
            native=scenario in ('native','text')
            r={k:c.R9[k] for k in e}
            if scenario=='miracle':r={k:p.MIRACLE[k] for k in e}
            if scenario in ('yb190','yb194'):r['Yb']=int(scenario[-3:])
            if scenario=='metalloids':r.update({k:p.MIRACLE[k] for k in e if k in ('B','C')})
            if scenario=='article':r=dict(Cu=126.,Mg=160.,Yb=194.)
            h={pair:c.HEAT[pair] for pair in pairs}
            if scenario=='gab_heat':h={q:original['mixing_enthalpies_AB']['-'.join(q)] for q in pairs}
            X=np.array(matrix(rows,scenario))
            m=predict_system(system,r,h)
            a=score_compositions(X,m)
            d={k:a[k] for k in ('H','W','delta','negP')}
            d['B_delta_Hmix']=d['delta']*np.maximum(a['negHR'],0)
            for k in ('H','W'):
                pts=m['centres'][k]
                check(len(pts)==2,(system,scenario,k,m['status'][k]))
                if native:np.testing.assert_allclose(pts,ref[system]['centres'][k],rtol=0,atol=1e-10)
                for j,xyz in enumerate(pts):
                    centres.append(dict(scenario=scenario,system=system,model=k,site=j+1,
                                        **dict(zip(('x1','x2','x3'),map(float,xyz)))))
            d['PHS']=p.phs(X,np.array([r[k] for k in e]),np.array(list(h.values())))
            gal=c.LEE if native else r
            d['PHS_Gallego']=-c.gallego(e,X)*c.mismatch(X,[gal[k] for k in e])
            d['PHSS_Gallego']=d['PHS_Gallego']*c.configurational(X)
            ape=p.MIRACLE if native else r
            d['APE_mean'],d['APE_cluster']=p.ape(X,np.array([ape[k] for k in e]))
            laws=p.laws if native else bind(p.laws,LMF={**p.LMF,'r_pm':r})
            d['LMF15_mask'],d['LMF15_dev']=laws(e,X)
            if gab_ok:
                db={**original,'atomicRadii':{k:r[k]/100 for k in e},
                    'mixing_enthalpies_AB':{'-'.join(q):h[q] for q in pairs}}
                func=p.gabski if native else bind(p.gabski,GAB=db)
                d['G20'],d['G20_mask']=func(e,X)
            for j,t in enumerate(rows):
                oid=t['obs_id']
                row=dict(scenario=scenario,system=system,obs_id=oid)
                for k in MODEL:
                    if k not in d:
                        check(k in ('G20','G20_mask') and not saved[oid,k],'missing')
                        row[k]=''
                        continue
                    val=float(d[k][j])
                    check(np.isfinite(val),(system,k,scenario))
                    row[k]=val
                    if scenario=='native':
                        err=abs(float(saved[oid,k])-val)
                        check(err<1e-9,(k,system,err))
                        worst=max(worst,err)
                        verified+=1
                scores.append(row)
    check(verified==1620,'reference')
    for name,records in [('registry',checks),('centres',centres),('scores',scores)]:
        write(out/(name+'.csv'),records,verify)
    print('OK | registry 32 -> 28, native',verified,'max error',worst,'rows',len(scores),'centres',len(centres))
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--lit',type=Path,required=True)
    parser.add_argument('--out',type=Path,default=HERE/'inputs')
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    main(args.root.resolve(),args.lit.resolve(),args.out.resolve(),args.check)
