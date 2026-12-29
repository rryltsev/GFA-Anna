"""Replay frozen local physical routines, storing only derived scores and aggregate checks."""
from pathlib import Path
from itertools import permutations
from io import StringIO
import argparse,sys,csv,hashlib,importlib.util,json,contextlib
HERE=Path(__file__).resolve().parent

def require(ok,msg):
    if not ok:raise ValueError(msg)
def module(name,file):
    spec=importlib.util.spec_from_file_location(name,file)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def manifest(f):
    return {k:h for h,k in (s.split('  ',1) for s in f.read_text('utf-8-sig').splitlines() if s)}
def read(f):
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))

def run(lit,work,root,out,verify):
    require(work.is_relative_to(lit/'overnight'),'private work directory')
    work.mkdir(parents=True,exist_ok=False)
    if not verify:out.mkdir(parents=True,exist_ok=True)
    first=lit/'runs/R9/lit01'
    third=lit/'runs/R9/lit03'
    sys.path[:0]=list(map(str,[lit/'third/physics',lit.parent/'local_lib',lit/'packages',lit/'src',root]))
    import numpy as np
    import pandas as pd
    import criteria as c
    from spatial.run import make_csv
    def emit(key,data):make_csv(out/(key+'.csv'),data,verify)
    ph=module('ph',lit/'assets/physical/verify.py')
    ch=module('ch',lit/'third/physics/check.py')
    p=ph.p
    with (work/'control.log').open('w',encoding='utf8') as file,contextlib.redirect_stdout(file):
        ph.reference()
        ph.diagnostics(work/'r9_miedema_kim.csv')
    # Use the existing frozen transcriptions. No PDF parser, figure renderer or OCR involved.
    frames={}
    for key,(name,n,sha) in ch.DOCS.items():
        require(digest(ch.PAPERS/name)==sha,key)
        for line in (lit/'third/physics'/(key+'.jsonl')).read_text('utf8').splitlines():
            r=json.loads(line)
            if r['type']=='table':
                df=pd.DataFrame(list(csv.DictReader(StringIO(r['csv']))))
                df.insert(0,'id',r['id'])
                frames[r['key']]=df
    data=ch.points(work,frames)
    systems=ch.input_checks(work)
    ch.maps(work,frames)
    ch.invariants(work,systems)
    require(len(data)==109 and len(frames)==10,'examples')
    checks=[]
    for base,prefix,names in [(first,'',['r9_miedema_kim.csv']),
                               (third,'methods/physics/',sorted(k[16:] for k in manifest(third/'manifest.sha256')
                                if k.startswith('methods/physics/') and k.endswith(('.csv','.npz'))))]:
        frozen=manifest(base/'manifest.sha256')
        for name in names:
            sha=digest(work/name)
            require(sha==frozen[prefix+name]==digest(base/(prefix+name)),name)
            checks.append(dict(stage=base.name,table=prefix+name,sha256=sha,identical=True))
    require(len(checks)==15,'files')
    emit('files',checks)
    # Sensitivity diagnostics at fixed chemical constants, plus estimated heats only.
    errors=[]
    for table,group in data.groupby('table'):
        if table=='B2':continue
        for xi,method in [(.60,'default'),(.64,'default'),(.68,'default'),(.64,'estimate')]:
            if method=='estimate' and table in ('B1','B3'):continue
            residuals=[]
            for row in group.to_dict('records'):
                at=ch.parse(row['formula'])
                x=np.array([list(at.values())],float)
                x/=x.sum()
                radii=c.ATOMIC if table.startswith('B') else c.LEE
                m=c.mismatch(x,[radii[k] for k in at],xi)[0]
                h=(c.equiatomic(list(at),x) if table in ('B1','B3') else
                   c.gallego(list(at),x,c.estimate if method=='estimate' else c.directional))[0]
                err=h*m-float(row['PHS'])
                if (method,xi)==('default',.64):require(abs(err-row['delta_PHS'])<1e-10,table)
                residuals.append(abs(err))
            errors.append(dict(table=table,heats=method,xi=xi,n=len(group),mae=float(np.mean(residuals)),
                               max_abs=float(max(residuals)),below_001=sum(v<.01 for v in residuals)))
    emit('phs',errors)
    samples=[];grids=[]
    e=('Al','Cu','Y')
    require([p.MIEDEMA[k][3] for k in e]==[3,11,3],'electron convention')
    for method,calc in [('Table1',ph.al_cu_y),('Miedema',lambda x:p.miedema(e,x))]:
        target=np.array([72.,10.,18.])
        nn=[target]+[target+step*np.array(delta) for step in (1.,.1) for delta in permutations((-1,0,1))]
        ss,a,b=calc(np.array(nn)/100)
        g0=-a[0]/(a[0]-b[0])
        for x,s,u,v in zip(nn,ss,a,b):
            samples.append(dict(method=method,Al=x[0],Cu=x[1],Y=x[2],margin=s-u,negHam=-u,den=u-v))
        for n in (50,100,200,400,1000):
            i,j=np.triu_indices(n-2)
            units=np.column_stack([i+1,j+1-i,n-2-j])
            x=units/n
            ss,a,b=calc(x)
            den=a-b
            require(np.isfinite([ss,a,b]).all() and min(den)>0,'no poles')
            gamma=-a/den
            k=np.flatnonzero(np.all(units==np.rint(target*n/100).astype(int),axis=1)).item()
            require(abs(gamma[k]-g0)<1e-11 and ss[k]>a[k],method)
            valid=ss>a
            peak=int(np.argmax(np.where(valid,gamma,-np.inf)))
            grids.append(dict(method=method,step_pct=100/n,interior=len(x),admitted=int(valid.sum()),
                              min_den=float(min(den)),rank=1+int(sum(valid&(gamma>g0+1e-10))),
                              peak_Al=100*x[peak,0],peak_Cu=100*x[peak,1],peak_Y=100*x[peak,2],
                              peak_gamma=float(gamma[peak]),ref_gamma=float(g0),
                              peak_margin=float(ss[peak]-a[peak])))
    emit('grids',grids)
    emit('neighbors',samples)
    labels=read(root/'results/labels.csv')
    saved={(t['model_id'],t['obs_id']):t['score'] for t in read(root/'all_rounds/predictions.csv')
           if t['variant']=='strict'}
    raw={t['obs_id']:t for t in read(work/'r9_miedema_kim.csv')}
    r9=[];verified={}
    for sysname in sorted(systems):
        rows=sorted([t for t in labels if t['system']==sysname],key=lambda t:t['obs_id'])
        el=tuple(sysname.split('-'))
        x=np.array([[float(t[k]) for k in ('x1','x2','x3')] for t in rows])
        scores={**p.scores(el,x,c.R9,c.HEAT),**c.scores(el,x)}
        for name,s in scores.items():
            ref=np.array([float(saved[name,t['obs_id']] or 'nan') for t in rows])
            np.testing.assert_allclose(s,ref,atol=1e-10,rtol=0,equal_nan=True,err_msg=name)
            verified[name]=verified.get(name,0)+int(np.isfinite(s).sum())
        extra={}
        for radii,db in [('atom',c.ATOMIC),('lee',c.LEE)]:
            for heat,h in [('eq',c.equiatomic(el,x)),('gal',c.gallego(el,x))]:
                for xi in (.60,.64,.68):
                    extra[f'{radii}_{heat}_{round(100*xi)}']=-h*c.mismatch(x,[db[k] for k in el],xi)
        for k,t in enumerate(rows):
            row=raw[t['obs_id']]
            r9.append(dict(obs_id=t['obs_id'],system=sysname,den=float(row['Ham_minus_Hinter']),
                           KIM=float(row['KIM_lambda_min']) if row['KIM_lambda_min'] else None,
                           **{key:float(v[k]) for key,v in extra.items()}))
    emit('r9',r9)
    print('Exact local replays',len(checks),'files. Verified R9 scores',verified)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for key in ('lit','work'):parser.add_argument('--'+key,type=Path,required=True)
    parser.add_argument('--root',type=Path,default=HERE.parent)
    parser.add_argument('--out',type=Path,default=HERE/'inputs')
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    run(args.lit.resolve(),args.work.resolve(),args.root.resolve(),args.out.resolve(),args.check)
