"""Project is the working directory. Evidence is read-only. All products live under OUT."""
import sys,os,csv,hashlib,json,subprocess,re,itertools,shutil,platform
from pathlib import Path as P
from fractions import Fraction
import numpy as np,pandas as pd
from gfa_bench.predict import tables
from gfa_bench.physics import predict_system,score_compositions
from gfa_bench.ml import features,ELEMENTS
L=P(__file__).resolve().parents[1]; K=L/'kit'; ROOT=P.cwd()
R=P('round9'); V=R/'w14'; W=R/'w13'
XYZ=['x1','x2','x3']; radii,heats=tables()
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def js(p):return json.loads(P(p).read_text(encoding='utf-8-sig'))
def dump(p,x):P(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=str),encoding='utf8')
def read(p,**kwargs):return pd.read_csv(p,encoding='utf-8-sig',float_precision='round_trip',dtype={'obs_id':str},**kwargs)
def write(p,x,sep=','):
    P(p).parent.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(x).to_csv(p,index=False,encoding='utf-8-sig',sep=sep,float_format='%.17g',lineterminator='\n')
def canon(t):
    pairs=re.findall(r'([A-Z][a-z]?)([0-9.]+)',t)
    assert len(pairs)==len(set(a for a,b in pairs))==3 and ''.join(a+b for a,b in pairs)==t,t
    v=dict(sorted((a,Fraction(b))for a,b in pairs));assert min(v.values())>0
    return '-'.join(v),tuple(b/sum(v.values())for b in v.values()),float(sum(v.values()))
def clean(d):
    assert d.obs_id.is_unique and d.obs_id.notna().all()
    for c in ('series_id','originating_doi','method','system','formula'):
        assert d[c].notna().all() and not d[c].isin(['','unknown']).any()
    assert ((d.geometry=='rod')&(d.units=='mm')&(d.low==d.high)&(d.low>0)&np.isfinite(d.low)).all()
    keys=[]
    for t in d.itertuples():
        s,x,total=canon(t.formula)
        assert s==t.system and s.split('-')==sorted(s.split('-')) and all(e in ELEMENTS for e in s.split('-'))
        assert np.allclose([t.x1,t.x2,t.x3],list(map(float,x)),atol=1e-10,rtol=0)
        assert abs(t.sum_raw-total)<1e-8
        keys.append(s+'|'+'|'.join(map(str,x)))
    d=d.copy();d['key']=keys
    assert not d.duplicated(['originating_doi','method','key']).any()
    return d
def eligible(d):
    for g,t in d.groupby('series_id'):
        assert len(t)>=5 and t.key.is_unique and sum(a!=b for a,b in itertools.combinations(t.low,2))>=3,g
        assert all(t[c].nunique()==1 for c in ['method','originating_doi','system'])
    return d
def load(c):
    old=eligible(clean(read('round8/observations.csv')))
    b=clean(read('round7/observations.csv').query('low==high & low>0').copy())
    b=b[~b.system.isin(old.system)].copy();assert len(b)==41
    d=old.copy()
    d['panel']='R9';b['panel']='R7_train'
    if c.get('new_csv'):
        f=read(c['new_csv']); assert c['snapshot']!='R9'
        for field in ['open_low','open_high']:
            if field in f:assert f[field].isin([0,False]).all(),field
        assert set(c['supersede'])<=set(old.obs_id) and set(c['supersede'])<=set(f.obs_id)
        assert f['accepted'].eq(1).all() and f['fully_amorphous'].eq(1).all() and f['critical_verified'].eq(1).all()
        assert f['first_seen'].notna().all() and f['location'].notna().all()
        for i,t in f.iterrows():
            s,x,total=canon(t.formula)
            if total!=100:assert t.get('rounding_verified')==1
            assert s==t.system
            f.loc[i,XYZ]=list(map(float,x));f.loc[i,'sum_raw']=total
        f['panel']=np.where(f.system.isin(old.system),'R9_update','Rnew')
        d=pd.concat([d[~d.obs_id.isin(c['supersede'])],f.sort_values('obs_id')],ignore_index=True)
        d.loc[d.series_id.isin(f.loc[f.panel.eq('R9_update'),'series_id']),'panel']='R9_update'
    for u in [d,b]:
        u['source_group']=u.originating_doi.str.strip().str.lower().replace(c['source_aliases'])
    assert not set(d.source_group)&set(c['exclude_sources'])
    b=b[~b.obs_id.isin(d.obs_id)].copy()
    d=eligible(clean(d));assert not d.duplicated(['source_group','method','key']).any()
    return old,d,b
def block(t,test):
    groups=set(test.source_group);sys=[set(s.split('-')) for s in test.system.unique()]
    return ['|'.join(a for a,b in [('source',r.source_group in groups),('system_or_superset',any(v<=set(r.system.split('-'))for v in sys)),('duplicate',r.key in set(test.key)),('obs_id',r.obs_id in set(test.obs_id))] if b) for r in t.itertuples()]
def split(pool,test,c):
    why=block(pool,test)
    return [r or ('withdrawn_source' if s in c['exclude_sources'] else '')for r,s in zip(why,pool.source_group)]
def folds(d,b,c,out=None):
    for name,tr,te in [(s,d,g)for s,g in d.groupby('system')]+[('blocked',b,d)]:
        why=split(tr,te,c); u=tr[np.asarray(why)==''].copy()
        assert not any(block(u,te))
        if out:
            v=tr[['obs_id','system','source_group','series_id','key','panel']].copy()
            v['reason']=why; v['role']=np.where(v.reason.eq(''),'train','excluded')
            if name!='blocked':v.loc[v.obs_id.isin(te.obs_id),'role']='test'
            else:v=pd.concat([v,te[v.columns[:-2]].assign(reason='full_panel',role='test')])
            write(out/'splits'/f'{name}.csv',v)
        yield name,u,te
def d06(d,out,c):
    x=read('data/bulk.csv',low_memory=False).query("source=='D06'").copy()
    deny={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348','10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
    x['historical']=~x.reference.str.lower().isin(deny)&~x.system_bulk.isin(['Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'])
    assert len(x)==998 and x.historical.sum()==845 and x[x.historical].composition.nunique()==825
    x['obs_id']='D06-'+x.source_row.astype(str)
    x['system']=x.composition.apply(lambda v:'-'.join(sorted(k for k,a in json.loads(v).items()if a>0)))
    x['source_group']=x.originating_doi.str.lower();x['key']=x.composition.map(lambda t:'-'.join(sorted(json.loads(t)))+'|'+'|'.join(str(Fraction(str(a))/sum(Fraction(str(b))for b in json.loads(t).values())) for k,a in sorted(json.loads(t).items())))
    x['source_group']=x.source_group.replace(c['source_aliases'])
    x['overlap']=split(x,d,c);x['strict']='excluded_unknown_geometry'
    x['extended']=x.historical & x.overlap.eq('') & x.exclusion_reason.isna() & (x.low==x.high) & (x.low>0) & x.source_group.notna() & ~x.duplicated('key',keep=False)
    write(out/'overlap.csv',x[['obs_id','system','source_group','composition','low','high','historical','exclusion_reason','overlap','strict','extended']])
    return x[x.extended]
def check_kit(out):
    for line in (K/'SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines():
        h,p=line.split(maxsplit=1);assert sha(K/p)==h
    cmds=[(K,'-m unittest -v'),(K,'xiong.py '+str(out/'gamma1_local.csv'))]
    with (out/'control.log').open('w',encoding='utf8') as f:
        for base,args in [(K,['-m','unittest','-v']),(K,['xiong.py',out/'gamma1_local.csv']),(K,['score.py',out/'gamma1_local.csv','--out',out/'gamma1_series_local.csv']),(ROOT,['-m','round9.w16.results']),(ROOT,['-m','round9.w16.book_check'])]:
            subprocess.run([sys.executable,'-B',*args],cwd=base,stdout=f,stderr=subprocess.STDOUT,check=True)
def audit(c,out):
    v=js(R/'w16/manifest.json')['sha256']
    assert all(sha(p)==h for p,h in v.items())
    check_kit(out)
    old,d,b=load(c)
    rep=read(K/'data/r9_report.csv')
    m=read(R/'Dmax.csv',sep=';').set_index('obs_id');link=[]
    sources=dict(zip('Ag-Mg-Yb Al-C-La Al-Co-Ho B-Co-W Ca-Mg-Pd Ce-Cu-Ga Cu-Mg-Yb Mg-Pd-Yb Mg-Yb-Zn'.split(),'Laws2017 Zhang_La Zhang_Ho Lai2020 Laws2017 Xu_Ce Shamlaye2017 Laws2017 CN101736209B'.split()))
    for r in old.itertuples():
        t=m.loc[r.obs_id];q=rep[(rep.system==r.system)&(rep.source_group==sources[r.system])]
        z=q[q.formula_at.map(lambda a:canon(a)[:2]==canon(r.formula)[:2])]
        assert len(z)==1 and t['Метод']==r.method and t['Источник']==r.originating_doi and t['Серия']==r.series_id and t['Состав, ат.%']==r.formula
        a=z.iloc[0];assert float(t['Dmax, мм'].replace(',','.'))==a.dmax_mm==r.low
        link.append(dict(obs_id=r.obs_id,kit_id=a.obs_id,system=r.system,series=r.series_id,origin=r.originating_doi,method=r.method,formula=r.formula,normalized=r.key,packing=a.design_packing,locator=t['Локатор'],ref_table=a.ref_table,ref_row=a.ref_row))
    assert len({r['kit_id']for r in link})==120
    write(out/'id_crosswalk.csv',link)
    write(out/'labels.csv',d);write(out/'training_blocked.csv',b)
    prev=read(P(c['previous'])/'labels.csv') if c.get('previous')else old
    fields=['obs_id','formula','originating_doi','method','low','series_id']
    diff=d[fields].merge(prev[fields],on='obs_id',how='outer',suffixes=('','_before'),indicator=True)
    write(out/'changes.csv',diff[np.logical_or.reduce([diff[k]!=diff[k+'_before']for k in fields[1:]])])
    d06(d,out,c); list(folds(d,b,c,out))
    inputs=[R/'w16/manifest.json',R/'Dmax.csv',W/'predictions.csv',W/'phase_balance.csv',V/'stress_members.csv','round8/observations.csv','round7/observations.csv','data/bulk.csv','raw/bulk/D06.parquet','raw/tak.tsv','inputs/pilot_properties.json','engine/data/inputs.json','engine/scalar.py','gfa_bench/physics.py','gfa_bench/ml.py',*P('raw').glob('matminer*.whl'),*R.glob('outputs/*/GFA_Dmax_H15.xlsx'),*P('.').glob('Свод*H15.docx')]
    inputs.extend([W/'phase_sites.csv',V/'stress.csv',V/'stress_folds.csv',V/'stress_raw.csv',V/'stress_by_system.csv',R/'w16/intervals.py',R/'w16/results.py',R/'w16/book_check.py','round8/mining/excluded.txt','gfa_bench/predict.py','gfa_bench/data.py',L/'assets.sha256',L/'README.md'])
    inputs.extend(p for p in (c.get('new_csv'),c.get('phase_csv')) if p)
    inputs.extend(p for base in ['src','kit','tests','assets']for p in (L/base).rglob('*') if p.is_file() and '__pycache__'not in p.parts)
    inputs.extend([L/'run.py',L/'verify_run.py',L/'new_data_template.csv'])
    inputs.extend((L/'wheels').glob('*.whl'))
    files={os.path.relpath(p,ROOT):sha(p) for p in inputs}
    dump(out/'snapshot.json',dict(config=c,manifest_verified=len(v),files=files,observations=len(d),systems=d.system.nunique(),sources=d.source_group.nunique(),python=sys.version,platform=platform.platform(),cpu=platform.processor()))
    print('AUDIT',len(v),'hashes, 120 joins,',len(d),'rows',flush=True)
def verify(out):
    for p,h in js(out/'snapshot.json')['files'].items():
        if sha(p)!=h:raise ValueError('Changed input '+p)
def geometry(s,c):
    m=predict_system(s,radii,heats)
    p=read(W/'phase_balance.csv');p=p[(p.branch=='h15')&(p['mode']=='core')&(p.system==s)]
    if c.get('phase_csv') and s!='B-Co-W':
        a=read(c['phase_csv']);p=a[(a.system==s)&(a.verified_full==1)]
    if len(p):
        assert len(p)==2 and np.allclose(p[['h1','h2','h3']],m['centres']['H'],atol=1e-9,rtol=0)
        m['centres']['H15']=p[['z1','z2','z3']].values.tolist();m['status']['H15']='verified'
    else:m['centres']['H15']=[];m['status']['H15']='no_verified_section'
    he=[]
    if len(m['centres']['H'])==2:
        for t in m['details']['H']:
            i=m['elements'].index(t['host']);z=np.array(t['at_frac'])
            a=(t['a']**2-1)**.5;z[i]=0;z=z/z.sum();z[i]=np.sqrt(1+a);he.append((z/z.sum()).tolist())
    m['centres']['HE']=he
    return m
def base(X,m):
    a=score_compositions(X,m)
    v={k:a[k]for k in 'H H15 HE W negP delta entropy negHR plus1 minus1 plus2 minus2 plus3 minus3'.split()}
    v.update(B_delta_Hmix=a['delta']*np.maximum(0,a['negHR']),major=X.max(1),Random=np.zeros(len(X)))
    return v
def distances(X,m,k):
    u=m['centres'][k]
    if len(u)!=2:return np.full((len(X),3),np.nan)
    z=50*abs(X[:,None,:]-u).sum(2)
    return np.c_[z,z.min(1)]
def rfX(e,X):
    return features(np.tile([ELEMENTS.index(a)for a in e],(len(X),1)),X)[1]
