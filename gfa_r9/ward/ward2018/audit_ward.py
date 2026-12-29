"""Read-only inspection. No Java deserialization or execution of archived programs."""
from pathlib import Path
import csv,collections,io,itertools,math,sys,hashlib,json,re,zipfile
from fractions import Fraction
import numpy as np
import pandas as pd
from functools import lru_cache
W=Path(__file__).resolve().parent
source=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else W/'Ward2018.zip'
base=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else W.parent/'runs/R9/lit01'
out=W/'audit';out.mkdir(exist_ok=True)
z=zipfile.ZipFile(source)
def text(s):return z.read('Ward2018/data/'+s).decode('utf8')
def load(s):return json.loads(text(s))
def save(name,rows):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.15g')
def sha(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    return h.hexdigest()
symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split()
@lru_cache(None)
def parse(raw):
    s=raw.replace(' ','')
    frames=[('',collections.defaultdict(Fraction))]
    token=re.compile(r'([A-Z][a-z]?|[()\[\]{}])(\d+(?:\.\d*)?|\.\d+)?')
    pos=0
    while pos<len(s):
        t=token.match(s,pos)
        if not t:raise ValueError('syntax')
        pos=t.end();a=t[1];m=Fraction(t[2] or '1')
        if a in '([{':
            frames.append((a,collections.defaultdict(Fraction)))
        elif a in ')]}':
            if len(frames)==1:raise ValueError('unmatched_close')
            k,g=frames.pop()
            if k+a not in ('()','[]','{}'):raise ValueError('unmatched_group')
            for el,x in g.items():frames[-1][1][el]+=m*x
        elif a in symbols:frames[-1][1][a]+=m
        else:raise ValueError('element_'+a)
    if len(frames)!=1:raise ValueError('unmatched_open')
    g=frames[0][1];total=sum(g.values())
    if total==0:raise ValueError('zero')
    return tuple((a,x/total)for a,x in sorted(g.items())if x)
def key(p):return '|'.join(a+'='+str(x)for a,x in p)
def elements(p):return frozenset(a for a,x in p)
def metric(y,yhat):
    return dict(n=len(y),R=float(np.corrcoef(y,yhat)[0,1]),MAE=float(abs(y-yhat).mean()),RMSE=float(np.sqrt(np.mean((y-yhat)**2))))
def run():
    digest=sha(source)
    assert z.testzip() is None
    files=[dict(path=f.filename,bytes=f.file_size,crc32=f'{f.CRC:08x}') for f in z.infolist()if not f.is_dir()]
    assert len({f['path']for f in files})==len(files)
    save('inventory',files)
    data=load('datasets/citrine/training_data.json')
    raw=text('datasets/bmg.data').splitlines()[1:]
    pif=load('datasets/citrine/pifs.json')
    assert len(raw)==len(data)==len(pif)==8415
    ids=pd.read_csv(base/'labels.csv',encoding='utf-8-sig')
    targets={parse(row.formula):row for row in ids.itertuples()}
    systems={elements(p):r.system for p,r in targets.items()}
    flags=[];hits=[];dup=[];classes=collections.Counter()
    def scan(dataset,idx,f,y,gfa,ref=''):
        try:p=parse(f)
        except ValueError as exc:
            flags.append(dict(dataset=dataset,index1=idx,formula=f,note=str(exc)));return
        el=elements(p)
        for sy,sysname in systems.items():
            if not sy.issubset(el):continue
            match=targets.get(p)
            hits.append(dict(dataset=dataset,row1=idx,formula=f,Dmax_mm=y,gfa=gfa,key=key(p),system=sysname,
                             relation='exact'if match else 'same_system'if sy==el else 'superset',
                             R9_obs_id=match.obs_id if match else '',R9_formula=match.formula if match else '',
                             R9_mm=match.low if match else '',source=ref))
    labels=['BMG','Ribbon','None']
    for i,(r,st)in enumerate(zip(data,raw),1):
        t=st.split();assert r['id']==i and t[1]==r['glass_forming_category']
        assert r['composition'].replace(' ','')==t[0]
        if len(t)!=5 or r['composition']!=t[0]:
            flags.append(dict(dataset='bmg',index1=i,formula=r['composition'],note='wrong_column_count'if len(t)!=5 else 'spacing'))
        classes[t[1]]+=1
        scan('bmg',i,t[0],t[2],t[1],' '.join(r['source']))
    assert all(l.split()[2]=='0.2'for l in raw if l.split()[1]=='Ribbon')
    assert all(l.split()[2]=='0'for l in raw if l.split()[1]=='None')
    save('raw_review',flags)
    records=[];conf=[];correlations=[];counts=[];cvfiles=[]
    for target,path in [('Dmax','Dmax/Dmax'),('dTx','dTx/dTx'),('gfa','gfa-classifier/gfa')]:
        log=text(path.split('/')[0]+'/make-model.out')
        for j,mode in enumerate(['kfold','lobo'],1):
            d=load(path+'_'+mode+'.json');e=d['entries']
            assert not d['attribute-names'] and all(not t['attributes']for t in e)
            y=np.array([t['class']['measured']for t in e],float)
            yhat=np.array([t['class']['predicted']for t in e],float)
            cls=np.array([t['properties'][0]['measured']for t in e],int)
            assert np.isfinite(y).all()and np.isfinite(yhat).all()
            assert len(y)==int(re.findall(r'Number Tested: (\d+)',log)[j])
            common=dict(target=target,mode=mode,n=len(y),formula_strings=len({t['composition']for t in e}))
            if target=='gfa':
                probs=np.array([t['class']['probabilities']for t in e])
                np.testing.assert_allclose(probs.sum(1),1)
                assert np.allclose(probs.max(1),probs[np.arange(len(y)),yhat.astype(int)])
                m=np.zeros((3,3),int);np.add.at(m,(y.astype(int),yhat.astype(int)),1)
                assert int(m.trace())==int(re.findall(r'Number correct: (\d+)',log)[j])
                for k,c in enumerate(labels):conf.append(dict(mode=mode,measured=c,**dict(zip(labels,m[k]))))
                records.append(dict(**common,correct=m.trace(),class_fraction=m.trace()/len(y)))
            else:
                a=metric(y,yhat)
                for k,pat in [('R',r"Pearson's Correlation \(R\): ([0-9.]+)"),('MAE',r'MAE: (\S+)'),('RMSE',r'RMSE: (\S+)')]:
                    val=float(re.findall(pat,log)[j]);assert np.isclose(a[k],val,rtol=6e-5,atol=5.1e-5),(target,k,a[k],val)
                records.append(dict(**dict(common,**a)))
                if mode=='kfold':
                    v=pd.read_csv(io.StringIO(text(path+'_cv.csv')))
                    np.testing.assert_allclose(v[['measured','predicted']].to_numpy(),np.column_stack([y,yhat]),rtol=6e-8,atol=1.e-10)
                if target=='Dmax':
                    for k,cat in enumerate(labels):
                        yy=y[cls==k];counts.append(dict(mode=mode,category=cat,n=len(yy),zeros=sum(yy==0),equals_02=sum(yy==.2),above_02=sum(yy>.2),below_02_nonzero=sum((yy>0)&(yy<.2))))
                    pub=[float(s.split()[-1])for s in text('Dmax/compute_R.out').splitlines() if mode in s]
                    for ix,(sub,ixs)in enumerate([('all',y>=0),('below_60',y<60),('over_0.2_below_60',(y<60)&(y>.2)),('BMG',cls==0),('BMG_over_0.2_below_60',(cls==0)&(y<60)&(y>.2))]):
                        a=metric(y[ixs],yhat[ixs])
                        if ix<3:assert abs(a['R']-pub[ix])<1e-12
                        correlations.append(dict(mode=mode,subset=sub,logged_R=pub[ix]if ix<3 else None,**a))
            if mode=='kfold':
                for i,t in enumerate(e,1):
                    scan(target,i,t['composition'],t['properties'][1].get('measured'),labels[cls[i-1]])
    save('metrics',records);save('correlations',correlations);save('GFA_confusion',conf);save('diameter_labels',counts)
    save('overlap',hits)
    hc=pd.DataFrame(hits)
    if len(hc):
        save('overlap_counts',hc.groupby(['dataset','relation','system']).size().rename('n').reset_index())
    ref=pd.read_csv(io.StringIO(text('dTx/dTx.csv')))
    assert ref.shape==(621,214)and ref.columns[-1]=='dTx'
    info=dict(sha256=digest,labels_sha256=sha(base/'labels.csv'),crc_passed=True,files=len(files),
              magpie=[f['path']for f in files if '/magpie/'in f['path']],
              raw_rows=len(data),raw_class=dict(classes),R9_rows=len(ids),R9_systems=len(systems),
              dTx_table=list(ref.shape),elements=[k[5:]for k in ref if k.startswith('mean_')])
    (out/'audit.json').write_text(json.dumps(info,indent=2,ensure_ascii=False),encoding='utf8')
    print(pd.DataFrame(records).round(6).to_string(index=False))
    print(pd.DataFrame(correlations).round(6).to_string(index=False))
    print(pd.DataFrame(flags).to_string(index=False))
    if len(hc):print(hc.groupby(['dataset','relation']).size().to_string())
    print(len(files),'files. CRC PASS.')
if __name__=='__main__':run()
