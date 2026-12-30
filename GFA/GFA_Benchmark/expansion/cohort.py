"""Literature extension. Only the frozen data file is input to the analyses."""
from gfa_bench.data import *
from gfa_bench.metrics import pairs
R=P('expansion')
def interval(d):
    if d=='[1,2)':return (1.,2.,0,1)
    m=re.fullmatch(r'(<=|>=|<|>)?(\d+(?:\.\d+)?)',d.strip().replace('≤','<=').replace('≥','>='))
    assert m,d
    sign,x=m.groups();v=float(x);assert v>0
    return (0. if sign in ['<','<='] else v, np.inf if sign in ['>','>='] else v, int(sign=='>'),int(sign=='<'))
def key(c):
    return '|'.join(f'{k}={v:.8f}' for k,v in sorted(c.items()))
def historic():
    b=pd.read_csv('data/bulk.csv',low_memory=False).query('source=="D06"')
    blocked={'Al-Ni-Zr','Al-Co-Zr','Al-Cu-Zr','Cu-Gd-Mg'}
    exclude={'10.1016/j.jallcom.2011.11.073','10.1016/j.jnoncrysol.2018.02.030','10.1557/jmr.2009.0348',
    '10.1179/143307511x13109310554562','10.1016/j.msea.2006.02.429','10.1016/j.commatsci.2016.02.037','10.1016/j.jallcom.2006.01.104'}
    k=b[~b.reference.str.lower().isin(exclude)&~b.system_bulk.isin(blocked)]
    assert len(k)==845
    cc=[json.loads(z) for z in k.composition]
    return set(k.system_bulk),set(k.reference.str.lower()),set(key({t:v/sum(z.values()) for t,v in z.items()}) for z in cc),[set(z) for z in cc]
def build():
    reg=registration()
    assert sha(R/'design.json')==(R/'design.sha256').read_text()
    for p,h in js(R/'design.json')['baseline'].items(): assert sha(p)==h
    hsys,hdoi,hcomp,hsup=historic()
    data=[]; files={'inputs/bulk_primary.tsv':'baseline'}
    for folder in ['iron','zr','noble','rare']:
        for kind in ['primary','thresholds','support']:
            q=R/folder/(kind+'.tsv')
            if q.exists():files[q.as_posix()]=kind
    for path,kind in files.items():
        for row in csv.DictReader(open(path,encoding='utf-8-sig'),delimiter='\t'):
            src=row['source'];f=row['formula'];orig=row['doi'].lower()
            if kind=='baseline' and not (src=='Jiao12' or (src=='Zhang06' and 'Cu' in f) or (src=='Zhang04' and row['location']!='T1.3')):continue
            c=parse(f);t=sum(c.values())
            if abs(t-100)>.05:
                assert src=='Shamlaye17' and abs(t-100.1)<1e-6 and all(abs(v*10-round(v*10))<1.e-6 for v in c.values()), (f,t)
                cc={k:v/t for k,v in sorted(c.items())}
            else:cc=normalize(c)
            s='-'.join(cc);x=list(cc.values())
            assert len(x)==3 and min(x)>0 and s not in reg['excluded'],s
            lo,hi,ol,oh=interval(row['Dmm'])
            tag='bounds' if src.startswith('Duan') else kind
            sid='|'.join([s,src,row['method'],orig])
            obs=hashlib.sha256((sid+'|'+f+'|'+row['location']).encode()).hexdigest()[:18]
            data.append(dict(row,obs_id=obs,system=s,series_id=sid,collection=tag,table=path,sum_raw=t,
              x1=x[0],x2=x[1],x3=x[2],units='mm',geometry='rod',target='Dmax_mm',low=lo,high=hi,open_low=ol,open_high=oh,originating_doi=orig,
              duplicate_group=key(cc),previous_RF_system=s in hsys,previous_RF_source=orig in hdoi,previous_RF_point=key(cc) in hcomp,previous_RF_superset=any(set(c)<=u for u in hsup),
              screened=s in reg['landolt_previously_screened'],track='rod',seen=False,family='-'.join(sorted(cc,key=cc.get,reverse=True)[:1])))
    d=pd.DataFrame(data)
    assert d.obs_id.is_unique and not d.duplicated(['series_id','duplicate_group']).any()
    assert (d.groupby('system').series_id.nunique()==1).all(),d.groupby('system').series_id.nunique()
    rec=[]
    for s,g in d.groupby('system'):
        i,j=pairs(g);x=g.iloc[0]
        rec.append(dict(system=s,source=x.source,origin=x.originating_doi,kind=x.collection,n=len(g),exact=sum(g.low==g.high),pairs=len(i),valid=len(g)>=5 and len(i)>=3,
                        original_RF=x.previous_RF_system,old_samples=g.previous_RF_point.sum(),old_ref=x.previous_RF_source,old_superset=x.previous_RF_superset,screened=x.screened,rounding=sum(abs(g.sum_raw-100)>.05)))
    census=pd.DataFrame(rec)
    print(census[['system','source','kind','n','exact','pairs','original_RF','old_samples','screened']].to_string(index=False),flush=True)
    print('all',len(d),len(census),census.origin.nunique(),'independent of D06',sum(~census.original_RF))
    return d,census,files
def freeze():
    d,c,f=build()
    assert c.valid.all()
    assert not (R/'locked.json').exists()
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=list(f)+['expansion/design.json','expansion/cohort.py','expansion/observations.csv','expansion/coverage.csv','expansion/iron/checks.csv','registration.json','data/bulk.csv','gfa_bench/physics.py','gfa_bench/metrics.py','gfa_bench/ml.py']
    write(R/'locked.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256={s:sha(s) for s in paths},systems=c.system.tolist(),primary='baseline + primary + author intervals (bounds), with numeric and previously unexposed subsets. Threshold and secondary reports separate. W vs negP as registered.'))
    (R/'locked.sha256').write_text(sha(R/'locked.json'))
def read():
    assert sha(R/'locked.json')==(R/'locked.sha256').read_text()
    for s,h in js(R/'locked.json')['sha256'].items():assert sha(s)==h,s
    return pd.read_csv(R/'observations.csv',float_precision='round_trip')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()
