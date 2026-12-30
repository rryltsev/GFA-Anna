"""Third search wave. Retain original experiment IDs and audit primaries before scoring."""
from expansion.cohort import *
from expansion import cohort as prior
R=P('round3')
def interval(d):
    if d in ('[0.5,1)','[0.5,1.0)'): return (.5,1.,0,1)
    return prior.interval(d)
def build():
    reg=registration()
    assert sha(R/'design.json')==(R/'design.sha256').read_text()
    design=js(R/'design.json')
    for p,h in design['before'].items():assert sha(p)==h,p
    hsys,hdoi,hcomp,hsup=historic()
    assert sorted(x for x in hsys if len(x.split('-'))==3)==design['prior_RF_ternaries']
    d=prior.read()
    d=d[d.collection.isin(['baseline','bounds','primary'])].copy()
    assert len(d)==224 and sorted(d.system.unique())==design['previous']
    data=d.assign(wave='prior').to_dict('records')
    files={(R/folder/'primary.tsv').as_posix():'primary' for folder in ('light','transition')}
    files['round3/light/bounds.tsv']='bounds'
    for path,kind in files.items():
        for row in csv.DictReader(open(path,encoding='utf-8-sig'),delimiter='\t'):
            src=row['source'];f=row['formula'];orig=row['doi'].lower()
            c=parse(f);t=sum(c.values());cc=normalize(c)
            s='-'.join(cc);x=list(cc.values())
            assert len(x)==3 and min(x)>0 and s not in reg['excluded'],s
            lo,hi,ol,oh=interval(row['Dmm'])
            tag='bounds' if src.startswith('Duan') else kind
            sid='|'.join([s,src,row['method'],orig])
            obs=hashlib.sha256((sid+'|'+f+'|'+row['location']).encode()).hexdigest()[:18]
            data.append(dict(row,wave="add",obs_id=obs,system=s,series_id=sid,collection=tag,table=path,sum_raw=t,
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
    census['wave']=census.system.map(d.groupby('system').wave.first())
    fresh=census[census.wave=='add']
    assert not fresh[['original_RF','old_samples','old_ref']].any().any()
    assert not set(fresh.system)&set(design['previous'])
    print(fresh.to_string(index=False))
    print('all, by chemistry and reference',len(d),len(census),census.origin.nunique())
    print('new chemistry')
    print(census[~census.original_RF][['n','exact','pairs']].agg(['size','sum']))
    return d,census,files
def freeze():
    d,c,f=build()
    assert c.valid.all() and not (R/'locked.json').exists()
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=list(f)+['expansion/locked.json','expansion/cohort.py','expansion/observations.csv','expansion/coverage.csv','registration.json','data/bulk.csv','gfa_bench/physics.py','gfa_bench/metrics.py','gfa_bench/ml.py','gfa_bench/predict.py']
    paths += ['round3/'+k for k in ('design.json','observations.csv','coverage.csv','cohort.py','fit.py','score.py','early/Ho_reader2.csv','early/Er_reader2.csv','light/MgAgY.pdf','transition/ErEN.pdf','transition/approx.tsv','cuts.json')]
    paths += ['round3/'+k for k in ('transition/er_raw.csv','early/FeBY_reader2.csv','light/Ho_reader1.csv','light/Ho–Al–Co bulk metallic glass.pdf','light/er_intervals.tsv','light/ybCN.pdf','sensitivity.py','phasefit.py')]
    paths += ['round3/'+k for k in ('light/bounds_all.tsv','light/FeBY_reader1.csv','light/FeBY_screen.tsv','phases/phases.csv','phases/allowlist.csv','phases/structural.csv','phases/structural_allowlist.csv')]
    paths += ['branch_H/method/hphase.py','branch_H/method/diagnostics.py','gfa_bench/phys_phases.py']
    write(R/'locked.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256={s:sha(s) for s in paths},systems=c.system.tolist(),novel=c.system[~c.original_RF].tolist(),additional=c.system[c.wave.eq('add')].tolist(),primary='see design.json and cuts.json'))
    (R/'locked.sha256').write_text(sha(R/'locked.json'))
def read():
    assert sha(R/'locked.json')==(R/'locked.sha256').read_text()
    for s,h in js(R/'locked.json')['sha256'].items():assert sha(s)==h,s
    return pd.read_csv(R/'observations.csv',float_precision='round_trip')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()
