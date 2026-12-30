"""Determine eligibility prior to any new comparison. Run in GFA_Benchmark."""
from round3.cohort import *
from round3 import cohort as prior3
R=P('round4')
def inputs():
    return [R/'transition/primary.tsv',R/'light/primary.tsv']
def build():
    reg=registration()
    assert sha(R/'design.json')==(R/'design.sha256').read_text()
    design=js(R/'design.json')
    for p,h0 in design['sha256'].items():assert sha(p)==h0,p
    hsys,hdoi,hcomp,hsup=historic()
    assert set(design['excluded'])==set(reg['excluded']+reg['landolt_previously_screened'])|{x for x in hsys if len(x.split('-'))==3}
    d=prior3.read()
    assert len(d)==356 and sorted(d.system.unique())==design['prior']
    data=d.rename(columns={'wave':'previous_wave'}).assign(wave='prior').to_dict('records')
    files={p.as_posix():'primary' for p in inputs()}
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
    assert not fresh[['original_RF','old_samples','old_ref','screened']].any().any()
    assert set(fresh.system).isdisjoint(design['excluded']+design['prior'])
    assert (fresh.exact>0).all()
    census['novel']=~census.original_RF & ~census.screened
    census['target_group']=census.novel & census.exact.gt(0)
    census['secondary_before']=census.system.isin(set(pd.read_csv('expansion/coverage.csv').query("kind in ['thresholds','support']").system))
    assert set(census.system[census.novel])==set(census.system)-set(design['excluded'])
    assert census.loc[census.novel,'old_samples'].sum()==0
    assert sum(census.target_group&census.wave.eq('prior'))==13
    print(fresh.to_string(index=False))
    print(census[census.target_group][['n','exact','pairs']].agg(['size','sum']))
    return d,census,files

def verify_readings(d):
    for file,source in [('Wang_reader2','Wang11'),('Yb_reader2','CN101736209B')]:
        a=pd.read_csv(R/('early/'+file+'.csv')).set_index('formula')
        if source.startswith('CN'):
            assert a.loc['Yb65Zn30Mg5','row']==38
            a=a[a.row.ne(38)]
        z=d[d.source.eq(source)].set_index('formula')
        assert set(a.index)==set(z.index) and a.index.is_unique
        for col in ['Dmm','Tg','Tx','Tl']:
            assert np.allclose(a[col],z.loc[a.index,col].astype(float)),(source,col)
    x=pd.read_csv('expansion/iron/support.tsv',sep='	').set_index('formula')
    y=d[d.source=='Wang11'].set_index('formula')
    assert set(x.index)==set(y.index) and np.allclose(x.Dmm,y.loc[x.index,'Dmm'].astype(float))

def freeze():
    d,c,f=build()
    assert c.valid.all() and not (R/'locked.json').exists()
    verify_readings(d)
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=list(f)+['round3/locked.json','round3/cohort.py','round3/observations.csv','round3/coverage.csv','registration.json','data/bulk.csv','gfa_bench/physics.py','gfa_bench/metrics.py','gfa_bench/ml.py','gfa_bench/predict.py','gfa_bench/phys_phases.py','branch_H/method/hphase.py','branch_H/method/diagnostics.py','expansion/iron/support.tsv']
    paths += ['round4/'+k for k in ('design.json','observations.csv','coverage.csv','cohort.py','fit.py','score.py','cuts.json','early/Yb_reader2.csv','early/Wang_reader2.csv','transition/Wang_tab1.jpg','light/CN101736209B.pdf','light/YbWang09.pdf','light/yb_all.tsv','light/er_recheck.tsv','light/ErCN.pdf','phasefit.py','sensitivity.py')]
    write(R/'locked.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256={s:sha(s) for s in paths},
          systems=c.system.tolist(),novel=c.system[c.novel].tolist(),target=c.system[c.target_group].tolist(),additional=c.system[c.wave.eq('add')].tolist(),primary='design.json and cuts.json'))
    (R/'locked.sha256').write_text(sha(R/'locked.json'))
def read():
    assert sha(R/'locked.json')==(R/'locked.sha256').read_text()
    for s,h in js(R/'locked.json')['sha256'].items():assert sha(s)==h,s
    return pd.read_csv(R/'observations.csv',float_precision='round_trip')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()
