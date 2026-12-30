"""Sixth series. A corroborated diameter is flagged as conditional."""
from round5.cohort import *
from round5 import cohort as prev
R=P('round6')
LA='Al-C-La'
def tab(n):return pd.read_csv(R/(n+'.csv'),float_precision='round_trip')
def check(file):
    m=R/(file+'.json')
    assert sha(m)==(R/(file+'.sha256')).read_text().strip()
    a=js(m)
    for k,h0 in a['sha256'].items():assert sha(k)==h0,k
    return a
def lock(file,paths,**other):
    dst=R/(file+'.json');assert not dst.exists()
    write(dst,dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
          sha256={P(k).as_posix():sha(k) for k in paths},**other))
    (R/(file+'.sha256')).write_text(sha(dst))
def interval(s):
    if s.startswith('[') and s.endswith(')'):
        a,b=map(float,s[1:-1].split(','));assert 0<a<b
        return (a,b,0,1)
    return prev.interval(s)

def readings():
    a=tab('early/LaC_reader1');b=tab('light/LaC_reader2');c=tab('transition/LaC_reader3')
    pd.testing.assert_frame_equal(a,c[a.columns],check_dtype=False)
    for k in ('La','Al','C'):assert (abs(a[k]-c[k+'_raw'])<0.15).all()
    q=pd.read_csv(R/'early/primary.tsv',sep='\t')
    f=[f'La{r.La:g}Al{r.Al:g}C{r.C:g}' for r in a.itertuples()]
    assert f==b.formula.tolist()==q.formula.tolist()
    assert a.Dmm.tolist()==b.Dmm.tolist()==q.Fig1_mm.tolist()
    assert a.Dmm.value_counts().to_dict()=={1:14,2:7,3:3}
    assert ((a.La+a.Al+a.C)==100).all()
    assert set(q.formula[q.Dmm=='3'])=={'La57.5Al32.5C10','La60Al30C10','La62.5Al27.5C10'}
    assert list(q.formula[q.Dmm=='2'])==['La65Al25C10']
    assert q[q.Dmm.str.startswith('>=')].shape[0]==20
    assert dict(zip(q.formula,q.Dmm))=={v:str(w) if w==3 or v=='La65Al25C10' else '>='+str(w) for v,w in zip(f,a.Dmm)}
    abstract=' '.join((R/'light/LaC_OP.json').read_text(encoding='utf8').split())
    assert 'La 57.5 Al 32.5 C 10 , La 60 Al 30 C 10 , and La 62.5 Al 27.5 C 10' in abstract
    assert 'maximal diameters up to 3 mm' in abstract
def build():
    design=check('design');readings()
    hsys,hdoi,hcomp,hsup=historic();reg=registration()
    secondary=set(pd.read_csv('expansion/coverage.csv').query("kind in ['thresholds','support']").system)
    blocked=secondary|set(reg['excluded']+reg['landolt_previously_screened'])|{k for k in hsys if len(k.split('-'))==3}
    blocked|={'Cu-Ga-La','Al-Fe-Nd','B-Fe-Y','B-Co-Ta'}
    assert blocked==set(design['excluded']) and 'B-Co-Ta' in blocked
    prior=prev.read()
    kept=prior[prior.system.isin(design['kept'])].copy()
    assert len(kept)==179
    kept['tier']='kept';kept['previous_wave']=kept.wave;kept['wave']='prior'
    rows=kept.to_dict('records')
    for rel,tier in [('early/primary.tsv','new')]:
        path=R/rel
        with open(path,encoding='utf-8-sig') as fp:
            for row in csv.DictReader(fp,delimiter='\t'):
                src=row['source'];f=row['formula'];orig=row['doi'].lower()
                c=parse(f);t=sum(c.values());cc=normalize(c);s='-'.join(cc);x=list(cc.values())
                assert s==LA and s not in set(prior.system)|blocked
                assert row['corroboration'] not in hdoi and t==100 and min(x)>0 and orig not in hdoi and key(cc) not in hcomp
                lo,hi,ol,oh=interval(row['Dmm'])
                sid='|'.join([s,src,row['method'],orig])
                obs=hashlib.sha256((sid+'|'+f+'|'+row['location']).encode()).hexdigest()[:18]
                rows.append(dict(row,wave='add',tier=tier,obs_id=obs,system=s,series_id=sid,collection='primary',
                  table=path.as_posix(),sum_raw=t,x1=x[0],x2=x[1],x3=x[2],units='mm',geometry='rod',target='Dmax_mm',
                  low=lo,high=hi,open_low=ol,open_high=oh,originating_doi=orig,duplicate_group=key(cc),
                  previous_RF_system=s in hsys,previous_RF_source=orig in hdoi,previous_RF_point=key(cc) in hcomp,
                  previous_RF_superset=any(set(c)<=u for u in hsup),screened=s in reg['landolt_previously_screened'],
                  track='rod',seen=False,family=max(cc,key=cc.get)))
    d=pd.DataFrame(rows);d['target_group']=d.tier.isin(['kept','new'])
    assert d.obs_id.is_unique and d.duplicate_group.is_unique and not set(d.system)&blocked
    assert not d[['previous_RF_point','previous_RF_source','previous_RF_system','screened']].any().any()
    assert sorted(d[d.target_group].system.unique())==design['primary']
    rec=[]
    for s,g in d.groupby('system'):
        i,j=pairs(g);v=g.iloc[0]
        assert len(g)>=5 and len(i)>=3 and (g.low==g.high).any() and g.series_id.nunique()==1
        rec.append(dict(system=s,tier=v.tier,source=v.source,origin=v.originating_doi,n=len(g),exact=(g.low==g.high).sum(),
                  pairs=len(i),old_superset=v.previous_RF_superset,target_group=v.target_group))
    a=pd.DataFrame(rec)

    assert len(a)==15 and a.target_group.all() and a.origin.nunique()==13
    assert a[['n','exact','pairs']].sum().tolist()==[203,159,959]
    assert not a.loc[a.system==LA,'old_superset'].any()
    print(a.to_string(index=False))
    return d,a
def freeze():
    d,c=build()
    assert not (R/'locked.json').exists()
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=[R/name for name in ('design.json','observations.csv','coverage.csv','cohort.py','fit.py','score.py')]
    paths+=[P('gfa_bench')/name for name in ('physics.py','predict.py','metrics.py','ml.py','phys_grid.py')]
    lock('locked',paths,systems=c.system.tolist(),target=sorted(c[c.target_group].system))
def read():
    check('design');check('locked')
    return tab('observations')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()

