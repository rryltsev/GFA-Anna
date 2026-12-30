"""Fifth round. Only the 15 eligible systems enter training. Nd is a separate check."""
from round4.cohort import *
from round4 import cohort as prev
R=P('round5')
LA='Cu-Ga-La';ND='Al-Fe-Nd'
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
    a=tab('early/La_reader1');b=tab('light/La_reader2')
    pd.testing.assert_frame_equal(a,b,check_dtype=False)
    q=pd.read_csv(R/'early/primary.tsv',sep='\t')
    assert len(q)==9 and q.Dmm.tolist()==[2,2,2,2,3,2,2,2,3]
    for k in ['formula','Tg','Tx','Tl','Dmm']:assert q[k].tolist()==a[k].tolist()
    nd=tab('early/Nd_reader2');b=tab('transition/nd_checked')
    assert len(b)==30 and list(zip(b.fe,b.d,b.label))==list(zip(nd.fe,nd.d,nd.label))
    for nt,n in [('primary',7),('extra',1)]:
        a=pd.read_csv(R/('transition/'+nt+'.tsv'),sep='\t');assert len(a)==n
        for row in a.itertuples():
            x=int(parse(row.formula)['Fe']);w=nd[nd.fe==x]
            lo,hi,ol,oh=interval(row.Dmm)
            assert lo==w[w.label=='A'].d.max()
            if x==20:assert lo==hi==7
            elif x==45:assert hi==np.inf and len(w)==1
            else:assert oh and hi==w[w.label!='A'].d.min()
def build():
    design=check('design');readings()
    hsys,hdoi,hcomp,hsup=historic();reg=registration()
    secondary=set(pd.read_csv('expansion/coverage.csv').query("kind in ['thresholds','support']").system)
    blocked=secondary|set(reg['excluded']+reg['landolt_previously_screened'])|{k for k in hsys if len(k.split('-'))==3}
    assert blocked==set(design['excluded']) and 'B-Co-Ta' in blocked
    prior=prev.read()
    kept=prior[prior.system.isin(design['kept'])].copy()
    assert len(kept)==179
    kept['tier']='kept';kept['previous_wave']=kept.wave;kept['wave']='prior'
    rows=kept.to_dict('records')
    for rel,tier in [('early/primary.tsv','new'),('transition/primary.tsv','alternative'),('transition/extra.tsv','sensitivity')]:
        path=R/rel
        with open(path,encoding='utf-8-sig') as fp:
            for row in csv.DictReader(fp,delimiter='\t'):
                src=row['source'];f=row['formula'];orig=row['doi'].lower()
                c=parse(f);t=sum(c.values());cc=normalize(c);s='-'.join(cc);x=list(cc.values())
                assert s==(LA if tier=='new' else ND) and s not in set(prior.system)|blocked
                assert t==100 and min(x)>0 and orig not in hdoi and key(cc) not in hcomp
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
    assert sorted(d[d.tier.isin(['kept','alternative'])].system.unique())==design['alternative']
    rec=[]
    for s,g in d[d.tier!='sensitivity'].groupby('system'):
        i,j=pairs(g);v=g.iloc[0]
        assert len(g)>=5 and len(i)>=3 and (g.low==g.high).any() and g.series_id.nunique()==1
        rec.append(dict(system=s,tier=v.tier,source=v.source,origin=v.originating_doi,n=len(g),exact=(g.low==g.high).sum(),
                  pairs=len(i),old_superset=v.previous_RF_superset,target_group=v.target_group))
    a=pd.DataFrame(rec)
    for label,sy in [('primary',design['primary']),('alternative',design['alternative'])]:
        x=a[a.system.isin(sy)]
        print(label,x.origin.nunique(),x[['n','exact','pairs']].sum().to_dict())
    assert len(a)==16 and a.target_group.sum()==15
    return d,a
def freeze():
    d,c=build()
    assert not (R/'locked.json').exists()
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=[R/name for name in ('design.json','observations.csv','coverage.csv','cohort.py','fit.py','score.py','transition/nd_checked.csv')]
    paths+=[P('gfa_bench')/name for name in ('physics.py','predict.py','metrics.py','ml.py','phys_grid.py')]
    lock('locked',paths,systems=c.system.tolist(),target=sorted(c[c.target_group].system),alternative=js(R/'design.json')['alternative'])
def read():
    check('design');check('locked')
    return tab('observations')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()

