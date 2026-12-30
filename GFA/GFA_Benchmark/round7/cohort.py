"""Update from six local PDFs, without modifying the sixth round."""
from round6.cohort import *
from round6 import cohort as prev
R=P('round7');MG='La-Mg-Ni'; MO='B-Co-Mo';TW='B-Co-W';NB='B-Co-Nb'
PAPERS=['LaC','LaGa','Mo','W','Nb','Mg']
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
def sources():
    q=js(R/'sources/source.json');assert len(q)==6 and sum(x['pages'] for x in q.values())==32
    for name,v in q.items():assert sha(R/'sources'/name)==v['sha256']
    return {k:(name,q[name]['doi']) for k,name in zip(PAPERS,q)}
def design():
    q=prev.check('design');sources()
    paths=[R/'tables.csv',*sorted((R/'sources').glob('*')),P('round6/observations.csv'),P('round6/manifest.json'),P('round6/design.json'),R/'cohort.py',R/'fit.py',R/'score.py']
    lock('design',paths,excluded=q['excluded'],kept=q['kept'],primary=q['primary'],rule=q['rule'],
        plan='Same systems as R6. Update endpoint evidence only from supplied papers. Accept author dc with 19 lower bounds for the La-C-Al map; Mg code 6 upper bound only. Exclude ribbon-derived sizes, mischmetal and duplicates. No reassignment on TEM evidence. Refit ML using direct numbers only. Primary H15 limited to approved sections, no change to phase lists. Secondary: exclude Mg no.6, La T1 only, map classes, explicit thermal table rows, nominal range, exclude Mo with TEM traces, both candidates for ambiguous W Fig.4, and combination. Report graphically classified sizes as sensitivity, never as confirmed dc. Prior results known; no parameter selection.')
def build():
    design0=check('design');e=sources();d=prev.read();d['old_Dmm']=d.Dmm
    d['basis']='prior';d['prior_location']=d.location;d['prior_file']=d.file
    d['pdf_page']=np.nan;d['Tm']=np.nan;d['delta_printed']=np.nan;d['Dc_uncertainty_mm']=np.nan
    hsys,hdoi,hcomp,hsup=historic()
    d.loc[d.system.isin([TW,MO]),'basis']='dc_map'
    d.loc[d.system==LA,'basis']='map_min'
    for k,s,n in [('W',TW,2),('Mo',MO,2),('LaC',LA,2),('Nb',NB,3),('Mg',MG,2)]:
        z=d.system==s;assert set(d.loc[z,'doi'])=={e[k][1]}
        d.loc[z,'file']=e[k][0];d.loc[z,'pdf_page']=n;d.loc[z,'page']=str(93 if s==LA else n)
    d.loc[d.system==NB,'Dc_uncertainty_mm']=.1
    t=tab('tables')
    assert t.status.value_counts().to_dict()=={'rod':27,'upper':1,'ribbon':3,'quaternary':4,'duplicate':1}
    assert set(t.loc[t.Tx-t.Tg!=t.delta_printed,'formula'])=={'Co59Mo28B13','Co54W27B19'}
    for v in t.itertuples():
        if v.status not in ('rod','upper'):continue
        f=v.formula;ii=d.index[d.formula==f]
        if not len(ii):
            assert f in ['Mg57Ni26La17','Mg69Ni15La16']
            j=len(d);r=d[d.system==MG].iloc[0].copy();c=parse(f);cc=normalize(c)
            assert sum(c.values())==100 and '-'.join(cc)==MG and key(cc) not in hcomp
            r.obs_id=hashlib.sha256((r.series_id+'|'+f+'|T1.'+v.code).encode()).hexdigest()[:18]
            r.formula=f;r.duplicate_group=key(cc);r.old_Dmm=r.prior_location=r.prior_file=np.nan
            r.x1,r.x2,r.x3=cc.values()
            d.loc[j]=r
        else:
            assert len(ii)==1;j=ii[0]
            assert d.loc[j,'low']==float(v.Dmm)
        assert d.loc[j,'doi']==e[v.paper][1]
        d.loc[j,['Dmm','low','high','open_low','open_high']]=[v.Dmm,*interval(v.Dmm)]
        d.loc[j,['Tg','Tx','Tm','Tl','delta_printed','temperature_unit']]=[v.Tg,v.Tx,v.Tm,v.Tl,v.delta_printed,'K']
        d.loc[j,['basis','page','pdf_page','location','table']]=['Table1' if v.status=='rod' else 'Table1_upper',str(v.journal_page),v.pdf_page,'Table 1 / '+v.code,'round7/tables.csv']
    for f,T in [('Co60W23B17',850),('Co65W22B13',880)]:
        d.loc[d.formula==f,['Tg','temperature_unit']]=[T,'K']
        d.loc[d.formula==f,'thermal_ref']='Table 2, p. 6'
    d.loc[d.system==LA,'method']='Cu_mold_rods_1-4mm_XRD'
    d.loc[d.system==MG,'method']='Cu_die_injection_0.5-6mm_XRD'
    d['revision']='retained'
    d.loc[d.old_Dmm.isna(),'revision']='added'
    d.loc[d.formula=='La65Al25C10','revision']='dc_confirmed_in_T1'
    d.loc[d.formula=='La67.5Al22.5C10','revision']='bound_to_dc'
    assert len(d)==205 and d.obs_id.is_unique and d.duplicate_group.is_unique
    assert set(d.system)==set(design0['primary']) and not set(d.system)&set(design0['excluded'])
    assert not d[['previous_RF_point','previous_RF_source','previous_RF_system','screened']].any().any()
    assert set(d[d.basis=='map_min'].Dmm)=={'>=1','>=2'} and sum(d.basis=='map_min')==19
    records=[]
    for s,g in d.groupby('system'):
        v=g.iloc[0];n=len(pairs(g)[0]);nx=sum(g.low==g.high)
        assert len(g)>=5 and n>=3 and nx>0 and g.series_id.nunique()==1
        records.append(dict(system=s,tier=v.tier,source=v.source,origin=v.originating_doi,n=len(g),exact=nx,pairs=n,
                  old_superset=v.previous_RF_superset,target_group=True))
    c=pd.DataFrame(records)
    assert c[['n','exact','pairs']].sum().tolist()==[205,161,970] and c.origin.nunique()==13
    print(c[['system','n','exact','pairs']].to_string(index=False))
    return d,c
def freeze():
    design();d,c=build()
    save(d,R/'observations.csv');save(c,R/'coverage.csv')
    paths=[R/n for n in ['design.json','observations.csv','coverage.csv','cohort.py','fit.py','score.py']]
    paths+=[P('gfa_bench')/name for name in ('physics.py','predict.py','metrics.py','ml.py','phys_grid.py')]
    lock('locked',paths,systems=c.system.tolist(),target=sorted(c.system))
def read():
    check('design');check('locked')
    return tab('observations')
if __name__=='__main__':
    import sys
    freeze() if '--freeze' in sys.argv else build()
