"""Separate, strictly secondary structural catalog and disputed phase analyses."""
from round3.phasefit import *
from branch_H.method.hphase import import_phases,predict_with_rows
def run():
    d=read();p=pd.read_parquet(R/'scores.parquet');q=pd.read_csv(R/'coverage.csv')
    allow=pd.read_csv(L/'structural_allowlist.csv');assert set(allow.system)<=set(d.system)
    assert not set(allow.system)&set(pd.read_csv(L/'allowlist.csv').system)
    path=L/'structural.csv'; out=R/'structural';out.mkdir(exist_ok=True)
    r,h=tables()
    models={mo:inventory_models(path,sorted(allow.system),r,h,mode=mo,allowlist=L/'structural_allowlist.csv')
            for mo in ['core','binary','extended']}
    write(out/'models.json',models)
    meas=[];pred=[];bal=[];grids=[];centres=[];tot=[];tests=[]
    for mo,mm in models.items():
        for s,m in mm.items():
            if mo=='core':assert len(m['phases'])==int(allow.set_index('system').loc[s,'n_core_including_elements'])
            a=d[d.system==s]
            z=score_compositions(a[['x1','x2','x3']].to_numpy(),m)
            S=pd.DataFrame({k:z[k] for k in (*METHODS,'negP')},index=a.obs_id)
            assert np.allclose(S[['H','negP','W']],p.loc[a.obs_id,['H','negP','W']])
            pred.append(a[['obs_id','formula','system','Dmm']].join(S,on='obs_id').assign(mode=mo))
            rows,_=evaluate_series(a,S,m)
            meas.extend(dict(v,mode=mo,origin=a.originating_doi.iat[0]) for v in rows)
            bal.extend(dict(v,mode=mo) for v in correction_rows(s,m))
            centres.extend(dict(v,mode=mo) for v in centre_rows(s,m))
            grids.extend(dict(v,mode=mo) for v in grid(a,m,['H','H15']))
    meas=pd.DataFrame(meas);grids=pd.DataFrame(grids)
    old=set(q.system[q.original_RF]);gaps={'Ag-Mg-Y','Ag-Ca-Mg'}
    for mo,z in meas.groupby('mode'):
        for k,v in [('all',set()),('novel',old),('exclude_two',gaps),('novel_exclude_two',old|gaps)]:
            t,i,_=summary_stats(z[~z.system.isin(v)].assign(subset=mo+'_'+k),grids[grids['mode']==mo]);tot+=t;tests+=i
    for f,df in [('series',meas),('predictions',pd.concat(pred)),('summary',tot),('paired',tests),('balances',bal),('centres',centres),('grids',grids)]:
        save(df,out/(f+'.csv'))
    print(meas[meas['mode']=='core'].pivot(index='system',columns='method',values='C')[['H','H15']].round(5))
    tests=pd.DataFrame(tests)
    print(tests.query("metric=='C' and block=='system' and left=='H15'").round(5).to_string(index=False))
    other=[]
    for s,skip in [('La-Mg-Ni',{'La43Ni17Mg5','La0.9845Mg2Ni0.0155'}),('B-Fe-Y',{'Y3FeB7'})]:
        a=d[d.system==s];base=import_phases(L/'phases.csv')
        for removed in [set(),skip]:
            rows=[e for e in base if e['system']!=s or e['formula'] not in removed]
            assert len(rows)+len(removed)==len(base)
            m=predict_with_rows(s,r,h,rows)
            z=score_compositions(a[['x1','x2','x3']].to_numpy(),m)
            S=pd.DataFrame({k:z[k] for k in ('H','H15')},index=a.obs_id)
            rr,_=evaluate_series(a,S,m)
            other.extend(dict(x,removed=' | '.join(sorted(removed)),centres=json.dumps(m['centres'][x['method']])) for x in rr)
    save(other,O/'omit_phases.csv')
    # H15 against H only on the exact set of systems common to these methods.
    for f in [O,out]:
        zz=pd.read_csv(f/'series.csv')
        a=zz.pivot(index=['mode','system'],columns='method',values='C')
        assert a[['H','H15']].notna().all().all()
        bal=pd.read_csv(f/'balances.csv')
        assert set(bal.status)<=set(['ok','boundary'])
        assert bal[['balance_error','objective_error','max_violation']].max().max()<1e-7
        a['delta']=a.H15-a.H;save(a.reset_index(),f/'compare.csv')
if __name__=='__main__':run()
