"""Exploratory H15 sensitivity. Drop one compound coordinate from one system at a time."""
from round7.phasefit import *
from gfa_bench.phys_phases import _hull_calc,redistribute
def main():
    verify();d=read();out=[];cs=[]
    for k in FILES:
        models=js(R/k/'models.json')['core']
        base=tab(k+'/contrast').query("mode=='core'").set_index('system')
        for s,m in models.items():
            g=d[d.system==s];X=g[['x1','x2','x3']].to_numpy()
            i,j=pairs(g)
            assert m['elements']==s.split('-')
            for idx,name in enumerate(m['phase_names']+['all']):
                if name in m['elements']:continue
                v=dict(m,phases=[u for t,u in enumerate(m['phases']) if t!=idx])
                _hull_calc(v);z=[];shift=[]
                for branch,p in enumerate(m['centres']['H']):
                    a=redistribute(p,v['radii'],v['planes'],f=.15)
                    assert a['status'] in ['ok','boundary'] and a['residual']<1e-7
                    r=np.array(a['at_frac']);product=np.array(a['products'])
                    assert abs(0.85*r+0.15*product-p).max()<1e-8 and product.min()>-1e-7
                    cs.append(dict(branch=k,system=s,omitted=name,centre=branch,status=a['status'],
                        x1=r[0],x2=r[1],x3=r[2],p1=product[0],p2=product[1],p3=product[2],residual=a['residual']))
                    if a['status']=='ok':z.append(r)
                    q=m['details']['H15'][branch]['at_frac']
                    shift.append(abs(q-r).sum()*50)
                assert z
                scores=-50*abs(X[:,None,:]-np.array(z)).sum(axis=2).min(axis=1)
                di=scores[j]-scores[i]
                C=np.where(di>1e-9,1.,np.where(di< -1e-9,0.,.5)).mean()
                old=base.loc[s]
                if name=='all':
                    assert np.isclose(C,old.H15) and max(shift)<1e-6
                    continue
                out.append(dict(branch=k,system=s,omitted=name,n=len(i),H=old.H,core=old.H15,
                    without=C,change=C-old.H15,contrast=C-old.H,shift_at=max(shift)))
    a=pd.DataFrame(out)
    save(a,R/'omissions.csv');save(cs,R/'omitted_centres.csv')
    a['affected']=a.change.abs()>1e-9
    t=a.groupby(['branch','system'],as_index=False).agg(
        trials=('omitted','size'),affected=('affected','sum'),H=('H','first'),H15=('core','first'),
        smallest=('without','min'),largest=('without','max'),max_shift=('shift_at','max'))
    save(t,R/'omission_summary.csv')
    print(t.round(5).to_string(index=False))
    print(a[(a.branch=='h15')&a.affected].to_string(index=False))
    assert a.query("branch=='h15'").shape[0]==67
    assert all(a.query("system=='Al-C-La'").without==.5)
if __name__=='__main__':main()
