"""Follow-up checks for Ce3Ga2 and YbCu6.5. Separate from H15 eligibility."""
from round9.w13.phase import *
from round9.w03.yb import scenarios
def lock(record=False):
    d=D/'structural.json';e=d.with_suffix('.sha256')
    if record:
        assert not d.exists()and not e.exists()
        sources=[R/'phase_points.csv',R/'phase_scores.csv',D/'crystal.py',D/'maps/1524292.cif',D/'maps/1524559.cif',D/'phase_models.json',U/'Dmax_fixed.csv',W/'w03/yb.py']
        write(d,dict(status='Exploratory after observing previous scores. Separate from H15. No change of experimental data.',plan='Ce-Cu-Ga R8 combined structural 28: original Ce3Ga2, omission, or replacement by disputed Ce5Ga3. Never both. Cu-Mg-Yb: repeat w03 masks containing YbCu6.5 (24) against the same masks replacing the nominal with refined Cu5.38Yb0.82. Check all pairs and centres, two solvers. No selection on C.',sha256={p.as_posix():sha(p)for p in sources}))
        e.write_text(sha(d),encoding='ascii')
    assert sha(d)==e.read_text()
    for p,v in js(d)['sha256'].items():assert sha(p)==v
def sets(s,b):
    v=old('phase_points').query("system==@s and branch==@b").set_index('formula')[['x1','x2','x3']]
    if s=='Ce-Cu-Ga':
        assert len(v)==28
        yield 0,'Ce3Ga2',v
        t=v.drop(index='Ce3Ga2')
        yield 0,'omit',t
        a=t.copy();a.loc['Ce5Ga3']=[.625,0,.375]
        yield 0,'Ce5Ga3',a
    else:
        for k,t in scenarios(v,b):
            if not k&4:continue
            yield k,'YbCu6.5',t
            a=t.drop(index='YbCu6.5')
            a.loc['Cu5.38Yb0.82']=[5.38/6.2,0,.82/6.2]
            yield k,'Cu5.38Yb0.82',a
def main(record=False):
    lock()
    g=fixed();rows=[];cc=[];out=[]
    for s,b in [('Ce-Cu-Ga','structural'),('Cu-Mg-Yb','structural'),('Cu-Mg-Yb','partial')]:
        m=js(D/'phase_models.json')[b]['core'][s]
        r=np.array(m['radii']);q=r/r.mean()
        u=g.query('system==@s')
        x=u[['x1','x2','x3']].values;y=u.low.values;i,j=np.where(y[:,None]<y)
        def points(z):
            diff=z[j]-z[i]
            return np.where(diff>1.e-9,1.,np.where(diff< -1.e-9,0.,.5))
        for k,n,a in sets(s,b):
            assert len(a)==len(np.unique(a.values.round(9),axis=0))and abs(a.values.sum(1)-1).max()<1.e-10
            z=[];hh=np.array(m['centres']['H'])
            for l,rec in enumerate(dual(a,hh,r)):
                assert rec['status']=='ok'
                order=np.argsort((a.values-rec['at_frac'])**2@q)
                h=hh[l]
                w,p,idx,wt=direct(h,a.values[order],r)
                err=max(abs(w-rec['at_frac']));res=max(abs(h-.85*w-.15*p))
                loss=(a.values-w)**2@q
                assert err<1.e-7 and res<1.e-10 and loss[order[idx]].max()-loss.min()<1.e-10
                cc.append([s,b,k,n,l+1,*w,'|'.join(a.index[order[idx]]),'|'.join(map(str,wt)),res,err])
                z.append(w)
            sc=score(x,z)
            if n in ('Ce3Ga2','YbCu6.5'):ref=sc.copy();prior=np.stack(z)
            if n=='Ce3Ga2':
                oldref=old('phase_scores').query("system==@s and branch==@b and scenario=='combined'").set_index('obs_id').loc[u.obs_id]
                assert abs(oldref.updated.values-sc).max()<1.e-7
            rows.append([s,b,k,n,len(a),len(y),len(i),*rank(sc,y),sum(points(sc)!=points(ref)),abs(prior-z).max(),max(abs(sc-ref))])
            for name,v in zip(u.formula,sc):out.append([s,b,k,n,name,v])
    assert len(rows)==51 and len(cc)==102
    for nm,vals,cols in [('crystal_pairs',rows,'sites rods pairs C hit2 changed_pairs max_dz max_dscore'),('crystal_centres',cc,'centre z1 z2 z3 support weights residual deviation'),('crystal_scores',out,'formula score')]:
        save(nm,pd.DataFrame(vals,columns=('system branch mask mode '+cols).split()),record)
    print('Contested structural placements: 51 lists, 102 centres, %d rod scores'%len(out))
if __name__=='__main__':
    if '--register'in sys.argv:lock(True)
    else:main('--record'in sys.argv)
