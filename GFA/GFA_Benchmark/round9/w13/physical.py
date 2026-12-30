"""Rebuild physics and all 30 phase models on the selected chemistries, without caches."""
from round9.w13.common import *
from gfa_bench.predict import tables
from gfa_bench.physics import predict_system,score_compositions
from branch_H.method.hphase import inventory_models
from round9.w03.yb import direct
from scipy.stats import binomtest
def score(pts,centres):return -50*np.min(abs(pts[:,None,:]-np.asarray(centres)).sum(2),axis=1)
extra_inputs=[P(i) for i in ['gfa_bench/predict.py','engine/scalar.py','inputs/pilot_properties.json','engine/data/inputs.json','raw/tak.tsv','branch_H/method/hphase.py','round9/w03/yb.py']]
for k in ['h15','structural','partial']:extra_inputs.append(prev/k/'inputs.json')
def models(g,build=False):
    ref=js(prev/'models.json')
    r,h=tables();sy=sorted(set(g.system))
    p=D/'models.json';q=D/'phase_models.json'
    if build:
        a={};z={}
        for s in sy:
            m=predict_system(s,r,h,prior=True,free_energy=True)
            a[s]=m
            print('reconstructed',s,m['cache_key'][:8],flush=True)
        for k in ['h15','structural','partial']:
            inv=js(prev/k/'inputs.json')
            src=P(inv['source']);allowed=P(inv['eligibility'])
            eligible=pd.read_csv(allowed)
            if k=='h15':eligible=eligible[eligible.scope.str.startswith('reviewed')]
            topics=sorted(set(eligible.system)&set(sy))
            assert topics==sorted(set(inv['systems'])&set(sy))
            assert len(topics)=={'h15':1,'structural':7,'partial':2}[k]
            z[k]={}
            for mode in ['core','binary','extended']:
                z[k][mode]=inventory_models(src,topics,r,h,mode=mode,allowlist=allowed)
                print(k,mode,topics,flush=True)
        for name,out in [(p,a),(q,z)]:
            if not name.exists():write(name,out)
            else:assert js(name)==out
    a=js(p);z=js(q)
    assert sorted(a)==sy
    for s in sy:
        for c in ['cache_key','radii','heats','elements']:assert ref[s][c]==a[s][c]
        for name in ['W','H']:
            np.testing.assert_allclose(ref[s]['centres'][name],a[s]['centres'][name],rtol=0,atol=1e-11)
    for k,branch in z.items():
        other=js(prev/k/'models.json')
        for mode,case in branch.items():
            assert set(case)==set(other[mode])&set(sy)
            for s,m in case.items():
                oldm=other[mode][s]
                for c in ['phase_names','phase_scope','radii','heats','elements']:assert m[c]==oldm[c]
                for name in ['H','H15']:np.testing.assert_allclose(m['centres'][name],oldm['centres'][name],atol=1e-9,rtol=0)
                np.testing.assert_allclose(m['phases'],oldm['phases'],atol=1e-12,rtol=0)
    return a,z
def main(build=False,record=False):
    register();g=fixed();model,mod=models(g,build)
    out=g[['obs_id','system','formula','low','originating_doi']].copy()
    oldp=old('predictions').set_index('obs_id').loc[out.obs_id].reset_index()
    inputs=[];cent=[];ph=[];diagnostics=[];sites=[]
    for s,b in g.groupby('system'):
        X=b[['x1','x2','x3']].to_numpy();m=model[s];base=score_compositions(X,m,elements=s)
        inputs.append([s,*m['radii'],*m['heats'],m['cache_key']])
        for k in ['W','negP','H']:
            out.loc[b.index,k]=base[k]
            if k!='negP':
                assert abs(base[k]-score(X,m['centres'][k])).max()<1e-8
                for j,h in enumerate(m['centres'][k]):cent.append([s,k,j+1,*h])
        for branch,modes in mod.items():
            for mode,chosen in modes.items():
                if s not in chosen:continue
                mm=chosen[s]
                hs=np.array(mm['centres']['H']);v=np.array(mm['phases']);r=np.array(mm['radii']);q=r/r.mean()
                np.testing.assert_allclose(hs,m['centres']['H'],rtol=0,atol=1e-9)
                assert len(np.unique(v.round(9),axis=0))==len(v)and np.max(abs(v.sum(1)-1))<1e-12
                assert len(mm['details']['H15'])==len(hs)
                for label,abc in zip(mm['phase_names'],v):
                    a=parse(label);x=np.array([a.get(k,0.)for k in s.split('-')])/sum(a.values())
                    assert abs(x-abc).max()<1.e-10
                    sites.append([s,branch,mode,label,*abc])
                active=[]
                for j,(h,d) in enumerate(zip(hs,mm['details']['H15'])):
                    assert d['status']=='ok'
                    x=np.array(d['at_frac']);p=np.array(d['products'])
                    order=np.argsort((v-x)**2@q)
                    zz,pp,idx,w=direct(h,v[order],r)
                    loss=(v-zz)**2@q
                    residual=np.max(abs(.85*x+.15*p-h))
                    support=np.asarray(mm['phase_names'])[order[idx]]
                    err=np.max(abs(zz-x));delta=np.max(abs(pp-p));gap=max(loss[order[idx]])-min(loss)
                    assert min(zz)>0 and min(pp)>-1e-10 and abs(w.sum()-1)<1e-10 and min(w)>-1e-10
                    assert residual<1e-11 and err<1e-6 and delta<1e-5 and gap<1.e-10
                    assert abs(.85*zz+.15*pp-h).max()<1.e-11
                    row=[s,branch,mode,j+1,*h,*x,*p,'|'.join(support),'|'.join(f'{e:.12g}'for e in w),residual,err,delta,gap,d['residual']]
                    ph.append(row);active.append(zz)
                sc=score_compositions(X,mm,elements=s)['H15']
                zz=score(X,active)
                out.loc[b.index,branch+'_'+mode]=sc
                y=b.low.to_numpy()
                diagnostics.append([s,branch,mode,len(v),len(y),int((y[:,None]<y).sum()),max(abs(sc-zz)),*rank(base['H'],y),*rank(sc,y),*rank(zz,y)])
    rf=get('rf_predictions');out['RF']=out.obs_id.map(rf[rf.case=='all'].set_index('obs_id').refit)
    assert set(out)==set(oldp)
    out=out[oldp.columns]
    pd.testing.assert_frame_equal(out,oldp,check_dtype=False,atol=1e-8,rtol=0)
    ds=pd.DataFrame(diagnostics,columns='system branch mode positions n pairs score_difference H_C H_hit2 H15_C H15_hit2 direct_C direct_hit2'.split())
    assert len(ds)==30 and len(ds.query("branch=='h15' and mode=='core'"))==1
    save('physics_inputs',pd.DataFrame(inputs,columns='system r1 r2 r3 heat12 heat13 heat23 key'.split()),record)
    save('fixed_centres',pd.DataFrame(cent,columns='system model centre x1 x2 x3'.split()),record)
    save('phase_sites',pd.DataFrame(sites,columns='system branch mode phase x1 x2 x3'.split()),record)
    save('phase_balance',pd.DataFrame(ph,columns='system branch mode centre h1 h2 h3 z1 z2 z3 p1 p2 p3 support weights balance_err direct_err product_err opt_gap solver_resid'.split()),record)
    save('paired_phases',ds,record);save('predictions',out,record)
    print('Full reconstruction',len(out),'rods.',len(ph),'phase centres;',len(sites),'phase coordinates incl. controls')
if __name__=='__main__':main('--build'in sys.argv,'--record'in sys.argv)
