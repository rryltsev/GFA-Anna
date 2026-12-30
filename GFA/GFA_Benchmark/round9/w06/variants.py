"""Post hoc structural and model controls after the initial Mg-Yb-Zn proof."""
from round9.w06 import geometry as g
from round9.w06.geometry import P,js,sha,write,A,D,S,f,inputs,solve,stats,curve,datetime,timezone,np,pd,parse,sys,table
def register():
    p=D/'sensitivity.json';c=D/'sensitivity.sha256'
    if '--register'in sys.argv:
        assert not p.exists()and not c.exists()
        files=[D/'variants.py',D/'protocol.json',D/'centres.csv',D/'scores.csv',
               *[A/n for n in ['mat24.csv','mat24g2.jpg','replacements.csv','high_pressure.csv','he26g11.jpg','he26g12.jpg','yb15a9.jpg','cod1523386.cif','cod1523102.cif','cod1523827.cif','cod2013036.cif']]]
        write(p,dict(utc=datetime.now(timezone.utc).isoformat(),scope='Sensitivity only. Cross the binary substitutions, K18 and all individual and mean Mg-rich spectra with the prior partial registry. Conditional deletion of Mg51Zn20, three vertices retained. Evaluate 5 GPa precipitates separately as hypothetical transfers, outside any isotherm. Compare the entirely separate stable points on the calculated 590 K diagram He et al. Fig 11a with and without binary YbZn and theoretical consequences of retaining only YbZn2 as an anchor. No experimental claim for calculated or constructed points.',sha256={x.as_posix():sha(x)for x in files}))
        c.write_text(sha(p),encoding='ascii')
    assert sha(p)==c.read_text()
    for k,v in js(p)['sha256'].items():assert sha(k)==v,k
def vec(t):
    m=parse(t);v=np.array([m.get(k,0)for k in S.split('-')]);return v/v.sum()
def replace(tab,n,t):
    assert n in tab.index and t not in tab.index
    b=tab.drop(index=n)
    if t:b.loc[t]=vec(t)
    return b
def cases(pts,new):
    old='Mg75Zn7Yb18'
    r=pd.read_csv(A/'replacements.csv',keep_default_na=False)
    m=pd.read_csv(A/'mat24.csv',float_precision='round_trip')
    h=pd.read_csv(A/'high_pressure.csv')
    assert len(r)==3 and len(m)==5 and len(h)==2
    assert h.pressure_GPa.tolist()==[5,5]and list(h.T_K)==[723,673]
    raw=m[['Mg','Yb','Zn']].values
    np.testing.assert_allclose(raw,[[74.9,18,7.1],[74.7,18,7.3],[74.3,19.1,6.6],[76.8,16.9,6.4],[75.2,18,6.9]],atol=1e-11)
    np.testing.assert_allclose(raw[:4].mean(0),[75.175,18.,6.85],atol=1e-11)
    np.testing.assert_allclose(raw.sum(1),m.sum_atpct,atol=1e-11)
    for i,t in enumerate(m.formula):np.testing.assert_allclose(vec(t),m.loc[i,['x1','x2','x3']].to_numpy(float),rtol=0,atol=1e-11)
    assert list(r.replace_formula)==['Mg12Zn13','Mg2Zn3','Mg51Zn20']
    for z,base in [('R8',pts),('K18',new)]:
        for b0 in [0,1]:
            for b1 in [0,1]:
                for b2 in [0,1,2]:
                    a=base.copy()
                    for i,k in enumerate([b0,b1,b2]):
                        if k:a=replace(a,r.replace_formula.iat[i],r.formula.iat[i]if k==1 else '')
                    for label,coord in [('omit',''),('old',old)]+list(zip(m.spectrum,m.formula)):
                        t=a if coord==old else replace(a,old,coord)
                        yield 'structural',f'{z}_{b0}{b1}{b2}_{label}',t
    for row in h.itertuples():
        for name in ['formula','structure_model']:
            yield '5GPa_control',f'HP_{row.T_K}_{name}',replace(new,old,getattr(row,name))
    calc=['Mg','Yb','Zn','Mg2Yb','YbZn2','MgZn2','MgYbZn5','MgYbZn4']
    for incl in (False,True):
        scal=calc+(['YbZn']if incl else [])
        t=pd.DataFrame([vec(v)for v in scal],index=scal,columns=pts.columns)
        yield 'calculated_590K','He590'+('_plusYbZn'if incl else ''),t
def theory(m,d,X,y,pts,r8):
    # Independent geometric bound if YbZn is absent but the 1:2 phase is retained.
    H=np.array(m['centres']['H']);r=np.array(m['radii']);q=r/r.mean()
    a=pts.loc['YbZn2'].values;assert np.allclose(a,[0,1/3,2/3])
    k=q+1/((1/q).sum()-1/q)
    lim=[]
    for h in H:
        mu=(h-f*f*a)/(1-f*f)
        radius=f/(1-f*f)*np.sqrt((h-a)**2@q)
        w=radius/np.sqrt(k);lim.append([mu-w,np.minimum(mu+w,h/(1-f))])
    (a1,b1),(a2,b2)=lim
    gap=100*(np.maximum(a1-X,X-b1).max(1).clip(0)-np.maximum(b2-X,X-a2).max(1))
    assert gap.min()>0 and a2[2]>max(X[:,2]) and b2[0]<.175 and b2[1]<.60
    assert (X[:,2]>.225000001).sum()==1
    # With a unique point above 22.5% Zn, only it can beat the top recommendation.
    # At the tangent point of the Mg lower bound, construct the hypothetical phase
    # which would realize that residual if it is feasible with the rest of the registry.
    z=mu+np.array([-w[0],w[0]*q[2]/(q[1]+q[2]),w[0]*q[1]/(q[1]+q[2])])
    v=(H[1]-(1-f)*z)/f
    assert v.min()>0 and abs(v.sum()-1)<1e-10
    rows=[]
    for n,t in [('R8_omit_YbZn',pts.drop(index='YbZn')),('He590',r8)]:
        assert 'YbZn'not in t.index
        trial=t.copy();trial.loc['synthetic_only']=v
        sol=[solve(hh,trial,m)[0]for hh in H]
        err=max(abs(z-sol[1]));dist=min((trial.to_numpy()-z)**2@q)
        dv=((v-z)**2)@q
        s=curve(sol,X);i=np.argsort(-s)
        rows.append([n,'mathematical only',gap.min(),*a2,*b2,*v,dv-dist,err,*(d.formula.iat[j]for j in i[:2]),s[i[0]]-s[i[1]],*stats(s,y)])
    tab=table('counterfactual',rows,'base status separation lower_Mg lower_Yb lower_Zn upper_Mg upper_Yb upper_Zn hypothetical_Mg hypothetical_Yb hypothetical_Zn gap error top1 top2 lead wins ties loss C Hit2')
    print(tab[['base','separation','lower_Mg','gap','error','top1','top2','lead','Hit2']].round(7).to_string(index=False))
def main():
    register();m,d,ref,X,y,pts,new=inputs()
    H=np.array(m['centres']['H']);r=np.array(m['radii']);q=r/r.mean();rank=[];sources=[];records=[]
    ref0=pd.read_csv(D/'centres.csv',float_precision='round_trip').query('case=="R8"')
    zref=ref0[['z_Mg','z_Yb','z_Zn']].values
    sref=curve(zref,X)
    for tag,name,t in cases(pts,new):
        assert min(t.to_numpy().min(0))>=0 and not t.round(10).duplicated().any()
        out=[solve(h,t,m)for h in H];z=np.array([v[0]for v in out]);s=curve(z,X)
        for j,(u,b)in enumerate(out):records.append([name,j+1,*u,b[9],b[10],*b[11:]])
        rank.append([tag,name,len(t)-3,*stats(s,y),d.formula.iat[s.argmax()],abs(z-zref).max(),abs(s-sref).max(),max(o[1][-1]for o in out)])
        if name=='He590':he=t
        for k,v in t.iterrows():
            if k not in pts.index:sources.append([k,*v,*(((v.to_numpy()-zref)**2@q)-ref0.minimum.values)])
    assert len(rank)==174 and len(records)==348
    x=table('variants',rank,'scope case phases wins ties loss C Hit2 first centre_change score_change balance')
    table('variant_centres',records,'case centre z_Mg z_Yb z_Zn support weights minimum solver_error balance')
    extra=table('extra_points',sorted(set(map(tuple,sources))),'formula Mg Yb Zn gap_first gap_second')
    print(len(extra),'candidate or alternative positions')
    print(x.groupby('scope')[['C','Hit2','centre_change','score_change','balance']].agg(['min','max']).to_string())
    theory(m,d,X,y,pts,he)
if __name__=='__main__':main()
