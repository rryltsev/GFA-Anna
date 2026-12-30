"""Follow-up. Do the measured points of the C15 solution affect predictive ordering?"""
from round9.w05.ho_replay import *
from round9.w05 import ho_replay
def line(t):return np.array([2*t,2-2*t,1])/3
def setup():
    ho_replay.register()
    protocol=D/'c15_protocol.json';digest=D/'c15_protocol.sha256'
    if '--create'in sys.argv:
        assert not protocol.exists()and not digest.exists()
        paths=[D/'c15.py',D/'ho_replay.json',D/'ho_certificate.csv',D/'ho_predictions.csv',D/'ho_scores.csv',A/'solid_solution.csv']
        write(protocol,dict(utc=datetime.now(timezone.utc).isoformat(),purpose='Additional structural test, after inactive Ho3 and Co5.5Ho perturbations. Keep nominal binary and add Ho3. Test every subset of seven C15 compositions at mask15, plus all six Ivanova points and all seven for every mask. Determine if ranking can change with the first centre alone. Project the second centre onto the whole C15 line as a mathematical bound for 72 scenarios, without assuming continuity or an isotherm.',sha256={p.as_posix():sha(p)for p in paths}))
        digest.write_text(sha(protocol),encoding='ascii')
    assert sha(protocol)==digest.read_text()
    for p,v in js(protocol)['sha256'].items():assert sha(p)==v,p
def main():
    setup()
    add=pd.read_csv(A/'solid_solution.csv',float_precision='round_trip')
    assert list(add.x_Al_on_Co_site)==[.02,.04,.06,.1,.14,.2,.75]
    for rec in add.itertuples():
        np.testing.assert_allclose(line(rec.x_Al_on_Co_site),[rec.Al,rec.Co,rec.Ho],rtol=0,atol=1e-11)
    reg=pd.read_csv(W/'positions.csv',float_precision='round_trip').set_index('formula')
    full={k:t.to_numpy()for k,t in reg.iterrows()}
    obs=pd.read_csv(R/'observations.csv',float_precision='round_trip').query('system==@S')
    X=obs[['x1','x2','x3']].values;y=obs.low.values;i,j=np.where(y[:,None]<y)
    m=js(prev/'structural/models.json')['core'][S];r=np.array(m['radii']);q=r/r.mean()
    hs=np.array(m['centres']['H']);bound=(hs[0,1]-f)/(1-f)
    prev_results=pd.read_csv(D/'ho_certificate.csv',float_precision='round_trip')
    prev_scores=pd.read_csv(D/'ho_predictions.csv',float_precision='round_trip')
    def marks(s):
        w=s[j]-s[i]
        return np.where(w>1e-9,1.,np.where(w< -1e-9,0.,.5))
    rows=[];cert=[]
    for case,a in prev_results.groupby('case',sort=False):
        ref=a[['Al','Co','Ho']].values
        lower=100*np.maximum(0,bound-X[:,1])
        dist=50*abs(X-ref[1]).sum(1)
        old=prev_scores[prev_scores.case==case].set_index('obs_id').loc[obs.obs_id,'H15'].values
        gap=np.min(lower-dist)
        t,g=near(ref[1],q,line,0.,1.)
        loss=a.minimum.iat[1]
        cert.append([case,bound,gap,t,g-loss,min((line(x)-ref[1])**2@q for x in add.x_Al_on_Co_site)-loss])
        if gap>1e-8:assert abs(-dist-old).max()<1e-9
        if not case.startswith('mask'):continue
        mask=int(case[4:]);sub={k:v for n,(k,v)in enumerate(full.items())if n<26 or mask&(1<<(n-26))}
        sub['Ho3Co4.11Al11.89']=co(.11)
        for bits in (range(128)if mask==15 else [63,127]):
            pts={**sub,**{v.formula:line(v.x_Al_on_Co_site)for k,v in enumerate(add.itertuples())if bits&(1<<k)}}
            zs=[optimize(h,pts,r)for h in hs]
            z=np.array([v[0]for v in zs])
            shift=50*abs(z-ref).sum(1)
            s=-50*abs(X[:,None,:]-z).sum(2).min(1)
            v=marks(s);changed=sum(v!=marks(old))
            if gap>1e-8 and g-loss>1e-9:assert changed==0 and abs(s-old).max()<1e-8
            rows.append([case,bits,*z.flatten(),*shift,zs[0][2],zs[1][2],v.sum(),v.mean(),top(s,2,y==y.max()),changed,abs(s-old).max()])
    for name,data,cols in [('projection',cert,'case Co1_min distance_gap t_closest gap_line gap_samples'),('results',rows,'case bits Al1 Co1 Ho1 Al2 Co2 Ho2 shift1 shift2 support1 support2 correct C Hit2 changed max_delta')]:
        df=pd.DataFrame(data,columns=cols.split());p=D/('c15_'+name+'.csv')
        if '--create'in sys.argv:save(df,p)
        pd.testing.assert_frame_equal(df,pd.read_csv(p,float_precision='round_trip'),check_dtype=False,atol=1e-11,rtol=0)
        if name=='projection':print(df.agg({'distance_gap':'min','gap_samples':'min','gap_line':'min'}));print(df.loc[(df.gap_line<=0)|(df.distance_gap<=0),'case'].to_list());print(df.iloc[[15,-1]].to_string(index=False))
        else:print(df.loc[df.bits.isin([63,127]),['case','bits','shift1','shift2','C','changed']].drop_duplicates(['bits','shift1','shift2','C','changed']).round(6).head(12).to_string(index=False));print(df.groupby('case').changed.max().to_dict(),df[df.case=='mask15'].shift1.max())
if __name__=='__main__':main()
