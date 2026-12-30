"""A sufficient exclusion bound for additive perturbations. Check with high precision."""
from round9.w05.c15 import setup
from round9.w05.ho_replay import *
from decimal import Decimal as T,getcontext
def calc():
    setup();getcontext().prec=40
    m=js(prev/'structural/models.json')['core'][S]
    r=list(map(T,map(str,m['radii'])));q=[3*v/sum(r)for v in r]
    k=q[2]+q[0]*q[1]/(q[0]+q[1])
    H=[[T(str(v))for v in h]for h in m['centres']['H']]
    assert min(v for h in H for v in h)>T('.15')
    low=(H[0][1]-T('.15'))/T('.85')
    d=pd.read_csv(R/'observations.csv',dtype=str).query('system==@S')
    X=[[T(s)for s in a]for a in d[['x1','x2','x3']].values]
    a=pd.read_csv(D/'ho_certificate.csv',dtype=str).query("centre=='2'")
    b=pd.read_csv(D/'c15_projection.csv',dtype=str).set_index('case')
    reg=pd.read_csv(W/'positions.csv',dtype=str).set_index('formula')
    rows=[]
    for row in a.itertuples():
        z=list(map(T,[row.Al,row.Co,row.Ho]));loss=T(row.minimum)
        width=(loss/k).sqrt()
        l=z[2]-width;u=z[2]+width
        gap=min(100*max(T(0),low-x[1])-50*sum(abs(xi-zi)for xi,zi in zip(x,z))for x in X)
        assert gap>T(20)and abs(gap-T(b.loc[row.case,'distance_gap']))<T('1e-9')
        assert 0<l<u<1 and l>T(1)/3
        assert abs(k*(z[2]-T(1)/3)**2-loss-T(b.loc[row.case,'gap_line']))<T('1e-10')
        rows.append([row.case,float(100*l),float(100*u),float(gap),float(loss),float(k)])
    out=pd.DataFrame(rows,columns=['case','Ho_lo_atpct','Ho_hi_atpct','distance_gap','minimum','k_Ho'])
    # Withhold outward rounding until display. Actual inclusion requires the full distance.
    ranges=out.query('case=="mask15" or case=="continuum"')
    labels=pd.read_csv(D/'ho_certificate.csv',float_precision='round_trip').query('centre==2')
    model=labels[labels.case=='mask15'].iloc[0];qf=np.array(list(map(float,q)))
    source=[]
    for key in ['amendments','replacements','solid_solution']:
        for n in pd.read_csv(A/(key+'.csv')).formula:
            p=parse(n);v=np.array([p[e] if e in p else 0 for e in S.split('-')])/sum(p.values())
            source.append([key,n,*list(v*100),float(((v-model[S.split('-')].to_numpy(float))**2)@qf-model.minimum)])
    t=pd.DataFrame(source,columns=['table','formula','Al','Co','Ho','gap_2_mask15'])
    assert len(t)==10 and (t.gap_2_mask15>0).all()
    for nm,y in [('ho_region.csv',out),('ho_candidate_distance.csv',t)]:
        if '--record'in sys.argv:save(y,D/nm)
        pd.testing.assert_frame_equal(y,pd.read_csv(D/nm),rtol=0,atol=1e-10)
    print(ranges.round(7).to_string(index=False))
    print('All 72 cases',out.Ho_lo_atpct.min(),out.Ho_hi_atpct.max(),'min gap',out.distance_gap.min())
if __name__=='__main__':calc()
